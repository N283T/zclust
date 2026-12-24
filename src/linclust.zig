//! Linclust O(N) linear-time sequence clustering engine.
//!
//! Algorithm (Steinegger & Söding, Nature Communications 2018):
//! 1. Extract up to `m` (`--kmer-per-seq`) lowest-hash (minimizer) spaced k-mers per sequence
//!    over a reduced alphabet (Murphy-10 / MMseqs2-13 / exact).
//! 2. Sort all `O(N * m)` k-mer records by `(hash ASC, seq_len DESC, seq_idx ASC)`.
//! 3. For each k-mer group, select the FIRST sequence (longest) as the star center `c`
//!    and emit edges `(c, j, diag = pos_j - pos_c)` strictly `<= N * m` total.
//! 4. Deduplicate candidate pairs `(c, j)` keeping the highest-scoring ungapped diagonal
//!    via SIMD (`@Vector(16, u8)` + `commons.simd.boolMaskToInt`).
//! 5. Verify surviving candidates in parallel (`commons.thread.parallelForRange`) with
//!    banded Gotoh affine-gap Smith-Waterman (`--min-seq-id`, `--cov`, `--cov-mode 0|1|2`).
//! 6. Cluster via greedy set-cover (mode 0) or union-find connected components (mode 1).

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");
const aln = @import("align.zig");

pub const ClusterMode = enum(u8) {
    set_cover = 0,
    connected = 1,

    pub fn fromInt(v: u8) ?ClusterMode {
        return switch (v) {
            0 => .set_cover,
            1 => .connected,
            else => null,
        };
    }
};

pub const Options = struct {
    k: usize = 0, // 0 => auto (10 for protein, 15 for nucleotide)
    spaced: bool = true,
    spaced_mask: ?[]const u8 = null,
    kmer_per_seq: usize = 21,
    alphabet: alpha.ReducedAlphabet = .murphy10,
    seq_type: alpha.SeqType = .protein,
    min_seq_id: f64 = 0.5,
    min_cov: f64 = 0.8,
    cov_mode: aln.CovMode = .bidir,
    cluster_mode: ClusterMode = .set_cover,
    band: usize = 32,
    min_ungapped_score: i32 = 0, // 0 => auto from min_seq_id
    threads: usize = 0, // 0 => auto
    /// If true, uses unbanded exact local Gotoh SW instead of banded.
    exact_align: bool = false,
};

pub const Sequence = struct {
    id: []const u8,
    encoded: []const u8,
    reduced: []const u8,
};

pub const Edge = struct {
    /// Representative / center sequence index (longer or equal length).
    a: u32,
    /// Member / target sequence index.
    b: u32,
    seq_id: f64,
    cov_a: f64,
    cov_b: f64,
    score: i32,
    aln_len: u32,
};

pub const ClusterStats = struct {
    n_seqs: usize,
    n_clusters: usize,
    n_kmer_entries: usize,
    n_candidate_edges: usize,
    n_prefilter_passed: usize,
    n_verified_edges: usize,
    k_used: usize,
    mask_span: usize,
    elapsed_ms: f64,
};

pub const ClusterResult = struct {
    /// `assignments[i]` is the representative sequence index for sequence `i`.
    assignments: []u32,
    edges: []Edge,
    stats: ClusterStats,

    pub fn deinit(self: *ClusterResult, allocator: Allocator) void {
        allocator.free(self.assignments);
        allocator.free(self.edges);
        self.* = undefined;
    }
};

const KmerEntry = struct {
    hash: u64,
    seq_len: u32,
    seq_idx: u32,
    pos: u32,
};

const CandEdge = struct {
    center: u32,
    target: u32,
    diag: i32,
};

fn sortKmerEntry(_: void, a: KmerEntry, b: KmerEntry) bool {
    if (a.hash != b.hash) return a.hash < b.hash;
    if (a.seq_len != b.seq_len) return a.seq_len > b.seq_len;
    if (a.seq_idx != b.seq_idx) return a.seq_idx < b.seq_idx;
    return a.pos < b.pos;
}

fn sortCandEdge(_: void, a: CandEdge, b: CandEdge) bool {
    if (a.center != b.center) return a.center < b.center;
    if (a.target != b.target) return a.target < b.target;
    return a.diag < b.diag;
}

pub fn autoK(seq_type: alpha.SeqType, red: alpha.ReducedAlphabet, min_seq_id: f64) usize {
    if (seq_type == .nucleotide) {
        return if (min_seq_id >= 0.9) 17 else if (min_seq_id >= 0.8) 15 else 13;
    }
    return switch (red) {
        .murphy10 => if (min_seq_id >= 0.85) 10 else if (min_seq_id >= 0.6) 8 else 6,
        .mmseqs13 => if (min_seq_id >= 0.85) 9 else if (min_seq_id >= 0.6) 7 else 6,
        .exact => if (min_seq_id >= 0.85) 6 else 5,
    };
}

/// Union-Find with path halving for connected-components clustering.
const UnionFind = struct {
    parent: []u32,
    len_by_idx: []const u32,

    fn find(self: *UnionFind, x_in: u32) u32 {
        var x = x_in;
        while (self.parent[x] != x) {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        return x;
    }

    /// Always keeps the longer sequence (tie: smaller index) as root representative.
    fn unite(self: *UnionFind, a: u32, b: u32) void {
        const ra = self.find(a);
        const rb = self.find(b);
        if (ra == rb) return;
        const la = self.len_by_idx[ra];
        const lb = self.len_by_idx[rb];
        if (la > lb or (la == lb and ra < rb)) {
            self.parent[rb] = ra;
        } else {
            self.parent[ra] = rb;
        }
    }
};

/// Run Linclust O(N) clustering on encoded sequences.
pub fn cluster(
    allocator: Allocator,
    seqs: []const Sequence,
    opts: Options,
    timer_ns_start: u64,
    io: std.Io,
) !ClusterResult {
    const n = seqs.len;
    const assignments = try allocator.alloc(u32, n);
    errdefer allocator.free(assignments);
    for (0..n) |i| assignments[i] = @intCast(i);

    if (n <= 1) {
        const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
        return .{
            .assignments = assignments,
            .edges = try allocator.alloc(Edge, 0),
            .stats = .{
                .n_seqs = n,
                .n_clusters = n,
                .n_kmer_entries = 0,
                .n_candidate_edges = 0,
                .n_prefilter_passed = 0,
                .n_verified_edges = 0,
                .k_used = 0,
                .mask_span = 0,
                .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
            },
        };
    }

    // Build spaced or contiguous k-mer mask.
    const k_used = if (opts.k > 0) opts.k else autoK(opts.seq_type, opts.alphabet, opts.min_seq_id);
    const mask = if (opts.spaced_mask) |pat|
        try alpha.SpacedMask.parse(pat)
    else if (opts.spaced)
        try alpha.SpacedMask.defaultSpaced(k_used)
    else
        try alpha.SpacedMask.contiguous(k_used);

    const base = alpha.reducedBase(opts.seq_type, opts.alphabet);
    const unknown_code: u8 = if (opts.seq_type == .nucleotide)
        alpha.NT_UNKNOWN
    else switch (opts.alphabet) {
        .murphy10 => 10,
        .mmseqs13 => 13,
        .exact => alpha.AA_UNKNOWN,
    };
    const m_per_seq = @max(@as(usize, 1), opts.kmer_per_seq);

    // Step 1: Parallel k-mer extraction into fixed-size slots [n * m_per_seq] then compact.
    const raw_slots = try allocator.alloc(KmerEntry, n * m_per_seq);
    defer allocator.free(raw_slots);
    const counts = try allocator.alloc(u32, n);
    defer allocator.free(counts);

    const ExtractCtx = struct {
        seqs: []const Sequence,
        raw_slots: []KmerEntry,
        counts: []u32,
        mask: *const alpha.SpacedMask,
        base: u64,
        unknown_code: u8,
        m_per_seq: usize,
        allocator: Allocator,

        fn run(ctx: @This(), start: usize, end: usize) void {
            const tmp = ctx.allocator.alloc(alpha.SelectedKmer, ctx.m_per_seq) catch return;
            defer ctx.allocator.free(tmp);
            for (start..end) |i| {
                const s = ctx.seqs[i];
                const cnt = alpha.selectKmers(s.reduced, ctx.mask, ctx.base, ctx.unknown_code, ctx.m_per_seq, tmp);
                ctx.counts[i] = @intCast(cnt);
                const dst = ctx.raw_slots[i * ctx.m_per_seq ..][0..cnt];
                for (0..cnt) |j| {
                    dst[j] = .{
                        .hash = tmp[j].hash,
                        .seq_len = @intCast(s.encoded.len),
                        .seq_idx = @intCast(i),
                        .pos = tmp[j].pos,
                    };
                }
            }
        }
    };

    try commons.thread.parallelForRange(
        allocator,
        n,
        .{ .n_threads = opts.threads, .min_items_per_thread = 64 },
        ExtractCtx{
            .seqs = seqs,
            .raw_slots = raw_slots,
            .counts = counts,
            .mask = &mask,
            .base = base,
            .unknown_code = unknown_code,
            .m_per_seq = m_per_seq,
            .allocator = allocator,
        },
        ExtractCtx.run,
    );

    var total_kmers: usize = 0;
    for (counts) |c| total_kmers += c;
    var entries = try allocator.alloc(KmerEntry, total_kmers);
    defer allocator.free(entries);
    var write_pos: usize = 0;
    for (0..n) |i| {
        const cnt = counts[i];
        @memcpy(entries[write_pos .. write_pos + cnt], raw_slots[i * m_per_seq ..][0..cnt]);
        write_pos += cnt;
    }

    // Step 2: Sort entries by (hash ASC, seq_len DESC, seq_idx ASC).
    std.mem.sortUnstable(KmerEntry, entries, {}, sortKmerEntry);

    // Step 3: Star-graph edge generation (strictly <= total_kmers edges).
    var raw_edges: std.ArrayList(CandEdge) = .empty;
    defer raw_edges.deinit(allocator);
    try raw_edges.ensureTotalCapacity(allocator, total_kmers);

    var gi: usize = 0;
    while (gi < entries.len) {
        var gj = gi + 1;
        while (gj < entries.len and entries[gj].hash == entries[gi].hash) : (gj += 1) {}
        if (gj - gi > 1) {
            const center = entries[gi];
            const c_len = center.seq_len;
            var idx = gi + 1;
            while (idx < gj) : (idx += 1) {
                const member = entries[idx];
                if (member.seq_idx == center.seq_idx) continue;
                const m_len = member.seq_len;
                // Quick length-ratio pre-check for bidirectional coverage mode.
                if (opts.cov_mode == .bidir and @as(f64, @floatFromInt(m_len)) < opts.min_cov * @as(f64, @floatFromInt(c_len))) {
                    continue;
                }
                const diag_i64: i64 = @as(i64, @intCast(member.pos)) - @as(i64, @intCast(center.pos));
                const diag_clamped = std.math.clamp(diag_i64, std.math.minInt(i32), std.math.maxInt(i32));
                raw_edges.appendAssumeCapacity(.{
                    .center = center.seq_idx,
                    .target = member.seq_idx,
                    .diag = @intCast(diag_clamped),
                });
            }
        }
        gi = gj;
    }

    // Group edges by unique (center, target) keeping all candidate diagonals compact.
    std.mem.sortUnstable(CandEdge, raw_edges.items, {}, sortCandEdge);
    const PairGroup = struct {
        center: u32,
        target: u32,
        start: u32,
        count: u32,
    };
    var pair_groups: std.ArrayList(PairGroup) = .empty;
    defer pair_groups.deinit(allocator);
    {
        var pi: usize = 0;
        while (pi < raw_edges.items.len) {
            var pj = pi + 1;
            const c0 = raw_edges.items[pi].center;
            const t0 = raw_edges.items[pi].target;
            while (pj < raw_edges.items.len and raw_edges.items[pj].center == c0 and raw_edges.items[pj].target == t0) : (pj += 1) {}
            try pair_groups.append(allocator, .{
                .center = c0,
                .target = t0,
                .start = @intCast(pi),
                .count = @intCast(pj - pi),
            });
            pi = pj;
        }
    }

    // Step 4 & 5: Parallel SIMD ungapped diagonal prefilter + banded Gotoh SW.
    const scoring = aln.ScoringParams.defaultFor(opts.seq_type);
    const n_pairs = pair_groups.items.len;
    const maybe_edges = try allocator.alloc(?Edge, n_pairs);
    defer allocator.free(maybe_edges);
    @memset(maybe_edges, null);

    var prefilter_passed_atom = std.atomic.Value(usize).init(0);

    const VerifyCtx = struct {
        seqs: []const Sequence,
        raw_edges: []const CandEdge,
        pair_groups: []const PairGroup,
        maybe_edges: []?Edge,
        scoring: aln.ScoringParams,
        opts: Options,
        prefilter_passed: *std.atomic.Value(usize),
        allocator: Allocator,

        fn run(ctx: @This(), start: usize, end: usize) void {
            var scratch = aln.Scratch.init(ctx.allocator);
            defer scratch.deinit();
            var local_passed: usize = 0;

            for (start..end) |pi| {
                const pg = ctx.pair_groups[pi];
                const q = ctx.seqs[pg.center].encoded;
                const t = ctx.seqs[pg.target].encoded;
                const cands = ctx.raw_edges[pg.start .. pg.start + pg.count];

                // Pick the best diagonal via NEON/SIMD ungapped scan.
                var best_diag: i64 = cands[0].diag;
                var best_ug: aln.UngappedResult = .{ .best_score = -1, .matches = 0, .overlap_len = 0 };
                var prev_diag: i64 = std.math.maxInt(i64);
                for (cands) |ce| {
                    const d: i64 = ce.diag;
                    if (d == prev_diag) continue;
                    prev_diag = d;
                    const ug = aln.ungappedDiagonal(q, t, d, ctx.scoring);
                    if (ug.best_score > best_ug.best_score or
                        (ug.best_score == best_ug.best_score and ug.matches > best_ug.matches))
                    {
                        best_ug = ug;
                        best_diag = d;
                    }
                }

                // Permissive ungapped threshold so sensitivity remains high.
                const min_ug: i32 = if (ctx.opts.min_ungapped_score > 0)
                    ctx.opts.min_ungapped_score
                else if (ctx.scoring.seq_type == .nucleotide)
                    @max(8, @as(i32, @intFromFloat(@as(f64, @floatFromInt(@min(q.len, t.len))) * ctx.opts.min_seq_id * 0.2)))
                else
                    @max(15, @as(i32, @intFromFloat(@as(f64, @floatFromInt(@min(q.len, t.len))) * ctx.opts.min_seq_id * 0.35)));

                if (best_ug.best_score < min_ug) continue;
                local_passed += 1;

                const band_use: usize = if (ctx.opts.exact_align) 0 else ctx.opts.band;
                const res = aln.gotohLocalBanded(&scratch, q, t, best_diag, band_use, ctx.scoring) catch continue;
                if (res.aln_len == 0) continue;
                const sid = res.seqId();
                if (sid < ctx.opts.min_seq_id) continue;
                if (!ctx.opts.cov_mode.passes(res, q.len, t.len, ctx.opts.min_cov)) continue;

                ctx.maybe_edges[pi] = .{
                    .a = pg.center,
                    .b = pg.target,
                    .seq_id = sid,
                    .cov_a = res.qCov(q.len),
                    .cov_b = res.tCov(t.len),
                    .score = res.score,
                    .aln_len = res.aln_len,
                };
            }
            _ = ctx.prefilter_passed.fetchAdd(local_passed, .monotonic);
        }
    };

    try commons.thread.parallelForRange(
        allocator,
        n_pairs,
        .{ .n_threads = opts.threads, .min_items_per_thread = 32 },
        VerifyCtx{
            .seqs = seqs,
            .raw_edges = raw_edges.items,
            .pair_groups = pair_groups.items,
            .maybe_edges = maybe_edges,
            .scoring = scoring,
            .opts = opts,
            .prefilter_passed = &prefilter_passed_atom,
            .allocator = allocator,
        },
        VerifyCtx.run,
    );

    var verified_edges: std.ArrayList(Edge) = .empty;
    errdefer verified_edges.deinit(allocator);
    for (maybe_edges) |me| {
        if (me) |e| try verified_edges.append(allocator, e);
    }

    // Step 6: Clustering (set cover or connected components).
    const len_by_idx = try allocator.alloc(u32, n);
    defer allocator.free(len_by_idx);
    for (0..n) |i| len_by_idx[i] = @intCast(seqs[i].encoded.len);

    if (opts.cluster_mode == .connected) {
        var uf = UnionFind{ .parent = assignments, .len_by_idx = len_by_idx };
        for (verified_edges.items) |e| uf.unite(e.a, e.b);
        for (0..n) |i| assignments[i] = uf.find(@intCast(i));
    } else {
        // Greedy set-cover: build undirected adjacency from verified edges,
        // rank nodes by (degree DESC, length DESC, idx ASC), greedily assign uncovered neighbors.
        const deg = try allocator.alloc(u32, n);
        defer allocator.free(deg);
        @memset(deg, 0);
        for (verified_edges.items) |e| {
            deg[e.a] += 1;
            deg[e.b] += 1;
        }
        const offsets = try allocator.alloc(usize, n + 1);
        defer allocator.free(offsets);
        offsets[0] = 0;
        for (0..n) |i| offsets[i + 1] = offsets[i] + deg[i];
        const adj = try allocator.alloc(u32, offsets[n]);
        defer allocator.free(adj);
        const cur = try allocator.alloc(usize, n);
        defer allocator.free(cur);
        @memcpy(cur, offsets[0..n]);
        for (verified_edges.items) |e| {
            adj[cur[e.a]] = e.b;
            cur[e.a] += 1;
            adj[cur[e.b]] = e.a;
            cur[e.b] += 1;
        }

        const order = try allocator.alloc(u32, n);
        defer allocator.free(order);
        for (0..n) |i| order[i] = @intCast(i);

        const OrderCtx = struct { deg: []const u32, lens: []const u32 };
        std.mem.sortUnstable(u32, order, OrderCtx{ .deg = deg, .lens = len_by_idx }, struct {
            fn lt(ctx: OrderCtx, a: u32, b: u32) bool {
                // Prefer longer sequences for ties, higher degree first (MMseqs2 greedy set-cover).
                if (ctx.deg[a] != ctx.deg[b]) return ctx.deg[a] > ctx.deg[b];
                if (ctx.lens[a] != ctx.lens[b]) return ctx.lens[a] > ctx.lens[b];
                return a < b;
            }
        }.lt);

        const assigned = try allocator.alloc(bool, n);
        defer allocator.free(assigned);
        @memset(assigned, false);

        for (order) |u| {
            if (assigned[u]) continue;
            assigned[u] = true;
            assignments[u] = u;
            for (adj[offsets[u]..offsets[u + 1]]) |v| {
                if (!assigned[v]) {
                    assigned[v] = true;
                    assignments[v] = u;
                }
            }
        }
    }

    // Count unique clusters.
    var n_clusters: usize = 0;
    for (0..n) |i| {
        if (assignments[i] == @as(u32, @intCast(i))) n_clusters += 1;
    }

    const n_verified = verified_edges.items.len;
    const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
    return .{
        .assignments = assignments,
        .edges = try verified_edges.toOwnedSlice(allocator),
        .stats = .{
            .n_seqs = n,
            .n_clusters = n_clusters,
            .n_kmer_entries = total_kmers,
            .n_candidate_edges = n_pairs,
            .n_prefilter_passed = prefilter_passed_atom.load(.monotonic),
            .n_verified_edges = n_verified,
            .k_used = mask.weight,
            .mask_span = mask.span,
            .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
        },
    };
}

test "linclust clusters identical and mutated protein families accurately" {
    const alloc = std.testing.allocator;
    const base_seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL";
    var mut_buf: [base_seq.len]u8 = undefined;
    @memcpy(&mut_buf, base_seq);
    // ~6% divergence (20 substitutions)
    var p: usize = 5;
    var cnt: usize = 0;
    while (cnt < 20 and p < mut_buf.len) : ({
        p += 15;
        cnt += 1;
    }) {
        mut_buf[p] = if (mut_buf[p] == 'A') 'G' else 'A';
    }
    const unrelated = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";

    const raws = [_][]const u8{ base_seq, &mut_buf, unrelated };
    var seqs: [3]Sequence = undefined;
    for (0..3) |i| {
        const enc = try alpha.encodeProtein(alloc, raws[i]);
        const red = try alpha.encodeReduced(alloc, enc, .protein, .murphy10);
        seqs[i] = .{ .id = "s", .encoded = enc, .reduced = red };
    }
    defer {
        for (seqs) |s| {
            alloc.free(s.encoded);
            alloc.free(s.reduced);
        }
    }

    var res = try cluster(alloc, &seqs, .{
        .seq_type = .protein,
        .alphabet = .murphy10,
        .min_seq_id = 0.85,
        .min_cov = 0.8,
        .threads = 2,
    }, 0, std.testing.io);
    defer res.deinit(alloc);

    try std.testing.expectEqual(@as(usize, 2), res.stats.n_clusters);
    try std.testing.expectEqual(res.assignments[0], res.assignments[1]);
    try std.testing.expect(res.assignments[0] != res.assignments[2]);
}
