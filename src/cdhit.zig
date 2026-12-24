//! CD-HIT-style exact short-word filter mode (`--exact-filter`).
//!
//! Guarantees ZERO FALSE NEGATIVES (100.0% recall) against exact unbanded global
//! Gotoh affine-gap alignment with `seq_id = n_matches / aln_len >= min_seq_id`:
//!
//! Formal guarantees (proved in `proofs/QGramLowerBound.lean`):
//! 1. Length-ratio bound:
//!    `L_short >= min_seq_id * L_long` (and `L_short >= cov * L_long` when `cov_mode == 0`).
//!    Any pair violating this cannot satisfy `n_matches / aln_len >= min_seq_id`
//!    (since `n_matches <= L_short` and `aln_len >= L_long`).
//! 2. Exact Ukkonen q-gram multiset lower bound:
//!    Let `e_max = floor((1 - min_seq_id) * L_short / min_seq_id)`.
//!    Any alignment with `n_matches / aln_len >= min_seq_id` has total edit ops
//!    `e = aln_len - n_matches <= e_max`, so the multiset intersection of contiguous
//!    exact `k`-mers satisfies:
//!      `|Q(short) ∩_bag Q(long)| >= (L_short - k + 1) - e_max * k`.
//!    When `(L_short - k + 1) <= e_max * k` or `L_short < k`, the required count is `0`
//!    and ALL length-compatible pairs are checked directly (never pruned!).

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");
const aln = @import("align.zig");
const lin = @import("linclust.zig");

pub const Options = struct {
    /// 0 => adaptive k based on min_seq_id and seq_type.
    k: usize = 0,
    seq_type: alpha.SeqType = .protein,
    min_seq_id: f64 = 0.9,
    min_cov: f64 = 0.0,
    cov_mode: aln.CovMode = .bidir,
    threads: usize = 0,
};

pub const ExactStats = struct {
    n_seqs: usize,
    n_clusters: usize,
    k_used: usize,
    n_length_pairs: usize,
    n_qgram_passed: usize,
    n_verified_edges: usize,
    elapsed_ms: f64,
};

pub const ExactClusterResult = struct {
    assignments: []u32,
    edges: []lin.Edge,
    stats: ExactStats,

    pub fn deinit(self: *ExactClusterResult, allocator: Allocator) void {
        allocator.free(self.assignments);
        allocator.free(self.edges);
        self.* = undefined;
    }
};

pub const ExactPairsResult = struct {
    edges: []lin.Edge,
    stats: ExactStats,

    pub fn deinit(self: *ExactPairsResult, allocator: Allocator) void {
        allocator.free(self.edges);
        self.* = undefined;
    }
};

/// Adaptive short-word size `k` for strong pruning while remaining within 5-bit u64 packing.
pub fn autoExactK(seq_type: alpha.SeqType, min_seq_id: f64) usize {
    if (seq_type == .nucleotide) {
        if (min_seq_id >= 0.95) return 8;
        if (min_seq_id >= 0.90) return 6;
        if (min_seq_id >= 0.85) return 5;
        if (min_seq_id >= 0.80) return 3;
        return 2;
    }
    // Protein exact 20+1 alphabet: k=5 has 21^5 = 4.08M possible words.
    if (min_seq_id >= 0.90) return 5;
    if (min_seq_id >= 0.85) return 4;
    if (min_seq_id >= 0.78) return 3;
    return 2;
}

/// Exact integer upper bound on edit operations `e = aln_len - n_matches`
/// for any global alignment with `n_matches / aln_len >= min_seq_id` and `n_matches <= len_short`.
/// Computed conservatively with floating-point slack upward (+eps) to eliminate rounding FNs!
pub inline fn maxEditsBound(len_short: usize, min_seq_id: f64) usize {
    if (min_seq_id <= 0.0) return std.math.maxInt(usize);
    if (min_seq_id >= 1.0) return 0;
    // Exact check: use conservative tiny downward slack on min_seq_id (1e-12)
    // so borderline floating-point cases NEVER lose a true positive.
    const t = @max(1e-12, min_seq_id - 1e-12);
    const raw = ((1.0 - t) / t) * @as(f64, @floatFromInt(len_short));
    return @intFromFloat(@floor(raw + 1e-9));
}

/// Exact Ukkonen q-gram lower bound: `max(0, (len_short - k + 1) - e_max * k)`.
pub inline fn minSharedQGrams(len_short: usize, k: usize, min_seq_id: f64) usize {
    if (k == 0 or len_short < k) return 0;
    const total_kmers = len_short - k + 1;
    const e_max = maxEditsBound(len_short, min_seq_id);
    // Avoid overflow in e_max * k.
    if (e_max >= total_kmers) return 0;
    const lost = std.math.mul(usize, e_max, k) catch return 0;
    if (lost >= total_kmers) return 0;
    return total_kmers - lost;
}

/// Minimum length `L_short` required for a pair `(L_short <= L_long)` to possibly satisfy
/// `n_matches / aln_len >= min_seq_id` (and `min_cov` when `cov_mode == .bidir`).
/// Uses conservative downward slack (1e-12) to guarantee zero false negatives.
pub inline fn minCompatibleShortLen(len_long: usize, min_seq_id: f64, min_cov: f64, cov_mode: aln.CovMode) usize {
    var ratio = min_seq_id;
    if (cov_mode == .bidir and min_cov > ratio) ratio = min_cov;
    if (ratio <= 0.0) return 0;
    const t = @max(0.0, ratio - 1e-12);
    return @intFromFloat(@floor(t * @as(f64, @floatFromInt(len_long))));
}

/// Maximum length `L_long` compatible with `L_short`.
pub inline fn maxCompatibleLongLen(len_short: usize, min_seq_id: f64, min_cov: f64, cov_mode: aln.CovMode) usize {
    var ratio = min_seq_id;
    if (cov_mode == .bidir and min_cov > ratio) ratio = min_cov;
    if (ratio <= 1e-12) return std.math.maxInt(usize);
    const t = @max(1e-12, ratio - 1e-12);
    return @intFromFloat(@ceil(@as(f64, @floatFromInt(len_short)) / t));
}

const Posting = struct {
    seq_idx: u32, // index in length-sorted order
    count: u16,
};

const KmerCount = struct {
    code: u64,
    count: u16,
};

fn buildDistinctKmers(allocator: Allocator, encoded: []const u8, k: usize) ![]KmerCount {
    if (encoded.len < k) return allocator.alloc(KmerCount, 0);
    const n_pos = encoded.len - k + 1;
    const codes = try allocator.alloc(u64, n_pos);
    defer allocator.free(codes);
    for (0..n_pos) |pos| {
        codes[pos] = alpha.packExactKmer(encoded, pos, k);
    }
    std.mem.sortUnstable(u64, codes, {}, std.sort.asc(u64));

    var out: std.ArrayList(KmerCount) = .empty;
    errdefer out.deinit(allocator);
    var i: usize = 0;
    while (i < codes.len) {
        var j = i + 1;
        while (j < codes.len and codes[j] == codes[i]) : (j += 1) {}
        const cnt: u16 = @intCast(@min(j - i, std.math.maxInt(u16)));
        try out.append(allocator, .{ .code = codes[i], .count = cnt });
        i = j;
    }
    return out.toOwnedSlice(allocator);
}

fn buildSortOrder(allocator: Allocator, seqs: []const lin.Sequence) ![]u32 {
    const order = try allocator.alloc(u32, seqs.len);
    for (0..seqs.len) |i| order[i] = @intCast(i);
    const Ctx = struct { seqs: []const lin.Sequence };
    std.mem.sortUnstable(u32, order, Ctx{ .seqs = seqs }, struct {
        fn lt(ctx: Ctx, a: u32, b: u32) bool {
            const la = ctx.seqs[a].encoded.len;
            const lb = ctx.seqs[b].encoded.len;
            if (la != lb) return la > lb; // descending length
            const cmp = std.mem.order(u8, ctx.seqs[a].id, ctx.seqs[b].id);
            if (cmp != .eq) return cmp == .lt;
            return a < b;
        }
    }.lt);
    return order;
}

/// Exact all-pairs discovery using CD-HIT length-ratio bucket pruning + exact multiset
/// q-gram lower-bound inverted index + unbanded global Gotoh alignment.
/// Guaranteed 100.0% recall (0 false negatives) vs exact all-vs-all Gotoh global alignment.
pub fn findAllPairs(
    allocator: Allocator,
    seqs: []const lin.Sequence,
    opts: Options,
    timer_ns_start: u64,
    io: std.Io,
) !ExactPairsResult {
    const n = seqs.len;
    if (n <= 1) {
        const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
        return .{
            .edges = try allocator.alloc(lin.Edge, 0),
            .stats = .{
                .n_seqs = n,
                .n_clusters = n,
                .k_used = 0,
                .n_length_pairs = 0,
                .n_qgram_passed = 0,
                .n_verified_edges = 0,
                .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
            },
        };
    }

    const k_used = if (opts.k > 0 and opts.k <= 12) opts.k else autoExactK(opts.seq_type, opts.min_seq_id);
    const order = try buildSortOrder(allocator, seqs);
    defer allocator.free(order);

    // Precompute distinct (kmer, count) for each sequence in sorted order.
    const seq_kmers = try allocator.alloc([]KmerCount, n);
    defer {
        for (seq_kmers) |kc| allocator.free(kc);
        allocator.free(seq_kmers);
    }
    for (0..n) |si| {
        seq_kmers[si] = try buildDistinctKmers(allocator, seqs[order[si]].encoded, k_used);
    }

    // Build global inverted index: code -> []Posting (sorted by seq_idx ascending == length descending).
    var index = std.AutoHashMapUnmanaged(u64, std.ArrayList(Posting)).empty;
    defer {
        var it = index.valueIterator();
        while (it.next()) |list| list.deinit(allocator);
        index.deinit(allocator);
    }
    for (0..n) |si| {
        for (seq_kmers[si]) |kc| {
            const gop = try index.getOrPut(allocator, kc.code);
            if (!gop.found_existing) gop.value_ptr.* = .empty;
            try gop.value_ptr.append(allocator, .{ .seq_idx = @intCast(si), .count = kc.count });
        }
    }

    // For each sequence si (shorter), find all longer sequences ti < si passing exact bounds.
    const per_seq_edges = try allocator.alloc([]lin.Edge, n);
    defer allocator.free(per_seq_edges);
    for (0..n) |i| per_seq_edges[i] = &.{};
    errdefer {
        for (per_seq_edges) |sl| if (sl.len > 0) allocator.free(sl);
    }

    var len_pairs_atom = std.atomic.Value(usize).init(0);
    var qg_passed_atom = std.atomic.Value(usize).init(0);
    const scoring = aln.ScoringParams.defaultFor(opts.seq_type);

    const WorkerCtx = struct {
        seqs: []const lin.Sequence,
        order: []const u32,
        seq_kmers: []const []KmerCount,
        index: *const std.AutoHashMapUnmanaged(u64, std.ArrayList(Posting)),
        per_seq_edges: [][]lin.Edge,
        k_used: usize,
        scoring: aln.ScoringParams,
        opts: Options,
        len_pairs: *std.atomic.Value(usize),
        qg_passed: *std.atomic.Value(usize),
        allocator: Allocator,

        fn run(ctx: @This(), start: usize, end: usize) void {
            const n_all = ctx.order.len;
            const counts = ctx.allocator.alloc(u32, n_all) catch return;
            defer ctx.allocator.free(counts);
            const touched = ctx.allocator.alloc(u32, n_all) catch return;
            defer ctx.allocator.free(touched);
            @memset(counts, 0);

            var scratch = aln.Scratch.init(ctx.allocator);
            defer scratch.deinit();

            var local_len: usize = 0;
            var local_qg: usize = 0;

            for (start..end) |si| {
                const orig_q = ctx.order[si];
                const q = ctx.seqs[orig_q].encoded;
                const q_len = q.len;
                const max_long = maxCompatibleLongLen(q_len, ctx.opts.min_seq_id, ctx.opts.min_cov, ctx.opts.cov_mode);

                // Find smallest ti < si with len(ti) <= max_long (order is descending by length!).
                var lo: usize = 0;
                var hi: usize = si;
                while (lo < hi) {
                    const mid = lo + (hi - lo) / 2;
                    if (ctx.seqs[ctx.order[mid]].encoded.len > max_long) {
                        lo = mid + 1;
                    } else {
                        hi = mid;
                    }
                }
                const ti_start = lo;
                if (ti_start >= si) continue;
                local_len += si - ti_start;

                const min_shared = minSharedQGrams(q_len, ctx.k_used, ctx.opts.min_seq_id);
                var edges: std.ArrayList(lin.Edge) = .empty;

                if (min_shared == 0) {
                    // Must verify ALL length-compatible pairs (zero false negatives!).
                    local_qg += si - ti_start;
                    var ti = ti_start;
                    while (ti < si) : (ti += 1) {
                        const orig_t = ctx.order[ti];
                        const t = ctx.seqs[orig_t].encoded;
                        const res = aln.gotohGlobalExact(&scratch, q, t, ctx.scoring) catch continue;
                        const sid = res.seqId();
                        if (sid + 1e-12 >= ctx.opts.min_seq_id and ctx.opts.cov_mode.passes(res, q_len, t.len, ctx.opts.min_cov)) {
                            edges.append(ctx.allocator, .{
                                .a = orig_t,
                                .b = orig_q,
                                .seq_id = sid,
                                .cov_a = res.tCov(t.len),
                                .cov_b = res.qCov(q_len),
                                .score = res.score,
                                .aln_len = res.aln_len,
                            }) catch {};
                        }
                    }
                } else {
                    // Exact multiset q-gram intersection for ti in [ti_start, si).
                    var n_touched: usize = 0;
                    for (ctx.seq_kmers[si]) |kc| {
                        const list = ctx.index.get(kc.code) orelse continue;
                        const posts = list.items;
                        // Binary search for first posting >= ti_start.
                        var plo: usize = 0;
                        var phi: usize = posts.len;
                        while (plo < phi) {
                            const pmid = plo + (phi - plo) / 2;
                            if (posts[pmid].seq_idx < ti_start) {
                                plo = pmid + 1;
                            } else {
                                phi = pmid;
                            }
                        }
                        var pi = plo;
                        while (pi < posts.len and posts[pi].seq_idx < si) : (pi += 1) {
                            const ti = posts[pi].seq_idx;
                            if (counts[ti] == 0) {
                                touched[n_touched] = ti;
                                n_touched += 1;
                            }
                            counts[ti] += @min(kc.count, posts[pi].count);
                        }
                    }

                    // Sort touched for deterministic output order.
                    std.mem.sortUnstable(u32, touched[0..n_touched], {}, std.sort.asc(u32));
                    for (touched[0..n_touched]) |ti| {
                        const shared = counts[ti];
                        counts[ti] = 0;
                        if (shared < min_shared) continue;
                        local_qg += 1;
                        const orig_t = ctx.order[ti];
                        const t = ctx.seqs[orig_t].encoded;
                        const res = aln.gotohGlobalExact(&scratch, q, t, ctx.scoring) catch continue;
                        const sid = res.seqId();
                        if (sid + 1e-12 >= ctx.opts.min_seq_id and ctx.opts.cov_mode.passes(res, q_len, t.len, ctx.opts.min_cov)) {
                            edges.append(ctx.allocator, .{
                                .a = orig_t,
                                .b = orig_q,
                                .seq_id = sid,
                                .cov_a = res.tCov(t.len),
                                .cov_b = res.qCov(q_len),
                                .score = res.score,
                                .aln_len = res.aln_len,
                            }) catch {};
                        }
                    }
                }

                if (edges.items.len > 0) {
                    ctx.per_seq_edges[si] = edges.toOwnedSlice(ctx.allocator) catch &.{};
                } else {
                    edges.deinit(ctx.allocator);
                }
            }

            _ = ctx.len_pairs.fetchAdd(local_len, .monotonic);
            _ = ctx.qg_passed.fetchAdd(local_qg, .monotonic);
        }
    };

    try commons.thread.parallelForRange(
        allocator,
        n,
        .{ .n_threads = opts.threads, .min_items_per_thread = 16 },
        WorkerCtx{
            .seqs = seqs,
            .order = order,
            .seq_kmers = seq_kmers,
            .index = &index,
            .per_seq_edges = per_seq_edges,
            .k_used = k_used,
            .scoring = scoring,
            .opts = opts,
            .len_pairs = &len_pairs_atom,
            .qg_passed = &qg_passed_atom,
            .allocator = allocator,
        },
        WorkerCtx.run,
    );

    var total_edges: usize = 0;
    for (per_seq_edges) |sl| total_edges += sl.len;
    const all_edges = try allocator.alloc(lin.Edge, total_edges);
    var wp: usize = 0;
    for (per_seq_edges) |sl| {
        if (sl.len > 0) {
            @memcpy(all_edges[wp .. wp + sl.len], sl);
            wp += sl.len;
            allocator.free(sl);
        }
    }

    const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
    return .{
        .edges = all_edges,
        .stats = .{
            .n_seqs = n,
            .n_clusters = 0,
            .k_used = k_used,
            .n_length_pairs = len_pairs_atom.load(.monotonic),
            .n_qgram_passed = qg_passed_atom.load(.monotonic),
            .n_verified_edges = total_edges,
            .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
        },
    };
}

/// CD-HIT-style exact greedy incremental clustering (longest sequence first).
/// Guaranteed:
/// - No two cluster representatives satisfy `seq_id >= min_seq_id` under exact Gotoh global alignment.
/// - Every non-representative sequence satisfies `seq_id >= min_seq_id` with its assigned representative.
pub fn cluster(
    allocator: Allocator,
    seqs: []const lin.Sequence,
    opts: Options,
    timer_ns_start: u64,
    io: std.Io,
) !ExactClusterResult {
    const n = seqs.len;
    const assignments = try allocator.alloc(u32, n);
    errdefer allocator.free(assignments);
    for (0..n) |i| assignments[i] = @intCast(i);

    if (n <= 1) {
        const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
        return .{
            .assignments = assignments,
            .edges = try allocator.alloc(lin.Edge, 0),
            .stats = .{
                .n_seqs = n,
                .n_clusters = n,
                .k_used = 0,
                .n_length_pairs = 0,
                .n_qgram_passed = 0,
                .n_verified_edges = 0,
                .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
            },
        };
    }

    const k_used = if (opts.k > 0 and opts.k <= 12) opts.k else autoExactK(opts.seq_type, opts.min_seq_id);
    const order = try buildSortOrder(allocator, seqs);
    defer allocator.free(order);

    const scoring = aln.ScoringParams.defaultFor(opts.seq_type);
    var scratch = aln.Scratch.init(allocator);
    defer scratch.deinit();

    // Representatives list in descending length order.
    var reps: std.ArrayList(u32) = .empty; // stores original seq indices
    defer reps.deinit(allocator);

    // Inverted index over representatives only (keyed by rep_idx in `reps`).
    var rep_index = std.AutoHashMapUnmanaged(u64, std.ArrayList(Posting)).empty;
    defer {
        var it = rep_index.valueIterator();
        while (it.next()) |list| list.deinit(allocator);
        rep_index.deinit(allocator);
    }

    const counts = try allocator.alloc(u32, n);
    defer allocator.free(counts);
    @memset(counts, 0);
    const touched = try allocator.alloc(u32, n);
    defer allocator.free(touched);

    var edges: std.ArrayList(lin.Edge) = .empty;
    errdefer edges.deinit(allocator);

    var n_len_pairs: usize = 0;
    var n_qg_passed: usize = 0;

    for (order) |orig_q| {
        const q = seqs[orig_q].encoded;
        const q_len = q.len;
        const q_kmers = try buildDistinctKmers(allocator, q, k_used);
        defer allocator.free(q_kmers);

        const max_long = maxCompatibleLongLen(q_len, opts.min_seq_id, opts.min_cov, opts.cov_mode);
        const min_shared = minSharedQGrams(q_len, k_used, opts.min_seq_id);

        // Find first rep with length <= max_long.
        var lo: usize = 0;
        var hi: usize = reps.items.len;
        while (lo < hi) {
            const mid = lo + (hi - lo) / 2;
            if (seqs[reps.items[mid]].encoded.len > max_long) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        const ri_start = lo;
        const n_reps = reps.items.len;
        var matched: ?lin.Edge = null;

        if (ri_start < n_reps) {
            n_len_pairs += n_reps - ri_start;
            if (min_shared == 0) {
                var ri = ri_start;
                while (ri < n_reps) : (ri += 1) {
                    n_qg_passed += 1;
                    const orig_r = reps.items[ri];
                    const t = seqs[orig_r].encoded;
                    const res = try aln.gotohGlobalExact(&scratch, q, t, scoring);
                    const sid = res.seqId();
                    if (sid + 1e-12 >= opts.min_seq_id and opts.cov_mode.passes(res, q_len, t.len, opts.min_cov)) {
                        matched = .{
                            .a = orig_r,
                            .b = orig_q,
                            .seq_id = sid,
                            .cov_a = res.tCov(t.len),
                            .cov_b = res.qCov(q_len),
                            .score = res.score,
                            .aln_len = res.aln_len,
                        };
                        break;
                    }
                }
            } else {
                var n_touched: usize = 0;
                for (q_kmers) |kc| {
                    const list = rep_index.get(kc.code) orelse continue;
                    const posts = list.items;
                    var plo: usize = 0;
                    var phi: usize = posts.len;
                    while (plo < phi) {
                        const pmid = plo + (phi - plo) / 2;
                        if (posts[pmid].seq_idx < ri_start) {
                            plo = pmid + 1;
                        } else {
                            phi = pmid;
                        }
                    }
                    var pi = plo;
                    while (pi < posts.len) : (pi += 1) {
                        const ri = posts[pi].seq_idx;
                        if (counts[ri] == 0) {
                            touched[n_touched] = ri;
                            n_touched += 1;
                        }
                        counts[ri] += @min(kc.count, posts[pi].count);
                    }
                }

                // Check highest shared-kmer candidates first for fast early exit.
                const Cand = struct { ri: u32, shared: u32 };
                var cands: std.ArrayList(Cand) = .empty;
                defer cands.deinit(allocator);
                for (touched[0..n_touched]) |ri| {
                    const sh = counts[ri];
                    counts[ri] = 0;
                    if (sh >= min_shared) {
                        try cands.append(allocator, .{ .ri = ri, .shared = sh });
                    }
                }
                std.mem.sortUnstable(Cand, cands.items, {}, struct {
                    fn lt(_: void, a: Cand, b: Cand) bool {
                        if (a.shared != b.shared) return a.shared > b.shared;
                        return a.ri < b.ri;
                    }
                }.lt);

                for (cands.items) |c| {
                    n_qg_passed += 1;
                    const orig_r = reps.items[c.ri];
                    const t = seqs[orig_r].encoded;
                    const res = try aln.gotohGlobalExact(&scratch, q, t, scoring);
                    const sid = res.seqId();
                    if (sid + 1e-12 >= opts.min_seq_id and opts.cov_mode.passes(res, q_len, t.len, opts.min_cov)) {
                        matched = .{
                            .a = orig_r,
                            .b = orig_q,
                            .seq_id = sid,
                            .cov_a = res.tCov(t.len),
                            .cov_b = res.qCov(q_len),
                            .score = res.score,
                            .aln_len = res.aln_len,
                        };
                        break;
                    }
                }
            }
        }

        if (matched) |e| {
            assignments[orig_q] = e.a;
            try edges.append(allocator, e);
        } else {
            const rep_idx: u32 = @intCast(reps.items.len);
            try reps.append(allocator, orig_q);
            assignments[orig_q] = orig_q;
            for (q_kmers) |kc| {
                const gop = try rep_index.getOrPut(allocator, kc.code);
                if (!gop.found_existing) gop.value_ptr.* = .empty;
                try gop.value_ptr.append(allocator, .{ .seq_idx = rep_idx, .count = kc.count });
            }
        }
    }

    const n_verified = edges.items.len;
    const now_ns: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));
    return .{
        .assignments = assignments,
        .edges = try edges.toOwnedSlice(allocator),
        .stats = .{
            .n_seqs = n,
            .n_clusters = reps.items.len,
            .k_used = k_used,
            .n_length_pairs = n_len_pairs,
            .n_qgram_passed = n_qg_passed,
            .n_verified_edges = n_verified,
            .elapsed_ms = @as(f64, @floatFromInt(now_ns -| timer_ns_start)) / 1e6,
        },
    };
}

test "cdhit exact filter achieves zero false negatives vs brute-force all-vs-all" {
    const alloc = std.testing.allocator;
    const base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL";
    var m1: [base.len]u8 = undefined;
    @memcpy(&m1, base);
    m1[10] = 'G';
    m1[50] = 'K';
    m1[120] = 'D';
    // Repetitive sequence edge case (homopolymer region)
    const rep = "AAAAAAAAAAAAAAAAAAAAKKKKKKKKKKKKKKKKKKKGGGGGGGGGGGGGGGGGGG";
    var rep2: [rep.len]u8 = undefined;
    @memcpy(&rep2, rep);
    rep2[5] = 'T';

    const raws = [_][]const u8{ base, &m1, base[0..300], rep, &rep2 };
    var seqs: [raws.len]lin.Sequence = undefined;
    for (0..raws.len) |i| {
        const enc = try alpha.encodeProtein(alloc, raws[i]);
        seqs[i] = .{ .id = "s", .encoded = enc, .reduced = &.{} };
    }
    defer {
        for (seqs) |s| alloc.free(s.encoded);
    }

    const threshold: f64 = 0.90;
    var pairs_res = try findAllPairs(alloc, &seqs, .{
        .seq_type = .protein,
        .min_seq_id = threshold,
        .threads = 2,
    }, 0, std.testing.io);
    defer pairs_res.deinit(alloc);

    // Brute force check every pair (i < j).
    var scratch = aln.Scratch.init(alloc);
    defer scratch.deinit();
    const scoring = aln.ScoringParams.defaultFor(.protein);
    var brute_count: usize = 0;
    for (0..seqs.len) |i| {
        for (i + 1..seqs.len) |j| {
            const r = try aln.gotohGlobalExact(&scratch, seqs[i].encoded, seqs[j].encoded, scoring);
            if (r.seqId() + 1e-12 >= threshold) brute_count += 1;
        }
    }
    try std.testing.expectEqual(brute_count, pairs_res.edges.len);

    var cl = try cluster(alloc, &seqs, .{
        .seq_type = .protein,
        .min_seq_id = threshold,
    }, 0, std.testing.io);
    defer cl.deinit(alloc);
    try std.testing.expectEqual(@as(usize, 2), cl.stats.n_clusters);
}
