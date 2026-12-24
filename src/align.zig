//! Alignment kernels:
//! - BLOSUM62 (21x21) and nucleotide scoring matrices.
//! - NEON/SIMD ungapped diagonal prefilter (using `@Vector(16, u8)` + `zbiokit_commons.simd`).
//! - Banded Gotoh affine-gap Smith-Waterman (local alignment for Linclust).
//! - Exact unbanded Gotoh affine-gap global alignment (for CD-HIT `--exact-filter`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");

/// Standard NCBI BLOSUM62 substitution matrix in canonical AA order:
/// A R N D C Q E G H I L K M F P S T W Y V X
pub const blosum62: [21][21]i8 = .{
    .{ 4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, 0 }, // A
    .{ -1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1 }, // R
    .{ -2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, -1 }, // N
    .{ -2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, -1 }, // D
    .{ 0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -2 }, // C
    .{ -1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, -1 }, // Q
    .{ -1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, -1 }, // E
    .{ 0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1 }, // G
    .{ -2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, -1 }, // H
    .{ -1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -1 }, // I
    .{ -1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -1 }, // L
    .{ -1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, -1 }, // K
    .{ -1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -1 }, // M
    .{ -2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -1 }, // F
    .{ -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2 }, // P
    .{ 1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0 }, // S
    .{ 0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, 0 }, // T
    .{ -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -2 }, // W
    .{ -2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -1 }, // Y
    .{ 0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -1 }, // V
    .{ 0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1 }, // X
};

/// Nucleotide scoring matrix (A, C, G, T/U, N): match +2, mismatch -3, N -1.
pub const nt_score: [5][5]i8 = .{
    .{ 2, -3, -3, -3, -1 },
    .{ -3, 2, -3, -3, -1 },
    .{ -3, -3, 2, -3, -1 },
    .{ -3, -3, -3, 2, -1 },
    .{ -1, -1, -1, -1, -1 },
};

pub const ScoringParams = struct {
    seq_type: alpha.SeqType,
    /// Positive gap-open penalty (penalty for first gap char is `gap_open + gap_extend`
    /// in standard Gotoh / affine convention: cost(L) = gap_open + L * gap_extend).
    gap_open: i32,
    gap_extend: i32,

    pub fn defaultFor(seq_type: alpha.SeqType) ScoringParams {
        return switch (seq_type) {
            .nucleotide => .{ .seq_type = .nucleotide, .gap_open = 5, .gap_extend = 2 },
            else => .{ .seq_type = .protein, .gap_open = 11, .gap_extend = 1 },
        };
    }

    pub inline fn subst(self: ScoringParams, a: u8, b: u8) i32 {
        if (self.seq_type == .nucleotide) {
            return nt_score[if (a < 5) a else 4][if (b < 5) b else 4];
        }
        return blosum62[if (a < 21) a else 20][if (b < 21) b else 20];
    }
};

pub const AlignmentResult = struct {
    score: i32,
    n_matches: u32,
    aln_len: u32,
    q_cov_len: u32,
    t_cov_len: u32,

    pub inline fn seqId(self: AlignmentResult) f64 {
        if (self.aln_len == 0) return 0.0;
        return @as(f64, @floatFromInt(self.n_matches)) / @as(f64, @floatFromInt(self.aln_len));
    }

    pub inline fn qCov(self: AlignmentResult, q_len: usize) f64 {
        if (q_len == 0) return 0.0;
        return @as(f64, @floatFromInt(self.q_cov_len)) / @as(f64, @floatFromInt(q_len));
    }

    pub inline fn tCov(self: AlignmentResult, t_len: usize) f64 {
        if (t_len == 0) return 0.0;
        return @as(f64, @floatFromInt(self.t_cov_len)) / @as(f64, @floatFromInt(t_len));
    }
};

/// Coverage mode matching MMseqs2 conventions:
/// - `bidir` (0): both query and target coverage >= min_cov
/// - `target` (1): target coverage >= min_cov
/// - `query` (2): query coverage >= min_cov
pub const CovMode = enum(u8) {
    bidir = 0,
    target = 1,
    query = 2,

    pub fn fromInt(v: u8) ?CovMode {
        return switch (v) {
            0 => .bidir,
            1 => .target,
            2 => .query,
            else => null,
        };
    }

    pub fn passes(self: CovMode, res: AlignmentResult, q_len: usize, t_len: usize, min_cov: f64) bool {
        return switch (self) {
            .bidir => res.qCov(q_len) >= min_cov and res.tCov(t_len) >= min_cov,
            .target => res.tCov(t_len) >= min_cov,
            .query => res.qCov(q_len) >= min_cov,
        };
    }
};

pub const UngappedResult = struct {
    best_score: i32,
    matches: u32,
    overlap_len: u32,
};

/// SIMD-accelerated (NEON on ARM64 / SSE2+ on x86_64) ungapped diagonal scan.
/// Evaluates diagonal `diag = pos_t - pos_q` between query `q` and target `t`.
/// Counts exact matches in 16-lane vectors using `commons.simd.boolMaskToInt`
/// and computes the best Kadane ungapped segment score along that diagonal.
pub fn ungappedDiagonal(
    q: []const u8,
    t: []const u8,
    diag: i64,
    scoring: ScoringParams,
) UngappedResult {
    const q_start: usize = if (diag < 0) @intCast(-diag) else 0;
    const t_start: usize = if (diag > 0) @intCast(diag) else 0;
    if (q_start >= q.len or t_start >= t.len) {
        return .{ .best_score = 0, .matches = 0, .overlap_len = 0 };
    }
    const len = @min(q.len - q_start, t.len - t_start);
    const qs = q[q_start .. q_start + len];
    const ts = t[t_start .. t_start + len];

    var matches: u32 = 0;
    var i: usize = 0;
    while (i + 16 <= len) : (i += 16) {
        const vq: @Vector(16, u8) = qs[i..][0..16].*;
        const vt: @Vector(16, u8) = ts[i..][0..16].*;
        const mask = commons.simd.boolMaskToInt(16, vq == vt);
        matches += @popCount(mask);
    }
    while (i < len) : (i += 1) {
        if (qs[i] == ts[i]) matches += 1;
    }

    // Fast Kadane local ungapped score pass.
    var cur: i32 = 0;
    var best: i32 = 0;
    for (0..len) |k| {
        cur += scoring.subst(qs[k], ts[k]);
        if (cur < 0) cur = 0;
        if (cur > best) best = cur;
    }
    return .{
        .best_score = best,
        .matches = matches,
        .overlap_len = @intCast(len),
    };
}

/// Reusable DP scratch buffers for banded/full Gotoh alignment to avoid per-pair allocations.
pub const Scratch = struct {
    allocator: Allocator,
    // Row arrays for Gotoh (H, E, F) + parallel metadata for (match count, aln_len, q_start, t_start).
    h_prev: []i32 = &.{},
    h_curr: []i32 = &.{},
    e_prev: []i32 = &.{},
    e_curr: []i32 = &.{},
    f_prev: []i32 = &.{},
    f_curr: []i32 = &.{},
    // Backtrack metadata for full global alignment or banded local alignment.
    bt: []u8 = &.{},

    pub fn init(allocator: Allocator) Scratch {
        return .{ .allocator = allocator };
    }

    pub fn deinit(self: *Scratch) void {
        if (self.h_prev.len > 0) self.allocator.free(self.h_prev);
        if (self.h_curr.len > 0) self.allocator.free(self.h_curr);
        if (self.e_prev.len > 0) self.allocator.free(self.e_prev);
        if (self.e_curr.len > 0) self.allocator.free(self.e_curr);
        if (self.f_prev.len > 0) self.allocator.free(self.f_prev);
        if (self.f_curr.len > 0) self.allocator.free(self.f_curr);
        if (self.bt.len > 0) self.allocator.free(self.bt);
        self.* = undefined;
    }

    fn ensureRows(self: *Scratch, width: usize) Allocator.Error!void {
        if (self.h_prev.len >= width) return;
        const new_w = @max(width, if (self.h_prev.len == 0) @as(usize, 256) else self.h_prev.len * 2);
        inline for (.{ "h_prev", "h_curr", "e_prev", "e_curr", "f_prev", "f_curr" }) |field| {
            const old = @field(self, field);
            if (old.len > 0) self.allocator.free(old);
            @field(self, field) = try self.allocator.alloc(i32, new_w);
        }
    }

    fn ensureBt(self: *Scratch, cells: usize) Allocator.Error!void {
        if (self.bt.len >= cells) return;
        if (self.bt.len > 0) self.allocator.free(self.bt);
        self.bt = try self.allocator.alloc(u8, cells);
    }
};

const NEG_INF: i32 = std.math.minInt(i32) / 4;

// Backtrack encoding:
// Low 2 bits (0..1): H source: 0=stop(local), 1=diag(M), 2=up(E=gap in t), 3=left(F=gap in q)
// Bit 2: E came from E_prev (1) vs H_prev-gap_open-gap_extend (0)
// Bit 3: F came from F_prev (1) vs H_prev-gap_open-gap_extend (0)
const H_STOP: u8 = 0;
const H_DIAG: u8 = 1;
const H_UP: u8 = 2;
const H_LEFT: u8 = 3;
const E_EXT: u8 = 4;
const F_EXT: u8 = 8;

/// Banded Gotoh affine-gap Smith-Waterman local alignment around diagonal `diag = t_pos - q_pos`.
/// Band half-width is `band` (total band width `2*band + 1`).
/// When `band == 0` or `t.len <= band`, runs full unbanded Smith-Waterman.
pub fn gotohLocalBanded(
    scratch: *Scratch,
    q: []const u8,
    t: []const u8,
    diag: i64,
    band: usize,
    scoring: ScoringParams,
) Allocator.Error!AlignmentResult {
    const n = q.len;
    const m = t.len;
    if (n == 0 or m == 0) {
        return .{ .score = 0, .n_matches = 0, .aln_len = 0, .q_cov_len = 0, .t_cov_len = 0 };
    }
    const use_full = (band == 0) or (m <= 2 * band + 1);
    const go = scoring.gap_open;
    const ge = scoring.gap_extend;
    const g_first = go + ge;

    if (use_full) {
        const stride = m + 1;
        try scratch.ensureRows(stride);
        try scratch.ensureBt((n + 1) * stride);

        const hp = scratch.h_prev[0..stride];
        const hc = scratch.h_curr[0..stride];
        const ep = scratch.e_prev[0..stride];
        const ec = scratch.e_curr[0..stride];
        const fc = scratch.f_curr[0..stride];
        const bt = scratch.bt[0 .. (n + 1) * stride];

        @memset(hp, 0);
        @memset(ep, NEG_INF);
        @memset(bt[0..stride], H_STOP);

        var best_score: i32 = 0;
        var best_i: usize = 0;
        var best_j: usize = 0;

        for (1..n + 1) |i| {
            const qi = q[i - 1];
            const row_off = i * stride;
            hc[0] = 0;
            ec[0] = NEG_INF;
            fc[0] = NEG_INF;
            bt[row_off] = H_STOP;

            for (1..m + 1) |j| {
                // E: gap in t (coming from i-1, j)
                const e_open = hp[j] - g_first;
                const e_ext = ep[j] - ge;
                var code: u8 = 0;
                const e_val = if (e_ext >= e_open) blk: {
                    code |= E_EXT;
                    break :blk e_ext;
                } else e_open;
                ec[j] = e_val;

                // F: gap in q (coming from i, j-1)
                const f_open = hc[j - 1] - g_first;
                const f_ext = fc[j - 1] - ge;
                const f_val = if (f_ext >= f_open) blk: {
                    code |= F_EXT;
                    break :blk f_ext;
                } else f_open;
                fc[j] = f_val;

                const d_val = hp[j - 1] + scoring.subst(qi, t[j - 1]);
                var h_val: i32 = 0;
                var h_dir: u8 = H_STOP;
                if (d_val > h_val) {
                    h_val = d_val;
                    h_dir = H_DIAG;
                }
                if (e_val > h_val) {
                    h_val = e_val;
                    h_dir = H_UP;
                }
                if (f_val > h_val) {
                    h_val = f_val;
                    h_dir = H_LEFT;
                }
                hc[j] = h_val;
                bt[row_off + j] = code | h_dir;
                if (h_val > best_score) {
                    best_score = h_val;
                    best_i = i;
                    best_j = j;
                }
            }
            @memcpy(hp, hc);
            @memcpy(ep, ec);
        }

        if (best_score <= 0) {
            return .{ .score = 0, .n_matches = 0, .aln_len = 0, .q_cov_len = 0, .t_cov_len = 0 };
        }

        // Traceback from (best_i, best_j)
        var i = best_i;
        var j = best_j;
        var state: u8 = 0; // 0=H, 1=E, 2=F
        var n_matches: u32 = 0;
        var aln_len: u32 = 0;
        while (i > 0 and j > 0) {
            const cell = bt[i * stride + j];
            if (state == 0) {
                const dir = cell & 3;
                if (dir == H_STOP) break;
                if (dir == H_DIAG) {
                    if (q[i - 1] == t[j - 1]) n_matches += 1;
                    aln_len += 1;
                    i -= 1;
                    j -= 1;
                } else if (dir == H_UP) {
                    state = 1;
                } else {
                    state = 2;
                }
            } else if (state == 1) {
                aln_len += 1;
                i -= 1;
                if ((cell & E_EXT) == 0) state = 0;
            } else {
                aln_len += 1;
                j -= 1;
                if ((cell & F_EXT) == 0) state = 0;
            }
        }
        return .{
            .score = best_score,
            .n_matches = n_matches,
            .aln_len = aln_len,
            .q_cov_len = @intCast(best_i - i),
            .t_cov_len = @intCast(best_j - j),
        };
    }

    // Banded local SW: for row i in 1..n, valid j satisfy
    //   center = i + diag, j in [max(1, center - band), min(m, center + band)].
    const band_width = 2 * band + 3; // +2 sentinels
    try scratch.ensureRows(band_width);
    try scratch.ensureBt((n + 1) * band_width);

    const hp = scratch.h_prev[0..band_width];
    const hc = scratch.h_curr[0..band_width];
    const ep = scratch.e_prev[0..band_width];
    const ec = scratch.e_curr[0..band_width];
    const fc = scratch.f_curr[0..band_width];
    const bt = scratch.bt[0 .. (n + 1) * band_width];

    @memset(hp, 0);
    @memset(ep, NEG_INF);
    @memset(bt[0..band_width], H_STOP);

    // Note: slot index s for cell (i, j) is j - (i + diag - band - 1) = (j - i - diag) + band + 1.
    // Diagonal neighbor (i-1, j-1) has the SAME slot index s!
    // Up neighbor (i-1, j) has slot index s + 1!
    // Left neighbor (i, j-1) has slot index s - 1!
    var best_score: i32 = 0;
    var best_i: usize = 0;
    var best_j: usize = 0;

    const b_i64: i64 = @intCast(band);
    for (1..n + 1) |i| {
        const qi = q[i - 1];
        const row_off = i * band_width;
        const center: i64 = @as(i64, @intCast(i)) + diag;
        const j_lo_raw = center - b_i64;
        const j_hi_raw = center + b_i64;

        @memset(hc, 0);
        @memset(ec, NEG_INF);
        @memset(fc, NEG_INF);
        @memset(bt[row_off .. row_off + band_width], H_STOP);

        if (j_hi_raw < 1 or j_lo_raw > @as(i64, @intCast(m))) {
            @memcpy(hp, hc);
            @memcpy(ep, ec);
            continue;
        }
        const j_lo: usize = @intCast(@max(@as(i64, 1), j_lo_raw));
        const j_hi: usize = @intCast(@min(@as(i64, @intCast(m)), j_hi_raw));

        var j = j_lo;
        while (j <= j_hi) : (j += 1) {
            const s: usize = @intCast(@as(i64, @intCast(j)) - center + b_i64 + 1);
            // Up: (i-1, j) -> slot s + 1 (always < band_width because s <= 2*band + 1).
            const e_open = hp[s + 1] - g_first;
            const e_ext = ep[s + 1] - ge;
            var code: u8 = 0;
            const e_val = if (e_ext >= e_open) blk: {
                code |= E_EXT;
                break :blk e_ext;
            } else e_open;
            ec[s] = e_val;

            // Left: (i, j-1) -> slot s - 1 (always >= 0 because s >= 1).
            const f_open = hc[s - 1] - g_first;
            const f_ext = fc[s - 1] - ge;
            const f_val = if (f_ext >= f_open) blk: {
                code |= F_EXT;
                break :blk f_ext;
            } else f_open;
            fc[s] = f_val;

            // Diag: (i-1, j-1) -> slot s.
            const d_val = hp[s] + scoring.subst(qi, t[j - 1]);
            var h_val: i32 = 0;
            var h_dir: u8 = H_STOP;
            if (d_val > h_val) {
                h_val = d_val;
                h_dir = H_DIAG;
            }
            if (e_val > h_val) {
                h_val = e_val;
                h_dir = H_UP;
            }
            if (f_val > h_val) {
                h_val = f_val;
                h_dir = H_LEFT;
            }
            hc[s] = h_val;
            bt[row_off + s] = code | h_dir;
            if (h_val > best_score) {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
        }
        @memcpy(hp, hc);
        @memcpy(ep, ec);
    }

    if (best_score <= 0) {
        return .{ .score = 0, .n_matches = 0, .aln_len = 0, .q_cov_len = 0, .t_cov_len = 0 };
    }

    var i = best_i;
    var j = best_j;
    var state: u8 = 0;
    var n_matches: u32 = 0;
    var aln_len: u32 = 0;
    while (i > 0 and j > 0) {
        const rel = @as(i64, @intCast(j)) - (@as(i64, @intCast(i)) + diag) + b_i64 + 1;
        if (rel < 1 or rel >= @as(i64, @intCast(band_width - 1))) break;
        const s: usize = @intCast(rel);
        const cell = bt[i * band_width + s];
        if (state == 0) {
            const dir = cell & 3;
            if (dir == H_STOP) break;
            if (dir == H_DIAG) {
                if (q[i - 1] == t[j - 1]) n_matches += 1;
                aln_len += 1;
                i -= 1;
                j -= 1;
            } else if (dir == H_UP) {
                state = 1;
            } else {
                state = 2;
            }
        } else if (state == 1) {
            aln_len += 1;
            i -= 1;
            if ((cell & E_EXT) == 0) state = 0;
        } else {
            aln_len += 1;
            j -= 1;
            if ((cell & F_EXT) == 0) state = 0;
        }
    }
    return .{
        .score = best_score,
        .n_matches = n_matches,
        .aln_len = aln_len,
        .q_cov_len = @intCast(best_i - i),
        .t_cov_len = @intCast(best_j - j),
    };
}

/// Exact unbanded Gotoh affine-gap GLOBAL alignment (Needleman-Wunsch with affine gaps).
/// Gap cost for length L >= 1 is `gap_open + L * gap_extend`.
/// Tie-breaking order is fixed and deterministic (DIAG >= UP >= LEFT for H; EXT >= OPEN for E/F)
/// so the Python oracle matches bit-for-bit.
pub fn gotohGlobalExact(
    scratch: *Scratch,
    q: []const u8,
    t: []const u8,
    scoring: ScoringParams,
) Allocator.Error!AlignmentResult {
    const n = q.len;
    const m = t.len;
    if (n == 0 and m == 0) {
        return .{ .score = 0, .n_matches = 0, .aln_len = 0, .q_cov_len = 0, .t_cov_len = 0 };
    }
    const go = scoring.gap_open;
    const ge = scoring.gap_extend;
    const g_first = go + ge;

    if (n == 0) {
        return .{
            .score = -(go + @as(i32, @intCast(m)) * ge),
            .n_matches = 0,
            .aln_len = @intCast(m),
            .q_cov_len = 0,
            .t_cov_len = @intCast(m),
        };
    }
    if (m == 0) {
        return .{
            .score = -(go + @as(i32, @intCast(n)) * ge),
            .n_matches = 0,
            .aln_len = @intCast(n),
            .q_cov_len = @intCast(n),
            .t_cov_len = 0,
        };
    }

    const stride = m + 1;
    try scratch.ensureRows(stride);
    try scratch.ensureBt((n + 1) * stride);

    const hp = scratch.h_prev[0..stride];
    const hc = scratch.h_curr[0..stride];
    const ep = scratch.e_prev[0..stride];
    const ec = scratch.e_curr[0..stride];
    const fc = scratch.f_curr[0..stride];
    const bt = scratch.bt[0 .. (n + 1) * stride];

    hp[0] = 0;
    ep[0] = NEG_INF;
    bt[0] = H_STOP;
    for (1..m + 1) |j| {
        hp[j] = -(go + @as(i32, @intCast(j)) * ge);
        ep[j] = NEG_INF;
        bt[j] = H_LEFT | (if (j > 1) F_EXT else 0);
    }

    for (1..n + 1) |i| {
        const qi = q[i - 1];
        const row_off = i * stride;
        hc[0] = -(go + @as(i32, @intCast(i)) * ge);
        ec[0] = hc[0];
        fc[0] = NEG_INF;
        bt[row_off] = H_UP | (if (i > 1) E_EXT else 0);

        for (1..m + 1) |j| {
            // E: gap in t (vertical move from i-1, j)
            const e_open = hp[j] - g_first;
            const e_ext = ep[j] - ge;
            var code: u8 = 0;
            const e_val = if (e_ext >= e_open) blk: {
                code |= E_EXT;
                break :blk e_ext;
            } else e_open;
            ec[j] = e_val;

            // F: gap in q (horizontal move from i, j-1)
            const f_open = hc[j - 1] - g_first;
            const f_ext = fc[j - 1] - ge;
            const f_val = if (f_ext >= f_open) blk: {
                code |= F_EXT;
                break :blk f_ext;
            } else f_open;
            fc[j] = f_val;

            const d_val = hp[j - 1] + scoring.subst(qi, t[j - 1]);
            var h_val = d_val;
            var h_dir: u8 = H_DIAG;
            if (e_val > h_val) {
                h_val = e_val;
                h_dir = H_UP;
            }
            if (f_val > h_val) {
                h_val = f_val;
                h_dir = H_LEFT;
            }
            hc[j] = h_val;
            bt[row_off + j] = code | h_dir;
        }
        @memcpy(hp, hc);
        @memcpy(ep, ec);
    }

    const final_score = hp[m];
    var i: usize = n;
    var j: usize = m;
    var state: u8 = 0; // 0=H, 1=E, 2=F
    var n_matches: u32 = 0;
    var aln_len: u32 = 0;
    while (i > 0 or j > 0) {
        const cell = bt[i * stride + j];
        if (state == 0) {
            const dir = cell & 3;
            if (dir == H_DIAG and i > 0 and j > 0) {
                if (q[i - 1] == t[j - 1]) n_matches += 1;
                aln_len += 1;
                i -= 1;
                j -= 1;
            } else if (dir == H_UP and i > 0) {
                state = 1;
            } else if (dir == H_LEFT and j > 0) {
                state = 2;
            } else if (i > 0) {
                aln_len += 1;
                i -= 1;
            } else {
                aln_len += 1;
                j -= 1;
            }
        } else if (state == 1) {
            aln_len += 1;
            i -= 1;
            if ((cell & E_EXT) == 0) state = 0;
        } else {
            aln_len += 1;
            j -= 1;
            if ((cell & F_EXT) == 0) state = 0;
        }
    }
    return .{
        .score = final_score,
        .n_matches = n_matches,
        .aln_len = aln_len,
        .q_cov_len = @intCast(n),
        .t_cov_len = @intCast(m),
    };
}

test "ungappedDiagonal detects shifted identical protein segment via SIMD" {
    const alloc = std.testing.allocator;
    const q = try alpha.encodeProtein(alloc, "AAAAAMKTAYIAKQRQISFVKSHFSRQLEERLGL");
    defer alloc.free(q);
    const t = try alpha.encodeProtein(alloc, "MKTAYIAKQRQISFVKSHFSRQLEERLGLCCCCC");
    defer alloc.free(t);

    const scoring = ScoringParams.defaultFor(.protein);
    // q[5..] matches t[0..], so diag = pos_t - pos_q = -5
    const hit = ungappedDiagonal(q, t, -5, scoring);
    const miss = ungappedDiagonal(q, t, 0, scoring);
    try std.testing.expectEqual(@as(u32, 29), hit.matches);
    try std.testing.expect(hit.best_score > 100);
    try std.testing.expect(miss.best_score < hit.best_score);
}

test "gotohLocalBanded and gotohGlobalExact agree on near-identical sequences" {
    const alloc = std.testing.allocator;
    var scratch = Scratch.init(alloc);
    defer scratch.deinit();

    const q = try alpha.encodeProtein(alloc, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSR");
    defer alloc.free(q);
    const t = try alpha.encodeProtein(alloc, "MKTAYIAKQRQISLVKSHFSRQLEERLGLIEVQAPILSR");
    defer alloc.free(t);

    const scoring = ScoringParams.defaultFor(.protein);
    const gl = try gotohGlobalExact(&scratch, q, t, scoring);
    const lb = try gotohLocalBanded(&scratch, q, t, 0, 8, scoring);
    const lf = try gotohLocalBanded(&scratch, q, t, 0, 0, scoring);

    try std.testing.expectEqual(@as(u32, 38), gl.n_matches);
    try std.testing.expectEqual(@as(u32, 39), gl.aln_len);
    try std.testing.expectEqual(lf.score, lb.score);
    try std.testing.expectEqual(lf.n_matches, lb.n_matches);
}
