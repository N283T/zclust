//! Sequence alphabets, reduced protein alphabets (Murphy-10 / MMseqs2-13),
//! spaced k-mer masks, and canonical SplitMix64 minimizer/k-mer hashing.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const SeqType = enum {
    auto,
    protein,
    nucleotide,

    pub fn fromString(s: []const u8) ?SeqType {
        if (std.mem.eql(u8, s, "auto")) return .auto;
        if (std.mem.eql(u8, s, "protein") or std.mem.eql(u8, s, "aa")) return .protein;
        if (std.mem.eql(u8, s, "nucleotide") or std.mem.eql(u8, s, "nt") or std.mem.eql(u8, s, "dna") or std.mem.eql(u8, s, "rna")) return .nucleotide;
        return null;
    }

    pub fn label(self: SeqType) []const u8 {
        return switch (self) {
            .auto => "auto",
            .protein => "protein",
            .nucleotide => "nucleotide",
        };
    }
};

pub const ReducedAlphabet = enum {
    murphy10,
    mmseqs13,
    exact,

    pub fn fromString(s: []const u8) ?ReducedAlphabet {
        if (std.mem.eql(u8, s, "murphy10")) return .murphy10;
        if (std.mem.eql(u8, s, "mmseqs13")) return .mmseqs13;
        if (std.mem.eql(u8, s, "exact") or std.mem.eql(u8, s, "none")) return .exact;
        return null;
    }

    pub fn label(self: ReducedAlphabet) []const u8 {
        return switch (self) {
            .murphy10 => "murphy10",
            .mmseqs13 => "mmseqs13",
            .exact => "exact",
        };
    }
};

/// Canonical 20 amino acid order (BLOSUM62 order):
/// 0:A 1:R 2:N 3:D 4:C 5:Q 6:E 7:G 8:H 9:I 10:L 11:K 12:M 13:F 14:P 15:S 16:T 17:W 18:Y 19:V 20:X
pub const AA_UNKNOWN: u8 = 20;
pub const AA_ALPHA_SIZE: u8 = 21;

/// Canonical nucleotide order:
/// 0:A 1:C 2:G 3:T/U 4:N
pub const NT_UNKNOWN: u8 = 4;
pub const NT_ALPHA_SIZE: u8 = 5;

pub const aa_ascii_to_idx: [256]u8 = blk: {
    var tbl: [256]u8 = @splat(AA_UNKNOWN);
    const order = "ARNDCQEGHILKMFPSTWYV";
    for (order, 0..) |c, i| {
        tbl[c] = @intCast(i);
        tbl[c + 32] = @intCast(i);
    }
    break :blk tbl;
};

pub const nt_ascii_to_idx: [256]u8 = blk: {
    var tbl: [256]u8 = @splat(NT_UNKNOWN);
    tbl['A'] = 0;
    tbl['a'] = 0;
    tbl['C'] = 1;
    tbl['c'] = 1;
    tbl['G'] = 2;
    tbl['g'] = 2;
    tbl['T'] = 3;
    tbl['t'] = 3;
    tbl['U'] = 3;
    tbl['u'] = 3;
    break :blk tbl;
};

/// Murphy-10 reduced amino acid alphabet mapped from canonical AA index (0..20):
/// Groups: {L,V,I,M}, {C}, {A}, {G}, {S,T}, {P}, {F,Y,W}, {E,D,N,Q}, {K,R}, {H}, {X}
pub const murphy10_map: [21]u8 = .{
    2, // A -> 2
    8, // R -> 8
    7, // N -> 7
    7, // D -> 7
    1, // C -> 1
    7, // Q -> 7
    7, // E -> 7
    3, // G -> 3
    9, // H -> 9
    0, // I -> 0
    0, // L -> 0
    8, // K -> 8
    0, // M -> 0
    6, // F -> 6
    5, // P -> 5
    4, // S -> 4
    4, // T -> 4
    6, // W -> 6
    6, // Y -> 6
    0, // V -> 0
    10, // X -> 10
};

/// MMseqs2-13 reduced amino acid alphabet mapped from canonical AA index (0..20):
/// Groups: {A}, {C}, {D,E}, {F,Y}, {G}, {H}, {I,L,V}, {K,R}, {M}, {N,Q}, {P}, {S,T}, {W}, {X}
pub const mmseqs13_map: [21]u8 = .{
    0, // A -> 0
    7, // R -> 7
    9, // N -> 9
    2, // D -> 2
    1, // C -> 1
    9, // Q -> 9
    2, // E -> 2
    4, // G -> 4
    5, // H -> 5
    6, // I -> 6
    6, // L -> 6
    7, // K -> 7
    8, // M -> 8
    3, // F -> 3
    10, // P -> 10
    11, // S -> 11
    11, // T -> 11
    12, // W -> 12
    3, // Y -> 3
    6, // V -> 6
    13, // X -> 13
};

pub fn encodeProtein(allocator: Allocator, raw: []const u8) Allocator.Error![]u8 {
    const out = try allocator.alloc(u8, raw.len);
    for (raw, 0..) |c, i| out[i] = aa_ascii_to_idx[c];
    return out;
}

pub fn encodeNucleotide(allocator: Allocator, raw: []const u8) Allocator.Error![]u8 {
    const out = try allocator.alloc(u8, raw.len);
    for (raw, 0..) |c, i| out[i] = nt_ascii_to_idx[c];
    return out;
}

pub fn encode(allocator: Allocator, raw: []const u8, seq_type: SeqType) Allocator.Error![]u8 {
    return switch (seq_type) {
        .nucleotide => encodeNucleotide(allocator, raw),
        else => encodeProtein(allocator, raw),
    };
}

pub fn encodeReduced(allocator: Allocator, encoded: []const u8, seq_type: SeqType, alpha: ReducedAlphabet) Allocator.Error![]u8 {
    const out = try allocator.alloc(u8, encoded.len);
    if (seq_type == .nucleotide or alpha == .exact) {
        @memcpy(out, encoded);
        return out;
    }
    const tbl: *const [21]u8 = switch (alpha) {
        .murphy10 => &murphy10_map,
        .mmseqs13 => &mmseqs13_map,
        .exact => unreachable,
    };
    for (encoded, 0..) |v, i| {
        out[i] = tbl[if (v < 21) v else AA_UNKNOWN];
    }
    return out;
}

pub fn reducedBase(seq_type: SeqType, alpha: ReducedAlphabet) u64 {
    if (seq_type == .nucleotide) return NT_ALPHA_SIZE;
    return switch (alpha) {
        .murphy10 => 11,
        .mmseqs13 => 14,
        .exact => AA_ALPHA_SIZE,
    };
}

/// Detect whether sequences are predominantly nucleotide (>=95% A/C/G/T/U/N) or protein.
/// Samples up to the first 10,000 residues across input sequences.
pub fn detectSeqType(seqs: []const []const u8) SeqType {
    var total: usize = 0;
    var nt_like: usize = 0;
    for (seqs) |s| {
        for (s) |c| {
            const u = std.ascii.toUpper(c);
            if (u == '-' or u == '.' or u == '*') continue;
            total += 1;
            if (u == 'A' or u == 'C' or u == 'G' or u == 'T' or u == 'U' or u == 'N') nt_like += 1;
            if (total >= 10_000) break;
        }
        if (total >= 10_000) break;
    }
    if (total == 0) return .protein;
    return if (nt_like * 100 >= total * 95) .nucleotide else .protein;
}

/// Spaced k-mer pattern mask: stores offsets of care ('1') positions relative to window start.
pub const SpacedMask = struct {
    /// Window span in sequence coordinates.
    span: usize,
    /// Number of care ('1') positions (weight).
    weight: usize,
    /// Offsets of care positions inside `[0, span)`.
    offsets: [32]u8,

    pub fn contiguous(k: usize) !SpacedMask {
        if (k == 0 or k > 32) return error.InvalidKmerSize;
        var m: SpacedMask = .{ .span = k, .weight = k, .offsets = undefined };
        for (0..k) |i| m.offsets[i] = @intCast(i);
        return m;
    }

    /// Default spaced mask for given weight `k` (adds strategic don't-care gaps).
    pub fn defaultSpaced(k: usize) !SpacedMask {
        if (k == 0 or k > 32) return error.InvalidKmerSize;
        if (k <= 4) return contiguous(k);
        // Classic spaced pattern: keep ends solid, place 1-2 don't-care gaps near middle.
        var m: SpacedMask = .{ .span = 0, .weight = k, .offsets = undefined };
        var pos: usize = 0;
        const g1 = k / 3;
        const g2 = (2 * k) / 3;
        for (0..k) |i| {
            if (i == g1 or (k >= 9 and i == g2)) pos += 1;
            if (pos >= 256) return error.InvalidSpacedMask;
            m.offsets[i] = @intCast(pos);
            pos += 1;
        }
        m.span = pos;
        return m;
    }

    pub fn parse(pattern: []const u8) !SpacedMask {
        if (pattern.len == 0 or pattern.len > 64) return error.InvalidSpacedMask;
        var m: SpacedMask = .{ .span = pattern.len, .weight = 0, .offsets = undefined };
        for (pattern, 0..) |c, i| {
            if (c == '1') {
                if (m.weight >= 32) return error.InvalidSpacedMask;
                m.offsets[m.weight] = @intCast(i);
                m.weight += 1;
            } else if (c != '0') {
                return error.InvalidSpacedMask;
            }
        }
        if (m.weight == 0) return error.InvalidSpacedMask;
        return m;
    }

    pub fn careOffsets(self: *const SpacedMask) []const u8 {
        return self.offsets[0..self.weight];
    }
};

/// SplitMix64 canonical bijective mixer for uniform k-mer hashing.
pub inline fn splitMix64(x_in: u64) u64 {
    var x = x_in +% 0x9e3779b97f4a7c15;
    x = (x ^ (x >> 30)) *% 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) *% 0x94d049bb133111eb;
    return x ^ (x >> 31);
}

/// Extract the canonical 64-bit hash of the spaced k-mer starting at `pos` in `reduced_seq`.
pub inline fn hashSpacedKmer(reduced_seq: []const u8, pos: usize, mask: *const SpacedMask, base: u64) u64 {
    var code: u64 = 0;
    for (mask.careOffsets()) |off| {
        const v: u64 = reduced_seq[pos + off];
        code = code *% base +% v;
    }
    // Mix in weight & base via SplitMix64; deterministic across platforms.
    return splitMix64(code ^ (@as(u64, @intCast(mask.weight)) *% 0x517cc1b727220a95));
}

pub const SelectedKmer = struct {
    hash: u64,
    pos: u32,
};

/// Check if a spaced k-mer at `pos` is a homopolymer (all care positions identical).
pub inline fn isHomopolymer(reduced_seq: []const u8, pos: usize, mask: *const SpacedMask) bool {
    const offs = mask.careOffsets();
    const first = reduced_seq[pos + offs[0]];
    for (offs[1..]) |off| {
        if (reduced_seq[pos + off] != first) return false;
    }
    return true;
}

/// Select up to `m` lowest-hash k-mers (Linclust / minimizer style) from `reduced_seq`.
/// Uses a bounded max-heap / sorted top-m buffer without extra allocations per position.
/// If `skip_ambig` is true, skips k-mers containing `unknown_code`.
pub fn selectKmers(
    reduced_seq: []const u8,
    mask: *const SpacedMask,
    base: u64,
    unknown_code: u8,
    max_k: usize,
    out: []SelectedKmer,
) usize {
    if (max_k == 0 or out.len == 0 or reduced_seq.len < mask.span) return 0;
    const limit = @min(max_k, out.len);
    const n_pos = reduced_seq.len - mask.span + 1;
    const offs = mask.careOffsets();

    var count: usize = 0;
    var worst_idx: usize = 0;
    var worst_hash: u64 = 0;

    for (0..n_pos) |pos| {
        // Skip k-mers containing unknown residue (X / N).
        var has_unknown = false;
        for (offs) |off| {
            if (reduced_seq[pos + off] == unknown_code) {
                has_unknown = true;
                break;
            }
        }
        if (has_unknown) continue;

        const h = hashSpacedKmer(reduced_seq, pos, mask, base);

        // Deduplicate identical hashes within the same sequence (keep earliest position).
        var dup = false;
        for (out[0..count]) |prev| {
            if (prev.hash == h) {
                dup = true;
                break;
            }
        }
        if (dup) continue;

        if (count < limit) {
            out[count] = .{ .hash = h, .pos = @intCast(pos) };
            if (count == 0 or h > worst_hash or (h == worst_hash and pos > out[worst_idx].pos)) {
                worst_hash = h;
                worst_idx = count;
            }
            count += 1;
        } else if (h < worst_hash) {
            out[worst_idx] = .{ .hash = h, .pos = @intCast(pos) };
            // Recompute worst slot (limit is small, typically 21).
            worst_idx = 0;
            worst_hash = out[0].hash;
            for (1..count) |j| {
                if (out[j].hash > worst_hash or (out[j].hash == worst_hash and out[j].pos > out[worst_idx].pos)) {
                    worst_hash = out[j].hash;
                    worst_idx = j;
                }
            }
        }
    }

    return count;
}

/// Exact packed k-mer code for CD-HIT short-word filter (5 bits per residue, supports k <= 12).
pub inline fn packExactKmer(encoded: []const u8, pos: usize, k: usize) u64 {
    var code: u64 = 0;
    for (0..k) |j| {
        code = (code << 5) | @as(u64, encoded[pos + j] & 0x1F);
    }
    return code;
}

test "detectSeqType identifies protein and nucleotide sequences" {
    const prot = [_][]const u8{"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL"};
    const nt = [_][]const u8{"ACGTACGTACGTNNNTGCATGCAUGCUAGCUAGCUAGCTAGCTGATCGATCG"};
    try std.testing.expectEqual(SeqType.protein, detectSeqType(&prot));
    try std.testing.expectEqual(SeqType.nucleotide, detectSeqType(&nt));
}

test "reduced alphabets map canonical amino acids deterministically" {
    const alloc = std.testing.allocator;
    const enc = try encodeProtein(alloc, "ILVMLCFYWDENQKRHAGSTPX");
    defer alloc.free(enc);
    const m10 = try encodeReduced(alloc, enc, .protein, .murphy10);
    defer alloc.free(m10);
    // I,L,V,M all share group 0 in Murphy-10
    try std.testing.expectEqual(m10[0], m10[1]);
    try std.testing.expectEqual(m10[1], m10[2]);
    try std.testing.expectEqual(m10[2], m10[3]);
    // F,Y,W share group 6
    try std.testing.expectEqual(m10[6], m10[7]);
    try std.testing.expectEqual(m10[7], m10[8]);
    // E,D,N,Q share group 7
    try std.testing.expectEqual(m10[9], m10[10]);
    try std.testing.expectEqual(m10[10], m10[11]);
    try std.testing.expectEqual(m10[11], m10[12]);

    const m13 = try encodeReduced(alloc, enc, .protein, .mmseqs13);
    defer alloc.free(m13);
    try std.testing.expectEqual(m13[0], m13[1]); // I == L
    try std.testing.expectEqual(m13[1], m13[2]); // L == V
    try std.testing.expect(m13[0] != m13[3]); // M distinct in MMseqs2-13
}

test "spaced k-mer mask and selectKmers determinism" {
    const alloc = std.testing.allocator;
    const mask = try SpacedMask.defaultSpaced(6);
    try std.testing.expectEqual(@as(usize, 6), mask.weight);
    try std.testing.expectEqual(@as(usize, 7), mask.span);

    const enc = try encodeProtein(alloc, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSR");
    defer alloc.free(enc);
    const red = try encodeReduced(alloc, enc, .protein, .murphy10);
    defer alloc.free(red);

    var out1: [8]SelectedKmer = undefined;
    var out2: [8]SelectedKmer = undefined;
    const n1 = selectKmers(red, &mask, reducedBase(.protein, .murphy10), 10, 8, &out1);
    const n2 = selectKmers(red, &mask, reducedBase(.protein, .murphy10), 10, 8, &out2);
    try std.testing.expectEqual(n1, n2);
    try std.testing.expectEqual(@as(usize, 8), n1);
    for (0..n1) |i| {
        try std.testing.expectEqual(out1[i].hash, out2[i].hash);
        try std.testing.expectEqual(out1[i].pos, out2[i].pos);
    }
}
