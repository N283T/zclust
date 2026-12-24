//! `zclust` CLI: linear-time protein & nucleotide sequence clustering (Linclust + CD-HIT exact mode).

const std = @import("std");
const build_options = @import("build_options");
const commons = @import("zbiokit_commons");
const zclust = @import("zclust");
const Allocator = std.mem.Allocator;

const Command = enum {
    cluster,
    pairs,
};

const Args = struct {
    cmd: Command,
    input_path: []const u8 = "",
    output_path: []const u8 = "",
    rep_fasta: ?[]const u8 = null,
    exact_filter: bool = false,
    exact_align: bool = false,
    k: usize = 0,
    spaced: bool = true,
    spaced_mask: ?[]const u8 = null,
    kmer_per_seq: usize = 21,
    alphabet: zclust.alphabet.ReducedAlphabet = .murphy10,
    seq_type: zclust.alphabet.SeqType = .auto,
    min_seq_id: f64 = 0.5,
    min_cov: f64 = 0.8,
    cov_mode: zclust.align_mod.CovMode = .bidir,
    cluster_mode: zclust.linclust.ClusterMode = .set_cover,
    band: usize = 32,
    threads: usize = 0,
    json: bool = false,
};

fn printUsage(w: *std.Io.Writer) !void {
    try w.writeAll(
        \\zclust — Linear-Time Protein & Nucleotide Sequence Clustering Engine
        \\
        \\Usage:
        \\  zclust cluster <input.fasta> [options]
        \\  zclust pairs   <input.fasta> [options]
        \\  zclust --version | --help
        \\
        \\Options:
        \\  -o, --output <path>       Output TSV path (default: stdout)
        \\  --rep-fasta <path>        Write cluster representatives FASTA (cluster mode)
        \\  --exact-filter            CD-HIT exact q-gram lower-bound + length-ratio mode (zero FN)
        \\  --exact-align             Use unbanded exact local Gotoh SW in Linclust mode
        \\  --min-seq-id <float>      Minimum sequence identity [0..1] (default: 0.5; 0.9 with --exact-filter)
        \\  --cov <float>             Minimum alignment coverage [0..1] (default: 0.8; 0.0 with --exact-filter)
        \\  --cov-mode <0|1|2>        0=bidirectional, 1=target, 2=query (default: 0)
        \\  --cluster-mode <0|1>      0=greedy set-cover, 1=connected components (default: 0)
        \\  -k <int>                  k-mer length (default: auto)
        \\  --kmer-per-seq <int>      Minimizer k-mers per sequence for Linclust (default: 21)
        \\  --alphabet <name>         Reduced alphabet: murphy10|mmseqs13|exact (default: murphy10)
        \\  --spaced / --no-spaced    Enable/disable spaced k-mers in Linclust (default: --spaced)
        \\  --spaced-mask <pattern>   Custom binary mask e.g. 1101110111
        \\  --band <int>              Banded Gotoh SW half-width (default: 32)
        \\  --seq-type <name>         auto|protein|nucleotide (default: auto)
        \\  -t, --threads <int>       Thread count (0=auto)
        \\  --json                    Print JSON statistics summary to stdout
        \\
    );
}

fn parseArgs(argv: []const []const u8) !?Args {
    if (argv.len < 2) return null;
    const c = argv[1];
    if (std.mem.eql(u8, c, "--help") or std.mem.eql(u8, c, "-h")) return null;
    if (std.mem.eql(u8, c, "--version") or std.mem.eql(u8, c, "-V")) return error.PrintVersion;

    const cmd: Command = if (std.mem.eql(u8, c, "cluster"))
        .cluster
    else if (std.mem.eql(u8, c, "pairs"))
        .pairs
    else
        return error.UnknownCommand;

    var res: Args = .{ .cmd = cmd };
    var set_id = false;
    var set_cov = false;

    var i: usize = 2;
    while (i < argv.len) : (i += 1) {
        const a = argv[i];
        if (std.mem.eql(u8, a, "--help") or std.mem.eql(u8, a, "-h")) {
            return null;
        } else if (std.mem.eql(u8, a, "--exact-filter")) {
            res.exact_filter = true;
        } else if (std.mem.eql(u8, a, "--exact-align")) {
            res.exact_align = true;
        } else if (std.mem.eql(u8, a, "--spaced")) {
            res.spaced = true;
        } else if (std.mem.eql(u8, a, "--no-spaced")) {
            res.spaced = false;
        } else if (std.mem.eql(u8, a, "--json")) {
            res.json = true;
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--output")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.output_path = argv[i];
        } else if (std.mem.eql(u8, a, "--rep-fasta")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.rep_fasta = argv[i];
        } else if (std.mem.eql(u8, a, "--min-seq-id")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.min_seq_id = std.fmt.parseFloat(f64, argv[i]) catch return error.InvalidNumber;
            if (res.min_seq_id < 0.0 or res.min_seq_id > 1.0) return error.InvalidRange;
            set_id = true;
        } else if (std.mem.eql(u8, a, "--cov")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.min_cov = std.fmt.parseFloat(f64, argv[i]) catch return error.InvalidNumber;
            if (res.min_cov < 0.0 or res.min_cov > 1.0) return error.InvalidRange;
            set_cov = true;
        } else if (std.mem.eql(u8, a, "--cov-mode")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            const v = std.fmt.parseInt(u8, argv[i], 10) catch return error.InvalidNumber;
            res.cov_mode = zclust.align_mod.CovMode.fromInt(v) orelse return error.InvalidCovMode;
        } else if (std.mem.eql(u8, a, "--cluster-mode")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            const v = std.fmt.parseInt(u8, argv[i], 10) catch return error.InvalidNumber;
            res.cluster_mode = zclust.linclust.ClusterMode.fromInt(v) orelse return error.InvalidClusterMode;
        } else if (std.mem.eql(u8, a, "-k")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.k = std.fmt.parseInt(usize, argv[i], 10) catch return error.InvalidNumber;
        } else if (std.mem.eql(u8, a, "--kmer-per-seq")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.kmer_per_seq = std.fmt.parseInt(usize, argv[i], 10) catch return error.InvalidNumber;
        } else if (std.mem.eql(u8, a, "--alphabet")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.alphabet = zclust.alphabet.ReducedAlphabet.fromString(argv[i]) orelse return error.InvalidAlphabet;
        } else if (std.mem.eql(u8, a, "--spaced-mask")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.spaced_mask = argv[i];
        } else if (std.mem.eql(u8, a, "--band")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.band = std.fmt.parseInt(usize, argv[i], 10) catch return error.InvalidNumber;
        } else if (std.mem.eql(u8, a, "--seq-type")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.seq_type = zclust.alphabet.SeqType.fromString(argv[i]) orelse return error.InvalidSeqType;
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            i += 1;
            if (i >= argv.len) return error.MissingArgument;
            res.threads = std.fmt.parseInt(usize, argv[i], 10) catch return error.InvalidNumber;
        } else if (a.len > 0 and a[0] == '-') {
            return error.UnknownFlag;
        } else if (res.input_path.len == 0) {
            res.input_path = a;
        } else {
            return error.TooManyArguments;
        }
    }

    if (res.input_path.len == 0) return error.MissingInput;
    if (res.exact_filter) {
        if (!set_id) res.min_seq_id = 0.9;
        if (!set_cov) res.min_cov = 0.0;
    }
    return res;
}

const LoadedData = struct {
    arena: std.heap.ArenaAllocator,
    raw_seqs: [][]const u8,
    seqs: []zclust.linclust.Sequence,
    seq_type: zclust.alphabet.SeqType,

    fn deinit(self: *LoadedData) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

fn loadFasta(
    allocator: Allocator,
    io: std.Io,
    path: []const u8,
    req_seq_type: zclust.alphabet.SeqType,
    red_alpha: zclust.alphabet.ReducedAlphabet,
    need_reduced: bool,
) !LoadedData {
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const aa = arena.allocator();

    const mapped = try commons.io.file.readFileOnce(aa, io, path);

    var ids: std.ArrayList([]const u8) = .empty;
    var raws: std.ArrayList([]const u8) = .empty;

    var it = commons.io.seq.fasta.Iterator.init(mapped);
    while (try it.next(aa)) |rec| {
        if (rec.seq.len == 0) continue;
        try ids.append(aa, rec.id);
        try raws.append(aa, rec.seq);
    }

    const eff_type = if (req_seq_type == .auto)
        zclust.alphabet.detectSeqType(raws.items)
    else
        req_seq_type;

    const seqs = try aa.alloc(zclust.linclust.Sequence, raws.items.len);
    for (raws.items, 0..) |raw, i| {
        const enc = try zclust.alphabet.encode(aa, raw, eff_type);
        const red = if (need_reduced)
            try zclust.alphabet.encodeReduced(aa, enc, eff_type, red_alpha)
        else
            &.{};
        seqs[i] = .{
            .id = ids.items[i],
            .encoded = enc,
            .reduced = red,
        };
    }

    return .{
        .arena = arena,
        .raw_seqs = raws.items,
        .seqs = seqs,
        .seq_type = eff_type,
    };
}

fn writeClustersTsv(
    allocator: Allocator,
    w: *std.Io.Writer,
    seqs: []const zclust.linclust.Sequence,
    assignments: []const u32,
) !void {
    const Pair = struct { rep: u32, member: u32 };
    const rows = try allocator.alloc(Pair, seqs.len);
    defer allocator.free(rows);
    for (0..seqs.len) |i| {
        rows[i] = .{ .rep = assignments[i], .member = @intCast(i) };
    }
    const Ctx = struct { seqs: []const zclust.linclust.Sequence };
    std.mem.sortUnstable(Pair, rows, Ctx{ .seqs = seqs }, struct {
        fn lt(ctx: Ctx, a: Pair, b: Pair) bool {
            if (a.rep != b.rep) {
                const la = ctx.seqs[a.rep].encoded.len;
                const lb = ctx.seqs[b.rep].encoded.len;
                if (la != lb) return la > lb;
                const c = std.mem.order(u8, ctx.seqs[a.rep].id, ctx.seqs[b.rep].id);
                if (c != .eq) return c == .lt;
                return a.rep < b.rep;
            }
            if (a.member == a.rep) return true;
            if (b.member == b.rep) return false;
            return std.mem.order(u8, ctx.seqs[a.member].id, ctx.seqs[b.member].id) == .lt;
        }
    }.lt);

    for (rows) |r| {
        try w.print("{s}\t{s}\n", .{ seqs[r.rep].id, seqs[r.member].id });
    }
}

fn writePairsTsv(
    w: *std.Io.Writer,
    seqs: []const zclust.linclust.Sequence,
    edges: []const zclust.linclust.Edge,
) !void {
    for (edges) |e| {
        try w.print("{s}\t{s}\t{d:.6}\t{d:.6}\t{d:.6}\t{d}\t{d}\n", .{
            seqs[e.a].id,
            seqs[e.b].id,
            e.seq_id,
            e.cov_a,
            e.cov_b,
            e.score,
            e.aln_len,
        });
    }
}

fn writeRepFasta(
    io: std.Io,
    path: []const u8,
    seqs: []const zclust.linclust.Sequence,
    raw_seqs: []const []const u8,
    assignments: []const u32,
) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [64 * 1024]u8 = undefined;
    var fw = file.writer(io, &buf);
    const w = &fw.interface;
    for (0..seqs.len) |i| {
        if (assignments[i] == @as(u32, @intCast(i))) {
            try commons.io.seq.fasta.writeRecord(w, seqs[i].id, "", raw_seqs[i], 80);
        }
    }
    try w.flush();
}

pub fn main(init: std.process.Init) !void {
    const allocator = init.gpa;
    const io = init.io;

    var stdout_buf: [64 * 1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writer(io, &stdout_buf);
    const out = &stdout_writer.interface;

    var stderr_buf: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writer(io, &stderr_buf);
    const err_out = &stderr_writer.interface;

    const raw_args = try init.minimal.args.toSlice(allocator);
    defer allocator.free(raw_args);

    const parsed = parseArgs(raw_args) catch |err| {
        if (err == error.PrintVersion) {
            try out.print("zclust {s}\n", .{build_options.version});
            try out.flush();
            return;
        }
        try err_out.print("error: {s}\n", .{@errorName(err)});
        try printUsage(err_out);
        try err_out.flush();
        std.process.exit(1);
    };

    const args = parsed orelse {
        try printUsage(out);
        try out.flush();
        return;
    };

    const t_start: u64 = @intCast(@max(@as(i96, 0), std.Io.Clock.awake.now(io).nanoseconds));

    var loaded = loadFasta(allocator, io, args.input_path, args.seq_type, args.alphabet, !args.exact_filter) catch |err| {
        try err_out.print("error reading FASTA '{s}': {s}\n", .{ args.input_path, @errorName(err) });
        try err_out.flush();
        std.process.exit(1);
    };
    defer loaded.deinit();

    // Open output writer if -o given, else stdout (unless --json only).
    var out_file: ?std.Io.File = null;
    defer if (out_file) |f| f.close(io);
    var file_buf: [64 * 1024]u8 = undefined;
    var file_writer: std.Io.File.Writer = undefined;
    const tsv_out: *std.Io.Writer = if (args.output_path.len > 0) blk: {
        out_file = try std.Io.Dir.cwd().createFile(io, args.output_path, .{});
        file_writer = out_file.?.writer(io, &file_buf);
        break :blk &file_writer.interface;
    } else out;

    switch (args.cmd) {
        .cluster => {
            if (args.exact_filter) {
                var res = try zclust.cdhit.cluster(allocator, loaded.seqs, .{
                    .k = args.k,
                    .seq_type = loaded.seq_type,
                    .min_seq_id = args.min_seq_id,
                    .min_cov = args.min_cov,
                    .cov_mode = args.cov_mode,
                    .threads = args.threads,
                }, t_start, io);
                defer res.deinit(allocator);

                if (args.output_path.len > 0 or !args.json) {
                    try writeClustersTsv(allocator, tsv_out, loaded.seqs, res.assignments);
                    try tsv_out.flush();
                }
                if (args.rep_fasta) |rp| {
                    try writeRepFasta(io, rp, loaded.seqs, loaded.raw_seqs, res.assignments);
                }
                if (args.json) {
                    try out.print(
                        "{{\"mode\":\"exact-filter\",\"seq_type\":\"{s}\",\"n_seqs\":{d},\"n_clusters\":{d},\"k\":{d},\"n_length_pairs\":{d},\"n_qgram_passed\":{d},\"n_verified_edges\":{d},\"elapsed_ms\":{d:.3}}}\n",
                        .{
                            loaded.seq_type.label(),
                            res.stats.n_seqs,
                            res.stats.n_clusters,
                            res.stats.k_used,
                            res.stats.n_length_pairs,
                            res.stats.n_qgram_passed,
                            res.stats.n_verified_edges,
                            res.stats.elapsed_ms,
                        },
                    );
                }
            } else {
                var res = try zclust.linclust.cluster(allocator, loaded.seqs, .{
                    .k = args.k,
                    .spaced = args.spaced,
                    .spaced_mask = args.spaced_mask,
                    .kmer_per_seq = args.kmer_per_seq,
                    .alphabet = args.alphabet,
                    .seq_type = loaded.seq_type,
                    .min_seq_id = args.min_seq_id,
                    .min_cov = args.min_cov,
                    .cov_mode = args.cov_mode,
                    .cluster_mode = args.cluster_mode,
                    .band = args.band,
                    .threads = args.threads,
                    .exact_align = args.exact_align,
                }, t_start, io);
                defer res.deinit(allocator);

                if (args.output_path.len > 0 or !args.json) {
                    try writeClustersTsv(allocator, tsv_out, loaded.seqs, res.assignments);
                    try tsv_out.flush();
                }
                if (args.rep_fasta) |rp| {
                    try writeRepFasta(io, rp, loaded.seqs, loaded.raw_seqs, res.assignments);
                }
                if (args.json) {
                    try out.print(
                        "{{\"mode\":\"linclust\",\"seq_type\":\"{s}\",\"alphabet\":\"{s}\",\"n_seqs\":{d},\"n_clusters\":{d},\"k\":{d},\"mask_span\":{d},\"n_kmer_entries\":{d},\"n_candidate_edges\":{d},\"n_prefilter_passed\":{d},\"n_verified_edges\":{d},\"elapsed_ms\":{d:.3}}}\n",
                        .{
                            loaded.seq_type.label(),
                            args.alphabet.label(),
                            res.stats.n_seqs,
                            res.stats.n_clusters,
                            res.stats.k_used,
                            res.stats.mask_span,
                            res.stats.n_kmer_entries,
                            res.stats.n_candidate_edges,
                            res.stats.n_prefilter_passed,
                            res.stats.n_verified_edges,
                            res.stats.elapsed_ms,
                        },
                    );
                }
            }
        },
        .pairs => {
            if (args.exact_filter) {
                var res = try zclust.cdhit.findAllPairs(allocator, loaded.seqs, .{
                    .k = args.k,
                    .seq_type = loaded.seq_type,
                    .min_seq_id = args.min_seq_id,
                    .min_cov = args.min_cov,
                    .cov_mode = args.cov_mode,
                    .threads = args.threads,
                }, t_start, io);
                defer res.deinit(allocator);

                if (args.output_path.len > 0 or !args.json) {
                    try writePairsTsv(tsv_out, loaded.seqs, res.edges);
                    try tsv_out.flush();
                }
                if (args.json) {
                    try out.print(
                        "{{\"mode\":\"exact-pairs\",\"seq_type\":\"{s}\",\"n_seqs\":{d},\"k\":{d},\"n_length_pairs\":{d},\"n_qgram_passed\":{d},\"n_verified_edges\":{d},\"elapsed_ms\":{d:.3}}}\n",
                        .{
                            loaded.seq_type.label(),
                            res.stats.n_seqs,
                            res.stats.k_used,
                            res.stats.n_length_pairs,
                            res.stats.n_qgram_passed,
                            res.stats.n_verified_edges,
                            res.stats.elapsed_ms,
                        },
                    );
                }
            } else {
                var res = try zclust.linclust.cluster(allocator, loaded.seqs, .{
                    .k = args.k,
                    .spaced = args.spaced,
                    .spaced_mask = args.spaced_mask,
                    .kmer_per_seq = args.kmer_per_seq,
                    .alphabet = args.alphabet,
                    .seq_type = loaded.seq_type,
                    .min_seq_id = args.min_seq_id,
                    .min_cov = args.min_cov,
                    .cov_mode = args.cov_mode,
                    .cluster_mode = args.cluster_mode,
                    .band = args.band,
                    .threads = args.threads,
                    .exact_align = args.exact_align,
                }, t_start, io);
                defer res.deinit(allocator);

                if (args.output_path.len > 0 or !args.json) {
                    try writePairsTsv(tsv_out, loaded.seqs, res.edges);
                    try tsv_out.flush();
                }
                if (args.json) {
                    try out.print(
                        "{{\"mode\":\"linclust-pairs\",\"seq_type\":\"{s}\",\"alphabet\":\"{s}\",\"n_seqs\":{d},\"k\":{d},\"mask_span\":{d},\"n_kmer_entries\":{d},\"n_candidate_edges\":{d},\"n_prefilter_passed\":{d},\"n_verified_edges\":{d},\"elapsed_ms\":{d:.3}}}\n",
                        .{
                            loaded.seq_type.label(),
                            args.alphabet.label(),
                            res.stats.n_seqs,
                            res.stats.k_used,
                            res.stats.mask_span,
                            res.stats.n_kmer_entries,
                            res.stats.n_candidate_edges,
                            res.stats.n_prefilter_passed,
                            res.stats.n_verified_edges,
                            res.stats.elapsed_ms,
                        },
                    );
                }
            }
        },
    }

    try out.flush();
}
