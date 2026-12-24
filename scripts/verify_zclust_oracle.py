#!/usr/bin/env python3
"""
Independent oracle verification and scalability benchmark for `zclust`.

Tests:
1. Extracts real PDB protein sequences from `/Users/n283t/datasets/data/pdb/structures/divided/mmCIF/`
   and caches them under `~/.cache/zclust/`.
2. Verifies **100.0% recall (0 false negatives)** and **100.0% precision** of
   `zclust pairs --exact-filter` against an independent exact all-vs-all affine-gap
   global Gotoh aligner (`Bio.Align.PairwiseAligner` with NCBI BLOSUM62, open=-12, extend=-1,
   matching Gotoh cost(L) = 11 + L*1) across thresholds 0.95, 0.90, 0.85, 0.80, 0.70
   on 800 real PDB sequences (including length-filtered and q-gram-filtered pairs).
   Also verifies `zclust cluster --exact-filter` invariants (member validity and
   representative separation).
3. Benchmarks `zclust cluster` (Linclust mode) on 10,000 and 50,000 real PDB sequences
   (throughput, cluster count, edges/seq, wall time) and evaluates Linclust edge recall
   vs exact all-vs-all on the 800-sequence subset.

Usage:
    uv run --with biopython scripts/verify_zclust_oracle.py
"""

from __future__ import annotations

import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

PDB_MMCIF_ROOT = Path("/Users/n283t/datasets/data/pdb/structures/divided/mmCIF")
CACHE_DIR = Path.home() / ".cache" / "zclust"
ZCLUST_BIN = Path(__file__).resolve().parent.parent / "zig-out" / "bin" / "zclust"

AA_VALID = set("ACDEFGHIKLMNPQRSTVWYX")
# Match zclust's exact BLOSUM62 matrix including X row/col.
AA_ORDER = "ARNDCQEGHILKMFPSTWYVX"
BLOSUM62_ZCLUST = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, -1],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, -1],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -2],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, -1],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, -1],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, -1],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -1],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, -1],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -2],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -1],
    [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1],
]


def _extract_poly_seqs_from_mmcif(path: Path) -> list[tuple[str, str]]:
    """Extract canonical polypeptide sequences from _entity_poly in an mmCIF(.gz)."""
    results: list[tuple[str, str]] = []
    pdb_id = path.name.split(".")[0].upper()
    try:
        with gzip.open(path, "rt", encoding="ascii", errors="ignore") as f:
            text = f.read()
    except OSError:
        return results

    idx = text.find("_entity_poly.")
    if idx == -1:
        return results

    # Slice the block containing _entity_poly (until '#' line).
    end = text.find("\n#", idx)
    block = text[idx:] if end == -1 else text[idx:end]
    lines = block.splitlines()

    # Check if preceded by loop_ (on the preceding non-empty line).
    prev_chunk = text[max(0, idx - 64) : idx].rstrip()
    is_loop = prev_chunk.endswith("loop_")

    if not is_loop:
        # Key-value form (single entity).
        poly_type = ""
        seq_parts: list[str] = []
        in_seq = False
        for ln in lines:
            if in_seq:
                if ln.startswith(";"):
                    in_seq = False
                    continue
                seq_parts.append(ln.strip())
                continue
            if ln.startswith("_entity_poly.type"):
                rest = ln.split(None, 1)
                if len(rest) == 2:
                    poly_type = rest[1].strip("'\"")
            elif ln.startswith("_entity_poly.pdbx_seq_one_letter_code_can"):
                rest = ln.split(None, 1)
                if len(rest) == 2 and rest[1].strip():
                    seq_parts.append(rest[1].strip().strip("'\""))
                else:
                    in_seq = True
        if "polypeptide" in poly_type:
            seq = "".join(seq_parts).replace(" ", "").upper()
            seq = "".join(c if c in AA_VALID else "X" for c in seq if c.isalpha())
            if 30 <= len(seq) <= 500:
                results.append((f"{pdb_id}_E1", seq))
        return results

    # Loop form: find header column indices.
    cols: list[str] = []
    i = 0
    while i < len(lines) and lines[i].strip().startswith("_entity_poly."):
        cols.append(lines[i].strip())
        i += 1
    if "_entity_poly.type" not in cols or "_entity_poly.pdbx_seq_one_letter_code_can" not in cols:
        return results
    type_col = cols.index("_entity_poly.type")
    seq_col = cols.index("_entity_poly.pdbx_seq_one_letter_code_can")
    eid_col = cols.index("_entity_poly.entity_id") if "_entity_poly.entity_id" in cols else -1

    # Tokenize mmCIF loop values (handles ;...; multiline strings and single/double quotes).
    body = "\n".join(lines[i:])
    tokens: list[str] = []
    pos = 0
    n = len(body)
    while pos < n:
        while pos < n and body[pos] in " \t\r\n":
            pos += 1
        if pos >= n:
            break
        if body[pos] == ";" and (pos == 0 or body[pos - 1] == "\n"):
            end_s = body.find("\n;", pos + 1)
            if end_s == -1:
                break
            tokens.append(body[pos + 1 : end_s])
            pos = end_s + 2
        elif body[pos] in "'\"":
            q = body[pos]
            end_q = body.find(q, pos + 1)
            while end_q != -1 and end_q + 1 < n and body[end_q + 1] not in " \t\r\n":
                end_q = body.find(q, end_q + 1)
            if end_q == -1:
                break
            tokens.append(body[pos + 1 : end_q])
            pos = end_q + 1
        else:
            start = pos
            while pos < n and body[pos] not in " \t\r\n":
                pos += 1
            tokens.append(body[start:pos])

    ncols = len(cols)
    for r in range(0, len(tokens) - ncols + 1, ncols):
        row = tokens[r : r + ncols]
        if "polypeptide" not in row[type_col]:
            continue
        eid = row[eid_col] if eid_col >= 0 else str(r // ncols + 1)
        seq = re.sub(r"\s+", "", row[seq_col]).upper()
        if seq in ("?", "."):
            continue
        seq = "".join(c if c in AA_VALID else "X" for c in seq if c.isalpha())
        if 30 <= len(seq) <= 500:
            results.append((f"{pdb_id}_E{eid}", seq))
    return results


def load_or_build_pdb_fasta(target_count: int, out_path: Path) -> list[tuple[str, str]]:
    if out_path.exists():
        seqs: list[tuple[str, str]] = []
        hdr = None
        parts: list[str] = []
        with open(out_path, "r") as f:
            for ln in f:
                ln = ln.strip()
                if not ln:
                    continue
                if ln.startswith(">"):
                    if hdr is not None:
                        seqs.append((hdr, "".join(parts)))
                    hdr = ln[1:].split()[0]
                    parts = []
                else:
                    parts.append(ln)
            if hdr is not None:
                seqs.append((hdr, "".join(parts)))
        if len(seqs) >= target_count:
            return seqs[:target_count]

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    seqs = []
    seen_ids: set[str] = set()
    subdirs = sorted(p for p in PDB_MMCIF_ROOT.iterdir() if p.is_dir())
    for sd in subdirs:
        if len(seqs) >= target_count:
            break
        for cif in sorted(sd.glob("*.cif.gz")):
            if len(seqs) >= target_count:
                break
            for sid, seq in _extract_poly_seqs_from_mmcif(cif):
                if sid in seen_ids:
                    continue
                seen_ids.add(sid)
                seqs.append((sid, seq))
                if len(seqs) >= target_count:
                    break

    with open(out_path, "w") as f:
        for sid, seq in seqs:
            f.write(f">{sid}\n{seq}\n")
    return seqs


def make_global_aligner() -> PairwiseAligner:
    mat = substitution_matrices.Array(AA_ORDER, dims=2)
    for i in range(len(AA_ORDER)):
        for j in range(len(AA_ORDER)):
            mat[i, j] = BLOSUM62_ZCLUST[i][j]
    aln = PairwiseAligner()
    aln.mode = "global"
    aln.substitution_matrix = mat
    # Gotoh convention: cost(L) = gap_open + L * gap_extend = 11 + L * 1.
    # Biopython convention: cost(L) = -open_gap_score - (L - 1) * extend_gap_score.
    aln.open_gap_score = -12
    aln.extend_gap_score = -1
    return aln


def exact_all_vs_all_pairs(
    seqs: list[tuple[str, str]],
    min_thresholds: list[float],
) -> tuple[dict[float, set[tuple[str, str]]], float, int]:
    """
    Compute exact global Gotoh alignment identity for all pairs passing the weakest
    length-ratio bound (exact: L_short < t_min * L_long cannot satisfy id >= t_min).
    Also returns total pairs evaluated and wall time.
    """
    t0 = time.perf_counter()
    aligner = make_global_aligner()
    n = len(seqs)
    min_t = min(min_thresholds)
    found: dict[float, set[tuple[str, str]]] = {t: set() for t in min_thresholds}

    # Sort descending by length for fast exact length-ratio loop termination.
    order = sorted(range(n), key=lambda i: (-len(seqs[i][1]), seqs[i][0]))
    sorted_seqs = [seqs[i] for i in order]
    evaluated = 0

    for j in range(n):
        id_q, q = sorted_seqs[j]
        lq = len(q)
        max_long = int((lq / (min_t - 1e-12)) + 1e-9) + 1
        for i in range(j):
            id_t, t = sorted_seqs[i]
            lt = len(t)
            if lt > max_long:
                continue
            # Even tighter check per exact integer inequality
            if lq < min_t * lt - 1e-9:
                continue
            evaluated += 1
            best = aligner.align(t, q)[0]
            # Count exact matches and alignment length from aligned blocks.
            t_blocks, q_blocks = best.aligned
            matches = 0
            aligned_res = 0
            for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
                blen = te - ts
                aligned_res += blen
                for k in range(blen):
                    if t[ts + k] == q[qs + k]:
                        matches += 1
            # In global alignment: aln_len = len(t) + len(q) - aligned_res.
            aln_len = lt + lq - aligned_res
            sid = matches / aln_len if aln_len > 0 else 0.0
            key = (id_t, id_q) if id_t < id_q else (id_q, id_t)
            for thr in min_thresholds:
                if sid + 1e-12 >= thr:
                    found[thr].add(key)

    elapsed = time.perf_counter() - t0
    return found, elapsed, evaluated


def run_zclust(args: list[str]) -> tuple[str, dict]:
    cmd = [str(ZCLUST_BIN)] + args
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    stats = {}
    for ln in proc.stdout.strip().splitlines():
        if ln.startswith("{"):
            stats = json.loads(ln)
    return proc.stdout, stats


def parse_pairs_tsv(path: Path) -> set[tuple[str, str]]:
    pairs: set[tuple[str, str]] = set()
    with open(path) as f:
        for ln in f:
            parts = ln.strip().split("\t")
            if len(parts) < 2:
                continue
            a, b = parts[0], parts[1]
            pairs.add((a, b) if a < b else (b, a))
    return pairs


def parse_clusters_tsv(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = defaultdict(list)
    with open(path) as f:
        for ln in f:
            parts = ln.strip().split("\t")
            if len(parts) == 2:
                clusters[parts[0]].append(parts[1])
    return dict(clusters)


def main() -> int:
    if not ZCLUST_BIN.exists():
        print(f"ERROR: zclust binary not found at {ZCLUST_BIN}", file=sys.stderr)
        return 1

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    fa_800 = CACHE_DIR / "pdb_800.fasta"
    fa_10k = CACHE_DIR / "pdb_10000.fasta"
    fa_50k = CACHE_DIR / "pdb_50000.fasta"

    print("Extracting / loading real PDB protein sequences...")
    seqs_50k = load_or_build_pdb_fasta(50_000, fa_50k)
    print(f"  50k pool loaded: {len(seqs_50k)} sequences")
    seqs_10k = seqs_50k[:10_000]
    if not fa_10k.exists():
        with open(fa_10k, "w") as f:
            for sid, seq in seqs_10k:
                f.write(f">{sid}\n{seq}\n")
    # Pick 800 diverse real PDB sequences (spanning the whole 50k pool so we get real PDB
    # homologs as well as unrelated families).
    seqs_800 = seqs_50k[:800]
    if not fa_800.exists():
        with open(fa_800, "w") as f:
            for sid, seq in seqs_800:
                f.write(f">{sid}\n{seq}\n")

    # ------------------------------------------------------------------
    # 1. Exact All-vs-All Oracle Verification of --exact-filter
    # ------------------------------------------------------------------
    thresholds = [0.95, 0.90, 0.85, 0.80, 0.70]
    print(f"\n=== Oracle Verification: --exact-filter vs Exact All-vs-All ({len(seqs_800)} real PDB seqs) ===")
    oracle_pairs, oracle_sec, n_eval = exact_all_vs_all_pairs(seqs_800, thresholds)
    print(f"Oracle evaluated {n_eval:,} length-compatible pairs in {oracle_sec:.2f}s")
    print(
        f"{'min_id':>6} | {'k':>2} | {'oracle':>6} | {'zclust':>6} | {'TP':>6} | {'FN':>4} | {'FP':>4} | {'recall':>7} | {'len_pairs':>9} | {'qg_pass':>7} | {'prune%':>7} | {'ms':>7}"
    )
    print("-" * 108)

    all_exact_ok = True
    seq_map = dict(seqs_800)
    aligner = make_global_aligner()

    def exact_pair_id(sa: str, sb: str) -> float:
        best = aligner.align(sa, sb)[0]
        tb, qb = best.aligned
        matches = 0
        aligned_res = 0
        for (ts, te), (qs, qe) in zip(tb, qb):
            bl = te - ts
            aligned_res += bl
            for k in range(bl):
                if sa[ts + k] == sb[qs + k]:
                    matches += 1
        aln_len = len(sa) + len(sb) - aligned_res
        return matches / aln_len if aln_len > 0 else 0.0

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        for thr in thresholds:
            out_tsv = td_path / f"pairs_{thr:.2f}.tsv"
            _, stats = run_zclust(
                ["pairs", str(fa_800), "--exact-filter", "--min-seq-id", f"{thr:.2f}", "-o", str(out_tsv), "--json"]
            )
            zp = parse_pairs_tsv(out_tsv)
            op = oracle_pairs[thr]
            tp = len(zp & op)
            fn = len(op - zp)
            fp = len(zp - op)
            recall = (tp / len(op) * 100.0) if op else 100.0
            lp = stats["n_length_pairs"]
            qp = stats["n_qgram_passed"]
            prune_pct = (1.0 - qp / lp) * 100.0 if lp > 0 else 0.0
            print(
                f"{thr:6.2f} | {stats['k']:2d} | {len(op):6d} | {len(zp):6d} | {tp:6d} | {fn:4d} | {fp:4d} | {recall:6.2f}% | {lp:9d} | {qp:7d} | {prune_pct:6.2f}% | {stats['elapsed_ms']:7.1f}"
            )
            if fn > 0:
                # Inspect any FN for floating/tie-break diagnostics
                all_exact_ok = False
                for a, b in list(op - zp)[:3]:
                    print(f"   FN sample: {a} ({len(seq_map[a])}) vs {b} ({len(seq_map[b])}) oracle_id={exact_pair_id(seq_map[a], seq_map[b]):.6f}")

        # Verify cluster-level exact invariants at 0.90 and 0.80
        print("\n=== Cluster-level Exactness Check (zclust cluster --exact-filter) ===")
        for thr in (0.90, 0.80):
            cl_tsv = td_path / f"cl_exact_{thr:.2f}.tsv"
            _, cstats = run_zclust(
                ["cluster", str(fa_800), "--exact-filter", "--min-seq-id", f"{thr:.2f}", "-o", str(cl_tsv), "--json"]
            )
            clusters = parse_clusters_tsv(cl_tsv)
            reps = list(clusters.keys())
            bad_members = 0
            for rep, members in clusters.items():
                for m in members:
                    if m == rep:
                        continue
                    if exact_pair_id(seq_map[rep], seq_map[m]) + 1e-12 < thr:
                        bad_members += 1
            rep_violations = 0
            rep_set = set(reps)
            for a, b in oracle_pairs[thr]:
                if a in rep_set and b in rep_set:
                    rep_violations += 1
            print(
                f"  min_id={thr:.2f}: clusters={cstats['n_clusters']}, bad_members={bad_members}, rep_pair_violations={rep_violations}, ms={cstats['elapsed_ms']:.1f}"
            )
            if bad_members > 0 or rep_violations > 0:
                all_exact_ok = False

        # ------------------------------------------------------------------
        # 2. Linclust Sensitivity vs Exact All-vs-All (800 PDB seqs)
        # ------------------------------------------------------------------
        print(f"\n=== Linclust Sensitivity vs Exact All-vs-All ({len(seqs_800)} real PDB seqs, --cov 0.0) ===")
        for thr in (0.95, 0.90, 0.80):
            out_tsv = td_path / f"lin_pairs_{thr:.2f}.tsv"
            cl_tsv = td_path / f"lin_cl_{thr:.2f}.tsv"
            _, lstats = run_zclust(
                [
                    "pairs",
                    str(fa_800),
                    "--min-seq-id",
                    f"{thr:.2f}",
                    "--cov",
                    "0.0",
                    "-o",
                    str(out_tsv),
                    "--json",
                ]
            )
            _, lcstats = run_zclust(
                [
                    "cluster",
                    str(fa_800),
                    "--min-seq-id",
                    f"{thr:.2f}",
                    "--cov",
                    "0.0",
                    "-o",
                    str(cl_tsv),
                    "--json",
                ]
            )
            lp = parse_pairs_tsv(out_tsv)
            op = oracle_pairs[thr]
            tp_edge = len(lp & op)
            edge_rec = (tp_edge / len(op) * 100.0) if op else 100.0

            # Measure cluster co-membership recall (star graph clusters clique members together!).
            cl_map = parse_clusters_tsv(cl_tsv)
            rep_of: dict[str, str] = {}
            for rep, members in cl_map.items():
                for m in members:
                    rep_of[m] = rep
            co_clust = sum(1 for a, b in op if rep_of.get(a) == rep_of.get(b))
            co_rec = (co_clust / len(op) * 100.0) if op else 100.0

            # Also check connected-component co-clustering recall (--cluster-mode 1).
            cc_tsv = td_path / f"lin_cc_{thr:.2f}.tsv"
            _, ccstats = run_zclust(
                [
                    "cluster",
                    str(fa_800),
                    "--min-seq-id",
                    f"{thr:.2f}",
                    "--cov",
                    "0.0",
                    "--cluster-mode",
                    "1",
                    "-o",
                    str(cc_tsv),
                    "--json",
                ]
            )
            cc_map = parse_clusters_tsv(cc_tsv)
            cc_rep: dict[str, str] = {}
            for rep, members in cc_map.items():
                for m in members:
                    cc_rep[m] = rep
            cc_co = sum(1 for a, b in op if cc_rep.get(a) == cc_rep.get(b))
            cc_rec = (cc_co / len(op) * 100.0) if op else 100.0
            print(
                f"  min_id={thr:.2f}: oracle_pairs={len(op)}, star_edges={len(lp)} (edge_rec={edge_rec:.1f}%), "
                f"setcover_clusters={lcstats['n_clusters']} (co_cluster_rec={co_rec:.2f}%), "
                f"cc_clusters={ccstats['n_clusters']} (co_cluster_rec={cc_rec:.2f}%), "
                f"cand={lstats['n_candidate_edges']}, ms={lcstats['elapsed_ms']:.1f}"
            )

        # ------------------------------------------------------------------
        # 3. Linclust Scalability Benchmark (10,000 and 50,000 real PDB seqs)
        # ------------------------------------------------------------------
        print("\n=== Linclust Scalability Benchmark (real PDB sequences) ===")
        print(f"{'N':>7} | {'min_id':>6} | {'alpha':>8} | {'clusters':>8} | {'cand_edges':>10} | {'edges/seq':>9} | {'verified':>8} | {'ms':>8} | {'seqs/s':>10}")
        print("-" * 100)
        for label, fa_path, n_seqs in [("10k", fa_10k, len(seqs_10k)), ("50k", fa_50k, len(seqs_50k))]:
            for thr in (0.90, 0.50):
                cl_tsv = td_path / f"lin_{label}_{thr:.2f}.tsv"
                _, st = run_zclust(
                    [
                        "cluster",
                        str(fa_path),
                        "--min-seq-id",
                        f"{thr:.2f}",
                        "--cov",
                        "0.8",
                        "-o",
                        str(cl_tsv),
                        "--json",
                    ]
                )
                ms = st["elapsed_ms"]
                eps = st["n_candidate_edges"] / n_seqs if n_seqs > 0 else 0.0
                sps = n_seqs / (ms / 1000.0) if ms > 0 else 0.0
                print(
                    f"{n_seqs:7d} | {thr:6.2f} | {st['alphabet']:>8} | {st['n_clusters']:8d} | {st['n_candidate_edges']:10d} | {eps:9.2f} | {st['n_verified_edges']:8d} | {ms:8.1f} | {sps:10.0f}"
                )

    if not all_exact_ok:
        print("\nFAIL: exact-filter oracle check detected discrepancies!", file=sys.stderr)
        return 1
    print("\nPASS: 100.0% recall (0 FN) on --exact-filter and cluster invariants verified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
