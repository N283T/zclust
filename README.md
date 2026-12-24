# zclust

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25595767.svg)](https://doi.org/10.5281/zenodo.25595767)

Pure-Zig 0.17.1 **linear-time protein & nucleotide sequence clustering engine** implementing both **Linclust** (`O(N · m)`) and a **CD-HIT–style exact short-word filter mode** (`--exact-filter`), backed by a **pure Lean 4 formal proof** of the q-gram and length-ratio lower bounds.

Built on [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`io/seq.zig`, `io/file.zig`, `thread.zig`, `simd.zig`). Clean-room MIT implementation (see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

## Features

- **Linclust `O(N)` Mode (`src/linclust.zig`)**
  - Auto-detects protein vs nucleotide (`--seq-type auto|protein|nucleotide`).
  - Reduced protein alphabets: **Murphy-10** (default), **MMseqs2-13**, and **exact 20-letter**.
  - Spaced and contiguous minimizer k-mer selection (`-k`, `--kmer-per-seq`, `--spaced` / `--no-spaced`, `--spaced-mask`).
  - Sort-based grouping with the **longest sequence per k-mer group as star center** (strictly `≤ N · m` candidate edges).
  - SIMD ungapped diagonal prefilter (`@Vector(16, u8)` + `zbiokit_commons.simd.boolMaskToInt`) followed by **banded Gotoh affine-gap Smith-Waterman** (`--min-seq-id`, `--cov`, `--cov-mode 0|1|2`, `--band`, `--exact-align`).
  - Greedy set-cover (`--cluster-mode 0`, default) and union-find connected components (`--cluster-mode 1`).
- **CD-HIT–Style Exact Filter Mode (`src/cdhit.zig`, `--exact-filter`)**
  - Exact length-ratio bucket pruning + exact **multiset Ukkonen q-gram lower-bound** inverted index + exact unbanded global Gotoh alignment (BLOSUM62, `gap_open=11`, `gap_extend=1` for proteins; `+2/-3`, `gap_open=5`, `gap_extend=2` for nucleotides).
  - Guaranteed **zero false negatives (100.0% recall)** vs exact all-vs-all global alignment (`seq_id = n_matches / aln_len ≥ min_seq_id`).
- **Pure Lean 4 Formal Verification (`proofs/QGramLowerBound.lean`)**
  - Zero Mathlib, compiles in `< 0.5 s` with Lean 4.36.0, **zero `sorry`**, **zero custom `axiom`s**.
  - Proves both Hamming pigeonhole q-gram bounds, exact Ukkonen (1992) multiset edit-distance q-gram lower bounds, and exact length-ratio bounds matching `src/cdhit.zig`.

## Build & Verify

Requires **Zig 0.17.1** (`build.zig.zon` fetches the pinned public [`N283T/zbiokit-commons`](https://github.com/N283T/zbiokit-commons) `v0.11.2` dependency automatically). Optional: **Lean 4.36.0** for proof verification.

```bash
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast
lean proofs/QGramLowerBound.lean
```

## Usage

```bash
# Linclust O(N) clustering (outputs MMseqs2-compatible 2-column TSV: rep_id\tmember_id)
./zig-out/bin/zclust cluster input.fasta -o clusters.tsv --min-seq-id 0.90 --cov 0.80 --rep-fasta reps.fasta --json

# Exact CD-HIT-style zero-false-negative clustering
./zig-out/bin/zclust cluster input.fasta --exact-filter --min-seq-id 0.90 -o clusters_exact.tsv --json

# Exact all-pairs discovery (for oracle recall verification)
./zig-out/bin/zclust pairs input.fasta --exact-filter --min-seq-id 0.85 -o pairs.tsv --json
```

## Lean 4 Formal Verification

Verified with `lean proofs/QGramLowerBound.lean` (Lean 4.36.0, 0.49 s wall clock, zero warnings):

| Theorem | Statement (summary) | Axioms used |
|---|---|---|
| `ZClust.qgram_pigeonhole_lower_bound` | `mismatches a b L ≤ d → (L + 1 - k) - d * k ≤ sharedKmers a b k (L + 1 - k)` | `propext`, `Classical.choice`, `Quot.sound` |
| `ZClust.qgram_zero_false_negatives` | Contrapositive: fewer shared k-mers strictly implies `d < mismatches a b L` | `propext`, `Classical.choice`, `Quot.sound` |
| `ZClust.length_ratio_bidir_bound` | `aln_len ≤ L_short ∧ cov_num * L_long ≤ cov_den * aln_len → cov_num * L_long ≤ cov_den * L_short` | *(none)* |
| `ZClust.length_ratio_zero_false_negatives` | Contrapositive: `L_short < cov * L_long` precludes bidirectional coverage `≥ cov` | `propext`, `Quot.sound` |
| `ZClust.global_identity_length_bound` | `n_matches ≤ L_short ∧ L_long ≤ aln_len ∧ id_num * aln_len ≤ id_den * n_matches → id_num * L_long ≤ id_den * L_short` | *(none)* |
| `ZClust.identity_to_max_edits` | `e ≤ ((id_den - id_num) * L_short) / id_num` matching `maxEditsBound` in `src/cdhit.zig` | `propext`, `Quot.sound` |
| `ZClust.edit_intact_qgram_lower_bound` | Edit trace with `e` edits preserves `≥ (src.length + 1 - k) - e * k` intact k-mers | `propext`, `Classical.choice`, `Quot.sound` |
| `ZClust.edit_qgram_bag_lower_bound` | Multiset overlap `|Q(s1) ∩_bag Q(s2)| ≥ (s1.length + 1 - k) - e * k` (Ukkonen 1992) | `propext`, `Classical.choice`, `Quot.sound` |
| `ZClust.exact_filter_zero_false_negatives` | Global identity `≥ id_num / id_den` implies `minSharedQGrams ≤ intactCount` (0 FN) | `propext`, `Classical.choice`, `Quot.sound` |

## Oracle Verification & Benchmarks

Reproduce with:

```bash
uv run --with biopython scripts/verify_zclust_oracle.py
```

Measured on Apple M5 Ultra (macOS ARM64) using real polypeptide sequences extracted from the local RCSB PDB mmCIF mirror (cached in `~/.cache/zclust/`).

### `--exact-filter` Recall vs Exact All-vs-All (`Bio.Align.PairwiseAligner`, 800 PDB sequences)

Oracle evaluated 107,663 length-compatible pairs in **75.96 s** (BLOSUM62, `open_gap_score=-12`, `extend_gap_score=-1`, matching Gotoh `cost(L) = 11 + L`).

| `min_id` | `k` | Oracle pairs | `zclust` pairs | TP | FN | FP | Recall | Length pairs | q-gram passed | Pruned | Time (ms) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 5 | 1003 | 1003 | 1003 | **0** | **0** | **100.00%** | 19,355 | 1,065 | 94.50% | 28.2 |
| 0.90 | 5 | 1069 | 1069 | 1069 | **0** | **0** | **100.00%** | 36,226 | 1,187 | 96.72% | 29.9 |
| 0.85 | 4 | 1091 | 1091 | 1091 | **0** | **0** | **100.00%** | 54,205 | 1,255 | 97.68% | 29.5 |
| 0.80 | 3 | 1120 | 1120 | 1120 | **0** | **0** | **100.00%** | 72,077 | 1,516 | 97.90% | 28.8 |
| 0.70 | 2 | 1190 | 1190 | 1190 | **0** | **0** | **100.00%** | 108,890 | 108,095 | 0.73% | 495.9 |

Cluster-level invariants (`zclust cluster --exact-filter`, 800 PDB sequences):
- `min_id=0.90`: 444 clusters, `bad_members=0`, `rep_pair_violations=0`, 54.8 ms
- `min_id=0.80`: 429 clusters, `bad_members=0`, `rep_pair_violations=0`, 55.8 ms

### Linclust Sensitivity vs Exact All-vs-All (800 PDB sequences, `--cov 0.0`)

| `min_id` | Oracle pairs | Star edges | Edge recall | Set-cover clusters | Set-cover co-cluster recall | CC clusters | CC co-cluster recall | Cand edges | Time (ms) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 1003 | 365 | 35.0% | 450 | **100.00%** | 450 | **100.00%** | 691 | 3.5 |
| 0.90 | 1069 | 395 | 35.8% | 435 | **100.00%** | 435 | **100.00%** | 691 | 3.5 |
| 0.80 | 1120 | 428 | 36.2% | 419 | **99.64%** | 415 | **99.91%** | 935 | 3.5 |

### Linclust Scalability (real PDB sequences, Murphy-10, `--cov 0.8`)

| N | `min_id` | Clusters | Cand edges | Edges/seq | Verified edges | Time (ms) | Throughput (seqs/s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 0.90 | 3,171 | 14,877 | 1.49 | 8,582 | 37.7 | 264,929 |
| 10,000 | 0.50 | 2,457 | 32,754 | 3.28 | 13,231 | 40.2 | 248,565 |
| 50,000 | 0.90 | 12,965 | 98,838 | 1.98 | 49,374 | 225.7 | 221,545 |
| 50,000 | 0.50 | 11,415 | 183,930 | 3.68 | 66,855 | 208.8 | 239,488 |

## Caveats & Limitations

- At `min_seq_id=0.70`, the exact Ukkonen bound (`k=2`) drops to `0` for many sequence lengths, so pruning falls to **0.73%** (while preserving **100.00% recall** by verifying all length-compatible pairs). The exact filter is most effective at **80%–99%** identity.
- Linclust uses a **star graph** per k-mer group, so direct edge recall against an all-vs-all clique (~35–36%) is intentionally much lower than **co-clustering recall** (99.6%–100.0%).
- Linclust scores pairs with **local** Smith-Waterman whereas `--exact-filter` scores pairs with **global** Gotoh alignment; with `--cov 0.0`, Linclust can merge sequences sharing a high-identity local domain whose global identity falls below `min_seq_id`.
- `zclust` depends on [`N283T/zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (`v0.11.2`, pinned in `build.zig.zon`).

## License

MIT License — see [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
