# Third-Party Notices

`zclust` itself is a **clean-room, original implementation** licensed under the [MIT License](LICENSE). No source code was copied from MMseqs2, CD-HIT, or any GPL/LGPL/non-commercial package.

This document distinguishes `zclust`'s MIT license from upstream algorithms, published scoring matrices, reduced alphabets, dependencies, and optional verification tooling.

## Runtime Dependencies

- **`zbiokit-commons`** (`https://github.com/N283T/zbiokit-commons`)
  - License: MIT License (Copyright (c) 2026 N283T)
  - Used for: FASTA I/O (`io/seq.zig`), file reading (`io/file.zig`), caller-participating parallel loops (`thread.zig`), and cross-backend SIMD bitmask helpers (`simd.zig`).

## Referenced Algorithms & Published Parameters (Not Copied Source)

- **Linclust linear-time clustering algorithm**
  - Reference: Steinegger, M. & Söding, J., *Clustering huge protein sequence sets in linear time*, Nature Communications **9**, 2542 (2018).
  - Note: Only the published algorithmic concepts (reduced-alphabet k-mer extraction, k-mer grouping with longest sequence as center, ungapped diagonal prefilter, banded alignment, greedy set-cover) were implemented from scratch in Zig. The upstream reference implementation **MMseqs2** (`soedinglab/MMseqs2`, originally GPL-3.0, subsequently relicensed to MIT) is cited for algorithmic lineage only; no MMseqs2 source code or headers are included in `zclust`.
- **CD-HIT short-word filtering concept**
  - Reference: Li, W. & Godzik, A., *Cd-hit: a fast program for clustering and comparing large sets of protein or nucleotide sequences*, Bioinformatics **22**, 1658–1659 (2006); Fu, L. et al., Bioinformatics **28**, 3150–3152 (2012).
  - Note: Only the published exact short-word / length-ratio filtering concepts were implemented independently in Zig. The reference implementation **CD-HIT** is licensed under GPL-2.0; no CD-HIT source code or headers are included in `zclust`.
- **Q-gram lower bound lemma**
  - Reference: Ukkonen, E., *Approximate string-matching with q-grams and maximal matches*, Theoretical Computer Science **92**, 191–211 (1992).
  - Formalized from scratch in pure Lean 4 in [`proofs/QGramLowerBound.lean`](proofs/QGramLowerBound.lean).
- **Gotoh affine-gap dynamic programming**
  - Reference: Gotoh, O., *An improved algorithm for matching biological sequences*, Journal of Molecular Biology **162**, 705–708 (1982).
- **BLOSUM62 substitution matrix**
  - Reference: Henikoff, S. & Henikoff, J. G., *Amino acid substitution matrices from protein blocks*, PNAS **89**, 10915–10919 (1992). Published numerical matrix distributed by NCBI as public-domain scientific data.
- **Murphy-10 reduced amino acid alphabet**
  - Reference: Murphy, L. R., Wallqvist, A., & Levy, R. M., *Simplified amino acid alphabets for protein fold recognition and implications for folding*, Protein Engineering **13**, 149–152 (2000).
- **MMseqs2-13 reduced amino acid alphabet**
  - Published 13-letter amino acid grouping from Steinegger & Söding (2017/2018); grouping table only, no source code copied.
- **SplitMix64 mixing function**
  - Reference: Steele, G. L., Lea, D., & Flood, C. H., *Fast splittable pseudorandom number generators*, OOPSLA (2014); public-domain reference constants by Sebastiano Vigna.

## Optional Verification & Benchmarking Dependencies (Not Bundled)

- **Biopython** (`Bio.Align.PairwiseAligner`) — used exclusively inside `scripts/verify_zclust_oracle.py` via `uv run --with biopython` as an independent exact affine-gap global alignment oracle. Biopython is distributed under the Biopython License Agreement / BSD 3-Clause License.
- **Lean 4** (Apache-2.0) — used exclusively to type-check `proofs/QGramLowerBound.lean` (no Mathlib dependency).
- **RCSB PDB mmCIF structures** — test sequences are extracted locally by the user into `~/.cache/zclust/` and are not committed to this repository (PDB Archive data is CC0 1.0).
