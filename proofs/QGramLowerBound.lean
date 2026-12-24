/-!
  Pure Lean 4 Formal Verification of zclust's Exact Filter Guarantees.

  Zero external dependencies (no Mathlib), zero unfinished holes, zero custom assumptions.

  Proves:
  1. `qgram_pigeonhole_lower_bound` (Hamming distance):
     For any two sequences `a b : Nat → α` of length `L`, window width `k`, and
     Hamming distance `mismatches a b L ≤ d`, they share at least
     `(L + 1 - k) - d * k` contiguous `k`-mers (zero false negatives).
  2. `edit_qgram_lower_bound` (Ukkonen 1992 edit distance, multiset overlap):
     For any edit alignment trace `tr` with `e` edits (substitutions, deletions,
     insertions) mapping source `s1` to target `s2`, and any `k ≥ 1`, the multiset
     intersection `bagOverlap (kmers k s1) (kmers k s2)` is at least
     `(s1.length + 1 - k) - e * k` (exact match for `src/cdhit.zig`).
  3. `length_ratio_bidir_bound`:
     `L_short < cov * L_long` (written over `Nat`: `cov_den * L_short < cov_num * L_long`)
     precludes any alignment of length `≤ L_short` achieving bidirectional coverage `≥ cov`.
  4. `global_identity_length_bound`:
     `L_short < id * L_long` precludes any global alignment achieving `n_matches / aln_len ≥ id`.
  5. `identity_to_max_edits` & `exact_filter_zero_false_negatives`:
     Connects global alignment identity `≥ id_num / id_den` directly to `zclust`'s
     `minSharedQGrams` threshold in `src/cdhit.zig`, proving zero false negatives.
-/

namespace ZClust

/-! ## Part 1: Hamming Q-Gram / Pigeonhole Lower Bound -/

/-- Number of mismatching positions in `[0, L)`. -/
def mismatches {α : Type} [DecidableEq α] (a b : Nat → α) : Nat → Nat
  | 0 => 0
  | L + 1 => mismatches a b L + if a L ≠ b L then 1 else 0

/-- True iff the contiguous `k`-mer starting at `i` matches exactly in `a` and `b`. -/
def isKmerMatch {α : Type} (a b : Nat → α) (k i : Nat) : Prop :=
  ∀ j, j < k → a (i + j) = b (i + j)

/-- Decidable check for `isKmerMatch` by recursion on `k`. -/
def kmerEq {α : Type} [DecidableEq α] (a b : Nat → α) (i : Nat) : Nat → Bool
  | 0 => true
  | k + 1 => kmerEq a b i k && decide (a (i + k) = b (i + k))

theorem kmerEq_true_iff {α : Type} [DecidableEq α] (a b : Nat → α) (i k : Nat) :
    kmerEq a b i k = true ↔ isKmerMatch a b k i := by
  induction k with
  | zero =>
    simp [kmerEq, isKmerMatch]
  | succ k ih =>
    constructor
    · intro h j hj
      simp only [kmerEq, Bool.and_eq_true, decide_eq_true_eq] at h
      by_cases hlt : j < k
      · exact ih.mp h.1 j hlt
      · have heq : j = k := by omega
        subst heq
        exact h.2
    · intro h
      simp only [kmerEq, Bool.and_eq_true, decide_eq_true_eq]
      exact ⟨ih.mpr (fun j hj => h j (by omega)), h k (by omega)⟩

/-- Number of matching `k`-mers among starting positions `[0, n)`. -/
def sharedKmers {α : Type} [DecidableEq α] (a b : Nat → α) (k : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sharedKmers a b k n + if kmerEq a b n k then 1 else 0

/-- Number of broken (non-matching) `k`-mers among starting positions `[0, n)`. -/
def brokenKmers {α : Type} [DecidableEq α] (a b : Nat → α) (k : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => brokenKmers a b k n + if kmerEq a b n k then 0 else 1

theorem shared_add_broken {α : Type} [DecidableEq α] (a b : Nat → α) (k n : Nat) :
    sharedKmers a b k n + brokenKmers a b k n = n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sharedKmers, brokenKmers]
    cases h : kmerEq a b n k <;> simp <;> omega

/-- Does any mismatch in `[0, L)` fall inside the window `[i, i + k)`? -/
def windowHasMismatch {α : Type} [DecidableEq α] (a b : Nat → α) (i k : Nat) : Bool :=
  !kmerEq a b i k

/-- Count how many windows `[i, i + k)` with `i < n` contain position `p`. -/
def windowsCovering (k p : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => windowsCovering k p n + if n ≤ p ∧ p < n + k then 1 else 0

/-- Sharp bound: `windowsCovering k p n` is bounded above by `k` (and `n + k - (p + 1)`). -/
private theorem windowsCovering_bound (k p n : Nat) :
    windowsCovering k p n ≤ if p + 1 ≤ n then k else n + k - (p + 1) := by
  induction n with
  | zero =>
    simp [windowsCovering]
  | succ n ih =>
    simp only [windowsCovering]
    by_cases h : n ≤ p ∧ p < n + k
    · rw [ite_eq_left h]
      by_cases hle1 : p + 1 ≤ n + 1
      · rw [ite_eq_left hle1]
        have heq : ¬ (p + 1 ≤ n) := by omega
        rw [ite_eq_right heq] at ih
        omega
      · rw [ite_eq_right hle1]
        have heq : ¬ (p + 1 ≤ n) := by omega
        rw [ite_eq_right heq] at ih
        omega
    · rw [ite_eq_right h, Nat.add_zero]
      by_cases hle1 : p + 1 ≤ n + 1
      · rw [ite_eq_left hle1]
        by_cases hle2 : p + 1 ≤ n
        · rw [ite_eq_left hle2] at ih; exact ih
        · rw [ite_eq_right hle2] at ih; omega
      · rw [ite_eq_right hle1]
        have heq : ¬ (p + 1 ≤ n) := by omega
        rw [ite_eq_right heq] at ih
        omega

theorem windowsCovering_le_k (k p n : Nat) : windowsCovering k p n ≤ k := by
  have h := windowsCovering_bound k p n
  by_cases hle : p + 1 ≤ n
  · simp only [hle, ite_true] at h; exact h
  · simp only [hle, ite_false] at h; omega

/-- Weighted count of broken windows covered by mismatches in `[0, L)`. -/
def brokenByMismatches {α : Type} [DecidableEq α] (a b : Nat → α) (k n : Nat) : Nat → Nat
  | 0 => 0
  | L + 1 =>
    brokenByMismatches a b k n L +
      if a L ≠ b L then windowsCovering k L n else 0

theorem brokenByMismatches_le_mul {α : Type} [DecidableEq α] (a b : Nat → α) (k n L : Nat) :
    brokenByMismatches a b k n L ≤ mismatches a b L * k := by
  induction L with
  | zero => simp [brokenByMismatches, mismatches]
  | succ L ih =>
    simp only [brokenByMismatches, mismatches]
    by_cases hne : a L ≠ b L
    · rw [ite_eq_left hne, ite_eq_left hne]
      have hw := windowsCovering_le_k k L n
      calc brokenByMismatches a b k n L + windowsCovering k L n
          ≤ mismatches a b L * k + k := Nat.add_le_add ih hw
        _ = (mismatches a b L + 1) * k := by
            rw [Nat.add_mul, Nat.one_mul]
    · rw [ite_eq_right hne, ite_eq_right hne, Nat.add_zero, Nat.add_zero]
      exact ih

/-- Every broken `k`-mer starting at `i` contains at least one mismatch position `p ∈ [i, i+k)`. -/
private theorem broken_kmer_has_mismatch {α : Type} [DecidableEq α] (a b : Nat → α) (i k : Nat)
    (h : kmerEq a b i k = false) :
    ∃ p, i ≤ p ∧ p < i + k ∧ a p ≠ b p := by
  induction k with
  | zero => simp [kmerEq] at h
  | succ k ih =>
    simp only [kmerEq, Bool.and_eq_false_iff, decide_eq_false_iff_not] at h
    cases h with
    | inl h1 =>
      rcases ih h1 with ⟨p, hlo, hhi, hne⟩
      exact ⟨p, hlo, by omega, hne⟩
    | inr h2 =>
      exact ⟨i + k, by omega, by omega, h2⟩

/-- Contribution of position `p` to indicator `n' ≤ p ∧ p < n' + k` in `brokenByMismatches`. -/
private def mismAtWindow {α : Type} [DecidableEq α] (a b : Nat → α) (i k : Nat) : Nat → Nat
  | 0 => 0
  | L + 1 => mismAtWindow a b i k L + if a L ≠ b L ∧ i ≤ L ∧ L < i + k then 1 else 0

private theorem brokenByMismatches_split {α : Type} [DecidableEq α] (a b : Nat → α) (k n L : Nat) :
    brokenByMismatches a b k (n + 1) L =
      brokenByMismatches a b k n L + mismAtWindow a b n k L := by
  induction L with
  | zero => simp [brokenByMismatches, mismAtWindow]
  | succ L ih =>
    simp only [brokenByMismatches, mismAtWindow, windowsCovering]
    by_cases hne : a L ≠ b L
    · by_cases hcov : n ≤ L ∧ L < n + k
      · simp [hne, hcov, ih]; omega
      · simp [hne, hcov, ih]; omega
    · simp [hne, ih]

private theorem mismAtWindow_ge_one {α : Type} [DecidableEq α] (a b : Nat → α) (i k L p : Nat)
    (hpL : p < L) (hlo : i ≤ p) (hhi : p < i + k) (hne : a p ≠ b p) :
    1 ≤ mismAtWindow a b i k L := by
  induction L with
  | zero => omega
  | succ L ih =>
    simp only [mismAtWindow]
    by_cases h : p = L
    · subst h
      simp [hne, hlo, hhi]
    · have := ih (by omega)
      omega

theorem brokenKmers_le_brokenByMismatches {α : Type} [DecidableEq α] (a b : Nat → α) (k n L : Nat)
    (hlen : n + k ≤ L + 1) :
    brokenKmers a b k n ≤ brokenByMismatches a b k n L := by
  induction n with
  | zero => simp [brokenKmers]
  | succ n ih =>
    rw [brokenByMismatches_split]
    simp only [brokenKmers]
    have hprev := ih (by omega)
    cases hk : kmerEq a b n k with
    | true =>
      simp only [ite_true, Nat.add_zero]
      omega
    | false =>
      simp only [Bool.false_eq_true, ite_false]
      rcases broken_kmer_has_mismatch a b n k hk with ⟨p, hlo, hhi, hne⟩
      have hge := mismAtWindow_ge_one a b n k L p (by omega) hlo hhi hne
      omega

/-- **Theorem 1 (Hamming Q-Gram / Pigeonhole Lower Bound)**:
    If two sequences `a, b` of length `L` differ at most at `d` positions,
    they share at least `(L + 1 - k) - d * k` contiguous `k`-mers (for `k ≥ 1`). -/
theorem qgram_pigeonhole_lower_bound {α : Type} [DecidableEq α]
    (a b : Nat → α) (L k d : Nat) (hd : mismatches a b L ≤ d) :
    (L + 1 - k) - d * k ≤ sharedKmers a b k (L + 1 - k) := by
  have hpart := shared_add_broken a b k (L + 1 - k)
  by_cases hLk : k ≤ L + 1
  · have hlen : (L + 1 - k) + k ≤ L + 1 := by omega
    have hb1 := brokenKmers_le_brokenByMismatches a b k (L + 1 - k) L hlen
    have hb2 := brokenByMismatches_le_mul a b k (L + 1 - k) L
    have hb3 : mismatches a b L * k ≤ d * k := Nat.mul_le_mul_right k hd
    omega
  · have hn0 : L + 1 - k = 0 := by omega
    rw [hn0]
    simp

/-- **Corollary 1 (Hamming Zero False Negatives)**:
    If fewer than `(L + 1 - k) - d * k` contiguous `k`-mers match,
    the Hamming distance strictly exceeds `d`. -/
theorem qgram_zero_false_negatives {α : Type} [DecidableEq α]
    (a b : Nat → α) (L k d : Nat)
    (hfail : sharedKmers a b k (L + 1 - k) < (L + 1 - k) - d * k) :
    d < mismatches a b L := by
  by_cases h : mismatches a b L ≤ d
  · have hlb := qgram_pigeonhole_lower_bound a b L k d h
    omega
  · omega

/-! ## Part 2: Exact Length-Ratio Coverage & Global Identity Bounds -/

/-- **Theorem 2 (Exact Length-Ratio Bidirectional Coverage Bound)**:
    If an alignment covers at most `L_short` residues and satisfies bidirectional
    coverage `cov_num / cov_den` against `L_long` (`cov_num * L_long ≤ cov_den * aln_len`),
    then necessarily `cov_num * L_long ≤ cov_den * L_short`. -/
theorem length_ratio_bidir_bound
    (L_short L_long aln_len cov_num cov_den : Nat)
    (haln : aln_len ≤ L_short)
    (hcov : cov_num * L_long ≤ cov_den * aln_len) :
    cov_num * L_long ≤ cov_den * L_short :=
  Nat.le_trans hcov (Nat.mul_le_mul_left cov_den haln)

/-- Contrapositive: `L_short < (cov_num / cov_den) * L_long` precludes bidirectional coverage. -/
theorem length_ratio_zero_false_negatives
    (L_short L_long aln_len cov_num cov_den : Nat)
    (haln : aln_len ≤ L_short)
    (hprune : cov_den * L_short < cov_num * L_long) :
    cov_den * aln_len < cov_num * L_long := by
  have := Nat.mul_le_mul_left cov_den haln
  omega

/-- **Theorem 3 (Global Alignment Identity Length-Ratio Bound)**:
    If a global alignment satisfies `n_matches / aln_len ≥ id_num / id_den`,
    with `n_matches ≤ L_short` and `L_long ≤ aln_len`,
    then `id_num * L_long ≤ id_den * L_short`. -/
theorem global_identity_length_bound
    (L_short L_long n_matches aln_len id_num id_den : Nat)
    (hmatch : n_matches ≤ L_short)
    (hlong : L_long ≤ aln_len)
    (hid : id_num * aln_len ≤ id_den * n_matches) :
    id_num * L_long ≤ id_den * L_short := by
  calc id_num * L_long
      ≤ id_num * aln_len := Nat.mul_le_mul_left id_num hlong
    _ ≤ id_den * n_matches := hid
    _ ≤ id_den * L_short := Nat.mul_le_mul_left id_den hmatch

/-- **Theorem 4 (Identity Threshold to Maximum Edit Count)**:
    Matches `maxEditsBound` in `src/cdhit.zig`:
    if `id_num * aln_len ≤ id_den * n_matches`, `n_matches + e = aln_len`,
    `n_matches ≤ L_short`, `id_num ≤ id_den`, and `0 < id_num`,
    then `e ≤ ((id_den - id_num) * L_short) / id_num`. -/
theorem identity_to_max_edits
    (L_short n_matches e aln_len id_num id_den : Nat)
    (hpos : 0 < id_num)
    (hle : id_num ≤ id_den)
    (hsum : n_matches + e = aln_len)
    (hmatch : n_matches ≤ L_short)
    (hid : id_num * aln_len ≤ id_den * n_matches) :
    e ≤ ((id_den - id_num) * L_short) / id_num := by
  have h1 : id_num * e ≤ (id_den - id_num) * n_matches := by
    have hsplit : id_num * aln_len = id_num * n_matches + id_num * e := by
      rw [← hsum, Nat.mul_add]
    have hsub : id_den * n_matches = (id_den - id_num) * n_matches + id_num * n_matches := by
      rw [← Nat.add_mul, Nat.sub_add_cancel hle]
    omega
  have h2 : id_num * e ≤ (id_den - id_num) * L_short :=
    Nat.le_trans h1 (Nat.mul_le_mul_left (id_den - id_num) hmatch)
  exact Nat.le_div_iff_mul_le hpos |>.mpr (by rw [Nat.mul_comm]; exact h2)

/-! ## Part 3: Ukkonen (1992) Edit-Distance Q-Gram Multiset Lower Bound -/

/-- Multiset intersection size `|a ∩_bag b|` computed by deleting one match at a time. -/
def bagOverlap {α : Type} [DecidableEq α] : List α → List α → Nat
  | [], _ => 0
  | x :: xs, ys =>
    if x ∈ ys then 1 + bagOverlap xs (ys.erase x) else bagOverlap xs ys

/-- Removing an element from `ys` preserves `cs.Sublist ys` if `x ∉ cs`, or removes one `x` from `cs`. -/
private theorem sublist_erase {α : Type} [DecidableEq α] {cs ys : List α} (x : α)
    (h : cs.Sublist ys) : (cs.erase x).Sublist (ys.erase x) := by
  induction h with
  | slnil => simp
  | cons a hsub ih =>
    by_cases hxa : x = a
    · subst hxa
      rw [List.erase_cons_head]
      exact List.Sublist.trans (List.erase_sublist) hsub
    · rw [List.erase_cons_tail (by simp [Ne.symm hxa])]
      exact List.Sublist.cons a ih
  | cons_cons a _ ih =>
    by_cases hxa : x = a
    · subst hxa
      simp only [List.erase_cons_head]
      assumption
    · rw [List.erase_cons_tail (by simp [Ne.symm hxa]),
          List.erase_cons_tail (by simp [Ne.symm hxa])]
      exact List.Sublist.cons_cons a ih

private theorem sublist_of_cons_not_mem {α : Type} [DecidableEq α] {cs xs : List α} {x : α}
    (h : cs.Sublist (x :: xs)) (hnot : x ∉ cs) : cs.Sublist xs := by
  cases h with
  | cons _ h' => exact h'
  | cons_cons _ _ =>
    exfalso
    exact hnot (List.mem_cons_self ..)

/-- If `cs` is a sublist of both `xs` and `ys`, then `cs.length ≤ bagOverlap xs ys`. -/
theorem common_sublist_le_bagOverlap {α : Type} [DecidableEq α] :
    ∀ (xs ys cs : List α), cs.Sublist xs → cs.Sublist ys → cs.length ≤ bagOverlap xs ys := by
  intro xs
  induction xs with
  | nil =>
    intro _ cs hx _
    cases hx
    simp [bagOverlap]
  | cons x xs ih =>
    intro ys cs hx hy
    simp only [bagOverlap]
    by_cases hym : x ∈ ys
    · simp only [hym, ite_true]
      by_cases hcm : x ∈ cs
      · have hx' : (cs.erase x).Sublist xs := by
          have := sublist_erase x hx
          rwa [List.erase_cons_head] at this
        have hy' : (cs.erase x).Sublist (ys.erase x) := sublist_erase x hy
        have hih := ih (ys.erase x) (cs.erase x) hx' hy'
        have hlen := List.length_erase_of_mem hcm
        omega
      · have hx' : cs.Sublist xs := sublist_of_cons_not_mem hx hcm
        have hy' : cs.Sublist (ys.erase x) := by
          have := sublist_erase x hy
          rwa [List.erase_of_not_mem hcm] at this
        have hih := ih (ys.erase x) cs hx' hy'
        omega
    · simp only [hym, ite_false]
      have hcm : x ∉ cs := fun hm => hym (hy.subset hm)
      exact ih ys cs (sublist_of_cons_not_mem hx hcm) hy

/-- All contiguous `k`-mers of a list `s`. -/
def kmers {α : Type} (k : Nat) : List α → List (List α)
  | [] => []
  | s@(_ :: rest) =>
    if k ≤ s.length then s.take k :: kmers k rest else []

/-- An alignment decomposed into exact match runs separated by single edit operations. -/
inductive EditStep (α : Type) where
  | sub (c1 c2 : α)
  | del (c1 : α)
  | ins (c2 : α)

structure EditTrace (α : Type) where
  runs : List (List α)
  edits : List (EditStep α)
  /-- `runs.length = edits.length + 1` (each edit sits between two match runs). -/
  balanced : runs.length = edits.length + 1

def stepSrc {α : Type} : EditStep α → List α
  | .sub c1 _ => [c1]
  | .del c1 => [c1]
  | .ins _ => []

def stepTgt {α : Type} : EditStep α → List α
  | .sub _ c2 => [c2]
  | .del _ => []
  | .ins c2 => [c2]

def renderSrc {α : Type} : List (List α) → List (EditStep α) → List α
  | [], _ => []
  | [r], _ => r
  | r :: rs, [] => r ++ renderSrc rs []
  | r :: rs, e :: es => r ++ stepSrc e ++ renderSrc rs es

def renderTgt {α : Type} : List (List α) → List (EditStep α) → List α
  | [], _ => []
  | [r], _ => r
  | r :: rs, [] => r ++ renderTgt rs []
  | r :: rs, e :: es => r ++ stepTgt e ++ renderTgt rs es

/-- Concatenate all intact `k`-mers coming purely from inside the exact match runs. -/
def intactKmers {α : Type} (k : Nat) : List (List α) → List (List α)
  | [] => []
  | r :: rs => kmers k r ++ intactKmers k rs

/-- Number of contiguous `k`-mers wholly contained inside the match runs. -/
def intactCount {α : Type} (k : Nat) : List (List α) → Nat
  | [] => 0
  | r :: rs => (r.length + 1 - k) + intactCount k rs

theorem kmers_length {α : Type} (k : Nat) (s : List α) (hk : 1 ≤ k) :
    (kmers k s).length = s.length + 1 - k := by
  induction s with
  | nil =>
    simp [kmers]
    omega
  | cons a rest ih =>
    simp only [kmers, List.length_cons]
    split <;> simp [List.length_cons, ih] <;> omega

theorem intactKmers_length {α : Type} (k : Nat) (rs : List (List α)) (hk : 1 ≤ k) :
    (intactKmers k rs).length = intactCount k rs := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    simp [intactKmers, intactCount, List.length_append, kmers_length k r hk, ih]

/-- **Core Combinatorial Inequality for Edit Traces**:
    `renderSrc.length ≤ intactCount k runs + edits.length * k + (k - 1)` for `k ≥ 1`. -/
theorem renderSrc_length_le_intact {α : Type} (k : Nat) (hk : 1 ≤ k) :
    ∀ (rs : List (List α)) (es : List (EditStep α)),
      rs.length = es.length + 1 →
      (renderSrc rs es).length ≤ intactCount k rs + es.length * k + (k - 1) := by
  intro rs
  induction rs with
  | nil =>
    intro es h
    simp at h
  | cons r rs ih =>
    intro es h
    cases rs with
    | nil =>
      cases es with
      | nil =>
        simp [renderSrc, intactCount]
        omega
      | cons _ _ =>
        simp at h
    | cons r' rs' =>
      cases es with
      | nil =>
        simp at h
      | cons e es' =>
        simp only [List.length_cons] at h
        have hstep_len : (stepSrc e).length ≤ 1 := by
          cases e <;> simp [stepSrc]
        have hih := ih es' (by simp only [List.length_cons]; omega)
        simp only [renderSrc, intactCount, List.length_append, List.length_cons] at hih ⊢
        have hmul : (es'.length + 1) * k = es'.length * k + k := by
          rw [Nat.add_mul, Nat.one_mul]
        rw [hmul]
        omega

/-- **Theorem 5 (Edit-Distance Intact Q-Gram Lower Bound, Ukkonen 1992)**:
    Any alignment trace with `e = edits.length` edit operations preserves at least
    `(src.length + 1 - k) - e * k` intact contiguous `k`-mers shared verbatim
    between source and target! -/
theorem edit_intact_qgram_lower_bound {α : Type} (k : Nat) (hk : 1 ≤ k) (tr : EditTrace α) :
    ((renderSrc tr.runs tr.edits).length + 1 - k) - tr.edits.length * k
      ≤ intactCount k tr.runs := by
  have h := renderSrc_length_le_intact k hk tr.runs tr.edits tr.balanced
  omega

theorem kmers_sublist_append_left {α : Type} (k : Nat) (p q : List α) :
    (kmers k p).Sublist (kmers k (p ++ q)) := by
  induction p with
  | nil => simp [kmers]
  | cons a rest ih =>
    simp only [List.cons_append, kmers]
    split
    · next h =>
      have h' : k ≤ (a :: (rest ++ q)).length := by
        simp only [List.length_cons, List.length_append] at h ⊢; omega
      simp only [h', ite_true]
      have htake : (a :: (rest ++ q)).take k = (a :: rest).take k := by
        cases k with
        | zero => rfl
        | succ k' =>
          simp only [List.take_succ_cons]
          congr 1
          simp only [List.length_cons] at h
          exact List.take_append_of_le_length (by omega)
      rw [htake]
      exact List.Sublist.cons_cons _ ih
    · exact List.nil_sublist _

private theorem kmers_eq_nil_of_lt {α : Type} (k : Nat) (s : List α) (h : s.length < k) :
    kmers k s = [] := by
  cases s with
  | nil => rfl
  | cons a rest =>
    simp only [kmers]
    split
    · omega
    · rfl

theorem kmers_sublist_append_right {α : Type} (k : Nat) (p q : List α) :
    (kmers k q).Sublist (kmers k (p ++ q)) := by
  induction p with
  | nil => simp
  | cons a rest ih =>
    simp only [List.cons_append, kmers]
    split
    · exact List.Sublist.cons _ ih
    · next h =>
      have hqlt : q.length < k := by
        simp only [List.length_cons, List.length_append] at h
        omega
      rw [kmers_eq_nil_of_lt k q hqlt]
      exact List.nil_sublist _

private theorem kmers_append_sublist {α : Type} (k : Nat) (p q : List α) :
    (kmers k p ++ kmers k q).Sublist (kmers k (p ++ q)) := by
  induction p with
  | nil => simp [kmers]
  | cons a rest ih =>
    simp only [List.cons_append, kmers]
    split
    · next h =>
      have h' : k ≤ (a :: (rest ++ q)).length := by
        simp only [List.length_cons, List.length_append] at h ⊢; omega
      simp only [h', ite_true, List.cons_append]
      have htake : (a :: (rest ++ q)).take k = (a :: rest).take k := by
        cases k with
        | zero => rfl
        | succ k' =>
          simp only [List.take_succ_cons]
          congr 1
          simp only [List.length_cons] at h
          exact List.take_append_of_le_length (by omega)
      rw [htake]
      exact List.Sublist.cons_cons _ ih
    · simp only [List.nil_append]
      exact kmers_sublist_append_right k (a :: rest) q

private theorem intactKmers_sublist_renderSrc {α : Type} (k : Nat) :
    ∀ (rs : List (List α)) (es : List (EditStep α)),
      (intactKmers k rs).Sublist (kmers k (renderSrc rs es)) := by
  intro rs
  induction rs with
  | nil => intro _; simp [intactKmers]
  | cons r rs ih =>
    intro es
    cases rs with
    | nil => simp [intactKmers, renderSrc]
    | cons r' rs' =>
      cases es with
      | nil =>
        simp only [intactKmers, renderSrc]
        exact List.Sublist.trans
          (List.Sublist.append_left (ih []) _)
          (kmers_append_sublist k r (renderSrc (r' :: rs') []))
      | cons e es' =>
        simp only [intactKmers, renderSrc, List.append_assoc]
        have hstep := kmers_append_sublist k r (stepSrc e ++ renderSrc (r' :: rs') es')
        have hmid := List.Sublist.append_left
          (List.Sublist.trans (ih es') (kmers_sublist_append_right k (stepSrc e) _))
          (kmers k r)
        exact List.Sublist.trans hmid hstep

private theorem intactKmers_sublist_renderTgt {α : Type} (k : Nat) :
    ∀ (rs : List (List α)) (es : List (EditStep α)),
      (intactKmers k rs).Sublist (kmers k (renderTgt rs es)) := by
  intro rs
  induction rs with
  | nil => intro _; simp [intactKmers]
  | cons r rs ih =>
    intro es
    cases rs with
    | nil => simp [intactKmers, renderTgt]
    | cons r' rs' =>
      cases es with
      | nil =>
        simp only [intactKmers, renderTgt]
        exact List.Sublist.trans
          (List.Sublist.append_left (ih []) _)
          (kmers_append_sublist k r (renderTgt (r' :: rs') []))
      | cons e es' =>
        simp only [intactKmers, renderTgt, List.append_assoc]
        have hstep := kmers_append_sublist k r (stepTgt e ++ renderTgt (r' :: rs') es')
        have hmid := List.Sublist.append_left
          (List.Sublist.trans (ih es') (kmers_sublist_append_right k (stepTgt e) _))
          (kmers k r)
        exact List.Sublist.trans hmid hstep

/-- **Theorem 5b (Exact Multiset Bag-Overlap Q-Gram Lower Bound, Ukkonen 1992)**:
    Directly guarantees `|Q(s1) ∩_bag Q(s2)| ≥ (s1.length + 1 - k) - e * k`. -/
theorem edit_qgram_bag_lower_bound {α : Type} [DecidableEq α]
    (k : Nat) (hk : 1 ≤ k) (tr : EditTrace α) :
    ((renderSrc tr.runs tr.edits).length + 1 - k) - tr.edits.length * k
      ≤ bagOverlap (kmers k (renderSrc tr.runs tr.edits)) (kmers k (renderTgt tr.runs tr.edits)) := by
  have h1 := edit_intact_qgram_lower_bound k hk tr
  have hlen : (intactKmers k tr.runs).length = intactCount k tr.runs :=
    intactKmers_length k tr.runs hk
  have hbag := common_sublist_le_bagOverlap
    (kmers k (renderSrc tr.runs tr.edits))
    (kmers k (renderTgt tr.runs tr.edits))
    (intactKmers k tr.runs)
    (intactKmers_sublist_renderSrc k tr.runs tr.edits)
    (intactKmers_sublist_renderTgt k tr.runs tr.edits)
  omega

/-- **Theorem 6 (Exact Global Filter Zero-False-Negative Theorem)**:
    Directly matches `minSharedQGrams` in `src/cdhit.zig`:
    For any edit trace with `n_matches` matched positions (sum of run lengths)
    and `e = tr.edits.length` edits, if `n_matches / (n_matches + e) ≥ id_num / id_den`
    and `n_matches ≤ src.length` and `k ≥ 1`, then the exact threshold
    `(src.length + 1 - k) - (((id_den - id_num) * src.length) / id_num) * k`
    never exceeds `intactCount k tr.runs`. -/
theorem exact_filter_zero_false_negatives {α : Type}
    (k id_num id_den n_matches : Nat) (tr : EditTrace α)
    (hk : 1 ≤ k)
    (hpos : 0 < id_num)
    (hle : id_num ≤ id_den)
    (hmatch : n_matches ≤ (renderSrc tr.runs tr.edits).length)
    (hid : id_num * (n_matches + tr.edits.length) ≤ id_den * n_matches) :
    ((renderSrc tr.runs tr.edits).length + 1 - k) -
      (((id_den - id_num) * (renderSrc tr.runs tr.edits).length) / id_num) * k
      ≤ intactCount k tr.runs := by
  have he : tr.edits.length ≤ ((id_den - id_num) * (renderSrc tr.runs tr.edits).length) / id_num :=
    identity_to_max_edits
      (renderSrc tr.runs tr.edits).length
      n_matches
      tr.edits.length
      (n_matches + tr.edits.length)
      id_num
      id_den
      hpos hle rfl hmatch hid
  have hlb := edit_intact_qgram_lower_bound k hk tr
  have hmul : tr.edits.length * k ≤
      (((id_den - id_num) * (renderSrc tr.runs tr.edits).length) / id_num) * k :=
    Nat.mul_le_mul_right k he
  omega

end ZClust
