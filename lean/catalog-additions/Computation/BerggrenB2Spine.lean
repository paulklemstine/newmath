import Mathlib
import Computation.BerggrenPellClassification
import Algebra.BerggrenPellComplete

/-!
# The B₂ Berggren spine: all-`n` Pell alternation, completeness, and hypotenuse recurrence

The finite catalog file `Algebra/BerggrenPellComplete.lean` checks the first five
points of the `B₂` branch of the Berggren tree.  Here we replace those checks by
all-`n` theorems and connect the branch to the general Pell-conic classification
in `Computation/BerggrenPellClassification.lean`.

The seed pairs underlying the `B₂` branch are

`b2Seed 0 = (1, 0),   b2Seed 1 = (2, 1),   b2Seed 2 = (5, 2),   b2Seed 3 = (12, 5), ...`

with recurrence `b2Seed (n+1) = moveM (b2Seed n)`.  They satisfy

* `b2Seed_conic`: `m² - 2mn - n² = (-1)^n`;
* `b2Seed_complete`: these are *all* integer solutions with `m > 0`, `n ≥ 0`;
* `B2iter_eq_seed`: `B2iter n` is exactly the Pythagorean triple of
  `b2Seed (n+1)`;
* `B2hyp_recurrence`: the hypotenuse satisfies `H(n+2) = 6 H(n+1) - H(n)`;
* `B2_iter_leg_diff`: the two legs differ by exactly `1`, with alternating sign.
-/

namespace BerggrenB2Spine

open BerggrenHyperbolic

/-- Seed pair of the `B₂` branch: just the `moveM` iterates of `(1,0)`. -/
def b2Seed : ℕ → ℤ × ℤ
  | 0 => (1, 0)
  | n + 1 => moveM (b2Seed n)

@[simp] lemma b2Seed_zero : b2Seed 0 = (1, 0) := rfl

lemma b2Seed_succ (n : ℕ) : b2Seed (n + 1) = moveM (b2Seed n) := rfl

lemma b2Seed_one : b2Seed 1 = (2, 1) := rfl
lemma b2Seed_two : b2Seed 2 = (5, 2) := by decide
lemma b2Seed_three : b2Seed 3 = (12, 5) := by decide
lemma b2Seed_four : b2Seed 4 = (29, 12) := by decide

lemma b2Seed_add_two (n : ℕ) :
    b2Seed (n + 2) = moveM (moveM (b2Seed n)) := by
  rw [show n + 2 = (n + 1) + 1 by omega, b2Seed_succ, b2Seed_succ]

/-- `moveM` is injective (it is a triangular linear map). -/
lemma moveM_injective : Function.Injective moveM := by
  intro x y h
  obtain ⟨a, b⟩ := x
  obtain ⟨c, d⟩ := y
  simp only [moveM, Prod.mk.injEq] at h
  rcases h with ⟨h1, h2⟩
  have : a = c := h2
  subst this
  have : b = d := by omega
  subst this
  rfl

/-- `moveM²` is the `k = 2` Pell step (catalog: `moveM_moveM_eq_pellStep_two`). -/
lemma moveM_two_eq_pellStep_two (p : ℤ × ℤ) :
    moveM (moveM p) = pellStep 2 p :=
  moveM_moveM_eq_pellStep_two p

/-- **Alternation of the Pell-like conic along the B₂ spine.** -/
theorem b2Seed_conic (n : ℕ) :
    (b2Seed n).1 ^ 2 - 2 * (b2Seed n).1 * (b2Seed n).2 - (b2Seed n).2 ^ 2
      = (-1 : ℤ) ^ n := by
  induction n with
  | zero => norm_num [b2Seed]
  | succ n ih =>
      have hstep :
          (2 * (b2Seed n).1 + (b2Seed n).2) ^ 2
              - 2 * (2 * (b2Seed n).1 + (b2Seed n).2) * (b2Seed n).1
              - (b2Seed n).1 ^ 2
            = -((b2Seed n).1 ^ 2 - 2 * (b2Seed n).1 * (b2Seed n).2
                - (b2Seed n).2 ^ 2) := by ring
      rw [b2Seed_succ]
      simp only [moveM]
      rw [hstep, ih, pow_succ]
      ring

/-- Even indices of the spine are exactly the positive Pell conic orbit
`pellOrbit 2 j` of the catalog classification. -/
theorem pellOrbit_two_eq_b2Seed_even (j : ℕ) :
    pellOrbit 2 j = b2Seed (2 * j) := by
  induction j with
  | zero => rfl
  | succ j ih =>
      show pellStep 2 (pellOrbit 2 j) = b2Seed (2 * (j + 1))
      rw [ih, show 2 * (j + 1) = 2 * j + 2 by omega, b2Seed_add_two]
      rw [moveM_moveM_eq_pellStep_two]

/-- **Completeness.**  Every integer solution of `m² - 2mn - n² = ±1` with
`m > 0`, `n ≥ 0` is a `b2Seed` point. -/
theorem b2Seed_complete (m n : ℤ) (hm : 0 < m) (hn : 0 ≤ n)
    (h : m ^ 2 - 2 * m * n - n ^ 2 = 1 ∨ m ^ 2 - 2 * m * n - n ^ 2 = -1) :
    ∃ k : ℕ, b2Seed k = (m, n) := by
  rcases h with hpos | hneg
  · -- Positive branch: apply the catalog `pell_classification` for `k = 2`.
    have hOn : OnConic 2 (m, n) := by
      simpa [OnConic] using hpos
    obtain ⟨j, hj⟩ := pell_classification (k := 2) (by norm_num) m.toNat (m, n)
      le_rfl hOn hm hn
    refine ⟨2 * j, ?_⟩
    rw [← pellOrbit_two_eq_b2Seed_even j, hj]
  · -- Negative branch: `moveM` maps it injectively to the positive branch.
    have hnpos : 0 < n := by
      rcases eq_or_lt_of_le hn with h0 | h0
      · subst h0
        nlinarith
      · exact h0
    have hposM : (2 * m + n) ^ 2 - 2 * (2 * m + n) * m - m ^ 2 = 1 := by
      nlinarith [hneg]
    have hOn : OnConic 2 (2 * m + n, m) := by
      simpa [OnConic] using hposM
    obtain ⟨j, hj⟩ := pell_classification (k := 2) (by norm_num) (2 * m + n).toNat
      (2 * m + n, m) le_rfl hOn (by nlinarith) (by linarith)
    have hjne : j ≠ 0 := by
      intro h0
      subst h0
      have h01 : ((1 : ℤ), (0 : ℤ)) = (2 * m + n, m) := by
        simpa [pellOrbit] using hj
      have hm0 : m = 0 := by
        have h0 : (0 : ℤ) = m := by simpa using congrArg Prod.snd h01
        omega
      omega
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hjne
    -- `pellOrbit 2 (k+1) = b2Seed (2k+2) = moveM (b2Seed (2k+1))`.
    have heven : pellOrbit 2 (k + 1) = b2Seed (2 * (k + 1)) :=
      pellOrbit_two_eq_b2Seed_even (k + 1)
    have hseed : b2Seed (2 * (k + 1)) = moveM (b2Seed (2 * k + 1)) := by
      have harg : 2 * (k + 1) = (2 * k + 1) + 1 := by omega
      rw [harg, b2Seed_succ]
    have hmove : moveM (b2Seed (2 * k + 1)) = moveM (m, n) := by
      rw [← hseed, ← heven, hj]
      simp [moveM]
    have := moveM_injective hmove
    exact ⟨2 * k + 1, this⟩

/-- **Bridge to the concrete `B₂` branch of `Algebra/BerggrenPellComplete.lean`.**
`B2iter n` is the Pythagorean triple `(m² - n², 2mn, m² + n²)` of
`b2Seed (n+1)`. -/
theorem B2iter_eq_seed (n : ℕ) :
    B2iter n =
      let p := b2Seed (n + 1)
      (p.1 ^ 2 - p.2 ^ 2, 2 * p.1 * p.2, p.1 ^ 2 + p.2 ^ 2) := by
  induction n with
  | zero => decide
  | succ n ih =>
      have hnext : b2Seed (n + 2) = moveM (b2Seed (n + 1)) := by
        rw [show n + 2 = (n + 1) + 1 by omega, b2Seed_succ]
      show ((B2iter n).1 + 2 * (B2iter n).2.1 + 2 * (B2iter n).2.2,
            2 * (B2iter n).1 + (B2iter n).2.1 + 2 * (B2iter n).2.2,
            2 * (B2iter n).1 + 2 * (B2iter n).2.1 + 3 * (B2iter n).2.2)
          = let p := b2Seed (n + 2)
            (p.1 ^ 2 - p.2 ^ 2, 2 * p.1 * p.2, p.1 ^ 2 + p.2 ^ 2)
      rw [ih, hnext]
      simp only [moveM]
      ring_nf

/-- The hypotenuse `B2hyp n` is `(b2Seed (n+1)).1² + (b2Seed (n+1)).2²`. -/
theorem B2hyp_eq_seed (n : ℕ) :
    B2hyp n = (b2Seed (n + 1)).1 ^ 2 + (b2Seed (n + 1)).2 ^ 2 := by
  unfold B2hyp
  rw [B2iter_eq_seed]

/-- The norm of the seed pair. -/
def b2Norm (n : ℕ) : ℤ :=
  (b2Seed n).1 ^ 2 + (b2Seed n).2 ^ 2

/-- Quadratic-form identity behind the hypotenuse recurrence. -/
lemma norm_moveM_two (p : ℤ × ℤ) :
    (moveM (moveM p)).1 ^ 2 + (moveM (moveM p)).2 ^ 2
      = 6 * ((moveM p).1 ^ 2 + (moveM p).2 ^ 2) - (p.1 ^ 2 + p.2 ^ 2) := by
  obtain ⟨m, n⟩ := p
  simp [moveM]
  ring

/-- **All-`n` hypotenuse recurrence.**  `B2hyp (n+2) = 6 B2hyp (n+1) - B2hyp n`. -/
theorem B2hyp_recurrence (n : ℕ) :
    B2hyp (n + 2) = 6 * B2hyp (n + 1) - B2hyp n := by
  rw [B2hyp_eq_seed, B2hyp_eq_seed, B2hyp_eq_seed]
  -- Shift indices to norms of `b2Seed`.
  change b2Norm (n + 3) = 6 * b2Norm (n + 2) - b2Norm (n + 1)
  unfold b2Norm
  rw [show n + 3 = (n + 1) + 2 by omega, show n + 2 = (n + 1) + 1 by omega,
    b2Seed_add_two]
  rw [b2Seed_succ]
  exact norm_moveM_two (b2Seed (n + 1))

/-- **All-`n` leg difference.**  The legs of `B2iter n` differ by `1` with
alternating sign: `leg₂ - leg₁ = (-1)^n`. -/
theorem B2_iter_leg_diff (n : ℕ) :
    (B2iter n).2.1 - (B2iter n).1 = (-1 : ℤ) ^ n := by
  rw [B2iter_eq_seed]
  dsimp only
  have hdiff : 2 * (b2Seed (n + 1)).1 * (b2Seed (n + 1)).2
        - ((b2Seed (n + 1)).1 ^ 2 - (b2Seed (n + 1)).2 ^ 2)
      = -((b2Seed (n + 1)).1 ^ 2
        - 2 * (b2Seed (n + 1)).1 * (b2Seed (n + 1)).2
        - (b2Seed (n + 1)).2 ^ 2) := by ring
  rw [hdiff, b2Seed_conic (n + 1), pow_succ]
  ring

/-- **All-`n` Pythagorean identity** for the concrete `B₂` branch. -/
theorem B2iter_pyth (n : ℕ) :
    (B2iter n).1 ^ 2 + (B2iter n).2.1 ^ 2 = (B2iter n).2.2 ^ 2 := by
  rw [B2iter_eq_seed]
  dsimp only
  ring

/-- Even spine points lie on the exact geodesic `pellOrbit 2`, with hyperbolic
distance `j · pellStepLength 2` from the base point. -/
theorem b2Seed_even_dist (j : ℕ) :
    dist (node ((b2Seed (2 * j)).1 : ℝ) ((b2Seed (2 * j)).2 : ℝ))
      (node 1 0)
      = (j : ℝ) * pellStepLength (2 : ℝ) := by
  have h := dist_base_pellOrbit (2 : ℤ) (by norm_num) j
  rw [← pellOrbit_two_eq_b2Seed_even j]
  change dist (node ((pellOrbit 2 j).1 : ℝ) ((pellOrbit 2 j).2 : ℝ)) base
    = (j : ℝ) * pellStepLength (2 : ℝ)
  rw [dist_comm]
  exact h

end BerggrenB2Spine
