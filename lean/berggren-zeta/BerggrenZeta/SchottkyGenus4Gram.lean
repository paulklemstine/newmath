import Mathlib

/-!
# Four-dimensional Gram matrices: `GL₄(ℤ)` determinant invariance, even diagonals,
and the canonical `D₄` root Gram matrix

This module extends the `2 × 2` Siegel Gram invariance of
`Prove2meBridge/SiegelGramInvariance.lean` to the `4 × 4` Gram matrix of four
vectors `v1 v2 v3 v4 : Fin d → ℝ`:

```
T4(v1,v2,v3,v4) = (vi · vj)_{i,j ∈ {0,1,2,3}}.
```

## Main results

1. **Positive semidefiniteness.**  `dotProduct_T4_mulVec` identifies the
   quadratic form with the squared norm of `x₀ v₁ + x₁ v₂ + x₂ v₃ + x₃ v₄`,
   and `T4_posSemidef : (T4 v1 v2 v3 v4).PosSemidef` follows.
2. **`GL₄(ℤ)` determinant invariance.**  `liftInt4` lifts an integer matrix to
   `ℝ`, `det_liftInt4` records `det (liftInt4 U) = (U.det : ℝ)`,
   `det_conj_transpose_mul_4` proves `det (Uᵀ T U) = det T * (det U)²`, and
   `det_conj_transpose_mul_eq_of_det_pm_one` proves `det (Uᵀ T U) = det T`
   when `det U = ±1`.  The Gram specialization is `det_T4_conj_unimodular`.
3. **Even-lattice diagonal parity.**  For
   `IsEvenLattice L := ∀ v ∈ L, Even (dotInt v v)`, the diagonals of the
   integer Gram matrix `gramInt4 v1 v2 v3 v4` are even
   (`evenLattice_gramInt4_diag_even`), and the diagonal entries of the real
   Gram matrix are of the form `2 m` (`evenLattice_T4_diagonal_even`).
4. **Canonical `D₄` root Gram matrix.**  `TD4` is the explicit symmetric
   `4 × 4` integer matrix
   `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]` of determinant `4`.
   Its leading principal minors have determinants `2, 3, 4, 4`
   (`TD4_leading_minor_det_1` … `TD4_leading_minor_det_4`), and its
   quadratic form has an exact sum-of-squares completion
   (`twelve_mul_quad_TD4`, `TD4_quadForm_pos_of_ne_zero`).  The real version
   is positive definite: `TD4R_posDef : TD4R.PosDef`.

## Honest scope

Everything here is finite-dimensional linear algebra over `ℝ` and `ℤ`.  The
even-lattice predicate is the defining condition `∀ v ∈ L, Even (dotInt v v)`;
no classification of lattices, root systems, or Schottky forms is formalized.
The Sylvester principal-minor determinants are proved explicitly, while
positive definiteness itself is proved by an independent sum-of-squares
completion (no appeal to a Sylvester criterion is needed).
-/

namespace BerggrenZeta.SchottkyGenus4Gram

open scoped BigOperators
open Matrix

/-! ## Real inner product and the `4 × 4` Gram matrix -/

/-- Standard real dot product on `ℝ^d`. -/
def dotR {d : ℕ} (v w : Fin d → ℝ) : ℝ := ∑ i, v i * w i

/-- Standard real squared norm on `ℝ^d`. -/
def normSqR {d : ℕ} (v : Fin d → ℝ) : ℝ := ∑ i, v i ^ 2

lemma dotR_comm {d : ℕ} (v w : Fin d → ℝ) : dotR v w = dotR w v := by
  simp only [dotR]
  apply Finset.sum_congr rfl
  intro i _
  ring

lemma dotR_self_eq_normSqR {d : ℕ} (v : Fin d → ℝ) : dotR v v = normSqR v := by
  simp only [dotR, normSqR, sq]

/-- The `4 × 4` Gram matrix of four real vectors. -/
def T4 {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![dotR v1 v1, dotR v1 v2, dotR v1 v3, dotR v1 v4;
     dotR v2 v1, dotR v2 v2, dotR v2 v3, dotR v2 v4;
     dotR v3 v1, dotR v3 v2, dotR v3 v3, dotR v3 v4;
     dotR v4 v1, dotR v4 v2, dotR v4 v3, dotR v4 v4]

lemma T4_symm {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) :
    (T4 v1 v2 v3 v4)ᵀ = T4 v1 v2 v3 v4 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [T4, dotR_comm]

lemma T4_isHermitian {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) :
    (T4 v1 v2 v3 v4).IsHermitian := by
  apply Matrix.IsHermitian.ext
  intro i j
  fin_cases i <;> fin_cases j <;> simp [T4, dotR_comm]

/-- The quadratic form of `T4` is the squared norm of
`x₀ v₁ + x₁ v₂ + x₂ v₃ + x₃ v₄`. -/
theorem dotProduct_T4_mulVec {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) (x : Fin 4 → ℝ) :
    star x ⬝ᵥ (T4 v1 v2 v3 v4 *ᵥ x) =
      ∑ k, (x 0 * v1 k + x 1 * v2 k + x 2 * v3 k + x 3 * v4 k) ^ 2 := by
  have hL : star x ⬝ᵥ (T4 v1 v2 v3 v4 *ᵥ x) =
      (x 0 * x 0) * (dotR v1 v1) + (x 0 * x 1) * (dotR v1 v2) +
        (x 0 * x 2) * (dotR v1 v3) + (x 0 * x 3) * (dotR v1 v4) +
        (x 1 * x 0) * (dotR v2 v1) + (x 1 * x 1) * (dotR v2 v2) +
        (x 1 * x 2) * (dotR v2 v3) + (x 1 * x 3) * (dotR v2 v4) +
        (x 2 * x 0) * (dotR v3 v1) + (x 2 * x 1) * (dotR v3 v2) +
        (x 2 * x 2) * (dotR v3 v3) + (x 2 * x 3) * (dotR v3 v4) +
        (x 3 * x 0) * (dotR v4 v1) + (x 3 * x 1) * (dotR v4 v2) +
        (x 3 * x 2) * (dotR v4 v3) + (x 3 * x 3) * (dotR v4 v4) := by
    simp [T4, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
    ring
  have hterm : ∀ k, (x 0 * v1 k + x 1 * v2 k + x 2 * v3 k + x 3 * v4 k) ^ 2 =
      (x 0 * x 0) * (v1 k * v1 k) + (x 0 * x 1) * (v1 k * v2 k) +
        (x 0 * x 2) * (v1 k * v3 k) + (x 0 * x 3) * (v1 k * v4 k) +
        (x 1 * x 0) * (v2 k * v1 k) + (x 1 * x 1) * (v2 k * v2 k) +
        (x 1 * x 2) * (v2 k * v3 k) + (x 1 * x 3) * (v2 k * v4 k) +
        (x 2 * x 0) * (v3 k * v1 k) + (x 2 * x 1) * (v3 k * v2 k) +
        (x 2 * x 2) * (v3 k * v3 k) + (x 2 * x 3) * (v3 k * v4 k) +
        (x 3 * x 0) * (v4 k * v1 k) + (x 3 * x 1) * (v4 k * v2 k) +
        (x 3 * x 2) * (v4 k * v3 k) + (x 3 * x 3) * (v4 k * v4 k) := by
    intro k
    ring
  rw [hL]
  simp only [dotR]
  rw [Finset.sum_congr rfl (fun k _ => hterm k)]
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum]

/-- **Positive semidefiniteness** of the `4 × 4` Gram matrix. -/
theorem T4_posSemidef {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) :
    (T4 v1 v2 v3 v4).PosSemidef := by
  apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (T4_isHermitian v1 v2 v3 v4)
  intro x
  rw [dotProduct_T4_mulVec]
  exact Finset.sum_nonneg (fun k _ => sq_nonneg _)

/-- The determinant is nonnegative: `0 ≤ det T4` (Gram determinant). -/
theorem T4_det_nonneg {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) :
    0 ≤ (T4 v1 v2 v3 v4).det := by
  simpa using (T4_posSemidef v1 v2 v3 v4).det_nonneg

/-! ## `GL₄(ℤ)` determinant invariance -/

/-- Entrywise real lift of an integer `4 × 4` matrix. -/
def liftInt4 (U : Matrix (Fin 4) (Fin 4) ℤ) : Matrix (Fin 4) (Fin 4) ℝ :=
  U.map (Int.castRingHom ℝ)

lemma det_liftInt4 (U : Matrix (Fin 4) (Fin 4) ℤ) :
    (liftInt4 U).det = (U.det : ℝ) := by
  simpa [liftInt4] using (Int.cast_det (R := ℝ) U).symm

/-- **Determinant conjugation identity** in dimension 4:
`det(Uᵀ T U) = det T * (det U)²`. -/
theorem det_conj_transpose_mul_4 (T : Matrix (Fin 4) (Fin 4) ℝ)
    (U : Matrix (Fin 4) (Fin 4) ℤ) :
    ((liftInt4 U)ᵀ * T * liftInt4 U).det = T.det * ((U.det : ℝ) ^ 2) := by
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, det_liftInt4]
  ring

/-- **Unimodular invariance**: for `U ∈ GL₄(ℤ)` (`det U = ±1`),
`det(Uᵀ T U) = det T`. -/
theorem det_conj_transpose_mul_eq_of_det_pm_one
    (T : Matrix (Fin 4) (Fin 4) ℝ) (U : Matrix (Fin 4) (Fin 4) ℤ)
    (hU : U.det = 1 ∨ U.det = -1) :
    ((liftInt4 U)ᵀ * T * liftInt4 U).det = T.det := by
  rw [det_conj_transpose_mul_4]
  rcases hU with h | h <;> simp [h]

/-- Unimodular determinant invariance specialized to a Gram matrix `T4`. -/
theorem det_T4_conj_unimodular {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ)
    (U : Matrix (Fin 4) (Fin 4) ℤ) (hU : U.det = 1 ∨ U.det = -1) :
    ((liftInt4 U)ᵀ * T4 v1 v2 v3 v4 * liftInt4 U).det =
      (T4 v1 v2 v3 v4).det :=
  det_conj_transpose_mul_eq_of_det_pm_one (T4 v1 v2 v3 v4) U hU

/-- An explicit unimodular example: the coordinate swap `U = [[0,1,0,0],[1,0,0,0],
[0,0,1,0],[0,0,0,1]]` has determinant `-1`. -/
def swapU : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 1, 0, 0; 1, 0, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1]

theorem swapU_det : swapU.det = -1 := by decide

theorem det_T4_swap_unimodular {d : ℕ} (v1 v2 v3 v4 : Fin d → ℝ) :
    ((liftInt4 swapU)ᵀ * T4 v1 v2 v3 v4 * liftInt4 swapU).det =
      (T4 v1 v2 v3 v4).det :=
  det_T4_conj_unimodular v1 v2 v3 v4 swapU (Or.inr swapU_det)

/-! ## Even-lattice diagonal parity -/

/-- Standard integer dot product on `ℤ^d`. -/
def dotInt {d : ℕ} (v w : Fin d → ℤ) : ℤ := ∑ i, v i * w i

/-- Integer Gram matrix of four integer vectors. -/
def gramInt4 {d : ℕ} (v1 v2 v3 v4 : Fin d → ℤ) : Matrix (Fin 4) (Fin 4) ℤ :=
  !![dotInt v1 v1, dotInt v1 v2, dotInt v1 v3, dotInt v1 v4;
     dotInt v2 v1, dotInt v2 v2, dotInt v2 v3, dotInt v2 v4;
     dotInt v3 v1, dotInt v3 v2, dotInt v3 v3, dotInt v3 v4;
     dotInt v4 v1, dotInt v4 v2, dotInt v4 v3, dotInt v4 v4]

/-- Predicate: every vector in a `ℤ`-submodule has even squared norm. -/
def IsEvenLattice {d : ℕ} (L : Submodule ℤ (Fin d → ℤ)) : Prop :=
  ∀ v ∈ L, Even (dotInt v v)

/-- **Even-lattice Gram diagonals (integer)**: all four diagonal entries of
`gramInt4 v1 v2 v3 v4` are even for vectors in an even lattice. -/
theorem evenLattice_gramInt4_diag_even {d : ℕ} {L : Submodule ℤ (Fin d → ℤ)}
    (hL : IsEvenLattice L) {v1 v2 v3 v4 : Fin d → ℤ}
    (h1 : v1 ∈ L) (h2 : v2 ∈ L) (h3 : v3 ∈ L) (h4 : v4 ∈ L) :
    Even (gramInt4 v1 v2 v3 v4 0 0) ∧
    Even (gramInt4 v1 v2 v3 v4 1 1) ∧
    Even (gramInt4 v1 v2 v3 v4 2 2) ∧
    Even (gramInt4 v1 v2 v3 v4 3 3) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simpa [gramInt4] using hL v1 h1
  · simpa [gramInt4] using hL v2 h2
  · simpa [gramInt4] using hL v3 h3
  · simpa [gramInt4] using hL v4 h4

/-- Embed an integer vector into `ℝ^d`. -/
def toRealVec {d : ℕ} (v : Fin d → ℤ) : Fin d → ℝ := fun i => (v i : ℝ)

lemma dotR_toRealVec {d : ℕ} (v w : Fin d → ℤ) :
    dotR (toRealVec v) (toRealVec w) = (dotInt v w : ℝ) := by
  simp [dotR, dotInt, toRealVec]

lemma T4_toRealVec_eq_map_gramInt4 {d : ℕ} (v1 v2 v3 v4 : Fin d → ℤ) :
    T4 (toRealVec v1) (toRealVec v2) (toRealVec v3) (toRealVec v4) =
      (gramInt4 v1 v2 v3 v4).map (Int.castRingHom ℝ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [T4, gramInt4, dotR_toRealVec]

/-- **Even-lattice Gram diagonals (real)**: if the vectors lie in an even
lattice of integer vectors, each diagonal entry of the real Gram matrix `T4`
is `2 m` for an integer `m`. -/
theorem evenLattice_T4_diagonal_even {d : ℕ} {L : Submodule ℤ (Fin d → ℤ)}
    (hL : IsEvenLattice L) {v1 v2 v3 v4 : Fin d → ℤ}
    (h1 : v1 ∈ L) (h2 : v2 ∈ L) (h3 : v3 ∈ L) (h4 : v4 ∈ L) :
    (∃ m : ℤ, T4 (toRealVec v1) (toRealVec v2) (toRealVec v3) (toRealVec v4) 0 0 =
        (2 * (m : ℝ))) ∧
    (∃ m : ℤ, T4 (toRealVec v1) (toRealVec v2) (toRealVec v3) (toRealVec v4) 1 1 =
        (2 * (m : ℝ))) ∧
    (∃ m : ℤ, T4 (toRealVec v1) (toRealVec v2) (toRealVec v3) (toRealVec v4) 2 2 =
        (2 * (m : ℝ))) ∧
    (∃ m : ℤ, T4 (toRealVec v1) (toRealVec v2) (toRealVec v3) (toRealVec v4) 3 3 =
        (2 * (m : ℝ))) := by
  have h1e := hL v1 h1
  have h2e := hL v2 h2
  have h3e := hL v3 h3
  have h4e := hL v4 h4
  refine ⟨?_, ?_, ?_, ?_⟩
  · rcases h1e with ⟨m, hm⟩
    refine ⟨m, ?_⟩
    have hcast : ((dotInt v1 v1 : ℤ) : ℝ) = 2 * (m : ℝ) := by
      rw [hm]; push_cast; ring
    simpa [T4, dotR_toRealVec] using hcast
  · rcases h2e with ⟨m, hm⟩
    refine ⟨m, ?_⟩
    have hcast : ((dotInt v2 v2 : ℤ) : ℝ) = 2 * (m : ℝ) := by
      rw [hm]; push_cast; ring
    simpa [T4, dotR_toRealVec] using hcast
  · rcases h3e with ⟨m, hm⟩
    refine ⟨m, ?_⟩
    have hcast : ((dotInt v3 v3 : ℤ) : ℝ) = 2 * (m : ℝ) := by
      rw [hm]; push_cast; ring
    simpa [T4, dotR_toRealVec] using hcast
  · rcases h4e with ⟨m, hm⟩
    refine ⟨m, ?_⟩
    have hcast : ((dotInt v4 v4 : ℤ) : ℝ) = 2 * (m : ℝ) := by
      rw [hm]; push_cast; ring
    simpa [T4, dotR_toRealVec] using hcast

/-- The concrete even lattice `D₄ = {v ∈ ℤ⁴ : 2 ∣ ∑ vᵢ}` has even squared
norm. -/
def D4Lattice : Submodule ℤ (Fin 4 → ℤ) where
  carrier := {v | 2 ∣ ∑ i, v i}
  zero_mem' := by simp
  add_mem' := by
    intro a b ha hb
    change 2 ∣ ∑ i, (a + b) i
    simp only [Pi.add_apply, Finset.sum_add_distrib]
    exact dvd_add ha hb
  smul_mem' := by
    intro c v hv
    change 2 ∣ ∑ i, (c • v) i
    have hsum : ∑ i, (c • v) i = c * ∑ i, v i := by
      simp [Finset.mul_sum]
    rw [hsum]
    exact dvd_mul_of_dvd_right hv c

/-- `D₄` is an even lattice: the sum of an integer vector's coordinates is even
iff its squared norm is even, and membership forces the former. -/
theorem D4Lattice_isEven : IsEvenLattice D4Lattice := by
  intro v hv
  have hsum : Even (∑ i, v i) := even_iff_two_dvd.mpr hv
  have hdiff : dotInt v v - ∑ i, v i = ∑ i, (v i ^ 2 - v i) := by
    simp [dotInt, Finset.sum_sub_distrib, sq]
  have he : Even (dotInt v v - ∑ i, v i) := by
    rw [hdiff, even_iff_two_dvd]
    apply Finset.dvd_sum
    intro i _
    rcases Int.even_mul_pred_self (v i) with ⟨m, hm⟩
    have hsq : v i ^ 2 - v i = v i * (v i - 1) := by ring
    rw [hsq, hm]
    exact ⟨m, by ring⟩
  rcases hsum with ⟨k, hk⟩
  rcases he with ⟨l, hl⟩
  refine ⟨l + k, ?_⟩
  have : dotInt v v = (dotInt v v - ∑ i, v i) + ∑ i, v i := by ring
  rw [this, hl, hk]
  ring

/-! ## The canonical `D₄` root Gram matrix -/

/-- The canonical `D₄` root-system Gram matrix (Cartan matrix of `D₄`). -/
def TD4 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![2, -1, 0, 0;
     -1, 2, -1, -1;
     0, -1, 2, 0;
     0, -1, 0, 2]

/-- Real version of `TD4`. -/
def TD4R : Matrix (Fin 4) (Fin 4) ℝ := TD4.map (Int.castRingHom ℝ)

theorem det_TD4 : TD4.det = 4 := by decide

theorem det_TD4R : TD4R.det = 4 := by
  have h : TD4R = liftInt4 TD4 := rfl
  rw [h, det_liftInt4, det_TD4]
  norm_num

/-- Leading `k × k` principal submatrix of `TD4`. -/
def leadingMinor (k : ℕ) (hk : k ≤ 4) : Matrix (Fin k) (Fin k) ℤ :=
  TD4.submatrix (Fin.castLE hk) (Fin.castLE hk)

theorem TD4_leading_minor_det_1 :
    (leadingMinor 1 (by norm_num)).det = 2 := by decide

theorem TD4_leading_minor_det_2 :
    (leadingMinor 2 (by norm_num)).det = 3 := by decide

theorem TD4_leading_minor_det_3 :
    (leadingMinor 3 (by norm_num)).det = 4 := by decide

theorem TD4_leading_minor_det_4 :
    (leadingMinor 4 (by norm_num)).det = 4 := by decide

/-- Sylvester principal-minor data `2, 3, 4, 4`, all positive. -/
theorem TD4_leading_minors :
    (leadingMinor 1 (by norm_num)).det = 2 ∧
    (leadingMinor 2 (by norm_num)).det = 3 ∧
    (leadingMinor 3 (by norm_num)).det = 4 ∧
    (leadingMinor 4 (by norm_num)).det = 4 :=
  ⟨TD4_leading_minor_det_1, TD4_leading_minor_det_2,
    TD4_leading_minor_det_3, TD4_leading_minor_det_4⟩

/-- Explicit quadratic form of `TD4` on `ℤ⁴`. -/
lemma quad_TD4 (v : Fin 4 → ℤ) :
    v ⬝ᵥ (TD4 *ᵥ v) =
      2 * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2 + v 3 ^ 2 -
        v 0 * v 1 - v 1 * v 2 - v 1 * v 3) := by
  simp [TD4, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  ring

/-- Exact sum-of-squares completion for the `D₄` quadratic form. -/
lemma twelve_mul_quad_TD4 (v : Fin 4 → ℤ) :
    12 * (v ⬝ᵥ (TD4 *ᵥ v)) =
      6 * (2 * v 0 - v 1) ^ 2 +
        2 * (3 * v 1 - 2 * v 2 - 2 * v 3) ^ 2 +
        4 * (2 * v 2 - v 3) ^ 2 + 12 * v 3 ^ 2 := by
  simp [TD4, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  ring

/-- **Positive definiteness of `TD4` on `ℤ⁴`.** -/
theorem TD4_quadForm_pos_of_ne_zero (v : Fin 4 → ℤ) (hv : v ≠ 0) :
    0 < v ⬝ᵥ (TD4 *ᵥ v) := by
  have hnonneg : 0 ≤ v ⬝ᵥ (TD4 *ᵥ v) := by
    have h := twelve_mul_quad_TD4 v
    nlinarith [sq_nonneg (2 * v 0 - v 1 : ℤ),
      sq_nonneg (3 * v 1 - 2 * v 2 - 2 * v 3 : ℤ),
      sq_nonneg (2 * v 2 - v 3 : ℤ), sq_nonneg (v 3 : ℤ)]
  have hne : v ⬝ᵥ (TD4 *ᵥ v) ≠ 0 := by
    intro h0
    have h := twelve_mul_quad_TD4 v
    rw [h0, mul_zero] at h
    have hA : (2 * v 0 - v 1) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * v 0 - v 1 : ℤ),
        sq_nonneg (3 * v 1 - 2 * v 2 - 2 * v 3 : ℤ),
        sq_nonneg (2 * v 2 - v 3 : ℤ), sq_nonneg (v 3 : ℤ)]
    have hB : (3 * v 1 - 2 * v 2 - 2 * v 3) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * v 0 - v 1 : ℤ),
        sq_nonneg (3 * v 1 - 2 * v 2 - 2 * v 3 : ℤ),
        sq_nonneg (2 * v 2 - v 3 : ℤ), sq_nonneg (v 3 : ℤ)]
    have hC : (2 * v 2 - v 3) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * v 0 - v 1 : ℤ),
        sq_nonneg (3 * v 1 - 2 * v 2 - 2 * v 3 : ℤ),
        sq_nonneg (2 * v 2 - v 3 : ℤ), sq_nonneg (v 3 : ℤ)]
    have hD : (v 3 : ℤ) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * v 0 - v 1 : ℤ),
        sq_nonneg (3 * v 1 - 2 * v 2 - 2 * v 3 : ℤ),
        sq_nonneg (2 * v 2 - v 3 : ℤ), sq_nonneg (v 3 : ℤ)]
    have hx4 : v 3 = 0 := sq_eq_zero_iff.mp hD
    have hC' : 2 * v 2 - v 3 = 0 := sq_eq_zero_iff.mp hC
    have hB' : 3 * v 1 - 2 * v 2 - 2 * v 3 = 0 := sq_eq_zero_iff.mp hB
    have hA' : 2 * v 0 - v 1 = 0 := sq_eq_zero_iff.mp hA
    have hx3 : v 2 = 0 := by linarith
    have hx2 : v 1 = 0 := by linarith
    have hx1 : v 0 = 0 := by linarith
    apply hv
    funext i
    fin_cases i <;> simp [hx1, hx2, hx3, hx4]
  exact lt_of_le_of_ne hnonneg (Ne.symm hne)

/-- Exact real quadratic form of `TD4R`. -/
lemma quad_TD4R (x : Fin 4 → ℝ) :
    x ⬝ᵥ (TD4R *ᵥ x) =
      2 * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 -
        x 0 * x 1 - x 1 * x 2 - x 1 * x 3) := by
  simp [TD4R, TD4, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  ring

/-- Exact sum-of-squares completion over `ℝ`. -/
lemma twelve_mul_quad_TD4R (x : Fin 4 → ℝ) :
    12 * (x ⬝ᵥ (TD4R *ᵥ x)) =
      6 * (2 * x 0 - x 1) ^ 2 +
        2 * (3 * x 1 - 2 * x 2 - 2 * x 3) ^ 2 +
        4 * (2 * x 2 - x 3) ^ 2 + 12 * x 3 ^ 2 := by
  simp [TD4R, TD4, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  ring

lemma TD4R_isHermitian : TD4R.IsHermitian := by
  apply Matrix.IsHermitian.ext
  intro i j
  fin_cases i <;> fin_cases j <;> simp [TD4R, TD4]

/-- **Positive definiteness of the real `D₄` Gram matrix** as a
`Matrix.PosDef`. -/
theorem TD4R_posDef : TD4R.PosDef := by
  apply Matrix.PosDef.of_dotProduct_mulVec_pos TD4R_isHermitian
  intro x hx
  have hstar : star x ⬝ᵥ (TD4R *ᵥ x) = x ⬝ᵥ (TD4R *ᵥ x) := by
    simp
  rw [hstar]
  have hnonneg : 0 ≤ x ⬝ᵥ (TD4R *ᵥ x) := by
    have h := twelve_mul_quad_TD4R x
    nlinarith [sq_nonneg (2 * x 0 - x 1), sq_nonneg (3 * x 1 - 2 * x 2 - 2 * x 3),
      sq_nonneg (2 * x 2 - x 3), sq_nonneg (x 3)]
  have hne : x ⬝ᵥ (TD4R *ᵥ x) ≠ 0 := by
    intro h0
    have h := twelve_mul_quad_TD4R x
    rw [h0, mul_zero] at h
    have hA : (2 * x 0 - x 1) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * x 0 - x 1), sq_nonneg (3 * x 1 - 2 * x 2 - 2 * x 3),
        sq_nonneg (2 * x 2 - x 3), sq_nonneg (x 3)]
    have hB : (3 * x 1 - 2 * x 2 - 2 * x 3) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * x 0 - x 1), sq_nonneg (3 * x 1 - 2 * x 2 - 2 * x 3),
        sq_nonneg (2 * x 2 - x 3), sq_nonneg (x 3)]
    have hC : (2 * x 2 - x 3) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * x 0 - x 1), sq_nonneg (3 * x 1 - 2 * x 2 - 2 * x 3),
        sq_nonneg (2 * x 2 - x 3), sq_nonneg (x 3)]
    have hD : (x 3) ^ 2 = 0 := by
      nlinarith [sq_nonneg (2 * x 0 - x 1), sq_nonneg (3 * x 1 - 2 * x 2 - 2 * x 3),
        sq_nonneg (2 * x 2 - x 3), sq_nonneg (x 3)]
    have hx4 : x 3 = 0 := sq_eq_zero_iff.mp hD
    have hC' : 2 * x 2 - x 3 = 0 := sq_eq_zero_iff.mp hC
    have hB' : 3 * x 1 - 2 * x 2 - 2 * x 3 = 0 := sq_eq_zero_iff.mp hB
    have hA' : 2 * x 0 - x 1 = 0 := sq_eq_zero_iff.mp hA
    have hx3 : x 2 = 0 := by linarith
    have hx2 : x 1 = 0 := by linarith
    have hx1 : x 0 = 0 := by linarith
    apply hx
    funext i
    fin_cases i <;> simp [hx1, hx2, hx3, hx4]
  exact lt_of_le_of_ne hnonneg (Ne.symm hne)

/-- Every nonzero vector has strictly positive `D₄` norm squared. -/
theorem TD4R_quadForm_pos_of_ne_zero (x : Fin 4 → ℝ) (hx : x ≠ 0) :
    0 < x ⬝ᵥ (TD4R *ᵥ x) := by
  have h := TD4R_posDef.dotProduct_mulVec_pos hx
  simpa using h

end SchottkyGenus4Gram
