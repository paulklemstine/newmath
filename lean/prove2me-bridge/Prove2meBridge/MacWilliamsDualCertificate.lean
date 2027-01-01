import Mathlib

/-!
# Finite-dimensional LP weak duality and a MacWilliams rational dual certificate

This module proves the finite-dimensional weak duality (Farkas upper-bound)
inequality for linear programs over `ℚ` and instantiates it with exact rational
data from the Round-34 24-dimensional Leech (`Λ₂₄`) finite-energy quantum
MacWilliams LP.

## 1. General finite-dimensional LP weak duality

For `A : Matrix (Fin m) (Fin n) ℚ`, `b : Fin m → ℚ`, `c : Fin n → ℚ`, if

* `x ≥ 0`, `A *ᵥ x ≤ b` (primal feasibility), and
* `y ≥ 0`, `c ≤ Aᵀ *ᵥ y` (dual feasibility),

then `c ⬝ᵥ x ≤ b ⬝ᵥ y`.  The proof uses the exact identity

```
b ⬝ᵥ y - c ⬝ᵥ x
  = ∑ i, y i * (b i - (A *ᵥ x) i) + ∑ j, x j * ((Aᵀ *ᵥ y) j - c j)
```

whose two sums are nonnegative termwise.

## 2. Concrete instantiation from Round 34

The Round-34 output `experiments/output_round34_leech_macwilliams.txt`
benchmark point `(Δ_env, σ) = (0.15, 0.20)` gives the exact rationals

* `alphaCert = 5009/400` (line 132, `alpha_frac = Delta^2 + 1/(2 sigma^2)`),
* `yCert = 423299135319721/604462909807314587353088` (lines 136–137, the
  exact binary value of the LP dual multiplier `y_LP`).

We build a small exact two-shell subproblem of the Round-34 radial shell LP.
The shells are `[0, 1/2]` and `[1/2, 1]` with radial volume weights
`W₀ = (1/2)²⁴ = 1/16777216` and `W₁ = 1 - (1/2)²⁴ = 16777215/16777216` (the
`24`-dimensional ball volume is proportional to `r²⁴`); the scaled volume
budget is `b₀ = 520`, a rational upper bound for `12! / π¹² ≈ 518.249`.  The
shell kernel upper bounds are

* `U₀ = 1` (since `exp(-α r²) ≤ 1`),
* `U₁ = 1 / S₂₄(α/4)`, where `S₂₄(x) = ∑_{n=0}^{24} xⁿ/n!`.  This is the
  exact rational upper bound `exp(-x) ≤ 1/S₂₄(x)` used in the Round-34 script
  (`exact_dual_certificate`, `U = 1/S`, because `eˣ ≥ S₂₄(x)`).  Here
  `x = α (1/2)² = α/4 = 5009/1600`; its explicit reduced value is `U1` below.

The resulting `3 × 2` LP data are

```
A = [[1/16777216, 16777215/16777216],
     [1,           0],
     [0,           1]]
b = [520, 1, 1]
c = [1/16777216, (16777215/16777216) * U1]
x = [1, 0]
y = [yCert, (1/16777216) * (1 - yCert),
     (16777215/16777216) * (U1 - yCert)]
```

and Lean proves `x ≥ 0`, `A x ≤ b`, `y ≥ 0`, `Aᵀ y ≥ c`, and hence the
concrete weak-duality inequality `c ⬝ᵥ x ≤ b ⬝ᵥ y`, i.e.
`1/16777216 ≤ b ⬝ᵥ y` (the dual inequality is an equality here,
`Aᵀ y = c`).  In these unnormalized radial-integral units the objective is
`J = ∫ exp(-α r²) d(r²⁴)` and the physical normalized fidelity is
`F = (α¹²/12!) J`; this small two-shell LP gives only a coarse upper bound
on `J`, not the tight `F_LP24`.

## Honest scope

The Lean formalization proves the exact finite-dimensional duality theorem and
the concrete finite shell LP certificate above.  It does **not** formalize the
10000-shell `d = 24` LP, the continuous dual function
`D_norm(y) = y V α¹²/π¹² + 1 - y ∑_{n=0}^{12} zⁿ/n!` (`z = -ln y`), the
rational `π`/`ln y` interval arithmetic, or the Monte-Carlo fidelity
`F_Λ24`.  The full `d = 24` certified continuous upper bound `F_hi` and its
agreement with `F_LP24 = 0.987627464698640` are established in Python in
Round 34 (`round34/track3-leech-macwilliams.md`, Section 5), not re-proved in
Lean.  The concrete Lean LP certifies only the small two-shell subproblem with
the exact Round-34 constants `alphaCert` and `yCert`.
-/

namespace MacWilliamsDualCertificate

open Matrix
open scoped BigOperators

/-! ## General finite-dimensional LP weak duality -/

/-- **Finite-dimensional LP weak duality / Farkas upper bound** over `ℚ`. -/
theorem lp_weak_duality {m n : ℕ} (A : Matrix (Fin m) (Fin n) ℚ)
    (b : Fin m → ℚ) (c : Fin n → ℚ) (x : Fin n → ℚ) (y : Fin m → ℚ)
    (hx : ∀ j, 0 ≤ x j)
    (hAx : ∀ i, (A *ᵥ x) i ≤ b i)
    (hy : ∀ i, 0 ≤ y i)
    (hAty : ∀ j, c j ≤ (Aᵀ *ᵥ y) j) :
    c ⬝ᵥ x ≤ b ⬝ᵥ y := by
  have hcross :
      (∑ i, y i * (A *ᵥ x) i) = (∑ j, x j * ((Aᵀ *ᵥ y) j)) := by
    simp only [mulVec, transpose_apply, dotProduct, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    ring
  have h1 : (∑ i, y i * (b i - (A *ᵥ x) i)) =
      (∑ i, y i * b i) - ∑ i, y i * (A *ᵥ x) i := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  have h2 : (∑ j, x j * ((Aᵀ *ᵥ y) j - c j)) =
      (∑ j, x j * ((Aᵀ *ᵥ y) j)) - ∑ j, x j * c j := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    ring
  have hdotb : b ⬝ᵥ y = ∑ i, y i * b i := by
    simp only [dotProduct]
    apply Finset.sum_congr rfl
    intro i _
    ring
  have hdotc : c ⬝ᵥ x = ∑ j, x j * c j := by
    simp only [dotProduct]
    apply Finset.sum_congr rfl
    intro j _
    ring
  have hnonneg :
      0 ≤ (∑ i, y i * (b i - (A *ᵥ x) i)) +
          (∑ j, x j * ((Aᵀ *ᵥ y) j - c j)) := by
    apply add_nonneg
    · apply Finset.sum_nonneg
      intro i _
      exact mul_nonneg (hy i) (sub_nonneg.mpr (hAx i))
    · apply Finset.sum_nonneg
      intro j _
      exact mul_nonneg (hx j) (sub_nonneg.mpr (hAty j))
  have hdiff : b ⬝ᵥ y - c ⬝ᵥ x =
      (∑ i, y i * (b i - (A *ᵥ x) i)) +
        (∑ j, x j * ((Aᵀ *ᵥ y) j - c j)) := by
    rw [hdotb, hdotc, h1, h2, hcross]
    ring
  linarith

/-! ## Round-34 exact rational constants -/

/-- `alpha = Δ² + 1/(2σ²) = 5009/400` at `(Δ,σ)=(0.15,0.20)`
(Round-34 output line 132). -/
def alphaCert : ℚ := 5009 / 400

/-- Exact binary value of the Round-34 LP multiplier `y_LP` at
`(Δ,σ)=(0.15,0.20)` (Round-34 output lines 136–137). -/
def yCert : ℚ := 423299135319721 / 604462909807314587353088

/-- First radial shell weight `W₀ = (1/2)^24 = 1/16777216`. -/
def shellW0 : ℚ := 1 / 16777216

/-- Second radial shell weight `W₁ = 1 - (1/2)^24 = 16777215/16777216`. -/
def shellW1 : ℚ := 16777215 / 16777216

/-- Partial exponential `S₂₄(x) = ∑_{n=0}^{24} xⁿ / n!`. -/
def taylor24 (x : ℚ) : ℚ :=
  ∑ n ∈ Finset.range 25, x ^ n / (Nat.factorial n : ℚ)

/-- Exact rational upper bound `U₁ = 1 / S₂₄(α/4)` for `exp(-α (1/2)^2)`,
with `α = 5009/400` (so `α/4 = 5009/1600`). -/
def U1 : ℚ :=
  49156986804236661414720682809126550435888323624960000000000000000000000000000000000000000000000000000 /
    1125118890130455784357098672932382290086664566367146840113259447158368921329233009615364770268715736961

lemma U1_eq_inv_taylor24 : U1 = 1 / taylor24 (alphaCert / 4) := by
  norm_num [U1, taylor24, alphaCert, Finset.sum_range_succ]

lemma yCert_pos : 0 < yCert := by
  norm_num [yCert]

lemma yCert_lt_one : yCert < 1 := by
  norm_num [yCert]

lemma U1_pos : 0 < U1 := by
  norm_num [U1]

lemma yCert_lt_U1 : yCert < U1 := by
  norm_num [yCert, U1]

/-! ## Concrete `3 × 2` LP data -/

/-- Constraint matrix of the two-shell LP: row 0 is the volume constraint with
weights `W₀, W₁`; rows 1 and 2 are the box constraints `x₀ ≤ 1`, `x₁ ≤ 1`. -/
def lpA : Matrix (Fin 3) (Fin 2) ℚ :=
  !![shellW0, shellW1;
     1, 0;
     0, 1]

/-- Right-hand side: scaled volume budget `520 ≥ 12!/π¹²` and unit box caps. -/
def lpb : Fin 3 → ℚ := ![520, 1, 1]

/-- Objective coefficients: `Wⱼ * Uⱼ` with `U₀ = 1`, `U₁ = 1/S₂₄(α/4)`. -/
def lpc : Fin 2 → ℚ := ![shellW0, shellW1 * U1]

/-- Primal feasible point `x = (1, 0)`. -/
def lpx : Fin 2 → ℚ := ![1, 0]

/-- Dual feasible point `y = (yCert, W₀*(1-yCert), W₁*(U1-yCert))`. -/
def lpy : Fin 3 → ℚ := ![yCert, shellW0 * (1 - yCert), shellW1 * (U1 - yCert)]

/-! ## Verification of the four LP hypotheses -/

lemma concrete_x_nonneg : ∀ j, 0 ≤ lpx j := by
  intro j
  fin_cases j <;> norm_num [lpx]

theorem concrete_A_mulVec_le_b : ∀ i, (lpA *ᵥ lpx) i ≤ lpb i := by
  intro i
  fin_cases i <;>
    norm_num [lpA, lpx, lpb, Matrix.mulVec, dotProduct, shellW0, shellW1]

lemma concrete_y_nonneg : ∀ i, 0 ≤ lpy i := by
  have hW0 : 0 < shellW0 := by norm_num [shellW0]
  have hW1 : 0 < shellW1 := by norm_num [shellW1]
  intro i
  fin_cases i
  · simp [lpy]
    exact le_of_lt yCert_pos
  · simp [lpy]
    exact mul_nonneg (le_of_lt hW0) (sub_nonneg.mpr (le_of_lt yCert_lt_one))
  · simp [lpy]
    exact mul_nonneg (le_of_lt hW1) (sub_nonneg.mpr (le_of_lt yCert_lt_U1))

theorem lpA_transpose_mulVec_lpy :
    lpAᵀ *ᵥ lpy = ![shellW0, shellW1 * U1] := by
  funext j
  fin_cases j
  · simp [lpA, lpy, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
    ring
  · simp [lpA, lpy, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
    ring

theorem concrete_A_transpose_mulVec_ge_c :
    ∀ j, lpc j ≤ (lpAᵀ *ᵥ lpy) j := by
  intro j
  rw [lpA_transpose_mulVec_lpy]
  fin_cases j <;> simp [lpc]

/-! ## The concrete weak-duality certificate -/

/-- **Concrete LP weak-duality certificate**: the exact Round-34 constants
`alphaCert`, `yCert` and shell bound `U1` satisfy all four LP hypotheses. -/
theorem concrete_lp_hypotheses :
    (∀ j, 0 ≤ lpx j) ∧
    (∀ i, (lpA *ᵥ lpx) i ≤ lpb i) ∧
    (∀ i, 0 ≤ lpy i) ∧
    (∀ j, lpc j ≤ (lpAᵀ *ᵥ lpy) j) :=
  ⟨concrete_x_nonneg, concrete_A_mulVec_le_b, concrete_y_nonneg,
    concrete_A_transpose_mulVec_ge_c⟩

/-- Concrete weak-duality conclusion for the Round-34 two-shell subproblem:
`c ⬝ᵥ x ≤ b ⬝ᵥ y`. -/
theorem concrete_weak_duality : lpc ⬝ᵥ lpx ≤ lpb ⬝ᵥ lpy :=
  lp_weak_duality lpA lpb lpc lpx lpy concrete_x_nonneg
    concrete_A_mulVec_le_b concrete_y_nonneg
    concrete_A_transpose_mulVec_ge_c

theorem concrete_left_value : lpc ⬝ᵥ lpx = 1 / 16777216 := by
  norm_num [lpc, lpx, dotProduct, Fin.sum_univ_two, shellW0]

theorem concrete_right_value :
    lpb ⬝ᵥ lpy = 520 * yCert + (1 / 16777216) * (1 - yCert) +
      (16777215 / 16777216) * (U1 - yCert) := by
  simp [lpb, lpy, dotProduct, Fin.sum_univ_three, shellW0, shellW1]

/-- The explicit numerical weak-duality upper bound
`1/16777216 ≤ 520 y + (1-y)/16777216 + (16777215/16777216)(U₁ - y)`. -/
theorem concrete_lp_upper_bound :
    (1 / 16777216 : ℚ) ≤ 520 * yCert + (1 / 16777216) * (1 - yCert) +
      (16777215 / 16777216) * (U1 - yCert) := by
  have h := concrete_weak_duality
  rwa [concrete_left_value, concrete_right_value] at h

/-- Every primal-feasible point of this two-shell LP obeys the same concrete
dual upper bound. -/
theorem concrete_lp_optimal_upper_bound (x : Fin 2 → ℚ)
    (hx : ∀ j, 0 ≤ x j)
    (hAx : ∀ i, (lpA *ᵥ x) i ≤ lpb i) :
    lpc ⬝ᵥ x ≤ lpb ⬝ᵥ lpy :=
  lp_weak_duality lpA lpb lpc x lpy hx hAx concrete_y_nonneg
    concrete_A_transpose_mulVec_ge_c

end MacWilliamsDualCertificate
