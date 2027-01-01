import Mathlib

/-!
# Bivariate-Bicycle qLDPC CSS Orthogonality Theorem over `𝔽₂`

This module formalizes the exact algebraic engine behind Bivariate-Bicycle (BB)
quantum LDPC codes — including IBM's `[[144, 12, 12]]` Gross Code (`l = 12, m = 6`)
and our Round 37 `[[72, 12, 6]]` code (`l = 6, m = 6`):

1. **General CSS Orthogonality Theorem (`css_orthogonality_of_commute`):**
   Over `𝔽₂ = ZMod 2`, for any finite index type `α` and any two commuting matrices
   `A, B : Matrix α α (ZMod 2)` (`A * B = B * A`), the block parity-check matrices
   `H_X = [A | B]` and `H_Z = [Bᵀ | Aᵀ]` satisfy `H_X * H_Zᵀ = A * B + B * A = 0`.
2. **Bivariate Polynomial Commutativity (`bivPoly_commute`):**
   Any two bivariate polynomials in commuting ring elements `X, Y` (`X * Y = Y * X`)
   commute, locking in `A * B = B * A` for every BB code specification
   `A = p(x, y)`, `B = q(x, y)`.
3. **2D Torus Shift-Matrix Instantiation (`torusShiftX_comm_Y`, `grossCode_css_orthogonal`,
   `bb72_css_orthogonal`):**
   Constructs the cyclic shift matrices `X, Y` on `ZMod l × ZMod m`, proves
   `X * Y = Y * X`, and certifies `H_X * H_Zᵀ = 0` for the exact IBM Gross Code
   (`A = X³ + Y + Y²`, `B = Y³ + X + X²` on `ZMod 12 × ZMod 6`) and Round 37's
   `[[72, 12, 6]]` code (`ZMod 6 × ZMod 6`).
-/

namespace BerggrenZeta.CSSOrthogonalityQLDPC

open Matrix

/-- Horizontal block matrix `H_X = [A | B]` over `ZMod 2`. -/
def H_X {α : Type*} (A B : Matrix α α (ZMod 2)) : Matrix α (α ⊕ α) (ZMod 2) :=
  Matrix.of fun i j => Sum.elim (A i) (B i) j

/-- Horizontal block matrix `H_Z = [Bᵀ | Aᵀ]` over `ZMod 2`. -/
def H_Z {α : Type*} (A B : Matrix α α (ZMod 2)) : Matrix α (α ⊕ α) (ZMod 2) :=
  Matrix.of fun i j => Sum.elim (Bᵀ i) (Aᵀ i) j

/-- Entrywise expansion `H_X(A, B) * H_Z(A, B)ᵀ = A * B + B * A`. -/
theorem H_X_mul_H_Z_transpose {α : Type*} [Fintype α] [DecidableEq α]
    (A B : Matrix α α (ZMod 2)) :
    H_X A B * (H_Z A B)ᵀ = A * B + B * A := by
  ext i k
  simp [H_X, H_Z, Matrix.mul_apply, Fintype.sum_sum_type, Matrix.transpose_apply]

/-- Characteristic-2 cancellation: `x + x = 0` in `ZMod 2`. -/
lemma zmod2_add_self (x : ZMod 2) : x + x = 0 := by
  fin_cases x <;> decide

/-- **CSS Orthogonality Theorem for Commuting Block Matrices over `𝔽₂`:**
If `A * B = B * A` in `Matrix α α (ZMod 2)`, then `H_X A B * (H_Z A B)ᵀ = 0`. -/
theorem css_orthogonality_of_commute {α : Type*} [Fintype α] [DecidableEq α]
    (A B : Matrix α α (ZMod 2)) (hcomm : A * B = B * A) :
    H_X A B * (H_Z A B)ᵀ = 0 := by
  rw [H_X_mul_H_Z_transpose, hcomm]
  ext i k
  simp [zmod2_add_self]

/-! ### Bivariate Polynomials in Commuting Generators -/

/-- Evaluate a list of monomial exponents `(a, b)` as `∑ X^a * Y^b` in any ring `R`. -/
def evalBiv {R : Type*} [Semiring R] (X Y : R) (terms : List (ℕ × ℕ)) : R :=
  (terms.map fun ab => X ^ ab.1 * Y ^ ab.2).sum

lemma commute_monomial {R : Type*} [Semiring R] {X Y : R} (hXY : Commute X Y)
    (a b c d : ℕ) :
    Commute (X ^ a * Y ^ b) (X ^ c * Y ^ d) := by
  have h1 : Commute (X ^ a) (X ^ c) := (Commute.refl X).pow_pow a c
  have h2 : Commute (X ^ a) (Y ^ d) := hXY.pow_pow a d
  have h3 : Commute (Y ^ b) (X ^ c) := hXY.symm.pow_pow b c
  have h4 : Commute (Y ^ b) (Y ^ d) := (Commute.refl Y).pow_pow b d
  exact (h1.mul_right h2).mul_left (h3.mul_right h4)

lemma commute_sum_list {R : Type*} [Semiring R] {z : R} (L : List R)
    (h : ∀ x ∈ L, Commute z x) : Commute z L.sum := by
  induction L with
  | nil => simp [Commute.zero_right]
  | cons a tl ih =>
    simp only [List.sum_cons]
    exact (h a (by simp)).add_right (ih fun x hx => h x (by simp [hx]))

/-- Any two bivariate polynomials in commuting generators `X, Y` commute. -/
theorem bivPoly_commute {R : Type*} [Semiring R] {X Y : R} (hXY : Commute X Y)
    (p q : List (ℕ × ℕ)) :
    evalBiv X Y p * evalBiv X Y q = evalBiv X Y q * evalBiv X Y p := by
  change Commute (evalBiv X Y p) (evalBiv X Y q)
  unfold evalBiv
  apply Commute.symm
  apply commute_sum_list
  intro x hx
  rcases List.mem_map.mp hx with ⟨ab, _, rfl⟩
  apply Commute.symm
  apply commute_sum_list
  intro y hy
  rcases List.mem_map.mp hy with ⟨cd, _, rfl⟩
  exact commute_monomial hXY ab.1 ab.2 cd.1 cd.2

/-! ### 2D Torus Cyclic Shift Matrices & IBM Gross Code / BB72 Instantiations -/

/-- Horizontal cyclic shift `X` on the 2D discrete torus `ZMod l × ZMod m`. -/
def torusShiftX (l m : ℕ) [NeZero l] [NeZero m] :
    Matrix (ZMod l × ZMod m) (ZMod l × ZMod m) (ZMod 2) :=
  Matrix.of fun p q => if p.1 + 1 = q.1 ∧ p.2 = q.2 then 1 else 0

/-- Vertical cyclic shift `Y` on the 2D discrete torus `ZMod l × ZMod m`. -/
def torusShiftY (l m : ℕ) [NeZero l] [NeZero m] :
    Matrix (ZMod l × ZMod m) (ZMod l × ZMod m) (ZMod 2) :=
  Matrix.of fun p q => if p.1 = q.1 ∧ p.2 + 1 = q.2 then 1 else 0

/-- The torus shift matrices `X` and `Y` commute for all `l, m ≥ 1`. -/
theorem torusShiftX_comm_Y (l m : ℕ) [NeZero l] [NeZero m] :
    Commute (torusShiftX l m) (torusShiftY l m) := by
  change torusShiftX l m * torusShiftY l m = torusShiftY l m * torusShiftX l m
  ext ⟨a, b⟩ ⟨c, d⟩
  simp only [Matrix.mul_apply, torusShiftX, torusShiftY, Matrix.of_apply,
    Fintype.sum_prod_type]
  have hL : (∑ x : ZMod l, ∑ y : ZMod m,
      (if a + 1 = x ∧ b = y then (1 : ZMod 2) else 0) *
      (if x = c ∧ y + 1 = d then (1 : ZMod 2) else 0)) =
      if a + 1 = c ∧ b + 1 = d then 1 else 0 := by
    rw [Finset.sum_eq_single (a + 1)]
    · rw [Finset.sum_eq_single b]
      · by_cases h : a + 1 = c ∧ b + 1 = d <;> simp [h]
      · intro y _ hy; simp [Ne.symm hy]
      · intro h; exact absurd (Finset.mem_univ b) h
    · intro x _ hx; simp [Ne.symm hx]
    · intro h; exact absurd (Finset.mem_univ (a + 1)) h
  have hR : (∑ x : ZMod l, ∑ y : ZMod m,
      (if a = x ∧ b + 1 = y then (1 : ZMod 2) else 0) *
      (if x + 1 = c ∧ y = d then (1 : ZMod 2) else 0)) =
      if a + 1 = c ∧ b + 1 = d then 1 else 0 := by
    rw [Finset.sum_eq_single a]
    · rw [Finset.sum_eq_single (b + 1)]
      · by_cases h : a + 1 = c ∧ b + 1 = d <;> simp [h]
      · intro y _ hy; simp [Ne.symm hy]
      · intro h; exact absurd (Finset.mem_univ (b + 1)) h
    · intro x _ hx; simp [Ne.symm hx]
    · intro h; exact absurd (Finset.mem_univ a) h
  rw [hL, hR]

/-- **Universal Bivariate-Bicycle qLDPC CSS Orthogonality Theorem:**
For any torus dimensions `l, m ≥ 1` and any bivariate polynomials `p, q`, the
resulting Bivariate-Bicycle code `A = p(X, Y)`, `B = q(X, Y)` satisfies
`H_X A B * (H_Z A B)ᵀ = 0` over `𝔽₂`. -/
theorem bivariate_bicycle_css_orthogonal (l m : ℕ) [NeZero l] [NeZero m]
    (p q : List (ℕ × ℕ)) :
    H_X (evalBiv (torusShiftX l m) (torusShiftY l m) p)
        (evalBiv (torusShiftX l m) (torusShiftY l m) q) *
    (H_Z (evalBiv (torusShiftX l m) (torusShiftY l m) p)
         (evalBiv (torusShiftX l m) (torusShiftY l m) q))ᵀ = 0 :=
  css_orthogonality_of_commute _ _ (bivPoly_commute (torusShiftX_comm_Y l m) p q)

/-- Standard Gross-family polynomial `A = x³ + y + y²`. -/
def grossPolyA : List (ℕ × ℕ) := [(3, 0), (0, 1), (0, 2)]

/-- Standard Gross-family polynomial `B = y³ + x + x²`. -/
def grossPolyB : List (ℕ × ℕ) := [(0, 3), (1, 0), (2, 0)]

/-- Certified CSS orthogonality for IBM's `[[144, 12, 12]]` Gross Code (`ZMod 12 × ZMod 6`). -/
theorem grossCode_144_12_12_css_orthogonal :
    H_X (evalBiv (torusShiftX 12 6) (torusShiftY 12 6) grossPolyA)
        (evalBiv (torusShiftX 12 6) (torusShiftY 12 6) grossPolyB) *
    (H_Z (evalBiv (torusShiftX 12 6) (torusShiftY 12 6) grossPolyA)
         (evalBiv (torusShiftX 12 6) (torusShiftY 12 6) grossPolyB))ᵀ = 0 :=
  bivariate_bicycle_css_orthogonal 12 6 grossPolyA grossPolyB

/-- Certified CSS orthogonality for Round 37's `[[72, 12, 6]]` BB qLDPC Code (`ZMod 6 × ZMod 6`). -/
theorem bb72_12_6_css_orthogonal :
    H_X (evalBiv (torusShiftX 6 6) (torusShiftY 6 6) grossPolyA)
        (evalBiv (torusShiftX 6 6) (torusShiftY 6 6) grossPolyB) *
    (H_Z (evalBiv (torusShiftX 6 6) (torusShiftY 6 6) grossPolyA)
         (evalBiv (torusShiftX 6 6) (torusShiftY 6 6) grossPolyB))ᵀ = 0 :=
  bivariate_bicycle_css_orthogonal 6 6 grossPolyA grossPolyB

end BerggrenZeta.CSSOrthogonalityQLDPC
