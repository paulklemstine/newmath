import Mathlib
import Prove2meBridge.FiniteAbelianPoleCancellation

/-!
# Round 45 Module #71: Exact `D = -84` (`Cl(-84) ≅ C₂ × C₂`) Genus Character Orthogonality

Bridges Paul Klemstine's read-only catalog module
`/home/raver1975/lean/Catalog/Algebra/ClassGroupResidueDialD84.lean` directly into
`Prove2meBridge/FiniteAbelianPoleCancellation.lean`.

Matches the exact `Bool × Bool` indexing of the four reduced primitive binary quadratic
forms of discriminant `D = -84`:
* `(false, false) ↔ f₁ = x² + 21 y²`
* `(true,  false) ↔ f₂ = 2 x² + 2 x y + 11 y²`
* `(false, true)  ↔ f₃ = 3 x² + 7 y²`
* `(true,  true)  ↔ f₄ = 5 x² + 4 x y + 5 y²`

Formally certifies (strictly separating the exact finite group-character algebra from
analytic asymptotics over `n ≤ X`):
1. Exact 4-character table `chiD84 : (Bool × Bool) → (Bool × Bool) → ℂ` on `C₂ × C₂`.
2. Exact row orthogonality (`∑ g, chiD84 c₁ g * chiD84 c₂ g = if c₁ = c₂ then 4 else 0`)
   and column orthogonality (`∑ c, chiD84 c g₁ * chiD84 c g₂ = if g₁ = g₂ then 4 else 0`).
3. Exact finite Fourier inversion on `C₂ × C₂`:
   `f g = (1 / 4) * ∑ c, chiD84 c g * (∑ h, chiD84 c h * f h)`.
4. Exact pole-residue cancellation for all three nontrivial genus characters
   `c ≠ (false, false)`: `∑ g, chiD84 c g * R = 0` for any common class-residue `R : ℂ`,
   plus exact Parseval identity `∑ c, (∑ g, chiD84 c g * f g)^2 = 4 * ∑ g, (f g)^2`.
-/

namespace ClassGroupD84Orthogonality

open Finset

/-- The four Klein-four classes of `Cl(-84) ≅ C₂ × C₂`, matching `ClassGroupResidueDialD84`. -/
abbrev Cl84 := Bool × Bool

/-- Exact character table of `Cl(-84) ≅ C₂ × C₂` over `ℂ`:
`chiD84 (a, b) (x, y) = (-1)^(a ∧ x) * (-1)^(b ∧ y)`. -/
def chiD84 (c g : Cl84) : ℂ :=
  (if c.1 && g.1 then (-1 : ℂ) else 1) * (if c.2 && g.2 then (-1 : ℂ) else 1)

/-- Each character takes values in `{+1, -1}` (`chiD84 c g ^ 2 = 1`). -/
theorem chiD84_sq (c g : Cl84) : chiD84 c g ^ 2 = 1 := by
  rcases c with ⟨_ | _, _ | _⟩ <;> rcases g with ⟨_ | _, _ | _⟩ <;>
    simp [chiD84]

/-- **Row Orthogonality of `Cl(-84) ≅ C₂ × C₂`:**
`∑ g : Cl84, chiD84 c₁ g * chiD84 c₂ g = if c₁ = c₂ then 4 else 0`. -/
theorem chiD84_row_orth (c₁ c₂ : Cl84) :
    (∑ g : Cl84, chiD84 c₁ g * chiD84 c₂ g) = if c₁ = c₂ then 4 else 0 := by
  rcases c₁ with ⟨_ | _, _ | _⟩ <;> rcases c₂ with ⟨_ | _, _ | _⟩ <;>
    simp [chiD84, Fintype.sum_prod_type] <;> norm_num

/-- **Column Orthogonality of `Cl(-84) ≅ C₂ × C₂`:**
`∑ c : Cl84, chiD84 c g₁ * chiD84 c g₂ = if g₁ = g₂ then 4 else 0`. -/
theorem chiD84_col_orth (g₁ g₂ : Cl84) :
    (∑ c : Cl84, chiD84 c g₁ * chiD84 c g₂) = if g₁ = g₂ then 4 else 0 := by
  rcases g₁ with ⟨_ | _, _ | _⟩ <;> rcases g₂ with ⟨_ | _, _ | _⟩ <;>
    simp [chiD84, Fintype.sum_prod_type] <;> norm_num

/-- **Nontrivial Genus Character Sum Vanishing:**
For every nontrivial genus character `c ≠ (false, false)`, `∑ g, chiD84 c g = 0`. -/
theorem chiD84_nontrivial_sum_zero {c : Cl84} (hc : c ≠ (false, false)) :
    (∑ g : Cl84, chiD84 c g) = 0 := by
  have h := chiD84_row_orth c (false, false)
  have htriv : ∀ g : Cl84, chiD84 (false, false) g = 1 := by
    intro g; rcases g with ⟨_ | _, _ | _⟩ <;> simp [chiD84]
  simp_rw [htriv, mul_one] at h
  simpa [hc] using h

/-- **Exact `D = -84` Genus Pole-Residue Cancellation:**
For any common residue `R : ℂ` shared by the four reduced forms `f₁, f₂, f₃, f₄`,
every nontrivial genus character `c ≠ (false, false)` cancels `R` identically to `0`,
while the trivial character concentrates the full `4 * R` pole residue. -/
theorem d84_genus_residue_cancellation (R : ℂ) :
    (∑ g : Cl84, chiD84 (false, false) g * R) = 4 * R ∧
    (∀ c : Cl84, c ≠ (false, false) → (∑ g : Cl84, chiD84 c g * R) = 0) := by
  constructor
  · rw [← Finset.sum_mul]
    have h4 : (∑ g : Cl84, chiD84 (false, false) g) = 4 := by
      simp [chiD84]
    rw [h4]
  · intro c hc
    rw [← Finset.sum_mul, chiD84_nontrivial_sum_zero hc, zero_mul]

/-- **Exact Finite Fourier Inversion on `Cl(-84) ≅ C₂ × C₂`:**
Every class function `f : Cl84 → ℂ` is reconstructed from its four genus-character sums. -/
theorem d84_fourier_inversion (f : Cl84 → ℂ) (g : Cl84) :
    (1 / 4 : ℂ) * ∑ c : Cl84, chiD84 c g * (∑ h : Cl84, chiD84 c h * f h) = f g := by
  have hsum : (∑ c : Cl84, chiD84 c g * (∑ h : Cl84, chiD84 c h * f h)) = 4 * f g := by
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    have hinner : ∀ h : Cl84,
        (∑ c : Cl84, chiD84 c g * (chiD84 c h * f h)) = (if g = h then 4 else 0) * f h := by
      intro h
      have hfac : (∑ c : Cl84, chiD84 c g * (chiD84 c h * f h)) =
          (∑ c : Cl84, chiD84 c g * chiD84 c h) * f h := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl (fun c _ => by ring)
      rw [hfac, chiD84_col_orth g h]
    simp_rw [hinner]
    simp
  rw [hsum]
  ring

/-- **Exact Parseval Identity on `Cl(-84) ≅ C₂ × C₂`.** -/
theorem d84_parseval (f : Cl84 → ℂ) :
    (∑ c : Cl84, (∑ g : Cl84, chiD84 c g * f g) ^ 2) = 4 * ∑ g : Cl84, (f g) ^ 2 := by
  simp_rw [sq, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  have hstep : ∀ g₁ : Cl84,
      (∑ c : Cl84, ∑ g₂ : Cl84, chiD84 c g₁ * f g₁ * (chiD84 c g₂ * f g₂)) =
      4 * (f g₁ * f g₁) := by
    intro g₁
    rw [Finset.sum_comm]
    have hinner : ∀ g₂ : Cl84,
        (∑ c : Cl84, chiD84 c g₁ * f g₁ * (chiD84 c g₂ * f g₂)) =
        (if g₁ = g₂ then 4 else 0) * (f g₁ * f g₂) := by
      intro g₂
      have hfac : (∑ c : Cl84, chiD84 c g₁ * f g₁ * (chiD84 c g₂ * f g₂)) =
          (∑ c : Cl84, chiD84 c g₁ * chiD84 c g₂) * (f g₁ * f g₂) := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl (fun c _ => by ring)
      rw [hfac, chiD84_col_orth g₁ g₂]
    simp_rw [hinner]
    simp
  simp_rw [hstep]

end ClassGroupD84Orthogonality
