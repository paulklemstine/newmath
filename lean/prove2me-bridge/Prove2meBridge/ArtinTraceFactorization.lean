import Mathlib
import Prove2meBridge.NonAbelianTraceCancellation

/-!
# Intermission Cross-Era Bridge 4: Regular-Representation Artin Trace Factorization

Building on `Prove2meBridge.NonAbelianTraceCancellation` and bridging to the
class-field / Artin-reciprocity structure in `lean/gln-artin/`, this module
formalizes the algebraic mechanism behind Dedekind-to-Artin `L`-function
factorization for finite Galois groups `G`:

```
χ_reg(g) = 1(g) + ∑_{ρ ≠ 1} (dim ρ) · tr(ρ(g))
```

When each group element `g ∈ G` carries a shared pole residue `R : ℂ` (as in
the Dedekind zeta function `ζ_K(s) = ∏_ρ L(s, ρ)^{dim ρ}`), summing the
regular-representation decomposition over `G` concentrates **100% of the pole
residue `|G| · R` onto the trivial representation `1`**, while every nontrivial
irreducible Artin component cancels identically to `0`:

* General theorem `artin_residue_concentration`: given any finite group `G` and
  a list of nontrivial character sums each vanishing (`∑_{g ∈ G} χ_i(g) = 0`),
  if `χ_reg(g) = 1 + ∑_i d_i χ_i(g)` pointwise, then
  `∑_{g ∈ G} χ_reg(g) * R = (Fintype.card G : ℂ) * R` and every nontrivial
  Artin term `d_i * (∑_{g ∈ G} χ_i(g) * R) = 0`.
* Concrete **non-abelian instantiation on `S₃`** (order `6`, irreps `1`, `sgn`,
  and `2`-dimensional standard rep `V₂`, `1² + 1² + 2² = 6`): proves pointwise
  character decomposition `1 + sgn + 2 · χ₂ = χ_reg`, individual Artin pole
  cancellation for `sgn` and `V₂`, and exact residue concentration `6 · R`.
* Concrete **non-abelian instantiation on `D₅`** (dihedral group of order `10`,
  Galois group of the Hilbert class field of `ℚ(√-47)`! Irreps `1`, `sgn`, and
  two `2`-dimensional irreps `V₁, V₂` with golden-ratio characters `φ-1, -φ`,
  `1² + 1² + 2² + 2² = 10`): proves pointwise character decomposition
  `1 + sgn + 2 · χ₁ + 2 · χ₂ = χ_reg`, individual Artin pole cancellation for
  all three nontrivial irreps, and exact residue concentration `10 · R`.

## Honest scope

Only the finite-group character algebra and residue-sum concentration are
formalized here. Analytic continuation of Artin `L`-functions and the Artin
reciprocity isomorphism are not re-proved in this module.
-/

namespace ArtinTraceFactorization

open scoped BigOperators

/-! ## General finite-group Artin residue-concentration theorem -/

/-- If a finite collection of nontrivial Artin characters `χ_i : G → ℂ` each
have zero sum over `G`, and `χ_reg(g) = 1 + ∑_i d_i * χ_i(g)` for all `g ∈ G`,
then:
1. Every nontrivial Artin component cancels a shared residue `R` identically;
2. The regular-representation residue sum equals `|G| · R` (100% concentrated
   on the trivial character `1`). -/
theorem artin_residue_concentration {G ι : Type*} [Fintype G] [Fintype ι]
    (χ_reg : G → ℂ) (d : ι → ℂ) (χ : ι → G → ℂ) (R : ℂ)
    (hdecomp : ∀ g : G, χ_reg g = 1 + ∑ i : ι, d i * χ i g)
    (horth : ∀ i : ι, (∑ g : G, χ i g) = 0) :
    (∀ i : ι, d i * (∑ g : G, χ i g * R) = 0) ∧
    (∑ g : G, χ_reg g * R) = (Fintype.card G : ℂ) * R := by
  have hcancel : ∀ i : ι, d i * (∑ g : G, χ i g * R) = 0 := by
    intro i
    rw [← Finset.sum_mul, horth i, zero_mul, mul_zero]
  refine ⟨hcancel, ?_⟩
  have hsum : (∑ g : G, χ_reg g * R) =
      (∑ _g : G, (1 : ℂ) * R) + ∑ i : ι, d i * (∑ g : G, χ i g * R) := by
    calc
      (∑ g : G, χ_reg g * R)
        = ∑ g : G, (1 + ∑ i : ι, d i * χ i g) * R := by
            apply Finset.sum_congr rfl
            intro g _
            rw [hdecomp g]
      _ = ∑ g : G, ((1 : ℂ) * R + ∑ i : ι, d i * (χ i g * R)) := by
            apply Finset.sum_congr rfl
            intro g _
            rw [add_mul, Finset.sum_mul]
            congr 1
            apply Finset.sum_congr rfl
            intro i _
            ring
      _ = (∑ _g : G, (1 : ℂ) * R) + ∑ g : G, ∑ i : ι, d i * (χ i g * R) := by
            rw [Finset.sum_add_distrib]
      _ = (∑ _g : G, (1 : ℂ) * R) + ∑ i : ι, ∑ g : G, d i * (χ i g * R) := by
            rw [Finset.sum_comm]
      _ = (∑ _g : G, (1 : ℂ) * R) + ∑ i : ι, d i * (∑ g : G, χ i g * R) := by
            congr 1
            apply Finset.sum_congr rfl
            intro i _
            rw [Finset.mul_sum]
  rw [hsum]
  have hzero : (∑ i : ι, d i * (∑ g : G, χ i g * R)) = 0 := by
    apply Finset.sum_eq_zero
    intro i _
    exact hcancel i
  rw [hzero, add_zero, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, one_mul]

/-! ## Concrete instantiation 1: `S₃` (order 6; irreps `1, sgn, V₂`) -/

/-- Elements of `S₃` indexed by `Fin 6`:
`0 = e`, `1 = (123)`, `2 = (132)`, `3 = (12)`, `4 = (13)`, `5 = (23)`. -/
def chiRegS3 : Fin 6 → ℂ := ![6, 0, 0, 0, 0, 0]
def chiSgnS3 : Fin 6 → ℂ := ![1, 1, 1, -1, -1, -1]
def chiStdS3 : Fin 6 → ℂ := ![2, -1, -1, 0, 0, 0]

def dimS3 : Fin 2 → ℂ := ![1, 2]
def nontrivialS3 : Fin 2 → Fin 6 → ℂ := ![chiSgnS3, chiStdS3]

theorem S3_degree_sum_sq : (1 : ℕ) ^ 2 + 1 ^ 2 + 2 ^ 2 = 6 := by decide

theorem S3_regular_character_decomp (g : Fin 6) :
    chiRegS3 g = 1 + ∑ i : Fin 2, dimS3 i * nontrivialS3 i g := by
  fin_cases g <;>
    simp [chiRegS3, dimS3, nontrivialS3, chiSgnS3, chiStdS3, Fin.sum_univ_two] <;>
    ring

theorem S3_nontrivial_orth (i : Fin 2) : (∑ g : Fin 6, nontrivialS3 i g) = 0 := by
  fin_cases i <;>
    simp [nontrivialS3, chiSgnS3, chiStdS3, Fin.sum_univ_six] <;>
    ring

/-- **Artin residue concentration for `S₃`:** both `sgn` and the 2D irreducible
Artin representation `V₂` cancel identically, while `χ_reg` concentrates `6 R`
onto the trivial representation. -/
theorem S3_artin_residue_concentration (R : ℂ) :
    (∀ i : Fin 2, dimS3 i * (∑ g : Fin 6, nontrivialS3 i g * R) = 0) ∧
    (∑ g : Fin 6, chiRegS3 g * R) = (6 : ℂ) * R := by
  have h := artin_residue_concentration chiRegS3 dimS3 nontrivialS3 R
    S3_regular_character_decomp S3_nontrivial_orth
  simpa using h

/-! ## Concrete instantiation 2: `D₅` (order 10, `Gal(H_{ℚ(√-47)} / ℚ)`) -/

/-- Golden ratio `φ = (1 + √5) / 2` in `ℂ`. -/
noncomputable def phiC : ℂ := ((1 + Real.sqrt 5) / 2 : ℝ)

lemma phiC_sq_eq : phiC ^ 2 = phiC + 1 := by
  unfold phiC
  have h5 : (Real.sqrt 5) ^ 2 = (5 : ℝ) := Real.sq_sqrt (by norm_num)
  have hR : (((1 + Real.sqrt 5) / 2 : ℝ) ^ 2) = ((1 + Real.sqrt 5) / 2 : ℝ) + 1 := by
    nlinarith [h5]
  exact_mod_cast hR

/-- Elements of `D₅` indexed by `Fin 10`:
`0 = e`, `1 = r`, `2 = r²`, `3 = r³`, `4 = r⁴`, `5..9 = reflections s r^k`.
The two 2D irreps have `χ₁(r) = χ₁(r⁴) = φ - 1 = 2 cos(2π/5)`,
`χ₁(r²) = χ₁(r³) = -φ = 2 cos(4π/5)`, and `χ₂` swaps `r ↔ r²`. -/
noncomputable def chiRegD5 : Fin 10 → ℂ := ![10, 0, 0, 0, 0, 0, 0, 0, 0, 0]
noncomputable def chiSgnD5 : Fin 10 → ℂ := ![1, 1, 1, 1, 1, -1, -1, -1, -1, -1]
noncomputable def chi2AD5 : Fin 10 → ℂ := ![2, phiC - 1, -phiC, -phiC, phiC - 1, 0, 0, 0, 0, 0]
noncomputable def chi2BD5 : Fin 10 → ℂ := ![2, -phiC, phiC - 1, phiC - 1, -phiC, 0, 0, 0, 0, 0]

noncomputable def dimD5 : Fin 3 → ℂ := ![1, 2, 2]
noncomputable def nontrivialD5 : Fin 3 → Fin 10 → ℂ := ![chiSgnD5, chi2AD5, chi2BD5]

theorem D5_degree_sum_sq : (1 : ℕ) ^ 2 + 1 ^ 2 + 2 ^ 2 + 2 ^ 2 = 10 := by decide

theorem D5_regular_character_decomp (g : Fin 10) :
    chiRegD5 g = 1 + ∑ i : Fin 3, dimD5 i * nontrivialD5 i g := by
  fin_cases g <;>
    simp [chiRegD5, dimD5, nontrivialD5, chiSgnD5, chi2AD5, chi2BD5, Fin.sum_univ_three] <;>
    ring

theorem D5_nontrivial_orth (i : Fin 3) : (∑ g : Fin 10, nontrivialD5 i g) = 0 := by
  fin_cases i <;>
    simp [nontrivialD5, chiSgnD5, chi2AD5, chi2BD5, Fin.sum_univ_succ] <;>
    ring

/-- **Artin residue concentration for `D₅` (`ℚ(√-47)` Hilbert class field):**
all three nontrivial irreps (`sgn`, `V₂A`, `V₂B`) cancel identically, while
`χ_reg` concentrates `10 R` onto the trivial representation. -/
theorem D5_artin_residue_concentration (R : ℂ) :
    (∀ i : Fin 3, dimD5 i * (∑ g : Fin 10, nontrivialD5 i g * R) = 0) ∧
    (∑ g : Fin 10, chiRegD5 g * R) = (10 : ℂ) * R := by
  have h := artin_residue_concentration chiRegD5 dimD5 nontrivialD5 R
    D5_regular_character_decomp D5_nontrivial_orth
  simpa using h

end ArtinTraceFactorization
