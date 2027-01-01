# Lean formalization: B₂ leading residue from `Algebra/WittenZetaLeadingResidue.lean`

**Date:** 2026-12-29 (subagent report).
**Workdir:** `/home/raver1975/newmath/lean/catalog-additions` (Lean v4.28.0; standalone copy,
`~/lean/Catalog` left untouched).
**New file:** `/home/raver1975/newmath/lean/catalog-additions/Algebra/WittenZetaB2Instance.lean` (164 lines, no `sorry`).

## 1. What the catalog file actually states

The catalog file is `Algebra/WittenZetaLeadingResidue.lean` (namespace `WittenZeta`).
It formalizes the algebraic/asymptotic core of Matuzas's universal formula, but **not** the
analytic theorem that a specific zeta function has that residue.

Exact definitions from the catalog:

```lean
structure RootInvariants where
  rank : ℕ
  rank_pos : 0 < rank
  coxeter : ℕ
  coxeter_gt_one : 1 < coxeter
  properDegrees : Fin (rank - 1) → ℕ
  properDegrees_pos : ∀ i, 0 < properDegrees i
  properDegrees_lt : ∀ i, properDegrees i < coxeter
  weylOrder : ℕ
  weylOrder_pos : 0 < weylOrder
  cartanDet : ℕ
  cartanDet_pos : 0 < cartanDet

noncomputable def RootInvariants.criticalExponent (D : RootInvariants) : ℝ :=
  2 / D.coxeter

noncomputable def RootInvariants.gammaQuotient (D : RootInvariants) : ℝ :=
  (∏ i, Real.Gamma (1 - (D.properDegrees i : ℝ) / D.coxeter)) /
    Real.Gamma (1 - 1 / (D.coxeter : ℝ)) ^ D.rank

noncomputable def RootInvariants.universalLeadingResidue (D : RootInvariants) : ℝ :=
  (2 * (2 * Real.pi) ^ ((D.rank : ℝ) / 2) * Real.sqrt D.cartanDet /
      ((D.coxeter : ℝ) * D.weylOrder)) * D.gammaQuotient

def HasLeadingResidueAt (f : ℝ → ℝ) (s₀ R : ℝ) : Prop :=
  Tendsto (fun s ↦ (s - s₀) * f s) (𝓝[>] s₀) (𝓝 R)
```

The docstring emphasizes: *"The top invariant degree is the Coxeter number, so
`properDegrees` records only the other `rank - 1` degrees."* Thus for `B₂` the degrees
are `2,4`, the top one is `h = 4`, and `properDegrees = [2]` (one entry, matching
`Fin (rank - 1) = Fin 1`).

Relevant transfer theorems (quoted signatures):

```lean
theorem hasLeadingResidueAt_rpow_mul {f : ℝ → ℝ} {s₀ R K : ℝ} (hK : 0 < K)
    (hf : HasLeadingResidueAt f s₀ R) :
    HasLeadingResidueAt (fun s ↦ K ^ s * f s) s₀ (K ^ s₀ * R)

theorem ordinary_residue_from_normalized {ξ ζ : ℝ → ℝ} {s₀ R K : ℝ} (hK : 0 < K)
    (hnorm : ∀ s, ζ s = K ^ s * ξ s) (hξ : HasLeadingResidueAt ξ s₀ R) :
    HasLeadingResidueAt ζ s₀ (K ^ s₀ * R)

noncomputable def RootInvariants.countingConstant (D : RootInvariants) (K : ℝ) : ℝ :=
  ((D.coxeter : ℝ) / 2) * (K ^ D.criticalExponent * D.universalLeadingResidue)
```

Convention warning: `HasLeadingResidueAt` is a one-sided **real** limit
(`s → s₀+`), not a complex meromorphic residue.

## 2. B₂ parameters used

`rank = 2`, `coxeter = 4`, `properDegrees = [2]`, `weylOrder = 8`, `cartanDet = 2`,
`criticalExponent = 2/4 = 1/2`. This matches round 9's
`r=2, h=4, |W|=8, det C=2, K_{B₂}=6`, and `A_all = ξ_{B₂}`.

From the definition:

```text
prefactor = 2 * (2π)^1 * √2 / (4*8) = π√2/8
gammaQuotient = Γ(1 - 2/4) / Γ(1 - 1/4)^2 = Γ(1/2)/Γ(3/4)^2 = √π/Γ(3/4)^2
universalLeadingResidue = π^(3/2) √2 / (8 Γ(3/4)^2)
```

Euler reflection `Γ(1/4)Γ(3/4) = π√2` converts this to
`Γ(1/4)^2 / (8√(2π))`, matching Matuzas Thm 2.1 and `Res_{1/2} A_all`.

## 3. New Lean file and main results

File: `Algebra/WittenZetaB2Instance.lean`. Key declarations:

```lean
namespace WittenZeta

noncomputable def b2 : RootInvariants where
  rank := 2
  rank_pos := by norm_num
  coxeter := 4
  coxeter_gt_one := by norm_num
  properDegrees := fun _ => 2
  properDegrees_pos := by intro i; norm_num
  properDegrees_lt := by intro i; norm_num
  weylOrder := 8
  weylOrder_pos := by norm_num
  cartanDet := 2
  cartanDet_pos := by norm_num

theorem b2_criticalExponent : b2.criticalExponent = (1 : ℝ) / 2

theorem b2_gammaQuotient :
    b2.gammaQuotient = Real.sqrt Real.pi / Real.Gamma (3 / 4 : ℝ) ^ 2

theorem b2_universalLeadingResidue_gamma34 :
    b2.universalLeadingResidue =
      Real.pi ^ (3 / 2 : ℝ) * Real.sqrt 2 / (8 * Real.Gamma (3 / 4 : ℝ) ^ 2)

theorem gamma_quarter_mul_gamma_three_quarters :
    Real.Gamma (1 / 4 : ℝ) * Real.Gamma (3 / 4 : ℝ) = Real.pi * Real.sqrt 2

theorem b2_universalLeadingResidue :
    b2.universalLeadingResidue =
      Real.Gamma (1 / 4 : ℝ) ^ 2 / (8 * Real.sqrt (2 * Real.pi))

theorem b2_residue_transfer_six (ξ ζ : ℝ → ℝ)
    (hnorm : ∀ s, ζ s = (6 : ℝ) ^ s * ξ s)
    (hξ : HasLeadingResidueAt ξ (1 / 2 : ℝ) b2.universalLeadingResidue) :
    HasLeadingResidueAt ζ (1 / 2 : ℝ)
      ((6 : ℝ) ^ (1 / 2 : ℝ) * b2.universalLeadingResidue)

theorem b2_so5LeadingResidue_value :
    (6 : ℝ) ^ (1 / 2 : ℝ) * b2.universalLeadingResidue =
      Real.sqrt 3 * Real.Gamma (1 / 4 : ℝ) ^ 2 / (8 * Real.sqrt Real.pi)

theorem b2_countingConstant_six :
    b2.countingConstant 6 =
      Real.sqrt 3 * Real.Gamma (1 / 4 : ℝ) ^ 2 / (4 * Real.sqrt Real.pi)

end WittenZeta
```

Honest scope note: `b2_universalLeadingResidue` proves the **algebraic specialization** of
the catalog's `universalLeadingResidue`. `b2_residue_transfer_six` is a **conditional**
transfer theorem: if one supplies the analytic hypothesis
`HasLeadingResidueAt ξ (1/2) b2.universalLeadingResidue`, then the `K=6` rescaling gives
the `ζ_{so(5)}` residue. The file does **not** prove that `A_all` (the area zeta) is
meromorphic or that it satisfies that analytic hypothesis; that is outside the catalog's
current content.

## 4. Build status, axioms, and verification

Command run:

```text
cd /home/raver1975/newmath/lean/catalog-additions && lake build Algebra.WittenZetaB2Instance
```

Result: **success**, no errors or warnings (after removing unused simp args):

```text
✔ [8027/8027] Built Algebra.WittenZetaB2Instance (4.9s)
Build completed successfully (8027 jobs).
```

`#print axioms` on the new declarations (run via `lake env lean` on a temporary file
importing `Algebra.WittenZetaB2Instance`) all report only standard axioms:

```text
'WittenZeta.b2_universalLeadingResidue_gamma34' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_universalLeadingResidue' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_gammaQuotient' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_criticalExponent' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_residue_transfer_six' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_so5LeadingResidue_value' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.b2_countingConstant_six' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorry`/`admit` in the new file.

## 5. What is not done / next steps

1. **Analytic realization of `A_all`:** the catalog has no definition of the multiple/
   Witten zeta series, its meromorphic continuation, or a proof that its residue equals
   `universalLeadingResidue`. Adding a series model and analytic continuation is a major
   separate task.
2. **Second pole `q₂ = 1/3`:** not formalized. The catalog has no `SecondPoleData`, no
   `Res_{1/3} A_all = ζ(1/3)(1+2^{-1/3})/3`, and no `Z_Δ` denominator
   `(1+2^{-2s})ζ(4s)` or primitive-area count.
3. **Mathematics at `s = 0`:** `ξ_{B₂}(0)=3/8` and derivative not formalized.
4. **Possible small next Lean lemma:** package the `b2` instance into a named corollary
   `b2_leading_residue_Aall` spelling out `Res_{1/2} A_all`, and add a numerical/rational
   sanity lemma if a finite-series definition of `A_all` is introduced.
