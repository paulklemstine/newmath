# Lean formalization: G₂ leading residue from `Algebra/WittenZetaLeadingResidue.lean`

**Date:** 2026-12-30 (subagent report).
**Workdir:** `/home/raver1975/newmath/lean/catalog-additions` (Lean v4.28.0; standalone copy
of the new Catalog-style files, linked against Mathlib only; `~/lean/Catalog` is left untouched).
**New file:** `/home/raver1975/newmath/lean/catalog-additions/Algebra/WittenZetaG2Instance.lean` (197 lines, no `sorry`).

## 1. G₂ invariants and the exact catalog formula

The catalog structure `WittenZeta.RootInvariants` has fields
`rank, coxeter, properDegrees : Fin (rank - 1) → ℕ, weylOrder, cartanDet`
(with positivity/range proofs).  For `G₂` we instantiate:

```text
rank = 2
coxeter = 6
properDegrees = [2]          -- degrees 2,6; top degree h = 6 is implicit
weylOrder = 12
cartanDet = 1                -- det [[2,-1],[-3,2]] = 4 - 3 = 1
criticalExponent = 2/6 = 1/3
```

The catalog definition gives

```text
universalLeadingResidue
  = (2 (2π)^(r/2) √detC / (h |W|)) * ∏ Γ(1 - d_i/h) / Γ(1 - 1/h)^r
  = (2 (2π) * 1 / (6 * 12)) * Γ(2/3) / Γ(5/6)^2
  = (π / 18) * Γ(2/3) / Γ(5/6)^2.
```

Using Euler reflection `Γ(1/3) Γ(2/3) = 2π/√3` and Legendre duplication
`Γ(1/3) Γ(5/6) = 2^(1/3) √π Γ(2/3)`, this equals the Au/Matuzas value

```text
Γ(1/3)^3 / (2^(8/3) * 3^(3/2) * π) = Res_{s=1/3} ξ_{G₂}(s).
```

So the catalog signature **does** fit G₂ directly; no variant structure is needed.
(Convention: `HasLeadingResidueAt` is the one-sided real limit `s → s₀+`.)

## 2. New Lean file and declarations

`Algebra/WittenZetaG2Instance.lean` mirrors `WittenZetaB2Instance.lean` and defines:

```lean
noncomputable def g2 : RootInvariants where
  rank := 2
  coxeter := 6
  properDegrees := fun _ => 2
  weylOrder := 12
  cartanDet := 1
  -- positivity/range proofs by norm_num

@[simp] theorem g2_rank : g2.rank = 2
@[simp] theorem g2_coxeter : g2.coxeter = 6
@[simp] theorem g2_weylOrder : g2.weylOrder = 12
@[simp] theorem g2_cartanDet : g2.cartanDet = 1
@[simp] theorem g2_properDegrees (i : Fin (g2.rank - 1)) : g2.properDegrees i = 2

theorem g2_criticalExponent : g2.criticalExponent = (1 : ℝ) / 3

theorem g2_gammaQuotient :
    g2.gammaQuotient =
      Real.Gamma (2 / 3 : ℝ) / Real.Gamma (5 / 6 : ℝ) ^ 2

theorem g2_universalLeadingResidue_gamma :
    g2.universalLeadingResidue =
      (Real.pi / 18) * Real.Gamma (2 / 3 : ℝ) / Real.Gamma (5 / 6 : ℝ) ^ 2

theorem gamma_third_mul_gamma_two_thirds :
    Real.Gamma (1 / 3 : ℝ) * Real.Gamma (2 / 3 : ℝ)
      = 2 * Real.pi / Real.sqrt 3

theorem gamma_third_mul_gamma_five_sixths :
    Real.Gamma (1 / 3 : ℝ) * Real.Gamma (5 / 6 : ℝ)
      = (2 : ℝ) ^ (1 / 3 : ℝ) * Real.sqrt Real.pi * Real.Gamma (2 / 3 : ℝ)

theorem g2_universalLeadingResidue :
    g2.universalLeadingResidue =
      Real.Gamma (1 / 3 : ℝ) ^ 3 /
        ((2 : ℝ) ^ (8 / 3 : ℝ) * (3 : ℝ) ^ (3 / 2 : ℝ) * Real.pi)

theorem g2_residue_transfer_120 (ξ ζ : ℝ → ℝ)
    (hnorm : ∀ s, ζ s = (120 : ℝ) ^ s * ξ s)
    (hξ : HasLeadingResidueAt ξ (1 / 3 : ℝ) g2.universalLeadingResidue) :
    HasLeadingResidueAt ζ (1 / 3 : ℝ)
      ((120 : ℝ) ^ (1 / 3 : ℝ) * g2.universalLeadingResidue)

theorem g2_countingConstant_120 :
    g2.countingConstant 120 =
      (120 : ℝ) ^ (1 / 3 : ℝ) * Real.Gamma (1 / 3 : ℝ) ^ 3 /
        ((2 : ℝ) ^ (8 / 3 : ℝ) * Real.sqrt 3 * Real.pi)
```

The gamma identities are proved from Mathlib's `Real.Gamma_mul_Gamma_one_sub`
(reflection) and `Real.Gamma_mul_Gamma_add_half` (Legendre duplication), then
combined by real-power/field algebra.  The transfer theorem is the `K = 120`
instance of `WittenZeta.ordinary_residue_from_normalized`, using
`ζ_{G₂}(s) = 120^s ξ_{G₂}(s)`.  The `countingConstant` value is the catalog's
`(h/2) · K^(1/3) · universalLeadingResidue` (with `h/2 = 3`, simplified by
`3/3^(3/2) = 1/√3`).

## 3. Build status and axioms

Command run:

```text
cd /home/raver1975/newmath/lean/catalog-additions && lake build Algebra.WittenZetaG2Instance
```

Result: **success**, no errors or warnings:

```text
✔ [8027/8027] Built Algebra.WittenZetaG2Instance (4.9s)
Build completed successfully (8027 jobs).
```

`#print axioms` on the new declarations (temporary file importing
`Algebra.WittenZetaG2Instance`) reports only standard axioms:

```text
'WittenZeta.g2' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_criticalExponent' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_gammaQuotient' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_universalLeadingResidue_gamma' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.gamma_third_mul_gamma_two_thirds' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.gamma_third_mul_gamma_five_sixths' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_universalLeadingResidue' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_residue_transfer_120' depends on axioms: [propext, Classical.choice, Quot.sound]
'WittenZeta.g2_countingConstant_120' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorry`/`admit` in the file.

## 4. Honest limitations

1. **Algebraic specialization only.** The file proves the catalog's
   `universalLeadingResidue` evaluates to the stated gamma closed forms.  It does
   **not** formalize the Witten zeta series, its meromorphic continuation, or the
   analytic theorem `HasLeadingResidueAt A_{G₂} (1/3) g2.universalLeadingResidue`.
   The `K = 120` transfer is conditional on that hypothesis.
2. **S_R counting constant not added.** Round 11's seed-count coefficient
   `c = 3 Res_{1/3} S_R = 27 r_{1/3}/(2π²)` additionally requires the identity
   `S_R(s) = ξ_{G₂}(s)/[(1+3^{-3s}) ζ(6s)]` and `ζ(2) = π²/6`; the Lean file only
   records the catalog's `g2.countingConstant 120` for `ζ_{G₂}`.  The `1/5` pole
   data and Perron asymptotic remain analytic/unformalized.
3. **Existing files untouched.** `~/lean/Catalog` was not modified; the new module and
   unchanged copies of `WittenZetaB2Instance.lean`, `WittenZetaLeadingResidue.lean`,
   and the other B₂-spine dependencies live together under
   `~/newmath/lean/catalog-additions/`, where the build succeeds.
