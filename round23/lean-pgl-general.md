# Round 23 — Lean formalization of general root-system face sums and explicit B₂/C₂/A₃/D₄/G₂ height zetas

**Date:** 2026-12-31. **Scope:** all new/modified files are under `~/newmath`; `~/lean` (including read-only Catalog and Mathlib) was not modified. Extended standalone project `~/newmath/lean/rational-scale/` (Lean `v4.28.0`, cached Mathlib at `~/lean/Catalog/.lake/packages/mathlib`).

## 0. Summary

Added two self-contained modules:

* `RationalScale/RootSystemHeightZeta.lean` (809 lines): finite root-datum face-sum model `RootDatumData`/`faceZeta`, explicit face-sum equivalences for `A₃(ω₂)`, `B₂(ω₁,ω₂)` (dual to `C₂`), `C₂(ω₁,ω₂)`, `G₂(ω₁,ω₂)`, explicit closed forms plus real pole-set and numerator-positivity classifications for those types and `D₄(ω₁)`, the two-pole partial fraction for `C₂,ω₂`, and the complex vertical-pole lattice algebra giving the correct primitive-quotient residue denominator distinction.
* `RationalScale/CatalogHeightZeta.lean` (219 lines): definitions copied verbatim (with attribution) from read-only Catalog `Algebra/PGLQuotient/{VertexModel,HeightZetaRankTwo}.lean`, and an exact rank-two theorem `heightZeta q 2 s = pglF 2 q (q^(s/2))`.

No `sorry`, `admit`, or `native_decide` occurs in either new module. Both modules are wired into `RationalScale.lean`; `scripts/check_axioms.lean` and `README.md` were updated.

## 1. Build and axiom status

```
cd ~/newmath/lean/rational-scale
lake build
```
exited 0:
```
✔ [8043/8044] Built RationalScale (3.4s)
Build completed successfully (8044 jobs).
```

```
lake env lean scripts/check_axioms.lean
```
exited 0. All 26 new theorem declarations depend on exactly `[propext, Classical.choice, Quot.sound]`; no nonstandard axioms. The full script prints 192 theorem entries, all standard.

## 2. Abstract face model and explicit equivalences (Target 2)

`RootDatumData K` has fields `r : ℕ` (rank), `N` (number of positive roots), `H : Fin r → ℕ` (`H i = ⟨2ρ, ϖ_i^∨⟩`), `p : Fin r → ℕ` (`p i = D⟨ω, ϖ_i^∨⟩`), `Nsub : Finset (Fin r) → ℕ`, and `L : Finset (Fin r) → K` (Levi order at `q`). Definitions:
`faceRatio R q w i = w^(p i) / q^(H i)`, `faceTerm R q w I = q^(Nsub I)/L I * ∏_{i∉I} faceRatio/(1-faceRatio)`, and `faceZeta R q w = (q^N)⁻¹ * ∑_I faceTerm R q w I` (the finite rational face sum `∑_I q^{-N+N_I}/|L_I(F_q)| ∏_{i∉I} (w^{p_i}q^{-H_i})/(1-...)`).

`rankTwoData` packages arbitrary rank-two tables; `faceZeta_rankTwo` proves the explicit four-face expansion over any field. Explicit instances:
* `c2DataW1`, `c2DataW2`: `H=(3,4)`, `p=(2,1)/(1,1)`, `N=4`; Levi orders `(q-1)^2`, `q(q-1)^2(q+1)`, `q^4(q-1)^2(q+1)^2(q^2+1)`.
* `b2DataW1`, `b2DataW2`: `H=(4,3)`, same `Nsub/L`; dual swap.
* `g2DataW1`, `g2DataW2`: `N=6`, `H=(6,10)`, `p=(2,1)/(3,2)`, Levi orders `(q-1)^2`, `q(q-1)^2(q+1)`, `q^6(q-1)^2(q+1)^2(q^4+q^2+1)`.
* `a3Nsub`, `a3L`, `a3W2Data`: `r=3`, `N=6`, `H=(3,4,3)`, `p=(1,2,1)`, all eight parabolic subsets.

Proved equivalences over any field under explicit nonvanishing assumptions: `faceZeta_c2W1`, `faceZeta_c2W2`, `faceZeta_g2W1`, `faceZeta_g2W2`, `faceZeta_a3W2`, `faceZeta_b2W1`, `faceZeta_b2W2`.

**Scope:** this is the finite rational face-sum theorem at the level of parabolic subsets and explicit Levi orders. The full analytic `tsum` over dominant coweights, the Lang mass formula and convergence abscissa are not formalized; the equivalence to rational functions is completely algebraic.

## 3. Explicit rational forms, poles and partial fractions (Target 1)

Closed forms over any field `K`: `c2W1F`, `c2W2F`, `g2W1F`, `g2W2F`, `a3W2F`, `d4W1F`. `d4W1Den_eq_quartic` proves `(q²-q+1)(q²+q+1)=q⁴+q²+1`. The `D₄,ω₁` form is
`(q³+w)(w+1)(w²+(q⁵+2q⁴+2q³+2q²+2q+1)w+q⁵) / ((q-1)^4(q+1)^4(q²+1)^2(q³-w)(q⁵-w)(q⁶-w)^2(q²-q+1)(q²+q+1))`.

**Pole classifications over `ℝ`, `q>1`** (exact iff statements):
* `c2W1Den_eq_zero_iff_real`: `w²=q³ ∨ w=q⁴`.
* `c2W2Den_eq_zero_iff_real`: `w=q³ ∨ w=q⁴`.
* `g2W1Den_eq_zero_iff_real`: `w=q³ ∨ w=-q³ ∨ w=q¹⁰`.
* `g2W2Den_eq_zero_iff_real`: `w=q² ∨ w=q⁵ ∨ w=-q⁵` (using `q⁴+q²w+w²>0`).
* `a3W2Den_eq_zero_iff_real`: `w=q² ∨ w=q³` (double pole at `q³`).
* `d4W1Den_eq_zero_iff_real`: `w=q³ ∨ w=q⁵ ∨ w=q⁶` (double pole at `q⁶`).

**Numerator positivity on `q>1, w>0`**: `c2W1Num_pos`, `c2W2Num_pos`, `g2W1Num_pos`, `g2W2Num_pos`, `a3W2Num_pos`, `d4W1Num_pos`. Hence no numerator cancellation at positive real poles.

**Partial fraction:** `c2W2B`, `c2W2C3`, `c2W2C4`, `c2W2_partial_fraction`:
`c2W2F q w = 1/c2W2B q + c2W2C3 q/(q³-w) + c2W2C4 q/(q⁴-w)`
on the pole complement, with explicit residue coefficients.

**Gap:** the closed `D₄,ω₁` formula, quartic denominator identity, pole law and numerator positivity are formalized, but `faceZeta d4Data = d4W1F` is not (16-face expansion omitted). No other explicit-type face equivalence is omitted.

## 4. Primitive-quotient residue denominator (Target 3)

Define `pglPoleS q d k m = dk + 2π i m d/log q : ℂ`. Proved:
* `pglPoleS_exp_eq`: for `q>1, d>0`, `exp(s_{k,m} log q / d) = q^k`; all lattice points map to the same rational pole `w=q^k`.
* `pglPoleS_d_mul`: `d s_{k,m} = d²k + 2π i m d² / log q`.
* `pglPoleS_d_mul_eq_d2k_iff`: `d s_{k,m} = d²k ↔ m = 0`.

Thus for `Z_d^{prim}=Z_d/ζ(ds)`, the residue at `s_{k,m}` divides by `ζ(d s_{k,m})`; at `m=0` this is `ζ(d²k)` (`d²k≥4>1`), while for `m≠0` it is `ζ(d²k + 2π i m d²/log q)`, not `ζ(d²k)`. The analytic Riemann zeta function, values/nonvanishing, derivatives and residues are not formalized; the finite algebraic distinction is exact.

## 5. Catalog `heightZeta` connection (Target 4)

`CatalogHeightZeta.lean` copies (without modifying `~/lean`) Catalog definitions `Vertex`, `gapAt`, `lam`, `endDim`, `blockRank`, `autOrder`, `vertexWeight`, `heightExp`, `height`, `heightZeta` in namespace `RationalScale.CatalogPGL`, with provenance documented. Proved: `autOrder_rank_two`, `vertexWeight_rank_two`, `height_pow_rank_two`, `summable_rankTwoTerm`, and

```
CatalogPGL.heightZeta_rank_two_eq_pglF :
  ∀ {q : ℝ} (hq : 1 < q) {s : ℝ} (hs : s < 2),
    CatalogPGL.heightZeta q 2 s = pglF 2 q (q ^ (s / 2))
```

So the definition-level Catalog `heightZeta` matches our rational-scale function at rank 2. The arbitrary-rank Catalog row-peeling theorem is not copied; that remains a documented gap.

## 6. Limitations

1. **Full analytic face theorem:** `tsum` over dominant coweights, mass formula `1/|Aut(E_λ)| = q^{-N-B+N_I}/|L_I(F_q)|`, convergence abscissa and Lang/building derivation are not formalized; Lean proves the finite face sum and explicit identities.
2. **`D₄` face-sum equality** omitted as noted above.
3. **Analytic `ζ`/primitive quotient:** no Riemann zeta function, zeros, `ζ'`, analytic continuation, residues in `s`, or non-cancellation at actual zeros are formalized; `pglPoleS_*` is the exact algebraic lattice distinction.
4. **General Catalog model:** only the rank-two exact connection `CatalogPGL.heightZeta_rank_two_eq_pglF` is proved; arbitrary `d` and `twZMass_succ` general-rational identification remain open.
5. **Other explicit types:** `B₃(ω₃)`, `C₃(ω₁)` formulas from the paper are not formalized in Lean this round; Lean covers `B₂,C₂,A₃,D₄,G₂`.

## 7. Reproducibility

```
cd ~/newmath/lean/rational-scale
lake build
lake env lean scripts/check_axioms.lean
```

All files are under `~/newmath`; no file under `~/lean` was created, modified or deleted. New files: `lean/rational-scale/RationalScale/RootSystemHeightZeta.lean`, `lean/rational-scale/RationalScale/CatalogHeightZeta.lean`, and this report. Modified: `RationalScale.lean`, `scripts/check_axioms.lean`, `README.md` in the same project.
