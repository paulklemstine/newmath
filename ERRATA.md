# Errata and superseding notes

This file records known corrections that override earlier drafts in this repository.

## 1. PGL/root-system height zeta (Rounds 22–23)

- `paper/pgl-height-zeta-rational-scale.md` and `round23/pgl-final.md` contain **transposed
  non-simply-laced root-system formulas** for `C2,ω1`, `B2,ω2`, `B3,ω3`, `C3,ω1`,
  `G2,ω1`, `G2,ω2` and corresponding wrong `σ`, pole, residue, tail, and non-cancellation
  tables. Round-22/23 also had a normalization factor `(q-1)` error and a factor
  `α=q^{σ/D}` error in the cusp-tail liminf/limsup.
- The authoritative corrections and verified formulas are in
  **`round23/audit-roadmap.md`** and `experiments/output_round23_audit.txt`.
  `A_{d-1}`, `A3,ω2`, `D4`, and the coincidental `C2,ω2/B2,ω1` formulas survive; the
  abstract face-sum framework and rank-2 Catalog bridge in Lean remain useful.
- **Lean warning:** `lean/rational-scale/RationalScale/RootSystemHeightZeta.lean`
  formalizes the pre-audit explicit tables for `C2/G2/B2/B3/C3`; its `C2/G2/B2/B3/C3`
  named closed forms should not be cited as the true root-system formulas until corrected.
  The abstract face-sum definitions and rank-2 `CatalogHeightZeta` identity are unaffected.
- Vertical-pole primitive residue divisor is `ζ(d s_{k,m})` (not `ζ(d²k)` for `m≠0`);
  see `round22/pgl-numeric.md` and `round23/audit-roadmap.md`.

## 2. Submitted Berggren–Riemann paper (`round24/paper-submitted.tex`)

- Not correct as written; pervasive `s` vs `s/2` scaling error. True identities and a
  corrected LaTeX skeleton are in `round24/paper-audit.md` and
  `round24/paper-corrected.tex`; see `round24/SUMMARY.md`.
- The square-root-height tree zeta has poles at `s=ρ` (subject to simple zeros and
  non-cancellation), not an isolation of `ζ(s)`. The original detector `S(t;X)` is invalid;
  a corrected primitive-tree detector works (see `round24/spectral-detector-test.md`).

## 3. Earlier local corrections

- Round-18 mean-square `T^{3/2} log^4 T` → Round-19 `T^{165/119+ε}` → Round-23
  `T^{4/3+ε}` (unconditional; see `round23/odt-clt.md`).
- Round-19 D=6/D=8 MZV relation ranks corrected in `round19/multiple-6.md`; weight-16
  selected rows rank 6/relation dim 9, and new relation formulas `5D-6`, etc.
- Round-16 explicit zero-sum omission of triangular `Z_Δ(0)=-3/8` corrected in
  `round18/explicit-zero-sum.md`; full residue bookkeeping in `round19/zero-sum-2.md`.
- Round-21 vertical residue divisor correction in `round22/pgl-numeric.md`.
- Round-22 odd/even relation setup etc. in `round17/multiple-4.md`/`round18/multiple-5.md`.

## 4. Revised synthesis paper and Round-25 corrections

- `round25/revised-paper.tex` core norm-indexed identities are correct; remaining errors
  corrected in `paper/pythagorean-trees-rational-scaling-audited.tex` and
  `round25/revised-audit.md`:
  Corollary 3.2 missing `ζ(2s)`; spectral zero-resonance argument conceptually wrong
  (zeros are zeros, not poles); area is parity-filtered B2/C2 Witten quotient, not su(3);
  `h(-D)`-forest claim false (correct `G[2]` character formula; D=5 has one connected
  solution graph, class-labelled difference isolates a genus Hecke L-function);
  quadruple θ3^3 is pure Eisenstein (no Shimura cusp/BSD link); A/C pure branches parabolic
  but `<A,C>=Γ_θ` has full-circle limit set; Berggren transfer operator yields no new
  Maass eigenvalues.
- Lean: `BoundaryCorrection.lean` and `PerronKernel.lean` added under
  `~/newmath/lean/berggren-zeta/`; analytic Perron/residue/zero part still unformalized.
  `mzv/ShuffleTwoTwo.lean` and copied `BerggrenPellComplete.lean` use `native_decide`;
  `RootSystemHeightZeta.lean` still contains pre-audit non-simply-laced formulas.

## 5. Latest (Rounds 25–26) synthesis paper and blueprint

- `round26/latest-paper.tex` still contains old errors corrected in
  `paper/pythagorean-trees-rational-scaling-audited-v25.tex` and `paper/round26-addendum.md`:
  Corollary 3.2 missing `ζ(2s)`; spectral zero-resonance argument wrong for full/scaled
  lattice; area not su(3); `D=5` not two forests and class-labelled diff not entire;
  `δ_AC≈0.703` false (exact high-precision `0.8289509287±2e-9`); Shimura/Waldspurger/BSD
  claims for unweighted quadruples false; harmonic `k=4` gives weight 11/2 cusp `12 f_{11/2}`.
- New true results: `D=-23,h=3` exact class-character identity
  `Z_Q1-½(Z_Q2+Z_Q3)=2L(s,η(τ)η(23τ))` (primitive version `/ζ(2s)`), verified to n=1e5;
  Leech primitive difference `Q(s)=-720 L(Δ,s)/ζ(2s)`; Lean `ParabolicSubmonoid.lean`
  proving convergence of `{A,C}*` height zeta at s=49/50 (summable), no sorry.
- Lean scope: `BoundaryCorrection.lean` coefficient-level only; `PerronKernel.lean`
  algebraic bound only; `RootSystemHeightZeta.lean` non-simply-laced errata remain;
  `TwinForestD5.lean` only finite-group Fourier/local identity, not analytic two-forest.

## 6. Round-26 paper / Round-27 plan corrections

- `round27/latest-paper.tex` and `round27/plan.md` contain errors corrected in
  `paper/pythagorean-trees-rational-scaling-audited-v26.tex`, `round27/latest-audit-plan.md`,
  and `paper/round27-addendum.md`: D=23 "forest" wording/raw peak claim; harmonic lower
  weights/BSD link; δ_AC 0.703 vs exact `0.8289509287±2e-9`; BGS misapplication;
  0.68<δ<0.72 bracket false; Tunnell vs quadruple-shell mismatch (counterexamples);
  Maass r2/group/length formula corrections; E8 octonion wording; TwinForestD5 Lean scope.
- True new results: explicit 8D W(E8)-harmonic `P8` with `θ_{E8,P8}=34560 Δ` (exact n≤60);
  D=47 cos-weighted L1,L2 match `47.1.b.a`; D=31 matches `31.1.b.a`; Tunnell verified to
  n≤2000 while quadruple-shell BSD claim falsified; Lean `CubicForestD23.lean`; parabolic
  summability improved to 19/20.
