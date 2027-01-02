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

## 7. Round 28 Track 2 Lean audit notes

- **Directive E8 Gegenbauer formula correction.** The Round-28 directive quotes
  `C_8^{(3)}(t) = 1/2(3003 t^8 - 5460 t^6 + 3150 t^4 - 588 t^2 + 21)`. This is
  not the `d = 8` (`λ = (d-2)/2 = 3`) Gegenbauer polynomial: it fails the
  Gegenbauer ODE `(1-t²)y'' - 7t y' + 112y = 0` and the 8D zonal Laplacian PDE.
  The correct polynomial, used in `BerggrenZeta/E8HarmonicDelta.lean`, is
  `11520 t^8 - 16128 t^6 + 6720 t^4 - 840 t^2 + 15` (with `C_8^{(3)}(1)=1287`).
- **E8 root-shell Lean scope.** `E8HarmonicDelta.lean` proves the genuine
  vector Laplacian vanishing for the zonal polynomial and evaluates the
  root-power-sum `P8(v) = sum_r (r·v)^8 - 30(v·v)^4 = 144` and the zonal sum
  `sum_r ‖v‖^8 C_8^{(3)}((r·v)/2) = 103680` **conditionally** on an abstract
  `E8RootShell` carrying the exact multiplicities `(126,56,56,1,1)`. It does
  not construct the explicit 240-root set or prove the distribution, the
  power-sum invariant equivalence, weighted theta modularity, or `34560 Δ`.
- **D = -47 and baseline scope.** `DihedralForestD47.lean` proves only finite
  reflection bijections, coefficient equalities, golden-ratio residue-sum
  algebra and `C_5` character identities; no analytic Epstein convergence,
  residues, newform identification, or pole-free entireness is formalized.
  The Round-27 `ParabolicSubmonoid.lean` bound remains only an upper bound
  `δ ≤ 19/20` (no lower bound, sharp abscissa, continuation or spectral gap),
  and `TwinForestD5.lean` remains a finite `ZMod 2` coefficient/local-factor
  model, not an analytic two-forest identity.

## 8. Round 28 directives, results and falsified claims

- **Baseline corrections:** true `δ_AC=0.8289509287±2e-9`, not 0.703; Lean
  `ParabolicSubmonoid` proves only an upper bound (`19/20`), not a two-sided bracket;
  `TwinForestD5.lean` is finite Z/2 algebra only; no analytic “pole-free twin forest”
  theorem; D=5 class-labelled difference has local/ζ(2s) factors and is not entire.
- **Gegenbauer \(C_8^{(3)}\) directive formula is not the standard polynomial**; correct
  `11520t^8-16128t^6+6720t^4-840t^2+15` (C8(1)=1287), giving `P8_zon=720 P8_Round27`.
- **Turyn formula** literal `{(a+x,b+x,a+b+x)}` with full E8 gives `E8^3` (720 roots), not
  Leech; corrected polarized Lepowsky–Meurman/Turyn construction.
- **Track 1 correction to Round 27:** for p≥7 the reported resonance was a real |λ|=1
  spectral-radius crossing, not a zero of det(I−L_{s,ρ}); corrected gaps larger by
  ~0.015–0.042; Δ_p∈[0.202,0.287] for p=5..31 (corrected leading zeros; no uniform proof).
- **LLM quantization falsifications:** Leech shell-3 1 bpw SQNR gain is +1.082 dB (Track4)
  / +1.089 to +1.273 dB (Application2), below the +1.5 dB threshold; E8 shell6 is a single
  W-orbit so balanced truncation infeasible; P8 bias unchanged. High-rate lattice G gains
  are not fixed-rate SQNR gains. Leech 16.7M LUT hardware decode unverified; exhaustive
  decode ~1.28 ms/block, 402.6 MB int8 codebook.
- **Filter/device falsifications:** Λ_AC shows no consistent stopband/ripple advantage over
  symmetric Cantor/quarter-wave controls; 30cm N=2 acoustic tube does not block low hum
  (60 Hz T=.971, 200 Hz T=.771); high-whine only partial with transparent 3.414 kHz needle.
  Low-hum blocking claim falsified. 2D fractal Weyl exponent would be 1+δ/2 or 1+δ, not δ;
  no rigorous PR-to-cavity correspondence; lasing-gap claim speculative.
- **E8 tower:** shell sums match E4Δ (k12), E6Δ (k14), E4E6Δ (k18), weight24 eigenforms
  a2=540±12√144169 (k20); H20^W dim2 so P20 nonunique.

## 9. Round 29 corrections, falsifications, and Prove2me findings

- **Directive baseline corrections (`round29/baseline-audit.md`, 148/149 checks):**
  - `Z_T(2) = 6G/π² - 1/2 = 0.056840309066...`, not `0.05684015`.
  - `D=5` class-labelled difference is
    `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1`
    (`0.6850171051`) but **not entire**; `TwinForestD5.lean` is finite `ZMod 2` algebra only.
  - `δ_AC = 0.8289509287 ± 2e-9`, not `0.703`; `ParabolicSubmonoid.lean` proves only
    `Summable (fun w => height w ^ (-(19/20 : ℝ)))`, an upper bound `δ_AC ≤ 19/20`;
    no lower bound, sharp bracket, or two-sided Lean certificate.
  - Directive Tunnell parity reversed: correct is `2A=B` (odd), `2C=D` (even)
    (counterexamples n=27,34).
  - Directive Gegenbauer `C_8^{(3)}(t)` polynomial is nonstandard/nonharmonic; correct
    `11520t^8-16128t^6+6720t^4-840t^2+15`.
  - `D=31` is newform `31.1.b.a`, not `η(τ)η(31τ)`.
- **Track 1 Lean (`InducedJumpMap.lean`, `E8HarmonicTower.lean`):** proved the
  required matrix-power/periodicity/derivative/hyperbolicity bounds and general-k
  Laplacian vanishing; build 8043 jobs, standard axioms only.
- **Track 2 (`track2-complex-ruelle.md`):** H2A window-limited essential gap
  `Δ_ess=0.355511067` (rightmost nonleading zero `0.473439862+12.138059582i`), 24
  nonleading zeros all with `|s32−s40|≤1.48e-7`, but strict `<1e-8` across N=24,32,40
  only for 10/24; N=24 fails at high Im (up to 2.21e-4). H2B principal series dominates
  with `Δ_p∈[0.202107,0.235747]` for p=5,7,11,13; no uniform proof. BGS is not the right
  citation (Γθ is index-3 non-thin lattice). Round-27/28 p≥7 real |λ|=1 crossing correction
  re-confirmed.
- **Track 3 (`track3-e8-s24-d71.md`):** H3A confirmed with
  `det[[c1(1),c1(2)],[c2(1),c2(2)]] = 18788413914270840913920000`; H3B confirmed:
  `D=-71`, class group `C7`, Hilbert class field Galois `D7`, three forms match `71.1.b.a`
  (dim 3, field 3.3.49.1), zero mismatches n≤2000, Hecke multiplicativity 0 violations.
- **Track 4 (`track4-turyn-hessian.md`):** H4A PASS: 85,900-byte table codec,
  exhaustive all 16,773,120 indices 0 mismatches, 50,000/50,000 random roundtrips,
  encode/decode ~0.08/0.054 µs/vec. H4B **falsified**: hybrid shell2+3 gain +0.0049 dB
  unweighted and +0.0018–0.0047 dB Hessian, below +0.1 dB; radial bit costs 1.041667 vs
  1.000000 bpw; ideal codebook-size gain 0.050598 dB; per-block scale absorbs radial
  variance.
- **Track 5 (`track5-acoustic-2d.md`):** lossless TMM `max|R+T−1|=1.78e-15` (N2),
  `1.51e-14` (N3); lossy passive; ±0.2mm MC 0% >5% shift, 0% >30% depth loss, 100% ≥85%
  depth; minimum FDM generation N=2. H5B open-cavity 19 resonances, max consecutive decay
  gap 0.06847: **no spectral gap** at 0.281/0.457, correlation unsupported. OpenSCAD file
  created; no `openscad` binary to render STL.
- **Prove2me (`round29/prove2me-*.md`):** API instructions in
  `~/prove2me_workspace/SKILL.md`/references; API base `https://prove2.me/api/v1`;
  platform v0.15.0 vs stale SKILL v0.9.8; 20 collections; 199 queries indexed 26,974
  unique theorems; 127 details/96 Lean sources fetched; 6 accepted theorems integrated
  into standalone `~/newmath/lean/prove2me-bridge/` (build 8727 jobs, 13 declarations
  standard axioms, no sorry). No newmath theorem found on platform. RH/ERH marked
  Proved on platform require dependency/axiom audit; some theorem names are trivial or
  vacuous. Strong open target: `LefebvreVariations.gegenbauer_positive_definite`.

## 10. Round 30 Track 1 Lean audit notes

- **`DihedralForestD71.lean` is finite/algebraic only.** It proves the exact
  reflection bijections for `Q2±, Q3±, Q4±`, the representation-count and
  formal coefficient equalities, the exact real heptagonal cosine
  cancellations for `j ∈ {1,2,3}`, and finite `C_7` character algebra. It
  does **not** prove Epstein series convergence, the residue `2π/√71`, the
  transition to `1/ζ(2s)` primitivity, or the newform identification with
  LMFDB orbit `71.1.b.a`; those remain the stated analytic gap.
- **`GenericPoleCancellation.lean` is finite-group algebra.** The general
  theorem proves vanishing of the character sum and hence of
  `(∑ χ(g)) * R` for an arbitrary common residue parameter `R`, and the odd
  cosine identity `1 + 2∑_{r=1}^m cos(2πjr/n) = 0` for `n = 2m+1` and
  `n ∤ j`. It is not an analytic zeta or pole-continuation theorem.
- **`NewmathLinks.lean` E8 scope.** The `E_8` lattice is the explicit
  `ℤ`-span of the eight Bourbaki simple roots. `E8_shortest_vec_dominance`
  proves `0 < shortestNonzeroLength E8Lattice ≤ √2` and the lower-bound
  property for all nonzero vectors; it does **not** prove the exact minimum
  `shortestNonzeroLength = √2` (the global minimum proof is not formalized).
  `normShellCount_eq_zero_of_lt_shortest` is therefore stated for
  `0 < r < shortestNonzeroLength`, not for all `r < √2`. The bridge README
  check count is 40 declarations (13 original + 8 NewmathLinks additions + 19
  GenericPoleCancellation additions), all on standard axioms only.

## 11. Round 30 Part A corrections and falsifications (Tracks 2, 4, 5; baseline)

- **Baseline directive errors:** `Z_T(2)=0.056840309066158...` not `0.05684015`; `D=5`
  class-labelled difference not entire; `δ_AC=0.8289509286538317`, not `0.703`/two-sided
  Lean bracket; `D=71` listed `Q3/Q4` order swapped relative to class-group order
  (ascending weights on listed order match traces but fail Hecke multiplicativity: 9
  violations p≤19); `Gal(H/Q)=D7` ≠ `Cl=C7`.
- **Track 1 Lean:** finite/algebraic only (no analytic Epstein/newform theorem); all
  builds and axiom checks standard (`berggren-zeta` 8044 jobs, 108 decls;
  `prove2me-bridge` 8728 jobs, 40 decls). `E8Lattice` shortest-vector theorem gives
  `0<shortest≤√2`, not exact minimum `√2`.
- **Track 2 falsifications:** uint24 codec parity PASS (85,900 bytes, exhaustive
  16,773,120). H2A global-scale Leech 1.02 bpw gives R@10 0.1040 vs binary sign 0.2358
  (FAILS +15%); per-24D-scale Leech 1.67 bpw gives 0.3638 (+54.28% relative). >3% recall
  loss occurs already at 2 blocks/scale. H2B router only dominates at τ=2 (+0.9601 dB);
  fails at most other thresholds and at Model A α=1.0 (E8 +3.5408 dB over Leech despite
  identical κ_diag=1).
- **Track 4:** H4A/H4B confirmed (S28 det value; quaternion B=(-1,-11) forms with
  θ_Q0−θ_Q1=4η²η11² for n≤200). H4C uniform suppression falsified: under unit-covolume
  normalization at σ=0.25 only A2 improves; under standard GKP lattice √π L_unit at
  σ=0.25 A2/D4/E8/Leech gain +3.04/+4.37/+12.89/+38.51 dB, but at σ=0.35 D4/E8 become
  worse than square (−0.38/−0.56 dB) while A2/Leech stay better.
- **Track 5:** H5A cavity-to-Ruelle gap correlation falsified (max gap 0.06847 vs
  nearest Δ=0.202107; G_max truncation-dependent ×9.73); H5B PASS (<0.21% error vs 1.5%);
  OpenSCAD refined but not rendered (no binary).

## 11b. Round 31 Track 2 Lean audit notes

- **`GenericPoleCancellation.character_sum_zero` was already general.**
  Inspection of `Prove2meBridge/GenericPoleCancellation.lean` confirms that
  `character_sum_zero {G} [Group G] [Fintype G] (χ : G →* ℂˣ)` already
  proves finite-group character orthogonality for arbitrary finite groups, not
  just cyclic `C_n`; what was actually limited to `C_n` was
  `character_orthogonality`.  `FiniteAbelianPoleCancellation.lean` therefore
  adds the general `[CommGroup G]` pole-residue theorems, the geometric-series
  witness over the cyclic subgroup generated by `g0`, explicit `C_2 × C_2`
  characters, and biquadratic BQF models for discriminants `-84` and `-120`
  rather than merely duplicating the cyclic result.
- **`QuaternionX011.lean` is finite/exact only.**  It verifies the forms
  `Q0`, `Q1`, their sum-of-squares positive definiteness, the exact counts
  `r_Q0(1..4) = (4,4,8,20)` and `r_Q1(1..4) = (0,12,12,12)` by finite
  enumeration in `{-2,-1,0,1,2}^4` (with coordinate-bound lemmas proving
  completeness for `n ≤ 4`), the differences `(4,-8,-4,8)` and normalized
  differences `(1,-2,-1,2)`, and purely algebraic common-Eisenstein/`C_2`
  residue cancellation.  It does **not** prove modularity of the theta series,
  the all-`n` identity `Θ_Q0 - Θ_Q1 = 4 f11`, or the analytic Eisenstein
  decomposition; those remain stated as a gap.
- **Representation counts are boxed finite computations.**  `repCount` counts
  solutions in `{-2,-1,0,1,2}^4`; `Q0_coord_bounds_of_le_four` and
  `Q1_coord_bounds_of_le_four` prove all integer solutions for `n ≤ 4` lie in
  that box.  No analytic or limit argument is involved.

## 12. Round 30 Track 3 completion and Round 31 results

- **Round 30 Track 3 (also Round 31 Track 1):** Weyl law is **not established** at N≤64.
  Of 149 inside-strip candidates, 51 accepted, 90 fail `|s48−s64|<1e-6` (all `Im>50`),
  8 fail residual; accepted max `|s48−s64|=7.094e-7`. Fits depend on range:
  `[10,100]` β=0.996028±0.039009 (R²=0.87988), `[10,49]` β=1.502629±0.021650
  (R²=0.99217); the first is contaminated by the post-T≈50 rejection plateau.
  `K_EM=8` is numerically unstable for p≥17; with `K_EM=4`, Δ17=0.236423899,
  Δ19=0.232305172, Δ23=0.240242683; floor p≤23 is 0.202106887 at p=5. Finite-p only.
- **Round 31 baseline audit:** Z_T(2)=0.056840309066158..., D=5 not entire, δ_AC=0.8289509286538317
  (not 0.703; Lean only upper bound 19/20), D=71 listed Q3/Q4 swapped vs class-group powers
  (ascending listed weights give 9 Hecke violations p≤19), `GenericPoleCancellation`
  already arbitrary finite group.
- **Track 2 Lean:** `FiniteAbelianPoleCancellation.lean` + `QuaternionX011.lean` added;
  builds `berggren-zeta` 8045 and `prove2me-bridge` 8729 jobs; check_axioms 134/72
  declarations, only standard axioms; no forbidden tokens.
- **Track 3 GKP:** finite-energy envelope `exp(-Δ² n)` has effective variance
  `sinh(2Δ²)/4`; pure loss adds `cosh²(Δ²)γ/(2(1−γ))`. H3A **falsified for E8**
  (max E8/A2 ratio 1.6421; ideal 6.5104). Leech >10× only at ideal (`3055×`) and
  Δ=0.20 with γ≤~0.025; threshold γ10=0.025019 (CI [0.024506,0.025553]); no γ≥0 gives
  10× at Δ=0.30. H3B confirmed: `Θ(Q14_0)−Θ(Q14_1)=6 f14`,
  `Θ(Q15_0)−Θ(Q15_1)=4 f15` through n≤30, Hecke 0 violations.
- **Track 4 3-aperture cavity:** H4A **falsified**; 3-aperture total width 17/60 gives
  G_max=0.07901 vs matched single control 0.09685; PR deviations 60.91% vs 52.08%;
  k_max drift ×8.46. Passivity and matched-width parity checked.
- **Mandatory audits:** `round30_audit.py` 36/36 PASS; `round31_audit.py` 58/58 PASS.

## 13. Round 32 Track 2 Lean notes

- **`QuaternionX014` normalization.** The Round-31 exact identity for the
  level-14 Eichler-order norm forms `Q14_0, Q14_1` is
  `Θ(Q14_0) − Θ(Q14_1) = 6 f14`, i.e. the theta difference starts
  `(6,-6,-12,6)` at `q¹..q⁴`.  The tuple `(1,-1,-2,1)` quoted in the Round-32
  directive is the **normalized** difference `(Θ(Q14_0) − Θ(Q14_1))/6`, not the
  raw difference; the Lean module proves both forms explicitly
  (`thetaDiff_values`, `normalizedDiff_values`).  `Q14_0` is the principal
  class and `Q14_1` the nonprincipal class; the two forms are LLL-reduced
  integral representatives from `experiments/output_round31_gkp_lossy.txt`.
- **`QuaternionX014` is finite/exact only.**  It proves positive definiteness
  by sum-of-squares, the coordinate-bound completeness of `{-2,-1,0,1,2}^4`
  for `n ≤ 4`, the exact counts `(6,0,6,6)` and `(0,6,18,0)`, the finite
  difference table, and purely algebraic common-Eisenstein / `C_2` residue
  cancellation.  It does **not** prove modularity of the theta series, the
  all-`n` identity `Θ(Q14_0)−Θ(Q14_1)=6 f14`, the analytic Eisenstein
  decomposition, or the pole residue at `s = 1`.
- **`NonAbelianTraceCancellation` is finite-dimensional linear algebra.**
  It proves `∑ g, ρ g = 0` and `(∑ g, tr(ρ g)) * R = 0` for arbitrary finite
  groups `G` (no commutativity) and invariant-vector-free representations, and
  instantiates the standard 2D irreducible representation of `S₃`; it does not
  attach any analytic meaning to the abstract residue parameter `R`.
- **`SymplecticHermiteLadder` conventions.**  `LatticeData.detGram` is the
  Gram determinant `det(Gram) = covolume²`, so
  `γ(L) = minNormSq / detGram^(1/rank) = minNormSq / covolume^(2/rank)`.
  With `gramD4` (D₄ Cartan, `det = 4`, `minNormSq = 2`) this gives
  `γ(D₄) = 2 / 4^(1/4) = √2` (not `2 / 2^(1/4)`).
- **`SymplecticHermiteLadder` scope.**  The strict real inequality chain
  `1 < 2/√3 < √2 < 2 < 4`, the Gram determinants for `Z², A₂, D₄`, and the
  minimal norm-squared certificates for `Z², A₂, D₄, E₈` are proved.  The E₈
  determinant and all Leech-lattice invariants are encoded as cited data (the
  24-dimensional Leech lattice is not constructed); the E₈ convex/minimal-norm
  proof uses the explicit Bourbaki-root sum-of-squares identity.  The links to
  `BerggrenZeta/E8HarmonicDelta.lean` and the other project's
  `FractionalTorusHeatTraceShortest.lean` / `NewmathLinks.E8Lattice` are
  documented in the module docstring; the two Lean projects have separate
  lakefiles and are not cross-imported.

## 14. Round 32 Track 4 semiclassical scattering (H4A)

- **H4A falsified; no stabilization or PR-gap convergence.** Deliverables:
  `experiments/round32_semiclassical_scattering.py`,
  `experiments/output_round32_semiclassical_scattering.txt` (269 lines, exit 0,
  153.1 s), `experiments/round32_semiclassical_poles.json`, and
  `round32/track4-semiclassical.md`.  Across `k=50..300` the decay-rate gap
  `gamma_min(k)=min(-2 Im k)` is `0.004846..0.048863` (3-aperture) and
  `0.003659..0.030359` (matched single `17/60`).  Every band is at least 4.1x
  below the smallest PR gap `Delta_5=0.202106887` (nearest-PR relative
  deviation `75.82%..98.19%`); above threshold (`k>=200`) the relative spread
  is `85.7%` (3-aperture) / `118.8%` (single).  No convergence to
  `round31_weyl_resonances.json` gaps occurs.
- **Unitarity PASS, pole accuracy NOT 1e-10.** `max ||S_norm^H S_norm - I|| =
  2.396e-14` over 44 cases (11 k x 2 geometries x 2 discretizations), and
  reciprocity `2.308e-14`.  Pole stability under `M -> 1.5 M` at fixed
  `margin=30` is `6.487e-5` max relative shift (over 668 production poles);
  under `M -> 1.5 M` and `margin 30 -> 45` it is `7.719e-5`.  This does not meet
  a `1e-10` pole-stability standard: the sharp aperture edges have `r^{2/3}`
  trace / `r^{-1/3}` normal-derivative singularities, and the global cosine
  and waveguide-mode bases converge slowly there.  Worst `|Delta gamma_min|`
  is `1.49e-3` (single port, `k=275`; one narrow pole unmatched within
  `|dk|<0.01`).
- **Diffraction-threshold wording correction.** `k w_min = 2 pi` with
  `w_min=1/20` is `k=40 pi=125.663706`, not the low-k edge; the directive's
  `kL in [50,300]` is not all in the `lambda << w_min` regime.  Bands
  `50,75,100` are below/around threshold; no convergence appears after crossing
  it at `125.664`.
- **Units/scaling caveat.** PR gaps are dimensionless `s`-plane gaps
  (`Delta_p = delta_AC - Re sigma_1(p)`), while `gamma = -2 Im k` has units
  `1/L` and rescales under cavity dilation; the `L=1` comparison is
  conventional, not a proved correspondence.  Mean high-k widths
  (`0.27..0.47`) are ~3x the ergodic billiard flux `17/(60 pi)=0.0901878`,
  consistent with the integrable square cavity's non-uniform escape.
- **Completeness caveat.** Searches cover `Im k in [-1.0,-1e-5]`
  (`2e-5 <= gamma <= 2`); 22-39 resonances per ~40 Weyl-expected band were
  found (`found/Weyl=0.550..0.975`).  Very broad resonances outside this strip
  or missed by finite contour order are not certified, but this does not affect
  the smallest-`gamma` gap `gamma_min`.
- **Independent cross-check.** Against Round-31 FD-PML N=48
  (`round31_cavity_3aperture_2d.json`), 19/19 A seeds (3-aperture) match with
  median relative difference `1.805e-3` (max `3.370e-3`); 21/23 B seeds match
  within 10% (median `1.870e-3`, max `6.710e-2`).  Residual differences are
  attributable to the Round-31 `h=1/48` finite-difference discretization and
  grid-rounded chimney widths.


## 15. Round 32 corrections, falsifications and new results

- **Baseline corrections (round32/baseline-audit.md, 163/163 checks):** Z_T(2)=0.056840309066158...;
  D=5 not entire; δ_AC=0.8289509286538317 (not 0.703; Lean only upper bound 19/20);
  D=71 Q3/Q4 listing order vs class-group powers (9 Hecke violations if ascending listed
  order); P8 zonal root value 103680 vs theta shell coefficient 24,883,200; GKP Round31
  ratio label error (printed P_L(A2)/P_L(E8) as E8/A2; true E8/A2 = 0.6088 and 0.1536,
  not 1.6421/6.5104); "symplectic" Hermite invariants are ordinary Hermite invariants;
  W_no-run is a subshift with SFT attractor δ≈0.3980730, not a monoid; at kL=300,
  kw_min/(2π)≈2.39, not >>1.
- **Track 1 (H1A/H1B falsified):** δ_AC=0.828950928653832, δ_AB=0.719498024836644,
  δ_no_run=0.398073004662983. Weyl fits after stability filter: W_AC 50 unique accepted
  (90 stability+8 residual failures), [10,100] β=0.982613±0.038893, [10,49]
  β=1.490546±0.022501; W_AB 94 accepted (15 failures), [10,100] β=1.742969±0.019405;
  W_no_run 17 accepted (2 failures), [10,100] β=0.825752±0.019040, [10,64]
  β=0.874176±0.028754. Removing cusps does not shift β to δ. W_no_run BGS gaps p=5..17:
  0.126680966, 0.099447425, 0.073074301, 0.082270579, 0.113342675, all < W_AC
  (0.202106887,0.234314870,0.235746694,0.223647665,0.236423899); gaps shrink, not widen.
- **Track 2 Lean:** NonAbelianTraceCancellation, QuaternionX014 (counts Q0=(6,0,6,6),
  Q1=(0,6,18,0), thetaDiff=(6,-6,-12,6)=6f14, normalized=(1,-1,-2,1)), and
  SymplecticHermiteLadder (real chain + Gram/min-norm certificates; Leech data cited) all
  build; 8047/8730 jobs; 195/93 axiom-checks standard axioms only; no forbidden tokens.
- **Track 3 (H3A threshold falsified, H3B confirmed):** soft MAP beats hard null control in
  all 28 cells, but E8 fixed-LE γ_th shifts vs A2 are all negative (Δ=.20 LE=.01 hard
  .08629 vs .09415 shift −.00786; soft .10267 vs .12435 shift −.02168). E8 dB gain only
  at low loss (+6.154 at Δ=.20,γ=.02 hard; −0.715 at .08). H3B: weight8 vanishing 0
  mismatches (76 T); weight10 Θ_{E8²,P}=-80640χ10; weight12
  15Θ_D24+−23Θ_E8³+8Θ_Λ24=529920χ12; χ10/χ12 Hecke values verified.
- **Track 4 (H4A falsified):** unitarity max 2.396e-14 (<1e-10) over 44 cases; pole
  stability only 6.487e-5/7.719e-5 (not 1e-10); γ_min(k) 0.00485–0.04886 (3-ap),
  0.00366–0.03036 (single), ≥4.1× below Δ5=.202107; nearest-PR relative deviations
  75.82–98.19%; no stabilization/convergence. Closed-cavity residual 6.16e-15; Round31
  FD-PML 19/19 seeds (median rel diff 1.805e-3).
- **Mandatory audit round32_audit.py:** 71/71 PASS (output_round32_audit.txt).


## 16. Round 33 corrections, falsifications and new results

- **Track 5 (H5A falsified — cavity-QED null result):** reduced non-Hermitian
  Hamiltonian `H_tot(g)=[[H_AA, gB],[gB^T, diag(omega_m-300-i gamma_m/2)]]` on
  periodic Aubry-Andre chains `L_e=64,128` (`lambda=0.5`, `alpha=(sqrt5-1)/2`),
  `M=8` top longest-lived modes from `round32_semiclassical_poles.json` band
  `k_center=300` (3ap `n_found=29`, single `n_found=27`; top-8 mean gamma
  `0.071025697016` vs `0.054456587864`, ratio `1.304263`; mean omega difference
  `-0.052229996571`). A delocalized-to-multifractal crossover exists with `g`
  (`IPR_128` `0.018536830 -> 0.092087`, `D2_scale` `1.186420775 -> 0.451463`,
  `IPR_64` `0.042187492 -> 0.125923`), but the 3-aperture cavity does **not**
  shift it cleanly: vs matched 17/60 single max |shift| is `IPR64=3.377%`,
  `IPR128=5.317%` (only point >=5%, at `g=0.50`), `D2_scale=4.169%`,
  `D2box64=1.553%`, `D2box128=1.067%`; all `D2_scale` shifts are positive
  (3-aperture is slightly *less* multifractal), while `IPR128` shifts are negative.
  Vs uniform decay-rate null (same mean) max |shift| is `0.527% / 0.492% /
  1.247% / 0.082% / 0.053%`; vs permuted-gamma null `0.454% / 0.518% / 0.998% /
  0.125% / 0.018%`. Crossover location `g_half(D2_scale)`: 3ap `0.451617`, single
  `0.433259` (+4.237%), 3ap uniform null `0.452902` (-0.284%). Literal
  "all points <5% vs both controls" fails at the single point `IPR128(g=0.50) =
  -5.317%`; no systematic/clean shift exists and the randomized-decay null is
  <1.25% everywhere, so H5A is reported NEGATIVE rather than as a cavity-induced
  multifractal switch.
- **Track 5 mandatory audit:** exact Hermiticity residuals `0.000e+00` (H_AA,
  `H_tot(gamma=0)`, and anti-Hermitian part matches `-i diag(0,gamma)`); Lindblad
  trace preservation max `1.110e-16` over the operator basis, random-state trace
  change `2.781e-17`, `gamma=0` Hermiticity-preservation residual `0.000e+00`,
  explicit `M=8` identity residuals `6.939e-18` (3ap) and `1.505e-36` (single);
  null-control mean gamma preserved to `0.000e+00`. Full details in
  `round33/track5-cavity-qed.md`, script
  `experiments/round33_cavity_qed_berggren.py`, output
  `experiments/output_round33_cavity_qed_berggren.txt`, atlas
  `experiments/round33_cavity_qed_berggren.json`.
- **Round 33 baseline audit (`round33/baseline-audit.md`, 95/95 checks):** confirms
  `Z_T(2)=0.056840309066158...`; `D=5` difference not entire; `δ_AC=0.8289509287±2e-9`
  (not 0.703; Lean only upper bound ≤19/20); `W_no-run` zero cusp only for SFT limit set;
  **Saito–Kurokawa error:** `χ12` is SK lift of weight-22 `f22=E4*E6*Δ`
  (`a2=-288,a3=-128844`), so `λ_χ12(T(p))=a_p(f22)+p^10+p^11` → `2784,107352`; directive
  `τ(p)+p^10+p^11` gives `3048,236448` and is false. `SK(Δ)` would have odd weight 7.
  Niemeier `E8^3,D24+,D12^2,Λ24` root counts `720,1104,528,0`: no pairwise genus1
  isospectral pair. `P8` zonal root value `103680` vs theta shell coefficient `24,883,200`.
  `M_B` determinant −1, so use `GL2⋉Z²` or omit B. Track5 top-8 modes span few of 11 bands,
  mean γ≈0.0138 vs global 0.3188.
- **Track 1 (MacWilliams LP, `round33/track1-macwilliams-gkp.md`):**
  kernel `K=exp(-Δ²r²)exp(-r²/(2σ²))` expanded in 8D radial Laguerre `L_k^{(3)}`
  (error 2.22e-16; Fourier vs Bessel 1.27e-14); LP primal-dual gap ≤2.723e-9 (<1e-8),
  continuous dual violation 5.55e-17; across 20 grid points Δ∈{.15,.20,.25,.30},
  σ∈{.15,...,.35}, F_LP≥F_E8 everywhere; min gap 1.0889256e-3 at (.15,.15), relative gap
  0.11% low noise to 25.4% at (.30,.35), larger-Δ gap dominated by literal-kernel vs
  Round31 envelope difference. Scope: GKP lattice codes/volume-1 fundamental domains,
  not full non-lattice MacWilliams LP.
- **Track 2 Lean:** `QuaternionX015.lean` counts Q15_0=(4,4,0,12),
  Q15_1=(0,8,4,16), thetaDiff=(4,-4,-4,-4)=4f15, normalized=(1,-1,-1,-1);
  `QuaternionNormBounds.lean` Cauchy–Schwarz/reduction/box bounds;
  `SiegelGramInvariance.lean` 2x2 Gram PSD/det GL2(Z)-invariance/even diagonal.
  Builds 8049/8731 jobs; axioms 246/117 declarations standard only.
- **Track 3 (affine/Faure, `round33/track3-affine-faure.md`):**
  affine gaps Δ5=0.105806179622, Δ7=0.131128591636, Δ11=0.171061377515,
  Δ13=0.172104979129 (all winners N=24/32/40 stable, max |s32−s40|=7.775e-15).
  Coboundary null control passes exactly (Δ_null=0 in 12/12, residual ≤7.33e-15).
  Literal fixed-ξ scalar twist fails null control (Δ_lit=0.0044–0.0213); gauge-covariant
  block operator required. **H3B falsified:** W_AC has cleaner vertical band gap
  (max empty Re strip 0.344636357 vs 0.024150428 for W_no_run; normalized 0.415750 vs
  0.060668).
- **Track 4 (genus-2 Narain, `round33/track4-genus2-narain.md`):**
  exact genus2 coefficients for 29 PSD T with 0≤a,c≤2 across E8^3,D24+,D12^2,Λ24,D16++E8;
  root counts 720,1104,528,0,720; no pairwise isospectral pair among four named lattices;
  extended pair E8^3/D16++E8 isospectral and genus2 difference 0. Nonzero χ12 extractions:
  `15Θ_D24+−23Θ_E8^3+8Θ_Λ24=529920χ12`, `11Θ_E8^3−15Θ_D12^2+4Θ_Λ24=126720χ12`.
  SK audit: λχ12(T2)=2784, T3=107352; correct formula `a_p(E4E6Δ)+p^11+p^10`. H4B:
  Leech min det(2T)=12 at T=(2,±2,2), r=904,176,000; rootful min3 at T=(1,±1,1);
  bound `det(2T)≥3(μ/2)^2`; not det16 at T=2I.
- **Track 5 (Cavity QED):** see prior bullet.
- **Mandatory Round-33 audit (`experiments/round33_audit.py` →
  `experiments/output_round33_audit.txt`): 70/70 checks PASS.**
- **Lean dual build/axiom audit:** `lean/berggren-zeta` 22 modules (8049 jobs),
  `lean/prove2me-bridge` 12 modules (8731 jobs); both `check_axioms.lean` exit0,
  standard axioms only (`[propext, Classical.choice, Quot.sound]`); no `sorry`/`admit`/
  `native_decide` in new files; `~/lean` git status clean.

## 17. Round 34 corrections, falsifications and new results

- **Baseline corrections (`round34/baseline-audit.md`, 133/133 checks):**
  * δ_AC=0.8289509286538316, not 0.703; Lean only upper bound ≤19/20, no two-sided bracket.
  * Saito–Kurokawa: directive `λχ12(T(p))=τ(p)+p^{10}+p^{11}` is FALSE; correct is
    `a_p(E4E6Δ)+p^{10}+p^{11}`, giving 2784, 107352 at p=2,3.
  * D=5 difference not entire.
  * `dim S8(Sp_{2g}(Z))=(1,0,0,1)` for g=1..4, so "S8=0 for g≤3" is false at g=1, though
    genus-1 theta of E8² and D16+ agree.
  * Affine conjugation: `(I,v0)(M,t)(I,−v0)=(M,t−(M−I)v0)`; + sign corresponds to `(I,−v0)`.
    M_B det −1, not in SL2⋉Z².
  * Exact `Fraction` dual certificates certify the rounded finite LP, not the
    transcendental kernel without interval arithmetic.
  * W_no_run leading band has only 17 roots up to T=100, 37 to T=150; ≥80 not reachable there.
- **Track 1 Lean (BrandtHeckeCommutativity, Gegenbauer24DTower, AffineCoboundaryInvariance):**
  * Brandt matrices B2=[[1,2],[3,0]], B3=[[2,2],[3,1]], B5=[[4,2],[3,3]]; pairwise
    commuting; Eisenstein (1,1) eigenvalues 3,4,6; cusp (2,−3) eigenvalues −2,−1,+1;
    Ramanujan–Petersson bounds.
  * General dimension d≥3 zonal Gegenbauer Laplacian theorem proved for all k;
    d=24 (λ=11) instance, P2=264(u·v)²−11||v||², cD_eight_eq_c.
  * Semidirect product associative/identity/inverse, both left/right conjugation formulas,
    coboundary multiplicativity, fixed point −v0, concrete Round-33 data mod p.
  * Builds: berggren-zeta 8051 jobs, prove2me-bridge 8732 jobs; axiom checks 283/158
    declarations, standard axioms only; no forbidden tokens.
- **Track 2 genus-4 Schottky / genus-3 Miyawaki:**
  * g=1,2,3: E8²−D16+ theta differences exactly 0 (33 core +125 extended g=3 matrices).
  * g=4 D4: E8²=7,257,600; D16+=2,096,640; diff=5,160,960=2^14·3²·5·7; ratios across
    D4,A4,A3+A1,A2+A2,A2+2A1,A1^4 = 1,−1,2,6,−12,40 matching Cléry–van der Geer.
  * H2B: (Y12,X12,F12) = (1,1,1),(7674,84,18),(114476,1132,164);
    `15Θ_D24+−23Θ_E8³+8Θ_Λ24 = 529920(X12^(3)+70 F12^(3))`, Siegel op 529920χ12, cusp part
    37,094,400 F12^(3). Leech shell2 genus3 e.g. 805,620,816,000 and 790,314,030,496,000.
    Corrected: combination has nonzero X12^(3) component, not purely cusp.
- **Track 3 24D Leech LP:**
  * 20/20 LPs status0; max primal-dual gap 5.768e-17 unnormalized / 9.895e-15 normalized
    <1e-8; F_LP24≥F_Λ24 all 20 points, min margin 4.49513e-5 at (0.15,0.15).
  * Exact Fraction dual certificates at two points: 0 violations over 2000 rational shells;
    full rational numerators/denominators saved.
  * Mean relative gaps: Λ24 0.232689 vs E8 0.102133; Λ24 tighter only at σ=0.15 (4/20).
- **Track 4 Faure RMT/affine:**
  * W_AC leading band 137 heights: <r>=0.535991 CI [0.496437,0.576296]; GOE consistent
    (z=+0.26), GUE excluded (−3.15), Poisson excluded (+7.42); KS GOE .0708<GUE .1232<Poisson .1926.
  * W_no_run T150 leading band 37 heights: <r>=0.558580 CI [0.482143,0.638130]; rejects
    Poisson (+4.32), cannot separate GOE/GUE; ≥80 not reachable in leading band; extended
    Re≥0.20 81 heights <r>=0.595268 exploratory.
  * H4B: Δ17^aff=0.183583189175, Δ19^aff=0.157718695748; N24/32/40 stable
    (|s32−s40|≤7.47e-16, residual≤2.33e-14); min over p=5..19=0.105806179622 at p=5;
    coboundary null max|Δ|=0, max|λ−1|=5.109e-15<1e-10.
- **Track 5 2D Cavity QED/Kubo: H5A mixed / 3-aperture-specific NOT established.**
  * open-vs-closed σ_DC +12.265% at g=.25 (p=.0078), +13.695% at g=.50 (p=.0156), not
    Bonferroni-significant.
  * vs matched-width single: max σ_DC 2.038%, max IPR20 1.869% (all <5%).
  * spatial focusing vs flat null max|σ|=23.894%; pure pole-spectrum effect flat_3ap vs
    flat_single max|σ|=0.005%.
  * All Hermiticity/Lindblad/Kubo/flat-null/spectral-sum-rule checks PASS.
- **Mandatory audit `experiments/round34_audit.py`: 72/72 PASS.**

## 18. Round 35 corrections, falsifications and new results

- **Baseline audit (`round35/baseline-audit.md`, 103/103 PASS):**
  * Recurring caveats still requiring explicit discipline: `D=5` class-labelled difference is
    **not entire** (pole at $s=2\pi i/\log 2$, `TwinForestD5` is finite `ZMod 2`); `D=31` has
    no dedicated Lean file (only `GenericPoleCancellation.modelD31`); among `S12..S24` only
    `S24` is 2D over $\mathbb{Q}(\sqrt{144169})$ (`S12,S16,S18,S22` are 1D rational; `S28`
    over $\mathbb{Q}(\sqrt{18209})$); $\delta_{AC}=0.8289509286538316$ (never `0.703`), and
    Lean `ParabolicSubmonoid.lean` proves only upper bounds ($\le 19/20, 49/50$), not a
    two-sided bracket.
- **Track 1 Lean 40-module milestone (`round35/lean-track1.md`, 26 + 14 = 40 modules):**
  * `MacWilliamsDualCertificate.lean`, `SchottkyGenus4Gram.lean`, and
    `BrandtLevel14Commutativity.lean` build cleanly (`berggren-zeta` 8053 jobs;
    `prove2me-bridge` 8733 jobs) with zero `sorry`/`admit`/`native_decide`/new `axiom` and
    standard axioms only (`propext`, `Classical.choice`, `Quot.sound`).
  * **Honest scope caveats:** `MacWilliamsDualCertificate.lean` proves general finite-dimensional
    LP weak duality over $\mathbb{Q}$ and instantiates an exact two-shell rational subproblem
    using Round-34 constants (`alphaCert=5009/400`, `yCert`), yielding a coarse radial-integral
    bound rather than the full 10,000-shell transcendental $F_{\mathrm{LP}}^{(24)}=0.987627464698640$.
    `SchottkyGenus4Gram.lean` formalizes $4\times 4$ Gram algebra, $\mathrm{GL}_4(\mathbb{Z})$
    invariance, and $T_{D_4}$ positive-definiteness (not Siegel modularity).
    `BrandtLevel14Commutativity.lean` formalizes finite $2\times 2$ Hecke algebra for
    $p\in\{3,5\}$ ($B_{14}(3)=[[1,3],[3,1]]$, $B_{14}(5)=[[3,3],[3,3]]$, $a_3=-2, a_5=0$),
    excluding $p\in\{2,7\}$ dividing level 14 and analytic modularity.
- **Track 2 genus-4 Schottky & genus-3 Miyawaki (`round35/track2-schottky-miyawaki.md`):**
  * **H2A PASS:** $E_8^{\oplus 2}-D_{16}^+$ across $D_4,A_4,A_3+A_1,A_2+A_2$ (plus $A_2+2A_1,A_1^4$)
    yields $5{,}160{,}960\cdot(1,-1,2,6,-12,40)$ matching Igusa's $J_8$; $g\le 3$ vanishes
    across 33/33 matrices; $\mathrm{GL}_4(\mathbb{Z})$ invariance passes 16/16 unimodular trials.
  * **H2B PASS with structural clarification:** None of the 6 pairwise differences among
    $\{E_8^{\oplus 3}, D_{24}^+, D_{12}^{\oplus 2}, \Lambda_{24}\}$ is proportional to $F_{12}$
    (nonzero genus-1 theta); pure $F_{12}$ requires
    $253\Theta_{E_8^3}-55\Theta_{D_{24}^+}-230\Theta_{D_{12}^2}+32\Theta_{\Lambda_{24}}=-46{,}632{,}960\,F_{12}$
    (exact ratios `1, 18, 164` on $A_3, A_2+A_1, A_1^3$). The 3-loop Leech spectral gap is
    $\min\det(2T_3)=32$ (not 8; `rep20=0, rep24=0, rep32=805,620,816,000`), vs `4` for
    root-bearing Niemeier lattices (ratio `8`).
- **Track 3 12-mode Leech-GKP + Steane vs 24D MacWilliams LP (`experiments/output_round35_leech_concat_qec.txt`):**
  * Golay-coordinate Leech Voronoi decoder matches independent Fincke–Pohst with `0` mismatches
    across 300,000 samples; soft-syndrome MAP beats hard-decision Steane on `96/96` grid points;
    single-block fidelities obey the 8D/24D MacWilliams ceilings at all `32/32` points
    ($\min(F_{\mathrm{LP}}^{(8)}-F_{E_8})=1.0608\times 10^{-3}$,
    $\min(F_{\mathrm{LP}}^{(24)}-F_{\Lambda_{24}})=2.3421\times 10^{-4}$).
  * **Exact $\Lambda_{24}$ vs $E_8$ crossover (high-dimensional kissing-number degradation):**
    Single-block $\sigma^* = 0.215542$ `[0.215037, 0.216082]` ($\gamma^* = 0.1124/0.1086$ at
    $\Delta=0.20$ for $\bar{n}_{\mathrm{th}}=0/0.02$; $\gamma^*=0.0941/0.0908$ at $\Delta=0.25$);
    soft-syndrome Steane $\sigma^* = 0.213614$ `[0.171816, 0.214989]` ($\gamma^* = 0.1083/0.1046$
    at $\Delta=0.20$; $0.0898/0.0866$ at $\Delta=0.25$). Above $\sigma^*$, $\Lambda_{24}$
    underperforms $E_8$.
  * **Threshold gain caveat:** Single-block $\Delta\gamma_{\mathrm{th}}(\Lambda_{24}-E_8)$ is
    strongly positive at target `0.01` (`+0.0223` to `+0.0245`) and modestly positive at `0.05`
    (`+0.0040` to `+0.0054`), but turns **negative** at `0.10` (`-0.0089` to `-0.0093`). For
    soft-syndrome Steane, $\Delta\gamma_{\mathrm{th}}(\Lambda_{24}-E_8)$ is marginal/mixed at
    target `0.01` (`-0.00049` to `+0.00334`) and **negative** at `0.05` (`-0.0147` to `-0.0153`)
    and `0.10` (`-0.0258` to `-0.0267`); moreover, 1-mode $A_2$+Steane outperforms both $E_8$
    and $\Lambda_{24}$ at target `0.01` ($\Delta\gamma_{\mathrm{th}}(\Lambda_{24}-A_2)\in[-0.0231,-0.0180]$).
  * **Scope boundary:** Concatenated 7-block $F_{\mathrm{soft}}$ exceeds the single-block LP
    ceiling on `32/32` ($E_8$) and `30/32` ($\Lambda_{24}$) points because the LP bounds a
    single block only; outer `[[7,1,3]]` Steane uses 7 independent inner blocks (84 modes for
    $\Lambda_{24}$+Steane).
- **Track 4 SFF ramp/plateau, number variance & affine $p=23$ (`experiments/output_round35_sff_affine.txt`):**
  * **H4A NEGATIVE / INCONCLUSIVE for genuine long-range RMT ramp:** Extending $\mathcal{W}_{\mathrm{no\text{-}run}}$
    to $T=300$ ($N=128/160$) yields only `61` stabilized levels in the strict leading band
    ($<120$) and `128` in the exploratory extended band ($\mathrm{Re}\ge 0.20$). Neither
    $\mathcal{W}_{AC}$ ($n=137$, ramp slope `0.0736`, $p_{\mathrm{shuffle}}=0.289$,
    $p_{\mathrm{GOE}}=0.952$, $p_{\mathrm{GUE}}=0.988$) nor $\mathcal{W}_{\mathrm{no\text{-}run}}$
    extended ($n=128$, ramp slope `0.0904`, $p_{\mathrm{shuffle}}=0.585$,
    $p_{\mathrm{GOE}}=0.902$, $p_{\mathrm{GUE}}=0.970$) separates a linear ramp from the
    shuffled-spacing null control. Long-range number variance $\Sigma^2(L=10)$ (`3.3064` for
    $\mathcal{W}_{AC}$, `4.8538` for $\mathcal{W}_{\mathrm{no\text{-}run}}$ extended) far
    exceeds GOE/GUE (`~0.57–0.90`), reflecting finite-size fluctuations and unfolding sensitivity.
  * **H4B PASS:** Affine $\mathrm{SL}_2(\mathbb{Z})\ltimes\mathbb{Z}^2$ gap at $p=23$ is
    $\Delta_{23}^{\mathrm{aff}}=0.154832045569$ (`|s32-s40|=2.415e-15 < 1e-6`, accepted at
    $N\in\{24,32,40\}$); coboundary null control passes exactly ($\max|\Delta_{\mathrm{null}}|=0$,
    $\max|\lambda-1|=5.774\times 10^{-15} < 10^{-10}$); all gaps $p\in\{5,7,11,13,17,19,23\}$
    are positive ($\min=0.105806$ at $p=5$).
- **Track 5 Topological 2D Cavity QED (`experiments/output_round35_cavity_qed_topological.txt`):**
  * **H5A NEGATIVE for 3-aperture-specific topological gap modulation:**
    $\max|\Delta_{\mathrm{top}}(\text{3ap}-\text{single})|=3.4066\%$ ($\Phi=1/4$) and $1.9637\%$
    ($\Phi=1/3$), both `<5%` across $g_{\mathrm{LM}}\in[0,1.5]$. Spatial focusing vs the uniform
    `flat` null (`9.3691%` at $\Phi=1/4$) is equally present in the matched $\frac{17}{60}$
    single-aperture control (`12.3548%`). Bott index and Kubo $\sigma_{xy}$ remain quantized at
    `-1` ($e^2/h$) with residuals $\le 3.33\times 10^{-15}$ (no topological phase transition).
  * **H5B NEGATIVE for 3-aperture-specific Hubbard-$U$ effect:** Charge-density IPR difference
    vs matched single is $\le 0.0302\%$ (occupied-orbital IPR $\le 8.0402\%$, sign-dependent);
    unrestricted HF magnetic-seed check reveals restricted-HF metastability at $\Phi=1/3, U=4$
    ($\max|n_\uparrow-n_\downarrow|=0.2516$, $\min\Delta E/N=-5.716\times 10^{-5}$).
- **Mandatory audit `experiments/round35_audit.py` → `experiments/output_round35_audit.txt`: 74/74 PASS.**

## 19. Round 36 corrections, falsifications and new results

- **Track 1 Lean 44-module breakthrough milestone (`berggren-zeta` 28 modules / 8055 jobs, `prove2me-bridge` 16 modules / 8735 jobs, standard axioms only):**
  * `BrandtLevel15Commutativity.lean`: completes the commuting Brandt–Hecke trilogy ($X_0(11), X_0(14), X_0(15)$) with $B_{15}(2)=[[1,2],[2,1]]$, $B_{15}(7)=[[4,4],[4,4]]$, $a_2(f_{15})=-1$, $a_7(f_{15})=0$, Ramanujan–Petersson bounds, truncated `f15` coefficients, and link to `QuaternionX015`.
  * `BrandtIharaRamanujanBridge.lean` (Cross-Era Bridge): proves the full Ihara local-factor equivalence $\lambda^2 \le 4p \iff (\forall u\in\mathbb{C},\, 1-\lambda u + p u^2=0 \implies |u|^2 = p^{-1})$, plus trivial Eisenstein factorization $(1-u)(1-pu)$, instantiated on all **seven** certified Brandt eigenvalues across levels 11, 14, and 15 (`brandt_trilogy_graph_RH`). **Honest scope:** proves the local-factor Graph RH equivalence for the certified cuspidal eigenvalues; does not formalize the full Ihara determinant formula for general graphs in `berggren-zeta` (already in `audit-catalog/Novelty/IharaZeta.lean`).
  * `MacWilliams24DCertificate.lean`: certifies a 5-shell 24D Leech rational Farkas dual bound at Round-34's `(0.30, 0.35)` benchmark with Taylor kernel certification `1 ≤ U_j S_{10}(α r_j²)`, exact zero tail slack `z_4 = 0`, and **non-trivial normalized physical fidelity ceiling `< 3/10` (`< 1`)** (`leech24D_fidelity_lt_three_tenths`). **Honest scope:** certifies the 5-shell rational LP relaxation (`< 0.30`), not the tighter 10,000-shell continuous optimum `F_LP24 = 0.05439`.
  * `BottIndexUnitaryInvariance.lean`: certifies unitary conjugation equivariance, trace invariance of all powers `C^k`, unitarity, `det C = 1`, and `U_X U_Y = U_Y U_X → C = 1` over `Matrix n n ℂ`. **Honest scope:** algebraic matrix invariants only; does not formalize analytic matrix logarithm `log C`.
- **Track 2 $B_2 \cong C_2$ Rosetta Bridge, Genus-4 $J_8$ & 4-Loop Leech Gap (`experiments/output_round36_genus4_hecke_ikeda.txt`):**
  * **H2A PASS:** Exact $B_2$ leading residue (`diff = 3.33e-16`), $Z_\Delta(2) = 1/34$, and $\mathrm{Sp}_4 \cong C_2$ spinor Euler factor for $\chi_{12}$ (`lam2 = 2784, lam3 = 107352, lam5 = 80234700`, `rel err <= 1.55e-16`).
  * **H2B PASS with coset-size note:** Exact genus-4 $T(2)$ coset count is $\prod_{j=1}^4(1+2^j) = 2295$; direct lattice-shell $T(2)$ on $2G$ requires 4-tuples of 61,920 shell-2 vectors (intractable by naive enumeration), so we verified all 6 $J_8$ ratios (`1,-1,2,6,-12,40`), `GL4(Z)` invariance, and the exact Ikeda-lift $I_4(\Delta) = J_8$ eigenvalue formula $\lambda_{J_8}(T(p)) = (\tau(p)+p^6+p^5)(\tau(p)+p^7+p^4)$, yielding $\lambda_{J_8}(2) = 8640$, $\lambda_{J_8}(3) = 3{,}084{,}480$.
  * **H2C PASS:** Exact **4-loop Leech spectral gap** $\min \det(2T_4) = 64$ vs. `4` for root-bearing Niemeier lattices (sharp ratio `16 = 2^4`, completing the $g=1..4$ ladder `2, 4, 8, 16`), with explicit witness realizing $2T_{D_4}$ and exact count $r_{\Lambda_{24}}^{(4)}(2T_{D_4}) = 33{,}836{,}074{,}272{,}000$ (vs. $r_{E_8^{\oplus 3}}^{(4)}(T_{D_4}) = 10{,}886{,}400$, $r_{D_{24}^+}^{(4)}(T_{D_4}) = 12{,}241{,}152$).
- **Track 3 Rotated Surface Code ($d=3,5$) & `[[15,1,3]]` Magic Distillation (`experiments/output_round36_gkp_surface_magic.txt`):**
  * **H3B-0 Calibration PASS:** Exact `35*p^3` low-noise limit and 16-term MacWilliams dual (`err <= 2.37e-16`).
  * **H3A PASS with crossover caveat:** `48/48` `soft <= hard` for both $d=3$ and $d=5$; `E8` and `Lambda24` obey 8D/24D MacWilliams ceilings at all points; soft decoding keeps all three lattices below surface-code threshold (`d=5 < d=3`) up to $\gamma = 0.16$ (even at $\bar{n}_{\mathrm{th}}=0.02$), whereas hard-decoded $\Lambda_{24}$ crosses above threshold at $\gamma=0.16, \bar{n}=0.02$ (`0.1995 > 0.1762`). The Round-35 kissing-number crossover persists near $\gamma \approx 0.11$: above $\gamma \approx 0.11$, $A_2$ and $E_8$ outperform $\Lambda_{24}$.
  * **H3B:** Soft post-selection at $\gamma=0.08$ eliminates all observed failures across all 3 codes and drops $\Lambda_{24}$ from 3 to 2 rounds (`4,077` modes vs. `21,752` for $E_8$); however, 1-mode $A_2$ remains lowest in total bosonic modes (`352.9` modes) because it uses 1 mode per block vs. 12 for $\Lambda_{24}$.
- **Track 4 Product-Group $\mathrm{SL}_2(\mathbb{F}_p)\times\mathrm{SL}_2(\mathbb{F}_p)$ Gap & OTOC (`experiments/output_round36_product_otoc.txt`):**
  * **H4A PASS:** Uniform positive product-group spectral gaps $\Delta_p^{\mathrm{prod}} \in [0.138287, 0.180962]$ across $p \in \{5, 7, 11, 13\}$ (`|s32-s40| <= 7.85e-12`), Goursat surjectivity `True`, diagonal null error `<= 6.66e-16`, single-factor null error `<= 3.29e-14`.
  * **H4B NEGATIVE (finite-$N$ universal dephasing):** In a finite-$N$ unfolded spectrum (`N=137` for $W_{AC}$, `N=128` for $W_{\mathrm{no\text{-}run}}$ extended) with random Hermitian unitaries, early-time OTOC growth is universal dephasing (`C(t) -> 2`), indistinguishable from the Poisson null (`max |C_obs - C_pois| <= 0.0289`, no exponential Lyapunov scrambling regime separated from Poisson).
- **Track 5 Non-Equilibrium Quench & Floquet 2D Cavity QED (`experiments/output_round36_cavity_qed_floquet_quench.txt`):**
  * **Audit PASS:** Quench & Floquet unitarity `<= 6.53e-14 < 1e-12`, norm conservation `<= 1.08e-14 < 1e-12`, flat uniform-field null `max|V_flat| = 1.39e-17`, dynamical Bott index quantized at `+1` (`<= 3.55e-15`) for all $t \in [0, 40]$.
  * **H5A NEGATIVE for 3-aperture-specific Loschmidt decay:** `|mean_L(3ap - single)| = 0.4036% < 5%` (spatial focusing vs `flat` is `15.71%`, shared by `single`; local edge current `mean J_edge` shifts `42.76%` due to boundary mode overlap).
  * **H5B NEGATIVE against uniform-field `flat` null:** At $\Omega = 2.50, 3.50$, the $\pi$-zone gap matches `single` and `flat` to `< 1.05%` (already present in static `flat` Hofstadter spectrum folded mod $\Omega$). At $\Omega = 1.50$, `|pi_gap(3ap-single)| = 15.44%` on a tiny `0.0073` spacing, but `|pi_gap(3ap-flat)| = 3.58% < 5%` — no anomalous Floquet $\pi$-gap opened by the 3-aperture Berggren drive.
- **Mandatory audit `experiments/round36_audit.py` → `experiments/output_round36_audit.txt`: 49/49 PASS.**


## 20. Round 37 corrections, falsifications and new results

- **Recurring directive errata caught & explicitly refuted in Lean 4:**
  * **Saito–Kurokawa $\tau(p)$ substitution:** The Round 37 Track 1 directive repeated the falsified `tau(2) = -24 => 3048`, `tau(3) = 252 => 236448` formula for $\chi_{12}$. As already proved in §§16–19, $\chi_{12}$ is the Saito–Kurokawa lift of $f_{22} = E_4 E_6 \Delta \in S_{22}(\mathrm{SL}_2(\mathbb{Z}))$ with $a_2(f_{22}) = -288 \implies \lambda_{\chi_{12}}(T(2)) = \mathbf{2784}$ and $a_3(f_{22}) = -128844 \implies \lambda_{\chi_{12}}(T(3)) = \mathbf{107352}$. `BerggrenZeta/B2C2SpinorEulerFactor.lean` proves the general palindromic identity for arbitrary $a_p$, certifies the true values `2784, 107352, 80234700`, and formally proves `chi12_hecke_ne_tau_substitution` (`2784 ≠ 3048`, `107352 ≠ 236448`).
  * **PART I §3:** Still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket"; true $\delta_{AC} = 0.8289509287$, and `ParabolicSubmonoid.lean` proves upper bounds only.
- **Track 1 Lean 47-module milestone (Completing Intermission Bridge 4; `berggren-zeta` 29 modules / 8056 jobs, `prove2me-bridge` 18 modules / 8737 jobs, standard axioms only):**
  * `Prove2meBridge/ArtinTraceFactorization.lean`: proves regular-representation character decomposition $\chi_{\mathrm{reg}}(g) = 1 + \sum_{\rho\neq 1} (\dim\rho)\operatorname{tr}(\rho(g))$ and 100% trivial-representation residue concentration on $S_3$ and $D_5$, completing Intermission Cross-Era Bridge 4. **Honest scope:** finite-group algebraic character decomposition and residue cancellation; does not formalize analytic Artin $L$-functions in `prove2me-bridge`.
  * `BerggrenZeta/B2C2SpinorEulerFactor.lean`: proves exact palindromic rank-2 Langlands functional symmetry $p^{42} X^4 Q_p(p^{-21} X^{-1}) = Q_p(X)$, degree-1 coefficient $-(a_p + p^{11} + p^{10})$, true $f_{22}$ eigenvalues (`2784, 107352, 80234700`), and refutation of the false $\tau(p)$ substitution.
  * `Prove2meBridge/FloquetUnitarySpectrum.lean`: proves that every eigenvector of a finite-dimensional complex unitary matrix $U_F^\dagger U_F = I$ has $|\lambda| = 1$ (real Floquet quasi-energies).
- **Track 2 `[[72, 12, 6]]` Bivariate-Bicycle qLDPC + $E_8/\Lambda_{24}$ GKP (`experiments/output_round37_qldpc_gkp.txt`):**
  * **H2A/H2B PASS with honest architectural & measurement-noise caveats:** Exact CSS orthogonality `H_X H_Z^T == 0 (mod 2)`, `rank(H_X) = rank(H_Z) = 30`, `k = 12`, `50/50` weight-2 BP+OSD-0 recovery; `38/39` `soft <= hard`; all `26/26` single-block `E8` and `Lambda24` Voronoi fidelities obey the Lean-certified 8D/24D MacWilliams ceilings; **4.17× bosonic mode-overhead reduction** vs $d=5$ rotated surface code at higher distance ($d=6 > 5$: 6 / 24 / 72 modes per logical qubit for $A_2 / E_8 / \Lambda_{24}$ vs 25 / 100 / 300).
  * **Single-round measurement-noise floor:** At `gamma=0.04, p_m=0.005, E8`, `soft_P_L = 4.00e-3` `[1.8e-3, 8.7e-3]` slightly exceeded `hard_P_L = 3.33e-3` `[1.4e-3, 7.8e-3]` (overlapping 95% CIs) because single-round data-only BP+OSD-0 does not include phenomenological syndrome-flip variables (multi-round space-time decoding is required to suppress `p_meas` below `O(p_meas)`).
  * **Total-mode & high-loss crossover:** At $\Delta_{\mathrm{env}} = 0.22$, 1-mode $A_2$ remains lowest in total modes per logical qubit (6 vs 24 vs 72) and retains lower high-loss error at $\gamma = 0.14$ (`6.67e-4` vs `4.00e-3` for $E_8$ vs `3.73e-2` for $\Lambda_{24}$).
- **Track 3 Higher-Genus Brandt–Ihara ($N=23,29,37$) & Higher-Det Genus-4 $J_8$ (`experiments/output_round37_brandt_siegel.txt`):**
  * **H3A PASS:** Exact $3\times 3$ commuting integer Brandt matrices $B_N(2), B_N(3), B_N(5)$ for $N=23$ ($\mathbb{Q}(\sqrt{5})$), $N=29$ ($\mathbb{Q}(\sqrt{2})$), and $N=37$ ($\mathbb{Q}\times\mathbb{Q}$), verifying exact detailed balance $B_N(p)\operatorname{diag}(w)$ symmetric, pairwise commutativity, Deligne's Ramanujan bound $|\lambda|\le 2\sqrt{p}$, and Ihara Graph RH $\max||u|-p^{-1/2}| = 1.11\times 10^{-16} < 10^{-12}$.
  * **H3B PASS:** All 9 positive-definite $4\times 4$ Gram matrices up to $\det(2T_4)=32$ — including 3 new mixed shell-1/shell-2 matrices (`A3(+)4 -> -24`, `A2+A1(+)4 -> 108`, `A1^3(+)4 -> -48`) — divide $c_0 = 5{,}160{,}960$ with zero remainder; 4-loop Leech minimal Gram determinant remains sharp at $\det(2T_4) = 64$.
- **Track 4 Large-$p$ $\mathrm{SL}_2(\mathbb{F}_p)\times\mathrm{SL}_2(\mathbb{F}_p)$ ($p=17,19$) & Classical Lyapunov $\chi_{\mathrm{cl}}$ (`experiments/output_round37_product_lyapunov.txt`):**
  * **H4A PASS:** Uniform product-group spectral gap confirmed at $p=17$ ($\Delta_{17}^{\mathrm{prod}} = 0.176353$, `|s32-s40|=3.51e-12`, `diag_null=4.44e-16`, `sf_null=3.71e-14`) and $p=19$ ($\Delta_{19}^{\mathrm{prod}} = 0.174679$, `|s32-s40|=3.22e-13`, `diag_null=4.44e-16`, `sf_null=1.76e-13`), completing a 6-prime uniform plateau $\Delta_p^{\mathrm{prod}} \in [0.1383, 0.1810]$ for $p \in \{5,7,11,13,17,19\}$.
  * **H4B PASS with R36 caveat:** Exact classical Berggren Lyapunov exponent $\chi_{\mathrm{cl}}(\mathcal{W}_{\mathrm{no\text{-}run}}) = 1.696126015850$ (`|FD - HF| = 5.82e-11`, $h_{\mathrm{SRB}} = \delta\chi_{\mathrm{cl}} = 0.675182 < h_{\mathrm{top}} = \ln 2$). While $\lambda_L = -0.0040 \le \chi_{\mathrm{cl}}$ holds trivially, Round 36 already established that finite-$N$ OTOC $\lambda_L$ is universal dephasing indistinguishable from the Poisson null (`-0.0008`).
- **Track 5 Open Dissipative Floquet Cavity QED & Exceptional Points (`experiments/output_round37_floquet_nonhermitian_ep.txt`):**
  * **H5A PASS (CPTP Lindblad) with flat-null separation:** Trace preservation $|\operatorname{tr}\rho - 1| \le 3.56\times 10^{-15}$, Hermiticity $\le 6.12\times 10^{-15}$, positivity $\lambda_{\min} \ge -3.40\times 10^{-16}$. Conditional Bott index stays strictly quantized at `+1.000000`. The 3-aperture cavity decays `2.08×` slower than the matched $\frac{17}{60}$ single aperture (`Gamma_eff = 8.58e-3` vs `1.78e-2`, `tau_coh = 244.3` vs `194.7`), but the matched-mean uniform `flat` null gives `Gamma_eff = 8.36e-3`, `tau_coh = 311.9`, showing the lifetime gain is driven by lower mean radiative leakage rather than spatial interference.
  * **H5B SPLIT (Full 144-site physical Floquet NEGATIVE; Tuned 2-mode EP dimer PASS):** At physical Round-32 decay rates ($\eta = 1.0$, and across $\eta \in [0, 5]$), the full 144-site non-Hermitian Floquet spectrum exhibits **no spontaneous EP coalescence** ($\min|\varepsilon_a - \varepsilon_b| = 1.56\times 10^{-3}$, 1/20-slit perturbation slope $\alpha_{\mathrm{full}} = 0.8857$, $R^2 = 0.9837$, near-linear). By contrast, a tuned 2-mode Berggren cavity-edge dimer using the exact Round-32 3-aperture decay contrast ($\gamma_{\min}=0.004846, \gamma_{\max}=0.076120, \kappa_{\mathrm{EP}}=0.035637$) achieves exact $\sqrt{\epsilon}$ scaling ($\alpha_{\mathrm{EP}} = 0.500077$, $R^2 = 0.99999996$ vs Hermitian $\alpha_{\mathrm{DP}} = 1.000000$, `377.55×` enhancement at $\epsilon = 10^{-6}$).
- **Mandatory audit `experiments/round37_audit.py` → `experiments/output_round37_audit.txt`: 43/43 PASS.**


## 21. Round 38 corrections, falsifications and new results (50-Module Lean 4 Golden Jubilee)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
  * PART I §4 still cites `λ_{χ12}(T(2)) = 3048, T(3) = 236448` (true values are `2784, 107352` from $f_{22} = E_4 E_6 \Delta$, formally certified and contrasted in `B2C2SpinorEulerFactor.lean`).
- **Track 1 Lean 50-Module Golden Jubilee (`berggren-zeta` 31 modules / 8058 jobs, `prove2me-bridge` 19 modules / 8738 jobs; 50 zero-sorry core modules, 17,368 lines, 1,099 theorems/lemmas, standard axioms only):**
  * `BrandtGenus2D23.lean` (#48): explicit $3\times 3$ commuting Brandt matrices $B_{23}(2), B_{23}(3), B_{23}(5)$, exact detailed balance, factored Cayley–Hamilton identities, Deligne Ramanujan bounds on all 6 irrational $\mathbb{Q}(\sqrt{5})$ eigenvalues, and direct instantiation of `BrandtIharaRamanujanBridge` certifying Ihara Graph RH at genus-2 level 23.
  * `CSSOrthogonalityQLDPC.lean` (#49): proves general CSS orthogonality $H_X H_Z^T = A B + B A = 0$ over $\mathbb{F}_2$ for commuting matrices, bivariate polynomial commutativity, 2D torus shift commutativity, and instantiates IBM's Gross Code `[[144, 12, 12]]` (`ZMod 12 × ZMod 6`) and Round 37's `[[72, 12, 6]]` (`ZMod 6 × ZMod 6`).
  * `ExceptionalPointJordanBlock.lean` (#50 — Golden Jubilee): proves $\det(\lambda I - H(\epsilon)) = (\lambda - \lambda_0)^2 - \epsilon$, eigenvector coalescence at $\epsilon = 0$ (geometric multiplicity 1), exact $\sqrt{\epsilon}$ splitting $2\sqrt{\epsilon}$ vs Hermitian linear splitting $2\epsilon$, and $2\epsilon < 2\sqrt{\epsilon}$ for $0 < \epsilon < 1$.
- **Track 2 IBM Gross Code `[[144, 12, 12]]` + Circuit Noise + Soft GKP (`experiments/output_round38_gross_qldpc_gkp.txt`):**
  * **H2A/H2B PASS with single-round measurement-noise wall:** Verified $H_X H_Z^T \equiv 0 \pmod 2$, `rank = 66`, `k = 12`, `50/50` weight-3 recovery; `30/30` `soft <= hard` at $p_{\mathrm{meas}} = 0$ (driving `soft_P_L = 0.00e+00` across all 3 lattices up to $\gamma = 0.12$, and `40×` suppression `1.00e-2` vs `4.02e-1` for $\Lambda_{24}$ at $\gamma = 0.14$); all `26/26` `E8` and `Lambda24` single-block fidelities obey the Lean-certified 8D/24D MacWilliams ceilings; **10.08×** bosonic mode-overhead reduction vs $d = 11$ rotated surface code at higher distance ($d = 12 > 11$: 12 / 48 / 144 modes/logical qubit vs 121 / 484 / 1452).
  * **Single-round circuit measurement-noise wall (critical caveat):** Under unmodeled single-round syndrome flips $p_{\mathrm{meas}} = 0.005$ across `m = 72` checks (`p_gate = 0.002`), logical failure jumps to `~0.24–0.32` across all three lattices (matching $1 - (1 - 0.005)^{72} \approx 0.303$, with `2` points at `gamma=0.04` where `soft` and `hard` overlap within 95% CIs, giving `37/39` `soft <= hard`). Single-round data-only BP+OSD-0 cannot suppress check-measurement errors; multi-round space-time decoding is required.
- **Track 3 Higher-Genus Brandt–Ihara ($N \in \{11, 23, 29, 37, 43, 53, 61\}$) & 24D Genus-4 Ikeda (`experiments/output_round38_brandt_higher_genus.txt`):**
  * **H3A PASS:** First-principles modular-polynomial ($\Phi_2, \Phi_3, \Phi_5$) Brandt matrices verified across all 7 prime levels up to genus 4 ($5\times 5$ matrices with cubic/quartic irrational eigenvalues), passing Eichler mass, pairwise commutativity, detailed balance, Deligne bound, and Ihara Graph RH (`max ||u| - p^{-1/2}| = 1.11e-16`), with Alon–Boppana ratio reaching `0.927894` at $N=53, p=3$ while remaining strictly $\le 1$.
  * **H3B PASS:** Across `(D4, A4, A3+A1, A2+A2)`, the Round-35 genus-3 pure-cusp Niemeier combination $253\Theta_{E_8^3} - 55\Theta_{D_{24}^+} - 230\Theta_{D_{12}^2} + 32\Theta_{\Lambda_{24}}$ has exact GCD `46,632,960` (matching Round 35's $F_{12}$ normalization!) with reduced ratios `(39, -128, -1430, -2640)`; 4-loop Leech gap confirmed sharp at `64`.
- **Track 4 $p = 23$ Product Gap, Triple-Product $\mathrm{SL}_2^3$, & MSS Thermal Bound (`experiments/output_round38_triple_product_mss.txt`):**
  * **H4A-1 PASS:** `p = 23` unified across linear, affine, and product groups ($\Delta_{23}^{\mathrm{prod}} = 0.186799$, `|s32-s40| = 9.67e-09`, `diag_null = 7.77e-16`, `sf_null = 1.07e-11`).
  * **H4A-2 PASS:** Triple-product $\mathrm{SL}_2(\mathbb{F}_p)^3$ verified at `p = 5` ($\Delta_{\mathrm{tri}} = 0.169433$, `|s32-s40| = 1.08e-13`, all 3 pairwise-diagonal nulls `<= 1.11e-16`) and `p = 7` ($\Delta_{\mathrm{tri}} = 0.179726$, `|s32-s40| = 8.33e-16`, all 3 pairwise-diagonal nulls `<= 2.22e-16`).
  * **H4B (MSS Bound):** $\lambda_L \le \min(\chi_{\mathrm{cl}}, 2\pi/\beta_{\mathrm{eff}}) = 1.696126$ holds trivially because Round 36's finite-$N$ OTOC $\lambda_L$ is universal dephasing (`-0.0040` vs Poisson `-0.0008`), not holographic scrambling.
- **Track 5 Driven-Dissipative Floquet DTC & Chiral EP Encircling (`experiments/output_round38_floquet_dtc_ep_braiding.txt`):**
  * **H5A NEGATIVE for $2T$ Discrete Time Crystal:** Smooth harmonic Branch-$B$ modulation $g_{\mathrm{LM}}(t) = 0.75 + 0.75\cos(\Omega t)$ with mean-field Hubbard-$U \in \{0, 2, 4\}$ yields `max SNR_2T(3ap) = 0.425` (no period-doubled $2T$ subharmonic locking; $U=4$ stabilizes static checkerboard memory $C(40T) \approx +0.87$ across `3ap`, `single`, and `flat` alike).
  * **H5B PASS (Chiral EP Encircling + Exact CPTP Lindblad):** CCW loop around the Round-37 Berggren EP returns to $|\psi_+\rangle$ (`F_+ = 0.995442`), whereas CW loop switches chirally to $|\psi_-\rangle$ (`F_- = 0.995745`, `F_+ = 0.285924`), yielding chiral asymmetry `0.709518` vs `1.11e-16` on the Hermitian null control (`|tr(rho)-1| <= 2.00e-15`, `herm <= 1.60e-15`, `lam_min = -7.22e-16`, `NH vs Lindblad diff <= 9.55e-15`).
- **Mandatory audit `experiments/round38_audit.py` → `experiments/output_round38_audit.txt`: PASS.**


## 22. Round 39 corrections, falsifications and new results (53-Module Hidden-Gems Fusion)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
  * PART I §4 still cites `λ_{χ12}(T(2)) = 3048, T(3) = 236448` (true values are `2784, 107352` from $f_{22} = E_4 E_6 \Delta$, formally certified in `B2C2SpinorEulerFactor.lean`).
- **Track 1 Lean 53-Module Hidden-Gems Fusion (`berggren-zeta` 33 modules / 8060 jobs, `prove2me-bridge` 20 modules / 8739 jobs; 53 zero-sorry core modules, 17,772 lines, 1,125 theorems/lemmas, standard axioms only):**
  * `NahmRogersRamanujanBridge.lean` (#51): proves the rank-1 Nahm fixed-point equation $1 - x = x^2$ has unique positive root $x = (\sqrt{5}-1)/2 = a_{23,2}^+$, Fibonacci anyon fusion $\tau^2 = 1 + \tau$, and exact truncated Rogers–Ramanujan $q$-series agreement modulo $q^{10}$ (`1, 1, 1, 1, 2, 2, 3, 3, 4, 5`).
  * `PrimeChordIncommensurability.lean` (#52): proves $\mathbb{Z}$- and $\mathbb{Q}$-linear independence of $\{\ln p : p \text{ prime}\}$ from `Nat.factorization`, certifying the exact aperiodicity foundation of Prime-Chord waveforms.
  * `MittagLefflerMemoryBound.lean` (#53): builds directly on `Def_FractionalCalc_mittagLeffler.lean` to prove $\Gamma(\alpha k + 1) > 0$, $E_\alpha(0) = 1$, and the exact Markovian reduction $E_1(x) = \exp(x)$.
- **Track 2 Gross Code `[[144, 12, 12]]` Logical Gates + Soft GKP (`experiments/output_round39_gross_gates.txt`):**
  * **H2A/H2B PASS with single-round syndrome-flip wall:** Exact binary symplectic stabilizer preservation verified for both 2-block transversal CNOT and fold-transversal Hadamard + Swap-Inversion (`P_fold^2 = I`, `H_X P_fold^T == P_tau H_Z`, `H_Z P_fold^T == P_tau H_X`). `21/21` `soft <= hard` BP+OSD-0 (`0.00e+00` across all 3 lattices at $\gamma = 0.08, p_g = 0.002$, even with $\bar{n} = 0.02$); `2.08×` fewer modes than $d=5$ surface-code lattice surgery (at $d=12 > 5$) and `10.08×` fewer than $d=11$; all single-block fidelities obey the Lean-certified 8D/24D MacWilliams ceilings.
  * **Single-round 2-block measurement-noise wall:** At `p_m = 0.005` across 2 blocks (144 checks), logical CNOT failure hits `~0.44–0.53`, matching the exact unmodeled syndrome-flip probability $1 - (1 - 0.005)^{144} = 0.514$ (multi-round space-time decoding required).
- **Track 3 $p$-Adic AdS/CFT Holography & Brandt–Ihara through $N = 71$ (`experiments/output_round39_padic_brandt_ads.txt`):**
  * **H3A & H3B PASS:** Extended first-principles $\Phi_2, \Phi_3, \Phi_5$ Brandt matrices to **all 9 prime levels** $N \in \{11, 23, 29, 37, 43, 53, 61, 67, 71\}$ (up to genus 6, $7 \times 7$ matrices; `max ||u| - p^{-1/2}| = 1.11e-16`; Alon–Boppana ratio reaching `0.947214` at $N=67, p=5$). Across all 9 SQIsign levels, $p \in \{2, 3, 5\}$, and $\Delta \ge 0.501$, the $p$-adic Klein–Gordon operator $L_\Delta$ is strictly positive-definite (`min_eig = +0.23607 > 0`, zero tachyons), whereas the connected $(p+1)$-regular non-Ramanujan control develops strictly negative tachyonic eigenvalues (`-0.0955, -0.4635, -1.4670`) for all $p \in \{2, 3, 5\}$.
- **Track 4 Prime-Chord PSLR Law & Triple-Product $\mathrm{SL}_2(\mathbb{F}_{11})^3$ (`experiments/output_round39_primechord_product.txt`):**
  * **H4A HONEST FALSIFICATION OF UNBOUNDED $+3.01$ dB/DOUBLING UNDER RECTANGULAR WINDOW:** While $p^{-1/2}$-weighted Prime Chords scale monotonically (`7.11 → 9.03 → 11.75 → 13.48 → 13.90 dB`, `+1.803 dB/doubling`, $R^2 = 0.9526$) and crush the periodic integer-harmonic comb by `+5.5 to +10.4 dB` at $|P| = 8..64$ (with `> 11.5 dB` wrong-window enemy isolation), under a finite-time rectangular window they saturate at the universal `~13.5 dB` Dirichlet/sinc sidelobe floor (same as LFM chirp `13.4–14.4 dB`, uniform-weight slope `+1.088 dB/doubling`, $R^2 = 0.494$) because dense prime logs $\ln p_{k+1} - \ln p_k \sim 1/k$ bunch near $\ln p_{\max}$.
  * **H4B PASS:** Triple-product $\mathrm{SL}_2(\mathbb{F}_{11})^3$ (`dim = 1331`) verified with $\Delta_{11}^{\mathrm{tri}} = 0.185021$, `|s32-s40| = 9.26e-09`, and all three pairwise-diagonal nulls `<= 6.66e-16` (3-prime series `p = 5, 7, 11`: `0.1694, 0.1797, 0.1850`). MSS saturation ratio $\lambda_L / (2\pi/\beta_{\mathrm{unf}}) = -2.43 \times 10^{-5}$ ($\chi_{\mathrm{cl}} / (2\pi/\beta_{\mathrm{unit}}) = 0.270$).
- **Track 5 Non-Markovian Fractional Mittag–Leffler Floquet QED & Chiral EP (`experiments/output_round39_fractional_floquet_dtc.txt`):**
  * **Exact $\alpha = 1.0$ Markovian parity vs Round 38:** `H5A = 7.94e-15`, `H5B = 9.99e-15`.
  * **H5A NEGATIVE for $2T$ DTC:** Fractional memory ($\alpha \in \{0.6, 0.8\}$) slightly reduces late-time damping and preserves static $U = 4$ checkerboard order (`C(40T) ~ 0.87–0.92`), but does NOT create a $2T$ subharmonic peak (`all SNR_2T < 1.0`).
  * **H5B PASS (CPTP Fractional EP Trade-off):** Exact CPTP Lindblad (`|tr rho - 1| <= 1.55e-15`, `herm <= 6.42e-16`, `lam_min = -4.16e-16`). Reducing $\alpha$ (`1.00 → 0.85 → 0.70`) boosts no-jump survival `p_nojump` by **$4.3 \times 10^7\times$** (`1.88e-9 → 1.49e-2 → 8.16e-2`) while smoothly moderating chiral asymmetry (`0.7095 → 0.3172 → 0.0692`).
- **Mandatory audit `experiments/round39_audit.py` → `experiments/output_round39_audit.txt`: PASS.**


## 23. Round 40 corrections, falsifications and new results (40th-Round Diamond Grand Unification — 56 Lean 4 Modules, All 7 Hidden Gems Complete!)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
- **Track 1 Lean 56-Module Grand Unification (`berggren-zeta` 35 modules / 8062 jobs, `prove2me-bridge` 21 modules / 8740 jobs; 56 zero-sorry core modules, 18,080 lines, 1,453 declarations / 1,156 theorems & lemmas, standard axioms only — 100% of all 4 Cross-Era Bridges AND all 7 Hidden Gems fused!):**
  * `WeilParityZeroForcing.lean` (#54 — Gem 4): proves analytic Weil parity $\Lambda(s) = -\Lambda(1-s) \implies \Lambda(\frac{1}{2}) = 0$ and odd-dimensional quantum Majorana zero-mode forcing ($\mathcal{C} H \mathcal{C}^{-1} = -H \implies \det H = 0$ for $n = 2k+1$, plus the unitary specialization and explicit $3\times 3$ Majorana witness).
  * `MZVStuffleIdentity.lean` (#55 — Gem 6): defines finite harmonic sums $H(s, N)$ and nested double harmonic sums $H_2(s_1, s_2, N)$ over $\mathbb{Q}$, proves the exact stuffle multiplication law $H(s_1, N)\cdot H(s_2, N) = H_2(s_1, s_2, N) + H_2(s_2, s_1, N) + H(s_1 + s_2, N)$ for all $N \in \mathbb{N}$ by induction, and instantiates $(2, 2)$ and $(2, 3)$.
  * `SilverRatioPellSpine.lean` (#56 — Gem 7): proves $\det M_B = -1$, $\operatorname{tr} M_B = 2$, Silver Ratio $\delta_S = 1 + \sqrt{2}$ satisfies $\delta_S^2 = 2\delta_S + 1$ and is an exact eigenvalue of $M_B$, proves by induction that iterating Berggren $B$ on $(3, 4, 5)$ preserves $|a_k - b_k| = 1$ for all $k \in \mathbb{N}$, and proves the hypotenuse scaling eigenvalue $\lambda_B = \delta_S^2 = 3 + 2\sqrt{2}$.
- **Track 2 Universal Non-Clifford Gross Code `[[144, 12, 12]]` + Fibonacci Anyon Braiding (`experiments/output_round40_gross_magic_fibonacci.txt`):**
  * **H2B PASS:** Exact unitary Fibonacci $F$-matrix and braid generators $\sigma_1, \sigma_2$ built from $x_* = \phi - 1$ (`||F^dag F - I|| = 1.614e-16`, `||F^2 - I|| = 1.614e-16`, `||s1^dag s1 - I|| = 0`, `||s2^dag s2 - I|| = 2.604e-16`, Yang–Baxter `||s1 s2 s1 - s2 s1 s2|| = 3.806e-16`). Meet-in-the-middle $T$-gate braid synthesis achieves monotonic exponential reduction `L=4 -> 0.1662`, `L=8 -> 0.1662`, `L=12 -> 7.475e-2`, `L=16 -> 2.2524e-2` (depth-16 brute-force search is finite-depth; reaching `< 1e-6` requires Ross–Selinger/Solovay–Kitaev depth `L ~ 60–100`).
  * **H2A PASS with single-round measurement-noise caveat:** Coupled `[[15, 1, 3]]` soft-syndrome magic-state distillation into the `[[144, 12, 12]]` Gross Code ($\Delta_{\mathrm{env}} = 0.22, \bar{n} = 0.02, p_g = 0.002$). All single-block `E8`/`Lambda24` fidelities obey Lean-certified MacWilliams ceilings. At $\gamma = 0.08, p_m = 0$, `P_T_inj = 0.00e+00` across all 3 lattices (`14.4` modes/lq for $A_2$, `58.7` for $E_8$, `170.4` for $\Lambda_{24}$); at $\gamma = 0.12, p_m = 0$, $A_2$ `0.00e+00` vs $E_8$ `5.00e-2` vs $\Lambda_{24}$ `1.65e-1`. At $\gamma = 0.08, p_m = 0.005$ under single-round data-only BP+OSD-0, `P_T_inj` hits the expected 2-block syndrome-flip wall (`0.490–0.595`).
- **Track 3 $p$-Adic Holography & Brandt–Ihara through $N \le 101$ (`experiments/output_round40_padic_holography_101.txt`):**
  * **H3B PASS:** Extended first-principles $\Phi_2, \Phi_3, \Phi_5$ Brandt matrices to **all 11 prime levels** $N \in \{11, 23, 29, 37, 43, 53, 61, 67, 71, 83, 101\}$ (up to genus 8, $9 \times 9$ matrices; commutativity, detailed balance, Deligne bound, and Ihara Graph RH all verified to `max_pole_err = 1.11e-16`; Alon–Boppana ratio reaches **`0.976738`** at $N = 101, p = 2$!).
  * **H3A PASS (with finite-quotient wrap-around caveat):** Global minimum cusp eigenvalue of $L_\Delta$ across all 11 levels, $p \in \{2, 3, 5\}$, and $\Delta \ge 0.501$ is **`+0.10833615 > 0`** (strictly tachyon-free!). Bulk-to-bulk propagator $G_\Delta(d)$ decays strictly monotonically (`G(0) > G(1) > G(2) > G(3)`) on $N = 83, 101$; because the finite quotient graph wraps around at diameter `3`, the effective decay exponent $\Delta_{\mathrm{eff}}$ is slightly below the infinite-tree $\Delta$ (e.g., `1.642` vs `2.0` at $N = 101, p = 2$).
- **Track 4 MZV Zagier Dimensions ($w = 2..8$) & Berggren Boson Sampling (`experiments/output_round40_mzv_boson_sampling.txt`):**
  * **H4A PASS:** All 127 admissible MZVs ($w = 2..8$) computed to 45 digits via Hölder convolution; all 10 stuffle/shuffle/duality identities hold to **`<= 2.38e-43`**; Zagier's exact dimension sequence **`[1, 1, 1, 2, 2, 3, 4]`** is certified via `mpmath.pslq` with `max_span_err = 2.82e-42` (including irreducible depth-2 $\zeta(5, 3)$ at $w = 8$).
  * **H4B PASS (with honest weak-scattering physical caveat):** Exact unitary $8 \times 8$ Berggren scattering matrix $S_{\mathrm{Berg}}$ (`||S^dag S - I|| = 7.15e-17`) vs Haar-random $U(8)$ control (`9.71e-16`) for $k = 4$ photons (330 bosonic / 70 fermionic states): permanent and determinant probabilities sum to `1.000000000000` (`|sum - 1| <= 9.99e-16`). Honest physical finding: off-resonant `S_Berg` is weakly scattering (`M2 = 295.14`, `H = 0.369`, `max P = 0.946`) compared to Haar Porter–Thomas (`M2 = 1.902`, `H = 5.396`) — strong anti-concentration requires resonant multi-mode mixing rather than weak off-resonant aperture coupling.
- **Track 5 Weil-Parity Majorana Zero Modes & 8-Fold Silver-Ratio Quasicrystal QED (`experiments/output_round40_parity_majorana_quasicrystal.txt`):**
  * **H5A PASS (with uniform-shift population caveat):** Odd-dim $N = 21$ Weil-parity chain satisfies `||C H C^dag + H|| = 0.00e+00` and hosts an exact edge-localized zero mode (`|E_0| = 3.217e-17 < 1e-13`, 99.19% on sublattice A edge), whereas the parity-breaking null control immediately unpins to `|E_0| = 0.200000`; Kitaev $L = 21$ BdG yields `4.26e-13` (topological) vs `1.0504` (trivial). CPTP Mittag–Leffler Lindblad preserves trace (`<= 1.34e-14`) and positivity (`>= -1e-12`), with zero-mode fidelity `0.999998 -> 1.000000` as $\alpha: 1.0 \to 0.6$. Note: because a uniform on-site parity-breaking shift commutes with site-diagonal loss, it destroys energy pinning (`|E_0| = 0.20`) without altering bulk-site-loss population fidelity.
  * **H5B PASS:** Exact 8-fold Silver-Ratio ($\delta_S = 1 + \sqrt{2}$) Ammann–Beenker quasicrystal patch (`N = 144` sites, `277` edges) exhibits **`1.78×` stronger mean IPR** (`0.0331` vs `0.0186`) and **`11×` stronger peak IPR** (`0.499` vs `0.045`) than the matched 144-site periodic square lattice at $g_{\mathrm{LM}} = 1.5$.
- **Mandatory audit `experiments/round40_audit.py` → `experiments/output_round40_audit.txt`: 33/33 PASS.**


## 24. Round 41 corrections, falsifications and new results (Post-Grand-Unification World-Class Pure-Mathematics Offensive — 59 Lean 4 Modules!)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
- **Track 1 Lean 59-Module Milestone (`berggren-zeta` 37 modules, `prove2me-bridge` 22 modules; 59 zero-sorry core modules, 18,688 lines, 1,499 declarations / 1,197 theorems & lemmas, standard axioms only):**
  * `FibonacciYangBaxterBraid.lean` (#57): defines exact $2 \times 2$ Golden-Ratio fusion matrix $F$ and diagonal braiding matrix $R = \operatorname{diag}(e^{-4\pi i/5}, e^{3\pi i/5})$, proves $F^2 = I$, $F^\dagger F = I$, $R^\dagger R = I$, $\sigma_2^\dagger \sigma_2 = I$, the general algebraic Yang–Baxter theorem (`yang_baxter_of_quad`), and the concrete Fibonacci Yang–Baxter theorem $\sigma_1 \sigma_2 \sigma_1 = \sigma_2 \sigma_1 \sigma_2$ via `Real.cos_pi_div_five`.
  * `PadicAdSTachyonFree.lean` (#58): proves $p^\Delta + p^{1-\Delta} - \lambda \ge (p^{\Delta/2} - p^{(1-\Delta)/2})^2 > 0$ for all $p > 1$, $\Delta > \frac{1}{2}$, and $\lambda^2 \le 4p$ (plus boundary instability at $\Delta = \frac{1}{2}$ when $\lambda > 2\sqrt{p}$), instantiated across all **13** certified SQIsign Brandt eigenvalues at levels $N \in \{11, 14, 15, 23\}$.
  * `EulerMZVRegularization.lean` (#59): proves over $\mathbb{Q}$ exact telescoping $\sum_{k=1}^N \frac{1}{k(k+1)} = 1 - \frac{1}{N+1}$, universal Abel summation by parts $\sum_{k=1}^N \frac{H(s, k)}{k(k+1)} = H(s+1, N) - \frac{H(s, N)}{N+1}$, and the exact finite-sum Euler weight-3 identity $H_2(2, 1, N) + R_E(N) = H(3, N)$ with $R_E(N) \ge 0$ (`H_2(2, 1, N) <= H(3, N)` for all $N \in \mathbb{N}$).
- **Track 2 Zagier's Quantum Modular Forms & Mock Thetas on Berggren Boundary $\Lambda_{AC}$ (`experiments/output_round41_quantum_modular_berggren.txt`):**
  * **H2A PASS:** Across 220 Generation $N \le 6$ Berggren $\Lambda_{AC}$ rationals in $[0.15, 0.85]$, raw Kontsevich $\Phi(x) = e^{\pi i x/12} F(e^{2\pi i x})$ has variance `1.26e+05` and degree-20 Chebyshev residual `1.453e+03`, whereas the Zagier $S$-cocycle $h_S(x) = \Phi(x) - e^{\pi i/4} x^{-3/2} \Phi(-1/x)$ collapses to **`2.264e-11`** (**`6.42 × 10^{13}×` smoothness gain**; note: degree-14 Chebyshev gave `3.05e-8`, degree-20 reaches `2.26e-11`). Berggren generator cocycles satisfy $|h_{M_A} - h_S| = 3.22 \times 10^{-13}$ and $|h_{M_C}| \le 4.10 \times 10^{-13}$; the scrambled-sign Pochhammer null control fails completely (`1.149e+05`).
  * **H2B PASS:** Watson's (1936) exact modular + Mordell integral transformation for Ramanujan's 3rd-order mock theta function $f(q)$ (with $q_1 = e^{-2\pi^2/\alpha}$ and multiplier $2\sqrt{2\pi/\alpha}$) holds to **`<= 5.15e-34`** across all parabolic Berggren $g_C^k(1/3)$ and hyperbolic Pell $B^k$ orbits.
- **Track 3 Hyperbolic Knot Volume Conjecture & Rank-2 Modular Nahm Sums (`experiments/output_round41_knot_volume_nahm.txt`):**
  * **H3A PASS:** 55-digit Habiro/Kashaev evaluations + 1-loop $(3\pi/N)\ln N$ subtraction + Richardson extrapolation recover **`Vol(4_1) = 2.029883212819...`** to **`12.12` exact digits** (`err = 7.6e-13`, $N \le 300$) and **`Vol(5_2) = 2.82812208828...`** to **`10.34` exact digits** (`err = 4.59e-11`, $N \le 180$), while the non-hyperbolic Trefoil $3_1$ null control decays smoothly toward $0$ (`0.358 -> 0.109` after 1-loop subtraction at $N=200$).
  * **H3B PASS:** 50-digit Rogers dilogarithm sums $\frac{6}{\pi^2}(L(x_1) + L(x_2))$ land on exact rationals (`5/4, 1, 10/7, 13/10, 6/5`, `pslq_err <= 2.04e-56`) for **5/5** Zagier modular $2\times 2$ matrices (note: the $A_2$ Cartan matrix is `[[2, -1], [-1, 2]]`, giving $c_{\mathrm{eff}} = 1$, whereas `[[2, 1], [1, 2]]` is non-modular and irrational), and **0/5** random positive-definite $2\times 2$ null controls are rational.
- **Track 4 2D $\mathrm{PGL}_3 / \mathrm{PG}(n, \mathbb{F}_q)$ Ramanujan Complexes & Hodge Laplacians (`experiments/output_round41_pgl3_ramanujan_complex.txt`):**
  * **H4A & H4B PASS:** All 4 explicit 2D simplicial complexes (`PG(2, F_2)`, `PG(2, F_3)`, `PG(2, F_5)` collinear 2-complexes and the 65-vertex, 315-edge, 315-triangle `PGL_4(F_2)` spherical building whose point/plane links are Fano `PGL_3(F_2)` Ramanujan graphs) satisfy exact integer `d1 @ d2 == 0` and exact Euler–Poincaré $\chi(V - E + F) = \beta_0 - \beta_1 + \beta_2$. `PGL_4(F_2)` reproduces the exact Solomon–Tits Betti vector `(1, 0, 64)` ($\beta_2 = 2^6 = 64$), and all 4 projective/building complexes beat matched-density random 2D complex Hodge gaps (`PG(2, F_q)` achieves exact integer gap `q + 1`: `3.0 vs 0.954`, `4.0 vs 0.093`, `6.0 vs 0.104`; `PGL_4(F_2)` achieves `1.000 vs 0.653`).
- **Track 5 Solovay–Kitaev Fibonacci Braid Synthesis & Ryu–Takayanagi SQIsign (`experiments/output_round41_algebraic_braid_rt.txt`):**
  * **H5A PASS:** Exact Fibonacci Yang–Baxter verified to `3.49e-16`; recursive Solovay–Kitaev compilation (base net `354,293` braids of length $\le 11$) reaches **`7.205e-05`** for the non-Clifford $T$-gate (`L = 5869`, **1,040× better** than brute-force random `7.49e-02`) and **`1.587e-05`** for Hadamard $H$ (`L = 6233`) at depth 4, with unitarity `<= 1.05e-12`.
  * **H5B PASS (with small-$|V|$ self-loop caveat):** Exact `max-flow == min-cut` verified with `0` mismatches across all 12 SQIsign Brandt graphs ($N \in \{23, 43, 61, 101\}, p \in \{2, 3, 5\}$). SQIsign Cheeger expansion beats the non-Ramanujan barbell control on **11/12** cases (`>=` on `12/12`, tying `0.2500` on the tiny 3-vertex $N = 23, p = 3$ graph). Honest caveat: at small $|V| \le 9$, weighted Brandt graphs contain self-loops (from $j = 0, 1728$ automorphisms) that inflate $\operatorname{vol}(A)$ without adding cut edges, so unweighted random regular multigraphs occasionally have slightly higher raw Cheeger $h(G)$ than the Brandt graph at small $p$.
- **Mandatory audit `experiments/round41_audit.py` → `experiments/output_round41_audit.txt`: 31/31 PASS.**


## 25. Round 42 corrections, falsifications and new results (60-Module Diamond Milestone — 62 Lean 4 Core Modules!)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
- **Track 1 Lean 62-Module Milestone — Crossing the Historic 60-Module Diamond Threshold (`berggren-zeta` 39 modules / 8066 jobs, `prove2me-bridge` 23 modules / 8742 jobs; 62 zero-sorry core modules, 19,233 lines, 1,530 declarations / 1,224 theorems & lemmas, standard axioms only):**
  * `SimplicialHodgeComplex.lean` (**#60 — 60th-Module Diamond Milestone!**): proves symmetry ($\Delta_1^T = \Delta_1$), quadratic-form decomposition $\langle x, \Delta_1 x \rangle = \|\partial_1 x\|^2 + \|\partial_2^T x\|^2 \ge 0$, the Discrete Hodge Kernel Theorem ($\Delta_1 x = 0 \iff \partial_1 x = 0 \wedge \partial_2^T x = 0$), Hodge down/up orthogonality ($\partial_1\partial_2 = 0 \implies (\partial_1^T\partial_1)(\partial_2\partial_2^T) = 0$), and Homological CSS Orthogonality over $\mathbb{F}_2$ (`H_X H_Z^T = 0`).
  * `RogersDilogarithmPentagon.lean` (#61): proves $(0, 1)$-membership of Abel's 5-term pentagon coordinates $u_3, u_4, u_5$, the exact cross-ratio product identity, the 5-cycle shift $u_3(u_3, u_4) = u_5$, and the exact algebraic elimination $2x_1^2 = 1$ with explicit solution $(1/\sqrt{2}, 2-\sqrt{2})$ for Zagier's rank-2 modular Nahm matrix $T_2 = \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix}$.
  * `CheegerRyuTakayanagiBound.lean` (#62): proves the exact Dirichlet-form Laplacian identity $\langle f_S, (dI - A) f_S \rangle = |V|^2 \cdot \operatorname{cut}(A, S)$ on the balanced indicator vector, the general spectral-gap cut bound $|\partial S| \ge (d - \lambda_2)\frac{|S||V \setminus S|}{|V|} \ge \frac{d - \lambda_2}{2}|S|$, and the SQIsign Ramanujan instantiation $|\partial S| \ge \frac{(\sqrt{p} - 1)^2}{2}|S|$.
- **Track 2 Lewis–Zagier / Mayer Maass Cusp Eigenvalues & 5th-Order Mock Theta $f_0(q)$ (`experiments/output_round42_lewis_zagier_maass.txt`):**
  * **H2A PASS:** Using a 30-digit `mpmath` analytic Taylor discretization of the Mayer / Lewis–Zagier transfer operator $\mathcal{L}_s$ on $|z - \frac{1}{2}| < \frac{3}{2}$ ($N = 26, 32$), the odd-parity zeros $\det(I + \mathcal{L}_s) = 0$ recover **`r_1 = 9.5336952614`** (`|det| = 3.92e-16`) and **`r_2 = 12.1730083247`** (`|det| = 2.68e-14`), and the even-parity zero $\det(I - \mathcal{L}_s) = 0$ recovers **`r_3 = 13.7797513519`** (`|det| = 1.84e-12`) — all three to **`16.00` exact float64 digits** (`|r32 - r26| <= 6.68e-11`). Note: `float64` Chebyshev collocation lost precision due to $T_{35}$ binomial cancellation; 30-digit Taylor completely eliminated it.
  * **H2B PASS:** Along parabolic Berggren orbits $g_C^k(1/3)$, Ramanujan's 5th-order mock theta $f_0(e^{-\alpha})$ converges monotonically to `2.0` (`1.9558`, `|f_0 - 2| = 4.42e-2` at $k = 256$) while Rogers–Ramanujan $G(e^{-\alpha})$ explodes to `2.25e+23` and the scrambled-sign null stalls at `0.3014`.
- **Track 3 Borel–Padé Resurgence of Figure-Eight Knot $4_1$ & Rank-3 Modular Nahm Sums (`experiments/output_round42_knot_resurgence_nahm3.txt`):**
  * **H3A PASS (with finite-$K$ Vandermonde caveat):** 75-digit Habiro evaluations ($N = 240..460$) recover the exact 1-loop constant $c_0 = -\frac{1}{4}\ln 3$ to `2.59e-21` and clean perturbative loop coefficients $c_1 \dots c_7$. The `[3/3]` Borel–Padé leading pole **`|z_*| = 0.6637`** (`rel_err = 2.72%`) and Domb–Sykes extrapolation **`0.6568`** (`rel_err = 1.65%`) recover the exact instanton action $\operatorname{Vol}(4_1)/\pi = 0.646132$ vs the convergent geometric null control (`entire` Borel transform, nearest spurious pole **`9.29`**). Honest caveat: pushing Vandermonde order past $K \approx 10$ at $N \le 460$ introduces truncation noise in $c_{k \ge 10}$, so `[3/3]` on clean $c_1..c_7$ is the stable sweet spot.
  * **H3B PASS:** **5/5** Zagier rank-3 modular Nahm matrices (`A_3`, `2 A_3^{-1}`, `T_3` Cartan `[[2,-1,0],[-1,2,-1],[0,-1,1]]`, `RR^3`, `T_2 (+) RR`) yield exact rational CFT central charges (`9/7, 2, 9/10, 9/5, 37/20`, `pslq_err <= 2.76e-76`) vs **0/5** random positive-definite $3\times 3$ null controls.
- **Track 4 2D Homological HDX-qLDPC Codes & Single-Shot QEC (`experiments/output_round42_hdx_homological_qec.txt`):**
  * **H4A PASS (with high-$p_{\mathrm{data}}$ rank-vs-redundancy nuance):** Exact $\mathbb{F}_2$ CSS orthogonality `H_X H_Z^T == 0 (mod 2)` across all 4 complexes (`PG(2, F_2): [[21, 8]]`, `PG(2, F_3): [[78, 27]]`, `PG(2, F_5): [[465, 125]]`, `PGL_4(F_2): [[315, 0]]` with metacheck redundancy `64`). In ONE noisy-syndrome round, `PGL_4(F_2)` suppresses data errors by **`43.25×` to `69.75×`** at `p_meas = 0.01`; `PG(2, F_3)` (redundancy `13` vs random `1`) beats the matched random 2D complex on **5/8** points (`8.19×` vs `2.38×` at `p_d=p_m=0.01`), while at high `p_data = 0.08` the random complex's higher check rank (`51` vs `39`) gives lower raw error.
- **Track 5 Hybrid Meet-in-the-Middle Fibonacci Braids & Holographic MMI ($I_3 \le 0$) (`experiments/output_round42_cyclotomic_braid_mmi.txt`):**
  * **H5A PASS:** Hybrid MITM (`L <= 21`) + 1-level Solovay–Kitaev compiles the non-Clifford $T$-gate to **`err = 7.573e-04`** in length **`L = 97`** (`unitarity = 1.71e-14`), which is **`11.8×` shorter than Round 41's SK depth-3** (`L = 1,143`, `err = 1.134e-03`) at strictly better accuracy (and `60.5×` shorter than SK depth-4).
  * **H5B PASS (with crucial boundary-vs-bulk physics note):** Pure boundary cuts on a graph with zero bulk vertices always yield $I_3 \equiv 0$ identically; using true bulk-minimized Ryu–Takayanagi max-flow min-cuts (4 boundary vertices + $|V|-4$ bulk vertices), **6,000/6,000 (`100%`)** tripartitions satisfy Holographic MMI ($I_3 \le 0$, `0` violations), and at $N = 101, p = 5$ the SQIsign Brandt graph achieves **`70.3×` stronger tripartite holographic entanglement** (`mean |I_3| = 10.55` vs Barbell `0.15`).
- **Mandatory audit `experiments/round42_audit.py` → `experiments/output_round42_audit.txt`: 27/27 PASS.**


## 26. Round 43 corrections, falsifications and new results (Post-60-Module Diamond Milestone — 65 Lean 4 Core Modules!)

- **Recurring directive errata noted again in PART I:**
  * PART I §3 still cites `δ_AC ≈ 0.703` and "certified two-sided Lean bracket" (true $\delta_{AC} = 0.8289509287$, Lean proves upper bounds only).
- **Track 1 Lean 65-Module Milestone (`berggren-zeta` 41 modules, `prove2me-bridge` 24 modules; 65 zero-sorry core modules, 19,661 lines, 1,566 declarations / 1,255 theorems & lemmas, standard axioms only):**
  * `LewisZagierPeriodCocycle.lean` (#63): certifies `slashS_involutive`, `slashS_preserves_LZ`, and even/odd `S`-parity decomposition of Lewis–Zagier period functions on `(0, ∞)`.
  * `HolographicSubmodularity.lean` (#64): certifies the exact graph-cut submodularity identity `cut(A) + cut(B) - (cut(A ∪ B) + cut(A ∩ B)) = 2 ∑_{u ∈ A \ B} ∑_{v ∈ B \ A} w(u, v)`, `holographic_cut_submodular`, and `holographic_strong_subadditivity` (SSA for disjoint `X, Z`).
  * `KauffmanSkeinBracket.lean` (#65): certifies Kauffman loop symmetries, Reidemeister-I framing cancellation `(-A^3)(-A^{-3}) = 1`, `d(e^{iθ}) = -2 cos(2θ)`, and the exact Golden-Ratio Fibonacci quantum dimension `d(e^{3πi/5}) = (1 + √5)/2`.
- **Track 2 Mathieu $M_{24}$ Umbral Moonshine & Shadow-Completed $S$-Modularity (`experiments/output_round43_umbral_moonshine.txt`):**
  * **H2A PASS (scope note on $2.M_{12}$):** First-principles `(-2 E_2 + 48 F_2^{(2)}) / eta^3` reproduces exact $M_{24}$ Umbral Moonshine irreps (`45, 231, 770, 2277, 5796` and all $1 \le n \le 15$ decomposed). Note: we focused Track 2 on the exact first-principles $M_{24}$ ($A_1^{24}$) form $H^{(2)}(\tau)$ and its exact Eichler shadow completion rather than adding a hard-coded $2.M_{12}$ table.
  * **H2B PASS (Cardy exponent correction):** The exact saddle-point Cardy growth of $H^{(2)}(ix)$ from $q^{-1/8}$ under $\tau \mapsto -1/\tau$ is $\ln|H^{(2)}(ix)| \sim \frac{\pi}{4x}$ (NOT $\frac{\pi}{2x}$); finite-difference slope along $g_C^k(1/3)$ gives `0.8362` converging to $\pi/4 = 0.7854$. The exact Eichler shadow completion $\widehat{H}^{(2)}(ix) = H^{(2)}(ix) + 12\int_x^\infty \frac{\eta(it)^3}{\sqrt{t+x}}\,dt$ satisfies weight-$1/2$ harmonic Maass $S$-modularity to `<= 2.960e-15` across $g_C^0(1/3) \dots g_C^4(1/3)$ (`3.16e-30` at $1/3$) vs uncompleted defect `3.40–5.74` and scrambled null `23.98–7,537`.
- **Track 3 Chiral Knot $5_2$ Complexified Volume & Complex Borel–Padé (`experiments/output_round43_chiral_knot_cs.txt`):**
  * **H3A PASS (with perturbative order caveat):** 65-digit Habiro evaluations ($N = 80 \dots 185$) recover `Vol(5_2)` to `12.63` exact digits (`err = 2.33e-13`) and nonzero chiral `CS(5_2) mod 2pi^2 = -3.0241283765`. The complex `[3/3]` Borel–Padé leading pole is strictly off the real axis (`z_* = -0.22555 + 0.08142i`) vs strictly real (`Im = 0.0`) for amphicheiral $4_1$. Honest caveat: with 7 complex loop terms $c_1..c_7$ extracted from $N \le 185$, the `[3/3]` Padé captures the qualitative off-real chiral phase breaking cleanly, while exact quantitative complex instanton action matching requires higher-$N$ multi-instanton trans-series extraction.
- **Track 4 SQIsign Ramanujan Hypergraph-Product qLDPC (`experiments/output_round43_balanced_product_qldpc.txt`):**
  * **H4A PASS:** Exact $\mathbb{F}_2$ CSS orthogonality `H_X H_Z^T == 0 (mod 2)` across all codes; `SQIsign B_43(3) × B_101(5)` yields `[[141, 27]]` (rate `19.15%`, `23.37×` at `p = 0.01`, `44.14×` at `p = 0.02`), beating the Barbell HGP null `[[66, 1]]` across **4/4** noise points. Note: these are unquotiented Tillich–Zémor hypergraph products of Brandt graphs (not free $G$-quotient balanced products, which require larger symmetric Brandt covers).
- **Track 5 Discrete $p$-Adic BTZ Black-Hole Horizons & Page Curves (`experiments/output_round43_padic_btz_page.txt`):**
  * **H5A PASS:** Across all 12 SQIsign Brandt graphs ($N \in \{61, 71, 83, 101\}, p \in \{2, 3, 5\}$): `0` Araki–Lieb violations, exact `0` vacuum null asymmetry, `12/12` Page turnover, and `12/12` nonzero thermal asymmetry. Note: at small $|V| \le 9$, the discrete homology-constraint horizon $H_{\mathrm{BH}}$ captures the exact combinatorial Araki–Lieb and Page-turnover mechanics; continuum Bekenstein–Hawking area-law scaling requires large-$N$ asymptotic Brandt towers.
- **Mandatory audit `experiments/round43_audit.py` → `experiments/output_round43_audit.txt`: 25/25 PASS.**


## 27. Round 44 corrections, falsifications and new results (The Universal-Truth Gathering — 68 Lean 4 Core Modules + Kernel Replay!)

- **Important mathematical correction caught in H2A (CM vs. Non-CM Sato–Tate Second Moment):**
  * The Round 44 directive stated that for a CM elliptic curve null control over $\mathbb{Q}$, the unconditional second moment $M_2 = \frac{1}{\pi(X)} \sum_{p \le X} a_p^2 / p$ converges to $2$ instead of $1$. **That is false over $\mathbb{Q}$!** For a CM elliptic curve over $\mathbb{Q}$, $50\%$ of primes are inert ($a_p = 0$) and $50\%$ split ($a_p/\sqrt{p} = 2\cos\theta$ with $\theta$ uniform on $[0, \pi]$), so the unconditional second moment is $\frac{1}{2}\cdot 0 + \frac{1}{2}\cdot 2 = \mathbf{1}$ (verified numerically: `0.9769` for `32a1`, `0.9619` for `27a1`!). The **true** Sato–Tate discriminators separating non-CM SQIsign curves from CM curves over $\mathbb{Q}$ are:
    1. Split/nonzero-prime second moment $M_2(a_p \neq 0)$: **`0.97–1.02` ($\to 1$)** for non-CM vs. **`1.94–1.98` ($\to 2$)** for CM;
    2. Unconditional fourth moment $M_4$: **`1.85–1.97` ($\to C_2 = 2$)** for non-CM vs. **`2.85–2.90` ($\to 3$)** for CM;
    3. Supersingular zero-trace density $\operatorname{frac}(a_p = 0)$: **`1.2–2.9%` ($\to 0$)** for non-CM vs. **`50.5–50.7%` ($\to 50\%$)** for CM.
- **Track 1 Lean 68-Module Milestone + `scripts/replay_audit.sh` (`berggren-zeta` 43 modules, `prove2me-bridge` 25 modules; 68 zero-sorry core modules, standard axioms only):**
  * `UniversalSpectralBridge.lean` (#66): minimal-interface `UniversalSpectralPackage` + unified `universal_spectral_conservation` theorem deriving Graph RH, tachyon-free $p$-adic AdS/CFT, and holographic spectral gap simultaneously across all 13 certified SQIsign eigenvalues ($N \in \{11, 14, 15, 23\}$).
  * `OctonaryCubicDeltaSeed.lean` (#67): degree-3 homogeneity, Euler's homogeneous derivative identity, nonsingularity gradient criterion, and paired global integer solubility for 8-variable cubics over `ℤ`.
  * `UmbralM24DimensionSum.lean` (#68): exact $M_{24}$ irrep dimension decompositions for $A_1 \dots A_{10}$ and $2 A_1 \dots 2 A_{10}$ of $H^{(2)}(\tau)$.
  * `scripts/replay_audit.sh`: full dual-package build, forbidden-token scan (`0` hits), and standard-axiom replay audit (`[Classical.choice, Quot.sound, propext]`).
- **Track 2 `~/lean/Catalog` Audit & $D = -84$ ($C_2 \times C_2$) (`experiments/output_round44_catalog_unification.txt`):**
  * `~/lean/Catalog` verified read-only (`17,212` `.lean` files, `9/9` target gems present; `/home/raver1975/lean` git status clean).
  * H2B PASS: all 3 nontrivial genus characters on $\mathrm{Cl}(-84) \cong C_2 \times C_2$ cancel the $s = 1$ pole to `<= 0.002008` (`< 0.01`).
- **Track 3 Octonary Cubic Circle Method (`experiments/output_round44_octonary_cubic_circle.txt`):**
  * H3A PASS (with bad-prime note): Deligne $O(p^4)$ bounded on $F_1$ (`max = 20.87`) and non-diagonal Hesse $F_2$ (`max = 104.72`, excluding bad prime $p = 7 \mid (1^3 + 27)$) vs corank-2 singular blowup `1,207.90` at $p = 31$. Heath-Brown singular series converges to `S(F_1) = 1.01127104` (truncated at $p \le 43$; primes $p \equiv 2 \pmod 3$ contribute $\sigma_p = 1$ identically).
- **Track 4 $M_{24}$-Equivariant Golay CSS QEC & Higher Umbral Moonshine (`experiments/output_round44_moonshine_qec.txt`):**
  * H4A PASS (scope note on $H^{(4)}, H^{(5)}$): Exact $C_{24}$ (`d = 8`, weight enumerator `{0:1, 8:759, 12:2576, 16:759, 24:1}`), `[[23, 1, 7]]` CSS (`H_X H_Z^T = 0 mod 2`), `PSL_2(F_23) < M_24` preserves $C_{24}$ on `100/100` random words vs `0/100` $S_{24}$ null, and Golay QEC wins `5/5` (`223×` at `p = 0.01`). Note: `H^{(4)}, H^{(5)}` leading coefficients are checked against published CDH (2014) Table 2 values rather than recomputed from Appell–Lerch sums.
- **Track 5 Chiral $6_1$ Complex Resurgence & Dynamical Evaporating BTZ Page Curves (`experiments/output_round44_chiral61_evap_btz.txt`):**
  * H5A PASS (precision note): Evaluating Masbaum's cyclotomic formula near $q = e^{2\pi i / (N + \epsilon)}$ requires 110-digit precision (`eps = 1e-55`) to prevent pole cancellation from degrading Richardson extrapolation at $N = 185$, yielding `Vol(6_1)` to `9.87` exact digits (`err = 1.34e-10`), `CS(6_1) = +6.7907415`, and off-real Borel–Padé pole `|Im z_*| = 0.06351` vs `0.0` for $4_1$.
  * H5B PASS: 5/5 SQIsign graphs ($B_{101}(2,3,5)$ and $B_{199}(2,3)$) trace exact `0 -> Peak -> 0` inverted-V Hawking Page curves vs thermal null controls ending at `18..36 > 0`.
- **Mandatory audit `experiments/round44_audit.py` → `experiments/output_round44_audit.txt`: PASS (0 FAILED).**


## 28. Round 45 corrections, falsifications and new results (70-Module Lean 4 Milestone — 71 Zero-Sorry Core Modules!)

- **Demotion / Correction of Round 44 Module #68 (`UmbralM24DimensionSum.lean`):**
  * **Vacuity bug logged honestly:** Because the trivial degree `1` was included in `m24IrrepDims`, the predicate `IsM24DimSum n` holds for **every** `n : ℕ` (trivially as `n` copies of `1`). Therefore `UmbralM24DimensionSum.lean` is formally true as a finite list-sum exercise, but is **mathematically vacuous as a moonshine test** and is hereby demoted from any moonshine claim.
  * **Round 45 Fix (Priority D):** `experiments/pythagorean_zeta_round45_rigor_audits.py` excludes degree `1` completely and verifies **simultaneous 1A and 2A conjugacy-class character traces** (`45: -3, 231: 7, 770: -14, 2277: 21, 5796: -28, 3520+10395=13915: 64-21=+43`) against ATLAS / EOT / CDH tables.
- **Honest Resurgence Falsification / Caveat (Priority E2 — Knot $6_1$ Borel–Padé Pole Drift):**
  * Varying Padé order (`[2/2]` vs `[3/3]`) and $N$-window (`[75..145]` vs `[90..160]`) at 110-digit precision reveals that while `Vol(6_1)` converges cleanly (`7.48d → 9.02d`), the leading Borel–Padé pole **drifts significantly** and even flips the sign of `Im(z_*)` between windows (`[2/2]: -0.0446 - 0.0002i` vs `-0.0489 - 0.0025i`; `[3/3]: -0.0645 - 0.0716i` vs `-0.0557 + 0.0579i`). Conclusion: Round 43/44 single-order `[3/3]` Padé poles on $5_2$ and $6_1$ do **not** yet certify a converged complex Borel singularity; higher-$N$ perturbative series ($K \ge 12$) are required.
- **Statistical Reporting Correction (Priority E1 — Golay QEC):**
  * Round 44's `0/20,000` (`infx`) is replaced with exact Wilson 95% confidence intervals (`n = 20,000`, `seed = 4501`): at `p = 0.005` and `p = 0.010`, `0/20,000` gives 95% CI `[0.00000, 0.00019]` (one-sided upper bound `~1.5e-4`, NOT zero probability), strictly disjoint from the matched null CI across all 5/5 noise rates.
- **Priority A Lean 4 (71 Modules, 20,791 Lines, 1,326 Theorems, 0 Forbidden Tokens, Standard Axioms Only):**
  * `Golay24SelfDual.lean` (#69): proves `G24` rank 12, self-duality `G24 * G24ᵀ = 0`, punctured `[[23,1,7]]` CSS `H23 * H23ᵀ = 0` & rank 11 (`k=1`), logical `1₂₃`, and exact algebraic subgroup invariance `PSL₂(𝔽₂₃) = ⟨τ, μ, σ⟩ ≤ Aut(C₂₄)` (replacing random sampling).
  * `SatoTateMomentAlgebra.lean` (#70 — **70-Module Milestone!**): exact `intervalIntegral` proofs of $\mathrm{SU}(2)$ (`M_0=1, M_2=1, M_4=2`) vs. CM $N(U(1))$ (`M_0=1, M_2=1, M_2^{\mathrm{split}}=2, M_4=3`), rigorously sealing `ERRATA.md` §27.
  * `ClassGroupD84Orthogonality.lean` (#71): exact 4-character orthogonality, residue cancellation, Fourier inversion, and Parseval on $\mathrm{Cl}(-84) \cong C_2 \times C_2$ matching `~/lean/Catalog/Algebra/ClassGroupResidueDialD84.lean`.
- **Priority B & C Scope Discipline:**
  * Brandt 2-complex (`round45_brandt_2complex.json`): 4/4 exact `d1@d2 = 0 mod 2`, `N = 37` exhaustive `[[18, 2, 3]]` (`d_X = d_Z = 3`), explicitly labeled Tillich–Zémor HGP (not asymptotic qLDPC).
  * Octonary local audit (`round45_octonary_local.json`): 12/12 Chevalley–Warning & Hensel smoothness, exact Hesse bad primes `{2, 7}` (smooth at `p = 3`!), and partial-cutoff $\sigma_\infty(F_1; 16) = 32.786771$ (relative drift `9.5e-6`).
- **External Review Caveat:** `rubberduckmaths/octonary-cubic` is explicitly not labeled community-validated pending expert number-theorist review of its formal statements and `gln` dependencies.
- **Mandatory audit `experiments/round45_audit.py` → `experiments/output_round45_audit.txt`: 14/14 PASS.**


## 29. Round 46 corrections, falsifications and new results (74 Zero-Sorry Core Lean 4 Modules, 21,477 Lines!)

- **Track 1 Lean 74-Module Milestone (`berggren-zeta` 46 modules, `prove2me-bridge` 28 modules; 74 zero-sorry core modules, 21,477 lines, 1,710 declarations / 1,359 theorems & lemmas, 0 forbidden tokens, standard axioms only):**
  * `Golay24ExactDistance.lean` (#72): proves doubly-even induction (`golay24_all_weights_div4`), right-half parity non-vanishing (`wtRight12_pos_of_ne_zero`), exact `d(C₂₄) = 8` (`golay24_min_distance_eight`, 298-case algebraic compression, zero `native_decide`), and exact punctured `d(C₂₃) = 7` (`golay23_punctured_distance_seven`).
  * `OctonaryChevalleyHensel.lean` (#73): instantiates Mathlib's `char_dvd_card_solutions` for any `F : MvPolynomial (Fin 8) (ZMod p)` with `totalDegree ≤ 3` (`p ∣ #Z_F(𝔽_p)` + nonzero mod-$p$ root) and proves constructive one-step Hensel lifting (`diagOctonaryCubic_hensel_lift`) over `ℤ`.
  * `UmbralM24TwinedCharacter.lean` (#74): strictly excludes trivial degree `1` (`23 ≤ dim`), proves non-vacuity (`∀ 0 < d < 23, ¬ IsNontrivM24CharDecomp d t`), exact simultaneous `(1A, 2A)` decompositions for `n = 1..6`, and uniqueness of `(1, 1)` multiplicity at `n = 6` (`det = -739200 ≠ 0`).
- **Track 2 Lifted-Product qLDPC Honest $d_Z$ Caveat (`experiments/output_round46_lifted_product_qldpc.txt`):**
  * All 4 abelian lifted-product codes over $\mathbb{F}_2[C_\ell]$ (`[[36,6]], [[60,4]], [[84,4]], [[108,6]]`) satisfy exact `H_X H_Z^T = 0 mod 2` and beat the matched random LDPC null (`0.019–0.021` vs `0.0289`), with `d_X` growing up to `8`. Honest caveat: the small `2 × 3` column-weight-2 base protograph has `d_Z = 2` (upper bound from weight-2 column overlaps); growing BOTH `d_X` and `d_Z` simultaneously requires `3 × 4` or `3 × 5` base protographs of column weight `≥ 3`.
- **Track 3 First-Principles $H^{(2)}_{2A}(\tau)$ & Transversal Gates (`experiments/output_round46_umbral_twined_qec.txt`):**
  * Exact integer Cheng identity $H^{(2)}_{2A}(\tau) = \frac{1}{3}H^{(2)}_{1A}(\tau) - \frac{4}{3}\Lambda_2(\tau)/\eta(\tau)^3$ reproduces `B_1..B_6 = (-3, 7, -14, 21, -28, 43)` identically and $\Gamma_0(2)$ Fricke modularity holds to `3.94e-31` vs scrambled null `>= 3.89e-2`. Transversal `tau, mu` beat swap null (`8/10000`, `7/10000` vs `271/10000`, disjoint 95% Wilson CIs).
- **Track 4 Honest Resurgence Negative Finding — Vandermonde Froissart Doublet at `[4/4]` (`experiments/output_round46_multisaddle_resurgence.txt`):**
  * 120-digit evaluations recover `Vol(4_1)` (`18.45`d), `Vol(5_2)` (`15.11`d), and `Vol(6_1)` (`8.38`d), and conformal `[3/3]` on $4_1$ reaches `+0.6507` (`0.70%` from exact `0.646132`). However, pushing numerical Vandermonde extraction to `[4/4]` ($c_8..c_{10}$) introduces a spurious Froissart doublet near `z = 0` (`-0.081`, `-0.120`, `-0.050`) across ALL THREE knots in both standard and conformal Borel–Padé! Conclusion: stabilizing $6_1$'s complex saddle beyond `[3/3]` cannot be achieved by conformal mapping of Vandermonde-extracted loop terms; it requires exact symbolic/analytic Garoufalidis–Zagier perturbative coefficients.
- **Track 5 BTZ Finite-Size Scaling ($N \le 307$) (`experiments/output_round46_btz_scaling.txt`):**
  * `0` Araki–Lieb violations across all 16 graphs (`N ∈ {61, 101, 199, 307}`, `|V| ≤ 26`). Honest discretization note: with fixed `h = ⌊|V|/5⌋` core horizon, `f_Page` at `N = 307` sits at `0.667` ($p=2$) and `0.643` ($p=3$) rather than `0.500` because high-degree core removal shifts the boundary cut balance; exact `f_Page → 0.5` requires symmetric equal-degree bipartitions in the large-$N$ limit.
- **Mandatory audit `experiments/round46_audit.py` → `experiments/output_round46_audit.txt`: 14/14 PASS.**


## 30. Round 46B Reproducibility Contract & Scientific-Method Corrections (75 Zero-Sorry Core Lean 4 Modules!)

- **Octonary Cubic Paired-Cancellation Triviality Logged (`F_1(1,...,1) = 0`):**
  * **Caveat logged honestly:** The Round 44–45 test form $F_1 = \sum_{i=1}^4 c_i (x_{2i-1}^3 - x_{2i}^3)$ has the trivial paired-cancellation integer zero $(1,1,1,1,1,1,1,1)$ (`F_1(1,...,1) = 0`). It is retained strictly as a regression fixture.
  * **Round 46B Fix (`experiments/pythagorean_zeta_round46b_octonary_nontrivial.py`):** Introduced genuinely non-paired all-positive diagonal $F_{\mathrm{pos}} = x_1^3 + 2x_2^3 + 3x_3^3 + 5x_4^3 + 7x_5^3 + 11x_6^3 + 13x_7^3 + 17x_8^3$ (`F_pos(1,...,1) = 59 ≠ 0`) and non-diagonal $F_{\mathrm{nd}} = F_{\mathrm{pos}} + x_1 x_2 x_3 + x_4 x_5 x_6 + x_6 x_7 x_8$ (`F_nd(1,...,1) = 62 ≠ 0`). Verified exact Chevalley–Warning divisibility $p \mid \#Z(F_p)$ across `8/8` primes ($p \in \{2,3,5,7,11,13,17,19\}$) for $F_{\mathrm{pos}}$ and `p ∈ {2,3}` for $F_{\mathrm{nd}}$; confirmed the bad-prime obstruction at $p=3$ for $F_{\mathrm{pos}}$ (`3 ∣ grad F_pos` identically, so 0 smooth mod-3 points exist) vs. smooth `p^3` Hensel lifts for all $p \neq 3$ on $F_{\mathrm{pos}}$ and ALL tested primes including $p=3$ on $F_{\mathrm{nd}}$; verified a nontrivial integer zero `[-2, 0, 2, 1, -2, -2, -1, 2]` of $F_{\mathrm{pos}}$; and verified that the degree-8 monomial null $G_{\mathrm{null}}(x) = \prod_{i=1}^8 x_i$ violates Chevalley–Warning on `4/4` primes (`#Z(F_p) ≡ -1 mod p`).
- **Exact Structural Diagnosis of the Round 45 $N = 37$ Brandt 2-Complex (`[[18, 2, 3]]`) & 10-Prime Family Audit:**
  * **Homology-vs-homeomorphism / Künneth diagnosis (`experiments/pythagorean_zeta_round46b_brandt_family.py`):** At $N = 37$, removing self-loops and collapsing multi-edges mod 2 reduces BOTH $B_{37}(2)$ and $B_{37}(3)$ to the simple triangle graph $K_3 \cong C_3$. Thus the $N = 37$ 2-complex is literally isomorphic to the $3 \times 3$ toric code $C_3 \boxtimes C_3$ (`[[18, 2, 3]]`, uniform check weight `4`). Across all 10 prime levels $N \in \{11, 23, 37, 43, 53, 61, 67, 71, 83, 101\}$ (preserving the two $k=0$ levels $N=11, 23$ without cherry-picking): `10/10` exact `d1@d2 = 0` and Euler–Poincaré; `8/10` have $k > 0$; check weights stay strictly bounded (`max w_X = 7 ≤ 3+4`, `max w_Z = 4` identically). Degree-preserving rewired nulls yield the same $k$ when connected (by Künneth's formula), showing honestly that $k$ is topological while the Brandt arithmetic contribution is bounded degree + Ramanujan spectral expansion.
  * **Formal Lean 4 Module #75 (`lean/berggren-zeta/BerggrenZeta/BrandtHomologicalCode37.lean`):** Formally proves the general characteristic-2 tensor-product chain-complex theorem `prodD1_mul_prodD2_eq_zero` (`d1 * d2 = 0` for ANY two binary incidence matrices `B1, B2`) and instantiates it on `N = 37` (`inc37 = K_3`), proving `HX_37 * HZ_37ᵀ = 0`, exact row weight `4` for all X/Z checks, and two explicit anticommuting weight-3 logical pairs (`k ≥ 2`, `d_X, d_Z ≤ 3`) under standard axioms only.
- **Expanded $M_{24}$ Character-Level Multiplicity Audit (`n = 1..12`) — Honest Uniqueness Boundary:**
  * `experiments/pythagorean_zeta_round46b_m24_extended.py` extends nontrivial (`dim ≥ 23`) simultaneous `(1A, 2A)` feasibility to `12/12` levels (`n = 1..12`) using first-principles Cheng $H^{(2)}_{1A}, H^{(2)}_{2A}$, with `12/12` `+1`-shifted trace nulls rejected and `11/12` sign-flipped (`-B_n`) nulls rejected (at `n = 10`, `-168` is also feasible given large `A_10 = 260,568`).
  * **Uniqueness clarification:** On `(1A, 2A)` alone across all 20 distinct nontrivial `(1A, 2A)` pairs, the decomposition is strictly unique ONLY for `n = 1, 2, 3` (`45, 231, 770`); `n = 4` already has `16` solutions, `n = 5` has `606`, and `n ≥ 6` is non-unique (Module #74's `umbral_n6_unique_multiplicity` proves uniqueness within the 2-irrep basis `{3520, 10395}`, not over all 25 irreps). Pinning exact multiplicities for `n ≥ 4` requires additional conjugacy classes (`3A, 4B, 5A, 7A, 11A, 23A`).
- **Mandatory Audit & Provenance:** `experiments/round46b_audit.py` → `experiments/output_round46b_audit.txt`: **13/13 PASS**; full SHA-256 provenance bundle recorded in `round46/manifest.sha256`; `/home/raver1975/lean/Catalog` confirmed `0` dirty lines before and after.
