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
