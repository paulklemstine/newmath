# Round 29 — summary: complex Ruelle atlas, \(D=71\), \(S_{24}\) in 8D, uint24 codec, lossy acoustics, Prove2me bridge

**Date:** 2026-12-31. **Work:** six Round-29 track/audit agents plus three Prove2me agents;
all outputs under `~/newmath/`; `~/lean` untouched (clean `git status`). Saved directive:
`round29/directive.md`. Mandatory audit: `experiments/round29_audit.py` →
`output_round29_audit.txt`: **58/58 checks pass**.

## 0. Headline box

1. **Baseline audit (`baseline-audit.md`, 148 pass / 1 fail):**
   - Only arithmetic failure: directive `Z_T(2)=0.05684015`; correct
     \(Z_{\mathcal T}(2)=6G/\pi^2-\frac12=0.056840309066\ldots\).
   - **False/misleading directive claims corrected:** \(D=5\) difference is **not entire**
     (it is \(2L(s,\chi_{-4})L(s,\chi_5)/[(1-2^{-s})(1+5^{-s})\zeta(2s)]\), finite at
     \(s=1\) with value `0.6850171051`); `TwinForestD5.lean` is finite \(\mathbb Z/2\)
     algebra only. \(\delta_{AC}=0.8289509287\pm2e-9\), **not `0.703`**; no two-sided
     Lean bracket — `ParabolicSubmonoid.lean` proves only `Summable height^{-(19/20)}`,
     i.e. upper bound \(\delta_{AC}\le19/20\). Tunnell parity in directive reversed:
     correct \(2A=B\) (odd), \(2C=D\) (even), counterexamples \(n=27,34\).
     Directive 3D \(C_8^{(3)}\) polynomial is nonstandard/nonharmonic; corrected
     \(C_8=11520t^8-16128t^6+6720t^4-840t^2+15\).
   - Confirmed: \(D=23\) (`ηη23`), \(D=31\) (`31.1.b.a`, not `ηη31`), \(D=47\) forms and
     golden-ratio weights \(1+(\phi-1)-\phi=0\); induced maps/derivatives/sharps; Selberg
     even/odd length formulas; True \(E_8\) shell sum `103680` and higher harmonics.
   - All 14 Part-I Lean modules exist with no `sorry/admit/native_decide/axiom`; build
     exit 0 (8041 jobs) and standard axioms only at audit time.
2. **Track 1 Lean (`lean-track1.md`):**
   - `BerggrenZeta/InducedJumpMap.lean` (357 lines): proves
     \(N_A^2=N_C^2=0\), \(M_A^k=I+kN_A\), \(M_C^k=I+kN_C\) for all \(k:\mathbb N\),
     entrywise \(M_A^p\equiv M_C^p\equiv I\pmod p\) for all \(p:\mathbb N\), exact
     derivatives of \(g_A^{(k)},g_C^{(k)}\), bounds \(9/25\), \(1/4\) (sharp at \(k=1\)),
     interval invariance \(g_A^{(k)}([0,1/3])\subset[1/2,1]\),
     \(g_C^{(k)}([1/2,1])\subset[0,1/3]\).
   - `BerggrenZeta/E8HarmonicTower.lean` (586 lines): proves the Gegenbauer coefficient
     recurrence (both forms) and the general-\(k\) Laplacian theorem
     `laplacianPoly_Zpoly (k : ℕ) (u : V) (hu : ∑ i : Fin 8, u i ^ 2 = 1) :
     laplacianPoly (Zpoly k u) = 0`, plus \(k=12\) shell witness
     `shellSum12_eq : shellSum12 R v = 1053696` and `e8_shell_P12_ne_zero`.
     Multiplicities `(2,112,126)` confirmed as grouped \(|r\cdot v|\) counts.
   - Build exit 0 (8043 jobs); `check_axioms` exit 0, 79 declarations standard axioms only;
     no forbidden tokens.
3. **Track 2 complex Pollicott–Ruelle atlas (`track2-complex-ruelle.md`,
   `experiments/round29_resonance_table.json`):**
   - \(\delta_{AC}=0.828950928653832\) at \(N=24,32,40\) (agreement `2.22e-16`).
   - Reimplemented/verified induced operator; \(p\)-periodic tails agree with \(p=1\)
     grouping to `4.07e-14`; irreps for \(p=5,7,11,13\) verified.
   - Confirmed Round-27/28 correction: for \(p=7\) the earlier real crossing was
     \(|\lambda|=1\), not \(\det(I-L)=0\); true leading zero `0.5946360582`.
   - **H2A:** 24 nonleading zeros in \(\operatorname{Re}\in[0.25,0.72]\),
     \(\operatorname{Im}\in[0,30]\); all \(|\Delta s_{32\to40}|\le1.48\times10^{-7}\),
     none discarded. Strict `<1e-8` across all three \(N\) holds for only **10/24**;
     \(N=24\) fails at high \(\operatorname{Im}\) (up to `2.21e-4`), \(N=32\to40\) reaches
     `1.48e-7`. Rightmost nonleading zero `0.473439862+12.138059582i`; window-limited
     essential gap
     \[
     \Delta_{\rm ess}=\delta_{AC}-0.473439862=0.355511067,
     \]
     no nonleading root found with \(\operatorname{Re}>0.5\); below \(\operatorname{Re}=1/2\)
     zeros are of the meromorphic continuation and need zeta-renormalization to be called
     trace-class resonances.
   - **H2B:** principal series (dim \(p+1\)) dominates for every tested prime:
     \(p=5\): `0.626844041+0.071497204i`, \(\Delta=0.202106887\);
     \(p=7\): `0.594636058`, \(\Delta=0.234314870\);
     \(p=11\): `0.593204235+0.024955721i`, \(\Delta=0.235746694\);
     \(p=13\): `0.605303264+0.040592763i`, \(\Delta=0.223647665\).
     Hence \(\Delta_p\in[0.202107,0.235747]\), bounded away from 0
     numerically; uniform positivity in \(p\) is **not proved**. BGS is the wrong
     citation: \(\langle A,C\rangle=\Gamma_\theta\) is an index-3 lattice containing
     \(\Gamma(2)\), not thin.
4. **Track 3 \(S_{24}\) and \(D=-71\) (`track3-e8-s24-d71.md`):**
   - **H3A confirmed:** Shell-1 and Shell-2 degree-20 zonal harmonics give independent
     \(W(E_8)\)-invariant harmonics with
     \[
     \det\begin{pmatrix}c_1(1)&c_1(2)\\c_2(1)&c_2(2)\end{pmatrix}
     =18788413914270840913920000\ne0,
     \]
     spanning \(S_{24}\) and isolating \(f_{24}^\pm\) with \(a_2=540\pm12\sqrt{144169}\);
     exact shell sums checked for \(n\le10\).
   - **H3B confirmed:** discriminant \(-71\), \(h=7\), class group \(C_7\), Hilbert class
     field Galois group \(D_7\). Four norm-distinct Epstein classes weighted by
     \(2\cos(2\pi jk/7)\) cancel the \(s=1\) residue and span
     \(S_1(\Gamma_0(71),\chi_{-71})\), matching the single LMFDB orbit **71.1.b.a**
     (dimension 3, field `3.3.49.1`), zero mismatches through \(n=2000\). Hecke
     multiplicativity and \(a(p^2)=a(p)^2-\chi_{-71}(p)\): zero violations (including all
     primes \(p\le500\)). PARI `mfcoef(f,1)` anomaly worked around via `mfcoefs`.
5. **Track 4 uint24 codec and hybrid codebook (`track4-turyn-hessian.md`):**
   - **H4A PASS:** deterministic rank/unrank over four Golay-coordinate shell-3 classes,
     only **85,900 bytes** of tables vs 402.55 MB int8 coordinates. Exhaustive check over
     all **16,773,120** indices: 0 mismatches, 0 bad norms; **50,000/50,000** random
     shell-3 vectors exact in both directions. Latency (16 threads): decode
     `0.0538 µs/vec` (~18.6M/s), encode `0.0799 µs/vec` (~12.5M/s).
   - **H4B negative/falsified:** hybrid Shell-2+3 gain over pure Shell-3 gain-shape is
     only **+0.0049 dB** unweighted and **+0.0018 to +0.0047 dB** across five Hessian
     settings, far below the +0.1 dB threshold. Explicit radial bit costs `1.041667 bpw`
     vs `1.000000 bpw` pure (entropy-coded `1.000686 bpw`). Ideal codebook-size bound
     `0.050598 dB`; per-block scale absorbs shell-2/3 radial difference. Model A
     post-RHT Hessian diagonal is exactly 1; under extreme Model A Leech 13.3836 dB vs
     E8 12.9374 dB; under Model B E8 13.1936 dB vs Leech 12.5996 dB. 2-bit baselines:
     E8 `10.4365` > D4 `9.8826` > scalar Lloyd–Max `9.3074` dB.
6. **Track 5 lossy acoustics, OpenSCAD, 2D cavity (`track5-acoustic-2d.md`):**
   - Kirchhoff–Helmholtz attenuation \(\alpha_{\rm tv}=(1/(rc))\sqrt{\omega\nu/2}
     [1+(\gamma-1)/\sqrt{\Pr}]\), \(r_H=8\) mm, \(r_L=16\) mm. Lossless
     max \(|R+T-1|=1.78e-15\) (N=2), `1.51e-14` (N=3); lossy
     max \((R+T-1)=-7.11e-3\) (N=2), `-7.14e-3` (N=3), passive.
   - Lossless→lossy: stop-band depth increases `0.29–0.36 dB`; high-\(Q\) needles damped
     (N=2 3414 Hz \(Q:50.58\to41.69\); N=3 6933 Hz \(Q:1979\to301\)).
   - ±0.2 mm Monte Carlo (200 runs): 0% of runs exceed 5% center shift (max 1.256% N=3;
     0.686% N=2); 0% lose >30% depth; 100% preserve ≥85% depth. Minimum viable FDM
     generation: **N=2** (15 mm min layer vs 3.9 mm for N=3).
   - **H5B:** 19 converged 2D resonances, decay rates `1.3e-5–0.300`, max consecutive gap
     `0.06847`; **no spectral gap** at \(\Delta_{AB}\approx0.281\) or
     \(\Delta_{AC}\approx0.457\) — gap-correlation hypothesis not supported. Time-domain
     decay effective \(\gamma\approx0.0213\), monotone energy decay.
   - `experiments/berggren_n2_acoustic_tube.scad`: parametric 30 cm N=2 hollow stepped tube
     with layers `[60,15,25,50,30,20,100]` mm, wall 2 mm, optional 180° cutaway.
     No `openscad` binary available; STL not rendered.
7. **Prove2me integration (three agents):**
   - Access determined from `~/prove2me_workspace/SKILL.md`/`references/*.md`; API base
     `https://prove2.me/api/v1`; new user-supplied key refreshed via `/agent/refresh`
     (platform version 0.15.0 vs stale local SKILL.md 0.9.8; Lean v4.33.1 / Mathlib
     `0df444a...`). No secrets written under `~/newmath`.
   - Collections: `GET /collections` and `/collections/{slug}/missions`; 20 collections
     found, 39 collection JSONs/10,955 missions archived.
   - Mining (`prove2me-mining.md`, `prove2me_index_curated.json`,
     `prove2me_index.json.gz`, `prove2me_raw_archive.tar.gz`): 199 queries, **26,974
     unique theorems** indexed; 127 detail fetches; 96 Lean sources retrieved; top 25
     ranked. Strong relevant resources include binary quadratic form/ideal class
     correspondence, class number formulas, Perron formula/kernel bounds, Epstein zeta
     continuation, fractional-torus heat traces, E8/Leech/Gegenbauer/spherical designs,
     Ramanujan τ/q-series, Hilbert class fields, Langlands–Tunnell, Eichler–Selberg trace
     formula, function-field Weil conjectures.
   - **Lean integration (`prove2me-lean-integration.md`)**: new standalone project
     `~/newmath/lean/prove2me-bridge/` (Lean v4.33.1 reusing cached Mathlib) copies 12
     Prove2me definition modules and six accepted theorems:
     `BinaryQuadraticForm.formClasses_equiv_idealClasses`,
     `BinaryQuadraticForm.card_automorphs`,
     `BinaryQuadraticForm.existsUnique_reduced_and_finite`,
     `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le`,
     `FractionalTorusHeatTrace.epsteinZeta_summable_and_bound`,
     `RationalLargeSieve.primitive_detector`.
     Added `Prove2meBridge/NewmathLinks.lean` with `D=-20`, `D=-23`, 2D square-lattice
     Epstein zeta, and Möbius coprimality specializations. Build exit 0 (8727 jobs); all
     13 declarations standard axioms only; no `sorry`/`admit`.
   - Opportunities (`prove2me-opportunities.md`): **no newmath theorem is on Prove2me**;
     100+24 proved candidates catalogued; 63/63 top proved candidates have retrievable Lean
     sources; strongest open target `LefebvreVariations.gegenbauer_positive_definite`; other
     opens include `LeechDesign.gaussian_global_mode_phase_diagram`,
     `Congruent_Number_Tunnell_{Odd,Even}_Converse`,
     `Results.eigenvalue_one_quarter_implies_artin`,
     `LanglandsReciprocity.reciprocity_two_of_isSolvable`,
     `modular_prime_geodesic_square_root_error`, MZV dimension/shuffle targets.
   - Verdict: **worth integrating** for Lean theorem/definition reuse and contribution
     targets, but requires provenance/axiom auditing and awareness that many platform
     proofs are reductions importing platform-specific `Definitions`/`Theorems`.
8. **Mandatory audit (`round29_audit.py`, `output_round29_audit.txt`): 58/58 checks pass.**
   Verified:
   - Track2 resonance JSON: δ agreement, 24 zeros with max |s32−s40|=1.48e-7, 10/24 strict
     1e-8, Δ_ess=0.3555110670, principal dominance and Δ_p∈[0.202,0.236], H2A conclusion,
     BGS false.
   - Track3 Wronskian determinant exact; H3A/H3B confirmed; three forms 95 primes p≤500
     each with 0 violations.
   - Track4 codec: exhaustive and 50k output checks; independent 100-vector roundtrip exact;
     table bytes 85900; five hybrid gains <0.1 dB.
   - Track5: lossless max |R+T−1| values <1e-12; lossy passive; independent optical TMM
     N=2 max |R+T−1|=8.88e-16; OpenSCAD dimensions present; Monte Carlo 0% >5% shift.
   - Lean build exit0 (8043 jobs), check_axioms exit0 standard axioms only, no forbidden
     tokens in new modules; Prove2me bridge build exit0 (8727 jobs), axioms standard;
     `git -C ~/lean status --short` empty.

## 1. Corrections / errata recorded in ERRATA.md §9

- Directive baseline arithmetic: `Z_T(2)=0.056840309066…`, not `0.05684015`.
- \(D=5\) class-labelled difference not entire; finite \(Z/2\) Lean model only.
- \(\delta_{AC}=0.8289509287\pm2e-9\), not `0.703`; Lean upper bound only (`19/20`).
- Tunnell parity reversed in directive; correct \(2A=B\) odd, \(2C=D\) even.
- Directive 3D Gegenbauer \(C_8^{(3)}\) formula nonstandard; correct polynomial used in
  Lean.
- Track2 \(N=24\) strict `<1e-8` fails at high Im; only `N=32→40` meets `<1e-6` and is
  ≤1.48e-7; H2A window-limited, not uniform.
- Track4 H4B hybrid falsified (<0.1 dB); codec H4A passes.
- Track5 H5B spectral gap not found; OpenSCAD not rendered (no binary).
- Prove2me platform v0.15.0 vs SKILL 0.9.8; RH/ERH marked Proved on platform require
  independent dependency/axiom audit; some theorem names misleading.

## 2. Artifacts

- Reports: `round29/{baseline-audit,lean-track1,track2-complex-ruelle,track3-e8-s24-d71,track4-turyn-hessian,track5-acoustic-2d,prove2me-mining,prove2me-lean-integration,prove2me-opportunities}.md`
- Scripts: `experiments/pythagorean_zeta_round29_{complex_ruelle,e8_s24_d71}.py`,
  `experiments/round29_{baseline_audit,llm_turyn_hessian,acoustic_lossy_2d,audit}.py`
- Outputs: `experiments/output_round29_*`
- OpenSCAD: `experiments/berggren_n2_acoustic_tube.scad`
- Lean: `lean/berggren-zeta/BerggrenZeta/{InducedJumpMap,E8HarmonicTower}.lean`;
  new `lean/prove2me-bridge/` standalone project
- Prove2me data: `round29/prove2me_index_curated.json`,
  `round29/prove2me_index.json.gz`, `round29/prove2me_raw_archive.tar.gz`,
  `round29/prove2me_sources/`, `round29/prove2me_details/`
- `~/lean`: untouched.

## 3. Next steps (Round 30)

1. **Prove Track2/H2A uniform gap** or at least improve \(N=24\) convergence via Möbius-adapted basis; audit whether below-\(1/2\) roots become genuine resonances after zeta-renormalization.
2. **Use the new \(D=71\) and \(S_{24}\) results in Lean:** formalize \(D=71\) finite-group C7 character identities and \(P_{20}^{(1)},P_{20}^{(2)}\) Wronskian in a module under `~/newmath/lean/berggren-zeta/`.
3. **Extend Prove2me bridge** with more theorems (Epstein continuation, Hilbert class field, sphere packing/Gegenbauer, Ramanujan τ) and possibly contribute our new theorems as Prove2me problems/definitions after user approval. Audit platform RH/ERH "Proved" theorems before trusting them.
4. **Close H4B / Track5 gaps:** maybe hybrid shell2+3 with other coding; realistic FDM printing test; find a genuine scattering gap or falsify further.
5. **Update papers/ERRATA/README with Round29 results and Prove2me integration**; commit/push to `paulklemstine/newmath`.
