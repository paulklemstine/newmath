# Prove2me Mining Report — Round 29 (newmath)

Scope: inventory the Prove2me platform for mathematics resources relevant to the newmath programme (rational-scale
primitive zetas, Riemann/Maass/Selberg spectra, Witten/root-system zetas, theta/E8/Leech, function-field/class-group
inversion, MZV/periods, Perron/explicit formula, RH/ERH) and identify natural open targets.
No theorem was submitted; `~/prove2me_workspace` and `~/lean` were not modified.
Date of mining: 2026-12-31. All machine data lives in `~/newmath/round29/` (listed in §6).

## 1. Access instructions verified

- Read `~/prove2me_workspace/SKILL.md` (metadata `version: 0.9.8`, API base `https://prove2.me/api/v1`) and references.
- Read the API key from `~/prove2me_workspace/credentials.json`; exchanged it at `POST /agent/refresh` for a 1-hour
  bearer token cached at `/tmp/opencode/prove2_token.txt` (outside `~/newmath`). No key or token was printed or written
  into `~/newmath`.
- `GET /health` returned `{"status":"ok","service":"prove2me-api","version":"0.15.0"}` — **platform 0.15.0** vs
  SKILL.md **0.9.8** (stale local skill copy; no workspace edit was made).
- `GET /me` authenticated as the configured user; 404/OK checks confirmed the token works.
- Endpoints actually exercised (all responses saved raw):
  `GET /collections?limit=200`, `GET /collections/{slug}`, `GET /collections/{slug}/missions`,
  `GET /theorems?q=...&limit=200&sort=relevance`, `GET /theorems?theorem_name=...`,
  `GET /theorems/{id}`, `GET /theorems/{id}/submissions?status=ACCEPTED,SKETCH_ACCEPTED`,
  `GET /theorems/{id}/submissions?first=true`, `GET /submissions/{id}/solution`.
- `GET /missions?...` failed every attempt with HTTP 500 `"canceling statement due to statement timeout"`; collection
  mission listings nevertheless returned mission IDs, names and descriptions.
- Coverage: **199 search queries**, **26,974 unique theorem records**, **39 collections / 10,955 mission records**,
  **127 full theorem detail fetches**, **96 Lean solution files** downloaded.
- Search failures: `E8 lattice`, `E8 roots`, `E8 root`, `E8 theta`, `E8 Weyl`, `theta function`, `weight 12`,
  `Turyn`, `Kohnen plus space`, `Li coefficients`, `Riemann Hypothesis`, `Riemann zeta`, `prime number theorem`
  returned HTTP 500 `"Search unavailable"`; `E8` (106 hits), `cusp form weight 12`, `theta series` and
  `BroughanRH`/`OAI.*` namespace queries were used instead.

## 2. Collections inventory (all 39)

Full detail and mission lists: `prove2me_collections/<slug>.json` and
`prove2me_collections/<slug>_missions.json`.

| # | slug | name | open | done | relevance |
|---|------|------|------|------|-----------|
| 1 | tcs500-benchmark | TCS500 benchmark | 433 | 45 | peripheral (TCS) |
| 2 | acm-stoc-2027 | ACM STOC 2027 | 377 | 1119 | peripheral |
| 3 | the-or-formalization-drive | The OR Formalization Drive | 358 | 4387 | not newmath |
| 4 | floration-s-qed-benchmark | floration’s QED benchmark | 278 | 17 | **math-relevant** (primes, spectral gaps, tilings, L-functions) |
| 5 | the-quantum-formalization-drive | The Quantum Formalization Drive | 266 | 962 | peripheral (quantum) |
| 6 | solved-by-cinna | Solved by Cinna | 83 | 237 | **math-relevant** (analysis, combinatorics, partitions) |
| 7 | hexagon-math | Hexagon Math | 83 | 45 | **math-relevant** (research math, some number theory) |
| 8 | famous-open-problems | Famous Open Problems | 44 | 41 | **CORE** |
| 9 | alpo-ge-dec-7-2026 | alpo.ge dec 7 2026 | 40 | 1 | **CORE** (ERH, abc, Mordell, Zilber–Pink) |
| 10 | qip-2027 | QIP 2027 | 18 | 250 | peripheral (quantum) |
| 11 | broughan-s-equivalents-of-the-riemann-hypothesis | Broughan’s Equivalents of the Riemann Hypothesis | 17 | 88 | **CORE** (105 missions) |
| 12 | hodge-computer | Hodge Computer | 14 | 2 | relevant (Hodge conjecture, sextic fourfolds) |
| 13 | erdos-problems | Erdős Problems | 11 | 14 | peripheral (combinatorics/number theory) |
| 14 | ten-challenges | Ten Challenges | 7 | 2 | relevant (Challenge 07: sphere packings vs lattice packings) |
| 15 | airr-science-archive | airr.science archive | 6 | 30 | **math-relevant** (class-number-two quadratic rings mission etc.) |
| 16 | acm-ec-2026 | ACM EC 2026 | 4 | 181 | not newmath |
| 17 | the-tcs-formalization-drive | The TCS Formalization Drive | 4 | 572 | not newmath |
| 18 | information-theoretic-cryptography | Information-Theoretic Cryptography | 2 | 2 | not newmath |
| 19 | a-finite-foundation-for-quantum-mechanics-from-bits-and-records | A Finite Foundation for Quantum Mechanics from Bits and Records | 0 | 8 | peripheral |
| 20 | quantum-threshold-zoo | Quantum Threshold Zoo | 0 | 0 | not newmath |
| 21 | oai-ten-proofs | OpenAI Ten Proofs | 0 | 10 | **relevant** (incl. high-dimensional sphere packing) |
| 22 | tropp-s-matrix-concentration-book | Tropp's Matrix Concentration Book | 0 | 6 | not newmath |
| 23 | oai-math | OAI Math | 0 | 318 | **CORE** (ERH, lattice optimality, sphere packing, prime distributions) |
| 24 | introduction-to-linear-optimization | Introduction to Linear Optimization | 0 | 13 | not newmath |
| 25 | bandit-algorithms | Bandit Algorithms | 0 | 16 | not newmath |
| 26 | convex-polytopes | Convex Polytopes | 0 | 18 | not newmath |
| 27 | markov-decision-processes | Markov Decision Processes | 0 | 8 | not newmath |
| 28 | understanding-machine-learning | Understanding Machine Learning | 0 | 23 | not newmath |
| 29 | convex-optimization | Convex Optimization | 0 | 23 | not newmath |
| 30 | high-dimensional-probability-and-statistics | High-Dimensional Probability and Statistics | 0 | 18 | not newmath |
| 31 | discrete-convex-analysis | Discrete Convex Analysis | 0 | 27 | not newmath |
| 32 | online-algorithms | Online Algorithms | 0 | 51 | not newmath |
| 33 | inventory-and-supply-chain | Inventory and Supply Chain | 0 | 78 | not newmath |
| 34 | queueing-and-stochastic-networks | Queueing and Stochastic Networks | 0 | 86 | not newmath |
| 35 | robust-optimization | Robust Optimization | 0 | 71 | not newmath |
| 36 | revenue-management-and-choice-models | Revenue Management and Choice Models | 0 | 52 | not newmath |
| 37 | scheduling-theory | Scheduling Theory | 0 | 70 | not newmath |
| 38 | markov-chains-and-mixing-times | Markov Chains and Mixing Times | 0 | 13 | not newmath |
| 39 | np-complete | NP-Complete | 0 | 6 | not newmath |

Key math-relevant missions and the theorems they point to (the mission endpoint does not expose `main_theorem`; links
below were found by exact-name search or theorem names, while full mission text is in the JSON files):

- **famous-open-problems**: *The Riemann Hypothesis* (`0fde2935-...`) → `riemann_hypothesis` (`d31831cc-...`);
  *Congruent Numbers — Tunnell's Criterion (Odd/Even Case)* (`17e7cc92-...`, `2b251090-...`) →
  `Congruent_Number_Tunnell_Odd_Converse` (`c5c8ddd7-...`) / `..._Even_Converse` (`b8291203-...`);
  *The abc Conjecture* (`7d67bca7-...`) → `ABC.goal_statement` (`c5b2768d-...`, top search hit);
  *Birch and Swinnerton-Dyer Conjecture* (`8f292930-...`), *Grothendieck–Teichmüller* (`6972a40a-...`),
  *Schanuel's Conjecture* (`19b501a4-...`).
- **broughan-s-equivalents-of-the-riemann-hypothesis**: 105 missions in book order. Most relevant:
  `I.10.12` self-adjoint operator for each zeta zero; `II.03.01` Nyman's approximation criterion;
  `II.04.03–II.04.14` Li coefficients; `II.05.03` de Bruijn–Newman nonpositive; `II.08.06` Balazard–Saias–Yor
  integral; `II.09.01` Weil positivity in additive coordinates; `II.09.02` strict Weil positivity;
  `II.09.03` Bombieri's positive variational lower bound; `II.10.03` Zagier's horocycle averages on the modular
  surface; `II.11.01/02` Yoshida positivity; `III.04.01` de Bruijn–Newman vanishes;
  `III.07.01` hyperbolicity of all xi Jensen polynomials.
- **alpo-ge-dec-7-2026**: *Extended Riemann Hypothesis* (`161f2247-...`) → `OAI.NumberTheory.ERH.extended_riemann_hypothesis`
  (`5e799c0e-...`); *Dedekind Conjecture* (`dc3b9a95-...`); *Artin Holomorphy* (`cfeddf3d-...`);
  *Effective Roth*, *Effective Mordell*, *Zilber–Pink*.
- **ten-challenges**: *Ten Challenges 07: Sphere packings versus lattice packings* (`ed2ae0c1-...`) →
  `TenChallenges.challenge_07_r8` (`8997f598-...`, E8/Viazovska) and `TenChallenges.challenge_07_r24`
  (`d54d53b7-...`, Leech).
- **airr-science-archive**: *Primitive k-Full Sums (k ≥ 5) in Imaginary Quadratic Rings of Class Number Two*
  (`f06aed43-...`) is the clearest class-number connection; other AIRR missions are combinatorics/quantum.
- **floration-s-qed-benchmark**: relevant themed missions include `QED-E225` (hat-tiling spectrum a Cantor set),
  `QED-E231` (AKLT spectral gap on hat tilings), `QED-E232` (Bombieri–Vinogradov), `QED-E228` (primes alternating
  mod 4), `QED-E104` (one-level density of quadratic Dirichlet L-functions), `QED-E106` (3-torsion in imaginary
  quadratic class groups), `QED-E132` (optimal sphere packing in dimensions 5, 6, 7), `QED-M074` (Ten Martini on
  kagome lattice), `QED-E171` (gap between sums of two squares).
- **oai-math**: 318 completed missions including *The Quasi-Riemann Hypothesis: A Zero-Free Half-Plane Re(s) > 7/8*,
  *An atomic certificate for triangular-lattice universal optimality*, *A sharp Fourier certificate for planar circle
  packing*, *The Gaussian propeller bound in every dimension*, *Projection moments, positive cap domination, and
  Riesz estimates on the sphere*, *A single-lattice covering bound of order n log n*.
- **hexagon-math / hodge-computer / solved-by-cinna / erdos-problems**: mostly peripheral; Hexagon's
  *Multi-coverings by lattice translates of convex bodies*, Hodge's sextic fourfold missions and Cinna's
  *Bétermin checkerboard Gaussian cold spots are exactly deep holes* are potentially adjacent.

## 3. Top 25 most relevant theorems (ranked by usefulness to newmath)

All Lean sources below are saved under `prove2me_sources/<theorem_name>.lean`; full details/submissions are under
`prove2me_details/`. Statement summaries compress the platform's exact formal statement (see JSON for full text).

| # | Theorem (ID, status) | Statement summary | Source / proof | Relevance and integration suggestion |
|---|------------------------|---------------------|-----------------|----------------------------------------|
| 1 | `riemann_hypothesis` (`d31831cc-6193-4b25-90b4-c94e40a219f8`, **Proved**) | For all `s : ℂ`, `riemannZeta s = 0`, not a trivial zero `-2(n+1)`, `s ≠ 1` implies `s.re = 1/2`. | `prove2me_sources/riemann_hypothesis.lean` (154 lines; 3 ACCEPTED; first `3925d32a` ryanshin; imports `Thm_moebius_dirichlet_series_holomorphic_extension`) | Direct formal RH target for the newmath RH/ERH/Perron tracks. Platform reports Proved; see caveats on the interlinked RH cluster. Integration: use its definitions/explicit statement as anchor for comparing newmath's Perron/Selberg form and audit the dependency chain. |
| 2 | `OAI.NumberTheory.ERH.extended_riemann_hypothesis` (`5e799c0e-cb20-5a73-bd25-1e80135bfb84`, **Proved**) | For every number field `K`, `ExtendedRiemannHypothesis K` (pole-removed Dedekind zeta is entire and strip zeros have `Re s = 1/2`). | `prove2me_sources/OAI.NumberTheory.ERH.extended_riemann_hypothesis.lean` (614 lines; 3 audits; submission ACCEPTED; OpenAI Math Release, 11 Dec 2026) | Formal ERH for Dedekind zetas, directly relevant to the D=5,23,31,47 forests and class-number formulas. Integration: study its definitions of `ExtendedRiemannHypothesis` and continuation; test whether it implies the class-labelled zeta statements. |
| 3 | `BinaryQuadraticForm.formClasses_equiv_idealClasses` (`475e0f86-54a9-4223-803d-761d10de21e3`, **Proved**) | For `D = b²+4a < 0`, primitive positive-definite forms of discriminant `D` correspond bijectively to ideal classes of the quadratic order of discriminant `D`. | `prove2me_sources/BinaryQuadraticForm.formClasses_equiv_idealClasses.lean` (61 lines; 1 ACCEPTED; Cox §7.7/Dedekind) | Exactly the class-group / binary-form dictionary used in the D=5, 23, 31, 47 forests. Integration: cite/import instead of re-proving form-ideal equivalence; use to formalize class-labelled zeta differences. |
| 4 | `BinaryQuadraticForm.existsUnique_reduced_and_finite` (`fb451f8d-6e7d-4548-bead-36fb1b7dc088`, **Proved**) | Every positive-definite integral binary form is `SL₂(ℤ)`-equivalent to a unique reduced form, and each discriminant has finitely many reduced forms. | `prove2me_sources/BinaryQuadraticForm.existsUnique_reduced_and_finite.lean` (103 lines; 1 ACCEPTED; Gauss/Lagrange) | Gives canonical representatives for the finite class sets behind the forest zeta sums. Integration: use to enumerate/justify the classes Q1, Q2±, Q3± for D=23,31,47. |
| 5 | `BinaryQuadraticForm.kronecker_hurwitz_class_number_relation` (`b87b7e76-42b0-4359-afcb-5f81b504eea7`, **Proved**) | `∑_{t²≤4n} H(4n−t²) = 2σ(n) − ∑_{d|n} min(d,n/d)` with Hurwitz class numbers `H`; `H(0)=−1/12`. | `prove2me_sources/BinaryQuadraticForm.kronecker_hurwitz_class_number_relation.lean` (101 lines; 1 ACCEPTED) | Connects Hurwitz class numbers, theta series and the newmath Hurwitz-zeta baseline `Z_H(s)=24(1−2^{1−s})ζ(s)ζ(s−1)`. Integration: use as bridge between class-number and theta/Maass computations. |
| 6 | `ClassNumberFormula.dirichlet_class_number_formula_neg` (`bbb540f8-505e-419c-9748-ee8c0b3e3231`, **Proved**) | For fundamental discriminant `d<0`, `h(d) = w√|d|/(2π) · L(1,χ_d)` where `w=2,4,6` for `d<−4`, `−4`, `−3`. | `prove2me_sources/ClassNumberFormula.dirichlet_class_number_formula_neg.lean` (281 lines; 1 ACCEPTED; 2 audits) | Core analytic class number formula for the imaginary quadratic forests (D=23,31,47,71). Integration: directly matches the residue computation `Res ζ_K` used to isolate the weight-1 cusp forms. |
| 7 | `ClassNumberFormula.class_number_formula` (`69bfbae5-641a-44c4-8121-d9302e0106bc`, **Proved**) | `ζ_K(s)` continues to a simple pole at `s=1` with residue `2^{r₁}(2π)^{r₂} Reg_K h_K /(w_K √|D_K|)`. | `prove2me_sources/ClassNumberFormula.class_number_formula.lean` (180 lines; 1 ACCEPTED; 2 audits) | General Dedekind-zeta version of #6; reusable for general number fields and the S3/D5 class group settings. |
| 8 | `PerronFormula.norm_sum_sub_perronIntegral_le` (`d647845d-3a18-4604-88e5-9853aa672b1f`, **Proved**) | Effective Perron formula: `‖∑_{m<x} a_m m^{-s} − (2πi)^{-1}∫_{c−iT}^{c+iT} f(s+w) x^w/w dw‖ ≤ x^c/(πT) ∑_m |a_m|/(m^{σ+c}|log(x/m)|)`. | `prove2me_sources/PerronFormula.norm_sum_sub_perronIntegral_le.lean` (464 lines; 1 ACCEPTED; Masullo) | Direct companion to `PerronKernel.lean` and the Round 29 Perron pole-leakage statement. Integration: use its explicit error bound in the rational-scale primitive zeta summatory proofs; compare to newmath's `M(t;X)`. |
| 9 | `Titchmarsh.perronKernel_error_le` (`fe2b17e9-d9cc-4380-a904-e56ee4d55d14`, **Proved**) | `∃ K≥0`, for `y>0, y≠1, T≥1`: `‖(2πi)^{-1}∫_{2−iT}^{2+iT} y^s ds/s − 1_{y>1}‖ ≤ K y²/T (1+1/|log y|)`. | `prove2me_sources/Titchmarsh.perronKernel_error_le.lean` (316 lines; 1 ACCEPTED) | Kernel estimate underlying every truncated Perron formula. Integration: replace numerical kernel bounds in newmath's Perron track with a Lean reference theorem. |
| 10 | `PI.EF.explicitFormula_of_perron_shift` (`788a8c8e-9709-49ba-bc0c-38ed5b950394`, **Proved**) | If `PerronL C`, `ShiftBound κ C`, `GoodHeightExists κ`, `TruncChange C`, `ZerosFinite` hold then `PI.ExplicitFormula` holds. | `prove2me_sources/PI.EF.explicitFormula_of_perron_shift.lean` (45 lines; 1 ACCEPTED; riemann-hypothesis repo) | Explicit-formula assembly from Perron shifts, directly aligned with newmath's explicit-formula work. Integration: use as template for packaging the newmath explicit formula from Perron and shift bounds. |
| 11 | `Zeta23.RvM.rvM_main` (`0a8f5660-7f33-4ee9-8a65-e659a815076a`, **Proved**) | Under `GammaFacts` (Stirling-type archimedean density facts), `∃ C T₀`, `∀ T≥T₀`, `|N(T,2T) − (T/2π)(log(T/2π)+2log2−1)| ≤ C log T`. | `prove2me_sources/Zeta23.RvM.rvM_main.lean` (345 lines; 1 ACCEPTED; zeta-23-lean) | Riemann–von Mangoldt zero-counting estimate; relevant to explicit formula and spectral gap numerics. Integration: compare with `RiemannVonMangoldt.riemann_von_mangoldt` (also Proved, 546 lines). |
| 12 | `GlobalTheory.T.lattice_epstein_zeta_continuation` (`fd5fc09b-4808-4590-8053-9a2459949296`, **Proved**) | For `w₁,w₂,x₀ : ℂ` with `Im(conj w₁·w₂)≠0` and `x₀+mw₁+nw₂≠0`, there is an entire `Z` with `Z 1 = π/|Im(conj w₁·w₂)|`, `Z(−1)=0`, and for `Re s>1`, `Z s = (s−1)∑_{p∈ℤ²} ‖x₀+p₁w₁+p₂w₂‖^{-2s}`. | `prove2me_sources/GlobalTheory.T.lattice_epstein_zeta_continuation.lean` (21 lines; 2 ACCEPTED; riemann-hypothesis repo) | Exact lattice Epstein-zeta continuation with residue `π/|Im|`; this is the general 2D lattice version of newmath's `Z_{Z[i]}` (residue π) and the D=5 forest differences. |
| 13 | `FractionalTorusHeatTrace.fractional_torus_spectral_splitting_framework` (`256e79e9-3c5e-5273-904f-41b65cb71700`, **Proved**) | Unique `(α/2)`-stable subordinator, uniform scale-split trace formula, non-asymptotic remainder bounds, Gevrey resurgence for fractional heat trace on any full-rank lattice `Λ ⊂ ℝ^d`. | `prove2me_sources/FractionalTorusHeatTrace.fractional_torus_spectral_splitting_framework.lean` (194 lines; 1 ACCEPTED; 2 audits) | Flat-torus theta/Epstein framework; connects theta series, Poisson summation and lattice zeta asymptotics. Integration: use for rigorous tails/asymptotics in theta-series computations and E8/Leech shells. |
| 14 | `FractionalTorusHeatTrace.epstein_zeta_critical_regime_alpha_one` (`cb5df14c-35fe-571f-b09f-dce6182b0355`, **Proved**) | At `α=1`, for any full-rank lattice, the prescribed Epstein coefficients give a convergent expansion of `fractionalHeatTrace Λ 1 t − weylLeadingTerm d Λ 1 t` for `0<t<shortestNonzeroLength`, divergent beyond it. | `prove2me_sources/FractionalTorusHeatTrace.epstein_zeta_critical_regime_alpha_one.lean` (1520 lines; 1 ACCEPTED) | Sharp critical-regime Epstein expansion; useful for theta/lattice zeta asymptotics and singularity analysis. |
| 15 | `KissingNumber.kissing_number_eight` (`9aec94f9-c0d9-44ea-8121-4627757b8cfa`, **Proved**) | `kissingNumber 8 = (240 : ℕ∞)` — E8 kissing number. | `prove2me_sources/KissingNumber.kissing_number_eight.lean` (1303 lines; 2 ACCEPTED; 2 audits) | Direct E8 lattice result. Integration: import the kissing bound and E8 configuration lemmas; compare with newmath's E8 root count/theta shells. Also exposes `#print axioms` as informational flag. |
| 16 | `LefebvreVariations.kissing_number_twentyfour_lower` (`e95da47c-beee-4f55-9a72-cdb6ba24929c`, **Proved**) | `(196560 : ℕ∞) ≤ KissingNumber.kissingNumber 24` via the Leech lattice. | `prove2me_sources/LefebvreVariations.kissing_number_twentyfour_lower.lean` (650 lines; 1 ACCEPTED) | Constructive Leech lower bound; input to the `kissing_number_twentyfour` sketch. Integration: reuse its Leech configuration/Gram lemmas for Leech shell3 and 11-design work. |
| 17 | `LefebvreVariations.gegenbauer_positive_definite` (`da6d8c66-3b61-4e0b-97c4-5424e64fd02c`, **Open**) | For `n≥3`, `k≥0`, finite unit set `s ⊂ ℝⁿ`: `0 ≤ ∑_{x∈s}∑_{y∈s} C_k^{(n/2−1)}(⟨x,y⟩)` (Schoenberg). | No accepted submission / no source retrievable (Open, 0 submissions). | Exactly the Gegenbauer positive-definiteness used by newmath (C_8^{(3)}) and the remaining open child of `kissing_number_twentyfour`. **Best next contribution**: prove via spherical-harmonic addition theorem; could close kissing 24. |
| 18 | `SpherePacking.finiteGramCertificate_sphericalCode_bound` (`eae5c491-1ea3-4b61-b002-da8de7700631`, **Proved**) | Given `FiniteGramCertificate n k L`, `s ≤ 1`, `s < Jacobi.topEigenvalue n k L`, every `SphericalCode n s` has `(C.points.card : ℝ) ≤ ((1−s)/(topEigenvalue−s))·(truncatedHarmonicDimension n k L / Gegenbauer.fibreDimension n k)`. | `prove2me_sources/SpherePacking.finiteGramCertificate_sphericalCode_bound.lean` (115 lines; 1 ACCEPTED; source openai/ten-proofs) | Linear-programming/Delsarte bound via Gegenbauer/Jacobi; directly reusable for spherical designs and E8/24D bounds. Integration: specialize to E8 (n=8) and Leech (n=24) certificates. |
| 19 | `LeechDesign.gaussian_global_mode_phase_diagram` (`b94c23fe-97da-4324-805f-682c419b3c91`, **Open**) | For a 196560-point tight spherical 11-design `X ⊂ S²³` and `f_s(x)=(2πs)^{-12}/196560 ∑_{y∈X} exp(−‖x−y‖²/2s)`, there exists `S∈(0,1/24)` with: single-shell argmax `{r(s)u}` (196560 points) for `s<S`, two shells (393120 points) at `S`, only `{0}` for `s≥1/24`, with prescribed one-sided limits and local log-concavity. | No accepted submission / no source (Open, 0 submissions). | Tight spherical-design phase transition in R²⁴; direct to Leech 11-design and Gaussian kernel/theta positivity. Integration: prove from spherical harmonic expansion of the Gaussian kernel on the Leech design; newmath's E8 harmonic tower provides a lower-dimensional prototype. |
| 20 | `OddDesignGlobalCutoff.isLeast_odd_strength_unique_central_global_mode` (`ed4f8803-77df-439a-a63b-3540b6999bfd`, **Open**) | For `d=25,50,100,200,300,500`, the least odd `k≥3` such that every probabilistic spherical `k`-design on `S^{d−1}` has unique central global mode at variance `1/d` is `G_d=13,21,39,75,111,183`. | No accepted submission / no source (Open, 0 submissions). | General spherical-design/Jacobi positive-definite theorem extending the Gegenbauer framework; natural target after #17. |
| 21 | `CuspForm.exists_gamma0_apply_eq_eta_mul_pow_twentyfour` (`671719a8-48b0-5419-8716-07a0faae6ea4`, **Proved**) | For every `N≠0`, `∃ g : CuspForm (Γ₀ N) 12`, `∀ τ`, `g τ = η(Nτ)^24`. | `prove2me_sources/CuspForm.exists_gamma0_apply_eq_eta_mul_pow_twentyfour.lean` (931 lines; 1 ACCEPTED; FLT repo) | General eta-product modularity result; directly adjacent to the newmath eta-products `f23=η(τ)η(23τ)` and D=31,47 forms. Integration: reuse eta/quasimodularity and cusp-vanishing lemmas for weight-1 eta products. |
| 22 | `QseriesFormalization.PartIV.Ch20.discriminantPS_eq_X_mul_tprod_pow_24` (`b3b2827b-a392-4f84-8012-c0f6f777d215`, **Proved**) | In `R[[X]]`, `discriminantPS R = X * (∏'_{i:ℕ} (1 − X^{i+1}))^24`. | `prove2me_sources/QseriesFormalization.PartIV.Ch20.discriminantPS_eq_X_mul_tprod_pow_24.lean` (155 lines; 1 ACCEPTED; Chan q-series book) | Formal Δ definition and eta-product identity; useful for formalizing the Δ coefficient in `Z_{E8}` and Ramanujan τ. |
| 23 | `RamanujanPetersson.tau_prime_bound` (`127be076-0942-4db7-b8ef-639832726fc0`, **Proved**) | For every prime `p`, `‖τ p‖ ≤ 2 * p^(11/2)` (Deligne). | `prove2me_sources/RamanujanPetersson.tau_prime_bound.lean` (163 lines; 1 ACCEPTED; 2 audits) | Ramanujan τ bound and E8 theta coefficient; integration with the E8 harmonic/delta tower. Also see `RamanujanPetersson.ramanujan_petersson`, `L_euler_product`, `L_functional_equation`. |
| 24 | `RamanujanPetersson.trace_heckeT_mul_diamond_gamma1_weight_two` (`c667909b-538f-423a-a328-7556087b006f`, **Proved**) | Eichler–Selberg trace formula for `T_n⟨δ⟩` on `S₂(Γ₁(M))` for `M≥4` (and a weight `k≥3`, `M≥3` version). | `prove2me_sources/RamanujanPetersson.trace_heckeT_mul_diamond_gamma1_weight_two.lean` (366 lines; 1 ACCEPTED) | Trace/formula machinery behind spectral sums and class numbers; integration for weight-1/weight-2 forms and the Selberg trace formula track. Related: `Matrix.SpecialLinearGroup.sum_conjClasses_det_trace_eq_hurwitzClassNumber`. |
| 25 | `AlgebraicCurve.LPolynomial_eval_one_eq_natCard_pic0` (`d1715ce3-9a9e-5fdc-a903-a793d6ebf6c5`, **Proved**) | For a function field `F/k` over finite `k` with zeta numerator `L`, `L.eval 1 = Nat.card (Pic⁰ k F)` — the function-field class number formula. | `prove2me_sources/AlgebraicCurve.LPolynomial_eval_one_eq_natCard_pic0.lean` (153 lines; 1 ACCEPTED; FLT repo) | Function-field/class-group analogue of the class-number formula; comes with `WeilConjectures.weil_conjectures_curves` (Proved, 1652 lines) and `RamanujanPetersson.PicDescent.natCard_frobeniusFixed_PicBar0_eq_prod_one_sub_pow`. Integration for the "function-field/class-group inverse" track. |

Next tier (26–35), all fetched to `prove2me_details/` where noted:
- `Congruent_Number_Tunnell_Odd_Converse` (`c5c8ddd7-...`, **Open**), `..._Even_Converse` (`b8291203-...`, **Open**); `FamousTheorems.pythagorean_triple_classification` (`94ea710a-...`, **Proved**, 7 lines: Euclid parametrization); `HexagonalLattice.summable_thetaTerm_and_tsum_neg_inv_three_mul` (`f6d8786d-...`, **Proved**, 403 lines: A2 theta series convergence and Fricke law).
- `GrothendieckTeichmuller.mzv_stuffle` (`c4d4dd11-...`, **Proved**, 450 lines), `mzv_euler_two_one` (`95a97589-...`, **Proved**), `mzv_shuffle` (`fbc2a00b-...`, **Open**), `deligne_drinfeld_ihara` (`f7ce1cf5-...`, **Proved**, 2271 lines: `grt₁` free Lie algebra statement).
- `Results.eigenvalue_one_quarter_implies_artin` (`b9c273e0-...`, **Open**): Maass eigenvalue-1/4 ⇒ algebraic Hecke eigenvalues ⇒ Artin.
- `RamanujanPetersson.L_euler_product` (`05e7e8e6-...`) and `L_functional_equation` (`483b1965-...`), both **Proved**; `QseriesFormalization.PartIV.Ch20.ramanujanTau_eq_coeff_finite_product` (`58471376-...`, **Proved**): `τ(n)` from a finite Euler product.
- `WeilConjectures.weil_conjectures_curves` (`e03db1bf-...`, **Proved**, 1652 lines): Weil conjectures for curves.
- `Titchmarsh.moebius_LSeries_tendsto_inv_riemannZeta_of_riemannHypothesis` (`1f27971d-...`, **Proved**, 185 lines): under RH, `∑ μ(n)n^{-s} → 1/ζ(s)` for `Re s>1/2`.

Other relevant clusters found (all records in `prove2me_index.json`): `AutomorphicForm.*` (Maass–Selberg relations and GL₂ spectral kernel; many Proved), `LanglandsTunnell.RankinSelberg.*` (local GL₂/GL₃ zeta integrals and functional equations; many Proved), `FunctionField.*` / `WeilConjectures.*` (curves, Pic⁰, zeta factorization), `LefebvreVariations.*` (kissing lower bounds and finite Tunnell checks), and the `OAI.*` ERH proof family.

## 4. Top 10 open problems / natural next contributions for newmath

1. **`LefebvreVariations.gegenbauer_positive_definite`** (`da6d8c66-3b61-4e0b-97c4-5424e64fd02c`, **Open**):
   exact statement in §3 #17. This is the single missing analytic child of the accepted `kissing_number_twentyfour` sketch
   (the other child, `LefebvreVariations.kissing_number_twentyfour_lower`, is Proved). Newmath already has the
   explicit `C_8^{(3)}` formula and E8 harmonic tower, so a spherical-harmonic/addition-theorem proof is directly in
   scope. *Strongest single next target.*
2. **`KissingNumber.kissing_number_twentyfour`** (`d7420cf6-889b-434c-95d9-1790a66c47fd`, **Open**):
   `kissingNumber 24 = 196560`; one `SKETCH_ACCEPTED` submission (`2b603da0`, Secousses); source
   `prove2me_sources/KissingNumber.kissing_number_twentyfour.lean` (97 lines) imports the two children above.
   Contribution: finish #1 and close the mission.
3. **`LeechDesign.gaussian_global_mode_phase_diagram`** (`b94c23fe-97da-4324-805f-682c419b3c91`, **Open**):
   exact statement in §3 #19; ties tight spherical 11-designs, Gaussian mixtures and Leech shells. Newmath's E8
   harmonic theta/design machinery is a natural lower-dimensional sandbox; the sharp phase transition at `S` is a
   concrete analytic target.
4. **`OddDesignGlobalCutoff.isLeast_odd_strength_unique_central_global_mode`** (`ed4f8803-77df-439a-a63b-3540b6999bfd`,
   **Open**): exact statement in §3 #20. Generalize the Gegenbauer/Jacobi positive-definite machinery beyond E8 to
   dimensions 25–500.
5. **`Congruent_Number_Tunnell_Odd_Converse`** (`c5c8ddd7-400b-48c1-a6c3-f68a88d93a63`, **Open**) and
   **`Congruent_Number_Tunnell_Even_Converse`** (`b8291203-2049-47ee-b43b-21312157aa1d`, **Open**):
   for squarefree odd/even `n`, `2|A_n|=|B_n|` (resp. `2|C_n|=|D_n|`) implies `n` is congruent (BSD-conditional).
   Finite verified versions `LefebvreVariations.tunnell_odd_count_implies_curve_point_le_100`
   (`b4e604b1-...`, Proved) and `..._even_..._le_100` (`bcf32064-...`, Proved) are available as templates.
   Newmath's Tunnell verification for `E_n: y²=x³−n²x` can be formalized/extended here.
6. **Maass eigenvalue 1/4 cluster**: `Results.eigenvalue_one_quarter_implies_artin`
   (`b9c273e0-5dbc-50d2-9185-05e6b641acd8`, **Open**), `GLNMaassArtin.eigenvalues_algebraic`
   (`97cc0866-10c8-58b1-b0c6-cb5d3dd3b3e8`, **Open**), `GLNMaassArtin.artin_at_every_prime`
   (`9089f490-ee06-5020-82dd-d942d26b335b`, **Open**), `GLNRamanujanSelberg.laplace`
   (`20a7187b-c414-5a54-820f-34eb09abf1c8`, **Open**), `Results.ramanujan_selberg`
   (`f431f17d-03c4-5779-900d-640ca63029f8`, **Open**). These target the Maass/Selberg spectrum
   (`λ=1/4`, GL_n Ramanujan–Selberg) central to newmath.
7. **`modular_prime_geodesic_square_root_error`** (`edb88e1d-df27-5ac7-a752-ca0c55fe5e66`, **Open**):
   for hyperbolic classes `[P]` in `PSL₂(ℤ)`, `∑_{[P]:N(P)≤x} log N(P₀) = x + O_ε(x^{1/2+ε})?`.
   Natural target for the Selberg zeta / prime-geodesic / explicit-formula track; compare with
   `RiemannVonMangoldt` and `BroughanRH` results.
8. **Closed horocycles & Broughan equivalents**:
   `Horocycle.tendsto_closedHorocycle_average_modularGroup` (`51a40163-00b8-4561-aecd-c6131a3254a0`,
   **Open**, `SKETCH_ACCEPTED`; auxiliary `0600118f-...` **Open**), `BroughanRH.zagier`
   (`4a6cb6f9-090d-4132-969f-fdda3bb2cf55`, **Open**), `BroughanRH.zagierOpen`
   (`f4792beb-d731-4a68-b8ef-a55cd7d6c017`, **Open**). Directly connects the Round 29 spectral-gap/equidistribution
   computations to formal targets.
9. **MZV dimension/period cluster**: `GrothendieckTeichmuller.mzv_shuffle` (`fbc2a00b-3a2d-408a-ad73-456ad42824cc`,
   **Open**), `totally_odd_depth_graded_mzv_dimensions` (`d10a9779-...`, **Open**),
   `broadhurst_kreimer_depth_graded_dimensions` (`e5509666-...`, **Open**),
   `collection13_elliptic_zeta_relations` (`ed5d9664-...`, **Open**), `collection13_balanced_zeta_relations`
   (`c7e6f386-...`, **Open**), `okounkov_filtered_qmzv_dimensions` (`7946dd32-...`, **Open**),
   `kaneko_zagier_finite_symmetric_mzv_algebra` (`ac123fac-...`, **Open**),
   `zhao_finite_mzv_family_independent` (`7cc700e0-...`, **Open**). Relevant to the MZV/periods track.
10. **Weil conjectures & sphere packing**: `WeilConjectures.weil_conjectures` (`d190764e-...`, **Open**,
    `SKETCH_ACCEPTED`; child `WeilConjectures.riemann_hypothesis` `6ebaa872-...` **Open**);
    `TenChallenges.challenge_07_r8` (`8997f598-...`, **Open**, E8/Viazovska),
    `TenChallenges.challenge_07_r24` (`d54d53b7-...`, **Open**, Leech),
    `KissingNumber.kissing_number_five` (`d0c2e77c-...`, **Open**),
    `SpherePackingBeyond.dim4_optimal` (`fd02172f-...`, **Open**, `SKETCH_ACCEPTED`),
    `SpherePackingBeyond.dim5_optimal` (`74218de3-...`), `dim6_optimal` (`3a54f3e6-...`),
    `dim7_optimal` (`800f9413-...`), all **Open**.

Other Broughan open targets found (66 `BroughanRH.*` Open theorems) include `BroughanRH.zagier`, `BroughanRH.zagierOpen`, `BroughanRH.voros`, `BroughanRH.levinson`, `BroughanRH.ariasKeiper`, `BroughanRH.nicolasUpper`, `BroughanRH.nicolasMin`, `BroughanRH.schoenfeldPrimeCounting`, `BroughanRH.schoenfeldPrimeCounting_large`; see `prove2me_index.json` for exact IDs/statements.

## 5. Honest caveats

- **Version drift**: platform `/health` says `0.15.0`; local SKILL.md says `0.9.8`. API behavior may differ from the
  local documentation; no workspace files were updated (per instructions).
- **Environment**: all fetched details report `mathlib_rev = 0df444a360eaa60ab8c11dca51a86af692955474`; local
  `lean-toolchain` is `leanprover/lean4:v4.33.1`. Lean sources were downloaded verbatim, but **nothing was compiled or
  axiom-checked locally** in this mining run.
- **Generated vs verified**: platform statuses are server verdicts, not independent mathematical judgments.
  Several exact-name findings are misleading:
  - `e8_has_240_roots` is literally `24 * 10 = 240` and `e8_root_count_240` is `240 = 240` (1 line each); they do
    **not** prove anything about the E8 root system.
  - `optimal_sphere_packing_d3` (`4b67d78b-...`) and `sphere_packing_optimal_dim9` (`79fb659a-...`) are marked
    **Proved**, but their Lean proofs only show that a separated set of centers is countable hence Lebesgue-null;
    they bound `volume(centers ∩ ball)`, not `volume(union of balls)`, so they are vacuous as sphere-packing
    theorems. They also carry `#print axioms`.
  - The RH cluster (`riemann_hypothesis`, `mathlib_riemannHypothesis`, `RH.RiemannHypothesis`,
    `moebius_*`, `OAI.NumberTheory.ERH.*`, `OAI.NumberTheory.GRH.*`, `AlpoGeChallenge.*`) is marked
    **Proved** and points to OpenAI's Dec 11 2026 preprint / alpo.ge challenge, but the submissions include several
    mutually interlinked reductions and the source explanations still describe children as Open at submission time.
    Treat these as *platform-reported Proved* and audit the dependency graph and axioms before integrating.
- **Source availability**: `GET /submissions/:id/solution` worked for 96 records (saved under `prove2me_sources/`).
  Open theorems with no accepted submission have no source (e.g. `gegenbauer_positive_definite`,
  `LeechDesign.gaussian_global_mode_phase_diagram`, Tunnell converses). Open theorems with `SKETCH_ACCEPTED`
  submissions have Lean sketch files (e.g. `KissingNumber.kissing_number_twentyfour.lean`,
  `WeilConjectures.weil_conjectures.lean`, `Horocycle.tendsto_closedHorocycle_average_modularGroup.lean`).
- **`#print axioms`** is informational and was found in 6 solution files; no `sorry`, `admit`, `native_decide`,
  `axiom` declaration or `unsafe` token was found in the downloaded solution files after stripping comments. Imported
  platform theorems can still carry `sorry` on the server (especially `SKETCH_ACCEPTED` children).
- **Search reliability**: 13 broad queries returned `"Search unavailable"`; `/missions` always returned HTTP 500
  timeout. Totals from search can exceed fetched records (we capped broad searches at 200–600 records and saved raw
  pages). Raw search payloads preserve exact `total` and capped item counts.
- No data was submitted to Prove2me, and no external repository or `~/lean` was modified.

## 6. Artifact manifest (all under `~/newmath/round29/`)

- `prove2me-mining.md` — this report.
- `prove2me_index.json` — machine-readable index: `api_base`, `platform_version`, `skill_md_version`,
  `lean_toolchain`, `query_count`, `theorem_count`, per-query metadata, all 39 collection metadata, `top_theorems`
  and `open_opportunities` ID lists, and all 26,974 theorem records (IDs, names, titles, statuses, tags,
  statements, sources, matched queries/categories, and detail/submission/source paths where fetched).
- `prove2me_collections/` — `_collections_list.json`, one `<slug>.json` detail per collection, one `<slug>_missions.json` per collection (10,955 missions total), and `_fetch_summary.json`.
- `prove2me_search_raw/` (112 files) and `prove2me_search_raw2/` (89 files) — raw `/theorems` search responses.
- `prove2me_details/` — full `/theorems/{id}`, submissions, first-submission and submission-solution responses for 127 records; `prove2me_sources/` — 96 retrieved Lean solution files named `<theorem_name>.lean`.
- `prove2me_details_summary.json` — combined detail/submission/source manifest for the 127 fetched theorems.
- Pre-existing inputs left untouched: `prove2me_search.json`, `prove2me_search2.json`, `prove2me_search3.json`, `prove2me_collections.json`, `directive.md`.
