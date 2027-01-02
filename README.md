# ~/newmath — research workspace

Started **2026-12-29**.
**▶ Read `FINAL_REPORT.md` first** — the round-6 synthesis (discoveries, audit, plain-language
significance, applications, sci-fi brainstorm). Round-6 agent reports live in `round6/`.

**Round 7 execution:** Lean 4 formalization in `lean/berggren-zeta/` (sorry-free;
theorem `BerggrenZeta.berggren_closed_form`), paper drafts in `paper/short-paper.md`
and `paper/explicit-formula-note.md`; see `round7/EXECUTION_REPORT.md`.

**Latest — Round 46 (`round46/SUMMARY.md`):** **75 ZERO-SORRY LEAN 4 CORE MODULES (21,720 LINES)!** (`Golay24ExactDistance.lean` #72 proving exact `d(C₂₄)=8` & `d(C₂₃)=7` via 298-case algebraic compression + doubly-even induction, zero `native_decide`; `OctonaryChevalleyHensel.lean` #73 instantiating Mathlib Chevalley–Warning on octonary cubics + constructive Hensel one-step lifting over `ℤ`; `UmbralM24TwinedCharacter.lean` #74 certifying strictly non-vacuous `(1A, 2A)` $M_{24}$ character decompositions excluding degree `1` + unique `n=6` multiplicity in `{3520, 10395}`; `BrandtHomologicalCode37.lean` #75 proving general char-2 tensor-product `d1*d2=0` & instantiating `N=37` `K_3 ⊠ K_3` `[[18,2,3]]` with uniform weight-4 checks & 2 anticommuting weight-3 logical pairs; `47+28=75` zero-sorry modules, 21,720 lines, 1,373 theorems/lemmas, 0 forbidden tokens, `scripts/replay_audit.sh` standard axioms only); true free $C_\ell$-quotient lifted-product qLDPC (`[[36,6]]..[[108,6]]`, `4/4` `H_X H_Z^T=0`, beats random LDPC null); 10-prime Brandt 2-complex family ($N \le 101$) with rewired/ER nulls & exact $N=37$ $K_3 \boxtimes K_3$ diagnosis; non-paired octonary cubics ($F_{\mathrm{pos}}, F_{\mathrm{nd}}$ vs $F_1(1)=0$ & deg-8 CW null); first-principles Cheng $H^{(2)}_{2A}(\tau)$ (`6/6` ATLAS 2A exact, `3.94e-31` $\Gamma_0(2)$ Fricke modularity, `12/12` nontrivial `n=1..12` feasibility & honest uniqueness boundary) & transversal $\mathrm{PSL}_2(\mathbb{F}_{23})$ gates (`7–8/10000` vs `271/10000` swap null); 120-digit knot resurgence (`4_1: 18.45d`, `5_2: 15.11d`, `6_1: 8.38d`, honest `[4/4]` Vandermonde Froissart-doublet diagnosis); and $p$-adic BTZ scaling through $N=307$ (`|V|=26`, `0` Araki–Lieb violations). Mandatory audits `round46_audit.py` (**14/14 PASS**) + `round46b_audit.py` (**13/13 PASS**) = **27/27 PASS** (`ERRATA.md` §§29–30, `round46/manifest.sha256`).

### Round 46 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**75 modules!**) | `lean/berggren-zeta/BerggrenZeta/{Golay24ExactDistance,OctonaryChevalleyHensel,BrandtHomologicalCode37}.lean`, `lean/prove2me-bridge/Prove2meBridge/UmbralM24TwinedCharacter.lean` | `experiments/output_round46{,b}_audit.txt`, `intermission/output_lean_inventory.txt` | **75 modules** (21,720 lines, 1,373 theorems, std axioms) |
| 2. Lifted-Product & Brandt Family | `experiments/pythagorean_zeta_round46_lifted_product_qldpc.py`, `pythagorean_zeta_round46b_brandt_family.py` | `experiments/round46_lifted_product_qldpc.json`, `round46b_brandt_family.json` | PASS (`4/4` LP CSS; `10/10` Brandt $N\le 101$, $N=37$ $K_3\boxtimes K_3$) |
| 3. Twined $H^{(2)}_{2A}$, $n\le 12$ & Gates | `experiments/pythagorean_zeta_round46_umbral_twined_qec.py`, `pythagorean_zeta_round46b_m24_extended.py` | `experiments/round46_umbral_twined_qec.json`, `round46b_m24_extended.json` | PASS (`3.94e-31` Fricke, `12/12` $n\le 12$, disjoint 95% CIs) |
| 4. Non-Paired Octonary & Resurgence | `experiments/pythagorean_zeta_round46b_octonary_nontrivial.py`, `pythagorean_zeta_round46_multisaddle_resurgence.py` | `experiments/round46b_octonary_nontrivial.json`, `round46_multisaddle_resurgence.json` | PASS ($F_{\mathrm{pos}}/F_{\mathrm{nd}}$ CW/Hensel; `18.45/15.11/8.38`d, `[4/4]` Froissart logged) |
| 5. BTZ Scaling ($N \le 307$) | `experiments/pythagorean_zeta_round46_btz_scaling.py` | `experiments/output_round46_btz_scaling.txt`, `experiments/round46_btz_scaling.json` | H5A PASS (`|V|=26`, `0` AL viol, $f_{\mathrm{Page}}\approx 0.65$) |
| Mandatory audits & manifest | `experiments/round46_audit.py`, `experiments/round46b_audit.py` | `experiments/output_round46{,b}_audit.txt` (**27/27 PASS**), `round46/manifest.sha256` | `round46/SUMMARY.md`, `ERRATA.md` §§29–30 |

**Round 45 (`round45/SUMMARY.md`):** **70-MODULE LEAN 4 MILESTONE — 71 ZERO-SORRY CORE MODULES (20,791 LINES)!** (`Golay24SelfDual.lean` #69 certifying Extended Golay $C_{24}$ self-duality `G24 G24ᵀ=0`, rank 12, punctured `[[23,1,7]]` CSS `H23 H23ᵀ=0`, rank 11, logical `1₂₃`, & exact algebraic subgroup invariance `PSL₂(𝔽₂₃) ≤ Aut(C₂₄)`; `SatoTateMomentAlgebra.lean` #70 certifying exact `intervalIntegral` $\mathrm{SU}(2)$ vs. CM $N(U(1))$ moments $M_2=1=1$, $M_4=2\neq 3$; `ClassGroupD84Orthogonality.lean` #71 certifying exact $\mathrm{Cl}(-84)\cong C_2\times C_2$ character orthogonality, Fourier inversion, & Parseval; `44+27=71` zero-sorry modules, 20,791 lines, 1,326 theorems/lemmas, 0 forbidden tokens, `scripts/replay_audit.sh` standard axioms only); arithmetic Brandt 2-complex prototype (`4/4` exact `d1@d2=0 mod 2`, $N=37$ exhaustive `[[18,2,3]]`); octonary cubic Chevalley–Warning (`12/12`), Hensel smoothness (`12/12`), exact Hesse bad primes `{2,7}`, & $\sigma_\infty(F_1;16)=32.7868$; corrected $M_{24}$ 1A+2A character decomposition (`6/6`, zero trivial rep `1`), Golay Wilson 95% CIs (`5/5` disjoint), and honest knot $6_1$ multi-order Padé drift audit. Mandatory `round45_audit.py`: **14/14 PASS** (`ERRATA.md` §28).

### Round 45 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| A. Lean 4 (**71 modules!**) | `lean/berggren-zeta/BerggrenZeta/Golay24SelfDual.lean`, `lean/prove2me-bridge/Prove2meBridge/{SatoTateMomentAlgebra,ClassGroupD84Orthogonality}.lean` | `experiments/output_round45_audit.txt`, `intermission/output_lean_inventory.txt` | **71 modules** (20,791 lines, 1,326 theorems, std axioms) |
| B. Brandt 2-Complex | `experiments/pythagorean_zeta_round45_brandt_2complex.py` | `experiments/output_round45_brandt_2complex.txt`, `experiments/round45_brandt_2complex.json` | PASS (`4/4` `d1@d2=0`, $N=37$ exact `[[18,2,3]]`) |
| C. Octonary Local Audit | `experiments/pythagorean_zeta_round45_octonary_local.py` | `experiments/output_round45_octonary_local.txt`, `experiments/round45_octonary_local.json` | PASS (`12/12` CW/Hensel, Hesse `{2,7}`, $\sigma_\infty=32.79$) |
| D & E. Rigor Audits | `experiments/pythagorean_zeta_round45_rigor_audits.py` | `experiments/output_round45_rigor_audits.txt`, `experiments/round45_rigor_audits.json` | D/E1 PASS ($M_{24}$ 1A+2A, Wilson CIs); E2 Padé drift logged |
| Mandatory audit | `experiments/round45_audit.py` | `experiments/output_round45_audit.txt` (**14/14 PASS**) | `round45/SUMMARY.md`, `ERRATA.md` §28 |

**Round 44 (`round44/SUMMARY.md`):** **THE UNIVERSAL-TRUTH GATHERING — 68 ZERO-SORRY LEAN 4 CORE MODULES + KERNEL REPLAY!** (`UniversalSpectralBridge.lean` #66 minimal-interface master theorem uniting Graph RH, tachyon-free $p$-adic AdS/CFT, and holographic spectral gap across all 13 SQIsign eigenvalues; `OctonaryCubicDeltaSeed.lean` #67 certifying degree-3 homogeneity, Euler derivative identity, nonsingularity, & paired global solubility for 8-variable integer cubics; `UmbralM24DimensionSum.lean` #68 certifying exact $M_{24}$ irrep decompositions for $A_1..A_{10}$ & $2A_1..2A_{10}$; `scripts/replay_audit.sh` full dual-package kernel/axiom replay across `43+25=68` zero-sorry modules, standard axioms only); `~/lean/Catalog` gathering (`17,212` files, `9/9` gems), Birch/Sato–Tate moments on 6 non-CM SQIsign curves (`M_4~2, M_2_nz~1`) vs 2 CM null controls (`M_4~3, M_2_nz~2, 50% a_p=0`), & $D=-84$ ($C_2\times C_2$) pole cancellation (`<=0.0020`); `octonary-cubic` Deligne $O(p^4)$ sums (`20.87 / 104.72` vs `1,207.9` singular blowup) & Heath-Brown singular series `S(F_1)=1.01127104`; $M_{24}$-equivariant Golay `[[24,0,8]]` / `[[23,1,7]]` CSS QEC (`100/100` $M_{24}$ vs `0/100` $S_{24}$ null, **`223×`** at `p=0.01`); and chiral Stevedore knot $6_1$ complexified volume (`9.87`d, `CS=+6.7907`, off-real Borel–Padé `|Im|=0.0635`) & dynamical evaporating $p$-adic BTZ inverted-V Hawking Page curves (`5/5` `0->Peak->0` on $B_{101}, B_{199}$ vs thermal null). Mandatory `round44_audit.py`: **PASS** (`ERRATA.md` §27).

### Round 44 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**68 modules!**) | `lean/berggren-zeta/BerggrenZeta/{UniversalSpectralBridge,OctonaryCubicDeltaSeed}.lean`, `lean/prove2me-bridge/Prove2meBridge/UmbralM24DimensionSum.lean`, `scripts/replay_audit.sh` | `experiments/output_round44_audit.txt`, `intermission/output_lean_inventory.txt` | **68 modules** (kernel replay, std axioms) |
| 2. Catalog, Sato–Tate & $D=-84$ | `experiments/pythagorean_zeta_round44_catalog_unification.py` | `experiments/output_round44_catalog_unification.txt`, `experiments/round44_catalog_unification.json` | H2A/H2B PASS (`17,212` files, `9/9` gems, `0.0020` dial) |
| 3. Octonary Cubic Circle Method | `experiments/pythagorean_zeta_round44_octonary_cubic_circle.py` | `experiments/output_round44_octonary_cubic_circle.txt`, `experiments/round44_octonary_cubic_circle.json` | H3A PASS (`O(p^4)` vs `1208` blowup, `S(F_1)=1.0113`) |
| 4. $M_{24}$ Golay CSS & Umbral | `experiments/pythagorean_zeta_round44_moonshine_qec.py` | `experiments/output_round44_moonshine_qec.txt`, `experiments/round44_moonshine_qec.json` | H4A PASS (`[[23,1,7]]`, `100/100` $M_{24}$, `223×` QEC) |
| 5. Chiral $6_1$ & Evap BTZ Page | `experiments/pythagorean_zeta_round44_chiral61_evap_btz.py` | `experiments/output_round44_chiral61_evap_btz.txt`, `experiments/round44_chiral61_evap_btz.json` | H5A/H5B PASS (`9.87`d, `5/5` `0->Peak->0` Page curves) |
| Mandatory audit | `experiments/round44_audit.py` | `experiments/output_round44_audit.txt` (**PASS**) | `round44/SUMMARY.md`, `ERRATA.md` §27 |

**Round 43 (`round43/SUMMARY.md`):** **65 ZERO-SORRY LEAN 4 CORE MODULES!** (`LewisZagierPeriodCocycle.lean` #63 certifying `S`-slash involution, `S`-invariance of Lewis–Zagier 3-term period functions, & even/odd parity decomposition; `HolographicSubmodularity.lean` #64 certifying the exact graph-cut submodularity identity & Holographic Strong Subadditivity; `KauffmanSkeinBracket.lean` #65 certifying Kauffman loop symmetries, R1 framing cancellation, & Golden-Ratio Fibonacci quantum dimension `d(e^{3πi/5}) = φ`; `41+24=65` zero-sorry modules, 19,661 lines, 1,255 theorems/lemmas, standard axioms only); first-principles Mathieu $M_{24}$ Umbral Moonshine $H^{(2)}(\tau)$ (`45, 231, 770, 2277, 5796` exact single irreps, `<= 2.96e-15` Eichler shadow-completed $S$-modularity along Berggren $g_C^k(1/3)$ vs `>= 23.98` scrambled null); chiral hyperbolic knot $5_2$ complexified volume (**`12.63` exact digits** on `Vol(5_2)`, `CS(5_2) = -3.024128`, off-real complex Borel–Padé pole `|Im z_*| = 0.0814` vs `0.0` amphicheiral $4_1$); SQIsign Ramanujan Hypergraph-Product qLDPC `[[141, 27]]` (`H_X H_Z^T = 0 mod 2`, **`23.4×–44.1×`** single-shot suppression, beating Barbell null `4/4`); and discrete $p$-adic BTZ black-hole horizons & Page curves across 12 SQIsign graphs ($N \le 101$, `0` Araki–Lieb violations, `0` vacuum null asymmetry, `12/12` Page turnover). Mandatory `round43_audit.py`: **25/25 PASS** (`ERRATA.md` §26).

### Round 43 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**65 modules!**) | `lean/berggren-zeta/BerggrenZeta/{LewisZagierPeriodCocycle,KauffmanSkeinBracket}.lean`, `lean/prove2me-bridge/Prove2meBridge/HolographicSubmodularity.lean` | `experiments/output_round43_audit.txt`, `intermission/output_lean_inventory.txt` | **65 modules** (19,661 lines, 1,255 theorems, std axioms) |
| 2. $M_{24}$ Umbral Moonshine | `experiments/pythagorean_zeta_round43_umbral_moonshine.py` | `experiments/output_round43_umbral_moonshine.txt`, `experiments/round43_umbral_moonshine.json` | H2A/H2B PASS (`45..5796` irreps, `2.96e-15` $S$-modularity) |
| 3. Chiral $5_2$ Volume & CS | `experiments/pythagorean_zeta_round43_chiral_knot_cs.py` | `experiments/output_round43_chiral_knot_cs.txt`, `experiments/round43_chiral_knot_cs.json` | H3A PASS (`12.63`d, `CS=-3.0241`, off-real Borel–Padé) |
| 4. SQIsign HGP qLDPC | `experiments/pythagorean_zeta_round43_balanced_product_qldpc.py` | `experiments/output_round43_balanced_product_qldpc.txt`, `experiments/round43_balanced_product_qldpc.json` | H4A PASS (`[[141,27]]`, `44.1×` supp, `4/4` vs Barbell) |
| 5. $p$-Adic BTZ Page Curves | `experiments/pythagorean_zeta_round43_padic_btz_page.py` | `experiments/output_round43_padic_btz_page.txt`, `experiments/round43_padic_btz_page.json` | H5A PASS (`0` AL viol, `0` vac asym, `12/12` turnover) |
| Mandatory audit | `experiments/round43_audit.py` | `experiments/output_round43_audit.txt` (**25/25 PASS**) | `round43/SUMMARY.md`, `ERRATA.md` §26 |

**Round 42 (`round42/SUMMARY.md`):** **60-MODULE LEAN 4 DIAMOND MILESTONE — 62 ZERO-SORRY CORE MODULES!** (`SimplicialHodgeComplex.lean` #60 certifying the Discrete Hodge Kernel Theorem & $\mathbb{F}_2$ Homological CSS orthogonality; `RogersDilogarithmPentagon.lean` #61 certifying Abel's 5-term pentagon & $T_2$ Nahm elimination $2x_1^2=1$; `CheegerRyuTakayanagiBound.lean` #62 certifying the SQIsign Ramanujan cut bound $|\partial S|\ge\frac{(\sqrt{p}-1)^2}{2}|S|$; `39+23=62` zero-sorry modules, 19,233 lines, 1,224 theorems/lemmas, builds `8066/8742` jobs, standard axioms only); **16-digit** $\mathrm{SL}_2(\mathbb{Z})$ Maass cusp eigenvalues ($r_1=9.5336952614$, $r_2=12.1730083247$, $r_3=13.7797513519$, `|det|<=1.84e-12`) via 30-digit Mayer/Lewis–Zagier transfer operator & 5th-order mock theta $f_0(q)\to 2$; Borel–Padé `[3/3]` & Domb–Sykes instanton action of Figure-Eight knot $4_1$ (`0.6637/0.6568` vs $\operatorname{Vol}(4_1)/\pi=0.6461$, null `9.29`) & **5/5** rank-3 Zagier modular Nahm rationals vs **0/5** random nulls; 2D Homological HDX-qLDPC single-shot noisy-syndrome QEC (`43.25×–69.75×` suppression on `PGL_4(F_2)` at `p_meas=0.01`, `PG(2,F_3)` `8.19×` vs random `2.38×`); and Hybrid MITM+SK Fibonacci $T$-gate (`L=97`, `err=7.57e-04`, `11.8×` shorter than R41 SK depth-3) & **6,000/6,000 (`100%`)** Holographic MMI ($I_3\le 0$) with **`70.3×` stronger tripartite entanglement** at $N=101, p=5$. Mandatory `round42_audit.py`: **PASS** (`ERRATA.md` §25).

### Round 42 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**62 modules!**) | `lean/berggren-zeta/BerggrenZeta/{SimplicialHodgeComplex,RogersDilogarithmPentagon}.lean`, `lean/prove2me-bridge/Prove2meBridge/CheegerRyuTakayanagiBound.lean` | `experiments/output_round42_audit.txt`, `intermission/output_lean_inventory.txt` | **62 modules** (8066/8742 jobs, std axioms, 60+ Diamond!) |
| 2. Lewis–Zagier Maass & $f_0$ | `experiments/pythagorean_zeta_round42_lewis_zagier_maass.py` | `experiments/output_round42_lewis_zagier_maass.txt`, `experiments/round42_lewis_zagier_maass.json` | H2A/H2B PASS (`16.00` digits on $r_1,r_2,r_3$, $f_0\to 2$) |
| 3. Borel–Padé $4_1$ & Nahm-3 | `experiments/pythagorean_zeta_round42_knot_resurgence_nahm3.py` | `experiments/output_round42_knot_resurgence_nahm3.txt`, `experiments/round42_knot_resurgence_nahm3.json` | H3A/H3B PASS (`1.65–2.72%` action, `5/5` vs `0/5` Nahm) |
| 4. 2D HDX Single-Shot QEC | `experiments/pythagorean_zeta_round42_hdx_homological_qec.py` | `experiments/output_round42_hdx_homological_qec.txt`, `experiments/round42_hdx_homological_qec.json` | H4A PASS (`H_X H_Z^T=0`, `43–70×` single-shot supp) |
| 5. MITM Braids & MMI ($I_3\le 0$) | `experiments/pythagorean_zeta_round42_cyclotomic_braid_mmi.py` | `experiments/output_round42_cyclotomic_braid_mmi.txt`, `experiments/round42_cyclotomic_braid_mmi.json` | H5A/H5B PASS (`11.8×` shorter, `6000/6000` MMI, `70.3×` $|I_3|$) |
| Mandatory audit | `experiments/round42_audit.py` | `experiments/output_round42_audit.txt` (**27/27 PASS**) | `round42/SUMMARY.md`, `ERRATA.md` §25, `intermission/CROWN_JEWELS.md` |

**Round 41 (`round41/SUMMARY.md`):** **POST-GRAND-UNIFICATION WORLD-CLASS PURE-MATHEMATICS OFFENSIVE — 59 ZERO-SORRY LEAN 4 CORE MODULES!** (`FibonacciYangBaxterBraid.lean` #57 certifying exact Golden-Ratio $F^2=I$, $R^\dagger R=I$, & concrete Fibonacci Yang–Baxter $\sigma_1\sigma_2\sigma_1=\sigma_2\sigma_1\sigma_2$; `PadicAdSTachyonFree.lean` #58 certifying tachyon-free $p$-adic AdS/CFT across all 13 SQIsign Brandt eigenvalues $N\in\{11,14,15,23\}$; `EulerMZVRegularization.lean` #59 certifying exact finite-sum Euler weight-3 MZV $H_2(2,1,N)+R_E(N)=H(3,N)$; `37+22=59` zero-sorry modules, 18,688 lines, 1,197 theorems/lemmas, standard axioms only); Zagier Quantum Modular Forms on Berggren $\Lambda_{AC}$ (`6.42×10^{13}×` smooth cocycle collapse `2.26e-11` vs raw `1.45e+03` & null `1.15e+05`, exact Watson–Mordell mock theta `5.15e-34`); Hyperbolic Knot Volume Conjecture (**`12.12` exact digits** on `Vol(4_1)`, **`10.34` exact digits** on `Vol(5_2)`, Trefoil $3_1$ null $\to 0$) & **5/5** Zagier modular rank-2 Nahm rationals vs **0/5** random nulls; 2D $\mathrm{PGL}_3/\mathrm{PG}(n,\mathbb{F}_q)$ Ramanujan complexes (`d1@d2==0`, exact Solomon–Tits Betti `(1,0,64)` on `PGL_4(F_2)`, Hodge gap up to `57.9×` over random nulls); and Solovay–Kitaev depth-4 Fibonacci $T$-gate compilation (`7.20e-05`, `1,040×` over brute force) & exact `max-flow==min-cut` Ryu–Takayanagi entanglement on SQIsign Brandt graphs ($N\le 101$). Mandatory `round41_audit.py`: **PASS** (`ERRATA.md` §24).

### Round 41 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**59 modules!**) | `lean/berggren-zeta/BerggrenZeta/{FibonacciYangBaxterBraid,PadicAdSTachyonFree}.lean`, `lean/prove2me-bridge/Prove2meBridge/EulerMZVRegularization.lean` | `experiments/output_round41_audit.txt`, `intermission/output_lean_inventory.txt` | **59 modules** (18,688 lines, 1,197 theorems, std axioms) |
| 2. Quantum Modular Berggren | `experiments/pythagorean_zeta_round41_quantum_modular_berggren.py` | `experiments/output_round41_quantum_modular_berggren.txt`, `experiments/round41_quantum_modular_berggren.json` | H2A/H2B PASS (`6.42×10^{13}×` collapse, Watson `5.15e-34`) |
| 3. Knot Volume & Rank-2 Nahm | `experiments/pythagorean_zeta_round41_knot_volume_nahm.py` | `experiments/output_round41_knot_volume_nahm.txt`, `experiments/round41_knot_volume_nahm.json` | H3A/H3B PASS (`12.12` / `10.34` digits, `5/5` vs `0/5` Nahm) |
| 4. 2D $\mathrm{PGL}_3$ Complexes | `experiments/pythagorean_zeta_round41_pgl3_ramanujan_complex.py` | `experiments/output_round41_pgl3_ramanujan_complex.txt`, `experiments/round41_pgl3_ramanujan_complex.json` | H4A/H4B PASS (`d1@d2=0`, Betti `(1,0,64)`, `57.9×` Hodge gap) |
| 5. SK Braids & RT SQIsign | `experiments/pythagorean_zeta_round41_algebraic_braid_rt.py` | `experiments/output_round41_algebraic_braid_rt.txt`, `experiments/round41_algebraic_braid_rt.json` | H5A/H5B PASS (SK `7.20e-05`, `12/12` `max-flow==min-cut`) |
| Mandatory audit | `experiments/round41_audit.py` | `experiments/output_round41_audit.txt` (**31/31 PASS**) | `round41/SUMMARY.md`, `ERRATA.md` §24, `intermission/CROWN_JEWELS.md` |

**Round 40 (`round40/SUMMARY.md`):** **40TH-ROUND DIAMOND GRAND UNIFICATION — 56 ZERO-SORRY LEAN 4 CORE MODULES & ALL 7 HIDDEN GEMS COMPLETE!** (`WeilParityZeroForcing.lean` #54 fusing analytic Weil parity $\Lambda(\frac{1}{2})=0$ with odd-dim Majorana $\det H=0$; `MZVStuffleIdentity.lean` #55 proving the exact finite harmonic stuffle law over $\mathbb{Q}$; `SilverRatioPellSpine.lean` #56 certifying $\delta_S=1+\sqrt{2}$, $|a_k-b_k|=1$, and $\lambda_B=3+2\sqrt{2}$; `35+21=56` zero-sorry modules, 18,080 lines, 1,156 theorems/lemmas, builds `8062/8740` jobs, standard axioms only); universal non-Clifford Gross Code `[[144,12,12]]` + soft `[[15,1,3]]` distillation (`P_T_inj=0` at $\gamma=0.08, p_m=0$, 8D/24D ceilings PASS) & exact unitary Fibonacci anyon braiding (`Yang-Baxter 3.81e-16`, $T$-gate depth-16 `2.25e-2`); tachyon-free $p$-adic AdS/CFT holography & Brandt–Ihara Graph RH through genus-8 $N=101$ (`11` levels, `1.11e-16`, Alon–Boppana **`0.976738`**, `min_eig=+0.1083>0`, monotonic `G(d)`); exact 45-digit MZV Zagier dimensions **`[1,1,1,2,2,3,4]`** (`w=2..8`, PSLQ `2.82e-42`) & unitary $8\times 8$ Berggren boson sampling (`|sum-1|<=9.99e-16`); and Weil-parity Majorana zero modes (`|E_0|=3.22e-17` vs `0.200` null, CPTP `1.34e-14`) & 8-fold Silver-Ratio Ammann–Beenker quasicrystal QED (`1.78×` mean / `11×` peak IPR). Mandatory `round40_audit.py`: **PASS** (`ERRATA.md` §23).

### Round 40 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**56 modules!**) | `lean/prove2me-bridge/Prove2meBridge/WeilParityZeroForcing.lean`, `lean/berggren-zeta/BerggrenZeta/{MZVStuffleIdentity,SilverRatioPellSpine}.lean` | `experiments/output_round40_audit.txt`, `intermission/output_lean_inventory.txt` | **56 modules** (8062/8740 jobs, std axioms, All 7 Gems!) |
| 2. Universal Gross + Fibonacci | `experiments/pythagorean_zeta_round40_gross_magic_fibonacci.py` | `experiments/output_round40_gross_magic_fibonacci.txt` | H2A/H2B PASS (Yang–Baxter `3.81e-16`, 8D/24D ceilings PASS) |
| 3. $p$-Adic Holography ($N \le 101$) | `experiments/pythagorean_zeta_round40_padic_holography_101.py` | `experiments/output_round40_padic_holography_101.txt` | H3A/H3B PASS (`11` levels, `1.11e-16`, AB `0.9767`, `+0.1083>0`) |
| 4. MZV Zagier & Boson Sampling | `experiments/pythagorean_zeta_round40_mzv_boson_sampling.py` | `experiments/output_round40_mzv_boson_sampling.txt`, `experiments/round40_mzv_boson_sampling.json` | H4A/H4B PASS (`[1,1,1,2,2,3,4]` PSLQ `2.82e-42`, `|sum-1|<=1e-15`) |
| 5. Majorana & 8-Fold Quasicrystal | `experiments/round40_parity_majorana_quasicrystal.py` | `experiments/output_round40_parity_majorana_quasicrystal.txt`, `experiments/round40_parity_majorana_quasicrystal.json` | H5A/H5B PASS (`|E_0|=3.22e-17`, CPTP `1.34e-14`, `11×` peak IPR) |
| Mandatory audit | `experiments/round40_audit.py` | `experiments/output_round40_audit.txt` (**33/33 PASS**) | `round40/SUMMARY.md`, `ERRATA.md` §23, `intermission/CROWN_JEWELS.md` |

**Round 39 (`round39/SUMMARY.md`):** **53-module Lean 4 Hidden-Gems Fusion** (`NahmRogersRamanujanBridge.lean` #51 fusing Nahm $1-x=x^2$, Fibonacci anyons, $a_{23,2}^+$, and Rogers–Ramanujan mod $q^{10}$; `PrimeChordIncommensurability.lean` #52 proving $\mathbb{Q}$-linear independence of $\{\ln p\}$; `MittagLefflerMemoryBound.lean` #53 proving $E_\alpha(0)=1$ and $E_1(x)=\exp(x)$; `33+20=53` zero-sorry modules, 17,772 lines, 1,125 theorems/lemmas, builds `8060/8739` jobs, standard axioms only); Gross Code `[[144,12,12]]` transversal CNOT & fold-transversal Hadamard+Swap (`21/21` soft$\le$hard, `10.08×` fewer modes than $d=11$ surface surgery, 8D/24D ceilings PASS); tachyon-free $p$-adic AdS/CFT propagators across all 9 SQIsign levels $N\in\{11..71\}$ (`min_eig=+0.2361>0`, Graph RH `1.11e-16`, vs tachyonic non-Ramanujan controls for $p=2,3,5$); triple-product $\mathrm{SL}_2(\mathbb{F}_{11})^3$ ($\Delta_{11}^{\mathrm{tri}}=0.18502$, nulls `<=6.66e-16`) & Prime-Chord PSLR window-ceiling audit; and non-Markovian Mittag–Leffler Floquet QED & chiral EP encircling (exact $\alpha=1.0$ parity `<1e-14`, CPTP `1.55e-15`, $4.3\times 10^7\times$ survival boost). Mandatory `round39_audit.py`: **PASS** (`ERRATA.md` §22).

### Round 39 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**53 modules**) | `lean/berggren-zeta/BerggrenZeta/{NahmRogersRamanujanBridge,PrimeChordIncommensurability}.lean`, `lean/prove2me-bridge/Prove2meBridge/MittagLefflerMemoryBound.lean` | `experiments/output_round39_audit.txt`, `intermission/output_lean_inventory.txt` | **53 modules** (8060/8739 jobs, std axioms) |
| 2. Gross `[[144,12,12]]` Gates | `experiments/pythagorean_zeta_round39_gross_gates.py` | `experiments/output_round39_gross_gates.txt` | H2A/H2B PASS (symplectic exact, `21/21` soft$\le$hard) |
| 3. $p$-Adic AdS/CFT & $N=67,71$ | `experiments/pythagorean_zeta_round39_padic_brandt_ads.py` | `experiments/output_round39_padic_brandt_ads.txt` | H3A/H3B PASS (`+0.2361>0` vs tachyonic control, `1.11e-16`) |
| 4. Prime-Chord & $\mathrm{SL}_2(\mathbb{F}_{11})^3$ | `experiments/pythagorean_zeta_round39_primechord_product.py` | `experiments/output_round39_primechord_product.txt`, `experiments/round39_primechord_product.json` | H4B PASS ($\Delta_{11}^{\mathrm{tri}}=0.18502$, nulls `<=6.66e-16`); H4A ceiling |
| 5. Fractional Floquet & EP | `experiments/round39_fractional_floquet_dtc.py` | `experiments/output_round39_fractional_floquet_dtc.txt`, `experiments/round39_fractional_floquet_dtc.json` | H5B PASS (CPTP `1.55e-15`, $\alpha=1$ parity `<1e-14`); H5A neg |
| Mandatory audit | `experiments/round39_audit.py` | `experiments/output_round39_audit.txt` (PASS) | `round39/SUMMARY.md`, `ERRATA.md` §22, `intermission/CROWN_JEWELS.md` |

**Round 38 (`round38/SUMMARY.md`):** **50-MODULE LEAN 4 GOLDEN JUBILEE MILESTONE!** (`BrandtGenus2D23.lean` #48 certifying genus-2 irrational $\mathbb{Q}(\sqrt{5})$ Graph RH, `CSSOrthogonalityQLDPC.lean` #49 certifying universal BB qLDPC CSS orthogonality on IBM's `[[144,12,12]]` Gross Code & `[[72,12,6]]`, `ExceptionalPointJordanBlock.lean` #50 certifying defective EP coalescence & $2\sqrt{\epsilon}>2\epsilon$; `31+19=50` zero-sorry modules, 17,368 lines, 1,099 theorems/lemmas, builds `8058/8738` jobs, standard axioms only); IBM Gross Code `[[144,12,12]]` + soft GKP (`10.08×` mode-overhead reduction vs $d=11$ surface code, `30/30` soft$\le$hard at $p_m=0$, 8D/24D ceilings PASS, single-round `p_meas=0.005` wall logged); first-principles modular-polynomial Brandt–Ihara Graph RH across all 7 prime levels $N\in\{11,23,29,37,43,53,61\}$ (`max||u|-p^{-1/2}|=1.11e-16`, Alon–Boppana ratio `0.9279`) & 24D genus-4 Niemeier exact GCD `46,632,960`; unified $p=23$ product gap ($\Delta_{23}^{\mathrm{prod}}=0.18680$, `diag_null=7.77e-16`) & triple-product $\mathrm{SL}_2^3$ at $p=5,7$ (`nulls<=2.22e-16`); and chiral EP encircling with exact CPTP Lindblad (`asym=0.7095` vs `1.11e-16` Hermitian null, `|tr rho-1|<=2.00e-15`; smooth-drive $2T$ DTC negative). Mandatory `round38_audit.py`: **PASS** (`ERRATA.md` §21).

### Round 38 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (**50 modules!**) | `lean/berggren-zeta/BerggrenZeta/{BrandtGenus2D23,CSSOrthogonalityQLDPC}.lean`, `lean/prove2me-bridge/Prove2meBridge/ExceptionalPointJordanBlock.lean` | `experiments/output_round38_audit.txt`, `intermission/output_lean_inventory.txt` | **50 modules** (8058/8738 jobs, std axioms, Golden Jubilee!) |
| 2. IBM Gross `[[144,12,12]]` | `experiments/pythagorean_zeta_round38_gross_qldpc_gkp.py` | `experiments/output_round38_gross_qldpc_gkp.txt` | H2A/H2B PASS (`10.08×` mode gain, 8D/24D ceilings PASS) |
| 3. Brandt $N=11..61$ & Ikeda | `experiments/pythagorean_zeta_round38_brandt_higher_genus.py` | `experiments/output_round38_brandt_higher_genus.txt` | H3A/H3B PASS (`1.11e-16` Ihara RH, GCD `46,632,960`) |
| 4. $p=23$, $\mathrm{SL}_2^3$ & MSS | `experiments/pythagorean_zeta_round38_triple_product_mss.py` | `experiments/output_round38_triple_product_mss.txt`, `experiments/round38_triple_product_mss.json` | H4A PASS (`nulls<=2.22e-16`); H4B holds trivially |
| 5. Floquet DTC & Chiral EP | `experiments/round38_floquet_dtc_ep_braiding.py` | `experiments/output_round38_floquet_dtc_ep_braiding.txt`, `experiments/round38_floquet_dtc_ep_braiding.json` | H5A negative (DTC); H5B PASS (`asym=0.7095`, CPTP `2e-15`) |
| Mandatory audit | `experiments/round38_audit.py` | `experiments/output_round38_audit.txt` (PASS) | `round38/SUMMARY.md`, `ERRATA.md` §21, `intermission/CROWN_JEWELS.md` |

**Round 37 (`round37/SUMMARY.md`):** **47-module Lean 4 milestone (all 4 Intermission Cross-Era Bridges complete!)** (`ArtinTraceFactorization.lean` completing Bridge 4 on $S_3, D_5$, `B2C2SpinorEulerFactor.lean` certifying rank-2 palindromic self-duality & refuting the false $\tau(p)$ substitution, `FloquetUnitarySpectrum.lean` certifying $U^\dagger U=I \implies |\lambda|=1$; `29+18=47` zero-sorry modules, 16,884 lines, 1,049 theorems/lemmas, builds `8056/8737` jobs, standard axioms only); `[[72,12,6]]` Bivariate-Bicycle qLDPC + $E_8/\Lambda_{24}$ GKP (`4.17×` mode-overhead reduction vs $d=5$ surface code, `38/39` soft$\le$hard BP+OSD-0, 8D/24D MacWilliams ceilings PASS); higher-genus irrational Brandt–Ihara Graph RH for $N\in\{23,29,37\}$ (`max||u|-p^{-1/2}|=1.11e-16`) & mixed-shell genus-4 $J_8$ integrality (`9/9` up to $\det(2T_4)=32$); 6-prime $\mathrm{SL}_2\times\mathrm{SL}_2$ product gap through $p=17,19$ ($\Delta_{17}^{\mathrm{prod}}=0.17635, \Delta_{19}^{\mathrm{prod}}=0.17468$, `diag_null=4.44e-16`) & exact classical Berggren Lyapunov exponent $\chi_{\mathrm{cl}}=1.69612602$ (`|FD-HF|=5.82e-11`); and open CPTP Lindblad Floquet QED (`|tr rho-1|<=3.56e-15`, full 144-site physical EP negative, tuned 2-mode EP dimer $\alpha=0.50008$). Mandatory `round37_audit.py`: **43/43 PASS** (`ERRATA.md` §20).

### Round 37 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (47 modules) | `lean/prove2me-bridge/Prove2meBridge/{ArtinTraceFactorization,FloquetUnitarySpectrum}.lean`, `lean/berggren-zeta/BerggrenZeta/B2C2SpinorEulerFactor.lean` | `experiments/output_round37_audit.txt`, `intermission/output_lean_inventory.txt` | **47 modules** (8056/8737 jobs, std axioms, Bridge 4 complete) |
| 2. `[[72,12,6]]` BB qLDPC + GKP | `experiments/pythagorean_zeta_round37_qldpc_gkp.py` | `experiments/output_round37_qldpc_gkp.txt` | H2A/H2B PASS (`4.17×` mode gain, `38/39` soft$\le$hard) |
| 3. Brandt $N=23,29,37$ & $J_8$ | `experiments/pythagorean_zeta_round37_brandt_siegel.py` | `experiments/output_round37_brandt_siegel.txt` | H3A/H3B PASS (`1.11e-16` Ihara RH, `9/9` mixed-shell $J_8$) |
| 4. $\mathrm{SL}_2\times\mathrm{SL}_2$ $p=17,19$ & $\chi_{\mathrm{cl}}$ | `experiments/pythagorean_zeta_round37_product_lyapunov.py` | `experiments/output_round37_product_lyapunov.txt`, `experiments/round37_product_lyapunov.json` | H4A PASS (`diag_null=4.44e-16`); $\chi_{\mathrm{cl}}=1.696126$ |
| 5. Lindblad Floquet & EP | `experiments/round37_floquet_nonhermitian_ep.py` | `experiments/output_round37_floquet_nonhermitian_ep.txt`, `experiments/round37_floquet_nonhermitian_ep.json` | Lindblad PASS (`3.56e-15`); 144-site EP neg, 2-mode EP PASS |
| Mandatory audit | `experiments/round37_audit.py` | `experiments/output_round37_audit.txt` (43/43 PASS) | `round37/SUMMARY.md`, `ERRATA.md` §20, `intermission/CROWN_JEWELS.md` |

**Round 36 (`round36/SUMMARY.md`):** **44-module Lean 4 breakthrough milestone** (`BrandtLevel15Commutativity.lean`, `BrandtIharaRamanujanBridge.lean` certifying Ihara Graph RH across all 7 cuspidal Brandt eigenvalues at levels 11/14/15, `MacWilliams24DCertificate.lean` certifying normalized 24D Leech fidelity `< 3/10`, `BottIndexUnitaryInvariance.lean`; `28+16=44` zero-sorry modules, builds `8055/8735` jobs, standard axioms only); $B_2 \cong C_2 / \mathrm{Sp}_4$ Rosetta Bridge, Ikeda $I_4(\Delta)=J_8$ eigenvalue $\lambda_{J_8}(2)=8640$, and sharp 4-loop Leech spectral gap (`min det(2T4)=64` vs. `4`, ratio `16`, $r_{\Lambda_{24}}^{(4)}(2T_{D_4})=33{,}836{,}074{,}272{,}000$); soft-syndrome rotated surface code ($d=3,5$, `48/48` soft$\le$hard, 8D/24D ceilings PASS) & `[[15,1,3]]` magic-state distillation (`35p^3` calibrated, $\Lambda_{24}$ drops 3→2 rounds at $\gamma=0.08$); product-group $\mathrm{SL}_2(\mathbb{F}_p)\times\mathrm{SL}_2(\mathbb{F}_p)$ super-approximation ($\Delta_p^{\mathrm{prod}}\in[0.1383,0.1810]$ for $p=5..13$, Goursat & `<1e-13` null controls; OTOC negative); and non-equilibrium quench/Floquet 2D Cavity-QED (unitarity `<6.6e-14`, Bott quantized `<3.6e-15`, 3-ap specificity negative). Mandatory `round36_audit.py`: **49/49 PASS** (`ERRATA.md` §19).

### Round 36 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| 1. Lean 4 (44 modules) | `lean/berggren-zeta/BerggrenZeta/{BrandtLevel15Commutativity,BrandtIharaRamanujanBridge}.lean`, `lean/prove2me-bridge/Prove2meBridge/{MacWilliams24DCertificate,BottIndexUnitaryInvariance}.lean` | `experiments/output_round36_audit.txt`, `intermission/output_lean_inventory.txt` | **44 modules** (8055/8735 jobs, std axioms) |
| 2. $B_2\cong C_2$, $J_8$ & 4-Loop Leech | `experiments/pythagorean_zeta_round36_genus4_hecke_ikeda.py` | `experiments/output_round36_genus4_hecke_ikeda.txt` | H2A/H2B/H2C PASS ($\lambda_{J_8}(2)=8640$, gap `64`) |
| 3. Surface Code & `[[15,1,3]]` | `experiments/pythagorean_zeta_round36_gkp_surface_magic.py` | `experiments/output_round36_gkp_surface_magic.txt` | H3A/H3B PASS (`48/48` soft$\le$hard) |
| 4. $\mathrm{SL}_2\times\mathrm{SL}_2$ & OTOC | `experiments/pythagorean_zeta_round36_product_otoc.py` | `experiments/output_round36_product_otoc.txt`, `experiments/round36_product_otoc.json` | H4A PASS ($\Delta_p^{\mathrm{prod}}\ge 0.138$); H4B negative |
| 5. Floquet & Quench 2D QED | `experiments/round36_cavity_qed_floquet_quench.py` | `experiments/output_round36_cavity_qed_floquet_quench.txt`, `experiments/round36_cavity_qed_floquet_quench.json` | Unitarity/Bott PASS; H5A/H5B negative |
| Mandatory audit | `experiments/round36_audit.py` | `experiments/output_round36_audit.txt` (49/49 PASS) | `round36/SUMMARY.md`, `ERRATA.md` §19, `intermission/CROWN_JEWELS.md` |

**Round 35 (`round35/SUMMARY.md`):** baseline audit (`103/103` PASS); **40-module Lean 4 milestone** (`MacWilliamsDualCertificate.lean`, `SchottkyGenus4Gram.lean`, `BrandtLevel14Commutativity.lean`; `26+14=40` zero-sorry modules, builds `8053/8733` jobs, standard axioms only); genus-4 Schottky $J_8$ multi-Gram verification (`1,-1,2,6,-12,40`, `16/16` $\mathrm{GL}_4(\mathbb{Z})$ invariance, `33/33` $g\le 3$ vanishing) & 24D genus-3 Miyawaki $F_{12}$ (`1,18,164`) + 3-loop Leech spectral gap (`min det(2T3)=32` vs rootful `4`, ratio `8`); 12-mode $\Lambda_{24}$-GKP + Steane (`50,000` shots/point, `96/96` soft$\le$hard, `32/32` single-block MacWilliams ceiling pass, exact $\Lambda_{24}$/$E_8$ crossover $\sigma^*=0.2155/0.2136$); long-range SFF (no GUE ramp over shuffled null) & affine $\mathrm{SL}_2(\mathbb{Z})\ltimes\mathbb{Z}^2$ gap at $p=23$ ($\Delta_{23}^{\mathrm{aff}}=0.15483$, coboundary null exact); and topological Hofstadter-Chern + Hubbard 2D Cavity-QED (Bott/Kubo quantized to $\le 3.33\times 10^{-15}$, H5A/H5B 3-aperture specificity negative `<5%`). Mandatory `round35_audit.py`: **74/74 PASS** (`ERRATA.md` §18).

### Round 35 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| Baseline & corrections | `experiments/round35_baseline_audit.py` | `experiments/output_round35_baseline_audit.txt`, `experiments/round35_baseline_audit.json` | `round35/baseline-audit.md` (103/103 PASS) |
| 1. Lean 4 (40 modules) | `lean/prove2me-bridge/Prove2meBridge/MacWilliamsDualCertificate.lean`, `lean/berggren-zeta/BerggrenZeta/{SchottkyGenus4Gram,BrandtLevel14Commutativity}.lean` | `round35/output_round35_lean_track1_{berggren,bridge}_{build,axioms}.txt` | `round35/lean-track1.md` (8053/8733 jobs, std axioms) |
| 2. Genus-4 $J_8$ & Miyawaki | `experiments/pythagorean_zeta_round35_schottky_miyawaki.py` | `experiments/output_round35_schottky_miyawaki.txt` | `round35/track2-schottky-miyawaki.md` |
| 3. $\Lambda_{24}$-GKP + Steane | `experiments/pythagorean_zeta_round35_leech_concat_qec.py` | `experiments/output_round35_leech_concat_qec.txt` | Crossover $\sigma^*=0.2155/0.2136$; `ERRATA.md` §18 |
| 4. SFF & Affine $p=23$ | `experiments/pythagorean_zeta_round35_sff_affine.py` | `experiments/output_round35_sff_affine.txt`, `experiments/round35_sff_affine.json` | H4A negative; H4B $\Delta_{23}^{\mathrm{aff}}=0.15483$ |
| 5. Topological 2D QED | `experiments/round35_cavity_qed_topological.py` | `experiments/output_round35_cavity_qed_topological.txt`, `experiments/round35_cavity_qed_topological.json` | H5A/H5B negative (`<5%` vs matched single) |
| Mandatory audit | `experiments/round35_audit.py` | `experiments/output_round35_audit.txt` (74/74 PASS) | `round35/SUMMARY.md`, `ERRATA.md` §18 |

**Round 34 (`round34/SUMMARY.md`):** baseline audit (133/133 checks); Lean `BrandtHeckeCommutativity.lean`, `Gegenbauer24DTower.lean`, `AffineCoboundaryInvariance.lean` (builds 8051/8732 jobs, standard axioms; 34→37 modules); genus-4 Schottky separation of \(E_8^{\oplus2}\) vs \(D_{16}^+\) (exact zero g=1,2,3; g=4 \(D_4\) difference `5,160,960`, ratios `1,-1,2,6,-12,40` matching Cléry–van der Geer) and genus-3 Miyawaki/χ12; 24D Leech MacWilliams LP (20/20, primal-dual gap ≤9.895e-15, min margin `4.49513e-5`, exact `Fraction` dual certificates, mean relative gap 0.232689 vs E8 0.102133); Faure RMT (`W_AC` 137 levels `<r>=0.535991` GOE-consistent, `W_no_run` 37 levels `<r>=0.558580` cannot separate GOE/GUE, affine \(p=17,19\) gaps `0.18358,0.15772`, null control exact) and 2D Cavity-QED/Kubo (3-aperture-specific switch not established; spatial focusing dominates). Mandatory `round34_audit.py`: **72/72 PASS**.

**Round 33 (`round33/SUMMARY.md`):** baseline audit (95/95 checks); regularized finite-energy MacWilliams LP bounds for \(E_8\) GKP (20-point grid \(F_{\rm LP}\ge F_{E_8}\), primal-dual gap 2.723e-9, min gap 1.089e-3); Lean `QuaternionX015.lean`, `QuaternionNormBounds.lean`, `SiegelGramInvariance.lean` (builds 8049/8731, standard axioms; 34 modules total); gauge-covariant affine super-approximation on \(\mathcal W_{\text{no-run}}\) (`Δ_p^{\rm aff}∈[0.1058,0.1721]`, coboundary null control exact; H3B falsified: \(W_{AC}\) cleaner); genus-2 Niemeier theta/\(\chi_{12}\) extractions and SK Hecke audit (`2784, 107352`, not \(	au(p)\) formula; Leech min Gram det 12); Cavity-QED H5A null/falsified (max shift 5.317% at one point, randomized nulls <1.25%). Mandatory `round33_audit.py`: 70/70 PASS.

**Round 32 (`round32/SUMMARY.md`):** baseline audit (163/163 checks), cusp-free vs parabolic Weyl/BGS (H1A/H1B falsified: δ_AC=0.82895, δ_AB=0.71950, δ_no-run=0.39807; no-run β≈0.826 not δ; BGS gaps shrink), Lean `NonAbelianTraceCancellation.lean`, `QuaternionX014.lean`, `SymplecticHermiteLadder.lean` (builds 8047/8730, standard axioms), soft-syndrome E8/A2-GKP+Steane (H3A threshold shifts all negative) and genus-2 Siegel theta (weight-8 vanishing; χ10/χ12 extracted), and high-k scattering (unitarity 2.4e-14; H4A falsified; pole stability ~1e-5). Mandatory `round32_audit.py`: 71/71 PASS.

**Round 31 (`round31/SUMMARY.md`):** baseline audit (130/130), Weyl/BGS completion (51 accepted / 90 stability failures; Weyl exponent range-dependent/not established; Δ17/19/23 = 0.2364/0.2323/0.2402), Lean `FiniteAbelianPoleCancellation.lean` + `QuaternionX011.lean` (builds 8045/8729, standard axioms), finite-energy/lossy GKP (H3A falsified for E8; Leech conditional on loss; H3B f14/f15 confirmed), and 3-aperture 2D cavity (H4A falsified). Mandatory audit 58/58 PASS. Round 30 completed with Track 3 (`round30_audit.py` 36/36 PASS). See `ERRATA.md` §§11–12.

**Round 30 (`round30/SUMMARY.md`):** baseline audit (217 pass/3 known directive errors), Lean Track 1 (`DihedralForestD71.lean`, `GenericPoleCancellation.lean`, `E8Lattice` links; builds 8044/8728, standard axioms), Track 2 Leech-24 vector DB/router (global-scale H2A fails; per-24D-scale +54.3% relative; router wins at τ=2 only), Track 4 `S28`/`X0(11)`/GKP (H4A/H4B confirmed; GKP suppression normalization-dependent), Track 5 cavity/acoustic (H5A falsified; H5B chirp recovery PASS). Track 3 completed (51 accepted/90 stability failures; Weyl exponent not established; Δ17/19/23 = 0.2364/0.2323/0.2402); `round30_audit.py` 36/36 PASS.

**Round 29 (`round29/SUMMARY.md`):** six track/audit agents plus three Prove2me agents; `experiments/round29_audit.py` passes **58/58** checks. Highlights: complex Pollicott–Ruelle atlas (24 nonleading zeros, `Δ_ess=0.355511067`, principal family dominates `Δ_p∈[0.202,0.236]`); exact 8D `S_{24}` Wronskian and `D=-71` (`71.1.b.a`) confirmation; bit-exact uint24 Leech shell-3 codec (85,900-byte tables, all 16,773,120 indices, 50,000/50,000 roundtrips) with hybrid shell2+3 falsified; lossy acoustic TMM/OpenSCAD and negative 2D open-cavity gap test; Lean `InducedJumpMap.lean` and `E8HarmonicTower.lean`; and Prove2me access/mining plus a compiled `lean/prove2me-bridge/` integrating six accepted platform theorems.

### Round 29 deliverable table

| Track / area | Script / code | Output / data | Report / Lean |
|---|---|---|---|
| Baseline & corrections | `experiments/round29_baseline_audit.py` | `experiments/output_round29_baseline_audit.txt` | `round29/baseline-audit.md` |
| 1. Induced jump / E8 tower | `lean/berggren-zeta/BerggrenZeta/{InducedJumpMap,E8HarmonicTower}.lean` | build log `round29/lean-track1.md` | `round29/lean-track1.md` |
| 2. Complex Ruelle atlas | `experiments/pythagorean_zeta_round29_complex_ruelle.py` | `experiments/output_round29_complex_ruelle.txt`, `experiments/round29_resonance_table.json` | `round29/track2-complex-ruelle.md` |
| 3. `S_{24}` + `D=-71` | `experiments/pythagorean_zeta_round29_e8_s24_d71.py` | `experiments/output_round29_e8_s24_d71.txt` | `round29/track3-e8-s24-d71.md` |
| 4. uint24 codec / Hessian | `experiments/round29_llm_turyn_hessian.py` | `experiments/output_round29_llm_turyn_hessian.txt` | `round29/track4-turyn-hessian.md` |
| 5. Lossy acoustics / 2D / OpenSCAD | `experiments/round29_acoustic_lossy_2d.py`, `experiments/berggren_n2_acoustic_tube.scad` | `experiments/output_round29_acoustic_lossy_2d.txt` | `round29/track5-acoustic-2d.md` |
| Prove2me access/mining | `round29/round29_p2m_{query,fetch_candidates,fetch_sources}.py` | `round29/prove2me_index_curated.json`, `prove2me_index.json.gz`, `prove2me_raw_archive.tar.gz` | `round29/prove2me-mining.md`, `prove2me-opportunities.md` |
| Prove2me Lean bridge | `lean/prove2me-bridge/` (v4.33.1) | build log `round29/output_round29_prove2me_bridge.txt` | `round29/prove2me-lean-integration.md` |
| Mandatory audit | `experiments/round29_audit.py` | `experiments/output_round29_audit.txt` (58/58 PASS) | `round29/SUMMARY.md`, `ERRATA.md` §9 |

**Latest — Round 28 (`round28/SUMMARY.md`):** five tracks + two application audits.
Induced congruence Ruelle operator (corrected p≥7 resonance error; Δ_p∈[0.202,0.287]);
Lean `DihedralForestD47.lean` and `E8HarmonicDelta.lean` (corrected C8, Laplacian theorem,
8041 jobs); E8 harmonic tower P12/P14/P18/P20 (exact E4Δ, E6Δ, E4E6Δ, weight24 eigenforms);
LLM quantization falsification (Leech shell3 +1.082 dB <1.5 dB criterion, E8 2-bit gains);
TMM fractal filter (no consistent advantage, acoustic low-hum claim falsified); Application
2/3 audits; 36/36 mandatory audit checks pass.

**Round 27 (`round27/SUMMARY.md`):** audit and scientific tests of the Round-26 paper/plan (`paper/pythagorean-trees-rational-scaling-audited-v26.tex`, 503 lines). Results: \(D=23\) raw cosine sums give dips resolving 15 zeros (offset 2e-5 at X=1e6), \(D=47\) exact cos-weighted \(L_1,L_2\) match `47.1.b.a`, \(D=31\) matches `31.1.b.a`; BGS misapplied to \(\Gamma_\theta\) (phase diagrams corrected), Tunnell theorem verified (0 mismatches n≤2000) but quadruple-shell BSD claim falsified; exact 8D harmonic \(P_8\) gives \(\theta_{E_8,P_8}=34560\Delta\); Maass \(r_2\)/group/length claims corrected; Lean `CubicForestD23.lean` added and parabolic bound improved to 19/20.

**Round 26 (`round26/SUMMARY.md`):** audit/correction of the latest synthesis paper
(`paper/pythagorean-trees-rational-scaling-audited-v25.tex`, 421 lines) and the five
Frontier tests: exact \(D=-23,h=3\) class-character identity \(Z_{Q_1}-\frac12(Z_{Q_2}+Z_{Q_3})=2L(s,\eta\eta_{23})\); harmonic \(k=4\) quadruple cusp identity \(\theta_{H_4}=12f_{11/2}\); exact \(\delta_{AC}=0.8289509287\pm2e-9\) plus Ruelle resonance/phase diagram; Leech–\(E_8^3\) primitive difference \(-720L(\Delta,s)/\zeta(2s)\); and Lean `ParabolicSubmonoid.lean` proving summability of \(\{A,C\}^*\) at \(49/50\) (no sorry, standard axioms).

**Round 25 (`round25/SUMMARY.md`):** audit of the revised synthesis paper and five-track
stress test. Core norm-indexed identities confirmed; Corollary 3.2 missing `ζ(2s)`,
spectral section, area=Witten (`B₂/C₂`, not `su(3)`), class-number forest, and
quadruple/BSD claims corrected in **`paper/pythagorean-trees-rational-scaling-audited.tex`**.
Hurwitz zeta equals `D4` theta and `θ3³` is pure Eisenstein (no BSD link); `D=5` has no
two-tree forest but class-labelled differences isolate a genus Hecke L-function; `{A,C}*`
semigroup attractor has dimension `δ≈0.828` while its group limit set is the full circle;
Berggren transfer operator gives no new Maass eigenvalues; Lean
`BoundaryCorrection.lean` + `PerronKernel.lean` formalized (build 8036, standard axioms).

**Round 24 (`round24/SUMMARY.md`):** full audit of the submitted Berggren–Riemann paper
(scaling errors corrected; true square-root-height pole theorem salvaged); exploratory
results on generalized quadratic-form trees, depth/branch-restricted zetas, Pythagorean
quadruple zetas (no BSD link), corrected spectral detector (6/6 zero peaks), and negative
ML/GUE test. **Errata:** non-simply-laced `B/C/G₂` formulas in the Round-22/23 PGL paper
and `RootSystemHeightZeta.lean` are superseded by `round23/audit-roadmap.md`; see `ERRATA.md`.

**Round 22 (`round22/SUMMARY.md`):** generalized Bruhat–Tits/root-system face theorem for
adjoint height zetas with explicit `A,B,C,D,G₂` formulas and general cusp-tail identity
(non-simply-laced entries superseded by Round-23 audit); exact numerical PGL verification
and residue-divisor correction; Lean `PGLHeightZeta.lean`; standalone Lean v4.34.1
`gln-artin` project (Hilbert class fields `Q(√-5),Q(√-23),Q(ζ₃)`); MZV certificates and
Lean `mzv` project.

**Round 21 (`round21/SUMMARY.md`):** PGL Bruhat–Tits height zeta rational-scale family with
all-rank rational formula, vertical pole lattices, exact log-periodic cusp-tail identity,
and automatic non-cancellation for `Z_d/ζ(ds)`; plus standalone Lean extension formalizing
formal Dirichlet-series inverse/quotient algebra, number-field ideal-pair character
inversion, abstract `ArtinTransport`, Hilbert-class-field interface/models, and unit-ideal
model. See `paper/round21-addendum.md`.

**Round 20 (`round20/SUMMARY.md`):** Catalog and AI-lab mining sweep:
compiled/usable Catalog assets vs broken modules, 15+ hidden gems, `gln`/`formal-papers`
formal class-field/Perron/Selberg/MZV resources, a formalization audit/blueprint, and
top new theorem candidates (Berggren zero-collapse, PGL height zeta cusp-tail identity,
Hilbert class field Dedekind factorization, primitive E8 formula, graph/tropical
Jacobians, and more).

**Round 19 (`round19/SUMMARY.md`):** unconditional mean-square bound improved to
`∫|A(1/4+it)|² ≪ T^{165/119+ε}`; rigorous `C_c^∞` zero-sum theorem with complete residue
bookkeeping and 60 nonzero `A(ρ_j/4)` values (97–99% variance explained); conditional
Maass asymptotic theorem with new Mayer eigenvalues/residues and parity statistics;
number-field unweighted ceiling `X^{1/2+ε}` under ERH+Lindelöf with 81 nonzero residues
and exact main constants; level-2 MZV relation-dimension formulas and corrections;
`paper/round19-addendum.md`.

**Round 18 (`round18/SUMMARY.md`):** unconditional mean-square bound
`∫|A(1/4+it)|² ≪ T^{3/2} log^4 T` (superseded by Round 19); numerical detection of
rescaled Maass frequencies `r_j/d`; number-field rational-scale Hecke-zero theorem;
rigorous explicit zero-sum + 40 nonzero `A(ρ_j/4)` values; colored level-2 MZV relation
analysis; exact special values/companion matrix; Lean II; papers updated.

**Round 17 (`round17/SUMMARY.md`):** general twisted class-group inverse theorem
(including ray classes and a new genus-2 `C3` curve) and number-field ideal-pair theorem
linked to Hilbert class fields; unconditional mean-square bound
`∫|A(1/4+it)|² ≪ T^{419/273+ε}` (superseded by Round 18); exact positive generalized
Maass expansion with first 10 Maass eigenvalues/residues; corrections and full rank-6
kernel at `D=6` for B₂ multiple Witten relations; three drafted papers in `paper/`; and
extended Lean formalization.

**Round 16 (`round16/SUMMARY.md`):** twisted class-group function-field inverse
theorem with class-group character recovery; primitive cusp-form quotients as pure
scaled-zero waves with numerical `γ_j/d` detection; rescaled Maass zeros realized via a
positive generalized closed-geodesic expansion; refutation at `D=6` of the relation-module
conjecture; converse polarity theorem and exact zero-sum formula; mean-square at
`σ=1/4` reduced to a signed additive-energy estimate and numerically consistent with
`2.91 T log T`; and a standalone Lean project `lean/rational-scale/` formalizing the
seed-splitting identities and exact rational values.

**Round 15 (`round15/SUMMARY.md`):** function-field inverse theorem recovering `P_C`
from primitive Pythagorean counts and proof that only the `F₃` elliptic example has
class number one in positive genus; root-lattice primitive theta family `A₂,D₄,E₆,E₇,E₈`
(with universal `Z^prim(0)=2` and E₈ Perron growth obstruction); complete `A₂` cubic seed
theorem and exact primitive/multiple values; exact analytic-continuation area–angle values
(including `4πG/(9ζ(3))`, `π²ζ(3)/(15ζ(5))`, `Γ(1/4)^16`); Maass-isolating Selberg quotient
`N_d` and derivatives; and the universal Perron growth barrier for sharp unweighted
rational-scale asymptotics.

**Round 14 (`round14/SUMMARY.md`):** direct numerical non-cancellation for `A₂/B₂/G₂`
(first 20/8/8 zero values, amplitude/phase matches); rigorous Selberg-zeta cancellation with
numerical `Z_S(2/3), Z_S(3/5)` and residues; a general function-field Pythagorean theorem
with quarter-scaled Frobenius poles; exact degree-9 `G₂` multiple Witten values at `s=4`;
all-`r` area–angle moment identities and the complete twisted Gaussian tower; the new
primitive `E₈` Dirichlet series `240ζ(s)ζ(s−3)/ζ(2s)`; and further evidence that `(L*)`
remains the central open growth gap.

**Round 13 (`round13/SUMMARY.md`):** family-384 ERH/RH kernel-checked in Lean 4.34.1
(standard axioms only), making the smoothed `O_{w,ε}(X^{1/8+ε})` theorem unconditional
(modulo published Zhai/Titchmarsh growth bounds); detection of scaled-zero frequencies
`γ_j/4, γ_j/6, γ_j/3`; Selberg-zeta cancellation; new exact multiple-Witten rational
families; twisted `η(3z)^8` area–angle identities; real-quadratic primitive zeta; and an
exact function-field model with quarter-scaled Frobenius eigenvalues. All newer Lean
artifacts live under `~/newmath/lean/`; `~/lean` remains untouched.

This directory collects everything known from this research session: six parallel
research briefs (each comparing the user's Lean catalog `~/lean/Catalog` against the
external formal-math repositories and checking the literature), plus the analysis and
new identities derived while assembling them.

> **Honesty note.** These documents distinguish three things throughout:
> (a) results **already machine-checked** in `~/lean/Catalog` (sorry-free Lean files),
> (b) results **proved in another repo** (e.g. deepmind's Lehmer asymptotic, openai/math's
> zero-free half-plane), and (c) **new derivations** from this session that are not yet
> formalized or peer-reviewed (especially the Berggren-zeta closed form).
> Nothing here has been built/compiled in this session unless stated otherwise.

---

## The headline results

### 1. Berggren tree zeta function — exact closed form (NEW)
For the Berggren / Barning–Hall tree of primitive Pythagorean triples with hypotenuse
`c(w)`, the Dirichlet series `Z(s) = Σ_w c(w)^{-s}` satisfies, for `Re s > 1`,

```
Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1 + 2^{-s})·ζ(2s)) − 1 )
```

where `χ₄` is the non-principal character mod 4. Equivalently
`2·Z(s) + 1 = ζ_{ℚ(i)}(s) / ((1 + 2^{-s})·ζ(2s))`, the Dedekind zeta function of the
Gaussian field divided by `ζ(2s)` and a 2-adic factor.
Consequences: residue `1/(2π)`, asymptotic `Z(s) ~ 1/(2π(s−1))`, unconditional meromorphic
continuation to `Re s > 1/2` with a single simple pole at `s = 1`.

Later refinements (2026-12-29, second session):
- **Character twists** `Z_ψ(s) = ½(L(s,ψ)L(s,ψχ₄)/((1+ψ(2)2^{−s})L(2s,ψ²)) − 1)`;
- **Angle twists are Hecke L-functions**: for `4 ∣ k`,
  `Σ_w cos(kθ(w)) c(w)^{−s} = ½(L(s,ψ_k)(1−e^{iπk/4}2^{−s})/((1−2^{−2s})ζ(2s)) − 1)`;
- **`d=2` cousin** `½ζ(s)L(s,χ_{−8})/ζ(2s) − ½ − ½2^{−s}`;
- **`gln` bridge**: gln's `entireZeta_ne_zero` gives the continuation, and its
  `HeckeCharacter.InfinityType` / `hecke_functional_equation` host the angle twists.
→ `results/berggren-zeta-closed-form.md`, `results/gln-bridge.md`,
`experiments/`, `essays/pythagorean-tree-and-the-langlands-door.md`
(full brief: `briefs/02-berggren-zeta.md`)

Round 2 (third session) — the family extends:
- **Universal primitive-element zeta**: for any imaginary quadratic field of class
  number 1, `P_K(s) = w_K ζ_K(s)/ζ(2s)` (verified for `D = −4, −8, −3, −7`).
- **Residue**: `Res_{s=1} P_K = 12/(π√|D_K|)` — independent of `h_K` and `w_K`
  (corrected in round 3; for `h=1` this equals `12h/(π√D)`, and for `D=−20, h=2`
  we verified `12/(π√20)=0.8541`). The class number lives in the finite parts.
- **Eisensteinian forest zeta** (Zimhoni's 60° triangles):
  `W_E(s) = ½(ζ(s)L(s,χ_{−3})/((1+3^{−s})ζ(2s)) − 1)` (verified).
- **ℚ(√−3) Hecke angle twist** (infinity type 6): verified at `s = 2`.
→ `results/eisenstein-and-class-number-bridges.md`,
`experiments/pythagorean_zeta_round2.py` (+ `output_round2.txt`),
`essays/the-forest-next-door.md`

Round 3 (fourth session) — zeros and class groups:
- **Residue correction**: `Res P_K = 12/(π√|D|)` independent of `h`.
- **Class number 2**: `P_K(s) = [ζ_K(s) + L(s,χ_{d1})L(s,χ_{d2})]/ζ(2s)` for
  `D = d1·d2`; verified for `D = −20, −15, −24` (genus theory).
- **Half-scaled zeros**: poles of `Z(s)` at `s = ρ/2` for zeros `ρ` of ζ;
  RH ⟺ non-trivial poles on `Re = 1/4` (modulo cancellations); hence
  `A(X) = Σ_{c≤X} a(c) = X/(2π) + O(X^{1/4+ε})` under RH. Numerics at `X=10^6`:
  error −15.94 vs `X^{1/4}=31.6`.
- **Two extremal lattices**: square (ℤ[i]) and hexagonal (ℤ[ω]) — the two equality
  cases of `covRad_eq_third_iff` — are the two tree rings.
→ `results/riemann-zeros-and-class-groups.md`,
`experiments/pythagorean_zeta_round3.py` (+ `output_round3.txt`),
`essays/half-scaled-zeros.md`

Round 4 (fifth session) — all sides + class number 3:
- **Leg zeta functions also collapse** (correction): with seeds `(m,n)`,
  `Z_a(s) = Σ(m²−n²)^{−s} = ½((1−2^{−s})/(1+2^{−s})·ζ(s)²/ζ(2s) − 1)`,
  `Z_b(s) = Σ(2mn)^{−s} = 2^{−2s}ζ(s)²/((1+2^{−s})ζ(2s))`; both double poles at 1
  with leading coefficient `1/π²`.
- **Class number 3** (`D=−23`, class group C₃, order-3 Hecke character):
  `P_K(s) = (2/3)(ζ_K + 2L(s,χ))/ζ(2s)` verified at s = 2, 3.
- **Class-number ladder** `P_K = (w/h)Σ_χ L_K(s,χ)/ζ(2s)` verified for h = 1, 2, 3.
- **Structure**: hypotenuse = anisotropic norm form ↔ Dedekind zeta; legs = split
  quadratic forms ↔ `ζ(s)²/ζ(2s)`; angle ↔ Hecke L-functions.
→ `results/all-sides-and-class-number-three.md`,
`experiments/pythagorean_zeta_round4.py` (+ `output_round4.txt`),
`essays/all-three-sides.md`

Round 5 (sixth session) — the area is a Witten B₂ zeta; the general proof:
- **Theorem (proved)**: for every imaginary quadratic `K`,
  `P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ∈Cl(K)^∨} L_K(s,χ)` (proof: character
  orthogonality + Euler factors split/inert/ramified).
- **Area = Witten B₂**: `Z_Δ(s) = ζ_{B₂}(s) / (6^s (1+2^{-2s}) ζ(4s))`;
  Witten's volume formula ⇒ `Z_Δ(2k) ∈ ℚ`. Verified:
  `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138`, `Z_Δ(6)=20757175/968383680827`;
  recovers Lambek–Moser constant `Γ(1/4)²/(√2 π^{5/2})`.
- **Perimeter** does not collapse (reduces to an alternating Euler double sum).
- **Second moment** heuristic: `Σ a(n)² ~ (H(1)/4) X log X` (numeric trend).
→ `results/area-witten-and-general-proof.md`,
`experiments/pythagorean_zeta_round5.py` (+ `output_round5.txt`),
`essays/the-area-is-a-lie-algebra.md`

### 2. Pythagorean triplets and factoring — honest answer: NO complexity-class improvement
The user's own catalog already proves the reasons: fixed polynomial invariants of `N` are
worthless (`polyWitness_eq_gcd_const`), collision reveals need `> √N` tuples and span `≥ p`
(`tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`), and the
Berggren tree is an information-neutral re-encoding of `p` (`node_ratio_identity`,
`word_recovers_factorization`) — a tree walk is Fermat's `Θ(√N)` search in ternary
clothing. Neither `openai/math` (382 families) nor `anthropics/crypto-notes` (224 notes)
contains an integer-factoring complexity result.
→ `results/pythagorean-factoring-frontier.md` (brief 06)

### 3. Class-restricted collision-factoring barrier (3SUM–factoring synthesis)
The originally requested conditional ("no factoring in `o(√N)` unless 3SUM fails") is
**vacuous**: the 3SUM hypothesis was refuted by the very paper formal-math's `3sum-apsp`
formalizes (Alman–Vassilevska Williams, arXiv:2610.06783). What survives is an
unconditional, class-restricted barrier that can be ported into formal-math's word-RAM
model as a Palomar project (`collision_factoring_not_subroot`), plus a three-language
"Rosetta" packaging (arithmetic ↔ tropical ↔ complexity).
→ `results/collision-factoring-barrier.md`, `results/rosetta-three-languages.md` (briefs 01, 05)

### 4. Rank-2 lattice covering radius — exact formula, first machine-checked
Exact covering radius `μ(Q) = ac(a−b+c)/(4ac−b²)` for reduced binary quadratic forms,
with sharp `λ₁/3 ≤ μ`, equality iff hexagonal/rectangular, a complete enumerator.
The formula is classical (Clark–Jagy Thm 5.1); the contribution is the first machine-checked
exact rank-2 covering radius with equality cases. It is complementary to `openai/math`
families 090 (triangular-lattice optimality) and 092 (covering density `Θ(n log n)`).
→ `results/rank2-lattice-covering.md` (brief 04)

### 5. Algebraic circuits → `vp-vnp`
Three-way model comparison: catalog `AlgCircuit` ↔ formal-math `Statement.Computes`
(primary target: exact match, `CommSemiring`, leaf-counted size) ↔ openai/math
`Computes` (field, free leaves, subtraction — makes `size_ge_depth+1` false).
Bridge lemmas B1–B4 identified; gate reuse does not invalidate depth/degree bounds.
→ `results/algcircuit-vp-vnp.md` (brief 03)

---

## Directory map

```
~/newmath/
  README.md                              this file
  results/
    berggren-zeta-closed-form.md         headline new result + all context
    gln-bridge.md                        gln ↔ Berggren zeta: Dedekind, Hecke, CFT, pins
    eisenstein-and-class-number-bridges.md   round 2: P_K, class number, Eisenstein forest, Hecke twist
    riemann-zeros-and-class-groups.md    round 3: residue correction, class number 2, half-scaled zeros
    all-sides-and-class-number-three.md  round 4: leg zetas collapse, class number 3 (D=-23)
    area-witten-and-general-proof.md     round 5: general class-group theorem; area = Witten B2 zeta
    pythagorean-factoring-frontier.md    honest "no" + the barrier suite
    collision-factoring-barrier.md       3SUM/collision barrier + word-RAM statement
    rank2-lattice-covering.md            exact rank-2 covering radius library
    algcircuit-vp-vnp.md                 circuit-model alignment
    rosetta-three-languages.md           one result, three languages
  program/
    research-program.md                  synthesis, ranking, next actions
    open-mathematics.md                  significance + areas opened
    whats-next.md                        roadmap; honest answer on factoring/crypto
  experiments/
    pythagorean_zeta_experiments.py      reproducible numerical checks (5 experiments)
    output.txt                           captured run
    pythagorean_zeta_round2.py           round 2: P_K fields, Eisenstein forest, Hecke twist
    output_round2.txt                    captured run
    pythagorean_zeta_round3.py           round 3: residue, class number 2, error table
    output_round3.txt                    captured run
    pythagorean_zeta_round4.py           round 4: leg zeta closed forms, class number 3 (D=-23)
    output_round4.txt                    captured run
    pythagorean_zeta_round5.py           round 5: area = Witten B2, counts, second moment, perimeter
    output_round5.txt                    captured run
    README.md                            what each experiment verified + gotchas
  essays/
    pythagorean-tree-and-the-langlands-door.md   Scientific American–style feature
    the-forest-next-door.md              companion feature: Eisenstein forest + class numbers
    half-scaled-zeros.md                 round 3 feature: Riemann zeros at half scale + class group
    all-three-sides.md                   round 4 feature: all three sides + class number 3
    the-area-is-a-lie-algebra.md         round 5 feature: area = Witten B2 zeta
  reference/
    repos-and-pins.md                    external repos, toolchain/Mathlib pins, key facts
  round6/                               round-6 agent reports (audit, h=4, significance, apps, sci-fi)
  round7/EXECUTION_REPORT.md            Lean formalization + paper drafts execution report
  round8/                               HN math scan, ELI12, new connections, crypto boundary survey
  round9/                               Witten/so(5), CM newforms, h=5, catalog links, novelty/headline
  round10/                              Witten G2 identity, rational-scale zeros framework, B2 Lean instance
  round11/                              scaled-zero theorem, close-gap, G2 theory, catalog experiments, repo scan
  round12/                              md corpus scan, G2 Lean instance, paper draft, factoring/quantum md, growth/ERH
  round13/                              ERH kernel-check, scaled-zero signal, Selberg cancellation, multiple zetas, area-angle, Pell, function-field
  round14/                              A2/G2 direct non-cancellation, Selberg numerics, general function-field, degree-9 Witten, all-r moments, E8, growth II
  round15/                              inverse function-field theorem, root-lattice theta family, A2 cubic tower, special values, Selberg/Maass divisor, growth barrier
  round16/                              twisted class-group inverse, cusp waves, Maass realization, relation refutation, converse polarity, mean-square, Lean rational-scale
  round17/                              general/ray/number-field class-group inverses, mean-square 419/273 bound, Maass II, multiple-Witten IV, papers, Lean extensions
  round18/                              mean-square 3/2 log^4, Maass frequency detection, number-field scale theorem, explicit zero-sum/40 zeros, MZV V, Lean II, papers
  round19/                              mean-square 165/119, full C_c^∞ zero-sum/60 zeros, Maass III, number-field unweighted 1/2, MZV relation formulas, blueprint
  round20/                              Catalog & AI-lab mining: usable modules, hidden gems, formal audit, deep-dive theorem candidates
  round21/                              PGL height zeta; Lean Artin transport/formal L-series inverse formalization
  round22/                              generalized Bruhat–Tits height zeta, PGL numerics/Lean, gln-artin Lean project, MZV certificates
  round23/                              OD-T/mean-square 4/3, (L*) attack, PGL audit/corrections, Lean root-system PGL, gln ray/real extension
  round24/                              audit of submitted Berggren–Riemann paper, corrected detector, generalized forms, depth/branches, quadruples, ML assessment
  round25/                              revised-paper audit/corrected LaTeX, D=5 forests, Hurwitz/Waldspurger negative, transfer/subtree dynamics, Lean boundary/Perron
  round26/                              latest-paper audit, D=23 GL2 identity, harmonic quadruples, Ruelle resonances, E8/Leech/Delta, Lean ParabolicSubmonoid
  round27/                              Round-26 paper/plan audit, D=23/31/47 zeros, BGS/Ruelle phase diagram, Tunnell/BSD tests, 8D E8 P8 harmonic, Maass corrections, Lean CubicForestD23/19-20 bound
  round28/                              induced Ruelle, Lean D=47/E8 harmonic, E8 tower P12-P20, LLM lattice quant, TMM fractal filter, Application 2/3 audits
  round29/                              baseline audit, complex Ruelle atlas, S24/D=71, uint24 codec, lossy acoustics/OpenSCAD, Prove2me mining/bridge
  round30/                              baseline audit, Lean D71/GenericPoleCancellation, Leech-24 RAG/router, S28/X0(11)/GKP, 3-aperture cavity; Track3 Weyl/BGS
  round31/                              Weyl/BGS completion, FiniteAbelianPoleCancellation/QuaternionX011 Lean, finite-energy/lossy GKP, 3-aperture cavity
  round32/                              phase Weyl/BGS, NonAbelian/X014/Hermite Lean, GKP+Steane, genus-2 Siegel theta, high-k scattering
  round33/                              MacWilliams LP, Lean X015/NormBounds/SiegelGram, affine super-approx/Faure, genus-2 Niemeier, Cavity-QED null
  round34/                              Lean Brandt/Gegenbauer-d/affine, genus-4 Schottky/genus-3 Miyawaki, 24D Leech LP, Faure RMT, 2D Cavity-QED/Kubo
  round30/                              baseline audit, Lean D71/GenericPoleCancellation, Leech-24 RAG/router, S28/X0(11)/GKP, 3-aperture cavity; Track3 Weyl/BGS
  round31/                              Weyl/BGS completion, FiniteAbelianPoleCancellation/QuaternionX011 Lean, finite-energy/lossy GKP, 3-aperture cavity
  lean/berggren-zeta/                   Lean 4 project (main theorem: berggren_closed_form; BoundaryCorrection, PerronKernel, ParabolicSubmonoid, TwinForestD5, CubicForestD23, DihedralForestD47, DihedralForestD71, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower, QuaternionX011, QuaternionX014, SymplecticHermiteLadder, QuaternionX015, QuaternionNormBounds, BrandtHeckeCommutativity, Gegenbauer24DTower)
  lean/rational-scale/                  standalone Lean project: seed-splitting, rational values, formal class-group L-series inversion, Artin transport, PGL height zeta
  lean/gln-artin/                       Lean v4.34.1 project: gln global class field theory, Hilbert class fields and Artin transport instances
  lean/mzv/                             Lean project: MZV double-shuffle certificate fragments
  lean/prove2me-bridge/                Lean v4.33.1 project: accepted Prove2me definitions/theorems, GenericPoleCancellation, FiniteAbelianPoleCancellation, NonAbelianTraceCancellation, SiegelGramInvariance, AffineCoboundaryInvariance, NewmathLinks
  lean/catalog-additions/               standalone B2/G2 Witten instances + B2 spine (Catalog untouched)
  paper/                                quarter-scaled-zeros-paper.md, rational-scale-principle-paper.md, pgl-height-zeta-rational-scale.md, classgroup-inverse-paper.md, cusp-primitive-waves-paper.md, round17-addendum.md, round18-addendum.md, round19-addendum.md, round21-addendum.md, round26-addendum.md, round27-addendum.md, round28-addendum.md, round29-addendum.md, round30-addendum.md, round31-addendum.md, README.md, short-paper.md, explicit-formula-note.md
  FINAL_REPORT.md                       the consolidated final report (start here)
  briefs/                                the six raw research briefs + synthesis
    00-synthesis.md
    01-3sum-factoring.md                 (778 lines)
    02-berggren-zeta.md                  (515 lines, includes the closed-form derivation)
    03-algcircuit-vpvn.md                (308 lines)
    04-rank2-lattice.md                  (428 lines)
    05-rosetta-project.md                (468 lines)
    06-pythagorean-factoring-frontier.md (457 lines)
```

The `briefs/` files are the detailed working documents (exact theorem inventories, gap
tables, Lean-shaped `Challenge.lean` statements, porting plans, literature checks). The
`results/` and `program/` files are the polished, self-contained summaries.

---

## Quick toolchain / pin facts (verified)

| Project | Lean | Mathlib |
|---|---|---|
| `~/lean/Catalog` (user's catalog) | v4.28.0 | v4.28.0 |
| `openai/math` (`lean/`) | v4.34.1 | rev `d13f23b7…` |
| `constantterm/gln` | v4.34.1 | rev `d13f23b7…` |
| `formal-math/lattices` | v4.34.1 | rev `d13f23b7…` |
| `formal-math/3sum-apsp` | v4.33.1 | v4.33.1 |
| `formal-math/zeta23` | v4.33.0-rc2 | — |
| `google-deepmind/formal-papers` | — | — |

Catalog is one pin behind the extraction targets; see `reference/repos-and-pins.md`.
