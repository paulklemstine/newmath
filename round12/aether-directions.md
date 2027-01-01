# Aether directions mined against `~/newmath` (round 12)

**Date:** 2026-12-30. **Scope:** `~/lean/Aether/50_new_research_directions.md`, `~/lean/Aether/50_scifi_twilight_zone_directions.md`, the other Aether `.md` files (`README.md`, `USAGE.md`, `ARCHITECTURE.md`, `ARCHIVE.md`, `CLAUDE.md` — process docs, no extra math directions), plus `~/lean/HYPOTHESIS_TREE.md`, `GRAVEYARD.md`, `STATE.md`, `VICTORY_LOG.md`, `recent_packages.md`, `autoresearch.md`.

**Honesty note.** The 100 Aether "directions" are one-paragraph Lean theorem stubs, not research programs; many are ill-posed or rhetorical (especially the sci-fi file). Only ~15 have real contact with our threads. The `~/lean/{STATE,GRAVEYARD,VICTORY_LOG}` files document the **factoring/ECDSA campaign**, not the Berggren/Witten program; none of the 100 directions appears as a completed package there. "Pursued" below means pursued in `~/newmath` (rounds 1–11) or `~/lean/Catalog`, not in Aether.

---

## 1. Inventory of the 100 directions

Tags: **[H]** high relevance to `~/newmath`; **[M]** adjacent/usable; **[L]** unrelated; **[X]** vague/speculative; **[done]** already covered; **[part]** partially covered; **[open]** not yet pursued.

### 1a. `50_new_research_directions.md` (50)

- **I. Number theory / arithmetic geometry (1–5):** 1 Diophantine-Lattice spectral bounds on non-homogeneous quadratic forms **[H][open]**; 2 Modular-Galois Serre low weight **[M][part]** (CM newforms done, Galois side not); 3 L-function low-lying zeros **[H][part]** (scaled zeros conditional; zero statistics open); 4 p-adic Fargues–Fontaine **[L][X]**; 5 Pell-Isogeny Berggren-Pell tree as hyperbolic isometry **[H][open]**.
- **II. Algebraic geometry / topology (6–10):** 6 toric mirror symmetry; 7 Grothendieck–Serre duality; 8 Khovanov categorification; 9 HoTT homotopy groups; 10 de Rham with boundary — all **[L]**, none pursued, heavy Mathlib infrastructure, not connected.
- **III. Physics / gauge (11–15):** 11 Yang–Mills mass gap; 12 Penrose singularity; 13 Bekenstein–Hawking; 14 KAM; 15 Wightman axioms — all **[L][X]** (millennium-sized or formalization scaffolding); only 11 "first eigenvalue > 0" is a spectral analogue, too vague to use.
- **IV. TCS / complexity / crypto (16–20):** 16 Håstad switching; 17 IP=PSPACE; 18 PCP; 19 zk-SNARK QAP soundness; 20 BQP vs NP oracle — all **[L]** to our number-theory threads; 19/20 are formalization targets, not mathematical questions for us. (Our crypto work is the ECDSA/factoring campaign in `~/lean`, not these.)
- **V. ML / neural manifolds (21–25):** 21 ReLU region count; 22 attention singular values; 23 neural SDF Lipschitz; 24 NTK convergence; 25 ViT Rademacher — all **[L]**; catalog has some Lipschitz/robustness files (saturated per `autoresearch.md`).
- **VI. EML exp-log (26–30):** 26 universal approximation; 27 activation convexity; 28 EML↔Lie group; 29 Lyapunov exponents; 30 Shannon capacity — **[L]**; catalog has `EMLUniversalApproximation.lean`, not connected to our zetas.
- **VII. Cryptography / lattices (31–35):** 31 LWE decision/search **[M]** only via lattice thread; 32 FHE noise; 33 SIDH radical isogeny **[M]** (isogeny language, no theorem we need); 34 multilinear maps; 35 STARK FRI **[L]**; all not pursued in newmath.
- **VIII. Tropical geometry (36–40):** 36 tropical Hahn–Banach separation; 37 tropical↔complex curve correspondence; 38 min-plus spectral radius = min cycle mean; 39 Kapranov vs tropical rank; 40 ReLU = tropical rational — **38 [M][open]** (directly testable on our tree/height data); 36–40 mostly **[L]/[X]** except conceptual links to `Bridges/TropicalSatake*.lean` and `Speculative/RosettaStone/Bridge7_Tropical.lean` (already used, not extended to zetas). Our brief 05 (`briefs/05-rosetta-project.md`) covered the "three languages" packaging but **did not tropicalize** the Witten/chamber zetas — open.
- **IX. Quantum information (41–45):** 41 surface code; 42 logarithmic negativity; 43 MPS approximation; 44 EPR steering; 45 quantum capacity — all **[L][X]**; no connection to the spectral/zeta work (the "quantum" in our threads is classical spectral zeros, not quantum information).
- **X. Combinatorics / probability / bridges (46–50):** 46 Ramsey bounds; 47 SLE; 48 Wigner semicircle law **[M][open]** as a statistical testbed for scaled-zero spectra; 49 Alon–Boppana **[M]** (expander eigenvalue ceiling, analogue only); 50 transformer weight lattices **[M][X]** (rank-2 covering radius is relevant, quantization claim is vague/speculative).

### 1b. `50_scifi_twilight_zone_directions.md` (50)

Nearly all are **[L][X]** by construction (time loops, alien tech, consciousness, vacuum, multiverse, cosmic horror). The only items with even a name-level bridge:
- **36 M-Theory compactification / G₂ holonomy** **[M][X]** — **name collision trap**: G₂ *root system* / Witten ζ_{G₂} (our round 10–11 work) is not G₂ *holonomy* Ricci-flat metrics; do not conflate.
- **37 Tesseract folding**, **48 cosmic-horror hyperbolic triangles** **[L]**; hyperbolic geometry appears only via Direction 5 (Berggren isometry).
- **45 p-adic EML** **[L]**; p-adic methods are in our ECDSA campaign (`STATE.md`, G-009), not in newmath zeta work.
- **47 Gödel sentence in Mathlib** **[L][X]**; not a number-theory direction.
- **1–5 temporal anomalies**, **6–10 alien tech**, **11–15 Twilight Zone**, **16–20 consciousness**, **21–25 parasites**, **26–30 multiverse**, **31–35 sub-Planckian**, **38–40 exotic geometry**, **41–44 EML**, **46–50 forbidden algorithms** — all **[L]** for our threads; read and rejected as non-actionable (many are literally false as stated, e.g. "interior volume > exterior surface area", "entropy strictly decreases in ergosphere", "log negativity monotone" under LOCC needs care). None appears in `STATE.md`/`VICTORY_LOG.md`/`GRAVEYARD.md`.

### 1c. Cross-check against `~/lean` state files

- `HYPOTHESIS_TREE.md`, `GRAVEYARD.md`, `STATE.md`, `VICTORY_LOG.md` are **ECDSA/ECDLP/factoring campaign** logs (H-001..H-029, V-001..V-028, G-001..G-011). They contain **no** entry for Berggren zeta, Witten B₂/G₂, class groups, CM newforms, or scaled zeros; so none of the 100 directions was consumed there. They do confirm the crypto boundary results we already use in `results/pythagorean-factoring-frontier.md` and `briefs/06-pythagorean-factoring-frontier.md` (polynomial barriers, orbit quotient ceiling, invalid-curve attack, quantum re-derivation).
- `recent_packages.md` (786 packages) is ML/Logic/Bridges/Speculative-heavy; closest title is `Reciprocal-Zero Harmonics` (music-theory analogue), **not** our scaled-zero theorem; no Witten/root-system package.
- `autoresearch.md` lists saturated domains (Tropical/LSE, Number theory, Finite fields, ...) as "add little novelty" — i.e. the Aether loop itself has been told not to grow our areas; this explains why the 100 directions remain untouched.

**Bottom line:** genuinely open and relevant: **1, 3, 5, 31/33 (weak), 38, 48, 50 (weak)**; partially done: **2, 3 (scaled zero theorem only conditional)**; everything else is unrelated, already saturated, or non-mathematical. The strongest resource in these 100 is not the stubs themselves but the **open ends our own rounds 9–11 explicitly recorded** (`round11/scaled-zeros-theorem.md` §6, `round11/close-the-gap.md` §5, `round9/cm-newforms.md` §6, `round10/unified-framework.md` §7–8).

### 1d. Relevance-ranked shortlist (from all 100)

| Rank | Dir. | Title (short) | Status vs our findings | Evidence / gap |
|---:|---:|---|---|---|
| 1 | new #3 | Automorphic L-function zero bounds | partial / open | scaled-zero poles `ρ/d`; vertical growth `(L*)` & non-cancellation open |
| 2 | new #1 | Spectral gap on non-homogeneous quadratic forms | open | shifted theta + rank-2 covering-radius library unused for this |
| 3 | new #5 | Pell-Isogeny Berggren tree isometry | open | B₂ Pell spine and Lorentz action not formalized |
| 4 | new #38 | Tropical spectral radius = min cycle mean | open (conceptual) | min-plus abscissa `0.623` vs true `1`; Newton-polygon poles untested |
| 5 | new #2 | Modular-Galois low-weight Serre | partial | CM newforms `4.5.b.a`/`3.7.b.a` done; other `K`, Galois side open |
| 6 | new #48 | Wigner semicircle / random matrices | open | zero statistics of `47.1.b.a` untouched |
| 7 | new #31/#33 | LWE / SIDH isogeny | weak/likely unrelated | our crypto results are ECDSA invalid-curve & factoring barriers |
| 8 | new #50 | Transformer weight lattices | speculative | rank-2 covering radius analogy only |
| 9 | new #37/#39/#40 | Tropical correspondence/rank/NN | unrelated | beyond our machinery; no concrete link |
| 10 | new #4 | p-adic Fargues–Fontaine | unrelated | p-adic work is Smart attack in old campaign |
| 11 | new #6–#30, #32–#35, #41–#47, #49 | physics/ML/EML/quantum | unrelated | no overlap, many ill-posed as Lean stubs |
| 12 | sci-fi #1–#50 | time loops/aliens/etc. | non-mathematical | only name collision G₂ holonomy vs G₂ root system |

---

## 2. Top 10 sharpened hypotheses

Each is stated as a falsifiable claim, a concrete test/theorem, and file-level connections. Vague/speculative ones are marked **[speculative]**.

### H1 — Close the vertical-growth gap `(L*)` for `A(s)=ξ_{B₂}(s)` (Direction #3, #48)
**Hypothesis.** There exist sequences `δ_j,η_j ↓ 0` with `|A(1/8+δ_j+it)| ≪_j |t|^{η_j}` (equivalently the mean-square bound `∫_T^{2T}|A(1/8+δ_j+it)|²dt ≪_j T^{1+η_j}`), which upgrades the round-11 smoothed RH theorem to the unweighted `P(X)=cX^{1/2}−c'X^{1/3}+O(X^{1/8+ε})`.
**Test/theorem.** (a) Prove the mean-square lemma via Mellin–Barnes representation `A(s)=1/(2πi)∫F_f(s,z)ζ(s+z)ζ(3s−z)dz` plus large-sieve/second-moment bounds; (b) numerically estimate the local exponent `α(σ)=d log|A(σ+it)|/d log t` on `σ∈[0.16,0.30]` from the truncated double sum, testing the prediction `α→0` as `σ↓1/8`. Positive outcome: gap closed or reduced to a clean mean-square statement. Negative: exponent stays bounded away from 0 (this would refute `(L*)` numerically, not prove it).
**Connections.** `round11/close-the-gap.md` (Zhai's bound `|A|≪|t|^{8(1/2−σ)/3}`, eq. (5.1)), `round11/scaled-zeros-theorem.md` §2.2/§6.1, `round10/witten-contour-proof.md`, `round9/witten-so5.md`; Catalog `NumberTheory/Zeta.lean`, `NumberTheory/SpectralZeta.lean`, `Novelty/FunctionalEquationPrimitivity*.lean`, `Algebra/ReciprocalZeroHarmonics/Core.lean`, `Algebra/Barrier.lean`.

### H2 — G₂ Witten instance, pole `1/5`, and non-cancellation (Directions #3, #37)
**Hypothesis.** The Eisensteinian `S_R(s)=ξ_{G₂}(s)/[(1+3^{-3s})ζ(6s)]` has exactly the poles `1/3,1/5,ρ/6` in `Re s>0`, and the scaled-zero pole at `s=ρ/6` is **not cancelled**: `ξ_{G₂}(ρ/6)≠0` for the first nontrivial zeros `ρ`.
**Test/theorem.** Formalize `g2 : RootInvariants` with `rank=2,coxeter=6,properDegrees=[2],weylOrder=12,cartanDet=1`; prove `g2.universalLeadingResidue = Γ(1/3)^3/(2^{8/3}3^{3/2}π)` by reusing `WittenZetaLeadingResidue.universalLeadingResidue` and `ordinary_residue_from_normalized` (`K=120`). Numerically evaluate `ξ_{G₂}(ρ_1/6)` and `ξ_{G₂}(ρ_2/6)` (truncated double sum + Euler–Maclaurin tail) at the first ζ zeros and test `≠0`.
**Connections.** `round11/g2-theory.md` §§2,5–7; `round10/eisenstein-witten.md`; Catalog `Algebra/WittenZetaLeadingResidue.lean`, `Algebra/WittenZetaB2Instance.lean` (template), `Algebra/ReciprocalZeroHarmonics/*`.

### H3 — Zero-frequency oscillatory signal in the B₂ area residual (Directions #3, #48)
**Hypothesis.** The residual `R(X)=P(X)−cX^{1/2}+c'X^{1/3}` of the primitive area count contains the first scaled-zero frequencies `Im(ρ)/4`, with amplitudes `A_all(ρ/4)/(ρζ'(ρ))`; i.e. a log-periodic/oscillatory term at `Im(ρ_1)/4≈3.53` (in `u=log X`) is detectable above the `X^{1/8}` trend.
**Test.** Use existing enumeration data to `X=10^{13}` (`round9/witten-so5.md`, scripts in `experiments/`) or extend to `10^{15}`; fit `R(X)/X^{1/8}` and compute Lomb–Scargle periodogram in `log X`; compare peak frequencies with `γ_k/4` and the known log-periodic poles `Im s=π(2m+1)/(2ln2)` (period `16` in `X`). A peak at `γ_1/4` with predicted phase would be the first direct numerical signature of quarter-scaled zeros; absence at current precision is an honest null.
**Connections.** `round10/witten-contour-proof.md` (explicit formula), `round11/SUMMARY.md` §6, `round9/witten-so5.md` (residual `RMS/X^{1/8}≈0.40–0.47`), Catalog `Algebra/ReciprocalZeroHarmonics/Convergence.lean`, `Algebra/ReciprocalZeroHarmonics/WindowDichotomy.lean`.

### H4 — Non-cancellation at scaled zeros for A₂/B₂/G₂ (Direction #3; open item)
**Hypothesis.** For the known Witten continuations, `ξ_{A₂}(ρ/3)≠0`, `ξ_{B₂}(ρ/4)≠0`, `ξ_{G₂}(ρ/6)≠0` for all nontrivial zeros `ρ` of ζ (or at least the first `10²`), so the poles at `ρ/d` in `Z_prim=Z_all/ζ(ds)` are genuine.
**Test/theorem.** Compute values at the first 100 zeros; since direct sums converge only to the right, evaluate via the Au/BBBF Mellin–Barnes integrals or truncated two-variable sums with rigorous tail bounds. Theorem route: use explicit finite formulas at `s=ρ/d` (Mordell–Tornheim/bilinear identities) to show non-vanishing where possible; numerically test and formulate non-cancellation as a precise hypothesis for the contour proof.
**Connections.** `round11/scaled-zeros-theorem.md` §1.4(5), §6.2; `round10/eisenstein-witten.md`; `round11/close-the-gap.md` §5 (missing lemma); Catalog `Algebra/ReciprocalZeroHarmonics`.

### H5 — Exact Diophantine-lattice spectral gap for rank-2 non-homogeneous quadratic forms (Direction #1)
**Hypothesis.** For a reduced positive binary quadratic form `Q` and shift `c`, the shifted theta series `Θ_{Q,c}(t)=Σ_{x∈Z²} exp(−t(Q(x)+c))` has spectral gap / minimal-energy threshold equal to the **covering radius** formula `μ(Q)=ac(a−b+c)/(4ac−b²)`, with equality cases exactly rectangular and hexagonal lattices.
**Test/theorem.** (a) Lean: instantiate `covRad`/`binary_covering_radius_eq` from `Physics/DiophantineLatticeCoveringRadius.lean` and `results/rank2-lattice-covering.md` to prove the non-homogeneous minimum `min_x[Q(x)+c] ≤ μ(Q)` with equality iff `Q` is the square/hexagonal form; (b) numerically verify the claim for all reduced forms of discriminant `D≥−40` by enumerating `min_x[Q(x)+c]` and comparing with the formula, including the boundary `λ₁/3 ≤ μ` case.
**Connections.** `results/rank2-lattice-covering.md`, `briefs/04-rank2-lattice.md`; Catalog `Applications/DiophantineLatticeSpectral.lean`, `Novelty/DiophantineLatticeSpectralGap.lean`, `Novelty/DiophantineLatticeGapSpectrum.lean`, `Novelty/DiophantineLatticeShiftedTheta.lean`, `Algebra/DiophantineLatticeWeightEnumerator.lean`.

### H6 — Angle-twisted tree series for all imaginary quadratic fields and CM newforms (Direction #2)
**Hypothesis.** For every imaginary quadratic `K` with `w_K | k`, the harmonic theta series `Θ_k(τ)=Σ_{z∈O_K} H_k(z)q^{N(z)}` (`H_k` harmonic of degree k) equals `w_K f_k` where `f_k` is the normalized weight-`k+1`, level `|D|`, character `χ_D` CM newform; for `h_K>1` (say `D=−20`, `Cl=C2`) the primitive tree series decomposes as `T_k(u)=½( (w_K/h_K)Σ_χ L(u+k/2,f_{k,χ}) /[(1+εp^{-u})ζ(2u)] − 1 )` over class-group characters `χ`.
**Test.** Build q-expansions for `K=Q(√−2)` (`D=−8`, `w=2`, e.g. k=2,4), `Q(√−7)` (`D=−7`, `w=2`, k=2), and `D=−20` (h=2); check against LMFDB newforms and direct tree sums to `1e-10`; test the ramified-prime factor `1+ε p^{-u}`. This extends the round-9 exact `4.5.b.a`/`3.7.b.a` dictionary beyond `h_K=1`.
**Connections.** `round9/cm-newforms.md` §6 (explicit open questions), `results/eisenstein-and-class-number-bridges.md`, `results/riemann-zeros-and-class-groups.md`; Catalog `Novelty/GaussianRigidCM.lean`, `Novelty/EisensteinRepresentation.lean`, `Bridges/NeuralCoding/LanglandsGL2.lean`, `Shared/MoonshineTauHecke.lean`, `NumberTheory/LanglandsRamanujanTau.lean`.

### H7 — Pell–Berggren tree as a hyperbolic/Lorentz isometry group (Direction #5)
**Hypothesis.** The Berggren/Barning–Hall tree action is the orbit of a discrete subgroup of `O(2,1;Z)` (or `PSL₂(Z)`) on primitive triples; the B₂ spine pairs `(2,1),(5,2),(12,5),…` satisfy the Pell conic `m²−2mn−n²=±1`, the branch matrices are Lorentz isometries, and the hyperbolic distance from a base node grows linearly in word length with exact quantisation matching `dist_base_quantized`.
**Test/theorem.** Prove `IsIsometry (BerggrenMatrix 1 * t.toVector)` in a Lorentz quadratic form (not Euclidean norm); link `B2iter` recurrence `h_{n+2}=6h_{n+1}−h_n` to the Pell classification in `Shared/CFPeriodNull.pell_pm_one_of_d_eq_one`; compute the hyperbolic distance spectrum and compare with `Computation/BerggrenPellClassification`.
**Connections.** `round10/catalog-mining.md` Top 3; Catalog `Shared/CFPeriodNull.lean`, `Computation/BerggrenPellClassification.lean`, `Novelty/BerggrenPellComplete.lean`, `Bridges/HyperbolicCoxeterCommensurability.lean`, `Bridges/BerggrenLatticeReduction*.lean`.

### H8 — Tropical/Newton-polygon reading of root-system Witten poles (Directions #36–#38)
**Hypothesis.** The poles of a rank-2 Witten zeta in `Re s>0` are read off from the Newton polygon of the height polynomial: for `P_{B₂}=dn(d+n)(d+2n)` the facet data predicts poles `1/2,1/3`; for `P_{G₂}=d n(d+n)(d+2n)(d+3n)(2d+3n)` it predicts `1/3,1/5`; and the `min-plus` cycle-mean spectral radius of the Berggren transition graph gives the **naive** tree abscissa `log3/log(3+2√2)=0.623…`, which the arithmetic height function corrects to `1` — a quantifiable measure of how much the tree is not free.
**Test.** Compute tropical varieties / Newton polygon edges of `P_B2`, `P_G2`; compare facet slopes with the known pole lists (`round11/g2-theory.md`, `round9/witten-so5.md`). Prove the min-cycle-mean formula for the 3-state transition matrix (`Catalog` tropical spectral files) and compare with `Novelty/BerggrenTreeZetaAbscissa.treeZeta_summable_iff` (true abscissa 1). If facet slopes fail to match poles, state the negative result — this is a genuine falsifiable first test of "tropicalizing the Witten zeta", currently only a slogan in `round10/unified-framework.md` §6.
**Connections.** `round10/unified-framework.md` (tropicalization "future work, not a result"), `results/rosetta-three-languages.md`, `briefs/05-rosetta-project.md`; Catalog `Bridges/TropicalSatake.lean`, `Bridges/TropicalSatakePolytopeDuality.lean`, `Speculative/RosettaStone/Bridge7_Tropical.lean`, `Novelty/BerggrenTreeZetaAbscissa.lean`.

### H9 — Zero statistics of class-group/dihedral L-functions (Directions #3, #48)
**Hypothesis.** Low-lying zeros of the weight-1 dihedral newform `47.1.b.a` (D=−47, Cl=C₅, Artin D5) and its class-group character factors follow the orthogonal (or symplectic, since `χ` is complex/order 5?) Sato–Tate/random-matrix prediction of the symmetry type; the zero-counting function `N(T)` satisfies the Riemann–von Mangoldt law with the usual `(1/π) log(conductor)` shift.
**Test.** Compute the first zeros of `L(s,47.1.b.a)` from its Dirichlet coefficients (trace match `n≤2000` in `round9/class-number-5.md` gives a_2, a_3 small values); compare `N(T)` and lowest-zero spacing against unitary/orthogonal/symplectic ensembles (Direction #48's Wigner semicircle is the wrong statistic — use GUE/GSE nearest-neighbour spacing). This is a **new** bridge between the class-number-5 dictionary and analytic number theory; direction #3's "explicit bounds near Re=1/2" is too strong, but the statistics are computable now.
**Connections.** `round9/class-number-5.md`, `round10/unified-framework.md` §5, `results/riemann-zeros-and-class-groups.md`; Catalog `MachineLearning/QuinticTypeChannel/DihedralD5.lean`, `NumberTheory/HilbertClassFieldDescent.lean`, `ClassGroupResidueDial*.lean`, `Cryptography/SingularModuli/*`.

### H10 — Machine-checked `D=−47` class field / D5 structure and class-group characters (Direction #2, #3)
**Hypothesis.** For `K=Q(√−47)`, `Cl(K)≅C₅`, the Hilbert class field `H/K` is cyclic of degree 5 (no intermediate fields), `H/Q` has Galois group `D₅`, and the factorization types of the class polynomial `H_{−47} mod p` match the D5 type channel (`[1⁵]` identity, `[5]` rotation, `[1,2,2]` reflection) and the class of the prime ideal.
**Test/theorem.** Add the five reduced forms `(1,1,12),(2,1,6),(2,−1,6),(3,1,4),(3,−1,4)` to `ClassGroupResidueDial*`; prove the composition table is `C₅`; instantiate `HilbertClassFieldDescent.eq_bot_or_eq_top_of_classNumber_prime` and `CyclicClassGroupDescent.existsUnique_intermediateField_finrank` with `h5`; verify the D5 type-channel matching on primes `p≤2000` (possibly using `evalGcd_nontrivialDivisor_iff` for `H_{−47} mod p`). This is formalization-plus-computation, not a new analytic theorem but a concrete catalog deliverable that closes `round10/catalog-mining.md` Top 2.
**Connections.** `round9/class-number-5.md`; `round10/catalog-mining.md` Top 2; Catalog `NumberTheory/HilbertClassFieldDescent.lean`, `NumberTheory/CyclicClassGroupDescent.lean`, `Applications/Langlands/IdeleClassGroup.lean`, `MachineLearning/QuinticTypeChannel/DihedralD5.lean`, `Cryptography/SingularModuli/{GcdCriterion,RootCount,SqrtBarrier}.lean`.

**[Speculative / not in top 10]** Direction 50 transformer-lattice quantization ↔ rank-2 covering radius is a cute analogy but has no tested quantitative prediction; Direction 31 LWE formal equivalence and #33 SIDH are standard formalization targets unrelated to our results; Direction 11 (Yang–Mills first eigenvalue) is a spectral analogue only in name. Direction 37 tropical curve correspondence, #39 Kapranov rank, #40 tropical NN are mathematically interesting but have no concrete link to our height zetas beyond H8.

---

## 3. Top 3 to execute next

1. **H2 + H4 (G₂ Lean + non-cancellation / scaled-zero residues).** Highest certainty, self-contained, directly consumes the existing `WittenZetaLeadingResidue.lean` and completes the root-system tower: add `WittenZetaG2Instance.lean`; compute `ξ_{G₂}(ρ/6)` at the first zeros; record non-cancellation numerically. Low cost, clear deliverable, and closes round-11 suggestions 2 and 5.
2. **H3 (zero-frequency test on the B₂ area residual).** Already have enumeration data to `10^{13}` and the explicit formula; an FFT/Lomb–Scargle analysis in `log X` is a few-hour experiment with a genuine yes/no signature (`γ_1/4` vs log-periodic poles). This is the most direct test of the headline "quarter-scaled Riemann zeros" claim and the obvious missing experiment from `round10` next-step 6.
3. **H1 (mean-square / `(L*)` attack) or H5 (rank-2 shifted theta exact gap).** H1 is the only route to making the unweighted `O(X^{1/8+ε})` theorem unconditional-in-contour; if it fails, the honest fallback is the smoothed theorem already proved in `round11/close-the-gap.md`. H5 is an independent, low-risk Lean+catalog win (Direction #1) that uses the already-formalized covering-radius library and gives a crisp equality-case theorem. Choose H1 if the goal is the headline paper; choose H5 if the goal is a machine-checked deliverable this round.

---

## 4. Overlap with current findings — priority check

- **Already covered (do not redo):** Berggren hypotenuse/leg/twist zetas (`results/berggren-zeta-closed-form.md`), class-group character theorem `h=1..5` (`results/riemann-zeros-and-class-groups.md`, `round9/class-number-5.md`), area = Witten B₂ and `1/34, 1437/1859138, …` (`results/area-witten-and-general-proof.md`), G₂ `S_R` identity and poles/rationals (`round11/g2-theory.md`), CM newforms for `Q(i)`, `Q(√−3)` (`round9/cm-newforms.md`), scaled-zero theorem + smoothed RH theorem (`round11/scaled-zeros-theorem.md`, `round11/close-the-gap.md`), rank-2 covering radius (`results/rank2-lattice-covering.md`), factoring/crypto no-go and ECDSA campaign (`briefs/06-...`, `~/lean/STATE.md`), tropical Rosetta packaging (`results/rosetta-three-languages.md`).
- **Open and repeated across rounds (highest priority):** the contour/growth gap `(L*)` (`round10/witten-contour-proof.md`, `round11/close-the-gap.md` §5), non-cancellation at `ρ/d` (`round11/scaled-zeros-theorem.md` §6.2), individual zero frequencies in `P(X)` (`round10/unified-framework.md` §7.6), A₂ cubic counting test (§7.1), G₂ Lean instance (`round11/g2-theory.md` §6), CM family beyond `h_K=1` (`round9/cm-newforms.md` §6).
- **New relative to Aether's 100:** Direction #1 spectral non-homogeneous quadratic forms is **not** in any newmath round (only the homogeneous covering radius is); Direction #5 hyperbolic/Pell isometry is not in newmath (only algebraic Berggren zeta/Pell); Direction #38 tropical min-plus spectral radius is not applied to our tree abscissa; Direction #48 zero statistics is not attempted. These are the genuinely fresh picks from the Aether lists.
- **Vague/speculative flag:** 50_new #1's Lean stub (`SpectralGap Q c ≥ MinLatticeEnergy Q`) is not a precise theorem — H5 supplies the precise rank-2 replacement. #3's `ZeroCountNearCriticalLine ≤ C T log T` is well-posed but far beyond our current machinery; H1/H9 are the honest finite versions. #5's "isometric automorphism group over hyperbolic space" needs the Lorentz form specified — H7 does that. #37–40 tropical stubs are research-level open (correspondence theorem, Kapranov rank) and we should only use #38/H8's elementary min-plus cycle-mean test. All 50 sci-fi directions are non-actionable as mathematics; use their titles only as metaphors, never as claims.

## 5. Confidence labels for the top 10

- **Provable / formalization-ready now:** H2 (G₂ Lean residue; non-cancellation numerical), H5 (rank-2 shifted theta gap from the covering-radius library), H7 (Lorentz isometry/Pell recurrence), H10 (D=−47 C₅/D₅ instantiation).
- **Computational, falsifiable this round:** H3 (frequency peak test at `γ/4`), H4 (non-cancellation values), H6 (new CM q-expansions for `D=−8,−7,−20`), H9 (zero statistics of `47.1.b.a`), H8's Newton-polygon scan.
- **Hard analytic / conditional on new input:** H1 (`(L*)` / mean-square bound; the gap is a genuine open problem in the primitive lattice-point literature, not a formalization gap). H8's tropicalization is an organizing test, not a theorem until facet/pole matching is proved.
- **Speculation risk:** H6's `h_K>1` class-group character decomposition and H8's Newton-polygon pole rule are plausible analogies, not established; both are cheap to falsify numerically, so state them as conjectures first and only promote on a clean match.
