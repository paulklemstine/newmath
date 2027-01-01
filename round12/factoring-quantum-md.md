# Round 12 scout — factoring / encryption / quantum / PRNG notes in `~/lean`

**Date:** 2026-12-30. Scope: research-scout reading of the user's notes in `/home/raver1975/lean/` (8,975 `.md`
files), focused on factoring, elliptic curves, hashing, quantum algorithms, PRNGs, one-way functions, and class
groups, for combination with the `~/newmath` toolkit (Berggren-tree zeta, Witten B₂/G₂ zeta, rational-scale Riemann
zeros, class-group characters, newforms) and with `round8/crypto-hardness-survey.md`. Academic/defensive synthesis,
not an attack guide.

## 1. Keyword / file inventory

Raw keyword counts over all `.md` files (include duplicate `docs/Catalog`, `Catalog_backup_dedup`, and generated
`Articles`/`Papers` copies, so overstate unique originals): factor 4777, factoring 850, ECM 124, sieve 439, Shor 2813,
quantum 1575, elliptic 415, discrete log 171, hash 549, collision 763, Berlekamp 32, PRNG 11, RSA 4115, post-quantum
379, lattice 2077, hidden subgroup 19, isogeny 48, class group 124, Goldreich 21, one-way 252, Lehmer 72, Pell 369,
tropical 1929.

**Prioritised originals:** top-level `README.md`, `GRAVEYARD.md`, `HYPOTHESIS_TREE.md`, `STATE.md`, `VICTORY_LOG.md`,
`recent_packages.md`, `autoresearch.md`; `Experiments/` (`FACTORING_PROGRAM_SUMMARY.md`, `E1`–`E8` reports,
`E6D_IDEA_ECM.md`, `E6_SURVEY.md`, `E6B_RESULTS.md`, `E6C_RESULTS.md`, `E7_RESULTS.md`, `E8_DEMO.md`,
`UMWWindow/GIFP_R110_RESULTS.md`, `UMWWindow/GIFP_R111_ALPHA_SCALING.md`, `UMWWindow/gifp_ref/myRSA_solve.md`);
`ec_research/` (`semaev_note.md`, `smart.py`, `hnp_lattice.py`, `glv_rho.py`); `factor-scratch/` (`ECDSA_BRIEF.md`,
`FACTORING_BRAINSTORM_R118.md`, `r124/frontier-map/FRONTIER.md`, `r125/quantum-axis/RESULT.md`,
`r114/papers/R114_gifp_retraction.md`, `r121`–`r129/*/RESULT.md`, `r48/notes/*`, `r55exp/*`);
`Catalog/Cryptography/FactoringBarriers/` (`RESEARCH.md`, `Round47_*`, `Round55_ClassGroupWrongReason.md`,
`Round96_UMWWindow.md`, `Round99_ThreeAxesAndNewAlgorithm.md`, barrier `.lean` files, `OrbitQuotientBirthday`,
`IsogenySIDH/*`); `Catalog/Probability/PRNGBerlekampMassey.lean` and
`Catalog/MachineLearning/PRNGBerlekampMassey.lean`; relevant `Papers/` and `Articles/` (tropical OWF/hash/PRG, quantum
Berggren walks, Shor-state entanglement, Lehmer, ECM/CM orders, toy QS, tree sieve);
`Aether/50_new_research_directions.md` (proposals only, not results).

## 2. Top five documents (proved/computed vs speculative)

1. **`Experiments/FACTORING_PROGRAM_SUMMARY.md`** (+ `E6_SURVEY.md`, `E6B_RESULTS.md`,
`E6C_RESULTS.md`, `E6D_IDEA_ECM.md`, `E7_RESULTS.md`, `E8_DEMO.md`). *Computed:* E-2 adaptive B1-escalation ECM 10/10
vs 5–6/10 static; E-4 Bayesian posterior 3/3 vs 2/3; E-5 advantage holds at 60–70-digit factors (2/2); E-6b
class-number smoothness 1.000 vs EC 0.925 (pilot, sizes not matched); E-6c ~29-bit class numbers 0.720 vs 0.440 (~1.6×
smoothness advantage); E-7 p-linked family 0.400 vs 0.320. *Not proved:* no asymptotic breakthrough; balanced
semiprimes remain GNFS `L[1/3]`. E-8 form-composition walk verified composition arithmetic only; first runs hit the
period-length problem and recovered no factor. *Verdict:* real measurement of scheduling and the class-group lottery
lead; the latter is empirical/small-scale, not a factoring algorithm.

2. **`Catalog/Cryptography/FactoringBarriers/RESEARCH.md`** (+ `Round55_ClassGroupWrongReason.md`,
`Round96_UMWWindow.md`, `Round99_ThreeAxesAndNewAlgorithm.md`, `factor-scratch/FACTORING_BRAINSTORM_R118.md`). *Proved
(Lean):* range/injectivity barrier (`fixed_range_cannot_be_injective`), `n/4` known-bit wall, mod-4 non-injectivity,
UMW counting wall (`primorial_le_pow`), GAP difference-gcd theorem (`GAPGcd.cross_residue`), Harvey `N^{1/5}` minimax
in the model. *Computed:* round 55 class-group descent recovers factors 24/24 including rough-both 8/8 where Pollard
`p−1` fails 0/8 — but it traverses `Θ(h(D)) = Θ(√N)` forms (0.768–0.906 of `h`), `N^{1/4}` worse than rho and
`10^273×` GNFS at 2048 bits. "h smooth" is unnecessary; `p ∣ h(−4N)` was 0/250 and 0/300, so the stated closure is
vacuous. *Verdict:* honest kill record plus structured-promise `ResiduePartialFactor` (`M ≳ N^{1/4}`); no
balanced-semiprime exponent improvement.

3. **`factor-scratch/ECDSA_BRIEF.md`, `r124/frontier-map/FRONTIER.md`,
`r125/quantum-axis/RESULT.md`, `r121/orbit-quotient/RESULT.md`, `r129/ed25519-orbit/RESULT.md`.** *Computed:*
GLV/automorphism-orbit quotient reaches `0.5119√n` (theory `0.5117√n`), `√6` on secp256k1 but only `√2` on
P-256/Ed25519; shared baby-step batch `Θ(√(nL))`; low-Hamming-weight weak keys broken (weight ≤ 12 costs `2^66.8` at
m=256); invalid-curve attack measured end-to-end on own/toy instances (P-256 complete for `a≠0`, secp256k1 limited, no
Edwards/Montgomery analogue); XEDNI lattice headroom zero (133/133). *Quantum:* re-derived 2026 estimates: `3.12·256 =
798.7` vs 1193/1100 announced (the `o(n)` is 27–33% at n=256), two sources disagree on qubits, "10×" conflates
spacetime volume. *Verdict:* real constant-factor/implementation findings, no deployed-crypto break.

4. **`Papers/max_plus_one_way_functions_and_quantum_resistance_.md` +
`Articles/define_tropical_one_way_functions.md` + `Articles/theory_of_nonlinear_tropical_hash_function.md` +
`Articles/5_tropical_pseudorandom_generators_from_orbit_expa.md` +
`Articles/3_tropical_one_way_functions_from_matrix_powering.md`.** *Proved/formalised:* max-plus semiring algebra;
"master non-invertibility" for idempotent semirings with negation; tropical matrix-vector map has gauge symmetry (`d →
d + c`) destroying injectivity; NTSHA (`min((m_i+h_i) mod p)`) breaks shift equivariance and has exact fiber count
`(p−y)^k − (p−y−1)^k`, bias toward 0 (p=7,k=3: 127 preimages at y=0 vs 1 at y=6); tropical orbit expansion and hybrid
PRG argument; tropical matrix powering has invisible edges. *Not proved:* no reduction from tropical inversion to
LWE/SVP/CVP and no security proof; "quantum obstruction" is only non-applicability of Grover to a non-boolean
algebraic map.

5. **`Catalog/Probability/PRNGBerlekampMassey.lean` + `Catalog/MachineLearning/PRNGBerlekampMassey.lean` +
`Experiments/UMWWindow/gifp_ref/myRSA_solve.md` + `Experiments/UMWWindow/GIFP_R110_RESULTS.md` +
`factor-scratch/r114/papers/R114_gifp_retraction.md`.** *Proved:* the `2L` theorem: two LFSR streams of linear
complexity ≤ L agreeing on the first `2L` symbols agree forever (`lfsr_seq_determined_by_two_L`,
`lfsr_stream_determined_by_two_L`), and `2L` is sharp. *Computed:* `myRSA_solve.md` is a CTF writeup: LFSR cycle 2697
means 4096 output bits repeat, leaking overlap between `q2` and `p2`; then GIFP (two-modulus implicit factorization)
via Gröbner basis. Round 114 **retracts** the GIFP line as a factoring method: it attacks a key generation the
experiment builds itself, handing over the overlap the paper says must be recovered. *Verdict:* `2L` is a
correctness/sample-complexity theorem, not hardness; `myRSA_solve` is weak-keygen CTF, not an RSA break.

## 3. Five combinable research directions with `~/newmath`

### D1 — Class-group characters, scaled zeros, and the class-group lottery
- **Source:** `Experiments/FACTORING_PROGRAM_SUMMARY.md`, `E6C_RESULTS.md`,
`E7_RESULTS.md`, `E6D_IDEA_ECM.md`, `Round55_ClassGroupWrongReason.md`.
- **Idea:** `|Cl(Q(√−Δ))|` is B-smooth ~72% at 29 bits vs EC 44%; E-6d proposes
ideal-ECM in `Cl(O_D)`; round 55 shows descent costs `Θ(h(D)) = Θ(√N)` and `p ∣ h(−4N)` essentially never occurs
(0/250, 0/300).
- **Newmath experiment/theorem:** use
`P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ∈Cl(K)^∨} L_K(s,χ)` and residue `12/(π√|D|)` (independent of `h_K`) to test whether
smoothness of `h(D)` is visible in analytic data: compare `h(D)` smoothness against `L(1,χ)`/class-group character
values and the scaled-zero poles `s=ρ/2` of the primitive-element zeta. A clean negative theorem is also useful: the
leading residue is blind to `h`, so "read the class number off the pole" is impossible; the class group lives only in
finite parts/character twists. Turns the empirical lottery into an analytic-statistics question, not a factoring
claim.

### D2 — Berggren-tree zeta and the Berggren modular hash / SPB-DH
- **Source:** `Papers/quantum_berggren_spectral_gap_and_collision_separa.md`,
`Papers/diophantine_cryptography_berggren_descent_one_way_.md`,
`Papers/berggren_tree_matrix_embedding_of_spb_diffiehellma.md`,
`Papers/pythagorean_spin_geometry_berggren_clifford_embedd.md`.
- **Idea:** modular hash `H_p(w) = U_w·(3,4,5)ᵀ mod p` is injective on words of
length `L` only when `p > 10·7^L` (crude sup-norm bound); notes ask for a uniform spectral gap on finite quotients and
note SPB-DH embeds in a cyclic subgroup of `SL₂(F_p)` (ordinary DLP, not a new hardness assumption).
- **Newmath experiment/theorem:** replace the crude `7^L` threshold by a zeta-based
count. `Z(s) = ½(ζ(s)L(s,χ₄)/((1+2^{−s})ζ(2s)) − 1)` counts primitive triples by hypotenuse; the Berggren growth
eigenvalue is `3+2√2 = (1+√2)^2` (Pell unit, same root-system world as Witten B₂/area zeta). Enumerate modular
collisions of `H_p` on random words and compare observed collision rate/threshold with a prediction from `Z(s)` and
exact level growth `3^L`/hypotenuse growth; test whether finite-quotient Cayley graph spectral gap correlates with
Witten B₂/G₂ zeta special values.

### D3 — Real quadratic Pell units, Lehmer/Mahler measure, and Dedekind-zeta residues
- **Source:** `Papers/pythagorean_spin_geometry_berggren_clifford_embedd.md`
(M₂ eigenvalue `3+2√2`, Pell denominators 1,2,5,12,29,169; Dirac gap `√2−1`),
`Papers/lehmers_mahler_measure_problem.md`, `Catalog/Novelty/PellSpine*.lean`,
`Catalog/Computation/BerggrenPellClassification.lean`.
- **Idea:** `(1+√2)^2 = 3+2√2` is the fundamental Pell unit; Pell solutions coincide
with Berggren M₂-branch hypotenuses; Lehmer's polynomial gives Mahler-measure gap `0.16236…` (conjectural).
- **Newmath experiment/theorem:** extend the imaginary-quadratic `P_K(s)`
(class-number ladder `h=1,2,3`) to real quadratic `K=Q(√2)` using the class-number formula with regulator `R =
log(3+2√2)`. Compute the unit-orbit zeta and its rational-scale zeros; compare residue/regulator factor with the
imaginary `12/(π√|D|)`. Test whether Mahler measures of small polynomials built from Berggren/Pell units satisfy a
sharp lower bound in the same height normalisation.

### D4 — Tropical one-way functions, NTSHA fiber zeta, and root-system Witten zeta
- **Source:** `Papers/max_plus_one_way_functions_and_quantum_resistance_.md`,
`Articles/theory_of_nonlinear_tropical_hash_function.md`,
`Articles/5_tropical_pseudorandom_generators_from_orbit_expa.md`,
`Articles/3_tropical_one_way_functions_from_matrix_powering.md`.
- **Idea:** NTSHA fiber size is exactly `(p−y)^k − (p−y−1)^k`; small outputs have
exponentially more preimages (`127:1` at p=7,k=3); tropical matrix powers have invisible edges and orbit expansion
supports a hybrid PRG argument.
- **Newmath experiment/theorem:** package the fiber count as a Dirichlet/Hurwitz
zeta `F_p,k(s) = Σ_{y=0}^{p−1} [(p−y)^k − (p−y−1)^k]^{-s}` (or generating polynomial `Σ_y f_y t^y`), which has an
exact closed form via finite differences and Hurwitz zeta values. Study poles/special values with Witten B₂/G₂
machinery and compare with the max-plus orbit zeta of a tropical matrix (rational via max-plus characteristic
polynomials). Falsifiable question: does the NTSHA bias entropy gap have a clean asymptotic whose leading term is a
Witten rational multiple, and does tropical orbit expansion give real min-entropy growth or only algebraic
non-collapse?

### D5 — Berlekamp–Massey `2L`, arithmetic linear complexity, and Shor-comb rigidity
- **Source:** `Catalog/Probability/PRNGBerlekampMassey.lean`,
`Catalog/MachineLearning/PRNGBerlekampMassey.lean`, `Articles/the_quantum_classical_boundary_in_integer_factoriz.md`,
`Articles/de_quantization_assessed_shors_qft_is_irreducible.md`, `Experiments/UMWWindow/gifp_ref/myRSA_solve.md`.
- **Idea:** `2L` symbols determine any linear-complexity-`≤L` stream forever; Shor's
state across the exponent/function cut has Schmidt rank exactly `r`, flat spectrum `1/√r`, entropy `log r`, bond
dimension `≥ r` (no low-entanglement MPS de-quantization); the classical/quantum difference is the comb input, not the
DFT.
- **Newmath experiment/theorem:** use Berlekamp–Massey over `F_2` to measure the
linear-complexity profile of sequences from Berggren zeta coefficients (parity of counts of primitive triples by
hypotenuse, Legendre/character sequences mod 4) and compare `2L` saturation with the Euler factor `(1+2^{−s})` and
rationality of the tree generating series. Separately, formalise the Shor-comb Schmidt-rank theorem in Lean as a
quantum-information result and relate order `r` distribution to scaled-zero/order-statistics questions; explicitly a
complexity/entanglement statement, not a classical factoring route.

## 4. Honest assessment of "break factoring / encryption / quantum" claims

- **No factoring breakthrough exists in the notes.** Strongest genuine results:
machine-checked class-restricted barriers in `FactoringBarriers/` (not a general hardness proof); structured-promise
deterministic `ResiduePartialFactor` only when `M ≳ N^{1/4}`; adaptive ECM/Bayesian scheduling and small-scale
class-group smoothness lottery; a measured `Θ(√N)` class-group descent dominated by rho/GNFS. Round 55's closure is
right for the wrong reason (cost, not smoothness); the UMW `γ∈[1/3,2/5)` window is conditional and structurally gated
by the counting/GAP wall. Nothing improves GNFS `L[1/3]` for balanced semiprimes.
- **GIFP/myRSA is not an RSA break.** `myRSA_solve.md` is a CTF solve of an LFSR
weak-keygen whose cycle leaks overlap between two moduli; `R114_gifp_retraction.md` explicitly retracts "GIFP
factoring method": it is a two-modulus implicit- factorization attack on planted instances, not general factoring.
Treat any "GIFP beats factoring" claim as retracted.
- **Encryption/ECC notes describe implementation failures, not mathematical breaks.**
Invalid-curve, HNP/nonce leakage, low-Hamming-weight keys, GLV orbit quotients are real but need unvalidating
peer/misuse or give only constant-factor/weak-key gains. Not attacks on correctly deployed RSA-2048,
P-256/Ed25519/secp256k1, or full SHA-256, matching `round8/crypto-hardness-survey.md`.
- **Quantum claims are resource accounting/toy models.** `r125/quantum-axis` is a
re-derivation/correction of 2026 estimates (3.12n mismatch, 1193 vs 1100 qubits, "10×" conflation), not a new
algorithm. Berggren quantum-walk papers prove finite toy theorems (Szegedy unitarity, Grover-type tree query counts)
with no factoring/ECDLP speedup. Shor remains polynomial only on a fault-tolerant QC; none exists. The Shor-state
flat-spectrum theorem explains why low-bond-dimension MPS de-quantization fails; it is not a classical break.
- **Tropical one-way/hash/PRG notes are algebraic proposals, not hardness proofs.**
NTSHA has exact output bias and known `(pℤ)^k` fiber lattice; the claimed bridge to SVP/CVP is not proved. Tropical
OWFs have gauge symmetries and invisible edges; formalised "quantum resistance" is only non-applicability of Grover.
No PQC security reduction exists here.
- **Legal/ethical boundary.** No operational attack instructions here. Deriving
another party's private key, factoring their modulus, or bypassing authentication without authorization is illegal and
unethical. Stay defensive: formalisation, toy/self-generated instances, cryptanalysis of one's own designs,
coordinated disclosure to vendors/CERTs. The notes' invalid-curve/HNP experiments are acceptable only as local
authorised demonstrations; do not apply them to real systems.

## 5. Missed leads / follow-ups from the user's own work

1. `Catalog/Probability/PRNGBerlekampMassey.lean`: clean machine-checked `2L` theorem
with no arithmetic-sequence application yet; pairing with Berggren zeta's `(1+2^{−s})` Euler factor is unexplored.
2. `Papers/pythagorean_spin_geometry_berggren_clifford_embedd.md`: `SL₂` lift, Dirac
gap `√2−1`, Pell coincidence; the real-quadratic Dedekind zeta/regulator extension of `P_K(s)` was not done in
`~/newmath` (all class-number tests were imaginary).
3. `Articles/theory_of_nonlinear_tropical_hash_function.md`: exact fiber formula and
bias but no zeta generating function; finite-difference identity is an obvious exact-special-value test for Witten
B₂/G₂.
4. `Papers/quantum_berggren_hidden_shift_rigidity_via_geodesi.md` and hidden-
subsemigroup paper: collision/injectivity for Berggren word fingerprints but no link to zeta residue `1/(2π)` or
spectral gaps; a zeta-based collision-count theorem is natural.
5. `Papers/cm_ecm_order_round_17_1_the_ecm_order_of_a_cm_curv.md` and
`ecm_parity_*`: exact Frobenius/curve-order parity laws (`a_p=0` for inert `p≡3 mod4` on `y²=x³+x`) — possible bridge
between CM newforms (round 9) and the ECM smoothness lottery; not yet exploited in `~/newmath`.
6. `factor-scratch/r48/notes/*` (NFS/ECM literature sweep) and `r55exp/*` are rich
negative results; any future factoring brainstorm should read `FactoringBarriers/RESEARCH.md` first (it notes 39 early
rounds went unread and caused repeated work).
