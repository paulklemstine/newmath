# Realistic applications and concrete research uses of `~/newmath`

*Round 6 applied-mathematics assessment, written 2026-12-29. Sources: `README.md`,
`program/whats-next.md`, `program/open-mathematics.md`, `results/*.md`, `essays/*.md`. Rule throughout: separate (a) machine-checked catalog lemmas, (b) hand proofs and
numerics from this workspace, (c) classical literature. No application below changes factoring complexity or breaks a cryptographic primitive.*

## 1. Candidate applications — summary table

Each row's one-paragraph honest assessment is given directly below the table under the same number. Maturity is one of near-term / medium / long-shot / dead end.

| # | Area | Idea | Result used | Maturity |
|---|---|---|---|---|
| 1 | Number theory / analysis | Explicit formula for `A(X) = Σ_{c≤X} a(c)`; error from poles `s = ρ/2`. | `Z(s)` closed form; `riemann-zeros-and-class-groups.md` §3. | medium |
| 2 | Number theory / class groups | General `P_K = (w_K/(h_K ζ(2s))) Σ_χ L_K(s,χ)`; read class group from finite parts. | `area-witten-and-general-proof.md` §1; `all-sides...` §2; `eisenstein...` §2. | near-term |
| 3 | Number theory / equidistribution | Residue classes via `Z_ψ`; angles via Hecke twists; discrepancy. | `Z_ψ` (Experiment 2); Hecke angle twist (`gln-bridge.md` §2.3, Experiment 4). | near-term |
| 4 | Number theory / moments | Second moment `Σ_{n≤X} a(n)²`; distribution of `ω(c)`. | `area-witten...` §4 (`Σ b(n)²n^{-s}=ζ(s)²H(s)`, heuristic `H(1)/4 ≈ 0.0214`); `a(c)=2^{ω(c)-1}`. | medium |
| 5 | Number theory / modular forms | Theta dictionary: `θ_{ℤ[i]}` level 4, `θ_{ℤ[ω]}` level 3; angle twists as CM theta/Hecke forms. | `gln-bridge.md` §2.7; `open-mathematics.md` §5. | medium |
| 6 | Formal verification | `berggren-zeta` Lean/Palomar: port six catalog files, `eulerProduct_euclid`, closed form, residue, continuation. | Catalog `BerggrenZeta*.lean` (1956 lines, 0 sorry); `gln` `entireZeta_ne_zero`, `hasSum_dedekindZeta`, `hecke_functional_equation`. | near-term |
| 7 | Formal verification / gln | Concrete `ℚ(i)`/`ℚ(√−3)` instances, analytic class number formula, class-group characters, theta files, Gauss reduction. | `gln-bridge.md` §3–4; `eisenstein...` §5; `riemann-zeros...` §5. | medium |
| 8 | Formal verification / lattices | `Lattice/RankTwo/` in `formal-math/lattices`: exact `covRad`, attainment, equality cases, Gram bridge, Kershner `2π/√27`. | `rank2-lattice-covering.md`; catalog `DiophantineLatticeCoveringRadius.lean`, `...RankTwoStrict.lean`, `...BinaryEnumerator.lean`. | near-term |
| 9 | Formal verification / complexity | Restate collision barrier in word-RAM; Tier-2 `collision_factoring_not_subroot`; Rosetta `BarrierModel`. | `collision-factoring-barrier.md` §3; `rosetta-three-languages.md`; catalog barrier files; `3sum-apsp`. | medium |
| 10 | Cryptography | No-go suite for Pythagorean factoring; Model Theorem (Pythagorean reveal walk = Fermat walk in `Θ(√N)`). | `pythagorean-factoring-frontier.md` §1, §6; `polyWitness_eq_gcd_const`, `tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`, `node_ratio_identity`, `word_recovers_factorization`. | medium |
| 11 | Cryptography / PRNG audit | Exact bias tables for Pythagorean generator streams; angle discrepancy. | `Z_ψ`; Hecke twists; catalog `Pythagorean/PRNGBerggren*.lean` (Fingerprint/Classifier/Coverage/Rate/SeedCode). | near-term |
| 12 | Cryptography / lattice-crypto proofs | Use rank-2 library to support QWORM/BDD/GapSVP formalizations or PKE proofs. | `rank2-lattice-covering.md`; `formal-math/lattices`; crypto-notes scan (§3). | long-shot |
| 13 | Algorithms / data | Index, count, compress, benchmark triples: `a(c)=2^{ω(c)-1}`, `N(H)~H/(2π)`. | `Z` closed form; catalog `BerggrenZetaCounting` (`N_theta`); deepmind `card_posPrimitiveBelow_sub_div_pi_isLittleO`. | near-term |
| 14 | Algorithms / random generation | Structured Monte Carlo inputs from angles and Gaussian norms; low-discrepancy test vectors. | Hecke equidistribution; `Z_ψ`; `a(c)` weights. | medium |
| 15 | Physics / math physics | Area zeta of primitive triangles as a Witten `B₂` zeta; rational special values; moduli-volume dictionary. | `area-witten...` §2: `Z_Δ = ζ_{B2}/(6^s(1+2^{-2s})ζ(4s))`; `Z_Δ(2)=1/34`, `(4)=1437/1859138`, `(6)=20757175/968383680827`; Witten's volume formula. | long-shot |
| 16 | Physics / Lie theory | Classify seed invariants giving root-system Witten zetas; contrast perimeter, Markoff, Apollonian. | `area-witten...` §2–3 (B₂ identity; perimeter non-collapse); `whats-next.md` §2 items 7–9. | long-shot |
| 17 | Physics / quantum chaos | Treat half-scaled zeros `ρ/2` as spectral statistics / spectral determinant. | `riemann-zeros...` §3; `essays/half-scaled-zeros.md`. | dead end |
| 18 | Physics / statistical mechanics | Lattice theta functions, 2D covering/quantization, square vs hexagonal extremal lattices. | `rank2-lattice-covering.md` (`covRad_eq_third_iff`, `λ₁/3 ≤ μ`); theta series of `ℤ[i]`/`ℤ[ω]`. | long-shot |
| 19 | Physics / AdS-CFT | "Area = Witten B₂" as AdS/CFT, entropy or CFT correlator statement. | `area-witten...` §2; Witten volume formula. | dead end |
| 20 | ML / data science | Theta/lattice kernels and feature maps from `θ_{ℤ[i]}`, `θ_{ℤ[ω]}`, angle/radius features. | `gln-bridge.md` §2.7; theta series; angle twists. | long-shot |
| 21 | Education / outreach | Tree-to-L-function teaching unit: seeds → `ℤ[i]` → `ζ_{ℚ(i)}` → `Z` → `1/(2π)` → half-scaled zeros; Eisenstein and Witten extensions. | All `results/*`, `essays/*`; catalog `BerggrenZeta*.lean`; Experiments 1–5. | near-term |

### Honest assessments (one paragraph per row)

**1. Half-scaled explicit formula.** Worth a short analytic note, but its content is a worked explicit formula, not evidence for RH. Perron plus the closed form gives main
term `X/(2π)` and a sum over `ρ/2` with coefficient `ζ(ρ/2)L(ρ/2,χ₄)/(2ρ(1+2^{-ρ/2})ζ'(ρ)) · X^{ρ/2}`. Under RH (generic simple zeros, no cancellation) the error is
`O(X^{1/4+ε})`; the known zero-free region for `ζ` gives only `X^{1/2-c/log X}` unconditionally, so the unconditional gain is modest. The numeric check at `10^6` (error
`−15.94` vs `X^{1/4}=31.6`) probes only the first few zeros. Novelty: a third worked example after `ψ(x)` and the divisor problem, with half-scaled ordinates.

**2. Class-group decomposition.** The proof is elementary (finite abelian character orthogonality plus split/inert/ramified Euler factors) and is written in `area-witten...`
§1; numerics exist for `h = 1, 2, 3`. As a class-number algorithm it is a **dead end**: `Res P_K = 12/(π√D)` is independent of `h`, and extracting `h` from the finite parts
needs the very class-group characters/L-values one would want to compute; it does not beat binary quadratic forms or baby-step giant-step. Real output: a clean short note, `h
= 4` numerics, and a formalization target in `gln`.

**3. Equidistribution.** Genuine but modest and close to classical primitive-Gaussian- integer equidistribution. For non-principal `ψ`, `Z_ψ` is analytic at `s = 1`, so
orthogonality/Tauberian gives equal densities in admissible classes with a power-saving rate from a zero-free region for the relevant Dirichlet/Hecke L-functions. Angles
follow from Weyl's criterion plus `L(1,ψ_k) ≠ 0` for `k ≡ 0 mod 4`; rates need zero-free information, not just the identity. Value is the exact twist packaging and the audit
of tree streams, not a new distribution theorem.

**4. Moments.** This can likely be made rigorous by ordinary Selberg–Delange once analytic continuation and nonvanishing of `H` near `s = 1` are checked. But it is a standard
exercise for a specific multiplicative function, not deep new theory. Numerics at `X ≤ 2·10^6` give `M₂/(X log X) = 0.0274`, still slowly decreasing toward `0.0214`, so do not
quote the constant as proved. Two short paper sections, not a paper alone.

**5. Theta / modular forms.** Mostly classical: `θ_{ℤ[i]}(q)=Σ_{z∈ℤ[i]}q^{N(z)}` is the standard weight-1 form for `Γ₀(4)`, and `Σ cos(kθ)c^{-s}` is a Hecke L-function / CM
theta series. New content is only the dictionary (tree zeta = theta with imprimitive and unit terms removed) and concrete Lean instances in `gln`'s `ForMathlib/Modular/*`. Do
not claim discovery of modularity; low-risk formalization/exposition target, low novelty as arithmetic.

**6. `berggren-zeta` Lean project.** Strongest near-term formalization bet. The tree/bijection/abscissa/counting are already machine-checked; the missing pieces are the
multiplicative Euler product (Nat route recommended to avoid `ℤ[i]` UFD) and the closed form/residue. `gln` supplies zero-freeness and Dedekind/Hecke formalism. Risks: API
drift v4.28 → v4.34.1, availability of `L(1,χ₄)=π/4` and a concrete `ℚ(i)` `NumberField` for the gln version; budget 1–3 weeks, with a smaller pure-Mathlib closed form as
fallback. Success is a first machine-checked Euler product for a tree-defined series and a reusable template.

**7. `gln` library additions.** Real library work but months, not days: `gln` has general Dedekind/Hecke theorems and `NumberField.classNumber`, but no
`GaussianInt`/`EisensteinInt`, no concrete `ℚ(i)`/`ℚ(√−3)` ring-of-integers identification, no analytic class number formula instance, no Gauss reduction, no `P_K` character
decomposition. High-value targets: `L_K(s,χ∘N) = L(s,χ)L(s,χχ_D)` (quadratic base change) and `Res P_K = 12/(π√D)`. Do not assume these are quick because gln has the general
theory.

**8. Rank-2 lattice library.** Very solid: the rational core (`covRad a b c = ac(a−b+c)/(4ac−b²)`, `deepHole_isInhomMin`, `binary_covering_radius_eq`, `λ₁/3 ≤ μ`,
`covRad_eq_third_iff`, `rank_two_covering_strict`, `coverEnum`) is sorry-free; porting is mechanical and the only medium gap is the Gram bridge `coveringRadius L² = covRad a b
c` over `Submodule ℤ E`/`successiveMinimum`. Success: compiled library at v4.34.1 with 0 sorry, exact dim-2 case plus Kershner constant; contribution to `lattices`/openai-math
companion. Caveat: formula is classical (Clark–Jagy Thm 5.1; Voronoi/Delaunay); novelty is formalization only.

**9. Barrier / Rosetta formalization.** Worth doing as a methods/formalization paper, not a complexity breakthrough. Tier 1 is a port. Tier 2 needs `IsCollisionEnumerator`
designed so that `steps ≥ trace length ≥ |C.space|`; that definition is the crux and may turn out too weak or too strong (the result is model-dependent). Tier 3 (conditional
on 3SUM) is vacuous: `Theorem_22_3SUM` (arXiv:2610.06783) refutes 3SUM, so `¬ ThreeSumHypothesis` is a ~3-line consequence. The surviving barrier is unconditional but
class-restricted (GNFS is not a collision enumerator); never present it as a general factoring lower bound. Rosetta's three avatars are genuine but methodological.

**10. Pythagorean-factoring no-go suite.** Honest, useful negative result: polynomial invariants are provably information-free (`polyWitness_eq_gcd_const`), collision reveals
need `>√N` tuples and span `≥ p` (`tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`), and the Berggren tree is an information-neutral re-encoding whose walk is Fermat's
`Θ(√N)` search in ternary clothing (`node_ratio_identity`, `word_recovers_factorization`). The fully stated Model Theorem still needs the adaptive-walk span lemma; medium
effort, modest novelty. It changes no factoring complexity, has no cryptanalytic payoff, and must stay class-restricted (GNFS runs in `2^{Õ(n^{1/3})} ≪ 2^{n/2}`). Value:
closes a recurrent speculative loop and leaves a reusable formal model.

**11. PRNG auditing.** A real but narrow applied use: **statistical hygiene, not cryptanalysis**. Given a specified generator (branch policy plus readout), the twists give
exact Dirichlet series for `c mod q` and expected frequencies; Hecke twists bound angle discrepancy. Auditing compares observed stream statistics with these deterministic
predictions and checks claims of uniformity. It does **not** show unpredictability or break any PRNG: a deterministic tree from an explicit seed is low-entropy, and the
constraints (`c ≡ 1 mod 4`, Gaussian norms) are trivial fingerprints. Also, depth-truncated streams weight nodes unequally and need not follow the natural `c≤X` weighting
of `Z`; measure that mismatch rather than paper over it. Worth a short cautionary note only because the catalog has PRNG-thread claims.

**12. Lattice-crypto formalization support.** Almost no direct consumer. `lattices/` and crypto-notes are high-rank (module lattices ~rank 512) and bound-flavored; BDD/GapSVP
reductions need high-dimensional approximation factors, not an exact rank-2 `covRad`. No security-critical crypto proof in the workspace uses these lemmas. The only honest
benefit is the Gram-bridge template (`Fin 2 → ℚ` to `Submodule ℤ E`) and a warm-up for formalizing lattice algorithms; do not label this a "lattice-crypto application" or
imply hardness.

**13. Indexing / compression / benchmarks.** Modest practical utility, no algorithmic surprise. The formula `a(c)=2^{ω(c)-1}` on admissible `c` is exact, and `H/(2π)` is
already proved, so exact counts and test oracles are available. But selecting/indexing the `k`-th triple still needs a sieve/factorization or tree traversal; the closed form
is a global identity, not a ranking algorithm. "Compression" is mainly storing admissible numbers with multiplicities; the tree's depth/layer is analytically invisible (`Z`
depends only on the multiset of hypotenuses). Useful for benchmark expectations and sanity checks of enumerators, not a new data structure.

**14. Structured random generation.** Legitimate only as structured test-data generation: angles of primitive Gaussian integers are equidistributed (Weyl/Hecke), and weights
`2^{ω−1}` are explicit. The outputs are highly structured and trivially distinguishable from uniform integers; branch policies and depth truncation distort the distribution;
mixing rates are slow. Not a PRNG or CSPRNG. Small use: testing algorithms on triples with natural weights, or generating non-uniform lattice points for experiments; do not
claim cryptographic randomness.

**15. Witten B₂ / moduli spaces.** A genuinely interesting dictionary, but not a physical prediction. Witten zetas do appear in volumes of moduli spaces of flat
connections/representations (Witten 1991; rationality via Zagier), and the identity gives `Z_Δ(2k) ∈ ℚ` and a new combinatorial model for `ζ_{B2}`. But the "area" is triangle
area, not a moduli-space volume, and no observable is computed. Near-term output is a careful expository/math-physics note with correct literature credit (Lambek–Moser,
Witten–Zagier, Hulse et al.); actual physics use is speculative.

**16. Root-system classification programme.** Root-system/Witten zetas are a real subject (`B₂`, `B₃`, `G₂`, ...), and representation zeta functions of p-adic/Lie groups are
related but different objects (p-adic integration, not just root-system sums); no bridge is established here. One explicit identity (area = `B₂`) and one non-collapse
(perimeter) are the only evidence. The classification question is attractive and could yield a small contrast theorem, but beware pattern-chasing: Markoff/Apollonian have no
UFD and open asymptotics, so expect failure, not a formula. Long-shot with honest negative-theorem upside.

**17. Quantum chaos.** Dead end as physics. `{ρ/2}` is a linear rescaling of the zeros of `ζ`; rescaling ordinates changes no local spacing statistics (up to scale), gives no
new spectral correlation, and no Hamiltonian/operator is constructed. The explicit formula and `X^{1/4}` error are analytic number theory (row 1). At `X=10^6` the count probes
a handful of zeros and says nothing about random-matrix statistics or RH. Half-scaled zeros are a good teaching picture, not a quantum system; any "quantum chaos evidence"
claim would mislead.

**18. Statistical mechanics / lattice models.** Theta series and lattice energies are standard in 2D statistical mechanics and quantizer theory; nothing here computes a new
partition function. The concrete geometric output is exact rank-2 `μ` and equality cases giving the hexagonal quantizer/covering constant; classical (Kershner 1939;
Clark–Jagy). Could support a teaching note or small quantizer benchmark, but not a physics result. Do not force lattice models onto a classical formula.

**19. AdS/CFT.** Dead end, and worth saying loudly: the word "area" is a coincidence. Witten zeta functions appear in volumes of moduli spaces of flat connections and in 3d/2d
gauge-theory mathematics, but the Pythagorean-triangle sum is not a moduli-space volume and no CFT correlator, black-hole entropy or AdS partition function is computed. Any
such paragraph would be analogy at best. Keep the legitimate content (exact rational `ζ_{B2}` values, combinatorial model) in number theory/Lie theory.

**20. ML theta/lattice kernels.** Skeptical; do not spend a week without a concrete dataset. Theta series here are one-variable `q`-series, equivalently periodic/heat kernels
on tori — classical and not obviously better than RBF/periodic kernels. There is no dataset, benchmark, or learning problem in the workspace, and the "lattice kernel"
crypto/LWE literature is unrelated. A defensible mini-project would need a lattice-valued task and strong baselines; otherwise this is a buzzword trap.

**21. Education / outreach.** Best value per hour. It is a coherent undergraduate number-theory/analytic-NT unit: parameterization, Euler products, Dedekind zeta, characters
mod 4, Perron/moments, with Python/mpmath labs and a Lean mini-project. Caveats must be explicit: distinguish machine-checked catalog lemmas from hand derivations and
numerical checks; no RH proof. Excellent outreach/teaching artifact and a natural on-ramp to `gln`; not a research paper, but high probability of success.

## 2. Top 5 realistic bets

1. **`berggren-zeta` Lean project.** Effort **1–3 focused weeks** (port 2–4 days; Euler product/closed form 1–2 weeks; continuation via `gln` 3–5 days). Success: at
   v4.34.1, a sorry-free `BerggrenZetaClosedForm.lean` with `eulerProduct_euclid`, `berggren_zeta_closedForm`, `tendsto_sub_one_mul_Z`, and `berggren_meromorphic_half`
   (using `entireZeta_ne_zero`), plus build log and comparator/Palomar package; stretch `berggren_angle_twist` after a concrete `ℚ(i)` `NumberField`. Failure mode:
   `L(1,χ₄)=π/4` or L-function API gaps; fallback is the Nat-multiplicative Euler product plus algebraic closed form. Highest-certainty novel artifact in the workspace. 2.
   **Number-theory short paper: area = Witten B₂ + general class-group theorem.** Effort **4–8 weeks part-time**. Success: rigorous, correctly attributed write-up
   (Lambek–Moser, Witten–Zagier, Hulse et al., Clark–Jagy) proving `P_K` and `Z_Δ = ζ_{B2}/(...)`, with `h = 4` checks (D = −39, −55, −56, −84), exact values verified to
   higher precision, and a submitted short note. Risk: Witten-zeta/area-series overlap in the literature; novel pieces are the factorization, rational values, and
   character theorem, not a new L-function. Success is a referee-proof note, not a breakthrough. 3. **Half-scaled zeros explicit-formula note.** Effort **3–6 weeks**.
   Success: complete Perron/contour proof with stated genericity and cancellation caveats; unconditional error from a zero-free region; conditional `O(X^{1/4+ε})` under
   RH; a smoothed numerical test against the first 20–50 zeros up to `X = 10^8–10^9`; optionally a statement-level `gln` formulation using `RiemannHypothesis F`. Failure
   mode: Perron/cancellation bookkeeping and slow numerics consume the budget. Do not sell as RH evidence; success is a clean analytic-NT worked example plus reproducible
   script. 4. **`lattice-rank2` library in `formal-math/lattices`.** Effort **2–4 weeks**. Success: `Lattice/RankTwo/{Basic,Reduce,Covering,Rigidity,Enumerator}.lean`
   compiles at v4.34.1 with 0 sorry, including `binary_covering_radius_eq`, `covRad_eq_third_iff`, `rank_two_covering_strict`, Gram bridge `coveringRadius L² = covRad a b
   c` over `Submodule ℤ E`, and Kershner `2π/√27`; submitted/merged contribution. Risk: only the Gram bridge is real work; the rational core is mechanical porting. Success
   is a usable formalization, not a crypto result. 5. **PRNG / equidistribution audit note.** Effort **1–3 weeks**. Success: specify a concrete generator from the catalog
   `PRNGBerggren*` thread (branch policy plus readout), derive the exact `c mod q` table for `q = 5, 8, 12` from `Z_ψ` at `s = 1`, compute empirical frequencies and angle
   discrepancy for streams up to `10^6–10^7` nodes, and separate natural `c≤X` weighting from depth-truncated behavior. A 4–8 page audit with an explicit "not an attack;
   equidistribution ≠ unpredictability" conclusion is the deliverable. Risk: the generator is under-specified or the result is a no-op ("statistics match, no bias"); still
   an honest negative/hygiene result. If the PRNG thread proves too vague, switch to the 3–5 day education module (row 21), the highest-certainty quick win.

*Not in the top five: collision-barrier Tier-2 (design risk in `IsCollisionEnumerator`), formal `gln` class-number work (months), and all physics/ML rows (speculative).*

## 3. Do not pursue / false leads

- **Breaking RSA/ECC or speeding up factoring with Pythagorean/Berggren trees.** Refuted by the workspace's own barrier suite: `polyWitness_eq_gcd_const`,
  `tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`, `node_ratio_identity`, `word_recovers_factorization`; a tree walk is Fermat in ternary
  clothing. Also GNFS is `2^{Õ(n^{1/3})} ≪ 2^{n/2}`, so any general sub-`√N` claim is false; only class-restricted barriers survive. - **Claiming Pythagorean PRNG
  unpredictability/randomness from tree or angle equidistribution.** Equidistribution is a distribution statement, not security; deterministic tree streams from fixed
  seeds are low-entropy and constrained (`c ≡ 1 mod 4`, etc.). Audit biases if there is a concrete generator claim, but do not call it a CSPRNG or an attack. Be careful:
  `Z` weights by `c^{-s}` (natural `c≤X`), not by depth; depth-truncated streams can differ strongly. - **"Proving RH from the tree" or treating half-scaled zeros as
  evidence for RH.** `Z` only packages zeros of `ζ` as poles at `ρ/2`; the equivalence "poles on `Re = 1/4`" is modulo cancellations and adds no zero-free information.
  Numerics at `X ~ 10^6` see the first few zeros and are consistency checks, not evidence; the unconditional zero-free region gives only a modest error term. - **Quantum
  chaos / random-matrix claims from half-scaled zeros.** Linear rescaling of ordinates leaves spacing statistics unchanged; no Hamiltonian or scattering system is
  constructed; no new spectral correlation is derived. Keep this as a teaching picture only. - **AdS/CFT, black-hole entropy or CFT correlator claims from "area = Witten
  B₂".** The "area" is triangle area; Witten zeta's moduli-volume role does not make the Pythagorean sum a moduli-space volume. No observable is predicted; such claims
  would be hype. - **"Residue counts the class number" and class-number algorithms from `P_K`.** Round 3 corrected this: `Res P_K = 12/(π√D)` is independent of `h`; the
  class number sits in finite parts requiring class-group characters. No shortcut to Heegner–Stark or subexponential class-number computation. - **The 3SUM-conditional
  factoring barrier (Tier 3).** The antecedent is refuted by the very paper `3sum-apsp` formalizes (`Theorem_22_3SUM`, arXiv:2610.06783); the conditional is vacuous. Keep
  only the unconditional Tier-2 model-dependent statement if `IsCollisionEnumerator` can be justified. - **Forcing Witten/closed forms for perimeter, Markoff or
  Apollonian trees.** Perimeter reduces to an alternating Euler double sum (Mordell–Tornheim type); Markoff/Apollonian lack the UFD/norm-form mechanism and their
  asymptotics are open. Treat non-collapse as a contrast result; do not hunt formulas the structural argument says should not exist. - **Rank-2 covering radius as
  lattice-crypto hardness or cryptanalysis.** Crypto-notes is high-rank and bound-flavored; 3 files mention covering radius only as a crude bound, none rank-2. The exact
  formula is classical (Clark–Jagy), and no security reduction consumes it. Formalization warm-up only. - **ML "theta/lattice kernel" product without a dataset.** Theta
  series are standard torus/heat kernels; no benchmark, no advantage, no learning task in the workspace. This is a buzzword trap until a concrete problem and baselines
  exist. - **Expecting a quick `gln` analytic-class-number-formula formalization.** `gln` lacks concrete `ℚ(i)`/`ℚ(√−3)` `NumberField` instances, `GaussianInt`, Gauss
  reduction, the class number formula instance, and theta files; budget months, not days. - **Claiming `D = −14` is a fundamental discriminant in the `h = 4` plan.**
  `ℚ(√−14)` has discriminant `−56`; use fundamental `D ∈ {−39, −55, −56, −84}` (and verify class-group type, e.g. `−84` for `C₂×C₂`) before publishing a table.

## 4. Concrete next experiments (3–5, each runnable in a day to a week)

1. **Half-scaled-zero explicit formula (Python, 3–5 days).** Sieve `a(c)=2^{ω(c)-1}` on admissible `c≤X` (try `X=10^7, 10^8`) and form `A(X)−X/(2π)`. Separately compute,
   with `mpmath.zetazero` and `mpmath.zeta`/`dirichlet` (`χ₄=[0,1,0,-1]`), the sum over the first 20–50 zeros of `[ζ(ρ/2)L(ρ/2,χ₄)/(2ρ(1+2^{-ρ/2})ζ'(ρ))]·X^{ρ/2}`, plus
   the bounded log-periodic term from `1+2^{-s}=0` (`s=−(2m+1)πi/log 2`). Compare `A(X)−X/(2π)` with the zero sum and the next-zero residual; use a smoothed/weighted count
   if raw Perron truncation dominates. Deliverable: table/plot and `experiments/round6_explicit_formula.py`. Success = residual drops to the scale of omitted zeros;
   failure = switching/truncation diagnostics point to larger `X` or smoothing. Do not interpret as RH evidence. 2. **Class number 4 numerics (Python, 2–4 days).** Extend
   `pythagorean_zeta_round4.py`: compute Gauss-reduced forms for fundamental `D = −39, −55, −56` (class group `C₄`) and `D = −84` (verify `C₂×C₂`), build class-group
   characters (order-4 characters and products of genus characters), and compare the box sum `P_K(s)` at `s = 2, 3` with `(w_K/(h_K ζ(2s)))Σ_χ L_K(s,χ)`, using an Euler
   product over primes up to e.g. 40,000 for the L-functions. Deliverable: `experiments/pythagorean_zeta_round6.py` plus output table with box-tail diagnostics and
   `12/(π√D)` residue checks. Success = agreement to tail precision at `s=3`; a discrepancy is a real finding about local/ramified factors. 3. **PRNG / equidistribution
   audit (Python, 3–7 days).** Define two concrete streams from the Berggren tree: (i) all nodes at depth `K` (BFS, `3^K` nodes, `K=14–16`), (ii) coarse enumeration by
   hypotenuse `c≤X`; record `c mod q` for `q=5,8,12` and angles `θ`. Compute exact predictions: for (ii), densities from `Z_ψ` at `s=1` (non-principal twists analytic →
   equal admissible densities; principal → residue `1/(2π)`), and angle discrepancy `max_k |Σ cos(kθ)|/count` for `k=4,8`. Compare empirical vs exact, and compare (i) vs
   (ii) to expose spine/depth bias. Deliverable: script plus bias table; success = quantified match or branch-dependent bias, with explicit "no unpredictability/attack
   claim." 4. **Lean closed-form port (Lean, 1–2 weeks).** Copy the six `BerggrenZeta*.lean` files into a v4.34.1 workspace, fix API drift, compile; then add
   `BerggrenZetaClosedForm.lean` targeting `eulerProduct_euclid` (Nat-multiplicative route via `r(n)=2^{ω(n)}`), `berggren_zeta_closedForm`, and `tendsto_sub_one_mul_Z`;
   stretch `berggren_meromorphic_half` importing `entireZeta_ne_zero` from `gln`. Deliverable: `lake build` log with 0 sorry. Success = closed form plus residue compile;
   if L-function APIs block, ship the Euler product and algebraic identity with the analytic limit left as a clearly marked target. (Week-2 stretch: `berggren_angle_twist`
   after a `ℚ(i)` instance.) 5. **Lean rank-2 lattice library (Lean, 1–2 weeks).** In a v4.34.1 fork/pin of `formal-math/lattices`, create
   `Lattice/RankTwo/{Basic,Reduce,Covering,Rigidity,Enumerator}.lean`; port `covRad`, `deepHole`, `binary_covering_radius_eq`, `covRad_eq_third_iff`,
   `rank_two_covering_strict`, `coverEnum`; prove the Gram bridge `coveringRadius L² = covRad a b c` and the Kershner `2π/√27` corollary. Deliverable: sorry-free library
   plus comparator JSON/PR notes. Success = the bridge and exact dim-2 theorem compile in the target repo; if the bridge stalls, ship the rational rank-2 library as a
   standalone dependency and document the remaining `Submodule ℤ E` interface.

## 5. Calibration

The real strengths of `~/newmath` are **formalization** (a machine-checked tree Euler product; first rank-2 exact covering radius; a barrier suite), **packaging** (one object
read as tree, lattice, L-function, Hecke twist, Witten zeta), and **teaching**. The analytic identities are classical in content with modest new packaging (the area = Witten
B₂ factorization and the general `P_K` character theorem are the most novel mathematics, and both are short notes rather than breakthroughs). Nothing here touches factoring
hardness, cryptographic security, RH, or physics in the ways a hype-driven reading would suggest. The honest programme is to publish/formalize the short notes and no-go
results, use the PRNG thread only for a statistical audit, and keep the physics/ML rows as clearly labelled analogies or teaching devices.
