# Round 8 — connections: Pythagorean tree zetas meets current mathematics

**Date:** 2026-12-29 (research subagent).
**Read:** `results/area-witten-and-general-proof.md`, `riemann-zeros-and-class-groups.md`,
`all-sides-and-class-number-three.md`, `eisenstein-and-class-number-bridges.md`, `gln-bridge.md`, `paper/short-paper.md`, round 6/7 reports.  Web sources are listed at the end; search hits
not read are marked as such.

The object is the Berggren tree series `Z(s)=sum_w c(w)^{-s}` and its cousins: legs, area `Z_Delta`, twists `Z_psi`, angle twists, and primitive-element zeta `P_K`.

## Ranking table (novelty x feasibility)

| rank | direction | novelty | feasibility | verdict |
|---:|---|---|---|---|
| 1 | Area = Witten B2 vs 2025/26 `so(5)` representation counts | high | high | **do now** |
| 2 | Angle twist = explicit CM newforms (4.5.b.a, 3.7.b.a) | med-high | very high | **do now** |
| 3 | h=5 class group = weight-1 newform 47.1.b.a; finite part | med-high | high | **do now** |
| 4 | AP distribution/twists vs sums-of-two-squares literature | medium | high | do now / worthwhile |
| 5 | Primitive Witten zetas for A2/G2 | medium | high | worthwhile |
| 6 | Shintani / prehomogeneous zetas as framework | low-med | medium | worthwhile (mostly packaging) |
| 7 | Tamagawa/Manin-Peyre reading of residue `1/(2pi)` | low-med | medium | worthwhile expository |
| 8 | Dynamics: tree zeta vs Ruelle/Gauss/Markoff/Apollonian | medium | low (exact) | conceptual note; exact identities dead end |
| 9 | Additive combinatorics of *distinct* hypotenuses | low direct | medium | dead end for our series; monitor |
| 10 | Gross–Zagier / p-adic Gross–Zagier via conductor | high | low | dead end now |

## 1. Witten B2, `so(5)` representation counting, and the second pole (do now)

**Idea.** The area series is the primitive part of the dimension-counting zeta of `so(5)`, so the 2025/2026 Witten-zeta literature gives an exact asymptotic ladder for Pythagorean areas and
an explicit prediction for `Z_Delta`. **Exact object.** `A_all(s)=sum_{m,n>=1}[mn(m+n)(m+2n)]^{-s}=xi_{B2}(s)`, `zeta_{so(5)}(s)=6^s A_all(s)`, and
`Z_Delta(s)=A_all(s)/((1+2^{-2s})zeta(4s))`; `so(5)` dims are `jk(j+k)(j+2k)/6` (`j,k>=1`). **Known/current.** Nayak–Meher–Rout (arXiv:2509.17873, Sep 2025) prove `sum_{n<=x}
rho_{so(5)}(n)=(sqrt3 Gamma(1/4)^2/(4 sqrt(pi)))x^{1/2}+K x^{1/3}+O(x^{1/4})`. At `x=X/6` their main term equals `A_all(X)`'s main term `Gamma(1/4)^2/(4 sqrt(2pi)) sqrt(X)` exactly (checked
numerically).  Their Prop. 2.4 gives poles `1/2` and `d/3` (`d<=1` odd, `d/3` nonintegral), so the `x^{1/3}` term is the residue at `s=1/3`.  Matuzas (arXiv:2607.12728, 2026) proves the
universal leading residue at `2/h`; for B2 (`r=2,h=4,N=4`) this gives `Res A_all(1/2)=Gamma(1/4)^2/(8 sqrt(2pi))`, matching ours.  Matuzas (arXiv:2608.16363, 2026) gives second pole
`q_2=(r-1)/(N-1)=1/3` for B2. **What would be new.** (i) `Z_Delta` has denominator `zeta(4s)`, hence poles at **`s=rho/4`** (quarter-scaled Riemann zeros), plus the pole at `s=1/3`:
`P(X)=#{seeds: Delta<=X}=c sqrt(X)+C X^{1/3}+...`, `C=3*6^{-1/3} Res_{s=1/3}zeta_{so(5)}(s)/((1+2^{-2/3})zeta(4/3))`. So the primitive count has a second main term (not in our paper), and
after smoothing the `O(X^{1/4})` boundary error one should see `X^{1/4}` oscillations at quarter-scaled zeros.  (ii) Check the 2025 `K`: a quick evaluation gives `K~-8.337`, while the simple
pole at `1/3` predicts coefficient `~-1.058` (ratio `~7.88`) — either a normalization/typo or an unresolved contribution; resolve before citing `K`.  (iii) `Z_Delta(0), Z_Delta'(0)` can be
tested against Au–Onodera's 2026 hyperplane formulas (arXiv:2609.20740). **First experiment.** Recompute `K` from `Res_{1/3} zeta_{so(5)}`, compare with direct counts `sum_{Delta<=6x}1-main`
up to x~1e8; verify `P(X)` against the two-term formula; smooth Perron to detect `rho/4`.  **Verdict: do now — highest payoff, potentially a new theorem/corrigendum.**

## 2. Theta series with harmonic polynomials: angle twists are CM newforms (do now)

**Idea.** `cos(k theta)` is a theta series with harmonic polynomial of degree k, hence a cusp form of weight k+1; for k=4,6 it is a unique CM newform. **Exact object.** For k=4 set
`H_4(m,n)=Re((m+in)^4)=m^4-6m^2n^2+n^4` and `Theta_4(tau)=sum_{z in Z[i]} H_4(z) q^{N(z)}` (harmonic degree 4: weight 5, level 4, Nebentypus `chi_4`).  LMFDB **4.5.b.a** (weight 5, level 4,
char orbit 4.b, order 2, parity -1, CM disc -4, dim 1) has `q-4q^2+16q^4-14q^5-64q^8+81q^9+...`; direct computation gives `Theta_4=4 f_{4.5.b.a}` (coeffs: units 4; norm 2 gives -16; norm 4
gives 64; norm 5 gives -56).  For `K=Q(sqrt(-3))`, k=6, the analogue is a multiple of unique CM newform **3.7.b.a** (weight 7, level 3, char order 2, CM disc -3): `q-27q^3+64q^4-286q^7+...`.
By Hecke theory its L-function is `L(s,psi_k)`. **Known/classical.** Hecke theta series with Grossencharacters; LMFDB; arXiv:1111.0572 notes the first cusp form on `Gamma_1(4)` is weight 5
and CM by Q(i). **What is new.** An explicit combinatorial q-series identity: the primitive odd-norm projection of `Theta_k/8` is the tree angle-weighted series `sum_w cos(k
theta_w)q^{c(w)}`; Eq. (4) of the paper is the Euler-factor restatement of the newform's L-function.  This gives a concrete LMFDB object and a gln formalization target (gln has
`InfinityType`, `IsHeckeCharacter`, `LSeries`, modular Hecke; it lacks concrete Q(i) and theta series). **First experiment.** Compare tree coefficients `cos(4 theta_w)` with `a_n/4` of
4.5.b.a for primes p<=1e4; verify `Theta_4=4f` by q-expansion; repeat for k=6 and 3.7.b.a; test k=8 (weight 9 level 4).  **Verdict: do now — verified target, cheap.**

## 3. Class groups at h=5 and weight-1 newforms; finite parts (do now)

**Idea.** At h=5 the primitive-element zeta exposes a degree-2 weight-1 CM newform, and the finite part at s=1 is a Kronecker-limit object. **Exact object.** For `D=-47,-79,-103,-127` (all
h=5; e.g. D=-47 reduced forms `(1,1,12),(2,+-1,6),(3,+-1,4)`), `Cl=C5`; with w=2, `P_K=(2/5)(zeta_K+2L(s,chi_1)+2L(s,chi_2))/zeta(2s)` (split local factors are `(1-2cos(2pi
ke/5)p^{-s}+p^{-2s})^{-1}`, so Euler products are real).  For D=-47, LMFDB **47.1.b.a** (weight 1, level 47, char order 2, dim 2 over Q, coeff field `Q(sqrt5)`, Artin image D5) has
q-expansion `q+(beta-1)q^2-beta q^3+... = q+2cos(2pi/5)q^2+2cos(4pi/5)q^3+...`, `beta=(1+sqrt5)/2`.  The coefficients match the classes of `(2,+-1,6)` and `(3,+-1,4)`: the two embeddings of
the class-group Hecke L-function. **Known/classical.** Hecke weight-1 theta series for class group characters (dihedral Artin reps); LMFDB; analytic class number formula.  Our general `P_K`
formula is proved in round 5 and verified through h=4 (round 6). **What would be new.** (i) Explicit identification for h=5 (and h=7, e.g. D=-71, dim 3 over a real cubic field).  (ii)
**Finite part at s=1:** expansion gives `(w/h)[Res(zeta_K)/zeta(2)(...gamma,log D,zeta'(2)/zeta(2)...)+sum_{chi!=1}L(1,chi)/zeta(2)]`. Kronecker's second limit formula expresses
`sum_{chi!=1}L(1,chi)` as a Fourier transform of `log|eta(z_I)|`/theta values at CM points; comparing gives a concrete log-of-elliptic-unit formula for the finite part of `P_K`.
**Gross–Zagier honesty.** Our conductor-1 characters have infinity type k divisible by 4 (Q(i), weights 5,9,...) or 6 (Q(sqrt-3), weights 7,13,...), so they do not directly give weight-2 CM
forms.  Conductor/ray-class twists could produce type (1,0), but the link is remote (recent arXiv:2612.04472, Dec 2026, uses weight-2 theta of type (1,0)). **First experiment.** For D=-47
compute `L(s,chi_k)` by class-group Euler product to primes 2e5; match coefficients with 47.1.b.a; verify `P_K(2),P_K(3)`; compute finite part and compare with CM eta/theta logs.  **Verdict:
do now for the newform match; worthwhile for finite part; Gross–Zagier dead end now.**

## 4. Twists, arithmetic progressions, sums of two squares (do now/worthwhile)

**Idea.** `Z_psi` is an exact rank-1 multiple Dirichlet series for primitive triples in APs; recent sums-of-two-squares papers study a nearby but different object (support vs multiplicity),
and the gap is exactly where our Euler product lives. **Exact object.** `Z_psi(s)=1/2(L(s,psi)L(s,psi chi_4)/((1+psi(2)2^{-s})L(2s,psi^2))-1)`. For unit class `a mod q`, orthogonality gives
`A(X;q,a)=(1/phi(q))sum_psi psi^{-1}(a)sum_{c<=X}a(c)psi(c)` (with imprimitive/lift adjustments; for `4|q` both principal and the lift of `chi_4` contribute poles, as q=4,8). Perron gives a
main term from s=1 and error governed by zeros of `L(s,psi)L(s,psi chi_4)` at **half scale** `rho/2`; under RH error `O(X^{1/4+eps})`. **Known/current.** Hulse–Kuan–Lowry-Duda–Walker (Math.
Z. 307, 2024, arXiv:2007.14324); Kimmel–Kuperberg, "Consecutive runs of sums of two squares" (arXiv:2306.12855) and "Positive density..." (arXiv:2406.04174; JIMJ 24 (2025) 1995–2046) for
*distinct* sums of two squares in AP; 2025–2026 titles on van der Corput (arXiv:2606.29185), Romanoff (2504.09954), basis of order 2 (2604.20653), trigonometric polynomials (2509.23260),
partitions (2508.17662) — search hits, not read.  These concern support/additive structure, not representation multiplicity. **Honest distinction.** Our `a(c)=2^{omega(c)-1}` weights
triples; admissible c have Dirichlet series `prod_{p=1(4)}(1-p^{-s})^{-1}=(zeta(s)L(s,chi_4))^{1/2}*local`, a square-root branch at s=1 (Landau–Ramanujan, `~K X/sqrt(log X)`), not an
L-function. So nothing transfers automatically to distinct hypotenuses. **What is new.** Exact Euler products and explicit formula for triples in APs: residues by class, half-scaled zero
errors, comparison of `X`-density (triples) with `X/sqrt(log X)` (support). **First experiment.** Derive/check residues for q=8,5,3; plot `A(X;q,a)-main` against `X^{1/4}` and explicit
zeros; compare triple counts vs distinct hypotenuses.  **Verdict: do now (moderate novelty, exact formulas); support additive literature is comparison/ monitoring, not an immediate theorem
source.**

## 5. Primitive Witten zetas for other root systems (A2, G2) (worthwhile)

**Idea.** "Primitive area = Witten B2/zeta(4s)" generalizes: restrict any Witten zeta to primitive dominant weights. **Exact object.** For a rank-2 root system with N=|Phi^+| positive roots,
the Weyl dimension is a degree-N polynomial in shifted coordinates.  For A2 (`N=3`, dim `jk(j+k)/2`) set `Z_{A2,prim}(s)=zeta_{A2}(s)/zeta(3s)` (gcd j,k removed; check local corrections at
2,3); for G2 (`N=6`) `zeta_{G2}(s)/zeta(6s)` with possible lattice local factors.  At even `s=2k`, Witten/Zagier gives `zeta_Phi(2k) in Q*pi^{2kN}`, and `zeta(2kN)` scales identically, so
**primitive Witten values are rational**. **Known/classical.** Witten/Zagier volume formula; Komori–Matsumoto–Tsumura; Romik (arXiv:1503.03776) for SU(3); Nayak–Meher–Rout 2025; Matuzas
2026. **What is new.** A "primitive Witten zeta" definition, poles at `2/h` plus extra pole from `1/zeta(Ns)` at `s=1/N` (and `rho/N`), rational even values for every rank-2 root system; for
A2 explicit new rationals parallel to `Z_Delta(2k)`.  No triangle interpretation for A2/G2 yet, but a clean representation-theoretic statement. **First experiment.** Verify `Z_{A2,prim}(2)`
by direct primitive-pair sum and by `zeta_{A2}(2)/zeta(6)`; check pole at s=1/3 and whether `zeta(2s)` or `zeta(3s)` is the right denominator (weight-lattice primitivity can differ at 2,3
from gcd(j,k)=1). **Verdict: worthwhile, high feasibility; a small paper section.**

## 6. Shintani / prehomogeneous vector spaces (worthwhile, mostly packaging)

**Idea.** Side zetas are height zetas of lattice points on the null cone `a^2+b^2-c^2=0` of the symmetric square, and the area zeta is the Witten/Shintani zeta of the B2 PVS; Shintani theory
supplies functional equations and secondary-term formalism. **Exact object.** Seeds map to `(a,b,c)=(m^2-n^2,2mn,m^2+n^2)` on `a^2+b^2-c^2=0`, a homogeneous orbit of `O(2,1)` with height c;
the Barning group lies in `O(2,1;Z)`. `Delta=product of the four positive roots of B2` is the relative invariant of the B2 PVS, and `A_all` is its Shintani/Witten zeta.  Classical Shintani
zetas of binary quadratic forms (Shintani 1975; Sato–Shintani 1974) and recent convergence/secondary work (arXiv:2405.04153, 2024; arXiv:2503.02381, 2508.08527, 2025 quartic fields;
arXiv:2401.05729, 2024 quadrics) give the general machinery. **Known/classical.** Sato–Shintani PVS theory; Shintani functional equations; Witten zeta as root-system PVS zeta.  Our tree
series are special split/degenerate cases where the Euler product collapses to Dirichlet L-functions. **What would be new.** (i) Check that the Shintani matrix functional equation of the B2
PVS specializes to a functional equation for `Z_Delta` (or `zeta_{B2}`); (ii) identify the light-cone height zeta as a rank-one degenerate Shintani zeta, explaining factorizations from PVS
theory rather than by hand.  Risk: repackaging. **First experiment.** Write the B2 PVS and its dual relative invariant, plug into Shintani's functional equation, test the resulting `s<->?`
relation numerically; check whether the degenerate light-cone integral converges and equals `Z`/`Z_a`/`Z_b`. **Verdict: worthwhile for a conceptual section and possible functional equation;
likely dead end for new arithmetic values beyond Witten rationality.**

## 7. Igusa/Tamagawa/Manin–Peyre reading of `Res Z=1/(2pi)` (worthwhile expository)

**Idea.** `1/(2pi)` should factor as archimedean volume, a Tamagawa/class-number factor `L(1,chi_4)=pi/4`, p=2 density `2/3`, and primitivity `1/zeta(2)=6/pi^2`, i.e. a Peyre/Manin constant
for the conic `x^2+y^2=z^2` with height c. **Exact object.** `Res_{s=1}Z=(1/2)L(1,chi_4)/[(1+2^{-1})zeta(2)] =(1/2)(pi/4)(2/3)(6/pi^2)=1/(2pi)`.  Equivalently, for the norm-one torus
`T=Res^1_{Q(i)/Q}G_m`/conic, the primitive lattice count is an adelic height zeta with local densities: p split `(1-p^{-2})/(1-p^{-1})^2`, p inert 1, p=2 a `(1+2^{-s})^{-1}`-type factor,
archimedean volume 1/2 (wedge modulo units).  Compute the `T(A)/T(Q)` integral/Tamagawa number and match. **Known/classical.** Analytic class number formula; Lehmer's classical count
`X/(2pi)`; Manin's conjecture for the plane conic/P1 with height (circle method); recent 2026 titles revisit leading constants (arXiv:2611.31562 "On the leading constant in Manin's
conjecture", title only in search; arXiv:2612.01550, not read). **What would be new.** A self-contained adelic factorization of `1/(2pi)` and a statement that `1+2^{-s}` is the
primitivity/parity condition at 2; clarifies naive P1 height `max(m^2,n^2)` vs our `m^2+n^2` height.  Expository, not a new number-theoretic identity; do not oversell as a new Manin–Peyre
theorem. **First experiment.** Compute p-adic integrals at p=2, split/inert explicitly, multiply, compare with `1/(2pi)` and with the `SO(2,1)`/torus Tamagawa number/Peyre constant.
**Verdict: worthwhile short expository note; novelty low.**

## 8. Dynamics: tree zeta vs Ruelle/Gauss/Markoff/Apollonian

**Idea.** The tree zeta is a rooted orbit (Eisenstein/constant-term) zeta of an arithmetic lattice; the Gauss-map Ruelle zeta is a conjugacy (geodesic) product governed by Selberg trace
formula, whose Eisenstein part is a zeta quotient but cuspidal part is Maass spectrum; Markoff/Apollonian groups are thin/non-lattice, so no Euler product. **Exact object.** (i) `sum_{w in
orbit}c(w)^{-s}`, `c=m^2+n^2`, a matrix coefficient on `SL_2(Z)`/`O(2,1;Z)`; hence a Dedekind zeta ratio (Theorem 1) or, twisted, a Hecke L-function.  (ii) Gauss Ruelle zeta
`zeta_R(s)=prod_{[gamma]}(1-N(gamma)^{-s})^{-1}` over periodic continued fractions; Selberg zeta of `PSL_2(Z)` has scattering determinant
`phi(s)=sqrt(pi)Gamma(s-1/2)/Gamma(s)*zeta(2s-1)/zeta(2s)`, and zeros from Maass cusp forms (not Dirichlet L-functions). **Known/classical.** Selberg trace formula/Selberg zeta; Ruelle zeta
of Gauss map; Markoff triples and Apollonian packings (Boyd critical exponent `~1.3057`, thin groups).  Kontorovich–Oh (arXiv:1001.0370, Crelle 2012) and Bourgain–Kontorovich
(arXiv:1307.3535) study **thin** orbits of Pythagorean triples by affine sieve; the PDF posted on Hee Oh's site in 2025 is the old 2010/2012 paper, not new.  Our Berggren tree enumerates the
**full** primitive orbit (a finite-index/lattice semigroup), not a thin orbit — an important distinction. **What would be new.** A theorem-shaped note: lattice orbit height zeta factors as
an Eisenstein/constant-term series; Ruelle/Selberg zeta splits into Eisenstein (`zeta(2s-1)/zeta(2s)`) and cuspidal parts, the latter not an L-function; for Markoff/Apollonian the group is
thin/non-congruence, so no Euler-product L-factorization is expected, only transfer-operator/dynamical zeta methods. **First experiment.** Compare first periodic continued-fraction orbits'
`log N(gamma)` with Selberg zeta poles; check the Eisenstein factor contains `zeta(2s-1)/zeta(2s)`; show no Euler product fits first 50 Ruelle coefficients.  **Verdict: useful conceptual
note; genuinely new exact identities here are a dead end.**

## 9. Additive combinatorics of distinct hypotenuses (monitor; mostly dead end)

**Idea.** 2025–2026 sums-of-two-squares work asks about the set `S={n=x^2+y^2}`, gaps, consecutive runs, APs, sumsets; our `Z` is multiplicity-weighted over **primitive** triples, not the
indicator of `S`. **Exact object.** Distinct admissible hypotenuses have all prime factors `=1 mod 4`; Dirichlet series `prod_{p=1(4)}(1-p^{-s})^{-1}=(zeta(s)L(s,chi_4))^{1/2}*local`,
Landau–Ramanujan `~C X/sqrt(log X)`, branch point at s=1; our `Z(s)` has local factor `(1+p^{-s})/(1-p^{-s})` and simple pole residue `1/(2pi)`.  The two differ by a `2^{omega}` weighting,
not a finite Euler-factor correction. **What is current (search).** Kimmel–Kuperberg 2025 consecutive runs in AP; arXiv:2606.29185 van der Corput; 2504.09954 Romanoff; 2604.20653 basis of
order 2; 2509.23260 trigonometric polynomials; 2508.17662 partitions; 2510.25492 cubic polynomials.  All concern support/additive structure, using sieve/circle method. **What could be new.**
Not a direct transfer; one can study distribution of hypotenuses weighted by number of primitive triangle representations, or combine our AP error with additive questions (e.g. count
representations in long APs); needs a bridge between the multiplicity weight and support (moments `sum a(n)^k`; our second moment starts k=2). **First experiment.** Test whether recent
AP/gap statistics have weighted counterparts; compare `sum a(n)^2` (proved) with support counts numerically.  **Verdict: monitoring; direct theorem unlikely with current formulas.**

## 10. Recent-literature scan summary (2025–2026) and formalization targets

**Verified strong pairings.** Nayak–Meher–Rout (arXiv:2509.17873, 2025): `so(5)` reps; main term matches `A_all`, second term should be the `s=1/3` pole; check `K`.  Matuzas
(arXiv:2607.12728, 2609.00290, 2608.16363, 2026): universal leading residue at `2/h`, shifted poles, second pole `q_2=(r-1)/(N-1)=1/3`; validates B2 residues and predicts the primitive
area's second main term.  Au (arXiv:2412.17196, 2024/2025) and Au–Onodera (arXiv:2609.20740, 2026): Witten rank-2 poles and values at 0; possible check for `zeta_{B2}(0)`.  LMFDB API checked
directly: newforms **4.5.b.a** (weight 5 level 4, CM -4), **3.7.b.a** (weight 7 level 3, CM -3), **47.1.b.a** (weight 1 level 47, dim 2, field Q(sqrt5), Artin D5) — exact targets for
directions 2–3.  Kimmel–Kuperberg (arXiv:2406.04174; JIMJ 2025): support sums of two squares in AP; comparison only. **Weaker/remote.** Shintani quartic secondary-term papers
(arXiv:2503.02381, 2508.08527) give methodology, not our polynomial; recent Manin leading-constant titles (arXiv:2611.31562, 2612.01550; titles only) are background for direction 7; Hee Oh's
2025-posted "Almost prime Pythagorean triples in thin orbits" is the old 2010/2012 Kontorovich–Oh paper (thin orbits, not our full tree); 2025–2026 sums-of-two-squares additive papers
concern support. **Formalization (gln/Lean) targets.** (a) Identify `Theta_4=4f_{4.5.b.a}` and `Theta_6` with gln's modular/Hecke API (gln has `InfinityType`, `IsHeckeCharacter`, `LSeries`,
`Modular/Forms/Hecke`; it lacks concrete Q(i), theta series, class-group character evaluation).  (b) Formalize `P_K` for D=-47 and the weight-1 form `47.1.b.a` as a test of
`OfRayCharacter`/class groups.  (c) Formalize the B2 identity and rational values `1/34, 1437/1859138`; Witten zeta and root-system data may need adding.  Weeks-to-months targets after
Q(i)/theta infrastructure.

## Bottom line

Hottest genuine pairings: **(i) area/Witten B2 with the 2025 `so(5)` representation-count paper and 2026 Witten-pole papers** (forces a new second main term and quarter-scaled zeros for the
primitive area count, plus a check of their `K`), and **(ii) angle twist as explicit CM newforms** (4.5.b.a, 3.7.b.a), with **h=5 class group as weight-1 newform 47.1.b.a** close third.
Shintani/PVS, Igusa/Tamagawa, and dynamics are valuable conceptual/expository frameworks but unlikely to produce new exact identities beyond those already found; distinct-hypotenuse additive
combinatorics and Gross–Zagier need new bridges.

---

## Sources checked

Local: all files at top; `experiments/output_round6_h4.txt`.
Web verified by fetch/API: arXiv:2509.17873 (read HTML; Theorem 1.1, Prop. 2.4);
arXiv:2607.12728, 2609.00290, 2608.16363, 2609.20740 (abstracts/HTML); LMFDB API records `mf_newforms` labels `4.5.b.a`, `3.7.b.a`, `47.1.b.a` (q-exp, CM, character, field, Artin image).
Sequences checked (year): arXiv:1111.0572; 2405.04153; 2401.05729; 2503.02381; 2508.08527; 2306.12855; 2406.04174; 1001.0370; 1307.3535. Titles/abstracts only in search (not read):
arXiv:2412.17196, 1503.03776, 2606.29185, 2504.09954, 2604.20653, 2509.23260, 2508.17662, 2510.25492, 2611.31562, 2612.01550, 2612.04472.  Classical: Berggren/Barning/Hall, Lehmer,
Lambek–Moser, Witten 1991, Zagier 1994, Komori–Matsumoto–Tsumura, Sato–Shintani 1974, Shintani 1975, Selberg theory, Manin/Peyre, Hecke theta series.  No reference above is invented; items
not fetched are flagged.
