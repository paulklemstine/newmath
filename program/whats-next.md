# What's next — and does any of this help with factoring or crypto?

*Written 2026-12-29 after round 4.*

---

## 1. The honest answer on factoring and "crypto hacking"

**Short answer: no direct help, by our own theorems.**

- The factoring question was settled negatively in brief 06 and round 1 of the results:
  - the catalog's own barrier suite (`polyWitness_eq_gcd_const`,
    `tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`,
    `node_ratio_identity`, `word_recovers_factorization`) shows a Berggren-tree search
    is Fermat's method in disguise (`Θ(√N)`), and polynomial invariants of N are
    information-free;
  - `openai/math`'s 382 families and `anthropics/crypto-notes`'s 224 notes contain no
    integer-factoring complexity result;
  - the 3SUM-hardness route is vacuous (3SUM refuted by the paper formal-math formalizes).
- The new analytic identities in this workspace (`Z`, `Z_a`, `Z_b`, `P_K`, Hecke twists)
  are statements about Dirichlet series and Dedekind/Hecke L-functions. They do not
  produce factors, do not compute discrete logs, and do not distinguish a semiprime from
  product structure faster than known methods. Any claim otherwise would be false.
- "Crypto hacking" in the sense of breaking RSA/ECC/hashes/lattice schemes: nothing here
  does that. The identities are quiet analytic number theory; they say nothing about
  computational hardness of the cryptographic primitives.

### Where the results *do* touch applied/crypto-adjacent topics

1. **Berggren PRNG-fingerprinting thread in the catalog.**
   `Pythagorean/PRNGBerggren*.lean` (Fingerprint / Classifier / Coverage / Rate /
   SeedCode) prove that every primitive triple is a Berggren orbit, that a readout
   satisfies an order-3 linear recurrence, and give a branch-dependent seed-rate
   dichotomy. Our analytic results add a *statistical* layer:
   - the twist formula
     `Z_ψ(s) = ½(L(s,ψ)L(s,ψχ₄)/((1+ψ(2)2^{−s})L(2s,ψ²)) − 1)` gives exact Dirichlet
     series of hypotenuses in arithmetic progressions, hence **exact biases / rates of
     equidistribution** of generated streams (e.g. every admissible hypotenuse is `≡1
     mod 4`; for other classes the twisted series is finite at `s=1` → power-saving
     cancellation). This is a quantitative audit statement for PRNG/heuristic streams
     built on Pythagorean data — not an attack.
   - the leg formulas give the same for `a`, `b`; the Hecke twists give angle
     distribution.
2. **Lattice-based crypto formalizations.** The rank-2 covering-radius library
   (`results/rank2-lattice-covering.md`: `covRad = ac(a−b+c)/(4ac−b²)`, `deepHole`,
   `λ₁/3 ≤ μ`, equality cases, enumerator) is a small, self-contained lemma library for
   `formal-math/lattices` / lattice-crypto proofs (QWORM, GapSVP/BDD reductions). It
   helps *formalization* of lattice cryptography, not cryptanalysis.
3. **Sums-of-two-squares and factoring.** The classical relation between a
   representation `N | a²+b²` and a factor (`gcd(a±ib,N)` in ℤ[i]) is real; our tree
   enumerates exactly those representations (`m²+n²=c`). But finding a *useful*
   representation/collision is the hard part — which is precisely what the
   collision-factoring barriers formalize (`rsum_needs_both_barriers`,
   `reveal_le_span`, `scheme_space_lower_bound`). The closed form does not change that:
   it is an identity about the whole multiset, not an algorithm to locate a member.

**Bottom line:** use these results to understand number theory, to build formalization
infrastructure, and to audit statistical claims about Pythagorean-generated data.
Do not expect them to break factoring or cryptography.

---

## 2. Next mathematics (ranked by ready-to-finish value)

1. **Prove the class-group character decomposition for all imaginary quadratic K.**
   State:
   `P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ ∈ Cl(K)^∨} L_K(s,χ)`.
   Verified for h = 1, 2, 3 (D = −4, −8, −3, −7; −20, −15, −24; −23). The proof is
   character orthogonality on the class group plus the Euler product over prime ideals;
   write it carefully, then extend the numerics to h = 4 (D = −14, −39, −55, −56; class
   groups C₄ / C₂×C₂; characters of order 4 or mixed). This is a publishable short note.

2. **From character sums to equidistribution of Pythagorean angles and residues.**
   The twist formulas give `Z_ψ(s)` finite at s = 1 for non-principal ψ, and the Hecke
   twists give `Σ_w cos(kθ(w)) c(w)^{-s}` finite at s = 1 for k ≥ 4. Tauberian/Abelian
   arguments then yield quantitative equidistribution of angles and hypotenuse residues
   in arithmetic progressions. The zero-free regions in gln (`entireZeta_ne_zero`) and
   openai/math 003 can feed explicit error terms. Concrete, formalizable.

3. **Zeta functions for other geometric invariants — where the bubble bursts.**
   Perimeter `p = a+b+c = 2m(m+n)` is still a product of linear forms but with an
   *asymmetric ordering* constraint `m>n`; unlike the legs, pairing `(u,v) ↔ (v,u)` does
   not preserve the domain, so no simple ζ(s)² closed form is expected. Area
   `= mn(m−n)(m+n)` is a product of four linear forms. Problem: classify which polynomial
   invariants of the seed give closed-form Dirichlet series; find the first genuinely
   non-collapsing one and study its natural boundary/singularity. (Candidate early
   experiments: area, perimeter, `a+b`, `a+c`.)

4. **Complete the analytic picture of `Z` and the zeros.**
   - Write the explicit formula rigorously (Perron + contour shift; handle multiple
     zeros, cancellations, the Re=0 poles).
   - Using the classical zero-free region for ζ, get an unconditional error term for
     `A(X) − X/(2π)`.
   - Formalize the equivalences: RH ⟺ the non-trivial poles of `Z` lie on Re = 1/4
     (modulo cancellations); `RiemannHypothesis F` already exists in gln.
   - Numerical project: test the error-oscillation frequencies against the first zeros
     of ζ (half ordinates) using larger X and more zeros.

5. **Modular forms / theta series files.**
   - The theta series of ℤ[i] (weight 1, level 4) and of ℤ[ω] (weight 1, level 3) are
     the `q`-series behind the hypotenuse/hexagonal zetas; the primitive part is obtained
     by the ζ(2s) removal.
   - Angle twists `cos(kθ)` belong to theta series with harmonic polynomials (weight
     k+1); gln's `ForMathlib/Modular` has Hecke operators (`heckeCoeff`,
     `hasSum_heckeCoeff`) and level-one expansions. A level-3/4 theta file would connect
     the tree zetas to Hecke eigenforms inside Lean.
   - Leg zetas correspond to Eisenstein/Rankin–Selberg-type series (`ζ(s)²/ζ(2s)`);
     compare with `AutomorphicForms/.../RankinSelbergPairs`.

6. **Prehomogeneous vector spaces (Shintani zetas).**
   The three side forms `(m²+n², m²−n², 2mn)` are the invariant coordinates of the
   adjoint representation of SL₂ (trace-free symmetric 2×2 matrices, cone z²=x²+y²).
   Put the explicit side-zeta dictionary in that framework; look for the Shintani zeta
   of this prehomogeneous vector space and whether it reproduces our formulas.

7. **Height zeta / Manin–Peyre.** Interpret `Z` as the height zeta function of primitive
   rational points on the conic; compute the Tamagawa/Manin constant `1/(2π)` explicitly.
   Nice worked example for arithmetic geometry.

8. **Tree comparisons: Markoff, Apollonian, general Berggren families.**
   The Berggren zeta collapses because the norm form of a class-number-one ring is at
   the bottom. What happens for tree enumerations of Markoff triples (no UFD:
   asymptotics of Markoff numbers is a difficult open problem), Apollonian circle
   packings, or Eisensteinian forests (our closed form exists!)? Classify "which height
   zeta functions of enumerating trees are L-functions".

9. **The two extremal lattices.** Square and hexagonal are the equality cases of
   `covRad_eq_third_iff` and the two rings whose norm zetas we computed. Is there a
   general theorem linking lattice extremality (packing/covering/energy optimality) to
   zeta-function closed forms? A speculative but motivating conjecture.

10. **gln contributions (formalization).**
    - analytic class number formula instances for imaginary quadratic fields
      (`dedekindZeta_residue = 2πh/(w√D)`),
    - class group characters as `IsHeckeCharacter ⊤ (fun _ => 1)` and the genus
      character factorisation `L_K(s,χ∘N) = L(s,χ)L(s,χχ_D)`,
    - theta series of ℤ[i]/ℤ[ω], concrete `NumberField` instances for ℚ(√−d),
    - Gauss reduction of binary quadratic forms (needed for the h=3 experiment; could be
      a new Mathlib file).

---

## 3. Formalization roadmap (order matters)

1. **`berggren-zeta` Palomar project** (small): hypotenuse + legs closed forms,
   asymptotics, twisted formulas. Port the six sorry-free catalog files to the
   gln/openai pin (v4.34.1, Mathlib `d13f23b7`). Three lemmas each from `results/`.
2. **`rosetta-barrier` project** (from brief 05): the collision factoring barrier in
   three languages; one abstract `BarrierModel`.
3. **`lattice-rank2` project** (brief 04): the rank-2 covering radius library.
4. **`gln` additions**: Hecke/class-group character examples, class number formula.

## 4. Applied/subfield things worth doing with the catalog

- **Audit the Berggren PRNG thread** with the twist formulas: produce an exact
  "bias table" for hypotenuses in APs modulo small q (e.g. mod 5, 8, 12), and compare
  with empirical stream statistics — a paper/section in the style of a statistical
  cryptanalysis note (*not* an attack).
- **Randomness of angle-generating schemes:** angles of primitive Gaussian integers are
  equidistributed; the rate can be bounded via Hecke L nonvanishing. Useful for any
  algorithm generating cryptographic-looking random points from Pythagorean trees.

## 5. Long shots (honest: speculative)

- link `P_K` residue `12/(π√D)` at class number 1/2/3 to **Heegner–Stark** and prove
  a computer-checked class-number classification;
- use the **half-scaled zeros** to build a formal equivalent formulation of RH useful
  in `gln` (statement-level only);
- find an **arithmetic application** of the exact rank-2 covering formula to lattice
  reduction bounds.
