# All Three Sides

### Every side of a Pythagorean triangle hides a classical zeta function — and the class group climbs to three

*a research report in the style of a Scientific American feature (fourth in the series,
after "The Pythagorean Tree's Hidden Zeta Function", "The Forest Next Door", and
"Half-Scaled Zeros")*

---

In the first report of this series we found that the hypotenuse of the Berggren tree —
the ternary tree that grows every primitive right triangle from 3–4–5 — carries a
hidden zeta function, and that it is really the Dedekind zeta function of the Gaussian
integers in disguise:

```
Z_c(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1+2^{−s})·ζ(2s)) − 1 ).
```

We ended by saying the two *legs* of the triangles were the exceptions: they are not
norms of multiplicative objects, they should not factor, they would remain the
unexplained part. That was wrong. This installment reports the correction, a complete
dictionary for all three sides, and the next rung on the class-number ladder.

## The odd leg is a product

Let the seed be `(m, n)`, with `m > n > 0`, coprime, and `m+n` odd. The odd leg is

```
a = m² − n² = (m − n)(m + n).
```

Both factors are odd; write `u = m − n`, `v = m + n`. Then `1 ≤ u < v`, `u` and `v`
odd, `gcd(u,v) = 1` — and conversely every such pair `(u,v)` gives back a seed. So the
odd leg is just the product `uv` of two independent primitive odd integers. That is a
gift: sums over products factor. The total ordered sum

```
S(s) = Σ_{u,v odd, gcd=1} (uv)^{−s}
```

equals `1 + 2·Z_a(s)`, since only the pair `(1,1)` lies on the diagonal `u=v`. Möbius
inversion gives

```
S(s) = (Σ_{d odd} μ(d)d^{−2s}) · (Σ_{u odd} u^{−s})²
     = (1−2^{−s})² ζ(s)² / ((1−2^{−2s}) ζ(2s))
     = ((1−2^{−s})/(1+2^{−s})) · ζ(s)²/ζ(2s)).
```

Hence

```
Z_a(s) = ½ · ( (1−2^{−s})/(1+2^{−s}) · ζ(s)²/ζ(2s) − 1 ).
```

## The even leg too

The even leg is `b = 2mn`. In the original seed variables it is already a product —
`2 · m · n` — and the sum over seeds is a sum over coprime pairs with opposite parity.
The same Möbius inversion yields

```
Z_b(s) = 2^{−2s} · ζ(s)² / ((1+2^{−s}) · ζ(2s)).
```

Both formulas were checked numerically against direct sums over seeds at `s = 2` and
`s = 3` (agreement limited only by truncation: `8.6×10⁻⁸` and `2.5×10⁻⁸` at `s = 3`).

Both leg zetas have a **double pole** at `s = 1` (not a simple one), with leading
coefficient

```
(s−1)² Z_a(s) → 1/π²,     (s−1)² Z_b(s) → 1/π².
```

Also both inherit the same pole structure from the denominator `ζ(2s)`: their poles
include the **half-scaled zeros** `ρ/2` of ζ, just like the hypotenuse. All three sides
of the triangle hear the same Riemann zeros at half speed.

## Why it had to be so: three quadratic forms

Look at the three sides as binary quadratic forms in the seed `(m,n)`:

| side | form | type |
|---|---|---|
| hypotenuse | `c = m² + n²` | positive definite — the norm of `ℚ(i)` |
| odd leg | `a = m² − n²` | split — `(m−n)(m+n)` |
| even leg | `b = 2mn` | split — `2·m·n` |

The verdict is structural. Zeta functions of **anisotropic** binary quadratic forms are
Dedekind zeta functions of quadratic fields (here `ζ(s)L(s,χ₄)`); zeta functions of
**split** forms are products of ordinary zeta functions (here `ζ(s)²/ζ(2s)`). This is
the classical dichotomy behind the theory of prehomogeneous vector spaces and the
analytic theory of binary forms. A Pythagorean triangle contains one anisotropic form
and two split forms — one of each kind of Dirichlet series.

What is left that does *not* collapse? The **angle**. The ratio `a/b`, or `cos θ`, is
not a function of a single quadratic form; twisting the count by `e^{ikθ}` produces the
Hecke *L*-functions of `ℚ(i)` with infinity type `k` (the first report). The complete
analytic content of the triangle is now:

1. three side-zeta functions — explicit quotients of `ζ`, `L(·,χ₄)`, `ζ(2s)`;
2. the angle observes — Hecke *L*-functions of `ℚ(i)`.

## The class group climbs to three

Meanwhile, the other strand — the primitive-element zeta `P_K(s)` of imaginary
quadratic fields — has been climbing the class-number ladder.

- **Class number 1.** For the nine Heegner fields, `P_K(s) = w_K ζ_K(s)/ζ(2s)`.
- **Class number 2.** We verified for `D = −20, −15, −24` that
  `P_K(s) = [ζ_K(s) + L(s,χ_{d₁})L(s,χ_{d₂})]/ζ(2s)`, the second term being the genus
  character, which factors into two ordinary Dirichlet L-functions.
- **Class number 3.** Now the last rung: `K = ℚ(√−23)`, where the class group is the
  cyclic group `C₃`.

For `D = −23` the ring of integers is `ℤ[η]`, `η = (1+√−23)/2`, with norm
`N(a + bη) = a² + ab + 6b²`. The reduced binary quadratic forms of discriminant −23 are
just three:

```
[1, 1, 6]   (principal),   [2, 1, 3] = g,   [2, −1, 3] = g².
```

The class group is `C₃`. Its three characters are the trivial one and a pair `χ, χ̄` of
order 3. The corresponding Hecke *L*-function `L(s,χ)` has an Euler product whose local
factors at split primes are determined by *which of the three reduced forms represents
the prime* — computed algorithmically by Gauss reduction of the binary form `[p,b,c]`.
Concretely: for a split prime `p`, reduce the form to one of the three, read off
`e ∈ {0,1,2}`, assign `χ(𝔭) = ω^e` with `ω = e^{2πi/3}`; the local factor
`[(1−ω^e p^{−s})(1−ω^{−e} p^{−s})]^{−1}` is real, so `L(s,χ) = L(s,χ̄)`.

The character-sum formula for the primitive-element zeta then predicts

```
P_{−23}(s) = (2/3) · ( ζ_K(s) + 2 L(s,χ) ) / ζ(2s).
```

We computed both sides. At `s = 2`: direct box sum `2.25304952674`, formula
`2.25305377852` (difference `4.3×10⁻⁶`, the box tail). At `s = 3`: `2.03029009272`
versus `2.03029009273` — agreement to eleven decimal places.

Unlike the genus characters of the class-number-two cases, this `L(s,χ)` is **not** a
product of Dirichlet L-functions: it is a genuine Hecke *L*-function of a
complex-multiplication field, the first 'new' L-function in the family. The class
number `h = 3` enters the formula through the factor `w/h = 2/3` and the extra term
`2L(s,χ)`, not through the residue — which remains `12/(π√23)` for all `h`, as
established last time.

## What the ladder says

For the primitive-element zeta of an imaginary quadratic field, the picture is now:

```
P_K(s) = (w_K / (h_K · ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ),
```

verified for `h = 1, 2, 3`. The class number is *not* visible in the leading asymptotic
term — it hides in the finite character values `L_K(1,χ)`. As `h` grows, the zeta
function resolves into more and more Hecke characters: the class group is the symmetry
group that the primitive-element zeta decomposes into.

This is where the two threads of the research — trees and class groups — meet the
Langlands program. Class-group characters are exactly the finite-order Hecke characters
of `K`. gln has the machinery: `HeckeCharacter`, `IsHeckeCharacter`, `normCoeff`,
`LSeries`, `hecke_functional_equation`, `ClassGroup`, `classNumber`,
`exists_pow_classNumber_eq_span`. What it lacks is the analytic class number formula
and the concrete quadratic-field instances (no `ℤ[i]` or `ℤ[ω]`, no Gauss reduction
of binary forms). Each missing piece is small, concrete, and now has a worked example
to aim at.

## What next

- **Class number 4.** The next rung: `D = −14` or `D = −56`, class group `C₄` or
  `C₂×C₂`; the character sum gets an order-4 character. Predict, then verify.
- **A proof of the character decomposition.** We have numerical evidence for
  `h = 1, 2, 3`; a general proof uses the orthogonality of characters of the class group
  and should be short, but has not been written out here.
- **The theta-series dictionary.** The three side zetas are the coefficients of theta
  series: `θ_{ℤ²}` (weight 1, level 4) for the hypotenuse; the split forms give
  Eisenstein-type series built from `ζ(s)²/ζ(2s)`. gln's `Modular/Forms` has Hecke
  operators (`heckeCoeff`) and level-one expansions — a level-4 theta file is an
  inviting target.
- **Prehomogeneous vector spaces.** The three forms `(m²+n², m²−n², 2mn)` are the three
  invariant coordinates of the adjoint representation of `SL₂` (trace-free symmetric
  2×2 matrices), i.e. the cone `z² = x² + y²`. The split/anisotropic dichotomy is the
  zeta theory of this space: the analytic dictionary for a Pythagorean triangle is a
  baby case of a general theory (Shintani, Igusa, Sato).
- **Formalize.** Everything in this series is within reach of a `berggren-zeta` project:
  Mathlib supplies ζ, Dirichlet L-functions, the Dirichlet character framework, and
  Dedekind zeta for number fields; gln supplies Hecke L-functions with infinity types,
  class groups, and the functional equation machinery. A complete `PythagoreanTriangle`
  file could formalize the three side-zeta closed forms and the class-number-one case
  in a page or two of Lean, and the twists are ready to follow.

## Coda

We began with a tree that generates 3–4–5. It turns out that a Pythagorean triangle is
a tiny museum of arithmetic: its hypotenuse is the norm of a Gaussian integer, its
legs are the two ways a quadratic form can split, its angles are Hecke characters, its
Euler products are Dedekind and Riemann zetas, its poles are Riemann zeros at half
scale, its counting errors listen to the zeros, its class group hides in the finite
terms, and the two extremal lattices of the plane — the square and the hexagon — are
the two rings where everything is computable.

A right triangle has three sides. It seemed for a while that only one of them had a
zeta function. All three do.

---

*Fourth in the series. Numerical evidence: `../experiments/pythagorean_zeta_round4.py`,
`output_round4.txt`. Results and caveats: `../results/all-sides-and-class-number-three.md`.
The identities are hand derivations and verified numerically, not yet formal proofs.*
