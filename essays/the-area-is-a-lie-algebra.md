# The Area Is a Lie Algebra

### A triangle's area hides a Witten zeta function of the exceptional perk of the plane — and the class-number character sum finally gets its proof

*a research report in the style of a Scientific American feature (fifth in the series:
"The Pythagorean Tree's Hidden Zeta Function", "The Forest Next Door", "Half-Scaled
Zeros", "All Three Sides")*

---

The first four installments of this series solved the zeta functions attached to the
sides of a Pythagorean triangle: the hypotenuse gave the Dedekind zeta function of the
Gaussian integers; the two legs collapsed to quotients of `ζ(s)²`; angles gave Hecke
L-functions; the zeros of ζ appeared at half scale in all of them. One quantity was
left conspicuously out of the story.

**The area.**

For a primitive Pythagorean triangle with seed `(m,n)` — the standard parameter `m > n
> 0`, coprime, `m+n` odd — the area is

```
Δ = mn(m² − n²) = mn(m − n)(m + n).
```

Four linear factors. And a famous fact: the numbers that occur as areas of primitive
Pythagorean triangles are precisely (twice) the *congruent numbers*, the subject of
one of the oldest open problems in number theory, tied to rational points on the
elliptic curve `y² = x³ − n²x`. Counting primitive triangles with area ≤ `X` is a
classical problem (Lambek–Moser; more recently Müller–Nowak, Zhai and others): the
count grows like `c √X`.

What is the Dirichlet series

```
Z_Δ(s) = Σ_{seeds} Δ^{-s} ?
```

Nobody had identified it as anything familiar. Now we know: **it is a Witten zeta
function of the Lie algebra so(5), of root-system type B₂**, divided by `ζ(4s)` and a
2-adic factor.

## The dictionary of four linear forms

Set `d = m − n`. Then the area is

```
Δ = d · n · (d + n) · (2n + d).
```

Those four factors are exactly the four positive roots of the root system B₂ (the root
system of so(5), the orthogonal Lie algebra in five dimensions), evaluated at the
weight/coordinate vector `(d, n)`:

```
e₁ − e₂,   e₂,   e₁,   e₁ + e₂      ←→      d,   n,   d + n,   2n + d.
```

The sum of the reciprocal `s`-th powers of products of positive roots, over integer
values, is called a Witten zeta function. Witten introduced these functions in 1991
to express volumes of moduli spaces; for B₂,

```
ζ_{B₂}(s) = 6^s Σ_{m,n≥1} [m n (m+n)(m+2n)]^{-s}.
```

Our seed conditions are `d` odd, `n` any positive integer, `gcd(d,n)=1`. Two clean
steps convert the primitive sum into the full Witten sum:
1. Möbius inversion on `gcd(d,n)` gives a factor `1/((1−2^{-4s}) ζ(4s))`;
2. splitting `d` odd/even turns the odd sum into `(1−2^{-2s})` times the full `A_all`
   (an even `d = 2e` scales each of the four factors by 2, i.e. the term by `2^{-2s}`).

The factors combine to

```
Z_Δ(s) = ζ_{B₂}(s) / ( 6^s · (1 + 2^{-2s}) · ζ(4s) ).
```

We verified this directly against seed sums at `s = 2` and `s = 3`.

## A theorem of Witten makes the values rational

Here is where the Lie theory pays off. Witten's volume formula (proved by Zagier and
others) says that for a simple Lie algebra with `N` positive roots,

```
ζ_W(2k) ∈ ℚ · π^{2kN}     for all k ≥ 1.
```

For B₂, `N = 4`, so `ζ_{B₂}(2k) ∈ ℚ · π^{8k}`. And `ζ(8k) ∈ ℚ · π^{8k}` as well. The
factors `6^s` and `1+2^{-2s}` are rational at integer `s`. Therefore:

> **Every even value `Z_Δ(2k)` is a rational number.**

This is a strange and beautiful prediction: an infinite series over Pythagorean
triangles with area weights, summing to rational numbers. We computed the first
three by direct summation and rational reconstruction:

```
Z_Δ(2) = 1/34
Z_Δ(4) = 1437 / 1859138
Z_Δ(6) = 20757175 / 968383680827
```

(agreeing with the direct sums to 16, 27 and 44 digits). Equivalently
`ζ_{B₂}(2) = π^8/8400`.

## The counting constant falls out too

The area-counting asymptotics is where the series meets the classical literature. Our
identity puts the abscissa of convergence at `s = 1/2` (the Witten B₂ abscissa), with
residue computed from Witten's formula:

```
Res_{s=1/2} ζ_{B₂} = Γ(1/4)² / (8 √(2π))  (known),
⟹  Res_{s=1/2} Z_Δ = Γ(1/4)² / (2 π² √(2π)).
```

Perron's formula then gives

```
#{primitive triangles with area ≤ X} ~ [ Γ(1/4)² / (√2 π^{5/2}) ] · √X.
```

The constant is `≈ 0.53134`, exactly the **Lambek–Moser constant** known since 1962.
Our numerical count: 155 at `X=10⁵` (0.490√X), 501 at `10⁶` (0.501), 1618 at `10⁷`
(0.512), 5173 at `10⁸` (0.517) — approaching the predicted value. The Witten-zeta
route recovers the classical constant in a few lines, and in addition gives the full
meromorphic continuation and the rational special values.

## The perimeter refuses

Every side collapsed. The area falls to a Lie algebra. What about the perimeter,

```
p = a + b + c = 2m(m+n) ?
```

Put `u = m`, `v = m+n`. Then `1 ≤ u < v`, `v` is odd, `gcd(u,v) = 1`, and
`Z_per(s) = 2^{-s} Σ_{u<v, v odd, gcd=1} (uv)^{-s}`. The ordering `u < v` and the
asymmetry of the parity condition break the symmetry that made the leg zetas collapse.
Splitting into even/odd `u`, one gets

```
Z_per(s) = 2^{-s−1} ( F(s) + F_oo(s) + D(s) ),
```

where `F, F_oo` are explicit `ζ(s)²/ζ(2s)` combinations, but `D(s)` is an *alternating
Euler double sum* (a multiple-zeta-value-type object, not an Euler product). No
root-system Witten identity is expected. So the perimeter is, so far, the first
geometric invariant of the primitive Pythagorean triangle whose zeta function is not
an L-function of a classical kind. (It is, of course, a very inviting next target.)

## Meanwhile, the class-group theorem gets a proof

Parallel to the area adventure, the earlier empirical discoveries about class numbers
were upgraded from verified formulas to a theorem.

For any imaginary quadratic field `K` with class group `Cl(K)` (size `h_K`), units `w_K`
and discriminant `D_K`, the primitive-element zeta satisfies (proved this round):

```
P_K(s) = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ).
```

The proof is now complete and elementary:
1. elements with `w_K` units per principal ideal: `P_K = w_K Σ_{prim ideal} N^{-s}`;
2. character orthogonality `1_{princ} = (1/h) Σ_χ χ`: `P_K = (w/h) Σ_χ S_χ`;
3. the Euler product of `S_χ`: at a split prime the primitive local factor is
   `(1−p^{-2s})/[(1−χ(𝔭)p^{-s})(1−χ(𝔭̄)p^{-s})]`; at an inert prime it is `1`; at a
   ramified prime `χ(𝔭)=±1` (because `𝔭²=(p)` is principal) and the factor is
   `1+χ(𝔭)p^{-s}` — in all three cases `(1−p^{-2s})` times the Hecke-Euler factor;
4. therefore `S_χ = L_K(s,χ)/ζ(2s)`. ∎

The residue `12/(π√D)` being independent of `h` is now a one-line corollary. The
class-number ladder (h = 1, 2, 3 verified for explicit fields) is no longer a
conjecture.

## What remains open

- **Second moment.** The Dirichlet series of `a(n)²` should give
  `Σ_{n≤X} a(n)² ~ (H(1)/4) X log X` by Selberg–Delange, with an Euler-product
  constant `H(1) ≈ 0.0857`; numerics at `X = 2·10⁶` are consistent with the `X log X`
  exponent but the constant is converging slowly. A rigorous proof and value would be
  a nice companion theorem.
- **Perimeter.** Find the analytic structure of the alternating double sum `D(s)`, or
  prove it has a natural boundary.
- **Other invariants.** Which other polynomial invariants of the seed give a
  root-system Witten zeta? The area gave B₂. What about `abc = Δ·c`, moments `c^k Δ^l`,
  or the areas of the Eisensteinian forest?
- **Congruent numbers.** The area zeta doesn't solve the congruent number problem
  (the coefficients count triangles with each area; squarefree parts are a subtle
  twist), but the Witten identity gives it a clean analytic home.
- **Formalization.** The general proof in §3 of the results doc is within reach of
  Mathlib/gln (finite abelian character theory + ideals); the Witten B₂ zeta would be
  a new formalization target (root systems, positive roots, the `so(5)` lattice).

---

The Pythagorean triangle continues to surprise. Its three sides gave the Dedekind
zeta of the Gaussian integers and the square of the Riemann zeta; its angles gave
Hecke characters and the Langlands program; its errors gave half-scaled Riemann
zeros; and now its **area** turns out to be a window onto the Lie algebra so(5), the
root system B₂, and Witten's volume formula, with rational numbers `1/34`,
`1437/1859138`, … falling out of counting triangles.

One begins to wonder what the *perimeter* is hiding — that it refuses to be a zeta
function of a known kind only makes it more interesting.

---

*Fifth in the series. Numerical evidence: `../experiments/pythagorean_zeta_round5.py`,
`output_round5.txt`. Results and caveats: `../results/area-witten-and-general-proof.md`.
The identities are hand derivations + numerical verification; the Witten volume formula
is cited from the literature.*
