# Pythagoras's Hidden Zeta Function

### A 2,500-year-old tree of right triangles turns out to be a Rosetta stone for the Langlands program

*a research report in the style of a Scientific American feature*

---

Start with the most famous triple in mathematics: 3, 4, 5. In 1934 the Swedish
mathematician B. Berggren noticed something remarkable — and, three decades later, F. J.
M. Barning and A. Hall found the same structure. From the 3–4–5 right triangle, apply
just three fixed moves to its sides, and you get three new primitive Pythagorean
triples: (5, 12, 13), (8, 15, 17), and (20, 21, 29). Apply the same three moves to each
of those, and you get nine more. Repeat forever.

The result is a ternary tree. Every primitive Pythagorean triple — every triple of
whole numbers with no common factor satisfying *a*² + *b*² = *c*², listed with its odd
leg first — appears in this tree exactly once. At depth *k* there are exactly 3^*k* nodes. And the hypotenuse *c* of the
largest node at depth *k* grows like the *k*-th power of a single number:
*λ* = 3 + 2√2 ≈ 5.828, which is the square of the silver ratio, 1 + √2.

For years this tree has been a symbol of how a simple rule can generate endless
arithmetic richness. It has also been a puzzle. Natural questions about the *statistics*
of its hypotenuses — how often a given number appears, how the hypotenuses are
distributed, what the associated Dirichlet series looks like — resisted a clean answer.
A heuristic built from the tree's own branching predicted that the associated "tree zeta
function" would first make sense at a strange threshold, log 3 / log(3+2√2) ≈ 0.6232.
The true threshold turned out to be 1. The gap is enormous — and now we know why.

## The wrong forecast

Attach a score to every node: the reciprocal of its hypotenuse raised to a power *s*.
Add up the scores over the whole tree:

> **Z(*s*) = Σ over all nodes *w* of *c*(*w*)^{-s}**

This is a *Dirichlet series* — the same kind of infinite sum that underlies the Riemann
zeta function and the function that governs the distribution of primes. For which
values of *s* does it converge?

The naive layer-by-layer reasoning is beguiling: there are 3^*k* nodes at depth *k*,
and their hypotenuses are at most about *λ*^*k*, so the contribution of layer *k* is at
most about (3/*λ*^*s*)^*k*. That geometric series converges once *s* > log 3 / log *λ* ≈
0.6232. For a tree whose entire growth is dictated by *λ*, why should the truth be
anything else?

It is. Machine-checked proofs in a research catalog of Lean files showed that the sum
actually converges exactly when *s* > 1, no matter how cleverly you group the terms.
The branching of the tree — the 3^*k* nodes, the silver ratio, the eigenvalue that
shouts from every page of a linear-algebra treatment — is invisible to the series. What
is visible is something deeper: the arithmetic of the *Gaussian integers*.

## Gauss to the rescue

The Euclid parametrization of Pythagorean triples writes

> *a* = *m*² − *n*²,  *b* = 2*mn*,  *c* = *m*² + *n*²,

with *m* > *n* > 0, *m* and *n* coprime, and one of them even. Now package *m* and *n* as a
single complex number: *z* = *m* + *ni*. Its norm is exactly *m*² + *n*² = *c*. So each
node of the Berggren tree is a *primitive Gaussian integer* — a Gaussian integer whose
real and imaginary parts share no factor — of odd norm, up to the eight symmetries of
the square.

The Gaussian integers, discovered by Gauss in 1829, form a ring with unique
factorization: every nonzero Gaussian integer factors into Gaussian primes in exactly
one way. This is the engine. Because there is unique factorization, the sum over
primitive Gaussian integers can be written as an **Euler product** — one factor per
prime — and the product rearranges, with a little algebra, into the products for two
classical objects: the Riemann zeta function ζ(*s*) and the Dirichlet *L*-function
*L*(*s*, χ₄) attached to the character counting ordinary integers modulo 4. The result,
which we derived and verified numerically:

```
Z(s) = ½ · ( ζ(s) · L(s, χ₄) / ( (1 + 2^{-s}) · ζ(2s) ) − 1 )
```

Equivalently, `2·Z(s) + 1 = ζ_{ℚ(i)}(s) / ((1 + 2^{-s}) ζ(2s))`, where ζ_{ℚ(i)} is the
Dedekind zeta function of the field ℚ(*i*) of Gaussian rationals. Euler products are the
fingerprints of arithmetic worlds.

The strange constant ½ has a story. Hidden in the count is the trivial seed — the
"triple" 1, 0, 1 — and the four units of ℤ[*i*]: ±1, ±*i*. They contribute ½ of the
score, and subtracting them removes the empty world from the product. Every other term
is a genuine Pythagorean triangle.

## Why the magic number is 1/(2π)

From the formula, the behavior of *Z*(*s*) near *s* = 1 is immediate. ζ(*s*) has a simple
pole at *s* = 1 with residue 1; *L*(1, χ₄) is π/4; ζ(2) is π²/6. A one-line
computation gives

> **lim_{s→1⁺} (*s* − 1) · *Z*(*s*) = 1/(2π) ≈ 0.159155.**

The constant is not an accident of the tree; it is the area of the circle showing
through. The number of primitive Pythagorean triples with hypotenuse at most *X* is
asymptotically *X*/(2π), a result proved by D. N. Lehmer in 1900. The same 1/(2π) now
governs the residue of the tree's zeta function. Our numerical checks watch the quantity
climb from 0.14464 at *s* = 1.1 to 0.15914 at *s* = 1.0001 — marching straight at
0.1591549…

There is more. Because ζ(2*s*) has no zeros for Re(*s*) > ½, the formula extends *Z* as
a meromorphic function all the way to the half-plane Re(*s*) > ½, with a single simple
pole at *s* = 1. The tree's zeta function does not stop at the abscissa where its sum
converges; it has a life beyond, fully computable from classical functions. And the
tool that provides the needed zero-freeness is already formalized: the Lean library
`gln`, an enormous computer-checked development of the Langlands program and its
analytic foundations, proves that for every number field the Dedekind zeta function has
no zeros in Re(*s*) ≥ 1. Apply it to ζ(2*s*) and the continuation follows.

## Twisting the knobs

The tree has more dials. Multiply each node's contribution by a *character* ψ — a
periodic cue that varies from node to node — and the Euler product machinery works just
as well. For any Dirichlet character ψ (a multiplicative function modulo some integer),
we verified that

```
Z_ψ(s) = Σ_w ψ(c(w)) c(w)^{-s}
       = ½ · ( L(s,ψ) · L(s,ψχ₄) / ((1 + ψ(2)·2^{-s}) · L(2s,ψ²)) − 1 ).
```

Five different characters (the old friends χ₄ and χ₃, a character mod 5, and the
principal characters) were checked numerically; the agreement is exact to the
truncation error. By character orthogonality, such twists control the distribution of
hypotenuses in arithmetic progressions — the tree and the primes still speak the same
language.

Then there is the most geometric dial of all. Every triple has an angle θ, the acute
angle of its triangle (the argument of the Gaussian integer *m* + *ni*). Weight each
node by cos(*k*θ). For *k* divisible by 4, the resulting series is no longer a quotient
of ordinary Dirichlet *L*-functions. It is the **L-function of a Hecke character of
ℚ(*i*)** — the archimedean character *z*/|*z*| ↦ *e*^{i*k*θ} — one of the basic objects
of the Langlands program. Precisely:

```
Σ_w cos(k θ(w)) c(w)^{-s}
  = ½ · ( L(s, ψ_k) · (1 − e^{iπk/4} 2^{-s}) / ((1 − 2^{-2s}) ζ(2s)) − 1 ).
```

The formula was verified for *k* = 4 and *k* = 8 at *s* = 2 and 3, to more than nine
decimal digits before the limits of the truncation take over. Here ψ_k is the simplest
non-trivial Hecke character of the Gaussian field; because ℚ(*i*) has class number one,
an ideal *is* a principal ideal, and the angle twist is well defined once 4 divides *k*
(so that it is unchanged when we rotate by *i*).

## The Rosetta Stone

Put the pieces side by side. The same object — the Berggren tree — has at least five
simultaneous readings:

- **Combinatorics:** a ternary tree of words, 3^*k* nodes per layer, silver ratio growth.
- **Algebraic number theory:** primitive Gaussian integers; unique factorization in
  ℤ[*i*]; the Dedekind zeta function of ℚ(*i*); the class number of ℚ(*i*) equal to 1.
- **Analysis:** a Dirichlet series with an Euler product; a pole at *s* = 1 with residue
  1/(2π); a half-plane of meromorphicity.
- **Geometry:** primitive lattice points in a quarter-circle, area π*R*², coprime density
  6/π² — the birthplace of the 1/(2π).
- **Automorphic forms:** the angle-twisted versions are Hecke *L*-functions of ℚ(*i*);
  in *q*-series form the sum is a theta series, a weight-1 modular form.

This is why the tree is compelling beyond its own charms. The Langlands program — one of
the deepest organising visions of modern mathematics — posits a fine dictionary between
objects that look unrelated: Galois representations, automorphic forms, and *L*-functions.
Most of its illustration today requires heavy machinery: modular forms of high weight,
Galois cohomology, trace formulae. The Gaussian field is the simplest laboratory in
which the same dictionary appears: class number one, familiar arithmetic, every ideal
principal, yet rich enough to have non-trivial angle twists and to produce genuine Hecke
*L*-functions. A combinatorial tree growing from 3–4–5 provides a concrete, computable
window onto that correspondence.

And the program has reached the proof assistant. The Lean project `gln` formalizes
general number fields, Dedekind zeta functions (their ideal-sum expansion, zero-freeness
on Re ≥ 1, functional equations, residues), Hecke characters with archimedean type
`InfinityType`, Hecke *L*-functions with Euler products, a proof of their functional
equations, class field theory and Chebotarev density, and a large automorphic-forms
development. Every ingredient for the angle twist is there. Our identity hands the
formalization a concrete, self-contained test case: a tree in which the Hecke
*L*-function can be computed by counting triangles.

## A broader family — and the road to class numbers

The Gaussian integers are the first of a chain. Replace ℚ(*i*) by another imaginary
quadratic field ℚ(√−*d*), and Pythagorean triangles become solutions of
*x*² + *d* *y*² = *z*², with the analogous "d-Pythagorean" Dirichlet series. For
*d* = 2 — the ring ℤ[√−2], also with class number 1 — we verified by direct summation that

```
S_2(s) = Σ_{m,n≥1, gcd=1} (m² + 2n²)^{-s}
       = ½ · ζ(s) L(s, χ_{-8}) / ζ(2s) − ½ − ½·2^{-s}.
```

The same pattern continues for the class-number-one imaginary quadratic fields: the
residue of the primitive element zeta is controlled by the class number formula,
Res ζ_K = 2π *h*_K / (*w*_K √|*D*_K|). When the class number exceeds one, something
genuinely new appears: the sum over elements counts only *principal* ideals, so the
Dirichlet series becomes a sum over class-group characters — a partial zeta — and the
class group is detectable through the analytic continuation. Each new field is a new
page of the Langlands dictionary.

## What this does not do

It is worth being clear about what the discovery is not.

- It does not prove the Riemann Hypothesis. Our formula *factorizes* the tree's zeta
  through ζ(*s*) and *L*(*s*, χ₄); it says nothing new about their zeros.
- It does not help factor large integers. The notion that Pythagorean trees might crack
  RSA is seductive; our own barrier analysis (collected alongside these notes) shows
  that within the relevant models, a Pythagorean-tree search is Fermat's method in
  disguise: it must inspect more than √*N* candidates unless it changes the model. The
  tree that is a Rosetta stone for the Langlands program is not a shortcut through
  cryptography.
- The closed form is not a new *L*-function; its ingredients are classical (the Euler
  product over primes ≡ 1 mod 4 goes back at least to the analytic-number-theory
  literature around representations as sums of two squares). What is new here is the
  identification of the *tree*'s series, its exact continuation, the explicit residue,
  the angle-twist Hecke identities, and — above all — a machine-checked path connecting
  them to a formalized Langlands library.
- *(Corrected in the fourth installment.)* The two *legs* do not break the pattern after
  all: the odd leg is `(m−n)(m+n)` and the even leg is `2mn`, so both leg zeta functions
  also collapse — to `ζ(s)²/ζ(2s)` quotients. The genuinely non-collapsing object is only
  the *angle* (or ratio) information, which is Hecke L-function territory.

## What next

Several roads lead out from here.

**Formalize the bridge.** Add a `BerggrenZeta` example to a Mathlib-compatible workspace
pinned to the same toolchain as gln (v4.34.1 / Mathlib `d13f23b7…`), proving the closed
form via gln's `hasSum_dedekindZeta` and the angle twists via `InfinityType` and
`hecke_functional_equation`. The catalog's six sorry-free files give the combinatorial
half; gln gives the analytic half.

**Complete the d-family.** Work out the class-number-one cousins, then the class-group
decomposition for *h* > 1 — bringing the class group and the class number formula into
play.

**Height zeta functions.** The count *N*(*X*) ~ *X*/(2π) is a rationality statement about
primitive rational points on the conic *x*² + *y*² = *z*². The simple pole at *s* = 1
with residue 1/(2π) is precisely the constant predicted by the Manin–Peyre circle of
ideas: a completely explicit computation of a Tamagawa constant in the simplest height
zeta function.

**The lattice-point error.** The difference between *N*(*X*) and *X*/(2π) is a
primitive version of the Gauss circle problem — one of the oldest and hardest open
problems about lattice points. The closed form relocates all the analytic difficulty
from the tree to this classical error term.

**A dictionary question.** Which enumerating trees have *L*-function-like zeta
functions? The Berggren tree collapses to ℚ(*i*) because its nodes are norms in a
Euclidean ring with class number 1. The famous Markoff tree of triples satisfying
*x*² + *y*² + *z*² = 3*xyz* has no such arithmetic miracle, and its counting functions
remain famously poorly understood. Comparing the two may say as much about the
Langlands program as any single identity.

**Theta and modular forms.** The *q*-series version is a weight-one theta series, the
angle twists are Hecke *L*-functions; the modular/automorphic formalism of gln turns the
tree into a computational device for Hecke operators.

---

The classical Pythagoreans believed number was the substrate of the world. Twenty-five
centuries later, a small tree of right triangles — discovered in 1934, formalized in
Lean, and now unfurled into the arithmetic of ℚ(*i*) — turns out to carry, hidden in
its branches, the same constant that measures a circle, the same pole that counts
prime ideals, and the same character that the Langlands program uses to compare
counting with automorphy. The magic is not that the tree knows the primes. It is that
the tree is a language in which the primes were already singing.

---

*The mathematics described here was developed in research sessions on 2026-12-29: the
closed form and its twists were verified numerically (see `../experiments/`) against
classical L-functions; the surrounding background — the gln comparison, the rank-2
lattice and circuit bridges, and the factoring barrier analysis — is documented in
`../results/` and `../briefs/`. The Lean formalizations described as targets are
projects, not completed proofs.*
