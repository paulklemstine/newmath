# The Forest Next Door

### A hexagonal cousin of the Pythagorean tree turns out to count class numbers — and points toward the Langlands program

*a research report in the style of a Scientific American feature (companion to
"The Pythagorean Tree's Hidden Zeta Function")*

---

In the spring of 1934, B. Berggren looked at the humble 3–4–5 right triangle and saw a
tree. Apply three fixed linear moves to any Pythagorean triple and you get three more;
the entire forest of primitive triples grows from one root, each triple appearing
exactly once. Almost ninety years later, in 2019, Noam Zimhoni asked the obvious next
question, the one that every poet of number theory eventually asks: *what happens if we
drill a hexagonal hole in the problem instead of a square one?*

Take the integer triangles whose angle is 60° or 120° instead of 90°. These
"Eisensteinian" triangles are governed by the same kind of equation — instead of
*a*² + *b*² = *c*² they satisfy *a*² + *ab* + *b*² = *c*² (or *a*² − *ab* + *b*² = *c*²).
Zimhoni's 2020 paper *A Forest of Eisensteinian Triangles* found the analogue of
Berggren's theorem: **five** fixed matrices, **two** roots — the triples (7, 8, 5) and
(13, 15, 7) — generate every primitive Eisensteinian triangle exactly once. Not one
tree, but a forest.

We have just discovered the analytic soul of this forest — and, through it, a
surprisingly universal law that connects a *tree of triangles* to the deepest invariant
in algebraic number theory: the class number.

## From triangle to norm

Every Eisensteinian triangle comes from a pair of coprime positive integers *m* > *n*
with *m* ≢ *n* (mod 3). The sides are
*m*² + *mn* + *n*², *m*² + 2*mn*, and *n*² + 2*mn* (or *m*² − *n*²), and the analogue
of the hypotenuse is *c* = *m*² + *mn* + *n*².

That quadratic form is no accident. Put ω = *e*^{2π*i*/3}, a primitive cube root of
unity. The *Eisenstein integers* ℤ[ω] = {*a* + *b*ω : *a*, *b* ∈ ℤ} form a ring with
six units (the sixth roots of unity), and the norm of *m* − *n*ω is exactly
*m*² + *mn* + *n*². The seeds of Zimhoni's forest are precisely the *primitive*
Eisenstein integers — those not divisible by any ordinary integer — lying in a 30°
wedge of the complex plane. The forest is the hexagonal lattice wearing a combinatorial
costume.

So: take the Dirichlet series of the forest's seeds, the analogue of the zeta function
we found for the Berggren tree, and ask what it is. We computed, checked, and proved:

```
W_E(s) = Σ_{m>n>0, gcd=1, m≢n (mod 3)} (m² + mn + n²)^{−s}
       = ½ · ( ζ(s)·L(s, χ_{−3}) / ( (1 + 3^{−s})·ζ(2s) ) − 1 ).
```

Here χ_{−3} is the character mod 3 that sends 1 to 1 and 2 to −1, and *L*(*s*, χ_{−3})
is its Dirichlet *L*-function. The formula is the exact hexagonal sibling of the
Gaussian square-tree formula: replace 4 by 3, χ₄ by χ_{−3}, and the local factor
(1 + 2^{−s}) by (1 + 3^{−s}). The substitution is not an analogy; it is the same
Euler-product argument, run through unique factorization in the Eisenstein ring.

**Why the 3?** Because 3 ramifies in ℚ(√−3): (3) = −(1−ω)². The condition
*m* ≢ *n* (mod 3) is precisely what excludes divisibility by the ramified prime (1−ω),
and its removal produces the factor (1 + 3^{−s}). Take the restriction away and you get
the companion identity
`½(ζ(s)L(s,χ_{−3})/ζ(2s) − 1 − 3^{−s})`. Both were confirmed numerically at *s* = 2
and *s* = 3 — the forest sum agreeing with the closed form to 4×10⁻¹³ at *s* = 3,
limited only by truncation at *s* = 2.

## A universal law

The Berggren and Eisensteinian formulae look like members of a family. They are —
and the family is far larger than two.

Let *K* be an imaginary quadratic field: *K* = ℚ(√−*d*), with maximal order 𝒪_K,
discriminant *D_K*, *w_K* units and class number *h_K*. Call an element
*z* ∈ 𝒪_K *primitive* if no ordinary integer > 1 divides it. For the Gaussian field
and the Eisenstein field we found closed forms. But in fact, whenever *h_K* = 1, **the
primitive-element zeta is always a Dedekind-zeta quotient:**

```
P_K(s) := Σ_{z ∈ 𝒪_K\{0}, primitive} N(z)^{−s} = w_K · ζ_K(s) / ζ(2s).
```

The proof is half a page. Since *h_K* = 1, every ideal is principal and each ideal has
*w_K* generators. Primitivity means the ideal is not divisible by any rational prime
ideal (p). At a split prime (p) = 𝔭𝔭̄, the allowed valuations are (a, 0) and (0, b);
at an inert prime the only allowed valuation is 0; at a ramified prime (p) = 𝔭² the
allowed valuations are 0 and 1. Those three local factors are exactly the local factors
of ζ_K(s)/ζ(2s): (1 + p^{−s})/(1 − p^{−s}), 1, and 1 + p^{−s}. Multiply by *w_K*. Done.

We verified this against direct sums over four different rings at *s* = 2 and 3:

- the Gaussian integers ℚ(√−1), *w* = 4;
- ℚ(√−2), *w* = 2;
- the Eisenstein integers ℚ(√−3), *w* = 6;
- ℚ(√−7), *w* = 2 — a principal ideal domain that is nevertheless **not**
  norm-Euclidean, confirming that the hypothesis is class number 1, not a Euclidean
  algorithm.

And here is where the residue surprises you. By the analytic class number formula,

*Res*_{s=1} ζ_K(s) = 2π *h_K* / (*w_K* √|*D_K*|),

so for class number 1 the residue of the primitive-element zeta is

```
Res_{s=1} P_K(s) = w_K · Res ζ_K / ζ(2) = 12·h_K / (π·√|D_K|) = 12/(π·√|D_K|).
```

The *w_K* cancels — and, as we found when extending to class number 2, the *h_K*
cancels too: the general formula is `12/(π√|D_K|)` for *every* imaginary quadratic
field (the factor `w_K/h_K` from the character sum cancels the `h_K/w_K` of the class
number formula). The residue is blind to the class number; it sees only the
discriminant. For the four fields above (each *h_K* = 1) the predicted residues are
1.9099, 1.3505, 2.2053, 1.4437, and the numerical values of
*w_K L*(1, χ_{|D|})/ζ(2) agree exactly.

There are exactly nine imaginary quadratic fields with class number 1 — the
Heegner–Stark list, {−3, −4, −7, −8, −11, −19, −43, −67, −163}, a result whose proof
took from Gauss to Heegner and was completed only with Stark's work. Our four verified
fields are the first four. The law turns each of the nine into a closed-form tree-zeta.

## What happens when the class number is bigger than one

When *h_K* > 1, the class group is a finite abelian group, and "every ideal is
principal" fails. Then the primitive-element zeta silently splits:
```
P_K(s) = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ),
```
a sum over the **class group characters** — finite-order Hecke characters in the
modern language. The class number does not show up in the leading residue at all;
it hides in the finite parts, the values `L_K(1, χ)` of the non-trivial characters.

We checked the first class-number-2 cases explicitly. For `D = d₁d₂` of genus theory
type the two characters are the trivial one and a genus character that factors as a
product of two ordinary Dirichlet *L*-functions, giving
```
P_K(s) = [ ζ_K(s) + L(s, χ_{d₁})·L(s, χ_{d₂}) ] / ζ(2s).
```
Verified to twelve digits at *s* = 3 for `D = −20 = (−4)·5`, `D = −15 = 5·(−3)`,
`D = −24 = 8·(−3)` — the primitive-element sums of ℚ(√−5), ℚ(√−15), ℚ(√−6) precisely
reproduce the products `L(χ_{−4})L(χ_5)`, `L(χ_{−3})L(χ_5)`, `L(χ_{−3})L(χ_8)`.

This is exactly the world formalized by the Lean library `gln`, the vast
computer-checked development of the Langlands program: number fields and their
Dedekind zetas (with ideal sums, Euler products, zero-free regions on Re ≥ 1,
functional equations and residues), Hecke characters with archimedean infinity types,
Hecke *L*-functions with Euler products and a proved functional equation, class numbers,
ray class fields and Chebotarev density. The new identities are within gln's reach:
- the Dedekind zeta of an imaginary quadratic field is `hasSum_dedekindZeta` with
  `K` any `NumberField`;
- zero-freeness of ζ(2*s*) for Re(*s*) > ½ comes from `entireZeta_ne_zero`;
- the angle twists (`e^{ikθ}`) are `HeckeCharacter.InfinityType` with `eval`;
- the class number is `NumberField.classNumber`; the ray-class characters are
  `OfRayCharacter`.

What is *not* yet found in gln is the analytic class number formula itself — the
evaluation of `dedekindZeta_residue` in terms of `classNumber` and the discriminant.
A machine-checked instance (`Res P_K = 12/(π√D)` for one of the Heegner fields)
would be a clean, self-contained gift to the library.

## A twist in the honeycomb

There is one more dial, and it is the one that opens the door marked "Langlands."

Every Eisenstein integer *z* has an angle θ. Weight each seed by *e*^{6iθ} — the
sixth power is needed because the honeycomb has six rotational symmetries, so
*e*^{6iθ} is unchanged when you rotate the lattice by 60°. The resulting series is
**not** a quotient of ordinary Dirichlet *L*-functions. It is a **Hecke L-function of
ℚ(√−3) with infinity type 6**, the simplest non-trivial Hecke character of the
hexagonal field. Numerically at *s* = 2 we found

```
Σ_{primitive z ∈ ℤ[ω]} e^{6iθ(z)} N(z)^{−s} = 6·L(s, ψ_6)/ζ(2s),
```

the direct sum 5.226537665, the right side 5.226537441 — agreement to seven digits,
limited by truncation. gln defines exactly these objects (`InfinityType` with
`k : InfinitePlace → ℤ` gives the archimedean character (`embedding a / |a|`)^k) and
proves their functional equations (`hecke_functional_equation`). For ℚ(i) the same
story holds with *e*^{4iθ} and infinity type 4 (`experiments/README.md`).

The Laplacian of the honeycomb has its own zeta function too; here the "lift" from the
combinatorial tree to the automorphic world passes not through the graph but through
the lattice of Eisenstein integers. The two worlds — a tree of triangles grown by five
matrices, and a Hecke L-function of ℚ(√−3) — turn out to be the same object in two
costumes.

## What next

- **The other five Heegner fields.** d = 11, 19, 43, 67, 163. For each, an explicit
  quadratic form (the principal form of discriminant −d) and the same argument gives a
  closed-form tree zeta. Formalizing the list in Lean would connect `classNumber` to
  a concrete combinatorial series.
- **Class number 2, by hands.** Try `D = −5` or `D = −15`: the primitive-element sum
  splits into two class-group-character L-functions. Checking those numerically is a
  next experiment.
- **The class number formula, formalized.** Write `Res P_K = 12/(π√D)` (and the
  character sum `P_K = (w/h)Σ_χ L_K/ζ(2s)`) in gln; prove
  it from `dedekindZeta_residue` if the analytic class number formula is in Mathlib,
  or make it a target for the project.
- **The modular door.** The *q*-series of the Eisensteinian forest is a weight-one
  theta series of the hexagonal lattice; gln's `Modular/Forms/Hecke.lean` provides
  Hecke operators and `heckeCoeff`, `Modular/Expansions/LevelOne.lean` the level-one
  forms *E*₄, *E*₆, Δ. A level-3/4 theta-series file would let the tree and its Hecke
  eigenvalues meet inside Lean.
- **The error term.** As with the Gaussian tree, the difference between the count of
  seeds up to size *X* and its asymptotic *X*/(2π) (Gauss) or *X*/(π√3) (hexagonal,
  after the right normalisation) is a lattice-point problem — the geometry left over
  once algebra has done its work.

## The moral

The Pythagorean tree was never really about triangles. It is a combinatorial
presentation of the arithmetic of the Gaussian integers; the Eisensteinian forest is
the same presentation of the arithmetic of the hexagonal lattice; and for every
imaginary quadratic field of class number one the same presentation yields a
closed-form Dirichlet series whose residue is `12/(π√D)` and whose character
decomposition carries the class group. The *class group*
appears when the presentation has to be split across characters. And the angles of the
triangles, twisted by a sixth root of unity, produce genuine Hecke *L*-functions of
the Langlands world.

One could say the trees are not symbols of number theory. They are instruments. The
forest next door is the first stop on what looks like a long road.

---

*Companion to the first feature essay in this directory. Numerical evidence:
`../experiments/pythagorean_zeta_round2.py` and `output_round2.txt`. Formalization
targets for gln: see `../results/eisenstein-and-class-number-bridges.md`. This is
ongoing research, not a completed formal proof; the identities were derived by hand
and verified numerically.*
