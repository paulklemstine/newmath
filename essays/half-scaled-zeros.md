# Half-Scaled Zeros

### The Pythagorean tree's hidden zeta function has its poles at half the ordinates of the Riemann zeros — and the class group hides in its characters

*a research report in the style of a Scientific American feature (third in the series,
after "The Pythagorean Tree's Hidden Zeta Function" and "The Forest Next Door")*

---

In the first installment of this series, we found that the Berggren tree — the
ternary tree that grows every primitive Pythagorean triple from 3–4–5 — has a zeta
function that is really a quotient of the Dedekind zeta function of the Gaussian
integers:

```
Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1 + 2^{−s})·ζ(2s)) − 1 ).
```

That formula answered one mystery (the abscissa is 1, not 0.6232) and opened three
doors: character twists, angle twists into Hecke *L*-functions, and a hexagonal forest
of Eisensteinian triangles. This time we walked through the doors and found something
unexpected: **the poles of the tree's zeta function are half-scaled copies of the
zeros of the Riemann zeta function.** And when we pushed the class-number story to
class number two, a small surprise corrected us: the leading residue does not know the
class number at all.

## The forgotten part of the formula: the denominator

Look again at the closed form. The numerator is `ζ(s)L(s,χ₄)` — the Dedekind zeta of
ℚ(i). The denominator is `ζ(2s)`.

Where does a meromorphic function have poles? Where its denominator vanishes. The
zeros of `ζ(2s)` are the numbers `s = ρ/2` where `ρ` runs through the zeros of the
Riemann zeta function. The trivial zeros `ρ = −2n` give poles at negative integers
(harmless). The **non-trivial zeros** live in the critical strip `0 < Re ρ < 1` — and
the Riemann Hypothesis says they all lie on the line `Re ρ = ½`. Divide by two:

> **If the Riemann Hypothesis is true, every pole of the Berggren-tree zeta function
> (apart from `s = 1` and some poles on the imaginary axis coming from the factor
> `1 + 2^{−s}`) lies on the vertical line `Re s = ¼`, and its imaginary part is half
> the imaginary part of a zeta zero.**

The critical line of the tree's zeta function is at one quarter, not one half. The
tree sees the Riemann zeros through a two-to-one magnifying glass. Conversely, any
zeta zero off the critical line — say at `0.6 + 14i` — would produce a pole of `Z` off
the quarter-line, at `0.3 + 7i`. So one can phrase the Riemann Hypothesis entirely as
a statement about where the poles of a series counting Pythagorean triples are allowed
to live.

This is not a proof of the Riemann Hypothesis. The identity does not make the zeros
easier to locate — it moves them, rescales them, and dresses them as poles of a
combinatorial generating function. But it gives the zeros a second life, in a
different part of mathematics, and it makes the fluctuations of a counting function
literal echoes of individual zeros.

## The heartbeat of the count

Here is the concrete consequence. Let `A(X)` be the number of Pythagorean triples in
the tree with hypotenuse at most `X`, each counted with the multiplicity it has in the
series (`2^{ω(c)−1}` for admissible `c`). The residue of `Z` at `s = 1` is `1/(2π)`,
so the smooth part of the count is `X/(2π)` — the Lehmer constant.

The error, `A(X) − X/(2π)`, is governed by the poles. By Perron's formula, shifting the
integration contour past `s = 1` picks up, in addition to the main term, a residue
from each pole `ρ/2`:

```
A(X) = X/(2π) + Σ_ρ  [ ζ(ρ/2)·L(ρ/2,χ₄) / (2·ρ·(1+2^{−ρ/2})·ζ'(ρ)) ] · X^{ρ/2}  +  (small),
```

with a sum over zeros `ρ` of `ζ`. Each term has size of order `X^{Re(ρ)/2}`: under the
Riemann Hypothesis, `X^{1/4}`, oscillating like a cosine with frequency proportional to
the imaginary part of the zero. If some zero has real part `β > ½`, the error grows
like `X^{β/2}`.

We checked this numerically by sieving `a(c)` up to `X = 1.5 million` and summing. At
`X = 1000` the count is 158 vs `X/(2π) = 159.15`; at `X = 10^6` it is 159139 vs
159154.94 — an error of −15.9 against `X^{1/4} = 31.6`. The error stays tiny, and its
size is compatible with the quarter-power prediction. (A serious test of the
oscillation frequencies would need vastly larger `X` and the first many zeros at half
their ordinates.)

There is also a bounded, log-periodic ripple from the poles on the imaginary axis
(`1 + 2^{−s} = 0` at `s = −(2m+1)πi/ln 2`): a tiny music tied to powers of 2. The
main drama, though, is the half-scaled zeros.

## The class number that refused to show up in the residue

The other strand of the story was the universal primitive-element zeta

```
P_K(s) = Σ_{z ∈ 𝒪_K\{0}, primitive} N(z)^{−s},
```

for an imaginary quadratic field `K`. In the last installment we observed that for the
nine class-number-one fields, `P_K(s) = w_K ζ_K(s)/ζ(2s)`, and we claimed that its
residue

```
Res_{s=1} P_K(s) = 12/(π√|D_K|)
```

"counts the class number" — since for `h = 1` it equals `12h/(π√D)`.

Then we tested class number two, and the arithmetic staged a small coup.

The correct general statement is a character sum:

```
P_K(s) = (w_K / (h_K·ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ),
```

where the sum runs over the characters of the class group, and `L_K(s,χ)` are the
corresponding Hecke *L*-functions. Only the trivial character has a pole at `s = 1`;
the other `h−1` terms are finite there. Taking the residue gives

```
Res_{s=1} P_K(s) = (w_K/h_K) · Res ζ_K / ζ(2) = (w_K/h_K) · (2πh_K/(w_K√|D|)) / (π²/6)
                 = 12/(π√|D|).
```

The `w_K` *and* the `h_K` cancel. The leading asymptotic term is completely blind to
the class number. What carries the class number is the **finite part**: the values
`L_K(1,χ)` at `s = 1` of the non-trivial class-group characters — precisely the terms
that vanish from the residue.

We verified this for `K = ℚ(√−5)` (`D = −20`, `h = 2`): the residue of `(s−1)P_K(s)`
at `s = 1` is `0.8541 = 12/(π√20)`, not `2 × 0.8541`.

And then we verified the character decomposition explicitly. For class number two, the
class group is `{±1}`, and genus theory says its non-trivial character is one of the
"genus characters" attached to a factorisation of the discriminant `D = d₁d₂` into two
fundamental discriminants. Its Hecke *L*-function factors into two ordinary Dirichlet
*L*-functions:

```
L_K(s, χ_gen) = L(s, χ_{d₁}) · L(s, χ_{d₂}).
```

Since `w_K/h_K = 2/2 = 1`, the primitive-element zeta becomes simply

```
P_K(s) = [ ζ_K(s) + L(s,χ_{d₁})·L(s,χ_{d₂}) ] / ζ(2s).
```

Three independent checks, each to twelve digits at `s = 3`:

- `D = −20 = (−4)·5`:  `P(s) = [ζ_K + L(χ_{−4})L(χ_5)]/ζ(2s)`;
- `D = −15 = 5·(−3)`:  `P(s) = [ζ_K + L(χ_5)L(χ_{−3})]/ζ(2s)`;
- `D = −24 = 8·(−3)`:  `P(s) = [ζ_K + L(χ_8)L(χ_{−3})]/ζ(2s)`.

The primitive-element sums of ℚ(√−5), ℚ(√−15), ℚ(√−6) — raw counts over lattice
points — reproduce products of ordinary Dirichlet *L*-functions. The class group
doesn't shout in the leading term. It whispers in the characters.

## Two lattices, two trees, one extremal theorem

There was one more coincidence worth recording, linking this analytic story to the
lattice-geometry branch of the research program.

In the catalog's rank-2 lattice development, the sharp packing-covering inequality
`λ₁/3 ≤ μ` has equality precisely in two cases: the **hexagonal** and the
**rectangular** lattices. Those are exactly the two lattices that have been running
through everything we computed:

- the **square lattice** `ℤ² = ℤ[i]` (Gaussian integers) — the Berggren tree, character
  `χ₄`, unit group of order 4, and the `1 + 2^{−s}` factor;
- the **hexagonal lattice** `A₂ = ℤ[ω]` (Eisenstein integers) — Zimhoni's forest of
  60°/120° triangles, character `χ_{−3}`, unit group of order 6, and the `1 + 3^{−s}`
  factor.

The two arithmetic worlds in which the tree zeta function collapses to L-functions are
the two extremal lattices of the plane's covering problem. Each is the maximal order of
an imaginary quadratic field with extra units and class number one. Whether this is
more than a beautiful coincidence is an open question; it feels like the kind of
coincidence a deeper theory would explain.

## The formalization frontier (`gln`)

The Lean library `gln` now looks even more like the right home for these results. It
contains:
- `RiemannHypothesis F` as a definition (`LFunction/Dedekind/Zeros.lean`) — so the
  statement "the poles of `Z` lie on `Re s = 1/4`" can be phrased as a property of the
  completed Dedekind zeta;
- Dedekind zetas with zero-free regions on `Re ≥ 1` (`entireZeta_ne_zero`) and
  functional equations (`exists_entire_completed_dedekindZeta`);
- Hecke characters with archimedean infinity type (`InfinityType`) and finite-order
  characters of ray class groups (`OfRayCharacter`), with Euler products and a proved
  functional equation;
- the class number (`NumberField.classNumber`) and the class group
  (`ClassGroup`, `exists_pow_classNumber_eq_span`).

The gaps are equally clear: there is no analytic class number formula
(`dedekindZeta_residue` is left abstract), no concrete `ℤ[i]`/`ℤ[ω]` instance, and no
statement of the genus-character factorisation `L_K(s,χ∘N) = L(s,χ)L(s,χχ_D)`. Any of
these would make a self-contained formalization project; all three together would
connect a tree of triangles to the analytic class number formula and the zeros of ζ
inside a single kernel-checked library.

## What we can do with it

1. **A machine-checked reformulation of RH** in terms of a combinatorial series: RH can
   be stated as "the non-trivial poles of the Berggren-tree zeta lie on `Re = 1/4`".
   It is equivalent in content, but it puts the zeros in a place where the definitions
   are elementary.
2. **An explicit formula for tree-counting errors**: a third worked example of
   Perron/zeros beyond `ψ(x)` and the Dirichlet divisor problem — with `ρ/2` instead of
   `ρ`.
3. **A character-sum formula for primitive-element zetas** — verified for class
   numbers one and two; a general proof and higher class numbers remain open.
4. **A bridge between the lattice and arithmetic threads**: the covering-radius
   equality case theorem (`covRad_eq_third_iff`) and the tree-zeta family select the
   same two rings.
5. **A target list for `gln`**: class number formula, concrete quadratic fields, the
   genus-character identity, theta series. Each is small, each is concrete, each is
   missing.

---

The Pythagorean tree was a child's toy: three moves, three-four-five. It has turned
out to carry, folded inside its branches, the Dedekind zeta of the Gaussian field, the
harmonic function of the line at a quarter, the characters of the class group, and the
two extremal lattices of the plane. Gauss would have recognised all of it. He would
perhaps have been least surprised that the class number, that stubborn arithmetic
invariant, prefers to hide in the finite parts rather than the main term — as all the
deepest things in number theory do.

---

*Third in the series. Numerical evidence: `../experiments/pythagorean_zeta_round3.py`,
`output_round3.txt`. Results and caveats: `../results/riemann-zeros-and-class-groups.md`.
The identities are hand derivations and verified numerically, not yet formal
proofs.*
