# What Did We Actually Find?

### A plain-language guide to the significance of the research in `~/newmath`

*Companion note, round 6. This is a map of the existing results and essays, not a new result. "New" below means hand-derived in this research
session and checked numerically, unless marked **Lean-verified** (sorry-free machine-checked files in the catalog) or cited from the literature.
Nothing new here has been peer-reviewed.*

---

## 1. The one-paragraph version (no formulas)

We took an old recipe for generating every primitive Pythagorean triple — the Berggren–Barning–Hall tree, which grows all right triangles with
whole-number sides from 3–4–5 by three simple moves — and treated the tree as a zeta function: assign each triangle the reciprocal of its
hypotenuse (or leg, or area) raised to a power, and add them all up. The surprise is that this infinite sum, which looks like it should depend on
the tree's branching and growth, actually depends only on arithmetic: it rearranges into a known object built from the Gaussian integers (the
square lattice and its unique prime factorization). A naive guess based on the tree's branching predicted the sum would start converging at a
strange threshold around 0.623; the true threshold is 1, and the formula explains why. The same story holds for all three sides, for the
hexagonal/Eisenstein forest of 60-degree triangles, and for every imaginary quadratic number field — where the class group appears as a sum over
its characters. Most surprisingly, the area turns out to be built from a Witten zeta function attached to the Lie algebra so(5), so its
even-integer values are exact rational numbers: 1/34, 1437/1859138, and more. Along the way, the poles of the tree's zeta function sit at half
the positions of the zeros of the Riemann zeta function, and twisting by angle produces Hecke L-functions — objects at the heart of the Langlands
program. None of this proves the Riemann Hypothesis, and none of it speeds up factoring. It is a dictionary: one elementary combinatorial object
has been shown to speak several deep languages at once.

---

## 2. What was known before vs what is new

Be scrupulous here. The honest headline: **the ingredients are classical; the packaging, the dictionary, and a few exact identities are new.**

### Classical ingredients (not ours)

- Euler products, unique factorization in ℤ[i] and ℤ[ω], Dedekind zeta functions ζ_K, the class number formula Res ζ_K = 2πh/(w√D), Dirichlet
  L-functions and χ₄ — all standard 19th/20th-century number theory.
- The product ∏_{p≡1 (4)} (1+p⁻ˢ)/(1−p⁻ˢ) = ζ(s)L(s,χ₄)/((1+2⁻ˢ)ζ(2s)): Martin (2020), Hulse–Kuan–Lowry-Duda–Walker (2024), Fukshansky (2009),
  Nowak–Recknagel (1989).
- Primitive triples with hypotenuse ≤ X number ~ X/(2π) (Lehmer, 1900).
- Witten zeta functions and Witten's volume formula (ζ_W(2k) ∈ ℚ·π^{2kN}); for B₂, ζ_{B₂}(2) = π⁸/8400 (Witten 1991, Zagier).
- Triangles by area ≤ X number ~ c√X with c = Γ(1/4)²/(√2 π^{5/2}) ≈ 0.53134 (Lambek–Moser 1962; later Müller–Nowak, Zhai).
- Hecke L-functions, class-group characters, genus theory, the split/anisotropic dichotomy for binary quadratic forms, and the Langlands
  dictionary. The Lean library `gln` already formalizes much of the analytic side.

### New in this session (hand-derived + numerically verified; not peer-reviewed unless noted)

- **Tree zeta closed form.** The hypotenuse series equals `½ · ( ζ(s)L(s,χ₄) / ((1+2⁻ˢ)ζ(2s)) − 1 )` — half the Dedekind zeta of ℚ(i), divided by
  ζ(2s) and a 2-adic factor, minus unit terms. Hence meromorphic continuation to Re s > 1/2, one simple pole at s = 1, residue **1/(2π)**. It
  explains the true abscissa 1: the catalog had already **Lean-verified** abscissa = 1, N(H) = Θ(H), and refuted the silver-ratio prediction
  0.6232; now we know *why*.
- **Leg collapse.** Both legs also have closed forms through ζ(s)²/ζ(2s) (double pole at s = 1, leading coefficient 1/π²); this corrects an
  earlier guess that they would not collapse.
- **Hexagonal sibling.** Zimhoni's Eisensteinian forest has the same style formula with χ_{−3} and a factor (1+3⁻ˢ); verified numerically.
- **Universal primitive-element zeta.** For every imaginary quadratic field K: `P_K(s) = (w_K/(h_K ζ(2s))) · Σ_χ L_K(s,χ)` over class-group
  characters. General proof is a hand proof (orthogonality + Euler factors); checked for h = 1, 2, 3. Residue **12/(π√|D|) is independent of the
  class number**; h hides in the finite parts.
- **Class number 3.** For D = −23, the class group is C₃ and the formula needs a genuine order-3 Hecke L-function (not a product of Dirichlet
  L-functions); verified at s = 2, 3.
- **Half-scaled zeros.** Because ζ(2s) sits in the denominator, poles occur at s = ρ/2 for zeros ρ of ζ. Under RH the non-trivial poles lie on Re
  s = 1/4, and the counting error is an explicit sum over zeros. Numerics at X = 10⁶: error −15.9 against X^{1/4} = 31.6. A reformulation, not a
  proof of RH.
- **Hecke twists.** Weighting by cos(kθ) with 4 | k gives a Hecke L-function of ℚ(i) of infinity type k (verified k = 4, 8 at s = 2, 3);
  hexagonal version has infinity type 6.
- **Area = Witten B₂.** The area series equals `ζ_{B₂}(s) / (6ˢ(1+2⁻²ˢ)ζ(4s))`. Witten's volume formula forces even values to be rational:
  **1/34** (s=2), **1437/1859138** (s=4), 20757175/968383680827 (s=6), checked to 16, 27, 44 digits. The residue at s = 1/2, via Perron's formula, gives the 1962
  **Lambek–Moser constant**. Literature searches found no prior statement of this identity or these values.
- **Negative/structural results.** Perimeter reduces to an alternating Euler double sum (no Witten/Euler-product collapse). The second moment
  `Σ_{n≤X} a(n)² ~ (H(1)/4) X log X`, H(1) ≈ 0.0857, is explicitly heuristic.

**Other threads in the folder (not the headline):** an honest *no* on Pythagorean-tree factoring (walking the tree is Fermat's √N search in
disguise; the catalog proves the reasons); a 3SUM–factoring barrier that was deflated and replaced by a class-restricted barrier; the exact
rank-2 lattice covering-radius formula (classical, Clark–Jagy, but apparently the first machine-checked development); a three-way model alignment
for algebraic circuits (vp vs vnp). Housekeeping and negative results, usefully honest.

---

## 3. Why should anyone care? Five significance points

**(a) A combinatorial tree turned out to be an analytic object.** Words in three letters, 3ᵏ nodes at depth k, hypotenuses growing like (3+2√2)ᵏ
— yet the tree's zeta function ignores all of that and obeys prime arithmetic. The layer-by-layer count predicts a convergence threshold log 3 /
log(3+2√2) ≈ 0.6232; the truth is 1. The branching is packaging; prime splitting in ℤ[i] is the content.
> **Analogy.** You can estimate a family's size by counting children per person, or read its DNA. Counting gave 0.6232; the DNA (unique
> factorization in ℤ[i]) gave 1. The formula is the DNA test proving the tree is a disguise for the square lattice.

**(b) Hidden arithmetic governs the counting errors.** The smooth count X/(2π) is classical geometry (Lehmer). The *error* is not noise: by
Perron's formula it is an explicit sum over the zeros of ζ, at half scale. Under RH it is O(X^{1/4+ε}). The fluctuations of a triangle count
carry the spectrum of the zeta zeros.
> **Analogy.** A bell's size sets how loud it is; its ringing reveals its shape, and the ringing frequencies are its spectrum. The counting
> function is the bell, the ζ zeros are the spectrum, the error term is the ringing. It translates RH into a statement about where poles may sit
> — it does not prove it.

**(c) A unification across number theory, lattices, and modular forms.** One tree has five readings: combinatorics (ternary words); algebraic
number theory (primitive Gaussian integers, Dedekind zeta, class number 1); analysis (Dirichlet series, residue); geometry (primitive lattice
points in a circle, Gauss-circle error); modular forms (the q-series is the weight-1 theta series of ℤ[i], level 4, and angle twists are Hecke
L-functions). Coincidence flagged as open: the square and hexagonal lattices — the two rings where everything closes — are exactly the two
equality cases of the sharp rank-2 covering-radius inequality.
> **Analogy.** A Rosetta Stone: the same inscription legible in five scripts. Or: the only two perfectly flat floor tilings, squares and
> hexagons, are the only two shapes under which the dictionary closes. Possibly a coincidence; possibly a clue.

**(d) It connects to the Langlands program and class numbers.** The class group measures how badly unique factorization fails; the
primitive-element zeta splits into a sum over the class group's characters — finite-order Hecke characters. The residue 12/(π√D) is blind to h;
the class number whispers in the finite values L_K(1,χ). Angle twists are Hecke L-functions of ℚ(i), the simplest (GL₁) objects in the Langlands
dictionary. `gln` already has Dedekind zetas, zero-free regions, Hecke characters with infinity type, functional equations, and class groups; it
lacks the analytic class-number formula and concrete ℤ[i]/ℤ[ω] instances. These identities hand it a concrete, self-contained test case.
> **Analogy.** Fourier analysis breaks a sound into pure tones: the class group is the set of allowed overtones, the class number counts them,
> and the character sum is the decomposition. The Langlands program is a proposed bridge between two continents; most crossings use heavy
> machinery, and this tree offers a bicycle path a student can walk.

**(e) Exact rational values from a triangle-counting series, and a 1962 constant recovered.** The area series at even exponents is rational
(1/34, 1437/1859138, …), because it is a Witten B₂ zeta over ζ(4s) and a 2-adic factor, and Witten's volume formula makes both pieces share the
same power of π. At s = 1/2 the residue, through Perron's formula, gives the Lambek–Moser constant 0.53134…, found in 1962 by another route; counts at X = 10⁸ give 5173 ≈
0.517√X, approaching it from below.
> **Analogy.** An infinite grocery bill that always comes out to a clean fraction under a strange weighting — and one fraction, after
> bookkeeping, equals a famous constant from 1962. It is a checksum validating the dictionary: two routes meet at the same number.

---

## 4. Steelman and honest deflation

### The strongest case that this matters (steelman)

- **A dictionary, not an isolated trick.** The same template handles hypotenuse, both legs, the hexagonal forest, every imaginary quadratic
  field, area, and twists; the failures (perimeter, Markoff) delineate *which* trees collapse.
- **It resolves a real puzzle.** The machine-checked abscissa 1 had no explanation and the natural heuristic said 0.6232. The closed form
  explains the threshold as the pole of ζ_{ℚ(i)} and derives 1/(2π) rather than conjecturing it.
- **Exact, falsifiable predictions.** Residue, continuation, rational area values, and Lambek–Moser are sharp claims that could have been false;
  the area/Witten-B₂ identity and rational values appear new.
- **A tractable formalization target.** The combinatorial/counting half is already sorry-free in Lean, `gln` has the analytic machinery, and the
  gap is a focused project. Completing it would place an elementary tree series and the analytic class number formula inside one proof assistant.
- **Pedagogically potent.** A student meets unique factorization, Euler products, class numbers, Hecke characters, and Witten zetas from one
  3–4–5 triangle. It opens concrete questions: which trees collapse, an explicit Manin–Peyre/Tamagawa instance, the primitive Gauss-circle error,
  class number 4, a second-moment theorem.

### The strongest case that it is a modest classical-style observation (deflation)

- **Every analytic ingredient is classical.** The central product appears in Martin, Hulse et al., Fukshansky, Nowak–Recknagel; the new step is
  reindexing from tree nodes to primitive Gaussian integers plus unit/parity bookkeeping. Each derivation is about half a page.
- **Standard bookkeeping elsewhere.** The class-group formula is character orthogonality plus Euler factors (elementary hand proof, not
  formalized; h = 1, 2, 3 evidence is numerical). The area identity is a change of variables (d = m−n) plus Möbius inversion; Witten's formula is
  cited, not proved; special values are numerically reconstructed (though rationality is solid given Witten).
- **No famous problem solved.** No proof of RH (the half-scaled poles are an equivalent translation, not a new technique for locating zeros);
  Hecke twists are GL₁, the simplest Langlands case, not GL₂ or an automorphic-form theorem; no new L-function; no algorithmic or cryptographic
  payoff (the folder's own analysis proves the tree is Fermat's method in disguise).
- **Novelty risk.** Half-page derivations from classical ingredients are often already known; a missing web hit is weak evidence for a short
  identity, and the main Euler product already has documented prior art. "First machine-checked" claims are the authors' own literature checks
  and are hedged.

### Bottom line: how big is it really?

**A solid, elegant research note and formalization seed — not a paradigm shift.** Best case: one or two short, well-received papers (or a fine
expository article), one or two formalized lemmas in the `gln`/Mathlib ecosystem, and a small research program on which enumerating trees have
L-factorizable height zetas. The area/Witten-B₂ identity is the jewel and would make a charming standalone note. It will not appear in the
*Annals*, unsettle working number theorists, or change how anyone attacks RH. Its value is conceptual, organizational, educational, and
programmatic.
> **Analogy.** Not a new planet — a well-drawn map of a small stretch of coastline showing that five towns everyone thought separate all sit on
> the same river. Useful to the people who live there, pleasing to everyone else, and a good base for a longer trip.

---

## 5. A 60-second pitch + glossary

**To a scientist or grant officer.** "Take Euclid's parametrization of Pythagorean triples and organize all primitive triples into the
Berggren–Barning–Hall tree. Its zeta function has a closed form in terms of the Dedekind zeta of ℚ(i), explaining the true convergence threshold
and the constant 1/(2π). The pattern repeats for all three sides, the hexagonal forest, and every imaginary quadratic field, where the class
group decomposes the series into Hecke L-functions. The area is built from a Witten zeta of root system B₂, yielding exact rational values (1/34,
1437/1859138, …) and reproducing the 1962 Lambek–Moser constant; poles sit at half the Riemann zeros, and angle twists are the simplest Hecke
L-functions. Deliverable: a tested template — one combinatorial tree, one ring, one L-function — plus a tractable formalization target inside the
Lean library `gln`. Modest, concrete, and checkable."

**To a friend, in one breath.** "Remember 3-4-5 triangles? A tree makes every primitive right triangle forever. I summed 1/hypotenuse^s over the
whole tree, the way the Riemann zeta sums 1/n^s. You'd guess the answer comes from how fast the tree branches — that gave a threshold of 0.62.
Surprise: the real threshold is 1, and the tree is secretly about primes in the square lattice of complex numbers. Then the legs, the hexagonal
version, every imaginary quadratic number system, and even the *area* turned out to be classical zeta objects — with exact fractions like 1/34
falling out of a triangle count and a 1962 constant reappearing. It does not prove Riemann and cannot break codes. It's a Rosetta stone."

**Glossary (10 terms).**
- **Dirichlet series** — an infinite sum Σ a(n)/nˢ; one analytic function encoding a whole sequence. Think "generating function" for arithmetic.
- **Euler product** — factorization of a Dirichlet series into one factor per prime. The bridge between a sum and prime factorization.
- **L-function** — a Dirichlet series with an Euler product and a functional equation, built from a character or representation; ζ is the
  simplest.
- **Dedekind zeta function** — the L-function of a number field, summing N(I)⁻ˢ over ideals; for ℚ(i) it equals ζ(s)L(s,χ₄). Its pole at 1
  carries the class number.
- **Hecke character** — a multiplicative character on ideals that may also depend on the archimedean angle/size. Angle twists here are the
  simplest Hecke characters.
- **Witten zeta function** — the sum over a root system/Lie algebra of (product of positive roots)⁻ˢ; even values are rational multiples of
  π-powers (Witten's volume formula).
- **Class group** — the finite abelian group measuring how far a ring of integers is from unique factorization; its elements are ideal classes.
- **Class number** — the size of the class group. h = 1 means unique factorization (ℚ(i), ℚ(ω)); h = 3 means three classes (ℚ(√−23)).
- **Abscissa of convergence** — the boundary to the right of which a Dirichlet series converges. The tree's is 1 (the naive guess was 0.6232).
- **Riemann Hypothesis** — every non-trivial zero of ζ(s) lies on Re s = 1/2. Here it says non-trivial poles of the triangle series lie on Re s =
  1/4 (denominator ζ(2s), modulo cancellations).

---

## 6. Three questions a layperson would ask

**"Did you prove the Riemann Hypothesis?"** No. The formula puts ζ(2s) in the denominator, so the poles sit at *half* the zeros' positions. One
can rephrase RH as "the non-trivial poles of a triangle-counting series lie on Re s = 1/4" (up to cancellations and harmless imaginary-axis
poles). That is a change of clothes, not new information about the zeros; a proof would still need to know where the zeros are.

**"Can this break encryption or factor big numbers?"** No. The folder's own analysis shows the Berggren tree is an information-neutral
re-encoding of the factor p, and walking it is Fermat's √N search in a ternary costume. This is analytic, structural math, not an algorithm. (See
`results/pythagorean-factoring-frontier.md` and `results/collision-factoring-barrier.md`.)

**"Is it actually new and proven, or just patterns in numbers?"** Both halves matter. The closed forms and later identities are hand-derived from
standard theorems and checked numerically to many digits; combinatorial, abscissa, and counting parts are sorry-free Lean; the general
class-group theorem has a hand proof, not yet formalized; Witten's rationality is cited; the second-moment constant is heuristic; and the central
Euler product is documented prior art. Fair description: **new packaging of classical ingredients, solid at the level of derivation and numerics,
not yet peer-reviewed or fully formalized.** The folder's unusual virtue is labelling which claim is which.

---

*If you remember one sentence: a 1934 tree of triangles turned out to be a classical arithmetic object in disguise, and pulling that thread
produced a tidy family of exact identities, one genuinely surprising Witten-zeta appearance, and a promising small formalization target — a
graceful research note, not a revolution.*


