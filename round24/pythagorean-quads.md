# Round 24 — Higher-dimensional Pythagorean quadruples `a²+b²+c²=d²`

**Date:** 2026-12-31 (round 24, direction 5).
**Script:** `../experiments/pythagorean_zeta_round24_quads.py`
**Output:** `../experiments/output_round24_quads.txt`.
**Read first:** `suggested-directions.md` (direction 5), `../results/berggren-zeta-closed-form.md`,
`../round15/theta-lattices.md`, `../round10/eisenstein-witten.md`, `../round9/witten-so5.md`.
**Scope:** exploratory algebra/analysis/numerics; `~/lean` was never modified. A grep of
`~/newmath` found no existing Pythagorean-quadruple or Hurwitz-quaternion work beyond the
direction note itself.

## 0. Verdict in one box

1. **Parametrization (classical Euler/quaternion/spinor).**
   ```
   a = 2(mn−pq),  b = 2(mp+nq),  c = m²+q²−n²−p²,  d = m²+n²+p²+q²
   ```
   satisfies `a²+b²+c²=d²` (write `X=m²+q²`, `Y=n²+p²`; then `a²+b²=4XY`,
   `c=X−Y`, so `a²+b²+c²=(X+Y)²=d²`). Every primitive solution has `d` odd and exactly one
   of `a,b,c` odd; after permutation take `c` odd. Then, with
   `v = (m+iq, n−ip) ∈ Z[i]²`, the formula is the rank-one Hermitian matrix
   `H/2 = v v*`, `H = [[d+c, a+ib],[a−ib, d−c]]`, and `d=|v₁|²+|v₂|²`.
   **Primitivity criterion:** the output is primitive iff `gcd_{Z[i]}(m+iq,n−ip)` is a
   unit **and** `d` is odd. Rational `gcd(m,n,p,q)=1` is *not* enough: the hidden factor can
   be a split Gaussian prime (example `(−4,−4,−3,−2) ↦ (20,40,−5,45)`, Gaussian gcd norm 5).
   Each c-odd primitive solution has exactly **4** preimages (multiplication of `v` by
   `{±1,±i}`), hence `8 g(d)` primitive parameter tuples at height `d`.
2. **Exact primitive count and Dirichlet series.** For odd `d`,
   ```
   P(d) := #{(a,b,c) ordered/signed, a²+b²+c²=d², gcd(a,b,c,d)=1} = 6 g(d),
   ```
   with `g` multiplicative: `g(2)=0`, `g(p^a)=p^{a-1}(p−1)` for `p≡1 (4)`,
   `g(p^a)=p^{a-1}(p+1)` for `p≡3 (4)`; `P(d)=0` for even `d`. The all-solution and
   primitive height zetas are exactly
   ```
   F(s) := Σ_{d≥1} r₃(d²) d^{−s} = 6 ζ(s−1) ζ(s) (1−2^{1−s}) / β(s)
   Z(s) := Σ_{d odd} P(d) d^{−s}     = 6 ζ(s−1) (1−2^{1−s}) / β(s),
   ```
   where `β(s)=L(s,χ_{−4})` is Dirichlet beta. The primitive restriction divides by
   `ζ(s)` (linear scaling of height), and cancels the numerator `ζ(s)` completely.
3. **Analytic shape.** `Z` has a simple pole at `s=2` with residue `3/β(2)=3/G`
   (`G` = Catalan), poles at the nontrivial zeros of `β` (under GRH for `β`, `Re s=1/2`),
   zeros at `s=1`, at `s=1−2πik/log 2` (`Re=1`), and at shifted Riemann zeros `s=1+ρ`
   (`Re=3/2` under RH). The seemingly trivial zeros at negative odd integers cancel the
   trivial zeros of `β`. Special values: `Z(3)=24/π`, `Z(5)=96/(5π)`, `Z(4)=21/4·ζ(3)/β(4)`;
   `Z(0)=1`, `Z(−2)=7/10`.
4. **Group action / tree.** The integral Lorentz group `O(3,1;Z)` acts through
   `H ↦ gHg*` with `g ∈ GL₂(Z[i])` preserving the Hermitian parity lattice. Generators
   (Gaussian shears with `u∈(1+i)Z[i]` plus signed permutations of `a,b,c`) connect **all
   2886 primitive solutions with `d≤41` into one component**. The Gaussian Euclidean
   algorithm/class number one explains the absence of ideal-class branches; there is no
   ternary Berggren tree, and the action has cycles (13 distinct small neighbours of the
   root `(0,0,1,1)`).
5. **BSD/elliptic link: not present.** `θ_{Z³}=θ₃(q)³=Σ r₃(n)q^n` is weight `3/2`
   Eisenstein (`r₃(n)=12H(4n)`); its Shimura lift is weight 2 Eisenstein, not cusp. Our
   series uses square indices `n=d²` (nonfundamental discriminants `−4d²`) and collapses to
   explicit class numbers, not central values of elliptic curve L-functions. Waldspurger
   applies to weight-3/2 cusp forms at fundamental discriminants; BSD is not encoded here.
   A concrete check (`E: y²=x³−x`, conductor 32) gives `L(E,1)=Γ(1/4)²/(8√(2π))`, a CM
   period unrelated to `Z(s)`. Any BSD claim from direction 5 is unsupported.

## 1. Parametrization, primitivity, 2-adic cases

**Spinor proof of converse.** For a primitive solution with `c` odd (so `a,b` even),
```
H = [[d+c, a+ib],[a−ib, d−c]],  det H = d²−c²−a²−b² = 0,
```
and the parity condition `H₁₁≡H₂₂ (mod 2)` defines the integral lattice `L ≅ Z^{3,1}`.
Then `M=H/2` is a primitive rank-one Hermitian matrix over `Z[i]`; unique factorization
in `Z[i]` (a Euclidean domain, class number 1) writes `M=v v*` with primitive
`v=(z,w)∈Z[i]²`, unique up to `{±1,±i}`. Writing `z=m+iq`, `w=n−ip` gives
`a+ib=2z\bar w`, `c=|z|²−|w|²`, `d=|z|²+|w|²`, exactly the displayed formula. Conversely,
any `v=(m+iq,n−ip)` with Gaussian gcd 1 and odd norm `d` yields a primitive output; if
`v` has a nonunit Gaussian common divisor `h`, then `M=N(h) M₀` and the rational integer
`N(h)` divides `a,b,c,d`.

**Parity / 2-adic cases.** Mod 8, an odd square is `1`; if `d` is odd and `a,b,c` were all
odd, `a²+b²+c²≡3 (mod 8)≠d²≡1`; if exactly two are odd the sum is `2 (mod 4)`. Hence
exactly one of `a,b,c` is odd. If `d` is even, `4|d²` forces `a,b,c` all even, so no
primitive solution has even height. In parameters, `d=m²+n²+p²+q²` is odd iff an odd
number of `m,n,p,q` are odd (1 or 3 of them).

**Counts.** Ordered signed primitive solutions `P(d)=6g(d)`; for each `d`, coordinate
permutations distribute `P(d)` equally among the three odd-coordinate positions
(`P(d)/3 = 2g(d)` each), and each c-odd solution has 4 parameter preimages, giving
`4·P(d)/3 = 8g(d)` primitive parameter tuples. Direct enumeration for odd `d≤101`
(17,094 solutions) matched `P(d)=6g(d)` for every `d`; all 5,698 c-odd solutions were
covered by the parametrization with multiplicity exactly 4. Sample:
```
d     1   3   5   7   9  15  21  25  45  63  75  99
P(d)  6  24  24  48  72  96 192 120 288 576 480 864
```

## 2. Dirichlet series, class numbers, poles and special values

**Square-index multiplicativity.** Let `r₃(N)` be the number of ordered signed
representations of `N` by three squares. Direct enumeration for `d≤80` confirms
```
r₃(d²) = 6 f(d),   f multiplicative:
f(2^a)=1;  f(p^a)=p^a (p≡1 mod 4);  f(p^a)=((p+1)p^a−2)/(p−1) (p≡3 mod 4).
```
For `d` odd, `r₃(d²)=12 H(4d²)` (`H` the Hurwitz class number), so
`H(4d²)=f(d)/2`; e.g. `H(4)=1/2`, `H(36)=5/2`, `H(100)=5/2`, `H(196)=9/2`,
`H(324)=17/2`. This is the nonfundamental-discriminant class-number formula in
multiplicative form (class numbers of `−4d²` have explicit conductor local factors).

**Euler product derivation.** Since `r₃(d²)=6f(d)` is multiplicative,
```
F(s)/6 = (1−2^{−s})^{−1} ∏_{p≡1(4)} (1−p^{1−s})^{−1}
       × ∏_{p≡3(4)} (1+p^{−s}) / [(1−p^{1−s})(1−p^{−s})].
```
Using `∏_{p≡3(4)}(1+p^{−s})/(1−p^{−s}) = ζ(s)(1−2^{−s})/β(s)` and
`∏_p (1−p^{1−s})^{−1}=ζ(s−1)` gives
```
F(s)=6 ζ(s−1) ζ(s) (1−2^{1−s}) / β(s).
```
Any solution is `k` times a primitive solution of height `d/k`, so
`Σ_{d|n}P(d)=r₃(n²)` (checked for `n≤399`), i.e. `F(s)=ζ(s)Z(s)` with `Z(s)=Σ_{d odd}P(d)d^{−s}`:
```
Z(s)=F(s)/ζ(s)=6 ζ(s−1)(1−2^{1−s}) / β(s).
```
Local factors of `Z`: `p=2`: 1; `p≡1(4)`: `(1−p^{−s})/(1−p^{1−s})`;
`p≡3(4)`: `(1+p^{−s})/(1−p^{1−s})`; verified symbolically to order 7 for several primes.

**Poles, zeros, residues.**
- `Res_{s=2}Z(s)=3/β(2)=3/G=3.2752321911…`; summatory
  `Σ_{d≤X}P(d) ~ (3/(2G))X²`, `3/(2G)=1.6376160956…`.
- `F` has only the pole at `s=2` (residue `ζ(2)·3/G=π²/(2G)=5.3875410080…`);
  at `s=1` the zero of `1−2^{1−s}` cancels the `ζ(s)` pole, so `F(1)=−12 log 2/π` is finite.
- `Z` poles: `s=2`, and zeros of `β(s)` in `0<Re s<1` (simple expected; on `Re=1/2` under
  GRH for `β`). `β` has trivial zeros at negative odd integers, where `ζ(s−1)` also has
  trivial zeros (`s=1−2n`); the ratio is regular there (`Z(0)=1`, `Z(−2)=7/10`,
  `lim_{s→−1}Z(s)=0.9398932…`).
- `Z` zeros: `s=1`; `s=1−2πik/log 2`, `k∈Z\{0}` (`Re=1`); and `s=1+ρ` for nontrivial
  zeros `ρ` of `ζ` (`Re=3/2` under RH). The poles at `β` zeros are *not* scaled Riemann
  zeros; the shifted ζ zeros are zeros, not poles.
- Numerical direct sums of `6g(d)d^{−s}` to `d≤200000` match `Z(4)` to `4.1×10^{−11}`
  and `Z(6)` to `5×10^{−22}`; at `s=3`, `(24/π−partial)·N → 3/G` (the tail law from the
  `s=2` pole).

**Exact special values.**
```
Z(3)=24/π,        Z(5)=96/(5π),        Z(4)=21/4·ζ(3)/β(4),
Z(6)=93/16·ζ(5)/β(6),   Z(0)=1,   Z(−2)=7/10.
```
Odd `s≥3` give rational multiples of `1/π` because `ζ(2k)` and `β(2k+1)` are rational
multiples of `π^{2k}` and `π^{2k+1}`; even `s` involve `ζ(odd)/β(even)` (Catalan-like
constants, not known elementary). `F(3)=24ζ(3)/π`.

**Comparison with the round-15 theta-lattice framework.** For an even lattice `L`,
primitive norm-index zeta is `Z_L(s)/ζ(2s)` (quadratic scaling of vectors); for `E₈`,
`Z_L=240ζ(s)ζ(s−3)`, giving scaled zeros `ρ/2` on `Re=1/4`. Here the height is the linear
radius `d`, not the norm `d²`; `r₃(n)` is not multiplicative in general, but the
square-index subsequence `r₃(d²)` is, and primitive restriction divides by `ζ(s)` (not
`ζ(2s)`). The resulting exact ratio `ζ(s−1)/β(s)` has a `β` denominator rather than a
`ζ(2s)` or `ζ(s)ζ(s−1)` product; it is closer to `D₄`/`E₈` multiplicativity but with an
odd Dirichlet L-function in the denominator. No new "rational-scale" zeros/poles appear;
the analytic structure is entirely the pair `ζ(s−1)` and `1/β(s)` (class number of the
Gaussian field/`−4d²` family).

## 3. Hurwitz/quaternion tree and the integral Lorentz action

Coordinate changes preserving `Q(a,b,c,d)=a²+b²+c²−d²` are `O(3,1;Z)`. Via
`H=[[d+c,a+ib],[a−ib,d−c]]` with `det H=−Q`, the identity component corresponds to
`g∈GL₂(Z[i])`, `det g` a unit, acting by `H↦gHg*`, with the mod-2 parity condition
`H₁₁≡H₂₂` selecting an index-3 congruence subgroup of `SL₂(Z[i])` (mod `(1+i)`, only
`I` and the swap survive). The spinor fiber is `v` modulo Gaussian units; since `Z[i]`
is Euclidean (class number 1), there is no ideal-class obstruction, and shears with
`u∈(1+i)Z[i]` plus signed permutations implement Gaussian reduction.

Computational test on all primitive solutions with `d≤41` (2,886 vertices):
typed generator edges (Gaussian shears for `u∈{±1±i, ±2, ±2i}` and all 48 signed
permutations of `a,b,c`) give **1 connected component**; 155,024 directed generator edges
(including loops/multiplicities), root `(0,0,1,1)` has 13 distinct neighbours with `d≤41`
(e.g. `(±1,0,0,1)`, `(2,±2,−1,3)`). Thus the action is a single orbit with cycles, not a
free ternary Berggren tree; the analogous "tree" exists only after choosing a reduction
rule (a spanning tree of a highly non-free group action). This is consistent with
`Z[i]` class number one; Hurwitz/Lipschitz quaternion units (`24` units) give the same
finite symmetry/fiber picture, and no multiple Hurwitz class-number-one branches appear.
For the binary Berggren case the tree is a fundamental domain for a subgroup of
`PSL₂(Z)`; here the rank-4 Lorentz lattice has a higher-rank arithmetic group with
relations/cycles, so no exact "tree zeta = closed form" analogue of the binary `Z(s)`
identity is expected beyond the orbit-counting series already obtained.

## 4. Modular forms, Shimura/Waldspurger and the BSD question

- `θ_{Z³}(q)=θ₃(q)³=1+6q+12q²+8q³+6q⁴+…` is a weight-`3/2` modular form on `Γ₀(4)`
  with `r₃(n)=12H(4n)`; it is holomorphic **Eisenstein** (the cusp space at this level is
  trivial). Its Shimura lift is therefore weight-2 Eisenstein, not the L-function of an
  elliptic curve. The "weight 3/2 ↔ weight 2" correspondence for central L-values
  (Waldspurger) requires a weight-3/2 **cusp** form and Fourier coefficients at
  fundamental discriminants.
- Our Dirichlet series is the square-index specialization `n=d²`, i.e. nonfundamental
  discriminants `−4d²`; there `r₃(d²)` becomes the elementary multiplicative `6f(d)`
  above. No cusp form or elliptic curve L-value is produced.
- The exact denominator is `β(s)=L(s,χ_{−4})`, a Dirichlet L-function of an odd character
  mod 4 with gamma factor `Γ((s+1)/2)` and functional equation `s↔1−s`; an elliptic
  curve weight-2 L-function has `Γ(s)Γ(s−1)` and `s↔2−s`. Their zeros live on different
  critical lines (`Re=1/2` vs `Re=1`), so the poles of `Z` are not elliptic zeros.
- Concrete sanity check: for `E:y²=x³−x` (conductor 32, CM by `Z[i]`),
  PARI gives `L(E,1)=0.655514388573030… = Γ(1/4)²/(8√(2π))` (CM period, rank 0).
  This constant is unrelated to `Z(3)=24/π`, `Z(4)`, or `G=β(2)=0.915965594…`; it is the
  same `Γ(1/4)²` period seen in round 9 for `B₂`, not a value of the quadruple series.
- Honest possibility/limits: one could twist the quadruple problem by a weight-2 cusp
  form or introduce a genuinely ternary cusp theta form (Tunnell/Waldspurger style), but
  that is a different construction; for `a²+b²+c²=d²` the theta series is Eisenstein and
  the exact identity is class-number/Dirichlet-L theory only. **No BSD/elliptic L-value
  link is supported by these identities.**

## 5. Reproduce and caveats

```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round24_quads.py > experiments/output_round24_quads.txt
```

Finite checks: `P(d)` vs direct enumeration for `d≤101`; `r₃(d²)` for `d≤80`;
parametrization coverage/multiplicity for norm `≤101`; group connectivity for `d≤41`;
Dirichlet partial sums to `d≤200000`; Euler factors to order 7. The exact Dirichlet
identities are proved algebraically (Euler product + class-number multiplicativity); the
residue/pole list assumes simplicity/non-cancellation of zeros of `β` (GRH for `β` only
locates them on `Re=1/2`). Group transitivity is verified computationally on `d≤41` and
explained by `Z[i]` Euclidean/class-number-one reduction; no formal Lean verification was
attempted.
