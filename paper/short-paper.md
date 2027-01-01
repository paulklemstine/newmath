# Zeta functions of Pythagorean trees: sides, areas, and class-group characters

*Draft — 2026-12-29. Work in progress; all "new" results are hand derivations plus
numerical verification unless marked formalized.*

## Abstract

We study Dirichlet series attached to two classical enumerating trees of primitive
integer triangles: the Berggren (Barning–Hall) tree of Pythagorean triples and
Zimhoni's forest of Eisensteinian (60°/120°) triples. We show that the tree zeta
functions of all three sides collapse to classical arithmetic objects: the hypotenuse of
the Berggren tree gives a quotient of the Dedekind zeta function of ℚ(i), and the two
legs give quotients of `ζ(s)²/ζ(2s)`. Turning to imaginary quadratic fields, we prove a
general class-group character decomposition for the primitive-element zeta function
`P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ ∈ Cl(K)^∨} L_K(s,χ)` and deduce that its residue
`12/(π√|D_K|)` is independent of the class number. Finally we show that the Dirichlet
series of areas of primitive Pythagorean triples is a Witten zeta function of root
system B₂, which by Witten's volume formula forces its even values to be rational; the
first values are `Z_Δ(2) = 1/34` and `Z_Δ(4) = 1437/1859138`. An angle twist of the
hypotenuse series gives Hecke L-functions of ℚ(i) of infinity type `k`, and the poles of
the tree zeta function sit at half the positions of the zeros of ζ. The closed-form
identity for the Berggren series has been formalized in Lean 4
(`BerggrenZeta.berggren_closed_form`).

---

## 1. Introduction

Let `(a,b,c)` be a primitive Pythagorean triple with `a` odd. Berggren (1934), Barning
(1963) and Hall (1970) showed that all such triples are generated exactly once from
`(3,4,5)` by the three matrices of the Barning group. Equivalently, using Euclid's
parametrisation, the seeds are pairs `(m,n)` with `m > n > 0`, `gcd(m,n)=1`,
`m + n` odd; the three moves are
`s₀(m,n)=(2m−n,m)`, `s₁(m,n)=(2m+n,m)`, `s₂(m,n)=(m+2n,n)`.

The tree carries a natural size function: the hypotenuse `c = m² + n²`. In this paper we
study the associated Dirichlet series
```
Z(s) = Σ_{w} c(w)^{-s},
```
the sum being over all nodes `w` of the tree (equivalently all seeds), together with its
leg, area, angle and class-number relatives.

The naive "layer heuristic" for the tree — `3^k` nodes at depth `k`, largest hypotenuse
≍ `(3+2√2)^k` — predicts an abscissa of convergence
`log 3 / log(3+2√2) ≈ 0.6232`. Earlier work in the Lean catalog
(`BerggrenZetaAbscissa.lean`) proved the true abscissa is `1` and refuted the prediction.
The results here explain why: the tree's series is a quotient of the Dedekind zeta
function of ℚ(i). The branching is packaging; prime arithmetic is the content.

### Summary of results

1. **Tree zeta function.** For `Re s > 1`,
   ```
   Z(s) = ½ ( ζ(s) L(s,χ₄) / ((1+2^{-s}) ζ(2s)) − 1 ),
   ```
   where `χ₄` is the non-principal character mod 4. In particular
   `Z(s)` has a simple pole at `s=1` with residue `1/(2π)`, and extends meromorphically
   to `Re s > 1/2` with only that pole there.
2. **Legs.** With `Z_a(s) = Σ (m²−n²)^{-s}` and `Z_b(s)= Σ (2mn)^{-s}` over seeds,
   ```
   Z_a(s) = ½ ( (1−2^{-s})/(1+2^{-s}) · ζ(s)²/ζ(2s) − 1 ),
   Z_b(s) = 2^{-2s} ζ(s)² / ((1+2^{-s}) ζ(2s)).
   ```
   Both have double poles at `s=1` with leading coefficient `1/π²`.
3. **Twists.** For any Dirichlet character ψ,
   ```
   Z_ψ(s) := Σ_{c>1} a(c) ψ(c) c^{-s}
           = ½ ( L(s,ψ) L(s,ψχ₄) / ((1+ψ(2)2^{-s}) L(2s,ψ²)) − 1 ),
   ```
   where `a(c) = 2^{ω(c)-1}` for `c>1` admissible (all prime factors `≡1 mod 4`), else 0.
   For `4|k`, the angle-twisted series `Σ_w cos(kθ(w)) c(w)^{-s}` is a Hecke L-function
   of ℚ(i) of infinity type `k`.
4. **Eisensteinian forest.** For Zimhoni's forest of 60°/120° triangles,
   ```
   W_E(s) = Σ_{m>n>0, gcd=1, m≢n (3)} (m²+mn+n²)^{-s}
          = ½ ( ζ(s) L(s,χ_{−3}) / ((1+3^{-s}) ζ(2s)) − 1 ).
   ```
5. **Class-group theorem.** For every imaginary quadratic field `K`,
   ```
   P_K(s) := Σ_{z ∈ O_K\{0} primitive} N(z)^{-s}
           = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s,χ),
   ```
   where `χ` runs over the class-group characters. Consequently
   `Res_{s=1} P_K(s) = 12/(π√|D_K|)` is independent of `h_K` and `w_K`.
6. **Area = Witten B₂.** The area `Δ = mn(m²−n²)` of the triangle at seed `(m,n)`
   satisfies
   ```
   Z_Δ(s) := Σ_{seeds} Δ^{-s}
           = ζ_{B₂}(s) / (6^s (1+2^{-2s}) ζ(4s)),
   ```
   where `ζ_{B₂}` is the Witten zeta function of root system B₂. Hence
   `Z_Δ(2k) ∈ ℚ` for all `k`; `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138`,
   `Z_Δ(6)=20757175/968383680827`. The residue at `s=1/2` recovers the Lambek–Moser
   constant `Γ(1/4)²/(√2 π^{5/2})`.
7. **Half-scaled zeros.** The poles of `Z` are `s=1`, the points `ρ/2` for zeros `ρ` of
   ζ, and the poles of `(1+2^{-s})^{-1}` on `Re s=0`. Under RH the non-trivial poles lie
   on `Re s = 1/4`; the associated explicit formula gives the counting error.
8. **Second moment.** Writing `a(n)=2^{ω(n)-1}` on admissible `n`,
   `Σ_{n≤X} a(n)² ~ (H(1)/4) X log X` with
   `H(1)=∏_{p≡1}(1+2p^{-1}−3p^{-2}) ∏_{p≡3}(1−p^{-1})² · (1/2)² = 0.08566529537…`.
9. **Formalization.** The identity of (1) for the arithmetic series `T(s)=2Z(s)+1` is
   formalized in Lean 4 as `BerggrenZeta.berggren_closed_form`
   (`lean/berggren-zeta/`), with no `sorry` and only standard axioms.

---

## 2. The Berggren tree and its zeta function

### 2.1 Seeds and the Gaussian-integer dictionary

Let `S` be the set of seeds `(m,n)`: `m > n > 0`, `gcd(m,n)=1`, `m+n` odd. The tree
bijection (Barning–Hall) identifies `S` with the node set, and `c(m,n)=m²+n²`.

Associate to `(m,n)` the primitive Gaussian integer `z = m + ni`. Its norm is `c`, its
real and imaginary parts are coprime, and its norm is odd. Conversely, every primitive
Gaussian integer of odd norm other than the four units `±1,±i` determines a seed via
`(Re z, Im z)`, up to the eight elements of the dihedral group of the square. Therefore,
writing `S_0(s) = Σ_{z∈ℤ[i], gcd(Re z,Im z)=1, N(z) odd} N(z)^{-s}`:
```
S_0(s) = 4 + 8 Z(s).
```

### 2.2 Euler product and specialisation

Unique factorization in ℤ[i] gives the Euler product
```
S_0(s) = 4 · ∏_{p≡1 (4)} (1 + p^{-s})/(1 − p^{-s}).
```
(At a split prime `p = ππ̄`, a primitive z is divisible by powers of at most one of
`π, π̄`; inert primes and `1+i` do not occur because the norm is odd.) Hence
`2Z(s)+1 = ∏_{p≡1 (4)} (1+p^{-s})/(1−p^{-s})`.

On the other hand, using the Euler products for `ζ(s)`, `L(s,χ₄)` and `ζ(2s)`:
```
ζ(s)L(s,χ₄)/ζ(2s) = (1+2^{-s}) · ∏_{p≡1 (4)} (1+p^{-s})/(1−p^{-s}).
```
Combining gives Theorem 1.1 of the summary. We also note the equivalent form
`2Z(s)+1 = ζ_{ℚ(i)}(s)/((1+2^{-s})ζ(2s))`, where `ζ_{ℚ(i)}=ζ L(·,χ₄)`.

### 2.3 Residue, continuation, and poles

At `s=1`, `ζ(s) ~ 1/(s−1)`, `L(1,χ₄)=π/4`, `ζ(2)=π²/6`, so
```
Res_{s=1} Z(s) = ½ · (π/4)/((3/2)(π²/6)) = 1/(2π).
```
The numerator `ζ(s)L(s,χ₄)` is meromorphic on ℂ, the factor `1+2^{-s}` vanishes only
on `Re s=0`, and `ζ(2s)` has no zeros for `Re s>1/2`. Hence `Z` extends meromorphically
to `Re s>1/2` with a single simple pole at `s=1`. Its remaining poles in the plane are
located at `s=ρ/2` (`ρ` a zero of ζ) and `s=−(2m+1)πi/ln 2`.

---

## 3. The legs

Write `a = m²−n²`, `b = 2mn`. We use the substitutions `u=m−n`, `v=m+n` for `a`, and
work directly in `(m,n)` for `b`.

**Odd leg.** The map `(m,n) ↦ (u,v)` bijects seeds with `{1 ≤ u < v, u,v odd,
gcd(u,v)=1}`, and `a=uv`. The ordered sum over odd coprime pairs factorises by Möbius
inversion:
```
Σ_{u,v odd, gcd=1} (uv)^{-s}
  = (Σ_{d odd} μ(d) d^{-2s}) (Σ_{u odd} u^{-s})²
  = ((1−2^{-s})/(1+2^{-s})) ζ(s)²/ζ(2s).
```
Since the diagonal contributes only `(1,1)`, `Z_a = ½(S−1)`.

**Even leg.** Here `b=2mn`. Let `U(s)=Σ_{m,n≥1, m+n odd, gcd=1} (mn)^{-s}`. The
parity condition excludes the diagonal, so `U=2Σ_{m>n}` and `Z_b=2^{-s}U/2`. Möbius
inversion gives
```
U(s) = 2^{1−s} ζ(s)² / ((1+2^{-s}) ζ(2s)).
```
Hence the formula in the summary. Both `Z_a, Z_b` have double poles at `s=1` with
leading coefficient `1/π²`.

**Remark (split vs anisotropic forms).** The three sides are three binary quadratic
forms in the seed: `c=m²+n²` (anisotropic; norm of ℚ(i)), `a=m²−n²` and `b=2mn`
(split). The anisotropic form gives a Dedekind zeta function; the split forms give
`ζ(s)²/ζ(2s)`. This is the classical dichotomy for zeta functions of binary quadratic
forms (prehomogeneous vector spaces). The angle is the only invariant that does not
reduce to these.

---

## 4. Twists and Hecke L-functions

Let `a(n)=2^{ω(n)−1}` for `n>1` with all prime factors `≡1 mod 4`, and `a(n)=0`
otherwise; then `Z(s)=Σ_{n>1} a(n)n^{-s}`, and `b(n)=2^{ω(n)} = 2a(n)` is
multiplicative with `b(p^e)=2` (`e≥1`) at split primes.

**Dirichlet twists.** For a Dirichlet character ψ:
```
Z_ψ(s) = Σ_{n>1} a(n)ψ(n)n^{-s}
        = ½ ( L(s,ψ)L(s,ψχ₄)/((1+ψ(2)2^{-s})L(2s,ψ²)) − 1 ).
```
Proof: the local factor of `2Z_ψ+1` at `p≡1` is `(1+ψ(p)p^{-s})/(1−ψ(p)p^{-s})`; at
`p≡3` it is `1`; at `p=2` it is `1+ψ(2)2^{-s}`. The right-hand side has the same local
factors at `p≡1` and `p≡3`, and at `p=2` its factor is `1+ψ(2)2^{-s}` from the ratio
`L(2s,ψ²)` to `L(s,ψ)L(s,ψχ₄)`.

**Angle twists (Hecke L-functions).** For a seed `(m,n)` let `θ = arg(m+ni) ∈ (0,π/4)`.
For `k ∈ 4ℤ` put `ψ_k` for the Hecke character of ℚ(i) of infinity type `k` with
conductor 1 (well defined since `4|k` kills the unit group `μ₄`). Then
```
Σ_{w} cos(k θ(w)) c(w)^{-s}
  = ½ ( L(s,ψ_k) · (1 − e^{iπk/4}2^{-s}) / ((1−2^{-2s}) ζ(2s)) − 1 ).
```
This is obtained by summing `ψ_k(z) N(z)^{-s}` over primitive odd-norm Gaussian integers
(for `4|k` the character is invariant under units) and comparing Euler factors. The
analogous identity for `K=ℚ(√−3)` with `6|k` was verified for `k=6`.

---

## 5. The Eisensteinian forest

Zimhoni (2020) showed that primitive Eisensteinian triangles (with a 60°/120° angle)
are generated by a forest with two roots `(7,8,5)`, `(13,15,7)` and five matrices. Their
seeds are `m>n>0`, `gcd(m,n)=1`, `m≢n (mod 3)`, with "hypotenuse" `c=m²+mn+n²` (the
norm of `m−nω` in ℤ[ω], ω=e^{2πi/3}). We prove
```
W_E(s) = Σ (m²+mn+n²)^{-s} = ½ ( ζ(s)L(s,χ_{−3})/((1+3^{-s})ζ(2s)) − 1 ).
```
Indeed, in ℤ[ω] the units have order 6; the primitive-element zeta is
`6 ζ_{ℚ(√−3)}/ζ(2s)`. In the 30° wedge (a fundamental domain for the hexagonal lattice),
the norm-3 boundary orbit contributes `6·3^{-s}` while each generic orbit has 12
elements. Removing multiples of the ramified prime `1−ω` (the condition `m≢n mod 3`)
removes the local factor `1+3^{-s}` and yields the formula.

---

## 6. Primitive element zetas of imaginary quadratic fields

Let `K` be an imaginary quadratic field with ring of integers `O_K`, discriminant `D_K`,
`w_K` units and class number `h_K`. An element `z∈O_K\{0}` is *primitive* if it is not
divisible by any rational integer `>1`. Define
```
P_K(s) = Σ_{z primitive} N(z)^{-s}.
```

**Theorem 6.1.** For `Re s > 1`,
```
P_K(s) = (w_K/(h_K ζ(2s))) · Σ_{χ∈Cl(K)^∨} L_K(s,χ).
```

**Proof.** Every nonzero principal ideal has `w_K` generators, so
`P_K = w_K Σ_{principal primitive I} N(I)^{-s}`. Character orthogonality
`1_{[I]=1} = h_K^{-1} Σ_χ χ(I)` gives `P_K = (w_K/h_K) Σ_χ S_χ`, where
`S_χ(s)=Σ_{primitive ideals} χ(I)N(I)^{-s}`. For a class-group character `χ`:

- at a split prime `p=𝔭𝔭̄`, primitive ideals have valuations `(a,0)` or `(0,b)`;
  the local factor is `1 + t/(1−t) + t̄/(1−t̄) = (1−p^{-2s})/((1−t)(1−t̄))` with
  `t=χ(𝔭)p^{-s}`, which is `(1−p^{-2s}) L_{p}(s,χ)`;
- at an inert prime `p`, `(p)` is prime and `χ((p))=1`; primitivity excludes `(p)|I`,
  giving local factor `1 = (1−p^{-2s}) L_p(s,χ)`;
- at a ramified prime `p`, `(p)=𝔭²` with `N𝔭=p`; since `𝔭²` is principal,
  `χ(𝔭)²=1`, so `χ(𝔭)=±1`. Primitivity allows `v_𝔭 ∈ {0,1}`, giving
  `1+χ(𝔭)p^{-s}`; and `(1−p^{-2s})L_p(s,χ) = (1−p^{-2s})/(1−χ(𝔭)p^{-s}) =
  1+χ(𝔭)p^{-s}`.

Thus `S_χ = L_K(s,χ)/ζ(2s)`, proving the theorem. ∎

**Corollary 6.2.** `Res_{s=1} P_K(s) = 12/(π√|D_K|)`, independent of `h_K` and `w_K`.
The class number is encoded in the finite values `L_K(1,χ)` of the non-trivial
characters.

**Examples.** For `h=1`: `P_K = w_K ζ_K/ζ(2s)`. For `h=2` with `D=d₁d₂` (genus theory),
`P_K = [ζ_K + L(s,χ_{d₁})L(s,χ_{d₂})]/ζ(2s)` (verified for `D=−20,−15,−24`). For
`D=−23`, `Cl=C₃` and `P_K = (2/3)(ζ_K + 2L(s,χ))/ζ(2s)` with an order-3 Hecke character
(verified at `s=2,3`). For `h=4`, verified for `D=−56` and `D=−39` (`C₄`) and `D=−84`
(`C₂×C₂`).

---

## 7. The area is a Witten zeta function of B₂

The area of the triangle at seed `(m,n)` is
```
Δ = mn(m²−n²) = d · n · (d+n) · (2n+d),      d=m−n.
```
The four linear forms `d, n, d+n, 2n+d` are the positive roots of the root system B₂
(`so(5)`) evaluated at the weight `(d,n)`. Let
`A_all(s) = Σ_{m,n≥1} [mn(m+n)(m+2n)]^{-s}`; the Witten zeta function is
`ζ_{B₂}(s)=6^s A_all(s)`.

**Theorem 7.1.** For `Re s > 1`,
```
Z_Δ(s) := Σ_{seeds} Δ^{-s} = A_all(s)/((1+2^{-2s}) ζ(4s))
       = ζ_{B₂}(s)/(6^s (1+2^{-2s}) ζ(4s)).
```
**Proof.** Seeds correspond to `d` odd, `n≥1`, `gcd(d,n)=1`. If `g=gcd(d,n)` then
`Δ = g⁴ · Δ(d/g,n/g)`, hence Möbius inversion over odd `g` gives
`Z_Δ(s) = A_odd(s)/((1−2^{-4s})ζ(4s))`, with `A_odd` the sum over odd `d`. For even
`d=2e` one has `Δ(2e,n)=4 Δ(e,n)`, so `A_even(s)=2^{-2s}A_all(s)` and
`A_odd=(1−2^{-2s})A_all`. Dividing gives the identity. ∎

**Corollary 7.2.** Witten's volume formula gives `ζ_{B₂}(2k)∈ℚ·π^{8k}` (B₂ has 4
positive roots); since `ζ(8k)∈ℚ·π^{8k}`, we obtain `Z_Δ(2k) ∈ ℚ` for all `k≥1`.
Numerical/rational reconstruction gives
```
Z_Δ(2)=1/34,  Z_Δ(4)=1437/1859138,  Z_Δ(6)=20757175/968383680827.
```
**Corollary 7.3.** The residue of `Z_Δ` at its abscissa `s=1/2` is
`Γ(1/4)²/(2π²√(2π))`; via Perron this gives
`#{seeds: Δ≤X} ~ (Γ(1/4)²/(√2 π^{5/2})) √X`, the Lambek–Moser constant.

**Perimeter.** For `p=a+b+c=2m(m+n)` one sets `u=m`, `v=m+n` and obtains
`Z_per(s)=2^{-s}Σ_{u<v, v odd, gcd=1}(uv)^{-s}`. There is no Euler-product collapse:
`S_o+S_e = F+F_{oo}` with explicit `ζ(s)²/ζ(2s)` expressions, but
`D=S_o−S_e` is an alternating Euler double sum.

---

## 8. The second moment and the counting error

Let `a(n)=2^{ω(n)−1}` on admissible `n` (all prime factors `≡1 mod 4`). The Dirichlet
series of `b(n)²=4a(n)²` is
```
∏_{p≡1 (4)} (1+3p^{-s})/(1−p^{-s}) = ζ(s)² H(s),
H(s)=∏_{p≡1}(1+2p^{-s}−3p^{-2s}) ∏_{p≡3}(1−p^{-s})² (1−2^{-s})².
```
Since `H(s)=(1−2^{-s})²L(s,χ₄)²A(s)` with `A` absolutely convergent for `Re s>1/2`,
Selberg–Delange applies and yields
```
Σ_{n≤X} a(n)² ~ (H(1)/4) X log X,   H(1)=0.08566529537…, H(1)/4=0.02141632384….
```
(A two-term expansion with `H′(1)/H(1)=3.87076` fits the numerical data at
`X=10⁴,10⁶,2·10⁶` to five digits.)

For the counting error `A(X)−X/(2π)`, Perron's formula gives an explicit sum over the
poles `ρ/2` of `Z`:
```
A(X) = X/(2π) + Σ_ρ [ζ(ρ/2)L(ρ/2,χ₄)/(2ρ(1+2^{-ρ/2})ζ′(ρ))] X^{ρ/2} + …
```
with a bounded log-periodic remainder from the `1+2^{-s}` poles. Under RH this gives
`A(X)=X/(2π)+O(X^{1/4+ε})`. At `X=10⁶` the error is `−15.94` against `X^{1/4}=31.6`.

---

## 9. Formalization

The closed form of Theorem 2.2 for `T(s)=Σ_{n≥0} g(n)n^{-s}` (`g(1)=1`, `2Z+1`) is
formalized in Lean 4 (v4.28.0) in the project `newmath/lean/berggren-zeta/`:

```lean
theorem berggren_closed_form {s : ℂ} (hs : 1 < s.re) :
    (∑' n : ℕ, f s n) =
      riemannZeta s * LSeries (fun n : ℕ => chi4 (n : ZMod 4)) s /
        ((1 + (2 : ℂ) ^ (-s)) * riemannZeta (2 * s))
```

The proof uses Mathlib's Euler products for `ζ(s)`, `L(s,χ₄)` and `ζ(2s)`, the general
Euler-product theorem for multiplicative functions, and a finite-product comparison.
The Lean file has no `sorry` and depends only on `[propext, Classical.choice,
Quot.sound]`. A second theorem `BerggrenZeta.Zarith_closed_form`
(`BerggrenZeta/TreeZeta.lean`) writes the same identity in the tree-zeta shape
`Zarith s = (...) / 2` where `Zarith s = (T(s) − 1)/2`.

Not yet formalized: the combinatorial identification of `g` with the Berggren tree
(then `Z = (T−1)/2`), the leg and twist formulas, the class-group theorem, the
area/Witten B₂ identity, and the analytic continuation to `Re s>1/2`.

---

## 10. Open problems

1. Prove the class-group formula of Theorem 6.1 in a form covering all imaginary
   quadratic fields uniformly (the proof above is elementary but has not been checked
   against the general class group's ramified primes in the literature).
2. Classify all polynomial invariants of the seed `(m,n)` whose Dirichlet series
   collapses to L-functions; perimeter and Markoff-type trees are natural test cases.
3. Prove rigorously the explicit formula of §8 (simple zeros, non-cancellation) and
   compare the predicted zeros with the numerical error at large `X`.
4. Theta-series and modular-forms interpretation of the angle-twisted zetas in `gln`.
5. Machine-check the area/Witten B₂ identity and the rational values.
6. Determine whether the square/hexagonal lattices' extremal covering property
   (`covRad_eq_third_iff`) has a general relation to zeta-factorizability.

---

## References

- B. Berggren, *Pythagorean triangles* (1934); F. J. M. Barning (1963);
  A. Hall (1970) — the ternary tree of primitive Pythagorean triples.
- D. N. Lehmer, *Asymptotic evaluation of certain totient sums*,
  Amer. J. Math. 22 (1900), 293–335.
- W. Nowak and W. Recknagel, *The distribution of Pythagorean triples and a
  three-dimensional divisor problem*, Math. J. Okayama Univ. 31 (1989), 213–220.
- J. Lambek and L. Moser, on the counting of Pythagorean triangles (classical
  asymptotic constant `Γ(1/4)²/(√2 π^{5/2})`); W. Zhai, Acta Arith. 105 (2002).
- E. Witten, *On quantum gauge theories in two dimensions*, Comm. Math. Phys. 141
  (1991), 153–209; D. Zagier, *Values of zeta functions and their applications*
  (1994); Y. Komori, K. Matsumoto, H. Tsumura, *On Witten multiple zeta-functions
  associated with semisimple Lie algebras* I–V (2004–2015); K. C. Au,
  *On single-variable Witten zeta functions of rank two and three*, arXiv:2412.17196.
- L. Fukshansky, *On similarity classes of well-rounded sublattices of ℤ²*,
  J. Number Theory 129 (2009), 2530–2556.
- N. Zimhoni, *A forest of Eisensteinian triangles*, Amer. Math. Monthly (2020),
  arXiv:1904.11782.
- T. A. Hulse, C. I. Kuan, D. Lowry-Duda, A. Walker, *Arithmetic progressions of
  squares and multiple Dirichlet series*, Math. Z. 307 (2024), arXiv:2007.14324;
  *A shifted sum for the congruent number problem*, Ramanujan J. 51 (2020), 267–274.
- G. Martin, Math StackExchange answer 3405494 (2020) — Euler product for the
  primitive sum-of-two-squares Dirichlet series.
- L. Clark and J. Jagy, on the covering radius of binary quadratic forms
  (classical formula).
