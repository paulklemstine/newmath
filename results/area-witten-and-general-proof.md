# Round 5 — the general class-group theorem, and the area of the triangle is a Witten B₂ zeta

**Date:** 2026-12-29 (fifth session).
**Experiments:** `../experiments/pythagorean_zeta_round5.py` → `output_round5.txt`.
**Related:** `all-sides-and-class-number-three.md`, `riemann-zeros-and-class-groups.md`.

---

## 0. Summary

1. **Theorem (proved, general `K`).** For every imaginary quadratic field `K` with
   maximal order `O_K`, discriminant `D_K`, `w_K` units and class number `h_K`,
   ```
   P_K(s) := Σ_{z ∈ O_K\{0}, primitive} N(z)^{-s}
          = (w_K / (h_K · ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ),     Re s > 1,
   ```
   where `χ` runs over the characters of the class group and `L_K(s,χ)` are the
   corresponding Hecke L-functions (unramified finite-order characters).
   Proof in §1; earlier verified numerically for h = 1, 2, 3.

2. **New: the area zeta is a Witten zeta function of root system B₂.**
   For the seed `(m,n)` the triangle's area is `Δ = mn(m²−n²) = mn(m−n)(m+n)`, the
   product of the four positive roots of B₂ at `(m,n)`. With
   `A_all(s) = Σ_{m,n≥1} [m n (m+n) (m+2n)]^{-s} = ξ_{B₂}(s)` and `ζ_{B₂} = 6^s A_all`:
   ```
   Z_Δ(s) := Σ_{seeds} Δ^{-s} = A_all(s) / ((1 + 2^{-2s}) ζ(4s))
                               = ζ_{B₂}(s) / (6^s (1 + 2^{-2s}) ζ(4s)).
   ```
   Consequences:
   - **Witten's volume formula** gives `ζ_{B₂}(2k) ∈ ℚ·π^{8k}` (4 positive roots), and
     `ζ(8k) ∈ ℚ·π^{8k}`, hence **`Z_Δ(2k) ∈ ℚ` for every `k ≥ 1`**.
   - Exact values (verified to 30–44 digits):
     ```
     Z_Δ(2) = 1/34,   Z_Δ(4) = 1437/1859138,   Z_Δ(6) = 20757175/968383680827.
     ```
     (Correspondingly `ζ_{B₂}(2) = π^8/8400`.)
   - The residue at `s = 1/2` recovers the classical **Lambek–Moser** area-counting
     constant `c = Γ(1/4)²/(√2 π^{5/2}) ≈ 0.53134`, consistent with our counts
     (`5173/√10⁸ = 0.517`).

3. **Perimeter does not collapse.** `Z_per(s)` reduces to a symmetric zeta part plus an
   alternating double sum (a Mordell–Tornheim / Euler-sum type object), not a root-system
   Witten zeta. (§3.)

4. **Second moment (proved via Selberg–Delange, audit round 6).** The second moment of
   the hypotenuse count satisfies `Σ_{n≤X} a(n)² ~ (H(1)/4)·X log X`, where
   `H(1) = 0.08566529537…`, so `C = H(1)/4 = 0.02141632384…`. Two-term asymptotics
   (`C + [(2γ−1)H(1)+H′(1)]/(4 log X)`) match the numerical `M₂/(X log X)` values at
   `X = 10⁴, 10⁶, 2·10⁶` to ~5 digits. (§4, updated.)

---

## 1. Proof of the general class-group theorem

**Setup.** `K` imaginary quadratic, `O_K` its maximal order (a Dedekind domain). An
element `z ∈ O_K\{0}` is *primitive* if no rational prime divides `z` in `O_K`
(equivalently `(z) ⊆ (p)` for no rational prime `p`).

**Step 1 (elements ↔ principal ideals).** Since `K` is imaginary quadratic, the unit
group is finite of size `w_K`; every nonzero principal ideal has exactly `w_K`
generators. Therefore
```
P_K(s) = w_K · Σ_{primitive principal ideals I} N(I)^{-s}.
```

**Step 2 (class-group character orthogonality).** Let `Cl(K)` be the class group
(abelian, `h = |Cl|`). The indicator of the principal class is
```
1_{[I]=1} = (1/h) · Σ_{χ ∈ Cl(K)^∨} χ(I),
```
where `Cl(K)^∨` is the character group. Therefore
```
P_K(s) = (w_K/h) · Σ_{χ} S_χ(s),      S_χ(s) = Σ_{primitive ideals I} χ(I) N(I)^{-s}.
```

**Step 3 (Euler product of `S_χ`).** The primitive condition is local at each rational
prime `p`; a class-group character `χ` is unramified (it is trivial on principal ideals,
in particular on `(p)`), and we have `χ(𝔭̄) = χ(𝔭)^{-1}` for split `p = 𝔭𝔭̄`.
Compute the local factor of `S_χ` at `p`:
- **split** `(p) = 𝔭𝔭̄`, `N𝔭 = N𝔭̄ = p`: primitive ideals have `(v_𝔭, v_𝔭̄) = (a,0)` or
  `(0,b)`. Local factor
  ```
  1 + Σ_{a≥1} χ(𝔭)^a p^{-as} + Σ_{b≥1} χ(𝔭̄)^b p^{-bs}
    = 1 + t/(1−t) + t̄/(1−t̄)      (t = χ(𝔭)p^{-s})
    = (1 − p^{-2s}) / ((1−χ(𝔭)p^{-s})(1−χ(𝔭̄)p^{-s}))
  ```
  which equals `(1−p^{-2s}) · L_local(s,χ)`.
- **inert** `p`: `(p)` is a prime ideal of norm `p²`, `χ((p)) = 1`; primitive excludes
  `(p)|I`, so local factor `1`. And `L_local(s,χ) = (1−p^{-2s})^{-1}`, so again
  `(1−p^{-2s})·L_local = 1`.
- **ramified** `p`: `(p) = 𝔭²`, `N𝔭 = p`. Since `𝔭²` is principal, `χ(𝔭)² = 1`, so
  `χ(𝔭) = ±1`. Primitive means `v_𝔭 ∈ {0,1}`, so local factor `1 + χ(𝔭)p^{-s}`.
  And `L_local(s,χ) = (1−χ(𝔭)p^{-s})^{-1}`, hence
  `(1−p^{-2s})·L_local = (1−p^{-2s})/(1−χ(𝔭)p^{-s}) = 1 + χ(𝔭)p^{-s}` (using
  `χ(𝔭)² = 1`).

Multiplying over all `p`:
```
S_χ(s) = L_K(s, χ) / ζ(2s).
```

**Step 4.** Substitute in Step 2:
```
P_K(s) = (w_K / (h_K ζ(2s))) Σ_{χ ∈ Cl(K)^∨} L_K(s, χ).      ∎
```

### Corollaries
- **Residue** (only `χ = 1` has a pole at `s=1`):
  `Res_{s=1} P_K = (w/h)·Res ζ_K/ζ(2) = (w/h)(2πh/(w√D))/(π²/6) = 12/(π√D)` —
  independent of `h` and `w` (`round 3`).
- **Poles**: every `P_K` has the denominator `ζ(2s)`, hence shares the poles
  `s = ρ/2` of `1/ζ(2s)` from the Riemann zeros (plus possible cancellations against
  zeros of the numerator `L_K`), for all `K`.
- **h = 1**: `P_K = w ζ_K/ζ(2s)`.
- **h = 2**: `P_K = [ζ_K + L(χ_gen)]/ζ(2s);` for genus characters `L(χ_gen)` factors
  into products of Dirichlet L-functions (verified for D = −20, −15, −24).
- **h = 3**: `D = −23`: verified `(2/3)(ζ_K + 2L(χ))/ζ(2s)`.

---

## 2. The area zeta and the Witten zeta of B₂

### 2.1 The identity

Seed `(m,n)` (m>n>0, gcd=1, m+n odd): triangle area
```
Δ = (m²−n²)(2mn)/2 = mn(m²−n²) = (m−n)·n·(n+(m−n))·(2n+(m−n)).
```
Set `d = m−n` (odd, since m+n odd), so `m = n+d`:
```
Δ = d · n · (n+d) · (2n+d).
```
The seed conditions become: `d ≥ 1` odd, `n ≥ 1`, `gcd(d,n)=1`.

**(a) Primitivity via Möbius.** If `g = gcd(d,n)` (odd), write `d = g d'`, `n = g n'`;
then `Δ = g⁴ d' n' (n'+d')(2n'+d')`. Hence
```
Z_Δ(s) = ( Σ_{g odd} μ(g) g^{-4s} ) · A_odd(s)
       = A_odd(s) / ((1−2^{-4s}) ζ(4s)),
```
where `A_odd(s) = Σ_{d odd, n≥1} [d n (d+n)(2n+d)]^{-s}`.

**(b) Odd→all.** For even `d = 2e`:
`Δ = 2e·n·(2e+n)·(2n+2e) = 4·e n(e+n)(2e+n) → weight factor 4^{-s} = 2^{-2s}`.
So `A_even(s) = 2^{-2s} A_all(s)` and `A_odd = (1−2^{-2s}) A_all`. Therefore
```
Z_Δ(s) = A_all(s) / ((1+2^{-2s}) ζ(4s)),
       A_all(s) = Σ_{m,n≥1} [m n (m+n)(m+2n)]^{-s}.
```

**(c) Witten B₂.** By definition `ζ_{B₂}(s) = 6^s A_all(s)` (and
`ξ_{B₂}(s) = 6^{-s} ζ_{B₂}(s) = A_all(s)`; root system B₂ of `so(5)`, 4 positive roots;
sum over `m,n≥1` of `[m n (m+n)(m+2n)]^{-s}`). Hence
```
Z_Δ(s) = ζ_{B₂}(s) / (6^s (1+2^{-2s}) ζ(4s)) = ξ_{B₂}(s) / ((1+2^{-2s}) ζ(4s)).
```

**Numerical check** (direct seed sum vs `A_all`-based formula):
s=2: 0.029411764705876 vs 0.029411764705882; s=3: 0.0046734231797188 both.

### 2.2 Rational values at even integers and exact evaluations

Witten's volume formula: for a simple Lie algebra with `n` positive roots,
`ζ_W(2k) ∈ ℚ·π^{2kn}` (Witten; Zagier). For B₂, `n = 4`: `ζ_{B₂}(2k) ∈ ℚ·π^{8k}`.
Also `ζ(8k) ∈ ℚ·π^{8k}`. Therefore from the formula above:
```
Z_Δ(2k) ∈ ℚ      for every k ≥ 1.
```
Direct numerical evaluation + continued-fraction reconstruction gives:
| k | `Z_Δ(2k)` |
|---|---|
| 1 | `1/34` |
| 2 | `1437/1859138` |
| 3 | `20757175/968383680827` |

(Verified to 16, 27, 44 digits respectively against the direct sums; consistent with
`ζ_{B₂}(2) = π^8/8400` via the identity.)

### 2.3 Lambek–Moser area counting

Let `P(X) = #{seeds : Δ ≤ X}`. Since `Z_Δ(s)` has its rightmost pole at `s = 1/2`
(and `ζ_{B₂}`'s residue at `1/2` is `Γ(1/4)²/(8√(2π))` for `ξ_{B₂}`), the residue of
`Z_Δ` at `s=1/2` is
```
Res_{s=1/2} Z_Δ = [Γ(1/4)²/(8√(2π))] / ((1+1/2) ζ(2)) = Γ(1/4)²/(2π²√(2π)).
```
Perron/Tauberian (`ρ = 1/2`): `P(X) ~ Res·X^{1/2}/(1/2) = 2 Res · √X`, so
```
P(X) ~ [Γ(1/4)²/(√2 π^{5/2})] √X  ≈ 0.53134 √X,
```
the classical Lambek–Moser constant. Numerics:
`X=10⁵ → 155 (0.490 √X)`, `10⁶ → 501 (0.501)`, `10⁷ → 1618 (0.512)`,
`10⁸ → 5173 (0.517)`, approaching 0.531 from below.

**Novelty check:** web searches found no statement that the area Dirichlet series of
primitive Pythagorean triples is a Witten B₂ zeta, nor the identity for `Z_Δ(2)` /
`Z_Δ(4)`. The counting asymptotics (Lambek–Moser; Zhai; Müller-Nowak) are classical,
but the exact Witten-zeta factorization appears new. (The area Dirichlet series itself
is the natural object of those counting papers; our identity gives its analytic
continuation and special values.)

---

## 3. Perimeter: no Witten identity

Perimeter `p = a+b+c = 2m(m+n)`. With `u = m`, `v = m+n`: `1 ≤ u < v`, `v` odd,
`gcd(u,v)=1`, and
```
Z_per(s) = 2^{-s} S_o(s),   S_o(s) = Σ_{u<v, v odd, gcd=1} (uv)^{-s}.
```
Let `F(s) = Σ_{u<v,gcd=1}(uv)^{-s} = ½(ζ(s)²/ζ(2s) − 1)` and
`F_oo(s) = ½((1−2^{-s})/(1+2^{-s})·ζ(s)²/ζ(2s) − 1)` (both odd). Then
```
S_o + S_e = F + F_oo,    S_o = ½(F + F_oo + D(s)),
D(s) = S_o − S_e = Σ_{u<v, gcd=1} ε(u,v)(uv)^{-s},
```
with `ε = +1` for `u` even, `v` odd; `−1` for `u` odd, `v` even; `0` both odd. `D(s)`
is an *alternating Euler double sum* (Mordell–Tornheim / MZV type), not an Euler
product; no closed form like Witten B₂ is expected. Numerically at s=2: `S_o=0.31965`,
`S_e=0.67986`, `D=−0.3602`.

---

## 4. Second moment of the hypotenuse count

`a(n) = 2^{ω(n)−1}` on admissible `n` (all primes ≡1 mod 4); `b(n)=2a(n)` is
multiplicative with `b(p^v)=2`, so
```
Σ_n b(n)² n^{-s} = ∏_{p≡1(4)} (1+3p^{-s})/(1−p^{-s}) = ζ(s)² H(s),
H(s) = ∏_{p≡1}(1+2p^{-s}−3p^{-2s}) · ∏_{p≡3}(1−p^{-s})² · (1−2^{-s})².
```
`H(s)` continues to `s=1` with `H(1) = 0.08566529537…`, and because
`H(s) = (1−2^{-s})² L(s,χ₄)² A(s)` with `A(s)` absolutely convergent for `Re s > 1/2`,
`H` is analytic and nonzero at `s=1`. **Selberg–Delange** then rigorously gives
`Σ_{n≤X} a(n)² ~ (H(1)/4)·X log X`, i.e. constant `C = 0.02141632384…`.
The two-term expansion `C + [(2γ−1)H(1)+H′(1)]/(4 log X)` with
`H′(1)/H(1) = 3.87076` predicts `0.03078, 0.02766, 0.02736` at `X = 10⁴, 10⁶, 2·10⁶`
versus the measured `0.03093, 0.02765, 0.02736` — the slow "convergence from above" is
the `1/log X` term. (Audit round 6; previously called heuristic.)

---

## 5. gln hooks (round 5)

- The general proof uses only: Dedekind zeta / `dedekindZeta`, `IsHeckeCharacter` (for
  class-group characters with trivial infinity type), `ClassGroup`, `classNumber`.
  In gln: `HeckeCharacter.Defs`, `NumberField.Ideals` (`ClassGroup`,
  `exists_pow_classNumber_eq_span`), `NumberField.classNumber` (Mathlib). The
  character-orthogonality identity `1_{princ} = (1/h)Σχ` is a finite abelian group fact
  (could be added from Mathlib's character theory).
- Witten zetas are not (to our knowledge) in gln; root-system/Lie-algebra data
  (Weyl groups, root systems) might be in gln via `ForMathlib/Algebra` or elsewhere.
  Witten's volume formula (rational π^{2kn}) is literature; formalizing the B₂ case
  would be a new formalization project.
- gln's `RiemannHypothesis F` and `entireZeta_ne_zero` still supply the zero-free
  inputs for the analytic continuation / poles.

---

## 6. Honest limitations

- The proof in §1 is a hand proof; not Lean-formalized. It assumes standard facts about
  imaginary quadratic fields (`h` finite, class group finite; units finite).
- Witten's volume formula is a theorem of Witten/Zagier cited from the literature; we
  did not reprove it. The exact rational values `Z_Δ(2k)` were obtained numerically and
  shown consistent with the identity; the rationality theorem follows from Witten.
- Perimeter has no closed form found; only a reduction to an alternating double sum.
- The second-moment constant is now proved (Selberg–Delange, audit round 6).
- No Lean compilation this session.
