# All three sides, and class number three — round 4

**Date:** 2026-12-29 (fourth session).
**Experiments:** `../experiments/pythagorean_zeta_round4.py` → `output_round4.txt`.
**Related:** `berggren-zeta-closed-form.md`, `eisenstein-and-class-number-bridges.md`, `riemann-zeros-and-class-groups.md`.

---

## 0. Summary

**A. Correction & new result — the two leg zeta functions also have closed forms.**

For the seeds `(m,n)` of the Berggren tree (the node/(m,n) correspondence), with
`a = m² − n²` (odd leg) and `b = 2mn` (even leg):

```
Z_a(s) = Σ_{seeds} (m² − n²)^{-s} = ½ · ( (1−2^{-s})/(1+2^{-s}) · ζ(s)²/ζ(2s) − 1 )

Z_b(s) = Σ_{seeds} (2mn)^{-s}     = 2^{-2s} · ζ(s)² / ((1+2^{-s}) · ζ(2s)).
```

Both have a **double pole at `s = 1` with leading coefficient `1/π²`**, and abscissa 1
(consistent with the catalog's `abscissae_agree`). This corrects the earlier claim that
the legs "do not collapse". Verified numerically at `s = 2, 3` and for the double pole.

**B. Class number 3 — `D = −23`.**

For `K = ℚ(√−23)` (`h = 3`, `w = 2`, class group `C₃`, reduced forms `[1,1,6]`,
`[2,1,3]`, `[2,−1,3]`):

```
P_K(s) = (2/3) · ( ζ_K(s) + L(s,χ) + L(s,χ̄) ) / ζ(2s),
```

where `L(s,χ)` is the Hecke L-function of an order-3 class-group character.
Verified at `s = 2` (diff 4.3e−6, box tail) and `s = 3` (diff 1.6e−11).

So the class-group character decomposition
```
P_K(s) = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ)
```
is now verified at class numbers **1, 2, and 3** (with genus-theory product formulas
for `h = 2`, and a genuine non-genus Hecke L-function for `h = 3`).

---

## 1. The leg zeta functions

Catalog definitions (`~/lean/Catalog/Computation/BerggrenZetaLegs.lean`):
`aleg p = p.1^2 − p.2^2`, `bleg p = 2·p.1·p.2` on seeds `p = (m,n)`; `Z_a(s) = Σ a(w)^{-s}`,
`Z_b(s) = Σ b(w)^{-s}`; catalog proves both abscissae = 1 via a two-dimensional
`ζ(s)²` majorant.

### 1.1 Odd leg: `a = m² − n² = u·v`

Change variables to `u = m − n`, `v = m + n`. Then `m = (u+v)/2`, `n = (v−u)/2`, and
the seed conditions become:
```
0 < u < v,  u, v odd,  gcd(u,v) = 1.
```
Indeed `m+n = v` odd, `m−n = u` odd; conversely any odd coprime `u<v` gives integer
`m>n>0` with `gcd(m,n)=1`, `m+n` odd. Then `a = m²−n² = uv`, so

```
Z_a(s) = Σ_{u<v odd, gcd=1} (uv)^{-s} = ½ ( S(s) − 1 ),
```
where `S(s) = Σ_{u,v odd, gcd(u,v)=1} (uv)^{-s}` is the *ordered* total (`S = 1 + 2Z_a`:
the diagonal `u=v` contributes only `(1,1)`).

Now compute `S(s)` by Möbius inversion:
```
S(s) = Σ_{d odd} μ(d) d^{-2s} · ( Σ_{u odd} u^{-s} )².
```
Using `Σ_{u odd} u^{-s} = (1−2^{-s}) ζ(s)` and
`Σ_{d odd} μ(d) d^{-2s} = 1/((1−2^{-2s})ζ(2s))`:
```
S(s) = (1−2^{-s})² ζ(s)² / ((1−2^{-2s}) ζ(2s))
     = ((1−2^{-s})/(1+2^{-s})) · ζ(s)²/ζ(2s).
```
Therefore
```
Z_a(s) = ½ · ( (1−2^{-s})/(1+2^{-s}) · ζ(s)²/ζ(2s) − 1 ).
```

### 1.2 Even leg: `b = 2mn`

Here the weight factors in the original coprime variables `(m,n)`:
```
Z_b(s) = 2^{-s} Σ_{m>n>0, m+n odd, gcd=1} (mn)^{-s}.
```
Let `U(s) = Σ_{m,n ≥ 1, m+n odd, gcd(m,n)=1} (mn)^{-s}` over ordered pairs. Since
`m+n` odd excludes the diagonal (`m=n` gives even), `U = 2·Σ_{m>n}`. Möbius:
```
Σ_{m,n: m+n odd, gcd=1} (mn)^{-s}
  = Σ_{d odd} μ(d) d^{-2s} · Σ_{m,n: m+n odd} (mn)^{-s}
  = [1/((1−2^{-2s})ζ(2s))] · 2 (Σ_{odd} m^{-s})(Σ_{even} n^{-s})
  = [1/((1−2^{-2s})ζ(2s))] · 2 (1−2^{-s})ζ(s) · 2^{-s}ζ(s)
  = 2^{1−s} ζ(s)² / ((1+2^{-s}) ζ(2s)).
```
Then `Z_b(s) = 2^{-s}·U(s)/2 = 2^{-2s} ζ(s)² / ((1+2^{-s}) ζ(2s))`.

### 1.3 Numerical verification

| s | direct `Z_a` | formula | diff | direct `Z_b` | formula | diff |
|---|---|---|---|---|---|---|
| 2 | 0.249661375739 | 0.25 | −3.4e−4 (tail) | 0.124840378137 | 0.125 | −1.6e−4 (tail) |
| 3 | 0.052342031634 | 0.0523421180236 | −8.6e−8 | 0.0197264795389 | 0.0197265042151 | −2.5e−8 |

(box-tail at s=2 with `c = m²+n² ≤ 1.5e6`; exact formulas at the shown rationals.)

### 1.4 Poles and residues (double)

Both `Z_a, Z_b` are rational combinations of `ζ(s)²/ζ(2s)` and `1/(1+2^{-s})`.
`ζ(s)²` has a **double pole** at `s=1` with leading coefficient 1, so
```
(s−1)² Z_a(s) → ½ · (1/3) · (1/ζ(2)) = ½·(1/3)·(6/π²) = 1/π²
(s−1)² Z_b(s) → 2^{-2} · (1/(3/2)) · (1/ζ(2)) = (1/4)(2/3)(6/π²) = 1/π².
```
Both leading coefficients equal `1/π² ≈ 0.101321`. Numerically at `s = 1.0001`:
`(s−1)²Z_a = 0.1013538`, `(s−1)²Z_b = 0.1013327`. (There is no simple residue;
the pole is order 2. The catalog's `aAbscissa_eq_one`, `bAbscissa_eq_one` remain true.)

**Poles from zeros:** `ζ(s)²/ζ(2s)` has (for the same reasons as `Z`) poles at the
points `s = ρ/2` (zeros `ρ` of ζ) and at `s = −(2m+1)πi/ln 2`. So all three sides of
the triangle share the **half-scaled Riemann zeros** as poles (plus a double pole at
`s=1` for the legs).

### 1.5 Why it works: positive-definite vs split quadratic forms

The three side-functions are three binary quadratic forms in the seed `(m,n)`:

| quantity | quadratic form | type | Dirichlet series factors through |
|---|---|---|---|
| hypotenuse `c` | `m² + n²` | positive definite (norm of `ℚ(i)`) | `ζ(s)L(s,χ₄)/ζ(2s)` — Dedekind zeta |
| odd leg `a` | `m² − n² = (m−n)(m+n)` | split | `ζ(s)²/ζ(2s)` |
| even leg `b` | `2mn` | split | `ζ(s)²/ζ(2s)` |

This is the classical dichotomy for zeta functions of binary quadratic forms
(prehomogeneous vector space of binary forms): **anisotropic/positive-definite forms
give Dedekind zeta functions of quadratic fields; split forms give products of ordinary
zeta functions.** The only quantity in a Pythagorean triangle which does not reduce to
these is the *angle* (or the ratio `a/b`), and that is exactly where the Hecke
L-functions of round 1 (`ψ_k`, infinity type `k ≡ 0 mod 4`) live.

---

## 2. Class number 3: `D = −23`

`K = ℚ(√−23)`: `D = −23 ≡ 1 (mod 4)`, `𝒪_K = ℤ[η]` with `η = (1+√−23)/2`,
`η² − η + 6 = 0`, norm `N(a + bη) = a² + ab + 6b²`; `w = 2` (units ±1),
class number `h = 3`, class group `C₃`.

Reduced positive definite forms of discriminant −23:
`[1,1,6]` (principal), `[2,1,3] = g`, `[2,−1,3] = g²` (Gauss reduction).

**Class group character.** Pick `χ : Cl(K) → μ₃` with `χ(g) = ω = e^{2πi/3}`.
The Hecke L-function `L(s,χ) = Σ_I χ(I) N(I)^{-s}` has Euler product:
- split `p` (`p = 𝔭𝔭̄`): local factor `[(1−χ(𝔭)p^{-s})(1−χ(𝔭̄)p^{-s})]^{-1}`,
  where `χ(𝔭) = ω^{e_p}` with `e_p ∈ {0,1,2}` the class of the form `[p,b,c]`
  reduced to `[1,1,6]`, `[2,1,3]`, `[2,−1,3]`;
- inert `p` (`χ((p)) = 1`): `(1 − p^{-2s})^{-1}`;
- ramified `p = 23`: `(1 − 23^{-s})^{-1}` (the ramified class is trivial: 2-torsion
  in `C₃`).

Note that each local factor at a split prime is *real*:
`(1−ω^{e}x)(1−ω^{-e}x) = 1 − 2cos(2πe/3)x + x²`; so `L(s,χ) = L(s,χ̄)` is real-valued
here, even though `χ` has values in `μ₃`.

**Formula.** With `w/h = 2/3`:
```
P_{-23}(s) = (2/3) · ( ζ_K(s) + L(s,χ) + L(s,χ̄) ) / ζ(2s)
           = (2/3) · ( ζ_K(s) + 2 L(s,χ) ) / ζ(2s).
```

**Numerical verification** (direct box sum over primitive `(a,b)`, norm `a²+ab+6b²`,
box `M = 320`; Euler product over primes up to 40000 with the class computed by Gauss
reduction):

| s | direct `P_{-23}` | formula | diff |
|---|---|---|---|
| 2 | 2.25304952674 | 2.25305377852 | −4.25e-6 (tail) |
| 3 | 2.03029009272 | 2.03029009273 | −1.55e-11 |

**Residue sanity.** `(w/h)·Res ζ_K/ζ(2) = (2/3)(2π·3/(2√23))/ζ(2) = 12/(π√23)` — the
same `12/(π√D)`, independent of `h` (confirming round 3).

---

## 3. The class-number ladder (state after round 4)

| `h` | `D` | characters | `P_K(s)` closed form | verified |
|---|---|---|---|---|
| 1 | −3,−4,−7,−8 | trivial only | `w ζ_K(s)/ζ(2s)` | s = 2,3 |
| 2 | −20,−15,−24 | trivial + genus (product of two Dirichlet L's) | `[ζ_K + L(χ_{d₁})L(χ_{d₂})]/ζ(2s)` | s = 2,3 |
| 3 | −23 | trivial + order-3 Hecke L (`L(χ) = L(χ̄)` real) | `(2/3)[ζ_K + 2L(χ)]/ζ(2s)` | s = 2,3 |

General expectation: `P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ ∈ Cl(K)^∨} L_K(s,χ)`.

For `h ≥ 3` the character L-functions are genuinely new (complex-multiplication Hecke
L-functions, not products of Dirichlet L's); for `h = 2` genus theory factors them into
Dirichlet L products; for `h = 1` only `ζ_K` appears.

---

## 4. gln hooks (round 4)

| object | gln | note |
|---|---|---|
| `Z_a, Z_b` closed forms | Mathlib `riemannZeta`, `zeta_two` (via `riemannZeta_two`), `summable` of `1/n^s` | no number field needed; could be a small catalog/gln corollary |
| class group characters of `K` | `HeckeCharacter.IsHeckeCharacter`, with trivial infinity type and conductor 1 | class-group characters are exactly the `IsHeckeCharacter ⊤ (fun _ => 1) ψ` with `ψ` a character on ideals; `normCoeff`, `LSeries` give `L_K(s,χ)` |
| finite-order ray-class characters (`h=2` genus) | `OfRayCharacter.lean` | quadratic chars |
| class number, forms | `ClassGroup`, `NumberField.classNumber`, `exists_pow_classNumber_eq_span` | `h = |Cl(K)^∨|`; reduced forms not in gln (could be added) |
| `ζ_K` evaluation | `hasSum_dedekindZeta`, `entireZeta_ne_zero` | works for any `NumberField` |

**Still missing from gln/Mathlib:** concrete `𝒪_K` for `ℚ(√−d)`, Gauss reduction of
binary quadratic forms, class group character evaluation, the analytic class number
formula, the character-decomposition identity for `P_K`.

---

## 5. Honest limitations

- The leg formulas were derived here by hand; numerically verified; not formalized.
- The class-number-3 computation used Gauss reduction and an Euler product over primes
  up to 40000; the box sum in `M` is truncated (diff at `s=2` is the box tail; at `s=3`
  negligible). The formula for `P_K` with general class group is verified for
  `h = 1, 2, 3` only; no general proof was written.
- `L(s,χ)` at `h=3` is real because `L(χ)=L(χ̄)`, a special feature of imaginary
  quadratic fields; one should not infer that Hecke L-functions are generally real.
- No Lean compilation in this session.
