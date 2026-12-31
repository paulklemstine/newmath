# Class number 4 — the primitive-element zeta at `h = 4` (round 6)

**Date:** 2026-12-29 (sixth session).
**Experiments:** `../experiments/pythagorean_zeta_round6_h4.py` → `../experiments/output_round6_h4.txt`.
**Related:** `../results/eisenstein-and-class-number-bridges.md`,
`../results/riemann-zeros-and-class-groups.md`,
`../results/all-sides-and-class-number-three.md`.

---

## 0. Summary

The character decomposition of the primitive-element zeta

```
P_K(s) = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ)
```

is now verified numerically at **class number 4**, for both possible group structures:

| `D` | `K` | `O_K` / norm form | `w` | `h` | `Cl(K)` | verdict |
|---|---|---|---|---|---|---|
| `−56` | `ℚ(√−14)` | `ℤ[√−14]`, `a²+14b²` | 2 | 4 | `C₄` | **confirmed** at `s=2,3`; residue confirmed |
| `−39` | `ℚ(√−39)` | `ℤ[(1+√−39)/2]`, `a²+ab+10b²` | 2 | 4 | `C₄` | **confirmed** at `s=2,3`; residue confirmed |
| `−84` | `ℚ(√−21)` | `ℤ[√−21]`, `a²+21b²` | 2 | 4 | `C₂×C₂` | **confirmed** at `s=2,3`; genus products verified |

- The primary field is **`D = −56`** (`Cl ≅ C₄`). Its direct box sum at `s = 2`
  converges slowly as `−c/M²` (`c ≈ 0.26`); at `M = 1600` the box sum differs from
  the character formula by `−1.03 × 10⁻⁷`. At `s = 3` the difference is `−2.2 × 10⁻¹⁴`.
- A second `C₄` field **`D = −39`** gives the same picture (`−1.26 × 10⁻⁷` at
  `s=2, M=1600`; `−2.1 × 10⁻¹⁴` at `s=3`).
- **`D = −84`** is a true `C₂×C₂` field. Genus theory predicts that all four
  characters are quadratic and that every nontrivial `L_K(s,χ)` factors as a product
  of two Dirichlet `L`-functions; this is verified numerically.
- The residue prediction `(s−1)P_K(s) → 12/(π√|D|)` is verified at `D = −56` and
  `D = −39` from the character formula. Linear extrapolation in `(s−1)` matches the
  target to `~5 × 10⁻¹⁰` and `~3 × 10⁻¹⁰` respectively.

No discrepancy was found. The local factor at ramified primes is fixed by the
reduced-form class of the ramified prime ideal; in the `C₄` cases below the ramified
prime class is the order-2 element `g²`.

---

## 1. Gauss reduction and the class groups

All forms are primitive positive-definite binary quadratic forms `[a,b,c]` of
discriminant `D = b² − 4ac`, reduced by Gauss reduction
(`|b| ≤ a ≤ c`, with `b ≥ 0` when `|b| = a` or `a = c`). The class-group
multiplication tables were checked independently by composing forms of two distinct
split primes via CRT (script function `compose_via_primes`).

### 1.1 `D = −56`, `K = ℚ(√−14)`

`O_K = ℤ[√−14]`, norm `N(a+b√−14) = a² + 14b²`, `w = 2`.
Reduced forms (enumerated by Gauss reduction):

```
[1, 0, 14]   (principal)
[2, 0,  7]
[3, −2, 5]
[3,  2, 5]
```

Hence `h = 4`. Multiplication table (classes indexed in the displayed order):

```
0: [0, 1, 2, 3]
1: [1, 0, 3, 2]
2: [2, 3, 1, 0]
3: [3, 2, 0, 1]
```

The generator is `g = [3, −2, 5]` (class 2), with
`g² = [2,0,7] = class 1`, `g³ = [3,2,5] = class 3`; so **`Cl(K) ≅ C₄`**.
The ramified primes `2` and `7` both have class `[2,0,7] = g²` (order 2).
Split-prime exponent map: class `0,1,2,3 ↦ k = 0,2,1,3`.

### 1.2 `D = −39`, `K = ℚ(√−39)`

Here `−39 ≡ 1 (mod 4)`, so `O_K = ℤ[η]` with `η = (1+√−39)/2`,
`η² − η + 10 = 0`, norm `N(a+bη) = a² + ab + 10b²`, `w = 2`.
Reduced forms:

```
[1, 1, 10]   (principal)
[2, −1, 5]
[2,  1, 5]
[3,  3, 4]
```

`h = 4`. Multiplication table:

```
0: [0, 1, 2, 3]
1: [1, 3, 0, 2]
2: [2, 0, 3, 1]
3: [3, 2, 1, 0]
```

Generator `g = [2,−1,5]` (class 1), with `g² = [3,3,4]`, `g³ = [2,1,5]`; so
**`Cl(K) ≅ C₄`**. The ramified primes `3` and `13` both have class `[3,3,4] = g²`.

### 1.3 `D = −84`, `K = ℚ(√−21)`

`O_K = ℤ[√−21]`, norm `N(a+b√−21) = a² + 21b²`, `w = 2`.
Reduced forms:

```
[1, 0, 21]   (principal)
[2, 2, 11]
[3, 0,  7]
[5, 4,  5]
```

`h = 4`. Multiplication table:

```
0: [0, 1, 2, 3]
1: [1, 0, 3, 2]
2: [2, 3, 0, 1]
3: [3, 2, 1, 0]
```

Every nonidentity element has order 2, so **`Cl(K) ≅ C₂×C₂`**.
Generators `g₁ = [2,2,11]` (class 1) and `g₂ = [3,0,7]` (class 2), with
`g₁g₂ = [5,4,5]`. Ramified primes: `2` has class `g₁ = (1,0)`; `3` and `7`
both have class `g₂ = (0,1)` (indeed `(√−21) = 𝔭₃𝔭₇` is principal).

---

## 2. Characters, Hecke L-functions, and the formula

For `h = 4`, `w = 2`, the formula reads

```
P_K(s) = (1/(2 ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ).
```

The Euler products use primes up to `P = 200000`:
- split `p = 𝔭𝔭̄`: local factor `[(1−χ(𝔭)p^{-s})(1−χ(𝔭̄)p^{-s})]^{-1}`;
- inert `p`: local factor `(1−p^{-2s})^{-1}`;
- ramified `p`: local factor `(1−χ(𝔭)p^{-s})^{-1}`.

Since `[\bar𝔭] = [𝔭]^{-1}`, every class-group character `L_K(s,χ)` of an imaginary
quadratic field is real on the Euler product:
`L_K(s,χ) = L_K(s,\barχ)` (the pair `𝔭, 𝔭̄` contributes conjugates).
The script computes all characters explicitly from the reduced-form class of each
split prime and the class-group exponent/coordinate map above.

For the `C₄` fields write `χ_k(g) = i^k`, `k = 0,1,2,3`:
`χ_0` is trivial (`L_K(s,χ_0) = ζ_K(s)`), `χ_2` is the quadratic genus character,
and `χ_1, χ_3 = \barχ_1` are complex order-4 characters with `L_K(s,χ_1) = L_K(s,χ_3)`.

### 2.1 `D = −56` (`C₄`)

```
P_{−56}(s) = (1/(2 ζ(2s))) · [ ζ_K(s) + 2 L_K(s,χ_1) + L_K(s,χ_2) ].
```

At the ramified primes `2,7` the class is `g²`, so `χ_1(𝔭) = i² = −1` and
`χ_2(𝔭) = (−1)² = +1`; the corresponding ramified local factors are `(1+p^{-s})^{-1}`
for `χ_1` and `(1−p^{-s})^{-1}` for `χ_2`.

Euler-product values at `P = 200000`:

| `s` | `L(χ_0)=ζ_K` | `L(χ_1)=L(χ_3)` | `L(χ_2)` | formula (all Euler) | formula (trivial exact) |
|---|---|---|---|---|---|
| 2 | 1.91721384392 | 0.775684764781 | 1.0048914293 | 2.0666075823922 | 2.066607920531 |
| 3 | 1.2578526209 | 0.885171997584 | 1.04783862787 | 2.003274704595 | 2.0032747045956 |

The difference between the two formula columns is only the principal-character
Euler truncation (`3.38 × 10⁻⁷` at `s=2`, `6.13 × 10⁻¹³` at `s=3`); replacing the
trivial Euler product by the exact `ζ(s)L(s,χ_{−56})` removes it.
The quadratic genus character factors as predicted:

```
L_K(s,χ_2) = L(s,χ_8) · L(s,χ_{−7})
```

(`L(χ_2)` at `s=2` is `1.0048914293`; the Dirichlet product is `1.00489142838`,
difference `~9 × 10⁻¹⁰`, consistent with the nontrivial Euler cutoff).
The two order-4 characters are genuine non-genus Hecke `L`-functions (their
coefficients are not products of Dirichlet characters).

### 2.2 `D = −39` (`C₄`)

```
P_{−39}(s) = (1/(2 ζ(2s))) · [ ζ_K(s) + 2 L_K(s,χ_1) + L_K(s,χ_2) ].
```

Again the ramified primes `3,13` have class `g²`, giving `χ_1(𝔭) = −1`,
`χ_2(𝔭) = +1`. Values:

| `s` | `L(χ_0)=ζ_K` | `L(χ_1)=L(χ_3)` | `L(χ_2)` | formula (all Euler) | formula (trivial exact) |
|---|---|---|---|---|---|
| 2 | 2.23654697505 | 0.841385544296 | 0.658057547499 | 2.1146065558669 | 2.1146069492498 |
| 3 | 1.38119752307 | 0.948978902889 | 0.806678734045 | 2.0080905918403 | 2.008090591841 |

Genus factorization of the quadratic character:
`L_K(s,χ_2) = L(s,χ_{−3}) · L(s,χ_{13})`
(at `s=2`: Euler `0.658057547499` vs product `0.658057546333`, difference `~1.2 × 10⁻⁹`).

### 2.3 `D = −84` (`C₂×C₂`)

All four characters are quadratic. With coordinates `(u,v)` on `g₁^u g₂^v`, the
characters `χ_{a,b} (g₁^u g₂^v) = (−1)^{au+bv}` satisfy

| character | Euler product at `s=2` | `s=3` | genus-theory Dirichlet product |
|---|---|---|---|
| `χ_{0,0}` (trivial) | 1.72954367979 | 1.2126128476 | `ζ_K(s) = ζ(s)L(s,χ_{−84})` |
| `χ_{0,1}` | 1.09398722079 | 1.08245339371 | `L(s,χ_{−7})L(s,χ_{12})` |
| `χ_{1,0}` | 0.832725467100 | 0.909580462116 | `L(s,χ_{−3})L(s,χ_{28})` |
| `χ_{1,1}` | 0.751518976196 | 0.867143461536 | `L(s,χ_{−4})L(s,χ_{21})` |

The last column uses the fundamental-discriminant factorisations

```
−84 = (−4)(21) = (−3)(28) = (−7)(12).
```

Numerically the Euler products match these products to `~10⁻¹⁰` at `s=2` and
`~10⁻¹⁵` at `s=3`. Thus

```
P_{−84}(s) = (1/(2 ζ(2s))) · [ ζ_K(s)
              + L(s,χ_{−4})L(s,χ_{21})
              + L(s,χ_{−3})L(s,χ_{28})
              + L(s,χ_{−7})L(s,χ_{12}) ].
```

The genus Dirichlet-product formula agrees with the Euler-product formula to
`3.4 × 10⁻¹⁰` at `s=2` and `1.3 × 10⁻¹⁶` at `s=3`.

**Genus-theory remark.** In general, if
`D = d₁ d₂` (fundamental discriminants), a genus character `χ_{d₁}` on ideals
satisfies `L_K(s,χ_{d₁}) = L(s,χ_{d₁}) L(s,χ_{d₂})`. When `Cl(K) ≅ C₂×C₂`
(e.g. a fundamental discriminant with three prime-discriminant factors, so
`2-rank = t−1 = 2` and `h = 4`), all characters are genus characters; hence the
sum over `Cl(K)^∨` is a sum of four products of Dirichlet `L`-functions, as
above for `D = −84`. For `Cl(K) ≅ C₄` there is only one nontrivial quadratic
character (the genus character, `χ_2`), which factors this way; the other two
characters are genuinely non-genus Hecke `L`-functions.

---

## 3. Direct box sums and truncation error

Direct box sums are over primitive elements `(a,b)` in the integral basis shown
in §0, with `|a|, |b| ≤ M`. `Form` below means the formula with the trivial
character evaluated exactly as `ζ(s)L(s,χ_D)` (the differences against the
all-Euler-product formula are shown in the script output; they are `~3–8 × 10⁻⁷`
at `s=2` and `~6 × 10⁻¹³` at `s=3`).

| `D` | `s` | formula | direct `M=1600` | diff at `M=1600` | empirical tail |
|---|---|---|---|---|---|
| −56 | 2 | 2.066607920531 | 2.06660781780289 | −1.03 × 10⁻⁷ | `−0.26/M²` |
| −56 | 3 | 2.0032747045956 | 2.00327470459561 | −2.18 × 10⁻¹⁴ | `−0.096/M⁴` |
| −39 | 2 | 2.1146069492498 | 2.11460682304863 | −1.26 × 10⁻⁷ | `−0.32/M²` |
| −39 | 3 | 2.008090591841 | 2.00809059184097 | −2.13 × 10⁻¹⁴ | `−0.122/M⁴` |
| −84 | 2 | 2.0362567590261 | 2.03625667659562 | −8.24 × 10⁻⁸ | `−0.21/M²` |
| −84 | 3 | 2.0011883489067 | 2.00118834890666 | −1.20 × 10⁻¹⁴ | `−0.078/M⁴` |

The `s=2` differences scale very cleanly as `M⁻²` across
`M = 200, 400, 800, 1600` (e.g. `D=−56`: `−6.45×10⁻⁶, −1.62×10⁻⁶, −4.06×10⁻⁷,
−1.03×10⁻⁷`); the fitted constants `c` are stable to a few percent. This is the
expected anisotropic-box tail `O(M^{2−2s})`: at `s=2` it is `O(M⁻²)`, at `s=3`
it is `O(M⁻⁴)` (the `s=3` residual is also at the level of float64 summation
noise for the box sums). The box truncation is therefore well understood and is
the main source of the `s=2` discrepancy; no anomaly remains.

For completeness, the full output also records `M = 200, 400, 800, 1600` for
all three fields and both exponents, together with the exact reduced-form tables
and all character values.

---

## 4. Residue check from the character formula

The prediction is

```
(s−1)P_K(s) → 12/(π√|D|)   as s → 1⁺.
```

This was checked using the exact form of the character formula
(trivial character `ζ_K(s)=ζ(s)L(s,χ_D)`, nontrivial characters by the
`P=200000` Euler products) at several `s > 1`.

### `D = −56`: target `12/(π√56) = 0.51043137296689`

```
s          (s−1)P_K(s)
1.05       0.56755273313806
1.02       0.53296905352043
1.01       0.52164895979720
1.005      0.51602741448757
1.001      0.51154854726397
1.0001     0.51054304471115
1.00001    0.51044253968463
```

The convergence is linear in `(s−1)` (finite-part derivative). Linear
interpolation of the last two points to `s=1` gives
`0.51043137245946`, differing from the target by `−5.1 × 10⁻¹⁰`.

### `D = −39`: target `12/(π√39) = 0.61164449295021`

```
s          (s−1)P_K(s)
1.01       0.62329791216571
1.001      0.61280739783351
1.0001     0.61176075939018
1.00001    0.61165611935405
```

Linear extrapolation from the last two points gives `0.61164449268337`,
differing from the target by `−2.7 × 10⁻¹⁰`.

Thus the `w_K/h_K` factor and the principal-character residue combine to the
`h`-independent value `12/(π√|D|)` for both `C₄` fields, confirming round 3's
general residue correction at `h = 4`.

---

## 5. Honest verdict and limitations

- **Confirmed.** For all three fields (`D = −56, −39` with `Cl ≅ C₄`, and
  `D = −84` with `Cl ≅ C₂×C₂`) the formula
  `P_K(s) = (w_K/(h_K ζ(2s))) Σ_χ L_K(s,χ)` matches direct box sums of primitive
  elements at `s = 2` and `s = 3`, within the explicitly estimated box and Euler
  truncation errors. No discrepancy was found.
- At `s=2` the box-sum error is dominated by the slow `O(M⁻²)` anisotropic tail;
  we have given its empirical constant at each field. At `s=3` the box and Euler
  errors are at the `10⁻¹⁴`–`10⁻¹³` level.
- Everything here is a numerical verification with explicit Gauss reduction and
  Euler products; it is not a formal proof, and no Lean compilation was done in
  this round. The general identity is proved by hand via character orthogonality
  and Euler factors; the new work here is the `h = 4` verification (both `C₄`
  and `C₂×C₂`) and the explicit genus-product check for `D = −84`.
