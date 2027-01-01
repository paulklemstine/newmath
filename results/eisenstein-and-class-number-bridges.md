# The forest next door — Eisensteinian tree zeta, primitive element zeta, and class numbers

**Date:** 2026-12-29 (second session).
**Experiments:** `../experiments/pythagorean_zeta_round2.py` → `output_round2.txt`.
**Related:** `berggren-zeta-closed-form.md`, `gln-bridge.md`.

---

## 0. Summary of the three new identities

1. **Universal primitive-element zeta** (imaginary quadratic, class number 1):
   ```
   P_K(s) := Σ_{z ∈ O_K\{0}, primitive} N(z)^{-s} = w_K · ζ_K(s) / ζ(2s),   Re s > 1.
   ```
   Verified numerically for `D = −4, −8, −3, −7` (`K = ℚ(i), ℚ(√−2), ℚ(√−3), ℚ(√−7)`)
   at `s = 2, 3`.

2. **Its residue is `12/(π√|D_K|)` — independent of `h_K` and `w_K` (corrected 2026-12-29).**
   For `h_K = 1` the formula reads `Res_{s=1} P_K(s) = 12·h_K / (π·√|D_K|)` (with `h_K = 1`);
   the general computation (see §2 and the round-3 correction in
   `riemann-zeros-and-class-groups.md`) gives
   ```
   Res_{s=1} P_K(s) = 12 / (π·√|D_K|)   for every imaginary quadratic field K
   ```
   because the `w_K/h_K` from the character sum cancels the `h_K/w_K` in the class
   number formula. Values: `D=−4 → 1.9099`, `−8 → 1.3505`, `−3 → 2.2053`, `−7 → 1.4437`
   (all `h=1`, so both formulas agree); `D=−20 (h=2)` gives `12/(π√20) = 0.8541`,
   which we verified numerically.

3. **Eisensteinian forest zeta** (Zimhoni's 2020 five-matrix, two-root forest of
   primitive 60°/120° triangles):
   ```
   W_E(s) = Σ_{m>n>0, gcd=1, m≢n (mod 3)} (m² + m n + n²)^{-s}
          = ½ · ( ζ(s)·L(s,χ_{−3}) / ((1 + 3^{-s})·ζ(2s)) − 1 ).
   ```
   Verified at `s = 2, 3`; direct sums match to 1e−7 (tail) and 4e−13.
   Without the `m ≢ n (mod 3)` exclusion (all primitive elements of `ℤ[ω]` in the wedge):
   `½(ζ(s)L(s,χ_{−3})/ζ(2s) − 1 − 3^{−s})`.

4. **Hecke angle-twist for ℚ(√−3)** (infinity type 6, allowed because units `μ₆` force
   `6 | k`):
   ```
   Σ_{primitive z ∈ ℤ[ω]} e^{6iθ(z)} N(z)^{-s} = 6·L(s,ψ_6)/ζ(2s),
   ```
   verified at `s = 2` (direct 5.2265377 vs formula 5.2265374).

---

## 1. The universal primitive-element zeta

Let `K` be an imaginary quadratic field with maximal order `O_K`, discriminant `D_K`,
`w_K` units, class number `h_K`. An element `z ∈ O_K` is **primitive** if it is not
divisible by any rational integer `> 1` (equivalently `(z)` is not contained in `(p)`
for any rational prime `p`).

**Claim.** If `h_K = 1`:
```
P_K(s) := Σ_{z ∈ O_K\{0}, primitive} N(z)^{-s} = w_K · ζ_K(s)/ζ(2s),   Re s > 1.
```

**Proof sketch.** Since `h_K = 1`, `O_K` is a PID and the nonzero elements modulo units
correspond to nonzero ideals; each principal ideal has `w_K` generators.
The ideal Euler product is
```
Σ_{primitive ideals} N(I)^{-s} = ∏_p (local),
```
where at a rational prime `p`:
- `p` split, `(p) = 𝔭𝔭̄`: primitive means not both `v_𝔭, v_𝔭̄ ≥ 1`:
  local `= 1 + 2Σ_{a≥1} p^{-as} = (1+p^{-s})/(1−p^{-s})`
  `= (1−p^{-2s})/(1−p^{-s})²` = local factor of `ζ_K(s)/ζ(2s)`;
- `p` inert: `(p)` prime, primitive excludes `(p) | I`: local `= 1`
  `= (1−p^{-2s})/(1−p^{-2s})` = local factor of `ζ_K/ζ(2s)`;
- `p` ramified, `(p) = 𝔭²`: primitive excludes `v_𝔭 ≥ 2`, allows `v_𝔭 ∈ {0,1}`:
  local `= 1 + p^{-s} = (1−p^{-2s})/(1−p^{-s})` = local factor of `ζ_K/ζ(2s)`.

Multiply by `w_K`. ∎

### Numerical check (direct box sum, `M = 500`)

| field | `w` | direct s=2 | formula s=2 | diff | direct s=3 | formula s=3 | diff |
|---|---|---|---|---|---|---|---|
| `ℚ(i)` `D=−4` | 4 | 5.56839685 | 5.568403091 | −6.2e−6 | 4.579491216 | 4.579491216 | −1.1e−11 |
| `ℚ(√−2)` `D=−8` | 2 | 3.236400412 | 3.236403794 | −3.4e−6 | 2.42864197 | 2.42864197 | −4.8e−12 |
| `ℚ(√−3)` `D=−3` | 6 | 7.124614565 | 7.124623673 | −9.1e−6 | 6.2671893 | 6.2671893 | −2.0e−11 |
| `ℚ(√−7)` `D=−7` | 2 | 3.501429517 | 3.501433564 | −4.1e−6 | 2.583711696 | 2.583711696 | −6.5e−12 |

(`diff` at `s = 2` is the boundary-tail of the box sum: `≈ M^{2−2s}`.)

**Remark.** `ℚ(√−7)` is a PID but **not** norm-Euclidean — the identity only uses
`h_K = 1` (PID), not Euclidean-ness.

### If `h_K > 1`
`P_K(s) = w_K · Σ_{primitive principal ideals} N(I)^{-s}`. The indicator of the
principal class is `(1/h) Σ_{χ ∈ Cl(K)^∨} χ(I)`, so
```
P_K(s) = (w_K/h) Σ_χ  (twisted primitive ideal series of χ),
```
where each twisted series is `L(s,χ)` times local corrections at ramified primes
(`χ` is a finite-order Hecke/class-group character; compare gln's
`NumberField.classNumber`, `exists_pow_classNumber_eq_span`, `OfRayCharacter`).
So the *class group* is the obstruction to a single closed form — and the twisted
L-functions are the visible characters.

---

## 2. The residue — independent of the class number (corrected)

By the analytic class number formula for imaginary quadratic fields:
```
Res_{s=1} ζ_K(s) = 2π h_K / (w_K √|D_K|).
```

For `h_K = 1` we have `P_K = w_K ζ_K/ζ(2s)` and
```
Res_{s=1} P_K(s) = w_K · (2π h_K /(w_K √|D_K|)) / (π²/6) = 12 h_K / (π √|D_K|)
                 = 12 / (π √|D_K|)        (since h_K = 1).
```

**Correction for general `h_K` (round 3).** The general character decomposition is
`P_K(s) = (w_K/h_K)·(1/ζ(2s))·Σ_{χ ∈ Cl(K)^∨} L_K(s,χ)` (see
`riemann-zeros-and-class-groups.md`). Only the trivial character has a pole at
`s = 1`, so
```
Res_{s=1} P_K(s) = (w_K/h_K)·Res ζ_K/ζ(2) = (w_K/h_K)·(2π h_K/(w_K √|D_K|)) / (π²/6)
                 = 12 / (π √|D_K|).
```
The `w_K` **and** the `h_K` cancel: the residue is independent of the class number.
The class number instead sits in the *finite part* (the non-trivial class-group
`L`-values at `s = 1`). For `h_K = 1` the two formulas coincide trivially.
For `D = −20` (`h = 2`) we confirmed numerically `(s−1)P(s) → 12/(π√20) = 0.8541`.

| `D` | `w` | `h` | `12/(π√D)` (correct general) | `w·L(1,χ_D)/ζ(2)` |
|---|---|---|---|---|
| −4 | 4 | 1 | 1.9098593171 | 1.9098593171 |
| −8 | 2 | 1 | 1.35047447424 | 1.35047447424 |
| −3 | 6 | 1 | 2.20531558169 | 2.20531558169 |
| −7 | 2 | 1 | 1.44371794062 | 1.44371794062 |
| −20 | 2 | 2 | 0.85411505210 | (trivial term only; nontrivial chars finite) |

**Connection to the Heegner–Stark list.** The imaginary quadratic fields with
`h_K = 1` are `D ∈ {−3, −4, −7, −8, −11, −19, −43, −67, −163}` (nine). Each gives a
closed-form primitive-element zeta; our four verified examples are the first four.
For `h > 1` the closed form becomes a finite character sum over `Cl(K)^∨`
(round 3: verified for `D = −20, −15, −24`).

**gln/Mathlib status.** gln has `dedekindZeta`, `dedekindZeta_residue`
(Mathlib), `NumberField.classNumber`, `exists_pow_classNumber_eq_span`
(`ForMathlib/NumberTheory/NumberField/Ideals.lean`), and Dedekind zero-freeness
(`entireZeta_ne_zero`). We did **not** find a proof of the analytic class number
formula in gln (`grep classNumber` gives only ideal-power and unit-rank facts).
A machine-checked instance of `Res ζ_K = 2πh/(w√D)` — or of
`Res P_K = 12/(π√D)` (corrected; independent of `h`) — would be a genuinely new
formalization target, and our `P_K` gives it a concrete combinatorial packaging.

---

## 3. The Eisensteinian forest

**Literature:** Zimhoni, *A Forest of Eisensteinian Triangles*, Amer. Math. Monthly
(2020), arXiv:1904.11782 — every primitive integer triangle with a 60°/120° angle
("Eisensteinian triangle") is obtained exactly once from one of two roots
`(7,8,5)`, `(13,15,7)` by products of five fixed matrices (a forest of binary trees).

**Parametrization** (Zimhoni Thm 1.1; via the Eisenstein integers `ℤ[ω]`, `ω = e^{2πi/3}`):
seeds `(m,n)` with `m > n > 0`, `gcd(m,n) = 1`, `m ≢ n (mod 3)`; sides
`m² + mn + n²`, `m² + 2mn`, and `n² + 2mn` (or `m² − n²`); the "hypotenuse"
`c = m² + mn + n²` is the norm of the Eisenstein integer `m − nω` (equivalently,
setting `a = m+n`, `b = n`, the norm `a² − ab + b²` on the wedge `a > 2b > 0`).

**The forest zeta.** With `χ_{−3}` the odd quadratic character mod 3:
```
W_E(s) = Σ_{m>n>0, gcd=1, m≢n (mod 3)} (m² + mn + n²)^{-s}
       = ½ · ( ζ(s)·L(s,χ_{−3}) / ((1 + 3^{-s})·ζ(2s)) − 1 ).
```
Checked at `s = 2` (0.03434643 vs 0.03434678, tail diff 3.5e−7) and `s = 3`
(0.003613425919 vs 0.003613425919, diff 4.3e−13).

**Derivation** (structurally parallel to Berggren):
1. `ℤ[ω]` has class number 1 and `w = 6` units; primitive elements ↔ primitive ideals,
   `P_3(s) = 6 ζ_K(s)/ζ(2s)` (§1), `ζ_K = ζ·L(·,χ_{−3})`.
2. The 60°-wedge `0 < arg z < 30°` is a fundamental domain for the dihedral symmetry of
   the hexagonal lattice; a generic orbit has 12 elements, so
   `P_3 = 6 + 6·3^{-s} + 12·W_E^{all}` where the `6` is the units and `6·3^{-s}` is the
   orbit of the norm-3 boundary element `2+ω` (anger 30°).
3. Zimhoni's primitivity condition `m ≢ n (mod 3)` excludes elements divisible by the
   ramified prime `1−ω` (norm 3). Removing the local factor `(1+3^{-s})` and
   counting gives
   `W_E(s) = ½(ζ_K(s)/((1+3^{-s})ζ(2s)) − 1)`.

**Without the mod-3 exclusion** the same Euler-product derivation gives
`W_E^{all}(s) = ½(ζ_K(s)/ζ(2s) − 1 − 3^{-s})` (verified).

**Why the `(1+3^{-s})`:** primes `p ≡ 1 (3)` split, `p ≡ 2 (3)` inert; the ramified prime
`3 = −(1−ω)²` contributes a local factor `1 + 3^{-s}` to the primitive sum, and the
`m ≢ n (mod 3)` condition removes it. The exact analogue of the `(1+2^{-s})` in the
Berggren formula.

---

## 4. The ℚ(√−3) Hecke angle twist (infinity type 6)

For `K = ℚ(√−3)` the unit group is `μ_6`, so the archimedean character
`z ↦ (z/|z|)^k` is well-defined on ideals iff `6 | k`. For `k = 6`, with `ψ_6` the
conductor-1 Hecke character of infinity type 6,
```
Σ_{primitive z ∈ ℤ[ω]} e^{6iθ(z)} N(z)^{-s} = 6·L(s,ψ_6)/ζ(2s)
```
checked numerically at `s = 2`: direct sum 5.226537665, `6 L(s,ψ_6)/ζ(2s) =
5.226537441` (truncation diff 2.2e−7), imaginary part 1e−18.

Why no `(1+…^{-s})` correction here? (corrected in round 6 audit) For `6 | k`, the
ramified prime `𝔭 = (1−ω)` has angle `−π/6`, so `ψ_k(𝔭) = e^{−iπk/6}`; for `k = 6`
this is `e^{−iπ} = −1` (not `+1`). The primitive local factor at 3 is
`1 + ψ_k(𝔭)3^{-s} = 1 − 3^{-s}`. Meanwhile
`L_local(s,ψ_k) = (1−ψ_k(𝔭)3^{-s})^{-1} = (1+3^{-s})^{-1}` and the local factor of
`1/ζ(2s)` is `1−3^{-2s}`, whose product `(1−3^{-2s})/(1+3^{-s}) = 1−3^{-s}` matches the
primitive local factor exactly. Correction = `1`. The numeric code used the local
factor `(1+3^{-s})^{-1}` for `L` (with `ψ_6(𝔭)=−1`), consistent with this.

The analogue for `K = ℚ(i)` (unit group `μ_4`, `4 | k`) is the verified formula in
`../experiments/README.md` Experiment 4.

---

## 5. gln cross-links (round 2)

| gln declaration | Path | Use here |
|---|---|---|
| `dedekindZeta`, `hasSum_dedekindZeta` | `ForMathlib/LFunction/Hecke/Series.lean` | `ζ_K` for `K = ℚ(√−d)`, `P_K` closed form |
| `entireZeta_ne_zero`, `entireZeta_eq_sub_one_mul_dedekindZeta` | `LFunction/Dedekind/Zeros.lean` | meromorphic continuation, zero-free `Re ≥ 1` |
| `exists_entire_completed_dedekindZeta` | `LFunction/Dedekind/Completed.lean` | Dedekind functional equation |
| `InfinityType`, `InfinityType.eval` | `NumberTheory/HeckeCharacter/InfinityType.lean` | angle twists `(z/|z|)^k` for `ℚ(√−3)` with `6|k` |
| `IsHeckeCharacter`, `normCoeff`, `LSeries` | `NumberTheory/HeckeCharacter/Defs.lean` | `L(s,ψ_k)` |
| `hecke_functional_equation` | `NumberTheory/HeckeLFunction/FunctionalEquation.lean` | completed FE for angle twists |
| `hasProd_LSeries_normCoeff` | `NumberTheory/HeckeLFunction/EulerProduct.lean` | Euler product |
| `classNumber`, `exists_pow_classNumber_eq_span` | Mathlib / `NumberField/Ideals.lean` | class number in the character count `h = |Cl(K)^∨|` and the finite parts |
| `dedekindZeta_residue` | Mathlib (used in `Density/Basic.lean`, `Dedekind/Zeros.lean`) | residue target `12/(π√D)` (independent of `h`) |
| `Modular/Forms/Hecke.lean`, `heckeCoeff`, `hasSum_heckeCoeff` | `ForMathlib/Modular/Forms/` | Hecke operators on theta-series side |
| `Modular/Expansions/LevelOne.lean` (`E₄`, `E₆`, `Δ`) | `ForMathlib/Modular/Expansions/` | level-1 modular forms; theta forms of level 3/4 would be new |

**Gaps / opportunities in gln:**
- no `GaussianInt`/`EisensteinInt` arithmetic, no `ℚ(i)`/`ℚ(√−3)` concrete instances;
- analytic class number formula (`dedekindZeta_residue` evaluation) not found;
- theta series of `ℤ[i]`/`ℤ[ω]` (weight 1, level 4/3) not in `Modular`;
- no `P_K` primitive-element decomposition (our clean identity).

**Pin note:** gln = v4.34.1 / Mathlib `d13f23b7…`; Catalog = v4.28.0.

---

## 6. What we can use for our own research

1. **A universal test family.** `P_K = w_K ζ_K/ζ(2s)` covers all nine Heegner fields;
   the residues `12/(π√|D|)` (independent of `h`) make a finite table of class number
   formula instances — a clean formalization target for gln/Mathlib. For `h > 1` the
   finite part encodes the class-group `L`-values (round 3).
2. **The Eisensteinian forest gives a second tree zeta.** The pair
   `Berggren ↔ Eisensteinian` (binary forests vs ternary tree) is a symmetry test-bed:
   the same proof works, the local factors change (`1+2^{-s}` vs `1+3^{-s}`), and the
   `χ_{−3}` / `χ_{−4}` characters swap.
3. **Angle twists give Hecke L-functions for the hexagonal lattice** (`k = 6`,
   `6 | k`) exactly as for the square lattice (`k = 4`, `4 | k`) — more concrete
   Hecke L-function examples inside gln's `InfinityType` API.
4. **Class group = what happens when the tree stops factoring.** For `h > 1` the
   primitive element sum is only over principal ideals; the class group characters
   appear as twists. This is a concrete *analytic* signature of the class group, and
   a natural next experiment (e.g. `D = −5`, `h = 2`, or `D = −15`, `h = 2`).
5. **Class number formula from a combinatorially defined series** — if formalized,
   a striking packaging: a diameter/angle-controlled sum over lattice points whose
   residue is `12/(π√D)` and whose finite-part character sum encodes the class group
   (not just `h`: see the round-3 correction).

---

## 7. Honest limitations

- Everything here is derived by hand and verified numerically; no Lean proof yet.
- For `h > 1` we have only sketched the class-group-character decomposition (local
  corrections at ramified primes need care); not numerically verified yet.
- The universal `P_K` proof uses `h_K = 1`; we verified four of the nine Heegner fields.
- `dedekindZeta_residue` and `classNumber` are Mathlib declarations; we did not build
  or inspect the Mathlib source of the analytic class number formula (grep suggests
  it is not stated in gln).
