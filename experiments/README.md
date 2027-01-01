# Experiments — numerical verification

Run: `python3 pythagorean_zeta_experiments.py` (needs `mpmath`).
Captured output: `output.txt`.

**Date:** 2026-12-29. Status: numerical checks, not proofs.

---

## What is checked

### 1. Closed form of the Berggren tree zeta
Direct sum over admissible hypotenuses (`a(c)=2^{ω(c)−1}` if all primes `≡ 1 (4)`, `c>1`)
compared with
`Z(s) = ½( ζ(s)L(s,χ₄)/((1+2^{−s})ζ(2s)) − 1 )`.

| s | direct | formula | diff |
|---|---|---|---|
| 2 | 0.0568399112289 | 0.0568403090662 | −3.98e−7 (direct tail) |
| 3 | 0.00883235728779 | 0.00883235728828 | −4.97e−13 |

### 2. Character-twisted Berggren zeta
`Z_ψ(s) = Σ a(c)ψ(c)c^{−s}` vs
`½( L(s,ψ)L(s,ψχ₄)/((1+ψ(2)2^{−s}) L(2s,ψ²)) − 1 )`
for ψ = principal mod 1, χ₄, principal mod 3, χ₃ (odd), χ₅ (even).
All agree to truncation precision (≈ 1e−10 at s = 2, ≈ 1e−15 at s = 3; the s = 2 direct
truncation error with N = 400000 is ≈ 4e−7 and identical across characters).

### 3. The d = 2 Pythagorean cousin (ℚ(√−2))
Direct `S_2(s) = Σ_{m,n≥1, gcd=1} (m²+2n²)^{−s}` vs
`½·ζ(s)L(s,χ_{−8})/ζ(2s) − ½ − ½·2^{−s}`.
Agreement at s = 2 to 2.75e−7 (tail) and s = 3 to 1.2e−13.

### 4. Angle-twist = Hecke L-function of ℚ(i)
For k = 4, 8:
`Σ_w cos(k θ(w)) c(w)^{−s}` (θ the Euclid-seed angle) vs
`½( L(s,ψ_k)·(1 − e^{iπk/4}2^{−s}) / ((1−2^{−2s})ζ(2s)) − 1 )`,
where `L(s,ψ_k)` is the Hecke L-function of ℚ(i) with infinity type k, computed by its
Euler product over primes (`p≡1`: `(1−e^{ikθ_p}p^{−s})^{−1}(1−e^{−ikθ_p}p^{−s})^{−1}`;
`p≡3`: `(1−p^{−2s})^{−1}`; `2`: `(1−e^{iπk/4}2^{−s})^{−1}`).
Agreement: k=4 at s=2 to 3.2e−10, s=3 to 6.4e−16; k=8 at s=2 to 1.4e−10, s=3 to 1.8e−15.

### 5. The residue
`(s−1)Z(s) → 1/(2π) = 0.1591549430919…`:
at s = 1.1 → 0.14464; 1.01 → 0.15765; 1.001 → 0.15900; 1.0001 → 0.15914.

---

## Discovered / corrected along the way

- `mpmath.dirichlet(s, chi)` is **residue-indexed**: `chi[i] = χ(i)` for `i = 0..q−1`
  (`chi[0] = 0` for a character mod q). Character lists must be built accordingly;
  e.g. χ₄ = `[0,1,0,-1]`, χ₃ = `[0,1,-1]`, χ₅ = `[0,1,-1,-1,1]`,
  χ_{−8} = `[0,1,0,1,0,-1,0,-1]`.
- The angle-twist formula needs the **unit-ideal correction `−1/2`**:
  the Euler product counts the unit ideal (norm 1, angle 0) once, and each seed orbit
  contributes `2 cos(kθ)`, so `C_k = 1 + 2 Σ_seeds cos(kθ)c^{−s}`.
- The ramified prime `1+i` contributes `ψ_k((1+i)) = e^{iπk/4}`; for k = 4 this is `−1`,
  giving the local factor `(1+2^{−s})^{−1}` — and the correction factor
  `(1−e^{iπk/4}2^{−s})/(1−2^{−2s})`.
- For k not divisible by 4 the character `(z/|z|)^k` is not invariant under `i ↔ iz`; one
  then needs a finite character of the unit group to compensate (a ray-class character in
  gln's sense). We verified k ≡ 0 (mod 4).

---

## Files
- `pythagorean_zeta_experiments.py` — round 1 reproducible all-in-one script.
- `output.txt` — captured round 1 run.

## Round 2 (`pythagorean_zeta_round2.py`, output in `output_round2.txt`)
- **A. Universal primitive-element zeta** `P_K(s) = w_K ζ_K(s)/ζ(2s)` verified at s = 2, 3
  for `D = −4, −8, −3, −7` (direct box sums vs `w_K ζ(s)L(s,χ_D)/ζ(2s)`).
- **B. Residue** `12 h/(π√D)` cross-checked against `w_K L(1,χ_D)/ζ(2)` for all four.
- **C. Eisensteinian forest zeta** (Zimhoni seeds `m>n>0, gcd=1, m≢n mod 3`):
  `Σ (m²+mn+n²)^{-s} = ½(ζ(s)L(s,χ_{−3})/((1+3^{−s})ζ(2s)) − 1)` verified at s = 2, 3;
  all-seeds variant `½(ζ(s)L(s,χ_{−3})/ζ(2s) − 1 − 3^{−s})` also verified.
- **D. Q(√−3) Hecke angle twist** (infinity type 6):
  `Σ_{primitive z ∈ ℤ[ω]} e^{6iθ} N(z)^{-s} = 6 L(s,ψ_6)/ζ(2s)` verified at s = 2
  (direct 5.226537665 vs 5.226537441, imag 1e−18).

## Round 3 (`pythagorean_zeta_round3.py`, output in `output_round3.txt`)
- **A. Residue independent of h**: for `D = −20` (h=2), `(s−1)P(s) → 12/(π√20) =
  0.854115…` as `s → 1⁺` (0.85426 at s=1.0001).
- **B. Class number 2**: `P_K = [ζ_K + L(χ_{d1})L(χ_{d2})]/ζ(2s)` for `D = d1 d2`
  verified at s=2,3 for `D = −20 = (−4)·5`, `−15 = 5·(−3)`, `−24 = 8·(−3)`
  (s=3 diffs ~ 2e−12).
- **C. Counting error** `A(X) − X/(2π)` for `X ≤ 1.5e6`: at X=1e6 A=159139 vs
  X/(2π)=159154.9 (error −15.94; `X^{1/4}=31.6`). Poles of `Z` at `ρ/2` predict
  error ~`X^{1/4}` under RH (plus bounded log-periodic terms from the `Re=0` poles).

## Round 4 (`pythagorean_zeta_round4.py`, output in `output_round4.txt`)
- **A. Leg zetas**: direct sums vs `Z_a = ½((1−2^{-s})/(1+2^{-s})ζ(s)²/ζ(2s) − 1)` and
  `Z_b = 2^{-2s}ζ(s)²/((1+2^{-s})ζ(2s))` at s = 2, 3; both `(s−1)²Z → 1/π²`.
  (Gotcha: the leg zetas have **double** poles at s = 1, not simple; the "residue" is
  the leading coefficient `1/π²` of the double pole.)
- **B. Class number 3, D=−23**: `P_{-23} = (2/3)(ζ_K + 2L(s,χ))/ζ(2s)` with the order-3
  class group character computed by Gauss reduction of binary quadratic forms;
  verified at s = 2 (tail 4e-6) and s = 3 (1.5e-11). `L(χ) = L(χ̄)` is real.

## Round 5 (`pythagorean_zeta_round5.py`, output in `output_round5.txt`)
- **A. Area = Witten B₂**: `Z_Δ(s) = A_all(s)/((1+2^{-2s})ζ(4s))`, where
  `A_all(s) = Σ_{m,n≥1}[m n (m+n)(m+2n)]^{-s} = ξ_{B₂}(s)`. Verified at s = 2, 3.
  Exact values (rational reconstruction): `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138`,
  `Z_Δ(6)=20757175/968383680827`.
- **B. Area counting**: `#seeds (Δ≤X)/√X`: 0.490 (10⁵), 0.501 (10⁶), 0.512 (10⁷),
  0.517 (10⁸) → Lambek–Moser `Γ(1/4)²/(√2 π^{5/2}) ≈ 0.53134`, matching the residue
  at s = 1/2 from `Res ξ_{B₂} = Γ(1/4)²/(8√(2π))`.
- **C. Second moment**: `M₂/(X log X)` = 0.0309 (10⁴), 0.0289 (10⁵), 0.0276 (10⁶),
  0.0274 (2·10⁶); candidate constant `H(1)/4 ≈ 0.0214` (slow convergence).
- **D. Perimeter**: verified decomposition `S_o+S_e = F + F_oo` with
  `F = ½(ζ(s)²/ζ(2s)−1)`, `F_oo = ½((1−2^{-s})/(1+2^{-s})ζ(s)²/ζ(2s)−1)`; the
  remainder `D = S_o−S_e` is an alternating Euler double sum (no closed form).

### Gotchas (round 2)
- In the hexagonal lattice the *boundary* of the 30° fundamental wedge contains primitive
  points: the norm-3 orbit of `2+ω` at angle 30° (six points). Hence
  `P_3 = 6 + 6·3^{-s} + 12·W_E^{all}`; forgetting the boundary term breaks the formula.
- Zimhoni's `m ≢ n (mod 3)` condition is exactly exclusion of the ramified prime
  `1−ω` (norm 3; `m−n ≡ 0 ⟺ m+2n ≡ 0`), which multiplies the closed form by
  `(1+3^{-s})^{-1}` relative to the all-seeds version.
- For ℚ(√−3) and infinity type k, the units μ₆ force `6 | k`; for k = 6, the ramified
  prime `1−ω` has angle `−π/6` so `ψ_6(𝔭)=−1`, and the primitive local `1−3^{-s}`
  equals `(1−3^{-2s})/(1+3^{-s})` — correction `1`. (Corrected from an earlier sign
  slip: it is `−1`, not `+1`.)
