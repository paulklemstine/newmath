# Half-scaled zeros and class-group characters — round 3

**Date:** 2026-12-29 (third session).
**Experiments:** `../experiments/pythagorean_zeta_round3.py` → `output_round3.txt`.
**Related:** `berggren-zeta-closed-form.md`, `eisenstein-and-class-number-bridges.md`, `gln-bridge.md`.

---

## 0. Summary

1. **Residue correction**: for every imaginary quadratic field `K`,
   ```
   Res_{s=1} P_K(s) = 12 / (π √|D_K|)
   ```
   **independent of `h_K` and `w_K`**. (The earlier `12h/(π√D)` claim was correct only
   for `h=1`, where it equals `12/(π√D)`.) The class number sits in the finite parts.
   Verified for `D = −20`, `h = 2`: `(s−1)P(s) → 0.8541 = 12/(π√20)`.

2. **Class number 2 formula (genus theory), verified**:
   ```
   P_K(s) = [ ζ_K(s) + L(s, χ_{d₁})·L(s, χ_{d₂}) ] / ζ(2s),    D = d₁ d₂,
   ```
   with `d₁, d₂` the two factor discriminants. Verified at `s = 2, 3` for
   `D = −20 = (−4)·5` (`L(χ_{−4})L(χ_5)`), `D = −15 = 5·(−3)` (`L(χ_5)L(χ_{−3})`),
   `D = −24 = 8·(−3)` (`L(χ_8)L(χ_{−3})`).

3. **General character decomposition** (conjectured general form, verified for h=1,2):
   ```
   P_K(s) = (w_K / (h_K ζ(2s))) · Σ_{χ ∈ Cl(K)^∨} L_K(s, χ),
   ```
   where `L_K(s, χ)` is the Hecke L-function of the class-group character `χ`.

4. **Zeros of ζ are the poles of the tree's zeta at half scale**: the poles of `Z`
   (besides `s=1` and the `Re=0` poles of `1+2^{-s}`) are the points `s = ρ/2` where
   `ρ` runs over the zeros of ζ. Hence under RH the non-trivial poles of `Z` lie on
   `Re s = 1/4`, and the counting error
   `A(X) = Σ_{c≤X} a(c) − X/(2π)` is `O(X^{1/4+ε})` under RH (with an explicit-formula
   expansion in the `ρ/2` residues below). Numerically at `X = 10⁶`:
   `A(X) = 159139` vs `X/(2π) = 159154.9`, error `−15.94`, `X^{1/4} = 31.6`.

5. **Puzzle fit with the lattice results**: the two rings used here, `ℤ[i]` and `ℤ[ω]`,
   are exactly the two lattices singled out by the catalog's rank-2 covering-ragidity
   theorem (`covRad_eq_third_iff`: `μ = λ₁/3` iff hexagonal or rectangular).

---

## 1. Residue correction

From `P_K(s) = (w_K/(h_K ζ(2s))) Σ_{χ ∈ Cl(K)^∨} L_K(s,χ)` (§3), only the trivial
character `χ = 1` has a pole at `s = 1` (the others are Hecke L-functions of
non-trivial finite-order characters, entire). So
```
Res_{s=1} P_K(s) = (w_K/h_K)·Res_{s=1} ζ_K(s) / ζ(2)
                 = (w_K/h_K)·(2π h_K/(w_K √|D_K|)) / (π²/6)
                 = 12/(π √|D_K|).
```
Both `w_K` and `h_K` cancel. Sanity check: for `h_K = 1`, `12/(π√D) = 12h/(π√D)`,
which is what we had.

Direct check `D = −20` (`h = 2, w = 2`, `K = ℚ(√−5)`), using the verified closed form
of §2:
```
s = 1.01   →  (s−1)P = 0.86810
s = 1.001  →  (s−1)P = 0.85552
s = 1.0001 →  (s−1)P = 0.85426
12/(π√20) = 0.854115052101
```

So the residue sees only the discriminant. The class number is *not* in the leading
term — it is in the finite values `L_K(1,χ)` of the non-trivial class-group characters
(the `h−1` extra terms that appear exactly when `h > 1`).

---

## 2. Class number 2: genus theory in the primitive-element zeta

Let `D = d₁ d₂` be the factorisation of a fundamental discriminant into two
fundamental discriminants (genus theory; e.g. `−20 = (−4)·5`, `−15 = 5·(−3)`,
`−24 = 8·(−3)`). The class group has `h = 2`; the non-trivial character `χ_gen` is the
genus character, a quadratic character on ideals.

The key identity: for `χ_d` a quadratic Dirichlet character, the Hecke character
`χ_d ∘ N` on ideals of `K` satisfies
```
L_K(s, χ_d ∘ N) = L(s, χ_d) · L(s, χ_d χ_D)
```
(a standard induction/Artin-factorisation identity; the right factor corresponds to
`χ_{d'}` when `D = d d'` — up to local factors at ramified primes, which coincide here).
The primitive ideal series is

```
Σ_{primitive ideals I} χ(I) N(I)^{-s} = L_K(s, χ)/ζ(2s)
```
for quadratic `χ` (the three local factors — split `(1+χ(p)p^{-s})/(1−χ(p)p^{-s})`,
inert `1`, ramified `1+χ(p)p^{-s}` — match `L_K(s,χ)/ζ(2s)` when `χ(p)² = 1`,
and the ramified values are the ones that make it exact).

Since `w_K/h_K = 2/2 = 1`, we get
```
P_K(s) = [ ζ_K(s) + L(s, χ_{d₁})·L(s, χ_{d₂}) ] / ζ(2s).
```

### Numerical verification (direct box sums, `M = 500`)

| `D` | `P_K` formula | direct s=2 | formula s=2 | diff | direct s=3 | formula s=3 | diff |
|---|---|---|---|---|---|---|---|
| −20 | `(ζ_K + L(χ_{−4})L(χ_5))/ζ(2s)` | 2.31208218336 | 2.31208400911 | −1.8e−6 | 2.04296559 | 2.04296559001 | −2.6e−12 |
| −15 | `(ζ_K + L(χ_5)L(χ_{−3}))/ζ(2s)` | 2.48041824453 | 2.48042053527 | −2.3e−6 | 2.08813365575 | 2.08813365575 | −3.5e−12 |
| −24 | `(ζ_K + L(χ_8)L(χ_{−3}))/ζ(2s)` | 2.23740534445 | 2.23740698582 | −1.6e−6 | 2.02723520279 | 2.02723520279 | −2.4e−12 |

(`diff` at s=2 is the box-tail, `M^{2−2s} ≈ 1e−6`.)

**Reading:** for `h=2` the primitive-element zeta is the average of two products of
Dirichlet L-functions: the trivial character's `ζ_K = ζ·L(χ_D)` and the genus
character's `L(χ_{d1})L(χ_{d2})`. The class group is visible exactly through this
character sum.

---

## 3. The zeros of ζ as the poles of the tree zeta (half scale)

From the closed form
```
Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1 + 2^{-s})·ζ(2s)) − 1 ):
```
- `s = 1`: simple pole, residue `1/(2π)` (from ζ(s));
- zeros of `ζ(2s)`: `s = ρ/2` for each zero `ρ` of ζ (non-trivial zeros `ρ ∈ (0,1)`
  as well as trivial `ρ = −2n`), unless cancelled by the numerator `ζ(s)L(s,χ₄)`
  (at a cancellation point the pole is removable or lower order);
- zeros of `1+2^{-s}`: `s = −(2m+1)πi/ln 2` on the line `Re s = 0`;
- no other poles (`L(s,χ₄)` is entire; `ζ(s)` has only `s=1`).

**RH rephrased.** The nontrivial zeros of ζ are in `0 < Re ρ < 1`; their halves are in
`0 < Re s < 1/2`. So:
```
RH  ⟺  every pole of Z in the strip 0 < Re s < 1/2 lies on Re s = 1/4
        (modulo possible cancellations by the numerator).
```
The zeros of ζ at `ρ = 1/2 + iγ` become poles at `ρ/2 = 1/4 + iγ/2`: the ordinates are
**halved**. If ζ had a zero with `Re ρ > 1/2`, then `Z` would have a pole with
`Re s > 1/4` inside the strip.

**Explicit formula for the counting error.** Let `A(X) = Σ_{c≤X} a(c)` where
`a(c) = 2^{ω(c)−1}` on admissible hypotenuses. Perron:
```
A(X) = (1/2πi) ∫_{c₀−i∞}^{c₀+i∞} Z(s) X^s/s ds.
```
Shift the contour left. The residue at `s=1` gives `X/(2π)`. Each simple `ρ/2` pole
contributes (assuming `ρ` a simple zero of ζ and no numerator cancellation)
```
Res_{s=ρ/2} [Z(s) X^s/s] = ζ(ρ/2)·L(ρ/2,χ₄)/(2·ρ·(1+2^{-ρ/2})·ζ'(ρ)) · X^{ρ/2}.
```
The `Re s = 0` poles contribute bounded, periodic-in-`log₂ X` oscillations. Under RH
(the nontrivial poles on `Re = 1/4`):
```
A(X) = X/(2π) + O(X^{1/4+ε})   (+ bounded log-periodic term).
```
In general the error is governed by `X^{β/2}`, `β = sup {Re ρ : ζ(ρ)=0}`.

**Numerical sanity (not a proof).** Computing `A(X)` up to `X = 1.5e6`:

| X | A(X) | X/(2π) | error | error/X^{1/4} |
|---|---|---|---|---|
| 1000 | 158 | 159.15 | −1.15 | −0.205 |
| 10000 | 1593 | 1591.55 | +1.45 | +0.145 |
| 100000 | 15919 | 15915.49 | +3.51 | +0.197 |
| 1000000 | 159139 | 159154.94 | −15.94 | −0.504 |
| 1500000 | 238724 | 238732.41 | −8.41 | −0.240 |

The error is small and consistent with the `X^{1/4}` scale (only a handful of zeros
contribute at this height; a real test would need much larger `X`).

---

## 4. The two extremal lattices fit

From the catalog's rank-2 covering-radius theorem (`DiophantineLatticeCoveringRadius.lean`,
brief 04): `covRad_eq_third_iff` — the equality `μ = λ₁/3` in the sharp inequality
`λ₁/3 ≤ μ` holds **iff** the lattice is hexagonal or rectangular.

The two rings around which every closed form in this project is built are precisely
those two lattices:
- `ℤ[i]` — the square lattice (rectangular case) → Berggren tree, `L(s,χ₄)`;
- `ℤ[ω]` — the hexagonal lattice (`A₂`, hexagonal case) → Zimhoni forest, `L(s,χ_{−3})`.

The two extremal lattices of the plane are also the two arithmetic worlds whose
primitive-element zetas are explicit. Moreover both are the two imaginary quadratic
fields with unit groups larger than `{±1}` (`w = 4, 6`) and class number one. This is a
conceptual (not formal) unification of the lattice thread (brief 04) and the zeta
thread.

---

## 5. gln hooks for round 3

| What | gln / Mathlib | Note |
|---|---|---|
| Dedekind zeta, residues, zero-free `Re ≥ 1` | `dedekindZeta`, `dedekindZeta_residue`, `entireZeta_ne_zero` | `Res P_K = 12/(π√D)` is a formula for `dedekindZeta_residue` — not found in gln |
| `RiemannHypothesis F` | `ForMathlib/LFunction/Dedekind/Zeros.lean` (`def RiemannHypothesis`) | the reformulation "poles of Z on `Re=1/4`" can be stated over this |
| Hecke / class-group characters | `HeckeCharacter`, `OfRayCharacter`, `IsHeckeCharacter`, `LSeries (normCoeff ψ)` | `P_K = (w/h)Σ_χ L_K(s,χ)/ζ(2s)` is a statement about the finite-order Hecke characters of `K` |
| class number / class group | `NumberField.classNumber`, `ClassGroup`, `exists_pow_classNumber_eq_span` | `h = |Cl(K)^∨|` in the character sum |
| induction identity `L_K(s,χ∘N)=L(s,χ)L(s,χχ_D)` | — | a clean new formalization target (quadratic base change / Artin formalism; gln has `LFunction/Artin`) |

**Missing in gln** (state of the repo on 2026-12-29): analytic class number formula,
concrete quadratic-field instances (no `ℤ[i]`/`ℤ[ω]`), theta series, and the
`P_K = (w/h)Σ_χ` identity.

---

## 6. Honest limitations

- `P_K = (w_K/(h_K ζ(2s))) Σ_χ L_K(s,χ)` is proved here only for `h = 1` (elementary
  Euler product) and verified numerically for `h = 2`; no general proof written.
- The explicit Perron formula requires simple zeros and no numerator cancellation at
  `ρ/2`; the RH reformulation is stated modulo those standard genericity caveats.
- The numerical error table is a consistency check, not evidence for RH (the counting
  function at `X ~ 10⁶` probes only the first few zeros at half scale).
- All statements are derived/verified by hand and numerics, not Lean-formalized.
