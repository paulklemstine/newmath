# An explicit formula for primitive Pythagorean triangles

*Research note — 2026-12-29. Draft; all statements below are derived by hand and
checked numerically, not peer-reviewed.*

## Abstract

Using the closed form of the Berggren-tree zeta function
`Z(s)=½(ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s))−1)`, Perron's formula yields an explicit formula
for the weighted count of primitive Pythagorean triples by hypotenuse. Its error term
is a sum over the zeros of the Riemann zeta function at **half their positions**:
the poles of `Z` sit at `s=ρ/2`. Under RH the error is `O(X^{1/4+ε})`. We compare with
numerical counts up to `X=1.5·10⁶`.

---

## 1. Setup

Let `a(n)=2^{ω(n)−1}` if `n>1` is odd and every prime factor of `n` is `≡1 (mod 4)`,
and `a(n)=0` otherwise. Then for `Re s>1`
```
Z(s) := Σ_{n≥1} a(n) n^{-s} = ½ ( ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s)) − 1 ).
```
(Indeed `a(n)` counts primitive Pythagorean triples with hypotenuse `n`; the formula is
Theorem 1.1 of `short-paper.md`.) Write
```
A(X) = Σ_{n≤X} a(n),      X ≥ 2.
```
The residue of `Z` at `s=1` is `1/(2π)`, so `A(X) ~ X/(2π)` (Lehmer 1900).

## 2. Poles and residues

Write
```
T(s) = ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s)),   Z(s) = ½(T(s)−1).
```
The singularities of `Z` are:

1. **`s=1`**: simple pole, `Res_{s=1} Z = 1/(2π)`.
2. **`s=ρ/2`** where `ζ(ρ)=0`. If `ρ` is a simple zero of ζ and
   `ζ(ρ/2)L(ρ/2,χ₄) ≠ 0`, this is a simple pole with
   ```
   Res_{s=ρ/2} Z(s) = ζ(ρ/2)L(ρ/2,χ₄) / (4 (1+2^{-ρ/2}) ζ′(ρ)).
   ```
   (Proof: near `s=ρ/2`, `ζ(2s)=2ζ′(ρ)(s−ρ/2)+O((s−ρ/2)²)`; the other factors are
   analytic.) Trivial zeros `ρ=−2m` give poles at `s=−m`; these do not contribute to
   Perron's formula in the range `X>1` in the same way and require a separate contour
   treatment.
3. **`1+2^{-s}=0`**: `s_m = −(2m+1)πi/ln 2` (`m∈ℤ`). These are simple poles with
   ```
   Res_{s=s_m} Z(s) = ½ · ζ(s_m)L(s_m,χ₄) / (ln 2 · ζ(2s_m)).
   ```
   (Since `2^{-s_m}=−1`, the derivative of `1+2^{-s}` at `s_m` is `ln 2`.)
4. No other singularities: `L(s,χ₄)` is entire, `ζ(s)` has only the pole at 1 and
   zeros, `1+2^{-s}` has only the zeros above, and `ζ(2s)` has poles at `s=1/2` and
   zeros at `ρ/2`. At `s=1/2`, `1/ζ(2s)` has a zero, so no pole.

## 3. Perron's formula

For `X>1` not an integer,
```
A(X) = (1/2πi) ∫_{c−i∞}^{c+i∞} Z(s) X^s / s ds,      c > 2.
```
Shift the contour to `Re s = σ` with `0 < σ < 1/2` (or further left with smoothing).
The residue at `s=1` contributes `X/(2π)`. Each remaining pole of `Z` at `s_0`
contributes its residue times `X^{s_0}/s_0`. Writing `s_0=ρ/2`:
```
Res_{s=ρ/2} [Z(s) X^s/s] = ζ(ρ/2)L(ρ/2,χ₄) / (2ρ(1+2^{-ρ/2})ζ′(ρ)) · X^{ρ/2}.
```
Hence (in a truncated, symmetric sense)
```
A(X) = X/(2π)
      + Σ_{|Im ρ| ≤ T} [ ζ(ρ/2)L(ρ/2,χ₄) / (2ρ(1+2^{-ρ/2})ζ′(ρ)) ] X^{ρ/2}
      + ½ Σ_{|m| ≤ M} [ ζ(s_m)L(s_m,χ₄)/(ln 2 · ζ(2s_m)) ] X^{s_m}/s_m
      + R(X,T,M).
```
Since `s_m` is purely imaginary, `|X^{s_m}/s_m|` is bounded (with terms `~1/|m|`), so
the `1+2^{-s}` poles contribute a bounded, log-periodic function of `X` (period 2 in
`log₂ X`), subject to convergence of the symmetric sum.

## 4. Riemann Hypothesis and the error term

The non-trivial zeros satisfy `0 < Re ρ < 1` (classical zero-free line). Therefore the
poles `ρ/2` lie in the strip `0 < Re s < 1/2`. Under RH they all lie on `Re s=1/4`.

**Consequence (under RH).** For every `ε>0`,
```
A(X) = X/(2π) + O(X^{1/4+ε})
```
(with a more precise explicit oscillating term as above). Without RH, if
`sup_{ζ(ρ)=0} Re ρ = β`, the error is `O(X^{β/2+ε})`.

**Reformulation of RH (modulo non-cancellation).** If every pole of `Z` in
`0 < Re s < 1/2` lies on `Re s=1/4`, then RH holds provided no zero `ρ` of ζ is
cancelled by `ζ(ρ/2)L(ρ/2,χ₄)=0`. The converse (RH ⇒ pole locations) is unconditional
given the pole description. Cancellations are the only gap in the equivalence as
stated.

## 5. Numerical illustration

We sieved `a(n)` for `n ≤ 1.5·10⁶` and compared with `X/(2π)`:

| `X` | `A(X)` | `X/(2π)` | error | error/`X^{1/4}` |
|---|---|---|---|---|
| 1 000 | 158 | 159.15 | −1.15 | −0.205 |
| 10 000 | 1 593 | 1 591.55 | +1.45 | +0.145 |
| 100 000 | 15 919 | 15 915.49 | +3.51 | +0.197 |
| 1 000 000 | 159 139 | 159 154.94 | −15.94 | −0.504 |
| 1 500 000 | 238 724 | 238 732.41 | −8.41 | −0.240 |

The error is consistent with the `X^{1/4}` scale; these small values of `X` only probe
the first few half-scaled zeros, and the table is not evidence for RH.

## 6. Caveats

- Perron's formula requires `X∉ℕ` (or a convention at integers) and the contour shift
  needs growth estimates in vertical strips.
- The sum over zeros is only conditionally convergent; a rigorous proof requires
  symmetric truncation and an estimate for `R(X,T,M)`.
- Simple zeros of ζ and non-cancellation at `ρ/2` are assumed for the residue formula.
- Trivial zeros of ζ (poles at negative integers) contribute to Perron's formula for
  `X>1` with `X^{−m}` terms; after summing they are absorbed into the constant/O-term.
- No claim about RH is made.

## 7. Related literature

Explicit formulae for counting functions of this type are classical (Perron, Landau,
Ingram, Selberg; for Dirichlet divisor problems and sums of two squares). What is
specific here is the concrete tree zeta `Z(s)`, whose denominator `ζ(2s)` places the
poles at half the ζ zeros rather than at the ζ zeros themselves; the resulting error
scale `X^{1/4}` (under RH) is the counterpart of the `X^{1/2}` error in Dirichlet's
divisor problem.
