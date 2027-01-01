# Round 11 — The Eisensteinian G₂ zeta: poles, counting, exact values, and B₂ multiple-zeta analogues

**Date:** 2026-12-29 (round 11). **Script:** `../experiments/pythagorean_zeta_round11_g2.py`.
**Output:** `../experiments/output_round11_g2.txt`. **Read first:** `round10/eisenstein-witten.md`,
`round10/unified-framework.md`, `results/area-witten-and-general-proof.md`,
`results/eisenstein-and-class-number-bridges.md`.
## 0. Verdict in one box
For Eisensteinian seeds `m>n>0, gcd(m,n)=1, m≢n (mod 3)`, with `d=m−n` and
`R=BCD=mn(m−n)(m+n)(2m+n)(m+2n)`, the identity

```
S_R(s) := Σ_seeds R^{-s} = A_{G₂}(s) / [(1+3^{-3s}) ζ(6s)]
       = ζ_{G₂}(s) / [120^s (1+3^{-3s}) ζ(6s)],       A_{G₂}=ξ_{G₂},
```

is exact (proved here; checked to `10^{-23}` at `s=2`, `10^{-32}` at `s=3`,
`10^{-38}` at `s=4`). Consequences developed below:
1. Poles in `Re s>0` are exactly `1/3` and `1/5`; the next error scale under RH is
   `Re=1/12` from `ζ(6s)^{-1}` at `s=ρ/6`.
2. `N(X)=#{seeds: R≤X}=c X^{1/3}+c' X^{1/5}+O(X^{1/12+ε})` (under RH + growth),
   with `c=0.2537136663…`, `c'=−0.1238363551…`; verified by exact enumeration to
   `X=10^{20}` (1,176,390 seeds), residual `RMS/X^{1/12}=0.32–0.45`.
3. Exact rational values: `S_R(2)=115/1614176`, `S_R(4)=155147407/32157134143800832`,
   `S_R(6)=1398513499367265425/4175902883662659256341124206592`; similarly for
   `Z_{ΔD}(2k)=(16/3)^k S_R(2k)`.
4. New Pythagorean invariants `F_L=(m²−n²)Δ` and `F_S=mn·Δ` are specializations of
   the **B₂ multiple Witten zeta** at `(2s,s,s,2s)` and `(s,2s,2s,s)`; rational at
   every even `s` by KMT, and at `s=2`: `P_L(2)=13/4146`, `P_S(2)=29/4146` (50-digit verified).
5. A `G₂` instance for the Lean catalog's `RootInvariants` is immediate from the
   existing `WittenZetaLeadingResidue.lean`; the residue `Γ(1/3)^3/(2^{8/3}3^{3/2}π)`
   needs no new analysis.
## 1. Exact identity, seed conditions, constants
`A=m²+mn+n²` (opposite `60°`), `B=m²+2mn=m(m+2n)`, `C=n²+2mn=n(2m+n)`,
`D=m²−n²=(m−n)(m+n)`, with `B=C+D`, `A²=B²+C²−BC=C²+D²+CD`. The `60°` triangle
has sides `A,B,C`, area `Δ=(√3/4)BC=(√3/4)mn(2m+n)(m+2n)`, inradius
`r=2Δ/P₆₀=(√3/2)mn`, perimeter `P₆₀=(2m+n)(m+2n)`, circumradius `R_c=A/√3`.
The twin `120°` triangle has sides `A,C,D`, area `Δ'=(√3/4)CD`. Hence
```
R := B C D = m n (m−n)(m+n)(2m+n)(m+2n),       Δ D = Δ' B = (√3/4) R.
```
With `d=m−n` (unimodular, `m=d+n`), `B=(d+n)(d+3n), C=n(2d+3n), D=d(d+2n)`, so
```
R = P_{G₂}(d,n) := d·n·(d+n)·(d+2n)·(d+3n)·(2d+3n),
```
the product of the six positive roots of `G₂`. The seed conditions become
`d≥1, n≥1, gcd(d,n)=1, 3∤d` (since `m≡n mod3 ⇔ d≡0 mod3`).

**Proof of the zeta identity.** Put `A_{G₂}(s)=Σ_{u,v≥1}P_{G₂}(u,v)^{-s}`.
(a) `(d,n)↦(3n,d)` bijects the positive quadrant onto `{(D,N):3|D}` and
`P_{G₂}(3n,d)=27P_{G₂}(d,n)`, so `Σ_{3|d}P_{G₂}^{-s}=3^{-3s}A_{G₂}(s)` and
`Σ_{3∤d}P_{G₂}^{-s}=(1−3^{-3s})A_{G₂}(s)`.
(b) Möbius over `g=gcd(d,n)` (necessarily `3∤g`), using homogeneity of degree `6`:
`Σ_{3∤g}μ(g)g^{-6s}=1/[(1−3^{-6s})ζ(6s)]`. Therefore
```
S_R(s) = [(1−3^{-3s})/(1−3^{-6s})] · A_{G₂}(s)/ζ(6s)
       = A_{G₂}(s)/[(1+3^{-3s})ζ(6s)].
```
Since `A_{G₂}=ξ_{G₂}=120^{-s}ζ_{G₂}` and `(4/√3)/120=√3/90`,
`Σ_seeds(ΔD)^{-s}=(4/√3)^s S_R(s)=(√3/90)^s ζ_{G₂}(s)/[(1+3^{-3s})ζ(6s)]`.

**High-precision recomputation.** Direct seed sums vs the formula:

| `s` | direct `S_R(s)` | formula | difference |
|---:|---:|---:|---:|
| 2 | 7.12437801082409848740030×10⁻⁵ | 7.12437801082409847988862×10⁻⁵ | 7.5×10⁻²³ |
| 3 | 5.80604473153153621171768×10⁻⁷ | 5.80604473153153621171768×10⁻⁷ | 6.4×10⁻³² |
| 4 | 4.824665229998703423156898523×10⁻⁹ | 4.824665229998703423156898523×10⁻⁹ | 1.8×10⁻³⁸ |
## 2. Poles and residues of `ζ_{G₂}` and of `S_R`
Literature used: Au, arXiv:2412.17196v4 (Tables 1, Thm 3.2, Cor 5.2, Example 5.5,
Conj 5.6); Matuzas, arXiv:2607.12728 (universal leading residue, Thm 2.1);
Komori–Matsumoto–Tsumura, arXiv:0907.0972 (G₂ special values). These are recent
preprints; the count below tests both positive poles numerically.

For `ξ_{G₂}(s)=Σ_{u,v≥1}P_{G₂}(u,v)^{-s}` (`N=6` roots, `r=2, h=6`) all poles are
simple (Au); nonvanishing at `k≡1,3,7,9 mod 10` is Au's Conj 5.6:

| pole `s` | residue `Res ξ_{G₂}(s)` | source |
|---:|---|---|
| `1/3` | `Γ(1/3)^3 / (2^{8/3}3^{3/2}π) = 0.185485445753717564…` | Matuzas Thm 2.1 (`r=2,h=6,|W|=12,detC=1,degrees 2,6`): `(π/18)Γ(2/3)/Γ(5/6)^2`; Au Thm 3.2 |
| `1/5` | `(2^{-1/5}+18^{-1/5})/5 · ζ(1/5) = −0.210125690720472650…` | Au Cor 5.2, Ex 5.5 |
| `k/5`, `k≤1`, `k≡1,3,7,9 mod 10` | simple; hypergeometric rational times `ζ(6s−1)` | Au Thm 5.1, Ex 5.5 |

No other poles occur; `s=0` is regular (`ξ_{G₂}(0)=5/12`), negative poles begin at
`s=−1/5,−3/5,−7/5,…`. Au's `1/5` residue is negative (`ζ(1/5)<0`); the slow double
sum does not test it easily, but the counting fit below confirms it (`c'` agrees to
`1.4×10^{-4}` after fixing `c`).

For `S_R(s)=ξ_{G₂}(s)/[(1+3^{-3s})ζ(6s)]`:
- At `s=1/3`: `Res S_R = r_{1/3}/[(1+1/3)ζ(2)] = 9r_{1/3}/(2π²) = 0.08457122210486984…`.
- At `s=1/5`: `Res S_R = r_{1/5}/[(1+3^{-3/5})ζ(6/5)] = −0.02476727102446811…`.
- `1+3^{-3s}=0` gives purely imaginary poles `s=−iπ(2m+1)/(3ln3)` (Re=0).
- `1/ζ(6s)` gives poles at `s=ρ/6` for nontrivial zeros `ρ` of `ζ` (Re=`1/12` under
  RH) and trivial zeros `s=−n/3`; cancellations with zeros of `ξ_{G₂}` affect only
  decaying terms (cf. B₂ caveat, round 9).
- The pole `s=−1/5` gives a decaying `O(X^{-1/5})` term; all other real poles are `<0`.
## 3. Counting asymptotic and numerical confirmation
Perron gives, with `c=3 Res_{1/3}S_R`, `c'=5 Res_{1/5}S_R`,
```
N(X) = c X^{1/3} + c' X^{1/5}
     + Σ_{ρ} [ ξ_{G₂}(ρ/6) / ((1+3^{-ρ/2}) ρ ζ'(ρ)) ] X^{ρ/6}
     + (log-periodic Re=0 terms) + O(X^{-1/5}),
```
and hence under RH, simple zeros, vertical-growth and non-cancellation (the B₂
contour caveat of round 10 remains):
```
c  = 27 r_{1/3}/(2π²) = 0.253713666314609524…
c' = (2^{-1/5}+18^{-1/5}) ζ(1/5) / [(1+3^{-3/5}) ζ(6/5)]
   = −0.123836355122340531…
N(X) = c X^{1/3} + c' X^{1/5} + O(X^{1/12+ε}).
```
Exact enumeration (one pass to `X=10^{20}`, 1.04 s, 1,176,390 seed values sorted):

| `X` | `N(X)` | `cX^{1/3}+c'X^{1/5}` | residual | `X^{1/12}` |
|---:|---:|---:|---:|---:|
| `10^6` | 22 | 23.4087 | −1.409 | 3.162 |
| `10^8` | 111 | 112.8334 | −1.833 | 4.642 |
| `10^10` | 533 | 534.2259 | −1.226 | 6.813 |
| `10^12` | 2506 | 2506.0304 | −0.030 | 10.000 |
| `10^14` | 11693 | 11698.2097 | −5.210 | 14.678 |
| `10^16` | 54460 | 54464.6850 | −4.685 | 21.544 |
| `10^18` | 253210 | 253220.6649 | −10.665 | 31.623 |
| `10^20` | 1176390 | 1176396.1569 | −6.157 | 46.416 |

OLS on 501 log-spaced points in `[10^{10},10^{20}]`: `c_fit=0.2537161677`
(rel. `9.9×10^{-6}`), `c'_fit=−0.124727` (joint fit; collinearity); fixing `c` at
the prediction gives `c'_fit=−0.1238535` (rel. `1.4×10^{-4}`). Two-decade residual
RMS `2.62, 4.25, 6.25, 10.09, 17.09`; divided by mid-window `X^{1/12}`:
`0.32, 0.35, 0.35, 0.39, 0.45` — stable, confirming the `X^{1/12}` scale rather
than `X^{1/4}` or `X^{1/6}`. The `c'` term is essential: at `10^{20}` it is `−40.5`,
while the residual after both terms is `−6.2`.
## 4. Exact rational special values
Witten's volume formula gives `ζ_{G₂}(2k) ∈ ℚ π^{12k}` (`N=6`), hence
`A_{G₂}(2k)=120^{-2k}ζ_{G₂}(2k)∈ℚπ^{12k}`. Also `ζ(12k)/π^{12k}∈ℚ` and
`1+3^{-6k}∈ℚ`, so **`S_R(2k)∈ℚ` and `Z_{ΔD}(2k)=(16/3)^kS_R(2k)∈ℚ` for every `k≥1`**.
Using the KMT G₂ values (`ζ₂((2k)^6,G₂)=A_{G₂}(2k)`):
```
A_{G₂}(2)/π^{12}  = 23/297904566960
A_{G₂}(4)/π^{24}  = 8165653/1445838676129559305994400000
A_{G₂}(6)/π^{36}  = 55940539974690617/131888156302530666544150214880458495963616000000
```
(direct double sums match to `2.7×10^{-18}`, `8.4×10^{-34}`, `1.7×10^{-43}`).
Dividing by `(1+3^{-6k})ζ(12k)`:

| `k` | `S_R(2k)` | `Z_{ΔD}(2k)=(16/3)^k S_R(2k)` |
|---:|---|---|
| 1 | `115/1614176` | `115/302658` |
| 2 | `155147407/32157134143800832` | `155147407/1130524247242998` |
| 3 | `1398513499367265425/4175902883662659256341124206592` | `1398513499367265425/27526703578831005840139246479` |

Numerically `7.1243780108240984874016×10^{-5}` (matches direct seed sum to
`1.3×10^{-26}`), `4.8246652299987034231569×10^{-9}`, and `3.34900867747345135045×10^{-13}`.
Denominators grow fast (Witten coefficients times Bernoulli denominators); `s=2,4,6`
are the practical table, higher even values follow once KMT G₂ rationals are computed.
## 5. Analogous invariants in the Pythagorean forest (new B₂ multiple-Witten identities)
Write `Z_{B₂}(s₁,s₂,s₃,s₄)=Σ_{u,v≥1}u^{-s₁}v^{-s₂}(u+v)^{-s₃}(u+2v)^{-s₄}`.
Pythagorean seeds have `d=m−n` odd, `n≥1, gcd(d,n)=1`; `Δ=d n(d+n)(d+2n)` is the
usual B₂ Witten product. Two natural sextics are
```
F_L = (m²−n²)·Δ = d² n(d+n)(d+2n)²   (leg a times area),
F_S = (mn)·Δ     = d n²(d+n)²(d+2n)    (half the other leg times area).
```
Their seed sums `P_L(s)=Σ F_L^{-s}`, `P_S(s)=Σ F_S^{-s}` satisfy
```
Z_L(s):=Z_{B₂}(2s,s,s,2s),   Z_S(s):=Z_{B₂}(s,2s,2s,s),
P_L(s) = [Z_L(s) − 16^{-s} Z_S(s)] / [(1−2^{-6s}) ζ(6s)],
P_S(s) = [Z_S(s) − 4^{-s} Z_L(s)] / [(1−2^{-6s}) ζ(6s)],
```
equivalently `Z_L(s)=ζ(6s)(P_L(s)+16^{-s}P_S(s))`, `Z_S(s)=ζ(6s)(P_S(s)+4^{-s}P_L(s))`.
Proof: for even `d=2u`, `F_L(2u,n)=16 F_S(n,u)` and `F_S(2u,n)=4 F_L(n,u)`; split
odd/even `d`, divide by the odd-divisor series `(1−2^{-6s})ζ(6s)`. At `s=2`
(direct sums to `10^{-21}`, tail `M^{-7}`):
```
P_L(2) = 13/4146 = 0.00313555233960443801254…
P_S(2) = 29/4146 = 0.00699469368065605402798…
```
The vectors `(2s,s,s,2s)` and `(s,2s,2s,s)` are constant on long/short root classes
of B₂, so at even `s=2k` they are positive even W-invariant multiple Witten
arguments; by the Komori–Matsumoto–Tsumura theorem (and PSp(2) explicit values)
`Z_L(2k),Z_S(2k)∈ℚπ^{12k}`, hence `P_L(2k),P_S(2k)∈ℚ`. These are genuine “area×side”
analogues with rational even values, but of a **multiple** B₂ Witten zeta (the
`BC₂`-type multiplicity pattern `2,1,1,2`), not a single-variable rank-2 Witten zeta.

**Other searches (all negative except known ones; finite tests, not proofs).**
(i) In the Eisenstein forest all 15 products of three natural quadratics
`{A,B,C,D,P₆₀,P₁₂₀}` at `s=2` were tested: only `B·C·D=R` gives a rational value.
(ii) In the Pythagorean forest degree-6 products of three natural quadratics give
only the `F_L,F_S` families (the duplicates `s·r=s_a·s_b=Δ` explain repeats); no
product involving the irreducible hypotenuse quadratic `c=d²+2dn+2n²`.
(iii) The Eisenstein cubic `d n(d+n)` has `S/A_{A₂}=0.95595` at `s=2`, `0.99334` at
`s=3`, not a constant multiple of the A₂ Witten zeta; `3∤d` breaks A₂ self-similarity.
(iv) Of the `C(6,4)=15` four-line subsets of G₂ roots, six are harmonic (projective
B₂), but only `{d,n,d+n,d+2n}` equals the full B₂ Witten form; under `3∤d` even it
is congruence-restricted, while the other five have cone/index obstructions.
(v) Rank-4 `D₄/F₄` Witten zetas need four summation variables; a two-parameter
triangle family is not expected to produce them (degree-6 scan found none).
## 6. Formalization path in the Lean catalog
`~/lean/Catalog/Algebra/WittenZetaLeadingResidue.lean` defines `RootInvariants` with
`rank, coxeter, properDegrees : Fin(rank−1)→ℕ, weylOrder, cartanDet` and universal
leading residue `(2(2π)^{r/2}√detC /(h|W|))·∏Γ(1−d_i/h)/Γ(1−1/h)^r`. For G₂:
`rank=2`, `coxeter=6`, `properDegrees=[2]` (exponents `1,5`, degrees `2,6`),
`weylOrder=12`, `cartanDet=1` (Cartan matrix `[[2,-1],[-3,2]]`). Then
```
g2.universalLeadingResidue
 = [2(2π)^1·1/(6·12)] · Γ(1−2/6)/Γ(1−1/6)^2
 = (π/18)·Γ(2/3)/Γ(5/6)^2 = Γ(1/3)^3/(2^{8/3}3^{3/2}π)
```
(using `Γ(1/3)Γ(2/3)=2π/√3` and `Γ(1/3)Γ(5/6)=2^{2/3}√π Γ(2/3)`; numerically
both sides agree to 35 digits in the script). This is `Res_{s=1/3}ξ_{G₂}`. Adding
`WittenZetaG2Instance.lean` mirroring the existing `WittenZetaB2Instance.lean`
(`g2 : RootInvariants` plus gamma evaluation) is straightforward. Transferring to
`ζ_{G₂}=120^s ξ_{G₂}` uses `ordinary_residue_from_normalized` with `K=120`; the
`S_R` constant also needs `ζ(2)=π²/6` and `1+1/3`. The Perron asymptotic and the
`ζ(6s)` scaled-zero clause are analytic and not in the current catalog.
## 7. Open items / honest caveats
- The residue at `1/5` and genuineness of the other `k/5` poles are taken from Au's
  preprint (Conj 5.6 for nonvanishing); our count tests `c'` but does not prove it.
- The `O(X^{1/12+ε})` asymptotic is conditional on RH and the same vertical-growth
  / non-cancellation hypotheses as the B₂ contour proof (round 10's gap remains).
- `P_L(2k),P_S(2k)∈ℚ` relies on the KMT multiple-Witten special-value theorem for
  B₂; we verified `s=2` to 50 digits and the structural identity, but did not
  reconstruct exact `s=4` values (denominators appear large).
- Finite negative scans do not rule out linear combinations of Witten zetas,
  twisted sums, or higher-rank constructions; A₂ may still appear as a congruence
  twist, and D₄/F₄ would require a four-parameter lattice family.
