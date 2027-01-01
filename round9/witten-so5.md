# Round 9 — the area zeta, Witten B₂, the second pole, and quarter-scaled zeros

**Date:** 2026-12-29 (research subagent).
**Script:** `../experiments/pythagorean_zeta_round9_witten.py` → `../experiments/output_round9_witten.txt`.
**Read first:** `results/area-witten-and-general-proof.md`, `round8/connections.md`,
`FINAL_REPORT.md`.

## 0. Summary / verdict

1. **Conventions verified.** `A_all=ξ_{B₂}`, `ζ_{so(5)}=6^s A_all`,
   `Z_Δ=A_all/((1+2^{-2s})ζ(4s))`. `Res_{1/2} A_all=Γ(1/4)^2/(8√(2π))` agrees with
   Matuzas Thm 2.1 and `Res_{1/2} ζ_{so(5)}=√3Γ(1/4)^2/(8√π)`; the second pole has
   `Res_{1/3} A_all=ζ(1/3)(1+2^{-1/3})/3` (Au Cor. 5.2; Matuzas App. C).
2. **Second main term of `P(X)`.** `Z_Δ` has a simple pole at `1/3` with residue
   `ζ(1/3)(1+2^{-1/3})/[3(1+2^{-2/3})ζ(4/3)]`, so
   ```
   P(X) = c X^{1/2} + C X^{1/3} + …,  c=Γ(1/4)^2/(√2π^{5/2})=0.5313399499…,
   C = ζ(1/3)(1+2^{-1/3})/[(1+2^{-2/3})ζ(4/3)] = −0.2974615529… .
   ```
3. **The ≈7.88 mismatch is resolved: a literature slip, not a new term.** The 2025
   paper's `K=−8.337248699…` is wrong; the simple-pole coefficient is
   `K_true=3Res_{1/3}ζ_{so(5)}=6^{1/3}ζ(1/3)(1+2^{-1/3})=−3.172541351…`.
   Counts of `L(6x)` give `K=−3.17203±0.00026`; `C` fits to
   `−0.2975298±0.0000434`. The old ratio `7.8838=K_paper/Res ζ_{so(5)}(1/3)`
   also omitted Perron's factor 3; `K_paper/K_true=2.62794`. Their *printed*
   Prop. 2.4 at `d=1` is itself `Res/3` (factor 3 too small).
4. **New explicit formula.** `Z_Δ` has poles at `1/2`, `1/3`, at **quarter-scaled
   Riemann zeros `s=ρ/4`** (under RH `Re=1/8`), at log-periodic points
   `s=iπ(2m+1)/(2ln2)` (period 16 in X), and at negative arguments; it has a **zero**
   at `s=1/4`. Under RH and standard caveats,
   ```
   P(X)=cX^{1/2}+CX^{1/3}+Σ_ρ c_ρ X^{ρ/4}+(log-periodic)+O(X^{-1/3}),
   c_ρ=A_all(ρ/4)/[ζ'(ρ)ρ(1+2^{-ρ/2})],
   ```
   so the error after two main terms is `O(X^{1/8+ε})`, not `O(X^{1/4})`.
   Numerically `RMS(residual)/X^{1/8}≈0.40–0.47` over `10^8`–`10^13`.
5. **New special values** (Au–Onodera 2609.20740): `Z_Δ(0)=−3/8`,
   `Z_Δ'(0)=−(ln 2)/8` — all `log(2π)` cancels (conditional on that preprint).

## 1. Literature actually fetched (URLs and exact statements)

All fetched 2026-12-29 from `https://arxiv.org/abs/...` and `/html/...`. All are recent
preprints, not peer-reviewed; Matuzas 2607/2608 disclose generative-AI assistance.
Do not treat them as established literature without that caveat.

- **Nayak–Meher–Rout, arXiv:2509.17873v1** (22 Sep 2025). Theorem 1.1:
  `Σ_{n≤x} ϱ_{so(5)}(n)=(√3Γ(1/4)^2/(4√π))x^{1/2}+Kx^{1/3}+O(x^{1/4})`,
  `K=(ζ(1/3)+1/2)(10·6^{1/3}+2·3^{1/3})−3^{4/3}(2^{-2/3}+1/2)+3^{1/3}(2+2^{4/3})`
  `=−8.337248699…`. Eq. (2.2) is exactly `ζ_{so(5)}=6^sΣ[mn(m+n)(m+2n)]^{-s}`. Prop. 2.3:
  simple poles `1/2,1/3` and negative `−1/3,−2/3,…`. Prop. 2.4 gives
  `Res_{1/2}ζ_{so(5)}=√3Γ(1/4)^2/(8√π)`; at `d=1` its printed formula gives
  `−0.3525045946…`, **1/3 of** the true `Res ζ_{so(5)}(1/3)`. In §3 there is at least one
  visible slip: (3.17)+(3.20) give `2·6^{1/3}` but (3.21)/(3.22) use `10·6^{1/3}`.
  We did not line-audit the rest of §3.
- **Matuzas, arXiv:2607.12728v4** (24 Dec 2026). `ξ_Φ=K_Φ^{-s}ζ_Φ`, `K_Φ=∏(d_i−1)!`
  (`K_{B₂}=6`); Theorem 2.1:
  `Res_{2/h}ξ_Φ=[2(2π)^{r/2}√det C_Φ/(h|W|)]∏_{i<r}Γ(1−d_i/h)/Γ(1−1/h)^r`.
  For `B₂` (`r=2,h=4,|W|=8,detC=2`): `π^{3/2}√2/(8Γ(3/4)^2)=Γ(1/4)^2/(8√(2π))`.
- **Matuzas, arXiv:2608.16363v1** (17 Aug 2026). Theorem 3.3:
  `q₂(Φ)=(r−1)/(N−1)` is the next simple pole, `Res_{q₂}ξ_Φ=[ζ_R(q₂)/(N−1)]Σ_iP_i(q₂)`.
  Appendix C: `Res_{1/3}ξ_{B₂}=(ζ_R(1/3)/3)(1+2^{-1/3})`.
- **Au, arXiv:2412.17196v4**. Table 1 for `B₂`: `ξ_{B₂}(0)=3/8`,
  `ξ'_{B₂}(0)=3/2 log(2π)−1/4 log 2`, other poles `s=k/3`, `k≤1`, `k≡1,5 (mod6)`.
  Cor. 5.2 with `f_B=(1+x)(1+2x)`: `Res_{1/3}ξ_{B₂}=ζ(1/3)(1+2^{-1/3})/3`.
- **Au–Onodera, arXiv:2609.20740v2** (30 Nov 2026). Thm 1.1:
  `ζ_Φ(0)=(−1)^rE(Φ)/|W|`; Thm 1.2/Table 1 for `B_r`: `(−1)^rξ_{B_r}(0)=a_r/(2r)`,
  `(−1)^rξ'_{B_r}(0)=(ra_r/2)log(2π)−(((r+2)/6)a_r−(r+1)/4)log2`,
  `a_r=(r/2^{2r−1})C(2r,r)`; `r=2` gives `a₂=3/2`.

## 2. Identities, residues, and the second main term

### 2.1 Conventions (checked numerically)

With `d=m−n`: `d odd, n≥1, gcd(d,n)=1`, `Δ=dn(d+n)(2n+d)`. Möbius inversion over
odd `g=gcd(d,n)` and `Δ(2e,n)=4Δ(e,n)` give
```
Z_Δ(s) = A_all(s)/((1+2^{-2s})ζ(4s)),  A_all(s)=Σ_{m,n≥1}[mn(m+n)(m+2n)]^{-s}=ξ_{B₂}(s).
```
Direct seed sums vs the `A_all` formula agree to `10^{-12}` (s=2), `10^{-17}` (s=3).
At `s=2`: `A_all(2)=π^8/302400`, `ζ_{B₂}(2)=π^8/8400`, `Z_Δ(2)=1/34`.

### 2.2 Residues

```
Res_{1/2} A_all = Γ(1/4)^2/(8√(2π)) = 0.6555143885730299…,
Res_{1/2} ζ_{so(5)} = 6^{1/2} Res A_all = √3Γ(1/4)^2/(8√π) = 1.605675771056…,
Res_{1/3} A_all = ζ(1/3)(1+2^{-1/3})/3 = −0.581972263146… (Matuzas/Au),
Res_{1/3} ζ_{so(5)} = 6^{1/3} Res A_all = −1.057513783820… .
```
Since `1+2^{-2s}≠0` and `ζ(4s)≠0` at `1/2,1/3`, `Z_Δ` has simple poles with
```
Res_{1/2}Z_Δ=c/2=0.265669974979…,  Res_{1/3}Z_Δ=(1/3)C=−0.099153850994…,
C=ζ(1/3)(1+2^{-1/3})/[(1+2^{-2/3})ζ(4/3)]=−0.297461552981… .
```
Perron adds `X^{1/2}` with `2 Res=c` and `X^{1/3}` with `3 Res=C`.

## 3. The reported `≈7.88` mismatch: resolved as a slip

The true coefficient of `x^{1/3}` in `Σ_{n≤x} ϱ_{so(5)}(n) = L(6x)` is
```
K_true = 6^{1/3}·b = 6^{1/3}·3 Res_{1/3} A_all = 3 Res_{1/3} ζ_{so(5)}
       = 6^{1/3} ζ(1/3)(1+2^{-1/3}) = −3.172541351461… .
```
The paper's `K_paper = −8.337248699063…` is larger in magnitude by `2.627940`.
The Round-8 ratio `7.883820` was `K_paper / Res ζ_{so(5)}(1/3)`, which misses both
the Perron factor `3` and the wrong `K_paper`; also the printed Prop. 2.4 residue is
`Res/3`, so using it gives the spurious "prediction" `−1.0575 = Res ζ_{so(5)}`.
The direct count is decisive:

| `Y` | `L(Y)` | `a√Y` | `bY^{1/3}` (true) | residual |
|---:|---:|---:|---:|---:|
| `6·10^9` | 98377 | 101551.9 | −3172.5 | −2.31 |
| `6·10^{11}` | 1000794 | 1015518.5 | −14725.6 | 1.11 |
| `6·10^{13}` | 10086857 | 10155185.2 | −68350.3 | 22.09 |

with `a=2Res_{1/2}A_all=1.3110287771`, `b=3Res_{1/3}A_all=−1.7459167894`.
OLS on 25 log-spaced `Y∈[6·10^8,6·10^{13}]` gives `b=−1.745633±0.000142`
(`K=6^{1/3}b=−3.17203±0.00026`), versus prediction `b=−1.745917`. The paper's `K`
would predict a residual of order `(8.337−3.173)(Y/6)^{1/3}`, about `−5.9·10^5` at
`Y=6·10^{13}`, wildly contradicted (observed residual 22). **No extra contribution.**

## 4. New mathematics: poles of `Z_Δ` and the explicit formula

`A_all` is meromorphic on `ℂ`, simple poles at `1/2` and `{k/3:k≤1, k odd, 3∤k}`.
`1+2^{-2s}` vanishes at `s_k=iπ(2m+1)/(2ln2)` (`m∈ℤ`), and `ζ(4s)^{-1}` has poles at
`s=ρ/4` for every zero `ρ` of `ζ` (nontrivial zeros give `Re s=1/8` under RH; trivial
zeros `−2n` give `s=−n/2`). No collision with `A_all`'s poles occurs; at `s=1/4`,
`1/ζ(4s)` has a **zero**. At `s=−2k`, `ξ_Φ(−2n)=0` can cancel the trivial-zero pole
(stars).

**Pole/residue list (assuming no accidental zeros of `A_all`).**
```
s=1/2:  Res=Γ(1/4)^2/(2π^2√(2π))                       [c X^{1/2}]
s=1/3:  Res=ζ(1/3)(1+2^{-1/3})/[3(1+2^{-2/3})ζ(4/3)]   [C X^{1/3}]
s=ρ/4:  Res=A_all(ρ/4)/[4ζ'(ρ)(1+2^{-ρ/2})]            [ρ nontrivial zero]
s=iτ_m: Res=A_all(iτ_m)/[2ln2·ζ(4iτ_m)],  τ_m=π(2m+1)/(2ln2)
s=k/3:  Res=Res A_all(k/3)/[(1+2^{-2k/3})ζ(4k/3)]      (k≤−1, 3∤k)
s=−n/2*: Res=A_all(−n/2)/[4ζ'(−2n)(1+2^n)]             (trivial zeros)
```
The `iτ_m` poles give bounded `O(1)` log-periodic terms `e^{iτ_m ln X}`; since
`τ_m ln16=2πi(2m+1)`, the period is `16` in `X` (4 in `log_2 X`), conditionally summed.

**Formal explicit formula (Perron).** Under RH, simple zeros, standard vertical-strip
growth and non-vanishing of `A_all(ρ/4)`, symmetric truncation over zeros gives
```
P(X) = cX^{1/2} + CX^{1/3}
     + Σ_ρ [A_all(ρ/4)/(ζ'(ρ)ρ(1+2^{-ρ/2}))] X^{ρ/4}
     + Σ_m [A_all(iτ_m)/(2 ln 2 · ζ(4iτ_m) · iτ_m)] X^{iτ_m}
     + O(X^{-1/3}).
```
Thus the prime new feature is **quarter-scaled Riemann zeros**: the fluctuations of
the primitive area count after the two main terms are `O(X^{1/8+ε})` under RH (rather
than the geometric `O(X^{1/4})`), with frequencies `γ/4` (`3.5337, 5.2555, 6.2527, …`).
Without RH the exponent is `(sup Re ρ)/4`; the identity is formal (we have not proved
the required contour bounds or non-cancellation). At `s=−2k` the cancellation caveat
affects only decaying terms.

## 5. Numerical test of `P(X)` (primitive seeds)

Generated all 1,673,835 primitive areas `Δ≤10^{13}` (exact enumeration, ~1.1 s).

| `X` | `P(X)` | `c√X` | `CX^{1/3}` | residual |
|---:|---:|---:|---:|---:|
| `10^5` | 155 | 168.02 | −13.81 | 0.78 |
| `10^6` | 501 | 531.34 | −29.75 | −0.59 |
| `10^7` | 1618 | 1680.24 | −64.09 | 1.84 |
| `10^8` | 5173 | 5313.40 | −138.07 | −2.33 |
| `10^9` | 16507 | 16802.44 | −297.46 | 2.02 |
| `10^{10}` | 52484 | 53133.99 | −640.86 | −9.13 |
| `10^{11}` | 166650 | 168024.45 | −1380.69 | 6.25 |
| `10^{12}` | 528357 | 531339.95 | −2974.62 | −8.33 |
| `10^{13}` | 1673835 | 1680244.45 | −6408.61 | −0.84 |

The two-term formula reproduces `P(X)` to within `|residual|≤9.2` up to `10^{13}`,
whereas using only `c√X` leaves `CX^{1/3}=−6408.6`. OLS on 1024 log-spaced points
`[10^9,10^{13}]` gives `C_fit=−0.29752982±0.00004340` (prediction `−0.29746155`;
naive independent-error s.e.). Residual RMS scaling (200 points per window):

| window | RMS(residual) | RMS/X^{1/8} |
|---|---:|---:|
| `10^8–10^9` | 4.62 | 0.401 |
| `10^9–10^{10}` | 7.08 | 0.446 |
| `10^{10}–10^{11}` | 8.47 | 0.415 |
| `10^{11}–10^{12}` | 12.74 | 0.457 |
| `10^{12}–10^{13}` | 17.28 | 0.465 |

Constant `RMS/X^{1/8}` is direct numerical evidence for poles at `Re s=1/8`
(quarter-scaled zeros) and rules out an `X^{1/4}` residual (which would grow by a factor
`10` across the table instead of `3.7`). A rough FFT/periodogram of
`residual/X^{1/8}` did **not** isolate individual frequencies `γ/4` (see output §F);
the residual looks like a many-zero superposition/noise-like signal, so this is
scaling evidence, not a detection of the first Riemann zero.

## 6. New special values at `s=0`

From Au–Onodera Thm 1.1/Theorem 1.2 (or Au Table 1): `ξ_{B₂}(0)=3/8`,
`ξ_{B₂}'(0)=(3/2)ln(2π)−(1/4)ln 2`. Set `D(s)=(1+2^{-2s})ζ(4s)`; then
`D(0)=2ζ(0)=−1`, `D'(0)=ln 2−4 ln(2π)`. Hence
```
Z_Δ(0)  = ξ(0)/D(0) = −3/8,
Z_Δ'(0) = −ξ'(0) − ξ(0)D'(0) = −(ln 2)/8  = −0.08664339756999… .
```
The `log(2π)` cancels completely (conditional on the 2026 preprint Au–Onodera; we did
not continue `Z_Δ` to `s=0` numerically). With round 5's `Z_Δ(2k)∈ℚ`, this gives a
rational value at 0 and a pure `log 2` derivative.

## 7. Falsification attempts, caveats, open questions

- **Falsified:** the paper's `K`; the printed Prop. 2.4 residue at `d=1`; the Round-8
  reading of `7.88` as an unresolved contribution; any `X^{1/4}` term after the two main
  terms (counts exclude it up to `10^{13}`).
- **Verified:** the identity `Z_Δ=ξ_{B₂}/((1+2^{-2s})ζ(4s))`, leading and second residues,
  the second main term `CX^{1/3}`, and the `X^{1/8}` residual scaling.
- **Caveats:** 2025/2026 sources are unreviewed preprints; we did not prove the explicit
  formula/error `O(X^{1/8+ε})` (needs contour bounds, non-cancellation, symmetric
  summation); individual `γ/4` frequencies were not resolved; `Z_Δ(0),Z_Δ'(0)` rely on
  Au–Onodera; negative integers need care from `ξ_Φ(−2n)=0`.
- **Open:** compute `A_all(ρ/4)` (continuation to `Re=1/8`) and compare the predicted zero
  sum with `P(X)`; prove non-cancellation; test the period-16 term; generalize
  `Z_Φ=ξ_Φ/ζ(Ns)` for `A₂,G₂`, where `Re=1/(2N)` zeros should appear.
