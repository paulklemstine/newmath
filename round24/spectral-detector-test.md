# Round 24 — Testing the submitted paper's spectral detector `S(t;X)` and finding a correct primitive-tree detector

**Date:** 2026-12-31. **Script:** `../experiments/round24_spectral_detector.py`.
**Output:** `../experiments/output_round24_spectral_detector.txt` (55.5 s, exit 0).
**Scope:** `~/lean` untouched and read-only; all writes under `~/newmath`.

## 0. Verdict

1. **The paper's `S(t;X)` fails as a Riemann-zero detector, and the failure is structural (not finite-`X` bad luck).**
   Its coefficient series is
   \[
   F(s)=\sum_{(a,b,c)\in\mathcal T}\sum_{k\ge1}(k\sqrt c)^{-s}
        =\zeta(s)Z_{\mathcal T}(s)
        =\frac12\!\left[\frac{\zeta(s/2)L(s/2,\chi_{-4})}{1+2^{-s/2}}-\zeta(s)\right].
   \]
   It has abscissa `2` and only two poles in `Re(s)>0`: `s=2` (residue `π/6`) and `s=1`
   (residue `-1/2`). The factor `ζ(s)` **cancels** the simple poles of the primitive tree series
   at `s=ρ_k`; `F` is analytic and nonzero at `1/2+iγ_k`. Thus the finite sum is dominated by
   `X^{3/2}` and `X^{1/2}` main terms oscillating in `t` with frequency `ln X`, and after
   subtracting them it approaches the smooth function `Re F(1/2-it)`, with **no peaks at γ_j**.
2. **The paper's exact identities and additive decomposition are wrong by variable scaling,
   local factors, and missing the `-1` term.** In particular `Z_{Z[i]}(s)=4ζ(s/2)L(s/2,χ_{-4})`,
   not `4ζ(s)L(s,χ_{-4})`; the primitive tree series actually contains `1/ζ(s)` (so its poles
   *are* the Riemann zeros at `α=1/2`), opposite to the paper's "ζ(s) cancels out cleanly".
   The logarithmic-derivative identity and Eq. (123) fail numerically at `s=4`.
3. **A corrected detector does work.** Restricting to **primitive triples only** and placing the
   sum on the critical line of the true primitive tree series,
   \[
   P_{\mathcal T}(X,t)=\sum_{\mathcal T,\ c\le X^2}c^{-1/4}e^{it\ln\sqrt c},\qquad
   Z_{\mathcal T}(s)=\sum_{\mathcal T} c^{-s/2},
   \]
   and subtracting the pole at `s=2`, `(1/π)X^{3/2+it}/(3/2+it)`, leaves a residual whose poles
   at `ρ_j` produce a logarithmic resonance `\bar C_j\ln X` (width `~1/\ln X`), with
   \[
   C_j=\frac{\zeta(\rho_j/2)L(\rho_j/2,\chi_{-4})}
             {2(1+2^{-\rho_j/2})\zeta'(\rho_j)}.
   \]
   At `X=1000`, the six strongest `|R_T|` peaks are within `0.075` of the first six zeros
   `γ_1,…,γ_6`, and null tests give Fisher `p≈0.0024`. A `log c`-weighted variant
   (`-2Z_{\mathcal T}'(s)`, double poles at `ρ_j`) gives peaks growing like `|C_j|(\ln X)^2`,
   with the same 6/6 alignment. This is a finite-`X` numerical observation, not a proof.
4. **What the paper gets right:** the Gaussian/Dedekind structure of the full lattice (up to the
   `s/2` variable), the fact that rational scaling shifts singularities, the presence of
   `1/ζ` factors producing zeros on `Re=1/2` for the primitive tree, and the idea of extracting
   zeros from a truncated critical-line sum after subtracting main terms. Its quantitative
   identities and its particular k-scaled detector are wrong.

## 1. Exact algebra audit (derived and checked numerically)

Let `u=s/2` be the exponent on the Gaussian norm `N(z)=m²+n²`. The rigorous tree identity
(`results/berggren-zeta-closed-form.md`) is
\[
B(u):=\sum_{(m,n)\in\mathcal T}(m^2+n^2)^{-u}=\frac12[T(u)-1],\qquad
T(u)=\frac{\zeta(u)L(u,\chi_{-4})}{(1+2^{-u})\zeta(2u)}.
\]
Therefore, in the paper's variable `s` (`c^{-s/2}`, i.e. `u=s/2`),
\[
Z_{\mathcal T}(s)=B(s/2)=\frac12\!\left[
 \frac{\zeta(s/2)L(s/2,\chi_{-4})}{(1+2^{-s/2})\zeta(s)}-1\right]
 =\frac{Z_{\rm prim}(s)}{8(1+2^{-s/2})}-\frac12,
\]
where `Z_{prim}(s)=4ζ(s/2)L(s/2,χ_{-4})/ζ(s)` is the primitive Gaussian lattice sum. Meanwhile
\[
Z_{\mathbb Z[i]}(s)=\sum_{(m,n)\ne0}(m^2+n^2)^{-s/2}=4\zeta(s/2)L(s/2,\chi_{-4}).
\]
Numerical check at `s=3`: `Z_{Z[i]}(3)=9.0336216831`, paper's `4ζ(3)L(3,χ)=4.6589136156`;
true `Z_T(3)=0.1940192138`, paper's `2/(1+2^{-3/2})L(3,χ)=1.4317073165`. Direct seed/term
sums truncated at `X=50` (`0.18763224`, `0.22283722`) agree with the true series plus `O(1/X)`.

Consequences for the paper's table:

| Paper claim | Correct statement |
|---|---|
| `Z_T(s)` unscaled `= (2/(1+2^{-s}))L(2s,χ)/ζ(2s)` | `B(s)=½[ζ(s)L(s,χ)/((1+2^{-s})ζ(2s))-1]`; pole location `s=ρ/2` is right, formula is not |
| `α=1/2` tree `= (2/(1+2^{-s/2}))L(s,χ)`, "`ζ(s)` cancels cleanly" | true `Z_T(s)` has `1/ζ(s)`; it has **simple poles at `s=ρ_j`** (not cancelled) |
| Full k-scaled triples have zeros at `1/2+iγ` | `F(s)=ζ(s)Z_T(s)` is **analytic** at `ρ_j`; only poles `s=2,1` |
| Quotient recovers `ζ(s)` | with `C=kc` ratio is `ζ(s/2)`; with `k²` scaling ratio is tautologically `ζ(s)`, but `Z_{T_all}^{(2)}≠Z_{Z[i]}` |

**Additive decomposition.** Because `Z_{Z[i]}(s)=4ζ(s/2)L(s/2,χ)`,
\[
-\frac{Z'_{Z[i]}(s)}{Z_{Z[i]}(s)}
 =-\frac12\left[\frac{\zeta'}{\zeta}(s/2)+\frac{L'}{L}(s/2)\right]
 =\frac12\sum_{n\ge1}\frac{\Lambda(n)(1+\chi_{-4}(n))}{n^{s/2}},
\]
not `−ζ'/ζ(s)−L'/L(s)=Σ Λ(n)(1+χ(n))/n^s`. At `s=4` the true LHS is `0.2404478544`; the
paper's same-variable RHS is `0.0519698694`. The correct derivative of the primitive tree has
the unavoidable coupling factor `T/(T-1)` and no simple "subtract tree to isolate `ζ`" identity:
\[
-\frac{Z_{\mathcal T}'(s)}{Z_{\mathcal T}(s)}
 =-\frac12\frac{T'(u)}{T(u)-1}
 =-\frac12\frac{T(u)}{T(u)-1}\left[
   \frac{\zeta'}{\zeta}(u)+\frac{L'}{L}(u)
   +\frac{2^{-u}\ln2}{1+2^{-u}}-2\frac{\zeta'}{\zeta}(2u)\right],\quad u=s/2.
\]
Paper Eq. (123) at `s=4` gives `-0.8816397620`, whereas `-ζ'/ζ(4)=+0.0636697650`
(difference `-0.945`). Eq. (119) is also wrong unless `s` is replaced by `u=s/2`.

## 2. Direct test of `S(t;X)`

`S(t;X)` is the real part of the partial sum of `F(s)` at `s_0=1/2-it`, truncated at `y=k√c≤X`.
For `F` with poles `2,1` and `F` analytic at `s_0`, Perron gives
\[
\sum_{y\le X} a_y y^{-s_0}
 =\frac{\pi}{6}\frac{X^{2-s_0}}{2-s_0}
 -\frac12\frac{X^{1-s_0}}{1-s_0}
 +F(s_0)+O(X^{-1/2}),
\]
i.e. `S(t;X)=Re[(π/6)X^{3/2+it}/(3/2+it)−½X^{1/2+it}/(1/2+it)+F(1/2−it)]+O(X^{-1/2})`.
At `t=γ_j`, `F(1/2−iγ_j)` is finite and has no special feature:
`|F|≈0.697, 0.424, 1.126` for `j=1,2,3`. Grid: `t∈[10,40]`, `dt=0.01`, `X=250,500,1000`
(16,235 / 65,193 / 261,286 terms; first row table gives exact-`γ` values):

| `X` | `j` | raw `Re P` | `Re(M2+M1)` | residual `Re(P-M)` | `Re F` | residual `- Re F` |
|---:|---:|---:|---:|---:|---:|---:|
| 250 | 1 | 55.6179 | 55.0782 | +0.5397 | +0.3906 | +0.1490 |
| 250 | 2 | 9.2468 | 9.2937 | -0.0469 | -0.2214 | +0.1745 |
| 250 | 3 | -5.8168 | -6.0467 | +0.2299 | +0.4526 | -0.2227 |
| 500 | 1 | -6.8846 | -6.9695 | +0.0849 | +0.3906 | -0.3058 |
| 500 | 2 | -261.7670 | -261.4581 | -0.3089 | -0.2214 | -0.0875 |
| 500 | 3 | -232.6656 | -233.1619 | +0.4963 | +0.4526 | +0.0437 |
| 1000 | 1 | -404.4160 | -405.2138 | +0.7978 | +0.3906 | +0.4072 |
| 1000 | 2 | 547.5909 | 548.1419 | -0.5509 | -0.2214 | -0.3295 |
| 1000 | 3 | -26.2995 | -27.2110 | +0.9115 | +0.4526 | +0.4589 |

Raw ranges are huge and grow like `X^{3/2}`: `Re P ∈ [-190,194]` (`X=250`),
`[-534,558]` (`X=500`), `[-1536,1602]` (`X=1000`). Residual contrasts
(`local max within ±0.25 / median |value| in ±1.5`) at `γ1,γ2,γ3` are
`[1.34,0.91,0.79]` (`X=250`), `[1.05,2.37,1.22]` (`X=500`), `[2.48,2.13,1.29]` (`X=1000`);
random-frequency `p` values are `0.52,0.82,0.88` / `0.76,0.21,0.67` / `0.18,0.36,0.71`,
translation `p=0.83/0.68/0.35`, Fisher `p=0.79/0.57/0.32` — **no significant signal**.
Top residual extrema sit at `t≈28.1, 30.4, 26.4, 38.7` (background smooth wiggles), not at
`γ1,γ2,γ3`. Raw `S` local maxima occur with the `ln X` period and give contrast `~1.4–1.6`
uniformly; they do not align with `γ` either. On 10 check `t`, `|Re R_orig−Re F|≤0.46`
(`X=1000`), consistent with the `O(X^{-1/2})` remainder.

**Why it fails:** `S` is not a convergent Dirichlet series at `Re s=1/2` (abscissa `2`), has
no Möbius/Λ subtraction or log weight, and the k-sum multiplies the primitive tree zeta by
`ζ(s)`, exactly cancelling the `1/ζ(s)` poles at the zeros. No windowing/truncation convention
can create a singularity that is absent from the analytic continuation; different smoothing only
changes the main-term kernel, leaving only the smooth `F(1/2-it)` background.

## 3. Corrected primitive detector (what actually works)

Keep only primitive triples, cut at `√c≤X`, and use weight `(√c)^{-1/2}=c^{-1/4}` (the critical
line of `Z_{\mathcal T}(s)`):
\[
P_{\mathcal T}(X,t)=\sum_{\mathcal T,\ c\le X^2}c^{-1/4}e^{it\ln\sqrt c},\qquad
R_{\mathcal T}(X,t)=P_{\mathcal T}(X,t)-\frac{1}{\pi}\frac{X^{3/2+it}}{3/2+it}.
\]
The pole `s=2` of `Z_T` has residue `1/π`; the next singularities are the simple poles at
`ρ_j=1/2+iγ_j` from `1/ζ(s)`, with residues `C_j` above. Perron near `t=γ_j` gives a local
resonance `\bar C_j\ln X` of width `~1/\ln X` superposed on an `O(1)` smooth background.
For `X=1000` (`159,139` seeds; `t` grid as above; exact-`γ` table):

| `j` | `γ_j` | `Re R_T(γ_j)` | pred `Re C_j lnX` | `|R_T(γ_j)|` | pred `|C_j|lnX` | `t_peak(|R_T|)` | offset | contrast |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14.1347 | 4.1801 | 4.1495 | 5.8099 | 6.0667 | 14.06 | -0.075 | 4.69 |
| 2 | 21.0220 | -1.8421 | -1.7931 | 2.7902 | 2.5747 | 21.01 | -0.012 | 4.54 |
| 3 | 25.0109 | 0.8477 | 0.4488 | 5.4638 | 5.6723 | 25.08 | +0.069 | 4.83 |
| 4 | 30.4249 | 7.9791 | 7.9192 | 8.5753 | 8.5875 | 30.41 | -0.015 | 4.48 |
| 5 | 32.9351 | -1.3392 | -0.5500 | 2.8807 | 2.6672 | 32.90 | -0.035 | 2.54 |
| 6 | 37.5862 | -0.8867 | -1.0354 | 5.2067 | 4.6317 | 37.57 | -0.016 | 3.99 |

The six strongest `|R_T|` local maxima are at `30.41, 14.06, 25.08, 37.57, 32.90, 21.01`
(offsets `-0.015,-0.075,+0.069,-0.016,-0.035,-0.012` from `γ_4,γ_1,γ_3,γ_6,γ_5,γ_2`; 6/6
within `0.15`); the next highest background peak is only `~2.3` and sits `1.35` away from a zero.
Amplitudes match `|C_j|lnX` within `1–15%`, the spread expected from neighboring-zero and
analytic background. Scaling (`X=250,500,1000,2000`, exact `t=γ_j`):

| `X` | `lnX` | `|R_T(γ1)|` | `|R_T(γ2)|` | `|R_T(γ3)|` | `Re R_T(γ1)` | `Re R_T(γ2)` | `|R_log(γ1)|` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 250 | 5.521 | 4.716 | 2.082 | 4.199 | 3.166 | -1.182 | 28.936 |
| 500 | 6.215 | 5.153 | 2.564 | 4.795 | 3.397 | -1.935 | 34.214 |
| 1000 | 6.908 | 5.810 | 2.790 | 5.464 | 4.180 | -1.842 | 43.164 |
| 2000 | 7.601 | 6.190 | 3.097 | 5.583 | 4.038 | -1.851 | 48.344 |

Null tests for `|R_T|` at `γ1..γ3` (`X=1000`, 2500 draws, floor `4×10^-4`):
contrasts `[4.69,4.54,4.83]`, random-frequency `p=[0.068,0.099,0.054]`, common-translation
(`δ∈[-3,3]`) `p=0.144`, Fisher random-set `p=0.0024`. Combining the first six alignment (6/6)
with the Fisher test makes the signal clear; per-frequency random `p` is only `~0.05–0.1` because
the grid contains six genuine lines, so a random center has roughly a 10% chance of landing on
some zero. The real cosine sum `Re R_T` alone has **dispersive** shapes: because `Im C_j` can be
large (`γ3`, `C_3=0.065-0.819i`), its extrema are shifted up to `0.2–0.35` and `Re R_T` can be
negative; e.g. `Re R_T` contrasts at `γ1..γ3` are `[9.90,6.55,5.31]` with random `p=[0.021,0.103,0.150]`.
Using the complex sum (cos+sin) or the phase-matched real part `Re(e^{i arg C_j}R_T)` centers the
peaks at `γ_j` (matched `t_peak` offsets `-0.025,-0.012,+0.029`, contrasts `10.5,11.1,9.7`).

**Log-weight variant.** `P_log=Σ_T ln(c)c^{-1/4}e^{it ln√c}` is the truncation of `-2Z_T'(s_0)`.
The poles become double poles `2C_j/(s-ρ_j)^2`, and the residual after subtracting the derivative
of the `s=2` main term has peaks `~C_j(\ln X)^2` (width `~1/\ln X`). At `X=1000`: values
`43.16,20.47,42.05,68.02,28.03,41.86` vs predicted `|C_j|(\ln X)^2 = 41.9,17.8,39.2,59.3,18.4,32.0`;
six strongest peaks are 6/6 aligned within `0.15`; Fisher `p=0.0064`; e.g. `X` scaling at `γ1`
`28.9→48.3` from `X=250→2000` vs prediction `26.8→50.7`. It is a handy second detector, though
the smooth background also grows, so contrast is comparable (`2.1–3.6`).

## 4. What is proved, observed, and open

- **Proved algebraically (conditional on standard analytic continuation):**
  `F=ζ(s)Z_T(s)` has no zeros/poles at nonreal `ρ_j`; `Z_T(s)` has simple poles at `ρ_j` with
  residue `C_j`; the exact formulas for `F`, `Z_T`, `Z_{Z[i]}`, and the corrected log-derivative
  identity. These fix the paper's formal claims independent of numerics.
- **Numerically validated at finite `X`:** the paper detector's residual matches the smooth
  `F(1/2-it)` and shows null spectra; the corrected primitive residual shows the predicted
  `ln X` resonance at the first six zeros with correct residue amplitudes/positions and
  significant null p-values; the log-weight variant shows the predicted `ln²X` scaling.
- **Not proved / limits:** the corrected resonance is still a finite-`X` Perron observation.
  It assumes the relevant residues `C_j≠0` (checked for six zeros here; no all-zero claim), and
  the background is a sum over all zeros, so rigor would require a smoothed explicit formula and
  control of the zero sum. It does **not** prove RH. No claim is made about zeros beyond `t<40`
  or about `X>2000`; no formal verification or `~/lean` change was attempted in this round.
