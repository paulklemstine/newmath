# Round 19 — Rigorous smoothed Maass asymptotic, extended residues/Fourier tests, and gap statistics

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round19_maass.py`; **output:** `../experiments/output_round19_maass.txt` (284.4 s,
exit 0). **Read first:** `round18/maass-signal.md`, `round17/maass-2.md`, `round16/maass-realization.md`, `round15/selberg-2.md`,
`round14/selberg-numeric.md`, `round13/scaled-zero-signal.md`. All new files are under `~/newmath`; `~/lean` was never modified.

## 0. Verdict box
1. **Smoothed theorem (conditional on contour hypotheses).** For `W_m(y)=(1-y)^m`, `S_{d,m}(X)=Σ_x c_x W_m(x^d/X)` satisfies `S_{d,m}(X)=main+2ReΣ_j
      a_j^(d,m)X^(w_j/d)+E`, where `main=R_1 m!d^m/∏_{k=0}^m(1+kd)·X^(1/d)`, `a_j^(d,m)=c_j/∏_{k=1}^m(1+w_j/(kd))=c_j m!/∏_{k=1}^m(w_j/d+k)`,
      `c_j=Res_{w_j}Q_1/w_j=ζ(1+2ir_j)/(w_jZ_S'(w_j))`, and `w_j=1/2+ir_j`. For `m=1`: `a_j^(d,1)=c_j d/(w_j+d)`, `main=R_1 d/(d+1)X^(1/d)`.
2. **Exact scaling/poles.** `Q_d(s)=Q_1(ds)=ζ(2ds)/Z_S(ds)=Σ_x c_x(x^d)^(-s)` on `Re s>1/d`; poles in `Re s>0` are `1/d` (simple, residue `R_1/d`) and
      `w_j/d` (residue `ρ_j/d` under simple Maass zeros), plus conjugates; `1/(2d)` is removable and `ρ_ζ/(2d)` is canceled by `ζ(2ds)` for every ζ zero
      (no RH needed).
3. **What is unconditional/conditional.** Positive expansion, divisor, residue formulas, exact cancellation of ζ zeros and all `d` scalings are
      unconditional standard Selberg/Mayer theory. The simple-residue formula needs simple Maass zeros (otherwise polynomial `log X` terms). The `O(X^σ)`
      remainder needs vertical growth and residue-series convergence; polynomial vertical growth is a standard explicit-formula hypothesis, not a
      consequence of finite order 2 (`exp(C|t|²)`), though a Gaussian-Mellin kernel can absorb finite-order growth if reciprocal Selberg bounds/zero
      separation are supplied. `(1-y)^m` is numerical/formal for a literal contour shift; the sharp unweighted asymptotic is not proved.
4. **Extended transfer-operator data.** Analytic Mayer derivatives give new roots/residues `j=11..15` (`N=70..80`, `80–90` digits; `|Z(r_M)|≤1.3e-6`,
      Newton steps `<1e-7`), plus near-degenerate cross-parity pair `j=34,35` at `N=98` (residue at tabulated root; Newton steps `~4e-6`). Values: e.g.
      `|ResQ(11)|=0.08737`, `|ResQ(15)|=0.16989`; `|ResQ(34,35)|=4.621,4.430` at `Δr=0.0064`, an order of magnitude above generic residues.
5. **Smoothed Fourier/pole tests.** Exact atoms to `Y=10^6` validate `Q_1(5)` to `2.6e-16`. At `m=3`, `Y∈[100,10^6]`, first-15-pole predictions give
      `R²=0.9941,0.9936,0.9903` for `d=1,2,3` (`m=1`: `0.795,0.790,0.783`; `m=2`: `0.970,0.966,0.959`). Joint Fourier fits match `j=1..6` amplitudes to
      `0.3–6%` and phase to `≤0.18 rad` (`j=1,2`: `0.997–1.004`, `<0.015 rad`); `j=7,8` are tiny and tail-contaminated. Direct Hann projections at
      `r_1,r_2` match to `0.1–3%`; `d=1,2,3` follows the predicted `a_j^(d,m)` scaling.
6. **Gap statistics (honest).** With 50 LMFDB eigenvalues (32 odd, 18 even) vs 50 Riemann zeros: gap variance combined `0.455`, odd `0.203`, even
      `0.266`, Riemann `0.112` (GUE Wigner `0.178`, GOE `0.273`, Poisson `1`). Combined Maass rejects GUE (`p=0.021`), is closer to GOE (`p=0.113`) but
      also Poisson (`p=0.072`). Each parity sector rejects Poisson (`p=0.013,0.024`) while GOE/GUE are indistinguishable (`p≈0.52` odd; `p≈0.14–0.15`
      even). Proper two-sector GUE mixture gives pair-correlation `p=0.79`; pure GUE `p=0.38`; Poisson rejected. Parity sorting is consistent with two
      repelling sectors whose union has extra cross-parity near-coincidences, but `N=50` cannot distinguish GOE vs GUE or prove independence.
7. **Cross-parity vs residues.** Small gaps are not significantly enriched in cross labels (`6/10` with `Δr<0.12`, permutation `p=0.30`; `9/14` for
      `<0.20`, `p=0.15`). Cross pairs simply can approach 0 while same-sector repulsion suppresses them. Residue spikes track close cross pairs
      (`j=9,10`: `|ResQ|≈1.01,1.04`, `Δr=0.061`; `j=34,35`: `≈4.62,4.43`, `Δr=0.0064`), explained by `Z_S=det(1-L)det(1+L)`. Spearman over 17 known
      residues `ρ=-0.42, p=0.093` (suggestive, not significant); the same-parity close pair `(37,38)` (`e/e`, `.0397`) cautions against over-reading.
8. **Consequences.** This is a conditional “Maass rational-scale” theorem for a positive generalized geodesic-multiset count: poles at `(1/2±ir_j)/d`,
      scale `X^(1/2d)`, frequency `r_j/d` in `log X`. It parallels the Riemann-zero primitive-lattice theorem (`ρ/d`) in shape, but ζ zeros are
      **canceled** in `Q_d`, weights are non-arithmetic, and no finite operator/quantum graph is obtained.

## 1. Rigorous smoothed asymptotic

### 1.1 Positive expansion, divisor, exact residues
For `Re s>1/d`,
```
Q_d(s)=ζ(2ds)/Z_S(ds)=Q_1(ds)
      =Σ_{n≥1}Σ_M w(M)(n²N_M)^(-ds)=Σ_x c_x(x^d)^(-s),
w(M)=∏_P[∏_{j=1}^{M_P}(1-N(P)^(-j))]^-1>0,  x=n²N_M,
c_x=Σ_{n²N_M=x}w(M)>0.
```
Convergence is absolute/normal on `Re s≥1/d+δ` (standard prime geodesic theorem/Euler product bound; checked at `s=5` to `2.6e-16`). In `Re s>0`,
`Q_d` has exactly:
```
s=1/d: simple pole, Res_{1/d}Q_d=R_1/d,
       R_1=ζ(2)/Z_S'(1)=0.3862636297730653...
s=w_j/d=(1/2+ir_j)/d: order m_j (Maass multiplicity); if m_j=1,
       Res_{w_j/d}Q_d=ρ_j/d=ζ(1+2ir_j)/[d Z_S'(w_j)],
       ρ_j=Res_{w_j}Q_1=ζ(1+2ir_j)/Z_S'(w_j).
s=\bar w_j/d: conjugate pole; s=1/(2d): removable (pole/pole ratio);
s=ρ_ζ/(2d): removable for every nontrivial ζ zero ρ_ζ (equal-order zero/zero).
```
No other poles occur in `Re s>0`. If `m_j>1`, write the principal part `Σ_{ℓ=1}^{m_j}A_{j,ℓ}(s-w_j)^{-ℓ}`; the simple formula is the `m_j=1` case.
Simple Maass zeros are believed/numerically checked, not proved. Note `ζ(1+2ir_j)≠0` by the classical zero-free line `Re=1`, and ζ zeros `ρ_ζ/2`
cancel between `Z_S` and `ζ(2s)`; no RH or simplicity of ζ zeros is used.

### 1.2 Mellin/Perron theorem and coefficients
Let `Ŵ(s)=∫_0^∞W(y)y^{s-1}dy` (`∫_0^1` for `W_m`) and define `S_{d,W}(X)=Σ_x c_x W(x^d/X)=Σ_{n,M}w(M)W((n²N_M)^d/X)`. Let `T=X^{1/d}`. For `c>1/d`,
Mellin inversion gives `S_{d,W}(X)=(1/(2πi))∫_{(c)}Q_d(s)X^sŴ(s)ds`. Shifting to `Re s=σ∈(0,1/(2d))` across the simple poles:
```
S_{d,W}(X)=(R_1/d)Ŵ(1/d)X^(1/d)
  +Σ_j[(ρ_j/d)Ŵ(w_j/d)X^(w_j/d)+conj]+E_{d,W}(X),
E_{d,W}(X)=O_{W,σ}(X^σ).                                      (T)
```
In `T` notation this is `main+2ReΣ_j[(ρ_j/d)Ŵ(w_j/d)T^(1/2+ir_j)]+E`. With `c_j=ρ_j/w_j=Res_{w_j}Q_1/w_j` (independent of `d`), the pole coefficient
is `a_j^(d,W)=c_j(w_j/d)Ŵ(w_j/d)`. For `W_m(y)=(1-y)^m`, `Ŵ_m(s)=m!/[s(s+1)…(s+m)]`, giving exactly
```
main_{d,m}(X)=R_1[m!d^m/∏_{k=0}^m(1+kd)]X^(1/d),
a_j^(d,m)=(ρ_j/d)Ŵ_m(w_j/d)
         =c_j[m!d^m/∏_{k=1}^m(w_j+kd)]
         =c_j/∏_{k=1}^m(1+w_j/(kd)).
```
For `m=1`: `main=R_1 d/(d+1)X^(1/d)` (`R_1X/2` at `d=1`), and `a_j^(d,1)=c_j d/(w_j+d)`. Thus raw residues scale as `1/d`, base `c_j` is
`d`-independent, and the smoothing factor carries the `d`-dependence. For `m_j>1` replace the `w_j` term by `X^{w_j/d}` times a polynomial of degree
`m_j-1` in `log X` (derivatives of `Ŵ` at `w_j/d`).

### 1.3 Hypotheses and Selberg-theory status
- **(A) Absolute convergence/atoms:** true on `Re s>1/d` from Euler product/prime geodesic theorem; positivity `c_x>0` exact. Starts Mellin inversion
    from `c>1/d`.
- **(D) Divisor/residues:** standard `PSL(2,Z)` Selberg/Mayer theory gives `Z_S=det(1-L_s²)`, its divisor, and residue formulas; `ζ(1+2ir_j)≠0`;
    cancellation at `ρ_ζ/(2d)` and removability at `1/(2d)` are order matching. No RH.
- **(S) Simple Maass zeros:** needed only for a single residue `ρ_j`; otherwise use the principal part. Multiplicity bounds are standard; all-simple is
    not proved here.
- **(VG) Vertical growth:** for `W∈C_c^∞` (`Ŵ` rapidly decaying) and fixed `σ∈(0,1/(2d))`, shifting `(T)` needs `|Q_d(σ+it)|≪(1+|t|)^A` (or
    integrability with `Ŵ`) and horizontal-segment control. `ζ` has polynomial growth by convexity; `Z_S` has finite order (`≤2`), giving `exp(C|t|²)`
    bounds on fixed strips from standard Hadamard/Selberg theory, not automatically polynomial growth. Thus polynomial (VG) is a standard
    **conditional** explicit-formula input. A Gaussian-in- `log` positive kernel `Ŵ(s)=exp(Bs²)` (`B>0`) has vertical decay `e^{-Bt²}` that can absorb
    `exp(Ct²)` if `B>C`, but requires reciprocal bounds near canceled zeros.
- **(R) Residue series:** absolute (or symmetric) convergence of `Σ_j a_j^(d,W)` is needed for the contour limit. Super-polynomial/Gaussian `Ŵ(w_j/d)`
    makes this plausible; uniform bounds on `|ResQ(w_j)|` from finite order + zero separation remain the missing ingredient. For `W_m`,
    `Ŵ_m(s)∼s^{-(m+1)}`, so `(T)` is formal/truncated unless growth control beats this finite decay. The sharp `W=1_{[0,1]}` is unproved.

### 1.4 Status summary
**Unconditional (standard Selberg/Mayer):** positive expansion/atoms; `Q_d=Q1(ds)`; divisor and pole set; residue formulas; all `d` scalings;
cancellation of `ρ_ζ/(2d)`; `ζ(1+2ir_j)≠0`. **Conditional:** `(T)` for `C_c^∞` or Gaussian kernels under `(VG)+(R)` (and `(S)` for simple residues);
polynomial `log` terms under multiplicities. **Formal/numerical:** literal `(T)` for `(1-y)^m` and sharp cutoff. No RH, zero-free strip for `Z_S`,
simplicity of ζ zeros, or finite-dimensional realization is used.

## 2. Numerical verification and extension

### 2.1 New Mayer roots/residues (`j=11..15`; selected pair `34,35`)
Using `d log Z_S=Tr(A^{-1}A')`, `A=I-M_N(s)²`:
```
 j  N/dps      r_Mayer        r_M-r_LMFDB   |Z(r_M)|   |Res_{w_j}Q_1|  |c_j|
11  70/80  20.10669467634933    +7.63e-08    9.20e-9   0.0873667     0.0043438
12  74/85  21.31579594478681    +4.48e-08    8.96e-9   0.1773177     0.0083163
13  76/85  21.47905754675802    +4.68e-08    7.87e-9   0.1987894     0.0092525
14  78/85  22.19467397886788    +7.89e-08    2.98e-8   0.0883718     0.0039807
15  80/90  22.78590849047038    +9.05e-08    6.65e-8   0.1698917     0.0074542
```
Pair (`N=98,dps=100`, one Newton step; derivative/residue at 8-digit LMFDB root, `~0.1%` accuracy): `j=34 o r_L=30.4043270, r_N=30.4043298607,
|ResQ|=4.62085,
|c|=0.151959`; `j=35 e r_L=30.4106788, r_N=30.4106809605, |ResQ|=4.42973,
|c|=0.145644`. Together with Round-17 first ten, this gives 15 refined and 2
selected approximate transfer-operator residues.

### 2.2 Smoothed count `(1-y)^m`, `d=1,2,3`
Exact atoms `x≤10^6`; `S_{d,m}(Y^d)` via binomial prefix sums. `Ymin=100` avoids small-`Y` atom discreteness (at `m=3,Y=10` one-atom residual is
`0.0053` vs `0.0005` asymptotic). Normalized residual predicted by first `J` residues:
```
 d m  R²(J=10) R²(J=15) corr(J=15) RMS(J=15) std(R)
 1 1   0.7913   0.7954    0.8919    0.00491   0.01086
 1 2   0.9688   0.9701    0.9850    0.00032   0.00185
 1 3   0.9937   0.9941    0.9971    0.00004   0.00052
 2 1   0.7862   0.7903    0.8890    0.00981   0.02142
 2 2   0.9644   0.9659    0.9828    0.00126   0.00685
 2 3   0.9930   0.9936    0.9968    0.00027   0.00338
 3 1   0.7788   0.7831    0.8849    0.01466   0.03148
 3 2   0.9575   0.9592    0.9794    0.00279   0.01384
 3 3   0.9895   0.9903    0.9951    0.00087   0.00882
```
Smoother kernels suppress the unmodeled high-`j` tail as predicted; adding pair `34,35` does not visibly improve `m=3` at `Y≤10^6` (its `m=3`
coefficient is tiny), confirming consistency. Joint least-squares Fourier fits (`m=3`, first 8 frequencies, `cond=2.26`, constant included):
```
d=1: j=1..6 ratios 0.997,0.994,0.986,1.007,1.035,1.062;
     phase diffs -0.003,-0.015,+0.033,+0.060,+0.009,+0.180 rad;
     j=7,8 ratios 0.23,0.52 (|a|~1e-5, tail-limited).
d=2: j=1..6 ratios 0.999,1.001,1.004,1.019,1.067,1.136;
     phases +0.000,-0.000,+0.029,+0.034,+0.072,+0.198.
d=3: j=1..6 ratios 0.999,1.004,1.006,1.020,1.085,1.157;
     phases +0.000,-0.001,+0.031,+0.034,+0.080,+0.203.
```
Direct Hann projections (`m=3`) give ratio `1.000` at `r_1` for all `d=1,2,3` (`dphase=-0.0004`) and `1.03` at `r_2` (`≈-0.01 rad`). The predicted
`d`-scaling (`j=1`: `0.000358,0.002305,0.005914`; `j=2`: `0.000066,0.000461,0.001282`) is confirmed. New `j=11..15` have predicted `m=3` coefficients
`2–5e-6` (`d=1`) up to `1.3e-4` (`d=3`), below individual finite-window resolution but included in `J=15`. These are exact-atom numerical tests of the
pole formula, not proofs of `(T)`.

## 3. Gap / residue statistics: rigor, significance, limitations

### 3.1 Spacings and symmetry class
Empirical unfolding `N̄(r)=a r²` gives `a=0.0363` (all), `0.0236` (odd), `0.0127` (even), far below low-`r` Weyl `1/12=0.0833`; the first 50 values
are not in a clean asymptotic range. Normalized NN gap variance: all `0.4546` (`N=49`), odd `0.2031` (`31`), even `0.2657` (`17`), Riemann50 `0.1116`
(`49`); GUE `0.1781`, GOE `0.2732`, Poisson `1`. KS tests (`D`, `p`):
```
            GUE              GOE              Poisson
Maass all  0.212 (0.021)     0.168 (0.113)    0.180 (0.072)
Maass odd  0.141 (0.523)     0.141 (0.522)    0.278 (0.013)
Maass even 0.265 (0.153)     0.270 (0.138)    0.348 (0.024)
Riemann50  0.110 (0.562)     0.177 (0.082)    0.391 (3e-7)
```
Each parity sector individually rejects Poisson and is compatible with both GOE and GUE; combined 50 rejects GUE due to cross-parity near-coincidences
and has variance above GOE. With `N=31/17` GOE vs GUE is not resolvable: i.i.d. Wigner-surmise simulations give median KS(GUE) `0.145` for true GUE vs
`0.165` for true GOE at `N=31`, and `0.185` vs `0.205` at `N=18`. Thus parity sorting is consistent with GUE/GOE but not statistically established;
Poisson is disfavored by each sector.

### 3.2 Two-point correlation and parity mixture
For independent sectors of densities `p` (odd) and `1-p` (even), the correct combined pair correlation is
`g_mix(s)=p²g_GUE(ps)+(1-p)²g_GUE((1-p)s)+2p(1-p)` (not `(1+g_GUE)/2`); at `s=0` this is `2p(1-p)=0.46` for `p=32/50`. Binned `g(s)` (centers
`0.12,0.38,…,1.88`):
```
Maass all : 0.72 0.40 0.72 0.56 0.96 0.72 1.04 1.04
Maass odd : 0.50 0.12 0.50 0.62 1.00 1.25 1.00 1.00
Maass even: 0.22 0.67 0.22 0.00 2.00 1.56 0.67 0.44 (N=18, noisy)
Riemann50 : 0.00 0.08 1.04 1.04 0.88 0.80 1.04 0.88
pure GUE  : 0.05 0.39 0.78 0.98 0.99 0.95 0.97 1.00
GUE mix   : 0.47 0.54 0.66 0.78 0.88 0.94 0.96 0.97
Poisson   : 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
```
Monte-Carlo `L²` (200 CUE/Poisson simulations, `N=50`, 32/18 split, `s≤2`): observed vs GUE mixture `p=0.79` (obs `T=0.050`, sim mean `0.092`); vs
pure GUE `p=0.38`; Poisson simulations far from mixture (`mean T=0.319`, `p≈1` against obs). Supports parity-mixture picture; little power to separate
pure GUE from mixture.

### 3.3 Cross-parity degeneracies and residue amplitudes
Raw pairs with `Δr<0.12` (10; 6 cross): `(9,10)e/o .0612`, `(16,17)o/o .0623`, `(22,23)o/e .0952`, `(25,26)o/e .0483`, `(28,29)o/e .0205`, `(34,35)o/e
.0064`, `(37,38)e/e .0397`, `(39,40)o/o .1022`, `(42,43)e/o .0413`, `(44,45)o/o .0787`. Parity-label permutation (fixed positions, 32/18): `6/10`
cross (`null mean 4.72`, `p=0.30`); `9/14` for `<0.20` (`null 6.60`, `p=0.15`) — no significant cross-label enrichment relative to random labels.
Geometrically cross pairs can approach `0` while same-sector repulsion suppresses them. Residues vs nearest opposite-parity gap (17 known): `j=9,10
|ResQ|=1.006,1.037` at `0.061`; `j=34,35 |ResQ|=4.621,4.430` at `0.0064`; typical `j≤15` residues `0.087–0.550` at gaps `0.16–4.25`. Factorization
`Z_S=det(1-L)det(1+L)` makes `|Z_S'(w_j)|` proportional to `|w_j-w_k|` times the other factor/own derivative when an opposite-parity zero `w_k` is
near, producing large `|ResQ|`. Spearman `ρ(log gap,log|ResQ|)=-0.420` (`p=0.093,n=17`): suggestive but underpowered and confounded by own-sector
derivatives, ζ factors, and approximate pair roots. Same-parity `(37,38)` (`e/e`, gap `.0397`) also cautions against claiming all small gaps are
cross-parity; it may reflect finite-sample/unfolding fluctuation.

## 4. Consequences, comparison, and what remains conditional
- **New theorem content (conditional).** For the positive generalized count `C_d(X)=Σ_{x^d≤X}c_x`, `(T)` puts Maass poles at `(1/2±ir_j)/d` with exact
    residues and coefficients `a_j^(d,m)`. This is an explicit spectral asymptotic for a nonnegative step count, but only with non-arithmetic
    geodesic-multiset weights `w(M)`; it is not an ordinary integer lattice count and yields no new spectrum.
- **Comparison with Riemann scaled theorem.** Primitive lattice counts `Z_prim=Z_all/ζ(ds)` give ζ-zero poles at `ρ/d` (frequency `γ/d`, scale
    `X^(1/2d)`) conditional on continuation, non-cancellation `Z_all(ρ/d)≠0`, and vertical growth (under RH on `Re=1/(2d)`). The Maass theorem has the
    same rational-scale shape but ζ zeros are **canceled** in `Q_d=ζ(2ds)/Z_S(ds)` (no `ρ/(2d)` poles); residues involve `ζ(1+2ir_j)/Z_S'(w_j)`, and no
    RH is used. Round 18's baseline `γ/2,γ` showed no power.
- **Open/conditional.** (i) Vertical polynomial growth/(VG) and uniform residue-series convergence/(R), or a fully proved Gaussian-kernel finite-order
    bound with reciprocal zero control. (ii) All-simple Maass zeros for scalar residues (otherwise polynomial `log X` terms). (iii) Literal
    `(1-y)^m`/sharp `W=1` contour control; unweighted `O(X^(1/2d))` error unproved. (iv) Gap/pair/residue statistics are finite-sample observations
    (`N=50`, empirical unfolding, LMFDB 8-digit data, two approximate pair roots); they suggest two repelling parity sectors but cannot establish GOE vs
    GUE, full GUE correlations, or a residue-gap law. (v) No relation between Maass `r_j` and ζ zeros is implied; raw coincidences (`min=0.0026`) are
    not structural.

## 5. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round19_maass.py > output_round19_maass.txt
```
Runtime `284.4 s` (Mayer `j=11..15` and pair `34,35` dominate; atoms+stats ~10 s). New files: this report, the Round-19 script and output, all under
`~/newmath`; `~/lean` untouched.
