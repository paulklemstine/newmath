# Round 18 — Rescaled Maass frequencies in the positive generalized Pythagorean count: numerical signal, null tests, gaps and Mayer checks
**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round18_maass_signal.py`;
**output:** `../experiments/output_round18_maass_signal.txt` (run 88.6 s, exit 0).
**Read first:** `round17/maass-2.md`, `round16/maass-realization.md`,
`round15/selberg-2.md`, `round14/selberg-numeric.md`, `round13/scaled-zero-signal.md`.
All new files are under `~/newmath`; `~/lean` was never modified.

## 0. Verdict box
1. **Positive coefficients are computable to `Y=10^6`.** From the exact geodesic-multiset
   expansion `Q_1(s)=Σ_x c_x x^{-s}`, `x=n²N_M`, `c_x>0`, I generated 998 primitive norm
   groups, 4822 geodesic-multiset atoms `N_M≤10^6`, and 16256 generalized atoms `x≤10^6`.
   The truncated sum at `s=5` equals Mayer's `Q_1(5)=ζ(10)/Z_S(5)` to `2.6e-16`.
2. **Numerical observation (genuine finite-window signal):** after subtracting the main
   term `R_1Y`, the triangular-smoothed residual `R(Y)=[S(Y)-R_1Y/2]/√Y` is a sum of
   oscillations at the first Maass frequencies. In the range `10≤Y≤10^6` (resolution
   `Δf=0.546`), the Hann periodogram has its strongest peak at `f=9.5313` versus
   `r_1=9.5337` (error `-0.0024`), with amplitude `0.011932` versus the Mellin prediction
   `2|c_1/(w_1+1)|=0.011933` and phase difference `-0.0001` rad. The second peak is at
   `12.1400` versus `r_2=12.1730` (error `-0.033`), amplitude ratio `1.003`, phase
   difference `+0.0004` rad.
3. **First-ten comb, nulls, honest strength:** the sum of log-power at the first ten
   Maass frequencies is significant against random frequency sets (`p=0.0096`, 100k draws),
   translation combs (`p=0.0218`) and residual shuffles (`p=0.001`, 1k permutations), but
   only `r_1` is individually strong (`p=0.00015`); `r_2..r_8` are weak/blended and the
   close pair `r_9,r_10` is unresolved. Riemann-zero baseline frequencies `γ_j/2` and `γ_j`
   give no signal (`p=0.646`, `0.855`). This is a real but modest finite-window detection,
   not a high-resolution spectrum of ten isolated lines.
4. **Reconstruction from the first ten Maass poles:** using the exact residues `c_j` from
   Round 17 and the conditional Mellin asymptotic, the predicted ten-pole residual
   reproduces `R²=0.822` of the variance (correlation `0.907`, residual RMS `0.00470`
   versus total `0.01114`). `d=2` gives the same result after rescaling (`R²=0.817`),
   confirming the `r_j/d`, `d/(w_j+d)` scaling.
5. **Gap statistics (finite data, 50 LMFDB eigenvalues):** combined even+odd Maass
   eigenvalues show excess small gaps and normalized-gap variance `0.455`, whereas the odd
   sector alone gives `0.203`, even alone `0.266`, and 50 Riemann zeros `0.112` (GUE
   Wigner-surmise variance `0.178`). The excess comes from cross-parity near-degeneracies
   (e.g. `(34,35) Δr=0.0064`, `(28,29) 0.0205`, `(9,10) 0.0612`), which are allowed
   because even and odd Maass forms are different symmetry sectors. This also explains the
   Round-17 residue spikes at near-coincident zeros.
6. **Rigorous status:** the only proved statements remain the exact positive expansion,
   divisor/scaling identities, and the **conditional** smoothed explicit formula for
   `W∈C_c^∞`; the triangular kernel used here is outside the C∞ hypothesis. All peaks,
   p-values, reconstructions, gap statistics and new Mayer roots are **numerical
   observations** with stated finite-window/truncation limitations.

## 1. Positive generalized coefficients and validation
The exact expansion of Round 17 is
```
Q_d(s)=Σ_{n≥1}Σ_M w(M)(n²N_M)^{-ds}=Σ_x c_x x^{-ds},
c_x=Σ_{n²N_M=x^{1/d}}w(M)>0,   w(M)=∏_P [∏_{j=1}^{M_P}(1-N(P)^{-j})]^{-1}>0.
```
For each trace `t`, primitive geodesics share norm `N_t=((t+√(t²-4))/2)²`; primitive
multiplicities `p(t)` are obtained from narrow class numbers minus proper powers. Grouping
`p(t)` copies and convolving the local weights `q(M)=1/∏_{j=1}^M(1-N_t^{-j})` generated:
```
primitive norm groups (N_t≤10^6): 998
geodesic-multiset atoms N_M≤10^6: 4822
generalized atoms x=n²N_M≤10^6 with weights c_x: 16256
first x: 1, 4, 6.85410, 9, 13.92820, 16, 22.95644, 25, 27.41641, 33.97056 (as Round 16)
```
Validation of the positive series at `s=5` (tail negligible, `<1e-26`):
```
Σ_{x≤10^6} c_x x^{-5} = 1.00107658352062570
Mayer Q_1(5)=ζ(10)/Z_S(5) = 1.00107658352062542   (|diff|=2.6e-16)
```
The exact unweighted counts agree with Round 17, e.g. `C_1(100)=43.010680`,
`C_1(10^4)=3908.349305`, `C_1(10^6)=386027.519389`, while
`[C_1(Y)-R_1Y]/√Y=0.457,0.465,-0.236` at `Y=10^4,10^5,10^6`.

## 2. Smoothed asymptotic and the test function used
For `W(y)` supported on `(0,1]`, define `S_d(X;W)=Σ_{x^d≤X}c_x W(x^d/X)`. Mellin inversion
on `Q_d(s)=ζ(2ds)/Z_S(ds)` gives, if vertical growth of `Q_d` and the residue series are
controlled,
```
S_d(X;W)=Σ_{ρ∈{1/d,w_j/d}} Res_ρ Q_d · X^ρ Ŵ(ρ)+O(Y^σ),
```
where `w_j=1/2+ir_j`, `Res_{1/d}Q_d=R_1/d`, `Res_{w_j/d}Q_d=ρ_j/d` with `ρ_j=Res_{w_j}Q_1=w_jc_j`.
Using `Ŵ(s)=∫_0^1W(y)y^{s-1}dy` and rescaling `Y=X^{1/d}`:
```
W(y)=(1-y)_+:  Ŵ(s)=1/[s(s+1)],  S_d(X)=R_1X^{1/d}d/(d+1)
               +2 Re Σ_j [c_j d/(w_j+d) X^{w_j/d}]+error.
```
Thus `[S_d(X)-R_1X^{1/d}d/(d+1)]/X^{1/(2d)}` should oscillate at frequencies `r_j/d`
with complex coefficients `a_j^{(d)}=c_jd/(w_j+d)`.
**Rigour caveat:** `(1-y)_+` has only a jump in the first derivative, `Ŵ(s)∼s^{-2}`;
for a literal contour-shift theorem one uses `W∈C_c^∞(0,1]` (or a Schwartz kernel on
`(0,∞)`) whose Mellin transform decays rapidly in vertical strips, plus polynomial growth
of `Q_d` in the critical strip and convergence of the residue series. Those growth bounds
are standard conditional inputs (Round 17), not proved here; the triangular kernel is a
numerical device with stronger leakage/tail than a C∞ kernel.

## 3. Hann periodogram at d=1 and d=2
Grid: `N=4096` log-uniform points in `Y∈[10,10^6]`, Hann time window, zero-padded FFT
(`M=131072`); natural width resolution `2π/ΔlnY=0.5458`. `d=1` uses `X=Y`; `d=2` uses
`X=Y²` so log-range and frequencies both rescale by 2 and give the same intrinsic test.
```
d=1   j   r_j     f_peak   err      A_peak    A_pred    peak/bg   P_exact
      1   9.534   9.531   -0.0024  0.011932  0.011933   11.98     12.218
      2  12.173  12.140   -0.0330  0.003499  0.003482    2.40      3.574
      3  13.780  13.606   -0.1734  0.002828  0.003775    1.77      2.597
      4  14.359  14.664   +0.3050  0.001842  0.002735    1.28      1.091
      5  16.138  15.857   -0.2811  0.000949  0.001370    1.33      0.769
      6  16.644  16.778   +0.1335  0.000804  0.001375    1.14      0.772
      7  17.739  17.750   +0.0110  0.000905  0.001107    1.20      0.926
      8  18.181  18.517   +0.3360  0.000960  0.000942    0.97      0.686
      9  19.423  19.438   +0.0141  0.003956  0.005316    4.54      4.050
     10  19.485  19.438   -0.0471  0.003956  0.005445    4.44      4.027
```
`A_pred=2|c_jd/(w_j+d)|`; `P_exact` is the Hann periodogram interpolated at exact `r_j`.
For `d=2`, the same table appears at `r_j/2` with amplitudes exactly doubled
(`A_peak(1)=0.023369` at `4.7656`, ratio to `r_1/2=4.7668` error `-0.0012`), as predicted by
`a_j^{(2)}=c_j·2/(w_j+2)`; peak/background ratios are identical.
**What is clean and what is not:** isolated strong lines `j=1,2` match predicted amplitude
and phase to `0.0–0.3%` and `<0.0005` rad. Pairs `(3,4)`, `(5,6)`, `(7,8)` are separated by
`0.44–0.58`, at or inside one resolution element, and `(9,10)` by `0.061`; their local peaks
are blends and unmodelled `j>10` Maass terms contribute background, so the exact-frequency
projection deviates for `j≥3` (`a_obs/a_pred=0.67,0.39,0.55,0.55,0.82,0.71,0.74,0.72`).
Sensitivity to `Ymin∈{1,2,10,100}`: the first peak stays in `9.527–9.534` with amplitude
`0.01192–0.01194`; the second in `12.14–12.18` with amplitude `0.00350–0.00361`.

## 4. Reconstruction and null tests
**Ten-pole reconstruction (`d=1`)** using the exact complex predictions `a_j=c_j/(w_j+1)`:
```
J:            1       2       3       5       8      10
R²(pred):   0.573   0.624   0.689   0.730   0.745   0.822
corr:       0.757   0.790   0.830   0.854   0.863   0.907
RMS resid: 0.00728 0.00683 0.00622 0.00579 0.00563 0.00470
```
Total residual RMS is `0.01114`; the first ten predicted poles explain `82%` of variance.
The `d=2` reconstruction gives `R²(10)=0.817`, again consistent with scaling.

**Null tests (first ten Maass frequencies, `d=1`, 100k random sets):**
```
single-frequency empirical p (200k uniform f∈[5,30]):
  j=1..10: 0.00015, 0.094, 0.177, 0.409, 0.561, 0.559, 0.470, 0.607, 0.055, 0.059
random 10-frequency set, statistic Σ log P(f_j):
  observed 6.635; null median -4.187, max 14.336; p=0.00957
translation comb r_j+δ, δ∈[-2,2]: p=0.0218 (best δ=+0.0482)
residual shuffle (1000 permutations): p=0.00100
Riemann baseline γ_j/2: stat -6.358, p=0.646
Riemann baseline γ_j:   stat -10.607, p=0.855
```
Interpretation: `r_1` is a clear isolated line; the first-ten comb is significant at
`p≈0.01` against random sets and `p≈0.02` against translations, but single-line
significance for `j=2..8` is weak, as expected from `|a_j|` dropping to `~10^{-3}` while
the unmodelled high-frequency tail has RMS `0.0047` over the finite window. The baseline
frequencies `γ_j/2` (where uncancelled Selberg zeros `ρ/2` would sit) show no power,
consistent with the exact cancellation by `ζ(2s)`.

## 5. Gap statistics, parity sectors, and relation to Riemann zeros
I used the first 50 level-1 Maass eigenvalues from LMFDB (`1.1–1.50`, 8-digit values;
first ten agree with Round 17 to `8.0e-8`), with their even/odd labels, and compared to the
first 50 Riemann zeros computed by `mpmath.zetazero`. Unfolding used empirical
`Nbar(r)=a r²` (least-squares ranks) for Maass and `N(T)≈T/(2π)(log(T/(2π))-1)+7/8`
for Riemann zeros, then normalized gaps to unit mean.
```
gap variance (normalized NN): Maass all 0.455 (N=49), odd 0.203 (N=31),
  even 0.266 (N=17), Riemann50 0.112 (GUE Wigner surmise 0.178)
minimum normalized gap: all 0.0163, odd 0.0771, even 0.0427, Riemann 0.388
KS vs GUE: all D=0.212 p=0.021; odd D=0.141 p=0.523; even D=0.265 p=0.153;
           Riemann50 D=0.110 p=0.562
KS vs Poisson: Riemann p=3e-7; Maass all p=0.072
two-sample KS: Maass(all) vs Riemann D=0.265 p=0.063; Maass(odd) vs Riemann D=0.192 p=0.422
```
Pair correlation `g(s)` in bins centered `0.12,0.38,...,1.88` (unit mean spacing):
```
Maass all: 0.72 0.40 0.72 0.56 0.96 0.72 1.04 1.04
Maass odd: 0.50 0.12 0.50 0.62 1.00 1.25 1.00 1.00
Riemann50: 0.00 0.08 1.04 1.04 0.88 0.80 1.04 0.88
GUE:       0.05 0.39 0.78 0.98 0.99 0.95 0.97 1.00
mixture:   0.53 0.69 0.89 0.99 0.99 0.98 0.98 1.00
```
With 49 gaps the histograms are noisy, but the pattern is coherent: each parity sector is
globally GUE-like (odd KS `p=0.52`), while the union has extra level crossings (small gaps,
larger variance) because even and odd sectors do not repel each other. The ten closest
pairs among the first 50 include seven cross-parity pairs, e.g.
`(34,35) o/e 0.0064`, `(28,29) o/e 0.0205`, `(9,10) e/o 0.0612`, `(22,23) o/e 0.0952`.
Near-degenerate cross-parity pairs make `|Z_S'(w_j)|` small and `|Res Q_1|` large, linking
round-17 residue outliers to symmetry-sector crossings.
Cross-distance Maass vs raw Riemann zeros: nearest distance `0.0026`, mean `1.285`
(vs uniform expectation `~0.66` for a Poisson set); this is just the expected occasional
near-coincidence of two dense unrelated sequences, not evidence of a relation.

## 6. Mayer checks for new roots and honest scope
Using the LMFDB values as initial guesses, one complex Newton step with finite-difference
`Z_S'(1/2+ir)` at Mayer truncation `N` gave:
```
 j   r_LMFDB       N    r_Mayer         r_M-r_L     |Z(r_L)|    |Z(r_M)|
11  20.1066946    70  20.1066946763   +7.6e-8     7.34e-7     9.20e-9
20  25.0508548    84  25.050854757    -4.3e-8     9.78e-7     3.39e-7
30  28.8633943    94  28.8633937526   -5.5e-7     1.03e-5     8.76e-6
```
This extends the Mayer verification beyond `j=10` (first ten were checked in Round 17),
but only three representative roots `r_11,r_20,r_30` were refined here; the remaining 47
values used in gap statistics are LMFDB tabulated values, not independent Mayer outputs.
The residual `|Z|` at `j=30` reflects truncation/precision at `N=94`, not a failure of the
root. The empirical Weyl coefficient from first 50 is `a=0.0363` (`odd 0.0236`, `even
0.0127`) versus low-T `1/12=0.0833`; low-`r` Weyl convergence is poor, so the unfolding is
empirical and gap statistics should be read as finite-sample observations.

**What is rigorous / what is numerical.**
- Rigorous (standard Selberg divisor/Mayer determinant): exact positive expansion on
  `Re s>1/d`; `C_d(X)=C_1(X^{1/d})`; pole set `1/d`, `1/(2d)±ir_j/d`; residue formulas;
  cancellation of `ρ/(2d)` zeros with `ζ(2ds)`; Mayer determinant identities.
- Conditional: smoothed contour formula with `W∈C_c^∞` and polynomial growth/residue
  convergence; the `d=1` and `d=2` scaling laws. The triangular weight is numerical.
- Numerical only: periodogram frequencies/amplitudes, null p-values, ten-pole
  reconstruction, gap/pair statistics, and the three new Mayer Newton roots.
- Structural statement on Riemann zeros: `Q_d` has **no poles** at `ρ/(2d)` (the zero of
  `Z_S(ds)` is cancelled by the zero of `ζ(2ds)`), so ζ zeros cannot appear as oscillatory
  poles in `C_d`; conversely Maass eigenvalues are Laplace eigenvalues of `PSL(2,Z)\H`, and
  no known relation identifies them with ζ zeros. Accidental near-coincidences exist but
  are not a spectral correspondence; the baseline periodogram at `γ_j/2,γ_j` is empty.

## 7. Next tests and reproducibility
1. Extend atom enumeration to `Y=10^7` (or use a smooth count formula) to halve resolution
   and separate pairs `(3,4)`, `(5,6)`, `(9,10)`, `(34,35)`; current range is resolution-limited.
2. Compute residues `c_j` for `r_11–r_30` by Mayer derivatives; predict and test the observed
   peak amplitudes of clusters (e.g. `26.09,28.53,30.37,31.66`) and the cross-parity
   pair-residue correlation quantitatively.
3. Test a genuine C∞ compact-support kernel (or higher `(1-y)^m` kernels) to reduce tail
   leakage and bring numerical smoothing closer to the conditional theorem.
4. Compute additional Mayer roots beyond `j=30` with `N≥100–130` and higher precision,
   and verify the parity labels independently from `±1` eigenfunctions.
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round18_maass_signal.py > output_round18_maass_signal.txt
```
Runtime `88.6 s`; new files: this report, the Round-18 script and output. `~/lean` untouched.
