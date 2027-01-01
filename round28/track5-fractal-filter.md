# Round 28 Track 5 — Transfer-matrix benchmark of the Berggren Lambda_AC fractal filter

**Date:** 2026-12-31.  
**Script:** `experiments/round28_photonic_tmm.py` (new; exit 0, ~40 s).  
**Output:** `experiments/output_round28_photonic_tmm.txt` (192 lines).  
**Scope:** exact 1D normal-incidence TMM benchmark, N=2..5 dielectric multilayers, matched controls, acoustic 30 cm N=2 tube export. `~/lean` was not touched.

## 0. Verdict box

1. **Exact geometry recovered.** The directive fractions `{1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3}` are exactly the 7 widths of the depth-2 Lambda_AC stack: four `{A,C}` cylinder intervals (H) separated by three complement/B-gap layers (L). Sum = 1 exactly; no ambiguous convention was needed.
2. **General N convention.** Lambda_AC generation N = sorted depth-N `{A,C}` cylinders (`2^N`) plus complement gaps (`2^N-1`), total `L_N=2^(N+1)-1` layers and total thickness 1: 7, 15, 31, 63 for N=2..5. Both controls have identical `L_N` and total thickness.
3. **Energy conservation certified.** All optical TMM runs (baseline, switches, sensitivity scans) satisfy `max |R+T-1| = 4.80e-13 < 1e-12`; acoustic N=2 tube `max |R+T-1| = 1.33e-15 < 1e-12`.
4. **Honest falsification result: mixed, not uniformly worse or better.** In the main band `w∈[0.05,100]` (11 octaves), Lambda_AC has *narrower* stop-band coverage than symmetric Cantor for N=2,3 (0.0129 vs 0.1106; 0.2651 vs 0.3239), but *wider* coverage for N=4,5 (0.6213 vs 0.4314; 0.6061 vs 0.2690). Passband ripple `Var(T)` is slightly *lower* for Lambda_AC only at N=2, and *higher* at N=3,4,5. Coverage is band-dependent (Section 5).
5. **Branch-B switch works as a defect switch.** Toggling the central root B-gap layer `n_L→n_H` creates narrow defect resonances inside baseline stop bands with grid-converged `max Q = 346, 1397, 20715, 22018` and peak contrasts `21, 31, 46, 49 dB` for N=2..5. Global toggle of all B-gaps changes stop-band transmission by `mean|ΔT| ≈ 0.53–0.59`.
6. **30 cm N=2 acoustic tube exported.** Exact millimetre layers: `[60, 15, 25, 50, 30, 20, 100] mm`; TMM stop bands 2276.8–3004.7 Hz and 3746.4–4906.9 Hz, pass-band resonances at 1027.6 Hz and 3414.4 Hz.

## 1. Exact Lambda_AC construction (from the IFS)

The Berggren maps on `[0,1]` (Round 27, `investigation2-bgs.md`) are
```
g_C(x)=x/(1+2x) on [0,1/3],   g_B(x)=1/(2+x) on [1/3,1/2],   g_A(x)=1/(2-x) on [1/2,1].
```
They tile `[0,1]` with `C∪B∪A`. Deleting `B` leaves the binary `{A,C}` parabolic IFS with attractor `Lambda_AC`. For the finite multilayer approximation I used the depth-N binary cylinder partition plus its complement gaps (all gaps are images of the `B`-branch, including the root gap `g_B([0,1])=[1/3,1/2]`).

For N=2 the exact intervals/widths are:
```
cy l  [0,1/5]   1/5     gap [1/5,1/4]   1/20
cyl   [1/4,1/3] 1/12    gap [1/3,1/2]   1/6   (root B-gap)
cyl   [1/2,3/5] 1/10    gap [3/5,2/3]   1/15
cyl   [2/3,1]   1/3
```
This is *exactly* `[1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3]`, sum `=1`, and matches the directive order. I assign `cyl→n_H` and `gap→n_L` in the baseline stack.

For N=3 the exact 15-layer widths in order (alternating cyl/gap) are
```
1/7, 1/42, 1/30, 1/20, 1/44, 1/77, 1/21, 1/6,
1/18, 1/63, 1/35, 1/15, 1/21, 1/28, 1/4
```
(sum = 1 exactly; note the persistent central root B-gap `1/6` and the thick outer `1/7`, `1/4` cylinders). The exact endpoint calculation uses the Möbius derivative
```
F_w'(x)=1/(c_w x+d_w)^2,   width(g_w([0,1])) = 1/(d_w(c_w+d_w))
```
with integer matrices `M_C=[[1,0],[2,1]]`, `M_B=[[0,1],[1,2]]`, `M_A=[[0,1],[-1,2]]`, composed as rational Möbius maps; no floating point enters the geometry.

For N=3..5 the same exact `Fraction` Möbius construction yields:
```
N  L_N  cyl  gap  min width   max width   Cantor L_N   Bragg design w0
2   7    4    3   0.05000     0.33333      7            5.05544
3  15    8    7   0.01299     0.25000     15           11.19418
4  31   16   15   0.00351     0.20000     31           23.47167
5  63   32   31   0.00094     0.16667     63           48.02665
```
The thick outer layers `A^N` (width `1/(N+1)`; 1/3, 1/4, 1/5, 1/6) and `C^N` (width `1/(2N+1)`; 1/3, 1/5, 1/7, 1/9) are the parabolic-cusp manifestation: `g_A` fixes `x=1` (`g_A'(1)=1`) and `g_C` fixes `x=0` (`g_C'(0)=1`), so iterates shrink only polynomially (`~N^{-2}` at the cusp) while hyperbolic mixed words shrink exponentially. This is the precise source of the "thick outer layers + nonlinear impedance chirp": the outer boundaries of the stack remain O(1) thick for every N while interior layers proliferate at all scales.

Control A is the symmetric middle-third Cantor depth-N cylinder+gap stack (same `L_N`, total thickness 1, equal cylinder width `3^{-N}`; gaps are `2·3^{-N}, 2·3^{-(N-1)}, ...`). Control B is an alternating H/L periodic quarter-wave Bragg stack with the same `L_N` and total thickness 1, starting/ending H; its quarter-wave design frequency is fixed by the thickness constraint: `w0=(π/2)(N_H/n_H+N_L/n_L)`, `N_H=(L+1)/2`, `N_L=(L-1)/2`. Thus all three structures are compared at exactly matched total length and layer count with no extra tuning parameter.

## 2. TMM implementation and metric definitions

Optical layers (`n_H=3.48`, `n_L=1.45`, air `n0=n_sub=1`) use the exact characteristic matrix at normal incidence:
```
M_j = [[cos δ_j, i sin δ_j / n_j], [i n_j sin δ_j, cos δ_j]],  δ_j = w n_j d_j/L_tot
M = M_1 M_2 ... M_L,  den=A+B+C+D,
r=(A+B-C-D)/den,  t=2/den,  R=|r|²,  T=|t|²,  w = ω L_tot/c = 2π f L_tot/c.
```
No absorbing layers or approximations; `R+T=1` is an algebraic identity checked numerically. Dimensionless main grid: uniform `w∈[0.05,100.0]`, `200001` points (`Δw=4.997e-4`), representing ~11 octaves. Metrics:
- **Stop-band coverage fraction:** `mean(T(w)<0.01)` over the grid.
- **Passband:** `T(w)≥0.5`. **Passband ripple variance:** `Var(T)` over all passband grid points (also reported `Var(log10 T)`).
- **Defect modes / Q:** local peaks of the switched transmission inside a baseline stop band (`T_base(w_peak)<0.01`, peak height `>0.2`), refined with scalar `minimize_scalar`/Brent root finding; `Q=w_peak/FWHM` where FWHM is the half-power width in `w`.
- **Branch-B switches:** (S1) central root B-gap layer toggled `n_L→n_H` (defect cavity); (S2) all B-type gap layers toggled `n_L→n_H` (stack becomes all H).

## 3. Optical benchmark results (main grid)

```
N  structure  layers  stopfrac  passfrac  Var(T)_pb  Var(logT)_pb  meanT   max|R+T-1|
2  Lambda_AC     7    0.01290   0.21297   0.02164    0.00797      0.28666  1.78e-15
2  CantorA       7    0.11057   0.41684   0.02271    0.00747      0.42303  2.44e-15
2  BraggB        7    0.21406   0.58603   0.02753    0.00966      0.47704  2.22e-15
3  Lambda_AC    15    0.26507   0.08865   0.02221    0.00789      0.14402  5.55e-15
3  CantorA      15    0.32393   0.39644   0.01992    0.00639      0.39126  6.66e-15
3  BraggB       15    0.26362   0.58281   0.02687    0.00933      0.48299  6.22e-15
4  Lambda_AC    31    0.62129   0.05283   0.02267    0.00834      0.08039  6.71e-14
4  CantorA      31    0.43144   0.37795   0.01859    0.00602      0.36795  1.71e-13
4  BraggB       31    0.25575   0.60683   0.02684    0.00932      0.49510  2.95e-14
5  Lambda_AC    63    0.60609   0.05749   0.02278    0.00846      0.08264  1.36e-13
5  CantorA      63    0.26901   0.46907   0.01759    0.00559      0.45436  3.65e-13
5  BraggB       63    0.26058   0.59738   0.02675    0.00929      0.48940  1.42e-13
```
(`max|R+T-1|` in the full output includes all switch/sensitivity runs; global maximum `4.80e-13`.)

Key reading: the periodic Bragg control has the widest *uniform* stopband coverage (~0.26), as expected from a quarter-wave design. Lambda_AC and symmetric Cantor both obey `L_N=2^(N+1)-1`; at equal total thickness and layer count Lambda_AC's parabolic thick outer layers combined with fine inner chirp produce high high-frequency stop-band coverage at N=4,5, while the low-N structures are mostly passband at low frequency.

## 4. Branch-B switch, defect modes and Q-factors

**S1 — central B-gap defect switch.** Toggling only the root/widest gap layer (`[1/3,1/2]` for Lambda_AC; central gap for Cantor; central layer for Bragg) from L to H creates a cavity mode inside the baseline stop band. Max-Q and peak contrast over baseline stop-band points:
```
N  structure  n_def   max_Q      w_peak   T_switch  T_base    contrast    dB
2  Lambda_AC    1      346.4    69.800    0.8167    6.26e-03  1.30e+02   21.15
2  CantorA      6      857.1    86.174    1.0000    3.18e-03  3.14e+02   24.97
2  BraggB      10      806.8    96.418    1.0000    2.07e-03  4.83e+02   26.84
3  Lambda_AC   14     1396.6    99.717    0.5127    4.35e-04  1.18e+03   30.71
3  CantorA     15    20907.0    86.440    1.0000    2.42e-06  4.13e+05   56.16
3  BraggB       8     7599.2    55.971    1.0000    1.57e-06  6.37e+05   58.04
4  Lambda_AC   19    20715.1    86.282    0.9932    2.26e-05  4.39e+04   46.43
4  CantorA     19  1604638.1    95.873    0.9999    5.33e-10  1.88e+09   92.73
4  BraggB       2   185768.2    65.790    1.0000    4.37e-09  2.29e+08   83.60
5  Lambda_AC   20    22018.5    95.241    0.9976    1.23e-05  8.11e+04   49.09
5  CantorA     10    12861.1    46.250    1.0000    1.79e-05  5.60e+04   47.48
5  BraggB       0       none     -         -         -         -          -
```
Caveat: the very high Cantor/Bragg Q values at N=3,4 are grid-limited lower bounds (extremely narrow linewidth ~1e-4–1e-6); the Lambda_AC maxima are well resolved and stable across 100k/200k/400k grids (Section 5). For baseline defect-like peaks (immediate local valleys `T<0.01` both sides), Lambda_AC maxima are 0, 376, 10292, 10545 vs Cantor 470, 14118, 408001, 12138 for N=2..5.

**S2 — global Branch-B switch (all gap layers `n_L→n_H`).**
```
N  stopfrac   mean|ΔT| in stop  median(T_sw/T_base)  frac T_sw>0.5  min T_sw
2  0.01290    0.58556           66.9                 0.5636         0.2818
3  0.26507    0.53044          160.6                 0.4375         0.2818
4  0.62129    0.52628          498.3                 0.4273         0.2818
5  0.60609    0.52643         1427                 0.4231         0.2818
```
The switched state is an all-H slab whose only reflection dips are Fabry-Perot resonances of total thickness `L_tot=1`; hence high contrast across almost all baseline stop-band frequencies except the highlighted dips.

## 5. Grid and bandwidth sensitivity audit

Stop-band fraction at different band cutoffs/grids:
```
N  structure   wmax=50   wmax=100  wmax=200  100k@100  400k@100
2  Lambda_AC   0.00568   0.01290   0.01314   0.01290   0.01290
2  CantorA     0.11064   0.11057   0.11485   0.11056   0.11057
3  Lambda_AC   0.23508   0.26507   0.23330   0.26509   0.26509
3  CantorA     0.33959   0.32393   0.30291   0.32394   0.32392
4  Lambda_AC   0.40133   0.62129   0.71216   0.62130   0.62130
4  CantorA     0.43861   0.43144   0.43972   0.43144   0.43144
5  Lambda_AC   0.40739   0.60609   0.78808   0.60611   0.60610
5  CantorA     0.28377   0.26901   0.56249   0.26904   0.26902
```
Grid refinement at fixed band `w≤100` changes stop fraction by `<3e-5` and passband variance by `<1e-5`. Bandwidth truncation changes coverage substantially, especially for N=5 where the Cantor control has many narrow high-frequency resonances; all main-table comparisons are therefore stated at fixed `w∈[0.05,100]`. Lambda_AC S1 max-Q is stable to `<0.1%` at N=2..5 across 100k–400k grids. No cherry-picking: the N=2,3 stop-band loss and N=3,4,5 ripple disadvantage of Lambda_AC are reported explicitly.

## 6. Acoustic 30 cm N=2 tube export (c0=343 m/s, A_L/A_H=4.0)

Acoustic layers use the same 2×2 characteristic matrix with `n_j→1/Z_j`, `Z_H=1`, `Z_L=1/4` (`Z∝1/area`), same air `c0=343 m/s`, reference impedance `Z0=Z_H` at both ends. Exact fractions and dimensions:
```
#  type  fraction  len_mm   x0_mm   x1_mm   area/A_H  Z/Z_H   f_qw_Hz   f_hw_Hz
1  cyl   1/5       60.000    0.0    60.0     1.000    1.000   1429.17   2858.33
2  gap   1/20      15.000   60.0    75.0     4.000    0.250   5716.67  11433.33
3  cyl   1/12      25.000   75.0   100.0     1.000    1.000   3430.00   6860.00
4  gap   1/6       50.000  100.0   150.0     4.000    0.250   1715.00   3430.00
5  cyl   1/10      30.000  150.0   180.0     1.000    1.000   2858.33   5716.67
6  gap   1/15      20.000  180.0   200.0     4.000    0.250   4287.50   8575.00
7  cyl   1/3      100.000  200.0   300.0     1.000    1.000    857.50   1715.00
```
Sum = 300.000 mm. `f_qw=c0/(4d)` and `f_hw=c0/(2d)` are single-layer quarter/half-wave estimates (mm rounded to 0.001). Acoustic TMM scan 10–5000 Hz, 100001 points (`Δf=0.0499 Hz`):
- energy audit `max|R+T-1| = 1.33e-15`;
- stop-band coverage `T<0.01`: `0.37848`;
- stop bands: **2276.8–3004.7 Hz** (728.0 Hz wide) and **3746.4–4906.9 Hz** (1160.5 Hz wide);
- pass-band resonances `T≥0.5`: **1027.61 Hz** (`T=0.9557`) and **3414.38 Hz** (`T=0.9836`);
- sample `T`: 100 Hz 0.924, 500 Hz 0.544, 857.5 Hz 0.836, 1429.2 Hz 0.671, 2000 Hz 0.0259, 2500 Hz 0.00672, 3414.4 Hz 0.984, 4500 Hz 0.00320.

## 7. Assumptions, caveats, falsification statement

1. **Layer convention** is explicit and exact: cylinders=H, B-image gaps=L in baseline; this convention is fixed for both Lambda_AC and symmetric Cantor controls (and the Bragg control alternates H/L). Other material assignments would change raw transmission levels but not the geometric comparison framework.
2. **Matched controls** match total thickness `L_tot=1`, layer count `L_N=2^(N+1)-1`, and air cladding. Periodic Bragg must use a generation-dependent quarter-wave frequency because matching both thickness and layer count leaves no free design wavelength.
3. **Falsification of the simple superiority hypothesis:** in the main band, Lambda_AC is *not* uniformly better than symmetric Cantor in stop-band coverage or passband ripple. It loses coverage at N=2,3 and has higher passband ripple at N=3,4,5; it wins coverage at N=4,5 in this band, but that win is sensitive to upper frequency cutoff. The strong defensible positives are the exact parabolic thick-outer-layer geometry, the exact directive fraction match, exact energy conservation, and high-Q B-gap defect switching.
4. **Defect Q caveat:** Q is defined by grid-resolved half-power width; extremely narrow Cantor/Bragg resonances are lower bounds at the stated grid. The central-gap-switch interpretation of "B-gap" is a modeling choice; global B-branch switch metrics are reported as a second interpretation so no single convention hides contrast.
5. **Acoustic caveat:** the 30 cm tube is modeled as a lossless stepped-area duct with anechoic/duct reference impedance `Z0=Z_H` at both ends (no radiation reactance or viscous/thermal losses). Predicted stop bands are for this model; a physical 3D print will shift with end corrections and losses.

## 8. Reproduction, audit checklist and export summary

Run from `~/newmath`:
```
python3 experiments/round28_photonic_tmm.py > experiments/output_round28_photonic_tmm.txt
```
Deterministic (no randomness, no external data). The script computes all geometry from exact `Fraction` matrices, all optical spectra on the documented grid, the switch/defect-Q scans, the bandwidth/grid sensitivity table, and the acoustic export; output is 192 lines including full audit values.

Checklist against the Track 5 directive:
- [x] Exact N=2 fractions verified equal to `{1/5,1/20,1/12,1/6,1/10,1/15,1/3}`, sum = 1 (`Section 1`, exact rational arithmetic).
- [x] Exact 2×2 TMM at normal incidence, `n_H=3.48`, `n_L=1.45`; acoustic `A_L/A_H=4.0` (`Section 2` and `Section 5`).
- [x] Lambda_AC N=2..5 compared at matched `L_tot` and matched layer count against symmetric middle-third Cantor and periodic quarter-wave Bragg (`Section 2`).
- [x] (i) stop-band coverage `T<0.01`; (ii) passband ripple variance `Var(T)`; (iii) max defect-mode Q inside stop bands; (iv) Branch-B switch transmission contrast (central defect and global toggles) (`Sections 3–4`).
- [x] Acoustic 30 cm N=2 tube dimensions (mm) and predicted resonance/stop-band frequencies in Hz at `c0=343 m/s`, including layer position, area ratio, impedance ratio, quarter/half-wave estimates (`Section 6`).
- [x] Energy conservation audited: optical `max|R+T-1|=4.80e-13 < 1e-12`; acoustic `1.33e-15 < 1e-12`.
- [x] Falsification documented honestly, including cases where Lambda_AC is worse than symmetric Cantor and band-dependence caveat (`Sections 0, 5, 7`).

Machine-readable acoustic export (layer sequence):
```
fractions = [1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3]
lengths_mm = [60, 15, 25, 50, 30, 20, 100]   # sum 300 mm
types = [cyl, gap, cyl, gap, cyl, gap, cyl]
areas/A_H = [1, 4, 1, 4, 1, 4, 1]
Z/Z_H = [1, 0.25, 1, 0.25, 1, 0.25, 1]
c0_m_s = 343
L_m = 0.30
stop_bands_Hz = [(2276.8, 3004.7), (3746.4, 4906.9)]
passband_peaks_Hz = [1027.61, 3414.38]
```

No existing TMM code was present in the repository, so the implementation is self-contained in `round28_photonic_tmm.py`; it uses only `numpy`, `scipy.signal.find_peaks`, and `scipy.optimize` (`minimize_scalar`, `brentq`) plus `fractions.Fraction`. No Lean or earlier-round files were modified.

**Artifacts:** `experiments/round28_photonic_tmm.py`, `experiments/output_round28_photonic_tmm.txt`, `round28/track5-fractal-filter.md`.
