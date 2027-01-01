# Round 29 Track 5 — Lossy thermoviscous acoustics, FDM tolerance Monte Carlo, OpenSCAD export, 2D open-cavity probe

**Date:** 2026-12-31.
**Script:** `experiments/round29_acoustic_lossy_2d.py` (exit 0, ~204 s, deterministic).
**Output:** `experiments/output_round29_acoustic_lossy_2d.txt` (252 lines).
**OpenSCAD:** `experiments/berggren_n2_acoustic_tube.scad` (valid OpenSCAD source; no `openscad` binary was available in the container, so STL export was not run — see Section 5).
**Files read:** `round29/directive.md` (Track 5), `round28/track5-fractal-filter.md`, `round28/application3-photonic-acoustic.md`, `experiments/round28_photonic_tmm.py`, `round28_application3_devices.py`, `round25/transfer-subtree-audit.md`, `round26/frontier3-ruelle.md`. `~/lean` was not modified (read-only).

## 0. Verdict box

1. **Geometry and radius convention fixed.** `Λ_AC` N=2 exact fractions are `[1/5,1/20,1/12,1/6,1/10,1/15,1/3]`, sum = 1; on 30 cm lengths are `[60,15,25,50,30,20,100]` mm. N=3 is derived by exact rational Möbius composition: 15 layers, sum = 1, minimum layer 3.896 mm (`1/77` of 300 mm). **H (cyl, high impedance) = narrow bore radius 8 mm (diameter 16 mm); L (gap, low impedance) = wide bore radius 16 mm (diameter 32 mm)**, giving `A_L/A_H = (16/8)² = 4` exactly and `Z_L/Z_H = 1/4`.
2. **Kirchhoff–Helmholtz thermoviscous attenuation implemented.** `α_tv(ω,r) = (1/(r c))√(ω ν/2)·[1+(γ−1)/√Pr]` in Np/m, with `δ_v=√(2ν/ω)`, `δ_th=√(2α_th/ω)=δ_v/√Pr`. Wide-tube condition holds: `r/δ_v ≥ 36.6` at 100 Hz (r=8 mm), `≥ 283` at 6 kHz; `δ/r ≤ 0.027` at 100 Hz. At 6 kHz, `α_tv = 0.286 Np/m = 2.486 dB/m` (8 mm) and `0.143 Np/m = 1.243 dB/m` (16 mm).
3. **TMM audits pass.** Matched lossy layer agrees with analytic `T=exp(−2αd)` to `1.1e-16`; 3-layer scattering formula agrees with direct linear solve to `1.1e-16`; lossless `max|R+T−1| = 1.78e-15` (N=2) and `1.51e-14` (N=3), both `<1e-12`; lossy `max(R+T−1) = −7.11e-3` (N=2) and `−7.14e-3` (N=3), i.e. strictly passive with ≥0.71% dissipated at the worst point.
4. **Loss does not destroy the stop bands; it slightly deepens them.** Lossless vs lossy stop-band depths: N=2 `22.120→22.414 dB` (band 1), `25.442→25.804 dB` (band 2); N=3 `29.738→30.067`, `46.321→46.645`. 100% of stop-band grid points preserve ≥85% of lossless attenuation in dB.
5. **High-Q needles are damped as expected.** N=2: 3414.377 Hz `Q 50.58→41.69` (`Q_ratio 0.824`, peak `0.984→0.622`, −1.989 dB), 6327.044 Hz `Q 35.23→30.63` (`0.870`). N=3: 4478.896 Hz `Q 114.19→75.53` (`0.661`, peak `0.983→0.405`, −3.850 dB), 6933.138 Hz `Q 1979→301` (`0.152`, peak `0.835→0.0179`, −16.689 dB; note this needle is above the 6.28 kHz plane-wave cutoff of the 32 mm-wide section).
6. **Monte Carlo ±0.2 mm falsification result: thresholds are NOT tripped.** Over 200 runs per generation, independent `U(−0.2,+0.2)` mm on every layer length and every inner diameter (seed 20261231): N=2 center shifts mean 0.207%/0.167%, max 0.686%/0.425%; N=3 mean 0.405%/0.320%, max 1.256%/1.067%. **0% of runs exceed 5% center shift; 0% lose >30% depth; 100% preserve ≥85% of lossless stop-band depth** (minimum preserved ratio 0.9876 N=2, 0.9085 N=3). Correlated worst-case ±0.2 mm corners give at most 2.264% shift (N=3) and 0.9542 preserved ratio.
7. **Minimum viable generation for desktop FDM: N=2.** Both N=2 and N=3 survive ±0.2 mm in the ideal 1D TMM, but N=2 has a 15 mm minimum layer (75× the ±0.2 mm tolerance), whereas N=3 has a 3.896 mm minimum layer (19.5× tolerance), twice the lines and higher plane-wave risk. In the correlated tolerance sweep N=3 reaches 5.63% band-1 shift at J=0.75 mm, while N=2 stays ≤2.06% up to J=1.5 mm. N=2 is the minimum viable, robust FDM generation.
8. **2D open-cavity probe: real FD computation; no spectral-gap correlation with Pollicott–Ruelle Δ falls out.** Cell-centred FV Helmholtz on `[0,1]²` with a rigid-wall aperture on `y=1, x∈(1/3,1/2)` (the deleted B interval) into a PML chimney: 19 converged resonances (`Re k<14`, matched N=36 and N=48 within 2%; max relative difference 2.28e-3; PML variation 1.34e-4). Decay rates γ range from 1.3e-5 to 0.300; maximum consecutive gap is 0.06847 (between 0.19432 and 0.26279), not the Round-26 `Δ_AB=0.28093` (nearest γ distance 0.01815) nor `Δ_AC=0.45666`. **H5B gap-correlation hypothesis: not supported.** The IFS-to-cavity mapping remains speculative, as Round 28 already concluded.

## 1. Exact Λ_AC geometry and layer tables

The IFS on `[0,1]` is `g_C(x)=x/(1+2x)` on `[0,1/3]`, `g_B(x)=1/(2+x)` on `[1/3,1/2]`, `g_A(x)=1/(2−x)` on `[1/2,1]`. Generation N has `2^N` `{A,C}` cylinders (H) and `2^N−1` gaps (L), total `2^(N+1)−1`. All fractions are computed with `fractions.Fraction`; the N=2 list is asserted equal to the directive list and both generations are asserted to sum exactly to 1.

**N=2 (7 layers, total 300 mm):**

| # | kind | fraction | length mm | x0–x1 mm | inner radius mm |
|---:|---|---:|---:|---:|---:|
| 1 | cyl (H) | 1/5 | 60.0000 | 0.000–60.000 | 8.0 |
| 2 | gap (L) | 1/20 | 15.0000 | 60.000–75.000 | 16.0 |
| 3 | cyl (H) | 1/12 | 25.0000 | 75.000–100.000 | 8.0 |
| 4 | gap (L) | 1/6 | 50.0000 | 100.000–150.000 | 16.0 |
| 5 | cyl (H) | 1/10 | 30.0000 | 150.000–180.000 | 8.0 |
| 6 | gap (L) | 1/15 | 20.0000 | 180.000–200.000 | 16.0 |
| 7 | cyl (H) | 1/3 | 100.0000 | 200.000–300.000 | 8.0 |

**N=3 exact fractions (15 layers, total 300 mm):** `[1/7, 1/42, 1/30, 1/20, 1/44, 1/77, 1/21, 1/6, 1/18, 1/63, 1/35, 1/15, 1/21, 1/28, 1/4]`; lengths mm `[42.8571, 7.1429, 10.0000, 15.0000, 6.8182, 3.8961, 14.2857, 50.0000, 16.6667, 4.7619, 8.5714, 20.0000, 14.2857, 10.7143, 75.0000]`; kinds alternate cyl/gap starting and ending with cyl. Minimum layer = 3.8961 mm (layer 6, gap `1/77`).

**Radius / area convention check:** `r_H=8 mm` → `A_H=π(0.008)²=2.0106e-4 m²`; `r_L=16 mm` → `A_L=π(0.016)²=8.0425e-4 m²`; `A_L/A_H=4.0`. Plane-wave characteristic impedance `Z=ρc/A` gives `Z_L/Z_H=1/4`; normalized `Z_H=1`, `Z_L=0.25` (same convention as Round 28). For a perturbed local radius `r_j`, `Z_j=(r_H/r_j)²`.

## 2. Kirchhoff–Helmholtz thermoviscous model (H5A)

Air constants used (20 °C): `c=343 m/s`, `ρ=1.204 kg/m³`, `μ=1.81e-5 Pa·s`, `γ=1.4`, `c_p=1005 J/(kg·K)`, `κ=0.0257 W/(m·K)`. Derived: `ν=μ/ρ=1.503322e-5 m²/s`, `α_th=κ/(ρc_p)=2.123932e-5 m²/s`, `Pr=ν/α_th=0.70780`.

```
δ_v(ω)  = sqrt(2ν/ω)
δ_th(ω) = sqrt(2α_th/ω) = δ_v/sqrt(Pr)
α_tv(ω,r) = (1/(r c)) * sqrt(ω ν/2) * [1 + (γ−1)/sqrt(Pr)]      [Np/m]
I_dB = 8.685889638 * α * L
```

This is Kirchhoff's wide-tube boundary-layer result (Kirchhoff 1868; Rayleigh, *Theory of Sound*; Tijdeman & Prange 1967; Rienstra & Hirschberg, *An Introduction to Acoustics*; Kinsler et al., *Fundamentals of Acoustics*). The two terms are viscous shear and thermal wall losses; the formula is the `r ≫ δ` asymptotic, so the relative expansion error is `O((δ_v/r)²)`. The factor `[1+(γ−1)/√Pr]=1.4747` is frequency-independent.

| f (Hz) | radius (mm) | δ_v (mm) | δ_th (mm) | r/δ_v | α (Np/m) | α (dB/m) | α·30cm (dB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 8 | 0.21875 | 0.26001 | 36.6 | 0.036952 | 0.320963 | 0.09629 |
| 100 | 16 | 0.21875 | 0.26001 | 73.1 | 0.018476 | 0.160482 | 0.04814 |
| 500 | 8 | 0.09783 | 0.11628 | 81.8 | 0.082628 | 0.717696 | 0.21531 |
| 500 | 16 | 0.09783 | 0.11628 | 163.6 | 0.041314 | 0.358848 | 0.10765 |
| 1000 | 8 | 0.06918 | 0.08222 | 115.6 | 0.116853 | 1.014975 | 0.30449 |
| 1000 | 16 | 0.06918 | 0.08222 | 231.3 | 0.058427 | 0.507488 | 0.15225 |
| 3414.38 | 8 | 0.03744 | 0.04450 | 213.7 | 0.215922 | 1.875475 | 0.56264 |
| 3414.38 | 16 | 0.03744 | 0.04450 | 427.4 | 0.107961 | 0.937737 | 0.28132 |
| 4478.90 | 8 | 0.03269 | 0.03885 | 244.8 | 0.247301 | 2.148033 | 0.64441 |
| 6000 | 8 | 0.02824 | 0.03357 | 283.3 | 0.286231 | 2.486172 | 0.74585 |
| 6000 | 16 | 0.02824 | 0.03357 | 566.6 | 0.143116 | 1.243086 | 0.37293 |

(Full table including 2000/5000/7000 Hz is in the output file.) Note these losses are small: even at 6 kHz the loss over a 300 mm narrow section is <0.75 dB, so the "loss destroys stop-band" scenario is not expected and is indeed not observed. The Round-28 estimate "≲1–2 dB over 30 cm for 5–10 mm half-widths" is consistent at the upper end; our exact Kirchhoff value for r=8 mm is 0.096 dB at 100 Hz, 0.304 dB at 1 kHz, 0.746 dB at 6 kHz per 30 cm.

## 3. Lossy 2×2 TMM and spectra

Time convention `exp(−iωt)`; in layer j `k_j = ω/c + i α_tv(ω,r_j)` so propagation `exp(i k x)` decays as `exp(−α x)`, `δ_j = k_j d_j`:

```
M_j = [[cos δ_j, i Z_j sin δ_j], [i sin δ_j / Z_j, cos δ_j]],    M = M_1...M_L = [[A,B],[C,D]]
r   = (Z0 C + D − A − B/Z0) / ((A − B/Z0) − (Z0 C − D)),   τ = A + B/Z0 + r (A − B/Z0)
R = |r|²,   T = |τ|²,   Z0 = Z_H = 1
```

For `α=0` this reduces to the lossless acoustic TMM of Round 28; for `α≥0` passivity requires `R+T≤1`.

**Unit tests and audits (output Section 2):**
- Matched lossy layer, d=50 mm, r=8 mm, f=1 kHz: `T_TMM = 9.883826732697581e-1`, `exp(−2αd) = 9.883826732697580e-1`, relative error `1.123e-16`; `R=1.86e-35`.
- 3-layer lossy stack, TMM formula vs direct 2×2 linear solve: `|r_formula−r_direct|=0.0`, `|T_formula−T_direct|=1.110e-16`.
- N=2 over 140001 frequencies: lossless `max|R+T−1| = 1.776e-15` (**PASS** <1e-12); lossy `max(R+T)=0.992893466939981`, `max(R+T−1) = −7.107e-3` (**PASS** ≤1e-12), minimum dissipated fraction `1−R−T = 7.107e-3`.
- N=3 over 140001 frequencies: lossless `max|R+T−1| = 1.510e-14` (**PASS**); lossy `max(R+T)=0.992858898198513`, `max(R+T−1) = −7.141e-3` (**PASS**), min dissipated fraction `7.141e-3`.

**Stop bands (lossless `T<0.01`, 10–7000 Hz, 0.05 Hz grid):**

| N | band | f_lo–f_hi (Hz) | center (Hz) | width (Hz) | depth lossless (dB) | depth lossy (dB) | mean att lossless (dB) | mean att lossy (dB) | fraction dB≥85% |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 2276.76–3004.77 | 2640.76 | 728.01 | 22.120 | 22.414 | 21.4276 | 21.7227 | 1.0000 |
| 2 | 2 | 3746.40–4906.94 | 4326.67 | 1160.54 | 25.442 | 25.804 | 23.7452 | 24.1146 | 1.0000 |
| 3 | 1 | 4644.22–5382.06 | 5013.14 | 737.84 | 29.738 | 30.067 | 26.9029 | 27.2901 | 1.0000 |
| 3 | 2 | 5473.58–6917.12 | 6195.35 | 1443.53 | 46.321 | 46.645 | 40.4354 | 40.8222 | 1.0000 |
| 3 | 3 | 6948.97–7000.00* | 6974.49 | 51.03* | 32.590 | 33.050 | 27.7371 | 28.5540 | 1.0000 |

`*` Band 3 touches the 7000 Hz scan edge (truncated) and is excluded from Monte Carlo. Lossless stop-band coverage `T<0.01` over 10–7000 Hz: N=2 `0.27019`, lossy `0.28180`; N=3 `0.31939`, lossy `0.32604`. Loss consistently increases attenuation (and slightly widens the `T<0.01` region) as expected from dissipation.

**Transmission peaks / needle damping (peaks of lossless T>0.4):**

| N | f0 (Hz) | T0 lossless | T lossy | Q0 | Q lossy | Q ratio | peak drop (dB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1027.599 | 0.95572 | 0.88387 | broad | broad | — | 0.339 |
| 2 | 3414.377 | 0.98362 | 0.62214 | 50.58 | 41.69 | 0.8242 | 1.989 |
| 2 | 5335.869 | 0.43309 | 0.30053 | 31.97 | 27.56 | 0.8621 | 1.587 |
| 2 | 6327.044 | 0.90538 | 0.62631 | 35.23 | 30.63 | 0.8695 | 1.600 |
| 3 | 819.839 | 0.98545 | 0.91999 | broad | broad | — | 0.299 |
| 3 | 1248.732 | 0.87637 | 0.80124 | broad | broad | — | 0.389 |
| 3 | 3509.280 | 0.46936 | 0.37767 | 15.44 | 14.20 | 0.9198 | 0.944 |
| 3 | 4478.896 | 0.98328 | 0.40524 | 114.19 | 75.53 | 0.6614 | 3.850 |
| 3 | 6933.138 | 0.83500 | 0.01790 | 1979.01 | 300.96 | 0.1521 | 16.689 |

Q is `f_peak/FWHM` with the peak refined by bounded scalar minimization and half-power crossings by Brent root finding. High-Q needles are genuinely damped; the 6933 Hz N=3 needle is the most dramatic (`Q` drops 85%) but lies above the first transverse cutoff `f_c = 1.841 c/(2πr_L) = 6.28 kHz` of the 32 mm-wide section, so its plane-wave prediction is only indicative. The 4478.9 Hz N=3 needle and both N=2 needles are below 6.28 kHz and are the reliable ones (`Q` drop 17–34%, peak drop 1.6–3.85 dB).

## 4. Monte Carlo fabrication tolerance (±0.2 mm, 200 runs)

Protocol: for each run and each layer, length `d_j ← d_j + U(−0.2,+0.2) mm` and inner diameter `D_j ← D_j + U(−0.2,+0.2) mm` (radius ±0.1 mm), independent across layers, fixed seed `20261231`. `Z_j=(r_H/r_j)²` with fixed 8 mm-radius reference leads; the perturbed lengths also change the total length slightly (physical). For each ideal lossless band, the MC band is the contiguous `T<0.01` interval nearest the ideal center; center is its midpoint and depth is `−10 log10(min T)`. "Preserved" = `depth_MC / depth_lossless_ideal`; "destroyed >30%" = preserved <0.70.

**N=2 (minimum layer 15.000 mm = 75.0× the 0.2 mm jitter):**

| band | ideal center (Hz) | depth0 lossless / lossy-ideal (dB) | shift mean / p95 / max (%) | frac shift >5% | depth mean / min / max (dB) | preserved mean / min | frac preserved ≥0.85 | frac destroyed >30% |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2640.76 | 22.120 / 22.414 | 0.2069 / 0.4833 / 0.6863 | 0.0000 | 22.433 / 21.869 / 23.048 | 1.0142 / 0.9887 | 1.0000 | 0.0000 |
| 2 | 4326.67 | 25.442 / 25.804 | 0.1669 / 0.3689 / 0.4247 | 0.0000 | 25.814 / 25.125 / 26.483 | 1.0146 / 0.9876 | 1.0000 | 0.0000 |

**N=3 (minimum layer 3.8961 mm = 19.48× the 0.2 mm jitter):**

| band | ideal center (Hz) | depth0 lossless / lossy-ideal (dB) | shift mean / p95 / max (%) | frac shift >5% | depth mean / min / max (dB) | preserved mean / min | frac preserved ≥0.85 | frac destroyed >30% |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5013.14 | 29.738 / 30.067 | 0.4050 / 0.9515 / 1.2559 | 0.0000 | 29.926 / 27.017 / 32.650 | 1.0063 / 0.9085 | 1.0000 | 0.0000 |
| 2 | 6195.35 | 46.321 / 46.645 | 0.3200 / 0.7649 / 1.0670 | 0.0000 | 46.652 / 45.030 / 48.321 | 1.0072 / 0.9721 | 1.0000 | 0.0000 |

**Falsification tests (all bands, all 200 runs):**
- `>85% of lossless stop-band attenuation preserved`: **100.0% of runs** for every N/band (mean preserved ≈1.01 because loss adds attenuation; minimum 0.9085 for N=3 band 1).
- `center frequency shift >5%`: **0.0% of runs** (max observed 1.256% for N=3 band 1; 0.686% for N=2).
- `depth destroyed >30%`: **0.0% of runs** (worst preserved 0.9085, i.e. 9.15% loss; no run below 0.70).

Thus the directive's "if ±0.2 mm shifts primary N=3 stop bands >5% or destroys >30% depth" condition is **not met** in this 1D TMM model: both N=2 and N=3 pass at ±0.2 mm. The manufacturing recommendation still favors N=2 because of feature size and margin, not because N=3 fails at ±0.2 mm.

**Deterministic correlated ±0.2 mm corners** (all lengths shifted by the same `jL`, all diameters by the same `jD`): N=2 max |shift| = 1.022% (band 1, `jL=+0.2,jD=−0.2`), min preserved = 0.9931; N=3 max |shift| = 2.264% (band 1, `jL=+0.2,jD=−0.2`), min preserved = 0.9542. No correlated corner exceeds 5% shift or 30% depth loss.

**Correlated tolerance sweep** (all lengths and all diameters shifted by `+J` mm; band 1 / band 2 shift % and depth fraction vs lossless):

| N | J=0.20 | J=0.30 | J=0.50 | J=0.75 | J=1.00 | J=1.50 |
|---:|---|---|---|---|---|---|
| 2 | 0.329% / 1.0027; 0.576% / 0.9931 | 0.454% / 0.9975; 0.898% / 0.9827 | 0.706% / 0.9873; 1.552% / 0.9620 | 1.027% / 0.9749; 2.389% / 0.9369 | 1.356% / 0.9627; 3.263% / 0.9127 | 2.055% / 0.9393; 5.244% / 0.8695 |
| 3 | 1.716% / 0.9903; 1.340% / 1.0229 | 2.575% / 0.9806; 1.953% / 1.0299 | 4.223% / 0.9621; 3.137% / 1.0423 | 5.627% / 0.9404; 4.312% / 1.0550 | 5.142% / 1.5388; 4.766% / 1.0647 | 3.184% / 1.6315; 5.648% / 1.0772 |

(N=3 values at J≥1.0 are affected by band merging/shift; the key conclusion is that N=3 crosses the 5% shift threshold around J≈0.6–0.75 mm while N=2 only reaches 5% at J≈1.5 mm.) Minimum viable generation for desktop FDM: **N=2** (minimum feature 15 mm vs 3.9 mm; 7 vs 15 layers; both stop bands below 6.28 kHz plane-wave cutoff; ±0.2 mm gives <0.7% shift and >98.8% depth preserved).

## 5. OpenSCAD parametric model (N=2, 30 cm stepped tube)

File: `experiments/berggren_n2_acoustic_tube.scad`. It is a single hollow, straight-through stepped tube built by `rotate_extrude()` of the exact wall cross-section polygon; the bore and outer surface step together so wall thickness stays constant.

Parameters (all in mm): `wall_thickness=2.0`, `narrow_radius=8.0` (H, ID 16), `wide_radius=16.0` (L, ID 32), `total_length_mm=300.0`, `lengths_mm=[60,15,25,50,30,20,100]`, `inner_radii_mm=[8,16,8,16,8,16,8]`, `show_cutaway=false` (`true` gives a 180° half tube), `$fn=96`. The file asserts 7 layers, matching radius list, total length 300 mm, positive wall, and radius ratio 2 (area ratio 4), and echoes all derived dimensions.

Key dimensions: inner bore diameter 16 mm in the four H sections, 32 mm in the three L sections; outer diameter 20 mm in H, 36 mm in L; wall 2 mm; total length 300 mm; steps at axial positions 60, 75, 100, 150, 180, 200 mm. Suggested commands when OpenSCAD is installed:
```
openscad -o berggren_n2_acoustic_tube.stl experiments/berggren_n2_acoustic_tube.scad
openscad -o berggren_n2_cutaway.stl -D 'show_cutaway=true' experiments/berggren_n2_acoustic_tube.scad
```
(In this container `openscad` is not installed, so the `.scad` was not rendered to STL; syntax was checked by construction and the profile polygon was verified to be a simple 28-vertex closed loop.)

## 6. 2D open-cavity probe (H5B)

**Construction.** Unit square cavity `[0,1]²` with rigid (Neumann) walls; the escape aperture is on `y=1` over `x∈(1/3,1/2)` (exactly the deleted B interval, width 1/6) opening into a PML chimney `[1/3,1/2]×[1,1+d]`. Cell-centred finite-volume discretization on `N×N` cells (`h=1/N`, N multiple of 6 so the aperture is exactly `N/6` cells): 5-point stiffness `K` (positive `−Δ`), mass `M=diag(s_y)`, complex stretching `s_y=1+iσ((y−1)/d)²` in the chimney, Dirichlet at the far chimney end, natural zero-flux Neumann on all rigid walls. Generalized eigenproblem `K u = k² M u`; resonances have `Re k>0`, `Im k<0`, decay rate `γ=−Im k`, quality factor `Q=Re k/(2γ)`.

**Numerical validation.** Closed Neumann square (N=36): first 6 nonzero FD `k²` = `[9.8633, 9.8633, 19.7267, 39.3783, 39.3783, 49.2416]` vs exact `π²(m²+n²)` = `[9.8696, 9.8696, 19.7392, 39.4784, 39.4784, 49.3480]`; max relative error `0.00254`, as expected for cell-centred FV at h=1/36. Convergence of the open cavity: N=36 (dN=18, σ=6, 1404 unknowns) vs N=48 (dN=24, σ=8, 2496 unknowns) gives 19 matched resonances with max relative `|Δk|/|k| = 2.28e-3`; PML variation at fixed N=36 `(dN,σ)=(18,6)→(24,8)` gives 19 matched with max relative difference `1.34e-4`. All 19 N=48 candidates matched N=36 within 2%.

**Converged resonance table (N=48 values; all `Re k<14`):**

| # | Re k | γ=−Im k | Q=Re k/(2γ) | nearest closed π√(m²+n²) [(m,n)] | Re k rel. diff N36 vs N48 |
|---:|---:|---:|---:|---|---:|
| 1 | 3.15160 | 0.000042 | 37798.64 | 3.14159 [(0,1)] | 3.010e-4 |
| 2 | 3.19015 | 0.168662 | 9.46 | 3.14159 [(0,1)] | 1.996e-4 |
| 3 | 4.46548 | 0.020244 | 110.29 | 4.44288 [(1,1)] | 2.966e-4 |
| 4 | 6.28232 | 0.000032 | 98600.30 | 6.28319 [(0,2)] | 5.874e-4 |
| 5 | 6.44235 | 0.161953 | 19.89 | 6.28319 [(0,2)] | 6.077e-4 |
| 6 | 7.03569 | 0.000293 | 11992.41 | 7.02481 [(1,2)] | 5.805e-4 |
| 7 | 7.12193 | 0.262787 | 13.55 | 7.02481 [(1,2)] | 2.080e-4 |
| 8 | 9.02772 | 0.104856 | 43.05 | 8.88577 [(2,2)] | 7.363e-4 |
| 9 | 9.42091 | 0.000191 | 24644.23 | 9.42478 [(0,3)] | 1.308e-3 |
| 10 | 9.56921 | 0.194320 | 24.62 | 9.42478 [(0,3)] | 1.160e-3 |
| 11 | 9.92043 | 0.000013 | 369976.29 | 9.93459 [(1,3)] | 1.143e-3 |
| 12 | 9.99540 | 0.193536 | 25.82 | 9.93459 [(1,3)] | 9.215e-4 |
| 13 | 11.33941 | 0.000146 | 38899.05 | 11.32717 [(2,3)] | 1.149e-3 |
| 14 | 11.51758 | 0.300055 | 19.19 | 11.32717 [(2,3)] | 8.717e-4 |
| 15 | 12.54998 | 0.000304 | 20641.97 | 12.56637 [(0,4)] | 2.275e-3 |
| 16 | 12.65013 | 0.116476 | 54.30 | 12.56637 [(0,4)] | 2.261e-3 |
| 17 | 12.94031 | 0.008170 | 791.98 | 12.95312 [(1,4)] | 2.161e-3 |
| 18 | 12.99700 | 0.064143 | 101.31 | 12.95312 [(1,4)] | 2.146e-3 |
| 19 | 13.40022 | 0.116403 | 57.56 | 13.32865 [(3,3)] | 1.191e-3 |

**Decay-rate distribution and gap test.** Sorted γ: `0.00001 0.00003 0.00004 0.00015 0.00019 0.00029 0.00030 0.00817 0.02024 0.06414 0.10486 0.11640 0.11648 0.16195 0.16866 0.19354 0.19432 0.26279 0.30006`. There are 19 converged resonances (one per closed-cavity mode up to `k<14`, with the expected symmetry-breaking degeneracy splitting, e.g. (1,0) → 3.1516/3.1902, (2,0) → 6.2823/6.4424). Consecutive gaps: max = `0.06847` between 0.19432 and 0.26279; next largest 0.04548, 0.04390, 0.04071, 0.03727. For `Δ_AB = 0.28093411` (Round 26 finite-window gap for `{A,B}*`/`{B,C}*`), nearest lower γ is 0.26279, nearest upper is 0.30006, distance to nearest = 0.01815, containing gap width only 0.03727. For `Δ_AC = 0.45666`, the nearest resolved γ is 0.30006 (distance 0.15660). Thus **no decay-rate gap of size ~0.28 or ~0.46 appears**; the gap statistics are smooth and small compared with these targets. (If one includes unconverged high-|Im k| PML-continuum states, spurious large gaps appear, but those states fail N=36/48 convergence and are discarded.)

**Time-domain energy decay.** Same FV grid (N=36, σ=0 in the cavity, sponge damping `σ(y)=8·((y−1)/0.5)²` in the chimney, `dt=0.008`, 2500 steps). Initial Gaussian `exp(−((x−0.35)²+(y−0.35)²)/(2·0.07²))`. Energy `E=½‖u_t‖²+½ uᵀK₀u`:
`t=2,4,...,20`: `E=1835.84, 1606.76, 1445.23, 1221.58, 1122.54, 1031.79, 961.90, 958.89, 875.68, 850.00`.
Log-linear fit over `t∈[2,20]`: rate `0.04252`, implied `γ_eff=0.02126`. Energy decreases monotonically (as required for a passive cavity) and the effective rate sits inside the resonance γ distribution (0.0003–0.30), but a single exponential is not exact because the initial Gaussian is a multi-mode mixture including very weakly coupled quasi-bound modes (γ ~ 1e-4–1e-2). This is a genuine time-domain energy cross-check of the frequency-domain pole calculation.

**Interpretation and caveat.** The open-cavity model is a legitimate, converged 2D wave scattering calculation with the aperture at the deleted B interval, but the mapping from the Möbius IFS to this cavity is a modeling probe, not a theorem. Round 28 already concluded there is no rigorous Pollicott–Ruelle-to-cavity correspondence; our result confirms the absence of a stable 0.28 spectral gap in this natural realization. A different cavity shape, aperture impedance, or a quantum-map model could give different decay-rate spacings; the present computation does not support the claimed correspondence.

## 7. Falsification and caveats

| hypothesis/claim | outcome |
|---|---|
| N=2 fractions equal directive and sum 1 | **confirmed exact** |
| Area ratio 4 requires r_L=2 r_H; r_H=8 mm, r_L=16 mm | **confirmed** (`A_L/A_H=4.0`, `Z_L/Z_H=0.25`) |
| Lossless TMM energy conservation `|R+T−1|<1e-12` | **passed** (`1.78e-15` N=2, `1.51e-14` N=3) |
| Lossy TMM passivity `R+T≤1` | **passed** (`max(R+T−1)=−7.11e-3` N=2, `−7.14e-3` N=3) |
| Lossy attenuation ≥85% of lossless in stop bands | **passed** (100% of grid points; depths increase 0.29–0.36 dB) |
| High-Q needles damped by losses | **confirmed** (Q drops 17.6% at 3414 Hz N=2, 33.9% at 4479 Hz N=3, 84.8% at 6933 Hz N=3; last is above plane-wave cutoff) |
| ±0.2 mm jitter shifts stop-band center >5% | **falsified (not observed)**; max 1.256% (N=3), max 0.686% (N=2) in 200 runs; worst correlated corner 2.264% (N=3) |
| ±0.2 mm jitter destroys >30% stop-band depth | **falsified (not observed)**; min preserved 0.9085 (N=3), 0.9876 (N=2); worst correlated corner 0.9542 |
| Minimum viable FDM generation | **N=2** (15 mm min layer vs 3.9 mm for N=3; N=3 crosses 5% shift near J≈0.6–0.75 mm, N=2 near J≈1.5 mm) |
| 2D open-cavity decay rates show a gap matching `Δ_AB≈0.281` or `Δ_AC≈0.457` | **not supported**; max resolved gap 0.06847, nearest distance 0.01815 to 0.281 |

Caveats: (i) The acoustic model is 1D plane-wave TMM with complex wavenumber only (real `Z_j=ρc/A_j`), no radiation impedance, no step evanescent-mode mixing, no wall compliance; plane-wave validity for the 32 mm-wide section breaks above `f_c=6.28 kHz`. (ii) Diameter jitter is modeled as ±0.2 mm on diameter (radius ±0.1 mm); radius/wall roughness, ovality, seams, and surface roughness are not modeled. (iii) The 2D probe's PML-continuum eigenvalues are discarded by N=36/48 convergence; low-k non-converged roots were rejected. (iv) No physical experiment was performed; all tolerance conclusions are model predictions for desktop FDM.

## 8. Reproduction and artifacts

```
cd ~/newmath
time python3 experiments/round29_acoustic_lossy_2d.py > experiments/output_round29_acoustic_lossy_2d.txt
```
Deterministic (fixed seed `20261231`); runtime ~204 s; writes only stdout. OpenSCAD:
```
openscad -o berggren_n2_acoustic_tube.stl experiments/berggren_n2_acoustic_tube.scad
```
Artifacts:
- `experiments/round29_acoustic_lossy_2d.py` — all acoustic, MC, 2D FD/PML, time-domain code.
- `experiments/output_round29_acoustic_lossy_2d.txt` — 252 lines, all numerical tables and PASS/FAIL audits.
- `experiments/berggren_n2_acoustic_tube.scad` — parametric 30 cm N=2 stepped tube (r=8/16 mm, wall 2 mm).
- `round29/track5-acoustic-2d.md` — this report.

Checklist against Track 5 directive: [x] Kirchhoff–Helmholtz α with r∈{8,16} mm and exact area ratio 4; [x] exact N=2 fractions and N=3 from IFS; [x] lossless vs lossy stop-band dB and needle Q damping; [x] 200-run ±0.2 mm MC with center shift/depth loss and all three thresholds evaluated; [x] passive bound and lossless `|R+T−1|<1e-12`; [x] OpenSCAD parametric N=2 stepped tube; [x] genuine 2D open-cavity FD resonance/decay-rate experiment with honest no-correspondence finding; [x] `~/lean` untouched.
