# Round 28 Application 3 — Berggren fractal Λ_AC photonic, acoustic, and 2D-cavity claims

**Date:** 2026-12-31. **Script:** `../experiments/round28_application3_devices.py` (~41 s). **Output:**
`../experiments/output_round28_application3_devices.txt` (exit 0). **Inputs read:** `round28/directive.md`,
`round27/investigation2-bgs.md`, `round24/depth-branches.md`, `round25/transfer-subtree-audit.md`. `~/newmath`
only; `~/lean` was never modified.
## 0. Verdict box

1. **Geometry exact; N=2 fractions confirmed.** For Λ_AC from `g_C(u)=u/(1+2u)`, `g_A(u)=1/(2-u)`,
   `g_B(u)=1/(2+u)`, generation N=2 has endpoints `0,1/5,1/4,1/3,1/2,3/5,2/3,1` and ordered alternating layers
   `H:1/5, L:1/20, H:1/12, L:1/6, H:1/10, L:1/15, H:1/3`. Generation N has `2^N` H bands, `2^N-1` L gaps,
   `2^{N+1}-1` layers. Deleted N=2 gaps are `C(B)=[1/5,1/4]`, `B=[1/3,1/2]`, `A(B)=[3/5,2/3]`; Branch-B is
   always the single layer `[1/3,1/2]` of length `1/6` (0-based index `2^{N-1}-1`).
2. **Asymmetry/chirp true.** Parabolic endpoints `g_C'(0)=1`, `g_A'(1)=1` give polynomial outer H bands: left
   `1/(2N+1)` (1/3,1/5,1/7 for N=1..3), right `1/(N+1)` (1/2,1/3,1/4), asymmetric by ~2; N=2 layer list is
   genuinely non-geometric/chirped.
3. **δ_AC = `0.8289509287±2e-9`, not 0.703.** Round-25 window `[0.80,0.86]`; Lean proves only the weak upper
   bound `δ_AC≤49/50`. Any `k^{0.703}` or physical-cavity `k^{δ}` claim is numerically/dimensionally wrong (Sec.
   4).
4. **TMM exact:** worst `|R+T−1| = 1.87e-14` over all tested stacks N=1..5. All spectra below use this lossless
   1D normal-incidence model.
5. **No robust Λ_AC advantage** over symmetric Cantor/periodic at matched length/layer count: coverage is
   mixed/worse (N=2 optical cov01 0.0092 vs Cantor 0.1366 vs periodic-QW 0.2085; acoustic N=3 0.1751 vs
   0.3397/0.5692). Passband variance is similar (~0.02–0.03). Λ_AC does have asymmetric reflection phase (RMS
   1.28–1.41 rad optical, 1.37–1.72 rad acoustic; controls 0) and needles (optical Q up to 291 at N=5; Cantor
   N=3 Q 912).
6. **30 cm N=2 acoustic prototype: dimensions exact, “blocks low hum and high whine” falsified as stated.**
   Lengths `6.0,1.5,2.5,5.0,3.0,2.0,10.0 cm` (`HLHLHLH`). Stopbands ≈2.28–3.00 and 3.75–4.91 kHz; 60 Hz T=0.971
   (−0.1 dB), 200 Hz T=0.771 (−1.1 dB), so low hum passes. High whine only partially blocked (2–6 kHz mean
   T=0.058, 87% below 0.1, 47% below 0.01) with transparent needle 3.414 kHz T=0.984, Q≈51, and 5–6 kHz partial.
7. **2D cavity / Pollicott–Ruelle / lasing application unsupported.** {A,C} is a symbolic/Möbius parabolic
   system coding Pythagorean triples, not a wave billiard; no Helmholtz/Maxwell operator or quantum-classical
   correspondence is constructed. Gap→single-mode-lasing is speculative.
8. **Branch-B switch contrast strong only in ideal lossless binary model:** acoustic N=2 max `|ΔT|=0.990` at
   x=4.286 (T .0097→1.000); optical N=2 `|ΔT|=0.969` at x=1.018 (T .030→.999). Ideal on/off fraction
   (`T1>0.5,T0<0.01`) only 0–1.25%; realistic GST is lossy with smaller Δn.
## 1. Geometry audit (exact rational arithmetic)

`g_C'(u)=(1+2u)^-2`, `g_A'(u)=(2-u)^-2`; `g_C([0,1])=[0,1/3]`, `g_A([0,1])=[1/2,1]`, deleted gap
`[1/3,1/2]=g_B([0,1])`; cylinders disjoint.

| N | H bands / L gaps / layers | endpoints (exact) | H fill | min layer |
|---:|---|---|---:|---:|
| 0 | 1 / 0 / 1 | `0, 1` | 1 | 1 |
| 1 | 2 / 1 / 3 | `0, 1/3, 1/2, 1` | 5/6=.8333 | 1/6 |
| 2 | 4 / 3 / 7 | `0,1/5,1/4,1/3,1/2,3/5,2/3,1` | 43/60=.7167 | 1/20 |
| 3 | 8 / 7 / 15 | `0,1/7,1/6,1/5,1/4,3/11,2/7,1/3,1/2,5/9,4/7,3/5,2/3,5/7,3/4,1` | 311/495=.6283 | 1/77 |
| 4 | 16 / 15 / 31 | — | .5584 | .003509 |
| 5 | 32 / 31 / 63 | — | .5014 | .000938 |

**N=2 layer table (verified exactly; 30 cm lengths match the claim):**

| # | interval | material | fraction | 30 cm |
|---:|---|---|---:|---:|
| 1 | `[0,1/5]` | H (CC) | 1/5 | 6.0 cm |
| 2 | `[1/5,1/4]` | L (C(B)) | 1/20 | 1.5 cm |
| 3 | `[1/4,1/3]` | H (CA) | 1/12 | 2.5 cm |
| 4 | `[1/3,1/2]` | L (B) | 1/6 | 5.0 cm |
| 5 | `[1/2,3/5]` | H (AC) | 1/10 | 3.0 cm |
| 6 | `[3/5,2/3]` | L (A(B)) | 1/15 | 2.0 cm |
| 7 | `[2/3,1]` | H (AA) | 1/3 | 10.0 cm |

Convention: **H = IFS attractor bands, L = deleted gaps**. Optical H=Si `n_H=3.48`, L=SiO2 `n_L=1.45`; acoustic
H=narrow high-impedance duct (`Z_H/Z_L=A_L/A_H=4`). Swapping H↔L changes N=2 strongly: max `|ΔT|`=0.989 optical,
0.761 acoustic over x∈[0.1,5]. Symmetric Cantor N=2 endpoints `0,1/9,2/9,1/3,2/3,7/9,8/9,1`, layers
`[1/9,1/9,1/9,1/3,1/9,1/9,1/9]`; H fill `(2/3)^N` (4/9 at N=2), unlike Λ_AC's slow decay.
## 2. Exact 2×2 TMM benchmark

`M_j=[[cos δ_j, -iζ_j sinδ_j],[-iζ_j^-1 sinδ_j, cosδ_j]]`; optical `ζ_j=1/n_j`, `δ_j=2π n_j d_j/λ0`, `ζ0=1` (air
both sides); acoustic `ζ_j=Z_j/Z_H`, `δ_j=2π d_j f/c`, `ζ0=1` (matched H-area leads, `Z_H=1`, `Z_L=.25`). For
`M=[[A,B],[C,D]]`: `T=|2/(A+B+C+D)|²`, `r_L=(A+B−C−D)/den`, `r_R=(−A+B−C+D)/den` (det=1). Normalized `x=L/λ0`
(optical) or `x=fL/c` (acoustic); grid `x∈[0.1,5]`, 120001 points.

**Optical (Si/SiO2), `x∈[0.1,5]`:**

| N | stack | cov(T<.01) | cov(T<.5) | Var(pass T≥.5) | best stop-needle Q (x,T) |
|---:|---|---:|---:|---:|---|
| 2 | Λ_AC | .0092 | .7815 | .0211 | none |
| 2 | Cantor | .1366 | .6045 | .0224 | none |
| 2 | Periodic-QW | .2085 | .4032 | .0272 | none |
| 3 | Λ_AC | .2211 | .8668 | .0232 | 75.9 (2.965,.413) |
| 3 | Cantor | .2949 | .5611 | .0207 | 911.6 (2.122,.9997) |
| 3 | Periodic-QW | .2230 | .3892 | .0270 | none |
| 4 | Λ_AC | .2580 | .8583 | .0229 | 229.6 (4.612,.719) |
| 4 | Cantor | .1314 | .4701 | .0190 | 169.9 (2.233,1.000) |
| 4 | Periodic-QW | .4151 | .5640 | .0272 | none |
| 5 | Λ_AC | .2183 | .8526 | .0225 | 291.3 (4.806,.492) |
| 5 | Cantor | .0355 | .3913 | .0200 | none |
| 5 | Periodic-QW | .0000 | .1475 | .0271 | none |

Periodic-equal (matched M,L) cov01 N=2..5: .144,.310,.275,.026. Periodic-QW matched M,L has
`x_Q=(N_H/n_H+N_L/n_L)/4` = .805,1.739,3.543,7.643 for N=2..5; at N=5 its fundamental lies above x=5 (real
consequence of matching both total length and layer count). Λ_AC reflection-phase RMS `arg r_L−arg r_R` =
1.28,1.29,1.41,1.39 rad (N=2..5); controls exactly 0.

**Acoustic (impedance ratio 4), `x∈[0.1,5]`:**

| N | stack | cov(T<.01) | cov(T<.5) | Var(pass T≥.5) | best stop-needle Q (x,T) |
|---:|---|---:|---:|---:|---|
| 2 | Λ_AC | .3371 | .7403 | .0205 | 50.5 (2.986,.984) |
| 2 | Cantor | .1865 | .6553 | .0309 | none |
| 2 | Periodic-QW | .3081 | .5227 | .0220 | none |
| 3 | Λ_AC | .1751 | .7557 | .0222 | 80.0 (4.750,.028) |
| 3 | Cantor | .3397 | .7688 | .0255 | 665.3 (4.646,1.000) |
| 3 | Periodic-QW | .5692 | .6609 | .0218 | none |
| 4 | Λ_AC | .0787 | .7308 | .0224 | none |
| 4 | Cantor | .1151 | .5633 | .0200 | none |
| 4 | Periodic-QW | .0898 | .2718 | .0224 | none |
| 5 | Λ_AC | .0760 | .6931 | .0194 | none |
| 5 | Cantor | .0000 | .5220 | .0272 | none |
| 5 | Periodic-QW | .0000 | .0000 | .0197 | none |

On 30 cm / 200–6000 Hz acoustic band, N=2 Λ_AC cov01=.326, cov05=.764, Varpass=.0211, needle Q=50.5 (x=2.986);
Cantor cov01=.180, Varpass=.0301; periodic-QW cov01=.347, Varpass=.0226. Passband ripple (T≥.9) ≈.39–.46 dB p-p
for all. Needle definition: local max `T>.01` with `T<.01` on both sides within `±.4` in x; Q is FWHM
`x_peak/Δx`. Verdict: **no consistent Λ_AC coverage/ripple advantage**.

**Telecom alignment (1310/1550 nm).** N=2 periodic-QW matched L=1 has `x_Q=.804598`; choosing `L=1.2471 µm` puts
its stopband at 1550 nm. Same L: Λ_AC T(1310,1550)=(.364,.0729); Cantor (.0797,.0124); periodic-QW
(.00616,.00173): periodic wins both. Tuning L so N=2 Λ_AC best blocks both gives `L=4.165 µm`: Λ_AC
(.0098,.0133), same-L Cantor (.988,.858), periodic-QW (.777,.782). N=3 best L=3.305 µm: Λ_AC (1.29e-3,.0228),
Cantor (4.67e-4,.0112), periodic-QW (.447,6.3e-5). N=4 best L=4.255 µm: Λ_AC (.0196,5.64e-4), Cantor
(.0345,.664), periodic-QW (3.3e-11,3.89e-4). Double-notch telecom filters are possible but not uniquely superior
and need thick stacks (L=3–4.3 µm, ~10–14 half-waves).
## 3. Acoustic N=2 prototype (30 cm, 3D-printable)

**Specs.** 7 square-duct segments `HLHLHLH`, lengths `[6.0,1.5,2.5,5.0,3.0,2.0,10.0] cm` (sum 30.0). Inner
square sides 10 mm (H, `A_H=1.0 cm²`, `Z_H/Z_L=4`) and 20 mm (L, `A_L=4.0 cm²`), 2 mm walls; one body or 7
socketed modules (resin/PLA), ±0.2 mm tolerance, smooth/airtight. First transverse square-duct cutoff
`c/(2×.02)=8.58 kHz > 6 kHz`, so 1D plane waves valid over 200–6000 Hz; steps mix evanescent modes. Model
assumes matched narrow-duct (`A_H`) anechoic leads; free-air radiation adds end corrections.

**Lossless TMM (c=343 m/s).** Stop bands `T<.01`: **2276.8–3004.7 Hz** (width 728 Hz, min T=6.1e-3) and
**3746.4–4906.9 Hz** (width 1161 Hz, min T=2.9e-3). T at 60 Hz .971, 100 .924, 200 .771, 500 .544, 1 kHz .953,
1.5 kHz .507, 2 kHz .026, 2.5 kHz .0067, 3 kHz .0099, 4 kHz .0040, 5 kHz .0167, 6 kHz .077. Band means: 20–200
Hz .849; 200–500 .618; 500–2000 .569; 2000–6000 .058 (47.2% T<.01, 87.0% T<.1); 6000–8000 .248 (0% T<.01).
Needle 3414.4 Hz T=.984 Q≈50.5; peaks 5336 Hz (T=.433,Q≈32), 6327 (.905,Q≈35), 7477 (.973,Q≈41).

**“Low hum/high whine” verdict.** Low hum 50–300 Hz essentially passes (60 Hz −0.1 dB; 200–300 Hz −1.1 to −1.9
dB): **low-hum claim falsified**. High whine 2–6 kHz is mostly attenuated but has transparent 3.41 kHz needle
and partial 5–6 kHz: **high-whine claim only partially true**. Scaling to put first stopband at 100 Hz needs
`L≈30 cm×(2277/100)≈6.8 m`; 30 cm subwavelength stack cannot address hum without another mechanism.

**Caveats/measurement.** Lossless TMM neglects viscothermal boundary layers (δ≈0.22 mm at 100 Hz, .069 mm at 1
kHz, .028 mm at 6 kHz; Kirchhoff estimate ≲1–2 dB over 30 cm for 5–10 mm half-widths, damping high-Q peaks),
radiation impedance, wall compliance, step evanescent mixing. Measure log-chirp/log-sweep 50–8000 Hz in a duct
of the same end cross-section with anechoic termination, two-microphone transfer function (ASTM E2611/ISO
10534-2) for T,R, straight-tube reference for insertion loss, 3 tolerance samples; verify plane-wave cutoff with
10 vs 20 mm reference ducts.
## 4. 2D open chaotic cavity, fractal Weyl law, and Ruelle discussion

**δ correction:** use `δ_AC=.8289509287±2e-9`; `0.703` is obsolete/wrong. Round-25 bracket `[.80,.86]`; Lean
only `δ_AC≤49/50`; no closed form.

**Fractal Weyl law dimensions.** For a physical 2D open chaotic cavity (scattering resonances, `Im k>−C`, `Re
k≤k`), standard conjecture is `N(k)~k^α`, `α=(D+1)/2=(d+2)/2`, where D is trapped-set dimension in the 3D energy
shell and `d=D−1` is repeller dimension in the 2D Poincaré section (Lu–Sridhar–Zworski; Wiersig–Main). Closed 2D
cavity: D=3,d=2,α=2. Thus physical-cavity `N(k)~k^{δ_AC}` is **not** the law:

| assumed realization of Λ_AC | SOS repeller dim d | predicted α |
|---|---:|---:|
| Λ_AC is full 2D SOS repeller | .82895 | `1+δ/2 = 1.41448` |
| conformal horseshoe, stable & unstable each δ | 1.65790 | `1+δ = 1.82895` |
| abstract 2D quantum map on torus (`N~ℏ^-1`) | 2δ in phase space | `δ = .82895` |
| closed 2D Weyl control | 2 | 2 |

Only the quantum-map row gives `k^δ`-type scaling; it is a toy 2-torus map, not a 2D electromagnetic/acoustic
cavity. Real cavity α≥≈1.41, typically 1.83; 0.703 is wrong in every interpretation. Partial reflection/Fresnel
weights make the repeller multifractal (Wiersig: 1.84 predicted vs 1.96–2.02 measured until Fresnel weights
included), further weakening any single-δ claim.

**Pollicott–Ruelle vs our IFS.** The Round-26/27 operator `(L_s f)(u)=Σ|F_a'(u)|^s f(F_a u)` is a classical
weighted composition operator on `[0,1]`, with parabolic neutral endpoints (`F'=1` at 0,1), non-compact
spectrum, parabolic tail obstruction at Re s=1/2. Its determinant is a dynamical Ruelle object for the symbolic
Möbius coding of Pythagorean triples, not a Maxwell/Helmholtz scattering determinant. No construction identifies
its zeros with 2D cavity resonances. A real application needs at minimum: (i) an explicit 2D open
billiard/microcavity (or 2D area-preserving open map) whose Markov partition expanding map is conjugate to the
IFS inverse branches or to the Round-28 induced uniformly hyperbolic block map; (ii) uniform hyperbolicity (no
neutral parabolic orbits, or controlled induced tails); (iii) a semiclassical/fractal-Weyl theorem connecting
quantum scattering to the classical repeller; (iv) numerical Helmholtz/Maxwell resonance counting over large k
to test α. A Möbius IFS supplies none.

**Spectral gap → single-mode lasing.** Even with a real classical gap `δ_AC−σ_1>0`, lasing stability needs gain
saturation, mode competition, Henry α-factor, spontaneous emission, cavity Q/lifetimes, pump overlap; a
classical Ruelle gap is not a laser stability theorem. Speculative/untested.
## 5. Applications assessment

**Optical multi-band notch/comb.** Feasible as a passive multi-notch dielectric stack for N=2–3 (Si/SiO2 or
TiO2/SiO2): at L≈4.2 µm min layer 208 nm (N=2), 54 nm (N=3), fabricable by e-beam/ALD/ion-assisted deposition;
N=4 14.6 nm, N=5 3.9 nm push thickness control/roughness limits (scattering kills defect Q). Index dispersion
1310–1550 nm and absorption/interface loss not modeled. “Comb” is a misnomer: passive linear multi-notch/defect
needles, no nonlinearity/gain. Advantage over symmetric Cantor/periodic is **not established** (mixed/worse
coverage; better at N=4–5 only where matched periodic-QW fundamental leaves x≤5). Asymmetric reflection phase is
real (phase RMS 1.28–1.41 rad) and could serve phase-engineered filters, but intensity transmission is
reciprocal.

**Compact 3D-printed acoustic silencer.** 30 cm N=2 is easy to fabricate and has two genuine stopbands
(2.28–3.00, 3.75–4.91 kHz), but is a band-stop element, not low-hum silencer; 1.5 cm minimum segment, 4:1 area
ratio printable, plane-wave valid to 6 kHz. ±0.2 mm tolerance small; measure viscothermal/
radiation/step-mixing. For low hum use longer tube, Helmholtz/membrane resonators, or active control. As a
high-band silencer plausible, not superior to a simple 3-resonator or periodic stack in our normalized coverage
data.

**Branch-B GST / motorized valve switch.** Ideal lossless toggling of the single `[1/3,1/2]` layer creates large
local contrast and a B-defect needle (table). It is frequency-local, not broadband on/off: ideal
`T1>0.5,T0<0.01` fraction is 0% optical N=2, 1.25% acoustic N=2. Real GST at telecom is complex, absorbing, with
much smaller Δn than ideal 3.48↔1.45; electrodes/thermal/ cycling degrade contrast/Q (needs lossy complex-n
TMM). Acoustic motorized valve changing the 5 cm central segment area is mechanically feasible but adds
seals/actuators/flow noise; still narrow-band tunable.

| N | kind | max `|ΔT|` at x (T0→T1) | max ratio T1/T0 | B-defect Q |
|---:|---|---:|---:|---:|
| 2 | optical | 0.969 at 1.018 (.030→.999) | 71.9 | 147.0 |
| 2 | acoustic | 0.990 at 4.286 (.010→1.000) | 106 | 38.7 |
| 3 | optical | 0.936 at 4.909 (.0008→.936) | 1.18e3 | 385.9 |
| 3 | acoustic | 0.804 at 1.629 (.098→.902) | 256 | none |
| 4 | optical | 0.923 at 0.855 (.076→.998) | 881 | 477.5 |
| 4 | acoustic | 0.767 at 1.879 (.200→.967) | 128 | none |
## 6. Proved / numerical / speculative separation

**Proved/exact.** IFS intervals, disjointness, endpoints/layer fractions N=0..3; parabolic derivatives and
outer-band laws `1/(2N+1)`, `1/(N+1)`; N=2 30 cm lengths; lossless TMM algebraic identities (numerically
`|R+T−1|≤1.87e-14`); symmetry/asymmetry of controls.

**Numerical/computer-assisted.** δ_AC=.8289509287±2e-9 (Round 26/27), bracket [.80,.86] (Round 25); all TMM
coverage/ripple/Q/switch tables, telecom L optimizations, acoustic stopbands/resonances, defect Q. Lossless 1D
normal TMM; no fabrication/measurement data.

**Speculative/unsupported.** Λ_AC as rays in a 2D open chaotic cavity; Pollicott–Ruelle determinant = physical
scattering determinant; any real-cavity fractal Weyl exponent (certainly k^0.703); spectral gap → single-mode
lasing; GST performance without complex-index lossy model; broadband superiority over Cantor/periodic.
## 7. Falsification outcomes

| claim | outcome |
|---|---|
| N=2 fractions/endpoints & 30 cm lengths exact | **confirmed exact** |
| asymmetric chirp/reflection phase | **confirmed** (RMS 1.28–1.72 rad; controls 0) |
| δ_AC=0.703 or `N(k)~k^δ` for 2D cavity | **falsified/corrected**; δ=.82895; cavity α=1+δ/2 or 1+δ |
| Λ_AC broader multi-octave stop-band coverage than Cantor | **mixed/not generally true** (N=2 optical worse; acoustic N=3 worse) |
| Λ_AC beats periodic-QW at matched L,N | **mixed**; periodic wins N=2 optical/telecom; Λ_AC only where QW fundamental exits range |
| low passband ripple advantage | **not supported** (all Var .02–.03; ripple90 ~.4–.46 dB) |
| defect needles in B-gaps | **present** (Q 76–291 optical, 50–80 acoustic; Cantor can exceed) |
| 30 cm N=2 blocks low hum | **falsified** (60 Hz T=.971; 200–300 Hz .64–.77) |
| 30 cm N=2 blocks high whine | **partially only** (stopbands 2.28–3.00, 3.75–4.91 kHz; transparent 3.41 kHz needle) |
| Branch-B GST switch strong contrast | **true only in ideal lossless model**; narrow-band; realistic GST absorption untested |
| 2D lasing stability from spectral gap | **unsupported/speculative** |
## 8. Reproduce

```
cd ~/newmath/experiments
python3 round28_application3_devices.py > output_round28_application3_devices.txt
```

Requires only NumPy/Python stdlib; runtime ~41 s; writes nothing outside `~/newmath/experiments`; `~/lean`
read-only and untouched.
