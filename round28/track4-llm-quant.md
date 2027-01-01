# Round 28 — Track 4: 8D E8 (2-bit) and 24D Leech shell-3 (1-bit) lattice quantization benchmark

**Date:** 2026-12-31 (Round 28, Track 4).
**Script:** `../experiments/round28_llm_lattice_quant.py`
**Output:** `../experiments/output_round28_llm_lattice_quant.txt` (exit 0, ~113 s here, 149 lines).
**Scope:** controlled synthetic Gaussian weight blocks; exact structured Leech decoder cross-checked against exhaustive 16,773,120-vector search; no real LLM weights and no production latency claim. `~/lean` was never touched (read-only); all new files live under `~/newmath`.

## 0. Verdict in one box

1. **Baseline lattice facts (verified).** Leech shell-3 has exactly **16,773,120** vectors (Golay-coordinate decomposition
   E1/E2/O1/O2 = 5,275,648 + 3,108,864 + 8,290,304 + 98,304), all with `|a|^2=48`; fill of the 24-bit index is exactly
   `16773120/16777216 = 4095/4096 = 99.975586%` (99.976% rounded; 4096 unused codes = 1/4096). Theta check:
   `E4^3(q^3) - 720 tau(3) = 16,954,560 - 181,440 = 16,773,120`. E8 shell `n=3` is `240 sigma3(3) = 240(1+27) = 6720`
   (12.7142 bits, 1.5893 bpw in 8D — **not** 2.0 bpw); E8 shells 0..5 total 56,881 and 2.0 bpw requires 16 bits/8D = 65,536 slots.
   D4* (Hurwitz) shells `n=0..5` are `[1,24,24,96,24,144] = 24 sigma1^odd(n)`.
2. **Spherical design strengths (verified).** Literature and full-shell checks confirm: **all Leech shells are spherical
   11-designs** (Venkov; Pache 2005; our shell-3 full-shell Gegenbauer means for `l=2,4,6,8,10` are `<= 7.2e-10`, while
   `l=12` is 3.709, so shell-3 is an 11-design and not a 12-design). **All E8 shells are spherical 7-designs, not 8-designs**
   (shell means `l=2,4,6 ~1e-15`, `l=8` nonzero: shell1 `-4.5`, shell2 `0.75`, shell3 `-0.5`, shell6 `0.08333`).
   D4* shells are 5-designs (`l=2,4` vanish, `l=6` nonzero).
3. **Leech 1.0 bpw vs scalar 1-bit.** Leech shell-3 gives SQNR **5.664 dB** (cosine 0.8534) with optimal block gain,
   vs scalar 1-bit block-gain **4.582 dB** — only **+1.082 dB**. Norm-preserving gain comparison gives **+1.211 dB**;
   vs strict fixed-scale scalar sign (4.397 dB) it is **+1.267 dB**. **The >= +1.5 dB falsification criterion FAILS in all
   three fair conventions.** Honest negative: Leech gains modest MSE but much better directional uniformity.
4. **2.0 bpw (matched codebook bits).** Scalar 2-bit Lloyd-Max: 9.30 dB (d=4), 9.31 dB (d=8). D4*: naive 9.775 dB,
   stratified-balanced 9.869 dB. E8: naive 10.389 dB, stratified-balanced **10.446 dB**, W(D8)-orbit subset 10.406 dB,
   full shells 0..5 10.298 dB. E8 beats scalar by ~1.08–1.14 dB and D4 by ~0.4–0.6 dB.
5. **E8 `P8` truncation bias (nuanced failure).** In the transformed (codebook) domain, balanced selection reduces
   `|E[P8_E8]|` from 0.29786 to 0.28235 (**5.20%**, paired `z=+23.2`), which is statistically real but small; in original
   weight coordinates after inverse RHT it is 0.06808 vs 0.06759 (**0.72%**, `z=-0.46`, insignificant). Structural reason
   found below: **`W(E8)` is transitive on E8 shell 6 (one orbit of 60,480; no proper W(E8)-invariant 8,655-vector truncation
   exists), and `P8_E8` is constant on each E8 shell (shell-6 value `-1/6`)**. Therefore no subset of shell 6 can change
   per-vector `P8_E8`; balancing can only perturb shell-selection probabilities. The hypothesis of a large `P8_E8` bias
   reduction is **not supported**; generic zonal harmonics do see the lexicographic anisotropy and are reduced.
6. **Additional audit finding.** The polynomial quoted in the directive as `C_8^(3)(t)=1/2(3003t^8-5460t^6+3150t^4-588t^2+21)`
   is **not** the standard Gegenbauer `C_8^(3)`: its integral against the d=8 weight `(1-t^2)^(5/2)` is 1667.76, nonzero
   (not harmonic/orthogonal). Standard `C_8^(3)` ascending coefficients are `[15,0,-840,0,6720,0,-16128,0,11520]`.
   We used the exact Round-27 `P8(v)=sum_roots(r.v)^8 - 30||v||^8` and standard Gegenbauer zonal harmonics.

## 1. Bit-budget and experiment design

- **Synthetic weights:** `N=100,000` blocks `w ~ N(0,I_d)` for `d=4,8,24`; each block transformed by Randomized Hadamard
  Transform `x = (w * s) H_d^T`, with i.i.d. Rademacher signs `s` and orthogonal `H_d` (H4/H8 Sylvester, H24 Paley q=23);
  inverse `w_hat = (x_hat H_d) * s` verified to <= `3.1e-15` max roundtrip error. `H_d H_d^T=I` checked.
- **1.0 bpw shape budgets (24D):** scalar sign and Leech shell-3 both use 24 bits/block = 1.000 bpw. Leech uses
  16,773,120 of 16,777,216 indices (24-bit code); scalar uses 2^24 sign patterns. Gain-shape variants use the *same*
  continuous optimal block gain on both sides and do not bit-count it (scalar: mean `|x_i|`; Leech: `x·y` with `y` unit shell
  direction, or norm-preserving `||x||`); strict fixed-scale `sqrt(2/pi)` scalar sign (no gain side info) is also reported.
  If gain is quantized later it adds equal side-info bits per block to both gain-shape variants; this was not separately
  bit-allocated, so the conservative fair comparison is gain-shape vs gain-shape and the strict scalar is an additional check.
- **2.0 bpw budgets:** scalar Lloyd-Max = 2 bits/dim (`levels = ±0.4527800399, ±1.5104176082`); D4* = 8 bits/4D = 256
  points; E8 = 16 bits/8D = 65,536 slots (full 56,881 or W(D8) 64,497 padded; unused indices counted as 16 bits).
  D4* shells 0..4 = 169 plus 87 shell-5 points (256 total); E8 shells 0..5 = 56,881 plus 8,655 shell-6 points (65,536 total).
- **Global scale:** for each D4*/E8 finite codebook, a single global scale `s` was chosen on a separate 1,000-block
  validation Gaussian sample over `s in [0.70,1.30]` (25-point grid): D4 naive/bal/full `s=1.175/1.150/1.275`,
  E8 all `s=0.975` except full05 `s=1.000`. Scalar Lloyd-Max was not rescaled.
- **Exact decoders:** Leech shell-3 uses an exact structured decoder over the four Golay-coordinate types (all 4096
  codewords, per-codeword closed-form sign/top-3 minimisation). It was verified against exhaustive brute force over all
  16,773,120 vectors on 20 random blocks: max dot difference `2.38e-7`, identical maximizing vector in **20/20** cases.
  D4/E8 use exact nearest-neighbour search over the finite codebooks (NumPy/Numba; no approximate ANN).
  This is mathematically the same codebook as a Turyn E8^3/Golay shell-3 construction; a literal Turyn coset-ladder
  implementation was not needed for exactness and was not separately benchmarked.
- **Harmonic bias:** zonal harmonic `C_l^(d/2-1)(a·y_hat)` with standard Gegenbauer normalization, evaluated on unit
  outputs in transformed coordinates and original coordinates after inverse RHT, using coordinate axes plus random unit
  axes (`d=4`: 4+12 axes; `d=8`: 8+16; `d=24`: 24+16), reported as `max_axes |mean| / RMS(C_l)`. Sampling floor for
  max over ~24 axes at N=1e5 is ~`2.7/sqrt(N) ≈ 0.0085`; Leech shell-3 biases ~0.008 are at this noise floor.
  For E8 we also evaluate the exact Round-27 W(E8)-invariant `P8_E8` (`mean/RMS`).

## 2. Results — 1.0 bpw, 24D, N=100,000

| scheme | bits/block | SQNR (dB) | cosine | latency (us/blk) | zonal C4 trans / orig | zonal C8 trans / orig |
|---|---:|---:|---:|---:|---:|---:|
| Scalar1 fixed (no gain) | 24 | 4.397 | 0.80627 | 0.181 | 0.682 / 0.0421 | 0.899 / 0.0185 |
| Scalar1 block gain optimal | 24 (+cont. gain) | 4.582 | 0.80627 | 0.568 | 0.682 / 0.0421 | 0.899 / 0.0185 |
| Scalar1 block gain norm | 24 (+cont. gain) | 4.118 | 0.80627 | 0.607 | 0.682 / 0.0421 | 0.899 / 0.0185 |
| Leech shell-3 gain optimal | 24 | **5.664** | **0.85342** | 83.9 | 0.00806 / 0.00807 | 0.00822 / 0.00972 |
| Leech shell-3 gain norm | 24 | 5.330 | 0.85342 | 84.1 | 0.00806 / 0.00807 | 0.00822 / 0.00972 |

- The Leech decoder's mean shape cosine is 0.85342; mean max unit-sphere dot is 4.13544 (integer-coordinate scale).
- Leech trades ~0.1 dB for 5x–100x higher harmonic uniformity: transformed zonal bias drops from 0.68/0.90 (scalar) to
  ~0.008 (Leech), i.e. from massive hypercube anisotropy to the statistical noise floor of a spherical 11-design.
- Latency is wall-clock core quantization/decoder time on this 16-thread CPU (Numba parallel for Leech/E8/D4, vectorized
  NumPy for scalar), excluding RHT inverse and metric evaluation. The GTX 1060 was not used (available GPU memory was
  occupied by another process). Latencies vary with CPU contention; do not over-interpret the scalar/D4 sub-microsecond
  figures or take the finite-codebook Leech/E8 times as optimized production decoder speeds.

## 3. Results — 2.0 bpw, N=100,000

### 4D (D4* / Hurwitz; 256 points = 8 bits/block)

| scheme | SQNR (dB) | cosine | latency (us/blk) | zonal C4 trans / orig |
|---|---:|---:|---:|---:|
| Scalar 2-bit Lloyd-Max | 9.298 | 0.94490 | 0.370 | 0.1644 / 0.0779 |
| D4* naive lex shell-5 (87 pts) | 9.775 | 0.93473 | 0.600 | 0.0358 / 0.0249 |
| D4* balanced stratified shell-5 (29/58) | **9.869** | **0.93679** | 0.420 | 0.0254 / 0.0204 |
| D4* full shells 0..4 (169 pts, 8-bit padded) | 9.079 | 0.92215 | 0.252 | 0.0292 / 0.0307 |

D4* shell-5 has two coordinate-pattern groups (sizes 48 integer, 96 half-integer); naive lexicographic truncation
selects 36/51, while the balanced stratified selection selects 29/58. Balancing improves SQNR by +0.094 dB and reduces
zonal C4 anisotropy by ~29% (transformed) / ~18% (original). (The W-invariant quartic built from D4 roots is identically
zero: `sum_{r in D4} (r·x)^4 = 12||x||^4`, so a zonal C4, not a D4-invariant P4, is the meaningful degree-4 bias probe.)
Note D4* still beats scalar 2-bit by +0.48 to +0.57 dB, and naive/balanced are both legitimate 8-bit codebooks.

### 8D (E8; 16 bits/block = 65,536 slots)

| scheme | codebook pts | SQNR (dB) | cosine | latency (us/blk) | `P8_E8` trans mean / norm | `P8_E8` orig mean / norm | zonal C8 trans / orig |
|---|---:|---:|---:|---:|---|---|---|
| Scalar 2-bit Lloyd-Max | — | 9.305 | 0.94581 | 0.336 | — | — | 0.0465 / 0.0274 (C8) |
| E8 naive lex shell-6 | 65,536 | 10.389 | 0.95705 | 70.0 | +0.29786 / 0.1384 | -0.06808 / 0.0432 | 0.0337 / 0.0524 |
| E8 balanced stratified shell-6 | 65,536 | **10.446** | 0.95698 | 85.1 | +0.28235 / 0.1313 | -0.06759 / 0.0433 | 0.0301 / 0.0493 |
| E8 W(D8)-orbit subset | 64,497 | 10.406 | 0.95697 | 88.9 | +0.29260 / 0.1360 | -0.06945 / 0.0443 | 0.0388 / 0.0424 |
| E8 full shells 0..5 | 56,881 | 10.298 | 0.95537 | 54.3 | +0.33791 / 0.1467 | -0.08287 / 0.0501 | 0.0354 / 0.0564 |

- E8 shell-6 pattern groups have sizes `[448,4480,26880,21504,7168]`; naive lex selects
  `[84,280,3360,3491,1440]`, stratified balanced selects `[64,641,3847,3077,1026]`. There are only five W(D8) orbits
  (sizes above); the largest W(D8)-orbit subset fitting in 8,655 slots is 448+7168=7,616, hence 64,497 total (padded to
  16 bits). Full W(E8) shell-6 is a single 60,480-element orbit, so no proper W(E8)-invariant subset exists.
- E8 codebooks contain the zero code vector; 43/100,000 Gaussian blocks (56 for full05) quantize to exactly zero.
  Those are included normally in SQNR/cosine (cosine 0) and skipped only in angular harmonic means.
- Balanced shell-6 selection is +0.057 dB better than naive lexicographic in SQNR; E8 beats scalar 2-bit by ~1.08–1.14 dB
  and beats D4* by ~0.4–0.6 dB. Unused index capacity (56,881/64,497 vs 65,536) is counted at the full 16-bit budget,
  so the full05 and W(D8)-orbit rows are conservative.

## 4. Falsification audit and interpretation

### Criterion 1 — Leech shell-3 >= +1.5 dB over scalar 1-bit: **FAIL**
Measured gains: `+1.082 dB` (optimal block gain vs scalar optimal block gain, primary fair comparison),
`+1.211 dB` (norm-preserving vs norm-preserving), `+1.267 dB` (Leech optimal vs strict fixed scalar, no gain side info).
All are below +1.5 dB. The failure is not a bug: at 1.0 bpw in 24D the shell-3 codebook has 16.77M directions, whose
mean square cosine is `0.853^2 ≈ 0.728` (MSE fraction ~0.36 vs scalar sign ~0.63), giving ~1.1 dB. The spherical 11-design
property buys near-perfect low-degree angular uniformity (zonal bias ~0.008 vs 0.68/0.90 transformed scalar), not enough
MSE reduction to clear the 1.5 dB threshold. Recorded as exact negative.

### Criterion 2 — Weyl-balanced truncation reduces E8 `|E[P8]|`: **technical tiny reduction, meaningful hypothesis not supported**
- Exact Round-27 W(E8)-invariant `P8_E8`: transformed `|mean|` drops 0.297856 -> 0.282355 (**+5.20%**, paired
  `diff=+0.01550 ± 0.00067`, `z=+23.2`); original coordinates after inverse RHT: 0.068078 -> 0.067588
  (**+0.72%**, paired `z=-0.46`, statistically insignificant). W(D8)-orbit subset: 0.29260 (1.8% below naive).
  Full shells 0..5 (no shell-6 at all): 0.33791, **larger** than naive.
- **Structural obstruction:** `W(E8)` acts transitively on shell 6 (single orbit 60,480), and the W-invariant harmonic
  `P8_E8` is constant on every E8 shell (shell6 value `-1/6`; shell values 9, -1.5, 1, two values on shell4, 0.552,
  -1/6). Hence any subset of shell 6 has exactly the same `P8_E8` per vector; a lexicographic truncation cannot create
  a large `P8_E8` bias, and a "Weyl-balanced" truncation cannot remove a large one. The ~0.28 residual bias is intrinsic
  to E8 shells being 7-designs but not 8-designs (weighted theta series `theta_{E8,P8} = 34560 Delta`; shell values track
  Ramanujan tau(n): tau(1)=1, tau(2)=-24, tau(3)=252, tau(6)=-6048).
- Generic zonal harmonics (not W-invariant) do detect coercive lexicographic anisotropy: transformed C8 max/RMS is
  0.0337 (naive) -> 0.0301 (balanced) -> 0.0388 (W(D8)), while D4 C4 drops 0.0358 (naive) -> 0.0254 (balanced) -> 0.0292
  (full04). The lexicographic shell-6 subset is visibly anisotropic in coordinates (mean first coordinate ≈ -1.90 before
  quantization) but the Gaussian weight on the outer shell and the intrinsic W-invariant P8 dominate the P8 statistic.
- Therefore: strictly the balanced truncation does reduce `|E[P8_E8]|` in the transformed domain, so the literal
  "fails to reduce" wording is not triggered; however the reduction is only 0.7–5.2% and is not a meaningful
  bias cure. We record the exact numbers, the shell-transitivity obstruction, and flag the original hypothesis as
  misleading. Also flag the directive's erroneous `C_8^(3)` polynomial.

## 5. Limitations, caveats, and reproducibility

1. **Synthetic i.i.d. Gaussian only.** RHT applied to i.i.d. Gaussian leaves the block distribution `N(0,I)`, so this
   tests codebook geometry and RHT averaging, not real LLM weight correlations, outliers, or downstream task accuracy.
   No claim about perplexity/accuracy or real-model bit allocation is made.
2. **Gain accounting.** Primary 1bpw gain-shape numbers use continuous gain side information on both scalar and Leech
   variants; strict no-gain scalar is also reported and also fails the +1.5 dB threshold. Gain quantization (e.g. 4-bit
   log-gain) was not separately simulated; it would add equal `b_g/24` bpw to both gain-shape schemes. The 2bpw schemes
   are fixed-rate finite codebooks without adaptive block gain; global codebook scale was optimized on validation data.
3. **Decoder scope.** Leech decoder is an exact structured Golay-coordinate decoder for this shell-3 codebook, verified
   against exhaustive NN on 20 blocks (20/20 exact vectors); it is not an optimized Turyn E8^3 coset-ladder hardware
   decoder and its ~84 us/block time is a Python/Numba reference measurement. E8/D4 use exact exhaustive NN over finite
   codebooks (up to 65,536 points), not a Conway-Sloane full-lattice decoder; latency is implementation- and load-dependent.
4. **Truncation surrogate.** Because W(E8) is transitive on shell 6, "Weyl-balanced" is necessarily a surrogate:
   our primary balanced codebook is stratified by the five W(D8)/coordinate-pattern orbits with proportional sampling
   (fixed seed 2804), plus an exact W(D8)-orbit-union codebook (7,616 shell-6 points) and a full-W(E8)-invariant
   shells-0..5 codebook. No claim of full W(E8)-invariant 65,536-point codebook is made (impossible at this size).
5. **Harmonic measures.** `P8_E8` is the exact Round-27 W-invariant polynomial; zonal `C_l` is the standard normalized
   Gegenbauer test along coordinate+random axes. The directive's `C_8^(3)` polynomial is not harmonic as written and
   was not used; if it was intended as some other normalization, the qualitative shell-constant obstruction for any
   W-invariant degree-8 harmonic still holds.
6. **Literature anchors (checked 2026-12-31).** Venkov (1984) / Pache (2005): all Leech shells are spherical 11-designs
   (Pache: 11.5-designs); all E8 shells are spherical 7-designs, not 8-designs (weighted theta / tau(n); Bannai–Miezaki,
   Hirao–Nozaki–Tasaka); D4 shell design strengths and D4∪√2D4* 7-design results in Pache/Hirao et al. Leech theta
   `E4^3 - 720 Delta`, `r_Leech(n)` and `r_E8(n)=240 sigma3(n)` as in Round 26.
7. **Reproduce:**
```bash
cd ~/newmath
python3 experiments/round28_llm_lattice_quant.py > experiments/output_round28_llm_lattice_quant.txt
```
Runtime ~113 s on the 16-thread CPU here (including ~4 s W(E8) orbit BFS, ~8 s Leech decode, ~7 s exhaustive
cross-check, ~14 s of E8 NN/codebook runs; wall clock varies with contention). `~/lean` was read-only and untouched.
