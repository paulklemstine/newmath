# Round 29 Track 4 — Bit-exact uint24 Turyn/Golay Λ24 codec, Hessian-weighted quantization, hybrid shell-2/3 codebook

**Date:** 2026-12-31 (Round 29, Track 4, Application 2 Phase 2).
**Script:** `../experiments/round29_llm_turyn_hessian.py`
**Output:** `../experiments/output_round29_llm_turyn_hessian.txt` (exit 0, 246 lines, 263.25 s wall clock on 16-thread CPU, 31 GB RAM).
**Environment:** Python 3.12.3, numpy 2.5.2, numba 0.68.0, numba threads = 16. Seeds: data 20261231, balance 2804, codec 2904.
**Scope:** exact combinatorial codec + synthetic Hadamard-rotated Gaussian quantization with explicit Hessians. No real LLM accuracy/perplexity claim is made. `~/lean` was never touched; all new files are under `~/newmath`.

## 0. Verdict in one box

1. **H4A: PASS (exhaustive stronger than requested).** A deterministic memory-light rank/unrank codec over the four Golay-coordinate shell-3 classes gives an exact bijection `[0, 16773120) <-> Leech shell 3`. Exhaustive check over **all 16,773,120 indices** had **0 index mismatches and 0 norm²≠48 failures** (2.850 s). The required **50,000 random shell-3 vectors passed 50,000/50,000** in both directions (`encode->decode` and `decode->encode`), with all indices in range.
2. **Codec size:** 85,900 bytes (83.89 KB) of tables, **4,686× smaller** than the 402.55 MB int8 coordinate codebook (1.610 GB float32). Latency (1M vectors, 16 threads): decode 0.0538 µs/vec = 18,587,834 vec/s; encode 0.0799 µs/vec = 12,523,413 vec/s. Single-thread (200k vectors): decode 0.2559 µs/vec = 3,908,191 vec/s; encode 0.2597 µs/vec = 3,850,072 vec/s.
3. **H4B negative (falsified) — hybrid shell-2+3 radial tier adds < 0.1 dB.** Unweighted (Q=I, N=20,000): pure shell-3 d=24 blocks **5.6645 dB**, hybrid **5.6694 dB**, gain **+0.0049 dB**. Across all five Hessian settings the hybrid gain is **+0.0018 to +0.0047 dB**, all far below +0.1 dB. The explicit radial bit costs 25/24 = 1.041667 bpw (vs 1.000000 bpw pure); entropy coding needs 24.016456 bits/block = 1.000686 bpw. Even the ideal codebook-size-only bound is only `10 log10(16969680/16773120) = 0.050598 dB`.
4. **Hessian-weighted results are real for the vector quantizers but nuanced.** Model A `Q = H24 diag(h) H24^T` always has `diag(Q)=1.000000` (the RHT flattens the diagonal); anisotropy lives off-diagonal (`max|offdiag|` 0.2551/0.5504/0.9156 for α=0.5/1/2). Under the extreme Model A α=2, exact weighted Leech shell-3 reaches **13.3836 dB** vs E8 2-bit **12.9374 dB** (+0.4463 dB Leech) and scalar 1-bit opt **6.1831 dB**; under Model B (diagonal Hessian after RHT) at α=2 E8 leads: **13.1936 vs 12.5996 dB** (+0.5940 dB E8). E8 has higher unweighted SQNR (10.4365 vs 5.6645 dB) because E8 is a 2-bit fixed-rate codebook while Leech here is a 1.000-bpw shape code with an oracle projection gain.
5. **2-bit baselines:** unweighted E8 2-bit **10.4365 dB**, D4 2-bit **9.8826 dB**, scalar Lloyd–Max **9.3074 dB** (+0.2890 dB if given a Q-optimal oracle block scale = 9.5964 dB). E8 beats scalar Lloyd–Max by **+1.1291 dB** and D4 by **+0.5539 dB** in the unweighted control, consistent with Round 28.

## 1. H4A — exact shell-3 codec via Golay cosets

### 1.1 Golay code and shell decomposition
Extended binary Golay [24,12,8] is generated deterministically from cyclic `g(x)=0xAE3` plus overall parity. Verified:
- Size 4096, weight enumerator `{0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}`;
- self-dual: `G G^T = 0 mod 2` over all 4096×4096 codeword pairs = **True**.

Standard Conway–Sloane coordinates `a` with `Λ = a/√8`, so shell 3 is `‖a‖² = 48`. The shell-3 classes are exactly those used in Round 28 Application 2:

| class | coordinate shape | count |
|---|---|---:|
| A | one ±4, eight ±2 on a Golay octad (odd # minus on octad), 15 zeros | 3,108,864 |
| B | twelve ±2 on a Golay dodecad (even # minus), 12 zeros | 5,275,648 |
| C | one ±5, 23 ±1; sign vector is a Golay codeword | 98,304 |
| D | three ±3, 21 ±1; sign vector = Golay codeword × weight-3 triple | 8,290,304 |
| **total** | | **16,773,120** |

`16,773,120 = 2^24 − 4096 = 4096·(2^12−1)`; 24-bit fill is `0.9997558594` (99.975586%), 4096 spare code words (1/4096).

**Turyn/Lepowsky–Meurman context.** The mathematically corrected E8³ construction (Round 28 Application 2) is the polarized lattice
`Λ(M,N) = {(m+x1, m+x2, m+x3) : m ∈ M, xi ∈ N, x1+x2+x3 ∈ 2E8}`
with `M+N = E8`, `M ∩ N = 2E8`, and `(M,Q/2),(N,Q/2)` even unimodular. Mod 2 this is the Turyn/Golay mechanism. The codec in this script uses the equivalent standard Conway–Sloane Golay-coset coordinates directly; an explicit coordinate isometry from the polarized E8³ model to standard coordinates was **not** re-derived here (noted in the output). The Golay code and all four shell-3 classes are checked exactly.

### 1.2 Codec construction and memory
Index order is exactly:
- Class A (offset 0): `(((octad_rank·16 + pos4_rank)·2 + sign4)·128 + sign8)`, where octad rank is among the 759 weight-8 codewords ordered by 12-bit message `m = (c>>11)&0xFFF`, `pos4_rank` is the ±4 position among the 16-coordinate complement sorted ascending, `sign4 ∈ {0,1}`, and the 7 free sign bits on the octad determine the 8th by odd parity.
- Class B (offset 3,108,864): `dodecad_rank·2048 + sign12`, with 11 free sign bits and even parity.
- Class C (offset 8,384,512): `m·24 + j`, message `m` of the Golay sign vector and the ±5 position `j`.
- Class D (offset 8,482,816): `m·2024 + triple_rank`, where `m` is the Golay codeword obtained after flipping the sign at the three |3| positions, and the triple is in lexicographic order of C(24,3)=2024 triples.

Tables: 4096 `uint32` Golay words (16,384 B), 759 octad messages + 2576 dodecad messages (3,036 + 10,304 B), 4096-entry rank maps (8,192 B ×2), 2024 triples (`int16`, 12,144 B), and a 24³ triple-rank LUT (`int16`, 27,648 B) = **85,900 bytes = 83.89 KB**. No 16.77M-entry table is stored. Decode/encode are O(24) bit/support operations.

### 1.3 Verification and latency

| check | result | exact numbers |
|---|---|---|
| Golay weight enumerator | PASS | `{0:1, 8:759, 12:2576, 16:759, 24:1}` |
| Golay self-duality | PASS | `G G^T = 0 mod 2` over all 4096×4096 pairs = True |
| Exhaustive all-index bijection | PASS | 16,773,120 indices; index mismatches=0; norm²≠48=0; 2.850 s |
| Exhaustive class counts | PASS | A=3,108,864; B=5,275,648; C=98,304; D=8,290,304; sum=16,773,120 |
| 50,000 random shell-3 vectors | PASS | encode→decode 50,000/50,000; decode→encode 50,000/50,000; idx in range 50,000/50,000 |
| 50k roundtrip timing | measured | encode 10.16 ms; decode 17.99 ms |
| Codec tables | measured | 85,900 B = 83.89 KB; 4,686× smaller than 402.55 MB int8 coordinates |
| Latency, 1M vectors, 16 threads | measured | decode 0.0538 µs/vec = 18,587,834 vec/s; encode 0.0799 µs/vec = 12,523,413 vec/s |
| Latency, 200k vectors, 1 thread | measured | decode 0.2559 µs/vec = 3,908,191 vec/s; encode 0.2597 µs/vec = 3,850,072 vec/s |

Cross-check in H4B: structured Golay decoder vs half-codebook scan (one vector per ± pair) on 128 blocks had max relative score difference **2.726e-07** (float32 BLAS rounding only).

The codec decodes any index in `[0, 16773120)` without reading a vector table: it extracts the class from the offset, decodes the Golay message `m = (c>>11)&0xFFF`, edits signs/supports, and returns 24 `int8` coordinates. Encode classifies by absolute magnitudes (`4/2` → A, `2` → B, `5` → C, `3` → D), computes the support codeword, and ranks it by the small LUT. Invalid indices `>= 16773120` are outside the bijection (4096 spare 24-bit codes).

## 2. H4B — Hessian-weighted quantization setup

Synthetic data: `N_MAIN = 20,000` weight blocks `w ~ N(0,I_24)` (seed 20261231), RHT `x = (w·s) H24^T` with per-block Rademacher signs `s` and normalized Paley H24 (`H H^T = I` asserted to <1e-12), inverse `w = (x H24)·s`. Mean `‖w‖² = 24.0085`, mean `‖x‖² = 24.0085`, RHT inverse max error 2.66e-15. `N_WEIGHTED = 1024` blocks for exact Hessian-weighted Leech scans (each scan reads 8,386,560 half-codebook points in BLAS chunks).

Hessian models (both normalized to `mean(h)=1`, so `tr(Q)=24`):
- **Model A (channel Hessian before RHT):** `H_orig = diag(h_1..h_24)`, `h_i = i^(-α)/mean`; after RHT `Q = H24 diag(h) H24^T`. This is the exact expected layer-output metric `E‖WX−ŴX‖_F² / E‖WX‖_F²` for independent input channels with variances `h_i`. It has `diag(Q)=1.000000` exactly for every α (verified), so post-RHT diagonal weighting sees zero signal.
- **Model B (literal diagonal Hessian after RHT):** `Q = diag(h)`. This is the only way to have a heavy-tailed diagonal in the quantization frame; it corresponds to correlated original activations with covariance `H24^T diag(h) H24`.

Settings: Model A α ∈ {0.5, 1.0, 2.0}; Model B α ∈ {1.0, 2.0}; α=0 control is Q=I.

| setting | h_max/h_min | diag(Q) min / max | eig(Q) min / max | max\|offdiag(Q)\| | E8 scale | D4 scale |
|---|---:|---:|---:|---:|---:|---:|
| Q=I (α=0) | 1.00 | 1.000000 / 1.000000 | 1.0000 / 1.0000 | 0.0000 | 0.9750 | 1.1500 |
| Model A, α=0.5 | 4.90 | 1.000000 / 1.000000 | 0.5805 / 2.8438 | 0.2551 | 0.9500 | 1.1500 |
| Model A, α=1.0 | 24.00 | 1.000000 / 1.000000 | 0.2648 / 6.3560 | 0.5504 | 0.9500 | 1.0900 |
| Model A, α=2.0 | 576.00 | 1.000000 / 1.000000 | 0.0260 / 14.9614 | 0.9156 | 0.8500 | 1.0900 |
| Model B, α=1.0 | 24.00 | 0.264833 / 6.356003 | 0.2648 / 6.3560 | 0.0000 | 0.9750 | 1.1500 |
| Model B, α=2.0 | 576.00 | 0.025975 / 14.961442 | 0.0260 / 14.9614 | 0.0000 | 0.9250 | 1.1800 |

The parameters `h_i = i^(-α) / mean_j(j^(-α))` have `sum_i h_i = 24.0000` in every case. Model A eigenvalues equal `h_i` because `Q = H24 diag(h) H24^T` is orthogonally similar to `diag(h)`; the diagonal is exactly 1 because H24 entries have squared magnitude 1/24. Model B is already diagonal, so `diag(Q)=eig(Q)=h`.

**Schemes and exact metrics.** All quantization uses exact search (no ANN):
- `scalar1_fixed`: sign(x)·√(2/π), 1.000 bpw; `scalar1_opt`: sign(x) with optimal per-block gain under Q (oracle gain, 1.000 bpw index); `scalar1_fp16`: optimal gain rounded to FP16 (1.666667 bpw).
- `scalar2_lm`: Gaussian 2-bit Lloyd–Max levels ±0.4527800399, ±1.5104176082 (2.000 bpw); `scalar2_Qscale`: plus Q-optimal block gain; `scalar2_fp16scale`: FP16 gain (2.666667 bpw total).
- `D4_2bit`: 256-point D4* codebook (shells 0..4 + balanced shell 5, global scale optimized per Q), 2.000 bpw.
- `E8_2bit`: 65,536-point E8 codebook (shells 0..5 = 56,881 + 8,655 balanced shell-6 points, seed 2804), global scale optimized per Q, 2.000 bpw. This is the Round 28/QuIP#-style E8 codebook.
- `Leech3_pure`: exact NN over shell 3 with projection gain `α* = (y·c)/(c^T Q c)`, `y=Qx`. Index-only 1.000000 bpw; with 16-bit FP16 gain 1.666667 bpw.
- `Leech_hybrid23`: exact NN over shell 2 ∪ shell 3 (196,560 + 16,773,120 = 16,969,680 directions; directions disjoint because ‖a‖ ratio √(48/32)=√(3/2) is irrational for nonzero integer vectors). Index: 25 bits/block = 1.041667 bpw with an explicit radial bit, or `log2(16969680)=24.016456` bits/block = 1.000686 bpw entropy-coded; +16-bit gain = 1.708333 or 1.667352 bpw.

Metrics reported: unweighted Frobenius SQNR (`SQNR_F`), Hessian-weighted SQNR (`SQNR_H = 10 log10(Σ x^T Q x / Σ (x−x̂)^T Q (x−x̂))`), exact expected proxy error `proxy_H = 1/10^(SQNR_H/10)`, Monte Carlo check `proxy_emp` using 1024 tokens/block drawn as `η ~ N(0,Q)` (unbiased for `(Δx·η)²`), mean block cosine, and wall-clock encode/decode µs per 24D block.

## 3. Unweighted control (α=0, Q=I, N=20,000)

Structured Leech NN took **112.156 µs/block**, shell-2 half-codebook search **226.22 µs/block**, codec decode **2.132 µs/block** at N=20,000. Optimal global scales: E8 s=0.9750, D4 s=1.1500.

| scheme | bpw index | bpw + FP16 gain | SQNR_F = SQNR_H (dB) | proxy_H | cos | enc µs/blk | dec µs/blk | shell2% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| scalar1_fixed | 1.0000 | 1.0000 | 4.3913 | 0.363807 | 0.80586 | 0.073 | 0.093 | — |
| scalar1_opt | 1.0000 | 1.0000 | 4.5775 | 0.348534 | 0.80586 | 1.629 | 0.144 | — |
| scalar1_fp16 | 1.0000 | 1.6667 | 4.5775 | 0.348534 | 0.80586 | 1.607 | 0.071 | — |
| scalar2_lm | 2.0000 | 2.0000 | 9.3074 | 0.117290 | 0.94284 | 0.099 | 0.169 | — |
| scalar2_Qscale | 2.0000 | 2.0000 | 9.5964 | 0.109739 | 0.94284 | 1.633 | 0.167 | — |
| scalar2_fp16scale | 2.0000 | 2.6667 | 9.5964 | 0.109739 | 0.94284 | 4.197 | 0.188 | — |
| D4_2bit | 2.0000 | 2.0000 | 9.8826 | 0.102740 | 0.94980 | 6.853 | 0.610 | — |
| E8_2bit | 2.0000 | 2.0000 | 10.4365 | 0.090438 | 0.95626 | 204.859 | 0.587 | — |
| Leech3_pure | 1.0000 | 1.6667 | 5.6645 | 0.271365 | 0.85346 | 112.156 | 2.132 | — |
| Leech_hybrid23 | 1.0417 | 1.7083 | 5.6694 | 0.271058 | 0.85365 | 338.371 | 2.300 | 1.000% |

Key unweighted gains printed by the script: Leech hybrid − pure = **+0.0049 dB**; pure − scalar1_opt = **+1.0869 dB**; pure − scalar1_fixed = **+1.2732 dB**; E8 − scalar2_lm = **+1.1291 dB**; E8 − D4 = **+0.5539 dB**; E8 − Leech3_pure = **+4.7720 dB**. Derived: E8 − scalar2_Qscale = 10.4365−9.5964 = **+0.8401 dB**; E8 − D4 = 10.4365−9.8826 = +0.5539 dB; Leech pure − scalar1_opt matches Round 28's +1.08 dB (Round 28: Leech 5.664 dB, scalar 4.582 dB).

## 4. Hessian-weighted results (N=1024, exact weighted NN)

Consolidated table; every SQNR is Hessian-weighted `SQNR_H` (dB) under the named Q. Full per-scheme rows with proxy/cosine/encoder timings are in `experiments/output_round29_llm_turyn_hessian.txt` lines 96–239.

| setting | Leech pure | Leech hybrid | hybrid−pure | s1 fixed | s1 opt | s2 LM | s2 Qscale | D4 | E8 | E8−Leech | E8−s2 LM | shell2% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Q=I, N=20,000 | 5.6645 | 5.6694 | +0.0049 | 4.3913 | 4.5775 | 9.3074 | 9.5964 | 9.8826 | 10.4365 | +4.7720 | +1.1291 | 1.000% |
| A α=0.5, N=1024 | 6.0908 | 6.0947 | +0.0039 | 4.4218 | 4.6604 | 9.3203 | 9.6604 | 9.9365 | 10.5464 | +4.4555 | +1.2261 | 1.074% |
| A α=1.0, N=1024 | 7.5421 | 7.5464 | +0.0043 | 4.4338 | 4.9080 | 9.3058 | 9.8589 | 10.1750 | 11.0945 | +3.5524 | +1.7887 | 1.270% |
| A α=2.0, N=1024 | 13.3836 | 13.3854 | +0.0018 | 4.4538 | 6.1831 | 9.2758 | 11.0010 | 11.8238 | 12.9374 | −0.4463 | +3.6616 | 0.586% |
| B α=1.0, N=1024 | 7.4769 | 7.4816 | +0.0047 | 4.3918 | 4.9102 | 9.2874 | 9.9892 | 10.1959 | 11.0756 | +3.5986 | +1.7882 | 1.172% |
| B α=2.0, N=1024 | 12.5996 | 12.6017 | +0.0021 | 4.3779 | 6.7331 | 9.2401 | 11.7369 | 11.4226 | 13.1936 | +0.5940 | +3.9535 | 0.684% |

Exact Hessian-weighted proxy errors (`proxy_H = ‖ΔX_rot‖_Q²/‖X_rot‖_Q²`, expected over activations; lower is better):

| setting | scalar1_opt | scalar2_lm | D4 | E8 | Leech pure | Leech hybrid |
|---|---:|---:|---:|---:|---:|---:|
| Q=I, N=20,000 | 0.348534 | 0.117290 | 0.102740 | 0.090438 | 0.271365 | 0.271058 |
| A α=0.5, N=1024 | 0.341949 | 0.116942 | 0.101472 | 0.088179 | 0.245989 | 0.245769 |
| A α=1.0, N=1024 | 0.323001 | 0.117334 | 0.096051 | 0.077724 | 0.176114 | 0.175939 |
| A α=2.0, N=1024 | 0.240817 | 0.118146 | 0.065708 | 0.050847 | 0.045882 | 0.045863 |
| B α=1.0, N=1024 | 0.322832 | 0.117831 | 0.095589 | 0.078062 | 0.178774 | 0.178581 |
| B α=2.0, N=1024 | 0.212173 | 0.119122 | 0.072067 | 0.047933 | 0.054959 | 0.054932 |

Per-setting scan/latency and exact proxy checks:
- Model A α=0.5: weighted Leech scan **38.242 s = 37,345.8 µs/block = 26.78 blocks/s**; 11/1024 (1.0742%) shell-2; E8 expected proxy 0.088179 vs MC (1024 tokens) 0.088192.
- Model A α=1.0: scan **40.534 s = 39,583.8 µs/block = 25.26 blocks/s**; 13/1024 (1.2695%) shell-2; expected 0.077724 vs MC 0.078183.
- Model A α=2.0: scan **47.908 s = 46,785.5 µs/block = 21.37 blocks/s**; 6/1024 (0.5859%) shell-2; expected 0.050847 vs MC 0.051517.
- Model B α=1.0: scan **30.738 s = 30,017.5 µs/block = 33.31 blocks/s**; 12/1024 (1.1719%) shell-2; expected 0.078062 vs MC 0.078327.
- Model B α=2.0: scan **48.528 s = 47,390.8 µs/block = 21.10 blocks/s**; 7/1024 (0.6836%) shell-2; expected 0.047933 vs MC 0.048492.
- Global scales re-optimized per Q: E8 s = 0.9500/0.9500/0.8500/0.9750/0.9250 and D4 s = 1.1500/1.0900/1.0900/1.1500/1.1800 for A0.5/A1/A2/B1/B2.
- Proxy MC and exact expected proxy agree within the 1024-token MC error (≤ ~2%, dominated by shared-token variance).

### Hessian interpretation
- **Model A diagonal flattening is exact:** for every α, `diag(Q)=1.000000` after a normalized Hadamard rotation, while `max|offdiag|` grows 0.2551 → 0.5504 → 0.9156. A scheme that only uses diagonal Hessian weights after RHT is equivalent to uniform weighting in Model A. This is why Model A and Model B give different stories.
- **Weighted Leech is strongly Hessian-adaptive:** at Model A α=2, Leech weighted SQNR rises to 13.3836 dB (proxy 0.045882) while its unweighted SQNR falls to 3.1298 dB (cosine 0.73061). It spends its 24-bit shape budget on high-importance directions. E8 reaches 12.9374 dB (proxy 0.050847), so Leech leads by 0.4463 dB under this extreme dense metric despite E8's +4.77 dB unweighted advantage.
- **Model B favors E8 at α=2:** E8 13.1936 dB vs Leech 12.5996 dB (+0.5940 dB E8). Model B's diagonal metric can be exploited per coordinate by the E8/D4 weighted-NN searches; Leech has only one global block gain and its shell directions are optimized for isotropic coverage. Treat the codebook ordering as metric-dependent; do not claim a universal winner.
- **Scalar Hessian-aware gain helps:** `scalar1_opt` beats `scalar1_fixed` by +0.2386 dB (Model A α=.5), +0.4742 dB (A α=1), +1.7293 dB (A α=2), +0.5184 dB (B α=1), +2.3552 dB (B α=2). The Q-optimal gain is still far below vector quantization.
- **2-bit ordering is stable:** E8 > D4 > scalar2_LM in every setting; E8 beats scalar2_LM by +1.1291 to +3.9535 dB. If scalar2 gets a Q-optimal oracle block scale, E8 still leads by +0.8401 dB (Q=I), +0.8860 (A0.5), +1.2356 (A1), +1.9364 (A2), +1.0864 (B1), +1.4567 (B2).

## 5. Falsification verdict and why hybrid shell-2/3 fails

**Criterion:** if hybrid shell-2+3 radial tier adds < 0.1 dB over pure shell-3 gain-shape quantization (per-block FP16 scale absorbs radial variance), report negative cleanly.

**Result: FALSIFIED for the hybrid hypothesis.** All exact results:
- Q=I (N=20,000): +0.0049 dB (5.6645 → 5.6694 dB).
- Model A α=0.5: +0.0039 dB; α=1.0: +0.0043 dB; α=2.0: +0.0018 dB.
- Model B α=1.0: +0.0047 dB; α=2.0: +0.0021 dB.
- Shell-2 is selected in only 1.000% of unweighted blocks and 0.586%–1.270% of weighted blocks (essentially its 1.158% share of the union), so it is not a systematically preferred direction set.
- Cost: an explicit radial bit adds 1/24 = 0.041667 bpw (1.000000 → 1.041667) and buys at most +0.0049 dB; even entropy coding at log2(16969680)=24.016456 bits/block (1.000686 bpw) is not justified by <0.005 dB. With FP16 gain the totals are 1.666667 bpw (pure) vs 1.708333 bpw (hybrid, radial bit) or 1.667352 bpw (entropy-coded).

| codec variant | index bits/block | index bpw | + FP16 gain bpw | measured gain over pure (dB) |
|---|---:|---:|---:|---:|
| pure shell-3 | 24 (24-bit code, 4096 spare) | 1.000000 | 1.666667 | reference |
| hybrid shell-2+3, explicit radial bit | 25 | 1.041667 | 1.708333 | +0.0018 to +0.0049 |
| hybrid shell-2+3, entropy-coded | 24.016456 | 1.000686 | 1.667352 | +0.0018 to +0.0049 |
| hybrid shell-2+3, ideal size bound | log2(16,969,680) | 1.000686 | — | ≤ +0.050598 (bound) |

**Explanation (impossibility mechanism).** In gain-shape quantization, the encoder minimizes `‖x − α c‖_Q²` over both `α ≥ 0` and direction `c`. The optimal `α = (x^T Q c)/(c^T Q c)` absorbs the norm difference between shell 2 (`‖c‖²=32`) and shell 3 (`‖c‖²=48`) exactly. After normalization, both shells are just direction sets on S²³ with 196,560 and 16,773,120 points respectively (disjoint because the radius ratio √(3/2) is irrational for nonzero integer vectors). The union has only `1 + 196560/16773120 = +1.171875%` more directions; even an ideal uniform codebook of that size improves 10·log10(1.01171875) = **0.050598 dB**, below the +0.1 dB threshold before any finite-sample/geometry loss. The measured 0.0018–0.0049 dB is below that ideal bound. If the radial tier were used without a per-block gain (fixed scale codebook), shell 2 would instead change amplitude resolution, but the directive's hypothesis explicitly assumes per-block FP16 gain, which removes the radial information. Thus the hybrid shell-2+3 codebook is a pure loss at equal bit budget.

## 6. Caveats, limitations, and reproducibility

1. **Synthetic Gaussian blocks only.** Results test codebook geometry and Hessian adaptation on i.i.d. Gaussian weights with a normalized Paley H24; they are not LLM perplexity/accuracy. The optional real Qwen2.5-0.5B slice was **not run** in this script; the local cache `/home/raver1975/f3cache/qwen25-05b` exists and Round 28's loader was reviewed, but no real-model claim is made. Round 28's real 64×896 slice gave the same qualitative ordering (Leech 1.667 bpw ≈ +1.07 dB over scalar 1-bit FP16, below +1.5 dB).
2. **Gain accounting.** Leech pure/hybrid rows use an oracle continuous projection gain at 1.000/1.0417 bpw and an FP16 gain variant at +16/24 bpw. Scalar1_opt uses the same oracle-gain convention; scalar1_fp16 uses a 16-bit gain. Fixed scalar1 and the 2-bit E8/D4/scalar codebooks have no per-block gain. E8/D4 global scales were re-optimized per Q on 256 validation blocks; they remain a single global scale, not a per-block gain.
3. **Block-structured Hessian weighting.** Scalar, D4 (4D) and E8 (8D) selections use the marginal `Q_sub` of each sub-block; cross-sub-block Hessian terms are included in the exact error evaluation but not in codebook selection. Leech uses the full 24×24 Q. This accounts for part of the Model A α=2 Leech-versus-E8 reversal; E8's fixed global scale also limits its heavy-tail adaptation. The hybrid-vs-pure comparison is unaffected because both Leech variants use identical full-Q search.
4. **Sample sizes.** `N_MAIN=20,000` for the unweighted control; `N_WEIGHTED=1024` for each exact Hessian-weighted Leech scan (runtime 30–49 s per setting). The MC proxy uses 1024 shared tokens per block and matches exact expected proxy within sampling error; it is a check, not the source of the exact SQNR.
5. **Latency is wall-clock on a shared 16-thread CPU.** Encode/decode times vary with contention (e.g., scalar/weighted small-N entries can fluctuate). The stable facts are the codec throughput (0.0538/0.0799 µs/vec at 1M vectors, 16 threads), Leech structured NN (112.156 µs/block), shell-2 search (226.22 µs/block), E8 weighted NN (~205–787 µs/block), and exact weighted Leech scans (21–33 blocks/s). The Leech weighted `dec_us` in the small-N tables is dominated by Numba thread-launch overhead; codec decode on 1M vectors is 0.0538 µs/vec.
6. **Codec/Turyn scope.** The codec is a Golay-coset rank/unrank in standard Leech coordinates, mathematically equivalent to the Turyn/Lepowsky–Meurman model; an explicit coordinate isometry from the polarized E8³ parametrization was not re-derived. Exhaustive verification covers all 16,773,120 indices and all four class counts equal the theta-series coefficient. No hardware LUT claim is made; the 24-bit index is a compact combinatorial address, decoded in ~0.05 µs/vec with 16 threads.
7. **Output map:** `[1]` Golay/shell counts (lines 9–17), `[2]` H4A codec (19–30), `[3]` codebooks (32–38), `[4]` H4B setup/bit accounting (40–54), `[5]` unweighted control table (56–86), `[6]` Hessian-weighted tables and falsification checks (88–239), `[7]` final falsification summary (241–244).
8. **Reproduce:**
```bash
cd ~/newmath
python3 experiments/round29_llm_turyn_hessian.py \
  > experiments/output_round29_llm_turyn_hessian.txt
```
Runtime 263.25 s on this 16-thread CPU; all outputs in `experiments/output_round29_llm_turyn_hessian.txt`. `~/lean` was read-only and untouched.
