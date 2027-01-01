# Round 28 Application 2 — E8 / Leech lattice vector quantization for LLMs: independent audit

**Date:** 2026-12-31. **Script:** `../experiments/round28_application2_llm_compression.py`.
**Output:** `../experiments/output_round28_application2_llm_compression.txt` (complete, exit 0, 55.5 s).
**Scope:** exact integer theta/character checks, Voronoi constant audit, Golay/Leech shell-3 enumeration,
Turyn correction, E8 decoder check, fair synthetic RHT-Gaussian benchmark, and a real Qwen2.5-0.5B
q-projection weight/activation slice check. All new files are under `~/newmath`; `~/lean` was untouched.
No LLM perplexity/accuracy claim is made.

## 0. Verdict in one box

1. **Lattice table (accepted, with qualification).** \(D_4\): \(G=13\sqrt2/240=0.0766032346\) (exact via direct
   24-cell Voronoi integration, integral \(13/15\), volume 2), gain \(0.3657\) dB. \(E_8\): \(G=929/12960=0.0716820988\)
   (Conway–Sloane exact), gain \(0.6541\) dB. Leech: old Conway–Sloane Monte Carlo \(0.065771\pm0.000074\)
   \(\Rightarrow1.0278\) dB; a cited 2026 exact rational value \(0.0657523839596\ldots\) gives \(1.0291\) dB (not
   re-derived here). \(G_\infty=1/(2\pi e)=0.0585498315\) gives \(1.5329\) dB over \(Z^d\). The quoted
   values/gains \(0.37,0.65,1.03\) dB are rounded high-rate lattice gains, **not** fixed-rate Gaussian SQNR gains.
2. **Shell sizes (exact integer verification).** \(\theta_{E_8}=E_4=1+240\sum\sigma_3(n)q^n\):
   \(r_{E_8}(1..6)=240,2160,6720,17520,30240,60480\); cumulative shells \(0..5=56{,}881\); leaving
   \(65{,}536-56{,}881=8{,}655\) slots for shell \(n=6\) (out of \(60{,}480\)). \(\theta_{\Lambda}=E_4^3-720\Delta\):
   \(r_\Lambda(2)=196{,}560\), \(r_\Lambda(3)=16{,}773{,}120\), and \(2^{24}-r_\Lambda(3)=4096=2^{12}\).
   Exact eta/\(\Delta\) coefficients match \((E_4^3-\theta_\Lambda)/720=\tau(n)\) for \(n\le10\).
3. **Spherical designs (true as stated).** Every E8 shell is a spherical 7-design (Venkov; modular form
   weights \(6,8,10\) have no cusp forms); degree 8 is weight 12 and \(\theta_{E_8,P_8}=34560\Delta\), so shell \(n\)
   is an 8-design iff \(\tau(n)=0\) (Lehmer open; \(\tau(1..10)\ne0\)). Every Leech shell is a spherical
   11-design (Venkov; extremal rank 24, minimum 4). Pache records the slightly stronger 7½/11½ labels.
4. **Bit-budget fairness (critical).** E8 at 2.0 bpw = 16 bits/8D genuinely indexes 65,536 bounded E8 vectors
   (full shells \(0..5\) + 8,655 shell-6 vectors), no side scale. Leech shell-3 at 24 bits/24D is a
   **shape/direction-only** 1.0 bpw code: all its points have norm \(\sqrt6\). Arbitrary weight blocks need a
   gain/scale; one FP16 gain adds \(16/24=0.667\) bpw (total 1.667 bpw). A fixed global scale keeps 1.0 bpw
   but loses ~0.26 dB; an oracle free block gain is not a real fixed-rate scheme.
5. **Turyn construction claim (false as written; corrected).** With full \(L=E_8\) and \(a,b,x\in E_8\),
   \(\{(a+x,b+x,a+b+x)\}\) has determinant \(\pm1\) and 720 roots (3E8), hence is \(E_8^3\) with theta \(E_4^3\),
   **not Leech**. Correct Lepowsky–Meurman/Turyn uses a polarization \(M,N\subset E_8\) with \(M+N=E_8\),
   \(M\cap N=2E_8\), \((M,Q/2),(N,Q/2)\) even unimodular, and \(x_1+x_2+x_3\in2E_8\). Golay [24,12,8]
   weights \(\{0:1,8:759,12:2576,16:759,24:1\}\) verified.
6. **Synthetic benchmark falsifies both headline claims.**
   - Leech shell-3 does **not** beat 1-bit scalar by \(+1.5\) dB at 1.0 bpw. Best case, even granting a free
     oracle projection gain (no gain bits), SQNR \(5.6654\pm0.0094\) dB vs scalar sign \(4.3928\) dB:
     **+1.27 dB < +1.5 dB**. Fair matched 1.667 bpw (FP16 gain on both): \(5.6654\) vs \(4.5767\) dB =
     **+1.09 dB**. Fixed global scale 1.0 bpw: \(5.0718\) vs \(4.3928\) = **+0.68 dB**.
   - E8 shell truncation cannot be “Weyl-orbit balanced” at full \(W(E_8)\): shell \(n=6\) is a **single**
     \(W(E_8)\) orbit of size 60,480 > 8,655. Naive lexicographic vs antipodal-random balanced truncation
     changes the codebook \(P_8\) mean by **zero** (both \(+0.129241\)); empirical output bias changes only from
     \(+0.33761\) to \(+0.32665\) (≈3%, not a meaningful/structural reduction; both far above input ≈0).
   - E8 at 2.0 bpw does work: \(10.39\) dB (naive) / \(10.43\) dB (balanced) vs scalar 2-bit Lloyd–Max
     \(9.29\) dB in Gaussian benchmark (≈+1.1 dB), and improves real Qwen slice SQNR by ≈+0.6 to +0.7 dB.
7. **Hardware decoder claim is speculative/unverified.** E8 Conway–Sloane decoder implemented and verified
   (agrees with exhaustive shells \(0..6\) on random test points). Full shell-3 Leech decoding via a 24-bit
   hardware LUT was not available/verified; exhaustive GPU search over 16.77M codewords took 25.6 s for
   20,000 blocks (~1.28 ms/block), and the int8 coordinate codebook is 402.6 MB (1.61 GB float32). Recent LLVQ
   software work (arXiv:2603.11021) proposes Golay-based indexing/angular search, not a proven LUT decoder.
## 1. Lattice constants (exact/known) and the dB table

Let \(V_L\) be the Voronoi cell, \(G(L)=\frac{1}{d\,v^{1+2/d}}\int_{V_L}\|x\|^2dx\). For a uniform source at
high rate, \(D\approx G(L)V^{2/d}\), so the gain of \(L\) over \(Z^d\) is \(10\log_{10}((1/12)/G(L))\).

| lattice | \(G(L)\) | source/status | gain vs \(Z^d\) (dB) | gain (bits/dim) |
|---|---:|---|---:|---:|
| \(Z^d\) | \(1/12=0.0833333333\) | exact | 0.0000 | 0.0000 |
| \(D_4\) | \(13\sqrt2/240=0.0766032346\) | exact; direct 24-cell integration | 0.3657 | 0.0607 |
| \(E_8\) | \(929/12960=0.0716820988\) | exact Conway–Sloane | 0.6541 | 0.1086 |
| Leech (old) | \(0.065771\pm0.000074\) | Conway–Sloane 1984 MC | 1.0278 | 0.1707 |
| Leech (2026 exact) | \(0.0657523839596\ldots\) | cited rational, not re-derived | 1.0291 | 0.1709 |
| \(G_\infty\) | \(1/(2\pi e)=0.0585498315\) | exact limit | 1.5329 | 0.2546 |

D4 was recomputed from the 24-cell vertices (volume \(2\), integral \(13/15\)), giving the closed form.
E8/Leech numbers are classical literature constants, not independently re-integrated in 8D/24D here.
The table values \(0.07660,0.07168,0.06577\) and gains \(0.37,0.65,1.03\) dB are accepted as **high-rate
normalized-second-moment gains**; using them directly as fixed-rate Gaussian SQNR gains is invalid
(actual codebook shaping/truncation loss differs by >0.4 dB in our test).
## 2. Exact theta series, shell counts and design theorem

Exact integer power series (all coefficients verified to \(q^{10}\)):
- \(E_4=1+240q+2160q^2+6720q^3+17520q^4+30240q^5+60480q^6+\cdots\).
- \(E_4^3=1+720q+179280q^2+16954560q^3+396974160q^4+4632858720q^5+34413301440q^6+\cdots\).
- \(\Delta=\eta^{24}=q-24q^2+252q^3-1472q^4+4830q^5-6048q^6-16744q^7+84480q^8-113643q^9-115920q^{10}+\cdots\).
- \(\theta_\Lambda=E_4^3-720\Delta=1+0q+196560q^2+16773120q^3+398034000q^4+4629381120q^5+34417656000q^6+\cdots\).
- \(r_{E_8}(n)=240\sigma_3(n)\), \(r_\Lambda(1)=0\). Exact checks: \(56881+8655=65536\),
  \(2^{24}-16773120=4096=2^{12}\), and the four shell-3 coordinate classes (below) sum to 16,773,120.

**Design proof structure (classical, not new).** For an even unimodular lattice \(L\) of rank \(n\) and a
homogeneous harmonic \(P\) of degree \(k>0\), \(\theta_{L,P}=\sum_{x\in L}P(x)q^{x\cdot x/2}\) is a cusp form
of weight \(n/2+k\). For \(E_8\), weights for \(k=2,4,6\) are \(6,8,10\), and \(S_6=S_8=S_{10}=0\); central
symmetry kills odd degrees, so every shell is a spherical 7-design. For \(k=8\), weight \(12\) has
\(S_{12}=\mathbb C\Delta\), hence \(\theta_{E_8,P_8}=34560\Delta\) and shell \(m\) is an 8-design iff
\(\tau(m)=0\) (Bannai–Miezaki/Lehmer equivalence). For Leech rank 24 and minimum 4, \(k=2,4,6,8,10\) gives
weights \(14,16,18,20,22\), all with cusp dimension \(\le1\); the minimum-4 condition removes the \(q\)
coefficient, so each weighted theta series vanishes, giving every shell the spherical 11-design property
(Venkov). The theorem covers **all** nonempty shells, not only the minimal shell; it does not give 12-designs
(generally open/tied to higher extremal modular forms).
## 3. Turyn / Golay / Leech shell-3 audit

**Golay code.** Extended binary Golay [24,12,8] from cyclic \(g(x)=0xAE3\) plus parity; weights exactly
\(1,759,2576,759,1\), all divisible by 4, self-dual: verified.

**Literal claimed formula.** For \(L=E_8\) and \(a,b,x\in L\), \((a,b,x)\mapsto(a+x,b+x,a+b+x)\)
has determinant \(\pm1\); with \(a=0,b=-r,x=r\) (\(r\) root) it yields \((r,0,0)\) and 720 roots total
(3×240), an even unimodular rank-24 lattice with root system \(3E_8\), hence \(E_8^3\) and
\(\theta=E_4^3\), **not** Leech. The formula misses the polarization/parity constraint.

**Correct Turyn/Lepowsky–Meurman form.** Take sublattices \(M,N\subset E_8\) forming a polarization:
\(M+N=E_8\), \(M\cap N=2E_8\), and \((M,Q/2)\), \((N,Q/2)\) even unimodular (so \(M,N\simeq\sqrt2E_8\), index 16
in \(E_8\)). Then
\[
\Lambda_{24}\cong\{(m+x_1,m+x_2,m+x_3):m\in M,\ x_i\in N,\ x_1+x_2+x_3\in2E_8\}
\]
(with the standard scaling) is even unimodular rank 24 with minimum 4, hence Leech. Modulo 2 this matches
Turyn's construction of Golay from three extended Hamming [8,4,4] codes; the “three E8 copies” statement is
correct only with the polarization/sum condition.

**Leech shell-3 standard coordinates.** In \(\Lambda=x/\sqrt8\), shell 3 means \(\|x\|^2=48\). The exact class
enumeration used to build the full 16,773,120-point codebook is:
- even \(E_1\): one \(\pm4\), eight \(\pm2\) on a Golay octad, 15 zeros: **3,108,864**;
- even \(E_2\): twelve \(\pm2\) on a dodecad, 12 zeros: **5,275,648**;
- odd \(O_1\): one \(\pm5\), 23 \(\pm1\): **98,304**;
- odd \(O_2\): three \(\pm3\), 21 \(\pm1\): **8,290,304**;
sum = **16,773,120**, matching \(\theta_\Lambda(3)\) exactly. Sample norm check all \(\|x\|^2=48\).

**Decoder/storage reality.** The 24-bit address space has 4096 spare codes; indexing is not a simple linear
coefficient expansion. The full materialized integer codebook costs 16,773,120 × 24 bytes = 402.6 MB int8
(1.61 GB float32). Exhaustive NN over 20,000 blocks on the GTX 1060 took 25.6 s (≈1.28 ms/block; codebook
transfer included), which is not competitive with a practical LLM kernel. A Golay-based rank/unrank and
angular-search decoder is plausible software (recent LLVQ paper), but a hardware LUT/decoder claim is
**unverified/speculative** in this audit. E8 Conway–Sloane decoding is routine and was independently verified.
## 4. Fair synthetic benchmark (RHT-Gaussian, matched rates)

Input blocks \(w\sim N(0,I_d)\), multiplied by a fixed normalized Paley/standard randomized Hadamard
orthogonal matrix for \(d=8,24\) (and H4 for \(d=4\)). Signal variance per coordinate is 1; MSE in the table
is total per block (d=24 for 1-bit, d=4 for D4/scalar2, d=8 for E8), so compare SQNR columns across dimensions.
E8/scalar/D4 use 100,000 blocks; exact Leech-shell NN uses 20,000 blocks on GPU (blockwise SE 0.0094 dB).

| method | bpw | MSE/block | SQNR (dB) | mean cosine |
|---|---:|---:|---:|---:|
| scalar 1-bit sign, global scale | 1.000 | 8.7077 | 4.3928 | 0.8061 |
| scalar 1-bit sign, FP16 block scale | 1.667 | 8.3467 | 4.5767 | 0.8061 |
| scalar 1-bit sign, oracle block gain | 1.000 | 8.3467 | 4.5767 | 0.8061 |
| Leech shell-3, fixed global scale | 1.000 | 7.4474 | 5.0718 | 0.8536 |
| Leech shell-3, oracle block norm (shape only) | 1.000 | 7.0154 | 5.3313 | 0.8536 |
| Leech shell-3, oracle projection gain (free) | 1.000 | 6.4960 | 5.6654 | 0.8536 |
| Leech shell-3, FP16 projection gain | 1.667 | 6.4960 | 5.6654 | 0.8536 |
| Leech shell-3, FP16 norm gain | 1.667 | 7.0154 | 5.3313 | 0.8536 |
| scalar 2-bit Lloyd–Max (Gaussian optimal) | 2.000 | 0.4709 | 9.2886 | 0.9448 |
| D4 shells \(0..4\) + 87 partial shell-5 | 2.000 | 0.4741 | 9.2597 | 0.9049 |
| E8 16-bit, naive lex shell-6 truncation | 2.000 | 0.7310 | 10.3878 | 0.9559 |
| E8 16-bit, antipodal-random balanced shell-6 | 2.000 | 0.7241 | 10.4288 | 0.9559 |

Leech direction statistics: mean \(\rho=0.853557\), max \(0.937327\), \(E[1-\rho^2]=0.271208\); projection-gain
SQNR \(5.6654\pm0.0094\) dB (theory from sample MSE; matches table within rounding).

**Bit-budget analysis.**
- E8 2.0 bpw is a genuine fixed-rate 16-bit codebook: all shells \(0..5\) plus 8,655/60,480 of shell 6; no
  per-block scale is transmitted because the ball-shaped lattice codebook encodes amplitude itself.
- Leech shell 3 contains points of one fixed norm only: 24 bits transmit a direction index, not amplitude.
  A fixed global scale is free but loses 0.26 dB vs per-block norm; a per-block FP16 gain is 0.667 bpw overhead
  (total 1.667). A fair matched-rate comparison at 1.667 bpw gives scalar 1-bit+FP16 = 4.5767 dB vs Leech
  FP16 projection gain = 5.6654 dB: **+1.089 dB**, still below +1.5 dB. Even granting Leech a free oracle
  projection gain at 1.0 bpw gives only +1.273 dB over scalar global 1-bit.
- At 2 bpw the fixed-rate gain of E8 over scalar Lloyd–Max is real (+1.10 dB naive/+1.14 dB balanced in the
  Gaussian benchmark), larger than the 0.654 dB high-rate \(G\)-gain because sphere shaping/truncation and
  scalar Lloyd–Max finite-rate loss both contribute. D4 with partial shell-5 is not a win here (−0.03 dB vs
  scalar 2-bit) due finite-size truncation loss.

**Harmonic bias (unit output directions, quantization frame).** Input \(P_8\) mean
\(-0.00149\) (std 0.903; SE 0.0029, consistent with 0). E8 naive output \(P_8\) mean \(+0.33761\) (std 2.159,
mean \(|P_8|\)=1.269); E8 balanced output mean \(+0.32665\) (std 2.158, mean \(|P_8|\)=1.258): no meaningful
reduction, both strongly nonzero. The codebook \(P_8\) means are **identical** \(+0.129241\) because shell
\(n=6\) is a single \(W(E_8)\) orbit and \(P_8\) is constant on it; balancing only changes which cell captures
finite-sample blocks, not the codebook harmonic content. D4 output \(P_4\) mean \(-0.0002065\) (std 0.06698,
SE 0.000212) is consistent with 0 within \(1\sigma\).

## 5. Real Qwen2.5-0.5B slice validation (not LLM accuracy)

Local cache `/home/raver1975/f3cache/qwen25-05b`, layer 12 `self_attn.q_proj.weight` shape (896,896),
64 output rows (one 64-row attention head slice, 57,344 weights), global slice RMS normalized to 1 (one
16-bit slice scale costs ≈0.0003 bpw). Real prompt activations: `The quick brown fox ...` 30 tokens,
layer-12 input after input-layernorm. Columns are weight SQNR and q-projection slice output error/cosine;
no end-to-end perplexity or accuracy claim.

| scheme | bits/w | weight SQNR dB | activation rel-MSE | activation cosine |
|---|---:|---:|---:|---:|
| scalar 1-bit global | 1.000 | 3.916 | 0.3607 | 0.8051 |
| scalar 1-bit FP16 scale | 1.667 | 4.603 | 0.2554 | 0.8741 |
| scalar 2-bit Lloyd–Max | 2.000 | 8.453 | 0.1060 | 0.9490 |
| D4 shells 0–4 + partial 5 | 2.000 | 8.576 | 0.1026 | 0.9473 |
| E8 naive 16-bit | 2.000 | 9.063 | 0.1090 | 0.9478 |
| E8 balanced 16-bit | 2.000 | 9.168 | 0.1129 | 0.9463 |
| Leech shell-3 global scale | 1.000 | 4.371 | 0.2770 | 0.8528 |
| Leech shell-3 oracle norm | 1.000 | 5.340 | 0.1911 | 0.9002 |
| Leech shell-3 FP16 projection gain | 1.667 | 5.674 | 0.1993 | 0.9002 |

Real slice confirms the synthetic ranking: E8 improves weight SQNR and activation cosine over scalar 2-bit
(by ~0.6–0.7 dB weight SQNR); balanced vs naive E8 difference is small and can go either way on one slice
(weight SQNR +0.1 dB balanced, activation rel-MSE slightly worse balanced); Leech shape-gain at 1.667 bpw
beats scalar 1-bit FP16 by ~1.07 dB weight SQNR, matching the synthetic +1.09 dB and **not** +1.5 dB.
A single 64×896 slice on 30 tokens is an error proxy, not a model-quality conclusion.

## 6. Edge cases and failure modes

- **Biased means:** all codebooks are centered at 0 (except the trivial origin point); nonzero per-channel or
  per-block mean hurts fixed codebooks. RHT mixes coordinates but does not remove a nonzero mean; per-block
  centering costs bits or requires a shared bias. Real LLM layers frequently have channel biases/outlier
  channels; Gaussian zero-mean tests are optimistic.
- **Outlier scales:** E8 ball-cut max norm is \(\sqrt{12}\approx3.464\) while 8D Gaussian norm is ≈2.83
  with tail beyond codebook; tails are clipped inward. Leech shell-3 has fixed radius \(\sqrt6\), so one
  coordinate outlier dominates block norm and starves direction; RHT spreads outliers, but per-block gain
  range (FP16 exponent) and grouping matter. Our fixed global scale loses 0.26 dB; group scales are needed.
- **Shape/gain distribution:** for 24D Gaussian blocks, \(\|w\|\) concentrates near \(\sqrt{24}\) with relative
  std \(1/\sqrt{48}\approx14.4\%\), so direction and gain are nearly separable — shape-gain is natural — but
  gain bits are still required at fixed rate. The shell-3 codebook has only 16.77M directions at one radius;
  its measured best-direction mean correlation 0.8536 leaves \(E[1-\rho^2]=0.2712\) shape distortion.
- **Sphere concentration/high dimension:** almost all Gaussian mass lies in a thin shell, which favors
  spherical-code gain-shape; however, covering a 23-sphere with 16.77M points limits angular resolution and
  gives the ~5.7 dB ceiling below. Increasing to multi-shell ball-cuts (recent LLVQ-style 2 bpw) is the
  appropriate way to spend 2+ bits/dim; single-shell at 1 bpw is not competitive with the claimed +1.5 dB.
- **Shell truncation/Weyl balance:** shell \(n=6\) is one \(W(E_8)\) orbit; a partial orbit breaks the design.
  Random antipodal or stratified sampling improves SQNR slightly (+0.041 dB) but cannot remove harmonic bias;
  keeping full shells only would drop 8,655 codewords and waste 16-bit address space.

## 7. Falsification verdict and recommendations

**Falsification criteria from the directive:**
- **Leech shell-3 1.0 bpw fails to beat scalar 1-bit by ≥+1.5 dB SQNR:** **FALSIFIED (claim fails)**.
  Best free-oracle-gain result +1.273±0.009 dB; fair matched FP16-gain result +1.089 dB; fixed global scale
  +0.679 dB. The failure is structural: 24-bit shell index is shape-only, and the direction codebook's
  mean correlation 0.8536 is too low.
- **Weyl-balanced E8 truncation fails to reduce \(|E[P_8]|\) vs naive lexicographic:** **FALSIFIED (claim fails)**.
  Shell 6 is one full \(W(E_8)\) orbit; no orbit-balanced 8,655-subset exists; codebook \(P_8\) means are
  identical (+0.129241); empirical output means +0.3376 vs +0.3267 show no meaningful reduction, and both
  remain large relative to input noise.
- **If Leech shell3 impossible to decode efficiently:** confirmed bottleneck: 16.7M-word exhaustive search
  (25.6 s / 20k blocks GPU) plus 402.6 MB minimal coordinate storage; no hardware LUT verified; Golay
  indexing/angular search required for any practical decoder. E8 decoder claim is okay.

**Recommendations.**
1. Use E8 16-bit ball-cut at 2.0 bpw where hardware E8 decoder/table support exists; quote measured
   SQNR (~+1.1 dB Gaussian over scalar Lloyd–Max; ~+0.6 dB on real slice), not the 0.654 dB G table alone.
   Partial shell-6 should be randomized/antipodal, not called Weyl-balanced; never claim it cancels \(P_8\).
2. For Leech, store a gain/shape budget honestly: shell-3 shape + FP16 gain is 1.667 bpw, not 1.0; at that
   rate it beats 1-bit scalar by ~+1.1 dB, not +1.5. To beat 2-bit methods, use multi-shell ball-cuts at
   2+ bpw with Golay indexing/angular search and explicit scale bits; do not materialize 16.77M vectors in
   a hardware LUT without proving decoder throughput.
3. For LLM deployment, include per-layer/group scales and handle biased means/outliers; validate on full
   layers and real perplexity, not only synthetic Gaussian SQNR. Quote total bits (index + gain + any
   scale/centering bits) for every method, and test matched total bpw.
4. Treat the \(G(L)\) table as a high-rate uniform-source asymptotic benchmark; fixed-rate Gaussian
   finite-codebook performance must be measured (as done here) because shaping/truncation changes gains
   materially.

## 8. Reproduce / files

```bash
cd ~/newmath
python3 experiments/round28_application2_llm_compression.py \
  > experiments/output_round28_application2_llm_compression.txt
```

All identities are exact integer checks on stated ranges; Voronoi D4/G table and Leech constants are
cited/partial numerical; synthetic and real-slice numbers are finite-sample measurements with the stated
sample sizes; hardware/Turyn-decoder claims are explicitly marked speculative. `~/lean` was never modified.
