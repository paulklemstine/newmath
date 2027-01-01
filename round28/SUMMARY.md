# Round 28 — summary: induced Ruelle gaps, \(D=47\)/E8 Lean, \(E_8\) harmonic tower, LLM & photonic/acoustic application audits

**Date:** 2026-12-31. **Work:** seven agents (Tracks 1–5 + Application 2/3); all files under
`~/newmath/`; `~/lean` untouched. Saved directive `round28/directive.md`; audit script
`experiments/round28_audit.py` → `experiments/output_round28_audit.txt` (36/36 checks pass).

## 0. Headline box

1. **Track 1 — induced (jump) congruence Ruelle operator** (`track1-induced-ruelle.md`):
   confirmed \(\langle A,C\rangle=\Gamma_\theta\) is index-3 non-thin lattice; mod-\(p\)
   reductions full \(\mathrm{SL}_2(\mathbb F_p)\) for all nine primes, unipotent \(A,C\) order
   \(p\); \(\delta_{AC}=0.8289509287\pm2e-9\) reconfirmed. Implemented accelerated operator
   with \(p\)-periodic Hurwitz-zeta tails; unipotent-induced poles at \(s=(1-k)/2\) on
   boundary \(\mathrm{Re}s=1/2\), not interior resonances. **Corrected Round-27 error:** for
   \(p\ge7\) its reported “resonance” was a real \(|λ|=1\) spectral-radius crossing, not a
   zero of \(\det(I-L_{s,\rho})\); corrected gaps larger by ~0.015–0.042. Corrected leading
   zeros give \(\Delta_p\in[0.202,0.287]\) for \(p=5..31\); no drift to zero, no uniform proof
   claimed. All-irrep decomposition verified for \(p\le17\); principal/Steinberg only for
   \(p\ge19\). Raw uninduced collocation parabolic pollution verified.
2. **Track 2 — Lean \(D=47\) and \(E_8\) harmonic** (`lean-track2.md`):
   - `DihedralForestD47.lean` (497 lines): forms \(Q_1,Q_{2\pm},Q_{3\pm}\) disc \(-47\);
     symmetries/representation-count/formal-\(Z\) equalities \(Z_{Q_{2+}}=Z_{Q_{2-}}\),
     \(Z_{Q_{3+}}=Z_{Q_{3-}}\) incl primitive; golden-ratio cancellation
     `1+(φ−1)−φ=0` and conjugate; \(C_5\) character algebra/orthogonality, diagonal residue
     cancellation; analytic gap documented.
   - `E8HarmonicDelta.lean` (400 lines): corrected
     \(C_8(t)=11520t^8-16128t^6+6720t^4-840t^2+15\) (directive formula false; ERRATA §7);
     genuine Mathlib Laplacian theorem
     `zonal8_harmonic : ‖u‖ = 1 → Laplacian.laplacian (zonal8 u) = 0`; conditional
     root-shell results (`P8RootSum_eq_144`, `e8_root_shell_P8_ne_zero`,
     `P8ZonalShell_eq_103680`) via multiplicities `(126,56,56,1,1)`. Explicit 240-root
     construction/theta modularity outside Lean scope.
   - Build exit 0 (8041 jobs); standard axioms only; no `sorry`/`admit`/`native_decide`/new
     axioms.
3. **Track 3 — higher \(E_8\) harmonic tower** (`track3-e8-tower.md`): correct Gegenbauer
   normalization \(P_8^{\rm zon}=720P_8^{\rm Round27}\); exact \(P_{12},P_{14},P_{18},P_{20}\)
   harmonic/\(W(E_8)\)-invariant; \(H_{20}^W\) 2D so \(P_{20}\) not unique. Enumerated all
   794,160 \(E_8\) vectors shells \(n\le10\) (counts \(240\sigma_3(n)\)). Exact shell sums:
   \(k=12\to E_4\Delta\) (wt16), \(k=14\to E_6\Delta\) (wt18), \(k=18\to E_4E_6\Delta\)
   (wt22), \(k=20\) exact decomposition into weight-24 eigenforms \(f_{24}^\pm\) with
   \(a_2=540\pm12\sqrt{144169}\), coefficients in \(\mathbb Q(\sqrt{144169})\), T2/T3
   eigen-checks. No discrepancies through \(n\le10\); no \(c_{P_k}(1)=0\).
4. **Track 4 — LLM lattice quantization benchmark** (`track4-llm-quant.md`): Leech shell3
   `16,773,120 = 4095/4096` of \(2^{24}\) (99.975586%); 11-design confirmed numerically
   (\(l\le10\) moments ≤\(7.2e-10\), \(l=12\) nonzero 3.709). E8 shell3 `6720 = 240σ3(3)` =
   1.589 bpw in 8D; E8 shells 7-design not 8-design. **Falsification:** Leech 1.0 bpw SQNR
   `5.664 dB` vs scalar 1-bit `4.582 dB`: **+1.082 dB**, fails required ≥+1.5 dB criterion
   (also fails norm-preserving/fixed-scalar). 2.0 bpw: E8 balanced `10.446`, naive `10.389`,
   D4 balanced `9.869`, scalar `9.305` dB. E8 balanced \(P_8\) bias reduction only 5.20%
   transformed / 0.72% after inverse RHT (W-transitivity/shell-constant caveat). Leech
   decoder exact vs exhaustive search 20/20.
5. **Track 5 — Berggren fractal filter TMM** (`track5-fractal-filter.md`): exact N=2
   fractions `1/5,1/20,1/12,1/6,1/10,1/15,1/3`. Exact 2×2 optical/acoustic TMM; energy
   optical max \(|R+T-1|=4.80e-13\), acoustic `1.33e-15`. Main-band optical comparison:
   \(\Lambda_{AC}\) stopband narrower than symmetric Cantor at N=2,3, wider at N=4,5;
   ripple slightly lower N=2, higher N=3–5 (honest). Branch-B central-gap defect switch
   max Q `346,1397,20715,22018` for N=2..5, peak contrasts `21–49 dB`. 30cm N=2 acoustic
   tube `[60,15,25,50,30,20,100]` mm; stop bands `2276.8–3004.7` and `3746.4–4906.9` Hz;
   passband resonances `1027.61`, `3414.38` Hz.
6. **Application 2 — E8/Leech LLM deep dive** (`application2-llm-compression.md`): lattice
   high-rate \(G\) gains D4 exact `13√2/240` (0.3657 dB), E8 `929/12960` (0.6541 dB), Leech
   `0.065771`→1.0278 dB (updated rational 1.0291 dB), \(G_\infty\) 1.5329 dB — **not
   fixed-rate SQNR gains**. Theta/shell counts verified; E8 all shells spherical 7-design,
   Leech 11-design, E8 8-design iff τ(n)=0. **Corrected Turyn formula:** literal
   `{(a+x,b+x,a+b+x)}` with full E8 gives \(E8^3\) (720 roots), not Leech; corrected
   polarized Lepowsky–Meurman/Turyn construction; Golay [24,12,8] verified; shell3 four
   exact classes sum `16,773,120`. Falsification: Leech shell3 fails +1.5 dB: best
   free-oracle `+1.273`, fair FP16-gain matched `+1.089`, fixed scale `+0.679` dB. E8 shell6
   is one W orbit size 60,480 so balanced truncation infeasible; P8 mean identical
   `+0.129241`. E8 2-bit beats scalar ~`+1.1 dB` Gaussian, ~`+0.6–0.7 dB` on real
   Qwen2.5-0.5B layer-12 q_proj slice (weight/activation proxy, not perplexity). E8 decoder
   verified; 16.7M Leech LUT hardware unverified; exhaustive GPU decode ~1.28 ms/block,
   402.6 MB minimal int8 codebook.
7. **Application 3 — Berggren photonic/acoustic devices** (`application3-photonic-acoustic.md`):
   geometry exact, δ corrected `0.8289509287±2e-9`; TMM worst `|R+T−1|=1.87e-14`;
   \(\Lambda_{AC}\) **no consistent coverage/ripple advantage** vs symmetric Cantor/QW; asym
   reflection phase RMS 1.28–1.72 rad vs 0 controls; optical defect Q≤291. 30cm N=2 tube
   stopbands 2.28–3.00, 3.75–4.91 kHz; low-hum claim falsified (60 Hz T=.971, 200 Hz T=.771),
   high-whine partial with transparent 3.414 kHz needle (T=.984,Q≈51). 2D cavity/Ruelle
   discussion corrected: physical 2D fractal Weyl exponent would be \(1+\delta/2\) or
   \(1+\delta\), not δ/0.703; no rigorous PR-to-cavity correspondence; lasing gap speculative.
   Optical multi-notch N=2–3 feasible but not superior; acoustic is band-stop not hum
   silencer; Branch-B ideal switch contrast strong but narrow-band and GST loss untested.
8. **Mandatory audit:** `experiments/round28_audit.py` → `output_round28_audit.txt`:
   **36/36 checks pass**, including exact shell counts, δ, TMM energy conservation, SQNR
   falsification, Lean build (8041 jobs), `scripts/check_axioms.lean` exit0, no
   sorry/admit/native_decide in new Lean files.

## 1. Baseline/directive corrections

- \(\delta_{AC}=0.8289509287\pm2e-9\), not 0.703; no two-sided Lean bracket—only upper
  bound 19/20 (ParabolicSubmonoid).
- \(D=5\) not pole-free “twin forest” entire analytic theorem; TwinForestD5 finite Z/2
  model only.
- Directives' quoted \(C_8^{(3)}\) polynomial is not harmonic; correct formula given.
- Turyn formula as printed yields \(E8^3\), not Leech; corrected construction.
- Leech shell3 1 bpw gain <1.5 dB threshold (fails original falsification claim).
- \(\Lambda_{AC}\) filter not consistently better; low-hum blocking false; 2D fractal Weyl
  exponent δ claim wrong.
- E8 balanced truncation claim infeasible (single orbit shell6); P8 bias unchanged.

## 2. Artifacts

- Reports: `round28/{track1-induced-ruelle,lean-track2,track3-e8-tower,track4-llm-quant,track5-fractal-filter,application2-llm-compression,application3-photonic-acoustic}.md`
- Scripts: `experiments/pythagorean_zeta_round28_{induced_ruelle,e8_tower}.py`, `round28_{llm_lattice_quant,photonic_tmm,application2_llm_compression,application3_devices,audit}.py`
- Outputs: `experiments/output_round28_*`
- New Lean: `BerggrenZeta/DihedralForestD47.lean`, `BerggrenZeta/E8HarmonicDelta.lean`; updated README/ERRATA.
- `ERRATA.md` appended Round-28 corrections (see §8).
