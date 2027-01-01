# Round-28 addendum: Track results and application audits

**Date:** 2026-12-31. See `round28/SUMMARY.md` and `ERRATA.md` §7–8. All under `~/newmath`;
`~/lean` untouched.

## 1. Track outcomes

- **Track 1 (induced congruence Ruelle):** \(\Gamma_\theta\) index3 non-thin, mod p full
  SL2(Fp); \(\delta_{AC}=0.8289509287\pm2e-9\) reconfirmed; induced jump operator with
  p-periodic Hurwitz tails; unipotent poles at \((1-k)/2\) boundary; corrected Round-27
  resonance error for p≥7 (real |λ|=1 crossing misidentified); corrected Δ_p∈[0.202,0.287]
  for p=5..31 (no uniform proof; all irreps p≤17, principal/Steinberg p≥19).
- **Track 2 (Lean):** `DihedralForestD47.lean` (497 lines) forms symmetries/residue/φ/C5
  algebra; `E8HarmonicDelta.lean` (400 lines) corrected C8 and genuine Laplacian theorem
  `zonal8_harmonic`, conditional root-shell P8 nonzero via multiplicities (126,56,56,1,1).
  Build 8041 jobs, standard axioms, no sorry/native_decide.
- **Track 3 (E8 tower):** P8zon=720 P8; exact P12/E4Δ, P14/E6Δ, P18/E4E6Δ, P20 two weight24
  eigenforms a2=540±12√144169; all E8 shells n≤10 (794,160 vectors) verified.
- **Track 4 (LLM quant):** Leech shell3 16,773,120 = 4095/4096 of 2^24, 11-design; E8 shell3
  6720=1.589bpw, 7-design. Leech 1bpw gain +1.082dB fails +1.5dB criterion; E8 2bpw
  balanced beats scalar ~+1.1dB; P8 bias reduction ~0.7% after inverse RHT (not significant).
- **Track 5 (TMM):** exact N=2 fractions; R+T energy error optical 4.80e-13, acoustic
  1.33e-15. Λ_AC no consistent advantage; defect Q 346–22018; 30cm tube stopbands
  2276.8–3004.7 and 3746.4–4906.9 Hz.

## 2. Application 2/3 outcomes

- **Application 2:** lattice high-rate G values verified (not fixed-rate SQNR). Leech
  shell3 fails +1.5dB (best free-oracle +1.273, fair FP16-gain +1.089, fixed scale +0.679).
  Turyn formula corrected; Golay/classes verified; E8 shell6 single W-orbit so balanced
  truncation infeasible; real Qwen2.5-0.5B q_proj slice E8 2bpw +0.6–0.7dB over scalar
  (weight/activation proxy only); hardware Leech LUT unverified (1.28ms/block, 402.6MB).
- **Application 3:** exact geometry, corrected δ; TMM no consistent advantage; asymmetric
  reflection phase RMS 1.28–1.72 rad; 30cm N=2 acoustic low-hum blocking falsified (60Hz
  T=.971, 200Hz T=.771), high-whine partial with 3.414kHz transparent needle; 2D fractal
  Weyl exponent 1+δ/2 or 1+δ not δ; PR-to-cavity correspondence unproved.

## 3. Mandatory audit

`experiments/round28_audit.py` → `output_round28_audit.txt`: 36/36 checks pass (exact
theta/shell counts, δ, TMM energy, SQNR falsification, Lean build 8041 jobs, check_axioms
exit0, no sorry/admit/native_decide in new Lean).
