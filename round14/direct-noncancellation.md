# Round 14 — Direct scaled-zero non-cancellation for B₂, A₂ and G₂ streams

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round14_noncancellation.py`.
**Output:** `../experiments/output_round14_noncancellation.txt` (complete final run; a JSON
checkpoint `../experiments/round14_noncancellation_cache.json` stores direct rows). `~/lean`
was not modified.

## 0. Verdict

1. **B₂ extended and corrected.** Using the Round-13 Mellin–Barnes continuation of
   `A_{B₂}(s)=ξ_{B₂}(s)` we evaluated `A(ρ_j/4)` for the first **20** nontrivial zeros with
   error control. All are nonzero:
   `min |A| = 0.23849` (j=13), `max |A| = 5.78775` (j=18), median `1.87322`;
   no value below `0.23` and only one below `0.3`.
   **Important correction:** Round 13 used fixed `T=18`; that was insufficient for j=6–8.
   With `T=max(18, 2.2(γ/4)+6)` the corrected values are
   `|A(ρ₆/4)|=2.88799` (was 3.62270), `|A(ρ₇/4)|=1.43247` (was 2.13681),
   `|A(ρ₈/4)|=0.44566` (was 0.23514). The corrected j=6–8 residue amplitudes now match the
   observed spectrum much better (ratios 0.997, 0.996, 1.016 instead of 0.795, 0.667, 1.926).
2. **A₂ direct evaluation succeeds.** We derived and implemented
   `A_{A₂}(s)=ξ_{A₂}(s)` at `s=ρ/3`:
   `A_{A₂}(s)=I_c(s)+2B(1-s,2s-1)ζ(3s-1)` in the target region. Validated at `s=2`
   (`π⁶/2835`, relative difference `5.4×10⁻¹⁷`) and against the residues at `1/2` and `2/3`.
   For the first 8 zeros, all values are nonzero:
   `|A_{A₂}(ρ/3)|∈[1.23821,4.87088]`; predicted residue amplitudes match the observed
   A₂ spectral lines to `0.1%–3.9%` in amplitude and `<0.027 rad` in phase.
3. **G₂ direct evaluation succeeds.** A fixed-node, endpoint-subtracted evaluation of the
   Mellin transform gives
   `A_{G₂}(s)=I_c(s)+[F_G(s,1-s)+F_G(s,5s-1)]ζ(6s-1)` in the target region. Validated at
   `s=2` (`23π¹²/297904566960`, relative difference `2.7×10⁻¹³`) and at the residues
   `1/3` and `1/5`. For first 8 zeros, all values are nonzero:
   `|A_{G₂}(ρ/6)|∈[0.92140,2.88357]`; predicted amplitudes match the observed G₂ lines to
   `0.3%–9.9%` (j=7 worst) and phases to `<0.06 rad`.
4. **No exact cancellation or zero was found** in any tested zero of any of the three
   streams. Quantitative lower bounds after error control are recorded in §6.
5. **Honest scope.** All statements here are finite numerical observations with explicit
   contour/quadrature error control, not theorems about all zeros. The continuation formulas
   are numerically validated on the stated domains; no formal proof or all-zero
   non-cancellation claim is made.

## 1. Continuation formulas used

All three are Mellin–Barnes continuations in the scaled variable `s=ρ/D`, with `s` in the
strip `0<Re s<1/D` and the contour specified for each family below.

**B₂ (D=4, s=ρ/4, σ=1/8).** With
`F_B(s,z)=∫₀^∞[(1+x)(1+2x)]^{-s}x^{z-1}dx`
`=2^{-s}B(2s-z,z)₂F₁(s,2s-z;2s;1/2)` and `0<c<2σ=1/4`:
`A_{B₂}(s)=I_c(s)+[F_B(s,1-s)+F_B(s,3s-1)]ζ(4s-1)`,
`I_c(s)=(2πi)⁻¹∫_(c)F_B(s,z)ζ(s+z)ζ(3s-z)dz`.

**A₂ (D=3, s=ρ/3, σ=1/6).** With `F_{A₂}(s,z)=B(z,s-z)`, `0<c<σ=1/6`, in the region
`σ<13/24` containing `σ=1/6`:
`A_{A₂}(s)=I_c(s)+2B(1-s,2s-1)ζ(3s-1)`,
`I_c(s)=(2πi)⁻¹∫_(c)B(z,s-z)ζ(s+z)ζ(2s-z)dz`.
The coefficient 2 is the sum of the two residue terms (they are equal because
`B(z,s-z)=B(s-z,z)`); in the region `σ>13/24` (e.g. near the pole `2/3`) only one term is
present. This was checked against the residues: at `s=1/2`, the double term gives
`Res=ζ(1/2)`; at `s=2/3`, the single term gives `Γ(1/3)²/(3Γ(2/3))`.

**G₂ (D=6, s=ρ/6, σ=1/12).** With
`F_G(s,z)=∫₀^1 t^{z-1}(1-t)^{4s-z-1}[(1+t)(1+2t)(2+t)]^{-s}dt`
(the substitution `t=x/(1+x)`), `0<c<4σ=1/3`, in the region `σ<7/30` containing `σ=1/12`:
`A_{G₂}(s)=I_c(s)+[F_G(s,1-s)+F_G(s,5s-1)]ζ(6s-1)`,
`I_c(s)=(2πi)⁻¹∫_(c)F_G(s,z)ζ(s+z)ζ(5s-z)dz`.
For `s` with `F_G` arguments outside the direct integral strip, `F_G` is continued by
18-term endpoint series subtraction at `t=0` and `t=1`; the resulting pointwise values agree
with high-precision `mpmath` integration to `~10⁻¹²` on the sampled contour. In the region
`σ>7/30` (e.g. at `s=1/3`) only the `F_G(s,1-s)` residue term is present; at `s=1/5`
both terms are present and reproduce `r_{1/5}`.

Residue coefficients compared with spectra (`Z_{prim}=A/[(factors)·ζ(Ds)]`):
`C_ρ^{B₂}=4A(ρ/4)/[(1+2^{-ρ/2})ρ(ρ+4)ζ'(ρ)]`,
`C_ρ^{A₂}=3A(ρ/3)/[ρ(ρ+3)ζ'(ρ)]`,
`C_ρ^{G₂}=6A(ρ/6)/[(1+3^{-ρ/2})ρ(ρ+6)ζ'(ρ)]`.

## 2. Validation and error control

**Exact-value validations** (all in the output):
- B₂: `I_c(s=2,c=1/2)=π⁸/302400`, rel. diff `8.1×10⁻¹⁷` (Round 13 also validated the
  `1/3` residue).
- A₂: `I_c(s=2,c=1)=π⁶/2835`, rel. diff `5.4×10⁻¹⁷`; residue at `1/2` converges to
  `ζ(1/2)=-1.460354509`; residue at `2/3` converges to `Γ(1/3)²/(3Γ(2/3))=1.766638750`.
- G₂: `I_c(s=2,c=1)=23π¹²/297904566960=7.13590643875×10⁻⁵`, rel. diff `2.7×10⁻¹³`;
  residue at `1/3` converges to `0.18548545`; residue at `1/5` to `-0.21012569`.

**Contour/quadrature error control** (changing `c`, raising `T`, and refining panels/nodes):
- B₂ (`c=0.125→0.10`, `T→T+8`): j=1 `1.7×10⁻⁸`, j=2 `5.7×10⁻⁹`, j=8 `1.6×10⁻⁶`,
  j=20 `6.6×10⁻⁷`; panel halving at j=1 `1.8×10⁻⁸`, j=8 `1.5×10⁻⁶`. Conservative relative
  error for the 20 B₂ values: `<10⁻⁵` (typically `≤10⁻⁶`).
- A₂ (`c=1/12→1/18`, `T=20→25`, panel halving/more nodes): relative changes `≤1.1×10⁻⁹`.
- G₂ (`c=1/6→1/12`, `T→T+10`, panel halving): relative changes `≤2.7×10⁻⁹`; panel
  changes `≤2×10⁻¹²`.

The `T` cutoff is essential: `F_B` has a stationary phase for `0<t_outer≲2 Im s`. The
Round-13 fixed `T=18` truncated that range for j=6–8; the corrected values above use
`T=max(18,2.2(γ/4)+6)`. A₂/G₂ similarly use `T=20` and
`T=max(24,4(γ/6)+8)`, with `T` variations in the error checks.

## 3. Direct B₂ values (first 20 zeros) and correction

Selected entries (full table in output lines 51–70; `argA` in radians):

| j | γ_j | `|A(ρ/4)|` | arg A | `2|C_ρ|` |
|---:|---:|---:|---:|---:|
| 1 | 14.1347 | 1.135634 | +0.6798 | 0.038426 |
| 2 | 21.0220 | 2.160931 | +2.3745 | 0.020812 |
| 3 | 25.0109 | 1.263744 | -1.8640 | 0.016661 |
| 4 | 30.4249 | 1.278883 | -1.6418 | 0.008496 |
| 5 | 32.9351 | 1.585506 | -0.7526 | 0.005420 |
| 6 | 37.5862 | 2.887993 | +0.3795 | 0.004677 |
| 7 | 40.9187 | 1.432472 | +1.2751 | 0.003572 |
| 8 | 43.3271 | 0.445664 | +0.8246 | 0.001605 |
| 13 | 59.3470 | 0.238493 | -2.8893 | 0.000321 |
| 18 | 72.0672 | 5.787755 | +2.3721 | 0.001635 |
| 20 | 77.1448 | 1.441274 | -1.3979 | 0.001032 |

Compared with the Round-13 table, j=1–5 agree within their Round-13 truncation error
(j=3/j=5 differ by `6×10⁻⁵`/`8×10⁻⁴`), while j=6–8 were genuinely underestimated. The
new j=8 value predicts `2|C|=0.001605` vs observed `0.001630` (ratio 1.016), confirming
that the weak Round-13 j=8 peak was not caused by small `A`, but by the truncated contour.
For first 5 isolated B₂ lines predicted vs observed ratios are `0.998–1.038`; phases
`|dphase|≤0.013 rad`. For j=6–8, after correction, amplitude ratios are `0.996–1.016`
(phase leakage remains at j=8, `+0.088 rad`, because neighboring scaled zeros are close).

## 4. Direct A₂ values and comparison with A₂ spectrum

First 8 zeros, `s=ρ/3` (`|A|∈[1.23821,4.87088]`, all safely nonzero):

| j | `|A_A₂(ρ/3)|` | arg A | `2|C|` pred | `2|coef|` obs | ratio | dphase |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.238214 | -2.4859 | 0.045480 | 0.045484 | 1.0001 | -0.00023 |
| 2 | 2.661619 | +0.7877 | 0.031346 | 0.031394 | 1.0015 | -0.00021 |
| 3 | 1.759487 | -2.1315 | 0.012182 | 0.012239 | 1.0047 | +0.00525 |
| 4 | 1.647627 | -0.0323 | 0.008135 | 0.007960 | 0.9785 | +0.02599 |
| 5 | 2.907295 | -0.6352 | 0.011569 | 0.011466 | 0.9911 | -0.01271 |
| 6 | 4.239159 | +1.7368 | 0.009256 | 0.009342 | 1.0092 | +0.00666 |
| 7 | 4.870884 | -2.6045 | 0.011666 | 0.011914 | 1.0213 | -0.00629 |
| 8 | 4.634771 | +0.9265 | 0.008053 | 0.008374 | 1.0399 | +0.00567 |

The match across all eight A₂ peaks is within `0.1–3.9%` in amplitude and `<0.027 rad` in
phase (finite-window/Hann leakage expected from neighboring lines). Error control on A₂ is
`≤1.1×10⁻⁹` relative, so the residual discrepancy is spectral leakage, not the direct
value.

## 5. Direct G₂ values and comparison with G₂ spectrum

First 8 zeros, `s=ρ/6` (`|A|∈[0.92140,2.88357]`, all safely nonzero):

| j | `|A_G₂(ρ/6)|` | arg A | `2|C|` pred | `2|coef|` obs | ratio | dphase |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.921404 | +1.8919 | 0.048398 | 0.048496 | 1.0020 | +0.00328 |
| 2 | 1.012379 | +1.2083 | 0.014989 | 0.014984 | 0.9997 | -0.00310 |
| 3 | 0.998658 | -0.1422 | 0.009180 | 0.009219 | 1.0042 | +0.00446 |
| 4 | 1.846412 | -1.6755 | 0.020560 | 0.020004 | 0.9729 | +0.00261 |
| 5 | 2.883566 | +0.2729 | 0.013828 | 0.013731 | 0.9930 | +0.02821 |
| 6 | 1.047171 | -0.8872 | 0.004069 | 0.004033 | 0.9910 | -0.03698 |
| 7 | 0.929363 | -1.5012 | 0.009133 | 0.010040 | 1.0993 | -0.05973 |
| 8 | 2.520507 | -2.1424 | 0.006246 | 0.006266 | 1.0032 | -0.02030 |

All G₂ values are nonzero; predicted amplitudes match first 6 lines to `0.3–2.7%`, with
j=7 at 10% and j=8 at 0.3% (j=7 sits amid nearby lines, finite-window leakage). Direct
G₂ error is `≤2.7×10⁻⁹` relative, so discrepancies are spectral-window effects.

## 6. B₂ statistics, correlations, and lower bounds

Over the 20 B₂ zeros:
- `|A|` mean `2.47019`, median `1.87322`, std not dominated by zeros; percentiles
  (0,10,25,50,75,90,100) = `0.2385, 0.8559, 1.2317, 1.8732, 3.5175, 5.0263, 5.7878`.
  Normalized to median: smallest ratios `0.127,0.238,0.481,0.571,0.606`; largest `3.09`.
  No anomalously small value `<0.2` and no zero.
- Smallest `|A|`: j=13 `0.23849`, j=8 `0.44566`, j=14 `0.90148`, j=15 `1.06869`,
  j=1 `1.13563`. Largest: j=18 `5.78775`, j=19 `5.66770`, j=12 `4.95503`.
- Correlations (n=20): `log|A|` vs `log|ζ'(ρ)|`: Pearson `r=+0.427` (`p=0.061`),
  Spearman `ρ=+0.457` (`p=0.043`); vs `|ζ'(ρ)|`: Pearson `+0.460` (`p=0.041`);
  vs `log|ρ|`: Pearson `+0.231` (`p=0.33`), Spearman `+0.332` (`p=0.15`). Thus there is a
  weak/marginal positive tendency for larger `|A|` at larger `|ζ'|`, no strong `|ρ|`
  trend. As expected `log|C|` vs `log|ζ'|` is negative (`r=-0.581`, `p=0.007`), because
  `C` divides by `ζ'`.
- Predicted vs observed log-amplitudes over the first 20 B₂ lines: Pearson
  `r=+0.991` (`p=3×10⁻¹⁷`), despite overlapping bins for j≥9; isolated first lines match
  tightly.

**Lower bounds after error control** (conservative):
- B₂ first 20: `|A_{B₂}(ρ_j/4)| ≥ 0.23849(1−10⁻⁵) > 0.23848` for every j=1..20
  (minimum at j=13; error-controlled worst relative variation `≤1.6×10⁻⁶` on checked
  zeros).
- A₂ first 8: `|A_{A₂}(ρ_j/3)| ≥ 1.23821(1−2×10⁻⁹) > 1.23821` (minimum at j=1).
- G₂ first 8: `|A_{G₂}(ρ_j/6)| ≥ 0.92140(1−10⁻⁸) > 0.92140` (minimum at j=1).

## 7. What is validated, observed, and still open
**Validated numerically (not formally proved):** the three Mellin–Barnes continuations on their stated strips;
exact-value checks at `s=2`; residue checks at `B₂: 1/3`, `A₂: 1/2, 2/3`, `G₂: 1/3, 1/5`;
and fixed-node accuracy of the G₂ transform (`~10⁻¹²`). The B₂ `T` truncation issue from
Round 13 is identified and corrected.
**Observed numerically (finite range only):**
- B₂: 20 nonzero values, minimum `0.2385`; corrected j=6–8 amplitudes now match the observed B₂ spectral lines (j=8 ratio 1.016 vs previous 1.93).
- A₂: 8 nonzero values, minimum `1.2382`; predicted amplitudes/phases match the A₂ spectral peaks.
- G₂: 8 nonzero values, minimum `0.9214`; predicted amplitudes/phases match the G₂ spectral peaks (with expected finite-window leakage on close j=7 line).
**Still open / not claimed:** non-cancellation for all zeros of ζ (or all tested families),
simplicity of zeros, control of `1/ζ'(ρ)`, all-zero convergence of the explicit sum, and the
unweighted growth exponent `(L_*)`. Family 384 and Lean files were not touched in this round.
The B₂/A₂/G₂ observations are numerical evidence with the above error bounds, not a proof of RH or non-cancellation.
