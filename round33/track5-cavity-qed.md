# Round 33 Track 5 — Cavity-QED multifractality in the 3-aperture Berggren cavity (H5A)

**Date:** 2026-12-31. **Script:** `experiments/round33_cavity_qed_berggren.py` (exit 0, 145.91 s).
**Output:** `experiments/output_round33_cavity_qed_berggren.txt` (269 lines).
**JSON atlas:** `experiments/round33_cavity_qed_berggren.json`.
**Files read first:** `round33/directive.md` (Track 5, Part I); `round32/track4-semiclassical.md`;
`experiments/round32_semiclassical_poles.json`; `experiments/round32_semiclassical_scattering.py`;
`experiments/output_round32_semiclassical_scattering.txt`; `round31/track4-3aperture.md`;
`round32/track1-phase-weyl.md`; `round15/selberg-2.md` and `round17/maass-2.md` (spectral context only).
`/home/raver1975/lean` was never modified (no writes outside `~/newmath`).

## 0. Verdict box

1. **H5A — FALSIFIED / negative: no clean 3-aperture shift of the delocalized-to-multifractal crossover.**
   A strong crossover with `g_LM` exists for both the 3-aperture geometry and the matched-width single
   control, but over `g_LM in [0,1.5]` they differ by at most `5.317%` in IPR and `4.169%` in `D2_scale`,
   with inconsistent signs and no systematic shift; randomized/uniform decay-rate nulls agree with the
   3-aperture result to `<1.25%` at every grid point.
2. **Poles used (direct from `round32_semiclassical_poles.json`).** From the `k_center = 300.0` band (above
   the diffraction threshold `k = 40 pi = 125.663706`; both geometries have `>=8` poles), top `M = 8`
   longest-lived modes (smallest `gamma = -2 Im k > 0`):
   - 3-aperture (`n_found = 29`): `gamma_m = [0.035902461426, 0.054900509523, 0.055243294016,
     0.065328221065, 0.076553466851, 0.081734743371, 0.094313615468, 0.104229264409]`, `omega_m in
     [299.607935621495, 300.173901339364]`, `mean gamma = 0.071025697016`, `mean omega = 299.937971594473`;
   - matched single 17/60 (`n_found = 27`): `gamma_m = [0.018415947593, 0.032895028618, 0.033590913805,
     0.038641388278, 0.058607879855, 0.064158726173, 0.082555558456, 0.106787260133]`, `omega_m in
     [299.790798955171, 300.208134995117]`, `mean gamma = 0.054456587864`, `mean omega = 299.990201591044`.
   Mean decay rates differ by `+30.426%` (`ratio 1.304263`); mean `omega` differs by `-0.052229996571`.
3. **Electronic model.** 1D periodic Aubry–Andre tight-binding on `L_e = 64, 128` sites, `t = 1`,
   `alpha = (sqrt5 - 1)/2 = 0.618033988749895`, `lambda = 0.5`, averaged over 24 uniformly spaced phases,
   coupled to the `M = 8` complex cavity modes via `H_tot(g)` of Section 2 (exactly Hermitian at `gamma=0`).
4. **Crossover exists.** For 3-aperture, `g: 0 -> 1.5` gives `IPR_128 0.018536830 -> 0.092087` (factor
   `4.97`), `IPR_64 0.042187492 -> 0.125923` (factor `2.98`), and `D2_scale = -log(IPR_128/IPR_64)/log 2`
   falls `1.186420775 -> 0.451463`; single control: `IPR_128 0.018536830 -> 0.092295`, `D2_scale
   1.186420775 -> 0.433927`.
5. **3-aperture vs 17/60 single shift.** Max `|shift|` over `g = 0,0.25,0.5,0.75,1.0,1.25,1.5`: `IPR_64
   3.377%`, `IPR_128 5.317%` (`g=0.50`: `0.035240` vs `0.037219`), `D2_scale 4.169%`, `D2box_64 1.553%`,
   `D2box_128 1.067%`. All `D2_scale` shifts are positive (`+4.169, +4.031, +2.166, +2.115, +1.932,
   +4.041%` at `g=0.25..1.5`), so 3-aperture is slightly *less* multifractal; all `IPR_128` shifts are
   non-positive (`-3.659, -5.317, -1.632, -0.790, -1.147, -0.225%`) — opposite to a clean
   3-aperture-induced multifractality enhancement.
6. **Randomized/uniform decay-rate null controls.** Uniform `gamma_m = mean gamma` (same mean exactly,
   residual `0.000e+00`, same `omega_m`) shifts the 3-aperture result by at most `IPR_64 0.527%`, `IPR_128
   0.492%`, `D2_scale 1.247%`, `D2box_64 0.082%`, `D2box_128 0.053%`. Permuting the 8 `gamma_m` among
   modes (8 permutations, seed 3305, mean residual `0.000e+00`) gives at most `0.454%`, `0.518%`, `0.998%`,
   `0.125%`, `0.018%`. Both nulls are `<5%` for every observable at every `g`.
7. **Literal falsification criterion.** "All observables `<5%`" is **true** vs both randomized nulls and
   **false** vs the 17/60 control at exactly one point: `IPR_128(g=0.50) = -5.317%`. `D2_scale` vs single
   is `<5%` everywhere (`<=4.169%`), as are the other 34 observable/`g` points. Because the residue is
   isolated, non-monotone and opposite in sign to the hypothesis, while the decay-rate null is `<1.25%`, the
   honest conclusion is **negative H5A** (logged in `ERRATA.md` Section 16), not a positive claim.
8. **Mandatory Hermiticity / Lindblad checks pass.** `H_AA` and `H_tot(gamma=0)` Hermiticity residuals are
   `0.000e+00`; the `gamma>0` anti-Hermitian part equals `-i diag(0,gamma)` to `0.000e+00`. Lindblad trace
   preservation: max over operator basis `1.110e-16`, random density matrix `2.781e-17`, `gamma=0`
   Hermiticity-preservation residual `0.000e+00`, `gamma=0` trace change `3.469e-18`, explicit `M=8`
   identity residuals `6.939e-18` (3ap) and `1.505e-36` (single).
9. **Crossover location `g_half`** (where `D2_scale` is midway between its `g=0` and `g=1.5` values):
   3ap `0.451617`, single `0.433259` (`+4.237%`), 3ap uniform null `0.452902` (`-0.284%`), 3ap permutation
   null `0.451704` (`-0.019%`). Again no clean shift; the null agrees to `<0.3%`.
10. **Robustness.** At `lambda = 0.3` the IPR shift is `<=0.733%` and the `D2_scale` shift is sign-changing
    (`+2.206, +2.086, -8.691, -5.887, -6.303, -1.202%`). With plane-wave or cosine coupling profiles no
    crossover occurs in `g <= 1.5` (`D2_scale >= 1.186`) and shifts stay `<=2.212%`.

## 1. Pole extraction from Round 32

`experiments/round32_semiclassical_poles.json` has 22 bands (11 centers `k=50..300` x geometries `3ap`,
`single`) with `poles = [(Re k, Im k), ...]`, `gammas_sorted`, and `geometry`. The script asserts the JSON
geometry: 3-aperture widths `['1/20','1/6','1/15']`, total `17/60`; matched single `['11/40','67/120']`,
width `Fraction('67/120')-Fraction('11/40') = 17/60`. Complex frequencies are `k_m = omega_m - i gamma_m/2`
with `omega_m = Re k_m`, `gamma_m = -2 Im k_m > 0`.

Band `k_center = 300.0` is the highest-`k` production band, is above the diffraction threshold
`k = 40 pi = 125.663706`, has `29/27 >= M = 8` poles, and all poles lie near `omega_c = 300`, so rotating-frame
detunings are within `[-0.392064, +0.173901]` (3ap) and `[-0.209201, +0.208135]` (single), comparable to the
electronic bandwidth at `g <= 1.5`. Pooling the top modes over all bands instead gives frequencies spanning
`50..275` and detunings `~100..250`, off-resonant from the electronic spectrum, so no crossover occurs in the
specified `g` range; this modelling caveat is not hidden.

| mode m | 3ap `omega_m` | 3ap `gamma_m` | single `omega_m` | single `gamma_m` |
|---:|---:|---:|---:|---:|
| 0 | 300.125335211000 | 0.035902461426 | 299.926757135915 | 0.018415947593 |
| 1 | 299.947853629764 | 0.054900509523 | 300.092190713341 | 0.032895028618 |
| 2 | 300.079244169961 | 0.055243294016 | 299.790798955171 | 0.033590913805 |
| 3 | 299.835031677006 | 0.065328221065 | 300.104264040097 | 0.038641388278 |
| 4 | 299.920658429280 | 0.076553466851 | 300.019504685928 | 0.058607879855 |
| 5 | 299.607935621495 | 0.081734743371 | 299.964562094367 | 0.064158726173 |
| 6 | 300.173901339364 | 0.094313615468 | 299.815400108418 | 0.082555558456 |
| 7 | 299.813812677917 | 0.104229264409 | 300.208134995117 | 0.106787260133 |

## 2. Electronic and cavity-QED model (explicit)

This is a **reduced model**, not a first-principles PRB calculation: the standard single-excitation
non-Hermitian Hamiltonian when `M` bosonic modes with complex frequencies `k_m` are linearly coupled to a
tight-binding electronic system and photon loss is represented by `-i gamma_m/2`.

**Electronic Hamiltonian (`L_e` sites, periodic) and coupling.** `M=8` modes couple to 8 equally spaced
sites `j_m = floor((m+1/2) L_e / M)` (`4,12,...,60` at `L_e=64`; `8,24,...,120` at `L_e=128`):
```
H_AA = -t sum_j (c_j^dag c_{j+1} + c_{j+1}^dag c_j) + 2 lambda sum_j cos(2 pi alpha j + phi) c_j^dag c_j,
t=1, alpha=(sqrt5-1)/2, lambda=0.5 (primary), phi_s = 2 pi s/24, s=0..23;   B_{j,m} = 1 if j = j_m else 0.
```
**Full non-Hermitian single-excitation Hamiltonian (size `L_e + M`):**
```
H_tot(g) = [[ H_AA,                 g B                       ],
             [ g B^T,  diag(omega_m - omega_c - i gamma_m/2) ]],   omega_c = 300.0.
```
`H_tot` is complex symmetric (`H_tot = H_tot^T`), and for `gamma = 0` exactly Hermitian. The electronic
block is independent of `g`; `g` multiplies the hopping between electronic sites and the 8 photon modes.

**Relation to the Lindblad master equation.** In the single-excitation sector augmented by `|vac>`, the
trace-preserving Lindblad generator corresponding to this no-jump Hamiltonian is
```
d rho/dt = -i (H_tot rho - rho H_tot^dagger) + sum_{m=1}^8 gamma_m L_m rho L_m^dagger,
L_m = |vac><photon m|,   H_tot^dagger - H_tot = i sum_m gamma_m |photon m><photon m|.
```
Then `d/dt Tr rho = -i Tr((H_tot - H_tot^dagger) rho) + sum_m gamma_m <photon m|rho|photon m>
= -Tr(sum_m gamma_m P_m rho) + Tr(sum_m gamma_m P_m rho) = 0`. At `gamma = 0`, the generator is the ordinary
commutator `-i[H_tot, rho]`, preserving trace and Hermiticity.

**Observables.** For each eigenvector `v` of `H_tot(g)`, `x = v[:L_e]`, `w_el = sum_{j<L_e}|x_j|^2`. States
with `w_el >= 0.5` are retained; `p_j = |x_j|^2 / w_el` and
```
IPR = sum_{j=1}^{L_e} p_j^2,      D2_scale = -log(IPR_{128}/IPR_{64}) / log 2.
```
For box sizes `L_e/N_b in {2,4,8,16}`, `mu_b = sum_{j in box b} p_j`, `S_2(ell) = sum_b mu_b^2`, and
`D2_box` is the linear-fit slope of `log S_2` vs `log(ell/L_e)`. Per phase, the middle 50% of retained
states by `Re(E)` are used. At `g=0`: `IPR_{64} = 0.042187492`, `IPR_{128} = 0.018536830`,
`D2_scale = 1.186420775`. The value `>1` is a finite-size two-size offset from residual Aubry–Andre
modulation; absolute `D2_scale` is not a thermodynamic fractal dimension, and only shifts between
geometries and the monotone decrease with `g` are interpreted. `D2_box` (`0.822388 -> 0.580528` for 3ap)
shows the same qualitative crossover.

## 3. Mandatory audit: Hermiticity, Lindblad trace preservation, null controls

All checks are executed in `audit_checks()` and printed in Section 2 of the output:

| check | residual / value | criterion |
|---|---:|---|
| `max |H_AA - H_AA^dag|` | `0.000e+00` | `<1e-14` PASS |
| `max |H_tot(gamma=0) - H_tot(gamma=0)^dag|` | `0.000e+00` | `<1e-14` PASS |
| `max |H_tot(gamma=0) - H_tot(gamma=0)^T|` | `0.000e+00` | complex-symmetric |
| `max |(H_tot(gamma>0)-H_tot^dag) + i diag(0,gamma)|` | `0.000e+00` | `<1e-14` PASS |
| Lindblad `max_{a,b} |Tr L(E_{ab})|` (small `L_e=4,M=2,d=7`) | `1.110e-16` | `<1e-14` PASS |
| Lindblad `|Tr L(rho)|`, random Hermitian `rho` | `2.781e-17` | `<1e-14` PASS |
| `gamma=0` Hermiticity preservation `max|L(rho)-L(rho)^dag|` | `0.000e+00` | `<1e-14` PASS |
| `gamma=0` trace change `|Tr L(rho)|` | `3.469e-18` | `<1e-14` PASS |
| explicit `M=8` identity `-i Tr((H-H^dag)rho) + sum gamma_m rho_{m,m}` (3ap) | `6.939e-18` | `<1e-14` PASS |
| same, single | `1.505e-36` | `<1e-14` PASS |

Null-control mean preservation: 3ap `mean gamma = 0.071025697016` (uniform `0.071025697016`, `|diff| =
0.000e+00`; permutation `0.071025697016`, `|diff| = 0.000e+00`); single `mean gamma = 0.054456587864`
(uniform `0.054456587864`, `|diff| = 0.000e+00`; permutation `0.054456587864`, `|diff| = 0.000e+00`).
The permutation null uses 8 permutations per geometry with `np.random.default_rng(3305)`.

## 4. Numerical results

### 4.1 Main table (`lambda = 0.5`, 24 phases, middle 50% states)

| g | 3ap IPR64 | 3ap IPR128 | 3ap D2_scale | 3ap D2box128 | single IPR128 | single D2_scale | single D2box128 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.042187 | 0.018537 | 1.186421 | 0.822388 | 0.018537 | 1.186421 | 0.822388 |
| 0.25 | 0.045018 | 0.021214 | 1.085509 | 0.822444 | 0.022020 | 1.042066 | 0.816380 |
| 0.50 | 0.059471 | 0.035240 | 0.754973 | 0.765268 | 0.037219 | 0.725722 | 0.757186 |
| 0.75 | 0.076874 | 0.052744 | 0.543500 | 0.692812 | 0.053619 | 0.531979 | 0.688991 |
| 1.00 | 0.094318 | 0.067033 | 0.492663 | 0.640172 | 0.067566 | 0.482459 | 0.639127 |
| 1.25 | 0.110996 | 0.080332 | 0.466465 | 0.605173 | 0.081264 | 0.457626 | 0.603630 |
| 1.50 | 0.125923 | 0.092087 | 0.451463 | 0.580528 | 0.092295 | 0.433927 | 0.579462 |

Uniform-decay 3ap null at `g=0.25..1.5`: `IPR128 = 0.021319, 0.035211, 0.052563, 0.067153, 0.080300,
0.092016`, `D2_scale = 1.086023, 0.756110, 0.550361, 0.489264, 0.466239, 0.450105`; permuted-gamma null:
`IPR128 = 0.021324, 0.035249, 0.052718, 0.067157, 0.080469, 0.092087`, `D2_scale = 1.084588, 0.753153,
0.543443, 0.488165, 0.461854, 0.447942`. Single-uniform max `|shift|` vs single: `IPR64 0.580%`, `IPR128
0.790%`, `D2_scale 1.677%`, `D2box64 0.275%`, `D2box128 0.173%`; single-permutation: `0.435%`, `0.384%`,
`1.124%`, `0.301%`, `0.059%`.

### 4.2 Percent shifts of 3-aperture relative to controls

| g | IPR64 vs single | IPR128 vs single | D2_scale vs single | IPR64 vs unif. null | IPR128 vs unif. null | D2_scale vs unif. null |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | +0.000% | +0.000% | +0.000% | +0.000% | +0.000% | +0.000% |
| 0.25 | -0.714% | -3.659% | +4.169% | -0.527% | -0.492% | -0.047% |
| 0.50 | -3.377% | -5.317% | +4.031% | +0.004% | +0.082% | -0.150% |
| 0.75 | -0.843% | -1.632% | +2.166% | -0.131% | +0.345% | -1.247% |
| 1.00 | -0.086% | -0.790% | +2.115% | +0.056% | -0.179% | +0.695% |
| 1.25 | -0.540% | -1.147% | +1.932% | +0.055% | +0.040% | +0.048% |
| 1.50 | +0.995% | -0.225% | +4.041% | +0.172% | +0.078% | +0.302% |
| max abs | **3.377%** | **5.317%** | **4.169%** | **0.527%** | **0.492%** | **1.247%** |

The full table including `D2box64`/`D2box128` and the permutation null is in the output and JSON. The
3-aperture cavity has lower IPR at `g > 0` (up to `5.3%`) and higher `D2` (up to `4.2%`), i.e. it is slightly
*more* delocalized, not more multifractal; the randomized-decay nulls change the result by `<1.3%`.

## 5. Sensitivity checks

- **`lambda = 0.3`** (still subcritical; `IPR128_3ap = 0.015647` at `g=0`, `0.056669` at `g=1.5`):
  `IPR128` shifts vs single are `-0.176%, +0.733%, -0.044%, -0.183%, +0.598%, +0.028%` at `g=0.25..1.5`
  (all `<=0.733%`); `D2_scale` shifts are `+2.206%, +2.086%, -8.691%, -5.887%, -6.303%, -1.202%`
  (sign-changing, not a clean shift).
- **Coupling profile** at `lambda = 0.5`, `L_e = 128`: delocalized plane-wave coupling
  `B_{j,m} = exp(2 pi i m j/L_e)/sqrt(L_e)` gives `IPR128 0.018537 -> 0.016847` (3ap) vs
  `0.018537 -> 0.016667` (single), `D2_scale >= 1.186` (no crossover in `g <= 1.5`), max `|shift| = 2.212%`;
  normalized standing-wave coupling `B_{j,m} = sqrt(2/L_e) cos(pi (m+1)(j+1/2)/L_e)` gives
  `IPR128 0.018537 -> 0.017957` vs `0.018537 -> 0.018030`, `D2_scale >= 1.186`, max `|shift| <= 1.756%`.
  The localized-site coupling used for the primary result is the most favorable for a crossover, yet still
  shows no systematic 3-aperture shift beyond 5%.

## 6. Proved / numerical / speculative ledger

**Proved (exact algebra).** For real `B` and real `H_AA`, `H_tot(gamma=0)` is Hermitian
(`H_tot = H_tot^dag = H_tot^T`), and for `gamma > 0` the only anti-Hermitian part is
`-(i/2) diag(0_L, gamma)`. In the single-excitation + vacuum space the generator
`L(rho) = -i(H_tot rho - rho H_tot^dag) + sum_m gamma_m L_m rho L_m^dag` satisfies `Tr L(rho) = 0` for every
`rho` by the cancellation in Section 2; at `gamma = 0` it preserves trace and Hermiticity. Uniform and
permutation nulls have exactly the same mean decay rate as the 3-aperture set (`|diff| = 0`).

**Numerical (finite `L_e`, finite `M`, 24 phases, computer-assisted).** Top-8 pole extraction from the
Round-32 JSON band `k=300`; crossover `D2_scale 1.186421 -> 0.451463` (3ap) and `1.186421 -> 0.433927`
(single); max shifts vs single `3.377% / 5.317% / 4.169% / 1.553% / 1.067%` for `IPR64 / IPR128 /
D2_scale / D2box64 / D2box128`; max shifts vs uniform-decay null `0.527% / 0.492% / 1.247% / 0.082% /
0.053%`; vs permutation null `0.454% / 0.518% / 0.998% / 0.125% / 0.018%`; `g_half` `0.451617` (3ap) vs
`0.433259` (single), `+4.237%`. All sanity residuals are in Section 3 (max Lindblad trace residual
`1.110e-16`).

**Speculative / model caveats (not claimed as PRB physics).** The electronic system is a 1D Aubry–Andre model
with `lambda = 0.5`, not a real material; the coupling is a local site-to-mode hopping; the modes are taken
from the `k=300` pole band in a frame rotating at `omega_c = 300`; no gauge-invariant dipole form factor,
counter-rotating terms beyond the linear single-excitation model, or many-body interactions are included.
The 3-aperture Ruelle-gap spectrum does not produce a clean multifractal switch in this reduced model; this
is a falsification of H5A as specified, not a statement about all possible cavity-QED models. The absolute
`D2_scale > 1` at `g=0` is a finite-size estimator artifact; only relative shifts and the monotone decrease
with `g` are used.

## 7. Reproduction and artifacts

```bash
cd ~/newmath
python3 experiments/round33_cavity_qed_berggren.py \
  > experiments/output_round33_cavity_qed_berggren.txt
```

Deterministic (fixed `2 pi s/24` phases, permutation seed `3305`, fixed `g` grid). Exit code `0`; runtime
`145.91 s`. Nothing outside `~/newmath` was written; `/home/raver1975/lean` was not modified.

Artifacts:
- `experiments/round33_cavity_qed_berggren.py` — pole reader, model, audit checks, main grid, null controls, sensitivity, verdict, JSON writer.
- `experiments/output_round33_cavity_qed_berggren.txt` — 269 lines: poles, audit residuals, `g` tables, shifts, `g_half`, sensitivity, verdict.
- `experiments/round33_cavity_qed_berggren.json` — machine-readable poles, model, audit, tables, shifts, criteria/verdict, sensitivity, runtime.
- `round33/track5-cavity-qed.md` — this report.
