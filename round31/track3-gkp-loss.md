# Round 31 Track 3 — Finite-energy / lossy GKP bosonic qubits (H3A) and level-14/15 quaternion newforms (H3B)

**Date:** 2026-12-31 (Round 31, Track 3).
**Script:** `../experiments/pythagorean_zeta_round31_gkp_lossy.py`
**Output:** `../experiments/output_round31_gkp_lossy.txt` (exit 0, 351 lines, 185.88 s wall clock).
**Environment:** Python 3.12.3; numpy 2.5.2; numba 0.68.0; fpylll True; sympy True; cypari2 True (PARI 2.17.2).
**Scope:** H3A exact nearest-lattice decoders + float64 Monte Carlo/importance sampling; H3B exact Fraction/integer arithmetic + PARI modular-form cross-checks. `/home/raver1975/lean` is read-only and was never touched; every new file is under `/home/raver1975/newmath`.

## 0. Verdict in one box

1. **H3A — the order-of-magnitude hypothesis is FALSIFIED for E8 and only conditionally true for Leech.**
   With the Round 30 base displacement `sigma0 = 0.25` fixed, at **all 12 grid points** (`Delta_env in {0.20,0.30}`, `gamma_loss in {0.01,0.02,0.04,0.06,0.08,0.10}`) and at both envelope-only controls, the 4-mode `E8` logical error rate never has a 10x advantage over 1-mode `A2`: the largest IS ratio is **E8/A2 = 1.6421** at `(Delta=0.20, gamma=0.01)`; at `(0.30, 0.01)` it is `0.8499` (E8 is worse). Even the ideal control (`Delta=0, gamma=0`) is only `6.5104x` at `sigma0=0.25`, so E8's 10x advantage was already absent at the base noise before finite-energy/loss corrections.
2. **Leech (`Lambda24`, 12 modes)** keeps a >10x advantage over `A2` only in the ideal control (`3055x`), the `Delta=0.20` envelope-only control (`51.37x`), and at `Delta=0.20` with `gamma=0.01` (`25.10x`) and `gamma=0.02` (`13.35x`). At `Delta=0.30` the Leech/A2 ratio is `3.3184x` already at `gamma=0`, so **no** `gamma >= 0` gives a 10x advantage. The exact order-of-magnitude threshold for `Delta=0.20` is **`gamma_10 = 0.025019`** (4-batch 95% CI `[0.024506, 0.025553]`); complete loss of the Leech advantage (ratio 1) occurs at **`gamma_1 = 0.083106`** for `Delta=0.20` and **`gamma_1 = 0.039291`** for `Delta=0.30`. E8 is already worse than A2 at `gamma_1 = 0.040388` for `Delta=0.20`, and is worse at `gamma=0` for `Delta=0.30`.
3. **H3A statistics.** The direct Monte Carlo ran **N = 200,000 trajectories for each of 75 (scenario, lattice) points = 15,000,000 trajectories** (60 directive grid points + 15 controls), with Wilson 95% intervals and exact event counts printed for every point. The importance-sampling refinement used **N_IS = 200,000** per `(Delta, lattice)` with the proposal `N(0, tau^2 I_d)` (`tau=0.20` for `Delta=0.20`, `tau=0.22` for `Delta=0.30`), reporting `p +- 1.96 SE`, ESS and exact raw error counts. IS-vs-direct consistency over the 72 points with >=20 direct events: `mean |z| = 0.80`, `max |z| = 3.02` (expected maximum of 72 standard normals ~2.9).
4. **H3B CONFIRMED, with exact constants 6 and 4 (not 1, 2 or 4 forced uniformly).** Explicit integer quaternary norm forms of right-ideal classes of Eichler orders satisfy
   - `Theta(Q14_0) - Theta(Q14_1) = 6 * f14` for every `1 <= n <= 30`, where `f14 = eta(tau)eta(2tau)eta(7tau)eta(14tau)`;
   - `Theta(Q15_0) - Theta(Q15_1) = 4 * f15` for every `1 <= n <= 30`, where `f15 = eta(tau)eta(3tau)eta(5tau)eta(15tau)`.
   The shared Eisenstein parts are explicitly canceled (`Theta(Q14_0)=E14+3f14`, `Theta(Q14_1)=E14-3f14`; `Theta(Q15_0)=E15+2f15`, `Theta(Q15_1)=E15-2f15`), and Hecke multiplicativity has **0 violations** on all 59 coprime pairs with `mn <= 30` and on all prime-square relations for both f14 and f15. PARI `mfcoefs` agrees with the eta products for `n=0..30` with **0 mismatches**.

## 1. H3A — exact model for finite-energy envelope + pure loss

All variances below are per quadrature in `[q,p]=i` units, where the vacuum has variance `1/2`.

**Finite-energy envelope (photon-number damping).** For each mode we define `|psi_Delta> = exp(-Delta^2 n) |0_L>`, `n = a^dagger a`, `t = Delta^2`. The Mehler kernel of `exp(-t n)` (up to the irrelevant normalization `e^{t/2}`) is
\[
K_t(q,q_0) = (2\pi\sinh t)^{-1/2}\exp\!\left(-\frac{(q^2+q_0^2)\cosh t-2qq_0}{2\sinh t}\right).
\]
Completing the square gives peak centres `q = q_0/\cosh t`, amplitude variance `tanh(t)`, and probability variance `tanh(t)/2`. Thus the logical lattice spacing contracts from `sqrt(pi)` to `sqrt(pi)/cosh(Delta^2)` and the per-quadrature physical variance is `tanh(Delta^2)/2`. The decoder absorbs the known deterministic contraction by rescaling with `cosh(Delta^2)`, so the envelope contribution in reference-lattice coordinates is
\[
\sigma_{\mathrm{env}}^2 = \cosh^2(\Delta^2)\frac{\tanh(\Delta^2)}{2} = \frac{\sinh(2\Delta^2)}{4}.
\]
Numerically: `Delta=0.20`: `t=0.0400`, `cosh(t)=1.00080011`, `sinh(2t)/4 = 0.02002134` (`sigma_env = 0.14149678`); `Delta=0.30`: `t=0.0900`, `cosh(t)=1.00405273`, `sinh(2t)/4 = 0.04524339` (`sigma_env = 0.21270495`).

**Pure-loss bosonic channel.** We use `a_out = sqrt(eta) a_in + sqrt(1-eta) e_vac`, `eta = 1-gamma`, with vacuum variance `1/2`. The output GKP spacing is `sqrt(eta)*sqrt(pi)/cosh(Delta^2)` and the quadrature variance is `eta*tanh(Delta^2)/2 + (1-eta)/2`. Rescaling the decoder by `cosh(Delta^2)/sqrt(eta)` to the reference lattice `sqrt(pi)*L_unit` gives the total per-quadrature variance
\[
\sigma_{\mathrm{tot}}^2 = \sigma_0^2 + \frac{\sinh(2\Delta^2)}{4}
  + \cosh^2(\Delta^2)\frac{\gamma}{2(1-\gamma)},\qquad \sigma_{\mathrm{eff}} = \frac{\sqrt{\sigma_{\mathrm{tot}}^2}}{\sqrt{\pi}},
\]
with `sigma0 = 0.25` (the primary Round 30 convention-G physical displacement noise). The loss variance factors `gamma/(2(1-gamma))` at `gamma=0.01,...,0.10` are `0.00505051, 0.01020408, 0.02083333, 0.03191489, 0.04347826, 0.05555556`.

**Logical error probability.** Sample `x ~ N(0, sigma_eff^2 I_d)` and decode to the nearest point of the unit-covolume lattice `L_unit` (`Z2`, `A2`, `D4_unit`, `E8`, `Leech`); the event is that the nearest lattice point is nonzero. This is the standard Gaussian displacement error model; the envelope and loss are Gaussian in the leading quadrature-width approximation, and all subsequent error probabilities are exact for that stated model. No tiny probability is claimed from zero direct events without an explicit Wilson upper bound or IS estimate. `sigma_eff` values on the grid: `Delta=0.20`: `0.166966, 0.171816, 0.181410, 0.190899, 0.200322, 0.209713`; `Delta=0.30`: `0.189516, 0.193830, 0.202438, 0.211038, 0.219654, 0.228305`; controls: ideal `0.141047`, envelope-only `0.162072 / 0.185191`.

## 2. H3A — direct Monte Carlo, N = 200,000 per cell

Exact decoders were re-validated: Leech integer basis determinant `2^36`, shell-2 count `196560` by exact enumeration, numba vs pure-Python exhaustive reference 0/60 mismatches, facet-decoder mismatches at `sigma_eff=0.170` with `N=200,000`: `Z2=0, A2=0, D4=0, E8=0`. Every cell below is `events; P_L; Wilson 95% CI`, each with **200,000** trajectories.

### Delta_env = 0.20

| lattice | gamma=0.01 | gamma=0.02 | gamma=0.04 |
|---:|---|---|---|
| Z2 | 1130; 5.650e-03; [5.33e-03,5.99e-03] | 1454; 7.270e-03; [6.91e-03,7.65e-03] | 2293; 1.146e-02; [1.10e-02,1.19e-02] |
| A2 | 745; 3.725e-03; [3.47e-03,4.00e-03] | 1080; 5.400e-03; [5.09e-03,5.73e-03] | 1785; 8.925e-03; [8.52e-03,9.35e-03] |
| D4_unit | 746; 3.730e-03; [3.47e-03,4.01e-03] | 1140; 5.700e-03; [5.38e-03,6.04e-03] | 2252; 1.126e-02; [1.08e-02,1.17e-02] |
| E8 | 437; 2.185e-03; [1.99e-03,2.40e-03] | 693; 3.465e-03; [3.22e-03,3.73e-03] | 1708; 8.540e-03; [8.15e-03,8.95e-03] |
| Leech | 31; 1.550e-04; [1.09e-04,2.20e-04] | 72; 3.600e-04; [2.86e-04,4.53e-04] | 329; 1.645e-03; [1.48e-03,1.83e-03] |

| lattice | gamma=0.06 | gamma=0.08 | gamma=0.10 |
|---:|---|---|---|
| Z2 | 3445; 1.723e-02; [1.67e-02,1.78e-02] | 4960; 2.480e-02; [2.41e-02,2.55e-02] | 6855; 3.427e-02; [3.35e-02,3.51e-02] |
| A2 | 2669; 1.334e-02; [1.29e-02,1.39e-02] | 3981; 1.990e-02; [1.93e-02,2.05e-02] | 5524; 2.762e-02; [2.69e-02,2.83e-02] |
| D4_unit | 3745; 1.872e-02; [1.81e-02,1.93e-02] | 5875; 2.937e-02; [2.86e-02,3.01e-02] | 8371; 4.186e-02; [4.10e-02,4.27e-02] |
| E8 | 3416; 1.708e-02; [1.65e-02,1.77e-02] | 6059; 3.029e-02; [2.96e-02,3.11e-02] | 9741; 4.870e-02; [4.78e-02,4.97e-02] |
| Leech | 1326; 6.630e-03; [6.28e-03,7.00e-03] | 3635; 1.818e-02; [1.76e-02,1.88e-02] | 8380; 4.190e-02; [4.10e-02,4.28e-02] |

### Delta_env = 0.30

| lattice | gamma=0.01 | gamma=0.02 | gamma=0.04 |
|---:|---|---|---|
| Z2 | 3247; 1.623e-02; [1.57e-02,1.68e-02] | 4043; 2.022e-02; [1.96e-02,2.08e-02] | 5323; 2.661e-02; [2.59e-02,2.73e-02] |
| A2 | 2511; 1.256e-02; [1.21e-02,1.31e-02] | 2919; 1.460e-02; [1.41e-02,1.51e-02] | 4307; 2.153e-02; [2.09e-02,2.22e-02] |
| D4_unit | 3469; 1.734e-02; [1.68e-02,1.79e-02] | 4221; 2.110e-02; [2.05e-02,2.17e-02] | 6229; 3.114e-02; [3.04e-02,3.19e-02] |
| E8 | 3099; 1.550e-02; [1.50e-02,1.60e-02] | 4051; 2.025e-02; [1.96e-02,2.09e-02] | 6617; 3.309e-02; [3.23e-02,3.39e-02] |
| Leech | 1158; 5.790e-03; [5.47e-03,6.13e-03] | 1859; 9.295e-03; [8.88e-03,9.73e-03] | 4385; 2.193e-02; [2.13e-02,2.26e-02] |

| lattice | gamma=0.06 | gamma=0.08 | gamma=0.10 |
|---:|---|---|---|
| Z2 | 7167; 3.583e-02; [3.50e-02,3.67e-02] | 9042; 4.521e-02; [4.43e-02,4.61e-02] | 11139; 5.570e-02; [5.47e-02,5.67e-02] |
| A2 | 6048; 3.024e-02; [2.95e-02,3.10e-02] | 7763; 3.882e-02; [3.80e-02,3.97e-02] | 9702; 4.851e-02; [4.76e-02,4.95e-02] |
| D4_unit | 8816; 4.408e-02; [4.32e-02,4.50e-02] | 11991; 5.996e-02; [5.89e-02,6.10e-02] | 15610; 7.805e-02; [7.69e-02,7.92e-02] |
| E8 | 10424; 5.212e-02; [5.12e-02,5.31e-02] | 15578; 7.789e-02; [7.67e-02,7.91e-02] | 21164; 1.058e-01; [1.04e-01,1.07e-01] |
| Leech | 9242; 4.621e-02; [4.53e-02,4.71e-02] | 16620; 8.310e-02; [8.19e-02,8.43e-02] | 27548; 1.377e-01; [1.36e-01,1.39e-01] |

### Controls (outside the 60-point grid; also N = 200,000)

| scenario | lattice | events | P_L | Wilson 95% |
|---|---:|---:|---:|---|
| Ideal control D=0.00, g=0.00 | Z2 | 167 | 8.350e-04 | [7.18e-04,9.72e-04] |
| Ideal control D=0.00, g=0.00 | A2 | 67 | 3.350e-04 | [2.64e-04,4.25e-04] |
| Ideal control D=0.00, g=0.00 | D4_unit | 64 | 3.200e-04 | [2.51e-04,4.09e-04] |
| Ideal control D=0.00, g=0.00 | E8 | 13 | 6.500e-05 | [3.80e-05,1.11e-04] |
| Ideal control D=0.00, g=0.00 | Leech | 0 | 0.000e+00 | [0.00e+00,1.92e-05] |
| Envelope control D=0.20, g=0.00 | Z2 | 819 | 4.095e-03 | [3.82e-03,4.38e-03] |
| Envelope control D=0.20, g=0.00 | A2 | 529 | 2.645e-03 | [2.43e-03,2.88e-03] |
| Envelope control D=0.20, g=0.00 | D4_unit | 547 | 2.735e-03 | [2.52e-03,2.97e-03] |
| Envelope control D=0.20, g=0.00 | E8 | 265 | 1.325e-03 | [1.17e-03,1.49e-03] |
| Envelope control D=0.20, g=0.00 | Leech | 10 | 5.000e-05 | [2.72e-05,9.20e-05] |
| Envelope control D=0.30, g=0.00 | Z2 | 2805 | 1.402e-02 | [1.35e-02,1.45e-02] |
| Envelope control D=0.30, g=0.00 | A2 | 2061 | 1.030e-02 | [9.87e-03,1.08e-02] |
| Envelope control D=0.30, g=0.00 | D4_unit | 2643 | 1.321e-02 | [1.27e-02,1.37e-02] |
| Envelope control D=0.30, g=0.00 | E8 | 2224 | 1.112e-02 | [1.07e-02,1.16e-02] |
| Envelope control D=0.30, g=0.00 | Leech | 621 | 3.105e-03 | [2.87e-03,3.36e-03] |

All direct batch checks are in the output (`maxdev/expSE` column, lines 50–124); no direct batch ratio exceeded the expected spread except ordinary maxima (all <= 2.92).

## 3. H3A — importance-sampling refinement and exact loss thresholds

IS uses the unbiased estimator `p = mean(w * 1_err)` with `w = (tau/sigma)^d exp(-||x||^2/2 (1/sigma^2 - 1/tau^2))`, proposal `N(0,tau^2 I_d)`, `N_IS=200,000` per `(Delta,lattice)`. The first-Δ control (`Delta=0`) and all 12 grid points per Δ reuse the same proposal sample and exact decoder indicator, so the 95% CI is `p +- 1.96 SE`; ESS is reported for every point in output lines 149–224. Key rare-event values:

- Ideal control Leech: direct `0/200,000` (Wilson upper bound `1.92e-05`), IS `1.314307e-07 +- 6.97e-09`, 95% CI `[1.18e-07,1.45e-07]`, ESS `6011`.
- `Delta=0.20, gamma=0`: Leech IS `5.146386e-05 +- 1.31e-06`, CI `[4.89e-05,5.40e-05]`, ESS `44817`; A2 `2.643702e-03 +- 4.48e-05`; E8 `1.307663e-03 +- 1.97e-05`.
- `Delta=0.20, gamma=0.01`: Leech IS `1.475089e-04 +- 3.34e-06`, CI `[1.41e-04,1.54e-04]`, ESS `63447`; A2 `3.703032e-03 +- 6.17e-05`; E8 `2.255061e-03 +- 3.25e-05`.
- `Delta=0.30, gamma=0`: Leech IS `3.164849e-03 +- 2.97e-05`, ESS `69279`; A2 `1.050229e-02 +- 1.22e-04`; E8 `1.110869e-02 +- 9.72e-05`.

**IS gain ratios (A2/L; positive ratio >1 means the multi-mode lattice suppresses error relative to A2).**

| scenario | Delta | gamma | E8/A2 | 95% CI | Leech/A2 | 95% CI | E8>=10? | Leech>=10? |
|---|---:|---:|---:|---|---:|---|---|---|
| Ideal control | 0.00 | 0.00 | 6.5104 | [6.17,6.87] | 3055.3756 | [2.74e+03,3.41e+03] | False | True |
| Envelope control | 0.20 | 0.00 | 2.0217 | [1.93,2.11] | 51.3701 | [48.4,54.6] | False | True |
| Envelope control | 0.30 | 0.00 | 0.9454 | [0.919,0.973] | 3.3184 | [3.22,3.42] | False | False |
| Grid | 0.20 | 0.01 | 1.6421 | [1.57,1.71] | 25.1038 | [23.8,26.5] | False | True |
| Grid | 0.20 | 0.02 | 1.3664 | [1.31,1.43] | 13.3460 | [12.7,14.1] | False | True |
| Grid | 0.20 | 0.04 | 1.0053 | [0.965,1.05] | 4.6682 | [4.45,4.89] | False | False |
| Grid | 0.20 | 0.06 | 0.7897 | [0.759,0.822] | 2.0582 | [1.97,2.15] | False | False |
| Grid | 0.20 | 0.08 | 0.6531 | [0.628,0.68] | 1.0888 | [1.04,1.14] | False | False |
| Grid | 0.20 | 0.10 | 0.5628 | [0.541,0.586] | 0.6655 | [0.636,0.696] | False | False |
| Grid | 0.30 | 0.01 | 0.8499 | [0.826,0.874] | 2.3190 | [2.25,2.39] | False | False |
| Grid | 0.30 | 0.02 | 0.7721 | [0.751,0.794] | 1.6843 | [1.64,1.73] | False | False |
| Grid | 0.30 | 0.04 | 0.6554 | [0.638,0.673] | 0.9831 | [0.957,1.01] | False | False |
| Grid | 0.30 | 0.06 | 0.5739 | [0.559,0.589] | 0.6434 | [0.627,0.66] | False | False |
| Grid | 0.30 | 0.08 | 0.5158 | [0.502,0.53] | 0.4626 | [0.451,0.475] | False | False |
| Grid | 0.30 | 0.10 | 0.4735 | [0.461,0.486] | 0.3596 | [0.35,0.369] | False | False |

**Exact loss-threshold localization (IS reweighting, root of `A2/L = 10` and `A2/L = 1`).**

- `Delta=0.20`, E8: `A2/E8 = 2.0217` at `gamma=0`, `0.5628` at `gamma=0.10`; **no `gamma >= 0` with a 10x advantage**. Complete crossing (`A2/E8=1`, E8 becomes worse) at **`gamma = 0.040388`**.
- `Delta=0.20`, Leech: `A2/Leech = 51.3701` at `gamma=0`, `0.6655` at `gamma=0.10`. **`gamma_10 = 0.025019`**; 4-batch (50k) roots `[0.025220, 0.025694, 0.024519, 0.024685]`, mean `0.025029`, sd `5.35e-04`, 95% CI `[0.024506, 0.025553]`. Complete crossing (`A2/Leech=1`) at **`gamma_1 = 0.083106`**.
- `Delta=0.30`, E8: `A2/E8 = 0.9454` at `gamma=0`; already worse than A2 at zero loss; no 10x region.
- `Delta=0.30`, Leech: `A2/Leech = 3.3184` at `gamma=0`; **no `gamma >= 0` with a 10x advantage**; complete crossing at **`gamma_1 = 0.039291`**.

**Falsification statement for H3A.** The hypothesis "4-mode E8 and 12-mode Leech maintain an order-of-magnitude advantage over 1-mode A2 under finite-energy damping and pure loss" is **falsified** for E8 at both `Delta_env` and for Leech at `Delta_env=0.30`; it is **not refuted** only for Leech at `Delta_env=0.20` with `gamma < 0.025019` (and for the ideal control). The physical mechanism is explicit in the model: the envelope adds a fixed per-mode variance `sigma_env^2` (0.0200 or 0.0452) and loss adds `cosh^2(Delta^2) gamma/(2(1-gamma))` per mode; because high-dimensional lattices have logical error dominated by the total `d`-dimensional Gaussian tail, this per-coordinate overhead overtakes their geometric packing advantage as `d` rises, and the E8 (8D) advantage collapses first, followed by Leech (24D).

## 4. H3B — exact Eichler orders and quaternary norm forms

**Algebras and orders (all exact in `B=(a,b)` with `i^2=a, j^2=b, k=ij`).**

- Level 14: `B=(-1,-1)` ramified at `{2,infty}` (discriminant 2). Maximal Hurwitz order `O = <1, i, j, h=(1+i+j+k)/2>`. Chosen Eichler order of level 7: `O_14 = <1, 7i, 3i+j, h>` in `O`-coordinates (index 7 in `O`); `det(G14) = 49/4 = 14^2/16`, confirmed exact.
- Level 15: `B=(-1,-3)` ramified at `{3,infty}` (discriminant 3). Maximal order `O = <1, i, (1+j)/2, (i+k)/2>`. Chosen Eichler order of level 5: `O_15 = <1, 5i, 3i+j, h=(1+i+j+k)/2>`; `det(G15) = 225/16 = 15^2/16`, confirmed exact.

**Right ideals and the two theta classes.** Exhaustive enumeration of integral right ideals of reduced norm 3 in `O_14` gave **4** ideals in **2 theta classes** (1 principal, 3 nonprincipal with identical theta). An independent norm-5 enumeration gave **6** ideals and the **same 2 theta series** (`True` in output). For `O_15`, norm-2 enumeration gave **3** ideals in **2 theta classes** (1 principal, 2 nonprincipal), and norm-7 enumeration gave **8** ideals and the **same 2 theta series** (`True`). Thus in both cases the class set has two theta types; the difference of the two ideal-class theta series is a cusp form and the sum is Eisenstein.

**Explicit LLL-reduced integer forms (`Q(x) = x^T G x`, `G` printed in output lines 284–320).**

Level 14:

\[
\begin{aligned}
Q_{14}^{(0)}(x) &= x_1^2+x_2^2+5x_3^2+5x_4^2-x_1x_2+x_1x_3-x_1x_4+4x_3x_4 \quad(\text{principal}),\\
Q_{14}^{(1)}(x) &= 2x_1^2+2x_2^2+3x_3^2+3x_4^2+2x_1x_2-2x_1x_3-2x_1x_4-2x_2x_3+3x_3x_4 \quad(\text{nonprincipal}).
\end{aligned}
\]

`Theta(Q14_0)(q) = 1+6q+0q^2+6q^3+6q^4+18q^5+18q^6+48q^7+...`;
`Theta(Q14_1)(q) = 1+0q+6q^2+18q^3+0q^4+18q^5+6q^6+42q^7+...`.
The first 15 differences `Theta(Q14_0)-Theta(Q14_1)` are `[6,-6,-12,6,0,12,6,-6,6,0,0,-12,-24,-6,0]`. The ratio set over all `n=1..30` with `f14(n) != 0` is the single value `{'6'}`, and `Theta(Q14_0)-Theta(Q14_1) == 6*f14` is **True for all 1<=n<=30**.

Level 15:

\[
\begin{aligned}
Q_{15}^{(0)}(x) &= x_1^2+x_2^2+4x_3^2+4x_4^2+x_1x_4-x_2x_3 \quad(\text{principal}),\\
Q_{15}^{(1)}(x) &= 2x_1^2+2x_2^2+2x_3^2+2x_4^2-x_1x_2+x_3x_4 \quad(\text{nonprincipal}).
\end{aligned}
\]

`Theta(Q15_0)(q) = 1+4q+4q^2+0q^3+12q^4+24q^5+...`;
`Theta(Q15_1)(q) = 1+0q+8q^2+4q^3+16q^4+20q^5+...`.
The first 15 differences are `[4,-4,-4,-4,4,4,0,12,4,-4,-16,4,-8,0,-4]`. The ratio set over `n=1..30` is `{'4'}`, and `Theta(Q15_0)-Theta(Q15_1) == 4*f15` is **True for all 1<=n<=30**.

**Why the constants are 6 and 4 (not forced to 1).** A theta series of an integral lattice has even coefficients at `n>=1` (pairing `x <-> -x`), while `f14` and `f15` have odd coefficients, so no difference of two lattice theta series can equal `f` itself. The exact constants are fixed by the principal class: `Theta(O_14)` has 6 units at `q` (`q^1` coefficient 6) while the nonprincipal theta has `q^1` coefficient 0 and `f14(1)=1`, forcing `c=6`; similarly `O_15` has 4 units (`q^1` coefficient 4) and the nonprincipal theta has `q^1` coefficient 0, forcing `c=4`. No normalization was applied to force 1, 2 or 4.

**Explicit Eisenstein cancellation.** Using PARI `mfeisenstein`, with `E(2,1,1)`, `E(2,1,Mod(1,m))` and `E(2,Mod(1,m),Mod(1,n))`:
\[
E_{14} = -24E(2,1,1)+48E(2,1,\mathrm{Mod}(1,2))-21E(2,\mathrm{Mod}(1,2),\mathrm{Mod}(1,7)),
\]
\[
E_{15} = -24E(2,1,1)+36E(2,1,\mathrm{Mod}(1,3))-10E(2,\mathrm{Mod}(1,3),\mathrm{Mod}(1,5)).
\]
Exact verification for `n=0..30`: `E14 == (Theta(Q14_0)+Theta(Q14_1))/2` with **0 mismatches**, and `E15 == (Theta(Q15_0)+Theta(Q15_1))/2` with **0 mismatches**. Hence
\[
\Theta(Q_{14}^{(0)})=E_{14}+3f_{14},\quad \Theta(Q_{14}^{(1)})=E_{14}-3f_{14},
\qquad
\Theta(Q_{15}^{(0)})=E_{15}+2f_{15},\quad \Theta(Q_{15}^{(1)})=E_{15}-2f_{15}.
\]
The shared Eisenstein series cancels exactly in both differences.

**Hecke multiplicativity and PARI.** For `f14` and `f15`: 59 coprime pairs `(m,n)` with `mn <= 30`, **0 violations** of `a(mn)=a(m)a(n)`; prime-square relations `a(p^2)=a(p)^2-p` for `p` not dividing the level and `a(p^2)=a(p)^2` for `p` dividing the level, **0 violations** (primes 2,3,5 checked); the same checks on `(Theta_0-Theta_1)/c` also have **0 violations**. PARI: `mfdim(mfinit([14,2],1))=1`, `mfdim(mfinit([15,2],1))=1`, `mfparams=[14,2,1,y,t-1]` / `[15,2,1,y,t-1]`, and `mfcoefs` vs the eta products through `n=30` have **0 mismatches** for both levels. The eta coefficient lists `q^1..q^30` are printed in output lines 280–283.

## 5. Proved/exact, numerical, falsified

**Exact / symbolic (no floating-point tolerance).**
- H3A decoders and validation: exact nearest-lattice decisions; Leech integer basis determinant `2^36` and exact shell-2 count `196560`; numba vs pure-Python exhaustive reference `0/60`; facet-equivalence `0/200,000` at `sigma_eff=0.170` for Z2, A2, D4, E8.
- H3B: exact Hilbert/Gram determinants `49/4` and `225/16`; exhaustive right-ideal enumeration (`4` norm-3 and `6` norm-5 ideals for level 14; `3` norm-2 and `8` norm-7 ideals for level 15); exact theta identities `Theta(Q14_0)-Theta(Q14_1)=6f14` and `Theta(Q15_0)-Theta(Q15_1)=4f15` for all `1<=n<=30`; exact Eisenstein decompositions through `n=30`; exact Hecke checks; PARI `mfcoefs` through `n=30`.

**Numerical only.**
- H3A Monte Carlo probabilities, Wilson 95% intervals, IS estimates and ESS, batch deviations, and the threshold roots. All use the exact decoders and float64 Gaussian sampling with recorded deterministic seeds (`SEED_BASE=20261231`); the IS 95% intervals use normal-approximation `p +- 1.96 SE` with `N_IS=200,000` and reported ESS.

**Falsified / negative.**
1. The 4-mode E8 order-of-magnitude advantage over 1-mode A2 is **false** at every tested `(Delta_env, gamma_loss)`; maximum IS E8/A2 is `1.6421` (and even the ideal control is `6.5104x`).
2. The 12-mode Leech order-of-magnitude advantage is **false** at `Delta_env=0.30` for every `gamma >= 0` (ratio at `gamma=0` is `3.3184`) and **false** at `Delta_env=0.20` for `gamma >= gamma_10 = 0.025019` (95% CI `[0.024506,0.025553]`).
3. "Multi-mode gain persists at large loss" is **false**: at `Delta=0.20, gamma=0.10`, Leech/A2 is `0.6655` and E8/A2 is `0.5628`; at `Delta=0.30, gamma=0.10`, Leech/A2 is `0.3596` and E8/A2 is `0.4735`.
4. The assertion that a quaternary norm-form difference can equal `f14` or `f15` itself is **false** by theta parity; the exact multiples are `6 f14` and `4 f15`.

## 6. Caveats, errata, output map and reproduction

- **Base noise convention.** The directive does not fix the base pure-displacement noise; we use `sigma0=0.25`, the primary Round 30 convention-G value. The exact formulas for `sigma_tot^2` and `sigma_eff` are given in §1, so any other `sigma0` can be substituted; the absolute probabilities and the numerical `gamma_10` shift accordingly.
- **Envelope/loss convention.** We use photon-number damping `exp(-Delta^2 n)` (exact Mehler width `sigma_env^2 = sinh(2 Delta^2)/4` after the deterministic `cosh(Delta^2)` decoder rescaling) and standard pure loss with vacuum variance `1/2`. The Gaussian-width model neglects exponentially small envelope tail truncation; loss and envelope variances are combined in quadrature. This convention is stated explicitly because the baseline audit notes that the directive's `Delta_env`/loss conventions were undefined.
- **Statistics.** All 60 grid cells had at least 31 direct events (minimum: Leech at `Delta=0.20, gamma=0.01`, `31/200,000`); the only zero-event direct cell is the ideal-control Leech cell (`0/200,000`, Wilson upper bound `1.92e-05`), for which the IS estimate is `1.314e-07 +- 6.97e-09` (ESS 6011). Direct-vs-IS ratio estimates differ only within the stated Monte Carlo errors (`mean |z|=0.80`, `max |z|=3.02` over 72 points with >=20 direct events); IS is used for the refined ratio and threshold claims.
- **H3B exactness.** The explicit forms are LLL-reduced representatives; a unimodular change of basis leaves every theta series unchanged (verified in the script by recomputing `theta_qform` after LLL). The forms have half-integer Gram entries but integer polynomial coefficients (`x_i x_j` cross terms are `2G_ij`).
- **Output map (351 lines).** H3A model lines 10–37; decoder validation 39–45; direct MC 47–124; direct-MC gain ratios 126–142; IS refinement 144–244; threshold localization 246–259; H3A verdict 261–265; H3B setup/forms 267–330; H3B Eisenstein/Hecke/PARI 331–347; final verdict and runtime 344–351.
- **Reproduce:**
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round31_gkp_lossy.py \
  > experiments/output_round31_gkp_lossy.txt
```
Runtime 185.88 s on this machine (exit 0). All files written are under `~/newmath`; `/home/raver1975/lean` was read-only and untouched.
