# Round 31 Track 4 — 3-aperture Generation-N=2 2D open Helmholtz cavity vs matched-width single aperture and Pollicott–Ruelle gaps

**Date:** 2026-12-31.
**Script:** `experiments/round31_cavity_3aperture_2d.py` (exit 0, 202.0 s).
**Output:** `experiments/output_round31_cavity_3aperture_2d.txt` (216 lines).
**JSON:** `experiments/round31_cavity_3aperture_2d.json`.
**Files read first:** `round31/directive.md` (Track 4, Part I), `round30/track5-cavity-benchtop.md`, `experiments/round30_cavity_ruelle_benchtop.py`, `experiments/round30_cavity_ruelle_sweep.json`, `experiments/output_round30_cavity_ruelle_benchtop.txt`, `round29/track5-acoustic-2d.md`, `experiments/round29_acoustic_lossy_2d.py`, `round29/track2-complex-ruelle.md`, `experiments/round29_resonance_table.json`, `round30/SUMMARY.md`.
`/home/raver1975/lean` was never modified (`git -C /home/raver1975/lean status --short` is empty, 0 lines).

## 0. Verdict box

1. **H4A — FALSIFIED as stated.** Replacing the single `w_B=1/6` aperture by the three Generation-N=2 deleted Berggren B-gaps `1/20, 1/6, 1/15` gives a converged N=48 decay-rate gap `G_max=0.07901` (`G_lead=3.422e-04`). This is **60.91% away** from the nearest PR gap (`Δ_5=0.202106887`), so it still does not reproduce any Pollicott–Ruelle gap. Against the matched-total-width single-aperture control (`w_tot=17/60`), which gives `G_max=0.09685` (`G_lead=1.790e-05`), the 3-aperture cavity is **worse** in minimum PR proximity: `60.91%` vs `52.08%`. It is closer than the old `w_B=1/6` baseline (`66.12%`) but only because that baseline has a smaller total aperture.
2. **Decay-gap shift at matched total width.** `G_max(3-ap) − G_max(matched single) = 0.07901 − 0.09685 = −0.01784` (`−18.42%`); `G_max04` shifts by the same `−0.01784`; `G_lead` shifts by `+3.243e-04` (`3.422e-04` vs `1.790e-05`). Versus single `w_B=1/6`: `G_max` shift `+0.01054` (`+15.40%`).
3. **Partial reduction of finite-size drift versus the matched single control, but no genuine suppression.** The 3-aperture N36/N48 `G_max` discrepancy is `6.253%` vs `15.586%` for the matched single control, and its PML drift is `0.00%` vs `0.27%`; however the `k_max=14→18` control still changes 3-aperture `G_max` by a factor **×8.46** (`0.07901→0.66811`) and `G_max04` by `20.9%`, while the matched single control changes `G_max` by ×12.27 and `G_max04` by `0.0%`. Finite-size/window artifacts therefore remain dominant in both cavities; the 3-aperture geometry does not suppress them in any absolute sense.
4. **No PR-gap tracking from multi-scale escape.** Across the 5-scale sweep (`λ∈{0.6,0.8,1.0,1.2,1.4}`, N=48 converged) the 3-aperture `G_max` is monotone in aperture scale (Spearman `ρ=+1.000`, `p=1.40e-24`; Pearson `r=+0.9440`, `p=0.0158`), while the matched single control is less monotone (Spearman `ρ=+0.700`, `p=0.188`; Pearson `r=+0.780`, `p=0.120`). But a PR gap is a constant independent of aperture scale, so this improves only smoothness against aperture size, not correlation with the PR spectrum; the maximum 3-aperture `G_max` over the sweep (`0.15790` at `λ=1.4`) still falls `21.9%` below `Δ_5`.
5. **Solver, passivity and convergence checks pass.** Closed Neumann square max relative error `0.00254`; zero resonances with `Im k>0` at N=36/N=48 for every geometry (0 positive-Im out of 19–23 raw each); time-domain energy decreases monotonically for both the 3-aperture and matched single cavities; Round-30 `w_B=1/6` N=48 table reproduced with max `|Δk|/|k|=4.696e-13` and identical `G_max=0.06847`.
6. **Round-31 Weyl atlas absent at run time.** `experiments/round31_weyl_resonances.json` did not exist when the run completed, so the PR reference set is the seven values from `round29_resonance_table.json` plus the Round-26 finite-window values. The script auto-detects and extracts gap-like values from `round31_weyl_resonances.json` if present on a later run.

## 1. Exact geometry, formulas and definitions

### 1.1 Generation-N=2 deleted B-gaps and placement

The N=2 interval partition of `[0,1]` has endpoints `[0, 1/5, 1/4, 1/3, 1/2, 3/5, 2/3, 1]`; the deleted B-type gaps are exactly:

| port | exact interval | exact width | decimal interval | decimal width |
|---:|---|---:|---|---:|
| 1 | `(1/5, 1/4)` | `1/20` | `(0.200000000, 0.250000000)` | `0.050000000` |
| 2 | `(1/3, 1/2)` | `1/6` | `(0.333333333, 0.500000000)` | `0.166666667` |
| 3 | `(3/5, 2/3)` | `1/15` | `(0.600000000, 0.666666667)` | `0.066666667` |
| **total** | | **`17/60`** | | **`0.283333333333`** |

Placement convention: the cavity is `[0,1]^2`; its top boundary `y=1` is identified with the IFS interval `x∈[0,1]`. The three B-gap intervals are cut directly into `y=1` and each opens into its own PML chimney above the aperture columns. The matched-total-width single-aperture control is width `17/60` centred at `x=5/12` (the midpoint of the middle B-gap), i.e. exact `[11/40, 67/120] = [0.275000000, 0.558333333]`. The Round-30 baseline is `[1/3,1/2]` (`w_B=1/6`). All geometry widths are constructed with `fractions.Fraction`; script assertions verify `1/20+1/6+1/15 = 17/60` and that the matched single aperture has exactly the same total width.

### 1.2 FV Helmholtz/PML solver (generalised from Round 30)

Cell-centred finite volumes on an `N×N` cavity grid plus chimney columns, `h=1/N`. Unknowns at `((i+1/2)h,(j+1/2)h)`. For a union of apertures `A ⊂ [0,1]` on `y=1`, the top-face aperture weight of column `i` is `f_i = |[(ih),(i+1)h] ∩ A| / h`; the cavity-to-chimney flux is multiplied by `f_i`. Thus the aperture measure is exact even for endpoints not on cell faces (`Σ_i f_i h = |A|`; the output prints `aperture overlap N48 = 0.283333333` for both 3-aperture and matched single controls). PML stretching in chimney columns:

```
s_y(y) = 1                              for y <= 1
s_y(y) = 1 + i*sigma*((y-1)/d_pml)^2   for 1 < y <= 1 + d_pml,  t=(y-1)/d_pml
K u = k^2 M u,   M = diag(s_y),   K = positive 5-point stiffness for -Δ
```

Dirichlet termination at the chimney top `y = 1+d_pml`; zero-flux Neumann on all rigid walls. Production: `N=48, dN=24, sigma=8.0, d_pml=0.5, nk=30, nshifts=8, 2.5<Re k<14, -3<Im k<0.05`; convergence check: `N=36, dN=18, sigma=6.0`. Retained resonances have `Re k>0`, `Im k<0`; decay rate `γ=-Im k`, `Q=Re k/(2γ)`. A N=48 resonance is accepted only if the nearest N=36 resonance satisfies `|k_48−k_36|/|k_48| < 0.02`.

Gap observables on accepted N=48 resonances sorted by `γ_(1)≤…≤γ_(n)`:
```
G_lead  = γ_(2) - γ_(1)
G_max   = max_j (γ_(j+1) - γ_(j))
G_max04 = max consecutive gap restricted to γ <= 0.4
```

### 1.3 Pollicott–Ruelle reference gaps

From `experiments/round29_resonance_table.json`:
`δ_AC = 0.828950928653832`, rightmost nonleading p=1 zero `Re s = 0.473439861640`, `Δ_ess = δ_AC − 0.473439861640 = 0.355511067013` (recomputed identically, diff `0.00e+00`). Principal `SL2(Fp)` family gaps `Δ_p = δ_AC − max Re σ1(p)`:

| PR gap | value | source |
|---|---:|---|
| `Δ_5` | `0.202106887404` | Round-29 JSON, principal p=5 (`Re=0.62684404125`) |
| `Δ_13` | `0.223647665128` | Round-29 JSON, principal p=13 (`Re=0.605303263526`) |
| `Δ_7` | `0.234314870454` | Round-29 JSON, principal p=7 (`Re=0.5946360582`) |
| `Δ_11` | `0.235746694044` | Round-29 JSON, principal p=11 (`Re=0.59320423461`) |
| `Δ_AB` | `0.28093411` | Round-26 finite-window value (`round26/frontier3-ruelle.md`) |
| `Δ_ess` | `0.355511067013` | Round-29 JSON `H2A_essential_gap` |
| `Δ_AC` | `0.45666000` | Round-26 finite-window value |

`round31_weyl_resonances.json`: **NOT PRESENT at run time**; the script checked and printed this. If present, it recursively extracts numeric values whose JSON paths contain `delta`/`gap` with `0<value<2`, and adds them to the proximity set; no such values were available for this run.

**Operational definition of "correlation with the PR spectrum".** Each PR gap is a single constant independent of cavity geometry, so a Pearson/Spearman correlation between a physical gap series and a constant PR gap is mathematically undefined (zero variance of the reference). We therefore report (a) exact relative proximity `|Δ_PR − G_max| / Δ_PR` to every PR gap at each cavity, (b) exact decay-gap shifts between geometries, and (c) Pearson/Spearman correlations of `G_max`, `G_max04` and `G_lead` against aperture scale `λ` separately for the 3-aperture family `S(λ)` and the matched single family `C(λ)`. A PR-gap match would require proximity `<5%` (Round-30 convention).

## 2. Solver validation, passivity and convergence

- **Closed Neumann square (N=36):** first 6 FD `k² = [9.8633, 9.8633, 19.7267, 39.3783, 39.3783, 49.2416]` vs exact `π²(m²+n²) = [9.8696, 9.8696, 19.7392, 39.4784, 39.4784, 49.3480]`; max relative error `0.00254`.
- **Passivity (resonance sign):** for all three primary geometries at both N=48 and N=36, the count of retained resonances with `Im k>0` is **0** (e.g. A: 19 raw N48, 0 positive-Im; B: 23 raw N48, 0 positive-Im; C: 19 raw N48, 0 positive-Im).
- **Time-domain energy audit** (damped wave equation, N=36, `dt=0.008`, 2500 steps, sponge in chimney, initial Gaussian at `(0.35,0.35)`): energy decreases monotonically for both geometries (`PASS=True`). `E(t=2..20)` for 3-aperture: `1654.6 1247.6 928.9 700.6 573.9 486.9 434.4 379.3 335.8 303.7` (log-linear fit `gamma_eff=0.04625`); for matched single: `1771.4 1427.4 1165.4 937.6 797.2 707.1 628.4 609.7 558.6 518.4` (`gamma_eff=0.03361`).
- **Round-30 reproduction:** at single aperture `w_B=1/6`, N=48, all 19 Round-30 N=48 resonances are matched with max relative `|Δk|/|k| = 4.696e-13`; `G_max=0.06847` equals Round-30's `0.06847`.
- **Convergence:** see table below; A and C match 19/19 N=48 resonances within 2%; B matches 19/23 (the 4 rejected states are high-decay tail states).

## 3. Primary results (production N=48, N=36 convergence check)

| geometry | N48 unknowns | raw N48 | matched N48/N36 | max `|Δk|/|k|` | `G_lead` | `G_max` (`γ` interval) | `G_max04` | N36 `G_max` | N36/N48 diff |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A: 3-ap N=2 (1/20,1/6,1/15) | 2664 | 19 | 19/19 | `2.194e-3` | `3.422e-04` | `0.07901` (`0.10099,0.18001`) | `0.07901` | `0.07407` | `6.253%` |
| B: matched single `17/60` | 2640 | 23 | 19/23 | `1.199e-2` | `1.790e-05` | `0.09685` (`0.28457,0.38142`) | `0.09685` | `0.11194` | `15.586%` |
| C: single `w_B=1/6` (R30) | 2496 | 19 | 19/19 | `2.275e-3` | `1.845e-05` | `0.06847` (`0.19432,0.26279`) | `0.06847` | `0.06727` | `1.748%` |

Converged N=48 gammas (sorted):
- **A:** `0.01900 0.01934 0.02365 0.03141 0.03933 0.04722 0.08236 0.09134 0.10099 0.18001 0.18181 0.25566 0.26556 0.29155 0.29252 0.30145 0.31929 0.36830 0.37666`
- **B:** `0.00019 0.00021 0.00024 0.00047 0.00146 0.03219 0.03449 0.04547 0.06218 0.09136 0.17692 0.19398 0.21879 0.22154 0.26920 0.28457 0.38142 0.42945 0.43531`
- **C:** `0.00001 0.00003 0.00004 0.00015 0.00019 0.00029 0.00030 0.00817 0.02024 0.06414 0.10486 0.11640 0.11648 0.16195 0.16866 0.19354 0.19432 0.26279 0.30006`

### 3.1 PR proximity at each primary geometry

| geometry | min rel deviation of `G_max` from any PR gap | nearest PR gap | `G_max/Δ_PR` | verdict `<5%` |
|---|---:|---|---:|---|
| A: 3-aperture N=2 | **60.9061%** | `Δ_5=0.202106887` | `0.3909` | NO |
| B: matched single `17/60` | **52.0811%** | `Δ_5=0.202106887` | `0.4792` | NO |
| C: single `w_B=1/6` | **66.1232%** | `Δ_5=0.202106887` | `0.3388` | NO |

Full `G_max` relative deviations: for A: `Δ_5 60.91%`, `Δ_13 64.67%`, `Δ_7 66.28%`, `Δ_11 66.48%`, `Δ_AB 71.88%`, `Δ_ess 77.78%`, `Δ_AC 82.70%`. For B: `52.08%`, `56.70%`, `58.67%`, `58.92%`, `65.53%`, `72.76%`, `78.79%`. For C: `66.12%`, `69.39%`, `70.78%`, `70.96%`, `75.63%`, `80.74%`, `85.01%`.

## 4. Diffraction / finite-size stability: 3-aperture vs matched single control

Same numerical protocol and same total aperture width `17/60` for A and B.

| control metric | A: 3-aperture | B: matched single | A better than B? |
|---|---:|---:|---|
| N36→N48 `G_max` relative diff | `6.253%` | `15.586%` | YES |
| PML `(dN,σ)=(18,6)→(24,8)` `G_max` diff | `0.00%` | `0.27%` | YES |
| PML matched resonances / max `|Δk|/|k|` | `19/19`, `2.683e-4` | `19/22`, `6.732e-4` | YES (match count) |
| `k_max=14→18` `G_max` factor | **×8.46** (`0.07901→0.66811`) | **×12.27** (`0.09685→1.18802`) | numerically YES, both fail |
| `k_max=14→18` `G_max04` change | `20.9%` (`0.07901→0.06253`) | `0.0%` (`0.09685→0.09685`) | NO |
| raw N48 resonances at `k_max=18` | 34 | 34 | — |
| N48 resonances with `Im k>0` | 0 | 0 | — |

Interpretation: the 3-aperture geometry modestly improves the N36/N48 and PML agreement relative to the matched single control, but the decisive spectral-window test still changes `G_max` by a factor 8.46 and `G_max04` by 20.9% (worse than B's 0% on `G_max04`). This confirms the Round-30 diagnosis: the high-decay tail is dominated by finite-size/PML diffraction artifacts, and splitting the aperture into three ports does not eliminate them.

## 5. Scale sweep and Pearson/Spearman correlations

`S(λ)`: all three B-gaps scaled about their centres by `λ`; `C(λ)`: single aperture of width `λ·17/60` centred at `5/12`, same total width and same N=48/N=36 solver protocol. All values are N=48 converged resonances.

| `λ` | total width | `S` `G_max` | `S` `G_max04` | `S` `G_lead` | `C` `G_max` | `C` `G_max04` | `C` `G_lead` | shift `S−C` in `G_max` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.60 | 0.170000 | `0.03007` | `0.03007` | `3.614e-03` | `0.04948` | `0.04948` | `7.009e-05` | `−0.01941` (`−39.23%`) |
| 0.80 | 0.226667 | `0.06105` | `0.06105` | `4.300e-03` | `0.07662` | `0.07662` | `1.130e-04` | `−0.01557` (`−20.32%`) |
| 1.00 | 0.283333 | `0.07901` | `0.07901` | `3.422e-04` | `0.09685` | `0.09685` | `1.790e-05` | `−0.01784` (`−18.42%`) |
| 1.20 | 0.340000 | `0.08749` | `0.07840` | `3.033e-03` | `0.06765` | `0.06765` | `3.474e-04` | `+0.01984` (`+29.33%`) |
| 1.40 | 0.396667 | `0.15790` | `0.11475` | `4.601e-03` | `0.18750` | `0.18750` | `3.924e-05` | `−0.02959` (`−15.78%`) |

| observable | series | Pearson `r` | `p` | Spearman `ρ` | `p` |
|---|---|---:|---:|---:|---:|
| `G_max` | 3-aperture vs `λ` | `+0.944026` | `0.01576` | `+1.000000` | `1.404e-24` |
| `G_max` | matched single vs `λ` | `+0.780235` | `0.1195` | `+0.700000` | `0.1881` |
| `G_max` | 3-ap vs matched single | `+0.939625` | `0.01765` | `+0.700000` | `0.1881` |
| `G_max04` | 3-aperture vs `λ` | `+0.958602` | `0.01005` | `+0.900000` | `0.03739` |
| `G_max04` | matched single vs `λ` | `+0.780235` | `0.1195` | `+0.700000` | `0.1881` |
| `G_lead` | 3-aperture vs `λ` | `+0.065764` | `0.9163` | `+0.200000` | `0.7471` |
| `G_lead` | matched single vs `λ` | `+0.204749` | `0.7411` | `−0.100000` | `0.8729` |

Round-30 reference over its 7 single-aperture widths (N=48, from its JSON): `G_max` vs `w_B` Pearson `r=+0.959671` (`p=0.0006138`), Spearman `ρ=+0.964286` (`p=0.0004541`); `G_max04` Pearson `r=+0.951128` (`p=0.0009877`), Spearman `ρ=+0.964286` (`p=0.0004541`). The 3-aperture family is indeed more monotone in its own scale than the matched single control, but its `G_max` remains below the PR range at all tested scales (`max 0.15790` vs `Δ_5=0.202107`), while the matched single reaches `0.18750` at `λ=1.4` (only `7.2%` below `Δ_5`, still not a converged match across scale). No improvement in PR-gap correspondence is established.

## 6. Falsification ledger

| hypothesis / criterion | outcome |
|---|---|
| H4A: 3-aperture N=2 matching `(1/20,1/6,1/15)` reproduces a PR gap within 5% | **FALSIFIED**: `G_max=0.07901`; nearest PR gap `Δ_5=0.202106887`, relative deviation `60.91%` |
| H4A: multi-scale fractal escape improves PR correspondence vs matched-total-width single control `17/60` | **FALSIFIED**: min PR deviation A `60.91%` vs B `52.08%` (B closer) |
| H4A: multi-scale escape improves PR correspondence vs single `w_B=1/6` baseline | **PARTIAL / YES only vs C**: A `60.91%` vs C `66.12%`, but C has only 1/6 total width, not matched; A vs B shows the total-width effect dominates |
| H4A: multi-scale escape suppresses finite-size 2D diffraction artifacts | **NOT ESTABLISHED / FALSIFIED in absolute terms**: A is better than B on N36/N48 `G_max` diff (`6.25%` vs `15.59%`), PML `G_max` diff (`0.00%` vs `0.27%`) and kmax `G_max` factor (`×8.46` vs `×12.27`), but A's `G_max` still shifts ×8.46 under `k_max 14→18`, `G_max04` shifts `20.9%` (B `0.0%`), and all gaps remain far from PR values |
| Matched-width parity: total aperture exactly equal | **PASS** exact rationals: `1/20+1/6+1/15 = 17/60 = 11/40…67/120−11/40`; printed overlap `0.283333333` for both A and B at N=48 |
| Solver/passivity/convergence | **PASS**: closed square error `0.00254`; 0 positive-Im resonances; time-domain energy monotone decreasing; Round-30 `w_B=1/6` 19 resonances reproduced to `4.696e-13`; N36/N48 matches within 2% for A/C (19/19) and B (19/23) |

**Decay-gap shift summary:** at matched total width `17/60`, splitting the escape into three B-gap ports changes `G_max` by `−0.01784` (`−18.42%`) from `0.09685` to `0.07901`, `G_lead` by `+3.243e-04`, and makes the gap no closer to any Pollicott–Ruelle value than the single-port control (`60.91%` vs `52.08%` from `Δ_5`). The multi-scale fractal aperture is therefore **not** a successful PR-gap mechanism; the residual 2D diffraction/finite-window artifacts still dominate the decay-rate distribution.

## 7. Reproduction and artifacts

```bash
cd ~/newmath
python3 experiments/round31_cavity_3aperture_2d.py > experiments/output_round31_cavity_3aperture_2d.txt
```

The run is deterministic apart from wall-clock timings; it uses fixed sparse shift-invert parameters, exact rational geometry, N=48 production and N=36 convergence grids, and writes `experiments/round31_cavity_3aperture_2d.json`. Reported run: exit 0, 216 output lines, `Total runtime: 202.0 s`. `/home/raver1975/lean` was not modified.
