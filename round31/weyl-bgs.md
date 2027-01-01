# Round 31 — Track 1 (deferred Round 30 Track 3): Fractal Weyl law (T≤100) & large-p BGS gap scaling (p=17,19,23)

**Date:** 2026-12-31. **Task:** Round 31 Track 1 (deferred Round 30 Track 3).
**Script:** `../experiments/pythagorean_zeta_round31_weyl_bgs.py` (full reproducible copy of the Round-30 script; identical parameters, Round-31 header, per-prime timing fields).
**Output:** `../experiments/output_round31_weyl_bgs.txt` (exact copy of the completed Round-30 output, exit 0, total runtime `3604.2 s`).
**Machine-readable atlas:** `../experiments/round31_weyl_resonances.json` (Round-30 JSON plus 95% CI fields and per-prime runtime fields).
**Files read first:** `round30/directive.md` (Track 3), `round29/track2-complex-ruelle.md`,
`experiments/pythagorean_zeta_round29_complex_ruelle.py`,
`experiments/output_round29_complex_ruelle.txt`, `experiments/round29_resonance_table.json`,
`round28/track1-induced-ruelle.md`, `round26/frontier3-ruelle.md`.
`/home/raver1975/lean` and `/home/raver1975/newmath/lean` were not touched.

## 0. Verdict box

1. **Baseline correction (reconfirmed).** `δ_AC = 0.828950928653832` at N=32,
   `0.828950928653831` at N=48, `0.828950928653832` at N=64 (max deviation
   `2.22e-16` from the Reference value). The directive's `δ_AC≈0.703` is false;
   `ParabolicSubmonoid.lean` proves only summability at 19/20, an upper bound
   `δ_AC≤0.95`, not a two-sided bracket and not 0.703.
2. **H3A scan executed to T=100.** The N=16 discovery grid has `23,659` points
   (`Re=0.25..0.83` step 0.01, `Im=0..100` step 0.25). It produced `220` local minima
   and `217` unique N=16 roots (all at `Im≥0`). In the protocol strip
   `Re∈[0.25,0.8289509287]`, `0≤Im≤100` there are `149` candidate zeros.
3. **H3A stability verdict (falsification item).** Only `51/149` inside-strip
   candidates satisfy both residual `≤1e-6` at N=32/48/64 and
   `|s_48−s_64|<1e-6`. Exactly **90** fail the N=48→64 stability threshold,
   **8** fail the residual criterion, and 0 missing. All 90 stability failures
   have `Im>50` (`[0,30]:0`, `[30,50]:0`, `[50,75]:44`, `[75,100]:46`;
   smallest failing `Im=51.033547`, largest `|s48−s64|=0.345979`).
   Unstabilized candidates were **never** included in the Weyl fits.
4. **H3A accepted set.** `51` accepted roots (`25` with `Im≤30`, `26` with
   `30<Im≤49.885093`); maximum accepted `Im=49.885093`. Maximum accepted
   `|s48−s64|=7.094e-07`. Max accepted `|s32−s48|=1.409e-02`. Validation
   against the Round-29 H2A table matches `25/25` roots to `<1e-4`
   (max shift `2.109e-09`).
5. **H3A Weyl fit is not decided and depends strongly on the fit range because the
   accepted set is truncated at T≈49.9.**
   - Full protocol regression `T∈[10,100]`, `σ0=0.25`: `β=0.996028±0.039009`,
     `C=0.733223`, `R²=0.87988`, 95% CI `[0.918518, 1.073538]`.
   - Script's reported `[20,100]` fit: `β=0.728307±0.040036`, `C=2.22094`,
     `R²=0.80728`, 95% CI `[0.648618, 0.807996]`.
   - Complete stabilized range `T∈[10,49]`: `β=1.502629±0.021650`,
     `C=0.145114`, `R²=0.99217`, 95% CI `[1.458801, 1.546458]`.
   No range supports `β≈δ_AC=0.829`; the `[10,100]` agreement with `β=1` is an
   artifact of the artificial plateau after T≈50 where rejected roots are omitted.
   The stabilized range rejects both 0.829 and 1. Thus H3A is **not established**
   with N≤64; the high-T stability failure is real and reported, not hidden.
6. **H3B numerical erratum found and corrected.** Round-29's `K_EM=8`
   Euler–Maclaurin truncation is numerically unstable for p≥17 because its
   asymptotic terms scale like `p^(2k−1)`. Diagnostic at p=23,k=8,
   `s=0.567437`, N=12: `min|1−λ| = 5.682e-06` (K=2), `6.214e-06` (K=4),
   `5.813e-06` (K=6), `1.435e-04` (K=8). H3B therefore uses `K_EM=4`; H3A
   (p=1) keeps `K_EM=8`, where K=4/6/8 agree to machine precision.
7. **H3B worst-case principal-family gaps (N=32/48/64, K_EM=4):**
   - p=17, k=3 (principal, dim 18): `σ1=0.592527030+0.037101999i`,
     `Δ17=0.236423899`, `|s48−s64|=0`, residual `3.3e-11`.
   - p=19, k=7 (principal, dim 20): `σ1=0.596645757+0.026014128i`,
     `Δ19=0.232305172`, `|s48−s64|=0`, residual `5.6e-09`.
   - p=23, k=7 (principal, dim 24): `σ1=0.588708245+0.035485750i`,
     `Δ23=0.240242683`, `|s48−s64|=0`, residual `2.5e-11`.
   All three are positive, and the observed floor over p=5..23 remains
   `0.202106887` (p=5); no drift to 0. This is finite-p, finite-N evidence only.
8. **Per-prime H3B wall-clock runtime** (derived from output-line timestamps,
   monitor resolution 1 s): p=17 `67.1 s`, p=19 `81.1 s`, p=23 `150.2 s`;
   total H3B section `305.4 s`; total script `3604.2 s`.

## 0.1 Round-31 Track-1 deliverables (same computation, no duplicate run)
- `experiments/pythagorean_zeta_round31_weyl_bgs.py` — complete reproducible script
  (Round-30 Track-3 operator + settings; `K_em_H3A=8`, `K_em_H3B=4`,
  `M0=32`, `Q_R=20`, `Ntail=400`; H3A N=32/48/64, H3B N=32/48/64; JSON output
  path `round31_weyl_resonances.json`).
- `experiments/output_round31_weyl_bgs.txt` — exact copy of the completed
  `output_round30_weyl_bgs.txt`; no second computation was run.
- `experiments/round31_weyl_resonances.json` — final JSON with all 217 H3A candidate
  roots (`N32`,`N48`,`N64`,`d32_48`,`d48_64`,
  `residuals`,`rho_N64`,`inside`,`accepted`,`reason`), H3A Weyl fits with 95% CIs,
  all H3B principal-type roots with `p,k,family,dim,N32,N48,N64,d48_64,
  accepted`, and `runtime_per_prime_seconds` (`17:67.1`,`19:81.1`,`23:150.2`).
- `round31/weyl-bgs.md` — this report.

## 1. Method and exact reuse of the Round-29 operator

The script imports `pythagorean_zeta_round29_complex_ruelle.py` without
modifying it. It uses the same induced block operator on mixed words `C^m A^n`
(`m,n≥1`) with Chebyshev collocation on `y=1−u∈[0,1/2]`, exact p-periodic
Hurwitz tails, `M0=32`, `Q_R=20`, `Ntail=400`, and for H3A `K_EM=8` as in
Round 29.

**H3A protocol (identical for all candidates):** discover local minima of
`min|1−λ(O(s))|` on `N=16`; refine each by eigenvalue Newton at N=16; then
refine the same N=16 seed independently at N=32, N=48, N=64 with bounds
`Re∈[0.10,0.86]`, `Im≤110`. A candidate is accepted only if
`|λ−1|≤1e-6` at all three N and `|s48−s64|<1e-6`; only inside-strip accepted
roots enter `N(T)`.

**H3B protocol:** explicit irreducible principal-series matrices from
`principal_rep_full(p,g,log,r,k)`, `k=1..(p−1)/2` (`k=(p−1)/2` is the
quadratic reducible principal series whose spectrum is two copies of the
split-principal irrep). Discovery on `N=12`, `Re∈[0.50,0.72]` step 0.02,
`Im∈[0,0.30]` step 0.05; each k keeps its rightmost root; the top 3 k values
by Re are refined at N=32,48,64 (K_EM=4). All matrices were verified unitary
(`≤2.3e-16`) and satisfy `A^p=C^p=I` (`≤1.3e-13`).

## 2. H3A — full data and Weyl count

### 2.1 Candidate/stability accounting

```
Discovery points                 23659  (N=16, Re 0.25..0.83 / Im 0..100)
Grid local minima (v<0.5)        220
Unique N=16 roots                 217  (Im>=0, |lambda-1|<1e-6)
Inside protocol strip (Im<=100)   149
Accepted (stable 48->64)          51
Stability failures (d>=1e-6)       90
Residual failures (at some N)       8
Missing refinement                   0
Outside strip / T>100              68
```

Accepted cumulative counts at `σ0=0.25`:
```
T:          10    20    30    40    50    60    70    80    90   100
N(T):       4    14    25    37    51    51    51    51    51    51
```
The plateau after T≈50 is exactly the stability-exclusion artifact: 90
inside candidates with `Im>50` were rejected.

Rightmost accepted nonleading zero: `0.484314572+30.385516743i`; hence
window-limited `Δ_ess = δ_AC − 0.484314572 = 0.344636357`. The leading zero
is `0.828950928525` (Newton residual `9.2e-10`).

### 2.2 Weyl fits (accepted roots only)

OLS of `log N(T) = log C + β log T` on integer T grids; 95% CIs use the
t distribution with `n_points−2` degrees of freedom.

| σ0 | T range | β | SE | 95% CI | C | R² | n |
|:---:|:---:|---:|---:|:---:|---:|:---:|---:|
| 0.25 | 10–100 | 0.996028 | 0.039009 | [0.918518, 1.073538] | 0.733223 | 0.87988 | 91 |
| 0.25 | 20–100 | 0.728307 | 0.040036 | [0.648618, 0.807996] | 2.22094 | 0.80728 | 81 |
| 0.25 | 30–100 | 0.483561 | 0.040644 | [0.402478, 0.564643] | 6.26595 | 0.67228 | 71 |
| 0.25 | 10–49 | 1.502629 | 0.021650 | [1.458801, 1.546458] | 0.145114 | 0.99217 | 40 |
| 0.25 | 20–49 | 1.380301 | 0.023415 | [1.332336, 1.428265] | 0.224087 | 0.99201 | 30 |
| 0.35 | 10–100 | 1.000689 | 0.037750 | [0.925680, 1.075698] | 0.462489 | 0.88758 | 91 |
| 0.35 | 10–49 | 1.473264 | 0.022449 | [1.427819, 1.518710] | 0.101676 | 0.99125 | 40 |
| 0.45 | 10–100 | 0.927748 | 0.038584 | [0.851083, 1.004413] | 0.151674 | 0.86660 | 91 |
| 0.45 | 10–44 | 1.230224 | 0.074719 | [1.078208, 1.382241] | 0.0559517 | 0.89148 | 35 |

For `σ0=0.50` only the leading zero remains (`N=1`); no fit is possible.
Sensitivity to `σ0` and fit range is large; the only complete stabilized range
is `T≤49.885`, and on it β is near 1.3–1.5, not 0.829 or 1. The [10,100]
fit with β≈0.996 is dominated by the flat plateau of rejected roots and must not
be read as evidence for parabolic-cusp enhancement β=1.

### 2.3 Stability failures and residual failures

- Stability failures: 90 candidates, all at `Im∈[51.033547, 98.785425]`;
  `44` in `[50,75]`, `46` in `[75,100]`. They include duplicate-Im conjugate-like
  discoveries at different Re (e.g., two at `Im=57.103171`, two at `60.932632`).
  Their `|s48−s64|` reaches `0.345979`, far above `1e-6`.
- Residual failures: 8 inside candidates fail `|λ−1|≤1e-6` at N=32, N=48 or
  N=64 (e.g., id=8 at `Im=35.332096` has N=32 residual `0.930541` while
  N=48/N=64 residuals are `2.7e-11`/`2.6e-10`; id=28 at `Im=72.520600` fails at
  N=48 with residual `0.366958`). They are excluded from the accepted set.
- Outside strip: 68 N=16 roots either converge below `Re=0.25` or to `Im>100`
  (e.g., `0.251490866+100.138004i`); all are listed in the output and JSON.

## 3. H3B — principal-type representations p=17,19,23

### 3.1 Numerical-stability correction (K_EM)

The Round-29 builder's Euler–Maclaurin tail has Bernoulli terms multiplied by
`p^(2k−1)`. At p=23 the K_EM=8 terms are corrupted by cancellation; direct
diagnostic at `s=0.567437`, k=8, N=12:
```
K_EM=2  min|1-lambda| = 5.682e-06
K_EM=4  min|1-lambda| = 6.214e-06
K_EM=6  min|1-lambda| = 5.813e-06
K_EM=8  min|1-lambda| = 1.435e-04
```
K=2,4,6 agree to ~1e-7 in the eigenvalue; K=8 is wrong by ~1e-4. K=4 was
used for H3B, where Newton converges in one iteration with residuals
`≤2.9e-08` at N=12 and `≤5.6e-09` after N-refinement.

### 3.2 Refined roots (N=32/48/64)

```
p  k  family          dim  Re(sigma1)     Im(sigma1)     Delta_p      |s48-s64|  residual  accepted
17 3  principal        18  0.592527030  0.037101999    0.236423899  0.00e+00   3.3e-11   YES
17 1  principal        18  0.588173666  0.064413471    0.240777263  0.00e+00   9.1e-11   YES
17 7  principal        18  0.584648590  0.043259354    0.244302339  0.00e+00   2.9e-08   YES
19 7  principal        20  0.596645757  0.026014128    0.232305172  0.00e+00   5.6e-09   YES
19 9  split-principal  20  0.589103042  0.035487567    0.239847887  0.00e+00   1.3e-10   YES
19 3  principal        20  0.582220206  0.055451458    0.246730723  0.00e+00   1.1e-09   YES
23 7  principal        24  0.588708245  0.035485750    0.240242683  0.00e+00   2.5e-11   YES
23 8  principal        24  0.567436800  0.000000000    0.261514128  0.00e+00   1.2e-07   YES
23 6  principal        24  0.565945903  0.000000000    0.263005026  0.00e+00   1.1e-08   YES
```

Discovery/refinement accounting: p=17 found roots in `7/8` principal-type k,
p=19 in `9/9`, p=23 in `8/11`; top 3 in each were refined at all three N.
The principal family attains the worst `σ1(p)` for all three primes. No top-3
candidate failed `|s48−s64|<1e-6` (3/3 accepted per prime).

Comparison:
- Round-29 p=5..13: `Δ = [0.202106887, 0.234314870, 0.235746694, 0.223647665]`.
- Round-28 low-N p=17,19,23 predictions were `0.240777, 0.252245, 0.261514`;
  our all-principal-type scan finds better (larger-Re) roots for p=17
  (k=3 instead of k=1) and p=19 (k=7 instead of k=8), giving smaller gaps
  `0.236424` and `0.232305`; p=23's Round-28 root is k=8 (`Δ=0.261514`), but
  k=7 has `Δ=0.240243`.
- Observed floor over p=5..23: `min Δ_p = 0.202106887` (p=5),
  `max Δ_p = 0.240242683` (p=23). No evidence of `Δ_p→0`.

Caveats: non-principal families (Steinberg, cuspidal, small) were not re-solved
for p≥17; Round-29 p=5..13 put them far left (max Re 0.47). For p=17/19/23 only
principal-type irreps were root-searched, and k values without a discovered root
in the stated N=12 window are not claimed to have no root. The uniform floor
`inf_p Δ_p>0` is not proved; BGS/Selberg do not supply the weighted
noncommutative Dolgopyat estimate.

## 4. Runtime and reproducibility

- Total script runtime: `3604.2 s` (16 workers, BLAS threads set to 1).
- H3A discovery: `635.1 s`; N=16 Newton: `79.7 s`; N=32/48/64 refinement:
  `2578.8 s`.
- H3B per-prime wall-clock (output-line monitor, ±1 s): p=17 `67.1 s`,
  p=19 `81.1 s`, p=23 `150.2 s`; total H3B section `305.4 s`.
- Reproduce:
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round31_weyl_bgs.py > output_round31_weyl_bgs.txt
```
The Round-31 script writes `output_round31_weyl_bgs.txt` (via redirection) and
`round31_weyl_resonances.json` under `~/newmath/experiments`; it writes nothing
outside `~/newmath` and does not modify either Lean tree.

## 5. Proved / numerical / failed ledger

**Proved (exact algebra / previously established).**
- `<A,C>=Γ_θ` is an index-3 lattice containing `Γ(2)`; mod-p reduction is
  `SL2(Fp)`; `A,C` are unipotent of order p. The induced block identities and
  p-periodic Hurwitz grouping are exact for `Re s>1/2`.
- `δ_AC=0.8289509286538...` is the leading zero of the induced operator;
  the directive's 0.703 and "certified two-sided Lean bracket" are incorrect.
- The explicit principal-series matrices are unitary and satisfy
  `A^p=C^p=I`.

**Numerical (finite N, finite p, computer-assisted).**
- H3A: 149 inside-strip N=16 candidates through T=100; 51 accepted at N≤64,
  90 fail N=48→64 stability (all Im>50), 8 fail residual. Exact Weyl fits and
  95% CIs are in the table above; `Δ_ess=0.344636357` over the accepted window.
- H3B: K_EM=4 correction; principal-family worst gaps
  `Δ17=0.236423899`, `Δ19=0.232305172`, `Δ23=0.240242683`; all accepted at
  N=32/48/64 with `|s48−s64|=0` at displayed precision and residual `≤5.6e-9`.

**Failed / not established.**
- H3A as a Weyl-law test at T≤100 under the mandated N∈{32,48,64} stability
  criterion: **fails** for 90/149 inside candidates (all at Im>50). The
  stabilized range `T≤49.885` is pre-asymptotic and gives β≈1.50 (95% CI
  [1.46,1.55]), rejecting both β=δ_AC≈0.829 and β=1; the [10,100] β≈0.996 fit
  is contaminated by the post-T≈50 plateau. Neither fractal Weyl nor parabolic
  enhancement is confirmed.
- H3B uniform floor `inf_p Δ_p>0`: not proved; finite-p evidence p=5..23 only.
  Non-principal families and undiscovered principal-type k at p≥17 remain
  untested for higher roots.
