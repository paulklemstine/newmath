# Round 33 Track 3 — Affine SL2(Z)⋉Z² super-approximation gap & Faure vertical band separation

**Date:** 2026-12-31 (Round 33). **Script:** `../experiments/pythagorean_zeta_round33_affine_faure.py` (1130 lines).
**Output:** `../experiments/output_round33_affine_faure.txt` (exit 0, 275 lines, total runtime `541.4 s`, 8 workers, BLAS threads 1).
**JSON:** `../experiments/round33_affine_faure.json`.
**Files read first:** `round33/directive.md` (Track 3, Part I), `round32/track1-phase-weyl.md`, `experiments/pythagorean_zeta_round32_phase_weyl.py`,
`experiments/round32_phase_weyl.json`, `experiments/output_round32_phase_weyl.txt`, `round31/weyl-bgs.md`, `round29/track2-complex-ruelle.md`,
`experiments/pythagorean_zeta_round29_complex_ruelle.py`, `round25/transfer-subtree-audit.md`, `round26/frontier3-ruelle.md`.
**Read-only check:** `/home/raver1975/lean` and `/home/raver1975/newmath/lean` were not modified; only the Round-33 files under
`~/newmath/experiments` (script, output, JSON) and this report were written.

## 0. Verdict box

1. **Exact setup / non-degeneracy.** Lift `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]` with `t_A=(1,0)`,
   `t_C=(0,1)` (`t_B=(1,1)`). Exhaustive search over `F_p^2` finds **no common fixed point** of `(M_A,t_A),(M_C,t_C)` (nor of the
   three-generator system) for `p in {5,7,11,13}`. The nonzero dual character orbit is a **single orbit** of size `p^2-1`
   (`24,48,120,168`), so `sigma1^aff(p,xi)` is independent of `xi!=0`; the block translations mod `p` span `F_p^2` (rank 2).
2. **H3A main result.** Every accepted winner was refined independently at `N=24,32,40` and satisfies `|s32-s40| <= 1.443e-15 < 1e-6`,
   `|lambda-1| <= 4.648e-12 <= 1e-6`:
   - `p=5`: `sigma1^aff=0.292266825041+9.657515828925i`, `Delta_5^aff=0.105806179622` (`|s32-s40|=2.220e-16`).
   - `p=7`: `sigma1^aff=0.266944413027+8.262808842995i`, `Delta_7^aff=0.131128591636` (`|s32-s40|=1.443e-15`).
   - `p=11`: `sigma1^aff=0.227011627148+0.483890500504i`, `Delta_11^aff=0.171061377515` (`|s32-s40|=7.216e-16`).
   - `p=13`: `sigma1^aff=0.225968025534+9.824461678133i`, `Delta_13^aff=0.172104979129` (`|s32-s40|=8.327e-16`).
   **All four gaps are strictly positive; the minimum is `0.105806179622` at `p=5`; the gaps do not shrink to 0 as `p` grows**
   (they rise to `0.172104979129` at `p=13`). The hypothesis “strictly positive and bounded away from 0 as `p` grows” is
   **numerically supported** for `p in {5,7,11,13}` in the scanned box `Re in [0,0.40], Im in [0,10]`; it is not a theorem
   (finite primes, finite `N<=40`, box-limited).
3. **Falsification — N cross-validation: PASS.** All 16 refined candidates (top 4 per prime) are accepted at `N=24,32,40`; maximum
   `|s32-s40|` over all 16 is `7.775e-15`, maximum residual `4.648e-12`.
4. **Falsification — coboundary null control: PASS.** With `v0=(1,2)`, `t_A^null=(-1,-1)`, `t_C^null=(4,0)`, the exact identity
   `t_w=(M_w-I)v0` holds on all four blocks; the common fixed point is `-v0=(p-1,p-2) mod p`; at `s=delta_N`, `|lambda-1| <=
   7.333e-15` for every `p` and `N in {24,32,40}`, hence **`Delta_p^aff=0` to machine precision** (`max |Delta_null|=0.000e+00`).
5. **Erratum — literal fixed-`xi` scalar twist fails the null control.** Using `exp(2*pi*i*(xi.t_w)/p)` on a single fixed `xi`
   without the dual action `xi -> M_w^{-T} xi` is not gauge invariant under `t_g -> t_g+(M_g-I)v0`. Its coboundary null control
   gives `Delta_lit = 0.021261, 0.004409, 0.005013, 0.004419 > 0` for `p=5,7,11,13`, never 0. The gauge-covariant block operator
   on the character orbit carries the same branch weight with `xi=xi_in` and satisfies the null control exactly.
6. **H3B — Faure vertical band separation: FALSIFIED in the stated direction.** `W_AC` has the much cleaner vertical band gap:
   max empty vertical strip in `Re` is `0.344636356921` (`W_AC`) vs `0.024150428455` (`W_no_run`); normalized by `delta`,
   `0.415750010` vs `0.060668340`. Top gaps `delta - max_{nonleading} Re` are `0.344636357050` vs `0.022640151355`.
   `W_AC` has 49 resonances with `Re<=0.484315` and an isolated leading resonance at `0.828951`; `W_no_run` has 16 resonances
   filling `Re in [0.252538,0.375433]` with its leading resonance only `0.022640` away.

## 1. Exact definitions and conventions

**Generators.** On `u in [0,1]`, `F_M(u)=(c+du)/(a+bu)` for `M=[[a,b],[c,d]]`: `F_A=1/(2-u)` (`M_A=[[2,-1],[1,0]]`, `det=+1`),
`F_B=1/(2+u)` (`M_B=[[2,1],[1,0]]`, `det=-1`), `F_C=u/(1+2u)` (`M_C=[[1,2],[0,1]]`, `det=+1`), with `F_{M1 M2}=F_{M1}\circ F_{M2}`.

**Affine lift.** `(M,t): v -> M v + t` on `Z^2`, composition `(M1,t1)(M2,t2)=(M1 M2, t1+M1 t2)`. `W_no_run` is the 4-state SFT
forbidding `A^3,C^3`, induced on blocks `w=A^n C^m`, `m,n in {1,2}`; exact integer table (main `t_A=(1,0)`, `t_C=(0,1)`;
null `t_g=(M_g-I)v0`, `v0=(1,2)`):
```
M_w = M_A^n M_C^m,   t_w = t_{A^n} + M_A^n t_{C^m},
t_{A^n} = sum_{j=0}^{n-1} M_A^j t_A,   t_{C^m} = sum_{j=0}^{m-1} M_C^j t_C.
(m,n)   M_w                  t_w main   t_w null (v0=(1,2))   t_w=(M_w-I)v0
(1,1)   [[2,3],[1,2]]       [0,0]       [7,3]                  True
(1,2)   [[3,4],[2,3]]       [1,0]       [10,6]                 True
(2,1)   [[2,7],[1,4]]       [3,2]       [15,7]                 True
(2,2)   [[3,10],[2,7]]      [5,3]       [22,14]                True
```
Null coboundary from `v0=(1,2)`: `t_A^null=(-1,-1)`, `t_C^null=(4,0)`, `t_B^null=(3,-1)`.

**Common fixed points mod p** (exhaustive search over `F_p^2`):
```
p     main(A,C)   main(A,B,C)   null coboundary(A,C)   -v0 mod p
5     []          []            [(4,3)]                 (4,3)
7     []          []            [(6,5)]                 (6,5)
11    []          []            [(10,9)]                (10,9)
13    []          []            [(12,11)]               (12,11)
```
Main lift: no common fixed point mod `p`. Null lift: common fixed point `-v0=(p-1,p-2) mod p`, as expected.

**Affine-twisted transfer operator.** For functions `f(x,v)` on `[0,1] x F_p^2`, the Ruelle transfer operator with inverse
branches `(F_w(x), g_w(v))`, `g_w(v)=M_w v+t_w`, is `(L_s f)(x,v)=sum_w D_{n,m}(x)^{-2s} f(F_w(x), g_w(v))`, where
`D_{n,m}=nA_m+B_m`, `A_m=1+u(2m-1)`, `B_m=1+2mu`. Fourier transforming in `v`,
`hat f(x,xi)=sum_v f(x,v) exp(-2*pi*i*xi.v/p)`, gives the gauge-covariant block operator
```
(hat L_{s,xi} hat f)(x, xi_out)
  = sum_{m,n in {1,2}} D_{n,m}(x)^{-2s}
      exp(2*pi*i*(xi_in . t_w)/p) hat f(F_{A^n C^m}(x), xi_in),
xi_in = M_w^{-T} xi_out.
```
The branch weight is exactly `exp(2*pi*i*(xi.t_w)/p)` evaluated at the input character `xi=xi_in`, matching the directive. The
`xi=0` sector is the untwisted Round-32 operator `L_{s,1}`; at `s=delta(W_no_run)` it has eigenvalue 1. For `p in {5,7,11,13}`,
`<M_A,M_C> mod p = SL2(F_p)` and all `p^2-1` nonzero characters form one orbit under `xi -> M_w^{-T} xi` (verified
`24/24, 48/48, 120/120, 168/168`), so `sigma1^aff(p,xi)` is the same for every `xi != 0`. The affine gap is
```
Delta_p^aff = delta(W_no_run) - max_{xi!=0} sigma1^aff(p,xi),
delta(W_no_run) = 0.3980730046629834 (Round-32 adopted; N=24/32/40 values
0.39807300466298307, 0.39807300466298323, 0.398073004662983).
```

**Coboundary gauge identity.** For `t_g=(M_g-I)v0`, induction gives `t_w=(M_w-I)v0`. With `G_xi=exp(2*pi*i*xi.v0/p)`:
`G_xi / G_{M_w^{-T}xi} = exp(2*pi*i*(xi-M_w^{-T}xi).v0/p) = exp(2*pi*i*(M_w^{-T}xi).t_w/p)`, so
`tilde L(t)=G tilde L(0) G^{-1}` is conjugate to the linear lift `t=0`. The linear lift fixes `v=0`; the coboundary lift fixes
`v=-v0`; its delta function is invariant and eigenvalue 1 occurs at `s=delta`, giving `Delta=0`.

**Why the literal scalar twist fails.** On a single fixed `xi` without the `xi -> M_w^{-T}xi` coupling,
`(L^{lit}_{s,xi} f)(x)=sum_w D_{n,m}^{-2s} exp(2*pi*i*(xi.t_w)/p) f(F_w(x))`; under `t_g -> t_g+(M_g-I)v0` its weight changes
by `exp(2*pi*i*xi.(M_w-I)v0/p)`, not identically 1. The null translations' `t_w` span `F_p^2` (rank 2 at all four primes), so
no nonzero `xi` makes the twist trivial.

## 2. Numerical method

- **Discretization.** Chebyshev-Lobatto collocation on `y=1-u in [0,1/2]` from `pythagorean_zeta_round32_phase_weyl.py`, 4 blocks
  `(m,n) in {1,2}^2`, dimension `(N+1)(p^2-1)`: `216, 432, 1080, 1512` at `N=8` and `984, 1968, 4920, 6888` at `N=40` (`p=5,7,11,13`).
- **Eigenvalues and roots.** `scipy.sparse.linalg.eigs(which='LM')` with deterministic `v0` (`default_rng(1)`) for the top `k`
  eigenvalues; Newton on `lambda(s)=1` with `h=1e-5`, `maxstep=0.05`, tracking the eigenvalue closest to 1.
- **Discovery.** `N=8`, `Re in [0.00,0.40]` step `0.01`, `Im in [0.00,10.00]` step `0.05` (`8,241` points per prime), `k=4`, local
  minima of `min|1-lambda| < 0.30`, each refined by Newton at `N=8`.
- **Cross-validation.** Top 4 roots per prime refined independently at `N=24,32,40`; accepted iff `|lambda-1| <= 1e-6` at all
  three `N` and `|s32-s40| < 1e-6`.
- **Discovery counts** (local minima, seeds, unique `N=8` roots): `p=5: 28,28,24`; `p=7: 24,24,22`; `p=11: 47,47,29`;
  `p=13: 79,79,27`. No scan evaluation returned NaN.

## 3. H3A results

### 3.1 Winners (independently cross-validated at N=24,32,40)

| p | `Re sigma1^aff` | `Im sigma1^aff` | `Delta_p^aff` | `Delta/delta` | `|s32-s40|` | max residual |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.292266825041 | 9.657515828925 | 0.105806179622 | 0.265795918 | 2.220e-16 | 4.648e-12 |
| 7 | 0.266944413027 | 8.262808842995 | 0.131128591636 | 0.329408400 | 1.443e-15 | 7.713e-14 |
| 11 | 0.227011627148 | 0.483890500504 | 0.171061377515 | 0.429723632 | 7.216e-16 | 3.142e-15 |
| 13 | 0.225968025534 | 9.824461678133 | 0.172104979129 | 0.432345266 | 8.327e-16 | 8.358e-15 |

All 16 refined candidates are accepted (`max |s32-s40|=7.775e-15`, `max residual=4.648e-12`); no candidate with `Re` above a
winner was rejected.

### 3.2 High-Im winners, low-Im runners-up, and Round-32 BGS comparison

The winners for `p=5,7,13` lie at `Im=9.6575, 8.2628, 9.8245`, near the top of the `Im in [0,10]` box; only `p=11` has its
winner at low `Im=0.4839`. Rightmost resonances in the low-Im part still give positive gaps: `p=5` `0.274149725451+1.688565758579i`
(`Delta=0.123923279`); `p=7` `0.264238633823+1.137192273764i` (`Delta=0.133834371`); `p=11` the winner (`Delta=0.171061378`);
`p=13` `0.223671965428+1.829341792979i` (`Delta=0.174401039`). The `Im<=10` box is a real limitation: no claim is made for `Im>10`
(the high-Im winners show that higher-`Im` resonances can be more to the right than near-real ones).

| p | BGS `Delta_p` (Round 32) | affine `Delta_p^aff` (this work) | affine/BGS |
|---:|---:|---:|---:|
| 5 | 0.126680966 | 0.105806180 | 0.835 |
| 7 | 0.099447425 | 0.131128592 | 1.318 |
| 11 | 0.073074301 | 0.171061378 | 2.341 |
| 13 | 0.082270579 | 0.172104979 | 2.092 |

The affine gap is smaller than the BGS gap at `p=5` but larger for `p>=7`; the minimum affine gap (`0.105806`) is comparable to the
minimum BGS gap (`0.073074`). Both families are strictly positive over the tested primes.

## 4. Falsification controls

### 4.1 N cross-validation: PASS
Every reported affine resonance is accepted at `N=24,32,40`; per-winner `|s32-s40| <= 1.443e-15` and residuals `<= 4.648e-12`.

### 4.2 Coboundary null control: PASS
With `t_A^null=(-1,-1)`, `t_C^null=(4,0)` (from `v0=(1,2)`), the common fixed point is `-v0=(p-1,p-2) mod p` and
`t_w=(M_w-I)v0` exactly on all four blocks. At `s=delta_N`:

| p | N | `|lambda-1|` at `delta_N` | `Delta_null` |
|---:|---:|---:|---:|
| 5 | 24 / 32 / 40 | 3.331e-15 / 6.662e-15 / 7.333e-15 | 0.0 / 0.0 / 0.0 |
| 7 | 24 / 32 / 40 | 3.997e-15 / 5.107e-15 / 3.556e-15 | 0.0 / 0.0 / 0.0 |
| 11 | 24 / 32 / 40 | 2.674e-15 / 1.831e-15 / 2.391e-15 | 0.0 / 0.0 / 0.0 |
| 13 | 24 / 32 / 40 | 5.108e-15 / 4.887e-15 / 4.443e-15 | 0.0 / 0.0 / 0.0 |

Maximum `|lambda-1|` at `delta_N` is `7.333e-15`, so `Delta_null=0` for all 12 `(p,N)` cases. The linear lift `t=0` (common fixed
point `(0,0)`) gives `|lambda-1|` in `2.232e-15..5.554e-15` at `N=40`. The required null result `Delta_p^aff=0` is reproduced.

### 4.3 Literal fixed-`xi` scalar twist: FAILS the null control (erratum)
Scan at `N=8` over all `xi != 0` (`Re in [0,0.40]` step 0.02, `Im in [0,8]` step 0.20), top `xi` refined at `N=24`:

| p | null max-`xi` | `Re sigma1` (`N=24`) | `Delta_lit` (null) | main max-`xi` `Delta_lit` |
|---:|---:|---:|---:|---:|
| 5 | (1,0) | 0.376811609421 | 0.021261395 | 0.002431674 |
| 7 | (3,6) | 0.393664489881 | 0.004408515 | 0.003258987 |
| 11 | (9,10) | 0.393060113712 | 0.005012891 | 0.000673197 |
| 13 | (10,3) | 0.393653960792 | 0.004419044 | 0.001157545 |

The literal scalar twist never produces `Delta=0` for coboundary translations, so it violates the directive's null requirement. The
correct object is the gauge-covariant block operator on the whole character orbit: its branch weight is
`exp(2*pi*i*(xi_in.t_w)/p)` (the directive's formula with `xi=xi_in`), and it passes the null control exactly. As a convention
check, the opposite sign convention (phase `exp(-2*pi*i*(xi_out.t_w)/p)`, forward fibre action `g_w^{-1}`) gives for `p=5` the
winner `0.292850012202+9.654882739373i` (`Delta=0.1052230`, `N=32/40` agree to `1e-15`), a `~6e-4` shift with the same
positive-gap conclusion.

## 5. H3B — Faure vertical band separation

**Data.** `H1A.accepted_unique_roots` of `round32_phase_weyl.json` (stabilized: `|s48-s64|<1e-6`, residual `<=1e-6`), all in
`Im in [0,100]`. `W_no_run`: 17 roots, `Im in [0,64.132461]`; `W_AC`: 50 roots, `Im in [0,49.885093]`.

**Operational Faure criterion.** Resonances organize in vertical bands in the complex `s`-plane; a clean vertical band gap is an open
vertical strip `{Re s in (a,b)}` free of resonances over the whole `Im` window. We measure the largest empty `Re` interval and the
top gap `delta - max_{nonleading} Re(s)` separating the leading resonance at `Re=delta` from the rest.

| metric | `W_no_run` | `W_AC` |
|---|---:|---:|
| `delta` | 0.398073004662983 | 0.828950928653832 |
| roots / nonleading | 17 / 16 | 50 / 49 |
| nonleading `Re` range | [0.252538193, 0.375432853] | [0.257425418, 0.484314572] |
| nonleading `Re` span | 0.122894660 | 0.226889153 |
| mean nonleading spacing | 0.008192977 | 0.004726857 |
| **top gap** `delta - max nonleading Re` | **0.022640151355** | **0.344636357050** |
| **max empty vertical strip** | **0.024150428455** | **0.344636356921** |
| max empty strip / `delta` | 0.060668340 | 0.415750010 |
| top gap / `delta` | 0.056874370 | 0.415750010 |
| max empty gap / mean spacing | 2.947699 | 72.910251 |

The largest empty strip for `W_no_run` is `[0.351282425, 0.375432853]` (an internal gap between nonleading resonances); its leading
resonance at `0.398073` is only `0.022640` above the next one. For `W_AC` the largest empty strip is `[0.484314572, 0.828950929]`,
isolating the leading resonance.

**Im-window control.** `W_AC` stops at `Im=49.885` because Round 32 rejected 90 high-`Im` candidates as unstable; `W_no_run`
reaches `Im=64.132`.

| window | `W_no_run` n / max gap / top gap | `W_AC` n / max gap / top gap |
|---:|---|---|
| `Im<=30` | 7 / 0.034597 / 0.022640 | 25 / 0.355511 / 0.355511 |
| `Im<=40` | 8 / 0.034597 / 0.022640 | 37 / 0.344636 / 0.344636 |
| `Im<=49.885` | 11 / 0.034597 / 0.022640 | 50 / 0.344636 / 0.344636 |
| `Im<=100` | 17 / 0.024150 / 0.022640 | 50 / 0.344636 / 0.344636 |

The conclusion is unchanged in every common window. `Im`-bin counts (width 10, `0-10,...,90-100`):
`W_no_run=[2,3,1,1,4,4,1,0,0,0]`, `W_AC=[4,10,11,12,13,0,0,0,0,0]`. `Re`-bin counts
`[0.25,0.30),[0.30,0.35),[0.35,0.40),[0.40,0.45),[0.45,0.50),[0.50,0.80),[0.80,0.85)`:
`W_no_run=[8,5,4,0,0,0,0]`, `W_AC=[6,11,13,12,7,0,1]`.

**Verdict.** H3B's hypothesis that `W_no_run` has a cleaner vertical resonance band gap than parabolic `W_AC` is **FALSIFIED**.
`W_AC` is cleaner by ~14x in absolute gap (`0.344636` vs `0.024150`) and ~7x normalized (`0.415750` vs `0.060668`). Caveats:
unequal accepted `Im` ranges (`49.885` vs `64.132`) and finite sample sizes (50 vs 17); the common-window check and top-gap metric
corroborate the conclusion.

## 6. Reproduce

```
cd ~/newmath/experiments
python3 pythagorean_zeta_round33_affine_faure.py > output_round33_affine_faure.txt
```
The script reads `round32_phase_weyl.json` and imports `pythagorean_zeta_round32_phase_weyl.py` from `~/newmath/experiments`; it
writes only `output_round33_affine_faure.txt` and `round33_affine_faure.json`. JSON top-level keys: `script, date, python, numpy,
cpus, workers, inputs, settings, blocks, common_fixed_points, orbits, H3A, null_control, literal_scalar_twist, H3B,
runtime_seconds, verdicts`.
