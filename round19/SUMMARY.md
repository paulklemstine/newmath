# Round 19 — summary: mean-square `T^{165/119+ε}`, full residue zero-sum to 60 zeros, Maass asymptotic/statistics, number-field unweighted `X^{1/2}`, colored MZV module formula

**Date:** 2026-12-30. **Work:** five agents; all files under `~/newmath/`; `~/lean` untouched
(clean `git status`). Reports in `round19/`; scripts/outputs in `experiments/` with prefix
`round19`. New Lean blueprint `~/newmath/lean/round19-blueprint.md` (no `~/lean` changes).

## 0. Headline box

1. **Mean-square improved to `T^{165/119+ε}`** (`meansquare-3.md`, `165/119≈1.38655`),
   unconditional, improving Round 18's `T^{3/2}log^4T`. Uses cluster/bin decomposition and
   Zhai pointwise `F(u)≪u^{23/146}log^{315/146}u`, local shell bound
   `N(I)≤C(√X/T+X^{23/146}log^{315/146}X)`, and Zhai `L²` `∫_1^M|F|²≪M^{5/4}log^4M`,
   optimized at `X=T^{292/119}`. General formula for `θ≥(β−1)/2`:
   `λ(θ,β)=1+θ/(θ+3/2−β)`; below, `λ=4/3`.
   Transfer: `Z_Δ` inherits `T^{165/119+ε}` on `Re s=1/4`; Perron unweighted exponent
   `211/568≈0.3715`, still worse than Zhai `127/616`. Remaining obstruction: weighted local
   shell bound `N_j≪T^ε` (square-root cancellation in local crossing counts); no standard
   method closes it.
2. **Rigorous `C_c^∞` zero-sum theorem completed, 60 zeros** (`zero-sum-2.md`). Complete
   residue bookkeeping: `1/2,1/3`; scaled `ρ/4`; `m`-poles; removable zero at `1/4`;
   analytic `s=0` with `Z_Δ(0)=-3/8`; trivial-zero poles `−n/2` (negative even integers are
   zeros of `Z_Δ`); negative `A`-poles `−m/3`, `gcd(m,6)=1`. Arbitrary negative powers valid
   for fixed shifts `c_1=−N−δ` (remainder `O_{w,N}(X^{-N})`); infinite
   `Re s→−∞` still needs extra growth control. `m`-sum absolutely convergent via
   `|1/ζ(4iτ_m)|≪|τ_m|^{-1/2}log|τ_m|`. Direct `A(ρ_j/4)` extended to **60 zeros**, all
   nonzero (`j=41..60` new). Three genuine `C_c^∞` bumps: first 60 zeros explain
   `97.4–99.1%` of normalized variance, RMS `0.0082–0.0092`; 40→60 reduces RMS only by
   factors `1.09–1.16`, consistent with extrapolated zero tail + `m`-sum. Triangular weight:
   including `Z_Δ(0)` gives 60-zero RMS `0.00586`, corr `0.9893`, variance `98.82%`;
   omitting gives RMS `0.03825`, corr `0.9203`.
3. **Maass asymptotic theorem and statistics** (`maass-3.md`). Conditional smoothed
   Mellin/Perron theorem for `S_{d,m}(X)` with `W_m(y)=(1−y)^m`, exact pole residues
   `R_1/d`, `ρ_j/d`, coefficients `a_j^{(d,m)}`, precise `d`-scaling; separated unconditional
   Selberg/Mayer inputs from vertical-growth/simple-zero/residue-convergence hypotheses.
   Computed five new Mayer roots/residues `j=11..15` and near-degenerate pair `j=34,35`
   (`|ResQ|≈4.62,4.43` at `Δr=0.0064`). Verified `d=1,2,3` smoothed Fourier/pole
   reconstruction (`m=3`: `R²≈0.99`) and amplitude/phase predictions through `j=6`.
   Parity-resolved GOE/GUE/Poisson tests, permutation tests, residue-gap analysis; limited
   by 50-eigenvalue sample and empirical unfolding.
4. **Number-field rational-scale unweighted analysis** (`numberfield-2.md`). Under family-384
   ERH + GRH⇒Lindelöf for Hecke/class-group L-functions:
   `|P_0(σ+it)|≪t^{p(σ)+ε}`, `p(σ)=n(max(0,1/2−σ)+max(0,1/2−3σ))`. For quadratic fields,
   Perron exponent minimum **1/2** under ERH+Lindelöf (3/5 convexity), proving
   `N(X)=R_1 X+3R_{1/3}X^{1/3}+O_ε(X^{1/2+ε})`. The `X^{1/8+ε}` obstruction is numerator
   growth at `Re s=1/8`: `t^{n(1/2−4δ)}→t^{n/2}=t^1`; reciprocal `1/L_K(4s,χ)` contributes
   only `t^ε`. Smoothed `X^{1/8+ε}` remains valid. Extended to 12 fields
   (`D=-15,-20,-23,-31,-39,-47,-71,-120,5,8,12,40`), 81 scaled-zero residues all nonzero
   (`min|Qhat|=0.35969`, `min|Res|=9.929e-3`); exact constants
   `R_1=κ_K h^{-2}Σ_χ L_K(3,χ)/L_K(4,χ)`,
   `R_{1/3}=κ_K(3h²)^{-1}Σ_χ L_K(1/3,χ)/L_K(4/3,χ)`. Formalization blueprint
   `lean/round19-blueprint.md`: `ArtinTransport` linking Hilbert class field files to
   recovered formal L-series + `HeckeArtinLData` interface.
5. **Level-2 MZV structure corrected and formula found** (`multiple-6.md`). Fixed Round-18
   weight-12-only reduction constants; weight-16 reductions now match KMT exact values to
   `≤10^{-96}`. Weight 12: true relation dimension **24** (value space dim **7**), colored
   DS rank 15, cusp +2=17, valid Hirose interior relation +1=**18**, leaving **6 explicit new
   relations** beyond DS+cusp+Hirose. Weight 16 (D=8): true relation dimension **34**; DS
   rank21, DS+cusp24, DS+cusp+Hirose25, leaving **9** beyond known; selected 15 `W_p(2)` rows
   true rank **6** and relation dim **9** (correcting Round18's rank14; Round18 LLL vector
   lies in known DS+cusp+Hirose span), all nine corrected exact relations listed.
   General formula verified for `D=4..14`:
   - true relation dimension `5D−6`;
   - extra beyond DS+cusp `2D−2−⌊D/2⌋`;
   - extra beyond DS+cusp+Hirose `2D−3−⌊D/2⌋`.

## 1. Details / tables

### Mean-square III (`meansquare-3.md`)

- Exact (OD-T)/(CL-T) statements with constants; kernel bound constant `7+4log(1+Tlog X)`;
  arithmetic structure `r(Δ)≤d_4(Δ)≪Δ^ε`, `Δ(gp,gq)=g^4Δ(p,q)`, local-shell lemma.
- Numerics up to `T=10^6`: cluster ratio `1.556→1.332`, `max N_j≤17`, spikes
  `N(h)≈4D^{1/4}`; signed OD via NUFFT up to `T=40000`; `β=5/4` stable to `U=10^{11}`.
- Transfer: `Z_Δ` inherits `T^{165/119+ε}` on `Re s=1/4`; Perron exponent `211/568≈0.37148`
  (still above Zhai `127/616`); Hardy convexity floor `24/73`; weighted averaged theorem
  unchanged.
- Exact remaining obstruction: weighted local shell bound `N_j≪T^ε`, equivalently square-root
  cancellation in local crossing counts; no standard method closes it.

### Zero-sum II (`zero-sum-2.md`)

- Residue list exhaustive (see headline); no separate `1/s` for `C_c^∞` weights; negative
  even integers zeros via Au order-≥2 vanishing; negative odd/half-integer poles included.
- Arbitrary negative powers for fixed shifts; infinite negative formula needs extra growth.
- `m`-sum absolute convergence via zeta reciprocal bound.
- 60 zeros (new cache `experiments/round19_extra_cache.json`); 3 bumps; triangular formula
  includes `Z_Δ(0)`; caveats about non-`C_c^∞` integrability and pole at `s=-1`.

### Maass III (`maass-3.md`)

- Conditional smoothed theorem `S_{d,m}(X)` with exact residues/coefficients/scaling; inputs:
  Selberg/Mayer roots and residues unconditional/numerical; vertical growth/simplicity/
  residue convergence conditional.
- New roots/residues `j=11..15`; near-degenerate pair `j=34,35`; `R²≈0.99` for `m=3`;
  parity spacing/two-point tests; sample caveats.

### Number-field II (`numberfield-2.md`)

- Vertical growth exponents; unweighted `O(X^{1/2+ε})` under 384+Lindelöf; barrier at 1/8.
- 12 fields, 81 nonzero residues; constants `R_1,R_{1/3}`; special values
  `P_0(0),P_0(1/4),P_0(1/2)`; exact genus L-values to 50 digits; blueprint
  `lean/round19-blueprint.md`.

### Multiple VI (`multiple-6.md`)

- Weight12 true relation dim24, value rank7; DS15, cusp+2, Hirose+1 ->18; six new explicit.
- Weight16 true relation dim34; DS21, cusp24, Hirose25; nine new; 15 selected rows rank6,
  relation dim9; all nine corrected relations listed.
- Formula `5D-6`, `2D-2-floor(D/2)`, `2D-3-floor(D/2)` verified `D=4..14`.

## 2. Corrections to earlier rounds

- **Round-18 mean-square:** `T^{3/2}log^4T` improved to `T^{165/119+ε}`; no unweighted
  improvement beyond Zhai.
- **Round-18 multiple-5:** weight-12 reduction constants fixed; weight-16 reductions match
  KMT to `≤10^{-96}`. D=8 selected rows true rank6/relation dim9, not rank14; Round18 LLL
  vector is in known DS+cusp+Hirose span. New formula for relation dimensions and extras.
- **Round-18 zero-sum:** `O_w(X^{-1/6})`/`O_w(X^{-1/3+ε})` improved to arbitrary negative
  powers for fixed shifts; full residue bookkeeping including all negative poles; 60 zeros.
- **Round-18 Maass signal:** smoothed theorem formulated and tested; near-degenerate pair
  `j=34,35` found; conditional status explicit.
- **Round-18 number-field:** unweighted ceiling `X^{1/2+ε}` under ERH+Lindelöf derived;
  scaled `X^{1/8+ε}` remains smoothed-only.

## 3. Round 20 recommendations

1. **Mean-square `T^{1+ε}`:** prove weighted local shell bound `N_j≪T^ε` (or a bound beating
   `165/119`); explore more local shell arithmetic / incidence; maybe combine with cusp/E8
   models; if possible derive unconditional `O(X^{1/4+ε})`? (Recall unweighted from T^{1+ε}
   gives 1/4; still target.)
2. **MZV module:** prove the six weight-12 and nine weight-16 new relations; find general
   period-polynomial/modular generating mechanism for the `5D-6` count; perhaps formulate
   level-2 MZV dimension theorem; extend to D=16.
3. **Maass theorem:** remove conditional vertical-growth/simplicity assumptions using
   Selberg trace formula/functional equation; compute more eigenvalues/residues; perhaps
   identify near-degenerate pair as symmetry; test GUE/GOE properly with larger sample.
4. **Number-field:** explore whether a mean-square bound on lines `Re s=1/8+δ` can be proved
   from Hecke moments; compute more fields/residues; write formal blueprint into Lean project
   under `~/newmath/lean/` (not `~/lean`).
5. **Zero-sum formula:** prove infinite `Re→−∞` growth control or formulate canonical entire
   completion; numerically test negative residue contributions; keep exact 60-zero data.
6. **Update papers/README with Round-19 results** (`paper/round19-addendum.md`), proofread,
   and maintain all files under `~/newmath`.
