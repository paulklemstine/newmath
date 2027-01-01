# Round 24 — Critical assessment, corrected identities, and ML/GUE feasibility test

**Date:** 2026-12-31. **Scope:** read-only `~/lean`; all writes under `~/newmath` (prefix `round24`).
**Script:** `~/newmath/experiments/round24_ml_assessment.py`
**Output:** `~/newmath/experiments/output_round24_ml_assessment.txt` (run 74.9 s, exit 0).
**Inputs read:** `round24/paper-submitted.tex`, `round24/suggested-directions.md`,
`round13/scaled-zero-signal.md`, `round15/function-field-2.md`, `round18/maass-signal.md`,
`round12/lean-md-corpus.md`, `round23/audit-roadmap.md`, plus `README.md`, `paper/quarter-scaled-zeros-paper.md`,
`paper/rational-scale-principle-paper.md`, `experiments/pythagorean_zeta_experiments.py`, and the
`lean/berggren-zeta` statement (read only).

## 0. Bottom line

1. **The submitted paper's central algebraic bridge is wrong as written.** A single variable-scaling
   error (`s` vs `s/2`) propagates through the abstract, Theorem 3.1, Table 1, Proposition 4.1 and the
   spectral detector. Corrected, the primitive tree does **not** isolate `L(s,χ)` and does **not**
   cancel `ζ(s)`; the all-triples quotient is `ζ(s/2)`, not `ζ(s)`, and only an artificial
   square-scaled subset gives `ζ(s)`. The paper's numerical formulas differ from direct tree sums by
   factors of ~28 (α=1/2) and ~1000 (unscaled row 1).
2. **The external assessment is right to suspect these claims, but two of its own asides are wrong:**
   (i) it correctly flags the scaling/primitivity issues, but (ii) its suggestion that branches A and C
   might have spectral radius >1 is false in this Berggren matrix convention: `ρ(A)=ρ(C)=1`
   (parabolic, quadratic hypotenuse growth), `ρ(B)=3+2√2≈5.828`; the "A,C grow polynomially" claim is
   actually true. Also "machine-checked certainty" must be sharply bounded: Lean checks only the
   arithmetic Euler-product identity for `2Z+1`, not the tree bijection, analytic continuation, zeros,
   area/Witten identities, or any numerical/spectral claim.
3. **The honest ML/GUE test is negative.** Using 159,139 primitive Berggren nodes (`c≤10^6`), 18 local
   word/ratio/mod features binned against the first 100 normalized Riemann zero gaps, permutation
   tests, cross-validated ridge/random-forest prediction, lagged cross-correlation and a spectral null
   at `γ_j/2, γ_j/4` show no detectable relationship (all family-wise or multiple-testing corrected
   results non-significant). Local finite tree statistics have no mechanism to encode global zeta
   zeros; that requires explicit-formula/arithmetic features, not raw path/local statistics.
4. **What survives is modest but real:** the exact closed form
   `Z_T(w)=½[ζ(w)L(w,χ₄)/((1+2^{-w})ζ(2w))−1]` (already in `README.md`/experiments), the B₂/G₂
   area rational-scale packaging, finite-window scaled-zero observations, direct non-cancellation
   checks, and the function-field/class-group inverse results. These are classical ingredients with
   careful new packaging, not a proof of RH or a new isolation of `ζ(s)` from right triangles.

## 1. Critique of the paper and external assessment

### 1.1 Variable scaling: `Σ (m²+n²)^{-s/2}` is `4ζ(s/2)L(s/2,χ₄)`, not `4ζ(s)L(s,χ₄)`

With the paper's own definition `Z_{Z[i]}(s)=Σ_{(m,n)≠0}(m²+n²)^{-s/2}` (Eq. 57), the classical
`r₂(N)=4Σ_{d|N}χ₄(d)` gives
`Z_{Z[i]}(s)=4ζ(s/2)L(s/2,χ₄)` (half-plane `Re s>2`), **not** `4ζ(s)L(s,χ₄)` (paper Eq. 63).
The standard Dedekind zeta uses exponent `w` on the norm: `Z_{Z[i]}(s)=4ζ_{Q(i)}(s/2)`. The paper
silently identifies `s/2=w` with `s=w`. Direct check at `s=4` (`|m|,|n|≤350`): direct all-lattice sum
`6.02679`, correct `4ζ(2)L(2)=6.026812` (cutoff diff `2e-5`), paper's `4ζ(4)L(4)=4.28143` (off by 1.75).

### 1.2 Primitive cancellation does not leave `L(s,χ)`; no `ζ(s)` cancellation

In the paper's `s`-variable, scaling `(m,n)=d(m₀,n₀)` gives `(m²+n²)^{-s/2}=d^{-s}(m₀²+n₀²)^{-s/2}`, so
`Z_{Z[i]}(s)=ζ(s) Z_{prim}(s)` and
`Z_{prim}(s)=4 ζ(s/2)L(s/2,χ₄)/ζ(s)`. The paper's `Z_{prim}=4L(s,χ₄)` is false: at `s=4`, direct
primitive sum `5.56839`, true formula `5.568403`, paper's `4L(4)=3.95578`. In the natural norm
exponent `w` (height `c^{-w}`), the identity is `Z_{prim}(w)=4ζ(w)L(w,χ₄)/ζ(2w)`; the Möbius quotient
leaves `ζ(w)` in the numerator and adds `1/ζ(2w)`, not `L` alone. The "strips ζ(s) to leave L(s,χ)"
language is therefore wrong in both scalings.

### 1.3 Correct Berggren tree closed form (including parity and the `−1` axis term)

The primitive Berggren tree is `m>n>0`, `gcd(m,n)=1`, `m+n` odd, with `c=m²+n²`. Counting 4 axes,
8 sign/order copies, and the primitive 2-adic factor `1+2^{-w}` gives, for `Re w>1`,
`Z_T(w)=Σ_T c^{-w}=½[ζ(w)L(w,χ₄)/((1+2^{-w})ζ(2w))−1]`.
Direct BFS tree `c≤200000` (31,819 nodes; `c/(2π)=31,831`) matches at `w=3,4,5` to
`2.0e-12, 6.6e-18, 2.5e-23`. The paper's Table row 1 (`2L(2s,χ)/((1+2^{-s})ζ(2s))`) omits `ζ(s)`,
the `−1`, and misplaces `2s`; at `s=4` it gives `1.87443` against direct `0.00165231` (it even omits
the convergence abscissa `Re w>1`).

### 1.4 The α=1/2 primitive tree: poles at `ρ`, not "ζ cancels"

Under the paper's rescaling `w=s/2` (height `√c=|m+ni|`), the correct series is
`Z_T^{α=1/2}(s)=½[ζ(s/2)L(s/2,χ₄)/((1+2^{-s/2})ζ(s))−1]`.
It has a pole at `s=2` (abscissa 2, as required by positivity) and poles at `s=ρ` from **`1/ζ(s)` in
the denominator** — the opposite of "ζ(s) cancels out cleanly". The paper's claimed
`2L(s,χ)/(1+2^{-s/2})` is entire on `Re s>0`, impossible for a positive Dirichlet series with
abscissa 2. Direct at `s=4`: `0.0568395` vs correct `0.0568403`; paper's formula `1.58231` (factor 28).
At `s=5`: `0.0214435` vs paper `1.69303`. The "zeros on `Re s=1/2`" are actually poles of a Möbius
quotient, not zeros isolated on an L-function.

### 1.5 All-triples quotient: `ζ(s/2)` for all triples, `ζ(s)` only for square-scaled subset

`T_all={k(a,b,c): k≥1}` has hypotenuse `C=kc`, so
`Z_Tall(s)=Σ_{k,c}(kc)^{-s/2}=ζ(s/2)Z_T(s)`, hence the true quotient is `ζ(s/2)`, not `ζ(s)`.
Direct truncated check at `s=4, C≤200000`: ratio `1.644777` vs `ζ(2)=1.644934`, far from
`ζ(4)=1.082323`. The paper's line 105 switches to `k²` parameter scaling (`C=k²c`, only perfect-square
multiples, not all Pythagorean triples) to get `ζ(s)`; direct square-scaled subset ratio `1.082315`
confirms `ζ(4)`. Thus Eq. (87) and Table rows 3–4 are false for the stated `T_all`; the `ζ(s)` zeros
on `Re s=1/2` appear only after replacing all triples by an artificial subset.

### 1.6 Rational-scale principle, log derivative and spectral detector

- The identity `Z_α(s)=Σ(H^α)^{-s}=Z(αs)` is tautological; for homogeneous degree `d`,
  `Z_prim(s)=Z_all(s)/ζ(ds)` (up to local monoid factors) is correct classical Möbius scaling. It
  relocates a pole `s₀→s₀/α` by reparameterization; it cannot create an identification with `ζ(s)`
  zeros. Moving `ρ/2` to `ρ` by `α=1/2` simply rescales `1/ζ(2w)` into `1/ζ(s)`.
- Proposition 4.1's logarithmic-derivative isolation is false: with the true `Z_T`, the derivative
  contains `Q'/(Q−1)` (`Q=ζ(s/2)L(s/2)/((1+2^{-s/2})ζ(s))`) and the half-scaled `ζ'/ζ(s/2)`, not
  `−ζ'/ζ(s)`. At `s=3`, `−ζ'/ζ=0.164823`, paper RHS `−1.13697` (difference 1.302).
- The detector `S(t;X)=Σ cos(t log(k√c))/√(k√c)` is not the explicit formula: it has no von Mangoldt
  / logarithmic-derivative weights, mixes `k√c` (not integer coefficients), and at `t=γ` the partial
  sum of a Dirichlet series tends to vanish rather than resonate. A finite probe at `X=150` gives no
  spike at `γ₁…γ₅` (grid-rank fractions `0.13–0.84`; local/global max `0.16–0.39`; global maximum at
  unrelated `t=5.26`). The claimed "sharp resonance peaks directly at γ_k" is unsupported.

### 1.7 External-assessment asides: branch growth and novelty/"machine-checked"

The suggested-directions aside asking whether "branches A and C grow polynomially (likely false—all
three matrices have spectral radius >1?)" is itself wrong: eigenvalues give `ρ(A)=ρ(C)=1`
(parabolic; along the A-only/C-only paths from (3,4,5), `c=5,13,25,41,61,85,…` and
`c=5,17,37,65,101,145,…`, quadratic growth), while `ρ(B)=3+2√2=5.828427` is hyperbolic. So the
"branches A and C grow polynomially" claim is true in this convention. For novelty and Lean scope:

- **Classical:** Berggren tree/matrices (1934), Euclid parameterization, `r₂`/Dedekind factorization,
  Möbius primitive extraction, Witten `B₂/G₂` continuations and residues (Witten, KMT, Au, Matuzas),
  Lambek–Moser/Wild/Zhai area asymptotics, Montgomery–Odlyzko GUE statistics, and the general
  `Z_all=ζ(ds)Z_prim` principle.
- **Genuinely from `newmath` (relative to prior corpus):** exact closed form for the primitive
  Berggren tree with parity factor and `−1` (anticipated by generated gems 3,4,6,15 in
  `round12/lean-md-corpus.md`); exact B₂ area quotient `ξ_{B₂}/((1+2^{-2w})ζ(4w))` and G₂ companion;
  rational special values; finite-window scaled-zero peaks and direct non-cancellation values (see
  `round13/scaled-zero-signal.md`, `round18/maass-signal.md`); function-field/class-group inverse
  theorems (`round15/function-field-2.md`). None proves RH; scaled-zero frequencies are numerical
  observations with conditional/formal status, not theorems about all zeros.
- **Lean scope:** `lean/berggren-zeta/BerggrenZeta/ClosedForm.lean` proves only
  `Σ g(n)n^{-s}=ζ(s)L(s,χ₄)/[(1+2^{-s})ζ(2s)]` for `Re s>1` via Euler products (standard axioms).
  Its own README lists as unformalized: tree-node bijection (`g` vs tree count), legs/twists, area
  `B₂` identity, continuation to `Re s>1/2`, residue `1/(2π)`. Round-23 audit (`round23/audit-roadmap.md`)
  likewise finds no `sorry` in checked Lean projects but explicitly separated algebraic identities
  from analytic claims, and noted family-384 ERH does not supply growth `(L*)`, simplicity,
  non-cancellation, or convergence of the explicit formula. "Machine-checked certainty" should never
  be attached to the submitted paper's analytic/spectral claims.

## 2. ML/GUE feasibility experiment (honest negative result)

**Construction.** BFS generated 159,139 primitive Berggren nodes with hypotenuse `c≤10^6`, recording
depth, word `w∈{A,B,C}*`, ratios `a/c,b/c,a/b,n/m`, word letter fractions/switches/last-letter, and
`c mod 8,3,5,7,16` (18 features). The first 100 nontrivial zeros gave 100 normalized gaps using
`N'(T)≈log(T/2π)/(2π)`. Gap statistics match GUE (not constructed from tree): mean `1.0009`,
variance `0.1261`, minimum `0.3868`, KS vs GUE Wigner surmise `D=0.069, p=0.702`, vs Poisson
`D=0.350, p=1.9e-11`; first-50 variance `0.1149` (round-18 value `0.112`). No natural pairing of tree
nodes to zero gaps exists, so we tested whether **any** simple relationship survives null baselines.

**Results (all negative; see output for full tables).**
- Binned tree features (100 equal-count log-`c` bins) vs 100 gaps: max `|Pearson r|` over 18
  features `0.155` (`c mod 5`), FWER permutation `p=0.747`; max `|Spearman r|` `0.144`, `p=0.836`.
- 5-fold CV prediction (ridge and random forest) of gaps from binned features: ridge CV `R²=−0.058`,
  `r=−0.194`, permutation `p(R²)=0.785`, `p(|r|)=0.389`; RF CV `R²=−0.214`, `r=−0.264`,
  `p(R²)=0.901`, `p(|r|)=0.059` (no positive predictive skill; null `R²` also negative).
- Max absolute cross-correlation over lags `−10…10`: `0.379` (feature `last_A`, lag `−2`); sliding
  cyclic-shift null gives mean `0.357`, 95th `0.425`, `p=0.560`.
- Spectral null on 19 log-height-binned local sequences × 2 scalings (`d=2,4`, i.e. `γ_j/2, γ_j/4`),
  each tested at the first 7 zero frequencies after degree-4 detrending and Hann FFT: 3/38 nominal
  `p_band<0.05` (expected 1.9 false positives); minimum `p_band=0.0115` (`count_density`, `d=2`),
  above Bonferroni `0.0013`; all full-band `p>0.44`. No broad scaled-zero signal.

**Interpretation and boundary.** This is a negative feasibility test, not a proof of impossibility.
Local path/branch/ratio/mod features of a finite Berggren tree are elementary deterministic functions
of Euclid parameters and converge to smooth distributions; they carry no global arithmetic
information about zeros of `ζ`. Detecting scaled zeros requires the *global* weighted series with
tail/explicit-formula structure (e.g. `Z_Δ(s)=ξ_{B₂}(s)/[(1+2^{-2s})ζ(4s)]`, `1/ζ(4s)` poles at
`ρ/4`, log/Perron weights). A genuinely new ML/statistics result would need (a) explicit-formula
features (von Mangoldt/log-derivative coefficients, Mellin–Barnes residues, `A(ρ_j/d)`, completed
L-values), (b) an aligned target/observable with held-out ranges, not arbitrary index pairing,
(c) surrogate/permutation controls including autocorrelation and multiple-testing correction, and
(d) a trained model with out-of-sample skill plus exact independent identity verification. No neural
network was trained; simple regressors already fail, as expected.

## 3. Reproducibility, correct references and a corrected claim set

**Correct statements to retain (and point to `newmath` results):**
- `Z_{Z[i]}(s)=4ζ(s/2)L(s/2,χ₄)`, `Z_prim(s)=4ζ(s/2)L(s/2,χ₄)/ζ(s)`.
- `Z_T(w)=½[ζ(w)L(w,χ₄)/((1+2^{-w})ζ(2w))−1]` (`README.md`, `experiments/pythagorean_zeta_experiments.py`).
- `Z_T^{α=1/2}(s)=½[ζ(s/2)L(s/2,χ₄)/((1+2^{-s/2})ζ(s))−1]`.
- `Z_Tall(s)=ζ(s/2)Z_T^{α=1/2}(s)` for all integer multiples; `Z_Tall^{sq}(s)=ζ(s)Z_T^{α=1/2}(s)`
  only for square-scaled triples `(k²a,k²b,k²c)`.
- B₂ area formula and G₂ companion are in `paper/quarter-scaled-zeros-paper.md`; scaled-zero
  numerics/non-cancellation in `round13/`, `round14/`, `round18/`; function fields in `round15/`;
  Lean scopes in `round23/audit-roadmap.md` and `lean/berggren-zeta/README.md`.

**Suggested corrected abstract (short):** "We express the primitive Berggren-tree Dirichlet series
with hypotenuse height `c^{-s}` as `½[ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s))−1]`, using the classical Gaussian
Dedekind factorization and Möbius primitivity. This exposes poles at `ρ/2` from `1/ζ(2s)` and yields
an exact parity-filtered `B₂`-Witten quotient for primitive Pythagorean areas, with companion `G₂`
and `A₂` cases. Under rescaled height the identity becomes
`½[ζ(s/2)L(s/2,χ₄)/((1+2^{-s/2})ζ(s))−1]`; it does not isolate `ζ(s)` or strip it from the tree.
We report finite-window numerical evidence for scaled-zero frequencies and non-cancellation, and
clearly separate proved algebraic identities, conditional analytic theorems, and numerical
observations." Replace Theorem 3.1, Eq. (87), Table 1, Proposition 4.1 and the spectral-detector
claim with the corrected formulas above; a peer-review submission must remove the `ζ(s)` isolation,
the "ζ(s) cancels cleanly" statement, and any assertion that the detector sharply peaks at `γ_k`.
