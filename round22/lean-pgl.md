# Round 22 — Lean formalization of the PGL rational-scale height zeta algebra
**Date:** 2026-12-30. **Scope:** all new files are under `~/newmath`; `~/lean`
was read-only and untouched. Extended the existing standalone project
`~/newmath/lean/rational-scale/` (Lean `v4.28.0`, cached Mathlib at
`~/lean/Catalog/.lake/packages/mathlib`).

## 0. Summary
Added one self-contained module, `RationalScale/PGLHeightZeta.lean`, and wired
it into `RationalScale.lean`, `scripts/check_axioms.lean`, and `README.md`.
The module formalizes the genuine algebraic core of Round 21's PGL rational
height generating function: the finite geometric numerator identity, the
all-rank partial-fraction decomposition with residue coefficients, the pole set
and numerator-zero law, the formal power-series expansion and exact finite
geometric cusp-tail formula, the complex nonvanishing (non-cancellation) range
`1<|w|<q`, the `A_d(0)=1/|GL_d(F_q)|` value, and explicit rank-2/rank-3 forms
including the match with Catalog `PGLQuotient.heightZeta_rank_two`.

No `sorry`, `admit`, or `native_decide` occurs in the new module.

## 1. File and build status
- New: `~/newmath/lean/rational-scale/RationalScale/PGLHeightZeta.lean` (1003 lines).
- Updated: `RationalScale.lean`, `scripts/check_axioms.lean`, `README.md`.
- `cd ~/newmath/lean/rational-scale && lake build` exited 0:
```
✔ [8040/8042] Built RationalScale.PGLHeightZeta (8.7s)
✔ [8041/8042] Built RationalScale (3.3s)
Build completed successfully (8042 jobs).
```
- `lake env lean scripts/check_axioms.lean` exited 0. All 22 new `#print axioms`
  entries depend on at most `[propext, Classical.choice, Quot.sound]` (most
  depend on exactly these three; no nonstandard axioms).

## 2. Definitions formalized (over a field `K`)
- `pglNum d w = ∑_{i=0}^{d-1} w^i` (defined over any `Semiring`).
- `pglPfac d q = ∏_{k=0}^{d-2}(q^(k+1)-1)`.
- `pglQ d q w = ∏_{k : Fin (d-1)}(q^(k.1+1)-w)`.
- `pglDen d q w = (q^d-1) * pglPfac d q * pglQ d q w`.
- `pglF d q w = pglNum d w / pglDen d q w`, i.e.
  `F_d(w) = (1+...+w^(d-1)) / ((q^d-1)P_{d-1}(q)∏_{k=1}^{d-1}(q^k-w))`.
- `pglC0 d q = (-1)^(d-1) / ((q^d-1)P_{d-1}(q))`.
- `pglCoeff d q k` (`k : Fin (d-1)`, corresponding to `k+1 ∈ {1,...,d-1}`):
  `N_d(q^(k+1)) / ((q^d-1)P_{d-1}(q) ∏_{j≠k}(q^(j+1)-q^(k+1)))`.
- Polynomial versions `pglNumPoly`, `pglQPoly`, `pglQErasePoly`,
  `pglDenPoly`; their evaluation lemmas reduce to the numeric definitions.
- Formal series `pglSeries d q hq0` and coefficient sequence
  `pglA d q n`, with `pglUnit q hq0 n = Units.mk0 (q^n) ...`.

## 3. Target 1: finite geometric numerator, partial fractions, poles
Exact theorem names and statements:

- `pglNum_geom_mul`: `(1-w) * pglNum d w = 1 - w^d`.
- `pglNum_mul_geom`: `pglNum d w * (1-w) = 1 - w^d`.
- `pgl_poly_partial_fraction`: for `d≥1`, `q : K` a field,
  `hv : Injective (fun k : Fin (d-1) => q^(k.1+1))` and
  `hB : (q^d-1)*pglPfac d q ≠ 0`,
  `pglNumPoly d = C B * (C C0 * pglQPoly d q + ∑ k, C c_k * pglQErasePoly d q k)`.
  Proved by a genuine Lagrange-interpolation argument on the `d-1` distinct
  nodes `q, q^2, ..., q^(d-1)`, with matching degree and leading coefficient.
- `pgl_partial_fraction`: evaluation form on the pole complement (`hw` says
  every `q^(k+1)-w ≠ 0`):
  `pglF d q w = pglC0 d q + ∑ k, pglCoeff d q k / (q^(k.1+1)-w)`.
- `pgl_poly_partial_fraction_real`, `pgl_partial_fraction_real`: real
  specializations for `q > 1` (injectivity and nonzero `B` discharged from
  strict monotonicity/positivity of powers).
- `pglQ_eq_zero_iff`: `pglQ d q w = 0 ↔ ∃ k : Fin (d-1), w = q^(k.1+1)`.
- `pglDen_eq_zero_iff_real`: for `q > 1`, `pglDen d q w = 0` iff
  `w ∈ {q, q^2, ..., q^(d-1)}` (the finite rational pole set in `w`).
- `pglNum_eq_zero_iff`: in any characteristic-zero field,
  `pglNum d w = 0 ↔ w^d = 1 ∧ w ≠ 1` (nontrivial `d`-th roots of unity).

The complex vertical pole lattice `s = dk + 2π i m d/log q` is the image of
these algebraic poles under `w = q^(s/d)`; the `s`-plane/`log q` step is not
formalized here (see §6).

## 4. Target 2: coefficient formula and cusp-tail recurrence
- `pglSeries_coeff` gives the coefficient extraction for
  `pglC0 + ∑_k c_k/(q^(k+1)-X)` as an explicit series, using
  `PowerSeries.invUnitsSub`:
  coefficient `0` is `C0 + ∑_k c_k (q^(k+1))⁻¹`; coefficient `n≥1` is
  `∑_k c_k ((q^(k+1))⁻¹)^(n+1)`.
- `pgl_series_mul_den` proves
  `(pglDenPoly d q : PowerSeries K) * pglSeries d q hq0 = (pglNumPoly d : PowerSeries K)`.
- `pgl_series_eq` identifies `pglSeries` with
  `(numPoly : PowerSeries) * ((denPoly : PowerSeries)⁻¹)` when `q≠0`, `hv`,
  `hB`.
- `pglSeries_coeff_eq_A`: `coeff n (pglSeries d q hq0) = pglA d q n`.
- `pglA_zero_GL`: for `d≥1`, `q>1`,
  `pglA d q 0 = 1 / (q^(d(d-1)/2) * ((q^d-1)*pglPfac d q))`, i.e. the
  `|GL_d(F_q)|⁻¹` constant coefficient.
- `pgl_tail_series_eq`: for `q>1`, `d,L`,
  `∑' n : ℕ, pglA d q (n+L+1) = ∑_k c_k * ((q^(k+1))⁻¹)^(L+2) / (1 - (q^(k+1))⁻¹)`.
  This is a finite geometric-sum identity derived from the partial fractions
  and summability of geometric series in `ℝ`.
- `pgl_tail_series_eq_formula`: same tail in the Round-21 form
  `∑_k c_k / (q^(k+1)(q^(k+1)-1)) * ((q^(k+1))⁻¹)^L`.
  With `L = ⌊d log_q T⌋`, this is exactly the algebraic value of the Round-21
  log-periodic tail sum (the fractional-part rewrite
  `T^{-kd} q^{k{d log_q T}} = q^{-k⌊d log_q T⌋}` is elementary real-rpow algebra
  and is left as the analytic/transcendental bridge).

## 5. Target 3 and low-rank checks
- `pglNum_ne_zero_of_one_lt_norm` and `pglNum_ne_zero_of_norm_lt_one`:
  over `ℂ`, `1 < ‖w‖` or `‖w‖ < 1` implies `pglNum d w ≠ 0`.
- `pglF_ne_zero_of_norm_range`: for `d≥1`, real `q>1`, and complex `w` with
  `1 < ‖w‖ < q`, `pglF d (q:ℂ) w ≠ 0`.  This is the algebraic non-cancellation
  statement for the primitive quotient: the numerator factor `N_d(w)` cannot
  vanish and no pole factor `q^j-w` vanishes in the modulus range containing
  `w = q^{ρ/d²}` for `0<Re ρ<1`.  The actual analytic `ζ(ds)` quotient,
  `ζ`-zeros, and residues `Z_d(ρ/d)/(dζ'(ρ))` are not formalized.
- `pglF_rank_two`: `pglF 2 q w = (1+w)/((q-1)^2(q+1)(q-w))`.
- `pglF_rank_two_catalog`: for `q>1`, `w≠q`,
  `pglF 2 q w = 1/(q(q-1)(q^2-1)) + w/((q-1)^2 q (q-w))`,
  matching the rational part of Catalog `PGLQuotient.heightZeta_rank_two`
  under `w = q^(s/2)`.
- `pglF_rank_three`:
  `pglF 3 q w = (1+w+w^2)/((q-1)^3(q+1)(q^2+q+1)(q-w)(q^2-w))`.

## 6. What remains unformalized (honest boundaries)
1. **Identification with the vertex model.** Catalog's `Vertex d`,
   `vertexWeight`, `heightExp`, `height`, `twWeight`, and the row-peeling
   recursion `twZMass_succ` were not copied/re-proved into this module; the
   rational function `pglF` is a self-contained algebraic definition. The
   equality `heightZeta q d s = pglF d q (q^(s/d))` for `s<d` remains a
   formalization gap (Catalog has `twZMass_succ` and rationality existence, not
   this explicit all-rank closed formula).
2. **Analysis in `s`.** Convergence/summability, analytic continuation,
   meromorphic continuation of `Z_d(s)=F_d(q^(s/d))`, the vertical pole
   lattices `s=dk+2πimd/log q`, residues in `s` involving `log q`, and the
   Fourier/Mellin expansion are not formalized.
3. **Riemann zeta and primitive quotient.** No analytic `ζ(ds)`, nontrivial
   zeros `ρ`, `ζ'(ρ)`, `Z_d(ρ/d)`, or the quotient `Z_d/ζ(ds)` is formalized.
   `pglF_ne_zero_of_norm_range` supplies only the rational-function
   non-cancellation ingredient; it does not prove any statement about actual
   zeta zeros.
4. **Log/fractional part and Fourier points.** The identity
   `q^{k{d log_q T}} T^{-kd} = q^{-k⌊d log_q T⌋}` and the symmetric
   Mittag-Leffler/pole-lattice representation of `M_d(T)` are not formalized.
5. **ReciprocalZeroHarmonics extensions.** Scaled critical-line pair identities,
   window certificates, and coth vertical-lattice sums were not ported in this
   round (Round 21 Lean work focused on the Artin bridge; this round focused on
   the PGL rational-scale algebra).

## 7. Reproducibility
```
cd ~/newmath/lean/rational-scale
lake build
lake env lean scripts/check_axioms.lean
```
All files created/modified are under `~/newmath`; no file under `~/lean` was
modified.
