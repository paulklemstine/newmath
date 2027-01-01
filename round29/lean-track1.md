# Round 29 Track 1 Lean report: `InducedJumpMap` and `E8HarmonicTower`

**Date:** 2026-12-31. **Project:** `~/newmath/lean/berggren-zeta/` (Lean `v4.28.0`, Mathlib path
dependency). **Boundary:** `/home/raver1975/lean` was not modified; all writes are under
`~/newmath/lean/berggren-zeta/` and `~/newmath/round29/`.

## 1. Summary

Added two modules:

- `BerggrenZeta/InducedJumpMap.lean` (357 lines): integer matrices `MA`, `MC`, nilpotent parts `NA`,
  `NC`, nilpotence `NA^2 = NC^2 = 0`, binomial powers `M_A^k = 1 + k•N_A`, `M_C^k = 1 + k•N_C`,
  explicit entries, entrywise `p`-periodicity `M_A^p ≡ M_C^p ≡ 1 [ZMOD p]`, exact derivatives of `gA
  k x = 1 - (1-x)/(1+k(1-x))` and `gC k x = x/(1+2kx)`, and uniform hyperbolicity on `[0,1/3]` and
  `[1/2,1]` for `k ≥ 1`.
- `BerggrenZeta/E8HarmonicTower.lean` (586 lines): Gegenbauer coefficients `c k m`, the exact
  coefficient recurrence, zonal polynomials `Z`/`Zpoly`, formal 8D polynomial Laplacian
  `laplacianPoly`, the general-`k` theorem `laplacianPoly_Zpoly` for every `k : ℕ` and unit `u` (`∑
  u_i^2 = 1`), the explicit degree-12 Gegenbauer polynomial `C12`, and the conditional E8 root-shell
  witness `shellSum12 R v = 1053696 ≠ 0`.

Updated `BerggrenZeta.lean` (imports + Round-29 docstring), `scripts/check_axioms.lean` (27 new
`#print axioms` lines), and `README.md` (Round-29 Track-1 section). `lake build` exits 0; all
Round-29 declarations depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`, `admit`,
`native_decide`, or new `axiom` occurs in either new module.

## 2. Directive / baseline audit

1. **Coefficient recurrence (directive).** The directive writes `(k−2m)(k−2m−1)c_{k,m} +
  2(m+1)(2k−2m+4)c_{k,m+1} = 0`. This is **correct**: `2(m+1)(2k−2m+4) = 4(m+1)(k−m+2)`. Both forms
  are formalized (`c_recurrence`, `c_recurrence_directive`); no correction was needed.
2. **E8 root multiplicities (directive).** The directive's `(2,112,126)` is the grouping by `|r·v|`
  of the exact Round-28 distribution `0:126, 1:56, -1:56, 2:1, -2:1`: `|r·v|=2` gives `1+1=2`,
  `|r·v|=1` gives `56+56=112`, `r·v=0` gives `126`. It is not a different distribution. Formalized
  as `E8RootShell_grouped_counts`.
3. **Hyperbolicity inequalities (directive).** All four are **true as stated**; no correction was
  needed: for `k ≥ 1`, `x ∈ [0,1/3]`, `deriv (gA k) x ≤ 9/25` and `gA k x ∈ [1/2,1]`; for `k ≥ 1`,
  `y ∈ [1/2,1]`, `deriv (gC k) y ≤ 1/4` and `gC k y ∈ [0,1/3]`. Bounds are sharp at `k = 1`
  (`deriv_gA_one_sharp : deriv (gA 1) (1/3) = 9/25`, `deriv_gC_one_sharp : deriv (gC 1) (1/2) =
  1/4`). `k ≥ 1` is necessary: at `k = 0`, `gA 0 = gC 0 = id` and the derivative is `1`. The
  derivative formula holds for every `k : ℕ` where the denominator is nonzero.
4. **`p`-periodicity (directive).** Proved entrywise as `(MA ^ p) i j ≡ (1 : M2) i j [ZMOD (p : ℤ)]`
  and the same for `MC`, for every `p : ℕ`. For `p = 0`, `Int.ModEq _ _ 0` is equality and `M^0 =
  1`, so the uniform statement is valid; for `p ≥ 1` it is the usual `M^p ≡ I (mod p)`.
5. **Baseline scope caveats retained.** `E8RootShell` (Round-28 `E8HarmonicDelta.lean`) is an
  abstract structure carrying the exact inner-product counts; the explicit 240-element root set and
  its distribution are not constructed in Lean. The Round-28 `ParabolicSubmonoid` upper bound `δ ≤
  19/20` and the finite/algebraic scope of `TwinForestD5`/`CubicForestD23`/`DihedralForestD47` are
  unchanged.

## 3. `BerggrenZeta/InducedJumpMap.lean`

Namespace `BerggrenZeta.InducedJumpMap`, `abbrev M2 := Matrix (Fin 2) (Fin 2) ℤ`.

**Definitions:** `MA = !![2, -1; 1, 0]`, `MC = !![1, 2; 0, 1]`, `NA = !![1, -1; 1, -1]`, `NC = !![0,
2; 0, 0]`; `gA k x = 1 - (1 - x) / (1 + (k : ℝ) * (1 - x))`, `gC k x = x / (1 + 2 * (k : ℝ) * x)`,
`dA k x = ((1 + (k : ℝ) * (1 - x)) ^ 2)⁻¹`, `dC k x = ((1 + 2 * (k : ℝ) * x) ^ 2)⁻¹`.

**Matrix theorems:** `NA_eq_sub_one : NA = MA - 1`, `NC_eq_sub_one : NC = MC - 1`, `NA_sq : NA * NA
= 0`, `NC_sq : NC * NC = 0`, `one_eq_explicit : (1 : M2) = !![1, 0; 0, 1]`, `MA_pow (k : ℕ) : MA ^ k
= 1 + (k : ℤ) • NA`, `MC_pow (k : ℕ) : MC ^ k = 1 + (k : ℤ) • NC`, `MA_pow_explicit (k) : MA ^ k =
!![(k : ℤ) + 1, -(k : ℤ); (k : ℤ), 1 - (k : ℤ)]`, `MC_pow_explicit (k) : MC ^ k = !![1, 2 * (k : ℤ);
0, 1]`, `MA_pow_modEq (p : ℕ) (i j : Fin 2) : (MA ^ p) i j ≡ (1 : M2) i j [ZMOD (p : ℤ)]`,
`MC_pow_modEq`: the same for `MC`.

**Derivative theorems:** `hasDerivAt_gA (k : ℕ) {x : ℝ} (hx : 1 + (k : ℝ) * (1 - x) ≠ 0) :
HasDerivAt (gA k) (dA k x) x`, `hasDerivAt_gC (k : ℕ) {x : ℝ} (hx : 1 + 2 * (k : ℝ) * x ≠ 0) :
HasDerivAt (gC k) (dC k x) x`, `hasDerivAt_gA_Icc`, `hasDerivAt_gC_Icc`, `deriv_gA`, `deriv_gC`,
`deriv_gA_Icc`, `deriv_gC_Icc`.

**Hyperbolicity theorems:** `deriv_gA_le (k : ℕ) (hk : 1 ≤ k) {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1 /
3) : deriv (gA k) x ≤ 9 / 25`; `deriv_gC_le (k : ℕ) (hk : 1 ≤ k) {y : ℝ} (hy0 : 1 / 2 ≤ y) (hy1 : y
≤ 1) : deriv (gC k) y ≤ 1 / 4`; `deriv_gA_pos`, `deriv_gC_pos`; `gA_mem_Icc ... : 1 / 2 ≤ gA k x ∧
gA k x ≤ 1`; `gC_mem_Icc ... : 0 ≤ gC k y ∧ gC k y ≤ 1 / 3`.

**Sharpness and endpoints:** `deriv_gA_one_sharp : deriv (gA 1) (1 / 3) = 9 / 25`,
`deriv_gC_one_sharp : deriv (gC 1) (1 / 2) = 1 / 4`, `gA_zero : gA k 0 = k/(1+k)`, `gA_one_third :
gA k (1/3) = 1 - 2/(3+2k)`, `gC_half : gC k (1/2) = 1/(2(1+k))`, `gC_one : gC k 1 = 1/(1+2k)`.

## 4. `BerggrenZeta/E8HarmonicTower.lean`

Namespace `BerggrenZeta.E8HarmonicTower`; `V := Fin 8 → ℝ`.

**Definitions:** `dot u v = ∑ i, u i * v i`, `normSq v = ∑ i, v i ^ 2`; `c k m = (-1)^m * ((k-m+2)!
/ (2 * m! * (k-2m)!)) * 2^(k-2m)` (real-valued); `Z k u v = ∑_{m=0}^{⌊k/2⌋} c k m * (dot u v)^(k-2m)
* (normSq v)^m`; `dotPoly u = ∑ i, C (u i) * X i`, `normSqPoly = ∑ i, X i ^ 2`; `Zpoly k u :
MvPolynomial (Fin 8) ℝ`; `laplacianPoly P = ∑ i, pderiv i (pderiv i P)`.

**Coefficient recurrence:** `c_recurrence (k m) (hm : 2*(m+1) ≤ k)` and `c_recurrence_directive`:
`((k-2m)) * ((k-2m-1)) * c k m + 4*((m+1)) * ((k-m+2)) * c k (m+1) = 0`.

**Formal derivative chain:** `pderiv_dotPoly`, `pderiv_normSqPoly`, `pderiv_dotPoly_pow`,
`pderiv_normSqPoly_pow`, `pderiv_pderiv_dotPoly_pow`, `pderiv_pderiv_normSqPoly_pow`,
`pderiv_pderiv_monomial`, `sum_C_sq`, `laplacianPoly_sum`, `laplacianPoly_C_mul`, `coeffA`,
`coeffB`; in particular `laplacianPoly_monomial (u) (hu : ∑ i, u i ^ 2 = 1) (a b) : laplacianPoly
(dotPoly u ^ a * normSqPoly ^ b) = C (a*(a-1)) * dotPoly u ^ (a-2) * normSqPoly ^ b + C
(4*b*(a+b+3)) * dotPoly u ^ a * normSqPoly ^ (b-1)` (natural subtraction in exponents and `a*(a-1) :
ℕ`).

**Main theorem:** `theorem laplacianPoly_Zpoly (k : ℕ) (u : V) (hu : (∑ i : Fin 8, u i ^ 2) = 1) :
laplacianPoly (Zpoly k u) = 0`, with pointwise form `theorem eval_laplacianPoly_Zpoly (k : ℕ) (u :
V) (hu : (∑ i : Fin 8, u i ^ 2) = 1) (v : V) : MvPolynomial.eval v (laplacianPoly (Zpoly k u)) = 0`,
and `eval_Zpoly (k u v) : MvPolynomial.eval v (Zpoly k u) = Z k u v`.

**Degree-12 witness:** `C12 t = 372736*t^12 - 878592*t^10 + 760320*t^8 - 295680*t^6 + 50400*t^4 -
3024*t^2 + 28`, `C12_eq_sum : C12 t = ∑ m ∈ range 7, c 12 m * t^(12-2m)`, `C12_zero : C12 0 = 28`,
`C12_half : C12 (1/2) = 5`, `C12_one : C12 1 = 6188`, `P12_root_value : (2:ℝ)^6 * C12 1 = 396032`;
`shellSum12 R v = ∑ r ∈ R, (‖v‖^2)^6 * C12 (⟪r,v⟫_ℝ / 2)`; `E8RootShell_grouped_counts` gives
grouped multiplicities `(126, 112, 2)`; `shellSum12_eq : shellSum12 R v = 1053696`;
`e8_shell_P12_ne_zero : shellSum12 R v ≠ 0`.

**Exact k=12 arithmetic.** Coefficients from `c 12 m` are `(372736, -878592, 760320, -295680, 50400,
-3024, 28)`. The shell sum is `2^6 * (126*C12(0) + 56*C12(1/2) + 56*C12(-1/2) + C12(1) + C12(-1)) =
64 * (126*28 + 112*5 + 2*6188) = 64 * 16464 = 1053696 ≠ 0`. The single-root zonal value is `2^6 *
C12(1) = 64*6188 = 396032 ≠ 0`. `norm_num` performs all rational evaluations.

**General-`k` mechanism.** For unit `u`, `s = u·X`, `r = ‖X‖^2`, the formal Laplacian of `s^a r^b`
is `a(a-1) s^(a-2) r^b + 4 b (a+b+3) s^a r^(b-1)`. For `m = j` the first coefficient is
`c_{k,j}(k-2j)(k-2j-1)`; for `m = j+1` the second is `4(j+1)(k-j+2)c_{k,j+1}`. At `m = ⌊k/2⌋`, `k-2m
∈ {0,1}` gives `a(a-1) = 0`; the `m = 0` second term is zero. Pairing the sums by `j = 0,…,⌊k/2⌋-1`
gives coefficient zero exactly by `c_recurrence`. The proof covers `k = 0` (`Zpoly 0 u = 1`) and `k
= 1` (`Zpoly 1 u = 6 * dotPoly u`) uniformly.

## 5. Build, axioms, reproducibility

From `~/newmath/lean/berggren-zeta`:

```bash
cd ~/newmath/lean/berggren-zeta
lake build
echo $?
```

Exact output (exit 0; the only non-success message is the pre-existing `FiniteProduct.lean` `ring`
info from the baseline, not from a new file):

```text
ℹ [8029/8043] Replayed BerggrenZeta.FiniteProduct
info: BerggrenZeta/FiniteProduct.lean:117:4: Try this:
  [apply] ring_nf
  
  The `ring` tactic failed to close the goal. Use `ring_nf` to obtain a normal form.
    
  Note that `ring` works primarily in *commutative* rings. If you have a noncommutative ring, abelian group or module, consider using `noncomm_ring`, `abel` or `module` instead.
Build completed successfully (8043 jobs).
0
```

(First direct builds: `BerggrenZeta.InducedJumpMap` 17s, then 7.8s after fixes;
`BerggrenZeta.E8HarmonicTower` 44s; final full `lake build` exited 0 with 8043 jobs.)

Axiom audit:

```bash
lake env lean scripts/check_axioms.lean
echo $?
# exit 0; 79 declarations printed, every one depending only on
# [propext, Classical.choice, Quot.sound].
```

The 27 new checked declarations include `BerggrenZeta.InducedJumpMap.{NA_sq, NC_sq, MA_pow, MC_pow,
MA_pow_explicit, MC_pow_explicit, MA_pow_modEq, MC_pow_modEq, hasDerivAt_gA, hasDerivAt_gC,
deriv_gA_Icc, deriv_gC_Icc, deriv_gA_le, deriv_gC_le, gA_mem_Icc, gC_mem_Icc, deriv_gA_one_sharp,
deriv_gC_one_sharp}` and `BerggrenZeta.E8HarmonicTower.{c_recurrence, c_recurrence_directive,
eval_Zpoly, laplacianPoly_Zpoly, eval_laplacianPoly_Zpoly, C12_eq_sum, E8RootShell_grouped_counts,
shellSum12_eq, e8_shell_P12_ne_zero}`.

Forbidden-token check:

```bash
grep -nE "sorry|admit|native_decide|axiom" \
  BerggrenZeta/InducedJumpMap.lean BerggrenZeta/E8HarmonicTower.lean
# exit 1 (no matches)
```

## 6. Honest limitations

- The general-`k` Laplacian is the **formal polynomial Laplacian** `∑ i, pderiv i (pderiv i ·)` on
  `MvPolynomial (Fin 8) ℝ`. The analytic Mathlib `Laplacian.laplacian` on `EuclideanSpace ℝ (Fin 8)`
  was proved for the special degree-8 case in `E8HarmonicDelta.lean`, but the identity between the
  formal polynomial Laplacian and the Fréchet Laplacian for general `k` is not formalized here. The
  directive explicitly permits the formal polynomial derivative formulation.
- The explicit 240-element E8 root set, its cardinality, and its inner-product distribution are not
  constructed; `shellSum12_eq` and `e8_shell_P12_ne_zero` are conditional on
  `E8HarmonicDelta.E8RootShell`. No shell enumeration, no weighted theta series, and no
  `E4Δ`/`E6Δ`/`E4E6Δ` modularity identification is proved.
- `Z k u v` is the real zonal function and `Zpoly k u` its polynomial lift; `eval_Zpoly` proves
  `eval v (Zpoly k u) = Z k u v`. No analytic differentiability of the function `Z k u` is
  separately proved; the Laplace theorem is at the polynomial level.
- `InducedJumpMap` proves the algebraic and real-derivative statements, not convergence of transfer
  operators, resolvents, or the Pollicott–Ruelle resonance spectrum of Track 2.
