# Round 26 Lean formalization: parabolic submonoid convergence and D=5 audit

**Date:** 2026-12-31. **Scope:** all writes are under `~/newmath`; `~/lean`
(read-only Catalog/Mathlib) was not modified. Project: `~/newmath/lean/berggren-zeta`.

## 1. Summary

- Added `BerggrenZeta/ParabolicSubmonoid.lean` (2134 lines): a complete,
  standard-axiom proof of absolute convergence of the height Dirichlet series
  over the parabolic submonoid `{A,C}*` at the explicit rational exponent
  `σ₀ = 49/50 < 1`:
  `BerggrenZeta.Parabolic.parabolic_height_summable :
   Summable (fun w : List Bool => (height w) ^ (-(49/50 : ℝ)))`.
  The file includes exact matrices, word height, run-length decomposition,
  rational finite-block bounds checked by `norm_num`, dyadic condensation
  tail bounds, a summable code majorant, and no `sorry`/`admit`/`native_decide`.
- Added `BerggrenZeta/TwinForestD5.lean` (112 lines): honest finite-group
  formulation of the D=5 class-labelled difference `T_1 - T_g` in the two-class
  group `G = ZMod 2` (Fourier identity, totalization, and split-prime formal
  local coefficient identity). It deliberately does **not** state the false
  "two geometric forests" theorem or any analytic L-function identity.
- Updated `BerggrenZeta.lean` (imports), `scripts/check_axioms.lean`, and
  `README.md`. Cleaned temporary scratch files. `lake build` succeeds with
  exit 0; every checked new declaration depends only on
  `[propext, Classical.choice, Quot.sound]`.

## 2. `ParabolicSubmonoid.lean`: exact definitions and theorem

Namespace `BerggrenZeta.Parabolic`. Matrices and state:

- `matA : Matrix (Fin 2) (Fin 2) ℤ := !![2, -1; 1, 0]`,
  `matC : Matrix (Fin 2) (Fin 2) ℤ := !![1, 2; 0, 1]`.
  These are the exact Euclidean seed actions `A(m,n) = (2m-n, m)`,
  `C(m,n) = (m+2n, n)`; the 3x3 Berggren matrices are also recorded as
  `berggrenA3`, `berggrenC3` for reference.
- `gen : Bool → Z2 → Z2` with `Z2 = ℤ × ℤ`, `true` = A, `false` = C;
  `gen_true_eq_matA`, `gen_false_eq_matC` identify `gen` with matrix-vector
  multiplication.
- `wordState w := w.foldl (fun s b => gen b s) seed`, `seed = (2,1)`;
  `height w : ℝ := (wordState w).1^2 + (wordState w).2^2`, i.e. the exact
  hypotenuse height `c(w) = m_w^2 + n_w^2` of the seed pair. `heightR` is the
  same function on a state. (The combinatorial bijection between words and
  ordered 3x3 Berggren triples is not re-proved here, as in earlier rounds.)

Run analysis and majorant:

- `runsOf` uses `List.splitBy` to split a word into maximal equal-letter runs
  `List (Bool × ℕ)`; `expandRuns_runsOf` reconstructs the word and `runsOf_alt`
  proves runs alternate and have positive lengths.
- `applyRun_A_formula` and `applyRun_C_formula` give exact formulas
  `A^ℓ(m,n) = (m+ℓ(m-n), n+ℓ(m-n))`, `C^ℓ(m,n) = (m+2ℓn, n)`.
- Slope invariants `Pos`, `High` (`m ≤ 2n`), `Low` (`3n ≤ m`) yield exact run
  lower bounds `applyRun_A_coord_low`, `applyRun_C_coord_high`, hence
  `height_rpow_le_runProd`: for nonempty alternating runs,
  `heightR (runFold rs seed)^(-49/50) ≤ ∏ runWeight` where
  `runWeight` uses `wA ℓ = (1 + 2ℓ/3)^(-49/25)` for A-runs and
  `wC ℓ = (1 + ℓ)^(-49/25)` for C-runs (with value 0 at `ℓ=0`).
- The first run is handled separately (`first_run_m_bound`); subsequent runs
  use `altFrom_m_bound`. All inequalities are rational after raising to the
  25th power in `rpow_neg_pp_le`; no numerical native evaluation is used.

Rational run-weight bounds (verified in Lean):

- `summable_wA`, `summable_wC`: comparison with the `p`-series at `p=49/25`.
- `head_bounds`: 28 explicit block bounds on depths `1..127` (block starts
  `[1,2,...,11,12,14,16,18,21,24,28,32,37,43,50,58,67,78,91,106,123]`, each
  evaluated with `norm_num`) give
  `∑_{ℓ<128} wA ℓ ≤ 1.16` and `∑_{ℓ<128} wC ℓ ≤ 0.69`.
- `tsum_tail_wA_le`, `tsum_tail_wC_le`: dyadic Cauchy condensation
  (`Finset.le_sum_condensed`) with the rational comparison
  `2^(1-49/25) ≤ 17/33` (`two_rpow_le_q`) gives tails
  `∑_{k≥0} wA(k+128) ≤ 2/25` and `∑_{k≥0} wC(k+128) ≤ 1/20`.
- Combining head and tail: `tsum_wA_le : ∑' wA ≤ 5/4`,
  `tsum_wC_le : ∑' wC ≤ 3/4`.

Summability over words:

- Words are encoded as `WordCode = Bool × (List (ℕ×ℕ) × Option ℕ)` pairing
  alternating run lengths; `decodeCode_codeOf` proves the encoding is a
  right inverse to decoding (surjectivity), and `height_rpow_le_codeWeight`
  proves `height w^(-49/50) ≤ codeWeight (codeOf w)`.
- `pairWeight` has total sum `(∑ wA)(∑ wC) ≤ 15/16 < 1`
  (`tsum_pairWeight_le`); `summable_list_prod` proves arbitrary list products
  of weights with total sum `<1` are summable. `codeWeight_summable` then
  follows by finite products (`Summable.mul_of_nonneg` / `summable_prod_of_nonneg`).
- `summable_height_rpow` uses `summable_of_sum_le` with the code majorant;
  `parabolic_height_summable` restates it with the literal rational exponent
  `-(49/50 : ℝ)`.

## 3. `TwinForestD5.lean` and the D=5 Round-25 audit

The Round-25 audit (`round25/forest-d5-audit.md`) established that the
"`h(-D)` disconnected forests / twin-forest difference = pure L-product"
claim is false as stated for D=5:

- `K = Q(√-5)` has discriminant `-20`, ring of integers `Z[√-5]`, class group
  `G = C₂ = G[2]`; the split-only untwisted series is
  `S_5(s) = 2 ζ(s)L(s,χ_-20) / ((1+2^{-s})(1+5^{-s}) ζ(2s))`, a single Euler
  product, not two trees. Positive-cone integral orthogonal transformations mix
  the two ideal classes; the full signed small-matrix graph is one connected
  component.
- With explicit class labels, `T_1 - T_g = 2 L(s,χ_-4)L(s,χ_5) /
  ((1-2^{-s})(1-5^{-s}) ζ(2s))`; the isolated character is the genus Hecke
  class character `χ_g` (factoring as `χ_-4 χ_5`), not `χ_-20`, and the
  local correction denominator is required. The pure product in the latest
  paper's Theorem 5.3 is missing these factors.

`TwinForestD5.lean` formalizes only what is unconditionally finite algebra:

- `genusChar : ClassGroup5 := ZMod 2 → ℚ` is the nontrivial character;
  `char_orthogonal`, `genusChar_sq`, `genusChar_values` give finite-group
  orthogonality.
- `classDifference_eq_weighted_char`:
  `(∑ a in filter (cl a=0), wt a) - (∑ a in filter (cl a=1), wt a)
   = ∑ a in s, wt a * genusChar (cl a)`.
- `classDifference_plus_total`: the two class series add to the total sum.
- `localCoeff`, `localCoeff_pos`, `local_factor_identity`: formal split-prime
  coefficient identity for `(1-X²)/(1-aX)² = 1 + ∑_{n≥1} 2a^n X^n` when
  `a²=1`.

Not formalized (analytic/out of scope): Euler-product convergence, Dirichlet/
Hecke L-functions as analytic objects, the explicit D=5 parametrizations and
class-number computation `h(-20)=2`, and the coefficient checks through
`c ≤ 1000`. The finite Lean module is an honest finite-group/local-factor
substitute, not a proof of the paper's twin-forest formula.

## 4. Audit of latest paper Section 6 claims vs. actual Lean scope

| Section 6 claim | Actual declarations | Correction / exact scope |
|---|---|---|
| `BoundaryCorrection.lean` "formally verifies the D4 orbit decomposition ... establishing Theorem 3.1 with zero sorry" | `primSet_card_eq_sum_parts`, `interiorOppPart_card`, `oddOddInteriorPart_card`, `boundary_partition_counts`, `boundary_partition_coeff`, `boundary_partition_formal_dirichlet` | True at the finite coefficient level: finite D4 orbit/decomposition and coefficient identity `primCoeff = 4δ₁ + 4δ₂ + 8 treeCoeff + 8 scaleTwo treeCoeff` as `ℕ → ℚ`. It does **not** prove convergence or the analytic Dirichlet-series identity `∑ N^{-s}`, the Dedekind factorization `Z_{Z[i]}=4ζ(s)L(s,χ_-4)`, the residue `π`, or the Euclid-pair-to-triple bijection. Section 6 should say "coefficient-level D4 partition / formal Dirichlet coefficient identity", not "establishing Theorem 3.1". |
| `PerronKernel.lean` "formally verifies the Perron pole-leakage bound `M(t;X)=O(X^{1/2}/(1+|t|))` and exponential Mellin decay of Gaussian kernels" | `perron_pole_leakage`, `perron_kernel_abs_le`, `perron_pole_leakage_bound` | Only the algebraic identity for the real part of `π X^{1/2+it}/(1/2+it)` and the rational bound `|(½cosθ+t sinθ)/(¼+t²)| ≤ 4/(1+|t|)` (`|M|≤4π√X/(1+|t|)`) are proved. There is **no** Perron formula, contour/truncation, `Res_{s=1} Z=π` (requires `L(1,χ_-4)=π/4`), zero-resonance estimate, or Gaussian-kernel/Mellin exponential decay in this file. The latter phrase should be removed or attributed to an unformalized analytic input. |
| "Core modules (`ClosedForm.lean`, `BerggrenHyperbolicGeodesics.lean`, `RationalScale/`, `GlnArtin/`) complete the verified backbone" | See Round-25 audit | `ClosedForm.lean` proves the Euler-product identity for `g`, not the tree-node bijection; `BerggrenHyperbolicGeodesics.lean` is not in `berggren-zeta` (only a copied Catalog dependency under `catalog-additions`/`audit-catalog`); `RationalScale/` is algebraic/formal scaling, not analytic functoriality, and `RootSystemHeightZeta.lean` still has pre-audit transposed `C2/G2/B2/B3/C3` formulas per `ERRATA.md`; `GlnArtin/` is abstract/existential with conditional class-number inputs, no explicit fields or analytic continuation. |
| Repository-wide "zero unproven placeholders (`sorry`) and audited axiom dependencies" | Round-25 audit | No code `sorry` in the named new project files, and new Round-26 files use only standard axioms. But `native_decide` still occurs in `mzv/Mzv/ShuffleTwoTwo.lean` and copied `catalog-additions/Algebra/BerggrenPellComplete.lean`, introducing `Lean.ofReduceBool`/`Lean.trustCompiler`; the paper must disclose nonstandard axioms whenever claiming repository-wide axiom cleanliness. |

Section 5.3 corrections also apply to the latest paper:

- **D=5 twin forests:** replace the two-forest/class-number claim and the pure
  `2L(s,χ_-4)L(s,χ_5)` formula by the class-labelled genus-Hecke formula
  including `[(1-2^{-s})(1-5^{-s})ζ(2s)]^{-1}`, and note the total `S_5` is one
  Euler product with `χ_-20` (as in `round25/forest-d5-audit.md`).
- **Parabolic submonoid abscissa:** latest paper line 143/165 states
  `δ_AC ≈ 0.703`; the Round-25 numerical/computer-assisted audit gives
  `δ ≈ 0.828` (window roughly `[0.80,0.86]`), not `0.703`. Also
  `c_d ~ 4d²` is only a pure-ray approximate; exact pure formulas are
  `c_A(n)=2n²+6n+5`, `c_C(n)=4n²+8n+5`, while mixed words are hyperbolic
  (alternating rate `2+√3`). Our Lean theorem proves convergence at
  `σ₀=49/50`, not the sharp `δ` and not `0.703`.
- **Generic-boundary language:** no claim that `{A,C}*` yields a new
  Selberg/Maass spectrum or a pole at `s=1`; the theorem here is purely height
  summability.

## 5. Build, axioms, and reproducibility

Commands run from `~/newmath/lean/berggren-zeta`:

```
lake build
# exit 0: Build completed successfully (8038 jobs)
lake env lean scripts/check_axioms.lean
# exit 0; all printed declarations:
# [propext, Classical.choice, Quot.sound]
```

New printed declarations in `scripts/check_axioms.lean`:
`parabolic_height_summable`, `height_rpow_le_codeWeight`, `codeWeight_summable`,
`head_bounds`, `tsum_wA_le`, `tsum_wC_le`,
`classDifference_eq_weighted_char`, `local_factor_identity`.
No `sorry`, `admit`, `native_decide`, or new `axiom` occurs in the new files.

## 6. Honest limitations and possible refinements

- The theorem proves convergence at the conservative rational exponent
  `49/50`, not the sharp abscissa `δ_AC ≈ 0.828`; lowering `σ₀` would require
  tighter run-majorants and rational interval bounds.
- The proof bounds height above by a **run-length majorant** and then encodes
  runs; it does not prove meromorphic continuation beyond `σ₀`, location of
  poles in `Re s < σ₀`, Ruelle resonance spectral gaps, or any Euler-product/
  arithmetic functional equation for `{A,C}*`.
- The 28-block head table and tail constants are fixed rational certificates
  (mechanically checked by kernel `norm_num`, no compiler-trust axioms); they
  are not extracted from an external floating-point oracle at build time.
- `TwinForestD5.lean` is intentionally finite/algebraic; all analytic
  L-function continuation and the explicit D=5 class-number/parametrization
  theorems remain unformalized and are reported as open analytic inputs.
