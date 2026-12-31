# Round 29 — Prove2me → newmath Lean 4 bridge

**Date:** 2026-12-31.
**Project:** `~/newmath/lean/prove2me-bridge/`.
**Build log:** `~/newmath/round29/output_round29_prove2me_bridge.txt`.
**Toolchain:** `leanprover/lean4:v4.33.1`.
**Mathlib:** read-only path `/home/raver1975/prove2me_workspace/.lake/packages/mathlib`,
commit `0df444a360eaa60ab8c11dca51a86af692955474`.
**Sources:** Prove2me API `https://prove2.me/api/v1`; credentials were used only to read
theorem records and accepted submission sources. Nothing was submitted to Prove2me.

## 1. Verdict

Six genuine Prove2me theorems were integrated with their platform proof sources and
compiled in a standalone Lean project. `lake build` exits 0 after a clean rebuild of the
project (`8727` jobs, `Build completed successfully (8727 jobs).`), and all 13 checked
declarations depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`,
`admit`, or extra axiom appears in the project sources (`grep` exit code 1, no matches).

## 2. Integrated Prove2me theorems

Each theorem URL is `https://prove2.me/api/v1/theorems/<theorem_id>`.

| # | Platform theorem | theorem_id | Accepted submission_id | Source file copied into `Prove2meBridge/` |
|---|---|---|---|---|
| 1 | `BinaryQuadraticForm.formClasses_equiv_idealClasses` | `475e0f86-54a9-4223-803d-761d10de21e3` | `325ded7d-d12a-4fc8-959e-6b6247359b62` | `BinaryQuadraticForm.lean` |
| 2 | `BinaryQuadraticForm.card_automorphs` | `91b6fe9c-c596-4c60-a866-47e157060723` | `59f90cd9-dafa-4daf-aec0-40a6ba30917c` | `BinaryQuadraticFormCard_automorphs.lean` |
| 3 | `BinaryQuadraticForm.existsUnique_reduced_and_finite` | `fb451f8d-6e7d-4548-bead-36fb1b7dc088` | `6874fb20-ce0f-48c4-b9ab-ad0fd08086e8` | `BinaryQuadraticFormExistsUnique_reduced_and_finite.lean` |
| 4 | `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le` | `f51c6b41-4567-5454-a039-89f71e554a69` | `536d5d1c-05ee-4d5a-ba05-8ce01e966d3a` | `FractionalTorusHeatTraceShortest.lean` |
| 5 | `FractionalTorusHeatTrace.epsteinZeta_summable_and_bound` | `6b58c34d-efc1-58e5-8e2f-31646f247d39` | `d48d456b-d6c0-4557-84f1-e4fda4657ad7` | `FractionalTorusHeatTrace.lean` |
| 6 | `RationalLargeSieve.primitive_detector` | `18a07704-7716-5608-af60-567b7542fae8` | `f57620ba-df56-47dc-bd9c-b1f685e9f68a` | `RationalLargeSieve.lean` |

All six have platform status **Proved** and `mathlib_rev`
`0df444a360eaa60ab8c11dca51a86af692955474`. Their Prove2me metadata are:
- `BinaryQuadraticForm.formClasses_equiv_idealClasses`: Gauss–Dedekind correspondence
  between primitive positive-definite binary quadratic forms and ideal classes; Cox,
  *Primes of the Form x² + ny²*, Thm 7.7; Dedekind 1894; Gauss 1801.
- `BinaryQuadraticForm.card_automorphs`: automorph count is 4 for `-4·content²`, 6 for
  `-3·content²`, else 2; Gauss 1801, Cohen GTM 138 §5.3, Diamond–Shurman Ch. 2.
- `BinaryQuadraticForm.existsUnique_reduced_and_finite`: unique reduced representative
  and finiteness of reduced forms; Gauss arts. 171–172, Lagrange 1773, Cox Thm 2.8.
- `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le`: positivity and lower bound
  of `shortestNonzeroLength`; Cassels, *Geometry of Numbers*.
- `FractionalTorusHeatTrace.epsteinZeta_summable_and_bound`: summability, positivity and
  uniform tail bound for `∑_{n∈L\{0}} ‖n‖^{-s}` for `s > d`; Epstein 1903.
- `RationalLargeSieve.primitive_detector`: `∑_{d|n} μ(d)·kerAvg ψ (n/d)` is 1 iff `ψ`
  is primitive, else 0; E. Glazer with GPT-6.3 Astra, *Prime gaps of at most 158*,
  Appendix D eq. (rat:detect), method of M. P. Young (Acta Arith. 214, 2024).

## 3. Platform definitions copied

Copied verbatim into `Definitions/` with provenance headers. All are platform
definitions at the same Mathlib revision, and each header carries its definition name,
theorem_id, URL, and original source citation.

| File | Definition name | definition_id |
|---|---|---|
| `Definitions/Def_RationalLargeSieve_pairs.lean` | `RationalLargeSieve_pairs` | `969b41f9-d153-51f5-a050-9e1e36e98ba0` |
| `Definitions/Def_FractionalTorusHeatTrace_Lattice.lean` | `FractionalTorusHeatTrace_Lattice` | `af2d6ba3-280f-5476-b218-748c53cf33e5` |
| `Definitions/Def_FractionalCalc_mittagLeffler.lean` | `FractionalCalc_mittagLeffler` | `0fc589d1-1414-4c5c-9823-b7c3531d049b` |
| `Definitions/Def_FractionalTorusHeatTrace_Resurgence.lean` | `FractionalTorusHeatTrace_Resurgence` | `e6c26999-3ae1-5ee9-858e-0d4ba2da2090` |
| `Definitions/Def_RPLib_S3_HurwitzA.lean` | `RPLib_S3_HurwitzA` | `cec92332-ce34-4382-aeb5-395262175e46` |
| `Definitions/Def_RPLib_S3_HurwitzB.lean` | `RPLib_S3_HurwitzB` | `f6f5a67f-96d2-4c9e-8c40-af1f5a2a67f2` |
| `Definitions/Def_RPLib_S3_DWSTateQ1.lean` | `RPLib_S3_DWSTateQ1` | `994f20ee-9b94-4300-a040-16507ce56ed6` |
| `Definitions/Def_RPLib_S3_DWSTateQ2.lean` | `RPLib_S3_DWSTateQ2` | `84570b94-a4d7-4ab2-bffd-5fdb34cfc3bf` |
| `Definitions/Def_RPLib_S3_DWSTateQ3.lean` | `RPLib_S3_DWSTateQ3` | `a40f6bde-50b4-4574-9f4e-2c9e6ac93419` |
| `Definitions/Def_RPLib_S3_DWSTateQ4.lean` | `RPLib_S3_DWSTateQ4` | `9b2b99bf-01f8-4ad3-8f42-00a9e45f1bb4` |
| `Definitions/Def_RPLib_S3_DWSTateQ5.lean` | `RPLib_S3_DWSTateQ5` | `92992f9a-f830-4f00-8e57-11940b48d6ba` |
| `Definitions/Def_RPLib_S3_DWSTateQ6.lean` | `RPLib_S3_DWSTateQ6` | `bd49260e-7241-4ab6-a1b6-d07432d72241` |

## 4. Adaptations (complete list)

1. **Definitions:** copied verbatim, with only a leading provenance comment added. Original
   `import Definitions.Def_*` lines are preserved because the same paths exist under
   `~/newmath/lean/prove2me-bridge/Definitions/`.
2. **Proof files:** copied from the accepted `solution.lean` returned by
   `GET /api/v1/submissions/<id>/solution`; the final `theorem solution` was renamed to
   the platform theorem's fully qualified name.
3. **One redirected import:** in `Prove2meBridge/FractionalTorusHeatTrace.lean`, the
   line `import Theorems.Thm_FractionalTorusHeatTrace_shortestNonzeroLength_pos_and_le`
   became `import Prove2meBridge.FractionalTorusHeatTraceShortest` (that local module
   contains the copied proof of the shortest-length theorem). No proof body was changed.
4. **Project setup:** `lakefile.toml` declares the read-only mathlib path and two lean
   libraries, `Definitions` and `Prove2meBridge`; `lean-toolchain` pins v4.33.1.
   `Prove2meBridge/Basic.lean` re-exports `Prove2meBridge/NewmathLinks.lean`.

## 5. Newmath bridge corollaries

`Prove2meBridge/NewmathLinks.lean` adds:

- `NewmathBridge.GaussDedekindConclusion`: the Prove2me conclusion packaged for a
  concrete discriminant; `gaussDedekind_D_neg20` and `gaussDedekind_D_neg23` instantiate
  it at `QuadraticAlgebra ℤ (-5) 0` (`D = -20`) and `QuadraticAlgebra ℤ (-6) 1`
  (`D = -23`), with ideal maps `I A B = (A, (-(b+B)/2))`.
- `NewmathBridge.reducedForms_D_neg20`: exact reduced forms
  `{[1,0,5], [2,2,3]}`; `NewmathBridge.reducedForms_D_neg23`: exact reduced forms
  `{[1,1,6], [2,1,3], [2,-1,3]}` (both by kernel `decide`).
- `NewmathBridge.epsteinZeta_stdLattice2_two_mul`: at `d = 2` and the standard square
  lattice `stdLattice2 = span ℤ (range (EuclideanSpace.basisFun (Fin 2) ℝ).toBasis)`,
  for `s > 1`: summability of `‖n‖^{-2s}`, positivity of
  `FractionalTorusHeatTrace.epsteinZeta stdLattice2 (2*s)`, and the uniform tail bound
  `epsteinZeta (2s') ≤ shortestNonzeroLength^(2s-2s') * epsteinZeta (2s)` for `s' ≥ s`.
  This is the lattice form of the newmath Gaussian series `∑ (m²+n²)^{-s}`.
- `NewmathBridge.mobius_coprime_detector_2_3` (= 1) and
  `NewmathBridge.mobius_coprime_detector_2_4` (= 0): concrete evaluations of the
  copied Möbius coprimality detector `RationalLargeSieve.coprime_detector`.

## 6. Exact build and axiom-check output

Command and captured file:
```bash
cd ~/newmath/lean/prove2me-bridge
rm -rf .lake/build
lake build
lake env lean scripts/check_axioms.lean
```

Raw log details from `output_round29_prove2me_bridge.txt` (198 lines, 0 `error:` lines,
22 `warning` lines, all linter/deprecation warnings from verbatim platform sources plus
one style warning in `NewmathLinks.lean`):
- `Build completed successfully (8727 jobs).`
- `LAKE_BUILD_EXIT=0`
- `CHECK_AXIOMS_EXIT=0`
- `SORRY_GREP_EXIT=1` (no matches for `\b(sorry|admit)\b`).

Exact axiom output:
```
'BinaryQuadraticForm.formClasses_equiv_idealClasses' depends on axioms: [propext, Classical.choice, Quot.sound]
'BinaryQuadraticForm.card_automorphs' depends on axioms: [propext, Classical.choice, Quot.sound]
'BinaryQuadraticForm.existsUnique_reduced_and_finite' depends on axioms: [propext, Classical.choice, Quot.sound]
'FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'FractionalTorusHeatTrace.epsteinZeta_summable_and_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'RationalLargeSieve.primitive_detector' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.gaussDedekind_D_neg20' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.gaussDedekind_D_neg23' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.reducedForms_D_neg20' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.reducedForms_D_neg23' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.mobius_coprime_detector_2_3' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.mobius_coprime_detector_2_4' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.epsteinZeta_stdLattice2_two_mul' depends on axioms: [propext, Classical.choice, Quot.sound]
```
## 7. Honest limits / candidates not integrated

All the following were inspected via the API, but not integrated in this round:
- **`ClassNumberFormula.formClassNumber_eq_classNumber_neg`**
  (`835e4e46-fe53-5c8a-9273-82211d2ab7b4`): source is available, but its transitive
  platform closure requires 21 copied modules/theorem proofs (~124 KB), including
  `ClassNumberFormula.formClassNumber_eq_classNumber_model_neg`,
  `quadratic_adjoinRoot_discr`, `quadratic_integral_basis`, and several `BinaryQuadForm`
  ideal-class theorems. It was judged feasible in principle but too large for the time
  budget after six substantive theorems were already built.
- **`GlobalTheory.T.lattice_epstein_zeta_continuation`**
  (`fd5fc09b-4808-4590-8053-9a2459949296`): its accepted proof reduces to
  `GlobalTheory.epsteinZeta_shifted_continuation` and imports several
  `Development_AbelianVarietyTheory_*` definitions from the Riemann-hypothesis library;
  the full transitive closure was not reconstructed.
- **`SpherePacking.Gegenbauer.harmonicDimension_branch_sum`**
  (`d10fb6b1-eb5e-4a31-bf98-9b4cd03af9aa`): the accepted proof imports the platform
  `SpherePacking` (651 KB) and `MetricCodes` (2.8 MB) definition bundles and depends on
  `harmonicDimension_branch_step`; `harmonicDimension` was not present in the smaller
  `SpherePacking` bundle fetched during inspection, so extracting a minimal standalone
  definition set was deferred.
- **`e8_has_240_roots`** (`0a85bc2f-8966-47cd-8a87-098a09aadd45`) and
  **`e8_root_count_240`** (`4db0d60a-83f5-43f5-a06d-3f51738319ea`): accepted proofs are
  the trivial `rfl` facts `24 * 10 = 240` and `240 = 240`; they were excluded as
  not substantive bridge theorems.
- **`QseriesFormalization.PartIV.Ch20.ramanujanTau_*`**: proofs depend on other
  `Theorems.Thm_QseriesFormalization_*` theorems (`coeff_one_qPochInfPS`, etc.);
  not integrated in this round.
- **`LanglandsTunnell` / Hilbert class field / GlobalTheory families**: the search
  results are large theorem families whose proofs depend on extensive platform definition
  and theorem libraries; no source was reconstructed.
- Note: the Prove2me API returned HTTP 500 for a few long `q=` search strings during
  exploration; direct `theorem_name=` lookups and submission fetches worked. This did not
  affect the six integrated theorems.
- **Repository hygiene:** no file under `~/lean` was touched. The Prove2me checkout's
  mathlib remains at `0df444a360eaa60ab8c11dca51a86af692955474` with a clean `git status`;
  the pre-existing dirty state of `~/prove2me_workspace` was not modified by this task.
  Lake's dependency checkout for the bridge project lives under
  `~/newmath/lean/prove2me-bridge/.lake/`.
