# Round 27 Lean formalization and Section 6 audit

**Date:** 2026-12-31. **Scope:** all writes are under `~/newmath`; `~/lean`
(read-only Catalog/Mathlib) was not modified. Project:
`~/newmath/lean/berggren-zeta`.

## 1. Summary

- Added `BerggrenZeta/CubicForestD23.lean` (322 lines), a sorry-free finite
  coefficient / cubic class-character module for the Round-26 `D = -23`
  formulas. It defines `Q1,Q2,Q3`, proves `Q2(x,y)=Q3(x,-y)` and the resulting
  representation-count equalities `repCount Q2 = repCount Q3` (and primitive
  version), proves the coefficient identities
  `signedCoeff = 2 * lCoeff` and
  `signedCoeff = 2 * classCharacterCoeff`, and formalizes finite `C_3`
  character orthogonality (`chi3_sum_zero`, `chi3_sq_sum_zero`, `chi3_cube`).
  It does **not** state analytic convergence, residue cancellation, or an
  Artin/Hecke `L`-function identity; those are listed explicitly as an analytic
  gap in the module docstring.
- Improved `BerggrenZeta/ParabolicSubmonoid.lean` (now 2773 lines) from the
  Round-26 exponent `49/50` to the explicit bound
  `σ₀ = 19/20 = 0.95`:
  `BerggrenZeta.Parabolic.parabolic_height_summable :
  Summable (fun w : List Bool => (height w) ^ (-(19/20 : ℝ)))`.
  The old `49/50` statement is retained as
  `parabolic_height_summable_49_50`. The false plan bracket
  `0.68 < δ < 0.72` is **not** formalized; the theorem is only an upper bound
  `δ ≤ 19/20`, not the true `δ ≈ 0.82895` and not a lower bound.
- Updated `BerggrenZeta.lean`, `scripts/check_axioms.lean`, and `README.md`.
  `lake build` exits 0 (8039 jobs); every checked declaration uses only
  `[propext, Classical.choice, Quot.sound]` (except the pure integer identity
  `Q2_eq_Q3_neg_y`, which uses `[propext, Quot.sound]`). No `sorry`, `admit`,
  `native_decide`, or new `axiom` occurs in either Round-27 file.

## 2. `CubicForestD23.lean`: exact definitions and declarations

Namespace `BerggrenZeta.CubicForestD23`.

Forms and reflection symmetry: `Q1 x y = x^2 + x*y + 6*y^2`,
`Q2 x y = 2*x^2 + x*y + 3*y^2`, `Q3 x y = 2*x^2 - x*y + 3*y^2` on `ℤ`;
`Q2_eq_Q3_neg_y : Q2 x y = Q3 x (-y)`, plus `Q2_neg_y_eq_Q3` and
`Q3_eq_Q2_neg_y`.

Coefficient-level representation counts:
`repCount (Q : ℤ → ℤ → ℤ) (n : ℕ) : ℕ :=
Nat.card {p : ℤ × ℤ // Q p.1 p.2 = (n : ℤ)}`.
- `primRepCount` adds `Nat.Coprime p.1.natAbs p.2.natAbs`.
- `repEquivQ3 n : {p // Q2 ... = n} ≃ {p // Q3 ... = n}` via
  `(x,y) ↦ (x,-y)`; hence `repCount_Q2_eq_Q3 : repCount Q2 n = repCount Q3 n`.
- `primRepEquivQ3` preserves coprimality (`Int.natAbs_neg`), giving
  `primRepCount_Q2_eq_Q3`.
- `formalZ Q n = (repCount Q n : ℚ)`;
  `formalZ_Q2_eq_Q3 : formalZ Q2 = formalZ Q3` (function-level equality).
- `signedCoeff n = r1(n) - (1/2)(r2(n)+r3(n))`;
  `signedCoeff_eq_sub : signedCoeff n = r1(n) - r2(n)`;
  `lCoeff n = (1/2)(r1(n)-r2(n))`;
  `signedCoeff_eq_two_lCoeff : signedCoeff n = 2 * lCoeff n`;
  `formal_signed_eq_two_L` (function-level).
  Primitive analogues `primFormalZ_Q2_eq_Q3` and
  `primSignedCoeff_eq_two_primLCoeff` are also proved.

Cubic class-character / orthogonality algebra:
`chi3 (w : ℂ) : Fin 3 → ℂ := ![1, w, w^2]`.
- Under `hw : w^2 + w + 1 = 0`:
  `chi3_sum_zero : ∑ k : Fin 3, chi3 w k = 0`;
  `chi3_sq_sum_zero : ∑ k, chi3 w k * chi3 w k = 0`;
  `chi3_cube : chi3 w k ^ 3 = 1`.
- `characterCombination w S0 S1 S2 = S0 + w*S1 + w^2*S2`;
  `characterCombination_eq_signed` proves that when `S1 = S2` (complex
  conjugation symmetry of the two non-principal classes), the full character
  combination equals `S0 - (1/2)(S1 + S2)`.
- `classCharacterCoeff w n = (1/2)(r1 + w*r2 + w^2*r3)`;
  `classCharacterCoeff_eq_lCoeff` proves equality with `lCoeff n` over `ℂ`
  under `hw`. Consequently
  `signedCoeff_eq_two_classCharacter :
  (signedCoeff n : ℂ) = 2 * classCharacterCoeff w n`, and the formal function
  identity `formal_signed_eq_class_character`; primitive versions
  `primClassCharacterCoeff_eq_primLCoeff` and
  `primSigned_eq_two_primClassCharacter` are also proved.

Honest limitations / analytic gap stated in the file:

- `repCount` uses `Nat.card` on the representation subtype; for `n > 0` this is
  the finite representation count, but positive-definiteness/finiteness of the
  subtype is not separately proved. Equality of counts is proved by explicit
  bijection for every `n`, so it is unconditional.
- No infinite Dirichlet series, convergence, residue `2π/√23`, Dedekind product,
  `1/ζ(2s)` factor, or identification with the `S_3` Artin `L`-function of
  `η(τ)η(23τ)` is formalized. The cube-root relation is an explicit hypothesis
  (`hw`), not a construction of a primitive cube root in `ℂ`.
- Thus the plan target "prove `Z_Q2=Z_Q3` and algebraic cancellation of the
  `s=1` pole" is corrected to coefficient equality and finite
  coefficient/class-character cancellation algebra; analytic residue
  cancellation/entireness remains open.

## 3. `ParabolicSubmonoid.lean`: improved explicit bound `σ₀ = 19/20`

Definitions unchanged: `gen true = A(m,n)=(2m-n,m)`,
`gen false = C(m,n)=(m+2n,n)`, `seed=(2,1)`, `height w = m_w^2 + n_w^2`
over the two-generator monoid `{A,C}*`.

Changes made for the improved bound: `pp = 19/10`, `ssig = 19/20`;
`rpow_neg_pp_le` uses power `10` (`B^10 * x^19`) instead of `25/49`.
- The rational run-weight bounds use a 51-block `norm_num` certificate over
  depths `1..1023` (cutoff `1024`):
  `head_bounds : ∑_{l<1024} wA l ≤ 1.28 ∧ ∑_{l<1024} wC l ≤ 0.756`.
- Dyadic tail cutoff is `1024 = 2^10`, `qconst = 27/50` satisfying
  `2^(1-pp)=2^(-9/10) ≤ 27/50` (`two_rpow_le_q`), with frozen bounds
  `wA 1024 ≤ 1/240000`, `wC 1024 ≤ 1/500000`. The tail lemmas give
  `∑ wA(k+1024) ≤ 2/125` and `∑ wC(k+1024) ≤ 1/125`.
- Combining head and tail:
  `tsum_wA_le : ∑' k, wA k ≤ 13/10`,
  `tsum_wC_le : ∑' k, wC k ≤ 153/200`;
  `tsum_pairWeight_le : ∑' q, pairWeight q ≤ 199/200 < 1`
  (product `(13/10)(153/200) = 1989/2000`).
- Main theorem and retained old exponent:
  ```lean
  theorem BerggrenZeta.Parabolic.parabolic_height_summable :
      Summable (fun w : List Bool => (height w) ^ (-(19/20 : ℝ)))

  theorem BerggrenZeta.Parabolic.parabolic_height_summable_49_50 :
      Summable (fun w : List Bool => (height w) ^ (-(49/50 : ℝ)))
  ```
  The second follows from `one_le_height` and exponent comparison. The proof
  remains a rational run-length majorant + Cauchy condensation, not
  "finite-depth contraction" as worded in the paper.
- Limitations: this proves only convergence of the height Dirichlet series for
  `Re s > 19/20` (absolute at `s=1`), hence an upper bound on the abscissa; it
  does not prove the sharp `δ ≈ 0.82895`, a lower bound, meromorphic
  continuation, or any Ruelle resonance/spectral gap. The plan's
  `0.68 < δ < 0.72` target is false and was not formalized.

## 4. Audit of `round27/latest-paper.tex` Section 6 and related claims

| Paper claim / item | Actual Lean declarations | Correction / exact scope |
|---|---|---|
| Section 6: `ParabolicSubmonoid.lean` "complete machine-checked proof that `{A,C}*` has abscissa `<1` via finite-depth contraction; certifies convergence at `s=1` and no pole at `s=1`" | `Parabolic.parabolic_height_summable : Summable (height^(-19/20))`; `parabolic_height_summable_49_50` (Round-26 retained); `head_bounds`, `tsum_wA_le`, `tsum_wC_le`, `tsum_pairWeight_le` | True statement is: explicit rational exponent `σ₀=19/20<1` summability via run-length majorant, 51-block rational certificate and dyadic Cauchy condensation. It implies absolute convergence on `Re s≥19/20` (including `s=1`), but does not prove the sharp abscissa `0.82895`, meromorphic continuation, the pole at `δ`, or spectral gaps; "finite-depth contraction" is not the proof method. |
| Section 6: `TwinForestD5.lean` "formally verifies algebraic/analytic structure of `D=5` twin-forest identity `Z_F1 - Z_F2 = 2 L(s,χ_-4)L(s,χ_5)`, locking in genus pole cancellation" | `TwinForestD5.classDifference_eq_weighted_char`, `classDifference_plus_total`, `local_factor_identity` (112 lines) | Only finite `ZMod 2` class-label Fourier identity and split-prime local coefficient algebra are proved. No geometric two-forest theorem, no analytic `L`-function, no Euler-product convergence, no `2L(s,χ_-4)L(s,χ_5)` identity, and no pole cancellation/entireness. The actual class-labelled formula requires `[(1-2^{-s})(1-5^{-s})ζ(2s)]^{-1}` and is not entire. Section 6 must not call this "analytic structure" or the paper's Theorem 5.3 identity. |
| Section 6 / abstract: `BoundaryCorrection.lean` "formally verifies `D4` orbit decomposition ... establishing Theorem 3.1" | `primSet_card_eq_sum_parts`, `interiorOppPart_card`, `oddOddInteriorPart_card`, `boundary_partition_counts`, `boundary_partition_coeff`, `boundary_partition_formal_dirichlet` | True at the finite coefficient/formal Dirichlet coefficient level (`ℕ → ℚ`): D₄ partition and `primCoeff = 4δ₁+4δ₂+8 treeCoeff + 8 scaleTwo treeCoeff`. No convergence, analytic `∑ N^{-s}` identity, Dedekind product, residue `π`, or Euclid-pair-to-triple bijection. |
| Section 6 / intro: `PerronKernel.lean` (and Round-26 wording "Perron pole-leakage bound and exponential Mellin decay") | `perron_pole_leakage`, `perron_kernel_abs_le`, `perron_pole_leakage_bound` | Only the exact algebraic real-part identity for `π X^{1/2+it}/(1/2+it)` and rational bound `|(½cosθ+t sinθ)/(¼+t²)| ≤ 4/(1+|t|)` (hence `|M|≤4π√X/(1+|t|)`). No Perron formula, contour/truncation, `Res_{s=1} Z=π`, `L(1,χ_-4)=π/4`, zero resonances, or Gaussian/Mellin exponential decay is formalized. |
| Section 6 ("core modules") / project claims: `GlnArtin/` | `GlnArtin/Hilbert.lean`, `RayClass.lean`, `Arithmetic.lean`, `RealQuadratic.lean`, `CatalogBridge.lean`; e.g. `exists_isHilbertClassField`, `exists_artinTransport`, `classNumber_quad5_eq_two`, `classNumber_quad23_eq_three` | Abstract/existential class-field theory only: `exists_*` are unconditional for every number field via vendored `ClassFieldTheory.existence_theorem` but produce `∃ L`, not explicit fields; class-number theorems are conditional on `Quad5ClassNumberInputs` / `Quad23ClassNumberInputs`; `AdjoinRoot (X²+23)` is the nonmaximal order. No analytic `L`-functions or Chebotarev compatibility. 78 checked declarations, standard axioms. |
| Section 6 / older claims: `RationalScale/RootSystemHeightZeta.lean` | `c2DataW1`, `g2DataW1`, `g2DataW2`, `b2DataW2`, etc. | Per `ERRATA.md` and Round-25 audit, the file still contains pre-audit transposed `C2/G2/B2/B3/C3` tables/formulas; do not cite those named non-simply-laced closed forms as corrected. Abstract face framework, `A3ω2`, `D4ω1`, `C2ω2/B2ω1`, and rank-2 `CatalogHeightZeta` bridge survive. `RationalScale/` also formalizes algebraic/formal scaling, not analytic functoriality `Z_H(αs)`. |
| Section 6: "zero `sorry`s and standard foundational axioms" (repository-wide reading) | Round-27 files: no `sorry`/`admit`/`native_decide`/new `axiom`; checked declarations standard axioms | Scope-limited: the new `berggren-zeta` Round-27 declarations are clean and standard-axiom. Repository-wide, `mzv/Mzv/ShuffleTwoTwo.lean` and copied `catalog-additions/Algebra/BerggrenPellComplete.lean` still use `native_decide`, introducing `Lean.ofReduceBool` and `Lean.trustCompiler`; paper must disclose nonstandard axioms whenever claiming repository-wide axiom cleanliness. |

## 5. Build, axioms and reproducibility

Commands run from `~/newmath/lean/berggren-zeta`:
```
lake build
# exit 0: Build completed successfully (8039 jobs)
lake env lean scripts/check_axioms.lean
# exit 0; all printed declarations depend on
# [propext, Classical.choice, Quot.sound]
# (Q2_eq_Q3_neg_y only on [propext, Quot.sound])
```

Newly printed declarations include `Parabolic.parabolic_height_summable`,
`parabolic_height_summable_49_50`, `CubicForestD23.Q2_eq_Q3_neg_y`,
`repCount_Q2_eq_Q3`, `primRepCount_Q2_eq_Q3`, `formalZ_Q2_eq_Q3`,
`signedCoeff_eq_two_lCoeff`, `characterCombination_eq_signed`,
`chi3_sum_zero`, `chi3_sq_sum_zero`, `classCharacterCoeff_eq_lCoeff`,
`signedCoeff_eq_two_classCharacter`, `primSigned_eq_two_primClassCharacter`.
Forbidden-token check over modified/new `berggren-zeta` files
(`sorry|admit|native_decide|axiom`) returns no matches.

## 6. Honest bottom line

Round 27 delivers two genuinely new, standard-axiom Lean results at honest
finite/algebraic scope: (i) the explicit improved parabolic convergence bound
`σ₀=19/20` (better than Round-26 `49/50`, still far from the sharp
`δ≈0.82895`), and (ii) the finite `D=-23` form-symmetry, representation-count,
signed-coefficient, and `C_3` character-combination algebra. It corrects the
false `0.68<δ<0.72` target and the Section 6 overclaims about analytic
`L`-functions, twin forests, Perron/Mellin analysis, and repository-wide axioms.
The full analytic statements of the paper (Epstein convergence/residues,
nonabelian `S_3` Artin `L`-function identification, sharp abscissa/Ruelle
spectrum, and `1/ζ(2s)` primitive factors) remain unformalized.
