# Round 35 Track 1 Lean report: MacWilliams dual certificate, genus-4 Schottky Gram matrix, level-14 Brandt matrices

**Date:** 2027-01-01 (Round 35). **Projects:** `~/newmath/lean/berggren-zeta/` (Lean `v4.28.0`, now 26 modules) and `~/newmath/lean/prove2me-bridge/` (Lean `v4.33.1`, now 14 modules; **40 modules total**, the 40-module milestone). **Boundary:** `/home/raver1975/lean` was never modified (`git -C /home/raver1975/lean status --short` empty, exit 0); all writes are under `~/newmath/lean/{berggren-zeta,prove2me-bridge}` and `~/newmath/round35`.

## 1. Summary

- Added `Prove2meBridge/MacWilliamsDualCertificate.lean` (291 lines): general finite-dimensional LP weak duality over `ℚ` plus an exact two-shell instantiation using the Round-34 constants `alphaCert = 5009/400` and `yCert = 423299135319721/604462909807314587353088`, explicit rational `A,b,c,x,y`, all four hypotheses proved, and concrete weak-duality conclusion.
- Added `BerggrenZeta/SchottkyGenus4Gram.lean` (475 lines): `4 × 4` Gram matrix `T4`, PSD identity, `GL₄(ℤ)` determinant invariance `det(Uᵀ T U)=det T` for `det U=±1`, even-lattice diagonal parity, and canonical `D₄` Gram matrix `TD4` with `det=4`, leading principal minors `2,3,4,4`, SOS positive definiteness, and `Matrix.PosDef` over `ℝ`.
- Added `BerggrenZeta/BrandtLevel14Commutativity.lean` (262 lines): level-14 Brandt matrices `B14(3)=[[1,3],[3,1]]`, `B14(5)=[[3,3],[3,3]]`, commutativity, Eisenstein/cusp right and left eigenvectors, traces/determinants, Ramanujan–Petersson bounds, finite eta-product coefficients `f14 = [0,1,-1,-2,1,0]`, and theta-vector identities.
- Updated `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`, and both READMEs.
- Both `lake build`s and both `lake env lean scripts/check_axioms.lean` runs exited `0`; zero `sorry`/`admit`/`native_decide`/new `axiom` in all three new files; all 336 + 180 checked declarations use only subsets of `[propext, Classical.choice, Quot.sound]`.
- Supporting exact scripts/outputs: `round35/brandt_level14_check.py` → `round35/output_brandt_level14_check.txt` (exit 0); `round35/macwilliams_certificate_check.py` → `round35/output_macwilliams_certificate_check.txt` (exit 0).

## 2. `Prove2meBridge/MacWilliamsDualCertificate.lean`

Namespace `MacWilliamsDualCertificate`; imports `Mathlib`.

**General theorem (exact statement).**
```lean
theorem lp_weak_duality {m n : ℕ} (A : Matrix (Fin m) (Fin n) ℚ)
    (b : Fin m → ℚ) (c : Fin n → ℚ) (x : Fin n → ℚ) (y : Fin m → ℚ)
    (hx : ∀ j, 0 ≤ x j)
    (hAx : ∀ i, (A *ᵥ x) i ≤ b i)
    (hy : ∀ i, 0 ≤ y i)
    (hAty : ∀ j, c j ≤ (Aᵀ *ᵥ y) j) :
    c ⬝ᵥ x ≤ b ⬝ᵥ y
```
Proof: the exact identity
`b ⬝ᵥ y - c ⬝ᵥ x = ∑ i, y i * (b i - (A *ᵥ x) i) + ∑ j, x j * ((Aᵀ *ᵥ y) j - c j)`
has two termwise nonnegative sums by `hx,hAx,hy,hAty`.

**Concrete Round-34 data (exact rational constants).**
- `alphaCert : ℚ := 5009 / 400` — `output_round34_leech_macwilliams.txt` line 132 (`alpha_frac = 5009/400` at benchmark `(Δ_env,σ)=(0.15,0.20)`).
- `yCert : ℚ := 423299135319721 / 604462909807314587353088` — output lines 136–137 (`y_frac`, exact binary value of the LP multiplier `y_LP`).
- `U1 : ℚ := 1 / S₂₄(α/4)` with `S₂₄(x)=∑_{n=0}^{24} xⁿ/n!`; explicit reduced fraction in Lean; `U1_eq_inv_taylor24` proves it equals the partial Taylor sum reciprocal. Value `≈ 4.369048216632199e-02`. This is the Round-34 script's certified shell bound `U = 1/S₂₄(x)` (`exact_dual_certificate`, because `eˣ ≥ S₂₄(x)`).
- Shell weights from `24`D ball volume `∝ r²⁴`: `shellW0 = 1/16777216 = (1/2)²⁴`, `shellW1 = 16777215/16777216 = 1-(1/2)²⁴`; rational volume budget `520 ≥ 12!/π¹² ≈ 518.249`.
- Explicit LP:
```lean
def lpA : Matrix (Fin 3) (Fin 2) ℚ := !![shellW0, shellW1; 1, 0; 0, 1]
def lpb : Fin 3 → ℚ := ![520, 1, 1]
def lpc : Fin 2 → ℚ := ![shellW0, shellW1 * U1]
def lpx : Fin 2 → ℚ := ![1, 0]
def lpy : Fin 3 → ℚ := ![yCert, shellW0 * (1 - yCert), shellW1 * (U1 - yCert)]
```

**Formalized declarations (exact names).**
- `lp_weak_duality` (general theorem above).
- `U1_eq_inv_taylor24`, `yCert_pos`, `yCert_lt_one`, `U1_pos`, `yCert_lt_U1`.
- Hypotheses: `concrete_x_nonneg : ∀ j, 0 ≤ lpx j`, `concrete_A_mulVec_le_b : ∀ i, (lpA *ᵥ lpx) i ≤ lpb i`, `concrete_y_nonneg : ∀ i, 0 ≤ lpy i`, `lpA_transpose_mulVec_lpy : lpAᵀ *ᵥ lpy = ![shellW0, shellW1 * U1]`, `concrete_A_transpose_mulVec_ge_c : ∀ j, lpc j ≤ (lpAᵀ *ᵥ lpy) j`.
- Bundled: `concrete_lp_hypotheses`, `concrete_weak_duality : lpc ⬝ᵥ lpx ≤ lpb ⬝ᵥ lpy`.
- Explicit values: `concrete_left_value : lpc ⬝ᵥ lpx = 1/16777216`, `concrete_right_value : lpb ⬝ᵥ lpy = 520*yCert + (1/16777216)*(1-yCert) + (16777215/16777216)*(U1-yCert)`, and `concrete_lp_upper_bound : 1/16777216 ≤ 520*yCert + (1/16777216)*(1-yCert) + (16777215/16777216)*(U1-yCert)`.
- Universal primal-feasible bound: `concrete_lp_optimal_upper_bound` (for every `x ≥ 0` with `lpA *ᵥ x ≤ lpb`, `lpc ⬝ᵥ x ≤ lpb ⬝ᵥ lpy`).

**Provenance / what is and is not certified.** The output file contains only the scalar `alpha_frac`, `y_frac`, `F_lo`, `F_hi`, `F_shell_upper`, etc.; it contains no explicit `A,b,c,x` and no JSON witness. The Lean instance is a genuine exact two-shell subproblem of the Round-34 radial shell LP, with explicit rational constants in Lean. `concrete_right_value` evaluates to `≈ 0.043690902617153` in unnormalized radial-integral units `J = ∫ exp(-αr²) d(r²⁴)`; physical fidelity is `F = (α¹²/12!) J`, so this coarse two-shell LP gives only an upper bound on `J`, not the tight `F_LP24 = 0.987627464698640`. The full 10000-shell LP, the continuous dual `D_norm(y) = yVα¹²/π¹² + 1 - y∑_{n=0}^{12} zⁿ/n!` (`z=-ln y`), the rational `π`/`ln y` interval arithmetic, `F_hi = 0.987627464698641`, and `F_Λ24` remain Python-certified in Round 34 (`round34/track3-leech-macwilliams.md` §5).

## 3. `BerggrenZeta/SchottkyGenus4Gram.lean`

Namespace `BerggrenZeta.SchottkyGenus4Gram`; imports `Mathlib`.

**Formalized declarations (exact names).**
- Inner product: `dotR`, `normSqR`, `dotR_comm`, `dotR_self_eq_normSqR`.
- `T4 {d} (v1 v2 v3 v4 : Fin d → ℝ) : Matrix (Fin 4) (Fin 4) ℝ` with entries `dotR vi vj`; `T4_symm`, `T4_isHermitian`.
- `dotProduct_T4_mulVec : star x ⬝ᵥ (T4 *ᵥ x) = ∑ k, (x 0*v1 k + x 1*v2 k + x 2*v3 k + x 3*v4 k)^2`; consequences `T4_posSemidef : (T4 ...).PosSemidef`, `T4_det_nonneg : 0 ≤ (T4 ...).det`.
- `liftInt4` (entrywise real lift), `det_liftInt4 : (liftInt4 U).det = (U.det : ℝ)`, `det_conj_transpose_mul_4 : ((liftInt4 U)ᵀ * T * liftInt4 U).det = T.det * ((U.det : ℝ)^2)`, `det_conj_transpose_mul_eq_of_det_pm_one : U.det = 1 ∨ U.det = -1 → det(Uᵀ T U) = det T`.
- Gram specialization `det_T4_conj_unimodular`; explicit unimodular example `swapU`, `swapU_det : swapU.det = -1`, `det_T4_swap_unimodular`.
- Even lattice: `dotInt`, `gramInt4`, `IsEvenLattice L := ∀ v ∈ L, Even (dotInt v v)`, `evenLattice_gramInt4_diag_even` (all four integer Gram diagonals even), `toRealVec`, `dotR_toRealVec`, `T4_toRealVec_eq_map_gramInt4`, `evenLattice_T4_diagonal_even` (each real diagonal is `2 * (m : ℝ)`), plus concrete `D4Lattice` and `D4Lattice_isEven`.
- Canonical `D₄`: `TD4 : Matrix (Fin 4) (Fin 4) ℤ := !![2,-1,0,0; -1,2,-1,-1; 0,-1,2,0; 0,-1,0,2]` (same chain form as existing `SymplecticHermiteLadder.gramD4`; equivalent to the star ordering `[[2,-1,-1,-1],[...]]`), `TD4R` its real lift, `det_TD4 : TD4.det = 4`, `det_TD4R : TD4R.det = 4`.
- Leading principal minors via `leadingMinor k hk := TD4.submatrix (Fin.castLE hk) (Fin.castLE hk)`: `TD4_leading_minor_det_1 = 2`, `..._2 = 3`, `..._3 = 4`, `..._4 = 4`, bundled `TD4_leading_minors`.
- Quadratic forms/completions: `quad_TD4`, `twelve_mul_quad_TD4 : 12*(v ᵥ (TD4*ᵥv)) = 6(2v0-v1)^2 + 2(3v1-2v2-2v3)^2 + 4(2v2-v3)^2 + 12v3^2`, `TD4_quadForm_pos_of_ne_zero`; real versions `quad_TD4R`, `twelve_mul_quad_TD4R`, `TD4R_isHermitian`, `TD4R_posDef : TD4R.PosDef`, `TD4R_quadForm_pos_of_ne_zero`.

**Note on Sylvester data.** The leading principal minors are exactly `2,3,4,4` and all positive; the module proves positive definiteness independently by the exact SOS completion (no formal Sylvester-criterion theorem is invoked).

## 4. `BerggrenZeta/BrandtLevel14Commutativity.lean`

Namespace `BerggrenZeta.BrandtLevel14Commutativity`; imports `Mathlib` and `BerggrenZeta.QuaternionX014`.

**Derivation (exact neighbor counting).** `round35/brandt_level14_check.py` builds the Eichler order `O₁₄ = <1,7i,3i+j,h>` in `B=(-1,-1)`, checks `det(G14)=49/4`, enumerates the four norm-3 right ideals and distinguishes the two classes (`Θ(Q14_0)=(1,6,0,6,6,18,…)`, `Θ(Q14_1)=(1,0,6,18,0,18,…)`), then enumerates right ideals of index `p²` in both classes (`p+1` each) and classifies them by the principal-class test. Output `round35/output_brandt_level14_check.txt`:
```text
p=3: class 0 counts [1,3]; class 1 counts [3,1] => B14(3) = [[1,3],[3,1]]
p=5: class 0 counts [3,3]; class 1 counts [3,3] => B14(5) = [[3,3],[3,3]]
Commutativity True; Row sums [4,4,6,6]; (1,1)->[4,4],[6,6]; (1,-1)->[-2,2],[0,0]
f14 q^1..q^10 = [1,-1,-2,1,0,2,1,-1,1,0]; a3=-2, a5=0
```
This independently confirms `baseline-audit.md` §2.3, including direction/orientation: both matrices are symmetric, so left/right conventions coincide.

**Formalized declarations (exact names).**
- `M2`, `B14_3 : M2 := !![1,3;3,1]`, `B14_5 : M2 := !![3,3;3,3]`, `a3 : ℤ := -2`, `a5 : ℤ := 0`, `eisVec = ![1,1]`, `cuspVec = ![1,-1]`, `eisDualVec = ![1,1]`, `cuspDualVec = ![1,-1]`.
- Commutativity: `B14_3_mul_B14_5_eq_B14_5_mul_B14_3`, `pairwise_commute`.
- Right eigenvectors: `B14_3_mulVec_eisVec`, `B14_5_mulVec_eisVec`, `common_eisenstein_eigenvector : B14_3 *ᵥ eisVec = 4 • eisVec ∧ B14_5 *ᵥ eisVec = 6 • eisVec`; `B14_3_mulVec_cuspVec`, `B14_5_mulVec_cuspVec`, `common_cusp_eigenvector : B14_3 *ᵥ cuspVec = a3 • cuspVec ∧ B14_5 *ᵥ cuspVec = a5 • cuspVec`; `eisVec_cuspVec_linIndep : det !![1,1;1,-1] = -2`, `eisVec_cuspVec_linIndep_ne_zero`.
- Left/theta-coefficient eigenvectors: `B14_3_transpose_mulVec_eisDual`, `B14_5_transpose_mulVec_eisDual`, `common_eisenstein_left_eigenvector`; `B14_3_transpose_mulVec_cuspDual`, `B14_5_transpose_mulVec_cuspDual`, `common_cusp_left_eigenvector`.
- Traces/determinants: `B14_3_trace = 2`, `B14_3_det = -8`, `B14_5_trace = 6`, `B14_5_det = 0`, `trace_eq_p_add_one_add_ap`, `det_eq_p_add_one_mul_ap`.
- Ramanujan–Petersson: `ramanujan_petersson_3 : a3^2 ≤ 4*3`, `ramanujan_petersson_5 : a5^2 ≤ 4*5`, `ramanujan_petersson_all`.
- Finite eta-product coefficients (truncated `Fin 6` convolution): `mulTrunc`, `fac`, `etaProd14`, `f14Coeff`; `f14Coeff_values : (List.finRange 6).map f14Coeff = [0,1,-1,-2,1,0]`, `f14Coeff_3 = -2`, `f14Coeff_5 = 0`, `a3_eq_f14Coeff3`, `a5_eq_f14Coeff5`.
- Link to `QuaternionX014`: `a3_eq_normalizedDiff3 : (a3 : ℚ) = QuaternionX014.normalizedDiff 3`.
- Theta vectors: `thetaAt1 = ![6,0]`, `thetaVec3 = ![6,18]`, `thetaVec5 = ![18,18]`; `thetaVec3_eq_repCount`, `B14_3_mulVec_thetaAt1`, `B14_5_mulVec_thetaAt1`, `first_column_from_theta`.

**Honest scope.** Only finite matrix algebra, finite eta-product coefficients up to `q⁵`, and the finite `n=3` representation count are formalized. Analytic Hecke theory and theta-series modularity are classical inputs not proved here; the matrices are derived by exact Python neighbor counting and not re-proved in Lean from the quaternion order. For `p=2,7` dividing the level 14, the modified `U_p` operator is not treated here.

## 5. Integration and repository hygiene

- `BerggrenZeta.lean` imports `BerggrenZeta.SchottkyGenus4Gram` and `BerggrenZeta.BrandtLevel14Commutativity` and has a Round-35 docstring section.
- `Prove2meBridge/NewmathLinks.lean` imports `Prove2meBridge.MacWilliamsDualCertificate` and re-exports `macwilliams_lp_weak_duality`, `macwilliams_concrete_lp_hypotheses`, `macwilliams_concrete_weak_duality`, `macwilliams_concrete_lp_upper_bound`, `macwilliams_concrete_lp_optimal_upper_bound`.
- Both `scripts/check_axioms.lean` files print axioms for the new declarations; both READMEs document the Round-35 modules and scope.
- Module counts: `BerggrenZeta/` has 26 `.lean` files; `Prove2meBridge/` has 14 `.lean` files; total **40**.
- Forbidden-token scan `grep -nE "sorry|admit|native_decide|^axiom |[^a-zA-Z]axiom "` on the three new files returned no matches (exit 1).

## 6. Build and axiom audit (exact commands, exit codes)

```bash
cd ~/newmath/lean/berggren-zeta
lake build
# Build completed successfully (8053 jobs). EXIT:0
# log: ~/newmath/round35/output_round35_lean_track1_berggren_build.txt
lake env lean scripts/check_axioms.lean
# EXIT:0 (336 checked declarations)
# log: ~/newmath/round35/output_round35_lean_track1_berggren_axioms.txt

cd ~/newmath/lean/prove2me-bridge
lake build
# Build completed successfully (8733 jobs). EXIT:0
# log: ~/newmath/round35/output_round35_lean_track1_bridge_build.txt
lake env lean scripts/check_axioms.lean
# EXIT:0 (180 checked declarations)
# log: ~/newmath/round35/output_round35_lean_track1_bridge_axioms.txt
```

Axiom-set summary parsed from the logs:
- `berggren-zeta`: 336 declarations; 288 `[propext, Classical.choice, Quot.sound]`, 13 `[propext, Quot.sound]`, 35 `[propext]`; zero `sorryAx`/`trustCompiler`/`Lean.ofReduceBool`.
- `prove2me-bridge`: 180 declarations; all 180 `[propext, Classical.choice, Quot.sound]`; zero nonstandard axioms.
- Representative new lines:
```text
'BerggrenZeta.SchottkyGenus4Gram.T4_posSemidef' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.SchottkyGenus4Gram.det_TD4' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.SchottkyGenus4Gram.TD4R_posDef' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.BrandtLevel14Commutativity.B14_3_mul_B14_5_eq_B14_5_mul_B14_3' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.BrandtLevel14Commutativity.common_cusp_eigenvector' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.BrandtLevel14Commutativity.f14Coeff_values' depends on axioms: [propext, Classical.choice, Quot.sound]
'MacWilliamsDualCertificate.lp_weak_duality' depends on axioms: [propext, Classical.choice, Quot.sound]
'MacWilliamsDualCertificate.concrete_weak_duality' depends on axioms: [propext, Classical.choice, Quot.sound]
'MacWilliamsDualCertificate.concrete_lp_upper_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'MacWilliamsDualCertificate.concrete_lp_optimal_upper_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.macwilliams_concrete_lp_upper_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
```

Build warnings are pre-existing project warnings (`BerggrenZeta/FiniteProduct.lean:117`, `Definitions/*.lean`, `AffineCoboundaryInvariance.lean:229`, `NewmathLinks.lean:89`); the three new modules produce no warnings.

## 7. Directive corrections and audit responses

1. **Brandt level-14 matrices:** confirmed by exact neighbor enumeration (`round35/output_brandt_level14_check.txt`): `B14(3)=[[1,3],[3,1]]` (eigenvalues `4, -2`) and `B14(5)=[[3,3],[3,3]]` (eigenvalues `6, 0`), matching `baseline-audit.md` §2.3. Both matrices are symmetric, so no transpose ambiguity; `B14(3)B14(5)=B14(5)B14(3)=[[12,12],[12,12]]`. `a3(f14)=-2`, `a5(f14)=0` from `f14 = q - q² - 2q³ + q⁴ + 0q⁵ + 2q⁶ + ...`.
2. **MacWilliams exact witness:** Round-34 output has no explicit `A,b,c,x` and no JSON; it prints scalar `alpha_frac = 5009/400`, `y_frac = 423299135319721/604462909807314587353088`, `F_lo/F_hi`, and shell aggregate. We therefore extracted a smaller exact rational two-shell LP subproblem with explicit `A,b,c,x,y` in Lean, using `alphaCert`, `yCert`, and the script's `U1=1/S₂₄(α/4)`. This is a genuine instantiation and concrete weak-duality certificate, but **not** the full 24D `F_LP24` or `F_hi` theorem; the full continuous dual bound remains Python-certified. This matches the baseline audit's caution in §2.1.
3. **`T_D4`:** the module's `TD4` is the chain ordering `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]` (identical to existing `SymplecticHermiteLadder.gramD4`), which is the same `D₄` root Gram matrix as the star ordering in `baseline-audit.md` §2.2; leading principal minors are `2,3,4,4`, full determinant `4`, all verified exactly. Positive definiteness is proved by explicit SOS completion.

## 8. Honest limitations

- The general LP theorem is finite-dimensional algebraic duality over `ℚ`; it is not by itself a quantum-information theorem. The quantum MacWilliams interpretation (covolume normalization, Laguerre/Gegenbauer transform, `F_hi`) is not formalized.
- The Lean MacWilliams certificate covers only the small two-shell LP subproblem; it does not formalize the 10000-shell LP, continuous dual function, rational `π`/`ln y` bounds, or Monte-Carlo `F_Λ24`.
- `SchottkyGenus4Gram` is finite linear algebra over `ℝ`/`ℤ`; it does not prove modularity, genus-4 Schottky-form theory, or any theorem about Jacobians. Even-lattice parity is the defining predicate `∀ v ∈ L, Even (dotInt v v)`.
- `BrandtLevel14Commutativity` does not re-prove the quaternion neighbor enumeration inside Lean, nor analytic Hecke theory/modularity; it certifies the finite matrices, eigenrelations, traces/determinants, finite `f14` coefficients, and the `n=3` theta identity.
