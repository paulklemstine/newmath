# Round 17 — Lean extension: arbitrary tuples, finite group convolution, and formal power series

**Date:** 2026-12-30. **Project:** `~/newmath/lean/rational-scale/`
(Lean `v4.28.0`; Mathlib read-only at `/home/raver1975/lean/Catalog/.lake/packages/mathlib`).
Only files under `~/newmath/lean/rational-scale/` and this report were written.
No file under `~/lean`, `~/newmath/lean/berggren-zeta`, or
`~/newmath/lean/catalog-additions` was modified; `git status` in `~/lean` is clean.

## 1. Deliverables and build

New/modified files in the standalone project:

- added `RationalScale/Tuples.lean` (220 lines)
- added `RationalScale/GroupRing.lean` (195 lines)
- added `RationalScale/FunctionField.lean` (84 lines)
- updated `RationalScale.lean` (5 lines) to import all four modules
- updated `scripts/check_axioms.lean` (63 lines) to cover every theorem
- updated `README.md` with exact scope and limitations

Total Lean source now 899 lines (was 358 lines).

Build command and output:

```text
$ cd ~/newmath/lean/rational-scale && lake build
Build completed successfully (8032 jobs).
```

`grep -RInE '\b(sorry|admit)\b' RationalScale RationalScale.lean scripts` returns
no matches. No custom axioms, `sorryAx`, or `admitAx` occur.

## 2. What was added

### 2.1 Arbitrary `Fin`-indexed exponent tuples and finite truncation (`Tuples.lean`)

The existing `B2Vec`/`G2Vec` structures already carried arbitrary natural
exponents; this file additionally exposes the requested `Fin`-indexed API
and derives finite-sum/truncation results:

- `B2Tuple := Fin 4 → ℕ`, `G2Tuple := Fin 6 → ℕ`.
- `sigmaBFin p = (p 1, p 0, p 3, p 2)` and
  `sigmaGFin p = (p 1, p 0, p 4, p 5, p 2, p 3)`.
- Degrees/exponents `weightBFin`, `weightGFin`, `cBFin`, `cGFin`.
- `rootProdBFin p u v = u^(p 0) v^(p 1) (u+v)^(p 2) (u+2v)^(p 3)` and
  the six-root `rootProdGFin`.
- Exact scaling theorems for arbitrary tuples:
  `rootProdBFin_even` and `rootProdGFin_scale`.
- Involution, degree preservation, and `c + c∘σ = D` lemmas for both
  tuple families; bridge lemmas `rootProdBFin_eq_rootProdB`,
  `rootProdGFin_eq_rootProdG`, `sigma*Fin_toVec`, `c*Fin_eq_c*`.
- Finite-box sums `boxSumB`, `boxSumG` and finite truncation corollaries
  `boxSumB_even`, `boxSumG_scale`:
  the sum over `u = 2u'` (resp. `d = 3v'`) on an `N × M` box equals the scaling
  factor times the `σ`-partner box sum with ranges interchanged.
- `seed_of_finite_splitting`: abstract finite splitting lemma on any
  finite index type `ι` with involution `σ`, `c : ι → ℕ`,
  `c i + c (σ i) = D`, `q^D ≠ 1`, and
  `W i = P i + q^(c i) P (σ i)`. It proves
  `P i = (W i - q^(c i) W (σ i)) / (1 - q^D)`.
  This packages the parity/congruence 2×2 solve independent of analytic convergence.

### 2.2 Finite cyclic group-ring convolution and character inversion (`GroupRing.lean`)

For `G = ZMod N` and functions `G → ℂ`:

- `groupConv f g` defined by `(groupConv f g) k = ∑ i, f i * g (k - i)`;
  `delta0` is the Dirac identity.
- `groupConv_delta_left`, `groupConv_delta_right`, `groupConv_comm`,
  `groupConv_assoc`: convolution is a commutative monoid operation.
- `dft_groupConv`: the Mathlib discrete Fourier transform `ZMod.dft`
  satisfies the convolution theorem
  `𝓕 (groupConv f g) k = 𝓕 f k * 𝓕 g k`.
- `seed_character_inversion_apply`: if `Q = groupConv ζ P` and
  `∀ k, 𝓕 ζ k ≠ 0`, then for every `i : ZMod N`,
  `P i = (1/N) ∑_k stdAddChar (k * i) * (𝓕 Q k / 𝓕 ζ k)`.
- `seed_character_inversion`: the central formula
  `P 0 = (1/N) ∑_k 𝓕 Q k / 𝓕 ζ k`.

This is exactly the finite abelian (cyclic) group-ring identity
`Q_k = Σ_l ζ_l * P_{k-l}` and the character/Möbius inversion formula
`P_0 = (1/|G|) Σ_χ Q̂(χ)/ζ̂(χ)` in the notation of the Round-16
class-group inverse theorem, proved with Mathlib's `ZMod.dft`.

### 2.3 Formal-power-series reconstruction identity (`FunctionField.lean`)

For the Round-15 `F₃` test polynomial `P_C(y) = 1 - 3y + 3y²`:

- `PC3 : ℚ⟦X⟧ := 1 - 3X⁴ + 3X⁸`.
- `PC3_constantCoeff : constantCoeff PC3 = 1`, hence `PC3_mul_inv : PC3 * PC3⁻¹ = 1`,
  `PC3_inv_mul`, and `PC3_ne_zero`.
- `functionField_reconstruction_iff`:
  `PC3 * Z_prim = (1 - 3X⁴) * Z_all ↔ Z_prim = (1 - 3X⁴) * Z_all * PC3⁻¹`.
- `functionField_reconstruction_unique`: for every `Z_all` there exists a unique
  `Z_prim : ℚ⟦X⟧` satisfying `PC3 * Z_prim = (1 - 3X⁴) * Z_all`.

This formalizes the algebraic formal-power-series content of the Round-15 identity
`P_C(x⁴) Z_prim = (1 - qx⁴) Z_all` at `q = 3`; it does not derive it from point
counts or construct the curve.

## 3. Axioms

Command: `lake env lean scripts/check_axioms.lean`. Summary of all
printed theorems:

- `sigmaB_sigmaB`, `sigmaG_sigmaG`: no axioms.
- `rootProdB_even`, `rootProdG_scale`, `rootProdBFin_even`,
  `rootProdGFin_scale`, `rootProdBFin_eq_rootProdB`,
  `rootProdGFin_eq_rootProdG`, `sigmaBFin_toVec`, `sigmaGFin_toVec`,
  `cBFin_eq_cB`, `cGFin_eq_cG`: `[propext]`.
- `weightB_sigmaB`, `cB_add_cB_sigmaB`, `weightG_sigmaG`,
  `cG_add_cG_sigmaG`, `weightBFin_sigmaBFin`, `weightGFin_sigmaGFin`,
  `cBFin_add_cBFin_sigmaBFin`, `cGFin_add_cGFin_sigmaGFin`:
  `[propext, Quot.sound]`.
- Every remaining main theorem — the original `Seed.lean` solver and
  `Values.lean` rational specializations, `boxSumB_even`,
  `boxSumG_scale`, `seed_of_finite_splitting`, all `GroupRing.lean`
  convolution/character theorems, and all `FunctionField.lean` theorems:
  `[propext, Classical.choice, Quot.sound]`.

All theorems lie within the standard three Mathlib axioms; there are no `sorryAx`/`admitAx` or project-specific axioms.

## 4. Honest limitations

- **No analytic objects.** Infinite Dirichlet/Witten zeta series, convergence,
  meromorphic continuation, and Perron/contour arguments remain outside the Lean
  project. `Values.lean` still takes KMT and Euler values as explicit rational inputs.
- **Infinite Möbius extraction is not formalized.** `Tuples.lean` proves pointwise
  scaling, finite-box truncation sums, and the abstract finite 2×2 splitting algebra;
  it does not prove convergence of infinite primitive sums or interchange limits.
- **Character formula scope.** `GroupRing.lean` treats the cyclic group `ZMod N` with
  coefficients in `ℂ` using Mathlib's `ZMod.dft`; it does not formalize general finite
  abelian groups, curve class-group structure, `ζ_l(x⁴)` power-series coefficients, or
  nonvanishing of actual class-group `L`-functions. Everything remains conditional on
  `Q = ζ * P` and `∀ k, 𝓕 ζ k ≠ 0`.
- **Function-field scope.** `FunctionField.lean` proves only the formal-power-series
  unit/inversion/uniqueness algebra for the concrete Round-15 `F₃` polynomial. It
  does not construct the elliptic curve, enumerate points, prove the height-zeta
  product formula, or formalize coefficient residual vanishing through height 18.
- **No negative-integer / derivative results.** Zero-pole statements for `Z_Δ`, `S_R`,
  values like `Z_Δ'(0)`, `S_R'(0)`, and quotient derivatives were not added.
