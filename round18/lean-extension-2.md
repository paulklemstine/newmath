# Round 18 — Lean extension II: general finite abelian class-group inversion, number-field ideal-pair algebra, symbolic function-field coefficients

**Date:** 2026-12-30. **Project:** `~/newmath/lean/rational-scale/`
(Lean `v4.28.0`; Mathlib read-only at `/home/raver1975/lean/Catalog/.lake/packages/mathlib`).
Only files under `~/newmath/lean/rational-scale/` and this report were written.
No file under `~/lean` was modified (`git status --short` there is empty).

## 1. Deliverables and build

New/modified Lean project files:

- added `RationalScale/GroupRingGeneral.lean` (258 lines)
- added `RationalScale/NumberFieldClassGroup.lean` (283 lines)
- added `RationalScale/ClassGroupApplications.lean` (101 lines)
- extended `RationalScale/FunctionField.lean` from 84 to 246 lines
- updated `RationalScale.lean` (imports all eight modules)
- extended `scripts/check_axioms.lean` to 114 lines (95 `#print axioms`)
- updated `README.md` with new modules, theorems, and limitations

Build and verification:

```text
$ cd ~/newmath/lean/rational-scale && lake build
Build completed successfully (8035 jobs).

$ lake env lean scripts/check_axioms.lean
# exit 0

$ grep -RInE '\b(sorry|admit)\b' RationalScale RationalScale.lean scripts
# no matches
```

All 95 printed main theorems depend only on the standard axioms
`[propext, Classical.choice, Quot.sound]` (some pure involution/root-scaling
lemmas use none or only `[propext]`); no `sorryAx`, `admitAx`, or custom axioms
occur.

## 2. General finite abelian group convolution and character inversion

`GroupRingGeneral.lean` replaces the cyclic `ZMod N` restriction by an arbitrary
finite abelian additive group `G` with `[AddCommGroup G] [Fintype G]
[DecidableEq G]`, using Mathlib's finite-abelian character theory
(`AddChar G ℂ`, orthogonality, `AddChar.card_eq`, Pontryagin duality file).

Main definitions and theorems:

- `gconv f g` over any commutative ring `R`:
  `(gconv f g) k = ∑ i, f i * g (k - i)`.
- `gdelta`, `gconv_delta_left`, `gconv_delta_right`, `gconv_comm`,
  `gconv_assoc`: convolution is a commutative monoid operation over any `CommRing R`.
- `fourier f χ = ∑ g, χ g * f g` for `χ : AddChar G ℂ`; `fourier_gconv`;
  `fourier_inversion`: `f i = (1/|G|) ∑_χ χ(-i) fourier f χ`.
- `seed_character_inversion_general_apply`: if `Q = gconv ζ P` and every
  `fourier ζ χ ≠ 0`, then
  `P i = (1/|G|) ∑_χ χ(-i) (fourier Q χ / fourier ζ χ)`.
- `seed_character_inversion_general`:
  `P 0 = (1/|G|) ∑_χ fourier Q χ / fourier ζ χ`.

This proves the general finite-abelian class-group convolution/character
inversion identity without any cyclic/structure-theorem hypothesis. The old
cyclic `GroupRing.lean` API is retained unchanged.

## 3. Number-field ideal-pair algebra at coefficient level

`NumberFieldClassGroup.lean` formalizes the Round-17 identity
`Q_k(s) = ζ_k(3s)ζ_k(s) = ∑_l ζ_l(4s) P_{k-l}(s)` as algebra of formal
Dirichlet coefficient sequences over a finite abelian class group `G`:

- `dirConv` is Dirichlet convolution of coefficient sequences.
- `powScale c f` encodes `f(c s)` at coefficients:
  `powScale c f (m^c) = f m` (`powScale_apply_pow`), zero off `c`-th powers.
- `twisted a χ n = ∑_k χ(k) a_k(n)` is the character transform.
- `idealPairQ zeta k = dirConv (powScale 3 (zeta k)) (zeta k)` encodes
  `ζ_k(3s)ζ_k(s)`.
- `idealPairR zeta P k n = ∑_l dirConv (powScale 4 (zeta l)) (P (k-l)) n`
  encodes `∑_l ζ_l(4s)P_{k-l}(s)`.
- `twisted_idealPairR`: at every coefficient `n`,
  `twisted (idealPairR zeta P) χ n =
   dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n`,
  the formal-series form of `Q̂(χ;s) = L_K(4s,χ) P̂(χ;s)`.
- `idealPair_convolution_iff_twisted`: class-space convolution is equivalent
  coefficient-by-coefficient to factorization of every character twist; the
  converse uses `eq_of_twisted_eq` (finite Fourier injectivity).
- `idealPairQ_twisted_factorization`: combines `Q = idealPairQ = idealPairR`
  with the character factorization.
- `numberField_classGroup_inversion`: pointwise specialization of general inversion.

**Encoded assumptions.** The arithmetic divisor-gcd decomposition producing
`Q = idealPairR zeta P` from actual integral ideals is not re-proved here; it is
the explicit input hypothesis `hconv`/pointwise identity. What is proved is the
finite-group convolution/Fourier equivalence and formal Dirichlet coefficient
algebra. Convergence, Euler products, analytic continuation, unit/regulator
normalization, and number-field ideal structure are outside the file.

## 4. Ray-class and function-field wrappers

`ClassGroupApplications.lean` records that a ray class group modulo a modulus
`𝔪` and a function-field class group `Pic⁰(C)(F_q)` are simply finite abelian
groups: ray-class wrappers carrying `𝔪 : M` are `rayClassConv`,
`rayClass_convolution_theorem`, `rayClass_character_inversion_apply`,
`rayClass_character_inversion`, `rayClass_convolution_iff_twisted`;
function-field wrappers are `functionField_classGroup_inversion` and
`functionField_rayClass_inversion`. The modulus/curve data is explicit in the
statements but algebraically inert; no ray class group construction or curve
geometry is asserted in these wrappers.

## 5. Symbolic function-field quadratic polynomial and coefficient recovery

`FunctionField.lean` adds a symbolic generalization of the Round-15 `F₃`
identity while retaining all old `PC3` theorems:

- `PCgen a b : R⟦X⟧ := 1 - a X⁴ + b X⁸` for any `CommRing R`, representing
  `P_C(y) = 1 - a y + b y²` under `y = X⁴`.
- `PCgen_constantCoeff`, `PCgen_mul_inv`, `PCgen_inv_mul`, `PCgen_ne_zero`
  over any field `R`.
- `functionField_reconstruction_symbolic` and
  `functionField_reconstruction_symbolic_unique`: for arbitrary `a b q : R`
  over any field `R` (covering arbitrary finite-field/elliptic `q`),
  `PCgen a b * Zprim = (1 - q X⁴) * Zall` is equivalent to the unique quotient
  `Zprim = (1 - q X⁴) * Zall * (PCgen a b)⁻¹`.
- `PCgen_coeff_zero/four/eight` and `functionField_coeff_zero/four/eight`
  (any commutative ring), plus explicit normalized recovery
  `functionField_recover_a` (linear coefficient `a`) and
  `functionField_recover_b` (quadratic coefficient `b`).
- `PC3_eq_PCgen`: the concrete Round-15 polynomial is `PCgen 3 3`.

## 6. Scope and limitations

- **No analytic number theory/function fields.** Infinite Dirichlet series,
  convergence, meromorphic continuation, height-zeta point counts, and actual
  class/L-function nonvanishing remain unformalized.
- **Number-field arithmetic input.** The ideal-gcd identity is an explicit
  hypothesis; the formal coefficient convolution and character factorization
  are proved. Ray-class wrappers do not construct ray class groups or moduli.
- **Function-field scope.** Symbolic quadratic `P_C(y)=1-ay+by²` and explicit
  recovery at orders `0,4,8` are proved over arbitrary fields/rings; arbitrary
  degree-`2g` curve numerators, elliptic-curve/coordinate-ring construction, and
  all-height coefficient extraction are not formalized.
- **All theorems are algebraic/finite.** No `sorry`, no extra axioms, and
  build remains exit 0.
