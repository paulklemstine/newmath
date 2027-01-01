# The gln bridge — Langlands infrastructure meets the Pythagorean tree

**Repo:** `constantterm/gln` (shallow clone at `/tmp/opencode/gln`, Lean v4.34.1,
Mathlib rev `d13f23b7…` — same pin as `openai/math` and `formal-math/lattices`).
**Date:** 2026-12-29.
**Related:** `berggren-zeta-closed-form.md`, `../experiments/README.md`.

---

## 0. Why gln matters to our results

Three of our findings have direct homes inside `gln`'s formalized Langlands programme:

1. **The closed form** `Z(s) = ½( ζ_{ℚ(i)}(s)/((1+2^{−s})ζ(2s)) − 1 )` uses the **Dedekind
   zeta function** of the Gaussian field. `gln` formalizes Dedekind zeta functions of
   arbitrary number fields (`ForMathlib/LFunction/Dedekind/*`, `LFunction/Hecke/Series.lean`).
2. **The meromorphic continuation** of `Z` to `Re s > 1/2` needs zero-freeness of `ζ(2s)`
   for `Re(2s) > 1`. `gln` proves exactly this for every number field:
   `entireZeta_ne_zero (hs : 1 ≤ s.re) : entireZeta F s ≠ 0`
   (`ForMathlib/LFunction/Dedekind/Zeros.lean`). So the continuation theorem can be
   *proved from gln* (no dependence on openai/math's 7/8 result needed).
3. **The angle-twisted zetas** (new, verified in `../experiments/`) are **Hecke
   L-functions of ℚ(i) with archimedean infinity type `k`**. `gln` defines `InfinityType`
   with archimedean character `(embedding a / |a|)^k` — literally `e^{ikθ}` — and proves
   the Hecke functional equation (`hecke_functional_equation`).

Below: the exact gln declarations, the bridge statements, and the ways the puzzle pieces
fit.

---

## 1. What gln contains (verified by file reading)

### Dedekind zeta functions
`ForMathlib/LFunction/Hecke/Series.lean`:
- `hasSum_dedekindZeta (hs : 1 < s.re) : HasSum (fun I : Ideal (𝓞 K) =>
  (Ideal.absNorm I : ℂ) ^ (-s)) (dedekindZeta K s)` — the ideal sum;
- `dedekindZeta_eq_ofLogDeriv_vonMangoldt (hs : 1 < s.re)` — log-derivative identity;
- `Finsupp.hasProd_one_sub_of_hasSum` — general Euler-product-from-absolutely-summable-multiplicative theorem.

`ForMathlib/LFunction/Dedekind/Completed.lean`:
- `exists_entire_completed_dedekindZeta` — existence of an entire `ξ` with
  `ξ s = s * (s − 1) * (dedekindGammaFactor F s * dedekindZeta F s)` for `Re s > 1`,
  and a functional equation (via a smoothed even function `E`, `E (1 − s) = E s`).

`ForMathlib/LFunction/Dedekind/Zeros.lean`:
- `entireZeta_eq_sub_one_mul_dedekindZeta (hs : 1 < s.re) :
  entireZeta F s = (s − 1) * dedekindZeta F s`;
- `entireZeta_ne_zero (hs : 1 ≤ s.re) : entireZeta F s ≠ 0` — **zero-free on `Re s ≥ 1`**;
- `entireZeta_one_ne_zero`, `norm_dedekindZeta_le`, and a `RiemannHypothesis F` definition.

### Hecke characters and Hecke L-functions
`ForMathlib/NumberTheory/HeckeCharacter/InfinityType.lean`:
```lean
structure InfinityType (K : Type) [Field K] where
  k : InfinitePlace K → ℤ
  t : InfinitePlace K → ℝ
def InfinityType.eval (T : InfinityType K) (a : K) : ℂ :=
  ∏ w : InfinitePlace K,
    (w.embedding a / (w a : ℝ)) ^ T.k w *
      cexp (I * w.mult * T.t w * Real.log (w a))
```
For `K = ℚ(i)` (one complex infinite place) and `t = 0`, this is
`(a / |a|)^k = e^{ik·arg(a)}` — the **angle twist**.
Also `InfinityType.IsNormalized`, `InfinityType.neg`, `InfinityType.gammaFactor`,
`InfinityType.IsFiniteOrderType`.

`ForMathlib/NumberTheory/HeckeCharacter/Defs.lean`:
`IsHeckeCharacter (m : Ideal (𝓞 K)) (inf : K → ℂ) (ψ : Ideal (𝓞 K) →*₀ ℂ) : Prop`
with conditions `zero` (ψ vanishes on ideals not coprime to `m`) and `principal`
(`a ≠ 0 → a − 1 ∈ m → ψ (span {a}) = inf a`); `normCoeff ψ : ℕ → ℂ`
(`Σᶠ I ∈ {I | absNorm I = n}, ψ I`); `level`, `eulerPolynomial`.
`ForMathlib/NumberTheory/HeckeCharacter/OfRayCharacter.lean` — finite-order Hecke
characters from ray class characters.

`ForMathlib/NumberTheory/HeckeLFunction/Statement.lean`:
```lean
structure IsCompletion (m : Ideal (𝓞 K)) (T : InfinityType K) (ψ : Ideal (𝓞 K) →*₀ ℂ)
    (Λ₀ : ℂ → ℂ) (c : ℂ) : Prop where
  nice : EntireBoundedInStrips Λ₀
  summ : ∀ s : ℂ, 1 < s.re → LSeriesSummable (normCoeff ψ) s
  eq : ∀ s : ℂ, 1 < s.re →
    Λ₀ s + c * (1 / (s - 1) - 1 / s) =
      (level m : ℂ) ^ (s / 2) * T.gammaFactor s * LSeries (normCoeff ψ) s

def FunctionalEquationStatement : Prop := ∀ (K) ... (m) (T) (ψ), ... →
  ∃ Λ₀ Λ₀' c W, IsCompletion m T ψ Λ₀ c ∧ IsCompletion m T.neg (conjChar ψ) Λ₀' c ∧
    (∀ s, Λ₀ s = W * Λ₀' (1 - s)) ∧ ‖W‖ = 1 ∧ ...
```
`ForMathlib/NumberTheory/HeckeLFunction/FunctionalEquation.lean`:
**`theorem hecke_functional_equation ... : FunctionalEquationStatement`** (proved).
`ForMathlib/NumberTheory/HeckeLFunction/EulerProduct.lean`:
- `summable_absNorm_rpow_neg`;
- `hasSum_LSeries_normCoeff` (`HasSum` of `ψ J * absNorm J ^ (−s)` equals `LSeries (normCoeff ψ) s`);
- **`hasProd_LSeries_normCoeff`** — the Euler product
  `HasProd (fun v : NonzeroPrime K => (1 − ψ v.asIdeal * (absNorm v.asIdeal)^(−s))⁻¹)
  (LSeries (normCoeff ψ) s)` and nonvanishing;
- `exists_bounds_LSeries_normCoeff` (uniform bounds on `Re s ≥ σ > 1`).

### Class field theory, density, class numbers, modular forms
- `ForMathlib/NumberTheory/ClassFieldTheory/Density/Basic.lean`: `HasBoundedErrorDensity`,
  `hasBoundedErrorDensity_true`, `HasBoundedErrorDensity.hasDirichletDensity`, ...;
  `Chebotarev` in `NumberTheory/ClassFieldTheory/Chebotarev.lean` and
  `LFunction/Artin/Chebotarev.lean`.
- `ForMathlib/LFunction/Artin/*` (Artin L-series, Frobenius, Holomorphy, Chebotarev).
- `ForMathlib/NumberTheory/NumberField/Ideals.lean`: `exists_pow_classNumber_eq_span`
  (`I ^ classNumber K` is principal); `NumberField.classNumber` from Mathlib.
- `ForMathlib/Modular/*` (modular forms, Hecke, isogenies), `AutomorphicForms/GeneralLinear/*`
  (Hecke operators, Rankin–Selberg, ...), `ForMathlib/LFunction/Hecke/*`.
- **Gotcha:** `ForMathlib/LFunction/Hecke/Gaussian.lean` is about **Gaussian functions**
  (`radialGaussian`, theta kernels), *not* Gaussian integers. There is no `GaussianInt`
  development in gln (`grep -r GaussianInt` → only `Compatibility/ShortNames.lean`).

---

## 2. Bridge statements

### 2.1 Dedekind-zeta closed form (for `K = ℚ(i)`)
We need a concrete `NumberField` instance for `ℚ(i)` (e.g. via Mathlib's `QuadraticField`
or `ℚ[X]/(X²+1)`); gln's results are stated for general `K`. Assume such an instance
`Kι : Type` with `[Field Kι] [NumberField Kι]` and an identification of its ring of
integers with `ℤ[i]`. Then:

```lean
-- Target (gln-flavoured restatement of our closed form, Re s > 1)
theorem berggren_dedekind {s : ℂ} (hs : 1 < s.re) :
    (∑' w : List (Fin 3), (chyp w : ℂ) ^ (-s)) =
      (1/2) * (NumberField.dedekindZeta (K := Kι) s /
        ((1 + (2 : ℂ) ^ (-s)) * riemannZeta (2 * s)) - 1)
```

This is the same identity as `berggren_zeta_closedForm` in
`../results/berggren-zeta-closed-form.md`, now phrased with gln's `dedekindZeta`.
Proof inputs: `hasSum_dedekindZeta` / ideal Euler product (gln), Euler product identity for
`ζ` and `L(·,χ₄)` (Mathlib/gln), the `ℤ[i]` bijection (our catalog's
`BerggrenZetaSeeds.lean`: `node_injective`, `seed_complete`, `nodeEquiv`).

### 2.2 The continuation follows from gln's zero-free theorem

We proved: `Z` is meromorphic on `Re s > 1/2` with only a simple pole at `s = 1`.
The only non-elementary input is: `ζ(2s) ≠ 0` when `Re s > 1/2`. That is exactly

```lean
NumberField.entireZeta_ne_zero (F := ℚ) (s := 2 * s) (le : 1 ≤ (2 * s).re)   -- gln
-- + entireZeta_eq_sub_one_mul_dedekindZeta to pass from (2s − 1) ζ(2s) to ζ(2s)
```
since `Re s > 1/2 ⇒ Re(2s) > 1 ≥ 1`. Also `1 + 2^{−s} ≠ 0` for `Re s > 0` (its zeros are
at `s = (2k+1)πi / log 2`, on `Re s = 0`). The numerator `ζ_{ℚ(i)}(s)` is meromorphic on
ℂ (gln's `dedekindXi` / `entireZeta`). Hence:

```lean
theorem berggren_meromorphic_half :
    ∀ s : ℂ, (1/2 : ℝ) < s.re → s ≠ 1 →
      AnalyticAt ℂ (fun z => (1/2) * (NumberField.dedekindZeta (K := Kι) z /
        ((1 + (2:ℂ)^(-z)) * riemannZeta (2*z)) - 1)) s
```
(up to the removable singularity at `s = 1/2`, where `1/ζ(2s)` vanishes).

This *upgrades* the brief-02 statement: the meromorphic continuation does not need
openai/math's family-003 zero-free region; **gln's `entireZeta_ne_zero` supplies the
needed zero-freeness**. (The 7/8 region remains an extra, stronger statement, and gln has
even stronger targets — e.g. `RiemannHypothesis F` defined in
`LFunction/Dedekind/Zeros.lean`.)

### 2.3 Angle twists = Hecke L-functions with gln's `InfinityType`

Experiments 4 verified (for k = 4, 8, at s = 2, 3, to ~1e-10 / 1e-15):

```
Σ_{w} cos(k θ(w)) c(w)^{-s}
  = ½ · ( L(s, ψ_k) · (1 − e^{iπk/4} 2^{−s}) / ((1 − 2^{−2s}) ζ(2s)) − 1 ),   k ≡ 0 (mod 4),
```

where `θ(w)` is the angle of the Euclid seed `m + n i` and `L(s, ψ_k)` is the Hecke
L-function of `ℚ(i)` with the Hecke character of infinity type `k` (conductor 1; well
defined because `4 ∣ k` makes `(a/|a|)^k` trivial on the units `±1, ±i`).

In gln terms:
- `T_k : InfinityType Kι := ⟨fun _ => k, fun _ => 0⟩`, `IsNormalized` holds (`t=0`);
- `ψ_k` is the `ℤ[i]`-ideal character given on principal `(a)` by `T_k.eval a = (a/|a|)^k`
  (for `K = ℚ(i)` every ideal is principal, class number 1; gln's `IsHeckeCharacter ⊤ T_k.eval ψ_k`);
- `L(s, ψ_k) = LSeries (normCoeff ψ_k) s` — gln's `LSeries` with `normCoeff`;
- the Euler product is gln's `hasProd_LSeries_normCoeff`;
- the completed functional equation is gln's `hecke_functional_equation` (with
  `gammaFactor` = `Γ_ℂ(s + k/2)` for the complex place and `degree = |k|`):

```lean
theorem berggren_angle_twist
    {k : ℤ} (hk : 4 ∣ k) {s : ℂ} (hs : 1 < s.re) :
    (1/2) * (HeckeLFunction.LSeries (normCoeff ψk) s *
        (1 - Complex.exp (I * Real.pi * k / 4) * (2:ℂ) ^ (-s)) /
        ((1 - (2:ℂ) ^ (-2*s)) * riemannZeta (2*s)) - 1)
      = ∑' w : List (Fin 3),
          (Real.cos (k * θ w) : ℂ) * (chyp w : ℂ) ^ (-s)
```

(Formatting of `θ w` and the exact `ψk` constructor are implementation choices; the
content is the verified identity.)

**Why this is a genuine Langlands bridge.** The Hecke characters of `ℚ(i)` with infinity
type `k` are the *simplest non-trivial test objects of the Langlands programme*: they are
the `GL₁` automorphic representations of `ℚ(i)` whose archimedean parameter is `k`.
gln formalizes them (`InfinityType`, `IsHeckeCharacter`, `LSeries`, functional equation)
for arbitrary number fields. Our identity exhibits a **Pythagorean-tree sum whose twist by
`cos(kθ)` is exactly such an `L`-function** — a combinatorial generating function on a tree
turning into an `L`-function of a number field. That is the kind of correspondence the
Langlands programme is about (with a tree in place of a modular form).

### 2.4 Why the prime-seed divergence is a shadow of Chebotarev/Dirichlet

`BerggrenZetaAbscissa.lean` proves `Z(1) = ∞` by feeding prime seeds `(p, 2j)` and using
`Σ_p 1/p = ∞`. In gln, the distribution of prime ideals and splitting behaviour lives in
`NumberTheory/ClassFieldTheory/Density/*` and Chebotarev (`LFunction/Artin/Chebotarev.lean`):
- the rational primes split in `ℚ(i)` iff `p ≡ 1 (mod 4)`; they have density `1/2`;
- an Euler product over `p ≡ 1 (4)` diverges at `s = 1` like `(1/2) log(1/(s−1))`
  (compare gln's `RiemannZeta_sub_one_mul`-style pole behaviour and `HasBoundedErrorDensity`).
- Our closed form `T(s) = ζ_{ℚ(i)}(s)/((1+2^{−s})ζ(2s))` has a simple pole at 1 with
  residue `1/π` (then `Z = (T−1)/2` gives `1/(2π)`), which can be read off from the pole of
  `ζ_{ℚ(i)}` and the residue `dedekindZeta_residue` (gln/Mathlib).

So the catalog's abscissa proof and gln's class-field-theory density are two views of the
same fact: *the tree sees the splitting of primes in `ℚ(i)`*.

### 2.5 The `d`-Pythagorean family, class numbers, class group characters

The `d = 2` experiment (`ℚ(√−2)`) verified:
```
S_2(s) = Σ_{m,n ≥ 1, gcd(m,n)=1} (m² + 2n²)^(−s) = ½ ζ_{ℚ(√−2)}(s)/ζ(2s) − ½ − ½·2^{−s}.
```
General pattern for `K = ℚ(√−d)` with class number 1 (e.g. `d ∈ {1,2,3,7,11,19,43,67,163}`):
the primitive element sum = `(1/w_K)`-multiple of `ζ_K(s)/ζ(2s)` with small local
corrections for the ramified prime(s) and the units; the residue at `s = 1` is governed by
`Res ζ_K = 2π h_K/(w_K √|D_K|)` (gln has `classNumber`, `dedekindZeta_residue`;
`exists_pow_classNumber_eq_span` controls ideal classes).

For class number `h > 1` the element sum is not `ζ_K`: an element only generates a
*principal* ideal, so the sum is over the principal class. Splitting by class-group
characters (finite-order Hecke characters, `OfRayCharacter.lean`) yields a sum of twisted
L-functions, i.e. the class-group decomposition. So the `d`-Pythagorean zetas sample the
class group — and class number 1 fields are the "closed-form" cases.

### 2.6 Dirichlet-character twists = class field theory of ℚ

Experiment 2 verified, for any Dirichlet character `ψ`:
```
Z_ψ(s) = Σ_{c>1} a(c) ψ(c) c^{−s}
       = ½ ( L(s,ψ) L(s,ψχ₄) / ((1 + ψ(2) 2^{−s}) L(2s,ψ²)) − 1 ),   Re s > 1.
```
For non-principal `ψ, ψχ₄`, `Z_ψ` is analytic at `s = 1`; orthogonality of characters
gives equidistribution of hypotenuses in the admissible residue classes
(`c ≡ 1 (mod 4)`). This is the `GL₁`/class-field-theory-`ℚ` shadow of §2.3.

### 2.7 Theta-series and modular-forms connections

- The `q`-series `Σ_w q^{c(w)}` is the theta series `θ_{ℤ[i]}(q) = Σ_{z∈ℤ[i]} q^{N(z)}`
  with non-primitive/unit parts removed; `θ_{ℤ[i]}` is a weight-1 modular form for
  `Γ₀(4)`. gln's `ForMathlib/Modular/*` and `Modular/Expansions/*` are the natural home
  for this reading; `LFunction/Hecke/Gaussian.lean`'s radial Gaussian theta kernels are a
  cousin (`Gaussian` there means the function, not the integers).
- The angle-twisted series are Hecke `L`-functions — already inside gln's
  `HeckeLFunction` framework.
- The functional equation of `L(s,ψ_k)` is `hecke_functional_equation`; its `gammaFactor`
  is exactly `InfinityType.gammaFactor T_k s`.

---

## 3. What new Lean results could be added where

| Statement | Best home | Inputs already there |
|---|---|---|
| `berggren_dedekind` (closed form, `K=ℚ(i)`) | new `ForMathlib/LFunction/Hecke/Berggren.lean` or user Catalog `Computation/BerggrenZetaClosedForm.lean` | `hasSum_dedekindZeta`, `hasProd_LSeries_normCoeff`, `hasProd_one_sub_of_hasSum`, catalog `BerggrenZetaSeeds` |
| `berggren_meromorphic_half` | same | `entireZeta_ne_zero`, `entireZeta_eq_sub_one_mul_dedekindZeta`, `dedekindXi` |
| `berggren_angle_twist` | `HeckeLFunction` examples, `K=ℚ(i)` | `InfinityType`, `IsHeckeCharacter`, `LSeries (normCoeff ψ)`, `hecke_functional_equation`, `hasProd_LSeries_normCoeff` |
| `berggren_twist` (Dirichlet characters) | catalog `Computation/BerggrenZetaTwist.lean` | Mathlib `DirichletCharacter.LFunction` |
| `d=2` cousin | `NumberField` examples | `hasSum_dedekindZeta`, `classNumber` |
| Equidistribution in APs | analytic number theory | `Z_ψ` + Perron/Tauberian (not in gln yet) |
| Class-number formula instance for `ℚ(i)` | Mathlib/gln | `dedekindZeta_residue`, `L(1,χ₄)=π/4`, `classNumber` |

**Pin note:** gln is Lean v4.34.1 / Mathlib `d13f23b7…` — the *same* pin as `openai/math`
and `formal-math/lattices`. The user catalog is v4.28.0; porting the `BerggrenZeta*.lean`
files into a v4.34.1 workspace is small. `gln`'s own `later_mathlib` mechanism suggests its
authors anticipate further Mathlib additions.

---

## 4. Honest limitations

- gln has **no** `ℚ(i)`/`GaussianInt` specific development; a `NumberField ℚ(i)` instance
  and the identification `𝓞_{ℚ(i)} ≃ ℤ[i]` would be new work (Mathlib has pieces).
- gln's `Gaussian.lean` is not about Gaussian integers.
- `hecke_functional_equation` requires checking `IsHeckeCharacter ⊤ T_k.eval ψ_k`,
  `IsNormalized T_k`, `IsConductor ⊤ ...` for our concrete character — the statement is
  generic, instantiation is routine but not done here.
- The closed form is classical number theory (see brief 02 §5); gln formalizes the
  general theory, our contribution is the tree-series identification + the concrete test
  case + the `d`-family + the twist family.
- Nothing here has been compiled in this session; all theorem names come from reading the
  gln source tree.
