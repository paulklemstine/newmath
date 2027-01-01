# rational-scale — algebraic core of the B₂/G₂ seed-sum theorem

Standalone Lean 4 project (Lean `v4.28.0`) formalizing finite
algebraic/arithmetic cores of the Round 13–16 results:

- the finite root-scaling and 2×2 splitting algebra behind the B₂/G₂
  seed-sum theorem (Rounds 13–15);
- arbitrary `Fin`-indexed exponent tuples, finite-box truncation corollaries,
  and an abstract finite splitting lemma;
- the cyclic finite-group convolution/Fourier inversion formula underlying
  the twisted class-group inverse theorem (Round 16), generalized in Round 18
  to arbitrary finite abelian groups with `AddChar G ℂ`;
- formal Dirichlet-coefficient algebra for the number-field ideal-pair
  convolution `Q_k(s) = ∑_l ζ_l(4s) P_{k-l}(s)` and ray-class wrappers
  (Round 18);
- formal-power-series uniqueness for the `F₃` function-field reconstruction
  identity `P_C(x⁴) Z_prim = (1 - 3x⁴) Z_all` (Round 15), generalized in
  Round 18 to the symbolic quadratic `P_C(y) = 1 - a y + b y²` over any field
  with coefficient recovery at orders `0, 4, 8`;
- **Round 21:** formal Dirichlet-series inverse/quotient algebra, the formal
  number-field inverse identity `L_K(s,χ) = Q̂(χ;s/4)/P̂(χ;s/4)` at coefficient
  level, an abstract `ArtinTransport` interface for the Hilbert class field
  Galois-group/class-group isomorphism with character and L-series transport,
  a copied (Catalog) bundled `IsHilbertClassField` interface and concrete
  instantiations over `ℚ` and for the `C₂`/`C₃` finite group models, plus an
  explicit unit-ideal model discharging the convolution hypothesis.
- **Round 22:** the PGL Bruhat–Tits rational-scale height zeta algebra:
  all-rank partial-fraction identity and residue coefficients for
  `F_d(w) = (1+...+w^{d-1}) / ((q^d-1)P_{d-1}(q)∏_{k=1}^{d-1}(q^k-w))`,
  the pole set and numerator zero law, the formal power-series coefficient
  formula and exact finite geometric cusp-tail identity, the complex
  nonvanishing/non-cancellation region `1<|w|<q`, and explicit rank-2/3 forms
  matching the Catalog/Round-21 formulas.
- **Round 23:** a finite root-datum face-sum model `RootDatumData`/`faceZeta`
  for the adjoint Bruhat–Tits height zeta, explicit face-sum equivalences for
  `A₃(ω₂)`, `B₂(ω₁,ω₂)`, `C₂(ω₁,ω₂)` and `G₂(ω₁,ω₂)`, explicit closed forms
  and real pole-set/numerator-positivity classifications for those types and
  `D₄(ω₁)`, the exact `C₂,ω₂` two-pole partial fraction, the complex
  pole-lattice algebra `d s_{k,m}=d²k` iff `m=0` for the primitive quotient
  residue denominator, and an exact rank-two connection between the copied
  Catalog `PGLQuotient.heightZeta` definition and `pglF`.

It does **not** formalize analytic convergence, zeta continuation, infinite
Möbius inversion, actual curve point counts, or Perron/meromorphic arguments.
The arithmetic gcd decomposition of integral ideals and the global class-field
theory existence theorem remain interfaces/hypotheses, not proved here.

## Build

```bash
cd ~/newmath/lean/rational-scale
lake build
lake env lean scripts/check_axioms.lean
```

The project uses the cached Mathlib at
`/home/raver1975/lean/Catalog/.lake/packages/mathlib` (read-only); see
`lakefile.toml` and `lean-toolchain`.

## Files

- `RationalScale/Seed.lean`
  - `B2Vec`, `sigmaB`, `weightB`, `cB`: exponent vectors, involution
    `σ_B(p)=(p₂,p₁,p₄,p₃)`, total degree, and scaling degree `p₁+p₄`.
  - `G2Vec`, `sigmaG`, `weightG`, `cG`: exponent vectors, involution
    `σ_G(p)=(p₂,p₁,p₅,p₆,p₃,p₄)`, total degree, and scaling degree
    `p₁+p₅+p₆`.
  - Involution/degree lemmas: `sigmaB_sigmaB`, `weightB_sigmaB`,
    `cB_add_cB_sigmaB`, and the G₂ analogues.
  - Root-product scaling identities:
    `rootProdB_even : H_p(2u,v) = 2^(cB p) H_{σ_B p}(v,u)` and
    `rootProdG_scale : H_p(3d,n) = 3^(cG p) H_{σ_G p}(n,d)`.
  - 2×2 splitting solver `seed_of_two_by_two` (and its symmetric partner
    `seed_of_two_by_two_other`): from `U = A + q^c B` and
    `V = B + q^(D-c) A` with `c ≤ D` and `q^D ≠ 1`, prove
    `A = (U - q^c V)/(1 - q^D)`.
  - Diagonal local factor `diagonal_seed_factor` and
    `diagonal_seed_value`: when `p = σp`, `D = 2c`, the factor
    `(1-q^c)/(1-q^(2c))` cancels to `1/(1+q^c)`.

- `RationalScale/Values.lean`
  - `seedValue rW rSigma q zeta c D := (rW - q^c rSigma)/((1-q^D) zeta)`.
  - `seedValue_splits` proves consistency with the splitting relation
    `rW/zeta = P + q^c P_σ`.
  - `seedValue_diagonal` proves the diagonal local-factor form.
  - Exact rational specializations (proved by `norm_num`):
    - `b2_ZDelta_s2`: `Z_Δ(2) = 1/34`;
    - `b2_PL_s2`: `P_{(2,1,1,2)}(2) = 13/4146`;
    - `b2_PS_s2`: `P_{(1,2,2,1)}(2) = 29/4146`;
    - `b2_PL_s4`: `P_{(2,1,1,2)}(4) = 55360397/5810302084962`;
    - `b2_PS_s4`: `P_{(1,2,2,1)}(4) = 1401054529/29051510424810`;
    - `g2_SR_s2`: `S_R(2) = 115/1614176`;
    - `g2_E1_s2`: `E_{(1,2,2,2,1,1)}(2) = 3964841/2044508216192`;
    - `g2_E2_s2`: `E_{(2,1,1,1,2,2)}(2) = 177887/1022254108096`.

- `RationalScale/Tuples.lean`
  - `B2Tuple := Fin 4 → ℕ`, `G2Tuple := Fin 6 → ℕ`; `sigmaBFin`,
    `sigmaGFin`, `weightBFin`, `weightGFin`, `cBFin`, `cGFin`.
  - Direct `Fin`-indexed versions `rootProdBFin_even`,
    `rootProdGFin_scale`; equivalence lemmas with `B2Vec`/`G2Vec`.
  - Finite-box truncation identities `boxSumB_even`, `boxSumG_scale`.
  - Abstract finite splitting lemma `seed_of_finite_splitting`: on any finite
    index type with involution `σ` and `c i + c (σ i) = D`, the coupled
    equations `W i = P i + q^(c i) P (σ i)` imply
    `P i = (W i - q^(c i) W (σ i))/(1 - q^D)`.

- `RationalScale/GroupRing.lean`
  - `groupConv f g` on `ZMod N → ℂ`:
    `(groupConv f g) k = ∑ i, f i * g (k - i)`, and identity `delta0`.
  - Monoid laws `groupConv_delta_left/right`, `groupConv_comm`,
    `groupConv_assoc`.
  - Convolution theorem `dft_groupConv`:
    `𝓕 (f * g) k = 𝓕 f k * 𝓕 g k`.
  - Character/Möbius inversion `seed_character_inversion_apply` and
    `seed_character_inversion`: if `Q = ζ * P` and every `𝓕 ζ k ≠ 0`, then
    `P 0 = (1/N) ∑_k 𝓕 Q k / 𝓕 ζ k`, with the analogous formula at every
    group element.

- `RationalScale/GroupRingGeneral.lean`
  - Arbitrary finite abelian additive group `G` with `[AddCommGroup G]
    [Fintype G] [DecidableEq G]`.
  - `gconv f g` with `(gconv f g) k = ∑ i, f i * g (k - i)` over any
    commutative ring; `gdelta`; monoid laws `gconv_delta_left/right`,
    `gconv_comm`, `gconv_assoc`.
  - `fourier f χ = ∑ g, χ g * f g` for `χ : AddChar G ℂ`; convolution
    theorem `fourier_gconv`.
  - Character orthogonality inversion `fourier_inversion`:
    `f i = (1/|G|) ∑_χ χ(-i) fourier f χ`.
  - General class-group inversion `seed_character_inversion_general_apply`
    and `seed_character_inversion`: `Q = gconv ζ P` and all
    `fourier ζ χ ≠ 0` imply
    `P i = (1/|G|) ∑_χ χ(-i) fourier Q χ / fourier ζ χ` and
    `P 0 = (1/|G|) ∑_χ fourier Q χ / fourier ζ χ`.
  - Uses Mathlib's finite-abelian Pontryagin theory (`AddChar`, character
    orthogonality, `AddChar.card_eq`); no cyclic/structure-theorem hypothesis.

- `RationalScale/NumberFieldClassGroup.lean`
  - Formal Dirichlet coefficient sequences: `dirConv` (Dirichlet
    convolution), `powScale c` (pullback `s ↦ c s`, nonzero on `c`-th
    powers), `twisted a χ n = ∑_k χ k * a k n`.
  - `idealPairQ zeta k = dirConv (powScale 3 (zeta k)) (zeta k)`, encoding
    `ζ_k(3s) ζ_k(s)`.
  - `idealPairR zeta P k n = ∑_l dirConv (powScale 4 (zeta l))
    (P (k-l)) n`, encoding `∑_l ζ_l(4s) P_{k-l}(s)`.
  - `twisted_idealPairR`: exact character factorization
    `twisted (idealPairR zeta P) χ = dirConv (powScale 4 (twisted zeta χ))
    (twisted P χ)`.
  - `idealPair_convolution_iff_twisted`: class-space convolution is
    equivalent, coefficient by coefficient, to factorization of every
    character twist; converse via `eq_of_twisted_eq` (finite Fourier
    injectivity).
  - `idealPairQ_twisted_factorization`: combines
    `Q = idealPairQ = idealPairR` with the character factorization.
  - `numberField_classGroup_inversion`: pointwise specialization of the
    general inversion formula.
  - The arithmetic gcd-decomposition identity `Q = idealPairR` is not
    re-proved from ideals here; it is the explicit input hypothesis, while
    the divisor/Dirichlet algebra and character factorization are proved.

- `RationalScale/ClassGroupApplications.lean`
  - Ray-class wrappers carrying a modulus `𝔪 : M`: `rayClassConv`,
    `rayClass_convolution_theorem`, `rayClass_character_inversion_apply`,
    `rayClass_character_inversion`, `rayClass_convolution_iff_twisted`.
  - Function-field wrappers: `functionField_classGroup_inversion` and
    `functionField_rayClass_inversion`.

- `RationalScale/FunctionField.lean`
  - `PC3 : ℚ⟦X⟧ := 1 - 3X⁴ + 3X⁸`, `PC3_constantCoeff`,
    `PC3_mul_inv`, `PC3_inv_mul`, `PC3_ne_zero`.
  - `functionField_reconstruction_iff`: the formal-power-series equation
    `PC3 * Z_prim = (1 - 3X⁴) * Z_all` is equivalent to
    `Z_prim = (1 - 3X⁴) * Z_all * PC3⁻¹`.
  - `functionField_reconstruction_unique`: existence and uniqueness of
    `Z_prim` for every `Z_all`.
  - Symbolic quadratic curve numerator `PCgen a b = 1 - a X⁴ + b X⁸` over
    any commutative ring, with unit/zero lemmas over any field `R`:
    `PCgen_constantCoeff`, `PCgen_mul_inv`, `PCgen_inv_mul`,
    `PCgen_ne_zero`.
  - `functionField_reconstruction_symbolic` and
    `functionField_reconstruction_symbolic_unique`: arbitrary `a b q : R`
    and arbitrary field `R` (covers arbitrary finite field/elliptic `q`
    parameter).
  - Coefficient identities `functionField_coeff_zero/four/eight`,
    `PCgen_coeff_zero/four/eight`, and explicit recovery
    `functionField_recover_a`, `functionField_recover_b` for
    `P_C(y) = 1 - a y + b y²` from normalized series.
  - `PC3_eq_PCgen`: the Round-15 polynomial is `PCgen 3 3`.

- `RationalScale/FormalDirichlet.lean` (Round 21)
  - `dirOne`: formal Dirichlet unit `δ_{n=1}`; `dirConv_one_left`,
    `dirConv_one_right` (with `f 0 = 0`, plus positive-`n` versions).
  - `dirConv_eq_antidiagonal`, `dirConv_comm`, `dirConv_assoc` via Mathlib's
    `ArithmeticFunction ℂ` Dirichlet ring.
  - `dirInv g`: recursive Dirichlet inverse when `g 1 ≠ 0`;
    `dirConv_dirInv`, `dirInv_dirConv` prove two-sided inversion.
  - `dirQuot f g := dirConv f (dirInv g)` with `dirConv_dirQuot_apply` and
    `dirQuot_unique_apply` (quotient equation and uniqueness on positive
    coefficients); `powScale_injective`.

- `RationalScale/FormalLSeries.lean` (Round 21)
  - `formalLhat zeta χ = twisted zeta χ`, `formalQhat`, `formalPhat`.
  - Normalisations `coeffNormalized` (`ζ_0(1)=1`, `ζ_k(1)=0` for `k≠0`) and
    `coeffZeroAtZero` (no coefficient at exponent `0`).
  - `formalL_factorization`: `Q̂(χ) = P̂(χ) * Lhat(χ; 4·)`.
  - `formalL_recovered`: `powScale 4 (Lhat χ) = Q̂(χ) / P̂(χ)` on positive
    coefficients; `formalL_recovery_at_pow`:
    `Lhat χ m = (Q̂(χ) / P̂(χ))(m⁴)`; `formalL_recovery_all` adds `m = 0`
    under `coeffZeroAtZero`; `formalL_unique` gives uniqueness.
  - Converse `formalP_recovered`:
    `P̂(χ) = Q̂(χ) / Lhat(χ; 4·)`; and `formalP0_recovery`:
    `P_0(n) = |G|⁻¹ ∑_χ (Q̂(χ) / Lhat(χ; 4·))(n)`.

- `RationalScale/ArtinTransport.lean` (Round 21)
  - `ArtinTransport C Gal` packages an Artin isomorphism
    `artin : Gal ≃* Multiplicative C` (class group additive, Galois group
    multiplicative and not assumed commutative globally).
  - Character dictionary: `transportChar`, `pullbackChar`,
    `transportChar_pullbackChar`, `pullbackChar_transportChar`,
    `transportChar_bijective`.
  - L-series transport: `classL`, `galoisL`, `galoisL_transportChar`,
    `classL_pullbackChar`, and character orthogonality/recovery on both sides
    (`classL_orthogonality`, `classL_recovery`, `galoisL_orthogonality`,
    `galoisL_recovery`, `card_eq`).
  - Formal inverse transport: `artin_formalL_recovery`,
    `artin_P0_recovery`.

- `RationalScale/HilbertClassField.lean` (Round 21, copied read-only from
  `~/lean/Catalog/Pythagorean/NumberTheory/HilbertClassField.lean`, namespace
  `RationalScale.HilbertClassField`): `IsHilbertClassField K H` bundles
  finite-dimensional Galois extension, unramifiedness at finite primes, and
  `artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`; retains
  `finrank_eq_classNumber`, `mul_comm`, `self`, `ratIsHilbertClassField`,
  `rat_finrank_eq_one`.

- `RationalScale/ConcreteArtin.lean` (Round 21)
  - `hilbertTransport h : ArtinTransport (Additive (ClassGroup (𝓞 K)))
    (H ≃ₐ[K] H)` from a Hilbert class field datum `h`.
  - `hilbertTransport_card`, `hilbertTransport_card_finrank`,
    `hilbert_transportChar_apply`, and concrete instantiations of every
    abstract transport/recovery theorem (`hilbert_galoisL_transportChar`,
    `hilbert_galoisL_recovery`, `hilbert_artin_formalL_recovery`,
    `hilbert_artin_P0_recovery`).
  - `ratHilbertTransport` over `ℚ` (`ratHilbertTransport_card : card = 1`),
    and finite-group models `c2Transport` / `c3Transport` for `ZMod 2` /
    `ZMod 3` (the class-group shapes for `D = -20`, `-23`).

- `RationalScale/ModelExample.lean` (Round 21)
  - Explicit `unitZeta G` (coefficient `1` only at `k = 0, n = 1`).
  - Discharges `unitZeta_idealPair_convolution`:
    `idealPairQ (unitZeta G) = idealPairR (unitZeta G) (unitZeta G)` on every
    finite abelian group; hence unconditional `unitZeta_formalL_recovery`,
    `unitZeta_formalP0_recovery`, and the `C_2`/`C_3` instances
    `c2_unitZeta_formalL_recovery`, `c3_unitZeta_formalL_recovery`.

- `RationalScale/PGLHeightZeta.lean` (Round 22)
  - `pglNum`, `pglPfac`, `pglQ`, `pglDen`, `pglF`, `pglC0`, `pglCoeff`:
    the rank-general rational generating function
    `F_d(w) = (1+...+w^{d-1}) / ((q^d-1)P_{d-1}(q)∏_{k=1}^{d-1}(q^k-w))` over
    any field, with pole coefficients
    `c_k = N_d(q^(k+1)) / ((q^d-1)P_{d-1}(q)∏_{j≠k}(q^(j+1)-q^(k+1)))`.
  - `pglNum_geom_mul`, `pglNum_mul_geom`: the finite geometric numerator
    identity `(1-w)(1+...+w^{d-1}) = 1-w^d` (and commuted form).
  - `pgl_poly_partial_fraction`: exact polynomial partial-fraction identity
    `N_d(w) = B (C_0 Q(w) + ∑_k c_k Q_k(w))` for `q^(k+1)` distinct and
    `B=(q^d-1)P_{d-1}(q)≠0`, proved by Lagrange interpolation.
  - `pgl_partial_fraction`: evaluation form
    `F_d(w) = C_0 + ∑_k c_k/(q^(k+1)-w)` on the pole complement.
  - `pgl_poly_partial_fraction_real`, `pgl_partial_fraction_real`: the same
    over `ℝ` for `q>1`.
  - `pglQ_eq_zero_iff`, `pglDen_eq_zero_iff_real`: pole set in `w` is exactly
    `{q, q^2, ..., q^(d-1)}`.
  - `pglNum_eq_zero_iff`: over any char-zero field, numerator zeros are exactly
    the nontrivial `d`-th roots of unity (`w^d=1, w≠1`).
  - `pglNum_ne_zero_of_one_lt_norm`, `pglNum_ne_zero_of_norm_lt_one`,
    `pglF_ne_zero_of_norm_range`: complex algebraic non-cancellation:
    `1<|w|<q` implies `F_d(w)≠0` (for `q>1` real), the rational-function
    ingredient in the primitive quotient `Z_d/ζ(ds)` scaling law.
  - `pglSeries`, `pglSeries_coeff`, `pglA`, `pgl_series_mul_den`,
    `pgl_series_eq`: formal power-series expansion with
    `A_d(n)=∑_k c_k (q^(k+1))^{-(n+1)}` for `n≥1`.
  - `pgl_tail_series_eq`, `pgl_tail_series_eq_formula`: exact finite
    geometric-sum cusp-tail formula
    `∑_{n≥L+1} A_d(n) = ∑_k c_k/(q^(k+1)(q^(k+1)-1)) (q^(k+1))^{-L}` for
    `q>1`, i.e. the algebraic content of the Round-21 log-periodic tail with
    `L=⌊d log_q T⌋`.
  - `pglA_zero_GL`: constant coefficient
    `A_d(0)=1/(q^{d(d-1)/2}(q^d-1)P_{d-1}(q)) = 1/|GL_d(F_q)|`.
  - `pglF_rank_two`, `pglF_rank_two_catalog`, `pglF_rank_three`: explicit
    rank-2/rank-3 rational forms, including the match to Catalog
    `PGLQuotient.heightZeta_rank_two`.
  - Analytic convergence, the identification with the vertex model, `Z_d(s)` as a
    function of real/complex `s`, the Riemann zeta function `ζ(ds)`, and the
    fractional-part/log conversion `q^{k{d log_q T}} T^{-kd}=q^{-k⌊d log_q T⌋}`
    are not formalized here.

- `RationalScale/RootSystemHeightZeta.lean` (Round 23)
  - `RootDatumData`, `faceRatio`, `faceTerm`, `faceZeta`: finite root-datum
    table with rank `r`, positive-root count `N`, height exponents
    `H i = ⟨2ρ,ϖ_i^∨⟩`, rational-scale exponents `p i = D⟨ω,ϖ_i^∨⟩`, support
    counts `Nsub I`, and Levi orders `L I`.
  - `faceZeta_rankTwo`: closed expansion of the four faces for any rank-two
    table over a field.
  - `c2DataW1`, `c2DataW2`, `g2DataW1`, `g2DataW2`, `a3W2Data`, `b2DataW1`,
    `b2DataW2` and `faceZeta_c2W1`, `faceZeta_c2W2`, `faceZeta_g2W1`,
    `faceZeta_g2W2`, `faceZeta_a3W2`, `faceZeta_b2W1`, `faceZeta_b2W2`:
    exact equality between the finite face sum and the explicit rational
    functions for `C₂(ω₁,ω₂)`, `G₂(ω₁,ω₂)`, `A₃(ω₂)` and the dual `B₂` forms.
  - `c2W1F`, `c2W2F`, `g2W1F`, `g2W2F`, `a3W2F`, `d4W1F`: explicit closed
    rational functions (all over any field; `d4W1Den_eq_quartic` gives the
    factored/quartic denominator identity for `D₄,ω₁`).
  - Real pole classifications: `c2W1Den_eq_zero_iff_real`,
    `c2W2Den_eq_zero_iff_real`, `g2W1Den_eq_zero_iff_real`,
    `g2W2Den_eq_zero_iff_real`, `a3W2Den_eq_zero_iff_real`,
    `d4W1Den_eq_zero_iff_real`; numerator positivity on `q>1, w>0`:
    `c2W1Num_pos`, `c2W2Num_pos`, `g2W1Num_pos`, `g2W2Num_pos`,
    `a3W2Num_pos`, `d4W1Num_pos`.
  - `c2W2B`, `c2W2C3`, `c2W2C4`, `c2W2_partial_fraction`: exact two-pole
    partial fraction for `C₂,ω₂` at `w=q³` and `w=q⁴`.
  - `pglPoleS`, `pglPoleS_exp_eq`, `pglPoleS_d_mul`,
    `pglPoleS_d_mul_eq_d2k_iff`: complex vertical pole lattice
    `s_{k,m}=dk+2πimd/log q`, all mapping to `w=q^k`, with
    `d s_{k,m}=d²k` exactly when `m=0`; this is the algebraic input to the
    primitive quotient residue denominator distinction `ζ(d s_{k,m})` for
    `m≠0` vs `ζ(d²k)` at `m=0`.
  - Not proved here: full general-root-system tsum-to-face-sum analytic
    identity, and the `D₄(ω₁)` face-sum-to-closed-form equality (its closed
    form and pole/numerator classification are proved; see Round 23 report).

- `RationalScale/CatalogHeightZeta.lean` (Round 23)
  - `CatalogPGL.Vertex`, `gapAt`, `lam`, `endDim`, `blockRank`, `autOrder`,
    `vertexWeight`, `heightExp`, `height`, `heightZeta`: definitions copied
    from the read-only Catalog `Algebra/PGLQuotient/{VertexModel,
    HeightZetaRankTwo}.lean` (same formulas, local namespace).
  - `CatalogPGL.autOrder_rank_two`, `vertexWeight_rank_two`,
    `height_pow_rank_two`, `summable_rankTwoTerm`: direct rank-two evaluation
    and summability.
  - `CatalogPGL.heightZeta_rank_two_eq_pglF`: exact theorem
    `heightZeta q 2 s = pglF 2 q (q^(s/2))` for `q>1`, `s<2`, linking the
    copied Catalog vertex sum to the rational-scale function.

- `RationalScale.lean`: imports all modules.
- `scripts/check_axioms.lean`: `#print axioms` for all main theorems.

## Axioms

Run:

```bash
lake env lean scripts/check_axioms.lean
```

All theorems depend on at most `[propext, Classical.choice, Quot.sound]`;
the pure involution and root-scaling lemmas use fewer or none.

## What is not formalized

- **Analytic objects**: infinite Dirichlet sums, convergence, the Witten
  zeta functions `W_p(s)` and Riemann `ζ(Ds)` as analytic functions, and
  their meromorphic continuation are outside this project.
- **Infinite Möbius extraction** of primitive sums is not formalized as an
  infinite series identity. Only finite root scaling, finite boxes, and the
  2×2/splitting algebra are proved.
- **KMT/Euler inputs are rational constants** in `Values.lean`.
- **Negative-integer / quotient zero-pole / derivative results** are not
  formalized.
- **General finite abelian character theory** is now formalized in
  `GroupRingGeneral.lean` for arbitrary finite abelian groups via Mathlib's
  `AddChar G ℂ`; the older `GroupRing.lean` cyclic `ZMod N` API is retained.
- **Number-field ideal-pair arithmetic** is formalized at the coefficient
  algebra level (`NumberFieldClassGroup.lean`, `FormalDirichlet.lean`,
  `FormalLSeries.lean`): the gcd decomposition producing
  `Q_k(s) = ∑_l ζ_l(4s) P_{k-l}(s)` from actual integral ideals is still
  encoded as the input identity `Q = idealPairR zeta P`, not proved from
  number-field/ideal structure. `ModelExample.lean` discharges it for an
  explicit unit-ideal model on every finite abelian group; obtaining it from
  actual ideals of `𝓞 K` would require formalizing `Ideal.gcd`/coprime
  residual decomposition and norm counting. Analytic Dirichlet series,
  convergence, Euler products, units/regulators are still outside the project.
- **Artin transport** (`ArtinTransport.lean`, `ConcreteArtin.lean`) is proved
  abstractly and conditionally on a Hilbert class field datum
  `IsHilbertClassField K H`. Constructing `H` or proving global class-field
  theory existence (`ClassFieldTheory.existence_theorem` in external `gln`)
  is not formalized; `gln` uses Lean/Mathlib 4.34.1 and a different import
  layout, so it is not imported here. Concrete unconditional instances proved
  are `K = H = ℚ` (class number one) and finite group models `C₂`/`C₃`; actual
  imaginary quadratic fields `ℚ(√-5)`, `ℚ(√-23)` and their ideal class groups
  are not constructed. Ray-class wrappers do not construct ray class groups
  or moduli either; they treat them as arbitrary finite abelian groups.
- **Function-field reconstruction** is formalized as the formal
  power-series unit/inversion algebra for the concrete Round-15 polynomial
  `1 - 3y + 3y²` and the symbolic quadratic `1 - a y + b y²` over any field,
  with coefficient recovery at orders `0, 4, 8`. Defining elliptic
  curves/coordinate rings, proving the height-zeta equation from point
  counts, handling arbitrary degree-`2g` curve numerators, and coefficient
  extraction for all heights remain outside this project.
- **PGL height zeta** (`PGLHeightZeta.lean`, Round 22) proves only the
  algebraic rational-function/formal-power-series core. The equivalence with
  the vertex sum `∑_g vertexWeight q g * height q g^s` of the Catalog
  `PGLQuotient` model, analytic convergence on `s<d`, meromorphic continuation
  and the actual pole lattices in the complex `s`-plane, `ζ(ds)`, its zeros and
  primitive quotient, the logarithmic/fractional-part rewrite of the tail, and
  the Fourier/Mellin interpretation are unformalized. The non-cancellation
  theorem is the norm-range algebraic statement for `F_d(w)`; no analytic zeta
  zeros or nonvanishing of `ζ'` are used or proved. Round 23's
  `CatalogHeightZeta.lean` closes the definition-level connection at `d=2`
  (exact `heightZeta q 2 s = pglF 2 q (q^(s/2))`), while the arbitrary-rank
  vertex-sum identification and full root-system tsum-to-face-sum theorem
  remain open; the `D₄,ω₁` face-sum equivalence is the only explicit-type
  face equality omitted (its formula and pole/numerator law are formalized).


> **ERRATUM (Round 23/24):** `RationalScale/RootSystemHeightZeta.lean` contains the pre-audit transposed `C2/G2/B2/B3/C3` tables/formulas. See `~/newmath/round23/audit-roadmap.md` and `~/newmath/ERRATA.md` before citing these named root-system formulas. The abstract face-sum framework and rank-2 Catalog bridge are unaffected.
