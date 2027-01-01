# Round 25 Lean formalization and audit

**Date:** 2026-12-31. **Scope:** all writes are under `~/newmath`; `~/lean`
(including the read-only Catalog and Mathlib) was only read, never modified.

## 1. Summary

- Implemented the feasible part of Track 5 in
  `~/newmath/lean/berggren-zeta/BerggrenZeta/BoundaryCorrection.lean` (850 lines):
  the finite D₄-orbit partition and the exact norm-coefficient form of Theorem 3.1,
  `Z_prim = 4 + 4·2^{-s} + 8(1+2^{-s})Z_T`, at the level of formal Dirichlet
  coefficients (`ℕ → ℚ`).
- Added `~/newmath/lean/berggren-zeta/BerggrenZeta/PerronKernel.lean` (91 lines):
  the exact algebraic identity behind Proposition 4.1's pole term
  `M(t;X) = Re(π X^{1/2+it}/(1/2+it))` and a concrete bound
  `|(½cos θ + t sin θ)/(¼+t²)| ≤ 4/(1+|t|)`. The analytic Perron/Mellin
  estimates remain unformalized, as documented below.
- Both modules are imported by `BerggrenZeta.lean`, built successfully, and
  audited in the new `scripts/check_axioms.lean`. All new theorem declarations
  depend only on `[propext, Classical.choice, Quot.sound]`.
- Audited Section 6 and the referenced projects. No code `sorry`/`admit` was
  found, but `native_decide` occurs in two separate projects
  (`catalog-additions/Algebra/BerggrenPellComplete.lean`, copied verbatim from
  `~/lean/Catalog`, and `mzv/Mzv/ShuffleTwoTwo.lean`) and introduces
  `Lean.ofReduceBool` and `Lean.trustCompiler`. Section 6 also overstates
  `RationalScale/` (algebraic, not analytic, rational scaling) and omits that
  `BerggrenHyperbolicGeodesics.lean` lives only as a copied Catalog dependency
  in `catalog-additions`/`audit-catalog`, not in `berggren-zeta`.

## 2. BoundaryCorrection.lean

File: `~/newmath/lean/berggren-zeta/BerggrenZeta/BoundaryCorrection.lean`.

Definitions: `GaussPt := ℤ × ℤ`, `gaussNorm p = p.1.natAbs^2 + p.2.natAbs^2`,
`IsPrimitive p := Nat.Coprime p.1.natAbs p.2.natAbs`,
`primSet N` = primitive points of norm `N` in the finite box `[-N,N]²`,
`axisSet`/`diagSet`, and the four parts `axisPart N`, `diagPart N`,
`interiorOppPart N`, `oddOddInteriorPart N`. The tree side is
`treeSet N = {(a,b) : 0<b<a, gcd(a,b)=1, a+b odd, a²+b²=N}` (exactly the Euclid
pair summands in the paper's definition of `ζ_T`) and `treeCoeff N =
(treeSet N).card`.

Proof architecture:
1. `primSet_eq_parts` and `parts_disjoint`: every primitive point of norm `N`
   is uniquely an axis point, a diagonal point, an opposite-parity interior
   point, or an odd-odd interior point.
2. `interiorOppPart_card`: for each tree pair `t∈treeSet N`, the D₄ orbit
   `{±a,±b}` (plus swapped order) has cardinal 8; the orbits are disjoint and
   cover `interiorOppPart N`, so `#interiorOppPart N = 8 * #treeSet N`.
   This uses `orbitPt : Fin 8 → GaussPt`, `sortedAbs`, and `Finset.card_biUnion`.
3. `oddOddInteriorPart_card`: multiplication by `1+i`,
   `mulOnePlusI (a,b) = (a-b,a+b)`, with inverse
   `divOnePlusI (m,n) = ((m+n)/2,(n-m)/2)`, gives an explicit bijection
   `oddOddInteriorPart (2M) ≃ interiorOppPart M`. Primitiveness is preserved
   using integer Bézout identities; parity and norm doubling are proved.
4. `axisPart_card` and `diagPart_card`: cardinalities `4` at norms `1` and `2`.
5. `boundary_partition_counts` and `boundary_partition_coeff`:
   ```
   primCoeff N = (if N=1 then 4 else 0) + (if N=2 then 4 else 0)
                 + 8 * treeCoeff N + 8 * scaleTwo treeCoeff N,
   ```
   where `scaleTwo f N = if 2 ∣ N then f (N/2) else 0` is coefficient insertion
   of `2^{-s}`.
6. `boundary_partition_formal_dirichlet`:
   ```
   primCoeff = 4 • deltaAt 1 + 4 • deltaAt 2
               + 8 • treeCoeff + 8 • scaleTwo treeCoeff
   ```
   as an equality of formal Dirichlet coefficient sequences `ℕ → ℚ`.

Honest scope: this proves the exact coefficient/orbit identity. It does not
formalize infinite Dirichlet series convergence, the analytic equality
`∑ N^{-s}`, the Dedekind product `Z_{Z[i]}=4ζ L(·,χ_{-4})`, or the explicit
bijection from Euclid pairs to ordered Berggren triples (the paper defines the
tree sum by the same Euclid-pair summands). No `sorry`, `admit`,
`native_decide`, or new `axiom` is used; only kernel `decide` for tiny finite
Finset cardinality lemmas `axisSet_card`/`diagSet_card`.

## 3. PerronKernel.lean and feasibility of Proposition 4.1

File: `~/newmath/lean/berggren-zeta/BerggrenZeta/PerronKernel.lean`.
Proved for `X > 0`, `t : ℝ`:
- `perron_pole_leakage`: the exact identity
  `Re(π·exp(((1/2)+it) log X)/((1/2)+it)) =
   π√X ((1/2)cos(t log X)+t sin(t log X))/(1/4+t²)`.
- `perron_kernel_abs_le`: `|((1/2)cos θ + t sin θ)/(1/4+t²)| ≤ 4/(1+|t|)`.
- `perron_pole_leakage_bound`: the resulting explicit estimate
  `|M(t;X)| ≤ π√X · 4/(1+|t|)`.

Not formalized (and deliberately not faked): Perron's formula and truncation
contour, analytic continuation of `Z_{Z[i]}`, summability of the Gaussian
lattice series, `L(1,χ_{-4})=π/4` and the residue `Res_{s=1} Z_{Z[i]}=π`,
zero-resonance amplitudes `O(log X)`, and smooth Mellin-kernel smoothing. Those
would require substantial Mathlib analytic number theory beyond the current
finite/algebraic modules; they are recorded as open analytic inputs.

## 4. Build and axiom verification

Commands run (all from the respective project directories):

| Project | Command | Result |
|---|---|---|
| `berggren-zeta` | `lake build` | exit 0, `Build completed successfully (8036 jobs)` |
| `berggren-zeta` | `lake env lean scripts/check_axioms.lean` | exit 0; 11 declarations, all `[propext, Classical.choice, Quot.sound]` |
| `rational-scale` | `lake build` | exit 0, `Build completed successfully (8044 jobs)` |
| `rational-scale` | `lake env lean scripts/check_axioms.lean` | exit 0; 200 declarations, all subsets of standard axioms, no `Lean.ofReduceBool` |
| `gln-artin` | `lake build` | exit 0, `Build completed successfully (9013 jobs)` |
| `gln-artin` | `lake env lean scripts/check_axioms.lean` | exit 0; 78 declarations, all `[propext, Classical.choice, Quot.sound]` |
| `catalog-additions` | `lake build` | exit 0, `Build completed successfully (8034 jobs)` |
| `mzv` | `lake build` | exit 0, `Build completed successfully (1071 jobs)` |
| `mzv` | `lake env lean scripts/check_axioms.lean` | exit 0; see table below |
| `audit-catalog` | targeted build `lake build Algebra.BerggrenPellComplete Computation.BerggrenHyperbolicGeodesics` | exit 0 |

New `berggren-zeta/scripts/check_axioms.lean` prints:
`berggren_closed_form`, `Zarith_closed_form`, `primSet_card_eq_sum_parts`,
`interiorOppPart_card`, `oddOddInteriorPart_card`, `boundary_partition_counts`,
`boundary_partition_coeff`, `boundary_partition_formal_dirichlet`,
`perron_pole_leakage`, `perron_kernel_abs_le`, `perron_pole_leakage_bound`
— each depends on exactly `[propext, Classical.choice, Quot.sound]`.

## 5. Section 6 claim / file audit

| Section 6 claim or item | Actual file / declarations | `sorry` / `native_decide` / axioms | Correction / scope |
|---|---|---|---|
| Berggren closed-form identities `BerggrenZeta/ClosedForm.lean` | Exists in `berggren-zeta`; `berggren_closed_form`, `Zarith_closed_form`; also `Defs`, `Summability`, `EulerProduct`, `FiniteProduct`, `TreeZeta`, `OrientedArea` | No `sorry`/`native_decide`; all checked definitions standard `[propext, Classical.choice, Quot.sound]` | True as an Euler-product/arithmetic identity for `g` (`2Z+1`). The combinatorial identification of `g` with actual tree triples is still not proved; Round 25 adds the separate norm-coefficient boundary partition, not that identification. |
| Boundary correction Theorem 3.1 | New `BerggrenZeta/BoundaryCorrection.lean`; key `boundary_partition_formal_dirichlet`, `oddOddInteriorPart_card`, `interiorOppPart_card` | No `sorry`/`native_decide`; all new theorems standard axioms | Exact coefficient-level D₄ partition proved; analytic Dirichlet-series equality and triple parametrization remain open. |
| Hyperbolic geodesic classifications `BerggrenHyperbolicGeodesics.lean` | **Not in `berggren-zeta`.** Byte-identical copy in `catalog-additions/Computation/BerggrenHyperbolicGeodesics.lean` and `audit-catalog/Computation/...` (md5 `916e03d2…`), copied from `~/lean/Catalog/Computation/BerggrenHyperbolicGeodesics.lean` | No `sorry`/`native_decide`; `cosh_dist_node`, `log_lt_dist_base_node`, `gram_eq_seedDet_sq`, `gram_quantization`, `dist_base_pellOrbit`, `isLeast_dist_vline`, `middle_spine_not_collinear` all `[propext, Classical.choice, Quot.sound]` | Paper should cite the full `catalog-additions/...` path and note it is a read-only Catalog copy, not a new BerggrenZeta module. Statements checked compile and use standard axioms. |
| `RationalScale/` “Rational Scale Principle functoriality” | `~/newmath/lean/rational-scale/RationalScale/*.lean`: `Seed`, `Values`, `Tuples`, `GroupRing`, `GroupRingGeneral`, `FormalDirichlet`, `FormalLSeries`, `FunctionField`, `NumberFieldClassGroup`, `ClassGroupApplications`, `ArtinTransport`, `HilbertClassField`, `ConcreteArtin`, `ModelExample`, `PGLHeightZeta`, `RootSystemHeightZeta`, `CatalogHeightZeta` | No `sorry`/`native_decide`; build 8044 jobs; 200 printed declarations all subsets of standard axioms | The general analytic law `Z_{H_α}(s)=Z_H(αs)` is **not** a Lean theorem here. What is formalized is algebraic scaling (`powScale`, root-product scaling, formal Dirichlet power-series coefficient algebra), plus abstract/conditional Artin transport. Analytic convergence/continuation is explicitly out of scope. |
| `RationalScale/RootSystemHeightZeta.lean` | Named `c2DataW1/c2W1F`, `g2DataW1/g2W1F`, `g2DataW2/g2W2F`, `b2DataW2`, etc.; abstract `faceZeta`/`RootDatumData`; `a3W2`, `d4W1`, `pglPoleS` | Compiles, standard axioms | Per `ERRATA.md` and `round23/audit-roadmap.md`, the file contains pre-audit transposed `C2/G2/B2/B3/C3` tables/formulas. Do not cite those named root-system formulas as corrected. `C2ω2`/`B2ω1`, `A3ω2`, `D4ω1` closed forms, abstract face framework, and `CatalogHeightZeta` rank-2 bridge survive. |
| `RationalScale` PGL / class-group / Artin transport | `PGLHeightZeta`, `CatalogHeightZeta`, `FormalDirichlet/FormalLSeries`, `NumberFieldClassGroup`, `ArtinTransport`, `HilbertClassField`, `ConcreteArtin`, `ModelExample` | No forbidden tactics; standard axioms | PGL results are rational-function/formal-power-series algebra; `CatalogPGL.heightZeta_rank_two_eq_pglF` is an exact rank-2 definition-level bridge. `idealPairQ = idealPairR` is an input hypothesis except for the explicit unit model; Artin transport is conditional on a Hilbert-class-field datum in this project. |
| Class-field bridges `GlnArtin/` | `~/newmath/lean/gln-artin/GlnArtin/{Hilbert,Concrete,RayClass,RealQuadratic,Arithmetic,CatalogBridge}.lean`; 78 checked declarations | No `sorry`/`admit`/`native_decide`/`axiom` in project; build 9013 jobs; all 78 checked declarations `[propext, Classical.choice, Quot.sound]` | Accurate as **abstract/existential** class-field theory: `exists_isHilbertClassField` and `exists_artinTransport` are unconditional for every number field using the vendored gln `ClassFieldTheory.existence_theorem` (copied read-only under `ForMathlib/`), but produce an existential `∃ L`, not explicit fields. `classNumber_quad5_eq_two`/`classNumber_quad23_eq_three` are conditional on `Quad5ClassNumberInputs`/`Quad23ClassNumberInputs`. `AdjoinRoot (X²+23)` is the nonmaximal order `ℤ[√-23]`. No analytic L-function continuation/Chebotarev compatibility is proved. |
| “zero unproven placeholders (`sorry`) and audited axiom dependencies” | Repository-wide grep `sorry|admit|native_decide` excluding `.lake`: 0 in `berggren-zeta`, `rational-scale`, `gln-artin`; 32 in `catalog-additions`; 32 in copied `audit-catalog/Algebra/BerggrenPellComplete.lean` plus 2 prose mentions in `audit-catalog/Novelty`; 3 matches in `mzv` (2 tactic proofs + 1 doc comment) | No `sorry`/`admit` code found. `native_decide` occurs in `catalog-additions/Algebra/BerggrenPellComplete.lean` (32 occurrences, copied from Catalog) and `mzv/Mzv/ShuffleTwoTwo.lean` (2 proofs) | The sentence must disclose nonstandard axioms from `native_decide`. `B2iter_1`/`B2hyp_4` etc. depend on `[Lean.ofReduceBool, Lean.trustCompiler]`; MZV `shuffle_z2_z2_list` and `_counts` do too, and `shuffle_z2_z2_mem` inherits them. `d2_polynomial_identity` uses only `[propext, Quot.sound]`. `audit-catalog/Audit/AxiomNative.lean` confirms the native issue; `audit-catalog/Audit/Axioms.lean` currently fails at stale unknown `BerggrenZeta.B2iter_1`. |
| Other catalog-additions / older proofs | `Computation/BerggrenB2Spine.lean` (new round module), `Algebra/WittenZetaB2Instance.lean`, `Algebra/WittenZetaG2Instance.lean`, `Computation/BerggrenPellClassification.lean`, `Algebra/WittenZetaLeadingResidue.lean` | `B2Spine` uses kernel `decide` only at small base cases; no `native_decide`; `B2iter_pyth`, `B2hyp_recurrence`, `b2Seed_complete`, B2/G2 Witten leading-residue and transfer theorems checked standard `[propext, Classical.choice, Quot.sound]`/`[propext, Quot.sound]` | `catalog-additions` builds; its README correctly labels the four dependency copies (including `BerggrenPellComplete` and `BerggrenHyperbolicGeodesics`) as unchanged Catalog copies, not new work. `audit-catalog/Novelty/IharaZeta.lean` and `SiegelWeilE8ThetaMoebius.lean` grep hits are comments only. |

## 6. Bottom line and honest limitations

- Round 25 succeeds on the algebraic Track 5 target: Theorem 3.1's boundary
  correction is now a sorry-free, standard-axiom Lean theorem at coefficient
  level, and Proposition 4.1's rational kernel identity and explicit decay bound
  are formalized.
- Still unformalized: analytic Dirichlet series identities, Dedekind product,
  `L(1,χ_{-4})=π/4`, residue `π`, Perron formula, zero resonances, Mellin
  smoothing, actual Berggren-tree generation/bijection, analytic rational-scale
  functoriality, and concrete class numbers for `ℚ(√-5)`/`ℚ(√-23)`.
- Paper corrections recommended: qualify Section 6's axiom statement around
  `native_decide`; cite the correct path for `BerggrenHyperbolicGeodesics.lean`
  and label it a copied Catalog dependency; replace “Rational Scale Principle
  functoriality” by the algebraic scaling actually formalized; describe
  `GlnArtin` as existential/conditional with the named class-number hypotheses;
  and repeat the `RootSystemHeightZeta.lean` erratum warning wherever those
  named root-system formulas are cited.
