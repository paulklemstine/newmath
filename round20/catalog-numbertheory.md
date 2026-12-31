# Round 20 catalog mining: NumberTheory, Algebra, Pythagorean, Bridges

**Date:** 2026-12-30. **Scope:** `/home/raver1975/lean/Catalog/{NumberTheory,Algebra,Pythagorean,Bridges}`, read-only; `.lake`, `docs/Catalog`, and other top dirs excluded. No file under `~/lean` was modified or built. Counts/status were obtained with `rg`/`find`/Python on sources; build status comes from existing `.lake` artifacts and file imports, not from running `lake`.

## 1. Inventory and status

| top dir | `.lean` files | lines (`wc -l`) | nested dirs with files |
|---|---:|---:|---:|
| `NumberTheory/` | 373 | 83,080 | 29 |
| `Algebra/` | 440 | 87,948 | 66 |
| `Pythagorean/` | 347 | 76,555 | 37 |
| `Bridges/` | 1,545 | 413,240 | 106 |
| **total** | **2,705** | **660,823** | — |

- **Duplication:** 214 basenames occur in ≥2 of these dirs (357 duplicate files); `docs/Catalog` mirrors much of the tree (9,589 extra `.lean` files) and was excluded. Some duplicates differ only in import prefix (`Algebra/HilbertClassField*` vs `NumberTheory/HilbertClassField*`).
- **Auto-generated:** 241 in-scope files (33 NumberTheory, 73 Algebra, 25 Pythagorean, 110 Bridges) carry an "Auto-generated from theorem catalog database" header. Many are vacuous stubs (e.g. `Bridges/PosetTheory/E8LatticeSurgery.lean`: `e8_root_count : (240 : ℕ) = 240 := rfl`, no E8 lattice content). Treat as leads only.
- **Sorry/axiom status (comment-stripped source scan):** 0 `sorry`, 0 `admit`, 0 `axiom` in all 2,705 files. 85 files use `native_decide` (trust-compiler), including `Algebra/BerggrenPellComplete.lean` (32 uses), `Bridges/BerggrenFiniteSpectral.lean` (21), `Bridges/BerggrenHeckeSpectral.lean` (3). All files listed in §2–§3 below use only kernel `decide` where applicable and have no `native_decide`.
- **Build artifacts:** `Catalog/.lake/build/lib/lean` contains 422 `.olean`s (Algebra 3, Bridges 10, Cryptography 363, Shared 24, etc.); **none** under `NumberTheory/` or `Pythagorean/`, and among §2–§3 only `Algebra/WittenZetaLeadingResidue.olean` exists. Absence is not evidence of a failing proof—just not built here.
- **Stale imports:** 346 of 576 `import` lines in `NumberTheory/` use `Catalog.NumberTheory.*`/`Catalog.Shared.*`, while `Catalog/lakefile.toml` declares `lean_lib NumberTheory` (no `Catalog` prefix). This is the Round-11-reported `unknown module prefix 'Catalog'` build failure; `NumberTheory/SpectralZeta`, `SolomonZeta/*`, `HilbertClassField*`, `LanglandsSymmetricPower`, and `MoonshineNewtonRecursion` are affected. `Algebra/` and `Pythagorean/` are almost all relative/Mathlib imports; `Bridges/` has only 2 `Catalog.*` imports. The `Algebra/HilbertClassField*` chain is relative except `HilbertClassFieldIntermediate` imports `NumberTheory.HilbertClassFieldLanglands`, whose `Catalog.*` imports remain stale.
- **Missing areas:** no in-scope file formalizes MZVs, double shuffle, period polynomials, Maass/Selberg trace formula, Hecke L-functions analytically, or Perron's formula. `SublevelZeroEqDivisors` (31 lines) is a trivial `N % x = 0 ↔ x ∣ N` lemma. `Bridges/LFunctions/GL2SpectralDecomposition` has a vacuous placeholder `sharpAsymptoticGapConjecture : ... → True`; do not cite it as a conjecture.

### High-value files (line counts, source-stated status)

| path | lines | status / notes |
|---|---:|---|
| `Algebra/WittenZetaLeadingResidue.lean` | 195 | proved; Mathlib only; already in `catalog-additions` |
| `Algebra/PGLQuotient/{HeightZetaGeneral,CuspTail,HeightThreshold,VertexVolumeGeneral}.lean` | 408/363/244/201 | proved; Mathlib+relative; not in `catalog-additions` |
| `Algebra/PGLQuotient/{VertexModel,TwistedWeight,VolumeAlgebra,HeightZetaRankTwo,OpenStratum,VertexVolumeRankThree,VertexVolumeConsistency}.lean` | 267/335/289/232/227/248/109 | proved; dependency package for above |
| `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy,PrimeChords,GraphOperations}.lean` | 226/182/237/99/123/177 | proved; last two need Novelty/MachineLearning imports |
| `NumberTheory/SpectralZeta.lean` | 549 | proved; stale `Catalog.NumberTheory.*` imports |
| `NumberTheory/SolomonZeta/{AbelianPGroup,JordanTotient,Examples,Applications,PartitionType}.lean` | 153/189/82/227/202 | proved; stale `Catalog.Shared.SolomonZeta.*` imports |
| `NumberTheory/SolomonZetaFreenessCriterion.lean` | 397 | proved; stale imports; Möbius/free-module criterion |
| `NumberTheory/HilbertClassField{Langlands,Intermediate,Descent}.lean` | 116/83/348 | proved conditional on Artin datum `e`; stale imports |
| `NumberTheory/ClassFieldTransfer.lean` | 127 | proved conditional; capitulation/transfer |
| `NumberTheory/{ElementaryAbelianClassField,KleinFourClassField,CyclicClassGroupDescent}.lean` | 303/361/115 | proved conditional; subgroup/field counts |
| `Pythagorean/NumberTheory/HilbertClassField.lean` | 158 | proved; Mathlib only; `IsHilbertClassField` datum + `ℚ` case |
| `Pythagorean/NumberTheory/CyclotomicFrobenius.lean` | 636 | proved; Mathlib only; explicit cyclotomic Artin map |
| `Bridges/{GraphZetaPrimeCycle,PosetTheory/HeckeEigenvalueRecursion,LanglandsSymmetricSquareFunctoriality}.lean` | 98/274/127 | proved; Mathlib only |
| `Bridges/{MetrizedJacobian,LFunctions/GraphRiemannRoch,LFunctions/GL2SpectralDecomposition}.lean` | 285/283/599 | proved Mathlib-only; last has placeholder conjecture defs |
| `Pythagorean/BrillNoether/Jacobian.lean` | 154 | proved Mathlib+relative; reduced divisor reps/finiteness |
| `NumberTheory/Langlands{SymmetricPower,TensorTransfer,RamanujanTau,GeneralClebschGordan}.lean` | 390/310/117/179 | proved; stale Shared imports; local Satake/Euler theory |
| `NumberTheory/MoonshineNewtonRecursion.lean` | 525 | proved; Mathlib+relative; all-degree eta-quotient recursion |
| `Algebra/BerggrenPellComplete.lean` | 123 | generated finite checks; **32 native_decide**; copied in `catalog-additions` |

## 2. Top 15 concrete usable results/lemmas

1. **Universal Witten leading-residue/normalization core** — `Algebra/WittenZetaLeadingResidue.lean`. Proved, no sorry; Mathlib only; already built in `catalog-additions`.
   - `theorem universalLeadingResidue_pos (D : RootInvariants) : 0 < D.universalLeadingResidue`
   - `theorem ordinary_residue_from_normalized {ξ ζ : ℝ → ℝ} {s₀ R K : ℝ} (hK : 0 < K) (hnorm : ∀ s, ζ s = K ^ s * ξ s) (hξ : HasLeadingResidueAt ξ s₀ R) : HasLeadingResidueAt ζ s₀ (K ^ s₀ * R)`
   - `theorem universalLeadingResidue_dual (D E : RootInvariants) (hrank : D.rank = E.rank) ... : D.universalLeadingResidue = E.universalLeadingResidue`
   - **Why:** directly serves E8/A2/D4 root-system Witten values and normalization transfers (B2/G2 already use it in `catalog-additions`; E8/A2 instances and `parabolic_defect_pos`/`metric_factor_cancellation` are unused). Note: it formalizes the algebraic/local normalization core, not an analytic asymptotic proof of a specific Witten zeta.

2. **PGL_d height-zeta rationality and genuine pole at `s=d`** — `Algebra/PGLQuotient/HeightZetaGeneral.lean`. Proved; Mathlib+relative only.
   - `theorem heightZeta_rational_general (hq : 1 < q) {d : ℕ} (hd : 1 ≤ d) : ∃ P Q : Polynomial ℝ, ∀ s : ℝ, s < d → Q.eval (q ^ (s / (d : ℝ))) ≠ 0 ∧ heightZeta q d s = P.eval (q ^ (s / (d : ℝ))) / Q.eval (q ^ (s / (d : ℝ)))`
   - `theorem heightZeta_unbounded_general (hq : 1 < q) {d : ℕ} (hd : 2 ≤ d) (M : ℝ) : ∃ s : ℝ, s < d ∧ M < heightZeta q d s`
   - `heightZeta_rank_two` gives the explicit `1/(q(q-1)(q²-1)) + q^{s/2}/((q-1)² q (q-q^{s/2}))`.
   - **Why:** exact rational function of `u=q^{s/d}` with pole at `d`; a discrete model for rational-scale height/primitive zeta `Z/ζ(ds)` and cusp poles. Caveat: real positive-moment zeta only, no complex continuation.

3. **Sharp PGL cusp-tail `T^{-d}`** — `Algebra/PGLQuotient/CuspTail.lean`. Proved; no sorry.
   - `theorem cuspTail_asymptotic (hq : 1 < q) (hd : 2 ≤ d) : ∃ c C : ℝ, 0 < c ∧ 0 < C ∧ ∀ T : ℝ, 1 ≤ T → c * T ^ (-(d:ℝ)) ≤ cuspTail q d T ∧ cuspTail q d T ≤ C * T ^ (-(d:ℝ))`
   - **Why:** exact two-sided cusp decay, matching cusp/Maass/Selberg tail and the exponent `d` in `ζ(ds)`; could calibrate our Maass divisor `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]`.

4. **PGL integrability threshold and arbitrary-rank vertex volume** — `Algebra/PGLQuotient/HeightThreshold.lean` and `VertexVolumeGeneral.lean`. Proved; complete 11-file Mathlib+relative package (`VertexModel`, `TwistedWeight`, `VolumeAlgebra`, ...).
   - `theorem summable_weight_height_iff (hq : 1 < q) (hd : 2 ≤ d) (s : ℝ) : Summable (fun g : Vertex d => vertexWeight q g * height q g ^ s) ↔ s < d`
   - `theorem vertexVolume_general_rank (hq : 1 < q) {d : ℕ} (hd : 1 ≤ d) : ∑' g : Vertex d, vertexWeight q g = d / (Pfac q d * Pfac q (d - 1))`
   - **Why:** exact abscissa `s=d` and closed volume/normalization; pairs with item 2 for a self-contained rational-scale PGL model and with function-field/Bruhat–Tits interpretations.

5. **Reciprocal-zero Vieta invariance and conjugate-pair positivity** — `Algebra/ReciprocalZeroHarmonics/Core.lean`. Proved; Mathlib only.
   - `theorem harmonicSum_eq_neg_deriv_div (P : ℂ[X]) (s : Multiset ℂ) (a : ℂ) (ha : a ≠ 0) (hP : P = C a * rootPoly s) (h : ∀ r ∈ s, r ≠ 0) : harmonicSum s = -((derivative P).eval 0) / P.eval 0`
   - `theorem criticalZero_pair_inv (t : ℝ) : (criticalZero t)⁻¹ + (criticalZero (-t))⁻¹ = ((1 / (1 / 4 + t ^ 2) : ℝ) : ℂ)`
   - `theorem harmonicSum_pairedOrdinates (S : Multiset ℝ) : harmonicSum (pairedOrdinates S) = (((S.map fun t => 1 / (1 / 4 + t ^ 2)).sum : ℝ) : ℂ)`
   - **Why:** the algebraic/positivity engine for our explicit zero-sum residues at `ρ/4`, triangular `Z_Δ(0)`, and finite-zero spectra; multiplicity-sensitive.

6. **Rational chord invariance and window zero-exclusion** — `Algebra/ReciprocalZeroHarmonics/Rationality.lean` + `WindowDichotomy.lean`. Proved; `WindowDichotomy` Mathlib only, `Rationality` imports `Novelty.IharaZeta`.
   - `theorem harmonicSum_roots_rat (P : ℚ[X]) (hP : P.eval 0 ≠ 0) : harmonicSum (P.map (algebraMap ℚ ℂ)).roots = ((-((derivative P).eval 0) / P.eval 0 : ℚ) : ℂ)`
   - `theorem localFactor_chord (l q α β : ℂ) (hs : α + β = l) (hp : α * β = q) (ha : α ≠ 0) (hb : β ≠ 0) : localFactor l q α⁻¹ = 0 ∧ localFactor l q β⁻¹ = 0 ∧ harmonicSum {α⁻¹, β⁻¹} = l`
   - `theorem windowSum_pairedOrdinates_eq_zero_iff (S : Multiset ℝ) (T : ℝ) : windowSum (pairedOrdinates S) T = 0 ↔ ∀ t ∈ S, T < |t|`
   - **Why:** finite rational approximations of `Z_Δ` have rational Vieta residuals; Ihara local-factor chord = trace; zero-window halfline gives a rigorous nonzero certificate for a zero inside `|t|≤T`. Round 9 noted the window lemma but it was never used for our scaled-zero data.

7. **Renormalized convergence, explicit tail, and failure of unpaired sum** — `Algebra/ReciprocalZeroHarmonics/Convergence.lean`. Proved; Mathlib only; hypotheses explicit (RvM-type lower bound on ordinates), no unproved zeta input.
   - `theorem summable_renormalized_of_rvm (a : ℝ) (ha : 0 < a) (g : ℕ → ℝ) (hg : ∀ n : ℕ, a * ((n : ℝ) + 1) / Real.log ((n : ℝ) + 2) ≤ g n) : Summable (pairedTerm g)`
   - `theorem tail_bound_of_separated (a : ℝ) (ha : 0 < a) (g : ℕ → ℝ) (hg : ∀ n, a * (n + 1) ≤ g n) (N : ℕ) (hN : 1 ≤ N) : ∑' n : ℕ, pairedTerm g (n + N) ≤ 1 / (a ^ 2 * N)`
   - `theorem not_summable_unpaired (b : ℝ) (g : ℕ → ℝ) (hpos : ∀ n, 0 < g n) (hub : ∀ n, g n ≤ b * (n + 1)) : ¬ Summable fun n : ℕ => 1 / g n`
   - **Why:** supplies the convergence/tail bookkeeping for our explicit 60-zero formula; makes the necessity of conjugate pairing formal.

8. **Spectral zeta of the oriented double `O=ℤ[τ]/(τ²−1)`** — `NumberTheory/SpectralZeta.lean`. Proved; stale imports (`Catalog.NumberTheory.*`); Round 10/11 noted as trivial quotient rewriting, but its arithmetic consequences remain unexploited in later rounds.
   - `theorem spectralZeta_eq {s : ℂ} (hs : 1 < s.re) : spectralZeta s = riemannZeta s ^ 2 * (1 - (2 : ℂ) ^ (-s))`
   - `theorem spectralZeta_two : spectralZeta 2 = ((Real.pi : ℂ) ^ 4) / 48`
   - `theorem orientedRH_strip_iff : (∀ s, spectralZetaC s = 0 → 0 < s.re → s.re < 1 → s.re = 1/2) ↔ (∀ s, riemannZeta s = 0 → 0 < s.re → s.re < 1 → s.re = 1/2)`
   - `theorem not_orientedRiemannHypothesis` + `one_sub_two_cpow_periodPoint` (extra zero at `periodPoint=2πi/log2`).
   - **Why:** exact Dedekind-zeta product for a non-domain order with a ramified branch factor; gives a controlled model for nonmaximal-order/class-group L-functions and branch singularities, plus special value `π⁴/48` comparable to our rational theta/Witten values.

9. **Solomon/Hall local lattice counts, Jordan totients, Möbius freeness criterion** — `NumberTheory/SolomonZeta/{AbelianPGroup,JordanTotient,Examples}.lean`, `SolomonZetaFreenessCriterion.lean`. Proved; stale `Catalog.Shared.SolomonZeta.*` imports.
   - `theorem autCard_mul_quotIsoCount_pGroup [Fact p.Prime] {e : ℕ} (hpe : ∀ x : X, ((p : ℤ) ^ e) • x = 0) (n : ℕ) : autCard ℤ X * quotIsoCount ℤ (Fin n → ℤ) X = (∏ i : Fin (finrank (ZMod p) (FrattiniQuot p X)), (p ^ n - p ^ (i : ℕ))) * Nat.card (pRad p X) ^ n`
   - `theorem totient_mul_quotIsoCount_zmod_eq_jordan (m n : ℕ) (hm : m ≠ 0) : (m.totient : ℤ) * (quotIsoCount ℤ (Fin n → ℤ) (ZMod m) : ℤ) = ∑ d ∈ m.divisors, (moebius d : ℤ) * ((m / d : ℕ) : ℤ) ^ n`
   - `theorem nonempty_linearEquiv_free_iff_mobiusWeight_eq_padic (p : ℕ) [Fact p.Prime] (M : Type) ... (n : ℕ) : Nonempty (M ≃ₗ[ℤ_[p]] (Fin n → ℤ_[p])) ↔ ∀ X ..., mobiusWeight ℤ_[p] M X = (freeMobiusWeight ℤ_[p] n X : ℤ)`
   - **Why:** exact local subgroup/quotient counts for class-group inverse and Cohen–Lenstra local moments; Hall's formula replaces complicated submodule posets by `#pX` and `dim X/pX`; Round 10/11 only logged it.

10. **Hilbert class field Artin GL(1) transport** — `NumberTheory/HilbertClassFieldLanglands.lean` (same API in `Algebra/HilbertClassFieldLanglands.lean` with cleaner imports). Proved conditional on `e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K)`; stale in `NumberTheory/`, relative in `Algebra/`.
    - `def classToGalois (e : ...) (χ : IdealClassCharacter K) : HilbertGaloisCharacter K H := χ.comp e.toMonoidHom`
    - `def unramifiedGL1Correspondence (e : ...) : IdealClassCharacter K ≃* HilbertGaloisCharacter K H`
    - `theorem finrank_one_iff_ringOfIntegers_pid (e : ...) : Module.finrank K H = 1 ↔ IsPrincipalIdealRing (RingOfIntegers K)`
    - **Why:** exactly the interface required by the Round-19 `ArtinTransport` blueprint; it assumes `e` (does not construct the Hilbert class field). Combine with `classToGalois_galoisToClass` and `galoisToClass_classToGalois`.

11. **Class-field descent, character descent, and transfer/capitulation** — `NumberTheory/HilbertClassFieldDescent.lean` + `ClassFieldTransfer.lean`; related counts in `ElementaryAbelianClassField.lean`, `KleinFourClassField.lean`, `CyclicClassGroupDescent.lean`. Proved conditional on `e`; stale imports.
    - `theorem character_descent ... (L : IntermediateField K H) (χ : ClassGroup (RingOfIntegers K) →* ℂˣ) : (∃ ρ : (L ≃ₐ[K] L) →* ℂˣ, ∀ σ : H ≃ₐ[K] H, χ (e σ) = ρ (restrictHom K H e L σ)) ↔ ∀ s ∈ artinImage K H e L, χ s = 1`
    - `theorem existsUnique_intermediateField ... (S : Subgroup ...) : ∃! L : IntermediateField K H, artinImage K H e L = S`
    - `def classFieldGL1Correspondence ... (S : Subgroup ...) : ((ClassGroup (RingOfIntegers K) ⧸ S) →* ℂˣ) ≃* ((classField ... ≃ₐ[K] ...) →* ℂˣ)`
    - `theorem coe_transfer_artinImage (L) (c) : ((MonoidHom.transfer (MonoidHom.id (artinImage K H e L)) c : ...) : ClassGroup ...) = c ^ Module.finrank K L`; `transfer_artinImage_top_eq_one` = every class capitulates at top.
    - `theorem card_intermediateField_eq_sum_gaussBinom ... : Nat.card (IntermediateField K H) = ∑ k ∈ Finset.range (r + 1), gaussBinom p r k` (`ElementaryAbelianClassField`) and `existsUnique_intermediateField_finrank` (`CyclicClassGroupDescent`).
    - **Why:** connects our class-group character inversion and recovered `L_K(s,χ)` to actual intermediate fields/characters and transfer; conditional hypotheses are explicit and satisfiable with our `D=-20,-23,-47,-120` fields (PARI data from Round 17/19).

12. **Unconditional Hilbert-class-field datum plus explicit cyclotomic Frobenius** — `Pythagorean/NumberTheory/HilbertClassField.lean` + `CyclotomicFrobenius.lean`. Proved; Mathlib only.
    - `structure IsHilbertClassField (K H : Type*) ... where finiteDimensional; galois; unramified : ∀ Q, Q.IsPrime → Algebra.IsUnramifiedAt (𝓞 K) Q; artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`
    - `theorem finrank_eq_classNumber (h : IsHilbertClassField K H) : Module.finrank K H = classNumber K`; `noncomputable def ratIsHilbertClassField : IsHilbertClassField ℚ ℚ`; `IsHilbertClassField.rat_finrank_eq_one`.
    - `noncomputable def artinMap : (ZMod n)ˣ ≃* (L ≃ₐ[ℚ] L)` for cyclotomic `L/ℚ`; `theorem artinMap_unitOfCoprime_zeta ... : artinMap L (ZMod.unitOfCoprime m hm) ζ = ζ ^ m`; `theorem isArithFrobAt_iff_map_eq ... : σ.IsArithFrobAt Q ↔ σ ζ = ζ ^ p`.
    - **Why:** gives a concrete unconditional `ℚ` datum and an explicit Artin/Frobenius map for cyclotomic fields, which can serve as the computable Artin transport instance; not previously used in `~/newmath` (search shows no `CyclotomicFrobenius` reference).

13. **Langlands symmetric-power/tensor local Euler factors** — `NumberTheory/LanglandsSymmetricPower.lean`, `LanglandsTensorTransfer.lean`, `LanglandsGeneralClebschGordan.lean`; importable Mathlib-only alternative `Bridges/LanglandsSymmetricSquareFunctoriality.lean`. Proved; `NumberTheory` copies have stale `Catalog.Shared.*` imports.
    - `theorem symL_mul_symEuler (n : ℕ) (a b : R) : symL n a b * symEuler n a b = 1`
    - `theorem gelbart_jacquet (a b : R) : symL 2 a b = PowerSeries.mk (hecke3 (hecke a b 2) ((a * b) * hecke a b 2) ((a * b) ^ 3))`
    - `theorem rankin_selberg_sym_two (a b : R) : PowerSeries.mk (fun k => hecke a b k ^ 2) * symEuler 2 a b = 1 + C (a * b) * X`
    - `theorem symcube_transfer (a b : R) : ...`; `theorem symL_two_coeff_norm_le (a b : ℂ) (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (k : ℕ) : ‖coeff k (symL 2 a b)‖ ≤ (k + 1) * (k + 2) / 2`
    - **Why:** exact local Hecke matrices for our CM/weight-4 angle twists and Rankin–Selberg decompositions; gives a formal vocabulary for Euler factors `L(Sym²π)` and tempered bounds, still unused in our CM moment papers.

14. **Ihara local factor explicit formula and GL(2) Hecke Cassini/addition law** — `Bridges/GraphZetaPrimeCycle.lean` + `Bridges/PosetTheory/HeckeEigenvalueRecursion.lean`. Proved; Mathlib only.
    - `theorem finite_explicit_formula (l q α β u : ℂ) (hs : α + β = l) (hp : α * β = q) (N : ℕ) : localFactor l q u * (∑ k ∈ Finset.range (N + 1), spectralPowerSum α β (k + 1) * u ^ k) = l - 2 * q * u - spectralPowerSum α β (N + 2) * u ^ (N + 1) + q * spectralPowerSum α β (N + 1) * u ^ (N + 2)`
    - `theorem ramanujan_critical_circle (l q : ℝ) (hq : 0 < q) (hl : l ^ 2 ≤ 4 * q) (z : ℂ) (hz : localFactor l q z = 0) : ‖z‖ = 1 / Real.sqrt q`
    - `theorem cassini_hecke (a q : R) (n : ℕ) : heckeSeq a q (n + 1) ^ 2 - heckeSeq a q (n + 2) * heckeSeq a q n = q ^ (n + 1)`; `heckeSeq_addition`; `tropHecke_ramanujan_affine (a q : ℝ) (haq : 2 * a ≤ q) (n : ℕ) : tropHeckeSeq a q n = n * a`.
    - **Why:** finite explicit formula/error terms and Hecke recursion are ready-made algebraic wrappers for cusp/CM and Berggren/spectral experiments; `localFactor_chord` in item 6 links this to reciprocal zeros.

15. **Metric-graph period matrix and finite-graph Jacobian normal form** — `Bridges/MetrizedJacobian.lean`, `Bridges/LFunctions/GraphRiemannRoch.lean`, `Pythagorean/BrillNoether/Jacobian.lean`. Proved (but note `GraphRiemannRoch.RiemannRochHolds` and `CanonicalRankConjecture` are merely *definitions*, not theorems); all relative/Mathlib.
    - `theorem periodMatrix_posDef ... (hC_full : LinearIndependent ℝ ...) (x) (hx : x ≠ 0) : let Q := CRᵀ * L * CR; 0 < dotProduct x (fun i => ∑ j, Q i j * x j)`
    - `theorem uniform_length_period_equals_cycle_gram {g : ℕ} (C : Matrix E (Fin g) ℤ) : ... Q = CRᵀ * CR`
    - `theorem canonical_divisor_degree : GraphDivisor.degree (canonicalDivisor G) = 2 * genus G - 2`
    - `theorem exists_reps (hG : G.Connected) (q : V) (d : ℤ) : ∃ R : Finset (Divisor V), ... ∧ #R ≤ ∏ v ∈ univ.erase q, G.degree v`
    - **Why:** supplies reduced-divisor uniqueness and Jacobian finiteness/period-matrix formalism that can be compared with our Round-14–16 function-field Jacobian/class-group reconstruction; currently absent from `newmath`.

*(Also notable, not in top 15: `NumberTheory/MoonshineNewtonRecursion.lean:newton_recursion` gives the all-degree eta-quotient coefficient recursion; `Algebra/ReciprocalZeroHarmonics/PrimeChords.lean` has completely additive `primeChord`; `Bridges/LFunctions/GL2SpectralDecomposition.lean` has kernel-checked finite mixing bounds, but its headline conjecture defs are placeholders.)*

## 3. Eight concrete research hypotheses/projects

1. **Rational-scale primitive PGL height zeta.** Combine `heightZeta_rational_general`/`heightZeta_unbounded_general`, `summable_weight_height_iff`, and `vertexVolume_general_rank` (paths `Algebra/PGLQuotient/{HeightZetaGeneral,HeightThreshold,VertexVolumeGeneral}.lean`) with our Round 11–15 primitive scaling `Z_prim = Z_all/ζ(ds)`. **Expected theorem/experiment:** prove `Z_{PGL,d}^prim(s)=Z_{PGL,d}(s)/ζ(ds)` has poles at `ρ/d` with residues `Z_{PGL,d}(ρ/d)/(dζ'(ρ))` when the rational expression is nonvanishing, and test `d=2,3,4,q=2,3` numerically against `P(X)` counts; compare the exact vertex volume/d=... normalization with our `B_2` area constants. **Novelty:** Round 10/11 only noted `heightZeta` as a real-variable model; no `Z_prim` or scaled-pole computation exists in `~/newmath`.

2. **Sharp cusp tail and Selberg/Maass divisor calibration.** Use `cuspTail_asymptotic` and `heightZeta_rational_general` (`Algebra/PGLQuotient/`) together with `ReciprocalZeroHarmonics/WindowDichotomy.lean` and `Core.criticalZero_pair_inv`, and our Round 15/19 `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]` roots `1/(2d)±ir_j/d` including the near-degenerate `j=34,35` pair. **Expected:** prove a finite-model theorem: rational height-zeta pole at `s=d` and cusp tail `Θ(T^{-d})` force the same residue sign/positivity as the window harmonic sum; test numerically whether the tail constant matches the leading rational-function residue in ranks 2–4 and whether the Maass divisor `r_j/d` pair resolves the observed `Δr=0.0064` gap. **Novelty:** Catalog PGL is real finite-field combinatorics; our Maass/Selberg work is analytic; no cross-link in prior rounds.

3. **Vieta/rational finite certificates for explicit zero-sums.** Combine `harmonicSum_eq_neg_deriv_div`, `harmonicSum_roots_rat`, `harmonicSum_pairedOrdinates`, `summable_renormalized_of_rvm`, `tail_bound_of_separated`, and `windowSum_pairedOrdinates_eq_zero_iff` (paths `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy}.lean`) with our Round 19 60-zero data and `Z_Δ(0)=-3/8`. **Expected theorem/experiment:** for any rational truncation polynomial whose roots approximate the zero multiset, `-P'(0)/P(0)` is a rational chord; compare it to `Σ 1/(ρ/4)` with the triangular correction, and prove the paired tail `≤1/(a²N)` under a linear zero-separation hypothesis; use the window iff to certify a zero inside every interval where the harmonic sum is nonzero. **Novelty:** Round 9/12 suggested reuse but never formalized; Catalog explicitly lacks quarter-scaled `ρ/4` and triangular `Z_Δ(0)` results.

4. **Artin transport + capitulation for recovered class-group L-series.** Use `HilbertClassFieldLanglands.classToGalois/unramifiedGL1Correspondence`, `HilbertClassFieldDescent.character_descent/existsUnique_intermediateField/classFieldGL1Correspondence`, `ClassFieldTransfer.coe_transfer_artinImage/transfer_artinImage_top_eq_one`, `Pythagorean/HilbertClassField.IsHilbertClassField`, and `CyclotomicFrobenius.artinMap/isArithFrobAt_iff_map_eq`, together with the Round-19 blueprint `ArtinTransport` and our recovered `L_K(s,χ)` for `D=-20,-23,-47,-120`. **Expected:** prove in Lean that the recovered formal Dirichlet series transport along `e : Gal(H/K) ≃* Cl(O_K)` to Artin L-series of one-dimensional characters, and that `c^{[L:K]}` lies in `artinImage e L`; instantiate the cyclotomic Artin map for `K=Q(ζ_13)^C3` (`Bridges/CyclicCubicConductor13.lean`) and test the conductor/degree dictionary against `P_K`. **Novelty:** Round 17/19 only proposed an interface and cited files; `ClassFieldTransfer` and `CyclotomicFrobenius` have zero mentions in `~/newmath`.

5. **Solomon/Hall local moments of class-group inverse L-data.** Combine `SolomonZeta/AbelianPGroup.autCard_mul_quotIsoCount_pGroup`, `JordanTotient.totient_mul_quotIsoCount_zmod_eq_jordan`, `SolomonZeta/Examples.weighted_count_zmod_two_primes`, and `SolomonZetaFreenessCriterion.nonempty_linearEquiv_free_iff_mobiusWeight_eq_padic` with our Round 16–19 class-group convolution/inversion and Round 18 finite abelian Fourier inversion. **Expected theorem/experiment:** express the `p`-primary local coefficients of the class-group-character product and the inverse `P_0` as Hall/Jordan polynomials, and test against exact class-group ideal counts for `D=-20,-23,-47,-120` and genus-2 `F3` curves; derive a Cohen–Lenstra moment identity from the nilpotent Nakayama/Möbius-weight theorem. **Novelty:** Solomon files appeared only in Round 10/11 audits; no newmath theorem uses them.

6. **Symmetric-power Euler factors and CM angle-twist local checks.** Use `LanglandsSymmetricPower.gelbart_jacquet/rankin_selberg_sym_two/symcube_transfer/symL_two_coeff_norm_le`, `LanglandsTensorTransfer.symL_two_coeff_norm_le`, `LanglandsGeneralClebschGordan.prod_grid_eq`, and `Bridges/PosetTheory/HeckeEigenvalueRecursion.cassini_hecke/heckeSeq_addition` (plus `Bridges/LanglandsSymmetricSquareFunctoriality` as a Mathlib-only import). **Expected:** identify the exact local `Sym²/Sym³` and Rankin–Selberg pieces of our Round 13/14 `η(3z)^8`, weight-4 CM and level-32 tower coefficients; prove Euler-factor identities at split/inert primes and Ramanujan bounds; compare `Sym²` coefficients with our `S_χ` moment formulas. **Novelty:** Round 13/14 used CM newforms but no Catalog Langlands symmetric-power formalization; `LanglandsGeneralClebschGordan` has no `~/newmath` mention.

7. **Graph/tropical Jacobian as finite model for function-field Jacobians.** Combine `MetrizedJacobian.periodMatrix_posDef/periodMatrix_energy_lower_bound/uniform_length_period_equals_cycle_gram`, `GraphRiemannRoch.canonical_divisor_degree/negative_degree_not_equiv_effective`, and `Pythagorean/BrillNoether/Jacobian.exists_reps/card_le_prod_degree` with our Round 14–16 function-field primitive-height reconstruction and genus-2 `F3` curve `y²=x⁵+2x⁴+2x³+x²+2`. **Expected experiment/theorem:** compare the reduced-divisor bound `#Jac(Γ)≤∏deg(v)` and degree-zero class group with the exact curve class-group convolution; prove a finite compatibility theorem for reduced divisors under specialization and test the genus-2 curve’s Jacobian size `P_C(1)=h` against graph critical-group data. **Novelty:** all three Catalog modules are untouched by `newmath`; Round 16 function-field work did not use graph/tropical Jacobian theory.

8. **Eta-quotient Newton recursion and modular-form recognition for theta/angle series.** Use `MoonshineNewtonRecursion.newton_recursion`/`sigmaFrame` (path `NumberTheory/MoonshineNewtonRecursion.lean`; Mathlib+relative) together with `Bridges/PosetTheory/MockThetaFRecurrence.no_integer_sequence_satisfies_claim` as a cautionary non-holonomic contrast, and our Round 14–15 theta-lattice/eta identities (`E8/A2/D4`, `η(3z)^8`, `η(4z)^6`). **Expected theorem/experiment:** recursively generate coefficients of candidate eta quotients for the level-3/4/32 CM forms and theta-lattice series from frame-shape divisors, compare to our exact theta tables to identify which primitive series are eta quotients; test whether the `E8` theta `1+240∑σ_3(n)q^n` and `A2` theta share a common eta/frame-shape description, and state the mock-theta non-holonomy obstruction precisely. **Novelty:** Round 10 warned that Moonshine/eta files were truncated; this all-degree recursion was never applied to our theta/CM tables.

## 4. Formalization hooks / adaptation notes

- **Directly importable with only Mathlib (easiest standalone copies):** `Algebra/WittenZetaLeadingResidue.lean` (already in `catalog-additions`—do not duplicate); the 11 `Algebra/PGLQuotient/*.lean` files (relative imports, self-contained); `Bridges/GraphZetaPrimeCycle.lean`; `Bridges/PosetTheory/HeckeEigenvalueRecursion.lean`; `Bridges/LanglandsSymmetricSquareFunctoriality.lean`; `Bridges/MetrizedJacobian.lean`; `Bridges/LFunctions/GraphRiemannRoch.lean`; `Pythagorean/NumberTheory/HilbertClassField.lean`; `Pythagorean/NumberTheory/CyclotomicFrobenius.lean`. `Algebra/ReciprocalZeroHarmonics/{Core,Convergence,WindowDichotomy}.lean` need only Core; `Rationality` needs `Novelty/IharaZeta`; `GraphOperations` needs `MachineLearning/LFunctions/IharaZetaDefs`.
- **Adaptable with small import rewrites:** `Algebra/HilbertClassFieldLanglands.lean` (imports `Novelty.HilbertClassFieldReciprocity`, `Algebra/IdealClassGroupBridge`; both present); `Algebra/HilbertClassFieldIntermediate.lean`/`Descent.lean` need one stale prefix fixed (`NumberTheory.HilbertClassFieldLanglands` → `Algebra...`); `Pythagorean/BrillNoether/Jacobian.lean` needs companion `BrillNoether/{Divisors,Reduced,ReducedUnique}.lean`; `NumberTheory/MoonshineNewtonRecursion.lean` needs relative `MoonshineHeadTable`/`MoonshineSecondHead` copied.
- **Too broken as-is without porting:** all `NumberTheory/*` files importing `Catalog.*` (`SpectralZeta`, `SolomonZeta/*`, `HilbertClassField*`, `Langlands*`, `MoonshineNewtonRecursion` depending on path) fail in the current Catalog lakefile; Round 11 explicitly confirmed `unknown module prefix 'Catalog'`. Their mathematical statements are still usable by copying/renaming imports. `NumberTheory/Zeta`, `OrientedZeta`, `SpectralZeta` were already restated partially in `~/newmath/lean/berggren-zeta/BerggrenZeta/OrientedArea.lean`; avoid duplicate definitions in the same namespace.
- **Duplicate/conflict cautions:** `Algebra/HilbertClassField*` and `NumberTheory/HilbertClassField*` define the same namespaces/theorems under different paths; copy only one. `Algebra/WittenZetaLeadingResidue.lean` and `Algebra/BerggrenPellComplete.lean` are byte-identical to the `catalog-additions` copies (verified by `diff`), so new work should extend `catalog-additions` rather than duplicate. `Algebra/BerggrenPellComplete` uses 32 `native_decide`; if a downstream theorem depends on its checks, `#print axioms` will expose `Lean.ofReduceBool`/trust-compiler dependence—replace with `decide`/explicit proofs if standard axioms are required. `SublevelZeroEqDivisors` has 18 near-identical copies across dirs; ignore.

## 5. Honest caveats

- **Generated layer.** 241 files are auto-generated; many statements are tautologies or finite `rfl`/`norm_num` checks (`Bridges/PosetTheory/E8LatticeSurgery`, parts of `Algebra/BerggrenPellComplete`, `SublevelZeroEqDivisors`). Do not treat their filenames or headers as verified mathematical theorems; only kernel declarations matter.
- **Status semantics.** "0 sorry/admit/axiom" was a comment-stripped source scan, not a kernel build. No definition of `~/lean` was compiled in Round 20 (read-only constraint); existing `.lake` has no NumberTheory/Pythagorean oleans, and all §2–§3 claims are source-level status, with the stale-import exceptions noted. `decide` proofs are standard kernel reductions; `native_decide` (85 files) is not.
- **Conditional Hilbert class field/Artin layer.** All `HilbertClassField*` files take the Artin reciprocity isomorphism `e` (or `IsHilbertClassField` datum) as an argument; they never prove existence for a general number field. `Pythagorean/HilbertClassField` proves only the trivial/PID cases (`IsHilbertClassField.self`, `ratIsHilbertClassField`, `ℚ`). Thus any use with `D=-20,-23,-47,-120` remains conditional on supplying a concrete `e`/Hilbert class field.
- **Analytic gaps.** `WittenZetaLeadingResidue` is algebraic/normalization only; `PGLQuotient` is real positive-moment height zeta with no complex continuation/zero theory; `SpectralZeta` is a formal Euler product and custom `OrientedRiemannHypothesis` equivalence, not a theorem about Mathlib `riemannZeta` beyond the strip; `GraphZetaPrimeCycle` handles a quadratic local factor, not an actual graph zeta function. Analytic-sounding Catalog headers should not be read as analytic theorems without checking the declarations.
- **Unproved/placeholder declarations in otherwise useful files.** `Bridges/LFunctions/GraphRiemannRoch.lean` states `RiemannRochHolds` and `CanonicalRankConjecture` as `def Prop`, not proved; `Bridges/LFunctions/GL2SpectralDecomposition.sharpAsymptoticGapConjecture` is literally `... → True`; avoid citing them as theorems/conjectures. `ReciprocalZeroHarmonics` does not model quarter-scaled zeros `ρ/4`, nontrivial zeros of `L(s,χ)`, or Perron; our Round 19 explicit zero-sum results remain the analytic source of truth.
- **No MZV/periods in scope.** Searches found no MZV, double-shuffle, or period-polynomial files in these four dirs; the nearest modular/period bridges are the Langlands local Euler factors and eta-quotient recursion above, which should be framed as local/formal support rather than a formalized period theory.
