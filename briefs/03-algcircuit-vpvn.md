# Research Brief 03 — Algebraic Circuits ↔ VP/VNP: bridging the local catalog to the formal-math `vp-vnp` project (and openai/math)

Date: 2026-12-29
Local catalog: `/home/raver1975/lean/Catalog` (Mathlib v4.28.0)
External repos (cloned locally):
- `/tmp/opencode/formal-math-vpvn` (shallow clone of https://github.com/anthropics/formal-math, project `vp-vnp/`, ~72,932 lines of Lean)
- `/tmp/opencode/openai-math` (blobless sparse clone of https://github.com/openai/math, `lean/` checked out) and `/tmp/opencode/openai-math-full/lean/` (full Lean dir, 473 ComparatorChallenges pairs)

---

## 1. Inventory

### 1.1 Core catalog file: `/home/raver1975/lean/Catalog/Algebra/AlgebraicCircuitComplexity.lean`

469 lines, namespace `AlgebraicCircuitComplexity`. This is the **only** file in the catalog (excluding `.lake/packages`) that mentions `AlgCircuit` (verified by `grep -rl 'AlgCircuit'`).

**Definitions (12):**

| Name | Kind | Statement sketch |
|---|---|---|
| `AlgCircuit (R : Type*) [CommSemiring R] (n : ℕ)` | inductive | `const : R → _`, `var : Fin n → _`, `add : _ → _ → _`, `mul : _ → _ → _` (tree, binary, semiring, `deriving Inhabited`) |
| `AlgCircuit.eval (C) (v : Fin n → R) : R` | def | structural evaluation |
| `AlgCircuit.depth` | def | `0` for leaves, `1 + max` for gates |
| `AlgCircuit.size` | def | **all gates counted, leaves included** (`const/var ↦ 1`, `add/mul ↦ 1 + s₁ + s₂`) |
| `AlgCircuit.degreeBound` | def | syntactic: `const ↦ 0`, `var ↦ 1`, `add ↦ max`, `mul ↦ sum` |
| `AlgCircuit.mulGates`, `AlgCircuit.addGates` | def | gate-type counters |
| `AlgCircuit.toMvPolynomial (C) : MvPolynomial (Fin n) R` | noncomputable def | canonical homomorphism circuits → polynomial ring |
| `AlgCircuit.isZeroFunction (C) : Prop` | def | `∀ v : Fin n → R, C.eval v = 0` (semantic) |
| `CircuitComplexityBound (R) [CommSemiring R] (n)` | structure | `sizeBound : ℕ`, `degreeBnd : ℕ`, `depthBound : ℕ` |
| `AlgCircuit.satisfiesBound (C) (b)` | def | conjunction of the three bounds |
| `AlgCircuit.substitute (C) (subs : Fin n → AlgCircuit R n) : AlgCircuit R n` | def | circuit composition (variables replaced by circuits) |

**Theorems (31):**

- Soundness: `eval_eq_mvpolynomial_eval`, `circuits_with_same_poly_agree`
- Structural: `AlgCircuit.size_pos`, `size_ge_depth_succ` (`depth + 1 ≤ size`), `degreeBound_le_two_pow_depth` (`degreeBound ≤ 2^depth`), `mulGates_le_size`, `addGates_le_size`, `addGates_plus_mulGates_le_size`
- Simp lemmas: `eval_const`, `eval_var`, `eval_add`, `eval_mul`, `depth_add`, `depth_mul`, `depth_const`, `depth_var`, `degreeBound_const`, `degreeBound_var`, `degreeBound_add_eq`, `degreeBound_mul_eq`
- PIT / zero-ideal: `zero_poly_implies_zero_function` (algebraic → semantic), `const_zero_is_zero_function`, `add_zero_functions_is_zero`, `mul_zero_function_left`, `mul_zero_function_right` — **the "zero-function circuits form an ideal" package**
- Bounds: `bounded_circuit_degree_bound`, `bounded_circuit_depth_size`
- Composition: `substitute_var_id`, `eval_substitute`
- Depth lower bound: `degreeBound_depth_zero`, `depth_lower_bound_from_degree`

### 1.2 Related catalog files (explored)

- `/home/raver1975/lean/Catalog/Computation/BranchingPrograms.lean` (393 lines) — **tropical** branching programs: `TropicalBP`, `TropicalBP.Path`, `ObstructionCertificate`, `bounded_width_bp_tropical_lower_bound`, `tropical_comm_direct_sum_lb`, `width_depth_tradeoff`, `gct_obstruction_to_tropical_lb`. Different model (min-plus, Boolean paths), no transfer to VP/VNP.
- `/home/raver1975/lean/Catalog/Speculative/ComplexityLowerBounds/ComplexityLowerBounds.lean` (54 lines, auto-generated, 13 decls) — trivial arithmetic (`brute_force_bound`, `lenses_dont_break_rsa`, …). Not a real circuit lower bound.
- `/home/raver1975/lean/Catalog/Computation/TropicalCircuitLowerBounds/Defs.lean` — `IsLayered`, `IsPath`, `pathCost`, `permCost`, `minPlusPerm` (min-plus permanent). Tropical analogue only.
- `/home/raver1975/lean/Catalog/Computation/TropicalAlgebra/Circuits.lean` — `andGateConfig`, `tropical_and_gate`, `tropical_gates_complete`, etc. (tropical realisation of Boolean gates). Unrelated.
- `/home/raver1975/lean/Catalog/Logic/BasicMonotoneCircuit/Basic.lean` — `MCircuit ι`, `eval`, `size`, `depth`, `vars`, `card_vars_le_size`. Boolean monotone circuits; analogous *shape* (size/depth/vars) but Boolean semantics.
- Novelty/ and Bridges/ searches for `exterior`, `restriction`, circuit closure: **no exterior-algebra or restriction-closure material relevant to algebraic complexity** (`Bridges/ClosureCircuitDuality.lean`, `HopfCircuitRenormalization.lean` etc. are unrelated fixed-point/Hopf constructions). `grep -ril 'AlgCircuit|algebraic circuit|straight-line|Valiant'` matches are false positives (e.g. "Valiant" nowhere meaningful outside the core file).

**Conclusion:** the catalog has exactly one algebraic-circuit file; everything else in the neighborhood is tropical/Boolean or noise.

### 1.3 formal-math `vp-vnp` project (`/tmp/opencode/formal-math-vpvn/vp-vnp/`)

Statement layer (`Statement.lean`, 98 lines, imports Mathlib only):
`Statement.Computes`, `Statement.perm`, `Statement.hc`, `Statement.Beyond`, `Statement.MainTheorem`, `Statement.Approximates`, `Statement.MainTheoremApprox`, `Statement.Family`, `Statement.VP`, `Statement.VPBar`, `Statement.VNP`, `Statement.Separation`, `Statement.SeparationClosure`.

Challenge/Solution layer:
- `Challenge.lean`: `Solution.mainTheorem`, `Solution.mainTheoremApprox`, `Solution.separation`, `Solution.separationClosure`, `Solution.permanent_over_real` — all `sorry`, stated for the Comparator tool.
- `Solution.lean`: same five **proved**, delegating to the paper namespace (`Paper.thm_allfields`, `Paper.thm_approx`, `Paper.cor_allclasses`, `Paper.thm_main`) via `toNc`/`ofNc` bridges between `Statement.Family` and `Nc.Family`.
- `comparator.json`: `theorem_names` = the five `Solution.*` above; `permitted_axioms` = `propext`, `Quot.sound`, `Classical.choice`; `"enable_nanoda": true`.

Proof core (72,932 lines total; the relevant ones):
- `Nc/LowDegree.lean`: `Nc.IsStep`, `Nc.Computes` (list/DAG formulation), `Nc.line`.
- `Nc/Final/CClasses.lean`: `Nc.Family`, `Nc.VP`, `Nc.bits`, `Nc.VNP`, closure lemmas `Nc.Computes.mono`, `Nc.Computes.map`, `Nc.Computes.rename`, `Nc.Computes.join`, plus `Nc.CSize` with `.mono .var .const .add .mul .sum .prod`.
- `Paper/Ryser.lean`: `Paper.perm_mem_VNP` (permanent ∈ VNP via Ryser). `Paper/Fields.lean`: `Paper.hc_mem_VNP`, `Paper.thm_allfields`, `Paper.cor_allclasses` (`VP F ⊂ VNP F`). `Paper/Rate.lean`: `Paper.thm_main`, `Paper.vp_subset_vnp`, `Paper.cor_classes` (ℝ case), `Paper.exists_beyond_poly`.
- `Paper/Approximate.lean`: `Paper.def_approx`, `Paper.VPBar`, `Paper.thm_approx` (approximating-circuit version, Laurent-series `ε`-expansion).
- `Paper/Circuit.lean`: `Paper.lem_circuit_universal`, `Paper.lem_circuit_program`, `Paper.lem_circuit`, `Paper.lem_circuit_perm` — the "small circuits are accelerators" spine; uses affine projections (`Nc.IsAffine`), `aeval` composition (`comp_aeval`), homogeneous-component truncation (`MvPolynomial.homogeneousComponent`).
- `paper.pdf` (5,233 lines of extracted text): Appendix Q / Table 3 maps numbered statements to Lean names; the proof uses **tensor restriction/cover pseudometrics** (Strassen-style), not Valiant's projection/composition closure of VP.

### 1.4 openai/math (`/tmp/opencode/openai-math/lean/`, 473 ComparatorChallenges pairs)

Directly relevant:
- `OAI/Computability/VPVNP/Circuits.lean`: `BinOp` (`add|sub|mul`), `Ref`, `Program`, `Circuit`, `Circuit.eval`, `Circuit.polynomial`, `Projection`, `Circuit.subst`, `Circuit.mapConstants`, `Projection.hom`, `Circuit.eval_subst`, `Circuit.project_polynomial`, `Circuit.map_polynomial`.
- `OAI/Computability/VPVNP/CircuitSize.lean`: `circuitSize`, `circuitSize_spec`, `circuitSize_le_of_circuit`, `circuitSize_binOp_le`, **`circuitSize_projection_le`**, **`circuitSize_map_le`**, `circuitSize_descent_le`.
- `OAI/Computability/VPVNP/Classes.lean`: `PolynomiallyBounded`, `Family`, `PFamily`, `IsVP`, `IsVNP`, `witnessValue`, `PProjects`, `VNPComplete`.
- `OAI/Computability/VPVNP/ClassSeparation.lean`: `Standalone.vp_ne_vnp` — **proved in-repo**, delegating to `VPVNP.vp_ne_vnp` (`Separation.lean`).
- `OAI/Computability/VPVNP/Valiant/ProjectModel.lean`: `Valiant.Project.Computes`, `IsVP`, `IsVNP`, `permanent`; `Valiant/Project.lean`: `isVP_iff`, `isVNP_iff`, `permanent_complete`.
- `OAI/Hierarchy/Classes.lean`: `Hierarchy.VF`, `VBP`, `VP`, `VNP`; `ComparatorChallenges/ArithmeticHierarchy.lean`: `OAI.Hierarchy.Valiant.strict_inclusions` (`VF ⊂ VBP ⊂ VP ⊂ VNP`, `sorry` in challenge; solution `OAI/Hierarchy/Strict.lean`).
- `ComparatorChallenges/VPVNP.lean` + `.json`: the challenge (see §7).

---

## 2. Alignment analysis — three-way model comparison

Three independent formalizations of Valiant-style circuits now exist:

| Aspect | **Catalog `AlgCircuit R n`** (`Algebra/AlgebraicCircuitComplexity.lean`) | **formal-math `Statement.Computes`** (`vp-vnp/Statement.lean`) | **openai/math `Valiant.Project.Computes`** (`lean/ComparatorChallenges/VPVNP.lean`, `Valiant/ProjectModel.lean`) |
|---|---|---|---|
| Representation | inductive **tree** (formula), no sharing | `∃ l : ℕ → MvPolynomial V R` — a **DAG/table**: gate `k` may reuse any `i, j < k` (incl. `i = j`) | `∃ v : Fin s → MvPolynomial σ F` — gate table, output ∈ `available s`, operands ∈ `available i` (reuse of earlier gates) |
| Gate basis | `const`, `var`, binary `+`, binary `×` | `X v`, `C a`, `l i + l j`, `l i * l j` | `a + b`, `a − b`, `a * b` where `a, b` ∈ {variable, scalar, earlier gate} |
| Scalars/variables | **counted as gates** (size 1 each) | **counted as gates** (every `k < s` must be a step; `s` bounds list length incl. leaves) | **free** — `s` counts only binary operations |
| Ring generality | `CommSemiring` | `CommSemiring` (Field for `Approximates`/classes) | `Field` (subtraction requires inverses; instances `[CommRing]` in `Circuits.lean`) |
| Output | the whole circuit | `∃ k < s, l k = f` | designated `output : Ref R σ n` |
| Depth measure | `AlgCircuit.depth` ✓ | none (unused in proof) | none (unused) |
| Degree measure | syntactic `degreeBound` (≤ 2^depth) | none syntactic; uses `MvPolynomial.totalDegree` directly | none syntactic; cslib-proven `totalDegree ≤ 2^size` elsewhere |
| Approximation | none | `Approximates` over `LaurentSeries F` (coefficients of `ε^i`, `i ≤ 0`, ε⁰-part = f) | none here (border complexity lives in `OAI/Hierarchy/*`, `DegreeBorder.lean` etc.) |
| Semantics | `eval : (Fin n → R) → R` + `toMvPolynomial` | formal polynomial only | formal polynomial only (`Circuit.polynomial`) |

### 2.1 Transfer table

| Catalog result | → formal-math `Statement.Computes` | → openai `Valiant.Project.Computes` |
|---|---|---|
| `eval_eq_mvpolynomial_eval` | **Verbatim-adjacent**: their model has no `eval`; becomes the *definition* of `Circuit.polynomial`/`Computes` denotation. Restate as `Computes (C.toMvPolynomial) …` (bridge lemma B1, §3). | Same; needs the flattening lemma (B1′) with `s = C.addGates + C.mulGates` (leaves free). |
| `size ≥ depth + 1` (`size_ge_depth_succ`) | **Transfers after restatement**: their `s` counts leaves too, so `depth + 1 ≤ s` holds for any DAG version provable by the same induction over the gate list. | **Conflicts**: free-leaf convention gives only `depth ≤ s` (each level needs a binary gate); `depth + 1 ≤ s` is *false* at `depth = 0, s = 0` (output is a variable). Must weaken to `depth ≤ s`. |
| `degreeBound ≤ 2^depth` (`degreeBound_le_two_pow_depth`) | **Needs restatement** as an induction over their gate table: `∀ k < s, (l k).totalDegree ≤ 2 ^ (depth of gate k)`. Strictly stronger than the only comparable result in the other repos: cslib's `Cslib.Circuits.Circuit.totalDegree_polynomial_le_two_pow` (degree ≤ 2^size) and openai's size-based bounds. | Same restatement; note `2^depth ≤ 2^size` recovers the known `2^size` bound as a corollary — a genuine strengthening available in *both* DAG models. |
| Zero-ideal package (`add_zero_functions_is_zero`, `mul_zero_function_left/right`) | **Nontrivial only at the size-accounting level.** In `Statement.Computes` there is no `eval`, so "zero function" must become "denotes the zero polynomial"; closure under `+`/`×` then follows from `Computes.join` (`Nc.Computes.join : Computes p s → Computes q t → r = p+q ∨ p*q → Computes r (s+t+1)`) — the *ideal* structure is free, the *size bookkeeping* is the content. | Identical situation; `circuitSize_binOp_le` already packages it. The semantic version (`isZeroFunction`) is not even definable without picking an eval; over infinite domains it coincides with formal zero by `Cslib.Circuits.Circuit.polynomial_eq_zero_iff_forall_eval_eq_zero`. |
| `zero_poly_implies_zero_function` | Direction `→` verbatim; the **converse is missing in the catalog** and is exactly cslib's lemma over infinite integral domains. | Same. |
| `AlgCircuit.substitute` + `eval_substitute` (composition) | **No direct counterpart** — their model has no circuit-in-circuit constructor; composition appears only at polynomial level (`comp_aeval`, `MvPolynomial.aeval` in `Paper/Circuit.lean`). Catalog's substitute + a new size bound (B3) would fill a real gap. | Counterpart: `Circuit.subst`/`Circuit.eval_subst`/`Circuit.project_polynomial` — but that is **projection** (variable ↦ variable/scalar), not general composition. `circuitSize_projection_le` is the closure property; general composition still absent. |
| `mulGates/addGates ≤ size`, `CircuitComplexityBound` | Transfer verbatim (same leaf-counting convention). | Off by the number of leaves; restate against `circuitSize`. |
| `depth_lower_bound_from_degree` | Transfers after B1-style restatement (a DAG depth lower bound from degree). | Same, with weakened `depth ≤ size`. |
| **Not present in catalog**: `Computes.mono/map/rename/join`, `CSize.*` | — (these are what a port must add; catalog has add/mul *constructors* with exactly `1 + s₁ + s₂` size, so `join` is nearly free). | present as `circuitSize_*_le`. |

### 2.2 Does gate reuse (DAG) invalidate catalog structural bounds?

**No.** All three structural facts survive with the same proofs by induction, changing the induction object:
- `depth ≤ size` / `depth + 1 ≤ size`: longest path in a DAG of `s` gates has length ≤ `s` (leaf-counting) — induction over the topological order, or first inline the DAG into a tree (inlining preserves `depth` and `degreeBound`, only inflates `size`).
- `degreeBound ≤ 2^depth`: inlining preserves both sides; alternatively direct induction on gate index.
- The zero-ideal lemmas are semantic (`eval`) and therefore *insensitive* to sharing entirely.
The only genuine casualty is the **converse direction of size transfer**: a DAG of size `s` inlines into a tree of size up to ~`2^s`, so *tree-model lower bounds do not imply DAG-model lower bounds*. The useful direction is safe: **catalog upper bounds (tree → DAG) and vp-vnp lower bounds (DAG-hard ⇒ tree-hard) both go the right way.**

---

## 3. Highest-value bridge lemmas (revised for the three-way comparison)

Ranked by whether they feed the VP≠VNP development:

1. **B1 — model translation (tree → DAG), primary target formal-math `Statement.Computes`:**
   `Computes_of_algCircuit : Statement.Computes C.toMvPolynomial C.size`.
   This is the keystone: every catalog invariant becomes usable inside `Statement.VP`/`VNP` membership arguments, and any lower bound stated for `Statement.Computes` immediately implies the corresponding `AlgCircuit`-form lower bound (contrapositive of B1). Secondary variant B1′ for the openai model: `Valiant.Project.Computes (C.addGates + C.mulGates) C.toMvPolynomial` (leaves free, no subtraction needed).

2. **B2 — degree bridge (feeds `PFamily` and the LowDeg/truncation steps):**
   `totalDegree_le_degreeBound : C.toMvPolynomial.totalDegree ≤ C.degreeBound`,
   hence `C.toMvPolynomial.totalDegree ≤ 2 ^ C.depth`. Both external `VP` definitions require a `totalDegree` bound (`Statement.VP`: `(f.poly n).totalDegree ≤ n ^ a + a`; openai `PFamily`: `PolynomiallyBounded` on `totalDegree`). The catalog currently proves a bound on its *syntactic* `degreeBound` but never connects it to `MvPolynomial.totalDegree` — this one-line induction is the missing link and also yields the stronger depth-indexed version of cslib's `totalDegree_polynomial_le_two_pow`.

3. **B3 — composition/projection closure with size accounting (feeds `lem_circuit_universal`-style arguments):**
   `size_substitute_le : (C.substitute subs).size ≤ C.size * max 1 (max over i of (subs i).size)` (exact bound by induction), plus a projection/relabel variant `AlgCircuit.relabel : (Fin n → Fin m) → AlgCircuit R n → AlgCircuit R m` with `size`/`depth` preservation. Together these reproduce openai's `circuitSize_projection_le` and give *general composition*, which neither external repo has at circuit level.

4. **B4 — zero-ideal ↔ kernel of the circuit-to-polynomial map (the novelty item):**
   `isZeroFunction_iff_eq_zero [Infinite R] [IsDomain R] : C.isZeroFunction ↔ C.toMvPolynomial = 0`
   (the `→` direction is the catalog's `zero_poly_implies_zero_function`; the converse is missing). With B1 this identifies the catalog's ideal with the kernel ideal of `Computes → MvPolynomial`, i.e. the standard kernel of the free-algebra/SLP-to-polynomial map — the object PIT is about.

**Does the vp-vnp proof use closure properties the catalog already has?** Partially:
- It *does* use add/mul closure with size accounting (`Nc.Computes.join`, `Nc.CSize.add/mul/sum/prod`) — the catalog's `add`/`mul` constructors have the *same* `1 + s₁ + s₂` size recursion, so these port almost mechanically via B1.
- It *does* use projection/composition at polynomial level (`Paper.lem_circuit_universal` runs `aeval Mat (G m)` and `comp_aeval`; `Nc.IsAffine`) — catalog's `substitute`/`eval_substitute` + B3 is the circuit-level analogue.
- It uses ring-hom/renaming transports (`Nc.Computes.map`, `Nc.Computes.rename`, `Paper.Transfer.lem_transfer`, `Int.castRingHom` base change) — the catalog has **no** analogs; a `AlgCircuit.map : (R →+* S) → AlgCircuit R n → AlgCircuit S n` is trivial to add and closes this gap.
- It does **not** use depth, degree-depth tradeoffs, or the zero-ideal. The lower bound is size-only; degree enters only as `totalDegree ≤ n^{O(1)}` hypotheses (B2) and the homogeneous-component truncation. So the catalog's *distinctive* results (depth bounds, zero-ideal) are **not needed for VP≠VNP itself** — they are value-added lemmas for the surrounding PIT/border/depth-complexity story, and B1–B3 are what the separation actually needs.

---

## 4. Novelty check (websearch)

1. **State of formalized algebraic complexity — VP/VNP is now formalized at least three times (all 2026, all AI-written):**
   - **anthropics/formal-math `vp-vnp`** (this brief's external repo): full `VP ≠ VNP` + approximating-circuit `SeparationClosure`, `mainTheorem` over every field, 72.9k lines, Comparator-verified with nanoda.
   - **openai/math `OAI/Computability/VPVNP`**: independent `vp_ne_vnp` (`ClassSeparation.lean`, proved; challenge `ComparatorChallenges/VPVNP.lean` has `sorry`, `"enable_nanoda": false`), plus `OAI.Hierarchy.Valiant.strict_inclusions` (`VF ⊂ VBP ⊂ VP ⊂ VNP`, challenge with `sorry`). Preprints `VP-and-VNP-are-different` (2026-11-23), `Paths-trees-and-grids-separate-Valiants-hierarchy` (2026-11-24, witness = grid state sum, `n^{Ω((log n)^{1/12})}`), and `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent` (2026-11-24, claims `exp(c (log N)²/(log log N)²)` — a **stronger** exponent than Anthropic's `m^{c (log m)^{1/3}}`, and independent concurrent work on the *same two witness polynomials*, HC + permanent outside char 2).
   - **cslib-community/cslib-frontier** (candidate upstream Mathlib): `CslibFrontier/Computability/Circuit/Arithmetic/{VP,VNP,VBP,Formula,PIT,IntPIT,Separation/AllFields}`, with `valiant_inclusions`, `valiant_hierarchy_with_VP_ssubset_VNP`, `VP_ssubset_VNP`; PIT/IntPIT in `coRP` (PR #16776, 2026-12-14) including `Cslib.Circuits.Circuit.totalDegree_polynomial_le_two_pow` (degree ≤ 2^size over any commutative semiring — the size-based cousin of the catalog's depth-based bound).
   - **facebookresearch/atlas-lean** still lists Valiant's conjecture as an *open roadmap item* (`graph/roadmap/TheoryOfComputation/algebraic-complexity/valiant-s-vp-versus-vnp-conjecture.md`) — useful for positioning.
   - A community tutorial comparing "the two AI proofs" exists (`az9713.github.io/openai-anthropic-vp-vnp-tutorial`).
   → **Consequence for us:** re-proving VP≠VNP has no novelty; *library-grade bridge infrastructure* (a fourth, shared interface with depth/degree/zero-ideal invariants) is the publishable/valuable piece, and it should target the strongest existing statements rather than duplicate them.

2. **"Zero-function circuits form an ideal" in the literature:** the semantic statement (zero functions closed under + and × over any semiring) is folklore-trivial; what is *not* standardly packaged is the circuit-level kernel ideal of the SLP-to-polynomial map together with size accounting. Closest formalized neighbors: cslib's `PIT`/`IntPIT` (set of circuits with zero formal output; `mem_PIT_iff_forall_eval_zero` over infinite domains) and `polynomial_eq_zero_iff_forall_eval_eq_zero` — i.e. cslib has the *converse implication* the catalog lacks, but neither repo states the ideal/closure structure over a circuit type. The ECCC literature on annihilator ideals of polynomial maps (e.g. "On Annihilators of Explicit Polynomial Maps", ECCC TR23-135) is the nearest conceptual literature, but it is about ideals of *maps*, not of circuits. **Assessment: mild novelty as a packaged lemma; real novelty only if combined with B1/B4 into a kernel-ideal interface used for PIT or border-complexity work.**

3. **Mathlib core:** grep confirms **no** arithmetic-circuit, straight-line-program, or Valiant-class material in `Catalog/.lake/packages/mathlib`. Nothing to collide with; also means no upstream home yet (cslib-frontier is the likely convergence point).

---

## 5. Design of the combined project

**Principle:** do not touch the 72.9k-line lower-bound proof. Build the *bridge layer* that makes the catalog's invariant library (depth, degree, size, zero-ideal, composition) usable from both external statement styles, in the Comparator format.

### 5.1 Target layout (new directory in the catalog, e.g. `/home/raver1975/lean/Catalog/Algebra/VPVNPLibrary/`)

- `BridgeStatement.lean` — imports `Statement` (vendored copy of `vp-vnp/Statement.lean` or a path dependency) + `AlgebraicCircuitComplexity`; contains B1, B2, B4, `Computes.mono/join` analogs, `AlgCircuit.map`, `AlgCircuit.relabel`.
- `BridgeOpenAI.lean` — B1′ + restatement of `size ≥ depth` (weakened), `circuitSize`-style accounting, targeting `Valiant.Project.Computes`.
- `Challenge.lean` / `Solution.lean` / `comparator.json` — Palomar format, mirroring `vp-vnp/comparator.json`.

### 5.2 `Challenge.lean` statements (in formal-math's style)

```lean
import Statement            -- vendored vp-vnp Statement.lean
import AlgebraicCircuitComplexity

namespace Solution
open Statement AlgebraicCircuitComplexity

/-- Catalog circuits land in their gate-table model at the same size. -/
theorem computes_of_algCircuit {R : Type*} [CommSemiring R] {n : ℕ}
    (C : AlgCircuit R n) : Computes C.toMvPolynomial C.size := by sorry

/-- Syntactic degree bound is a bound on the real degree. -/
theorem totalDegree_le_degreeBound {R : Type*} [CommSemiring R] {n : ℕ}
    (C : AlgCircuit R n) : C.toMvPolynomial.totalDegree ≤ C.degreeBound := by sorry

/-- Composition has a size bound (circuit-level composition closure). -/
theorem size_substitute_le {R : Type*} [CommSemiring R] {n : ℕ}
    (C : AlgCircuit R n) (subs : Fin n → AlgCircuit R n) :
    (C.substitute subs).size ≤
      C.size * max 1 ((Finset.univ.image fun i => (subs i).size).max' _) := by sorry

/-- Catalog families with polynomial bounds are in VP. -/
theorem vp_of_algCircuit_family {F : Type*} [CommSemiring F]
    (vars : ℕ → Type) [∀ n, Fintype (vars n)] (c : ∀ n, AlgCircuit F n)  -- shape to be refined
    : ... := by sorry

/-- Kernel ideal: over an infinite domain, semantic zero = formal zero. -/
theorem isZeroFunction_iff_eq_zero {R : Type*} [CommSemiring R] [Infinite R] [IsDomain R]
    {n : ℕ} (C : AlgCircuit R n) : C.isZeroFunction ↔ C.toMvPolynomial = 0 := by sorry
end Solution
```

`comparator.json` matches `vp-vnp/comparator.json` exactly: `challenge_module: "Challenge"`, `solution_module: "Solution"`, `theorem_names` = the bridge theorems, `permitted_axioms: ["propext","Quot.sound","Classical.choice"]`, `enable_nanoda: true` (bridge lemmas are elementary; nanoda should pass).

### 5.3 Porting plan (revised with the three-way comparison)

**Primary target remains formal-math's `Statement.Computes`, not the openai model.** Reasons:
- Same gate basis (`+`,`×` only, no subtraction) and same **leaf-counting size convention** as `AlgCircuit` → `size_ge_depth_succ`, `size ≥ depth+1`, `CircuitComplexityBound` all survive *verbatim* (in the openai model `size ≥ depth + 1` is literally false and every size statement needs an off-by-leaves rewrite).
- Same ring generality (`CommSemiring`) → no `Field`/subtraction instance friction.
- Its `Challenge.lean`/`comparator.json`/nanoda harness is the richer of the two (nanoda enabled), and its statements (`MainTheorem`, `Separation`, `SeparationClosure`) are the stronger package (approximating circuits included).
**Secondary (optional) target:** openai's `Valiant.Project.Computes` via B1′, worth doing only because their `ClassSeparation.lean` proof exists in-repo and a bridge would let one *reuse their proved `vp_ne_vnp`* rather than their sorry'd challenge — i.e. a catalog theorem `Statement.VP F ⊂ Statement.VNP F` could be cross-checked against `OAI.Computability.VPVNP.Standalone.vp_ne_vnp` through both B1 variants (a nice consistency lemma, cheap once B1/B1′ exist).
**Not targeted:** cslib-frontier (different `Cslib.Circuits` encoding; but steal the statement of `polynomial_eq_zero_iff_forall_eval_eq_zero` for B4).

### 5.4 Difficulty & risks

- **Difficulty:** bridge layer ≈ 500–1,000 lines, elementary inductions; **low**. Reusing the full VP≠VNP proof: **out of scope** (do not port 73k lines).
- **Risks:** (i) vendoring `Statement.lean` vs path dependency — vendoring risks drift, dependency risks Comparator import rules ("imports Mathlib alone" is a stated invariant of their Challenge); (ii) universe/instance mismatches (`Statement.Computes {R : Type u}` implicit vs catalog's `variable {R : Type*}`); (iii) `AlgCircuit` is a *tree* — never claim DAG size lower bounds from tree lemmas (§2.2); (iv) openai model's `−` gate means B1′ must *not* be used in reverse (their model is strictly more permissive on gates but strictly leaner on size — two opposing slack directions; keep conventions explicit in every lemma name).

---

## 6. Precise statements + next 3 lemmas

**Precise bridge statements (final forms):**

```lean
-- B1  (primary, formal-math model; CommSemiring, leaf-counted size)
theorem computes_of_algCircuit {R : Type*} [CommSemiring R] {n : ℕ} (C : AlgCircuit R n) :
    Statement.Computes C.toMvPolynomial C.size

-- B1′ (secondary, openai model; only binary ops counted)
theorem valiantProject_computes_of_algCircuit {R : Type*} [CommRing R] {n : ℕ}
    (C : AlgCircuit R n) :
    OAI.Computability.VPVNP.Valiant.Project.Computes
      (C.addGates + C.mulGates) C.toMvPolynomial   -- requires [Field] in their def: instantiate per-field

-- B2
theorem totalDegree_le_degreeBound {R : Type*} [CommSemiring R] {n : ℕ} (C : AlgCircuit R n) :
    C.toMvPolynomial.totalDegree ≤ C.degreeBound
-- corollary: C.toMvPolynomial.totalDegree ≤ 2 ^ C.depth   (combines degreeBound_le_two_pow_depth)

-- B3
theorem size_substitute_le {R : Type*} [CommSemiring R] {n : ℕ}
    (C : AlgCircuit R n) (subs : Fin n → AlgCircuit R n) :
    (C.substitute subs).size ≤ C.size * max 1 (univ.sup fun i => (subs i).size)

-- B4
theorem isZeroFunction_iff_eq_zero {R : Type*} [CommSemiring R] [Infinite R] [IsDomain R]
    {n : ℕ} (C : AlgCircuit R n) : C.isZeroFunction ↔ C.toMvPolynomial = 0
```

**Next 3 lemmas to prove (in order):**

1. **`totalDegree_le_degreeBound`** (B2) — four-case induction mirroring `degreeBound_le_two_pow_depth`, using `MvPolynomial.totalDegree_add_le`/`totalDegree_mul_le`/`totalDegree_C`/`totalDegree_X`. Independent of any external repo; immediate catalog win.
2. **`computes_of_algCircuit`** (B1) — structural induction producing the gate list: leaves → `Or.inl`/`Or.inr (Or.inl)` steps (free in their model? *no* — `Statement.Computes` requires every `k < s` be a step, so leaf gates occupy indices with `X v`/`C a` steps), `add`/`mul` → `Or.inr (Or.inr …)` with `i, j < k`; output index = last. Size bookkeeping by `Nat` induction; the tree's topological order is its own flattening.
3. **`isZeroFunction_iff_eq_zero`** (B4) — `→` is `MvPolynomial.funext`-style: if `∀ v, eval v p = 0` over `[Infinite R] [IsDomain R]`, conclude `p = 0` (check Mathlib for `MvPolynomial` vanishing lemma; fall back to `MvPolynomial.exists_eval_ne_zero`-style induction on the variable count); `←` is the catalog's `zero_poly_implies_zero_function`.

---

## 7. Cross-links to openai/math (VPVNP + permanent challenges)

### 7.1 The three-way comparison in one place

| | Catalog `AlgCircuit` | formal-math `Statement.Computes` | openai/math `Valiant.Project.Computes` |
|---|---|---|---|
| file | `Catalog/Algebra/AlgebraicCircuitComplexity.lean` | `vp-vnp/Statement.lean` | `lean/ComparatorChallenges/VPVNP.lean`, `lean/OAI/Computability/VPVNP/Valiant/ProjectModel.lean` |
| gates | tree, `+ ×` only | DAG table, `+ ×` only | gate table, `+ − ×` |
| leaves | counted | counted | **free** |
| ring | `CommSemiring` | `CommSemiring` | `Field` |
| reuse | no | yes (`i, j < k`) | yes (`available i`) |
| classes | none (only `CircuitComplexityBound`) | `VP`, `VPBar`, `VNP`, `Separation`, `SeparationClosure` | `IsVP`, `IsVNP`, `PProjects`, `VNPComplete` |
| status | foundations only | proved `Solution.*` (nanoda on) | proved `ClassSeparation.vp_ne_vnp` (challenge `sorry`, nanoda **off**) |

**Does the `Computes` formulation trivialize the catalog's zero-ideal?** Almost: with formal-polynomial semantics there is no "zero function" to distinguish, so `add_zero_functions_is_zero`/`mul_zero_function_*` become one-liners over `Computes.join` / `circuitSize_binOp_le` — *except* for the size accounting (`s + t + 1`), which is the only content, and except the semantic version, which requires an eval and the infinite-domain converse (B4). **Does gate reuse invalidate catalog structural bounds?** No (§2.2): depth and degree bounds survive DAG-ification (inline, or induct over topological order); only `size ≥ depth + 1` must be weakened to `depth ≤ size` in the *openai* free-leaf convention (formal-math keeps leaves, so it survives there unchanged), and tree lower bounds must never be exported as DAG lower bounds.

### 7.2 `PermanentCubic.lean` and `FourRowPermanent.lean`

- `lean/ComparatorChallenges/PermanentCubic.lean` (42 lines) + `.json` → solution `OAI.Algebra.Determinantal.Main`, theorem `OAI.PermanentBorder.permanent_cubic_lower_bounds` (challenge `sorry`, nanoda off): defines `permanentPolynomial`, `affineMatrixPolynomial`, `HasBorderDeterminant`, `HasExactDeterminant` over `ℂ`, and states a **cubic lower bound on the border determinantal complexity of the m×m permanent**: `m³ / (5529600 e) ≤ n` for `1408 ≤ m` (both exact and border/coefficientwise-limit versions). **Lower-bound result, but in the *determinant* model**, not the general arithmetic-circuit model — adjacent to vp-vnp (same witness polynomial, different resource measure; matches openai preprint 108). Relevant to our project only as a second consumer of a shared `MvPolynomial`-permanent definition (`Statement.perm` vs `permanentPolynomial` differ: `X (σ i, i)` vs `X (i, τ i)` — a trivial rename bridge if ever needed).
- `lean/ComparatorChallenges/FourRowPermanent.lean` (48 lines) + `.json` → solution `OAI.Combinatorics.Permanent.Main`, theorem `OAI.FourRow.robust_permanent`: a **probabilistic/combinatorial inequality** — there exist `4/3 < p₀ < 2`, `ε > 0` such that every `ν : Perm → ℝ` probability law on `S₄` within TV-distance `ε` of uniform, with uniform marginals, has `lpNorm p₀ (permanentExpectation ν f) < …` (exponent strictly below 2). **Not a circuit lower bound**; only "permanent-adjacent" in name. No bearing on the porting plan.

### 7.3 Comparator (Palomar) JSON format — what our port must match

All 473 challenge pairs use the same schema (verified on `VPVNP.json`, `PermanentCubic.json`, `FourRowPermanent.json`):

```json
{
  "challenge_module": "ComparatorChallenges.VPVNP",          // the sorry'd statement module
  "solution_module": "OAI.Computability.VPVNP.ClassSeparation", // the proved module
  "theorem_names": ["OAI.Computability.VPVNP.Standalone.vp_ne_vnp"],
  "definition_names": [],                                     // extra defs to compare, if any
  "permitted_axioms": ["propext", "Quot.sound", "Classical.choice"],
  "enable_nanoda": false                                      // formal-math's vp-vnp uses true
}
```

Conventions to copy: the challenge file imports **only Mathlib** (no solution imports); `theorem_names` are fully qualified; axioms are the standard three; nanoda is enabled when the proof is elementary enough (ours should be — §5.4). For our combined project the analogous config is `challenge_module: "Challenge"`, `solution_module: "Solution"`, with the B1–B4 names in `theorem_names` (formal-math's format is preferred since our primary target is their model; `enable_nanoda: true`).

### 7.4 Revised porting-plan verdict

**formal-math's `Statement.Computes` remains the primary target** — its size convention (leaves counted) and ring generality (`CommSemiring`) match `AlgCircuit` exactly, so `size_ge_depth_succ`, `degreeBound_le_two_pow_depth`, the whole `CircuitComplexityBound` package, and the zero-ideal lemmas port with *zero* restatement beyond B1. The openai/math model is a worthwhile **secondary** target for exactly two lemmas (B1′ and a `depth ≤ size` restatement) because it buys a cross-validation link to their independently *proved* `vp_ne_vnp` — but every catalog size statement must be rewritten for free leaves there, so it should not be the home of the library.
