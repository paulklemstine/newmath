# Algebraic circuits ↔ VP/VNP — bridge design and three-way model alignment

**Full brief:** `../briefs/03-algcircuit-vpvn.md` (308 lines: full 12-def + 31-theorem
inventory, per-lemma transfer table, three-way alignment, proofs sketches).

---

## 1. What the catalog has (`~/lean/Catalog/Algebra/AlgebraicCircuitComplexity.lean`)

- `AlgCircuit R n` — inductive straight-line program / algebraic circuit over a
  commutative semiring `R` with `n` input variables (Valiant 1979 model).
- Evaluation semantics (`eval`), agreement with `MvPolynomial` interpretation.
- Structural invariants: `depth`, `size`, `degree`; theorems:
  - degree of a circuit-computed polynomial `≤ 2^depth` (exponential degree–depth tradeoff);
  - `size ≥ depth + 1` (work ≥ span);
  - addition/multiplication preserve structural bounds;
  - **zero-function circuits form an ideal** (closure under add/mul).
- Related catalog files checked: `Computation/BranchingPrograms.lean`,
  `TropicalCircuitLowerBounds`, `BasicMonotoneCircuit` — **not transferable** (different
  models/no matching interface).

## 2. The three models in play

| | catalog `AlgCircuit` | `formal-math/vp-vnp` `Statement.Computes` | `openai/math` `Valiant.Project.Computes` |
|---|---|---|---|
| carrier | inductive circuit over `CommSemiring` | gate table + leaf/base cases (`Nc.Computes`, join etc.) | gate table `v : Fin s → MvPolynomial σ F` |
| scalars | semiring | semiring/commutative | field, with `a − b` gate |
| leaves/variables | labelled inputs | counted as size leaves | **free** (variables and scalars free) |
| reuse | tree syntax (DAG→tree inlining preserves depth & degree) | DAG allowed (`Nc.Computes.join`, `CSize.*`) | reuse of earlier gates allowed |
| size measure | `size : ℕ` | leaf-counted size | number of gates `s`, leaves free |
| `size ≥ depth+1`? | yes | ports **verbatim** | **literally false** (free leaves) |

**Primary target: formal-math's `Statement.Computes`** — same `CommSemiring` basis and
leaf-counted size; `AlgCircuit` results (`size ≥ depth+1` etc.) port unchanged.
**Secondary target: openai/math's model** — only via a bridge lemma `B1′`; it has free
leaves and a `−` gate, so the size bound must be restated; the compensation is that
openai/math's repo contains a *proved* `vp_ne_vnp` (their challenge is `sorry`, solution
module exists), while formal-math's `vp-vnp` statement is a nanoda-off challenge.

### What the vp-vnp proof actually uses (seam analysis)
The formal-math `vp-vnp` proof core (`Statement.lean` / `Solution.lean` / `comparator.json`,
proof-core lemmas `Nc.Computes.join`, `CSize.*`, `perm_mem_VNP`, `cor_allclasses`, …) uses:
- join/add-mul closure (portable via **B1**),
- polynomial-level projection (portable via **B3**).
It does **not** use depth/degree/zero-ideal. Those are value-added for PIT/border work, not a
dependency. Ranked bridge lemmas: **B1–B4** in the brief.

### Gate reuse does not invalidate the structural bounds
DAG→tree inlining preserves depth and degree. Only the reverse (tree→DAG) *size* transfer is
unsafe (exponential blowup) — flagged explicitly in the brief §2.2.

## 3. Novelty (honest)

- **Three independent 2026 formalizations of Valiant's classes exist:** `anthropics/formal-math`
  `vp-vnp` (Hamiltonian/permanent lower bound, "`VP ≠ VNP`"), `openai/math` `VPVNP`
  ("Exact VP and VNP over every field": `Computes`, `PolynomiallyBounded`, `Family`, `PFamily`),
  and `cslib-community/cslib-frontier` (already has `VP_ssubset_VNP` + `PIT ∈ coRP`;
  mentions `polynomial_eq_zero_iff_forall_eval_eq_zero` infinite-domain converse).
  `atlas-lean` still lists Valiant's conjecture as open.
- **Zero-ideal = mild novelty** (corresponds to the kernel ideal of circuit→polynomial map;
  cslib has the infinite-domain converse). Not a headline theorem by itself.

### openai/math cross-links
- `lean/ComparatorChallenges/VPVNP.lean` (+ `.json`): namespace `OAI`, defs
  `Computes {F σ} [Field F] (s : ℕ) (p : MvPolynomial σ F)`,
  `PolynomiallyBounded (f : ℕ → ℕ)`, `abbrev Family`, `PFamily`.
  Gate lines: `v i = a + b ∨ v i = a − b ∨ v i = a * b` with
  `available i x = (∃ j, X j = x) ∨ (∃ a, C a = x) ∨ ∃ j < i, v j = x`.
- `PermanentCubic.lean` — lower bound on **border determinantal complexity** of the
  permanent over `ℂ` (`m³/(5529600e) ≤ n`): adjacent model, not general circuits.
- `FourRowPermanent.lean` — a probabilistic `S₄`-law inequality, **not a circuit result**.
- JSON comparator schema: `challenge_module`, `solution_module`, `theorem_names`,
  `definition_names`, `permitted_axioms` (`propext`, `Quot.sound`, `Classical.choice`),
  `enable_nanoda` (`false` in openai/math's configs; formal-math's `enable_nanoda: true`
  is preferred for our elementary bridge lemmas).

## 4. Design (summary)

- Target project: new folder in `formal-math` style, primary model = `Statement.Computes`
  (v4.33.x), importing `EndStatement`; port the catalog's `AlgCircuit` structural lemmas
  as supporting lemmas; state B1–B3 bridges.
- Next 3 lemmas (proof sketches in brief §5/§6):
  1. **B1** — `Computes`-closure: `AlgCircuit` composition/join/add-mul transfers to
     `Statement.Computes` (tree → gate table with reuse).
  2. **B2** — projection compatibility (polynomial-level projection used in the vp-vnp
     proof; restate catalog bounds in the `CommSemiring` basis).
  3. **B3** — degree-depth and size bounds under the ported `Computes` interface
     (`size ≥ depth+1` verbatim for formal-math; restated version for openai's model).
- Optional **B4**: zero-ideal closure for PIT/border — mild novelty only.
- Risks: size-transfer direction (DAG→tree is fine, tree→DAG exponential); openai model's
  free leaves break the naive size bound; differing toolchain pins
  (catalog v4.28.0 vs formal-math v4.33 vs openai v4.34.1).
