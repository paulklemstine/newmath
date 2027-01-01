# Research program — synthesis, ranking, next actions

Adapted from `../briefs/00-synthesis.md`. Six briefs, one ranked programme, dated 2026-12-29.

---

## 0. The two headline answers

### (a) Can Pythagorean triplets factor large integers in a better complexity class?
**No — and the user's own catalog already proves why.** (`results/pythagorean-factoring-frontier.md`)
- `polyWitness_eq_gcd_const` (fixed polynomial invariants of `N` are information-free),
  `tuple_scheme_cost_gt_sqrt` / `rsum_needs_both_barriers` / `span_barrier` (collision
  reveals need `> √N` tuples and span `≥ p`), `node_ratio_identity` /
  `ratio_is_sufficient_statistic` / `word_recovers_factorization` (the Berggren tree is an
  information-neutral re-encoding of `p`) ⇒ a tree walk is Fermat's `Θ(√N)` search in
  ternary clothing.
- `openai/math` (382 families, 473 Lean challenges) contains **no integer-factoring
  complexity result**; its `ExactQuantumFactoring` is a quantum fixed-gate probability-1
  algorithm (`sorry` challenge). `crypto-notes` has none either (its factoring note is
  polynomial factoring over `F_p` under GRH).
- Achievable and novel: the no-go suite formalization, structured-input wins,
  constant-level improvements inside `L[1/2]`, and the **Model Theorem** (§4).

### (b) Can we combine the lab repos with our work for genuinely new results?
**Yes — four concrete candidates**, one with a genuinely new identity (§1, item 1).

---

## 1. Ranked programme

| # | Project | Brief | Novelty | Feasibility | Headline deliverable |
|---|---|---|---|---|---|
| 1 | **Berggren tree zeta: exact closed form + continuation** | 02 | **new identity** `Z = ½(ζL(s,χ₄)/((1+2^{−s})ζ(2s)) − 1)`; classical ingredients, first tree-series identification + formalization; upgrades sorry-free 6-file library | Medium (Euler product in ℤ[i] or `Nat` multiplicative route); asymptotic & continuation low | `berggren_zeta_closedForm`, `(s−1)Z(s) → 1/(2π)`, meromorphic on Re > 1/2 |
| 2 | **Class-restricted collision-factoring barrier in the word-RAM** | 01, 05 | Unclaimed (no 3SUM/factoring family in openai/math; no crypto-notes hit) | Medium: port 4 files + design `IsCollisionEnumerator` + 3 bridge lemmas | `collision_factoring_not_subroot` in formal-math `EndStatement`; Rosetta version in arithmetic ↔ tropical ↔ complexity |
| 3 | **Rank-2 exact covering-radius library → `lattices/` + openai 090/092** | 04 | Classical formula (Clark–Jagy); **first machine-checked exact rank-2 μ** with equality cases + enumerator | Medium-high; rational core ports mechanically; one Gram-bridge file | `coveringRadius L² = covRad a b c`; sharp n = 2 companion to Kershner `2π/√27` |
| 4 | **AlgCircuit → vp-vnp bridge lemmas** | 03 | Mild (three 2026 formalizations; zero-ideal value-added for PIT/border) | Medium; primary target formal-math `Statement.Computes`; openai model secondary (free leaves break `size_ge_depth+1`) | B1–B3 bridge lemmas into `vp-vnp`'s `Statement.Computes` |
| 5 | **Rosetta three-language barrier** | 05 | Methodological novelty: one result, three proofs/avatars | Medium-small; four sorry-free catalog files | `rosetta_barrier` over `BarrierModel` + arithmetic/tropical/complexity instances |
| 6 | **Pythagorean-tree factoring no-go suite + Model Theorem** | 06 | Literature gap confirmed (zero published Berggren-tree factoring searches) | Medium: the walk-span lemma is one new model statement | "tree walk = Fermat, both Θ(√N)" + existing barrier suite in one paper |

**Suggested order:** 1 → 2 (+5 as Rosetta packaging) → 3 → 4 → 6.

---

## 2. Key new mathematics produced in this session

1. **Closed form for the Berggren tree zeta function** (`results/berggren-zeta-closed-form.md`):
   ```
   Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1 + 2^{−s})·ζ(2s)) − 1 ),   Re s > 1.
   ```
   Primitive Gaussian integers ↔ seeds; the `−1` removes the four units; unique
   factorization in ℤ[i]. Verified numerically at `s = 2, 3`; limit `(s−1)Z(s) → 1/(2π)`
   checked at `s = 1.0001` (0.15914 vs 0.159155). Consequences: asymptotic with constant;
   meromorphic continuation to `Re s > 1/2` with a single simple pole at 1; zeros solve
   `ζ(s)L(s,χ₄) = (1+2^{−s})ζ(2s)`. Honest novelty: the Euler product is classical
   (Martin; Hulse et al. 2024; Fukshansky 2009); the tree-series identity and continuation
   are new.

2. **The requested conditional theorem is vacuous — the unconditional one is real**
   (`results/collision-factoring-barrier.md`): 3SUM was refuted by the paper
   `3sum-apsp` formalizes (arXiv:2610.06783); the surviving statement is unconditional
   and class-restricted. GNFS beats `√N` for general factoring, so class restriction is
   essential.

3. **Exact rank-2 covering radius is classical (Clark–Jagy), never formalized**
   (`results/rank2-lattice-covering.md`): first machine-checked exact μ, equality cases,
   enumerator; openai/math 090/092 leave the exact dim-2 constants/covering side open.

4. **Three-way circuit-model map** (`results/algcircuit-vp-vnp.md`): catalog `AlgCircuit`
   ↔ formal-math `Statement.Computes` (primary, exact match) ↔ openai `Computes`
   (field, free leaves, `−` gate: `size_ge_depth+1` false). Gate reuse doesn't invalidate
   depth/degree (DAG→tree inlining preserves); only tree→DAG size transfer is unsafe.

---

## 3. Cross-cutting and recurring facts

- **Mathlib pin decision gates everything.** Catalog v4.28.0; targets at v4.33–v4.34.1
  (`openai/math`, `gln`, `formal-math/lattices` all at v4.34.1 + Mathlib rev `d13f23b7…`).
  Either work inside the Catalog (no porting; brief 02 works at v4.28.0) or port up (small
  drift; to integrate with formal-math/openai).
- **Recurring novelty pattern**: classical math + first formalization (briefs 02, 04, 05),
  or new synthesis/no-go (briefs 01, 06), or a model bridge (brief 03).
- **crypto-notes** is lattice-heavy (1 016 files mention lattice) but bound-flavored,
  high-rank; covering radius only ever a crude bound; no integer-factoring complexity result.
- **openai/math** has **no** integer-factoring complexity result, **no** 3SUM/fine-grained
  family, **no** Tauberian/abscissa/Dirichlet-series-family docs (255 docs scanned), and
  **no** tropical families. Its formalization of Valiant classes (`VPVNP`), zero-free
  `Re > 7/8` (`Nonvanishing`), and covering/optimality families (090/092) are the relevant
  neighbours.
- **deepmind `PrimitiveCounting.lean`** proves Lehmer `posPrimitiveBelow K = K/π + o(K)`
  with `euclidPairBelow` definitionally equal to the catalog's seeds; gives
  `N(H) ~ H/(2π)`, the conjectural refinement in the user's own paper.

---

## 4. Immediate next actions

1. **Start with brief 02 (Berggren zeta closed form).** Three lemmas specified
   (`eulerProduct_euclid`, `berggren_zeta_closedForm`, `tendsto_sub_one_mul_berggren`),
   lowest risk, one genuinely new theorem-and-asymptotic.
2. **Then brief 01 Tier 2 + brief 05 Rosetta packaging** — the class-restricted collision
   barrier as a Palomar-layout `rosetta-barrier/` project.
3. **Brief 04 rank-2 covering radius** — self-contained, ports mechanically, feeds
   `lattices/`.
4. **Brief 06 no-go suite + Model Theorem** — frames the Pythagorean-factoring work
   honestly as publishable no-go results.
5. **Brief 03 bridge lemmas** — only if aligning to `vp-vnp` is wanted; primary target
   formal-math's `Statement.Computes`.

Each brief in `../briefs/` contains exact catalog theorem names, gap tables, Lean-shaped
`Challenge.lean` statements, porting plan, risks, and the next three lemmas.
