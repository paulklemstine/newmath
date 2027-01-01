# Synthesis — six research briefs → one research program

**Date:** 2026-12-29. Sources: six briefs in `/tmp/opencode/research-briefs/` (01–06),
`~/lean/Catalog` (8 449 `.lean`, Mathlib v4.28.0), `/tmp/opencode/openai-math-full/lean`
(473 ComparatorChallenges + 256 083 proof files), `/tmp/opencode/crypto-notes`
(224 notes), `/tmp/opencode/formal-math`, `/tmp/opencode/formal-papers`, `/tmp/opencode/gln`.

---

## 0. The two headline answers

### (a) Can Pythagorean triplets factor large integers in a better complexity class?

**No — and the user's own catalog already proves why.** (Brief 06, full tiered analysis.)
- No unconditional complexity-class improvement exists, and the catalog's barriers rule out the
  specific hopes: `polyWitness_eq_gcd_const` (fixed polynomial invariants of N are
  information-free), `tuple_scheme_cost_gt_sqrt` / `rsum_needs_both_barriers` /
  `span_barrier` (collision reveals need > √N tuples and a value span ≥ p),
  `node_ratio_identity` / `ratio_is_sufficient_statistic` / `word_recovers_factorization`
  (the Berggren tree is an information-neutral re-encoding of p), so a tree walk is Fermat's
  Θ(√N) search in ternary clothing.
- `openai/math` (382 families, 473 Lean challenges) contains **no integer-factoring complexity
  result** (verified). Its closest item, `ExactQuantumFactoring`, is a quantum, fixed-finite-gate,
  probability-1 algorithm — not a classical class separation — and the challenge is `sorry`
  (solution expected at `OAI.Computability.QuantumFactoring.Main`).
  `crypto-notes` has no integer-factoring complexity result either (the factoring notes are
  *polynomial* factoring over F_p under GRH).
- What *is* achievable (Tier B): formalize the no-go suite, structured-input improvements,
  constant-level wins inside L[1/2] (e.g. `qs_congruence_of_squares`), and the **Model
  Theorem** (Tier C): "a Pythagorean reveal walk is Θ(√N) like Fermat" in a stated cost model,
  fused with the collision barrier.

### (b) Can we combine the lab repos with our work for genuinely new results?

**Yes — four concrete candidates, ranked below.** The recurring pattern is *first
formalization of a classical result* or *new synthesis*. Plus one genuinely new closed-form
identity found during this session (brief 02).

---

## 1. Program ranking (novelty × feasibility × fit)

| # | Project | Brief | Novelty | Feasibility | Headline deliverable |
|---|---|---|---|---|---|
| 1 | **Berggren tree zeta: exact closed form + continuation** | 02 | **new identity** (`Z = ½(ζL(s,χ₄)/((1+2^{−s})ζ(2s)) − 1)`), classical ingredients, first formalization; upgrade of an existing sorry-free 6-file library | Medium (Euler product in ℤ[i] / `Nat` multiplicative route); asymptotic & continuation low | `berggren_zeta_closedForm`, `tendsto_sub_one_mul_Z : (s−1)Z(s) → 1/(2π)`, analytic on Re>7/8 via openai/math 003 |
| 2 | **Class-restricted collision-factoring barrier in the word-RAM** | 01, 05 | Unclaimed (no 3SUM/factoring family in openai/math; no crypto-notes hit) | Medium: port 4 files + design `IsCollisionEnumerator` + 3 bridge lemmas | `collision_factoring_not_subroot` in formal-math `EndStatement`; Rosetta version states it in arithmetic ↔ tropical ↔ complexity |
| 3 | **Rank-2 exact covering-radius library → `lattices/` + openai 090/092** | 04 | Classical formula (Clark–Jagy), **first machine-checked exact rank-2 μ** with equality cases + enumerator | Medium-high; rational core ports mechanically; one Gram-bridge file | `coveringRadius L² = covRad a b c`; sharp n=2 companion to Kershner 2π/√27 |
| 4 | **AlgCircuit → vp-vnp bridge lemmas** | 03 | Mild (three 2026 formalizations exist: anthropics, openai, cslib-frontier); zero-ideal value-added for PIT/border | Medium; primary target formal-math `Statement.Computes` (matches `AlgCircuit`), openai's model secondary (free leaves make `size_ge_depth+1` false) | B1–B3 bridge lemmas into `vp-vnp`'s `Statement.Computes` |
| 5 | **Rosetta three-language barrier** | 05 | Methodological novelty: one result, three proofs/avatars | Medium-small; four sorry-free catalog files | `rosetta_barrier` over `BarrierModel` + arithmetic/tropical/complexity instances |
| 6 | **Pythagorean-tree factoring no-go suite + Model Theorem** | 06 | Literature gap confirmed (zero published Berggren-tree factoring searches); no-go suite is publishable | Medium: the walk-span lemma is one new model statement | "tree walk = Fermat, both Θ(√N)" + existing barrier suite in one paper |

**Suggested order:** 1 (fastest new math + closes an open conjecture in the user's own paper:
`N(H) ~ H/(2π)` and `Z(s) ~ 1/(2π(s−1))`) → 2 (+5 as its Rosetta packaging) → 3 → 4 → 6.

---

## 2. Key new mathematics produced in these briefs

1. **Closed form for the Berggren tree zeta function** (brief 02 §3):
   ```
   Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1+2^{−s})·ζ(2s)) − 1 ),   Re s > 1.
   ```
   Derived via primitive Gaussian integers (the `−1` removes the four units) and unique
   factorization in ℤ[i]. Verified numerically at s = 2, 3 and the limit
   `lim_{s→1⁺}(s−1)Z(s) = 1/(2π)` (checked to 4 decimals at s=1.0001).
   Consequences: Tauberian asymptotic with constant; meromorphic continuation to Re > 7/8
   with only a simple pole at 1 using openai/math family 003; explains why only the hypotenuse
   (not the legs) has an Euler product.
   Honest novelty: the product `∏_{p≡1(4)}(1+p^{−s})/(1−p^{−s})` is classical (Martin; Hulse et
   al. 2024; Fukshansky 2009); the tree-series identity and its formalization are new.

2. **The requested conditional theorem is vacuous — but the unconditional one is real**
   (brief 01): the 3SUM hypothesis was refuted by the paper formal-math's `3sum-apsp`
   formalizes (arXiv:2610.06783); the README says the refuted hypotheses "are not defined".
   What survives is an unconditional, class-restricted barrier; Tier 2
   `collision_factoring_not_subroot` needs one definition (`IsCollisionEnumerator`,
   trace-based recommended) and ~3 bridge lemmas (`exists_balanced_semiprime`,
   `no_subroot_of_sqrt_lower`, `threeSumHypothesis_refuted`).
   Critical soundness point: GNFS runs in `2^{Õ(n^{1/3})} ≪ 2^{n/2}`, so the class restriction
   is essential — any statement ruling out o(2^{n/2}) for *general* factoring is false.

3. **Exact rank-2 covering radius is classical (Clark–Jagy) but never formalized** (brief 04);
   first machine-checked exact μ, equality cases, enumerator; openai/math 090/092 leave the
   exact dim-2 constants/covering side open (090 covers packing/Gaussian-energy; 092 is a
   loose Θ(n log n) density bound).

4. **Three-way circuit-model map** (brief 03): catalog `AlgCircuit` ↔ formal-math
   `Statement.Computes` (primary, exact match: `CommSemiring`, leaf-counted size) ↔ openai
   `Computes` (field + free leaves + subtraction: `size_ge_depth+1` false). Gate reuse does
   not invalidate depth/degree bounds (DAG→tree inlining); only tree→DAG size transfer is
   unsafe. vp-vnp's proof uses join/add-mul and projection — not depth/degree/zero-ideal.

---

## 3. Cross-repo state (verified this session)

| Repo | Local path | Toolchain / Mathlib | Content relevant to us |
|---|---|---|---|
| `~/lean/Catalog` | `/home/raver1975/lean/Catalog` | v4.28.0 | 8 449 files: BerggrenZeta×6, FactoringBarriers, CollisionFactoring, AlgCircuit, DiophantineLattice, Rosetta |
| `anthropics/formal-math` | `/tmp/opencode/formal-math` | 3sum-apsp: v4.33.1; zeta23: v4.33.0-rc2; lattices: v4.34.1 | six Palomar projects: `3sum-apsp`, `vp-vnp`, `zeta23`, `eth`, `lattices`, `isp-hilbert-spaces` |
| `openai/math` | `/tmp/opencode/openai-math-full/lean` (sparse, 256k .lean) | **v4.34.1, Mathlib rev d13f23b7** (same as gln) | 473 ComparatorChallenges incl. `VPVNP`, `QuasiRiemannHypothesis`, `DirichletSevenEighths`, `ExactQuantumFactoring`, `SingleLatticeCovering`, `AtomicGaussian`; proofs in `OAI/`, e.g. `OAI.NumberTheory.DirichletL.Nonvanishing`; 255 docs, **zero** Tauberian/abscissa/Dirichlet-series-family content |
| `anthropics/crypto-notes` | `/tmp/opencode/crypto-notes` | 224 notes | `000187` 3SUM worst→average, `000182` polynomial factoring under GRH, `000137` collision-vs-PH, `000076` merkle-3sum, `000071` LWE/BDD; 1016 files mention lattice, exactly 3 mention covering radius (never exact), none rank-2 |
| `google-deepmind/formal-papers` | `/tmp/opencode/formal-papers` | — | `EulerBrick/PrimitiveCounting.lean`: Lehmer `posPrimitiveBelow K = K/π + o(K)`, `card = 2 × euclidPairBelow`, inverse-square hypotenuse series |
| `constantterm/gln` | `/tmp/opencode/gln` | v4.34.1, Mathlib d13f23b7 | `ForMathlib/` (Circuit, LFunction, Edgeworth, NumberTheory), `PCurvature/`, `ZilberPink/`; 516 sorries all in `Challenge.lean`; no cryptography, no Pythagorean tree |

**A single Mathlib-pin decision gates everything.** Catalog = v4.28.0; the extraction targets
live at v4.33–v4.34.1. Options: (i) work inside the Catalog for quick wins (brief 02's closed
form can be proven against Mathlib v4.28.0), or (ii) port up to v4.34.1 for formal-math/OpenAI
integration (small API drift, ~1 day per file group). Briefs 01/03/04 give file-by-file port
plans.

---

## 4. Immediate next actions (recommended)

1. **Start with brief 02 (Berggren zeta closed form).** Lowest-risk genuinely new math; 3 lemmas
   already specified; closes the conjecture `N(H) ~ H/(2π)` and `Z(s) ~ 1/(2π(s−1))`; only
   dependency outside Mathlib is openai/math's zero-free theorem (optional for Targets A/B).
2. **Then brief 01 Tier 2 + brief 05 Rosetta packaging** — the class-restricted collision
   barrier, produced as a Palomar-layout `rosetta-barrier/` project.
3. **Brief 04 rank-2 covering radius** — self-contained, ports mechanically, feeds `lattices/`.
4. **Brief 06 no-go suite + Model Theorem** — frames all the Pythagorean-factoring work honestly
   as publishable no-go results (and answers the user's original factoring question with a
   machine-checked theorem, not a failed search).
5. **Brief 03 bridge lemmas** — only if aligning to `vp-vnp` is wanted; primary target is
   formal-math's `Statement.Computes`.

Every brief lists: exact catalog theorem names, gap tables, Lean-shaped `Challenge.lean`
statements, porting plan, risks, and the next three lemmas. All six are standalone-readable in
`/tmp/opencode/research-briefs/`.
