# Research brief 05 — The Rosetta Stone project: one result, three languages

**Date:** 2026-12-29
**Catalog:** `/home/raver1975/lean/Catalog` (Lean `v4.28.0`, Mathlib pinned at `leanprover/lean4:v4.28.0`)
**External repos:** `anthropics/formal-math` cloned at `/tmp/opencode/rb05-formal-math` (the shared
`/tmp/opencode/formal-math` and `/tmp/opencode/openai-math` paths were locked by parallel sessions);
`openai/math` clone failed twice (`fetch-pack: unexpected disconnect`), so its `CONTENTS.md`
(764 manuscripts / 382 result families) was fetched raw from
`https://raw.githubusercontent.com/openai/math/main/CONTENTS.md`.

---

## 1. Inventory: the Rosetta thesis as evidenced in the catalog

The thesis — *one mathematical structure, translated across many languages* — is not just a stated
philosophy; there are four concrete threads where the **same identities are proved in genuinely
different vocabularies**. Below, exact paths and theorem names.

### 1.1 Thread A — Idempotence and absorption: lattice ↔ tropical ↔ motivic ↔ ML

This is the strongest thread: the *same three equations* (`x ⊓ x = x`, `a ⊓ (a ⊔ b) = a`,
`e·e = e ⇒ e·(1−e) = 0`) reappear under four typeclass languages.

| Language | File | Key theorems |
|---|---|---|
| Lattice / pointfree topology | `Speculative/RosettaStone/Bridge4_Pointfree.lean` | `inf_idempotent`, `sup_idempotent`, `absorption_inf_sup`, `absorption_sup_inf`, `frame_distrib`, `closure_idempotent_set`, `clopen_iff_interior_eq_closure_eq` |
| Tropical (min-plus as a lattice) | `Speculative/RosettaStone/Bridge7_Tropical.lean` | `tropical_zero_property`, `tropical_one`, `tropical_int_idempotent`, `tropical_det_transpose`, `shortest_round_trip` |
| The literal bridge (tropical ≡ lattice, `rfl`) | `Bridges/PosetTheory/CrossBridge_IdempotentThread.lean` | `tropical_is_lattice_idempotent` (`min a b = a ⊓ b := rfl`), `ring_idempotent_complement`, `boolean_to_projection`, `classical_to_tropical_distrib`, `zmod2_all_idempotent`, `zmod30_idempotent_count` |
| Motives / correspondences | `Bridges/NeuralCoding/Bridge9_Motivic.lean` | `class CorrespondenceAlgebra` (transpose anti-multiplicative = Chow contravariance), `structure IdempotentCorrespondence`, `diagonal_correspondence`, `complement_idem_corr`, `classical_to_motivic` ("Bridge 1→9"), `motivic_to_derived` ("Bridge 9→6"), `KunnethSystem`, `kunneth_determined` |
| ML transport | `MachineLearning/SemanticCompression.lean`, `MachineLearning/PosetTheory/MemoryAlgebra.lean`, `MachineLearning/Neural/AlgebraicNeuralArchitecture.lean` | `tropicalProj_idempotent`, `exists_idempotent_semantic_projector`, `salience_aggregator_idempotent`, `idempotent_retraction_fixed`, `idempotent_range_fixed`, `relu_idempotent`, `tropical_relu_idempotent` |

Note: `Speculative/RosettaStone/` contains **only** `Bridge7_Tropical.lean`; Bridges 4 and 9 were
auto-generated into `Bridges/PosetTheory/` and `Bridges/NeuralCoding/` but still carry the
`Domain: Speculative/RosettaStone` header — i.e. the Rosetta thread is split across three dirs.

### 1.2 Thread B — min-plus in physics (selection replaces summation)

The *idempotent sum* (⊕ = min) is used as the physical operation in three independent settings:

- `Physics/TropicalThermodynamics/Landauer.lean` — `entropyDefect`, `tropical_landauer_finite`
  (erasure costs ≥ log 2), `tropical_landauer_noninjective`.
- `Physics/NeuralCoding/TropicalFeynman.lean` — `tropicalPathIntegral` (= `Finset.inf'`),
  `softTropicalPathIntegral` (the ε-log-sum-exp dequantization), `tropicalPathIntegral_le`,
  `tropicalPathIntegral_achieved` (ℏ→0: `∫e^{iS/ℏ}` becomes `min S`).
- `Physics/Quantum/TropicalVacuumEnergy.lean` — `tropicalVacuumEnergy`,
  `tropical_vacuum_energy_eq_minimal_action`, `tropical_vacuum_energy_of_dominating_diagram`
  (stability: adding high-action diagrams cannot move the vacuum value), plus rigidity/covariance
  lemmas. Header states the thesis explicitly: *"min-plus sum replaces additive accumulation with
  extremal selection, so divergent sums over high-energy sectors are structurally impossible."*

### 1.3 Thread C — duality transport (the mechanism of translation)

- `Tropical/PerformanceEnvelope/Core.lean` — the pure min-plus ↔ max-plus conjugation:
  `upper_bound_iff_lower_bound_neg`, `envelope_dualization`, `step_lower_to_global_lower`,
  `step_upper_to_global_upper`, `affine_envelope_of_step_bounds`, `network_calculus_backlog_bound`.
- `Bridges/TropicalUltrametricDuality.lean` — tropical ↔ ultrametric ↔ crypto:
  `tropical_absorption` (mirror of ultrametric `‖x+y‖=‖y‖`), `max_min_duality`,
  `tropical_triangle_inequality`, `tropical_isosceles`, `tropical_legendre_composition`,
  `valuation_filtration_chain` (`a ∣ b ⇒ v_p(a) ≤ v_p(b)`), `tropical_security_duality`,
  and the structures `TropicalValuationRing` (`val_add : min (val x) (val y) ≤ val (x+y)`),
  `TropicalCertificate` / `UltrametricCertificate`.
- `Geometry/InverseStereoResearch.lean` — the catalog's own self-declared Rosetta theorem
  `inverse_stereo_rosetta_stone` (geometry = on S¹, information = injective, relativity = lightlike),
  plus `euclid_pythagorean_from_stereo`, `stereo_gcd_factor_extraction` (geometry → factoring),
  `gaussian_det_multiplicative` (quantum gates → Gaussian norms).
- `MachineLearning/MobiusTransport.lean` — `criticalLine_iff_unitCircle`
  (critical line Re s = ½ ↔ ‖φ(s)‖ = 1), self-described as *"the geometric Rosetta stone"*.
- `Bridges/MaxPlusHeckeAlgebra.lean` — max-plus shadow of Hecke operators:
  `heckeOp`, `heckeOp_comm` (Gelfand property), `heckeOp_monotone`, `heckeOp_const`;
  see also `Bridges/TropicalSatake.lean` (`minplus_addition_idempotent`,
  `tropical_min_max_absorption`, `minplus_left_distrib`) and
  `Bridges/TropicalAlgebra/LocalLanglands.lean` (`tropicalLLC`, `LLC_preserves_parameters`).

### 1.4 Assessment: what is *actually* translated today

1. **Fully realised:** idempotence/absorption (4 languages, theorem-by-theorem parallel), and
   min-plus↔max-plus duality (a working conjugation used to transport certificates).
2. **Realised as physics folklore:** min-plus as *selection* in Landauer/Feynman/vacuum-energy —
   same lemma shape (`inf'_le`, attainment) three times.
3. **Notably absent:** any tropical reading of the **complexity/number-theory** material, and any
   tropical reading of the **lattice covering** material. Both gaps matter for the choice below.

---

## 2. Hypothesis: the single best result to prove in three languages

### 2.1 The three candidates

**(a) The factoring barrier** — `Pythagorean/CollisionFactoringSynthesis.lean`
(byte-identical duplicate at `Physics/CollisionFactoringSynthesis.lean`), with
`Shared/ThreeSumFactorReveal.lean`, `Shared/BirthdayBoundHierarchy.lean`,
`Shared/CollisionSchemeUniversalBarrier.lean`.

- Statement core: `span_barrier`, `span_ge_of_useful_collision`
  (a revealing difference `p ∣ s−t`, `t < s` forces `p ≤ s − t`),
  `rsum_needs_both_barriers` (`p ≤ r*M` **and** `Nat.sqrt (p*q) < A.card ^ r`),
  `all_collisions_trivial_of_small` (amplitude barrier), `sumset_card_le_amplitude`,
  `rsum_factoring_success` (end-to-end `Nat.gcd (s - t) (p*q) = p`),
  `collision_gcd_reveal` (`Shared/ThreeSumFactorReveal.lean`),
  `collision_threshold_iff`, `tuple_scheme_cost_gt_sqrt` (`Shared/BirthdayBoundHierarchy.lean`),
  `reveals_le_span`, `reveals_sqrt_barrier`, `scheme_reveals_few_primes`
  (`Shared/CollisionSchemeUniversalBarrier.lean`).

**(b) The exact covering radius** — `Physics/DiophantineLatticeCoveringRadius.lean`
(678 lines, imports `Physics/DiophantineLatticeBinaryEnumerator.lean` ←
`Physics/DiophantineLatticeRankTwoStrict.lean` ← `Novelty/DiophantineLatticeSpectralGap.lean`
where `form`, `IsMinEnergy`, `IsInhomMin` live; `bq` at `Physics/DiophantineLatticeRankTwoStrict.lean:80`,
`binMat` at `Physics/DiophantineLatticeBinaryEnumerator.lean:65`).

- Statement core: `covRad a b c = a*c*(a-b+c)/(4*a*c-b^2)`, attained at
  `deepHole a b c`; `deepHole_isInhomMin`, `binary_covering_le`, `binary_covering_radius_eq`,
  `rank_two_covering_radius` (reducedness removed by unimodular transport),
  sharpness suite `covRad_ge_third`, `covRad_eq_third_iff`, `hex_covRad`,
  `rank_two_covering_ge_third`.

**(c) Idempotent correspondence / Chow-motive structure** — `Bridges/NeuralCoding/Bridge9_Motivic.lean`
+ `Bridges/PosetTheory/CrossBridge_IdempotentThread.lean` + `Speculative/RosettaStone/Bridge4_Pointfree.lean`
+ ML transport (`MachineLearning/SemanticCompression.lean`, `MachineLearning/PosetTheory/MemoryAlgebra.lean`).

- Statement core: `classical_to_motivic`, `ring_idempotent_complement`, `complement_idem_corr`,
  `boolean_to_projection`, `motivic_to_derived`, `kunneth_determined`.

### 2.2 Evaluation against the four criteria

| | (a) factoring barrier | (b) covering radius | (c) idempotent correspondence |
|---|---|---|---|
| **(i) crisp statement** | One line, arity-free: *"any collision scheme that reveals a factor p of N = p·q must produce values spanning ≥ p ≥ √N and inspect > √N tuples"* | Crispest of the three: a closed rational formula + rigidity (`μ = λ₁/3 ↔ hexagonal`) | Crisp but trivial: `e·e = e ⇒ e·(1−e) = 0 ∧ (1−e)·(1−e) = 1−e` |
| **(ii) three genuinely distinct proofs** | **Three distinct arguments exist:** pigeonhole on residues (`useful_collision_of_sumset_card_lt`), injectivity-on-an-interval (`span_barrier`), cardinality/cost counting (`collision_threshold_iff` + `tuple_scheme_cost_gt_sqrt`). Tropical avatar = interval/diameter argument + min-plus↔max-plus conjugation. | Two distinct halves exist and are documented in the file header ("integer half" vs "convexity half": `int_shifted_nonneg` vs `bary_lower`/`deepHole_weight_bound`). A third *tropical* proof would have to be invented; no catalog file touches covering radius tropically. | Three proofs natural (ring expansion / lattice absorption / tropical `min_self`), but each is 2–5 lines — the "distinctness" is notational. |
| **(iii) catalog material per avatar** | Arithmetic ✓✓, complexity ✓✓, tropical ✓ (`Tropical/PerformanceEnvelope/Core.lean` dualization, `TropicalUltrametricDuality` valuation/absorption, `Bridges/TropicalGravitationalFactoringDuality.lean` min-plus factor certificates `symmetry_gap_yields_factor`, `certified_minimal_factor_reconstructor`) | Geometry ✓✓, algebra ✓✓, tropical ✗ (nothing) | Algebra ✓✓, geometry/motives ✓, ML ✓, lattice ✓, tropical ✓ |
| **(iv) novelty vs literature** | **High.** Web searches (birthday-paradox factoring, Pollard rho collision bounds, 3SUM heuristics) turned up *no* published amplitude/span barrier theorem of this shape; the package `reveals_le_span` + `all_collisions_trivial_of_small` + `collision_threshold_iff` appears original. | **Low as mathematics.** The covering radius *is* the circumradius of the Delaunay/Dirichlet–Voronoi cell — classical (Cohen–Sloane 1985 survey; arXiv:math/0403272 states "the covering radius is its circumradius"). Novelty is formalization-only. | **Low.** The framing is the established *Litvinov–Maslov idempotent correspondence principle* (Russian Math. Surveys 51:6 (1996), "Idempotent mathematics: a correspondence principle and its applications to computing"; Maslov dequantization). A formal instance would be new, but reviewers will call the theorems one-liners. |

**External-landscape checks:**

- `openai/math` `CONTENTS.md`: **zero** tropical / idempotent-semiring result families in 382.
  The only "idempotent" hit is family **207** (Kaplansky idempotent conjecture / Bass trace for
  group rings — unrelated). Complexity families adjacent to (a): **378** (disproof of ETH),
  **142** (deterministic poly-time factorization over prime fields), **141**, **112**, **108**,
  **135**, **133**, **136**; **102** (Unique Games); covering-adjacent to (b): **092**
  (convex-body covering density Θ(n log n)) — i.e. (b) would collide with an existing family at
  the *theme* level, while a tropical/complexity barrier occupies unclaimed territory.
- `anthropics/formal-math` (six projects: `zeta23`, `3sum-apsp`, `eth`, `vp-vnp`, `lattices`,
  `isp-hilbert-spaces`) has **exactly the two neighbours (a) needs**:
  `3sum-apsp/` (3SUM in O(n^1.9992), the *(min,+)*-product and APSP in O(n^2.99942) — i.e. the
  min-plus product lives inside a *fine-grained complexity* formalization) and `eth/`.
  `lattices/` neighbours (b) (lattice problems / crypto).

### 2.3 Decision: **candidate (a), the factoring barrier**

**Pick: the arity-free span/counting barrier of collision factoring, stated once and proved in
three languages (arithmetic ↔ tropical/min-plus ↔ fine-grained complexity).**

Justification:

1. **(i) Crispness** — the single sentence `p ≤ s − t` for every revealing collision, hence
   `Nat.sqrt N ≤ span(values)` for `N = p·q, q ≤ p`. It is the *only* candidate whose headline
   is a one-line, model-independent inequality (the catalog already calls it the
   "span barrier, arity- and structure-free").
2. **(ii) Three genuinely distinct proofs** — and they are *already written* in the catalog in
   three different idioms:
   - **Arithmetic:** pigeonhole on `Finset.range p` (`useful_collision_of_sumset_card_lt`) +
     gcd reveal (`collision_gcd_reveal`);
   - **Tropical/min-plus:** the contrapositive interval argument (`span_barrier`: an interval of
     length `< p` has an injective residue map — no wrap-around, i.e. tropical absorption
     `tropical_absorption` in `Bridges/TropicalUltrametricDuality.lean`), transported to max-plus
     by the conjugation `envelope_dualization` / `upper_bound_iff_lower_bound_neg`
     (`Tropical/PerformanceEnvelope/Core.lean`);
   - **Fine-grained complexity:** the arity-independence theorem `collision_threshold_iff`
     ("threshold is exactly p+1 for every r") and `tuple_scheme_cost_gt_sqrt` (cost > √N).
   These are pigeonhole vs. injectivity-on-interval vs. cardinality/cost — not restatements.
3. **(iii) Material per avatar** — every avatar has ≥1 complete, sorry-free file (verified:
   `grep -c sorry` = 0 on all six files listed above).
4. **(iv) Novelty** — no literature hit for the barrier; and unlike (b)/(c) it *aligns* with
   formal-math rather than duplicating it: `3sum-apsp/` proves what 3SUM *can* do subquadratically,
   our project would prove what **no** collision scheme can do (the √N wall), in the same
   Challenge/Solution/comparator format. The min-plus reading additionally connects to
   `3sum-apsp`'s `(min,+)-product` claim (`Theorem_22_MinPlus`).
5. **Bonus:** it is the only candidate with a *duality transport* already built for it
   (min-plus ↔ max-plus certificate conjugation), which is the mechanical heart of the Rosetta
   thesis.

**Risks to novelty claims:** the individual ingredients (pigeonhole, gcd reveal) are classical;
the novelty is the *package* (span + amplitude + arity-independence ⇒ the √N wall for all
collision schemes) and its tropical formalization. State it as such.

---

## 3. Design: the formal-math-style project

### 3.1 Format requirements (verified against `anthropics/formal-math`)

- Project = one top-level directory: `lakefile.toml` (with `lean_lib` entries `Challenge`,
  `Solution`, plus trusted libs), `lean-toolchain`, `lake-manifest.json`.
- **`EndStatement.lean`** (or equivalent): trusted statements file, *imports nothing* (core Lean
  only, no Mathlib), holds the headline propositions; `3sum-apsp/EndStatement.lean` is 139 lines
  and proves nothing — this is what a reader must trust.
- **`Challenge/`**: one file per statement file, `import`s it, states each theorem with `sorry`.
- **`Solution/`**: file of the same name that imports the proof library and *adds nothing of its
  own* — the comparator checks the two statements are identical.
- **`comparator-*.json`** next to the lakefile (template also allows `comparator.json` /
  `comparator/config*.json`), e.g. `3sum-apsp/comparator-endstatement.json`:
  ```json
  { "challenge_module": "Challenge.EndStatement",
    "solution_module": "Solution.EndStatement",
    "theorem_names": ["ThreeSumApsp.endStatement_theorem_19", "..."],
    "definition_names": [],
    "permitted_axioms": ["propext", "Quot.sound", "Classical.choice"],
    "enable_nanoda": true }
  ```
- Acceptance = `lake build` with no `sorry` outside Challenge files **and**
  `leanprover/comparator` (toolchain-matched `lean4export`, independent `nanoda` kernel,
  `landrun` sandbox) printing `Your solution is okay!` for every configuration —
  see `.github/scripts/comparator-check.sh` in the cloned repo. Optionally `formalization.yaml`
  for Palomar submission.

### 3.2 Proposed layout

```
rosetta-barrier/
  lean-toolchain              # leanprover/lean4:v4.28.0  (catalog pin) — see §3.5
  lakefile.toml               # name = "RosettaBarrier"; requires mathlib; libs: EndStatement,
                              #   Challenge (+), Solution (+), Barrier (proof library)
  lake-manifest.json
  EndStatement.lean           # TRUSTED, imports nothing: values, span, Reveals, the barrier
  Challenge/Barrier.lean      # statements with sorry (imports Mathlib + EndStatement)
  Solution/Barrier.lean       # imports Barrier.* proofs, adds nothing
  Barrier/                    # proof library (untrusted)
    Arith.lean                # port of Shared/ThreeSumFactorReveal + span_barrier
    Counting.lean             # port of Shared/BirthdayBoundHierarchy + CollisionSchemeUniversalBarrier
    Tropical.lean             # new: min-plus/max-plus avatar
  comparator-barrier.json
  README.md                   # "what a reader must trust" table, as in 3sum-apsp/README.md
```

### 3.3 `EndStatement.lean` — the result stated once

Import-free (core `Nat`/`List` only, mirroring how `3sum-apsp/EndStatement.lean` defines a word
RAM from scratch):

```lean
namespace RosettaBarrier

/-- Produced values of a scheme, as a list of naturals. -/
def Values := List Nat

/-- The tropical span (diameter) of produced values: max − min. -/
def span (xs : Values) : Nat := ...          -- list max/min by recursion, no imports

/-- The scheme produces two distinct values congruent modulo `p` — the collision
    that a gcd step turns into a factor. -/
def Reveals (xs : Values) (p : Nat) : Prop :=
  ∃ s ∈ xs, ∃ t ∈ xs, t < s ∧ p ∣ s - t

/-- **THE BARRIER (stated once).**  A factor-revealing collision forces the
    tropical span of the produced values to be at least the modulus. -/
theorem barrier (xs : Values) (p : Nat) (h : Reveals xs p) : p ≤ span xs := by sorry

/-- Counting side: more than `p` produced values always collide. -/
theorem collision_of_card (xs : Values) (p : Nat) (h : p < xs.length) : Reveals xs p := by sorry

/-- Complexity side: for a semiprime N = p·q with q ≤ p, any revealing pair spans √N. -/
theorem sqrtN_le_span (p q : Nat) (hqp : q ≤ p) (xs : Values)
    (h : Reveals xs (p)) : Nat.sqrt (p * q) ≤ span xs := by sorry
```

`Solution/Barrier.lean` proves the three namesakes; the comparator verifies statement equality,
axiom discipline, and dual-kernel replay.

### 3.4 Three model instances (the avatars) — `Challenge/Barrier.lean`

State the abstract theorem **once** over a value domain, then three instances whose proofs are
the three languages:

```lean
/-- One barrier, three languages: a value type with a modulus map into ℕ and a span. -/
structure BarrierModel where
  Val      : Type
  values   : Finset Val
  modulus  : Nat
  observe  : Val → Nat            -- arithmetic: integer sum; tropical: untrop; cost: position
  span     : Nat                  -- tropical diameter of `observe '' values`

theorem rosetta_barrier (M : BarrierModel)
    (h : ∃ a ∈ M.values, ∃ b ∈ M.values, a ≠ b ∧ M.observe a % M.modulus = M.observe b % M.modulus) :
    M.modulus ≤ M.span := by sorry          -- ONE statement

-- Avatar 1 — arithmetic (values = tuple sums, observe = Σ, modulus = p):
theorem barrier_arithmetic ... : Nat.gcd (s - t) (p*q) = p  ∧  p ≤ span    -- port of
                                -- rsum_factoring_success + span_ge_of_useful_collision

-- Avatar 2 — fine-grained complexity (values = inspected tuples, modulus = p):
theorem barrier_cost ... : Nat.sqrt (p*q) < A.card ^ r                       -- port of
                                -- tuple_scheme_cost_gt_sqrt + rsum_needs_both_barriers

-- Avatar 3 — tropical/min-plus (values in `Tropical (WithTop ℤ)`, span = ⊖-diameter):
theorem barrier_tropical ... : M.modulus ≤ M.span                            -- proof via
                                -- tropical_absorption, max_min_duality, envelope_dualization
```

Avatar 3 is the one that must be *written*, not ported: it rederives `span_barrier` in the min-plus
semiring (an interval of length `< p` has an injective residue map because min-plus absorption
leaves no room for wrap-around), then conjugates to max-plus via
`Tropical/PerformanceEnvelope/Core.lean`'s `upper_bound_iff_lower_bound_neg` /
`envelope_dualization`, and links to `TropicalUltrametricDuality.lean`'s `TropicalValuationRing`
(`val_add : min (val x) (val y) ≤ val (x + y)`) so the barrier also reads as
`1 ≤ v_p(s − t)` — the p-adic tropical diameter of a revealing pair.

### 3.5 Porting plan

1. **Dedupe:** `Pythagorean/CollisionFactoringSynthesis.lean` ≡ `Physics/CollisionFactoringSynthesis.lean`
   (byte-identical) — port once.
2. Copy `Shared/ThreeSumFactorReveal.lean`, `Shared/BirthdayBoundHierarchy.lean`,
   `Shared/CollisionSchemeUniversalBarrier.lean`, `Pythagorean/CollisionFactoringSynthesis.lean`
   into `Barrier/`, namespace-collapse (`ThreeSumReveal`, `BirthdayHierarchy`,
   `CollisionFactoring` → `RosettaBarrier.*`), drop `set_option maxRecDepth 40000` if unneeded.
   All four are sorry-free and import only `Mathlib`.
3. Write `EndStatement.lean` import-free (re-implement `span`/`Reveals` on `List Nat`;
   ~80 lines, the way `3sum-apsp/EndStatement.lean` re-implements the machine).
4. Write `Challenge/Barrier.lean` (statements, `sorry`) and `Barrier/Tropical.lean` (new proofs).
5. Write `Solution/Barrier.lean` (re-export proofs) + `comparator-barrier.json`.
6. Verify: `lake build` (no sorry outside `Challenge/`), then
   `bash .github/scripts/comparator-check.sh` (needs elan, git, go, cargo, jq, Linux for landrun).
7. README with the formal-math "what a reader must trust" table.

**Difficulty:** medium-small. Porting ≈ 600–800 lines already proved; the new work is
`EndStatement.lean` (~80 lines), the tropical avatar (~150–250 lines), and comparator plumbing.
For scale: `3sum-apsp` is a full paper; this is a single-theorem project like a compact Palomar
submission. Estimated 2–4 focused sessions.

**Risks:**
- **Tropical avatar seen as notational relabeling** (the project's main scientific risk).
  Mitigation: force the tropical proof to be *independent* — no `Nat.mod` case-splits; only
  `tropical_absorption`, `max_min_duality`, `envelope_dualization`, and Mathlib's
  `Mathlib/Algebra/Tropical/Basic.lean` (`Tropical R`, `Semiring (Tropical R)` for
  `LinearOrderedAddCommMonoidWithTop R`) — and state the corollary in `Tropical`-typed form so the
  two proofs cannot be unified by tactic automation.
- **Toolchain drift:** catalog = `v4.28.0`, formal-math pins `v4.33.x`/`v4.34.1`. Stay on
  `v4.28.0` for the port; bump only if submitting alongside formal-math.
- **Axiom hygiene:** avoid `native_decide` in Challenge statements (present elsewhere in the
  catalog, e.g. `Geometry/InverseStereoResearch.lean` `prime_count_100_research`);
  `propext`/`Quot.sound`/`Classical.choice` are permitted.
- **Novelty framing:** do not claim a new *lower-bound technique*; claim the barrier package +
  its first formal tropical reading.
- **Duplicate files / dangling pointers:** the catalog has known textual-pointer files
  (`Algebra/Crossdomainbridges/CrossDomainBridges.lean` was one) — verify imports resolve.

---

## 4. Deliverable: the next 3 lemmas

These three close the counting↔tropical bridge, the duality transport, and the quantitative
headline. All are new (none exists in the catalog under these names).

### Lemma 1 — counting ↔ tropical bridge (serves avatars 1 and 3)

```lean
/-- **A finite set of naturals is at most `span + 1` large**, where
    `span = max' − min'` is the tropical diameter.  This is the hinge: the
    counting side (`p < card`) and the span side (`p ≤ span`) are the same
    inequality read in two languages. -/
theorem card_le_span_add_one {T : Finset ℕ} (h : T.Nonempty) :
    T.card ≤ (T.max' h - T.min' h) + 1 := by
  -- map x ↦ x − T.min' is injective on T (all x ≥ min'), and lands in
  -- range ((max' − min') + 1); then card = card(image) ≤ card(range) = span+1
  have hinj : Set.InjOn (fun x : ℕ => x - T.min' h) T := by
    intro x hx y hy heq
    have hx' : T.min' h ≤ x := T.min'_le _ _ hx
    have hy' : T.min' h ≤ y := T.min'_le _ _ hy
    omega
  calc T.card = (T.image (fun x : ℕ => x - T.min' h)).card :=
        (Finset.card_image_of_injOn hinj).symm
    _ ≤ (Finset.range (T.max' h - T.min' h + 1)).card := by
        refine Finset.card_le_card ?_
        intro y hy
        obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hy
        refine Finset.mem_range.mpr (Nat.lt_succ_of_le ?_)
        have hle : x ≤ T.max' h := T.le_max' _ _ hx
        omega
    _ = T.max' h - T.min' h + 1 := Finset.card_range _
```

Instantiation: `useful_collision_of_sumset_card_lt` + this lemma give
`p < T.card → p ≤ span T` in one line — the factoring barrier *is* this lemma.

### Lemma 2 — min-plus ↔ max-plus invariance of the barrier (avatar 3)

```lean
/-- The span (tropical diameter) is invariant under the tropical conjugation
    x ↦ −x, i.e. under the min-plus ↔ max-plus duality of
    `Tropical/PerformanceEnvelope/Core.lean` (`envelope_dualization`).
    Hence a min-plus barrier certificate is automatically a max-plus one:
    the Rosetta translation costs nothing. -/
theorem span_negation_invariant {T : Finset ℤ} (h : T.Nonempty) :
    let T' := T.image fun x => -x
    let h' : T'.Nonempty := h.image _
    (T'.max' h' - T'.min' h') = (T.max' h - T.min' h) := by
  -- T'.max' = -(T.min' h), T'.min' = -(T.max' h)  (Finset.max'_image/min'_image
  -- for the antitone bijection x ↦ -x), then neg_sub_neg
```

Anchor in catalog: `Tropical/PerformanceEnvelope/Core.lean`
`upper_bound_iff_lower_bound_neg`, `envelope_dualization`; the analogous concrete identity is
`tropical_security_duality` / `max_min_duality` in `Bridges/TropicalUltrametricDuality.lean`.

Follow-up (same avatar, valuation form — ties to `TropicalValuationRing`):

```lean
theorem revealing_difference_valuation {p s t : ℕ} (hp : p.Prime) (hdvd : p ∣ s - t) :
    1 ≤ padicValNat p (s - t)          -- the tropical (min-plus) distance of a
                                       -- revealing pair is ≥ 1 in the p-adic valuation
```

### Lemma 3 — the quantitative headline: √N in span form (avatar 2)

```lean
/-- **The √N wall, in span form.**  For a semiprime `N = p·q` with `q ≤ p`,
    every factor-revealing pair of produced values spans at least `√N`.
    This is the missing corollary between `span_ge_of_useful_collision`
    (p ≤ s − t) and `tuple_scheme_cost_gt_sqrt` (cost > √N): the catalog has
    the two halves but never states this one. -/
theorem sqrtN_le_span {p q s t : ℕ} (hqp : q ≤ p) (hts : t < s) (hdvd : p ∣ s - t) :
    Nat.sqrt (p * q) ≤ s - t := by
  have h1 : Nat.sqrt (p * q) ≤ p :=
    le_trans (Nat.sqrt_le_sqrt (Nat.mul_le_mul_left p hqp)) (Nat.sqrt_sq (Nat.zero_le p))
  have h2 : p ≤ s - t := span_ge_of_useful_collision hts hdvd   -- Pythagorean/CollisionFactoringSynthesis.lean
  exact le_trans h1 h2
```

(If `p = 0` then `N = 0` and `Nat.sqrt 0 = 0 ≤ s − t` — the proof above still closes because
`span_ge_of_useful_collision` handles `0 ∣ s − t`.) Combined with Lemma 1 this yields the
one-line corollary the Challenge file advertises:

```lean
theorem barrier_headline {p q : ℕ} (hqp : q ≤ p) {T : Finset ℕ} (hT : T.Nonempty)
    (hcol : Reveals T p) : Nat.sqrt (p * q) ≤ T.max' hT - T.min' hT
```

**Order of work:** Lemma 1 → Lemma 3 (closes the arithmetic + complexity avatars) → Lemma 2
(opens the tropical avatar, with `revealing_difference_valuation` as its p-adic continuation).

---

## 5. Sources

- Catalog files read in full: `Speculative/RosettaStone/Bridge7_Tropical.lean`,
  `Bridges/PosetTheory/Bridge4_Pointfree.lean`, `Bridges/NeuralCoding/Bridge9_Motivic.lean`,
  `Bridges/TropicalUltrametricDuality.lean`, `Geometry/InverseStereoResearch.lean`,
  `MachineLearning/MobiusTransport.lean`, `Bridges/PosetTheory/CrossBridge_IdempotentThread.lean`,
  `Pythagorean/CollisionFactoringSynthesis.lean`, `Physics/CollisionFactoringSynthesis.lean`,
  `Physics/DiophantineLatticeCoveringRadius.lean`; headers surveyed for
  `Tropical/PerformanceEnvelope/Core.lean`, `Physics/TropicalThermodynamics/Landauer.lean`,
  `Physics/NeuralCoding/TropicalFeynman.lean`, `Physics/Quantum/TropicalVacuumEnergy.lean`,
  `Bridges/TropicalSatake.lean`, `Bridges/TropicalAlgebra/LocalLanglands.lean`,
  `Bridges/MaxPlusHeckeAlgebra.lean`, `Bridges/TropicalGravitationalFactoringDuality.lean`,
  `Shared/ThreeSumFactorReveal.lean`, `Shared/BirthdayBoundHierarchy.lean`,
  `Shared/CollisionSchemeUniversalBarrier.lean`, `Physics/DiophantineLatticeBinaryEnumerator.lean`,
  `Physics/DiophantineLatticeRankTwoStrict.lean`, `Shared/CrossDomainBridges.lean`,
  `Speculative/NumberTheory/IsomorphismsOfMeaning.lean`.
- `/tmp/opencode/rb05-formal-math` — `README.md`, `3sum-apsp/{README.md,lakefile.toml,
  comparator-endstatement.json,Challenge/EndStatement.lean,Solution/EndStatement.lean}`,
  `lattices/README.md`, `.github/scripts/comparator-check.sh`.
- `openai/math` `CONTENTS.md` (raw fetch; full text cached at
  `/home/raver1975/.local/share/opencode/tool-output/tool_2c3488e9a0010VggtJhyb4Ta15`).
- Mathlib v4.28.0 baseline grep: no `CoveringRadius` anywhere; `Mathlib/Algebra/Tropical/
  {Basic,Lattice,BigOperators}.lean` present (min-plus `Tropical R` semiring).
- Web: Litvinov–Maslov idempotent correspondence principle (1996) / Maslov dequantization;
  tropicalization literature (Giansiracusa, "tropical Lefschetz principle", arXiv:1508.07949);
  covering radius = Delaunay circumradius (Cohen–Sloane 1985; arXiv:math/0403272);
  birthday/collision factoring literature (no span/amplitude barrier found).
