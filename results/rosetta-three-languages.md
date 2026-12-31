# Rosetta Stone project — one result in three languages

**Full brief:** `../briefs/05-rosetta-project.md` (468 lines).
**Related:** `collision-factoring-barrier.md`.

---

## 1. The Rosetta thesis as actually realized in the catalog

Three threads (all sorry-free catalog material):

### Thread A — idempotence/absorption across four languages
- `Bridges/PosetTheory/Bridge4_Pointfree.lean` — lattice/semilattice legality
  (`inf_i` etc.).
- `Speculative/RosettaStone/Bridge7_Tropical.lean` — min-plus tropical basics (the only
  file in `Speculative/RosettaStone/`).
- `Bridges/PosetTheory/CrossBridge_IdempotentThread.lean` — where
  `tropical_is_lattice_idempotent : min a b = a ⊓ b` is `rfl` (the dictionary is by
  definition).
- `Bridges/NeuralCoding/Bridge9_Motivic.lean` — `CorrespondenceAlgebra`,
  `IdempotentCorrespondence`, `classical_to_motivic`, `motivic_to_derived`.
- ML transport: `tropicalProj_idempotent`, `salience_aggregator_idempotent`,
  `relu_idempotent`.

### Thread B — min-plus as selection in physics
- `Physics/TropicalThermodynamics/Landauer.lean` — `tropical_landauer_finite`.
- `Physics/NeuralCoding/TropicalFeynman.lean` — `tropicalPathIntegral_achieved`.
- `Physics/Quantum/TropicalVacuumEnergy.lean` — `tropical_vacuum_energy_eq_minimal_action`.

### Thread C — duality transport
- `Tropical/PerformanceEnvelope/Core.lean` — `envelope_dualization` /
  `upper_bound_iff_lower_bound_neg` (min↔max conjugation), `max_min_duality`,
  `tropical_absorption`.
- `Geometry/InverseStereoResearch.lean` — `inverse_stereo_rosetta_stone`.
- `Algebra/…` — `criticalLine_iff_unitCircle`, `heckeOp_comm`.

**Gap found:** no tropical reading of the complexity or lattice-covering material.

## 2. Choice of THE result to prove in three languages

Candidates evaluated:
- **(a) Factoring barrier** (`CollisionFactoringSynthesis`): arithmetic ↔ tropical/min-plus ↔
  fine-grained complexity. **Chosen.**
- (b) Exact covering-radius formula (`DiophantineLatticeCoveringRadius`): classical
  (Delaunay circumradius, Cohen–Sloane), no natural tropical avatar.
- (c) Idempotent-correspondence / Chow motives: sits on the established Litvinov–Maslov
  idempotent correspondence principle with one-line theorems.

### Why (a)
1. **Three already-distinct proofs in the catalog:**
   - pigeonhole: `useful_collision_of_sumset_card_lt`;
   - interval injectivity: `span_barrier`;
   - cost counting: `collision_threshold_iff` / `tuple_scheme_cost_gt_sqrt`.
2. No literature hit for the span/amplitude barrier.
3. Direct neighbours in `formal-math`: `3sum-apsp` (which literally formalizes the
   min-plus product!) and `eth`.
4. Zero tropical families in `openai/math`'s 382.

## 3. Design (`rosetta-barrier/`, Palomar / formal-math layout)

```
rosetta-barrier/
  EndStatement.lean            -- import-free abstract model layer
  Challenge/Barrier.lean       -- one abstract `rosetta_barrier` over a `BarrierModel`
                                  + three instances (arithmetic, tropical, complexity)
  Solution/Barrier.lean        -- proofs (delegating to catalog ports)
  comparator-barrier.json      -- challenge_module, solution_module, theorem_names,
                                  permitted_axioms:[propext,Quot.sound,Classical.choice],
                                  enable_nanoda: true
```

One abstract statement over a `BarrierModel` structure (space, value/valuation,
collision/reveal predicate, cost), instantiated in:
1. **Arithmetic:** residues mod `p`, `gcd` reveal (`ThreeSumReveal`/`CollisionFactoring`).
2. **Tropical:** min-plus / max-plus values, span/amplitude as a tropical "distance"
   (`envelope_dualization`, `tropical_absorption`).
3. **Complexity:** word-RAM step counting (`tuple_scheme_cost_gt_sqrt`,
   `collision_threshold_iff`).

Port source: four sorry-free catalog files (`ThreeSumFactorReveal`,
`BirthdayBoundHierarchy`, `CollisionFactoringSynthesis`, `CollisionSchemeUniversalBarrier`).
Difficulty: medium-small. Risks: keeping the tropical avatar non-notational (it must
carry real content, not just notation); toolchain `v4.28.0` vs `v4.33` (formal-math).

## 4. Next three lemmas

1. **`card_le_span_add_one`** — counting↔tropical hinge (`|S| ≤ span + 1` for a subset of
   ℕ in an interval; the tropical avatar reads the span as the min-plus diameter).
2. **`span_negation_invariant`** — min-plus↔max-plus invariance anchored to
   `envelope_dualization`; continuation `revealing_difference_valuation :
   1 ≤ padicValNat p (s − t)`.
3. **`sqrtN_le_span`** — the missing `√N` corollary between `span_ge_of_useful_collision`
   and `tuple_scheme_cost_gt_sqrt`.

## 5. Honest note

This project's novelty is **methodological** (one result, three genuinely distinct
avatars; a template for the "Rosetta" thesis as a machine-checked artifact) rather than new
analysis. It is best marketed as a formal-math-format project demonstrating a
multi-language proof pattern.
