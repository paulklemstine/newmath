# Research brief 01 — 3SUM/collision factoring barriers × formal-math's word-RAM

**Task:** inventory → hypothesis → test → literature check, for a joint result combining the
user's Lean catalog (3SUM/collision factoring barriers) with `anthropics/formal-math`'s
`3sum-apsp/` formalization (Alman–Vassilevska Williams, arXiv:2610.06783).

**Date:** 2026-12-29. **Toolchain facts verified locally:** user catalog = Mathlib v4.28.0
(`Catalog/lean-toolchain`); formal-math `3sum-apsp` = Lean v4.33.1 / Mathlib v4.33.1.

---

## 0. Executive summary (read this first)

1. **The requested conditional theorem shape — "no factoring in o(√N) unless 3SUM fails" — is
   not supported by the catalog's barriers as they stand, and is in any case moot:** the 3SUM
   hypothesis was *refuted* in October 2026 by Alman–Vassilevska Williams
   (arXiv:2610.06783), the very paper formal-math formalizes. The formal-math README says so
   explicitly ("The hypotheses that the paper calls **refuted** (3SUM, APSP, Exact Triangle,
   k-Clique and others) are not defined"). A conditional whose antecedent is already false is
   vacuous. Verified by websearch (§6).
2. **What the catalog actually proves** is an *unconditional, class-restricted* barrier: any
   collision/`r`-SUM factoring scheme in the catalog's abstract model must inspect more than
   `√N` search points and must span a value range of at least `√N`. This is a theorem about a
   *defined class*, not about factoring in general — and the class restriction is essential,
   not cosmetic: GNFS-type algorithms run in `2^{Õ(n^{1/3})} ≪ 2^{n/2}` for an `n`-bit
   semiprime, so **any statement ruling out o(2^{n/2}) for *general* factoring would be false**.
3. **The honest joint result** is a three-tier statement (§5): Tier 1 = catalog theorem
   (exists, port it), Tier 2 = word-RAM step lower bound for an *enumerator* class (needs one
   new definition + ~3 bridge lemmas; feasible), Tier 3 = the conditional on a
   3SUM-like hypothesis (needs a reduction that does not exist in either repo and whose
   direction is dubious; also its hypothesis is refuted).
4. **Porting is feasible and mostly mechanical** for the four core catalog files (pure
   Mathlib `ℕ`/`Finset` content); the hard, genuinely new work is the *model layer*
   (semiprime instance, enumerator predicate, step counting, a gcd/division program in a
   division-free machine) — none of which exists anywhere in the catalog.
5. **Novelty check:** no literature hit for "3SUM-hardness of factoring" or conditional √N
   lower bounds for modular-collision factoring. The known literature connections run the
   *opposite* way (SUM-type hypotheses ⇒ factoring *easy*: CRYPTO'19 "Fine-Grained Complexity
   in a World without Cryptography"). Unconditional superlinear factoring lower bounds are
   out of reach of all known techniques (§6, §7).

---

## 1. Inventory A — the user's catalog (exact files and statement names)

All paths under `/home/raver1975/lean/Catalog/`.

### 1.1 Core files for the joint theorem

**`Shared/ThreeSumFactorReveal.lean`** — namespace `ThreeSumReveal` (pure Mathlib `ℕ`):
- `gcd_eq_prime_of_dvd_of_lt` — the reveal lemma (`0 < s < p*q`, `p ∣ s` ⇒ `gcd s (p*q) = p`;
  the usual side condition `¬ q ∣ s` is shown redundant).
- `threeSum_gcd_reveal` — 3SUM form.
- `sumFinset_gcd_reveal` — general `r`-sum form (sum over an arbitrary `Finset`).
- `collision_gcd_reveal` — collision (difference of two sums) form.
- `sumset_collision_reveal` — `a+b ≡ c+d (mod p)` form.
- `threeSum_reveal_or_equal` — dichotomy: congruent triple sums are either equal (trivial) or
  the gcd of the difference is exactly `p`.
- `not_dvd_both_of_lt` — no `0 < s < p*q` divisible by both primes.
- Defs `triples`, `tsum`; lab notes `census_143_modp_only`, `census_143_mod_both`,
  `census_143_mod_both_reason`, `reveal_143`.

**`Shared/BirthdayBoundHierarchy.lean`** — namespace `BirthdayHierarchy`:
- `exists_collision_of_card_lt` — pigeonhole upper side (guaranteed collision when
  `p < S.card`, for *every* residue map `f`).
- `exists_collision_of_image_card_lt` — structured-image variant (the "singular moduli" row).
- `exists_injOn_of_card_le` — adversarial lower side (an injective residue map exists when
  `S.card ≤ p`).
- `collision_threshold_iff` / `collision_threshold_eq_succ` — **the collapse**: guaranteed
  collision ⇔ `p < S.card`; the threshold `p+1` is arity-independent.
- `tupleSpace` (def), `card_tupleSpace` (`|A|^r`), `exists_tuple_sum_collision`
  (`p < A.card^r` ⇒ two tuples with congruent sums mod `p`), `rsum_adversary`.
- `sqrt_le_of_semiprime`, `cost_gt_sqrt`, `tuple_scheme_cost_gt_sqrt` — **the `√N` barrier**.
- `storage_monotone`, `cube_threshold_997`, `square_threshold_997`, `exponent_gap_997`
  (the `p^{1/2} → p^{1/3}` storage improvement that doesn't move total work).

**`Pythagorean/CollisionFactoringSynthesis.lean`** — namespace `CollisionFactoring`
(`import Shared.ThreeSumFactorReveal`, `Shared.BirthdayBoundHierarchy`):
- `useful_collision_of_sumset_card_lt`, `sumSet` (def), `mem_sumSet_le`.
- `sumset_card_le_amplitude` — **amplitude barrier**: `(sumSet r A).card ≤ r*M + 1`.
- `all_collisions_trivial_of_small` — if `r*M < p` every modular collision is trivial.
- **`rsum_factoring_success`** — master success theorem: `p < (sumSet r A).card` and
  `r*M < p*q` ⇒ `∃ s t, t < s ∧ gcd (s-t) (p*q) = p`.
- `threeSum_factoring_success` — `r = 3` specialization.
- `span_barrier`, `span_ge_of_useful_collision` — arity/structure-free span barrier.
- **`rsum_needs_both_barriers`** — necessary conditions: `p ≤ r*M` *and*
  `Nat.sqrt (p*q) < A.card ^ r`; `threeSum_barriers` (the `r=3` packaging).

**Copies of `CollisionFactoringSynthesis.lean`** (byte-identical md5 `89f8f5b452408f14fffdc8816c255f2b`
in `Pythagorean/`, `Physics/`; import-path-only diff in `NumberTheory/CollisionFactoringSynthesis.lean`
(`Catalog.Shared.*` prefix); further copies in `Probability/`, `Applications/`, `Geometry/`).
Port from `Pythagorean/` only.

**`Shared/CollisionSchemeUniversalBarrier.lean`** — namespace `CollisionBarrier` — *the
abstraction layer that most directly matches a word-RAM statement*:
- `structure Scheme (α)` with fields `space : Finset α`, `val : α → ℕ`.
- `diffs` (def), `card_diffs_le`, `Reveals C N f` (`∃ d ∈ diffs C, 0 < d ∧ gcd d N = f`).
- `reveals_le_span`, **`reveals_sqrt_barrier`** (`q ≤ p`, `Reveals C (p*q) p` ⇒ some
  difference `≥ √(p*q)`), `no_reveal_of_values_small`.
- `pow_card_le_of_primes_dvd`, `card_le_log_of_primes_dvd`,
  **`scheme_reveals_few_primes`** (coverage: ≤ `log_P B · k²` primes revealed),
  `scheme_space_lower_bound` (`k ≥ √(T / log_P B)`).

### 1.2 The `FactoringBarriers/` family (two directories!)

**`Pythagorean/FactoringBarriers/`** (namespace `FactoringBarriers`, plus `Dequant/`):
- `PolynomialBarrier.lean` (**Barrier I, algebraic**): defs `IsDistinctSemiprime`,
  `polyWitness`, `Splits`, `revealedPrimes`; `eval_sub_eval_zero_dvd`, `polyBarrier_dvd_iff`,
  `polyWitness_eq_gcd_const`, `mem_revealedPrimes_of_splits_prime`, `scaled_barrier`,
  `scaled_barrier_iff`, `card_revealedPrimes_le_log`, `splits_imp_small_prime_factor`,
  `no_universal_family_witness`, `no_universal_polynomial_witness`,
  `no_residue_adaptive_witness`.
- `SymmetryBarrier.lean` (**Barrier II, group-theoretic**): def `ComputableFromProduct`;
  `prime_pair_unique`, `symmetric_of_computableFromProduct`,
  `computableFromProduct_of_symmetric`, `computableFromProduct_iff_symmetric` (the sharp
  dichotomy), `antisymmetric_not_computable`, `prime_gap_not_computable`,
  `first_factor_not_computable`, `min_computable_from_product`, `sum_computable_from_product`,
  `invariant_of_factors_through`.
- `SmoothnessEscape.lean` (scope of Barrier I): `prime_dvd_pow_sub_one`, `pollard_splits`,
  `pollard_example`, `pollard_fails_when_both_smooth`,
  `pollard_fixed_exponent_eq_polyWitness`, `no_universal_fixed_exponent_pollard`,
  `escape_requires_growing_exponent`.
- `HolomorphicRigidity.lean` (**Barrier III, analytic**): `entire_dslope`,
  `entire_factor_of_zero`, `entire_factor_of_two_zeros`, `entire_cofactor_nonzero`,
  `zeroSet_countable`, `zeroSet_volume_zero`, `random_search_misses_zeroSet`,
  `cast_sum_add_one_notMem`, `exists_entire_with_prescribed_prime_zeros`,
  `holomorphic_rigidity_barrier`.
- `Unification.lean` (bridges): `prime_root_mem_revealedPrimes`, `device_size_lower_bound`,
  `card_prime_roots_le_log`, `polyWitness_computableFromProduct`, `polyWitness_ne_min`,
  `min_passes_symmetry_barrier`, `three_barriers`.
- `Dequant/OrderToFactor.lean`: `factor_of_nontrivial_sqrt`, `order_finding_splits`,
  `farey_separation`, `order_determined_by_approx`.
  `Dequant/ProbeComplexity.lean`: `probe_query_lower_bound`, `aliasing_halves_information`.
  `Dequant/TotalVariation.lean`: `DistOn`, `tv`, `tv_ge_event`, `tv_triangle`, `tv_comm`,
  `tv_nonneg`, `tv_le_one`, `exists_far_candidate`.
  `Dequant/CombDistance.lean`: `peaks_inter`, `tv_comb_comb`,
  `sampler_far_from_one_of_two`. (Also `Dequant/CombSpectrum.lean`, `Dequant/Frontier.lean`
  with `sampled_frequency_yields_factor`, `dequantization_frontier_closed`.)

**`Cryptography/FactoringBarriers/`** (a much larger, separate research track —
`RESEARCH.md` is 688 KB, plus ~180 `Round*_*.md` notes): most relevant to cost models:
- `Capstone.lean`: `barrierCost_superpoly`, `congruence_of_squares`,
  `dft_sample_count_ge_period`, `tradeoff_lower_bound`, `arithmetic_trajectory_blind`,
  `conditional_impossibility`, `ClassifiedResourceHypothesis` (a *definition*, explicitly not
  proved), `no_poly_under_CRH`, `CRH_falsified_by_poly`. The file is careful about its three
  logical levels (unconditional / conditional / scope-definition) — a good style precedent.
- `TradeoffBarrier.lean`: `tradeoff_lower_bound`, `tradeoff_attained`,
  `tradeoff_cost_superpoly`, `sieve_exponents_superpoly`,
  `tradeoff_unbounded_arity_is_poly`.
- `ScaleWall.lean`: `budget_law`, `box_floor`, `fermat_forces_X`, `size_barrier`,
  `deep_convergent_costs`. `NegativeResults.lean`, `CongruenceOfSquares.lean`,
  `DFTSampleBound.lean`, `ResourceClassification.lean`, `RandomnessBarrier.lean`
  (`arithmetic_trajectory_blind`), `NoFreeSearch.lean`, `OrderLCM.lean`, `Harvey*.lean`, etc.

### 1.3 Satellite files using the reveal lemma
- `Applications/ThreeSumFactoring.lean`: `gcd_eq_of_dvd_of_not_dvd`,
  `gcd_nontrivial_of_reveal`, `threeSum_gcd_eq`, `not_dvd_both_of_lt`, `reveal_of_pos_lt`,
  `threeSum_reveal_of_small`, `triples143`, `card_triples143`, `triples143_reveal`.
- `Applications/ThreeSumSearchSpace.lean`: `no_reveal_of_entries_small`,
  `exists_zeroSum_triple_of_le`, `zeroSum_witness_iff`, **`entry_size_barrier`**,
  `box_too_small_useless`, `card_zeroSum_tuples`, `card_zeroSum_triples`,
  `card_zeroSum_pairs`, `zeroSum_density`.
- `Combinatorics/ConverseCostIdempotentPlane.lean`: `idempotent_reveals_factor`,
  `sqrt_congruence_reveals_factor`, `reveal_gives_cofactor`, …
- `Combinatorics/PowerSumGeneralModulus.lean`: `partial_sum_reveal`,
  `always_reveals_iff_even`, `card_trivial_in_period`, …
- `Cryptography/Factoring/`: `FactorQuadruples.lean` (`FactorPair`, `FactorQuadruple`,
  `quadruple_gcd_dvd_n`, …), `PadicFactoring.lean` (`pAdic_factoring_oracle_false`,
  `pAdic_factoring_oracle_corrected`).

**What is *absent* from the entire catalog (grep-verified):** any occurrence of "word RAM",
`SolvedInTime`, step counts, `exec`, program semantics, "fine-grained", "3SUM-hard",
"OV conjecture". **The catalog has no computational model at all** — its "cost" is always a
mathematical cardinality (`S.card`, `A.card ^ r`, `r * M`). This is the single biggest gap.

---

## 2. Inventory B — formal-math `3sum-apsp` (what fine-grained statements look like there)

Repo: `/tmp/opencode/formal-math-3sum/3sum-apsp/` (shallow clone of
`anthropics/formal-math`, done for this brief).

### 2.1 The trusted core: `EndStatement.lean` (139 lines, imports nothing, proves nothing)

- `inductive Instr` — **nine instruction kinds**, one step each: `one i` (`[i] := 1`),
  `add/sub/mul i j k` (mod `2^W`), `load/store i j`, `bltz i l` (jump if word negative),
  `accept`, `reject`. **No division, no shift, no bitwise ops, no constant but 1.**
  Cell names are arbitrary `Int`; memory is `Int → BitVec W`; unbounded and uncharged.
- `exec P t pc m : Option (Bool × (Int → BitVec W))` — runs `t` steps; running past the
  program's end rejects.
- `loadWords W ws` — input layout: `n` in cell 0, input integers after it.
- `BigO (T : Nat → Nat) (r : Rat) : Prop := ∃ K, ∀ n ≥ 2, T n ^ r.den ≤ K * n ^ r.num.toNat`
  (fractional powers encoded by clearing denominators — e.g. `r = 1.9992 = 2499/1250`).
- `structure Problem` — `Instance : Nat → Type`, `input : Instance n → List Int`,
  `yes : Instance n → Prop`, `output : Instance n → (Nat → Int) → Prop`.
- `Problem.SolvedBy` — one run: `exec P t 0 (loadWords W (n :: input x)) = some (verdict, m)`
  with the right verdict and output cells.
- **`Problem.SolvedInTime (Q) (r : Rat) : Prop := ∀ κ, ∃ P b T, BigO T r ∧
  ∀ n x, (∀ a ∈ Q.input x, a.natAbs ≤ n^κ) → ∀ W ≥ b*(Nat.log2 n + 1), Q.SolvedBy x P W (T n)`**
  — this is the rendering of "a word RAM with O(log n)-bit words and n^{O(1)}-bit inputs":
  one program, correct at *every* word size ≥ `b(⌊log₂ n⌋+1)`, for *every* input-magnitude
  constant `κ`.
- Problems: `ExactTriangle`, `ThreeSum` (`Instance n := Fin n → Int`, `yes` =
  `∃ i j k` pairwise distinct, `x i + x j + x k = 0`), `MinPlusProduct`, `APSP`,
  `ZeroWeightKClique`.
- Claims: `ε_T := 0.0017`, `Theorem_19`, `Theorem_22_3SUM := ThreeSum.SolvedInTime 1.9992`,
  `Theorem_22_MinPlus`, `Theorem_22_APSP`, `Corollary_39_ZeroWeight`.

### 2.2 Statement conventions (`PaperStatements.lean`, ~4000 lines)

- Re-derived notions with log-factors: `Solves`, `SolvedInTimeAt Q κ a e`
  (`C * (n^a * (log n)^e + 1)`), `SolvedInTime Q a e := ∀ κ, SolvedInTimeAt …`,
  `SolvedInPolylogTime`, and — important for us —
  **`SolvedInLittleOTime Q a := ∀ κ, ∃ P b C o, Tendsto o atTop (nhds 0) ∧
  SolvesWithin Q κ P b fun n => C * (n^(a + o n) + 1)`** (their `n^{a+o(1)}`).
- Running-time items live in namespace `ThreeSumApsp.WordRam.Items`:
  `Items.Theorem_5`, `Items.Theorem_19`, `Items.Theorem_22_first`,
  `Items.Theorem_22_second`, `Items.Theorem_22_threeSum`, … each with a docstring quoting the
  paper's sentence. Theorems proving them: prefix `wordRam_` (`wordRam_theorem_5`, …).
- **The 3SUM hypothesis and friends are deliberately NOT defined** (README, "What is not
  proved": *"The hypotheses that the paper calls refuted (3SUM, APSP, Exact Triangle,
  k-Clique and others) are not defined; only running times are stated. The conjectures of
  [vdBNS19] are the exception"*). The only conjecture-shaped definitions are
  `Conjecture52/57/512` of [vdBNS19], stated relative to a parameter `Achieves …` because
  "running times are not defined here" in that section.
- The `ThreeSumApsp/ConditionalTimes/` folder holds **conditional lemmas**: implications
  between running-time claims for an arbitrary meaning of "solved in time T", with cited
  results as hypotheses — exactly the pattern our Tier-3 conditional should imitate.

### 2.3 Challenge/Solution/comparator machinery

- `Challenge/EndStatement.lean` (82 lines): one theorem per claim with `sorry`
  (`ThreeSumApsp.endStatement_theorem_19`, `endStatement_theorem_22_3SUM`,
  `endStatement_theorem_22_MinPlus`, `endStatement_theorem_22_APSP`,
  `endStatement_corollary_39_zeroWeight`), importing only `EndStatement`.
- `Challenge/PaperStatements.lean` (266 lines), `Solution/*.lean` (import-only shims).
- `comparator-endstatement.json` / `comparator-paperstatements.json`: `challenge_module`,
  `solution_module`, `theorem_names[]`, `definition_names: []`,
  `permitted_axioms: [propext, Quot.sound, Classical.choice]`, `enable_nanoda: true`.
- `scripts/check.sh` runs `generate.py --check`, `index.py --check --names`,
  `layers.py --check` (enforces folder import layers + namespaces per folder),
  `lake build … EndStatement PaperStatements ThreeSumApsp Solution` and `lake build Challenge`
  (Challenge must build with `sorry` warnings allowed; nothing outside Challenge may warn).
- README states the layering/naming contract we must respect when adding a folder.

---

## 3. Inventory C — external repos (status at time of writing)

- **`anthropics/formal-math`** — cloned OK to `/tmp/opencode/formal-math-3sum/` (see §2).
  Sibling projects in the same repo: `vp-vnp/`, `eth/`, `zeta23/`, `lattices/`,
  `isp-hilbert-spaces/` — useful as templates for adding a new project folder.
- **`openai/math`** — clone completed during this session to `/tmp/opencode/openai-math/`
  (`CONTENTS.md` 9621 lines, 764 manuscripts / 382 families, `README.md`, `history.md`,
  `lean/` with `formalization.yaml`). **Searched `CONTENTS.md` for 3SUM, factoring,
  sumsets, collision, fine-grained, number field sieve, quadratic sieve, semiprime,
  word RAM: no family on any of these** (grep verification recorded in §6.8).
  Adjacent neighbours to cite: **013** (~line 316, Ostmann's inverse Goldbach — additive
  indecomposability of primes), **007** (~line 166, two-point correlations / corrected
  Elliott–Chowla), **~line 3445** (poly-time factorization over `F_p[x]`, dense polynomials —
  *polynomial* factoring, must be distinguished from INTEGER factoring to avoid overclaiming),
  **102** (~line 2511, Unique Games Conjecture proven + NP-hardness results — complexity
  landscape context), plus **138 "Subset Sum in O(2^{0.49n})"**, **279 "Exact quantum
  factoring over a fixed finite gate set"** (Lean: `lean/docs/279.md`), and two word-RAM items
  (edit distance `N^{1+o(1)}` approximation; k-Weisfeiler–Leman `n^{Ω(k)}` — a rare
  *unconditional* sequential lower bound, worth reading for model/lower-bound style).
  A fuller clone may exist at `/tmp/opencode/openai-math-full/` — use it, do **not** start
  another clone.
- **`anthropics/crypto-notes`** — clone **completed** late in the session to
  `/tmp/opencode/crypto-notes/` (223 notes). Relevant finds (all `notes/`):
  - **`000076-merkle-puzzles-from-3sum-apsp/`** — key exchange from *worst-case* 3SUM/APSP
    hardness: if every 3SUM algorithm needs `N^{1.9}` on some inputs of each size (any
    `τ ∈ [1.75, 2]` works, gap `E < (5τ−8)/(τ−1)`), an explicit Merkle protocol costs
    `M^{1.66}` to break; APSP version needs hardness above `n^{2.865}`. **Explicitly tracks
    the refutation** ("Alman and Vassilevska Williams have announced polynomially faster
    algorithms … Carmel has announced `N^{1.921}` … each improvement narrows the gap").
    Has a `lean/` subfolder.
  - **`000187-3sum-worst-to-average/`** — worst-case→average-case reduction for 3SUM:
    an `n^{2-ε}` solver succeeding on random lists with prob ≥ 1/1000 gives worst-case
    `n^{2-ε/6}`. Notes honestly that post-refutation "for each step down in the worst-case
    exponent, our lower bound for random lists drops six steps; at `n^{1.83}` it becomes
    trivial". Its `lean/` folder "proves both reductions in Lean with Mathlib, **down to the
    steps of a program and the gates of a circuit**" — an excellent style model for our
    Tier-2 step-level claims.
  - **`000077-key-agreement-from-triangle-detection/`** (APSP/triangle family),
    **`000182-polynomial-factoring-under-grh/`** (polynomial, not integer, factoring under
    GRH, `n^{O(log log n)}`), **`000017-index-of-encryption-and-complexity-notes/`**
    (complexity index linking both), `000020-unconditional-pke`.
  - **No note on integer-factoring lower bounds or collision-factoring** anywhere in the
    223 notes — consistent with §6's "genuinely unclaimed" verdict.

---

## 4. Hypothesis — what the joint result could be

### 4.1 The requested shape and why it fails as stated

Requested: *"any factoring algorithm whose core primitive is r-SUM/collision detection
mod p cannot factor an n-bit semiprime in o(√N) = o(2^{n/2}) steps unless 3SUM fails."*

Three independent problems:

1. **The antecedent is already false.** 3SUM hypothesis (no `O(k^{2-ε})` algorithm) was
   refuted Oct 2026: Alman–Vassilevska Williams give `O(k^{1.9992})` deterministic word-RAM
   3SUM — formalized *in the very repo* as `EndStatement.Theorem_22_3SUM` (§6). "Unless 3SUM
   fails" = "unless true", i.e. the conditional proves nothing.
2. **No reduction exists in either direction.** The catalog contains no reduction from
   general factoring to collision-factoring, and none from fast collision-factoring to fast
   3SUM. Without one, a conditional on a 3SUM-like hypothesis cannot be derived. (And the
   natural direction is dubious: 3SUM-hardness reductions in the literature go *from* 3SUM
   *to* geometric/combinatorial problems, never to factoring, which lives at a completely
   different input scale — see §6.)
3. **Scale mismatch.** The catalog's barrier is `≥ √N = 2^{n/2}` *steps for an n-bit input*;
   the 3SUM hypothesis speaks of `k^{2-o(1)}` for `k` numbers. A reduction would have to map
   sizes so that a `2^{n/2-δ}` factoring algorithm yields a `k^{2-ε}` 3SUM algorithm — with
   `k ≈ 2^{n/2}` the contradiction would be `k^{2-ε}` vs. the *cost of running factoring*,
   which doesn't line up. Any genuine statement must fix a concrete reduction; none is known.

### 4.2 What the catalog's barriers *do* support (the honest joint result)

Three tiers, each labelled by what it needs:

**Tier 1 — unconditional, already essentially proved in the catalog (port only).**
Two distinct forms, and the difference matters:

- *(a) Value-span form* — holds for any scheme that reveals the factor, no structure-blindness
  needed: `CollisionBarrier.reveals_sqrt_barrier`:
  `q ≤ p → Reveals C (p*q) p → ∃ d ∈ diffs C, Nat.sqrt (p*q) ≤ d`.
  I.e. **any collision-factoring scheme must produce two values at distance `≥ √N`.**
- *(b) Search-space form* — requires the guarantee to hold *against every residue map*
  (`BirthdayHierarchy.cost_gt_sqrt`, hypothesis
  `∀ f : α → ℕ, (∀ x, f x < p) → ∃ x ∈ S, ∃ y ∈ S, x ≠ y ∧ f x = f y`), equivalently
  `collision_threshold_iff`: **structure-blind** collision-factoring needs `|S| > √N`.
  For the *r-SUM-specific* form the catalog uses the pigeonhole hypothesis directly
  (`tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`: `p < A.card^r`).
  ⚠️ Honest caveat: per-instance `Reveals C (p*q) p` for one fixed `N` does **not** imply
  `|S| > √N` (a 2-point scheme can be lucky for one `N`); the cardinality bound needs either
  structure-blindness or the "for all semiprimes" quantifier (then it runs through
  `scheme_reveals_few_primes`, at a `√(T/log_P B)` price — and `T = π(n)` needs
  Chebyshev-level bounds that **Mathlib does not have** (PNT is not formalized)).

**Tier 2 — the actual joint theorem (new work, feasible): a word-RAM step lower bound for a
defined class.** Shape:

> There is a predicate `IsCollisionEnumerator (P : List Instr) : Prop` such that
> `IsCollisionEnumerator P` and `P` correctly factors every semiprime imply
> `P` takes `≥ √N` steps on some semiprime `N ≤ n` of size `n` — hence
> `¬ Factoring.SolvedInTime (1/2 - ε)` for every `ε > 0`.

This is where the catalog's `Scheme`/`Reveals`/`cost_gt_sqrt` material plugs into
`EndStatement.exec` via three bridge lemmas (§8). The class restriction is *essential*:
general factoring has `2^{Õ(n^{1/3})}` algorithms (GNFS), so the theorem must never be
stated for arbitrary programs.

**Tier 3 — conditional on a 3SUM-like hypothesis (currently out of reach; state as
Challenge/sorry only if wanted).** A conditional would need all of: (i) a hypothesis
definition in their model — easy; (ii) a reduction
`fast collision-factoring ⇒ subquadratic 3SUM` (or against a *surviving* hypothesis:
OV, SETH, 3SUM-Indexing, Multiphase, Balanced-triangle-listing — see §6) — **does not exist**;
(iii) acceptance that the 3SUM hypothesis itself is refuted, so the reduction must target a
surviving hypothesis. My recommendation: **do not build Tier 3 now**; instead formalize the
refutation (§8, L3) and keep the barrier unconditional (Tiers 1–2).

---

## 5. Precise Lean-shaped statements (draft Challenge file)

Target: a new folder in the formal-math repo, e.g. `3sum-factoring/`, importing
`EndStatement` (the machine) — mirroring `3sum-apsp`'s layout
(`Statements.lean` / `Challenge/` / `Solution/` / library folder / `comparator-*.json`).

```lean
/- New file: 3sum-factoring/Statements.lean  (imports EndStatement, Mathlib) -/
import EndStatement
import Mathlib

namespace FactoringBarrier

open EndStatement

/-! ## The problem: factoring as a `Problem` of the word RAM

Size parameter = the modulus itself: `Instance n` is a semiprime `N ≤ n`.
Rationale: `SolvedInTime` demands `W ≥ b·(⌊log₂ n⌋+1)` bits, so a *value* `N ≤ n` fits
in one cell with room for `√N`; the bound "o(√N)" becomes the exponent `1/2`.
(The alternative encoding — input = the `n`-bit *string* of `N` — is a trap: then cells hold
only `n^{O(1)}`-magnitude numbers and `N` itself cannot be assembled in `O(log n)` bits.
Do not use it.) -/

def IsSemiprime (N : ℕ) : Prop :=
  ∃ p q : ℕ, p.Prime ∧ q.Prime ∧ q ≤ p ∧ N = p * q

def Factoring : Problem where
  Instance n := {N : ℕ // N ≤ n ∧ IsSemiprime N}
  input x := [x.val]
  -- first output cell (cell 2) holds a nontrivial divisor, read as a signed word
  output {n} x out := ∃ d : ℕ, 1 < d ∧ d < x.val ∧ d ∣ x.val

/-! ## The hypothesis that the *requested* conditional would rest on (now known FALSE) -/

/-- The 3SUM hypothesis in this machine's terms. -/
def ThreeSumHypothesis : Prop :=
  ∀ ε : Rat, 0 < ε → ¬ EndStatement.ThreeSum.SolvedInTime (2 - ε)

/-- The hypothesis is refuted — one line from the repo's own `Theorem_22_3SUM`
    (`1.9992 = 2 - 0.0008`). This is the honest form of "unless 3SUM fails". -/
theorem threeSumHypothesis_refuted : ¬ ThreeSumHypothesis := by
  intro h
  exact h (by norm_num) (by norm_num) EndStatement.Theorem_22_3SUM
  -- exact form of the two `norm_num` side goals depends on `Rat` syntax; see §8, L3

/-! ## The class the barrier applies to (the definition that must be designed)

Candidate (a) — semantic, over `CollisionBarrier.Scheme` (port of the catalog's abstraction),
lifted to runs: a program *enumerates* a scheme if its run visits every point of
`C.space` and its verdict depends on the modulus only through the values it read.
Candidate (b) — syntactic: `P` is a straight-line/looping program of the shape
`for u in tupleSpace r A: read/compute val u; compare; gcd` — provable by induction on `exec`.
Candidate (c) — trace-based: `exec` produces a trace whose value-projections cover `C.space`;
then `steps ≥ trace length ≥ C.space.card` by counting.  (Recommended starting point: (c).) -/

def IsCollisionEnumerator (P : List Instr) (C : CollisionBarrier.Scheme α) : Prop := by
  sorry   -- design decision; see §4.2 Tier 2 and §10 risks

/-! ## Tier 1: the catalog barrier, restated about this model (proved from ported lemmas) -/

theorem span_barrier_wordRAM (α : Type) (C : CollisionBarrier.Scheme α) {p q : ℕ}
    (hqp : q ≤ p) (h : CollisionBarrier.Reveals C (p*q) p) :
    ∃ d ∈ CollisionBarrier.diffs C, Nat.sqrt (p*q) ≤ d :=
  CollisionBarrier.reveals_sqrt_barrier hqp h

/-! ## Tier 2: the joint theorem (the deliverable)

"Any r-SUM/collision factoring program factors in no o(√N) steps."
Stated with the polynomial-exponent form of "o(√N)"; the true little-o form is the
`SolvedInLittleOTime` variant below. -/

theorem collision_factoring_not_subroot
    {P : List Instr} (h : IsCollisionEnumerator P) :
    ∀ ε : Rat, 0 < ε → ¬ (fun _ => Factoring).SolvedInTime (1/2 - ε) := by
  sorry   -- needs L1 + L2 + the enumerator step-count lemma (§8)

/-! ## Tier 3: the conditional (only if a reduction to a *surviving* hypothesis appears) -/

def OVHypothesis : Prop := sorry   -- e.g. no O(k^{2-ε}) OV, in their model (not defined there either)

def CollisionFactoringReduction : Prop :=
  -- "a collision-enumerator program factoring in O(n^{1/2-ε}) yields an O(k^{2-δ}) 3SUM/OV
  --  program" — a reduction that does not exist in either repo; stated as a hypothesis,
  --  exactly the way `ThreeSumApsp/ConditionalTimes/` states its conditional lemmas.
  ∀ ε : Rat, 0 < ε → Factoring.SolvedInTime (1/2 - ε) → OVHypothesis → False
```

Notes on the statements:
- `Factoring.SolvedInTime (1/2 - ε)` with `BigO T (1/2 - ε)` means `T n ≤ K·n^{1/2-ε}`
  for large `n` — the standard fine-grained reading of "beats `√N` by a polynomial". The
  literal "o(√N)" reading is available via `PaperStatements.SolvedInLittleOTime` / a
  `Tendsto (fun n => T n / √n) atTop (nhds 0)` definition; state which one you mean.
- Everything above `sorry` (except `IsCollisionEnumerator` itself) is either a definition or
  a one-line consequence of ported lemmas.

---

## 6. Literature & novelty check (websearch, performed 2026-12-29)

Queries run: `"3SUM-hardness" factoring integer fine-grained reduction lower bound`;
`conditional lower bound factoring "OV hypothesis" OR "3SUM conjecture" subexponential
reduction semiprime`; `integer factoring conditional lower bound "fine-grained" reduction
k-SUM hypothesis semiprime`; `unconditional lower bound integer factoring "no nontrivial
lower bound"`; `"factoring" hardness reduction "orthogonal vectors" …`; `"button-up" security
fine-grained complexity cryptography conjecture`; plus verification searches for the
2026 status of the 3SUM hypothesis.

Findings:

1. **No one has stated "3SUM-hardness of factoring" or conditional √N lower bounds for
   modular-collision factoring.** Zero hits. The 3SUM-hardness world (Gajentaan–Overmars
   1995; Pătraşcu's Convolution-3SUM reductions; Kopelowitz–Pătraşcu–Williams "Higher lower
   bounds from the 3SUM conjecture"; Fischer–Polak–Schmidt "Deterministic 3SUM-hardness"
   ITCS'24; "3SUM Is Really Hard: A Real-to-Integer Reduction" arXiv:2610.10153) covers
   geometric/combinatorial/dynamic problems only. Factoring is not in it, and structurally
   does not fit (different input scale; factoring has subexponential algorithms).
2. **The one known SUM↔factoring connection runs the opposite way:** "Fine-Grained
   Complexity in a World without Cryptography" (CRYPTO'19 line, per
   opencryptology.org/2025/324): a poly-time reduction from average-case `k-PROD` to
   average-case `k-SUM` for `k = ω(1)` would give *subexponential-time factoring, RSA and
   quadratic residuosity* — i.e. **SUM-hardness assumptions imply factoring is *easy***, not
   that factoring is SUM-hard. Any brief claiming a "3SUM-hardness of factoring" theorem
   would contradict the direction of the only known result.
3. **The 3SUM hypothesis is refuted (Oct 2026)** — Alman & Vassilevska Williams,
   arXiv:2610.06783: deterministic `O(n^{1.9992})` word-RAM 3SUM on polynomially bounded
   integers; abstract states "This refutes the [3]SUM and APSP hypotheses" (also Exact
   Triangle, Zero-Weight k-Clique, (min,+)-convolution, real-valued variants). Follow-ups:
   Chan–Itakura–Ma–Yu, arXiv:2610.42012 ("3SUM Made Simpler …, k-SUM Hypothesis Refuted for
   Odd k"); Majdoddin arXiv:2610.17420 (better exponents, `n^{1.9945+o(1)}`); Tomar,
   arXiv:2611.00388, *"Which Fine-Grained Lower Bounds Survive the Refutation of 3SUM and
   APSP?"* — the catalog of **surviving** hypotheses: **OV, SETH (per that survey's table),
   3SUM-Indexing (unaffected), Multiphase, Balanced triangle-listing (BST)**; refuted: 3SUM,
   APSP, Exact Triangle, k-Clique, odd-k SUM. This survey is the right anchor for any
   conditional we ever state. (Also relevant: the same survey notes most *quadratic bounds
   for 3SUM-hard geometric problems* lost their evidence.)
4. **Unconditional factoring lower bounds:** none, and believed impossible with known
   techniques. Factoring sits in `NP ∩ coNP`, is not known NP-hard and is widely believed
   not to be; no nontrivial unconditional lower bound is known even for much simpler
   explicit functions in general models (Wigderson's survey: "no nontrivial lower-bound is
   known for any explicit function"). The catalog's own `Cryptography/FactoringBarriers/
   Capstone.lean` is commendably honest about exactly this (its Level 2/3 distinctions).
   **Any claim of an unconditional o(√N)-type lower bound for factoring would be a
   breakthrough of millennial proportions; do not imply it.**
5. **"button-up security":** searched verbatim — no matching term in the complexity/
   cryptography literature (only shirt-related noise). Possibly a garbled reference to
   "bottom-up" or to fine-grained cryptography built from average-case conjectures (the
   CRYPTO'19 paper of finding 2). Treat as unidentified; ask the user.
6. **Scale sanity check (important):** for an `n`-bit semiprime, GNFS runs in
   `2^{1.923·(n)^{1/3}(log n)^{2/3}}` — asymptotically `≪ 2^{n/2}`. So the catalog's `√N`
   barrier is a barrier *for the collision/enumeration class only*. This is not a caveat; it
   is the theorem's essential content. The catalog's files themselves respect this
   (they never claim a general lower bound), and `Capstone.lean`'s three-level discipline is
   the model to follow.
7. **Adjacent novelty angle:** formal-math explicitly does *not* define the refuted
   hypotheses. Defining `ThreeSumHypothesis` and proving `¬ ThreeSumHypothesis` from
   `EndStatement.Theorem_22_3SUM` (§8, L3) would be a small, honest, *new* formal artifact —
   a machine-checked record of a refutation — in a repo where hypothesis statements are
   currently absent by design. The qed.bot record for the 3SUM hypothesis even notes
   "No formal proof attached. F0: Absent."

---

## 7. Gap analysis (exists / port / missing)

### Exists in catalog (port as-is; content is model-free `ℕ`/`Finset` Mathlib)
| Source file | Target (proposed) |
|---|---|
| `Shared/ThreeSumFactorReveal.lean` | `3sum-factoring/FactoringBarrier/Reveal.lean` |
| `Shared/BirthdayBoundHierarchy.lean` | `3sum-factoring/FactoringBarrier/Birthday.lean` |
| `Pythagorean/CollisionFactoringSynthesis.lean` | `3sum-factoring/FactoringBarrier/Synthesis.lean` |
| `Shared/CollisionSchemeUniversalBarrier.lean` | `3sum-factoring/FactoringBarrier/Universal.lean` |
| (optional) `Pythagorean/FactoringBarriers/{Polynomial,Symmetry,Smoothness,Unification}` | `3sum-factoring/FactoringBarrier/Structural/` — **not needed** for the joint theorem; port only if the project wants the whole barrier suite |

Port friction: Mathlib v4.28.0 → v4.33.1 drift on `Nat.modEq_iff_dvd'`,
`Finset.exists_ne_map_eq_of_card_lt_of_maps_to`, `Function.Embedding.nonempty_of_card_le`,
`Nat.sqrt` lemmas — all likely still present, but each file needs a build pass. Namespaces
(`ThreeSumReveal`, `BirthdayHierarchy`, `CollisionFactoring`, `CollisionBarrier`) should be
kept verbatim so cross-references in comments survive. `scripts/layers.py` must be taught the
new folder's allowed imports.

### Must be ported *into the word-RAM model* (the real work)
1. **Semiprime instance + output convention** — new `Problem` (`Factoring`, §5).
   Nothing in the catalog states anything about programs.
2. **Cost bridge**: catalog cost = `S.card` (a Finset cardinality); model cost = `exec`
   steps. Need the enumerator predicate + a counting lemma (§8, the crux).
3. **Reveal as a program** (for the *upper* bound / success side): `Nat.gcd` must be
   implemented as `List Instr` with a step bound. The machine has **no division or shifts**;
   schoolbook division needs doubling (`1+1`, then repeated `mul`) and gives `O(W²)` steps
   for `W`-bit words — provable but entirely new (~150–300 lines). Not needed for the
   *lower* bound; needed if we want `rsum_factoring_success` as a running-time claim.
4. **Balanced semiprime supply** (§8, L1) — turns cardinality/span bounds into `T(n) ≥ c√n`.

### Missing entirely (no source anywhere)
- Formal statement of **any** fine-grained hypothesis in the target model (formal-math
  declines to define them; we'd add `ThreeSumHypothesis`, and if ever needed `OVHypothesis`).
- **Reduction** fast-collision-factoring ⇒ subquadratic 3SUM/OV (Tier 3). Does not exist;
  direction dubious (§6.2). Do not promise it.
- **Chebyshev/PNT-level prime counting** in Mathlib (blocks the "for all semiprimes ≤ n"
  coverage-bound route; Bertrand *is* available: `Mathlib/NumberTheory/Bertrand.lean`,
  theorem `exists_prime_lt_and_le_two_mul`).
- Any connection between the `√N = 2^{n/2}` scale and surviving hypotheses (OV/SETH speak
  polynomial scales in their own input sizes). Nobody in the literature has such a
  connection either.

---

## 8. Porting plan, file-by-file, with difficulty

Proposed new project `3sum-factoring/` beside `3sum-apsp/` in `anthropics/formal-math`
(following `vp-vnp/` as a template for a minimal project):

| # | File | Content | Source | Difficulty |
|---|---|---|---|---|
| 1 | `3sum-factoring/Statements.lean` | `Factoring` problem, `IsSemiprime`, `ThreeSumHypothesis`, `IsCollisionEnumerator` (hole), Tier-1/2 statements | new, §5 | **Low** for defs; `IsCollisionEnumerator` design = **high-risk** |
| 2 | `3sum-factoring/FactoringBarrier/Reveal.lean` | port `ThreeSumFactorReveal` | catalog | **Low** (1–2 h; API drift only) |
| 3 | `…/Birthday.lean` | port `BirthdayBoundHierarchy` | catalog | **Low** (2–3 h) |
| 4 | `…/Synthesis.lean` | port `CollisionFactoringSynthesis` | catalog | **Low** (imports 2,3) |
| 5 | `…/Universal.lean` | port `CollisionSchemeUniversalBarrier` | catalog | **Low** (2–3 h) |
| 6 | `…/Machine.lean` | enumerator step-count lemma: `IsCollisionEnumerator P C → steps ≥ C.space.card` | new | **Medium–High** (definition + induction on `exec`; the crux) |
| 7 | `…/Semiprime.lean` | L1 balanced semiprime supply via Bertrand | new | **Medium** (sqrt arithmetic; `omega`/`norm_num` heavy) |
| 8 | `…/Transfer.lean` | L2 `T n ≥ c·√n` + `BigO T (1/2-ε)` ⇒ `False` | new | **Medium** (real/nat power arithmetic) |
| 9 | `…/Hypotheses.lean` | L3 `¬ ThreeSumHypothesis` from `EndStatement.Theorem_22_3SUM` | new | **Trivial** (minutes) |
| 10 | `…/Gcd.lean` (optional) | division/gcd program + `O(W²)` step bound in the div-free machine | new | **Medium–High**; only for upper-bound claims |
| 11 | `Challenge/FactoringBarrier.lean`, `Solution/FactoringBarrier.lean`, `comparator-factoringbarrier.json`, entries in `scripts/generate.py` data + `layers.py` | harness | follow `3sum-apsp` exactly | **Low** but fiddly |

Overall estimate: **steps 1–5 + 9 ≈ 2–4 days**; **steps 6–8 (the actual joint theorem)
≈ 1–2 weeks** with real risk of the enumerator definition needing redesign; step 10 optional
+1 week.

### Risks (be honest)
- **Definition risk (dominant):** if `IsCollisionEnumerator` is syntactic, the theorem is
  true but narrow ("programs written in this shape"), and reviewers will say the barrier is
  in the definition. Mitigation: state Tier 1 (pure `Scheme` statements) prominently; they
  are assumption-light.
- **Overclaim risk:** `cost_gt_sqrt` needs structure-blindness (`∀ f`); `Reveals` alone
  gives only the value-span bound. The brief must not conflate them (§4.2).
- **Vacuity risk:** never state the conditional on the 3SUM hypothesis without the
  `¬ThreeSumHypothesis` companion — it is refuted.
- **Version drift:** Lean 4.28 → 4.33 across two repos.
- **Scope creep:** the `Cryptography/FactoringBarriers/` tree (RESEARCH.md 688 KB, 180+
  round notes) is a different track; do not pull it into this project.
- **Unfinished inputs:** `crypto-notes` clone did not complete (§3); `openai/math`'s
  `preprints/` tree not checked out — re-verify both before final claims.

---

## 9. The three concrete next lemmas to prove

1. **`exists_balanced_semiprime` (supply lemma, `…/Semiprime.lean`).**
   `theorem exists_balanced_semiprime (n : ℕ) (hn : 512 ≤ n) :
   ∃ p q : ℕ, p.Prime ∧ q.Prime ∧ q ≤ p ∧ p < 2 * q ∧ n / 4 ≤ p * q ∧ p * q ≤ n`
   — two Bertrand applications (`Nat.exists_prime_lt_and_le_two_mul` in
   `Mathlib/NumberTheory/Bertrand.lean`) at `x = ⌊√(n/4)⌋`, plus `Nat.sqrt` arithmetic.
   *Why first:* it is the only bridge from "the scheme needs `> √N` search points for each
   instance" to "`T(n) ≥ c√n` for all large `n`" — i.e., the step where a cardinality bound
   becomes a running-time statement. Everything else in Tier 2 is dead without it.
2. **`no_subroot_of_sqrt_lower` (transfer lemma, `…/Transfer.lean`).**
   `theorem no_subroot_of_sqrt_lower {T : ℕ → ℕ} {c : ℝ} (hc : 0 < c)
   (h : ∀ n ≥ n₀, c * Real.sqrt n ≤ T n) :
   ¬ BigO T (1/2 - ε)` for every rational `ε` with `0 < ε` — i.e. a `Θ(√n)` step lower bound
   contradicts `BigO T (1/2 - ε)` (`T n ^ (1/2-ε).den ≤ K * n ^ (1/2-ε).num` ⇒
   `T n ≤ K' n^{1/2-ε}` ⇒ `c√n ≤ K' n^{1/2-ε}` fails for large `n`).
   *Why second:* combined with L1 and the enumerator count lemma it turns the catalog's
   `cost_gt_sqrt`/`rsum_needs_both_barriers` into the headline theorem
   `¬ Factoring.SolvedInTime (1/2 - ε)` for the class. Medium difficulty: rational exponent
   bookkeeping + real arithmetic.
3. **`threeSumHypothesis_refuted` (vacuity pin, `…/Hypotheses.lean`).**
   `theorem threeSumHypothesis_refuted : ¬ ThreeSumHypothesis` from
   `EndStatement.Theorem_22_3SUM : ThreeSum.SolvedInTime 1.9992` by instantiating
   `ε = 0.0008 = 2 - 1.9992` (`norm_num` on `Rat`; if `Rat` literals are awkward, restate
   `ThreeSumHypothesis` with `ℝ` exponents over `PaperStatements.SolvedInTime`).
   *Why third:* it is ~3 lines, it machine-checks the §6.3 claim inside the target repo
   (which by design has no hypothesis statements), and it protects every future conditional
   we write from silently resting on a refuted assumption.

**Then (the crux, not a lemma but a design task):** choose and justify the
`IsCollisionEnumerator` predicate (recommend the trace-based candidate (c), §5) and prove
`steps ≥ C.space.card` for it — that single lemma is the whole porting effort.

---

## 10. Honest weaknesses of this brief

- `crypto-notes` was never read (clone unfinished); `openai/math`'s `preprints/` PDFs were
  not grepped (only the complete `CONTENTS.md` manuscript map). Both checked and reported
  as-is rather than assumed.
- The Tier-2 statement's feasibility hinges on a definition (`IsCollisionEnumerator`) that
  I have *sketched*, not designed; the induction may not go through as imagined. This is
  flagged as the dominant risk, not glossed over.
- The literature claims rest on websearch results in this session (arXiv 2610.06783,
  2610.42012, 2610.17420, 2611.00388, Wikipedia's 3SUM entry, qed.bot, the CRYPTO'19-line
  paper). They were cross-checked across multiple independent hits, but no claim here has
  been re-read from the primary PDFs.
- "button-up security" could not be identified (§6.5) — one item of the requested novelty
  check is unresolved pending user clarification.
- I did not attempt to build either project; all "difficulty" numbers are estimates from
  reading, not from timed attempts.

---

## 11. Cross-links to `anthropics/crypto-notes`

Repo: `/tmp/opencode/crypto-notes/` (fully cloned during this session; ~224 notes under
`notes/`, each with `README.md`, most with a `lean/` formalization). Four notes bear
directly on this brief. Exact paths and statements:

### 11.1 `notes/000187-3sum-worst-to-average/README.md` — worst-case→average-case for 3SUM
- **Theorem (as stated in the README):** "If an algorithm running in time `n^{2−ε}` finds a
  triple in a random list even one time in a thousand, then every list of `n` polynomially
  bounded integers can be solved in time about `n^{2−ε/6}`." (Random list = entries uniform
  in `[−n³, n³]`, success prob ≥ 1/1000.)
- **Method:** mask the input with random copies (each mask shortens strings by a bit),
  **count** total solutions across copies by FFT (counting, not finding), **subtract** the
  solutions the average-case solver found on the masked copies; residual = input's solutions.
  Saving loss `ε/6` (half to extra copies, third from running the solver on `n^{1/3}`-sized
  pieces). A companion APSP reduction is also included.
- **`lean/` folder:** "proves both reductions in Lean with Mathlib, **down to the steps of a
  program and the gates of a circuit**", trusting only a matrix-multiplication bound (for the
  graph version). — This is the closest existing model of how a reduction *in the word-RAM /
  step-count style of formal-math* is written; cite it as the template for any Tier-3
  reduction proof.
- **Explicitly tracks the refutation:** "for each step down in the worst-case exponent, our
  lower bound for random lists drops six steps; if the worst case ever falls to about
  `n^{1.83}`, the bound will be linear and therefore trivial."

**Assessment against our conditional √N collision-factoring theorem (the requested verdict):**
- *(a) Does the worst-to-average reduction transfer to the mod-p collision setting
  (lists = residues mod p, solutions reveal factors)?* Not directly, for three structural
  reasons:
  1. **Amplitude barrier.** The reduction's engine is a *counting identity*: total solutions
     over masked copies = input solutions + solver-found ones. In our setting only
     *nontrivial* collisions (different integer sums, span `≥ p`,
     `CollisionFactoring.span_barrier`) reveal a factor — but the count-and-subtract identity
     counts *all* residue collisions, and `all_collisions_trivial_of_small` says the
     counted ones may carry zero arithmetic information. Masking changes integer sums, so
     "solutions of the masked instance" are not closed under the reveal mechanism. Fixing
     this needs a weighted/annotated counting identity that tracks integer-sum differences —
     new work, not a port.
  2. **Search vs decision.** 000187 transfers a *decision* solver (find a zero triple);
     our target outputs a *factor* via gcd. The subtraction argument would give existence of
     a nontrivial collision, then the reveal lemma converts it (`threeSum_reveal_or_equal`) —
     fine as far as it goes, but only after (1) is solved.
  3. **Domain.** The reduction masks bit-strings/XOR (then returns to integers via digit
     vectors and carry patterns). Our instances are residues mod an *unknown* prime `p` of a
     given modulus `N` — a random mask does not preserve `p ∣ ·` structure unless `p` is
     already known (circular).
- *(b) Ready-made tool, or a signal to state the theorem average-case-first?* **Neither,
  today.** It is not a ready-made tool (obstacles 1–3). And it does *not* argue for an
  average-case-first statement: our Tier-1/Tier-2 barrier is **worst-case,
  class-restricted, unconditional** — reformulating it average-case would *weaken* it and
  import a hardness assumption (random-residue-list collisions) that nobody has stated or
  needs. **Verdict: keep the Challenge statement worst-case-first; cite 000187 only as
  (i) the template for step-level reduction proofs and (ii) the bridge that would be needed
  if a future Tier-3 ever rests on average-case hypotheses.** If anything, 000187 shows how
  much machinery a reduction costs — reinforcing the recommendation not to build Tier 3 now.

### 11.2 `notes/000182-polynomial-factoring-under-grh/README.md` — polynomial, not integer
- **Theorem:** under GRH, a degree-`n` polynomial over `F_q` factors deterministically in
  `n^{O(log log n)} (log q)^{O(1)}` (Evdokimov-style root-halving + class-squaring).
- **Cross-link to openai/math:** the README references "an OpenAI preprint … Jacobians of
  curves … polynomial time given small auxiliary primes" — plausibly the openai/math result
  at `CONTENTS.md` ~line 3445 / family **142 "Deterministic polynomial factorization over
  prime fields"** (unverified; flag, don't assert).
- **Distinguish explicitly:** this is **POLYNOMIAL factoring over finite fields** — no
  bearing on INTEGER-factoring lower bounds. Every novelty claim in this project must say
  "integer factoring" to avoid overclaiming.
- **Related technique, not a threat:** 000182's core move — gcd queries that *separate
  roots* to peel off factors — is structurally the same primitive as our factor-reveal-by-gcd
  (`gcd_eq_prime_of_dvd_of_lt`). Same technique family, different problem; cite as adjacent,
  not as prior art against novelty.

### 11.3 `notes/000137-collisions-unlikely-np-hard/README.md` — barrier-methodology precedent
- **Theorem:** "the polynomial hierarchy would collapse if even one hash function had a
  reduction from satisfiability" to collision-finding (adaptive reductions, Arthur–Merlin;
  extends Haitner–Mahmoody–Xiao's constant-round result). Proved in Lean in `lean/` down to
  the hierarchy collapse.
- **Positioning value:** this is the established crypto-theory genre of *conditional
  non-reducibility* ("this reduction cannot exist unless PH collapses"). Our Tier-1/Tier-2
  result is the mirror-image genre: a *positive, class-restricted conditional hardness*
  statement ("within the enumerator class, `√N` is forced"). Cite 000137 in the novelty
  section as methodological precedent for stating such barriers honestly with their
  hypotheses exposed — same flavor, opposite polarity.

### 11.4 `notes/000076-merkle-puzzles-from-3sum-apsp/README.md` — surviving intermediate
exponents (already summarized in §3). Relevance here: it keeps using **worst-case 3SUM
hardness at `τ ∈ [1.75, 2]`** (e.g. `N^{1.9}`) *after* the refutation, because the refutation
only pushed the best exponent to ~1.921. If a Tier-3 conditional is ever wanted, the honest
anchors are these **intermediate-exponent hypotheses** (or OV/SETH/3SUM-Indexing per Tomar
arXiv:2611.00388) — never the full 3SUM hypothesis, which is refuted (§6.3).

### 11.5 `notes/000213-additive-basis-conjecture-proof/README.md` — additive-combinatorics
neighbor. **Theorem:** every vector of `Z_p^n` is a subset sum of any `2(p−1)` bases
(Jaeger–Linial–Payan–Tarsi conjecture, proved; Lean-formalized; method: vanishing products /
periods, Olson's lemma). Adjacent to the catalog's sumset material (`sumSet`,
`BirthdayBoundHierarchy`) — the "vanishing product reveals period" device is a structural
cousin of detecting `Σu ≡ Σv (mod p)` — but it is a *combinatorial existence* result with no
complexity content: **not a threat to novelty; a citation for related work.**

### 11.6 Updated novelty verdict (incorporating §6 and §11)
1. **Verified by grep of `openai/math` `CONTENTS.md`: no 3SUM/fine-grained family and no
   integer-factoring complexity result exists there; closest neighbours are 013/007/102
   (plus 138/142/279 and the `F_p[x]` item at ~line 3445, which is polynomial factoring) —
   the conditional √N collision-factoring theorem appears genuinely unclaimed.**
2. **`crypto-notes` adds no competing claim:** its ~224 notes contain nothing on
   integer-factoring lower bounds or collision-factoring (grep-verified across `notes/`);
   its 3SUM notes (000076, 000187) *consume* 3SUM hardness as a hypothesis and openly track
   its erosion — they are customers of, not competitors to, a hardness theorem like ours.
3. **The novelty that survives scrutiny is narrow and specific:** an unconditional,
   class-restricted `√N` barrier *transported into formal-math's word-RAM model* (Tiers 1+2),
   plus the machine-checked refutation pin (L3). Not "3SUM-hardness of factoring" (unclaimed
   because structurally dubious, §4.1), not an average-case theorem (000187 shows the
   price), not anything touching polynomial factoring (§11.2).
