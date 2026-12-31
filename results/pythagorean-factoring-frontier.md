# Pythagorean triplets and integer factoring — honest frontier assessment

**Question:** can Pythagorean-triplet structures (Berggren/Barning–Hall trees, Euclid
parameterization, Lorentz-form matrices) help factor large integers in a better complexity
class than known algorithms?
**Answer: No.** And the user's own catalog already contains the reasons. **Full brief:**
`../briefs/06-pythagorean-factoring-frontier.md` (457 lines).

---

## 1. What is actually proved in the catalog (the barrier suite)

### The four barrier groups (`~/lean/Catalog/Pythagorean/FactoringBarriers/`)

**Barrier I — algebraic (`PolynomialBarrier.lean`)**
- `IsDistinctSemiprime`, `polyWitness`, `Splits`, `revealedPrimes`.
- `eval_sub_eval_zero_dvd`, `polyBarrier_dvd_iff`, `polyWitness_eq_gcd_const`:
  a polynomial invariant of `N` can only reveal a factor through its gcd with `N`.
- `no_universal_polynomial_witness`, `no_universal_family_witness`,
  `no_residue_adaptive_witness`.
- Scope (`SmoothnessEscape.lean`): `pollard_splits`, `pollard_fixed_exponent_eq_polyWitness`,
  `no_universal_fixed_exponent_pollard` — fixed-exponent Pollard `p−1` is a polynomial
  witness; only growing exponents escape.

**Barrier II — symmetry (`SymmetryBarrier.lean`)**
- `ComputableFromProduct`, `computableFromProduct_iff_symmetric` (sharp dichotomy:
  a function of `{p,q}` computable from the product must be symmetric).
- `prime_gap_not_computable`, `first_factor_not_computable`, `antisymmetric_not_computable`.
- So any asymmetric information (which factor is smaller, gaps, etc.) cannot be read off.

**Barrier III — analytic (`HolomorphicRigidity.lean`)**
- `entire_dslope`, `entire_factor_of_zero`, `entire_factor_of_two_zeros`,
  `zeroSet_countable`, `zeroSet_volume_zero`, `random_search_misses_zeroSet`,
  `holomorphic_rigidity_barrier`.
- A holomorphic/analytic search device whose zeros are prescribed by primes has a countable
  zero set of measure zero: random or grid search misses it.

**Barrier IV — de-quantization (`Dequant/`)**
- `OrderToFactor.lean`: `factor_of_nontrivial_sqrt`, `order_finding_splits`,
  `farey_separation`, `order_determined_by_approx`.
- `ProbeComplexity.lean`: `probe_query_lower_bound`, `aliasing_halves_information`.
- `TotalVariation.lean`: `DistOn`, `tv`, `tv_ge_event`, `tv_triangle`, `exists_far_candidate`.
- `CombDistance.lean`: `peaks_inter`, `tv_comb_comb`, `sampler_far_from_one_of_two`.
- `CombSpectrum.lean` / `Frontier.lean`: `sampled_frequency_yields_factor`,
  `dequantization_frontier_closed`.

**Unification (`Unification.lean`)**: `prime_root_mem_revealedPrimes`,
`device_size_lower_bound`, `card_prime_roots_le_log`, `polyWitness_computableFromProduct`,
`polyWitness_ne_min`, `min_passes_symmetry_barrier`, `three_barriers`.

### The collision / sumset barriers — where the `√N` lives

`Shared/ThreeSumFactorReveal.lean`:
- `gcd_eq_prime_of_dvd_of_lt` — reveal lemma: `0 < s < p·q` and `p ∣ s` ⇒ `gcd s (p·q) = p`.
- `threeSum_gcd_reveal`, `sumFinset_gcd_reveal`, `collision_gcd_reveal`,
  `sumset_collision_reveal`, `threeSum_reveal_or_equal`, `not_dvd_both_of_lt`.

`Shared/BirthdayBoundHierarchy.lean`:
- `exists_collision_of_card_lt`, `exists_injOn_of_card_le`,
  `collision_threshold_iff` / `collision_threshold_eq_succ` (collision guaranteed iff
  `p < |S|`; threshold independent of arity), `tupleSpace`, `card_tupleSpace`,
  `exists_tuple_sum_collision`, `rsum_adversary`,
  `sqrt_le_of_semiprime`, `cost_gt_sqrt`, `tuple_scheme_cost_gt_sqrt` (the `√N` barrier),
  `storage_monotone`, `cube_threshold_997`, `square_threshold_997`, `exponent_gap_997`.

`Pythagorean/CollisionFactoringSynthesis.lean`:
- `sumset_card_le_amplitude` (amplitude barrier `|sumSet r A| ≤ r·M + 1`),
  `all_collisions_trivial_of_small` (if `r·M < p`, every modular collision is trivial),
  `rsum_factoring_success` (master theorem), `threeSum_factoring_success`,
  `span_barrier`, `span_ge_of_useful_collision`, `rsum_needs_both_barriers`,
  `threeSum_barriers`.
  (Copies in `NumberTheory/`, `Physics/`, `Probability/`, `Applications/`, `Geometry/`.)

`Shared/CollisionSchemeUniversalBarrier.lean`:
- `structure Scheme (α)` (`space : Finset α`, `val : α → ℕ`), `Reveals C N f`,
  `reveals_le_span`, `reveals_sqrt_barrier` (`q ≤ p`, `Reveals C (p*q) p` ⇒ some difference
  `≥ √(p·q)`), `no_reveal_of_values_small`, `scheme_reveals_few_primes`,
  `scheme_space_lower_bound` (`k ≥ √(T / log_P B)`).

`Pythagorean/FactoringBarriers/LabNotes.lean` and `Cryptography/FactoringBarriers/` hold
a separate, larger research track.

## 2. Why a complexity-class improvement fails — three independent reasons

1. **Polynomial invariants are provably useless** (`polyWitness_eq_gcd_const`).
2. **Collision reveals need `> √N` tuples and a span `≥ p`**
   (`tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`).
3. **The Berggren tree is an information-neutral re-encoding of `p`**
   (`node_ratio_identity`, `ratio_is_sufficient_statistic`, `word_recovers_factorization`);
   its walk is Fermat's `Θ(√N)` search in ternary clothing (`3^k` sparsity is cosmetic).

Plus the general soundness point: **GNFS runs in `2^{Õ(n^{1/3})} ≪ 2^{n/2}` for an n-bit
semiprime** — so any statement ruling out `o(2^{n/2})` for *general* factoring is **false**.
Any `√N` barrier must be class-restricted (see `collision-factoring-barrier.md`).

## 3. Regimes where a tree method provably beats ECM/QS/NFS?

None found. Structured inputs (near-squares → Fermat; SNFS-friendly forms) are known
special-purpose algorithms; no Berggren-tree regime improves the asymptotic class.
Best honest wins: constants inside `L[1/2]`/`L[1/3]` families (e.g. the catalog's
`qs_congruence_of_squares` gives `|A|+1` relations accounting), and the `Model Theorem`
below.

## 4. Critical assessment of "Pythagorean Cosmos" (Paul Klemstine)

Claims reviewed: IOF energy descent `E(k)=(N−2k)²`; "CFRAC ↔ tree equivalence";
"factoring ↔ BSD Turing-equivalence".
- **IOF descent** is vacuous as a speedup: `E` is just the distance from `N` to the nearest
  even-square-root candidate — Fermat's search.
- **CFRAC ↔ tree** is a re-labelling (information-neutral re-encoding), so it transfers no
  complexity class.
- **BSD ⇒ factoring in P** would require an efficient rank oracle, which BSD does not
  supply.
- Literature: no published Berggren/Barning–Hall tree *searches* for factoring (three
  independent indexes). The Pythagorean-factoring literature that exists (Overmars &
  Venkatraman 2019–2024) is sums-of-squares/quadruples/continued fractions and none is a
  break. Formalizing a no-go suite for the tree is therefore *not* redundant.

## 5. What `openai/math` and `anthropics/crypto-notes` contain (and don't)

- **`openai/math`** (`CONTENTS.md`, 9621 lines, 382 families; 473 ComparatorChallenges):
  **no integer-factoring complexity result.** The only "factorization" family is
  polynomial factorization over `F_p[x]` (dense polynomials, uniform poly-time using Hecke
  zero-free theorems — *polynomial*, not integer). Its only integer-factoring item is
  `ExactQuantumFactoring` (fixed finite 20-gate set: not/cnot/toffoli/hadamard/phase;
  polynomial gate/ancilla count; probability exactly 1; quantum model — not classical
  complexity). The challenge file is `sorry`; expected solution
  `OAI.Computability.QuantumFactoring.Main`.
- Also relevant: family 011 (Ford–Konyagin–Luca: factor statistics of `p−1`), 013 (Ostmann
  inverse Goldbach), 003 (zero-free `Re>7/8`), 090/092 (lattice covering), 386 (BSD).
- **`anthropics/crypto-notes`** (224 notes): no integer-factoring complexity result.
  `000182-polynomial-factoring-under-grh` is polynomial factoring over `F_q`
  (`n^{O(log log n)}` under GRH). `000137-collisions-unlikely-np-hard` is a barrier-methodology
  precedent (PH collapse). `000187-3sum-worst-to-average` is the 3SUM reduction note.
- **Verified complexity facts** (literature): trial division `O(√N)`; Fermat `O(N^{1/4})`
  worst case; ECM `exp(√(2 log p log log p))` heuristic; QS/NFS `L_n[1/2]`, `L_n[1/3]`; no
  known polynomial-time classical factoring; no proven superlinear unconditional lower
  bound for factoring.

## 6. Conclusion in tiers

### (A) What CANNOT be achieved
- A complexity-class improvement for integer factoring via Pythagorean-tree structure.
- Claims to the contrary fail on the three barriers above; the IOF/CFRAC/BSD claims do not
  overcome them.

### (B) What is realistically achievable and novel
- **B1 Formalized no-go suite** for the tree specifically (not in the literature).
- **B2 The Model Theorem:** a *Pythagorean reveal walk* — `state_{k+1}` from `N, state_≤k`
  in poly(log N); success = produced `0 < s < N` with `p ∣ s` (the catalog's already-proven
  criterion) — has the same `Θ(√N)` step complexity as the Fermat walk; the ternary
  branching is asymptotically cosmetic.
- **B3 Structured-input statements** and **B4 constant-level improvements** inside `L[1/2]`
  (e.g. `qs_congruence_of_squares`).

### (C) The single most promising honest research direction
**Formalize the circularity "tree walk = Fermat in disguise, and Fermat is `≥ √N`" in a
stated cost model, fused with the proven collision bound** — a single "no-go suite for
Pythagorean factoring", machine-checked.

Concretely, in dependency order:
1. **State the model** (Pythagorean reveal walk as above; success criterion is
   `gcd_eq_prime_of_dvd_of_lt`).
2. **Prove the span lemma for walks** — extend `span_barrier` from "all produced values lie
   in an interval of length `p`" to "adaptively chosen values of a poly-per-step walk with
   no `N`-tuned invariant lie in such an interval unless `≥ √N` distinct labels are
   visited". Uses `node_ratio_identity` and `word_recovers_factorization`.
3. **Corollary:** Berggren-tree walk and Fermat walk have the same `Θ(√N)` step complexity
   in this model (`3^k` sparsity made precise; empirical seed `p = 65537`, depth `32768`).
4. **Publish alongside** `rsum_needs_both_barriers` and `polyWitness_eq_gcd_const` as a
   single no-go suite with sharpness boundaries stated.

### One-paragraph answer
No: Pythagorean-triplet structures do not factor large integers in a better complexity
class than known algorithms, and the user's catalog already contains the reasons: a fixed
polynomial invariant of `N` is provably worthless; a collision-based reveal needs `> √N`
tuples spanning `≥ p`; the Berggren tree is provably an information-neutral re-encoding of
`p`; its walk is Fermat's `Θ(√N)` search in ternary clothing. What is achievable and novel
is the formalization of that last sentence in a stated cost model, published with the
already machine-checked barrier suite, plus honest structured-input and constant-level
wins. Neither OpenAI's 382-family catalogue nor Anthropic's 224 crypto notes contains an
integer-factoring complexity result — the frontier is unoccupied because it is hard, and
the honest move is to own the no-go theorem.
