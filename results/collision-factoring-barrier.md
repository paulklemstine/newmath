# Collision factoring barrier — 3SUM–factoring synthesis

**Full brief:** `../briefs/01-3sum-factoring.md` (778 lines, includes full inventories,
literature check, porting plan).
**Related:** `rosetta-three-languages.md`, `pythagorean-factoring-frontier.md`.

---

## 1. The original ask and the 2026 twist

Asked: a conditional fine-grained theorem "any factoring algorithm whose core primitive is
r-SUM/collision detection mod `p` cannot factor an n-bit semiprime in `o(√N)` steps unless
3SUM fails", built on `anthropics/formal-math`'s `3sum-apsp` (which formalizes Alman–
Vassilevska Williams, arXiv:2610.06783: 3SUM in `n^{1.9992}`, APSP in `n^{2.99942}`).

**The 3SUM hypothesis was refuted in October 2026 by the very paper `3sum-apsp`
formalizes.** The formal-math README says the hypotheses the paper calls *refuted* (3SUM,
APSP, Exact Triangle, k-Clique, and others) are not defined in the repo. A conditional whose
antecedent is false is vacuous. One can even machine-check the refutation inside their
machine: from their `Theorem_22_3SUM : ThreeSum.SolvedInTime 1.9992` one gets
`¬ ThreeSumHypothesis` in ~3 lines (with `ε = 0.0008`).

**What survives** is an *unconditional, class-restricted* barrier. Class restriction is
essential, not cosmetic: GNFS runs in `2^{Õ(n^{1/3})} ≪ 2^{n/2}` for an n-bit semiprime, so
any statement ruling out `o(2^{n/2})` for *general* factoring would be **false**.

## 2. What the catalog proves (unconditional barrier)

### Core files (all sorry-free)
- `Shared/ThreeSumFactorReveal.lean` — namespace `ThreeSumReveal`.
  `gcd_eq_prime_of_dvd_of_lt` (`0 < s < p*q`, `p ∣ s` ⇒ `gcd s (p*q) = p`; no side
  condition `¬ q ∣ s` needed), `threeSum_gcd_reveal`, `sumFinset_gcd_reveal` (r-sum),
  `collision_gcd_reveal`, `sumset_collision_reveal`, `threeSum_reveal_or_equal`.
- `Shared/BirthdayBoundHierarchy.lean` — `exists_collision_of_card_lt`,
  `exists_injOn_of_card_le`, `collision_threshold_iff` (guaranteed collision ⇔ `p < |S|`,
  arity-independent threshold `p+1`), `tupleSpace`, `card_tupleSpace` (`|A|^r`),
  `exists_tuple_sum_collision`, `sqrt_le_of_semiprime`, `cost_gt_sqrt`,
  `tuple_scheme_cost_gt_sqrt` (`√N` barrier), `cube_threshold_997`, `square_threshold_997`,
  `exponent_gap_997`.
- `Pythagorean/CollisionFactoringSynthesis.lean` — `sumset_card_le_amplitude`
  (`|sumSet r A| ≤ r*M + 1`), `all_collisions_trivial_of_small` (`r*M < p` ⇒ all
  collisions trivial), **`rsum_factoring_success`** (master theorem), `threeSum_factoring_success`,
  `span_barrier`, `span_ge_of_useful_collision`, **`rsum_needs_both_barriers`**
  (necessity: `p ≤ r*M` and `√(p·q) < |A|^r`), `threeSum_barriers`.
  (Byte-identical copies in `Pythagorean/`, `Physics/`; import-path diff in `NumberTheory/`;
  further copies elsewhere; port from `Pythagorean/`.)
- `Shared/CollisionSchemeUniversalBarrier.lean` — abstraction closest to a word-RAM
  statement: `structure Scheme (α)` (`space : Finset α`, `val : α → ℕ`), `diffs`,
  `Reveals C N f`, `reveals_le_span`, **`reveals_sqrt_barrier`** (`q ≤ p`, `Reveals C (p*q) p`
  ⇒ `∃ d ∈ diffs C, √(p*q) ≤ d`), `no_reveal_of_values_small`,
  `scheme_reveals_few_primes`, `scheme_space_lower_bound` (`k ≥ √(T / log_P B)`).

### What `formal-math/3sum-apsp` looks like (target model)
Lean v4.33.1 / Mathlib v4.33.1; `EndStatement` machine for word-RAM (`Problem`,
`SolvedInTime`, `BigO`, `ThreeSum.SolvedInTime`, `Theorem_22_3SUM`,
`SolvedInLittleOTime`); layout `Statements.lean` / `Challenge/` / `Solution/` /
comparator JSON; `ConditionalTimes/` states conditional lemmas as hypotheses.

## 3. The honest joint result — three tiers

| Tier | Statement | Status |
|---|---|---|
| 1 | `span_barrier_wordRAM` — catalog barrier restated in formal-math's word-RAM (`CollisionBarrier.reveals_sqrt_barrier`) | port only (one-liner from ported lemma) |
| 2 ⭐ | **`collision_factoring_not_subroot`** — "no collision-enumerator program factors in `SolvedInTime (1/2 − ε)`" | the deliverable: one new definition (`IsCollisionEnumerator`) + ~3 bridge lemmas |
| 3 | conditional on a *surviving* hypothesis (e.g. OV); reduction does not exist and the 3SUM direction is dubious | park |

The Tier-2 statement's feasibility hinges on the definition of `IsCollisionEnumerator`.
Recommended candidate (c) trace-based: a program *enumerates* a scheme if its run visits
every point of `C.space` and its verdict depends on the modulus only through values read;
then `steps ≥ trace length ≥ |C.space|` follows by counting. Candidates (a) semantic, (b)
syntactic (induction on `exec`) also sketched in the brief.

### Lean-shaped sketch (target: new folder `3sum-factoring/` importing `EndStatement`)

```lean
import EndStatement
import Mathlib

namespace FactoringBarrier
open EndStatement

def IsSemiprime (N : ℕ) : Prop :=
  ∃ p q, p.Prime ∧ q.Prime ∧ q ≤ p ∧ N = p * q

/-- Size parameter = the modulus itself (`Instance n` = semiprimes `N ≤ n`). -/
def Factoring : Problem where
  Instance n := {N : ℕ // N ≤ n ∧ IsSemiprime N}
  input x := [x.val]
  output {n} x out := ∃ d : ℕ, 1 < d ∧ d < x.val ∧ d ∣ x.val

/-- Tier 1: catalog barrier restated about the word-RAM. -/
theorem span_barrier_wordRAM (α : Type) (C : CollisionBarrier.Scheme α) {p q : ℕ}
    (hqp : q ≤ p) (h : CollisionBarrier.Reveals C (p*q) p) :
    ∃ d ∈ CollisionBarrier.diffs C, Nat.sqrt (p*q) ≤ d :=
  CollisionBarrier.reveals_sqrt_barrier hqp h

/-- Tier 2: the deliverable. -/
theorem collision_factoring_not_subroot
    {P : List Instr} (h : IsCollisionEnumerator P) :
    ∀ ε : Rat, 0 < ε → ¬ (fun _ => Factoring).SolvedInTime (1/2 - ε) := by
  sorry

/-- Tier 3: only if a reduction to a surviving hypothesis appears. -/
def OVHypothesis : Prop := sorry
def CollisionFactoringReduction : Prop :=
  ∀ ε : Rat, 0 < ε → Factoring.SolvedInTime (1/2 - ε) → OVHypothesis → False
```

Notes: `Factoring.SolvedInTime (1/2 − ε)` with `BigO T (1/2 − ε)` means
`T n ≤ K·n^{1/2−ε}` for large `n`; the literal "little-o" form is available via
`PaperStatements.SolvedInLittleOTime` / `Tendsto (fun n => T n / √n) atTop (nhds 0)`.
Do **not** encode the input as an n-bit string: then cells hold only `n^{O(1)}`-magnitude
numbers and `N` cannot be assembled in `O(log n)` bits. Use the value `N ≤ n` encoding.

## 4. Gap analysis and porting plan

| Layer | Exists? | Action |
|---|---|---|
| 4 core catalog files (`ThreeSumFactorReveal`, `BirthdayBoundHierarchy`, `CollisionFactoringSynthesis`, `CollisionSchemeUniversalBarrier`) | yes, sorry-free, pure `ℕ`/`Finset` | port to v4.33.1 (mostly mechanical; small `simp`/API drift) |
| `FactoringBarriers/` structural suite (Polynomial/Symmetry/Smoothness/Holomorphic/Unification) | yes | optional; not needed for the joint theorem |
| `EndStatement` model (`Problem`, `SolvedInTime`, `ThreeSum`) | in `3sum-apsp` | import |
| semiprime instance + `IsCollisionEnumerator` + step counting | **missing** | design; trace-based recommended |
| `exists_balanced_semiprime` | missing | new (Bertrand ×2) |
| `no_subroot_of_sqrt_lower` | missing | new (transfer) |
| `threeSumHypothesis_refuted` | derivable from `Theorem_22_3SUM` | new, ~3 lines |

## 5. Next three lemmas

1. **`exists_balanced_semiprime`** (supply lemma; the only bridge from "needs > √N search
   points per instance" to "`T(n) ≥ c√n` for all large `n`"; everything else in Tier 2 is
   dead without it):
   ```lean
   theorem exists_balanced_semiprime (n : ℕ) (hn : 512 ≤ n) :
       ∃ p q : ℕ, p.Prime ∧ q.Prime ∧ q ≤ p ∧ p < 2 * q ∧ n / 4 ≤ p * q ∧ p * q ≤ n
   ```
   Two applications of `Nat.exists_prime_lt_and_le_two_mul` (Bertrand) at `x = ⌊√(n/4)⌋`.
2. **`no_subroot_of_sqrt_lower`** (transfer):
   ```lean
   theorem no_subroot_of_sqrt_lower {T : ℕ → ℕ} {c : ℝ} (hc : 0 < c)
       (h : ∀ n ≥ n₀, c * Real.sqrt n ≤ T n) :
       ¬ BigO T (1/2 - ε)
   ```
   for every rational `ε` with `0 < ε`.
3. **`threeSumHypothesis_refuted`** (vacuity pin):
   ```lean
   theorem threeSumHypothesis_refuted : ¬ ThreeSumHypothesis
   ```
   from `EndStatement.Theorem_22_3SUM : ThreeSum.SolvedInTime 1.9992`, instantiating
   `ε = 0.0008 = 2 − 1.9992`.

**Then the crux (design task):** choose and justify `IsCollisionEnumerator` (trace-based
recommended) and prove `steps ≥ C.space.card` for it.

## 6. Novelty check (2026-12-29)

- No literature hit for "3SUM-hardness of factoring" or conditional `√N` lower bounds for
  modular-collision factoring. The known literature connections run the *opposite* way
  (SUM-type hypotheses ⇒ factoring *easy*: CRYPTO'19 "Fine-Grained Complexity in a World
  without Cryptography" line).
- `openai/math` `CONTENTS.md`: **no 3SUM/fine-grained family and no integer-factoring
  complexity family** (verified by grep). Neighbours: 013 Ostmann inverse Goldbach, 007
  Elliott–Chowla correlations, 102 UGC, 138/142/279; the only "factorization" hit is
  polynomial factorization over `F_p[x]` (explicitly *polynomial*, not integer).
- `crypto-notes`:
  - `notes/000187-3sum-worst-to-average/README.md` — worst-to-average reduction for 3SUM
    (`n^{2−ε}` random-list solver ⇒ `n^{2−ε/6}` worst-case). **Not** directly transferable:
    the amplitude barrier breaks the counting identity (only nontrivial collisions reveal),
    search-vs-decision gap, and random masks do not preserve `p ∣ ·` for unknown `p`.
    Recommendation: keep the Challenge **worst-case-first**; cite 000187 as the step-level
    reduction template only.
  - `notes/000182-polynomial-factoring-under-grh/README.md` — polynomial over `F_q` under
    GRH; distinct from integer factoring; root-separation via gcd is a related technique
    (not a novelty threat).
  - `notes/000137-collisions-unlikely-np-hard/README.md` — collisions not NP-hard unless
    PH collapses; precedent for conditional non-reducibility analogues.
  - `notes/000076-merkle-puzzles-from-3sum-apsp/` — surviving 3SUM exponents `τ ∈ [1.75, 2]`
    as honest Tier-3 anchors.
  - `notes/000213-additive-basis-conjecture-proof/` — adjacent additive combinatorics.

## 7. Honest weaknesses from the brief

- Tier-2 feasibility hinges on a definition (`IsCollisionEnumerator`) that is sketched, not
  designed; the induction may not go through as imagined.
- Literature claims rest on websearch cross-checks, not primary-PDF re-reads.
- "button-up security" could not be identified.
- No builds attempted; difficulty estimates are from reading.
