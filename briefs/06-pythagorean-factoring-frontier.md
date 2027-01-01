# Research Brief 06 — Pythagorean-triplet structures and integer factoring: an honest frontier assessment

**Core question.** Can Pythagorean-triplet structures (Berggren / Barning–Hall trees, Euclid's parameterization, Lorentz-form matrices) factor large integers in a **better complexity class** than known algorithms?

**Verdict up front (tier summary):**

- **(A) Cannot be achieved:** a complexity-class improvement for *general* integer factoring from Pythagorean-tree structure. The user's own catalog already contains the reasons, and two of them are machine-checked theorems, not heuristics. Every published "Pythagorean factoring" route found in the literature is a rediscovery of Fermat / sums-of-squares / CFRAC and is NFS-dominated by 10²⁰⁰+.
- **(B) Realistically achievable and novel:** formalized no-go theorems (several already exist and are sorry-free); provable wins on *structured* inputs (near-square, SNFS-shaped, `p−1`-smooth, `p ≡ 1 mod 4` sums-of-squares); and — the single best open target — a **fine-grained, model-conditional "tree walk needs ≥ √N steps" theorem**, which the catalog *argues* but does not yet *prove*.
- **(C) Most promising direction:** formalize the §4f circularity argument (Berggren-tree walk ≡ Fermat walk, information-neutral on prefixes) as a Lean theorem in a stated cost model, and pair it with the already-proven `rsum_needs_both_barriers` to close the last un-formalized gap between "collision schemes" and "tree walks".

---

## 0. Method, scope, and evidence classes used

Hypothesis → evidence → test → conclusion, as requested. Every claim below is tagged:

| Tag | Meaning |
|---|---|
| **[LP]** | Lean-proven in `/home/raver1975/lean/Catalog` (grep found no `sorry`/`admit`/`axiom`; **build not re-run in this session** — see §6) |
| **[PROSE]** | Asserted in the catalog's own prose/markdown research log, with measurements, but **not** a machine-checked theorem |
| **[LIT]** | Verified against an external source this session (websearch / cloned repo) |
| **[UNVER]** | External claim seen but **not** verified; do not build on it |

Primary sources read this session:

- `/home/raver1975/lean/Catalog/Pythagorean/FactoringBarriers/` — all 6 top-level files + all 8 `Dequant/` files.
- `/home/raver1975/lean/Catalog/Pythagorean/CollisionFactoringSynthesis.lean`, `Shared/ThreeSumFactorReveal.lean`, `Shared/BirthdayBoundHierarchy.lean`.
- `/home/raver1975/lean/Catalog/Cryptography/FactoringBarriers/RESEARCH.md` (~6 000-line research log; §4f is the Berggren-tree kill) + `Round52_IntrinsicBarrier.md`, `Round97c_SubNQuarterCapstone.md`, `Round44_NFS_Results.md`.
- `/home/raver1975/lean/Catalog/Cryptography/Berggren3Adic/{RatioInterconvert,ParentLaw}.lean`, `Cryptography/FactoringBarriers/FactorEncodingAudit.lean`.
- `Pythagorean/{ECMStage1*,QSFactorBaseDimension,FermatConicKernel,FermatKernelSpectrum,CryptographicEntropy,PRNGBerggren*,Degree12Composite*,JacobiSigned*,CircleMethodDensity}.lean`, `Cryptography/Primitive_Prime_Divisors_...lean`.
- `/tmp/opencode/openai-math/CONTENTS.md` (9 621 lines, 382 families), `/tmp/opencode/crypto-notes/notes/` (223 notes).
- pythagoreancosmos.web.app (Paul Klemstine), fetched live.

---

## 1. Inventory of the user's barrier results — what is *actually* proved

### 1.1 Barrier I — the polynomial (algebraic) barrier
**File:** `Catalog/Pythagorean/FactoringBarriers/PolynomialBarrier.lean`

The family targeted: *build a polynomial invariant `f ∈ ℤ[X]` of the modulus `N` (resultant, discriminant, hyperdeterminant, LLL-derived integer, …), evaluate at `N`, take `gcd(f(N), N)`.*

Exact theorems:

- `polyWitness_eq_gcd_const` — **`polyWitness f N = Int.gcd (f.eval 0) (N : ℤ)`**. The witness literally does not depend on `N` through `f`; only `f(0)` survives.
- `polyBarrier_dvd_iff` (local form) — for `p ∣ N`, `p ∣ f.eval N ↔ p ∣ f.eval 0`.
- `mem_revealedPrimes_of_splits_prime` — every prime ever exposed lies in the fixed finite set `revealedPrimes f` = prime factors of `f(0)`.
- `card_revealedPrimes_le_log` — **a fixed `f` can expose at most `log₂|f(0)|` primes in its entire lifetime**, over all inputs.
- `splits_imp_small_prime_factor` — **sharp form:** if `f` splits `N = pq`, then `min p q ≤ |f(0)|`. An invariant with a `b`-bit constant term only ever splits moduli having a `b`-bit-or-smaller prime factor → *useless exactly in the balanced cryptographic regime*.
- `no_universal_family_witness` — **no finite family** of integer polynomials splits every distinct semiprime (failing modulus can be taken with both primes larger than all constant terms).
- `no_universal_polynomial_witness` — the single-polynomial case.
- `no_residue_adaptive_witness` — even adaptivity by `N mod M` (a lookup table over `ZMod M`) buys nothing.
- `scaled_barrier` / `scaled_barrier_iff` — the rational / integer-valued extension: dividing by a fixed denominator `m` adds **exactly one** new source of primes (namely `m`), and no `N`-dependence.

**Class ruled out:** *any single-evaluation, fixed-object, gcd-of-an-invariant factoring scheme.* Unconditional, information-theoretic; proof uses only `a − b ∣ f(a) − f(b)` + UFD + infinitude of primes.

**Boundary of the barrier (honestly recorded by the user):** `SmoothnessEscape.lean`
- `pollard_splits` — correctness of Pollard `p−1`: if `(p−1) ∣ m`, `p ∤ a`, `q ∤ a^m − 1` then `gcd(a^m−1, N) = p`. So exponential invariants *do* split; Barrier I is not vacuous overreach.
- `pollard_fails_when_both_smooth` — the narrow window: `m` must be divisible by `p−1` but **not** `q−1`, else the witness returns `N`.
- `pollard_fixed_exponent_eq_polyWitness` + `no_universal_fixed_exponent_pollard` — **a fixed exponent makes `a^m − 1` a constant, so the `p−1` witness *is* the polynomial witness of `C (a^m−1)`**, and Barrier I applies verbatim.
- `escape_requires_growing_exponent` — the synthesis: **all of `p−1`'s power comes from letting the exponent grow with the input; that is the one loophole Barrier I leaves open, and the only one.**

### 1.2 Barrier II — the symmetry (group-theoretic) barrier
**File:** `SymmetryBarrier.lean`

- `prime_pair_unique` — `p·q = a·b` for primes forces the pairs equal up to transposition.
- `computableFromProduct_iff_symmetric` — **complete dichotomy:** `D` is computable from `N = pq` **iff** `D p q = D q p`. Sharp: the symmetry barrier is *exactly* the obstruction, not merely necessary.
- `antisymmetric_not_computable`, `prime_gap_not_computable`, `first_factor_not_computable` — `p − q` and "return the left factor" are not functions of `N`.
- **Sharpness (honest):** `min_computable_from_product`, `sum_computable_from_product` — the smaller factor and `p+q` *are* abstract (non-effective) functions of `N`. The docstring says explicitly: *"the symmetry barrier is a well-definedness obstruction, not a hardness result."*
- `invariant_of_factors_through` — the general mechanism (invariance under a symmetry of the secret space).

**Class ruled out:** antisymmetric witnesses. **Not** a hardness theorem — the file says so itself.

### 1.3 Barrier III — the holomorphic rigidity barrier
**File:** `HolomorphicRigidity.lean`

- `entire_factor_of_two_zeros` — an entire `F` with zeros at `a ≠ b` satisfies `F = (z−a)(z−b)·G`, `G` entire. **Constructing `F_N` whose zeros are `p, q` requires knowing `(z−p)(z−q)` first.**
- `entire_cofactor_nonzero` — if the zero set is exactly `{p,q}`, the cofactor is nonvanishing off `{p,q}`: the analytic content is empty.
- `zeroSet_countable`, `zeroSet_volume_zero` — the zero set is countable and Lebesgue-null.
- `random_search_misses_zeroSet` — sampling points hits a zero with probability 0.
- **Sharpness:** `exists_entire_with_prescribed_prime_zeros` — such an `F` always exists (`(z−p)(z−q)`). The file is explicit that this is a *rigidity*, not a nonexistence, statement.

**Class ruled out:** "analytic device with the factors as zeros, found by search".

### 1.4 Synthesis — `Unification.lean`
- `device_size_lower_bound` (**III → I**) — an integer polynomial vanishing at prime `p` has `|f(0)| ≥ p`: **"encoding the zero costs as much as knowing the factor."**
- `card_prime_roots_le_log` — at most `log₂|f(0)|` prime roots.
- `polyWitness_computableFromProduct` (**I → II**) — every polynomial gcd-witness is a function of `N` alone, hence symmetric.
- `polyWitness_ne_min` (**II ↛ I**) — `min p q` passes Barrier II but no polynomial witness computes it: the two barriers are independent.
- `three_barriers` — the packaged conjunction for a single modulus.

### 1.5 Barrier IV — de-quantization of Shor (the "Θ(r)-sealed" barrier)
**Dir:** `FactoringBarriers/Dequant/` (8 files)

- `OrderProbe.lean`: `probe_iff_ord_dvd`, `probe_false_below_order`, `ord_isLeast`, `dvd_probe_agree`, **`extraction_needs_query_at_least_order`** (any extractor reading probe answers on a query set `T` must query some `t ≥ min r s`), `ord_two_mersenne` (non-vacuity: `ord_{2^r−1}(2) = r` for every `r ≥ 2`), `ord_isLeast_dvd_of_dvd` (the one escape hatch: a known multiple `L` **and its divisors**; for RSA, `L = λ(N)` is as hard as factoring).
- `OrderToFactor.lean`: `factor_of_nontrivial_sqrt`, **`order_finding_splits`** (Shor's reduction, formalized, with `b^{r/2} ≢ −1` *derived* from order minimality), `farey_separation`, `order_determined_by_approx` (CF post-processing returns *the* order).
- `TotalVariation.lean`: `DistOn`, `tv`, `tv_ge_event`, `tv_triangle`, **`exists_far_candidate`** (pigeonhole seal: any single distribution is at TV `≥ c − 1/k` from one of `k` disjoint-mass candidates).
- `CombSpectrum.lean`: `peaks_disjoint_of_coprime`, **`no_order_free_sampler`**, `combDist_entropy` (entropy `log r`), `sparse_approx_lower_bound` (`k`-sparse surrogate is at TV `≥ 1 − k/r`).
- `ProbeComplexity.lean`: **`probe_query_lower_bound`** (`|C| ≤ 2^{|T|}`), `probe_query_log_lower_bound` (`log₂ n ≤ |T|`), `aliasing_halves_information` (`¬ r ∣ Q ⟹ 2·gcd(r,Q) ≤ r`), `peaks_gcd_one`.
- `CombDistance.lean`: **`tv_comb_comb`** — exact formula `TV(P_{r₁},P_{r₂}) = 1 − gcd(r₁,r₂)/max(r₁,r₂)`; **`sampler_far_from_one_of_two`** — every `D` satisfies `max TV ≥ (1 − gcd/max)/2`, i.e. `(1 − 1/r₂)/2 → 1/2` for coprime orders.
- `SchmidtRank.lean`: `orbit_card_eq_order`, **`shorMatrix_rank_eq_order`** (Schmidt rank = `r`), `shorMatrix_row_orthonormal` (flat spectrum, no lossless truncation), `order_le_of_rank_le`.
- `Frontier.lean`: **`sampled_frequency_yields_factor`** (forward half) and **`dequantization_frontier_closed`** (reverse half: probes blind + rank `r` + TV `≥ 1 − k/r` + entropy `log r` + order ⇒ factor, so *every* listed de-quantization route pays `Ω(r)`).

**Class ruled out:** classical reproduction of Shor's output distribution / state without `Θ(r)` work. **Not** about Pythagorean trees — it is the quantum-boundary counterpart.

### 1.6 The collision / sumset barriers — **this is where the `√N` lives**
**Files:** `Shared/BirthdayBoundHierarchy.lean`, `Shared/ThreeSumFactorReveal.lean`, `Pythagorean/CollisionFactoringSynthesis.lean`

Reveal side (all `[LP]`):
- `gcd_eq_prime_of_dvd_of_lt` — **if `0 < s < N` and `p ∣ s` then `gcd s N = p`, with no side condition** (the usual `¬ q ∣ s` is automatic from `s < N`).
- `threeSum_gcd_reveal`, `sumFinset_gcd_reveal`, `collision_gcd_reveal`, `sumset_collision_reveal`, `threeSum_reveal_or_equal`, `not_dvd_both_of_lt`; lab notes `census_143_modp_only`, `census_143_mod_both`, `reveal_143`.

Threshold side:
- `collision_threshold_iff` — a collision is guaranteed **iff `p < S.card`**, a criterion that mentions *only* the search-space cardinality and **never the arity `r`**. `collision_threshold_eq_succ`: the exact work threshold is `p + 1` for every scheme.
- **`tuple_scheme_cost_gt_sqrt`** — if `q ≤ p` and `p < A.card^r`, then **`Nat.sqrt (p * q) < A.card ^ r`**: *every* member of the hierarchy must inspect more than `√N` tuples.

Synthesis side (the answer to the question in §1.7):
- `useful_collision_of_sumset_card_lt`, `sumset_card_le_amplitude` (amplitude ≤ `r·M + 1`), **`all_collisions_trivial_of_small`** (if `r·M < p`, **every** modular collision is trivial — gcd returns `N` or `1`, never a factor), `rsum_factoring_success`, `threeSum_factoring_success`.
- `span_barrier` / `span_ge_of_useful_collision` — **arity- and structure-free:** if all produced values lie in an interval of length `p`, congruent values are equal; so the value range must be `≥ p` and hence `≥ √N` when `q ≤ p`.
- **`rsum_needs_both_barriers`** — if an `r`-SUM scheme over `A ⊆ [1,M]` can be guaranteed to produce a useful collision mod `p`, then (1) `p ≤ r·M` (entries of size `≥ p/r`) **and** (2) `Nat.sqrt (p*q) < A.card^r`. Docstring: *"the exponent improvement `p^{1/2} → p^{1/3}` never lowers the total amount of inspected data below `√N`."*
- `threeSum_barriers` — the quantitative `3`-SUM corollary: `3·M ≥ p` and `√N < |A|³`.

### 1.7 Direct answer to the key question

> **Do the catalog's barriers ALREADY prove that any Pythagorean-tree-walk approach with polynomial-per-step cost and no additional structure must take ≥ √N steps?**

**Honest answer: not in that generality. What is proved, precisely:**

1. **A step count of ≥ √N is proven for the *collision/sumset* class**, unconditionally and structure-free: `tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, and `span_barrier` (which constrains only the *numerical values produced*, not how they are produced). This covers "tree walk whose node labels are summed/differenced and then gcd'd" — i.e. the `ThreeSumFactorReveal`-style tree walk. **[LP]**
2. **A *step count* is not what Barrier I proves.** `polyWitness_eq_gcd_const` proves the stronger-but-different statement "a fixed polynomial invariant *never* works, at any number of steps." It rules the class out entirely rather than lower-bounding its runtime. **[LP]**
3. **There is no Lean theorem in the catalog stating "any Berggren-tree walk takes ≥ √N steps."** The Berggren-specific kill lives in prose: `Cryptography/FactoringBarriers/RESEARCH.md` §4f, which argues (with measurements, and with three machine-checked *pieces*) that a tree search is *"Fermat's `⌈√N⌉` search wearing a ternary costume, cost `Θ(√N)`."* The machine-checked pieces are **circularity/encoding** theorems, **not** step-count theorems:
   - `Cryptography/Berggren3Adic/RatioInterconvert.lean` → `node_ratio_identity`: `m(N − p²) = n(N + p²)`, i.e. `r = m/n = (N+p²)/(N−p²)` — polynomial-time interconversion between the node ratio and `p`. **[LP]**
   - `Cryptography/Berggren3Adic/ParentLaw.lean` → `word_recovers_factorization`: the Fermat node has a unique control word and the word evaluation is a bijection — *the word carries every bit of `p`, but reading it requires knowing the node.* **[LP]**
   - `Cryptography/FactoringBarriers/FactorEncodingAudit.lean` → `ratio_is_sufficient_statistic`: `p² = N(r−1)/(r+1)`. **[LP]**
   - Prefix accounting (gain = spend, ratio exactly 1.00 via `q_j ≥ Fib(j)` and the Farey gap) is **[PROSE]**, verified numerically to `2·log₂φ = 1.3884838…`, **not** a theorem.
   - The depth law `depth = Θ(S(p,q))` (subtractive-Euclidean step count) is **[PROSE]/measured** (`depth/S ∈ [0.493, 0.998]`, mean `0.636`, 800 random pairs). An earlier claimed law `depth = N/(2p²) + O(1)` was **retracted by the user** as false.

**So: the ≥ √N claim is PROVEN for collision schemes, ARGUED (with machine-checked sub-parts) for the Berggren tree, and NOT PROVEN as a general "tree walk with poly-per-step cost" theorem.** Closing that gap is a real, publishable, and honestly-scoped target — see tier (B).

### 1.8 The ECM and QS files (context, not barriers)
- `Pythagorean/ECMStage1SmoothPart.lean` — `gcd_stage1Scalar_isGreatest` (**stage-1 firing count `gcd(m, k(B))` *is* the largest `B`-powersmooth divisor of the order `m`**), `firing_count_eq_one_of_all_prime_factors_gt`, `card_firingSet_prod` (rank-two `ℤ/m₁×ℤ/m₂` shape of `E(𝔽_p)`), `orderCompletion_exceeds_collision_baseline`. **This is a structural explanation of *why ECM works*, not a new factoring method.**
- `Pythagorean/ECMStage1FlatRun.lean` — `exists_flat_run`: a block of at least `π(B)/(ω(m)+1)` schedule primes does nothing; explains the KS non-uniformity.
- `Pythagorean/QSFactorBaseDimension.lean` — `smooth_qsValue_support` (relations supported only on *admissible* primes), `exists_nonempty_subset_prod_isSquare` (`𝔽₂` dependency), `qs_congruence_of_squares` (`|A| + 1` relations suffice, `|A|` = admissible primes ≈ half the factor base). **A refinement of QS's linear-algebra accounting — an improvement *inside* a known `L[1/2]` family, not a new class.**
- `Pythagorean/FermatConicKernel.lean` / `FermatKernelSpectrum.lean` — **⚠️ these are about Fermat's *Last* Theorem kernel patterns (`x^p+y^p=z^p`), NOT Fermat's *factoring* method.** `FermatKernel.two_mul_pow_ne_pow` (2-adic), `FermatConic.isosceles_blocked_of_coeff_one`, `FermatConic.isosceles_cubic_sixteen`. Do not cite these as factoring results.
- `Pythagorean/PRNGBerggren*.lean` — `applyPath_injective`, `parentStep_applyStep`, `decodeSeed_applyPath`: unique decodability + exact seed recovery for a Berggren-controlled PRNG. **A break of a toy PRNG built on the tree; it says nothing about factoring `N`.**
- `Pythagorean/CryptographicEntropy.lean`, `Degree12Composite*.lean`, `JacobiSignedTwoAdicSemiprime.lean` (`JacSign.two_adic_blind_to_split`: the 2-adic valuation of the Jacobi-signed circle count is *constant* on `{p,q ≡ 1 mod 4}` semiprimes and **carries zero bits about the split**) — entropy/statistics results, all in the "measured statistic is blind" direction, i.e. **barrier-consistent, not method-producing**.
- `Pythagorean/CircleMethodDensity.lean` — three-cubes local density; unrelated to factoring.
- `Cryptography/Primitive_Prime_Divisors_for_Composite_Index_Fibonacci_Numbers.lean` — **not compilable**; see §6.

---

## 2. Rigorous analysis of the Pythagorean-tree factoring idea

### 2.1 Enumerated approaches and their ACTUAL complexity

| # | Approach | Mechanism | Worst case | Best/structured case | Verdict |
|---|---|---|---|---|---|
| 1 | **Fermat via near-square triple** `(N, (N²−1)/2, (N²+1)/2)` | walk `x = ⌈√N⌉, ⌈√N⌉+1, …` until `x² − N` is a square | **Θ(√N) iterations** = `N^{1/2}` arithmetic steps ≈ `N^{1/4}` in *bit-length* terms for the classic `O(N^{1/4})`-style statement; `algorithm.tamnd.com` gives word-RAM worst case **`O(N)` loop steps** for `N = 3p`, i.e. *worse than trial division's `O(N^{1/2})`* | `O(1)` when `|p−q| < 2√2·N^{1/4}`; steps `≈ (p−q)²/(8√N)` | **[LIT]** — no improvement; Coppersmith (ePrint 2009/318) shows poly-time only for `|p−q| < N^{1/4}` |
| 2 | **Berggren/Barning–Hall tree walk to the Fermat node** | ternary word `w ∈ {A,B,C}*` from root `(3,4,5)`; descend to the node encoding `(m,n) = ((q+p)/2,(q−p)/2)` | `Θ(√N)` — in band `A` the descent is exactly `(p,q) ↦ (p, q−2p)`, one subtractive-Euclidean step per node = **Fermat in a ternary costume** | same as Fermat: only when `q − p` is small | **[PROSE] §4f + [LP] interconvertibility.** The `3^k` size buys nothing: for `p = 65537` the Fermat node sits at depth `32768` inside a `3^32768`-node tree, while trial division to `√p ≈ 2^16` costs a quarter as much |
| 3 | **Tree-walk + gcd reveal (3SUM/r-SUM à la `ThreeSumFactorReveal`)** | two tuples with equal sum mod `p`, integer difference `s < N`, one gcd | **`> √N` tuples inspected** (`tuple_scheme_cost_gt_sqrt`), **and** entries of size `≥ p/r` (`rsum_needs_both_barriers`) | none — the bound is arity-free (`collision_threshold_iff`) | **[LP] proven ≥ √N, structure-free** |
| 4 | **CFRAC as a tree walk** | convergents of `√N` give `Q_k = (−1)^k(p_k² − N q_k²)` with `|Q_k| < 2√N`; sieve for smoothness | heuristic **`L_N[1/2, √2]`** | unchanged | **[LIT]** — CFRAC *is already* `L[1/2]`; a "tree restatement" changes nothing asymptotically |
| 5 | **Fixed polynomial/entire invariant of the tree** | `gcd(f(N), N)` | never works at all | only if `min p q ≤ |f(0)|` | **[LP] `polyWitness_eq_gcd_const`, `splits_imp_small_prime_factor`** |
| 6 | **Sum of two/three squares + gcd of sides** (Overmars–Venkatraman line) | represent `N` as sum of squares, gcd the sides | `Θ(N)` unstructured search over `[N/2, N−1]` | works when both primes are Pythagorean (`p = x²+y²`) | **[LIT/PROSE]** — authors concede intractability; NFS gap ≈ `10^20⁸` at `λ = 768` |

### 2.2 Is there ANY regime where a Berggren-tree method provably beats ECM/QS/NFS?

**Yes, but only in regimes where the *baseline* is already bad, and none of them is a new complexity class:**

1. **Near-square inputs** (`|p−q| < N^{1/4}`): Fermat/Berggren is *polynomial*, while QS/NFS are `L[1/2]`/`L[1/3]`. This is a **real provable win** — but it is *Fermat's* win, already known since the 17th century, and Coppersmith gives the same result. A Berggren presentation adds zero asymptotic value. **[LIT]**
2. **SNFS-friendly numbers** (`N = a^k ± b^k`): SNFS gives `L_N[1/3, (32/9)^{1/3}] = L[1/3, 1.526]` vs GNFS `L[1/3, 1.923]`. Pythagorean structure does not produce the SNFS polynomial; the algebraic shape of `N` does. **No Pythagorean-specific gain identified. [LIT]**
3. **`p−1`-smooth factors**: ECM/`p−1` wins, and `SmoothnessEscape.lean` proves this is *precisely* the growing-exponent loophole Barrier I leaves open. Tree depth is **not** such a parameter: *"growing the depth grows an N-independent integer; it never grows it toward `p`'s group structure"* (§4f, **[PROSE]**). **[LP] `escape_requires_growing_exponent`**
4. **Better constant inside a known subexp family**: the only catalog result of this type is `qs_congruence_of_squares` (fewer relations needed because the factor base halves). That is a constant/dimension improvement *inside* `L[1/2]` — honest, but not a class change. **[LP]**
5. **Large-Euler-gap semiprimes**: RESEARCH.md records a structured-promise result where `gcd(a^{N−1}−1, N)` reveals a factor in `O(1)` bases — a **structured-promise** result, explicitly labelled as such, not general factoring. **[PROSE]**

**No regime found where a Berggren-tree method provably beats ECM/QS/NFS on general inputs.** Not one.

### 2.3 Why a class improvement fails — the three independent reasons

1. **The tree is `N`-independent** (root `(3,4,5)`, fixed integer matrices `bergMatrix`), so no node value is tuned to `p`'s group structure — the exact thing that makes `p−1`/ECM work. **[PROSE] §4f, repaired and correct as now stated.**
2. **Addressing the node costs what it carries.** `r ↔ p` are polynomial-time interconvertible (`node_ratio_identity`, `ratio_is_sufficient_statistic`), and per-prefix the Farey gap forces gain = spend. So the tree is a *representation*, never a shortcut. **[LP] + [PROSE]**
3. **Any terminal gcd-reveal needs the value range to span `≥ p ≥ √N`** (`span_barrier`), and any collision needs `> √N` tuples (`tuple_scheme_cost_gt_sqrt`). **[LP]**

---

## 3. Critical assessment of the "Pythagorean Cosmos" claims (Paul Klemstine)

Source: `pythagoreancosmos.web.app` — Deep Dive #8 "Inside-Out Factoring", theorem page "CFRAC-Tree Equivalence (CF1)", theorem page "T92: Factoring ↔ BSD Equivalence", home page, team page, `paper/paper_millennium.pdf`.

### 3.1 IOF energy descent `E(k) = (N − 2k)²`
**Claimed:** `E(k) ≥ 0`, `E(k+1) < E(k)` whenever `N − 2k > 1`, second difference `= 8`, "the algorithm always makes progress toward the factor", and "factor steps form arithmetic progressions mod `p`".

**Assessment: correct but vacuous as a complexity statement.** `E(k) = (N−2k)²` is a downward parabola in `k` that decreases for *every* `k < N/2` — including values of `k` that have nothing to do with any factor. **Monotone descent to a non-negative minimum is not progress toward a factor**; `E` reaches its minimum at `k = N/2` regardless of whether a factor was ever found. The claim "when `k = (p−1)/2` for a factor `p`, `gcd(leg, N) > 1` reveals the factor" is a **restatement of Fermat's parameterization**: the starting triple `(N, (N²−1)/2, (N²+1)/2)` is the *degenerate* Pythagorean triple attached to `N`, and iterating toward `k = (p−1)/2` is searching over the same `(m,n)` space Fermat searches. This is **rediscovery of Fermat's method with a Lyapunov function attached**; a Lyapunov function that decreases everywhere is not a complexity result. The "second difference = 8" observation is elementary algebra on `(N−2k)²`.

**Novelty: no. Correctness: trivially yes (as stated). Usefulness for complexity: none.**

### 3.2 "CFRAC ↔ tree equivalence"
**Claimed:** each partial quotient `a_k` of `√N` determines a matrix step `M(a_k)` in a "generalized Berggren tree"; `Q_k = (−1)^k(p_k² − N q_k²)` are the values CFRAC sieves; "they are the same algorithm wearing different clothes"; "Nobody previously connected them"; impact: `40d/1s`, `45d/57s`.

**Assessment — this is the most defensible of the three, and also the least consequential.**

- **The residue identity is textbook.** `Q_k = (−1)^k(p_k² − N q_k²)` with `0 < Q_k < 2√N` *is* the CFRAC invariant (Morrison–Brillhart 1975; see `algorithm.tamnd.com/continued-fraction-factorization`, DLMF §27.19, Dartmouth CFRAC notes). Correct, not new.
- **"Each partial quotient determines a matrix step in a generalized tree"** — the continued fraction of `√N` *is* a walk on the Farey/Stern–Brocot tree, and the Berggren tree *is* the Farey tree with a different labelling (the user's own RESEARCH.md §4f says exactly this: *"the Berggren tree is the continued-fraction tree, indexing exactly the lattice…"*). So the statement is **essentially true, and it is a known isomorphism, not a discovery.** Note the hedge word: "**generalized** Berggren tree" with "the exact mapping depending on the parity pattern" — the published Berggren matrices `A,B,C` are *fixed* 3-valued moves, while CF partial quotients are unbounded integers, so the equivalence requires a family of moves indexed by `a_k`. That is the Farey tree, not the ternary Berggren tree. **The equivalence is a re-labelling, and re-labellings do not change complexity.**
- **"Nobody previously connected them"** — the user's own catalog contradicts this as a *novelty* claim: the connection between continued fractions of `√N` and Pythagorean/Fermat structure goes back to **Legendre** (CF of `√N` with odd period ⇒ `N` as a sum of two squares; arXiv:1905.10704, arXiv:2103.14861), and the Stern–Brocot/Farey-tree ↔ Berggren-tree identity is standard (Berggren 1934; Price; Romik; the ScienceDirect "Quadratic forms and their Berggren trees" paper). The claim is at best "not previously stated in this exact packaging."
- **The claimed practical impact (`40d/1s`, `45d/57s`) is not an asymptotic statement and cannot beat `L[1/2]`**, because CFRAC *is* `L[1/2, √2]` and the tree packaging does not change the smoothness bound, the factor base, or the linear-algebra cost — the three terms that actually determine CFRAC's runtime.

**Novelty: low (re-labelling of known isomorphisms). Correctness: essentially yes as a structural statement, unproven as stated (no formal proof of the `a_k → M(a_k)` map is exhibited). Usefulness: zero asymptotic gain.**

### 3.3 "Factoring ↔ BSD Turing-equivalence" (T92)
**Claimed:** for `N = pq` with `p, q ≡ 1 (mod 4)`, factoring `N` and computing `rank(E_n)` for `E_n: y² = x³ − n²x`, `n = (p²−q²)·pq/2`, are polynomial-time Turing-equivalent; hence *"if BSD gives a poly-time rank algorithm, integer factoring is in P."* Proof sketch: `Sel₂(E_n)`'s rank depends on Legendre symbols `(n_i/p), (n_i/q)`, recovered by querying a rank oracle for enough `n_i`, then CRT.

**Assessment: the reduction B→A is a real, known-flavoured idea; the claim as stated over-reaches, and the "in P" corollary does not follow.**

- **B → A (rank oracle ⇒ factors) is credible in outline.** Recovering `(n_i/p)` for enough `n_i` and CRT-ing is exactly how 2-descent on congruent-number curves extracts Legendre symbols; the user's catalog independently proves the *adjacent* fact that `JacSign` statistics detect exactly the `3 mod 4` factors (`JacSign.WZ_semiprime_eq_zero_iff`, `two_adic_blind_to_split`). So the *mechanism* is sound mathematics.
- **A → B (factors ⇒ poly-time rank) is the weak half.** With `N` factored you can compute local factors and the root number, and 2-descent on `E_n` is polynomial *in the class-group/computation size* — but "2-descent runs in `O(2^{ω(n)})`" (as the abstract states) is exponential in `ω(n)` and does **not** by itself give a poly-time rank algorithm; the size of the 2-Selmer group and the class group of `ℚ(√−n)` are the real cost. **Turing-equivalence (poly-time reductions both ways) is therefore not established by the sketch.**
- **"If BSD provides a poly-time rank algorithm then factoring is in P" does not follow.** BSD (even proven) gives *exact* rank via analytic methods; it gives no polynomial-time *algorithm*. The correct statement would be conditional on an *efficient* rank oracle, which is a strictly stronger hypothesis than BSD. The openai/math catalogue contains the rigorous BSD content such a claim would need (see §4): the full BSD leading-term formula for corank-0/1 `q`-Selmer groups, including all prime factors of `Sha`, with no extra hypotheses — that is a *structural* theorem, not an algorithm.
- **Provenance:** this is close to known work on **congruent numbers / descent** (the curve `y² = x³ − n²x` is *the* congruent-number curve, and rank-1 ⇔ `n` congruent). Connecting descent to factoring is in the literature (e.g. the "BSD and factoring" folklore around `2`-descent on `y² = x³ − ax`). The specific packaging with `n = (p²−q²)pq/2` and the `p,q ≡ 1 (mod 4)` restriction appears original, but **no formal proof is exhibited on the site**, and the site's own "Proof Sketch" contains the gap above.

**Novelty: moderate (packaging), correct: partially, use: none for complexity — it relocates factoring to another open problem rather than solving it.**

### 3.4 Cross-cutting credibility notes
- The site claims **"5,052+ theorems, zero sorry, Lean 4 + Mathlib, standard axioms only."** That is a claim about *their* repo, not about factoring complexity; it is orthogonal to the question here.
- The "Featured Publication" (`Resonance Factoring Research Group`, March 2026) claims *"connections between the Berggren tree, congruent number curves, the BSD conjecture, and the Dickman information barrier"* — the **Dickman information barrier** is exactly the smooth-number barrier the user's catalog treats as the load-bearing term of `L[1/2]`/`L[1/3]`; nothing on the site shows it being crossed.
- **No claimed runtime on the site beats `L[1/3]`.** The only numbers given are `40d/1s` and `45d/57s` (CFRAC-equivalent) and `10¹³×` (Cayley navigation, a *lookup-table* speedup that presupposes the tree walk is already cheap).

**Bottom line on Pythagorean Cosmos:** three claims, graded — IOF energy descent is **trivially true and complexity-irrelevant** (Fermat + a Lyapunov function); CFRAC↔tree is **essentially true, essentially known, and asymptotically free**; factoring↔BSD is **a plausible-but-unproven reduction whose "⇒ in P" corollary does not follow**. None is a break. None claims an asymptotic improvement over NFS.

---

## 4. What openai/math contains (and doesn't) — and crypto-notes

### 4.1 openai/math (`/tmp/opencode/openai-math/CONTENTS.md`, 9 621 lines, 382 families)

**Verified this session by direct grep:**

| pattern | hits in `CONTENTS.md` |
|---|---|
| `integer factor` | **0** |
| `semiprime` | **0** |
| `quadratic sieve` | **0** |
| `number field sieve` | **0** |
| `ECM` | **0** |
| `RSA` (case-sensitive) | **0** — all 92 case-insensitive hits are the substring `rsa` inside "**unive**rsa**l**" (e.g. lines 1233, 1240, 2227) |
| `Fermat` | 2 — both family **385, Beal's conjecture / FLT**, not factoring |
| `factoring` | 2 — both family **279** (see below) |
| `factorization` | 7 — families **142/143** (polynomials), 563 (number-field factorization of *values* of quartics), 221 (spin glasses), 279 (quantum) |

**Conclusion: the catalogue contains NO result on integer-factorization complexity.** Even OpenAI's full manuscript collection does not touch the question. This strengthens the honest-frontier framing: the field's frontier here is genuinely *unoccupied*, not merely unclaimed by us.

The two adjacent items, precisely:

1. **Family 142/143 — "Deterministic polynomial factorization over prime fields."** *"a uniform deterministic polynomial-time algorithm for complete factorization over prime fields. For a prime `p` in binary and a nonzero polynomial `f ∈ F_p[x]` given by its dense coefficient list, … bit operations polynomial in `(deg f + 1) log p`. The proof uses the uniform Hecke zero-free theorem from the companion paper."* → **polynomial, not integer, factoring.** Dense `F_p[x]`; nothing about `N = pq`.
2. **Family 279 — "Exact quantum factoring over a fixed finite gate set."** *"a polynomial-time uniform quantum circuit family that outputs the complete prime factorization of every integer with probability one. Both gate count and qubit count are polynomial in the input length, and one fixed finite gate set suffices."* → this is **Shor's algorithm, formalized and gate-set-exact**. It is quantum; it does not change the classical picture at all, and it does not involve Pythagorean structure.

**Other families flagged as irrelevant to this question (checked):**
- **Family 011** (Ford–Konyagin–Luca): normalized ordered logs of prime factors of `p−1` converge to **PD(1)**; also `> n^{1−ε}` totient preimages. → **Does not interact with Pythagorean-tree factoring.** It is a *distributional* law about `p−1`. The one place it could conceivably touch is ECM/`p−1`, where the relevant quantity is the *smooth part* of `p−1` — which the user's own `gcd_stage1Scalar_isGreatest` already characterizes exactly. PD(1) tells you the size-bias of factors, not how to find them. **No interaction.**
- **Family 003** (quasi-RH): zero-free half-plane `Re s > 7/8` for all Dirichlet `L`, including `ζ`; companion `> 11/12` for Hecke `L` over `ℚ(√−3)`. → **Does not interact with Pythagorean-tree factoring.** Zero-free strips feed *prime-distribution* and *deterministic-polynomial-factorization* (family 142's stated input) arguments; nothing in the Berggren tree or Euclid's parameterization is analytic in `s`. The only conceivable contact — a hypothetical `L`-function argument for an integer-factoring bound — would be a *new* bridge nobody has built, and the user's catalog contains no such bridge.
- **Family 013** (Ostmann inverse Goldbach), **092** (`Θ(n log n)` convex-body covering density), **090** (triangular-lattice universal optimality) — no interaction with factoring.
- **Family 041 — "Exact Birch–Swinnerton-Dyer Formula from Low Selmer Corank":** full BSD leading-term formula for every elliptic curve over `ℚ` whose full `q`-power Selmer group has corank 0 or 1 at some `q`; analytic rank = Mordell–Weil rank = corank, `Sha` finite, **all prime factors included, no extra hypotheses on reduction/torsion/isogenies/CM/residual reps.** → This is precisely the rigorous BSD content that the Pythagorean Cosmos factoring↔BSD claim (§3.3) would need as its input. It is a *structural* theorem, **not** an algorithm, and it supplies no poly-time rank computation. **It therefore neither supports nor refutes the "BSD ⇒ factoring in P" corollary — it removes BSD as an excuse while leaving the algorithmic gap intact.**

**Verdict for §4: openai/math changes nothing about the factoring picture.** No integer-factoring complexity result; the one quantum item is Shor; the one BSD item is structural; the polynomial-factorization item is over `F_p[x]`.

### 4.2 anthropics/crypto-notes (`/tmp/opencode/crypto-notes`, 223 notes, fully cloned at `a9d52cd52`)

**Scan performed:** `ls notes | grep -iE 'factor|smooth|fermat|ecm|sieve|rsa|primality|order'` → **exactly one hit: `000182-polynomial-factoring-under-grh`**. Grep of `notes/*/README.md` for `integer factor|semiprime|RSA ` → 2 hits, both false positives:

- `notes/000014-standards/README.md` — mentions of **RSA as a signature scheme** in standards-verification contexts (SP 800-186, FIPS 186-5, Lean specs for `RSA` PKCS#1). **No factoring content.**
- `notes/000175-res-parity-interpolation/README.md` — the word "interpolation" matched; no factoring content.

**What is genuinely there:**

1. **`notes/000182-polynomial-factoring-under-grh/README.md`** — deterministic factoring of a degree-`n` polynomial over `𝔽_q` in `n^{O(log log n)}·(log q)^{O(1)}` under GRH (improving Evdokimov's `n^{O(log n)}`). It explicitly references *"An OpenAI preprint [that] works with Jacobians of curves and announces a stronger result over prime fields, polynomial time given small auxiliary primes that GRH or a zero-free strip for Hecke L-functions supplies, and Qiyue Tang extends it to all finite fields"* — i.e. the cross-reference to openai/math family 142. **The distinction matters and must be kept:** even state-of-the-art "polynomial-time factoring" results are about **dense polynomials**, not **integers**. This *reinforces* tier (A): no complexity-class improvement for *integer* factoring is claimed anywhere in either repo.
2. **`notes/000076-merkle-puzzles-from-3sum-apsp/`** — Merkle puzzles from **worst-case 3SUM/APSP** hardness: *"If every algorithm … needs time `N^{1.9}` on some inputs of each size, then an explicit version of Merkle's protocol takes time at least `M^{1.66}` to break"*; poly gap for any `τ ∈ [1.75, 2]`; APSP analogue needs hardness above `n^{2.865}`, `n^{2.95}` ⇒ `M^{1.34}`. Companion: `notes/000187-3sum-worst-to-average`.
   **Positioning:** fine-grained hardness assumptions are **actively used as cryptographic foundations**. This directly supports the legitimacy of the user's conditional/fine-grained framing (tier B): a *conditional* `√N` lower bound for a stated tree-walk model is exactly the kind of result that is publishable and useful, because the crypto community already reasons this way. Note the contrast: 3SUM hardness is *assumed* because no unconditional bound exists — the same reason an unconditional factoring lower bound is out of reach.

**No other note touches integer factoring, RSA security, smoothness, ECM, or Fermat factorization.** Honest negative, verified by two independent greps.

**Verdict for §4: crypto-notes changes nothing about the factoring frontier either, but it does supply (a) the polynomial/integer distinction that hardens tier A, and (b) a precedent that fine-grained conditional lower bounds are a respected contribution type.**

### 4.3 openai/math ComparatorChallenges: factoring-related

**Inventory.** `/tmp/opencode/openai-math-full/lean/ComparatorChallenges/` holds **473 `.lean` + `.json` pairs** (948 files) in Palomar format: `challenge_module` states the theorem with `sorry`, `solution_module` is expected to supply the proof, `permitted_axioms = [propext, Quot.sound, Classical.choice]`. **All 473 challenge files contain `sorry`** (verified by `grep -l 'sorry' *.lean | wc -l` = 473). They are *challenge statements*, not completed proofs.

**Factoring-relevant challenges found by name: `ExactQuantumFactoring`, `FactorGeneration`, `InterpolatedFactors`, `FiniteFactor`.** Read in full this session.

#### (1) `lean/ComparatorChallenges/ExactQuantumFactoring.lean` — the only integer-factoring item

**What it is about: INTEGER factoring, yes.** `CorrectEncoding N n xs` (line 104) is literally:

```
∃ ps : List ℕ, (∀ p ∈ ps, Nat.Prime p) ∧ ps.Pairwise (· ≤ ·) ∧
  ps.prod = N ∧ ps.length ≤ n ∧ xs = ps ++ List.replicate (n - ps.length) 0
```

i.e. the **complete nondecreasing prime factorization of `N`, multiplicities included, zero-padded**, with the file's own comment *"There is no primality oracle in the circuit."*

**Precise model (the exact cost measure):**

| Aspect | Statement in the file |
|---|---|
| Gate set | `inductive Primitive where \| not \| cnot \| toffoli \| hadamard \| phase` (line 12) — **5 primitives** |
| Gate names | `structure Gate { primitive, inverse : Bool, controlled : Bool }` → **a fixed set of 20 gate names**; the docstring says verbatim: *"An inverse and/or one added control. **This is a fixed set of 20 gate names, not an unbounded-control or arbitrary-angle gate model.**"* (lines 24–25) |
| Wiring | `Instruction (q)` requires `wire : Fin gate.arity → Fin q` with `distinct : Function.Injective wire` — *"no operation of unbounded arity hidden in a circuit instruction"* (lines 57–62) |
| Input encoding | `inputBasis q ℓ N` — the `ℓ` bits of `N` (LSB first) on wires `0..ℓ−1`, all other wires `0` |
| Output encoding | `outputList ℓ x` reads `n²` wires where `n = paddedLength ℓ = max 128 ℓ`: *"n entries of n bits each, in the n² wires immediately after the input"* |
| Success measure | `correctProbability` = unnormalized Born sum over `CorrectEncoding` outputs; comment: *"success is **exactly one**, not positivity, postselection, or a limiting high probability"* (lines 108–109) |
| Uniformity | `Uniform family` — `∃ generator : Turing.TM2ComputableInPolyTime (fun ℓ => List.replicate ℓ true) Circuit.encode family`, `∀ k, Finite (generator.tm.Γ k)`; comment: *"A single finite-alphabet classical generator receives only the INPUT LENGTH. All stack alphabets, states and labels are finite: **no large-integer unit-cost oracle is hidden** in TM2 push/branch functions."* |
| Resources | `PolynomialResources family` — `∃ bound : Polynomial ℕ, ∀ ℓ, qubits ≤ bound.eval ℓ ∧ instructions.length ≤ bound.eval ℓ` |

**The theorem (`MainTheorem`, lines 143–147):**

```
∃ family : ℕ → Circuit, Uniform family ∧ PolynomialResources family ∧
  ∀ (ℓ N : ℕ), 2 ≤ N → N.size = ℓ →
    ℓ + (paddedLength ℓ)^2 ≤ (family ℓ).qubits ∧
    (family ℓ).correctProbability ℓ N = 1
```

and

```
theorem exact_quantum_factoring : MainTheorem := by
  sorry          -- line 150
```

**Characterization — what it does and does NOT claim:**

- **It IS a complexity statement about integer factoring**, but in the **quantum gate model**: *one length-uniform family of quantum circuits, worst-case **polynomial gates AND polynomial qubits** in the bit length `ℓ`, outputting the exact complete factorization of **every** binary integer `N ≥ 2` with **success probability exactly 1**.* This is a **strengthening of Shor** (which is bounded-error and typically stated for a factoring reduction, not a direct complete-factorization output) into an **exact / probability-one, fixed-finite-gate-set** form. Roughly: "exact quantum factoring ∈ uniform poly-size circuits over a 20-gate set."
- **It makes NO claim about classical complexity.** There is no classical time bound anywhere in the file; the only classical object is the *generator* of the circuit family, which is poly-time by construction (`Turing.TM2ComputableInPolyTime`) — that is uniformity, not a factoring algorithm.
- **It is an UPPER-bound/existence claim, not a lower bound**, and not a separation of complexity classes.
- **It is UNPROVEN in the challenge file** (`sorry`, line 150). The proof is expected at `OAI.Computability.QuantumFactoring.Main` (`ExactQuantumFactoring.json`). Whether that solution module exists and closes the `sorry` was **not** verified in this session.
- **⚠️ Correction to §4.1's earlier statement:** §4.1 grepped only `CONTENTS.md`, which lists family 279 in prose. The Lean *statement* is materially stronger and more specific than the prose ("probability exactly one", "20 gate names", "polynomial qubits", "no primality oracle"). The prose in `CONTENTS.md` family 279 is accurate but loses the gate-set and exactness details.
- **No Pythagorean / structured-input regime appears anywhere in the file.** No `Pythagorean`, no `Berggren`, no near-square/`SNFS`/`p−1`-smooth promise — the quantifier is `∀ (ℓ N : ℕ), 2 ≤ N → N.size = ℓ`, i.e. **all** integers, no structure.

#### (2) `FactorGeneration.lean` — **NOT integer factoring**

Namespace `OAI.Generator`. Defines `WOTClosed`, `wstar`, `IsII1Factor` (`nonzero`, `weaklyClosed`, `factor` = *center is scalars*, `finite`, `diffuse`), `HasSeparablePredual`, `SinglyGenerated`. Theorem `single_generation_of_II1_separable_predual` (`sorry`). **The word "factor" = a II₁ von Neumann algebra factor.** Solution module `OAI.Analysis.FactorGeneration.Main`. **Zero integer content.**

#### (3) `FiniteFactor.lean` — **NOT integer factoring**

Namespace `OAI.FiniteFactor`. `HasScalarCenter`, `IsFiniteAlgebra` (every isometry is unitary), `HasNoMinimalProjection`, `HasSeparablePredual`, plus an MASA-style condition `(1−p)·T·p = 0 → p = 0 ∨ p = 1` and `‖Tⁿ‖^{1/n} → 0`. `theorem main_theorem : MainTarget.{0} := by sorry`. **"Finite factor" = finite von Neumann algebra.** Solution module `OAI.Analysis.FiniteFactor.Main`. **Zero integer content.**

#### (4) `InterpolatedFactors.lean` — **NOT integer factoring**

Namespace `OAI.FreeGroupFactorMain`. Builds `groupVonNeumann G` (double commutant of left translations), `canonicalTrace`, corners, `stabilization`, `interpolationScale r = (r−1)^{−1/2}`, `parameterModel r` ∈ {`groupVonNeumann(F_n)`, corner, `groupVonNeumann(F_ℕ)`}. Theorem `allInterpolatedIsomorphic (r s) (1<r) (1<s) : Nonempty (NormalTracialEquiv …)` — `sorry`. **"Factors" = free group factors `L(F_n)`; this is Connes' interpolation / the free group factor isomorphism problem.** Solution module `OAI.Analysis.InterpolatedFactors.Interpolation`. **Zero integer content.**

**Near-miss, recorded so the negative is not overread:** `MinimalFourTermException.lean` also matched a `ps.prod` grep, but at line 368 the expression is `map (algebraMap ℚ K) q = ps.prod` — the factorization of a *rational prime* into prime ideals of a number field `K` (`HeightOneSpectrum`, `Ideal.absNorm`). It is Vojta-conjecture territory, **not** integer factoring.

#### (5) `lean/docs/` (255 numbered files) — clean absence

Grep results, all case-sensitive unless noted:

| pattern | hits in `lean/docs/*` |
|---|---|
| `RSA` (case-sensitive) | **0** |
| `integer factor` | **0** |
| `semiprime` | **0** |
| `quadratic sieve` | **0** |
| `number field sieve` | **0** |
| `factoring` | **1** — `docs/279.md` only |
| `factorization` / `factorisation` | **2** — `docs/279.md` and `docs/221.md` (`docs/221.md` = Mézard–Parisi spin glasses, "the class's factorization" — false positive) |
| `Fermat` | **1** — `docs/385.md` (Beal's conjecture / FLT) |

`docs/279.md` is the scope page for `ExactQuantumFactoring`: *"constructs a polynomial-time uniform quantum circuit family that outputs the complete prime factorization of every integer N≥2 with probability exactly one. The circuits use one fixed finite set of bounded-arity gates, and both the gate count and number of qubits have polynomial worst-case bounds in the bit length of N. The probability-one conclusion is exact, rather than an asymptotic or bounded-error guarantee."* It links to `preprints/Exact-quantum-factoring-over-a-fixed-finite-gate-set-September-25-2026/main.pdf` and to the comparator above.

**Verdict for §4.3: exactly one of 473 comparator challenges concerns integer factoring, it is a QUANTUM gate-model exactness statement, it is unproven (`sorry`) in the challenge file, and it contains no Pythagorean or structured-input content whatsoever. The other three "Factor*" challenges are operator-algebra results.**

---

## 5. Complexity facts — verified, with precise citations

| Fact | Statement | Source (verified this session) |
|---|---|---|
| Trial division | A composite `n` has a prime factor `≤ √n`, so ≤ ~`√n/2` odd divisors; `O(√n)` steps | `mathatlas.app/cryptography/factoring`; `algorithm.tamnd.com` |
| Fermat | Steps `≈ (p−q)²/(8√n)`; **word-RAM worst case `O(N)` loop steps for `N = 3p`** (worse than trial division's `O(N^{1/2})`); best `O(1)` if `b−a < 2√2·N^{1/4}` | `algorithm.tamnd.com/fermat-factorization`; FactHacks (Bernstein); Wikipedia |
| Fermat `N^{1/4}` | Brute-force search for factors in `N^{1/2} ± N^{1/4}log^c N` costs `O(N^{1/4} log^c N)`; Coppersmith bivariate gives poly-time for `|p−q| < N^{1/4}` | arXiv:1308.2891; ePrint 2009/318 |
| ECM | `log K(x) = √((2+o(1)) log x log log x)`; worst case for balanced `n`: `exp((1+o(1))√(log n log log n))`; heuristic `L_p[1/2, √2]`, proved by Lenstra under a smooth-numbers-in-short-intervals hypothesis (still open) | Lenstra, *Annals* 126 (1987) p.9; HAC Ch.3; FLINT docs; Shoup Ch.15 Thm 15.3.2 |
| QS / CFRAC | CFRAC heuristic `L_N[1/2, √2]` (first subexponential factoring algorithm, Morrison–Brillhart 1975); QS `L_N[1/2, 1]` | Dartmouth CFRAC notes; MathWorld; `algorithm.tamnd.com` |
| GNFS | `exp(((64/9)^{1/3} + o(1))(log n)^{1/3}(log log n)^{2/3})`, `c = 1.9223`; multi-polynomial Coppersmith `c = 1.901883`; SNFS `c = (32/9)^{1/3} = 1.526285` | Lenstra–Lenstra–Lovász/Brillhart–Lenstra–Pomerance–Lenstra (Springer LNCS 1554); MathWorld |
| Best *rigorous* factoring bound | `L_N[1/2, 1]` (Lenstra–Pomerance 1992) — NFS's `L[1/3]` is **heuristic**, not proved | `aiciety.net/number-field-sieve` **[UNVER as to the primary source; the heuristic status of GNFS is independently confirmed by LLL92's own wording "under reasonable heuristic assumptions"]** |
| No poly-time classical factoring | None known; all known subexp methods rely on smoothness; `L[1/3]` is a theorem *within the sieve framework*, **not** a lower bound for factoring in general | `agent-factoring/expert.md` (secondary, but the "not a proven lower bound" point is uncontroversial) |
| Lower bounds | **No unconditional superpolynomial lower bound for general integer factoring is known in any model.** Best known bounds are trivial (input-reading `Ω(n)`) | User's own `RESEARCH.md` §8.16: *"No unconditional superpolynomial lower bound for factoring is known in any model. Do not write 'factoring is stuck at 1/5'."*; `projectfactor.io/knowledge/mathematics`: *"No unconditional superpolynomial lower bound for general integer factoring is known."* |
| Deterministic records | Harvey `N^{1/5+o(1)}` (arXiv:2010.05450); Hittmeir `N^{2/9}`; the **`N^{1/5}` minimax is exact within that cost model** (user's `HarveyBalance.lean`, `HarveyFloor.lean` — conditional on the model shape); ISAAC 2026 conjecture would give `1/5 → 1/6` | User's `RESEARCH.md`; drops.dagstuhl.de LIPIcs.ISAAC.2026.59 |
| Current 2026 preprint claims | Google Cogentic `L_N[1/3, 105]` (not peer-reviewed); Scheit `L_N[1/3, 2.374]` Las Vegas; `1337isnot1337/integer-factoring` `exp(O(n/√log n))` deterministic (Lean-verified per the repo, Big-O-Speedrun-accepted) | **[UNVER]** — none peer-reviewed as of this session; **none uses Pythagorean structure**; flagged only so the brief is not silently out of date |

---

## 6. `sorry` / unproven-claim audit (task item 6)

Searched `sorry|admit|axiom` across every file cited above.

- **`Pythagorean/FactoringBarriers/` (all 14 files): CLEAN.** The only two regex hits are the English word "admits" inside docstrings (`SchmidtRank.lean:128`, `CombSpectrum.lean:203`). No `sorry`, no `axiom`.
- **`Pythagorean/CollisionFactoringSynthesis.lean`, `Shared/ThreeSumFactorReveal.lean`, `Shared/BirthdayBoundHierarchy.lean`, `Pythagorean/ECMStage1*.lean`, `Pythagorean/QSFactorBaseDimension.lean`, `Cryptography/Berggren3Adic/`: CLEAN.**
- **⚠️ NOT compilable / NOT proofs:**
  - `Cryptography/Primitive_Prime_Divisors_for_Composite_Index_Fibonacci_Numbers.lean` — a **raw unified-diff fragment** (`--- a/...`, `+++ b/...`, `@@ ... @@`), breaks mid-lemma; not Lean source.
  - `Shared/Primitive_Prime_Divisors_for_Composite_Index_Fibonacci_Numbers.lean` — same fragment, **entirely commented out**; the file it patched *"does not exist in this project."* So the Fibonacci primitive-prime-divisor development (`wall_base`, `F(np)/F(n) ≡ p (mod p²)`) **is absent from the catalog, not proven.**
- **Caveats I must state honestly:**
  1. **I did not re-run `lake build` in this session.** "No `sorry`" ≠ "compiles against Mathlib v4.28.0." Treat compilation status as unverified.
  2. **`RESEARCH.md` reports 16 retracted quantitative claims** and one full retraction of a §4f sub-claim ("zero bits about `p`", the false `depth = N/(2p²)+O(1)` law, and the `a₀ = 2` figure). The current §4f text is the repaired version; the retractions are recorded in-file. This is *good* practice, but it means the log must be read for its current state, not its earlier rounds.
  3. **`HarveyFloor.lean`'s `N^{1/5}` minimax is conditional on the cost model** — the file's own docstring says it *"assumes the algorithm's cost is `max(...)` of the stated shape."* Proved about a model; the modelling step is an assumption.
  4. **Prefix information accounting for the Berggren path (gain = spend, `2log₂φ ≈ 1.388`) is [PROSE], not a theorem.**
  5. The "no published Berggren-tree attack" negative was upgraded from `WEAK` to `STRONG` after a three-index sweep (arXiv, Google Scholar, Crossref-global) each returned **zero** hits; residual gaps (dblp bot challenge, Emelyanov 2014 full text never read) are **named in the file** and should not be overread.

---

## 7. Conclusion, in tiers

### (A) What CANNOT be achieved — and why claims to the contrary fail

**A1. No complexity-class improvement for general integer factoring from Pythagorean structure.**

Justification, three independent reasons, each sufficient:

1. **The tree carries no `N`-tuned quantity.** Root `(3,4,5)` and the three fixed integer matrices make the entire integer development `N`-independent. Every subexponential factoring method works by growing a parameter *toward* the target's group structure (`p−1` smoothness for `p−1`, curve order smoothness for ECM, smooth values `x²−N` for QS, `N^{1/d}`-sized norms for NFS). Tree depth grows an `N`-independent integer. `SmoothnessEscape.lean` proves the loophole Barrier I leaves open is *exactly* the growing exponent — and depth is not one. **[LP] + [PROSE]**
2. **Addressing a node costs what it carries.** `node_ratio_identity` and `ratio_is_sufficient_statistic` make `r ↔ p` polynomial-time interconvertible; the Farey-gap/Fibonacci argument makes prefix gain = prefix spend. A representation that is as expensive to locate as to hold cannot be a shortcut. **[LP] + [PROSE]**
3. **Any gcd-reveal scheme must span `≥ p ≥ √N` and inspect `> √N` values.** `span_barrier`, `span_ge_of_useful_collision`, `rsum_needs_both_barriers`, `tuple_scheme_cost_gt_sqrt`, `collision_threshold_iff`. **[LP]**

**A2. Why "Pythagorean Cosmos" style claims fail:** IOF's `E(k) = (N−2k)²` decreases for all `k < N/2`, factor or no factor — monotonicity is not progress; CFRAC↔tree is a re-labelling of Farey ↔ Berggren, asymptotically free; factoring↔BSD relocates the problem and its "⇒ in P" corollary does not follow from BSD (which gives structure, not an algorithm). **None of the three beats `L[1/3]`; none claims to.**

**A3. Why "OpenAI / Anthropic have something we don't" fails:** they don't. `openai/math` has **zero** integer-factoring complexity results (0 hits for `integer factor`, `semiprime`, `quadratic sieve`, `number field sieve`, `ECM`; the only `RSA` hits are inside "universal"); its factoring items are dense-`F_p[x]` (family 142) and Shor (family 279). `crypto-notes` has **one** factoring note, and it is about **polynomials over `𝔽_q`**, plus the standards mentions of RSA-as-signature. **The frontier is unoccupied, not missed.**

**A4. What is *not* being claimed:** no unconditional superlinear lower bound for factoring exists, and none is being claimed here. Tier A is a statement about *this approach*, not about factoring's ultimate difficulty.

### (B) What is realistically achievable and novel

**B1. Formalized barrier theorems — already largely done, and publishable as no-go results.** Barriers I–IV + the collision/barrier pair constitute a machine-checked impossibility suite with *explicitly recorded sharpness boundaries* (`min_computable_from_product`, `exists_entire_with_prescribed_prime_zeros`, `pollard_splits`). The honesty of the boundaries is what makes them publishable: they say precisely what is *not* ruled out. **[LP]**

**B2. The one genuine open formalization gap: a tree-walk lower bound.**
> **Target theorem (suggested):** *In a stated cost model (a Berggren-tree walk whose per-step cost is polynomial in `log N` and whose step choice is a function of `N` and previously-observed node labels only), producing a gcd-revealing value for `N = pq` with `q ≤ p` requires `> √N` steps.*

The catalog has every ingredient: `span_barrier` (value-range), `tuple_scheme_cost_gt_sqrt` (tuple count), `node_ratio_identity` + `ratio_is_sufficient_statistic` (the walk cannot jump to the answer), `word_recovers_factorization` (the word is a bijection, so no information is lost — only hidden). What is missing is the *model* statement tying "step choice is a function of `N` and observed labels" to `span_barrier`'s hypothesis. **This is a fine-grained, model-conditional `√N` lower bound — exactly the contribution type crypto-adjacent venues accept (cf. `crypto-notes` `000076`, which builds protocols on *assumed* fine-grained hardness).** This is the honest analogue of "conditional √N lower bound" from brief 01.

**B3. Provable wins on structured inputs (already partly in hand).** Near-square `|p−q| < N^{1/4}` (Fermat/Coppersmith, poly-time); `p−1`-smooth (Barrier I's documented loophole); `p,q ≡ 1 (mod 4)` sums-of-squares (Euler factorization, the Overmars–Venkatraman line); SNFS-shaped `N`. Each is **a structured-promise theorem, labelled as such**, never a general claim.

**B4. Constant-level improvements inside a known family.** `qs_congruence_of_squares` (`|A|+1` relations, `|A|` = admissible primes ≈ half the factor base) is a real, proven accounting improvement inside `L[1/2]`. This is the honest shape of "Pythagorean/structural insight improves factoring": **better constants and better dimension counts in families that are already known.**

**B5. The literature gap is real and documented.** Three independent indexes (arXiv, Google Scholar, Crossref-global) return **zero** published Berggren/Barning–Hall tree *searches* for factoring; the Pythagorean-factoring literature that does exist (Overmars & Venkatraman 2019–2024, five papers, all DOIs verified) is sums-of-squares/quadruples/continued-fractions and **none is a break**. A formalized no-go suite for the tree specifically is therefore *not* redundant with the literature.

### (C) The single most promising honest research direction

> **Formalize the §4f circularity as a theorem, and fuse it with the proven collision bound — producing the first machine-checked "tree walk is Fermat in disguise, and Fermat is ≥ √N" result in a stated model.**

Concretely, in dependency order:

1. **State the model.** A *Pythagorean reveal walk*: `(N, state_k) → state_{k+1}` where `state_{k+1}` is computed from `N` and `state_≤k` in poly(`log N`) time; a *success* is a value `0 < s < N` with `p ∣ s` (this is `gcd_eq_prime_of_dvd_of_lt`, already proven — so the model's success criterion is exactly the catalog's).
2. **Prove the span lemma for walks** — extend `span_barrier` from "all produced values lie in an interval of length `p`" to "the *adaptively chosen* values of a poly-per-step walk with no `N`-tuned invariant lie in such an interval unless `≥ √N` distinct labels are visited." This is the one genuinely new lemma. It needs `node_ratio_identity` (the walk cannot leap to `r`) and `word_recovers_factorization` (no information is lost, so any progress must be *paid for* in labels).
3. **Corollary:** the Berggren-tree walk and the Fermat walk have the same `Θ(√N)` step complexity in this model — *the ternary branching is asymptotically cosmetic*, with the `3^k` sparsity made precise (the `p = 65537` / depth `32768` example is the empirical seed).
4. **Publish alongside** the already-proven `rsum_needs_both_barriers` and `polyWitness_eq_gcd_const` as a single "no-go suite for Pythagorean factoring," with the sharpness boundaries stated so nobody can accuse the suite of over-claiming.

**Why this and not something else:** it is the only target where (i) every ingredient already exists in the catalog, (ii) the gap is a *model statement* rather than a hard analytic argument, (iii) the result is a *no-go*, which is exactly what this catalog is best at and what the literature lacks, and (iv) it does not require beating `L[1/3]`, which nothing in this space has any claim on.

**Explicitly rejected directions:** chasing an IOF/energy-descent speedup (the descent is vacuous); chasing the CFRAC↔tree equivalence for asymptotics (re-labellings are free); chasing "BSD ⇒ factoring in P" (needs an *efficient* rank oracle, which BSD does not give); chasing `openai/math`/`crypto-notes` for a missed integer-factoring result (verified: there is none).

---

### One-paragraph answer to the core question

**No.** Pythagorean-triplet structures do not factor large integers in a better complexity class than known algorithms, and the user's own catalog already contains the reasons: a fixed polynomial invariant of `N` is provably worthless (`polyWitness_eq_gcd_const`), a collision-based reveal provably needs `> √N` inspected tuples and values spanning `≥ p` (`tuple_scheme_cost_gt_sqrt`, `rsum_needs_both_barriers`, `span_barrier`), the Berggren tree is provably an information-neutral re-encoding of `p` (`node_ratio_identity`, `ratio_is_sufficient_statistic`, `word_recovers_factorization`), and its walk is Fermat's `Θ(√N)` search in ternary clothing. What *is* achievable — and would be novel — is the formalization of that last sentence as a theorem in a stated cost model, published together with the already machine-checked barrier suite, plus honest structured-input wins and constant-level improvements inside `L[1/2]`/`L[1/3]`. Neither OpenAI's 382-family catalogue nor Anthropic's 223 crypto notes contains an integer-factoring complexity result, so the frontier is genuinely unoccupied; but it is unoccupied because it is *hard*, and the honest move is to own the no-go theorems rather than to re-derive Fermat with a Lyapunov function attached.
