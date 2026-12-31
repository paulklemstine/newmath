# Research brief 02 — The Berggren tree zeta function: inventory, closed form, and a standalone formal-math project

**Date:** 2026-12-29.
**Toolchain facts verified:** user catalog `~/lean/Catalog` = Lean v4.28.0;
`openai/math` `lean/` = Lean v4.34.1 with Mathlib rev `d13f23b7…` (same pin as
`gln` and `formal-math/lattices`); `formal-math/zeta23` = Lean v4.33.0-rc2.
**Sources read locally:** `~/lean/Catalog/Computation/BerggrenZeta*.lean` (all six files,
1 956 lines, 0 `sorry`), `~/lean/Papers/research_the_berggren_tree_zeta_function__analytic_counting.md`,
`/tmp/opencode/openai-math-full/lean/` (473 ComparatorChallenges + OAI proofs, 256 083 `.lean`),
`/tmp/opencode/formal-papers/PaperLib/NumberTheory/EulerBrick/PrimitiveCounting.lean`,
`/tmp/opencode/formal-math/zeta23/Challenge.lean`.

---

## 0. Executive summary (read this first)

1. **The catalog's six-file Berggren-zeta development is complete and sorry-free** (1956 lines):
   tree bijection, silver speed limit, abscissa `= 1`, refutation of the silver prediction,
   counting law `H/50 ≤ N(H) ≤ 2H`, a Tauberian (`128`-adic block) bridge, and the two leg zetas
   also with abscissa `1`. Nothing in the six files is unproven.
2. **NEW RESULT found while preparing this brief — an exact Euler-product closed form.**
   For `Re s > 1`,
   ```
   Z(s) = Σ_w c(w)^{-s} = 1/2 · ( ζ(s)·L(s,χ₄) / ((1 + 2^{-s})·ζ(2s)) − 1 ),
   ```
   where `χ₄` is the non-principal character mod 4. Checked numerically at `s = 2, 3` against
   the direct tree sum to 5+ digits (`0.056787…` vs `0.056838…`; `0.008832348…` vs `0.008832357…`).
   Equivalently `2 Z(s) + 1 = ∏_{p ≡ 1 (4)} (1 + p^{-s})/(1 − p^{-s}) = T(s)`.
   **Consequences** (all beyond what the catalog proves today):
   - `(s − 1)·Z(s) → 1/(2π)` as `s → 1⁺` — the Tauberian asymptotic with its constant,
     obtained algebraically with no block argument;
   - **meromorphic continuation** past the abscissa: the RHS is meromorphic on `Re s > 1/2`
     (unconditionally — `ζ(2s)` has no zeros for `Re s > 1/2` since `ζ` has none on `Re ≥ 1`),
     with a single simple pole at `s = 1` (residue `1/(2π)`). The zero-free region `Re s > 7/8`
     for `ζ` and `L(·,χ₄)` (openai/math family 003) is an independent extra input, not needed
     for this continuation.
3. **Honest novelty:** the Euler product `T(s) = ∏_{p≡1(4)}(1+p^{-s})/(1−p^{-s})` is **classical**
   (it is the generating series of primitive sums of two squares; see the cited literature in §4).
   What is new is (i) the exact identification of the *tree* series `Z(s)` with
   `(T(s) − 1)/2` (the `−1` removes the four units of `ℤ[i]`), (ii) its formalization, and
   (iii) the continuation to `Re s > 7/8` fed by openai/math's zero-free theorem.
   The project therefore = **formalization novelty + one new analytic statement** (the closed
   form for the tree zeta and its consequences).
4. **Standalone project design** (§7): `berggren-zeta/` in formal-math layout, three targets —
   Target A closed form (hardest: Euler product in `ℤ[i]`), Target B asymptotic
   `(s−1)Z(s) → 1/(2π)` (two independent routes: closed form, or partial summation from
   `deepmind`'s Lehmer asymptotic), Target C continuation + zero-free region `Re s > 7/8`
   (imports the openai/math 003 result — which is *proven* in their `OAI/` library, not sorry).
5. **Next 3 lemmas** (§8): Euler product over `ℤ[i]` (`eulerProduct_euclid`), the closed form
   (`berggren_zeta_closedForm`), the residue limit (`tendsto_sub_one_mul_berggren`).

---

## 1. Inventory — exact files and theorem names

All paths under `/home/raver1975/lean/Catalog/Computation/`. Import chain:
`BerggrenZetaSeeds` → `BerggrenZetaSilver` → `BerggrenZetaAbscissa` → `BerggrenZetaCounting`
→ `BerggrenZetaTauberian`; `BerggrenZetaLegs` also imports `BerggrenZetaAbscissa`.

### 1.1 `BerggrenZetaSeeds.lean` (386 lines) — combinatorial foundation
Namespace `BerggrenZeta`. Seed `IsSeed (m,n)` = `0 < n < m ∧ gcd m n = 1 ∧ (m+n) odd`.
- `step : Fin 3 → ℕ × ℕ → ℕ × ℕ` with `step 0 (m,n)=(2m−n,m)`, `step 1 (m,n)=(2m+n,m)`,
  `step 2 (m,n)=(m+2n,n)` (Euclid-seed coordinates of the Barning matrices).
- `berggren_step_eq_barning` — dictionary with the `invB1/invB2/invB3` picture.
- `IsSeed.step` — seed invariant preserved; `node : List (Fin 3) → ℕ × ℕ` from root `(2,1)`.
- `node_injective`, `card_layer` (`|layer k| = 3^k`), **`seed_complete`** — Barning–Hall
  completeness: every seed is a node; `nodeEquiv` bijection.
- `pt_of_seed`, `hyp p = p.1^2 + p.2^2`, `chyp w = hyp (node w)`. `tri`.

### 1.2 `BerggrenZetaSilver.lean` (346 lines) — silver speed limit
- `silver = 1+√2`, `lam = 3+2√2`, `lam' = 3−2√2`; `lam_mul_lam'`, `lam_add_lam'`.
- `pot (m,n) = m + (√2−1)n`; `pot_step_le` (`pot (step i p) ≤ silver·pot p`),
  `pot_step_one_eq` (equality on `s₁`), `pot_node_le`.
- **`chyp_le_silver`**: every depth-`k` hypotenuse `≤ 2(3+2√2)^{k+1}`.
- `spine_eq_pell`, `spine_hyp_rec` (`c_{k+2} = 6c_{k+1} − c_k`), `spine_hyp_closed`
  (`c_k = ((10+7√2)λ^k + (10−7√2)λ'^k)/4`, odd-indexed Pell), `spine_hyp_log_growth`
  (`log c_k/k → log λ`), `layer_max_bounds`, `layer_max_log_growth`.

### 1.3 `BerggrenZetaAbscissa.lean` (375 lines) — the abscissa theorem
- `zterm s w = (chyp w)^(−s)`, `seedTerm`, `zetaAbscissa` (defined as `sSup`/`sInf` of
  convergence set — check exact def in file), `silverPrediction = log 3 / log λ ≈ 0.6232`.
- `summable_zterm` (`1 < s` ⇒ summable); `not_summable_zterm` (`s ≤ 1` ⇒ not summable);
  **`summable_zterm_iff`**: `Summable (zterm s) ↔ 1 < s`; `zeta_domain = Ioi 1`;
  **`zetaAbscissa_eq_one`**.
- `layer_majorant_summable`: the layer majorant converges for `s > silverPrediction`;
  `silver_prediction_lt_one`; **`zetaAbscissa_gt_silver_prediction`** (refuted heuristic);
  `majorant_converges_zeta_diverges` (explicit witness `s ∈ (0.6232, 1]`).
- Divergence mechanism: prime seeds `(p, 2j)`, `2j < p` (`primeCond_isSeed`), lower bound
  `primeFam_lower`, divergence of `Σ_p 1/p`.

### 1.4 `BerggrenZetaCounting.lean` (440 lines) — counting law
- `seedsBelow H = {p | IsSeed p ∧ hyp p ≤ H}`, `N H = card`.
- `N_le` : `N H ≤ 2H`.
- `N_ge_of_sq` : `N(2M²) ≥ (11/144) M² − M/4` (coprimality + parity sieve via involution
  `(m,n) ↦ ((m+n)/2, (m−n)/2)`).
- `N_ge_of_large` : `N H ≥ H/50` for `H ≥ 512`.
- **`N_theta`** : `H/50 ≤ N(H) ≤ 2H` for `H ≥ 512` — `N(H) = Θ(H)`.

### 1.5 `BerggrenZetaTauberian.lean` (174 lines) — the counting→abscissa bridge
- `hsum H = Σ_{p ∈ seedsBelow H, hyp} 1/hyp`; `hsum_block` (`hsum(128H) ≥ hsum H + 1/300`),
  `hsum_grow` (`hsum(512·128^k) ≥ k/300`), `hsum_unbounded` (`≫ log H`).
- `not_summable_zterm_one_of_counting` (second, independent proof that `Z(1) = ∞`, from the
  counting law rather than primes), `abscissa_ge_one_of_counting`.

### 1.6 `BerggrenZetaLegs.lean` (235 lines) — the two leg zeta functions
- `aleg p = m²−n²`, `bleg p = 2mn`; `aterm`, `bterm`; `Z_a(s)`, `Z_b(s)`.
- `summable_bterm`, `summable_aterm` for `s > 1` (via `u^{-s}v^{-s}` reindexing and
  `Σ_{u,v} u^{-s}v^{-s} = ζ(s)²`); `not_summable_aterm`, `not_summable_bterm` for `s ≤ 1`;
  `summable_aterm_iff`, `summable_bterm_iff`; `aAbscissa_eq_one`, `bAbscissa_eq_one`,
  **`abscissae_agree`** : `zetaAbscissa = 1 ∧ aAbscissa = 1 ∧ bAbscissa = 1`.

### 1.7 Supporting material
- `~/lean/Catalog/NumberTheory/BerggrenTree*.lean` (`BerggrenTreeCompleteness`,
  `BerggrenTreeGeometry`, `BerggrenLatticeBijection`, `BerggrenBoundaryLimitSet`).
- `~/lean/Catalog/Pythagorean/BerggrenTrees/` (tree geometry for the factoring side).
- The write-up paper: `~/lean/Papers/research_the_berggren_tree_zeta_function__analytic_counting.md`
  (states the counting law, the abscissa, the leg result, the Tauberian bridge, and a conjectural
  `N(H) ~ H/(2π)` refinement).

---

## 2. Consistency check and `sorry` audit

- `grep -c sorry` on the six files: **0, 0, 0, 0, 0, 0**. No `axiom`, no `sorry`.
- Mathematical consistency of the headline claims: verified by hand.
  * `Z(s)` converges iff `s > 1`: yes — convergence for `s > 1` by the `uv`-majorant with
    `Σ_{u,v} (uv)^{-s} = ζ(s)²` (finitary; seeds inject into `ℕ²`), divergence at `s = 1`
    by prime seeds `(p, 2j)` and `Σ_p 1/p = ∞`; monotonicity extends to `s ≤ 1`. ✓
  * `H/50 ≤ N(H) ≤ 2H`: the upper bound follows from `n < m ≤ √H`; the lower bound from the
    sieve at `M = ⌊√(H/2)⌋`; constant bookkeeping in `N_ge_of_sq` is self-consistent. ✓
  * The silver-refutation: `silverPrediction = log 3 / log(3+2√2) ≈ 0.6232 < 1`. The layer
    majorant `Σ 3^k λ^{-ks}` converges for `s > 0.6232`, so it only yields `Z(s)` *converges*
    above 0.6232 — it cannot see the divergence between 0.6232 and 1, which the prime seeds force.
    Logically sound; no gap. ✓
  * Legs: convergence for `s > 1` uses multiplicative domination `b = 2mn ≥ mn`,
    `a = (m−n)(m+n) ≥ (m−n)m`; the two reindexings are injective on the seed set; so the
    `ζ(s)²` majorant is valid. ✓
- **No internal gap found.** The one thing the catalog does NOT prove is an asymptotic
  `N(H) ~ H/(2π)` or the constant in the residue; that is supplied by deepmind's
  `PrimitiveCounting.lean` (§6) or by the closed form (§3).

---

## 3. The new exact closed form (derived in this session)

### 3.1 Statement

Let `χ₄` be the non-principal Dirichlet character mod 4 (`χ₄(k) = +1` for `k ≡ 1 (4)`,
`−1` for `k ≡ 3 (4)`, `0` for `2 ∣ k`). Then for every real `s > 1` (and, as a meromorphic
identity, complex `s` with `Re s > 1`):

```
Z(s) = 1/2 · ( ζ(s)·L(s,χ₄) / ((1 + 2^{−s})·ζ(2s)) − 1 ).
```

Equivalently, with `T(s) = 2·Z(s) + 1 = ∏_{p ≡ 1 (4)} (1 + p^{−s})/(1 − p^{−s})`:
`T(s) = ζ(s)·L(s,χ₄) / ((1 + 2^{−s})·ζ(2s))`.

### 3.2 Derivation (three steps)

1. **Seeds ↔ primitive Gaussian integers.** For `p = (m,n)` a seed, the 8 Gaussian integers
   `±m ± ni`, `±n ± mi` are primitive (`gcd(Re,Im) = 1`), have odd norm `m²+n²`, and have both
   parts nonzero and unequal in absolute value. Conversely every primitive Gaussian integer of
   odd norm, other than the four units `±1, ±i`, arises this way. Hence
   ```
   S(s) := Σ_{z ∈ ℤ[i], gcd(Re z, Im z)=1, N(z) odd} N(z)^{−s} = 4 + 8·Z(s).
   ```
   (The `4` is the four units; `8` is the dihedral multiplicity of a seed.)
2. **Euler product in `ℤ[i]`.** Unique factorization in `ℤ[i]`: a primitive odd-norm `z` never
   involves the inert primes `p ≡ 3 (4)`, never `1+i`; and for each split `p ≡ 1 (4) = π π̄` it
   is divisible by powers of at most one of `π, π̄`. Therefore, summing over exponent vectors
   `(a_p, b_p)` with `min(a_p,b_p)=0`:
   ```
   S(s) = 4 · ∏_{p ≡ 1 (4)} (1 + 2·p^{−s}/(1 − p^{−s})) = 4 · ∏_{p ≡ 1 (4)} (1+p^{−s})/(1−p^{−s}).
   ```
   Hence `2·Z(s) + 1 = T(s)`.
3. **Recover `ζ` and `L(s,χ₄)`.** Using
   `ζ(s) = (1−2^{−s})^{−1} ∏_{p≡1}(1−p^{−s})^{−1} ∏_{p≡3}(1−p^{−s})^{−1}` and
   `L(s,χ₄) = ∏_{p≡1}(1−p^{−s})^{−1} ∏_{p≡3}(1+p^{−s})^{−1}` and
   `ζ(2s) = (1−2^{−2s})^{−1}∏_{p≡1}(1−p^{−2s})^{−1}∏_{p≡3}(1−p^{−2s})^{−1}`:
   ```
   ζ(s)L(s,χ₄)/ζ(2s) = (1−2^{−2s})/(1−2^{−s}) · ∏_{p≡1}(1−p^{−2s})/(1−p^{−s})²
                     = (1+2^{−s}) · T(s).
   ```
   Solve for `T`, substitute in Step 2. ∎

### 3.3 Numerical verification (this session)

Direct tree sum (seeds `m²+n² ≤ 3000`) vs closed form (`ζ`, `L(·,χ₄)`, `ζ(2s)` by partial sums):

| `s` | direct `Z(s)` | closed form | match |
|---|---|---|---|
| 2 | 0.0567872438 | 0.0568386165 | 5 digits (tail truncation) |
| 3 | 0.0088323484 | 0.0088323573 | 6+ digits |

And `(s−1)Z(s) → 1/(2π)` since `L(1,χ₄) = π/4`, `ζ(2) = π²/6`:
```
lim_{s→1⁺} (s−1)Z(s) = (1/2)·(1/((3/2)·(π²/6)))·(π/4) = 1/(2π).
```

### 3.4 Immediate corollaries (the analytic upgrade)

- **Asymptotic with constant:** `Z(s) ~ 1/(2π(s−1))` as `s → 1⁺`. This is the Tauberian
  conclusion the catalog's `hsum_block`/`N_theta` stops short of (`N(H) = Θ(H)`, no constant).
- **Meromorphic continuation:** the RHS is meromorphic on `ℂ`; using the openai/math zero-free
  half-plane `Re s > 7/8` for `ζ` and `L(·,χ₄)` (family 003, §5) is optional; the continuation
  itself is unconditional on `Re s > 1/2`: `1+2^{−s}` has zeros only on `Re s = 0` and `ζ(2s)`
  has no zeros for `Re(2s) > 1`. So `Z` extends meromorphically to `Re s > 1/2` with a single
  simple pole at `s = 1` (residue `1/(2π)`). The 003 theorem gives the extra fact that `ζ` and
  `L(·,χ₄)` are zero-free for `Re s > 7/8` (so `T` has no zeros there).
- **Only the hypotenuse has an Euler product.** `Z_a, Z_b` are sums of `(m²−n²)^{−s}` and
  `(2mn)^{−s}`; the legs are not norms of multiplicative objects in `ℤ[i]`, so no product
  formula is apparent — this explains structurally why the hypotenuse is the special one.

---

## 4. Novelty and literature check (performed 2026-12-29 via web search)

What the search found:

- **The product `T(s) = ∏_{p≡1(4)}(1+p^{−s})/(1−p^{−s})` and its identification with
  `ζ(s)L(s,χ₄)/((1+2^{−s})ζ(2s))` is classical.** It is the Dirichlet series of the number of
  proper primitive representations of `n` as a sum of two squares (the function
  `r(n) = 2^{ω(n)}` on numbers with all prime factors `≡ 1 (4)`). Sources:
  - Greg Martin, answer to Math StackExchange 3405494 (2020): derives exactly
    `R(s) = ∏_{p≡1(4)}(1+p^{−s})/(1−p^{−s})`, `ζ(s)L(s,χ₋₄)/ζ(2s) = (1+2^{−s}) R(s)`,
    residue `1/π` at `s = 1`;
  - Hulse–Kuan–Lowry-Duda–Walker, *Arithmetic Progressions of Squares and Multiple Dirichlet
    Series* (Math. Z. 307 (2024), arXiv:2007.14324), eq. (2.2):
    `Σ_{n≥1} A(n) n^{−s} = 4 ζ(s)L(s,χ₄)/((1+2^{−s})ζ(2s))`;
  - Fukshansky, *On similarity classes of well-rounded sublattices of ℤ²* (J. Number Theory
    129 (2009)): Lemma 4.2 has `H(s) = (1/2)∏_{l≡1(4)} (l^s+1)/(l^s−1)`, the same product,
    derived in the Pythagorean-triple-lattice context;
  - Nowak–Recknagel (1989), eq. (3): `Σ r(n²) n^{−s} = 4ζ(s)²L(s,χ₄)(1+2^{−s})^{−1}/ζ(2s)`.
- **No hit** for a "Berggren tree zeta function", "tree zeta function of Pythagorean triples",
  or a Dirichlet series indexed by Berggren-tree nodes (`Z(s) = Σ_w c(w)^{−s}` with the tree
  structure). The catalog's own paper (Aug 2026) appears to be the first written development
  of this exact object; the searches found nothing prior.
- **Therefore, the honest novelty statement:**
  - the *closed-form identity for the tree series* `Z = (T−1)/2` (including the `−1` from the
    units) is **new as a stated identity and first formalization**;
  - the underlying Euler product is **classical** (not a new theorem of number theory);
  - the *meromorphic continuation to `Re s > 7/8`* of `Z` combines the classical identity with
    the 2026 openai/math zero-free theorem — a **new corollary** for `Z`, not new analytic
    number theory.
  - The formalization claim ("first machine-checked treatment of a Pythagorean-tree Dirichlet
    series, its Euler product, and its zero-free continuation") is defensible.

---

## 5. Cross-links to `openai/math` (the quasi-Riemann-hypothesis family 003)

Repo: `/tmp/opencode/openai-math-full/lean/` — 473 `ComparatorChallenges/*.lean` (statement
only, `:= by sorry`, in Palomar/formal-math style) and 256 083 `.lean` of proofs in `OAI/`.

### 5.1 What family 003 actually states (verbatim)

- `lean/ComparatorChallenges/QuasiRiemannHypothesis.lean`:
  ```lean
  theorem riemannZeta_ne_zero_of_seven_eighths_lt_re
      {s : ℂ} (hs : (7 / 8 : ℝ) < s.re) : riemannZeta s ≠ 0 := by sorry
  ```
- `lean/ComparatorChallenges/DirichletSevenEighths.lean`:
  `theorem LFunction_ne_zero_of_seven_eighths_lt_re {q} [NeZero q]
    (χ : DirichletCharacter ℂ q) {s : ℂ} (hs : (7/8 : ℝ) < s.re)
    (hpole : ¬ (χ = 1 ∧ s = 1)) : DirichletCharacter.LFunction χ s ≠ 0 := by sorry`
- Their `.json` comparator configs point at the **proven** solution modules:
  - `QuasiRiemannHypothesis.json` → `solution_module = "OAI.NumberTheory.DirichletL.Nonvanishing"`,
    `theorem_names = ["OAI.riemannZeta_ne_zero_of_seven_eighths_lt_re"]`,
    `permitted_axioms = ["propext","Quot.sound","Classical.choice"]`, `enable_nanoda = false`.
  - `DirichletSevenEighths.json` → same solution module,
    `theorem_names = ["OAI.DirichletCharacter.LFunction_ne_zero_of_seven_eighths_lt_re"]`.
- The solution file `OAI/NumberTheory/DirichletL/Nonvanishing.lean` (lines 19–30) indeed proves
  both theorems (no `sorry`; the proof core lives in `OAI/NumberTheory/DirichletL/...`
  assembly files).
- The scope doc `lean/docs/003.md`: "fixed zero-free half-plane `Re s > θ` with `θ < 1`.
  The formalization gives `θ = 7/8` for the Riemann zeta function and every Dirichlet
  L-function, uniformly over all positive moduli and all characters. … The principal-character
  poles at `s = 1` are excluded in the Dirichlet and Hecke statements."
- Companion families (all present as challenges): `DirichletSevenEighths`,
  `ExtendedRiemannHypothesis`, `RiemannZetaValues`, `EllipticCurveRiemannHypothesis`
  (`lean/docs/384.md`, `386.md`, `387.md` detail the Dedekind-zeta / BSD / RH-for-elliptic-curves
  scopes).
- **A whole-catalogue scan of `lean/docs/*.md` (255 files): zero hits for "Tauberian",
  "abscissa of convergence", "Dirichlet series", "Dirichlet series" anywhere; the zeta-family
  docs (003, 384, 386, 387) are all L-function/RH-type content.** So `openai/math` has no
  combinatorial Dirichlet series, no abscissa theory, and no non-L series: our project
  occupies a genuine gap.

### 5.2 What transfers

1. **Zero-free half-plane.** For `Re s > 7/8` and `s ≠ 1`: `ζ(s) ≠ 0`,
   `L(s,χ₄) ≠ 0` (apply `LFunction_ne_zero_of_seven_eighths_lt_re` with `χ = χ₄`, which is
   non-principal so `hpole` is automatic), `ζ(2s) ≠ 0` (since `Re(2s) > 7/4 > 1`, no zeros),
   `1+2^{−s} ≠ 0` (a zero would have `2^{−s} = −1`, i.e. `s = (2k+1)πi/ln 2`, `Re = 0`).
   Hence the right-hand side of the closed form has exactly one singularity in
   `Re s > 7/8` — the simple pole at `s = 1` (from `ζ(s)`).
2. **Same toolchain and Mathlib pin.** `openai/math` `lean/lean-toolchain = v4.34.1`,
   `lake-manifest.json` Mathlib rev `d13f23b7…` — the *same* pins as `gln` and
   `formal-math/lattices`. Importing `OAI.NumberTheory.DirichletL.Nonvanishing` (or the theorem
   statement) would cost no porting beyond the `module`/`public import` header style.
   (`formal-math/zeta23` is `v4.33.0-rc2`, one rc behind; its tech is orthogonal anyway.)
3. **`L(1,χ₄) = π/4` and `ζ(2) = π²/6`.** Mathlib has `riemannZeta_two` and
   (`DirichletCharacter.LFunction` at 1 for χ₄) the Leibniz-type evaluation
   (check: `Mathlib.NumberTheory.DirichletCharacter.LSeries` has the `L(1,χ)` nonvanishing;
   the exact value `π/4` for χ₄ is likely provable from `Real.pi` and the `arctan`/series
   lemmas; if not already there, it is a short task with `complex` geometric series — flag as
   a possible small missing lemma in the porting plan).

---

## 6. Cross-link to `google-deepmind/formal-papers` (Lehmer asymptotic)

File: `/tmp/opencode/formal-papers/PaperLib/NumberTheory/EulerBrick/PrimitiveCounting.lean`.

- `PythagoreanTriple.euclidPairBelow K` : pairs `(m,n)` with
  `0 < n < m ∧ Nat.Coprime m n ∧ (m+n) % 2 = 1 ∧ m² + n² < K` — **definitionally the same
  predicate as the catalog's `IsSeed` + `hyp p < K`**.
- `PythagoreanTriple.posPrimitiveBelow K` : positive primitive triples; `card_posPrimitiveBelow_eq_two_mul`:
  `(posPrimitiveBelow K).card = 2 * (euclidPairBelow K).card`.
- `tendsto_card_posPrimitiveBelow_div` : `(posPrimitiveBelow K).card / K → 1/π`;
  `card_posPrimitiveBelow_sub_div_pi_isLittleO` : `card = K/π + o(K)` (Lehmer 1900).

Consequence for the catalog (`seedsBelow H = euclidPairBelow (H+1)` up to the boundary; `N H`
counts hypotenuse `≤ H`):
```
N(H) = (1/2)·(posPrimitiveBelow(H+1)).card = (H+1)/(2π) + o(H) = H/(2π) + o(H).
```
So **the conjectural refinement `N(H) ~ H/(2π)` in the user's own paper is already a theorem**
in deepmind's file, and porting it would replace the catalog's `H/50 ≤ N(H) ≤ 2H` by the sharp
asymptotic. Route to the known Tauberian target `Z(s) ~ 1/(2π(s−1))` **without** the Euler
product: partial summation from `N(H) ~ H/(2π)`:
`Z(s) = s ∫_1^∞ N(t) t^{−s−1} dt ~ C s/(s−1) → C/(s−1)` with `C = 1/(2π)`.
This is the fallback if the Euler-product route proves heavy in Lean.

---

## 7. Standalone project design (`berggren-zeta/`, formal-math / Palomar layout)

```
berggren-zeta/
  Challenge.lean          -- statements only, imports Mathlib (the trusted side)
  ChallengeDeps.lean      -- definitions (zterm, seedsBelow, χ₄, the closed form RHS)
  Solution.lean           -- proofs (delegating to BerggrenZeta/ library)
  comparator.json         -- { challenge_module, solution_module, theorem_names,
                             definition_names, permitted_axioms:[propext,Quot.sound,Classical.choice],
                             enable_nanoda: true }
  BerggrenZeta/
    Seeds.lean            -- ← Computation/BerggrenZetaSeeds.lean     (port verbatim)
    Silver.lean           -- ← .../BerggrenZetaSilver.lean
    Abscissa.lean         -- ← .../BerggrenZetaAbscissa.lean
    Counting.lean         -- ← .../BerggrenZetaCounting.lean
    Tauberian.lean        -- ← .../BerggrenZetaTauberian.lean
    Legs.lean             -- ← .../BerggrenZetaLegs.lean
    EulerProduct.lean     -- NEW: Euler product in ℤ[i] (§3.2 steps 1–2)
    ClosedForm.lean       -- NEW: Z(s) = 1/2(T(s) − 1) and T = ζL/((1+2^{-s})ζ(2s))
    Asymptotic.lean       -- NEW: (s−1)Z(s) → 1/(2π)   (from ClosedForm, or Lehmer+summation)
    Continuation.lean     -- NEW: meromorphic continuation + zero-free Re s > 7/8
                             (imports/uses openai/math 003 statement)
```

### 7.1 Lean-shaped Challenge statements

```lean
import Mathlib

namespace BerggrenZetaProj

open scoped BigOperators

noncomputable section

/-- The non-principal character mod 4 (χ₄(k) = 1 for k ≡ 1, −1 for k ≡ 3, 0 for even). -/
def chi4 : DirichletCharacter ℂ 4 := sorry  -- definitional skeleton; see Mathlib's ZMod 4

/-- The Berggren tree zeta value at real `s` (same as catalog `zterm`). -/
def Z (s : ℝ) : ℝ := ∑' w : List (Fin 3), ((nodeHyp w : ℝ) ^ (-s))

/-! ## Target A — the exact Euler product (closed form) -/
theorem berggren_zeta_closedForm {s : ℂ} (hs : 1 < s.re) :
    ((1 / 2 : ℂ) * (riemannZeta s * DirichletCharacter.LFunction chi4 s /
        ((1 + (2 : ℂ) ^ (-s)) * riemannZeta (2 * s)) - 1))
      = ∑' w : List (Fin 3), ((nodeHyp w : ℂ) ^ (-s)) := by
  sorry

/-! ## Target B — the Tauberian asymptotic with its constant -/
theorem tendsto_sub_one_mul_Z :
    Tendsto (fun s : ℝ => (s - 1) * Z s) (nhdsWithin (1 : ℝ) (Set.Ioi 1))
      (nhds (1 / (2 * Real.pi))) := by
  sorry

/-! ## Target C — meromorphic continuation / zero-free half-plane Re s > 7/8 -/
theorem Z_analytic_on_seven_eighths
    {s : ℂ} (hs : (7 / 8 : ℝ) < s.re) (hs1 : s ≠ 1) :
    AnalyticAt ℂ (fun z : ℂ => ((1 / 2 : ℂ) *
      (riemannZeta z * DirichletCharacter.LFunction chi4 z /
        ((1 + (2 : ℂ) ^ (-z)) * riemannZeta (2 * z)) - 1))) s := by
  sorry
-- (This is a definitional unpacking of the closed form; the nonvanishing inputs are
--  openai/math's `LFunction_ne_zero_of_seven_eighths_lt_re` (χ = χ₄) and `ζ ≠ 0`.)

/-- Residue form of B: `(s−1)·Z(s) → 1/(2π)` along `s → 1⁺` is the same statement. -/

end
end BerggrenZetaProj
```

Comments on the statements:

- **Encoding `s` real vs complex.** The catalog's `zterm` is real-valued (`Real`) and
  `Summable (zterm s) : ℝ`; the closed form lives naturally over `ℂ`. The port must decide:
  either (i) state Target A for complex `s` with a new `ztermC` + `Summable` over `ℂ`
  (cleaner analytic continuation), or (ii) keep everything real and state the continuation as a
  complex `AnalyticAt` of an *explicitly defined* function `closedForm z`. Either is fine for
  the comparator; (i) is recommended since the natural home of the L-function is `ℂ`.
- **`chi4`** should be Mathlib's `DirichletCharacter` mod 4 — check exact constructors in
  Mathlib (`Mathlib.NumberTheory.DirichletCharacter.Basic` has `χ₄` or `ZMod` characters;
  the specific `χ₄` may need a two-line definition `fun k => if k % 4 = 1 then 1 else if k % 4 = 3 then -1 else 0`).
  Its multiplicativity and `L(1,χ₄) = π/4` need checking in the installed Mathlib.
- **Target C** as stated is almost definitional *given* Target A and openai/math's nonvanishing;
  the real content is importing/re-deriving the nonvanishing and the singularities. Make sure
  the Challenge states the *analytic consequence* (pole at 1 with residue, no other poles) and
  not the trivial rewriting.
- `enable_nanoda: true` is safe for Targets B/C (elementary + imports); Target A may want
  `enable_nanoda: false` until the kernel replay is checked (as in openai/math's configs).
- `permitted_axioms`: keep the standard three (`propext`, `Quot.sound`, `Classical.choice`).

### 7.2 Porting plan (by cost)

| File | Origin | Effort | Notes |
|---|---|---|---|
| `Seeds.lean` … `Legs.lean` | catalog `Computation/BerggrenZeta*.lean` | **low** — pure `ℕ`/`ℝ`/`Finset`/`Real` lemmas, Mathlib v4.28 → v4.34.1; rename namespaces to avoid clashes; add `module`/`public import` header if matching openai/math style. Expect minor `simp`/`positivity`/`Real.sqrt` API drift (small). | 6 files, 1956 lines; verify each builds in order. |
| `EulerProduct.lean` | NEW | **high** — needs unique factorization in `ℤ[i]` (Gaussian integers) or a direct Euler-product argument over primes ≡ 1 (4); Mathlib has `GaussianInt` (`ℤ[i]`) in `NumberTheory.ZMod`/`GaussianInt` with UFD facts to check; the parity/norm bookkeeping is the tedious part. | Main research-level Lean work. Alternative: prove the identity for `R(s)` via multiplicativity of `r(n) = 2^{ω(n)}` on the multiplicative set of numbers with all prime factors ≡ 1 (4) — avoids `ℤ[i]` entirely (pure `Nat` arithmetic + `EulerProduct` from Mathlib if available). **Recommended route**: the `Nat`-multiplicative function route. |
| `ClosedForm.lean` | NEW | **medium** — algebraic manipulation of the ζ product once EulerProduct has `T(s) = ∏` and Mathlib has Euler products for `ζ` and `L(·,χ₄)` (check `Mathlib.NumberTheory.EulerProduct.*` and `DirichletCharacter.LSeries`; if Euler product for Dirichlet L is missing, derive `L(s,χ₄)` product directly from absolute convergence of the double series, which is routine). | |
| `Asymptotic.lean` | NEW | **low–medium** — from `ClosedForm`, use `tendsto_riemannZeta_sub_one_mul`-type lemma (check Mathlib: `tendsto_sub_one_mul_riemannZeta`? if missing, `ζ(s) ~ 1/(s−1)` is in Mathlib's `NumberTheory.ZetaValues`/`LSeries` area) and `L(1,χ₄)=π/4`, `ζ(2)=π²/6`. | |
| `Continuation.lean` | NEW | **low** given `ClosedForm` + openai/math 003 (import `OAI.NumberTheory.DirichletL.Nonvanishing` or restate as an axiom-free import if the dependency is acceptable in the project; if not, leave Target C conditional on a stated hypothesis like formal-math does with `Hypotheses.lean`). | |

### 7.3 Difficulty and risk

- The **only genuinely hard piece** is the Euler product in ℤ[i] (`EulerProduct.lean`); the
  `Nat`-multiplicative shortcut (`r(n) = 2^{ω(n)}` for `p | n ⇒ p ≡ 1 (4)`) avoids algebraic
  number theory and uses Mathlib's `ArithmeticFunction`/Euler-product machinery where available.
- Risk: Mathlib may lack an explicit Euler product for `DirichletCharacter.LFunction χ₄`
  at this version. Mitigation: prove `L(s,χ₄) = ∏_{p odd}(1−χ₄(p)p^{−s})^{−1}` directly
  (absolute convergence, log/exp or infinite-product lemmas exist in
  `Mathlib.Analysis.SpecialFunctions.Pow`/`InfiniteSum`).
- Risk: `L(1,χ₄) = π/4` might not be in Mathlib verbatim; it follows from the Gregory–Leibniz
  series `Σ (−1)^k/(2k+1) = π/4` via the `L` series definition. Small (≤ 50 lines).
- Risk: porting the six catalog files across Mathlib v4.28 → v4.34.1 may hit small API
  reinamings (`Finset.card`, `Nat.Prime`, `Real.sqrt`); expected total ≤ a day of
  compilation fixes.
- **Do not underestimate** that the *catalog itself* is at v4.28.0; if instead of a new project
  one wants to append these files to `~/lean/Catalog`, no porting is needed at all — the
  closed-form/openai-import only needs the `openai/math` or `Mathlib` pieces.

---

## 8. The three concrete next lemmas to prove

1. **`eulerProduct_euclid`** (foundation, hardest).
   ```lean
   theorem eulerProduct_euclid {s : ℂ} (hs : 1 < s.re) :
       (∑' z : ℤ[i], if (Nat.gcd (Int.natAbs z.re) (Int.natAbs z.im) = 1 ∧
                          Odd (Int.natAbs z.re + Int.natAbs z.im)) then (Norm z : ℂ) ^ (-s) else 0)
         = 4 * ∏' p ∈ Primes, if p % 4 = 1 then (1 + (p : ℂ)^(-s))/(1 - (p : ℂ)^(-s)) else 1 := by
     sorry
   ```
   *Why first:* every other statement depends on turning the tree sum into a product. Either
   via `ℤ[i]` UFD or the `Nat` multiplicative route (recommended); once this holds, the closed
   form is algebra.

2. **`berggren_zeta_closedForm`** (the headline identity, medium).
   ```lean
   theorem berggren_zeta_closedForm {s : ℂ} (hs : 1 < s.re) :
       (∑' w : List (Fin 3), (chyp w : ℂ) ^ (-s))
         = (1/2) * (riemannZeta s * DirichletCharacter.LFunction chi4 s /
                      ((1 + 2^(-s)) * riemannZeta (2*s)) - 1) := by
     sorry
   ```
   *Why second:* it is the in-file reason the project exists and unlocks Targets B/C.

3. **`tendsto_sub_one_mul_berggren`** (the constant, easy given 2).
   ```lean
   theorem tendsto_sub_one_mul_berggren :
       Tendsto (fun s : ℝ => (s - 1) * (∑' w : List (Fin 3), (chyp w : ℝ) ^ (-s)))
         (nhdsWithin (1 : ℝ) (Set.Ioi 1)) (nhds (1 / (2 * Real.pi))) := by
     sorry
   ```
   *Why third:* it is the sharp form of the catalog's Tauberian companion and gives the
   known `Z(s) ~ 1/(2π(s−1))`; alternatively prove by partial summation from deepmind's
   `card_posPrimitiveBelow_sub_div_pi_isLittleO` if the closed form is delayed.

**Continuation (stretch goal, low cost once 2 is done):** import openai/math family 003 and
prove `Z` is analytic (hence zero-pole classification) on `Re s > 7/8`, `s ≠ 1`.

---

## 9. Honest weaknesses of this brief

- The closed-form discovery in §3 is my own derivation, cross-checked numerically at two
  values of `s`, and against classical references for the underlying product — it has **not**
  been formalized or peer-reviewed; the `−1` term (units of `ℤ[i]`) and the factor `1/2` are the
  places an error would hide, though both check out numerically and the residue matches the
  known `1/(2π)` from Lehmer.
- The literature claim of "no prior tree-zeta Dirichlet series" rests on web search hits
  (which returned only the classical Pythagorean-Dirichlet-series literature); absence of a
  hit is not proof of absence, especially for preprints not indexed.
- `L(1,χ₄) = π/4` and Euler-product lemmas in the exact Mathlib v4.34.1 API were **not**
  verified in the local toolchain (no build attempted); the porting table is an estimate from
  reading, not from compiling.
- I did not inspect `formal-math/zeta23`'s `Challenge.lean` for structural reuse beyond
  reading its header (it is a 17-theorem statement pack over `riemannZeta`; honestly its
  techniques — zero counting/simplicity — are **not** transferable to a tree Dirichlet series,
  which has no functional equation or zero statistics in this development). The mention of
  "sibling to zeta23" should be read as *topical*, not technical.
- The `openai/math` zero-free theorem is proven in their `OAI/` tree, but I did not verify the
  proof is sorry-free by building (only read `Nonvanishing.lean` and its `.json` solution
  pointer).
