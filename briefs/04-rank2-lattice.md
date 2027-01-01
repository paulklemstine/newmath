# Research Brief 04 — Rank-2 lattice covering radius: catalog inventory → `lattices/` gap → design → novelty

Date: 2026-09-24
Sources read: local Catalog files (exact names below), `anthropics/formal-math` shallow clone at
`/tmp/opencode/formal-math`, `anthropics/crypto-notes` note index at
`/tmp/opencode/research-04/crypto-notes-notes-list.txt`, plus websearch results (Clark–Jagy,
IACR eprint 2009/539, cslib-frontier, TauCeti, openai/math).

---

## 1. Inventory — exact rank-2 theorems in the Catalog

Import chain (all under `/home/raver1975/lean/Catalog/`):

```
Novelty/DiophantineLatticeSpectralGap.lean        (import Mathlib)   <- core definitions
Novelty/DiophantineLatticeGapSpectrum.lean
Novelty/DiophantineLatticeWeightEnumerator.lean
Novelty/DiophantineLatticeReduction.lean
Physics/DiophantineLatticeRankTwoStrict.lean       (561 lines)
Physics/DiophantineLatticeBinaryEnumerator.lean    (496 lines)
Physics/DiophantineLatticeCoveringRadius.lean      (677 lines)  <- exact-μ layer
```

### 1.1 Core definitions (`Novelty/DiophantineLatticeSpectralGap.lean`)

| Decl | Meaning |
|---|---|
| `bil B x y` | bilinear form `∑ i j, x i * B i j * y j` |
| `form B x` | `bil B x x` (energy / squared norm in rational coordinates) |
| `emb : (Fin n → ℤ) → (Fin n → ℚ)` | coercion of integer vectors |
| `PosDef B` | positive-definiteness of the rational Gram matrix |
| `IsMinEnergy B lam` | `∃ v, (∀ w ≠ 0, lam ≤ form B w) ∧ form B v = lam` (attained minimum, λ₁²) |
| `IsInhomMin B lam` | `∃ t, ∀ m, lam ≤ form B (t - emb m)` (inhomogeneous minimum, = μ² when attained) |
| `halfPt v` | `(fun i => v i / 2)` — the packing–covering test point |
| `covering_ge_quarter_min` | `lam / 4 ≤ mu` from any covering bound — the universal packing–covering inequality |
| `form_one` | `form 1 x = ∑ i, x i ^ 2` |

Related: `Novelty/DiophantineLatticeReduction.lean` — `form_congr` (`form (Uᵀ*B*U) x = form B (U *ᵥ x)`),
`covering_ge_quarter_min_congr`; `Novelty/DiophantineLatticeTorsionGap.lean` — `fracPt`.

### 1.2 Rank-2 strict layer (`Physics/DiophantineLatticeRankTwoStrict.lean`)

`bq a b c x y = a*x^2 + b*x*y + c*y^2`; `crossCoeff`; `form_eq_bq`; `bq_change`;
`IsReduced a b c` (catalog convention `0 ≤ b ≤ a ≤ c`, sign-normalized — classical Gauss is `|b| ≤ a ≤ c`);
`reduced_half_lower`; `hex_int_ge_three`; `hex_third_lower` / `hex_third_lower'`;
`reduced_certificate`; `primitive_of_min`; `exists_shear_abs_le`; `exists_reduced_basis`;
`strict_certificate_of_min`; **`rank_two_covering_strict`** (`λ₁/4 < μ`, strict);
`hexForm`; `hex_posDef`; `hex_isMinEnergy`; `hex_two_torsion_gap`; `hex_third_isInhomMin`;
`hexagonal_two_torsion_never_deepest`.

### 1.3 Enumerator (`Physics/DiophantineLatticeBinaryEnumerator.lean`)

`binMat`; `reduced_isMinEnergy`; `reduced_gap_*`; `coverEnum`;
`coverEnum_complete_invariant`; `reduced_covering_two_sided`;
`reduced_covering_upper` (μ² ≤ `(a + |b| + c)/4` by coordinate rounding).

### 1.4 Exact covering radius (`Physics/DiophantineLatticeCoveringRadius.lean`)

Formula and structure layer:
- `covRad a b c = a*c*(a - b + c) / (4*a*c - b*b)` — **exact covering radius SQUARED** in rational coordinates for a reduced form.
- `deepHole`, `disc_pos`, `covRad_shift`, `bq_ge_linear_int` / `int_shifted_nonneg`.
- `deepHole_isInhomMin` — the deep hole attains `IsInhomMin` (attainment!).
- `deepHole_weight_bound`, `bary_lower` / `bary_upper` (Lagrange identity), `min_of_three_le`.
- `binary_covering_le`, **`binary_covering_radius_eq`** (μ² = `covRad`), `covRad_sub_quarter_min`
  (quantitative gap: `covRad - lam/4 = … ≥ 0`), `covRad_gt_quarter_min`, `covRad_ge_two_torsion`,
  **`covRad_eq_two_torsion_iff`** (μ² = 2-torsion radius iff `b = 0`, rectangular),
  `covRad_le_half_max`, `square_covRad` (μ² = 1/2 for `ℤ²`... i.e. the square), `hex_covRad` (1/3),
  `hex_deepHole`.
- Bridge layer: `covering_data_of_basis`, `bq_covering_radius_of_min`,
  **`rank_two_covering_radius`**, `covRad_ge_third`,
  **`covRad_eq_third_iff`** (μ² = λ₁/3 iff `b = a ∧ c = a`, i.e. hexagonal),
  **`rank_two_covering_ge_third`** (sharp rank-2 bound `μ ≥ λ₁/3`).

All statements are over `ℚ` with `Matrix (Fin n) (Fin n) ℚ` Gram matrices and `Fin n → ℚ` vectors;
the metric is *squared* norm (`form`), never `sqrt`.

---

## 2. Gap table — what rank-2 exact results could supply to `lattices/`

Target: `/tmp/opencode/formal-math/lattices/` (Lean `v4.34.1`, pin file
`/tmp/opencode/formal-math/.github/pins/lattices.env`, `MANUAL_ONLY=1`, checks take 3–4 h).

| lattices/ artifact (file + decl) | what it has | what is missing (rank-2) | catalog lemma that fills it | port cost |
|---|---|---|---|---|
| `proof/QL/Lattice/Geometry/Heuristic.lean`: `gh`, `gap`, `gh_div_lam_smul`, `volume_ball_gh` | Gaussian heuristic `gh` and its λ-gap, general `n` | no exact `gh`-vs-μ statement in dim 2 (no instance `n = 2` where `gh` is compared to a *computed* μ) | `hex_covRad`, `square_covRad`, `rank_two_covering_radius` supply the exact μ for `A₂` and `ℤ²` | low (numbers are rational) |
| `proof/QL/Lattice/Reduce/Nearest.lean`: `distanceTo_sq_le`, `distanceTo_le_sqrt_mul_lam` (`μ ≤ √r·λ_r/2`, pointwise) | upper bound on `Metric.infDist t X` for each `t` | **lower** bounds, exact value, equality cases | `covering_ge_quarter_min` (μ ≥ λ₁/4), `rank_two_covering_ge_third` (μ ≥ λ₁/3 in rank 2), `binary_covering_radius_eq` (exact) | medium (ℝ/`IsDiscreteLattice` bridge) |
| `proof/QL/Algo/Lattice/Rat/Covering.lean`: `covering_transference` (Ban93: `2·λ₁(L*)·μ ≤ n`), `tailFn` | transference inequality, general `n` | rank-2 strengthening: direct `μ ≥ λ₁/3` with equality case, no dual needed | `rank_two_covering_ge_third`, `covRad_eq_third_iff` | medium |
| whole project: **no `coveringRadius` definition** — only pointwise `Metric.infDist t L` (`proof/QL/Lattice/Euclid/Short/Distance.lean`: `distanceTo_le`) | pointwise bounds | the sup `μ(L)` itself, and **attainment** `∃ t, infDist t L = μ L` | `deepHole_isInhomMin` + `binary_covering_radius_eq` (existence of an attained deep hole) | medium–high (define `coveringRadius` as `sSup`, then prove rank-2 case) |
| `Challenge/Paper1.lean`: `QL.P01.theorem_Db` ("densest rank-one submodule in rank two"), `theorem_D_NTRU`; `PaperDetails/P01/Integral.lean` `RankTwo.gram` (Def 17.7); `PaperDetails/P01/PartTwo.lean` NTRU statements | statements only (`sorry` challenges) about rank-2 module lattices | a rank-2 geometry base case: reduction to a canonical basis + exact inhomogeneous minimum | `exists_reduced_basis`, `exists_shear_abs_le`, `rank_two_covering_radius` | high (module-lattice API) |
| `proof/QL/Lattice/Slope/RankTwo.lean` (`QL.Degree.*`, P01 §18) | rank two only as HN-slope/degree bookkeeping | rank-2 *metric* geometry (nothing about norms/covering) | whole §1.4 layer | high (different subsystem) |
| `proof/QL/Lattice/Euclid/Short/Minima.lean`: `lam_*` family (`lam_le`, `lam_mono`, `exists_shortest`, `isLeast_lam_one` …) | successive minima machinery, port target | exact rank-2 relation between `lam 1` and μ | `rank_two_covering_ge_third` restated over `successiveMinimum` | medium (this file is the natural neighbor) |
| external: cslib-community/cslib-frontier `CslibFrontier/Foundations/Analysis/Lattice/CoveringRadius.lean` | `coveringRadius` def, attainment, `λ₁/2 ≤ μ ≤ n·λ_n/2`, exact dim-1 formula, dim-2 **upper** bound `coveringRadius_le_div_sqrt_two_of_finrank_eq_two` | **no exact dim-2 formula anywhere** | `binary_covering_radius_eq` is strictly stronger | — (comparison point, not a target) |

**Summary of the gap:** `lattices/` has the general framework (successive minima, Gaussian heuristic,
transference, pointwise `infDist` bounds) but *zero* exact covering-radius values, no `coveringRadius`
sup/attainment in rank 2, and no equality-case analysis. The catalog has all three, in exact rational
closed form, with rigidity. This is a clean supply/demand match.

---

## 3. crypto-notes lattice content

- Clone: `/tmp/opencode/research-04/crypto-notes` (shallow); note index at
  `/tmp/opencode/research-04/crypto-notes-notes-list.txt` — **223 notes**.
- Filename scan: **0 notes contain "lattice"**; 0 contain `svp`, `cvp`, `ntru`, `module`.
  LWE-adjacent notes: `000024-eitherkem-decoding-or-lwe`, `000055-lpn-to-lwe`, `000056-decoding-to-lwe`,
  `000059-lwe-kem-from-one-instance`, `000062-lwr-from-lwe`, `000063-lpn-lwe-reduction-toolkit`.
  Worst-case-flavored: `000069-lpn-from-worst-case-decoding`, `000070`, `000072`, `000075`, `000079`,
  `000187-3sum-worst-to-average`; plus `000213-additive-basis-conjecture-proof`.
- Content spot-check of `notes/000063-lpn-lwe-reduction-toolkit/README.md`: a Lean library proving
  **15 LPN/LWE reductions** with their loss and running time (uniform-matrix one-time-pad trick,
  Gaussian tail cancellation, short secret, trapdoors). Purely algebraic/probabilistic; **no covering
  radius, no SVP/CVP geometry, no rank-2 lattice claims**.
- **Verdict (filename scan):** no covering-radius lattice content to formalize against. Indirect
  relevance only: worst-case-to-average-case reductions (000069/70/72) rest on lattice problems, and
  the catalog's exact rank-2 μ would be the natural *base case* for instantiating any such reduction
  in dimension 2 — but no note states a claim that needs it.

#### §3 addendum (2026-09-24) — full-clone content scan

The retry clone failed (`fetch-pack: unexpected disconnect`), but the original background clone
finished: **full repo at `/tmp/opencode/crypto-notes`** (4192 `.md` files). Content-level grep
supersedes the filename-only scan above — the filename scan was *right about note names* but
*wrong about the inference* "no lattice content":

- **1016 markdown files mention "lattice"** — concentrated in `notes/000001-threshold-ml-dsa`
  (591 files) and `notes/000012-pq-zcash` (313 files), then `000013-pq-vrf`, `000002-fast-p521-p384`.
  crypto-notes is substantially lattice-heavy; the directory *names* just don't say so.
- **"covering radius" appears in exactly 3 files:**
  1. `notes/000012-pq-zcash/notes/signing/authority-balance-answer.md` — covering radius `ϱ₀` of
     `R^n × (q⁻¹R)^M` used as a **crude volume-counting device**; a sublattice bound
     `ϱ(𝔭ᵢⁿ × …) ≤ √(dq)·ϱ₀` (its "Lemma A2(f)").
  2. `notes/000012-pq-zcash/notes/commitments/field-challenge-stateless-balance.md` — explicit
     bound "lattice `q⁻¹J` has covering radius at most `d/(2√q)`", again a ball-volume argument.
  3. `notes/000071-pke-from-sublinear-gap-bdd/lean/README.md` — "*no appeal to the covering
     radius*" (the smoothing-theorem step deliberately avoids it).
- **CVP / closest-vector** appears in 4 files (`000012 …/release-then-absorb.md`,
  `…/systems/lattice-node-design.md`, `000001 …/aggregate-precomputation.md`,
  `000056-decoding-to-lwe/lean/README.md`).
- **Zero hits** for `rank-2 lattice`, `two-dimensional lattice`, `dimension 2 lattice` — nothing
  rank-2 anywhere.
- Nearest-neighbor note for our purposes: **`000071-pke-from-sublinear-gap-bdd`** — worst-case
  lattice decoding (GapSVP/BDD) → PKE with gap `n^{3/4}`, its own Lean library (proves a Siegel
  variant of LLL with factor `(3/2)^{n/2}`), high-rank asymptotic bounds throughout.

**Refined verdict:** the conclusion *holds, for better reasons*. crypto-notes does have real lattice
content, but it is (a) high-rank (module lattices, rank ≈ 512), (b) **bound-flavored** — covering
radius appears only as an elementary `d/(2√q)`-style volume upper bound, never exact, never as a
computed constant; and (c) explicitly *not* built on covering radius where it matters (000071's
"no appeal to the covering radius"). Nothing there wants an exact rank-2 `covRad`; our library's
audience remains `lattices/` + openai/math families 090/092 (§7), not crypto-notes. No action item.

---

## 4. Novelty assessment

### 4.1 Is the math known? — Yes, the formula is classical

- **Clark–Jagy, "Euclidean quadratic forms and ADC forms II" (Theorem 5.1)** gives, for a
  Minkowski-reduced binary form, `R = √(2ac(a − b + c)/(4ac − b²))` in their metric convention —
  the *identical rational function* as the catalog's `covRad` (up to the √2 convention and the
  catalog's squared, rational-coordinate convention).
- **IACR eprint 2009/539, "Covering Radius of Two-dimensional Lattices"** — Gauss reduction plus a
  circumcentre deep-hole algorithm (the same `deepHole` construction the catalog formalizes).
- Sharp constants are old: covering density optimum Kershner 1939 (`2π/√27`), packings Ryshkov
  (`γ₂ = 2/√3` via `A₂*`).
- **Conclusion: the closed form, the deep-hole algorithm, and the hexagonal/rectangular equality
  cases are all known mathematics. Do not claim math novelty for the formula.**

### 4.2 Prior Lean/Mathlib formalizations — none exact in rank 2

| Project | What exists | Exact rank-2 μ? |
|---|---|---|
| cslib-community/cslib-frontier `…/Lattice/CoveringRadius.lean` | `coveringRadius` def, attainment, `λ₁/2 ≤ μ ≤ n λ_n/2`, exact **dim-1** formula, dim-2 **upper bound** `coveringRadius_le_div_sqrt_two_of_finrank_eq_two` | **no** |
| TauCeti (Lean mathlib PR #21369 covering transference; `NumberField/…/Covering.lean`) | transference-type bounds | no |
| openai/math `lean/docs/092.md` | covering **density** `O(n log n)` result | no |
| facebookresearch/atlas-lean `AIMGeometryProblem81Wanted.lean` | `A₂` universal optimality *stated as a conjecture* | no |
| Mathlib core (checked locally at Catalog's `Mathlib` checkout) | **no** `coveringRadius` / successive-minima files at all | no |
| inSeas0n/lattice-covering-records | records, not formalization | no |

### 4.3 What *is* novel in the catalog layer

1. **Exact rational closed form as a Lean theorem for every reduced binary form**
   (`binary_covering_radius_eq`, `rank_two_covering_radius`) — first exact dim-2 covering radius in
   any proof assistant, per searches.
2. **Attainment machinery** (`deepHole_isInhomMin`, `IsInhomMin` as a *single attained constant*)
   — lattices/ only has pointwise `Metric.infDist`.
3. **Quantitative gap** `covRad_sub_quarter_min` (exact `μ² − λ₁/4`, not just a sign).
4. **Rigidity / equality cases**: `covRad_eq_third_iff` (hexagonal) and
   `covRad_eq_two_torsion_iff` (rectangular), plus strictness `rank_two_covering_strict`.
5. **Completeness**: finite `coverEnum` with `coverEnum_complete_invariant`.

Novelty claim for the project: **formalization novelty, not mathematical novelty** — the honest
pitch is "first machine-checked exact covering radius of rank-2 lattices, with equality cases and a
complete enumerator," not "new formula."

---

## 5. Design — a `Lattice.RankTwo` lemma library + porting plan

### 5.1 Proposed layout (new files, ported catalog content)

```
/home/raver1975/lean/Catalog/Lattice/RankTwo/Basic.lean        -- bq, form_eq_bq, crossCoeff, PosDef transfer
/home/raver1975/lean/Catalog/Lattice/RankTwo/Reduce.lean       -- IsReduced, exists_shear_abs_le, exists_reduced_basis
/home/raver1975/lean/Catalog/Lattice/RankTwo/Covering.lean     -- covRad, deepHole, binary_covering_radius_eq
/home/raver1975/lean/Catalog/Lattice/RankTwo/Rigidity.lean     -- *_eq_*_iff, rank_two_covering_strict, covRad_sub_quarter_min
/home/raver1975/lean/Catalog/Lattice/RankTwo/Enumerator.lean    -- coverEnum + completeness invariant
```

Target (lattices/ side) would be `proof/QL/Lattice/Euclid/RankTwo/*.lean`, namespaced `QL.*`,
using `module` / `public import` headers.

### 5.2 Lean-shaped statements (as they should look in `lattices/`)

```lean
/-- Exact covering radius² of a Minkowski-reduced binary form (port of
`Physics.DiophantineLatticeCoveringRadius.binary_covering_radius_eq`). -/
theorem covRad_eq (a b c : ℚ) (red : IsReduced a b c) (hpd : 0 < 4*a*c - b*b) :
    covRad a b c = a*c*(a - b + c) / (4*a*c - b*b)

/-- The deep hole attains the inhomogeneous minimum (port of `deepHole_isInhomMin`). -/
theorem exists_isInhomMin_of_rankTwo ... : ∃ t : Fin 2 → ℚ, IsInhomMin B (covRad a b c)

/-- Sharp rank-2 packing–covering bound (port of `rank_two_covering_ge_third`). -/
theorem lam₁_div_three_le (L : Submodule ℤ E) (h : latticeRank L = 2) (hL : IsDiscreteLattice L) :
    successiveMinimum L 1 / 3 ≤ coveringRadius L

/-- Rigidity: equality forces the hexagonal form (port of `covRad_eq_third_iff`). -/
theorem coveringRadius_eq_lam₁_div_three_iff ... :
    coveringRadius L = successiveMinimum L 1 / 3 ↔ IsHexagonal (gram L)
```

### 5.3 Porting plan (version pins and risks)

- **Pin mismatch:** Catalog = Lean/Mathlib **v4.28.0** (`/home/raver1975/lean/Catalog/lean-toolchain`,
  `lakefile.toml` `rev = "v4.28.0"`); `lattices/` = **v4.34.1** (`lattices/lean-toolchain`, pins in
  `.github/pins/lattices.env`). Six minor releases apart.
- **Module system:** Catalog files use plain `import Mathlib`; lattices/ requires `module`,
  `public import …`, `public section`. Mechanical but touches every file.
- **Recommended strategy (Option A):** port the *rational core unchanged* (it depends only on
  `Matrix`, `Fin`, `linarith/nlinarith`, all stable v4.28→v4.34), then add **one bridge file**
  transferring `covRad`/`form` results to `Submodule ℤ E` + `successiveMinimum` + `Metric.infDist`.
  Option B (restate everything directly over `EuclideanSpace ℝ (Fin 2)`) is cleaner long-term but
  forces redoing reduction theory over `ℝ` — defer.
- **Difficulty:** rational core ≈ mechanical (1 session, API drift mostly `Matrix` simp lemmas);
  bridge file ≈ 200–400 lines, **medium** (3–5 sessions): main work is constructing
  `IsDiscreteLattice (span ℤ {b₀, b₁})` from a `Fin 2 → E` basis and matching `successiveMinimum`
  against the catalog's `IsMinEnergy`.
- **Risks:**
  1. `Fin 2 → ℚ` Gram convention vs lattices' `Submodule ℤ E` in a real inner-product space —
     the bridge, not the math, is the risk.
  2. Squared-norm (`form`) vs norm (`dist`) — every inequality needs a `sqrt`/`sq` translation;
     keep squared statements and sqrt only at the boundary.
  3. Sign convention: catalog `0 ≤ b ≤ a ≤ c` vs classical `|b| ≤ a ≤ c` — normalize on import
     (`bq_change` shear already exists).
  4. CI: `MANUAL_ONLY=1`, 3–4 h checks — plan for slow feedback; keep new files self-contained.
  5. No `coveringRadius` def in `lattices/` — we must introduce `sSup (range (dist · L))` or reuse
     `Metric.infDist` sup; introducing a new core definition is the highest-friction review item.

---

## 6. Next 3 lemmas to prove

1. **Gram bridge (keystone).** For a basis `b : Fin 2 → E` with rational Gram
   `[[a, b/2], [b/2, c]]`, `IsReduced a b c`, `0 < 4ac − b²`:
   `coveringRadius (span ℤ (Set.range b)) ^ 2 = covRad a b c`
   (port `rank_two_covering_radius` + `covering_data_of_basis`). Everything else consumes this.

2. **Sharp rank-2 lower bound over `successiveMinimum`.** For every discrete rank-2 lattice `L`:
   `successiveMinimum L 1 / 3 ≤ coveringRadius L`
   (port `rank_two_covering_ge_third` through lemma 1; proof shape: `halfPt` test point +
   `min_of_three_le`, i.e. the same three-candidate barycentric argument).

3. **Attainment of the covering radius in rank 2.**
   `∃ t : E, ∀ x ∈ L, ‖t - x‖ = coveringRadius L`
   (port `deepHole_isInhomMin` + `binary_covering_radius_eq` through lemma 1; converts lattices/'
   pointwise `Metric.infDist` bounds into a genuine `sSup`-attained constant, unlocking equality-case
   theorems).

---

### File path index

- Catalog: `/home/raver1975/lean/Catalog/Physics/DiophantineLatticeCoveringRadius.lean`,
  `…/DiophantineLatticeRankTwoStrict.lean`, `…/DiophantineLatticeBinaryEnumerator.lean`,
  `/home/raver1975/lean/Catalog/Novelty/DiophantineLatticeSpectralGap.lean`,
  `…/DiophantineLatticeReduction.lean`, `…/DiophantineLatticeTorsionGap.lean`,
  `/home/raver1975/lean/Catalog/Cryptography/LWE/LatticeProblems.lean` (separate LWE problem layer).
- lattices/: `/tmp/opencode/formal-math/lattices/proof/QL/Lattice/Geometry/Heuristic.lean`,
  `…/Lattice/Reduce/Nearest.lean`, `…/Lattice/Euclid/Short/{Minima,Distance}.lean`,
  `…/Algo/Lattice/Rat/Covering.lean`, `…/Lattice/Slope/RankTwo.lean`,
  `/tmp/opencode/formal-math/lattices/Challenge/Paper1.lean`,
  `/tmp/opencode/formal-math/lattices/PaperDetails/Common/LatticeProblems.lean`,
  `/tmp/opencode/formal-math/lattices/PaperDetails/P01/{RankTwo,Integral,PartTwo}.lean`,
  pin: `/tmp/opencode/formal-math/.github/pins/lattices.env`.
- crypto-notes: `/tmp/opencode/research-04/crypto-notes-notes-list.txt` (223 notes; 0 lattice-named),
  content check `notes/000063-lpn-lwe-reduction-toolkit/README.md`;
  **full clone `/tmp/opencode/crypto-notes`** (4192 md files) — content scan in §3 addendum
  (`000071-pke-from-sublinear-gap-bdd`, `000012-pq-zcash` covering-radius uses).

---

## 7. Cross-links to openai/math families 090 & 092

Sources: `/tmp/opencode/openai-math/CONTENTS.md` lines 2200–2300; scope pages
`lean/docs/090.md`, `lean/docs/092.md` (fetched from raw.githubusercontent.com — the sparse clone
`/tmp/opencode/openai-math-full` contains only top-level files, no `preprints/` or `lean/`);
actual Lean statements `lean/ComparatorChallenges/SingleLatticeCovering.lean` and
`lean/ComparatorChallenges/AtomicGaussian.lean` (both fetched and read in full).
The preprint PDFs were **not** read; statements below rest on the comparator files, which are
verbatim theorem shapes.

### 7.1 Family 092 — "The optimal order of convex-body covering density" (CONTENTS.md line 2279)

**What the formalized theorem actually says** (from `SingleLatticeCovering.lean`):

```lean
theorem single_lattice_covering :
    ∃ C : ℝ, 0 < C ∧ ∀ (n : ℕ), 2 ≤ n →
      ∀ (K : Set (Space n)), IsConvexBody K →
        ∃ (L : Submodule ℤ (Space n)) (_ : DiscreteTopology L),
          IsZLattice ℝ L ∧ LatticeCovers K L ∧
          (volume K).toReal / ZLattice.covolume L ≤ C * (n : ℝ) * Real.log (n : ℝ)
```

plus a matching `c·n log n` lower bound for centrally symmetric bodies in all sufficiently large
dimensions (`lean/ComparatorChallenges/CoveringDensity.lean`, per the scope page).

**Q1 — does their framework contain the rank-2 case our exact `covRad` computes?**
Not in the sense that matters. Three mismatches:

1. **Optimization direction is dual to ours.** They optimize *over `L` for a fixed convex body `K`*
   (existence of one good lattice); we compute `μ` for a *fixed* lattice (every reduced form).
2. **Their quantity is density, not covering radius.** `vol(K)/covol(L)` vs our `μ² = covRad`.
   The link is `density(B_r, L) = vol(B₁)·r²/covol(L)` in dim 2, so our exact `μ` yields the exact
   covering density of *every* rank-2 lattice — including the sharp hexagonal constant
   (Kershner `2π/√27`, classical). Their theorem at `n = 2` gives only `≤ C·2·log 2` with an
   unspecified absolute `C`: true but vacuous next to the exact value.
3. **`n ≥ 2` is handled by their general argument** — no exact dim-2 base case is needed or used.

**Q2 — is our `deepHole`/Voronoi machinery literally the dim-2 instance of their Voronoi-cell
method?** Conceptually the same geometric objects, different logical mode. Covering radius *is* the
circumradius of the largest Delaunay cell (deepest Voronoi vertex = our `deepHole`), and a lattice
covering of `K` is a covering by translates of a fundamental cell — so at `n = 2` both arguments
live on the same Voronoi/Delaunay data. But their method is an **order-of-magnitude existence bound**
(Rogers-type, `Θ(n log n)`, no symmetry assumptions); ours is an **exact closed form for a given
form**. Their technique cannot specialize to a per-form rational function — averaging/existence
arguments discard exactly the per-lattice information `covRad` retains. So: not a subsumption in
either direction.

**Q3 — gap-table delta.** Their theorem needs nothing from us (no dependency), and their method
does not generalize us. One *additive* row, not a fill:

| openai/math artifact | present | our contribution |
|---|---|---|
| `SingleLatticeCovering.lean` / family 092 | `Θ(n log n)` upper/lower order, unspecified `C`, `n ≥ 2` | exact `n = 2` constant: `covRad` ⇒ exact dim-2 covering density of any lattice, sharp hexagonal value `2π/√27`, and the equality case `covRad_eq_third_iff` (hex is *the* minimizer at `n = 2`) — the sharp base of the same two-regime picture (exact at `n = 2`, order-optimal for large `n`) |

### 7.2 Family 090 — "Triangular-lattice optimality" (CONTENTS.md line 2220)

**What the formalized theorem says** (from `AtomicGaussian.lean` + `lean/docs/090.md`):
density-one triangular lattice `A` minimizes lower energy per particle for every nonnegative
completely monotone potential of squared distance (Sandier–Serfaty, 2D Brauchart–Hardin–Saff);
plus the atomic certificate: radial Schwartz `f ≤ gaussian α`, real nonnegative Fourier transform,
`f a = gaussian α a` on nonzero `a ∈ A`, Fourier vanishes on nonzero `w ∈ dualA` — built from a
hard-coded analytic construction (residues mod 36, `Fin 20 × Fin 23` jet-interpolation matrix,
explicit tail bounds `< 1/10⁵`, `dualA := {w | ∀ a ∈ A, ∃ n : ℤ, inner ℝ a w = n}`).

**Q1 — is our `DiophantineLatticeRankTwoStrict.lean` hexagonal optimality a dim-2 shadow of
universal optimality?** Split verdict, by functional:

- **Packing half — yes, a shadow (theirs is stronger).** `hex_isMinEnergy` (hex minimizes `λ₁²` at
  fixed determinant, Minkowski's extremal case) is the `t → ∞` shadow of Gaussian-potential
  optimality: their theorem compares *all* locally finite density-one configurations for every
  completely monotone potential, so it dominates our `λ₁`-statement in scope. Formally: their result
  implies the phenomenon; ours proves a cruder functional directly.
- **Covering half — no, genuinely complementary (ours is outside their scope).**
  `covRad_eq_third_iff` / `rank_two_covering_ge_third` optimize the **sup functional `μ`** (an
  `L^∞`/max-over-space quantity), not a per-particle sum of a completely monotone potential.
  "Lower limit of energy per particle" for finite potentials does not specialize to covering radius;
  the two are related only by transference, not by instantiation. So the catalog's strongest
  rank-2 results are the **missing `L^∞` member of the universal-optimality family** — a scope gap
  in 090, not something090 already proves.

**Q2 — can our Delaunay/circumcentre exactness feed their atomic certificate in dim 2?**
Not the construction itself. The certificate is Fourier-analytic with pre-computed constants
(`residues`, `atomPolynomial`, `gaussianZ`, explicit matrix inverses); no metric input is consumed,
and the result is already proven — there is no dependency to feed. The one honest point of contact
is the **dual-lattice clause** (`realFourier f w = 0` for `w ∈ dualA \ {0}`): our catalog already
contains the rank-2 dual machinery — `covRad_ge_two_torsion`, `hex_two_torsion_gap`,
`covRad_eq_two_torsion_iff` — which is covering-vs-dual-shortest-vector (transference) reasoning of
exactly the shape that characterizes `A₂*` (itself a rotated/scaled `A₂`). That could serve as an
independent dim-2 *sanity check* of the dual-vanishing conditions, but at best a cross-check, never
an input. **Verdict: feed = no; corroborate = marginally yes.**

### 7.3 Updated priority ranking (revises §5–§6)

**Net effect: RAISE — modestly and asymmetrically.**

Raise, because:
1. **Not redundancy but complementarity.** Their methods do *not* already cover dim 2 exactly:
   092's averaging/existence technique cannot produce a per-form closed form (it discards the
   information `covRad` keeps), and 090's theorem covers a different functional (finite-energy sums,
   not the sup `μ`). Our rank-2 library is the exact/sharp baseline those two families *leave out*,
   sitting next to state-of-the-art results rather than under them.
2. **The covering functional is a real scope gap in 090.** `covRad_eq_third_iff` is a
   "hexagonal is optimal" theorem of the same family as theirs but for `L^∞` — this is the strongest
   argument that the rigidity/exactness lemmas matter beyond our own project.
3. **092 invites a two-regime corollary** we can state cheaply: exact `n = 2` density from `covRad`
   (with equality case) + their `C n log n` for large `n`.

Why only modest (not high):
- Neither openai/math result **depends** on our lemmas — both papers are already proven; "feeding"
  is thematic/corollary-level, not a build dependency. Framing pitch: *companion exactness*, not
  *missing input*.
- The engineering risks in §5.3 (v4.28.0 → v4.34.1 pin drift, `module` headers, the `ℚ`→`ℝ`
  bridge, `MANUAL_ONLY` CI) are unchanged by this cross-link.
- **`coverEnum` (Enumerator.lean) gains nothing** from either family — keep it at its original,
  lower priority.

**Revised ordering of the §6 deliverables:** lemmas 1–3 (Gram bridge, `λ₁/3 ≤ μ` over
`successiveMinimum`, attainment) move from *medium* to **medium-high** priority — they are exactly
the exactness/rigidity statements that complement 090's energy scope and 092's order bound.
Optional **4th lemma** (low cost, high cross-link value): the dim-2 covering-density corollary
`coveringDensity L = Real.pi * (coveringRadius L)^2 / ZLattice.covolume L` for rank-2 `L`, with
the hexagonal instance recovering Kershner `2π/√27` — the sharp `n = 2` companion of family 092.
