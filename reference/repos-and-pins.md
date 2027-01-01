# External repositories, pins, and verified facts

All facts below were checked in this session (2026-12-29). Local clones live under
`/tmp/opencode/` (ephemeral — re-clone if absent).

---

## 1. Pin map

| Project | Local path | Lean | Mathlib |
|---|---|---|---|
| user catalog | `~/lean/Catalog` | v4.28.0 | v4.28.0 |
| `openai/math` (`lean/`) | `/tmp/opencode/openai-math-full/lean` | v4.34.1 | rev `d13f23b7…` |
| `constantterm/gln` | `/tmp/opencode/gln` | v4.34.1 | rev `d13f23b7…` |
| `anthropics/formal-math` — `lattices` | `/tmp/opencode/formal-math/lattices` | v4.34.1 | rev `d13f23b7…` |
| `anthropics/formal-math` — `3sum-apsp` | `/tmp/opencode/formal-math/3sum-apsp` | v4.33.1 | v4.33.1 |
| `anthropics/formal-math` — `zeta23` | `/tmp/opencode/formal-math/zeta23` | v4.33.0-rc2 | — |
| `anthropics/crypto-notes` | `/tmp/opencode/crypto-notes` | — (notes + small Lean) | — |
| `google-deepmind/formal-papers` | `/tmp/opencode/formal-papers` | — | — |
| `openai/math` raw catalog | `/tmp/opencode/openai-math/CONTENTS.md` | — | — |

**Catalog is one pin behind** (`v4.28.0` vs `v4.34.1`). `openai/math`, `gln`,
`formal-math/lattices` share the exact same Lean + Mathlib rev → zero-porting among them.
Catalog → v4.34.1 needs small API drift fixes.

---

## 2. `openai/math`

- `CONTENTS.md`: 9 621 lines, **382 result families** (manuscript catalogue; families
  numbered e.g. 003, 007, 011, 013, 090, 092, 102, 384, 386, 387).
- `lean/`: **473 `ComparatorChallenges/*.lean`** (statement-only, `:= by sorry`, in
  Palomar/formal-math style) with `.json` comparator configs, plus **256 083 `.lean`** proof
  files in `OAI/`. `lean/docs/` has 255 numbered scope pages. `lean/formalization.yaml`
  (v0.4 schema) lists sources/preprints.
- **No integer-factoring complexity family** (verified by grep). Closest:
  - `ExactQuantumFactoring` (docs/279) — fixed finite 20-gate set (not/cnot/toffoli/
    hadamard/phase; inverse & controlled flags; no unbounded controls), polynomial gate and
    qubit bounds, probability exactly 1; challenge `sorry`; expected solution
    `OAI.Computability.QuantumFactoring.Main`. Quantum, not classical.
  - `FactorGeneration`, `InterpolatedFactors`, `FiniteFactor` — algebraic/polynomial
    "factors".
  - polynomial factorization over `F_p[x]` (dense polynomials) — uniform deterministic
    poly-time using Hecke zero-free theorems (~line 3445 in CONTENTS).
  - Family 011 Ford–Konyagin–Luca (Poisson–Dirichlet law for prime factors of `p−1`);
    013 Ostmann inverse Goldbach; 007 Elliott–Chowla correlations; 102 UGC.
- **No 3SUM / fine-grained complexity family** (verified by grep).
- **No tropical families** (per brief 05).
- **No "Tauberian", "abscissa of convergence", "Dirichlet series" in any of the 255 docs**
  (verified by grep) — all zeta material is L-function/RH-type.
- Zeta/zero-free:
  - `ComparatorChallenges/QuasiRiemannHypothesis.lean`:
    `theorem riemannZeta_ne_zero_of_seven_eighths_lt_re {s : ℂ} (hs : (7/8 : ℝ) < s.re) :
      riemannZeta s ≠ 0 := by sorry`
  - `ComparatorChallenges/DirichletSevenEighths.lean`:
    `LFunction_ne_zero_of_seven_eighths_lt_re {q} [NeZero q] (χ : DirichletCharacter ℂ q)
      {s} (hs : 7/8 < s.re) (hpole : ¬ (χ = 1 ∧ s = 1)) : LFunction χ s ≠ 0`
  - Solutions **proven** in `OAI/NumberTheory/DirichletL/Nonvanishing.lean`
    (`OAI.DirichletCharacter.LFunction_ne_zero_of_seven_eighths_lt_re`,
    `OAI.riemannZeta_ne_zero_of_seven_eighths_lt_re`), solution module
    `OAI.NumberTheory.DirichletL.Nonvanishing`; comparator JSON:
    `permitted_axioms = [propext, Quot.sound, Classical.choice]`, `enable_nanoda = false`.
  - docs/003 scope: `θ = 7/8` for ζ and every Dirichlet L uniformly over moduli and
    characters; also finite-order Hecke L over `ℚ(√−3)`; principal-character poles excluded.
  - Other: `ExtendedRiemannHypothesis` (GRH/Dedekind/Hecke contributions, docs/384),
    `RiemannZetaValues` (irrationality/transcendence values), `EllipticCurveRiemannHypothesis`,
    BSD (docs/386, 387).
- Circuit complexity: `ComparatorChallenges/VPVNP.lean` — namespace `OAI`,
  `Computes {F σ} [Field F] (s : ℕ) (p : MvPolynomial σ F)`, `PolynomiallyBounded`,
  `Family`, `PFamily`; gate relation `a+b ∨ a−b ∨ a*b`, available-set reuse,
  variables and scalars free. `PermanentCubic.lean` (border determinantal complexity lower
  bound over ℂ: `m³/(5529600e) ≤ n`), `FourRowPermanent.lean` (probabilistic S₄-law).
  `VPVNP.json` comparator config.
- Lattice geometry: `SingleLatticeCovering.lean` (family 092: `∃ C, ∀ n ≥ 2, ∀ convex body K,
  ∃ L, K+L = univ ∧ vol(K)/covol(L) ≤ C·n·log n`), `AtomicGaussian.lean` (family 090:
  triangular-lattice universal optimality, atomic Gaussian Fourier certificate, residues
  mod 36, `Fin 20 × Fin 23` jet matrix).

---

## 3. `anthropics/formal-math`

Six Palomar-format projects (each with `Challenge.lean`, `Solution.lean`, `comparator.json`,
`formalization.yaml`; nanoda kernel + landrun verification):
- `zeta23` — 17 theorems on zeros of `riemannZeta` and `DirichletCharacter.LFunction`
  (Theorems A–E of "More than two thirds of the zeros of the Riemann zeta function are
  simple and on the critical line"); counts `N0star`, `N0simple`, `Ndist`; constants `cMT`.
- `vp-vnp` — Hamiltonian/permanent gate lower bounds; `Statement.Computes`, `CSize`,
  `Nc.Computes.join`, `perm_mem_VNP`, `cor_allclasses`; `enable_nanoda` varies.
- `lattices` — four lattice-crypto papers (galactic quasi-poly quantum algorithms; QWORM);
  pin `.github/pins/lattices.env` = v4.34.1; not submitted to Palomar.
- `3sum-apsp` — Alman–Vassilevska Williams arXiv:2610.06783; 3SUM `O(n^{1.9992})`, APSP
  `O(n^{2.99942})` on word RAM; `EndStatement` machine (`Problem`, `SolvedInTime`, `BigO`,
  `ThreeSum.SolvedInTime`, `Theorem_22_3SUM : ThreeSum.SolvedInTime 1.9992`);
  README: the hypotheses the paper calls *refuted* (3SUM, APSP, Exact Triangle, k-Clique,
  others) are not defined. `ConditionalTimes/` shows how to state conditional lemmas.
- `eth` — k-SAT vs ETH.
- `isp-hilbert-spaces` — Hilbert space / ISP.

---

## 4. `anthropics/crypto-notes`

224 notes under `notes/` (each with `README.md`, most with Lean). Relevant:

| Note | Content |
|---|---|
| `000187-3sum-worst-to-average` | Worst→average for 3SUM: `n^{2−ε}` solver on random lists ⇒ every list solved in `n^{2−ε/6}`; mask + FFT count + subtract. Not directly transferable to mod-p collision factoring (amplitude barrier, search-vs-decision, masks break `p ∣ ·`). |
| `000182-polynomial-factoring-under-grh` | Deterministic polynomial factoring over `F_q` in `n^{O(log log n)}` under GRH (Evdokimov-style halving + class-squaring). **Polynomial**, not integer. Mentions OpenAI Jacobian preprint + Hecke zero-free strip. |
| `000137-collisions-unlikely-np-hard` | Hash collisions not NP-hard unless PH collapses (adaptive reductions, Arthur–Merlin). Methodology precedent. |
| `000076-merkle-puzzles-from-3sum-apsp` | Merkle puzzles from 3SUM/APSP; surviving exponents `τ ∈ [1.75, 2]`. |
| `000213-additive-basis-conjecture-proof` | Additive combinatorics, adjacent. |
| `000071-pke-from-sublinear-gap-bdd` | GapSVP/BDD → PKE, own Siegel-LLL Lean library, high-rank asymptotics. |
| `000001-threshold-ml-dsa`, `000012-pq-zcash` | Huge lattice content (591 / 313 files mention lattice), bound-flavored. |

Content scan: 4 192 `.md` files; 1 016 mention "lattice"; "covering radius" in 3 files
(never exact; one explicitly avoids it); CVP in 4; no rank-2/two-dimensional phrasing;
no integer-factoring complexity result.

---

## 5. `google-deepmind/formal-papers`

`PaperLib/NumberTheory/EulerBrick/PrimitiveCounting.lean` (uses `module`/`public import`):
- `PythagoreanTriple.euclidPairBelow K` : `(m,n)` with `0 < n < m`, `Coprime m n`,
  `(m+n) % 2 = 1`, `m²+n² < K` — definitionally the catalog's seeds.
- `PythagoreanTriple.posPrimitiveBelow K`, `card_posPrimitiveBelow_eq_two_mul` :
  `card = 2 * (euclidPairBelow K).card`.
- `tendsto_card_posPrimitiveBelow_div` : `card/K → 1/π`.
- `card_posPrimitiveBelow_sub_div_pi_isLittleO` : `card = K/π + o(K)` (Lehmer 1900).
- Also inverse-square hypotenuse series bounds.
- Consequence: catalog `N(H) ~ H/(2π)` (the conjectural refinement in the user's paper).

---

## 6. `constantterm/gln`

Shallow clone `/tmp/opencode/gln` (1.9 GB, ~129k `.lean` files). Assessment:
- Headline Langlands/RH/ABC claims; 516 `sorry`s all in `Challenge.lean`; `Results/`
  sorry-free but unverified (no build evidence; single anonymous commit).
- Buildable material: `ForMathlib/` (767 files: Circuit, LFunction, Probability/Edgeworth,
  NumberTheory, SimpleHomotopy), `PCurvature/` (659 files, Grothendieck–Katz),
  `ZilberPink/Khovanskii/` (sorry-free).
- No cryptography content (greps false-positive only); no algorithms/complexity analysis;
  no Pythagorean triplets (only Pythagorean fields).
- Shares toolchain v4.34.1 and Mathlib rev `d13f23b7…` with openai/math and lattices.

---

## 7. The user's catalog (`~/lean/Catalog`)

- 8 449 `.lean` files, 18 libs, Mathlib v4.28.0 (Lake targets in `lakefile.toml`).
- Key directories: `Pythagorean` (347 files: `BerggrenTrees`, `FactoringBarriers`,
  ECM/QS factoring, PRNGBerggren*), `Cryptography` (398: Berggren3Adic/Modular/Spectral,
  Factoring, FHE, BB84), `Bridges` (1545), `Novelty` (990), `Speculative/RosettaStone`
  (`Bridge7_Tropical.lean`), `Computation/BerggrenZeta*.lean` (six files, 1956 lines,
  sorry-free), `Algebra/AlgebraicCircuitComplexity.lean`, `Physics/DiophantineLattice*.lean`,
  `Shared/{ThreeSumFactorReveal,BirthdayBoundHierarchy,CollisionSchemeUniversalBarrier}.lean`.
- Contains a parallel Langlands programme in `Bridges/` (`BerggrenLanglandsBridge`,
  `PadicLanglands/NewtonHodge`, `TropicalGeometricLanglandsMV`, `TropicalSatake`,
  `TropicalAlgebra/LocalLanglands`, `ThetaCorrespondence`, `SatakeEMLBridge`,
  `MaxPlusHeckeAlgebra`, `HeckeEigenvalueRecursion`) — the gln `ForMathlib/LFunction`
  material is the missing infrastructure for it.
- Catalog proofs are unverified in this session (no build attempted).

---

## 8. Grokking notes (what was tried and what it taught)

- **gln**: huge, unverified; usable parts are `ForMathlib/`, `PCurvature/`, `ZilberPink/`.
- **3SUM hypothesis**: refuted by the paper formal-math formalizes → conditional vacuous.
- **Bounded-power / Pythagorean factoring**: no class improvement (catalog's own barriers).
- **OpenAI math**: massive, well-organized, Palomar-compatible; no integer factoring,
  no 3SUM, no tropical, no Tauberian — gaps we can fill.
- **crypto-notes**: crypto-theory style; no lattice covering radius, no integer factoring.
- **deepmind**: Lehmer theorem ready to port; solves the `N(H)` constant question.
