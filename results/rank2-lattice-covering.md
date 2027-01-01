# Rank-2 lattice covering radius — exact formula and library design

**Full brief:** `../briefs/04-rank2-lattice.md` (428 lines, includes the 8-row gap table
vs `formal-math/lattices`, quote-level cross-links to openai/math 090/092, full porting plan).
**Related:** `../reference/repos-and-pins.md`.

---

## 1. What the catalog proves (sorry-free)

Import chain under `~/lean/Catalog/`:

```
Novelty/DiophantineLatticeSpectralGap.lean     ← core definitions (`form`, `PosDef`,
                                                  `IsMinEnergy`, `IsInhomMin`,
                                                  `covering_ge_quarter_min`)
Novelty/DiophantineLatticeGapSpectrum.lean
Novelty/DiophantineLatticeWeightEnumerator.lean
Novelty/DiophantineLatticeReduction.lean
Physics/DiophantineLatticeRankTwoStrict.lean    (561 lines: `rank_two_covering_strict`,
                                                  `hex_*`, `λ₁/4 < μ`)
Physics/DiophantineLatticeBinaryEnumerator.lean (496 lines: `coverEnum`)
Physics/DiophantineLatticeCoveringRadius.lean   (677 lines: exact μ layer)
```

### The exact-μ layer (`DiophantineLatticeCoveringRadius.lean`)
For a reduced binary form `Q(x,y) = a x² + b x y + c y²`, `0 ≤ b ≤ a ≤ c`:
- **`covRad a b c = a c (a − b + c) / (4 a c − b²)`** — exact rational covering radius
  squared.
- **`deepHole_isInhomMin`** — attainment at the circumcentre `deepHole a b c` of the
  Delaunay triangle `{0, e₁, e₁ − e₂}`.
- **`binary_covering_radius_eq`** — `μ(Q) = covRad a b c` for a reduced form.
- **`covRad_eq_third_iff`** — rigidity: `μ = λ₁/3` iff hexagonal/rectangular cases.
- **`rank_two_covering_ge_third`** — sharp `λ₁/3 ≤ μ`.
- `covRad_shift`, `bq_ge_linear_int` (the integer-point inequality: at every integer point
  `Q(p,q) ≥ a p + c q`), `kernel`/Lagrange-identity barycentric bounds,
  `covRad_ge_two_torsion`, `hex_two_torsion_gap` (dual-lattice transference).
- `covRad_eq_third_iff` — equality iff hexagonal (rhombic/rectangular) cases.

### The strict layer (`DiophantineLatticeRankTwoStrict.lean`)
- **`rank_two_covering_strict`** — strict packing–covering gap `λ₁/4 < μ` in rank 2.
- `primitive_of_min`, Bézout complement shears, hexagonal lattice `L/2L` classes,
  `hex_isMinEnergy`, `hex_*` optimality statements.

### Enumerator
- `coverEnum` in `DiophantineLatticeBinaryEnumerator.lean` — complete enumeration of binary
  forms with bounded invariants.

**No `sorry`** in these files (checked; 0 hits).

## 2. Gap table vs `formal-math/lattices` (`../briefs/04-rank2-lattice.md` §2)

| # | What `lattices/` has | What is missing | Catalog supplies |
|---|---|---|---|
| 1 | general `Submodule ℤ E`, norms, successive minima | no `coveringRadius` sup/attainment anywhere (only pointwise `Metric.infDist`) | `covRad`, `deepHole_isInhomMin`, attainment |
| 2 | Gaussian-heuristic / transference layers | no exact dim-2 value in them | exact μ formula |
| 3 | `Challenge/Paper1.lean` Theorem D(b) rank-two statements | no geometry base case | dim-2 base case |
| 4 | … | no equality case classification | `covRad_eq_third_iff` |
| 5 | … | no complete enumerator | `coverEnum` |
| 6 | … | no sharp packing–covering strict gap | `rank_two_covering_strict` |
| 7 | … | no dual-lattice 2-torsion gap | `covRad_ge_two_torsion`, `hex_two_torsion_gap` |
| 8 | … | no explicit Kershner constant | dim-2 covering density `2π/√27` from μ |

`lattices/` formalizes main theorems of four papers on lattice problems and lattice-based
crypto (galactic quasi-poly quantum algorithms for integral/module lattices, QWORM model),
pinned at `.github/pins/lattices.env` (Lean v4.34.1). Not submitted to Palomar.

## 3. Crypto-notes verdict (corrected after full content scan)

Original filename-only scan said "no lattice content" — wrong as an inference:
- 4,192 markdown files; **1,016 mention "lattice"** (591 in `000001-threshold-ml-dsa`,
  313 in `000012-pq-zcash`).
- **"covering radius" in exactly 3 files**: two in `pq-zcash` use it as a crude volume
  counting bound (`ϱ ≤ d/(2√q)`-style, never exact); one (`000071-pke-from-sublinear-gap-bdd`)
  explicitly says "*no appeal to the covering radius*".
- **CVP/closest-vector in 4 files**; **zero** rank-2/two-dimensional phrasing.
- Nearest neighbour: `000071-pke-from-sublinear-gap-bdd` (GapSVP/BDD → PKE, own Siegel-LLL
  Lean library), high-rank asymptotics throughout.

**Refined verdict:** crypto-notes is lattice-heavy but *bound-flavored* and *high-rank*
(module lattices ≈ rank 512). No consumer for an exact rank-2 `covRad`.

## 4. Novelty — honest

- **The formula is classical**: Clark–Jagy, *Quadratic forms and their Berggren trees* /
  *The covering radius of binary quadratic forms* (Thm 5.1 gives the identical rational
  function); IACR eprint 2009/539 gives the deep-hole algorithm. Gauss reduction, Voronoi's
  theory, Kershner (1939).
- **No prior Lean formalization of an exact rank-2 μ**: cslib-frontier has dim-1 exact +
  dim-2 upper bound only; TauCeti, openai/math, atlas-lean do not.
- **Novelty claim = formalization, not math**: first machine-checked exact rank-2 covering
  radius with equality cases and a complete enumerator; plus the sharp `n=2` constant
  `2π/√27` as a companion to openai/math family 092.

## 5. Cross-links to openai/math

- **Family 092 — "The optimal order of convex-body covering density"**
  (`lean/docs/092.md`, `ComparatorChallenges/SingleLatticeCovering.lean`):
  `∃ C, ∀ n ≥ 2, ∀ convex body K, ∃ L, K + L = univ ∧ vol(K)/covol(L) ≤ C·n·log n`
  (lattice and unrestricted translative coverings). Three mismatches with our `covRad`:
  they optimize over `L` for fixed `K` (we compute μ for fixed `L`); density vs covering
  radius; `n = 2` is subsumed with an unspecified `C` (vacuous next to our exact value).
  Their Rogers-type averaging cannot specialize to a per-form closed form. **No dependency
  either direction**, but our library supplies the exact `n = 2` constant (Kershner
  `2π/√27` + equality case): one *additive* gap-table row.
- **Family 090 — "Triangular-lattice optimality"** (`AtomicGaussian.lean`):
  triangular lattice minimizes energy for all completely monotone potentials (Sandier–
  Serfaty, Brauchart–Hardin–Saff), atomic certificate via Gaussian Fourier minorants.
  Split verdict: our packing half (`hex_isMinEnergy`) is a shadow of their Gaussian
  potential optimality (theirs stronger); our **covering half is genuinely complementary**
  (`covRad_eq_third_iff` optimizes the `L^∞` sup functional μ, which their monotone-potential
  results do not specialize to). Their atomic certificate (`Fin 20 × Fin 23` jet matrix,
  residues mod 36) consumes no metric input — no feeding.
  Only the dual-lattice clause (`dualA` vanishing) corroborates marginally with our
  `covRad_ge_two_torsion`/`hex_two_torsion_gap` transference machinery.
- **Priority verdict:** RAISE modestly and asymmetrically — lemmas 1–3 medium →
  **medium-high**; `coverEnum` stays low; add optional cheap 4th lemma: exact dim-2
  covering density recovering `2π/√27`. Pitch as **companion exactness**, not missing input.

## 6. Design of the library

```
Lattice/RankTwo/
  Basic.lean        -- forms, gram, reduced forms, PosDef
  Reduce.lean       -- Gauss reduction, covRad invariance
  Covering.lean     -- covRad formula, attainment (deepHole), λ₁/3 ≤ μ
  Rigidity.lean     -- equality cases covRad_eq_third_iff; hex/rect
  Enumerator.lean   -- coverEnum completeness; Kershner 2π/√27
```

Porting plan: rational core moves mechanically from Mathlib v4.28.0 → v4.34.1 (plus
`module` / `public import` headers if matching openai/math style); **one medium bridge
file** from `Fin 2 → ℚ` Gram matrices to `Submodule ℤ E` / `successiveMinimum`
(`coveringRadius L² = covRad a b c`). Risks: squared-norm vs norm translation; sign
conventions; `MANUAL_ONLY` CI 3–4 h; introducing the new `coveringRadius` definition.

## 7. Next three lemmas

1. **Gram bridge**: `coveringRadius L² = covRad a b c` (rank-2 `Submodule ℤ E` ↔ reduced
   binary form).
2. **`λ₁/3 ≤ μ` over `successiveMinimum`** — the general-lattice version of
   `rank_two_covering_ge_third`.
3. **Attainment**: `∃ t, ‖t − x‖ = μ` in rank 2 — the general version of
   `deepHole_isInhomMin`.

(Optional 4th: exact dim-2 covering density recovering Kershner `2π/√27`, the sharp
companion of openai/math family 092.)
