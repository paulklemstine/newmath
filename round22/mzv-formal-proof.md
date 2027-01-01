# Round 22 — MZV formal-papers audit and exact certification of the weight-12/16 level-2 relations

**Date:** 2026-12-30 (round 22). **Scripts/outputs:** `../experiments/pythagorean_zeta_round22_mzv.py` →
`../experiments/output_round22_mzv.txt` (first run 136 s at 110 dps; cached rerun 11 s). **New Lean project:**
`../lean/mzv/` (Lean `v4.28.0`, Catalog Mathlib, read-only dependence; no `~/lean` or
`/tmp/opencode/formal-papers` modifications). **Read first:** `round19/multiple-6.md`,
`round18/multiple-5.md`, `round17/multiple-4.md`, `round20/ai-lab-repos.md`.

## 0. Verdict in a block

1. **formal-papers contains no real level-2 double-shuffle/cusp/period-polynomial proof of the
   Round-19 extras.** It has ordinary descending MZV double shuffle
   (`MultipleEisenstein/DoubleShuffle.lean`: `hoffmanDescEval_multipleZeta_ds`,
   `hoffmanShuffle_hoffmanDescZ_pair`), finite level-two FMZV in the Kaneko–Zagier ring
   (`FiniteLevelTwo.lean`, `LevelTwoBlock.lean`: `zeta_A^(2)`, Hessami Pilehrood–Tauraso block),
   and the Deligne–Brown motivic level-two *structure* (`MotivicEulerSum.lean`), but the
   canonical motivic algebra is only a megatheorem pillar in `MotivicDescent.lean`.
   Textual scan finds **0** period-polynomial/cusp-form/level-2 real double-shuffle files in
   `PaperLib/NumberTheory/MultipleZeta`; the path `/tmp/opencode/formal-papers` has toolchain
   `v4.37.0`, not locally installed, so direct import/build is infeasible anyway.
2. **All six weight-12 D=6 W-relations and all nine weight-16 D=8 W-relations are certified
   exact-symbolically modulo the finite rational q-table and numerically at 110 dps.** For every
   nonzero parity image the script verifies: exact rational `dmap v = 0`; exact expression in the
   kernel basis; exact rational `q(v) = 0`; full exact R-coordinates; and residual
   `10^-108`–`10^-121` (weight 12) / `10^-112`–`10^-119` (weight 16). `rel0` is the pointwise
   rational-function identity and is **kernel-proved in Lean**.
3. **Six weight-12 parity relations beyond colored DS + cusp + Hirose and nine weight-16
   quotient dimensions are confirmed.** Weight 12: true relation dim 24 = `5D−6`, known
   `DS+cusp+Hirose` rank 18, gap 6; the six quoted `extra1..6` vectors all have exact `q=0` and
   add 6 independent dimensions beyond the known span. Weight 16: true dim 34 = `5D−6`, known
   rank 25, gap 9; the nine `Wrel16` images span rank 9, intersect the known span in rank 2, and
   contribute **7** new dimensions. The Round-18 vector is re-verified: exact `q=0`, residual
   `9.64×10^-119`, and membership in `DS+cusp+Hirose` (not in DS or DS+cusp alone).
4. **Lean:** new project `~/newmath/lean/mzv/` builds (`lake build`, 1071 jobs) and proves the
   D=6 `rel0` cleared-denominator polynomial identity in any commutative ring (axioms
   `propext, Quot.sound`; Z specialization adds `Classical.choice`) and a self-contained concrete
   depth-one shuffle identity `z_2 sh z_2 = 2 z_2 z_2 + 4 z_3 z_1` (`native_decide`; adds
   `Lean.ofReduceBool, Lean.trustCompiler`). Full level-2 formalization remains a blueprint §4.

## 1. formal-papers inventory (read-only; textual, not a kernel build)

Exact modules and status from `output_round22_mzv.txt` §1:

| module | lines | sorry/axiom/megath | usable exact content |
|---|---:|---|---|
| `MultipleZeta/HoffmanAlgebra.lean` | 1437 | 0/0/0 | `HoffmanAlgebra = MonoidAlgebra ℚ (FreeMonoid {x,y})`, `hoffmanShuffle`, `hoffmanStuffle`, subalgebras, shuffles |
| `MultipleEisenstein/DoubleShuffle.lean` | 1117 | 0/0/0 | descending `hoffmanDescZ k = x^{k-1}y`; `hoffmanShuffle_hoffmanDescZ_pair` (closed depth-one shuffle); `hoffmanDescEval_multipleZeta_ds` (ordinary descending MZV double-shuffle vanishing) |
| `FiniteDoubleShuffle.lean` | 938 | 0/0/0 | finite harmonic shuffle/stuffle and Kaneko–Zagier shuffle in `𝒜` |
| `FiniteMultipleZeta.lean` | 624 | 0/0/0 | level-two `finiteMultipleZetaLevelTwo`, depth-one vanishing, odd-prime criterion |
| `FiniteLevelTwo.lean` | 712 | 0/0/0 | `finiteMultipleZetaLevelTwoList_mul` (level-two harmonic stuffle), Lehmer/Bernoulli depth-one evaluation |
| `LevelTwoBlock.lean` | 1421 | 0/0/0 | `finiteMultipleZetaLevelTwoList_replicate_two_one_replicate_two(_eq_bernoulli)`: Hessami Pilehrood–Tauraso block formula in `𝒜` |
| `MotivicEulerSum.lean` | 1476 | 0/0/0 | level-two alphabet `{0,±1}`, `ascEulerSum`, `eulerWord`, `levelTwoShuffleReg`, `MotivicEulerSumRing`, `IsCanonicalMotivicEulerSumRing`; only an abstract structure |
| `MotivicDescent.lean` | 1219 | 0/0/3 | **megatheorem** `exists_canonical_motivicEulerSumRing` (line 612) and `@[megatheorem_corollary]` interfaces (`exists_rat_smul_motivicZeta`, `eq_of_motivicDeriv_eq_of_period_eq`); not a proved input |
| `SymmetricMultipleZeta.lean` | 980 | 0/0/0 | symmetric MZV quotient, Kaneko depth-two `ζ_S(1,n−1)=n Z_S(n)`, stuffle |
| `EulerSum.lean` | 709 | 0/0/0 | alternating Euler sums / `SignedIndex` infrastructure |

Source checks confirm the key declaration names, and the MZV tree contains **0** occurrences of
`period polynomial`, `PeriodPolynomial`, `cusp form`, `level-two double shuffle`, `colored
double shuffle`, or `W^+`. `Hirose` occurs only in the `HiroseSatoAlternatingTwoOneConjecture`
names/interfaces of `MotivicEulerSum`/`MotivicDescent`, not a period-polynomial theorem. Therefore
formal-papers **cannot prove** the Round-19 extra relations directly. Its ordinary MZV shuffle
theory and the concrete finite FMZV identities are usable blueprints/portable algebra; its
motivic structure is a megatheorem and is excluded from trusted chains (as in Round 20).

## 2. Exact symbolic certification of the weight-12 and weight-16 relations

The script recomputed parity values at **110 decimal digits** (cache at
`/tmp/opencode/round22_pv_cache_110.pkl`), the exact Jin–Li derivation matrices
`dmap: Q^M → Q^D`, kernel bases `K = ker dmap` (exact rational nullspace), and the rational
depth-one table `q` on `K` by PSLQ (denominator max: weight 12 `711761222144`; weight 16
`18347826451231699406848`). For a candidate vector `v` (length 31 or 43), the script checks
`dmap·v = 0` over Q, solves `v = Σ c_i K_i` exactly, verifies `q(v)=Σ c_i q_i = 0` exactly over Q,
and records exact R-coordinates `c` (dropping the `e_O` kernel basis vector `i_O=24/34`). These are
finite rational certificates conditional on the rational q-table; the q-table itself is the only
non-symbolic input (Round-19 honesty boundary retained).

**Weight 12 (D=6, M=31, K dim 25, R dim 24).** The six D=6 W-relations
on sorted compositions `(1113)…(3111)`:

| relation | W-vector (length 10) | W residual | exact `in K`, `q=0` | parity residual |
|---|---|---|---|---|
| rel0 | `[0,1,0,1,-2,0,-8,1,1,0]` | `6.3×10^-117` | parity image 0; pointwise | — |
| rel1=c | `[3536,-369,-442,-369,1360,0,-600,2637,-899,0]` | `4.98×10^-112` | True, True | `4.98×10^-112` |
| rel2 | `[884,243,-221,243,-1546,-221,-2832,0,0,884]` | `1.05×10^-112` | True, True | `9.58×10^-113` |
| rel3 | `[0,9,3,9,31,3,-112,0,0,0]` | `7.49×10^-115` | True, True | `5.9×10^-115` |
| rel4 | `[0,-135,32,-135,-66,32,0,0,0,0]` | `3.39×10^-113` | True, True | `3.32×10^-113` |
| rel5 | `[0,10971,0,10971,-6118,0,0,0,0,0]` | `2.84×10^-111` | True, True | `2.71×10^-111` |

The five nonzero parity images have rank 5; their cleared primitive parity vectors and full
25-coordinate K vectors and 24-coordinate R vectors are in `output_round22_mzv.txt` §3. The
22-term `c` certificate recomputed via exact W reduction has support 22, denominator LCM
`2829645` (primitive gcd 256), exact integer 31-coordinate vector in the output, residual
`5.53×10^-108`, and exact `inK=True, q=0=True`. `rel0` is the pointwise rational identity
`Σ c_p F_{2p}(x)=0` with `F_p=x^{-2p1}(1+x)^{-2p3}(x+2)^{-2p4}`; it is the Lean theorem below.
The six extra parity relations `extra1..6` quoted in Round 19 all verify exact `inK=True,
q=0=True` with residuals `3.3×10^-121, 9.0×10^-117, 3.6×10^-117, 0, 0, 1.8×10^-117`; exact
24-coordinate R vectors are small integers in §3b, and they add 6 dimensions beyond the
18-dimensional `DS+cusp+Hirose` span (computed mod `10^9+7`).

**Weight 16 (D=8, M=43, K dim 35, R dim 34).** The nine `Wrel16` relations on the selected 15
`W` rows `[0,1,2,3,4,5,6,7,8,9,10,12,13,14,15]`, with tuples printed in output §4:

| # | W residual | exact `in K`, `q=0` | primitive parity residual | cleared LCM |
|---|---|---:|---|---:|
| 0 | `6.74×10^-114` | True, True | `6.73×10^-114` | 5555627 |
| 1 | `7.96×10^-114` | True, True | `7.97×10^-114` | 2777813 |
| 2 | `2.03×10^-113` | True, True | `2.04×10^-113` | 57871 |
| 3 | `4.55×10^-114` | True, True | `4.54×10^-114` | 1388906 |
| 4 | `6.73×10^-114` | True, True | `6.73×10^-114` | 5555627 |
| 5 | `1.56×10^-113` | True, True | `1.56×10^-113` | 2777813 |
| 6 | `2.65×10^-113` | True, True | `2.65×10^-113` | 1851875 |
| 7 | `1.22×10^-112` | True, True | `1.21×10^-112` | 2777813 |
| 8 | `2.20×10^-112` | True, True | `2.19×10^-112` | 3703751 |

Full W vectors (length 15), cleared primitive 43-coordinate parity images, full 35-coordinate K
vectors, and 34-coordinate R vectors are in `output_round22_mzv.txt` §4. Their symbol-image span
has rank 9, intersection with the 25-dimensional `DS+cusp+Hirose` span rank 2, hence new
dimension 7; the remaining 2 dimensions of the 9-dimensional quotient gap are outside the W span.
The Round-18 vector `[0,0,-1946,0,177,0,3892,3892,-1150,-1946,3892,0,-1150,177,0]` passes exact
`inK=True, q=0=True`, residual `9.64×10^-119`, and lies in `DS+cusp+Hirose` but not DS or DS+cusp.

## 3. Dimension-formula comparison (`5D−6`, DS/cusp/Hirose)

Exact modular ranks recomputed by the script (two facts match Round 19):
```
 N | M | dmap | K | R=5D-6 | DS 3D-3 | cusp | DS+cusp | DS+cusp+HR | gap beyond HR
12 |31 |  6   |25 |  24    | 15      |  2   |   17    |    18      |      6
16 |43 |  8   |35 |  34    | 21      |  3   |   24    |    25      |      9
```
Thus `true relation = M−(D+1) = 5D−6`; `extra(DS+cusp) = 2D−2−⌊D/2⌋ = 7,10`;
`extra(DS+cusp+Hirose) = 2D−3−⌊D/2⌋ = 6,9`. The exact rational K/R construction therefore
agrees with the Jin–Li motivic dimension formula and with Round-19 ranks; the Round-18 “rank 14”
and “Hirose adds nothing” statements remain corrected (`DS+HR_int` adds exactly 1 over DS, and
`DS+cusp+HR_int` adds 1 over DS+cusp at both weights).

## 4. Separation of proved / symbolic / numeric / blueprint

**Kernel-proved in Lean (`~/newmath/lean/mzv/`).**
- `Mzv/PartialFraction.lean`: `d2_polynomial_identity` in any commutative ring and
  `d2_polynomial_identity_Z` in `ℤ[x]`, the cleared-denominator D=6 `rel0` identity.
- `Mzv/ShuffleTwoTwo.lean`: self-contained descending Hoffman words `z_k = x^{k-1}y`, recursive
  shuffle, exact ordered list and counts `shuffle(z_2,z_2)=[z_2z_2,4×z_3z_1,z_2z_2]`, proving
  `z_2 sh z_2 = 2 z_2 z_2 + 4 z_3 z_1` (the `a=b=2` instance of formal-papers’
  `hoffmanShuffle_hoffmanDescZ_pair`). Build: `cd ~/newmath/lean/mzv && lake build`; axioms via
  `lake env lean scripts/check_axioms.lean` (reported in §0). This project does not depend on
  PaperLib or modify any existing project.

**Exact symbolic (over Q, conditional on q table).** Jin–Li derivation matrices and exact kernel
bases; all six weight-12 W/extra relations and all nine weight-16 W relations verified
`in K` and `q(v)=0` by exact rational linear algebra; exact R-coordinate vectors; exact rank
checks of DS/cusp/Hirose spans mod two primes. The 22-term `c` certificate is exact rational
after clearing LCM 2829645. `rel0` rational-function identity is also exact (and Lean-proved).

**High-precision numerical certificates (110 dps).** All residuals in §2 (`~10^-108` to
`~10^-121`), recomputed independently at higher precision than Round 19’s 90 dps. The rational
q-table on `K` is still reconstructed by PSLQ from these values; hence the certificate
`v = q(v)·O` is not an independent symbolic period proof. Passing from the finite symbol
relation module to actual real MZV values also assumes the standard period injectivity/equality
of the level-2 double-zeta quotient of dimension `D+1` (checked numerically at weights 12,16).

**Formalization blueprint (if full Lean proof of the extras is required).**
1. Port `HoffmanAlgebra` + `MultipleEisenstein/DoubleShuffle` definitions/proofs to the local
   toolchain (or create a `v4.37.0` project if that toolchain is installed): gives ordinary
   depth-1/depth-2 double-shuffle and `hoffmanDescEval_multipleZeta_ds`.
2. Define the finite `6D−5` rational symbol space and the exact Jin–Li `dmap` from Lemmas 4.1–4.4
   (we already have the rational matrices); formalize finite matrix rank, `ker dmap`, and the
   rational elimination that certifies each listed relation vector `v ∈ K`, with exact R
   coordinates. This would make all relation certificates kernel-checked **conditional only on
   the finite q table**.
3. Prove `q(v)=0` for every certificate by proving the depth-one functional `q` symbolically
   (the open Round-19 question): dependencies are the level-two motivic algebra, Jin–Li’s
   derivation theorem and a period/rigidity identification of the depth-one class with `O`.
   formal-papers’ `MotivicDescent.exists_canonical_motivicEulerSumRing` /
   `exists_rat_smul_motivicZeta` / `eq_of_motivicDeriv_eq_of_period_eq` are **megatheorem**
   interfaces, not proved inputs; do not import them into a trusted chain.
4. Finally connect the symbol algebra to real `ascEulerSum`/regularized shuffle values using
   ported `MotivicEulerSum` (`levelTwoShuffleReg`) and ordinary MZV shuffle/stuffle; analytic
   equality of regularized iterated integrals and period injectivity remain the only open
   analytic inputs. Until step 3/4, the Lean project certifies only the finite algebraic cores
   (`rel0` and the concrete depth-one shuffle identity), while the script provides exact rational
   certificates plus 110-digit numerical verification for all 15 Round-19 relations.

## 5. Honesty boundary and reproducibility

- formal-papers was scanned read-only; no external file was compiled or modified. Counts are
  textual (`0 sorry/axiom` in the listed proof files; `MotivicDescent` has 3 `megatheorem`
  occurrences), not a kernel audit of transitive imports. Local toolchains lack `v4.37.0`.
- Exact status: rational `dmap`/kernel/q-table algebra, rational R-coordinates, modular ranks of
  DS/cusp/Hirose, cleared integer certificates. Numeric status: all 110-dps residuals and the
  PSLQ-reconstructed rational q-table. Lean status: two finite identities in `~/newmath/lean/mzv`
  built and axiom-checked; no full level-2 MZV relation proof is claimed.
- Reproduce: `python3 ../experiments/pythagorean_zeta_round22_mzv.py` (uses cache if present;
  full output in `../experiments/output_round22_mzv.txt`), and
  `cd ../lean/mzv && lake build && lake env lean scripts/check_axioms.lean`.
