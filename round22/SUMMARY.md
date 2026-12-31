# Round 22 — summary: generalized PGL/Bruhat–Tits height zeta theorem, Lean PGL + gln Artin projects, MZV certificates, numeric correction

**Date:** 2026-12-30. **Work:** five agents; all files under `~/newmath/`; `~/lean` untouched
(clean `git status`); external repos read-only or cached copies under `~/newmath/lean/`.
Reports in `round22/`; scripts/outputs in `experiments/` prefix `round22`; new focused
paper `paper/pgl-height-zeta-rational-scale.md` (339 lines).

## 0. Headline box

1. **Generalized PGL/Bruhat–Tits height-zeta theorem and paper** (`pgl-general.md`,
   `paper/pgl-height-zeta-rational-scale.md`). Round-21 `F_d(w)` identified as the
   GL-normalised type-`A_{d-1}` case of an adjoint Bruhat–Tits/bundle height zeta
   `Z_{G,ω}(s)`. Proved a general **root-system face theorem** expressing `Z_{G,ω}` as a
   finite rational function over subsets of simple roots with explicit Levi orders; derived
   explicit formulas for `A_{d-1}`, `A_3,ω_2`, `B_2/C_2`, `B_3/C_3`, `D_4`, and `G_2`.
   General exact partial-fraction cusp-tail identity with sharp liminf/limsup and
   log-average `−Res_{s=σ}Z/σ`; verified for `d=2,3,4` and `C_2`. Structural
   non-cancellation `Z_d(ρ/d)≠0` for `PGL_d`; zero-free numerator annuli verified for tested
   `B,C,D` minuscule weights; honest `G_2` caveat where numerator roots enter annulus.
   Scaled ReciprocalZeroHarmonics identities generalized to rational `σ`; compared with
   compact/noncompact Selberg–Maass tails; prior art Hong–Kwon arXiv:2607.28433 and others.
2. **Numerical verification of PGL and one correction** (`pgl-numeric.md`). Exact
   `Fraction` vertex enumeration for `q=2,3,5`, `d=2,3,4` matches rational coefficients and
   `F_d(1)=d/[P_d(q)P_{d-1}(q)]` with zero mismatches. Residue formula, partial fractions,
   pole periodicity, exact cusp-tail identity, leading oscillations, log-average, Fourier
   coefficients, pole-lattice expansion all confirmed. **Correction:** for vertical poles
   `s_{k,m}=dk+2πimd/log q`, dividing residues by `ζ(d²k)` is correct only for `m=0`; for
   `m≠0` the divisor is `ζ(d s_{k,m})` (differences up to 13.4% in tested cases).
   Primitive scaled-zero nonvanishing confirmed for first 25 zeros and trivial zeros;
   Möbius inversion `1/ζ(ds)` verified; smoothed primitive shells match first 20 scaled-zero
   pairs plus trivial zeros with relative residuals `6.0e-8,4.6e-8,3.4e-16,1.9e-16` for
   `(q,d)=(2,2),(3,2),(2,3),(2,4)`. ReciprocalZeroHarmonics checks confirmed (scaled pair
   `d/(1/4+t²)`, ratios `1,2,3,4,6`, window certificates, Vieta chords, coth errors `O(1/M)`).
3. **Lean formalization of PGL rational height zeta** (`lean-pgl.md`). New 1003-line
   `RationalScale/PGLHeightZeta.lean` (no `sorry`/`admit`/`native_decide`) in
   `~/newmath/lean/rational-scale/`: finite geometric identity, all-rank partial-fraction
   polynomial/evaluation identities (`pgl_poly_partial_fraction`, `pgl_partial_fraction`),
   pole/numerator classifications (`pglQ_eq_zero_iff`, `pglDen_eq_zero_iff_real`,
   `pglNum_eq_zero_iff`), formal power series expansion (`pglSeries_coeff`,
   `pgl_series_mul_den`, `pgl_series_eq`, `pglSeries_coeff_eq_A`), exact finite geometric
   cusp-tail formula (`pgl_tail_series_eq`, `pgl_tail_series_eq_formula`), constant
   coefficient `pglA_zero_GL`, non-cancellation range `1<‖w‖<q`, explicit rank-2/3 forms.
   Build exit 0 (8042 jobs); 22 new axiom checks standard. Unformalized: identification with
   Catalog vertex-model sum, analytic continuation/vertical residues, actual ζ/primitive
   quotient, real-log fractional-part rewrite.
4. **`gln` global class field theory hooked into Lean Artin bridge**
   (`lean-gln-artin.md`). New standalone **Lean v4.34.1** project
   `~/newmath/lean/gln-artin/` reusing cached Mathlib from openai build. Copied/compiled
   68-module `ForMathlib` closure of gln global class field theory including
   `ClassFieldTheory.existence_theorem`, `artin_reciprocity`, `chebotarev`. Ported
   Round-21 bridge and added `GlnArtin/Hilbert.lean`:
   `rayIdeals_top_eq_principalRange`, `idealClassEquiv`,
   `quotientRayIdealsEquivClassGroup`, `exists_isHilbertClassField_of_noRealEmbeddings`,
   `exists_artinTransport_of_noRealEmbeddings`. `GlnArtin/Concrete.lean` proves no-real-
   embedding for `Q(√-5)=AdjoinRoot(X²+5)`, `Q(√-23)=AdjoinRoot(X²+23)`,
   `Q(ζ₃)=CyclotomicField 3 ℚ`, with Hilbert class field and `ArtinTransport` instances.
   Build exit 0 (9009 jobs); 19 declarations axiom-checked, standard axioms only; no
   `sorry`/`axiom`/`native_decide` in new compiled files.
5. **MZV formal-paper audit and exact certificates** (`mzv-formal-proof.md`). `formal-papers`
   has ordinary descending MZV double-shuffle (`hoffmanDescEval_multipleZeta_ds`), finite
   level-two FMZV identities, motivic level-two structure, but **no** real level-2
   double-shuffle/cusp/period-polynomial proof; `MotivicDescent` megatheorem not used;
   toolchain v4.37.0 unavailable. Re-certified at 110 dps and exact rational algebra: all
   six weight-12 D=6 W-relations with exact rational data and residuals `1e-108–1e-121`;
   22-term `c` certificate (LCM2829645, residual `5.53e-108`); all six extra weight-12
   parity relations beyond DS+cusp+Hirose; all nine weight-16 D=8 W-relations exact in K
   with residual `1e-112–1e-119`; Round-18 vector lies in DS+cusp+Hirose. Dimension checks
   match `5D−6`, gaps 6 (w12) and 9 (w16). New Lean project `~/newmath/lean/mzv/` builds,
   proves D=6 `rel0` cleared-denominator polynomial identity in any commutative ring and a
   concrete depth-one shuffle identity `z_2 sh z_2 = 2 z_2 z_2 + 4 z_3 z_1`; full level-2
   formalization blueprint included.

## 1. PGL generalized theorem details

- 339-line paper draft `paper/pgl-height-zeta-rational-scale.md`, report `round22/pgl-general.md`,
  script `experiments/pythagorean_zeta_round22_pgl_general.py` and output.
- Root-system face theorem: finite rational function sum over subsets of simple roots with
  Levi orders. Explicit formulas for `A_{d-1}`, `A_3,ω_2`, `B_2/C_2`, `B_3/C_3`, `D_4`, `G_2`.
- General exact partial-fraction cusp tail, liminf/limsup, log-average; verified d=2–4 and C2.
- Non-cancellation `Z_d(ρ/d)≠0` for PGL_d; numerator annuli for B,C,D weights; G2 caveat.
- Connections to ReciprocalZeroHarmonics/scaled critical-line pairs and Selberg–Maass tails.
- Prior art/Hong–Kwon positioning.

## 2. Numerical verification details (`pgl-numeric.md`)

- Exact `Fraction` vertex enumeration q=2,3,5, d=2,3,4.
- Correction to residue divisor at vertical poles (m≠0 uses `ζ(d s_{k,m})`).
- Primitive quotient/trivial zeros/scaled zeros; smoothed shell residuals; ReciprocalZeroHarmonics
  checks. Script/output `pythagorean_zeta_round22_pgl_numeric.py`/`output_round22_pgl_numeric.txt`.

## 3. Corrections/status

- **Round-21 PGL residue divisor:** correct only at real pole `m=0`; for vertical `m≠0`, use
  `ζ(d s_{k,m})`, not `ζ(d²k)`. Noted in `round21/pgl-height-zeta.md` and
  `paper/round21-addendum.md`.
- **Round-20 PGL pole claim** already corrected in Round 21.
- **Round-19 MZV weight-12/16 relations** re-certified; formal-paper file does not prove them
  in real double-shuffle algebra; exact rational certificates and Lean D=6 rel0 given.
- **Lean Artin bridge:** full `gln` class field theory now compiles under standalone
  v4.34.1 project; concrete Hilbert class fields for Q(√-5), Q(√-23), Q(ζ₃) exist with
  instances. Round-21 v4.28 project remains separate; no conflict.

## 4. Next steps (Round 23)

1. **Integrate PGL generalized theorem + Lean PGL into papers:** update `paper/pgl-height-zeta-rational-scale.md`
   or main paper with root-system face theorem, corrected residue divisor, and Lean scope;
   add `paper/README.md` row.
2. **Prove general root-system face theorem cleanly in type/root-system formalism**
   (possibly using Mathlib Lie/Coxeter data if available) and extend to other parabolics/
   weights; check G2 numerator-annulus caveat and find conditions for non-cancellation.
3. **Raise the `gln-artin` project further:** connect concrete `HilbertClassField` to actual
   number field arithmetic (class number/ring of integers), prove `ArtinTransport` for real
   quadratic fields/ray classes; integrate `gln` analytic L-functions if feasible; compare
   with `formal-papers` ray-class Hecke–Tate.
4. **MZV real level-2 proof:** use formal-papers motivic/finite identities + exact
   certificates to prove the 6+9 new relations in ordinary MZV/double-shuffle algebra;
   extend Lean MZV project; bridge to period polynomials.
5. **Numerical PGL higher q/d and test generalized formula** for `C_2/B_2/D_4/G_2` point
   counts via finite group enumeration; verify cusp tails and non-cancellation ranges.
6. **Use `paper/pgl-height-zeta-rational-scale.md`** with existing rational-scale papers;
   ensure cross-references and honest scope; keep `~/lean` untouched.
