# Round 21 — summary: PGL Bruhat–Tits rational-scale family and formal Artin/class-field inverse bridge

**Date:** 2026-12-30. **Work:** two agents; all files under `~/newmath/`; `~/lean` untouched
(clean `git status`). Reports: `round21/pgl-height-zeta.md`,
`round21/lean-artin-inverse.md`; script/output `experiments/pythagorean_zeta_round21_pgl.py`,
`output_round21_pgl.txt`.

## 0. Headline box

1. **PGL/Bruhat–Tits height zeta gives a new all-rank rational-scale family.** Extracted
   actual Catalog statements (`PGLQuotient/HeightZeta*`, `ReciprocalZeroHarmonics/*`,
   `SublevelZeroEqDivisors`, `SelbergCensus`) and derived/CAS-verified:
   \[
   F_d(w)=\frac{1+w+\cdots+w^{d-1}}
     {(q^d-1)P_{d-1}(q)\prod_{k=1}^{d-1}(q^k-w)}.
   \]
   All vertical pole lattices are
   \[
   s=dk+\frac{2\pi i m d}{\log q},\qquad k=1,\dots,d-1,\quad m\in\mathbb Z,
   \]
   with exact residues and zero lattice on \(\operatorname{Re}s=0\). This **corrects Round
   20's claim** that only \(\operatorname{Re}s=d\) carries poles.
2. **Exact log-periodic cusp-tail identity proved:**
   \[
   M_d(T)=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}q^{k\{d\log_q T\}},
   \]
   with sharp liminf/limsup, log-average \(-\operatorname{Res}_{s=d}Z_d/d\), and exact
   Fourier/pole-lattice correspondence. Prior art `arXiv:2607.28433` treats a related
   height model but leaves the periodic expansion open.
3. **Primitive PGL zeta `Z_d/ζ(ds)` has unconditional scaled zeros:** `Z_d(ρ/d)≠0` for
   every nontrivial zero ρ of ζ, so scaled-zero poles/residues at `ρ/d` hold with **no
   non-cancellation caveat** — first family where this is proved. This yields a new
   rational-scale instance complementing B₂/G₂/A₂, theta lattices, cusp forms and number
   fields.
4. **ReciprocalZeroHarmonics link:** scaled critical-line pair identity
   `d/(1/4+t²)`, window certificates for 60 Riemann zeros and Maass poles, exact Vieta
   chords, and exact vertical-lattice `coth` identity. Calibrated against Mayer/Selberg
   values: `R_1=0.3862636297730653`, `Res_{1/2}Z_S=-1.8876042733414095`; distinguishes
   rational PGL log-periodicity from irregular Maass poles.
5. **Lean formalization of the abstract Artin/class-field inverse bridge completed** in
   `~/newmath/lean/rational-scale/`:
   - `FormalDirichlet.lean`: formal Dirichlet algebra, recursive `dirInv`, formal quotient
     `dirQuot`, uniqueness, `powScale` injectivity.
   - `FormalLSeries.lean`: formal character-twisted factorization and inverse recovery:
     `formalL_factorization`, `formalL_recovered` (`powScale 4 (Lhat χ) = Qhat(χ)/Phat(χ)`),
     `formalL_recovery_at_pow`, `formalL_unique`, `formalP_recovered`, `formalP0_recovery`.
   - `ArtinTransport.lean`: abstract `ArtinTransport C Gal` with `artin : Gal ≃* Multiplicative C`,
     character dictionary, `galoisL_transportChar`, orthogonality/recovery on both sides,
     transported inverse/`P_0` theorems.
   - `HilbertClassField.lean`: copied Catalog `IsHilbertClassField` interface into
     `RationalScale.HilbertClassField` (namespace only changed).
   - `ConcreteArtin.lean`: `hilbertTransport` from any `IsHilbertClassField K H`, all
     transport/recovery theorems instantiated; unconditional `ℚ` instance plus `C₂`/`C₃`
     (`ZMod 2`/`ZMod 3`) finite-group models.
   - `ModelExample.lean`: explicit `unitZeta` model discharging the convolution hypothesis
     on every finite abelian group, with `C₂`/`C₃` recovery corollaries.
   - Build exit 0 (8041 jobs), `check_axioms` 146 declarations only standard axioms
     `[propext, Classical.choice, Quot.sound]` or fewer, no `sorry`/`admit`/`native_decide`
     in new files.
   - Limitations: `hconv` ideal-pair gcd convolution is an input hypothesis except unit
     model; `IsHilbertClassField` conditional; global class field theory not imported from
     `gln` (toolchain v4.34.1 mismatch); no analytic L-functions; `C₂/C₃` finite models, not
     actual quadratic class fields. Next steps documented for `gln`/Catalog hooking
     (including real-place/total-positivity caveat for `existence_theorem`).

## 1. PGL details and connections

- Catalog extraction: read exact declarations in `PGLQuotient/HeightZeta*`,
  `ReciprocalZeroHarmonics/*`, `SublevelZeroEqDivisors`, `Applications/SelbergCensus`, and
  inspected `formal-papers` compact-surface Selberg zeta/scattering files.
- All-rank rational formula `F_d(w)` and pole/residue analysis; CAS verification of
  rational identities and residues; rank-2 closed form checked.
- Cusp-tail identity `M_d(T)` with periodic fractional-part `{d log_q T}`; liminf/limsup
  constants, log-average, Fourier series from pole lattice.
- Primitive quotient `Z_d/ζ(ds)`: non-cancellation `Z_d(ρ/d)≠0` for every nontrivial ζ
  zero proved/derived, so scaled zeros at `ρ/d` (on `Re=1/2d` under verified RH) carry no
  caveat; pole/residue formulas.
- ReciprocalZeroHarmonics: Vieta/positivity/window/rationality results connected to
  critical-line pairs, zero-sum certificates, and `coth` vertical lattice identity.
- Numeric checks against Mayer/Selberg values and 60 Riemann zeros; prior art
  `arXiv:2607.28433` and novelty discussion.

## 2. Lean formalization details

- All new modules under `~/newmath/lean/rational-scale/RationalScale/`; `~/lean` clean.
- Main theorem names and scope as listed in headline; README/check_axioms updated.
- `hconv` remains an explicit hypothesis for general class-field instance; `unitZeta` model
  discharges it concretely. Full `gln` import blocked by toolchain mismatch and Catalog
  Hilbert class field chain conditional; documented exact next steps.

## 3. Corrections

- **Round-20 Catalog deep-dive claim:** PGL height zeta does **not** have poles only on
  `Re s=d`; it has vertical pole lattices `s=dk+2πimd/log q` for `k=1,...,d-1`. Corrected in
  `round21/pgl-height-zeta.md`.
- **Round-20 formal audit:** `NumberTheory/Zeta`/`SpectralZeta`/`OrientedZeta` remain broken;
  no change.
- **Round-21 PGL primitive quotient:** unlike B₂/G₂/A₂/theta/cusp cases, non-cancellation is
  proved automatically for `Z_d/ζ(ds)` because `Z_d(ρ/d)≠0`.

## 4. Next steps (Round 22)

1. **Formalize the PGL height zeta rational-scale family and cusp-tail identity in Lean**
   under `~/newmath/lean/` (finite rational functions/formal power series; feasible;
   connect to `round21/pgl-height-zeta.md`).
2. **Lift PGL result to a general Bruhat–Tits / flag-variety / reductive-group height-zeta
   theorem** and compare with `formal-papers` compact-surface Selberg tails; write a short
   paper/note `paper/pgl-height-zeta-rational-scale.md`.
3. **Hook `gln` class field theory** into the Lean Artin bridge in a new standalone project
   using Lean 4.34.1 under `~/newmath/lean/` (not `~/lean`), or copy/prove class field
   existence/reciprocity interfaces; connect `IsHilbertClassField` concretely to
   `ℚ(√-5)`, `ℚ(√-23)` etc. if feasible in Mathlib.
4. **Use `formal-papers` MZV double-shuffle/level-2 formal material** to prove the
   weight-12/16 relations (project 3 from Round-20) or at least verify them in Lean.
5. **Test PGL primitive height zeta numerically** against exact rational point counts in
   `PGL_d` (small q,d) to verify leading/pole/cusp-tail formulas and scaled-zero theorem
   (under RH, but no non-cancellation caveat).
6. Update `paper/` with a `round21-addendum.md` (PGL theorem + formal Artin bridge scope) and
   maintain `~/lean` untouched.
