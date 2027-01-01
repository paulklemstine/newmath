# Round 23 — summary: mean-square `T^{4/3+ε}`, (L*) envelope, PGL audit corrections, Lean root-system & gln extensions

**Date:** 2026-12-31. **Work:** six agents; all under `~/newmath/`; `~/lean` untouched.
Reports in `round23/`; scripts/outputs prefix `round23`.

## 0. Headline box

1. **Mean-square improved to `T^{4/3+ε}` unconditionally** (`odt-clt.md`):
   \[
   \int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{4/3+\varepsilon},
   \]
   improving Round-19 `T^{165/119+ε}` and reaching the Stieltjes/bin floor `4/3`.
   Also proved partial-sum bound `∫|Σ_{Δ≤X}r(Δ)Δ^{-1/4-it}|²dt ≪ log^C T(√X+T X^{1/8})`
   (giving `T^{5/4+ε}` at `X=cT^2`), and averaged local-shell
   `Σ_j N_j²≪_ε D/T+D^{5/8+ε}`, so the CL-T ratio is `T^{1/4+ε}`; last `T^{1/4}` gap is
   the weighted near-collision estimate `E_T(X)≤T^ε Σ b_Δ²` for all four AFE terms.
   OD-T/CL-T open. Perron exponent from `4/3`: `O(X^{5/14+ε})`; conditional `λ=1` gives
   `X^{1/4+ε}`, still weaker than Zhai `127/616`.
2. **`(L*)` / 1-8 growth attack** (`lstar-attack.md`): no proof of `(L*)`/mean-square at
   `1/8`; new unconditional envelope
   \[
   \int_T^{2T}|A(\sigma+it)|^2dt\ll T^{\lambda(\sigma)+\varepsilon},\quad
   \lambda(\sigma)=\frac{311}{119}-\frac{584}{119}\sigma
   \]
   for `σ∈(23/146,24/73]`, matching `165/119` at `1/4`, approaching `2` as `σ↓1/8`.
   Conditional `F≪u^{1/8+ε}` gives `λ(1/4)≤4/3`, `λ(1/8)=2`; to reach `λ(1/8)=1` needs
   `θ=-1/4`. Rational-scale model theorem: PGL bounded on `Re s=1/(2d)`; elliptic
   function-field model `Z_E(s)/Z_E(ds)` has sharp unweighted `O(X^{1/(2d)})`.
   Obstructions: `A` not rational in `e^{cs}`, no pole reflection symmetry, angular Hecke
   expansion blocked at `Re s>1/3`, binary quartic not prehomogeneous.
3. **Critical audit of Round-22 PGL/root-system claims** (`audit-roadmap.md`):
   - Round-22 script used row-reflection instead of column-reflection for positive roots,
     so explicit formulas for `C2,ω1`, `B2,ω2`, `B3,ω3`, `C3,ω1`, `G2,ω1`, `G2,ω2` were
     wrong (dual/hybrid); `A`, `D4`, `A3,ω2`, and coincidental `C2,ω2/B2,ω1` survive.
     Corrected explicit formulas/`σ`/poles/residues in report and `output_round23_audit`.
   - Paper Corollary 2.2 missing `(q-1)` (GL vs adjoint); Theorem 3.1 extra factor
     `α=q^{σ/D}` in liminf/limsup; both corrected.
   - Vertical divisor `ζ(d s_{k,m})` confirmed and nonvanishing automatic since
     `Re(d s_{k,m})=d²k≥4`.
   - G2 caveat narrowed: numerator roots enter annulus only for small `q`; corrected
     G2,ω1 root in annulus at `q=2`; G2,ω2 at `q=2,3`; non-cancellation at first zeros
     numerically still holds.
   - `pgl-final.md`/paper v23 drafted but **still contain pre-audit wrong B/C/G2 tables**;
     marked ERRATUM; see `ERRATA.md` and `round24/SUMMARY.md`.
4. **Lean root-system height zeta** (`lean-pgl-general.md`): `RootSystemHeightZeta.lean`
   (809 lines) abstract face-sum framework, rank-two expansion, explicit `C2/G2/A3/B2/D4`
   theorems, pole/numerator laws, partial fraction; `CatalogHeightZeta.lean` (219 lines)
   proves rank-two Catalog `heightZeta_2` = `pglF`; build exit 0 (8044 jobs), standard
   axioms only. Caveat: explicit non-simply-laced formulas follow pre-audit wrong tables
   (see ERRATA); abstract framework/rank-two Catalog bridge unaffected.
5. **`gln-artin` extension** (`lean-gln-artin-2.md`): `RayClass.lean` unconditional
   Hilbert/Artin transport + ray class fields for every nonzero modulus; `RealQuadratic.lean`
   concrete `Q(√2),Q(√5)` with real places, no-real-embeddings failure, narrow ray class
   fields, conditional narrow→wide; `Arithmetic.lean` `Q(ζ₃)` class number1, conditional
   h=2/3 for `Q(√-5),Q(√-23)`; `CatalogBridge.lean` classToGalois/galoisToClass/
   unramifiedGL1Correspondence. Build exit 0 (9013 jobs), 78 declarations standard axioms.
6. **MZV certificates rechecked** in audit: PGL/gln-artin axioms clean; MZV `ShuffleTwoTwo`
   uses disclosed `native_decide`; weight-16 span accounts for 7 of 9 quotient dimensions;
   certificates are 110-digit/PSLQ-conditional, not yet proved in real double-shuffle.

## 1. Corrections/status

- Round-23 paper `paper/pgl-height-zeta-rational-scale.md` (541 lines, v22 backup kept)
  has an ERRATUM banner; non-simply-laced formulas must be replaced with audit corrections.
- Round-22/23 `gln-artin` fully valid; `PGLHeightZeta.lean` valid for A-case; new
  `RootSystemHeightZeta.lean` non-simply-laced named formulas superseded.
- `paper/pgl-height-zeta-rational-scale.md` normalization/factor fixes:
  `Z^{ad}=(q-1)Z^{GL}`, liminf `C/(α-1)`, limsup `Cα/(α-1)`, log-average correct.

## 2. Artifacts

- Reports: `odt-clt.md`, `lstar-attack.md`, `audit-roadmap.md`, `pgl-final.md`,
  `lean-pgl-general.md`, `lean-gln-artin-2.md`.
- Scripts/outputs: `experiments/round23_pgl_final.py`, `pythagorean_zeta_round23_*`,
  outputs `output_round23_*`.
- New Lean: `RootSystemHeightZeta.lean`, `CatalogHeightZeta.lean`, `GlnArtin/{RayClass,RealQuadratic,Arithmetic,CatalogBridge}.lean`.
- `ERRATA.md` created; repo updated/pushed after Round-24 audit.
