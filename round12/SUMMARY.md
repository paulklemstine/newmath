# Round 12 — summary: paper draft, G₂ formalization, corpus mining, growth status

**Date:** 2026-12-30. Six agents: md corpus scan; Lean G₂ instance; focused paper draft;
factoring/quantum md dive; growth+ERH check; Aether directions. Reports in `round12/`,
paper in `paper/`.

## 1. Lean: G₂ Witten instance added (standalone in `~/newmath`)

New file **`~/newmath/lean/catalog-additions/Algebra/WittenZetaG2Instance.lean`** (197
lines, builds, no `sorry`, standard axioms).  All new Lean files and read-only copies of
their Catalog dependencies live in `~/newmath/lean/catalog-additions/`; `~/lean/Catalog`
is left untouched.

- `WittenZeta.g2 : RootInvariants` (rank 2, Coxeter 6, proper degrees `[2]`, Weyl order
  12, Cartan det 1, critical exponent 1/3).
- `g2_universalLeadingResidue = Γ(1/3)^3/(2^{8/3}·3^{3/2}·π)` (matching
  `Res_{s=1/3} ξ_{G₂}`), via reflection/duplication lemmas.
- `g2_residue_transfer_120`, `g2_countingConstant_120` = `120^{1/3}Γ(1/3)^3/(2^{8/3}√3π)`.

The standalone `~/newmath/lean/catalog-additions/` project builds both the B₂ and G₂
leading-residue instances (plus `BerggrenB2Spine`), with no `sorry`.

## 2. Focused paper draft (`paper/quarter-scaled-zeros-paper.md`, 547 lines)

Title: *Riemann zeros at rational scales and the error term for primitive Pythagorean
areas*. Contents:
- B₂ area identity, exact values `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138`, …
- quarter-scaled zeros `ρ/4`; classical two-term `cX^{1/2}−c'X^{1/3}` properly
  attributed (Lambek–Moser/Wild/Zhai).
- **rigorous smoothed theorem under RH**: `Σ w(Δ/X) = (c/2)w̃(1/2)X^{1/2} −
  (c'/3)w̃(1/3)X^{1/3} + O_{w,ε}(X^{1/8+ε})`; height-1 average
  `(1/X)∫_0^X P = (2c/3)X^{1/2} − (3c'/4)X^{1/3} + O_ε(X^{1/8+ε})`.
- unweighted `O(X^{1/8+ε})` conditional on (L*).
- rational-scale principle table d = 2, 3, 4, 6; new G₂ identity and exact values;
  B₂ multiple invariants `13/4146`, `29/4146`.
- supporting CM newform, class-group, Lean sections; honest caveats/references.

## 3. Growth (L*) and OpenAI family-384 status (`growth-and-erh.md`)

- **(L*) still unproved.** Zhai bound exponent `p(σ)=8(1/2−σ)/3` (equals 1 at σ=1/8);
  Phragmén–Lindelöf reproduces it; Zhai mean-square line gives Perron exponent
  `24/73≈0.329`; pointwise+Perron only `1/2`.
- Direct Mellin–Barnes from Au: unconditional exponent `1−2σ` (3/4 at 1/8); under RH
  `1−4σ` for 1/8<σ≤1/4 plus `t^ε` for σ>1/4 ⇒ only exponent 1/2 at 1/8, best Perron
  1/4, **not 1/8**. Honest fallback exponents needed in the paper.
- **openai/math family 384:** 631-file solution exists; theorem names and dependency
  chain found (`Main.lean:16–25`, `FormalConjectures.lean:179,245`; inputs `primeTarget`,
  `hasDigitPrimes`, `arithmeticBound`, `gainLowerBound`); no `sorry`/new `axiom`/
  `native_decide` in solution dir. **Not kernel-checked here** (no `.lake`/`.olean`).
  If genuine, RH becomes a theorem and the smoothed theorem becomes unconditional.
- gln hooks: `ExplicitFormula/Growth.lean`, `Perron/{Abstract,Region,Riesz,Explicit,
  Unsmooth}.lean`; `growth_of_functional_equation` only exponential growth (cannot
  supply (L*)).

## 4. Full `~/lean` Markdown corpus scan (`lean-md-corpus.md`)

8,937 md files: `Papers/` 5,257; `Articles/` 3,355; `factor-scratch/` 167;
`Catalog/` 113; `Experiments/` 16; `Aether/` 9; root 8. Original hand-written notes:
root docs, `Experiments/`, `ec_research/`, `factor-scratch/`,
`Catalog/Cryptography/FactoringBarriers/`; Papers/Articles mostly generated duplicates.

**Priority result:** the corpus already documents abscissa = 1, `N(H)=Θ(H)`, heuristic
`N(H)~H/(2π)`, residue `1/(2π)`, prime support `p≡1 mod 4`, ζL(χ₄) expectation
("Conjecture 9.1/Direction 3"). Our exact closed form proves this but is not verbatim
present. Witten B₂/G₂ area formulas, class-group character ladder, `ρ/2` poles, and
angle-twist newform matching were **not** found in the corpus.

Hidden gems: η(3z)^8 CM newform; Q(√2) boundary Hecke/Pell; Gaussian weight-4 traces;
anti-Fibonacci x²+7; E₈/σ_s Hecke convolution; Cohen–Lenstra and Hilbert class field
notes; Gu–Martin newform-count factoring boundary. 10 follow-up directions listed.

## 5. Factoring / quantum md dive (`factoring-quantum-md.md`)

Top documents: factoring program summary/class-group lottery;
`FactoringBarriers/RESEARCH.md` + class-group post-mortem; ECDSA/ECDLP frontier &
quantum resource estimates; tropical one-way/hash/PRG notes; Berlekamp–Massey `2L`
and GIFP/myRSA (explicitly retracted).
- **No factoring/encryption/quantum break.** ECC entries are implementation failures or
  weak-key findings; tropical OWF/hash claims lack hardness reductions; GFIP retracted.
- 5 combinable directions: class-group characters/scaled zeros vs smoothness lottery;
  Berggren zeta vs modular hash collision thresholds; real-quadratic Pell/Lehmer
  regulator extension of `P_K(s)`; NTSHA fiber-count zeta / orbit zeta via Witten B₂/G₂;
  Berlekamp–Massey linear complexity of zeta-derived sequences + formalized Shor-comb
  Schmidt-rank theorem.

## 6. Aether directions (`aether-directions.md`)

All 100 directions catalogued; none covered our threads. Top 10 sharpened hypotheses:
(L*) for ξ_{B₂}; G₂ Lean instance + pole 1/5 non-cancellation; γ/4 FFT signal in area
residual; non-cancellation `ξ(ρ/d)≠0`; rank-2 non-homogeneous spectral gap via covering
radius; CM newforms/class-group twists for D=−8,−7,−20; Berggren–Pell tree as
Lorentz/hyperbolic isometry group; tropical/Newton-polygon reading of Witten poles;
zero statistics of 47.1.b.a; machine-checked D=−47 C₅/D₅ Hilbert class field.
Top 3 to execute: G₂+non-cancellation, γ/4 FFT test, (L*) or rank-2 spectral gap.

## 7. Actionable next round (Round 13)

1. **Update paper** with honest fallback exponents (best 1/4 or 24/73 without (L*));
   keep smoothed theorem as headline, unweighted conditional.
2. **Kernel-check openai family 384** if feasible (or inspect the 631-file proof logic);
   if genuine, restate smoothed theorem unconditionally.
3. **Test Aether H3**: FFT for γ/4 frequencies in the area residual (needs zeros of ζ).
4. **Non-cancellation** ξ(ρ/d)≠0 checks for small zeros for B₂/G₂/A₂.
5. **New math to probe**: real-quadratic Pell/Lehmer extension of `P_K(s)`; η(3z)^8
   angle twist; NTSHA fiber-count zeta; rank-2 spectral gap via covering radius.
6. **Formalize** primitivity/scaled-zero statement using catalog `FunctionalEquationPrimitivity`
   or `gln` Perron files (heavy; longer-term).
