# Round 11 — summary: the scaled-zero theorem, G₂ theory, and the gap map

**Date:** 2026-12-30. Five agents: scaled-zeros theorem; close-the-gap; G₂ theory;
catalog experiments; cross-repo scan. Reports in `round11/`, scripts in `experiments/`.

## 1. Scaled-zeros theorem (`scaled-zeros-theorem.md`)

- **Theorem 1 (Möbius scaling).** For a cone `C` and homogeneous `F` of degree `d`,
  `Z_all(s) = ζ(ds)·Z_prim(s)` for `Re s` large, hence `Z_prim = Z_all/ζ(ds)`.
- **Theorem 2 (scaled poles).** If `Z_all` continues meromorphically, so does
  `Z_prim`; zeros `ρ` of ζ give pole candidates `s=ρ/d` with residue
  `Z_all(ρ/d)/(dζ'(ρ))`; the pole at 1 gives a zero at `s=1/d`; trivial zeros give
  poles at `−2m/d`.
- Absolute error under RH + growth `(L)`: `O(X^{1/(2d)+ε})` (corrected from
  `1−1/(2d)` relative form).
- Numerics: d=2 (6e−13), d=3 A₂ cubic (0 mismatches to 2e6, sum = 1/3), d=4 area
  (1/34 to 6.7e−15), d=6 G₂ (115/1614176 to 1e−20), generic quartics hold,
  non-homogeneous fails.
- Literature: Möbius identity and primitive-lattice zeros are classical (Nowak
  1997/2005, Huxley–Nowak, Shintani). New = systematic rational-scale packaging
  across root systems (B₂, G₂, A₂).

## 2. Close the gap (`close-the-gap.md`)

- Unweighted `O(X^{1/8+ε})` still open; sharpened hypothesis **(L\*)**: bounds
  `|A(σ_j+it)| ≪ |t|^{η_j}` along `σ_j ↓ 1/8`, `η_j ↓ 0`.
- Found **Zhai's explicit bound** for `A(s)` (Acta Arith. 105 (2002), Lemma 5.2):
  `|A(σ+it)| ≪ |t|^{8(1/2−σ)/3} log|t|` — exponent 1 at σ=1/8, not Lindelöf.
- **Rigorous smoothed theorem under RH alone** (no (L)): for `w ∈ C_c^∞(0,∞)`,
  `Σ_seeds w(Δ/X) = (c/2)w̃(1/2)X^{1/2} − (c'/3)w̃(1/3)X^{1/3} + O_{w,ε}(X^{1/8+ε})`;
  height-1 average: `(1/X)∫_0^X P(t)dt = (2c/3)X^{1/2} − (3c'/4)X^{1/3} + O_ε(X^{1/8+ε})`.
- `A(s)` has no Euler product; no functional-equation route found. Report recommends
  stating the smoothed theorem rigorously; unweighted only conditional on (L*).

## 3. G₂ theory (`g2-theory.md`)

- Verified `Σ_seeds R^{-s} = A_{G₂}(s)/[(1+3^{-3s})ζ(6s)]` to 1e−23–1e−38.
- Poles of `ξ_{G₂}` at `s=1/3`, `s=1/5`; residues `r_{1/3}=Γ(1/3)^3/(2^{8/3}3^{3/2}π)`,
  `r_{1/5}=(2^{-1/5}+18^{-1/5})ζ(1/5)/5`.
- Counting law `N(X)=cX^{1/3}+c'X^{1/5}+O(X^{1/12+ε})`, `c=0.2537136663…`,
  `c'=−0.1238363551…`; 1,176,390 seeds up to 10^20; residual RMS ~0.32–0.45·X^{1/12}.
- Exact rationals: `S_R(2)=115/1614176`, `S_R(4)=155147407/32157134143800832`,
  `S_R(6)=1398513499367265425/4175902883662659256341124206592`.
- **New invariants** `F_L=(m²−n²)Δ`, `F_S=mn·Δ` are B₂ multiple-Witten
  specializations; `P_L(2)=13/4146`, `P_S(2)=29/4146`, rational at all even s (KMT).
- G₂ Lean path: rank=2, coxeter=6, properDegrees=[2], weylOrder=12, cartanDet=1.

## 4. Catalog experiments (`catalog-experiments.md`)

- Added Lean file `~/newmath/lean/berggren-zeta/BerggrenZeta/OrientedArea.lean`
  (oriented spectral zeta rewriting + odd quarter-period zeros; builds).
- Added standalone file **`~/newmath/lean/catalog-additions/Computation/BerggrenB2Spine.lean`** (`~/lean/Catalog` untouched):
  all-`n` conic alternation, completeness of `b2Seed` for `m²−2mn−n²=±1`,
  `B2iter` bridge, hypotenuse recurrence, leg difference, Pythagorean identity,
  even-spine distance; builds, no `sorry`.
- Audited: `FunctionalEquationPrimitivity*` builds but does not prove scaled zeros;
  Hilbert-class-field `NumberTheory` files conditional and fail stale `Catalog.`
  imports; `LanglandsGL2` lacks nebentypus needed for 4.5.b.a/3.7.b.a.

## 5. Cross-repo scan (`repos-scan.md`)

- **No other repo states** the rational-scale zeros principle or the B₂/G₂ Witten
  identities; no theorem anywhere gives a primitive lattice-point error with ζ(ds)
  zeros (our analytic step remains novel).
- **Priority event:** `openai/math` family 384 (11 Dec 2026) claims ERH for all
  Dedekind ζ / finite-order Hecke / finite-image Artin with a 631-file Lean solution
  (0 sorry, 0 axiom). If true, removes RH from the scaled-zero transfer (only the
  continuum/growth (L) issues remain). `history.md` notes Alpöge's concurrent 7 Dec
  claim; 384 disclaims priority.
- Best formal homes: `formal-papers/HardyWright.lean` (prime `ζ(d)^{-1}` density,
  no error), `formal-papers/ClassFieldHecke/DedekindZeta` + `ExplicitFormula`,
  `gln/ExplicitFormula/Growth.lean` + `Perron/*` (`growth_of_functional_equation`,
  `norm_sum_sub_le_of_zeroFree`), `formal-math/zeta23` (Weil explicit formula etc.),
  `formal-math/lattices` (`gaussVector_prim`).
- crypto-notes: nothing relevant.

## 6. Synthesis: what is new now

1. **Rational-scale zeros principle** (degree-d homogeneous height ⇒ poles at
   `ρ/d`, error `X^{1/(2d)}` under growth), packaged across `d=2,3,4,6`, with
   catalog Lean pieces and `gln`/formal-papers formal homes.
2. **Root-system tower**: hypotenuse `d=2`; A₂ cubic `d=3` (1/3); B₂ area `d=4`
   (1/34, 1437/1859138); G₂ `area×side` `d=6` (115/1614176, …); B₂ multiple
   invariants `13/4146`, `29/4146`.
3. **Rigorous smoothed quarter-zero theorem** under RH (or unconditional if family
   384 is confirmed); unweighted version conditional on (L*).
4. **Lean artifacts**: `WittenZetaB2Instance.lean`, `BerggrenB2Spine.lean`,
   `OrientedArea.lean`, plus `berggren-zeta` project (all compile).

## 7. Next steps

1. Write the focused paper around the rational-scale principle + root-system tower
   (the smoothed RH theorem; unweighted conditional on (L*)).
2. Formalize the G₂ Witten residue instance (rank 2, coxeter 6, degrees [2], Weyl 12,
   Cartan 1) using `WittenZetaLeadingResidue.lean`.
3. Add the `F_L`, `F_S` multiple-Witten invariants to the paper/tables.
4. Chase (L*) or a functional-equation/moderate-growth route for `A(s)`; if openai/math
   384 is genuine, note that RH is no longer an obstacle, only (L*).
5. Use `gln/ExplicitFormula/Growth.lean`/`Perron` and `formal-papers/HardyWright`
   as the formal homes for the scaled-zero theorem.
