# Round 10 — summary: root systems, rational-scale zeros, and the unified view

**Date:** 2026-12-30. Five agents: Lean B₂ instance; contour proof; Eisensteinian
root-system search; unified framework; deep catalog mining. Full reports in
`round10/`, scripts in `experiments/`.

## 1. Lean: B₂ leading residue formalized (standalone in `~/newmath`)

New file **`~/newmath/lean/catalog-additions/Algebra/WittenZetaB2Instance.lean`** (164 lines; `~/lean/Catalog` untouched), builds with
`lake build Algebra.WittenZetaB2Instance`, no `sorry`, standard axioms):

- `WittenZeta.b2 : RootInvariants` with rank=2, coxeter=4, properDegrees=[2],
  weylOrder=8, cartanDet=2.
- `b2.universalLeadingResidue = π^{3/2}√2/(8Γ(3/4)²) = Γ(1/4)²/(8√(2π))` (Euler
  reflection).
- Conditional `K=6` transfer (`ordinary_residue_from_normalized`): `√3 Γ(1/4)²/(8√π)`
  for the `ζ_{so(5)}` normalization; counting constant `√3 Γ(1/4)²/(4√π)`.

## 2. Contour proof and the honest gap (`witten-contour-proof.md`)

- Residues `c`, `c'` and the classical two-term expansion derived rigorously.
- Explicit formula written: poles at `ρ/4` (under RH `Re=1/8`), log-periodic poles
  `iπ(2m+1)/(2ln2)` (period 16 in X), caveats on simple zeros / non-cancellation.
- **Gap:** published vertical growth for the Witten zeta `A(s)` is only polynomial
  `O(|t|^{M(σ)})`, not enough for truncated Perron to reach `1/8+ε`. The bound
  `P(X)=cX^{1/2}−c'X^{1/3}+O(X^{1/8+ε})` is proven **under RH + a Lindelöf-type
  vertical-growth hypothesis (L)** for `A(s)`. Closing (L) (Phragmén–Lindelöf from
  functional equations / convexity) is the remaining step.

## 3. Eisensteinian forest: area×side is a **Witten G₂ zeta** (`eisenstein-witten.md`)

- Area alone is **not** a Witten B₂/G₂ quotient (cross-ratio test + 4550 numerical
  families + PSLQ negative).
- **New exact identity:** with `d=m−n` and `R = B·C·D = mn(m−n)(m+n)(2m+n)(m+2n)`:
  ```
  R = d·n·(d+n)·(d+2n)·(d+3n)·(2d+3n) = P_{G₂}(d,n)
  Σ_seeds R^{-s} = A_{G₂}(s)/((1+3^{-3s})ζ(6s)) = ζ_{G₂}(s)/(120^s(1+3^{-3s})ζ(6s))
  Σ_seeds (Δ·D)^{-s} = (4/√3)^s A_{G₂}(s)/((1+3^{-3s})ζ(6s))
                      = (√3/90)^s ζ_{G₂}(s)/((1+3^{-3s})ζ(6s))
  ```
  Seed conditions `d,n≥1`, `gcd(d,n)=1`, `3∤d`. Verified at `s=2,3,4` to 10⁻²²–10⁻³⁹.
  Exact values: `S_R(2)=115/1614176`, `Σ(Δ·D)^{-2}=115/302658`.
- **Degree 6 ⇒ denominator `ζ(6s)` ⇒ poles at `s=ρ/6`** — the next rung!
- Inradius has an exact `ζ(s)², L(s,χ_{−3})²` formula; perimeter, split sides, twin
  area, `ABC` have no simple Witten quotient.
- Harmonic quartic `D·P₆₀` is projectively B₂ only via determinant-3 maps → congruence-
  restricted B₂ sum.

## 4. Unified framework: Riemann zeros at rational scales (`unified-framework.md`)

- Master principle: for a homogeneous height form of degree `d` on primitive lattice
  points, `Z_prim(s) = Z_all(s)/ζ(d s)`; hence poles at `s=ρ/d` and errors
  `X^{1−Re(ρ)/d}` — scale = **degree of the height form**.
- Table: `d=1` visible simplex; `d=2` hypotenuse (ρ/2); `d=3` primitive A₂ cubic
  (ρ/3, predicted `O(X^{1/6+ε})` under RH); `d=4` area (ρ/4); `d=6` G₂ invariant (ρ/6).
- Testable prediction verified numerically: `Σ_{gcd(j,k)=1}[jk(j+k)]^{-2}=1/3`.
- Three-layer architecture: lattice/character axis (quadratic fields, class groups,
  Hecke, CM/weight-1 newforms), root-system/chamber axis (B₂/A₂/G₂), common primitivity
  operator.

## 5. Catalog mining (`catalog-mining.md`)

26 sorry-free candidates across 12 themes; top-5 combinations:
`NumberTheory/Zeta.lean` + `SpectralZeta` (Möbius spectral operator ↔ ζ(4s) poles);
`HilbertClassField*` + `CyclicClassGroupDescent` + `IdeleClassGroup` (D=−47 h=5);
`Shared/CFPeriodNull` + `Computation/BerggrenPellClassification` (B₂ spine Pell);
`Langlands` / `MoonshineTauHecke` Hecke recurrences for Θ₄/Θ₆; functional-equation
primitivity (`Novelty/FunctionalEquationPrimitivity*.lean`) for scaled-zero theorem.
20 convention traps documented.

## 6. The "rational-scale zeros" tower (the new headline candidate)

| tree / invariant | height degree `d` | primitive zeta factor | zeros | RH error |
|---|---|---|---|---|
| primitive A₂ cubic `jk(j+k)` | 3 | `1/ζ(3s)` | `ρ/3` | `X^{1/6+ε}` |
| Berggren hypotenuse | 2 | `1/ζ(2s)` | `ρ/2` | `X^{1/4+ε}` |
| Pythagorean area (Witten B₂) | 4 | `1/ζ(4s)` | `ρ/4` | `X^{1/8+ε}` |
| Eisensteinian `R=area×side` (Witten G₂) | 6 | `1/ζ(6s)` | `ρ/6` | `X^{1/12+ε}` |

**Headline paper candidate:** *"Riemann zeros at rational scales in triangle-tree and
root-system zeta functions"* — unifying B₂ (area), G₂ (area×side), A₂ (cubic),
hypotenuse, class-group characters, and CM newforms.

## 7. Next steps

1. Close hypothesis (L) for `A(s)` (Phragmén–Lindelöf / functional equations).
2. Verify the G₂ identity and `ρ/6` explicit formula; extend the scaled-zero table.
3. Add the G₂ Witten instance to the catalog Lean file; formalize the scaled-zero
   statement (requires Perron in Lean — heavy).
4. Use catalog `NumberTheory/Zeta.lean`/`FunctionalEquationPrimitivity` as the formal
   home for `Z_prim = Z_all/ζ(ds)`.
5. Draft the focused paper around the rational-scale principle rather than the omnibus.
