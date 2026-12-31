# Round 24 — summary: audit of the submitted Berggren–Riemann paper and exploration of the five suggested directions

**Date:** 2026-12-31. **Work:** seven subagents; all outputs under `~/newmath/`; `~/lean`
read-only and untouched. Reports in `round24/`; scripts/outputs prefix `round24` in
`experiments/`; audit target `round24/paper-submitted.tex`; annotated corrected skeleton
`round24/paper-corrected.tex`.

## 0. Verdict on the submitted paper

The submitted paper is **not correct as written**, due primarily to a pervasive `s` vs
`s/2` scaling error. With its own definitions
\[
Z_{\mathbb Z[i]}(s)=\sum_{(m,n)\ne(0,0)}(m^2+n^2)^{-s/2},
\]
the true identities are
\[
Z_{\mathbb Z[i]}(s)=4\zeta(s/2)L(s/2,\chi_{-4}),\qquad
Z_{\mathrm{prim}}(s)=\frac{4\zeta(s/2)L(s/2,\chi_{-4})}{\zeta(s)},
\]
\[
Z_{\mathcal T}(s)=\tfrac12\left(\frac{\zeta(s/2)L(s/2,\chi_{-4})}
 {(1+2^{-s/2})\zeta(s)}-1\right),\qquad
Z_{\mathbb Z[i]}(s)=\zeta(s)(1+2^{-s/2})(4+8Z_{\mathcal T}(s)).
\]
Consequences:

- Eq. (7) omits `s/2` (ratio at `s=4` is 1.40766); primitive restriction does **not**
  isolate `L(s,χ)`, leaving numerator `ζ(s/2)L(s/2,χ)` and denominator `ζ(s)`.
- Eq. (13)/tree formula is off by factor 27.8 at `s=4`; it is not
  `2L(s,χ)/(1+2^{-s/2})`.
- For `T_all={k(a,b,c)}`, the ratio with `Z_T` is `ζ(s/2)`, not `ζ(s)`; the line-105
  `k²c` variant is not the set of all integer triples. All four table rows are wrong.
- The log-derivative identity misses `1/2` and `s/2`; corrected form includes
  `8Z_T'(s)/(4+8Z_T(s))` instead of `Z_T'(s)/Z_T(s)`.
- The proposed detector `S(t;X)` is structurally wrong: its Dirichlet series
  `ζ(s)Z_T(s)` has poles only at `s=2` (residue `π/6`) and `s=1` (residue `-1/2`), with
  the `ζ(s)` factor cancelling the primitive-tree poles at Riemann zeros. Raw `S` grows
  like `X^{3/2}`; after subtracting main poles the residual is smooth with no peaks at
  `γ_1,γ_2,γ_3` (at `X=120`, `S(γ_1;X)=-46.1`, not a local max).
- **Valid salvageable theorem:** subject to simplicity/non-cancellation,
  \[
  \operatorname{Res}_{s=\rho}Z_{\mathcal T}(s)
  =\frac{\zeta(\rho/2)L(\rho/2,\chi_{-4})}
    {2(1+2^{-\rho/2})\zeta'(\rho)}.
  \]
  Thus the square-root-height tree zeta has poles at the actual zeros `ρ` (on
  `Re s=1/2` under RH). Trivial zeros cancel. This is a reparametrization of the known
  unscaled closed form, not an isolation of `ζ(s)` or a proof of RH.
- **Corrected detector works:** use primitive triples only,
  `P_T=Σ_T c^{-1/4} e^{it ln√c}`, subtract the `s=2` main term
  `(1/π)X^{3/2+it}/(3/2+it)`. At `X=1000`, all six strongest peaks align with
  `γ_1,...,γ_6` (Fisher `p≈0.0024`); `log c`-weighted variant gives `|C_j|(ln X)^2`
  peaks, also 6/6 aligned.
- External assessment (`suggested-directions.md`) repeats the same scaling mistakes and
  also falsely suggests `ρ(A),ρ(C)>1`; in fact `ρ(A)=ρ(C)=1`, `ρ(B)=3+2√2`.

Recommendation: withdraw/rewrite as a short correction note built around the true
square-root-height pole theorem and the corrected detector; rename/remove isolation, table,
and old detector claims. See `round24/paper-audit.md` and `paper-corrected.tex`.

## 1. Rescaling/isolation theory (`rescaling-theory.md`)

- Correct general rational-rescaling law:
  \[
  Z_{\mathrm{prim}}^H(s)=Z_{\mathrm{all}}^F(\alpha s)/\zeta(d\alpha s),
  \]
  with exact formulas/poles for perimeter, area and legs; corrects a Round-5 perimeter
  region restriction `v<2u`.
- At `α=1/2`:
  - full lattice / gcd-primitive ratio = `ζ(s)`;
  - tree/lattice exact relation `8Z_T^{1/2}(s)+4=S_odd(s)=Z_prim(s)/(1+2^{-s/2})`;
  - tree closed form has `1/ζ(s)` → poles at `ρ`, not zeros cancellation;
  - linear `k` scaling of all triples gives `ζ(s/2)`; parameter-square scaling gives
    `ζ(s)` but is not all integer triples.
- Coefficient identities verified to `n≤10^6`; direct sums at `s=3,4,5` match to
  `10^{-8},10^{-11},10^{-14}`.

## 2. Generalized quadratic forms / class-number trees (`generalized-forms.md`)

- Proved and verified coefficientwise through `c≤260` for 14 discriminants:
  \[
  S_D(s)=\frac{w_D}{q}
  \sum_{\chi\in(\mathrm{Pic}(\mathbb Z[\sqrt{-D}])/\mathrm{Pic}[2])^\vee}A_\chi(s),
  \]
  with `q=h(-4D)/|\mathrm{Pic}[2]|`.
- The naive “number of components = class number” claim is **false**: primitive solutions
  correspond to split-only ideals with 2-torsion square root, and only characters of
  `G/G[2]` appear in the untwisted series. Even-height sector for `D≡3 mod4` is a
  conductor-2 phenomenon; `D=3,7` both have `h=1` yet extra non-square solutions.
- For `D=2`, explicit Berggren-type matrices cover all positive primitive solutions with
  `c≤300`; literature/obstruction discussion for `D=3,5,7`.
- No “forest vs tree isolates ζ/characters” theorem follows.

## 3. Tree depth and branch-restricted zetas (`depth-branches.md`)

- Pure `A^n`, `C^n` are parabolic with quadratic hypotenuses `2n²+6n+5`, `4n²+8n+5`;
  `B^n` hyperbolic with Binet growth `3+2√2`.
- Mixed words avoiding `B` are hyperbolic: alternating `CA` grows at `2+√3`; binary
  subtree pressure fit abscissa `σ_AC≈0.827` (rigorous window `[0.393,1]`).
- Exact branch zetas: `B`-branch meromorphic with poles
  `s=-2k+2πim/log(3+2√2)`, abscissa 0; `A/C` abscissa `1/2`, residues
  `1/(2√2)`, `1/4`; alternating `CA` constant term shifts poles to all integer real
  parts `-k`.
- Depth–height transition gives a Ruelle matrix-cocycle pressure; no new Selberg/Maass
  eigenvalues or Riemann zeros. The suggestion that “A and C branches grow polynomially”
  is only true for pure `A^n`/`C^n`, not mixed words; mostly true as stated for pure
  branches, with `B` hyperbolic; fractal/fractional abscissa picture is not supported
  beyond ordinary pressure.

## 4. Pythagorean quadruples (`pythagorean-quads.md`)

- Verified Euler parametrization. Primitive solutions have `d` odd and exactly one of
  `a,b,c` odd. In spinor form `v=(m+iq,n-ip)∈Z[i]^2`, primitivity means Gaussian gcd is
  a unit **and** `d` odd; rational gcd=1 is insufficient (hidden split-prime factors).
- Exact Dirichlet series:
  \[
  Z(s)=\sum_d P(d)d^{-s}
   =\frac{6\zeta(s-1)(1-2^{1-s})}{\beta(s)},\qquad
  F(s)=\sum_d r_3(d^2)d^{-s}
   =\frac{6\zeta(s-1)\zeta(s)(1-2^{1-s})}{\beta(s)},
  \]
  with `β=L(s,χ_{-4})`, `P(d)=6g(d)` odd `d`, `0` even. Residue at `s=2`: `3/G`
  (Catalan), poles at zeros of `β`, zeros at `1+ρ`, special values `Z(3)=24/π`,
  `Z(5)=96/(5π)`, `Z(0)=1`, `Z(-2)=7/10`.
- All 2,886 primitive solutions with `d≤41` form one connected component under Gaussian
  shears/signed permutations; no ternary Berggren tree, cycles present (consistent with
  class number one).
- **No BSD/elliptic L-value link:** `θ_{Z³}` is weight-3/2 Eisenstein, Shimura lift
  Eisenstein; square-index series involves nonfundamental discriminants and explicit
  class numbers; denominator is `β(s)`, not an elliptic curve L-function.

## 5. ML/GUE assessment (`ml-assessment.md`)

- 159,139 tree nodes, 18 local features; permutation FWER `p=0.75–0.84`; ridge/RF CV
  `R^2<0`; cross-correlation `p=0.56`; spectral test min `p=0.0115` over 38 tests
  (Bonferroni `0.0013`), no broad signal.
- No evidence local Berggren-tree statistics predict GUE/Montgomery zero gaps; would
  require explicit-formula/global spectral features, not local tree statistics.
- External assessment's factual errors and overstatements catalogued.

## 6. Pending corrections from Round 23 audit affecting public repo

- `paper/pgl-height-zeta-rational-scale.md` and `round23/pgl-final.md` still contain the
  pre-audit transposed non-simply-laced \(B/C/G_2\) formulas, wrong \(\sigma\)/tables, and
  the factor-\(\alpha\), \(q-1\) normalization errors flagged in `round23/audit-roadmap.md`.
- Lean `RationalScale/RootSystemHeightZeta.lean` formalizes the pre-audit abstract tables
  for `C2/G2/B2/B3/C3`; must be corrected/relabelled before claiming root-system theorem.
- Corrected explicit formulas are in `round23/audit-roadmap.md` and `output_round23_audit.txt`.
- The submitted paper corrections above are independent of that PGL issue.

## 7. Recommended next steps (Round 25)

1. **Correct public research record:** rewrite `paper/pgl-height-zeta-rational-scale.md`
   using corrected formulas (and add erratum note), fix `round23/pgl-final.md` or mark
   superseded, fix `RootSystemHeightZeta.lean` formulas/labels, update README.
2. **Rewrite submitted paper** using `round24/paper-corrected.tex`: true square-root
   pole theorem, corrected detector (6/6 peaks), corrected log derivative, remove false
   isolation/table claims; include honest relation to classical Gaussian zeta.
3. **Develop corrected detector** mathematically: prove/derive explicit formula for
   `P_T` with main term subtraction and compare with our scaled-zero signal methodology;
   check zeros/poles/residues and error control; maybe a clean note.
4. **Generalized forms theorem:** turn `S_D` character formula into a precise short paper;
   investigate `G/G[2]`, conductor-2 cases, generalized Berggren trees for `D=2` etc.;
   identify genuinely new exact results.
5. **Quadruple zeta note:** exact `Z(s)=6ζ(s−1)(1−2^{1−s})/L(s,χ_{-4})` and primitive
   param characterization is a clean self-contained result; check literature novelty.
6. **Branch zetas:** publish exact `B`/A/C/CA formulas if novel; assess pressure/fractal
   claims numerically.
7. Commit/push corrected repo state to `github.com/paulklemstine/newmath` after fixes;
   all new files remain under `~/newmath`; `~/lean` never touched.
