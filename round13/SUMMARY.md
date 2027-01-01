# Round 13 — summary: RH/ERH kernel-checked, zero-frequency detection, Selberg cancellation, multiple Witten families, area-angle twists, function-field model

**Date:** 2026-12-30. **Work:** seven subagents plus one independent construction. All files under
`~/newmath/`; `~/lean` was never modified (clean `git status`). Reports in `round13/`;
scripts/outputs in `experiments/` with prefix `round13`.

## 0. Headline box

1. **Family 384 is genuine and kernel-checked** (`erh-384-check.md`). Lean 4.34.1 built
   `OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures` (1082 modules, including
   all 631 ERH files, 78,078 lines) in 12 min; `#print axioms` for `riemannHypothesis`,
   `extended_riemann_hypothesis`, `generalized_riemann_hypothesis`, Hecke/Artin existence,
   and `dedekindZeta_criticalLine` gives only `[propext, Classical.choice, Quot.sound]`.
   Zero `sorry`/`axiom`/`native_decide`/`unsafe` in the closure. Consequence: **the
   smoothed Pythagorean area theorem `O_{w,ε}(X^{1/8+ε})` is now unconditional** (modulo
   the published polynomial-growth inputs of Zhai/Titchmarsh; 384 does not formalize those).
   Unweighted `O(X^{1/8+ε})` still needs `(L*)`.
2. **Scaled Riemann-zero frequencies detected** (`scaled-zero-signal.md`). Triangular
   smoothed residuals of the actual counting streams show sharp peaks at `γ_j/4` (B₂),
   `γ_j/6` (G₂), `γ_j/3` (A₂) for the first 7–8 zeros, frequency errors ≤0.014 versus
   resolutions 0.20–0.34; null tests p≈0.001–0.002. Direct Mellin–Barnes evaluation gives
   `A(ρ_j/4) ≠ 0` for the first 8 zeros (`|A|∈[0.235,3.623]`), and the residue formula
   predicts observed amplitudes/phases for the first five isolated peaks to 0.1%–3.7% and
   <0.013 rad.
3. **Exact Selberg-zeta cancellation** (`quantum-bridge.md`): `Z_Δ(s)Z_S(2s)` and
   `S_R(s)Z_S(3s)` cancel the scaled-zero lines, leaving only simple poles at `1/3` and
   `1/5` in `Re s>0`; exact Witten-operator determinants and `S_R(0)=-5/12`,
   `S_R'(0)=½ln2−⅛ln3`.
4. **New exact multiple-Witten rational families** (`multiple-zeta.md`): general
   parity/congruence seed-sum theorem for arbitrary exponent tuples; new B₂ values
   `641/1859138`, `4847/2788707`, `55360397/5810302084962`, `1401054529/29051510424810`;
   first new G₂ degree-9 family `3964841/2044508216192`, `177887/1022254108096`;
   negative-integer zero/pole pattern for `Z_Δ,S_R`.
5. **Area–angle automorphic bridge** (`area-angle.md`): `R=-(2/(3√3))Im((m-nω)^6)` and
   twisted level-9 tree dictionary with `η(3z)^8`; exact non-positive-integer moment
   identities realizing symmetric-square pieces of `4.5.b.a`, `3.7.b.a`, plus twisted
   weights 10/16.
6. **Function-field exact model** (`function-field.md`): over the PID coordinate ring of
   an elliptic curve over `F_3`, primitive Pythagorean pairs have an explicit rational
   generating function whose poles include **quarter-scaled Frobenius eigenvalues** on
   `Re s=1/8`; RH is a theorem (Weil), and enumeration over the actual ring matches.
7. **(L\*) remains open** (`growth-attack.md`), with an important correction to Round 12:
   the Mellin–Barnes kernel loses `∫|F|dy≍|t|^{1/2}`, so the earlier `1−4σ` RH claim is
   withdrawn; corrected RH exponent is `3/2−4σ` on `(1/8,1/4]` and `1−2σ` on `[1/4,1/2]`,
   still `1` at `1/8`. No new unweighted exponent beats `1/4`, `24/73`, or `127/616`.

## 1. ERH / family 384 kernel check (`erh-384-check.md`)

- Snapshot: `/tmp/opencode/openai-math-full/lean`, git `0364b3e06d1c3b91010358658966a9ae79491f15`;
  copy built at `/tmp/opencode/openai384-build`; original repos untouched.
- Targets and declarations:
  - `Main.lean:16–25`: `dedekindZeta_criticalLine` and Mathlib `riemannHypothesis`;
  - `FormalConjectures.lean:179–208,245–262`: GRH for primitive Dirichlet characters and
    Dedekind ERH for every number field/universe;
  - `Main.lean:30–45`: `exists_heckeLFunction`, `exists_artinLFunction`.
- Formal statement is genuine Dedekind-zeta ERH (`IsDedekindZeta` quantifies over analytic
  continuations, existence constructed), not a weakened/vacuous variant. Four inputs
  (`primeTarget`, `hasDigitPrimes`, `arithmeticBound`, `gainLowerBound`) are proved
  theorems; no circularity; one harmless non-logical `opaque evalBundle`.
- Build: `lake build OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures`,
  exit 0, `10005 jobs`, ~12 min. Axioms log only standard three.
- What changes: `Theorem A` (smoothed weight, and triangular/averaged corollary) becomes
  **unconditional**; all poles `ρ/4` are unconditionally on `Re=1/8`. Not changed:
  `(L*)`, simplicity, non-cancellation for all zeros, symmetric zero-sum convergence,
  and polynomial growth inputs (not formalized by 384). No effective zero-free region.

## 2. Scaled-zero signal (`scaled-zero-signal.md`)

- **B₂ area** (`Δ=mn(m²−n²)`, 53,069,951 primitive seeds to `10^16`): triangular-smoothed
  residual `S_{w1}-(2c/3)X^{1/2}+(3c'/4)X^{1/3}` normalized by `X^{1/8}`; Hann spectrum
  resolution 0.303; first 7 peaks at `γ_j/4` with errors ≤0.0092 and peak/background
  2.3–35. Fisher random-set p=0.0020, translation p=0.0020, shuffle p=0.0010.
- **G₂ stream** (1,176,390 seeds to `10^20`): peaks at `γ_j/6`, first 7 errors ≤0.0099;
  null p=0.0010–0.0017.
- **A₂ cubic** (34,354,045 primitive seeds to `10^11`): peaks at `γ_j/3`, first 8 errors
  ≤0.0081, peak/background up to 81; null p=0.0010–0.0015. Derived and checked
  `Res_{2/3}ξ_{A₂}=Γ(1/3)^2/(3Γ(2/3))`, `Res_{1/2}ξ_{A₂}=ζ(1/2)`.
- **Direct non-cancellation:** Mellin–Barnes continuation of `A(s)=ξ_{B₂}(s)` evaluated at
  `s=ρ_j/4`, `j=1..8`: all nonzero, `|A|` from 0.235 to 3.623; error control <10⁻⁴
  (first zero <10⁻⁷). Residue formula `C_ρ=4A(ρ/4)/[(1+2^{-ρ/2})ρ(ρ+4)ζ'(ρ)]` matches
  observed first-five Fourier amplitudes to 0.1%–3.7% and phases to <0.013 rad; weak
  j=8 peak explained by small `|A|=0.235`, not cancellation.
- **Honest scope:** peaks and values are finite numerical observations; only smoothed
  theorem is proved. Non-cancellation tested for 8 B₂ zeros only; A₂/G₂ direct values not
  yet computed.

## 3. Quantum / spectral bridge (`quantum-bridge.md`)

- q-deformed Chern–Simons limits `lim_{K→∞} ζ_G(s;q0)=|Z_G| ζ_G(s)` verified for Spin(5)
  (`|Z|=2`) and G₂ (`|Z|=1`) at `s=2,4`; exact normalized-limit formulas for `Z_Δ(2k)`,
  `S_R(2k)`.
- Abstract Witten operator zeta-determinants:
  `det_ζ A_{B₂}=2^{1/4}(2π)^{-3/2}`, `det_ζ A_{G₂}=√6(2π)^{-5/2}`; new
  `S_R(0)=-5/12`, `S_R'(0)=½ln2−⅛ln3`, `Z_Δ(0)=-3/8`, `Z_Δ'(0)=−⅛ln2`.
- **Laplace obstruction:** positive pole lattice `{1/2,1/3}` / `{1/3,1/5}` violates the
  spacing-1 pole lattice `d/2−k` of a closed-manifold Laplace–Beltrami operator.
- **Selberg cancellation:** `Z_S(s)` has zeros at `ρ/2`, so `Z_S(2s)` vanishes at `ρ/4`
  and `Z_S(3s)` at `ρ/6`. Hence `Z_Δ(s)Z_S(2s)` has only simple pole `1/3` in `Re s>0`,
  and `S_R(s)Z_S(3s)` only `1/5`; residues reduce to `Z_S(2/3),Z_S(3/5)` (not yet
  numerically evaluated).
- Nahm-sums catalog check: no B₂/G₂ overlap; honest negative.

## 4. Multiple Witten zetas (`multiple-zeta.md`)

- General seed theorem for exponent tuple `p`:
  `P_p^{B2}=[W_p−2^{-(p1+p4)s}W_{σ_B p}]/[(1−2^{-Ds})ζ(Ds)]` with
  `σ_B(p)=(p2,p1,p4,p3)`; `E_p^{G2}=[W_p−3^{-(p1+p5+p6)s}W_{σ_G p}]/[(1−3^{-Ds})ζ(Ds)]`
  with `σ_G(p)=(p2,p1,p5,p6,p3,p4)`. Round-11 `F_L,F_S,R` are specializations.
- New exact rational families (verified to 28–32 digits): B₂ `P_(3,1,1,3)(2)=641/1859138`,
  `P_(1,3,3,1)(2)=4847/2788707`, `P_(2,1,1,2)(4)=55360397/5810302084962`,
  `P_(1,2,2,1)(4)=1401054529/29051510424810`; G₂ degree-9
  `E_(1,2,2,2,1,1)(2)=3964841/2044508216192`,
  `E_(2,1,1,1,2,2)(2)=177887/1022254108096`.
- Eulerian collapses `S_mn(s)=ζ(s)^2/[ζ(2s)(2^s+1)]` (`s=2: 1/2`),
  `S_diff(s)=½[ζ(s)^2/ζ(2s)(1−2^{-s})/(1+2^{-s})−1]` (`s=2: 1/4`); cross products and
  non-length-class tuples are genuine non-Eulerian multiple values.
- Negative integers: `ξ_{B₂},ξ_{G₂}` vanish at negative even integers (Au rank-2 vanishing)
  and are nonzero at tested negative odd integers; quotients `Z_Δ,S_R` have zeros of order
  ≥1 at every negative even integer and simple poles at every negative odd integer (simple
  zeros conditional on Au Conjecture 1.3). `S_R'(0)=½ln2−⅛ln3`.
- Five fixed-weight partial-fraction relations are classical Tornheim/Witten relations
  (not claimed new).

## 5. Area–angle bridge (`area-angle.md`)

- Harmonic identities: `Δ=¼Im((m+in)^4)`, `R=−(2/(3√3))Im((m−nω)^6)`,
  `ΔD=−(1/6)Im((m−nω)^6)`; theta series `Θ₄=4f_{4.5.b.a}`, `Θ₆=6f_{3.7.b.a}`.
- Twisted cubic theta `Σ_{π∤z} χ_π(z)Re(z³)q^{N(z)}=6η(3z)^8` exact through `n≤100`;
  yields twisted level-9 tree dictionary for `k≡3 mod6`:
  `Σ_seeds χ_π(m−n)cos(kθ)N^{-u} = ½[L(u+k/2,f_{k,9})/L(2u,χ_{−3})−1]` (checked to
  `3×10^{-18}` at `u=4`).
- Joint area–angle zeta interior has no finite Hecke/Euler-product factorization; exact
  automorphic identities occur at `s=0` and non-positive integers. Gaussian `s=−1,−2` and
  Eisensteinian `s=−2` moment identities express positive area/angle moments as finite
  CM Hecke-L combinations; `Δ²`/`R²` moments realize symmetric-square pieces of
  `f_{4.5.b.a}`/`f_{3.7.b.a}`; twisted `R²χ_π cos3θ` links `η(3z)^8` with weights 10/16.
- Honest: classical Hecke theory; new harmonic sextic reading, twisted dictionary, joint
  moment identities, symmetric-square packaging; no new L-function.

## 6. Pell / class groups (`pell-classgroup.md`)

- Real quadratic primitive principal ideal zeta:
  `P_K^{prin}(s)=1/(h_K ζ(2s)) Σ_χ L_K(s,χ)`, residue `12R/(π²√D)` independent of `h`;
  verified at `s=2,3` for 17 fields (`D=5,8,12,13,...,229`). Nonzero numerator at `ρ/2`
  checked; scaled poles persist.
- `Q(√2)` Berggren–Pell spine: Binet expansion and meromorphic continuation of spine zeta;
  rightmost poles on `Re s=0`, no pole at `s=1`; no product/ratio identity with
  area/hypotenuse zetas — only regulator `log(1+√2)` and base `3+2√2` link. Anti-Fibonacci
  `x²+7` lead negative for a Dirichlet identity.
- Class-group character ladder verified for new `h=4,5,6` discriminants
  (`D=-120,-136,-103,-104,-152,-424`); `47.1.b.a` coefficients rebuilt with 0/2000 LMFDB
  trace mismatches; first critical-line zeros computed.
- Factoring/crypto: no new mathematical pathway; Gu–Martin/newform-count and
  Cohen–Lenstra boundaries unchanged (defensive/theoretical only).

## 7. Growth attack (`growth-attack.md`)

- **Correction to Round 12** (also noted at top of `round12/growth-and-erh.md`): the
  Mellin–Barnes kernel `F(s,c+iy)` does not decay exponentially uniformly in `|t|`;
  stationary phase gives `∫|F|dy ≍ |t|^{1/2}`. Thus the claimed RH `1−4σ` and Perron
  exponent `1/4` are withdrawn.
- Corrected RH pointwise exponent: `p_RH(σ)=3/2−4σ` on `(1/8,1/4]`, `1−2σ` on
  `[1/4,1/2]`, `0` (up to logs) on `[1/2,∞)`; still `1` at `1/8`. Improves Zhai for every
  `σ>1/8`, but Perron optimum remains `O(X^{1/2+ε})`. (L*) still open.
- Gaussian angular/Hecke expansion: explicit coefficients `a_k(s)` positive, `∼C_s k^{s−1}`,
  exact only for `Re s>1/2` as Abel limit; non-summable, no scalar FE; no growth gain.
- Best verified unweighted exponents unchanged: Wild `1/4`, Zhai mean-square `24/73≈0.3288`,
  Zhai RH `127/616≈0.2062`. Numerics: lattice residual RMS/`u^{1/8}≈0.31–0.39` to `3·10^10`;
  vertical test at `σ=3/16` inconclusive but far below Zhai; mean-square (5.1) remains
  natural target.

## 8. Function-field exact model (`function-field.md`, independent)

- `A=F_3[x,y]/(y²−x³−2x−2)`, coordinate ring of elliptic curve `E/F_3` with `#E(F_3)=1`,
  so `A` is a PID; `ζ_A(s)=(1−3·3^{-s}+3·3^{-2s})/(1−3^{1-s})=P(x)/(1−3x)`,
  `P(z)=1−3z+3z²` with roots `3^{-1/2}e^{±iπ/6}`.
- Asymmetric primitive Pythagorean pairs (`deg m>deg n≥0`, unit classes) have
  `Z_all(x)=3x^6(1−9x^4+9x^5)/[(1−9x^4)(1−3x^3)]` and
  `Z_prim(x)=Z_all(x)(1−3x^4)/P(x^4)`.
- Poles of `Z_prim`: geometric at `Re s=1/2,1/3`; **scaled Frobenius eigenvalues at
  `Re s=1/8`** (eight simple poles from `P(x^4)=0`); zero at `Re s=1/4`. Weil RH is a
  theorem, so error is an explicit finite Frobenius exponential sum. Direct enumeration
  over the actual ring matches coefficients: primitive `3,9,27,27,72` vs all
  `3,9,27,27,81` through area degree 14.

## 9. What is proved / observed / external

- **Proved algebraically:** seed-sum theorem, multiple Witten identities and rational
  values (conditional on cited KMT/Au theorems for evaluation), area-angle theta/twist
  identities, real-quadratic `P_K^{prin}` identity, function-field rational generating
  functions and scaled Frobenius poles (Weil RH), Selberg divisor cancellation (given
  standard Selberg divisor/simple zeros), spectral determinant values and Laplace
  obstruction.
- **Kernel-checked external input:** family 384 ERH/RH in Lean 4.34.1, standard axioms;
  makes the smoothed `X^{1/8+ε}` theorem unconditional modulo published Zhai/Titchmarsh
  growth bounds (not formalized by 384).
- **Numerical observations:** spectral peaks at `γ_j/d`, direct nonzero `A(ρ_j/4)` for 8
  zeros, amplitude/phase match; finite-range residual RMS; growth test; function-field
  direct enumeration check (exact finite check).
- **Still open:** `(L*)` and unweighted `O(X^{1/8+ε})` under RH alone; non-cancellation for
  all zeros and for A₂/G₂; simplicity; symmetric convergence; effective zero-free region;
  G₂ degree-9 `s=4` exact; classification of non-length-class multiple values; numerical
  `Z_S(2/3),Z_S(3/5)`.

## 10. Round 14 recommended actions

1. **Update the focused paper** to state the smoothed theorem unconditionally using the
   kernel-checked family 384, with a precise caveat on the formalized/analytic inputs and
   on `(L*)`; add the Round-13 frequency/non-cancellation and Selberg-cancellation results.
2. **Compute `A₂(ρ/3)` and `A_{G₂}(ρ/6)` directly** (Mellin–Barnes analogues) for first
   ~10 zeros and compare predicted residue amplitudes/phases to spectra; extend B₂ to
   more zeros and test amplitude-vs-`1/|ζ'|` scaling.
3. **Numerically evaluate `Z_S(2/3)` and `Z_S(3/5)`** (Selberg zeta via transfer operator /
   scattering formula) to test the residue identities in the cancellation theorem.
4. **Attack `(L*)` via mean-square (5.1)**; test possible spectral/Shintani routes and
   formalize polynomial-growth inputs if feasible (all new files under `~/newmath/lean/`).
5. **Finish multiple-zeta structure:** exact degree-9 G₂ `s=4`; verify relation-module
   conjecture; classify Eulerian vs genuine non-length-class values; maybe formalize the
   general parity-split seed theorem in a new standalone `newmath/lean/rational-scale` project.
6. **Push the function-field model** to higher genus / equal-degree pairs and write a short
   standalone note if novelty check passes.
