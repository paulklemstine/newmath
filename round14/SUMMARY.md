# Round 14 — summary: direct non-cancellation for A₂/B₂/G₂, rigorous Selberg cancellation, general function-field theorem, degree-9 Witten values, all-\(r\) moments, E₈ family

**Date:** 2026-12-30. **Work:** seven subagents; all files under `~/newmath/`; `~/lean` untouched
(`git status` clean). Reports in `round14/`; scripts/outputs in `experiments/` with prefix `round14`.

## 0. Headline box

1. **Direct non-cancellation now holds numerically for all three root systems.**
   - \(B_2\): first **20** zeros, `|A(ρ/4)|∈[0.23849,5.78775]`, median 1.873; no exact
     cancellation. Round-13 `j=6–8` values corrected (`T=18` truncation); corrected
     `j=8` amplitude matches the observed peak (`ratio 1.016`).
   - \(A_2\): first **8** zeros, `|ξ_{A_2}(ρ/3)|∈[1.23821,4.87088]`; predicted
     amplitudes match A₂ lines to `0.1–3.9%`, phases `<0.027 rad`.
   - \(G_2\): first **8** zeros, `|ξ_{G_2}(ρ/6)|∈[0.92140,2.88357]`; amplitudes match
     first 6 lines to `0.3–2.7%` (`j=7` ~10%), phases `<0.06 rad`.
   - Conservative lower bounds: `B₂ > 0.23848`, `A₂ > 1.23821`, `G₂ > 0.92140`.
2. **Selberg cancellation is now rigorous and numerically evaluated** (with corrected
   divisor): `Z_Δ(s)Z_S(2s)` has only simple pole `1/3` in `Re s>0`, and
   `S_R(s)Z_S(3s)` only simple pole `1/5`, without simplicity/non-cancellation
   assumptions. Mayer transfer-operator values:
   `Z_S(2/3)=-5.8551078550233162±9e-15`, `Z_S(3/5)=-12.823550472283024±3.2e-14`;
   residues `+0.5805564918093370±1e-14` and `+0.3176043500429796±3e-14`.
3. **General function-field theorem:** for a smooth curve \(C/\mathbb F_q\) whose affine
   ring \(A\) has class number 1 (`P_C(1)=1`),
   \[
   Z_>^{\rm prim}(x)=\frac{(1-qx^4)Z_>^{\rm all}(x)}{P_C(x^4)}
   \]
   has all \(8g\) scaled Frobenius poles on `Re s=1/8`, geometric poles at `1/2,1/3`, and a
   zero at `1/4`. Equal-degree/symmetric boundary handled and verified by enumeration.
   Obstruction: for odd \(q\ge5\), \(h=P_C(1)\ge(\sqrt q-1)^{2g}>1\), so no positive-genus
   class-number-one curves; no genus-2/3 examples found over `F_3`.
4. **Multiple Witten II:** exact degree-9 \(G_2\) values at `s=4` (e.g.
   `W_(1,2,2,2,1,1)(4)/π³⁶ = 17052740822550341 / 3618330762758042977891638268325335966080000000`
   and its conjugate), exact primitive seed sums, relation-module ranks, and negative
   checks extended to `B₂ n≤40`, `G₂ n≤24`. Classification: one Round-13 cross-pair
   correction (`n(m−n)=uv` is Eulerian with `S_uv(s)=2^s/(2^s+1)·ζ(s)²/ζ(2s)`); the
   other three cross-pairs remain unresolved; all 34 non-length-class orbit reps at
   `D=5..8` remain non-Eulerian.
5. **All-\(r\) area-angle moments and complete twisted Gaussian tower:**
   - closed finite Hecke-L formulas for all \(r\ge1\) Gaussian/Eisensteinian even/odd
     moments (odd-`R` new), validated at `u=6` to `10^{-21}`–`10^{-25}`;
     symmetric-power character support, binomial weights, generating functions.
   - twisted Gaussian tower completed for all `k mod 4`: `k≡1` `η(4z)²η(8z)²` (weight 2,
     level 32, CM elliptic curve conductor 32), `k≡2` `η(4z)^6` with
     `Σ χ_2(z)z²q^{N(z)}=4η(4z)^6`, `k≡3` weight-4 level-32 CM form; tree identities
     verified to `10^{-14}`–`10^{-19}`.
6. **New \(E_8\) primitive count and scaled poles:** `r_{E8}(n)=240 n^3 ∏_{p|n}(1+p^{-3})`,
   Dirichlet series `240 ζ(s)ζ(s-3)/ζ(2s)` with poles at `ρ/2` on `Re=1/4`; honest
   negative on direct \(E_8\)/Witten-zeta identity.
7. **\((L_*)\) still open;** finite-range numerics suggest `|A(σ+it)|` grows like
   `t^{max(0,1-4σ)}` on `0.13≤σ≤0.5`, `t≤10^4`, far below Zhai/Round 13, disfavouring
   \((L_*)\) in the tested range but not disproving it.

## 1. Direct non-cancellation (`direct-noncancellation.md`)

- **B₂** (Mellin–Barnes validated at `s=2` to `3×10^{-17}`, residue at `1/3`):
  evaluated first 20 zeros, all nonzero; `|A|∈[0.23849,5.78775]`, median 1.87322. Found and
  corrected Round-13 `T=18` truncation at `j=6,7,8`: corrected values
  `2.88799, 1.43247, 0.44566` (vs earlier `3.6227, 2.1368, 0.2351`); corrected `j=8`
  observed/predicted amplitude ratio now 1.016 (was 1.926). Conservative error `<10^{-5}`
  (typically `10^{-6}`–`10^{-8}`). Predictions vs observed B₂ amplitudes `r=0.991`.
  Stats: no value `<0.2`; weak positive correlation of `log|A|` with `log|ζ'(ρ)|`
  (Pearson `0.427`, Spearman `0.457`) and with `log|ρ|` (`0.23`).
- **A₂** representation `A_{A2}(s)=I_c+2B(1-s,2s-1)ζ(3s-1)`, validated at `s=2`
  against `π^6/2835` (`5.4×10^{-17}`), residues at `1/2,2/3` confirmed. First 8 zeros
  nonzero `|A|∈[1.23821,4.87088]`; amplitude predictions match observed A₂ lines
  `0.1–3.9%`, phases `<0.027` rad; error `<1.1×10^{-9}`.
- **G₂** endpoint-subtracted Mellin transform
  `A_{G2}(s)=I_c+[F_G(s,1-s)+F_G(s,5s-1)]ζ(6s-1)`, validated at `s=2` against
  `23π^12/297904566960` (`2.7×10^{-13}`), residues `1/3,1/5` confirmed. First 8 zeros
  nonzero `|A|∈[0.92140,2.88357]`; amplitude match `0.3–2.7%` for first 6 (`j=7` ~10%),
  phases `<0.06` rad; error `<2.7×10^{-9}`.
- No exact cancellation/zero found; all statements are finite numerical observations
  with controlled error, not all-zero proofs.

## 2. Selberg zeta cancellation (`selberg-numeric.md`)

- **Corrected divisor:** for `Z_S` of the modular surface in `Re s>0`, zeros at
  `s=1`, `1/2±ir_j` (Maass), `ρ/2` (nontrivial ζ zeros); only pole at `1/2`;
  negative integers are trivial zeros, not poles (`φ(1/2)=-1` finite). Corrects Round-13
  quantum report wording.
- **Theorem (given standard Selberg divisor and published Witten continuations):**
  `Z_Δ(s)Z_S(2s)` has only a simple pole at `1/3` with residue `Z_S(2/3)(-c'/3)`;
  `S_R(s)Z_S(3s)` only simple pole at `1/5` with residue `Z_S(3/5)Res_{1/5}S_R`.
  No simplicity/non-cancellation is needed to cancel the scaled-zero lines; those are
  only needed for finer scaled-zero residue values.
- **Numerical values** via Mayer transfer-operator determinant
  `Z_S(s)=det(1-L_s^2)` with Hurwitz-zeta matrix coefficients:
  `Z_S(2/3)=-5.8551078550233162±9e-15`,
  `Z_S(3/5)=-12.823550472283024±3.2e-14`;
  residues `+0.5805564918093370±1e-14` and `+0.3176043500429796±3e-14`. Verified zeros
  at `1`, `ρ_1/2`, first Maass point and pole at `1/2`.

## 3. General function-field theorem (`function-field-general.md`)

- Setup: `A=Γ(C∖{∞},O)` for smooth `C/F_q`, `#Pic^0(C)(F_q)=P_C(1)=1` (class number 1;
  `A` PID). Generating functions in `x=q^{-s}`:
  `Z_>^{all}=Σ_{a>b≥0} a_a a_b x^{3a+b}` with rational denominator
  `(1-qx^3)(1-q^2x^4)`.
  \[
  Z_>^{prim}(x)=\frac{Z_>^{all}(x)}{\zeta_A(4s)}
  =\frac{(1-qx^4)Z_>^{all}(x)}{P_C(x^4)}.
  \]
  All `8g` roots of `P_C(x^4)=0` lie on `|x|=q^{-1/8}` (scaled Frobenius poles,
  `Re s=1/8`), with geometric poles at `1/2,1/3` and zero at `1/4`. Exact finite
  exponential-sum coefficients and error `O(q^{H/8+ε})` by Weil RH.
- Equal-degree boundary includes leading-term cancellation and `m=±n` area-zero
  exclusion; primitive/symmetric versions divide by `ζ_A(4s)` with same pole radii.
  For `F_3` elliptic, `Z_= = 2 Z_>` and `Z_sym=4Z_>`; direct enumeration over the actual
  ring through height 15 matches all six series (primitive asymmetric coefficients at
  `h=6,9,11,12,14,15`: `3,9,27,27,72,324`).
- **Obstruction:** for odd `q≥5`, `h=P_C(1)=∏_{j=1}^g |1-α_j|^2 ≥ (√q−1)^{2g}>1`, so no
  positive-genus class-number-one affine curve for `q≥5`; exhaustive search over 162
  genus-2 degree-5 hyperelliptic models and 1458 genus-3 models over `F_3` found no `h=1`
  (min `h=7`).
- **Prior art:** function-field height zeta functions (Schanuel/Serre, DiPippo–Wan,
  Thunder–Widmer) and polynomial Pythagorean/Berggren analogues (arXiv:2310.02144) exist;
  no prior combination with the `ζ_A(4s)` quotient and `P_C(x^4)` scaled Frobenius poles.

## 4. Multiple Witten II (`multiple-zeta-2.md`)

- **Exact degree-9 \(G_2\) at `s=4`** via KMT V Thm 6.1 (with KMT IV misprints corrected):
  `W_(1,2,2,2,1,1)(4)/π^36 =
  17052740822550341/3618330762758042977891638268325335966080000000`,
  `W_(2,1,1,1,2,2)(4)/π^36 =
  5319186778297629109/139342704267456312914036966156310497909385600000000`.
  Exact primitive seed sums computed and verified against direct sums to ~50 digits.
- General exact B₂/G₂ length-class family tables and primitive seed sums.
- **Relation module ranks** `D=6,8,10`: five partial-fraction identities give `3,22,65`;
  adding KMT parity relation gives `4,25,69` (quotient dimensions `6,10,15`); no symbolic
  counterexample to conjecture.
- **Classification:** all 34 non-length-class \(B_2\) orbit reps at `D=5..8` fail strict
  rational reconstruction/PSLQ (no new Eulerian collapse). Corrected cross-pair remark:
  `n(m−n)=uv` is Eulerian with `S_uv(s)=2^s/(2^s+1)·ζ(s)²/ζ(2s)`; other three cross-pairs
  unknown after high-precision PSLQ.
- **Negative integers:** exact checks extended to `B₂ n≤40`, `G₂ n≤24`: all negative even
  vanish, all negative odd nonzero; Au Conjecture 1.3 still open in v5.

## 5. Area–angle II (`area-angle-2.md`)

- **All-`r` moment formulas** for Gaussian even/odd and Eisensteinian untwisted/twisted
  even/odd powers, finite binomial-weighted sums of `P_k`, `P^E_k`, or `Q_M` at common
  unitary argument `u`, validated at `u=6` for `r=2,3` to `10^{-21}`–`10^{-25}`.
- **Generating functions** in `r` resum to chamber sums with kernels
  `1/[1-(X²/16)sin²4θ]` and `1/[1-(4/27)X²sin²6φ]`; not Euler products.
- **Symmetric-power support:** character support of `r`-th moment is
  `ψ_k⊗Sym^{2r}(Ind ψ_4)`, `ψ_k⊗Sym^{2r}(Ind ψ_6)`, or `μ_k⊗Sym^{2r}(Ind ψ_6)`;
  for `r≥2` the moment is a finite linear combination of degree-2 constituent Hecke
  L-values, not the `Sym^{2r}` Euler product.
- **Cone vs lattice:** invariant parity components = `1/8` (Gaussian) or `1/12`
  (Eisensteinian) of full primitive lattice moments; opposite parity are genuine
  chamber/Shintani sums (no finite rational relation; PSLQ none).
- **Twisted level-9 family:** fixed `k≡3 mod6` twists access `M=k+12j`, `|j|≤r`; as
  `r→∞` all `f_{M,9}` with `M≡3 mod6`, weights `4 mod6`, level 9, trivial char, CM by
  `Q(√−3)` appear.

## 6. Hidden gems (`hidden-gems.md`)

- **E₈:** verified `σ_s` convolution, Hecke recurrence, `θ_{E8}=E4=1+240Σσ_3(n)q^n`,
  `r_E8(n)=240σ_3(n)`. New primitive \(E_8\)-root count
  `r_prim(n)=240 n^3 ∏_{p|n}(1+p^{-3})` with Dirichlet series
  `240 ζ(s)ζ(s-3)/ζ(2s)`, scaled-zero poles at `ρ/2` (`Re=1/4`). Honest negative on any
  \(E_8\)/exceptional Witten-zeta identity; universal leading-residue table for A₂–E₈.
- **Complete twisted Gaussian tower:** all `k mod 4` now explicit:
  `k≡1`: `η(4z)²η(8z)²` (weight 2, level 32, CM elliptic curve conductor 32);
  `k≡2`: `η(4z)^6` with exact theta `Σ χ_2(z)z²q^{N(z)}=4η(4z)^6`;
  `k≡3`: weight-4 level-32 CM form matching Gaussian trace formula. All tree-dictionary
  checks at `u=3,4` match to `10^{-14}`–`10^{-19}`.
- **Anti-Fibonacci / Q(√2):** exact Epstein–Hurwitz/Bessel continuation for `D=−7` with
  residue `1/√2` at `s=1/2`; exact Lambert/unit form for `Q(√2)` spine; no Dirichlet/Hecke
  identity.
- **Gu–Martin / Cohen–Lenstra:** verified oldspace divisor and weight-1 dihedral cusp count
  `(h_K−|Cl(K)[2]|)/2`; no newform-count expression via Witten values; factoring boundary
  remains clean (no attacks).

## 7. Growth II (`growth-2.md`)

- No proof of `(L*)` or mean-square (5.1); no rigorous exponent improves Round 13 `p_RH`
  or Zhai. Re-checked Shintani, Mordell–Tornheim, Rankin–Selberg, Eisenstein,
  Hecke-angular, double Euler–Maclaurin: no scalar FE or usable L² bound.
- **Numerics:** Stieltjes cutoff up to `X=10^15` (cross-checked against Au MB to
  `3.1×10^{-5}`) gives
  `|A(σ+it)| ≍ t^{max(0,1−4σ)}` on `0.13≤σ≤0.5`, `t≤10^4`, far below Zhai/Round 13,
  bounded on `σ≥1/4`. Strongly disfavours `(L*)` in finite range but cannot disprove it;
  short-`T` mean-square is pre-asymptotic even at `σ=1/4`.
- Sharpened target: prove chirp-oscillatory MB estimate at `σ=1/4` first (would give only
  unweighted `O(X^{1/4+ε})`, not `1/8`).

## 8. Corrections to Round 13

- **Scaled-zero values j=6–8:** corrected `T=18` truncation; `|A(ρ_8/4)|=0.44566`
  (was 0.23514), corrected amplitude ratio `1.016` (was 1.926). Round-13 conclusion "weak
  8th peak due to small |A|" is superseded; the corrected amplitude matches observed
  peak. See `direct-noncancellation.md`.
- **Selberg divisor:** negative integers are trivial zeros, not poles; only pole in
  `Re s>0` is `1/2`; cancellation theorem holds without simplicity/non-cancellation.
  See `selberg-numeric.md`.
- **Multiple-zeta cross-pair:** `n(m−n)=uv` is Eulerian, correcting Round-13 statement
  that all four cross-pairs were non-Eulerian; the other three remain unknown.
- **`(L*)` growth:** Round-13 corrected MB bound remains; Round-14 numerics only
  finite-range.

## 9. Round 15 recommended actions

1. **Write/assemble new paper/announcement:** unconditional smoothed theorem (via
   kernel-checked family 384), spectral detection of `γ/d`, rigorous Selberg cancellation
   with numerical residues, general function-field theorem, degree-9 \(G_2\) values,
   all-\(r\) moments, complete twisted Gaussian tower. Keep the old focused paper as
   baseline or merge; ensure honest hypothesis labels.
2. **Push `(L*)`:** target mean-square (5.1) / boundedness on `σ>1/8` via chirp-oscillatory
   Mellin–Barnes, starting at `σ=1/4`; investigate Shintani/spectral route; maybe use
   verified RH/ERH as a theorem in Lean in analytic arguments (not formalized growth).
3. **Direct non-cancellation rigor / larger zeros:** evaluate `A₂/G₂` first 20+ zeros,
   `B₂` higher zeros; search for zeros of `A` statistically; prove non-cancellation for
   common zeros? (likely open). Test integer relation between scaled-zero values and
   periods? unlikely.
4. **Formalize new structural results in Lean under `~/newmath/lean/`:** general
   parity/congruence seed-sum theorem for multiple Witten zetas, or function-field
   generating function (finite polynomial/rational identity), or negative-integer pattern
   (uses Au theorem—conditional).
5. **Function-field model:** explore equal-degree/all pairs theorem fully; look for
   non-hyperelliptic genus-2/3 curves over F₃ with `h=1` or prove none; write short note.
6. **Area-angle / modular:** see whether all-\(r\) moment identities yield a general
   symmetric-power linearization theorem and exact special-value formulas; connect to
   known period polynomials/symmetric power L-values; check for new rank-2
   non-homogeneous spectral gap / convex geometry links.
7. **E₈ and lattice-root primitive counts:** extend to E₆,E₇,F₄ and other root lattice
   theta series; see if primitive theta-convolution Dirichlet series
   `Z_Φ^{prim}=Z_Φ/ζ(ds)` yields new scaled-zero examples and exact rational values.
