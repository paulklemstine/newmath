# Round 15 — summary: inverse function-field theorem, root-lattice theta families, \(A_2\) tower, special values, Selberg/Maass divisor, sharp-growth barrier

**Date:** 2026-12-30. **Work:** six subagents; all files under `~/newmath/`, `~/lean` untouched
(`git status` clean). Reports in `round15/`; scripts/outputs in `experiments/` with prefix `round15`.

## 0. Headline box

1. **Function-field inverse theorem proved:** primitive asymmetric Pythagorean height counts
   determine the curve zeta polynomial:
   \[
   P_C(y)=\frac{(1-qy)Z_>^{\rm all}(x)}{Z_>^{\rm prim}(x)}\Big|_{y=x^4},
   \]
   with coefficient bound \(H_0\le 11g+3\) (`14` for \(g=1\)); reconstructed
   \(P_C(y)=1-3y+3y^2\) from exact coefficients. Moreover, a trigonometric/Weil bound
   **proves no genus \(g\ge2\) curve over \(\mathbb F_3\) has \(\#\mathrm{Jac}(C)(\mathbb F_3)=1\)**;
   exhaustive searches (all 531,441 normalized plane quartics; 19,683 genus-4 hyperelliptic
   models) find no \(h=1\). So the \(\mathbb F_3\) elliptic example is the unique class-number-one
   positive-genus function-field realization in this family.
2. **Root-lattice primitive theta family completed:** general \(Z_L^{\rm prim}=Z_L/\zeta(2s)\)
   with scaled zeros at \(\rho/2\); exact theta formulas and primitive representation counts for
   \(A_2,D_4,E_6,E_7,E_8\) (verified to \(n\le60/200\), zero mismatches); universal
   \(Z_L^{\rm prim}(0)=2\); \(E_8\) summatory constant \(6300/\pi^4\) and exact
   \(r_{\rm prim}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\). Sharp unweighted `X^{1/4+ε}` is blocked
   by vertical growth (`|Z_{E8}^{prim}(1/4+it)|\asymp t^{7/2+o(1)}`; Perron exponent `19/6`).
3. **\(A_2\) cubic tower completed:** general seed theorem \(P_p(s)=W_p(s)/\zeta(Ds)\);
   coefficientwise verification to \(n\le60{,}000\); parity-sector formulas; determinant-square
   obstruction explains no prime-index \(\sigma\)-self-similarity for \(A_2\); exact primitive
   values \(133/2073,\ 2062/131601,\ 4617899/1181820455,\ 5048515654/5169504765603\);
   weight-8 multiple values in \(\langle\pi^8,\pi^2\zeta(3)^2,\zeta(3)\zeta(5),\zeta(3,5)\rangle\);
   rational seed sums at \(s=1\); negative-integer behavior and `Z_prim(0)=-2/3, Z_prim'(0)=0`.
4. **Area–angle special values and resonances:** exact analytic-continuation values including
   `P_0(-1)=4πG/(9ζ(3))`, `P_0(-2)=π²ζ(3)/(15ζ(5))`, rational boundary values `-3/8,-5/12`,
   new moment `Re Z_G(-2,4;0)=1/256+Γ(1/4)^16/(3145728π^8)`, infinite rational family
   `Re S_{R,χ}(0,1/2;M)=-1/2` for `M≡9 mod 12`, resonance hyperplanes `2s+t=u_0`, and complete
   \(s=0\) Gaussian/Eisensteinian angle dictionaries for all residue classes.
5. **Selberg/Maass divisor fully analyzed:** canonical Maass-isolating quotient
   `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]` is holomorphic on `Re s>0` with zeros exactly at
   `1/(2d)±ir_j/d`; computed `Z_S'(2/3), Z_S'(3/5), Z_S'(1)`, `Res_{1/2}Z_S`; Gaussian
   Selberg trace formula validated spectrally vs geometrically to `1.47e-11`.
6. **Universal sharp-growth barrier made precise:** sharp unweighted
   `O(X^{1/(2d)+ε})` needs subpolynomial growth of `Z_all` on shrinking lines
   `Re s=1/(2d)+δ_j` or mean-square (5.1); proved signed Euler-quotient benchmarks under
   verified RH/384 (e.g. `ζ(2ds)/ζ(ds)` and `ζ(ks)/ζ(ds)` for `d≤k<2d`), and proved no
   nontrivial nonnegative-coefficient quotient among `∏ζ(k_i s)/ζ(ds)` with all `k_i≥d`.
   Round-14 growth extrapolations above `t=10^4` are cutoff artifacts; robust finite range
   still lies far below Zhai. Mean-square at `σ=1/4` through `T=500` is consistent with
   `T log T` (i.e. with (5.1) at `1/4`).

## 1. Function-field inverse theorem and curve classification (`function-field-2.md`)

- **Reconstruction theorem:** for \(C/\mathbb F_q\) with affine ring class number one,
  \(P_C(y)\) is uniquely recovered from primitive asymmetric coefficients; proof uses
  \(Z_>^{\rm prim}=(1-qx^4)Z_>^{\rm all}/P_C(x^4)\), with `x=q^{-s}`, `y=x^4`.
  Coefficient bound `H_0=v+8g≤11g+3`; for `g=1`, `H_0=14`. Direct ring enumeration through
  height 18 provided exact primitive coefficients and recovered `P_C(y)=1-3y+3y^2`.
- **Obstruction over F3:** elementary trigonometric bound (analyzing `N_1=1` and `N_1=0`)
  excludes `#Jac(C)(F_3)=1` for all `g≥2`. Exhaustive search: all `3^{12}=531,441`
  normalized plane quartics (4098 with `N_1=1`, none `h=1`, min smooth `h=9`); all 19,683
  degree-9 genus-4 hyperelliptic models (694 smooth `N_1=1`, none `h=1`, min `h=20`).
  Cites complete eight-field class-number-one classification.
- **All pairs tightened:** ordered all-pair series `4 Z_>^{all}+D(x)` with
  `D(x)=((q-3)/(q-1)) Σ a_a^2 x^{4a}`, no new pole radii; `D≡0` for `q=3`; error
  `O(q^{H/8})` or `O(H^{m-1}q^{H/8})` for multiplicity-`m` Frobenius roots.
- Literature: function-field height zeta/Schanuel and polynomial Pythagorean papers checked;
  novelty assessment included.

## 2. Root-lattice primitive theta zetas (`theta-lattices.md`)

- General: even lattice \(L\) rank \(r\), `θ_L(q)=Σ r_L(n)q^n`,
  `r_L^{prim}(n)=Σ_{d²|n} μ(d) r_L(n/d²)`, `Z_L^{prim}(s)=Z_L(s)/ζ(2s)` (d=2 row of
  rational-scale table); main pole at `s=r/2`, residue `(2π)^{r/2}/(Γ(r/2)√det L)`,
  scaled zeros at `ρ/2`; smoothed `O(X^{1/4+ε})` under RH+growth.
- Explicit formulas (verified vs PARI `qfrep`, n≤60, zero mismatches):
  - `A_2`: `r=6 Σ_{d|n} χ_{-3}(d)`, `Z=6 ζ(s)L(s,χ_{-3})`.
  - `D_4`: `r=24 Σ_{d|n,d odd} d`, `Z=24(1-2^{1-s})ζ(s)ζ(s-1)`.
  - `E_6`: `r=81 Σ χ_{-3}(n/d)d² − 9 Σ χ_{-3}(d)d²`,
    `Z=81ζ(s-2)L(s,χ_{-3})−9ζ(s)L(s-2,χ_{-3})`.
  - `E_7`: `θ_{E7}=b_0+126b_1 ∈ M_{7/2}(Γ_0(4))`; Cohen–Eisenstein + second Eisenstein
    basis, cusp space 0; no Euler product; primitive counts non-multiplicative.
  - `E_8`: `r=240σ_3(n)`, `Z=240ζ(s)ζ(s-3)`,
    `r_prim(n)=240n³∏_{p|n}(1+p^{-3})`.
  - `F_4`: odd (short roots norm1); `√2 F_4` has same theta series as `D_4`.
- Exact primitive formulas for `A_2,D_4,E_6,E_8` verified to `n≤200`; universal
  `Z_L(0)=-1`, so `Z_L^{prim}(0)=2` for every even lattice.
- E8 summatory main constant `6300/π⁴=64.6756882045…`; vertical growth on `Re s=1/4` is
  `t^{7/2+o(1)}` under RH/Lindelöf, giving Perron exponent `19/6` (convexity `118/37`);
  sharp `O(X^{1/4+ε})` blocked. Rank-1 `A_1` cancels completely (no scaled zeros).
- Novelty: quotient `Z_L/ζ(2s)`, Möbius square inversion, and scaled zeros classical
  (Nowak, Huxley–Nowak, Kane–Xue); new packaging is the uniform A₂–E₈ table, `Z^prim(0)=2`,
  exact values, and E8 Perron obstruction.

## 3. \(A_2\) cubic and rank-2 tower (`a2-cubic.md`)

- General `P_p(s)=W_p(s)/ζ(Ds)` for `p=(p1,p2,p3)`, `D=Σp_i`; coefficientwise
  `ξ_{A₂}(s)=ζ(3s)Z_prim(s)` to `n≤60,000` (0 mismatches). Parity sectors via level-2
  twisted sums; at `p=111,s=2` sectors sum to `1/3`.
- **No prime-index σ self-similarity for A2** (determinant-square obstruction), in contrast
  to B2 (`q=2`) and G2 (`q=3`).
- `ξ_{A₂}(2n)/π^{6n}` and new primitive quotients:
  `Z_prim(2)=133/2073`, `Z_prim(4)=2062/131601`, `Z_prim(6)=4617899/1181820455`,
  `Z_prim(8)=5048515654/5169504765603`.
- Symmetric even rational family including `T(2,2,4)+2T(2,4,2)=π⁸/14175`.
- Weight-8 space in `<π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(3,5)>`: all weights ≤7 Eulerian; weight 8
  has 4 Eulerian / 8 non-Eulerian reps; verified `T(3,3,3)=20ζ(9)-2π²ζ(7)`.
- Rational primitive seed sums at `s=1`: `P_111=2`, `P_112=1/2`, `P_121=P_211=5/4`,
  `P_123=1/6`, `P_222=1/3`, `P_341=7/12`.
- Negative/zero: `Z_prim(0)=-2/3`, `Z_prim'(0)=0`; exact negative-integer zero behavior and
  leading coefficients at `-1..-4`; contrasts with B₂/G₂ negative-odd poles.
- Unified `d=2,3,4,6` table constructed; literature (Romik, Espinosa–Moll,
  Huard–Williams–Zhang, KMT, Au, Onodera) cited.

## 4. Area–angle III (`area-angle-3.md`)

- Analytic-continuation values include `P_0(-1)=4πG/(9ζ(3))`,
  `P_0(-2)=π²ζ(3)/(15ζ(5))`, rational boundary values `-3/8, -5/12`; exact CM-period
  critical values for levels `4,16,32` and `3,9,27`.
- New exact values: `Re Z_G(-2,4;0)=1/256+Γ(1/4)^16/(3145728π^8)`;
  infinite rational family `Re S_{R,χ}(0,1/2;M)=-1/2` for `M≡9 mod12`.
- Resonance/pole hyperplanes `2s+t=u_0` with residue formulas; triangular moment inversion
  isolates individual Hecke L-functions; `Sym²(Ind ψ)=Ind(ψ²)⊕(ψ|_Q)` numerically checked.
- Complete `s=0` Gaussian/Eisensteinian angle dictionaries for all residue classes;
  theta/eta checks and LMFDB labels verified.
- Light cone/Shintani-period discussion; novelty claim limited to explicit formulas/packaging.

## 5. Selberg/Maass divisor (`selberg-2.md`)

- Full divisor of `F_B(s)=Z_Δ(s)Z_S(2s)` and `F_G(s)=S_R(s)Z_S(3s)`: cancellations at
  `1/2,1/4,1/3,1/6,ρ/4,ρ/6`; Maass zeros at `1/4±ir_j/2` and `1/6±ir_j/3`; boundary poles
  from `1+2^{-2s}`, `1+3^{-3s}`; explicit negative-real divisor formulas.
- **Maass-isolating quotient:** `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]` holomorphic on `Re s>0`,
  zeros exactly `1/(2d)±ir_j/d`; reciprocal has poles exactly at rescaled Maass zeros.
- Improved numerics: `Z_S'(2/3)=60.143863579640504±5e-15`,
  `Z_S'(3/5)=179.00625710141238±2.4e-14`, `Z_S'(1)=4.258578701325428`,
  `Res_{1/2}Z_S=-1.8876042733414095`, plus removable product values at `1/2,1/3,1/4,1/6`.
- Selberg trace formula validation: Gaussian trace formula PSL(2,Z) spectral vs geometric
  sides agrees to `1.47e-11` (`t=0.1`) and `1.45e-9` (`t=0.05`).
- Conclusion: exact divisor and `N_d` structure new; no zero-free region; Maass zeros do not
  enter smoothed primitive Pythagorean counts (Perron sees poles of `Z_Δ`, not zeros of
  `F_B`).

## 6. Growth III and universal barrier (`growth-3.md`)

- **Universal Perron barrier:** sharp-cutoff exponent `E(σ_0,p)=(σ_0+p)/(1+p)`; sharp
  unweighted `O(X^{1/(2d)+ε})` requires subpolynomial growth of `Z_all` on
  `Re s=1/(2d)+δ_j` or mean-square (5.1). For `A(s)`: boundary exponents `9/16` (Zhai/RH13),
  `5/12` (chirp candidate), `1/8` ((L*) input); optimized `1/2, 1/4, 1/8`.
- **Euler-product benchmarks (proved under verified RH/384):**
  `ζ(2ds)/ζ(ds)` gives `Σ_{n≤X} c_d(n)=Σ_{m≤X^{1/d}} λ(m)=O_ε(X^{1/(2d)+ε})`;
  for `d≤k<2d`, `ζ(ks)/ζ(ds)` gives `X^{1/k}/ζ(d/k)+O_ε(X^{1/(2d)+ε})` (e.g.
  `ζ(3s)/ζ(2s)` gives `O(X^{1/4+ε})`); for `k<d`, degraded exponent `(d-k+1)/(3d-k)`.
  Signed coefficients explicitly; no nontrivial nonnegative-coefficient quotient exists
  among `∏ζ(k_i s)/ζ(ds)` with all `k_i≥d` (nonnegative examples need cancellation or
  `k_i<d`, e.g. `ζ(s)/ζ(2s)=Σμ²(n)n^{-s}`).
- E8 primitive series has nonnegative coefficients but `ζ(s-3)` growth gives `p=7/2`,
  vertical `E=5/6`, horizontal obstruction `>3` (blocked).
- Numerics: Round-14 extrapolations beyond `t=10^4` are cutoff artifacts (drift up to 170% at
  `t=10^5`, `X=10^15..10^17`); robust `t≤10^4` range still far below Zhai, fitted exponent
  unstable ±0.1. Mean-square at `σ=1/4` to `T=500`: `p_ms=0.124±0.016`,
  `I(T)/(T log T)≈2.0–2.1`, consistent with `T log T` and (5.1) at `1/4`.
- Fresh `(L*)` attempt: no new pointwise bound; one mean-square refinement via Hardy
  convexity `λ(1/4)≤211/119≈1.773` (no unweighted gain).

## 7. What we can now infer/deduce

1. **A general inverse/spectral dictionary:** in the function-field setting the primitive
   Pythagorean height series is not merely controlled by the curve zeta—it **determines**
   it, including Frobenius eigenvalues; class-number-one realizability is extremely rigid
   (over `F_3` only the elliptic example survives).
2. **A unified rational-scale family beyond root systems:** root-lattice theta series give
   `d=2` primitive zeta examples for `A_2,D_4,E_6,E_7,E_8`, with universal `Z^prim(0)=2` and
   the same scaled-zero line `Re s=1/4`; the same vertical-growth barrier blocks sharp
   unweighted bounds for all rank≥2.
3. **Sharp unweighted theorems are provable only for signed/numerator-bounded models**
   under RH/384; nonnegative-coefficient examples with `k_i≥d` all fail due to growth, so
   the barrier is structural, not an artifact of `A(s)`.
4. **A2 vs B2/G2 distinction:** prime-index parity/congruence self-similarity requires a
   binary determinant-square structure (B2/G2); A2 has none, yet `P_p=W_p/ζ(Ds)` still
   holds.
5. **The Selberg side is now fully mapped:** scaled zeros of `Z_Δ,S_R` cancel against
   Selberg zeros; the Maass spectrum is isolated by the natural quotient `N_d`, but does
   not enter the smoothed count. The trace formula check validates the spectral numerics.
6. **Exact analytic-continuation values** from the area–angle cone zeta (Catalan's constant,
   ζ(3)/ζ(5), Γ(1/4)^16, rational infinite families) show the moment identities are genuine
   special-value formulas beyond formal Fourier manipulations.

## 8. Corrections / updates to earlier rounds

- Round-14 growth extrapolations above `t≈10^4` are cutoff artifacts; only robust range
  `t≤10^4` should be quoted (see `growth-3.md`).
- Round-14 "no genus-2/3 class-number-one curves over F3 found" is now strengthened to a
  **proof** that no genus≥2 curve over `F_3` has `h=1`.
- Theta-lattice Perron exponent for E8 unweighted summatory is `19/6` (vertical growth
  `t^{7/2}`); growth-3's general barrier exponents concern normalized/cutoff variants and
  agree on the qualitative obstruction. Use theta report for E8's explicit exponent.
- Round-13/14 Selberg numerics refined with derivatives and product values; no change to
  cancellation theorem.

## 9. Round 16 recommended actions

1. **Package the standalone paper(s):** (a) function-field Pythagorean inverse theorem and
   class-number-one classification (short, self-contained); (b) root-lattice primitive theta
   zeta family and sharp-growth barrier; (c) synthesize the unconditional smoothed theorem,
   spectral detection, Selberg cancellation, and \(A_2\) tower.
2. **Push the inverse theorem to non-class-number-one curves:** use ideal/class-group
   Möbius decomposition; maybe recover class group and zeta from modified counts; connect
   to class-group characters (`P_K`).
3. **Use `N_d(s)` and Selberg trace formula:** investigate whether the reciprocal Maass
   quotient can be realized as a combinatorial count (e.g. geodesics) and whether rescaled
   Maass zeros appear in a modified primitive count.
4. **Attack sharp unweighted via mean-square:** at `σ=1/4`, prove `∫|A|²≪T^{1+ε}` or
   `T log T` (Round 15 numerics support); this would give unweighted `O(X^{1/4+ε})`
   (matching Wild's exponent) and is a realistic target below `(L*)`.
5. **Lean formalization under `~/newmath/lean/`:** formalize the algebraic seed-sum theorem
   (A₂/B₂/G₂) or the function-field finite identity/reconstruction; use standalone projects,
   never touching `~/lean`.
6. **Extend root-lattice / modular-form dictionary:** non-root lattices (Leech, Barnes–Wall,
   Coxeter–Todd), theta series with cusp forms; check whether any numerator has subpoly
   growth on the scaled line (sharp unweighted model search).
7. **Explore \(A_2\) multiple zeta structure further:** relation module at higher weights,
   exact eval of `T(3,3,3)` style mixed MZV identities, and compare with B₂/G₂.
