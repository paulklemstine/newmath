# Round 18 — summary: mean-square `T^{3/2} log^4 T`, explicit zero-sum/40 zeros, Maass frequency detection, number-field Hecke scaled zeros, colored MZV relations, Lean II, papers

**Date:** 2026-12-30. **Work:** eight agents; all files under `~/newmath/`; `~/lean` untouched
(clean `git status`). Reports in `round18/`; scripts/outputs in `experiments/` with prefix
`round18`. Papers updated in `paper/` (Round-17 integration; Round-18 results in
`paper/round18-addendum.md`; see `paper/README.md`).

## 0. Headline box

1. **Improved unconditional mean-square bound** (`meansquare-2.md`):
   \[
   \int_T^{2T}|A(1/4+it)|^2\,dt\ll T^{3/2}\log^4T,
   \]
   using Zhai (2002) Lemma 3.2: \(\int_1^T|F(u)|^2du\ll T^{5/4}\log^4T\) (\(\beta=5/4\)
   in the Round-17 slicing/Plancherel theorem). Numerics confirm
   \(\int_U^{2U}|F|^2/U^{5/4}\approx0.12\) to \(6\times10^7\). Unweighted Perron exponent
   from this is only \(2/5\); no improvement to Zhai's \(127/616\).
   OD-T attacked with explicit kernel constants; true absolute kernel bound is only
   \(\sim15\)–\(17\times\) diagonal at `T=100–400`; cluster diagnostic
   \(\sum B_j^2/\sum M_j\approx1.47\)–1.56; conditional cluster hypothesis (CL-T) would give
   \(T^{1+\varepsilon}\) on the sharp term-(0,0). New resonant model
   `Z_res=ζ(2s)^2` has mean square `~T log^4 T=T^{1+o(1)}`.
2. **Rescaled Maass zeros detected numerically** (`maass-signal.md`). Exact positive
   generalized expansion built to \(Y=10^6\): 998 primitive norm groups, 4,822
   geodesic-multiset atoms, 16,256 generalized atoms; partial `s=5` sum matches Mayer
   `Q_1(5)` to `2.6e-16`. Smoothed residual peak at `9.5313` vs \(r_1=9.5337\)
   (error `-0.0024`, amplitude `0.011932` vs predicted `0.011933`, phase `-0.0001` rad);
   second at `12.1400` vs `12.1730` (amplitude ratio `1.003`, phase `0.0004`). `d=2`
   confirms `r_j/d` scaling. Nulls: comb p=`0.0096`, translation `0.0218`, shuffle
   `0.001`; \(r_1\) empirical p=`0.00015`; Riemann baselines `γ_j/2`,`γ_j` no signal
   (`p=0.646`,`0.855`). Ten-pole reconstruction explains `R²=0.822`. Gap statistics:
   Maass normalized-gap variance `0.455` (odd `0.203`, even `0.266`) vs Riemann `0.112`;
   cross-parity near-degeneracies. Mayer Newton confirmed `r_11,r_20,r_30` to
   `~1e-7–5e-7`.
3. **Twisted number-field rational-scale theorem** (`numberfield-scale.md`,
   `wildcard-links.md`): proved
   \[
   \widehat Q(\chi;s)=\frac1h\sum_\psi L_K(3s,\psi)L_K(s,\chi\psi^{-1}),\quad
   \widehat P(\chi;s)=\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)},\quad
   P_0(s)=\frac1{h^2}\sum_{\chi,\psi}
   \frac{L_K(3s,\psi)L_K(s,\chi\psi^{-1})}{L_K(4s,\chi)}.
   \]
   Verified through norm 4096 for `D=-20,-23,-47,-120,5,40` (max error `1.13e-14`);
   poles at `ρ/4` of class-group/Hecke L-functions, on Re=1/8 under family-384 ERH;
   smoothed `O(X^{1/8+ε})` under vertical growth. 28 first/second zeros across six fields
   all have nonzero `\widehat Q` and residues. `P_0(0)=-1/w_K` imaginary quadratic;
   simple zero at 0 real quadratic. For `D=-23`, zeros of weight-one level-23 dihedral
   newform give nonzero primitive-pair poles.
4. **Rigorous explicit zero-sum and 40-zero non-cancellation** (`explicit-zero-sum.md`).
   Multiplicity-safe contour/residue formula with convergent log-periodic `m`-sum and
   remainder improved to `O_{w,ε}(X^{-1/3+ε})`; triangular weight omitted pole `s=0`
   contributes `Z_Δ(0)=-3/8`, improving first-20-zero correlation `0.897→0.979` and RMS
   `0.0393→0.0080` on `10^6≤X≤10^{11}`. Direct `A(ρ_j/4)` extended to 40 zeros, all
   nonzero, min `0.23849` at `j=13`. For `C_c^∞` bump through `10^{11}`, first
   5/10/20/40 zeros explain `83.5/90.9/93.2/97.8%` variance (triangular
   `95.6/97.1/97.8/98.6%`). Statistics: mean `2.82`, median `2.64`, CV `0.57`;
   Rayleigh/gamma/lognormal fits acceptable, exponential rejected; |A|–|ζ'| correlation
   gone over 40 zeros. Single nonzero `A(ρ/4)` forbids `O(X^{1/8-δ})` for any δ>0 (under
   verified RH), giving non-power-saving `Ω(X^{1/8-ε})`.
5. **D=6 MZV relation and colored double-zeta module** (`multiple-5.md`). D=6 relation
   space dim 6 and 22-term parity certificate reproduced (residual `5.53e-72`); parity
   basis corrected to **31** symbols (30 E sums + O), not 25. Colored level-2 double-shuffle
   rank on these symbols is 15; adding two level-2 cusp relations gives 17; `c` remains
   outside. Hirose period-polynomial relations add no convergent constraints. Numerical
   31 parity values rank 7 (basis: 3 single-zeta products + 5 alternating U(odd,odd)
   sums); adding `log(2)ζ(11)` raises rank to 8. Formal ranks for `D=6,8,10,12` computed;
   colored DS rank `3D−3`, `W` rank mod DS `3D−9`. At `D=8`, LLL finds one extra relation
   beyond DS (actual rank 14, coeffs ≤3892). Added exact G2 D=21 s=4 values for all six
   length-class tuples, plus scaling check.
6. **Exact special values and finite companion** (`wildcard-links.md`):
   `L(1/2,9.4.a.a)=Γ(1/3)^9/(96π^4)`, `L(1/2,32.2.a.a)=Γ(1/4)^2/(8√(2π))` (70 digits);
   negative primitive theta values:
   `Z_{A_2}^prim(-2)=2π²ζ(3)/(9ζ(5))`,
   `Z_{D_4}^prim(-2)=7π²ζ(3)/(30ζ(5))`,
   `Z_{E_6}^prim(-2)=π²ζ(3)/ζ(5)−9`,
   `Z_{E_8}^prim(-2)=10π²ζ(3)/(63ζ(5))`, `Z_{E_8}^prim(-3)=1`;
   exact genus class-group values at `s=1` for `D=-15,-20`; exact `42×42` rational
   companion matrix for genus-2 `C2×C2` untwisted denominator (spectrum 32 scaled
   Frobenius roots on `|x|=3^{-1/8}` plus 10 universal roots). Honest negatives: no Bessel
   inequality from weighted Plancherel, no finite number-field companion, no new
   complexity reduction.
7. **Lean extension II** (`lean-extension-2.md`): under `~/newmath/lean/rational-scale/`;
   `GroupRingGeneral.lean` arbitrary finite abelian convolution + character Fourier
   inversion; `NumberFieldClassGroup.lean` Dirichlet coefficient convolution, power
   scaling, class twist, ideal-pair inversion; `ClassGroupApplications.lean` ray/function
   wrappers; `FunctionField.lean` symbolic `P_C=1−aX^4+bX^8` reconstruction for arbitrary
   `q,a,b`. `lake build` exit 0 (8035 jobs); 95 axiom-checked theorems standard axioms
   only; no `sorry`.
8. **Papers updated** (`paper-update-status.md`): `classgroup-inverse-paper.md` 478 lines,
   `cusp-primitive-waves-paper.md` 280, `rational-scale-principle-paper.md` 857;
   `paper/README.md` new; `round17-addendum.md` 172.

## 1. Detailed results / formulas

### Mean-square II (`meansquare-2.md`)

- Proof input: Zhai Lemma 3.2 `∫_1^T|F|²≪T^{5/4}log^4T`; beta=5/4 in slicing/Plancherel;
  unconditional `T^{3/2}log^4T`; numerical `∫_U^{2U}|F|²/U^{5/4}≈0.12`.
- Perron unweighted exponent `2/5` (old bound gave `565/1384≈0.408`; even λ=1+ε gives
  `1/4+ε`); all worse than Zhai `127/616≈0.2062`.
- OD-T: explicit kernel; true absolute bound ~15–17× diagonal at T=100–400; cluster
  diagnostic ~1.47–1.56; conditional CL-T gives `T^{1+ε}`.
- Benchmarks: E8 all/primitive; holomorphic cusp forms exact `(3/2)C_f T²`; signed
  `ζ(2s)/ζ(s)` mean square `T^{1/2+o(1)}`; resonant `ζ(2s)^2` mean square
  `~(1/(2π²))T log^4T`.

### Number-field rational-scale (`numberfield-scale.md`, wildcard)

- Exact transforms as above; coefficient-checked through norm 4096; `P_0(3)` direct check
  `1e-8`.
- Main poles at 1,1/3; scaled poles at ρ/4; special values at 0,1/4,1/3,1.
- 28 zeros across six fields all nonzero residues.
- Hilbert class field/Artin/weight-one dihedral interpretation.

### Explicit zero-sum (`explicit-zero-sum.md`)

- Multiplicity-safe canonical derivative residues; log-periodic m-sum; convergence of zero
  sum; remainder `O_{w,ε}(X^{-1/3+ε})`.
- Triangular weight pole at s=0 `Z_Δ(0)=-3/8`; improves reconstruction; triangular formula
  not a `C_c^∞` theorem without extra growth justification.
- 40 nonzero `A(ρ_j/4)` values; variance explained; statistics; nonzero single zero
  forbids `O(X^{1/8-δ})` under verified RH; no quantitative `Ω(X^{1/8})` without extra
  control.

### Maass signal (`maass-signal.md`)

- Positive expansion atom list up to `Y=10^6`; partial sum at s=5 matches to `2.6e-16`.
- First two Maass frequencies detected with amplitude/phase match; `d=2` exact scaling;
  null tests; no Riemann-zero baseline signal; ten-pole `R²=0.822`.
- Gap statistics vs Riemann zeros; parity structure; Mayer eigenvalues confirmed.

### Multiple-V (`multiple-5.md`)

- D=6 details above; colored DS rank, cusp relations, period polynomial; numerical rank 7.
- Formal ranks; D=8 extra relation; G2 D=21 s=4 exact values.

### Lean II (`lean-extension-2.md`)

- Modules and theorem counts; build 8035 jobs; 95 axiom checks standard.

## 2. Corrections to earlier rounds

- **Round-17 mean-square:** improved from `419/273` to `3/2 + 4 log`; no unweighted gain.
- **Round-16 explicit zero-sum:** triangular weight pole at `s=0` (`Z_Δ(0)=-3/8`) was
  omitted; including it improves reconstruction; remainder improved from
  `O_w(X^{-1/6})` to `O_{w,ε}(X^{-1/3+ε})`.
- **Round-17 multiple parity basis:** corrected from 25 to 31 symbols (30 E + O).
  D=6 relation space `c` still outside DS+period polynomial (+cusp).
- **Cusp benchmark:** already corrected in Round 17; papers now reflect `T^{2+o(1)}`.
- **Papers:** updated to include late Round-17; Round-18 results captured in
  `paper/round18-addendum.md` (see below).

## 3. Next steps (Round 19)

1. **Finish `T^{1+ε}` mean-square / OD-T:** prove cluster hypothesis (CL-T) or a new
   signed additive-energy bound; even conditional self-contained theorem would be major.
   Use new `T^{3/2}log^4T` as baseline.
2. **Prove the extra D=8 and D=6 level-2 MZV relations:** find modular/period-polynomial
   identities; identify exact formal MZV space; maybe derive using Eisenstein series.
3. **Make explicit zero-sum fully rigorous for a genuine test class:** complete
   `C_c^∞` theorem with residue convergence and all poles; formalize or state exact
   hypotheses; compare reconstruction beyond 40 zeros.
4. **Maass signal to theorem:** prove smoothed asymptotic with Maass terms and predict
   `r_j` frequencies; extend to more eigenvalues, higher d; study parity gap statistics
   and trace formula.
5. **Number-field rational-scale theorem:** unweighted version under GRH/ERH plus
   mean-square/vertical growth; compute residues/values for more fields; formalize
   ideal-pair algebra and Hilbert class field link.
6. **Special values / companion / theta negatives:** search for general formulas behind
   CM central values and negative primitive theta values; investigate finite companion
   matrices for higher genus.
7. **Update papers/README with Round-18 results** (`paper/round18-addendum.md`), proofread,
   and keep Lean project under `~/newmath/lean/`; never modify `~/lean`.
