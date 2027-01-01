# Round-18 addendum to the rational-scale / class-group / cusp papers

**Date:** 2026-12-30. This note records Round-18 results obtained after the Round-18
paper integration; see `round18/SUMMARY.md` for complete reports and scripts. All files
under `~/newmath`; `~/lean` untouched.

## 1. Mean-square at \(\sigma=1/4\): improved unconditional bound

From `round18/meansquare-2.md`:

- **Proved unconditional bound**
  \[
  \int_T^{2T}|A(1/4+it)|^2\,dt \ll T^{3/2}\log^4 T,
  \]
  using Zhai (2002) Lemma 3.2: \(\int_1^T|F(u)|^2du\ll T^{5/4}\log^4T\) (\(\beta=5/4\)
  in the Round-17 slicing/Plancherel theorem). This improves the Round-17
  \(T^{419/273+\varepsilon}\) rate. Numerically \(\int_U^{2U}|F|^2/U^{5/4}\approx0.12\)
  through \(6\times10^7\), confirming the sharp scale.
- The Perron unweighted exponent from this bound is only \(2/5\), still much worse than
  Zhai's \(127/616\); no unweighted improvement follows.
- OD-T signed off-diagonal attacked with explicit kernel constants; the true absolute
  kernel bound is \(\sim15\)–\(17\times\) diagonal at \(T=100\)–\(400\); cluster diagnostic
  \(\sum B_j^2/\sum M_j\approx1.47\)–\(1.56\); conditional cluster hypothesis (CL-T)
  yields \(T^{1+\varepsilon}\) on the sharp term-(0,0).
- New provable resonant benchmark \(Z_{\rm res}(s)=\zeta(2s)^2\) has
  \(\int_T^{2T}|Z_{\rm res}|^2dt\sim \frac1{2\pi^2}T\log^4T=T^{1+o(1)}\), showing the
  structural role of frequency coincidence. Holomorphic cusp forms have exact
  \(\frac32 C_f T^2\); signed \(\zeta(2s)/\zeta(s)\) has \(T^{1/2+o(1)}\).

## 2. Number-field rational-scale theorem and Hecke scaled zeros

From `round18/numberfield-scale.md` and `round18/wildcard-links.md`: with class
characters \(\chi\),
\[
\widehat Q(\chi;s)=\frac1h\sum_\psi L_K(3s,\psi)L_K(s,\chi\psi^{-1}),\qquad
\widehat P(\chi;s)=\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)},
\]
\[
P_0(s)=\frac1{h^2}\sum_{\chi,\psi}
\frac{L_K(3s,\psi)L_K(s,\chi\psi^{-1})}{L_K(4s,\chi)}.
\]
Verified through norm \(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\) (max error
\(1.13\times10^{-14}\)), and directly at \(P_0(3)\) to \(10^{-8}\). Main poles at
\(s=1,1/3\); scaled poles at \(s=\rho/4\) of class-group/Hecke \(L\)-functions, all on
\(\operatorname{Re}s=1/8\) under kernel-checked family-384 ERH; residue
\(\widehat Q(\chi;\rho_\chi/4)/(4L_K'(\rho_\chi,\chi))\). Smoothed Perron theorem gives
\(O(X^{1/8+\varepsilon})\) under vertical growth; unweighted conditional on \((L^*)\).
Special value \(P_0(0)=-1/w_K\) for imaginary quadratic and a simple zero at 0 for real
quadratic. For \(D=-23\), \(L_K(s,\chi)\) is the weight-one level-23 dihedral newform; its
zeros produce nonzero primitive-pair poles. Tested 28 first/second zeros across six
fields: all \(\widehat Q(\chi;\rho/4)\) and full residues nonzero. Hilbert class
field/Artin/weight-one dihedral interpretation included.

## 3. Explicit zero-sum and 40 direct zero values

From `round18/explicit-zero-sum.md`:

- Multiplicity-safe contour/residue formula with convergent log-periodic \(m\)-sum and
  symmetric zero-sum convergence; remainder improved to \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\).
- For triangular weight \(w_1\), the pole of \(\widetilde w_1\) at \(s=0\) contributes
  \(Z_\Delta(0)=-3/8\), omitted in Round 16; including it improves first-20-zero correlation
  from \(0.897\) to \(0.979\) and reduces RMS from \(0.0393\) to \(0.0080\) on
  \(10^6\le X\le10^{11}\).
- Direct \(A(\rho_j/4)\) extended to 40 zeros; all nonzero, minimum \(0.23849\) at \(j=13\).
  For a \(C_c^\infty\) bump through \(10^{11}\), first 5/10/20/40 zeros explain
  83.5/90.9/93.2/97.8% of normalized residual variance (triangular:
  95.6/97.1/97.8/98.6%).
- First 40 zeros: mean \(|A|=2.82\), median \(2.64\), CV \(0.57\); Rayleigh/gamma/
  lognormal fits acceptable, exponential rejected; \(|A|\)–\(|\zeta'|\) correlation gone.
- A single nonzero \(A(\rho/4)\) under verified RH forbids any error
  \(O(X^{1/8-\delta})\) (\(\delta>0\)), giving non-power-saving \(\Omega(X^{1/8-\varepsilon})\);
  no quantitative \(\Omega(X^{1/8})\) without extra control.

## 4. Rescaled Maass frequencies detected

From `round18/maass-signal.md`:

- Positive generalized expansion/atom list built to \(Y=10^6\): 998 primitive norm groups,
  4,822 geodesic-multiset atoms, 16,256 generalized \(x=n^2N_M\) atoms; partial \(s=5\)
  sum matches Mayer \(Q_1(5)\) to \(2.6\times10^{-16}\).
- Smoothed residual \([S(Y)-R_1Y/2]/\sqrt Y\) shows Hann peak at `9.5313` vs
  \(r_1=9.5337\) (error `-0.0024`, amplitude `0.011932` vs predicted `0.011933`, phase
  difference `-0.0001` rad); second at `12.1400` vs \(12.1730\) (amplitude ratio `1.003`,
  phase `0.0004`). \(d=2\) confirms \(r_j/d\) scaling.
- Nulls: first-10 comb random frequency \(p=0.0096\), translation comb \(0.0218\),
  shuffle \(0.001\); individual \(r_1\) empirical \(p=0.00015\); Riemann baselines
  \(\gamma_j/2,\gamma_j\) no signal (\(p=0.646,0.855\)).
- Ten-pole Mellin reconstruction explains \(R^2=0.822\) of residual variance (\(d=2:0.817\)).
- 50 LMFDB level-1 Maass eigenvalues vs 50 Riemann zeros: Maass normalized-gap variance
  `0.455` (odd `0.203`, even `0.266`) vs Riemann `0.112`; cross-parity near-degeneracies;
  Mayer Newton checks confirmed \(r_{11},r_{20},r_{30}\) to \(10^{-7}\)–\(5\times10^{-7}\).

## 5. Multiple-Witten V: colored double-zeta relations

From `round18/multiple-5.md`:

- D=6 6-dimensional relation space and 22-term certificate reproduced (residual
  `5.53e-72`); parity basis corrected to 31 symbols (30 E sums + O), not 25.
- Colored level-2 double-shuffle rank on these symbols is 15; adding two level-2 cusp
  relations gives 17; the vector `c` remains outside both. Hirose period-polynomial
  relations (`W+_{10,2}`, dim 4) add no convergent constraints beyond colored DS + cusp.
- Numerically 31 parity values have rank 7 (24 kernel relations); basis: 3 single-zeta
  products + 5 alternating U(odd,odd) sums; adding \(\log(2)\zeta(11)\) raises rank to 8.
- Formal ranks for D=6,8,10,12: colored DS rank `3D-3`, W rank mod DS `3D-9`. At D=8,
  LLL finds one extra relation beyond DS (actual rank 14, max coefficient 3892). Added
  exact G2 D=21 s=4 values for all six length-class tuples with scaling check.

## 6. Exact special values, companion matrix, and Lean II

From `round18/wildcard-links.md`:

- CM central values: \(L(1/2,9.4.a.a)=\Gamma(1/3)^9/(96\pi^4)\),
  \(L(1/2,32.2.a.a)=\Gamma(1/4)^2/(8\sqrt{2\pi})\) (70 digits).
- Negative primitive theta values:
  \(Z_{A_2}^{\rm prim}(-2)=\frac{2\pi^2\zeta(3)}{9\zeta(5)}\),
  \(Z_{D_4}^{\rm prim}(-2)=\frac{7\pi^2\zeta(3)}{30\zeta(5)}\),
  \(Z_{E_6}^{\rm prim}(-2)=\frac{\pi^2\zeta(3)}{\zeta(5)}-9\),
  \(Z_{E_8}^{\rm prim}(-2)=\frac{10\pi^2\zeta(3)}{63\zeta(5)}\),
  \(Z_{E_8}^{\rm prim}(-3)=1\).
- Exact genus class-group values at \(s=1\) for \(D=-15,-20\); exact \(42\times42\)
  rational companion matrix for the genus-2 \(C_2\times C_2\) untwisted denominator
  (spectrum: 32 scaled Frobenius roots on \(|x|=3^{-1/8}\) plus 10 universal roots).
- Honest negatives: no Bessel inequality from weighted Plancherel (line mismatch
  \(\operatorname{Re}s=1/4\) vs residue line \(1/8\)); no finite number-field companion
  matrix; no new complexity reduction.

From `round18/lean-extension-2.md`: `~/newmath/lean/rational-scale/` now has
`GroupRingGeneral.lean` (arbitrary finite abelian group convolution/Fourier inversion),
`NumberFieldClassGroup.lean` (Dirichlet convolution, power scaling, class twist,
ideal-pair inversion), `ClassGroupApplications.lean` (ray/function wrappers), and symbolic
function-field reconstruction `P_C=1-aX^4+bX^8` for arbitrary `q,a,b`. Build exit 0
(8035 jobs), 95 axiom-checked theorems with standard axioms only, no `sorry`.

## 7. Corrections to earlier notes

- Round-17 mean-square \(T^{419/273+\varepsilon}\) is improved to \(T^{3/2}\log^4T\).
- Round-16 explicit zero-sum \(O_w(X^{-1/6})\) is non-optimal; use
  \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\) and include the triangular \(s=0\) pole
  contribution \(Z_\Delta(0)=-3/8\).
- Round-17 25-symbol parity basis is corrected to 31 symbols (30 E sums + O); the D=6
  relation space and `c` remain valid.
