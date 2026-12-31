# Round 18 wildcard — number-field rational-scale zeros, CM special values, finite companion spectra

**Date:** 2026-12-30. **Files:** script `experiments/pythagorean_zeta_round18_wild.py`, output `experiments/output_round18_wild.txt` (~55 s), this report. All files under `~/newmath`; `~/lean` was not modified (`git status` clean).

**Read first:** `round17/SUMMARY.md`, `round16/SUMMARY.md`, `round15/SUMMARY.md`, `paper/rational-scale-principle-paper.md`, `paper/classgroup-inverse-paper.md`, `paper/cusp-primitive-waves-paper.md`, `round17/numberfield-classfield.md`, `round17/maass-2.md`, `round17/quantum-crypto-boundary.md`.

## 0. Verdict box

1. **[THEOREM, new bridge] Twisted number-field rational-scale principle.** Let \(K\) be a number field, \(h=|\mathrm{Cl}(K)|\), \(\chi\in\widehat{\mathrm{Cl}(K)}\), and set \(P_k(s)=\sum_{[M]=[N]=k,(M,N)=1}N(M)^{-3s}N(N)^{-s}\), \(\widehat P(\chi;s)=\sum_k\chi(k)P_k(s)\), \(\widehat Q(\chi;s)=\sum_k\chi(k)\zeta_k(3s)\zeta_k(s)\). Then
   \[
   \widehat Q(\chi;s)=\frac1h\sum_{\psi}L_K(3s,\psi)L_K(s,\chi\psi^{-1}),\qquad
   \widehat P(\chi;s)=\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)}. \tag{0.1}
   \]
   Every zero \(\rho_\chi\) of \(L_K(\cdot,\chi)\) becomes a pole of \(\widehat P(\chi;s)\) at \(s=\rho_\chi/4\), residue \(\widehat Q(\chi;\rho_\chi/4)/(4L_K'(\rho_\chi,\chi))\). Under kernel-checked ERH (family 384) all lie on \(\operatorname{Re}s=1/8\); the smoothed twisted primitive count has main terms from \(s=1,1/3\) and error \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\). Thus zeros of **class-group L-functions themselves**, not only zeros of \(\zeta\), create rational-scale \(X^{1/8}\) waves. Coefficientwise checks for \(D=-15,-20,-23,-47\) have error \(<8\cdot10^{-15}\); residues and pole limits are verified numerically at first zeros for \(D=-15,-23\).

2. **[NEW CROSS-LINK] Class-group zeros = cusp-form zeros.** For \(D=-23\), \(L_K(s,\chi)\) is the weight-one dihedral CM newform of level 23; its first zeros \(5.11568,7.15926,8.88140,\ldots\) produce nonzero poles of primitive ideal-pair counts at \(\rho/4\) (`|Res|` \(0.080\)–\(0.376\)). This is reciprocal to the Round-16 quotient \(L(s,f)/\zeta(ds)\), where zeros of \(\zeta\) create poles. Untwisted \(P_0(s)=\frac1h\sum_\chi\widehat P(\chi;s)\) consequently has polar divisor containing the union (with multiplicities/cancellation caveats) of the zeros of all class-group L-functions—an analytic-level version of Round-16 Conjecture C and the number-field analogue of the function-field Frobenius-pole multiset.

3. **[EXACT VALUES] CM cusp central values (70-digit confirmation).** In normalized convention \(L(s,f)=\sum a_n n^{-(s+(k-1)/2)}\),
   \[
   L\bigl(\tfrac12,9.4.a.a=\eta(3z)^8\bigr)=\frac{\Gamma(1/3)^9}{96\pi^4},\qquad
   L\bigl(\tfrac12,32.2.a.a=\eta(4z)^2\eta(8z)^2\bigr)=\frac{\Gamma(1/4)^2}{8\sqrt{2\pi}}. \tag{0.2}
   \]
   In arithmetic normalization these are \(L(2,9.4.a.a)\) and \(L(1,32.2.a.a)\); residuals \(4.5\cdot10^{-71}\) and \(0.0\).
   **Negative primitive theta values [PROVED from the functional equation]:**
   \[
   Z_{A_2}^{\rm prim}(-2)=\frac{2\pi^2\zeta(3)}{9\zeta(5)},\quad
   Z_{D_4}^{\rm prim}(-2)=\frac{7\pi^2\zeta(3)}{30\zeta(5)},\quad
   Z_{E_6}^{\rm prim}(-2)=\frac{\pi^2\zeta(3)}{\zeta(5)}-9,\quad
   Z_{E_8}^{\rm prim}(-2)=\frac{10\pi^2\zeta(3)}{63\zeta(5)}, \tag{0.3}
   \]
   \[
   Z_{D_4}^{\rm prim}(-1)=3,\quad
   Z_{D_4}^{\rm prim}(-3)=\frac{\pi^2\zeta(5)}{5\zeta(7)},\quad
   Z_{E_8}^{\rm prim}(-1)=\frac{30\zeta(5)}{\pi^2\zeta(3)},\quad
   Z_{E_8}^{\rm prim}(-3)=1.
   \]
   **Exact genus class-group values:** \(L_K(1,\chi)=2\pi\log\phi/(3\sqrt{15})\) for \(D=-15\); \(L_K(1,\chi)=\pi\log\phi/(2\sqrt5)\) for \(D=-20\).

4. **[EXACT LINEAR ALGEBRA] Finite companion invariant (function fields).** The genus-2 \(C_2\times C_2\) untwisted denominator (Round 16) has degree 42; its companion matrix is \(42\times42\) rational with exact characteristic polynomial equal to the denominator. Spectrum: 32 roots on \(|x|=3^{-1/8}\) (scaled Frobenius eigenvalues: 16 from \(P_C(x^4)\), 16 from \(L_C(x^4,\chi)\)) and 10 universal roots on \(|x|=1,3^{-1/2},3^{-1/3}\). This is an exact finite-dimensional invariant of the rational generating function, **not** a quantum Hamiltonian; number fields have no finite analogue (infinite zeros of Hecke L-functions).

5. **[HONEST NEGATIVES]** No new Hilbert-space/Bessel inequality for \(A(\rho/4)/\zeta'(\rho)\) follows from weighted Plancherel (line \(\operatorname{Re}s=1/4\) vs residues at \(\operatorname{Re}=1/8\); no sampling theorem for zeta zeros). No new complexity reduction beyond the existing oracle equivalence; no finite model matches the number-field spectrum.

## 1. Number-field twisted rational-scale principle

### 1.1 Exact identities [PROVED]

Let \(K\) be a number field, \(h=h_K\), \(\mathrm{Cl}=\mathrm{Cl}(K)\). Put \(\zeta_k(s)=\sum_{[I]=k}N(I)^{-s}\), \(L_K(s,\chi)=\sum_{I\ne0}\chi(I)N(I)^{-s}=\sum_k\chi(k)\zeta_k(s)\), \(Q_k(s)=\sum_{[M]=[N]=k}N(M)^{-3s}N(N)^{-s}=\zeta_k(3s)\zeta_k(s)\), and \(P_k(s)=\sum_{[M]=[N]=k,(M,N)=1}N(M)^{-3s}N(N)^{-s}\). Round-17 Theorem 1 gives the gcd decomposition
\[
Q_k(s)=\sum_{l\in\mathrm{Cl}}\zeta_l(4s)\,P_{k-l}(s).
\tag{1.1}
\]
Taking \(\widehat f(\chi)=\sum_k\chi(k)f_k\) gives \(\widehat Q(\chi;s)=L_K(4s,\chi)\widehat P(\chi;s)\). Inserting \(\zeta_k(t)=\frac1h\sum_\psi\overline{\psi(k)}L_K(t,\psi)\) into \(\widehat Q(\chi;s)=\sum_k\chi(k)\zeta_k(3s)\zeta_k(s)\) and using orthogonality yields
\[
\boxed{\ \widehat Q(\chi;s)=\frac1h\sum_{\psi\in\widehat{\mathrm{Cl}}}
L_K(3s,\psi)\,L_K(s,\chi\psi^{-1}),\qquad
\widehat P(\chi;s)=\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)}.\ } \tag{1.2}
\]
For \(\chi\ne1\), the possible poles of \(\widehat P(\chi;s)\) are:
- \(s=1\), residue \(\dfrac{\rho_K}{h}\dfrac{L_K(3,\chi)}{L_K(4,\chi)}\);
- \(s=1/3\), residue \(\dfrac{\rho_K}{3h}\dfrac{L_K(1/3,\chi)}{L_K(4/3,\chi)}\);
- \(s=\rho_\chi/4\) for each zero \(\rho_\chi\) of \(L_K(\cdot,\chi)\), with simple-zero residue
  \[
  \operatorname*{Res}_{s=\rho_\chi/4}\widehat P(\chi;s)
  =\frac{\widehat Q(\chi;\rho_\chi/4)}{4\,L_K'(\rho_\chi,\chi)};
  \tag{1.3}
  \]
- trivial zeros give further negative scaled poles; for \(\chi=1\), \(L_K(4s,1)=\zeta_K(4s)\) has a zero at \(s=1/4\) (from the pole of \(\zeta_K\) at \(1\)), and zeros of \(\zeta_K\) give poles at \(\rho/4\).

Here \(\rho_K=\operatorname{Res}_{s=1}\zeta_K(s)\); for imaginary quadratic \(D<-4\), \(w=2\) and \(\rho_K=\pi h/\sqrt{|D|}\). Denominators \(L_K(4,\chi),L_K(4/3,\chi)\) are nonzero because \(\operatorname{Re}>1\) is the zero-free Euler-product half-plane. The untwisted principal primitive series is \(P_0(s)=\frac1h\sum_\chi\widehat P(\chi;s)\); its polar divisor contains the union (with character multiplicities, modulo cancellation) of the scaled zeros \(\rho_\chi/4\) of **all** \(L_K(\cdot,\chi)\). This is the analytic number-field analogue of the function-field observation that untwisted \(P_0(x)\) exposes the multiset of Frobenius eigenvalues behind all class characters.

### 1.2 ERH and smoothed theorem [THEOREM using 384 + standard GL1 growth]

Family 384 proves ERH for Dedekind zeta and Hecke/Artin L-functions; hence every nontrivial zero \(\rho_\chi=\frac12+i\gamma_\chi\) lies on \(\operatorname{Re}s=1/2\), and all poles (1.3) lie on \(\operatorname{Re}s=1/8\). Let \(p_n(\chi)\) be the coefficients of \(\widehat P(\chi;s)\). For \(w\in C_c^\infty(0,\infty)\) with Mellin transform \(\widetilde w\), Mellin inversion and a contour shift to \(\operatorname{Re}s=1/8+\varepsilon\) give
\[
\sum_{n\ge1}p_n(\chi)\,w(n/X)
=\operatorname*{Res}_{s=1}\bigl(\widehat P(\chi;s)\widetilde w(s)X^s\bigr)
+\operatorname*{Res}_{s=1/3}\bigl(\widehat P(\chi;s)\widetilde w(s)X^s\bigr)
+O_{w,\varepsilon}(X^{1/8+\varepsilon}). \tag{1.4}
\]
This uses ERH for zero location plus standard convexity polynomial growth of \(L_K\) and \(1/L_K\) on zero-free vertical lines \(\operatorname{Re}s\ge1/2+\delta\) (Borel–Carathéodory/Hadamard). Unweighted \(O(X^{1/8+\varepsilon})\) needs a subpolynomial hypothesis on \(\operatorname{Re}s=1/8\); only the smoothed theorem is claimed. Shifting below \(1/8\) gives the formal/conditional zero-sum wave
\[
\sum_{n\ge1}p_n(\chi)w(n/X)=\text{main terms}
+\sum_{\rho_\chi}\frac{\widehat Q(\chi;\rho_\chi/4)}
{4L_K'(\rho_\chi,\chi)}\widetilde w(\rho_\chi/4)X^{\rho_\chi/4}+\cdots,
\tag{1.5}
\]
with frequencies \(\gamma_\chi/4\) on the \(X^{1/8}\) scale.

## 2. Numerical verification

### 2.1 Exact coefficient checks

For \(D=-15,-20,-23\) we enumerated all ideals of norm \(\le1024\) (\(D=-47\): \(\le512\)), built partial zeta series and characters, matched PARI `lfuncreate([bnr,cs[i]])` L-data via the first 30 Dirichlet coefficients (max error \(2.4\cdot10^{-15}\)), and verified:
- \(\widehat Q(\chi;s)=\frac1h\sum_\psi L_K(3s,\psi)L_K(s,\chi\psi^{-1})\) coefficientwise through the cutoff (max residual \(7.4\cdot10^{-15}\) for \(D=-23\), \(\le3.6\cdot10^{-15}\) otherwise);
- \(L_K(4s,\chi)\widehat P(\chi;s)=\widehat Q(\chi;s)\) (max residual \(\le4.5\cdot10^{-16}\)).

The gcd convolution \(Q_k=\sum_l\zeta_l(4s)P_{k-l}\) was proved/verified in Round 17; the new checks are the L-function product formula (1.2) and scaled-zero residues (1.3).

### 2.2 Residues at scaled class-group L-zeros (numerical, 80-digit PARI)

For \(D=-15\) (\(h=2\), \(\mathrm{Cl}=C_2\)), the nontrivial genus character has \(L_K(s,\chi)=L(s,\chi_{-3})L(s,\chi_5)\). Its first zeros are \(\gamma=6.648453,8.039737,9.831444,11.249206,11.958846\):
\[
\begin{array}{c|ccccc}
\gamma & 6.648453 & 8.039737 & 9.831444 & 11.249206 & 11.958846\\ \hline
|\widehat Q(\chi;\rho/4)| & 2.351558 & 1.538149 & 0.728390 & 8.456095 & 11.33985\\
|\operatorname{Res}\widehat P(\chi;s)| & 0.247617 & 0.203062 & 0.087965 & 1.217717 & 0.989428
\end{array}
\]
For \(D=-23\) (\(h=3\), \(\mathrm{Cl}=C_3\)), \(L_K(s,\chi)\) is the weight-one level-23 dihedral CM newform. Its first zeros are \(\gamma=5.115683,7.159262,8.881397,10.282027,11.430036\):
\[
\begin{array}{c|ccccc}
\gamma & 5.115683 & 7.159262 & 8.881397 & 10.282027 & 11.430036\\ \hline
|\widehat Q(\chi;\rho/4)| & 1.059484 & 1.034829 & 1.230965 & 4.045012 & 1.608502\\
|\operatorname{Res}\widehat P(\chi;s)| & 0.083172 & 0.080448 & 0.105673 & 0.375770 & 0.111880
\end{array}
\]
No residue vanishes in the tested finite range. Pole-limit check at the first zero: \(|\delta\widehat P(\rho_1/4+\delta)-R|\) equals \(6.651\cdot10^{-3},6.667\cdot10^{-4},6.668\cdot10^{-5}\) for \(\delta=10^{-2},10^{-3},10^{-4}\) at \(D=-15\), and \(1.340\cdot10^{-3},1.336\cdot10^{-4},1.335\cdot10^{-5}\) at \(D=-23\); linear dependence on \(\delta\) confirms a simple pole with residue (1.3). Trivial-character residues at zeros of \(\zeta_K\) are also nonzero: for \(D=-15\), at \(\gamma=3.057018,5.343192,7.267631\), \(|\operatorname{Res}\widehat P(1)|=0.130445,0.127696,0.144184\); for \(D=-23\), at \(\gamma=2.871340,4.215190,6.731189\), values \(0.189504,0.211198,0.078106\).

### 2.3 Main residues and exact \(L(1)\)

The value \(\rho_K=\pi h/\sqrt{|D|}\) was checked against `lfun` to relative stability \(5\cdot10^{-11}\). Residues at \(s=1\) and \(s=1/3\):
\[
\begin{array}{c|cc|cc}
 & \multicolumn{2}{c|}{\operatorname{Res}_{s=1}\widehat P(\chi;s)}
 & \multicolumn{2}{c}{\operatorname{Res}_{s=1/3}\widehat P(\chi;s)}\\ \hline
D=-15,\ \chi=1 & 0.962124 && -0.093964 &\\
D=-15,\ \chi\ne1 & 0.701669 && 0.050781 &\\
D=-20,\ \chi=1 & 0.801133 && -0.088628 &\\
D=-20,\ \chi\ne1 & 0.633091 && 0.050072 &\\
D=-23,\ \chi=1 & 0.792007 && -0.090616 &\\
D=-23,\ \chi\ne1 & 0.596945 && 0.049620 &\\
D=-47,\ \chi=1 & 0.556457 && -0.082784 &\\
D=-47,\ \chi\ne1 & 0.453679,0.420129 && 0.047666,0.046246 &
\end{array}
\]
Exact genus values at \(s=1\) match PARI to all printed digits:
\[
D=-15:\ L_K(1,\chi)=\frac{2\pi\log\phi}{3\sqrt{15}}=0.26022515449\ldots,\qquad
D=-20:\ L_K(1,\chi)=\frac{\pi\log\phi}{2\sqrt5}=0.33804239174\ldots
\]
Proof: biquadratic genus factorization \(L_K(s,\chi)=L(s,\chi_{-3})L(s,\chi_5)\) for \(D=-15\), resp. \(L(s,\chi_{-4})L(s,\chi_5)\) for \(D=-20\), with \(L(1,\chi_{-3})=\pi/(3\sqrt3)\), \(L(1,\chi_{-4})=\pi/4\), \(L(1,\chi_5)=2\log\phi/\sqrt5\).

## 3. Exact special values

### 3.1 CM cusp central values (exact candidates, 70-digit confirmation)

PARI `lfunetaquo` gives arithmetic
\[
L(2,\eta(3z)^8)=0.7599657499933076359136227474\ldots
=\frac{\Gamma(1/3)^9}{96\pi^4}\quad(\text{diff }4.5\cdot10^{-71}),
\]
\[
L(1,\eta(4z)^2\eta(8z)^2)=0.6555143885730299526162098975\ldots
=\frac{\Gamma(1/4)^2}{8\sqrt{2\pi}}\quad(\text{diff }0.0).
\]
In cusp-paper normalization (central point \(s=1/2\)) these are (0.2). They are consistent with Hecke's CM newform formula and the Chowla–Selberg period; algebraic factors are verified to 70 digits, but the CM period derivation is not independently re-proved here.

### 3.2 Negative theta values [PROVED] and Delta sanity check

With \(Z_L^{\rm prim}(s)=Z_L(s)/\zeta(2s)\) and \(\zeta'(-2n)=\frac{(-1)^n(2n)!\zeta(2n+1)}{2(2\pi)^{2n}}\), limits at simultaneous numerator/denominator zeros give (0.3). For example \(Z_{E_8}^{\rm prim}(-1)=-10\zeta'(-4)/\zeta'(-2)=30\zeta(5)/(\pi^2\zeta(3))\), and \(Z_{E_8}^{\rm prim}(-3)=\lim_{s\to-3}240\zeta(s)\zeta(s-3)/\zeta(2s)=240\zeta(-3)\cdot\frac12=1\). Sympy exact limits and numerical derivative-form checks agree to \(4\cdot10^{-71}\). The \(A_2,E_6\) values at \(-1,-3\) involve Hurwitz-zeta derivatives at negative integers and are not elementary in the same way.

For \(\Delta=\eta^{24}\), completed arithmetic values \(\Lambda(n)=(n-1)!L(n,\Delta)/(2\pi)^n\) satisfy \(\Lambda(5)=\Lambda(7)\) (functional equation, residual \(2\cdot10^{-74}\)) and \(\Lambda(4)=\Lambda(8)=\frac54\Lambda(6)\) (PSLQ to 70 digits)—a normalization/Manin-period sanity check, not a new period theorem.

## 4. Finite-dimensional invariant and boundaries

### 4.1 Companion matrix of the genus-2 untwisted denominator [PROVED finite linear algebra]

The Round-16 genus-2 \(C_2\times C_2\) denominator \(D(x)\) has factors
\[
(x+1)(x^2+1)(3x^2-1)(3x^2+1)(3x^3-1)
(3x^8-x^4+1)(3x^8+x^4+1)(9x^{16}-3x^{12}-2x^8-x^4+1),
\]
total degree 42. The companion matrix of its monic normalization is \(42\times42\) rational with exact characteristic polynomial equal to the denominator (symbolically verified). Root counts by modulus: 3 on \(|x|=1\), 4 on \(|x|=3^{-1/2}\), 3 on \(|x|=3^{-1/3}\), and 32 on \(|x|=3^{-1/8}\) (16 from the two \(L_C(x^4,\chi)\) factors plus 16 from \(P_C(x^4)\), i.e. scaled Frobenius eigenvalues \(\beta^{-1/4}\) with \(|\beta|=\sqrt3\)). Numerical modulus deviations are \(\le1.2\cdot10^{-15}\). This is an exact finite invariant of the rational generating function \(P_0(x)\), not a quantum Hamiltonian; it does not contradict Round 17's no-finite-model theorem for non-rational infinite spectra.

### 4.2 Bessel/Omega attempt and complexity boundary [NEGATIVE / CONDITIONAL]

The weighted Plancherel identity controls \(A(1/4+it)\) on \(\operatorname{Re}s=1/4\), while residues (1.3) and the \(B_2\) zero-sum live on \(\operatorname{Re}s=1/8\). No Paley–Wiener/sampling theorem for \(\zeta\)-zeros in weighted \(L^2(\operatorname{Re}=1/4)\) is available, so no Bessel inequality for \(\sum|A(\rho/4)/\zeta'(\rho)|^2\) follows; the same obstruction applies to \(\sum|\widehat Q(\chi;\rho/4)/L_K'(\rho,\chi)|^2\). Conditional statement: the numerically observed non-cancellation at the first scaled zero (e.g. \(D=-15\), residue \(\ne0\)) plus converse polarity implies the error is not \(O(X^{1/8-\delta})\) for any \(\delta>0\); global non-cancellation remains open. In number fields the Hecke-L zero divisor is infinite, so no finite companion matrix exists; the oracle equivalence between class-indexed primitive pair data and class-group L-functions remains an easy-direction identity requiring the class group, with no new factoring, discrete-log, or class-group algorithm beyond Round 17's honest boundary.

## 5. Status ledger and reproduce

- **Proved:** exact identities (1.1)–(1.3); smoothed twisted theorem (1.4) modulo standard GL1 growth and kernel-checked ERH-384; negative theta values (0.3); exact genus \(L(1)\) values; finite companion characteristic-polynomial identity and radius census.
- **Exact candidates / high-precision numerical:** CM central values (0.2) to 70 digits; Delta PSLQ relations to 70 digits.
- **Finite numerical observations:** nonzero residues at first 5 zeros for \(D=-15,-23\); trivial-character residues; pole-limit linear scaling.
- **Conditional / open:** global non-cancellation, unweighted \(X^{1/8+\varepsilon}\) bound, Bessel/mean-square inequality for residues, proof of CM period factors.

```bash
cd ~/newmath/experiments
python3 pythagorean_zeta_round18_wild.py > output_round18_wild.txt
```
