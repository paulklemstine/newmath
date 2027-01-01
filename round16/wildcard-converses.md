# Round 16 wildcard — converse theorems, ERH consequences, exact zero-sum formulas, tested identities

**Date:** 2026-12-30. **Scope:** wildcard theory subagent. Files written under `~/newmath/`; `~/lean` untouched.
**Script/output:** `experiments/pythagorean_zeta_round16_wild.py` → `experiments/output_round16_wild.txt`.
**Read:** `round15/SUMMARY.md`, `round14/SUMMARY.md`, `round13/SUMMARY.md`, `round13/erh-384-check.md`,
`round11/scaled-zeros-theorem.md`, `round11/close-the-gap.md`, `round10/witten-contour-proof.md`,
`paper/quarter-scaled-zeros-paper.md`, and Round-15 theta/growth reports. Family 384 is treated as a kernel-checked
proof of RH/ERH/GRH.

## 0. Verdict box
1. **[THEOREM] Converse polarity.** Write \(P(X)=cX^{1/2}-c'X^{1/3}+R(X)\). If \(R(X)=O(X^\theta)\) for
\(0<\theta<1/2\), then \(Z_\Delta\) continues meromorphically to \(\Re s>\theta\) with only poles \(1/2,1/3\)
there, and for every zero \(\rho\) of \(\zeta\) with \(\Re\rho>4\theta\),
\[
\operatorname{ord}_{\rho/4}A\ge\operatorname{ord}_\rho\zeta,\qquad A=\xi_{B_2}. \tag{0.1}
\]
Thus an error bound below \(1/8\) forces cancellation \(A(\rho/4)=0\) at every simple zero; with non-cancellation
at all zeros it is equivalent to RH. Family 384 makes RH unconditional, so the only remaining alternative is
cancellation; numerical non-cancellation at the first zero forbids \(O(X^{1/8-\delta})\) for every \(\delta>0\),
making \(1/8\) sharp.
2. **[THEOREM, using 384] Lindelöf.** RH/GRH implies \(L(\sigma+it)\ll_{K,\varepsilon}|t|^\varepsilon\) on
\(\Re\sigma\ge1/2\) for \(\zeta\), Dirichlet \(L\), and Dedekind/Hecke \(L\). For theta-lattice primitive zetas
this gives growth on \(\Re s=1/4\): \(t^{1/2+\varepsilon}\) (A\(_2\)), \(t^{3/2+\varepsilon}\) (D\(_4\)),
\(t^{5/2+\varepsilon}\) (E\(_6\)), \(t^{3+\varepsilon}\) (E\(_7\)), \(t^{7/2+\varepsilon}\) (E\(_8\)); no
improvement for the non-Euler-product Witten zetas \(\xi_{A_2},\xi_{B_2},\xi_{G_2}\). No new sharp unweighted
rational-scale theorem follows: the growth is polynomial, not subpolynomial.
3. **[THEOREM] Exact residue/contour formula, multiplicity included.** For \(w\in C_c^\infty(0,\infty)\) and
\(X>0\), shifting the Mellin contour to \(c_1=-1/6\) gives an exact zero-sum formula whose sum is the symmetric
residue sum of \(g(z)/\zeta(z)\), \(g(z)=A(z/4)\tilde w(z/4)X^{z/4}/[4(1+2^{-z/2})]\), over zeros of \(\zeta\). It
needs neither simplicity nor non-cancellation; multiple zeros are handled by the residue of \(g/\zeta\). The sum
converges symmetrically with explicit remainder \(O_w(X^{-1/6})\); absolute convergence needs an extra \(1/\zeta'\)
bound. The residue coefficient is a meromorphic value at simple zeros and a residue functional at multiple zeros;
it defines a residue current/distribution, not a canonical analytic interpolation. No mean-square identity for
coefficients is presently provable.
4. **[NUMERICAL / NEGATIVE]** First 20 B\(_2\) residues satisfy \(|A(\rho/4)|\in[0.23849,5.78775]\),
\(|r_\rho|\in[0.03546,0.62253]\), \(r_\rho=A(\rho/4)/(4\zeta'(\rho)(1+2^{-\rho/2}))\); none vanish. Direct
enumeration of 16,507 seeds to \(10^9\) confirms the triangular residual at \(O(X^{1/8})\) scale. E\(_8\)/area
coefficient identities are negative; cusp forms cannot cancel the growth barrier (proved sketch below); Selberg
quotient reduces to shared \(\zeta(4s)\).

## 1. Converse theorem and sharpness of \(1/8\)
### 1.1 Partial summation lemma [PROVED]
With \(P(X)=\sum_{n\le X}a_n\) and \(Z_\Delta(s)=\sum a_n n^{-s}\), for \(\Re s>1/2\),
\[
Z_\Delta(s)=\int_{1^-}^\infty t^{-s}\,dP(t)=s\int_1^\infty
P(t)t^{-s-1}\,dt=\frac{cs}{s-1/2}-\frac{c's}{s-1/3}+s\int_1^\infty R(t)t^{-s-1}\,dt. \tag{1.1}
\]
If \(R(t)=O(t^\theta)\), \(\theta<1/2\), the last integral converges uniformly on compact sets in \(\Re s>\theta\);
hence continuation with at most poles \(1/2,1/3\). This uses neither RH nor positivity.

### 1.2 Pole–zero bookkeeping [PROVED]
If \(\rho\) is a nontrivial zero of \(\zeta\) of order \(m\ge1\), then at \(s_0=\rho/4\),
\[
\operatorname{ord}_{s_0}Z_\Delta=\operatorname{ord}_{s_0}A-m, \tag{1.2}
\]
because nontrivial zeros are nonreal, so \(A\) is holomorphic at \(s_0\) (poles of \(A\) are real), and
\(1+2^{-2s_0}\ne0\) since \(\Re s_0>0\). Hence:

**Theorem 1.1.** If \(P(X)=cX^{1/2}-c'X^{1/3}+O(X^\theta)\) with \(0<\theta<1/2\), then for every zero \(\rho\)
with \(\Re\rho>4\theta\),
\[
\operatorname{ord}_{\rho/4}A\ge\operatorname{ord}_\rho\zeta. \tag{1.3}
\]
For a simple zero with \(\beta=\Re\rho>4\theta\), one must have \(A(\rho/4)=0\).

**Consequences.** (i) A bound with \(\theta<1/8\) forces \(A(\rho/4)=0\) at every nontrivial zero (all have
\(\Re\rho>1/2>4\theta\)); since numerically \(\rho_1\) is simple and \(A(\rho_1/4)\ne0\), no \(O(X^{1/8-\delta})\)
bound can hold. (ii) If the bound holds for every \(\theta>1/8\), every off-line zero \(\beta>1/2\) must be
cancelled by a zero of \(A\) (choose \(1/8<\theta<\beta/4\)); with non-cancellation at all zeros this is precisely
RH. Family 384 proves RH, so all actual scaled poles lie on \(\Re s=1/8\); the remaining analytic gap is growth
\((L_*)\), not zero location. Thus
\[
[\mathrm{RH}+(L_*)]\Longrightarrow P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/8+\varepsilon}),\qquad
[\text{bound}]+[\text{all-zero non-cancellation}]\Longrightarrow\mathrm{RH}. \tag{1.4}
\]
This is an equivalence of hypotheses; it does not prove \((L_*)\).

### 1.3 What numerical non-cancellation buys
Conditional only on the finite certificates: \(A(\rho_1/4)\ne0\) and \(\zeta'(\rho_1)\ne0\) give a pole at
\(\rho_1/4\) with \(\Re=1/8\), hence via (1.1) \(R(X)\ne O(X^{1/8-\delta})\) for every \(\delta>0\); and for every
weight \(w\) with \(\tilde w(\rho_1/4)\ne0\), the smoothed residual has a nonzero \(X^{1/8}\) term, so
\(O(X^{1/8+\varepsilon})\) is sharp. The script verifies \(|C_\rho|=16|r_\rho|/(|\rho|\,|\rho+4|)\) to
\(1.4\times10^{-15}\) and a finite-grid correlation \(r=0.75\) of the direct triangular residual with the
first-20-zero model on \(10^4\le X\le10^9\) (not a convergence proof).

## 2. Verified ERH, Lindelöf, and growth
### 2.1 Lindelöf consequences [THEOREM from 384 + standard analysis]
RH/GRH implies the Lindelöf hypothesis for \(\zeta\) and each Dirichlet/Hecke \(L\)-function: for every
\(\varepsilon>0\), on \(\Re\sigma\ge1/2\) away from poles,
\[
\zeta(\sigma+it)\ll_\varepsilon(1+|t|)^\varepsilon,\qquad
L(\sigma+it,\chi)\ll_{q,\varepsilon}(1+|t|)^\varepsilon,\qquad
\zeta_K(\sigma+it),L(s,\psi)\ll_{K,\varepsilon}(1+|t|)^\varepsilon. \tag{2.1}
\]
This is the classical zero-location-to-growth implication (Littlewood/Lindelöf; Phragmén–Lindelöf plus standard
convexity); 384 supplies zero location on \(\Re s=1/2\). It gives no uniform lower bound for \(|1/L|\) on the
critical line; for fixed \(\sigma>1/2\) it gives \(|1/L(\sigma+it)|\ll_{\sigma,\varepsilon}|t|^\varepsilon\).
Direction checked: RH implies Lindelöf; not conversely.

### 2.2 Root-lattice theta primitive zetas [PROVED conditional on FE + 384]
For an even lattice, \(Z_L^{\rm prim}=Z_L(s)/\zeta(2s)\). Reflecting \(\Re s=1/4+\delta\) by the functional
equation and applying (2.1):
\[
\begin{array}{c|c|c}
L & Z_L(s)\ \text{(or factor)} & \text{growth on }\Re s=1/4+\delta\\ \hline
A_2 & 6\zeta(s)L(s,\chi_{-3}) & t^{\,1/2-2\delta+\varepsilon}\\
D_4 & 24(1-2^{1-s})\zeta(s)\zeta(s-1) & t^{\,3/2-2\delta+\varepsilon}\\
E_6 & 81\zeta(s-2)L(s,\chi_{-3})-9\zeta(s)L(s-2,\chi_{-3}) & t^{\,5/2-2\delta+\varepsilon}\\
E_7 & \text{weight }7/2\text{ theta} & t^{\,3-2\delta+\varepsilon}\\
E_8 & 240\zeta(s)\zeta(s-3) & t^{\,7/2-2\delta+\varepsilon}.
\end{array} \tag{2.2}
\]
The denominator \(1/\zeta(2s)\) is \(t^{o(1)}\) on \(\Re s=1/4+\delta\) because \(\Re(2s)=1/2+2\delta\). Inputs:
D\(_4\), E\(_8\) use RH for \(\zeta\); A\(_2\), E\(_6\) use GRH for \(\chi_{-3}\) from 384; E\(_7\) is
half-integral weight. Exponents tend to \(1/2,3/2,5/2,3,7/2\), never \(0\).

**Honest negative on Witten zetas.** The cubic Witten zeta \(\xi_{A_2}(s)=\sum_{j,k\ge1}[jk(j+k)]^{-s}\) is not the
quadratic theta zeta \(6\zeta(s)L(s,\chi_{-3})\) (e.g. \(\xi_{A_2}(2)=\pi^6/2835\)); likewise
\(\xi_{B_2},\xi_{G_2}\) have no known single-variable Euler/Hecke factorization. Thus GRH does not improve vertical
growth of \(\xi_{A_2},\xi_{B_2},\xi_{G_2}\) on \(\Re s=1/(2d)\). The only unweighted rational-scale theorems remain
the signed Euler-product benchmarks of Round 15 (e.g. \(\sum_{n\le
X}c_{3,2}(n)=X^{1/3}/\zeta(2/3)+O_\varepsilon(X^{1/4+\varepsilon})\)); ERH supplies no sharp nonnegative theorem
because the target requires subpolynomial growth while (2.2) and Zhai's bound are polynomial.

## 3. Exact zero-sum formula, multiplicities, and distributions
### 3.1 Exact contour/residue theorem [PROVED, no simplicity]
Let \(w\in C_c^\infty(0,\infty)\), \(\tilde w(s)=\int_0^\infty w(y)y^{s-1}dy\), \(S_w(X)=\sum_{\rm
seeds}w(\Delta/X)\). Mellin inversion on \(\Re s=c_0=3/4\) and contour shift to \(c_1=-1/6\) give the exact
identity
\[
S_w(X)=\frac{1}{2\pi i}\left(\int_{(c_0)}-\int_{(c_1)}\right)Z_\Delta(s)\tilde w(s)X^s\,ds. \tag{3.1}
\]
Both vertical integrals converge absolutely: \(Z_\Delta\) is bounded on \(\Re s=3/4\), has polynomial vertical
growth on \(\Re s=-1/6\) (Au/Essouabri for \(A\), and \(1/\zeta(4s)=\zeta(1-4s)/\chi(4s)\) with
\(\Re(1-4s)=5/3>1\)), while \(|\tilde w(\sigma+it)|\ll_{N}(1+|t|)^{-N}\) kills every polynomial. The
\(c_1\)-integral is \(O_w(X^{-1/6})\). Hence, in symmetric limit over poles in \(|\Im s|<T\),
\[
S_w(X)=\operatorname*{Res}_{1/2}(Z_\Delta\tilde wX^s)+\operatorname*{Res}_{1/3}(Z_\Delta\tilde
wX^s)+\sum_{m\in\mathbb Z}\frac{A(i\tau_m)\tilde
w(i\tau_m)X^{i\tau_m}}{2\log2\,\zeta(4i\tau_m)}+\sum_{\rho}\operatorname*{Res}_{s=\rho/4}\frac{A(s)\tilde
w(s)X^s}{(1+2^{-2s})\zeta(4s)}+O_w(X^{-1/6}), \tag{3.2}
\]
with \(\tau_m=\pi(2m+1)/(2\log2)\), the \(\rho\)-sum over all nontrivial zeros with multiplicity in symmetric
partial sums. The \(m\)-sum converges absolutely (rapid decay of \(\tilde w\) plus polynomial growth); the leading
residues are \((c/2)\tilde w(1/2)X^{1/2}\) and \(-(c'/3)\tilde w(1/3)X^{1/3}\).

For a simple zero \(\rho\), the last term equals
\[
\frac{A(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})}\tilde w(\rho/4)X^{\rho/4}. \tag{3.3}
\]
For a zero of order \(m\), write \(\zeta(z)=(z-\rho)^m h(z)\), \(h(\rho)\ne0\); the residue of \(g(z)/\zeta(z)\),
\(g(z)=A(z/4)\tilde w(z/4)X^{z/4}/[4(1+2^{-z/2})]\), is the coefficient of \((z-\rho)^{m-1}\) in \(g(z)/h(z)\).
This involves derivatives of \(A,\tilde w\) and the local factor, is canonical, and needs no simplicity or
non-cancellation. Thus (3.2) is unconditional given polynomial growth of \(A\) (384 only adds \(\Re(\rho/4)=1/8\),
i.e. frequencies \(\gamma/4\)). The exact formula itself does not logically need RH: off-line zeros would sit at
other \(\Re(\rho/4)\).

### 3.2 Distribution / analytic interpretation [DISCUSSION]
Put \(R(z)=A(z/4)/[4\zeta'(z)(1+2^{-z/2})]\). It is meromorphic in \(z\), analytic near every simple zero \(\rho\)
of \(\zeta\), and equals (3.3) there. Its poles at \(\zeta'=0\) are artifacts; at multiple zeros the coefficient is
the residue functional above, not \(R(\rho)\). Hence the residue data are best viewed as the polar divisor of a
meromorphic function, equivalently a residue current/distribution supported on the critical line when 384 puts all
zeros on \(\Re z=1/2\). For analytic \(h\) decaying rapidly in vertical strips,
\(\sum_\rho\operatorname*{Res}_{z=\rho}h(z)/\zeta(z)\) is exactly the difference of contour integrals on two
vertical lines minus residues at poles of \(h\); this pairing is well-defined without any pointwise
\(1/\zeta'(\rho)\) bound. It is an order-zero distribution on the zero set, not a canonical analytic interpolation
at multiple zeros.

**Absolute convergence criterion [CONDITIONAL].** If all zeros are simple and \(\sum_{|\gamma|\le
T}|\zeta'(\rho)|^{-1}\ll T^M\) for some \(M\), then \(|A(\rho/4)|\ll T^{1+\varepsilon}\) on \(\Re s=1/8\) (Zhai)
and \(|\tilde w(\rho/4)|\ll T^{-N}\) for every \(N\) make (3.2) absolutely convergent for \(N>M+3\). No such
\(1/\zeta'\) bound is known or supplied by 384. A mean-square identity \(\sum_\rho|r_\rho|^2|\tilde
w(\rho/4)|^2=\cdots\) would require second moments of \(1/\zeta'(\rho)\) (Gonek-type) and zero correlations; it is
not a consequence of RH/384. What is proved is the exact linear pairing. Numerical finite sums for first 20 zeros:
\(\sum_{j\le20}|r_\rho|^2=1.8382\), \(\sum_{j\le20}|r_\rho|^2/|\rho|^2=0.001268\) (not an asymptotic identity).

## 4. Surprising identities / equivalences: tested candidates
1. **Function-field converse is exact; number-field converse has a cancellation clause.** Over \(\mathbb F_q\)
(class number one), primitive counts determine the curve zeta: \(P_C(y)=(1-qy)Z_>^{\rm all}(x)/Z_>^{\rm
prim}(x)|_{y=x^4}\), with no cancellation ambiguity because \(P_C\) is a finite polynomial. In the number-field
analogue the denominator is \(\zeta(4s)\), whose zeros can be cancelled by zeros of \(A(\rho/4)\); (1.3) quantifies
exactly this difference. Structural dictionary, not a value identity.
2. **Cusp forms cannot remove the growth barrier [PROVED SKETCH].** For a holomorphic cusp form of weight
\(k\ge2\), the completed \(L\)-function gives, at \(s=1/4+it\),
\[
|L(1/4+it,f)|\asymp |t|^{\,k-1/2}|L(k-1/4-it,\bar f)|. \tag{4.1}
\]
Since \(k-1/4>(k+1)/2\) for \(k\ge2\), the dual Dirichlet series converges absolutely there and is not identically
zero; its mean square \(\int_T^{2T}|L(k-1/4+it,\bar f)|^2dt\asymp T\) (Bohr/Parseval) gives a sequence \(t_j\) with
\(|L(k-1/4-it_j,\bar f)|\ge c>0\). Hence \(|L(1/4+it_j,f)|\gg_f t_j^{k-1/2}\): a cusp part has the same
\(t^{k-1/2}\) lower envelope as the Eisenstein part of weight-\(k\) theta series and cannot give subpolynomial
growth on \(\Re s=1/4\). The barrier is structural, not a root-lattice accident.
3. **E\(_8\)/Pythagorean coefficient identity — negative [EXACT/NUMERICAL].** E\(_8\) primitive counts are \(r_{\rm
prim}^{E_8}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\) (multiplicative: \(240,2160,6720,17280,\dots\)); Pythagorean area
counts are non-multiplicative (first seed area \(6\); no seeds at \(2,3,4,5,7,\dots\)). Checked small coefficients
show no convolution, shift or quotient relation. The only robust link is the shared mechanism \(Z_{\rm prim}=Z_{\rm
all}/\zeta(ds)\) (theta \(d=2\)).
4. **Selberg quotient — no new simplification.** The exact identity
\(Z_\Delta(s)/N_2(s)=(s-1/2)A(s)/[(1+2^{-2s})Z_S(2s)]\) is just cancellation of the shared \(\zeta(4s)\); the
ratio's poles are the union of scaled \(\zeta\)-zeros and Maass zeros, restating the divisor calculus, not an
Euler/theta identity. Speculatively such quotients might give combinatorial realizations of reciprocal Selberg
zeta, but no arithmetic identity was found.
5. **Universal primitive theta value.** \(Z_L^{\rm prim}(0)=2\) for every even lattice (from \(Z_L(0)=-1\),
\(\zeta(0)=-1/2\)) has no Pythagorean analogue: \(Z_\Delta(0)=-3/8\), \(Z_\Delta'(0)=-\log2/8\) (Round 13/14), so
theta universality does not extend to area.

## 5. Status ledger / open items
- **Proved unconditionally (given 384 + published continuation/growth):** converse Theorem 1.1; RH/GRH location of
scaled poles; smoothed \(O(X^{1/8+\varepsilon})\); exact contour/residue formula (3.2) with multiplicity and
\(O_w(X^{-1/6})\) remainder; theta growth table (2.2); cusp barrier (4.1).
- **Conditional on finite numerical certificates:** non-cancellation at \(\rho_1/4\) (and first 20), sharpness
\(\Omega(X^{1/8})\), nonexistence of \(O(X^{1/8-\delta})\); finite-grid correlation \(r=0.75\) with first-20-zero
model.
- **Open:** all-zero non-cancellation; simplicity; \((L_*)\)/unweighted \(O(X^{1/8+\varepsilon})\); absolute
convergence or mean-square identity for residues (requires \(1/\zeta'\) control); any genuine identity connecting
Witten zetas to E\(_8\) theta, cusp forms, Selberg zeta, or function-field Frobenius beyond the rational-scale
quotient dictionary.
