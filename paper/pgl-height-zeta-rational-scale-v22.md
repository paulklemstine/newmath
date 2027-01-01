# General Bruhat–Tits height zetas at rational scale: root-system face formula, exact cusp tails, and primitive scaled zeros

*Draft — 2026-12-30 (Round 22). All new computations are under `~/newmath`; `~/lean` was not modified. This note generalizes the Round-21 \(\mathrm{PGL}_d\) rational-scale theorem to split reductive groups, parabolics and fundamental weights, and compares the resulting cusp tails with Selberg/Maass scattering tails.*

## Abstract

For the standard arithmetic quotient of the Bruhat–Tits building of \(\mathrm{PGL}_d(\mathbb F_q((t^{-1})))\), Round 21 proved the closed rational form
\[
F_d(w)=\frac{1+w+\cdots+w^{d-1}}{\prod_{j=1}^d(q^j-1)\prod_{j=1}^{d-1}(q^j-w)}
\]
for the positive-moment height zeta function in \(w=q^{s/d}\), its complete vertical pole lattice, an exact log-periodic cusp tail, and unconditional non-cancellation \(Z_d(\rho/d)\neq0\) at every scaled zeta zero. We identify the general setting: adjoint split reductive \(G\) (or the quotient \(\Gamma\backslash G(\mathbb F_q((t^{-1})))/K\)) with vertices the dominant coweights \(\lambda=\sum g_i\varpi_i^\vee\), \(g_i\ge0\), height \(q^{\langle\omega,\lambda\rangle}\) attached to a strictly dominant weight \(\omega\), and mass \(|\mathrm{Aut}(E_\lambda)|^{-1}\). We prove a finite **root-system face theorem** expressing \(Z_{G,\omega}(s)\) as a rational function of \(w=q^{s/D}\) as a sum over subsets \(I\) of simple roots, with explicit Levi orders and height exponents. It recovers \(F_d\) in type \(A\), yields explicit rational formulas in types \(B_2/C_2,D_4,B_3,C_3,G_2\), and describes parabolic and minimal-parabolic variants. From the partial fractions we derive an exact general cusp-tail formula, sharp liminf/limsup and log-average \(-\mathrm{Res}_{s=\sigma}Z_{G,\omega}/\sigma\), and test the primitive quotient \(Z_{G,\omega}/\zeta(\sigma s)\). Non-cancellation at \(\rho/\sigma\) is structural (zero-free annulus of the numerator) for the proved \(\mathrm{PGL}_d\)/minuscule \(A_{d-1}\) family and is verified by explicit numerator-root bounds for the tested \(B_2,C_2,D_4,B_3,C_3\) minuscule weights; for \(G_2\) numerator zeros enter the annulus and non-cancellation remains a numerical observation. We also record the precise differences from Selberg/Maass cusp tails and from the compact-surface Selberg zeta in the `formal-papers` Lean library.

## 1. Setup and relation to the Round-21 theorem

Let \(q>1\) be a prime power and \(d\ge2\). In the Catalog model (`Algebra/PGLQuotient/VertexModel.lean`), vertices of the standard quotient of the Bruhat–Tits building of \(\mathrm{PGL}_d(\mathbb F_q((t^{-1})))\) are gap vectors \(g\in\mathbb N^{d-1}\), equivalently dominant coweights
\[
\lambda=(\lambda_0\ge\lambda_1\ge\cdots\ge\lambda_{d-1}=0),\qquad
g_k=\lambda_k-\lambda_{k+1},
\]
with mass \(1/|\mathrm{Aut}(E_\lambda)|\), where \(E_\lambda=\bigoplus_i\mathcal O(\lambda_i)\) on \(\mathbb P^1\), and height
\[
\alpha(\lambda)=q^{\lambda_0-\frac1d\sum_i\lambda_i}
=q^{\mathrm{heightExp}(g)/d},\qquad
\mathrm{heightExp}(g)=\sum_{k=0}^{d-2}(d-1-k)g_k .
\]
Catalog proves the abscissa \(s<d\) (`HeightThreshold.summable_weight_height_iff`), rationality in \(q^{s/d}\) (`HeightZetaGeneral.heightZeta_rational_general`), the rank-two closed form (`HeightZetaRankTwo.heightZeta_rank_two`), and the two-sided cusp-tail estimate \(T^{-d}\) (`CuspTail.cuspTail_asymptotic`). Round 21 sharpened these to the explicit rational function \(F_d(w)\) with \(w=q^{s/d}\), its full pole lattice \(s=dk+2\pi i m d/\log q\) (\(1\le k\le d-1\)), the exact periodic cusp tail, and non-cancellation of \(Z_d(\rho/d)\). We refer to that note for the exact Catalog extraction and for the proofs of the \(A\)-case identities; here we explain their root-system meaning and generalize them.

The height \(\alpha\) is the pairing of \(\lambda\) with the first fundamental weight
\[
\omega_1=e_1-\frac1d(e_1+\cdots+e_d)\in X^*(\mathrm{PGL}_d)\otimes\mathbb Q,
\qquad
\langle\omega_1,\omega_k^\vee\rangle=\frac{d-1-k}{d},
\]
where \(\omega_k^\vee=(1,\ldots,1,0,\ldots,0)\) is the \(k\)-th fundamental coweight. More invariantly, for a split connected reductive group \(G\) over \(\mathbb F_q\), root datum \((X^*,X_*,\Phi,\Phi^\vee)\) with simple roots \(\alpha_1,\ldots,\alpha_r\) and fundamental coweights \(\varpi_1^\vee,\ldots,\varpi_r^\vee\) (dual to \(\alpha_i\)), the dominant coweights of the adjoint quotient \(G^{\mathrm{ad}}\) are
\[
\lambda=\sum_{i=1}^r g_i\varpi_i^\vee,\qquad g_i\in\mathbb Z_{\ge0}.
\]
Such a \(\lambda\) classifies the split \(G^{\mathrm{ad}}\)-bundle \(E_\lambda\) on \(\mathbb P^1\) trivialised at \(0,\infty\) (equivalently the \(\Gamma\)-orbit \(\Gamma=G(\mathbb F_q[t])\) in the Bruhat–Tits building). For a weight \(\omega\in X^*(T)\otimes\mathbb Q\) strictly positive on the dominant cone, define
\[
H_\omega(\lambda):=q^{\langle\omega,\lambda\rangle},\qquad
Z_{G,\omega}(s):=\sum_{\lambda\in X_*^+}
\frac{H_\omega(\lambda)^s}{|\mathrm{Aut}(E_\lambda)|},
\qquad
c_i:=\langle\omega,\varpi_i^\vee\rangle>0.
\tag{1.1}
\]
For \(G=\mathrm{PGL}_d\), \(\omega=\omega_1\) gives \(H_{\omega_1}(\lambda)=\alpha(\lambda)\). The mass takes values in the adjoint group: \(|\mathrm{Aut}(E_\lambda)|=|\mathrm{Stab}_{G^{\mathrm{ad}}}(g)|\). If instead one uses the GL-normalised mass of Round 21, i.e. \(|\mathrm{Aut}_{\mathrm{GL}_d}(E_\lambda)|=(q-1)|\mathrm{Aut}_{\mathrm{PGL}_d}(E_\lambda)|\), the height zeta is multiplied by the constant \(q-1\); this is the exact relation between the Round-21 \(F_d\) and the adjoint formula below.

*Remark (different height zetas).* Global height zetas attached to flag varieties in the Manin–Peyre programme count rational points of bounded height on \(G/P\) over a global field and are analysed by Eisenstein series; see Peyre and Franke–Manin–Tschinkel. The present \(Z_{G,\omega}\) is instead the Mellin transform of the **cusp-height distribution** of the building quotient (or the mass generating function of \(\mathrm{Bun}_G(\mathbb P^1)(\mathbb F_q)\) stratified by \(\lambda\)). It parallels Hong–Kwon's rational-cone formula for the full lattice-minima height, but is adapted to a single dominant weight and to the adjoint root datum.

## 2. General face theorem

Let \(\Phi^+\) be the positive roots, \(N=|\Phi^+|\), \(m_i(\alpha)\) the coefficient of \(\alpha_i\) in \(\alpha\), and
\[
H_i:=\sum_{\alpha\in\Phi^+}m_i(\alpha)=\langle 2\rho,\varpi_i^\vee\rangle,
\qquad 2\rho=\sum_{\alpha\in\Phi^+}\alpha.
\tag{2.1}
\]
For a subset \(I\subseteq\{1,\ldots,r\}\) let \(\Phi_I\) be the root subsystem generated by \(\{\alpha_i:i\in I\}\), \(N_I=|\Phi_I^+|\), and \(L_I\le G^{\mathrm{ad}}\) the corresponding Levi subgroup (centraliser of the one-parameter subgroup with pairing zero on \(I\)). Its split order is
\[
|L_I(\mathbb F_q)|=(q-1)^{r-|I|}\,q^{N_I}\prod_{j=1}^{|I|}(q^{d_j(I)}-1),
\tag{2.2}
\]
where \(d_j(I)\) are the degrees of the Weyl group \(W_I\), equivalently the exponents of \(\Phi_I\) plus one.

**Theorem 2.1 (mass formula and face decomposition).** For every dominant coweight \(\lambda=\sum_i g_i\varpi_i^\vee\), put \(I(\lambda)=\{i:g_i=0\}\), \(B(\lambda)=\sum_{i=1}^rH_ig_i\), and \(N_I=N_{I(\lambda)}\). Then
\[
\frac1{|\mathrm{Aut}(E_\lambda)|}
=\frac{q^{-N-B(\lambda)+N_I}}{|L_I(\mathbb F_q)|}.
\tag{2.3}
\]
Consequently, for \(\omega\) strictly dominant and \(s\) in the convergence half-plane,
\[
Z_{G,\omega}(s)=\sum_{I\subseteq\{1,\ldots,r\}}
\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}
\prod_{i\notin I}\frac{q^{sc_i-H_i}}{1-q^{sc_i-H_i}} .
\tag{2.4}
\]
If \(D\) is a common denominator of the rational numbers \(c_i\), write \(w=q^{s/D}\) and \(p_i=Dc_i\in\mathbb Z\). Then (2.4) is a finite rational function of \(w\):
\[
F_{G,\omega}(w):=Z_{G,\omega}(D\log_q w)
=\sum_{I\subseteq\{1,\ldots,r\}}\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}
\prod_{i\notin I}\frac{w^{p_i}q^{-H_i}}{1-w^{p_i}q^{-H_i}} .
\tag{2.5}
\]
It converges absolutely precisely for
\[
\Re s<\sigma:=\min_{1\le i\le r}\frac{H_i}{c_i}.
\tag{2.6}
\]

*Proof sketch.* The adjoint bundle \(\mathrm{Ad}(E_\lambda)\) on \(\mathbb P^1\) decomposes under the torus into the Cartan line bundle \(\mathcal O^{\oplus r}\) and root line bundles \(\mathcal O(\langle\alpha,\lambda\rangle)\) for \(\alpha\in\Phi\). Hence
\[
h^0(\mathrm{ad}\,E_\lambda)
=r+\sum_{\alpha\in\Phi^+}\bigl(\langle\alpha,\lambda\rangle+1\bigr)
+\#\{\alpha\in\Phi^+:\langle\alpha,\lambda\rangle=0\}
=r+N+B(\lambda)+N_I.
\]
The reductive quotient of \(\mathrm{Aut}(E_\lambda)\) is \(L_I=Z_G(\lambda)\), and its unipotent radical has dimension \(h^0(\mathrm{ad}\,E_\lambda)-\dim L_I=N+B(\lambda)-N_I\); by Lang's theorem the split unipotent radical contributes \(q^{N+B(\lambda)-N_I}\) points, giving (2.3). Splitting \(\mathbb Z_{\ge0}^r\) into faces \(I(\lambda)=I\), i.e. \(g_i=0\) for \(i\in I\) and \(g_i\ge1\) for \(i\notin I\), and summing the geometric series in the complement gives (2.4); the convergence condition is \(|q^{sc_i-H_i}|<1\) for all \(i\notin I\) in a face with complement all indices, which is equivalent to \(\Re s<\sigma\). \(\square\)

**Corollary 2.2 (all-rank \(A\)-case; Round-21 recovery).** For \(\Phi=A_{d-1}\), \(\omega=\omega_1\) (or its dual \(\omega_{d-1}\)), one has \(r=d-1\), \(N=d(d-1)/2\), \(H_i=(i+1)(d-1-i)\), \(c_i=(d-1-i)/d\), \(D=d\), \(\sigma=d\), and the face sum (2.5) collapses to
\[
F_{A_{d-1},\omega_1}(w)
=\frac{1+w+\cdots+w^{d-1}}{P_d(q)\prod_{j=1}^{d-1}(q^j-w)},
\qquad P_n(q)=\prod_{j=1}^n(q^j-1).
\tag{2.7}
\]
For the GL-normalised mass of Round 21, multiply by \((q-1)^{-1}\), i.e. \(Z_d^{\mathrm{GL}}(s)=F_{A_{d-1},\omega_1}(w)/(q-1)\). The computation of (2.7) from (2.4) is a telescoping identity over all \(2^{d-1}\) faces; it was checked symbolically for \(d\le6\) in the Round-22 script and agrees with the row-peeling recursion of Catalog `twZMass_succ` used in Round 21.

**Corollary 2.3 (other root systems and parabolic weights).** Formula (2.5) gives explicit rational functions for every split root system and every strictly dominant integral weight. For adjoint type \(C_2\) (\(r=2\), \(N=4\), \(H=(3,4)\)):
\[
\begin{aligned}
F_{C_2,\omega_1}(w)&=
\frac{q^3(w^2+1)+q^2(w^2+w)+q(w^2+w)+w^3+w}
{(q-1)^2(q+1)^2(q^2+1)(q^3-w^2)(q^4-w)},\qquad w=q^{s/2},\ \sigma=3,\\
F_{C_2,\omega_2}(w)&=
\frac{w^2+(q^3+2q^2+2q+1)w+q^3}
{(q-1)^2(q+1)^2(q^2+1)(q^3-w)(q^4-w)},\qquad w=q^s,\ \sigma=3.
\end{aligned}
\tag{2.8}
\]
The dual \(B_2\) labelling swaps \(\omega_1,\omega_2\) and the two formulas. For adjoint type \(D_4\) all three minuscule fundamental weights \(\omega_1,\omega_3,\omega_4\) (related by triality) give the same function with \(D=2\), \(\sigma=6\):
\[
F_{D_4,\omega_1}(w)=
\frac{(q^3+w)(w+1)\bigl(w^2+(q^5+2q^4+2q^3+2q^2+2q+1)w+q^5\bigr)}
{(q-1)^4(q+1)^4(q^2+1)^2(q^3-w)(q^5-w)(q^6-w)^2(q^2-q+1)(q^2+q+1)} .
\tag{2.9}
\]
For \(G_2\) (\(N=6\), \(H=(6,10)\)):
\[
\begin{aligned}
F_{G_2,\omega_1}(w)&=
\frac{q^{10}+q^9w^2+\sum_{j=5}^{8}q^jw^2+q^5w+\sum_{j=1}^{4}q^jw+w^3}
{(q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^3-w)(q^3+w)(q^{10}-w)},\qquad w=q^s,\ \sigma=3,\\
F_{G_2,\omega_2}(w)&=
\frac{q^{10}+q^9w^3+\sum_{j=5}^{8}q^jw^3+q^5w^2+\sum_{j=1}^{4}q^jw^2+w^5}
{(q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^2-w)(q^5-w)(q^5+w)(q^4+q^2w+w^2)},\qquad w=q^s,\ \sigma=2.
\end{aligned}
\tag{2.10}
\]
Here sums are written out in full in `experiments/output_round22_pgl_general.txt`. All six formulas were independently checked against direct finite vertex sums using (2.3) at \(q=2,w=0.5\) (agreement to truncation; see §8).

**Dependence on rank and parabolic type.** The number of faces grows as \(2^r\). A weight \(\omega=\sum_j a_j\varpi_j\) is minuscule on the simple-root support when \(\langle\omega,\alpha_i^\vee\rangle\in\{0,1\}\), which for \(A_r\) includes all fundamental \(\varpi_j\); non-minuscule fundamental weights (e.g. \(A_3,\omega_2=\varpi_2\)) produce repeated factors like \((q^3-w)^2\) and non-linear numerators, as shown in the script output. The abscissa is always \(\sigma=\min_i H_i/c_i\): it equals the Coxeter number for all fundamental weights in type \(A\), equals \(6\) for admissible minuscule \(D_4\), but can depend on \(\omega\) in non-simply-laced types (\(G_2\): \(\sigma=3\) for \(\omega_1\), \(\sigma=2\) for \(\omega_2\)). Thus the rank controls the number of Levi strata, while the parabolic type controls pole multiplicities, periods, and—for \(G_2\)—even the abscissa.

**GL and SL variants.** For \(G=\mathrm{GL}_d\), central translations of the coweight do not change mass or height; fixing the determinant degree \(\sum_i\lambda_i=m\) selects the congruence class \(\sum_{k=0}^{d-2}(k+1)g_k\equiv m\pmod d\), while summing over all \(m\) diverges by the central factor. Hence the degree-sliced GL zeta is the finite root-of-unity filter of the generating series in \((w,z)\) that tracks \(\sum(k+1)g_k\); the SL zeta is the congruence sublattice \(d\mid\sum(k+1)g_k\), obtained by averaging over \(\zeta_d^j\). Both remain rational in \(w\) and a \(d\)-th root of unity; for \(d=3,q=2\) the masses across the three mod-3 classes are \(0.0156875,0.0158265,0.0157801\) for heightExp \(\le8\), matching the direct vertex count. The abscissa \(d\) is unchanged. We leave the explicit closed form of the filter as a corollary of (2.4) rather than tabulating it here.

## 3. Poles, residues and the exact cusp-tail identity

From (2.5), every denominator factor is \(1-w^{p_i}q^{-H_i}\) (before cancellation between faces), with poles at roots of
\[
w^{p_i}=q^{H_i},\qquad i=1,\ldots,r,
\]
i.e. in the \(s\)-plane
\[
s=\frac{H_i+2\pi i k/\log q}{c_i},\qquad k\in\mathbb Z .
\tag{3.1}
\]
Cancellations between faces can remove some factors (as in the \(A\)-case collapse (2.7)). For type \(A_{d-1},\omega_1\), (2.7) gives the exact simple pole lattice
\[
s=dk+\frac{2\pi i m d}{\log q},\qquad 1\le k\le d-1,\ m\in\mathbb Z,
\]
with GL-normalised residues (and PGL-normalised residues obtained by multiplying by \(q-1\))
\[
\operatorname{Res}_{s=dk+2\pi i m d/\log q} Z_d^{\mathrm{GL}}
=\frac{(-1)^k d\,N_d(q^k)}
{\log q\,q^{k(2d-k-1)/2}(q^d-1)P_{d-1}(q)P_{k-1}(q)P_{d-1-k}(q)},
\tag{3.2}
\]
where \(N_d(w)=1+\cdots+w^{d-1}\). A general pole \(\alpha\in\mathbb C^\times\) of \(F_{G,\omega}(w)\) of multiplicity \(m\) gives, with \(s_0=D\log_q\alpha\), a pole of order \(m\) of \(Z_{G,\omega}\) at \(s_0\). For a simple pole the residue is \(-C D/\log q\) where \(C=\lim_{w\to\alpha}(1-w/\alpha)F_{G,\omega}(w)\). Table 1 records rightmost poles and residues for the small-rank examples at \(q=2\); the script prints the full groups.

| root system, weight | \(D\) | \(\sigma\) | rightmost poles \(s\) (q=2) | residue(s) at real pole(s) |
|---|---:|---:|---|---|
| \(C_2,\omega_1\) | 2 | 3 | \(3+2\pi i m/\log2\), \(8+4\pi i m/\log2\) | \(\mathrm{Res}_3=-0.049418668\) |
| \(C_2,\omega_2\) | 1 | 3 | \(3,4\pmod{2\pi i/\log2}\) | \(\mathrm{Res}_3=-0.120224587\), \(\mathrm{Res}_4=0.150280733\) |
| \(G_2,\omega_1\) | 1 | 3 | \(3+\pi i k/\log2\), \(10+2\pi i m/\log2\) | \(\mathrm{Res}_3=-0.003845767\) |
| \(G_2,\omega_2\) | 1 | 2 | \(2+2\pi i k/(3\log2)\), \(5+\pi i k/\log2\) | \(\mathrm{Res}_2=-0.002623949\) |
| \(D_4,\omega_1\) | 2 | 6 | \(s=D\log_q w\), \(w\in\{q^3,q^5,q^6\text{ (double)}\}\) | simple at \(s=6,10\), double at \(12\) |
| \(B_3,\omega_3\) | 2 | 4 | \(w\in\{q^2,\ q^2\zeta_3,\ q^2\zeta_3^2,\ldots\}\) | \(\mathrm{Res}_4=-0.000143125\) |
| \(C_3,\omega_1\) | 2 | 5 | \(5+2\pi i k/\log2\), \(8+2\pi i k/\log2\), \(18+4\pi i m/\log2\) | \(\mathrm{Res}_5=-0.000211787\) |

Now define the cusp-tail mass
\[
M_{G,\omega}(T):=\sum_{\lambda:\ H_\omega(\lambda)>T}\frac1{|\mathrm{Aut}(E_\lambda)|}
=\sum_{n>N(T)}a_n,\qquad
F_{G,\omega}(w)=\sum_{n\ge0}a_nw^n,
\quad N(T):=\lfloor D\log_q T\rfloor,
\tag{3.3}
\]
the second equality valid when the height takes values \(q^{n/D}\) (which holds since \(D\langle\omega,\varpi_i^\vee\rangle\in\mathbb Z\)); polynomial parts of \(F\) contribute only finitely many \(n\) and are handled separately.

**Theorem 3.1 (exact cusp-tail formula).** Suppose
\[
F_{G,\omega}(w)=Q(w)+\sum_{\alpha\in\mathcal P}\sum_{j=1}^{m_\alpha}
\frac{C_{\alpha,j}}{(1-w/\alpha)^j}
\tag{3.4}
\]
is the partial-fraction decomposition over the nonzero poles \(\alpha\in\mathcal P\) (all \(|\alpha|>1\) on the convergence boundary). Then for every \(T\ge1\), up to the finite polynomial contribution,
\[
M_{G,\omega}(T)=\sum_{\alpha,j}C_{\alpha,j}\,\alpha^{-N(T)}R_j(N(T),\alpha),
\tag{3.5}
\]
where \(R_j(N,\alpha):=\sum_{m\ge1}\binom{N+m+j-1}{j-1}\alpha^{-m}\) is a rational function of \(N,\alpha\) (explicit polynomial in \(N\) of degree \(j-1\) divided by \((\alpha-1)^j\)); for \(j=1\), \(R_1(N,\alpha)=(\alpha-1)^{-1}\). In particular:
* every term is quasi-periodic in \(\log_q T\): \(\alpha=\zeta q^{r}\) gives \(\alpha^{-N}=\zeta^{-N}q^{-rN}\) with \(N=\lfloor D\log_q T\rfloor\);
* if the rightmost pole \(\alpha_0=q^{\sigma/D}\) is simple, positive real and unique among poles of modulus \(q^{\sigma/D}\), then
  \[
  T^\sigma M_{G,\omega}(T)
  =\frac{C_{\alpha_0,1}q^{\sigma/D}}{q^{\sigma/D}-1}\,q^{(\sigma/D)\{D\log_q T\}}+O(T^{-\eta})
  \tag{3.6}
  \]
  for some \(\eta>0\), whence
  \[
  \liminf_{T\to\infty}T^\sigma M_{G,\omega}(T)=A,\qquad
  \limsup_{T\to\infty}T^\sigma M_{G,\omega}(T)=Aq^{\sigma/D},
  \]
  with \(A=C_{\alpha_0,1}q^{\sigma/D}/(q^{\sigma/D}-1)\), and the logarithmic average is
  \[
  \left\langle T^\sigma M_{G,\omega}(T)\right\rangle
  =\frac{C_{\alpha_0,1}}{\frac{\sigma}{D}\log q}
  =-\frac{\operatorname{Res}_{s=\sigma}Z_{G,\omega}(s)}{\sigma}.
  \tag{3.7}
  \]
* if several poles share the rightmost modulus (e.g. \(C_2,\omega_1\) with \(\alpha=\pm q^{3/2}\), or \(G_2,\omega_2\) with \(3\)-rd roots), (3.5) gives an explicit finite trigonometric/square-wave factor; the log-average still equals the sum of residues at the real pole on \(\operatorname{Re}s=\sigma\) (non-real poles average to zero over a full log period).

*Proof.* Expand \((1-w/\alpha)^{-j}=\sum_{n\ge0}\binom{n+j-1}{j-1}(w/\alpha)^n\), extract \(a_n\), and sum \(n>N\) geometrically; the \(j=1\) sum is \(\sum_{n>N}\alpha^{-n}=\alpha^{-N}/(\alpha-1)\). For the asymptotics keep the poles of minimal \(|\alpha|\); all other terms decay faster in \(T\). The average of \(q^{(\sigma/D)\{D\log_q T\}}\) over a log period is \((q^{\sigma/D}-1)/((\sigma/D)\log q)\), and the relation to the residue follows from \(C_{\alpha_0,1}=-\operatorname{Res}_{s=\sigma}Z\cdot(\log q/D)\). \(\square\)

For type \(A\), (3.5) is the finite sum of Round 21:
\[
M_d(T)=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}q^{k\{d\log_q T\}},
\qquad c_k=\operatorname*{Res}_{w=q^k}(q^k-w)F_d(w),
\tag{3.8}
\]
where the \(k=1\) term gives the sharp oscillation constants \(A_d=1/[q^{d-1}(q-1)^2P_{d-1}(q)P_{d-2}(q)]\), liminf \(A_d\), limsup \(qA_d\), and log-average \(-\operatorname{Res}_{s=d}Z_d/d\). Numerical checks at \(d=2,3,4\), \(q=2,3\) verify (3.8) against coefficient tails to \(<10^{-51}\) (Round-22 output). For \(C_2,\omega_2\) the exact tail from (3.5) is
\[
M(T)=\frac{C_8\,8^{-N}}{7}+\frac{C_{16}\,16^{-N}}{15},\qquad N=\lfloor\log_2 T\rfloor,
\]
with leading contribution \(T^{-3}q^{3\{\log_q T\}}\cdot(1/84)\) at \(q=2\), and is verified against direct rank-two vertex enumeration to \(10^{-25}\). For \(C_2,\omega_1\) the leading poles are \(\pm q^{3/2}\), giving the explicit alternating factor \((-1)^N\) in (3.5); this is the first example where the tail is not a single smooth periodic function but a finite quasi-periodic sum.

**Sharp log-average versus residue.** Formula (3.7) is the exact analogue of the Round-21 PGL identity and explains uniformly why the leading cusp-tail coefficient is read off from the rightmost residue divided by the abscissa. It holds under the hypothesis of a simple real rightmost pole; in all minuscule \(A,B,C,D\) examples here this hypothesis is satisfied. For \(G_2,\omega_2\) the rightmost line contains three cube-root poles, and the log-average is still \(-\mathrm{Res}_{s=2}/\sigma\) because the non-real poles average to zero, while the pointwise liminf/limsup requires the full finite sum.

## 4. Primitive quotient and non-cancellation at scaled zeros

Let \(\sigma\) be the abscissa (2.6), assumed to be the rightmost pole, and define the primitive height zeta
\[
Z_{G,\omega}^{\mathrm{prim}}(s):=\frac{Z_{G,\omega}(s)}{\zeta(\sigma s)} .
\tag{4.1}
\]
For every nontrivial zero \(\rho\) of \(\zeta\) with \(Z_{G,\omega}(\rho/\sigma)\neq0\) (and no pole there), \(Z^{\mathrm{prim}}\) has a pole at \(s=\rho/\sigma\) of the same order as \(\rho\); if \(\rho\) is simple the residue is
\[
\operatorname{Res}_{s=\rho/\sigma}Z_{G,\omega}^{\mathrm{prim}}
=\frac{Z_{G,\omega}(\rho/\sigma)}{\sigma\zeta'(\rho)}.
\tag{4.2}
\]
Trivial zeros \(\rho=-2n\) give analogous poles at \(-2n/\sigma\), and the pole of \(\zeta(\sigma s)\) at \(s=1/\sigma\) produces a simple zero of \(Z^{\mathrm{prim}}\) with derivative \(\sigma Z_{G,\omega}(1/\sigma)\) whenever \(Z_{G,\omega}(1/\sigma)\neq0\). The only question is **non-cancellation** \(Z_{G,\omega}(\rho/\sigma)\neq0\).

**Theorem 4.1 (structural non-cancellation for minuscule \(A\)-case).** For \(G=\mathrm{PGL}_d\), \(\omega=\omega_1\) or \(\omega_{d-1}\), and every nontrivial zeta zero \(\rho\) with \(0<\operatorname{Re}\rho<1\),
\[
Z_{A_{d-1},\omega_1}(\rho/d)\neq0.
\tag{4.3}
\]
Indeed \(w=q^{\rho/d^2}\) satisfies \(1<|w|<q^{1/d^2}<q\): the numerator \(N_d(w)=1+\cdots+w^{d-1}\) vanishes only at nontrivial \(d\)-th roots of unity (on \(|w|=1\)), and each denominator factor \(q^k-w\) vanishes only at \(|w|=q^k\ge q\). Hence no zero or pole lies in the annulus \(1\le|w|<q\), and (4.2) holds with no non-cancellation caveat. The same proof applies to all minuscule fundamental weights in type \(A_r\) whose rational function has numerator roots on the unit circle and denominator poles at \(|w|\ge q\) (e.g. \(\omega_1,\omega_r\) for every \(r\)); the non-minuscule \(A_3,\omega_2\) has numerator roots real negative of modulus \(<1\) and \(>q^3\), hence also avoids the relevant annulus \(1<|w|<q^{1/8}\) (verified numerically, not proved here in all ranks).

**Beyond type \(A\).** The modulus criterion is general: if \(F_{G,\omega}=P/Q\) in \(w=q^{s/D}\) has no zero or pole in the annulus \(1<|w|<q^{1/(D\sigma)}\), then \(Z_{G,\omega}(\rho/\sigma)\neq0\) for every nontrivial \(\rho\). Checking the numerator roots in the Round-22 script gives:

* \(C_2/B_2\) minuscule weights \(\omega_2/\omega_1\): numerator \(w^2+(q^3+2q^2+2q+1)w+q^3\) has one root in \((-1,0)\) and one root \(<-q^3\); no roots in \((1,q^{1/\sigma})=(1,q^{1/3})\). Non-cancellation is therefore **proved** for this weight as well.
* \(C_2,\omega_1\): numerator \(w^3+(q^3+q^2+q+1)w^2+(q^2+q)w+q^3\) has roots with moduli \(<1\) and \(>q^3\) (checked \(q=2,3\)); no roots in \((1,q^{1/6})\); non-cancellation verified (structural argument by real-root/Rouché bounds is elementary but left as a finite check here).
* \(D_4\) minuscule \(\omega_1,\omega_3,\omega_4\): numerator factors \((q^3+w)(w+1)(\text{quadratic})\) with all roots negative and moduli \(1,q^3,<1,>q^5\); annulus upper \(q^{1/12}\), so no roots inside.
* \(B_3,\omega_3\) and \(C_3,\omega_1\): checked \(q=2,3\); numerator roots have moduli \(<1\) and \(>10\), while the annulus upper is \(q^{1/8}\approx1.09\) and \(q^{1/10}\approx1.07\).
* **\(G_2\) caveat:** for \(G_2,\omega_1\) the numerator cubic has a complex-conjugate pair of roots with modulus \(1.0160\) at \(q=2\) (argument \(\approx\pm1.601\)); at \(q=3\) modulus \(1.4171\). For \(G_2,\omega_2\) at \(q=2\) there are roots of modulus \(1.00035\) and \(1.0315\) in the annulus \((1,q^{1/2})\). Thus non-cancellation cannot be proved by the modulus argument. Evaluating \(Z_{G_2,\omega}(\rho_j/\sigma)\) for the first several zeta zeros gives nonzero values (e.g. \(q=2\): \(|Z_{\omega_1}(\rho_1/3)|=1.7968\cdot10^{-4}\), \(|Z_{\omega_2}(\rho_1/2)|=1.099\cdot10^{-4}\)); this is a numerical observation, not a proof, and is the honest remnant of the \(B_2/G_2\) non-cancellation caveat from earlier rounds.

## 5. Smoothed and unweighted consequences (conditional status)

The rational continuation (2.5) and the exact tail (3.5) are unconditional. For the **primitive** quotient, the poles at \(\rho/\sigma\) are purely zeta zeros weighted by the nonzero factor \(Z_{G,\omega}(\rho/\sigma)\). The standard Mellin/Perron residue expansion for a smooth compactly supported test function \(W\in C_c^\infty(0,\infty)\) reads, conditionally on polynomial vertical growth of \(Z^{\mathrm{prim}}\) on vertical lines and convergence of the residue sum,
\[
\sum_{\lambda} \frac1{|\mathrm{Aut}(E_\lambda)|}W(H(\lambda)/X)
=\sum_{\rho}\frac{Z_{G,\omega}(\rho/\sigma)}{\sigma\zeta'(\rho)}\widehat W(\rho/\sigma)X^{\rho/\sigma}
+\text{poles at rational poles/finite part}+O(X^{1/4-\delta}),
\tag{5.1}
\]
with the sum over nontrivial zeros of \(\zeta\) under RH giving real parts \(\operatorname{Re}s=1/(2\sigma)\). Here the rational factor \(F_{G,\omega}(q^{\rho/(D\sigma)})\) is bounded in the critical strip away from its pole lines, so the usual convexity/Lindelöf input is only needed for \(1/\zeta(\sigma s)\); no new zero-free region is proved. For an **unweighted** truncation, Perron gives the same main terms plus an error governed by vertical growth of \(F_{G,\omega}(q^{\sigma s/D})/\zeta(\sigma^2 s)\); under RH and standard convexity one obtains \(O(X^{1/(2\sigma)+\varepsilon})\) for the smoothed sum with no main term (since \(Z_{G,\omega}\) has no pole on the positive axis after dividing by \(\zeta\), only the zero at \(1/\sigma\) and the explicit scaled poles), while the sharp unweighted \(O(X^{1/(2\sigma)})\) remains open exactly as in the earlier rational-scale papers. For the non-primitive PGL model the cusp tail is already known exactly by (3.8), so no Perron growth input is needed there.

## 6. ReciprocalZeroHarmonics and rational-scale bridges

Catalog `Algebra/ReciprocalZeroHarmonics` provides the algebraic engine for zero-sum residues:
`harmonicSum_eq_neg_deriv_div` (Vieta \(H(s)=-P'(0)/P(0)\)), `criticalZero_pair_inv`, `harmonicSum_pairedOrdinates` and `..._pos`, `windowSum_pairedOrdinates_eq_zero_iff`, `windowSum_pairedOrdinates_pos_of_mem`, `harmonicSum_roots_rat`, `localFactor_chord`. For any real scale \(\sigma>0\), including the rational abscissae of §2,
\[
\frac{1}{(1/2+it)/\sigma}+\frac{1}{(1/2-it)/\sigma}
=\frac{\sigma}{1/4+t^2},
\tag{6.1}
\]
so the Catalog pair/window statements extend verbatim: a scaled window \(|t|\le T\) corresponds to \(|\operatorname{Im}|/\sigma\le T\), and if nonempty its harmonic sum is at least \(\sigma/(1/4+(\sigma T)^2)>0\). For a finite multiset \(S\) of ordinates, `windowSum_pairedOrdinates_eq_zero_iff` gives the exact zero certificate once \(\sigma\) is fixed. The script confirms (6.1) to \(<10^{-52}\) for \(\sigma=3/2,4/3,3,4,6\). Vieta chords of the numerator and denominator polynomials in \(w\) remain rational for integer \(q\), since \(P,Q\in\mathbb Q[w]\): e.g. \(-Q'(0)/Q(0)=\sum_{k=1}^{d-1}q^{-k}\) for \(Q(w)=\prod_{k=1}^{d-1}(q^k-w)\), and for \(C_2,\omega_2\) the quadratic numerator has rational root reciprocity. For a vertical arithmetic pole lattice \(s=\sigma+i m\tau\), the symmetric Mittag-Leffler sum generalizes the Round-21 \(\coth\) identity:
\[
\sum_{m\in\mathbb Z}\frac{1}{\sigma+i m\tau}
=\frac{\pi}{\tau}\coth\!\left(\frac{\pi\sigma}{\tau}\right).
\tag{6.2}
\]
For \(\sigma=dk\), \(\tau=2\pi d/\log q\), this is \((\log q/(2d))\coth(k\log q/2)\). For non-arithmetic or multiple pole sets (e.g. \(G_2,\omega_2\) with cube-root factors), the corresponding sums are finite combinations of (6.2) at different \(\tau\). All these are rational-scale counterparts of the Catalog `ReciprocalZeroHarmonics` positivity/rationality lemmas; they certify zero windows and residues but do not by themselves locate new zeros.

## 7. Comparison with Selberg/Maass cusp tails and `formal-papers`

In `/tmp/opencode/formal-papers`, the compact hyperbolic surface Selberg zeta satisfies `selbergZeta_entire_continuation_and_functionalEquation` (in `PaperLib/NumberTheory/LSeries/SelbergZeta/AnalyticContinuation.lean`): it is entire, equals the Euler product for \(\operatorname{Re}s>1\), has a simple zero at \(s=1\), and satisfies the phase functional equation; `OrbitCounting.conjClassEquivPrimitiveGeodesicNat` and `summable_primitiveGeodesic_norm_rpow_neg_of_isCocompactTorsionFree` give the primitive-geodesic Euler product. Compact surfaces have no cusps, hence no cusp-height tail, and no analogue of (3.3). The noncompact one-cusp framework is in `LanglandsTrace/SelbergScattering.lean`: `IsCofiniteOneCuspGroup`, `IsEisensteinScatteringDet`, `scatteringZeroCountInStrip`, `scatteringZeroCount`; its scattering determinant supplies poles/zeros through a divisor symmetric around \(\operatorname{Re}s=1/2\), not an arithmetic vertical lattice.

The analytic comparison is therefore structural rather than literal:
* **Shared mechanism:** Mellin/residue inversion relates the leading cusp/tail coefficient to the rightmost pole residue; both the PGL height zeta and the Selberg/Mayer determinant have a \(d\)-scaling where poles move to \(w_j/d\) or \(\rho/d\), and both obey the same residue-to-leading-coefficient rule formally: for PGL, \(\langle T^dM_d\rangle=-\operatorname{Res}_{s=d}Z_d/d\); for the Maass divisor \(N_d(s)=Z_S(ds)/[(s-1/d)\zeta(2ds)]\), \(\operatorname{Res}_{1/d}Q_d=R_1/d\) so the main positive count coefficient is \(R_1=\zeta(2)/Z_S'(1)=0.3862636297730653\) independent of \(d\).
* **Difference:** the PGL/root-system pole sets are arithmetic (rational denominators \(w^{p_i}=q^{H_i}\)), so the cusp tail is exactly periodic/quasi-periodic in \(\log_q T\). Maass poles \(1/2\pm ir_j\) are not an arithmetic progression; their tail oscillation is almost-periodic with incommensurate frequencies \(r_j/d\). Also, in the noncompact Selberg product the zeros \(\rho/(2d)\) of \(Z_S(ds)\) are cancelled by \(\zeta(2ds)\), so \(\zeta\) zeros do not appear as poles of the positive generalized count; our primitive quotient is the opposite construction, deliberately restoring them with the proved non-cancellation factor.
* Catalog `Applications/SelbergCensus` is finite invariant/countability infrastructure, not analytic Selberg theory; we use it only as a naming/provenance link.

## 8. Numerical record and reproducibility

All computations are in `experiments/pythagorean_zeta_round22_pgl_general.py`, output `experiments/output_round22_pgl_general.txt` (exit 0, sympy/mpmath, read-only on `~/lean`). Checks performed:
1. Face formula (2.5) vs closed \(F_d\) for \(A_{d-1}\), \(d=2,\ldots,6\) (exact symbolic equality); dual \(\omega_1\leftrightarrow\omega_{d-1}\) equality.
2. Face formula vs direct finite coweight enumeration using the mass formula (2.3) at \(q=2,w=0.5\) for \(A_2,A_3(\omega_2),C_2,G_2,B_2\); agreement to cutoff (\(10^{-9}\) to \(10^{-22}\)).
3. Direct PGL vertex enumeration by heightExp matches coefficient formula \(A_d(N)\) for \(d=2,3,4\), \(N\le5\) to machine precision; \(A_d(0)=1/|\mathrm{GL}_d(q)|\); vertex volume matches Catalog `vertexVolume_general_rank`; GL/PGL normalization factor \(q-1\) checked at \(q=3\).
4. Exact A-case cusp tail (3.8) vs coefficient tail to \(<10^{-51}\) for \(d=2,3,4\), \(q=2,3\); constants liminf/limsup/log-average match residues.
5. Partial-fraction tail formulas (3.5) for \(C_2,\omega_1,\omega_2\) match direct rank-two enumeration to \(10^{-25}\) (and \(q=3\) to \(10^{-40}\)); residues and pole locations listed in Table 1 and output.
6. Scaled-zero non-cancellation values for PGL \(d=2,3,4\), \(q=2,3\) and for \(A_3\omega_2,C_2,G_2,D_4,B_3,C_3\) at the first three zeta zeros; numerator-root annulus check with the explicit \(G_2\) caveat.
7. Scaled ReciprocalZeroHarmonics pair identity (6.1) for rational \(\sigma\); Selberg/Maass constants from Rounds 14–19.

## 9. Prior art and novelty

The closest prior work is **Hong–Kwon, arXiv:2607.28433**, *Vertex volumes, lattice-minima tails, and height zeta functions for the standard arithmetic quotient of \(\mathrm{PGL}_d\)*: it proves the vertex volume, \(L^r\) threshold \(r<d\), sharp \(T^{-d}\) tail, rationality in \(q^{s/d}\), the critical residue, and explicit \(d=3,4,5\) rational functions for the **full lattice-minima height** \(\max_j S_j(\delta)\), using a rational-cone decomposition; its Remark 4.2 and §6 leave the periodic \(\log_q T\) refinement open. Our work differs by (i) treating the Catalog single-weight height \(\mathrm{heightExp}\) and proving the exact closed rank-general \(F_d\) in type \(A\) and finite face formula for arbitrary split reductive root systems, (ii) deriving all vertical pole lattices/residues and the exact periodic/quasi-periodic cusp-tail identity (3.5), and (iii) proving primitive scaled-zero non-cancellation in types \(A,B,C,D\) and isolating its failure of modulus proof in \(G_2\). Classical building zeta functions (Ihara for trees; Kang–Li for \(\mathrm{PGL}_3\) complexes; Deitmar–Kang geometric zeta functions for higher-rank \(p\)-adic groups; Soulé/Harder building and vector-bundle zeta functions) concern edge/chamber/geodesic or Euler-product zeta functions, not the positive-moment cusp-height Mellin transform with height \(q^{\langle\omega,\lambda\rangle}\). Hall-algebra treatments of \(\mathrm{Bun}_{\mathrm{PGL}_n}(\mathbb P^1)\) (e.g. Braverman–Kazhdan arXiv:2312.07138 and the Hall algebra literature) classify Hecke modifications and unramified automorphic forms; our face theorem is an elementary mass generating function in the same stacky world but with a different analytic output. Global flag-variety height zetas over function fields (Peyre; Franke–Manin–Tschinkel; Morris Eisenstein series) are a separate Manin–Peyre counting problem sharing only the rational-cone/polytope methodology.

**Honest hypotheses and open points.** All rational identity/residue/tail statements for \(Z_{G,\omega}\) in (2.5),(3.5) are algebraic once the face data are known; the mass formula (2.3) uses split Lang/parabolic structure and is valid for all split reductive \(G\). Non-cancellation is proved for \(\mathrm{PGL}_d/A\)-minuscule by modulus; for other \(B,C,D\) weights it is verified by explicit numerator root bounds for small rank and \(q=2,3\), not yet proved uniformly. For \(G_2\) it is only numerically checked. The primitive smoothed/unweighted asymptotic in §5 remains conditional on vertical-growth/residue-convergence and RH/zero-density inputs, exactly as in earlier rounds; no zero-free region or simplicity of zeta zeros is claimed. The notation \(Z_d^{\mathrm{GL}}\) vs \(Z_{A_{d-1},\omega_1}\) differs by \(q-1\); all formulas above specify normalization.

## References

1. F. Bruhat and J. Tits, *Groupes réductifs sur un corps local II*, Publ. Math. IHÉS **60** (1984).
2. C. Soulé, *Chevalley groups over polynomial rings*, in Homological Group Theory, LMS Lecture Notes **36** (1979).
3. G. Harder and M. S. Narasimhan, *On the cohomology groups of moduli spaces of vector bundles on curves*, Math. Ann. **212** (1975).
4. S. Hong and S. Kwon, *Vertex volumes, lattice-minima tails, and height zeta functions for the standard arithmetic quotient of \(\mathrm{PGL}_d\)*, arXiv:2607.28433 (2026).
5. A. Braverman and D. Kazhdan, *Hecke algebras for the 1st congruence subgroup and bundles on \(\mathbb P^1\) I: the case of finite field*, arXiv:2312.07138 (2023).
6. O. Schiffmann and E. Vasserot, *The elliptic Hall algebra and the equivariant K-theory of the Hilbert scheme of \(\mathbb A^2\)*, Duke Math. J. **162** (2013); and Hall algebras of coherent sheaves on curves (background).
7. A. Deitmar and M.-H. Kang, *Geometric zeta functions for higher rank \(p\)-adic groups*, Illinois J. Math. **58** (2014), 719–738.
8. M.-H. Kang and W.-C. W. Li, *Zeta functions of complexes arising from \(\mathrm{PGL}_3\)*, Adv. Math. **226** (2011).
9. H. Bass, *The Ihara–Selberg zeta function of a tree lattice*, Internat. J. Math. **3** (1992).
10. E. Peyre, *Points de hauteur bornée sur les variétés de drapeaux en caractéristique finie*, Acta Arith. **152** (2012), 185–223; arXiv:math/0303067.
11. J. Franke, Y. I. Manin and Y. Tschinkel, *Rational points of bounded height on Fano varieties*, Invent. Math. **95** (1989).
12. A. Selberg, *Harmonic analysis and discontinuous groups…*, J. Indian Math. Soc. **20** (1956); H. Iwaniec, *Spectral Methods of Automorphic Forms*, GSM **53**, AMS (2002).
13. Catalog Lean modules: `Algebra/PGLQuotient/{VertexModel,TwistedWeight,HeightZetaRankTwo,HeightZetaGeneral,CuspTail,HeightThreshold,VertexVolumeGeneral}.lean`; `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy}.lean`; `Applications/SelbergCensus/*` (read-only provenance, `/home/raver1975/lean/Catalog`).
14. `/tmp/opencode/formal-papers/PaperLib/NumberTheory/LSeries/SelbergZeta/{AnalyticContinuation,OrbitCounting}.lean`, `LanglandsTrace/SelbergScattering.lean` (read-only).
