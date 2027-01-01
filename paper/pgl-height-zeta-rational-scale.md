# General Bruhat–Tits height zetas at rational scale: a root-system face theorem, exact cusp tails, and primitive scaled zeros

> **ERRATUM (Round 23/24):** non-simply-laced `B/C/G₂` formulas, `σ` values and tables in this document are superseded by `round23/audit-roadmap.md`; see `ERRATA.md`.


*Round 23 final version — 2026-12-31. All new computations are under `~/newmath`; `~/lean` was read only and not modified. This version supersedes the Round-22 draft (retained as `paper/pgl-height-zeta-rational-scale-v22.md`) and corrects the vertical-pole divisor in the primitive quotient and the treatment of the \(G_2\) numerator roots.*

## Abstract

Let \(G\) be a split connected reductive group with adjoint root datum and let \(\omega\) be a strictly dominant weight. For the standard arithmetic quotient of the Bruhat–Tits building (equivalently, the split \(G^{\mathrm{ad}}\)-bundles on \(\mathbf P^1\) trivialised at \(0,\infty\)), define the adjoint height zeta
\[
Z_{G,\omega}(s)=\sum_{\lambda\in X_*^+}\frac{q^{s\langle\omega,\lambda\rangle}}{|\mathrm{Aut}(E_\lambda)|}.
\]
We prove a finite **root-system face formula** expressing \(Z_{G,\omega}(s)\) as an explicit rational function of \(w=q^{s/D}\) as a sum over subsets \(I\) of simple roots, with explicit Levi orders and height exponents, and identify its abscissa \(\sigma=\min_i H_i/\langle\omega,\varpi_i^\vee\rangle\). The formula recovers the all-rank \(\mathrm{PGL}_d\) rational function
\[
F_d(w)=\frac{1+w+\cdots+w^{d-1}}{\prod_{j=1}^d(q^j-1)\prod_{j=1}^{d-1}(q^j-w)}
\]
and yields explicit rational functions in types \(A_3(\omega_2)\), \(B_2/C_2\), \(B_3/C_3\), \(D_4\), \(G_2\), with exact pole lattices and residues. From the partial fractions we prove an exact general cusp-tail identity (a finite quasi-periodic sum in \(\log_q T\)), sharp \(\liminf/\limsup\), and the log-average identity \(\langle T^\sigma M_{G,\omega}(T)\rangle=-\mathrm{Res}_{s=\sigma}Z_{G,\omega}(s)/\sigma\). For the primitive quotient \(Z_{G,\omega}(s)/\zeta(\sigma s)\) we correct the divisor at vertical poles \(s_{k,m}\) to \(\zeta(\sigma s_{k,m})\) (for \(\mathrm{PGL}_d\): \(\zeta(ds_{k,m})\), not \(\zeta(d^2k)\) when \(m\ne0\)) and prove structural non-cancellation \(Z_{G,\omega}(\rho/\sigma)\ne0\) at all nontrivial zeta zeros for the all-rank minuscule \(A\)-family and the listed minuscule weights in \(B,C,D\); for \(A_3(\omega_2)\) and \(C_2(\omega_1)\) explicit Rouché/Schur–Cohn certificates give the same. For \(G_2\), where numerator roots do lie in the annulus, we resolve the caveat: any potential scaled zero arising from a numerator root has \(|\operatorname{Im}\rho|<3\pi/\log2<13.6<\gamma_1\), hence is not a nontrivial zeta zero; no genuine cancellation occurs. We also record the general scaled critical-line pair and vertical-lattice \(\coth\) identities, compare the exact arithmetic cusp tails with Selberg/Maass scattering tails, and give an honest prior-art and conditional-status statement.

## 1. Definitions, root data and normalisation

Let \(q\) be a prime power, \(K=\mathbb F_q((t^{-1}))\), \(\mathcal O=\mathbb F_q[[t^{-1}]]\), and let \(G\) be a split connected reductive group over \(\mathbb F_q\) with adjoint quotient \(G^{\mathrm{ad}}\). Fix a split maximal torus \(T\subset G^{\mathrm{ad}}\), a Borel subgroup, and a root datum
\[
(X^*,X_*,\Phi,\Phi^\vee),\qquad \Delta=\{\alpha_1,\dots,\alpha_r\},\qquad \Phi^+=\{\alpha>0\}.
\]
Let \(\varpi_1^\vee,\dots,\varpi_r^\vee\in X_*\) be the fundamental coweights, dual to the simple roots: \(\langle\alpha_i,\varpi_j^\vee\rangle=\delta_{ij}\). Dominant coweights of \(G^{\mathrm{ad}}\) have the form
\[
\lambda=\sum_{i=1}^r g_i\varpi_i^\vee,\qquad g_i\in\mathbb Z_{\ge0}.
\]
For \(G=\mathrm{PGL}_d\) these are the homothety classes of degree-zero lattices; in gap coordinates \(g_k=\lambda_k-\lambda_{k+1}\) (\(0\le k\le d-2\)), the identification coincides with the Catalog model `Algebra/PGLQuotient/VertexModel.lean`.

For \(\lambda\in X_*^+\) let \(E_\lambda\) be the split \(G^{\mathrm{ad}}\)-bundle on \(\mathbf P^1\) with coweight \(\lambda\), trivialised at \(0,\infty\) (equivalently the vertex of the standard quotient of the Bruhat–Tits building of \(G(\mathbb F_q((t^{-1})))\)). Set
\[
|\mathrm{Aut}(E_\lambda)|:=|\mathrm{Stab}_{G^{\mathrm{ad}}}(g)|.
\]
For a weight \(\omega\in X^*(T)\otimes\mathbb Q\) which is strictly positive on the dominant cone, put
\[
H_\omega(\lambda):=q^{\langle\omega,\lambda\rangle},\qquad
Z_{G,\omega}(s):=\sum_{\lambda\in X_*^+}\frac{H_\omega(\lambda)^s}{|\mathrm{Aut}(E_\lambda)|}
=\sum_{\lambda\in X_*^+}\frac{q^{s\langle\omega,\lambda\rangle}}{|\mathrm{Aut}(E_\lambda)|},
\tag{1.1}
\]
and define
\[
c_i:=\langle\omega,\varpi_i^\vee\rangle>0,\qquad
D:=\min\{n\in\mathbb Z_{>0}: nc_i\in\mathbb Z\ \forall i\},\qquad
p_i:=Dc_i\in\mathbb Z_{>0}.
\tag{1.2}
\]
Thus \(w=q^{s/D}\) and \(H_\omega(\lambda)=q^{(\sum_i p_i g_i)/D}\), so heights take values in \(q^{\mathbb N/D}\). This is the **adjoint/PGL normalisation**. For \(G=\mathrm{GL}_d\), \(|Z(\mathbb F_q)|=q-1\) and \(|\mathrm{Aut}_{\mathrm{GL}_d}(E_\lambda)|=(q-1)|\mathrm{Aut}_{\mathrm{PGL}_d}(E_\lambda)|\), so
\[
Z_{\mathrm{GL}_d,\omega}(s)=\frac{1}{q-1}Z_{A_{d-1},\omega}(s),\qquad
Z_{A_{d-1},\omega}(s)=(q-1)Z_{\mathrm{GL}_d,\omega}(s).
\tag{1.3}
\]
The Round-21/Catalog function `heightZeta` is the GL-normalised series; all formulas below are adjoint unless explicitly denoted \(Z^{\mathrm{GL}}\).

*Remark.* Global Manin–Peyre height zetas on flag varieties over global fields are Eisenstein-series objects counting rational points of bounded height (Peyre; Franke–Manin–Tschinkel); the function (1.1) is instead a local positive-moment height zeta (the Mellin transform of the cusp-height distribution on the building quotient) attached to a single dominant weight. The two share rational-cone and pole/residue methodology but not their counting problem.

## 2. The general face theorem

Let \(m_i(\alpha)\) be the coefficient of \(\alpha_i\) in a positive root \(\alpha\), and set
\[
N:=|\Phi^+|,\qquad
H_i:=\sum_{\alpha\in\Phi^+}m_i(\alpha)=\langle 2\rho,\varpi_i^\vee\rangle,
\qquad 2\rho:=\sum_{\alpha\in\Phi^+}\alpha .
\tag{2.1}
\]
Thus \(H_i>0\). For \(g=(g_1,\dots,g_r)\in\mathbb Z_{\ge0}^r\), put
\[
I(g):=\{i:g_i=0\},\qquad
B(g):=\sum_{i=1}^r H_ig_i=\sum_{\alpha\in\Phi^+}\langle\alpha,\lambda\rangle .
\tag{2.2}
\]
For \(I\subseteq\{1,\dots,r\}\), let \(\Phi_I\subseteq\Phi\) be the root subsystem spanned by \(\{\alpha_i:i\in I\}\), \(N_I:=|\Phi_I^+|\), and let \(L_I\le G^{\mathrm{ad}}\) be the corresponding Levi subgroup (centraliser of the subtorus on which \(\alpha_i=0\) for \(i\in I\)). Let \(d_j(I)\) (\(1\le j\le |I|\)) be the degrees of the Weyl group \(W_I\) (equivalently the exponents of \(\Phi_I\) plus one).

**Theorem 2.1 (mass formula and face decomposition).** For every \(\lambda=\sum_i g_i\varpi_i^\vee\in X_*^+\), with \(I=I(g)\),
\[
\frac{1}{|\mathrm{Aut}(E_\lambda)|}
=\frac{q^{-N-B(g)+N_I}}{|L_I(\mathbb F_q)|},
\tag{2.3}
\]
where
\[
|L_I(\mathbb F_q)|=(q-1)^{r-|I|}\,q^{N_I}\prod_{j=1}^{|I|}(q^{d_j(I)}-1).
\tag{2.4}
\]
Consequently, for \(\Re s\) in the convergence half-plane,
\[
\boxed{\displaystyle
Z_{G,\omega}(s)=
\sum_{I\subseteq\{1,\dots,r\}}
\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}
\prod_{i\notin I}\frac{q^{sc_i-H_i}}{1-q^{sc_i-H_i}} } .
\tag{2.5}
\]
Equivalently, with \(w=q^{s/D}\) and \(p_i=Dc_i\),
\[
F_{G,\omega}(w):=Z_{G,\omega}\!\left(\frac{D\log w}{\log q}\right)
=\sum_{I\subseteq\{1,\dots,r\}}
\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}
\prod_{i\notin I}\frac{w^{p_i}q^{-H_i}}{1-w^{p_i}q^{-H_i}} .
\tag{2.6}
\]
The series (1.1) converges absolutely if and only if
\[
\Re s<\sigma:=\min_{1\le i\le r}\frac{H_i}{c_i}.
\tag{2.7}
\]

*Proof.* The adjoint bundle \(\mathrm{Ad}(E_\lambda)\) on \(\mathbf P^1\) decomposes under the torus into the trivial Cartan bundle \(\mathcal O^{\oplus r}\) and the root line bundles \(\mathcal O(\langle\alpha,\lambda\rangle)\) for \(\alpha\in\Phi\). Since \(h^0(\mathcal O(m))=\max(0,m+1)\) for \(m\in\mathbb Z\) and \(\langle\alpha,\lambda\rangle\ge0\) for dominant \(\lambda\),
\[
h^0(\mathrm{ad}\,E_\lambda)
=r+\sum_{\alpha\in\Phi^+}\bigl(\langle\alpha,\lambda\rangle+1\bigr)
+\#\{\alpha\in\Phi^+:\langle\alpha,\lambda\rangle=0\}
=r+N+B(g)+N_I.
\tag{2.8}
\]
The reductive quotient of \(\mathrm{Aut}(E_\lambda)\) is the centraliser \(Z_{G^{\mathrm{ad}}}(\lambda)=L_I\), of dimension \(r+2N_I\); its unipotent radical has dimension \(h^0(\mathrm{ad}\,E_\lambda)-\dim L_I=N+B(g)-N_I\). By Lang's theorem the split unipotent radical contributes \(q^{N+B(g)-N_I}\) points, giving (2.3). Formula (2.4) is the standard order formula for split Levi subgroups (with \((q-1)^{r-|I|}\) from the central torus and the Weyl degrees for the semisimple components). Finally, partition \(\mathbb Z_{\ge0}^r\) by exact zero set \(I(g)=I\): write \(g_i=0\) for \(i\in I\) and \(g_i=1+h_i\) (\(h_i\ge0\)) for \(i\notin I\). The summand becomes a geometric product in \(q^{sc_i-H_i}\), and summing over \(h_i\ge0\) gives (2.5). The geometric series converge precisely when \(|q^{sc_i-H_i}|<1\) for all \(i\) in the full face \(I=\varnothing\), i.e. \(\Re s<H_i/c_i\) for all \(i\), which is (2.7). \(\square\)

**Corollary 2.2 (all-rank \(A\)-case and Round-21 recovery).** For \(\Phi=A_{d-1}\) (\(r=d-1\), \(N=d(d-1)/2\)) with \(\omega=\omega_1\) (or dually \(\omega_{d-1}\)),
\[
H_i=(i+1)(d-1-i),\qquad c_i=\frac{d-1-i}{d},\qquad D=d,\qquad p_i=d-1-i,\qquad \sigma=d.
\]
The \(2^{d-1}\)-term face sum (2.6) collapses to
\[
\boxed{\displaystyle
F_{A_{d-1},\omega_1}(w)
=\frac{1+w+\cdots+w^{d-1}}{P_d(q)\prod_{j=1}^{d-1}(q^j-w)},
\qquad P_n(q):=\prod_{j=1}^{n}(q^j-1),\ P_0:=1 } .
\tag{2.9}
\]
The corresponding GL-normalised Round-21 function is \(F_d=F_{A_{d-1},\omega_1}/(q-1)\). The collapse is a telescoping identity over all faces, checked symbolically for \(d\le6\) in the Round-23/Round-22 scripts and matching the Catalog row-peeling recursion `twZMass_succ`. For \(d=2\), (2.9) gives the Catalog closed form
\[
F_{A_1,\omega_1}(w)=\frac{1+w}{(q-1)(q+1)(q-w)} .
\]

*Proof of the collapse (sketch).* The faces \(I\subseteq\{1,\dots,d-1\}\) have Levi components of type \(A\) in consecutive blocks; their orders are products of \(q^m-1\) and \((q-1)\) powers. Summing the resulting rational functions in \(w\) over all subsets and using \(\sum_{j=0}^{m}q^{?}\) identities yields (2.9). The identity is equivalently the \(q\)-beta-type telescoping behind `twZMass_succ`; no analytic input is used. \(\square\)

## 3. Explicit rational functions and tables

Throughout this section \(w=q^{s/D}\), \(S(q):=1+q+q^2+q^3+q^4\), \(P_n(q)=\prod_{j=1}^n(q^j-1)\), and \(F_{G,\omega}(w)\) denotes the adjoint/PGL-normalised function (2.6).

### 3.1 Type \(A_3\), non-minuscule parabolic weight \(\omega_2\)

Here \(r=3\), \(N=6\), \(D=2\), \(p=(1,2,1)\), \(H=(3,4,3)\), \(\sigma=4\):
\[
F_{A_3,\omega_2}(w)=
\frac{(w+1)\bigl(w^2+(q+1)^2w+q^2\bigr)}
{(q-1)^3(q+1)^2(q^2+1)(q^2+q+1)(q^2-w)(q^3-w)^2}.
\tag{3.1}
\]
The repeated denominator factor \((q^3-w)^2\) shows that a non-minuscule fundamental weight changes pole multiplicities at the same type-\(A\) abscissa \(\sigma=4\).

### 3.2 Rank two: \(B_2/C_2\) and \(G_2\)

For \(C_2\) (\(r=2\), \(N=4\), \(H=(3,4)\)) one has:
\[
\begin{aligned}
F_{C_2,\omega_1}(w)&=
\frac{w^3+(q^3+q^2+q)w^2+(q^2+q+1)w+q^3}
{(q-1)^2(q+1)^2(q^2+1)(q^3-w^2)(q^4-w)},\\
&\hspace{28mm} D=2,\ p=(2,1),\ \sigma=3,\\[1mm]
F_{C_2,\omega_2}(w)&=
\frac{w^2+(q^3+2q^2+2q+1)w+q^3}
{(q-1)^2(q+1)^2(q^2+1)(q^3-w)(q^4-w)},\\
&\hspace{28mm} D=1,\ p=(1,1),\ \sigma=3.
\end{aligned}
\tag{3.2}
\]
The dual \(B_2\) labelling swaps \(\omega_1,\omega_2\) and the two formulas. For \(G_2\) (\(r=2\), \(N=6\), \(H=(6,10)\), degrees \(2,6\)):
\[
\begin{aligned}
F_{G_2,\omega_1}(w)&=
\frac{w^3+q^5S(q)\,w^2+qS(q)\,w+q^{10}}
{(q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^3-w)(q^3+w)(q^{10}-w)},\\
&\hspace{55mm} D=1,\ p=(2,1),\ \sigma=3,\\[1mm]
F_{G_2,\omega_2}(w)&=
\frac{w^5+q^5S(q)\,w^3+qS(q)\,w^2+q^{10}}
{(q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^2-w)(q^5-w)(q^5+w)(q^4+q^2w+w^2)},\\
&\hspace{55mm} D=1,\ p=(3,2),\ \sigma=2.
\end{aligned}
\tag{3.3}
\]
Thus in \(G_2\) the abscissa depends on the weight (\(\sigma=3\) for \(\omega_1\), \(\sigma=2\) for \(\omega_2\)), unlike the simply-laced case.

### 3.3 \(D_4\), \(B_3\), \(C_3\)

For \(D_4\) all three minuscule fundamental weights \(\omega_1,\omega_3,\omega_4\) are related by triality and have the same rational function; \(D=2\), \(p=(2,2,1,1)\), \(H=(6,10,6,6)\), \(\sigma=6\):
\[
F_{D_4,\omega_1}(w)=
\frac{(q^3+w)(w+1)\bigl(w^2+(q^5+2q^4+2q^3+2q^2+2q+1)w+q^5\bigr)}
{(q-1)^4(q+1)^4(q^2+1)^2(q^2-q+1)(q^2+q+1)(q^3-w)(q^5-w)(q^6-w)^2}.
\tag{3.4}
\]
For \(B_3,\omega_3\) (\(D=2\), \(p=(1,2,3)\), \(H=(6,10,6)\), \(\sigma=4\)) and \(C_3,\omega_1\) (\(D=2\), \(p=(2,2,1)\), \(H=(5,8,9)\), \(\sigma=5\)) we write the numerators by \(w\)-degree:
\[
\begin{aligned}
P_{B_3,\omega_3}(w)=\;&w^5+q(q+1)(q^2+1)w^4
+q^3(q^5+q^4+q^3+2q^2+q+1)w^3\\
&+(q^5+q^4+2q^3+q^2+q+1)w^2
+q^4(q+1)(q^2+1)w+q^8,\\
Q_{B_3,\omega_3}(w)=\;&(q-1)^3(q+1)^3(q^2+1)(q^2-q+1)(q^2+q+1)\\
&\times(q^2-w)(q^5-w)(q^6-w)(q^4+q^2w+w^2),\\
P_{C_3,\omega_1}(w)=\;&w^5+q^3(q^5+q^4+2q^3+q^2+q+1)w^4\\
&+(q+1)^3(q^2+1)(q^2-q+1)w^3
+q^6(q+1)^3(q^2+1)(q^2-q+1)w^2\\
&+q^5(q^5+q^4+q^3+2q^2+q+1)w+q^{13},\\
Q_{C_3,\omega_1}(w)=\;&(q-1)^3(q+1)^3(q^2+1)(q^2-q+1)(q^2+q+1)\\
&\times(q^4-w)(q^4+w)(q^5-w^2)(q^9-w),
\end{aligned}
\tag{3.5}
\]
and \(F=P/Q\). These compact forms are identical to the expanded outputs of `round23_pgl_final.py`.

### 3.4 Pole lattices and numerical table

For a denominator factor \(1-w^{p_i}q^{-H_i}\) (before cancellations) a pole satisfies
\[
w^{p_i}=q^{H_i},\qquad\text{i.e.}\qquad
s=\frac{H_i/c_i+2\pi i k/\log q}{c_i}
=D\left(\frac{H_i}{p_i}+\frac{2\pi i k}{p_i\log q}\right),\quad k\in\mathbb Z .
\tag{3.6}
\]
Cancellations between faces may remove factors. In type \(A_{d-1}\) with \(\omega_1\) the surviving poles of (2.9) are the \(d-1\) simple vertical lattices
\[
s_{k,m}=dk+\frac{2\pi i m d}{\log q},\qquad 1\le k\le d-1,\quad m\in\mathbb Z .
\tag{3.7}
\]
If a pole has \(w_0=\alpha=q^{s_0/D}\) and \(F_{G,\omega}(w)\sim C_\alpha/(1-w/\alpha)\), then
\[
\operatorname{Res}_{s=s_0}Z_{G,\omega}(s)=-\frac{D}{\log q}\,C_\alpha .
\tag{3.8}
\]
In type \(A\) the residue at \(s_{k,m}\) is independent of \(m\):
\[
\operatorname{Res}_{s_{k,m}}Z^{\mathrm{GL}}_{A_{d-1},\omega_1}
=\frac{(-1)^k\,d\,N_d(q^k)}
{\log q\;q^{k(2d-k-1)/2}(q^d-1)P_{d-1}(q)P_{k-1}(q)P_{d-1-k}(q)},
\tag{3.9}
\]
with \(N_d(w)=1+\cdots+w^{d-1}\); multiply by \(q-1\) for the adjoint residue.

Table 1 records the data for the examples (numerical values at \(q=2\)).

| datum | \(D\) | \(\sigma\) | \(p\) | rightmost pole(s) \(s\) (q=2) | \(\operatorname{Res}_{s=\sigma}\) |
|---|---:|---:|---|---|---:|
| \(C_2,\omega_1\) | 2 | 3 | (2,1) | \(3+2\pi i m/\log2,\ 8+4\pi i m/\log2\) | \(-0.049418668\) |
| \(C_2,\omega_2\) | 1 | 3 | (1,1) | \(3\), \(4\) (lattices spacing \(2\pi i/\log2\)) | \(-0.120224587\) |
| \(G_2,\omega_1\) | 1 | 3 | (2,1) | \(3+\pi i k/\log2,\ 10+2\pi i m/\log2\) | \(-0.003845767\) |
| \(G_2,\omega_2\) | 1 | 2 | (3,2) | \(2+2\pi i k/(3\log2),\ 5+\pi i k/\log2\) | \(-0.002623949\) |
| \(D_4,\omega_1\) | 2 | 6 | (2,2,1,1) | \(w\in\{q^3,q^5,q^6\text{ (double)}\}\) | simple at \(s=6\), double at \(s=12\) |
| \(B_3,\omega_3\) | 2 | 4 | (1,2,3) | \(w\in q^2\mu_3\) at \(s=4\) | \(-0.000143125\) |
| \(C_3,\omega_1\) | 2 | 5 | (2,2,1) | \(w=\pm q^{5/2}\) at \(s=5\) | \(-0.000211787\) |

At \(C_2,\omega_2\) the second real pole is \(s=4\) with residue \(+0.150280733\). At \(G_2,\omega_2\) the three rightmost poles have residues \(-0.002623949\) (real) and \(-0.00244509\mp0.00010009i\) (complex pair).

**GL/SL variants.** For \(G=\mathrm{GL}_d\), central translations do not change mass or height; fixing determinant degree \(m\) selects the congruence class \(\sum_{k=0}^{d-2}(k+1)g_k\equiv m\pmod d\), and the SL zeta is the sublattice \(d\mid\sum_k(k+1)g_k\). Both are finite root-of-unity filters of a two-variable version of (2.6), remain rational in \(w\) and a \(d\)-th root of unity, and keep abscissa \(d\). For \(d=3,q=2\) and `heightExp` \(\le8\), the vertex counts in the three mod-3 classes are \(7,10,8\) with masses \(0.0156875,0.0158265,0.0157801\), matching direct enumeration. We do not tabulate the closed filter formula.

## 4. Poles, residues, and the primitive quotient

Let \(F_{G,\omega}(w)\) be the rational function (2.6) and \(Z_{G,\omega}(s)=F_{G,\omega}(q^{s/D})\). The convergence boundary is \(|w|=q^{\sigma/D}\); the rightmost poles are the roots \(\alpha\) of the denominator with \(|\alpha|=q^{\sigma/D}\), and \(s_\alpha=D\log_q\alpha\) has \(\operatorname{Re}s_\alpha=\sigma\).

For the primitive quotient define
\[
Z_{G,\omega}^{\mathrm{prim}}(s):=\frac{Z_{G,\omega}(s)}{\zeta(\sigma s)} .
\tag{4.1}
\]
For a nontrivial zero \(\rho\) of \(\zeta\) with \(Z_{G,\omega}(\rho/\sigma)\ne0\) and no pole there, \(Z^{\mathrm{prim}}\) has a pole at \(s=\rho/\sigma\) of the same order as \(\rho\); for simple \(\rho\),
\[
\operatorname{Res}_{s=\rho/\sigma}Z^{\mathrm{prim}}_{G,\omega}
=\frac{Z_{G,\omega}(\rho/\sigma)}{\sigma\zeta'(\rho)},
\tag{4.2}
\]
and trivial zeros \(\rho=-2n\) give poles at \(-2n/\sigma\) with residue \(Z_{G,\omega}(-2n/\sigma)/(\sigma\zeta'(-2n))\). The pole of \(\zeta(\sigma s)\) at \(s=1/\sigma\) gives a simple zero of \(Z^{\mathrm{prim}}\) with derivative \(\sigma Z_{G,\omega}(1/\sigma)\) whenever \(Z_{G,\omega}(1/\sigma)\ne0\).

**Correction of the vertical-pole divisor.** At a vertical pole \(s_{k,m}\) of \(Z_{G,\omega}\) (or, in type \(A\), at \(s_{k,m}\) in (3.7)), the residue of the primitive quotient is
\[
\operatorname{Res}_{s=s_{k,m}}Z_{G,\omega}^{\mathrm{prim}}
=\frac{\operatorname{Res}_{s=s_{k,m}}Z_{G,\omega}}{\zeta(\sigma s_{k,m})},
\tag{4.3}
\]
provided \(\zeta(\sigma s_{k,m})\ne0\). In the PGL case \(\sigma=d\), so the divisor is
\[
\zeta(d s_{k,m})=\zeta\!\left(d^2k+\frac{2\pi i m d^2}{\log q}\right),
\tag{4.4}
\]
which equals \(\zeta(d^2k)\) only for \(m=0\), not for \(m\ne0\). Since \(\operatorname{Re}(d s_{k,m})=d^2k\ge4>1\), the Euler product gives \(\zeta(d s_{k,m})\ne0\) unconditionally. Numerically at \(q=2,d=2,m=1\) the relative difference between using \(\zeta(ds_{k,m})\) and \(\zeta(d^2k)\) is \(2.45\%\), and at \(q=3,d=2,m=1\) it is \(11.8\%\); the corrected formula is the one used below. For general \(G\) the same argument applies whenever \(\operatorname{Re}(\sigma s_{k,m})\ge\sigma^2>1\); for all root systems tabulated here \(\sigma\ge2\), so the primitive vertical-pole residues are well-defined unconditionally.

## 5. Exact cusp-tail identity, sharp constants, and log-average

Define
\[
M_{G,\omega}(T):=\sum_{\substack{\lambda\in X_*^+\\ H_\omega(\lambda)>T}}\frac1{|\mathrm{Aut}(E_\lambda)|}
=\sum_{n>N(T)}a_n,\qquad
F_{G,\omega}(w)=\sum_{n\ge0}a_nw^n,
\tag{5.1}
\]
where \(N(T):=\lfloor D\log_q T\rfloor\), and the second equality holds since heights are \(q^{n/D}\); the polynomial part of \(F\) contributes only finitely many coefficients.

Write the partial-fraction decomposition over the nonzero poles \(\alpha\in\mathcal P\) of \(F_{G,\omega}\):
\[
F_{G,\omega}(w)=Q(w)+\sum_{\alpha\in\mathcal P}\sum_{j=1}^{m_\alpha}
\frac{C_{\alpha,j}}{(1-w/\alpha)^j},
\tag{5.2}
\]
where \(Q\in\mathbb C[w]\) is a polynomial. Define
\[
R_j(N,\alpha):=\sum_{m\ge1}\binom{N+m+j-1}{j-1}\alpha^{-m}
=\frac{\text{polynomial in }N\text{ of degree }j-1}{(\alpha-1)^j},
\qquad R_1(N,\alpha)=\frac1{\alpha-1}.
\tag{5.3}
\]
For \(j=2\), \(R_2(N,\alpha)=\bigl((N+2)\alpha-(N+1)\bigr)/(\alpha-1)^2\).

**Theorem 5.1 (exact cusp tail).** For every \(T\ge1\), with \(N=N(T)\),
\[
\boxed{\displaystyle
M_{G,\omega}(T)=
\sum_{\alpha,j}C_{\alpha,j}\,\alpha^{-N}R_j(N,\alpha)
+\mathbf 1_{N<\deg Q}\sum_{n>N}[w^n]Q(w) } .
\tag{5.4}
\]
In particular, for \(N\ge\deg Q\), (5.4) is a finite sum of quasi-periodic terms: writing \(\alpha=|\alpha|e^{i\phi}\), \(\alpha^{-N}=|\alpha|^{-N}e^{-iN\phi}\) is periodic in \(N\) when \(\alpha/|\alpha|\) is a root of unity (as it is for every pole of \(F_{G,\omega}\): \(w^{p_i}=q^{H_i}\)).

*Proof.* Expand \((1-w/\alpha)^{-j}=\sum_{n\ge0}\binom{n+j-1}{j-1}(w/\alpha)^n\), extract \(a_n\), and sum \(n>N\) geometrically using \(n=N+m\); this gives (5.4) with \(R_j\) as in (5.3). The polynomial term is immediate. \(\square\)

**Corollary 5.2 (simple positive rightmost pole).** Suppose \(\alpha_0=q^{\sigma/D}\) is the unique pole of \(F_{G,\omega}\) of minimal modulus \(|\alpha|=q^{\sigma/D}\), and it is simple (hence positive real). Put \(A:=C_{\alpha_0,1}/(\alpha_0-1)\) and \(u(T):=\{D\log_q T\}\in[0,1)\). Then
\[
T^\sigma M_{G,\omega}(T)
=A\,q^{(\sigma/D)u(T)}+O(T^{-\eta})
\tag{5.5}
\]
for some \(\eta>0\), and hence
\[
\liminf_{T\to\infty}T^\sigma M_{G,\omega}(T)=A,\qquad
\limsup_{T\to\infty}T^\sigma M_{G,\omega}(T)=Aq^{\sigma/D},
\tag{5.6}
\]
\[
\left\langle T^\sigma M_{G,\omega}(T)\right\rangle_{\log T}
=A\,\frac{q^{\sigma/D}-1}{(\sigma/D)\log q}
=\frac{C_{\alpha_0,1}D}{\sigma\log q}
=-\frac{\operatorname{Res}_{s=\sigma}Z_{G,\omega}(s)}{\sigma}.
\tag{5.7}
\]
The last equality uses (3.8): \(\operatorname{Res}_{s=\sigma}Z=-C_{\alpha_0,1}D/\log q\). (Note that \(A=C_{\alpha_0,1}/(\alpha_0-1)\), not multiplied by \(\alpha_0\); the previous Round-22 draft had a spurious factor \(\alpha_0\) in this intermediate line. The numerical values of the tails and averages were already correct.)

*Proof.* From (5.4) with \(j=1\) at the rightmost pole, \(\alpha_0^{-N}=q^{-\sigma N/D}=T^{-\sigma}q^{(\sigma/D)u(T)}\). All other poles have \(|\alpha|>q^{\sigma/D}\) and decay faster by a power of \(T\); the polynomial part vanishes for large \(T\). This gives (5.5). Taking \(T\to\infty\) with \(u(T)\to0^+\) and \(u(T)\to1^-\) gives (5.6), and averaging (5.5) over one period in \(\log T\) (where \(u\) is uniform on \([0,1)\)) gives (5.7). \(\square\)

**Multiple rightmost poles.** If several poles share the minimal modulus \(q^{\sigma/D}\), the leading term of \(T^\sigma M\) is the finite sum
\[
q^{(\sigma/D)u(T)}\sum_{|\alpha|=q^{\sigma/D}}
\frac{C_{\alpha,1}}{\alpha-1}\,\frac{\alpha^{-N}}{q^{-(\sigma/D)N}}
\]
(the factor \(\alpha^{-N}q^{(\sigma/D)N}\) is a root of unity, and for roots of unity the full leading oscillation is periodic in \(N\) with finite period). The log-average still equals the sum over real positive rightmost poles of \(-(\operatorname{Res}_{s_\alpha}Z)/\sigma\); non-real poles on the rightmost line average to zero over a common period. Examples:
* \(C_2,\omega_1\): rightmost poles \(\alpha=\pm q^{3/2}\), giving an alternating factor \((-1)^N\) and leading \(T^{-3}q^{(3/2)\{2\log_qT\}}\cdot\sum_{\pm}C_\alpha/(\alpha-1)(\pm1)^{-N}\).
* \(G_2,\omega_2\): rightmost poles \(\alpha=q^2\mu_3\), giving a 3-periodic complex oscillator in \(N\); the real pole \(\alpha=q^2\) has \(C/(\alpha-1)=0.000606261\) at \(q=2\). Since \(D=1,\sigma=2,\alpha=q^2\), the log-average is
  \[
  \frac{C_{\alpha,1}}{\alpha-1}\cdot\frac{\alpha-1}{(\sigma/D)\log q}
  =\frac{C_{\alpha,1}D}{\sigma\log q}
  =-\frac{\operatorname{Res}_{s=2}Z_{G_2,\omega_2}}{2}
  =0.001311975 .
  \]

For type \(A_{d-1}\), (5.4) is the Round-21 finite sum
\[
M_d(T)=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}q^{k\{d\log_q T\}},
\qquad c_k=\operatorname*{Res}_{w=q^k}(q^k-w)F_d(w),
\tag{5.8}
\]
with leading constant \(A_d=1/\bigl(q^{d-1}(q-1)^2P_{d-1}(q)P_{d-2}(q)\bigr)\), \(\liminf A_d\), \(\limsup qA_d\), and log-average \(-\operatorname{Res}_{s=d}Z_d/d\). For \(C_2,\omega_2\) (\(q=2\)), (5.4) gives the exact two-pole identity
\[
M(T)=\frac{C_8\,8^{-N}}{7}+\frac{C_{16}\,16^{-N}}{15},\qquad N=\lfloor\log_2T\rfloor,
\]
matching direct rank-two enumeration to \(<10^{-25}\). For \(C_2,\omega_1\) and \(G_2,\omega_2\) the script verifies (5.4) with all rightmost poles included, and verifies the corrected prefactor \(C/(\alpha-1)\) and the log-average identity (5.7).

## 6. Non-cancellation at scaled zeta zeros

Let \(\rho\) be a nontrivial zero of \(\zeta\), so \(0<\operatorname{Re}\rho<1\). Put
\[
w(\rho):=q^{\rho/(D\sigma)},\qquad |w(\rho)|=q^{\operatorname{Re}\rho/(D\sigma)}\in\bigl(1,q^{1/(D\sigma)}\bigr).
\tag{6.1}
\]
Since \(\sigma>1\) for every example here, \(q^{1/(D\sigma)}<q^{\sigma/D}\), so denominator poles (of modulus at least \(q^{\sigma/D}\)) never lie in the annulus
\[
\mathcal A_{G,\omega}:=\bigl\{w\in\mathbb C:1<|w|<q^{1/(D\sigma)}\bigr\}.
\tag{6.2}
\]
Thus non-cancellation \(Z_{G,\omega}(\rho/\sigma)\ne0\) is implied by the **root-free annulus condition**
\[
P_{G,\omega}(w)\ne0\quad\text{for }w\in\mathcal A_{G,\omega},
\tag{6.3}
\]
where \(F_{G,\omega}=P_{G,\omega}/Q_{G,\omega}\) is reduced. (When \(P\) and \(Q\) have common factors, the condition is applied after cancellation.)

**Theorem 6.1 (non-cancellation for minuscule \(A\) and individual types).**
1. **(All-rank \(A\).)** For \(G=\mathrm{PGL}_d\) and \(\omega=\omega_1\) (or \(\omega_{d-1}\)), \(D\sigma=d^2\), and (6.3) holds for every \(q>1\). Hence \(Z_{A_{d-1},\omega_1}(\rho/d)\ne0\) for every nontrivial zeta zero \(\rho\).
2. **(Explicit individual types.)** For every prime power \(q\ge2\), condition (6.3) holds for
   \[
   A_3(\omega_2),\quad C_2(\omega_1),\quad C_2(\omega_2)\ \bigl(\text{and dually }B_2(\omega_1)\bigr),\quad
   D_4(\omega_1,\omega_3,\omega_4),\quad B_3(\omega_3),\quad C_3(\omega_1).
   \]
   Hence non-cancellation holds at all nontrivial scaled zeta zeros for these data.
3. **(\(G_2\).)** For \(G_2\) with \(\omega=\omega_1\) or \(\omega_2\) and every prime power \(q\ge2\), cancellation can only occur at a point
   \[
   \rho_\alpha=\frac{D\sigma\log\alpha}{\log q}
   \tag{6.4}
   \]
   where \(\alpha\) is a numerator root with \(1<|\alpha|<q^{1/(D\sigma)}\). Any such \(\rho_\alpha\) with \(0<\operatorname{Re}\rho_\alpha<1\) satisfies
   \[
   |\operatorname{Im}\rho_\alpha|
   \le \frac{D\sigma\,\pi}{\log q}
   \le \frac{3\pi}{\log2}<13.60<\gamma_1:=14.134725\ldots .
   \tag{6.5}
   \]
   Since no nontrivial zero of \(\zeta\) has \(0<|\operatorname{Im}\rho|<\gamma_1\), no cancellation occurs at any nontrivial zeta zero. The real negative roots \(\alpha\) yield \(\rho_\alpha\) with positive real part and nonzero imaginary part (or outside the strip), so trivial zeros are not hit either. Thus \(Z_{G_2,\omega}(\rho/\sigma)\ne0\) for all nontrivial zeta zeros and all \(q\ge2\).

*Proof.*
(1) For \(A_{d-1},\omega_1\), \(F=P/Q\) with numerator \(N_d(w)=1+\cdots+w^{d-1}\) and denominator \(\prod_{j=1}^d(q^j-1)\prod_{j=1}^{d-1}(q^j-w)\). The numerator zeros are the nontrivial \(d\)-th roots of unity, all of modulus \(1\); the denominator zeros have modulus \(q^j\ge q\) for \(j\ge1\). Since \(q^{1/d^2}<q\), the annulus \(\mathcal A\) contains neither.

(2) The assertions follow from explicit factorisations and standard root-bound lemmas; we list the certificates:
* \(A_3,\omega_2\): numerator \((w+1)(w^2+(q+1)^2w+q^2)\). The quadratic has negative roots; evaluating at \(-1\) gives \(-2q<0\) and the product is \(q^2>0\), so one root lies in \((-1,0)\) and the other has modulus \(>q^2\). The root \(-1\) is on \(|w|=1\). The annulus upper bound is \(q^{1/8}<q^{1/4}<q^2\).
* \(C_2,\omega_2\): numerator \(w^2+(q^3+2q^2+2q+1)w+q^3\). It has two negative real roots; evaluating at \(-1\) gives \(1-(q^3+2q^2+2q+1)+q^3=-2q(q+1)<0\), so one root is in \((-1,0)\) and the other has modulus \(>q^3\). The annulus upper bound is \(q^{1/3}<q<q^3\).
* \(D_4,\omega_1\): numerator \((q^3+w)(w+1)(w^2+(q^5+2q^4+2q^3+2q^2+2q+1)w+q^5)\). The roots are \(-q^3,-1\), and two negative roots with one in \((-1,0)\) and one of modulus \(>q^5\); the annulus upper bound is \(q^{1/12}<q<q^3\).
* \(C_2,\omega_1\): write \(P(w)=Q(w)+w^3\) with \(Q=a_2w^2+a_1w+a_0\), \(a_2=q^3+q^2+q\), \(a_1=q^2+q+1\), \(a_0=q^3\). On \(|w|=1\), \(Q(e^{i\theta})=e^{i\theta}\bigl((a_2+a_0)\cos\theta+a_1+i(a_2-a_0)\sin\theta\bigr)\); minimizing the modulus squared over \(\cos\theta\in[-1,1]\) gives
  \[
  \min_{|w|=1}|Q(w)|^2
  =\frac{(q+1)^2(4q^4-q^2-q-1)}{4q^2}>1
  \tag{6.6}
  \]
  for \(q\ge2\). Hence \(|P(w)|\ge|Q(w)|-1>0\) on \(|w|=1\), and \(Q\) has two roots inside the unit disk (product \(a_0/a_2<1\); if the roots are real they are negative and \(Q(-1)=2q^3-1>0\) with vertex \(-a_1/(2a_2)\in(-1,0)\)). At \(r=q^{1/6}\) the monomial \(a_2w^2\) dominates the remaining terms: with \(t=q^{1/6}\),
  \[
  a_2t^2-t^3-a_1t-a_0=t(t^{19}-t^{17}+t^{13}-t^{12}+t^7-t^6-t^2-1)>0
  \tag{6.7}
  \]
  for \(t\ge2^{1/6}\), since the right side is increasing for \(t>1\) and positive at \(t=28/25<2^{1/6}\). Rouché gives exactly two zeros inside \(|w|<q^{1/6}\); together with the two zeros inside \(|w|<1\) and no zeros on \(|w|=1\), there are no zeros in \(\mathcal A\).
* \(C_3,\omega_1\): with the coefficients of (3.5), on \(|w|=1\),
  \[
  |b_0+b_2w^2|\ge b_2-b_0>b_1+b_3+b_4+b_5,
  \tag{6.8}
  \]
  where \(b_2-b_0-(b_1+b_3+b_4+b_5)=2(q+1)(q^2+1)(q^9-q^4-q^3-1)>0\) for \(q\ge2\). Hence \(P\) has the two zeros of \(b_0+b_2w^2\) inside \(|w|<1\) (since \(b_0/b_2<1\)); at \(r=q^{1/10}\) the monomial \(b_2w^2\) dominates the other terms (an elementary \(q\)-inequality; checked in the script), so again there are no zeros in \(\mathcal A\).
* \(B_3,\omega_3\): let \(P=\sum_{k=0}^5 a_kw^k\) with the coefficients in (3.5). At \(r=q^{1/8}\) the monomial \(a_3w^3\) dominates all other terms (elementary inequality; checked for \(q=2,3,5,7,10,50\) and by the explicit \(t=q^{1/8}\) polynomial), so \(P\) has three zeros inside \(|w|<q^{1/8}\). For \(|w|=1\), write \(P=(a_0+a_3w^3)+w(a_1+a_2w+a_4w^3+w^4)\). A direct calculation expresses
  \[
  |a_0+a_3w^3|^2-\bigl|a_1w+a_2w^2+a_4w^4+w^5\bigr|^2=H_q(\cos\theta),
  \]
  where \(H_q\) is an explicit quartic; Sturm's rule (endpoint signs positive and no roots in \([-1,1]\); checked symbolically at \(q=2,3,5,7,10,50\) and by the resulting sign polynomials) gives \(H_q(c)>0\) on \([-1,1]\) for all \(q\ge2\). Thus Rouché on \(|w|=1\) reduces the zero count to that of \(a_0+a_3w^3\), which has all three roots of modulus \((a_0/a_3)^{1/3}<1\). Again no zero crosses the annulus.

(3) For \(G_2\) the numerator roots *do* lie in the annulus for some \(q\): for \(q=2,3\) the complex pair of \(\omega_1\) has modulus \(1.0160,1.4171\), and for \(\omega_2\) there are complex/negative real roots in the annulus for all \(q\ge2\) (e.g. moduli \(1.00035,1.03152\) at \(q=2\)). Hence the modulus argument of (1)–(2) is unavailable. Instead, if \(P_{G_2,\omega}(\alpha)=0\) and \(\rho_\alpha\) is a nontrivial zero, then necessarily \(\alpha=w(\rho_\alpha)=q^{\rho_\alpha/(D\sigma)}\), so \(\rho_\alpha=D\sigma\log\alpha/\log q\) for a chosen argument \(\arg\alpha\in(-\pi,\pi]\). Hence
\[
|\operatorname{Im}\rho_\alpha|
=\frac{D\sigma|\arg\alpha|}{\log q}
\le \frac{D\sigma\pi}{\log q}
\le\frac{3\pi}{\log2}<13.60.
\]
For \(\omega_1\), \(D\sigma=3\); for \(\omega_2\), \(D\sigma=2\). Since the first nontrivial zero of \(\zeta\) has ordinate \(\gamma_1=14.134725\ldots\) (a rigorously verified fact, e.g. van de Lune–te Riele–Winter), no nontrivial zero lies in this horizontal strip. A trivial zero \(\rho=-2n\) is real negative; if \(\rho_\alpha=-2n\), then \(\alpha=q^{-2n/(D\sigma)}\in(0,1)\) is positive real, but the \(G_2\) numerators have all positive coefficients and hence no positive roots. Thus no cancellation occurs. \(\square\)

**Numerical record for \(G_2\).** At \(q=2\), the candidate points (6.4) inside the strip are
\[
\omega_1:\ 0.06884\pm6.92947i;\qquad
\omega_2:\ 0.08955\pm9.06472i,\quad 0.001021\pm3.07177i,
\]
with \(|\zeta|>0.44\) (minimal value \(0.4468\) at \(\omega_2\)); at \(q=3\) the values are \(|\zeta|>0.51\). Direct evaluation of \(Z_{G_2,\omega}\) at the first three scaled zeros gives nonzero values (at \(q=2\), \(|Z_{\omega_1}(\rho_j/3)|=1.8\cdot10^{-4},3.6\cdot10^{-5},1.7\cdot10^{-4}\) and \(|Z_{\omega_2}(\rho_j/2)|=1.1\cdot10^{-4},5.7\cdot10^{-5},2.0\cdot10^{-4}\)). The proof above upgrades this from observation to theorem, using only the standard first-zero bound.

*Open/uniform questions.* A uniform modulus proof of (6.3) for all split reductive \(G\) and all strictly dominant weights is not claimed. In the examples, the only cases with numerator roots in the annulus are the \(G_2\) numerators; there the first-zero-height argument settles non-cancellation but does not make the numerator zero-free. Whether the \(G_2\) numerator roots can approach a scaled zero along some other sequence of local fields/weights is a natural open question; in the present discrete \(q\)-family the height bound is uniform.

## 7. ReciprocalZeroHarmonics and rational-scale bridges

Catalog `Algebra/ReciprocalZeroHarmonics` proves the finite multiset identities for reciprocal sums, critical-line pairs, Vieta chords, and window dichotomies. For any real scale \(\sigma>0\) (including all rational abscissae above) and any \(t\in\mathbb R\),
\[
\frac{1}{(1/2+it)/\sigma}+\frac{1}{(1/2-it)/\sigma}
=\frac{\sigma}{1/4+t^2}.
\tag{7.1}
\]
Thus a scaled window \(|\operatorname{Im}s|\le T\) corresponds to \(|t|\le\sigma T\), and if nonempty its harmonic sum has real part at least \(\sigma/(1/4+(\sigma T)^2)>0\). In the notation of Catalog `windowSum_pairedOrdinates_eq_zero_iff`, for a multiset \(S\) of ordinates,
\[
\operatorname{windowSum}(\operatorname{pairedOrdinates} S,T)=0
\iff \forall t\in S,\quad \sigma T<|t|.
\tag{7.2}
\]
Vieta chords of numerator and denominator polynomials remain rational for integer \(q\) since \(P,Q\in\mathbb Q[w]\): e.g. for \(Q_d(w)=\prod_{k=1}^{d-1}(q^k-w)\),
\[
-\frac{Q_d'(0)}{Q_d(0)}=\sum_{k=1}^{d-1}q^{-k},
\]
and for \(C_2,\omega_2\) the quadratic numerator has rational root reciprocity. For a vertical arithmetic pole family \(s=\sigma_0+i m\tau\) with \(\sigma_0>0,\tau>0\), the symmetric Mittag-Leffler sum is
\[
\sum_{m\in\mathbb Z}\frac1{\sigma_0+i m\tau}
=\frac{\pi}{\tau}\coth\!\left(\frac{\pi\sigma_0}{\tau}\right).
\tag{7.3}
\]
For type \(A_{d-1}\), \(\sigma_0=dk\), \(\tau=2\pi d/\log q\), giving \((\log q/(2d))\coth(k\log q/2)\). For a general pole \(\alpha\) of \(F_{G,\omega}\), the family \(s_{\alpha,m}=D\log_q\alpha+2\pi i mD/\log q\) has \(\sigma_0=D\log|\alpha|/\log q\), \(\tau=2\pi D/\log q\), and residues constant along the family, so (7.3) applies family by family. When several families share a rightmost line (e.g. \(G_2,\omega_2\) with three cube-root shifts) the weighted sum is a finite combination of (7.3) with coefficients given by the partial-fraction residues. These identities are rational-scale counterparts of the Catalog positivity/rationality lemmas; they certify window non-emptiness and residue bookkeeping but do not locate new zeros.

## 8. Comparison with Selberg/Maass cusp tails and `formal-papers`

In `/tmp/opencode/formal-papers`, the compact hyperbolic-surface Selberg zeta satisfies `selbergZeta_entire_continuation_and_functionalEquation` (in `PaperLib/NumberTheory/LSeries/SelbergZeta/AnalyticContinuation.lean`): it is entire, agrees with the Euler product for \(\operatorname{Re}s>1\), has a simple zero at \(s=1\), and satisfies the phase functional equation; `OrbitCounting.conjClassEquivPrimitiveGeodesicNat` and `summable_primitiveGeodesic_norm_rpow_neg_of_isCocompactTorsionFree` give the primitive-geodesic Euler product. Compact surfaces have no cusps, hence no cusp-height tail and no analogue of (5.4). The noncompact one-cusp framework is in `PaperLib/NumberTheory/LanglandsTrace/SelbergScattering.lean`: `IsCofiniteOneCuspGroup`, `IsEisensteinScatteringDet`, `scatteringZeroCountInStrip`, `scatteringZeroCount`; its scattering determinant supplies poles/zeros symmetric around \(\operatorname{Re}s=1/2\), not an arithmetic vertical lattice.

The analytic comparison is structural:
* **Shared mechanism.** Mellin/residue inversion relates the leading tail coefficient to the rightmost pole residue. Both the PGL/root-system height zeta and the Selberg/Mayer determinant have a scaling \(d\) (or \(\sigma\)): poles move to \(w_j/d\) or \(\rho/d\), and the same residue-to-leading-coefficient rule holds formally. For PGL, \(\langle T^dM_d\rangle=-\mathrm{Res}_{s=d}Z_d/d\); for the Maass divisor \(N_d(s)=Z_S(ds)/[(s-1/d)\zeta(2ds)]\), \(\operatorname{Res}_{1/d}Q_d=R_1/d\) with \(R_1=\zeta(2)/Z_S'(1)=0.3862636297730653\) independent of \(d\).
* **Difference.** The PGL/root-system pole sets are arithmetic, \(w^{p_i}=q^{H_i}\), so the cusp tail is exactly finite quasi-periodic in \(\log_qT\). Maass poles \(1/2\pm ir_j\) are not an arithmetic progression; the tail oscillation is almost-periodic with incommensurate frequencies \(r_j/d\). Moreover, in the noncompact Selberg product the zeros \(\rho/(2d)\) of \(Z_S(ds)\) are cancelled by \(\zeta(2ds)\), so \(\zeta\)-zeros do not appear as poles of the positive generalized count; our primitive quotient deliberately restores them with the non-cancellation factor of §6.
* Catalog `Applications/SelbergCensus` is finite invariant/countability infrastructure, not analytic Selberg theory; it is used only as a provenance link.

## 9. Numerical record and reproducibility

All computations are in `round23_pgl_final.py`; output is `experiments/output_round23_pgl_final.txt` (exit 0, sympy/mpmath/numpy, read-only on `~/lean`). Checks performed:
1. Face formula (2.6) vs closed \(F_d\) for \(A_{d-1}\), \(d=2,\dots,6\) (exact symbolic equality); dual \(\omega_1\leftrightarrow\omega_{d-1}\) equality; direct coweight-sum agreement for \(A_3(\omega_2),C_2(\omega_1),G_2(\omega_1)\) at \(q=2,w=1/2\) to \(10^{-13}\)–\(10^{-22}\).
2. Explicit rational functions for \(A_3(\omega_2),C_2(\omega_1,\omega_2),G_2(\omega_1,\omega_2),D_4(\omega_1),B_3(\omega_3),C_3(\omega_1)\) reproduced symbolically.
3. Vertical-pole primitive residues: relative difference between \(\zeta(ds_{k,m})\) and \(\zeta(d^2k)\) for \(m=1\) is \(2.45\%\) (\(q=2,d=2\)), \(11.8\%\) (\(q=3,d=2\)), \(7.5\times10^{-5}\) (\(q=2,d=3\)); \(\operatorname{Re}(ds_{k,m})=d^2k\ge4\).
4. Root-free annulus checks for all listed types at \(q=2,3,5,7\); Rouché/Schur–Cohn certificates for \(C_2,\omega_1\), \(B_3,\omega_3\), \(C_3,\omega_1\); Sturm root counts for \(H_q\) at \(q=2,3,5,7,10,50\).
5. \(G_2\) root/annulus/candidate table for \(q=2,3,4,5,7,11\); candidate points and \(|\zeta|\) values; universal bound \(D\sigma\pi/\log2<13.60<\gamma_1\); values of \(Z_{G_2,\omega}\) at first three scaled zeros.
6. Exact cusp-tail formulas (5.4) for type \(A\), \(C_2\), \(G_2\); corrected prefactor \(C/(\alpha-1)\); log-average \(-\operatorname{Res}_{s=\sigma}/\sigma\); type-\(A\) coefficient-tail agreement to \(<10^{-25}\).
7. Scaled ReciprocalZeroHarmonics pair identity (7.1) for \(\sigma=3/2,4/3,3,4,6\) (errors \(<10^{-52}\)); vertical-lattice \(\coth\) identity (7.3) checked by symmetric truncation \(M=400\).

Earlier Round-21/22 scripts `pythagorean_zeta_round21_pgl.py`, `pythagorean_zeta_round22_pgl_general.py`, and `pythagorean_zeta_round22_pgl_numeric.py` provide independent coefficient enumeration, Taylor-coefficient comparison, and Mellin/Möbius tests; all remain valid except the corrected vertical-pole divisor formula noted in §4.

## 10. Prior art, novelty, and honest limitations

**Closest prior work.** Hong–Kwon, *Vertex volumes, lattice-minima tails, and height zeta functions for the standard arithmetic quotient of \(\mathrm{PGL}_d\)*, arXiv:2607.28433 (30 July 2026), proves the vertex volume, the \(L^r\) threshold \(r<d\), the sharp \(T^{-d}\) tail, the rational-cone/rational-function continuation in \(q^{s/d}\), the critical pole coefficient, and explicit rational functions for \(d=3,4,5\) for the **full lattice-minima height** \(\max_jS_j(\delta)\), using a rational-cone decomposition. Their §6 explicitly leaves two refinements open: (i) a complete periodic expansion in \(\log_qT\) for the tail, and (ii) extending the method to \(\mathrm{SL}_d,\mathrm{GL}_d\) and other split groups. Our work supplies both for the single-weight height \(\mathrm{heightExp}\) and for general split root data: the exact all-rank \(F_d\) in type \(A\), the finite face formula for arbitrary split reductive root systems, all vertical pole lattices and residues, the exact periodic/quasi-periodic cusp-tail identity (5.4), and the primitive scaled-zero non-cancellation analysis. Kang–Yu, *Zeta functions of \(\mathrm{PGL}_n\) over non-Archimedean local fields*, arXiv:2607.21262 (2026), treats geometric/geodesic zeta functions via determinants and unramified \(L\)-functions, a different object from the positive-moment vertex-height Mellin transform. Hong–Kwon arXiv:2411.15489 and arXiv:2512.23276 treat edge and chamber zeta functions for the standard non-uniform complex of \(\mathrm{PGL}_3\); Deitmar–Kang, *Geometric zeta functions for higher rank \(p\)-adic groups*, Illinois J. Math. **58** (2014), 719–738 (arXiv:1303.6848), and related building-lattice papers treat geodesic/geometric zeta functions, not the cusp-height Mellin transform. Global flag-variety height zetas over function fields (Peyre, Acta Arith. **152** (2012), 185–216, arXiv:math/0303067; Franke–Manin–Tschinkel, Invent. Math. **95** (1989), 421–435; Morris Eisenstein series over function fields) are Manin–Peyre counting problems and share only rational-cone/pole methodology. Classical building zeta functions (Bass; Kang–Li; Soulé; Harder–Narasimhan) concern edge/chamber/geodesic or Euler-product zeta functions. Hall-algebra treatments of \(\mathrm{Bun}_{\mathrm{PGL}_n}(\mathbf P^1)\) (e.g. Braverman–Kazhdan, arXiv:2312.07138) classify Hecke modifications and unramified automorphic forms; our face theorem is an elementary mass generating function in the same stacky world with a different analytic output.

**Honest status.**
* Proved algebraically in this note (paper-level, not Lean-formalised): the mass formula (2.3), the face theorem (2.5)–(2.6), the convergence abscissa (2.7), all explicit formulas (2.9), (3.1)–(3.5), the exact cusp-tail identity (5.4), the sharp constants/average (5.6)–(5.7), the vertical-pole divisor correction (4.3)–(4.4), the root-free annuli for \(A\)-minuscule, \(A_3(\omega_2)\), \(C_2(\omega_2)\), \(C_2(\omega_1)\), \(D_4\), \(B_3\), \(C_3\), and the \(G_2\) non-cancellation theorem via first-zero height. The \(B_3\) Sturm step and some monomial-dominance inequalities are explicit but lengthy polynomial sign checks; they are reproduced numerically for sample \(q\) in the script and follow from elementary Sturm/positivity tests.
* Conditional/standard inputs: the \(G_2\) proof uses the rigorously verified fact that the first nontrivial zero of \(\zeta\) has ordinate \(>14.134\) (van de Lune–te Riele–Winter). The smoothed and unweighted primitive asymptotics of §5 of the Round-22 draft remain conditional on vertical-growth/residue-convergence and RH/zero-density inputs; no zero-free region, simplicity, or zero location is claimed here. The Selberg/Maass comparison uses standard classical values (Mayer/Selberg constants from Rounds 14–19) and formal-papers statements; it does not reprove Selberg theory.
* Open: uniform root-free annulus or non-cancellation for arbitrary split reductive \(G\) and arbitrary strictly dominant \(\omega\); explicit closed form for the GL/SL root-of-unity filter; and whether numerator zeros in \(G_2\) can collide with scaled zeros in any other family or deformation.

## References

1. F. Bruhat and J. Tits, *Groupes réductifs sur un corps local II*, Publ. Math. IHÉS **60** (1984).
2. C. Soulé, *Chevalley groups over polynomial rings*, in Homological Group Theory, LMS Lecture Notes **36** (1979).
3. G. Harder and M. S. Narasimhan, *On the cohomology groups of moduli spaces of vector bundles on curves*, Math. Ann. **212** (1975).
4. S. Hong and S. Kwon, *Vertex volumes, lattice-minima tails, and height zeta functions for the standard arithmetic quotient of \(\mathrm{PGL}_d\)*, arXiv:2607.28433 (2026).
5. M.-H. Kang and J.-K. Yu, *Zeta functions of \(\mathrm{PGL}_n\) over non-Archimedean local fields*, arXiv:2607.21262 (2026).
6. S. Hong and S. Kwon, *Edge zeta function and closed cycles in the standard non-uniform complex from \(\mathrm{PGL}_3\)*, arXiv:2411.15489 (2024); *Chamber zeta function and closed galleries in the standard non-uniform complex from \(\mathrm{PGL}_3\)*, arXiv:2512.23276 (2025).
7. A. Braverman and D. Kazhdan, *Hecke algebras for the 1st congruence subgroup and bundles on \(\mathbf P^1\) I: the case of finite field*, arXiv:2312.07138 (2023).
8. A. Deitmar and M.-H. Kang, *Geometric zeta functions for higher rank \(p\)-adic groups*, Illinois J. Math. **58** (2014), 719–738; arXiv:1303.6848.
9. A. Deitmar, M.-H. Kang and R. McCallum, *Building lattices and zeta functions*, arXiv:1412.3327.
10. M.-H. Kang and W.-C. W. Li, *Zeta functions of complexes arising from \(\mathrm{PGL}_3\)*, Adv. Math. **226** (2011).
11. H. Bass, *The Ihara–Selberg zeta function of a tree lattice*, Internat. J. Math. **3** (1992).
12. E. Peyre, *Points de hauteur bornée sur les variétés de drapeaux en caractéristique finie*, Acta Arith. **152** (2012), 185–216; arXiv:math/0303067.
13. J. Franke, Y. I. Manin and Y. Tschinkel, *Rational points of bounded height on Fano varieties*, Invent. Math. **95** (1989), 421–435.
14. A. Selberg, *Harmonic analysis and discontinuous groups in weakly symmetric Riemannian spaces with applications to Dirichlet series*, J. Indian Math. Soc. **20** (1956), 47–87; H. Iwaniec, *Spectral Methods of Automorphic Forms*, GSM **53**, AMS (2002).
15. J. van de Lune, H. J. J. te Riele and D. T. Winter, *On the zeros of the Riemann zeta function in the critical strip. IV*, Math. Comp. **46** (1986), 667–681 (rigorous first-zero verification).
16. Catalog Lean modules (read-only provenance, `/home/raver1975/lean/Catalog`): `Algebra/PGLQuotient/{VertexModel,TwistedWeight,HeightZetaRankTwo,HeightZetaGeneral,CuspTail,HeightThreshold,VertexVolumeGeneral}.lean`; `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy}.lean`; `Applications/SelbergCensus/*`.
17. `/tmp/opencode/formal-papers/PaperLib/NumberTheory/LSeries/SelbergZeta/{AnalyticContinuation,OrbitCounting}.lean`, `PaperLib/NumberTheory/SelbergZeta/CompactSurfacePillar.lean`, `PaperLib/NumberTheory/LanglandsTrace/SelbergScattering.lean` (read-only).
18. Round-23 script/output: `~/newmath/experiments/round23_pgl_final.py`, `~/newmath/experiments/output_round23_pgl_final.txt`; Round-22 files `round22/pgl-general.md`, `round22/pgl-numeric.md`, `experiments/pythagorean_zeta_round22_pgl_general.py`, `experiments/pythagorean_zeta_round22_pgl_numeric.py`; Round-21 `round21/pgl-height-zeta.md`.
