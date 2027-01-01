# Primitive height zetas at rational scales: Witten zetas, scaled Riemann zeros, Selberg/Maass spectra, and function-field inverses

*Draft — 2026-12-30 (Round 18 revision of the Round-17 synthesis). All statements are labelled by status: proved, proved conditionally on cited continuation/evaluation theorems, external kernel-checked, numerical observation, or open/conjectural. Numerical evidence is never used as a substitute for proof.*

## Abstract

For a homogeneous height \(F\) of degree \(d\) on a lattice cone, primitivity is a scalar Möbius quotient:
\[
Z_{\mathrm{prim}}(s)=\frac{Z_{\mathrm{all}}(s)}{\zeta(ds)},
\]
up to explicit local congruence factors. Consequently, under meromorphic continuation and polynomial vertical growth, every zero \(\rho\) of \(\zeta\) generates a pole of \(Z_{\mathrm{prim}}\) at \(\rho/d\) (unless cancelled), and Perron's formula produces a counting error at the rational scale \(X^{1/(2d)+\varepsilon}\) under RH. We develop this principle across five settings: (i) the Pythagorean area zeta as a parity-filtered \(B_2\) Witten quotient, together with its \(A_2\) cubic and \(G_2\) area-times-side companions; (ii) primitive theta zetas of the root lattices \(A_2,D_4,E_6,E_7,E_8\); (iii) primitive cusp-form quotients \(L(s,f)/\zeta(ds)\), which have no geometric main pole and exhibit pure scaled-zero waves; (iv) a rigorous Selberg-zeta cancellation and the rescaled Maass spectrum; and (v) exact function-field inverse and class-group-twisted reconstruction theorems over affine curves, including ray-class, general class-group, and number-field ideal-pair versions with Hilbert class field/Artin dictionary. In the Pythagorean \(d=4\) case, the smoothed theorem with error \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\) is proved using the published vertical-growth bounds of Zhai and Titchmarsh and the RH input supplied by the `openai/math` family 384, kernel-checked in Lean 4.34.1 during Round 13 on standard axioms only; the RH hypothesis is therefore removed, while the external analytic growth bounds are not formalized. The unweighted \(O(X^{1/8+\varepsilon})\) bound remains conditional on a weak vertical-growth hypothesis \((L_*)\). Round 17 adds an unconditional mean-square bound \(\int_T^{2T}|A(1/4+it)|^2\,dt\ll_\varepsilon T^{419/273+\varepsilon}\), corrects the cusp line mean-square exponent to \(T^{2+o(1)}\), proves the general and ray-class function-field inverse theorem and the number-field ideal-pair theorem, extends the Selberg/Maass positive expansion to ten computed Maass eigenvalues/residues, corrects the \(B_2\) relation-module ranks and the \(D=6\) kernel, and adds Lean group-ring, tuple, and formal-series modules. We also record exact rational and special values, finite numerical verifications of scaled-zero frequencies and direct non-cancellation, and the formalization boundary. The repository `~/lean` was not modified; standalone Lean projects are under `~/newmath/lean/`.

## 1. Introduction and statement of results

### 1.1 The rational-scale principle

The organising object is a Dirichlet series attached to a height \(F\) homogeneous of degree \(d\) on a lattice cone \(C\subset\mathbb R^n\). Writing \(Z_{\mathrm{all}}(s)=\sum_{v\in C\cap\mathbb Z^n}F(v)^{-s}\) and \(Z_{\mathrm{prim}}(s)\) for the same sum over primitive \(v\) with \(\gcd(v_1,\dots,v_n)=1\), one has (Theorem 2.1)
\[
Z_{\mathrm{all}}(s)=\zeta(ds)\,Z_{\mathrm{prim}}(s),\qquad Z_{\mathrm{prim}}(s)=\frac{Z_{\mathrm{all}}(s)}{\zeta(ds)}
\tag{1.1}
\]
in the common half-plane of absolute convergence. If scaling is restricted to a multiplicative monoid \(M\subset\mathbb Z_{>0}\), the factor \(\zeta(ds)\) is replaced by \(\zeta_M(ds)=\sum_{g\in M}g^{-ds}\); parity and congruence seed conditions therefore appear as explicit local factors, not as new analytic mechanisms. The analytic content of (1.1) is that zeros of \(\zeta(ds)\) become poles of \(Z_{\mathrm{prim}}(s)\). If \(Z_{\mathrm{all}}\) continues meromorphically and satisfies polynomial vertical growth, then at any simple zero \(\rho\) of \(\zeta\) with \(Z_{\mathrm{all}}(\rho/d)\neq0\),
\[
\operatorname*{Res}_{s=\rho/d}Z_{\mathrm{prim}}(s)=\frac{Z_{\mathrm{all}}(\rho/d)}{d\,\zeta'(\rho)}.
\tag{1.2}
\]
Thus the primitive count carries oscillations \(X^{\rho/d}\), and under RH its conditional/expected absolute error scale is \(X^{1/(2d)+\varepsilon}\). We call this the **rational-scale principle**. Its \(d=2\) instance is the classical primitive-lattice Möbius inversion of Nowak, Huxley–Nowak and their predecessors; the contribution here is the explicit packaging across root-system Witten zetas, theta series, cusp forms, Selberg spectra and function fields.

### 1.2 The \(B_2/A_2/G_2\) Witten tower

Let \(\mathcal S=\{(m,n)\in\mathbb Z^2:m>n>0,\ \gcd(m,n)=1,\ m+n\equiv1\pmod2\}\) be the primitive Pythagorean seeds, with area \(\Delta(m,n)=mn(m^2-n^2)\). Put \(d=m-n\), so that \(\Delta=dn(d+n)(d+2n)\). The \(B_2\) all-points Witten zeta is
\[
\xi_{B_2}(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s}.
\]
**Theorem 1.1** (proved; Theorem 3.1). For \(\operatorname{Re}s>1\),
\[
Z_\Delta(s):=\sum_{(m,n)\in\mathcal S}\Delta(m,n)^{-s}
=\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)}.
\tag{1.3}
\]
This gives meromorphic continuation, the pole classification, exact rational even values such as \(Z_\Delta(2)=1/34\), \(Z_\Delta(4)=1437/1859138\), \(Z_\Delta(6)=20757175/968383680827\), and poles at \(\rho/4\) for every zero \(\rho\) of \(\zeta\), with residues as in (1.2) multiplied by the local factor. The classical main poles at \(1/2\) and \(1/3\) recover the Lambek–Moser–Wild expansion \(P(X)=cX^{1/2}-c'X^{1/3}+\cdots\). The smoothed theorem is:

**Theorem 1.2** (Theorem 4.1). For every \(w\in C_c^\infty((0,\infty))\),
\[
\sum_{(m,n)\in\mathcal S}w(\Delta(m,n)/X)
=\frac c2\,\widetilde w(1/2)X^{1/2}-\frac{c'}3\,\widetilde w(1/3)X^{1/3}
+O_{w,\varepsilon}(X^{1/8+\varepsilon}),
\tag{1.4}
\]
where \(\widetilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy\). The proof uses only the zero-free line \(\operatorname{Re}(4s)=1/2\) (RH, supplied by family 384) and the published polynomial vertical bounds of Zhai and Titchmarsh. In particular the RH hypothesis has been removed modulo those external analytic growth inputs. For \(w_1(y)=(1-y)_+\), the height-one averaged form is
\[
\frac1X\int_0^X P(t)\,dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
\tag{1.5}
\]
The unweighted bound \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\) is conditional on the weak line-growth hypothesis \((L_*)\) of §2.3 (Theorem 4.3); without it, the sharp unweighted exponent is open.

Two companion root systems complete the two-variable crystallographic degrees \(d\in\{2,3,4,6\}\). For \(A_2\), writing \(W_p(s)=T(p_1s,p_2s,p_3s)\) for the Tornheim/Witten sum and \(D=p_1+p_2+p_3\), one has \(P_p(s)=W_p(s)/\zeta(Ds)\); in particular \(Z_{\mathrm{prim}}^{A_2}(s)=\xi_{A_2}(s)/\zeta(3s)\), with exact primitive values \(Z_{\mathrm{prim}}^{A_2}(2)=1/3\), \(Z_{\mathrm{prim}}^{A_2}(4)=133/2073\), \(Z_{\mathrm{prim}}^{A_2}(6)=2062/131601\), \(Z_{\mathrm{prim}}^{A_2}(8)=4617899/1181820455\), \(Z_{\mathrm{prim}}^{A_2}(10)=5048515654/5169504765603\). For \(G_2\), with Eisensteinian seeds and
\[
R=mn(m-n)(m+n)(2m+n)(m+2n),
\]
one has (Theorem 3.6)
\[
S_R(s):=\sum_{\text{seeds}}R^{-s}
=\frac{\xi_{G_2}(s)}{(1+3^{-3s})\zeta(6s)}
=\frac{\zeta_{G_2}(s)}{120^s(1+3^{-3s})\zeta(6s)},
\tag{1.6}
\]
with \(S_R(2)=115/1614176\) and conditional error scale \(X^{1/12+\varepsilon}\). More generally, for arbitrary exponent tuples the \(B_2\) and \(G_2\) prime-index involutions yield exact \(2\times2\) seed formulas (Theorem 3.4), whereas \(A_2\) has no such self-similarity. For \(d=2,3,6\) the scaled-error statements remain conditional on the corresponding growth hypotheses; only \(d=4\) has the full smoothed proof above.

### 1.3 Theta lattices, cusp forms, Selberg/Maass, and function fields

- **Theta lattices (Theorem 5.1; proved given theta modularity).** For an even positive-definite lattice \(L\) of rank \(r\), \(r_L^{\mathrm{prim}}(n)=\sum_{d^2\mid n}\mu(d)r_L(n/d^2)\) and \(Z_L^{\mathrm{prim}}(s)=Z_L(s)/\zeta(2s)\). Theta modularity supplies meromorphic continuation, a simple main pole at \(s=r/2\), scaled poles at \(\rho/2\), and polynomial growth; the smoothed primitive count is \(O_{w,\varepsilon}(X^{1/4+\varepsilon})\) under RH. Universally \(Z_L(0)=-1\), hence \(Z_L^{\mathrm{prim}}(0)=2\). Explicit formulas are given for \(A_2,D_4,E_6,E_7,E_8\); for \(E_8\), \(r_{\mathrm{prim}}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\) and vertical growth \(t^{7/2+o(1)}\) blocks the sharp unweighted \(O(X^{1/4+\varepsilon})\) (Perron exponent \(19/6\)).
- **Cusp forms (Proposition 6.1; proved).** For a normalized cusp newform \(f\), the quotient \(Z_{f,d}(s)=L(s,f)/\zeta(ds)\) has no geometric main pole; it has poles at \(\rho/d\) with residue \(L(\rho/d,f)/(d\zeta'(\rho))\) unless cancelled, a zero at \(1/d\), and \(Z_{f,d}(0)=-2L(0,f)\). Consequently its smoothed weighted sums are pure scaled-zero waves with error \(O_{w,\varepsilon}(X^{1/(2d)+\varepsilon})\) under RH (with convexity growth for \(L(f,s)\)), and numerical spectra for \(\Delta,32.2.a.a,9.4.a.a\) show peaks at \(\gamma_j/d\). All 36 directly tested values \(L(\rho_j/d,f)\) are nonzero (finite numerical observation). On the fixed line \(\operatorname{Re}s=1/4\), the raw \(L(s,f)\) has \(|L(1/4+it,f)|\asymp t^{1/2}|L(3/4-it,f)|\), hence line mean square \(T^{2+o(1)}\) (upper \(O(T^{2+\varepsilon})\) from the standard GL2 second moment at \(3/4\), matching shifted-moment prediction), correcting an earlier \(T^{3/2+o(1)}\) statement. The signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)\) satisfies \(|Z(1/4+it)|\ll_\varepsilon t^{-1/4+\varepsilon}\) and mean square \(O(T^{1/2+2\varepsilon})\) under verified RH (family 384).
- **Selberg/Maass (Theorems 7.1–7.4 and Proposition 7.2).** The modular Selberg zeta has zeros at \(1,1/2\pm ir_j,\rho/2\) and a simple pole at \(1/2\) in \(\operatorname{Re}s>0\) (negative integers are zeros, not poles). The canonical quotient \(N_d(s)=Z_S(ds)/[(s-1/d)\zeta(2ds)]\) is holomorphic there with zeros exactly at \(1/(2d)\pm ir_j/d\); \(P_d=1/N_d\) has poles precisely at the rescaled Maass points. The products \(Z_\Delta(s)Z_S(2s)\) and \(S_R(s)Z_S(3s)\) cancel all scaled-zero lines and have only the simple poles \(1/3\) and \(1/5\) in \(\operatorname{Re}s>0\), without simplicity or non-cancellation hypotheses. Moreover \(Q_d(s)=\zeta(2ds)/Z_S(ds)\) has the exact positive generalized expansion over closed-geodesic multisets and squares, ten Maass zeros/parities/residues were computed, and the operator trace identity \(-\log\det(1-L_w^2)=\sum_{m\ge1}\operatorname{Tr}(L_w^{2m})/m\) was verified numerically at \(w=2,3\). Numerical values include \(Z_S(2/3)=-5.8551078550233162\), \(Z_S(3/5)=-12.823550472283024\), residues \(0.5805564918093370\) and \(0.3176043500429796\).
- **Function-field and number-field inverse (Theorems 8.1–8.3, 8.6–8.7; proved except the untwisted structural conjecture).** For a smooth curve \(C/\mathbb F_q\) with affine coordinate ring \(A\) of class number one and \(x=q^{-s}\), the primitive asymmetric Pythagorean height series determines the curve zeta:
\[
P_C(y)=\frac{(1-qy)\,Z_>^{\mathrm{all}}(x)}{Z_>^{\mathrm{prim}}(x)}\Big|_{y=x^4},
\tag{1.7}
\]
using coefficients only through height \(H\le v+8g\le11g+3\) (for \(g=1\), \(H_0=14\)). The \(\mathbb F_3\) elliptic example reconstructs \(P_C(y)=1-3y+3y^2\); an elementary trigonometric bound excludes class number one for genus \(\ge2\) over \(\mathbb F_3\), and the known classification gives uniqueness over odd finite fields. When the class group is nontrivial, the scalar quotient fails and is replaced by the class-group convolution and character formula (Theorem 8.3):
\[
Q_k(x)=\sum_l\zeta_l(x^4)P_{k-l}(x),\qquad
P_0(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
\tag{1.8}
\]
The theorem holds for every smooth projective curve with rational point and every class group \(\mathrm{Cl}(A)\), also with ray classes modulo a modulus \(\mathfrak m\) (verified over \(\mathbb F_3[t]\) for \(C_4\) and \(C_{13}\)). New genus-2 examples include \(C_2\times C_2\) and a cyclic \(C_3\) curve over \(\mathbb F_3\); equal class-group \(L\)-factors occur on different curves/groups. Nontrivial class-group \(L\)-functions appear as extra scaled Frobenius poles of the untwisted primitive series; twisted inverse reconstruction is proved and an untwisted class-character inverse is stated as a structural conjecture. In number fields, the ideal-pair theorem \(Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_l\zeta_l(4s)P_{k-l}(s)\) and \(L_K(s,\chi)=\widehat Q(\chi;s/4)/\widehat P(\chi;s/4)\) holds exactly for ideals independent of units/archimedean factors (verified through norm \(4096\) for \(D=-20,-23,-47,-120,5,40\)); the recovered characters are Hilbert class field Artin characters and, for imaginary quadratic \(K\), weight-one dihedral newform \(L\)-functions. Literal number-field Pythagorean area heights fail because of units, norm non-factorisation and nonprincipal gcd ideals.
- **Lean artifacts.** Standalone projects under `~/newmath/lean/` formalize finite algebraic/arithmetic cores (`~/newmath/lean/rational-scale/` now has 899 source lines, builds with no `sorry`, 8032 jobs, standard axioms only; see §9). The Round-17 modules add arbitrary \(B_2/G_2\) tuple scaling and finite-box truncation, cyclic group-ring convolution/DFT/character inversion, and formal power-series function-field reconstruction. Analytic continuation, Möbius extraction of infinite series, growth estimates and zero-sum convergence are not formalized.

### 1.4 What is classical and what is new

The first two terms of \(P(X)\) and the constants \(c,c'\) are due to Lambek–Moser (1955) and Wild (1955); the RH error \(X^{127/616}\log^{963/308}X\) is Zhai's (2002). The \(d=2\) Möbius inversion, scaled poles at \(\rho/2\), and the vertical-growth obstruction are classical in primitive lattice counting (Nowak; Huxley–Nowak; Müller–Nowak–Menzer). Witten zeta continuation, pole classifications, residues and rational values are from Witten, Zagier, Komori–Matsumoto–Tsumura, Au, Matuzas and Bridges–Brindle–Bringmann–Franke. Shintani's content decomposition is another realisation of \(\zeta(ds)\)-scaling. What appears to be new here is: (i) the explicit Pythagorean-area \(B_2\) quotient with its parity factor and the full \(B_2/A_2/G_2\) seed packaging; (ii) the exact rational and special values and the multiple-Witten families, including the corrected \(B_2\) relation ranks and full \(D=6\) kernel, \(A_2\) weights \(12\)–\(14\), and new \(G_2\) values; (iii) the unified rational-scale treatment of theta lattices, cusp quotients, Selberg/Maass divisors and function-field/class-group/number-field inverse formulas, including the exact positive Maass expansion and ten spectra; (iv) the numerical scaled-zero detection and direct non-cancellation checks with controlled error; (v) the verified-RH smoothed \(d=4\) theorem avoiding the unproved \((L_*)\) growth hypothesis; and (vi) the unconditional mean-square bound \(T^{419/273+\varepsilon}\), the corrected cusp line exponent \(T^{2+o(1)}\) with signed benchmark, and the Round-17 Lean group-ring/tuple/function-field modules. The identities themselves are mostly elementary once the cited analytic continuations are granted.

## 2. The rational-scale principle

### 2.1 Möbius scaling

**Theorem 2.1 (Möbius scaling).** Let \(C\subset\mathbb R^n\) be a cone, \(F:C\cap\mathbb R^n\to(0,\infty)\) homogeneous of degree \(d>0\), and suppose \(Z_{\mathrm{all}}(s)=\sum_{v\in C\cap\mathbb Z^n}F(v)^{-s}\) converges absolutely for \(\operatorname{Re}s>\sigma_0\). Then for \(\operatorname{Re}s>\max(\sigma_0,1/d)\),
\[
Z_{\mathrm{all}}(s)=\zeta(ds)\,Z_{\mathrm{prim}}(s),\qquad Z_{\mathrm{prim}}(s)=\frac{Z_{\mathrm{all}}(s)}{\zeta(ds)}.
\tag{2.1}
\]
*Proof.* Every \(v\in C\cap\mathbb Z^n\) has a unique decomposition \(v=gw\) with \(g=\gcd(v_1,\dots,v_n)\ge1\) and \(w\) primitive; homogeneity gives \(F(gw)=g^dF(w)\). Absolute convergence permits rearrangement:
\(Z_{\mathrm{all}}(s)=\sum_w F(w)^{-s}\sum_{g\ge1}g^{-ds}=\zeta(ds)Z_{\mathrm{prim}}(s)\). \(\square\)

If \(F\) is a product \(\prod_j L_j(v)^{p_j}\) of linear forms, then any rational monoid of divisors preserving the relevant cone acts as a local factor. The parity factor \(1+2^{-2s}\) in (1.3) and the factor \(1+3^{-3s}\) in (1.6) are instances of this bookkeeping. Note also a warning: the ring invariants \(a_n=[x^n]\zeta_A\) count all ideals, not functions, when the function-field class group is nontrivial; this is why Theorem 8.3 requires a class-group convolution rather than (2.1).

### 2.2 Scaled poles and residues

**Theorem 2.2.** Retain the hypotheses of Theorem 2.1 and suppose \(Z_{\mathrm{all}}\) continues meromorphically to a connected open set \(\Omega\) containing a half-plane of absolute convergence. Then \(Z_{\mathrm{prim}}\) continues meromorphically to \(\Omega\), and for every \(s_0\in\Omega\),
\[
\operatorname{ord}_{s_0}Z_{\mathrm{prim}}
=\operatorname{ord}_{s_0}Z_{\mathrm{all}}-\operatorname{ord}_{s_0}\zeta(ds).
\tag{2.2}
\]
If \(\rho\) is a zero of \(\zeta\) and \(Z_{\mathrm{all}}\) is holomorphic and nonzero at \(\rho/d\), then \(Z_{\mathrm{prim}}\) has a pole at \(\rho/d\); if \(\rho\) is simple, its residue is (1.2). The pole of \(\zeta(ds)\) at \(s=1/d\) gives a zero of \(Z_{\mathrm{prim}}\) unless \(Z_{\mathrm{all}}\) has a higher-order pole there; trivial zeros \(\rho=-2m\) give poles at \(-2m/d\) unless cancelled. Local congruence factors have zeros only on \(\operatorname{Re}s=0\).

### 2.3 Smoothed and unweighted counting

Let \(w\in C_c^\infty((0,\infty))\), \(\widetilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy\), and
\[
N_F^w(X)=\sum_{v\ \mathrm{primitive}}w(F(v)/X).
\]
Under the hypotheses of Theorem 2.2, rapid decay of \(\widetilde w\) along vertical lines gives the general **smoothed rational-scale theorem**: for every \(\varepsilon>0\),
\[
N_F^w(X)=
\sum_{\substack{\beta_j\ \mathrm{poles\ of}\ Z_{\mathrm{prim}}\\ \operatorname{Re}\beta_j>1/(2d)+\varepsilon}}
\operatorname*{Res}_{s=\beta_j}Z_{\mathrm{prim}}(s)\,\widetilde w(\beta_j)X^{\beta_j}
+O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}),
\tag{2.3}
\]
provided \(\zeta\) has no zeros in \(\operatorname{Re}s>1/2\) (RH) and \(Z_{\mathrm{all}}\) has polynomial vertical growth on the relevant strip. For the unweighted count, truncated Perron requires an additional subpolynomial bound on a sequence of shrinking lines. For the \(B_2\) case the sufficient hypothesis is
\[
\tag{\(L_*\)}
\exists\,\delta_j\downarrow0,\ \eta_j\downarrow0,\ C_j<\infty:\quad
|A(1/8+\delta_j+it)|\le C_j|t|^{\eta_j}\quad(|t|\ge2),
\]
where \(A=\xi_{B_2}\). A weaker mean-square substitute is
\[
\tag{2.4}
\exists\,\delta_j\downarrow0,\ \eta_j\downarrow0:\quad
\int_T^{2T}|A(1/8+\delta_j+it)|^2\,dt\ll_j T^{1+\eta_j}\quad(T\ge2).
\]
Under RH and \((L_*)\), balancing the truncated Perron error \(X^{1+\varepsilon_0}/T+X^c/T\) against the vertical integral \(X^{\sigma_0}T^{\eta}\) yields unweighted \(O_\varepsilon(X^{1/8+\varepsilon})\) (Theorem 4.3). Without \((L_*)\), sharp unweighted \(O(X^{1/8+\varepsilon})\) is open; smoothing cannot bypass it because the cutoff transition error balances only at a worse exponent with a polynomial vertical bound. For the \(d=4\) area case, Zhai's explicit bound is
\[
|A(\sigma+it)|\ll |t|^{8(1/2-\sigma)/3}\log|t|\qquad(1/8<\sigma\le1/2,\ |t|\ge2),
\tag{2.5}
\]
whose exponent at \(\sigma=1/8\) is \(1\), not \(0\); Titchmarsh's RH bound gives \(|1/\zeta(4(\sigma+it))|\ll|t|^{\varepsilon/3}\). The corrected Mellin–Barnes RH exponent from Round 13 is \(3/2-4\sigma\) on \((1/8,1/4]\) and \(1-2\sigma\) on \([1/4,1/2]\), still \(1\) at \(1/8\); an earlier claim of \(1-4\sigma\) is withdrawn.

### 2.4 Universal sharp-growth barrier and mean-square status

The obstruction is structural. If \(|Z_{\mathrm{prim}}(\sigma+it)|\lesssim t^A\) on \(\sigma=1/(2d)+\varepsilon\), truncated Perron gives exponent \(e(\sigma)=\sigma+A(k-\sigma)/(A+1)\) (with \(k\) the main-pole abscissa); sharp \(1/(2d)\) requires \(A=0\) on shrinking lines or a mean-square input (2.4). Under verified RH/384, signed Euler quotients provide benchmarks: \(\zeta(2ds)/\zeta(ds)\) gives \(\sum_{n\le X}c_d(n)=\sum_{m\le X^{1/d}}\lambda(m)=O_\varepsilon(X^{1/(2d)+\varepsilon})\); for \(d\le k<2d\), \(\zeta(ks)/\zeta(ds)\) gives \(X^{1/k}/\zeta(d/k)+O_\varepsilon(X^{1/(2d)+\varepsilon})\). However, no nontrivial nonnegative-coefficient quotient \(\prod_i\zeta(k_i s)/\zeta(ds)\) with all \(k_i\ge d\) exists. For the \(E_8\) theta series, polynomial growth \(t^{7/2+o(1)}\) at \(\sigma=1/4\) forces Perron exponent \(19/6\); for cusp quotients, Fejer/convexity gives exponents \(2d/(4d-1)\) and Lindelöf/FE gives \(1/2\).

**Mean-square at \(\sigma=1/4\): Round-17 theorem and corrected exponents.** Let \(A(s)=\xi_{B_2}(s)\). With \(F(u)\) the primitive indicator, the weighted Plancherel identity gives
\[
\int_{\mathbb R}\frac{|A(1/4+it)-R(t)|^2}{1/4+t^2}\,dt
=2\pi\int_1^\infty |F(u)|^2u^{-3/2}\,du<\infty ,
\]
but only \(I(T):=\int_T^{2T}|A(1/4+it)|^2\,dt=o(T^2)\), far from the desired \(T^{1+\varepsilon}\). Round 17 proves a genuine power saving using the balanced approximate functional equation and a one-variable slicing lemma. Let \(\Delta(p,q)=pq(p+q)(p+2q)\).

**Theorem 2.3 (unconditional mean-square bound; proved in Round 17).** For every \(\varepsilon>0\),
\[
\int_T^{2T}|A(1/4+it)|^2\,dt\ll_\varepsilon T^{419/273+\varepsilon},
\qquad 419/273\approx1.5348,
\tag{2.10}
\]
improving the trivial \(T^2\) and the Hardy-convexity anchor \(211/119\approx1.773\). More generally, if \(\int_U^{2U}|F|^2\ll U^\beta\) with \(\beta<17/12\), the same argument gives exponent \(1+1/(7-4\beta)\).

*Proof ingredients.* (i) **Quartic slicing lemma:** for \(P_X(t)=\sum_{\Delta\le X,\ \Delta=pq(p+q)(p+2q)}\Delta^{-1/4-it}\) (multiplicity included),
\[
\int_T^{2T}|P_X(t)|^2\,dt\ll T X^{1/4}\log^2X\qquad\bigl(X\le cT^3/(\log T)^3\bigr),
\tag{2.11}
\]
by dyadic \(p,q\) blocks, elementary integration by parts in \(t\), and the monotonicity \(\partial_q\log\Delta\ge1/q\); at \(X=cT^2\) this gives the truncated balanced-polynomial bound \(\int_T^{2T}|P_{cT^2}|^2dt\ll T^{3/2}\log^2T\). (ii) **Stieltjes tail:** using \(L(u)=\sum_{\Delta\le u}1=ku^{1/2}-k'u^{1/3}+F(u)\) and the sharp-cutoff formula \(A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac k2 X^{1/2-s}/(s-1/2)-\frac{k'}3 X^{1/3-s}/(s-1/3)+E_X(s)\), weighted Plancherel gives
\(\int_T^{2T}|E_X|^2dt\ll T^2\int_X^\infty |F(u)|^2u^{-3/2}du+T X^{2\theta-1/2}\log^{2A}X\) with \(\theta=23/146\). Zhai's bounds \(|F(u)|\ll u^\theta\log^A u\) and \(\int_1^M|F|\ll M^{9/8}\log^2M\) yield \(\int_U^{2U}|F|^2\ll U^\beta\log^{A+2}U\) with \(\beta=\theta+9/8=749/584\). Optimising \(X=T^\alpha\) balances \(1+\alpha/4=2+(\beta-3/2)\alpha\), i.e. \(\alpha=1/(7/4-\beta)=584/273\), giving (2.10). \(\square\)

**Conditional refinements.** (i) If the natural \(L^2\) input \(\int_1^M|F(u)|^2du\ll_\varepsilon M^{5/4+\varepsilon}\) holds (implied by the pointwise scale \(F(u)\ll u^{1/8+\varepsilon}\), numerically \(\mathrm{RMS}/u^{1/8}\approx0.31\)–\(0.39\)), then (2.10) improves to \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{3/2+\varepsilon}\). (ii) If the signed off-diagonal condition (OD-T) holds for all four balanced-AFE terms — the absolute-value additive energy is \(T^2\)-sized and cannot give the desired bound — then \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\), which by Round-16 Theorem 1 gives unweighted \(O_\varepsilon(X^{1/4+\varepsilon})\). The target \(T^{1+\varepsilon}\) (or \(T\log T\)) remains open; the exact missing statement is signed cancellation in additive correlations of \(\Delta=pq(p+q)(p+2q)\) near collisions at scale \(\Delta/T\). Numerics through \(T\approx1.4\times10^4\) are consistent with \(I(T)\approx2.91\,T\log T-9.0\,T\), but this is numerical evidence, not a proof.

**Corrected cusp and signed benchmarks.** On the fixed line \(\operatorname{Re}s=1/4\), a normalized holomorphic cusp newform \(f\) satisfies
\[
|L(1/4+it,f)|=\left|\frac{\gamma(3/4-it)}{\gamma(1/4+it)}\right|\,|L(3/4-it,f)|\asymp t^{1/2}|L(3/4-it,f)|.
\tag{2.12}
\]
Using the standard GL2 second-moment bound at \(\operatorname{Re}s=3/4\) gives \(\int_T^{2T}|L(1/4+it,f)|^2dt\ll T^{2+\varepsilon}\), and the shifted moment asymptotic predicts \(\asymp T^2\), i.e. order \(T^{2+o(1)}\). This **corrects the Round-16 exponent \(T^{3/2+o(1)}\)** (which would correspond to a gamma ratio \(t^{1/4}\)). On the other hand the signed Euler quotient \(Z(s)=\zeta(2s)/\zeta(s)\) satisfies, at \(s=1/4+it\),
\[
|Z(1/4+it)|^2=\frac{|\zeta(1/2+2it)|^2}{|\chi(1/4+it)|^2|\zeta(3/4-it)|^2},
\]
so under verified RH/384, \(|\zeta(1/2+2it)|\ll_\varepsilon t^\varepsilon\), \(|1/\zeta(3/4-it)|\ll_\varepsilon t^\varepsilon\), and \(|\chi(1/4+it)|\asymp t^{1/4}\), giving \(|Z(1/4+it)|\ll_\varepsilon t^{-1/4+\varepsilon}\) and
\[
\int_T^{2T}|Z(1/4+it)|^2\,dt\ll_\varepsilon T^{1/2+2\varepsilon}
\tag{2.13}
\]
(heuristically \(\asymp T^{1/2}\log T\)). Thus signed Euler quotients can decay on the line while the nonnegative series \(A\) cannot be handled by a scalar functional equation. The full proofs and numerical tables are in `round17/meansquare-proof.md` and `round17/SUMMARY.md`; the cusp paper §2 records the corrected benchmark in its own notation.

## 3. The Witten-root-system tower

### 3.1 The Pythagorean area zeta as a \(B_2\) quotient

Let \(d=m-n\), so \(m=n+d\). The seed conditions become \(d\ge1\) odd, \(n\ge1\), \(\gcd(d,n)=1\), and
\[
\Delta=dn(d+n)(d+2n).
\]
Put \(A(s)=A_{\mathrm{all}}(s)=\sum_{d,n\ge1}[dn(d+n)(d+2n)]^{-s}=\xi_{B_2}(s)\). Then:

**Theorem 3.1.** For \(\operatorname{Re}s>1\),
\[
Z_\Delta(s)=\frac{A(s)}{(1+2^{-2s})\zeta(4s)}.
\tag{3.1}
\]
*Proof.* Let \(A_{\mathrm{odd}}(s)\) be the sum over odd \(d\), \(n\ge1\), with no coprimality condition. Möbius inversion over odd \(g\), using \(\Delta(gd,gn)=g^4\Delta(d,n)\), gives
\[
Z_\Delta(s)=\sum_{d\ \mathrm{odd},\,n}\sum_{g\mid\gcd(d,n)}\mu(g)\Delta(d,n)^{-s}
=\frac{A_{\mathrm{odd}}(s)}{(1-2^{-4s})\zeta(4s)}.
\tag{3.2}
\]
For even \(d=2e\), \(\Delta(2e,n)=4\Delta(n,e)\), so summing over \(e,n\) gives \(A_{\mathrm{even}}(s)=4^{-s}A(s)=2^{-2s}A(s)\), hence \(A_{\mathrm{odd}}=(1-2^{-2s})A\). Substituting into (3.2) and using \((1-2^{-2s})/(1-2^{-4s})=1/(1+2^{-2s})\) proves (3.1). \(\square\)

The same proof with no parity restriction gives \(\sum_{\gcd(d,n)=1}\Delta(d,n)^{-s}=A(s)/\zeta(4s)\); the factor \(1+2^{-2s}\) is forced by \(m+n\) odd. Numerically (3.1) is checked by direct seed sums to \(10^{-12}\) at \(s=2\) and \(10^{-17}\) at \(s=3\).

### 3.2 Poles, residues, exact rational and special values

The following properties of \(A=\xi_{B_2}\) are cited from Au, Bridges–Brindle–Bringmann–Franke, Komori–Matsumoto–Tsumura and Matuzas: \(A\) continues meromorphically to \(\mathbb C\); its poles are simple and lie at \(1/2,1/3\), and \(k/3\) with \(k\le1\), \(k\equiv1,5\pmod6\); it has polynomial vertical growth on every strip; and
\[
\operatorname*{Res}_{s=1/2}A(s)=\frac{\Gamma(1/4)^2}{8\sqrt{2\pi}},\qquad
\operatorname*{Res}_{s=1/3}A(s)=\frac{\zeta(1/3)(1+2^{-1/3})}{3}.
\tag{3.3}
\]
Also \(A(2k)\in\mathbb Q\pi^{8k}\); in particular \(A(2)=\pi^8/302400\) (while \(\zeta_{\mathfrak{so}(5)}(2)=6^2A(2)=\pi^8/8400\)).

The denominator \(D(s)=(1+2^{-2s})\zeta(4s)\) has: (a) zeros of \(1+2^{-2s}\) at \(i\tau_m\), \(\tau_m=\pi(2m+1)/(2\log2)\), giving simple poles of \(1/D\) on \(\operatorname{Re}s=0\); (b) poles at \(\rho/4\) for every zero \(\rho\) of \(\zeta\), including trivial zeros \(-n/2\), and a zero of \(1/\zeta(4s)\) at \(s=1/4\); (c) no collisions between the real \(A\)-poles \(k/3\) and \(\rho/4\). Assuming no accidental cancellation, the principal residues include
\[
\begin{array}{c|c}
s & \operatorname{Res}_s Z_\Delta(s)\\ \hline
1/2 & \dfrac{\Gamma(1/4)^2}{2\pi^2\sqrt{2\pi}}=\dfrac c2\\[2mm]
1/3 & \dfrac{\zeta(1/3)(1+2^{-1/3})}{3(1+2^{-2/3})\zeta(4/3)}=-\dfrac{c'}3\\[2mm]
\rho/4 & \dfrac{A(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})}\\[2mm]
i\tau_m & \dfrac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}
\end{array}
\tag{3.4}
\]
with \(c=\Gamma(1/4)^2/(\sqrt2\,\pi^{5/2})\), \(c'=|\zeta(1/3)|(1+2^{-1/3})/[(1+2^{-2/3})\zeta(4/3)]>0\). At \(s=-n/2\) there is a possible cancellation with trivial zeros of \(A\).

**Corollary 3.2.** For every \(k\ge1\), \(Z_\Delta(2k)\in\mathbb Q\). Indeed \(Z_\Delta(2k)=A(2k)/[(1+2^{-4k})\zeta(8k)]\), with both numerator and \(\zeta(8k)\) rational multiples of \(\pi^{8k}\). Direct summation and rational reconstruction give
\[
Z_\Delta(2)=\frac1{34},\qquad
Z_\Delta(4)=\frac{1437}{1859138},\qquad
Z_\Delta(6)=\frac{20757175}{968383680827}.
\tag{3.5}
\]
For example, \(Z_\Delta(2)=1/34\) follows from \(A(2)=\pi^8/302400\) and \(\zeta(8)=\pi^8/9450\). Evaluations at zero from the continuation formulas include \(Z_\Delta(0)=-3/8\), \(Z_\Delta'(0)=-(\log2)/8\), \(S_R(0)=-5/12\), \(S_R'(0)=\frac12\log2-\frac18\log3\); the \(B_2\) values are quoted conditional on Au–Onodera, and we do not use them in the counting theorems.

**The classical expansion.** Let \(P(X)=\#\{(m,n)\in\mathcal S:\Delta(m,n)\le X\}\). Lambek–Moser, Wild and Zhai give
\[
P(X)=cX^{1/2}-c'X^{1/3}+R(X),
\tag{3.6}
\]
with \(R(X)=O(X^{1/4}\log X)\) (Wild) and \(R(X)=O(X^{127/616}\log^{963/308}X)\) under RH (Zhai; an earlier Müller–Nowak–Menzer exponent was \(127/560\)). Perron plus (3.4) gives a Witten derivation of \(2\operatorname{Res}_{1/2}Z_\Delta=c\) and \(-3\operatorname{Res}_{1/3}Z_\Delta=c'\); the error bounds are quoted, not reproved. Numerically \(c=0.5313399499584218\ldots\) and \(c'=0.2974615529812602\ldots\).

**Formal quarter-zero expansion.** Under RH, simplicity of zeros, \(A(\rho/4)\ne0\), and symmetric truncation, Perron plus (3.4) formally yields
\[
\begin{aligned}
P(X)=&\ cX^{1/2}-c'X^{1/3}
+\sum_{\rho}\frac{A(\rho/4)}{\zeta'(\rho)\,\rho\,(1+2^{-\rho/2})}X^{\rho/4}\\
&+\sum_{m\in\mathbb Z}\frac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)\,i\tau_m}X^{i\tau_m}+O(X^{-1/3}).
\end{aligned}
\tag{3.7}
\]
The \(m\)-sum is log-periodic with period \(16\) since \(\tau_m\log16=2\pi(2m+1)\). Formula (3.7) is **not proved**: it needs vertical growth near \(\operatorname{Re}s=1/8\), control of \(1/\zeta'(\rho)\), convergence of the log-periodic series, and symmetric convergence. What is proved is the pole location: oscillations of the primitive area count occur at quarter-scaled zeros with frequencies \(\gamma/4\) (\(3.5337,5.2555,6.2527,\ldots\)).

### 3.3 The general \(B_2\) and \(G_2\) seed theorem and multiple Witten families

For \(p=(p_1,\dots,p_4)\) put \(D=\sum p_i\), \(\sigma_B(p)=(p_2,p_1,p_4,p_3)\), and
\[
W_p^{B_2}(s)=\sum_{u,v\ge1}u^{-p_1s}v^{-p_2s}(u+v)^{-p_3s}(u+2v)^{-p_4s}.
\]
**Theorem 3.4 (general \(B_2/G_2\) seed theorem; proved).** The prime-index map \((u,v)\mapsto(2v,u)\) gives the exact identity (Round 13 and formalized in Lean, §9)
\[
P_p^{B_2}(s):=\sum_{\gcd(u,v)=1}u^{-p_1s}v^{-p_2s}(u+v)^{-p_3s}(u+2v)^{-p_4s}
=\frac{W_p^{B_2}(s)-2^{-(p_1+p_4)s}W_{\sigma_B p}^{B_2}(s)}
{(1-2^{-Ds})\zeta(Ds)}.
\tag{3.8}
\]
For \(G_2\), with \(\sigma_G(p)=(p_2,p_1,p_5,p_6,p_3,p_4)\), the map \((d,n)\mapsto(3n,d)\) gives the analogous formula
\[
E_p^{G_2}(s)=\frac{W_p^{G_2}(s)-3^{-(p_1+p_5+p_6)s}W_{\sigma_G p}^{G_2}(s)}
{(1-3^{-Ds})\zeta(Ds)}.
\tag{3.9}
\]
When \(p=(1,1,1,1)\) in (3.8) and \(p=(1^6)\) in (3.9), the local factor \((1-q^{-Ds/2})/(1-q^{-Ds})=1/(1+q^{-Ds/2})\) gives the parity/congruence factors \(1/(1+2^{-2s})\) and \(1/(1+3^{-3s})\). In contrast, \(A_2\) is simply-laced: a rational map permuting its three root lines is scalar times a Weyl element, so its determinant is \(\pm\text{scalar}^2\) and no prime-index self-similarity exists; its general seed theorem is simply \(P_p(s)=W_p(s)/\zeta(Ds)\) with \(D=p_1+p_2+p_3\).

With the cited Komori–Matsumoto–Tsumura evaluations, (3.8)–(3.9) yield rational even values for arbitrary exponent tuples. Selected exact values include
\[
P_{(3,1,1,3)}^{B_2}(2)=\frac{641}{1859138},\qquad
P_{(1,3,3,1)}^{B_2}(2)=\frac{4847}{2788707},
\]
\[
P_{(2,1,1,2)}^{B_2}(2)=\frac{13}{4146},\qquad
P_{(1,2,2,1)}^{B_2}(2)=\frac{29}{4146},
\]
and at \(s=4\),
\[
P_{(2,1,1,2)}^{B_2}(4)=\frac{55360397}{5810302084962},\qquad
P_{(1,2,2,1)}^{B_2}(4)=\frac{1401054529}{29051510424810},
\]
plus degree-9 \(G_2\) values
\[
E_{(1,2,2,2,1,1)}^{G_2}(2)=\frac{3964841}{2044508216192},\qquad
E_{(2,1,1,1,2,2)}^{G_2}(2)=\frac{177887}{1022254108096}.
\]
The exact degree-9 \(G_2\) values at \(s=4\) and further tables are in the Round 14, Round 16, and Round 17 reports. The \(B_2\) area-times-side invariants \(F_L=d^2n(d+n)(d+2n)^2\) and \(F_S=dn^2(d+n)^2(d+2n)\) give the coupled identities
\[
P_L(s)=\frac{Z_L(s)-16^{-s}Z_S(s)}{(1-2^{-6s})\zeta(6s)},\qquad
P_S(s)=\frac{Z_S(s)-4^{-s}Z_L(s)}{(1-2^{-6s})\zeta(6s)},
\tag{3.10}
\]
where \(Z_L(s)=Z_{B_2}(2s,s,s,2s)\), \(Z_S(s)=Z_{B_2}(s,2s,2s,s)\), with \(P_L(2)=13/4146\), \(P_S(2)=29/4146\). These are multiple \(B_2\) Witten zetas (not single-variable rank-two Witten zetas), so the KMT multiple-value theorem applies to their even arguments.

**Corrected \(B_2\) relation module (Round 17).** Two Round-16 setup errors are corrected. For \(W_p(2)=W(2p_1,2p_2,2p_3,2p_4)\) all arguments are even, so the KMT (8.69) parity signs are \((-1)^{2p_i}=+1\), not \((-1)^{p_i}\); the pointwise integrand (after factoring \(v^{-2D}\)) is
\[
F_{2p}(x)=x^{-2p_1}(1+x)^{-2p_3}(x+2)^{-2p_4},
\]
not the Round-16 polynomial with \(s_1\); and the five unit-shift rules on a tuple \(p\) act on \(W(p)\), not on \(W(2p)\). Corrected quotient ranks modulo pointwise plus all-plus parity relations for \(D=4,\dots,12\) are
\[
0,\ 2,\ 5,\ 10,\ 14,\ 19,\ 23,\ 28,\ 32.
\tag{3.11}
\]
At \(D=6\) the pointwise relation on the sorted composition list is \(d_2=(0,1,0,1,-2,0,-8,1,1,0)\); the corrected parity rows have rank \(5\), \(d_2\) lies in their mod-product span, and the Round-16 vector
\[
c=(3536,-369,-442,-369,1360,0,-600,2637,-899,0)
\]
is independent (rank \(5\to6\)). The full homogeneous relation space at \(D=6\) has rank **6** over \(\mathbb Q\) (the ten values span \(\mathbb Q\)-rank **4**), with primitive basis
\[
\begin{aligned}
&[0,1,0,1,-2,0,-8,1,1,0],\\
&[3536,-369,-442,-369,1360,0,-600,2637,-899,0],\\
&[884,243,-221,243,-1546,-221,-2832,0,0,884],\\
&[0,9,3,9,31,3,-112,0,0,0],\\
&[0,-135,32,-135,-66,32,0,0,0,0],\\
&[0,10971,0,10971,-6118,0,0,0,0,0].
\end{aligned}
\tag{3.12}
\]
The exact partial-fraction reduction to weight-12 level-2 double zetas gives a 22-term parity-basis certificate for \(c\) with residual \(5.6\times10^{-72}\) at 70 digits; \(c\) is **not** in the generated level-2 double-shuffle plus Euler span (rank \(15\) among \(31\) parity variables). The exact reduction is algebraic, but a short symbolic MZV proof of this extra level-2 double-zeta relation (likely a weight-12 level-2 period-polynomial/modular relation) remains open. Exact \(B_2\) length-class tables degrees \(6\)–\(12\) at \(s=2,4\) were also computed, together with scaled primitive Pythagorean seed sums \(P_{(a,b,b,a)}(s)\); selected degree-12 values at \(s=2\) are
\[
\frac{W_{(1,5,5,1)}(2)}{\pi^{24}}=\frac{4113743}{32307131514201043500000},\quad
\frac{W_{(2,4,4,2)}(2)}{\pi^{24}}=\frac{4611163}{81618016456928952000000},
\]
\[
\frac{W_{(3,3,3,3)}(2)}{\pi^{24}}=\frac{830287}{33082502670541868544000},\quad
\frac{W_{(5,1,1,5)}(2)}{\pi^{24}}=\frac{5250295849}{1058640085457339793408000000}.
\tag{3.13}
\]

**\(A_2\)/Tornheim weights \(12\)–\(14\) (Round 17).** Exact quotient functionals \(L_w\) from ordinary double-shuffle plus Euler \(\zeta(n,1)\) give:
- \(w=12\): \(30\) representatives (\(a\le b\)), \(8\) Eulerian and \(22\) non-Eulerian, quotient dimension \(1\), basis \(\beta=\zeta(10,2)\equiv-\zeta(2,10)\) modulo products, denominators \(\{1,2\}\);
- \(w=13\): \(36\) representatives, **all \(36\) Eulerian**, quotient dimension \(0\) (a new all-Eulerian theorem for depth-2 Tornheim values at weight \(13\));
- \(w=14\): \(42\) representatives, \(7\) Eulerian and \(35\) non-Eulerian, quotient dimension \(2\), basis \(\beta_1=\zeta(10,4)\), \(\beta_2=\zeta(12,2)\), denominators \(\{1,2,4\}\). The seven Eulerian representatives are \((1,1,12),(1,12,1),(2,11,1),(3,10,1),(4,9,1),(5,8,1),(6,7,1)\).
For every composition the beta coordinates are given by
\[
c_{abc}=\sum_{i\le a}\binom{a+b-i-1}{a-i}L(14-i,i)+\sum_{i\le b}\binom{a+b-i-1}{b-i}L(14-i,i)
\]
(all denominators divide \(4\)), with examples \(T(1,2,11)\equiv\beta_2\), \(T(2,2,10)\equiv2\beta_2\), \(T(3,3,8)\equiv-5\beta_2\), \(T(4,4,6)\equiv2\beta_1-24\beta_2\). PSLQ verified all \(36\) weight-13 representatives and \(11\) low-coefficient weight-12 representatives (0 failures); weight-14 full PSLQ was skipped because primitive coefficients reach about \(5\times10^8\).

**New \(G_2\) exact values (Round 17).** Exact tables for all length-class tuples \((a,b,b,b,a,a)\) were extended to \(D=15\) at \(s=2,4\), \(D=18\) at \(s=2,4\), and \(D=21\) at \(s=2\). Examples:
\[
\frac{W_{(1,4,4,4,1,1)}(2)}{\pi^{30}}=\frac{19152444887}{10564558460425628849656425960000000},\qquad
E_{(1,4,4,4,1,1)}(2)=\frac{283264072282749819}{190249216779096482775173120},
\tag{3.14}
\]
\[
\frac{W_{(1,6,6,6,1,1)}(2)}{\pi^{42}}=\frac{8340894114484667}{5512817276937902270390210848074440883628800000000}.
\tag{3.15}
\]
Direct double-sum checks at \(M=35\) for the new \(D=15\) \((1,4)\), \(s=2\) value agree to \(9.3\times10^{-27}\). Denominators grow systematically with \(D\) and \(s\) from KMT Bernoulli combinations; no simple closed product formula beyond the exact KMT binomial algorithm emerged.

**Rank-3 obstruction.** Rank-3 root systems \(A_3,B_3,C_3\) have Weyl/diagram determinant sets \(\{\pm1\}\) and rational arrangement normalizers \(cW\), so any integral normalizer has determinant \(\pm c^3\), excluding prime determinants \(2,3\); two-variable reduced crystallographic reflection arrangements are \(A_1^2\), \(A_2\), \(B_2/C_2\), \(G_2\) with degrees \(\{2,3,4,6\}\), while non-crystallographic \(I_2(m)\) have irrational cross-ratios and other reduced prehomogeneous spaces have nonlinear relative invariants. Thus no new product-root primitive seed zeta arises in rank \(3\), and the two-variable reduced crystallographic degrees remain \(\{2,3,4,6\}\).

### 3.4 The \(A_2\) cubic tower

Let \(T(a,b,c)=\sum_{m,n\ge1}m^{-a}n^{-b}(m+n)^{-c}\) and \(H_p(j,k)=j^{p_1}k^{p_2}(j+k)^{p_3}\), \(D=p_1+p_2+p_3\). Homogeneity gives \(W_p(s)=\zeta(Ds)P_p(s)\) and hence
\[
P_p(s)=\frac{W_p(s)}{\zeta(Ds)},\qquad
Z_{\mathrm{prim}}^{A_2}(s)=\frac{\xi_{A_2}(s)}{\zeta(3s)},\qquad \xi_{A_2}(s)=T(s,s,s).
\tag{3.16}
\]
This is verified coefficientwise through \(n\le60{,}000\) with zero mismatches. Parity sectors use level-2 twisted sums \(W^{\sigma\tau}\) and \(P^{\mathrm{odd,prim}}=A^{\mathrm{odd}}/[(1-2^{-Ds})\zeta(Ds)]\); at \(p=(1,1,1),s=2\) the primitive sectors sum to \(1/3\). The \(A_2\) Witten residues are
\[
\operatorname*{Res}_{s=2/3}\xi_{A_2}=\frac{\Gamma(1/3)^2}{3\Gamma(2/3)}=1.766638750\ldots,\qquad
\operatorname*{Res}_{s=1/2}\xi_{A_2}=\zeta(1/2)=-1.460354509\ldots,
\]
giving the conditional asymptotic
\[
N_{A_2}(X)=1.610981363\ldots X^{2/3}-1.118028089\ldots X^{1/2}+O_\varepsilon(X^{1/6+\varepsilon}).
\tag{3.17}
\]
The even primitive values are \(Z_{\mathrm{prim}}^{A_2}(2n)\) in the Introduction; the symmetric even family satisfies \(T(a,b,c)+T(b,c,a)+T(c,a,b)\in\mathbb Q\pi^{a+b+c}\), for example \(T(2,2,4)+2T(2,4,2)=\pi^8/14175\), and all weight-8 double zetas lie in \(\langle\pi^8,\pi^2\zeta(3)^2,\zeta(3)\zeta(5),\zeta(3,5)\rangle\) with the \(\pi^2\zeta(3)^2\) coefficient vanishing. Rational primitive seeds at \(s=1\) include \(P_{(1,1,1)}=2\), \(P_{(1,1,2)}=1/2\), \(P_{(1,2,1)}=P_{(2,1,1)}=5/4\), \(P_{(1,2,3)}=1/6\), \(P_{(2,2,2)}=1/3\), \(P_{(3,4,1)}=7/12\). Negative-integer behaviour: \(\xi_{A_2}(-n)=0\) for all \(n\ge1\) (Romik/Au), \(\xi_{A_2}(0)=1/3\), hence
\[
Z_{\mathrm{prim}}^{A_2}(0)=-\frac23,\qquad (Z_{\mathrm{prim}}^{A_2})'(0)=0.
\tag{3.18}
\]
Conjecturally \(Z_{\mathrm{prim}}^{A_2}\) has simple zeros at every negative integer, with leading coefficients from Onodera/Au; unlike \(B_2\) and \(G_2\), it has no negative-odd poles.

### 3.5 The \(G_2\) companion

For Eisensteinian seeds \(m>n>0\), \(\gcd(m,n)=1\), \(m\not\equiv n\pmod3\), the \(60^\circ\) triangle has sides
\[
A=m^2+mn+n^2,\quad B=m(m+2n),\quad C=n(2m+n),
\]
and the \(120^\circ\) twin has sides \(A,C,D\) with \(D=m^2-n^2\). One has \(B=C+D\) and
\[
R:=BCD=mn(m-n)(m+n)(2m+n)(m+2n).
\]
The \(60^\circ\) area satisfies \(\Delta=(\sqrt3/4)BC\), so \(\Delta D=(\sqrt3/4)R\). With \(d=m-n\),
\[
P_{G_2}(d,n)=d\,n\,(d+n)\,(d+2n)\,(d+3n)\,(2d+3n)
\]
is the product of the six positive roots of \(G_2\).

**Theorem 3.6 (\(G_2\) identity; proved).** The map \((d,n)\mapsto(3n,d)\) gives \(P_{G_2}(3n,d)=27P_{G_2}(d,n)\), yielding the \(G_2\) identity
\[
S_R(s)=\frac{A_{G_2}(s)}{(1+3^{-3s})\zeta(6s)}=\frac{\zeta_{G_2}(s)}{120^s(1+3^{-3s})\zeta(6s)},
\tag{3.19}
\]
where \(\zeta_{G_2}=120^sA_{G_2}\) since \(K_{G_2}=1!\cdot5!=120\). Moreover
\[
\sum_{\text{seeds}}(\Delta D)^{-s}=\left(\frac4{\sqrt3}\right)^sS_R(s)
=\left(\frac{\sqrt3}{90}\right)^s\frac{\zeta_{G_2}(s)}{(1+3^{-3s})\zeta(6s)}.
\tag{3.20}
\]
The leading poles of \(\xi_{G_2}\) are \(1/3\) and \(1/5\), with residues
\[
\operatorname*{Res}_{1/3}\xi_{G_2}=\frac{\Gamma(1/3)^3}{2^{8/3}3^{3/2}\pi},\qquad
\operatorname*{Res}_{1/5}\xi_{G_2}=\frac{2^{-1/5}+18^{-1/5}}5\,\zeta(1/5),
\]
and further poles at \(k/5\) with \(k\le1\), \(k\equiv1,3,7,9\pmod{10}\). The residue at \(1/5\) and non-vanishing along that family are taken from Au's preprint (including Conjecture 5.6); numerical fits support them. Perron predicts
\[
N_{G_2}(X)=cX^{1/3}+c'X^{1/5}+O_\varepsilon(X^{1/12+\varepsilon}),
\tag{3.21}
\]
with
\[
c=\frac{27\,\Gamma(1/3)^3}{2^{8/3}3^{3/2}\pi\cdot2\pi^2}=0.2537136663\ldots,\qquad
c'=\frac{(2^{-1/5}+18^{-1/5})\zeta(1/5)}{(1+3^{-3/5})\zeta(6/5)}=-0.1238363551\ldots,
\]
conditional on RH plus the \(G_2\) analogue of \((L_*)\) and non-cancellation. Exact enumeration of \(1{,}176{,}390\) seeds to \(10^{20}\) gives residual RMS\(/X^{1/12}=0.32\)–\(0.45\), supporting the \(X^{1/12}\) scale and confirming \(c'\) after fixing \(c\) (relative error \(1.4\times10^{-4}\)). Rational values:
\[
S_R(2)=\frac{115}{1614176},\qquad
S_R(4)=\frac{155147407}{32157134143800832},\qquad
S_R(6)=\frac{1398513499367265425}{4175902883662659256341124206592}.
\tag{3.22}
\]
Direct seed sums match \(S_R(2),S_R(3),S_R(4)\) to \(10^{-23}\)–\(10^{-38}\).

## 4. Quarter-scaled zeros in the \(B_2\) count: theorems and numerical evidence

### 4.1 The smoothed theorem and its RH input

Let \(S_w(X)=\sum_{(m,n)\in\mathcal S}w(\Delta(m,n)/X)\). Mellin inversion gives \(S_w(X)=\frac1{2\pi i}\int_{(c)}\widetilde w(s)Z_\Delta(s)X^s\,ds\) for \(c>1/2\).

**Theorem 4.1 (smoothed quarter-zero theorem).** For every \(w\in C_c^\infty((0,\infty))\), \(\varepsilon>0\), and \(X\ge2\),
\[
S_w(X)=\frac c2\,\widetilde w(1/2)X^{1/2}-\frac{c'}3\,\widetilde w(1/3)X^{1/3}+O_{w,\varepsilon}(X^{1/8+\varepsilon}).
\tag{4.1}
\]
*Proof.* Fix \(\varepsilon\in(0,1/10)\), \(\sigma_0=1/8+\varepsilon/2\). Under RH, \(\zeta(4s)\) has no zeros in \(\operatorname{Re}s\ge\sigma_0\), so \(Z_\Delta\) is meromorphic there with only the poles \(1/2,1/3\). Shift the contour from \(\operatorname{Re}s=c\) to \(\operatorname{Re}s=\sigma_0\); horizontal integrals vanish by rapid decay of \(\widetilde w\). The residues are the two displayed terms by (3.4). On the new line, (2.5) gives \(|A(\sigma_0+it)|\ll|t|^{1-(4/3)\varepsilon}\log|t|\), Titchmarsh's RH bound gives \(|1/\zeta(4(\sigma_0+it))|\ll|t|^{\varepsilon/3}\), and \(1/|1+2^{-2s}|\) is bounded, so \(|Z_\Delta(\sigma_0+it)|\ll|t|^{1-\varepsilon}\log|t|\). With \(|\widetilde w(\sigma_0+it)|\ll(1+|t|)^{-3}\), the vertical integral is
\[
\ll X^{\sigma_0}\int_{\mathbb R}\frac{|Z_\Delta(\sigma_0+it)|}{(1+|t|)^3}\,dt\ll X^{1/8+\varepsilon/2}=O(X^{1/8+\varepsilon}).\qquad\square
\]
The RH input in the proof is supplied by the `openai/math` family 384 development described below; the only non-formalized inputs are Zhai's bound (2.5) and Titchmarsh's standard RH bound for \(1/\zeta\).

**External RH audit (Round 13).** The `openai/math` repository snapshot `0364b3e06d1c3b91010358658966a9ae79491f15` (2026-12-26) contains a 631-file, 78,078-line Lean 4 development of the Extended Riemann Hypothesis for Dedekind zeta functions and Hecke/Artin \(L\)-functions. A copy at `/tmp/opencode/openai384-build` was built with Lean 4.34.1: `lake build OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures` exited 0 (10005 jobs, about 12 minutes; 1082 local modules in the import closure, 199,972 lines). The closure has zero `sorry`/`axiom`/`admit`/`native_decide`/`unsafe`/kernel-skipping devices; `#print axioms` for `riemannHypothesis`, `generalized_riemann_hypothesis`, `extended_riemann_hypothesis`, `exists_heckeLFunction`, `exists_artinLFunction` and `dedekindZeta_criticalLine` returns only `[propext, Classical.choice, Quot.sound]`. The formal statement is genuine Dedekind-zeta ERH, hence classical RH (`Main.lean:24` is Mathlib's `RiemannHypothesis`); the four inputs `primeTarget`, `hasDigitPrimes`, `arithmeticBound`, `gainLowerBound` are proved with no circularity. The audit log is `round13/erh-384-check.md`. Family 384 does **not** formalize Zhai/Titchmarsh growth, \((L_*)\), simplicity, non-cancellation for all zeros, or convergence of (3.7), and gives no effective zero-free region.

**Corollary 4.2 (height-one average).** For \(w_1(y)=(1-y)_+\) one has \(S_{w_1}(X)=X^{-1}\int_0^X P(t)\,dt\) and \(\widetilde w_1(s)=1/[s(s+1)]\), so
\[
\frac1X\int_0^X P(t)\,dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
\tag{4.2}
\]
More generally \(w_k(y)=(1-y)_+^k\) has \(\widetilde w_k(s)=k!/[s(s+1)\cdots(s+k)]\). Without RH, the same contour shift at \(\sigma_0>1/4\) gives \(O_\varepsilon(X^{1/4+\varepsilon})\).

**Theorem 4.3 (unweighted, conditional).** Assume RH and \((L_*)\). Then \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\). *Proof sketch.* Use truncated Perron at height \(T\) for non-integer \(X\), with kernel error \(\ll X^{1+\varepsilon_0}/T+X^cZ_\Delta(c)/T\) (using \(P(Y)\ll Y^{1/2}\log Y\) and coefficient bound \(a_n\ll n^{\varepsilon_0}\)). Under RH only the poles \(1/2,1/3\) are crossed when shifting to \(\sigma_j=1/8+\delta_j\). If \(|Z_\Delta(\sigma_j+it)|\ll T^{\eta_j'}\) on \(1\le|t|\le T\), the vertical integral is \(\ll X^{\sigma_j}T^{\eta_j'}\log T\) and the horizontal sides are negligible. Choose \(T=X^{\tau_j}\) with \(\tau_j=(1-\sigma_j)/(1+\eta_j')\); the exponent is \(1-\tau_j=(\sigma_j+\eta_j')/(1+\eta_j')\to1/8\) as \(j\to\infty\). \(\square\) The mean-square condition (2.4) also suffices via dyadic Cauchy–Schwarz. Neither \((L_*)\) nor (2.4) is proved.

### 4.2 Numerical detection and direct non-cancellation (numerical observations)

All statements in this subsection are finite numerical observations with controlled error, not proofs about all zeros.

**Frequency spectra.** Triangular-smoothed residuals of exact counting streams display Hann-spectrum peaks at \(\gamma_j/d\):
- \(B_2\) area, \(d=4\): 53,069,951 primitive seeds to \(10^{16}\); first 7 peaks at \(\gamma_j/4\) with frequency errors \(\le0.0092\) against resolution \(0.303\), peak/background ratios 2.3–35; null \(p\)-values \(0.0010\)–\(0.0020\).
- \(G_2\) stream, \(d=6\): 1,176,390 seeds to \(10^{20}\); first 7 errors \(\le0.0099\), resolution \(0.195\); null \(p=0.0010\)–\(0.0017\).
- \(A_2\) cubic, \(d=3\): 34,354,045 primitive seeds to \(10^{11}\); first 8 errors \(\le0.0081\), resolution \(0.342\), peak/background up to 81; null \(p=0.0010\)–\(0.0015\).

**Direct non-cancellation.** Using Mellin–Barnes continuations validated against \(A(2)\) and the residues, direct evaluations give:
- \(B_2\): first **20** zeros all nonzero, \(|A_{B_2}(\rho_j/4)|\in[0.23849,5.78775]\), median \(1.87322\). The Round-13 fixed \(T=18\) truncation at \(j=6\)–\(8\) was corrected in Round 14: \(|A(\rho_6/4)|=2.88799\), \(|A(\rho_7/4)|=1.43247\), \(|A(\rho_8/4)|=0.44566\), and the corrected amplitude ratio at \(j=8\) is \(1.016\). Conservative error control is \(<10^{-5}\) (typically \(10^{-6}\)–\(10^{-8}\)), giving a finite lower bound \(|A|>0.23848\).
- \(A_2\): first 8 zeros all nonzero, \(|\xi_{A_2}(\rho_j/3)|\in[1.23821,4.87088]\); predicted amplitudes match observed lines to \(0.1\)–\(3.9\%\), phases \(<0.027\) rad; relative error \(\le1.1\times10^{-9}\).
- \(G_2\): first 8 zeros all nonzero, \(|\xi_{G_2}(\rho_j/6)|\in[0.92140,2.88357]\); predicted amplitudes match first 6 lines to \(0.3\)–\(2.7\%\) (j=7 about \(10\%\), leakage), phases \(<0.06\) rad; relative error \(\le2.7\times10^{-9}\).

For the \(B_2\) stream, predicted residue coefficients \(C_\rho=4A(\rho/4)/[(1+2^{-\rho/2})\rho(\rho+4)\zeta'(\rho)]\) match observed isolated peaks for the first five zeros to \(0.1\)–\(3.7\%\) in amplitude and \(<0.013\) rad in phase; after correction the \(j=6\)–\(8\) amplitude ratios are \(0.996\)–\(1.016\). Predicted versus observed log-amplitudes over the first 20 \(B_2\) lines have Pearson correlation \(0.991\). The continuation formulas used are (with \(0<c<2\sigma\) for \(B_2\))
\[
A_{B_2}(s)=I_c(s)+[F_B(s,1-s)+F_B(s,3s-1)]\zeta(4s-1),
\]
where \(F_B(s,z)=\int_0^\infty[(1+x)(1+2x)]^{-s}x^{z-1}\,dx=2^{-s}B(2s-z,z)\,{}_2F_1(s,2s-z;2s;1/2)\) and \(I_c(s)=(2\pi i)^{-1}\int_{(c)}F_B(s,z)\zeta(s+z)\zeta(3s-z)\,dz\); analogous endpoint-subtracted continuations are used for \(A_2\) and \(G_2\). These continuations are numerically validated, not formally proved here.

## 5. Theta-lattice primitive zetas

Let \(L\subset\mathbb R^r\) be an even positive-definite integral lattice, \(\theta_L(q)=\sum_{n\ge0}r_L(n)q^n\) with \(q=e^{2\pi i\tau}\) and \((v,v)=2n\). Every \(v\ne0\) is uniquely \(v=dw\) with \(w\) primitive.

**Theorem 5.1 (primitive theta zetas; proved given theta modularity).** One has
\[
r_L^{\mathrm{prim}}(n)=\sum_{d^2\mid n}\mu(d)\,r_L(n/d^2),\qquad
Z_L^{\mathrm{prim}}(s)=\frac{Z_L(s)}{\zeta(2s)},\qquad
Z_L(s)=\sum_{n\ge1}r_L(n)n^{-s}.
\tag{5.1}
\]
This is the \(d=2\) row of Theorem 2.1; the rank \(r\) controls the main pole, not the scale. Theta modularity gives meromorphic continuation with at most a simple pole at \(s=r/2\) and residue
\[
\operatorname*{Res}_{s=r/2}Z_L(s)=\frac{(2\pi)^{r/2}}{\Gamma(r/2)\sqrt{\det L}},
\tag{5.2}
\]
and polynomial vertical growth on compact strips. Hence \(Z_L^{\mathrm{prim}}\) has poles at \(\rho/2\) with residue \(Z_L(\rho/2)/(2\zeta'(\rho))\) unless cancelled, and under RH the smoothed primitive count satisfies \(O_{w,\varepsilon}(X^{1/4+\varepsilon})\) whenever \(Z_L\) has polynomial growth (theta modularity supplies it). At \(s=0\), the \(-1\) in \(\theta_L-1\) gives \(Z_L(0)=-1\), hence universally
\[
Z_L^{\mathrm{prim}}(0)=\frac{-1}{\zeta(0)}=2.
\tag{5.3}
\]

Explicit theta/zeta formulas (verified coefficientwise against PARI `qfrep` for \(n\le60\) with zero mismatches) are:
\[
\begin{array}{c|c}
L & Z_L(s)\\ \hline
A_2 & 6\zeta(s)L(s,\chi_{-3})\\
D_4 & 24(1-2^{1-s})\zeta(s)\zeta(s-1)\\
E_6 & 81\zeta(s-2)L(s,\chi_{-3})-9\zeta(s)L(s-2,\chi_{-3})\\
E_8 & 240\zeta(s)\zeta(s-3).
\end{array}
\tag{5.4}
\]
For \(E_7\), \(\theta_{E_7}=b_0+126b_1\in M_{7/2}(\Gamma_0(4))\), where \(b_0\) is Cohen–Eisenstein and \(b_1\) a second Eisenstein basis element (cusp space \(0\)); there is no Euler product and primitive counts are non-multiplicative. The lattice \(F_4\) is odd (short roots norm \(1\)), while \(\sqrt2F_4\) has the same theta series as \(D_4\). Primitive representation formulas include \(A_2\): \(r^{\mathrm{prim}}(n)=6\,2^{\omega_1(n)}\) if no \(p\equiv2\pmod3\) divides \(n\) and \(9\nmid n\), else \(0\); \(D_4\): for \(n=2^\epsilon m\), \(r^{\mathrm{prim}}(n)=24m\prod_{p\mid m}(1+1/p)\) if \(\epsilon\le1\), else \(0\); and \(E_8\):
\[
r_{E_8}^{\mathrm{prim}}(n)=240n^3\prod_{p\mid n}(1+p^{-3}).
\tag{5.5}
\]

Exact primitive values include \(Z_{A_2}^{\mathrm{prim}}(2)=40\sqrt3\,\pi^{-2}\,\mathrm{Cl}_2(\pi/3)\), \(Z_{D_4}^{\mathrm{prim}}(1)=-72\log2/\pi^2\), \(Z_{D_4}^{\mathrm{prim}}(3)=2835\zeta(3)/\pi^4\), \(Z_{D_4}^{\mathrm{prim}}(4)=2205\zeta(3)/\pi^4\), \(Z_{E_6}^{\mathrm{prim}}(2)=-45(81L(2,\chi_{-3})+\pi^2)/\pi^4\), \(Z_{E_8}^{\mathrm{prim}}(2)=-300/\pi^2\), \(Z_{E_8}^{\mathrm{prim}}(5)=3742200\zeta(5)/\pi^8\), and \(Z_{E_8}^{\mathrm{prim}}(6)=(162162000/691)\zeta(3)/\pi^6\). The \(A_2\) primitive summatory constant is \(12/(\pi\sqrt3)\); \(D_4\) is \(90/\pi^2\); \(E_8\) is \(6300/\pi^4\). For \(E_7\), \(\operatorname{Res}Z_{E_7}=64\pi^3/15\), primitive residue \(64\pi^3/(15\zeta(7))\), summatory constant \(128\pi^3/(105\zeta(7))=37.4851538\ldots\).

**The \(E_8\) growth obstruction.** On \(\operatorname{Re}s=1/4\), under RH/Lindelöf, \(Z_{E_8}^{\mathrm{prim}}(s)=240\zeta(s)\zeta(s-3)/\zeta(2s)\) satisfies \(|Z|\asymp t^{7/2+o(1)}\) (\(\zeta(s)\sim t^{1/4}\), \(\zeta(s-3)\sim t^{13/4}\) by functional equation). Truncated Perron with \(|Z|\lesssim t^A\) gives exponent \(e(\sigma)=\sigma+A(k-\sigma)/(A+1)\); at \(\sigma=1/4\), \(A_{\rm RH}=7/2\) gives \(e_{\rm RH}=19/6\) (convexity \(A=29/8\) gives \(118/37\)). Thus the sharp unweighted \(O(X^{1/4+\varepsilon})\) is blocked. Among even lattices, rank \(1\) gives \(Z_L=2m^{-s}\zeta(2s)\), so \(Z_L^{\mathrm{prim}}=2m^{-s}\) cancels the denominator completely and has no scaled zeros; for rank \(r\ge2\) the modular weight \(k=r/2\ge1\) forces \(t^{(r-1)/2+o(1)}\) growth on \(\operatorname{Re}s=1/4\). Hence no root lattice or holomorphic theta form of weight \(k\ge1\) gives subpolynomial growth while retaining scaled zeros.

## 6. Cusp-form quotients: pure scaled-zero waves

Let \(f\) be a normalized cusp newform of weight \(k\), level \(N\), trivial character, with \(a_1=1\), \(\lambda_f(n)=a_n/n^{(k-1)/2}\), and \(L(s,f)=\sum_{n\ge1}\lambda_f(n)n^{-s}\). By Deligne, \(|\lambda_f(n)|\le d(n)\), and \(L(s,f)\) is entire with completed functional equation
\[
\Lambda(s,f)=\left(\frac{\sqrt N}{2\pi}\right)^s\Gamma(s+(k-1)/2)L(s,f)=\varepsilon_f\Lambda(1-s,f).
\]
Define \(Z_{f,d}(s)=L(s,f)/\zeta(ds)\).

**Proposition 6.1 (divisor; proved).** \(Z_{f,d}\) is meromorphic on \(\mathbb C\). At \(s=\rho/d\) (zero \(\rho\) of \(\zeta\) of multiplicity \(m_\rho\)) it has a pole of order \(\max(0,m_\rho-\operatorname{ord}_{\rho/d}L)\); if \(\rho\) is simple and \(L(\rho/d,f)\ne0\), the residue is
\[
\operatorname*{Res}_{s=\rho/d}Z_{f,d}(s)=\frac{L(\rho/d,f)}{d\,\zeta'(\rho)}.
\tag{6.1}
\]
At \(s=1/d\) it has a zero of order \(1+\operatorname{ord}_{1/d}L\ge1\); at \(s=-2m/d\) it has poles from trivial zeros of \(\zeta\) unless cancelled by \(L\); at \(s=0\), \(Z_{f,d}(0)=-2L(0,f)\) finite; there is no pole at \(s=1\). Under RH for \(\zeta\), there are no poles in \(\operatorname{Re}s>1/(2d)\).

**Smoothed theorem and unweighted status.** Since \(1/\zeta(ds)=\sum_{m\ge1}\mu(m)m^{-ds}\), for \(\operatorname{Re}s>1\) the coefficient is \(b_n=\sum_{m^d\mid n}\mu(m)\lambda_f(n/m^d)\). For \(w\in C_c^\infty(0,\infty)\) and \(\widetilde w(s)=\int_0^\infty w(y)y^{s-1}dy\), Mellin inversion and a contour shift to \(\operatorname{Re}s=1/(2d)+\varepsilon\) give, under RH for \(\zeta\) (supplied by family 384) and polynomial growth of \(L(f,s)\),
\[
\sum_{n\ge1}b_nw(n/X)=O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}).
\tag{6.2}
\]
There is **no main term**: the cusp quotient is a pure scaled-zero object. Convexity gives polynomial growth \(|L(\sigma+it,f)|\ll (N(1+|t|)^2)^{(1-\sigma)/2+\varepsilon}\) for \(0\le\sigma\le1\), so the growth input here is unconditional; under RH, Borel–Carathéodory supplies the polynomial bound for \(1/\zeta(ds)\). If one shifts below \(1/(2d)\) and assumes absolute convergence (e.g. Lindelöf/FE), the weighted sum has the zero-sum form
\[
\sum_{n\ge1}b_nw(n/X)=\sum_\rho\frac{L(\rho/d,f)}{d\zeta'(\rho)}\widetilde w(\rho/d)X^{\rho/d}+O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}),
\tag{6.3}
\]
with the usual horizontal-segment avoidance. For the triangular weight \(w_1\), the coefficient is \(C_\rho=dL(\rho/d,f)/[\rho(\rho+d)\zeta'(\rho)]\). Unweighted truncated Perron gives only exponents \(2d/(4d-1)\) from convexity (\(4/7,8/15,12/23\) for \(d=2,4,6\)) and \(1/2\) from Lindelöf+FE; the sharp \(X^{1/(2d)+\varepsilon}\) requires an \(A=0\) / \((L^*)\)-type input and remains open.

**Numerical spectra and direct values (numerical).** Using exact coefficients to \(N_{\max}=10^7\) for \(\Delta=\eta^{24}\), \(32.2.a.a=\eta(4z)^2\eta(8z)^2\) (CM by \(\mathbb Q(i)\)) and \(9.4.a.a=\eta(3z)^8\) (CM by \(\mathbb Q(\sqrt{-3})\)), Hann spectra of triangular-smoothed \(Z_{f,d}\) peak at \(\gamma_j/d\): at \(d=2\) peak/background 42–65 with frequency errors \(0.001\)–\(0.008\) and null \(p\approx0.0008\)–\(0.0014\); at \(d=4\) the first three lines are mostly resolved (ratios 1.6–15.8, errors \(\lesssim0.02\)); at \(d=6\) the resolution \(0.4075\) limits higher lines, though the first lines remain visible. Direct Mellin/Fricke evaluation gives all 36 tested \(L(\rho_j/d,f)\) nonzero, with \(|L(\rho_j/d,f)|\in[0.921,5.160]\) for \(j\le4\), three forms, \(d=2,4,6\); predicted amplitudes/phases match isolated lines within \(0.3\)–\(10\%\) and mostly \(<0.03\) rad. Also \(L(0,\Delta)=0.7347229296\ldots\), \(L(0,32.2.a.a)=0.3719873859\ldots\), \(L(0,9.4.a.a)=0.6143655002\ldots\), giving \(Z_{f,d}(0)=-2L(0,f)\).

**Aligned Selberg product.** With the Selberg zeros at \(\rho/2\) (§7), the aligned product for \(D=d/2\) is \(F_{f,D}(s)=L(s,f)Z_S(Ds)/\zeta(2Ds)\), which is holomorphic on \(\operatorname{Re}s>0\) given the standard Selberg divisor: Selberg zeros at \(\rho/(2D)=\rho/d\) cancel the \(1/\zeta(ds)\) poles; Maass zeros become zeros at \(1/d\pm2ir_j/d\); \(s=1/d\) is finite nonzero; and for \(d=2,4,6\) there is a new simple zero at \(2/d\). The literal product \(Z_{f,d}(s)Z_S(ds)\) does not cancel the \(\rho/d\) poles.

## 7. Selberg/Maass spectra and cancellation

Let \(Z_S(s)=\det(1-L_s^2)\) be the Selberg zeta of the modular surface \(\mathrm{PSL}_2(\mathbb Z)\backslash\mathbb H\), with the standard divisor in \(\operatorname{Re}s>0\): zeros at \(s=1\) (simple), at \(s=1/2\pm ir_j\) (Maass cusp forms, multiplicity \(m_j\)), and at \(s=\rho/2\) (multiplicity \(m_\rho\)); and a simple pole at \(s=1/2\). Negative integers are zeros, not poles (with multiplicities \(\mu_n\) determined by the scattering determinant \(\varphi(s)=\sqrt\pi\,\Gamma(s-1/2)\zeta(2s-1)/[\Gamma(s)\zeta(2s)]\), which satisfies \(\varphi(1/2)=-1\)).

**Theorem 7.1 (Maass-isolating quotient; proved given the Selberg divisor).** For each integer \(d\ge1\),
\[
N_d(s)=\frac{Z_S(ds)}{(s-1/d)\zeta(2ds)},\qquad
P_d(s)=\frac1{N_d(s)}=\frac{(s-1/d)\zeta(2ds)}{Z_S(ds)},\qquad
Q_d(s)=\frac{\zeta(2ds)}{Z_S(ds)}.
\tag{7.1}
\]
Then \(N_d\) is holomorphic on \(\operatorname{Re}s>0\) with zeros exactly at \(s=1/(2d)\pm ir_j/d\) (multiplicity \(m_j\)) and no others; \(P_d\) has simple poles precisely there and no zeros in \(\operatorname{Re}s>0\). The scaling identities
\[
N_d(s)=dN_1(ds),\qquad P_d(s)=\frac1dP_1(ds),\qquad Q_d(s)=Q_1(ds)
\tag{7.2}
\]
hold. *Proof.* With \(w=ds\): at \(s=1/d\), the factor \((s-1/d)\) cancels the simple zero of \(Z_S(ds)\); at \(s=\rho/(2d)\), \(\zeta(2ds)\) and \(Z_S(ds)\) have zeros of the same order; at \(s=1/(2d)\), the simple pole of \(Z_S(ds)\) is cancelled by the pole of \(\zeta(2ds)\); the remaining zeros in \(\operatorname{Re}s>0\) are the Maass zeros \(w=1/2\pm ir_j\). \(\square\)

**Proposition 7.2 (positivity, generalized coefficients, and scaling; proved given the Selberg divisor).** \(P_d\) cannot be an ordinary Dirichlet series with nonnegative coefficients: \(P_d\) has no real positive singularity (complex poles only on \(\operatorname{Re}=1/(2d)\); e.g. \(P_1(1)=\zeta(2)/Z_S'(1)=0.3862636297730653\ldots\)), whereas Landau's theorem would force a singularity at the abscissa of convergence. However \(Q_d\) has the absolutely convergent, normally convergent on every \(\operatorname{Re}s\ge1/d+\delta\), positive generalized expansion
\[
Q_d(s)=\sum_{n\ge1}\sum_M w(M)\,(n^2N_M)^{-ds},\qquad
w(M)=\prod_P w_P(M_P)>0,\quad
w_P(M)=\prod_{j=1}^{M_P}(1-N(P)^{-j})^{-1}>0,
\tag{7.3}
\]
over finitely supported multiplicity vectors \(M=(M_P)\) of primitive closed geodesics with norms \(N_M=\prod_PN(P)^{M_P}\) (quadratic units, e.g. \(N(P)=\phi^4=(7+3\sqrt5)/2\)). It comes from the \(q\)-binomial identity \(\prod_{k\ge0}(1-xq^k)^{-1}=\sum_{M\ge0}x^M/\prod_{j=1}^M(1-q^j)\) at \(q=N(P)^{-1}\) and \(\zeta(2ds)=\sum_{n\ge1}n^{-2ds}\); at \(\operatorname{Re}s=1/d\) it carries the simple positive pole \(R_1/d\), \(R_1=\zeta(2)/Z_S'(1)\). With the Ruelle zeta \(R(w)=\prod_P(1-N(P)^{-w})^{-1}\) and Mayer's determinant,
\[
Q_d=\zeta(2ds)\prod_{k\ge0}R(ds+k)
=\zeta(2ds)\det(1-L_{ds})^{-1}\det(1+L_{ds})^{-1}
=\zeta(2ds)\det(1-L_{ds}^2)^{-1},
\]
\[
P_d=(s-1/d)\zeta(2ds)\det(1-L_{ds}^2)^{-1}.
\tag{7.4}
\]
The scaling identities are \(N_d(s)=dN_1(ds)\), \(P_d(s)=P_1(ds)/d\), \(Q_d(s)=Q_1(ds)\); poles are \(1/d\) and \(1/(2d)\pm ir_j/d\), and the positive count satisfies \(C_d(X)=C_1(X^{1/d})\), where \(C_1(Y)=\sum_{n^2N_M\le Y}w(M)\). The Perron amplitude \(c_j=\operatorname{Res}_{w_j}Q_1/w_j\) is independent of \(d\); only the frequency \(r_j/d\) and decay \(X^{1/(2d)}\) change:
\[
C_d(X)=R_1X^{1/d}+2\operatorname{Re}\sum_{j\ge1}c_jX^{1/(2d)}e^{ir_j\log X/d}+\cdots,
\tag{7.5}
\]
where \(w_j=1/2+ir_j\), \(\operatorname{Res}_{w_j}Q_1=\zeta(1+2ir_j)/Z_S'(w_j)\). Maass poles are zeros of \(\det(1-L_{ds}^2)\), i.e. \(\pm1\) eigenfunctions of Mayer's transfer operator; the operator is infinite-dimensional nuclear, and no exact finite-dimensional operator or quantum graph is claimed. The exact operator trace identity for \(\operatorname{Re}w>1\),
\[
-\log\det(1-L_w^2)=\sum_{m\ge1}\frac{\operatorname{Tr}(L_w^{2m})}{m},
\tag{7.6}
\]
was verified numerically at \(w=2,3\) (\(m\le8\) matches \(\log Z_S(w)\) to \(2.9\times10^{-14}\) and \(3.1\times10^{-23}\)); finite \(N\times N\) Mayer matrices reproduce the \(\pm1\) crossings and residues geometrically (e.g. \(|\lambda_N+1|\) drops \(1.5\times10^{-3}\to1.3\times10^{-12}\) for \(j=1\), \(N=20\to42\)), but coefficients are not positive at finite \(N\) and positivity holds only in the \(N\to\infty\) limit.

**Theorem 7.3 (Maass II spectra and residues; numerical, with conditional asymptotics).** Newton refinement of \(Z_S(1/2+ir)=0\) via Mayer determinants at \(N=42,\dots,75\) gives the first ten zeros, parities \(\varepsilon_j\) of \(M_N(w_j)\), and residues \(\operatorname{Res}_{w_j}Q_1=\zeta(1+2ir_j)/Z_S'(w_j)\):
\[
\begin{array}{c|r|r|r|r|r|r}
j&r_j&\lambda_j=\tfrac14+r_j^2&\varepsilon_j&\operatorname{Re}\operatorname{Res}_{w_j}Q_1&\operatorname{Im}\operatorname{Res}_{w_j}Q_1&|Z_S'(w_j)|\\ \hline
1&9.53369526135303&91.1413453363&-1&0.532590416287&-0.136123676277&2.81596\\
2&12.1730083247227&148.432131674&-1&0.253655092152&+0.057817267187&2.82687\\
3&13.7797513516446&190.131547313&+1&0.318296686677&+0.169794061054&5.68788\\
4&14.3585095185363&206.416795594&-1&0.106156880879&-0.263044667542&6.01356\\
5&16.1380731679864&260.687405575&-1&0.098653812707&+0.149597693677&3.48498\\
6&16.6442592016031&277.281364370&-1&0.175327443975&-0.076683282683&3.25254\\
7&17.7385633804780&314.906630803&+1&0.147582814656&+0.093653568291&11.63147\\
8&18.1809178345328&330.795773306&-1&0.111972557393&-0.108967068181&10.27864\\
9&19.4234814708221&377.521632447&+1&-0.018856965471&+1.00590442660&1.22675\\
10&19.4847138547385&379.904074001&-1&0.313024070371&-0.988662582063&1.21668
\end{array}
\tag{7.7}
\]
Even forms are \(j=3,7,9\); the others are odd. The spikes in \(|\operatorname{Res}Q_1|\) at \(j=9,10\) track small \(|Z_S'|\) from the close zero pair \(r_9,r_{10}\) (\(\Delta r\approx0.061\)), not a special \(\lambda_j\); \(|\operatorname{Res}Q_1|\) is not monotone in \(\lambda_j\), and \(c_j=\operatorname{Res}_{w_j}Q_1/w_j\) has no linear phase law. The residues combine \(\zeta(1+2ir_j)\) with \(1/Z_S'(w_j)\). Further rational/scattering checks include \(Z_S'(1/4)=-29.8167906968\), \(Z_S'(1/3)=34.7356362749\), \(Z_S'(2/5)=165.988060799\), \(Z_S(2/3)=-5.8551078550233162\pm9\times10^{-15}\), \(Z_S(3/5)=-12.823550472283024\pm3.2\times10^{-14}\), \(Z_S'(1)=4.258578701325428\), \(\operatorname{Res}_{1/2}Z_S=-1.8876042733414095\), \(\varphi(1/2)=-1\), and \(|\varphi(s)\varphi(1-s)-1|\le3.2\times10^{-61}\) at tested rationals. The positive expansion was verified at \(s=5\): with \(682\) terms \(x\le10^4\), \(\sum_{x\le10^4}c_xx^{-5}=1.00107658352062580\) versus Mayer \(Q_1(5)=1.00107658352062542\), difference \(3.8\times10^{-16}\). For \(W\in C_c^\infty(0,\infty)\), contour shifting gives, **conditional on polynomial vertical growth of \(Q_1\) and convergence of the residue series**,
\[
C_1(Y;W)=R_1Y\widehat W(1)+2\operatorname{Re}\sum_{j\ge1}\rho_j\widehat W(w_j)Y^{w_j}+O(Y^\sigma)
\tag{7.8}
\]
for every \(0<\sigma<1/2\), where \(\rho_j=\operatorname{Res}_{w_j}Q_1\); there are no poles at \(\rho/2\) because \(\zeta(2s)\) cancels the Selberg zeros there. The sharp unweighted expansion \(C_1(Y)=R_1Y+2\operatorname{Re}\sum_jc_jY^{1/2+ir_j}+\text{remainder}\) is formal/stronger-conditional (atom jumps and only \(1/s\) vertical decay); the computed unweighted count through \(Y=10^4\) has the predicted \(O(\sqrt Y)\) scale but omitted higher Maass terms and sharp-cutoff jumps dominate the residual, so it is not a clean detection. No RH, zero-free strip, or simplicity is used beyond the standard Selberg divisor.

**Theorem 7.4 (exact Selberg cancellation; proved given the standard Selberg divisor).** In \(\operatorname{Re}s>0\),
\[
Z_\Delta(s)Z_S(2s)\quad\text{has only the simple pole }s=1/3
\quad\text{with residue }Z_S(2/3)(-c'/3),
\tag{7.9}
\]
\[
S_R(s)Z_S(3s)\quad\text{has only the simple pole }s=1/5
\quad\text{with residue }Z_S(3/5)\operatorname*{Res}_{1/5}S_R.
\tag{7.10}
\]
No simplicity or non-cancellation hypotheses are needed for the cancellation itself. Indeed, using \(N_d\) and (3.1), (3.19),
\[
Z_\Delta(s)Z_S(2s)=\frac{A_{B_2}(s)(s-1/2)}{1+2^{-2s}}\,N_2(s),\qquad
S_R(s)Z_S(3s)=\frac{A_{G_2}(s)(s-1/3)}{1+3^{-3s}}\,N_3(s).
\tag{7.11}
\]
The remaining \(\operatorname{Re}s>0\) zeros of these products are the rescaled Maass zeros \(1/4\pm ir_j/2\) and \(1/6\pm ir_j/3\) plus zeros of \(A_{B_2},A_{G_2}\); non-cancellation at \(1/4,1/6\) and the first Maass points was checked numerically (finite observations). The product values include \(F_B(1/2)=cZ_S'(1)=2.2627529940562541\), \(F_G(1/3)=3Z_S'(1)\operatorname{Res}_{1/3}S_R=1.0804596156025829\), \(F_B(1/4)=-9.496976460657045\), \(F_G(1/6)=-12.282486558032412\). This cancellation improves the convolution series, but **does not** add Maass terms to the smoothed primitive Pythagorean count: Perron for \(Z_\Delta=F_B/Z_S(2s)\) sees poles of \(Z_\Delta\), and \(Z_\Delta\) is analytic at Maass points.

## 8. Function-field inverse theorems and class-group twists

### 8.1 The PID inverse theorem

Let \(C/\mathbb F_q\) be a smooth projective curve (\(q\) odd) with a rational point \(\infty\), let \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\), let \(g\) be the genus, let \(h=\#\mathrm{Pic}^0(C)(\mathbb F_q)=P_C(1)\), and put \(x=q^{-s}\). Assume first \(h=1\), so \(A\) is a PID. Write
\[
a_n=[x^n]\zeta_A(s)=\frac{q^{\ell(n\infty)}-q^{\ell((n-1)\infty)}}{q-1}\quad(n\ge1),\qquad
Z_>^{\mathrm{all}}(x)=\sum_{a>b\ge0}a_a a_b x^{3a+b},
\]
where \(a_0=1\), \(a_1=0\) for \(g\ge1\), and \(\ell(n\infty)=\dim_{\mathbb F_q}L(n\infty)\). The Pythagorean height \(H(m,n)=\deg(mn(m^2-n^2))\) gives \(H=3a+b\) for \(\deg m=a>\deg n=b\), and primitivity (ideal gcd \(1\)) yields the function-field instance of (2.1):
\[
P_C(x^4)\,Z_>^{\mathrm{prim}}(x)=(1-qx^4)\,Z_>^{\mathrm{all}}(x).
\tag{8.1}
\]

**Theorem 8.1 (inverse theorem; proved).** With \(h=P_C(1)=1\) and \(v=\operatorname{ord}_{x=0}Z_>^{\mathrm{all}}(x)=3\min\{a\ge1:a_a\ne0\}\le3(g+1)\), the primitive asymmetric height series determines \(P_C\):
\[
P_C(y)=\frac{(1-qy)\,Z_>^{\mathrm{all}}(x)}{Z_>^{\mathrm{prim}}(x)}\Big|_{y=x^4}\in\mathbb Q[y],\qquad \deg P_C\le2g,
\tag{8.2}
\]
with coefficients recovered uniquely from \([x^h]Z_>^{\mathrm{prim}}\) for \(h\le H_0:=v+8g\le11g+3\) (for \(g=1\), \(H_0=14\)). If \(P_C\) has a repeated root of multiplicity \(m\), the reconstruction retains \((1-\alpha y)^m\) and the error becomes \(O(H^{m-1}q^{H/8})\). *Proof.* Rearranging (8.1) gives (8.2); writing \(P_C(x^4)S(x)=1-qx^4\) for \(S=Z_>^{\mathrm{prim}}/Z_>^{\mathrm{all}}=\sum s_kx^k\) and matching fourth-power coefficients determines the coefficients of \(P_C\) recursively from \(s_4,s_8,\dots,s_{8g}\), hence from primitive coefficients through \(h\le v+8g\). \(\square\)

**\(\mathbb F_3\) elliptic test.** For \(E:y^2=x^3+2x+2\) over \(\mathbb F_3\) one has \(\#E(\mathbb F_3)=1\), hence \(A\) is a PID. Exact primitive coefficients through height \(18\) are
\[
\begin{array}{c|rrrrrrrr}
h&6&9&11&12&14&15&17&18\\ \hline
c_h&3&9&27&27&72&324&216&945
\end{array}
\]
(all other \(h\le18\) zero). Dividing by \(Z_>^{\mathrm{all}}\) gives \(S(x)=1-3x^8-9x^{12}+\cdots\), and (8.2) reconstructs \(P_C(y)=1-3y+3y^2\) from heights \(14\) or \(18\). The all-pair theorem is tightened as follows: with
\[
D(x)=\frac{q-3}{q-1}\sum_{a\ge0}a_a^2x^{4a}
=\frac{q-3}{q-1}\Big(\sum_{a<2g}a_a^2x^{4a}+\frac{q^{2g}x^{8g}}{1-q^2x^4}\Big),
\]
one has \(Z_{\mathrm{all}}^{\mathrm{ord,norm}}(x)=4Z_>^{\mathrm{all}}(x)+D(x)\) and
\(Z_{\mathrm{all}}^{\mathrm{ord,prim}}=(1-qx^4)(4Z_>^{\mathrm{all}}+D)/P_C(x^4)\). For \(q=3\), \(D\equiv0\); in general \(D\) introduces no new pole radius. Pole radii are \(q^{-1/2}\) (from \(1-q^2x^4\)), \(q^{-1/3}\) (from \(1-qx^3\)), \(q^{-1/8}\) (from \(P_C(x^4)\), the scaled Frobenius eigenvalues), and a zero at \(q^{-1/4}\). With simple roots of \(P_C\),
\[
\sum_{h\le H}[x^h]Z_{\mathrm{all}}^{\mathrm{ord,prim}}(x)
=q^{H/2}P_{1/2}(H)+q^{H/3}P_{1/3}(H)+O(q^{H/8}),
\tag{8.3}
\]
with periodic/quasi-polynomial \(P_{1/2},P_{1/3}\) of periods \(4,3\); multiplicity \(m\) gives \(O(H^{m-1}q^{H/8})\).

**Class-number-one rigidity.** Over \(\mathbb F_3\), if \(h=1\) and \(C(\mathbb F_3)\ne\varnothing\), then \(C\) has at most one rational point (two would give a degree-one map to \(\mathbb P^1\)). Hence \(N_1=1\); pairing Frobenius eigenvalues \(\sqrt3 e^{\pm i\theta_j}\) gives \(\sum x_j=\sqrt3/2\) and \(h=\prod_j(4-2\sqrt3 x_j)=1\) with \(x_j=\cos\theta_j\in[-1,1]\). Since \((\log(4-2\sqrt3x))''=-12/(4-2\sqrt3x)^2<0\), the minimum occurs at an extreme point, yielding an elementary lower bound \(>1\) for every \(g\ge2\) (for \(g=2\), \(2.3923>1\)). Thus **no genus \(g\ge2\) curve over \(\mathbb F_3\) has \(\#\mathrm{Jac}(C)(\mathbb F_3)=1\)** (the \(N_1=0\) case is analogous). By the known classification of positive-genus class-number-one function fields (Leitzel–Madan–Queen; Stirpe; Mercuri–Stirpe; Shen–Shi), over odd finite fields the only positive-genus class-number-one affine coordinate ring is the genus-one field over \(\mathbb F_3\). Exhaustive searches (all \(531{,}441\) normalized plane quartics; \(19{,}683\) genus-4 hyperelliptic models) agree; these are consistency checks, not the proof.

### 8.2 Twisted class-group inverse theorem

When \(h>1\), the scalar quotient \(Q_0/\zeta_A(x^4)\) fails (for \(E:y^2=x^3+x\) over \(\mathbb F_3\), \(h=4\), its coefficient at height \(13\) is \(-27\) though both \(Q_0\) and \(P_0\) vanish there). The obstruction is that a gcd ideal \(E=(m,n)\) need not be principal, so the residual pair has class \(-[E]\). Let \(\mathrm{Cl}=\mathrm{Cl}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)\), and define for \(k\in\mathrm{Cl}\)
\[
A_n(k)=\#\{D\ge0:\infty\notin\mathrm{supp}(D),\ \deg D=n,\ [D-n\infty]=k\},\quad
\zeta_k(x)=\sum_{n\ge0}A_n(k)x^n,
\]
\[
L_A(x,\chi)=\sum_{n\ge0}b_n(\chi)x^n,\qquad b_n(\chi)=\sum_{k\in\mathrm{Cl}}\chi(k)A_n(k),
\]
and
\[
P_k(x)=\sum_{u>v\ge0}R_{u,v}(k)x^{3u+v},\qquad
Q_k(x)=\sum_{u>v\ge0}A_u(k)A_v(k)x^{3u+v},
\]
where \(R_{u,v}(k)\) counts coprime effective divisors \(M,N\) of degrees \(u,v\) in class \(k\). Decomposing an arbitrary pair by its common divisor gives the convolution, and Fourier inversion gives:

**Theorem 8.3 (general class-group convolution; proved).** For every smooth projective \(C/\mathbb F_q\) with rational point \(\infty\) and every class group \(\mathrm{Cl}=\mathrm{Cl}(A)\),
\[
Q_k(x)=\sum_{l\in\mathrm{Cl}}\zeta_l(x^4)\,P_{k-l}(x),
\qquad
\widehat Q(\chi;x)=L_A(x^4,\chi)\,\widehat P(\chi;x),
\tag{8.4}
\]
and the strictly ideal-primitive pair series is
\[
P_0(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
\tag{8.5}
\]
Here \(\widehat Q(\chi;x)=\sum_{u>v}c_{u,v}(\chi)x^{3u+v}\) with \(c_{u,v}(\chi)=\sum_k\chi(k)A_u(k)A_v(k)\). For \(\chi=1\), \(L_A(x,1)=\zeta_A(x)=P_C(x)/(1-qx)\); for \(\chi\ne1\), \(L_A(x,\chi)=(1-x)L_C(x,\chi)\) has degree \(\le2g-1\), with Weil bounds \(|\beta|=\sqrt q\) for its reciprocal roots. Thus nontrivial class-group \(L\)-functions appear as extra scaled Frobenius poles in \(\operatorname{Re}s=1/8\). The proof is the divisor-gcd decomposition: writing \((m)=D_m-a\infty\), \((n)=D_n-b\infty\), removing \(E=D_m\wedge D_n\) of degree \(c\) leaves coprime \(M,N\) of degrees \(u=a-c>v=b-c\) in class \(-[E-c\infty]\), while \(H(m,n)=3a+b=4c+3u+v\); summing over \(E\) gives the convolution, and Fourier inversion gives (8.5). With several points at infinity \(S\), nonconstant units and cancellation of \(m^2-n^2\) at \(S\) obstruct the actual area height; the same proof gives (8.4) verbatim for the formal degree height \(H_{\rm form}=3\deg D_m+\deg D_n\).

**Ray-class extension (proved).** Replacing \(\mathrm{Cl}\) by the ray class group \(\mathrm{Cl}_{\mathfrak m}\) modulo an effective divisor \(\mathfrak m\) away from \(\infty\), partial zetas by ray partial zetas \(\zeta_{l,\mathfrak m}\), and primitive pairs by those coprime to \(\mathfrak m\) and constant \(1\bmod\mathfrak m\), the same gcd argument gives
\[
Q_k^{\mathfrak m}(x)=\sum_{l\in\mathrm{Cl}_{\mathfrak m}}\zeta_{l,\mathfrak m}(x^4)P_{k-l}^{\mathfrak m}(x),
\qquad
P_0^{\mathfrak m}(x)=\frac1{|\mathrm{Cl}_{\mathfrak m}|}\sum_{\chi\in\widehat{\mathrm{Cl}_{\mathfrak m}}}
\frac{\widehat Q_{\mathfrak m}(\chi;x)}{L_{A,\mathfrak m}(x^4,\chi)}.
\tag{8.7}
\]
This was verified over \(\mathbb F_3[t]\) for \(\mathfrak m=t^2+1\) (\(\mathrm{Cl}_{\mathfrak m}\cong C_4\), nontrivial ray \(L=1-x\)) and \(\mathfrak m=t^3+2t+1\) (\(\mathrm{Cl}_{\mathfrak m}\cong C_{13}\), four conjugate degree-2 \(L\)-polynomials recovered), with convolution/inversion through \(x^{30}\) and direct enumeration through heights \(14\) and \(18\).

**Verified function-field examples.** The formula (8.5) was checked against exact Riemann–Roch enumeration for \(E/\mathbb F_3:y^2=x^3+x\) (\(h=4\), \(\mathrm{Cl}=C_4\), heights through \(14\)); for \(\mathbb F_5\) elliptic curves with \(h=3,4,5\); and for two genus-2 curves over \(\mathbb F_3\):
- \(C:y^2=x^5+x^4+2x^3+2x\), with \(P_C(T)=1-T-2T^2-3T^3+9T^4\), \(h=4\), \(\mathrm{Cl}=C_2\times C_2\). The two distinct nontrivial class-group \(L\)-polynomials \(1+x+3x^2\) (multiplicity \(2\)) and \(1-x+3x^2\) appear in the denominator of \(P_0\) (after \(x\mapsto x^4\)), with Frobenius eigenvalues \((-1\pm i\sqrt{11})/2\) and \((1\pm i\sqrt{11})/2\).
- The new cyclic \(C_3\) curve \(C:y^2=x^5+2x^4+2x^3+x^2+2\), \(P_C(T)=1-3T+5T^2-9T^3+9T^4\), \(h=3\), with \(L_A(x,\chi_1)=L_A(x,\chi_2)=1+2x^2-3x^3=(1-x)(1+x+3x^2)\), direct primitive counts \(\{6:3,12:9,14:18\}\), and complete \(P_k\) at height \(14\) equal to \((18,6,6)\). The same \(L_C=1+x+3x^2\) already occurs on the \(C_2\times C_2\) curve, showing that the untwisted multiset of \(L\)-factors does not determine the curve or class group.
For genus \(1\) with \(h>1\), every nontrivial character has \(L_A(x,\chi)=1-x\), so pair counts see only \(q\) and \(h\), not whether \(\mathrm{Cl}\cong C_4\) or \(C_2\times C_2\).

**Proposition 8.4 (genus-1 degeneracy; proved).** For every elliptic curve over \(\mathbb F_q\) with rational origin and \(h>1\), every nontrivial character has \(L_A(x,\chi)=1-x\); pair counts depend only on \((q,h)\) and not on the group structure of \(\mathrm{Cl}\).

**Theorem 8.5 (twisted inverse; proved).** Suppose the class-indexed all-pair series \(Q_k\) (equivalently the partial zeta coefficients \(A_n(k)\)) are known. Then for every \(\chi\in\widehat{\mathrm{Cl}}\),
\[
L_A(x,\chi)=\frac{\widehat Q(\chi;x)}{\widehat P(\chi;x)}\Big|_{x^4\mapsto x}
\tag{8.8}
\]
is determined by twisted primitive pair counts, hence so are \(L_C(x,\chi)\), its Frobenius eigenvalues, and by DFT the individual partial zetas; this was verified explicitly for the \(C_2\times C_2\) genus-2 example (through \(x^{40}\)) and the \(C_3\) example (through \(x^{30}\)).

**Conjecture 8.6 (untwisted class-character inverse).** For the single untwisted primitive series \(P_0\), its pole denominator on \(|x|=q^{-1/8}\) visibly contains \(P_C(x^4)\) and the distinct \(L_C(x^4,\chi)\) factors; conjecture: \(P_0\) alone determines the multiset of nontrivial class-group \(L\)-polynomials (ignoring multiplicities and possible numerator cancellation). This is supported by exact genus-2 rational algebra for both \(C_2\times C_2\) and \(C_3\), but not proved in general. Coincident \(L\)-factors (multiplicity \(2\) in both examples; identical factor \(1+x+3x^2\) across different curves) show that the untwisted series cannot recover character multiplicity or the group law.

**Theorem 8.7 (number-field ideal-pair convolution and Hilbert class field dictionary; proved/verified).** Let \(K\) be a number field with class group \(\mathrm{Cl}(K)\), and for \(k\in\mathrm{Cl}(K)\) define
\[
Q_k(s)=\sum_{\substack{M,N\ \mathrm{integral}\\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}=\zeta_k(3s)\zeta_k(s),\qquad
P_k(s)=\sum_{\substack{M,N\ \mathrm{integral}\\ (M,N)=1,\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}.
\]
Then
\[
Q_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)\,P_{k-l}(s),
\qquad
\widehat Q(\chi;s)=L_K(4s,\chi)\widehat P(\chi;s),
\qquad
L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)}.
\tag{8.9}
\]
This is exact for every number field, real or imaginary, independent of units and archimedean factors (the proof is the ideal-gcd decomposition with \(N(M)^{-3s}N(N)^{-s}=N(G)^{-4s}N(M')^{-3s}N(N')^{-s}\); no degree ordering is needed). It was verified coefficient-by-coefficient through norm \(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\), recovering the first eight coefficients of every class-group \(L\)-function with error \(<7\times10^{-14}\). The classical primitive-element formula \(P_K(s)=\frac{w_K}{h\zeta(2s)}\sum_\chi L_K(s,\chi)\) has \(L_K\) in the numerator because its scaling object is a fixed rational prime; the pair problem scales by an arbitrary ideal \(G\) of variable class, moving \(L_K\) to the denominator exactly as in (8.5). Ray-class moduli give \(Q_k^{\mathfrak m}(s)=\sum_l\zeta_l^{\mathfrak m}(4s)P_{k-l}^{\mathfrak m}(s)\).

For imaginary quadratic \(K\), the recovered characters \(\chi\in\widehat{\mathrm{Cl}(K)}\) are Hilbert class field Artin characters: under `Catalog.NumberTheory.HilbertClassFieldLanglands`, \(\rho_\chi=\mathrm{classToGalois}(e,\chi)\) satisfies \(L_K(s,\chi)=L(s,\rho_\chi)\), and `unramifiedGL1Correspondence`/`character_descent` give the inverse character transport. Automorphic induction produces weight-one dihedral newforms \(\theta_\chi(z)=\sum_I\chi(I)q^{N(I)}\) with \(L(\theta_\chi,s)=L_K(s,\chi)\); for \(D=-47\) the pair of conjugate characters gives `47.1.b.a`. PARI Hilbert class fields for \(D=-20,-23,-47,-120\) have relative degree \(h_K\), absolute degree \(2h_K\), and discriminant \(D_K^{h_K}\). Literal number-field Pythagorean area heights fail: units can change \(N(mn(m^2-n^2))\) at fixed ideals (for \(K=\mathbb Q(i)\), \(m=2+i,n=1\) gives \(100\), while \(im=-1+2i\) gives \(160\)), there is no degree valuation forcing \(N(m^2-n^2)=N(m)^2\), the extra ideal \(F=(m^2-n^2)E^{-2}\) has norm/class not determined by \(M,N\), and nonprincipal gcd ideals occur when \(h>1\). The clean number-field invariant is the ideal-class/norm-height pair (or ray-class version); see the companion class-group paper §6 for the full dictionary and obstructions. Unlike the function-field setting, number fields have infinite unit groups in general (except imaginary quadratic) and no additive degree grading; this is why the function-field theorem yields literal Pythagorean area counts while the number-field theorem is ideal-level.

The identities above are descriptive/oracular and give no factoring, discrete-log, or class-group algorithm; the class group and class-indexed data are required as input.

## 9. Formalization, reproducibility, and scope of Lean artifacts

The repository `~/lean` was never modified in any round (`git status` clean). All new Lean work is standalone under `~/newmath/lean/`:

- **`~/newmath/lean/rational-scale/`** (Lean 4.28.0; Round 17 added modules, total 899 source lines, `lake build` exit 0, 8032 jobs, no `sorry`/`admit`, axioms `[propext, Classical.choice, Quot.sound]` or fewer). `RationalScale/Seed.lean` formalizes \(B_2/G_2\) exponent vectors and involutions, degree/scaling identities, the exact root-product scaling laws \(P_{B_2}(2u,v)=2^{c_B(p)}P_{B_2}(\sigma_B p;v,u)\) and \(P_{G_2}(3d,n)=3^{c_G(p)}P_{G_2}(\sigma_G p;n,d)\), the \(2\times2\) splitting solver, and the diagonal local-factor cancellation. `RationalScale/Values.lean` proves the exact rational seed values \(Z_\Delta(2)=1/34\), \(P_L(2)=13/4146\), \(P_S(2)=29/4146\), \(P_L(4)=55360397/5810302084962\), \(P_S(4)=1401054529/29051510424810\), \(S_R(2)=115/1614176\), and the degree-9 \(G_2\) values \(3964841/2044508216192\) and \(177887/1022254108096\). Round 17 adds:
  - `RationalScale/Tuples.lean` (220 lines): arbitrary `Fin`-indexed exponent tuples `B2Tuple := Fin 4 → ℕ`, `G2Tuple := Fin 6 → ℕ`, weight/degree functions, root products, exact scaling `rootProdBFin_even`, `rootProdGFin_scale`, involution/degree-preservation lemmas, finite-box truncation sums `boxSumB_even`, `boxSumG_scale`, and the abstract finite splitting lemma `seed_of_finite_splitting` on any finite type with involution and `q^D≠1`;
  - `RationalScale/GroupRing.lean` (195 lines): cyclic group-ring convolution `groupConv`, commutativity/associativity, Mathlib `ZMod.dft` convolution theorem `dft_groupConv`, and character/Möbius inversion `seed_character_inversion_apply`/`seed_character_inversion` giving \(P_0=(1/N)\sum_k \mathcal F Q(k)/\mathcal F\zeta(k)\);
  - `RationalScale/FunctionField.lean` (84 lines): formal power series `PC3 : ℚ⟦X⟧ := 1 - 3X⁴ + 3X⁸`, unit/inverse lemmas, and `functionField_reconstruction_iff`/`functionField_reconstruction_unique` formalizing the Round-15 identity \(P_C(x^4)Z_{\rm prim}=(1-qx^4)Z_{\rm all}\) at \(q=3\);
  - updated `RationalScale.lean` (5 lines), `scripts/check_axioms.lean` (63 lines), and `README.md`.
  Limitations (stated in `round17/lean-extension.md`): no analytic objects (infinite Dirichlet/Witten series, convergence, meromorphic continuation, Perron/contour arguments), infinite Möbius extraction/limit interchange is not formalized, `GroupRing.lean` treats only the cyclic group `ZMod N` over \(\mathbb C\) (not general finite abelian groups) and assumes \(Q=\zeta*P\) and nonvanishing of transforms, `FunctionField.lean` proves only formal-series algebra for the concrete \(\mathbb F_3\) polynomial and does not construct the curve or enumerate points, and no negative-integer/derivative results were added. Rational constants in `Values.lean` are supplied explicitly from KMT/Euler values.
- **Earlier standalone artifacts.** `~/newmath/lean/berggren-zeta/` proves `berggren_closed_form` for the hypotenuse series and the oriented-area algebraic rewriting of \(Z_\Delta\). `~/newmath/lean/catalog-additions/Algebra/WittenZetaB2Instance.lean` and `WittenZetaG2Instance.lean` construct `RootInvariants` with the \(B_2\) and \(G_2\) universal leading residues and conditional \(K=6,120\) transfers, but do not define the analytic area/Witten series or prove residues analytically. `Computation/BerggrenB2Spine.lean` proves conic/spine recurrences; `OrientedArea.lean` in `berggren-zeta` proves algebraic identities only.
- **External family-384 audit.** The ERH/RH development lives in the external `openai/math` repository, snapshot commit `0364b3e06d1c3b91010358658966a9ae79491f15`; the Round-13 build at `/tmp/opencode/openai384-build` is recorded in `round13/erh-384-check.md` (exit 0, 10005 jobs, 1082 modules, 631 ERH files, 78,078 lines, standard axioms only, no `sorry`/`axiom`/`native_decide`/`unsafe`). It supplies the RH input of Theorem 4.1 and the RH bound behind the signed benchmark (2.13), but does not formalize Zhai/Titchmarsh growth, \((L_*)\), zero simplicity, non-cancellation, or the zero-sum expansion.
- **Not formalized:** the analytic scaled-zero transfer, Perron asymptotics/zero-sum convergence, the \(G_2\) pole list and residue at \(1/5\), Selberg/Maass theory and the Maass residues, cusp forms, theta-lattice analytic continuation, the general curve/class-group convolution and number-field Hilbert class field theorems (only the cyclic group-ring core is formalized), and CM newform dictionaries. The Hilbert class field/Artin transport catalog statements are read-only external references, not new formalization in this project.

Internal reports and scripts (all under `~/newmath/`, with data in `experiments/*round1{3,4,5,6,7}*`) are the source of the numerical and audit details: `round13/erh-384-check.md`, `round13/scaled-zero-signal.md`, `round14/direct-noncancellation.md`, `round15/function-field-2.md`, `round15/theta-lattices.md`, `round15/a2-cubic.md`, `round15/selberg-2.md`, `round16/cusp-forms.md`, `round16/classgroup-inverse.md`, `round16/maass-realization.md`, `round16/lean-rational-scale.md`, `round17/SUMMARY.md`, `round17/meansquare-proof.md`, `round17/classgroup-general.md`, `round17/numberfield-classfield.md`, `round17/maass-2.md`, `round17/multiple-4.md`, `round17/lean-extension.md`, `round17/quantum-crypto-boundary.md`. The earlier standalone draft is `paper/quarter-scaled-zeros-paper.md`; the Round-17 addendum is `paper/round17-addendum.md`, and all paper-level cross-references are indexed in `paper/README.md`.

## 10. Honest scope and open problems

1. **Finish the mean-square/\((L_*)\) bridge.** Round 17 proves \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{419/273+\varepsilon}\) unconditionally and gives the general input formula \(1+1/(7-4\beta)\) for \(\beta<17/12\). Still open: the sharp target \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{1+\varepsilon}\), equivalent to the signed off-diagonal condition (OD-T) for all four balanced-AFE terms; the \(L^2\) input \(\int_1^M|F|^2\ll M^{5/4+\varepsilon}\) (which would give \(T^{3/2+\varepsilon}\)); and \((L_*)\) or (2.4) at \(\sigma=1/8\) needed for unweighted \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\). NUFFT numerics favor \(T\log T\) on finite ranges, but the required signed additive cancellation remains open.
2. **All-zero non-cancellation and the explicit formula.** Prove \(A(\rho/4)\ne0\) for all zeros, control \(1/\zeta'(\rho)\), and establish convergence in (3.7); the same for \(\xi_{A_2}(\rho/3)\), \(\xi_{G_2}(\rho/6)\) and cusp \(L(\rho/d,f)\). Current checks cover 20 \(B_2\), 8 \(A_2\), 8 \(G_2\) zeros and 36 cusp values—finite numerical evidence only.
3. **Pole/residue dependencies.** The \(G_2\) residue at \(1/5\) and the \(k/5\) family rely on Au's preprint including Conjecture 5.6; the \(A_2\) negative-integer simplicity relies on Au's Conjecture 1.3; \(Z_\Delta(0),Z_\Delta'(0)\) rely on Au–Onodera. These should be proved or cited with their exact status.
4. **Uniform counting theorems for \(A_2\) and \(G_2\).** Only \(B_2\) has the full smoothed proof. For \(A_2,G_2\) the conditional error scales \(X^{1/6+\varepsilon},X^{1/12+\varepsilon}\) need explicit growth control, pole lists and non-cancellation, and the \(G_2\) analytic residue must be formalized.
5. **Theta-lattice sharp unweighted bounds.** The \(E_8\) Perron exponent \(19/6\) and the rank-\(\ge2\) modular-weight barrier show that sharp unweighted \(O(X^{1/4+\varepsilon})\) fails via polynomial growth; a proof of the sharp smooth count is immediate under modularity+RH, but no subpolynomial model retaining scaled zeros is known.
6. **Cusp-form unweighted exponents and all-zero non-cancellation.** Convexity gives \(2d/(4d-1)\) and Lindelöf+FE gives \(1/2\); whether \(L(f,s)\) can be bounded subpolynomially on the scaled line on shrinking lines is open, as is the general cusp zero-sum convergence. The fixed-line raw \(L\) mean square is corrected to \(T^{2+o(1)}\) (upper \(T^{2+\varepsilon}\) from the second moment at \(3/4\); matching lower predicted), while the signed benchmark \(\zeta(2s)/\zeta(s)\) has mean square \(O(T^{1/2+2\varepsilon})\) under RH; neither settles the quotient \(Z_{f,d}\) line problem.
7. **Selberg/Maass positivity and quantum realization.** \(P_d\) is not a nonnegative arithmetic Dirichlet series (Landau); \(Q_d\) has positive generalized geodesic-multiset coefficients but non-arithmetic norms. The exact cancellation (7.9)–(7.10) is rigorous given the standard Selberg divisor, and the positive expansion/trace identities of Proposition 7.2 are exact, but no finite-dimensional operator or arithmetic positive count realizing rescaled Maass poles is known; the smoothed asymptotics (7.8) remain conditional on vertical growth and residue-series convergence, while the ten zeros/residues (7.7) are numerical. The unweighted sharp count through \(Y=10^4\) is dominated by cutoff jumps and omitted higher Maass terms, not yet a clean detection.
8. **Class-group and number-field inverse.** The general function-field theorem, its ray-class extension (verified for \(C_4,C_{13}\) over \(\mathbb F_3[t]\)), the twisted inverse (8.8), and the number-field ideal-pair theorem (8.9) are proved. Open: the untwisted class-character inverse Conjecture 8.6 (now with explicit equal-\(L\) examples on \(C_3\)) and a finite-prefix reconstruction bound for genus \(\ge2\); literal number-field Pythagorean area heights remain obstructed by units, non-factorisation of \(N(m^2-n^2)\), and nonprincipal gcd ideals; formalizing the Hilbert class field/Artin transport and the ideal-pair theorem in Lean remains a target.
9. **Multiple Witten structure.** Round 17 corrects the \(B_2\) parity/integrand setup, gives quotient ranks \(0,2,5,10,14,19,23,28,32\) for \(D=4..12\), shows the full \(D=6\) homogeneous kernel has rank \(6\) over \(\mathbb Q\) (ten values span \(\mathbb Q\)-rank \(4\)), and exhibits a 22-term level-2 parity certificate for the Round-16 vector \(c\). Open: a short symbolic MZV proof of the extra weight-12 level-2 relation (outside the generated double-shuffle+Euler span), the relation module at \(D=8,10,\dots\), weight-14 PSLQ with larger coefficient bounds, and closed patterns for growing \(G_2\) denominators. Rank-3 systems remain obstructed by determinant \(\pm c^3\), leaving the two-variable crystallographic degrees \(\{2,3,4,6\}\).
10. **Formalization.** Extend `~/newmath/lean/rational-scale/` from the present 899 lines to general finite abelian group-ring character inversion (beyond cyclic `ZMod N`), arbitrary \(q\)/curve function-field reconstruction (beyond the concrete \(P_C=1-3X^4+3X^8\)), and the number-field ideal-pair coefficient identities; analytic continuation/Perron/zero-sum theory, Maass residues, and growth bounds remain beyond current scope.

## References

1. W. G. Nowak, *Primitive lattice points in starlike planar sets*, Pacific J. Math. **179** (1997), 163–173. https://msp.org/pjm/1997/179-1/pjm-v179-n1-p08-p.pdf
2. W. G. Nowak, *Primitive lattice points inside an ellipse*, Czechoslovak Math. J. **55** (2005), 519–530, arXiv:math/0307279. https://arxiv.org/pdf/math/0307279
3. M. N. Huxley and W. G. Nowak, *Primitive lattice points in convex planar domains*, Acta Arith. **76** (1996), 271–283. https://doi.org/10.4064/aa-76-3-271-283
4. W. Müller, W. G. Nowak and G. Menzer (1988), earlier RH bound \(X^{127/560+\varepsilon}\) for primitive lattice counts; scanned copy at https://labmath.uqam.ca/~annales/volumes/12-2/PDF/263-273.pdf
5. J. Lambek and L. Moser, Pacific J. Math. **5** (1955), 73–83. https://msp.org/pjm/1955/5-1/pjm-v5-n1-p07-p.pdf
6. W. Wild, Pacific J. Math. **5** (1955), 85–91. https://doi.org/10.2140/pjm.1955.5.85
7. W. Zhai, Acta Arith. **105** (2002), 387–403. https://impan.pl/shop/en/publication/transaction/download/product/83882
8. E. Witten, *On quantum gauge theories in two dimensions*, Comm. Math. Phys. **141** (1991), 153–209.
9. D. Zagier, *Values of zeta functions and their applications*, First European Congress of Mathematics, Vol. II (1994).
10. Y. Komori, K. Matsumoto and H. Tsumura, *The Theory of Zeta-Functions of Root Systems*, Springer (2023); papers I–IV, including *On Witten multiple zeta-functions associated with semisimple Lie algebras*, arXiv:0907.0955; for \(G_2\) special values see arXiv:0907.0972.
11. K. C. Au, arXiv:2412.17196 (v3/v4). https://arxiv.org/abs/2412.17196
12. K. C. Au, arXiv:2412.11879 (v5), negative-integer vanishing and orders. https://arxiv.org/abs/2412.11879
13. K. C. Au and T. Onodera, arXiv:2609.20740. https://arxiv.org/abs/2609.20740
14. J. Matuzas, arXiv:2607.12728v4 and arXiv:2608.16363v1 (preprints; AI assistance disclosed). https://arxiv.org/abs/2607.12728 https://arxiv.org/abs/2608.16363
15. J. Bridges, B. Brindle, K. Bringmann and G. Franke, arXiv:2303.11864. https://arxiv.org/abs/2303.11864
16. S. Essouabri, Ann. Inst. Fourier **47** (1997), 429–483.
17. T. Nayak, M. Meher and S. Rout, arXiv:2509.17873v1 (preprint). https://arxiv.org/abs/2509.17873
18. F. Berggren, *Pythagorean triangles* (1934); F. J. M. Barning (1963); A. Hall (1970): the ternary tree of primitive Pythagorean triples.
19. N. Zimhoni, *A forest of Eisensteinian triangles*, Amer. Math. Monthly (2020), arXiv:1904.11782.
20. M. Baake, notes on primitive lattice/ideal zeta functions, arXiv:1709.07317. https://arxiv.org/pdf/1709.07317v1
21. E. Peyre, survey on height zeta functions, https://www-fourier.univ-grenoble-alpes.fr/~peyre/publications/textes/universal.pdf
22. A. Chambert-Loir and Y. Tschinkel, paper on height zeta functions, https://webusers.imj-prg.fr/~antoine.chambert-loir/publications/papers/pbhecvg1.pdf
23. T. Shintani, Shintani zeta functions and content decomposition; https://people.math.sc.edu/thornef/shintani-proceedings-final.pdf and https://www.ms.u-tokyo.ac.jp/journal/pdf/jms120206.pdf
24. LMFDB newforms `4.5.b.a` (https://lmfdb.org/ModularForm/GL2/Q/holomorphic/4/5/b/a/), `3.7.b.a` (https://lmfdb.org/ModularForm/GL2/Q/holomorphic/3/7/b/a/), `47.1.b.a` (https://lmfdb.org/ModularForm/GL2/Q/holomorphic/47/1/b/a/).
25. T. A. Hulse, C. I. Kuan, D. Lowry-Duda and A. Walker, *Arithmetic progressions of squares and multiple Dirichlet series*, Math. Z. **307** (2024), arXiv:2007.14324.
26. `openai/math` repository, family 384, *The extended Riemann hypothesis for Dedekind zeta functions* (December 2026; snapshot commit `0364b3e06d1c3b91010358658966a9ae79491f15`), https://github.com/openai/math; kernel-checked in Lean 4.34.1 in Round 13 (`round13/erh-384-check.md`).
27. D. Romik, arXiv:1503.03776, Acta Arith. (2017) (Tornheim/Witten \(A_2\) values and negative-integer vanishing).
28. O. Espinosa and V. H. Moll, J. Number Theory **116** (2006), 200–229; Ramanujan J. **22** (2010), 55–99 (Tornheim double sums).
29. J. G. Huard, K. S. Williams and Zhang Nan-Yue, Acta Arith. **75** (1996) (Tornheim recurrences and reductions).
30. P. DiPippo (1990) and D. Wan (1992), function-field Schanuel theorems; D. Wan, *Heights and Zeta Functions in Function Fields* (2011).
31. L. Thunder and M. Widmer, Bull. LMS **45** (2013), arXiv:1106.0696 (function-field height zeta refinements).
32. H. Cha and P. Conceição, arXiv:2310.02144, Proc. AMS (2024) (primitive Pythagorean triples over polynomial rings).
33. J. Leitzel, M. L. Madan and C. Queen (1975); M. Stirpe (2014); P. Mercuri and M. Stirpe, arXiv:1406.5365; H. Shen and S. Shi, arXiv:1412.3505: classification of positive-genus class-number-one function fields.
34. B. Kane and Z. Xue, *Eisenstein series part of the primitive representations for even rank quadratic forms*, arXiv:2303.18071, Involve **17** (2024), 771–794.
35. H. Mayer, *The thermodynamic formalism approach to Selberg's zeta function for \(\mathrm{PSL}(2,\mathbb Z)\)*, Bull. AMS **25** (1991).
36. A. Pohl, arXiv:1208.6178; A. Pohl and H. Wabnitz, arXiv:2209.05927: transfer-operator and Selberg zeta literature.
37. H. Cohen (1975), on Cohen–Eisenstein series; Conway–Sloane and OEIS A004007, A004008, A003781 for theta-series coefficients; PARI `qfrep`, `mfEH`.

*Supplementary computational and audit reports are under `~/newmath/round13/` through `~/newmath/round17/`, with scripts in `~/newmath/experiments/`.*
