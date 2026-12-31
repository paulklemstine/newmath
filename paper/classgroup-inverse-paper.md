# Twisted class-group convolution and the Pythagorean inverse problem over function fields and number fields

*Draft — 2026-12-30 (Round 18 revision of the Round-17 paper). Results are elementary identities plus exact finite-field and ideal enumerations; conjectural, conditional, and numerical parts are labelled explicitly. Work is under `~/newmath`; the repository `~/lean` was not modified.*

## Abstract

Let \(C/\mathbb F_q\) be a smooth projective curve with rational point \(\infty\), coordinate ring \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\), and class group \(\mathrm{Cl}=\mathrm{Pic}^0(C)(\mathbb F_q)\) of order \(h\). For a Pythagorean pair \((m,n)\) in \(A\) one defines the area height \(H(m,n)=\deg(mn(m^2-n^2))\). When \(h=1\), the PID identity \(Z_{\rm all}=\zeta_A(4s)Z_{\rm prim}\) holds. We show that for \(h>1\) this scalar quotient fails in general: the gcd of \(m,n\) is an ideal rather than a principal divisor, and the residual pair retains a class \(k\in\mathrm{Cl}\). The correct replacement is the class-group convolution
\[
Q_k(x)=\sum_{l\in\mathrm{Cl}}\zeta_l(x^4)P_{k-l}(x),\qquad
\widehat Q(\chi;x)=L_A(x^4,\chi)\widehat P(\chi;x),
\]
with character inversion
\[
P_0(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
\]
We give the general proof, including the uniqueness of the residual-class decomposition and the multi-infinity/formal-degree-height caveat. The ray-class extension is proved and verified over \(\mathbb F_3[t]\) for ray groups \(C_4\) (degree-2 modulus) and \(C_{13}\) (degree-3 modulus), with recovery of the ray \(L\)-polynomials. We verify the theorem by exact Riemann–Roch enumeration for \(E/\mathbb F_3:y^2=x^3+x\) (\(\mathrm{Cl}=C_4\)), for three elliptic curves over \(\mathbb F_5\) with \(h=3,4,5\), and for two genus-2 curves over \(\mathbb F_3\): the \(C_2\times C_2\) curve \(y^2=x^5+x^4+2x^3+2x\) and the new cyclic \(C_3\) curve \(y^2=x^5+2x^4+2x^3+x^2+2\). We isolate the genus-1 degeneracy (only \(q\) and \(h\) are visible), state a structural inverse conjecture with multiplicity/cancellation caveats, and prove the number-field ideal-pair analogue
\[
Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)P_{k-l}(s),\qquad
L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)}.
\]
The number-field theorem is exact for ideals, independent of units and archimedean factors, and is verified through norm \(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\), with errors below \(7\times10^{-14}\) in the first eight coefficients of every class-group \(L\)-function. We distinguish the function-field and number-field settings, record the obstructions to literal number-field Pythagorean area heights, and connect the recovered characters to Hilbert class field Artin transport and weight-one dihedral newforms.

## 1. Setup: partial zetas and class characters

Let \(q\) be odd, \(C/\mathbb F_q\) smooth projective of genus \(g\), \(\infty\in C(\mathbb F_q)\), and \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\). Put \(x=q^{-s}\). For an effective divisor \(D\) on \(C\setminus\{\infty\}\) of degree \(n\), write \([D-n\infty]\in\mathrm{Pic}^0(C)(\mathbb F_q)\cong\mathrm{Cl}\). For \(k\in\mathrm{Cl}\) define
\[
A_n(k):=\#\{D\ge0:\ \infty\notin\operatorname{supp}(D),\ \deg D=n,\ [D-n\infty]=k\},
\qquad
\zeta_k(x):=\sum_{n\ge0}A_n(k)x^n. \tag{1.1}
\]
Then
\[
\sum_{k\in\mathrm{Cl}}\zeta_k(x)=\zeta_A(s)=\frac{P_C(x)}{1-qx},
\]
where \(P_C(T)=\prod_{i=1}^{2g}(1-\alpha_iT)\) is the numerator of the curve zeta function. For a character \(\chi\in\widehat{\mathrm{Cl}}\), set
\[
L_A(x,\chi):=\sum_{n\ge0}b_n(\chi)x^n,
\qquad
b_n(\chi):=\sum_{k\in\mathrm{Cl}}\chi(k)A_n(k). \tag{1.2}
\]
For \(\chi=1\), \(L_A(x,1)=\zeta_A(s)\). For \(\chi\ne1\), \(L_A(x,\chi)\) is a polynomial of degree at most \(2g-1\), vanishes at \(x=1\), and factors
\[
L_A(x,\chi)=(1-x)L_C(x,\chi),
\]
where \(L_C(x,\chi)\) is the Artin/class-group \(L\)-polynomial attached to the corresponding unramified abelian character, of degree at most \(2g-2\). By class field theory and the Weil bound, its reciprocal roots \(\beta\) satisfy \(|\beta|=\sqrt q\). Fourier inversion gives
\[
\zeta_k(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\overline{\chi(k)}\,L_A(x,\chi),
\qquad
A_n(k)=\frac1h\sum_{\chi}\overline{\chi(k)}\,b_n(\chi). \tag{1.3}
\]

**Important distinction for \(h>1\).** A nonzero function \(f\in A\) modulo \(\mathbb F_q^\times\) has divisor \((f)_{\rm fin}\) of degree \(n=\deg f\) in the **principal** class \(0\). Hence the number of element classes of exact pole degree \(n\) is \(A_n(0)\), whereas
\[
a_n:=[x^n]\zeta_A(s)=\sum_{k\in\mathrm{Cl}}A_n(k)
\]
counts all effective divisors away from \(\infty\) of degree \(n\). For \(h=1\) these agree; for \(h>1\) they differ already at degree \(1\): \(A_1(0)=0\), while \(\sum_{k\ne0}A_1(k)\) is the number of affine rational points. Thus the standard ring invariants \(a_n\) of the PID theory cannot be inserted into the PID formula.

## 2. General theorem: gcd decomposition, convolution, and character inversion

For nonzero \(m,n\in A\) with \(a=\deg m>b=\deg n\), write the principal divisors as
\[
(m)=D_m-a\infty,\qquad (n)=D_n-b\infty,\qquad D_m,D_n\ge0,\quad [D_m-a\infty]=[D_n-b\infty]=0. \tag{2.1}
\]
Let \(E=D_m\wedge D_n\) be the gcd ideal, of degree \(c\le b\), and put \(M=D_m-E\), \(N=D_n-E\). Then \(M,N\) are coprime effective divisors of degrees \(u=a-c>v=b-c\ge0\). If \(\gamma=[E-c\infty]\), both \(M,N\) lie in the class \(k=-\gamma\). Since \(a>b\), the leading terms of \(m^2\) and \(n^2\) cannot cancel, so
\[
H(m,n)=\deg\bigl(mn(m^2-n^2)\bigr)=3a+b=4c+3u+v. \tag{2.2}
\]
Conversely, given an effective divisor \(E\) in class \(\gamma\) and coprime effective divisors \(M,N\) in class \(-\gamma\) with degrees \(u>v\), the divisors \(E+M\) and \(E+N\) are principal, hence determine a unique pair \((m,n)\) modulo independent scalings in \(\mathbb F_q^\times\). This is a bijection at the divisor level; the residual class is forced to be \(k=-[E-c\infty]\), which is why only \(P_0\) occurs for actual functions and all \(P_k\) occur as virtual residual class series.

For \(j\in\mathrm{Cl}\) define the **class-indexed primitive** and **all-same-class** series
\[
P_j(x):=\sum_{u>v\ge0}R_{u,v}(j)\,x^{3u+v},
\qquad
R_{u,v}(j):=\#\{(M,N):\ M,N\ \text{coprime effective},\ \deg M=u,\deg N=v,\ [M-u\infty]=[N-v\infty]=j\}, \tag{2.3}
\]
and
\[
Q_k(x):=\sum_{u>v\ge0}A_u(k)A_v(k)\,x^{3u+v}. \tag{2.4}
\]
Decomposing an arbitrary pair \((M,N)\) of effective divisors in the same class \(k\) by its common divisor \(G\) of class \(l\) and degree \(d\), and using (2.2), gives the group convolution.

**Theorem 2.1 (general class-group convolution; proved).** For every smooth projective \(C/\mathbb F_q\) with rational point \(\infty\),
\[
\boxed{\;Q_k(x)=\sum_{l\in\mathrm{Cl}}\zeta_l(x^4)\,P_{k-l}(x)\;} \tag{2.5}
\]
with indices in \(\mathrm{Cl}\). Taking Fourier transforms \(\widehat Q(\chi;x)=\sum_k\chi(k)Q_k(x)\) and \(\widehat P(\chi;x)=\sum_k\chi(k)P_k(x)\) gives
\[
\widehat Q(\chi;x)=L_A(x^4,\chi)\,\widehat P(\chi;x), \tag{2.6}
\]
where explicitly
\[
\widehat Q(\chi;x)=\sum_{u>v\ge0}c_{u,v}(\chi)x^{3u+v},
\qquad
c_{u,v}(\chi)=\sum_{k\in\mathrm{Cl}}\chi(k)A_u(k)A_v(k). \tag{2.7}
\]

*Proof.* Summing (2.2) over the pair decomposition with \(E\) of class \(l\) and degree \(c\), and with residual coprime pair of class \(k-l\) and degrees \(u>v\), gives \(\sum_l(\sum_{E\in l}x^{4\deg E})P_{k-l}(x)=\sum_l\zeta_l(x^4)P_{k-l}(x)\). Multiplying by \(\chi(k)\) and summing over \(k\) turns the convolution into multiplication, using \(\sum_l\chi(l)\zeta_l(x^4)=L_A(x^4,\chi)\). \(\square\)

**Corollary 2.2 (character inversion; proved).** Fourier inversion on the finite group \(\mathrm{Cl}\) gives, for every \(j\),
\[
P_j(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\overline{\chi(j)}
        \frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)},
\qquad
\boxed{\;P_0(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}
\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.\;} \tag{2.8}
\]
The series \(P_0\) counts pairs with \((m,n)=A\), i.e. gcd ideal \(1\) (\(E=0\)); \(P_j\), \(j\ne0\), counts residual pairs that become actual function pairs only after multiplication by a gcd ideal of class \(-j\).

**What replaces \(Z_{\rm prim}=Z_{\rm all}/\zeta_A(4s)\).** The actual all-pair series is
\[
Q_0(x)=\sum_{u>v\ge0}A_u(0)A_v(0)x^{3u+v},
\]
which uses only principal-class element counts. The naive scalar quotient \(Q_0(x)/\zeta_A(x^4)\) is not even nonnegative in general (see the negative coefficient at height \(13\) in (4.4)) and ignores both class projection and the nontrivial \(L_A(x^4,\chi)\) denominators. Similarly, \(\widehat Q(1)/\zeta_A(x^4)=\sum_kP_k\) is the average over residual classes, not \(P_0\). The correct replacement is (2.8): the \(\chi=1\) term equals \(\sum_kP_k\), and the \(\chi\ne1\) terms subtract unwanted residual classes while introducing the poles of \(L_A(x^4,\chi)\). Nontrivial class-group \(L\)-functions therefore appear as extra scaled Frobenius poles of the untwisted primitive series, with reciprocal roots \(\beta\) giving poles at \(|x|=q^{-1/8}\) since \(|\beta|=\sqrt q\).

**Data-recovery statements.** The proof above yields the following elementary recovery dictionary.
- Knowing \(\{A_n(k)\}_{k\in\mathrm{Cl},n}\) determines all \(\zeta_k\), all \(L_A(x,\chi)\) by DFT, and \(P_C(x)=(1-qx)L_A(x,1)\); it also determines all \(Q_k\) and hence every \(P_j\), in particular \(P_0\), without enumerating primitive pairs.
- Knowing \(\{Q_k\}\) and \(\{\widehat P(\chi)\}\) determines every \(L_A(x,\chi)\) by
  \[
  L_A(x,\chi)=\frac{\widehat Q(\chi;x)}{\widehat P(\chi;x)}\Big|_{x^4\mapsto x}, \tag{2.9}
  \]
  and hence \(P_C\) from \(\chi=1\). Both sides are formal Laurent series beginning at the same lowest height because \(L_A(x^4,\chi)\) has constant term \(1\); extracting coefficients at \(x^0,x^4,x^8,\dots\) recovers the polynomial.
- Knowing only the untwisted \(Q_0\) is not enough: \(Q_0(x)=\sum_l\zeta_l(x^4)P_{-l}(x)\) sums over all gcd classes with class-dependent weights, and the naive quotient is not a count (negative coefficients occur). Knowing only \(P_0\) loses class labels and the multiplicity of coincident \(L\)-factors; for \(g=1\) it determines only \(q\) and \(h\) (Proposition 4.1), while for \(g\ge2\) its pole denominator generically visibly contains \(P_C(x^4)\) and the class-character factors \(L_C(x^4,\chi)\).

**Multiple points at infinity and degree choices.** Let \(S\subset C(\mathbb F_q)\) be a nonempty finite set of rational points and \(A=\Gamma(C\setminus S,\mathcal O)\). Choosing \(P_0\in S\) gives \(\mathrm{Cl}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)\) and \(\zeta_A=\zeta_C\prod_{P\in S}(1-x)=P_C(x)(1-x)^{|S|-1}/(1-qx)\). Two genuine issues arise. First, for \(|S|\ge2\), \(A^\times\) has positive rank (nonconstant functions with divisor supported in \(S\)), so counting elements modulo independent units is not the same as counting divisor classes; only common scaling preserves the away divisor and the height. Second, with total degree \(\deg f=\sum_{P\in S}-\operatorname{ord}_P(f)\), the degree of \(m^2-n^2\) can drop below \(2a\) at points \(P\in S\) where the leading terms cancel; then \(H(m,n)\le3a+b\) is not \(4c+3u+v\) and the convolution for actual area height fails unless one requires no cancellation at \(S\). If instead one uses the **formal degree height** \(H_{\rm form}(D_m,D_n)=3\deg D_m+\deg D_n\) for \(\deg D_m>\deg D_n\), the same proof gives (2.5) verbatim for every nonempty rational \(S\), since \(H_{\rm form}\) depends only on divisor degrees and is additive. More generally any additive height \(H_0+h\deg E\) with common scaling yields convolution with \(\zeta_l(x^h)\). Thus the clean geometric area theorem is the one-point case \(S=\{\infty\}\); multi-point statements require either formal degree height or a no-cancellation condition.

**Two notions of primitivity.** Strict ideal-primitivity is \((m,n)=A\) (\(E=0\)), counted by \(P_0\). The weaker condition "no common nonconstant element of \(A\)" allows a nonprincipal gcd ideal \(E\) of positive degree containing no principal effective sub-divisor. The two notions agree in a PID but not in general; all results here use strict ideal-primitivity.

## 3. Ray-class extension

Let \(\mathfrak m\) be an effective divisor on \(C\) away from \(\infty\), and let \(\mathrm{Cl}_{\mathfrak m}\) be the ray class group of \(A\) modulo \(\mathfrak m\): fractional ideals away from \(\infty\) and coprime to \(\mathfrak m\), modulo principal ideals \((f)\) with \(f\equiv1\pmod{\mathfrak m}\). Put \(h_{\mathfrak m}=|\mathrm{Cl}_{\mathfrak m}|\). For \(k\in\mathrm{Cl}_{\mathfrak m}\), define
\[
A_n(k;\mathfrak m):=\#\{D\ge0:\ \infty\notin\operatorname{supp}(D),\ (D,\mathfrak m)=1,\ \deg D=n,\ [D-n\infty]=k\},
\]
\[
\zeta_{k,\mathfrak m}(x):=\sum_n A_n(k;\mathfrak m)x^n,\qquad
\zeta_{A,\mathfrak m}(x):=\sum_k\zeta_{k,\mathfrak m}(x)
=\zeta_A(x)\prod_{P\mid\mathfrak m}(1-x^{\deg P}).
\]
The product is over distinct prime places dividing \(\mathfrak m\); the exponents of \(\mathfrak m\) affect the ray group, not the Euler factors removed by coprimality. Define \(Q_k^{\mathfrak m},P_k^{\mathfrak m}\) by the same formulas \(3u+v\), \(u>v\), with \(A_n(k;\mathfrak m)\) and with coprime effective pairs whose divisors are coprime to \(\mathfrak m\) and lie in the same ray class.

**Theorem 3.1 (ray-class convolution and inversion; proved).** The gcd decomposition stays inside ideals coprime to \(\mathfrak m\), and the height shifts by \(4c\), giving
\[
Q_k^{\mathfrak m}(x)=\sum_{l\in\mathrm{Cl}_{\mathfrak m}}
\zeta_{l,\mathfrak m}(x^4)\,P_{k-l}^{\mathfrak m}(x),\qquad
\widehat Q_{\mathfrak m}(\chi;x)=L_{A,\mathfrak m}(x^4,\chi)\widehat P_{\mathfrak m}(\chi;x), \tag{3.1}
\]
where \(L_{A,\mathfrak m}(x,\chi)=\sum_k\chi(k)\zeta_{k,\mathfrak m}(x)=\sum_{(D,\mathfrak m)=1}\chi(D)x^{\deg D}\). Hence
\[
P_{0}^{\mathfrak m}(x)=\frac1{h_{\mathfrak m}}\sum_{\chi\in\widehat{\mathrm{Cl}_{\mathfrak m}}}
\frac{\widehat Q_{\mathfrak m}(\chi;x)}{L_{A,\mathfrak m}(x^4,\chi)},\qquad
L_{A,\mathfrak m}(x,\chi)=\frac{\widehat Q_{\mathfrak m}(\chi;x)}
{\widehat P_{\mathfrak m}(\chi;x)}\Big|_{x^4\mapsto x}. \tag{3.2}
\]
*Proof.* The height \(3a+b\) still holds because \(m^2\) has strictly larger pole order than \(n^2\) at \(\infty\) (\(a>b\)), and coprimality to \(\mathfrak m\) is preserved by removing the gcd because both functions are coprime to \(\mathfrak m\). The rest is the proof of Theorem 2.1 with \(\mathrm{Cl}\) replaced by \(\mathrm{Cl}_{\mathfrak m}\). \(\square\)

Since \(A^\times=\mathbb F_q^\times\), a principal ideal \((f)\) lies in the ray principal class iff \(f\bmod\mathfrak m\) is a nonzero constant; scaling \(f\) gives a unique representative \(f\equiv1\pmod{\mathfrak m}\). Thus \(P_0^{\mathfrak m}\) counts strict primitive pairs \((m,n)\) of functions with \(m\equiv n\equiv1\pmod{\mathfrak m}\) (and \(Q_0^{\mathfrak m}\) counts all pairs of such functions, since their divisors are coprime to \(\mathfrak m\) and ray class \(0\)). For \(|S|\ge2\) the unit/fundamental-domain caveats of §2 apply.

**Relation to Dirichlet characters on \(C\).** Characters of \(\mathrm{Cl}_{\mathfrak m}\) are exactly finite-order Hecke characters \(\chi\) of the function field of \(C\) with conductor dividing \(\mathfrak m\), trivial on principal ideals generated by functions \(\equiv1\pmod{\mathfrak m}\). In genus \(0\), \(C=\mathbb P^1\), \(A=\mathbb F_q[t]\), they are precisely the classical polynomial Dirichlet characters modulo a polynomial \(\mathfrak m\). For \(\chi=1\), \(L_{A,\mathfrak m}=\zeta_{A,\mathfrak m}\) is rational; for \(\chi\ne1\), \(L_{A,\mathfrak m}(x,\chi)\) is a polynomial (up to the unramified-at-\(\infty\) factor) of degree bounded by \(2g-2+\deg\mathfrak m\) for \(L_C(x,\chi)\), with reciprocal roots of weight \(1/2\) for primitive \(\chi\) by Weil/Artin. In genus \(0\) and degree \(d=\deg\mathfrak m\), a nontrivial primitive Dirichlet character has \(L_{A,\mathfrak m}(x,\chi)\) of degree \(\le d-1\); in the examples below \(d=2\) gives \(L=1-x\), and \(d=3\) gives four distinct conjugate degree-2 \(L\)-polynomials (all divisible by \(1-x\)), recovered by (3.2).

**Verified ray examples over \(\mathbb F_3[t]\).** Since \(\mathbb F_3[t]\) is a genus-0 PID, ray class groups are \((\mathbb F_3[t]/(\mathfrak m))^\times/\mathbb F_3^\times\).
- For \(\mathfrak m=t^2+1\) (degree \(2\)), \(\mathrm{Cl}_{\mathfrak m}\cong C_4\). Direct and analytic checks agree: \(A_n^{\mathfrak m}(k)=2\cdot3^{n-2}\) for \(n\ge2\) and each of the \(4\) classes; all nontrivial characters have \(L_{A,\mathfrak m}(x,\chi)=1-x\), while the trivial one is \((1-x^2)/(1-3x)\). Convolution and twisted inversion hold through \(x^{30}\) with error \(<10^{-10}\). Direct enumeration of functions \(f=1+\mathfrak m h\) and polynomial gcd gives all/primitive pair counts \(\{6:2,\ 9:6,\ 11:12/6,\ 12:18,\ 14:36/20\}\), matching \(Q_0^{\mathfrak m},P_0^{\mathfrak m}\).
- For \(\mathfrak m=t^3+2t+1\) (degree \(3\), irreducible), \(\mathrm{Cl}_{\mathfrak m}\cong C_{13}\). The \(12\) nontrivial characters give four distinct degree-2 \(L\)-polynomials (conjugate under \(\mathrm{Gal}(\mathbb Q(\zeta_{13})/\mathbb Q)\), each divisible by \(1-x\)), all recovered by (3.2) through \(x^{30}\). Direct enumeration for \(f\equiv1\pmod{\mathfrak m}\) matches analytic \(Q_0^{\mathfrak m},P_0^{\mathfrak m}\) through height \(18\): all \(\{9:2,\ 12:6,\ 15:30,\ 18:90\}\), primitive \(\{9:2,\ 12:6,\ 15:24,\ 18:78\}\).

## 4. Genus 1: closed formula and degeneracy

Let \(E/\mathbb F_q\) be elliptic with rational \(\infty\), so \(\mathrm{Cl}=E(\mathbb F_q)\) has order \(h\). Riemann–Roch gives, for every class \(k\),
\[
A_0(k)=\delta_{k0},\qquad A_1(k)=\mathbf 1_{k\ne0},\qquad A_n(k)=q^{n-1}\quad(n\ge2), \tag{4.1}
\]
with totals \(a_1=h-1\) and \(a_n=hq^{n-1}\) for \(n\ge2\). Hence for every nontrivial \(\chi\),
\[
L_A(x,\chi)=1-x \tag{4.2}
\]
(equivalently \(b_0=1,b_1=-1,b_n=0\) for \(n\ge2\)), and
\[
\widehat Q(\chi;x)=\frac{q\,x^6(1-x)}{1-qx^3},
\qquad
\widehat P(\chi;x)=\frac{q\,x^6(1-x)}{(1-x^4)(1-qx^3)}
\quad(\chi\ne1), \tag{4.3}
\]
independent of \(\chi\) and of the group structure. Therefore
\[
P_0(x)=\frac1h\left[\widehat P(1;x)+(h-1)\frac{q\,x^6(1-x)}{(1-x^4)(1-qx^3)}\right],
\qquad
\widehat P(1;x)=\frac{\widehat Q(1;x)}{\zeta_A(x^4)}. \tag{4.4}
\]
Consequences: genus-1 pair counts see only \(q\) and \(h=|\mathrm{Cl}|\), never whether \(\mathrm{Cl}=C_4\) or \(C_2\times C_2\); the primitive series has poles only at \(|x|=q^{-1/3},q^{-1/4},q^{-1/2}\) with no additional class-character poles beyond the universal factor \(1-x^4=1-x\cdot(1+x+x^2+x^3)\).

**Proposition 4.1 (genus-1 degeneracy; proved).** For every elliptic curve over \(\mathbb F_q\) with rational origin and \(h>1\), every nontrivial character has \(L_A(x,\chi)=1-x\); pair counts depend only on \((q,h)\) and not on the group structure of \(\mathrm{Cl}\).

**Existence over \(\mathbb F_3\) and \(\mathbb F_5\).** Over \(\mathbb F_3\), direct enumeration of the six smooth short Weierstrass curves gives \(\#E(\mathbb F_3)\in\{1,4,7\}\); no curve has \(h=3\) or \(5\). The PID curve \(y^2=x^3+2x+2\) has \(h=1\); the first \(h>1\) example is
\[
E:y^2=x^3+x,\qquad \#E(\mathbb F_3)=4,\qquad E(\mathbb F_3)\cong C_4,
\]
for instance \((2,1)\) has order \(4\). Over \(\mathbb F_5\), values \(\#E\in\{2,3,4,5,6,7,8,9,10\}\) occur.

**Direct \(\mathbb F_3\) check (\(h=4\), \(\mathrm{Cl}=C_4\)).** Riemann–Roch bases \(\{x^i:2i\le n\}\cup\{x^jy:2j+3\le n\}\) give exact-degree element counts \(2,0,6,18,54\) for \(n=0,\dots,4\), i.e. \(2A_n(0)\). Enumerating all pairs through height \(14\) and checking common zeros at every affine point over \(\mathbb F_3\) and \(\mathbb F_9\) (sufficient for \(b\le2\)) yields, with \(h\) denoting the area height,
\[
\begin{array}{c|rrrrr}
h & 6 & 9 & 11 & 12 & 14\\ \hline
Q_0\ \text{(all function pairs)} & 3&9&27&27&81\\
P_0\ \text{(direct primitive)} & 3&9&18&27&54\\
P_0\ \text{(character formula (2.8))} & 3&9&18&27&54\\
Q_0/\zeta_A(x^4)\ \text{(naive)} & 3&9&27&27&72
\end{array} \tag{4.5}
\]
The naive quotient has coefficient \(-27\) at height \(13\), where both \(Q_0\) and \(P_0\) vanish. At height \(11\) the primitive deficit \(27-18=9\) is the first deviation; at height \(14\) it is \(81-54=27\). Moreover \(\widehat P(1)=\sum_kP_k\) has coefficients \(3,9,81,27,234\) at heights \(6,9,11,12,14\), so the average over residual classes is also not \(P_0\).

**\(\mathbb F_5\) examples.** Analytic evaluation of (4.4) gives
\[
\begin{array}{c|c|rrrrrrr}
E/\mathbb F_5 & h,\mathrm{Cl} & 6&9&11&12&13&14&16\\ \hline
y^2=x^3+4x+2 & 3,\ C_3 &5&25&115&125&0&560&0\\
y^2=x^3+3x+2 & 5,\ C_5 &5&25&105&125&0&520&0\\
\#E=4 & 4,\ C_4\text{ or }C_2^2 &5&25&110&125&0&540&0
\end{array} \tag{4.6}
\]
The \(h=4\) row is identical for \(C_4\) and \(C_2\times C_2\), illustrating genus-1 blindness. Direct enumeration of the \(h=3\) curve at height \(6\) gives \(5\), matching (4.6). The alternating corrections at height \(11\) vary through \((h-1)\) in (4.4).

## 5. Genus 2: distinct and coincident class-group \(L\)-polynomials

### 5.1 The \(C_2\times C_2\) curve

Take
\[
C:y^2=x^5+x^4+2x^3+2x\quad\text{over }\mathbb F_3,
\]
with \(\infty\) the point at infinity. Point counts \(N_1=3\), \(N_2=5\) give
\[
P_C(T)=1-T-2T^2-3T^3+9T^4,\qquad h=P_C(1)=4. \tag{5.1}
\]
The affine rational points \((0,0)\) and \((1,0)\) are Weierstrass points; their classes are distinct nonzero \(2\)-torsion elements, so \(\mathrm{Cl}=C_2\times C_2\). Label classes \(0,1=(0,0)-\infty,2=(1,0)-\infty,3=1+2\). Riemann–Roch and the rational points give
\[
\begin{array}{c|rrrrrrrrr}
n&0&1&2&3&4&5&6&7&8\\ \hline
A_n(0)&1&0&3&0&9&27&81&243&729\\
A_n(1)=A_n(2)&0&1&0&3&9&27&81&243&729\\
A_n(3)&0&0&1&3&9&27&81&243&729
\end{array} \tag{5.2}
\]
with \(A_n(k)=3^{n-2}\) for all \(k\) and \(n\ge4\); sums reproduce \([x^n]P_C/(1-3x)=1,2,4,9,36,108,324,972,2916\). The four characters on classes \((0,1,2,3)\) give
\[
\begin{array}{c|c|c}
\chi & L_A(x,\chi) & L_C(x,\chi)=L_A/(1-x)\\ \hline
1 & \zeta_A(x)=P_C(x)/(1-3x) & -\\
(1,1,-1,-1),\ (1,-1,1,-1) & 1+2x^2-3x^3 & 1+x+3x^2\\
(1,-1,-1,1) & 1-2x+4x^2-3x^3 & 1-x+3x^2
\end{array} \tag{5.3}
\]
The reciprocal roots (Frobenius eigenvalues) of \(L_C(x,\chi)\) are
\[
\beta=\frac{-1\pm i\sqrt{11}}2\quad(\text{multiplicity }2),
\qquad
\beta=\frac{1\pm i\sqrt{11}}2\quad(\text{multiplicity }1), \tag{5.4}
\]
all with \(|\beta|=\sqrt3=q^{1/2}\). Unlike genus \(1\), the class-group characters now produce genuinely different weight-one Frobenius spectra.

**Direct ring check.** Using the genus-2 basis \(\{x^i:2i\le n\}\cup\{x^jy:2j+5\le n\}\) and checking common zeros at all affine points over \(\mathbb F_3,\mathbb F_9\) for \(b\le2\), raw counts \(2,0,6,0,18\) give
\[
Q_0:\ \{6:3,12:9,14:27\},
\qquad
P_0:\ \{6:3,12:9,14:18\}, \tag{5.5}
\]
matching (2.8). The naive quotient \(Q_0/\zeta_A(x^4)\) has coefficients
\[
\{6:3,\ 10:-6,\ 12:9,\ 14:27,\ 18:24,\ 19:189\},
\]
with a negative coefficient at height \(10\). The character formula predicts
\[
P_0(x)=3x^6+9x^{12}+18x^{14}+27x^{15}+63x^{17}+81x^{18}+\cdots . \tag{5.6}
\]

**\(L\)-reconstruction from twisted counts.** Computing \(\widehat Q,\widehat P\) from (5.2), (2.3)–(2.4) verifies \(\widehat Q(\chi;x)=L_A(x^4,\chi)\widehat P(\chi;x)\) through \(x^{40}\) for all four characters. Forming the ratio and extracting leading terms recovers
\[
L_A(x,\chi)=[1,0,2,-3]\quad\text{for }\chi=(1,1,-1,-1),(1,-1,1,-1),
\qquad
L_A(x,\chi)=[1,-2,4,-3]\quad\text{for }\chi=(1,-1,-1,1),
\]
exactly as in (5.3). Thus the twisted primitive series determines the individual class-group \(L\)-polynomials, not merely their union.

**Pole structure of the untwisted \(P_0\).** Exact rational summation of (2.8) gives denominator
\[
(x+1)(x^2+1)(3x^2-1)(3x^2+1)(3x^3-1)
(3x^8-x^4+1)(3x^8+x^4+1)(9x^{16}-3x^{12}-2x^8-x^4+1), \tag{5.7}
\]
with numerator and denominator both of degree \(42\). Apart from the universal \((1-3x^3)\) and \((1-9x^4)=(1-3x^2)(1+3x^2)\) geometric tails and sign normalisations, the denominator contains \(P_C(x^4)=1-x^4-2x^8-3x^{12}+9x^{16}\) and the two distinct factors \(1+x^4+3x^8\) and \(1-x^4+3x^8\) coming from \(L_C(x^4,\chi)\). The common \(1-x^4\) factor cancels one copy of \(1-x\), leaving \((x+1)(x^2+1)\). Every factor on \(|x|=3^{-1/8}\) is a scaled Frobenius eigenvalue \(\beta^{-1/4}\). The untwisted primitive series already exposes the full union of curve and class-character Frobenius poles.

### 5.2 The new cyclic \(C_3\) curve

Among the \(162\) smooth odd-degree genus-2 models over \(\mathbb F_3\), three have \(h=3\). We use
\[
C:y^2=f(x)=x^5+2x^4+2x^3+x^2+2\qquad\text{over }\mathbb F_3. \tag{5.8}
\]
It has \(N_1=1\), \(N_2=11\), so
\[
P_C(T)=1-3T+5T^2-9T^3+9T^4,\qquad h=P_C(1)=3. \tag{5.9}
\]
Since \(3\) is prime, \(\mathrm{Cl}=C_3\). There are no affine \(\mathbb F_3\)-points; the degree-2 primes split as \(3\) principal-class places (with \(x\in\mathbb F_3\), \(y^2=2\) over \(\mathbb F_9\)) plus two places over \(x^2+1\) in classes \(\pm g\), and the six degree-3 places split \(3+3\) between classes \(\pm g\). Hence
\[
\begin{array}{c|ccc}
n & A_n(0)&A_n(1)&A_n(2)\\ \hline
0&1&0&0\\
1&0&0&0\\
2&3&1&1\\
3&0&3&3\\
n\ge4&3^{n-2}&3^{n-2}&3^{n-2}
\end{array} \tag{5.10}
\]
with sums \(1,0,5,6,27,\dots\) reproducing \(P_C(x)/(1-3x)\). The script verifies the total sums against \(\zeta_A=P_C(x)/(1-3x)\), verifies \(Q_k=\sum_l\zeta_l(x^4)P_{k-l}\) and \(\widehat Q(\chi)=\zeta_A(x^4,\chi)\widehat P(\chi)\) for all three characters through \(x^{30}\) (max error \(3.5\cdot10^{-12}\)), and recovers
\[
L_A(x,\chi_1)=L_A(x,\chi_2)=1+2x^2-3x^3=(1-x)(1+x+3x^2) \tag{5.11}
\]
from the ratio (2.9). The same \(L_C=1+x+3x^2\) already appeared as one character of the \(C_2\times C_2\) curve (5.3), showing that equal \(L\)-factors can occur on different curves and different groups; class-indexed data, not just the unlabelled multiset of \(L\)-factors, is required to see the group law. Direct coordinate-ring enumeration (Riemann–Roch bases \(x^i,x^jy\); coprimality checked over all affine points of degree \(\le2\)) gives
\[
Q_0=\{6:3,12:9,14:27\},\qquad P_0=\{6:3,12:9,14:18\}, \tag{5.12}
\]
matching the character formula; the complete \(P_k\) at height \(14\) is \((18,6,6)\).

## 6. Number-field ideal-pair theorem and Hilbert class fields

### 6.1 The ideal-pair convolution over number fields

Let \(K\) be a number field, \(\mathrm{Cl}(K)\) its ideal class group, \(h=h_K\), and for \(k\in\mathrm{Cl}(K)\) put
\[
\zeta_k(s):=\sum_{\substack{I\subseteq\mathcal O_K,\ I\ne0\\ [I]=k}}N(I)^{-s},
\qquad
L_K(s,\chi):=\sum_{I\ne0}\chi(I)N(I)^{-s}
=\sum_{k\in\mathrm{Cl}(K)}\chi(k)\zeta_k(s). \tag{6.1}
\]
Class-group characters are trivial on principal ideals, so \(L_K(s,\chi)\) is the unramified class-group \(L\)-function (\(\chi=1\) gives \(\zeta_K\)). Define at the **ideal level**
\[
Q_k(s):=\sum_{\substack{M,N\ \mathrm{integral}\\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}=\zeta_k(3s)\zeta_k(s),
\qquad
P_k(s):=\sum_{\substack{M,N\ \mathrm{integral}\\ (M,N)=1,\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}. \tag{6.2}
\]

**Theorem 6.1 (number-field ideal-pair convolution; proved).** For every number field \(K\),
\[
Q_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)\,P_{k-l}(s),
\qquad
\widehat Q(\chi;s)=L_K(4s,\chi)\,\widehat P(\chi;s), \tag{6.3}
\]
where \(\widehat Q(\chi;s)=\sum_k\chi(k)Q_k(s)\) and similarly for \(P\). Consequently
\[
P_0(s)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}(K)}}
\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)},\qquad
L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)} \tag{6.4}
\]
recover \(L_K(s,\chi)\) as a Dirichlet series on \(\operatorname{Re}s>1\) from class-indexed data.

*Proof.* Let \(G=(M,N)\) be the gcd ideal of integral ideals \(M,N\) in class \(k\), set \(l=[G]\), \(M'=MG^{-1}\), \(N'=NG^{-1}\). Then \((M',N')=1\), \([M']=[N']=k-l\), and norm multiplicativity gives \(N(M)^{-3s}N(N)^{-s}=N(G)^{-4s}N(M')^{-3s}N(N')^{-s}\). Summing over \(G\) in class \(l\) gives \(\zeta_l(4s)\); summing over the coprime residual pair gives \(P_{k-l}(s)\). Uniqueness of gcd gives the equality. Fourier transform turns convolution into multiplication and \(\sum_l\chi(l)\zeta_l(4s)\) into \(L_K(4s,\chi)\); \(P_k(1)=\delta_{k0}\), hence \(\widehat P(\chi;1)=1\), makes the quotient invertible. \(\square\)

**Remarks on the dictionary.** The variable \(x=q^{-s}\), the degree valuation \(\deg\), and \(\mathrm{Pic}^0(C)(\mathbb F_q)\) are replaced by the norm variable \(N(\cdot)^{-s}\) and the ideal class group. The exponent \(4\) in \(\zeta_l(4s)\) is the scaling degree (a common ideal \(G\) multiplies \(N(M)^3N(N)\) by \(N(G)^4\)); the factor \(3\) comes from the asymmetry \(3u+v\). No ordering \(N(M)>N(N)\) is needed; if imposed, common scaling preserves it and (6.3) remains true with ordered \(P_k\). Archimedean places do not enter (6.1)–(6.3); Gamma factors, the different, \(w_K\) and the regulator appear only in completed functional equations and class-number residues. For a ray-class modulus \(\mathfrak m\) (including the real infinite place for narrow class fields), replace \(\mathrm{Cl}(K)\) by \(\mathrm{Cl}_{\mathfrak m}(K)\), \(\zeta_k\) by partial ray zeta functions, and \(L_K\) by the ray-class \(L\)-function; the same proof with local congruence exclusions gives
\[
Q_k^{\mathfrak m}(s)=\sum_{l\in\mathrm{Cl}_{\mathfrak m}(K)} \zeta_l^{\mathfrak m}(4s)P_{k-l}^{\mathfrak m}(s). \tag{6.5}
\]
The finite ray class group absorbs unit/sign ambiguities and (6.5) recovers the corresponding Hecke/Grössencharacter \(L\)-functions.

**Comparison with the classical primitive-element formula.** For an imaginary quadratic field \(K\) with finite unit group of order \(w_K\) and class number \(h\), the primitive element zeta (not divisible by any rational integer \(>1\)) satisfies
\[
P_K(s):=\sum_{\substack{z\in\mathcal O_K\setminus\{0\}\\ \mathrm{rational\ primitive}}}N(z)^{-s}
=\frac{w_K}{h\,\zeta(2s)}\sum_{\chi\in\widehat{\mathrm{Cl}(K)}}L_K(s,\chi)
\qquad(\operatorname{Re}s>1). \tag{6.6}
\]
The local factor of \(L_K(s,\chi)/\zeta(2s)\) is exactly the primitive local factor at every rational prime (split, inert, ramified); every principal ideal has exactly \(w_K\) generators of the same norm. Here the class-group \(L\)-functions sit in the **numerator** because the scaling object is the fixed rational integer \(p\) (scaling \(z\mapsto pz\) multiplies every norm by \(p^2\)), so the primitivity factor is the same \(\zeta(2s)^{-1}\) for every \(\chi\). In the Pythagorean pair problem the gcd is not a fixed rational integer but an arbitrary integral ideal \(E\) whose class varies; summing over its class gives \(\zeta_l(4s)\), whose Fourier transform is \(L_K(4s,\chi)\) and moves to the **denominator** in (6.4). This is the structural difference between single-element primitivity and pair/gcd primitivity.

**Obstacles for literal Pythagorean area counts in number fields.** (i) **Units and fundamental domains.** Only imaginary quadratic fields/orders have finite units \(w\in\{2,4,6\}\); real quadratic and higher fields have infinite unit groups, so counting elements rather than ideals requires a fundamental domain in the unit lattice and normalized height. (ii) **Archimedean height and norms.** The area \(mn(m^2-n^2)\) has archimedean size \(\prod_v|mn(m^2-n^2)|_v\), not a multiplicative function of ideal classes. The ideal identity is
\((mn(m^2-n^2))=E^4MNF\), where \(E=(m,n)\), \(M=(m)E^{-1}\), \(N=(n)E^{-1}\), and \(F=(m^2-n^2)E^{-2}\) is an integral ideal coprime to \(M,N\) of class \(2k\) (\(k=-[E]\)). Unlike the function-field case where \(\deg F=2u\) is forced by the unique point at infinity and \(\deg(m^2-n^2)=2a\), in number fields the norm and class of \(F\) depend on the relative unit and on archimedean cancellation; there is no ordering \(a>b\) guarding against cancellation. Thus \(N(F)\) is not determined by \(N(M),N(N)\), and a literal area count does not reduce to a convolution in the single variable \(s\) unless one counts triples \((M,N,F)\) with compatibility conditions. (iii) **No degree grading.** There is no additive degree map on fractional ideals with \(\deg(EM)=\deg E+\deg M\) and a finite set below each bound; one must impose archimedean boxes (or use norm of the ideal), and the shape of the region enters the error term. (iv) **Nonmaximal orders.** For an order \(\mathcal O\) of conductor \(\mathfrak f\), only ideals coprime to \(\mathfrak f\) are invertible; ring class groups/\(L\)-functions replace the class group, and local factors at primes dividing \(\mathfrak f\) require modification.

**Unit dependence even for imaginary quadratic fields.** For \(K=\mathbb Q(i)\), \(m=2+i\), \(n=1\):
\(N(mn(m^2-n^2))=5\cdot1\cdot20=100\); multiplying \(m\) by the unit \(i\) gives \(m'=-1+2i\) with \(N(m'n(m'^2-n^2))=5\cdot1\cdot32=160\), although \((m)=(m')\). Thus actual Pythagorean height is not an ideal invariant even when \(w_K\) is finite. Nonprincipal gcd ideals add a second obstruction: when \(h>1\), the residual ideals \(M,N\) after removing \((m)+(n)\) need not be principal and cannot be represented by element pairs. The clean invariant is therefore the ideal-class/norm-height pair (6.2), or the principal-class element count after replacing Pythagorean height by the norm-height \(N(m)^3N(n)\).

### 6.2 Numerical verification and Hilbert class field / Artin dictionary

**Exact verification.** For each discriminant \(D=-20,-23,-47,-120,5,40\), all ideals of norm \(\le4096\) were enumerated from prime-ideal factorizations (PARI class groups), \(P_k\) was computed directly from coprime ideal pairs, and \(Q_k\) from \(\zeta_k(3s)\zeta_k(s)\). The exact convolution (6.3) held for every \(n\le4096\), and \(\widehat Q/\widehat P\) division recovered \(L_K(s,\chi)\) at fourth powers \(m^4\le4096\) (\(m\le8\)) with max error \(<7\times10^{-14}\) for every character. For \(D=-47\), the recovered first coefficients of \(L_K(s,\chi_1)\) are \(1,\,0.618034,\,-1.618034,\,-0.618034,\,0,\,-1,\,0.618034,\,-1\), exactly the Round-13 coefficients. Explicit PARI Hilbert class fields gave
\[
\begin{array}{c|c|c|c|c}
D&h&\deg(H/K)&\deg(H/\mathbb Q)&\mathrm{disc}(H)\\ \hline
-20&2&2&4&400=(-20)^2\\
-23&3&3&6&-12167=(-23)^3\\
-47&5&5&10&-229345007=(-47)^5\\
-120&4&4&8&207360000=(-120)^4
\end{array} \tag{6.7}
\]
All have absolute discriminant \(D_K^{h_K}\), as required for a finite-unramified extension; for \(D=-20,-23\), PARI also confirms full Galois group orders \(4,6\). The real quadratic test fields \(D=5,40\) obey (6.3), showing unit rank does not affect the ideal-level theorem.

**Hilbert class field and Artin dictionary.** Fix a Hilbert class field datum \((K,H)\) as formalized in the catalog: `Catalog.Pythagorean.HilbertClassField.IsHilbertClassField K H` bundles a finite Galois extension \(H/K\), unramifiedness at every finite prime, and an Artin reciprocity isomorphism `artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`. It proves `finrank_eq_classNumber : Module.finrank K H = classNumber K`, `mul_comm` (Galois group abelian), and `bijective_algebraMap_iff : Function.Bijective (algebraMap K H) ↔ classNumber K = 1`. `Catalog.Novelty.HilbertClassFieldReciprocity.finrank_eq_classNumber` and `finrank_one_of_classNumber_one` give the same degree identity from the reciprocity isomorphism; `Catalog.Algebra.IdealClassGroupBridge.classNumber_one_iff_pid` connects class number one to principality. `Catalog.NumberTheory.HilbertClassFieldLanglands` defines `IdealClassCharacter K := ClassGroup (RingOfIntegers K) →* ℂˣ`, `HilbertGaloisCharacter K H := (H ≃ₐ[K] H) →* ℂˣ`, `classToGalois e χ := χ.comp e.toMonoidHom`, `galoisToClass e ρ := ρ.comp e.symm.toMonoidHom`, inverse laws `classToGalois_galoisToClass`/`galoisToClass_classToGalois`, and the `unramifiedGL1Correspondence` mul-equivalence between ideal-class characters and one-dimensional complex Galois characters of \(H/K\). `Catalog.NumberTheory.HilbertClassFieldDescent` adds `character_descent`, `galoisEquivQuotient`, and `classFieldGL1Correspondence` for class fields of subgroups \(S\le\mathrm{Cl}(K)\).

For \(\chi\in\widehat{\mathrm{Cl}(K)}\), let \(\rho_\chi:=\mathrm{classToGalois}(e,\chi)\), so \(\rho_\chi(\sigma)=\chi(e(\sigma))\). Then
\[
L_K(s,\chi)=\sum_{I\ne0}\chi(I)N(I)^{-s}=L(s,\rho_\chi) \tag{6.8}
\]
is the Artin \(L\)-function of the one-dimensional character \(\rho_\chi\) of \(\mathrm{Gal}(H/K)\) (conductor \(1\) on the \(K\)-side, unramified at all finite primes, trivial infinity type). Equation (6.4) recovers \(L_K(s,\chi)\) from class-indexed pair counts; Fourier inversion over the finite group \(\mathrm{Cl}(K)\) recovers the values \(\chi(k)\), hence \(\rho_\chi\) via `classToGalois`, hence the Artin character on \(\mathrm{Gal}(H/K)\). Conversely, knowing \(\rho_\chi\) and the Artin map evaluates \(\chi(e(\sigma))\) at Frobenius classes and determines the partial zeta twist \(\sum_k\chi(k)\zeta_k=L_K(s,\chi)\).

For imaginary quadratic \(K\), automorphic induction gives the weight-one theta/dihedral dictionary. For \(\chi\in\widehat{\mathrm{Cl}(K)}\) put
\[
\theta_\chi(z):=\sum_{I\subseteq\mathcal O_K,\ I\ne0}\chi(I)\,q^{N(I)},\qquad q=e^{2\pi iz}. \tag{6.9}
\]
If \(\chi\) is non-real (order \(>2\)), \(\theta_\chi\) is a weight-one primitive cusp form of level \(|D_K|\) and nebentypus \(\chi_{D_K}\), with \(L(\theta_\chi,s)=L_K(s,\chi)\); this is the classical dihedral CM newform construction (Hecke; Duke–Friedlander–Iwaniec; Deligne–Serre). If \(\chi\) is real (quadratic/genus), \(L_K(s,\chi)\) factors into genus Dirichlet \(L\)-functions and \(\theta_\chi\) is an Eisenstein/theta weight-one object. Since conjugation sends a class \(k\) to \(-k\) and \(\zeta_k(n)=\zeta_{-k}(n)\) for imaginary quadratic \(K\), one has \(L_K(s,\chi)=L_K(s,\bar\chi)\) and \(\theta_\chi=\theta_{\bar\chi}\); characters pair as \(\{\chi,\bar\chi\}\), giving \((h-1)/2\) independent cusp forms, and Galois-conjugate pairs form one rational newform orbit. For \(D=-47\), \(\mathrm{Cl}=C_5\): the pairs \(\{\chi_1,\chi_4\}\), \(\{\chi_2,\chi_3\}\) give two conjugate \(L\)-functions with coefficients in \(\mathbb Q(\sqrt5)\), forming the LMFDB newform orbit `47.1.b.a` (Round 13: traces match for \(n\le2000\), 0 mismatches). For \(D=-23\), \(\mathrm{Cl}=C_3\), the single pair gives a level-23 rational weight-one dihedral form; for \(D=-20\) (\(C_2\)) and \(D=-120\) (\(C_2\times C_2\)) all characters are quadratic/genus.

**What number-field data can and cannot recover.** Class-indexed pair data \((Q_k,P_k)\) (equivalently \(\widehat Q(\chi),\widehat P(\chi)\)) determine all \(L_K(s,\chi)\), hence all Artin characters \(\rho_\chi\) on \(H_K\), hence all weight-one theta/dihedral newform \(L\)-functions \(L(\theta_\chi,s)\) and their Fourier coefficients. Untwisted data \(Q_0^{\rm elem}\) alone give only the character-average; the number-field analogue of the untwisted class-character conjecture is that generically the untwisted principal/pair series determines the multiset \(\{L_K(s,\chi)\}\), but not the labeling of characters or the group law. Finite \(\mathrm{Cl}(K)\) and \(\theta_\chi=\theta_{\bar\chi}\) create unavoidable multiplicity-two identifications.

## 7. Inverse theorems, degeneracy, and conjecture

**Theorem 7.1 (twisted inverse; proved, Theorem 2.1 and (2.9)).** Fix \(C,\infty,A,\mathrm{Cl}\) and suppose the class-indexed series \(Q_k(x)\), equivalently the partial zeta coefficients \(A_n(k)\) and \(\zeta_k\), are known. If for every \(\chi\in\widehat{\mathrm{Cl}}\) the twisted primitive series \(\widehat P(\chi;x)\) is known, then
\[
L_A(x,\chi)=\frac{\widehat Q(\chi;x)}{\widehat P(\chi;x)}\Big|_{x^4\mapsto x} \tag{7.1}
\]
is determined, hence \(L_C(x,\chi)=L_A(x,\chi)/(1-x)\), its Frobenius eigenvalues, the trivial \(P_C(x)\) from \(L_A(x,1)=\zeta_A(x)\), and by discrete Fourier inversion the individual partial zetas \(\zeta_k\) and pair distributions \(R_{u,v}(k)\). Conversely, \(L_A(x,\chi)\) together with \(\widehat Q(\chi)\) determines \(\widehat P(\chi)\), and hence \(P_0\) by (2.8). The quotient is a Laurent series at \(0\); extracting coefficients at \(x^0,x^4,x^8,\dots\) recovers the polynomial \(L_A(x,\chi)\). The reconstruction is verified in (5.3) for the \(C_2\times C_2\) curve (through \(x^{40}\)) and in (5.11) for the \(C_3\) curve (through \(x^{30}\)).

**Conjecture 7.2 (untwisted class-character inverse).** For genus \(g\ge2\) and a generic curve (no accidental cancellation among character \(L\)-factors), the single untwisted series \(P_0(x)\) determines the multiset of nontrivial class-group \(L\)-polynomials \(\{L_A(x,\chi)\}_{\chi\ne1}\), and hence their Frobenius eigenvalues, without prior knowledge of the class labels.

*Evidence.* In (5.7), the denominator of \(P_0\) visibly contains \(P_C(x^4)\) and the distinct factors \(L_C(x^4,\chi)\); a finite prefix of \(P_0\) through sufficiently large height plus Padé/Berlekamp–Massey reconstruction yields a denominator whose \(x^4\)-factors separate the Frobenius data. *Caveats.* Coincident \(L\)-polynomials occur: on the \(C_2\times C_2\) curve \(1+x+3x^2\) has multiplicity \(2\), and on the new \(C_3\) curve both nontrivial characters share \(1+x+3x^2\), so the untwisted denominator cannot distinguish the number of characters with a given \(L\)-factor or the group law. Two characters with the same \(L\) contribute to a single denominator factor of multiplicity one in the sum, and only their sum appears. Recovering the number of characters with a given \(L\), or the group law of \(\mathrm{Cl}\), requires the class-indexed/twisted counts or the partial zetas. A finite-prefix height bound is open; cancellation with the numerator of \(P_0\) can hide a factor, analogous to the PID caveat. We state this as a structural conjecture supported by (5.3)–(5.12), not as a general finite-bound theorem.

## 8. Function-field versus number-field comparison

\[
\begin{array}{c|c|c}
 & \text{function field }A=\Gamma(C\setminus\{\infty\}) & \text{number field }\mathcal O_K\\ \hline
\text{grading} & \deg\colon A\to\mathbb Z_{\ge0},\ \infty\text{ valuation} & \text{no degree; ideal norm }N(I)\\
\text{height} & H=\deg(mn(m^2-n^2))=3a+b=4c+3u+v & \text{ideal norm-height }N(M)^3N(N)\\
\text{class group} & \mathrm{Pic}^0(C)(\mathbb F_q),\ h=P_C(1) & \mathrm{Cl}(K),\ h_K\\
\text{units} & A^\times=\mathbb F_q^\times\text{ finite} & \mathcal O_K^\times\text{ infinite except imaginary quadratic}\\
\text{partial zeta} & \zeta_k(x)=\sum A_n(k)x^n,\ \text{rational} & \zeta_k(s)=\sum_{[I]=k}N(I)^{-s},\ \text{not rational}\\
\text{convolution} & Q_k=\sum_l\zeta_l(x^4)P_{k-l} & Q_k=\sum_l\zeta_l(4s)P_{k-l}\\
\text{inversion} & L_A(x^4,\chi)\text{ in denominator} & L_K(4s,\chi)\text{ in denominator}\\
\text{literal area} & \text{exact: ord}_\infty(m^2)>\,\text{ord}_\infty(n^2) & \text{fails: units, }N(m^2-n^2),\ F,\ \text{nonprincipal gcd}\\
\text{verified instances} & \mathbb F_3,\mathbb F_5\text{ elliptic; }\mathbb F_3\ C_2^2,C_3;\ \mathbb F_3[t]\ \text{ray }C_4,C_{13} & D=-20,-23,-47,-120,5,40\text{ through norm }4096
\end{array}
\]
The table summarizes the exact theorem-level distinction. In both settings the class-group \(L\)-functions enter as denominators in the twisted primitive formula; the difference is that the function field supplies an additive degree grading and non-cancellation at the unique point at infinity, whereas the number field supplies multiplicative ideal norms but neither a degree valuation nor a unit-free element/area height. Both statements are structural encoding theorems, not algorithms for class groups, factoring, or discrete logarithms.

## 9. Computational data and verification paths

All computations were performed under `~/newmath`; `~/lean` was not modified. The data come from
\[
\texttt{experiments/pythagorean\_zeta\_round16\_classgroup.py}\to \texttt{output\_round16\_classgroup.txt},
\]
\[
\texttt{experiments/pythagorean\_zeta\_round17\_classgroup.py}\to \texttt{output\_round17\_classgroup.txt},
\]
\[
\texttt{experiments/pythagorean\_zeta\_round17\_nf.py}\to \texttt{output\_round17\_nf.txt},
\]
with detailed tables in `round16/classgroup-inverse.md`, `round17/classgroup-general.md`, `round17/numberfield-classfield.md`, and `round17/SUMMARY.md`.

Summary of verified instances:
- \(E/\mathbb F_3:y^2=x^3+x\), \(h=4\), \(\mathrm{Cl}=C_4\), direct enumeration through height \(14\), table (4.5);
- elliptic curves over \(\mathbb F_5\) with \(h=3,4,5\), analytic evaluation of (4.4), table (4.6);
- \(C/\mathbb F_3:y^2=x^5+x^4+2x^3+2x\), \(h=4\), \(\mathrm{Cl}=C_2\times C_2\), direct enumeration and twisted reconstruction through \(x^{40}\), tables (5.1)–(5.7);
- \(C/\mathbb F_3:y^2=x^5+2x^4+2x^3+x^2+2\), \(h=3\), \(\mathrm{Cl}=C_3\), convolution/inversion through \(x^{30}\), direct primitive counts through height \(14\), tables (5.8)–(5.12);
- ray classes over \(\mathbb F_3[t]\): \(\mathfrak m=t^2+1\) (\(C_4\)) and \(\mathfrak m=t^3+2t+1\) (\(C_{13}\)), convolution/inversion through \(x^{30}\), direct enumeration through heights \(14\) and \(18\);
- number-field ideals for \(D=-20,-23,-47,-120,5,40\), exact convolution through norm \(4096\), first eight \(L\)-coefficients recovered with error \(<7\times10^{-14}\), PARI Hilbert class fields for \(D=-20,-23,-47,-120\).

The direct enumerations are small (\(q=3,5\); heights at most \(14\)–\(18\)); the algebraic identities (2.5)–(2.8), (3.1)–(3.2), and (6.3)–(6.4) were verified as formal power series / Dirichlet series through the stated truncations. The genus-2 denominator (5.7) was obtained by exact rational (sympy) summation of (2.8).

## 10. Scope, limitations, and outlook

1. **Hypotheses.** Throughout the function-field part, \(q\) is odd, \(C\) is smooth projective with a chosen rational point \(\infty\), and \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\). The class group is \(\mathrm{Cl}=\mathrm{Pic}^0(C)(\mathbb F_q)\), finite of order \(h=P_C(1)\). The identity (2.5) requires the divisor-class bijection of §2 and the elementary character theory of the finite abelian group \(\mathrm{Cl}\); it does not require the Weil bound (which enters only the pole locations and the Frobenius interpretation). The number-field theorem (6.3) is exact for any number field and maximal order; ray-class and nonmaximal-order versions are obtained as described in §6.1.
2. **Primitivity.** \(P_0\) counts strict ideal-coprime pairs \((m,n)=A\) in the function-field case and coprime integral ideal pairs in the number-field case. The weaker "no common nonconstant element" primitive notion is not equal to \(P_0\) when \(h>1\) and is not computed here.
3. **Multi-infinity and number-field area obstructions.** Actual geometric area convolution with several points at infinity and literal number-field Pythagorean area heights are both obstructed as detailed in §§2 and 6; the clean statements use one point at infinity (or formal degree height) and ideal-class/norm-height pairs, respectively.
4. **Finite verification.** All direct enumerations are over very small finite fields and bounded height. The genus-2 \(L\)-reconstruction is algebraic and formal through \(x^{30}\)–\(x^{40}\); no general finite-prefix reconstruction bound is proved for genus \(g\ge2\); Conjecture 7.2 ignores multiplicity and cancellation subtleties (and the \(C_3\) example shows coincident \(L\)-factors across different curves). The number-field checks are finite truncations through norm \(4096\), with eight \(L\)-coefficients and small PARI class groups; the ideal-level theorem itself is formal and exact.
5. **Ray classes.** The ray-class formulas (3.1)–(3.2) and (6.5) are proved by the same divisor-gcd argument; numerical verification is over \(\mathbb F_3[t]\) for \(C_4\) and \(C_{13}\). Number-field ray-class examples and local Euler factor tables are not implemented numerically here.
6. **Arithmetic interpretation and crypto boundary.** Knowing complete class-indexed pair data \(P_j\) or \(\widehat P(\chi)\) would recover class-group character \(L\)-functions and Frobenius eigenvalues via (7.1). Conversely, computing those twisted counts from a curve requires data indexed by all \(\chi\in\widehat{\mathrm{Cl}}\), with \(h\approx q^g\) potentially exponential in \(g\), and enumeration of functions of growing pole degree is itself exponential in the height. In number fields the same caveats hold, with the additional cost of unit fundamental domains and archimedean boxes. Thus the identities are exact oracle equivalences/elementary structural bridges when the class group and class-indexed data are supplied; they give no attack on factoring, discrete logarithms, class-group computation, or cryptosystems. The genus-1 untwisted oracle recovers only \(\#E(\mathbb F_q)\), already polynomial-time by Schoof, and no new class-number/regulator algorithm is obtained.
7. **Literature/novelty boundary.** The ingredients are classical: partial zeta functions and class-group/Artin \(L\)-functions, function-field height zeta functions and the Schanuel phenomenon, ray-class/Dirichlet–Hecke \(L\)-functions, the classical primitive-element formula (6.6), and the Hilbert class field/Artin reciprocity dictionary. The new contributions here are the general class-convolution and inversion theorems with exact data-recovery statements, the multi-infinity/formal-height analysis, the ray-class \(C_4/C_{13}\) verification, the new \(C_3\) genus-2 curve and its coincident-\(L\) phenomenon, the number-field ideal-pair convolution (6.3)–(6.4) with its explicit verification and obstruction list, and the function-field/number-field comparison. They are elementary structural results packaging standard objects, not a new analytic method.

## References

- J. S. Milne, *Class Field Theory* (lecture notes); Kedlaya's class field theory notes (as cited in the Round-16 and Round-17 project reports).
- J.-P. Serre; P. DiPippo (1990); D. Wan (1992), function-field height zeta functions and the function-field Schanuel theorem (as cited in `round15/function-field-2.md`).
- L. Thunder and M. Widmer, *Counting points of fixed degree and given height over function fields*, Bull. London Math. Soc. 45 (2013), arXiv:1106.0696.
- B. Cha and A. Conceição, *A polynomial analogue of Berggren's theorem on Pythagorean triples*, Proc. Amer. Math. Soc. (2024), arXiv:2310.02144.
- J. Leitzel, M. L. Madan, and C. Queen (1975); C. Stirpe (2014); A. Mercuri and C. Stirpe, arXiv:1406.5365; Y. Shen and S. Shi, arXiv:1412.3505 (class-number-one function fields, as cited in `round15/function-field-2.md`).
- Partial zeta functions and Artin \(L\)-functions of unramified abelian covers of function fields: standard class field theory, as cited in `round16/classgroup-inverse.md`.
- PARI/GP `bnfinit`/`bnrinit` conventions and class-group calculations, as used in `round17/numberfield-classfield.md`.
- W. Duke, J. B. Friedlander, and H. Iwaniec, *Class group \(L\)-functions*; P. Deligne and J.-P. Serre, *Formes modulaires de poids 1*; K. Buzzard and A. Lauder, weight-one modular forms notes (dihedral weight-one newforms, as cited in `round17/numberfield-classfield.md`).
- LMFDB newform `47.1.b.a` (https://lmfdb.org/ModularForm/GL2/Q/holomorphic/47/1/b/a/), as cited in Round 13 and `round17/numberfield-classfield.md`.
- Internal catalog formalization references: `Catalog.Pythagorean.HilbertClassField`, `Catalog.Novelty.HilbertClassFieldReciprocity`, `Catalog.Algebra.IdealClassGroupBridge`, `Catalog.NumberTheory.HilbertClassFieldLanglands`, `Catalog.NumberTheory.HilbertClassFieldDescent` (read-only; `~/lean` untouched).
