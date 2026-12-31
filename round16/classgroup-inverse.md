# Pythagorean area zeta with nontrivial class group: ideal decomposition, character twists, and the inverse problem

**Round 16 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round16_classgroup.py`; output: `../experiments/output_round16_classgroup.txt`. All files under `~/newmath`; `~/lean` untouched.

## 0. Verdict

For a smooth projective curve \(C/\mathbb F_q\) with rational point \(\infty\) and \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\), let \(\mathrm{Cl}=\mathrm{Cl}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)\) and \(h=|\mathrm{Cl}|\). When \(h>1\) the PID identity \(Z_{\rm all}=\zeta_A(4s)Z_{\rm prim}\) fails for the actual coordinate-ring Pythagorean pairs. The obstruction is exactly that the gcd ideal \(E=(m,n)\) need not be principal, so the residual pair \((M,N)\) has the same possibly nontrivial divisor class \(k=-[E]\). The scalar factor \(\zeta_A(4s)\) must be replaced by convolution over \(\mathrm{Cl}\), and after Fourier transform by division by the class-group \(L\)-series \(L_A(x^4,\chi)\) for every \(\chi\in\widehat{\mathrm{Cl}}\). The strict ideal-coprime (primitive) pair series is

\[
 P_0(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}} \frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)},\qquad \widehat Q(\chi;x)=\sum_{u>v\ge0}c_{u,v}(\chi)x^{3u+v},\quad c_{u,v}(\chi)=\sum_{k\in\mathrm{Cl}}\chi(k)A_u(k)A_v(k),
 \tag{0.1}
\]

where \(A_n(k)\) counts effective divisors of degree \(n\) away from \(\infty\) in class \(k\). This is the function-field analogue of \(P_K=(w_K/(h_K\zeta(2s)))\sum_\chi L_K(s,\chi)\), but with \(L_A(x^4,\chi)\) in the **denominator**: character \(L\)-functions become extra Frobenius poles of the primitive height zeta on \(\Re s=1/8\), not just numerator twists. We verify (0.1) against direct Riemann–Roch enumeration for an elliptic curve with \(h=4\) over \(\mathbb F_3\) and a genus-2 curve with \(h=4\), \(\mathrm{Cl}=C_2\times C_2\), over \(\mathbb F_3\). The genus-2 example has two distinct nontrivial class-group \(L\)-polynomials and their Frobenius eigenvalues are recovered from twisted pair counts. The untwisted primitive series already exposes all nontrivial class-group \(L\)-factors in its pole denominator. Genus 1 is exceptional: all nontrivial characters have \(L_A(x,\chi)=1-x\), and untwisted pair counts see only \(h\), not the group structure.

## 1. Setup: ideals, functions, partial zetas, and class characters

Let \(q\) be odd, \(g=g(C)\), \(\infty\in C(\mathbb F_q)\), and put \(x=q^{-s}\). For an effective divisor \(D\) on \(C\setminus\{\infty\}\) define the class \([D-n\infty]\in\mathrm{Pic}^0(C)(\mathbb F_q)\cong\mathrm{Cl}\) for \(n=\deg D\). Let

\[
 A_n(k):=\#\{D\ge0:\ \infty\notin\mathrm{supp}(D),\ \deg D=n,\ [D-n\infty]=k\}, \qquad \zeta_k(x)=\sum_{n\ge0}A_n(k)x^n .
 \tag{1.1}
\]

Then \(\sum_{k}\zeta_k(x)=\zeta_A(s)=P_C(x)/(1-qx)\), and for a character \(\chi\in\widehat{\mathrm{Cl}}\),

\[
 L_A(x,\chi):=\sum_{n\ge0}b_n(\chi)x^n,\qquad b_n(\chi)=\sum_{k\in\mathrm{Cl}}\chi(k)A_n(k).
 \tag{1.2}
\]

For \(\chi=1\), \(L_A(x,1)=\zeta_A(s)=P_C(x)/(1-qx)\). For \(\chi\ne1\), \(L_A(x,\chi)\) is a polynomial of degree \(\le 2g-1\) with \(L_A(1,\chi)=0\); write \(L_A(x,\chi)=(1-x)L_C(x,\chi)\), where \(L_C(x,\chi)\) is the Artin/class-group \(L\)-polynomial of the corresponding unramified abelian character, of degree \(\le2g-2\). By class field theory and Weil, its reciprocal roots \(\beta\) satisfy \(|\beta|=\sqrt q\) when \(\chi\ne1\) is nontrivial. Fourier inversion gives \(\zeta_k(x)=h^{-1}\sum_\chi\overline{\chi(k)}L_A(x,\chi)\) and \(A_n(k)=h^{-1}\sum_\chi\overline{\chi(k)}b_n(\chi)\).

**Key distinction absent when \(h=1\).** A nonzero function \(f\in A\) modulo \(\mathbb F_q^\times\) corresponds to an effective divisor \(D_f=(\text{zeros of }f)\) of degree \(n=\deg f\) in the **principal class** \(k=0\). Hence the number of element classes of exact pole degree \(n\) is \(A_n(0)\), whereas \([x^n]\zeta_A(s)=a_n=\sum_kA_n(k)\) counts all ideals. For \(h=1\), \(A_n(0)=a_n\); for \(h>1\) they differ already at \(n=1\): \(A_1(0)=0\), while \(\sum_{k\ne0}A_1(k)\) equals the number of affine rational points. Thus the standard round-14/15 "ring invariants \(a_n\)" are total ideal counts, not function counts, and cannot be inserted into the PID formula.

## 2. Correct divisor/gcd decomposition and character expansion

For \(m,n\in A\setminus\{0\}\) with \(a=\deg m>b=\deg n\), write principal divisors

\[
 (m)=D_m-a\infty,\qquad (n)=D_n-b\infty,\qquad D_m,D_n\ge0,\quad [D_m-a\infty]=[D_n-b\infty]=0.
 \tag{2.1}
\]

Let \(E=D_m\wedge D_n=\gcd(D_m,D_n)\) be the **gcd ideal** in \(A\) (as an effective divisor away from \(\infty\)), of degree \(c\le b\), and put \(M=D_m-E\), \(N=D_n-E\). Then \(M,N\) are coprime effective divisors, of degrees \(u=a-c>v=b-c\ge0\), and if \(\gamma=[E-c\infty]\), both \(M,N\) lie in class \(-\gamma=:k\) because \([D_m]=0=[E]+[M]\), \([D_n]=0=[E]+[N]\). Since \(a>b\), the leading terms of \(m^2\) and \(n^2\) cannot cancel, so

\[
 H(m,n)=\deg(mn(m^2-n^2))=3a+b=4c+3u+v .
 \tag{2.2}
\]

Conversely, any \(E\) in class \(\gamma\), and any coprime \(M,N\) in class \(-\gamma\) with degrees \(u>v\), satisfy \([E]+[M]=[E]+[N]=0\) in \(\mathrm{Pic}^0\), hence determine a principal divisor \(D_m=E+M\) and \(D_n=E+N\) and therefore a unique pair \((m,n)\) up to independent units in \(\mathbb F_q^\times\). This is a bijection.

Define, for \(k\in\mathrm{Cl}\),

\[
 P_k(x):=\sum_{u>v\ge0}R_{u,v}(k)x^{3u+v},\qquad R_{u,v}(k):=\#\{(M,N):\ M,N\ {\rm coprime\ effective},\ \deg M=u,\deg N=v,\ [M]=[N]=k\},
 \tag{2.3}
\]

and

\[
 Q_k(x):=\sum_{u>v\ge0}A_u(k)A_v(k)x^{3u+v}.
 \tag{2.4}
\]

Decomposing an arbitrary pair \((M,N)\) of same-class effective divisors by its common divisor \(G\) of class \(l\) and degree \(d\), and using (2.2), gives the group convolution

\[
 Q_k(x)=\sum_{l\in\mathrm{Cl}}\zeta_l(x^4)\,P_{k-l}(x) \quad\Longleftrightarrow\quad \widehat Q(\chi;x)=L_A(x^4,\chi)\,\widehat P(\chi;x),
 \tag{2.5}
\]

where \(\widehat P(\chi)=\sum_k\chi(k)P_k\), \(\widehat Q(\chi)=\sum_k\chi(k)Q_k\). Explicitly \(\widehat Q(\chi;x)=\sum_{u>v}c_{u,v}(\chi)x^{3u+v}\) with \(c_{u,v}(\chi)=\sum_k\chi(k)A_u(k)A_v(k)\). Fourier inversion yields (0.1) for the actual strict primitive series \(P_0\). Note \(P_0\) counts pairs with \((m,n)=A\), i.e. gcd ideal \(1\), equivalently \(E=0\); all other \(P_k\) are intermediate class-twisted residuals that only become actual pairs after multiplication by a gcd ideal of class \(-k\).

**What replaces \(Z_{\rm prim}=Z_{\rm all}/\zeta_A(4s)\).** The actual all-pair series for functions of unequal degree is \(Q_0(x)=\sum_{u>v}A_u(0)A_v(0)x^{3u+v}\) (class \(0\) only), not \(\sum_kQ_k\). The naive scalar quotient

\[
 Q_0(x)/\zeta_A(x^4)
 \tag{2.6}
\]

is not even nonnegative in general (e.g. negative coefficient at height \(13\) in §3), and it ignores both class projection and the nontrivial \(L_A(\chi)\) denominators. Likewise the alternative total-ideal quotient \(\widehat Q(1)/\zeta_A(x^4)=\sum_kP_k\) is the average over residual classes, not \(P_0\). The correct replacement is the full character sum (0.1); for \(\chi=1\) its term is \(\widehat Q(1)/\zeta_A(x^4)=\sum_kP_k\), and the \(\chi\ne1\) terms subtract the residual classes and inject the poles of \(L_A(x^4,\chi)\).

**Comparison with the number-field formula \(P_K=(w/(h\zeta(2s)))\sum_\chi L_K(s,\chi)\).** In an imaginary quadratic \(K\) with \(h>1\), principal primitive ideals are selected from all primitive ideals by \((1/h)\sum_\chi\chi(I)\); the all-primitive scalar is \(\zeta_K(s)/\zeta(2s)\), so each twisted primitive series is \(L_K(s,\chi)/\zeta(2s)\) and the characters multiply the numerator. Here the scaling object is an arbitrary integral ideal \(E\) of \(A\), not a fixed rational prime ideal \((p)\); convolution over \(\mathrm{Cl}\) therefore replaces \(\zeta_A\) by \(\zeta_k\) and, in Fourier space, by \(L_A(x^4,\chi)\) itself. A number-ring analogue would have the same formal partial-zeta convolution, but the additive degree \(4c+3u+v\) and absence of archimedean/norm-difference issues are special to the function-field pole degree.

**Ray class/congruence variant.** If one adds local conditions (a modulus \(\mathfrak m\), e.g. \(m\equiv n\equiv1\pmod{\mathfrak m}\), or excluding primes of a finite set \(S\)), replace \(\mathrm{Cl}\) by the ray class group \(\mathrm{Cl}_{\mathfrak m}\), the partial zetas by ray partial zetas, and \(L_A(s,\chi)\) by ray class characters with local Euler factors; the same proof gives \(P_{0}^{\mathfrak m}=|\mathrm{Cl}_{\mathfrak m}|^{-1}\sum_\chi \widehat Q_{\mathfrak m}(\chi)/L_{A,\mathfrak m}(x^4,\chi)\). This is the natural framework for congruence-restricted Pythagorean seeds.

**Two notions of primitive.** Strict ideal-primitivity is \((m,n)=A\) (\(E=0\), series \(P_0\)). "No common nonconstant element \(f\in A\)" is weaker: a pair may have a nonprincipal gcd ideal \(E\) of positive degree that contains no principal effective sub-divisor, e.g. a single nonprincipal degree-one place on an elliptic curve. Counting that weaker notion requires Möbius inversion over principal divisors and is not equal to \(P_0\); we use strict ideal-primitivity throughout, and note that in a PID the two agree.

## 3. Genus 1: closed character formula and explicit curves

For an elliptic curve \(E/\mathbb F_q\) with rational \(\infty\), \(\mathrm{Cl}=E(\mathbb F_q)\) has order \(h=\#E(\mathbb F_q)\). Riemann–Roch gives, for every class \(k\),

\[
 A_0(k)=\delta_{k0},\qquad A_1(k)=\mathbf 1_{k\ne0},\qquad A_n(k)=q^{n-1}\quad(n\ge2),
 \tag{3.1}
\]

with total \(a_1=h-1\), \(a_n=hq^{n-1}\) (\(n\ge2\)). Hence for every nontrivial \(\chi\), \(L_A(x,\chi)=1-x\) (all \(b_n=0\) for \(n\ge2\) after \(b_0=1,b_1=-1\)), and

\[
 \widehat Q(\chi;x)=q\,x^6(1-x)/(1-qx^3),\qquad \widehat P(\chi;x)=\frac{q\,x^6(1-x)}{(1-x^4)(1-qx^3)} \quad(\chi\ne1),
 \tag{3.2}
\]

independent of \(\chi\) and of the group structure. Thus

\[
 P_0(x)=\frac1h\left[\widehat P(1;x)+(h-1)\frac{qx^6(1-x)}{(1-x^4)(1-qx^3)}\right],
 \qquad \widehat P(1;x)=\frac{\widehat Q(1;x)}{\zeta_A(x^4)}.
 \tag{3.3}
\]

Consequences: genus-1 pair counts see only \(q\) and \(h=|\mathrm{Cl}|\), never whether the group is \(C_4\) or \(C_2\times C_2\); the primitive and all-pair series are rational with poles at \(|x|=q^{-1/3},q^{-1/4},q^{-1/2}\) and no extra class-character poles beyond the universal factor \(1-x^4=(L_A(x^4,\chi))\).

**No elliptic curve over \(\mathbb F_3\) has \(\#E=3\) or \(5\).** Direct enumeration of the six smooth short Weierstrass curves over \(\mathbb F_3\) gives \(\#E(\mathbb F_3)\in\{1,4,7\}\). The PID curve \(y^2=x^3+2x+2\) has \(\#E=1\); the first \(h>1\) example is \(E:y^2=x^3+x\), \(\#E=4\), with group \(C_4\) (e.g. \((2,1)\) has order \(4\)). Over \(\mathbb F_5\), \(\#E\in\{2,3,4,5,6,7,8,9,10\}\).

**Direct \(\mathbb F_3\) check (\(E:y^2=x^3+x\), \(h=4\), \(C_4\)).** Riemann–Roch bases \(\{x^i:2i\le n\}\cup\{x^jy:2j+3\le n\}\) give raw exact-degree element counts \(2,0,6,18,54\) for \(n=0,\dots,4\) (\(=2A_n(0)\)). Enumerating all pairs through height \(14\) and checking common zeros at every affine point over \(\mathbb F_3,\mathbb F_9\) (for \(b\le2\)) gives exact agreement with (3.1)–(3.3):

\[ \begin{array}{c|rrrrr} h&6&9&11&12&14\\ \hline Q_0\ (\text{all function pairs})&3&9&27&27&81\\ P_0\ (\text{direct primitive})&3&9&18&27&54\\ P_0\ (\text{character formula})&3&9&18&27&54\\ Q_0/\zeta_A(x^4)\ (\text{naive})&3&9&27&27&72 \end{array} \tag{3.4} \]

and \(Q_0/\zeta_A(x^4)\) has coefficient \(-27\) at \(h=13\) (while \(Q_0\) and \(P_0\) both vanish there). At \(h=11\) the discrepancy \(27-18=9\) is the first primitive deficit; at \(h=14\) it is \(81-54=27\). Also \(\widehat P(1)=\sum_kP_k\) has coefficients \(3,9,81,27,234\) at \(h=6,9,11,12,14\), so both scalar quotients fail \(P_0\).

**\(\mathbb F_5\) examples.** Analytic evaluation of (3.3) gives

\[ \begin{array}{c|c|rrrrrrr} E/\mathbb F_5 & h,\mathrm{Cl} & h{=}6&9&11&12&13&14&16\\ \hline y^2=x^3+4x+2 & 3,\ C_3 &5&25&115&125&0&560&0\\ y^2=x^3+3x+2 & 5,\ C_5 &5&25&105&125&0&520&0\\ \#E=4 & 4,\ C_4\ \text{or}\ C_2^2 &5&25&110&125&0&540&0 \end{array} \tag{3.5} \]

Here the \(h=4\) row is identical for both group structures, illustrating the genus-1 blindness. Direct enumeration for the \(h=3\) curve at height \(6\) gives \(5\), matching (3.5). These tables also display the alternating corrections: at \(h=11\) the deficit relative to \(Q_0\) decreases/increases with \(h\) through \((h-1)\) in (3.3).

## 4. Genus 2 with \(\mathrm{Cl}=C_2\times C_2\): distinct nontrivial \(L\)-polynomials

Take \(C:y^2=x^5+x^4+2x^3+2x\) over \(\mathbb F_3\), with \(\infty\) the point at infinity. Point counts are \(N_1=3\), \(N_2=5\), giving

\[
 P_C(T)=1-T-2T^2-3T^3+9T^4,\qquad h=P_C(1)=4.
 \tag{4.1}
\]

The affine rational points are \((0,0)\) and \((1,0)\), both Weierstrass points; their classes in \(\mathrm{Pic}^0\cong\mathrm{Cl}\) are nonzero 2-torsion (since \(\mathrm{div}(x)=2(0,0)-2\infty\) and \(\mathrm{div}(x-1)=2(1,0)-2\infty\)), and they are distinct, so \(\mathrm{Cl}=C_2\times C_2\). Label classes \(0,1=(0,0)-\infty,2=(1,0)-\infty,3=1+2\). Riemann–Roch plus the rational points gives

\[ \begin{array}{c|rrrrrrrrr} n&0&1&2&3&4&5&6&7&8\\ \hline A_n(0)&1&0&3&0&9&27&81&243&729\\ A_n(1)=A_n(2)&0&1&0&3&9&27&81&243&729\\ A_n(3)&0&0&1&3&9&27&81&243&729 \end{array} \tag{4.2} \]

with \(A_n(k)=3^{n-2}\) for all \(k\) and \(n\ge4\); sums reproduce \([x^n]P_C/(1-3x)=1,2,4,9,36,108,324,972,2916\). The four characters \((1,1,1,1)\), \((1,1,-1,-1)\), \((1,-1,1,-1)\), \((1,-1,-1,1)\) on classes \((0,1,2,3)\) give

\[ \begin{array}{c|c|c} \chi & L_A(x,\chi) & L_C(x,\chi)=L_A/(1-x)\\ \hline 1 & \zeta_A(x)=P_C(x)/(1-3x) & -\\ (1,1,-1,-1),\ (1,-1,1,-1) & 1+2x^2-3x^3 & 1+x+3x^2\\ (1,-1,-1,1)&1-2x+4x^2-3x^3&1-x+3x^2 \end{array} \tag{4.3} \]

The Frobenius eigenvalues (reciprocal roots of \(L_C(x,\chi)\)) are

\[
 \beta=\frac{-1\pm i\sqrt{11}}2\quad(\text{multiplicity }2),\qquad \beta=\frac{1\pm i\sqrt{11}}2\quad(\text{multiplicity }1),
 \tag{4.4}
\]

all with \(|\beta|=\sqrt3=q^{1/2}\). Thus unlike genus 1, the class-group characters give genuinely different weight-one Frobenius spectra.

**Direct ring check.** Using the genus-2 basis \(\{x^i:2i\le n\}\cup\{x^jy:2j+5\le n\}\) and checking common zeros at all affine points over \(\mathbb F_3,\mathbb F_9\) (degrees \(b\le2\)), raw counts \(2,0,6,0,18\) give

\[
 Q_0:\ \{6:3,12:9,14:27\},\qquad P_0:\ \{6:3,12:9,14:18\},
 \tag{4.5}
\]

matching (0.1); the naive \(Q_0/\zeta_A(x^4)\) has coefficients \(\{6:3,10:-6,12:9,14:27,18:24,19:189\}\), negative at \(h=10\). The character formula also predicts the full primitive series \(P_0(x)=3x^6+9x^{12}+18x^{14}+27x^{15}+63x^{17}+81x^{18}+\cdots\).

**\(L\)-reconstruction from twisted counts.** Computing \(\widehat Q,\widehat P\) from (4.2) and (2.4)–(2.5) verifies \(\widehat Q(\chi;x)=L_A(x^4,\chi)\widehat P(\chi;x)\) through \(x^{40}\) for all four characters. Forming the ratio and extracting leading terms recovers \(L_A(x,\chi)=[1,0,2,-3]\) for \(\chi=(1,1,-1,-1),(1,-1,1,-1)\) and \(L_A=[1,-2,4,-3]\) for \((1,-1,-1,1)\), exactly (4.3).

**Pole structure of \(P_0\).** Exact rational summation of (0.1) (sympy) gives denominator

\[
 (x+1)(x^2+1)(3x^2-1)(3x^2+1)(3x^3-1) (3x^8-x^4+1)(3x^8+x^4+1)(9x^{16}-3x^{12}-2x^8-x^4+1)
 \tag{4.6}
\]

(numerator and denominator both degree \(42\)). Apart from the universal \((1-3x^3)\) and \((1-9x^4)=(1-3x^2)(1+3x^2)\) from the geometric tails (and the unavoidable \(x\mapsto\) sign normalisations), the denominator contains \(P_C(x^4)=1-x^4-2x^8-3x^{12}+9x^{16}\) and the two distinct factors \(1+x^4+3x^8\), \(1-x^4+3x^8\) coming from \(L_C(x^4,\chi)\) (the common \(1-x^4\) factor cancels one copy of \(1-x\), leaving \((x+1)(x^2+1)\)). Every factor on \(|x|=3^{-1/8}\) is a scaled Frobenius eigenvalue \(\beta^{-1/4}\); the untwisted series \(P_0\) therefore already decomposes into the full union of \(C\)-Frobenius and class-character Frobenius poles.

## 5. Inverse question: precise statement and evidence

**Theorem A (twisted inverse, elementary from (2.5)).** Fix \(C,\infty,A,\mathrm{Cl}\) and suppose the class-indexed all-pair series \(Q_k(x)\), equivalently the partial zeta coefficients \(A_n(k)\) and \(\zeta_k\), are known. If for every \(\chi\in\widehat{\mathrm{Cl}}\) the twisted primitive series \(\widehat P(\chi;x)\) is known, then

\[
 L_A(x,\chi)=\frac{\widehat Q(\chi;x)}{\widehat P(\chi;x)}\Big|_{x^4\mapsto x}
 \tag{5.1}
\]

is determined, hence \(L_C(x,\chi)=L_A(x,\chi)/(1-x)\), its Frobenius eigenvalues, the trivial \(P_C(x)\) from \(L_A(x,1)=\zeta_A(x)\), and by DFT the individual partial zetas \(\zeta_k\) and pair distributions \(R_{u,v}(k)\). Conversely, \(L_A(\chi)\) together with \(\widehat Q(\chi)\) determines \(\widehat P(\chi)\), and hence \(P_0\) by (0.1). In positive genus the quotient is a Laurent series at \(0\) (both sides start at the lowest height with equal order, because multiplication by \(L_A(x^4,\chi)\) has constant term \(1\)); extracting coefficients at \(x^0,x^4,x^8,\dots\) recovers the polynomial \(L_A(x,\chi)\). This is verified explicitly in (4.3) for the genus-2 example.

**Proposition B (genus-1 degeneracy).** For genus 1 with \(h>1\), \(L_A(x,\chi)=1-x\) for every nontrivial \(\chi\), so (5.1) recovers no information about \(\chi\) beyond nontriviality. All \(P_k\) for \(k\ne0\) are equal, and \(P_0\) depends only on \((q,h)\), not on \(\mathrm{Cl}\cong C_4\) versus \(C_2\times C_2\). The untwisted data cannot distinguish the two groups of order 4.

**Conjecture C (untwisted class-character inverse).** For genus \(g\ge2\) and a generic curve (no accidental cancellation among character \(L\)-factors), the single untwisted primitive series \(P_0(x)\) determines the multiset of nontrivial class-group \(L\)-polynomials \(\{L_A(x,\chi)\}_{\chi\ne1}\), and hence the Frobenius eigenvalues of the nontrivial class characters, even without knowing the class labels. *Evidence.* In (4.6), \(P_0\)'s pole denominator on \(|x|=q^{-1/8}\) visibly contains \(P_C(x^4)\) and the distinct \(L_C(x^4,\chi)\) factors; a finite prefix of \(P_0\) through height \(H_0\) plus Padé/Berlekamp–Massey reconstructs a denominator whose \(x^4\)-factors separate the Frobenius data. *Caveats.* Coincident \(L\)-polynomials occur (here multiplicity 2), and two different characters with the same \(L\) merge into a single denominator factor with multiplicity one in the sum, while their **sum** is what appears; recovering the number of characters with a given \(L\), or the group law of \(\mathrm{Cl}\), needs the class-indexed/twisted counts or the partial zetas. A finite prefix bound is an open quantitative question; cancellation with the numerator of \(P_0\) can hide a factor, analogous to round 15's PID caveat. We state C as a structural conjecture supported by (4.3)–(4.6), not as a general finite-bound theorem.

*Status.* Theorem A and Proposition B are proved here; C is supported by exact genus-2 rational algebra and direct enumeration, with the multiplicity/group-structure ambiguity explicitly identified.

## 6. Factoring/crypto/class-group implications (theoretical, no attacks)

Everything here is a descriptive identity or an oracle relation, not an algorithm for factoring or discrete logarithms. Knowing complete class-indexed pair data \(P_k\) or \(\widehat P(\chi)\) would recover class-group character \(L\)-functions and Frobenius eigenvalues via (5.1); conversely, if one could compute those twisted counts efficiently from a curve, one would obtain the class group characters and their \(L\)-functions. But the data are indexed by all \(\chi\in\widehat{\mathrm{Cl}}\), where \(h=|\mathrm{Cl}|\approx q^g\) can be exponential in the genus, and evaluating \(A_n(k)\) or enumerating functions of growing pole degree is itself an exponential counting problem in the height/degree. The untwisted series \(P_0\) only exposes a union of scaled Frobenius poles, not a faster class-group or discrete-log algorithm. The residue analogue in number fields (round 2/13) is independent of \(h\); here the class-group information sits in the denominator/character twists and finite coefficients, and the identities require the class group as input rather than producing it efficiently. They give no attack on any cryptosystem; they say that primitive Pythagorean area counts are a faithful (twisted) encoding of class-group \(L\)-data when the class group is supplied or oracularly accessible.

## 7. Novelty and literature check

Searches in Dec 2026 found no prior reference for the Pythagorean area-height inverse theorem over function fields with nontrivial class group, or for the formula (0.1) with class-group \(L\)-functions in the denominator. The ingredients are classical: partial zeta functions and class-group character decomposition \(L_A(s,\chi)=\sum_k\chi(k)\zeta_k(s)\) (standard in class field theory, e.g. Milne's notes and Skeldlaya's CFT notes), function-field height zeta and Schanuel/DiPippo/Wan results (round 14–15 references), and the ideal class group as obstruction to unique factorization. The number-field \(P_K\) character formula and class-group ladder were developed in earlier rounds. The new contributions are: (i) the exact class-convolution identity (2.5) and character formula (0.1) for Pythagorean area heights on affine curves with \(h>1\); (ii) explicit verification of the failure of the naive PID quotient and recovery of primitive counts for elliptic \(h=4\) over \(\mathbb F_3\)/\(\mathbb F_5\) and a genus-2 \(C_2\times C_2\) curve; (iii) the observation that nontrivial class-group \(L\)-functions appear as extra scaled Frobenius poles of the untwisted primitive series, with the genus-1 blindness proposition and the genus-2 inverse reconstruction. These are elementary/structural results packaging standard class-field-theoretic objects, not a new analytic method.

## 8. Limitations

The strict gcd condition used for \(P_0\) is ideal-coprimality; the weaker "no common nonconstant element" primitive notion is not computed here. All direct enumerations are small (\(q=3,5\), heights \(\le14\)–\(15\)); character formulas are algebraic and verified as series through \(x^{40}\), but no general finite-prefix reconstruction bound is proved for genus \(\ge2\). Conjecture C ignores multiplicity and cancellation subtleties described above. Ray-class/congruence versions are stated formally from the same proof, not implemented. The factoring/crypto discussion is negative/defensive only.
