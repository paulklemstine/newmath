# Pythagorean area heights with class groups: general convolution, ray classes, and number-field comparison

**Round 17 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round17_classgroup.py`; output: `../experiments/output_round17_classgroup.txt`. All files under `~/newmath`; `~/lean` untouched.

## 0. Verdict

Let \(C/\mathbb F_q\) be smooth projective of genus \(g\), let \(\infty\in C(\mathbb F_q)\), \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\), and \(\mathrm{Cl}=\mathrm{Cl}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)\), \(h=|\mathrm{Cl}|\). For each class \(k\in\mathrm{Cl}\), let \(A_n(k)\) count effective divisors \(D\) away from \(\infty\) of degree \(n\) with \([D-n\infty]=k\), and put \(\zeta_k(x)=\sum_nA_n(k)x^n\). Define the same-class pair series
\[
 Q_k(x)=\sum_{u>v\ge0}A_u(k)A_v(k)x^{3u+v},\qquad
 P_k(x)=\sum_{u>v\ge0}R_{u,v}(k)x^{3u+v},
\]
where \(R_{u,v}(k)\) counts coprime effective pairs \(M,N\) of degrees \(u>v\) with \([M-u\infty]=[N-v\infty]=k\). Then the exact general identity is
\[
 \boxed{\ Q_k(x)=\sum_{l\in\mathrm{Cl}}\zeta_l(x^4)\,P_{k-l}(x),\qquad
 \widehat Q(\chi;x)=L_A(x^4,\chi)\,\widehat P(\chi;x)\ }
 \tag{0.1}
\]
with \(\sum_l\zeta_l=\zeta_A\) and \(L_A(x,\chi)=\sum_l\chi(l)\zeta_l(x)\). Fourier inversion gives, for every \(j\),
\[
 P_j(x)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}\overline{\chi(j)}
        \frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)},\qquad
 P_0(x)=\frac1h\sum_{\chi}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
 \tag{0.2}
\]
Here \(P_0\) is the actual strict ideal-primitive function-pair series; \(P_k\) for \(k\ne0\) are virtual residual class series. The same statement with \(\mathrm{Cl}\), \(\zeta_l\), \(P_k\), \(Q_k\) replaced by the ray class group \(\mathrm{Cl}_{\mathfrak m}\) modulo a modulus \(\mathfrak m\) gives the congruence/ray-class version, with ray class \(L\)-functions in the denominator. In number fields the exact analogue is a norm-weighted ideal-pair convolution; classical \(P_K=(w_K/(h_K\zeta(2s)))\sum_\chi L_K(s,\chi)\) has \(L\) in the numerator because the scaling object is a rational integer, whereas here it is an arbitrary class-dependent ideal whose Fourier transform is \(L_A(x^4,\chi)\).

## 1. Setup, uniqueness, and the general theorem

Let \(x=q^{-s}\). For an effective divisor \(D\) away from \(\infty\), let \([D]=[D-\deg(D)\infty]\in\mathrm{Cl}\). Then \(\zeta_k(x)=\sum_{[D]=k}x^{\deg D}\) and \(\zeta_A(x)=\sum_k\zeta_k(x)=P_C(x)/(1-qx)\), where \(P_C(T)=\prod_{i=1}^{2g}(1-\alpha_iT)=L_C(T,1)\) is the curve numerator. For \(\chi\in\widehat{\mathrm{Cl}}\), \(L_A(x,\chi)=\sum_{n\ge0}b_n(\chi)x^n\) with \(b_n(\chi)=\sum_k\chi(k)A_n(k)\). For \(\chi=1\), \(L_A(x,1)=\zeta_A(x)\). For \(\chi\ne1\), \(L_A(x,\chi)\) is a polynomial of degree \(\le2g-1\) divisible by \(1-x\); write \(L_A=(1-x)L_C(x,\chi)\), where \(L_C(x,\chi)\) is the Artin class-group \(L\)-polynomial of degree \(\le2g-2\). For every nontrivial \(\chi\), the reciprocal roots \(\beta\) of \(L_C(x,\chi)\) satisfy \(|\beta|=\sqrt q\) by the Weil/Artin bounds.

**Divisor-gcd decomposition (existence and uniqueness).** For \(m,n\in A\setminus\{0\}\) with \(a=\deg m>\deg n=b\), write the away principal divisors \((m)_\infty=D_m\), \((n)_\infty=D_n\), so \([D_m]=[D_n]=0\) in \(\mathrm{Cl}\). Let \(E=D_m\wedge D_n\) be their effective gcd divisor, \(c=\deg E\), \(M=D_m-E\), \(N=D_n-E\); then \(M,N\) are coprime effective divisors of degrees \(u=a-c>v=b-c\ge0\), and if \(l=[E-c\infty]\), both \([M-u\infty]\) and \([N-v\infty]\) equal \(k=-l\). Conversely, given any effective \(E\) of class \(l\), and any coprime effective \(M,N\) of class \(k=-l\) with \(\deg M=u>\deg N=v\), the divisors \(E+M\) and \(E+N\) lie in class \(0\), hence are principal: there are \(m,n\in A\), unique up to independent units \(F_q^\times\), with these away divisors. This is a bijection at the divisor level; it is the precise "primitive class decomposition". The index \(k\) is forced to equal \(-[E]\), which is why only \(P_0\) occurs for actual functions and all \(P_k\) occur as residual classes.

**Height.** At the unique point \(\infty\), \(\operatorname{ord}_\infty(m^2)=2a>2b=\operatorname{ord}_\infty(n^2)\), so no leading cancellation occurs at infinity:
\[
 H(m,n)=\deg(mn(m^2-n^2))=a+b+2a=3a+b.
\]
Under the decomposition \(a=c+u\), \(b=c+v\),
\[
 3a+b=4c+3u+v.
\tag{1.1}
\]
Thus scaling the gcd divisor by an arbitrary effective ideal of degree \(c\) shifts the height by \(4c\). Summing over all \(E\) in class \(l\), using (1.1), gives
\[
 Q_k(x)=\sum_{l}\Big(\sum_{c,\ E\in l}x^{4c}\Big)
       \Big(\sum_{u>v}R_{u,v}(k-l)x^{3u+v}\Big)
       =\sum_l\zeta_l(x^4)P_{k-l}(x),
\]
which is the first identity in (0.1). Summing over \(k\) gives \((\sum_kQ_k)=\zeta_A(x^4)\sum_jP_j\), while the correct coefficient of the character transform is
\(\sum_k\chi(k)Q_k=(\sum_l\chi(l)\zeta_l(x^4))(\sum_j\chi(j)P_j)=L_A(x^4,\chi)\widehat P(\chi;x)\).
Since the characters are orthonormal on \(\mathrm{Cl}\), inversion gives (0.2). ∎

**Multiple points at infinity and degree choices.** Let \(S\subset C(\mathbb F_q)\) be a nonempty finite set of rational points and \(A=\Gamma(C\setminus S,\mathcal O)\). Choose \(P_0\in S\) as base point; then \(\mathrm{Cl}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)\) still holds, and \(\zeta_A=\zeta_C\prod_{P\in S}(1-x)=P_C(x)(1-x)^{|S|-1}/(1-qx)\). However, two genuine issues arise. First, for \(|S|\ge2\), the unit group \(A^\times\) has positive rank (there are nonconstant functions with divisor supported in \(S\)), so counting elements modulo independent units is not the same as counting divisor classes; only common scaling preserves the away divisor and the height. Second, with total degree \(\deg f=\sum_{P\in S}-\operatorname{ord}_P(f)\), the degree of \(m^2-n^2\) can drop below \(2a\) at points \(P\in S\) where \(\operatorname{ord}_P(m)=\operatorname{ord}_P(n)\) and the leading terms cancel. Then the actual area height satisfies \(H(m,n)\le3a+b\) and is not \(4c+3u+v\); convolution fails for the actual area height unless one requires no cancellation at \(S\). If instead one defines the **formal degree height** \(H_{\rm form}(D_m,D_n)=3\deg D_m+\deg D_n\) for \(\deg D_m>\deg D_n\), then the same proof gives (0.1) verbatim for any nonempty rational \(S\), because \(H_{\rm form}\) depends only on divisor degrees and is additive. More generally any additive height \(H_0+h\deg E\) with common scaling yields a convolution with \(\zeta_l(x^h)\). Thus the clean geometric area theorem is the one-point case \(S=\{\infty\}\); multi-point statements need either formal degree height or an extra no-cancellation condition.

## 2. Character inversion and exactly what data recovers what

**(A) Class-indexed partial zetas as complete input.** Suppose \(A_n(k)\) for all \(k\in\mathrm{Cl}\) and \(n\) is known. Then all \(\zeta_k\), all \(L_A(x,\chi)\) by DFT, and \(P_C(x)=(1-qx)L_A(x,1)\) are determined. Moreover \(Q_k\) is computed from \(A_n(k)\), and convolution inversion (or (0.2)) computes every \(P_j\), in particular the primitive count series \(P_0\), without enumerating primitive pairs. This is the main algorithmic content of (0.1): class-indexed all-divisor data determines primitive pair data.

**(B) Twisted inverse.** Suppose the class-indexed all-pair series \(Q_k\) (equivalently \(A_n(k)\)) and the twisted primitive series \(\widehat P(\chi;x)\) are known for every \(\chi\). Then
\[
 L_A(x,\chi)=\frac{\widehat Q(\chi;x)}{\widehat P(\chi;x)}\Big|_{x^4\mapsto x}
 \tag{2.1}
\]
is determined as a Laurent series (both numerator and denominator are formal Laurent series; \(L_A(0,\chi)=1\)), hence so is its polynomial part and all its reciprocal roots \(\beta\) (the Frobenius eigenvalues of the class-group character). For \(\chi=1\), \(L_A(x,1)=\zeta_A(x)\) and \(P_C(x)=(1-qx)\zeta_A(x)\). Conversely \(L_A(x,\chi)\) together with \(\widehat Q(\chi;x)\) determines \(\widehat P(\chi;x)\), and by DFT all \(P_k\) and \(P_0\). Equation (2.1) is not merely formal: in the C3 genus-2 example below it recovers \([1,2,-3,0]\) from the ratio at heights \(6+4n\), and in the ray examples it recovers nontrivial degree-1/2 Dirichlet \(L\)-polynomials.

**(C) What untwisted data can and cannot recover.** Knowing only the actual function-pair series \(Q_0\) is not enough: \(Q_0(x)=\sum_l\zeta_l(x^4)P_{-l}(x)\) sums over all gcd classes with class-dependent weights, and the naive scalar quotient \(Q_0/\zeta_A(x^4)\) is not even a count (it can have negative coefficients; see Round 16). Knowing only the single primitive series \(P_0(x)\) loses the class labels and the multiplicity of coincident character \(L\)-factors. For \(g\ge2\), the pole denominator of \(P_0\) on \(|x|=q^{-1/8}\) generically visibly contains \(P_C(x^4)\) and the factors \(L_C(x^4,\chi)\); this is the structural content of Conjecture C of Round 16 and is re-confirmed in our C3 example. It does not recover the group law or distinguish two characters with the same \(L\)-polynomial without class-indexed/twisted input.

**Data-recovery table.** In summary:
- \(\{A_n(k)\}_{k,n}\) \(\Rightarrow\) \(\zeta_k,\ L_A(x,\chi),\ P_C\); it also determines all \(Q_k\) and hence all \(P_j\) and \(P_0\) by (0.1)–(0.2).
- \(\{Q_k\}\) plus \(\{\widehat P(\chi)\}\) \(\Rightarrow\) every \(L_A(x,\chi)\) by (2.1), hence \(P_C\) from \(\chi=1\).
- \(\{\widehat Q(\chi)\}\) plus \(\{L_A(\chi)\}\) \(\Rightarrow\) all \(\widehat P(\chi)\) and \(P_0\); no direct primitive enumeration is needed.
- \(Q_0\) alone \(\not\Rightarrow\) \(P_0\) or \(L_A\); \(P_0\) alone \(\Rightarrow\) at most an unlabelled multiset of scaled Frobenius factors (generic \(g\ge2\)), and for \(g=1\) only \((q,h)\).
- In ray classes replace \(\mathrm{Cl}\) by \(\mathrm{Cl}_{\mathfrak m}\) and \(L_A\) by the ray \(L_{A,\mathfrak m}\); \(P_0^{\mathfrak m}\) is the \(m\equiv n\equiv1\pmod{\mathfrak m}\) primitive count.

**Genus 1 versus higher genus.** For \(g=1\), Riemann–Roch gives \(A_0(k)=\delta_{k0}\), \(A_1(k)=\mathbf1_{k\ne0}\), \(A_n(k)=q^{n-1}\) for all \(k\) and \(n\ge2\). Hence \(L_A(x,\chi)=1-x\) for every nontrivial \(\chi\), independent of the group structure. Consequently \(\widehat P(\chi;x)=q\,x^6(1-x)/((1-x^4)(1-qx^3))\) is the same for all \(\chi\ne1\); all \(P_k\) for \(k\ne0\) are equal, and \(P_0\) depends only on \((q,h)\). In particular the genus-1 primitive series cannot distinguish \(\mathrm{Cl}\cong C_4\) from \(C_2\times C_2\) of order \(4\). For \(g\ge2\), nontrivial characters have nontrivial \(L_C(x,\chi)\) of degree up to \(2g-2\) with distinct Frobenius spectra generically (the Round-16 \(C_2\times C_2\) curve has \(L_C=1+x+3x^2\) with multiplicity \(2\) and \(L_C=1-x+3x^2\) with multiplicity \(1\); our new \(C_3\) curve has \(1+x+3x^2\) with multiplicity \(2\)); twisted inverse (2.1) recovers each labelled \(L_A(x,\chi)\), and untwisted \(P_0\) sees the union of their scaled pole factors.

## 3. Ray class and congruence extensions

Let \(\mathfrak m\) be an effective divisor on \(C\) away from \(\infty\), and let \(\mathrm{Cl}_{\mathfrak m}\) be the ray class group of \(A\) modulo \(\mathfrak m\): fractional ideals away from \(\infty\) and coprime to \(\mathfrak m\), modulo principal ideals \((f)\) with \(f\equiv1\pmod{\mathfrak m}\). Let \(h_{\mathfrak m}=|\mathrm{Cl}_{\mathfrak m}|\). For \(k\in\mathrm{Cl}_{\mathfrak m}\), define
\[
 A_n(k;\mathfrak m)=\#\{D\ge0:\ \infty\notin\operatorname{supp}D,\ (D,\mathfrak m)=1,\ \deg D=n,\ [D-n\infty]=k\},
\]
\[
 \zeta_{k,\mathfrak m}(x)=\sum_n A_n(k;\mathfrak m)x^n,\qquad
 \zeta_{A,\mathfrak m}(x)=\sum_k\zeta_{k,\mathfrak m}(x)
 =\zeta_A(x)\prod_{P\mid\mathfrak m}(1-x^{\deg P}).
\]
Here the product is over distinct prime places dividing \(\mathfrak m\); the exponents of \(\mathfrak m\) affect the ray group, not the Euler factors removed by coprimality. Define \(Q_k^{\mathfrak m},P_k^{\mathfrak m}\) by the same formulas \(3u+v\), \(u>v\), with \(A_n(k;\mathfrak m)\) and with coprime effective pairs whose divisors are coprime to \(\mathfrak m\) and lie in the same ray class. Then the gcd decomposition stays inside ideals coprime to \(\mathfrak m\), and height shifts by \(4c\), giving
\[
 Q_k^{\mathfrak m}(x)=\sum_{l\in\mathrm{Cl}_{\mathfrak m}}
 \zeta_{l,\mathfrak m}(x^4)\,P_{k-l}^{\mathfrak m}(x),\qquad
 \widehat Q_{\mathfrak m}(\chi;x)=L_{A,\mathfrak m}(x^4,\chi)\widehat P_{\mathfrak m}(\chi;x),
 \tag{3.1}
\]
where \(L_{A,\mathfrak m}(x,\chi)=\sum_k\chi(k)\zeta_{k,\mathfrak m}(x)=\sum_{(D,\mathfrak m)=1}\chi(D)x^{\deg D}\). Inversion is
\[
 P_{0}^{\mathfrak m}(x)=\frac1{h_{\mathfrak m}}\sum_{\chi\in\widehat{\mathrm{Cl}_{\mathfrak m}}}
 \frac{\widehat Q_{\mathfrak m}(\chi;x)}{L_{A,\mathfrak m}(x^4,\chi)},\qquad
 L_{A,\mathfrak m}(x,\chi)=\frac{\widehat Q_{\mathfrak m}(\chi;x)}
 {\widehat P_{\mathfrak m}(\chi;x)}\Big|_{x^4\mapsto x}.
 \tag{3.2}
\]
What is \(P_0^{\mathfrak m}\)? With \(A^\times=F_q^\times\), a principal ideal \((f)\) lies in the ray principal class iff \(f\bmod\mathfrak m\) is a nonzero constant; scaling \(f\) gives a unique representative \(f\equiv1\pmod{\mathfrak m}\). Thus \(P_0^{\mathfrak m}\) counts strict primitive pairs \((m,n)\) of functions with \(m\equiv n\equiv1\pmod{\mathfrak m}\) (and \(Q_0^{\mathfrak m}\) counts all pairs of such functions, since their divisors are coprime to \(\mathfrak m\) and ray class \(0\)). For \(|S|\ge2\) the same unit/fundamental-domain caveats as in §1 apply.

**Relation to Dirichlet characters on \(C\).** Characters of \(\mathrm{Cl}_{\mathfrak m}\) are exactly finite-order Hecke characters \(\chi\) of the function field of \(C\) with conductor dividing \(\mathfrak m\), trivial on principal ideals generated by functions \(\equiv1\pmod{\mathfrak m}\). They are the function-field Dirichlet characters "on the curve" (the analogue of Dirichlet characters modulo an ideal of \(\mathbb Q\) or an order in a number field); when \(\mathfrak m\) is a rational point, the definition reduces to the usual ray class character, and in the genus-0 case \(C=\mathbb P^1\), \(A=\mathbb F_q[t]\), they are precisely the classical polynomial Dirichlet characters modulo a polynomial \(\mathfrak m\). For \(\chi=1\), \(L_{A,\mathfrak m}=\zeta_{A,\mathfrak m}\) is rational; for \(\chi\ne1\), \(L_{A,\mathfrak m}(x,\chi)\) is a polynomial (up to the unramified-at-\(\infty\) factor) of degree bounded by \(2g-2+\deg\mathfrak m\) for \(L_C(x,\chi)\), with reciprocal roots of weight \(1/2\) for primitive \(\chi\) by Weil/Artin. In genus \(0\) and degree \(d=\deg\mathfrak m\), a nontrivial primitive Dirichlet character has \(L_{A,\mathfrak m}(x,\chi)\) of degree \(\le d-1\); in our examples \(d=2\) gives \(L=1-x\), and \(d=3\) gives four distinct conjugate degree-2 \(L\)-polynomials (all divisible by \(1-x\)), recovered by (3.2).

**Proof status.** The convolution and inversion (3.1)–(3.2) are proved by the same divisor-gcd argument as Theorem 1. The only subtlety is that the height \(3a+b\) still holds because \(m^2\) has strictly larger pole order than \(n^2\) at \(\infty\) (\(a>b\)); coprimality to \(\mathfrak m\) is preserved by removing the gcd because both functions are coprime to \(\mathfrak m\). The description of \(P_0^{\mathfrak m}\) uses \(A^\times=F_q^\times\). The exact degree bound and Frobenius weight of ray \(L\)-functions are standard Artin/Weil facts; recovery of their coefficients from ratios is formal series algebra.

## 4. Number-field and imaginary-quadratic analogue

Let \(K\) be a number field and \(\mathcal O\) the maximal order (or a quadratic order with proper ideals; see caveats below). Let \(\mathrm{Cl}=\mathrm{Cl}(\mathcal O)\), \(h=|\mathrm{Cl}|\), \(w=|\mathcal O^\times|\), and \(\zeta_k(s)=\sum_{I\subset\mathcal O,\,[I]=k}N(I)^{-s}\). Define at the **ideal level**, for \(k\in\mathrm{Cl}\),
\[
 Q_k^{K}(s)=\sum_{\substack{M,N\ \text{integral proper ideals}\\ [M]=[N]=k}}
 N(M)^{-3s}N(N)^{-s},\qquad
 P_k^{K}(s)=\sum_{\substack{M,N\ \text{coprime}\\ [M]=[N]=k}}
 N(M)^{-3s}N(N)^{-s}.
 \tag{4.1}
\]
Every pair \(M,N\) has gcd ideal \(E\) in class \(l\); writing \(M=EM'\), \(N=EN'\) with \(M',N'\) coprime of class \(k-l\), and using \(N(M)=N(E)N(M')\), gives
\[
 Q_k^{K}(s)=\sum_l\zeta_l(4s)P_{k-l}^{K}(s),\qquad
 \widehat Q^{K}(\chi;s)=L_K(4s,\chi)\widehat P^{K}(\chi;s),
 \tag{4.2}
\]
where \(L_K(s,\chi)=\sum_I\chi(I)N(I)^{-s}\) is the Hecke \(L\)-function of the class-group character \(\chi\). Thus
\[
 P_0^{K}(s)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}}}
 \frac{\widehat Q^{K}(\chi;s)}{L_K(4s,\chi)},\qquad
 L_K(s,\chi)=\frac{\widehat Q^{K}(\chi;s)}{\widehat P^{K}(\chi;s)}\Big|_{4s\mapsto s}.
 \tag{4.3}
\]
Equations (4.1)–(4.3) are an exact formal theorem for ideals, with \(L_K\) in the **denominator**, exactly like the function-field formula (0.1). For an imaginary quadratic \(K\) with finite unit group one can pass from ideals to elements modulo units on the principal class: every principal ideal has \(w\) generators, and if one counts pairs of elements \(m,n\in\mathcal O\) modulo independent units with the norm-height \(N((m))^{-3s}N((n))^{-s}\), then the \(k=0\) component of (4.2) is \(Q_0^{K}(s)=\sum_l\zeta_l(4s)P_{-l}^{K}(s)\); the primitive principal component is \(P_0^{K}(s)\).

**Comparison with classical \(P_K\).** For a primitive element \(z\in\mathcal O_K\) (not divisible by any rational integer \(>1\)), the classical identity is
\[
 P_K(s)=\sum_{\substack{z\in\mathcal O_K\setminus\{0\}\\ z\ \text{primitive}}}
 N(z)^{-s}=\frac{w_K}{h_K\zeta(2s)}
 \sum_{\chi\in\widehat{\mathrm{Cl}(K)}}L_K(s,\chi)
 \qquad(\operatorname{Re}s>1).
 \tag{4.4}
\]
The derivation explains the contrast. Selecting principal ideals uses the orthogonality indicator \(\mathbf1_{\text{principal}}(I)=h^{-1}\sum_\chi\chi(I)\), so the untwisted primitive ideal series is \(h^{-1}\sum_\chi L_K^{\rm prim}(s,\chi)\). The primitivity condition "not divisible by a rational integer \(p\)" excludes \(p\mathcal O\) for every rational prime \(p\); at each \(p\) the local factor of the primitive twisted series equals that of \(L_K(s,\chi)\) times \((1-p^{-2s})\), independently of \(\chi\) and of the class, because scaling \(z\mapsto pz\) multiplies every norm by \(p^2\). Hence \(L_K^{\rm prim}(s,\chi)=L_K(s,\chi)/\zeta(2s)\), and multiplying by \(w_K\) (generators) and \(h^{-1}\) gives (4.4) with \(L\) in the **numerator**. In the Pythagorean pair problem the gcd is not a fixed rational integer but an arbitrary integral ideal \(E\), whose class varies; summing over its class gives \(\zeta_l(4s)\), whose Fourier transform is \(L_K(4s,\chi)\) and moves to the denominator in (4.3). This is the structural difference between single-element primitivity and pair/gcd primitivity.

**What number-field Pythagorean-like counts could recover.** The ideal-level norm-height pairs in (4.1) are a valid number-field analogue of the function-field pair counts: knowing the class-indexed \(Q_k^K\) and the twisted primitive \(P^K(\chi)\) recovers all Hecke class-group \(L\)-functions \(L_K(s,\chi)\) and their zeros/poles via (4.3), hence the class-group characters, conductor-1 Hecke \(L\)-values, and (with order/ray data) class number information. Knowing only the untwisted principal pair series \(Q_0^K\) again loses class labels; knowing only \(P_0^K\) sees a symmetric combination of \(L_K(4s,\chi)\), so it determines the multiset of Hecke \(L\)-functions only under non-cancellation/genericity assumptions, not the group structure or character labelling.

**Obstacles for literal Pythagorean area counts in number fields.** (i) **Units and fundamental domains.** Only imaginary quadratic fields/orders have finite units \(w\in\{2,4,6\}\); real quadratic and higher fields have infinite unit groups, so counting elements (rather than ideals) requires a fundamental domain in the unit lattice, and the height must be normalized there. (ii) **Archimedean height and norms.** The area \(mn(m^2-n^2)\) has archimedean size \(\prod_v|m n(m^2-n^2)|_v\), not a multiplicative function of ideal classes. The ideal identity is
\((m n(m^2-n^2))=E^4\,M\,N\,F\), where \(E=(m,n)\), \(M=(m)E^{-1}\), \(N=(n)E^{-1}\), and \(F=(m^2-n^2)E^{-2}\) is an integral ideal coprime to \(M,N\) of class \(2k\) (\(k=-[E]\)). Unlike the function-field case where \(\deg F=2u\) is forced by the unique point at infinity and \(\deg(m^2-n^2)=2a\), in number fields the norm and class of \(F\) depend on the relative unit and on archimedean cancellation; there is no ordering \(a>b\) guarding against cancellation. Thus the norm \(N(F)\) is not determined by \(N(M),N(N)\), and a literal area count does not reduce to a convolution in the single variable \(s\) unless one counts triples \((M,N,F)\) with compatibility conditions. (iii) **No degree grading.** There is no additive degree map on fractional ideals with \(\deg(EM)=\deg E+\deg M\) and a finite set below each bound; one must impose separate archimedean boxes (or use norm of the ideal), and the shape of the region enters the error term. (iv) **Nonmaximal orders.** For an order \(\mathcal O\) of conductor \(\mathfrak f\), only ideals coprime to \(\mathfrak f\) are invertible; the ring class group/ring class \(L\)-functions replace the class group, and the local Euler factors of the primitivity condition at primes dividing \(\mathfrak f\) require modification (the clean local factor computation for (4.4) is simplest for maximal orders and squarefree/conductor-compatible choices). We therefore state the ideal-pair convolution (4.2)–(4.3) as a theorem, and the passage to literal Euclidean Pythagorean area counts in number fields as an open/conditional programme with the above obstructions.

## 5. Computational validation and new examples

**New genus-2 cyclic \(C_3\) example over \(\mathbb F_3\).** Among the 162 smooth odd-degree genus-2 models over \(\mathbb F_3\), three have \(h=3\). We use
\[
 C:\ y^2=f(x)=x^5+2x^4+2x^3+x^2+2.
\]
It has \(N_1=1\), \(N_2=11\), so \(P_C(T)=1-3T+5T^2-9T^3+9T^4\) and \(h=P_C(1)=3\); since \(3\) is prime, \(\mathrm{Cl}=C_3\). There are no affine \(\mathbb F_3\)-points; the degree-2 primes split as \(3\) principal-class places (with \(x\in\mathbb F_3\), \(y^2=2\) over \(\mathbb F_9\)) plus two places over \(x^2+1\) in classes \(\pm g\), and the six degree-3 places split \(3+3\) between classes \(\pm g\). Hence
\[
 (A_0(0),A_0(1),A_0(2))=(1,0,0),\quad
 (A_1(k))=(0,0,0),
\]
\[
 (A_2(k))=(3,1,1),\quad (A_3(k))=(0,3,3),\quad A_n(k)=3^{n-2}\ (n\ge4,\ \forall k).
\]
The script verifies the total sums against \(\zeta_A=P_C(x)/(1-3x)\), verifies \(Q_k=\sum_l\zeta_l(x^4)P_{k-l}\) and \(\widehat Q(\chi)=\zeta_A(x^4,\chi)\widehat P(\chi)\) for all three characters through \(x^{30}\) (max error \(3.5\cdot10^{-12}\)), and recovers
\[
 L_A(x,\chi_1)=L_A(x,\chi_2)=1+2x^2-3x^3=(1-x)(1+x+3x^2)
\]
from the ratio (the same \(L_C=1+x+3x^2\) as one character of the Round-16 \(C_2\times C_2\) curve, showing that equal \(L\)-factors can occur on different curves/groups). Direct coordinate-ring enumeration (Riemann–Roch bases \(x^i,x^jy\); coprimality checked over all affine points of degree \(\le2\)) gives \(Q_0=\{6:3,12:9,14:27\}\), \(P_0=\{6:3,12:9,14:18\}\), matching the character formula; the complete \(P_k\) at height \(14\) is \((18,6,6)\).

**Ray-class twists over \(\mathbb F_3[t]\).** Since \(\mathbb F_3[t]\) is a genus-0 PID, ray class groups are exactly \((\mathbb F_3[t]/(\mathfrak m))^\times/\mathbb F_3^\times\). For \(\mathfrak m=t^2+1\) (degree \(2\)), \(\mathrm{Cl}_{\mathfrak m}\cong C_4\), and direct/analytic checks agree: \(A_n^{\mathfrak m}(k)=2\cdot3^{n-2}\) for \(n\ge2\) and each of \(4\) classes; all nontrivial characters have \(L_{A,\mathfrak m}(x,\chi)=1-x\), while the trivial one is \((1-x^2)/(1-3x)\). Convolution and twisted inversion hold through \(x^{30}\) (error \(<10^{-10}\)); direct enumeration of functions \(f=1+\mathfrak m h\) and polynomial gcd gives all/primitive pair counts \(\{6:2,9:6,11:12/6,12:18,14:36/20\}\), matching \(Q_0^{\mathfrak m},P_0^{\mathfrak m}\) exactly. For \(\mathfrak m=t^3+2t+1\) (degree \(3\), irreducible), \(\mathrm{Cl}_{\mathfrak m}\cong C_{13}\); the 12 nontrivial characters give four distinct degree-2 \(L\)-polynomials (conjugate under \(\mathrm{Gal}(\mathbb Q(\zeta_{13})/\mathbb Q)\), each divisible by \(1-x\)), all recovered by (3.2) through \(x^{30}\). Direct enumeration for \(f\equiv1\pmod{\mathfrak m}\) matches analytic \(Q_0^{\mathfrak m},P_0^{\mathfrak m}\) through height \(18\): all \(\{9:2,12:6,15:30,18:90\}\), primitive \(\{9:2,12:6,15:24,18:78\}\).

## 6. Complexity, class-group oracles, and crypto implications (theoretical, no attacks)

The identities above are exact structural transformations, not algorithms for factoring, discrete logarithms, or class-group computation. A **class-indexed data oracle** returning \(Q_k\) and twisted primitive \(P_k\) (or \(\widehat P(\chi)\)) for all \(\chi\in\widehat{\mathrm{Cl}}\) would recover all class-group \(L\)-functions by (2.1), but the oracle's input/output size is already \(h\approx q^g\) (or \(h_{\mathfrak m}\)) characters/classes and all heights; the recovery is just a finite Fourier transform and formal division. It presupposes the class group, character table, and partial zeta coefficients, rather than computing them. Conversely an oracle that returns only untwisted \(P_0(x)\) exposes at most a multiset of scaled Frobenius factors \(L_C(x^4,\chi)\) generically; it does not reveal the class group law, character labels, or multiplicities, and for genus \(1\) reveals only \(h\) and \(q\), not \(C_4\) versus \(C_2\times C_2\). Computing the coefficients of \(P_0\) by direct enumeration scales like \(q^{\Theta(H)}\) (number of functions of pole degree \(\Theta(H)\)), and the class-group size itself grows like \(q^g\); thus the formula gives no efficient class-group or discrete-log algorithm. In number fields the same caveats hold, with the additional cost of unit fundamental domains and archimedean boxes. These are negative/defensive statements: the Pythagorean area zeta is a faithful (twisted) encoding of class-group \(L\)-data when the class group is supplied, not a cryptanalytic or class-group oracle.

## 7. Novelty, literature, and limitations

Searches in December 2026 found no prior reference for the general class-indexed Pythagorean area-height convolution over curves with nontrivial class group, nor for the ray-class/Dirichlet-character version, nor for the exact ideal-level number-field pair convolution with Hecke \(L\)-functions in the denominator. The ingredients are classical: partial zeta functions and class-group character decomposition \(L_A(s,\chi)=\sum_k\chi(k)\zeta_k(s)\) (class field theory, e.g. function-field Chebotarev/Artin formalism), function-field height zeta and Schanuel/DiPippo/Wan/Thunder–Widmer results (Rounds 13–15), Dirichlet/Hecke \(L\)-functions and ray class fields, and the classical primitive-element formula (4.4) (Rounds 2–4, 9). The new contributions here are: (i) the general theorem (0.1)–(0.2) with precise data-recovery statements and the existence/uniqueness of the residual class decomposition; (ii) the multi-infinity/degree-choice analysis showing why actual area height fails with several points at infinity unless formal degree height is used; (iii) the ray-class formulas (3.1)–(3.2) with verification for \(C_4\) and \(C_{13}\) ray groups over \(\mathbb F_3[t]\); (iv) the number-field ideal-pair convolution (4.2)–(4.3), comparison with (4.4), and the obstacle list (units, fundamental domain, archimedean height, extra ideal \(F\)); (v) a new cyclic \(C_3\) genus-2 curve over \(\mathbb F_3\) with full convolution/inversion verification and direct ring enumeration. Limitations: multi-point infinity and nonmaximal order statements are formal/caveated; the untwisted inverse remains conjectural in general and is not quantified by a finite-prefix bound; the direct enumerations are small (\(q=3\), heights \(\le14\)–\(18\)); the number-field Euclidean-area analogue is not a proved single-variable convolution.
