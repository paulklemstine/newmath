# Riemann zeros at rational scales and the error term for primitive Pythagorean areas

*Draft — 2026-12-30. Theorems are labelled with their hypotheses; statements that are conditional, numerical, or taken from preprints are marked as such.*

## Abstract

Let \(P(X)\) count primitive Pythagorean triangles of area at most \(X\). We identify the area Dirichlet series \(Z_\Delta(s)=\sum_{\text{seeds}}[mn(m^2-n^2)]^{-s}\) with a parity-filtered quotient of the normalized Witten zeta function of root system \(B_2\):
\[
Z_\Delta(s)=\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)},\qquad \xi_{B_2}(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s}.
\]
This gives meromorphic continuation, the pole classification, and rational even values \(Z_\Delta(2k)\in\mathbb Q\), including \(Z_\Delta(2)=1/34\) and \(Z_\Delta(4)=1437/1859138\). The poles at \(1/2\) and \(1/3\) recover the classical Lambek–Moser–Wild expansion \(cX^{1/2}-c'X^{1/3}\); the denominator \(\zeta(4s)\) installs poles at quarter-scaled zeros \(s=\rho/4\). The smoothed theorem with error \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\) and its height-one averaged form are proved here; its Riemann-hypothesis input is supplied by `openai/math` family 384, which was kernel-checked in Lean 4.34.1 (standard axioms only, Round 13), so the smoothed theorem is now unconditional apart from the published polynomial-growth bounds used in the contour shift. The unweighted version follows from a weak vertical-growth hypothesis \((L_*)\). The organizing principle—primitive lattice zetas with denominator \(\zeta(ds)\)—is illustrated across \(d=2,3,4,6\), including a new \(G_2\) identity for Eisensteinian area-times-side.

## 1. Introduction and statement of results

### 1.1 Primitive Pythagorean seeds

A primitive Pythagorean triple \((a,b,c)\), with \(a\) odd, is parametrized uniquely by a seed
\[
(m,n)\in\mathcal S:=\{(m,n)\in\mathbb Z^2:\ m>n>0,\ \gcd(m,n)=1,\ m+n\equiv1\pmod 2\},
\]
via \(a=m^2-n^2\), \(b=2mn\), \(c=m^2+n^2\). The area is
\[
\Delta(m,n)=\frac{ab}{2}=mn(m^2-n^2).
\]
The three Barning–Berggren matrices act transitively on the triples; equivalently \(\mathcal S\) indexes the nodes of the ternary tree rooted at \((3,4,5)\). We write
\[
P(X):=\#\{(m,n)\in\mathcal S:\ \Delta(m,n)\le X\},\qquad Z_\Delta(s):=\sum_{(m,n)\in\mathcal S}\Delta(m,n)^{-s}.
\]

### 1.2 Results

The results proved or stated in this note are the following.

1. **\(B_2\) identity (Theorem 3.1).** With
   \[
\xi_{B_2}(s):=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s},\qquad \zeta_{\mathfrak{so}(5)}(s)=6^s\xi_{B_2}(s),
   \]
   one has, for \(\operatorname{Re}s>1\),
   \[
Z_\Delta(s)=\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)}.
   \]
2. **Exact values (Corollary 4.1).** \(Z_\Delta(2k)\in\mathbb Q\) for every \(k\ge1\); in particular
   \[
Z_\Delta(2)=\frac1{34},\qquad Z_\Delta(4)=\frac{1437}{1859138},\qquad Z_\Delta(6)=\frac{20757175}{968383680827}.
   \]
3. **Classical two-term expansion (Theorem 4.2).** With
   \[
c=\frac{\Gamma(1/4)^2}{\sqrt2\,\pi^{5/2}},\qquad c'=\frac{|\zeta(1/3)|(1+2^{-1/3})}{(1+2^{-2/3})\zeta(4/3)}>0,
   \]
   one has \(P(X)=cX^{1/2}-c'X^{1/3}+R(X)\), where \(R(X)=O(X^{1/4}\log X)\) (Lambek–Moser; Wild) and, under RH, \(R(X)=O(X^{127/616}\log^{963/308}X)\) (Zhai). The Witten residues at \(1/2,1/3\) give a new derivation of \(c,c'\); the error bounds are quoted. The second main term \(X^{1/3}\) is **classical**, not new.
4. **Quarter-scaled zeros (Proposition 4.3 and §4.2).** The poles of \(Z_\Delta\) include \(s=\rho/4\) for every zero \(\rho\) of \(\zeta\), with residue \(A(\rho/4)/[4\zeta'(\rho)(1+2^{-\rho/2})]\); under RH these lie on \(\operatorname{Re}s=1/8\). The formal explicit formula exhibits oscillations \(X^{\rho/4}\) with frequencies \(\gamma/4\).
5. **Rigorous smoothed theorem (Theorem 5.1; RH input kernel-checked via family 384).** For every \(w\in C_c^\infty((0,\infty))\),
   \[
\sum_{(m,n)\in\mathcal S}w(\Delta(m,n)/X) =\frac c2\,\widetilde w(1/2)X^{1/2} -\frac{c'}3\,\widetilde w(1/3)X^{1/3} +O_{w,\varepsilon}(X^{1/8+\varepsilon}),
   \]
   where \(\widetilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy\). No vertical-growth hypothesis beyond published polynomial bounds is needed. For the triangular weight \(w_1(y)=(1-y)_+\),
   \[
\frac1X\int_0^X P(t)\,dt =\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
   \]
6. **Unweighted theorem (Theorem 5.3).** Under the weak growth hypothesis \((L_*)\) of §5.3 (the RH input is already supplied by family 384),
   \[
P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
   \]
   Without \((L_*)\) this is open; Zhai's explicit bound \(|A(\sigma+it)|\ll|t|^{8(1/2-\sigma)/3}\log|t|\) has exponent \(1\) at \(\sigma=1/8\) and does not suffice.
7. **Rational-scale principle (Theorems 6.1–6.2).** For a homogeneous height \(F\) of degree \(d\) on primitive lattice points, \(Z_{\mathrm{prim}}(s)=Z_{\mathrm{all}}(s)/\zeta(ds)\), up to finite local factors. Hence zeros \(\rho\) of \(\zeta\) give poles \(\rho/d\), and under suitable continuation and growth the counting error is \(O(X^{1/(2d)+\varepsilon})\). The cases \(d=2,3,4,6\) are tabulated in §6.3.
8. **\(G_2\) companion (Theorem 6.3).** For Eisensteinian seeds and \(R=mn(m-n)(m+n)(2m+n)(m+2n)\),
   \[
S_R(s):=\sum_{\text{seeds}}R^{-s} =\frac{\xi_{G_2}(s)}{(1+3^{-3s})\zeta(6s)} =\frac{\zeta_{G_2}(s)}{120^s(1+3^{-3s})\zeta(6s)},
   \]
   with \(S_R(2)=115/1614176\). The associated counting problem has the conditional error scale \(X^{1/12+\varepsilon}\).
9. **Supporting dictionaries (§7).** Angle-twisted tree series are explicit CM newforms (\(4.5.b.a\), \(3.7.b.a\)); primitive-element zetas of imaginary quadratic fields decompose over class-group characters, with the \(D=-47\), \(h=5\) case matching the weight-one form \(47.1.b.a\). These are classical mechanisms packaged explicitly; they are not the main novelty.

### 1.3 What is classical and what is new

The expansion \(P(X)=cX^{1/2}-c'X^{1/3}+\cdots\) and the constant \(c'\) are due to Lambek–Moser (1955), Wild (1955), and Zhai (2002); the RH error \(O(X^{127/616}\log^{963/308}X)\) is Zhai's. The primitive-lattice Möbius identity \(Z_{\mathrm{prim}}=Z_{\mathrm{all}}/\zeta(2s)\), the resulting poles at \(\rho/2\), and the obstruction to improving RH error terms are classical in the lattice-point literature (Nowak 1997, 2005; Huxley–Nowak 1996; Müller–Nowak–Menzer 1988). Witten zeta functions, their meromorphic continuation, pole locations, residues and rational special values are classical or recent literature (Witten 1991; Zagier 1994; Komori–Matsumoto–Tsumura; Au; Matuzas). Shintani's content decomposition is the \(d=4\) instance of \(Z_{\mathrm{all}}=\zeta(4s)Z_{\mathrm{prim}}\) in another setting.

What appears to be new here is: (i) the explicit Pythagorean-area interpretation of the \(B_2\) quotient with its parity factor; (ii) the packaging of quarter-scaled zeros and the sharp smoothed error \(O(X^{1/8+\varepsilon})\) under RH; (iii) the rational-scale principle across degrees, with the \(G_2\) area-times-side identity; (iv) the exact area values and the explicit CM/class-group dictionaries as supporting checks. The identity itself is elementary; its analytic content comes from the known continuation of the Witten zeta. We found no prior statement of the quarter-zero formula or of the \(O(X^{1/8+\varepsilon})\) smoothed theorem.

## 2. Conventions and notation

Throughout, \(\rho=\beta+i\gamma\) runs over the nontrivial zeros of the Riemann zeta function, so \(\beta=1/2\) under RH. We write \(A(s):=\xi_{B_2}(s)\) when no confusion can arise; note that \(A(s)\) is not the same object as \(\zeta_{\mathfrak{so}(5)}(s)=6^sA(s)\). The Witten normalization follows Au and Matuzas: for \(B_2\), \(r=2\), \(h=4\), \(|W|=8\), \(\det C=2\), \(K_{B_2}=6\), and \(\xi_{B_2}=K_{B_2}^{-s}\zeta_{B_2}=\zeta_{\mathfrak{so}(5)}/6^s\). The factor \(1+2^{-2s}\) in (3.1) records the parity restriction \(m+n\) odd; it has no zeros in \(\operatorname{Re}s>0\) and its zeros on \(\operatorname{Re}s=0\) produce the log-periodic terms.

Numerical verifications quoted below were performed with mpmath/Python at 30–50 digits; rational values were reconstructed from direct sums and checked against Witten/KMT evaluations. Numerical evidence supports the theorems but is not used as a substitute for proof.

## 3. The Pythagorean area zeta and the \(B_2\) identity

### 3.1 Seeds in \((d,n)\) coordinates

Set \(d=m-n\). Then \(m=n+d\), and the seed conditions become
\[
d\ge1\ \text{odd},\qquad n\ge1,\qquad \gcd(d,n)=1,
\]
while
\[
\Delta=d\,n\,(d+n)\,(d+2n).
\]
The four linear forms \(d,n,d+n,d+2n\) are the positive roots of \(B_2\) evaluated at \((d,n)\). Define the all-points \(B_2\) zeta
\[
A(s)=A_{\mathrm{all}}(s):=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s} =\sum_{d,n\ge1}[dn(d+n)(d+2n)]^{-s} =\xi_{B_2}(s).
\]
The second equality is just a renaming of the summation variables; the polynomial \(mn(m+n)(m+2n)\) is the same form as \(\Delta\) with \((m,n)\) replacing \((d,n)\). Thus \(\Delta\) is the \(B_2\) Witten product, and the change from seed coordinates \((m,n)\) to \((d,n)=(m-n,n)\) is unimodular.

### 3.2 Theorem (area = primitive parity-filtered \(B_2\) quotient)

**Theorem 3.1.** For \(\operatorname{Re}s>1\),
\[
Z_\Delta(s):=\sum_{(m,n)\in\mathcal S}\Delta(m,n)^{-s} =\frac{A(s)}{(1+2^{-2s})\zeta(4s)} =\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)}. \tag{3.1}
\]

**Proof.** Write \(A_{\mathrm{odd}}(s):=\sum_{d\ge1\text{ odd},\,n\ge1}\Delta(d,n)^{-s}\), with no coprimality condition. Since the seed condition is \(d\) odd and \(\gcd(d,n)=1\), Möbius inversion over odd \(g\) gives, using homogeneity \(\Delta(gd,gn)=g^4\Delta(d,n)\),
\[
Z_\Delta(s)=\sum_{d\text{ odd},\,n\ge1}\sum_{g\mid\gcd(d,n)}\mu(g)\Delta(d,n)^{-s} =\frac{A_{\mathrm{odd}}(s)}{(1-2^{-4s})\zeta(4s)}, \tag{3.2}
\]
because \(\sum_{g\ge1\text{ odd}}\mu(g)g^{-4s}=1/[(1-2^{-4s})\zeta(4s)]\). It remains to compare \(A_{\mathrm{odd}}\) with \(A=A_{\mathrm{odd}}+A_{\mathrm{even}}\). For even \(d=2e\),
\[
\Delta(2e,n)=(2e)n(2e+n)(2e+2n)=4\,e n(e+n)(2e+n)=4\,\Delta(n,e).
\]
Since summing \(\Delta(n,e)^{-s}\) over \(e,n\ge1\) is the same as summing \(\Delta(d,n)^{-s}\) over \(d,n\ge1\) (relabel the variables), we get
\[
A_{\mathrm{even}}(s)=4^{-s}\sum_{e,n\ge1}\Delta(n,e)^{-s}=2^{-2s}A(s).
\]
Hence \(A_{\mathrm{odd}}(s)=(1-2^{-2s})A(s)\). Substituting into (3.2) and cancelling
\[
\frac{1-2^{-2s}}{1-2^{-4s}}=\frac1{1+2^{-2s}}
\]
gives (3.1). \(\square\)

**Remark 3.2.** The same identity with \(\zeta(4s)\) (and no parity factor) holds for all gcd-primitive pairs \((d,n)\) with \(d,n\ge1\): \(\sum_{\gcd(d,n)=1}\Delta(d,n)^{-s}=A(s)/\zeta(4s)\). The parity factor \(1+2^{-2s}\) is forced by the Pythagorean condition \(m+n\) odd. Numerically the identity is checked to \(10^{-12}\) at \(s=2\) and \(10^{-17}\) at \(s=3\) at the level of direct seed sums; the rational checks are in §4.2.

## 4. Poles, residues, exact values, and the classical expansion

### 4.1 Meromorphic continuation and poles of \(A\)

The following facts about \(A(s)=\xi_{B_2}(s)\) are used.

- \(A(s)\) extends meromorphically to \(\mathbb C\) (Au; Bridges–Brindle–Bringmann–Franke; Komori–Matsumoto–Tsumura).
- Its poles are simple and lie at \(s=1/2\), \(s=1/3\), and \(s=k/3\) with \(k\le1\) and \(k\equiv1,5\pmod6\) (Au, Table 1). In particular there are no poles in \(\operatorname{Re}s>1/2\).
- The leading residues are
  \[
\operatorname*{Res}_{s=1/2}A(s)=\frac{\Gamma(1/4)^2}{8\sqrt{2\pi}},\qquad \operatorname*{Res}_{s=1/3}A(s)=\frac{\zeta(1/3)(1+2^{-1/3})}{3}. \tag{4.1}
  \]
  The first is the \(B_2\) case of Matuzas's universal formula (equivalently Au's rank-two table); the second is Au's Corollary 5.2 and Matuzas's second-pole formula.
- \(A(s)\) has polynomial vertical growth on every strip \(\sigma_1\le\operatorname{Re}s\le\sigma_2\) (Au, Prop. 3.3 of v3 / §11 of v4, via Essouabri; Bridges et al., Thm. 5.14). An explicit bound is Zhai's (5.4) below.
- \(A(2k)\in\mathbb Q\pi^{8k}\) for \(k\ge1\) by Witten's volume formula and the explicit evaluations of Komori–Matsumoto–Tsumura; in particular \(A(2)=\pi^8/302400\) and \(\xi_{B_2}(2)=\pi^8/8400\).

### 4.2 Poles and residues of \(Z_\Delta\)

The denominator \(D(s):=(1+2^{-2s})\zeta(4s)\) has the following structure.

1. \(1+2^{-2s}\) is nonzero for \(\operatorname{Re}s>0\); its zeros are simple and lie at
   \[
s_m=i\tau_m,\qquad \tau_m=\frac{\pi(2m+1)}{2\log2}\quad(m\in\mathbb Z),
   \]
   on \(\operatorname{Re}s=0\), with derivative \(2\log2\). Since \(\zeta(4i\tau_m)\ne0\) (no zero of \(\zeta\) lies on \(\operatorname{Re}s=0\)), each \(i\tau_m\) is a genuine simple pole of \(1/D(s)\).
2. \(1/\zeta(4s)\) has poles at \(s=\rho/4\) for every zero \(\rho\) of \(\zeta\): nontrivial zeros \(\rho\) give \(s=\rho/4\) (on \(\operatorname{Re}s=1/8\) under RH) and trivial zeros \(\rho=-2n\) give \(s=-n/2\). At \(s=1/4\), \(\zeta(4s)\) has a pole, so \(1/\zeta(4s)\) has a zero; \(Z_\Delta\) has a zero at \(1/4\) provided \(A(1/4)\ne0\).
3. The poles of \(A\) are real and at \(k/3\) with \(k\equiv1,5\pmod6\); these never collide with \(\rho/4\) (a collision \(k/3=\rho/4\) with \(\rho\) trivial would force \(k\in3\mathbb Z\); with \(\rho\) nontrivial it would force \(\rho\) real, which is impossible) and never with \(i\tau_m\).

Assuming no accidental zero of \(A\) cancels a pole, the residues are
\[
\begin{array}{c|c} s & \operatorname{Res}_s Z_\Delta(s)\\ \hline 1/2 & \dfrac{\Gamma(1/4)^2}{2\pi^2\sqrt{2\pi}}=\dfrac c2\\[2mm] 1/3 & \dfrac{\zeta(1/3)(1+2^{-1/3})}{3(1+2^{-2/3})\zeta(4/3)}=-\dfrac{c'}3\\[2mm] \rho/4 & \dfrac{A(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})}\\[2mm] i\tau_m & \dfrac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}\\[2mm] k/3,\ k\le-1,\ k\equiv1,5\ (6) & \dfrac{\operatorname{Res}_{k/3}A}{(1+2^{-2k/3})\zeta(4k/3)}\\[2mm] -n/2 & \dfrac{A(-n/2)}{4\zeta'(-2n)(1+2^n)}\quad(\text{may cancel}). \end{array} \tag{4.2}
\]
Here \(c,c'\) are as in §1.2. Under RH, \(\zeta(4s)\) has no zeros in \(\operatorname{Re}s>1/8\), so in \(\operatorname{Re}s>1/8\) the only singularities of \(Z_\Delta\) are the simple poles \(1/2\) and \(1/3\).

### 4.3 Exact rational values

**Corollary 4.1.** For every \(k\ge1\), \(Z_\Delta(2k)\in\mathbb Q\).

**Proof.** By (3.1), \(Z_\Delta(2k)=A(2k)/[(1+2^{-4k})\zeta(8k)]\). Witten's volume formula gives \(A(2k)\in\mathbb Q\pi^{8k}\) and \(\zeta(8k)\in\mathbb Q\pi^{8k}\), while \(1+2^{-4k}\in\mathbb Q\). \(\square\)

Direct summation and rational reconstruction give the following table; for example \(Z_\Delta(2)=1/34\) follows from \(\xi_{B_2}(2)=\pi^8/8400\) and \(\zeta(8)=\pi^8/9450\).

\[
\begin{array}{c|c} s & Z_\Delta(s)\\ \hline 2 & \dfrac1{34}\\[1mm] 4 & \dfrac{1437}{1859138}\\[1mm] 6 & \dfrac{20757175}{968383680827}. \end{array} \tag{4.3}
\]
The identity gives \(Z_\Delta(2)=1/34\) to \(6.7\times10^{-15}\) by direct seed summation. Conditional on the recent preprint of Au–Onodera one also obtains \(Z_\Delta(0)=-3/8\) and \(Z_\Delta'(0)=-(\log2)/8\); we do not use these values.

### 4.4 The classical two-term expansion and the Witten derivation of the constants

**Theorem 4.2 (Lambek–Moser; Wild; Zhai).** With \(c,c'\) as above,
\[
P(X)=cX^{1/2}-c'X^{1/3}+R(X), \tag{4.4}
\]
where classically \(R(X)=O(X^{1/4}\log X)\) (Wild 1955), and under RH
\[
R(X)=O\!\left(X^{127/616}\log^{963/308}X\right) \tag{4.5}
\]
(Zhai 2002). The constant \(c\) is the Lambek–Moser constant and the second term with \(c'\) is Wild's; Zhai prints the same \(c'\).

**Witten derivation of \(c,c'\).** Perron's formula expresses \(P(X)\) as a contour integral of \(Z_\Delta(s)X^s/s\). A simple pole at \(s_0\) contributes \(\operatorname{Res}_{s_0}(Z_\Delta)X^{s_0}/s_0\). By (4.2),
\[
2\operatorname*{Res}_{1/2}Z_\Delta=c,\qquad 3\operatorname*{Res}_{1/3}Z_\Delta=-c',
\]
which reproduces (4.4). The error bounds (4.5) are quoted from Wild and Zhai and are not reproved here. \(\square\)

Numerically \(c=0.5313399499584218\ldots\) and \(c'=0.2974615529812602\ldots\), and \(2\operatorname{Res}_{1/2}Z_\Delta\), \(-3\operatorname{Res}_{1/3}Z_\Delta\) agree to 40 digits. Counts of primitive areas to \(X=10^{13}\) give residual RMS growing like \(X^{1/8}\) (RMS\(/X^{1/8}\approx0.40\)–\(0.47\)), consistent with the pole line \(\operatorname{Re}s=1/8\) and ruling out an \(X^{1/4}\) residual.

### 4.5 Quarter-scaled zeros and the formal explicit formula

Under the caveats listed below, Perron plus (4.2) gives the following formal expansion.

**Proposition 4.3 (formal explicit formula).** Assume RH, simplicity of the nontrivial zeros \(\rho\), non-vanishing \(A(\rho/4)\ne0\) needed for the displayed principal parts, and symmetric truncation of the zero and log-periodic sums. Then
\[
\begin{aligned} P(X)=&\ cX^{1/2}-c'X^{1/3} +\sum_{\rho}\frac{A(\rho/4)}{\zeta'(\rho)\,\rho\,(1+2^{-\rho/2})}\,X^{\rho/4}\\ &+\sum_{m\in\mathbb Z}\frac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)\,i\tau_m}\,X^{i\tau_m} +O(X^{-1/3}). \end{aligned} \tag{4.6}
\]
The zeros \(\rho\) are summed symmetrically with \(|\operatorname{Im}\rho|\le4T\) and the \(m\)-sum with \(|m|\le M\); the term \(O(X^{-1/3})\) comes from the negative \(A\)-pole at \(s=-1/3\). The \(m\)-sum is log-periodic: since \(\tau_m\log16=2\pi(2m+1)\), the factors \(X^{i\tau_m}\) have period \(16\) in \(X\).

**Status.** Formula (4.6) is **not** proved in this paper. A proof requires: (i) vertical growth of \(A\) near \(\operatorname{Re}s=1/8\) sufficient to let \(T\to\infty\); (ii) control of \(1/\zeta'(\rho)\) or a mean-square argument for the zero sum; (iii) convergence of the log-periodic series, including bounds for \(A(i\tau_m)/\zeta(4i\tau_m)\); and (iv) justification of symmetric convergence. The rigorous results of §5 avoid all four issues by stopping the contour at \(\operatorname{Re}s=1/8+\varepsilon\). What is new and safe to state is the location of the poles: **the oscillations of the primitive area count are quarter-scaled Riemann zeros**, with frequencies \(\gamma/4\) (\(3.5337,5.2555,6.2527,\ldots\) for the first zeros).

## 5. The rigorous smoothed theorem and the unweighted conditional theorem

### 5.1 Smooth weights

Let \(w\in C_c^\infty((0,\infty))\) and
\[
\widetilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy,\qquad S_w(X)=\sum_{(m,n)\in\mathcal S}w(\Delta(m,n)/X).
\]
Then \(\widetilde w\) is entire and, for every \(A>0\),
\[
|\widetilde w(\sigma+it)|\ll_{w,\sigma,A}(1+|t|)^{-A}. \tag{5.1}
\]
Mellin inversion gives, for \(c>1/2\),
\[
S_w(X)=\frac1{2\pi i}\int_{(c)}\widetilde w(s)Z_\Delta(s)X^s\,ds. \tag{5.2}
\]

**Theorem 5.1 (smoothed quarter-zero theorem under RH).** Assume RH. For every \(w\in C_c^\infty((0,\infty))\), every \(\varepsilon>0\), and \(X\ge2\),
\[
S_w(X)=\frac c2\,\widetilde w(1/2)X^{1/2} -\frac{c'}3\,\widetilde w(1/3)X^{1/3} +O_{w,\varepsilon}(X^{1/8+\varepsilon}). \tag{5.3}
\]

**Proof.** Fix \(\varepsilon\in(0,1/10)\) and \(\sigma_0=1/8+\varepsilon/2\). Under RH, \(\zeta(4s)\) has no zeros in \(\operatorname{Re}s\ge\sigma_0\), so \(Z_\Delta(s)\) is meromorphic there with only the poles \(1/2\) and \(1/3\). Shift (5.2) from \(\operatorname{Re}s=c\) to \(\operatorname{Re}s=\sigma_0\). Horizontal integrals vanish by (5.1) as the height tends to infinity. The two residues are, by (4.2),
\[
\widetilde w(1/2)\frac c2X^{1/2}+\widetilde w(1/3)\left(-\frac{c'}3\right)X^{1/3}.
\]
On the line \(\operatorname{Re}s=\sigma_0\), Zhai's explicit bound (quoted in (5.4) below) gives
\[
|A(\sigma_0+it)|\ll |t|^{8(1/2-\sigma_0)/3}\log|t| =|t|^{1-(4/3)\varepsilon}\log|t|,
\]
and Titchmarsh's standard RH bound for \(1/\zeta\) gives \(|1/\zeta(4(\sigma_0+it))|\ll|t|^{\varepsilon/3}\) (for every fixed \(\varepsilon>0\)); the factor \(1/|1+2^{-2s}|\) is bounded. Hence
\[
|Z_\Delta(\sigma_0+it)|\ll |t|^{1-\varepsilon}\log|t|.
\]
By (5.1) with \(A=3\), the remaining vertical integral is
\[
\ll X^{\sigma_0}\int_{\mathbb R}\frac{|Z_\Delta(\sigma_0+it)|}{(1+|t|)^3}\,dt \ll X^{1/8+\varepsilon/2},
\]
which is \(O(X^{1/8+\varepsilon})\). \(\square\)

**Corollary 5.2 (height-one average).** Taking \(w_1(y)=(1-y)_+\) and using
\[
S_{w_1}(X)=\sum_{\Delta\le X}\left(1-\frac{\Delta}{X}\right)=\frac1X\int_0^X P(t)\,dt,\qquad \widetilde w_1(s)=\frac1{s(s+1)},
\]
one gets under RH
\[
\frac1X\int_0^X P(t)\,dt =\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}). \tag{5.5}
\]
More generally, for \(w_k(y)=(1-y)_+^k\), \(\widetilde w_k(s)=k!/[s(s+1)\cdots(s+k)]\); the same argument works for every \(k\ge1\) because Zhai's pointwise exponent at \(\sigma_0\) is \(<1\), so \(k=1\) already suffices. Without RH, the same proof at \(\sigma_0>1/4\) yields the corresponding error \(O_\varepsilon(X^{1/4+\varepsilon})\).

### 5.2 Zhai's explicit vertical bound

For \(1/8<\sigma_1\le\sigma\le1/2\) and \(|t|\ge2\), Zhai (Acta Arith. 105 (2002), Lemma 5.2) proves for exactly the function \(A(s)\)
\[
|A(\sigma+it)|\ll |t|^{\,8(1/2-\sigma)/3}\log|t|, \tag{5.4}
\]
and, at \(\sigma\ge1/2\), \(|A(\sigma+it)|\ll\min\{\log|t|,(\sigma-1/2)^{-1}\}\). He also proves the mean-square bound \(\int_T^{2T}|A(24/73+it)|^2\,dt\ll T\log^7T\). At \(\sigma=1/8\) the exponent in (5.4) is \(1\), not \(0\); this is why (5.4) alone cannot be used in a sharp truncated Perron argument to reach \(1/8+\varepsilon\). The point \(1/8\) is the boundary of the lattice-point continuation, not a functional-equation center; no scalar functional equation for \(A\) is known.

### 5.3 Unweighted theorem under a growth hypothesis

The following weak hypothesis is sufficient for the unweighted step.

\[
\tag{\(L_*\)} \exists\,\delta_j\downarrow0,\ \eta_j\downarrow0,\ C_j<\infty:\quad |A(1/8+\delta_j+it)|\le C_j|t|^{\eta_j}\quad(|t|\ge2).
\]
It is weaker than the hypothesis \((L)\) of the earlier contour draft, which required \(|A(\sigma+it)|\ll_{\sigma,\eta}|t|^\eta\) on every compact vertical strip in \(\operatorname{Re}s>0\). Under RH, Titchmarsh's bound \(|1/\zeta(4(\sigma+it))|\ll_{\sigma,\eta}|t|^\eta\) for fixed \(\sigma>1/8\), together with \((L_*)\), supplies the strip bounds needed for the truncated Perron argument.

**Theorem 5.3 (unweighted, conditional).** Assume RH and \((L_*)\). Then for every \(\varepsilon>0\),
\[
P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}). \tag{5.6}
\]

**Proof sketch.** Use truncated Perron at height \(T\) for non-integer \(X\), with kernel error
\[
E(X,T,c)\ll_{\varepsilon_0}\frac{X^{1+\varepsilon_0}}{T}+\frac{X^c}{T}Z_\Delta(c)
\]
(valid for \(T\le X\), using the elementary bounds \(P(Y)\ll Y^{1/2}\log Y\) and the coefficient bound \(a_n\ll_{\varepsilon_0}n^{\varepsilon_0}\)). Shift the contour to \(\sigma_j=1/8+\delta_j\); under RH the only poles crossed are \(1/2,1/3\). If \(|Z_\Delta(\sigma_j+it)|\ll T^{\eta_j'}\) on \(1\le|t|\le T\), the vertical integral is \(\ll X^{\sigma_j}T^{\eta_j'}\log T\) and the horizontal sides are negligible. Choosing \(T=X^{\tau_j}\) with \(\tau_j=(1-\sigma_j)/(1+\eta_j')\) balances \(X/T\) against \(X^{\sigma_j}T^{\eta_j'}\); the resulting exponent is \(1-\tau_j=(\sigma_j+\eta_j')/(1+\eta_j')\to1/8\) as \(j\to\infty\). Since \(\varepsilon\) is arbitrary, (5.6) follows. \(\square\)

**Remark 5.4.** A weaker mean-square hypothesis suffices:
\[
\exists\,\delta_j\downarrow0,\ \eta_j\downarrow0:\quad \int_T^{2T}|A(1/8+\delta_j+it)|^2\,dt\ll_j T^{1+\eta_j}\quad(T\ge2). \tag{5.7}
\]
Dyadic Cauchy–Schwarz converts (5.7) into the vertical integral bound needed above. Neither \((L_*)\) nor (5.7) is known. Smoothing cannot bypass \((L_*)\): for a smooth cutoff of transition width \(\delta\) the balance between the cutoff error \(\sqrt X\,\delta\log X\) and a polynomial vertical bound \(|Z_\Delta|\ll|t|^M\) gives only the exponent \((1/2+(\sigma-1/2)+M/2)/(M+1)\); at \(\sigma=1/8,M=1\) this is \(5/16>1/8\). Thus (5.3) is genuinely a theorem about smoothed sums, and (5.6) remains conditional.

**Remark 5.5 (External RH input, kernel-checked in Round 13).** The `openai/math` repository
(snapshot commit `0364b3e06d1c3b91010358658966a9ae79491f15`, 2026-12-26) contains a
631-file, 78,078-line Lean 4 development of the Extended Riemann Hypothesis for Dedekind
zeta functions and Hecke/Artin \(L\)-functions. In Round 13 this was copied to
`/tmp/opencode/openai384-build` and built with Lean 4.34.1:
`lake build OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures` exited 0
(10005 jobs, about 12 minutes; 1082 local modules). `#print axioms` for
`riemannHypothesis`, `generalized_riemann_hypothesis`, `extended_riemann_hypothesis`,
`exists_heckeLFunction`, `exists_artinLFunction`, and `dedekindZeta_criticalLine` reports
only `[propext, Classical.choice, Quot.sound]`; the solution closure contains no `sorry`,
`axiom`, `native_decide`, `unsafe`, or kernel-skipping device, and the four inputs
`primeTarget`, `hasDigitPrimes`, `arithmeticBound`, `gainLowerBound` are all proved with
no circularity. The formal ERH statement is genuine Dedekind-zeta ERH, hence classical RH.
See `round13/erh-384-check.md` for the audit log and exact path/line references. On the
standard Lean-kernel assumption, this makes Theorem 5.1 and Corollary 5.2 unconditional in
RH, modulo the external published polynomial-growth bounds of Zhai and Titchmarsh (which
family 384 does not formalize). It does **not** formalize or prove \((L_*)\), simplicity,
non-cancellation for all zeros, or convergence of the formal zero sum (4.6), and it gives
no effective zero-free region.

## 6. The rational-scale principle and the root-system tower

### 6.1 Primitivity as a scalar quotient

**Theorem 6.1 (Möbius scaling identity).** Let \(C\subset\mathbb R^n\) be a cone, let \(F:C\cap\mathbb R^n\to(0,\infty)\) be homogeneous of degree \(d>0\):
\[
F(\lambda x)=\lambda^dF(x)\qquad(\lambda>0),
\]
and assume \(Z_{\mathrm{all}}(s):=\sum_{v\in C\cap\mathbb Z^n}F(v)^{-s}\) converges absolutely for \(\operatorname{Re}s>\sigma_0\). Let \(Z_{\mathrm{prim}}(s)\) be the same sum over \(v\) with \(\gcd(v_1,\ldots,v_n)=1\). Then for \(\operatorname{Re}s>\max(\sigma_0,1/d)\),
\[
Z_{\mathrm{all}}(s)=\zeta(ds)\,Z_{\mathrm{prim}}(s),\qquad Z_{\mathrm{prim}}(s)=\frac{Z_{\mathrm{all}}(s)}{\zeta(ds)}. \tag{6.1}
\]

**Proof.** Every \(v\in C\cap\mathbb Z^n\) has a unique decomposition \(v=g\,w\) with \(g=\gcd(v_1,\ldots,v_n)\ge1\) and \(w\) primitive. Homogeneity gives \(F(gw)=g^dF(w)\). Absolute convergence allows rearrangement:
\[
Z_{\mathrm{all}}(s)=\sum_w F(w)^{-s}\sum_{g\ge1}g^{-ds} =\zeta(ds)Z_{\mathrm{prim}}(s).\qquad\square
\]
If scaling is restricted to a multiplicative monoid \(M\subset\mathbb Z_{>0}\) (for example odd integers, or integers not divisible by \(3\)), the same proof gives \(Z_{\mathrm{all}}=\zeta_M(ds)Z_{\mathrm{prim}}\) with \(\zeta_M(ds)=\sum_{g\in M}g^{-ds}\); for \(M=\{g:2\nmid g\}\) this is \((1-2^{-ds})\zeta(ds)\), and for \(M=\{g:3\nmid g\}\) it is \((1-3^{-ds})\zeta(ds)\). The parity factor in (3.1) and the \(3\nmid d\) factor in (6.6) are instances of this local bookkeeping.

### 6.2 Scaled poles and error scale

**Theorem 6.2 (scaled poles).** Retain the hypotheses of Theorem 6.1, and suppose \(Z_{\mathrm{all}}\) continues meromorphically to a connected open set \(\Omega\) containing a half-plane of absolute convergence. Then \(Z_{\mathrm{prim}}=Z_{\mathrm{all}}/\zeta(ds)\) continues meromorphically to \(\Omega\). For every \(s_0\in\Omega\),
\[
\operatorname{ord}_{s_0}Z_{\mathrm{prim}} =\operatorname{ord}_{s_0}Z_{\mathrm{all}}-\operatorname{ord}_{s_0}\zeta(ds). \tag{6.2}
\]
In particular, if \(\rho\) is a zero of \(\zeta\) and \(Z_{\mathrm{all}}\) is holomorphic at \(\rho/d\) with \(Z_{\mathrm{all}}(\rho/d)\ne0\) (non-cancellation), then \(Z_{\mathrm{prim}}\) has a pole at \(s=\rho/d\); if \(\rho\) is simple, the residue is
\[
\operatorname*{Res}_{s=\rho/d}Z_{\mathrm{prim}}(s) =\frac{Z_{\mathrm{all}}(\rho/d)}{d\,\zeta'(\rho)}. \tag{6.3}
\]
The pole of \(\zeta(ds)\) at \(s=1/d\) produces a zero of \(Z_{\mathrm{prim}}\) (unless \(Z_{\mathrm{all}}\) has a pole of higher order there); the trivial zeros \(\rho=-2m\) produce poles at \(s=-2m/d\). Local congruence factors such as \(1+2^{-2s}\), \(1+3^{-3s}\) have zeros only on \(\operatorname{Re}s=0\).

Consequently, if \(Z_{\mathrm{all}}\) has polynomial vertical growth and the contour can be shifted to \(\operatorname{Re}s=1/(2d)+\varepsilon\) (under RH), then with \(N_F(X):=\#\{w\text{ primitive}:F(w)\le X\}\),
\[
N_F(X)=\sum_{\operatorname{Re}\beta_j>1/(2d)+\varepsilon} \operatorname*{Res}_{s=\beta_j}\!\left(\frac{Z_{\mathrm{all}}(s)}{\zeta(ds)}\frac{X^s}{s}\right) +O_\varepsilon(X^{1/(2d)+\varepsilon}), \tag{6.4}
\]
where \(\beta_j\) are the poles of \(Z_{\mathrm{all}}/\zeta(ds)\) above the line. For a smooth weight \(w\in C_c^\infty(0,\infty)\), rapid decay of \(\widetilde w\) means polynomial growth of \(Z_{\mathrm{all}}\) suffices, exactly as in Theorem 5.1. For the unweighted count one needs the analogue of \((L_*)\) at the line \(\operatorname{Re}s=1/(2d)\).

**Warning on exponents.** With \(F(v)\asymp|v|^d\), the pole \(\rho/d\) has real part \(1/(2d)\) under RH, so the absolute error exponent is \(1/(2d)\), not \(1-1/(2d)\). The latter is the relative error \(X^{1/(2d)}/X\). For the area case \(d=4\), \(1/(2d)=1/8\), matching the known numerical scaling.

### 6.3 The scale table

\[
\begin{array}{c|c|c|c|c|c} d & \text{height }F\text{ / setting} & Z_{\mathrm{all}}(s) & Z_{\mathrm{prim}}(s) & \text{scaled poles} & \text{RH error scale}\\ \hline 2 & m^2+n^2\ \text{(hypotenuse, }\mathbb Q(i)) & 4\zeta(s)L(s,\chi_4) & Z_{\mathrm{all}}/\zeta(2s) & \rho/2 & X^{1/4+\varepsilon}\\ 3 & jk(j+k)\ (A_2\text{ cubic}) & \xi_{A_2}(s) & \xi_{A_2}/\zeta(3s) & \rho/3\ (\text{also }2/3,1/2) & X^{1/6+\varepsilon}\\ 4 & mn(m^2-n^2)\ (\text{area, }B_2) & \xi_{B_2}(s) & \xi_{B_2}/[(1+2^{-2s})\zeta(4s)] & \rho/4\ (\text{also }1/2,1/3) & X^{1/8+\varepsilon}\\ 6 & R=P_{G_2}(d,n)\ (\text{area}\times\text{side}) & \xi_{G_2}(s) & \xi_{G_2}/[(1+3^{-3s})\zeta(6s)] & \rho/6\ (\text{also }1/3,1/5) & X^{1/12+\varepsilon}. \end{array} \tag{6.5}
\]
Statuses differ and must not be conflated. For \(d=4\), the smoothed error is proved under RH (Theorem 5.1) and the unweighted error under RH+\((L_*)\). For \(d=2,3,6\) the error scales in the last column are conditional on the corresponding growth hypotheses; for \(d=2\) even the RH bound \(X^{1/4+\varepsilon}\) is not known, and the sharpest published RH bounds for primitive ellipse counts are \(X^{221/608+\varepsilon}\) (rational quadratic forms) and \(X^{33349/84040+\varepsilon}\) (general positive definite binary quadratic forms), with a known lower bound \(\Omega(X^{1/4})\) (Nowak 2005). For \(d=3\), the primitive sum has the exact value \(\sum_{\gcd(j,k)=1}[jk(j+k)]^{-2}=1/3\), since \(\xi_{A_2}(2)=\pi^6/2835\) and \(\zeta(6)=\pi^6/945\); this was checked numerically to \(3\times10^{-10}\). For \(d=2\), the primitive hypotenuse zeta is \(\frac12(\zeta(s)L(s,\chi_4)/[(1+2^{-s})\zeta(2s)]-1)\), where the \(\frac12\) and \(-1\) remove the diagonal/unit ambiguity of the seed count.

### 6.4 The \(G_2\) companion

For Eisensteinian seeds \(m>n>0\), \(\gcd(m,n)=1\), \(m\not\equiv n\pmod3\), the \(60^\circ\) triangle has sides
\[
A=m^2+mn+n^2,\qquad B=m(m+2n),\qquad C=n(2m+n),
\]
and the \(120^\circ\) twin has sides \(A,C,D\) with \(D=m^2-n^2\). One has \(B=C+D\) and
\[
R:=BCD=mn(m-n)(m+n)(2m+n)(m+2n).
\]
The area of the \(60^\circ\) triangle is \(\Delta=(\sqrt3/4)BC\), so \(\Delta D=(\sqrt3/4)R\); the twin area satisfies \(\Delta'B=(\sqrt3/4)R\).

**Theorem 6.3 (\(G_2\) identity).** Put \(d=m-n\) and
\[
P_{G_2}(d,n)=d\,n\,(d+n)\,(d+2n)\,(d+3n)\,(2d+3n),
\]
the product of the six positive roots of \(G_2\) evaluated at \((d,n)\). Then \(R=P_{G_2}(d,n)\), and for \(\operatorname{Re}s>1\),
\[
S_R(s):=\sum_{\text{Eisensteinian seeds}}R^{-s} =\frac{A_{G_2}(s)}{(1+3^{-3s})\zeta(6s)} =\frac{\zeta_{G_2}(s)}{120^s(1+3^{-3s})\zeta(6s)}, \tag{6.6}
\]
where \(A_{G_2}(s)=\sum_{u,v\ge1}P_{G_2}(u,v)^{-s}\) and \(\zeta_{G_2}(s)=120^sA_{G_2}(s)\) (since \(K_{G_2}=1!\cdot5!=120\)). Moreover
\[
\sum_{\text{seeds}}(\Delta D)^{-s} =\left(\frac4{\sqrt3}\right)^sS_R(s) =\left(\frac{\sqrt3}{90}\right)^s\frac{\zeta_{G_2}(s)}{(1+3^{-3s})\zeta(6s)}. \tag{6.7}
\]

**Proof.** The map \(d=m-n\), \(m=n+d\) is unimodular and sends the seed conditions to \(d,n\ge1\), \(\gcd(d,n)=1\), \(3\nmid d\). Check directly:
\[
B=(d+n)(d+3n),\quad C=n(2d+3n),\quad D=d(d+2n),
\]
so \(R=P_{G_2}(d,n)\). The map \((d,n)\mapsto(3n,d)\) is a bijection of the positive quadrant onto \(\{(D,N):3\mid D\}\) and satisfies
\[
P_{G_2}(3n,d)=3n\cdot d\cdot(3n+d)\cdot(3n+2d)\cdot3(n+d)\cdot3(2n+d) =27\,P_{G_2}(d,n).
\]
Therefore \(\sum_{3\mid d}P_{G_2}(d,n)^{-s}=3^{-3s}A_{G_2}(s)\), hence \(\sum_{3\nmid d}P_{G_2}^{-s}=(1-3^{-3s})A_{G_2}(s)\). Since \(P_{G_2}\) is homogeneous of degree \(6\), Möbius inversion over \(g=\gcd(d,n)\) (necessarily \(3\nmid g\)) gives
\[
S_R(s)=\left(\sum_{3\nmid g}\mu(g)g^{-6s}\right)(1-3^{-3s})A_{G_2}(s) =\frac{1-3^{-3s}}{1-3^{-6s}}\frac{A_{G_2}(s)}{\zeta(6s)} =\frac{A_{G_2}(s)}{(1+3^{-3s})\zeta(6s)},
\]
using \(\sum_{3\nmid g}\mu(g)g^{-6s}=1/[(1-3^{-6s})\zeta(6s)]\). This proves (6.6); (6.7) follows from \(\Delta D=(\sqrt3/4)R\) and \(4/\sqrt3\cdot120^{-1}=\sqrt3/90\). \(\square\)

**Poles and exact values.** For \(A_{G_2}=\xi_{G_2}\), the poles are simple; the leading ones are \(1/3\) and \(1/5\), with
\[
\operatorname*{Res}_{s=1/3}\xi_{G_2}(s)=\frac{\Gamma(1/3)^3}{2^{8/3}3^{3/2}\pi},\qquad \operatorname*{Res}_{s=1/5}\xi_{G_2}(s)=\frac{2^{-1/5}+18^{-1/5}}5\,\zeta(1/5), \tag{6.8}
\]
and further poles at \(k/5\) with \(k\le1\), \(k\equiv1,3,7,9\pmod{10}\). The residue at \(1/5\) and non-vanishing along that family are taken from Au's preprint (including Conjecture 5.6); the numerical fit below tests them. For \(S_R\), the residues are
\[
\operatorname*{Res}_{1/3}S_R=\frac{9}{2\pi^2}\operatorname*{Res}_{1/3}\xi_{G_2},\qquad \operatorname*{Res}_{1/5}S_R=\frac{\operatorname*{Res}_{1/5}\xi_{G_2}}{(1+3^{-3/5})\zeta(6/5)}.
\]
Perron then predicts
\[
N(X):=\#\{\text{seeds}:R\le X\} =cX^{1/3}+c'X^{1/5}+O(X^{1/12+\varepsilon}), \tag{6.9}
\]
with
\[
c=\frac{27\,\Gamma(1/3)^3}{2^{8/3}3^{3/2}\pi\cdot2\pi^2}=0.2537136663\ldots,\qquad c'=\frac{(2^{-1/5}+18^{-1/5})\zeta(1/5)}{(1+3^{-3/5})\zeta(6/5)} =-0.1238363551\ldots.
\]
The error \(O(X^{1/12+\varepsilon})\) is conditional on RH plus the \(G_2\) analogue of \((L_*)\) and non-cancellation; it is not proved here. Exact enumeration of \(1{,}176{,}390\) seeds up to \(X=10^{20}\) gives residual RMS\(/X^{1/12}=0.32\)–\(0.45\) across two-decade windows, supporting the \(X^{1/12}\) scale and confirming \(c'\) after fixing \(c\) (relative error \(1.4\times10^{-4}\)).

Rational even values follow from Witten's volume formula (\(\zeta_{G_2}(2k)\in\mathbb Q\pi^{12k}\)):
\[
\begin{array}{c|c|c} k & S_R(2k) & Z_{\Delta D}(2k)=(16/3)^kS_R(2k)\\ \hline 1 & \dfrac{115}{1614176} & \dfrac{115}{302658}\\[2mm] 2 & \dfrac{155147407}{32157134143800832} & \dfrac{155147407}{1130524247242998}\\[2mm] 3 & \dfrac{1398513499367265425}{4175902883662659256341124206592} & \dfrac{1398513499367265425}{27526703578831005840139246479}. \end{array} \tag{6.10}
\]
Direct seed sums match \(S_R(2),S_R(3),S_R(4)\) to \(10^{-23}\)–\(10^{-38}\).

### 6.5 Area-times-side invariants in the Pythagorean forest

There are analogous degree-six invariants in the Pythagorean forest. With \(d=m-n\) odd and \(\Delta=dn(d+n)(d+2n)\), put
\[
F_L=(m^2-n^2)\Delta=d^2n(d+n)(d+2n)^2,\qquad F_S=mn\,\Delta=dn^2(d+n)^2(d+2n).
\]
Define the multiple \(B_2\) Witten zeta
\[
Z_{B_2}(s_1,s_2,s_3,s_4)=\sum_{u,v\ge1}u^{-s_1}v^{-s_2}(u+v)^{-s_3}(u+2v)^{-s_4},
\]
and set \(Z_L(s)=Z_{B_2}(2s,s,s,2s)\), \(Z_S(s)=Z_{B_2}(s,2s,2s,s)\). Then, with \(P_L(s)=\sum_{\text{seeds}}F_L^{-s}\) and \(P_S(s)=\sum_{\text{seeds}}F_S^{-s}\),
\[
P_L(s)=\frac{Z_L(s)-16^{-s}Z_S(s)}{(1-2^{-6s})\zeta(6s)},\qquad P_S(s)=\frac{Z_S(s)-4^{-s}Z_L(s)}{(1-2^{-6s})\zeta(6s)}. \tag{6.11}
\]
The proof splits \(d\) odd/even using \(F_L(2u,n)=16F_S(n,u)\) and \(F_S(2u,n)=4F_L(n,u)\). At \(s=2\),
\[
P_L(2)=\frac{13}{4146}=0.0031355523396\ldots,\qquad P_S(2)=\frac{29}{4146}=0.0069946936806\ldots. \tag{6.12}
\]
Because the vectors \((2s,s,s,2s)\) and \((s,2s,2s,s)\) are positive even \(W\)-invariant multiple-Witten arguments, the Komori–Matsumoto–Tsumura theorem gives \(Z_L(2k),Z_S(2k)\in\mathbb Q\pi^{12k}\), hence \(P_L(2k),P_S(2k)\in\mathbb Q\). These are multiple \(B_2\) Witten zetas, not single-variable rank-two Witten zetas; the distinction is important. The identities are proved algebraically and checked at \(s=2\) to 50 digits; higher even values have not been reconstructed exactly.

## 7. Supporting dictionaries

These results are elementary or classical mechanisms; we include them because they show how the same primitivity operator acts on the lattice/character axis.

### 7.1 Angle-twisted tree series and CM newforms

Let \(K=\mathbb Q(i)\) (respectively \(K=\mathbb Q(\sqrt{-3})\)), let \(w_K=4\) (resp. \(6\)), and for \(k\in w_K\mathbb Z\) put
\[
\Theta_k(\tau)=\sum_{z\in\mathcal O_K}H_k(z)\,q^{N(z)},\qquad H_k(z)=\operatorname{Re}(z^k),\quad q=e^{2\pi i\tau}.
\]
Since \(H_k\) is harmonic of degree \(k\), Hecke's theta-series theorem implies that \(\Theta_k\) is a modular form of weight \(k+1\), level \(|D_K|\), character \(\chi_{D_K}\). Matching the first coefficients with the LMFDB gives the exact normalization.

**Proposition 7.1.** For \(k\in4\mathbb Z\) and \(K=\mathbb Q(i)\),
\[
\Theta_k=4f_k,\qquad f_k=\text{the normalized CM newform }4.(k+1).b.a,
\]
with character \(\chi_{-4}\). For \(k\in6\mathbb Z\) and \(K=\mathbb Q(\sqrt{-3})\),
\[
\Theta_k=6f_k,\qquad f_k=\text{the normalized CM newform }3.(k+1).b.a,
\]
with character \(\chi_{-3}\). In particular \(\Theta_4=4f_{4.5.b.a}\) and \(\Theta_6=6f_{3.7.b.a}\). The angle-twisted tree series satisfy, for \(k\in w_K\mathbb Z\),
\[
T_k^{(K)}(u):=\sum_{\text{tree nodes }w}\cos(k\theta_w)N_w^{-u} =\frac12\left(\frac{L(u+k/2,f_k)}{(1+\varepsilon_kp^{-u})\zeta(2u)}-1\right), \tag{7.1}
\]
where \((p,\varepsilon_k)=(2,(-1)^{k/4})\) for \(K=\mathbb Q(i)\) and \((3,(-1)^{k/6})\) for \(K=\mathbb Q(\sqrt{-3})\).

The proof is the unit/orbit decomposition of primitive lattice points in \(\mathcal O_K\) plus Hecke \(L\)-functions; the denominator \(\zeta(2u)\) is Theorem 6.1 at \(d=2\). Coefficients were checked exactly through \(n\le60\) for \(k=4,6,8,12\) and selectively for \(k=16,18\), with tree-series numerics at \(u=2,3\) to \(10^{-10}\)–\(10^{-15}\). The modularity and CM property are classical; the explicit tree dictionary and ramified-prime factors are the packaging contribution.

### 7.2 Class-group character decomposition

Let \(K\) be an imaginary quadratic field with ring of integers \(\mathcal O_K\), discriminant \(D_K\), \(w_K\) roots of unity and class number \(h_K\). Call \(z\in\mathcal O_K\setminus\{0\}\) primitive if it is not divisible by any rational integer \(>1\), and set \(P_K(s)=\sum_{z\ \mathrm{primitive}}N(z)^{-s}\).

**Theorem 7.2.** For \(\operatorname{Re}s>1\),
\[
P_K(s)=\frac{w_K}{h_K\zeta(2s)}\sum_{\chi\in\widehat{\mathrm{Cl}(K)}}L_K(s,\chi), \tag{7.2}
\]
and consequently
\[
\operatorname*{Res}_{s=1}P_K(s)=\frac{12}{\pi\sqrt{|D_K|}}, \tag{7.3}
\]
independent of \(h_K\) and \(w_K\).

**Proof.** Every nonzero principal ideal has \(w_K\) generators, so \(P_K=w_K\sum_{\text{principal primitive }I}N(I)^{-s}\). Character orthogonality gives \(P_K=(w_K/h_K)\sum_\chi S_\chi\), where \(S_\chi=\sum_{\text{primitive }I}\chi(I)N(I)^{-s}\). For a class-group character \(\chi\), local Euler factors are: at a split prime \(p=\mathfrak p\bar{\mathfrak p}\), primitive ideals have valuations \((a,0)\) or \((0,b)\), giving \((1-p^{-2s})L_p(s,\chi)\); at an inert prime, primitivity forces the local factor \(1=(1-p^{-2s})L_p(s,\chi)\); at a ramified prime \(p=\mathfrak p^2\) with \(\chi(\mathfrak p)=\pm1\), the factor \(1+\chi(\mathfrak p)p^{-s}=(1-p^{-2s})L_p(s,\chi)\). Hence \(S_\chi=L_K(s,\chi)/\zeta(2s)\), proving (7.2). Equation (7.3) follows from the analytic class number formula \(\operatorname{Res}_{s=1}\zeta_K=2\pi h_K/(w_K\sqrt{|D_K|})\) and \(\zeta(2)=\pi^2/6\). \(\square\)

**Example (\(D=-47\), \(h=5\)).** The class group is \(\mathrm{Cl}(\mathbb Q(\sqrt{-47}))\cong C_5\), generated by the class of the prime above \(2\). With \(\chi_k(g)=\zeta_5^k\),
\[
P_{-47}(s)=\frac{2}{5\zeta(2s)}\big[\zeta_K(s)+2L_K(s,\chi_1)+2L_K(s,\chi_2)\big]. \tag{7.4}
\]
The two conjugate order-five characters correspond to the two embeddings of the weight-one newform \(47.1.b.a\) (level \(47\), character order \(2\), dimension \(2\) over \(\mathbb Q(\sqrt5)\), CM by \(\mathbb Q(\sqrt{-47})\)); traces for \(n\le2000\) match the LMFDB trace list with no mismatch. This is the expected class field theory/Artin induction dictionary; the explicit character packaging and residue formula are the contribution.

### 7.3 Lean artifacts

Several finite or algebraic pieces are formalized and compile with no `sorry` and only standard axioms:

- `BerggrenZeta.berggren_closed_form` in `~/newmath/lean/berggren-zeta/`: for \(T(s)=2Z(s)+1\),
  \[
T(s)=\frac{\zeta(s)L(s,\chi_4)}{(1+2^{-s})\zeta(2s)}
  \]
  in the half-plane \(\operatorname{Re}s>1\). This proves the arithmetic Euler-product identity for the series over admissible norms; it does **not** formalize the combinatorial tree-node equality, the leg/twist formulas, or analytic continuation.
- `Algebra/WittenZetaB2Instance.lean` (standalone file in `~/newmath/lean/catalog-additions/`): constructs `WittenZeta.b2 : RootInvariants` with rank \(2\), Coxeter number \(4\), proper degrees \([2]\), Weyl order \(8\), Cartan determinant \(2\); proves \(b_2.\text{universalLeadingResidue}=\Gamma(1/4)^2/(8\sqrt{2\pi})\) and the conditional \(K=6\) transfer to the \(\zeta_{\mathfrak{so}(5)}\) residue. It does **not** define the area series, prove its continuation, or prove the residue equals the analytic residue.
- `Algebra/WittenZetaG2Instance.lean` (standalone file in `~/newmath/lean/catalog-additions/`): constructs `WittenZeta.g2 : RootInvariants` with rank \(2\), Coxeter number \(6\), proper degrees \([2]\), Weyl order \(12\), Cartan determinant \(1\); proves \(g_2.\text{universalLeadingResidue}=\Gamma(1/3)^3/(2^{8/3}3^{3/2}\pi)\) and the conditional \(K=120\) transfer. Like the \(B_2\) file, it does not formalize the analytic continuation or the residue of the Witten series itself.
- `Computation/BerggrenB2Spine.lean` (standalone file in `~/newmath/lean/catalog-additions/`): proves all-\(n\) conic alternation \(m^2-2mn-n^2=(-1)^n\) for the \(B_2\) spine, completeness for \(m^2-2mn-n^2=\pm1\), the hypotenuse recurrence \(H_{n+2}=6H_{n+1}-H_n\), the leg-difference identity, the Pythagorean identity, and the even-spine distance formula. It contains no zeta analysis.
- `BerggrenZeta/OrientedArea.lean` (the `berggren-zeta` project): proves the algebraic rewriting of \(Z_\Delta\) via the oriented-double spectral zeta \(\zeta(s)^2(1-2^{-s})\), including that odd quarter-periods are zeros of \(1+2^{-2s}\). It does not prove analytic continuation or Perron asymptotics.

Not formalized: the analytic scaled-zero transfer, the analytic realization of the \(G_2\) residue and the \(G_2\) pole list, Perron's formula with zeros, the class-group theorem, the CM newform dictionary, and any form of the smoothed/unweighted error theorems. The catalog files `FunctionalEquationPrimitivity*.lean` build but only prove Dirichlet-character root-number reciprocity, not \(Z_{\mathrm{prim}}=Z_{\mathrm{all}}/\zeta(ds)\). Other repositories contain useful formal homes (e.g. Perron/zero-free engines and primitive-lattice leading terms), but none states the rational-scale principle or a primitive error term with \(\zeta(ds)\) zeros.

## 8. Remarks on prior work and the literature

### 8.1 Relation to classical and recent work

- **Pythagorean counting and primitive lattice points.** Lambek–Moser (1955) and Wild (1955) give the first two terms and an unconditional \(O(X^{1/4}\log X)\) error; Zhai (2002) gives the exact \(c'\), the explicit vertical bound (5.4), and the RH error \(X^{127/616}\log^{963/308}X\). Müller–Nowak–Menzer (1988) had the earlier RH exponent \(127/560\). Nowak (1997, 2005) formulates the primitive-lattice Möbius inversion \(B_D(x)=\sum_m\mu(m)A_D(x/m^2)\), the Dirichlet series \(Z_Q(s)/\zeta(2s)\), and the obstruction caused by zeros of \(\zeta\); he also proves the lower bound \(\int_1^Y|R(x)|\,dx\gg Y^{1/4}\). Huxley–Nowak (1996) and subsequent work study the general convex-domain error. These are the direct classical ancestors of Theorem 6.1 in degree \(d=2\).
- **Shintani and height zetas.** Shintani's zeta over binary cubic forms uses \(|\mathrm{Disc}|^{-s}\); content \(g\) scales the discriminant by \(g^4\), so the content decomposition is Theorem 6.1 with \(d=4\). Height zeta functions use the same \(G_m\)-scaling/Möbius mechanism (Peyre; Chambert-Loir–Tschinkel). The general principle \(Z_{\mathrm{all}}=\zeta(ds)Z_{\mathrm{prim}}\) is folklore in these contexts; the new content is the explicit root-system realization and the analytic consequences at \(d=4,6\).
- **Witten zeta functions.** The continuation, pole classification and residues used here are from Au (arXiv:2412.17196), Matuzas (arXiv:2607.12728, 2608.16363), Bridges–Brindle–Bringmann–Franke (arXiv:2303.11864), and Komori–Matsumoto–Tsumura (including arXiv:0907.0972 for \(G_2\) values). The Witten identity (3.1) itself is an elementary change of variables; related sums appear in Nayak–Meher–Rout (without the Pythagorean interpretation).
- **Primitive ideals and CM forms.** The \(h=1\) case of (7.2) and primitive-ideal Euler products appear in Baake (arXiv:1709.07317) and course notes; the general character decomposition is an elementary orthogonality argument. Hecke theta series and CM newforms \(4.5.b.a\), \(3.7.b.a\), \(47.1.b.a\) are classical; the explicit tree dictionary is new packaging.

### 8.2 A printed constant in Nayak–Meher–Rout

We found a discrepancy in the printed constant of Theorem 1.1 of Nayak–Meher–Rout (arXiv:2509.17873v1). Their printed \(K=-8.337248699\ldots\) for the coefficient of \(x^{1/3}\) in the summatory function of \(\zeta_{\mathfrak{so}(5)}\) is inconsistent with the residue formula and with direct enumeration: the coefficient implied by \(\operatorname{Res}_{1/3}\) is
\[
K_{\mathrm{true}}=6^{1/3}\cdot 3\operatorname*{Res}_{1/3}A(s) =6^{1/3}\zeta(1/3)(1+2^{-1/3})=-3.172541351\ldots,
\]
which agrees with Wild's and Zhai's \(c'\). Their printed Proposition 2.4 at \(d=1\) also appears to omit a factor \(3\). Direct counts of \(L(Y)=\{n\le Y:\ldots\}\) to \(6\times10^{13}\) fit \(K_{\mathrm{true}}\) within \(0.0003\) and exclude the printed value by orders of magnitude. We did not use their formulas or constants.

### 8.3 Honest scope

This paper does not prove RH itself. The Riemann-hypothesis input used in Theorem 5.1 is now supplied by the external `openai/math` family-384 proof, kernel-checked in Lean 4.34.1 during Round 13 (`round13/erh-384-check.md`, build exit 0, standard axioms only). Thus the smoothed theorem (5.3) and its averaged corollary (5.5) are unconditional in RH, modulo the published Zhai/Titchmarsh polynomial-growth bounds (not formalized by family 384); the unweighted version (5.6) remains conditional on \((L_*)\), and convergence of the full explicit formula (4.6), simplicity, and non-cancellation for all zeros remain open. The \(G_2\) identity and its rational values are proved algebraically and checked numerically; the \(G_2\) counting error is conditional. The CM and class-group sections are supporting classical dictionaries.

### 8.4 Round-13 addendum (new developments, with evidence status)

The following Round-13 results sharpen or extend the picture; details and scripts are in
`round13/` and `experiments/*round13*`.

- **Scaled-zero signal detected numerically.** Triangular-smoothed residuals of the exact
  counting streams display sharp Hann-spectrum peaks at \(\gamma_j/4\) (B\(_2\), 53,069,951
  primitive seeds to \(10^{16}\)), \(\gamma_j/6\) (G\(_2\), 1,176,390 seeds to \(10^{20}\)), and
  \(\gamma_j/3\) (A\(_2\), 34,354,045 seeds to \(10^{11}\)); first-7/8 frequency errors
  \(\le0.014\) against spectrum resolutions \(0.20\)–\(0.34\), null \(p\)-values
  \(0.001\)–\(0.002\). Direct Mellin–Barnes evaluation of \(A(\rho_j/4)=\xi_{B_2}(\rho_j/4)\)
  for the first eight zeros gives nonzero values \(|A|\in[0.235,3.623]\), and the residue
  amplitudes/phases match the first five isolated peaks to \(0.1\%\)–\(3.7\%\) and
  \(<0.013\) rad. These are numerical observations, not proofs beyond Theorem 5.1.
- **Selberg-zeta cancellation.** Because \(Z_S(s)\), the modular-surface Selberg zeta,
  vanishes at \(s=\rho/2\), the products \(Z_\Delta(s)Z_S(2s)\) and \(S_R(s)Z_S(3s)\) cancel
  the scaled-zero lines and have only the simple poles \(1/3\) and \(1/5\), respectively,
  in \(\operatorname{Re}s>0\). Exact determinant values and the Laplace-pole obstruction are
  in `round13/quantum-bridge.md`.
- **New multiple-Witten rational families.** A general parity/congruence seed theorem for
  arbitrary exponent tuples gives new exact values such as
  \(P_{(3,1,1,3)}(2)=641/1859138\), \(P_{(1,3,3,1)}(2)=4847/2788707\), and the first
  degree-9 \(G_2\) seed values \(3964841/2044508216192\) and \(177887/1022254108096\); see
  `round13/multiple-zeta.md`.
- **Area–angle automorphic identities.** The \(G_2\) invariant satisfies
  \(R=-\frac{2}{3\sqrt3}\operatorname{Im}((m-n\omega)^6)\); twisted level-9 tree sums give
  \(\sum_{\text{seeds}}\chi_\pi(m-n)\cos(k\theta)N^{-u}
  =\frac12[L(u+k/2,f_{k,9})/L(2u,\chi_{-3})-1]\) for \(k\equiv3\pmod6\), with
  \(f_{3,9}=\eta(3z)^8\), plus exact non-positive-integer moment identities; see
  `round13/area-angle.md`.
- **Function-field exact model.** Over the PID coordinate ring of \(E/\mathbb F_3\),
  \(y^2=x^3+2x+2\), with \(\#E(\mathbb F_3)=1\), the primitive asymmetric Pythagorean
  pairs have rational generating function whose poles include quarter-scaled Frobenius
  eigenvalues on \(\operatorname{Re}s=1/8\) (Weil RH is a theorem); direct enumeration
  matches through area degree 14 (`round13/function-field.md`).
- **Growth correction and status.** The earlier Round-12 Mellin–Barnes claim of
  \(1-4\sigma\) growth is withdrawn (the kernel has \(\int|F|\,dy\asymp |t|^{1/2}\)); the
  corrected RH pointwise exponent is \(3/2-4\sigma\) on \((1/8,1/4]\) and \(1-2\sigma\) on
  \([1/4,1/2]\), still \(1\) at \(1/8\). Hence \((L_*)\) remains the central open problem
  (`round13/growth-attack.md`).

### 8.5 Round-14 addendum (direct non-cancellation, Selberg numerics, general function-field theorem, all-\(r\) moments)

- **Direct non-cancellation extended and corrected:** \(B_2\) values at the first 20 zeros
  give \(|A(\rho/4)|\in[0.23849,5.78775]\) (median 1.873); the Round-13 \(T=18\)
  truncation at \(j=6\)–\(8\) is corrected (`|A(\rho_8/4)|=0.44566`, corrected amplitude
  ratio 1.016). \(A_2\) gives \(|ξ_{A_2}(\rho/3)|\in[1.23821,4.87088]\) for the first 8
  zeros, predicted amplitudes matching observed lines to \(0.1\)–\(3.9\%\) and phases
  \(<0.027\) rad. \(G_2\) gives \(|ξ_{G_2}(\rho/6)|\in[0.92140,2.88357]\) for the first 8
  zeros, amplitudes matching to \(0.3\)–\(2.7\%\) for the first 6; see
  `round14/direct-noncancellation.md`.
- **Rigorous Selberg cancellation and numerics:** in \(\operatorname{Re}s>0\) the modular
  Selberg zeta has zeros at \(1\), \(1/2\pm ir_j\), \(\rho/2\) and only pole \(1/2\);
  \(Z_\Delta(s)Z_S(2s)\) and \(S_R(s)Z_S(3s)\) have only the simple poles \(1/3\) and
  \(1/5\), without simplicity/non-cancellation hypotheses. Mayer determinant values:
  \(Z_S(2/3)=-5.8551078550233162\pm9\times10^{-15}\),
  \(Z_S(3/5)=-12.823550472283024\pm3.2\times10^{-14}\); residues
  \(0.5805564918093370\pm10^{-14}\) and \(0.3176043500429796\pm3\times10^{-14}\).
- **General function-field theorem:** for \(C/\mathbb F_q\) with affine ring class number
  one, \(Z_>^{\mathrm{prim}}(x)=(1-qx^4)Z_>^{\mathrm{all}}(x)/P_C(x^4)\); all \(8g\)
  scaled Frobenius poles lie on \(\operatorname{Re}s=1/8\). Equal-degree pairs are handled,
  and for odd \(q\ge5\), \(P_C(1)\ge(\sqrt q-1)^{2g}>1\) rules out positive-genus
  class-number-one examples; see `round14/function-field-general.md`.
- **More exact structures:** degree-9 \(G_2\) multiple-Witten values at \(s=4\); all-\(r\)
  area–angle moment identities with symmetric-power support; complete twisted Gaussian
  tower (including \(\eta(4z)^2\eta(8z)^2\) and \(\eta(4z)^6\)); new primitive \(E_8\)
  Dirichlet series \(240\zeta(s)\zeta(s-3)/\zeta(2s)\) with scaled-zero poles at \(\rho/2\).
- **Growth status:** finite-range \(t\le10^4\) numerics show
  \(|A(\sigma+it)|\asymp t^{\max(0,1-4\sigma)}\) on \(0.13\le\sigma\le0.5\), far below
  the rigorous bounds, but no proof of \((L_*)\) or the mean-square (5.7) is available.
  See `round14/SUMMARY.md` for the full synthesis and corrections.

### 8.6 Round-15 addendum (inverse theorem, root-lattice family, \(A_2\) tower, sharp-growth barrier)

- **Function-field inverse theorem and uniqueness:** primitive Pythagorean counts recover
  \(P_C(y)=(1-qy)Z_>^{\mathrm{all}}(x)/Z_>^{\mathrm{prim}}(x)|_{y=x^4}\), and elementary
  bounds prove no genus \(g\ge2\) curve over \(\mathbb F_3\) has \(\#\mathrm{Jac}(C)(\mathbb F_3)=1\);
  exhaustive searches over all 531,441 normalized plane quartics and 19,683 genus-4
  hyperelliptic models find no \(h=1\). The \(\mathbb F_3\) elliptic example is therefore
  the unique positive-genus class-number-one realization in this framework.
- **Root-lattice primitive theta zetas:** \(Z_L^{\mathrm{prim}}=Z_L/\zeta(2s)\) for even
  lattices, with explicit theta and primitive formulas for \(A_2,D_4,E_6,E_7,E_8\) and
  universal \(Z_L^{\mathrm{prim}}(0)=2\). For \(E_8\),
  \(r_{\mathrm{prim}}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\), summatory main constant
  \(6300/\pi^4\), and vertical growth \(t^{7/2+o(1)}\) blocks sharp unweighted
  \(O(X^{1/4+\varepsilon})\) (Perron exponent \(19/6\)).
- **\(A_2\) cubic tower:** general seed theorem \(P_p=W_p/\zeta(Ds)\), verified through
  \(n\le60{,}000\); an absence of prime-index \(\sigma\)-self-similarity for \(A_2\)
  (determinant-square obstruction); exact primitive values
  \(133/2073,2062/131601,4617899/1181820455,5048515654/5169504765603\); weight-8 multiple
  values in \(\langle\pi^8,\pi^2\zeta(3)^2,\zeta(3)\zeta(5),\zeta(3,5)\rangle\); rational
  seed sums at \(s=1\); and \(Z_{\mathrm{prim}}(0)=-2/3,\ Z_{\mathrm{prim}}'(0)=0\).
- **Special values and Selberg/Maass structure:** \(P_0(-1)=4\pi G/(9\zeta(3))\),
  \(P_0(-2)=\pi^2\zeta(3)/(15\zeta(5))\), \(\operatorname{Re}Z_G(-2,4;0)=\frac1{256}+
  \frac{\Gamma(1/4)^{16}}{3145728\pi^8}\); the canonical quotient
  \(N_d(s)=Z_S(ds)/[(s-1/d)\zeta(2ds)]\) isolates rescaled Maass zeros; derivatives and
  residues of \(Z_S\) computed, and the Gaussian Selberg trace formula validated to
  \(1.5\times10^{-11}\).
- **Universal sharp-growth barrier:** sharp unweighted \(O(X^{1/(2d)+\varepsilon})\) needs
  subpolynomial growth on shrinking lines or mean-square (5.7); signed Euler benchmarks
  \(\zeta(2ds)/\zeta(ds)\) and \(\zeta(ks)/\zeta(ds)\) (\(d\le k<2d\)) are proved under
  verified RH/384, while no nontrivial nonnegative quotient \(\prod\zeta(k_i s)/\zeta(ds)\)
  with all \(k_i\ge d\) exists. Round-14 growth extrapolations above \(t=10^4\) are
  cutoff artifacts; the robust range still lies far below Zhai, and mean-square at
  \(\sigma=1/4\) through \(T=500\) is consistent with \(T\log T\). See `round15/SUMMARY.md`.

### 8.7 Round-16 addendum (class-group inverse, cusp waves, Maass spectrum, converse polarity, Lean)

- **Twisted class-group inverse theorem:** for affine curves with nontrivial class group,
  the correct convolution is `Q_k = Σ_l ζ_l(x^4) P_{k-l}` and the primitive generating
  function is
  \[
  P_0(x)=\frac1h\sum_\chi \frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
  \]
  The naive scalar quotient fails (e.g. coefficient `-27` at height 13 for the `F_3`
  elliptic curve). Verified for `F_3`/`F_5` elliptic curves with `h=3,4,5` and a
  genus-2 curve over `F_3` with `Cl=C2×C2`, recovering both nontrivial class-group
  L-polynomials and Frobenius eigenvalues.
- **Primitive cusp-form quotients:** `Z_{f,d}=L(s,f)/ζ(ds)` has no main pole; poles at
  `ρ/d`, residue `L(ρ/d,f)/(dζ'(ρ))`, `Z_{f,d}(0)=-2L(0,f)`. Smoothed theorem with
  explicit convexity/Lindelöf exponents; numerical spectra for `Δ, 32.2.a.a, 9.4.a.a`
  up to `10^7` show `γ_j/d` peaks for `d=2`, first 3 resolved at `d=4`; all 36 tested
  `L(ρ_j/d,f)` values are nonzero and match residue amplitudes/phases.
- **Rescaled Maass spectrum:** `P_d=1/N_d` has poles at `1/(2d)±ir_j/d`; Landau's theorem
  forbids a nonnegative ordinary Dirichlet series, but
  `Q_d=ζ(2ds)/Z_S(ds)=ζ(2ds)∏_{k≥0}R(ds+k)` has a positive generalized closed-geodesic
  expansion with Maass oscillations `X^{1/(2d)}e^{±ir_j log X/d}` and explicit residues.
  First four Maass residues computed; `p(5)=2` correction reduces the trace-formula
  residual to `~1.4e-12`.
- **Relation-module conjecture refuted at `D=6`:** the ten `W_p(2)` satisfy an extra
  homogeneous relation with vector `[3536,-369,-442,-369,1360,0,-600,2637,-899,0]`
  (residual `4.3e-46`), not generated by partial-fraction + parity; exact ranks `D=4..12`
  computed. A₂/Tornheim weights 9–12 classified; new `G₂` degree-15/18 values; rank-3
  obstruction (A₃/B₃/C₃ determinant `±c³`) excludes prime determinants 2,3.
- **Converse polarity theorem:** if `P(X)=cX^{1/2}-c'X^{1/3}+O(X^θ)`, then
  `ord_{ρ/4}A ≥ ord_ρ ζ` for zeros with `Re ρ>4θ`; an error exponent `<1/8` would force
  `A(ρ/4)=0` at all such zeros. With verified RH and numerical non-cancellation at the
  first zero, `1/8` is numerically sharp. Multiplicity-safe zero-sum formula with
  remainder `O_w(X^{-1/6})` given in `round16/wildcard-converses.md`.
- **Mean-square at `σ=1/4`:** no proof yet; reduced to a signed additive-energy estimate.
  Perron implication: mean-square exponent `p` at `σ0=1/4` gives unweighted exponent
  `(p-1+2σ0)/(p+1)`; `p=1+ε` gives `O(X^{1/4+ε})`. Proved weighted Plancherel identity
  giving `I(T)=o(T^2)`; NUFFT through `T≈1.4×10^4` fits `F(T)≈2.91T log T−9.0T`.
- **Standalone Lean project** `~/newmath/lean/rational-scale/` formalizes the seed
  splitting identities and exact rational values (`Z_Δ(2)=1/34`, `P_L(2)=13/4146`,
  `P_S(2)=29/4146`, `S_R(2)=115/1614176`, degree-9 `G₂` values), build exit 0, no `sorry`.
  See `round16/SUMMARY.md` for complete details and corrections.

## 9. Open problems

1. **Close \((L_*)\) or prove the unweighted bound.** Prove \(|A(1/8+\delta+it)|\ll |t|^\eta\) (or its mean-square form (5.7)) for arbitrarily small \(\delta,\eta>0\). This is a subconvexity-type problem for partial sums of the area coefficients; neither meromorphic continuation nor Zhai's bound suffices. Equivalently, prove \(P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/8+\varepsilon})\) unconditionally (the RH input is supplied by family 384; see `round13/growth-attack.md` for the corrected best pointwise bounds). A realistic intermediate target is boundedness/mean-square at \(\sigma=1/4\) (Round-15 numerics support \(T\log T\)), which would give unweighted \(O(X^{1/4+\varepsilon})\) and match Wild's exponent without log.
2. **Non-cancellation and the explicit formula.** Prove \(A(\rho/4)\ne0\) for all nontrivial zeros \(\rho\), control \(1/\zeta'(\rho)\), and establish convergence of the zero sum and the log-periodic series in (4.6). Round 14 checked numerically that \(A(\rho_j/4)\ne0\) for \(j\le20\), and Round 15 extends the same verification to \(\xi_{A_2}(\rho/3)\) and \(\xi_{G_2}(\rho/6)\) for the first 8 zeros with matching amplitudes/phases; this is not a proof. Even the \(O(X^{-1/3})\) tail requires care at negative arguments where \(\xi_{B_2}(-2n)=0\) cancels trivial-zero poles.
3. **\(G_2\) and \(A_2\) non-cancellation and unweighted theory.** Direct first-zero values are now computed numerically in Round 15; remaining tasks are to prove non-cancellation for all zeros, justify the residue at \(1/5\) and the \(k/5\) family without relying on the preprint's Conjecture 5.6, and extend the smoothed \(G_2\) theorem to a full counting theorem. The Selberg-zeta cancellation statement is rigorous in `round15/selberg-2.md`, where the full divisor and Maass-isolating quotient \(N_d\) are analyzed.
4. **Formalization.** The \(G_2\) `RootInvariants` instance lives in `~/newmath/lean/catalog-additions/Algebra/WittenZetaG2Instance.lean`, and the standalone `~/newmath/lean/rational-scale/` project now formalizes the seed-splitting solver, root-product scaling, and exact rational values (`Z_Δ(2)=1/34`, `P_L,P_S`, `S_R(2)`, degree-9 G₂) with no `sorry`. Remaining formalization targets: arbitrary exponent tuples, the class-group convolution/character formula, and the function-field reconstruction; analytic continuation and zero-sum theorems remain far beyond current scope.
5. **Further invariants and root systems.** The \(F_L,F_S\) multiple \(B_2\) invariants suggest searching for higher-rank root-system realizations; two-variable triangle families do not appear to produce \(D_4\) or \(F_4\) Witten zetas, but finite negative scans are not proofs. For generic quartic forms \(m^4+n^4\), even meromorphic continuation to \(\operatorname{Re}s>1/8\) is open.
6. **Individual zero frequencies (now detected numerically).** Round 13 isolated peaks at \(\gamma_j/4,\gamma_j/6,\gamma_j/3\) for \(B_2,G_2,A_2\) and checked the residue amplitudes/phases for the first five \(B_2\) zeros; the remaining task is a rigorous frequency-domain explicit formula (the \((L_*)\)/convergence problem) and larger-scale checks including higher zeros.
7. **Consequences and limits of the verified 2026 ERH input.** Family 384 has now been kernel-checked in Lean 4.34.1 (standard axioms), removing the RH hypothesis from (5.3) and locating all scaled zeros on \(\operatorname{Re}s=1/8\). It gives no effective zero-free region, no multiplicity/derivative control, and no formalization of Zhai/Titchmarsh growth; \((L_*)\) and the continuation/growth of the all-points zeta remain the analytic obstruction.

## References

1. W. G. Nowak, *Primitive lattice points in starlike planar sets*, Pacific J. Math. **179** (1997), 163–173. https://msp.org/pjm/1997/179-1/pjm-v179-n1-p08-p.pdf
2. W. G. Nowak, *Primitive lattice points inside an ellipse*, Czechoslovak Math. J. **55** (2005), 519–530. https://arxiv.org/pdf/math/0307279
3. M. N. Huxley and W. G. Nowak, *Primitive lattice points in convex planar domains*, Acta Arith. **76** (1996), 271–283. https://doi.org/10.4064/aa-76-3-271-283
4. W. Müller, W. G. Nowak and G. Menzer (1988), earlier RH bound \(X^{127/560+\varepsilon}\) for primitive lattice counts; scanned copy at https://labmath.uqam.ca/~annales/volumes/12-2/PDF/263-273.pdf
5. J. Lambek and L. Moser, Pacific J. Math. **5** (1955), 73–83. https://msp.org/pjm/1955/5-1/pjm-v5-n1-p07-p.pdf
6. W. Wild, Pacific J. Math. **5** (1955), 85–91. https://doi.org/10.2140/pjm.1955.5.85
7. W. Zhai, Acta Arith. **105** (2002), 387–403. https://impan.pl/shop/en/publication/transaction/download/product/83882
8. E. Witten, *On quantum gauge theories in two dimensions*, Comm. Math. Phys. **141** (1991), 153–209.
9. D. Zagier, *Values of zeta functions and their applications*, in First European Congress of Mathematics, Vol. II (1994).
10. Y. Komori, K. Matsumoto and H. Tsumura, *The Theory of Zeta-Functions of Root Systems*, Springer (2023); and papers I–IV, including *On Witten multiple zeta-functions associated with semisimple Lie algebras*; for \(G_2\) special values see arXiv:0907.0972.
11. K. C. Au, arXiv:2412.17196 (v3/v4). https://arxiv.org/abs/2412.17196
12. K. C. Au and T. Onodera, arXiv:2609.20740. https://arxiv.org/abs/2609.20740
13. J. Matuzas, arXiv:2607.12728v4 (preprint; discloses AI assistance). https://arxiv.org/abs/2607.12728
14. J. Matuzas, arXiv:2608.16363v1 (preprint; discloses AI assistance). https://arxiv.org/abs/2608.16363
15. J. Bridges, B. Brindle, K. Bringmann and G. Franke, arXiv:2303.11864. https://arxiv.org/abs/2303.11864
16. S. Essouabri, Ann. Inst. Fourier **47** (1997), 429–483.
17. T. Nayak, M. Meher and S. Rout, arXiv:2509.17873v1 (preprint). https://arxiv.org/abs/2509.17873
18. F. Berggren, *Pythagorean triangles* (1934); F. J. M. Barning (1963); A. Hall (1970): the ternary tree of primitive Pythagorean triples.
19. N. Zimhoni, *A forest of Eisensteinian triangles*, Amer. Math. Monthly (2020), arXiv:1904.11782.
20. M. Baake, notes on primitive lattice/ideal zeta functions, arXiv:1709.07317. https://arxiv.org/pdf/1709.07317v1
21. E. Peyre, survey on height zeta functions, https://www-fourier.univ-grenoble-alpes.fr/~peyre/publications/textes/universal.pdf
22. A. Chambert-Loir and Y. Tschinkel, paper on height zeta functions, https://webusers.imj-prg.fr/~antoine.chambert-loir/publications/papers/pbhecvg1.pdf
23. T. Shintani, Shintani zeta functions and content decomposition; see https://people.math.sc.edu/thornef/shintani-proceedings-final.pdf and https://www.ms.u-tokyo.ac.jp/journal/pdf/jms120206.pdf
24. LMFDB newforms: `4.5.b.a`, https://lmfdb.org/ModularForm/GL2/Q/holomorphic/4/5/b/a/; `3.7.b.a`, https://lmfdb.org/ModularForm/GL2/Q/holomorphic/3/7/b/a/; `47.1.b.a`, https://lmfdb.org/ModularForm/GL2/Q/holomorphic/47/1/b/a/
25. T. A. Hulse, C. I. Kuan, D. Lowry-Duda and A. Walker, *Arithmetic progressions of squares and multiple Dirichlet series*, Math. Z. **307** (2024), arXiv:2007.14324.
26. `openai/math` repository, family 384, *The extended Riemann hypothesis for Dedekind zeta functions* (December 2026; snapshot commit `0364b3e06d1c3b91010358658966a9ae79491f15`); kernel-checked in Lean 4.34.1 in Round 13, see `round13/erh-384-check.md`. https://github.com/openai/math
