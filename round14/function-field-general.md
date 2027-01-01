# Pythagorean area zeta functions on affine curves over finite fields

> **Update (Round 15, `round15/function-field-2.md`):** the inverse theorem now recovers
> `P_C(y)` from primitive counts (`H_0≤11g+3`), and an elementary bound proves no genus
> `g≥2` curve over `F_3` has `h=1`; the genus-2/3 searches here are superseded by that
> proof/uniqueness of the `F_3` elliptic example. The all-pair theorem is also tightened.

**Round 14 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round14_general.py`; output: `../experiments/output_round14_general.txt`. All files under `~/newmath`; `~/lean` untouched.

## 0. Abstract

Let \(C/\mathbb F_q\) be a smooth projective curve of genus \(g\), let \(\infty\in C(\mathbb F_q)\) be a rational point with \(\#\mathrm{Jac}(C)(\mathbb F_q)=1\), and let \(A=\Gamma(C\setminus\{\infty\},\mathcal O)\) be the affine coordinate ring. Then \(A\) is a PID with units \(\mathbb F_q^\times\). For a Pythagorean seed \((m,n)\) in \(A\), define its area height \(H(m,n)=\deg(mn(m^2-n^2))\), where \(\deg f=-\mathrm{ord}_\infty(f)\) is the pole order at \(\infty\). We prove: (i) for \(\deg m>\deg n\) the all-pair and primitive generating functions are rational; the primitive series is \(Z_{\rm prim}(x)=Z_{\rm all}(x)/\zeta_A(4s)\) with \(x=q^{-s}\), and its poles split into universal geometric poles at \(\Re s=\frac12,\frac13\), a zero at \(\Re s=\frac14\), and \(8g\) scaled Frobenius poles on \(\Re s=\frac18\); (ii) the equal-degree and symmetric/all-pair generating functions are also rational, with the same pole radii; over \(\mathbb F_3\) the equal-degree series is exactly \(2Z_{>}\) and the symmetric ordered series is \(4Z_{>}\); (iii) the F\(_3\) elliptic example is verified directly at heights \(6\le h\le15\), including equal-degree pairs; (iv) class number one is impossible for every positive genus over odd \(q\ge5\), and an exhaustive search over \({\mathbb F}_3\) finds no genus-2 or hyperelliptic genus-3 class-number-one curve. Prior art exists for height zeta functions over function fields and for polynomial Pythagorean triples, but not for this area-height coordinate-ring model and its \(P_C(x^4)\) scaled-pole factorization.

## 1. Setup, zeta function, and the role of class number

Let \(C/\mathbb F_q\) have genus \(g\), \(q\) odd, \(\infty\in C(\mathbb F_q)\), and \(A=H^0(C\setminus\{\infty\},\mathcal O)\). For \(0\ne f\in A\), set \(\deg f=-\mathrm{ord}_\infty(f)=\sum_{P\ne\infty}\mathrm{ord}_P(f)\ge0\); this is additive: \(\deg(fg)=\deg f+\deg g\), \(\deg(uf)=\deg f\) for \(u\in A^\times=\mathbb F_q^\times\), and \(\deg f>0\) for nonconstant \(f\). For \(f\in A\), \(N((f))=q^{\deg f}\). Let \(P_C(T)=\prod_{i=1}^{2g}(1-\alpha_iT)\) be the numerator of the curve zeta function, so \(\zeta_C(s)=P_C(x)/[(1-x)(1-qx)]\), \(x=q^{-s}\), and \(|\alpha_i|=q^{1/2}\) (Weil RH). Removing \(\infty\) removes its Euler factor, hence
\[
 \zeta_A(s):=\sum_{\mathfrak a\subseteq A}N(\mathfrak a)^{-s}
 =\zeta_C(s)(1-x)=\frac{P_C(x)}{1-qx};\qquad
 \zeta_A(s)=\frac{P_C(x)}{(1-x)(1-qx)}\prod_{P\in S}(1-x^{\deg P})
 \tag{1.1}
\]
in general for \(S\ni\infty\) (for \(r\) rational points in \(S\), the factor is \(P_C(x)(1-x)^{r-1}/(1-qx)\)). The class group of \(A\) is \(\mathrm{Pic}(A)\cong\mathrm{Pic}^0(C)(\mathbb F_q)=\mathrm{Jac}(C)(\mathbb F_q)\), of order
\[
 h:=\#\mathrm{Pic}(A)=\#\mathrm{Jac}(C)(\mathbb F_q)=P_C(1)=\prod_{i=1}^{2g}(1-\alpha_i).
 \tag{1.2}
\]
Thus \(A\) is a PID iff \(h=1\); then \(A^\times=\mathbb F_q^\times\) has size \(w=q-1\). Assume \(h=1\), and let
\[
 a_n:=\#\{f\in A\setminus\{0\}:\deg f=n\}/\mathbb F_q^\times=[x^n]\zeta_A(s)
 =\#\{\text{principal ideals }(f)\text{ of norm }q^n\}.
 \tag{1.3}
\]
By (1.2) and the functional equation \(P_C(x)=q^g x^{2g}P_C(1/(qx))\), \(P_C(1/q)=q^{-g}\), so
\[
 a_n=q^{n-g}\quad(n\ge 2g),\qquad a_0=1,\qquad a_1=0\ \ (g\ge1).
 \tag{1.4}
\]
For \(h>1\), \([x^n]\zeta_A(s)\) counts all ideals, not principal elements; the gcd of a pair is an ideal class rather than always a principal divisor, and the single factor \(\zeta_A(4s)\) below must be replaced by a class-group convolution/partial-zeta sum. This is exactly where \(h=1\) is used.

## 2. General theorem: asymmetric primitive pairs

Count pairs modulo independent unit scalings \(([m],[n])\in(A/\mathbb F_q^\times)^2\), the convention of round 13. (The relation to diagonal-unit orbits for \(q>3\) is noted in §3.)

**Theorem 1 (general asymmetric area generating function).** Let \(C/\mathbb F_q\), \(\infty\), \(A\) be as above with \(h=P_C(1)=1\), \(g\ge0\), \(M=2g\), and \(C_0=q^{-g}\). Let \(\gcd(m,n)=1\) mean gcd is a unit. Then
\[
 Z_>^{\rm all}(x):=\sum_{\deg m=a>\deg n=b\ge0}a_a a_b\,x^{3a+b},\qquad
 Z_>^{\rm prim}(x):=\sum_{\substack{\deg m>\deg n\ge0\\ \gcd(m,n)=1}}x^{a+b+2a}
 =\frac{Z_>^{\rm all}(x)}{\zeta_A(4s)}=\frac{(1-qx^4)Z_>^{\rm all}(x)}{P_C(x^4)}.
 \tag{2.1}
\]
Both are rational functions of \(x\). Explicitly, with \(a_n=q^{-g}q^n\) for \(n\ge M\),
\[
 Z_>^{\rm all}(x)=
 \sum_{b=0}^{M-1}a_b x^b\!\left(\sum_{a=b+1}^{M-1}a_a x^{3a}
   +\frac{q^{-g}(q x^3)^M}{1-qx^3}\right)
 +\frac{q^{-2g}q\,x^3(q^2x^4)^M}{(1-qx^3)(1-q^2x^4)}.
 \tag{2.2}
\]
Thus \(Z_>^{\rm all}\) has denominator dividing \((1-qx^3)(1-q^2x^4)\), and \(Z_>^{\rm prim}\) has denominator dividing \((1-qx^3)(1-q^2x^4)P_C(x^4)\).

*Proof.* If \(a>b\), then \(\mathrm{ord}_\infty(m^2)=2a\ne2b=\mathrm{ord}_\infty(n^2)\), so \(\deg(m^2-n^2)=2a\): no leading cancellation occurs. Hence \(H(m,n)=\deg(mn)+\deg(m^2-n^2)=a+b+2a=3a+b\). Because \(A\) is a PID, every nonzero pair has a unique gcd class \(g\pmod{\mathbb F_q^\times}\) with \((m,n)=(gm_0,gn_0)\) up to units and \(\gcd(m_0,n_0)=1\). Since \(H\) is homogeneous of degree 4, \(H(gm_0,gn_0)=H(m_0,n_0)+4\deg g\); also \(a>b\) is preserved. Summing over \(g\) gives \(Z_>^{\rm all}(x)=(\sum_{c\ge0}a_c x^{4c})Z_>^{\rm prim}(x) =\zeta_A(4s)Z_>^{\rm prim}(x)\), proving (2.1). Formula (2.2) is the geometric summation of \(\sum_{a>b}a_a a_b x^{3a+b}\): for \(b<M\) split \(a\) at \(M\); for \(b\ge M\) sum \(\sum_{a>b}q^{a+b}x^{3a+b}\) to get the last term. ∎

**Poles, scaled Frobenius eigenvalues, and exact exponential sums.** In \(x=q^{-s}\),
\[
\begin{array}{c|c|c}
\text{factor} & |x|,\ \Re s & \text{role}\\ \hline
1-qx^3 & |x|=q^{-1/3},\ \Re s=1/3 & \text{geometric pole (period 3)}\\
1-q^2x^4 & |x|=q^{-1/2},\ \Re s=1/2 & \text{geometric leading pole (period 4)}\\
1-qx^4 & |x|=q^{-1/4},\ \Re s=1/4 & \text{zero of }1/\zeta_A(4s)\\
P_C(x^4)=\prod_i(1-\alpha_i x^4) & |x|=q^{-1/8},\ \Re s=1/8 & \text{scaled Frobenius poles}
\end{array}
\tag{2.3}
\]

The \(P_C(x^4)\)-roots are \(x=\beta_{i,k}\) with \(\beta_{i,k}^4=\alpha_i^{-1}\), \(k=0,1,2,3\); there are \(8g\) of them with multiplicity, each simple if \(P_C\) is squarefree. By Weil, \(|\alpha_i|=q^{1/2}\), so \(|\beta_{i,k}|=q^{-1/8}\), i.e. \(\Re s=1/8\). For simple poles, partial fractions give an exact finite sum for \(c_h=[x^h]Z_>^{\rm prim}\):
\[
 c_h=\sum_{\beta\in\mathcal S}\gamma_\beta\,\beta^{-h}
 =\sum_{i=1}^{2g}\sum_{k=0}^{3}\gamma_{i,k}\,(\alpha_i^{1/4}\zeta_4^{-k})^h
   +\text{(terms from }1-qx^3,1-q^2x^4\text{)},
 \tag{2.4}
\]
with \(\zeta_4=i\). In \(s\)-language the scaled poles sit at \(s=\frac18-\frac{i}{\log q}(\frac14\arg\alpha_i+\frac{\pi k}{2})+\frac{2\pi i m}{\log q}\), on \(\Re s=1/8\), with frequencies generated by Frobenius angles divided by 4. For \(N_>(H):=\sum_{h\le H}c_h\),
\[
 N_>(H)=P_{1/2}(H)\,q^{H/2}+P_{1/3}(H)\,q^{H/3}+O(q^{H/8+\varepsilon})
 \qquad(\forall\varepsilon>0),
 \tag{2.5}
\]
where \(P_{1/2},P_{1/3}\) are periodic/quasi-polynomial of periods \(4,3\), and the error is exactly the Frobenius sum of size \(q^{H/8}\) (with a polynomial factor if \(P_C\) has repeated roots). This proves the mechanism unconditionally over \(\mathbb F_q\): function-field RH gives weight \(1/2\), and the height degree \(4\) divides it to \(1/8\). The exponent is independent of \(g\); genus only multiplies the number of scaled poles.

## 3. Equal-degree pairs and all symmetric pairs

Now allow \(\deg m=\deg n=a\). Leading terms can cancel: if leading coefficients satisfy \(c_m^2\ne c_n^2\), then \(\deg(m^2-n^2)=2a\), while if \(c_m=\pm c_n\), one factor \(m\mp n\) drops degree. Put \(H(m,n)=2a+\deg(m^2-n^2)\); the area-zero pairs \(m=\pm n\) are excluded.

**Theorem 2 (equal-degree and symmetric series).** With the same hypotheses as Theorem 1, let \(Z_{=}^{\rm all,norm}(x)\) be the generating function of actual ordered pairs of nonzero elements of equal degree with \(m\ne\pm n\), divided by \((q-1)^2\). Then
\[
 Z_{=}^{\rm all,norm}(x)
 =\sum_{a\ge0}\frac{q-3}{q-1}a_a^2x^{4a}
  +2\sum_{a\ge1}a_a x^{3a}\Big(\sum_{d=0}^{a-1}a_d x^d\Big).
 \tag{3.1}
\]
(The \(a=0\) term is the height-0 constant-seed term; drop it if only positive-height seeds are wanted.) It is rational; its denominator divides \((1-qx^3)(1-q^2x^4)\), and
\[
 Z_{=}^{\rm prim,norm}(x)=\frac{Z_{=}^{\rm all,norm}(x)}{\zeta_A(4s)},\qquad
 Z_{\rm all\ pairs}^{\rm all,norm}=2Z_>^{\rm all}+Z_{=}^{\rm all,norm},\qquad
 Z_{\rm all\ pairs}^{\rm prim,norm}=\frac{2Z_>^{\rm all}+Z_{=}^{\rm all,norm}}{\zeta_A(4s)}.
 \tag{3.2}
\]
The same four pole classes (2.3) occur, with possible cancellations in the numerator.

*Proof.* Fix \(n\) of degree \(a\); there are \((q-1)a_a\) choices of actual \(n\). If \(m\) has leading coefficient \(c_m\) with \(c_m^2\ne c_n^2\), there are \(q-3\) choices of \(c_m\), each with \(q^{\ell(a-1)}\) elements (\(q^{\ell(a-1)}=a_a\) when \(a_a>0\)), giving height \(4a\); the normalized total is \(\frac{q-3}{q-1}a_a^2\). If \(c_m=\pm c_n\), write \(m=\pm n+\delta\) with \(0\ne\delta\in L((a-1)\infty)\); if \(\deg\delta=d\le a-1\), then \(m^2-n^2=\pm2n\delta+\delta^2\) has degree \(a+d\), so the height is \(2a+(a+d)=3a+d\). There are two signs and \((q-1)a_d\) choices of \(\delta\) at each \(d\), giving \(2a_a a_d\) normalized. Collecting gives (3.1). Formula (3.2) follows because common scaling by a gcd \(g\) preserves \(\deg m=\deg n\) and shifts \(H\) by \(4\deg g\); rationality follows by splitting at \(a\ge M=2g\) and summing geometric series. ∎

**Remark (round-13 edge cases fixed).** (a) For \(q>3\), equal-degree height is *not* invariant under independent unit scalings \(m\mapsto um\), because \(u^2\ne1\) can change cancellation; hence (3.1) is stated for actual ordered pairs divided by \((q-1)^2\), while diagonal-unit orbits are \((q-1)\) times this. For \(q=3\), \(u^2=1\), so the heights agree, and \(q-3=0\); therefore (3.1) reduces to \(2\sum_{a>d\ge0}a_a a_dx^{3a+d}=2Z_>^{\rm all}\), and \(Z_{\rm all\ pairs}=4Z_>^{\rm all}=2Z_>^{\rm all}+Z_{=}^{\rm all}\) for every genus over \(\mathbb F_3\). (b) The asymmetric series includes \(b=0\) (constant \(n\)), and \(a_1=0\) for \(g\ge1\); round 13's \(h=14\) was merely the first primitive deviation, while \(h=15\) also occurs (from \(a=5,b=0\) and, in the equal-degree part, \(a=4,d=3\) and \(a=5,d=0\)).

**Explicit \(\mathbb F_3\) elliptic example.** For \(E:y^2=x^3+2x+2\), \(\#E(\mathbb F_3)=1\), \(P_E(T)=1-3T+3T^2\), \(\zeta_A(s)=(1-3x+3x^2)/(1-3x)\), and \(a_0=1,a_1=0,a_n=3^{n-1}\) (\(n\ge2\)). With \(h\) the area degree:
\[
\begin{aligned}
 Z_>^{\rm all}(x)&=\frac{3x^6(1-9x^4+9x^5)}{(1-9x^4)(1-3x^3)},&
 Z_>^{\rm prim}(x)&=\frac{3x^6(1-9x^4+9x^5)(1-3x^4)}
 {(1-9x^4)(1-3x^3)(1-3x^4+3x^8)},\\
 Z_=^{\rm all,norm}(x)&=2Z_>^{\rm all}(x),&
 Z_=^{\rm prim,norm}(x)&=2Z_>^{\rm prim}(x),\\
 Z_{\rm sym}^{\rm all,norm}(x)&=4Z_>^{\rm all}(x),&
 Z_{\rm sym}^{\rm prim,norm}(x)&=4Z_>^{\rm prim}(x).
\end{aligned}
\tag{3.3}
\]

Direct enumeration of the actual ring \(A\) (Riemann–Roch bases \(x^i,x^jy\); element counts \(2,0,6,18,54,162\) of degrees \(0,\dots,5\); coprimality checked at all affine closed points of degree \(\le\min(\deg m,\deg n)\) over \(\mathbb F_9,\mathbb F_{27},\mathbb F_{81}\)) gives:
\[
\begin{array}{c|rrrrrr}
 h&6&9&11&12&14&15\\ \hline
 Z_>^{\rm all}&3&9&27&27&81&324\\
 Z_>^{\rm prim}&3&9&27&27&72&324\\
 Z_=^{\rm all,norm}&6&18&54&54&162&648\\
 Z_=^{\rm prim,norm}&6&18&54&54&144&648\\
 Z_{\rm sym}^{\rm all,norm}&12&36&108&108&324&1296\\
 Z_{\rm sym}^{\rm prim,norm}&12&36&108&108&288&1296
\end{array}
\tag{3.4}
\]

Every entry matches (3.3); at \(h=14\) the primitive deficiency is \(81-72=9=3\cdot3\) (a primitive height-6 pair times a degree-2 common divisor), matching \(\zeta_A(4s)\). Thus equal-degree and symmetric formulations preserve rationality and all pole locations; only the numerator changes.

## 4. Higher genus / other \(q\): search and obstruction

For \(g\ge1\), \(h=\prod_{i=1}^{2g}|1-\alpha_i|\); pairing \(\alpha_i\) with \(\bar\alpha_i\) and using \(|\alpha_i|=\sqrt q\),
\[
 h=P_C(1)=\prod_{j=1}^{g}|1-\alpha_j|^2\ge(\sqrt q-1)^{2g}.
 \tag{4.1}
\]
For every odd \(q\ge5\) this is \(>1\). Hence **no positive-genus curve over \(\mathbb F_q\), \(q\ge5\), has class number one**; in particular \(q=5\) genus 1 with \(\#E(\mathbb F_5)=1\) is impossible (also directly \(\#E(\mathbb F_5)\ge5+1-2\sqrt5>2\)). The only possible odd \(q\) is \(q=3\).

Over \(\mathbb F_3\), genus 1 succeeds: among the six smooth short Weierstrass curves \(y^2=x^3+ax+b\), \(\#E(\mathbb F_3)=1\) holds exactly for \(a=2,b=2\), the curve above. For genus 2 over \(\mathbb F_3\) we exhaustively checked all \(162\) smooth monic degree-5 hyperelliptic models \(y^2=f_5(x)\) (odd degree gives one rational point at infinity); this covers every genus-2 curve with a rational Weierstrass point. If a genus-2 curve had \(h=1\) and a rational point, it would have at most one rational point (two distinct ones would give a degree-1 function, impossible), and the hyperelliptic involution would have to fix it, so it is Weierstrass. Computing \(P_C(T)\) from \(N_1,N_2\) via Newton identities: no curve has \(h=1\); the minimum is \(h=7\). For comparison, \(q=5\) (2500 smooth models, min \(h=17\)) and \(q=7\) (14406 models, min \(h=34\)) show no \(h=1\), consistent with (4.1). As an extra check, all 1458 smooth monic degree-7 hyperelliptic genus-3 models over \(\mathbb F_3\) (78 with \(N_1=1\)) were tested using \(N_1,N_2,N_3\): none has \(h=1\). Non-hyperelliptic genus-3 curves were not searched. Thus no higher-genus example was found; the obstruction (4.1) rules out all \(q\ge5\), and the only verified class-number-one model remains the genus-1 curve over \(\mathbb F_3\), whose element sequence and generating functions are verified directly in (3.4).

## 5. Literature check and novelty

Searches (Dec 2026) for "Pythagorean triples over function fields", "Pythagorean triples coordinate ring curve zeta", and "primitive lattice points over function fields" found:
- **Function-field height zeta functions:** Schanuel's theorem was extended to global function fields by DiPippo and Wan (independently, 1990/1992); see also Serre and Thunder–Widmer, *Counting points of fixed degree and given height over function fields* (2011). Rationality of height zeta functions, exact Frobenius exponential sums, \(J_K=P_C(1)\), and \(1/\zeta_K(n+1)\) are standard there; (2.4)–(2.5) apply that circle of ideas to the quartic area height.
- **Polynomial Pythagorean triples:** *A polynomial analogue of Berggren's theorem on Pythagorean triples* (arXiv:2310.02144, 2023) parametrizes primitive Pythagorean triples in \(K[t]\) and studies \(\max(\deg x,\deg y,\deg z)\), not coordinate rings of general curves or area-height zeta.
- **Primitive lattice points / Möbius scaling:** \(Z_{\rm all}=\zeta(4s)Z_{\rm prim}\) and the \(d=4\) Shintani content analogue are classical in number-theory settings (Nowak, Huxley–Nowak, Shintani; round 11). The new point is the fully proved function-field realization with \(P_C(x^4)\), where Weil's theorem replaces RH and scaled poles are literal Frobenius eigenvalues.

**Verdict.** No prior reference was found combining Pythagorean area heights on affine coordinate rings of curves with the Dedekind zeta factor \(\zeta_A(4s)\) and the \(P_C(x^4)\) scaled Frobenius poles on \(\Re s=1/8\). The ingredients are standard (Dedekind zeta of a PID affine curve, Weil RH, gcd/Möbius inversion, rational height zetas over function fields), so the contribution is a sharp structural toy theorem/packaging rather than a new analytic method. The equal-degree analysis, the \(\mathbb F_3\) direct verification through height 15, and the class-number-one obstruction (4.1) are self-contained and checked by script.
