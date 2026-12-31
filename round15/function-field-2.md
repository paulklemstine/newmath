# Pythagorean area heights over function fields II: inverse reconstruction, all pairs, and class-number-one searches
**Round 15 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round15_ff.py`;
output: `../experiments/output_round15_ff.txt`. All files under `~/newmath`; `~/lean` untouched.
## 0. Verdict
For a smooth projective curve \(C/\mathbb F_q\) (\(q\) odd) with a rational point \(\infty\),
\(A=\Gamma(C\setminus\{\infty\},\mathcal O)\), \(h=\#\mathrm{Jac}(C)(\mathbb F_q)=P_C(1)=1\),
and \(x=q^{-s}\), the Pythagorean identity gives
\[
 P_C(x^4)\,Z_>^{\rm prim}(x)=(1-qx^4)\,Z_>^{\rm all}(x). \tag{0.1}
\]
Thus, once the ring invariants \(a_n=[x^n]\zeta_A(s)\) are known, the primitive height counts
determine \(P_C\) as a polynomial, hence all Frobenius eigenvalues, with multiplicity. For the
\(\mathbb F_3\) elliptic PID we reconstruct \(P_C(y)=1-3y+3y^2\) explicitly from exact primitive
counts through height \(18\) (the minimum sufficient height is \(14\)). We also prove an elementary
trigonometric obstruction showing that no curve over \(\mathbb F_3\) of genus \(g\ge2\) has
\(\#\mathrm{Jac}(C)(\mathbb F_3)=1\), and report exhaustive searches for small-\(h\) genus-3 plane
quartics and genus-4 hyperelliptic curves. The all-pair theorem is tightened: the ordered all-pair
generating function is \(4Z_>^{\rm all}+D(x)\), where the extra diagonal-leading term \(D(x)\) has
denominator \(1-q^2x^4\), introduces no new pole radius, and vanishes for \(q=3\).
## 1. Inverse theorem and reconstruction algorithm
Let \(A\) be a PID with \(A^\times=\mathbb F_q^\times\), genus \(g\), and
\[
 a_n=[x^n]\zeta_A(s)=\frac{q^{l(n\infty)}-q^{l((n-1)\infty)}}{q-1}\quad(n\ge1),
 \tag{1.1}
\]
where \(l(n\infty)=\dim_{\mathbb F_q}L(n\infty)\). For \(n\ge2g\), \(a_n=q^{n-g}\);
\(a_0=1\), and \(a_1=0\) for \(g\ge1\). The numbers \(a_0,\dots,a_{2g-1}\) are ring
invariants (the gap sequence at \(\infty\)); for \(g\ge2\) they are not determined by \(q,g\),
but for \(g=1\) they are universal: \(a_0=1,a_1=0,a_n=q^{n-1}\ (n\ge2)\).
**Theorem 1 (inverse theorem).** Let \(q\) be odd, \(h=P_C(1)=1\), and
\(Z_>^{\rm all}(x)=\sum_{a>b\ge0}a_a a_b x^{3a+b}\); let \(c_h=[x^h]Z_>^{\rm prim}(x)\).
Then for every \(g\ge1\),
\[
 P_C(y)=\frac{(1-qy)\,Z_>^{\rm all}(x)}{Z_>^{\rm prim}(x)}\Big|_{y=x^4}
 \in\mathbb Q[y],\qquad \deg P_C\le 2g,\qquad P_C(0)=1, \tag{1.2}
\]
with coefficients recovered uniquely from
\[
 p_0=1,\qquad p_j=-q\,\mathbf 1_{j=1}-s_{4j}-\sum_{i=1}^{j-1}p_i s_{4(j-i)}
 \quad(1\le j\le 2g), \tag{1.3}
\]
where \(S(x)=Z_>^{\rm prim}(x)/Z_>^{\rm all}(x)=\sum_{k\ge0}s_kx^k\). Only coefficients
\(c_h\) with
\[
 h\le H_0:=v+8g,\quad v:=\operatorname{ord}_{x=0}Z_>^{\rm all}(x)
 =3\min\{a\ge1:a_a\ne0\}\le3(g+1) \tag{1.4}
\]
are needed; thus \(H_0\le 11g+3\), and for \(g=1\), \(H_0=14\). If \(P_C\) has a repeated root
\(\alpha\) of multiplicity \(m\), (1.2) retains \((1-\alpha y)^m\); the spectral sum acquires
\(h^{m-1}\alpha^{-h/4}\), and the error becomes \(O(H^{m-1}q^{H/8})\).
*Proof.* Equation (0.1) is \(Z_>^{\rm all}=\zeta_A(4s)Z_>^{\rm prim}\) with
\(\zeta_A(4s)=P_C(x^4)/(1-qx^4)\). Rearranging gives (1.2); writing \(P_C(x^4)S(x)=1-qx^4\)
gives (1.3). Both series start at \(x^v\) with the same leading coefficient; cancelling \(x^v\)
gives a power series, and the \(j\)-th coefficient needs \(c_h\) up to \(h=v+4j\le v+8g\).
Since \(\deg P_C\le2g\), extracting every fourth coefficient is unique. ∎
**Without knowing \(Z_>^{\rm all}\).** Since \(Z_>^{\rm prim}\) is rational with denominator
dividing \((1-qx^3)(1-q^2x^4)P_C(x^4)\), the infinite primitive sequence determines its poles
of radius \(q^{-1/8}\), hence generically \(P_C\); finite-prefix Padé/Berlekamp–Massey needs
about \(2(7+8g)=14+16g\) coefficients. The only ambiguity is cancellation of a factor of
\(P_C(x^4)\) with the numerator of \(Z_>^{\rm all}\). With the ring invariants \(a_n\) known
from (1.1), (1.2) still recovers \(P_C\) in the fraction field even if cancellation occurs.
For \(g=1\), \(Z_>^{\rm all}\) is universal in \(q\), so primitive counts alone suffice.
**Exact \(\mathbb F_3\) test.** For \(E:y^2=x^3+2x+2\) over \(\mathbb F_3\) we enumerated the
coordinate ring through degree \(6\) (\(N_n=2,0,6,18,54,162,486\),
\(a_n=1,0,3,9,27,81,243\)) and all asymmetric pairs with coprimality against every closed
point of degree \(\le3\) over \(\mathbb F_9,\mathbb F_{27}\). Exact normalized primitive
coefficients through height \(18\) are
\[
\begin{array}{c|rrrrrrrr}
h&6&9&11&12&14&15&17&18\\ \hline
c_h&3&9&27&27&72&324&216&945
\end{array}
\]
(all other \(h\le18\) zero). Dividing by \(Z_>^{\rm all}\) gives
\(S(x)=1-3x^8-9x^{12}+\cdots\): \(s_4=0,s_8=-3,s_{12}=-9\), with all non-multiples of \(4\)
vanishing through \(x^{12}\). Formula (1.3) yields
\[
 p_1=-3-s_4=-3,\quad p_2=-s_8-p_1s_4=3,\quad
 p_3=-s_{12}-p_1s_8-p_2s_4=9-9=0,
 \]
so \(P_C(y)=1-3y+3y^2\), and the residual \(P_C(x^4)S(x)-(1-3x^4)\) vanishes through
\(y^3\). Equivalently, the linear system at heights \(10,14\) gives \(p_1=-3,p_2=3\). A
formal repeated-root test with \(P(y)=(1-2y)^2,\ q=4\) recovers \(1-4y+4y^2\) from
\((1-4y)/P(y)\), confirming multiplicity.
## 2. Higher genus / non-hyperelliptic curves over \(\mathbb F_3\)
### 2.1 Elementary proof: no class-number-one curve of genus \(g\ge2\) over \(\mathbb F_3\)
If \(h=P_C(1)=1\) and \(C(\mathbb F_3)\ne\varnothing\), then \(C\) has at most one rational
point: two distinct rational points \(P,Q\) would make \(P-Q\) principal, giving a degree-one
map to \(\mathbb P^1\) and \(g=0\). Hence \(N_1=1\). Pairing Frobenius eigenvalues
\(\alpha_j,\bar\alpha_j=\sqrt3 e^{\pm i\theta_j}\) gives
\[
 s_1=\sum\alpha_i=3=2\sqrt3\sum_{j=1}^g\cos\theta_j,
 \qquad h=\prod_{j=1}^g(4-2\sqrt3\cos\theta_j)=1. \tag{2.1}
\]
Put \(x_j=\cos\theta_j\in[-1,1]\), \(S=\sqrt3/2\). Then \(\sum x_j=S\), and
\(f(x)=4-2\sqrt3x\) is positive with \((\log f)''(x)=-12/f(x)^2<0\). Hence
\(\sum\log f(x_j)\) is minimized at an extreme point of
\(\{x_j\in[-1,1],\sum x_j=S\}\): \(g-1\) coordinates are \(\pm1\) and one coordinate is
\(r=S-d\), \(d=k-\ell\in\mathbb Z\). For \(S\in(0,1)\), only \(d=0\) (odd \(g\), \(r=S\))
and \(d=1\) (even \(g\), \(r=S-1\)) are possible, giving
\[
 \min h \ge
 \begin{cases}
 4^{(g-1)/2}, & g\ge3\ \text{odd},\\[1mm]
 (4-2\sqrt3)(1+2\sqrt3)\,4^{(g-2)/2}, & g\ge2\ \text{even}.
 \end{cases} \tag{2.2}
\]
For \(g=2\) this is \(2.3923>1\); for \(g=3\), \(4\); larger genera larger. Contradiction.
The same calculation for \(N_1=0\) (\(S=2/\sqrt3\)) gives lower bounds \(1.8564\) (\(g=2\)),
\(1.9897\) (\(g=3\)), \(7.4256\) (\(g=4\)), \(7.9588\) (\(g=5\)), all \(>1\). Since \(h=1\)
forces \(N_1\le1\), **no genus \(g\ge2\) curve over \(\mathbb F_3\) has
\(\#\mathrm{Jac}(C)(\mathbb F_3)=1\).**
This agrees with the full classification (§4): over odd finite fields the only positive-genus
class-number-one function field is the genus-one field over \(\mathbb F_3\) (over \(\mathbb F_4\)
is characteristic 2). Thus for odd \(q\), class-number-one affine coordinate rings occur only
for genus \(0\) (all odd \(q\)) and the \(q=3\) elliptic curve.
### 2.2 Exhaustive searches for small \(h\)
**Genus 3 non-hyperelliptic (smooth plane quartics over \(\mathbb F_3\)).** Every smooth plane
quartic with a rational point has a model with that point \(P=[0:0:1]\), tangent line \(y=0\),
and \(F(P)=F_x(P)=0,F_y(P)=1\). This normalized family has \(3^{12}=531441\) models.
Scanning over \(\mathbb P^2(\mathbb F_3)\) gives 4098 models with \(N_1=1\) (the relevant
subset for \(h=1\), since \(h=1\Rightarrow N_1=1\)). For these 4098 models we computed
\(N_2,N_3\) over \(\mathbb F_9,\mathbb F_{27}\) and virtual \(P(1)\) via Newton identities:
exactly 804 have integral \(e_2,e_3\), none has \(h=1\), and the smallest virtual \(h\) is
\(9\) (42 models). Exact smoothness was checked by Groebner basis of \((F_x,F_y,F_z)\) over
\(\mathbb F_3\) (using Euler since \(4=1\bmod3\)) for all virtual \(h\le12\) candidates:
the smooth counts are \(36,66,168,114\) at \(h=9,10,11,12\) out of \(438\), the other \(54\)
being nonsmooth. Thus the minimal smooth plane-quartic height in this family is \(h=9\).
Models are not deduplicated under the residual stabilizer (order up to 108), which does not
affect the \(h=1\) exclusion. The \(N_1>1\) small-\(h\) listing was not needed for \(h=1\).
**Genus 4 hyperelliptic over \(\mathbb F_3\).** All \(3^9=19683\) degree-9 monic models
\(y^2=f_9(x)\) were scanned (one rational Weierstrass point at infinity; every genus-4
hyperelliptic curve with \(h=1\) and a rational point has its unique rational point fixed
by the hyperelliptic involution, hence is modelled this way). Of these, 694 smooth models
have \(N_1=1\). Computing \(N_1,\dots,N_4\) over \(\mathbb F_3,\mathbb F_9,\mathbb F_{27},
\mathbb F_{81}\) and Newton identities gives no \(h=1\); the minimum is \(h=20\) (3 models),
with small counts \(20{:}3,21{:}6,22{:}6,23{:}6,24{:}15,25{:}18\).
Together with round 14's exhaustive genus-2 search (162 odd-degree models, min \(h=7\)) and
genus-3 hyperelliptic search (1458 degree-7 models, no \(h=1\)), all classes with rational
point are covered for genus 1,2,3, and the odd-degree hyperelliptic class for genus 4. The
analytic theorem (2.2) already excludes \(h=1\) for every genus \(\ge2\) over \(\mathbb F_3\).
## 3. Tightened all-pair theorem, poles, and error exponent
Let
\[
 \mathcal P^{\rm all}=\{(m,n)\in(A\setminus\{0\})^2:mn(m^2-n^2)\ne0\},
 \qquad H(m,n)=\deg(mn(m^2-n^2)),
\]
and count ordered pairs normalized by \((q-1)^2\):
\(Z_{\rm all}^{\rm ord,norm}(x)=\sum_{\mathcal P^{\rm all}}x^{H(m,n)}/(q-1)^2\).
Write \(Z_>^{\rm all},Z_>^{\rm prim}\) as in Theorem 1, and let
\[
 D(x):=\frac{q-3}{q-1}\sum_{a\ge0}a_a^2x^{4a}
 =\frac{q-3}{q-1}\Big(\sum_{a<2g}a_a^2x^{4a}
 +\frac{q^{2g}x^{8g}}{1-q^2x^4}\Big). \tag{3.1}
\]
**Theorem 2 (all ordered pairs; no double count).** With the hypotheses of Theorem 1,
\[
 Z_=^{\rm all,norm}(x)=D(x)+2Z_>^{\rm all}(x),\qquad
 Z_{\rm all}^{\rm ord,norm}(x)=2Z_>^{\rm all}+Z_=^{\rm all,norm}
 =4Z_>^{\rm all}(x)+D(x). \tag{3.2}
\]
Consequently
\[
 Z_{\rm all}^{\rm ord,prim}(x)=\frac{1-qx^4}{P_C(x^4)}
 \bigl(4Z_>^{\rm all}(x)+D(x)\bigr)
 =4Z_>^{\rm prim}(x)+\frac{(1-qx^4)D(x)}{P_C(x^4)}. \tag{3.3}
\]
For \(q=3\), \(D\equiv0\), so \(Z_{\rm all}^{\rm ord}=4Z_>\) and
\(Z_{\rm all}^{\rm ord,prim}=4Z_>^{\rm prim}\) identically. The pole set of
\(Z_{\rm all}^{\rm ord,prim}\) is contained in that of the asymmetric series: radii
\(q^{-1/2}\) (from \(1-q^2x^4\), period 4), \(q^{-1/3}\) (from \(1-qx^3\), period 3),
\(q^{-1/8}\) (from \(P_C(x^4)\)), and the zero at \(q^{-1/4}\) (from \(1-qx^4\)); \(D\)
introduces no new pole radius (it can only cancel residues). With simple roots of \(P_C\),
\[
 \sum_{h\le H}[x^h]Z_{\rm all}^{\rm ord,prim}(x)
 =q^{H/2}P_{1/2}(H)+q^{H/3}P_{1/3}(H)+O(q^{H/8}), \tag{3.4}
\]
with periodic/quasi-polynomial \(P_{1/2},P_{1/3}\) of periods \(4,3\); if \(P_C\) has a root
of multiplicity \(m\), the error is \(O(H^{m-1}q^{H/8})\). The same exponents hold for the
asymmetric and symmetric primed counting functions.
*Proof sketch.* For equal degree \(a\), write \(m=\pm n+\delta\). Non-cancelling leading
coefficients contribute \((q-3)/(q-1)a_a^2x^{4a}\); cancellation cases \(c_m=\pm c_n\) have
height \(3a+\deg\delta\) and contribute \(2\sum_{a>d\ge0}a_a a_dx^{3a+d}=2Z_>^{\rm all}\).
Adding the two unequal-degree orientations (both \(Z_>^{\rm all}\)) gives (3.2). Common
scaling by a PID gcd of degree \(c\) shifts \(H\) by \(4c\), giving the \(\zeta_A(4s)\)
identity (3.3). Pole claims follow from the denominators and the geometric tail in (3.1). ∎
This removes the possible misreading of round 14's “all pairs \(=2Z_>+Z_=\)” as duplicate
counting; the orientations are now explicit and the diagonal-leading term \(D\) isolated.
## 4. Novelty and literature check
Searches in Dec 2026 found: **Function-field height zeta / Schanuel:** Serre stated and
DiPippo (1990), Wan (1992) proved the function-field Schanuel theorem; the height zeta of
\(\mathbb P^n\) over \(\mathbb F_q(X)\) involves \(1/\zeta_X(n+1)\) and
\(\#\mathrm{Jac}(X)(\mathbb F_q)\), with Frobenius error of size \(q^{d/2+\varepsilon}\).
See Thunder–Widmer, *Bull. LMS* 45 (2013), arXiv:1106.0696, for fixed-degree/height
refinements and explicit Frobenius terms, and Wan, “Heights and Zeta Functions in Function
Fields” (2011). Thus height zetas encoding the curve zeta function via reciprocal/Frobenius
poles are standard; our inverse theorem applies this to quartic Pythagorean area height.
**Polynomial Pythagorean triples:** Cha–Conceição, arXiv:2310.02144 / Proc. AMS (2024),
parameterize primitive Pythagorean triples in \(K[t]\) with height
\(\max(\deg x,\deg y,\deg z)\), not area height on curve coordinate rings; classical
height-zeta treatments over \(\mathbb Z\) appear in Takloo-Bighash’s survey and related
works. **Class number one:** Leitzel–Madan–Queen (1975), Stirpe (2014), Mercuri–Stirpe
(arXiv:1406.5365) and Shen–Shi (arXiv:1412.3505) classify exactly eight positive-genus
class-number-one function fields: over odd fields only genus 1 over \(\mathbb F_3\); the
others live over \(\mathbb F_2\) (genera 1,2,3,4) and \(\mathbb F_4\) (genus 1). Our
elementary \(\mathbb F_3\) genus \(\ge2\) exclusion independently proves the odd part.
**Verdict.** No prior reference was found for (i) reconstructing \(P_C(x^4)\) and Frobenius
eigenvalues from primitive Pythagorean area-height counts in a PID coordinate ring, (ii) the
bound \(H\le v+8g\), or (iii) the \(q=3\) trigonometric obstruction. The ingredients are
classical; the Pythagorean area-height packaging and explicit inverse algorithm are new.
## 5. Limitations
Theorem 1 assumes \(h=1\) and known invariants \(a_n\); without \(a_n\), cancellation in
\(Z_>^{\rm prim}\) can hide a Frobenius factor. Repeated \(P_C\) roots do not break
reconstruction, but finite-prefix Padé recovery needs more terms as multiplicity grows. The
plane-quartic search normalized one rational point, exhausting \(N_1=1\) models (all \(h=1\)
candidates); small-\(h\) counts for \(N_1>1\) and full \(\mathrm{PGL}_3(\mathbb F_3)\)
deduplication were not done. Genus 4 was searched only in the odd-degree hyperelliptic
family. All computations are over \(q=3\); characteristic 2 has the other class-number-one
examples, requiring a separate odd-\(q\) cancellation analysis.
