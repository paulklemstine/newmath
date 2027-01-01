# Round 10 — Witten-$B_2$ contour proof: two main terms, quarter-scaled zeros, and the honest gap at $X^{1/8+\varepsilon}$

**Date:** 2026-12-29. **Object:** $P(X)=\#\{(m,n):m>n>0,\ (m,n)=1,\ m+n\text{ odd},\ mn(m^2-n^2)\le X\}$ and
$Z_\Delta(s)=\sum_{\text{seeds}}\Delta^{-s}=A(s)/[(1+2^{-2s})\zeta(4s)]$, $A(s)=\xi_{B_2}(s)$.
**Read first:** `round9/witten-so5.md`, `round9/novelty-and-headline.md`, `results/area-witten-and-general-proof.md`, `round9/catalog-links.md`.
**Verdict.** The identity, meromorphic continuation of $A$, its pole list, the residues at $1/2$ and $1/3$, and hence the two classical main terms are rigorous; the classical error is quoted from Wild/Zhai. The RH-conditional theorem $P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/8+\varepsilon})$ is proved below **under one extra Lindelöf-type vertical-growth hypothesis (L)** on $A(s)$, which we could not verify in the literature. Verified literature gives only polynomial growth $O(|t|^M)$, insufficient for the truncated-Perron argument to reach $1/8+\varepsilon$. The main gap is isolated in §8.

---

## 1. The identity and elementary coefficient bounds

Set $d=m-n$ (odd). Then $\Delta=dn(n+d)(2n+d)=mn(m^2-n^2)$, with $d\ge1$ odd, $n\ge1$, $(d,n)=1$. Möbius inversion over odd $g$ and the even-$d$ scaling $A_{\rm even}=2^{-2s}A$ give, for $\Re s>1/2$,
\[
Z_\Delta(s)=\frac{A(s)}{(1+2^{-2s})\zeta(4s)},\qquad
A(s)=\xi_{B_2}(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s},\qquad \zeta_{\mathfrak{so}(5)}(s)=6^sA(s).
\tag{1.1}
\]
Let $a_n:=\#\{\text{seeds}:\Delta=n\}$, so $Z_\Delta(s)=\sum_{n\ge1}a_n n^{-s}$. Two elementary bounds:
\[
P(Y)\ll Y^{1/2}\log Y,\qquad a_n\ll_{\varepsilon_0}n^{\varepsilon_0}\quad(\forall\varepsilon_0>0).
\tag{1.2}
\]
Indeed $\Delta\ge 2d^2n^2$, so $dn\le\sqrt{Y/2}$ and $\sum_{dn\le Z}1\ll Z\log Z$; a seed injects into the ordered factorization $n=m\cdot n\cdot(m-n)\cdot(m+n)$, so $a_n\le d_4(n)\ll_{\varepsilon_0}n^{\varepsilon_0}$.

---

## 2. Verified literature facts (exact statements / URLs)

Fetched 2026-12-29.

| Source | Statement used | Status |
|---|---|---|
| **Au**, arXiv:2412.17196v4, §3, Thm 3.1, Thm 3.2, Cor 5.2, Thm 5.1, Table 1; v3 Prop. 3.3 | $A=\xi_{B_2}$ continues meromorphically to $\mathbb C$; abscissa $1/2$, simple pole at $1/2$ with residue $\Gamma(1/4)^2/(8\sqrt{2\pi})$. Other poles at most simple, at $s=k/3$, $k\le1$, $k\equiv1,5\ (6)$; in particular $\operatorname{Res}_{1/3}A=\zeta(1/3)(1+2^{-1/3})/3$. Also $A(0)=3/8$ and $A(-n)=0$ for $n\in2\mathbb N$. **Moderate growth:** for every compact $K\subset\mathbb R$, $\lvert A(s)\rvert=O(\lvert\Im s\rvert^{M(K)})$ on $\Re s\in K$. This is Prop. 3.3 in v3 (self-contained proof in appendix); v4 no longer numbers it but states it in §11 via Essouabri [10, Thm 3, H0S]. | read HTML v3/v4 |
| **Matuzas**, arXiv:2607.12728v4, Thm 2.1 | Leading residue formula; for $B_2$ ($r=2,h=4,|W|=8,\det C=2$) gives $\operatorname{Res}_{1/2}A=\Gamma(1/4)^2/(8\sqrt{2\pi})$. | read HTML |
| **Matuzas**, arXiv:2608.16363v1, Thm 3.3 & App. C | First distinct pole below $2/h$ is $q_2=(r-1)/(N-1)$, simple; for $B_2$, $q_2=1/3$ and $\operatorname{Res}_{1/3}A=\zeta_R(1/3)(1+2^{-1/3})/3$. Not an exhaustive negative-pole list. | read HTML |
| **Bridges–Brindle–Bringmann–Franke**, arXiv:2303.11864v1, Thm 5.14 | Independent treatment of $\zeta_{\mathfrak{so}(5)}$: continuation formula (5.8); all poles simple and contained in $\{1/2,1/3,-1/3,-2/3,\ldots\}$; polynomial vertical-strip bound $\lvert\zeta_{\mathfrak{so}(5)}(s)\rvert\le P_{\sigma_0,\sigma_1}(\lvert\Im s\rvert)$. | read HTML |
| **Essouabri**, Ann. Inst. Fourier 47 (1997), 429–483, Thm 3 | General polynomial vertical-strip bounds for polynomial Dirichlet series satisfying H0S; cited by Au and Bridges et al. | cited, not independently re-read |
| **Titchmarsh**, *Theory of the Riemann Zeta-Function*, 2nd ed., Thm 14.2 & (14.2.5)–(14.2.6), pp. 337–338 | Under RH, for fixed $\sigma>1/2$ and every $\eta>0$, $\lvert\zeta(\sigma+it)\rvert,\lvert\zeta(\sigma+it)^{-1}\rvert\ll_{\sigma,\eta}\lvert t\rvert^\eta$. | standard reference |
| **KMT**, *The Theory of Zeta-Functions of Root Systems* (Springer 2023), papers I–IV | Meromorphic continuation of multivariable root-system zetas; diagonal gives Witten zetas. For $B_2$ we use Au's self-contained continuation; KMT IV Thm 3.1 also notes polynomial order in imaginary parts. | general provenance |
| **Lambek–Moser** 1955, Pacific J. Math. 5, 73–83; **Wild** 1955, ibid. 85–91; **Zhai** 2002, Acta Arith. 105, 387–403 | Classical: $P(X)=cX^{1/2}+O(X^{1/4}\log X)$ (Lambek–Moser); second term $-c'X^{1/3}$ and $R(X)=O(X^{1/4}\log X)$ (Wild); exact $c'$ and, under RH, $R(X)=O(X^{127/616}\log^{963/308}X)$ (Zhai). | classical prior art |
| **Nayak–Meher–Rout**, arXiv:2509.17873v1 | Thm 1.1 has a numerically wrong printed $K=-8.337\ldots$; Prop. 2.4 at $d=1$ misses a factor $3$. Not used. | read HTML; do not rely |

URLs: https://arxiv.org/abs/2412.17196 , https://arxiv.org/abs/2608.16363 , https://arxiv.org/abs/2607.12728 , https://arxiv.org/abs/2509.17873 , https://arxiv.org/abs/2303.11864 . All 2025/2026 items are preprints; Matuzas 2607/2608 disclose AI assistance.

---

## 3. Singularities and residues of $Z_\Delta$

**Denominator.** $1+2^{-2s}$ is nonzero for $\Re s>0$; its zeros are $s_m=i\pi(2m+1)/(2\log2)$ ($m\in\mathbb Z$), simple, on $\Re s=0$, with derivative $2\log2$. The zeros of $\zeta(4s)$ are $s=\rho/4$: nontrivial zeros $\rho$ ($0<\Re\rho<1$; under RH $\Re s=1/8$) and trivial zeros $\rho=-2n$ ($s=-n/2$). Also $\zeta(4s)$ has a pole at $s=1/4$, so $1/\zeta(4s)$ has a zero there. No zero of $\zeta$ lies on $\Re s=0$ (functional equation plus $\zeta(1+it)\ne0$, $\zeta(0)=-1/2$), so $\zeta(4s_m)\ne0$ and every $s_m$ is a genuine simple pole of $Z_\Delta$. No collision with poles of $A$: poles of $A$ are real and at $s=k/3$ with $k\equiv1,5\ (6)$, while a collision $k/3=-n/2$ would force $k\equiv0\ (3)$; $1+2^{-2s}$ has no real zero. At $s=1/4$, $Z_\Delta$ has a zero.

**Under RH**, $\zeta(4s)$ has no zeros in $\Re s>1/8$; hence in $\Re s>1/8$ the only singularities of $Z_\Delta$ are the two poles of $A$ at $1/2$ and $1/3$.

**Residues** (with $\tau_m=\pi(2m+1)/(2\log2)$; no accidental cancellation by $A$):
\[
\begin{array}{c|c}
s & \operatorname{Res}_s Z_\Delta \\ \hline
1/2 & \dfrac{\Gamma(1/4)^2}{8\sqrt{2\pi}}\big/\big(\tfrac32\zeta(2)\big)
      =\dfrac{\Gamma(1/4)^2}{2\pi^2\sqrt{2\pi}}=\dfrac c2\\[2mm]
1/3 & \dfrac{\zeta(1/3)(1+2^{-1/3})/3}{(1+2^{-2/3})\zeta(4/3)}
      =\dfrac C3=-\dfrac{c'}3\\[2mm]
\rho/4 & \dfrac{A(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})}
      \quad(\rho\text{ nontrivial zero; simple if }\rho\text{ simple})\\[2mm]
i\tau_m & \dfrac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}\\[2mm]
k/3,\ k\le-1,\ k\equiv1,5\ (6) & \dfrac{\operatorname{Res}_{k/3}A}{(1+2^{-2k/3})\zeta(4k/3)}\\[2mm]
-n/2 & \dfrac{A(-n/2)}{4\zeta'(-2n)(1+2^n)}
      \quad(\text{may cancel if }A(-n/2)=0).
\end{array}
\tag{3.1}
\]
Here
\[
c=\frac{\Gamma(1/4)^2}{\sqrt2\,\pi^{5/2}},\qquad
c'=\frac{|\zeta(1/3)|(1+2^{-1/3})}{(1+2^{-2/3})\zeta(4/3)}>0,\qquad
C=\frac{\zeta(1/3)(1+2^{-1/3})}{(1+2^{-2/3})\zeta(4/3)}=-c'.
\tag{3.2}
\]
Residues at $1/2,1/3$ use Au Thm 3.2/Cor 5.2 and Matuzas Thm 2.1/Thm 3.3+App. C. The negative-point rows are irrelevant for the contour at $\Re s>1/8$.

---

## 4. Theorem 1: the two classical main terms

**Theorem 4.1.** With $c,c'$ in (3.2),
\[
P(X)=cX^{1/2}-c'X^{1/3}+R(X),
\tag{4.1}
\]
where classically $R(X)=O(X^{1/4}\log X)$ (Wild), and under RH $R(X)=O(X^{127/616}\log^{963/308}X)$ (Zhai).

**Witten residue proof of the constants.** By (3.1), $Z_\Delta$ has simple poles at $1/2,1/3$ with residues $c/2$ and $-c'/3$. Perron's residue contribution of a simple pole $s_0$ is $\operatorname{Res}_{s_0}Z_\Delta\,X^{s_0}/s_0$, so $2\operatorname{Res}_{1/2}Z_\Delta=c$ and $3\operatorname{Res}_{1/3}Z_\Delta=-c'$, matching (3.2) and Lambek–Moser–Wild–Zhai. The error is quoted from Wild/Zhai; the contour proof of a sharper error is §5 and needs (L). ∎

Numerical (mpmath, 40 digits): $c=0.5313399499584218\ldots$, $c'=0.2974615529812602\ldots$, $2\operatorname{Res}_{1/2}Z_\Delta=0.5313399499584218\ldots$, $3\operatorname{Res}_{1/3}Z_\Delta=-0.2974615529812602\ldots$.

---

## 5. Truncated Perron and the conditional contour theorem

Since $\Delta\in\mathbb N$, for any real $X$ we have $P(X)=P(\lfloor X\rfloor)=P(\lfloor X\rfloor+\frac12)$; thus it suffices to take non-integer $X$. For $c>1/2$, $T\ge1$,
\[
P(X)=\frac1{2\pi i}\int_{c-iT}^{c+iT}Z_\Delta(s)\frac{X^s}{s}\,ds+E(X,T,c),
\tag{5.1}
\]
with kernel error (Titchmarsh §3.12; Montgomery–Vaughan Thm 5.2, Cor 5.3)
\[
|E(X,T,c)|\le\sum_{n\ge1}a_n\Big(\frac Xn\Big)^c
 \min\Big(1,\frac1{\pi T|\log(X/n)|}\Big).
\tag{5.2}
\]
A convenient consequence is
\[
E(X,T,c)\ll \frac{X^c}{T}\sum_{n\ge1}\frac{a_n}{n^c}
 +\sum_{n\ne X}a_n\min\Big(1,\frac{X}{T|X-n|}\Big)
\tag{5.3}
\]
up to harmless powers $(X/n)^c$ and log factors. Using (1.2) and $Z_\Delta(c)<\infty$ ($c>1/2$),
\[
\frac{X^c}{T}Z_\Delta(c)+\sum_{n\ne X}a_n\min\Big(1,\frac{X}{T|X-n|}\Big)
\ll \frac{X^c}{T}Z_\Delta(c)+\frac{X^{1+\varepsilon_0}}{T}\log X.
\tag{5.4}
\]
(The core $|X-n|\le X/T$ has $O(X/T)$ integers each $a_n\ll X^{\varepsilon_0}$; dyadic shells contribute the same order.)

**Growth hypotheses.**
- **(L) Lindelöf-type bound for $A$:** for every compact $I\subset(0,\infty)$ and every $\eta>0$,
  \[
  |A(\sigma+it)|\ll_{I,\eta}|t|^\eta\qquad(\sigma\in I,\ |t|\ge2).
  \tag{5.5}
  \]
  This is stronger than the verified polynomial bound (Au v3 Prop. 3.3 / v4 §11). We found no proof of (L).
- Under RH, Titchmarsh Thm 14.2 applied to $\zeta(4s)$ on a strip $\Re s\ge\sigma_0>1/8$ gives $|1/\zeta(4s)|\ll_{\sigma_0,\eta}|t|^\eta$ for every $\eta>0$. Also $|1/(1+2^{-2s})|\le(1-2^{-2\sigma_0})^{-1}$. Hence **RH + (L)** implies, for every $\eta>0$,
  \[
  |Z_\Delta(\sigma+it)|\ll_{\sigma_0,c,\eta}|t|^\eta\qquad(\sigma_0\le\sigma\le c,\ |t|\ge2),
  \tag{5.6}
  \]
  away from the real poles (which do not meet $t=\pm T$ for $T\ge1$).

**Lemma 5.1 (contour shift).** Assume RH and (L). Fix $0<\varepsilon<1/10$ and set
\[
\sigma_0=\frac18+\frac{\varepsilon}{4},\qquad c=\frac12+\frac{\varepsilon}{20},\qquad T=X.
\tag{5.7}
\]
Then for non-integer $X\ge2$,
\[
P(X)=cX^{1/2}-c'X^{1/3}
 +O_\varepsilon\!\left(X^{\varepsilon/20}\log X+X^{-1/2+\varepsilon/20}
   +X^{1/8+3\varepsilon/8}\log X\right)
 =cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
\tag{5.8}
\]
**Proof.** Truncated Perron (5.1) at $T=X$, $\varepsilon_0=\varepsilon/20$, gives $E(X,X,c)\ll X^{\varepsilon/20}\log X$ by (5.4). Shift the segment from $\Re s=c$ to $\Re s=\sigma_0$: by §3, under RH and $\sigma_0>1/8$, the only poles in the rectangle are $1/2,1/3$. Residue theorem yields
\[
\frac1{2\pi i}\int_{(c)}Z_\Delta(s)\frac{X^s}{s}\,ds
 =\frac c2\frac{X^{1/2}}{1/2}+\frac{-c'/3}{1/3}X^{1/3}
 +\frac1{2\pi i}\int_{(\sigma_0)}Z_\Delta(s)\frac{X^s}{s}\,ds
 +O(\text{horizontal}).
\tag{5.9}
\]
Horizontal sides: $\Re s\in[\sigma_0,c]$, $\lvert X^s\rvert\le X^c$, $\lvert s\rvert\ge X$, and (5.6) with $\eta=\varepsilon/8$ gives $O(X^cX^{\eta-1})=O(X^{-1/2+\varepsilon/20+\varepsilon/8})$, negligible. Left vertical side, again with $\eta=\varepsilon/8$:
\[
\int_{-X}^{X}|Z_\Delta(\sigma_0+it)|\frac{X^{\sigma_0}}{|\sigma_0+it|}\,dt
 \ll X^{\sigma_0}X^{\varepsilon/8}\log X
 =X^{1/8+3\varepsilon/8}\log X.
\tag{5.10}
\]
Combining proves (5.8). ∎

**Remark 5.2 (why polynomial growth is insufficient).** If only $|Z_\Delta(\sigma+it)|\ll|t|^M$ with fixed $M>0$ is known, the left vertical integral gives $X^{\sigma_0}T^M$ and the horizontal side $X^cT^{M-1}$. With $T=X^\tau$, the near-Perron term is $X^{1+\varepsilon_0-\tau}$ and the vertical term $X^{\sigma_0+\tau M}$. Balancing gives exponent $\sigma_0+M(1-\sigma_0)/(M+1)>\sigma_0$; for $M\ge1$ the horizontal term also prevents absorbing $T$. Thus Au's polynomial bound alone does not give $O(X^{1/8+\varepsilon})$; a sub-polynomial bound like (L) (or a mean-square substitute) is the missing input.

---

## 6. Theorem 2 and the explicit formula

**Theorem 6.1 (conditional on RH and (L)).** Assume RH and (5.5). Then for every $\varepsilon>0$,
\[
P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}).
\tag{6.1}
\]
Proof: Lemma 5.1. ∎

**Poles crossed by a shift to $\Re s=1/8+\varepsilon$.** In truncated Perron at height $T$, shifting from $c>1/2$ to $\sigma_0=1/8+\varepsilon/4$ crosses **only** $s=1/2$ and $s=1/3$. Under RH no zero of $\zeta(4s)$ lies in $\Re s>1/8$ (nontrivial zeros have $\Re s=1/8$; trivial zeros have $\Re s<0$), and $1+2^{-2s}\ne0$ for $\Re s>0$. Hence no $\rho/4$-term and no $i\tau_m$-pole is crossed; they lie on or left of $\Re s=1/8$. The point $s=1/4$ is a zero, not a pole. The remainder is exactly the vertical integral at $\sigma_0$ plus the Perron error; (5.6) and (5.4) give (6.1).

**Residues on $\Re s=1/8$ (under RH).** At a simple nontrivial zero $\rho$ ($\Re\rho=1/2$), $s=\rho/4$ is a simple pole:
\[
\operatorname{Res}_{s=\rho/4}Z_\Delta(s)
 =\frac{A(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})},\qquad
\operatorname{Res}_{s=\rho/4}\Big(Z_\Delta(s)\frac{X^s}{s}\Big)
 =\frac{A(\rho/4)}{\zeta'(\rho)\rho(1+2^{-\rho/2})}X^{\rho/4}.
\tag{6.2}
\]
If $A(\rho/4)=0$ the polar term is absent/lower order; if $\rho$ is multiple, replace by the full principal part. At $s_m=i\tau_m$, $\tau_m=\pi(2m+1)/(2\log2)$,
\[
\operatorname{Res}_{s=i\tau_m}Z_\Delta(s)
 =\frac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)},\qquad
\operatorname{Res}_{s=i\tau_m}\Big(Z_\Delta(s)\frac{X^s}{s}\Big)
 =\frac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)i\tau_m}X^{i\tau_m}.
\tag{6.3}
\]
Since $\tau_m\log16=2\pi(2m+1)$, the factor $X^{i\tau_m}$ has period $16$ in $X$.

**Formal explicit formula** (assume RH, simple zeros, symmetric convergence of the zero sum):
\[
P(X)=cX^{1/2}-c'X^{1/3}
 +\sum_{\rho}\frac{A(\rho/4)}{\zeta'(\rho)\rho(1+2^{-\rho/2})}X^{\rho/4}
 +\sum_{m\in\mathbb Z}\frac{A(i\tau_m)}{2\log2\,\zeta(4i\tau_m)i\tau_m}X^{i\tau_m}
 +O(X^{-1/3}),
\tag{6.4}
\]
with symmetric truncation $|\Im\rho|\le4T$, $T\to\infty$, and $|m|\le M$, $M\to\infty$ in the second sum. The $O(X^{-1/3})$ comes from shifting past the negative pole $A$ at $s=-1/3$.

**Contour bookkeeping.**
- To $\Re s=1/8+\varepsilon$: crosses only $1/2,1/3$; no $\rho/4$, no $i\tau_m$. (Theorem 6.1.)
- To $\Re s=1/8-\delta$ ($0<\delta<1/8$), truncated at height $T$: crosses $1/2,1/3$ and $\rho/4$ with $|\Im\rho|<4T$. The line has $\Re s>0$, so it does not cross $i\tau_m$ ($\Re s=0$), negative $A$-poles, or trivial zeros ($\Re s<0$). Under (L) the finite-$T$ remainder is
  \[
  O\!\left(X^{1/8-\delta}T^\eta+X^cT^{\eta-1}+X^c/T+X^{1+\varepsilon_0}/T\right),
  \tag{6.5}
  \]
  with $\eta>0$ as small as desired; letting $T\to\infty$ needs a separate oscillation/convergence estimate not proved here.
- To $\Re s=-1/3-\delta$ ($0<\delta<1/6$): additionally crosses all $i\tau_m$ with $|\tau_m|<T$ and the pole at $-1/3$, producing the log-periodic sum and the $X^{-1/3}$ term. The $m$-sum is only formal unless convergence (and bounds for $1/\zeta(4i\tau_m)$) are proved; for finite $T$ it is a finite sum.

**Caveats for (6.4).** Simplicity of zeros and non-vanishing of $A(\rho/4)$ are unproved; bounding the zero sum by $O(X^{1/8+\varepsilon})$ requires control of $1/\zeta'(\rho)$ (triangle inequality with $\sum_{|\gamma|\le T}1/|\rho|\sim(\log T)^2$ is not enough without such control); the $i\tau_m$ sum is formal from verified bounds; the symmetric-limit convergence is a standard explicit-formula input. The rigorous theorem is (6.1) under (L), which avoids crossing any zeros.

---

## 7. Numerical sanity check

mpmath (40 digits), 2026-12-29:
\[
\begin{array}{c|c}
c & 0.53133994995842182559\ldots\\
c' & 0.29746155298126018897\ldots\\
2\operatorname{Res}_{1/2}Z_\Delta & 0.53133994995842182559\ldots\\
3\operatorname{Res}_{1/3}Z_\Delta & -0.29746155298126018897\ldots\\
\gamma_1/4,\gamma_2/4,\gamma_3/4 & 3.533681285,\ 5.255509910,\ 6.252714395\\
\tau_0=\pi/(2\log2) & 2.2661800709\ldots,\qquad \tau_0\log16/(2\pi)=1.
\end{array}
\]
This checks the two residues, the first quarter-scaled zero frequencies, and the period $16$ in $X$. Round 9 reports residual $\mathrm{RMS}/X^{1/8}\approx0.40$–$0.47$ over $10^8$–$10^{13}$, numerical evidence consistent with pole line $\Re s=1/8$ (not a proof of (L) or (6.1)).

---

## 8. Honest gaps / assumptions (complete list)

1. **Main gap — (L).** No proof found in the verified literature of $A(\sigma+it)\ll_{\sigma,\eta}|t|^\eta$ for all $\eta>0$ on fixed vertical lines in $0<\Re s<1/2$. Au v3 Prop. 3.3 / v4 §11 via Essouabri, and Bridges–Brindle–Bringmann–Franke Thm 5.14, give only polynomial growth $O(|t|^{M(\sigma)})$ with $M$ unspecified. Without (L), Theorem 6.1 is not proved by this contour argument; only a weaker bound with exponent $>1/8$ follows (Remark 5.2). Supplying (L) or a mean-value substitute is the missing analytic lemma.
2. **RH is assumed** in Theorem 6.1. Without RH, zeros of $\zeta(4s)$ can have $0<\Re s<1/4$ and the contour cannot be moved to $1/8+\varepsilon$; the classical unconditional second term (Wild) remains.
3. **Classical error term is quoted**, not re-proved (Lambek–Moser, Wild, Zhai). The Witten route rigorously supplies the constants and pole mechanism.
4. **Simple zeros / non-cancellation / $1/\zeta'(\rho)$** are needed for the displayed explicit formula (6.4) and zero-by-zero bounds; unproved. The proof of (6.1) under (L) does not need them.
5. **Log-periodic series** in (6.4) is not shown convergent; residues at $i\tau_m$ require bounds for $1/\zeta(4i\tau_m)$ and $A(i\tau_m)$ not verified. The period-$16$ statement is elementary.
6. **Literature caveats.** Au v4 no longer labels moderate growth as Prop. 3.3 (it is v3 Prop. 3.3; v4 §11 restates it via Essouabri); Matuzas 2607/2608 and Au are preprints (Matuzas discloses AI assistance); Nayak–Meher–Rout has a wrong printed $K$ and factor-$3$ slip and is unused; Bridges–Brindle–Bringmann–Franke Thm 5.14 gives only containment at negative poles while Au Table 1 gives the exact congruence set.
