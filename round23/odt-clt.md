# Round 23 — Mean square of \(A(s)=\xi_{B_2}(s)\) at \(\Re s=1/4\): unconditional \(T^{4/3}\), local-shell average, and the remaining OD-T/CL-T gap

**Date:** 2026-12-31. **Read:** `round19/meansquare-3.md`, `round18/meansquare-2.md`, `round17/meansquare-proof.md`, `round16/meansquare-14.md`, `round13/growth-attack.md`, `round11/close-the-gap.md`, `round13/erh-384-check.md`.
**Script/output:** `experiments/pythagorean_zeta_round23_odt.py` \(\to\) `experiments/output_round23_odt.txt` (wall \(14.5\) s). Family 384 is kernel-checked, so RH/ERH may be quoted; none of the new mean-square bounds below need RH. All numerical statements are finite-range and are never used as proofs.

## 0. Verdict

1. **[PROVED] New unconditional partial-sum theorem.**
   \[
   \int_T^{2T}\Big|\sum_{\Delta\le X}r(\Delta)\Delta^{-1/4-it}\Big|^2dt
   \ll \log^C T\bigl(\sqrt X+T X^{1/8}\bigr),
   \qquad 1\le X,\ T\ge2.
   \tag{0.1}
   \]
   At \(X=cT^2\) this gives \(\int_T^{2T}|P_T|^2dt\ll_\varepsilon T^{5/4+\varepsilon}\), improving Round 19's \(T^{1+23/73}=T^{1.3151+\varepsilon}\) and Round 18's \(T^{3/2}\).
2. **[PROVED] New unconditional mean square for \(A\).**
   \[
   \boxed{\ \int_T^{2T}|A(1/4+it)|^2\,dt\ll_\varepsilon T^{4/3+\varepsilon}\ }
   \qquad\bigl(4/3=1.333333\ldots\bigr).
   \tag{0.2}
   \]
   This improves Round 19's \(165/119=1.38655\) and reaches the Stieltjes/bin floor \(1/(2-\beta)=4/3\) for Zhai's \(L^2\) exponent \(\beta=5/4\), without improving Zhai's pointwise \(23/146\) exponent. The new ingredient is a one-sided increment (layer-cake) lemma for \(F(u)=L(u)-ku^{1/2}+k'u^{1/3}\), which turns Zhai's \(\int_1^M|F|^2\ll M^{5/4}\log^4M\) directly into an averaged local-shell bound.
3. **[PROVED] Averaged local shell.** For bins of log-width \(1/T\) inside a dyadic block \([D,2D]\),
   \[
   \sum_j N_j^2\ll_\varepsilon \frac DT+D^{5/8+\varepsilon},\qquad
   \sum_j |B_j|^2\le D^{-1/2}\sum_jN_j^2\ll_\varepsilon D^{-1/2}\frac DT+D^{1/8+\varepsilon}.
   \tag{0.3}
   \]
   At \(D\asymp T^2\): \(\sum_jN_j^2\ll T^{5/4+\varepsilon}\), i.e. the CL-T ratio is \(\ll T^{1/4+\varepsilon}\) (previously \(T^{23/73}\)). CL-T asks for \(T^\varepsilon\) (sum \(N_j^2\ll T^{1+\varepsilon}\)); the remaining gap at the top scale is exactly \(T^{1/4}\).
4. **[OPEN] (OD-T)/(CL-T).** Neither is proved for the four balanced-AFE terms. The exact obstruction is now the near-collision second moment \(\sum_j B_j^2\ll_\varepsilon T^\varepsilon\sum_\Delta b_\Delta^2\), equivalently a weighted count of pairs with \(|\log(\Delta/\Delta')|\le1/T\). The new average bound (0.3) gives only exponent \(1/4\) for term-\(00\) and no direct bound for the three dual AFE terms.
5. **[CONDITIONAL, sharpened bookkeeping]** If \(\sum_jB_j^2\le C_\varepsilon T^{\delta+\varepsilon}\sum_\Delta b_\Delta^2\) holds for all four smooth balanced-AFE terms (CL-T\(_\delta\)), then \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\delta+\varepsilon}\). CL-T\(_0\) gives the target \(T^{1+\varepsilon}\). Perron then gives \(O_\varepsilon(X^{(\delta+1/2)/(\delta+2)+\varepsilon})\): \(\delta=0\Rightarrow X^{1/4+\varepsilon}\); our new unconditional \(\lambda=4/3\) gives \(E=5/14=0.35714\) (improving \(211/568=0.37148\)). Even the target \(X^{1/4+\varepsilon}\) is weaker than Zhai's proved RH exponent \(127/616=0.20617\); since family 384 makes RH unconditional, the unweighted goal is an explicit side-consequence here, not a new record.
6. **Numerics to \(T=3\cdot10^6\) (\(X=4.86\cdot10^{14}\), \(2.88\cdot10^7\) terms).** Cluster ratio \(\sum B_j^2/\sum M_j\) falls \(1.5564\to1.3100\); \(\max N_j=9\to19\); \(\max r(\Delta)=5\); top-block ratio stays \(\approx5.06\) and \(\sum_{\text{top}}N_j^2/T\approx14.38\) slowly stabilizes. The proved bound is far above data; no counterexample to CL-T is seen, finite range only.

## 1. Exact restatement of OD-T, CL-T, local shell, and arithmetic structure

Let \(s=1/4+it\), \(f(x)=(1+x)(1+2x)\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\). The balanced Mellin–Barnes formula is
\[
A(1/4+it)=\frac1{2\pi}\int_{\mathbb R}F(1/4+it,1/4+iy)\,
\zeta(1/2+i(t+y))\zeta(1/2+i(3t-y))\,dy+O(e^{-\pi t/2}),
\tag{1.1}
\]
supported on \(0<y<2t\) up to exponential error. Inserting the smooth AFE for both zeta factors gives four terms \((\varepsilon_1,\varepsilon_2)\in\{0,1\}^2\). The \((0,0)\) term is \(P_T(t)=\sum_{n,m\le CT^{1/2}}\alpha_{n,m}(t)\Delta_{n,m}^{-1/4}e^{-it\log\Delta_{n,m}}\), with \(\Delta_{n,m}=nm(m+n)(m+2n)\), \(\alpha=1+O(\eta)\) in the bulk and supported in \(\Delta\le cT^2\). Put
\(r(\Delta)=\#\{(n,m):\Delta_{n,m}=\Delta\}\), \(b_\Delta=r(\Delta)\Delta^{-1/4}\),
\(K_T(z)=(e^{-2iTz}-e^{-iTz})/(-iz)\), \(|K_T(z)|\le\min(T,2/|z|)\). For \(P_X(t)=\sum_{\Delta\le X}b_\Delta e^{-it\log\Delta}\),
\[
\int_T^{2T}|P_X(t)|^2dt=T\sum_{\Delta\le X}b_\Delta^2
+2\Re\sum_{\Delta<\Delta'\le X}b_\Delta b_{\Delta'}K_T\!\left(\log\frac{\Delta'}{\Delta}\right).
\tag{1.2}
\]
**(OD-T).** For all four smooth balanced-AFE terms and every \(\varepsilon,c>0\),
\(\bigl|2\Re\sum_{\Delta<\Delta'\le cT^2}b_\Delta b_{\Delta'}K_T(\log(\Delta'/\Delta))\bigr|\le C_\varepsilon T^{1+\varepsilon}\).
**(CL-T).** With bins \(I_j=[j/T,(j+1)/T)\), \(B_j=\sum_{\log\Delta\in I_j}b_\Delta\), \(M_j=\sum_{\log\Delta\in I_j}b_\Delta^2\), one has for all four terms and \(X\le cT^2\)
\[
\sum_j|B_j|^2\le C_\varepsilon T^\varepsilon\sum_{\Delta\le X}b_\Delta^2
\qquad(\sum_{\Delta\le X}b_\Delta^2\asymp\log X).
\tag{1.3}
\]
Indeed \(|j-k|\le1\Rightarrow|K_T|\le T\), and \(|j-k|\ge2\Rightarrow|K_T(z)|\le2T/(|j-k|-1)\); binning with \(2|B_jB_k|\le B_j^2+B_k^2\) gives
\[
\Bigl|\int_T^{2T}|P_T|^2dt-T\sum_\Delta b_\Delta^2\Bigr|
\le\bigl(7+4\log(1+T\log X)\bigr)T\sum_j|B_j|^2.
\tag{1.4}
\]
Thus CL-T\(_0\) on all four terms gives \(\int_T^{2T}|A|^2\ll_\varepsilon T^{1+\varepsilon}\).

**Local shell.** For \(L(u)=\sum_{\Delta\le u}1\) (multiplicity counted) and a log-width-\(1/T\) bin set \(N_j=N(I_j)=L(u_{j+1})-L(u_j)\). Since \(B_j^2\le N_jM_j\) on a block, CL-T follows from a weighted bound \(\sum_jN_jM_j\ll_\varepsilon T^\varepsilon\sum_jM_j\), in particular from \(N_j\ll T^\varepsilon\) uniformly (much stronger than needed). Invariantly, (1.3) is comparable (absolute constants) to the **weighted near-collision energy**
\[
\mathcal E_T(X):=\sum_{\substack{\Delta,\Delta'\le X\\|\log(\Delta/\Delta')|\le1/T}}
r(\Delta)r(\Delta')(\Delta\Delta')^{-1/4}
\le C_\varepsilon T^\varepsilon\sum_{\Delta\le X}r(\Delta)^2\Delta^{-1/2}.
\tag{1.5}
\]
Write CL-T\(_\delta\) for \(\mathcal E_T(X)\le C_\varepsilon T^{\delta+\varepsilon}\sum b_\Delta^2\); on each dyadic block \(D\le\Delta<2D\) this is equivalent to \(\sum_{I_j\subset[\log D,\log2D]}B_j^2\le C_\varepsilon T^{\delta+\varepsilon}\cdot O(1)\).

**Arithmetic structure.** Writing \(x=p+q,\ y=q\),
\[
\Delta=pq(p+q)(p+2q)=xy(x^2-y^2)=\tfrac14\Im(x+iy)^4=uv,
\quad u=p(p+q),\ v=q(p+2q),\ u+v=x^2+y^2.
\tag{1.6}
\]
It is a binary quartic, homogeneous of degree \(4\): \(\Delta(gp,gq)=g^4\Delta(p,q)\), \(r(\Delta)=\sum_{g^4\mid\Delta}r_{\rm prim}(\Delta/g^4)\le d_4(\Delta)\ll_\varepsilon\Delta^\varepsilon\). Also
\(L(u)=ku^{1/2}-k'u^{1/3}+F(u)\) with \(k=\Gamma(1/4)^2/(4\sqrt{2\pi})=1.311028777146\), \(k'=|\zeta(1/3)|(1+2^{-1/3})=1.745916789439\), and Zhai's bounds
\[
|F(u)|\ll u^{23/146}\log^{315/146}u,\qquad
\int_1^M|F(u)|^2du\ll M^{5/4}\log^4M.
\tag{1.7}
\]

## 2. New unconditional theorem: \(T^{4/3+\varepsilon}\)

We use only (1.7). Let \(M(u)=ku^{1/2}-k'u^{1/3}\), increasing for \(u\ge1\). Fix a dyadic block \([D,2D]\), \(u_j=De^{j/T}\) (\(0\le j\le J\), \(J\asymp T\)), \(F_j=F(u_j)\), \(m_j=M(u_{j+1})-M(u_j)\asymp W_j/\sqrt D\asymp\sqrt D/T\), \(W_j=u_{j+1}-u_j\).

**Lemma A (endpoint \(L^2\)).** With \(m\asymp\sqrt D/T\),
\[
\sum_{j=0}^J F_j^2\ll \frac TD\int_D^{2D}F(u)^2du+\frac DT+O(F(D)^2+F(2D)^2).
\tag{2.1}
\]
*Proof.* Since \(L\) is nondecreasing and \(M\) increasing, for \(u\in I_j=[u_j,u_{j+1})\) one has \(F_j-m_j\le F(u)\le F_{j+1}+m_j\). If \(F_j>2m_j\), then \(F(u)>F_j/2\) on \(I_j\), so \(\int_{I_j}F^2\ge W_jF_j^2/4\ge c(D/T)F_j^2\). If \(F_j<-2m_{j-1}\), then on \(I_{j-1}\), \(F(u)\le F_j+m_{j-1}<F_j/2<0\), again giving \(\int_{I_{j-1}}F^2\ge c(D/T)F_j^2\). The rest \(|F_j|\le2m\) gives \(\sum F_j^2\ll Jm^2\ll D/T\). Endpoints are kept separately; summed over dyadic blocks they contribute \(T\sum_D D^{-1/2}|F(D)|^2\ll T\sum_D D^{2\theta-1/2}\log^C D\ll T\log^C T\) since \(2\theta-1/2=-27/146<0\). \(\square\)

**Lemma B (one-sided increment / layer cake).** If real \(x_0,\dots,x_J\) satisfy \(x_{j+1}-x_j\ge-m\), then
\[
\sum_{j=0}^{J-1}(x_{j+1}-x_j)^2
\le 4m\sum_{k=0}^J|x_k|+Jm^2+4x_0^2+4x_J^2.
\tag{2.2}
\]
*Proof.* Write \(\Delta_j=x_{j+1}-x_j\); \(S_-=\sum_{\Delta_j<0}\Delta_j^2\le Jm^2\). For a positive jump \(a=v-u>0\), use \(a^2=2\int_u^v(\lambda-u)d\lambda=2\int_u^v(v-\lambda)d\lambda\), splitting at \(0\) with \(2\int_{[u,v]\cap(-\infty,0]}(\lambda-u)d\lambda+2\int_{[u,v]\cap[0,\infty)}(v-\lambda)d\lambda\le a^2\). For \(\lambda\ge0\), upward crossings of level \(\lambda\) start disjoint excursions \(\{x>\lambda\}\); an excursion entering with height \(h=v-\lambda\) stays above \(\lambda\) for at least \(h/m\) steps because downward steps have size at most \(m\). The final incomplete excursion contributes at most \((x_J-\lambda)_+\). Hence \(\sum_{\text{crossings at }\lambda}h\le mT(\lambda)+(x_J-\lambda)_+\), \(T(\lambda)=\#\{k:x_k>\lambda\}\); integrating \(2\int_0^\infty\) gives \(2m\sum_k(x_k)_++x_J^2\). For \(\lambda<0\), go backwards from each upward crossing: depth \(d=\lambda-u\) forces at least \(d/m\) preceding indices below \(\lambda\), and the initial incomplete excursion integrates to at most \(2x_0^2\); for a jump crossing \(0\), \(a^2\le2(u^2+v^2)\), giving one extra factor \(2\). Thus the total is at most \(4m\sum_k|x_k|+Jm^2+4x_0^2+4x_J^2\), proving (2.2). \(\square\)

**Application.** Apply Lemma B to \(x_j=F_j\): \(F_{j+1}-F_j=N_j-m_j\ge-m\). By Cauchy–Schwarz \(\sum|F_j|\le\sqrt{J\sum F_j^2}\). Using Lemma A and \(\int_D^{2D}|F|^2\le\int_1^{2D}|F|^2\ll D^{5/4}\log^4D\),
\[
S_D:=\sum_j(F_{j+1}-F_j)^2
\ll m\sqrt{J\Bigl(\frac TD\int_D^{2D}F^2+\frac DT\Bigr)}+\frac DT+\text{bdry}
\ll \frac{\sqrt D}{T}\sqrt{T\cdot T D^{1/4}}\log^2D+\frac DT
\ll D^{5/8}\log^2D+\frac DT.
\tag{2.3}
\]
Since \(N_j=m_j+(F_{j+1}-F_j)\), \(\sum_jN_j^2\ll\sum_jm_j^2+S_D\ll D/T+D^{5/8}\log^2D\). On the block \(\Delta\ge D\), so \(B_j^2\le D^{-1/2}N_j^2\) and
\[
\sum_j|B_j|^2\ll D^{-1/2}\Bigl(\frac DT+D^{5/8}\log^2D\Bigr)
=\frac{\sqrt D}{T}+D^{1/8}\log^2D.
\tag{2.4}
\]
Applying (1.4) to the block, adding the diagonal \(T\sum b_\Delta^2\ll TD^\varepsilon\), and summing over dyadic \(D\le X\) (using \(\sum_{D\le X}\sqrt D\ll\sqrt X\) and \(\sum_{D\le X}D^{1/8}\ll X^{1/8}\)) yields
\[
\boxed{\ \int_T^{2T}|P_X(t)|^2dt\ll \log^C T\bigl(\sqrt X+T X^{1/8}\bigr)\ } \tag{2.5}
\]
and the averaged-shell bound (0.3). At \(X=cT^2\), \(\sqrt X\asymp T\), \(TX^{1/8}\asymp T^{5/4}\), giving the first claim of §0.

**Full \(A\).** Use the sharp Stieltjes formula (Round 17/19) at \(\Re s=1/4\):
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac k2\frac{X^{1/2-s}}{s-1/2}
-\frac{k'}3\frac{X^{1/3-s}}{s-1/3}+E_X(s),
\tag{2.6}
\]
with \(\int_T^{2T}|E_X(1/4+it)|^2dt\ll T^2\int_X^\infty|F|^2u^{-3/2}du+TX^{2\theta-1/2}\log^CX\ll T^2X^{-1/4}\log^4X+TX^{-27/146}\log^CX\), using dyadic summation of (1.7); the residue terms contribute \(\ll X^{1/2}/T+X^{2/3}/T\). Combine (2.5) at \(X=T^{8/3}\): \(\sqrt X=TX^{1/8}=T^2X^{-1/4}=T^{4/3}\), boundary \(T^{1-36/73}=T^{37/73}\), residue \(T^{1/3}\). Hence (0.2).

**General \(L^2\) formula.** If \(\int_D^{2D}|F|^2\ll D^\beta\log^C D\) (\(\beta<3/2\)), the same proof gives
\[
\int_T^{2T}|P_X|^2dt\ll\log^C T\bigl(\sqrt X+TX^{(\beta-1)/2}\bigr),\qquad
\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1/(2-\beta)+\varepsilon},
\tag{2.7}
\]
with \(X=T^{2/(2-\beta)}\). For \(\beta=5/4\): \(X=T^{8/3}\), \(\lambda=4/3\). Round 19's exact \(F^2\) integration gives \(\int_U^{2U}|F|^2/U^{5/4}\in[0.117,0.142]\) over eight decades; beating \(4/3\) via this Stieltjes tail requires \(\beta<5/4\) or cancellation in the tail. Perron (Round 16 Theorem 1) with \(\lambda=4/3\) gives \(E=5/14=0.357143\) (old \(211/568=0.371479\)); conditional \(\lambda=1\) gives \(E=1/4\). Both exceed Zhai's \(127/616=0.20617\). Hardy convexity with \((1/4,4/3)\) and Zhai's \(\lambda(24/73)=1\) still minimizes at \(\sigma=24/73\).

## 3. OD-T/CL-T: attempted proofs, exact obstruction, and conditional theorems

### 3.1 What is proved and what remains
- **[PROVED]** (0.3) gives \(\sum_jN_j^2\ll D/T+D^{5/8}\log^2D\) on dyadic blocks. At \(D=cT^2\) this is \(\ll T^{5/4+\varepsilon}\). It is a genuine second-moment local-shell theorem and gives (0.1)–(0.2) without hypotheses.
- **[OPEN]** To reach \(T^{1+\varepsilon}\) on term-\(00\) one needs \(\sum_jN_j^2\ll_\varepsilon T^{1+\varepsilon}\) at \(D\asymp T^2\) (or the weighted version (1.5)); (0.3) stops at \(T^{5/4}\). For all four AFE terms, CL-T\(_0\)/OD-T remains open. CL-T\(_\delta\) gives \(\lambda=1+\delta\) (output §0).

### 3.2 Why pointwise local-shell/lattice methods cannot reach \(T^\varepsilon\)
The shell \(N(I)\) counts lattice points \((p,q)\) in a strip of log-width \(1/T\) around the quartic curve \(\Delta(p,q)=u\). At \(D\asymp P^4\), \(P=D^{1/4}\), the strip has length \(\asymp P\) and normal width \(\asymp1/P\), hence area \(\asymp1\) and expected count \(1\); at \(D=T^2\) this is \(P=T^{1/2}\). Rescaling by \(P\), the problem is lattice points in a strip of width \(1/P\) around the smooth quartic \(xy(x^2-y^2)=\) const. Zhai's pointwise bound gives
\[
N(I)\le C\bigl(\sqrt X/T+X^{23/146}\log^C X\bigr)
=D^{23/146}\log^C D=P^{46/73}\log^C P
\tag{3.1}
\]
at the top scale, i.e. \(T^{23/73}=T^{0.315}\) at \(D=T^2\). Elementary slicing gives \(P\); elementary van der Corput/Poisson over \(p\) recovers only the generic exponent \(P^{2/3}\) (equivalent to \(D^{1/6}\), slightly worse than \(46/73\)); Huxley-type lattice-point bounds give at best \(P^{0.63}\); Jarník's sharp worst-case convex-curve scale is \(P^{2/3}\) for a strip of this width. Proving \(N(I)\ll P^\varepsilon\) would be square-root cancellation for a fixed algebraic plane quartic in very short strips, far beyond current lattice-point technology. Our Lemma B instead proves an averaged square bound; it improves (3.1) in the mean from \(D^{23/73}\) to \(D^{1/8}\), but still power-saving.

### 3.3 Divisor/parameterization and incidence geometry
The identities \(\Delta=uv=xy(x^2-y^2)=\frac14\Im(x+iy)^4\), \(u+v=x^2+y^2\), and \(\Delta(gp,gq)=g^4\Delta(p,q)\) give (1.6) but no cancellation. A near collision between two pairs means two points in a thin slab around a level curve of the smooth genus-3 quartic \(xy(x^2-y^2)=c\). The exact-energy case \(h=0\) is controlled by \(r(\Delta)\le d_4(\Delta)\ll\Delta^\varepsilon\), hence \(\sum_\Delta r(\Delta)^2\le D^\varepsilon\sum r(\Delta)\ll D^{1/2+\varepsilon}\); this is only the diagonal of the near-energy. For \(h\ne0\), the equation \(\Delta(p,q)-\Delta(p',q')=h\) is an inhomogeneous quartic threefold in four variables; no determinant-method bound reaching \(P^{2+\varepsilon}\) (the expected volume) is known. Primitive rational slopes \((p/q,p'/q')\) have minimum separation \(1/(qq')\asymp P^{-2}\), exactly the log-width \(1/T=1/P^2\) at the top scale, so no first-order slope-spacing estimate eliminates collisions. Splitting by \(g=\gcd(p,q)\) leaves the same primitive top-scale problem.

### 3.4 Large sieve, decoupling, bilinear/spectral tools
The frequency set \(\{\log\Delta:\Delta\le X\}\) has minimum spacing \(\asymp1/X\), so the generic Montgomery–Vaughan large sieve gives \((T+X)\sum b_\Delta^2\), far above \(T\log T\). Binning the log-axis at the natural resolution \(1/T\) and using the kernel decay is the sharp refined large sieve; it reduces (1.2) to controlling \(\sum_jB_j^2\) (CL-T). There is no bilinear separation of the form \(\alpha mn\) with the phase \(\log\Delta\), because \(\Delta\) is an irreducible quartic in two variables; the coefficients \(r(\Delta)\) are not multiplicative (\(r(2)=r(3)=0, r(6)=1\)), so no B-process, shifted-convolution, Kuznetsov/spectral, or Euler-product/unfolding estimate applies. Decoupling/higher moments can bound exponential sums with curvature, but the curvature of \(t\log\Delta\) is critical at the top block (\(\partial^2\Phi\asymp1\)), and mean-square fourth-moment input still does not control the signed quadratic form (1.2).

### 3.5 Poisson, van der Corput, and the four dual AFE terms
In the top block \(p,q\asymp T^{1/2}\), the phase \(-t\log\Delta\) has \(\partial_q\log\Delta\asymp T^{-1/2}\) and \(\partial_q^2(-t\log\Delta)\asymp1\): critical curvature. Poisson in \(q\) produces a dual sum of the same length with a Legendre-type phase—exactly the other three balanced-AFE terms—not a shorter sum. Slicing the dual terms by one variable gives at best \(T^{3/2}\), not \(T^{4/3}\); the Stieltjes tail bypasses them and is why our unconditional proof covers all four terms at \(4/3\) but cannot use the CL-T bin mechanism for the dual terms. No known van der Corput/exponent pair beats Zhai's \(23/146\) on these curves.

### 3.6 What would prove the target / weakest clean hypotheses
1. **(CL-T\(_0\)) or (OD-T) for all four balanced-AFE terms** \(\Rightarrow\int_T^{2T}|A|^2\ll_\varepsilon T^{1+\varepsilon}\) and (with RH/384 or Perron) \(O_\varepsilon(X^{1/4+\varepsilon})\).
2. Equivalently (up to constants), prove the weighted near-collision bound (1.5) with \(T^\varepsilon\). This is the minimal clean statement isolated in this round.
3. For term-\(00\) alone, the new averaged bound (0.3) is halfway: it proves CL-T\(_\delta\) for \(\delta=1/4\) on every block, so any improvement of the increment inequality or of Zhai's \(L^2\) input \(\beta<5/4\) propagates immediately: \(\beta\) improvement gives \(\lambda=1/(2-\beta)\); a near-energy improvement to \(T^{1+\varepsilon}\) at \(D\asymp T^2\) gives term-\(00\) sharp polynomial \(T^{1+\varepsilon}\).

## 4. Numerical falsification and diagnostics [NUMERICAL, finite range]

Script `pythagorean_zeta_round23_odt.py`; output `output_round23_odt.txt`.

### 4.1 Verification of the two deterministic lemmas
Synthetic admissible sequences (2000 random plus sawtooth extremals) satisfy (2.2) with max ratio \(0.4974\le1\); in fact they even satisfy the stronger constant-2 version with max ratio \(0.9899\le1\), and the boundary terms are necessary for a final jump, matching the proof. Actual \(F\) blocks at \(T=1000\), exact enumeration \(\Delta\le2\cdot10^9\): for \(D=10^4,\dots,10^9\), \(S_D/(2m\sum|F_j|+Jm^2)\) ranges \(0.62,0.31,0.21,0.12,0.057,0.021\); \(E_{\rm pts}/((T/D)\int_D^{2D}F^2+Jm^2)\) ranges \(0.67,0.71,0.63,0.39,0.13,0.026\); and \(S_D/D^{5/8}=0.189,0.112,0.093,0.068,0.052,0.036\). Exact \(F^2\) integrals are \(1.17\cdot10^4,2.12\cdot10^5,4.49\cdot10^6,7.16\cdot10^7,1.28\cdot10^9,2.29\cdot10^{10}\), confirming the \(D^{5/4}\) scaling.

### 4.2 Cluster ratios up to \(T=3\cdot10^6\)
With \(X=54T^2\) and log-bins of width \(1/T\):
\[
\begin{array}{c|rrrrrrrr}
T&100&10^4&10^5&10^6&2\cdot10^6&3\cdot10^6\\ \hline
\sum B_j^2/\sum M_j&1.5564&1.4583&1.3863&1.3319&1.3177&1.3100\\
\max B_j^2/M_j&9.0&13.0&16.0&17.0&17.0&19.0\\
\max N_j&9&15&17&17&17&19\\
\max r(\Delta)&4&4&5&5&5&5\\
\text{top-block }\sum B^2/\sum M&3.71&4.82&4.99&5.04&5.05&5.06\\
\text{top }\sum N_j^2/T&11.76&13.87&14.23&14.35&14.37&14.38\\
\sum N_j^2/(X/T+X^{5/8})&0.278&0.181&0.120&0.0749&0.0643&0.0587
\end{array}
\]
The global ratio decreases monotonically; the top-block ratio stabilizes near \(5.06\) (average top occupancy \(\sqrt{54}\approx7.35\)); top \(\sum N_j^2/T\) stabilizes near \(14.4\), consistent with \(T^{1+o(1)}\) rather than the proved \(T^{5/4}\). The normalized last row decays, confirming (0.3) is not sharp.

### 4.3 Dyadic profile and additive spikes
At \(T=10^5\), blocks \([D,2D]\) with \(D/T^2=1/16,1/4,1,4,16,27\) give cluster ratios \(1.140,1.308,1.638,2.294,3.610,4.402\) and \(\sum N_j^2/(D/T)=4.31,2.48,1.56,1.09,0.864,0.812\): growth is consistent with continuum occupancy \(1+c\sqrt D/T\), not a power anomaly; the global ratio at \(3\cdot10^6\) is \(1.310\). Direct additive spikes \(N(h)\) over all \(\Delta\le54T^2\) remain at the \(D^{1/4}\) scale:
\[
\begin{array}{c|rrrr}
T&100&200&400&800\\ \hline
\max_{h\ne0}N(h)&101&150&212&314\\
h_{\rm argmax}&3360&13440&174720&1441440\\
\max N(h)/D^{1/4}&3.73&3.91&3.91&4.10
\end{array}
\]
Thus absolute additive energy is genuinely \(\asymp T^2\) (far pairs), and the sign-changing near/far cancellation of Round 19 remains essential; CL-T is a positive near-bin form, unaffected by far-pair spikes.

## 5. Status ledger and exact remaining obstruction

- **[PROVED] Theorem R23.1.** \(\int_T^{2T}|P_X|^2dt\ll\log^C T(\sqrt X+TX^{1/8})\); at \(X=cT^2\), \(\ll T^{5/4+\varepsilon}\).
- **[PROVED] Theorem R23.2.** \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{4/3+\varepsilon}\); general \(L^2\) exponent \(\beta\in(1,3/2)\) gives \(\lambda=1/(2-\beta)\) with \(X=T^{2/(2-\beta)}\).
- **[PROVED] Averaged local shell.** \(\sum_jN_j^2\ll D/T+D^{5/8}\log^C D\); at \(D\asymp T^2\), \(\ll T^{5/4+\varepsilon}\). Unconditional Perron exponent \(E=5/14\).
- **[CONDITIONAL] CL-T\(_\delta\)/OD-T.** CL-T\(_\delta\) for all four balanced-AFE terms \(\Rightarrow\lambda=1+\delta\); CL-T\(_0\)/OD-T \(\Rightarrow T^{1+\varepsilon}\) and \(O_\varepsilon(X^{1/4+\varepsilon})\).
- **[NUMERICAL, finite range]** Cluster ratio \(1.556\to1.310\), max \(N_j=19\), max \(r(\Delta)=5\) for \(T\le3\cdot10^6\); top-block \(\sum N_j^2/T\approx14.4\); additive spikes \(\max N(h)\approx4.1D^{1/4}\).
- **Exact remaining lemma.** For each of the four balanced-AFE double sums, prove
  \[
  \sum_j\Bigl|\sum_{\log\Delta\in I_j}b_\Delta\Bigr|^2
  \ll_\varepsilon T^\varepsilon\sum_\Delta b_\Delta^2
  \qquad(D\le\Delta\le D(1+O(1/T)),\ D\le cT^2),
  \tag{5.1}
  \]
  or its averaged near-collision form (1.5). The new R23 bound proves (5.1) with \(T^{1/4+\varepsilon}\) on term-\(00\); the gap is the last \(T^{1/4}\) in the second moment of local shell occupancy, and the three dual AFE terms remain outside the explicit quartic local-shell framework. No divisor-switching, large-sieve, van der Corput/Poisson, decoupling, B-process/spectral, circle-method, or absolute-energy argument found here closes this gap.
