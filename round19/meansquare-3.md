# Round 19 — Mean square of \(A(s)=\xi_{B_2}(s)\) at \(\Re s=1/4\): a rigorous \(T^{165/119}\) bound and the cluster obstruction
**Date:** 2026-12-30. **Read:** `round18/meansquare-2.md`, `round18/output_round18_meansquare.txt`, `round17/meansquare-proof.md`, `round16/meansquare-14.md`, `round15/growth-3.md`, `round11/close-the-gap.md`.
**Script/output:** `experiments/pythagorean_zeta_round19_meansquare.py` \(\to\) `experiments/output_round19_meansquare.txt` (wall \(5.6\) s). Family 384 is kernel-checked; RH/ERH may be quoted unconditionally. All numerical statements are finite-range; no numerical observation is used as a proof.
## 0. Verdict
1. **[PROVED] New unconditional bound \(\lambda=165/119\approx1.38655\), improving Round 18's \(3/2\).** The cluster/bin argument of Round 18, combined with Zhai's *pointwise* bound \(F(u)\ll u^{23/146}\log^{315/146}u\), gives an unconditional local-shell count and hence a power-saving "weak (CL-T)" without any unproved hypothesis:
   \[
   \int_T^{2T}|A(1/4+it)|^2\,dt\ll_\varepsilon T^{165/119+\varepsilon}
   \qquad(165/119=1.3865546\ldots).
   \tag{0.1}
   \]
   The proof (§2) uses only \(L(u)=k\sqrt u-k'u^{1/3}+F(u)\), Zhai's bounds \(|F|\ll u^{23/146}\log^{315/146}u\) and \(\int_1^M|F|^2\ll M^{5/4}\log^4M\), and the Stieltjes/Plancherel tail of Round 17.
2. **General mechanism.** If \(|F(u)|\ll u^\theta\log^C u\) and \(\int_1^M|F|^2\ll M^\beta\log^C M\) (\(\beta<3/2\)), the same argument gives, for \(\theta\ge(\beta-1)/2\),
   \[
   \alpha=\frac1{\theta+3/2-\beta},\qquad
   \lambda(\theta,\beta)=1+\frac{\theta}{\theta+3/2-\beta}
   =2-\Big(\frac32-\beta\Big)\alpha .
   \tag{0.2}
   \]
   At \((\theta,\beta)=(23/146,5/4)\): \(\alpha=292/119\) and \(\lambda=165/119\). For \(\theta<(\beta-1)/2\) the \(\sqrt X\) term dominates and \(\lambda=1/(2-\beta)=4/3\); thus the Stieltjes/bin route bottoms at \(4/3\). Conjectural \(\theta=1/8\) also gives \(4/3\). The target \(1+\varepsilon\) is obtained directly from (CL-T) on the four balanced-AFE terms, not from the Stieltjes tail at \(X>T^2\).
3. **(OD-T)/(CL-T) remain unproved but are now precisely localized.** The obstruction is the local shell occupancy \(N_j=\#\{(p,q):\log\Delta(p,q)\in[j/T,(j+1)/T)\}\): proving \(N_j\ll T^\varepsilon\) on the relevant weighted average is equivalent to the cluster hypothesis. Numerics up to \(T=10^6\) (\(X=54T^2=5.4\cdot10^{13}\)) show \(\sum B_j^2/\sum M_j\) decreasing \(1.556\to1.332\), \(\max N_j=9\to17\), \(\max B_j^2/M_j=9\to17\): consistent with (CL-T), finite-range only.
4. **Input \(\beta=5/4\) cannot be improved numerically.** Exact piecewise integration of \(F^2\) up to \(U=10^{11}\) gives \(I(U)/U^{5/4}\in[0.117,0.142]\) with log-slopes \(1.20\)–\(1.33\) (last \(1.242\)); \(5/4\) is stable over eight decades.
5. **Transfer/Perron.** The new anchor \(\lambda(1/4)=165/119\) improves the Perron exponent from \(2/5\) to \(211/568\approx0.37148\) (old \(565/1384\)), still above Zhai's \(127/616\approx0.20617\). Hardy convexity with \(\lambda(24/73)=1\) still has minimum \(24/73\). The smoothed weighted theorem \(O(X^{1/8+\varepsilon})\) under RH is unchanged. \(Z_\Delta\) inherits the same \(T^{165/119+\varepsilon}\) mean-square bound on \(\Re s=1/4\); no zero-density improvement at \(\Re s=1/8\).
## 1. Exact statements of (OD-T), (CL-T), and arithmetic structure
### 1.1 Balanced AFE and the four off-diagonal forms
Let \(s=1/4+it\), \(f(x)=(1+x)(1+2x)\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\). With \(u=t+y,\ v=3t-y\),
\[
A(1/4+it)=\frac1{2\pi}\int_{\mathbb R}F(1/4+it,1/4+iy)\,
\zeta(1/2+iu)\zeta(1/2+iv)\,dy+O(e^{-\pi t/2}),
\tag{1.1}
\]
supported on \(0<y<2t\) up to exponential error. Inserting the smooth AFE for each zeta factor with cutoffs \(V_u(n/\sqrt u)\), \(V_{-u}(m/\sqrt u)\) gives four terms \((\varepsilon_1,\varepsilon_2)\in\{0,1\}^2\). The \((0,0)\) term is exactly
\[
P_T(t)=\sum_{n,m\le CT^{1/2}}\alpha_{n,m}(t)\,\Delta_{n,m}^{-1/4}e^{-it\log\Delta_{n,m}},
\qquad \Delta_{n,m}=nm(m+n)(m+2n),
\tag{1.2}
\]
with smooth real \(\alpha=1+O(\eta)\) in the bulk and supported in \(\Delta\le cT^2\). Put
\[
r(\Delta)=\#\{(n,m)\in\mathbb Z_{\ge1}^2:\Delta_{n,m}=\Delta\},\qquad
b_\Delta=r(\Delta)\Delta^{-1/4},
\tag{1.3}
\]
\[
K_T(z)=\int_T^{2T}e^{-itz}dt=\frac{e^{-2iTz}-e^{-iTz}}{-iz},
\qquad |K_T(z)|\le \min\!\Big(T,\frac2{|z|}\Big),
\tag{1.4}
\]
\[
I(P_T)=\int_T^{2T}|P_T(t)|^2dt
=T\sum_{\Delta\le cT^2}b_\Delta^2
+2\Re\sum_{\Delta<\Delta'\le cT^2}b_\Delta b_{\Delta'}K_T\!\Big(\log\frac{\Delta'}{\Delta}\Big).
\tag{1.5}
\]
The other three AFE terms \(P_T^{(1,0)},P_T^{(0,1)},P_T^{(1,1)}\) have the same double-sum shape with modified phases (from \(\arg\chi\)) and weights of size \((\Delta')^{-1/4}\).
**Hypothesis (OD-T) [CONDITIONAL].** For every \(\varepsilon>0\) and every \(c>0\), for each of the four smooth balanced-AFE terms, with \(b_\Delta=r(\Delta)\Delta^{-1/4}\alpha_\Delta\) (\(\alpha_\Delta\) smooth of bounded variation, supported in \(\Delta\le cT^2\)),
\[
\Big|2\Re\sum_{\Delta<\Delta'\le cT^2}
b_\Delta b_{\Delta'}K_T\!\Big(\log\frac{\Delta'}{\Delta}\Big)\Big|
\le C_\varepsilon\,T^{1+\varepsilon}.
\tag{OD-T}
\]
Then \(I(P_T)=T\sum b_\Delta^2+O_\varepsilon(T^{1+\varepsilon})\ll_\varepsilon T^{1+\varepsilon}\) (since \(\sum_{\Delta\le cT^2}b_\Delta^2\asymp\log T\)); applying (OD-T) to all four terms gives \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\).
**Hypothesis (CL-T) [CONDITIONAL].** Partition the log-frequency axis into bins \(I_j=[j/T,(j+1)/T)\) and set
\[
B_j=\sum_{\log\Delta\in I_j}b_\Delta,\qquad
M_j=\sum_{\log\Delta\in I_j}b_\Delta^2
\qquad (B_j>0\ \text{since }b_\Delta\ge0).
\tag{1.6}
\]
For every \(\varepsilon>0\), \(c>0\), \(T\ge2\), \(X\le cT^2\),
\[
\sum_j |B_j|^2\le C_\varepsilon\,T^\varepsilon\sum_{\Delta\le X}b_\Delta^2
\qquad\big(\sum_{\Delta\le X}b_\Delta^2\asymp\log X\big).
\tag{CL-T}
\]
Indeed, for \(|j-k|\le1\) one has \(|K_T|\le T\); for \(|j-k|\ge2\), any \(z=\theta-\theta'\) satisfies \(|z|\ge(|j-k|-1)/T\), so \(|K_T(z)|\le2T/(|j-k|-1)\). With \(J\le1+T\log X\),
\[
\Big|I(P_T)-T\sum_\Delta b_\Delta^2\Big|
\le \big(7+4\log(1+T\log X)\big)\,T\sum_j|B_j|^2
\tag{1.7}
\]
(using \(2|B_jB_k|\le B_j^2+B_k^2\) and \(\sum_{m\le J}1/m\le1+\log J\)). Thus (CL-T) gives \(I(P_T)\ll_\varepsilon T^{1+\varepsilon}\) for the sharp term, and analogous cluster bounds on the three dual terms give (MS\(_{14}\)).
### 1.2 Arithmetic structure of \(\Delta=pq(p+q)(p+2q)\)
Write \(x=p+q,\ y=q\); then
\[
\Delta=pq(p+q)(p+2q)=xy(x^2-y^2)=u\,v,\qquad
u=p(p+q),\quad v=q(p+2q),\quad u+v=x^2+y^2.
\tag{1.8}
\]
It is the area of the integer right triangle \((x^2-y^2,2xy,x^2+y^2)\), homogeneous of degree \(4\):
\[
\Delta(gp,gq)=g^4\Delta(p,q),\qquad
r(\Delta)=\sum_{g^4\mid\Delta}r_{\rm prim}(\Delta/g^4),
\tag{1.9}
\]
where \(r_{\rm prim}(n)=\#\{(p,q):\gcd(p,q)=1,\ \Delta(p,q)=n\}\). Since \(p,q,p+q,p+2q\) are four positive divisors of \(\Delta\),
\[
r(\Delta)\le d_4(\Delta)\ll_\varepsilon \Delta^\varepsilon,
\tag{1.10}
\]
where \(d_4\) is the 4-fold divisor function (inject \((p,q)\mapsto(p,q,p+q,p+2q)\)). Consequently
\[
\sum_{\Delta\le X}r(\Delta)^2\Delta^{-1/2}
\le X^\varepsilon\sum_{\Delta\le X}\frac{r(\Delta)}{\sqrt\Delta}
\ll X^\varepsilon\log X
\tag{1.11}
\]
by partial summation from \(L(X)=\sum_{\Delta\le X}r(\Delta)\asymp\sqrt X\).
**Local shell lemma [PROVED].** For any interval \(I=[U,Ue^{1/T}]\),
\[
N(I):=\sum_{\Delta\in I}r(\Delta)=L(Ue^{1/T})-L(U)
\le C\Big(\frac{\sqrt X}{T}+X^{23/146}\log^{315/146}X\Big)
\qquad(U\le X).
\tag{1.12}
\]
*Proof.* \(L(ue^{1/T})-L(u)=k\sqrt u(e^{1/(2T)}-1)-k'u^{1/3}(e^{1/(3T)}-1)+F(ue^{1/T})-F(u)\). The \(k'\)-term is negative, \(e^{1/(2T)}-1\le1/T\), and \(|F|\ll u^{23/146}\log^{315/146}u\). \(\square\)
At \(X\le cT^2\), (1.12) gives \(N(I)\le C_c T^{23/73}\log^{315/146}T\), the rigorous weak cluster bound; (1.10)–(1.12) imply
\[
\sum_j|B_j|^2\le\max_j N(I_j)\sum_jM_j
\ll X^\varepsilon\log X\Big(\frac{\sqrt X}{T}+X^{23/146}\log^{315/146}X\Big)
\tag{1.13}
\]
by Cauchy–Schwarz in each bin. The gap between (1.13) and (CL-T) is exactly the factor \(X^{23/146}\) (or \(T^{23/73}\) at \(X\asymp T^2\)).
**Additive energy / spikes.** Let \(N_D(h)=\#\{(\Delta,\Delta'):\Delta\ne\Delta',\ \Delta'-\Delta=h,\ \Delta,\Delta'\in[D,2D]\}\) with multiplicity. Numerically (output §3d) \(\max_{h\ne0}N(h)\approx3.7\)–\(4.1\,D^{1/4}\) for \(T=100\)–\(800\), so \(N_D(h)\) is not \(D^{o(1)}\); absolute additive-energy estimates cannot reach (CL-T) and stop at the \(T^{3/2}\) scale. Near/far signed pieces cancel: at \(T=800\), near \(=+5158.6\), far \(=-5490.2\), total \(-331.5\).
## 2. Proof of the new unconditional bound \(T^{165/119+\varepsilon}\) [PROVED]
### 2.1 Truncated polynomial via bins
**Theorem A\('\).** For every \(T\ge2\) and \(1\le X\le T^{73/25}\),
\[
\int_T^{2T}\Big|\sum_{\Delta\le X}r(\Delta)\Delta^{-1/4-it}\Big|^2dt
\ll_\varepsilon \big(\sqrt X+T X^{23/146}\big)X^\varepsilon\log^{C}T.
\tag{2.1}
\]
In particular at \(X=cT^2\), this is \(\ll_\varepsilon T^{1+23/73+\varepsilon}\) (\(1+23/73=96/73\approx1.315\)), improving the slicing bound \(T^{3/2}\log^2T\) of Round 17/18.
*Proof.* Apply (1.7) with bins of log-width \(1/T\). By (1.13),
\[
\int_T^{2T}|P_X|^2dt
\ll T\log(T\log X)\sum_j|B_j|^2+T\sum_\Delta b_\Delta^2
\ll_\varepsilon X^\varepsilon\log^C T\big(\sqrt X+T X^{23/146}\big).
\]
(The term \(T\sum b_\Delta^2\ll T X^\varepsilon\log X\) is absorbed.) \(\square\)
### 2.2 Stieltjes tail and optimization
Use the sharp-cutoff formula (Round 17 (2.3)–(2.4)):
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac k2\frac{X^{1/2-s}}{s-1/2}
-\frac{k'}3\frac{X^{1/3-s}}{s-1/3}+E_X(s),
\tag{2.2}
\]
with
\[
\int_T^{2T}|E_X(1/4+it)|^2dt
\ll T^2\int_X^\infty|F(u)|^2u^{-3/2}du+T X^{2\theta-1/2}\log^{2A}X.
\tag{2.3}
\]
By Zhai's \(L^2\) bound \(\int_1^M|F|^2\ll M^{5/4}\log^4M\), dyadic summation gives
\[
\int_X^\infty|F(u)|^2u^{-3/2}du\ll X^{-1/4}\log^4X,
\tag{2.4}
\]
so the main tail is \(T^2X^{-1/4}\log^4X\), the boundary term is \(T X^{2\theta-1/2}\log^{C}X=T X^{-27/146}\log^{C}X\), and the residue terms contribute \(\ll T(X^{1/4}/T)^2=X^{1/2}/T\).
Choose \(X=T^\alpha\) with \(\alpha=292/119\) (admissible since \(292/119=2.454<73/25=2.92\)). Balance (2.1) and (2.4):
\[
T X^{23/146}=T^2X^{-1/4}
\iff \alpha\Big(\frac{23}{146}+\frac14\Big)=1
\iff \alpha=\frac{292}{119}.
\]
The common exponent is \(1+\frac{23}{146}\alpha=1+\frac{46}{119}=\frac{165}{119}=2-\frac{\alpha}{4}\). The boundary exponent is \(1-\frac{27}{146}\alpha=1-\frac{54}{119}=\frac{65}{119}\), and the residue exponent is \(\frac{\alpha}{2}-1=\frac{27}{119}\), both strictly smaller. Hence (0.1). \(\square\)
**General formula.** With \(|F|\ll u^\theta\log^C u\), \(\int_1^M|F|^2\ll M^\beta\log^C M\) (\(\beta<3/2\), provided the optimizing \(\alpha=1/(\theta+3/2-\beta)\le73/25\)), balancing \(TX^\theta\) and \(T^2X^{\beta-3/2}\) gives (0.2):
\[
\begin{array}{c|c|c|c}
\text{input}&(\theta,\beta)&\alpha&\lambda\\ \hline
\text{Zhai proved}&(23/146,5/4)&292/119&165/119=1.3866\\
\text{Huxley generic convex }(\theta=1/6)&(1/6,5/4)&12/5&7/5=1.4\\
\text{conjectural }F\ll u^{1/8+\varepsilon}&(1/8,5/4)&8/3&4/3=1.3333\\
\text{any }\theta<1/8\ (\sqrt X\text{-dominated})&-&8/3&4/3=1.3333\\
\text{(CL-T) on all four AFE terms (direct)}&-&-&1
\end{array}
\tag{2.5}
\]
Even the natural conjectural pointwise exponent \(1/8\) gives only \(T^{4/3+\varepsilon}\), and smaller \(\theta\) does not help in the Stieltjes/bin route because the \(\sqrt X\) term takes over; reaching \(1+\varepsilon\) requires the cluster hypothesis (CL-T) on the four balanced-AFE terms, not merely a better global \(F\) exponent.

### 2.3 Sigma-dependent bound and sharpness
The same bin estimate at \(s=\sigma+it\) gives \(\lambda(\sigma)\le165/119-\frac{584}{119}(\sigma-\frac14)\), which reaches \(1\) exactly at \(\sigma=24/73\). This coincides with the Hardy convexity line through \((1/4,165/119)\) and Zhai's point \((24/73,1)\); no unweighted exponent beyond \(24/73\) is obtained from Perron, and certainly not beyond Zhai's \(127/616\).

## 3. Attempts at (OD-T)/(CL-T) and why they fail

- **Divisor switching.** \(\Delta=uv\) with \(u=p(p+q),v=q(p+2q)\) separates the *value* but not the phase \(\log\Delta=\log u+\log v\); \((p,q)\mapsto(u,v)\) is a sparse nonlinear lattice map with Jacobian \(\asymp p^2+q^2\). For fixed \(p\), \(p\mid u\) and \(q=u/p-p\), but summing over divisors gives only (1.10), not near-pair cancellation. No exponent below \(23/146\) in local shells is obtained.
- **Double large sieve.** Frequencies \(\log\Delta\) have minimum spacing \(\asymp1/X\), so the generic bound is \((T+X)\sum b_\Delta^2\), far too large. The bin method (1.7) is the sharp refined large sieve; the only obstruction is \(N_j\), bounded by (1.12).
- **Van der Corput / Poisson.** On the top block \(p,q\asymp T^{1/2}\), \(\partial^2(-t\log\Delta)\asymp t/p^2\asymp1\): critical curvature. Poisson in \(q\) produces a dual sum of the same length \(T^{1/2}\) with Legendre phase (the dual AFE terms). Local crossing discrepancy via van der Corput on the level curve \(q_p(u)\) gives \(\sqrt T\) (at \(X\asymp T^2\)), worse than (1.12)'s \(T^{23/73}=T^{0.315}\). The random crossing model predicts variance \(\sqrt u/T\), fluctuation \(u^{1/4}T^{-1/2}\); proving this square-root cancellation in the local crossing count is exactly the missing input.
- **B-process / Deshouillers–Iwaniec / Kuznetsov.** Coefficients \(r(\Delta)r(\Delta+h)\) are not multiplicative (\(r(2)=r(3)=0\), \(r(6)=1\)), the phase \(\log(1+h/\Delta)\) is nonlinear in the pair, and \(A(s)\) has no Euler product or Rankin–Selberg unfolding. No shifted-convolution/spectral estimate applies.
- **Circle method / bilinear forms.** There is no bilinear separation of \(\Delta=pq(p+q)(p+2q)\) adapted to \(\Delta-\Delta'=h\); the quartic form is not a product of two variables with a separated phase.
- **Multiplicity structure.** \(r(\Delta)\le d_4(\Delta)\ll\Delta^\varepsilon\) and \(\Delta(gp,gq)=g^4\Delta(p,q)\) only contribute \(X^\varepsilon\); numerically \(\max r(\Delta)=4\) for \(\Delta\le10^8\). This does not shrink local shell spikes enough to prove (CL-T).
- **Improving \(\beta\) or \(\theta\).** Exact \(F^2\) integration to \(U=10^{11}\) (output §2) gives \(\beta=5/4\) with no downward drift; improving \(\theta\) beyond Zhai's \(23/146\) is a lattice-point/exponential-sum problem not solved here. Under conjectural \(\theta=1/8\), (2.5) gives only \(T^{4/3+\varepsilon}\).

## 4. Numerical validation [NUMERICAL, finite range only]

### 4.1 Cluster diagnostics up to \(T=10^6\)
For \(X=54T^2\), bins of log-width \(1/T\) (output §3a):
\[
\begin{array}{c|rrrrrrr}
T&100&800&6400&10^4&10^5&3\cdot10^5&10^6\\ \hline
\sum M_j&6.56&9.37&12.14&12.74&15.77&17.21&18.79\\
\sum B_j^2/\sum M_j&1.556&1.526&1.468&1.458&1.386&1.359&1.332\\
\max_j B_j^2/M_j&9.0&10.0&12.8&13.0&16.0&16.0&17.0\\
\max_j N_j&9.0&12.0&16.0&15.0&17.0&16.0&17.0\\
\max r(\Delta)&4&4&4&4&5&5&5
\end{array}
\]
The cluster ratio decreases monotonically and \(\max N_j\) grows very slowly (\(9\to17\) over four decades of \(T\)), far below the rigorous worst-case bound \(X^{23/146}\log^{315/146}X\) (about \(8\) at \(T=100\) and \(145\cdot\log^C\) at \(T=10^6\)). This strongly supports (CL-T) in finite range. Bin-width robustness at \(T=10^4\): widths \(0.5/T,1/T,2/T,4/T\) give \(\sum B^2/\sum M=1.228,1.458,1.915,2.829\) and \(\max N=10,15,19,32\); the width \(1/T\) is the natural sharp scale.

### 4.2 Signed off-diagonal via NUFFT and additive spikes
NUFFT up to \(T=40000\) (output §4) gives signed OD/diag \(-0.1316,-0.0439,-0.0443,-0.0234,-0.0190,+0.0065,+0.0064,-0.0001,-0.0041\) at \(T=200,\ldots,40000\), with \(I(P_T)/(T\log T)\to\approx1.38\). The sign changes and magnitude is small, consistent with (OD-T). Exact kernel sums (output §3d) for \(T=100,200,400,800\) give true absolute off-diagonal/diag \(15.1,16.1,16.9,17.6\) and loose \(\min(T,X/h)\) ratios \(83.5,117.7,164.5,228.4\); spikes \(\max N(h)/D^{1/4}=3.73,3.91,3.91,4.10\). Near and far signed pieces nearly cancel (\(+5158.6\) vs \(-5490.2\) at \(T=800\)). Thus absolute additive energy is genuinely of size \(\asymp T^2\) and cannot prove (CL-T).

### 4.3 \(F^2\) scaling
Exact integration (output §2): \(I(U)/U^{5/4}=0.1277,0.1171,0.1192,0.1420,0.1272,0.1276,0.1290,0.1282,0.1260\) at \(U=10^3,\ldots,10^{11}\), log-slopes \(1.212,1.258,1.326,1.202,1.251,1.255,1.247,1.242\). The exponent \(5/4\) is stable; no evidence for \(\beta<5/4\).

## 5. Consequences and transfer

- **\(Z_\Delta(s)=A(s)/[(1+2^{-2s})\zeta(4s)]\).** On \(\Re s=1/4\), \(4s=1+4it\), and the standard zero-free-region bound gives \(|1/\zeta(1+4it)|\ll\log^C t\) (under RH, \(t^\varepsilon\)). Hence \(\int_T^{2T}|Z_\Delta(1/4+it)|^2dt\ll_\varepsilon T^{165/119+\varepsilon}\). No new zero-density estimate near \(\Re s=1/8\) follows; the new bound only gives a mean-square upper bound on \(\Re s=1/4\) (and \(\lambda(\sigma)\le165/119-\frac{584}{119}(\sigma-1/4)\) for \(\sigma\ge1/4\), reaching \(1\) at \(24/73\)).
- **Perron/unweighted.** Under RH/384 and (MS\(p\)) at \(\sigma_0=1/4\), \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{(\lambda-1/2)/(\lambda+1)+\varepsilon})\). New \(\lambda=165/119\) gives \(E=211/568\approx0.37148\), improving \(2/5\) and \(565/1384\), still worse than Zhai's \(127/616\approx0.20617\). Hardy convexity with \(\lambda(24/73)=1\) has minimum \(E=24/73\) at \(\sigma=24/73\); no unweighted improvement.
- **Weighted averaged theorem.** Round 11's smoothed theorem \(S_w(X)=\frac c2\tilde w(1/2)X^{1/2}-\frac{c'}3\tilde w(1/3)X^{1/3}+O_{w,\varepsilon}(X^{1/8+\varepsilon})\) under RH uses only polynomial vertical bounds; the new mean-square bound does not improve it (already optimal exponent \(1/8\)).
- **Benchmarks.** \(E_8\) all: \(C_{E8}=13.853677240885769\ldots\), exponent \(8\); \(E_8\) primitive diverges on \(\Re=1/4\); holomorphic cusp line: \(\sim\frac32C_fT^2\) (exponent \(2\)); signed \(Z=\zeta(2s)/\zeta(s)\): exponent \(1/2\) with log; resonant provable \(Z_{\rm res}=\zeta(2s)^2\): \(\sim\frac1{2\pi^2}T\log^4T=T^{1+o(1)}\). The new exponent \(165/119=1.3866\) sits between signed \(Z\) (\(1/2\)) and cusp (\(2\)), far below \(E_8\) (\(8\)).

## 6. Status ledger and exact remaining obstruction

- **[PROVED] Theorem A\('\).** \(\int_T^{2T}|P_X|^2dt\ll_\varepsilon(\sqrt X+TX^{23/146})X^\varepsilon\log^CT\) for \(X\le T^{73/25}\); at \(X=cT^2\), \(T^{1+23/73+\varepsilon}\).
- **[PROVED] Theorem A\(^{\prime\prime}\).** \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{165/119+\varepsilon}\), with general formula \(\lambda=1+\theta/(\theta+3/2-\beta)\).
- **[PROVED] Arithmetic/local-shell.** \(r(\Delta)\le d_4(\Delta)\ll\Delta^\varepsilon\), \(\sum_{\Delta\le X}r^2\Delta^{-1/2}\ll X^\varepsilon\log X\), and \(N(I)\le C(\sqrt X/T+X^{23/146}\log^{315/146}X)\).
- **[CONDITIONAL] (OD-T)/(CL-T).** Either implies \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\); (CL-T) also gives the sharp term-\(00\) polynomial. Conditional on a proof of \(F\ll u^{1/8+\varepsilon}\), (2.5) gives \(T^{4/3+\varepsilon}\).
- **[NUMERICAL]** Cluster ratio \(1.556\to1.332\), \(\max N_j\le17\) for \(T\le10^6\); signed OD small and sign-changing; true absolute OD/diag \(15\)–\(18\); spikes \(N(h)\approx4D^{1/4}\); \(\beta=5/4\) stable to \(U=10^{11}\).
- **Exact obstruction.** Prove a weighted local-shell bound \(\sum_j N_jM_j\ll_\varepsilon T^\varepsilon\sum_jM_j\) (or \(N_j\ll T^\varepsilon\) on average), equivalently square-root cancellation in the crossing count \(N_j=\sum_{p\le X^{1/4}}\mathbf 1\{\Delta(p,q)\in I_j\}\). The best rigorous substitute is the pointwise \(F\)-bound (1.12), which yields exactly \(165/119\). Proving (OD-T) directly would also suffice; no known divisor-switching, large-sieve, van der Corput/Poisson, B-process, spectral, circle-method or absolute-energy argument closes this gap.
