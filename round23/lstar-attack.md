# Round 23 — Fresh attack on \((L^*)\) for \(A(s)=\xi_{B_2}(s)\)

**Date:** 2026-12-31. **Scope:** new files under `~/newmath`; `~/lean` untouched.
**Read:** `round14/growth-2.md`, `round15/growth-3.md`, `round13/growth-attack.md`, `round11/close-the-gap.md`, `round21/pgl-height-zeta.md`, `round22/pgl-general.md`, `round15/theta-lattices.md`, `round16/cusp-forms.md`, `round13/erh-384-check.md`, `round16/meansquare-14.md`, `round17/meansquare-proof.md`, `round19/meansquare-3.md`.
**Script/output:** `experiments/pythagorean_zeta_round23_lstar.py` \(\to\) `experiments/output_round23_lstar.txt` (exit 0, 105 s). Family 384 is kernel-checked, but Theorem 1 below is unconditional (only Zhai's published bounds enter).

## 0. Verdict box

1. **No proof of \((L^*)\) or of the mean-square substitute (5.1); no new pointwise exponent** on any line \(\Re s=1/8+\delta\). Best pointwise bounds remain Zhai \(p_Z=4/3-8\sigma/3\) and Round-13 \(p_{\rm RH}=3/2-4\sigma\) on \((1/8,1/4]\), \(1-2\sigma\) on \([1/4,1/2]\), both \(\to1\) at \(\sigma\downarrow1/8\).
2. **New unconditional mean-square envelope [PROVED].** With \(L(u)=\sum_{\Delta\le u}1=ku^{1/2}-k'u^{1/3}+F(u)\), Zhai's \(\theta=23/146\) (\(|F|\ll u^\theta\log^C u\)) and \(\beta=5/4\) (\(\int_1^M|F|^2\ll M^\beta\log^4M\)), the Stieltjes formula, a local-shell cluster bound and Plancherel give, for every \(\sigma\in(23/146,1/4]\) and \(\varepsilon>0\),
   \[
   \int_T^{2T}|A(\sigma+it)|^2\,dt\ll_{\sigma,\varepsilon}T^{\lambda(\sigma)+\varepsilon},\qquad
   \lambda(\sigma)=\frac{311}{119}-\frac{584}{119}\sigma=2+\frac{292}{119}\Bigl(\frac14-2\sigma\Bigr).
   \tag{0.1}
   \]
   Combined with Hardy convexity and Zhai's \(\lambda(24/73)\le1\), (0.1) extends to \(\sigma\in[1/4,24/73]\). It improves Round 15's envelope on \((1/8,24/73]\): \(\lambda(1/4)=165/119\approx1.3866\) (reproving Round 19), \(\lambda(0.2)=1.632\) (old \(2.264\), RH-pointwise \(2.400\)), and \(\lambda\to2^-\) as \(\sigma\downarrow1/8\). No unweighted gain results.
3. **Conditional square-root theorem [CONDITIONAL].** Granting the natural optimistic input \(F\ll u^{1/8+\varepsilon}\) (\(\theta=1/8\)) and \(\beta=5/4\), the same proof gives \(\lambda(\sigma)=8/3-(16/3)\sigma\) on \((1/8,1/4]\), so \(\lambda(1/4)\le4/3\); still \(\lambda(1/8)=2\), not \((MS)\). More generally \(\lambda_{\theta,\beta}(1/8)=1\) forces \(\theta=-1/4\), independent of \(\beta\), impossible for the lattice remainder \(F\) (RMS \(\asymp u^{1/8}\)).
4. **Rational-scale sharp models and obstructions [PROVED/MODEL].** PGL \(Z_d(s)=F_d(q^{s/d})\) is bounded on \(\Re s=1/(2d)\) (max \(0.766,0.052,0.00065\) for \(d=2,3,4,q=2\)), so \((L^*)\) is trivial there. An explicit elliptic function-field model \(Z_E(s)/Z_E(ds)\) has nonnegative coefficients, scaled zeros on \(\Re s=1/(2d)\), and an exact partial-fraction unweighted \(O(X^{1/(2d)})\) theorem for all \(d\ge2\). Conversely \(A(s)\) is not rational in any \(e^{cs}\) (infinitely many real poles \(k/3\), \(k\le1\), \(k\equiv1,5\pmod6\)), and its pole set admits no reflection \(s\mapsto\alpha-s\). Positivity is not the obstruction; non-rationality/non-prehomogeneity and the non-rational Mellin kernel are.
5. **Numerics [FINITE RANGE].** Au's Mellin–Barnes continuation validated against Stieltjes and evaluated at \(t=10\) for \(0.05\le\sigma\le0.40\): \(|A|\) rises smoothly and monotonically through \(1/8\) (\(1.331\) at \(0.13\to1.379\) at \(0.125\to1.428\) at \(0.12\to2.321\) at \(0.05\)), with no symmetry or branch point. Stieltjes fits at \(\sigma=0.126,\ldots,0.25\) track \(1-4\sigma\) (at \(0.126\): RMS exponent \(0.57\pm0.15\) vs \(0.496\); at \(0.20\): \(0.289\pm0.113\) vs \(0.200\)), far from \(p_Z=0.997\)/\(0.800\), with drift medians \(3\times10^{-2}\)–\(3.5\times10^{-3}\) and \(X=10^{15}\to10^{16}\) subset differences \(\le6.3\%\).

## 1. Reformulation across all available representations

### 1.1 Double sum, Euler–Maclaurin, and the root-system/PGL face analogy
Write \(\Delta(p,q)=pq(p+q)(p+2q)=xy(x^2-y^2)\) (\(x=p+q,y=q\)). For \(\Re s>1/2\) the sum is absolute; Stieltjes summation gives, exactly for \(\Re s>\theta\),
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac{k}{2}\frac{X^{1/2-s}}{s-1/2}-\frac{k'}{3}\frac{X^{1/3-s}}{s-1/3}+s\int_X^\infty F(u)u^{-s-1}\,du .
\tag{1.1}
\]
Zhai's \(\theta=23/146\), \(\beta=5/4\) remain the only explicit controls on \(F\). Matuzas (arXiv:2607.12728v2) compares the \(B_2\) Witten lattice sum with its chamber integral \(J(s)=\int_{[1,\infty)^2}P^{-s}\) and controls the difference by boundary face sums (fixing one coordinate), convergent at critical abscissa \(1/2\) because face exponents are \(3/2\). This is the same "face" language as the PGL root-system theorem, but the analytic content is opposite:

| family | summand | generating object | vertical behaviour on \(1/(2d)+it\) |
|---|---|---|---|
| PGL \(Z_{G,\omega}\) (Rounds 21–22) | \(q^{s\langle\omega,\lambda\rangle}/|\mathrm{Aut}(E_\lambda)|\) | finite rational function of \(w=q^{s/D}\) | bounded away from pole lattices; \((L^*)\) trivial |
| function-field \(Z_E(s)/Z_E(ds)\) | \(q^{-ns}\), rational recurrence | rational in \(w=q^{-s}\) | rational; exact partial fractions |
| \(A(s)=\xi_{B_2}(s)\) | \(\prod_{\alpha>0}\langle\lambda,\alpha^\vee\rangle^{-s}\) | 2D Mellin kernel \(F_f(s,z)\), non-rational | nontrivial \(t\)-growth; no finite rational face sum |

The PGL face theorem expands geometric series over Levi strata because the weight is \(q^{s\langle\omega,\lambda\rangle}\); for \(A\) the weight is the algebraic power \(P(\lambda)^{-s}\), so faces are 1D cubic zeta sums with abscissa \(1/3\), divergent near \(1/8\) and non-rational. No rational decomposition of \(B_2\) missed in Rounds 21–22 exists (see §3.3).

### 1.2 Au/BBBF Mellin–Barnes and chirp obstruction
With \(f(x)=(1+x)(1+2x)\),
\[
F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx=2^{-z}B(z,2s-z)\,{}_2F_1(s,z;2s;\tfrac12),\quad 0<\Re z<2\Re s,
\]
and \(A(s)=\frac1{2\pi i}\int_{(c)}F(s,z)\zeta(s+z)\zeta(3s-z)\,dz\) plus exponentially small residues. Stationary phase gives \(\int_{\mathbb R}|F(s,c+iy)|dy\asymp t^{1/2}\) (round 13 correction), so the absolute bound is \(t^{1/2+\mu(\sigma+c)+\mu(3\sigma-c)}\); Round 13's RH value \(p_{\rm RH}=3/2-4\sigma\) is best from pointwise zeta bounds. The chirp cancellation condition (3.2) of Round 14 remains the missing estimate; even if true it yields \(p_{\rm cand}=\max(0,1-4\sigma)\), which at \(1/8\) is \(1/2>0\), so the chirp law would not imply \((L^*)\) either.

### 1.3 Mordell–Tornheim, Shintani, prehomogeneous obstruction
BBBF express \(A\) as a finite sum of \(\zeta_{MT,2}(s,s-k,2s+k)\) plus an integral; known MT\(_2\) mean-square theorems require \(\sigma>1/2\) or domains empty near \(1/8\). KMT's functional relations are homogeneous value relations among multivariable root-system zetas, not a one-variable FE \(s\mapsto\alpha-s\) for the diagonal \((s,s,s,s)\). Shintani's binary-cubic zeta has a degree-4 FE because binary cubics are prehomogeneous (\(\dim V=4=\dim GL_2\)); binary quartics have \(\dim V=5>\dim GL_2=4\), with a 1-parameter \(j\)-invariant moduli, hence no Sato–Shintani prehomogeneous FE. Even granting a degree-4 FE, Hough–Lee's \(\tau^{98/99+\varepsilon}\) is far from \(t^\varepsilon\) and does not address lines near \(1/8\).

### 1.4 Angular Hecke expansion and exact GRH/Lindelöf exponent
On \(\Re s>1/2\) (Abel sense),
\[
A(s)=\frac{4^s}{8}\sum_{k\in\mathbb Z}a_k(s)\bigl[L_k(2s)-4(1+2^{-2s})\zeta(4s)\bigr],\qquad a_k(s)\sim C_s k^{s-1}.
\tag{1.2}
\]
Using the Hecke FE turns the summand into \(a_k(s)\frac{\Gamma(1-2s+4|k|)}{\Gamma(2s+4|k|)}L_{-k}(1-2s)\asymp k^{-3\sigma}L_{-k}(1-2s)\). For \(\sigma\in(1/8,1/4)\), \(\Re(1-2s)=1-2\sigma\in(1/2,3/4)\); verified GRH/ERH (384) gives zero location and optimistically uniform weight-aspect RH/Lindelöf \(|L_{-k}(1-2s)|\ll(k+|t|)^\varepsilon\). The absolute series is then \(\ll\sum k^{-3\sigma+\varepsilon}\), convergent only for \(\sigma>1/3\). A weight power saving \(|L_{-k}|\ll k^{-\delta}\) extends absolute convergence to \(\sigma>(1-\delta)/3\); reaching \(1/8\) needs \(\delta>5/8\), a uniform decay of Hecke values in the weight, contradicted by their typical mean square and unavailable from GRH. Thus GRH/Lindelöf/subconvexity in \(t\) do not help the angular route; the missing input is cancellation in the \(k\)-sum (Fourier coefficients of \(|\sin4\phi|^{-s}\)), not zero location.

## 2. New rigorous bounds

### 2.1 Theorem 1 (unconditional mean-square envelope)
**Theorem 1.** Let \(\sigma\in(23/146,1/4]\). For every \(\varepsilon>0\),
\[
\int_T^{2T}|A(\sigma+it)|^2\,dt\ll_{\sigma,\varepsilon}T^{\lambda(\sigma)+\varepsilon},\qquad
\lambda(\sigma)=2+\frac{\beta-2\sigma-1}{\theta+3/2-\beta}=\frac{311}{119}-\frac{584}{119}\sigma,
\tag{2.1}
\]
with \(\theta=23/146,\beta=5/4\). Hardy convexity plus Zhai's \(\lambda(24/73)\le1\) extends the same line to \(\sigma\in[1/4,24/73]\).

*Proof.* Put \(\alpha=1/(\theta+3/2-\beta)=292/119\), \(X=T^\alpha\); then \(2\theta\ge\beta-1\), \(X\le T^3\) and \(\sqrt X/T\le X^\theta\), so the local-shell term dominates the diagonal loss. (i) Boundary terms in (1.1) have squared \(t\)-mean \(O(X^{1-2\sigma}/T)\), negligible. (ii) Partial sum: partition \(\log\Delta\) into bins of width \(1/T\), with \(N_j=\#\{\Delta\text{ in bin}\}\), \(M_j=\sum r(\Delta)\Delta^{-2\sigma}\), \(B_j=\sum r(\Delta)\Delta^{-\sigma}\). Then \(\int|P_X|^2\ll T\log(T\log X)\sum B_j^2\), \(B_j^2\le N_jM_j\), and the local-shell lemma gives \(N_j\ll\sqrt X/T+X^\theta\log^C X\ll X^\theta\log^C X\). Partial summation from \(L(u)\ll u^{1/2}\) gives \(\sum_jM_j\ll X^{1/2-2\sigma}\) for \(\sigma<1/4\) (log at \(1/4\)). Hence \(\int|P_X|^2\ll T X^{\theta+1/2-2\sigma}\log^C\). (iii) Tail: with \(H(w)=F(e^w)e^{-\sigma w}\), Plancherel gives
\[
\int_T^{2T}|E_X|^2dt\le4T^2\int_{\mathbb R}|\widehat H(t)|^2dt\ll T^2\int_X^\infty|F(u)|^2u^{-2\sigma-1}du\ll T^2X^{\beta-2\sigma-1}\log^4X,
\]
using dyadic summation of Zhai's \(\int_1^M|F|^2\ll M^\beta\log^4M\), convergent for \(\sigma>(\beta-1)/2=1/8\). By choice of \(X\) both exponents equal \(\lambda(\sigma)\) in (2.1); the boundary term is lower order. \(\square\)
The proof is unconditional (only Zhai's bounds and no RH); logarithms are absorbed into \(T^\varepsilon\).

For reference, the local-shell input used in step (ii) is the explicit bound
\[
N(I)=\sum_{\Delta\in I}r(\Delta)=L(Ue^{1/T})-L(U)\ll \frac{\sqrt U}{T}+U^{\theta}\log^{C}U\qquad(I=[U,Ue^{1/T}]),
\]
obtained directly from \(L(u)=ku^{1/2}-k'u^{1/3}+F(u)\); at \(X=T^{292/119}\) its second term is
\(X^{\theta}=T^{46/119}\), dominating \(X^{1/2}/T=T^{27/119}\). The Plancherel tail uses
\(\int_X^\infty|F|^2u^{-2\sigma-1}du\ll X^{\beta-2\sigma-1}\log^4X\), whose exponent is
negative precisely for \(\sigma>1/8\). Both terms balance at the same
\(X=T^{1/(\theta+3/2-\beta)}\), independent of \(\sigma\), which is why the resulting
envelope (2.1) is a single straight line joining \((1/8,2)\) to \((24/73,1)\).

| \(\sigma\) | (2.1) \(\lambda\) | avg \((\lambda-1)/2\) | old Round-15 line | RH pointwise \(1+2p_{\rm RH}\) |
|---:|---:|---:|---:|---:|
| \(23/146\approx.1575\) | \(219/119=1.8403\) | .4202 | 2.6807 | 2.7397 |
| .170 | 1.7792 | .3896 | 2.5583 | 2.6400 |
| .180 | 1.7301 | .3650 | 2.4602 | 2.5600 |
| .200 | 1.6319 | .3160 | 2.2639 | 2.4000 |
| .220 | 1.5338 | .2669 | 2.0676 | 2.2400 |
| .250 | \(165/119=1.3866\) | .1933 | 1.7731 | 2.0000 |
| \(24/73\approx.3288\) | 1 | 0 | 1 | 2.3425 |

*Corollary.* On \((23/146,24/73]\), the average pointwise exponent satisfies \(p_{\rm avg}(\sigma)\le(\lambda(\sigma)-1)/2\); in particular \(p_{\rm avg}\le1/2\) at the extrapolated endpoint \(1/8\). The rigorous range stops at \(\sigma>23/146\) because (1.1) is unavailable below \(\theta\).

### 2.2 General conditional version and its floor at \(\sigma=1/8\)
If \(|F(u)|\ll u^\theta\log^Cu\) and \(\int_1^M|F|^2\ll M^\beta\log^CM\) with \(\beta<5/4\), the same proof gives, for \(\sigma>(\beta-1)/2\),
\[
\lambda_{\theta,\beta}(\sigma)=2+\frac{\beta-2\sigma-1}{\theta+3/2-\beta},
\tag{2.2}
\]
provided \(2\theta\ge\beta-1\) and \(X=T^{1/(\theta+3/2-\beta)}\le T^3\). Actual \((23/146,5/4)\) recovers (2.1). Optimistic square-root cancellation \(\theta=1/8,\beta=5/4\) gives \(\lambda(\sigma)=8/3-(16/3)\sigma\), so \(\lambda(1/4)\le4/3\) (conditional improvement over \(165/119\)) but \(\lambda\to2\) at \(1/8\). Even hypothetical \(\beta=1,\theta=0\) gives \(\lambda(1/8)=3/2>1\); requiring \(\lambda_{\theta,\beta}(1/8)=1\) forces \(\theta=-1/4\), independent of \(\beta\) (for \(\beta<5/4\)). Thus no Stieltjes-tail/local-shell/Plancherel estimate with non-decaying remainder can prove \((MS)\) at \(1/8\). The pointwise Stieltjes route gives only \(p_{\rm St}(\sigma)=(1/2-\sigma)/(1/2-\theta)\) (\(1-2\sigma\) at \(\theta=0\), \(4/3-(8/3)\sigma\) at \(\theta=1/8\)); at \(\sigma=1/8\) this is \(1/2\) or \(1\), never \(0\), so \((L^*)\) cannot come from (1.1) alone.

| input \((\theta,\beta)\) | status | \(\lambda(1/4)\) | \(\lambda(1/8)\) | comment |
|---|---|---:|---:|---|
| \((23/146,5/4)\) | proved (Zhai) | \(165/119=1.3866\) | 2 (extrap.) | Theorem 1 |
| \((1/8,5/4)\) | conditional | \(4/3=1.3333\) | 2 | optimistic square-root |
| \((0,1)\) | hypothetical toy | — | \(3/2\) | still \(>1\) at \(1/8\) |
| any \(\theta>-1/4\) | — | — | \(>1\) | \(\lambda(1/8)=1\Rightarrow\theta=-1/4\) |

(The toy row illustrates the floor rather than an available input: even an \(L^2\)-bounded remainder would leave a positive power at \(1/8\).) Another way to view (2.1) is as Hardy-convexity interpolation between \(\lambda(24/73)\le1\) and \(\lambda(1/4)\le165/119\), extended **leftward** past \(1/4\) by the cluster/Plancherel proof; convexity alone cannot extrapolate left of \(1/4\), so the proof in §2.1 is genuinely new.

### 2.3 What does not close the gap
- **Perron.** Mean-square exponent \(\lambda\) at \(\sigma_0\) gives \(E=(\lambda-1+2\sigma_0)/(\lambda+1)\) (Round 16). With (2.1), \(E\) decreases in \(\sigma_0\) and is minimized at \(24/73\) with value \(24/73\approx.3288\); no unweighted gain over Zhai's \(127/616\approx.2062\). At \(1/4\): \(211/568\approx.3715\).
- **OD/CL.** Round 16–19's signed off-diagonal (OD-T)/(CL-T) at \(\sigma=1/4\) remain unproved; (2.1) is an absolute-value bound and cannot see the signed cancellation needed for \(T^{1+\varepsilon}\).
- **Hecke/Shintani/RH.** Verified RH/ERH already enters all RH bounds; the angular barrier is the \(k^{-3\sigma}\) weight sum. Shintani's FE concerns a different prehomogeneous object and gives only \(\tau^{98/99}\) where it applies.
- **Pointwise.** No improvement over \(p_Z,p_{\rm RH}\); (2.1) yields no deterministic pointwise bound. \((L^*)\) remains open.

## 3. Rational-scale sharp unweighted models

### 3.1 PGL/Bruhat–Tits family
For adjoint \(A_{d-1}\) weight \(\omega_1\),
\[
Z_d(s)=F_d(w)=\frac{1+w+\cdots+w^{d-1}}{(q^d-1)P_{d-1}(q)\prod_{k=1}^{d-1}(q^k-w)},\qquad w=q^{s/d}.
\tag{3.1}
\]
On any fixed line \(\sigma<d\) with \(\sigma\ne dk\), \(|w|=q^{\sigma/d}<q\) stays away from poles \(|w|=q^k\ge q\), so \(Z_d(\sigma+it)\) is bounded and periodic in \(t\) (period \(2\pi d/\log q\)). At \(\sigma=1/(2d)\), our check gives max \(0.766,0.0522,0.000646\) for \(d=2,3,4,q=2\). Hence \((L^*)\) holds trivially for \(Z_d\) and \(Z_d/\zeta(ds)\) (under RH the inverse-zeta factor is \(t^\varepsilon\)), and the tail has the exact periodic cusp formula of Round 21. The \(B_2\) obstruction is not positivity or scaled zeros; it is the absence of this rational finite-pole structure.

### 3.2 Function-field model with nonnegative coefficients and sharp unweighted theorem
Let \(E/\mathbb F_q\) be an elliptic curve, \(Z_E(s)=P_E(q^{-s})/((1-q^{-s})(1-q^{1-s}))\), \(P_E(w)=1-a_Ew+qw^2\), roots of modulus \(q^{-1/2}\) (Weil). Set
\[
G_d(s)=\frac{Z_E(s)}{Z_E(ds)}=\sum_{n\ge0}a_nq^{-ns},\qquad d\ge2.
\tag{3.2}
\]
Its local Euler factor is \((1-X^d)/(1-X)=1+X+\cdots+X^{d-1}\ge0\), so \(a_n\ge0\). In \(w=q^{-s}\), \(G_d\) is rational; non-main poles are scaled zeros \(w^d=\alpha^{-1}\) (\(P_E(\alpha)=0\)) of modulus \(q^{-1/(2d)}\), main pole \(w=q^{-1}\) (\(s=1\)). Partial fractions give, unconditionally (Weil RH for curves),
\[
\sum_{n\le N}a_n=Cq^N+O\bigl(N^mq^{N/(2d)}\bigr)=Cq^N+O\bigl(X^{1/(2d)}(\log X)^m\bigr)\quad(X=q^N),
\tag{3.3}
\]
with no cancellation of scaled zeros because their moduli differ from those of \(P_E(w)\) for \(d\ge2\). *Explicit check (\(q=2,d=2\), \(P_E(w)=1+2w^2\)):* \(G_2(w)=\frac{(w+1)(2w^2-1)(2w^2+1)}{(2w-1)(2w^4+1)}\); coefficients \(a_n=[w^n]G_2\) are nonnegative for \(n\le40\) (first values \(1,3,6,12,18,30,60,120,252,\ldots\)), \(a_n=2^n+e_n\) with \(|e_n|/2^{n/4}\in[0.84,2.38]\), and \(\sum_{n\le N}a_n-(2^{N+1}-2)=O(2^{N/4})\) (ratios \(0.02\)–\(4.5\) for \(N\le40\)). Thus a function-field rational-height family attains sharp unweighted \(O(X^{1/(2d)})\) with nonnegative coefficients. For ordinary number-field Euler quotients, Round 15's classification blocks nonnegative examples unless some Euler factor has \(k<d\), reintroducing vertical growth; the signed model \(\zeta(2ds)/\zeta(ds)\) attains the sharp bound under verified RH. Positivity is compatible with sharpness in rational models.

### 3.3 Non-rationality obstruction for \(A(s)\)
**Lemma.** Given Au's pole classification (Au v3 Theorem 5.1/Table 1: \(A\) has simple poles at \(1/2\) and at \(k/3\) for every \(k\le1\) with \(k\equiv1,5\pmod6\)), there is no \(c\in\mathbb C\setminus\{0\}\) and rational \(R\) with \(A(s)=R(e^{cs})\).
*Proof.* A rational \(R\) has finitely many finite poles. If \(\Re c\ne0\), the images \(e^{ck/3}\) of the infinite unbounded negative pole sequence are infinitely many distinct points (accumulating at \(0\) or \(\infty\)), contradiction. If \(c=i\beta\), \(R(e^{cs})\) is periodic in \(\Re s\) with real period \(2\pi/\beta\), forcing infinitely many positive poles (translations of \(1/2\)), whereas \(A\) has only \(1/2,1/3>0\). \(\square\)
Hence no PGL/root-system rational face formula can directly realize \(A\); non-rationality is already visible in the infinite real pole progression.

### 3.4 Pole-set reflection and numerical symmetry
The only \(\alpha\) mapping both \(1/2,1/3\) into the pole set is \(\alpha=5/6\); but \(\alpha-(-199/3)=403/6\) is not a pole, so no reflection \(s\mapsto\alpha-s\) preserves the full pole set. The alternating-gap progression \(\{k/3:k\equiv1,5\pmod6\}\) is incompatible with simple gamma-factor pole cancellation. Numerically at \(t=10\) (Au MB, converged in \(c\) to \(0\) at \(\sigma=0.08,0.20\) and checked at \(0.05\)), \(|A(\sigma+10i)|\) is smooth and monotone across \(1/8\):

| \(\sigma\) | .40 | .30 | .25 | .20 | .16 | .14 | .13 | .128 | .125 | .12 | .10 | .08 | .05 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(|A|\) | .1854 | .3738 | .5502 | .8019 | 1.0740 | 1.2395 | 1.3307 | 1.3497 | 1.3786 | 1.4282 | 1.6432 | 1.8881 | 2.3210 |

Validated against Stieltjes at \(t=10,X=10^{13}\): differences \(3.1\times10^{-5}\) (\(\sigma=0.30\)), \(6.2\times10^{-4}\) (\(0.20\)), \(5.1\times10^{-3}\) (\(0.13\)); value at \(0.3+10i\) is \(-0.303058172+0.218789080i\). Ratios across \(1/8\): \(1.073\) at \(\delta=0.005\), \(2.894\) at \(\delta=0.075\); no reflection plateau or hidden FE appears. Finite-\(t\) evidence only, but combined with the pole-list obstruction it disfavours any missed scalar FE.

## 4. Vertical growth near \(\Re s=1/8\) and cutoff falsification
Using (1.1) with \(X=10^{15}\) (main), \(10^{14}\) (drift), 22 log-spaced \(t\in[30,8000]\), plus \(X=10^{16}\) on a 7-point subset (\(N(10^{15})=41{,}283{,}775\)):

| \(\sigma\) | \(p_{\rm cand}\) | \(p_Z\) | \(p_{\rm RH}\) | \(p_{\rm avg}\) bound* | drift med/max | OLS slope | RMS4 \(\pm\)s.e. |
|---:|---:|---:|---:|---:|---|---:|---:|
| .126 | .496 | .997 | .996 | .4975* | 3.0e-2 / .485 | .612\(\pm\).112 | .567\(\pm\).145 |
| .130 | .480 | .987 | .980 | .4877* | 2.8e-2 / .436 | .600\(\pm\).112 | .550\(\pm\).143 |
| .135 | .460 | .973 | .960 | .4755* | 2.6e-2 / .367 | .584\(\pm\).112 | .530\(\pm\).140 |
| .140 | .440 | .960 | .940 | .4632* | 2.5e-2 / .293 | .568\(\pm\).112 | .509\(\pm\).138 |
| .150 | .400 | .933 | .900 | .4387* | 2.3e-2 / .143 | .534\(\pm\).112 | .469\(\pm\).133 |
| .175 | .300 | .867 | .800 | .3773 | 1.6e-2 / .083 | .432\(\pm\).109 | .374\(\pm\).122 |
| .200 | .200 | .800 | .700 | .3160 | 1.1e-2 / .123 | .312\(\pm\).109 | .289\(\pm\).113 |
| .250 | .000 | .667 | .500 | .1933 | 3.5e-3 / .294 | .131\(\pm\).099 | .171\(\pm\).107 |

\(*\) For \(\sigma\le23/146\), the \(p_{\rm avg}\) column is the formal extrapolation of (2.1), not a theorem. Fits over \(0.126\le\sigma\le0.200\) give \(p_{\rm fit}=1.041-3.788\sigma\) (RMS4; slope s.e. .047), between the chirp law (slope \(-4\), intercept 1) and outer bounds \(p_Z,p_{\rm RH}\) (exceeded by factors \(>10^2\) at \(t=8000,\sigma=0.13\)). For \(\sigma>23/146\) observed RMS lies below the proved average bound (.289 vs .316 at .20; .171 vs .193 at .25). Local quarter-block RMS slopes are non-monotone (e.g. \(+0.98,-0.60,-0.01,+0.19\) at .130), showing pre-asymptotic oscillation; \(X=10^{15}\to10^{16}\) subset max relative differences are \(6.3\%,5.8\%,5.3\%,4.7\%,0.8\%\) for \(\sigma=.126,.130,.135,.140,.200\) (max at \(t=148\), near zeros; \(10^{14}\to10^{15}\) drift maxima are at zeros, medians \(3\times10^{-2}\)). Restricting to \(t\le3000\) gives RMS3 slopes .58,.56,.52,.37,.29 with errors \(\pm.33\); finite range cannot pin an exact power, but it rules out \(p_Z,p_{\rm RH}\) over the reliable range \(t\le8000,\sigma\ge0.126\) and shows no drop toward \(p=0\) as required by \((L^*)\).

**Comparison with analogies.** PGL is bounded (exponent 0 everywhere); theta \(E_8\) primitive is blocked by \(t^{7/2}\); the \(B_2\) data track the non-rational chirp exponent \(\max(0,1-4\sigma)\) for \(\sigma\in[0.126,0.5]\) and obey the new mean-square envelope for \(\sigma>23/146\). Even the conjectural chirp exponent has \(p\to1/2\), not \(0\), at \(1/8\), so the numerical picture actively disfavours \((L^*)\) (finite range cannot disprove it or certify an exact power).

## 5. Status ledger and bottom line
**Proved rigorously (unconditional unless noted).** Theorem 1: mean-square envelope \(\lambda(\sigma)=311/119-(584/119)\sigma\) on \((23/146,24/73]\), extending Round 19 down to lines approaching \(1/8\); hence average exponent \((\lambda-1)/2\). General formula (2.2) and obstruction: any Stieltjes/local-shell/Plancherel method with non-decaying remainder has \(\lambda(1/8)>1\) (at \(\sigma=1/8\), \(\lambda=1\Rightarrow\theta=-1/4\)); pointwise Stieltjes gives no \((L^*)\). Function-field theorem (3.2)–(3.3): nonnegative rational coefficients, scaled zeros, exact sharp unweighted \(O(X^{1/(2d)})\); PGL bounded on \(\Re s=1/(2d)\). Non-rationality lemma for \(A\) and pole-set non-reflection; angular Hecke barrier \(\Re s>1/3\) even under uniform GRH/Lindelöf at \(w=1-2s\); binary quartic not prehomogeneous. Known bounds retained: \(p_Z,p_{\rm RH}\), smoothed \(O(X^{1/8+\varepsilon})\), Zhai's \(O(X^{127/616}\log^{963/308}X)\), Zhai mean-square at \(24/73\).

**Conditional / open.** Under (OD-T)/(CL-T) at \(1/4\) one gets \((MS_{14})\) and \(O(X^{1/4+\varepsilon})\); under the chirp condition (3.2) one gets \(p_{\rm cand}=\max(0,1-4\sigma)\) and still only \(O(X^{1/4+\varepsilon})\) via \(\sigma=1/4\). Even optimistic square-root cancellation \(F\ll u^{1/8+\varepsilon}\) gives only \(\lambda(1/4)\le4/3\), not \((MS_{14})\) or \((MS)\), and no \((L^*)\). \((L^*)\), (5.1), \((MS)\), and unweighted \(O(X^{1/8+\varepsilon})\) remain **not proved**; no scalar FE, self-dual completion, or rational face decomposition for \(B_2\) was found.

**Numerical (finite range).** Au MB values across \(1/8\) at \(t=10\) and Stieltjes vertical fits for \(t\le8000,\sigma\in[0.126,0.25]\); reliable range and drift stated above. They confirm smooth continuation below \(1/8\), track \(1-4\sigma\), disfavour \(p_Z,p_{\rm RH}\), show no hidden reflection symmetry, and predict failure of \((L^*)\) if \(p\approx\max(0,1-4\sigma)\) persists.

**Reproducibility.** `cd ~/newmath/experiments && python3 pythagorean_zeta_round23_lstar.py > output_round23_lstar.txt` (about 105 s on 16 cores; enumerates \(\Delta\le10^{16}\) and runs 15 parallel Au MB quadratures). All new files lie under `~/newmath`; `~/lean` was never modified.

**Bottom line.** PGL/function-field models attain sharp unweighted bounds precisely because they are rational in \(e^{cs}\) (finite/periodic poles, nonnegative coefficients); \(A(s)\) has an infinite non-periodic real pole progression at \(k/3\), is not rational in any \(e^{cs}\), is not a prehomogeneous Shintani zeta, and its angular/Hecke expansion is blocked at \(\Re s>1/3\). The best new rigorous gain is the unconditional mean-square envelope (2.1) down to \(\Re s>23/146\), quantifying the difficulty without closing \((L^*)\).
