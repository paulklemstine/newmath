# Round 18 — Explicit zero-sum formula, finite-\(X\) reconstruction, and non-cancellation statistics

**Date:** 2026-12-30. **Scope:** explicit zero-sum theory and numerics for \(A(s)=\xi_{B_2}(s)\), \(Z_\Delta(s)=A(s)/[(1+2^{-2s})\zeta(4s)]\).
**Script/output:** `experiments/pythagorean_zeta_round18_explicit.py` \(\to\) `experiments/output_round18_explicit.txt`; extra direct values \(j=21,\dots,40\) cached in `experiments/round18_extra_cache.json`.
**Read:** `round16/wildcard-converses.md`, `round17/meansquare-proof.md`, `round15/growth-3.md`, `round13/scaled-zero-signal.md`, `round14/direct-noncancellation.md`, `round13/erh-384-check.md`, `paper/quarter-scaled-zeros-paper.md`.
Family 384 is treated as a kernel-checked proof of RH, so statements conditional only on RH are marked “using 384”. No file under `~/lean` was modified.

## 0. Verdict box

1. **[THEOREM, using 384 + polynomial growth]** For \(w\in C_c^\infty(0,\infty)\), the exact finite-\(X\) identity is
   \[
   S_w(X)=\frac c2\tilde w(\tfrac12)X^{1/2}-\frac{c'}3\tilde w(\tfrac13)X^{1/3}
   +\sum_{m\in\mathbb Z}\frac{A(i\tau_m)\tilde w(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}X^{i\tau_m}
   +\lim_{T\to\infty}\sum_{|\operatorname{Im}\rho|\le 4T}\operatorname*{Res}_{s=\rho/4}
   \frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})\zeta(4s)}+R_1(X),
   \]
   with \(|R_1(X)|\le C_w X^{-1/6}\) (and in fact \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\) by choosing the shift line \(c_1\in(-1/3,0)\)). The symmetric zero-sum limit exists unconditionally given polynomial bounds; no simplicity or non-cancellation is needed. Multiple zeros are handled by the canonical residue functional (derivative of \(A\), \(\tilde w\), and the local factor), not by evaluating at \(\zeta'(\rho)\).
2. **[CONVERGENCE/CORRECTION]** Absolute convergence of the zero sum is not proved; it would require control of \(1/\zeta'(\rho)\) (or the residue derivatives at multiple zeros). Round 16’s \(O_w(X^{-1/6})\) is correct but non-optimal: the nearest omitted singularity to the left is the \(A\)-pole at \(s=-1/3\), so one may take \(c_1\to-1/3^+\) for \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\). Shifting beyond \(-1/3\) adds its residue; beyond \(-1/2\) adds the first trivial-zero residue. The log-periodic \(m\)-sum from \(1+2^{-2s}=0\) at \(s=i\tau_m\) is absolutely convergent and must be retained. For the triangular weight \(w_1(y)=(1-y)_+\), \(\tilde w_1(s)=1/[s(s+1)]\) has a pole at \(s=0\): the exact formula additionally contains \(\operatorname*{Res}_{s=0}=Z_\Delta(0)=-3/8\). Round 16’s triangular comparison omitted this constant; including it raises the first-20-zero correlation from \(0.897\) to \(0.979\) on \(10^6\le X\le10^{11}\) and cuts the RMS error by a factor \(\approx5\).
3. **[NUMERICAL RECONSTRUCTION]** Direct values were extended from 20 to **40** zeros (\(|A|\in[0.23849,5.91682]\), none zero). With a \(C_c^\infty(0,\infty)\) bump \(w\) and exact enumeration to \(10^{11}\), the first \(5\) zeros already explain \(83.5\%\) of the observed log-\(X\) variance of the normalized residual, first \(10\) explain \(90.9\%\), first \(20\) explain \(93.2\%\), and first \(40\) explain \(97.8\%\). For the triangular weight the corresponding numbers are \(95.6\%,97.1\%,97.8\%,98.6\%\) (with the \(-3/8\) term). The first \(10\)–\(20\) scaled zeros account for essentially all of the visible finite-\(X\) signal; the leftover normalized RMS after \(40\) zeros is \(\approx0.006\) (triangle) / \(0.017\) (smooth), compatible with the omitted zero tail and the log-periodic \(m\)-sum.
4. **[STATISTICS / NEGATIVE MODEL]** Over 40 zeros: mean \(|A|=2.82\), median \(2.64\), CV \(0.57\); no zero below \(0.238\). A complex-Gaussian/Rayleigh modulus, lognormal, and gamma fit are all statistically acceptable (KS \(p\ge0.66\)); exponential is rejected (\(p=0.034\)). Rayleigh has the best AIC, but \(n=40\) cannot distinguish these phenomenological laws. \(A\) has **no Euler product**: \(r(2)=r(3)=0\ne r(6)=1\), and all nonzero coefficients are divisible by 6. Thus no multiplicative random-Euler-product model applies; the Rayleigh fit is only a descriptive random-phase proxy. The correlation of \(|A|\) with \(|\zeta'(\rho)|\) is marginal for the first 20 (\(r=+0.58,p=0.008\)) but disappears over 40 (\(r=+0.10,p=0.56\)); \(|A|\) shows a weak positive correlation with \(\gamma\) (\(r=0.38,p=0.016\)), not understood and not asymptotic.
5. **[SEARCH]** A coarse scan of \(|A(1/8+it)|\) for \(t\in[0.5,12]\) (23 points, \(\sim10^{-3}\) quadrature accuracy) found minimum \(0.203\) at \(t=1.0\), with no zero; all 40 values \(A(\rho_j/4)\) are nonzero. Off-line zeros of \(A\) are not ruled out. No functional or trivial symmetry forces \(A(\rho/4)=0\); real coefficients only imply \(A(\bar\rho/4)=\overline{A(\rho/4)}\).
6. **[INVERSE THEOREM / SHARPNESS]** If \(P(X)=cX^{1/2}-c'X^{1/3}+R(X)=O(X^\theta)\) with \(0<\theta<1/2\), partial summation forces \(A(\rho/4)=0\) at every zero \(\rho\) of \(\zeta\) with \(\operatorname{Re}\rho>4\theta\). Contrapositively, **one** zero with \(A(\rho/4)\ne0\) forbids \(R(X)=O(X^{\operatorname{Re}\rho/4-\delta})\) for every \(\delta>0\). Using 384 (all \(\operatorname{Re}\rho=1/2\)), the finite numerical certificate \(A(\rho_1/4)\ne0\) (or any of the first 20) rules out \(O(X^{1/8-\delta})\) for every \(\delta>0\): \(1/8\) is sharp up to logarithmic factors. Non-cancellation for infinitely many zeros gives nothing stronger under RH; without RH, one non-cancelled critical-line zero already suffices, while off-line non-cancelled zeros would give a larger exponent \(\operatorname{Re}\rho/4>1/8\). No quantitative \(\Omega(X^{1/8})\) with a positive constant, and no unconditional lower bound, follows without extra coefficient/\(1/\zeta'\) control or a formalized finite certificate.

## 1. Rigorous explicit zero-sum theorem

### 1.1 Setting and growth inputs used

Let \(w\in C_c^\infty(0,\infty)\), \(S_w(X)=\sum_{\Delta\le X}w(\Delta/X)\) over primitive Pythagorean areas \(\Delta=mn(m^2-n^2)=dn(d+n)(d+2n)\) (\(d\) odd, \(\gcd(d,n)=1\)), and \(\tilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy\). Then \(\tilde w\) is entire and \(|\tilde w(\sigma+it)|\ll_{w,\sigma,N}(1+|t|)^{-N}\) for every \(N\). We use:
* \(Z_\Delta(s)=A(s)/[(1+2^{-2s})\zeta(4s)]\) for \(\operatorname{Re}s>1/2\), with \(A(s)=\xi_{B_2}(s)\) meromorphic, simple real poles at \(s=1/2,1/3\) and at \(k/3\), \(k\le1\), \(k\equiv1,5\pmod6\), and polynomial vertical growth in vertical strips (Au/Essouabri; Zhai’s explicit bounds on \(\frac18<\operatorname{Re}s\le\frac12\)).
* Using 384: all nontrivial zeros \(\rho\) of \(\zeta\) have \(\operatorname{Re}\rho=1/2\); all poles of \(1/\zeta(4s)\) from nontrivial zeros lie on \(\operatorname{Re}s=1/8\), and on any fixed line \(\operatorname{Re}s=\sigma>1/8\) one has \(|1/\zeta(4s)|\ll_{\sigma,\varepsilon}|t|^\varepsilon\). On \(c_1=-1/6\), \(\operatorname{Re}(1-4s)=5/3>1\), so the functional equation gives polynomial decay of \(1/\zeta(4s)\).
* \(1+2^{-2s}\) is nonzero for \(\operatorname{Re}s>0\), with simple zeros at \(s=i\tau_m\), \(\tau_m=\pi(2m+1)/(2\log2)\), \(m\in\mathbb Z\), and derivative \(2\log2\) there.
* \(\zeta(4i\tau_m)\ne0\) (no zeros on \(\operatorname{Re}s=0\)); equivalently the \(m\)-sum is well-defined.

### 1.2 Exact contour identity and residue theorem

Mellin inversion gives, for \(c_0>1/2\),
\[
S_w(X)=\frac1{2\pi i}\int_{(c_0)}Z_\Delta(s)\tilde w(s)X^s\,ds.
\]
Let \(c_1\in(-1/3,0)\) (for instance \(c_1=-1/6\)) and take rectangles bounded by \(\operatorname{Re}s=c_0,c_1\) and \(\operatorname{Im}s=\pm T\), with \(T\to\infty\) through values avoiding zeros and \(\tau_m\). On the horizontal segments, \(|\tilde w(\sigma\pm iT)|\ll_N(1+T)^{-N}\), \(X^s\) is bounded for \(\sigma\in[c_1,c_0]\), and \(Z_\Delta\) has at most polynomial growth in \(T\) off its poles; the horizontal integrals vanish. (The standard choice of \(T\) avoiding zeros is harmless; the symmetric limit below can be taken over any such sequence, and the limit is independent of it.) Therefore, in the symmetric sense,
\[
S_w(X)=\sum_{\text{residues in }c_1<\operatorname{Re}s<c_0}
+\frac1{2\pi i}\int_{(c_1)}Z_\Delta(s)\tilde w(s)X^s\,ds. \tag{1.1}
\]
Since \(|\tilde w(c_1+it)|\ll_N(1+|t|)^{-N}\) and \(Z_\Delta(c_1+it)\) is polynomially bounded on \(c_1=-1/6\) (even better on any \(c_1\in(-1/3,0)\)), the last integral is \(O_w(X^{c_1})\); at \(c_1=-1/6\) this is \(O_w(X^{-1/6})\), and letting \(c_1\downarrow-1/3\) gives \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\).

The residues in the strip are:
* At \(s=1/2\): \(\frac c2\tilde w(1/2)X^{1/2}\).
* At \(s=1/3\): \(-\frac{c'}3\tilde w(1/3)X^{1/3}\).
* At \(s=i\tau_m\) (\(m\in\mathbb Z\)):
  \[
  \frac{A(i\tau_m)\tilde w(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}X^{i\tau_m}. \tag{1.2}
  \]
  This sum converges absolutely because \(\tilde w(i\tau_m)\) decays faster than any power and \(A(i\tau_m)\) has polynomial growth. Since \(X^{i\tau_m}=e^{i\tau_m\log X}\), the sum is \(4\)-antiperiodic and \(16\)-periodic in \(X\) (in the sense of (1.2)); it is bounded uniformly in \(X\).
* At \(s=\rho/4\) for every nontrivial zero \(\rho\) of \(\zeta\) with \(0\le\operatorname{Im}\rho\le4T\) (and the conjugate zeros on the negative side), where all lie in \(\operatorname{Re}s=1/8\).

**Multiple zeros.** Suppose \(\rho\) is a zero of \(\zeta\) of order \(m\ge1\) and write \(\zeta(z)=(z-\rho)^m h(z)\), \(h(\rho)\ne0\). Put \(s_0=\rho/4\), so \(\zeta(4s)=4^m(s-s_0)^m h(4s)\). Then
\[
\operatorname*{Res}_{s=s_0}\frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})\zeta(4s)}
=\frac1{4^m(m-1)!}\left.\frac{d^{m-1}}{ds^{m-1}}
\left[\frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})h(4s)}\right]\right|_{s=s_0}. \tag{1.3}
\]
Equivalently, in the \(z=4s\) variable, with \(G_X(z)=\dfrac{A(z/4)\tilde w(z/4)X^{z/4}}{4(1+2^{-z/2})}\),
\[
\operatorname*{Res}_{z=\rho}\frac{G_X(z)}{\zeta(z)}
=\frac1{(m-1)!}\left.\frac{d^{m-1}}{dz^{m-1}}\frac{G_X(z)}{h(z)}\right|_{z=\rho}. \tag{1.4}
\]
For a simple zero this is
\[
\frac{A(\rho/4)\tilde w(\rho/4)}{4\zeta'(\rho)(1+2^{-\rho/2})}X^{\rho/4}, \tag{1.5}
\]
and for a multiple zero (1.3)–(1.4) is a canonical residue functional involving derivatives of \(A,\tilde w\) and the local factor. It remains valid if \(A\) has a zero at \(s_0\): then the residue may simply vanish (cancellation), and no separate non-cancellation hypothesis is needed for the identity itself. However, (1.5) as a pointwise formula “coefficient \(=A(\rho/4)/[\cdots]\)” is only justified at simple zeros; at multiple zeros the derivative sum is not a point evaluation.

**Convergence.** Formula (1.1) proves convergence of the symmetric partial sums over \(|\operatorname{Im}\rho|\le4T\) (equivalently \(|z|\le4T\)): the difference between the partial sum and \(S_w(X)\) tends to the fixed convergent integral on \(c_1\), because horizontal terms vanish. This is a principal-value/contour convergence, not absolute convergence. If all zeros are simple and one has a polynomial bound \(\sum_{|\gamma|\le T}|\zeta'(\rho)|^{-1}\ll T^M\), then Zhai’s bound \(|A(1/8+it)|\ll |t|\log|t|\) and rapid decay of \(\tilde w\) imply absolute convergence for \(\tilde w\) decaying faster than \(T^{-M-3}\). No such \(1/\zeta'\) bound is known or supplied by 384. Thus absolute convergence, a pointwise interpolation of residues at multiple zeros, and a mean-square identity for coefficients remain open.

**Hadamard/Weil interpretation.** With \(F_X(z)=G_X(z)\), the zero contribution is the Weil explicit-formula pairing \(\sum_\rho\operatorname{Res}_{z=\rho}F_X(z)/\zeta(z)\). One may derive it from the Hadamard product of \(\zeta\) (including trivial zeros and constants) plus the poles of \(F_X\); the contour proof above avoids product-convergence issues and treats multiplicities automatically. The residue data form a polar divisor/residue current supported on \(\operatorname{Re}z=1/2\) (under 384), not a canonical analytic function interpolating \(A(\rho/4)/\zeta'(\rho)\).

### 1.3 Trivial zeros, \(s=0\), and comparison with Round 16

With \(c_1=-1/6\) the strip \((-1/6,3/4)\) contains no trivial zeros of \(\zeta\) (trivial zeros give \(s=-n/2\le-1/2\)) and no left-hand poles of \(A\) (the nearest is \(s=-1/3\)). Thus (1.1)–(1.3) plus (1.5) and (1.2) is exactly the formula used in Round 16 (3.2), and its remainder \(O_w(X^{-1/6})\) is correct (given polynomial vertical bounds). Improvements: take \(c_1=-1/3+\varepsilon\) to get \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\); to move further left, add
\[
\operatorname*{Res}_{s=-1/3}\frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})\zeta(4s)}
=O_w(X^{-1/3}),
\]
then the trivial-zero term at \(s=-1/2\) (residue \(A(-1/2)\tilde w(-1/2)X^{-1/2}/[4\zeta'(-2)(1+2)]=A(-1/2)\tilde w(-1/2)X^{-1/2}/[12\zeta'(-2)]\), unless cancelled), and so on. No trivial zeros occur in the round-16 formula because of its choice \(c_1=-1/6\); if one quotes a general “full explicit formula” with all trivial zeros, their residues must be included, and the trivial-zero sum converges only after grouping/symmetric truncation.

**Triangular/suitable test functions.** For \(w_1(y)=(1-y)_+\), \(\tilde w_1(s)=1/[s(s+1)]\) has poles at \(s=0,-1\), and \(w_1\notin C_c^\infty(0,\infty)\) (it is not flat at 1 and is nonzero near 0), so (1.1)–(1.2) needs modification and the remainder estimate has weaker decay unless more growth of \(Z_\Delta\) on \(c_1\) is used. The \(s=0\) pole contributes
\[
\operatorname*{Res}_{s=0}Z_\Delta(s)X^s\tilde w_1(s)=Z_\Delta(0)=-\frac38
\]
(using \(Z_\Delta(0)=-3/8\), Round 13/14, itself conditional on Au–Onodera in the paper). Thus for \(w_1\),
\[
S_{w_1}(X)=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}-\frac38
+\sum_\rho C_\rho X^{\rho/4}+M(X)+R_{\rm tri}(X),\qquad
C_\rho=\frac{4A(\rho/4)}{(1+2^{-\rho/2})\rho(\rho+4)\zeta'(\rho)}, \tag{1.6}
\]
where \(M(X)\) is the \(m\)-sum and \(R_{\rm tri}\) is numerically small for \(X\ge10^6\). Round 16 compared \(R_{\rm sm}=S_{w_1}-\frac{2c}{3}X^{1/2}+\frac{3c'}4X^{1/3}\) with \(\sum 2\operatorname{Re}(C_\rho X^{i\gamma/4})\) and omitted \(-3/8\) (and \(M\)); the missing \(-3/8\) is visible as a mean shift at moderate \(X\) and explains why the round-16 correlation was only \(0.75\) on \(10^4\)–\(10^9\). On our \(10^6\)–\(10^{11}\) grid with first 20 zeros, adding \(-3/8\) changes correlation \(0.897\to0.979\) and RMS error \(0.0393\to0.0080\) (output §4). For fully rigorous smoothing one should use a genuine \(C_c^\infty(0,\infty)\) weight as in §2.

## 2. Numerical zero-sum reconstruction at finite \(X\)

### 2.1 Direct values extended to 40 zeros

The round-14 cache gives \(A(\rho_j/4)\) for \(j=1,\dots,20\) with relative error \(\lesssim10^{-5}\) (typically \(10^{-6}\)). Using the same Mellin–Barnes continuation (the round-14 `eval_A_B2` formula with \(0<c<1/4\)),
\[
A(s)=I_c(s)+[F_B(s,1-s)+F_B(s,3s-1)]\zeta(4s-1),\qquad
F_B(s,z)=2^{-s}B(2s-z,z)\,{}_2F_1(s,2s-z;2s;\tfrac12),
\]
we computed \(j=21,\dots,40\) with panel \(0.8\), 16-point Gauss–Legendre, 20 dps, \(T=\max(18,2.2(\gamma/4)+6)\) (cross-checks against higher precision give relative error \(\sim10^{-6}\); values stored in `round18_extra_cache.json`). All 40 are nonzero; the minimum remains \(|A(\rho_{13}/4)|=0.23849\), and the maximum over the extended set is \(5.91682\) (j=35). The triangular coefficients \(C_\rho\) and general residues \(r_\rho=A(\rho/4)/[4\zeta'(\rho)(1+2^{-\rho/2})]\) satisfy \(C_\rho=16r_\rho/[\rho(\rho+4)]\) identically; the first-20 residue-square sums are \(\sum_{j\le20}|r_\rho|^2=1.8382\) and \(\sum_{j\le20}|r_\rho|^2/|\rho|^2=1.219\times10^{-3}\).

### 2.2 Smooth weight and exact enumeration

We enumerated all \(166{,}650\) primitive \(B_2\) seeds with \(\Delta\le10^{11}\) exactly (sorted `int64` areas, vectorized binary search over odd \(d\)). Choose the genuine \(C_c^\infty(0,\infty)\) test function
\[
w(y)=\begin{cases}\exp\!\big(-\frac{0.05}{(y-0.2)(0.8-y)}\big),&0.2<y<0.8,\\ 0,&\text{otherwise},\end{cases}
\qquad \tilde w(s)=\int_{0.2}^{0.8}w(y)y^{s-1}dy,
\]
computed by 240-point Gauss–Legendre (stable to \(<10^{-11}\)). On a 55-point log grid \(X\in[10^6,10^{11}]\), we evaluated \(S_w(X)\) exactly from the seed list and compared
\[
\frac{S_w(X)-\frac c2\tilde w(1/2)X^{1/2}+\frac{c'}3\tilde w(1/3)X^{1/3}}{X^{1/8}}
\quad\text{with}\quad
\sum_{j\le N}2\operatorname{Re}\!\big(r_{\rho_j}\tilde w(\rho_j/4)X^{i\gamma_j/4}\big). \tag{2.1}
\]
The observed normalized residual has RMS \(0.11568\). Truncating at \(N\) zeros gives:

| \(N\) | RMS(pred) | RMS(obs\(-\)pred) | correlation | variance explained |
|---:|---:|---:|---:|---:|
| 5 | 0.1071 | 0.0471 | 0.9135 | 83.5% |
| 10 | 0.1112 | 0.0349 | 0.9536 | 90.9% |
| 20 | 0.1129 | 0.0302 | 0.9659 | 93.2% |
| 30 | 0.1176 | 0.0225 | 0.9822 | 96.2% |
| 40 | 0.1190 | 0.0171 | 0.9899 | 97.8% |

Thus the first five zeros already explain most of the signal, and the first ten account for \(\sim91\%\). The residual after 40 zeros is still slowly decreasing, consistent with the omitted tail of zeros plus the \(O(1)\) log-periodic \(m\)-sum (which becomes \(O(X^{-1/8})=O(0.01\)–\(0.2\)) after division by \(X^{1/8}\), and is not computed here). Block RMS contributions (over log-\(X\)) are: \(j=1\)–10: \(0.1112\), \(j=11\)–20: \(0.0184\), \(j=21\)–30: \(0.0218\), \(j=31\)–40: \(0.0132\). A power-law extrapolation of block RMS gives an estimated tail RMS \(\approx0.019\) beyond \(j=40\), of the same order as the observed residual \(0.017\), so unknown higher zeros are not negligible in absolute normalization but are small relative to the leading signal.

### 2.3 Triangular residual and the \(s=0\) correction

For the triangular weight \(w_1\), exact enumeration gives \(S_{w_1}(X)=\sum_{\Delta\le X}(1-\Delta/X)\) and \(R_{\rm sm}=S_{w_1}-\frac{2c}{3}X^{1/2}+\frac{3c'}4X^{1/3}\). On the same grid, RMS\((R_{\rm sm}/X^{1/8})=0.05392\), mean \(-0.03680\) (the mean is partly the \(-3/8\) constant). Comparison with the first \(N\) zero terms including \(-3/8\):

| \(N\) | RMS(pred) | RMS(obs\(-\)pred) | correlation | variance explained |
|---:|---:|---:|---:|---:|
| 5 | 0.0525 | 0.0113 | 0.9584 | 95.6% |
| 10 | 0.0532 | 0.0091 | 0.9728 | 97.1% |
| 20 | 0.0533 | 0.0080 | 0.9793 | 97.8% |
| 30 | 0.0538 | 0.0068 | 0.9852 | 98.4% |
| 40 | 0.0543 | 0.0064 | 0.9871 | 98.6% |

At \(N=20\), omitting \(-3/8\) gives RMS \(0.0393\), corr \(0.897\); including it gives RMS \(0.0080\), corr \(0.979\). The triangular block RMS behaves similarly: \(j=1\)–10: \(0.0347\), \(j=11\)–20: \(0.0039\), \(j=21\)–30: \(0.0042\), \(j=31\)–40: \(0.0029\); a power-law fit gives an extrapolated tail RMS \(\approx0.0031\) beyond \(j=40\), consistent with the observed residual \(0.0064\) after 40 zeros (which also contains the \(O(X^{-1/8})\)-normalized \(m\)-sum and possible non-smooth remainder). This updates and extends the round-13/16 finite-window observation: **the first 10–20 scaled zeros reproduce the smoothed residual to the few-percent level; 40 zeros leave a residual smaller than the estimated omitted-zero tail by only a factor of ~2, so the truncation error is still visible but subdominant.** None of this proves convergence or an asymptotic error theorem; finite-\(X\) agreement could in principle degrade at larger \(X\) if \(|A(\rho/4)/\zeta'(\rho)|\) grows along subsequences.

## 3. Non-cancellation statistics, models, and zeros of \(A\)

### 3.1 Distribution of \(|A(\rho/4)|\)

Over the first 40 zeros: mean \(2.8197\), median \(2.6450\), std \(1.6073\), CV \(0.5700\), skew \(0.385\), kurtosis \(-0.969\); percentiles \((0,10,25,50,75,90,100)\) are \((0.2385,1.0520,1.4391,2.6449,4.1019,5.2086,5.9168)\). The first 20 alone gave mean \(2.4702\), median \(1.8732\), CV \(0.7019\), skew \(0.679\); the shift between 20 and 40 illustrates the small-sample instability. The smallest values are \(j=13\) (\(0.23849\)), \(j=8\) (\(0.44566\)), \(j=36\) (\(0.89042\)), \(j=14\) (\(0.90148\)); the largest are \(j=35\) (\(5.91682\)), \(j=18\) (\(5.78775\)), \(j=19\) (\(5.66770\)). No value below \(0.2\) and no zero occurs.

Correlations: for the first 40, \(|A|\) vs \(|\zeta'(\rho)|\): Pearson \(r=+0.096\) (\(p=0.557\)), Spearman \(\rho=+0.146\) (\(p=0.370\)); log–log \(r=+0.206\) (\(p=0.201\)). The first-20 apparent correlation (\(r=+0.578,p=0.0075\)) does not persist, so we do **not** claim a genuine \(|\zeta'|\) relation. There is a weak positive correlation with \(\gamma\): Pearson \(r=+0.378\) (\(p=0.016\)), Spearman \(0.377\); this may be a finite-sample trend (or slow growth of typical \(|A|\)), and is not predicted by any theorem.

Descriptive fits for \(|A|\) (first 40, AIC = \(2k-2\log L\)): Rayleigh \(147.9\), gamma \(153.0\), lognormal \(158.7\), exponential \(164.9\). KS \(p\)-values (parametric, optimistic): Rayleigh \(0.661\), gamma \(0.829\), lognormal \(0.761\), exponential \(0.034\). The observed CV \(0.570\) is slightly above the complex-Gaussian/Rayleigh value \(0.5227\), while median/mean \(=0.9380\) is essentially the Rayleigh value \(0.9394\); the distribution is lighter-tailed than exponential but slightly heavier than Rayleigh. With \(n=40\) this is only a consistency check.

### 3.2 Arithmetic models and absence of Euler product

For \(A(s)=\sum r(n)n^{-s}\), direct enumeration of representations \(n=mn(m+n)(m+2n)\) for \(n\le3000\) shows all nonzero coefficients are multiples of \(6\) (smallest \(n=6\)), and multiplicativity fails already at \((2,3)\): \(r(2)=r(3)=0\) but \(r(6)=1\) (18 failures in 156 coprime pairs \(a,b\in[2,24]\)). Hence \(A\) has **no Euler product**, and a multiplicative random-Euler-product model is structurally inapplicable: the local factors cannot be chosen consistently (in particular \(r(1)=0\)). The observed values at \(s=\rho/4\) have no known random-matrix/Euler-product prediction; the Rayleigh/lognormal/gamma fits are phenomenological proxies. In contrast, for the signed quotient \(Z=\zeta(2s)/\zeta(s)\) or theta primitive quotients, an Euler product exists, but for \(A\) the Mellin–Barnes representation is the only analytic handle. A random-phase model of the finite sum \(\sum_{n\le T}r(n)n^{-1/8-it}\) is not a valid approximation because the defining series diverges at \(\sigma=1/8\); truncation artifacts dominate.

### 3.3 Zeros of \(A\) near \(\operatorname{Re}s=1/8\)

A coarse evaluation of \(|A(1/8+it)|\) at \(t=0.5,1.0,\dots,12.0\) (23 points, low-precision quadrature \(\sim10^{-3}\)) gives min \(0.2032\) at \(t=1.0\), max \(3.8296\), all positive. At the 40 scaled zero locations \(t=\gamma/4\) the values are the direct evaluations in §1, all nonzero (min \(0.2385\)). Thus we find no zero of \(A\) on the sampled segment of the line. This does not rule out zeros near the line or at larger \(t\): \(A\) is meromorphic and not a Dirichlet polynomial; its zeros are isolated complex points, and a complex zero off \(\operatorname{Re}s=1/8\) would not appear as a dip on the real line. There is no known functional equation or reality symmetry forcing \(A(\rho/4)=0\): real coefficients imply only \(A(\bar s)=\overline{A(s)}\), so a cancellation at \(\rho/4\) would occur simultaneously at \(\bar\rho/4\), but nothing forces either. Whether \(A\) can vanish at scaled zeros, and whether it has zeros in \(0<\operatorname{Re}s<1/4\), are open problems.

## 4. Inverse theorem, lower bounds, and sharpness of \(1/8\)

### 4.1 Converse polarity

Write \(P(X)=cX^{1/2}-c'X^{1/3}+R(X)\). Partial summation gives, for \(\operatorname{Re}s>1/2\),
\[
Z_\Delta(s)=s\int_1^\infty P(t)t^{-s-1}\,dt
=\frac{cs}{s-1/2}-\frac{c's}{s-1/3}+s\int_1^\infty R(t)t^{-s-1}\,dt. \tag{4.1}
\]
If \(R(X)=O(X^\theta)\) with \(0<\theta<1/2\), the last integral converges uniformly on compact subsets of \(\operatorname{Re}s>\theta\); hence \(Z_\Delta\) continues meromorphically to \(\operatorname{Re}s>\theta\) with at most the poles \(1/2,1/3\). Since \(Z_\Delta=A/[(1+2^{-2s})\zeta(4s)]\) on \(\operatorname{Re}s>1/2\), the identity theorem applies. If \(\rho\) is a zero of \(\zeta\) of order \(m\ge1\) with \(\operatorname{Re}\rho>4\theta\), then \(s_0=\rho/4\) lies in \(\operatorname{Re}s>\theta\) and the continuation has no pole at \(s_0\), so
\[
\operatorname{ord}_{s_0}A\ge m. \tag{4.2}
\]
In particular a simple zero with \(\operatorname{Re}\rho>4\theta\) must satisfy \(A(\rho/4)=0\). This is the converse polarity theorem of Round 16 (Theorem 1.1), derived without positivity/simplicity/non-cancellation.

### 4.2 Rigorous lower bound from one non-cancelled zero

Contrapositively, if \(A(\rho/4)\ne0\) for some zero \(\rho\) of \(\zeta\), then \(R(X)\) cannot be \(O(X^\theta)\) for any \(\theta<\operatorname{Re}\rho/4\). Equivalently, for every \(\delta>0\),
\[
\limsup_{X\to\infty}\frac{|R(X)|}{X^{\operatorname{Re}\rho/4-\delta}}=+\infty, \tag{4.3}
\]
i.e. \(R(X)=\Omega(X^{\operatorname{Re}\rho/4-\varepsilon})\) in the “not-\(O\)” sense (no power saving). Under 384 every nontrivial zero has \(\operatorname{Re}\rho=1/2\), so **any one** zero with \(A(\rho/4)\ne0\) yields \(R(X)\ne O(X^{1/8-\delta})\) for every \(\delta>0\). Taking the round-14 error-controlled values (minimum \(|A(\rho_{13}/4)|>0.23848\), and all first 20 nonzero), this applies to the unweighted error \(R(X)=P(X)-cX^{1/2}+c'X^{1/3}\) as well as to smoothed residuals. It makes the exponent \(1/8\) sharp modulo \(X^\varepsilon\) (or modulo logarithmic factors). Note carefully this is **not** a lower bound \(\Omega(X^{1/8})\) with a positive constant: (4.3) rules out power saving only; a bound like \(X^{1/8}/\log X\) is not excluded by this contour argument.

### 4.3 Infinitely many zeros versus one, and what is unconditional

Under RH (384) all zeros have the same real part \(1/2\), so non-cancellation for infinitely many zeros gives exactly the same exponent conclusion as non-cancellation at one zero: no \(O(X^{1/8-\delta})\). What “infinitely many” could add is quantitative/oscillatory information in the smoothed explicit sum: if infinitely many residues \(r_\rho\tilde w(\rho/4)\) are nonzero with enough lower bounds/mean-square control, the almost-periodic function in \(\log X\) cannot converge to zero uniformly, potentially giving \(\Omega\) statements or positive mean-square lower bounds. Turning that into a theorem requires control of \(1/\zeta'(\rho)\), multiplicities, and correlations of residues — none is known; the symmetric residue sum alone gives only (4.3) from a single term via analytic continuation. Without RH, Hardy’s theorem supplies infinitely many critical-line zeros; non-cancellation at any one of them already forbids \(O(X^{1/8-\delta})\). If there are off-line non-cancelled zeros (\(1/2<\beta<1\)), (4.2) gives the stronger exponent \(\beta/4>1/8\); if one had non-cancellation at infinitely many zeros with \(\beta_j\to1\), the error would have to be \(\Omega(X^{1/4-\varepsilon})\). Round 16’s equivalence “error bound + all-zero non-cancellation \(\Rightarrow\) RH” remains a statement about hypotheses; with 384 the RH half is proved unconditionally, but all-zero non-cancellation is not.

**Unconditional status of lower bounds.** Strictly unconditionally (without accepting the numerical certificate \(A(\rho_1/4)\ne0\) as a formal proof), family 384 proves RH but says nothing about values of \(A\) at \(\rho/4\). No analytic argument in this framework proves \(A(\rho/4)\ne0\) at even one zero; hence no rigorous \(\Omega(X^{1/8-\varepsilon})\) for \(P(X)\) is currently proved unconditionally. Finite numerical evaluations with explicit error control are rigorous in the informal interval-arithmetic sense and could in principle be formalized; until then the sharpness statement is conditional on the finite certificate. The classical lower bounds for the \(d=2\) primitive ellipse problem (Nowak’s \(\int_1^Y|R|\gg Y^{1/4}\)) use a different integral-mean method and do not directly extend to this \(d=4\) count. Our numerical sharpness check on \(X\in[10^6,10^{11}]\) (output §5) shows \(\max |R_{\rm tri}|/X^{1/8-\delta}\) increasing with \(X\) for \(\delta=0.005,0.01,0.02\), consistent with the theorem and with no power saving.

## 5. Status ledger and open problems

* **Proved (using 384 + published polynomial growth):** exact contour/residue formula (1.1)–(1.5) with multiplicities, log-periodic \(m\)-sum, trivial-zero/pole bookkeeping, symmetric convergence of zero partial sums, \(O_w(X^{-1/6})\) remainder and improvement to \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\).
* **Corrected/clarified:** round-16 \(O(X^{-1/6})\) valid but not sharp; triangular \(w_1\) formula has the extra residue \(Z_\Delta(0)=-3/8\) (and is not a \(C_c^\infty\) theorem without extra estimates); the \(m\)-sum is absolutely convergent.
* **Numerical (finite range):** first 40 direct values nonzero; first 5–10 zeros explain \(\sim83\%/91\%\) (smooth) and \(96\%/97\%\) (triangle) of the normalized residual variance; first 20 give \(93\%/98\%\), first 40 give \(98\%/99\%\); residual after 40 zeros is compatible with zero-tail + \(m\)-sum; no zero of \(A\) found in coarse line scan.
* **Conditional on finite numeric certificate:** sharpness \(\Omega(X^{1/8-\varepsilon})\)-in-the-no-power-saving-sense and nonexistence of \(O(X^{1/8-\delta})\) for every \(\delta>0\).
* **Open:** absolute convergence or mean-square theory for the scaled residues; control of \(1/\zeta'(\rho)\) and multiplicities; all-zero non-cancellation; simplicity of zeros of \(\zeta\); zeros of \(A\) near \(\operatorname{Re}s=1/8\); distribution/arithmetic model for \(|A(\rho/4)|\); quantitative lower bound \(\Omega(X^{1/8})\) without power loss; unweighted upper bound \(O_\varepsilon(X^{1/8+\varepsilon})\) (needs \((L_*)\) or mean-square substitute).
