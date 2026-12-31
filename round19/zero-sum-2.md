# Round 19 — Complete residue bookkeeping and \(C_c^\infty\) zero-sum reconstruction

**Date:** 2026-12-30. **Scope:** rigorous smoothed explicit zero-sum for genuine \(C_c^\infty((0,\infty))\) weights, every pole/residue of \(Z_\Delta(s)\tilde w(s)X^s\), arbitrary left contour shifts, triangular \(s=0\) term, and higher-zero reconstruction (zeros 1–60).
**Script/output:** `experiments/pythagorean_zeta_round19_zerosum.py` \(\to\) `experiments/output_round19_zerosum.txt`; new direct values \(A(\rho_j/4)\), \(j=41,\ldots,60\), cached in `experiments/round19_extra_cache.json`.
**Read:** `round18/explicit-zero-sum.md`, `round16/wildcard-converses.md`, `round14/direct-noncancellation.md`, `round13/scaled-zero-signal.md`, `round13/multiple-zeta.md`, `round13/erh-384-check.md`, `round11/close-the-gap.md`, `round15/growth-3.md`. Family 384 is treated as verified RH; no file under `~/lean` was modified.

## 0. Verdict box

1. **[CONVENTION]** With the Round-16/18 normalization \(S_w(X)=\sum_{\rm seeds}w(\Delta/X)\) and \(\tilde w(s)=\int_0^\infty w(y)y^{s-1}dy\), the Mellin integrand is
   \[
   F_w(s,X)=Z_\Delta(s)\tilde w(s)X^s=\frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})\zeta(4s)},\qquad Z_\Delta=\frac{A(s)}{(1+2^{-2s})\zeta(4s)}.
   \]
   There is **no separate \(1/s\)** for \(C_c^\infty\) weights: \(\tilde w\) is entire. A factor \(1/s\) appears only if one uses the Perron normalization, or is already present in a non-smooth weight such as \(\tilde w_1(s)=1/[s(s+1)]\). At \(s=0\), \(Z_\Delta\) is analytic with \(Z_\Delta(0)=-3/8\) (from \(A(0)=3/8,\zeta(0)=-1/2\)); an extra \(1/s\) would create a simple pole of residue \(Z_\Delta(0)\tilde w(0)=-3\tilde w(0)/8\).
2. **[COMPLETE RESIDUE TABLE]** All singularities of \(F_w(s,X)\) are: simple poles at \(s=1/2\) (residue \((c/2)\tilde w(1/2)X^{1/2}\)) and \(s=1/3\) (residue \(-(c'/3)\tilde w(1/3)X^{1/3}\)); scaled-zero poles \(\rho/4\) on \(\operatorname{Re}s=1/8\) (under 384) with multiplicity-safe canonical residues; the infinite absolutely convergent \(m\)-sum of simple poles at \(s=i\tau_m\), \(\tau_m=\pi(2m+1)/(2\log2)\), on \(\operatorname{Re}s=0\); a harmless simple **zero** at \(s=1/4\) from the pole of \(\zeta(4s)\) at \(4s=1\) (no residue); an analytic point at \(s=0\); trivial-zero poles at \(s=-n/2\), \(n\ge1\), i.e. simple poles at negative odd integers \(-m\) (when \(A(-m)\ne0\)) and at negative half-integers, while negative even integers \(-m\) are zeros of \(Z_\Delta\) because \(A\) vanishes to order \(\ge2\) there (Au); and negative non-integral poles of \(A\) at \(s=-m/3\), \(\gcd(m,6)=1\).
3. **[EXACT FORMULA]** For every fixed \(c_1\in(-1/3,0)\) (and indeed every fixed \(c_1\) not a pole), with symmetric zero truncation,
   \[
   S_w(X)=\frac c2\tilde w(\tfrac12)X^{1/2}-\frac{c'}3\tilde w(\tfrac13)X^{1/3}
   +\sum_{m\in\mathbb Z}\frac{A(i\tau_m)\tilde w(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}X^{i\tau_m}
   +\sum_{\rho}\operatorname*{Res}_{s=\rho/4}\frac{A(s)\tilde w(s)X^s}{(1+2^{-2s})\zeta(4s)}+R_{c_1}(X),
   \tag{0.1}
   \]
   with \(R_{c_1}(X)=\frac1{2\pi i}\int_{(c_1)}Z_\Delta(s)\tilde w(s)X^s\,ds\), \(|R_{c_1}(X)|\le C_{w,c_1}X^{c_1}\). The \(m\)-sum is absolutely convergent; the scaled-zero sum is symmetrically convergent without simplicity/non-cancellation, and its absolute convergence still requires a \(1/\zeta'\) (or canonical-residue) growth hypothesis.
4. **[REMAINDER / ARBITRARY LEFT SHIFT — CORRECTION OF EARLIER CAUTION]** Earlier rounds stopped at \(O_w(X^{-1/6})\) or \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\). In fact, because \(A\) is meromorphic with polynomial vertical growth in every compact vertical strip and \(1/\zeta(4s)\) decays polynomially on every line \(\operatorname{Re}s=c<0\) by the functional equation, one may shift to **any** fixed \(c_1=-N-\delta\) avoiding poles. Crossing \(-1/3,-1/2,\ldots\) adds finitely many residues at A-poles and trivial zeros. Thus for every \(M>0\) there is a fixed \(c_1<-M\) and \(C_{w,M}<\infty\) with \(|R_{c_1}(X)|\le C_{w,M}X^{-M}\): **arbitrary negative powers are rigorously attainable for each fixed shift \(M\)**. A single infinite sum over all negative poles would additionally need control as \(\operatorname{Re}s\to-\infty\) (or growth of the constants with \(M\)); that stronger global statement is not proved by 384.
5. **[CONVERGENCE]** The \(m\)-sum converges absolutely: \(|\tilde w(i\tau_m)|\) decays faster than any power, \(|A(i\tau_m)|\) grows polynomially, and the functional equation gives \(|1/\zeta(4i\tau_m)|\ll |\tau_m|^{-1/2}\log|\tau_m|\). The scaled-zero series is not known to converge absolutely; it would follow from simple zeros plus \(\sum_{|\gamma|\le T}|\zeta'(\rho)|^{-1}\ll T^M\) (then rapid decay of \(\tilde w\) of order \(N>M+2\) suffices), or from analogous polynomial bounds on the canonical derivative residues at multiple zeros. No such bound follows from 384.
6. **[TRIANGULAR WEIGHT]** For \(w_1(y)=(1-y)_+\), \(\tilde w_1(s)=1/[s(s+1)]\) has residue \(1\) at \(s=0\), giving
   \[
   S_{w_1}(X)=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}-\frac38+\sum_\rho C_\rho X^{\rho/4}+M(X)+R_{\rm tri}(X),
   \qquad C_\rho=\frac{4A(\rho/4)}{(1+2^{-\rho/2})\rho(\rho+4)\zeta'(\rho)},
   \tag{0.2}
   \]
   with \(M(X)\) the \(m\)-sum. This is consistent with Round 18 (1.6). Caveat: \(w_1\notin C_c^\infty\), and adding the \(-3/8\) term makes the numerical formula work dramatically better, but a rigorous \(O(X^{-1/3+\varepsilon})\) remainder for \(w_1\) needs an integrable bound on \(|Z_\Delta(c+it)|/|t|^2\) on a negative line, not currently supplied by 384.
7. **[NUMERICS, 60 ZEROS]** New direct values \(A(\rho_j/4)\), \(j=41,\ldots,60\), are all nonzero (min \(|A|=1.085\) over 41–60; overall min remains \(|A(\rho_{13}/4)|=0.238493\); max now \(13.123\) at \(j=59\)). For three genuine \(C_c^\infty\) bumps on supports \((0.2,0.8)\), \((0.05,0.45)\), \((0.35,0.95)\), the first 60 scaled zeros explain \(98.88\%\), \(97.38\%\), \(99.11\%\) of the observed normalized variance on \(10^6\le X\le10^{11}\), with residual RMS \(0.00824,0.00917,0.00884\). Going from 40 to 60 zeros reduces RMS only by factors \(1.12,1.09,1.16\); extrapolated zero-tail RMS beyond \(j=60\) is \(0.00367,0.00290,0.00575\), so the remaining residual is plausibly dominated by the uncomputed log-periodic \(m\)-sum plus the zero tail.
8. **[TRIANGULAR NUMERICS]** Including \(-3/8\), the 60-zero model gives RMS \(0.00586\), correlation \(0.9893\), variance explained \(98.82\%\); without \(-3/8\), RMS is \(0.03825\) and correlation \(0.9203\) even at \(N=60\). This confirms the Round-18 \(s=0\) correction and extends it to 60 zeros.

## 1. Poles and residues of \(Z_\Delta(s)\tilde w(s)X^s\)

### 1.1 Inputs on \(A\) and on the denominator

We use the standard facts collected in Rounds 11–18:
* \(A(s)=\xi_{B_2}(s)\) is meromorphic on \(\mathbb C\), with simple poles at \(s=1/2\) and at \(s=k/3\) with \(k\le1\), \(k\equiv1\) or \(5\pmod6\); thus positive poles are \(1/2,1/3\), and negative poles are \(-1/3,-5/3,-7/3,-11/3,\ldots\). It has polynomial vertical growth on every compact vertical strip (Au/Essouabri/BBBF), and Zhai gives \(|A(\sigma+it)|\ll |t|^{8(1/2-\sigma)/3}\log|t|\) for \(1/8<\sigma_0\le\sigma\le1/2\) (in particular \(|A(1/8+it)|\ll|t|\log|t|\)). At \(s=0\), \(A(0)=3/8\); at negative even integers \(A(-2N)=0\) to order \(\ge2\) (Au Theorem 1.2); at negative odd integers \(A(-m)\ne0\) is verified for \(1\le m\le15\) and predicted in general.
* \(1+2^{-2s}\) is entire, nonzero for \(\operatorname{Re}s>0\) and for \(\operatorname{Re}s<0\), with simple zeros at \(s=i\tau_m\), \(\tau_m=\pi(2m+1)/(2\log2)\), \(m\in\mathbb Z\); derivative there is \(2\log2\).
* \(\zeta(4s)\) has a simple pole at \(s=1/4\) (so \(1/\zeta(4s)\) has a simple zero there), simple trivial zeros at \(s=-n/2\) (\(n\ge1\)), and nontrivial zeros at \(s=\rho/4\); under 384, \(\operatorname{Re}(\rho/4)=1/8\). Also \(\zeta(4i\tau_m)\ne0\): use the functional equation \(\zeta(z)=\chi(z)\zeta(1-z)\) with \(\operatorname{Re}(1-4i\tau_m)=1>1\) and \(\sin(2\pi i\tau_m)\ne0\) for \(\tau_m\ne0\).

### 1.2 Exhaustive singularity list

| location | nature of \(Z_\Delta\) | residue of \(Z_\Delta(s)\tilde w(s)X^s\) / decision |
|---|---|---|
| \(s=1/2\) | simple pole of \(A\); \(\zeta(2)\ne0\), \(1+2^{-1}\ne0\) | \(\frac c2\tilde w(\frac12)X^{1/2}\), \(c=\Gamma(1/4)^2/(\sqrt2\pi^{5/2})=0.5313399\ldots\) |
| \(s=1/3\) | simple pole of \(A\); \(\zeta(4/3)\ne0\) | \(-\frac{c'}3\tilde w(\frac13)X^{1/3}\), \(c'=0.2974615\ldots\) |
| \(s=\rho/4\) | pole of order \(m=\operatorname{ord}_\rho\zeta\), unless cancelled by a zero of \(A\) | canonical residue (1.4); simple zero \(\rho\): \(r_\rho\tilde w(\rho/4)X^{\rho/4}\), \(r_\rho=A(\rho/4)/[4\zeta'(\rho)(1+2^{-\rho/2})]\); under 384 all on \(\operatorname{Re}s=1/8\) |
| \(s=1/4\) | simple zero from \(1/\zeta(4s)\); \(A(1/4)\ne0\) | none (legitimately no residue); \(A(1/4)=4.2944\ldots\) numerically |
| \(s=i\tau_m\) | simple poles of \(1/(1+2^{-2s})\), \(m\in\mathbb Z\) | \(\frac{A(i\tau_m)\tilde w(i\tau_m)}{2\log2\,\zeta(4i\tau_m)}X^{i\tau_m}\); infinite absolutely convergent sum |
| \(s=0\) | analytic; \(Z_\Delta(0)=-3/8\), \(Z_\Delta'(0)=-\log2/8\) | no pole for \(C_c^\infty\) weights; if an explicit \(1/s\) is present, residue \(Z_\Delta(0)\tilde w(0)=-3\tilde w(0)/8\) |
| \(s=-n/2\), \(n\ge1\) | simple pole from trivial zero \(\zeta(-2n)=0\), unless A vanishes | \(\frac{A(-n/2)}{4(1+2^n)\zeta'(-2n)}X^{-n/2}\tilde w(-n/2)\) |
| \(s=-m\), \(m\ge1\) even | \(A\) zero order \(\ge2\), \(\zeta\) simple zero \(\Rightarrow\) zero of \(Z_\Delta\) order \(\ge1\) | no pole; under Au’s conjecture simple zero |
| \(s=-m\), \(m\ge1\) odd | \(\zeta(-4m)=0\) simple; if \(A(-m)\ne0\): simple pole | \(\frac{A(-m)}{4(1+2^{2m})\zeta'(-4m)}X^{-m}\tilde w(-m)\); at \(m=1\), \(A(-1)=-11/4480\), \(\zeta'(-4)=0.00798381\), residue \(-0.0153771\) (verified two ways) |
| \(s=-m/3\), \(\gcd(m,6)=1\) | simple pole of \(A\); \(-4m/3\notin\mathbb Z\), \(\zeta(-4m/3)\ne0\), \(1+2^{2m/3}>0\) | \(\frac{\operatorname{Res}_{s=-m/3}A}{(1+2^{2m/3})\zeta(-4m/3)}X^{-m/3}\tilde w(-m/3)\); first at \(-1/3,-5/3,-7/3,-11/3,\ldots\) |

No half-integer pole \(s=-n/2\) with \(n\) odd coincides with a pole \(k/3\) of \(A\) (that would force \(2m=3n\) with \(n\) odd); no negative even integer is a pole of \(A\). At negative odd integers the displayed residue is automatically zero if \(A(-m)=0\), so the formula is uniform; if \(A(-m)\ne0\) (verified for small \(m\)), it is a genuine simple pole. Negative even integers have no pole because the order-\(\ge2\) zero of \(A\) beats the simple trivial zero of \(\zeta\).

**Multiplicity-safe scaled-zero residue.** If \(\zeta(z)=(z-\rho)^m h(z)\), \(h(\rho)\ne0\), \(s_0=\rho/4\), put \(f_X(s)=A(s)\tilde w(s)X^s/(1+2^{-2s})\); then
\[
\operatorname*{Res}_{s=s_0}\frac{f_X(s)}{(1+2^{-2s})\zeta(4s)}
=\frac1{4^m(m-1)!}\left.\frac{d^{m-1}}{ds^{m-1}}\frac{f_X(s)}{h(4s)}\right|_{s=s_0}.
\tag{1.1}
\]
This is valid whether or not \(A(s_0)=0\); if \(A\) vanishes there, the residue may simply vanish. It uses derivatives of \(A,\tilde w\) and the local inverse of \(\zeta\), never a pointwise \(1/\zeta'(\rho)\) at multiple zeros.

## 2. Exact contour theorem, convergence, and remainder

### 2.1 Contour shift and exact identity

Mellin inversion on \(\operatorname{Re}s=c_0>1/2\) gives \(S_w(X)=\frac1{2\pi i}\int_{(c_0)}F_w(s,X)\,ds\). Let \(c_1<c_0\) be fixed and not a pole of \(F_w\); in particular \(c_1<0\) may be chosen arbitrarily negative. On the rectangle with vertical sides \(c_0,c_1\) and horizontal sides \(\operatorname{Im}s=\pm T\), \(T\to\infty\) avoiding poles:
* \(|\tilde w(\sigma\pm iT)|\ll_{w,\sigma,N}(1+T)^{-N}\) for every \(N\);
* \(X^s\) is bounded on the compact strip \(c_1\le\sigma\le c_0\);
* \(Z_\Delta\) is polynomially bounded on the closed strip away from horizontal lines through poles: \(A\) by Au/Essouabri/BBBF on that compact vertical strip, \(1/\zeta(4s)\) by the functional equation on negative lines (see §2.2), and \(1/(1+2^{-2s})\) is bounded on lines \(\operatorname{Re}s\ne0\); near \(\operatorname{Re}s=0\) the horizontal lines are chosen away from \(\tau_m\).

Thus horizontal integrals tend to zero. The right vertical integral is \(S_w(X)\); moving to \(c_1\) gives the exact identity
\[
S_w(X)=\sum_{c_1<\operatorname{Re}s<c_0}\operatorname*{Res}F_w(s,X)
+\frac1{2\pi i}\int_{(c_1)}F_w(s,X)\,ds,
\tag{2.1}
\]
where the sum over scaled zeros is understood as the symmetric limit over \(|\operatorname{Im}s|\le T\) (equivalently \(|\operatorname{Im}\rho|\le4T\)). For \(c_1\in(-1/3,0)\) the finite part of the residue sum is exactly the main terms at \(1/2,1/3\), the \(m\)-sum at \(i\tau_m\), and the scaled-zero residues; the zero at \(1/4\) is crossed but contributes nothing, and \(s=0\) is analytic. This proves (0.1) without simplicity or non-cancellation.

### 2.2 Growth on negative lines and absolute convergence

Proof of the bounds used above:
* **Negative line, \(c<0\):** By the functional equation \(\zeta(4s)=\chi(4s)\zeta(1-4s)\), where \(|\chi(\sigma+it)|\asymp |t|^{1/2-\sigma}\) uniformly on fixed vertical lines \(|\operatorname{Im}s|\ge2\). Thus
  \[
  \left|\frac1{\zeta(4s)}\right|\asymp |t|^{4\sigma-1/2}\left|\frac1{\zeta(1-4s)}\right|.
  \]
  If \(\sigma=c<0\), then \(\operatorname{Re}(1-4s)=1-4c>1\), so both \(\zeta(1-4s)\) and its reciprocal are bounded uniformly in \(t\) (absolute Euler product); hence \(1/\zeta(4s)=O(|t|^{4c-1/2})\), a genuine power decay. On \(0<c<1/8\), \(\operatorname{Re}(1-4s)=1-4c>1/2\), and under 384 Titchmarsh’s inverse bound gives \(|1/\zeta(1-4s)|\ll_{c,\varepsilon}|t|^\varepsilon\), so \(Z_\Delta(c+it)\) is still polynomially bounded on every fixed line \(c\ne0\).
* **\(m\)-sum is absolutely convergent:** \(\zeta(4i\tau_m)\ne0\) and \(|\chi(4i\tau_m)|\asymp |\tau_m|^{1/2}\), while on \(\operatorname{Re}=1\) the classical bound \(|1/\zeta(1+it)|\ll\log|t|\) holds (a consequence of the zero-free line \(\operatorname{Re}=1\), available unconditionally and in particular from 384). Hence
  \[
  |1/\zeta(4i\tau_m)|\ll |\tau_m|^{-1/2}\log|\tau_m|.
  \]
  Combining with \(|A(i\tau_m)|\ll |\tau_m|^{M}\) (polynomial growth on the imaginary axis) and \(|\tilde w(i\tau_m)|\ll_{w,N}|\tau_m|^{-N}\) for every \(N\) gives an absolutely summable series (indeed even without the \(|\tau_m|^{-1/2}\) gain, rapid decay would suffice). Its terms are \(4\)-antiperiodic in \(X\): \(X\mapsto4X\) multiplies \(X^{i\tau_m}\) by \(e^{i\tau_m 2\log2}=e^{i\pi(2m+1)}=-1\); hence \(M(4X)=-M(X)\) and \(M(16X)=M(X)\), and \(M(X)\) is real and uniformly bounded for \(X>0\) (pairing \(m\leftrightarrow-m-1\)).
* **Scaled-zero series:** On \(\operatorname{Re}s=\rho/4=1/8\), \(|\tilde w(\rho/4)|\ll|\gamma|^{-N}\) for every \(N\), \(|A(1/8+it)|\ll|t|\log|t|\), and \(|1+2^{-\rho/2}|^{-1}\le(1-2^{-1/4})^{-1}<\infty\). If all zeros are simple and \(\sum_{|\gamma|\le T}|\zeta'(\rho)|^{-1}\ll T^M\), the absolute sum of residues with \(|\gamma|\le T\) is \(O(T^{M+2+o(1)-N})\), so \(N>M+2\) gives absolute convergence. For multiple zeros one needs the analogous polynomial bound on the canonical derivative residues (1.1), involving derivatives of \(A\) and the local inverse \(h\). None of these extra hypotheses is known or implied by 384. What is unconditional in the present framework is the symmetric contour limit in (2.1), not absolute convergence.

## 3. Exact remainder, arbitrary truncation, and truth of the earlier \(X^{-1/6}\) claim

For fixed \(c_1\notin\{\text{poles}\}\),
\[
|R_{c_1}(X)|\le \frac{X^{c_1}}{2\pi}\int_{-\infty}^{\infty}|Z_\Delta(c_1+it)\tilde w(c_1+it)|\,dt
=: C_{w,c_1}X^{c_1},
\tag{3.1}
\]
because the integral converges absolutely by polynomial growth of \(Z_\Delta\) on the line and rapid decay of \(\tilde w\). This answers the remainder question precisely:
* At \(c_1=-1/6\): \(O_w(X^{-1/6})\), confirming Round 16/18.
* At \(c_1=-1/3+\varepsilon\): \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\) with no additional residues (the nearest singularity to the left of 0 is the A-pole \(-1/3\); the zero at \(1/4\) and the point \(s=0\) are harmless).
* Crossing \(-1/3\) adds the finite residue there; taking \(c_1\in(-1/2,-1/3)\) gives \(O_{w,\varepsilon}(X^{-1/2+\varepsilon})\) plus that residue. Crossing \(-1/2\) adds the trivial-zero residue from \(s=-1/2\); then \(-5/3,-7/3,\ldots\) and the odd negative integers \(-1,-3,\ldots\) are crossed one by one.
* **Arbitrary negative power:** for every fixed \(M>0\), choose \(c_1<-M\) not a pole; crossing the finitely many poles in \((-M,c_1)\) adds finitely many explicit residues, and (3.1) gives \(|R_{c_1}(X)|\le C_{w,c_1}X^{-M}\). Thus a remainder smaller than any prescribed negative power is legitimately obtainable. This is stronger than the earlier conservative statements that stopped at \(O_w(X^{-1/6})\) or \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\).
* **What is not claimed:** the constant \(C_{w,c_1}\) depends on \(c_1\) and can grow as \(c_1\to-\infty\), since it uses the polynomial exponent \(M([c_1,c_0])\) of \(A\) on wider strips. Therefore one cannot automatically interchange \(N\to\infty\) and \(X\to\infty\), nor assert without further growth control that the infinite sum over all negative residues converges to a single “full explicit formula” as \(\operatorname{Re}s\to-\infty\). For each finite target exponent the statement is rigorous under the published polynomial bounds on compact vertical strips (Au/Essouabri/BBBF). If one insists only on explicit published exponents on positive lines, the safe unconditional range is \(c_1>-1/3\) (or any finite shift using the general polynomial-growth theorem).

## 4. Triangular weight \(w_1(y)=(1-y)_+\) and the \(Z_\Delta(0)\) term

For \(w_1(y)=1-y\) on \(0<y<1\), zero elsewhere, \(\tilde w_1(s)=1/[s(s+1)]\) (meromorphic, simple poles at \(0\) and \(-1\), residue \(1\) at \(0\) and \(-1\) at \(-1\)). The formal contour shift to \(c_1\in(-1/3,0)\) crosses:
* \(s=1/2\): \((c/2)\tilde w_1(1/2)X^{1/2}=\frac{2c}{3}X^{1/2}\);
* \(s=1/3\): \(-(c'/3)\tilde w_1(1/3)X^{1/3}=-\frac{3c'}4X^{1/3}\);
* \(s=\rho/4\): \(r_\rho\tilde w_1(\rho/4)=r_\rho\cdot16/[\rho(\rho+4)]=4A(\rho/4)/[(1+2^{-\rho/2})\rho(\rho+4)\zeta'(\rho)]=C_\rho\);
* \(s=i\tau_m\): the \(m\)-sum \(M(X)\);
* \(s=0\): \(\operatorname{Res}_{s=0}Z_\Delta(s)X^s/[s(s+1)]=Z_\Delta(0)X^0=-3/8\).

This yields (0.2), exactly matching Round 18 (1.6) and the numerical coefficient identity \(C_\rho=16r_\rho/[\rho(\rho+4)]\). The \(s=0\) term is genuine and non-negligible at \(X=10^6\)–\(10^{11}\) when divided by \(X^{1/8}\) (it is \(-3/(8X^{1/8})\)). Caveats:
1. \(w_1\notin C_c^\infty((0,\infty))\): it is nonzero at \(0\) and not flat at \(1\), so \(\tilde w_1(s)=O(|t|^{-2})\). The vertical integral on \(c_1\in(-1/3,0)\) is controlled by \(|Z_\Delta(c_1+it)|/|t|^2\), requiring at least \(o(|t|^2)\) growth of \(Z_\Delta\) on that negative line. Round 11/18 do not supply an explicit negative-line exponent for \(A\); 384 alone only supplies RH, not vertical growth. Thus (0.2) is rigorous as a residue identity when the contour integral is convergent, and numerically validated, but its \(O(X^{-1/3+\varepsilon})\) remainder is not proved under the minimal smooth-weight assumptions. (Using instead \(c\in(1/8,1/2)\), Round 11 proves the averaged theorem \(S_{w_1}(X)=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\) without the zero-sum terms.)
2. \(\tilde w_1\) has a pole at \(s=-1\). Shifting past \(-1\) meets the simple pole \(Z_\Delta(-1)\) (from \(A(-1)\ne0\) and \(\zeta(-4)=0\)), producing a double pole whose residue involves \((Z_\Delta\tilde w_1)'(-1)\); any formula truncated below \(-1\) must include this derivative residue.
3. The constant \(-3/8\) relies on \(A(0)=3/8\) (Au–Onodera / Round 13), hence on the meromorphic continuation normalization of \(A\), not on 384 alone.

**Numerical verification (same 55-point grid, \(10^6\le X\le10^{11}\), exact enumeration):** \(w_1\) has observed residual RMS \(0.05392\). Including \(-3/8\):

| \(N\) | RMS(pred) | RMS(obs\(-\)pred) | correlation | variance explained |
|---:|---:|---:|---:|---:|
| 5 | 0.05251 | 0.01127 | 0.9584 | 95.63% |
| 10 | 0.05318 | 0.00913 | 0.9728 | 97.14% |
| 20 | 0.05329 | 0.00799 | 0.9793 | 97.81% |
| 40 | 0.05426 | 0.00635 | 0.9871 | 98.61% |
| 60 | 0.05466 | 0.00586 | 0.9893 | 98.82% |

At \(N=20\), omitting \(-3/8\) gives RMS \(0.03926\), corr \(0.8971\); including it gives \(0.00799\), \(0.9793\). At \(N=60\), without \(-3/8\) still RMS \(0.03825\), corr \(0.9203\). Block RMS (1–10, 11–20, 21–30, 31–40, 41–50, 51–60) is \(0.03472,0.00388,0.00416,0.00285,0.00121,0.00177\); a block-power fit gives slope \(-1.308\) and extrapolated tail RMS \(0.00226\) beyond \(j=60\).

## 5. Numerical reconstruction for three genuine \(C_c^\infty\) weights and 60 zeros

### 5.1 Setup, seeds, and new direct values

All primitive \(B_2\) seeds with \(\Delta=mn(m+n)(m+2n)\le10^{11}\) were enumerated exactly (\(166{,}650\) int64 areas) and all \(S_w(X)\) were evaluated by sorted binary search plus direct summation over the support, on 55 log-spaced \(X\in[10^6,10^{11}]\). Three genuine \(C_c^\infty\) bumps were used, all supported inside \((0,1)\):
\[
w(y)=\exp\!\left(-\frac{h^2}{(y-a)(b-y)}\right)\quad(a<y<b),\qquad 0\ \text{otherwise},
\]
with \((a,b,h)=(0.20,0.80,0.30)\) [W_A, center 0.50], \((0.05,0.45,0.20)\) [W_B, low-\(y\)], and \((0.35,0.95,0.30)\) [W_C, high-\(y\)]. Equivalently \(\exp(-1/(1-t^2))\), \(t=(y-(a+b)/2)/h\). Their Mellin transforms \(\tilde w(s)=\int_a^b w(y)y^{s-1}dy\) were computed by 360-point Gauss–Legendre; checking against 720 nodes at \(s=1/2+it\) for \(t=0,\gamma_{20}/4,\gamma_{40}/4,\gamma_{60}/4\) gave maximum relative differences \(1.99\times10^{-13}\), \(2.94\times10^{-13}\), \(7.05\times10^{-14}\). Main terms \(\frac c2\tilde w(1/2)X^{1/2}-\frac{c'}3\tilde w(1/3)X^{1/3}\) use the real Mellin values \(\tilde w(1/2)=0.192800,0.185734,0.167416\) and \(\tilde w(1/3)=0.218892,0.239316,0.181042\).

Direct \(A(\rho_j/4)\) for \(j=41,\ldots,60\) were computed with the Round-14 Mellin–Barnes continuation (panel 0.8, 16-point GL, 20 dps, \(T=\max(18,2.2\gamma/4+6)\)); a tighter check (panel 0.5, 14-point GL, \(T+8\)) at \(j=41\) and \(j=60\) agreed to relative \(\sim4\times10^{-6}\). All 60 values are nonzero; over 41–60 the minimum is \(1.0850\) at \(j=48\), max \(13.1231\) at \(j=59\), and \(\sum_{j=41}^{60}|r_\rho|^2=3.9104\) (first 40: \(5.7928\); all 60: \(9.7032\)).

### 5.2 Variance explained, residual, and tail estimates

For each weight, the normalized observed residual is \((S_w(X)-\text{main})/X^{1/8}\), compared with \(2\operatorname{Re}\sum_{j\le N}r_{\rho_j}\tilde w(\rho_j/4)X^{i\gamma_j/4}\). Each weight has observed RMS \(0.07789\) (W_A), \(0.05671\) (W_B), \(0.09395\) (W_C).

| weight | \(N\) | RMS(pred) | RMS(obs\(-\)pred) | corr | variance explained |
|---|---:|---:|---:|---:|---:|
| W_A | 5 | 0.07385 | 0.02677 | 0.9392 | 88.19% |
| W_A | 10 | 0.07599 | 0.01619 | 0.9783 | 95.68% |
| W_A | 20 | 0.07697 | 0.01221 | 0.9879 | 97.54% |
| W_A | 40 | 0.07916 | 0.00920 | 0.9933 | 98.61% |
| W_A | 60 | 0.07801 | 0.00824 | 0.9944 | 98.88% |
| W_B | 5 | 0.05274 | 0.01951 | 0.9390 | 88.16% |
| W_B | 10 | 0.05451 | 0.01466 | 0.9662 | 93.32% |
| W_B | 20 | 0.05483 | 0.01268 | 0.9748 | 95.00% |
| W_B | 40 | 0.05562 | 0.00997 | 0.9846 | 96.91% |
| W_B | 60 | 0.05586 | 0.00917 | 0.9870 | 97.38% |
| W_C | 5 | 0.08771 | 0.03442 | 0.9306 | 86.58% |
| W_C | 10 | 0.09021 | 0.02374 | 0.9677 | 93.61% |
| W_C | 20 | 0.09222 | 0.01659 | 0.9844 | 96.88% |
| W_C | 40 | 0.09427 | 0.01025 | 0.9941 | 98.81% |
| W_C | 60 | 0.09397 | 0.00884 | 0.9956 | 99.11% |

Block RMS contributions (\(j=1\)–10, 11–20, 21–30, 31–40, 41–50, 51–60):
W_A \(0.07599,0.01064,0.00902,0.00403,0.00233,0.00321\); W_B \(0.05451,0.00682,0.00645,0.00429,0.00171,0.00212\); W_C \(0.09021,0.01625,0.01208,0.00702,0.00300,0.00464\). Power-law fits to the six block RMS values give slopes \(-1.448,-1.407,-1.376\) and extrapolated zero-tail RMS beyond \(j=60\) of \(0.00367,0.00290,0.00575\), respectively. Thus adding zeros 41–60 lowers the residual by factors only \(1.12,1.09,1.16\), and the remaining residual \(0.008\)–\(0.009\) is of the order expected from the zero tail plus the uncomputed \(m\)-sum. The latter is uniformly bounded before division by \(X^{1/8}\), so its normalized contribution decays like \(X^{-1/8}\) (from \(0.178\) at \(10^6\) to \(0.043\) at \(10^{11}\)); it was not evaluated here because \(A(i\tau_m)\) lies on \(\operatorname{Re}s=0\), outside the \(0<\operatorname{Re}s<1/3\) strip of the MB continuation used for the direct table. This is the main quantitative caveat on the finite-\(X\) reconstruction.

## 6. Status ledger

* **Proved (given 384 for zero locations + published polynomial vertical growth):** exhaustive residue classification; exact contour identity (2.1) with multiplicity-safe canonical residues; absolute convergence of the \(m\)-sum; conditional absolute convergence criterion for the scaled-zero sum; remainder \(O_{w,c_1}(X^{c_1})\) for every fixed non-pole \(c_1\), hence \(O_w(X^{-1/6})\), \(O_{w,\varepsilon}(X^{-1/3+\varepsilon})\), and arbitrary negative powers for each finite target exponent.
* **Corrected/clarified:** no separate \(1/s\) for \(C_c^\infty\) weights; \(s=1/4\) is a zero not a pole; negative even integers are zeros of \(Z_\Delta\) while negative odd integers (when \(A(-m)\ne0\)) and negative half-integers are trivial-zero poles; negative A-poles occur at \(-m/3\), \(\gcd(m,6)=1\); arbitrary left shift is valid for finite shifts, but a single \(\operatorname{Re}s\to-\infty\) summed formula needs extra growth control as the line moves left; triangular weight needs the \(-3/8\) residue and a negative-line integrability caveat.
* **Numerical (finite range):** direct \(A(\rho_j/4)\) for \(j\le60\) all nonzero; three \(C_c^\infty\) bumps reconstructed to \(97.4\%\text{--}99.1\%\) variance with 60 zeros; residual \(0.0082\text{--}0.0092\) consistent with zero-tail plus \(m\)-sum; triangular reconstruction with \(-3/8\) reaches \(98.82\%\) variance, RMS \(0.00586\), while omitting \(-3/8\) leaves RMS \(0.0383\).
* **Open:** absolute convergence/mean-square theory of the scaled-zero series (control of \(1/\zeta'(\rho)\) or canonical residues), simplicity/multiplicities, all-zero non-cancellation, evaluation of the \(m\)-sum and of \(A\) on \(\operatorname{Re}s=0\), negative-line explicit growth for the triangular weight, and a global \(\operatorname{Re}s\to-\infty\) explicit formula.
