# Round 26 — Frontier 2: Harmonic-weighted 3D Pythagorean quadruples and the alleged BSD/elliptic link

**Date:** 2026-12-31 (round 26, Frontier 2).
**Script:** `../experiments/pythagorean_zeta_round26_quads_harmonic.py`
**Output:** `../experiments/output_round26_quads_harmonic.txt` (exit 0, ~1.9 s).
**Read first:** `blueprint.md` Frontier 2, `latest-paper.tex` §"3D Pythagorean Quadruples",
`../round24/pythagorean-quads.md`, `../round25/hurwitz-waldspurger-audit.md`, `../round15/theta-lattices.md`.
**Scope:** exploratory algebra, exact modular-form computation (PARI/cypari2), finite
verification; `~/lean` was never touched. Everything new lives under `~/newmath`.

## 0. Verdict in one box
1. **Harmonic theta setup and symmetry collapse.** For homogeneous harmonic \(P\) of
degree \(k\) on \(\mathbb Z^3\), the theta series is \(\theta_P(\tau)=\sum_{v\in\mathbb Z^3}P(v)q^{|v|^2}\),
\(q=e^{2\pi i\tau}\); the variant \(q^{|v|^2/2}\) is not \(T\)-invariant for the odd lattice \(\mathbb
Z^3\). Poisson summation gives \(\theta_P\in M_{k+3/2}(\Gamma_0(4))\) (standard half-integral multiplier;
trivial nebentypus for the even \(k\) realised here), cusp for \(k>0\) whenever nonzero. **But full-shell
degree-2 and degree-3 harmonic weights vanish identically.** Shells are invariant under the 48 signed
permutations \(O_h\), so shell sums see only the \(O_h\)-average of \(P\). There is no nonzero
\(O_h\)-invariant harmonic of degree 2 (only invariant quadratic \(a^2+b^2+c^2\), not harmonic) or degree 3
(monomials in \(a^2,b^2,c^2\) have even degree), and a 1-dimensional space in degree 4 spanned by
\(H_4(a,b,c)=5(a^4+b^4+c^4)-3(a^2+b^2+c^2)^2\). Thus \(\theta_{P_2}=\theta_{P_3}=0\) for every harmonic
\(P_2,P_3\), and every degree-4 harmonic gives a scalar multiple of \(\theta_{H_4}\). (For \(k=3\),
\(P(-v)=-P(v)\) already kills the sum.)
2. **Dimension table (PARI `mfdim`) for weight \(k+3/2\) on \(\Gamma_0(4)\):**

   | \(k\) | weight | \(\dim M\) | \(\dim S\) | \(\dim E\) |
   |---:|---:|---:|---:|---:|
   | 0 | 3/2 | 1 | 0 | 1 |
   | 1 | 5/2 | 2 | 0 | 2 |
   | 2 | 7/2 | 2 | 0 | 2 |
   | 3 | 9/2 | 3 | 1 | 2 |
   | 4 | 11/2 | 3 | 1 | 2 |
   | 5 | 13/2 | 4 | 2 | 2 |

Thus \(k=2\) has no cusp space and \(\theta_{P_2}=0\); \(k=3\) has a 1-dimensional abstract cusp space but
the \(\mathbb Z^3\) harmonic theta map is zero; \(k=4\) has a 1-dimensional cusp space spanned by
\(\theta_{H_4}\).
3. **Exact degree-4 cusp identity.** Let \(f_{11/2}\) be the unique normalized cusp form
in \(S_{11/2}(\Gamma_0(4))\), with \(q\)-expansion
\(q-2q^2-8q^3+16q^4+20q^5-36q^6-32q^8-75q^9+220q^{10}+\cdots\). Then
   \[
   \boxed{\ \theta_{H_4}(\tau) =\sum_{v\in\mathbb Z^3}\bigl(5(a^4+b^4+c^4)-3(a^2+b^2+c^2)^2\bigr)q^{a^2+b^2+c^2} =12\,f_{11/2}(\tau).\ }
   \]
Verified coefficientwise to \(n\le400\) by direct lattice enumeration and by direct ordered-signed quadruple
enumeration for \(d\le120\). This is a classical-type harmonic theta identity, not a new general theorem,
but it is the exact decomposition behind Frontier 2.
4. **Coefficients and primitive sieve.** For height \(d\) (\(|v|^2=d^2\)),
\(c_{P_2}(d)=c_{P_3}(d)=0\) for all \(d\); \(c_{H_4}(d)=12a_{f_{11/2}}(d^2)=12b(d)\); \(c_{H_4}^{\rm
prim}(d)=\sum_{k\mid d}\mu(k)k^4c_{H_4}(d/k)\), zero at every even \(d\). Exact coefficients through
\(d\le10^4\) use the weight-10 Shimura lift \(g\) (unique normalized level-2 weight-10 newform) via
   \[
A_g(n)=\sum_{\substack{e\mid n\\ e\ \mathrm{odd}}}\chi_{-4}(e)e^4a_f((n/e)^2), \qquad
b(d)=\sum_{\substack{e\mid d\\ e\ \mathrm{odd}}}\mu(e)\chi_{-4}(e)e^4A_g(d/e).
   \]
5. **Exact Dirichlet series and local factors.** With \(L(g,s)=\sum_{n\ge1}A_g(n)n^{-s}\),
   \[
C_{H_4}(s):=\sum_{d\ge1}\frac{c_{H_4}(d)}{d^s} =\frac{12\,L(g,s)}{L(s-4,\chi_{-4})}, \qquad C_{H_4}^{\rm
prim}(s) =\frac{12\,L(g,s)}{\zeta(s-4)L(s-4,\chi_{-4})}.
   \]
Odd \(p\): nonprimitive local factor \((1-\chi_{-4}(p)p^{4-s})/(1-A_g(p)p^{-s}+p^{9-2s})\); primitive
multiplies by \((1-p^{4-s})\). At \(p=2\): nonprimitive \(1/(1-2^{4-s})\), primitive \(1\). Verified at
\(p=2,3,5,7,11,13\) to prime powers; partial sums at \(s=9\) to \(d\le10^4\) match to \(4.6\times10^{-17}\)
(nonprimitive) and \(3.0\times10^{-17}\) (primitive).
6. **Shimura lift weight is \(2k+2\), not 2, for \(k>0\).**
\(k+3/2=(k+1)+1/2\) lifts to weight \(2(k+1)=2k+2\): \(k=2\mapsto6\), \(k=3\mapsto8\), \(k=4\mapsto10\).
PARI `mfshimura` confirms the unique weight-\(9/2\) cusp lifts to weight 8 level 2, and \(f_{11/2}\) lifts
to the weight-10 level-2 newform \(g\). Only \(k=0\) gives weight 2, where \(\theta_3^3\) is Eisenstein with
weight-2 **Eisenstein** lift (round 25).
7. **No BSD/elliptic link survives.** Weight-2 newforms of levels \(11,14,15,32\) have
coefficients bounded by \(2\sqrt p\), while \(c_{H_4}(p)\asymp p^{9/2}\) (e.g.
\(c_{H_4}(997)=-523456928740356\), ratio to \(2\sqrt{997}\) is \(8.3\times10^{12}\)); no scaling matches a
weight-2 newform. Waldspurger for \(f_{11/2}\) concerns quadratic twists of the weight-10 form \(g\) at
center \(s=5\) (normalized \(1/2\)), not elliptic central values; \(n=d^2\) are nonfundamental arguments
collapsing to the Shimura convolution quotient. The blueprint/paper claim of a weight-2/elliptic-twist link
is **false** and is corrected in §6.

## 1. Harmonic theta theory and proof outline
Let \(P\) be homogeneous of degree \(k\), harmonic (\(\Delta P=0\)), on \(\mathbb Z^3\), and
\(\theta_P(\tau)=\sum_{v\in\mathbb Z^3}P(v)e^{2\pi i\tau|v|^2}\). Then \(\theta_P(\tau+1)=\theta_P(\tau)\).
Put \(F(z)=\sum_vP(v)e^{\pi iz|v|^2}\), so \(\theta_P(\tau)=F(2\tau)\). The Fourier transform of
\(P(x)e^{-\pi t|x|^2}\) is \(i^{-k}t^{-3/2-k}P(\xi)e^{-\pi|\xi|^2/t}\) (spherical harmonic is a Fourier
eigenfunction). Poisson summation gives
\[
F(-1/z)=i^k(-iz)^{3/2+k}F(z), \qquad \theta_P\!\left(-\frac{1}{4\tau}\right)
=i^k(-2i)^{k+3/2}\tau^{k+3/2}\theta_P(\tau).
\]
Together with \(T\)-invariance this is weight-\(k+3/2\) on \(\Gamma_0(4)\) with the standard theta
multiplier (trivial character for even \(k\), matching PARI). For \(k>0\), \(P(0)=0\) gives zero constant
term at \(\infty\); Fricke symmetry gives it at \(0\), and the Poisson constant-term check at the remaining
cusp gives cuspidality (equivalently, the computed \(q\)-series lies in the cusp space, checked below for
\(k=4\)). For \(k=0\), \(\theta_{Z^3}=\theta_3^3\) is weight-3/2 Eisenstein (round 25).

**Why \(k=2,3\) vanish on \(\mathbb Z^3\).** For \(S_n=\{v:|v|^2=n\}\),
\(O_h\)-invariance gives \(\sum_{v\in S_n}P(v)=\sum_{v\in S_n}\frac1{48}\sum_{g\in O_h}P(gv)\). The average
\(\bar P\) is \(O_h\)-invariant and harmonic of degree \(k\). Invariant polynomials are generated by
\(a^2,b^2,c^2\). In degree 2 the only invariant quadratic is \(a^2+b^2+c^2\) with Laplacian \(6\ne0\), so
\(\bar P=0\); in degree 3 every monomial in \(a^2,b^2,c^2\) has even degree, so \(\bar P=0\); in degree 4
the harmonic \(O_h\)-invariant space is 1-dimensional, spanned by \(H_4\). A partial sector such as "\(c\)
odd" is not \(O_h\)-invariant and breaks cancellation (\(c\)-odd sums of \(a^2-c^2\) for \(d=3,5,7\) are
\(6,-58,78\ne0\)); such partial sums are not lattice theta coefficients.

## 2. Modular dimensions and the exact degree-4 cusp form
PARI `mfdim([4,weight,1],flag)` yields §0.2. For \(k=2\) (weight \(7/2\)), \(S_{7/2}(\Gamma_0(4))=0\): the
full 2-dimensional space is Eisenstein, so harmonic degree-2 weighting cannot produce a cusp form, and on
\(\mathbb Z^3\) it is zero. For \(k=3\) (weight \(9/2\)), \(S_{9/2}\) is 1-dimensional with normalized basis
\(q-6q^2+12q^3-8q^4+12q^6-48q^7+\cdots\), but no nonzero harmonic degree-3 theta series exists on \(\mathbb
Z^3\).

For \(k=4\) (weight \(11/2\)), \(S_{11/2}(\Gamma_0(4))\) is 1-dimensional, spanned by
\[
f_{11/2}=q-2q^2-8q^3+16q^4+20q^5-36q^6-32q^8-75q^9+220q^{10} +104q^{11}-128q^{12}-44q^{13}-392q^{14}+256q^{16}+\cdots.
\]
Direct lattice enumeration for \(|v|^2\le400\) gives \(\theta_{H_4}(n)=12a_{f_{11/2}}(n)\) for all
\(n\le400\) (max difference 0), with
\[
\theta_{H_4}=12q-24q^2-96q^3+192q^4+240q^5-432q^6-384q^8-900q^9+2640q^{10}+\cdots.
\]
Thus \(\theta_{H_4}=12f_{11/2}\) exactly: both lie in the 1-dimensional space, the \(q\)-coefficient at
\(q\) is nonzero, and agreement to \(n\le400\) is far beyond the Sturm range. Every other degree-4 harmonic
\(P\) gives \(c(P;n)=\lambda(P)c(H_4;n)\), where \(\lambda(P)\) is the projection onto the \(O_h\)-invariant
line.

## 3. Direct enumeration, primitive shells, exact coefficients
Ordered-signed enumeration of \(a^2+b^2+c^2=d^2\) for \(d\le120\) confirms: full and primitive shell sums of
\(P_2=a^2-b^2\) and \(P_3=abc\) are 0 for every \(d\); primitive counts equal \(6g(d)\) for odd \(d\le120\)
and 0 for even \(d\), matching round 24; and \(c_{H_4},c_{H_4}^{\rm prim}\) match \(12b,12b_{\rm prim}\)
with zero discrepancy, where \(b_{\rm prim}(d)=\sum_{k\mid d}\mu(k)k^4b(d/k)\). Sample:
\[
\begin{array}{c|rrrrrrrr}
d&1&2&3&5&7&9&15&25\\ \hline c_{H_4}(d)&12&192&-900&2940&17388&-95796&-220500&-20879700\\ c_{H_4}^{\rm prim}(d)&12&0&-1872&-4560&-11424&-22896&711360&-22717200
\end{array}
\]
For exact coefficients through \(d\le10^4\), use the unique weight-10 level-2 newform
\[
g=q+16q^2-156q^3+256q^4+870q^5-2496q^6-952q^7+4096q^8+\cdots.
\]
PARI `mfshimura` at \(D=1\) matches \(g\) to \(q^{40}\); the \(D\)-lifts are multiples of \(g\) by
\(a_f(D)\): for \(D=1,2,3,5,6,7,10\) the lift \(q\)-coefficients are \(1,-2,-8,20,-36,0,220\), exactly
\(a_{f_{11/2}}(D)\). This verifies the Shimura convolution displayed in §0.4, and its inverse produces
\(b(d)=a_f(d^2)\), checked against explicit PARI half-integral coefficients at \(n=d^2\) for \(d\le100\).
Primitivity gives \(c_{H_4}^{\rm prim}(d)=0\) for every even \(d\), checked through \(d\le10^4\) (consistent
with the parity obstruction for primitive quadruples).

## 4. Dirichlet series, primitive sieve, local factors
With \(f_{\rm odd}(e)=\chi_{-4}(e)e^4\) on odd \(e\) and \(f_{\rm odd}(2)=0\), \(A_g=f_{\rm odd}*b\), so
\[
\sum_{d\ge1}\frac{b(d)}{d^s} =\frac{L(g,s)}{L(s-4,\chi_{-4})}, \qquad
C_{H_4}(s)=12\,\frac{L(g,s)}{L(s-4,\chi_{-4})}.
\]
The series converges for \(\operatorname{Re}s>11/2\): the Shimura convolution gives \(b(d)\asymp d^{9/2}\)
(improving the crude half-integral bound at square arguments). Height primitivity is linear scaling
\(v\mapsto kv\) with \(H_4(kv)=k^4H_4(v)\), so \(c_{H_4}(d)=\sum_{k\mid d}k^4c_{H_4}^{\rm prim}(d/k)\) and
\(C_{H_4}^{\rm prim}(s)=C_{H_4}(s)/\zeta(s-4)\).

Local factors: at \(p=2\), \(L(g,s)\) has Steinberg factor \(1/(1-16\cdot2^{-s})=(1-2^{4-s})^{-1}\),
\(L(s-4,\chi_{-4})\) has factor 1, and dividing by \(\zeta(s-4)\) makes the primitive local factor 1. At odd
\(p\), the nonprimitive factor is \((1-\chi_{-4}(p)p^{4-s})/(1-A_g(p)p^{-s}+p^{9-2s})\), and primitive
multiplies by \(1-p^{4-s}\). These match the actual \(b(p^e),b_{\rm prim}(p^e)\) for all prime powers
\(p^e\le10^4\) at \(p=2,3,5,7,11,13\). At \(s=9\), partial sums over \(d\le10^4\) differ from
\(12L(g,9)/\beta(5)\) by \(4.64\times10^{-17}\) and from the primitive target by \(3.01\times10^{-17}\)
(tail \(O(D^{-7/2})\)). The quotient is meromorphic, not a cusp/elliptic \(L\)-function; its continuation
has poles at shifted zeros \(s=4+\rho\) of \(L(s-4,\chi_{-4})\) (and of \(\zeta(s-4)\) for the primitive
series), i.e. on \(\operatorname{Re}s=9/2\) under GRH/RH, with possible cancellations at trivial zeros.

## 5. Shimura/Waldspurger and the BSD audit
**Shimura weights and lifts.** A half-integral weight
\(\lambda=k+3/2=(k+1)+1/2\) lifts to weight \(2(k+1)=2k+2\): \(k=2\to6\), \(k=3\to8\), \(k=4\to10\),
\(k=0\to2\). PARI confirms the abstract weight-\(9/2\) cusp form lifts to weight 8 level 2
(\(q-8q^2+12q^3+64q^4-210q^5-\cdots\)), and \(f_{11/2}\) lifts to weight 10 level 2. There is **no weight-2
cusp form** in the family for \(k>0\). For \(k=0\), \(\theta_3^3\) is Eisenstein (round 25), and its \(t=1\)
lift is weight-2 Eisenstein.

**Weight-2 test.** PARI gives the normalized weight-2 newforms:
\[
\begin{array}{c|c|c}
N&\text{coeffs }(q^1,\ldots,q^5)&L(E,1)\\ \hline 11&1,-2,-1,2,1&0.253841860855911\\
14&1,-1,-2,1,0&0.330223659344481\\ 15&1,-1,-1,-1,1&0.350150760583151\\ 32&1,0,0,0,-2&0.655514388573030
\end{array}
\]
Their coefficients obey \(|a_p|\le2\sqrt p\lesssim20\) for \(p\le100\), whereas \(c_{H_4}(p)\) grows like
\(p^{9/2}\): \(c_{H_4}(3)=-900\), \(c_{H_4}(11)=-498084\), \(c_{H_4}(997)=-523456928740356\), with
\(|c_{H_4}(p)|/(2\sqrt p)=259.8\) at \(p=3\) and \(8.29\times10^{12}\) at \(p=997\). No proportionality,
scaling, or twist to a weight-2 newform can hold.

**Scaling/center.** \(L(g,s)\) has center \(\operatorname{Re}s=5\) (weight 10;
normalized \(u=s-9/2\) has center \(u=1/2\)). \(L(s-4,\chi_{-4})\) has center \(\operatorname{Re}s=9/2\).
Thus the quotient has no single functional-equation center, and no scaling \(s\mapsto\alpha s\) can turn it
into an elliptic weight-2 \(L\)-function (coefficient growth alone excludes that).

**Waldspurger scope.** For \(f_{11/2}\), Waldspurger/Shimura relates coefficients at
fundamental discriminants \(a_f(D)\) (the \(D\)-Shimura lifts are \(a_f(D)g\), verified for
\(D=1,2,3,5,6,7,10\)) to central values of quadratic twists of the **weight-10** newform \(g\) at center
\(s=5\) (normalized \(1/2\)), times periods. PARI gives \(L(g,5)=1.14116278578073\) (weight 10, unrelated to
elliptic \(L(E,1)\)). Our quadruple heights sit at square indices \(d^2\), which are nonfundamental, and
their height series is the Shimura convolution quotient above. Therefore **no BSD rank or elliptic central
\(L\)-value statement is supported**; round 25's negative verdict is confirmed.

## 6. Corrections to the blueprint and `latest-paper.tex`
- Replace Frontier 2's claim that harmonic weighting \(P_k\), \(k=2,3,4\), gives
weight-\(k+3/2\) cusp forms whose Shimura/Waldspurger central values are elliptic curve twists and BSD ranks
by: (i) weight is \(k+3/2\) on \(\Gamma_0(4)\), but for \(k=2,3\) every \(\mathbb Z^3\) harmonic theta
series vanishes identically by octahedral symmetry/parity; for \(k=4\) only the 1-dimensional
\(O_h\)-invariant harmonic \(H_4\) survives, giving \(\theta_{H_4}=12f_{11/2}\in S_{11/2}(\Gamma_0(4))\);
(ii) the Shimura lift weight is \(2k+2\), so \(k=4\) gives weight 10, never weight 2 (\(k=2\) weight 6,
\(k=3\) weight 8); (iii) only \(k=0\) gives weight 2, and \(\theta_3^3\) is Eisenstein with weight-2
Eisenstein lift (round 25); (iv) Waldspurger applies to weight-10 quadratic twists, not elliptic curves, and
the square-height quadruple series is \(12L(g,s)/L(s-4,\chi_{-4})\), not a cusp or elliptic \(L\)-function.
- In `latest-paper.tex`, the sentence at the end of the 3D Pythagorean quadruples
subsection claiming primitive quadruples connect to weight-2 modular forms on \(\Gamma_0(4)\) and via
Waldspurger to elliptic-curve twists is false as stated and should be replaced by the degree-4
weight-\(11/2\) cusp identity and weight-10 Shimura/quotient result above. (Round-25 unweighted
Hurwitz/Eisenstein statements are unaffected.)

## 7. Classical vs new, caveats, reproduce
**Classical ingredients:** Poisson summation for harmonic theta series, dimensions of
half-integral weight spaces on \(\Gamma_0(4)\), Shimura correspondence (weight \((k+1)+1/2\to2k+2\)), and
Waldspurger's theorem for quadratic twists. The identity \(\theta_{H_4}=12f_{11/2}\) is a classical-type
one-dimensional harmonic theta identity, not a new general theorem.

**New/verified here:** the octahedral collapse of degrees 2 and 3 on \(\mathbb Z^3\)
shells; the exact packaging \(\theta_{H_4}=12f_{11/2}\); the height Dirichlet series
\(C_{H_4}(s)=12L(g,s)/L(s-4,\chi_{-4})\) with primitive quotient and full local factors; direct and modular
verification to \(d\le10^4\); and the definitive correction of the BSD/elliptic claim. No new \(L\)-function
identity of independent depth, no BSD theorem, and no formal Lean verification are claimed.

**Caveats:** direct ordered-signed vector enumeration covered \(d\le120\), not \(10^4\);
coefficients for \(d\le10^4\) use the Shimura convolution and PARI newform coefficients, with the
convolution independently checked for \(d\le100\) against explicit half-integral coefficients and for
\(d\le120\) against direct quadruples. The modular identity is checked to \(n\le400\) and fixed by the
1-dimensional cusp basis. Local factor checks cover \(p=2,3,5,7,11,13\); numerical Dirichlet checks use
\(s=9\). No GRH/RH assumption is used except when describing possible pole locations.

**Reproduce:**
```bash
cd ~/newmath python3 experiments/pythagorean_zeta_round26_quads_harmonic.py \ > experiments/output_round26_quads_harmonic.txt
```
Runtime ~1.9 s here; `~/lean` was read-only and untouched.
