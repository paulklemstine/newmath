# Round 26 — Frontier 1: \(D=-23\), \(h(-23)=3\), \(\eta(\tau)\eta(23\tau)\), and spectral zeros

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round26_d23.py`.
**Output:** `../experiments/output_round26_d23.txt`. `~/lean` read-only and untouched.
**Related:** `round26/blueprint.md`, `round26/latest-paper.tex`, `round25/forest-d5-audit.md`, `round24/generalized-forms.md`, rounds 4, 9, 17 class-number notes.

## 0. Verdict and corrections

1. **The signed form combination is exact, but depends on "all reps" vs "primitive reps".** For
   \(Q_1=x^2+xy+6y^2\), \(Q_2=2x^2+xy+3y^2\), \(Q_3=2x^2-xy+3y^2\) (discriminant \(-23\)), put
   \(Z_{Q_i}(s)=\sum_{(x,y)\ne(0,0)}Q_i(x,y)^{-s}\) and
   \(Z_{Q_i}^{\rm prim}(s)=\sum_{\gcd(x,y)=1}Q_i(x,y)^{-s}\). Then exactly
   \[
   Z_{Q_1}-\tfrac12(Z_{Q_2}+Z_{Q_3})=2L(s,f_{23})\quad\text{(all reps)},\qquad
   Z_{Q_1}^{\rm prim}-\tfrac12(Z_{Q_2}^{\rm prim}+Z_{Q_3}^{\rm prim})=\frac{2L(s,f_{23})}{\zeta(2s)}\quad\text{(primitive)}.
   \]
   The blueprint's \(2L(s,f_{23})\) is correct for the all-representation series; primitive solution counts require the explicit factor \(1/\zeta(2s)\). Both combinations kill the \(s=1\) pole because \(L(s,f_{23})\) is entire. Each individual class series has residue \(2\pi/\sqrt{23}\) (all reps) or \(12/(\pi\sqrt{23})\) (primitive).
2. **\(L(s,f_{23})\) is the nonabelian \(S_3\) Artin \(L\)-function; no extra local factor at \(2\) or \(23\) for \(D=-23\).** \(f_{23}=\eta(\tau)\eta(23\tau)\) is the weight-one newform of level \(23\), nebentypus \(\chi_{-23}\); its \(L\)-function is \(L(s,\chi)=L(s,\bar\chi)\) for the order-three class character \(\chi\) of \(K=\mathbb Q(\sqrt{-23})\), and equals the Artin \(L\) of \(\operatorname{Ind}_K^{\mathbb Q}\chi\) (irreducible 2-dimensional \(S_3\) representation). Since \(h=3\) is odd, the ramified prime above \(23\) has trivial class, and the primitive identity is \(A_\chi(s)=L(s,\chi)/\zeta(2s)\) with no correction at \(2\) or \(23\). (Even-\(h\) analogues need a local \((1+\chi(\mathfrak p)p^{-s})^{-1}\) correction.)
3. **Eta-product match is exact: 0 mismatches for all \(n\le10^5\).** \(a(n)=(r_{Q_1}(n)-r_{Q_2}(n))/2\) for all \(n\), and \(b(n)=(c_{Q_1}(n)-c_{Q_2}(n))/2\), where \(b(n)=[n^{-s}]L(f_{23})/\zeta(2s)\). First difference is \(n=4\): \(a(4)=0\), \(b(4)=-1\), exactly the \(\zeta(2s)\) factor. This is the classical theta/class-character identity, verified to \(10^5\).
4. **There are no "three generalized Berggren forests".** For primitive \(Q_i(x,y)=c^2\) (\(c>0\)), the number of signed solutions at height \(c\) equals the primitive representation number \(c_{Q_i}(c)\) when \(23\nmid c\), and is \(0\) when \(23\mid c\) (ramified exception: \(c=23\) gives \(0\) square solutions but \(c_{Q_1}(23)=2\)). The true objects are primitive ideals in the three ideal classes, not trees. Reflections from \(T_i=Q_i(x,y)-z^2=\pm1\) give graphs with cycles, multiple roots and multi-parent nodes (\(Q_1\): 82 nodes, 173 edges, components \([78,2,2]\), 10 roots, 40 multi-parent; \(Q_2,Q_3\): 76 nodes, 162 edges, one component, 4 roots, 58 multi-parent, at \(c\le100\); no single height-increasing reflection).
5. **Spectral zeros are computable; the raw cosine sum gives dips, not peaks.** The root number is \(+1\) (Fricke sign \(+x\)), so \(L(1/2)=0.174036326988\ne0\): **no forced central zero**. First ten positive zeros (numerically on \(\operatorname{Re}s=1/2\)):
   \[
   \begin{aligned}
   \gamma_1&=5.1156833288,& \gamma_2&=7.1592622905,& \gamma_3&=8.8813965737,& \gamma_4&=10.2820274009,\\
   \gamma_5&=11.4300363530,& \gamma_6&=12.9344096677,& \gamma_7&=14.6624809546,& \gamma_8&=16.4982325134,\\
   \gamma_9&=17.1012633036,& \gamma_{10}&=18.0806617434.
   \end{aligned}
   \]
   The raw primitive sum \(\sum_{n\le X}(c_1-c_2)n^{-1/2}\cos(t\log n)\) approximates \(F(1/2+it)=2L(f_{23},1/2+it)/\zeta(1+2it)\), hence shows **dips** at zeros. Smoothed \(G=-F'/F\) shows peaks matching all ten zeros within \(0.25\) (offsets \(0.03\)–\(0.12\), \(X=5\cdot10^5\)), plus a false \(t=0\) peak from the denominator zero of \(1/\zeta(2s)\) at \(s=1/2\); denominator-free \(-L'/L\) removes it and still matches \(10/10\).
6. **Poles of \(F=2L(f_{23})/\zeta(2s)\):** no pole at \(s=1\); poles at \(s=\rho_\zeta/2\) for nontrivial zeta zeros (\(\operatorname{Re}s=1/4\) under RH); negative-integer trivial poles cancel against trivial zeros of \(L(f_{23})\); \(s=1/2\) is a simple zero from the denominator pole \(\zeta(2s)\) at \(2s=1\). No \(s=1\) residue subtraction is needed.

## 1. Exact class-group character / ideal-element identities

In \(K=\mathbb Q(\sqrt{-23})\), \(\mathcal O_K=\mathbb Z[\eta]\), \(\eta=(1+\sqrt{-23})/2\), \(\eta^2-\eta+6=0\), \(N(a+b\eta)=a^2+ab+6b^2=Q_1(a,b)\). Reduced primitive forms of discriminant \(-23\) are
\[
Q_1=[1,1,6],\qquad Q_2=[2,1,3],\qquad Q_3=[2,-1,3],
\]
so \(h(-23)=3\), \(\mathrm{Cl}=C_3=\langle g\rangle\), \([Q_1]=0,[Q_2]=g,[Q_3]=g^2\). Complex conjugation \(I\mapsto\bar I\) preserves norms and maps class \(g\) to \(g^2\), hence \(\zeta_g(s)=\zeta_{g^2}(s)\) as Dirichlet series; equivalently \(Q_2(x,y)=Q_3(x,-y)\). With \(w_K=2\) (units \(\pm1\)), every ideal has 2 generators of the same norm, so the all-representation element series are
\[
Z_{Q_1}=2\zeta_0,\qquad Z_{Q_2}=Z_{Q_3}=2\zeta_g.
\]
Let \(\chi(g)=\omega=e^{2\pi i/3}\). Then
\[
L(s,1)=\zeta_K=\zeta_0+2\zeta_g,\qquad L(s,\chi)=L(s,\bar\chi)=\zeta_0-\zeta_g\quad(\text{real-valued}),
\]
and Fourier inversion gives \(\zeta_0=\frac13(\zeta_K+2L(s,\chi))\), \(\zeta_g=\frac13(\zeta_K-L(s,\chi))\). Therefore
\[
\boxed{\ Z_{Q_1}-\tfrac12(Z_{Q_2}+Z_{Q_3})=2(\zeta_0-\zeta_g)=2L(s,\chi)=L(s,\chi)+L(s,\bar\chi)\ },
\]
\[
\boxed{\ Z_{Q_1}+Z_{Q_2}+Z_{Q_3}=2(\zeta_0+2\zeta_g)=2\zeta_K=2\zeta(s)L(s,\chi_{-23})\ }.
\]
The sum has a simple pole at \(s=1\) with residue \(6\pi/\sqrt{23}=3.9304041082\); the signed combination is entire. This explains Round 24's "\(h=3\) principal-class enigma": the untwisted symmetric sum sees only \(\zeta_K\), while the class-character twist isolates the nonabelian \(L\)-function.

### 1.1 Primitive series, local factors, units, residues

For primitive ideals \(P_k(s)=\sum_{\mathfrak a\ {\rm prim},[\mathfrak a]=k}N\mathfrak a^{-s}\), we have \(Z_{Q_i}^{\rm prim}=2P_{\mathrm{class}(i)}\) and \(P_g=P_{g^2}\). For this field
\[
A_1(s)=\frac{\zeta_K(s)}{\zeta(2s)},\qquad A_\chi(s)=A_{\bar\chi}(s)=\frac{L(s,\chi)}{\zeta(2s)},
\]
with **no extra local factor**:
- split \(p\): multiplying \([(1-\chi(\mathfrak p)p^{-s})(1-\chi(\bar{\mathfrak p})p^{-s})]^{-1}\) by \(1-p^{-2s}\) gives \(1+\sum_{a\ge1}(\chi(\mathfrak p)^a+\chi(\bar{\mathfrak p})^a)p^{-as}\). Principal split: \((1+p^{-s})/(1-p^{-s})\); nonprincipal split: \((1-p^{-2s})/(1+p^{-s}+p^{-2s})=1-p^{-s}-p^{-2s}+2p^{-3s}-\cdots\).
- inert \(p\): \(L\) local \((1-p^{-2s})^{-1}\), divided by \(\zeta(2s)\) gives \(1\), matching exclusion of \(p\).
- ramified \(p=23\): \(23=\mathfrak p^2\) and \([\mathfrak p]^2=0\) in \(C_3\) forces \([\mathfrak p]=0\), \(\chi(\mathfrak p)=1\); quotient \((1-23^{-2s})/(1-23^{-s})=1+23^{-s}\), matching primitive ideals \(1,\mathfrak p\) but not \(23=\mathfrak p^2\). In general even \(h\), ramified classes of order 2 require keeping \(1+\chi(\mathfrak p)p^{-s}\); here \(h=3\) removes it.

| prime type | \(L(s,\chi)\) local | \(F(s)=2L/\zeta(2s)\) local |
|---|---|---|
| principal split | \((1-p^{-s})^{-2}\) | \((1+p^{-s})/(1-p^{-s})\) |
| nonprincipal split | \((1+p^{-s}+p^{-2s})^{-1}\) | \((1-p^{-2s})/(1+p^{-s}+p^{-2s})\) |
| inert | \((1-p^{-2s})^{-1}\) | \(1\) |
| ramified \(23\) | \((1-23^{-s})^{-1}\) | \(1+23^{-s}\) |

Thus
\[
Z_{Q_1}^{\rm prim}=\frac23(A_1+2A_\chi),\quad Z_{Q_2}^{\rm prim}=Z_{Q_3}^{\rm prim}=\frac23(A_1-A_\chi),\quad
Z_{Q_1}^{\rm prim}-\tfrac12(Z_{Q_2}^{\rm prim}+Z_{Q_3}^{\rm prim})=2A_\chi=\frac{2L(s,f_{23})}{\zeta(2s)}.
\]
Also \(Z_{Q_1}^{\rm prim}=P_K(s)=\frac23(\zeta_K+2L(s,\chi))/\zeta(2s)\), recovering Round 4 for \(D=-23\). The relation \(Z_{Q_i}=\zeta(2s)Z_{Q_i}^{\rm prim}\) (via \((x,y)=d\cdot\)primitive) explains \(a(4)=0\) vs \(b(4)=-1\). There is no cohomological/archimedean correction: \(\mathcal O_K\) is imaginary quadratic, units \(\{\pm1\}\), class characters unramified of conductor 1 and trivial infinity type.

Residues at \(s=1\): \(\operatorname{Res}\zeta_K=2\pi h/(w\sqrt{23})=3\pi/\sqrt{23}=1.9652020541\); \(\operatorname{Res}\zeta_0=\operatorname{Res}\zeta_g=\pi/\sqrt{23}=0.6550673514\); \(\operatorname{Res}Z_{Q_i}=2\pi/\sqrt{23}=1.3101347027\); signed combination residue \(0\). Primitive common residue \(12/(\pi\sqrt{23})=0.7964663929\), also cancels. The class character \(\chi\) is real on \(L\)-functions because \(\zeta_g=\zeta_{g^2}\), though \(\chi\) has values in \(\mu_3\); \(L(s,\chi)\) is not a product of Dirichlet \(L\)-functions, and equals the \(S_3\) Artin \(L\) of the irreducible 2-dimensional \(\operatorname{Ind}_K^{\mathbb Q}\chi\) (determinant \(\chi_{-23}\)). The theta series \(\theta_\chi=\sum\chi(\mathfrak a)q^{N\mathfrak a}=\frac12(Z_{Q_1}-Z_{Q_2})\) coefficients is \(f_{23}=\eta(\tau)\eta(23\tau)\), weight 1, level 23, nebentypus \(\chi_{-23}\).

### 1.2 Coefficient checks to \(N=100000\)

Enumerating \(Q_i\) representations by \(4AQ=(2Ax+By)^2+|D|y^2\) for \(n\le10^5\) gave **0 mismatches** for
\(r_{Q_2}=r_{Q_3}\), \(2a=r_{Q_1}-r_{Q_2}\), \(3r_{Q_1}=2(\zeta_K+2a)\), \(3r_{Q_2}=2(\zeta_K-a)\), and \(r_{Q_1}+r_{Q_2}+r_{Q_3}=2\zeta_K\), where \(\zeta_K(n)=\sum_{d\mid n}\chi_{-23}(d)\). Primitive counts \(c_i(n)=\sum_{d^2\mid n}\mu(d)r_i(n/d^2)\) gave **0 mismatches** for \(c_2=c_3\) and \(c_1-c_2=2b\). Also \(b\) is multiplicative on coprime pairs \(<300\) (0 violations), \(b(2^k)=(-1,-1,2,-1,-1)\), \(b(23)=1,b(23^2)=0\), \(b(59)=2\), matching the local factors above.

## 2. Eta-product verification

\[
f_{23}(\tau)=\eta(\tau)\eta(23\tau)=q\prod_{m\ge1}(1-q^m)(1-q^{23m})=q\,\phi(q)\phi(q^{23}),\quad
\phi(q)=\sum_{k\in\mathbb Z}(-1)^k q^{k(3k-1)/2}.
\]
Using the exact pentagonal expansion and sparse convolution to \(n\le10^5\):
\[
a(n)=\frac{r_{Q_1}(n)-r_{Q_2}(n)}2,\qquad b(n)=\frac{c_{Q_1}(n)-c_{Q_2}(n)}2
\]
held for **all \(n=1,\dots,100000\)** (zero mismatches; exact integer equality, not floating precision). First coefficients:
\(a[1..20]=(1,-1,-1,0,0,1,0,1,0,0,0,0,-1,0,0,-1,0,0,0,0)\);
\(b[1..15]=(1,-1,-1,-1,0,1,0,2,-1,0,0,1,-1,0,0)\).
The "100% precision" claim is valid in this exact sense; the only subtlety is normalization: \(a\) matches all representations without \(\zeta(2s)\), while primitive counts give \(b\) with the \(1/\zeta(2s)\) factor. There is no offset: the shift is exactly \(q^1\), \(a(1)=1\).

## 3. "Forests": square representations \(Q_i(x,y)=c^2\)

A "generalized Berggren forest" would need a finite-root tree of primitive solutions of \(Q_i(x,y)=c^2\) under height-increasing integral automorphisms of \(T_i(x,y,z)=Q_i(x,y)-z^2\). The actual theorem is
\[
\boxed{\ \#\{(x,y)\in\mathbb Z^2:\gcd(x,y)=1,\ Q_i(x,y)=c^2\}
=\begin{cases}c_{Q_i}(c),&23\nmid c,\\0,&23\mid c,\end{cases}\ }
\]
where \(c_{Q_i}(c)\) is the primitive representation number of \(c\) by \(Q_i\). The ramified exception is genuine: \(c_{Q_1}(23)=2\) (e.g. \(Q_1(1,-2)=23\)) but no primitive square solution at \(c=23\), because \(23\mid c\) forces divisibility by \(\mathfrak p^2=(23)\); \(Q_2,Q_3\) have \(c_{Q_2}(46)=c_{Q_2}(69)=c_{Q_2}(92)=2\) but 0 square solutions there. For \(23\nmid c\), equality held through \(c\le120\) with zero mismatches. Enumeration to \(c\le100\): \(Q_1\) has 82 signed solutions (min \(c=1\), \((\pm1,0,1)\)); \(Q_2,Q_3\) each have 76 (min \(c=2\), two points each).

The integral automorphism group of \(T_i\) is infinite, but small mixing reflections already destroy any forest picture. Using all integral reflections from \(T_i=\pm1\) vectors with coordinates \(\le12\) (29 matrices for \(Q_1\), 24 each for \(Q_2,Q_3\)), orienting edges by height:

| form | signed solutions \(c\le100\) | reflection matrices | nodes | edges | components | height-roots | multi-parent (max) |
|---|---:|---:|---:|---:|---|---:|---:|
| \(Q_1\) | 82 | 29 | 82 | 173 | \([78,2,2]\) | 10 | 40 (3) |
| \(Q_2\) | 76 | 24 | 76 | 162 | \([76]\) | 4 | 58 (4) |
| \(Q_3\) | 76 | 24 | 76 | 162 | \([76]\) | 4 | 58 (4) |

Edges exceed nodes\(-1\) (cycles), roots and multi-parent nodes abound, and no single tested reflection increases height for every observed solution. The true objects are primitive ideals in the three ideal classes; "three" is the class number / three reduced forms / one nonabelian character pair, not three trees. This parallels the Round-25 \(D=5\) result.

**Clarify \(a^2+23b^2=c^2\).** The original equation uses the nonmaximal order \(\mathbb Z[\sqrt{-23}]\) (discriminant \(-92\), also class group \(C_3\)). Its odd-height solutions correspond to split-only ideals in \(G[2]=\{1\}\), hence only the principal square parametrization (Round 24). The forms \(Q_1,Q_2,Q_3\) belong to the maximal order \(\mathcal O_K\); they give the theta/\(L\)-identity but not a literal three-forest decomposition of \(a^2+23b^2=c^2\). The even-height sector is separate (conductor-2, Round 24). Replace "three generalized Berggren forests" by the class-character formula of §1.

## 4. Spectral zeros, explicit formula, detectors

For \(f=f_{23}\), \(N=23\),
\[
\Lambda(s)=\frac{N^{s/2}}{(2\pi)^s}\Gamma(s)L(s,f)=\int_0^\infty h(x)x^{s-1}dx,\qquad h(x)=f(i x/\sqrt{23}).
\]
From eta transformation one gets \(h(1/x)=x\,h(x)\) (Fricke sign \(+1\)), so splitting at \(x=1\) gives
\[
\Lambda(s)=\int_1^\infty h(x)(x^{s-1}+x^{-s})dx=\Lambda(1-s).
\]
Thus root number \(+1\), and \(L(1/2)=0.174036326987934\ne0\): **no central zero**. Numerically, using
\[
\Lambda(s)=\sum_{n\ge1}a(n)\bigl[\lambda_n^{-s}\Gamma(s,\lambda_n)+\lambda_n^{s-1}\Gamma(1-s,\lambda_n)\bigr],\quad \lambda_n=\frac{2\pi n}{\sqrt{23}},
\]
with mpmath at 30 digits (60 eta coefficients, truncation \(<10^{-30}\)): \(L(2)=0.674799694648\) agrees with the Dirichlet sum to \(2\times10^{-9}\) (tail of \(n\le10^5\)), and \(|\Lambda(s)-\Lambda(1-s)|=0\) at \(s=0.7+2i\). Scanning and refining \(\operatorname{Re}\Lambda(1/2+it)\) gave the ten zeros in §0; no off-line zero was searched, so this is numerical evidence on the critical line, not a proof of GRH for this \(S_3\) Artin \(L\)-function.

**Poles/zeros of \(F=2L(f_{23})/\zeta(2s)\).** No \(s=1\) pole: \(L\) is entire and \(\zeta(2)\ne0\). Poles at \(s=\rho_\zeta/2\) for nontrivial zeros \(\rho_\zeta\) of \(\zeta\) (poles of \(1/\zeta(2s)\), \(\operatorname{Re}=1/4\) under RH). Trivial zeros \(2s=-2m\) give \(s=-m\); the simple pole of \(1/\zeta(2s)\) is cancelled by the simple trivial zero of \(L(s,f_{23})\) at \(s=-m\) from \(1/\Gamma(s)\), so these are removable (at \(s=0\), \(L\) has a simple zero and \(\zeta(0)\ne0\), so \(F\) has a simple zero). At \(s=1/2\), \(\zeta(2s)\) has a simple pole, so \(1/\zeta(2s)\) has a simple zero; with \(L(1/2)\ne0\), \(F\) has a simple zero at \(1/2\) (a denominator zero, not an \(L\)-zero). Other zeros of \(F\) are zeros of \(L(f_{23})\).

For the Mellin-Perron partial sum \(A(s_0;X)=\sum_{n\le X}c(n)n^{-s_0}\) of \(F=\sum c(n)n^{-s}\),
\[
A(s_0;X)=F(s_0)+\sum_{\rho_\zeta}\frac{X^{\rho_\zeta/2-s_0}}{\rho_\zeta/2-s_0}+\text{remainder},
\]
so at \(s_0=1/2+it\) the only pole terms are \(O(X^{-1/4}/(1+|t|))\) under RH: **no \(s=1\) main term to subtract** for the signed combination. (For each individual class series one would subtract \((\pi/\sqrt{23})X^{1-s_0}/(1-s_0)\) before combining; those cancel.) For \(G=-F'/F=-L'/L+2\zeta'(2s)/\zeta(2s)\), poles occur at zeros of \(L\) (residue \(-1\), \(\operatorname{Re}=1/2\)), at \(s=1/2\) (residue \(-1\), denominator zero), and at \(\rho_\zeta/2\) (residue \(+1\), \(\operatorname{Re}=1/4\)).

**Detector 1 (raw primitive cosine).** \(X=10^5\), \(c(n)=c_1-c_2\), \(S(t;X)=\sum_{n\le X}c(n)n^{-1/2}\cos(t\log n)\approx\operatorname{Re}F(1/2+it)\). At true zeros values are small, off-zero large: \(S(\gamma_1)=0.053,S(\gamma_2)=0.005,S(\gamma_3)=-0.055,S(\gamma_4)=-0.127,S(\gamma_5)=-0.074\), while at \(\gamma_j\pm1\) values are typically \(1\)–\(8\); also \(S(0;X)=-0.056\) due to the denominator zero at \(1/2\). Thus raw cosine sums detect zeros as **dips**, with truncation error \(O(X^{-1/4})\), not as peaks.

**Detector 2 (smoothed log-derivative).** For \(G=-F'/F\), the Euler product of \(F\) gives coefficients: \(0\) at inert primes; \((-1)^{k+1}\log p\) at \(23^k\); \(2\log p\) for odd \(k\) at principal split primes; \((-1-2[2\mid k]+3[3\mid k])\log p\) at nonprincipal split primes. With exponential smoothing \(e^{-n/X}\), \(X=5\cdot10^5\), the complex Mellin transform shows local maxima matching all ten zeros within \(0.25\):

| \(\gamma_j\) | detector peak | offset | \(|G|\) at peak |
|---:|---:|---:|---:|
| 5.11568 | 5.080 | \(-0.036\) | 11.66 |
| 7.15926 | 7.100 | \(-0.059\) | 7.84 |
| 8.88140 | 8.840 | \(-0.041\) | 11.50 |
| 10.28203 | 10.400 | \(+0.118\) | 10.37 |
| 11.43004 | 11.400 | \(-0.030\) | 11.31 |
| 12.93441 | 12.880 | \(-0.054\) | 10.37 |
| 14.66248 | 14.720 | \(+0.058\) | 10.90 |
| 16.49823 | 16.380 | \(-0.118\) | 10.55 |
| 17.10126 | 17.060 | \(-0.041\) | 12.22 |
| 18.08066 | 18.140 | \(+0.059\) | 11.46 |

But the strongest maximum is at \(t=0\) (\(|G|\approx12.8\)), the pole of \(G\) at \(s=1/2\) from the denominator zero of \(1/\zeta(2s)\), not an \(L\)-zero; lower spurious local maxima occur at \(t\approx0.76,8.10,13.80,15.70\) with \(|G|\approx3.2\)–\(3.6\).

**Detector 3 (denominator-free \(-L'/L\)).** Subtracting the known \(2\zeta'(2s)/\zeta(2s)\) term (the required denominator/pole subtraction) removes the \(t=0\) false peak; the same smoothing still matches \(10/10\) zeros within \(0.25\), with \(|(-L'/L)(t=0)|\) dropping to a small background value. This is a finite-\(X\) truncated explicit-formula/log-derivative experiment, not a proof of zeros; peak widths are \(\sim0.03\)–\(0.15\), adjacent zeros can blend, and smoothing shifts peaks by a few hundredths.

## 5. Significance / novelty (honest)

- **Not new as a theorem:** \(\eta(\tau)\eta(23\tau)=\theta_\chi=(\theta_{Q_1}-\theta_{Q_2})/2\) and \(L(s,\chi)=L(s,f_{23})\) are classical theta/class-character theory (Hecke; Deligne–Serre / automorphic induction for imaginary quadratic fields). Round 17 recorded the weight-one/theta dictionary; Round 4 recorded the primitive \(P_K\) formula for \(h=3\).
- **Useful corrections/new packaging:** exact separation of all-representation \(2L(f_{23})\) and primitive \(2L(f_{23})/\zeta(2s)\); exact local-factor check for \(D=-23\) with the real ramified exception \(23\mid c\) in square counts; complete \(10^5\) exact coefficient verification of both identities; the sharp negative structural theorem that no three forests exist (counts = primitive representation numbers, graphs with cycles/multi-parents), paralleling Round 25 \(D=5\); corrected root number \(+1\) (no forced central zero), first ten zeros of \(L(f_{23})\), and diagnosis that raw cosine sums give dips while log-derivative gives peaks with a \(t=0\) denominator artifact.
- **Not a breakthrough:** no new zero method (incomplete-gamma integral and log-derivative peak detection are standard), no GRH proof, and the detector is finite-\(X\)/smoothing-dependent. The work is a rigorous audit/correction of the Frontier-1 blueprint plus a reproducible exact experiment.

## 6. Corrected blueprint statement

> For \(K=\mathbb Q(\sqrt{-23})\) (\(h=3\), \(\mathrm{Cl}=C_3\)), \(Q_1=[1,1,6]\), \(Q_2=[2,1,3]\), \(Q_3=[2,-1,3]\), let \(Z_{Q_i}(s)=\sum_{(x,y)\ne(0,0)}Q_i(x,y)^{-s}\) and \(Z_{Q_i}^{\rm prim}\) its primitive part. Then
> \[
> Z_{Q_1}-\tfrac12(Z_{Q_2}+Z_{Q_3})=2L(s,f_{23}),\qquad
> Z_{Q_1}^{\rm prim}-\tfrac12(Z_{Q_2}^{\rm prim}+Z_{Q_3}^{\rm prim})=\frac{2L(s,f_{23})}{\zeta(2s)},
> \]
> where \(f_{23}=\eta(\tau)\eta(23\tau)\) is the weight-one level-23 newform with nebentypus \(\chi_{-23}\), and \(L(s,f_{23})=L(s,\chi)=L(s,\bar\chi)\) is the nonabelian \(S_3\) Artin \(L\)-function of \(\operatorname{Ind}_K^{\mathbb Q}\chi\). Also \(Z_{Q_1}+Z_{Q_2}+Z_{Q_3}=2\zeta_K\). Each class series has residue \(2\pi/\sqrt{23}\) at \(s=1\) (all reps) or \(12/(\pi\sqrt{23})\) (primitive); the signed combination is entire. There are **no** three finite-root Berggren forests: primitive square solutions \(Q_i(x,y)=c^2\) correspond to primitive ideals in the three classes, count \(c_{Q_i}(c)\) for \(23\nmid c\) and \(0\) for \(23\mid c\), and automorphism graphs have cycles, multiple roots and multi-parent nodes. The completed \(L\)-function has root number \(+1\), \(L(1/2)\ne0\), first positive zeros \(5.11568,7.15926,8.88140,10.28203,11.43004,12.93441,14.66248,16.49823,17.10126,18.08066\). Poles of \(2L/\zeta(2s)\) are at half-scaled zeta zeros \(s=\rho_\zeta/2\) (Re \(1/4\) under RH); \(s=1/2\) is a denominator zero, negative-integer trivial poles cancel, and there is no \(s=1\) pole. Raw cosine sums show dips at zeros; smoothed \(-F'/F\) shows peaks but a false peak at \(t=0\), removed by \(-L'/L\).

## 7. Limitations

Class-group/local-factor derivations are exact; coefficient checks are exact finite integer checks through \(N=10^5\) (all-rep and primitive) and square counts through \(c\le100\) (per-height through \(c\le120\)). The automorphism-graph conclusion uses the reflection subgroup generated by \(T_i=\pm1\) vectors with coordinates \(\le12\), not the full integral orthogonal group; it shows the natural small-generator graph is not a forest, not nonexistence for arbitrary generating sets. Zero computations use mpmath with the incomplete-gamma integral formula (no PARI/cypari2 in this environment), 60 eta coefficients, and a critical-line scan; zeros are numeric, critical-line location is checked numerically, and the detector is a finite-\(X\) truncated/smoothed explicit-formula experiment. No Lean files were modified.
