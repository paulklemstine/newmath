# Generalized Berggren-like forms for \(a^2+D b^2=c^2\) — Round 24

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round24_forms.py`.
**Output:** `../experiments/output_round24_forms.txt`. `~/lean` read-only.

## 0. Summary / verdict

1. **Euclid parametrization covers only one ideal-class sector.** For \(D\equiv1,2\pmod4\), \(\mathcal O=\mathbb Z[\sqrt{-D}]\) is maximal, and
  primitive solutions of \(a^2+Db^2=c^2\) correspond to primitive *split-only* ideals \(\mathfrak a\) with \([\mathfrak a]^2=1\); the
  square parametrization \((m+n\sqrt{-D})^2\) gives only principal \(\mathfrak a\). For \(D\equiv3\pmod4\), \(\mathcal O\) has conductor \(2\) in
  \(\mathcal O_K\) and an extra **even-height sector** appears, controlled by neither \(h(-4D)\) nor \(h(-D)\) alone.
2. **"Components = class number" is false literally.** The classes supplying solutions are \(G[2]\)
  (\(G=\mathrm{Pic}(\mathcal O)\)), not \(G\); the untwisted series sees only \(q=h/|G[2]|\) characters. Examples: \(D=5\) \((h=2,|G[2]|=2,q=1)\),
  \(D=14\) \((h=4,G=C_4,q=2\); quartic characters invisible), \(D=21\) \((h=4,G=C_2^2,q=1)\), \(D=11\) \((h(-44)=3, h(-11)=1,q=3)\).
3. **Exact identity (proved, checked coefficient-by-coefficient).** With \(R_D(c)=|\{(a,b)\in\mathbb Z^2:a^2+Db^2=c^2,\gcd(a,b)=1\}|\) and \(S_D(s)=\sum_{c\ge1}R_D(c)c^{-s}\), for \(D\equiv1,2\pmod4\)
  (and for the odd-height part for \(D\equiv3\pmod4\)):
   \[
   S_D(s)=\frac{w_D}{q}\sum_{\chi\in(G/G[2])^\vee}A_\chi(s),\qquad
   A_\chi(s)=\prod_{p\ \mathrm{split}}\left(1+\sum_{e\ge1}
   \frac{\chi(\mathfrak p)^e+\chi(\bar{\mathfrak p})^e}{p^{es}}\right),
   \]
\(w_1=4\), \(w_D=2\) for \(D>1\). Equivalently \(A_\chi=\prod_{p\ \mathrm{split}}(1-p^{-2s})/ ((1-\chi(\mathfrak p)p^{-s})(1-\chi(\bar{\mathfrak p})p^{-s}))\). All coefficients \(c\le260\) were checked for \(D\in\{1,2,3,5,6,7,10,11,13,14,15,19,21,23\}\): zero
  mismatches.
4. **Berggren trees are much rarer than zeta identities.** \(D=2\) has a genuine tree rooted at \((1,2,3)\)
  (Cha–Nguyen–Tauber; explicit matrices verified below to cover all positive primitive solutions
  \(c\le300\)). For \(D=3\), Cha–Nguyen–Tauber explicitly report their algorithm does not yield a tree for the
  standard fundamental domain (not a nonexistence proof). For \(D=5,7\) we find infinite reflection groups
  but no finite-root ternary tree. No "\(h(-D)\)-component forest" theorem exists.
5. **"Forest vs tree isolates \(\zeta\) / characters" is obstructed.** The untwisted total only sees
  \(G/G[2]\). Splitting solutions by ideal-class label can isolate characters in favorable even-\(h\) cases
  (\(h=2\): sum gives \(\zeta_K\), difference gives the quadratic class character), but for odd \(h\)
  (\(D=11,h=3\)) all solutions lie over one principal class while the zeta still needs all three characters.
  This is a character average, not a geometric partition into \(h\) trees. Pure \(\zeta\) is not obtained.

## 1. Parametrization, parity, conductor

Let \(D>0\) squarefree, \(\mathcal O=\mathbb Z[\sqrt{-D}]\), \(\Delta=-4D\). With \(\alpha=(m+n\sqrt{-D})^2\),
\[
a=m^2-Dn^2,\qquad b=2mn,\qquad c=m^2+Dn^2.
\]
Primitive iff \(\gcd(a,b)=1\), equivalently \(\gcd(m,n)=1\), \(\gcd(m,D)=1\) and (for odd \(D\)) \(m+n\) odd, (for even \(D\))
  \(m\) odd. For \(D=1\), leg swap \(a\leftrightarrow b\) doubles the count; the square map gives one from each pair
  (not a class obstruction). For \(D>1\), square-representable solutions are exactly those with principal
  ideal square root. Counts of absolute triples \(a,b\ge0\), \(c\le260\):

| \(D\) | prim. abs. | square | non-square | first non-square |
|---:|---:|---:|---:|---|
| 2 | 60 | 60 | 0 | — |
| 3 | 73 | 38 | 35 | \((1,1,2)\) |
| 5 | 60 | 30 | 30 | \((2,1,3)\) |
| 6 | 50 | 24 | 26 | \((1,2,5)\) |
| 7 | 55 | 28 | 27 | \((1,3,8)\), \((3,1,4)\) |
| 11 | 44 | 23 | 21 | \((5,1,6)\) |
| 14 | 40 | 20 | 20 | \((1,4,15)\) |
| 15 | 56 | 13 | 43 | \((1,1,4)\) |

Class numbers \(h(-4D)\) (order \(O\)) vs \(h(-D)\) (maximal order when \(D\equiv3\pmod4\)) from the script:

| \(D\) | 1 | 2 | 3 | 5 | 6 | 7 | 10 | 11 | 13 | 14 | 15 | 19 | 21 | 23 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(h(-4D)\) | 1 | 1 | 1 | 2 | 2 | 1 | 2 | 3 | 2 | 4 | 2 | 3 | 4 | 3 |
| \(Cl\) | 1 | 1 | 1 | \(C_2\) | \(C_2\) | 1 | \(C_2\) | \(C_3\) | \(C_2\) | \(C_4\) | \(C_2\) | \(C_3\) | \(C_2^2\) | \(C_3\) |
| \(h(-D)\) (if \(D\equiv3\)) | | | 1 | | | 1 | | 1 | | | | 1 | | 3 |

Thus \(D=11,19\): \(h(-44)=h(-76)=3\ne h(-11)=h(-19)=1\); and \(D=3,7\) have both class numbers \(1\) but even-height solutions exist.
  Therefore neither class number alone counts geometric sectors.

## 2. Integral orthogonal group and generalized trees

For \(Q_D(a,b,c)=a^2+Db^2-c^2\), \(J_D=\mathrm{diag}(1,D,-1)\), integral automorphisms satisfy \(M^TJ_DM=J_D\). Every unit vector \(v\) with \(Q_D(v)=\pm1\) gives an
  integral reflection \(s_v(x)=x-2\langle x,v\rangle v/Q_D(v)\). The script finds smallest mixing reflections:

| \(D\) | \(v\) | \(Q_D(v)\) | reflection \(s_v\) |
|---:|---|---:|---|
| 2 | \((1,1,2)\) | \(-1\) | \(\begin{pmatrix}3&4&-4\\2&5&-4\\4&8&-7\end{pmatrix}\) |
| 3 | \((5,2,6)\) | \(1\) | \(\begin{pmatrix}-49&-60&60\\-20&-23&24\\-60&-72&73\end{pmatrix}\) |
| 5 | \((2,2,5)\) | \(-1\) | \(\begin{pmatrix}9&40&-20\\8&41&-20\\20&100&-49\end{pmatrix}\) |
| 7 | \((1,1,3)\) | \(-1\) | \(\begin{pmatrix}3&14&-6\\2&15&-6\\6&42&-17\end{pmatrix}\) |

So \(O(Q_D,\mathbb Z)\) is infinite for all tested \(D\); a Berggren tree is much stronger (finitely many matrices,
  unique path to finite roots).

**\(D=2\) (verified tree).** Cha–Nguyen–Tauber (J. Number Theory 185 (2018), 218–256) construct a tree
  for \(x^2+2y^2-z^2\); explicit matrices appear in A. Paige, arXiv:2607.03354 (2026). With root \((1,2,3)^T\),
\[
N_1=\begin{pmatrix}0&-2&1\\1&-1&1\\1&-2&2\end{pmatrix},\quad
N_2=\begin{pmatrix}0&2&1\\1&1&1\\1&2&2\end{pmatrix},\quad
N_3=\begin{pmatrix}0&2&1\\-1&1&1\\-1&2&2\end{pmatrix}.
\]
They preserve \(J_2\); with absolute values on coordinates they generate all 68 positive primitive
  solutions with \(c\le300\) (only trivial \((1,0,1)\) missing). First children: \(N_1(1,2,3)=(-1,2,3)\), \(N_2(1,2,3)=(7,6,11)\), \(N_3(1,2,3)=(7,4,9)\).

**\(D=3,5,7\).** Cha–Nguyen–Tauber show their algorithm does not produce a tree for \(x^2+3y^2-z^2\) with the natural
  fundamental domain, and warn this does not prove nonexistence. For \(D=5,7\) reflections exist but no
  finite tree is known. Thus "there is always a generalized Berggren tree, and its component count
  equals \(h(-D)\)" is unsupported and already fails algorithmically at \(D=3\).

## 3. Exact Dirichlet series identity

Let \(G=\mathrm{Pic}(\mathcal O)\), \(h=|G|\), \(w_D=|\mathcal O^\times|\) (\(w_1=4\), \(w_D=2\) otherwise). For \(p\nmid2D\), \(p\) splits iff \(\left(\frac{-D}{p}\right)=1\); write
  \((p)=\mathfrak p\bar{\mathfrak p}\). For odd \(c\) (all \(c\) if \(D\equiv1,2\pmod4\)), primitive solutions with \(c\) correspond to
  split-only ideals \(\mathfrak a=\prod_{p\mid c}\mathfrak p_p^{v_p(c)}\) satisfying \([\mathfrak a]^2=1\), times \(w_D\) generators of \(\mathfrak a^2=(\alpha)\). Hence
\[
S_D(s)=w_D\sum_{\substack{\mathfrak a\ \mathrm{split-only}\\ [\mathfrak a]\in G[2]}}
N\mathfrak a^{-s}.
\]
Let \(G_2=G[2]\), \(q=h/|G_2|\). Indicator: \(1_{G_2}(g)=\frac1q\sum_{\chi\in(G/G_2)^\vee}\chi(g)\). The twisted split-only Euler product is \(A_\chi(s)\) above, giving
\[
\boxed{\ S_D(s)=\frac{w_D}{q}\sum_{\chi\in(G/G_2)^\vee}A_\chi(s)\ }
\]
for \(D\equiv1,2\pmod4\), and the same for \(S_D^{\rm odd}(s)\) when \(D\equiv3\pmod4\). In terms of Hecke \(L\)-functions \(L_{\mathcal O}(s,\chi)\) of ring-class
  characters,
\[
A_\chi(s)=\frac{L_{\mathcal O}(s,\chi)}{\zeta(2s)}
\prod_{p\mid 2D}\frac{1}{1+\chi(\mathfrak p)p^{-s}}\cdot(\text{local at }2),
\]
with \(\chi(\mathfrak p)=1\) for \(p\mid2D\) when \(\chi|_{G_2}=1\). Special cases:
\[
\begin{aligned}
S_1(s)&=4\,\frac{\zeta(s)L(s,\chi_{-4})}{(1+2^{-s})\zeta(2s)}
      =4+8Z_{\rm Berggren}(s),\\
S_2(s)&=2\,\frac{\zeta(s)L(s,\chi_{-8})}{(1+2^{-s})\zeta(2s)},\\
S_5(s)&=2\,\frac{\zeta(s)L(s,\chi_{-20})}{(1+2^{-s})(1+5^{-s})\zeta(2s)}
      \qquad(h=2,\ q=1),\\
S_{11}^{\rm odd}(s)&=\frac{2}{3}\sum_{\chi\in\widehat{C_3}}A_\chi(s)
      \qquad(h(-44)=3,\ q=3).
\end{aligned}
\]
The script checks every odd coefficient \(c\le260\) against \(w_D/q\sum_\chi A_\chi\): max error \(2.7\times10^{-15}\), zero mismatches. At
  \(s=3\), Euler product (split primes \(p\le2000\)) vs direct sum \(c\le260\) agrees to \(3\times10^{-6}\)–\(10^{-5}\), the
  truncation tail. Comparison with \(D=1\): \(D=1\) has \(w=4,h=1\); \(D=2\) has \(h=1\) but character
  \(\chi_{-8}\); \(D=5\) has \(h=2\) yet only the trivial character in \(G/G[2]\) survives, so its series is a
  single Dedekind zeta; \(D=11\) has \(h(-11)=1\) but ring-class class number \(3\), so three ring-class
  \(L\)-functions appear. The "\(h=2\) escapes" and the "\(h=3\) principal-class enigma" are the two
  key phenomena.

## 4. Conductor-2 even sector for \(D\equiv3\pmod4\)

For even \(c\), \(a,b\) are both odd and \(\beta=(a+b\sqrt{-D})/2\in\mathcal O_K\) is primitive with \(N(\beta)=(c/2)^2\). Thus the even sector is
  governed by split-only ideals in the **maximal** order \(\mathcal O_K\) with a parity condition at \(2\), not
  by \(\mathrm{Pic}(\mathcal O)\). Data from the script:

| \(D\) | \(h(-4D)\) | \(h(-D)\) | first even \((|a|,|b|,c)\) | \(R_D(2^e),e=1..6\) |
|---:|---:|---:|---|---|
| 3 | 1 | 1 | \((1,1,2),(13,3,14)\) | \(4,0,0,0,0,0\) |
| 7 | 1 | 1 | \((3,1,4),(1,3,8)\) | \(0,4,4,4,4,4\) |
| 11 | 3 | 1 | \((5,1,6),(1,3,10)\) | \(0,0,0,0,0,0\) |
| 19 | 3 | 1 | \((9,1,10),(5,3,14)\) | \(0,0,0,0,0,0\) |
| 23 | 3 | 3 | \((11,1,12),(7,3,16)\) | \(0,0,0,0,4,0\) |

None of these even solutions is square-parametrized over \(\mathcal O\). For \(D=3\), \(h(-4D)=h(-D)=1\) yet the even sector
  exists: the cleanest counterexample to "sectors = class number". The correct count requires the
  conductor-2 local structure and (for \(c/2\)) the maximal-order class group.

## 5. Components, visible characters, forest vs tree

- **Contributing ideal classes** are \(G[2]\), not \(G\). For \(D=5\) (\(G=C_2\)) there are two classes:
  \((1,4,9)\) (square of \(2+\sqrt{-5}\), principal) and \((2,1,3)\) (nonprincipal). But the untwisted total is their sum,
  giving \(A_1=\zeta_K/\dots\) with \(q=1\); the class character is invisible in the total.
- **Characters visible in the untwisted total** are exactly \((G/G[2])^\vee\), size \(q=h/|G[2]|\). For \(D=14\) (\(G=C_4\))
  only the trivial and quadratic genus characters appear; quartic characters drop out. For \(D=21\)
  (\(G=C_2^2\)) \(q=1\), only \(\zeta_K\). For \(D=11\) (\(G=C_3\)) all three characters appear, but \(G[2]=1\): all odd
  solutions are principal ideal squares; there are not three geometric components.
- **Class-labelled Fourier inversion.** If each ideal is labelled by \(a\in G[2]\), put \(T_a(s)=\sum_{[\mathfrak a]=a}N\mathfrak a^{-s}\). Then \(T_a(s)=\frac{w_D}{h}\sum_{\chi\in G^\vee}\chi(a)^{-1}A_\chi(s)\), so
  labelled components determine all class-group characters. For \(h=2\), \(T_1+T_g=A_1\) and \(T_1-T_g=A_{\chi_g}\) (isolates the
  quadratic genus character). For \(h=4,C_4\), the two 2-torsion components give \(T_0+T_2=A_0+A_2\) and \(T_0-T_2\) isolates
  the quartic pair (since \(L(\chi)=L(\bar\chi)\)). But obtaining these labels requires the class-group invariant; it is
  not obtained by comparing an unlabelled forest with a tree.
- **No canonical pure \(\zeta\).** Already \(D=1\) gives \(4\zeta L(\chi_{-4})/((1+2^{-s})\zeta(2s))\); \(D=2\) gives \(\zeta L(\chi_{-8})\); \(D=5\) gives \(\zeta L(\chi_{-20})\).
  Quotienting full primitive solutions by a square-parametrized component gives a ratio of partial zetas
  involving all contributing characters, not \(\zeta(s)\). This confirms the audit: the paper's clean
  \(\zeta\)-isolation is special to the full Gaussian lattice with units/parity factors and does not
  naively generalise.

## 6. New theorem and proposed experiments

**Theorem (proved here, elementary).** For squarefree \(D>0\), the odd-height primitive solution
  Dirichlet series of \(a^2+Db^2=c^2\) satisfies
\[
S_D^{\rm odd}(s)=\frac{w_D}{q}\sum_{\chi\in(\mathrm{Pic}(\mathbb Z[\sqrt{-D}])/
\mathrm{Pic}(\mathbb Z[\sqrt{-D}])[2])^\vee}A_\chi(s),
\qquad q=\frac{h(-4D)}{|\mathrm{Pic}(\mathbb Z[\sqrt{-D}])[2]|}.
\]
For \(D\equiv1,2\pmod4\) this is the full series \(S_D(s)\). Verified exactly (all odd coefficients \(c\le260\)) and
  numerically at \(s=3\) for 14 \(D\).

**Open / next.**
- Exact even-height zeta for \(D\equiv3\pmod4\) as maximal-order character sum with a parity filter at \(2\).
- Compute ideal-class labels of primitive solutions; test whether explicit reduction moves preserve
  labels, making "components" precise.
- Search/prove obstruction for finite-root Berggren trees at \(D=5,7,11\); for \(D=3\) Cha–Nguyen–Tauber's
  algorithm failure is only one fundamental domain.
- Extend to \(x^2+Db^2=kz^2\) and higher conductor orders.

## 7. Limitations, literature

Class groups are computed in pure Python (Gauss reduction and composition via saturated ideal products),
  not PARI; identity checks are exact up to floating roundoff and finite truncation \(c\le260\). The \(D=2\)
  tree matrices are from the literature and verified up to \(c\le300\); completeness is cited, not reproved.
  Failure of the standard Berggren algorithm at \(D=3\) is due to Cha–Nguyen–Tauber (2018); no
  nonexistence theorem is claimed for \(D=5,7\). Earlier `newmath` reports treat \(P_K=w\zeta_K/\zeta(2s)\) (all primitive
  ideals); the \(a^2+Db^2=c^2\) problem restricts to **split-only** ideals with 2-torsion square root, which is
  the source of all differences above.

**References.** B. Cha, E. Nguyen, B. Tauber, *Quadratic forms and their Berggren trees*, J. Number
  Theory 185 (2018), 218–256. B. Cha, D. H. Kim, *Number theoretical properties of Romik's dynamical
  system*, arXiv:1902.03571 (2019). A. Paige, *Dynamics of integer zeroes of homogeneous quadratic
  equations over \(\mathbb R^3\)*, arXiv:2607.03354 (2026). B. Berggren, *Pytagoreiska trianglar*, Tidskrift 17
  (1934), 129–139. Earlier newmath files: `eisenstein-and-class-number-bridges.md`,
  `all-sides-and-class-number-three.md`, `area-witten-and-general-proof.md`,
  `round13/pell-classgroup.md`, `round17/numberfield-classfield.md`, `berggren-zeta-closed-form.md`.
