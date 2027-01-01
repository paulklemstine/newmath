# Round 25 — Track 2 audit: class-number forests and nonprincipal \(L\)-functions, especially \(D=5\)

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round25_forests.py`.
**Output:** `../experiments/output_round25_forests.txt`. `~/lean` was read-only and untouched.
**Related:** `round25/roadmap.md` Track 2, `round24/generalized-forms.md`, `results/eisenstein-and-class-number-bridges.md`, `results/all-sides-and-class-number-three.md`, `round16/classgroup-inverse.md`, `round17/classgroup-general.md`, `round17/numberfield-classfield.md`, Section 5.3 of `round25/revised-paper.tex`.

## 0. Verdict

1. **The literal "\(h(-D)\) disconnected trees" claim in the revised paper is false.** For \(D=5\), the ring of integers of \(\mathbb Q(\sqrt{-5})\) is \(\mathcal O=\mathbb Z[\sqrt{-5}]\), discriminant \(-20\), and \(h(-20)=2\) (there is no standard \(h(-5)\): \(-5\not\equiv0,1\pmod4\) is not a discriminant). The class group is \(G=C_2=G[2]\); hence \(G/G[2]\) is trivial and the exact Round-24/25 formula contains **one** character, not two:
   \[
   S_5(s)=2\,\frac{\zeta(s)L(s,\chi_{-20})}{(1+2^{-s})(1+5^{-s})\zeta(2s)}.
   \]
2. **The two ideal classes are real, but they are not two trees and not two \(O(Q_5,\mathbb Z)\)-orbits.** For \(D=5\) the split-only ideals of norm \(c\) all lie in one class determined by \(c\bmod4\) (principal for \(c\equiv1\pmod4\), nonprincipal for \(c\equiv3\pmod4\)). The principal solutions are exactly the square-parametrised family; the nonprincipal ones are parametrised by the form \([2,2,3]\). But small positive-cone-preserving integral automorphisms of \(a^2+5b^2-c^2\) mix the two classes, the positive-cone graph has 83 minimal roots and 9 multi-parent nodes up to \(c\le1000\), and the full signed solution set is one connected component under small orthogonal matrices.
3. **A class-labelled difference does isolate a nonprincipal object, but not \(L(s,\chi_{-20})\) and not without local corrections.** If one labels each solution by its ideal class and puts \(T_1,T_g\) for the two class series, then \(T_1-T_g=2A_{\chi_g}\), where
   \[
   A_{\chi_g}(s)=\frac{L(s,\chi_{-4})L(s,\chi_5)}{(1-2^{-s})(1+5^{-s})\zeta(2s)}.
   \]
   The class character \(\chi_g\) is a real unramified Hecke character (conductor \(1\) on ideals of \(\mathcal O\)), not the Dirichlet character \(\chi_{-20}\); \(L(s,\chi_g)=L(s,\chi_{-4})L(s,\chi_5)\) has no \(s=1\) pole. \(\chi_{-20}\) is the primitive odd Dirichlet character of conductor \(20\), and it already appears in the total \(S_5\); it is not isolated by any class difference.
4. **For \(D=6,10,13,15\) the same phenomenon holds.** All four have \(G=C_2=G[2]\), \(q=1\), so the untwisted total sees only the trivial quotient character. Class-labeled differences isolate genus Hecke \(L\)-functions (products of an odd and an even Dirichlet \(L\)-function times explicit local corrections), never the nonprincipal Dirichlet \(L(s,\chi_{-4D})\) via an unlabelled forest.
5. **Salvaged rigorous result:** the exact split-only formula involving \((G/G[2])^\vee\), the class-labelled Fourier inversion \(T_1-T_g=A_{\chi_g}\) for \(h=2\), the explicit two parametrisations at \(D=5\), and the exact genus factorisations below. The paper's "two matrix generators, two trees, difference isolates \(L(s,\chi_{\rm genus})\)" should be replaced by this character formula plus explicit caveats.

## 1. Re-derivation of the exact \(D=5\) formula

Let \(D>0\) squarefree, \(Q_D(a,b,c)=a^2+Db^2-c^2\), \(\mathcal O=\mathbb Z[\sqrt{-D}]\), \(G=\operatorname{Pic}(\mathcal O)\) (ring class group of discriminant \(-4D\)), \(h=|G|\), \(w_D=|\mathcal O^\times|\) (\(w_1=4\), \(w_D=2\) for \(D>1\)), and \(q=h/|G[2]|\). For \(c\) coprime to \(2D\) (all \(c\) when \(D\equiv1,2\pmod4\); odd \(c\) when \(D\equiv3\pmod4\)), primitive solutions correspond to split-only ideals \(\mathfrak a\) with \([\mathfrak a]\in G[2]\) and a generator of \(\mathfrak a^2=(\alpha)\). Thus
\[
S_D(s)=w_D\sum_{\substack{\mathfrak a\ \text{split-only}\\ [\mathfrak a]\in G[2]}}N\mathfrak a^{-s}
=\frac{w_D}{q}\sum_{\chi\in(G/G[2])^\vee}A_\chi(s),
\]
where
\[
A_\chi(s)=\prod_{p\ \mathrm{split}}\left(1+\sum_{e\ge1}
\frac{\chi(\mathfrak p)^e+\chi(\bar{\mathfrak p})^e}{p^{es}}\right)
=\prod_{p\ \mathrm{split}}\frac{1-p^{-2s}}{(1-\chi(\mathfrak p)p^{-s})(1-\chi(\bar{\mathfrak p})p^{-s})}.
\]

For \(D=5\): \(\mathcal O=\mathbb Z[\sqrt{-5}]\), \(\operatorname{disc}=-20\), \(w_5=2\), class forms \([1,0,5]\) and \([2,2,3]\), so \(G=C_2\). Every element of \(C_2\) has order \(1\) or \(2\), hence \(G[2]=G=C_2\). Therefore
\[
|G[2]|=2,\qquad q=\frac{2}{2}=1,\qquad (G/G[2])^\vee=\{1\},
\]
and the sum has only the trivial character:
\[
S_5(s)=\frac{2}{1}A_1(s)=2A_1(s).
\]
Now \(A_1(s)\) is the trivial-character split-only Euler product. Comparing with \(\zeta(s)L(s,\chi_{-20})/\zeta(2s)\):
- split \(p\): local \((1-p^{-2s})/(1-p^{-s})^2=(1+p^{-s})/(1-p^{-s})\), matching \(A_1\);
- inert \(p\): both give \(1\);
- \(p=2\): \(\zeta L/\zeta(2s)\) has local \(1+2^{-s}\), while \(A_1\) has \(1\) (no even \(c\));
- \(p=5\): \(\zeta L/\zeta(2s)\) has local \(1+5^{-s}\), while \(A_1\) has \(1\) (no \(c\) divisible by \(5\)).
Hence
\[
A_1(s)=\frac{\zeta(s)L(s,\chi_{-20})}{(1+2^{-s})(1+5^{-s})\zeta(2s)},\qquad
S_5(s)=\frac{2\zeta(s)L(s,\chi_{-20})}{(1+2^{-s})(1+5^{-s})\zeta(2s)}.
\]
The script verifies all coefficients through \(c\le1000\): \(R_5(c)=2[A_1]_c\), max error \(0\), and the closed formula matches the split-prime product exactly. At \(c\le1000\) there are 962 signed primitive solutions, i.e. 241 absolute solutions \((a,b,c)\) with \(a,b\ge0\).

**What the formula does and does not say.** It says the untwisted total is a single split-only Euler product. It does **not** exhibit two characters or two trees. The two classes of \(G=C_2\) both lie inside \(G[2]\), so they are summed with equal weight and the class character \(\chi_g\) cancels out of the total by orthogonality. The class labels are extra information not present in \(S_5\).

## 2. Explicit enumeration, parametrisation and components for \(D=5\)

### 2.1 Enumeration and the two coprime-pair parametrisations

All primitive positive solutions \(a^2+5b^2=c^2\) with \(c\le1000\) were enumerated. The trivial boundary solution is \((1,0,1)\); there are no solutions with \(a=0\) or \(b=0\) other than this one. The two ideal classes are visible already in \(c\bmod4\):

- **Principal class, \(c\equiv1\pmod4\):** every solution is uniquely of the form
  \[
  (a,b,c)=\bigl(|m^2-5n^2|,\ 2mn,\ m^2+5n^2\bigr),
  \]
  with \(m,n\ge0\), \(\gcd(m,n)=1\), \(\gcd(m,5)=1\), \(m+n\) odd. Up to \(c\le1000\) this gives 119 triples, each with multiplicity 1. This is exactly the square parametrisation \(\alpha=(m+n\sqrt{-5})^2\).
- **Nonprincipal class, \(c\equiv3\pmod4\):** every solution is of the form
  \[
  (a,b,c)=\bigl(2|m^2+mn-n^2|,\ |n(2m+n)|,\ 2m^2+2mn+3n^2\bigr),
  \]
  where \(m,n\in\mathbb Z\), \(\gcd(m,n)=1\). This comes from the nonprincipal reduced form \([2,2,3]\) of discriminant \(-20\), with basis of the ideal \(\mathfrak a=(2,1+\sqrt{-5})\): \(c=N(2m+n(1+\sqrt{-5}))/2=2m^2+2mn+3n^2\). Up to \(c\le1000\) this gives 122 triples; each absolute triple occurs with multiplicity 4 in \((m,n)\) because of the automorphs/signs of the form. The square and non-square sets are exactly the two classes, disjoint, and their union is all 241 solutions.

Thus \(D=5\) does have the two ideal-class sectors, and they can be recognised numerically by \(c\bmod4\). This is the true two-ness in the problem; it is not a geometric two-tree decomposition.

### 2.2 Integral orthogonal transformations and graph components

For \(Q_5(a,b,c)=a^2+5b^2-c^2\), the integral group \(O(Q_5,\mathbb Z)\) is infinite. The script enumerated all integral matrices \(M\) with \(M^TJ_5M=J_5\), \(J_5=\operatorname{diag}(1,5,-1)\), and entries bounded by 25 (120 matrices; bound 40 gives the same positive-cone set). Exactly **8** of them map the positive quadrant of solutions \((a>0,b>0,c>0)\) into itself for all 241 solutions \(c\le1000\):

\[
\begin{aligned}
G_0&=\begin{pmatrix}-10&15&12\\-3&6&4\\-12&20&15\end{pmatrix},&
G_1&=\begin{pmatrix}0&5&2\\-1&4&2\\-2&10&5\end{pmatrix},&
G_2&=\begin{pmatrix}0&5&2\\1&4&2\\2&10&5\end{pmatrix},\\
G_3&=\begin{pmatrix}1&0&0\\0&9&4\\0&20&9\end{pmatrix},&
G_4&=\begin{pmatrix}9&-10&10\\2&-1&2\\10&-10&11\end{pmatrix},&
G_5&=\begin{pmatrix}9&10&10\\2&1&2\\10&10&11\end{pmatrix},\\
G_6&=\begin{pmatrix}10&-15&12\\3&-6&4\\12&-20&15\end{pmatrix},&
G_7&=\begin{pmatrix}10&15&12\\3&6&4\\12&20&15\end{pmatrix}.&&
\end{aligned}
\]
Here \(G_3\) is the Pell/Lorentz boost \(c+b\sqrt5\mapsto(9+4\sqrt5)(c+b\sqrt5)\) fixing \(a\); the others move \(a\) as well. Every edge \(v\mapsto G_kv\) within \(c\le1000\) strictly increases \(c\): the positive-semigroup graph has 167 unique edges, **83 minimal roots** (40 of \(c\equiv1\pmod4\), 43 of \(c\equiv3\pmod4\)), and **9 nodes with more than one parent** (e.g. \((58,15,67)\), \((59,16,69)\), \((269,68,309)\)). It is neither a tree nor a disjoint union of two trees: it has many sources and merging branches (a DAG, not a forest). Starting from the boundary root \((1,0,1)\), only 118 of the 241 solutions are reached; these descendants already include both classes (56 principal, 62 nonprincipal).

Moreover the positive-cone matrices themselves mix the two ideal classes. For example
\[
G_2(1,4,9)=(38,35,87)\quad(c:1\to3\bmod4),\qquad
G_2(2,1,3)=(11,12,29)\quad(c:3\to1\bmod4),
\]
and \(G_1(1,0,1)=(2,1,3)\). Thus even height-increasing positive transformations do not preserve the two classes. If we allow all 120 small matrices and their inverses on the full signed primitive solution set (962 solutions with \(c\le1000\), \(a,b\in\mathbb Z\)), the graph within the cutoff is a **single connected component** containing all 962 solutions. In particular the principal solution \((1,4,9)\) can be connected directly to the nonprincipal one \((2,1,3)\) (for example via the matrix \(M=\bigl(\begin{smallmatrix}0&5&-2\\1&4&-2\\-2&-10&5\end{smallmatrix}\bigr)\) expressed in signed coordinates, or by a short path using the positive matrices).

**Conclusion for Task 2.** The only "2" at \(D=5\) is the ideal class number / number of split-only ideal classes, equivalently the two parametrization families \(c\equiv1\) vs \(c\equiv3\pmod4\). There is no finite-root ternary Berggren tree generated by two matrices; the natural small positive-cone semigroup has 83 roots, 9 merging nodes, and mixes both classes; the full integral orthogonal group acts transitively on the observed finite window. Signs and the boundary solution \((1,0,1)\) add no second component.

## 3. Character isolation: what a difference actually isolates

For \(D=5\), split the signed solution series by ideal class:
\[
T_1(s)=\sum_{\substack{(a,b,c)\ \mathrm{prim.}\\ c\equiv1\ (4)}}c^{-s},\qquad
T_g(s)=\sum_{\substack{(a,b,c)\ \mathrm{prim.}\\ c\equiv3\ (4)}}c^{-s}.
\]
Then \(T_1+T_g=S_5\), and by the exact enumeration \(T_1\) has 474 signed solutions (\(c\le1000\)), \(T_g\) has 488. The difference
\[
T_1(s)-T_g(s)=2A_{\chi_g}(s)=2\frac{L(s,\chi_{-4})L(s,\chi_5)}{(1-2^{-s})(1+5^{-s})\zeta(2s)}
\]
was checked coefficient-by-coefficient through \(c\le1000\) with zero error. (At \(c=3\) the coefficient is \(-4\), at \(c=9\) it is \(+4\), etc.)

Now identify the characters precisely.

- **The field Dirichlet character \(\chi_{-20}\):** primitive quadratic character modulo \(20\), real, **odd** because \(\chi_{-20}(-1)=-1\) (negative discriminant \(-20\)). Its Dirichlet \(L(s,\chi_{-20})\) is entire and nonzero at \(s=1\); \(L(1,\chi_{-20})=\pi/\sqrt5\). It is the factor in the total \(A_1\) and \(S_5\), paired with \(\zeta(s)\). It is **not** the class character and is not isolated by \(T_1-T_g\).
- **The class/genus character \(\chi_g\):** the nontrivial character of the ideal class group \(C_2\). It is a real order-2 **Hecke class character**, unramified at all finite primes (conductor \(1\) in the ideal-class sense, trivial infinity type on the imaginary quadratic field). By genus theory it factors into Dirichlet \(L\)-functions:
  \[
  L(s,\chi_g)=L(s,\chi_{-4})\,L(s,\chi_5),
  \]
  where \(-4\) and \(5\) are the two fundamental discriminants with product \(-20\). Here \(\chi_{-4}\) is primitive odd of conductor \(4\), and \(\chi_5\) is primitive even of conductor \(5\). The product is the Hecke \(L\)-function of the unramified quadratic extension \(\mathbb Q(i,\sqrt5)/\mathbb Q(\sqrt{-5})\). It has no pole at \(s=1\): by Dirichlet, both factors are finite and nonzero at \(1\), and
  \[
  L(1,\chi_{-4})=\frac{\pi}{4},\qquad
  L(1,\chi_5)=\frac{2\log((1+\sqrt5)/2)}{\sqrt5}.
  \]
  The same is true for \(L(s,\chi_{-20})\).
- **What the total and the difference do at \(s=1\):** \(A_1(s)=\zeta(s)L(s,\chi_{-20})/[(1+2^{-s})(1+5^{-s})\zeta(2s)]\) has a simple pole at \(s=1\) coming from \(\zeta(s)\). Its residue is
  \[
  \operatorname{Res}_{s=1}S_5(s)
  =\frac{2 L(1,\chi_{-20})}{(3/2)(6/5)\zeta(2)}
  =\frac{20}{3\pi\sqrt5}\approx0.9490167246 .
  \]
  On the other hand \(A_{\chi_g}(s)\) is finite and nonzero at \(1\): numerically \(A_{\chi_g}(1)\approx0.3425085525\), so \(T_1-T_g\to2A_{\chi_g}(1)\approx0.6850171051\). The difference therefore does cancel the \(s=1\) pole (both \(T_1\) and \(T_g\) individually have half the pole, since the two classes have equal Chebotarev density). But what it isolates is \(2A_{\chi_g}\), a Hecke \(L\)-function multiplied by the local correction \([(1-2^{-s})(1+5^{-s})\zeta(2s)]^{-1}\), not a pure single Dirichlet \(L\)-function and not \(L(s,\chi_{-20})\).

In short: "difference of two class components gives a nonprincipal \(L\)-function with no pole at \(1\)" is **partially true only after class-labelling and after local corrections**, and the character in question is the genus/class Hecke character \(\chi_g\), whose \(L\)-function is a product of two Dirichlet \(L\)-functions. It is false for the unlabelled \(S_5\): \(S_5\) itself is a single Euler product, and the paper's \(L(s,\chi_{-D})\) is already the \(\chi_{-20}\) factor in the total, not the difference.

## 4. \(D=6,10,13,15\) and the corrected general statement

For all four \(D=6,10,13,15\), the order \(\mathcal O=\mathbb Z[\sqrt{-D}]\) has discriminant \(-4D\), class group \(G=C_2\), and again \(G[2]=G\), \(q=1\), \(w_D=2\). Hence the untwisted formula has only the trivial quotient character:
\[
S_D^{(\mathrm{odd})}(s)=2A_1(s)=
\frac{2\,\zeta(s)L(s,\chi_{-4D})}{(1+2^{-s})\prod_{p\mid D}(1+p^{-s})\zeta(2s)}
\quad(D=6,10,13;\ \text{for }D=15\text{ use }\chi_{-60}\text{ on odd integers}),
\]
with the usual caveat that for \(D=15\equiv3\pmod4\), this is the odd-height part only; even-height solutions exist (e.g. \((1,1,4)\)) and are governed by the maximal order of discriminant \(-15\) / a conductor-2 parity condition. The script checks all odd coefficients through \(c\le500\) with zero mismatches, and checks the closed forms through \(c\le500\).

When the two ideal classes are labelled (which for \(G=C_2\) means splitting the series into the principal and nonprincipal class), the difference isolates a genus Hecke character \(\chi_g\) with the following exact identities (all checked coefficient-by-coefficient through \(c\le500\), zero error):
\[
\begin{aligned}
D=6:&\quad A_{\chi_g}(s)=\frac{L(s,\chi_{-3})L(s,\chi_8)}{(1-2^{-s})(1-3^{-s})\zeta(2s)},\\
D=10:&\quad A_{\chi_g}(s)=\frac{L(s,\chi_{-8})L(s,\chi_5)}{(1-2^{-s})(1-5^{-s})\zeta(2s)},\\
D=13:&\quad A_{\chi_g}(s)=\frac{L(s,\chi_{-4})L(s,\chi_{13})}{(1-2^{-s})(1+13^{-s})\zeta(2s)},\\
D=15:&\quad A_{\chi_g}(s)=\frac{(1+2^{-s})L(s,\chi_{-3})L(s,\chi_5)}
{(1-2^{-s})(1-3^{-s})(1-5^{-s})\zeta(2s)}.
\end{aligned}
\]
In every case \(\chi_g\) is real of order \(2\), unramified as a class character, has no \(s=1\) pole, and factors as a product of one odd and one even primitive Dirichlet \(L\)-function (conductors \((-3,8)\) for \(D=6\), \((-8,5)\) for \(D=10\), \((-4,13)\) for \(D=13\), \((-3,5)\) for \(D=15\)). For \(D=15\), the order discriminant \(-60\) is nonmaximal (conductor \(2\)); its ring class group still has order \(2\), and \(A_1\) uses the imprimitive Kronecker symbol \((-60/\cdot)\) (equal to \(\chi_{-15}\) on odd integers), while the class character factors through the maximal field \(\mathbb Q(\sqrt{-15})\) with the \(p=2\) correction shown.

**Contrast with the other small discriminants (Round 24 data).** The general formula is governed by \(G/G[2]\), not \(G\):
- \(D=11\) (disc \(-44\)): \(G=C_3\), \(|G[2]|=1\), \(q=3\). The untwisted total already contains all three characters of \(G^\vee\) (the sum over \(A_\chi\) selects the principal class because \(G[2]=\{1\}\)); no forest is needed.
- \(D=14\) (disc \(-56\)): \(G=C_4\), \(|G[2]|=2\), \(q=2\). The untwisted total sees the two characters of \(G/G[2]\), and class labels on the two 2-torsion classes can isolate the quartic pair; the quartic characters are not visible in the untwisted total alone.
- \(D=21\) (disc \(-84\)): \(G=C_2^2=G[2]\), \(q=1\). All four classes contribute; the total sees only the trivial character; class-labelled Fourier inversion over four classes would isolate the three genus characters.

**Corrected statement (replaces the paper's Section 5.3).** Let \(D>0\) be squarefree, \(\mathcal O=\mathbb Z[\sqrt{-D}]\), \(G=\operatorname{Pic}(\mathcal O)\), \(G[2]\) its 2-torsion, and \(q=|G|/|G[2]|\). The primitive odd-height solutions of \(a^2+Db^2=c^2\) correspond to split-only ideals \(\mathfrak a\) with \([\mathfrak a]\in G[2]\), and their Dirichlet series is
\[
S_D^{(\mathrm{odd})}(s)=\frac{w_D}{q}\sum_{\chi\in(G/G[2])^\vee}A_\chi(s)
=\frac{w_D}{h}\sum_{\chi\in G^\vee}\left(\sum_{a\in G[2]}\chi(a)\right)A_\chi(s),
\]
with \(A_\chi\) the split-only twisted Euler product (and with the conductor-2 even-height sector separate when \(D\equiv3\pmod4\)). Consequences: (i) the untwisted total sees only characters of \(G/G[2]\), not all of \(G^\vee\); (ii) for \(G=C_2\) (\(D=5,6,10,13,15\)) it sees only the trivial character and equals \(w_DA_1\); (iii) individual nonprincipal class characters are recovered only from **class-indexed** series \(T_a(s)=\sum_{[\mathfrak a]=a}N\mathfrak a^{-s}\) by Fourier inversion over \(G\); for \(h=2\), \(T_1-T_g=A_{\chi_g}\), a real genus Hecke \(L\)-function times explicit local corrections, with no \(s=1\) pole; (iv) there is no theorem that primitive solutions partition into \(h\) disconnected geometric trees, and \(D=5\) explicitly fails all natural tree/component interpretations tested here.

## 5. Limitations

All coefficient checks are exact finite checks (\(c\le1000\) for \(D=5\), \(c\le500\) for the comparison discriminants); class groups are computed by pure-Python Gauss reduction, not PARI. The matrix search covers entries \(\le25\) (and was spot-checked to bound \(40\) for positive-cone matrices, with the same 8 matrices), so "no finite-root tree" is computational evidence for natural small generators, not a general nonexistence theorem for arbitrary exotic infinite generating sets. The full signed connectivity check is within the cutoff \(c\le1000\); paths between arbitrary solutions could leave the cutoff, although the algebraic class-mixing matrices give explicit direct links between the two ideal classes. The \(D=15\) even-height sector is only noted, not re-derived here; Round 24 treats its conductor-2 structure. No Lean files were modified.
