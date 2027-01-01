# Round 27 — Investigation 3: Tunnell's theorem, congruent-number ranks, and why character-twisted quadruple shells do not predict them
**Date:** 2026-12-31 (round 27, Investigation 3). **Script:** `../experiments/pythagorean_zeta_round27_bsd.py`.
**Output:** `../experiments/output_round27_bsd.txt` (exit 0, ~24 s, PARI stack 256 MB).
**Read first:** `plan.md` Investigation 3, `latest-paper.tex`, `../round24/pythagorean-quads.md`, `../round25/hurwitz-waldspurger-audit.md`, `../round26/frontier2-harmonic-quads.md`.
**Scope:** exact enumeration, PARI/GP analytic/algebraic ranks, half-integral weight forms, and a controlled falsification of the quadruple-shell rank claim. `~/lean` was never modified.

## 0. Verdict in one box
1. **Exact Tunnell theorem (verified).** For squarefree \(n\ge1\), set
\(A_n=\#\{(x,y,z)\in\mathbb Z^3:n=2x^2+y^2+32z^2\}\), \(B_n=\#\{n=2x^2+y^2+8z^2\}\),
\(C_n=\#\{n=8x^2+2y^2+64z^2\}\), \(D_n=\#\{n=8x^2+2y^2+16z^2\}\). For odd \(n\), congruence implies
\(2A_n=B_n\); for even \(n\), it implies \(2C_n=D_n\); the converses hold under BSD for
\(E_n:y^2=x^3-n^2x\). Equivalently (Tunnell–Waldspurger), \(B_n-2A_n\) (odd) or \(D_n-2C_n\) (even)
vanishes iff \(L(E_n,1)=0\). These are counts for diagonal **ternary quadratic forms**, hence weight-\(3/2\) theta series, not the four-variable cone \(a^2+b^2+c^2=d^2\).
2. **Rank verification, squarefree \(n\le2000\) (1215 values).** Tunnell equality matches
\(\operatorname{ord}_{s=1}L(E_n,s)\ge1\) (`ellanalyticrank`) for **all 1215** values (0 mismatches).
Rank distribution: \(496\) rank \(0\), \(612\) rank \(1\), \(106\) rank \(2\), \(1\) rank \(3\) (\(n=1254\)). For squarefree \(n\le600\) (`ellrank`, 366 curves), no curve with analytic rank \(\ge1\)
has 2-descent lower bound \(r_1=0\); the only ambiguities are eight rank-\(0\) curves with
\(r_1=0<r_2=2\).
3. **Tunnell forms are weight-\(3/2\) cusp forms, not \(Z^3\) quadruple shells.** \(B_n-2A_n\) on odd
\(n\) (zero on even \(n\)) lies in \(S_{3/2}(\Gamma_0(128),1)\); its Shimura lift is \(-2\) times the
unique weight-\(2\) level-\(32\) newform of \(E_1:y^2=x^3-x\) (checked to \(n\le30\), max difference
\(0\)). For squarefree even \(n=2m\) (\(m\) odd), the odd-\(m\) coefficients \(D_{2m}-2C_{2m}\) lie in
\(S_{3/2}(128,\chi_2)\), \(\chi_2=(2/\cdot)\). By contrast \(\theta_{Z^3}=\theta_3^3=\sum r_3(n)q^n\)
is weight-\(3/2\) **Eisenstein** on \(\Gamma_0(4)\), with weight-\(2\) Eisenstein Shimura lift
\(\theta_{\mathcal H}/4\) (Round 25).
4. **Character-twisted/harmonic/octant quadruple shells are falsified.** On \(a^2+b^2+c^2=d^2\),
\(d\le200\) (122 squarefree \(d\)), 55 natural sums were tested (degree \(k=0,1,2\), full shell,
positive octant, primitive shell, \(\chi_{-4}\) and \(\chi_8\) twists). **37 vanish identically** (hence
at rank \(0\)), and **every one of the 18 nonzero candidates has at least 64 mismatches out of 122**.
Explicit counterexample: full \(\chi_8(x)\) -twist is \(0\) at \(n=2\) (rank \(0\)), \(-10\) at \(n=5\)
(rank \(1\)), \(82\) at \(n=41\) (rank \(2\)).
5. **No salvage identity to BSD via quadruple shells.** Linear-algebra search over
\(A_n,B_n,C_n,D_n,r_3(n),r_3(n/2),r_3(n/4)\) for \(n\le300\) has rank \(7\) (no relation). Their theta
series belong to different lattices and levels; \(\theta_{Z^3}\) is Eisenstein and its square-index
height series has denominator \(L(s,\chi_{-4})\) (class-number side). The exact bridge to congruent
numbers is only through Tunnell's weight-\(3/2\) cusp forms and their weight-\(2\) Shimura lift.
**Hypothesis 3 is false as stated; corrected version in §5.**

## 1. Exact Tunnell facts and conventions
The standard statement (Tunnell 1983; Wikipedia; arXiv:2104.06732) uses exactly the forms above. Two
conventions matter and were checked numerically before any comparison:
- The odd condition is \(2A_n=B_n\) (not \(A_n=B_n\)), i.e. vanishing of \(B_n-2A_n\).
- The even condition requires the **separate** pair \(C_n,D_n\): \(2C_n=D_n\), i.e. vanishing of
\(D_n-2C_n\). `plan.md` mentions only \(2x^2+y^2+8z^2\) vs \(2x^2+y^2+32z^2\); for even \(n\) the
correct forms are \(8x^2+2y^2+16z^2\) vs \(8x^2+2y^2+64z^2\) (equivalently \(x^2+4y^2+8z^2\) vs
\(x^2+4y^2+32z^2\) at \(n/2\)).

**Theta-series interpretation.** Each count is a coefficient of the theta series of a diagonal ternary
lattice: \(\theta_{2x^2+y^2+32z^2}\), \(\theta_{2x^2+y^2+8z^2}\), \(\theta_{8x^2+2y^2+64z^2}\),
\(\theta_{8x^2+2y^2+16z^2}\). Each is a weight-\(3/2\) theta series on a congruence subgroup. Tunnell's
theorem says the relevant **cusp combination** is a weight-\(3/2\) cusp form: the odd part is in
\(S_{3/2}(\Gamma_0(128),1)\) and the even-squarefree part in \(S_{3/2}(\Gamma_0(128),\chi_2)\),
equivalently \(\chi_8=(2/\cdot)\) mod \(8\). PARI/GP `mfinit` confirms both spaces have dimension \(3\).

**Exact Waldspurger relation verified.** Let
\(\Omega_E=L(E_1,1)=\Gamma(1/4)^2/(8\sqrt{2\pi})=0.655514388573030\ldots\) be the period of
\(E_1:y^2=x^3-x\). For squarefree \(n\) with root number \(+1\) (\(n\equiv1,2,3\pmod8\)) and nonzero
combo, we checked over all \(n\le2000\):
\[L(E_n,1)=\frac{\Omega_E}{4}\frac{(B_n-2A_n)^2}{\sqrt n}\ (n\ \text{odd}),\qquad L(E_n,1)=\frac{\Omega_E}{2}\frac{(D_n-2C_n)^2}{\sqrt n}\ (n\ \text{even}).\]
There are \(330\) odd and \(166\) even nonzero-combo cases up to \(2000\); maximum relative error
against PARI `ellL1` is \(4.44\times10^{-16}\) in both parities. For root number \(-1\) both sides
vanish. The factor \(2\) between parities is the Tunnell normalization, not a BSD parameter.

**Edge cases that must not be overread.** For odd \(n\equiv5,7\pmod8\), both odd forms have no
representations (mod \(8\): \(2x^2+y^2\equiv1,3\)), so \(A_n=B_n=0\) (409 values up to 2000). For even
\(n\equiv6\pmod8\), \(n=2m\) with \(m\equiv3\pmod4\), and \(4x^2+y^2+8z^2=m\) is impossible mod \(4\),
so \(C_n=D_n=0\) (204 values). In all 613 root-number-\(-1\) cases the Tunnell equality is therefore
trivial \(0=0\), while analytic rank is automatically odd \(\ge1\). The nontrivial content is in
\(n\equiv1,2,3\pmod8\) (root number \(+1\)), where Tunnell detects even analytic rank \(\ge2\).
Whenever equality holds it only asserts \(L(E_n,1)=0\) /rank \(\ge1\), not the exact rank: e.g.
\(n=1254\) has analytic rank \(3\) and combo \(0\).

## 2. Computations: counts vs analytic and algebraic ranks
Counts were obtained by exact diagonal ternary enumeration (`counts_diag`) with sign multiplicities,
for \(n\le2000\), and cross-checked against ranks.
- **Squarefree \(n\le2000\):** 1215 values. Comparing \(2A_n=B_n\) (odd) / \(2C_n=D_n\) (even) with
`ellanalyticrank(E_n)>=1` gave **0 mismatches**.
- **Rank distribution:** \((r=0,1,2,3)=(496,612,106,1)\). First rank-\(\ge2\) values:
\(34,41,65,137,138,145,154,161,194,210,\ldots\). Rank \(3\): \(1254\).
- **Root numbers:** +1 for \(n\equiv1,2,3\pmod8\), -1 for \(n\equiv5,6,7\pmod8\) (checked all 1215); 613
with root number \(-1\), 602 with \(+1\).
- **Algebraic ranks (`ellrank`) for squarefree \(n\le600\) (366 curves):** no mismatch between analytic
rank \(\ge1\) and the 2-descent lower bound \(r_1\ge1\). Eight rank-\(0\) curves have ambiguous
2-descent (\(r_1=0<r_2=2\)): \(113,337,409,482,521,569,577,593\). They have analytic rank \(0\)
(Tunnell equality fails) and are 2-Selmer/Sha ambiguities, not Tunnell/BSD conflicts. No curve with
analytic rank \(\ge1\) has \(r_1=0\) in this range.
- **Small sanity table** (full table in output; combo \(=B_n-2A_n\) for odd \(n\), \(D_n-2C_n\) for even
\(n\)):

\[
\begin{array}{c|cccc|c|c}
n&A_n&B_n&C_n&D_n&\text{combo}&\text{analytic rank}\\ \hline 1&2&2&0&0&-2&0\\ 2&2&2&2&2&-2&0\\
3&4&4&0&0&-4&0\\ 5&0&0&0&0&0&1\\ 6&4&4&0&0&0&1\\ 7&0&0&0&0&0&1\\ 10&0&4&4&4&-4&0\\ 34&8&8&4&8&0&2\\
41&16&32&0&0&0&2 \end{array} \]

## 3. Half-integral weight forms: Tunnell vs \(Z^3\) and quadruples
For homogeneous harmonic \(P_k\) of degree \(k\) on \(\mathbb R^3\),
\(\theta_{P_k}(\tau)=\sum_{v\in\mathbb Z^3}P_k(v)q^{|v|^2}\in M_{k+3/2}(\Gamma_0(4))\) (standard theta
multiplier), cusp for \(k>0\) when nonzero. For \(k=0\), \(\theta_{Z^3}=\theta_3^3=\sum r_3(n)q^n\) is
weight-\(3/2\) **Eisenstein** on \(\Gamma_0(4)\) (Round 25): \(\dim M_{3/2}(\Gamma_0(4))=1\),
\(\dim S_{3/2}(\Gamma_0(4))=0\). Its Shimura lift is weight-\(2\) Eisenstein:
\[S_1(\theta_{Z^3})=\frac14\theta_{\mathcal H}=\frac1{16}+\sum_{n\ge1}\frac32\sigma_1^{\mathrm{odd}}(n)q^n,\qquad A_1(n)=6\sigma_1^{\mathrm{odd}}(n).\]
For general \(k\), weight \(k+3/2\) lifts to weight \(2k+2\) (Round 26): \(k=0\to2\), \(1\to4\),
\(2\to6\), \(3\to8\), \(4\to10\). Degree \(1,2\) harmonic sums cannot lift to a weight-\(2\) elliptic
curve.

By contrast Tunnell's forms are **not** harmonic theta series of \(Z^3\). They are theta series of
different diagonal ternary lattices \(\operatorname{diag}(2,1,8)\), \(\operatorname{diag}(2,1,32)\),
\(\operatorname{diag}(8,2,16)\), \(\operatorname{diag}(8,2,64)\). Numerically:
-\(g_{\mathrm{odd}}(q)=\sum_{n\ \mathrm{odd}}(B_n-2A_n)q^n\) fits \(S_{3/2}(\Gamma_0(128),1)\): PARI
basis coefficients \([-2,-4,-2]\) on the first \(200\) coefficients (Sturm range \(\approx16\)).
-\(D_{2m}-2C_{2m}\) for odd \(m\) fits \(S_{3/2}(\Gamma_0(128),\chi_2)\) with coefficients \([-2,0,-4]\)
on odd coefficients \(m\le199\).

For the odd Tunnell form the Shimura lift was verified explicitly:
\[S(g_{\mathrm{odd}})(n)=\sum_{d\mid n}\chi_{-4}(d)\,g_{\mathrm{odd}}\!\left(\frac{n^2}{d^2}\right)=-2\,a_{E_1}(n),\qquad n\le30,\]
where \(\sum a_{E_1}(n)q^n=q-2q^5-3q^9+6q^{13}+2q^{17}-\cdots\) is the unique normalized weight-\(2\)
level-\(32\) newform attached to \(E_1:y^2=x^3-x\). Max difference \(0\).

**Why the quadruple equation differs.** \(a^2+b^2+c^2=d^2\) is four-variable as a Diophantine equation,
but its height-shell sums are coefficients at **square indices** \(n=d^2\) of a three-variable theta
series: \(\sum_{d\ge1}(\sum_{a^2+b^2+c^2=d^2}f(a,b,c))d^{-s}\) samples
\(\sum_{a,b,c\in\mathbb Z^3}f(a,b,c)q^{a^2+b^2+c^2}\) at \(n=d^2\). For \(f=1\), Round 24 proved
\(r_3(d^2)=6f(d)\) (\(f\) multiplicative) and
\[F(s)=\sum_{d\ge1}r_3(d^2)d^{-s}=6\zeta(s-1)\zeta(s)\frac{1-2^{1-s}}{L(s,\chi_{-4})},\qquad Z(s)=6\zeta(s-1)\frac{1-2^{1-s}}{L(s,\chi_{-4})}.\]
The denominator \(L(s,\chi_{-4})=\beta(s)\) is a weight-\(1\) Dirichlet \(L\) -function of an odd
character (Gaussian class-number side), not an elliptic curve \(L\) -function. The index \(d^2\) is a
nonfundamental discriminant; Waldspurger requires fundamental/squarefree discriminants and a weight-\(3/2\) **cusp** form. Tunnell's forms live at level \(128\) with a cusp component lifting to a weight-\(2\) elliptic newform; \(\theta_{Z^3}\) lives at level \(4\), is Eisenstein, and its square-index
specialization collapses to class-number/Dirichlet-\(L\) data.

## 4. Controlled falsification of character-twisted/harmonic shell sums
For \(d\le200\) (122 squarefree values) we enumerated every tuple of
\(S_d=\{(a,b,c)\in\mathbb Z^3:a^2+b^2+c^2=d^2\}\) and evaluated 55 sums: degree \(k=0,1,2\), full shell,
strict positive octant (\(a,b,c>0\), all ordered), primitive shell (\(\gcd(a,b,c)=1\)), with twists
by \(\chi_{-4}\) (odd mod \(4\)) and \(\chi_8=(2/\cdot)\) (even mod \(8\)) on coordinates/products,
multiplied by harmonic weights \(x\), \(x^2-y^2\), \(xy\).

**Result summary (out of 122 squarefree \(d\)):**

| class | count | mismatch behavior |
|---|---:|---|
| identically zero for all \(d\) | 37 | vanish at rank 0 (false) |
| nonzero | 18 | at least 64/122 mismatches each |

The best nonzero candidates still fail massively: `full_chi8x`, `full_chi8x_P2_diff`, and
`full_chi4x_P1_x` each have 16 false vanishes at rank \(0\) and 48 false nonzeros at rank \(\ge1\).
Octant \(\chi_8(x)\) variants have 17+47 mismatches; octant counts/harmonics have 3+72; full count
\(r_3(d^2)\) has 73 false nonzeros (it vanishes nowhere); primitive count has 16+48.

**Explicit counterexamples to “vanish iff \(\operatorname{rank}(E_n)\ge1\)”:**
1. **Full \(\chi_8(x)\) twist, degree 0:** \(0\) at \(n=2\) (rank \(0\), false vanish); \(-10\) at
\(n=5\) (rank \(1\), nonzero); \(82\) at \(n=41\) (rank \(2\), nonzero).
2. **Untwisted full degree-\(k\) harmonic sums, \(k=1,2\):** identically \(0\) for every \(d\)
(octahedral \(O_h\) invariance), e.g. \(P_1=x\) and \(P_2=x^2-y^2\) vanish at \(n=1\) (rank \(0\)).
3. **Strict positive octant count:** \(0\) at \(n=1\) (rank \(0\)), but \(3\) at \(n=6\) (rank \(1\));
octant degree-\(1\) harmonic \(\sum x\) is \(10\ne0\) at \(n=6\).
4. **Octant \(\chi_{-4}(x)\):** \(0\) at \(n=1\) (rank \(0\)), \(1\) at \(n=3\) (rank \(0\)), \(0\) at
\(n=6\) (rank \(1\)) — neither direction survives.
5. **Primitive shell count \(P(d)\):** \(0\) at \(n=2\) (rank \(0\)) and \(n=6\) (rank \(1\)), but
\(6\ne0\) at \(n=1\) (rank \(0\)).

Representative values (rank1 = analytic rank \(\ge1\); full table in output):

| \(d\) | rank1 | full count | full \(\chi_8(x)\) | full \(\chi_8(x)(x^2-y^2)\) | oct count | oct \(\sum x\) | oct \(\sum xy\) | oct \(\chi_4(x)\) |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | F | 6 | 2 | 2 | 0 | 0 | 0 | 0 |
| 2 | F | 6 | 0 | 0 | 0 | 0 | 0 | 0 |
| 3 | F | 30 | 6 | -42 | 3 | 5 | 8 | 1 |
| 5 | T | 30 | -10 | -58 | 0 | 0 | 0 | 0 |
| 6 | T | 30 | 0 | 0 | 3 | 10 | 32 | 0 |
| 7 | T | 54 | -14 | 274 | 6 | 22 | 72 | -2 |
| 34 | T | 102 | 0 | 0 | 9 | 166 | 2880 | 0 |
| 41 | T | 246 | 82 | 31090 | 27 | 567 | 10416 | -1 |
| 42 | F | 270 | 0 | 0 | 33 | 714 | 13568 | 0 |

**Structural reasons (not numerical accidents):**
- Full shells are invariant under sign flips and coordinate permutations. Untwisted degree-\(1,2\)
harmonic sums vanish identically for every \(d\) (\(O_h\) symmetry); square shells see only the \(O_h\)
-average of \(P_k\).
-\(\chi_{-4}\) is odd under \(m\mapsto-m\); any full-shell twist by an odd number of \(\chi_{-4}\)
factors vanishes identically.
- For **even \(d\) **, every shell coordinate \(a,b,c\) is even (since \(a^2+b^2+c^2=d^2\equiv0\pmod4\)
forces all three even). Hence every \(\chi_{-4}\) or \(\chi_8\) twist vanishes identically on every
even-height shell, regardless of rank. This mixes rank-\(0\) \(n=2,10,42\) with rank-\(1\)
\(n=6,14,22,30\) and rank-\(2\) \(n=34\).
- For **odd \(d\) **, exactly one of \(a,b,c\) is odd; therefore \(\chi_{-4}(abc)=\chi_8(abc)=0\) on
every tuple, and only single-coordinate twists survive.

## 5. Salvage: exact identities that hold and the corrected hypothesis
**Exact relation search.** For \(n\le300\), the matrix of columns
\([A_n,B_n,C_n,D_n,r_3(n),r_3(n/2),r_3(n/4)]\) has rank \(7\) of \(7\) columns and zero nullspace. Thus
there is **no constant linear identity** between Tunnell's ternary theta coefficients and the \(Z^3\)
theta coefficients (or their 2-,4-dilations): their theta series come from non-isometric lattices with
different levels and characters.

**Genuine exact identities that do hold (the real bridge):**
1. \(g_{\mathrm{odd}}=\sum_{n\ \mathrm{odd}}(B_n-2A_n)q^n\in S_{3/2}(\Gamma_0(128),1)\).
2. Its Shimura lift is exactly \(-2\) times the weight-\(2\) level-\(32\) newform \(f_{32}\) of
\(E_1:y^2=x^3-x\); hence for squarefree odd \(n\), \(B_n-2A_n\) controls \(L(E_n,1)\) by Waldspurger
(numerically verified above).
3. The even Tunnell combination's odd-\(m\) coefficients lie in \(S_{3/2}(128,\chi_2)\) and control the
even-\(n\) central values.
4. \(\theta_{Z^3}\) is weight-\(3/2\) Eisenstein on \(\Gamma_0(4)\) and lifts to weight-\(2\)
Eisenstein; the Round-24 zeta has denominator \(L(s,\chi_{-4})\) and samples square indices.
5. What is **false** is the claim that character-twisted quadruple shells \(a^2+b^2+c^2=d^2\) (harmonic
degrees \(k=1,2\), octant restrictions, or the \(2x^2+y^2+8z^2\) vs \(2x^2+y^2+32z^2\) forms) vanish iff
\(\operatorname{rank}E_n\ge1\). The forms side is true only for the true Tunnell cusp combinations at
squarefree fundamental arguments; the quadruple-shell side is falsified by §4.

**Corrected Hypothesis 3.** Replace the quadruple-shell claim by: *Tunnell's weight-\(3/2\) cusp theta
differences (level \(128\), odd and even forms) vanish at squarefree \(n\) iff \(L(E_n,1)=0\); by
Gross–Zagier/Kolyvagin and BSD this predicts \(n\) congruent iff rank \(E_n\ge1\) (with the converse
needing BSD in analytic rank \(\ge2\) cases). Harmonic theta series of the \(Z^3\) lattice have weights
\(k+3/2\) and Shimura lifts of weight \(2k+2\), and their square-index quadruple heights are not Tunnell
coefficients; no BSD/rank statement is supported from them.*

## 6. Caveats and reproduce
- Counts include all signs and coordinate orderings, matching the standard Tunnell statement; changing
conventions changes normalizations (the factor \(2\) in \(2A_n=B_n\) and the constants
\(\Omega_E/4,\Omega_E/2\) depend on it).
- The even form statement is asserted at odd \(m\) (the only \(m\) for squarefree \(n=2m\)); at even
\(m\) the raw theta-count sequence also contains an Eisenstein/old component.
- Rank checks used PARI `ellanalyticrank` up to \(2000\) and `ellrank` up to \(600\) (2-descent lower
bounds with the eight listed ambiguities). No GRH assumption is needed for the finite analytic-rank
computations; BSD is only used to interpret analytic rank \(\ge2\) as algebraic rank.
- The quadruple falsification covers 55 natural functions for \(d\le200\); it does not rule out
arbitrarily engineered non-modular functions of the shell, but the parity/symmetry obstructions and the
weight/level mismatch explain why no simple character-harmonic-octant construction can realize Tunnell's
criterion.

**Reproduce:**
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round27_bsd.py > experiments/output_round27_bsd.txt
```
Runtime ~24 s; `~/lean` was read-only and untouched.
