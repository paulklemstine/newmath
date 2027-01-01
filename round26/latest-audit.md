# Round 26 — audit of `round26/latest-paper.tex` and `round26/blueprint.md`

**Date:** 2026-12-31. **Targets:** `round26/latest-paper.tex` (185 lines), `round26/blueprint.md` (23 lines). **Checks:**
`experiments/round26_latest_audit.py` → `experiments/output_round26_latest_audit.txt`; `experiments/round26_lean_audit.sh` →
`experiments/output_round26_lean_audit.txt`. `~/lean` read-only, untouched; all writes under `~/newmath`. **Corrected LaTeX:**
`paper/pythagorean-trees-rational-scaling-audited-v25.tex` (421 lines), identical copy `round26/latest-paper-corrected.tex`.

## 0. Verdict

Core norm-indexed algebra is correct (Dedekind product, primitivity sieve, $D_4$ boundary-ray tree formula, linear/quadratic completions), but
the latest synthesis retains fatal/conceptual errors and overclaims: (1) Corollary 3.2 still drops $\zeta(2s)$; (2) the spectral section claims
$O(\log X)$ zero peaks for raw full-lattice cosine/Perron despite zeros being zeros, not poles; (3) the Hurwitz/quadruple section conflates
$\mathcal H$, $\mathbb Z^4$, and Pythagorean quadruples and asserts a weight- $2$ /Waldspurger/BSD link that does not exist; (4) Theorem 5.2 (
$D=5$) asserts $h_K$ forests, pure $2L(s,\chi_{-4})L(s,\chi_5)$ and “entire”, while the true class-labelled difference has local denominators
and $1/\zeta(2s)$ and the solution graph is connected; (5) $\delta_{AC}\approx0.703$ is unsupported (audited $\delta\approx0.828$, window
$[0.80,0.86]$); (6) triangle area is still attributed to $\mathfrak{su}(3)$ instead of $B_2/C_2$; (7) complexity claims still invoke
3SUM/VP–VNP; (8) the Lean paragraph overstates scope and omits `native_decide` and the `RootSystemHeightZeta.lean` erratum; (9) table rows 1, 2,
5, 7, 8 have wrong singularities. The spectral, BSD/Shimura and forest/entire claims are fatal as written; the rest are fixable. The v25 paper
repairs all of them.

## 1. Fatal / fixable issues in `latest-paper.tex`

### F1. Corollary 3.2 still missing $\zeta(2s)$ (lines 86–92)

Printed: $\zeta(s)=[1+2^{-s}+2(1+2^{-s})\zeta_{\mathcal T,\mathrm{quad}}(s)]/L(s,\chi_{-4})$. Since
$\mathcal Z_{\mathbb Z[i]}=\zeta(2s)\mathcal Z_{\mathrm{prim}}$, $\mathcal Z_{\mathrm{prim}}=4(1+2^{-s})(1+2\zeta_{\mathcal T})$ and
$\zeta_{\mathcal T,\mathrm{quad}}=\zeta(2s)\zeta_{\mathcal T}$,

\[ \zeta(s)=\frac{(1+2^{-s})\bigl(\zeta(2s)+2\zeta_{\mathcal T,\mathrm{quad}}(s)\bigr)}{L(s,\chi_{-4})}=\frac{\mathcal Z_{\mathbb Z[i]}(s)}{4L(s,\chi_{-4})}. \]

The `1` term was not multiplied by $\zeta(2s)$: at $s=2$ the printed quotient is $1.5325891897\ldots$, not $\zeta(2)=1.6449340668\ldots$ (
`output_round26_latest_audit.txt` §0). This is a Gaussian-lattice quotient, not an isolation from the tree alone.

### F2. Spectral section: zeros are not poles (lines 96–112)

`S_raw(t;X)` is the full-lattice partial sum at $u=1/2-it$, whose series $\mathcal Z_{\mathbb Z[i]}(u)=4\zeta(u)L(u,\chi_{-4})$ has only the
pole $u=1$ (residue $\pi$). The algebra $M(t;X)=\Re[\pi X^{1/2+it}/(1/2+it)]=O(X^{1/2}/(1+|t|))$ is correct, but “each zero
$\rho_k=\frac12+i\gamma_k$ produces resonance $O(\log X)$ ” is false: $\rho_k$ are zeros, not poles, so they contribute no residue. Smoothing
cannot create a singularity absent from the analytic continuation; $T(\rho_1)=-1/2$, $\mathcal Z_{\mathbb Z[i]}(\rho_1)=0$. The old $k$ -scaled
series $F(s)=\zeta(s)Z_{\mathcal T}(s)$ also fails: $\zeta(s)$ cancels the $1/\zeta(s)$ poles at zeros, leaving only poles $s=2,1$ in $\Re s>0$,
and its residual approaches smooth $F(1/2-it)$. The genuine detector uses the primitive tree only,
$P_{\mathcal T}(X,t)=\sum_{\mathcal T,\,c\le X^2}c^{-1/4}e^{it\log\sqrt c}$, $R_{\mathcal T}=P_{\mathcal T}-\frac1\pi X^{3/2+it}/(3/2+it)$,
with $Z_{\mathcal T}(s)=\sum c^{-s/2}=T(s/2)$ having simple poles at $\rho$ with residues

\[ C_\rho=\frac{\zeta(\rho/2)L(\rho/2,\chi_{-4})}{2(1+2^{-\rho/2})\zeta'(\rho)} \]

under simplicity/non-cancellation. This gives a finite- $X$ $\overline{C_\rho}\log X$ resonance (6/6 alignment at $X=1000$, Fisher
$p\approx0.0024$; finite observation, not proof). Normalize Perron to $s=1/2-it$ (or $u$); the sign then matches the residue.

### F3. Hurwitz / Lipschitz / quadruples: identities partly right, links false (lines 114–128)

- $\mathcal Z_{\mathcal H}(s)=24(1-2^{1-s})\zeta(s)\zeta(s-1)$ is correct, as are
  $\mathcal Z_{\mathcal H}^{\mathrm{prim}}=\mathcal Z_{\mathcal H}/\zeta(2s)$ and $\operatorname{Res}_{s=2}\mathcal Z_{\mathcal H}=2\pi^2$.
  Also $\theta_{\mathcal H}=2E_2(2z)-E_2(z)=\theta_{D_4}$; $\mathcal H$ is not $E_8$. -
  $\mathcal Z_{\mathbb Z^4}(s)=8(1-2^{2-2s})\zeta(s)\zeta(s-1)$ (Lipschitz order) is correct; residue at $s=2$ is $\pi^2$, primitive series
  $\mathcal Z/\zeta(2s)$. - At $s=1$ both are **removable**, not poles: $1-2^{1-s}$ cancels $\zeta(s)$, with limits $-12\log2$ and
  $-8\log2$. The table row claiming a pole at $s=1$ is wrong. - The weight- $3/2$ /Waldspurger/BSD claim is false. $\theta_3^3$ is weight
  $3/2$ on $\Gamma_0(4)$ with $\dim M_{3/2}=1$, $\dim S_{3/2}=0$: pure Eisenstein, $r_3(n)=12H(4n)$. Its normalized Shimura $t=1$ lift is
  $S_1(\theta_3^3)=\frac14\theta_{\mathcal H}$ (weight- $2$ Eisenstein), with
  $\sum_{d\mid n}\chi_{-4}(d)r_3(n^2/d^2)=6\sigma_1^{\mathrm{odd}}(n)$. - The actual primitive Pythagorean quadruple series is
  $Z_{\mathrm{Pyth}}(s)=6\zeta(s-1)(1-2^{1-s})/\beta(s)$ and $F_{\mathrm{Pyth}}=6\zeta(s-1)\zeta(s)(1-2^{1-s})/\beta(s)$, distinct from
  $\mathcal Z_{\mathcal H},\mathcal Z_{\mathbb Z^4}$; primitive spinor criterion is Gaussian gcd $1$ and $d$ odd; solutions $d\le41$ form
  one connected cyclic graph, no tree. - No BSD/elliptic link: coefficients violate weight- $2$ Ramanujan/Deligne bounds,
  $F_{\mathrm{Pyth}}$ has a pole at $s=2$, and square-index coefficients are nonfundamental Hurwitz class numbers. Harmonic degree $k$ in
  three variables gives weight $k+3/2$; odd $k$ vanishes on symmetric $\mathbb Z^3$, and for $k\ge1$ the Shimura lift has weight $2k+2$
  (weights $6,8,10$ for $k=2,3,4$), never weight $2$.

### F4. Theorem 5.2: false $D=5$ forest, wrong difference, “entire” wrong (lines 129–137)

- Primitive solutions of $a^2+Db^2=c^2$ correspond to split-only ideals in $G[2]$, not all $h_K$ classes; no theorem partitions them into
  $h_K$ forests/trees. The untwisted series sees only characters of $(G/G[2])^\vee$. - For $D=5$, $K=\mathbb Q(\sqrt{-5})$ has
  discriminant $-20$, $h(-20)=2$, $G=C_2=G[2]$, $q=1$, so there is one Euler product

\[ S_5(s)=\frac{2\zeta(s)L(s,\chi_{-20})}{(1+2^{-s})(1+5^{-s})\zeta(2s)}. \]

The two ideal classes are $c\equiv1\pmod4$ (principal, square parametrization) vs $c\equiv3\pmod4$ (nonprincipal, form $[2,2,3]$), but the
positive-cone graph has 83 minimal roots and 9 multi-parent nodes up to $c\le1000$, the 8 positive automorphisms mix the classes, and the full
signed solution set is one connected component. - The correct class-labelled difference is

\[ T_1(s)-T_g(s)=\frac{2L(s,\chi_{-4})L(s,\chi_5)}{(1-2^{-s})(1+5^{-s})\zeta(2s)}=2A_{\chi_g}(s), \]

where $\chi_g$ is the real unramified genus/class Hecke character with $L(s,\chi_g)=L(s,\chi_{-4})L(s,\chi_5)$; $\chi_{-20}$ is a different odd
Dirichlet character already in $S_5$. At $s=1$ the difference is finite/nonzero ($2A_{\chi_g}(1)=0.6850171050\ldots$), so the pole cancels,
but it is **not entire**: $1/\zeta(2s)$ creates poles at zeros of $\zeta(2s)$ (e.g. $s=\rho/2$, checked numerically) and local factors create
poles on $\Re s=0$. Same phenomenon for $D=6,10,13,15$; use the general character formula, not a forest theorem.

### F5. $\delta_{AC}\approx0.703$ vs audited $\delta\approx0.828$ (lines 138–145)

$0.703$ is unsupported. Round 24/25 data give $\delta\approx0.828$ (best $0.827$ – $0.829$; rigorous computer-assisted window $[0.80,0.86]$)
from finite-depth pressure, block-IFS contraction and Collatz/tail bounds. A repository grep finds no $0.703$ in Round 24/25 reports; our check (
`output_round26_latest_audit.txt` §4) recomputes $\{A,C\}^*$ root $\sim0.827$, and tests other two-letter submonoids: $\{A,B\}^*\sim0.710$,
$\{B,C\}^*\sim0.714$ in the same approximation—none equals $0.703$. Thus $0.703$ is not a known alternative quantity in the audited data and
should be replaced by $\delta\approx0.828$ (window $[0.80,0.86]$). Also $A,C$ are parabolic fixing distinct points;
$\langle A,C\rangle=\Gamma_\theta$ is an index- $3$ lattice (conjugate to $\Gamma_0(2)$) whose group limit set is the full circle (dimension $1$
), not a thin/fractal group. Only the semigroup attractor $\Lambda_{AC}$ is a Cantor set, with exact identity $c(w)=4(1+u_w^2)/|F_w'(1/2)|$
giving $\sigma_a=\dim_H\Lambda_{AC}=\delta$. There is no pole at $s=1$; a simple pole at $s=\delta$ is expected, but continuation beyond
$\Re s=\delta$ is unproved (natural obstruction at $\Re s=1/2$).

### F6. Area = $\mathfrak{su}(3)$ still wrong (line 149, table row 8)

$\Delta=mn(m^2-n^2)=dn(d+n)(d+2n)$ with $d=m-n$ is the $B_2/C_2$ positive-root product, not the $A_2=\mathfrak{su}(3)$ cubic $xy(x+y)$. Correct:

\[ Z_\Delta(s)=\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)},\qquad \xi_{B_2}(s)=\sum_{d,n\ge1}[dn(d+n)(d+2n)]^{-s}, \]

abscissa $1/2$, main poles $1/2,1/3$, scaled poles $\rho/4$ (non-cancellation; RH gives $\Re=1/8$), local poles $\Re s=0$; special values
$Z_\Delta(2)=1/34$, $Z_\Delta(4)=1437/1859138$, $\xi_{B_2}(2)=\pi^8/302400$. Under $\alpha=1/2$ the abscissa moves to $1$.

### F7. Complexity claims overstate the machine-checked result (line 151)

No reduction from factoring to 3SUM or VP vs VNP exists. The October-2026 Alman–Vassilevska Williams algorithm refutes the old 3SUM hypothesis,
so the conditional statement is vacuous; VP vs VNP is an unrelated algebraic-circuit bridge. What is machine-checked is an unconditional,
**class-restricted** $\sqrt N$ barrier for modular collision/ $r$ -SUM enumeration schemes; GNFS already gives $2^{\tilde O(n^{1/3})}\ll2^{n/2}$
, so this is not a general factoring barrier or attack.

### F8. Lean claims: files exist but scope/axioms wrong (lines 171–177)

Live audit ( `output_round26_lean_audit.txt`):
- `berggren-zeta/BerggrenZeta/BoundaryCorrection.lean` exists (850 lines), no `sorry` / `admit` / `native_decide` /new axiom; live
  `check_axioms.lean` gives `[propext, Classical.choice, Quot.sound]`. It proves the finite $D_4$ coefficient partition and
  `boundary_partition_formal_dirichlet`; it does **not** prove convergence/analytic Dirichlet equality, Dedekind product, or the explicit
  triple bijection. Citing it as “Theorem 3.1” without this scope is too broad. - `berggren-zeta/BerggrenZeta/PerronKernel.lean` exists (91
  lines), clean, standard axioms. It proves only the algebraic identity for $M(t;X)$ and the elementary bound
  $|(\frac12\cos\theta+t\sin\theta)/(\frac14+t^2)|\le4/(1+|t|)$ (hence $|M(t;X)|\le4\pi\sqrt X/(1+|t|)$). It does **not** prove analytic
  Perron's formula, analytic continuation, residue $\pi$, zero resonances, or exponential decay of Gaussian/Mellin kernels. Delete the
  exponential-Mellin-decay claim. - `ClosedForm.lean` exists, clean standard axioms, only the Euler-product identity for $g(n)$; no tree
  bijection, analytic continuation or residue. - `BerggrenHyperbolicGeodesics.lean` is **not** in `BerggrenZeta/`: it lives in
  `lean/catalog-additions/Computation/` (byte-identical copy under `audit-catalog/`, copied from read-only Catalog). It proves
  distance/ring/hypercycle/Pell facts, not zeta/Maass. - `RationalScale/` exists, clean, standard axioms, but formalizes algebraic
  scaling/formal Dirichlet algebra, not analytic functoriality $Z_{H^\alpha}(s)=Z_H(\alpha s)$. `RootSystemHeightZeta.lean` still contains
  the pre-audit transposed non-simply-laced $C_2,G_2,B_2,B_3,C_3$ formulas ( `ERRATA.md`); do not cite those named formulas as true.
  `RationalScale/BoundaryCorrection.lean` does not exist. - `GlnArtin/` exists, clean, 78 checked declarations standard axioms. Hilbert
  fields are existential; `classNumber_quad5_eq_two` / `classNumber_quad23_eq_three` are conditional on `Quad5ClassNumberInputs` /
  `Quad23ClassNumberInputs`; no analytic $L$ -functions or Chebotarev compatibility. - `mzv/Mzv/ShuffleTwoTwo.lean` and copied
  `catalog-additions/Algebra/BerggrenPellComplete.lean` use `native_decide` (3 and 32 occurrences), introducing `Lean.ofReduceBool` /
  `Lean.trustCompiler`; must be disclosed. Weight-12/16 MZV certificates are 90-digit/PSLQ-conditional; only 7/9 weight-16 quotient
  dimensions are new. No analytic, spectral, quadruple, area, or class-number theorem is formally verified by these files.

### F9. Table errors (lines 153–170)

- Row 1 (tree $c^{-s}$): “zeros at $\frac12+i\gamma_k$ ” false ($T(\rho)=-1/2$); missing main pole $s=1$ (res $1/(2\pi)$); poles at
  $\rho/2$ (non-canc.), local $\Re s=0$. - Row 2 (tree $c^{-s/2}$): misses main pole $s=2$ (res $1/\pi$) and local $\Re s=0$; poles at
  nontrivial $\rho$ subject to non-cancellation (on $\Re=1/2$ under RH), not unconditionally. - Row 3 (quadratic multiples): formula right,
  but only parameter-square multiples $(k^2a,k^2b,k^2c)$, not all triples; mention pole $s=1$ and local $\Re s=0$. - Row 4 (Gaussian
  lattice): correct (pole $s=1$, res $\pi$; zeros of $\zeta$ and $L$ are zeros). - Row 5 (twin forest diff. $D=5$): formula wrong/missing
  denominator; “entire” false; no pole at $s=1$ but poles at zeros of $\zeta(2s)$ (e.g. $\rho/2$) and local $\Re s=0$; not two forests;
  zeros of $L$ not guaranteed on $\Re s=1/2$ without GRH. - Row 6 (parabolic $\{A,C\}^*$): abscissa $0.703$ wrong; use $\delta\approx0.828$
  (window $[0.80,0.86]$); no pole at $s=1$; expected simple pole at $s=\delta$, continuation unproved. - Row 7 (Hurwitz quadruples):
  conflates $\mathcal H$ (formula given) with Pythagorean quadruples (different $Z_{\mathrm{Pyth}}$); pole at $s=1$ false (removable,
  $-12\log2$); residue $2\pi^2$ at $s=2$ correct for $\mathcal H$. Add Lipschitz/quadruple rows separately. - Row 8 (triangle area):
  $\mathfrak{su}(3)$ false; use $B_2/C_2$, formula $\xi_{B_2}/[(1+2^{-2s})\zeta(4s)]$, abscissa $1/2$; poles $1/2,1/3,\rho/4$.

## 2. Audit of `round26/blueprint.md` frontiers

### Frontier 1 — $D=23$ forests / $S_3$ cusp form: reject as written; redo

- $K=\mathbb Q(\sqrt{-23})$ has maximal-order discriminant $-23$, $h(-23)=3$, forms $[1,1,6],[2,\pm1,3]$. But $a^2+23b^2=c^2$ corresponds
  to $\mathcal O=\mathbb Z[\sqrt{-23}]$ of discriminant $-92$ (also $h=3$, group $C_3$), whose reduced forms are $[1,0,23],[3,\pm2,8]$,
  not the blueprint's $Q_1,Q_2,Q_3$. Forms and norm-form order are mismatched. - $G=C_3$ has $G[2]=\{1\}$; there are no three $h(-D)$
  forests. The untwisted total already sees all three characters of $G^\vee$; a signed combination of class solution series is not
  automatically $2L(s,\eta\eta_{23})$. At best class-labelled Fourier inversion yields the Hecke/Artin $L$ -function times explicit local
  factors at $2$, $23$ and $1/\zeta(2s)$. The form $\eta(\tau)\eta(23\tau)$ ($q-q^2-q^3+q^6+q^8-\cdots$) is the expected weight- $1$
  dihedral $S_3$ form, but the claimed construction is unsupported and mis-specified. - “Mellin-cosine detector... without pole
  subtraction”: zeros of an $L$ -function are zeros, not poles, so a raw Perron cosine partial sum of $L(s,f)$ will not give logarithmic
  peaks at zeros either. One needs $-L'/L$ (log weight) or a smoothed explicit formula. - Verdict: replace by an honest test of
  class-labelled series for the correct order discriminant $-92$, with local factors, and drop the “without pole subtraction” premise.

### Frontier 2 — harmonic-weighted quadruples → BSD: false core; reject BSD part

- Spherical/harmonic theta series of degree $k$ on $\mathbb Z^3$ has weight $k+3/2$; odd $k$ vanishes on symmetric $\mathbb Z^3$, and the
  Shimura lift has weight $2k+2$ (so $k=2,3,4$ give weights $6,8,10$), not weight $2$. Only $k=0$ gives weight $3/2$, and at level $4$ it
  is pure Eisenstein ($\dim S_{3/2}=0$). No elliptic central values, BSD rank or newform levels $11,14,15,32$ follow. - Weighting
  primitive quadruples is not a naive theta series: primitivity is the Gaussian-gcd/ $d$ -odd spinor condition; the unweighted series is the
  Eisenstein/class-number $Z_{\mathrm{Pyth}}$ with $\beta(s)$ denominator. - “Rational scaling $\alpha$ to central point $1/2$ ” is a
  reparametrization of a Dirichlet series, not a weight change or BSD statement. Reject the BSD premise; at most reframe as an exploratory
  higher-weight cusp-form computation with honest weight/level scope.

### Frontier 3 — thin-group gaps / $0.703$ / secondary resonances: correct value and scope

- Replace $\delta_{AC}\approx0.703$ by $\delta\approx0.828$ (window $[0.80,0.86]$); $0.703$ is not supported (see F5). -
  $\langle A,C\rangle=\Gamma_\theta$ is a non-uniform lattice, not a thin group; its group limit set is the full circle (dimension $1$).
  Only the semigroup $\{A,C\}^*$ has a Cantor attractor; the height abscissa equals its Hausdorff dimension via the exact derivative
  identity. “Secondary poles in $0<\Re s<\delta$ ” and a “spectral gap” are not established: the transfer operator is non-compact at
  parabolic endpoints, continuation beyond $\Re s=\delta$ is unproved, and a natural obstruction sits at $\Re s=1/2$. Chebyshev collocation
  on $[0,1]$ gives spurious near- $\pm1$ eigenvalues from parabolic endpoints (Round 25); use a uniformly contracting block IFS or rigorous
  pressure bounds. Keep phase-diagram exploration only as finite-depth numerics.

### Frontier 4 — $E_8$, $E_8\oplus E_8$, Leech vs $E_8^3$, Ramanujan $\Delta$: mostly true

- E8 theta is $E_4=1+240\sum\sigma_3(n)q^n$ (height $n=|v|^2/2$), so $Z_{E_8}(s)=240\zeta(s)\zeta(s-3)$ and
  $Z_{E_8}^{\mathrm{prim}}=Z_{E_8}/\zeta(2s)$ are correct at coefficient level (check $a_4=17520$, primitive $b_4=17280$). - In 16D,
  $E_8\oplus E_8$ and $D_{16}^+$ have equal theta series since $M_8(SL_2(\mathbb Z))$ is one-dimensional ($E_4^2$); their difference is
  zero and isolates no cusp form. - In 24D, every Niemeier theta lies in $\mathbb C E_{12}\oplus\mathbb C\Delta$; any difference of two
  normalized theta series is a multiple of $\Delta$. In particular
  $\theta_{\mathrm{Leech}}-\theta_{E_8^{\oplus3}}=E_4^3-720\Delta=-720\Delta$ exactly, recovering $\tau(n)=1,-24,252,-1472,\ldots$ in
  $\Delta=q\prod(1-q^n)^{24}$ (checked in `output_round26_latest_audit.txt` §5). Note the factor $-720$ and normalization. -
  Ramanujan–Petersson $|\tau(p)|\le2p^{11/2}$ is Deligne's theorem; finite tests are not a proof. Also $\theta_{\mathcal H}=\theta_{D_4}$,
  not $E_8$; $E_8$ arises from the octonion/Cayley order. Verdict: keep Frontier 4 with these corrections and honest scope.

### Frontier 5 — new Lean files: false twin-forest theorem; fix submonoid bound

- `ParabolicSubmonoid.lean`: proving $\sigma_a(\{A,C\}^*)<1$ via finite-depth contraction sums at rational $\sigma_0\in(0.71,0.95)$ cannot
  use any $\sigma_0\le\delta\approx0.828$; an upper-bound certificate needs $\sigma_0>\delta$ (e.g. rational in $(0.83,0.95)$) plus a
  rigorous IFS/block-IFS/Collatz tail argument, not just a fixed-depth sum (parabolic tails are slow and the endpoint operator is
  non-compact). Round 25's window $[0.80,0.86]$ is computer-assisted, not yet Lean-formalized. - `TwinForestD5.lean` as stated would
  formalize a false theorem: no twin forests exist, and $Z_{F_1}-Z_{F_2}$ is not $2L(s,\chi_{-4})L(s,\chi_5)$ but the class-labelled
  difference with denominator $(1-2^{-s})(1+5^{-s})\zeta(2s)$, which is not entire. Replace by a coefficient-level formalization of the
  character formula/class-labelled identity with explicit local factors, or omit analytic Dirichlet-series claims until those definitions
  exist in Lean.

## 3. Corrections and artifacts

- Corrected LaTeX: `paper/pythagorean-trees-rational-scaling-audited-v25.tex` and `round26/latest-paper-corrected.tex` (identical, 421 lines).
  It contains: corrected Corollary 3.2; correct spectral failure/primitive detector; separated Hurwitz/Lipschitz/quadruple identities and
  no-BSD scope; corrected $D=5$ class-labelled difference and general $G[2]$ formula; corrected $\delta\approx0.828$ and group-vs-semigroup
  statement; $B_2/C_2$ area quotient; class-restricted factoring barrier; corrected Lean scope; rebuilt table; no fabricated references. -
  Audit script/output: `experiments/round26_latest_audit.py`, `experiments/output_round26_latest_audit.txt`; Lean audit:
  `experiments/round26_lean_audit.sh`, `experiments/output_round26_lean_audit.txt`. - Note: the earlier Round-25 corrected paper
  inadvertently printed an extra `/N` in the equivalent expression for `S_raw`; `v25` writes `S_raw = Re sum r_2(N) N^{-1/2+it}`
  consistently with the pole term. - Overall verdict: core algebra is sound and worth preserving; the spectral, BSD/Shimura, forest/entire,
  $0.703$, $\mathfrak{su}(3)$ area, complexity and Lean-overclaim statements must be corrected as above. Blueprint Frontiers 1, 2, 3 and 5
  contain false premises or unsupported claims and need the revisions described; Frontier 4 is essentially sound with normalization/scope
  corrections.
