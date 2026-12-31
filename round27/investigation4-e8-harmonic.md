# Round 27 — Investigation 4: Explicit W(E8)-Invariant Degree-8 Harmonic P8 and Direct 8D Extraction of Ramanujan Δ

**Date:** 2026-12-31 (round 27). **Script:** `../experiments/pythagorean_zeta_round27_e8_harmonic.py`.
**Output:** `../experiments/output_round27_e8_harmonic.txt` (exit 0, 6.3 s).
**Scope:** exact rational/integer arithmetic throughout; no floating point in any identity or shell sum.
`~/lean` was read-only and never modified; all new files live under `~/newmath`.

## 0. Verdict in one box

1. **Explicit P8 (exact construction).** With the 240 standard E8 roots
   \(R=\{\pm e_i\pm e_j\ (i<j)\}\cup\{\tfrac12(\pm1,\dots,\pm1):\text{even number of }-\}\),
   \(Q(v)=v\cdot v\), and \(S_8(v)=\sum_{r\in R}(r\cdot v)^8\),
   \[
     \boxed{\;P_8(v)=S_8(v)-30\,Q(v)^4\;}
   \]
   is homogeneous degree \(8\), \(W(E_8)\)-invariant, and exactly harmonic. In power sums
   \(p_m=\sum_i x_i^m\), \(e_8=x_1\cdots x_8\),
   \[
     P_8=\tfrac{45}{2}p_2^4-210p_2^2p_4+210p_4^2+336p_2p_6-360p_8+20160e_8.
   \]
   It is the unique \(W(E_8)\)-invariant Euclidean harmonic of degree 8 up to scale.
2. **Exact shell sums.** \(P_8(r)=144\) for every root, so \(c_{P_8}(1)=240\cdot144=34560\). Direct
   coordinate enumeration (full 8-coordinate for \(n\le15\), exact 4+4 meet-in-the-middle for
   \(n\le60\); counts match \(240\sigma_3(n)\)) gives
   \[
     \boxed{\;c_{P_8}(n)=\sum_{v\in E_8,\,(v,v)=2n}P_8(v)=34560\,\tau(n)\;}
     \qquad(n\le60,\ \text{0 mismatches}).
   \]
   First values: \(34560,-829440,8709120,-50872320,166924800,\dots\), ratios
   \(1,-24,252,-1472,4830,\dots\). Plan hypothesis 4 is not falsified.
3. **Dimension theorem (classical, exact consequence).** For homogeneous harmonic \(P_8\) of degree 8
   on even unimodular E8 of rank 8, the weighted theta series is a level-one cusp form of weight
   \(8/2+8=12\):
   \(\theta_{E_8,P_8}\in S_{12}(\mathrm{SL}_2(\mathbb Z))=\mathbb C\Delta\).
   Matching \(q^1\) gives \(\boxed{\theta_{E_8,P_8}=34560\,\Delta}\),
   \(\Delta=q\prod_{n\ge1}(1-q^n)^{24}\).
4. **Relation to Round 26 Leech/E8³ (exact).** Since
   \(\theta_{E_8^3}-\theta_{\Lambda_{24}}=720\Delta\),
   \[
     \boxed{\;c_{P_8}(n)=34560\,\tau(n)=48\bigl(\theta_{E_8^3}(n)-\theta_{\Lambda_{24}}(n)\bigr)\;}
   \]
   exactly for \(n\le60\). Thus a weighted 8D E8 shell sum isolates the same \(\Delta\) as the 24D
   Leech–E8³ difference, with conversion constant \(48=34560/720\).
5. **Novelty (honest).** The degree-8 harmonic E8 theta series being proportional to \(\Delta\) is
   **classical/prior art** (Venkov–de la Harpe–Pache, Pache 2005, Bannai–Miezaki 2008/2010; §5).
   New here is only the clean explicit \(W(E_8)\)-invariant root-power-sum representative, its exact
   coefficients/invariance/harmonicity certificate, direct coordinate shell verification to \(n=60\),
   exact constants \(34560\) and \(48\). No new modular form, L-function, Lehmer proof, or RH progress.

## 1. Root system, invariants, and exact construction of P8

**Root system.** Standard even coordinate model
\(E_8=\{x\in\mathbb Z^8:\sum x_i\in2\mathbb Z\}\cup\{x\in(\mathbb Z+\tfrac12)^8:\sum x_i\in2\mathbb Z\}\).
Roots (norm squared 2): \(112=\binom82\cdot4\) integer \(\pm e_i\pm e_j\), plus \(128\)
half-integer \(\tfrac12(\pm1,\dots,\pm1)\) with even number of minus signs.

**Weyl group check (exact).** Simple roots used:
\(\alpha_1=\tfrac12(1,-1,-1,-1,-1,-1,-1,1)\), \(\alpha_2=e_1+e_2\), \(\alpha_3=-e_1+e_2\),
\(\alpha_4=-e_2+e_3,\dots,\alpha_8=-e_6+e_7\). For each reflection
\(s_\alpha(v)=v-(v\cdot\alpha)\alpha\), exact computation verifies: the 240-root set is permuted,
\(M_\alpha^{T}M_\alpha=I\), and \(P_8(M_\alpha v)=P_8(v)\) on rational tests. Since \(S_8\) is a sum over
a \(W(E_8)\)-stable root set and \(Q\) is orthogonally invariant, \(P_8=S_8-30Q^4\) is \(W(E_8)\)-invariant.
All roots have \(P_8(r)=144\).

**Exact polynomial construction.** Exact multinomial expansion over all 240 roots (331 monomials,
denominators tracking \(2^{-8}\) for half roots) gives
\(S_8=\tfrac{105}{2}p_2^4-210p_2^2p_4+210p_4^2+336p_2p_6-360p_8+20160e_8\).
The script verifies coefficientwise that this equals \(\sum_{r\in R}(r\cdot x)^8\). Since
\(\nabla^2p_m=m(m-1)p_{m-2}\), one has
\(\nabla^2S_8=3360p_2^3\), \(\nabla^2Q^4=112p_2^3\), hence
\(\nabla^2(S_8-30Q^4)=0\) exactly. Monomial-pattern coefficients of \(P_8\):
\[
\begin{array}{c|rrrrrr}
\text{pattern}&(8)&(6,2)&(4,4)&(4,2,2)&(2,2,2,2)&(1^8)\\ \hline
\text{coeff}&-\tfrac32&6&135&-150&540&20160
\end{array}
\]
(\((6,2)\) means every monomial \(x_i^6x_j^2\), \(i\ne j\), coefficient \(6\)). For example
\(P_8(e_1)=-\tfrac32\), and at a root \((1,1,0,\dots,0)\): \(-3+12+135=144\).

**Uniqueness and normalization.** The \(W(E_8)\) invariant ring has generator degrees
\(\{2,8,12,14,18,20,24,30\}\). Degree-8 invariants span \(\{Q^4,S_8\}\) (dim 2); degree-6 invariants
span \(\{Q^3\}\) (dim 1); \(\nabla^2Q^4=112Q^3\ne0\), so \(\nabla^2:I^W_8\to I^W_6\) is surjective and
its kernel is 1-dimensional. Hence \(P_8\) spans the invariant Euclidean harmonics of degree 8.
Normalizations:
\[
\begin{array}{c|c|c}
\text{polynomial}&\text{root value}&\text{weighted theta}\\ \hline
P_8=S_8-30Q^4&144&34560\,\Delta\\
P_8/144&1&240\,\Delta\\
P_8/34560&1/240&\Delta
\end{array}
\]
Only Euclidean harmonicity \(\nabla^2P=0\) is needed for theta modularity; higher polyharmonic conditions
are not required. Thus any \(W(E_8)\)-invariant Euclidean harmonic of degree 8 is a scalar multiple of
\(P_8\).

## 2. Direct E8 shell enumeration and exact tau values

**Enumeration methods (both exact, coordinate-based).**
1. **Full direct 8-coordinate enumeration** for \(n=1,\dots,15\): all integer vectors
   \(x\in\mathbb Z^8\) with even coordinate sum and \(\sum x_i^2=2n\), plus half-integer
   \(v=w/2\), \(w_i\) odd, \(\sum w_i\equiv0\pmod4\), \(\sum w_i^2=8n\). This explicitly visits all
   **3,721,680** E8 vectors with half-norm \(1\le n\le15\) and evaluates \(P_8(v)\) exactly.
2. **Exact 4+4 meet-in-the-middle** for \(n\le60\): split \(v=(a,b)\), \(a,b\in\mathbb Z^4\) or
   \((2\mathbb Z+1)^4/2\); aggregate on 4-tuples the moments
   \(1,p_2,p_2^2,p_2^3,p_2^4,p_4,p_4^2,p_2p_4,p_2^2p_4,p_6,p_2p_6,p_8,e_4\) by partial norm and
   parity/residue mod 4, then convolve with the exact expansion of \(P_8\).

Both counts satisfy \(r_{E_8}(n)=240\sigma_3(n)\) to \(n=60\); the two shell-sum arrays agree exactly for
\(n\le15\). Representative values:
\[
\begin{array}{r|r|r}
n & c_{P_8}(n) & c_{P_8}(n)/34560=\tau(n)\\ \hline
1&34560&1\\
2&-829440&-24\\
3&8709120&252\\
4&-50872320&-1472\\
5&166924800&4830\\
6&-209018880&-6048\\
7&-578672640&-16744\\
8&2919628800&84480\\
9&-3927502080&-113643\\
10&-4006195200&-115920\\
11&18476190720&534612\\
12&-12819824640&-370944\\
13&-19966625280&-577738\\
14&13888143360&401856\\
15&42065049600&1217160
\end{array}
\]
All \(n\le60\) satisfy \(c_{P_8}(n)/c_{P_8}(1)=\tau(n)\) exactly, where \(\tau\) is computed
independently from \(\eta^{24}=q\prod_{m\ge1}(1-q^m)^{24}\). First ratios are
\(1,-24,252,-1472,4830\), passing the round-27 falsification test.

## 3. Modular-form dimension theorem and exact identity

For homogeneous harmonic \(P\) of degree \(k\ge1\) on even unimodular \(L\) of rank 8, Poisson summation
and harmonicity make \(\theta_{L,P}(z)=\sum_{v\in L}P(v)e^{\pi iz(v,v)}\) (with \(q=e^{2\pi iz}\)) a
modular form of weight \(8/2+k=4+k\) for \(\mathrm{SL}_2(\mathbb Z)\). Since \(P(0)=0\), \(k>0\) implies
cusp form. For \(k=8\), weight is 12 and
\(\dim S_{12}(\mathrm{SL}_2(\mathbb Z))=1\), spanned by \(\Delta\). Hence
\(\theta_{E_8,P_8}=c_{P_8}(1)\Delta=34560\Delta\). This is classical harmonic-theta modularity plus
the standard level-one dimension formula; direct enumeration independently verifies all coefficients
through \(n=60\). Equivalently,
\(Z_{E_8,P_8}(s)=\sum_{n\ge1}c_{P_8}(n)n^{-s}=34560\,L(\Delta,s)\) (entire, after standard gamma
factors); this is the same weight-12 Hecke L-function, not a new L-function.

## 4. Exact relation to Round 26 Leech−E8³ identity

Round 26 gives \(\theta_{E_8^3}=E_4^3\), \(\theta_{\Lambda_{24}}=E_4^3-720\Delta\),
\(\theta_{E_8^3}-\theta_{\Lambda_{24}}=720\Delta\), with
\(\theta_{E_8}=E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\). Therefore
\[
\theta_{E_8,P_8}=34560\Delta=48\,(\theta_{E_8^3}-\theta_{\Lambda_{24}}),
\]
coefficientwise
\[
\boxed{\;c_{P_8}(n)=48\bigl(r_{E_8^3}(n)-r_{\Lambda_{24}}(n)\bigr)
=48\cdot720\,\tau(n)=34560\,\tau(n).\;}
\]
The script verifies exactly for \(n\le60\):
\(\theta_{E_8^3}\) starts \(1,720,179280,16954560,396974160,4632858720,\dots\);
\(\theta_{\Lambda_{24}}\) starts \(1,0,196560,16773120,398034000,4629381120,\dots\);
\(r_{E_8^3}(n)-r_{\Lambda_{24}}(n)=720\tau(n)\) and \(c_{P_8}(n)=34560\tau(n)\).

**Interpretation.** The rank-24 route cancels the Eisenstein part between two theta series. The 8D
route isolates the same \(\Delta\) in one weighted E8 theta series: a positive-degree harmonic weight
kills the Eisenstein component automatically. This is a simpler dimensional presentation, but it relies
on the classical harmonic-theta/E8-design mechanism; it is not a new cusp form, not a new proof of
Ramanujan–Petersson or Lehmer, and not a new analytic continuation.

## 5. Literature / prior art and novelty audit

**Classical / prior art (web checked 2026-12-31).**
- **P. de la Harpe, C. Pache, B. Venkov**, *Construction of spherical cubature formulas using
  lattices*, Algebra i Analiz **18** (2006), no. 1, 162–186; transl. St. Petersburg Math. J. **18**
  (2007), no. 1, 119–139: E8 shells, weighted theta series, spherical-design cubature.
- **C. Pache**, *Shells of selfdual lattices viewed as spherical designs*, Internat. J. Algebra Comput.
  **15** (2005), no. 5–6, 1085–1127: shells of E8/self-dual lattices as spherical designs, including the
  degree-8/weight-12 obstruction tied to \(\tau\).
- **E. Bannai, T. Miezaki**, *Toy models for D. H. Lehmer's conjecture*, arXiv:0812.4643; II:
  arXiv:1004.1520: explicitly note that for E8, \(\theta_{\Lambda,P}\) with
  \(P\in\mathrm{Harm}_8(\mathbb R^8)\) is a weight-12 cusp form proportional to \(\Delta\), and
  \(\tau(m)=0\) iff the \(m\)-shell is a spherical 8-design. They use harmonic projections (e.g. of
  \(x_1^8\)); the modular-form conclusion is the same classical mechanism.
- **M. Shi, L. Wang, P. Solé**, *Proof of the Lehmer conjecture on Ramanujan's τ function*,
  arXiv:2503.23498 (March 2025; arXiv notice records a later withdrawal/version update): revisits the
  E8 8-design/Venkov criterion and weighted theta series; not relied on here.
- **Background:** Hecke–Schoeneberg harmonic theta series; for even unimodular \(L\) of rank \(n\),
  \(\theta_{L,P}\in S_{n/2+k}(\mathrm{SL}_2(\mathbb Z))\) for homogeneous harmonic \(P\) of degree
  \(k>0\).

**Exact/new in this round (explicit packaging and verification only).**
1. Explicit \(W(E_8)\)-invariant representative
   \(P_8=\sum_{r\in R}(r\cdot v)^8-30(v\cdot v)^4\) with power-sum and monomial-pattern coefficients.
2. Exact certificate: root-sum expansion, \(\nabla^2P_8=0\), invariance under all eight simple
   reflections, \(P_8(r)=144\), uniqueness up to scale from invariant degrees and kernel dimension.
3. Exact coordinate enumeration to \(n\le15\) (3,721,680 vectors) and 4+4 meet-in-the-middle to
   \(n\le60\), zero mismatches with \(c(n)=34560\tau(n)\) and \(r_{E_8}(n)=240\sigma_3(n)\).
4. Exact normalization \(c(1)=34560\), \(\theta_{E_8,P_8}=34560\Delta\), and
   \(c_{P_8}=48(\theta_{E_8^3}-\theta_{\Lambda_{24}})\) matching Round 26.
5. Clean statement that one weighted 8D E8 shell sum replaces the 24D Leech–E8³ difference for
   isolating \(\Delta\), with all constants explicit.

**Not claimed.** Not a new modular form/L-function/Euler product/analytic continuation; \(\Delta\) and
\(L(\Delta,s)\) are classical. Not a proof of Lehmer's conjecture, Ramanujan–Petersson, or RH. The
degree-8 E8 harmonic theta-series mechanism and \(\Delta\) interpretation are prior art; our explicit
root-power-sum representative is a convenient packaging, not a new theta identity principle.

## 6. Reproduce / files / caveats

```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round27_e8_harmonic.py \
  > experiments/output_round27_e8_harmonic.txt
```
The script uses only Python standard-library exact `int`/`Fraction` arithmetic and runs in ~6.3 s
(exact polynomial construction <1 s, meet-in-middle to \(n=60\) <1 s, full direct enumeration to
\(n=15\) ~4 s, eta/\(E_4^3\)/Leech checks <1 s). All finite identities are exact coefficient checks on
the stated ranges; the modular-form identification uses the classical dimension formula
\(\dim S_{12}=1\) and harmonic theta modularity. `~/lean` was never touched.
