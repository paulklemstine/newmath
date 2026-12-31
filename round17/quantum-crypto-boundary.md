# Round 17 — Cryptographic/factoring, quantum/spectral, and cross-link boundary audit

**Date:** 2026-12-30. **Scope:** rigorous boundary assessment of Round 16 (twisted class-group
inverse, cusp-form quotients/non-cancellation/ERH, Maass–Selberg realization, multiple-Witten,
mean-square, converse polarity) for cryptography/factoring, quantum algorithms, and spectral
physics, plus concrete cross-links/questions. **Files:** script
`../experiments/pythagorean_zeta_round17_boundary.py` → `../experiments/output_round17_boundary.txt`
(2.2 s). All files are under `~/newmath`; `/home/raver1975/lean` was never modified. Theoretical,
defensive analysis only; no real keys, systems, or attack tooling.

## 0. Executive verdict

1. **No cryptographic or factoring break, no new hardness reduction.** The twisted class-group
   inverse theorem is a genuine exact algebraic identity/oracle equivalence between class-indexed
   primitive-pair data and class-group character \(L\)-functions. It runs in the *easy* direction
   once the class group/partial-zeta data are supplied; producing those data is at least as hard
   as point counting (and class-indexed output is exponential in genus \(h\simeq q^g\) in general).
   In genus 1 the untwisted primitive series recovers \(\#E(\mathbb F_q)\) from heights 11/14, an
   explicit oracle reduction to a problem already in deterministic polynomial time by Schoof.
2. **No new class-number/regulator algorithm.** The primitive-element/character identity needs the
   class group and characters as input; its main residue \(12/(\pi\sqrt{|D|})\) (or
   \(12R/(\pi^2\sqrt D)\) in the real-quadratic case) is independent of \(h\). Function-field class
   groups are Jacobians of curves over finite fields, not number-field class groups; their orders
   are computable by Schoof–Pila/p-adic methods in the standard regimes. Nothing here changes
   subexponential number-field class-group/regulator algorithms or their barriers.
3. **Cusp quotients, non-cancellation, and kernel-checked ERH give no new algorithm** for
   \(L\)-function zeros, newform counts, or the Gu–Martin factoring boundary. ERH (family 384) is
   a non-effective zero-location theorem; \(Z_{f,d}=L(s,f)/\zeta(ds)\) involves one fixed
   \(L\)-function, not a newform space or a fast count \(A(k,N),B(k,N)\). The oldspace divisor law
   was re-verified for \(N\le30\); recovering \(B\) from \(A\) still requires divisors/factorization.
4. **No finite-dimensional quantum/statistical model matches \(Z_S(2/3)\), \(N_d\), or
   \(Z_\Delta\) exactly.** The Mayer determinant is an infinite-dimensional Fredholm determinant
   with infinitely many zeros; an \(N\times N\) determinant has finitely many zeros. Small-\(N\)
   truncations converge slowly (error \(1.8\times10^{-5}\) at \(N=20\) for \(Z_S(2/3)\), still
   \(8.6\times10^{-3}\) eigenvalue error at \(N=18\) at the first Maass point). Truncated Witten
   representation sums converge to \(1/34\) but never equal it at finite cutoff. No natural qubit
   Hamiltonian, no efficient block-encoding, and no exponential quantum advantage are known.
5. **Spectral level-statistics do not yield a new independent test from \(d\)-scaling:** the
   unfolded gap sequence of \(\{\gamma_j/d\}\) is identically that of \(\{\gamma_j\}\) (verified,
   max gap difference \(0\)). Four known Maass eigenvalues are far too few for GUE/GOE/Poisson
   discrimination. Cross-correlations with cusp residues are a legitimate open numerical question,
   not an established identity.
6. **Genuine real output to keep:** (i) twisted class-group character identity and its explicit
   inverse on the genus-2 curve; (ii) genus-1 oracle reduction \(P_0\Rightarrow \#E(\mathbb F_q)\);
   (iii) exact finite-prefix reconstruction of the untwisted denominator (BM order 43 from 86
   terms, consistent with R16 denominator degree 42 plus nonproper polynomial part); (iv) exact
   divisor/cancellation statements for cusp quotients and aligned Selberg products (R16); and
   (v) clean no-go/obstruction statements summarized below.

## 1. Claim | status | proof/evidence | ethical/legal note

| Claim | Status | Proof / evidence | Ethical / legal note |
|---|---|---|---|
| Twisted class-group inverse gives a new factoring oracle/reduction | **Negative** | R16 Thm A: \(L_A(x,\chi)=\widehat Q(\chi;x)/\widehat P(\chi;x)|_{x^4\mapsto x}\); verified genus-2 \(C_2\times C_2\) from prefix \(H=18\) (script §2). It recovers \(L\)-functions **given** class-indexed pair data; does not produce class group or factors. | Defensive/theoretical; no key recovery or system attack. |
| Input/output size of primitive pair counts over \(\mathbb F_q\) and curve | **Analyzed** | Curve input \(O(g\log q)\) bits. Untwisted oracle output \(O(H)\) coefficients, bits \(O(H\log q)\). Class-indexed oracle has \(h=C(q,g)\sim q^g\) classes: output \(\Theta(hH)\) entries, exponential in \(g\). Inverse needs \(H=O(g)\) prefix only for fixed class data; direct enumeration costs \(q^{\Theta(H)}\). | Academic complexity analysis only. |
| Genus-1 oracle reduces to \(\#E(\mathbb F_q)\) | **Proved reduction** | Exact formula R16 (3.3); script §1 derives \([x^{11}]P_0=30-3h\) (\(q=3\)), \(130-5h\) (\(q=5\)); \([x^{14}]P_0=78-6h\), \(620-20h\); recovers \(h=4,3,4,5\) exactly. \(O(H)\) rational arithmetic for \(H=14\). | No ECDLP attack; point counting is not key recovery. |
| That reduction breaks factoring/ECC | **Negative** | \(\#E(\mathbb F_q)\) is already deterministic polynomial time by Schoof; PARI `ellcard` returns 61-bit curve order in 0.18 s (script §3). Oracle itself is not efficiently computable without class group/Frobenius data. | No attack on deployed curves; theoretical only. |
| Primitive counts compute class numbers/regulators faster | **Negative** | \(P_K=(w/(h\zeta(2s)))\sum_\chi L_K(s,\chi)\) requires class group chars/units; residue \(12/(\pi\sqrt{|D|})\) (or \(12R/(\pi^2\sqrt D)\)) is \(h\)-independent (R13/R14). Number-field class-group/regulator algorithms are subexponential; no new route. Function fields: Jacobian order via zeta, not number-field hardness. | Theoretical; no factoring algorithm. |
| New exact values/identities are computationally hard to verify | **Negative (easy/small)** | \(Z_\Delta(2)=1/34\), \(P_L(2)=13/4146\), \(P_S(2)=29/4146\), \(S_R(2)=115/1614176\), G2 fractions: exact rational/symbolic checks; curve counts over \(\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{11}\) exhaust in 0.0005 s (script §3). High-precision PSLQ discovery is not a proof, but verifying a stated rational certificate is cheap. | No cryptographic hardness claim; finite checks only. |
| Cusp-form quotient/non-cancellation gives new zero/newform algorithm | **Negative** | \(Z_{f,d}=L(s,f)/\zeta(ds)\) has poles at \(\rho/d\), residue \(L(\rho/d,f)/(d\zeta'(\rho))\) (R16); all 36 tested values nonzero. It concerns one fixed \(L\)-function, not newform spaces. Zero computation (Riemann–Siegel/Turing/Odlyzko–Schönhage) not improved; non-cancellation for all zeros remains open. | No newform-count/factoring break. |
| ERH/GRH kernel verification (family 384) yields algorithmic speedup | **Negative for algorithms; positive theorem** | 384 proves zero location on \(\Re s=1/2\) (R13 audit). It is non-effective: no zero-free region, multiplicity/derivative or quantitative error bound. It does not speed up zero algorithms or newform counts. | Legitimate math formalization; no crypto implication. |
| Gu–Martin newform-count boundary changed | **Unchanged** | Script §4 re-verifies \(A(k,N)=\sum_{M\mid N}\tau(N/M)B(k,M)\) for \(k=2,4\), \(N\le30\) via PARI. `mfdim` is fast once \(N\) is factored (divisor sums), but obtaining \(B(k,N)\) from \(A(k,N)\) needs divisors/factorization; a poly(\(\log N\)) count is Gu–Martin's open problem and would give probabilistic factoring. Cusp quotients add nothing here. | Defensive; do not claim factoring from newform counts. |
| Finite-dimensional model matches \(Z_S(2/3)\), \(N_d\), \(Z_\Delta\) | **No exact model; numerical truncations only** | Script §5: Mayer determinant \(N=1,2,\dots,20\) at \(2/3\): errors \(0.09,1.93,\dots,1.8\times10^{-5}\). \(Z_S\) entire of order 2 with infinitely many zeros; \(\det(I-M^2)\) polynomial of degree \(\le 2N\). Witten partial sums \(m,n\le160\): \(Z_\Delta(2)=1/34-3.35\times10^{-12}\). No finite truncation equals the exact value. | No quantum hardware claim. |
| Encode Maass eigenvalues/residues in QPE / natural qubit Hamiltonian | **No known construction; critical negative** | Mayer \(L_s\) is infinite-dimensional, non-normal; first Maass zero requires \(N\gtrsim18\) for \(10^{-2}\) eigenvalue error and grows with height (Weyl \(N(T)\sim T^2/12\)). Residues need \(Z_S'(w_j)\) and \(\zeta(1+2ir_j)\), not finite spectral data. QPE requires block-encoding of an infinite operator; no efficient construction/advantage. | Avoid hype; no quantum advantage claimed. |
| Finite-dimensional statistical/transfer model partition zeros match | **Ruled out exactly** | Finite transfer matrix partition function/determinant has finitely many zeros; \(Z_S\) has infinite Maass/Selberg zeros; exact equality impossible. Matching one real value \(Z_S(2/3)\) by a low-parameter model is non-identifiable and not evidence. | Theoretical only. |
| Scaled zeros / Maass data give new level-statistics test | **Negative for d-scaling; open for cross-correlations** | Script §6: unfolded gaps of \(\{\gamma_j/4\}\) equal those of \(\{\gamma_j\}\) exactly (max diff 0); first 20 zeros variance 0.0964, finite-sample. Only 4 Maass \(r_j\) values known here; no statistical test. Cross-correlations \(\{\gamma_j/d\}\) vs \(\{r_j/d\}\) vs cusp residues remain open. | No claim beyond finite data. |
| Quantum chaos/spectral identity from aligned products | **Structural identity, not new quantum spectrum** | R16 aligned product \(F_{f,D}=L(s,f)Z_S(Ds)/\zeta(2Ds)\) holomorphic in \(\Re s>0\) with Maass zeros \(1/d\pm2ir_j/d\), simple zero \(2/d\), scaled zeta zeros; divisor calculus, no new finite operator. | Mathematical identity only. |
| Exact zero-sum/converse theorems imply effective RH/algorithm | **Negative** | R16 converse polarity: bound \(\theta<1/8\) forces cancellation \(A(\rho/4)=0\); verified RH only locates poles, \((L_*)\) and non-cancellation remain open. Exact contour formula has \(O_w(X^{-1/6})\) remainder and no effective zero-computation improvement. | No effective RH/factoring claim. |

## 2. Cryptographic/factoring boundary in detail

### 2.1 Precise black-box problems and reductions

**Definition (Untwisted primitive-pair oracle).** `PrimPair(C,H)`: input a smooth projective curve
\(C/\mathbb F_q\) (q odd) with rational point \(\infty\) and genus \(g\), plus height \(H\); output
the integer sequence \(p_h=\#\{(m,n):\deg m>\deg n\ge0,\ \gcd_{\rm ideal}(m,n)=1,\ 3\deg m+\deg n=h\}\)
for \(h\le H\). Output size \(O(H\log q)\) bits. For genus 1, our script shows `PrimPair(E,14)`
determines \(\#E(\mathbb F_q)\) by exact affine formulas (e.g. \(q=3\):
\([x^{11}]P_0=30-3h\), \([x^{14}]P_0=78-6h\)). Thus `PrimPair(E,14)` \(\le_{\rm poly}\) `#E(F_q)`,
but `#E(F_q)` is in P via Schoof, so this is not a hardness result for factoring.

**Definition (Twisted class-indexed oracle).** `ClPair(C,H)`: input \(C,H\) and the class group
\(\mathrm{Cl}=\mathrm{Pic}^0(C)(\mathbb F_q)\), output \(A_n(k)\) (effective divisors of degree \(n\)
away from \(\infty\) in class \(k\)) and \(R_{u,v}(k)\) (coprime pairs in class \(k\)) for \(n,u,v\le H\),
\(k\in\mathrm{Cl}\). Output size \(\Theta(hH)\) entries, \(h=|\mathrm{Cl}|=P_C(1)\asymp q^g\), i.e.
exponential in \(g\) when \(q\) is fixed and \(g\) grows. The inverse computation (Fourier/DFT and
series division) is polynomial in the input/output size; recovering \(L_A(x,\chi)\) needs prefix
\(H=O(g)\) per character (genus 2: \(H=18\) recovers \([1,0,2,-3]\) and \([1,-2,4,-3]\), script §2).
The untwisted series \(P_0\) has only \(O(H)\) coefficients and its rational denominator (degree 42
in the genus-2 example) is reconstructed by Berlekamp–Massey from 86 terms; this recovers the
*multiset* of scaled Frobenius factors generically (R16 Conjecture C), not multiplicities or the
class-group law without class-indexed data.

**Complexity verdict.** (a) If an adversary could compute `PrimPair(C,H)` or `ClPair(C,H)`
efficiently, it would get point counts/Frobenius eigenvalues of curves over finite fields — a
problem solved classically in polynomial time in the usual regimes (Schoof for elliptic curves;
Schoof–Pila for fixed \(g\) and \(\log q\); p-adic/Kedlaya–Harvey type methods for fixed small
\(p\) and growing \(g\)). (b) Producing `PrimPair`/`ClPair` directly is exponential in the height
or in the genus, respectively; computing partial zeta counts analytically requires the class
group and its \(L\)-polynomials as input. (c) No reduction to integer factoring, ECDLP, or hash
inversion is obtained; no number-field class-group/regulator speedup appears. The class-group
ladder/character decomposition is an identity, not an algorithm: the main pole residue is
independent of \(h\), and class-group information sits in finite parts/twists requiring the class
group characters themselves.

## 3. Cusp forms, ERH, and Gu–Martin boundary

1. **Cusp quotient \(Z_{f,d}=L(s,f)/\zeta(ds)\).** R16 proves meromorphic continuation, poles at
   \(\rho/d\) with residue \(L(\rho/d,f)/(d\zeta'(\rho))\), zero at \(1/d\), and
   \(Z_{f,d}(0)=-2L(0,f)\). The smoothed theorem is conditional on vertical growth; unweighted
   exponents remain \(2d/(4d-1)\) or \(1/2\), not sharp \(1/(2d)\). Numerics detect \(\gamma_j/d\)
   peaks to \(d=2,4,6\) (finite range \(N\le10^7\)); all 36 direct \(L(\rho_j/d,f)\) values are
   nonzero. These are statements about one fixed \(L\)-function and do not provide an algorithm
   for zeros (no improvement over Riemann–Siegel/Turing/Odlyzko–Schönhage) or for counting
   newforms.
2. **ERH/GRH (family 384).** Kernel-checked zero location on \(\Re s=1/2\) is genuine but
   non-effective: no zero-free region, multiplicity/derivative control, or error term. It makes
   the smoothed \(O(X^{1/8+\varepsilon})\) theorem unconditional modulo published growth bounds
   (R13), but yields no new zero algorithm, no newform-count algorithm, and no factoring route.
3. **Gu–Martin/newform count boundary.** Script §4 re-verifies the oldspace divisor law
   \(A(k,N)=\sum_{M\mid N}\tau(N/M)B(k,M)\) for \(k=2,4\), \(N\le30\) (PARI `mfdim`). Computing
   \(B(k,N)\) from \(A(k,N)\) requires the divisor set/factorization of \(N\); a
   poly(\(\log N\)) count of \(A(k,N)\) or \(B(k,N)\) remains Gu–Martin's open problem and would
   imply probabilistic factoring. Cusp quotients and non-cancellation do not touch this boundary,
   because they do not access the space of newforms of level \(N\).
4. **Verification hardness.** Small exact values in R15/R16 (e.g. \(Z_\Delta(2)=1/34\),
   \(P_L(2)=13/4146\), \(P_S(2)=29/4146\), \(S_R(2)=115/1614176\), genus-2 character
   \(L\)-polynomials, \(h=4\) curve counts) are easy finite computations; large exact Witten/MZV
   values require symbolic derivation, but verifying a proposed rational identity is cheap. None
   constitutes a cryptographic-hardness instance or reduces to a standard hard problem.

## 4. Quantum/spectral boundary

1. **Maass/Selberg transfer operator.** The rigorous object is the infinite-dimensional Fredholm
   determinant \(Z_S(s)=\det(1-L_s^2)\), \(L_s\) the Mayer/Gauss-map transfer operator. Truncations
   converge slowly (script §5; \(N=20\) error \(1.8\times10^{-5}\) for \(Z_S(2/3)\); at
   \(w_1=1/2+ir_1\), \(N=18\) still has \(\min|\lambda+1|\approx8.6\times10^{-3}\) and
   \(|Z_S^{(N)}(w_1)|\approx0.0186\)). No finite matrix can equal \(Z_S\): finite determinants are
   polynomials, whereas \(Z_S\) is entire of order 2 with infinitely many zeros. Residues of
   \(Q_d,P_d\) involve \(Z_S'(w_j)\) and \(\zeta(1+2ir_j)\), not finite spectral data.
   Rescaling \(s\mapsto ds\) is argument rescaling, not a new Laplacian or finite quantum graph.
2. **\(Q_d\) positive generalized coefficients and \(P_d\).** \(Q_d=\zeta(2ds)\prod_{k\ge0}R(ds+k)\)
   has a positive generalized expansion over multisets of primitive closed geodesics times squares
   (weights irrational quadratic units). \(P_d\) has no real positive singularity; Landau's theorem
   forbids ordinary nonnegative Dirichlet coefficients. This is a positive *geodesic-multiset*
   count, not an arithmetic count or a finite-dimensional statistical model; no partition function
   of a finite Markov chain can match all its poles/zeros.
3. **Witten zeta values.** \(\zeta_{B_2}(2k),\zeta_{G_2}(2k)\) are exact rational multiples of
   \(\pi\)-powers and normalized limits of q-deformed Chern–Simons quantum-dimension sums
   (R13). That is representation-theoretic packaging, not a quantum algorithm: finite-cutoff sums
   converge (script §5: \(Z_\Delta(2)\) error \(3.3\times10^{-12}\) at \(m,n\le160\)) but never
   equal \(1/34\); the abstract spectral operator has forbidden Laplace pole lattice (R13), so
   no closed-manifold qubit Hamiltonian has spectral zeta \(\xi_{B_2}\) or \(\xi_{G_2}\).
4. **QPE/encoding assessment.** QPE can estimate eigenphases of a unitary block-encoding, but no
   efficient block-encoding of the infinite Mayer operator or of a hyperbolic Laplacian on
   \(PSL(2,\mathbb Z)\backslash\mathbb H\) is known. Truncating to eigenvalue height \(T\)
   requires dimension \(\sim T^2/12\) (Weyl law); classical diagonalization is polynomial in that
   dimension, and a hypothetical quantum speedup would require fault-tolerant QPE plus a
   polynomial-size encoding that is not known to exist. Critical verdict: no natural qubit
   Hamiltonian and no demonstrated exponential advantage.
5. **Level statistics/quantum chaos.** Script §6 verifies that unfolded gaps of
   \(\{\gamma_j/4\}\) coincide with those of \(\{\gamma_j\}\) (max difference 0); \(d\)-scaling
   creates no independent level-statistics test. Four Maass eigenvalues are too few for a
   GUE/GOE/Poisson verdict. A cross-correlation test between Maass residues, scaled zeta zeros,
   and cusp residues is possible numerically but requires hundreds of eigenvalues and a
   pre-specified statistic; no theorem exists yet.

## 5. Cross-links and five concrete research questions (clearly labeled)

**Q1 [open, complexity/arithmetic equivalence].** Prove or refute R16 Conjecture C with an
explicit finite-prefix bound: does the untwisted `PrimPair(C,H)` series with \(H=O(g)\) determine
the multiset of class-group character \(L\)-polynomials for generic curves? Construct genus-2/3
pairs with identical untwisted \(P_0\) but non-isomorphic class-group character data
(arithmetic-isospectral/curve counterexamples), and determine the exact oracle equivalence between
`PrimPair`, `ClPair`, and Frobenius/point counting.

**Q2 [open, Gu–Martin/newforms].** Can newform counts \(B(k,N)\) or cusp dimensions \(A(k,N)\) be
recovered from fixed-conductor primitive cusp quotients \(Z_{f,d}\) or from a finite collection of
twisted \(L\)-values \(L(\rho/d,f)\)? A positive poly(\(\log N\)) test would imply factoring;
formulate and test a concrete obstruction using the oldspace divisor law and conductor variation
(compare \(N\) prime vs composite for \(B(k,N)\), checking whether zero/non-cancellation data can
distinguish them).

**Q3 [open/speculative, canonical heights].** Is there a number-field/function-field height-zeta
analogue in which canonical (Néron–Tate) heights on an elliptic curve or Jacobian play the role
of the degree height \(4c+3u+v\) in the twisted class-group inverse? Concretely, compare the
class-group character decomposition of \(P_K\) with the height zeta of the Mordell–Weil lattice
(or divisor height on \(\mathrm{Pic}^0\)) for small curves over \(\mathbb Q\) and \(\mathbb F_q(t)\);
test whether class-group characters or Frobenius eigenvalues appear as denominator factors of a
canonical-height zeta, or prove a clean negative.

**Q4 [open, quantum/spectral].** Establish rigorous spectral convergence and complexity bounds
for finite-dimensional Mayer truncations (e.g. \(N\times N\) matrices or a banded
self-adjoint/unitary quantization) of Maass eigenvalues \(r_j\) and residues
\(\operatorname{Res}_{w_j}Q_1\): what \(N(\varepsilon,T)\) is required, is there a polynomial-size
block-encoding, and can QPE give an advantage over classical sparse diagonalization? Test
\(N\le50\) against known Maass zeros and quantify qubit/gate costs (critical check, no hype).

**Q5 [open, spectral statistics/cusp waves].** Using the exact divisor structure of aligned
products \(F_{f,D}=L(s,f)Z_S(Ds)/\zeta(2Ds)\) and the zero-sum formula, formulate a pre-registered
numerical test of cross-correlations/repulsion among scaled zeta frequencies \(\gamma_j/d\),
Maass eigenvalues \(r_j/d\), and cusp residues \(L(\rho_j/d,f)\). Compute enough Maass
eigenvalues/residues (hundreds) and compare with random-matrix (GUE/GOE) and Poisson predictions;
determine whether phases/amplitudes satisfy an identity or just finite-sample noise.

## 6. Reproduce

```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round17_boundary.py > experiments/output_round17_boundary.txt
```

Runtime ≈2.2 s. All outputs are finite-range numerical/symbolic checks; the proved reductions,
obstructions, and explicit affine recovery formulas are exact. No `/home/raver1975/lean` files
were read, written, or modified in this round; no real cryptographic targets were touched.
