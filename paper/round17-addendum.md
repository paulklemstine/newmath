# Round-17 addendum to the rational-scale / class-group / cusp papers

**Date:** 2026-12-30. This note records results finalized after the three Round-17 paper
drafts were written. All files are under `~/newmath`; `~/lean` was never modified.
See `round17/SUMMARY.md` for complete reports and scripts.

## 1. Mean-square at \(\sigma=1/4\): new unconditional bound and corrections

From `round17/meansquare-proof.md`:

- **Proved unconditional bound**
  \[
  \int_T^{2T}|A(1/4+it)|^2\,dt \ll_\varepsilon T^{419/273+\varepsilon},
  \qquad 419/273\approx 1.5348,
  \]
  improving Hardy convexity \(211/119\approx1.773\) and the trivial \(T^2\).
  Proof uses a one-variable slicing/large-sieve lemma for the quartic double sum
  (\(\ll T X^{1/4}\log^2X\) for \(X\le cT^3/(\log T)^3\)) and the exact weighted
  Plancherel/Stieltjes-tail bound using Zhai's \(F\) bounds. General formula: if
  \(\int_U^{2U}|F|^2\ll U^\beta\) with \(\beta<17/12\), the resulting exponent is
  \(1+1/(7-4\beta)\).
- **Truncated polynomial:** \(\int_T^{2T}|P_{cT^2}|^2dt\ll T^{3/2}\log^2T\).
- **Conditional:** the signed off-diagonal condition (OD-T) for all four AFE terms gives
  \(T^{1+\varepsilon}\) and unweighted \(O_\varepsilon(X^{1/4+\varepsilon})\);
  \(L^2\) input \(\int_1^M|F|^2\ll M^{5/4+\varepsilon}\) gives \(T^{3/2+\varepsilon}\).
  Target \(T^{1+\varepsilon}\) remains open; absolute additive energy is \(T^2\)-sized.
- **Correction to cusp-form comparison:** on \(\operatorname{Re}s=1/4\),
  \(|L(1/4+it,f)|\asymp t^{1/2}|L(3/4-it,f)|\), so the cusp line mean square grows like
  \(T^{2+o(1)}\), not \(T^{3/2+o(1)}\). The signed Euler benchmark \(\zeta(2s)/\zeta(s)\)
  satisfies \(|Z(1/4+it)|\ll t^{-1/4+\varepsilon}\) and mean square
  \(O(T^{1/2+2\varepsilon})\) under verified RH.

## 2. General and ray-class function-field inverse theorem

From `round17/classgroup-general.md`: for \(A=\Gamma(C\setminus\{\infty\})\),
\[
Q_k(x)=\sum_{l\in\mathrm{Cl}(A)}\zeta_l(x^4)P_{k-l}(x),\qquad
P_0(x)=\frac{1}{|\mathrm{Cl}(A)|}\sum_{\chi}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
\]
Ray-class extension: for a modulus \(\mathfrak m\),
\[
P_0^{\mathfrak m}(x)=\frac{1}{|\mathrm{Cl}_{\mathfrak m}(A)|}
 \sum_{\chi\in\widehat{\mathrm{Cl}_{\mathfrak m}(A)}}
 \frac{\widehat Q_{\mathfrak m}(\chi;x)}{L_{A,\mathfrak m}(x^4,\chi)},
\]
where \(P_0^{\mathfrak m}\) counts primitive pairs \(m\equiv n\equiv1\pmod{\mathfrak m}\).
This is verified over \(\mathbb F_3[t]\) for \(C_4\) (degree-2 modulus) and \(C_{13}\)
(degree-3 modulus), including recovery of ray \(L\)-polynomials.

A new genus-2 curve over \(\mathbb F_3\) with cyclic class group \(C_3\):
\[
y^2=x^5+2x^4+2x^3+x^2+2,\qquad
P_C(T)=1-3T+5T^2-9T^3+9T^4,\qquad h=3,
\]
with convolution/twisted inversion verified through \(x^{30}\) and direct coordinate-ring
primitive counts matched through height \(14\). Untwisted \(P_0\) is blind in genus 1 to
\(C_4\) versus \(C_2\times C_2\); class-indexed data is required. See complete tables in
`round17/classgroup-general.md`.

## 3. Number-field ideal-pair theorem and Hilbert class field dictionary

From `round17/numberfield-classfield.md`, for every number field \(K\),
\[
Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)P_{k-l}(s),
\qquad
L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)}.
\]
The theorem is independent of units and archimedean factors; verified through norm
\(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\), recovering the first eight coefficients of
every class-group \(L\)-function with error \(<7\times10^{-14}\). Literal Pythagorean area
height over number fields is obstructed by units (\(N(m^2-n^2)\ne N(m)^2\), height
depends on unit representatives, and nonprincipal gcd ideals appear for \(h>1\)); the
clean invariant is the ideal-class/norm-height pair (with a ray-class version).

The characters recovered by the formula are class-group characters; via the catalog's
Artin transport (`Catalog.NumberTheory.HilbertClassFieldLanglands`: `classToGalois`,
`unramifiedGL1Correspondence`; `HilbertClassFieldDescent.character_descent`;
`IdealClassGroupBridge`) they correspond to Galois characters of the Hilbert class field
and to weight-one dihedral newform \(L\)-functions (`47.1.b.a` for \(D=-47\)). PARI
Hilbert class fields for \(D=-20,-23,-47,-120\) have relative degree \(h_K\), absolute
degree \(2h_K\), discriminant \(D_K^{h_K}\).

## 4. Maass II: exact positive generalized expansion and first 10 spectra

From `round17/maass-2.md`:
\[
Q_d(s)=\sum_{n\ge1,\ M}w(M)(n^2N_M)^{-ds},\qquad
w(M)=\prod_P\prod_{j=1}^{M_P}(1-N(P)^{-j})^{-1}>0,
\]
for \(\operatorname{Re}s>1/d\), with exact scaling \(Q_d(s)=Q_1(ds)\) and
\[
Q_d=\zeta(2ds)\det(1-L_{ds}^2)^{-1}
=\zeta(2ds)\prod_{k\ge0}R(ds+k).
\]
The first **10** Maass zeros, parities, eigenvalues, and residues were computed via Mayer
transfer-operator determinants and Newton refinement; rational-point \(Z_S,Z_S'\)
values extended; scattering identity \(\varphi(s)\varphi(1-s)=1\) checked; operator trace
identity \(-\log\det(1-L_w^2)=\sum_{m\ge1}\mathrm{Tr}(L_w^{2m})/m\) verified numerically at
\(w=2,3\); positive expansion verified at \(s=5\) (`|diff|=3.8e-16`), and the generalized
Maass–Pythagorean count evaluated through \(Y=10^4\) with sharp-cutoff caveats. The
smoothed asymptotic with terms \(X^{1/(2d)}e^{\pm i r_j\log X/d}\) remains conditional on
vertical growth/residue convergence.

## 5. Multiple-Witten IV: corrected B₂ relation setup and full D=6 kernel

From `round17/multiple-4.md`, two Round-16 setup errors are corrected: for `W_p(2)` all
arguments are even, so the KMT parity signs are all `+1`; and the pointwise integrand is
\(x^{-2s_1}(1+x)^{-2s_3}(x+2)^{-2s_4}\). Corrected quotient ranks modulo pointwise +
parity relations for \(D=4..12\) are
\[
0,\,2,\,5,\,10,\,14,\,19,\,23,\,28,\,32.
\]
At \(D=6\), the pointwise relation \(d_2=(0,1,0,1,-2,0,-8,1,1,0)\) lies in the parity
span, while the Round-16 vector
\[
c=[3536,-369,-442,-369,1360,0,-600,2637,-899,0]
\]
adds rank one (rank \(5\to6\)); an exact 22-term parity-basis certificate has residual
\(5.6\times10^{-72}\) at 70 dps. The full homogeneous relation space at \(D=6\) has rank
**6** over \(\mathbb Q\) (the ten values span \(\mathbb Q\)-rank **4**), with explicit
basis
\[
\begin{aligned}
&[0,1,0,1,-2,0,-8,1,1,0],\\
&[3536,-369,-442,-369,1360,0,-600,2637,-899,0],\\
&[884,243,-221,243,-1546,-221,-2832,0,0,884],\\
&[0,9,3,9,31,3,-112,0,0,0],\\
&[0,-135,32,-135,-66,32,0,0,0,0],\\
&[0,10971,0,10971,-6118,0,0,0,0,0].
\end{aligned}
\]
The vector \(c\) is not in the span of the generated level-2 double-shuffle + Euler
relations (rank 15 among 31 parity variables); a symbolic MZV proof of the extra level-2
relation remains open. Also included: exact B₂ length-class tables degrees 6–12 at
\(s=2,4\); A₂/Tornheim weights 12–14 classification (w=12: 8/22 Eulerian/non-Eulerian;
w=13 all 36 Eulerian; w=14 7/35 Eulerian/non-Eulerian); new exact G₂ values at D=15,18,
21; and the rank-3 obstruction (determinant \(\pm c^3\) rules out primes 2,3), confirming
two-variable crystallographic degrees \(\{2,3,4,6\}\).

## 6. Quantum/crypto boundary and Lean extension

- `round17/quantum-crypto-boundary.md`: no factoring/ECDLP/class-group algorithm; twisted
  inverse is an exact oracle equivalence in the easy direction; class-indexed data size
  \(\Theta(hH)\). Cusp/ERH/Gu–Martin yields no new newform-count or zero algorithm. No
  finite-dimensional quantum/statistical model can exactly match \(Z_S,N_d,Z_\Delta\)
  (finite determinants have finitely many zeros); no efficient QPE/qubit Hamiltonian known.
- `round17/lean-extension.md`: `~/newmath/lean/rational-scale/` now contains
  `RationalScale/Tuples.lean` (arbitrary B₂/G₂ exponent tuples, scaling, finite-box
  truncation, abstract splitting lemma), `RationalScale/GroupRing.lean` (cyclic group
  convolution, DFT convolution theorem, character/Möbius inversion), and
  `RationalScale/FunctionField.lean` (formal series \(P_C=1-3X^4+3X^8\), reconstruction
  equivalence/uniqueness). `lake build` exits 0 (8032 jobs), no `sorry`, standard axioms.

## 7. Paper status note

The Round-17 papers (`rational-scale-principle-paper.md`,
`classgroup-inverse-paper.md`, `cusp-primitive-waves-paper.md`) were drafted before the
late Round-17 reports above. In particular, use `round17/meansquare-proof.md` for the
corrected cusp mean-square \(T^{2+o(1)}\), `round17/classgroup-general.md` for ray-class
theorem and the `C3` curve, `round17/numberfield-classfield.md` for the number-field
theorem, `round17/maass-2.md` for Maass II, and `round17/multiple-4.md` for corrected
B₂ ranks/kernel. The main statements in the drafts remain valid; these are extensions and
corrections, not retractions, except for the cusp mean-square exponent and Round-16
relation setup noted above.

**Round-18 update.** These late Round-17 results and corrections have now been incorporated
into the three papers (the cusp exponent is corrected to \(T^{2+o(1)}\), the class-group
paper includes the general/ray/number-field theorems and the \(C_3\) curve, and the main
paper includes the mean-square bound, Maass II data, corrected \(B_2/A_2/G_2\) material, and
Round-17 Lean modules). This addendum is retained as a concise ledger of the late changes;
see `paper/README.md` for reading order/status and `round18/paper-update-status.md` for the
update log.
