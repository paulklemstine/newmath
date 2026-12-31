# Round 17 — summary: class-group inverse theorem (general, ray, number-field), mean-square breakthrough, Maass positive expansion, papers, Lean group-ring/reconstruction

**Date:** 2026-12-30. **Work:** nine agents; all files under `~/newmath/`; `~/lean` untouched
(clean `git status`). Reports in `round17/`; scripts/outputs in `experiments/` with prefix
`round17`. New papers in `paper/`: `rational-scale-principle-paper.md` (694 lines),
`classgroup-inverse-paper.md` (292 lines), `cusp-primitive-waves-paper.md` (253 lines).

## 0. Headline box

1. **General twisted class-group inverse theorem proved** (`classgroup-general.md`):
   for \(A=\Gamma(C\setminus\{\infty\})\),
   \[
   Q_k(x)=\sum_{l\in\mathrm{Cl}(A)}\zeta_l(x^4)P_{k-l}(x),\qquad
   P_0(x)=\frac1{|{\rm Cl}|}\sum_{\chi}\frac{\widehat Q(\chi;x)}{L_A(x^4,\chi)}.
   \]
   Extended to **ray classes**: \(P_0^{\mathfrak m}(x)=\frac1{|\mathrm{Cl}_{\mathfrak m}|}
   \sum_\chi \widehat Q_{\mathfrak m}(\chi;x)/L_{A,\mathfrak m}(x^4,\chi)\);
   verified over `F3[t]` for `C4` (degree-2 modulus) and `C13` (degree-3 modulus),
   recovering ray \(L\)-polynomials. New genus-2 curve over `F3` with `Cl=C3`:
   \[
   y^2=x^5+2x^4+2x^3+x^2+2,\quad P_C(T)=1-3T+5T^2-9T^3+9T^4,\quad h=3,
   \]
   convolution/inversion checked through \(x^{30}\), direct primitive counts to height 14.
   Multiple points at infinity analyzed (nonconstant units/cancellation obstruct literal
   area; formal degree height preserves theorem). Untwisted \(P_0\) exposes only a
   multiset of scaled Frobenius factors, blind in genus 1 to `C4` vs `C2×C2`.
2. **Number-field ideal-pair theorem proved** (`numberfield-classfield.md`):
   \[
   Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)P_{k-l}(s),
   \quad
   L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)}.
   \]
   Exact for every number field, units/archimedean factors absent; verified through norm
   `4096=8^4` for `D=-20,-23,-47,-120,5,40`, recovering first eight coefficients of every
   class-group L-function with error `<7e-14`. Literal Pythagorean area height fails
   (unit representative dependence, `N(m^2-n^2)≠N(m)^2`, nonprincipal gcd ideals); clean
   invariant is ideal-class/norm-height pair. Linked recovered characters to Hilbert class
   field Artin transport (`Catalog.NumberTheory.HilbertClassFieldLanglands`, etc.) and
   weight-one dihedral newforms (`47.1.b.a`); PARI Hilbert class fields confirm degrees/
   discriminants for `D=-20,-23,-47,-120`.
3. **Mean-square at \(\sigma=1/4\): new unconditional bound** (`meansquare-proof.md`):
   \[
   \int_T^{2T}|A(1/4+it)|^2\,dt\ll_\varepsilon T^{419/273+\varepsilon}
   \quad(419/273\approx1.5348),
   \]
   improving Hardy convexity `211/119≈1.773` and trivial `T^2`. General formula:
   if \(\int_U^{2U}|F|^2\ll U^\beta\) (\(\beta<17/12\)), then exponent
   \(1+1/(7-4\beta)\). Truncated balanced polynomial:
   \(\int_T^{2T}|P_{cT^2}|^2dt\ll T^{3/2}\log^2T\).
   Conditional: `(OD-T)` gives \(T^{1+\varepsilon}\) and unweighted
   \(O_\varepsilon(X^{1/4+\varepsilon})\); \(L^2\) input \(\int_1^M|F|^2\ll M^{5/4+\varepsilon}\)
   gives full \(A\) bound \(T^{3/2+\varepsilon}\). Target \(T^{1+\varepsilon}\) still open;
   exact signed off-diagonal condition isolated for all four AFE terms.
   **Correction:** cusp-form line mean square on `Re s=1/4` is \(T^{2+o(1)}\), not
   \(T^{3/2}\); signed `ζ(2s)/ζ(s)` has mean square \(O(T^{1/2+2ε})\) under RH.
4. **Maass II: exact positive generalized expansion** (`maass-2.md`):
   \[
   Q_d(s)=\sum_{n\ge1,\ M} w(M)(n^2N_M)^{-ds},\qquad
   w(M)=\prod_P\prod_{j=1}^{M_P}(1-N(P)^{-j})^{-1}>0,
   \]
   for `Re s>1/d`, with exact scaling \(Q_d(s)=Q_1(ds)\) and
   \(Q_d=\zeta(2ds)\det(1-L_{ds}^2)^{-1}\). First **10** Maass zeros, parities,
   eigenvalues, residues computed via Mayer determinants/Newton refinement; rational-point
   `Z_S,Z_S'` values extended; \(\varphi(s)\varphi(1-s)=1\) checked; trace identity
   \(-\log\det(1-L_w^2)=\sum_{m\ge1}\mathrm{Tr}(L_w^{2m})/m\) verified at `w=2,3`;
   positive expansion verified at `s=5` (`|diff|=3.8e-16`), generalized Maass–Pythagorean
   count evaluated through `Y=10^4` with cutoff caveats.
5. **Multiple-Witten IV: two Round-16 setup errors corrected; relation structure clarified**
   (`multiple-4.md`). For `W_p(2)` all arguments are even so KMT parity signs are all `+1`;
   pointwise integrand corrected to `x^{-2s1}(1+x)^{-2s3}(x+2)^{-2s4}`. Corrected quotient
   ranks (modulo pointwise+parity) at `D=4..12`: `0,2,5,10,14,19,23,28,32`. At `D=6`
   pointwise relation `d₂=(0,1,0,1,-2,0,-8,1,1,0)` lies in parity span; Round-16 vector
   `c=[3536,-369,-442,-369,1360,0,-600,2637,-899,0]` adds rank 1 (rank 5→6) with exact
   22-term parity-basis certificate residual `5.6e-72`; full D=6 homogeneous relation space
   rank **6** over `ℚ` (10 values span `ℚ`-rank **4**), explicit basis given. `c` is NOT
   in the generated level-2 double-shuffle + Euler span (rank 15 among 31 parity variables);
   symbolic MZV proof of the extra level-2 relation remains open. Exact B₂ length-class
   tables degree 6–12 at `s=2,4`; **A₂/Tornheim weights 12–14** exact classification
   (`w=12`: 30 reps, 8 Eulerian/22 non-Eulerian, quotient dim1; `w=13`: all 36 Eulerian;
   `w=14`: 42 reps, 7 Eulerian/35 non-Eulerian, quotient dim2); new exact G₂ D=15 s=2,
   D=21 s=2, D=18 s=4 values. Rank-3/prehomogeneous obstruction reconfirmed: no product-root
   primitive zeta with `d∉{2,3,4,6}`.
6. **Papers drafted:** main `paper/rational-scale-principle-paper.md` (694 lines),
   class-group inverse `paper/classgroup-inverse-paper.md` (292 lines), cusp waves
   `paper/cusp-primitive-waves-paper.md` (253 lines); statuses in
   `round17/paper-main-status.md`, `paper-short-status.md`. Existing papers untouched.
7. **Lean extension:** under `~/newmath/lean/rational-scale/`, added `Tuples.lean`
   (arbitrary `Fin 4→ℕ`/`Fin 6→ℕ` exponent tuples, scaling, finite-box truncation,
   abstract finite splitting lemma), `GroupRing.lean` (cyclic group convolution, DFT
   convolution theorem, character/Möbius inversion), `FunctionField.lean` (formal series
   `P_C=1-3X^4+3X^8`, reconstruction equivalence/uniqueness). Build exit 0 (8032 jobs),
   no `sorry`, standard axioms only.
8. **Quantum/crypto boundary:** honest negative. Twisted inverse is an exact oracle
   equivalence in the easy direction; genus-1 `PrimPair(E,14)` recovers `#E(F_q)` via
   affine coefficients, but point counting is already poly-time (Schoof). Class-indexed
   output size `Θ(hH)`; no factoring/ECDLP algorithm. Cusp/ERH/Gu–Martin no new zero or
   newform algorithm. Finite determinants have finitely many zeros while `Z_S` has
   infinitely many, so no finite-dimensional quantum/statistical model exactly matches
   `Z_S,N_d,Z_Δ`; no efficient QPE/qubit Hamiltonian known. Scaled-zero gaps unfold
   identically to Riemann zero gaps; only four Maass eigenvalues -> no GUE/GOE claims.

## 1. Mean-square proof details (`meansquare-proof.md`)

- Target \(T^{1+\varepsilon}\) open; balanced Mellin–Barnes/AFE reduction isolates
  term-(0,0) quartic Dirichlet polynomial with \(\Delta=nm(m+n)(m+2n)\), and signed
  off-diagonal criterion (OD-T) for all four terms. Absolute additive energy is `T^2`-sized.
- **Proved** one-variable slicing/large-sieve lemma: quartic double sum
  \(\ll T X^{1/4}\log^2X\) for \(X\le cT^3/(\log T)^3\); combined with weighted Plancherel
  Stieltjes tail and Zhai `F` bounds gives `T^{419/273+ε}`. General formula stated.
- **Proved** truncated polynomial bound \(T^{3/2}\log^2T\).
- Conditional: `(OD-T)` -> `T^{1+ε}` and unweighted `O(X^{1/4+ε})`;
  \(\int_1^M|F|^2\ll M^{5/4+ε}\) -> full `A` bound `T^{3/2+ε}`.
- No improvement to Zhai's unweighted `24/73` exponent follows yet.
- Models: cusp line `Re=1/4` has `|L(1/4+it,f)|\asymp t^{1/2}|L(3/4-it,f)|`, mean square
  `T^{2+o(1)}`; E8 poles on line; signed `ζ(2s)/ζ(s)` mean square `O(T^{1/2+2ε})` under RH.
- Numerics: NUFFT/window at `X=10^{15}`, truncated polynomial up to `T=10^4`, extra σ at
  `X=10^{14}`; `I(T)≈2.91T log T+D T` robust; term-(0,0) diagonal coefficient drifts to
  1.383 vs full 2.91.

## 2. Class-group general theorem (`classgroup-general.md`)

- General theorem with class-group convolution + character inversion; exact data-recovery
  and genus-1 vs higher-genus distinction.
- Multiple points at infinity / degree choices: nonconstant units/cancellation at `S`
  obstruct actual area height; formal degree height preserves convolution.
- **Ray-class extension:** `P_0^m` counts primitive pairs `m≡n≡1 mod m`; verified over
  `F3[t]` for `C4` (degree-2 modulus) and `C13` (degree-3 modulus), including ray L-polynomials.
- New `C3` genus-2 example (above). Complexity/crypto honest negative; untwisted `P_0`
  blind to group structure in genus 1.

## 3. Number-field/Hilbert class field (`numberfield-classfield.md`)

- Proved ideal-pair theorem (above); exact verification `D=-20,-23,-47,-120,5,40` through
  norm 4096, first 8 coefficients of every class-group L-function, error `<7e-14`.
- Obstructions for literal element/Pythagorean height; ideal-class/norm-height pair avoids unit
  and nonprincipal gcd issues; ray-class version.
- Links to `Catalog.NumberTheory.HilbertClassFieldLanglands` (`classToGalois`,
  `unramifiedGL1Correspondence`), `HilbertClassFieldDescent.character_descent`,
  `IdealClassGroupBridge`; Hilbert class field degrees/discriminants verified via PARI for
  `D=-20,-23,-47,-120`; weight-one dihedral newform `47.1.b.a`.
- Complexity/formalization: honest negative; four Lean target specs under `~/newmath/lean/`.

## 4. Corrections to earlier rounds

- **Round-16 B₂ relation setup:** parity signs for even arguments are all `+1`; pointwise
  integrand corrected; quotient ranks replaced by `0,2,5,10,14,19,23,28,32` for `D=4..12`.
  D=6 extra relation persists; full kernel rank 6 (`Q`-rank 4) with explicit basis.
- **Round-16 cusp mean-square:** corrected from `T^{3/2+o(1)}` to `T^{2+o(1)}` on `Re=1/4`.
- **Round-16 paper claims:** cusp paper drafted before correction; use
  `round17/meansquare-proof.md` / `round17/SUMMARY.md` for corrected line mean square.
- **Round-16 D=6 relation vector:** `c` is still nonzero/new modulo corrected relations;
  the Round-16 claim of a single extra relation was incomplete—there are 6 independent
  homogeneous relations (formal span reduction includes 5 level-2 double-zeta value
  relations). Exact vector still correct as one basis element.

## 5. Next steps (Round 18)

1. **Finish mean-square `T^{1+ε}`:** prove (OD-T) signed off-diagonal; or improve
   \(\beta<17/12\) input / Stieltjes tail; leverage new `T^{419/273}` method to iterate.
2. **Prove/identify the D=6 level-2 double-zeta relation:** symbolic period-polynomial/
   modular proof; compute full relation module at D=8,10; find exact generating mechanism.
3. **Generalize class-group inverse to higher-genus/multi-infinity and number fields with
   ray classes:** prove all data-recovery statements; connect to formalized Hilbert class
   fields; maybe a paper.
4. **Deepen Maass realization:** prove positive generalized expansion convergence,
   unconditional/asymptotic theorem with explicit Maass residues; compare to `Z_S`, compute
   cross-correlations with Riemann zeros; maybe connect to trace formula and quantum chaos.
5. **Update papers with Round-17 results:** add mean-square `T^{419/273}` bound, class-group
   general/ray/number-field theorem, Maass positive expansion, corrected D=6 rank/kernel,
   Lean group-ring/function-field modules; proofread main/short papers.
6. **Extend Lean:** prove arbitrary-exponent splitting theorem fully, group-ring character
   inversion for general finite abelian groups, function-field reconstruction for arbitrary
   q/curve if feasible; keep under `~/newmath/lean/`.
7. **Explore link to `~/lean` catalog:** formalization of Hilbert class field/Artin
   transport match with our inverse theorem; maybe write a standalone note/proposal.
   Remember: never modify `~/lean`.
