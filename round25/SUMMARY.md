# Round 25 — summary: audit of revised synthesis paper, five-track stress test, corrected LaTeX and Lean boundary formalization

**Date:** 2026-12-31. **Work:** five agents; all files under `~/newmath/`; `~/lean` read-only
and untouched (`git status` clean). Reports in `round25/`; scripts/outputs prefix `round25`
in `experiments/`; corrected paper **`paper/pythagorean-trees-rational-scaling-audited.tex`**
(334 lines).

## 0. Headline box

1. **Revised paper audited and corrected** (`revised-audit.md`). The core norm-indexed
   identities (Dedekind product, primitive sieve, D4 boundary-ray tree formula, linear vs
   quadratic completions) are now correct. Remaining fatal/fixable issues fixed in
   `paper/pythagorean-trees-rational-scaling-audited.tex`:
   - **Corollary 3.2 algebra:** missing \(\zeta(2s)\); correct quotient
     \[
     \zeta(s)=\frac{(1+2^{-s})\bigl(\zeta(2s)+2\zeta_{\mathcal T,\mathrm{quad}}(s)\bigr)}
       {L(s,\chi_{-4})}.
     \]
   - **Spectral section conceptually wrong:** zeros of \(\mathcal Z_{\mathbb Z[i]}\) are
     zeros, not poles; raw cosine sums cannot yield \(O(\ln X)\) zero peaks. Replaced by
     Round-24 corrected primitive-tree detector with honest finite-\(X\) scope.
   - **Area = Witten B₂/C₂, not su(3):** correct
     \(\xi_{B_2}(s)/[(1+2^{-2s})\zeta(4s)]\); unscaled abscissa \(1/2\).
   - **Depth/branches:** corrected B-branch Binet constant
     \(\alpha=(10+7\sqrt2)/4\); exact pure-branch zetas; no Maass/Selberg overclaim.
   - **Quadratic forms:** false \(h(-D)\)-forest claim replaced by \(G[2]\) character
     formula and explicit \(D=5\) data.
   - **Quadruples:** exact series; \(\theta_3^3\) pure Eisenstein; no Shimura cusp/BSD link.
   - **Factoring:** corrected to class-restricted collision-enumerator \(\sqrt N\) barrier;
     3SUM conditional vacuous, VP-VNP unrelated; no factoring attack.
   - **Lean claims corrected** (errata, `native_decide`, missing `BoundaryCorrection`).
   - Rebuilt summary table with corrected poles/zeros/abscissae.
2. **Track 1 (Hurwitz/Waldspurger/BSD): honest negative on BSD/Waldspurger.**
   \(\theta_{\mathcal H}=2E_2(2z)-E_2(z)=\theta_{D_4}\);
   \(Z_{\mathcal H}(s)=24(1-2^{1-s})\zeta(s)\zeta(s-1)\),
   \(Z_{\mathcal H}^{prim}=Z_{\mathcal H}/\zeta(2s)\); primitive counts equal \(D_4\)
   primitive counts; boundary shells 24 units + 24 norm-2 roots. Coset decomposition:
   \(\theta_{\mathcal H}(q)=\theta_{D_4}(q^2)+24\sum_{n\ {\rm odd}}\sigma_1(n)q^n\).
   \(\dim M_{3/2}(\Gamma_0(4))=1,\ \dim S_{3/2}=0\); \(\theta_3^3\) pure Eisenstein,
   Shimura lift \(A_1(n)=6\sigma_1^{odd}(n)\), \(S_1(\theta_3^3)=\frac14\theta_{\mathcal H}\).
   Square-index series has pole at \(s=2\), class-number data \(H(4d^2)=f(d)/2\), not
   elliptic central L-values. No Hurwitz tree; graph has cycles.
3. **Track 2 (\(D=5\) and class-number forests): no two-tree/h(-D) forest.**
   For \(D=5\), \(G=C_2=G[2]\), \(q=1\), \(S_5(s)=2\zeta(s)L(s,\chi_{-20})/[(1+2^{-s})(1+5^{-s})\zeta(2s)]\)
   (single Euler product, trivial quotient character only). Enumeration \(c\le1000\):
   241 absolute / 962 signed primitive solutions; ideal classes correspond to
   \(c\equiv1\pmod4\) (principal, square param) vs \(c\equiv3\pmod4\) (nonprincipal,
   form [2,2,3]); 8 small automorphisms mix classes; one connected component.
   Class-labelled difference \(T_1-T_g\) does cancel \(s=1\) and equals
   \(2\frac{L(s,\chi_{-4})L(s,\chi_5)}
     {(1-2^{-s})(1+5^{-s})\zeta(2s)}\) (real unramified order-2 Hecke class character
   \(\chi_g\), not \(\chi_{-20}\)), finite/nonzero at \(s=1\). \(D=6,10,13,15\): all
   \(G=C_2=G[2]\); general statement uses \((G/G[2])^\vee\) and class-labelled Fourier
   inversion, not a forest of \(h(-D)\) trees.
4. **Track 4 (\(\{A,C\}^*\) and subtree fractal dynamics): corrected and sharpened.**
   \(A,C\) fix distinct points; \(\langle A,C\rangle=\langle S,T^2\rangle=\Gamma_\theta\)
   is index 3 in \(PSL_2(\mathbb Z)\) (conjugate to \(\Gamma_0(2)\)), so its group limit
   set is the full circle, Hausdorff dimension 1. The fractal claim survives only for the
   **semigroup attractor** \(\Lambda_{AC}\) (genuine parabolic Cantor set). Exact theorem:
   for every word \(w\),
   \[
   c(w)=\frac{4(1+u_w^2)}{|F_w'(1/2)|},\qquad u_w\in[0,1],
   \]
   so the height abscissa \(\sigma_{AC}=\dim_H(\Lambda_{AC})\); improved numerical
   estimate \(\delta\approx0.828\), window \(~[0.80,0.86]\) (up from Round-24
   \([0.393,1]\)). Exact branch zetas for \(A^n,C^n,B^n,CA\) verified; all finite at
   \(s=1\), no branch pole at \(s=1\); \(\{A,C\}^*\) converges at \(s=1\)
   (\(F_{AC}(1)\approx1.05\)–1.15).
5. **Track 3 (transfer operators/Maass): no new Maass eigenvalues.**
   The 3-branch Berggren Ruelle operator belongs to the theta-group/reflection extension,
   **not \(\Gamma_0(4)\)**, and yields no new Maass eigenvalues; standard Mayer
   \(PSL_2(\mathbb Z)\) operator already contains known Maass divisor (confirmed
   numerically at \(w_1=1/2+9.5337i\)). Exact depth generating function:
   \[
   D(s,z)=4^{-s}\bigl[(I-zL_s)^{-1}g_s\bigr](1/2),\qquad R(s)=e^{-P(s)};
   \]
   full tree has pole at \(z=1\), binary subtree analytic at \(z=1\); no PGL rational
   identity transfers.
6. **Track 5 Lean formalization completed** (`lean-boundary-audit.md`):
   - `~/newmath/lean/berggren-zeta/BerggrenZeta/BoundaryCorrection.lean` (850 lines):
     four-way D4 orbit partition of primitive Gaussian points, axis/diagonal counts,
     opposite-parity orbit cardinality `8*#treeSet`, odd-odd bijection
     \((m,n)\mapsto(m+ni)/(1+i)\) with norm doubling, exact norm-coefficient identity
     `primCoeff N = 4·[N=1] + 4·[N=2] + 8 treeCoeff N + 8 (scaleTwo treeCoeff) N`
     and formal Dirichlet-series identity `boundary_partition_formal_dirichlet`.
   - `BerggrenZeta/PerronKernel.lean` (91 lines): exact algebraic Perron pole-term identity
     and explicit bound `|(½cosθ+t sinθ)/(¼+t²)| ≤ 4/(1+|t|)`.
   - No `sorry`/`admit`/`native_decide`/new axioms in new modules; `berggren-zeta` build
     exit 0 (8036 jobs); audited declarations standard axioms only.
   - Audit table of paper Lean claims: `native_decide` in copied `BerggrenPellComplete`
     (32 uses) and `mzv/ShuffleTwoTwo` (2 proofs); `BerggrenHyperbolicGeodesics` only a
     Catalog copy; `RationalScale/` lacks analytic functoriality; `RootSystemHeightZeta.lean`
     still has pre-audit transposed root-system formulas; `GlnArtin` fields
     existential/conditional. Other builds verified: rational-scale 8044, gln-artin 9013,
     catalog-additions 8034, mzv 1071.

## 1. Corrections / status

- Revised paper core identities are correct; **Corollary 3.2 missing \(\zeta(2s)\)**,
  **spectral section wrong**, **area=su(3) wrong**, **h(-D) forest wrong**,
  **quadruple/BSD/Shimura link wrong**, **A/C fractal/limit set claim corrected**,
  **transfer/Maass claim corrected**, **Lean scope corrected**.
- Corrected paper: `paper/pythagorean-trees-rational-scaling-audited.tex`.
- Existing PGL errata referenced in `ERRATA.md`; `RootSystemHeightZeta.lean` still needs
  formula correction or explicit warning label (already noted in README/ERRATA).
- The public repository needs a commit/push of Round-25 files/corrections; todo after
  final review.

## 2. Artifacts

- Reports: `round25/{revised-audit,forest-d5-audit,hurwitz-waldspurger-audit,transfer-subtree-audit,lean-boundary-audit}.md`
- Paper: `paper/pythagorean-trees-rational-scaling-audited.tex`
- Scripts/outputs: `experiments/pythagorean_zeta_round25_{forests,hurwitz,dynamics}.py`,
  `round25_audit.py`, outputs `output_round25_*`.
- New Lean modules: `BerggrenZeta/BoundaryCorrection.lean`, `BerggrenZeta/PerronKernel.lean`.

## 3. Next steps (Round 26)

1. Commit/push Round-25 corrections and corrected paper; update `paper/README.md`,
   `README.md`, `ERRATA.md`.
2. Replace/relabel wrong non-simply-laced PGL formulas in `paper/pgl-height-zeta-rational-scale.md`
   and `RootSystemHeightZeta.lean` using `round23/audit-roadmap.md`; or mark Lean file
   deprecated with corrected replacement.
3. Develop \(\sigma_{AC}=\dim_H(\Lambda_{AC})\) theorem into a short note: exact
   height/dimension formula, thermodynamic pressure; prove sharper bounds on \(\delta\).
4. Formalize missing analytic pieces (Perron/ζ) if ambitious; generalize boundary
   correction/D4 cosets to arbitrary finite-index congruence groups.
5. Revise the corrected synthesis paper after Round-25 edits, proofread, maybe submit to
   arXiv/zenodo (with user approval); keep all files under `~/newmath`, push repo.
