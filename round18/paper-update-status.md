# Round 18 — paper update status

**Date:** 2026-12-30. **Scope:** Round 18 writing/editing only, under `~/newmath/paper` and
`~/newmath/round18`. The repository `~/lean` was never modified. No Round-18 reports existed
in `~/newmath/round18/` at reading time (the directory was empty), so the update incorporates
the late Round-17 reports and corrections and keeps the papers ready for later Round-18
additions.

## Files modified / created

| File | Change | Line count |
|---|---|---:|
| `paper/classgroup-inverse-paper.md` | Updated (Round-17/18 revision) | 292 → 478 |
| `paper/cusp-primitive-waves-paper.md` | Updated (Round-17/18 revision) | 253 → 280 |
| `paper/rational-scale-principle-paper.md` | Updated (Round-17/18 synthesis) | 694 → 857 |
| `paper/round17-addendum.md` | Added Round-18 incorporation note in §7 | 164 → 172 |
| `paper/README.md` | **Created** (paper index, status, line counts, reading order) | 43 |
| `round18/paper-update-status.md` | **Created** (this report) | — |

Unchanged historical drafts (kept intact as requested): `paper/quarter-scaled-zeros-paper.md`
(714 lines), `paper/short-paper.md` (407 lines), `paper/explicit-formula-note.md` (132 lines).

## What was incorporated

### 1. `paper/classgroup-inverse-paper.md`

- Added the general function-field theorem with a clean proof, uniqueness of the residual
  divisor-class decomposition, character inversion, data-recovery statements, and the
  multi-point-infinity/formal-degree-height caveat.
- Added the ray-class extension as a full section (definitions, Theorem 3.1, relation to
  function-field Dirichlet/Hecke characters) and the verified \(\mathbb F_3[t]\) examples:
  \(C_4\) for \(\mathfrak m=t^2+1\) and \(C_{13}\) for \(\mathfrak m=t^3+2t+1\), including
  recovery of the ray \(L\)-polynomials and direct all/primitive pair counts.
- Added the new genus-2 cyclic \(C_3\) curve \(y^2=x^5+2x^4+2x^3+x^2+2\) over \(\mathbb F_3\)
  with \(P_C(T)=1-3T+5T^2-9T^3+9T^4\), \(h=3\), class tables, \(L_A(x,\chi_1)=L_A(x,\chi_2)=
  1+2x^2-3x^3=(1-x)(1+x+3x^2)\), convolution/inversion through \(x^{30}\), direct
  primitive counts through height \(14\), and the equal-\(L\)-factor caveat (same
  \(1+x+3x^2\) also occurs on the \(C_2\times C_2\) curve).
- Added the number-field section: ideal-pair convolution
  \(Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_l\zeta_l(4s)P_{k-l}(s)\) and
  \(L_K(s,\chi)=\widehat Q(\chi;s/4)/\widehat P(\chi;s/4)\) with proof, comparison with the
  classical primitive-element formula (numerators vs denominators), numerical verification
  through norm \(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\), PARI Hilbert class field table,
  Hilbert class field/Artin transport dictionary (catalog formalization names recorded
  read-only), weight-one dihedral newform \(47.1.b.a\), and the explicit obstructions to
  literal number-field Pythagorean area heights (unit dependence example in \(\mathbb Q(i)\),
  non-factorisation of \(N(m^2-n^2)\), extra ideal \(F\), nonprincipal gcd ideals).
- Added a function-field vs number-field comparison table, updated scope/limitations/references,
  and corrected the old “ray-class variant formal only / not implemented” statements.

### 2. `paper/cusp-primitive-waves-paper.md`

- Corrected the line mean-square exponent on \(\operatorname{Re}s=1/4\): added §2 equations
  (2.11)–(2.12), showing \(|L(1/4+it,f)|\asymp t^{1/2}|L(3/4-it,f)|\) and hence upper
  \(O(T^{2+\varepsilon})\) from the standard GL2 second-moment bound at \(3/4\), with the
  shifted-moment prediction giving order \(T^{2+o(1)}\), explicitly correcting Round 16's
  \(T^{3/2+o(1)}\).
- Added the signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)\) (2.13): under verified RH
  (family 384), \(|Z(1/4+it)|\ll t^{-1/4+\varepsilon}\) and
  \(\int_T^{2T}|Z|^2dt\ll T^{1/2+2\varepsilon}\).
- Clarified the Selberg conventions in §4 (zeros at \(1,1/2\pm ir_j,\rho/2\), negative
  integers are zeros not poles, only pole in \(\operatorname{Re}u>0\) is simple at \(1/2\);
  \(\varphi(1/2)=-1\), \(\varphi(s)\varphi(1-s)=1\)), added the \(L(1/d,f)\ne0\) /
  \(L(2/d,f)\ne0\) caveats for the aligned product, and linked §4 to the Round-17 Maass II
  positive expansion and companion main paper §7.
- Updated hypotheses/scope and data-availability notes to point to the Round-17 reports and
  the corrected benchmark.

### 3. `paper/rational-scale-principle-paper.md`

- Updated abstract and §1.3/§1.4 for the Round-17 results.
- Added **Theorem 2.3** and surrounding text in §2.4: unconditional
  \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{419/273+\varepsilon}\) (\(419/273\approx1.5348\)),
  general formula \(1+1/(7-4\beta)\) for \(\int_U^{2U}|F|^2\ll U^\beta\),
  \(\beta<17/12\), the quartic slicing lemma and truncated polynomial bound \(T^{3/2}\log^2T\),
  conditional \(L^2\)/OD-T refinements, and the target \(T^{1+\varepsilon}\) open status.
  Included corrected cusp line mean square \(T^{2+o(1)}\) and signed benchmark in
  equations (2.12)–(2.13).
- Updated §3.3 with the corrected \(B_2\) setup, quotient ranks
  \(0,2,5,10,14,19,23,28,32\) for \(D=4..12\), the \(D=6\) pointwise relation and full rank-6
  relation kernel (Q-rank 4) with primitive basis, 22-term parity certificate residual
  \(5.6\times10^{-72}\), and the open symbolic level-2 relation; added exact degree-12
  \(B_2\) values, \(A_2\)/Tornheim weights \(12\)–\(14\) classification, and new \(G_2\)
  \(D=15,18,21\) values.
- Updated §7: exact positive generalized expansion of \(Q_d\) with \(w(M)\), normal
  convergence and simple positive pole \(R_1/d\); scaling \(Q_d(s)=Q_1(ds)\), \(P_d=P_1(ds)/d\);
  exact operator trace identity \(-\log\det(1-L_w^2)=\sum_{m\ge1}\operatorname{Tr}(L_w^{2m})/m\)
  verified numerically at \(w=2,3\); **Theorem 7.3** with the first 10 Maass zeros, parities,
  residues and \(|Z_S'(w_j)|\), rational/scattering values, positive expansion check at
  \(s=5\) (`|diff| = 3.8e-16`), and the conditional smoothed asymptotic; renumbered exact
  cancellation as **Theorem 7.4** with equations (7.9)–(7.11).
- Updated §8: general class-group theorem for every smooth projective curve with rational
  point; ray-class formula (8.7) with \(C_4/C_{13}\) verification; new \(C_3\) genus-2
  curve and its equal-\(L\) caveat; **Theorem 8.7** for the number-field ideal-pair theorem
  and Hilbert class field/Artin dictionary; updated convergence/limit statements on ray
  classes and number-field line; function-field vs number-field distinction.
- Updated §9 with the Round-17 Lean extension: `Tuples.lean` (220 lines), `GroupRing.lean`
  (195 lines), `FunctionField.lean` (84 lines), updated `RationalScale.lean`/check-axioms/
  README, 899 total source lines, `lake build` 8032 jobs, no `sorry`, standard axioms; and
  explicit limitations (no analytic objects, only cyclic `ZMod N`, concrete \(\mathbb F_3\)
  formal series, no limit interchange).
- Updated §10 open problems (mean-square target/OD-T, \((L_*)\), cusp benchmark, class-group
  untwisted conjecture, number-field area obstructions, multiple-Witten level-2 relation,
  Lean extension targets) and internal report paths.

### 4. Cross-references and index

- `paper/round17-addendum.md`: added a Round-18 update note confirming the late Round-17
  results have now been incorporated into the three papers, while retaining the addendum as
  the concise late-change ledger.
- `paper/README.md`: created index with all papers, status, line counts, recommended reading
  order for general/class-group/cusp readers, and status-label conventions.

## Unresolved issues and honest caveats

- **No Round-18 reports:** none were present; only late Round-17 results/corrections are
  incorporated. Any future Round-18 results need a follow-up diff.
- **Mean-square target:** \(T^{419/273+\varepsilon}\) is proved (Round 17), but
  \(T^{1+\varepsilon}\) / \(T\log T\) and unweighted \(O(X^{1/4+\varepsilon})\) remain open;
  they require signed off-diagonal cancellation (OD-T) or improved \(F\)/Stieltjes input.
  The general formula requires \(\beta<17/12\) (note the Round-17 report summary says
  \(\beta<17/12\) while the proof paragraph also mentions the optimization domain; the paper
  states the \(\beta<17/12\) form).
- **Cusp mean-square lower bound:** \(T^{2+o(1)}\) is an upper bound \(O(T^{2+\varepsilon})\)
  plus standard shifted-moment prediction, not a new proved lower bound; the paper labels
  this explicitly.
- **Number-field and ray-class verifications:** finite numerical checks (norm \(\le4096\),
  \(D=-20,-23,-47,-120,5,40\), \(\mathbb F_3[t]\) ray classes) are small and not proofs of
  global claims; the ideal-level and ray-class theorems are proof-level for the stated
  algebraic identities.
- **Untwisted class-character inverse:** Conjecture 7.2 / 8.6 remains open; equal
  \(L\)-factors occur both with multiplicity and across different curves/groups; no
  finite-prefix reconstruction bound for genus \(\ge2\) is proved.
- **Selberg/Maass:** the Selberg divisor is imported; the smoothed asymptotic and sharp
  unweighted expansion remain conditional on vertical growth/residue-series convergence; the
  10 zeros/parities/residues and finite-Mayer convergence are numerical; no exact
  finite-dimensional operator is claimed.
- **Citations:** no new external citations were invented; references reuse the existing
  Round-13–17 report/paper sources. Internal catalog formalization names
  (`Catalog.NumberTheory...`) are cited read-only with `~/lean` untouched. The class-group
  reference list was trimmed to remove non-report-sourced book/author guesses and correct
  “W. Duke, J. B. Friedlander, H. Iwaniec”.
- **Length:** the main paper is now 857 lines (above the Round-17 500–700 target) because the
  Round-17 material was added in place rather than split into a separate note; the companion
  papers and addendum carry the detailed proofs/tables. If a strict page/line target is
  required, §3.3/§7 tables and §8 dictionary details could be moved to the companion paper
  without changing claims.
