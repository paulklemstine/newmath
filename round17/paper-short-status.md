# Round 17 short-paper status

Date: 2026-12-30. All work under `~/newmath`; `~/lean` untouched. Existing papers under `paper/` were not modified.

## Deliverables
- `paper/classgroup-inverse-paper.md`: 293 lines. Title: "Twisted class-group convolution and the Pythagorean inverse problem over function fields".
  Covers `Q_k`, `P_j`, `zeta_l`, convolution/character inversion, `F3` elliptic `C4`, `F5` `h=3,4,5`, genus-2 `C2 x C2`, reconstruction of class-group L-polynomials/Frobenius eigenvalues, failure of naive quotient, genus-1 degeneracy, ray-class outlook, limitations.
- `paper/cusp-primitive-waves-paper.md`: 253 lines. Title: "Primitive cusp-form L-function quotients: pure scaled-zero waves and Selberg cancellation".
  Covers `Z_{f,d}=L(s,f)/zeta(ds)`, divisor/residues, values at 0 and 1/d, smoothed theorem, convexity/Lindelof vertical exponents, unweighted Perron exponents, numerical spectra for Delta / 32.2.a.a / 9.4.a.a with null tests and direct nonzero values, aligned Selberg product `L(s,f)Z_S((d/2)s)/zeta(ds)`, comparison with B2/G2 and theta/lattice cases, scope/references.

## Source and path check
- Class-group data: `experiments/pythagorean_zeta_round16_classgroup.py`, `experiments/output_round16_classgroup.txt`, `round16/classgroup-inverse.md`.
- Cusp data: `experiments/pythagorean_zeta_round16_cusp.py`, `experiments/output_round16_cusp.txt`, `round16/cusp-forms.md`.
- Selberg/reference inputs: `round15/selberg-2.md`, `round14/selberg-numeric.md`, `round13/quantum-bridge.md`, `round16/wildcard-converses.md`, `round16/SUMMARY.md`.
- Citations/URLs are restricted to those appearing in the existing reports/papers.

## Open issues
- Class-group inverse: finite-prefix reconstruction bound for genus >= 2 is unproved; Conjecture C retains multiplicity/cancellation ambiguity; ray-class version is formal only; weak "no common nonconstant element" primitivity not computed.
- Cusp quotients: sharp unweighted `X^{1/(2d)+epsilon}` estimate remains open (`A=0` or mean-square input); all-zero non-cancellation and GRH for non-CM forms unproved; d=6 numerical lines are resolution-limited; Selberg divisor is imported, not recomputed.
- Both papers: finite numerical verifications are bounded (`q=3,5`, height <= 15; `N_max=10^7`, 36 direct L-values) and are not proofs of global claims.
