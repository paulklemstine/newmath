# External assessment / suggested directions (provided by user, to be checked critically)

Claims in the external assessment that must be audited (some are likely wrong):
- It says `Σ (m^2+n^2)^{-s/2} = 4 ζ(s)L(s,χ_{-4})`; check variable scaling (`s` vs `s/2`).
- It says primitive restriction `gcd(m,n)=1` "divides out ζ(s)" and "leaves L(s,χ)", and that the Berggren tree "strips ζ(s) to leave L(s,χ)" and full tree restores ζ(s)L(s,χ). Check exact identities and parity/local factors.
- It claims the α=1/2 rescaled primitive tree has "ζ(s) cancels out cleanly"; audit.
- It treats the rational-scale principle as translating tree invariants to critical lines; verify precise formulas.

Suggested directions to explore (with subagents):
1. Replace root / quadratic form a^2 + D b^2 = c^2, generalized Berggren-like trees/forests; class number h(-D) components, class-group characters; D=2,3,5,7 etc.
2. Tree depth vs hypotenuse cutoff: depth-ordered zeta, transfer operators/Ruelle/Selberg/Maass connection; transition between depth and height.
3. Branch-restricted zeros: subtrees/words, e.g. B-branch/Pell, avoiding B, alternating A,C; growth rates/abscissas; fractal/Hausdorff subsets, prime progressions. Check claim "branches A and C grow polynomially" (likely false—all three matrices have spectral radius >1?).
4. ML/symbolic regression on Berggren tree local statistics to predict Riemann zero gap statistics (GUE/Montgomery); assess feasibility/evidence and honest boundary.
5. Higher-dimensional Pythagorean quadruples a^2+b^2+c^2=d^2: tree/graph, Hurwitz quaternions, theta series/Shimura correspondence, possible link to BSD/L-values; determine exact zeta identities and honest status.

Also audit the submitted paper `round24/paper-submitted.tex` line-by-line against `newmath` results and classical facts; propose corrected theorems and rewrite/annotation.
