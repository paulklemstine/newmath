# Proposed Track Roadmap (from user, to be critically audited/explored)

Track 1: Higher-dimensional Pythagorean quadruples a^2+b^2+c^2=d^2 and elliptic curve L-values.
- Hurwitz quaternion boundary-ray correction for ζ_H(s)=Σ q^{-s}.
- Shimura/Waldspurger bridge to L(E_D,1)/BSD rank via theta_3(q)^3 weight 3/2. (Round 24 found θ_3^3 Eisenstein and no BSD link; audit/correct.)

Track 2: Class-number forests a^2+D b^2=c^2 and genus theory isolation.
- For h(-D)>1 (D=5,6,10,13,15), primitive solutions split into h(-D) disconnected trees.
- Linear combinations over trees isolate nonprincipal L(s,ψ); D=5 explicit two matrix generators; difference isolates L(s,χ_genus) without s=1 pole. (Round 24 found naive components=h false; audit D=5.)

Track 3: Depth-ordered vs norm-ordered spectral dynamics / transfer operator bridge.
- Weighted Ruelle transfer operators L_{s,w}; Gauss/Farey maps for A,B,C; Maass cusp form eigenvalues r_j on Γ0(4)\H2 from depth-stratified shells via smooth Mellin filtering.

Track 4: Sub-tree fractal dynamics and Diophantine approximation.
- Words avoiding B: {A,C}*; A,C parabolic vs B hyperbolic; strictly smaller abscissa/no pole at1; Hausdorff dimension/thermodynamic pressure P(-σ ln |T'|)=0; meromorphic continuation/natural boundaries.

Track 5: End-to-end Lean 4 formalization of Round 23-24 audits.
- Formalize Theorem 3.1 exact 8-ray boundary offset (D4 orbit partition) in BerggrenZeta/BoundaryCorrection.lean.
- Formalize Proposition 4.1 Perron pole residue bound/smoothing.
