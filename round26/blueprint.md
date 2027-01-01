# Round 26+ AI Agent Research Blueprint: Pushing newmath into Unexplored Territory

Frontier 1: Breaking the Abelian Barrier — Non-Genus S_3 Cusp Forms via h(-23)=3 Forests.
- K=Q(sqrt(-23)), h(-23)=3; forms Q1=x^2+xy+6y^2, Q2=2x^2+xy+3y^2, Q3=2x^2-xy+3y^2.
- Claim: signed combination Z_Q1 - 1/2(Z_Q2+Z_Q3) kills s=1 pole and isolates nonabelian S3 Artin L 2 L(s,f23), f23=eta(tau)eta(23tau) weight1 level23 cusp form.
- Task: construct three generalized Berggren/conway-topograph forests up to norm 1e5; verify coeff match eta product; run Mellin-cosine detector on Z_23^cusp without pole subtraction to extract first 10 zeros of GL2 cusp form L.

Frontier 2: Probing BSD via Harmonic-Weighted 3D Quadruples.
- Unweighted Hurwitz zeta Eisenstein; weight by harmonic polynomial P_k(a,b,c) degree k=2,3,4 gives weight k+3/2 cusp forms; Shimura/Waldspurger central L-values of elliptic curve twists; BSD rank.
- Task: generate primitive quadruples d<=1e4; compute c_P(d)=sum P_k(a,b,c); test decomposition into known newform L-functions (N=11,14,15,32); identify rational scaling alpha to central point 1/2.

Frontier 3: Thin-Group Spectral Gaps & Pollicott-Ruelle Resonances of Fractal Sub-Monoids.
- sigma_a({A,C}*) = delta_AC ~ 0.703 (beta) <1; secondary poles resonances in 0<Re s<delta; spectral gap; phase diagram for restricted words ({A,B}*, {B,C}*, no B^2, no A^k k>3, Fibonacci constraints).
- Task: discretize Ruelle transfer operator L_s f(x)=sum g'(x)^s f(g(x)) on [0,1] via Chebyshev collocation N=40; zeros of det(I-L_s)=0 in Re[0,1], Im[0,30] for {A,C}*, {A,B}*, {A,B,C}*; map spectral gap.

Frontier 4: Jumping to 8D Octonions (E8) & Isolating Ramanujan Delta.
- Normed division algebra ladder R->C (Z[i]) -> H (Hurwitz) -> O (E8 lattice maximal order).
- E8 norm zeta 240 zeta(s) zeta(s-3) (theta E8=E4). In 16D even unimodular E8⊕E8 vs D16+ same theta up to weight8; compare 24D Leech vs Niemeier to cancel Eisenstein poles and isolate Ramanujan Delta L(s,Delta)=sum tau(n)n^-s.
- Task: verify primitive sieve Z_E8^prim=240 zeta(s)zeta(s-3)/zeta(2s); rational scale alpha=1/4,1/2; test 24D Leech vs E8^3 difference to recover tau(n) 1,-24,252,-1472; probe Ramanujan-Petersson tau(p)<=2p^(11/2).

Frontier 5: New Lean 4 theorem (ParabolicSubmonoid.lean and TwinForestD5.lean).
- Formalize sigma_a({A,C}*)<1 via explicit finite-depth contraction sum c(w)^(-sigma0)<1 for rational sigma0 in (0.71,0.95) using interval arithmetic.
- Formalize D=5 twin-forest difference Z_F1 - Z_F2 = 2 L(s,chi_-4)L(s,chi_5).
