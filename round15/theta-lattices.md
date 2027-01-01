# Round 15 — Primitive theta zetas of root lattices: A₂, D₄, F₄, E₆, E₇, E₈

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round15_theta.py` **Output:** `../experiments/output_round15_theta.txt` (6.2 s, mpmath 45 dps; PARI/cypari2 exact). **Scope:** even-lattice primitive height zetas as a rational-scale family. `~/lean` was never modified; everything lives under `~/newmath`.
## 0. Verdict in one box
1. **General theta-primitive framework (classical quotient, explicit packaging).** For an even
   positive-definite lattice \(L\) of rank \(r\), with \(\theta_L(q)=\sum r_L(n)q^n\) and
   \((v,v)=2n\),
   \[
   r_L^{\rm prim}(n)=\sum_{d^2\mid n}\mu(d)r_L(n/d^2),\qquad
   Z_L^{\rm prim}(s)=\frac{Z_L(s)}{\zeta(2s)}.
   \]
   Theta modularity gives meromorphic continuation of \(Z_L\), a simple main pole at \(s=r/2\)
   with residue \((2\pi)^{r/2}/(\Gamma(r/2)\sqrt{\det L})\), and (under RH, away from
   cancellations) poles at \(s=\rho/2\) on \(\operatorname{Re}s=1/4\). Under RH + polynomial
   vertical growth, smoothing gives the sharp \(O(X^{1/4+\varepsilon})\) for rank \(\ge2\);
   unweighted counting is blocked by vertical growth (quantified below).
2. **Explicit root-lattice table.** Exact theta/\(Z_L\) formulas were verified coefficientwise
   against direct PARI `qfrep` enumeration for \(n\le60\) (0 mismatches) for A₂, D₄, E₆, E₇,
   E₈; F₄ is odd (short roots norm 1), and its even rescaling \(\sqrt2F_4\) has the same theta
   series as D₄ (verified by Hurwitz-lattice enumeration, 0 mismatches \(n\le8\)).
   - A₂: \(r=6\sum_{d\mid n}\chi_{-3}(d)\), \(Z=6\zeta(s)L(s,\chi_{-3})\).
   - D₄: \(r=24\sum_{d\mid n,\,d\ \mathrm{odd}}d\), \(Z=24(1-2^{1-s})\zeta(s)\zeta(s-1)\).
   - E₆: \(r=81\sum\chi_{-3}(n/d)d^2-9\sum\chi_{-3}(d)d^2\),
     \(Z=81\zeta(s-2)L(s,\chi_{-3})-9\zeta(s)L(s-2,\chi_{-3})\).
   - E₇: \(\theta_{E_7}=b_0+126b_1\in M_{7/2}(\Gamma_0(4))\), \(b_0\) Cohen–Eisenstein
     (\(-252\,\text{mfEH}(7/2)\) in PARI normalization), \(b_1\) the second Eisenstein basis
     element (cusp space dim 0); no Euler product.
   - E₈: \(r=240\sigma_3(n)\), \(Z=240\zeta(s)\zeta(s-3)\),
     \(r^{\rm prim}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\), \(Z^{\rm prim}=240\zeta(s)\zeta(s-3)/\zeta(2s)\).
3. **Exact primitive representation formulas.** Closed forms were proved/verified by Möbius
   inversion for \(n\le200\): A₂ \(r^{\rm prim}(n)=6\,2^{\omega_1(n)}\) iff no
   \(p\equiv2(3)\mid n\) and \(3^2\nmid n\), else 0; D₄ \(r^{\rm prim}(2^\epsilon m)=
   24m\prod_{p\mid m}(1+1/p)\) for \(\epsilon\le1\), else 0; E₈ formula above; E₆
   \(r^{\rm prim}=81A_{\rm prim}-9C_{\rm prim}\) with multiplicative local factors
   \(A_{\rm prim}(p^a)=A(p^a)-A(p^{a-2})\), same for \(C\). E₇ is non-multiplicative.
4. **Universal origin value.** Mellin inversion gives \(Z_L(0)=-1\) for every even lattice
   (the subtraction in \(\theta_L-1\) contributes a \(-1/s\) pole at 0), hence
   \[
   Z_L^{\rm prim}(0)=\frac{-1}{\zeta(0)}=2
   \]
   for every even lattice. This is a one-line observation, not a new analytic theorem.
5. **Sharp unweighted \(O(X^{1/4+\varepsilon})\) for E₈ is blocked by vertical growth.**
   On \(\operatorname{Re}s=1/4\), \(Z_{E8}^{\rm prim}=240\zeta(s)\zeta(s-3)/\zeta(2s)\)
   has \(|Z|\asymp t^{7/2+o(1)}\) under RH/Lindelöf (\(\zeta(s)\sim t^{1/4}\),
   \(\zeta(s-3)\sim t^{13/4}\) by functional equation). Truncated Perron + contour shift with
   \(|Z|\lesssim t^A\) gives exponent \(e(\sigma)=\sigma+A(k-\sigma)/(A+1)\), \(k=r/2\);
   for E₈ at \(\sigma=1/4\), \(A_{\rm RH}=7/2\) gives \(e_{\rm RH}=19/6=3.1667\)
   (convexity \(A=29/8\) gives \(118/37=3.1892\)). This is far above \(1/4\).
6. **Sharp model search: negative except the degenerate rank-1 cancellation.** The only
   rank-1 even lattice \(L=\sqrt{2m}\,\mathbb Z\) has \(\theta_L=\theta_3(q^m)\),
   \(Z_L=2m^{-s}\zeta(2s)\), so \(Z_L^{\rm prim}=2m^{-s}\): numerator growth \(A=0\) but the
   denominator cancels completely, leaving no scaled zeta zeros. For rank \(r\ge2\) the
   modular weight \(k=r/2\ge1\) forces \(t^{k-2\sigma}=t^{(r-1)/2+o(1)}\) vertical growth on
   \(\operatorname{Re}s=1/4\); no root lattice gives \(A=0\) while retaining scaled zeros.
7. **Novelty.** The quotient \(Z_L/\zeta(2s)\), Möbius inversion on squares, and scaled-zero
   mechanism are classical (Nowak, Huxley–Nowak; Kane–Xue 2024 on primitive representations
   of even-rank forms; Atlas-Lean coprime representation formalization). New here is the
   explicit uniform table for A₂–E₈ (including E₆/E₇ half-integral packaging), the universal
   \(Z^{\rm prim}(0)=2\) observation, exact special-value/corollary table, and the Perron
   exponent obstruction for E₈.
## 1. General theta primitive framework
Let \(L\subset\mathbb R^r\) be even positive-definite integral, \(Q(v)=\frac12(v,v)\in\mathbb Z\),
\(\theta_L(q)=\sum_{v\in L}q^{(v,v)/2}=\sum_{n\ge0}r_L(n)q^n\), \(r_L(0)=1\). Every
\(v\in L\setminus\{0\}\) is uniquely \(v=d\,w\) with \(d\ge1\), \(w\) primitive
(not a multiple of an integer \(\ge2\) in \(L\)). Hence
\[
r_L(n)=\sum_{d^2\mid n}r_L^{\rm prim}(n/d^2),\qquad
r_L^{\rm prim}(n)=\sum_{d^2\mid n}\mu(d)r_L(n/d^2),
\]
and in the common half-plane of absolute convergence (then by continuation)
\[
Z_L(s)=\sum_{n\ge1}r_L(n)n^{-s},\qquad Z_L^{\rm prim}(s)=\frac{Z_L(s)}{\zeta(2s)}.
\]
This is the \(d=2\) row of the degree-\(d\) rational-scale table: \(Q\) is homogeneous of degree
2 in coordinates, so the primitivity Euler factor is \(\zeta(2s)\) and the scaled zeros are
\(\rho/2\); the rank \(r\) controls the main pole \(r/2\), not the scale \(d=2\). The
smoothed theorem under RH is \(O(X^{1/4+\varepsilon})\) whenever \(Z_L\) has polynomial
vertical growth (theta modularity supplies it and smooth kernels kill \(t^A\)); unweighted
Perron needs the separate growth analysis of §3.

**Theta modularity and meromorphic continuation.** For even \(L\) of determinant \(D\) and
level \(N\), \(\theta_L\in M_{r/2}(\Gamma_0(N),\chi_D)\). The completed Mellin transform
\[
\Lambda_L(s)=(2\pi)^{-s}\Gamma(s)Z_L(s)=\int_0^\infty(\theta_L(iy)-1)y^{s-1}\,dy
\]
gives meromorphic continuation to \(\mathbb C\) with at most a simple pole at \(s=r/2\).
Poisson summation near \(y\to0\) gives
\(\theta_L(iy)\sim y^{-r/2}/\sqrt D\), hence
\[
\operatorname{Res}_{s=r/2}Z_L(s)=\frac{(2\pi)^{r/2}}{\Gamma(r/2)\sqrt D}.
\]
The quotient \(Z_L^{\rm prim}=Z_L/\zeta(2s)\) has the same pole with residue divided by
\(\zeta(r)\); if \(\rho\) is a simple nontrivial zero of \(\zeta\) with \(Z_L\) holomorphic
and nonzero at \(\rho/2\), then
\[
\operatorname{Res}_{s=\rho/2}Z_L^{\rm prim}(s)=\frac{Z_L(\rho/2)}{2\zeta'(\rho)}.
\]
Trivial zeros \(\rho=-2m\) become poles at \(s=-m\) unless cancelled. At \(s=0\), the term
\(-1\) in \(\theta_L-1\) gives \(\Lambda_L(s)\sim-1/s\), so \(\Gamma(s)\sim1/s\) yields
\(Z_L(0)=-1\) and \(Z_L^{\rm prim}(0)=2\) universally.
## 2. Explicit root lattices and primitive counts
All theta coefficients and primitive formulas below were checked against exact PARI `qfrep`
enumeration (\(n\le60\) for theta, Möbius inversion to \(n\le200\)).

| lattice | rank / det | exact \(\theta_L\) / \(Z_L(s)\) | primitive formula |
|---|---:|---|---|
| A₂ | 2 / 3 | \(r(n)=6\sum_{d\mid n}\chi_{-3}(d)\), \(Z=6\zeta(s)L(s,\chi_{-3})\) | \(6\,2^{\omega_1(n)}\) if no \(p\equiv2(3)\mid n\), \(3^2\nmid n\); else 0 |
| D₄ | 4 / 4 | \(r(n)=24\sum_{d\mid n,d\,{\rm odd}}d\), \(Z=24(1-2^{1-s})\zeta(s)\zeta(s-1)\) | \(24m\prod_{p\mid m}(1+1/p)\), \(n=2^\epsilon m\), \(\epsilon\le1\); else 0 |
| E₆ | 6 / 3 | \(r(n)=81A(n)-9C(n)\), \(A=\chi_{-3}*\mathrm{id}^2\), \(C=(\chi_{-3}\mathrm{id}^2)*1\) | \(81A_{\rm prim}(n)-9C_{\rm prim}(n)\), multiplicative local differences |
| E₇ | 7 / 2 | \(\theta_{E7}=b_0+126b_1\in M_{7/2}(\Gamma_0(4))\) | no Euler product; \(r^{\rm prim}=\sum_{d^2\mid n}\mu(d)r(n/d^2)\) |
| E₈ | 8 / 1 | \(r(n)=240\sigma_3(n)\), \(Z=240\zeta(s)\zeta(s-3)\) | \(240n^3\prod_{p\mid n}(1+p^{-3})\) |
| F₄ | odd | not even (short roots norm 1); \(\theta_{\sqrt2F_4}=\theta_{D4}\) | same as D₄ after even rescaling |

**E₆ local factors.** \(P=81\zeta(s-2)L(s,\chi)-9\zeta(s)L(s-2,\chi)\). With
\(\chi=\chi_{-3}\): \(A(p^a)=\sum_{j=0}^a\chi(p)^{a-j}p^{2j}\),
\(C(p^a)=\sum_{j=0}^a\chi(p)^jp^{2j}\) (and \(A(3^a)=9^a\), \(C(3^a)=1\));
\(A_{\rm prim}(p^a)=A(p^a)-A(p^{a-2})\), same for \(C\). First primitive values
\(r^{\rm prim}_{E6}(1..8)=(72,270,720,864,2160,2214,3600,4320)\), matching Möbius inversion.

**E₇ details.** The Cohen–Eisenstein series \(b_0\) has coefficients
\(b_0=1+56q^3+126q^4+576q^7+756q^8+\cdots\), with the standard formula
\(b_0(n)=\zeta(-5)^{-1}L(-2,\chi_{-D_0})\sum_{d\mid f}\mu(d)\chi_{-D_0}(d)d^2\sigma_5(f/d)\)
for \(n=D_0f^2\equiv0,3\pmod4\). The second Eisenstein basis vector starts
\(b_1=q+6q^2+16q^3+32q^4+60q^5+92q^6+\cdots\). The first E₇ primitive values are
\((126,756,2072,4032,7560,11592,16704,24192,31752,39816,\ldots)\). Half-integral weight is
genuinely different: no zeta/Dirichlet \(L\)-product collapse is expected.
## 3. Special values, E₈ summatory, vertical growth and Perron exponents
Exact values (verified to 44–45 digits in the script):

| lattice, \(s\) | \(Z_L^{\rm prim}(s)\) exact |
|---|---|
| A₂, 2 | \(40\sqrt3\,\pi^{-2}\,\mathrm{Cl}_2(\pi/3)=7.124623673155\ldots\) |
| D₄, 1 | \(-72\log2/\pi^2=-5.056595479633\ldots\) |
| D₄, 3 | \(2835\,\zeta(3)/\pi^4=34.98473586277\ldots\) |
| D₄, 4 | \(2205\,\zeta(3)/\pi^4=27.21035011549\ldots\) |
| E₆, 0 | \(2\) (universal) |
| E₆, 2 | \(-45(81L(2,\chi_{-3})+\pi^2)/\pi^4=-33.79540305850\ldots\) |
| E₈, 0 | \(2\) (universal) |
| E₈, 2 | \(-300/\pi^2=-30.39635509270\ldots\) |
| E₈, 5 | \(3742200\,\zeta(5)/\pi^8=408.9559320326\ldots\) |
| E₈, 6 | \((162162000/691)\,\zeta(3)/\pi^6=293.4248122289\ldots\) |

Main residues/summatory constants (using \(\operatorname{Res}Z/(r/2)\)): A₂
\(12/(\pi\sqrt3)\); D₄ \(180/\pi^2\); E₆ \(1260\sqrt3/\pi^3\); E₇
\(\operatorname{Res}Z_{E7}=64\pi^3/15\), primitive residue \(64\pi^3/(15\zeta(7))\),
summatory constant \(128\pi^3/(105\zeta(7))=37.4851538\ldots\); E₈ residue \(25200/\pi^4\),
summatory constant \(6300/\pi^4=64.6756882045\ldots\) (matches Round 14).

**E₈ direct summatory check.** With \(r_{\rm prim}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\),
\(N(X)=\sum_{n\le X}r_{\rm prim}(n)\) gives \(N(X)/((6300/\pi^4)X^4)\):
\(1.2238,1.1069,1.0422,1.0214,1.0105,1.00417,1.00212,1.00104\) at
\(X=10,20,50,100,200,500,1000,2000\), tending to 1. The residual at finite \(X\) is
dominated by the Euler–Maclaurin boundary \((\operatorname{Res}^{\rm prim}/2)X^3
=(12600/\pi^4)X^3\approx129.351X^3\) (observed \(\sim134.5\) at \(X=2000\)); the
\(X^{1/4}\) zero oscillation is buried beneath this polynomial term.

**Vertical growth and contiguous Perron exponents.** On \(\operatorname{Re}s=\sigma=1/4+\varepsilon\),
assume \(|Z_L^{\rm prim}(s)|\le C t^A\). Truncated Perron with initial line
\(c=k+1/\log X\) (\(k=r/2\)) balances the truncated error \(X^k/T\) against the shifted
vertical integral \(X^\sigma T^A\), giving
\[
e(\sigma)=\sigma+\frac{A(k-\sigma)}{A+1}.
\]
Under RH/Lindelöf for the relevant zeta/Dirichlet factors, \(A_{\rm RH}=k-2\sigma=k-1/2\);
convexity uses standard factor bounds. Results (target \(1/4\)):

| \(L\) | \(r\) | \(k=r/2\) | \(A_{\rm RH}\) | \(e_{\rm RH}\) | \(A_{\rm conv}\) | \(e_{\rm conv}\) |
|---|---:|---:|---:|---:|---:|---:|
| A₂ | 2 | 1 | 1/2 | 1/2 | 3/4 | 4/7 = 0.5714 |
| D₄ | 4 | 2 | 3/2 | 13/10 = 1.3 | 13/8 | 4/3 = 1.3333 |
| E₆ | 6 | 3 | 5/2 | 31/14 = 2.2143 | 21/8 | 65/29 = 2.2414 |
| E₈ | 8 | 4 | 7/2 | 19/6 = 3.1667 | 29/8 | 118/37 = 3.1892 |

Numerical sample for E₈ at \(s=1/4+it\) gives
\(|Z_{E8}^{\rm prim}|/t^{7/2}=0.5515,0.3079,0.0532,0.1468,16.26,0.4568,0.4218\)
at \(t=10,20,50,100,200,500,1000\): no decay, and \(t=200\) already exceeds the naive
\(t^{7/2}\) envelope. Thus the vertical growth of \(\zeta(s)\zeta(s-3)\) (from the pole
factor \(\zeta(s-3)\) under functional equation) blocks the sharp unweighted
\(O(X^{1/4+\varepsilon})\) under RH; only the smoothed version is immediate.

**Sharp unweighted model search.** To obtain \(e=1/4\) from Perron one needs \(A=0\),
i.e. subpolynomial numerator on \(\operatorname{Re}s=1/4\). Among even lattices:
- rank 1: \(L=\sqrt{2m}\,\mathbb Z\), \(Z_L=2m^{-s}\zeta(2s)\), so \(Z_L^{\rm prim}=2m^{-s}\)
  has \(A=0\) but the denominator cancels exactly; there are no scaled zeros and no nontrivial
  error (primitive vectors are just \(\pm\sqrt{2m}\)).
- rank \(r\ge2\): weight \(k=r/2\ge1\); the functional equation maps \(\sigma=1/4\) to
  \(k-\sigma\ge3/4\), and the gamma/size accounting gives \(t^{k-2\sigma}=t^{(r-1)/2+o(1)}\)
  growth even under GRH/Lindelöf (explicit for A₂–E₈ above). Hence no root lattice or holomorphic
  weight-\(k\ge1\) theta form yields subpolynomial growth while keeping the \(\zeta(2s)\)
  denominator nonzero. The obstruction is structural, not an artifact of E₈.
## 4. Literature and novelty audit (web checked 2026-12-30)
- **Primitive lattice points / quotient by \(\zeta(2s)\):** Nowak, Pacific J. Math. 179
  (1997) 163–173 and Czechoslovak Math. J. 55 (2005) 519–530 use exactly
  \(Z_D(s)/\zeta(2s)\), Möbius inversion, and Perron with zeros of \(\zeta\); Huxley–Nowak,
  Acta Arith. 76 (1996) 271–283 treat primitive points in convex domains. They already explain
  the sharp \(X^{1/4}\) obstruction for \(d=2\).
- **Primitive representation numbers of quadratic forms:** Kane–Xue, “Eisenstein series part
  of the primitive representations for even rank quadratic forms”, arXiv:2303.18071, Involve
  17 (2024) 771–794: relation between primitive and non-primitive representation numbers and
  Eisenstein parts, with Möbius inversion. This is the closest prior art for the even-rank
  framework (covers E₆, E₈; odd-rank E₇ falls outside their even-rank theorem).
- **Formalization prior art:** Meta/Atlas-Lean `CoprimeRepresentationCount.lean` formalizes
  the binary-form identity connecting coprime representations to \(Z(s)/\zeta(2s)\); Mathlib
  and TauCeti theta-series roadmaps formalize A₂/D₄ theta identities.
- **Classical theta formulas:** E₈ = E₄, A₂/D₄ formulas, E₆ eta quotient / Eisenstein
  decomposition, E₇ Cohen–Eisenstein (Conway–Sloane; OEIS A004007, A004008, A003781; Cohen
  1975; PARI `mfEH`). These are not new.
- **New here (honest):** the uniform primitive-zeta table for A₂–E₈ with exact local formulas and direct verification; the E₇ half-integral packaging; the universal \(Z_L^{\rm prim}(0)=2\); exact value table (including E₈ \(s=2\) \(-300/\pi^2\) and the \(s=5,6\) values); the Perron exponent table and the clean statement that \(A=0\) is impossible for rank \(\ge2\) while rank-1 A₁ cancels. No new L-function, no new Euler-product theorem, no proof of RH or of the sharp unweighted \(O(X^{1/4+\varepsilon})\) is claimed.
## 5. Reproduce / caveats
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round15_theta.py > experiments/output_round15_theta.txt
```

All numerical identities are finite coefficient checks (exact integers to \(n\le60/200\) or 45-dps analytic evaluations), and the Perron exponents are conditional on RH/GRH or standard convexity plus the usual truncated-Perron contour hypotheses. `~/lean` was read-only and untouched; no formal verification was performed in this round.
