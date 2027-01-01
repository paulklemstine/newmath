# Round 27 audit of the Round 26 synthesis paper and Round 27 plan

**Date:** 2026-12-31. **Targets:** `round27/latest-paper.tex` (150 lines), `round27/plan.md` (27 lines).
**Verification:** `experiments/round27_audit.py` -> `experiments/output_round27_audit.txt`.
Cross-checked against
`round26/{SUMMARY,latest-audit,frontier1-d23,frontier2-harmonic-quads,frontier3-ruelle,frontier4-e8-delta,lean-parabolic}.md`,
`round25/{SUMMARY,forest-d5-audit,hurwitz-waldspurger-audit}.md`,
`paper/pythagorean-trees-rational-scaling-audited-v25.tex`, `ERRATA.md`.
`~/lean` read-only, untouched. **Corrected LaTeX:** `paper/pythagorean-trees-rational-scaling-audited-v26.tex` (503
lines), identical `round27/latest-paper-corrected.tex`.

## 0. Verdict box
The draft is much cleaner than Round 25 but still has **five fatal/conceptual problems and multiple fixable
overclaims**:
1. **D=23:** `(1/2)(Z_Q1-Z_Q2)=L(s,f23)` is correct (equiv. `Z_Q1-(1/2)(Z_Q2+Z_Q3)=2L(s,f23)`); `Q2=Q3`, local
factors, entire `L(s,f23)` are correct. But "signed forest difference"/"three forest classes" is false (no forests;
graphs have cycles/multi-parents; maximal-order forms vs disc `-92` order), and the spectral remark "direct
Mellin-cosine extraction without residue subtraction" is wrong: raw cosine sums give **dips**, not peaks; zeros are
zeros, not poles. Use smoothed `-L'/L` (or `-F'/F` with denominator subtraction). Primitive series has `1/zeta(2s)`
poles at `rho/2` and a zero at `1/2`.
2. **Harmonic quadruples:** weight `k+3/2` on `Gamma_0(4)` is right; `P4=a^4+b^4+c^4-3 sum a^2b^2=H4/2` is harmonic
and `theta_P4=6f_{11/2}` correct (`theta_H4=12f_{11/2}`). But "positive octant/character twists unlock lower cusp
forms k=1,2,3" is false: `S_{5/2}=S_{7/2}=0` on `Gamma_0(4)`; `S_{9/2}` exists abstractly but full-shell `Z^3`
vanishes; partial-sector sums are not standard full-lattice harmonic theta series; Shimura lift has weight `2k+2`
(`4,6,8,10`), never weight 2 for `k>0`; only `k=0` gives weight 2 (`theta_3^3` Eisenstein). No
elliptic/Waldspurger/BSD link. Missing: `C_H4(s)=12L(g,s)/L(s-4,chi_-4)`, primitive `/zeta(s-4)`.
3. **Ruelle:** `delta_AC~0.703` remains **wrong**; correct `delta_AC=0.8289509287 +/- 2e-9` (Round 26 block-induced
operator; computer-assisted window `[0.80,0.86]`). Maps/signs/intervals are correct. `{A,C}*` abscissa = Hausdorff
dimension is valid (`c(w)=4(1+u_w^2)/|F_w'(1/2)|`); leading eigenvalue 1 expected for induced compact operator. But
**spectral gap is not proved**; resonances are finite-window numerical; raw `L_s` non-compact with spurious near-1
cluster; continuation below `Re s=1/2` unproved; high-frequency root tentative. `<A,C,B>` orientation-preserving
subgroup is `PSL_2(Z)`, not `Gamma_0(4)`.
4. **E8/octonions:** theta/residue identities correct (`Z_E8=240 zeta(s)zeta(s-3)`, residue `8pi^4/3`;
`Z_E8^3-Z_Leech=720L(Delta)`). But "maximal integral order of octonions is E8" is misleading: octonions are
nonassociative; integral octonions/Coxeter-Kirmse model E8 but no associative maximal order/octonion ideal zeta. Theta
identities are classical Siegel-Weil/Niemeier. Primitive Leech difference `-720L(Delta,s)/zeta(2s)` is not entire
(poles `rho/2`), Delta zeros at `Re s=6` unnormalized.
5. **Lean:** `ParabolicSubmonoid.lean` proves `Summable` at exponent `49/50` (`sigma_a<=49/50=0.98<1`), not sharp
`delta`, leading eigenvalue, resonances, or gap. `TwinForestD5.lean` is finite `ZMod 2` Fourier/local-coefficient
algebra only; NOT analytic twin-forest formula/pole cancellation. `BoundaryCorrection` coefficient-level only;
`PerronKernel` algebraic bound only (no Perron/residue/Mellin decay); `GlnArtin` existential/conditional;
`RootSystemHeightZeta` non-simply-laced errata remain; `native_decide` stays in `mzv/ShuffleTwoTwo` and copied
`BerggrenPellComplete`.
Draft table errors: **"Twin Forest Diff. (D=5,h=2): 2L(s,chi_-4)L(s,chi_5); entire"** wrong (missing
`(1-2^-s)(1-5^-s)zeta(2s)`; not entire); **"Unweighted Hurwitz ... poles s=2,1"** wrong (`s=1` removable, `-12log2`);
**"Parabolic ... gap>0"** unproved; **"Cubic Forest Diff."** should be class-character Epstein combination, not
forest; D=23 primitive factor `1/zeta(2s)` absent.

## 1. Audit of `round27/latest-paper.tex`
### 1.1 D=23 theorem, proof and spectral remark
- **Correct:** `K=Q(sqrt(-23))`, `w=2`, `h=3`, `Cl=C_3`; reduced forms `Q1=x^2+xy+6y^2`, `Q2=2x^2+xy+3y^2`,
`Q3=2x^2-xy+3y^2`, `Q2(x,y)=Q3(x,-y)` so `Z_Q2=Z_Q3`. Each `Z_Qi` residue `2pi/sqrt(23)`; signed difference cancels.
`f23=eta(tau)eta(23tau)=q-q^2-q^3+q^6+q^8-...` weight-1 level23 nebentypus `chi_-23`; `L(s,f23)=L(s,chi)` order-3
class character is irreducible `S_3` Artin L of `Ind_K^Q chi`, splitting field `x^3-x-1`. Coefficients verified to
`n<=10^5` (all-rep and primitive, zero mismatches).
- **Formula check:** all-rep series: `Z_Q1-(1/2)(Z_Q2+Z_Q3)=Z_Q1-Z_Q2=2L(s,f23)`, hence `(1/2)(Z_Q1-Z_Q2)=L(s,f23)`;
displayed formula is consistent; also state symmetric form. Primitive:
`Z_Q1^prim-(1/2)(Z_Q2^prim+Z_Q3^prim)=2L(s,f23)/zeta(2s)`; first difference at `n=4` (`a4=0`, `b4=-1`). Draft omits
primitive factor.
- **Fix wording:** no three generalized Berggren forests. Primitive square counts = `c_Qi(c)` for `23 nmid c`, `0` for
`23|c`; reflection graphs have cycles/multiple roots/multi-parents. `a^2+23b^2=c^2` belongs to nonmaximal order
`Z[sqrt(-23)]`, disc `-92`, forms `[1,0,23],[3,+/-2,8]`, not maximal order disc `-23` forms `Q1,Q2,Q3`. Say "signed
class-character Epstein-zeta/theta combination".
- **Fix spectral remark:** no `s=1` pole leakage for `a23=1/2(r_Q1-r_Q2)` since `L(s,f23)` entire, but raw cosine sums
show **dips** at zeros; extraction needs `-L'/L` or smoothed explicit formula. Primitive `b=(c_Q1-c_Q2)/2` gives
`F=2L(f23)/zeta(2s)` with poles `s=rho_zeta/2` (`Re=1/4` under RH), zero at `1/2`, no `s=1` pole; `-F'/F` has false
`t=0` peak removed by `-L'/L`. Ten zeros matched within 0.25 at `X=5e5` in finite-`X` experiment; numerical evidence,
not GRH/zero-list proof. Root number `+1`, `L(1/2)=0.174036326988!=0`; first zeros
`5.11568,7.15926,8.88140,...,18.08066`.
- **Lean D=23:** target coefficient-level/formal Dirichlet algebra (`Q3=Q2` via y->-y, class-character
coefficients/local factors), not analytic "cancellation of s=1 pole"; analytic convergence/entire continuation
unformalized.

### 1.2 Harmonic quadruples
- **Correct:** homogeneous harmonic `P_k` degree `k>=1` on `Z^3` gives `Theta_{P_k}` weight `k+3/2` on `Gamma_0(4)`
(standard theta multiplier; trivial nebentypus even `k`), cuspidal for `k>0` whenever nonzero. Full-shell `O_h` kills
`k=1,2,3`: odd degree under `v->-v`; no degree-2 invariant harmonic; `dim S_{5/2}=dim S_{7/2}=0`; `S_{9/2}` dim1
abstractly but all full-shell degree-3 theta vanish. Lowest nonvanishing invariant harmonic degree 4:
`H4=5(a^4+b^4+c^4)-3(a^2+b^2+c^2)^2=2P4`, `P4=a^4+b^4+c^4-3(a^2b^2+b^2c^2+c^2a^2)`, `Laplacian P4=0`.
`theta_H4=12f_{11/2}`, `theta_P4=6f_{11/2}`, `f_{11/2}=q-2q^2-8q^3+16q^4+20q^5-36q^6-32q^8-75q^9+220q^10+...` spans
1-dim `S_{11/2}(Gamma_0(4))`. Verified in `round27_audit.py`.
- **Fix overclaim:** "positive octant/character twists break O_h and unlock lower weights k=1,2,3 ... Shimura lifts
... Waldspurger encode central L-values L(E_D,1) of elliptic curve twists" false/unsubstantiated. Partial-sector sums
are not standard lattice theta series; `S_{5/2}=S_{7/2}=0` on `Gamma_0(4)`; `S_{9/2}` lifts to weight 8, not weight 2.
For `lambda=k+3/2=(k+1)+1/2`, Shimura weight `2k+2` (`4,6,8,10`); only `k=0` gives weight 2, where `theta_3^3` pure
Eisenstein (`M_{3/2}=1`, `S_{3/2}=0`, `S_1(theta_3^3)=(1/4)theta_H`). Waldspurger for `f_{11/2}` concerns weight-10
twists of level-2 newform `g` at center `s=5`, not elliptic curves.
- **Add missing exact identity:** `C_H4(s)=12L(g,s)/L(s-4,chi_-4)`, primitive `C_H4^prim=C_H4/zeta(s-4)`, convergent
`Re s>11/2`; local factors at `p=2` and odd `p` as in `frontier2`; `theta_H4(d^2)=12b(d)`, primitive height
coefficients `sum_{k|d} mu(k)k^4 c_H4(d/k)` (zero even `d`). Distinguish shell index `n` from height `d`.

### 1.3 Ruelle / `{A,C}*`
- **Correct:** `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`; `M_A,M_C` det1 tr2 parabolic, `M_B`
det-1 eigenvalues `1+/-sqrt2`; `g_A=1/(2-x)`, `g_B=1/(2+x)`, `g_C=x/(1+2x)`; disjoint partition
`[0,1/3],[1/3,1/2],[1/2,1]`. `<A,C>=Gamma_theta=<S,T^2>` index 3 in `PSL_2(Z)`, conjugate to `Gamma_0(2)`, full-circle
limit set dim1. Semigroup `Lambda_AC` parabolic Cantor; `c(w)=4(1+u_w^2)/|F_w'(1/2)|` makes height abscissa = `dim_H
Lambda_AC` = pressure zero.
- **Fatal constant:** `delta_AC~0.703` wrong; correct `0.8289509287 +/- 2e-9` (hp `0.82895092865`; window
`[0.80,0.86]`). `lambda(0.80,M=80)=1.0689>1` already excludes `.703`; `.703` fits coarse truncated block `M~7-8`.
Finite sub-IFS `s20=0.774892, s40=0.797783, s80=0.810509, s120=0.815254`.
- **Scope fix:** do not state leading eigenvalue/spectral gap as theorem. Raw `L_s` non-compact at endpoints;
Chebyshev collocation gives spurious near-1 cluster; use compact induced run-block operators. Numerical resonances
(`0.37229157` real, `0.3153+13.9878i`, ...) and finite-window gaps (`AB` `0.28093411`, `AC` `0.45666` or `0.3613` if
tentative `0.4676+25.0023i` confirmed) are numerical observations. Continuation below `Re s=1/2` uses meromorphic
Hurwitz-zeta continuation, not absolutely convergent operator sums; asymptotic gap unproved. No Maass/`Gamma_0(4)`
claim: with `B`, orientation-preserving subgroup contains `N=M_B M_A M_B^{-1}` outside `Gamma_theta`; index 3 prime =>
all `PSL_2(Z)`.

### 1.4 E8 / Leech / Octonions
- **Correct:** `theta_E8=E4=1+240 sum sigma_3(n)q^n`; `Z_E8=240 zeta(s)zeta(s-3)` (`Re s>4`), abscissa 4, residue `240
zeta(4)=8pi^4/3`; primitive `240 zeta(s)zeta(s-3)/zeta(2s)`, residue `25200/pi^4`. `M_12(SL_2(Z))` 2D spanned by
`E4^3,Delta`; `theta_{E8^3}=E4^3`; `theta_Leech=E4^3-720Delta`; `(1/720)(Z_{E8^3}-Z_Leech)=L(s,Delta)`,
`tau(1..)=1,-24,252,-1472,4830,...`. Sign/normalization correct; `L(s,Delta)` entire (classical, not new L-function or
Ramanujan-Petersson proof).
- **Fix octonion wording:** four normed division algebras, but lattice ladder is not maximal-order ladder for `O`.
Octonions nonassociative; integral octonions/Coxeter-Kirmse model E8 (240 units/roots) but no associative maximal
order or octonion ideal zeta distinct from `Z_E8`. Associative bridge `E8 ~ {(alpha,beta) in H^2 : alpha = beta mod
(1+i)H}` verified shells `n<=6`. Classical Siegel-Weil/Niemeier identities.
- **Primitive quotient:** `Z_Leech-Z_{E8^3}=-720L(Delta,s)`; divide by `zeta(2s)` gives `Q=-720L(Delta,s)/zeta(2s)`,
meromorphic: no main pole `s=12` or `s=1`, poles `rho/2`, zero at `1/2` and `0`, regular negative integers; Delta
zeros at `Re s=6` unnormalized. All-rep table row `720L(Delta)` okay if called un-sieved; primitive not entire.

### 1.5 Lean claims and exact scope
- `ParabolicSubmonoid.lean` (2134 lines): standard axioms, no `sorry/admit/native_decide`; `parabolic_height_summable
: Summable (fun w : List Bool => (height w)^(-(49/50)))`. Gives `sigma_a({A,C}*)<=49/50=0.98<1`, convergence/no pole
at `s=1`; not exact `delta`, leading eigenvalue, resonances, continuation, or gap.
- `TwinForestD5.lean` (112 lines): finite `ZMod 2` character orthogonality, `classDifference_eq_weighted_char`,
totalization, split local-factor identity; NOT analytic twin-forest formula, resolvent/pole cancellation, class
number, or convergence. Draft's "algebraic/analytic structure ... locking in genus pole cancellation"
false/overstated.
- `BoundaryCorrection.lean`: finite D4 orbit/coefficient identity only; no convergence, analytic Dirichlet equality,
Dedekind product, residue, or Euclid-triple bijection.
- `PerronKernel.lean`: algebraic identity + `4/(1+|t|)` bound only; no analytic Perron, residue `pi`, zero resonances,
Gaussian/Mellin decay.
- `GlnArtin`: existential Hilbert fields, conditional `Quad5/Quad23ClassNumberInputs`, no analytic L/Chebotarev.
`RootSystemHeightZeta.lean`: transposed non-simply-laced `C2,G2,B2,B3,C3` errata per `ERRATA.md`. `RationalScale/`
algebraic only. `BerggrenHyperbolicGeodesics` copied Catalog. `mzv/ShuffleTwoTwo` and copied `BerggrenPellComplete`
use `native_decide`. No analytic/spectral/quadruple/area/class-number theorem formally verified.

## 2. Audit of `round27/plan.md`
### Investigation 1 — D=23 zeros, D=47 class-character forests
- **1A false premise:** no `s=1` residue subtraction needed since `L(s,f23)` entire, but raw Mellin-cosine sums show
**dips** at zeros; zeros not poles. Claim "resolves first 15 zeros to `|Delta gamma|<0.05` at `X=1e5`" unsupported;
use smoothed `-L'/L` or `-F'/F` with `zeta(2s)` term removed. Frontier 1 only matched 10 zeros within 0.25 at `X=5e5`;
smoothing/truncation shifts. "Higher SNR than Gaussian tree same cutoff" unbenchmarked. Sign-shuffle/5-sigma controls
fine with peak/log-derivative detector.
- **1B verified/fix wording:** `qfbclassno(-47)=5`, `Cl=C5`, Hilbert class field Galois `D5` order10. Reduced forms
`[1,1,12],[2,+/-1,6],[3,+/-1,4]` = 5 forms; `Z_[a,-b,c]=Z_[a,b,c]` -> only **3 distinct** Epstein series (principal +
two conjugate pairs), not three classes/forests. Combinations `(1/2)Z0+cos(2pi/5)Zpair1+cos(4pi/5)Zpair2` and
analogous `cos(4pi/5)`; weights sum `1/2+c1+c2=0`, cancelling `s=1` pole. PARI: `dim S_1(Gamma_0(47),chi_-47)=2`, all
dihedral; coefficients in `Z[(1+sqrt5)/2]`, Galois-conjugate weight-1 forms. Nonabelian dihedral `D5` Artin
L-functions. `a^2+47b^2=c^2` lives over `Z[sqrt(-47)]` order disc `-188` (h=5, different forms) vs maximal disc `-47`;
state order/forms.
- **Lean:** `CubicForestD23.lean` should formalize finite class-character/formal series identity and `Q3=Q2`
bijection, not analytic pole cancellation; no forest theorem.

### Investigation 2 — BGS super-approximation and bracket
- **BGS misapplied:** Bourgain-Gamburd-Sarnak (2011) is uniform spectral gap/expanders for congruence covers of
hyperbolic surfaces/thin subgroups, not Pollicott-Ruelle transfer operators of a Möbius IFS on `[0,1]` twisted by
`SL_2(F_p)`. It does not imply "new resonances stay bounded away from `delta_AC` by uniform `epsilon_0` independent of
`p`". `<A,C>=Gamma_theta` is a lattice (index3), not thin. Define twisted operator precisely (e.g. matrix/permutation
representation on `P^1(F_p)`); treat `p`-uniform gap as conjecture/experiment, not BGS corollary.
- **2B:** ordering of `delta/gap` and "parabolic-only `{A,C}*` largest relative gap-to-dimension ratio" is
finite-window numerics (AC ratio ~0.55 using `0.3723`, or ~0.44 if `0.4676` kept; AB ~0.39); not theorem.
- **Fatal bracket:** "Lean two-sided bracket `0.68<delta_AC<0.72`" contradicts true `0.8289509287`;
`lambda(0.80,M=80)=1.0689>1` proves `delta_AC>0.80`. Correct target: rigorous interval containing true value, e.g.
`0.82<delta_AC<0.84` (or safe `[0.80,0.86]`) via interval arithmetic/block-IFS tails; do not claim exact `delta`.
Existing Lean only upper bound `<=0.98`.

### Investigation 3 — Tunnell / BSD via quadruple harmonics
- **False premise/object mismatch:** Tunnell's theorem uses fixed positive-definite ternary forms `2x^2+y^2+8z^2` and
`2x^2+y^2+32z^2` (parity variants) at squarefree `n`, criterion `2A_n=B_n` (congruent number) and `(2A_n-B_n)^2`
proportional to `L(E_n,1)/sqrt(n)` (Waldspurger); converse conditional on BSD. It does NOT use Pythagorean quadruple
shells `a^2+b^2+c^2=d^2`, harmonic degree `k=1,2` shell sums, or ad hoc "quadratic character twists
`chi(a,b,c)`"/octant restrictions. Partial-octant sums break `O_h` but are not standard theta series; `dim S_{5/2}=dim
S_{7/2}=0` on `Gamma_0(4)`, `S_{9/2}` lifts to weight8 not weight2; only `k=0` weight3/2 and `theta_3^3` Eisenstein
(`S_{3/2}=0`). "Vanish iff analytic rank>=1" overstates conditional Tunnell criterion; analytic rank vs algebraic rank
with BSD/Sha caveats. Reject as harmonic quadruple prediction; if kept, test actual Tunnell ternary forms separately
as known benchmark, no new BSD derivation.

### Investigation 4 — E8 degree-8 invariant harmonic P8
- **Verified mathematically/computationally; keep.** `W(E8)` generator degrees `{2,8,12,14,18,20,24,30}`; unique
`W(E8)`-invariant harmonic degree8 (degree2 `||x||^2` not harmonic; degrees4,6 invariants powers of norm; degree8
invariant space dim2, harmonic line dim1). Explicit `P8(x)=sum_{alpha in E8 roots}(alpha.x)^8-30||x||^8` (since `Delta
sum = 112*30||x||^6 = Delta(30||x||^8)`). Rank8 harmonic theta weight `8+4=12` on `SL_2(Z)`, positive degree cuspidal,
in `S_12=C Delta`. Direct shell enumeration in `round27_audit.py`: `c_P8(n)=34560*(1,-24,252,-1472,4830)` for
`n=1..5`, matching `tau(n)` ratios exactly. Classical harmonic theta/invariant theory, not new Ramanujan-Petersson
proof; plan's falsification test and math sound.

### Investigation 5 — Maass eigenvalues and Berggren periods
- **Fatal group mismatch:** periodic words `A,B,C` do NOT generate `Gamma_0(4)`. `<A,C>=Gamma_theta` index3 in
`PSL_2(Z)` (conjugate `Gamma_0(2)`); adding orientation-reversing `B` gives orientation-preserving subgroup `PSL_2(Z)`
(verified: `N=M_B M_A M_B^{-1}` outside `Gamma_theta`, index3 prime). Selberg trace formula for `Gamma_0(4)\H^2`
cannot be applied to periodic Berggren words; three-branch Ruelle/reflection operator belongs to theta/reflection
orbifold or `PSL_2(Z)` extension. Round25/26 already found no new Maass eigenvalues here.
- **Eigenvalue check (LMFDB `maass_newforms` level4):** first `Gamma_0(4)` newform `r1=3.70330780122` (symmetry `-1`,
Fricke `-1`) correct. `r2=5.1386` WRONG: next level-4 values `5.87935415776` (sym `+1`), `6.62042287384`,
`8.04247759169`, `8.52250301688`, `9.93491995937`, ... No `5.1386` in level4 (nor level1 first `9.5337`, level2 first
`5.4173`, level3 first `4.3881`). Symmetry/parity essential for trace test functions.
- **Protocol errors:** `l(w)=2 arccosh(1/2|tr M_w|)` is real hyperbolic length only for `PSL_2(R)` elements (`det=1`,
`|tr|>2`); pure parabolic words give length0; odd-`B` words det=-1 orientation-reversing not closed geodesics;
arbitrary words overcount nonprimitive/conjugate geodesics. Trace formula needs primitive hyperbolic conjugacy classes
with correct centralizer weights; `B,AB,ABC` are not closed geodesics as stated. "Angular harmonics `e^{4ik theta}`
isolates holomorphic CM" undefined/unsupported—remove unless precise theorem supplied. Reject `Gamma_0(4)` Maass
hypothesis; if kept, use correct `PSL_2(Z)`/reflection orbifold primitive geodesics against known `PSL_2(Z)` values
(`9.5337,12.1730,13.7798,...`), or actual `Gamma_0(4)` generators and LMFDB values (`3.7033078,5.8793542,...`).

## 3. Corrected Round 27 plan (audited premises)
1. **D=23/D=47 class-character cusp forms (no forests).** D=23: formalize coefficient-level `Q3=Q2` and
`Z_Q1-(1/2)(Z_Q2+Z_Q3)=2L(s,f23)` (primitive `/zeta(2s)`); test zeros via smoothed `-L'/L`/explicit formula, raw
cosine dips only diagnostic, finite-`X` error bars; no forest language/unsupported 15-zero claim. D=47: use
maximal-order forms `[1,1,12],[2,+/-1,6],[3,+/-1,4]`; define two real combinations `(1/2)Z0+cos(2pi/5)Z1+cos(4pi/5)Z2`
and `cos(4pi/5)` counterpart; verify coefficients in `Z[(1+sqrt5)/2]`, zero `s=1` residue; distinguish order disc
`-188` for `a^2+47b^2=c^2`; Lean only finite coefficient/class-character identities.
2. **Thin-group transfer operators (experimental, no BGS corollary).** Define twisted finite-level operator precisely
(on `P^1(F_p)`/finite cover); run `p=5,7,11,13,17,19`; report `sigma_1(p)`/gaps numerically; treat uniform gap as
conjecture (BGS not applicable; `<A,C>` lattice not thin). Lean: replace false `0.68<delta<0.72` by rigorous interval
around `0.8289509287`, e.g. aim `0.82<delta<0.84` (or safe `[0.80,0.86]`); keep `49/50` summability.
3. **Tunnell/BSD benchmark (scope fix).** If kept, implement actual Tunnell ternary forms and criterion
`2A_n=B_n`/conditional BSD; do not identify with harmonic quadruple shells/octant twists. Quadruple harmonic work
limited to exact `theta_H4=12f_{11/2}`, weight10 Shimura quotient.
4. **E8 P8 extraction.** Keep; verify `P8` harmonic/invariant, compute `c_P8(n)/c_P8(1)` for `n=1..5` against
`1,-24,252,-1472,4830` (already matched exactly here); document classical harmonic theta identity; optionally extend
shells.
5. **Maass/periodic words.** Replace `Gamma_0(4)` hypothesis by correct group analysis: either `PSL_2(Z)`/reflection
orbifold primitive hyperbolic classes vs known `PSL_2(Z)` eigenvalues, or actual `Gamma_0(4)` generators and LMFDB
data (`3.7033078,5.8793542,6.6204229,...`); fix `r2` (not `5.1386`), exclude parabolic/odd-det/orientation-reversing
words from closed geodesic lengths, weight primitive conjugacy classes correctly, drop undefined `e^{4ik theta}` CM
claim.

## 4. Artifacts and bottom line
- `experiments/round27_audit.py` -> `experiments/output_round27_audit.txt` confirms D=23 coefficients/forms/residue,
D=47 h=5/forms/`dim S1=2`/`Z[phi]` coefficients, `P4=H4/2` harmonic/theta coefficients, dimension table `dim
S_{5/2}=S_{7/2}=0`, `S_{9/2}=S_{11/2}=1`, E8 `P8` coefficients `34560*(1,-24,252,-1472,4830)`, `<A,C>=Gamma_theta`,
`<A,C,B>^+=PSL_2(Z)` (not `Gamma_0(4)`), and Tunnell form counts `n=1..10`.
- Corrected LaTeX: `paper/pythagorean-trees-rational-scaling-audited-v26.tex` and identical
`round27/latest-paper-corrected.tex`.
- Bottom line: Round 26 genuine results = exact D=23 class-character identity, `theta_H4=12f_{11/2}` cusp identity,
`delta_AC=0.8289509287+/-2e-9`, classical E8/Leech/Delta theta identities, Lean `ParabolicSubmonoid` 49/50
summability. Remove forest/spectral-detector, lower-weight octant cusp, spectral-gap, octonion-order, D=5
entire-table, and Lean overclaims. Round 27 should keep Investigation 4, correct 1--3 and 5, and treat resonance/gap
and finite-`X` zero findings as numerical/computer-assisted experiments, not theorems.
