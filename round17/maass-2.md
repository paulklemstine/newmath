# Round 17 — Rescaled Maass expansion, ten residues, finite-rank Mayer truncations, and the generalized Maass–Pythagorean count
**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round17_maass.py`;
**output:** `../experiments/output_round17_maass.txt`. **Read first:**
`round16/maass-realization.md`, `round15/selberg-2.md`, `round14/selberg-numeric.md`,
`round13/quantum-bridge.md`. All files are under `~/newmath`; `~/lean` was never modified.

## 0. Verdict box
1. **Exact positive generalized expansion.** For `Re s>1/d`,
   `Q_d(s)=Σ_{n≥1}Σ_M w(M)(n²N_M)^{-ds}`, over finitely supported multiplicity vectors
   `M=(M_P)` of primitive closed geodesics, `N_M=∏_P N(P)^{M_P}`,
   `w(M)=∏_P[∏_{j=1}^{M_P}(1-N(P)^{-j})]^{-1}>0`. It converges normally on `Re s≥1/d+δ`;
   `Re s=1/d` carries the simple positive pole `R_1/d`, `R_1=ζ(2)/Z_S'(1)=0.3862636297730653…`.
   This is a geodesic-multiset × square semigroup, not an ordinary integer Dirichlet series.
2. **Scaling is coordinate rescaling, not new spectrum.** `Q_d(s)=Q_1(ds)`,
   `N_d(s)=dN_1(ds)`, `P_d(s)=P_1(ds)/d`; poles are `1/d` and `1/(2d)±ir_j/d`. The Perron
   amplitude `c_j=Res_{w_j}Q_1/w_j` is **independent of `d`**; only frequency `r_j/d` and
   decay `X^{1/(2d)}` change. The positive count satisfies `C_d(X)=C_1(X^{1/d})`.
3. **Asymptotics, rigorous/conditional split.** For `W∈C_c^∞(0,∞)` and its Mellin
   transform `Ŵ`, contour shifting gives, **conditional on vertical growth of `Q_1` and
   convergence of the Maass residue series**,
   `C_1(Y;W)=R_1YŴ(1)+2ReΣ_j[ρ_jŴ(w_j)Y^{w_j}]+O(Y^σ)` for any `0<σ<1/2`, with
   `ρ_j=Res_{w_j}Q_1`. There are **no poles at `ρ/2`**: `ζ(2s)` cancels the Selberg zeros
   there. The sharp unweighted asymptotic
   `C_1(Y)=R_1Y+2ReΣ_j c_jY^{1/2+ir_j}+remainder` is formal/stronger-conditional (atom
   jumps and only `1/s` vertical decay).
4. **Ten Maass zeros/residues.** Newton refinement of `Z_S(1/2+ir)=0` by Mayer's determinant
   gives `r_1..r_10` (stable to about `10^{-9}`–`10^{-12}`, increasing `N` for higher `j`), parities `ε_j=±1` from the eigenvalue of
   `L_{w_j}` closest to `±1`, and `Res_{w_j}Q_1=ζ(1+2ir_j)/Z_S'(w_j)`. Even forms (`+1`)
   among the first ten are `j=3,7,9`; the others are odd. Residues are not a function of
   `λ_j=1/4+r_j²` alone: `j=9,10` (close zeros `r≈19.42,19.48`) have small `|Z_S'|≈1.22`,
   large `|ResQ|≈1.01,1.04`; `j=7` has `|Z_S'|≈11.63`, `|ResQ|≈0.175`.
5. **Operator trace and finite Mayer truncations.** Exactly for `Re w>1`,
   `-log det(1-L_w²)=Σ_{m≥1}Tr(L_w^{2m})/m`; at `w=2,3` the `m≤8` trace sum matches
   `log Z_S(w)` to `2.9e-14` and `3.1e-23`. Finite `N×N` Mayer matrices reproduce `±1`
   crossings/residues geometrically (`j=1`: `|λ_N+1|` drops `1.5e-3→1.3e-12` for `N=20→42`)
   and to `~5e-8` at `j=10` (`N=70`). This is numerical finite-rank approximation of an
   infinite nuclear transfer operator, **not** an exact finite-dimensional realization or
   quantum graph.
6. **Positive expansion and count verified numerically.** First atoms reproduce Round 16;
   the partial sum over 682 terms `x≤10^4` at `s=5` equals Mayer `Q_1(5)` to `3.8e-16`. The
   unweighted count `C_1(Y)` for `Y≤10^4` has the predicted `O(√Y)` Maass scale but is not
   yet a clean detection: sharp cutoff and omitted higher Maass terms dominate the residual.
7. **Rational/scattering checks.** New derivatives include
   `Z_S'(1/4)=-29.8167906968`, `Z_S'(1/3)=34.7356362749`,
   `Z_S'(2/5)=165.988060799`; `φ(1/2)=-1` and `φ(s)φ(1-s)=1` hold to `10^{-60}` at tested
   rationals. The full completed Selberg functional equation was not tested.

## 1. Exact positive generalized expansion of `Q_d`
Let `P` be the primitive closed geodesics of `PSL(2,Z)\H`, with norms `N(P)=e^{ℓ_P}>1`
(irrational quadratic units). For `Re w>1`,
```
Z_S(w)=∏_{P}∏_{k≥0}(1-N(P)^{-(w+k)}),      R(w)=∏_{P}(1-N(P)^{-w})^{-1},
Q_d(s)=ζ(2ds)/Z_S(ds)=ζ(2ds)∏_{k≥0}R(ds+k).
```
The `q`-binomial identity `∏_{k≥0}(1-xq^k)^{-1}=Σ_{M≥0}x^M/∏_{j=1}^M(1-q^j)`, with
`q=N(P)^{-1}`, and `ζ(2ds)=Σ_{n≥1}n^{-2ds}`, give
```
Q_d(s)=Σ_{n≥1}Σ_M w(M)(n²N_M)^{-ds},   w(M)=∏_P w_P(M_P),
w_P(M)=1/∏_{j=1}^M(1-N(P)^{-j})=Σ_{j_0,j_1,...:Σj_k=M}N(P)^{-Σk j_k}>0.
```
All `w(M)>0`; the expansion converges absolutely and normally on every `Re s≥1/d+δ`
(`δ>0`) and diverges at `Re s=1/d` where `Q_d` has `Res_{1/d}Q_d=R_1/d`. In that half-plane
```
log Q_d(s)=Σ_pΣ_{m≥1}p^{-2dms}/m + Σ_PΣ_{k≥0}Σ_{m≥1}e^{-m(ds+k)ℓ_P}/m,
-d/ds log Q_d(s)=-2d(ζ'/ζ)(2ds)+d(Z_S'/Z_S)(ds),
```
both terms positive on real `s>1/d`.
**Trace/resolvent form.** With Mayer's nuclear transfer operator `L_w` on analytic functions
on `D(1,3/2)`, `Z_S(w)=det(1-L_w²)`; for `Re w>1`,
```
log Q_d(s)=log ζ(2ds)-log det(1-L_{ds}²),   -log det(1-L_w²)=Σ_{m≥1}Tr(L_w^{2m})/m,
d/dw log det(1-L_w²)=-Tr[(1-L_w²)^{-1}(L_w'L_w+L_wL_w')].
```
At a simple Maass crossing `λ_j(w_j)=ε_j=±1`,
`Z_S'(w_j)=-2ε_jλ_j'(w_j)∏_{i≠j}(1-λ_i(w_j)²)`, so
`Res_{w_j}Q_1=-ζ(1+2ir_j)/[2ε_jλ_j'(w_j)∏_{i≠j}(1-λ_i(w_j)²)]`.
**Scaling.** With `w=ds`, `Q_d(s)=Q_1(ds)`, `N_d(s)=dN_1(ds)`, `P_d(s)=P_1(ds)/d`;
`Res_{w_j/d}Q_d=Res_{w_j}Q_1/d`, `Res_{w_j/d}P_d=Res_{w_j}P_1/d²`. `Q_d` has positive atoms
`(n²N_M)^d` of weights `w(M)`; `P_d=(s-1/d)Q_d` is derivative/signed and violates Landau
positivity. In Perron's formula the amplitude at `w_j/d` is
`(Res_{w_j}Q_1/d)/(w_j/d)=Res_{w_j}Q_1/w_j=c_j`, independent of `d`.

## 2. Oscillatory asymptotics, smoothing, and what is conditional
Set `Y=X^{1/d}` and `C_1(Y)=Σ_{n²N_M≤Y}w(M)=C_d(X)`. Poles of `Q_1(s)` in `Re s>0` are
`s=1` and `w_j=1/2+ir_j`; at `ρ/2` the zero of `ζ(2s)` cancels the zero of `Z_S(s)`, and
`s=1/2` is a removable pole/pole ratio. For `W∈C_c^∞(0,∞)` (or Schwartz on `(0,∞)`),
`Ŵ(s)=∫_0^∞W(y)y^{s-1}dy`, Mellin inversion gives
```
C_1(Y;W)=Σ_x c_x W(x/Y)
 =R_1YŴ(1)+Σ_{j≥1}[ρ_jY^{w_j}Ŵ(w_j)+conj]
  +(1/2πi)∫_{Re s=σ}Q_1(s)Y^s Ŵ(s)ds,   0<σ<1/2.
```
Smooth `W` makes `Ŵ` decay rapidly in vertical strips. If `Q_1` has polynomial growth
`|Q_1(σ+it)|≪(1+|t|)^A` on `0<σ≤c` and the residue series converges (rapid `Ŵ` handles
polynomial growth of `ρ_j`), shifting from `c>1` to `σ` yields
`C_1(Y;W)=R_1YŴ(1)+2ReΣ_jρ_jŴ(w_j)Y^{w_j}+O(Y^σ)` for every `σ∈(0,1/2)`. The growth
bound for the quotient near canceled `ρ/2` zeros and the residue estimate are **not proved
here**; standard finite-order Selberg-zeta theory gives polynomial growth away from zeros,
so this is a clean conditional theorem. For the sharp cutoff `W=1_{[0,1]}` one cannot
integrate polynomial growth against the mere `1/s` Perron factor; one gets the formal
expansion `C_1(Y)~R_1Y+2ReΣ_j c_jY^{1/2+ir_j}+remainder`, `c_j=ρ_j/w_j`, or a truncated
version with height-dependent error. Substituting `Y=X^{1/d}` gives
```
C_d(X)=R_1X^{1/d}+2ReΣ_j c_j X^{1/(2d)}e^{ir_j log X/d}+remainder,
```
with frequencies `r_j/d` and `d`-independent amplitudes `c_j`. No RH or zero-free strip is
used; only the standard Selberg divisor. `P_d` has no main pole and only signed derivative
coefficients, so it has no nonnegative step count.

## 3. Ten Maass zeros, residues, parities, and patterns
Mayer determinant at `N=42,46,50,52,56,60,64,72,75,75` (60 digits), Newton on
`Z_S(1/2+ir)=0`; `λ_j=1/4+r_j²`. The column `ε_j` is the eigenvalue crossing of `M_N(w_j)`.
```
 j        r_j              λ_j=1/4+r_j^2   ε_j    |ResQ|       |c_j|      arg c_j   |Z_S'(w_j)|
 1  9.53369526135303     91.1413453363     -1   0.549711021  0.057580672  -1.76863    2.81596
 2 12.1730083247227     148.432131674      -1   0.260160993  0.021353950  -1.30564    2.82687
 3 13.7797513516446     190.131547313      +1   0.360753107  0.026162726  -1.04448    5.68788
 4 14.3585095185363     206.416795594      -1   0.283657858  0.019743416  -2.72320    6.01356
 5 16.1380731679864     260.687405575      -1   0.179198339  0.011098747  -0.55202    3.48498
 6 16.6442592016030     277.281364370      -1   0.191363629  0.011492091  -1.95307    3.25254
 7 17.7385633804780     314.906630803      +1   0.174790383  0.009849782  -0.97716   11.63147
 8 18.1809178345328     330.795773306      -1   0.156242362  0.008590507  -2.31510   10.27864
 9 19.4234814708221     377.521632447      +1   1.006081160  0.051780006   0.04448    1.22675
10 19.4847138547385     379.904074001      -1   1.037033158  0.053205394  -2.80931    1.21668
```
Complex residues (`Res_{w_j}Q_1 | c_j=ResQ/w_j`):
```
1: 0.532590416287-0.136123676277i | -0.0113172176-0.0564575446i   6: 0.175327443975-0.076683282683i | -0.00428688280-0.0106625884i
2: 0.253655092152+0.057817267187i |  0.00559607688-0.0206076466i  7: 0.147582814656+0.093653568291i |  0.00550979559-0.00816457983i
3: 0.318296686677+0.169794061054i |  0.0131428388-0.0226219806i   8: 0.111972557393-0.108967068181i | -0.00581970868-0.00631884555i
4: 0.106156880879-0.263044667542i | -0.0180404454-0.00802152225i  9:-0.018856965471+1.00590442660i  |  0.0517287907+0.00230243795i
5: 0.098653812707+0.149597693677i |  0.00945018969-0.00582031801i 10: 0.313024070371-0.988662582063i | -0.0502950528-0.0173557384i
```
`Res P_1=(w_j-1)ResQ`; e.g. `j=1: 1.03146643933+5.14561656614i`,
`j=9: -19.528737509-0.869220133i`, `j=10: 19.107295475+6.593515732i`.
Parity is unambiguous: `ε=-1` at `j=1,2,4,5,6,8,10`; `+1` at `j=3,7,9`. Patterns:
`|ResQ|` spikes at `j=9,10` because `|Z_S'|` is small there (two nearby zeros `Δr≈0.061`),
not because `λ_j` is special; `|ResQ|` is not monotone in `λ_j`, and phases of `c_j` show no
linear-in-`r_j` or `λ_j` law. The residue combines `ζ(1+2ir_j)` with `1/Z_S'(w_j)` (Maass
form norm/derivative), so no closed eigenvalue identity is expected. Scaling checks for
`d=1,2,3` reproduce `ResQ/d`, `ResP/d²`; e.g. `j=1,d=2: pole 0.25+4.76684763068i`,
`ResQ_d=0.266295208144-0.0680618381383i`, `ResP_d=0.257866609833+1.28640414153i`.
**Finite-Mayer convergence.** At `j=1`, `|λ_N+1|=1.50e-3,1.79e-5,1.65e-7,1.34e-9,1.32e-12`
for `N=20,25,30,35,42`; `|ResQ_N-ResQ|=2.02e-3,2.45e-5,2.32e-7,1.93e-9,3e-24`. At `j=10`
(`ε=-1`), `|λ_N+1|=3.01e-3,2.04e-6,1.55e-7` and `|ResQ_N-ResQ|=8.67e-2,5.53e-5,4.74e-8`
for `N=50,60,70` (plateau `~1e-7`; `N=75` limited by near-singular derivative evaluation).
These are numerical approximations, not finite-dimensional identities.
**Rational values/derivatives (Mayer `N=50`; 2/3,3/5 stable to `1.9e-14`,`6.8e-14` in value
and `3.1e-13`,`1.6e-12` in derivative vs `N=60`):**
```
w     Z_S(w)                 Z_S'(w)                Z_S'/Z_S
1/4   22.1486595411246       -29.8167906968421      -1.34621197466
1/3   22.1999822175999        34.7356362749398       1.56466955399
2/5   27.9161141866113       165.988060799047        5.94595865633
5/4    0.610907227209         1.32254504665845       2.16488688913
3/2    0.823083812022         0.521360613147274      0.63342348073
5      0.999918079801         0.000161133182654      0.000161146384
```
Scattering: `φ(1/2)=-1` (finite limit, `Γ` pole cancels `1/ζ(1)` zero) and
`|φ(s)φ(1-s)-1|≤3.2e-61` at `s=0.7,0.75,1.3,1.6`. Divisor matching with `Z_S` is as in
Round 14; no full completed functional equation was verified.

## 4. Quantum/spectral interpretation and finite-dimensional truncations
The exact operator setting is Mayer's infinite-dimensional nuclear transfer operator:
`Z_S(s)=det(1-L_s²)`, `Q_d(s)=ζ(2ds)det(1-L_{ds}²)^{-1}`. Its trace expansion
`-log det(1-L_w²)=Σ_{m≥1}Tr(L_w^{2m})/m` is exact for `Re w>1`; numerically at `w=2`,
`Tr(L_w²)=0.04647182316`, `Tr(L_w⁴)=0.00161633917`, `Tr(L_w⁶)=6.3157251e-5`, and the
`m≤8` sum equals `log Z_S(2)` to `2.9e-14` (`w=3`: diff `3.1e-23`). Thus `Q_d` is naturally
an arithmetic zeta times a dynamical determinant/trace; its positive generalized expansion
is the periodic-orbit expansion of this determinant. There is **no** finite-dimensional
operator, finite quantum graph, or Laplace–Beltrami operator realizing `Q_d,P_d`: they have
infinitely many poles on `Re=1/2` (scaled to `1/(2d)`) with residues depending on
`ζ(1+2ir_j)` and eigenfunction norms, and `ζ(2ds)` is an infinite Euler product, not a
finite determinant. Finite `N×N` Mayer matrices `M_N(s)` give meromorphic approximations
`Q_{d,N}=ζ(2ds)/det(1-M_N(ds)²)`; their `±1` eigenvalues and residues converge numerically
as in §3, but their coefficients are not positive and positivity is only in the `N→∞` limit.
This distinction (exact infinite operator/trace vs numerical finite-rank approximation) is
sharp.

## 5. Generalized Maass–Pythagorean count: coefficients and numerical test
Define generalized atoms `x=n²N_M` with positive weights `c_x=Σ_{n²N_M=x}w(M)>0`. Then
`Q_d(s)=Σ_x x^{-ds}`, `C_d(X)=Σ_{x^d≤X}c_x=C_1(X^{1/d})`, and
```
C_1(Y)=R_1Y+2ReΣ_j c_jY^{1/2+ir_j}+remainder (formal/sharp),
c_j=Res_{w_j}Q_1/w_j=ζ(1+2ir_j)/(w_jZ_S'(w_j)).
```
The coefficients `c_x` are positive **generalized** (geodesic-semigroup) weights; the
oscillatory amplitudes `c_j` are complex, and `P_d` would have signed derivative weights,
not positive `c_x`. First atoms reproduce Round 16:
`x=1,4,6.85410,9,13.92820,16,22.95644,25,27.41641,33.97056`, weights
`1,1,1.1708204,1,2.1547005,1,2.0910895,1,1.1708204,3.0909903`. The positive expansion was
checked at `s=5`: with 682 terms `x≤10^4`,
`Σ_{x≤10^4}c_xx^{-5}=1.00107658352062580` versus Mayer
`Q_1(5)=ζ(10)/Z_S(5)=1.00107658352062542`, difference `3.8e-16`. The unweighted count
(table uses the exact enumeration: `236` geodesic-multiset atoms up to `10^4`, plus first
ten `c_j`):
```
Y       C_1(Y)        R_1Y        C-main      Maass(J=10)   C-main-Maass
100     43.010680     38.626363     4.38432      1.42064        2.96368
200     80.721616     77.252726     3.46889      0.03728        3.43161
500    197.038609    193.131815     3.90679      2.52505        1.38174
1000   387.238943    386.263630     0.97531      3.42573       -2.45042
2000   769.391798    772.527260    -3.13546     -5.18591        2.05045
5000  1941.124097   1931.318149     9.80595     -2.08755       11.89349
10000 3908.349305   3862.636298    45.71301     -6.20692       51.91993
```
Residuals have the predicted `O(√Y)` scale (`√10000=100`), but the ten-term Maass prediction
does not systematically reduce them: the sharp step count has atom jumps and omitted higher
Maass terms have comparable size. This is a finite numerical check of first terms and
coefficients, not a proof of the unweighted asymptotic; smoothing (§2) is what makes the
contour argument controlled.

## 6. Honest status and reproducibility
**Unconditional (given standard Selberg divisor/Mayer determinant):** scaling/divisor
identities; positive generalized expansion on `Re s>1/d` with exact coefficients `w(M)`;
residue formulas and `d` scaling; exact operator trace identity for `Re w>1`.
**Conditional:** smoothed explicit formula and `O(Y^σ)` error require vertical growth of
`Q_1` and residue-series control; sharp unweighted asymptotic requires stronger bounds;
no zero-free region, RH, or simplicity is asserted. **Numerical only:** ten `r_j`/parities/
residues and finite-rank Mayer convergence (about `10^{-8}`–`10^{-12}` depending on `N,j`);
atom count tables to `Y=10^4`. **Negative/obstruction:** no finite-dimensional exact operator
or quantum-graph realization of `Q_d,P_d`; `P_d` has no positive step count.
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round17_maass.py > output_round17_maass.txt
```
Runtime `≈278 s` at 60-digit precision. New files: this report and the Round-17 script/output;
all under `~/newmath`; `~/lean` untouched.
