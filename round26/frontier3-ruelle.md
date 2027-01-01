# Round 26 — Frontier 3: Ruelle transfer operators, resonances, and the δ_AC discrepancy

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round26_ruelle.py`.
**Output:** `../experiments/output_round26_ruelle.txt` (exit 0, ~11 s).
**Files read:** `round26/blueprint.md` (Frontier 3), `round26/latest-paper.tex`,
`round25/transfer-subtree-audit.md`, `round25/SUMMARY.md`, `round24/depth-branches.md`,
`experiments/pythagorean_zeta_round25_dynamics.py`, `output_round25_dynamics.txt`,
and related Round-15–24 transfer/Maass notes. `~/lean` was not modified (read-only).

## 0. Verdict box
1. **δ_AC = 0.828950929, not 0.703.** The block-induced transfer operator with
   exact summation in one run length, analytic tail in the other, and Chebyshev
   collocation gives `δ_AC=0.8289509287` (stable to ~2e-9 under N,M,J,N0 variation;
   hp-collocation N=22 gives `0.82895092865`). Round 25's `0.827–0.829` is confirmed;
   the blueprint/paper value `0.703` is false.
2. **Exact boundary dynamics and identity.** On `u=n/m`, `F_A=1/(2-u)`,
   `F_B=1/(2+u)`, `F_C=u/(1+2u)`, with `|F_A'|=1/(2-u)^2`,
   `|F_B'|=1/(2+u)^2`, `|F_C'|=1/(1+2u)^2`. For every word `w` (det=±1),
   `c(w)=4(1+u_w^2)/|F_w'(1/2)|`; verified on all 8190 binary words length≤12
   (max residual `8.9e-16`, weight range `[4.0059,7.4490]`). Hence the height
   abscissa of `{A,C}^*` equals `dim_H Λ_AC`, the Bowen pressure zero.
3. **Compact induced operators remove parabolic pollution.** Raw `L_s` on
   `C^0[0,1]` is non-compact at the neutral endpoints `u=0,1`; Chebyshev
   collocation N=30–80 of the raw 3-branch operator produces a spurious cluster
   near `λ=1` (diagnostic in output §3.3). Inducing on runs (`{A,C}`: blocks
   `C^m A^n`; `{A,B}`: blocks `B A^n`; `{B,C}`: blocks `B C^n`) gives compact
   analytic operators whose Fredholm determinant zeros are Ruelle resonances.
4. **Resonances.** `{A,C}^*`: leading `δ=0.82895093`; verified secondary zeros
   `0.37229157` (real), `0.06746636+9.05542587i`, `0.31530170+13.98775649i`
   (N=10–30, ~1e-8), `0.2889443+18.0001i` (~1e-7), plus tentative high-N
   `0.4676+25.0023i` (N=32/36, residual ~5e-4). Finite-window gap `0.45666`
   using converged roots (`Re≤0.3723`), or `0.3613` if the tentative root is real.
   `{A,B}^*` and `{B,C}^*`: `δ=0.7194980248`, identical spectra (checked ~5e-9);
   rightmost secondary in `0≤Im≤30` is `0.43856391+24.02424395i`, finite-window
   gap `0.28093411`; extended checks to `Im≈80` found no larger `Re` but
   asymptotic gap is unproved. `{A,B,C}^*`: exact simple leading pole `s=1`
   (residue `1/(2π)`); secondary zeros/gap remain open because the B-return
   operator inherits a neutral A mode requiring two-cusp renormalization.
5. **Phase diagram.** Computed dimensions of constrained submonoids are in §4;
   every proper constrained submonoid listed has `δ<1` and therefore **no pole at
   s=1**. The full `{A,B,C}` tree is the unique case with exact pole at `s=1`.
6. **Where `.703` could come from.** It is not any exact constrained dimension
   computed (`0.7195`, `0.7207`, `0.7448`, `0.6717`, `0.6695`). Truncated AC
   block IFS gives `s_8=0.7110` and `s_7≈0.70`; `.703` is consistent with a
   severely truncated block estimate near M≈7–8 or confusion with a nearby
   constrained dimension, not the true pressure.

## 1. Exact dynamics on the boundary
For `w=a_1…a_n`, `M_w=M_{a_n}…M_{a_1}=[[a,b],[c,d]]` and `u_w=M_w(1/2)`:
- `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`; det `1,-1,1`.
- `F_M(u)=(c+du)/(a+bu)`: `F_A=1/(2-u)`, `F_B=1/(2+u)`, `F_C=u/(1+2u)`,
  `F_M'(u)=det(M)/(a+bu)^2`.
- `M_w(2,1)=(m',n')=(2a+b,2c+d)`; `c=m'^2+n'^2=m'^2(1+u_w^2)`,
  `|F_w'(1/2)|=4/m'^2`, hence `c(w)=4(1+u_w^2)/|F_w'(1/2)|` and
  `4≤c(w)|F_w'(1/2)|≤8`.
- Fixed points: `A` parabolic at `u=1`, `C` parabolic at `u=0`, both derivative 1;
  `B` orientation-reversing hyperbolic fixing `√2−1∈(1/3,1/2)`.
- `{A,C}^*`: `A([0,1])=[1/2,1]`, `C([0,1])=[0,1/3]` disjoint (OSC); attractor
  `Λ_AC` is a Cantor set and `δ_AC=dim_H Λ_AC`.
- Full `{A,B,C}^*`: images tile `[0,1]`; `δ=1`, `P(1)=0`, height pole at `s=1`.

The identity makes `Σ_w c(w)^{-s}` and `Σ_w|F_w'(1/2)|^s` have the same abscissa;
for the conformal IFS with OSC that exponent is the Bowen pressure zero
`P(-s log|F'|)=0 = dim_H Λ_AC`. The factor `4(1+u_w^2)∈[4,8]` is bounded per
word and does not change exponential growth.

## 2. High-precision δ_AC by transfer operator
### 2.1 Induced block IFS and exact summation
Parse mixed words at `C→A` transitions as blocks `C^m A^n`, `m,n≥1`, with
`F_{A^n C^m}=F_A^n∘F_C^m`. Put `A_m=1+u(2m−1)`, `B_m=1+2mu`, `R_m=B_m/A_m`:
```
D_{n,m}(u)=n A_m(u)+B_m(u)=A_m(u)(n+R_m(u)),
|F_{A^n C^m}'(u)| = D_{n,m}^{-2},   1−F_{A^n C^m}(u)=1/(n+R_m(u)).
```
For fixed `m`, the `n`-sum is exact in Hurwitz zeta: if
`f(1−y)=Σ c_k y^k`, then
`Σ_{n≥1}(n+R)^{-2s} f(1−1/(n+R)) = Σ_k c_k ζ(2s+k,1+R)`.
Chebyshev collocation on `y=1−u∈[0,1/2]` determines `f`; the `m>M` tail is
expanded in `w=1/A_m`:
`T_M f(u)=2^{-2s}u^{-2s}Σ_{k,j} c_k [(-1)^j/j! (2s+k)_j ζ(2s+k+j,2)]
ζ(2s+j, M+1+(1−u)/(2u))`.
This abelian/Hurwitz tail is the analytic continuation needed for complex `s`
below the absolute-convergence line `Re s=1/2`.

### 2.2 Numerical convergence and error
With `N` Chebyshev intervals, `M=40`, `J=10`, `N0=12`:
```
N= 8: δ=0.828950923861       N=10: δ=0.828950928851
N=12: δ=0.828950928355       N=14: δ=0.828950921319 (double V conditioning)
```
High-precision mpmath product checks: N=10 `0.82895092885`, N=14/18/22/26
`0.82895092865` (residual ~1e-14). Variation with N0=6..16 `<1e-11`, K_EM=4..6
`<1e-12`, M=50..500 and J=4..12 `<1e-9`. **Adopted: δ_AC = 0.8289509287 ± 2e-9**
(hp `0.82895092865`). Finite sub-IFS values `s_20=0.774892`, `s_40=0.797783`,
`s_80=0.810509`, `s_120=0.815254` reproduce Round 25 and extrapolate with leading
tail `M^{-(2δ−1)}≈M^{-0.658}` to the same value. No closed form is proved.

## 3. Transfer operators, Fredholm determinants, resonances
`(L_s f)(x)=Σ_{g∈G}|g'(x)|^s f(g(x))`. For `{A,C}`, parabolic endpoints have
derivative 1, so `L_s` is non-compact on `C^0[0,1]`; approximate spectrum
accumulates at `λ=1` for every `s`. Raw Chebyshev collocation N=30–80 therefore
shows a spurious cluster near 1 (ABC at `s=1+14i`: 2,3,5 eigenvalues within 0.05
of 1 at N=30,50,80; at `0.5+20i`: 1,3,4). Those are cusp-mode artifacts. We use
compact induced (run-block/first-return) operators; their periodic-orbit product
is the same Ruelle zeta for mixed primitive orbits, excluding only the singular
parabolic fixed orbits.

### 3.1 {A,C}^*
`δ_AC=0.82895093` is a simple zero of `det(I−L_s^{AC,ind})`. High-precision
collocation (hp N=10–30; local-Taylor N=20–50) gives:
```
leading:        0.8289509287
real secondary: 0.37229157            (stable N=14,18,22,26)
complex:        0.31530170 + 13.98775649 i   (N=10..30, ~1e-8)
complex:        0.06746636 +  9.05542587 i
complex:        0.2889443  + 18.00010 i      (N=14..30, residual ~1e-7)
tentative:      0.4676     + 25.0023 i       (N=32/36, residual ~5e-4)
```
`0.31530170+13.98775649i` is the first clearly converged complex resonance;
`0.37229157` is a real secondary zero of the regularized determinant. Because
the tentative high-Im root needs N>30 where double polynomial products lose
conditioning, the reported gap is either `δ−0.37229157=0.45666` (certified
window) or `δ−0.4676=0.3613` if the tentative root is confirmed. `Re s=1/2` is
the parabolic-tail convergence threshold; continuation below it is a
Hurwitz-zeta meromorphic continuation, not an absolutely convergent operator sum.

### 3.2 {A,B}^* and {B,C}^*
Exact single-run Hurwitz block operators:
- AB blocks `B A^n`, `n≥0`: `F=F_A^n∘F_B`, `R=(2+u)/(1+u)`,
  `(L_s^{AB}f)(u)=(1+u)^{-2s}Σ_{n≥0}(n+R)^{-2s}f(1−1/(n+R))`.
- BC blocks `B C^n`, `n≥0`: `F=F_C^n∘F_B`, `R=1+u/2`,
  `(L_s^{BC}f)(u)=2^{-2s}Σ_{n≥0}(n+R)^{-2s}f((2(n+R))^{-1})`.
AB and BC roots agree to ~5e-9. `δ_AB=δ_BC=0.7194980248`. Secondary zeros
`0≤Im≤30` (high-N local-Taylor collocation N=20–50):
```
0.26113929+6.93904161i   0.20385739+13.47224344i  0.19929361+16.54603688i
0.25854281+17.56315494i  0.28972441+20.46752722i  0.43856391+24.02424395i*
0.33549884+25.03897645i  0.23771870+25.96625727i  0.29217041+27.56520473i
0.37278180+28.49065112i  0.15596352+28.5346320i   0.28458213+29.52658956i
```
`*` rightmost in this window; finite-window gap
`0.7194980248−0.4385639151=0.28093411`. Extended checks `Im≈80` give roots
`0.42445+42.56i`, `0.35691+49.80i`, `0.3216+54.32i`, `0.223+64.52i`,
`0.283+77.6i`; no larger Re observed, but accumulation toward `Re=1/2` at high
frequency is not excluded, so the asymptotic gap remains a caveat.

### 3.3 {A,B,C}^*
Leading pole `s=1` is exact/simple (full tree residue `1/(2π)`). Raw 3-branch
collocation confirms the parabolic cluster near 1, so no reliable secondary
zeros from it. The correct B-return operator
`R_s f(u)=B'(u)^sΣ_{w∈{A,C}*}|F_w'(B u)|^s f(F_w(B u))` leads to the closed
equation on `D=[1/2,1]`:
`S_D(y)−Σ_{m≥0}W_m(y)S_D(A C^m y)=G_f(y)`,
`G_f(y)=Σ_{m≥0}|(C^m)'(y)|^s f(C^m y)`,
`W_m=|(C^m)'(y)|^s|A'(C^m y)|^s`.
This still contains the neutral A fixed point (`M_D` spectral radius ≈0.9999),
so it needs a two-endpoint induced version with local Taylor subtraction at
`u=1`; that was not converged here. We report only exact `s=1` and leave ABC
secondary zeros/gap open rather than fabricating values.

## 4. Phase diagram of constrained submonoids
Exact Hurwitz-zeta block collocation (N=8/10/12 agree `<1e-9`):
```
constraint / submonoid                 δ                   notes
{A,C}* (no B)                         0.8289509287        leading root
{A,B}* = {B,C}*                       0.7194980248        exact block sums
{A,C}*, no CC = no AA                 0.6717113045        A↔C conjugacy
{A,B}* with no BB                     0.6695182302        Fibonacci binary
{A,C}*, no AA (max A-run 1)           0.671711305
{A,C}*, no A^3 (max A-run 2)          0.720728720
{A,C}*, no A^4 (max A-run 3)          0.744790494
{A,B,C}* (full)                       1.0000000000        exact tiling
```
Notes:
- `δ(AB)=δ(BC)` and `δ(no AA)=δ(no CC)` reflect Möbius conjugacies; exact block
  formulas give identical numerical roots.
- “No A^k for k>3” = max A-run 3 gives `0.7447905`; max A-run 1/2 give
  `0.6717113`/`0.7207287`. None is `.703`.
- Full ternary constraints without inducing, estimated by exact word enumeration
  (depth 13/12) with 1/n extrapolation: `no B^2` roughly `0.95–0.99` (slow
  parabolic tail), `no A^4` roughly `0.94`; both <1. The no-B component
  contributes at most `δ_AC=0.82895`.
- **Pole at s=1 audit:** every proper constrained submonoid has `δ<1`, so its
  height zeta converges absolutely at `s=1`: no pole at 1. Full `{A,B,C}*` is
  the unique case with simple pole at 1 (residue `1/(2π)`). Branch values at 1
  are finite: `Z_A=0.44066`, `Z_C=0.35634`, `Z_B=0.24163`, `Z_CA=0.21658`;
  the pole is a collective mixed-word effect, not a branch pole.

## 5. Audit of the blueprint constant 0.703
The blueprint/paper claim `σ_a({A,C}*)=δ_AC≈0.703` is **false**: independent
operators give `0.8289509287`, mismatch `0.126` (18%), far beyond numerics.
- Finite sub-IFS lower bound `s_80=0.810509` and `λ(0.80,M=80)=1.0689>1` already
  force `δ_AC>0.80`, excluding `.703`.
- Nearest legitimate constrained values are `0.7195` (AB/BC), `0.7207` (max
  A-run 2), `0.7448` (no A^4); none is `.703`.
- Truncated AC block IFS `s_8=0.7110`, `s_7≈0.70`, `s_10=0.7320`: `.703` fits a
  very coarse M≈7–8 truncation or nearby-dimension confusion, not an exact
  pressure root.

## 6. Proved / numerical / conjectural ledger
**Proved (exact algebra):** matrices, fixed points, parabolic/hyperbolic types,
branch tiling; exact identity `c(w)=4(1+u_w^2)/|F_w'(1/2)|` and abscissa=pressure
zero; full ternary `δ=1` and simple pole `s=1` residue `1/(2π)`; branch zetas
(A,C abscissa 1/2, B/CA abscissa 0), all finite at `s=1`; proper constrained
submonoids have `δ<1`, hence no pole at `s=1`.

**Computer-assisted/numerical:** `δ_AC=0.8289509287±2e-9` (convergence reported);
`δ_AB=δ_BC=0.7194980248`; constrained dimensions in §4; resonance lists and
finite-window gaps for AC/AB/BC; tentative AC root `0.4676+25.0023i`; ABC raw
collocation pollution diagnostic. AB/BC roots N=20 vs 28 agree ~1e-8; AC root
`0.3153+13.9878i` converges to ~1e-8 for N=10–30; tentative AC root residual
~5e-4 is uncertified.

**Conjectural/open:** closed forms for `δ_AC`, `δ_AB`; uniqueness/meaning of the
abelian continuation below `Re s=1/2` (roots there need zeta-renormalization
confirmation); asymptotic gap as `|Im s|→∞` (possible accumulation at `Re=1/2`);
ABC secondary resonances and global ABC gap.

## 7. Reproduce
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round26_ruelle.py > output_round26_ruelle.txt
```
Runtime ~11 s; writes nothing outside `~/newmath`; `~/lean` read-only.
