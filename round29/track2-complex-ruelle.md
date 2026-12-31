# Round 29 — Track 2: 2D complex Pollicott–Ruelle resonance atlas & SL2(Fp) representation splitting
**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round29_complex_ruelle.py`.
**Output:** `../experiments/output_round29_complex_ruelle.txt` (exit 0, runtime 540.5 s).
**Machine-readable table:** `../experiments/round29_resonance_table.json`.
**Files read first:** `round29/directive.md` (Track 2 and baseline), `round28/track1-induced-ruelle.md`,
`experiments/pythagorean_zeta_round28_induced_ruelle.py`, `experiments/output_round28_induced_ruelle.txt`,
`round27/investigation2-bgs.md`, `round26/frontier3-ruelle.md`, `round25/transfer-subtree-audit.md`,
read-only `lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean`. Neither `/home/raver1975/lean` nor
`/home/raver1975/newmath/lean` was modified; only the three Round-29 Track-2 artifacts under
`~/newmath/experiments` were written.

## 0. Verdict box
1. **Baseline corrections.** True `δ_AC = 0.828950928653832` (N=24/32/40: `0.828950928653832`,
   `0.828950928653832`, `0.828950928653831`; N24–N40 `2.22e-16`), confirming Round 26's
   `0.8289509287 ± 2e-9`. The directive's `δ_AC≈0.703` and “certified two-sided Lean 4 Hausdorff
   bracket” are **false**: `ParabolicSubmonoid.lean` (`parabolic_height_summable`) proves summability
   of `∑_w c(w)^(-19/20)` (older `49/50` retained as `parabolic_height_summable_49_50`), giving only
   the upper bound `δ_AC≤19/20=0.95` (or `≤49/50`); no lower bound, sharp bracket, or `0.703` is proved.
2. **Round-28 induced operator reimplemented and verified.** The block operator on `C^m A^n`
   (`m,n≥1`, p-periodic Hurwitz-zeta tails) agrees with direct p=1 grouping to `4.07e-14`
   (N=12, `s=0.72+0.13i`) and with Round 28 at low N. Explicit irreps for `p=5,7,11,13`
   satisfy unitarity (`≤2.1e-15`) and `A^p=C^p=I` (`≤1.0e-14`); dims sum to `|SL2(Fp)|−1`
   plus the trivial character.
3. **Round-27/28 `p≥7` real `|λ|=1` issue confirmed corrected.** For p=7, d=8 principal,
   `ρ(s)=1` at `s=0.610320728`, with dominant `λ=+0.137294−0.990530i` (`|λ|=1`, phase
   `−1.43307` rad) and `det(I−O(s))=+0.5470665+1.2e-15i ≠ 0`. The crossing is `|λ|=1`, not
   `λ=1`; the true leading determinant zero is `0.5946360582`.
4. **H2A — 24 nonleading zeros** of `det(I−\tilde L_{s,1})=0` in `Re s∈[0.25,0.72]`,
   `Im s∈[0,30]` (plus conjugates and leading `δ_AC`). All 24 have `|s32−s40|<1e-6`
   (max `1.48e-07`), so none is discarded. Strict `<1e-8` at **all three** `N∈{24,32,40}`
   holds for only `10/24`; N=24 fails at high Im (`|s24−s40|` up to `2.21e-04`), while
   N=32→40 reaches `≤1.48e-07`. H2A is confirmed at high Im only for N≥32.
5. **H2A essential gap.** Rightmost nonleading zero in the window:
   `0.473439862+12.138059582i`; hence `Δ_ess = δ_AC − 0.473439862 = 0.355511067`
   (window-limited, `Im≤30`). No nonleading zero with `Re s>0.5` was found; the distance from
   `δ_AC` to `Re=1/2` is `0.328950929`. Zeros below `Re s=1/2` are zeros of the Hurwitz-zeta
   **meromorphic continuation** (s=1/2 is a pole), not trace-class resonances without
   zeta-renormalization.
6. **H2B — principal family dominates.** For every `p∈{5,7,11,13}`, the **principal series family
   (dim p+1)** attains the largest real resonance:
   p=5 `0.626844041+0.071497204i` (`Δ=0.202106887`); p=7 `0.594636058` (`Δ=0.234314870`);
   p=11 `0.593204235+0.024955721i` (`Δ=0.235746694`); p=13 `0.605303264+0.040592763i`
   (`Δ=0.223647665`). Thus `Δ_p∈[0.202107,0.235747]`, bounded away from 0; the cuspidal family
   (dim p−1) has max Re `0.468881263` (p=7), far left.
7. **BGS/congruence-gap status.** `<A,C>=Γ_θ=<S,T²>` is an index-3 non-uniform lattice in
   PSL2(Z) containing Γ(2), not a thin group. BGS super-approximation is a thin-group theorem and
   is **not** the right citation. “Congruence spectral gap” is meaningful only as the twisted
   Ruelle gap `Δ_p=δ_AC−max_{ρ≠1}Re σ1(p,ρ)`, not as a spectral-radius crossing or a BGS
   consequence; uniform positivity in p is a weighted noncommutative Dolgopyat-type statement and
   is **not proved** here.

## 1. Operator, numerical method, and validation
### 1.1 Induced blocks and exact p-periodic tails
For `u=n/m`, `F_A(u)=1/(2−u)`, `F_C(u)=u/(1+2u)`, `M_A=[[2,−1],[1,0]]`, `M_C=[[1,2],[0,1]]`.
Parsing mixed words at `C→A` transitions as `C^m A^n` (`m,n≥1`):
```
A_m(u)=1+u(2m−1),  B_m(u)=1+2mu,  R_m=B_m/A_m,
D_{n,m}=n A_m+B_m=A_m(n+R_m),  |F_{A^nC^m}'(u)|=D_{n,m}^{−2},  1−F_{A^nC^m}(u)=1/(n+R_m).
```
On `y=1−u∈[0,1/2]`, functions are represented by Chebyshev polynomials `T_j(4y−1)` on N+1
Chebyshev nodes. The n-sum is evaluated as a finite sum plus a Hurwitz-zeta tail, using
`A^p=C^p=I` in `SL2(Fp)`:
```
Σ_{n≥1} ρ(A^n)(n+R)^{−z} = p^{−z} Σ_{r=1}^p ρ(A^r) ζ(z,(r+R)/p).
```
The `m>M` tail is handled by Chebyshev interpolation of the scalar block in `R` on
`[1,1+1/(2(M0+1))]`, Euler–Maclaurin summation in m with `K_em` Bernoulli terms, and subtraction
of the constant `S(R=1)` term which gives the meromorphic continuation for `Re s≤1/2`.
The truncated operator has size `(N+1)·dim ρ`. The pole at `s=1/2` from finite-order unipotent
projectors is excluded from all root searches.

Final settings: `M0=32`, `Q_R=20`, `K_em=8`, `Ntail=400`, BLAS threads fixed to 1, 16 workers.
Validation: `δ_AC` roots at N=24/32/40 are `0.828950928653832`, `0.828950928653832`,
`0.828950928653831` (max shift `2.22e-16`); p-periodic grouping (p=1 vs p=5, trivial `ρ`,
`s=0.72+0.13i`, N=12) gives `max|O_p1−O_p5|=4.07e-14`; p=7 crossing gives `ρ(s)=1` at
`s=0.610320728` with `λ=+0.137294−0.990530i`, phase `−1.43307` rad, and
`det(I−O)=+0.5470665+1.2e-15i ≠ 0`.

### 1.2 Explicit SL2(Fp) representations
All nontrivial irreps were built from `Ind_U^G(ψ)` and `Ind_U^G(ψ^ν)` (ν a nonsquare), giving
`p+3` nontrivial irreps (with trivial: `p+4` classes). Dims: p=5: 2,2,3,3,4,4,5,6 (`|G|=120`);
p=7: 3,3,4,4,6,6,6,7,8,8 (`336`); p=11: 5,5,6,6,10x5,11,12x4 (`1320`);
p=13: 6,6,7,7,12x6,13,14x5 (`2184`). Families: principal `dim p+1`, split-principal
`dim (p+1)/2`, Steinberg `dim p`, cuspidal/discrete `dim p−1`, small `dim (p−1)/2`. Sum of
squared dims is `|G|−1`; unitarity error `≤2.1e-15`; `A^p`, `C^p` errors `≤1.0e-14`.

### 1.3 Root finding
Zeros of `det(I−O(s))` were found by scanning `min|1−λ(O(s))|` and Newton refinement on the
eigenvalue branch closest to 1; a root is accepted only when `|λ−1|` is small at N=24,32,40. This
explicitly tests `det(I−O)=0` (`λ=1`), not merely `|λ|=1`. The p=1 discovery grid was N=16:
`Re∈[0.25,0.72]` step `0.01`, `Im∈[0,30]` step `0.25` (5808 points), plus `Re∈[0.73,0.82]`
step `0.01` (1210 points); 7018 points took 189.7 s with 16 workers; 33 local minima produced
30 distinct N=16 roots; N=24/32/40 refinement of all 30 took 71.2 s.

## 2. H2A — resonance atlas for the trivial representation (p=1)
### 2.1 Zeros in the protocol rectangle (`Im≥0`; conjugates at `−Im`)
```
  #   Re(N40)       Im(N40)      |s32-s40|  |s24-s40|  min|1-lam|  rho_N40  <1e-8(24,32,40)
  1   0.372291568  0.000000000   0.00e+00    0.00e+00    3.90e-10    4.485559   YES
  2   0.378808205  7.173152347   0.00e+00    0.00e+00    5.86e-10    1.000000   YES
  3   0.258783048  9.494278752   7.20e-15    1.07e-13    3.95e-14    1.000000   YES
  4   0.401910342 10.722357844   6.11e-16    3.80e-13    8.71e-13    1.000000   YES
  5   0.473439862 12.138059582   5.55e-16    1.69e-12    1.53e-12    1.000000   YES
  6   0.312792624 12.584818091   3.63e-15    5.20e-12    2.35e-12    1.548396   YES
  7   0.315301704 13.987756483   3.83e-15    1.55e-10    8.88e-10    1.000000   YES
  8   0.303452152 14.463812393   5.77e-15    2.71e-10    1.56e-14    1.166308   YES
  9   0.434828267 15.273816162   6.09e-15    1.16e-09    2.02e-15    1.000000   YES
 10   0.424592919 16.418979976   4.17e-14    1.87e-09    2.43e-14    1.000000   YES
 11   0.288944351 18.000102863   8.69e-13    2.37e-08    5.80e-14    1.183177   no
 12   0.367764190 19.038910275   2.12e-12    7.45e-08    4.74e-10    1.455849   no
 13   0.278504541 19.426515747   6.96e-12    1.81e-07    4.05e-10    2.369597   no
 14   0.378846234 20.550312941   2.34e-11    3.39e-07    1.31e-14    1.420180   no
 15   0.383109608 21.500856124   3.10e-11    1.90e-06    7.32e-09    1.270343   no
 16   0.315897646 22.969076519   5.08e-10    3.24e-06    1.82e-14    1.261856   no
 17   0.443634805 24.041545674   2.26e-10    1.99e-05    9.69e-15    1.000000   no
 18   0.303070825 24.417310168   4.12e-10    6.49e-05    7.13e-12    3.109197   no
 19   0.467573252 25.002295210   3.19e-09    1.99e-05    7.80e-15    1.000000   no
 20   0.402284019 26.459757538   9.44e-09    6.04e-05    1.12e-11    1.308667   no
 21   0.437235570 27.230195069   2.50e-08    5.19e-05    9.16e-09    1.000000   no
 22   0.304715115 27.455524813   1.34e-07    1.70e-04    3.57e-09    2.008831   no
 23   0.332875906 27.882371089   1.48e-07    1.84e-04    2.90e-12    1.661513   no
 24   0.429136440 28.755202962   9.66e-08    2.21e-04    9.52e-15    1.160945   no
```
Leading root: `δ_AC = 0.828950928653832`. Outside the protocol rectangle the scan also produced
`+0.828950929` (leading `δ_AC`), `+0.193225577+20.985700348j`, `+0.177976227+21.957390845j`,
`+0.239791235+26.505252398j`, and `+0.207901346+30.016711465j` (`Im>30`). At every listed root
`det(I−O)=0` was verified via an eigenvalue `λ=1` (`min|1−λ|≤7.3e−9`, many `<1e−12`), while
`rho_N40` can exceed 1 for continuation zeros (e.g. `4.485559` at `0.372291568`).

### 2.2 Essential gap
```
max Re(nonleading zero in window) = 0.4734398616  (at 0.473439862+12.138059582i)
Delta_ess = 0.8289509286538 - 0.4734398616 = 0.3555110670
```
No nonleading zero with `Re s>0.5` was found for `Im≤30`; the gap from `δ_AC` to `Re=1/2` is
`0.3289509287`. Thus `Δ_ess>0` is supported in the scanned window, but H2A's strict `<1e-8` across
all three N values is not satisfied by the high-Im zeros (N=24 is inadequate there); none of the
24 roots is discarded by the `>1e-6` protocol.

## 3. H2B — representation-type splitting for SL2(Fp), p∈{5,7,11,13}
### 3.1 Spectral radius at δ_AC (all irreps, N=24; max per family)
```
 p   principal   split-principal   Steinberg   cuspidal    small
 5   0.22025597    0.21282144      0.21962063   0.09660583  0.08021702
 7   0.25294956    0.21945646      0.18472436   0.11228796  0.09162766
11   0.26547962    0.23448589      0.18063134   0.15637307  0.14150064
13   0.21734029    0.17064736      0.19012483   0.14777203  0.12696171
```
Principal has the largest `ρ_ρ(δ_AC)` for all four primes, but this does **not** rank `σ1`:
p=11 rep1 has the smallest ρ among principal reps yet the largest σ1; p=13 rep12 is not the
max-ρ principal rep (rep10) yet has the largest σ1.

### 3.2 Leading zeros by family (refined at N=24,32,40)
Family representatives are the largest-Re roots found in the N=12/16 family scans; principal rows
are maxima over all principal irreps screened. `Δ_p=δ_AC−Re σ1`.
```
  p  family          dim  Re(sigma1)   Im(sigma1)    Delta_p    |s32-s40|
  5  principal         6   0.626844041  0.071497204   0.2021069  0.00e+00
  5  split-principal   3   0.591823573  0.000000000   0.2371274  0.00e+00
  5  Steinberg         5   0.434538530  0.000000000   0.3944124  0.00e+00
  5  cuspidal          4   0.321354360  1.807325700   0.5075966  0.00e+00
  5  small             2   0.383254275  1.774881775   0.4456967  6.50e-16
  7  principal         8   0.594636058  0.000000000   0.2343149  0.00e+00
  7  split-principal   4   0.511389889  0.111749242   0.3175610  1.39e-16
  7  Steinberg         7   0.382325240  2.095226566   0.4466257  1.05e-15
  7  cuspidal          6   0.468881263  2.103864454   0.3600697  7.77e-16
  7  small             3   0.322011957  1.795312915   0.5069390  1.56e-15
 11  principal        12   0.593204235  0.024955721   0.2357467  0.00e+00
 11  split-principal   6   0.458582108  1.296237128   0.3703688  3.55e-16
 11  Steinberg        11   0.383387630  0.000000000   0.4455633  0.00e+00
 11  cuspidal         10   0.445970578  1.116287222   0.3829804  9.99e-16
 11  small             5   0.464258719  1.910479833   0.3646922  6.66e-16
 13  principal        14   0.605303264  0.040592763   0.2236477  1.16e-09
 13  split-principal   7   0.574819034 -0.000000000   0.2541319  9.42e-10
 13  Steinberg        13   0.469476756  0.000000000   0.3594742  1.44e-08
 13  cuspidal         12   0.451920283  1.913140095   0.3770306  6.70e-09
 13  small             6   0.430070502  2.091666282   0.3988804  2.66e-09
```
Per-prime maximum over all families (principal in every case):
```
p= 5: max sigma1 = +0.626844041+0.071497204j  (principal, dim 6),  Delta_5=0.202106887
p= 7: max sigma1 = +0.594636058+0.000000000j  (principal, dim 8),  Delta_7=0.234314870
p=11: max sigma1 = +0.593204235+0.024955721j  (principal, dim 12), Delta_11=0.235746694
p=13: max sigma1 = +0.605303264+0.040592763j  (principal, dim 14), Delta_13=0.223647665
```
H2B is **confirmed numerically**: the principal family (dim p+1) attains the largest real
resonance for all four primes, and `Δ_p` remains in `[0.202107,0.235747]`, bounded away from 0.
Caveats: these are finite-p, finite-N computations. The principal family was screened over all its
irreps at small N (and checked by direct Borel-character matrices at Round 28), while non-principal
representatives came from N=12/16 scans with `Im≤3`; a high-Im non-principal root could in
principle be larger, but none was seen. The leading roots can have `ρ_N40>1` at the root because
the determinant condition is `λ=1`, not `|λ|=1` (e.g., p=5 principal `λ=1` at
`0.626844041+0.071497204i` has `ρ=1.455`).

## 4. BGS, Γ_θ, and the meaning of “congruence spectral gap”
- **Exact group facts.** With `S=[[0,−1],[1,0]]`, `T=[[1,1],[0,1]]`, `C=T²`, `A=T²S`,
  `<A,C>=<S,T²>=Γ_θ` is index 3 in `PSL2(Z)`, conjugate to `Γ0(2)`, covolume π, two cusps,
  order-2 torsion, containing `Γ(2)`. Its mod-p reductions are all of `SL2(Fp)` (BFS orders
  `p(p²−1)`), A,C are unipotent of order p: a **non-uniform lattice**, not a thin group.
- **BGS is not applicable as cited.** BGS super-approximation concerns unweighted averaging on
  Zariski-dense thin groups; for Γ_θ the unweighted expansion gap is Selberg's `3/16`/property (τ).
  The weighted u-dependent cocycle `L_{s,ρ}` at `s=δ_AC` would need a weighted noncommutative
  Dolgopyat-type estimate, not supplied by BGS or Selberg.
- **What is meaningful.** Only the twisted Ruelle gap `Δ_p=δ_AC−max_{ρ≠1}Re σ1(p,ρ)` (rightmost
  zero of `det(I−L_{s,ρ})=0`) is a well-defined “congruence spectral gap.” A spectral-radius
  crossing `ρ_spec(L_{s,ρ})=1` is not a determinant zero unless the crossing eigenvalue is `+1`
  (p=7 example above: `|λ|=1`, `λ≠1`).
- **Conclusion on uniformity.** `Δ_p∈[0.202107,0.235747]` is observed for p=5,7,11,13; the drift
  to zero is **not** supported numerically. This is finite evidence; no theorem
  `inf_p Δ_p ≥ ε₀ > 0` is proved.

## 5. Proved / numerical / interpretive ledger
**Proved (exact algebra).** `<A,C>=Γ_θ` is an index-3 lattice containing `Γ(2)`; mod-p reductions
are `SL2(Fp)`; A,C are unipotent of order p. The analytic coordinate `u` does not reduce mod p, but
the twisted cocycle on `[0,1]×SL2(Fp)` is well defined. The induced block identities and p-periodic
Hurwitz grouping are exact for `Re s>1/2`; finite-order unipotent tails give the `s=1/2` pole with
invariant-projector residue. `SL2(Fp)` has `p+4` irreps/classes; the explicit families satisfy
unitarity and `A^p=C^p=I`.

**Numerical / computer-assisted (finite N, finite p).** `δ_AC=0.828950928653832` at N=24/32/40
(agreement `2.22e-16`); 24 nonleading determinant zeros in `Re∈[0.25,0.72]`, `Im∈[0,30]` with the
convergence table above; rightmost nonleading Re `0.4734398616`; `Δ_ess=0.3555110670`; no nonleading
root above `Re=1/2` in the window. H2B: principal dominates at p=5,7,11,13, `Δ_p∈[0.202107,0.235747]`;
all `ρ_ρ(δ_AC)` values and family roots are in the output and JSON.

**Interpretive / open.** H2A strict `<1e-8` across N=24,32,40 fails at high Im (only N=32→40 meets
`<1e-6` and is `<1.5e-7`); a positive window-limited gap is observed. Zeros below `Re s=1/2` lie in
the meromorphic continuation and require zeta-renormalization to be called resonances of a
trace-class operator; the asymptotic gap as `Im→∞` remains unproved. H2B uniform positivity
`inf_p Δ_p>0` (all irreps, all high Im) is not proved; BGS is the wrong theorem. Finite-p evidence
for p=5,7,11,13 supports a positive floor around `0.20–0.24`.

## 6. Reproduce
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round29_complex_ruelle.py > output_round29_complex_ruelle.txt
```

Runtime of the reported run: `540.5 s` (16 workers; BLAS threads set to 1 by the script).
The script writes only `output_round29_complex_ruelle.txt` (via stdout redirection) and
`round29_resonance_table.json` inside `~/newmath/experiments`; it writes nothing outside
`~/newmath`, and `~/lean` plus `~/newmath/lean` remain untouched.
