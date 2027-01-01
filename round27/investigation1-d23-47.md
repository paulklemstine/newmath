# Round 27 — Investigation 1: D=23 spectral test and D=47/D=31 class-group (Galois) decompositions

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round27_inv1.py`.
**Output:** `../experiments/output_round27_inv1.txt` (runtime ~61 s). `~/lean` read-only, untouched.
**Related:** `round27/plan.md` Inv. 1, `round27/latest-paper.tex`, `round26/frontier1-d23.md`,
`round25/forest-d5-audit.md`, `round24/generalized-forms.md`,
`results/eisenstein-and-class-number-bridges.md`, `round9/SUMMARY.md`, `round9/class-number-5.md`,
`round13/pell-classgroup.md`, `round17/numberfield-classfield.md`.

## 0. Verdict and corrections to the plan

1. **Exact D=23 data verified.** `a23(n)=(r_Q1(n)-r_Q2(n))/2` agrees with `eta(tau)eta(23 tau)` for all
   `n<=10^6` (0 mismatches), and primitive `(c_Q1-c_Q2)/2=[n^-s]L(f23)/zeta(2s)` for all `n<=10^6`
   (0 mismatches). PARI `lfunetaquo` gives 15 positive zeros (first 10 as Round 26); `L(f23,1/2)=0.174036326987934`
   (root number +1, no central zero).
2. **Hypothesis 1A is false as a literal *peak* statement, true/stronger as a *dip* statement.** `L(s,f23)` is
   entire, so its zeros are zeros, not poles. The raw Gaussian-smoothed cosine/Mellin sum
   `S_X(t)=sum_{n<=8X} a23(n)n^{-1/2}e^{-n/X}e^{it log n}` has **minima** at zeros. As a dip detector
   (`|S_X|` minima) it resolves all 15 zeros with no residue subtraction to
   `max|Delta gamma|=0.00410 (X=1e4), 0.00026 (X=1e5), 0.00002 (X=1e6)`. Drift fits are
   `offset ~ X^{-1.109}`, `max|S_X(zero)| ~ X^{-0.999}`: no positive `X^alpha` drift.
3. **Log-derivative weighting gives peaks and separation, but not the strict 1A numbers.** Using the exact
   Euler coefficients of `-L'/L` (supported on prime powers; `(c*a)(n)=a(n)log n` checked to `n<=300`), the
   smoothed `|G_X(t)|` has local maxima at zeros. Full scans `[4,25]` at `X=1e4,1e5` put all 15 zeros in the top-15
   local maxima (15/15) and separate consecutive zeros. Peak-offset maxima are `0.302, 0.1448, 0.0535`; counts
   with `|Delta gamma|<=0.05` are `4/15, 7/15, 13/15`. Thus strict `0.05` at `X=1e5` **fails** for literal peak
   positions (offset fit `~X^{-0.376}`; slow approach).
4. **Null sign shuffles correct “5 sigma peaks.”** For the raw sum at `X=1e5`, true `|S_X(zero)|` is far below
   1000 Rademacher-sign shuffles (`mean 2.042, std 1.051`): 0/1000 draws have any zero-frequency value `<=`
   the largest true value; Rayleigh per-zero `p in [4.7e-9,2.94e-6]`, worst equivalent `z=5.05`, product
   `~10^{-99.9}` — a >5-sigma **dip** detection. For `|G|`, fixed-frequency true heights `7.30-9.51` have only
   `z=[0.35,1.04]` against shuffles (`mean 6.17, std 3.20, max 21.9`); individual peaks are **not** 5 sigma.
   Log-derivative significance is collective: true top-15 alignment `15/15` vs shuffled `mean 5.60, max 9/15`
   (100 shuffles; fraction `>=15` is 0), though shuffled scan maxima exceed the true max 99% of the time.
5. **Pole-free advantage is real but narrower than the plan implies.** Raw `S_X(0)=0.17404` for D=23 is `O(1)`
   (approaching `L(1/2)=0.174036`); the full Gaussian lattice raw sum grows as `X^{1/2}`
   (`552.90, 1756.85, 5564.08` vs pole prediction `pi^{3/2}X^{1/2}=556.83,1760.86,5568.33`), and the Gaussian
   primitive tree raw `T(0)=194.6, 1096.2` grows from its `s=1` pole. D=23 has no `s=1` pole and no `1/zeta(2s)`
   denominator artifact. But absence of a pole does not turn zeros into peaks: explicit-formula/log-derivative
   weighting or dip inversion is still needed. At the same Gaussian cutoff, the Gaussian tree raw detector at
   zeta zeros gives `|T|=1.07-6.22` while a 500-shuffle null has `mean 7.05, std 3.63` (z `[-1.65,-0.23]`): with
   Gaussian smoothing and no residue subtraction it is not a clean significant peak detector either.
6. **D=47 decomposition proved and checked.** `K=Q(sqrt(-47))`, `h=5`, `Cl=C5`, `Gal(H_K/Q)=D5`. Five reduced
   forms collapse to **three norm-distinct Epstein zetas** `A0,A1,A2`; exact cos combinations isolate the two
   Galois-conjugate weight-1 L-functions over `Q(sqrt5)`. They are the two embeddings of the **single** LMFDB
   orbit **`47.1.b.a`** (dim 2, not two labels); rational trace matches all 2000 cached LMFDB traces exactly
   (0 mismatches, max error 0). Primitive versions divide by `zeta(2s)` with no extra local correction; the
   `s=1` pole cancels exactly (`1/2+cos(2pi/5)+cos(4pi/5)=0`).
7. **D=31 and D=47 enumeration.** `h(-31)=3`, `Cl=C3`; the theta form `(theta_Q0-theta_Q1)/2` matches PARI
   `31.1.b.a` coefficients for `n<=2000` (0 mismatches). Unlike D=23, `eta(tau)eta(31 tau)` is not on
   `Gamma_0(31)` with scalar character (`1+31=32` not divisible by 24; T-multiplier `e^{2 pi i/3}`). Also
   `h(-47)=h(-188)=5`; primitive `a^2+47b^2=c^2` solutions up to `c<=500` are 45 absolute solutions (22 odd-c,
   23 even-c), all explained by two principal square parametrizations (nonmaximal order for odd c, maximal order
   for even c), not an `h=5` forest.

## 1. D=23: identities, zeros, and spectral tests

Class group `C3`, forms `Q1=[1,1,6]`, `Q2=[2,1,3]`, `Q3=[2,-1,3]`; `Z_Q2=Z_Q3=2 zeta_g`, `Z_Q1=2 zeta_0`
(`w_K=2`). Round 26 identities rechecked:
`Z_Q1-(1/2)(Z_Q2+Z_Q3)=2L(s,f23)`, primitively `Z_Q1^prim-(1/2)(Z_Q2^prim+Z_Q3^prim)=2L(f23)/zeta(2s)`.
`L(s,f23)` is the `S_3` Artin L-function for the order-3 class character of `Q(sqrt(-23))`, root number +1,
`L(1/2)=0.174036326987934`. First 15 positive zeros:
`5.1156833288, 7.1592622905, 8.8813965737, 10.2820274009, 11.4300363530, 12.9344096677, 14.6624809546,
16.4982325134, 17.1012633036, 18.0806617434, 19.1102037840, 20.3025554183, 22.0199531927, 22.7103606931,
23.8498789266`.

### 1.1 Raw Gaussian-smoothed Mellin-cosine sum (dips)

`S_X(t)=sum_{n<=8X} a23(n)n^{-1/2}e^{-n/X}e^{it log n}` approximates `L(1/2+it)`, so zeros are dips:

| `X` | `max|min-offset|` | `mean|offset|` | `max|S_X(zero)|` | median bg `|S|` |
|---:|---:|---:|---:|---:|
| `1e4` | 0.00410 | 0.00134 | 0.0391 | 1.2197 |
| `1e5` | 0.00026 | 0.00009 | 0.00396 | 1.2234 |
| `1e6` | 0.00002 | 0.00001 | 0.00039 | 1.2237 |

All 15 minima are found; adjacent zeros remain separated. Raw `S_X(0)=0.17404` tends to `L(1/2)=0.174036`
at all X (no `X^{1/2}` residue leakage), and null shuffles at `X=1e5` give `mean|S|=2.042, std=1.051`,
0/1000 draws with any zero-frequency `|S|` `<=` the largest true value, and Rayleigh per-zero
`p in [4.7e-9,2.94e-6]` (worst `z=5.05`, product `10^{-99.9}`). Thus the raw sum is a >5-sigma **dip** detector,
not a peak detector, with no residue subtraction.

### 1.2 Log-derivative / explicit-formula detector (peaks)

`-L'/L(s)=sum c(n)n^{-s}` has `c(n)=0` off prime powers, with `c(p^k)=d_k log p`, `d_0=2,d_1=a_p,
d_k=a_p d_{k-1}-chi_{-23}(p)d_{k-2}`, and `c(23^k)=log 23` (ramified factor `(1-23^{-s})^{-1}`).
`G_X(t)=sum c(n)n^{-1/2}e^{-n/X}e^{it log n}` has peaks at zeros:

| `X` | `max|peak-offset|` | `mean|offset|` | heights min/med/max | median bg | `<=0.05` |
|---:|---:|---:|---|---:|---:|
| `1e4` | 0.3023 | 0.1332 | 5.25/6.51/7.29 | 5.184 | 4/15 |
| `1e5` | 0.1448 | 0.0563 | 7.34/8.89/10.20 | 5.546 | 7/15 |
| `1e6` | 0.0535 | 0.0232 | 10.27/11.26/12.45 | 5.578 | 13/15 |

Full scans at `X=1e4,1e5` put all 15 zeros in the top-15 local maxima (15/15); 16th maximum is below the 15th
(`5.25 vs 5.87` at `1e4`; `7.34 vs 8.33` at `1e5`), so close pairs separate. No positive drift
(`offset ~ X^{-0.376}`). Strict `0.05` fails at `X=1e5`, and fixed-frequency heights are not 5 sigma against
sign shuffles (`z=[0.35,1.04]`); significance is the 15/15 collective alignment (shuffled `mean 5.6, max 9`,
`p=0` in 100 shuffles).

### 1.3 Same-cutoff Gaussian tree comparison and pole-free verdict

Primitive Pythagorean triples `c=m^2+n^2<=8X` (`1,273,232` up to `8e6`) were summed with Euclidean critical
weight `c^{-1/4}e^{-c/X}e^{it log sqrt(c)}`. At `X=1e4,1e5`, `|T(zeta zero)|=1.07-4.76, 1.07-6.22` with median
background `1.34,1.29`; a 500-shuffle sign null at `X=1e5` gives `mean 7.05, std 3.63`, z `[-1.65,-0.23]`
(negative!), and `T(0)=195, 1096` is pole-dominated. Therefore the pole-free advantage is **real** in raw
amplitude/no residue subtraction/no denominator artifact; it is **not** an automatic peak/significance
advantage. The D=23 raw dip detector has far higher contrast than the Gaussian tree raw detector; the D=23
log-derivative detector gives clean separation but not 5-sigma peak heights and not `<0.05` peak positions at
`X=1e5`. All detector tests are finite-X Gaussian-smoothed Dirichlet polynomials (`M=8X`), not zero proofs.

## 2. D=47: class group C5, exact cos-weighted decomposition, zeros, enumeration

`K=Q(sqrt(-47))`, discriminant -47, `h=5`, `Cl=C5=<g>`, `g=[2,1,6]`; forms/classes:
`Q0=[1,1,12]` (0), `Q1=[2,1,6]` (g), `Q2=[3,-1,4]` (g^2), `Q3=[3,1,4]` (g^3), `Q4=[2,-1,6]` (g^4).
Conjugation/inversion gives `Z_Q1=Z_Q4=2 zeta_g=2 zeta_{g^4}`, `Z_Q2=Z_Q3=2 zeta_{g^2}=2 zeta_{g^3}`, so only
three distinct Epstein zetas occur: `A0=Z_Q0=2 zeta_0`, `A1=Z_Q1=Z_Q4=2 zeta_g`, `A2=Z_Q2=Z_Q3=2 zeta_{g^2}`
(`r_Q1=r_Q4`, `r_Q2=r_Q3` checked exactly for `n<=2000`, and identically by `(x,y)->(x,-y)`).

For `chi_k(g)=e^{2 pi i k/5}`, Fourier inversion gives
`L(s,chi_k)=zeta_0+2cos(2pi k/5)zeta_g+2cos(4pi k/5)zeta_{g^2}
= A0/2+cos(2pi k/5)A1+cos(4pi k/5)A2`.
Using `cos(2pi/5)=(sqrt5-1)/4`, `cos(4pi/5)=-(sqrt5+1)/4`:
```
L1(s)=L(s,chi_1)=L(s,chi_4)= A0/2 + (sqrt5-1)/4 A1 - (sqrt5+1)/4 A2
L2(s)=L(s,chi_2)=L(s,chi_3)= A0/2 - (sqrt5+1)/4 A1 + (sqrt5-1)/4 A2.
```
Equivalently `L1+L2=A0-(A1+A2)/2`, `L1-L2=(sqrt5/2)(A1-A2)`. In integer coefficient form with
`T(n)=r_Q0(n)-(r_Q1(n)+r_Q2(n))/2` and `d(n)=(r_Q1(n)-r_Q2(n))/2`,
`[n^-s]L1=(T(n)+sqrt5 d(n))/2`, `[n^-s]L2=(T(n)-sqrt5 d(n))/2`; exact formula error 0. First coefficients:
`L1: 1, 0.618034, -1.618034, -0.618034, 0, -1, 0.618034, -1, 1.618034, ...`;
`L2: 1, -1.618034, 0.618034, 1.618034, 0, -1, -1.618034, -1, -0.618034, ...`.

**Primitive version.** `Z_Qj^prim=Z_Qj/zeta(2s)` (primitive counts `c_Qj(n)=sum_{d^2|n} mu(d) r_Qj(n/d^2)`);
the same combinations give `L_k/zeta(2s)`, checked by Mobius-square convolution to `n<=2000` (error 0). No
extra local corrections: `h=5` odd forces the ramified prime ideal `P|47` to satisfy `[P]^2=[(47)]=0` in `C5`,
hence `[P]=0` and `chi_k(P)=1`; at 47 the `L/zeta(2s)` local factor is
`(1-47^{-2s})/(1-47^{-s})=1+47^{-s}`, matching primitive ideals. Also `-47==1 (mod 8)`, so 2 splits. (Split-only
equation series excluding primes do have local factors at `2,47` as in Round 25; full primitive Epstein series
do not.) Each all-rep `Z_Qj` has residue `2 pi/sqrt47=0.9164967714`; each primitive `Z_Qj^prim` has residue
`12/(pi sqrt47)=0.5571632261`. Since `1/2+cos(2pi/5)+cos(4pi/5)=0`, both combos cancel `s=1` exactly
(floating weighted residue `~1e-16`); `L1,L2` are entire weight-1 cusp-form L-functions.

**Newform/LMFDB.** PARI `mfinit([47,1,Mod(46,47)],1)` has dimension 2 and `lfunmf` gives two L-functions. The
LMFDB orbit is **`47.1.b.a`** (weight 1, level 47, dim 2 over `Q(sqrt5)`, `char_order=2`,
`field_poly=[-1,-1,1]`, `cm_discs=[-47]`, `artin_image=10.1`). Using cached `/tmp/opencode/lmfdb_47.json`,
`Tr(a_n)=[n^-s](L1+L2)` matches all 2000 LMFDB traces with 0 mismatches, max deviation 0.0; the two embeddings
are the two Galois-conjugate weight-1 forms (one orbit, not two labels). `L1(1/2)=0.247742642522895`,
`L2(1/2)=0.359728385187674` (nonzero). First 15 zeros from PARI:
`L1`: `4.44331728, 5.40411667, 6.73380655, 8.81022396, 10.50369075, 11.52817428, 12.50277346, 13.54757721,
14.90531003, 16.07886949, 17.42805958, 17.78661401, 18.85664185, 20.60813210, 21.75225071`;
`L2`: `2.98743470, 6.34108979, 7.70850801, 8.97411680, 9.66769551, 10.84649756, 12.42821255, 13.81816516,
15.30703877, 16.39761300, 17.03809805, 18.42502008, 19.18906243, 19.86125118, 20.64046340`.
These extend Round 13's 9/8 zeros to 15 each.

**No h=5 forest.** `h(-47)=5` and the nonmaximal order `Z[sqrt(-47)]` has discriminant -188 with `h(-188)=5`,
`Cl=C5`. Primitive absolute solutions of `a^2+47b^2=c^2` up to `c<=500`: 45 total (22 odd-c, 23 even-c). All
22 odd-c solutions equal the square parametrization over `Z[sqrt(-47)]`:
`(|m^2-47n^2|, 2mn, m^2+47n^2)`; all 23 even-c solutions equal the maximal-order square parametrization
`(|u^2-47v^2|/2, uv, (u^2+47v^2)/2)` (`u,v` odd coprime). Thus h=5 lives in the ideal/Epstein class character
decomposition, not in five geometric trees (parallel to Round 25/26; Round 9's h=5 `P_K` formula is the
character average now separated into 3 norm-distinct zetas and 2 conjugate non-abelian L-functions).

## 3. D=31 (h=3) analogous check

`h(-31)=3`, `Cl=C3`, forms `Q0=[1,1,8]`, `Q1=[2,1,4]`, `Q2=[2,-1,4]` (`r_Q1=r_Q2`). Theta coefficients
`a31=(r_Q0-r_Q1)/2=(1,-1,0,0,-1,0,-1,1,1,1,0,0,0,1,0,-1,0,-1,-1,0,...)`; exact identity
`Z_Q0-(1/2)(Z_Q1+Z_Q2)=2L(s,chi)` and primitive `/zeta(2s)` checked by Mobius convolution to `n<=2000`
(0 mismatches). PARI `mfinit([31,1,Mod(30,31)],1)` has dimension 1 and matches our theta coefficients to
`n<=2000` (0 mismatches): rational weight-1 newform **`31.1.b.a`**, `L(1/2)=0.217749473689204!=0`. First 15
zeros: `4.166215, 6.925720, 8.198165, 9.568263, 10.639654, 12.318888, 13.476438, 15.369550, 16.187299,
17.300447, 18.762985, 19.126826, 20.149904, 21.731605, 22.858704`. `eta(tau)eta(31 tau)` is **not** the
Gamma-0(31) form: its eta T-multiplier is `e^{2 pi i/3}` because `1+31=32` is not divisible by 24, so the theta
series is genuinely a different (but 1-dimensional space) form; do not reuse the D=23 eta-product shortcut.

## 4. Exact class-character theorem / checked identities

Let `K` be imaginary quadratic with maximal order discriminant `D_K<0`, `w=2` (`D_K<-4`), class group `G`,
reduced forms `Q_j`, and `Z_Qj(s)=sum_{(x,y)!=0}Q_j(x,y)^{-s}=2 sum_{[I]=class_j}N(I)^{-s}`. For
`chi in G^v`, `L(s,chi)=sum_I chi(I)N(I)^{-s}`, and primitive ideals `P_k(s)`,
`A_chi(s)=sum_{I primitive}chi(I)N(I)^{-s}=L(s,chi)/zeta(2s)` exactly: at split p the local factor is
`(1-p^{-2s})/((1-chi(p)p^{-s})(1-chi(pbar)p^{-s}))`; inert p gives 1; ramified `p=P^2` gives
`(1-p^{-2s})/(1-chi(P)p^{-s})=1+chi(P)p^{-s}` since `chi(P)^2=1`. Therefore
`Z_Qj^prim=w P_{class_j}=(2/h) sum_chi chi^{-1}(class_j)L(s,chi)/zeta(2s)`. Removing `zeta(2s)` gives the
all-representation identities. For D=-23 this yields `Z_Q1^prim-(Z_Q2^prim+Z_Q3^prim)/2=2L/ζ(2s)`; D=-31 is
the h=3 analogue; D=-47 is the cos-weighted pair above. A nontrivial character combination cancels the `s=1`
pole because `sum_j chi(g^j)=0`. Distinguish all-representation `Z_Qj` (`r_Qj` counts; D=23 coefficients
equal L(f23) without `1/zeta`), primitive Epstein `Z_Qj^prim=Z_Qj/zeta(2s)` (no extra local factors), and
split-only equation series (extra local factors at `p|2D`, as in Round 25). All coefficient checks are exact
finite integer/LMFDB checks (`n<=10^6` for D=23; `n<=2000` for D=31,47); no new zero/GRH theorem is claimed.

## 5. Honest limits, corrections, and corrected blueprint statements

**Limits.** Zero lists are PARI `lfunzeros`/`lfunmf` numerical critical-line zeros, not proofs of GRH,
simplicity, or completeness. Detector results are finite-X Gaussian-smoothed Dirichlet-polynomial experiments
(`M=8X`), with raw offsets limited by grid/interpolation and log-derivative offsets by smooth background/
interference; strict 0.05 and 5-sigma peak claims fail as stated. The Gaussian tree comparison uses the same
Gaussian parameter in norm `c` and Euclidean critical weight `c^{-1/4}` (not the sharp height cutoff `c<=X^2`
of Round 24); 2 local tree cells per X had no interior local maximum, so tree peak offsets are indicative only.
Truth for D=47 used the cached LMFDB JSON (2000 traces); labels 23.1.b.a/31.1.b.a were corroborated from public
LMFDB documentation, not live-fetched (live API reCAPTCHA). D=47 solution enumeration is only `c<=500`; no full
integral-automorphism graph enumeration was done. No Lean files were edited or checked; `~/lean` untouched.

**Corrected 1A.** For entire `L(s,f23)` with `a23=(r_Q1-r_Q2)/2` (no residue subtraction, no `1/zeta(2s)`),
the raw Gaussian-smoothed Mellin-cosine sum gives sharp **dips** matching all 15 zeros with
`max|Delta gamma|=0.0041 (1e4), 0.00026 (1e5), 0.00002 (1e6)`; sign-shuffle nulls give >5-sigma dip
significance. The `-L'/L` weighted detector gives actual peaks and separates all 15 zeros (15/15 top-15
alignment) at `1e4,1e5`, but offsets `0.302,0.145,0.0535` approach `<0.05` only slowly and fixed-frequency
heights are not 5 sigma against sign shuffles. Pole-free advantage is real for raw amplitude/no subtraction
(D23 raw `S_X(0)->0.174`; Gaussian lattice/tree pole leakage grows as `X^{1/2}`/`X^{3/4}`), but not an
automatic peak-extraction or SNR advantage; same-cutoff raw Gaussian tree peaks are not significant under
sign shuffles either.

**Corrected 1B (D=47).** `K=Q(sqrt(-47))`, `h=5`, `Cl=C5`, `Gal(H_K/Q)=D5`. With the three norm-distinct
Epstein zetas `A0=Z_Q0`, `A1=Z_Q1=Z_Q4`, `A2=Z_Q2=Z_Q3`, the all-rep/primitive(`/zeta(2s)`) combinations
`L1=A0/2+cos(2pi/5)A1+cos(4pi/5)A2=L(s,chi_1)=L(s,chi_4)` and
`L2=A0/2+cos(4pi/5)A1+cos(2pi/5)A2=L(s,chi_2)=L(s,chi_3)` cancel the pole and isolate the two
Galois-conjugate weight-1 forms in the single LMFDB orbit **47.1.b.a** (dim 2 over `Q(sqrt5)`; 2000-trace
match exact). No local corrections for D=-47; first 15 zeros of both embeddings in §2. The h=5 “forest” is a
character/ideal decomposition, not five trees (a^2+47b^2=c^2 up to c<=500 gives two principal square families).

**D=31.** `h(-31)=3`, `Cl=C3`; `31.1.b.a` is the rational weight-1 theta form
`(theta_Q0-theta_Q1)/2` with `Q0=[1,1,8], Q1=[2,1,4]`; `Z_Q0-(1/2)(Z_Q1+Z_Q2)=2L(s,chi)` and primitive
`/zeta(2s)`; no two-eta product because of the eta multiplier; `L(1/2)=0.21774947`, first 15 zeros in §3.
