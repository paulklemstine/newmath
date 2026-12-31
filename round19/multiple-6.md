# Round 19 — Multiple root-system Witten zetas VI: level-2 colored MZV relation modules at weight 12 and 16

**Date:** 2026-12-30 (round 19). **Script:** `../experiments/pythagorean_zeta_round19_multiple.py` → `../experiments/output_round19_multiple.txt` (102 s). **Read first:** `round18/multiple-5.md`, `round17/multiple-4.md`, `round16/multiple-3.md`, `round15/a2-cubic.md`.

## 0. Verdict in a block

1. **Two Round-18 errors corrected.** (a) Round 18 applied round-17's weight-12 constants (`2^12−1`, `ζ(12)/π^12`) inside `red_to_parity` when reducing `W_p(2)` at `D≠6`. For `D=8` that produced wrong parity vectors and wrong numerical W-values. A weight-general reduction now matches KMT Theorem 8.1 exactly for the symmetric length classes (`|diff|≤10⁻⁹⁶` at D=6 and D=8). (b) Round 18's “D=8 actual rank 14 (one relation)” was an upper bound from one LLL relation, not a rank; the corrected affine span of the 15 selected `W` rows has rank **6** and relation dimension **9**, not 14/1.
2. **Exact weight-12 level-2 relation module.** The 31 parity symbols (`E^{eo},E^{oe},E^{oo}` at `(a,12−a)`, `a=2..11`, plus `O=(1−2⁻¹²)ζ(12)`) have true relation dimension **24** (value space dimension **7**) and motivic depth-graded map rank **6**. We construct the **full exact 24-dimensional rational relation basis** (small integer basis with max coefficient 19) as well as the **six explicit new relations** beyond colored double shuffle + level-2 cusp + Hirose period polynomials (max coefficient 18).
   Known subspace ranks in the 31-symbol space: colored level-2 DS **15**, + two Kaneko–Tasaka cusp relations **17**, + two valid interior Hirose period-polynomial relations **18** (DS+interior HR alone rank 16; HR adds one genuinely new dimension beyond DS+cusp).
   Thus `24−18 = 6` relations remain outside DS+cusp+Hirose. The five nonzero parity images of the six D=6 relations span a 5-dimensional space; modulo the known 18-dimensional span they contribute **3** of the 6 new dimensions, and **3** further new relations lie outside the `W_p(2)` span. The 22-term `c` certificate (LCM 2829645) has residual **1.1×10⁻⁹¹** at 90 dps.
3. **Exact weight-16 (D=8) W relation module.** The 43 parity symbols have true relation dimension **34** (value space dimension **9**); `dmap` rank is **8**. Known ranks: colored DS **21**, three cusp relations **24**, three valid Hirose interior rows **22** with DS, and DS+cusp+Hirose **25**. Therefore `34−24 = 10` relations lie beyond DS+cusp, and `34−25 = 9` beyond DS+cusp+Hirose.
   For the 35 `W_p(2)` rows: formal rank **20**, `dmap`-image rank **5**; the 15 rows independent modulo DS have true value rank **6** and relation dimension **9**. We list all nine corrected integer relations (max coefficient 4488); their `W`-symbol image span has rank 9 and intersects DS+cusp+Hirose in dimension **2**, so **7** dimensions are new. Round 18's printed vector `[0,0,−1946,0,177,0,3892,3892,−1150,−1946,3892,0,−1150,177,0]` is a genuine relation (residual **1.9×10⁻⁹⁴** at 90 dps) and in fact lies in the known DS+cusp+Hirose span, not in DS or DS+cusp alone.
4. **Corrected relation-module theorem/conjecture.** At even weight `N=2D`, the symbol space has dimension `M=6D−5`. Jin–Li's motivic depth-graded theorem (arXiv:1805.02126, ANT 2020) gives an injective derivation map `∂` of rank **D** on `gr₂`, with a 1-dimensional depth-one part; hence the motivic value space has dimension **D+1** (`ζ(2D)` plus the `D`-element basis `ζ^o(odd,odd)`) and the exact **relation dimension is `5D−6`**. Colored DS rank is `3D−3`; level-2 cusp dimension is `⌊D/2⌋−1`; valid Hirose interior rows have rank `⌊D/2⌋−1` but add exactly **1** dimension beyond DS (verified N=8,10,12,14,16).
   Predicted extra dimensions:
   ```
   beyond DS+cusp        = 2D − 2 − ⌊D/2⌋
   beyond DS+cusp+Hirose = 2D − 3 − ⌊D/2⌋
   ```
   Exact rank table verified for `D=4..14` (two primes for all `∂` ranks; DS ranks exact mod 10⁹+7; N=12,16 full exact rational kernels).
5. **Mechanism.** The extra relations are not a new modular cusp form at weight 12 or 16 beyond Kaneko–Tasaka/Hirose; they are the depth-2 **motivic derivation relations** of Jin–Li. The map `∂_{2n+1}` (their Lemmas 4.1–4.4) sends the `6D−5` parity symbols to the `D`-dimensional space spanned by `ζ^m(1;-1)⊗ζ^m(2D−1;-1),…`; its kernel is exact symbolically, and the only non-symbolic input is the rational depth-one scalar (one rational number per kernel basis vector, reconstructed from 90-digit values and verified by residuals `~10⁻⁹⁰`).

## 1. Literature and the exact level-2 dimension statement

- **Z. Jin, J. Li**, *Motivic multiple zeta values relative to μ₂*, arXiv:1805.02126 (Algebra & Number Theory 14 (2020) 2687–2732). Theorems 1.2–1.4 and 4.5–4.6 give the exact sequence
  `0 → P_ev^{o,m} → (gr₁H^odd ⊗ gr₁H^odd)^b → P(Γ₀(2))^∨ → 0`
  and prove (motivically) that `{ζ^{o,m}(k,N−k): k odd, 1≤k≤N−1}` is a basis of `gr₂H_N` for even `N`. Their Lemmas 4.1–4.4 give the explicit derivations `∂_{2n+1}` used here.
- **M. Kaneko, K. Tasaka**, *Double zeta values, double Eisenstein series, and modular forms of level 2*, Math. Ann. 357 (2013) 1091–1118, arXiv:1112.5697: level-2 double zeta definitions, double shuffle, cusp-form relations (`dim S_N(Γ₀(2))`), and the level-2 dimension conjecture.
- **M. Hirose**, *Colored double zeta values and modular forms of general level*, arXiv:2205.08507: colored DS relation (1.6), period-polynomial relations for `Γ₁(N)` (Theorems 3–4), and the formal space `D_{k,N}`.
- **M. Kaneko, D. Zagier / H. Gangl, M. Kaneko, D. Zagier**, period-polynomial relations for ordinary double zeta values; **F. Brown**, *Depth-graded motivic multiple zeta values*, for the depth-graded coaction and period-polynomial mechanism.
- **D. J. Broadhurst, D. Kreimer**, hep-th/9604128, hep-th/9611004: computational double-Euler-sum basis; at weight 12 the observed 7-dimensional value space agrees with `O`, products and alternating `U(odd,odd)` (numerically consistent with the Jin–Li basis).

**Exact dimension statement.** For even `N`, `dim_Q H_N^{depth≤2, μ₂} = N/2 + 1` motivically: one depth-one class (`ζ(N)∼π^N`) plus `N/2` classes in `gr₂` (`gr₁H` is 1-dimensional in each odd weight, and `∂` is injective on `gr₂`). Equivalently, the level-2 double-zeta space at weight 12 has dimension 7 and at weight 16 dimension 9. This proves the formal/motivic relation dimensions `24` and `34`; equality with the real-number ranks is verified numerically to 90 digits here (and is implied by the period conjecture).

## 2. Derivation map and exact symbolic algorithm

For the 31-symbol (weight 12) or 43-symbol (weight 16) parity basis we implemented `∂` from Jin–Li Lemmas 4.1–4.4:

- For even `n₁,n₂` (word letters `(ε₁ε₂, ε₂)`), Lemma 4.2 gives `∂_{2n+1}` as a rational combination of `e^{±1}(e⁰)^s`, with `s=n₁+n₂−2n−2`.
- For odd `n₁,n₂`, Lemma 4.4 gives the analogous formulas with Kronecker term `δ_{2n,n₁−1}`; for `n=0` we use Lemma 4.3. The weight-1 output is normalized by `ζ^m(1;−1)`, and `e^1(e⁰)^s → R_{s+1}·ζ^m(s+1;−1)`, `R_m = −2^{m−1}/(2^{m−1}−1)` for `m≥3`, `R_1=0` (matching Jin–Li Lemma 2.1).
- We cross-checked the implemented `∂` on the convergent `ζ^o(odd,odd)` basis against Jin–Li's explicit formula for `∂_{2n+1}(ζ^{o,m}(n₁,n₂))` (exact rational equality for all pairs at N=12); the 30 colored DS rows also lie exactly in `ker ∂`.

The exact kernel `K = ker ∂` has dimension `M−D` (`25` at N=12, `35` at N=16) and contains the depth-one vector `O`. On `K` the period is a rank-one rational functional `q`: for every `v∈K`, `v ≡ q(v)·O (mod true relations)`. We reconstruct the rational values `q(v)` from the 90-digit parity values by PSLQ (denominators up to `~10²³` at N=16; all residuals `<10⁻⁹⁰`). Then
```
R_true = {v∈K : q(v)=0},  dim R_true = 5D−6,
```
is an exact rational relation basis after rational reconstruction. This is a symbolic reduction modulo one rational scalar per kernel vector; the depth-graded part `K` is exact algebra.

## 3. Weight 12 (D=6) detail

`M=31`, `∂` rank **6**, `K` dim **25**, `R_true` dim **24** (max normalized residual `2.5×10⁻⁹¹`).
`W` reductions: formal rank **9**, `∂`-image rank **3**; actual real value rank **4** (`= 3+1`, the extra dimension is the depth-one direction); relation dimension **6**.

### 3.1 The six D=6 relations and `c`

The six length-10 vectors on the sorted compositions `(1113),(1122),(1131),(1212),(1221),(1311),(2112),(2121),(2211),(3111)` are:
```
[0,1,0,1,-2,0,-8,1,1,0]                       rel0 (pointwise formal, parity image 0)
[3536,-369,-442,-369,1360,0,-600,2637,-899,0] rel1 (= c)
[884,243,-221,243,-1546,-221,-2832,0,0,884]   rel2
[0,9,3,9,31,3,-112,0,0,0]                     rel3
[0,-135,32,-135,-66,32,0,0,0,0]               rel4
[0,10971,0,10971,-6118,0,0,0,0,0]             rel5
```
All six have parity-image in `R_true` (exact rank membership) and residuals at 90 dps:
`3.5×10⁻⁹⁶, 1.1×10⁻⁹¹, 2.2×10⁻⁹², 9.7×10⁻⁹⁵, 8.8×10⁻⁹³, 7.0×10⁻⁹¹`.
The complete 22-term parity certificate for `c` remains support 22 / LCM denominator **2829645**, residual `1.1×10⁻⁹¹`.
The five nonzero parity images span a 5-dimensional subspace of `R_true`.

### 3.2 Known relation spans and six new relations

- Colored level-2 DS: rank **15**.
- Kaneko–Tasaka cusp relations `[1,−14,−18,−14,1]`, `[1,−18,23,−18,1]` on `E^{oo}(2,10)…E^{oo}(10,2)`: residual `3.1×10⁻⁹²`, `4.3×10⁻⁹²`; independent of DS → rank **17**.
- Hirose full `W⁺₁₀,₂` has dim 4 and rank 4. Two basis rows have boundary `S=1` terms outside the convergent 31-symbol basis (these involve boundary/log²-type data); the two valid interior rows lie in `ker ∂`, rank 2, and `DS+HR_interior` has rank 16, while `DS+cusp+HR_interior` has rank **18**. Thus the two interior period-polynomial relations add **1** new dimension beyond DS+cusp (one of their combinations lies in DS+cusp); Round 18's statement that they add nothing was not verified there and is false.
- The 24-dimensional true relation space contains the 18-dimensional known span with quotient dimension **6** (`=24−18`).

The full 24-dimensional relation basis found by LLL and verified exactly in `R_true` is in the output (24 vectors, max coefficient 19). A complement of 6 vectors beyond DS+cusp+Hirose is:
```
extra1 [1,-5,0,1,2,0,1,2,0,1,1,3,1,-1,1,1,1,-4,1,-1,1,1,-1,-1,0,1,1,1,-1,-1,0]
extra2 [2,0,-1,3,0,2,1,1,-2,-3,0,1,0,1,0,4,0,0,0,-3,-9,6,-5,-1,1,-4,4,-6,8,-3,1]
extra3 [-2,2,1,-2,3,7,-3,-3,0,-2,0,-2,1,8,-1,-7,-1,3,0,0,7,-2,-5,-6,1,2,5,0,-4,0,-1]
extra4 [-1,-2,-4,0,2,2,-1,3,16,-7,-15,4,1,-2,0,4,3,3,0,-1,0,-3,7,-5,-1,2,-5,1,3,-1,1]
extra5 [3,-4,-4,-2,5,13,1,-15,-2,5,0,9,1,-4,-6,1,6,3,3,-2,-6,-2,5,-5,0,3,-10,1,7,-2,1]
extra6 [2,-3,1,1,1,-3,-2,11,1,-1,-3,-9,6,8,-4,-8,2,3,3,-1,-8,7,7,-18,1,19,-11,-3,6,-1,1]
```
(Coordinates: `eo(a,12−a), oe(a,12−a), oo(a,12−a)` for `a=2..11`, then `O`.)
The five nonzero `W` relation images intersect the known 18-dimensional span in dimension 2; hence they contribute **3** new dimensions, and the remaining **3** new dimensions are not visible in the 10-dimensional `W_p(2)` span. The `D=6` relation `c` is thus a genuine level-2 double-zeta identity outside DS+cusp+Hirose, and it is one of a 6-dimensional residual module.

## 4. Weight 16 (D=8) detail and correction of Round 18

`M=43`, `∂` rank **8**, `K` dim **35**, `R_true` dim **34** (max normalized residual `2.0×10⁻⁹⁰`). Value space dimension 9.
Known ranks: DS **21**; three cusp relations on `E^{oo}(2,14),…,E^{oo}(14,2)`:
```
[-2,25,69,-4,69,25,-2],  [1,-18,34,-124,34,-18,1],  [6,-98,27,-20,27,-98,6]
```
with residuals `1.1×10⁻⁹⁹`, `2.8×10⁻¹⁰⁰`, `2.9×10⁻⁹⁹` and exact membership in `R_true`; `DS+cusp` rank **24**.
Hirose full `W⁺₁₄,₂` rank 5, three valid interior rows rank 3: `DS+HR_interior` rank **22** (adds 1 to DS), `DS+cusp+HR_interior` rank **25** (adds 1 to DS+cusp). Quotient: `R_true` beyond DS+cusp = **10**, beyond DS+cusp+Hirose = **9**.

Corrected `W_p(2)` computations:
- All 35 tuples: formal rank **20**, `∂`-image rank **5**; true value rank **6** (`=5+1`), relation dimension **29**.
- The 15 rows independent modulo DS are indices `[0,1,2,3,4,5,6,7,8,9,10,12,13,14,15]` (tuples printed in output). Formal rank 15, true value rank **6**, relation dimension **9**.
- Nine verified integer relations among those 15 W-values (max coefficient 4488; all map to `R_true` exactly) are in the output. Two dimensions of their symbol span lie in DS+cusp+Hirose; **7** dimensions are new beyond the known span.
- The Round-18 vector `[0,0,−1946,0,177,0,3892,3892,−1150,−1946,3892,0,−1150,177,0]` is a true relation of the corrected W-values (residual `1.9×10⁻⁹⁴` at 90 dps) and is in DS+cusp+Hirose (not in DS or DS+cusp alone). Round 18's “rank 14” came from observing only this one small-coefficient vector; the other relation directions have larger coefficients (up to ~10³) and were missed by their LLL scaling, and the numerical W-values themselves had been produced with the wrong weight-12 reduction constants. Corrected rank is **6**, not 14; relation dimension is **9**, not 1.

## 5. Corrected relation-module theorem/conjecture

At even weight `N=2D`:
```
symbols M = 3(N−2)+1 = 6D−5
rank ∂    = D
true value dimension = D+1   (1 depth-one + D gr₂)
true relation dim    = M − (D+1) = 5D−6
colored DS rank      = 3D−3
cusp dim S_N(Γ₀(2))  = ⌊D/2⌋ − 1
valid Hirose interior rank = ⌊D/2⌋ − 1, but adds exactly 1 dimension beyond DS
predicted extra beyond DS+cusp        = 2D − 2 − ⌊D/2⌋
predicted extra beyond DS+cusp+Hirose = 2D − 3 − ⌊D/2⌋
```
Exact computations (two primes for `∂`; DS rank mod 10⁹+7; direct exact rational kernels at N=12,16):
```
 D | N  | M  | ∂rank | DS | cusp | true dim | true rel | extra DS+cusp | extra DS+cusp+HR
 4 |  8 | 19 |    4  |  9 |   1  |     5    |    14    |       4       |        3
 5 | 10 | 25 |    5  | 12 |   1  |     6    |    19    |       6       |        5
 6 | 12 | 31 |    6  | 15 |   2  |     7    |    24    |       7       |        6
 7 | 14 | 37 |    7  | 18 |   2  |     8    |    29    |       9       |        8
 8 | 16 | 43 |    8  | 21 |   3  |     9    |    34    |      10       |        9
 9 | 18 | 49 |    9  | 24 |   3  |    10    |    39    |      12       |       11
10 | 20 | 55 |   10  | 27 |   4  |    11    |    44    |      13       |       12
11 | 22 | 61 |   11  | 30 |   4  |    12    |    49    |      15       |       14
12 | 24 | 67 |   12  | 33 |   5  |    13    |    54    |      16       |       15
13 | 26 | 73 |   13  | 36 |   5  |    14    |    59    |      18       |       17
14 | 28 | 79 |   14  | 39 |   6  |    15    |    64    |      19       |       18
```
Hirose valid-row table N=8..16: `dim W⁺ = 3,3,4,4,5`; valid interior rows `1,1,2,2,3`; `DS+valid` always adds exactly 1 over DS.

Corrected `W_p(2)` formal/∂ ranks at D=4..8:
```
 D | #W | formal | ∂-image | W mod DS
 4 |  1 |    1   |    0    |    1
 5 |  4 |    4   |    2    |    4
 6 | 10 |    9   |    3    |    9
 7 | 20 |   15   |    4    |   12
 8 | 35 |   20   |    5    |   15
```
For D=6,8 the true W-value rank is `∂rank+1` (4 and 6); the extra depth-one direction accounts for the +1. We conjecture this persists (`∂rank = D−3` for D≥5, so W-value rank `D−2`), while the full parity relation module is governed exactly by `5D−6`.

## 6. Value basis and symbolic reduction

For weight 12 a convenient 7-element basis of the quotient `Q³¹/R_true` is
```
B7 = { O, E^{oo}(3,9), E^{oo}(5,7), E^{oo}(7,5), E^{oo}(9,3), E^{oo}(11,1), E^{eo}(2,10) }.
```
(The first six are `O` plus the five convergent `ζ^o(odd,odd)` pairs; the last is the extra boundary/regularized `gr₂` direction. The sixth `gr₂` basis direction of Jin–Li is the regularized `ζ^o(11,1)` direction, represented here by `E^{eo}(2,10)` modulo depth-one terms.) Every one of the 31 parity symbols reduces to a rational linear combination of `B7`; the membership test is exact rational linear algebra on the 24 relations `R_true` (the resulting denominator lcm is `79906318454760` in the chosen ordering). At weight 16 the analogous 9-element basis is
```
B9 = { O, E^{oo}(3,13), E^{oo}(5,11), E^{oo}(7,9), E^{oo}(9,7),
       E^{oo}(11,5), E^{oo}(13,3), E^{oo}(15,1), E^{eo}(2,14) }.
```
This makes the symbolic reduction algorithm completely explicit: apply the exact partial-fraction reduction `W_p(2)→` parity symbols, then reduce via `B7`/`B9` using the exact relation basis; any identity is certified by exact rational membership in `R_true`, with the single rational depth-one scalar `q` checked at 90 digits.

## 7. Comparison with the observed Broadhurst–Kreimer basis

At weight 12 the numerical 7-dimensional value space agrees with the span of `O`, the single-zeta products `ζ(3)ζ(9), ζ(5)ζ(7)` and the alternating sums `U(s,12−s)` (`s=3,5,7,9,11`), which was observed in Round 18. The present computation explains its dimension: Jin–Li's motivic basis gives `1+D=7` and `1+D=9` at weights 12 and 16; the algebraic relations among the 31/43 parity symbols are the exact `24`/`34`-dimensional module above. The Broadhurst–Kreimer basis is a compact numerical parameterization of the quotient by `R_true`, not an independent source of the extra relations; the motivic derivation map `∂` is the proof-level mechanism.

## 8. Open questions

1. Give a purely symbolic formula for the depth-one functional `q` on `K` (currently rational reconstruction from 90-digit values); equivalently, compute the extension class of `0→D₁→D₂→gr₂→0` at level 2 explicitly.
2. Prove the real-number period injectivity needed to pass from Jin–Li's motivic dimension `D+1` to equality of classical real-value ranks at all D; at present it is verified numerically at D=6,8.
3. Explain the exact 1-dimensional new contribution of the Hirose period-polynomial space beyond DS+cusp (`DS+HR` adds 1 for N=8..16) in terms of a specific Eisenstein/cusp period combination.
4. Compute the corrected `W_p(2)` value ranks at D=9..12 and test the conjectured formula `rank W values = D−2` (for D≥5).
5. Extend the exact depth-graded derivation analysis to rank-3 root systems (A₃, B₃/C₃) where the level-2/depth-2 Witten values involve higher-rank generalization of the Jin–Li/∂ framework.

## 9. Honesty boundary and reproducibility

- **Exact symbolic:** weight-general partial-fraction reductions; the derivation matrix `∂` from Jin–Li Lemmas 4.1–4.4 (validated against their explicit `ζ^o` formula); mod-two-prime ranks of `∂`; exact rational DS/cusp/Hirose membership tests; the KMT exact checks (diff `≤10⁻⁹⁶`); rational relation bases modulo the depth-one functional.
- **High-precision certificates (90 dps):** all relation residuals (`~10⁻⁹⁰`–`10⁻¹⁰⁰`); the rational values of the rank-one depth-one functional `q` on each kernel basis vector (reconstructed by PSLQ with denominators up to `~10²³`, verified by residuals). These establish the depth-one scalar numerically, not by an independent symbolic period computation.
- **Motivic vs real:** Jin–Li's theorem gives the motivic basis/dimension exactly; equality of the real-number dimension with `D+1` (i.e. absence of further period-kernel relations) is the standard period injectivity conjecture, checked numerically at D=6,8. No claim is made that the depth-one rational scalars are proved symbolically.
- **All main numerical values, 24- and 9-dimensional bases, cusp/HR relations, W-relation vectors and rank tables are reproduced in `output_round19_multiple.txt` and can be regenerated in ~102 s by `python3 pythagorean_zeta_round19_multiple.py`.**
