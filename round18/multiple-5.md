# Round 18 — Multiple root-system Witten zetas V: D=6 level-2 identity, colored double shuffle vs true value kernel, and new G₂ D=21 values

**Date:** 2026-12-30 (round 18). **Script:** `../experiments/pythagorean_zeta_round18_multiple.py` → `../experiments/output_round18_multiple.txt` (152 s). **Read first:** `round17/multiple-4.md`, `round16/multiple-3.md`, `round15/a2-cubic.md`, `round14/multiple-zeta-2.md`, `round10/eisenstein-witten.md`.

## 0. Verdict in a block

1. **D=6 reproduced and clarified.** The ten `W_p(2)` reduce exactly (partial fractions) into the 31-symbol parity basis
   `{E^{eo},E^{oe},E^{oo}(a,12-a): a=2..11} ∪ {O}` (30 colored parity double sums plus `O=(1−2⁻¹²)ζ(12)`).
   The formal rank of the ten reduction vectors is **9**; the pointwise rational relation is `d₂=[0,1,0,1,−2,0,−8,1,1,0]`; the six-vector homogeneous relation basis has rank **6**, so the ten values lie in a 4-dimensional `Q`-space. The `c` certificate has support **22**, LCM denominator **2829645**, residual `5.53×10⁻⁷²` (70 dps). Exact coefficients now match Round 17 after fixing a scale factor in the printout.
2. **The extra D=6 relation is NOT a consequence of level-2 colored double shuffle or period polynomials.** The exact colored level-2 double-shuffle space `D_{12,2}` (Hirose's colored relation (1.6), all color channels `A(2)={(0,1),(1,0),(1,1)}`, with convergent boundary and single-zeta ratios) induced on our 31 symbols has rank **15**, quotient dimension **16**. The two explicit level-2 cusp/modular relations among `ζ^{oo}` even-even values,
   `[1,−14,−18,−14,1]` and `[1,−18,23,−18,1]` (residuals `1.1×10⁻⁷²`, `8.8×10⁻⁷⁵`), are independent of `D_{12,2}` and raise the known rank to **17** (quotient **14**). The four Hirose period-polynomial relations (`dim W⁺_{10,2}=4`) give no additional constraint beyond colored DS + cusp modulo single-zeta/boundary terms. **`c` is outside this rank-17 space.**
3. **The true weight-12 parity value kernel is much larger (numerical).** 60-dps LLL on the 31 parity values gives rank **7** (`24` independent tiny-coefficient relations, first residuals `≤10⁻⁶⁰`). Equivalently, the 7-dimensional value space is spanned by the 3 products `π¹², ζ(3)ζ(9), ζ(5)ζ(7)` and the five `U(odd,odd)` alternating double sums `U(s,12−s), s=3,5,7,9,11` (eight symbols with one relation; `U(s,t)=Σ_{m>n}(−1)^{m+n}m^{-s}n^{-t}`). Adding `log(2)ζ(11)` raises the rank to 8, so it lies outside the 31-symbol depth-2 basis. This empirical basis is exactly the Broadhurst–Kreimer double-Euler-sum basis; it is **numerical evidence here, not a symbolic proof**.
4. **Relation module D=8,10,12 (exact formal part).** Exact modular ranks (two primes) in the `6D−5`-dimensional parity symbol space:
   ```
    D | M=6D−5 | W_formal | rank D_{2D,2} | quotient | W rank mod DS
    6 |   31   |     9    |      15      |    16    |       9
    8 |   43   |    20    |      21      |    22    |      15
   10 |   55   |    28    |      27      |    28    |      21
   12 |   67   |    36    |      33      |    34    |      27
   ```
   The colored double-shuffle rank is exactly `3D−3` and `W rank mod DS = 3D−9`. At **D=8**, an 80-dps LLL computation on the 15 quotient coordinates finds one further relation (max coefficient `3892`, residual `5.5×10⁻⁶⁶`), so the actual rank is **14**, one below the colored-DS prediction 15. At D=6 the actual rank is 4, four below the DS prediction 9. D=10,12 actual ranks remain unresolved here; rigorous upper bounds are 21 and 27.
5. **New exact G₂ values.** Exact KMT-V values `W_(a,b,b,b,a,a)(4)/π⁸⁴` for all six `a+b=7` length-class tuples of degree `D=21`; e.g.
   `W_(1,6,6,6,1,1)(4)/π⁸⁴ = 18583401445333556997033447140551369288003305545421959801 / 8118288985673907410218910971285149190988696809357847229182890107249254436814958557061605518189033292800000000000000000000`.
   Exact scaling `W_(1,6,6,6,1,1)(4)=W_(2,12,12,12,2,2)(2)` verifies the KMT arithmetic; no independent direct double sum was computed for weight 84.

## 1. D=6 detail

### 1.1 Parity basis and the 31-symbol space

Write (Round 17 conventions)
```
E^{eo}(a,b)=Σ_{n even>m odd} n^{-a}m^{-b},  E^{oe}(a,b)=Σ_{n odd>m even} n^{-a}m^{-b},
E^{oo}(a,b)=Σ_{n odd>m odd} n^{-a}m^{-b},   O=(1−2^{-12})ζ(12),
```
with `E^{ee}=2^{-12}Z_{++}=(E^{eo}+E^{oe}+E^{oo})/(2^{12}−1)`. There are **31** symbols at weight 12, not the “25” quoted in Round 17: `3×10+1=31`. The ten `W_p(2)/π¹²` are (70 dps; full list in output):
```
(1113) 3.8102663584968124770204173741641592138092294672569969749e-10
(1122) 8.545258002459964920499074505778269177016496688397683116e-10
(1131) 1.91891757266439876598680792799437442003268200326400411e-9
(1212) 3.484984712104022030808121580290710123674897880547287248e-9
(1221) 7.781753813499845245876991908737940483972230003976035722e-9
(1311) 3.243825964165567269694179785775426847146735235391321021e-8
(2112) 3.422870486362549854613346676838740330803822867314930807e-9
(2121) 7.715024267889593391637029876901415291656862096127334152e-9
(2211) 3.089193673766047741416569832441585128134163330095712819e-8
(3111) 3.159023549414260747542703523215018605699114413615116244e-8
```
The six-vector relation basis has rank 6 and residuals
`6.4×10⁻⁷⁷, 5.9×10⁻⁷², 1.2×10⁻⁷², 6.1×10⁻⁷⁵, 4.3×10⁻⁷³, 3.4×10⁻⁷¹`:
```
[0,1,0,1,-2,0,-8,1,1,0]                       (pointwise rational-function relation)
[3536,-369,-442,-369,1360,0,-600,2637,-899,0] (c)
[884,243,-221,243,-1546,-221,-2832,0,0,884]
[0,9,3,9,31,3,-112,0,0,0]
[0,-135,32,-135,-66,32,0,0,0,0]
[0,10971,0,10971,-6118,0,0,0,0,0]
```
The complete 22-term `c` certificate (LCM 2829645, residual `5.53×10⁻⁷²`) is in the output; its support is
`O; eo/oe/oo at (2,10),(3,9),(4,8),(5,7),(6,6),(9,3),(11,1)` (with distinct nonzero coefficients in the `oe` and `eo` sectors). Its 70-dps entries match Round 17.

### 1.2 Colored level-2 double shuffle and period-polynomial tests

We implemented the exact colored double-shuffle relation of Hirose (arXiv:2205.08507, eq. (1.6); for N=2 this specializes to Kaneko–Tasaka's level-2 double shuffle):
```
Σ_{j=0}^{r-1} C(s−1+j,j) Z^{r−j,s+j}_{a−b,b}
 + Σ_{j=0}^{s-1} C(r−1+j,j) Z^{s−j,r+j}_{b−a,a}
 = Z^{r,s}_{a,b}+Z^{s,r}_{b,a}+Z^{r+s}_{a+b},
```
for all `(a,b)∈A(2)` and convergent factors, with boundary `S=1,b=1` symbols killed and single colored weight-12 zetas replaced by their rational multiples of `O` (`Z^0_{12}=4096/4095·O`, `Z^1_{12}=-4094/4095·O`). The induced relation rank on the 31 parity symbols is **15** (quotient **16**). The exact formal tests:
```
rel0 (d2): in colored DS? True
rel1 (c):  in colored DS? False
rel2..rel5: in colored DS? False  (all four)
```
Adding the two explicit cusp relations `[1,−14,−18,−14,1]`, `[1,−18,23,−18,1]` on `E^{oo}(2,10),E^{oo}(4,8),E^{oo}(6,6),E^{oo}(8,4),E^{oo}(10,2)` raises the rank to **17**; `c` remains outside. These two relations are exactly the weight-12 level-2 cusp-form relations for `Γ₀(2)` predicted by Kaneko–Tasaka Theorem 5 (dim `S₁₂(2)=2`); their numerical residuals are `1.1×10⁻⁷²` and `8.8×10⁻⁷⁵`.

We also constructed Hirose's period-polynomial space `W̄^{Γ₁(2),+}_{10}` explicitly (tuple of 3 homogeneous degree-10 polynomials on the three cosets `A(2)`, under `1+S`, `1+U+U²`, even in X). Its dimension is **4** (`=dim M₁₂(Γ₀(2))=2 cusp +2 Eisenstein`). Its two non-boundary relations lie in the span of colored DS + cusp; the two boundary relations contain `S=1,b=1` colored terms (which reduce to `log(2)ζ(11)`-type boundary data) and after eliminating boundary variables add no relation beyond colored DS + cusp modulo single zetas. Thus **neither the full level-2 double shuffle nor period-polynomial/modular relations imply the D=6 `c` relation**.

### 1.3 Observed true value kernel at weight 12 (numerical)

LLL on all 31 parity values at 60 dps (`C=10⁴⁰`) finds **24 independent relations** (`0.0` to `1e−60` residual for small coefficient vectors; complete list available by rerunning the script/LLL). Hence the value space has dimension **7**. The 8-vector family
```
O,  ζ(3)ζ(9),  ζ(5)ζ(7),  U(s,12−s) (s=3,5,7,9,11)
```
has rank **7** (one relation), and adding `log(2)ζ(11)` raises the rank to 8. Explicitly, `rank(products)=3` for the three single-zeta products, `rank(products + five U)=7`. Thus the true value space is the depth-2 alternating Euler-sum basis observed by Broadhurst–Kreimer (`hep-th/9611004`, `hep-th/9604128`: products plus `U(odd,odd)`); this is finite numerical evidence, not an analytic proof. The `c` relation is one of the 7 extra relations beyond colored DS + cusp; it is not in their span.

**Honest status of the D=6 identity.** The reduction `W_p(2) →` colored double zetas is exact. The final 22-term relation and the 24-dimensional kernel are numerically verified at 60–70 digits, with exact small integer coefficients for the five extra relation vectors and `c`; the symbolic analytic proof of the extra 7 relations (beyond level-2 double shuffle + cusp/period polynomials) is open. Identifying them with explicit Broadhurst–Kreimer / Euler-sum reduction formulas is the clean next step.

### 1.4 Explicit small-coefficient weight-12 relations beyond colored DS + cusp

The 60-dps LLL kernel contains 24 independent integer vectors with small coefficients (max coefficients ≤20). Among them, the first few have support ≤15 and residual `≤10⁻⁶⁰`:
```
-eo(6,6)+eo(8,4)+oe(4,8)-oe(6,6)+oo(4,8)-2oo(6,6)+oo(8,4)=0
  (residual 3.8×10⁻⁶⁴, max coefficient 2)
-eo(11,1)+Σ_{a=2}^{11} oe(a,12-a)+oo(11,1)=0
  (residual 2.5×10⁻⁶³, max coefficient 1)
-3eo(2,10)-3oe(10,2)+oo(2,10)+oo(10,2)+O=0
  (residual 1.8×10⁻⁶², max coefficient 3)
```
All 24 are numerically exact to the displayed precision, and their row rank is 24 over `Q` (independent integer vectors). They are **not** consequences of colored DS (rank 15) or colored DS + the two level-2 cusp relations (rank 17); the quotient `E/Q·DS` has dimension 16, and the actual kernel has dimension 24. The gap is 7 at weight 12 (14- vs 7-dimensional in the quotient picture). The 24-vector basis is available explicitly on rerunning the LLL block of the script; none of the 7 extra relations was reduced to an explicit known Euler-sum identity in this round.

The corresponding 7-dimensional value space has a very compact numerical description. Writing
```
U(s,t)=Σ_{m>n>0} (-1)^{m+n} m^{-s} n^{-t},
```
the eight numbers
`O, ζ(3)ζ(9), ζ(5)ζ(7), U(s,12−s) (s=3,5,7,9,11)` span a 7-dimensional space
(`rank(products)=3`, `rank(products+five U)=7`). The value `log(2)ζ(11)` is not in the 31-symbol parity span (adding it gives rank 8); it is a boundary/exponent-1 colored double-zeta direction. The basis matches the Broadhurst–Kreimer double-Euler-sum basis, whose completeness is conjectural/computational in the literature, so the rank 7 statement is numerical verification here.

### 1.5 What was tested symbolically vs what remains analytic

- **Colored double shuffle** (Hirose (1.6), equivalent to Kaneko–Tasaka's level-2 double shuffle for convergent entries): exact rank 15 on the 31 symbols; does not contain `c`.
- **Level-2 cusp/modular relations** (`dim S₁₂(Γ₀(2))=2`): exact rank rises to 17; still does not contain `c`. All ordinary double-zeta shuffles and their weight-12 level-1 period relation are already in this rank-17 span.
- **Hirose period polynomials for Γ₁(2)** (`W⁺_{10,2}`, dim 4): two non-boundary relations lie in DS+cusp; the boundary ones reduce to colored double shuffle + single-zeta boundary terms. No new relation on the convergent parity space.
- **Ohno–Zagier / restricted-sum / Hoffman–Kamiya**: not generated independently here. For depth 2, the usual sum/weighted-sum consequences are contained in the double-shuffle space we used (Kaneko–Tasaka Theorem 1 and its weighted extensions). We did not implement a full level-2 Ohno–Zagier generating relation beyond the colored double shuffle.
- **Broadhurst–Kreimer / Euler-sum basis**: numerically rank 7 with `O, ζ3ζ9, ζ5ζ7` and five `U(odd,odd)`; this explains the 7 extra relations numerically but is not a symbolic proof.

Thus the D=6 `c` relation is a genuine extra analytic weight-12 level-2 double-zeta relation relative to the standard formal double-shuffle + modular/period-polynomial relations; the explicit 22-term identity is the certificate we can currently offer.

## 2. Relation module at D=8,10,12

The exact formal table above is the main structural result. Two changes relative to Round 17:
- Round 17's “quotient mod pointwise + parity” used only the KMT parity row modulo products; the **correct complete formal level-2 double-shuffle** space (all three color classes `A(2)` with regularized boundary) has rank `3D−3` in the `6D−5` parity symbols, quotient `3D−2`. Its action on the `W_p(2)` reduction vectors is exact and gives `W rank mod DS = 9,15,21,27 = 3D−9`.
- The formal W ranks in the full 31/43/55/67 symbol space are `9,20,28,36`; note at D=6 this is 9 (kernel 1 pointwise) while the actual ten-value rank is 4.

**Actual high-precision checks.**
- **D=6:** actual rank 4; kernel dimension 6; colored-DS prediction 9 → **5** extra value relations.
- **D=8:** select 15 W-reduction rows independent modulo colored DS; evaluate at 80 dps and run LLL (`C=10⁶⁵`, true-residual scale `10⁻⁷¹`, false-vector floor `10⁻⁶¹`). Exactly **one** extra relation is found (max coefficient 3892, residual `5.5×10⁻⁶⁶`); actual rank **14** (≤15). Any further relation has coefficient norm above about `10⁴` at this precision.
- **D=10,12:** exact formal bounds only: actual rank ≤21 (D=10), ≤27 (D=12). A 75-dps LLL at D=10 found candidate small residuals of order `10⁻⁶⁸` with coefficients `~3×10³` at the numerical accuracy boundary; these are not claimed as certified relations. Higher precision (≥100 dps for dimension 21, ≥130 dps for dimension 27) is needed to resolve the actual ranks.

**Refined relation-module statement.** The Round-17 conjecture that pointwise partial fractions + KMT parity (or even full colored double shuffle) generate the value relations is false at D=6 and D=8. The true value module is obtained by quotienting the level-2 double-zeta symbol space by the full value kernel, which is numerically much larger and at weight 12 has dimension 7 (products + `U(odd,odd)`). The formal colored double-shuffle quotient dimensions `16,22,28,34` are exact but strictly larger than the actual level-2 double-zeta spaces; the gap is the analytic (not double-shuffle/period-polynomial) relation module. A proof of the Broadhurst–Kreimer basis would settle this.

**Observed formal pattern.** In the parity-symbol space of dimension `6D−5` (`D=6,8,10,12`), the exact colored level-2 double-shuffle relation rank is `3D−3`, leaving quotient dimension `3D−2`; the image of the `W_p(2)` reduction map after imposing colored double shuffle has rank `3D−9` (`9,15,21,27`). The full formal `W` reduction rank in the un-quotiented symbol space is `9,20,28,36` (not a linear formula yet). Actual value ranks found so far are `4` at D=6 and `14` at D=8; the drop from the DS rank is `5` at D=6 and `1` at D=8, showing that the extra analytic relations are not uniformly generated by a simple shift of D. At weight 12 the actual kernel has a natural Broadhurst–Kreimer interpretation (`products + U(odd,odd)`); whether this persists at weights 16–24 is the main open structural question. The two explicit cusp relations at weight 12 (`dim S₁₂(2)=2`) and the period-polynomial space (`dim W⁺_{10,2}=4`) explain only a small part of the gap (rank 17 vs actual 24).

## 3. New exact G₂ values (D=21, s=4)

Using KMT-V Theorem 6.1 (arXiv:1302.4285; misprints corrected in KMT-V Remark 6.2), all six `W_(a,b,b,b,a,a)(4)/π⁸⁴`, `a+b=7`, are exact rationals. Selected entries (full table in output):
```
(1,6) 18583401445333556997033447140551369288003305545421959801 /
      8118288985673907410218910971285149190988696809357847229182890107249254436814958557061605518189033292800000000000000000000
(2,5) 11508117324751127154562835375639335118079909913749330359479 /
      620666864176338975957052908368844876559779596012419969341373881968255060046914084250731384652167788521108480000000000000000
(3,4) 14118521397309932310486324568131734416577263617021439738677892993 /
      94006628404950262090653764082787477662484661061064397064123487004021059649421739336763487270415819984342227340108800000000000000000000
```
Exact scaling check `W_(1,6,6,6,1,1)(4)=W_(2,12,12,12,2,2)(2)` passes. B₂ degree-12 `s=4` was re-emitted as consistency (`W_(1,5,5,1)(4)/π⁴⁸ = 3550533235619858467015207/220074548917938623812899014018704566229524531375000000000`). These are exact KMT arithmetic (prior theorem), not new identities; no independent direct double sum was attempted at weight 84.

### 3.1 Normalization, exactness, and reproducibility

The printed G₂ fractions are `W_p(s)/π^{sD}` with `D=Σp_i=3(a+b)=21`, `s=4`, so the power is `π^{84}`. The KMT-V input is Theorem 6.1 with the uniform `a_l,b_l` correction of Remark 6.2; all six zeta terms in the six-term functional relation coincide for `p=(a,b,b,b,a,a)`, so `6W=−(I₁+…+I₈)` over exact `Q` using `ζ(2k)/π^{2k}∈Q`. The arithmetic is exact rational arithmetic (no PSLQ), and the scaling test
`W_(1,6,6,6,1,1)(4)=W_(2,12,12,12,2,2)(2)` passes exactly as a consistency check of the KMT implementation. The six tuples `(a,b)=(1,6),(2,5),(3,4),(4,3),(5,2),(6,1)` are all printed in `output_round18_multiple.txt`; the report quotes three representative fractions to keep the text readable. No independent direct double sum was attempted at weight 84; the values inherit the analytic KMT theorem and the verified implementation (which also reproduces all lower-weight B₂/G₂ values in Rounds 14–17).

The relation-module computation is also reproducible from the output: for each D the script prints `M, W_formal, DS_rank, quotient, W_after_DS`; for D=8 it additionally prints the selected 15 quotient rows and the four smallest LLL residuals. The script uses modular rank at two primes for formal ranks (identical in all columns) and exact rational arithmetic for the colored double-shuffle matrix; only the parity evaluations and the LLL kernel are numerical.

## 4. Literature and honesty separation

- **Kaneko–Tasaka**, *Double zeta values, double Eisenstein series, and modular forms of level 2*, Math. Ann. 357 (2013) 1091–1118, arXiv:1112.5697: level-2 double zeta definitions, double shuffle, formal space, cusp-form relations for `ζ^{oo}(even,even)`.
- **M. Hirose**, *Colored double zeta values and modular forms of general level*, arXiv:2205.08507: colored double shuffle (1.6), period-polynomial relations for `Γ₁(N)` (Theorems 3–4); used for N=2 colored DS and `W⁺_{10,2}`.
- **T. Nakamura, K. Tasaka**, *Remarks on double zeta values of level 2* (JNT 2013; author PDF): odd-weight level-2 double zeta reduction, Euler-sum formulas.
- **D. J. Broadhurst – D. Kreimer**, arXiv:hep-th/9604128, hep-th/9611004: conjectural/computational basis of double Euler sums (`ln2, π², odd ζ`, alternating `U(odd,odd)`).
- **Round 17** script/report for the corrected parity reduction and G₂/B₂ KMT implementation.

**Separation.** Exact: partial-fraction reductions, modular ranks over Q (two primes), colored double-shuffle ranks, cusp-relation span tests, exact KMT rational arithmetic. Numerical high precision (60–80 dps): D=6 values/residuals, the 24-dimensional kernel and rank 7, the `U(odd,odd)` basis rank, D=8 actual rank 14 and one extra relation. Open/not proved: symbolic analytic proof of the 7 extra weight-12 relations and of the Broadhurst–Kreimer basis; actual ranks at D=10,12; independent numerical check of weight-84 KMT values.

## 5. Open questions

1. Prove the 7 extra weight-12 relations from explicit hypergeometric/Euler-sum identities (or modular/period theory beyond double shuffle), giving a symbolic proof of `c`.
2. Determine actual ranks at D=10,12 with ≥100–130 dps lattice reduction; test whether the D=8 extra relation generalizes.
3. Derive a closed formula/basis for the true level-2 double-zeta value kernel at even weight and compare with the formal colored double-shuffle quotient (`3D−2`).
4. Explain the D=6→D=8 jump in the drop from colored double shuffle (5 extra at D=6, 1 at D=8); check whether the D=8 extra relation has a compact Euler-sum / cusp interpretation.
5. Give a symbolic proof (or refutation) of the Broadhurst–Kreimer depth-2 basis and hence of the seven weight-12 relations outside DS+cusp.
