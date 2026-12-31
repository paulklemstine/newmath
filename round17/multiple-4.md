# Round 17 — Multiple root-system Witten zetas IV: corrected B₂ relation module, D=6 level-2 certificate, A₂ weights 12–14, higher G₂

**Date:** 2026-12-30 (round 17). **Script:** `../experiments/pythagorean_zeta_round17_multiple.py` → `../experiments/output_round17_multiple.txt` (93 s). **Read first:** `round16/multiple-3.md`, `round15/a2-cubic.md`, `round14/multiple-zeta-2.md`, `round13/multiple-zeta.md`, `round10/eisenstein-witten.md`, `round9/witten-so5.md`.

## 0. Verdict in a block

1. **Two Round-16 errors in the B₂ relation-module setup are corrected.**
   - For `W_p(2)`, the actual arguments are `2p` (all even), so the KMT (8.69) parity/symmetry signs are `(-1)^{2p_i}=+1`, not `(-1)^{p_i}`.
   - The pointwise integrand of `W(s)=Σ u^{-s₁}v^{-s₂}(u+v)^{-s₃}(u+2v)^{-s₄}` is `x^{-s₁}(1+x)^{-s₃}(x+2)^{-s₄}` after factoring `v^{-D}` (or `x^{-s₂}(1+x)^{-s₃}(1+2x)^{-s₄}` after factoring `u^{-D}`); the Round-16 polynomial `(1+2x)^{-s₄}` with `s₁` was not the integrand of this `W`. Moreover, for `W_p(2)` the pointwise relations are linear dependencies among the **even tuples** `f_{2p}`; the five unit-shift rules on tuple `p` act on `W(p)`, not on `W(2p)`.
   - Correct ranks (exact over ℚ, identical modulo two large primes) for `f_{2p}` and for the all-plus parity rows are in §1. The quotient modulo pointwise + parity-product relations is 0,2,5,10,14,19,23,28,32 at D=4..12.
2. **D=6 relation still exists, and the full kernel is larger than one relation.** At D=6 the pointwise relation is `[0,1,0,1,-2,0,-8,1,1,0]`; the corrected parity rows have rank 5, the pointwise relation adds nothing to that span modulo products, and the Round-16 vector `c=[3536,-369,-442,-369,1360,0,-600,2637,-899,0]` adds rank 1 (rank 5→6). Exact partial-fraction reduction of every `W_p(2)` to weight-12 level-2 double zetas gives a 22-term exact parity-basis certificate for `c`, verified at 70 dps with residual `5.6×10⁻⁷²`; the ten values also satisfy a 6-dimensional homogeneous relation space (Q-rank **4**), with explicit primitive basis in §1 and residuals `≤3×10⁻⁷¹`.
3. **Analytic status of the D=6 identity.** The reduction `W_p(2) →` (products, ordinary double zetas, colored double zetas) is exact and uses only partial fractions plus `L(m,p)=2^{p-1}[ζ(m,p)+ζ(m,p;1,-1)]`, `A(p)=ζ(p,1)+ζ(p+1)`, and the exact simple-pole formula `C(p)=2^{p-2}[Z_{++}+Z_{-+}-Z_{--}-Z_{+-}]`. The resulting parity identity is numerically exact to 70 digits, but is **not** in the span of the level-2 double-shuffle relations + Euler relation we generated; a short symbolic derivation of this one level-2 double-zeta relation (likely a weight-12 level-2 period-polynomial/modular relation) remains open. This is stated explicitly as the main honesty boundary.
4. **A₂/Tornheim weights 12–14 (exact double-shuffle classification).** Exact quotient functionals `L_w` from ordinary double-shuffle + Euler `ζ(n,1)`:
   - `w=12`: 30 reps (`a≤b`), 8 Eulerian / 22 non-Eulerian, quotient dim 1 (`β=ζ(10,2)≡−ζ(2,10)` modulo products), denominators `{1,2}`.
   - `w=13`: 36 reps, **all 36 Eulerian**, quotient dim 0.
   - `w=14`: 42 reps, **7 Eulerian / 35 non-Eulerian**, quotient dim 2 (`β₁=ζ(10,4)`, `β₂=ζ(12,2)`), denominators `{1,2,4}`. Eulerian reps: `(1,1,12),(1,12,1),(2,11,1),(3,10,1),(4,9,1),(5,8,1),(6,7,1)`.
   PSLQ checks: all 36 weight-13 reps verified, 11 low-coefficient weight-12 reps verified (19 high-coefficient skipped); weight-14 full PSLQ was skipped because primitive coefficients reach `~5×10⁸` (exact `L_w` residual on all double zetas `6.5×10⁻⁶⁹`).
5. **Higher G₂ exact values.** Recomputed D=15 `s=4`, D=18 `s=2`; added exact D=15 `s=2`, D=21 `s=2` and D=18 `s=4` tables for all length-class `(a,b,b,b,a,a)`. Example new values:
   `W_(1,4,4,4,1,1)(2)/π³⁰ = 19152444887/10564558460425628849656425960000000`,
   `W_(1,6,6,6,1,1)(2)/π⁴² = 8340894114484667/5512817276937902270390210848074440883628800000000`.
   Direct double-sum check of D=15 `(1,4)` at `s=2` matches to `9.3×10⁻²⁷`.
6. **Rank-3 / prehomogeneous obstruction.** Exact Weyl/diagram determinant sets for A3, B3, C3 are `{±1}`; any rational normalizer is `cW`, so `det=±c³`; integral matrices have cubic determinant up to sign, obstructing primes 2,3. Rank-2 reduced crystallographic arrangements are A1² (d=2), A2 (d=3), B2/C2 (d=4), G2 (d=6); non-crystallographic I2(m), m=5,8,10,12, have irrational cross-ratios; irreducible 3-variable crystallographic reflection arrangements are only A3,B3,C3. Non-reflection reduced PVS have nonlinear relative invariants, not root-product invariants, so no new product-root primitive seed zeta was found.

## 1. Corrected B₂ relation module and the D=6 kernel

For `p∈N⁴`, `W_p(2)=W(2p₁,2p₂,2p₃,2p₄)`. Fixing `p₂=u`-side gives
`W_p(2)=Σ_{u,v≥1} v^{-2D} F_{2p}(u/v)` with
`F_{2p}(x)=x^{-2p₁}(1+x)^{-2p₃}(x+2)^{-2p₄}`, `D=Σpᵢ`.
The exact rank table (modular rank at two primes, equal; exact for D≤6 checked also in ℚ[x]):

```
 D | #X_D | rfun(f_2p) | pointwise relations | parity rows (all +) | combined | quotient
 4 |    1 |      1     |          0          |         1          |     1    |    0
 5 |    4 |      4     |          0          |         2          |     2    |    2
 6 |   10 |      9     |          1          |         5          |     5    |    5
 7 |   20 |     15     |          5          |         8          |    10    |   10
 8 |   35 |     21     |         14          |        14          |    21    |   14
 9 |   56 |     27     |         29          |        20          |    37    |   19
10 |   84 |     33     |         51          |        30          |    61    |   23
11 |  120 |     39     |         81          |        40          |    92    |   28
12 |  165 |     45     |        120          |        55          |   133    |   32
```

The all-plus parity rows are the KMT (8.69) rows specialized to even arguments:
`W(p,s,q,r)+W(p,q,s,r)+W(r,q,s,p)+W(r,s,q,p) =` single-zeta product.

At D=6 the pointwise relation is exactly
`d₂=(0,1,0,1,-2,0,-8,1,1,0)` on the sorted composition list
`(1113),(1122),(1131),(1212),(1221),(1311),(2112),(2121),(2211),(3111)`.
The corrected parity rows have rank 5, `d₂` lies in their mod-product row space, and the Round-16 vector
`c=(3536,-369,-442,-369,1360,0,-600,2637,-899,0)`
is independent of it (rank 5→6).

The parity map used is (with `Z_{ε₁ε₂}` the signs on upper/lower summation indices):
```
E^{eo}=¼(Z_{++}+Z_{−+}−Z_{+-}−Z_{−−}),  E^{oe}=¼(Z_{++}−Z_{−+}+Z_{+-}−Z_{−−}),
E^{oo}=¼(Z_{++}−Z_{−+}−Z_{+-}+Z_{−−}),   E^{ee}=¼(Z_{++}+Z_{−+}+Z_{+-}+Z_{−−}),
(2^{12}−1)E^{ee}=E^{eo}+E^{oe}+E^{oo}.
```
**Exact reduction to level-2 double zetas.** Partial fractions in `u` give the exact expansion of each `W(a,b,c,d)` in symbols `prod(m,p)`, `dz(m,p)=ζ(m,p)`, `L(m,p)`, `A(p)`, `C(p)`. Using exact identities (verified numerically to >60 digits):
```
L(m,p) = 2^{p-1}[ζ(m,p)+ζ(m,p;1,-1)] = 2^{p-1}[Z_{++}(m,p)+Z_{+-}(m,p)],
A(p)   = Z_{++}(p,1)+ζ(p+1),
C(p)   = 2^{p-2}[Z_{++}(p,1)+Z_{-+}(p,1)-Z_{--}(p,1)-Z_{+-}(p,1)],
```
and the parity decomposition of `Z_{ε₁ε₂}` into `E^{eo},E^{oe},E^{oo},E^{ee}` with
`(2^{12}-1)E^{ee}=E^{eo}+E^{oe}+E^{oo}`, every `W_p(2)/π¹²` is a rational linear combination of 25 parity basis symbols (`E^{eo},E^{oe},E^{oo}` for a=2..11,b=12-a, plus `O=ζ^{odd}(12)`). The ten values at 70 dps are:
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
Residuals: `|c·W/π¹²| = 6.05×10⁻⁷²`; the 22-term exact parity-basis certificate for `c` has LCM denominator `2829645` (full integer coefficient list in the output) and residual `5.60×10⁻⁷²`.

The cleared-denominator integer vector (LCM 2829645) has support
```
O:-8393237504;  eo(2,10):47269441536; eo(3,9):12519991296; eo(4,8):8626333440;
eo(5,7):234564096; eo(6,6):-1211914496; eo(9,3):-6996590592; eo(11,1):-66882186919936;
oe(2,10):26693198831616; oe(3,9):10252484591616; oe(4,8):3529881845760;
oe(5,7):960774537216; oe(6,6):158878081024; oe(9,3):-6996590592; oe(11,1):-41354039296;
oo(2,10):47269441536; oo(3,9):12519991296; oo(4,8):8626333440; oo(5,7):234564096;
oo(6,6):-1211914496; oo(9,3):-6996590592; oo(11,1):-41354039296.
```
**Full D=6 kernel.** The ten values have Q-rank **4** (numerically verified to >65 digits); a primitive 6-vector relation basis is:
```
[0,1,0,1,-2,0,-8,1,1,0]              residual 4.9e-77
[3536,-369,-442,-369,1360,0,-600,2637,-899,0]  residual 6.1e-72  (= c)
[884,243,-221,243,-1546,-221,-2832,0,0,884]    residual 1.2e-72
[0,9,3,9,31,3,-112,0,0,0]             residual 5.4e-75
[0,-135,32,-135,-66,32,0,0,0,0]       residual 4.3e-73
[0,10971,0,10971,-6118,0,0,0,0,0]     residual 3.3e-71
```
Thus the actual analytic relation space at D=6 has dimension at least 6 and the ten numbers span a 4-dimensional Q-space; `c` is one of the six. The formal 25-symbol parity vectors themselves have rank 9 (one symbolic kernel = pointwise `d₂`), so the remaining five relations are level-2 double-zeta value relations. The exact formal level-2 double-shuffle + Euler space at weight 12 has rank 15 among the 31 parity variables (quotient dim 16), and `c` is not in that span; a symbolic MZV proof of the extra level-2 identity (period-polynomial/modular direction) was not completed.

## 2. Exact KMT B₂ length-class values and direct checks

Using KMT Theorem 8.1 (exact `B2_RHS_rat`), all `W_(a,b,b,a)(s)/π^{2(a+b)s}` and primitive Pythagorean seed sums `P_(a,b,b,a)(s)` were computed exactly for degrees 6,8,10,12 (`a+b=3..6`) at `s=2,4`. Scaling identity: `W_(a,b,b,a)(s)=W_(ka,kb,kb,ka)(s/k)`, explaining repeats such as `(2,4),s=2 = (1,2),s=4`. Selected new degree-12 values at `s=2`:
```
W_(1,5,5,1)(2)/π²⁴ = 4113743/32307131514201043500000
W_(2,4,4,2)(2)/π²⁴ = 4611163/81618016456928952000000
W_(3,3,3,3)(2)/π²⁴ = 830287/33082502670541868544000
W_(5,1,1,5)(2)/π²⁴ = 5250295849/1058640085457339793408000000
P_(1,5,5,1)(2) = 28038708332839182771328718338937/2381458043211659771469823279237009968195
```
Selected lower-degree B₂ values for calibration (all exact `W/π^{2(a+b)s}`):
```
D=6 s=2: (1,2) 53/6810804000; (2,1) 373/108972864000
D=8 s=2: (1,3) 47/2404737720000; (2,2) 479/55576160640000; (3,1) 15343/4001483566080000
D=10 s=2: (1,4) 271/5444726987700000; (2,3) 17279/784040686228800000;
          (3,2) 3611/368960322931200000; (4,1) 291293/66904805224857600000
```
Direct double-sum checks at M=45: `(1,5)` relative error `−1.49×10⁻¹⁹`, `(5,1)` `−4.28×10⁻²¹`. Full `s=4` degree 6–12 table and all `P` fractions are in the output; no closed product formula beyond the explicit finite KMT binomial sum was found.

## 3. A₂/Tornheim weights 12–14 (exact coefficients)

The exact quotient functionals `L_w` were computed from ordinary double shuffle + Euler `ζ(n,1)`; numerical verification on all double zetas has max residual `2.6×10⁻⁷⁰` (w12), `7.7×10⁻⁶⁹` (w13), `6.5×10⁻⁶⁹` (w14). Results:

| w | reps a≤b | Eulerian | non-Eulerian | quotient dim | beta basis | denom set |
|---:|---:|---:|---:|---:|---|---|
| 12 | 30 | 8 | 22 | 1 | ζ(10,2) | {1,2} |
| 13 | 36 | 36 | 0 | 0 | — | — |
| 14 | 42 | 7 | 35 | 2 | ζ(10,4), ζ(12,2) | {1,2,4} |

Weight-12 reproduces Round 16 (`(1,1,10),(1,10,1),(2,9,1),(3,4,5),(3,8,1),(4,4,4),(4,7,1),(5,6,1)` Eulerian; e.g. `T(4,4,4)=1216/375375·ζ(2)⁶=19π¹²/273648375`). Weight-13 is a new all-Eulerian theorem for depth-2 Tornheim values. Weight-14 exact `L` table (β₁=ζ(10,4), β₂=ζ(12,2)):
```
ζ(2,12)  -> (0,-1)     ζ(3,11)  -> (0,11/2)    ζ(4,10)  -> (-1,0)
ζ(5,9)   -> (9/2,-165/4)  ζ(6,8) -> (-6,66)     ζ(8,6)   -> (6,-66)
ζ(9,5)   -> (-9/2,165/4)  ζ(10,4) -> (1,0)      ζ(11,3)  -> (0,-11/2)
ζ(12,2)  -> (0,1) (ζ(7,7),ζ(13,1) have zero beta coefficients)
```
For every composition, `c_{abc}=Σ_{i≤a} C(a+b−i−1,a−i)L(14−i,i)+Σ_{i≤b} C(a+b−i−1,b−i)L(14−i,i)`
gives the exact beta coordinates with denominators in `{1,2,4}` (LCM 4).  Besides the
seven listed Eulerian reps, no other weight-14 `a≤b` representative has both beta
coordinates zero; examples of non-Eulerian pairs are
`T(1,2,11)->(0,1)`, `T(2,2,10)->(0,2)`, `T(3,3,8)->(0,-5)`, `T(4,4,6)->(2,-24)`.
All 42 weight-14 reps reduce to `c₁β₁+c₂β₂` with `c_i∈¼ℤ`; 7 Eulerian reps are listed in §0. Exact examples: `T(1,2,11)≡β₂`, `T(2,2,10)≡2β₂`, `T(3,3,8)≡−5β₂`, `T(4,4,6)≡2β₁−24β₂`, `T(1,1,12)=` (single-zeta product formula in output). PSLQ verified all 36 weight-13 reps and 11 weight-12 low-coefficient reps (0 fails); weight-14 PSLQ was deliberately not pushed past coefficient bound `~5×10⁸`.

## 4. Higher G₂ exact values

Recomputed D=15 `s=4` and D=18 `s=2` (all tuples `(a,b,b,b,a,a)`), and added exact D=15 `s=2`, D=21 `s=2`, D=18 `s=4` tables plus primitive `E_p` fractions. Samples:
```
D=15 s=4 (a,b)=(1,4):
  W/π⁶⁰ = 600115192125195732541613257996100549 /
          182711939416912716105549679397170545490171554997085563299440637089942400000000000000
D=18 s=2 (a,b)=(1,5):
  W/π³⁶ = 649811657135383/12408541710418528730766935076561508800000000
D=15 s=2 (a,b)=(1,4):
  W/π³⁰ = 19152444887/10564558460425628849656425960000000
  E_p = 283264072282749819/190249216779096482775173120
D=21 s=2 (a,b)=(1,6):
  W/π⁴² = 8340894114484667/5512817276937902270390210848074440883628800000000
D=18 s=4 (a,b)=(3,3):
  W/π⁷² = 822993309287767044743583252433024277389873407261832133 /
          4574694437254238655703111377953851077904525644366013268587975340011486456626367793671221097999507200000000000000000
```
Two further G₂ values at D=18, s=2 (weight 36) for reference:
```
W_(2,4,4,4,2,2)(2)/π³⁶ = 17052740822550341/3618330762758042977891638268325335966080000000
W_(4,2,2,2,4,4)(2)/π³⁶ = 5319186778297629109/139342704267456312914036966156310497909385600000000
E_(2,4,4,4,2,2)(2) = 23526515155020193775163/6322316965865266114100462048780288
E_(4,2,2,2,4,4)(2) = 95280206991259958971/3161158482932633057050231024390144
```
Direct double sum for new D=15 `(1,4),s=2` at M=35 agrees to `9.27×10⁻²⁷`. Denominators grow systematically with D and s (from KMT Bernoulli combinations); no simple closed product formula emerged beyond the exact KMT-V algorithm. Note D=15 `s=2` values coincide with the D=15 `s=2` rows already visible in Round 14's `s=2` G₂ family table; the genuinely new tables here are D=21 `s=2` and D=18 `s=4`.

## 5. Higher-rank and prehomogeneous obstruction

Exact enumeration gives determinant sets `{−1,1}` for A3's diagram/S4 normalizer and for B3/C3 signed permutations. Any rational linear map preserving the root hyperplane arrangement is `c·W`, so `det=±c³`; an integral matrix therefore has determinant a perfect cube up to sign, and prime determinants 2,3 are impossible. In dimension 2, reduced crystallographic reflection arrangements have degrees `d∈{2,3,4,6}` (A1²,A2,B2/C2,G2); non-crystallographic I2(m) have irrational cross-ratios; irreducible 3-variable finite crystallographic reflection arrangements are A3,B3,C3 only. Other reduced PVS in 2–3 variables have nonlinear relative invariants (discriminants/binary forms), not products of linear root forms, so the prime-index seed mechanism does not apply and no new non-product primitive zeta was found.

## 6. Literature, novelty, honesty

- **Inputs/prior art:** KMT III (arXiv:0907.0955), KMT IV/V (arXiv:0907.0972, 1302.4285), KMT survey (1809.01815) eq. (8.69)/Theorem 8.1; Kaneko–Tasaka, *Double zeta values, double Eisenstein series, and modular forms of level 2* (arXiv:1112.5697), definitions and double shuffle relations (4),(5) and Theorem 1; Huard–Williams–Zhang (Acta Arith. 75, 1996); Euler's `ζ(n,1)` formula; Round 16 script/report.
- **New in this round:** correction of Round-16 B₂ parity signs and even-tuple rational-function ranks (two independent mistakes, both documented); exact D=6 level-2 double-zeta certificate (22 terms, `5.6×10⁻⁷²`) and explicit 6-vector kernel/Q-rank 4; exact B₂ degree-6..12 tables at `s=2,4`; A₂ weight 13 all-Eulerian and weight 14 exact `L` table (7/35 split, denominators 4); new exact G₂ D=21 `s=2` and D=18 `s=4` tables.
- **Honesty separation.** Rank tables over ℚ/mod primes and algebraic reductions to parity basis are exact symbolic computations (modulo the two-prime rank check for `f_{2p}` at D≥7; checked identical at two primes). The D=6 numerical values/relation residuals `~10⁻⁷¹` are 70-dps numerical certificates, not a symbolic MZV proof; the exact reduction to level-2 double zetas is algebraic, but the final level-2 double-zeta identity `c` is outside the double-shuffle+Euler span we generated and remains a numerical theorem-level input. All weight-13/14 classifications are exact consequences of ordinary double shuffle + Euler relations as implemented; PSLQ checks are finite verification only, and weight-14 full PSLQ was not completed. Direct G₂/B₂ double sums verify chosen rational values to 19–27 digits.

## 7. Open questions

1. Give a short symbolic MZV proof of the weight-12 level-2 double-zeta relation corresponding to the D=6 `c` vector (identify it as a level-2 period-polynomial/modular relation; Kaneko–Tasaka/Hirose framework).
2. Prove or refute the corrected relation-module conjecture for `W_p(2)` at D=7..12, where level-2 double-zeta relations likely reduce the quotient below the values in §1.
3. Extend exact weight-14 PSLQ classification with higher precision/coefficient bounds (primitive coefficients up to `~5×10⁸`) or a certified shuffle reduction.
4. Find a closed form/pattern for the growing G₂ `D=3(a+b)` rational denominators and primitive `E_p` fractions.
5. Classify nonlinear-invariant reduced PVS (if any) that could yield non-product primitive zeta values outside the root-system product mechanism.
