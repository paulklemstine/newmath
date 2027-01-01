# Round 16 — Relation-module counterexample, A₂ weights 9–12, higher G₂ families, rank-3 obstruction

**Date:** 2026-12-30 (round 16). **Script:** `../experiments/pythagorean_zeta_round16_multiple.py` → `../experiments/output_round16_multiple.txt` (92 s). **Read first:** `round14/multiple-zeta-2.md`, `round15/a2-cubic.md`, `round13/multiple-zeta.md`, `round10/eisenstein-witten.md`, `round9/witten-so5.md`.

## 0. Verdict in a block
1. **Relation module D=4..12; conjecture refuted at D=6.** The five partial-fraction identities generate **all pointwise rational-function relations** for every D=4..12 (`rank5 = #X_D − rank_pointwise` exactly). Adding the single KMT parity relation (eq. (8.69), modulo single-zeta products) gives exact ranks `0,2,4,15,25,48,69,109,146` at D=4..12. But at **D=6** the ten weight-12 values `W_p(2)` satisfy a homogeneous relation not in this span:
   ```
   [3536,-369,-442,-369,1360,0,-600,2637,-899,0] · (W_p(2)/π¹²) = 0
   ```
   (`4.1×10⁻²⁹` at M≤149, 60 dps; `4.3×10⁻⁴⁶` at M≤584, 80 dps; exact row-span check rank 4→5). The ten values lie in the 9-dimensional space `⟨single-zeta products, ζ(2,10)⟩`; the depth-2 quotient at weight 12 has dimension 1, so the kernel modulo single-zeta products is much larger than the generated rank 4. The stated conjecture (five identities + parity) is **false**; the extra relation is a depth-2 MZV double-shuffle relation, invisible to pointwise partial fractions.
2. **A₂/Tornheim weights 9–12 (complete PSLQ classification).** Using the exact Huard–Williams–Zhang reduction to double zetas and a ζ(2)-scaled product basis (110 dps, accepted residual `<10⁻⁹⁵`, coefficient bound `10⁸`):
   - `w=9`: 16/16 representatives (a≤b) **Eulerian**; `w=11`: 25/25 **Eulerian**;
   - `w=10`: 20 reps, **5 Eulerian / 15 non-Eulerian**, depth-2 quotient dim **1** (`β=ζ(3,7)`); quotient coefficients are rationals with denominator 7;
   - `w=12`: 30 reps, **8 Eulerian / 22 non-Eulerian**, depth-2 quotient dim **1** (`β=ζ(2,10)`); quotient coefficients are integers or half-integers.
   The quotient functional `L_w(ζ(a,w−a))` is tabulated exactly and `c_{abc}` is given by the binomial HWZ sum; selected new collapses are `T(2,3,4)=−6ζ(2)ζ(7)+10ζ(9)`, `T(3,3,3)=−12ζ(2)ζ(7)+20ζ(9)`, `T(3,4,5)=608/375375·ζ(2)⁶`, `T(4,4,4)=1216/375375·ζ(2)⁶=19π¹²/273648375`, `T(5,6,1)=32/1225·ζ(2)⁶`.
3. **G₂ length classes.** `p=(a,b,b,b,a,a)` forces `D=3(a+b)`, so **degree 10 does not exist**; D=12 is the next after D=9. D=12 `W` and `E_p` at s=2,4 (round 14) were rechecked. New exact **D=15 at s=4** and **D=18 at s=2** are in the output, e.g.
   ```
   W_(1,4,4,4,1,1)(4)/π⁶⁰ = 600115192125195732541613257996100549 / 182711939416912716105549679397170545490171554997085563299440637089942400000000000000,
   W_(1,5,5,5,1,1)(2)/π³⁶ = 649811657135383 / 12408541710418528730766935076561508800000000.
   ```
   (The tuple for (a,b)=(1,5) is `(1,5,5,5,1,1)`; full D=15/18 tables and `E_p` fractions are in the output file.)
4. **Rank-3 / 2-variable obstruction.** A3 (d=6), B3/C3 (d=9) have Weyl/diagram determinants only ±1; any rational automorphism of the root hyperplane arrangement is `c·W` with `det=±c³`. An integral matrix with prime determinant 2 or 3 would require `c³=2,3` in Q, impossible. Hence no B₂/G₂-style prime-index σ seed theorem in rank 3. In two variables, reduced crystallographic PVS degrees remain `{2,3,4,6}`; no new rational-scale local-factor object with `d∉{2,3,4,6}` exists. B3/C3 d=9 rational Witten values exist by KMT/Witten (not a prime-index seed object).
5. **Formalization-ready statements** and a Lean shopping list are in §4. Everything from PSLQ is finite high-precision evidence; exact symbolic rank/pointwise statements and determinant checks are exact.

## 1. Fixed-weight B₂ relation module D=4..12 and D=6 counterexample
For `X_D` the positive 4-compositions of D and `W(s)=W_{B₂}(s)`, the five termwise partial-fraction rules are as in round 13/14 (R14,R13,R23,R34,R24). The KMT survey Remark 8.1, eq. (8.69), gives the parity functional relation (quoted as in round 14)
```
W(p,s,q,r)+(−1)^p W(p,q,s,r)+(−1)^{p+q}W(r,q,s,p)+(−1)^{p+q+r}W(r,s,q,p)
  = products of single zetas.
```
It is added as a row modulo single-zeta products for every positive tuple. Exact symbolic ranks (SymPy, rational arithmetic):
```
 D | #X_D | rank5 | rank5+parity | quotient | pointwise rational rank | #pointwise relations
 4 |    1 |     0 |            0 |        1 |                       1 |                   0
 5 |    4 |     0 |            2 |        2 |                       4 |                   0
 6 |   10 |     3 |            4 |        6 |                       7 |                   3
 7 |   20 |    10 |           15 |        5 |                      10 |                  10
 8 |   35 |    22 |           25 |       10 |                      13 |                  22
 9 |   56 |    40 |           48 |        8 |                      16 |                  40
10 |   84 |    65 |           69 |       15 |                      19 |                  65
11 |  120 |    98 |          109 |       11 |                      22 |                  98
12 |  165 |   140 |          146 |       19 |                      25 |                 140
```
The last two columns are equal at every D=4..12: the five rules are complete for pointwise rational-function identities, but that is strictly weaker than analytic completeness modulo boundary products.

The five rules (same notation as rounds 13/14; each preserves D):
```
R14: 2W(s1,s2,s3,s4) − W(s1,s2+1,s3,s4−1) + W(s1−1,s2+1,s3,s4) = 0
R13:  W(s1,s2,s3,s4) − W(s1,s2+1,s3−1,s4) + W(s1−1,s2+1,s3,s4) = 0
R23:  W(s1,s2,s3,s4) − W(s1+1,s2,s3−1,s4) + W(s1+1,s2−1,s3,s4) = 0
R34:  W(s1,s2,s3,s4) − W(s1,s2+1,s3,s4−1) + W(s1,s2+1,s3−1,s4) = 0
R24:  W(s1,s2,s3,s4) − W(s1,s2,s3+1,s4−1) + W(s1,s2−1,s3+1,s4) = 0.
```
Pointwise completeness is checked by clearing denominators with `L=x^D(1+x)^D(1+2x)^D`: the `W(s1,s2,s3,s4)` summand is `x^{−s1}(1+x)^{−s3}(1+2x)^{−s4}`, so the rank of the polynomial span is the rank of these rational functions. The rank is `3D−11` for D≥6 (1,4,7,10,13,16,19,22,25 at D=4..12), and `rank5=#X_D−rank_pointwise` in every displayed row. This verifies the round-13 expectation for pointwise identities through D=12, but not the analytic conjecture.

**Counterexample at D=6.** Let `c = (3536,−369,−442,−369,1360,0,−600,2637,−899,0)` on the sorted compositions
`(1113),(1122),(1131),(1212),(1221),(1311),(2112),(2121),(2211),(3111)`. Direct extrapolated double sums give
`|Σ c_p W_p(2)/π¹²| = 4.1×10⁻²⁹` (M≤149, 60 dps) and `4.3×10⁻⁴⁶` (M≤584, 80 dps) for the same c. Symbolically `rank(M5+parity)=4` while adjoining c gives rank 5, so c is not generated by the five rules plus (8.69). Structurally, all `W_p(2)` at D=6 reduce to weight-12 depth-2 MZVs; the single-zeta product span at weight 12 has dimension 8, while the depth-2 space is 9-dimensional with one non-Eulerian direction `β=ζ(2,10)` (all double zetas express in `⟨products,β⟩` to residual `~10⁻¹²⁰`; table in §2). Thus the ten values have a kernel of dimension at least 9 modulo products, whereas generated rank is only 4. The relation is a double-shuffle/stuffle identity among depth-2 MZVs, not a pointwise rational identity. (If additional KMT Weyl relations beyond (8.69) are added, they may reduce the gap; the round-14 conjecture with “five + parity/congruence” is refuted as stated.)

## 2. A₂/Tornheim weights 9–12 and G₂ exact families
We use `T(a,b,c)=ζ₂(a,b,c;A₂)`, the exact HWZ reduction
```
T(a,b,c)=Σ_{i=1}^a C(a+b−i−1,a−i)ζ(N−i,i)+Σ_{i=1}^b C(a+b−i−1,b−i)ζ(N−i,i),
```
and the single-zeta product basis `ζ(2)^K·∏ζ(odd)` (scaling avoids the huge Bernoulli denominators of π-power bases). Representatives are taken with a≤b. PSLQ parameters: 110 dps, tol `10⁻⁸⁵`, accepted residual `<10⁻⁹⁵`, coefficient bound ≤`10⁸`, graded `10⁵,10⁶,10⁷,2·10⁷,10⁸`. No fails remain after increasing the bound to `10⁸`.

| weight w | reps a≤b | Eulerian | non-Eulerian | depth-2 quotient basis β | quotient dim |
|---:|---:|---:|---:|---|---:|
| 9 | 16 | 16 | 0 | — | 0 |
| 10 | 20 | 5 | 15 | ζ(3,7) | 1 |
| 11 | 25 | 25 | 0 | — | 0 |
| 12 | 30 | 8 | 22 | ζ(2,10) | 1 |

**Weight 9 (all Eulerian).** Selected exact formulas (`z_k=ζ(k)`):
`T(2,3,4)=−6 z2 z7+10 z9`, `T(3,3,3)=−12 z2 z7+20 z9`,
`T(2,2,5)=8/5 z2²z5+10 z2 z7−21 z9`, `T(1,4,4)=2/5 z2²z5+19 z2 z7−65/2 z9`.
**Weight 10 (5 Eulerian).** The Eulerian representatives are `(1,1,8),(1,8,1),(2,7,1),(3,6,1),(4,5,1)`:
`T(1,1,8)=16/55 z2⁵−2 z3 z7−z5²`, `T(1,8,1)=8/35 z2⁵−z3 z7−1/2 z5²`, `T(4,5,1)=1/2 z5²`.
All quotient classes are multiples of `β=ζ(3,7)` with coefficients `c∈(1/7)Z`:
```
(1,2,7):2/7  (1,3,6):-5/7 (1,4,5):2/7  (1,5,4):2/7  (1,6,3):-5/7
(1,7,2):2/7  (2,2,6):4/7  (2,3,5):-1/7 (2,4,4):1/7  (2,5,3):3/7
(2,6,2):-2/7 (3,3,4):-2/7 (3,4,3):-1/7 (3,5,2):2/7  (4,4,2):-2/7
```
(the remaining reps have c=0).
**Weight 11 (all Eulerian).** Examples: `T(3,4,4)=2/5 z2²z7+10 z2 z9−35/2 z11`, `T(1,5,5)=−22/5 z2²z7−71 z2 z9+129 z11`.
**Weight 12 (8 Eulerian).** Eulerian reps are
`(1,1,10),(1,10,1),(2,9,1),(3,4,5),(3,8,1),(4,4,4),(4,7,1),(5,6,1)`:
`T(1,1,10)=199008/875875 z2⁶−2 z3 z9−2 z5 z7`, `T(1,10,1)=11056/67375 z2⁶−z3 z9−z5 z7`,
`T(3,4,5)=608/375375 z2⁶`, `T(4,4,4)=1216/375375 z2⁶=19π¹²/273648375`, `T(5,6,1)=32/1225 z2⁶`.
All quotient classes are multiples of `β=ζ(2,10)` with `c∈¼Z` (here 0 or half-integers):
```
(1,2,9):-1 (1,3,8):7/2 (1,4,7):-9/2 (1,5,6):5/2 (1,6,5):5/2 (1,7,4):-9/2
(1,8,3):7/2 (1,9,2):-1 (2,2,8):-2 (2,3,7):3/2 (2,4,6):-3 (2,5,5):-1/2
(2,6,4):2 (2,7,3):-5/2 (2,8,2):1 (3,3,6):3 (3,5,4):-1/2 (3,6,3):3/2
(3,7,2):-1 (4,5,3):-1/2 (4,6,2):1 (5,5,2):-1
```
**Quotient functional L and closed formula.** Expressing individual double zetas in `⟨products,β⟩` gives:
```
w=10, β=ζ(3,7):  L(8,2)=2/7, L(7,3)=-1, L(6,4)=1, L(5,5)=0, L(4,6)=-1, L(3,7)=1, L(2,8)=-2/7
w=12, β=ζ(2,10): L(10,2)=-1, L(9,3)=9/2, L(8,4)=-8, L(7,5)=7, L(6,6)=0,
                  L(5,7)=-7, L(4,8)=8, L(3,9)=-9/2, L(2,10)=1.
```
Then for every composition, `T(a,b,c) ≡ c_{abc}β (mod single-zeta products)` with
```
c_{abc}=Σ_{i≤a} C(a+b−i−1,a−i)L(w−i,i)+Σ_{i≤b} C(a+b−i−1,b−i)L(w−i,i), w=a+b+c.
```
This is a compact exact family description; L is antisymmetric under `(a,b)↔(b,a)` in the tables. Weight 9/11 have `L=0` for all depth-2 MZVs.

**Mechanism and interpretation.** At even weights 8,10,12 the depth-2 quotient is governed by the first non-product double zetas: weight 8 has one direction `ζ(3,5)`, weight 10 has one direction represented by `ζ(3,7)`, weight 11 has none, and weight 12 has one direction represented by `ζ(2,10)` (all other weight-12 double zetas are rational combinations of products and this one, as the L-table displays). The extra weight-12 MZV directions of the full motivic space (dimension 12 versus product span 8) lie at depth ≥3 and are not reached by Tornheim/HWZ; the weight-10 space similarly has one depth-2 direction while the full quotient is larger. Therefore “all T(a,b,c) are Eulerian” at weights 9 and 11 is a depth-2 theorem, verified here over complete composition lists, not a statement about all MZVs of those weights. The Eulerian cases at weights 10 and 12 are exactly those with `c_{abc}=0`; the families `(1,1,w−2)`, `(a,b,1)` and the diagonal `(4,4,4)` are visible in the tables and arise from Euler’s `ζ(n,1)` formula and the diagonal Espinosa–Moll/Bernoulli formula, while `(3,4,5)` is an additional cancellation in the HWZ quotient.

**G₂ length-class values.** `p=(a,b,b,b,a,a), D=3(a+b)`. Thus D=10 is empty; D=12 (a+b=4) has three tuples `(1,3),(3,1),(2,2)`. Round-14 D=12 values were recomputed:
```
s=2: W_(1,3,3,3,1,1)/π²⁴=91027/1449347623006311428400000,
     W_(3,1,1,1,3,3)/π²⁴=391420483/770242750118097151820324400000,
     W_(2,2,2,2,2,2)/π²⁴=8165653/1445838676129559305994400000;
s=4: W_(1,3,3,3,1,1)/π⁴⁸=9816471868263043845967361/2495074951498628697125351784727773298807141258207176000000000000,
     W_(3,1,1,1,3,3)/π⁴⁸=5867771425663752774438479908991/22731705227003589007620581990797777662882232766714317895096376000000000000,
     W_(2,2,2,2,2,2)/π⁴⁸=47346365461279256768015189/1485697621623958244738368714652675148113575302412190275200000000000.
```
New exact **D=15, s=4** (`a+b=5`): e.g. `(1,4)` numerator/denominator above; `(4,1),(2,3),(3,2)` and all primitive `E_p` are recorded in the output. New exact **D=18, s=2** (`a+b=6`): all five `(1,5),(5,1),(2,4),(4,2),(3,3)` `W/π³⁶` and `E_p` are in the output; examples:
`W_(1,5,5,5,1,1)(2)/π³⁶=649811657135383/12408541710418528730766935076561508800000000`,
`E_(1,5,5,5,1,1)(2)=261419750706736860917537/6322316965865266114100462048780288`,
`E_(3,3,3,3,3,3)(2)=1398513499367265425/4175902883662659256341124206592`.
All exact KMT-V arithmetic; the KMT relation itself is prior art.

## 3. Rank-3 root systems and two-variable prehomogeneous spaces
For rank 3 the positive-root counts are `d=|Φ⁺|=6` (A3) and `9` (B3,C3). A3 shares d=6 with G2; B3/C3 have new d=9. However the prime-index seed theorem requires a rational linear map `M` of determinant `q` (2 or 3) taking the positive cone to a q-scaled subcone and permuting root factors. For A3, B3, C3, the automorphism group of the root hyperplane arrangement modulo scalars is the finite Weyl/diagram group (S4, signed S3×diagram); every lift is `c·W` with `W` integral det ±1, hence `det M=±c³`. Exact enumeration of the Weyl determinant sets gives `{±1}` in both cases. If M is integral and `det M=±q` is a prime, then `c³=±q` has no rational solution (indeed an integral matrix has det a perfect cube up to sign). So **q=2,3 are obstructed in rank 3**. The rank-2 exceptions occur precisely because PGL₂ has nonsquare determinant classes for the 4-line harmonic B2 configuration and the 6-line G2 configuration.

For 2-variable reduced crystallographic prehomogeneous/reflection spaces the possible degrees are exactly `d=2` (A1×A1), `d=3` (A2), `d=4` (B2/C2), `d=6` (G2). Non-crystallographic I2(m) (m=5,8,10,12) have irrational root-line cross-ratios (no rational/integer cone), and higher binary-form PVS relative invariants are not products of linear root forms. Hence there is **no new rational-scale primitive seed quotient with d∉{2,3,4,6}**; B3/C3 d=9 rational Witten values at even integers are general KMT/Witten consequences, not a new prime local factor.

## 4. Formalization-ready statements and Lean requirements
### 4.1 Statements and proof sketches

**Statement A (exact rank theorem, fully combinatorial).** For `D≥4`, let `X_D={p∈N⁴: Σp_i=D}` and let `M_5(D)`, `M_par(D)` be the rational matrices of the five rules and the KMT (8.69) rows. Then
```
rank M_5(D) = |X_D| − dim_Q span{x^{−s1}(1+x)^{−s3}(1+2x)^{−s4}: s∈X_D}
```
for D=4..12 (in fact the equality observed for every D in the table; at D=6..12 the right side is `C(D−1,3)−(3D−11)`). *Proof sketch:* the five termwise partial fractions clear denominators and span the kernel of the evaluation map into `Q(x)`; compare exact ranks. No analysis/MZV input is needed for this statement.

**Statement B (D=6 counterexample).** Let `c=(3536,−369,−442,−369,1360,0,−600,2637,−899,0)` on sorted compositions of 6. Then `c∉rowspan(M_5(6)+M_par(6))` (exact rank computation: 4 versus 5) and `Σ c_p W_p(2)=0` (equivalently `Σ c_p W_p(2)/π¹²=0`). *Proof sketch for the equality:* reduce every `W_p(2)` to weight-12 depth-2 MZVs by partial fractions/HWZ; use the weight-12 double-zeta relation `ζ(a,b) ≡ L_12(ζ(a,b))ζ(2,10)` modulo single-zeta products (the L-table is a finite double-shuffle certificate); the resulting linear combination of products cancels and the `ζ(2,10)` coefficient cancels by the binomial HWZ sum. Numerically certified to 46 digits here.

**Statement C (A₂ weight 10/12 quotient formula).** Define `L_10,L_12` by the finite table in §2 and `c_{abc}` by the displayed binomial sum. For every positive `a,b,c` with `a+b+c∈{10,12}`, `T(a,b,c) − c_{abc}β_w` lies in the Q-span of products of single zeta values of weight `w`, with `β_10=ζ(3,7)`, `β_12=ζ(2,10)`; for `w=9,11` the same statement holds with `c=0`. The proof is finite exact HWZ reduction plus exact stuffle/Euler reduction of the depth-2 MZVs; PSLQ produced the rational tables to 100+ digits and all residuals are in the output.

**Statement D (rank-3 determinant obstruction).** Let `Φ` be A3, B3, or C3 and `M∈GL₃(Q)` a linear map preserving the root hyperplane arrangement (up to permutation). Then `M=cW` with `W` in the finite Weyl/diagram group, hence `det M=±c³∈Q^×`. If `M∈M₃(Z)`, then `det M` is an integer cube up to sign; in particular `|det M|∉{2,3}`. *Proof sketch:* the arrangement has ≥3 independent hyperplanes, so the normalizer of its line/hyperplane configuration is the finite Weyl group (A3: S4; B3/C3: signed permutations of order 48); enumerate its determinant `±1` matrices and factor out the scalar. The rank-2 B2 harmonic and G2 dihedral line configurations are exceptional because a finite subgroup of PGL2(Q) can have nontrivial determinant square classes.

### 4.2 Lean formalization shopping list
1. **Finite linear algebra / rational functions:** `ℚ(x)` or polynomial matrices over `ℚ`, definitions of `X_D`, the five rule matrices, parity matrix, and `Matrix.rank`; prove Statement A by `native_decide`/kernel reduction or rational Gaussian elimination for D≤12.
2. **B₂ Witten sums:** define `W_p(s)` as a formal double sum over `(u,v)∈N²` or as a symbol with the five termwise identities proven after clearing denominators; if using analytic sums, import convergence for `Re s` large and equality of the partial fractions.
3. **KMT parity relation:** either state as an axiom matching KMT survey Remark 8.1 eq. (8.69) with the exact single-zeta RHS, or verify the finite rational specialization at `s=2` directly; keep it explicitly labelled as an external analytic theorem.
4. **Multiple zeta layer needed for Statement B/C:** conventions `ζ(s1,s2)`, convergence, stuffle product, Euler `ζ(n,1)`, duality or double shuffle, and the HWZ binomial reduction of `T(a,b,c)`. This is the main nontrivial library gap; without it one can formalize only the numerical certificates and the rank/obstruction statements.
5. **Arithmetic certificate:** exact Bernoulli number identities for `ζ(2k)=rational·π^{2k}`, rational arithmetic for the displayed fractions, and a recomputation of the D=15/18 KMT finite sums (or import the KMT-V formula as a black box).
6. **Statement D:** finite enumeration of signed permutation matrices in dimension 3 and their determinants; prove any rational normalizer is scalar times one of them.
The PSLQ classifications are finite numerical evidence and should not be presented as Lean theorems until the exact stuffle certificates (especially L_10, L_12) are formalized.

## 5. Literature, novelty, honesty
- KMT IV/V (arXiv:0907.0972, 1302.4285), KMT survey (2010) Thm 8.1/Remark 8.1 eq. (8.69): prior art for the functional/parity relations and length-class rationality; KMT V Thm 6.1 with Remark 6.2 corrections used for G₂ exact values.
- Huard–Williams–Zhang (Acta Arith. 75, 1996), Espinosa–Moll (JNT 116, 2006; Ramanujan J. 22, 2010), Romik (arXiv:1503.03776): prior art for Tornheim/double-zeta reductions and even formulas.
- New in this round: exact rank table through D=12, explicit D=6 counterexample to the generated-module conjecture, complete weight 9–12 Eulerian/non-Eulerian classification and quotient functional tables, new exact G₂ D=15 (s=4) and D=18 (s=2) fractions, and the rank-3 determinant-cube obstruction write-up.
- **Honesty limits.** Rank/pointwise identities and Weyl determinant checks are exact symbolic computations. All Eulerian/quotient/P SLQ classifications and the D=6 counterexample relation are high-precision numerical certificates at the stated precision/bounds; they are not written as exact MZV proofs here. In particular the D=6 relation is exact evidence (residual 4×10⁻⁴⁶) but its formal double-shuffle derivation remains a clean next task, ideally yielding a short exact rational identity in weight-12 depth-2 MZVs.
## 6. Open questions
1. Produce an exact symbolic double-shuffle/stuffle proof of the D=6 relation and compute the full analytic relation space at D=6..12 (including all KMT Weyl relations beyond 8.69).
2. Determine whether the weight-10/12 quotient functional `L` has a closed Bernoulli/harmonic formula and prove the weight 9/11 all-Eulerian statements via an exact PSLQ certificate.
3. Extend the rank/congruence splitting to B3/C3 via twisted (level-2/3) sums, despite the absence of a rational prime-determinant self-map.
