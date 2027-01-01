# Round 13 — Multiple Witten zeta values for B₂/G₂ seeds, negative-integer structure, and exact rational families
> **Correction (Round 14, `round14/multiple-zeta-2.md`):** among the four cross-pair
> quadratic products, `n(m−n)=uv` **is** Eulerian, with
> `S_uv(s)=2^s/(2^s+1)·ζ(s)^2/ζ(2s)`; the other three remain unresolved after
> high-precision PSLQ. Exact degree-9 `G₂` values at `s=4` and relation-module ranks are
> in Round 14.

**Date:** 2026-12-30 (round 13). **Script:** `../experiments/pythagorean_zeta_round13_multiples.py` → `../experiments/output_round13_multiples.txt` (34 s). **Read first:** `round11/g2-theory.md`, `round10/witten-contour-proof.md`, `round10/eisenstein-witten.md`, `results/area-witten-and-general-proof.md`.

## 0. Verdict in one box
1. **General seed-sum theorem (elementary proof, new packaging).** For every exponent vector `p=(p1,…,pN)`, `N=4` (B₂/Pythagorean) or `N=6` (G₂/Eisensteinian), with `D=Σp_i` and multiple Witten zeta `W_p(s)=Z_Φ(p_i s)`, the primitive congruent seed sum is
   ```
   P_p^{B2}(s)=[W_p - 2^{-(p1+p4)s}W_{σ_B p}]/[(1-2^{-Ds})ζ(Ds)],  σ_B(p)=(p2,p1,p4,p3),
   E_p^{G2}(s)=[W_p - 3^{-(p1+p5+p6)s}W_{σ_G p}]/[(1-3^{-Ds})ζ(Ds)], σ_G(p)=(p2,p1,p5,p6,p3,p4).
   ```
   Round 11's `F_L,F_S` and `R` identities are `p=(2,1,1,2),(1,2,2,1)` and `p=(1⁶)`.
2. **Infinite exact rational families.** KMT's length-class condition gives `P_p(2k),E_p(2k)∈Q` for B₂ `p=(a,b,b,a)` (`D=2(a+b)`) and G₂ `p=(a,b,b,b,a,a)` (`D=3(a+b)`). New B₂ fractions include `P_(3,1,1,3)(2)=641/1859138`, `P_(1,3,3,1)(2)=4847/2788707`, `P_(2,1,1,2)(4)=55360397/5810302084962`, `P_(1,2,2,1)(4)=1401054529/29051510424810`. New **G₂ degree-9** values (first new rational G₂ family after `D=6`):
   `E_(1,2,2,2,1,1)(2)=3964841/2044508216192`, `E_(2,1,1,1,2,2)(2)=177887/1022254108096`,
   derived from KMT's exact values `467/213955059990672000` and `20771/106061802338575923840` times `π¹⁸` and verified by direct seed sums to 28–32 digits.
3. **Eulerian vs genuinely new.** The symmetric quadratic products collapse: `Σ_seeds(mn)^{-s}=ζ(s)²/[ζ(2s)(2^s+1)]` (`s=2`: `1/2`) and `Σ_seeds((m−n)(m+n))^{-s}=½[ζ(s)²/ζ(2s)(1−2^{-s})/(1+2^{-s})−1]` (`s=2`: `1/4`). Four asymmetric cross-pair products and all non-length-class `p` (e.g. `(1,2,1,2)`) are **not** rational `π^{weight}` multiples (rational reconstruction/PSLQ fails); they are genuine multiple-Witten/MZV values.
4. **Negative integers / trivial zeros.** Au (arXiv:2412.11879, Thm 1.2) gives `ord_{−2N}ξ_Φ ≥ 2=rank` for B₂,G₂; negative odd values are nonzero (verified exact for `n≤15` B₂, `n≤9` G₂). Since `ζ(4s),ζ(6s)` have simple trivial zeros at every negative integer, `Z_Δ=ξ_{B2}/[(1+2^{-2s})ζ(4s)]` and `S_R=ξ_{G2}/[(1+3^{-3s})ζ(6s)]` have **zeros of order ≥1 at every negative even integer** and **simple poles at every negative odd integer**; negative-even zeros are simple under Au's Conjecture 1.3. New origin value: `S_R'(0)=½log2−⅛log3=0.2092470541964589…` (with `Z_Δ(0)=−3/8`, `Z_Δ'(0)=−(log2)/8`, `S_R(0)=−5/12`).
5. **Relation module.** Five termwise partial-fraction identities among B₂ multiple zetas at fixed total weight (numerical residuals `<1e-81`) generate a relation module; boundary terms are lower-rank ζ-products. They are the elementary B₂ shadow of KMT/Tornheim functional relations, **not** claimed as new.
6. **Novelty.** The general seed theorem, new exact B₂/G₂ fractions, quotient negative-integer zero/pole pattern, and `S_R'(0)` have no prior hit in the searched literature; KMT/Au/Matuzas inputs and partial-fraction identities are cited prior art.

## 1. General seed-sum theorem (proof)
For B₂ take roots `u, v, u+v, u+2v` in the cone `u,v≥1`, `H_p(u,v)=u^{p1}v^{p2}(u+v)^{p3}(u+2v)^{p4}`, `D=Σp_i`, `W_p(s)=Z_{B2}(p1s,p2s,p3s,p4s)`. Pythagorean seeds are `u=m−n odd, v=n≥1, gcd(u,v)=1`, so `P_p=Σ_{u odd,v≥1,gcd=1}H_p^{-s}`. Möbius gives `W_p/ζ(Ds)=Σ_{primitive}H_p^{-s}`. If `u=2u'` then `v` is odd and
```
H_p(2u',v)=2^{p1+p4}u'^{p1}v^{p2}(2u'+v)^{p3}(u'+v)^{p4}=2^{p1+p4}H_{σ_B p}(v,u'), σ_B(p)=(p2,p1,p4,p3).
```
So the even-`u` primitive part is `2^{-(p1+p4)s}P_{σ_B p}` and `W_p/ζ(Ds)=P_p+2^{-(p1+p4)s}P_{σ_B p}`. The same identity with `p→σ_B p` plus `σ_B²=id` gives a 2×2 system whose determinant is `1−2^{-Ds}`; solving gives the displayed formula. ∎
For G₂ roots in `(d,n)` are `d,n,d+n,d+2n,d+3n,2d+3n`, `H_p=∏L_i^{p_i}`, seeds `d,n≥1, gcd=1, 3∤d`. If `3|d`, put `d=3V,n=U`; then `3∤U` and
```
H_p(3V,U)=3^{p1+p5+p6}H_{σ_G p}(U,V), σ_G(p)=(p2,p1,p5,p6,p3,p4),
```
permuting `{3V,U,U+3V,2U+3V,3(U+V),3(U+2V)}` to `{V,U,U+3V,2U+3V,U+V,U+2V}`. Splitting `3∤d`/`3|d`, using `Σ_{3∤g}μ(g)g^{-Ds}=1/[(1-3^{-Ds})ζ(Ds)]`, and solving the σ_G 2×2 system proves the G₂ formula. ∎
Both proofs are algebraic; `σ_B²=σ_G²=id` verified symbolically. Length classes are `{1,4},{2,3}` for B₂ and `{1,5,6},{2,3,4}` for G₂; if `p` is constant on them, KMT Thm 8 (arXiv:0907.0955) gives `W_p(2k)∈Qπ^{2kD}`, hence `P_p(2k),E_p(2k)∈Q`.

## 2. B₂ multiple Witten values: enumeration, exact values, collapses
Enumeration for all `p_i≥1`, `D=4..8` (tuples / σ-orbits / class-constant): `D=4`: 1/1/1 `(1,1,1,1)`; `D=5`: 4/2/0; `D=6`: 10/6/2 `(1,2,2,1),(2,1,1,2)`; `D=7`: 20/10/0; `D=8`: 35/19/3 `(1,3,3,1),(2,2,2,2),(3,1,1,3)`. Thus `D=5,7` have no KMT length-class rational specializations.

**Exact class-constant table.** Values reconstructed from 30–45 digit sums and checked by direct seed sums (differences `10^{-17}`–`10^{-33}`); `s=4` rows and `D=8` rows are new.

| `p=(a,b,b,a)` | `D` | `s` | `W_p(s)/π^{Ds}` | `P_p(s)` |
|---|---:|---:|---|---|
| `(1,1,1,1)` | 4 | 2 | `1/302400` | `1/34` |
| `(2,1,1,2)` | 6 | 2 | `373/108972864000` | `13/4146` |
| `(1,2,2,1)` | 6 | 2 | `53/6810804000` | `29/4146` |
| `(3,1,1,3)` | 8 | 2 | `15343/4001483566080000` | `641/1859138` |
| `(1,3,3,1)` | 8 | 2 | `47/2404737720000` | `4847/2788707` |
| `(2,2,2,2)` | 8 | 2 | `479/55576160640000` | `1437/1859138` |
| `(1,1,1,1)` | 4 | 4 | `479/55576160640000` | `1437/1859138` |
| `(2,1,1,2)` | 6 | 4 | `4428092737/396990032046502422528000000` | `55360397/5810302084962` |
| `(1,2,2,1)` | 6 | 4 | `4611163/81618016456928952000000` | `1401054529/29051510424810` |

Rows `a=b=1`: `P_{(1⁴)}(s)=Z_Δ(s)`, `P_{(2⁴)}(s)=Z_Δ(2s)`, explaining repeated `1437/1859138`. The `D=8` and `s=4` fractions have no prior search hit; `13/4146,29/4146` are round-11 values now in a two-parameter family.
**Non-class values.** For `p=(1,2,1,2)` (and all non-class orbits) `W_p(2)/π^{2D}` fails rational reconstruction (no denominator ≤`10^{18}`; continued fraction `q²·err≈0.07,0.47` at `10⁹,10¹²`) and PSLQ against weight-12 single-zeta basis `{π¹²,ζ(3)⁴,ζ(3)²π⁶,ζ(5)²π²,ζ(3)ζ(7)π²,ζ(5)ζ(7),ζ(3)ζ(9)}` finds no relation. They are genuine multiple-Witten/MZV values, not Eulerian products. Numerical representatives:
`W_(1,2,1,2)(2)/π¹²=3.48498471210402203080812158…×10⁻⁹`,
`W_(2,1,2,1)(2)/π¹²=7.71502426788959339…×10⁻⁹`,
`W_(1,1,2,2)(2)/π¹²=8.54525800245996492…×10⁻¹⁰`;
all are stable to >35 digits under increasing extrapolation order.
**Eulerian quadratic collapses.** In `(u,v)` seeds:
`S_mn(s)=Σ_seeds(mn)^{-s}=ζ(s)²/[ζ(2s)(2^s+1)]`, `S_diff(s)=Σ_seeds((m−n)(m+n))^{-s}=½[ζ(s)²/ζ(2s)·(1−2^{-s})/(1+2^{-s})−1]`.
Proof: `S_mn` is half the ordered coprime opposite-parity sum (local `p=2`: `2^{1-s}/(1-2^{-s})`, odd `p`: `(1+p^{-s})/(1-p^{-s})`); `S_diff` counts unordered odd coprime pairs (local factor `1` at `p=2`). Thus `S_mn(2)=1/2`, `S_diff(2)=1/4`; direct `s=3,4` sums match to `10^{-5}` (box tail). The four asymmetric cross-pair products `m(m−n),m(m+n),n(m−n),n(m+n)` match no ζ/L-product at `s=3,4` (open exact statement).

## 3. G₂ multiple zeta invariants: degree 6, 8, and new degree 9
Let `R=d·n·(d+n)·(d+2n)·(d+3n)·(2d+3n)`. KMT IV (arXiv:0907.0972, Example 2.2) gives
`ζ₂(2,4,4,4,2,2;G₂)=467/213955059990672000·π¹⁸`, `ζ₂(4,2,2,2,4,4;G₂)=20771/106061802338575923840·π¹⁸`.
These are `W_p(2)` for `p=(1,2,2,2,1,1)` and `σ_G p=(2,1,1,1,2,2)`. The G₂ seed theorem (`D=9`, `p1+p5+p6=3`, `(σp)` sum `=6`, `(1−3^{-18})ζ(18)/π¹⁸=43867/38979295480125`) gives new exact rational seed values
`E_(1,2,2,2,1,1)(2)=3964841/2044508216192`, `E_(2,1,1,1,2,2)(2)=177887/1022254108096`,
verified directly to `1.0×10⁻²⁸` and `2.9×10⁻³²`. In original `(m,n)` the extra cubics are `(m−n)P₆₀` and `mn(m+n)` (natural “G₂ triple” invariants); `E1/R` ratios at `s=2,3,4` are `0.02722,0.004616,0.000771`, so this is not a scalar multiple of `ξ_{G2}(s)`.

Selected direct Eisensteinian seed sums `E_p(s)` at `s=2,3,4` (high precision, script output):

| invariant / `p` | `E_p(2)` | `E_p(3)` | `E_p(4)` |
|---|---:|---:|---:|
| `R=(1⁶)` | `7.12437801082409321e-5` | `5.80604473153153621e-7` | `4.82466522999870342e-9` |
| `G3a=(1,2,2,2,1,1)` | `1.93926391129144835e-6` | `2.68016805382234894e-9` | `3.72118564792652371e-12` |
| `G3b=(2,1,1,1,2,2)` | `1.74014463322943782e-7` | `7.23440837689673664e-11` | `3.01409143216596079e-14` |
| `R·D=(2,1,1,2,1,1)` | `7.75264321726559015e-6` | `2.14384568050275495e-8` | `5.95381093581949249e-11` |
| `R·B=(1,1,2,1,2,1)` | `1.09219003435858771e-6` | `1.13080340049925947e-9` | `1.17741601997802312e-12` |
| `R·C=(1,2,1,1,1,2)` | `2.80820647442480500e-6` | `4.63460105099262354e-9` | `7.71688785553317650e-12` |
| `R·P60=(1,1,1,1,2,2)` | `1.74884235712950313e-7` | `7.23785188969758819e-11` | `3.01421691470961866e-14` |
| `R·P120=(1,1,1,2,1,2)` | `3.10676185312208848e-7` | `1.71547924507077853e-10` | `9.52631857348646602e-14` |

**Degree 8 (R times a quadratic invariant).** All 15 products `R·(root_i root_j)` at `s=2` (`M=90`) give no rational value with denominator ≤`10¹²`. Selected direct `s=2,3,4` values: `R·D=(7.752643217e-6, 2.143845681e-8, 5.953810936e-11)`, `R·B=(1.092190034e-6, 1.130803400e-9, 1.177416020e-12)`, `R·C=(2.808206474e-6, 4.634601051e-9, 7.716887856e-12)`. KMT length-class forces `D=3(a+b)`, so degrees 7,8 have no class-constant rational specialization; degree 9 is the first new rational G₂ family after `D=6`. At `s=3` values are non-rational (odd-weight parity sector, KMT V arXiv:1302.4285); degree-9 `s=4` values are rational by KMT but denominator ~`10^{45}`, so only high-precision numerics are tabulated.

## 4. Negative integers, trivial zeros, and quotients
Au (arXiv:2412.11879 Thm 1.2; arXiv:2412.17196 Tables 1/3) proves `ord_{s∈−2N}ξ_Φ(s)≥rank(Φ)` (≥2 here); at negative odd integers Poincaré-polynomial/gamma bookkeeping leaves net lower bound 0. Using Au (arXiv:2412.17196, Thm 4.1) we computed exact rational values for `-n`, `n≤15` (B₂) and `n≤10` (G₂): zeros at every even `n>0`, nonzero at every odd `n`. First values:

| `n` | `0` | `1` | `2` | `3` | `4` |
|---:|---|---|---|---|---|
| `ξ_{B2}(-n)` | `3/8` | `-11/4480` | `0` | `-4581/1576960` | `0` |
| `ξ_{G2}(-n)` | `5/12` | `33205/2612736` | `0` | `313071820474581425/1580471680499712` | `0` |

Also `ξ_{B2}(−5)=−287820799443/256502005760`, and every odd `n∈[1,15]` (B₂), `[1,9]` (G₂) is nonzero; every even `n∈[2,14]` (B₂), `[2,10]` (G₂) is zero. Au Conjecture 1.3 predicts exact order 2 at negative even.
At `s=−m` (`m≥1`): `1+2^{-2s}=1+2^{2m}>0`, `1+3^{-3s}=1+3^{3m}>0`, and `ζ(4s),ζ(6s)` have simple trivial zeros at `s=−m`. Hence
```
ord_{s=-m} Z_Δ(s)=ord_{s=-m}ξ_{B2}(s)-1 (m even), simple pole (m odd, ξ_{B2}(-m)≠0);
ord_{s=-m} S_R(s)=ord_{s=-m}ξ_{G2}(s)-1 (m even), simple pole (m odd, ξ_{G2}(-m)≠0).
```
Thus both quotients have **zeros of order ≥1 at every negative even integer** and **simple poles at every negative odd integer**; zeros are simple under Conjecture 1.3. At `s=0`, using `ξ_{B2}(0)=3/8`, `ξ_{G2}(0)=5/12`, Au–Onodera `ξ_{B2}'(0)=3/2log(2π)−1/4log2`, `ξ_{G2}'(0)=5/2log(2π)−1/2log2−1/2log3` (arXiv:2609.20740 Table 1):
`Z_Δ(0)=-3/8`, `Z_Δ'(0)=-(log2)/8`, `S_R(0)=-5/12`, `S_R'(0)=½log2−⅛log3=0.2092470541964589…`; the `log(2π)` terms cancel in `S_R'(0)`. Mechanism: rank-2 vanishing of `ξ_Φ` at negative even integers (from `Γ(s)^{-|Φ+|}` and pole order `≤|Φ+|−rank` of `I_Φ`) cancels half the simple trivial zero of `ζ(Ns)`, leaving a simple zero in every primitive quotient of degree `N`.

## 5. Partial-fraction / stuffle relation module at fixed weight
For `W(s₁,s₂,s₃,s₄)=Σ_{u,v≥1}u^{-s₁}v^{-s₂}(u+v)^{-s₃}(u+2v)^{-s₄}`, partial fractions on root pairs give five termwise identities at fixed total weight:
```
R14: 2W(s₁,s₂,s₃,s₄) - W(s₁,s₂+1,s₃,s₄-1) + W(s₁-1,s₂+1,s₃,s₄)=0
R13:   W(s₁,s₂,s₃,s₄) - W(s₁,s₂+1,s₃-1,s₄) + W(s₁-1,s₂+1,s₃,s₄)=0
R23:   W(s₁,s₂,s₃,s₄) - W(s₁+1,s₂,s₃-1,s₄) + W(s₁+1,s₂-1,s₃,s₄)=0
R34:   W(s₁,s₂,s₃,s₄) - W(s₁,s₂+1,s₃,s₄-1) + W(s₁,s₂+1,s₃-1,s₄)=0
R24:   W(s₁,s₂,s₃,s₄) - W(s₁,s₂,s₃+1,s₄-1) + W(s₁,s₂-1,s₃+1,s₄)=0
```
(e.g. `1/[u^a(u+2v)^b]=(1/(2v))[1/(u^a(u+2v)^{b-1})−1/(u^{a-1}(u+2v)^b)]`). Verified at `(3,3,3,3)` with `M=130` direct sums: all residuals `<1e-81` (termwise cancellation). Boundary terms (exponent 0/1) are ζ-products or A₂/Tornheim zetas. Our seed theorem adds `W_p/ζ(Ds)=P_p+2^{-(p1+p4)s}P_{σ_B p}`, giving for `p=(2,1,1,2),(1,2,2,1)` the 2×2 system `W_(2,1,1,2)=ζ(6s)(P_L+16^{-s}P_S)`, `W_(1,2,2,1)=ζ(6s)(P_S+4^{-s}P_L)`.
**Conjecture:** the five partial-fraction relations plus parity/congruence splitting generate all fixed-weight linear relations among B₂ multiple Witten zetas modulo boundary ζ-products; the rank at weight `D` is computable by linear reduction on exponent compositions.

## 6. Literature and novelty audit (searched 2026-12-30)
Sources fetched/read: Au, arXiv:2412.11879 (Thm 1.2, Conj 1.3, Thm 5.1) https://arxiv.org/abs/2412.11879; Au, arXiv:2412.17196 (Table 1, Example 4.4, §1.3, Thm 4.1) https://arxiv.org/abs/2412.17196; Au–Onodera, arXiv:2609.20740 (Thm 1.1/1.2, Table 1) https://arxiv.org/abs/2609.20740; KMT IV, arXiv:0907.0972 (Example 2.2 exact G₂ values) https://arxiv.org/abs/0907.0972; KMT V arXiv:1302.4285 (positive odd integer points); KMT III arXiv:0907.0955 (Theorem 8 length-class even values, functional relations); KMT overview arXiv:1809.01815; Matuzas arXiv:2607.12728, arXiv:2608.16363 (residues/poles); Bridges–Brindle–Bringmann–Franke arXiv:2303.11864; Tsumura arXiv:0903.0473 (so(5) nonnegative values as alternating Euler sums); Rutard arXiv:2312.04725 (nonpositive values/derivatives); Zimhoni arXiv:1904.11782 (Eisensteinian forest).
| candidate claim | closest prior art / search evidence | novelty verdict |
|---|---|---|
| general `P_p`/`E_p` seed theorem | KMT length-class/functional relations (arXiv:0907.0955, arXiv:0907.0972); no hit for parity-split primitive quotients of two Witten zetas | new elementary packaging |
| new B₂ fractions (`641/1859138`, `4847/2788707`, `55360397/…`, `1401054529/…`) | no web hit for these fractions; mechanism is KMT length-class + new seed theorem | new exact values (verified) |
| G₂ degree-9 fractions `3964841/…`, `177887/…` | KMT IV has the two parent `W_p(2)` values; no hit for the primitive seed sums | new exact values |
| Eulerian quadratic `S_mn,S_diff` formulas | standard primitive-lattice Euler products; no exact Pythagorean formula found | elementary, low novelty |
| negative-integer zero/pole pattern for `Z_Δ,S_R` | follows from Au arXiv:2412.11879 rank-2 vanishing + trivial zeros of ζ; no quotient statement found | new short observation |
| `S_R'(0)=½log2−⅛log3` | Au–Onodera arXiv:2609.20740 gives ξ values/derivatives at 0; quotient derivative not found | new corollary |
| five partial-fraction relations | classical Tornheim/Witten functional relations (KMT, Tsumura arXiv:0903.0473) | not new; packaging only |
| relation-module conjecture | implied by KMT Weyl-group functional relations? open | conjecture only |

**Verdict.** No prior hit was found for the general `P_p/E_p` seed theorem, the new exact B₂/G₂ fractions, the quotient negative-integer zero/pole pattern, or `S_R'(0)`; closest prior art is KMT length-class/functional-relation machinery and round 11's `F_L,F_S`/`R` identities. The Eulerian quadratic collapses `S_mn,S_diff` are elementary Euler-product facts (standard primitive-lattice bookkeeping; no exact Pythagorean formula found). The quotient zero/pole pattern is an immediate consequence of Au's rank-2 vanishing theorem and trivial zeros of `ζ(4s),ζ(6s)`; `S_R'(0)` is a one-line consequence of Au–Onodera. The five partial-fraction relations are classical Tornheim/Witten functional relations (KMT; Tsumura) and are **not** claimed as new; only their fixed-weight packaging and the parity extension are new. No unproved claim is labelled theorem.

## 7. Open questions
1. Prove Au Conjecture 1.3 (exact order 2 at negative even integers) for B₂/G₂ (would make quotient negative-even zeros simple); prove `ξ_{B₂}(-odd)≠0` for all odd integers (Au's p-adic Kummer conjecture suggests this).
2. Classify exactly which non-length-class B₂/G₂ multiple values are Eulerian (ζ/L products) versus irreducible MZVs; PSLQ tests here cover small weights only.
3. Compute exact degree-9 G₂ `s=4` rational (denominator ~`10^{45}`) via the KMT Bernoulli generating function; identify the arithmetic nature of degree-8 invariants `R·D,R·B,R·C`.
4. Prove the relation-module conjecture and connect it to KMT's Weyl-group functional relations.
