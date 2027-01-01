# Round 15 — The A₂ cubic seed theorem, multiple A₂ values, unified d=2,3,4,6 tower, and negative-integer quotient

**Date:** 2026-12-30 (round 15). **Script:** `../experiments/pythagorean_zeta_round15_a2.py` →
`../experiments/output_round15_a2.txt` (30–67 s). **Read first:** `round14/multiple-zeta-2.md`,
`round13/multiple-zeta.md`, `round11/scaled-zeros-theorem.md`, `round11/g2-theory.md`,
`round10/eisenstein-witten.md`, `results/area-witten-and-general-proof.md`.
## 0. Verdict in one block
1. **A₂ general seed theorem (elementary).** For `p=(p1,p2,p3)`, `D=p1+p2+p3`,
   `H_p(j,k)=j^{p1}k^{p2}(j+k)^{p3}`, `W_p(s)=T(p1s,p2s,p3s)`, the gcd-primitive cubic seed sum is
   ```
   P_p(s)=Σ_{gcd(j,k)=1} H_p(j,k)^{-s}=W_p(s)/ζ(Ds),     Z_prim(s)=ξ_{A₂}(s)/ζ(3s).
   ```
   Verified coefficientwise for all `n≤60000` (0 mismatches) and numerically for general `p`'s.
   There is **no** prime-index self-similarity σ for A₂: all three roots have equal length, and a
   rational linear map preserving `{j=0,k=0,j+k=0}` is scalar×Weyl, so `|det|=scalar²`.
2. **Parity/congruence splits.** Exact level-2 twisted formulas
   `A^{oo}=(W-W10-W01+W11)/4`, etc., and primitive sectors
   `P^{oo,prim}=A^{oo}/[(1-2^{-Ds})ζ(Ds)]` are given and checked at `p=111,s=2`
   (`Poo≈0.2675128931`, `Peo=Poe≈0.0329102201`, sum `=1/3`). The mod-3 restriction has local
   factor `(1-3^{-Ds})^{-1}` but no closed σ-map; its ratio to full A₂ primitive is nonconstant
   (`0.97253` at `s=2`, `0.99534` at `s=3`), confirming the round-11 remark.
3. **Multiple A₂ values.** Diagonal `ξ_{A₂}(2n)/π^{6n}` and primitive quotients `Z_prim(2n)` are
   computed exactly for `n≤5`; new fractions include `Z_prim(4)=133/2073`,
   `Z_prim(6)=2062/131601`, `Z_prim(8)=4617899/1181820455`, `Z_prim(10)=5048515654/5169504765603`.
   The symmetric even family `T(a,b,c)+T(b,c,a)+T(c,a,b)∈ℚ·π^{a+b+c}` is tabulated
   (`T(2,2,4)+2T(2,4,2)=π⁸/14175`). All weight-8 double zetas lie in the 4-dimensional space
   `⟨π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(3,5)⟩`; exact basis expressions are given (coefficient of `π²ζ(3)²`
   vanishes). All double-zeta weights `≤7` are Eulerian; weight 8 has 4 Eulerian and 8 non-Eulerian
   representatives. `T(3,3,3)=20ζ(9)-2π²ζ(7)` (Romik). Rational primitive seeds at `s=1` include
   `P_(111)=2, P_(112)=1/2, P_(121)=P_(211)=5/4, P_(123)=1/6, P_(222)=1/3, P_(341)=7/12`.
4. **Unified table.** The uniform identity is `W_p=ζ(Ds)P_p`. B₂/G₂ have prime-index maps
   `(q=2,3)` giving 2×2 seed formulas with local factor `(1-q^{-Ds})^{-1}` and diagonal quotient
   factor `1/(1+q^{-Ds/2})`; A₂ is simply-laced and has none. B₂ area and G₂ area×side are the
   extra quotients `1/(1+2^{-2s})` and `1/(1+3^{-3s})`.
5. **Negative integers of `Z_prim`.** `ξ_{A₂}(-n)=0` for all `n≥1` (exact check to `n=30`;
   Romik/Au), `ξ_{A₂}(0)=1/3`, `Z_prim(0)=-2/3` and **`Z_prim'(0)=0`** exactly. Conjecturally
   `Z_prim` has simple zeros at every negative integer, with exact leading coefficients from
   Onodera/Au at `s=-4,-3,...` (e.g. at `s=-2`: `(2ζ(3)ζ(5))/(45ζ(7))`); unlike B₂/G₂ it has no
   negative-odd poles (those quotients have poles at `-odd`).
## 1. A₂ seed theorem, parity and congruence
Let `T(a,b,c)=Σ_{m,n≥1}m^{-a}n^{-b}(m+n)^{-c}` be Tornheim's double zeta, so
`W_p(s)=ζ₂(p1s,p2s,p3s;A₂)=T(p1s,p2s,p3s)`. Since `H_p` is homogeneous of degree `D=Σp_i`,
```
W_p(s)=Σ_{g≥1}g^{-Ds} Σ_{gcd(j,k)=1}H_p(j,k)^{-s}=ζ(Ds)P_p(s),
P_p(s)=W_p(s)/ζ(Ds).
```
For `p=(1,1,1)`, `D=3`, `W=ξ_{A₂}`, `Z_prim=ξ_{A₂}/ζ(3s)`, `Z_prim(2)=1/3`. Direct all-`s`
check: enumerating `a_n=#{(j,k):jk(j+k)=n}` for `n≤60000` (1488 nonzero coefficients) and
Möbius inverting over cubes gives 1019 nonzero primitive `b_n`, with **0 mismatches** in
`a_n=Σ_{g³|n}b_{n/g³}`. Box sums at `s=2,M=400` give `0.339114337` (tail `1.7e-8`) and
`0.333333319`; at `s=4,M=160` the direct sum matches `19π¹²/273648375` to `1.1e-16`. General
`p=(2,1,1),(1,2,1),(1,1,2)` at `s=2` match exact `T(p1s,p2s,p3s)/ζ(6s)` to `2×10⁻⁷`/`5×10⁻¹¹`
(box tails).
**Parity.** For fixed `p,s`, let `W^{στ}=Σ_{j,k≥1}(-1)^{σj+τk}H_p^{-s}` (`W=W^{00}`). The four
all-pairs parity classes are
```
A^{oo}=(W-W^{10}-W^{01}+W^{11})/4,    A^{eo}=(W+W^{10}-W^{01}-W^{11})/4,
A^{oe}=(W-W^{10}+W^{01}-W^{11})/4,    A^{ee}=(W+W^{10}+W^{01}+W^{11})/4=2^{-Ds}W.
```
Primitive sectors only allow odd common divisors, so
`P^{oo,prim}=A^{oo}/[(1-2^{-Ds})ζ(Ds)]`, and similarly `P^{eo,prim},P^{oe,prim}`. For `p=111,s=2`
(partial-fraction twisted sums, `M=12000`): `W=0.3391143540`, `W10=W01=-0.2626013430`,
`W11=0.2072829791`; `Aoo=0.2679000048`, `Aeo=0.0329578437`, `Aee=2^{-6}W` to `7.5e-12`;
primitive `Poo=0.2675128931`, `Peo=Poe=0.0329102201`, sum `=1/3` to `4e-14`. These are level-2
alternating Mordell–Tornheim values, not reducible to ordinary `W_p` by a σ-involution. This is
the sharp contrast with B₂/G₂, where `(u,v)→(2v,u)` or `(d,n)→(3n,d)` gives a 2×2 system.
**Congruence mod 3.** Writing `3∤j` via exclusion of `j=3m`,
```
A_p^{(3∤j),all}=W_p-3^{-p1s}Σ_{m,k≥1}m^{-p1s}k^{-p2s}(3m+k)^{-p3s},
P_p^{(3∤j),prim}=A_p^{(3∤j),all}/[(1-3^{-Ds})ζ(Ds)].
```
Its ratio to full `ξ/Z(3s)` is `0.97253` (`s=2`) and `0.99534` (`s=3`), not constant. The
obstruction is algebraic: a rational matrix mapping the three root lines to themselves up to
permutation is `scalar·Weyl`; its determinant is `±scalar²`, hence cannot be `2` or `3`.
## 2. Multiple A₂ values, rational families and Eulerian collapses
Tornheim recurrence `T(a,b,c)=T(a-1,b,c+1)+T(a,b-1,c+1)` and Huard–Williams–Zhang reduction
```
T(a,b,c)=Σ_{i=1}^a C(a+b-i-1,a-i)ζ(N-i,i)+Σ_{i=1}^b C(a+b-i-1,b-i)ζ(N-i,i),  N=a+b+c,
```
(with `T(i,0,N-i)=ζ(N-i,i)`) were verified numerically to 60 digits. Samples:
`T(2,2,3)=6ζ(2)ζ(5)-10ζ(7)`; `T(2,1,1)=5ζ(4)/4`; `T(1,1,2)=ζ(4)/2`; `T(1,1,1)=2ζ(3)`.
**Diagonal even values.** Espinosa–Moll Cor. 2.3 (`Mordell/Subbarao–Sitaramachandrarao`):
```
xi_A2(2n)= (1/3)(-1)^n(2π)^{6n} Σ_{k=0}^n C(4n-2k-1,2n-1) B_{2k}B_{6n-2k}/((2k)!(6n-2k)!).
```
| n | xi_A2(2n)/π^{6n} | Z_prim(2n)=xi_A2(2n)/ζ(6n) |
|---:|---|---|
|1| 1/2835 | 1/3 |
|2| 19/273648375 | 133/2073 |
|3| 2062/116937886440375 | 2062/131601 |
|4| 32293/7060124893837640625 | 4617899/1181820455 |
|5| 221912776/186622378175903824419890625 | 5048515654/5169504765603 |

The `xi` column is known (Romik 2017 gives `ω(1)..ω(8)`); the primitive quotient fractions for
`n=2..5` had no prior search hit.
**Symmetric even family** (Espinosa–Moll Cor. 2.2; equivalent to KMT A₂ relation (3.21)):
for even `a,b,c`, with Bernoulli polynomials `B_n(q)`,
```
T(a,b,c)+T(b,c,a)+T(c,a,b)
 = (-1)^{N/2}(2π)^N/[2(a-1)!(b-1)!(c-1)!] · (-1)/(abc) ∫_0^1 B_a(q)B_b(q)B_c(q)dq.
```
Values: `(2,2,2)↦π⁶/945` (cyclic `=3T`), `(2,2,4)↦π⁸/14175`, `(2,2,6)↦π¹⁰/155925`,
`(2,4,6)↦43π¹²/116093250`, `(2,4,4)↦2π¹²/467775`. In particular
`T(2,2,4)+2T(2,4,2)=π⁸/14175`, but neither individual term is a rational `π⁸` multiple.
**Weight-8 exact basis.** All weight-8 `T(a,b,c)` lie in
`⟨π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(3,5)⟩`; remarkably the `π²ζ(3)²` coefficient is always 0.
```
T(1,1,6)= π⁸/3780-2ζ3ζ5;  T(1,6,1)= π⁸/4200-ζ3ζ5;  T(3,4,1)= π⁸/16200;  T(2,5,1)=-π⁸/16200+ζ3ζ5;
T(2,2,4)= π⁸/10500-(4/5)ζ3ζ5+(4/5)ζ(3,5);   T(2,4,2)=-π⁸/81000+(2/5)ζ3ζ5-(2/5)ζ(3,5);
T(1,2,5)= π⁸/21000-(2/5)ζ3ζ5+(2/5)ζ(3,5);   T(2,3,3)= π⁸/27000-(1/5)ζ3ζ5+(1/5)ζ(3,5);
T(1,3,4)=-11π⁸/189000+(3/5)ζ3ζ5-(3/5)ζ(3,5); T(3,3,2)= π⁸/13500-(2/5)ζ3ζ5+(2/5)ζ(3,5);
T(1,4,3)=-π⁸/20250+(3/5)ζ3ζ5-(3/5)ζ(3,5);   T(1,5,2)=-π⁸/20250+(3/5)ζ3ζ5+(2/5)ζ(3,5).
```
Eulerian weight-8 representatives (no `ζ(3,5)`): `(1,1,6),(1,6,1),(2,5,1),(3,4,1)`.
All weights `≤7` and weight 9 are Eulerian for double zetas (weight 8 introduces the single
`ζ(3,5)` direction; weight 10 fails the single-zeta product basis). PSLQ tests used 60-digit
values, maximum coefficient `10⁸`, tolerance `10⁻³⁵`; weight-10 non-membership is finite-test
evidence in the stated product basis.
**Odd/other exact collapses.** `T(3,3,3)=20ζ(9)-2π²ζ(7)` verified to `4e-60` (Romik's `ω(3)`).
Rational primitive seed sums `P_p(s)=W_p(s)/ζ(Ds)` found at `s=1`:
```
D=3: P_(111)=2;  D=4: P_(112)=1/2, P_(121)=P_(211)=5/4;
D=6: P_(123)=P_(213)=1/6, P_(222)=1/3;  D=8: P_(341)=P_(431)=7/12.
```
At `s=2`, among `D=3` only `p=(111)` gives a rational quotient `1/3`; weight-8 non-diagonal
primitive quotients are non-Eulerian (contain `ζ(3,5)`).
## 3. Unified degree-3,4,6 table (with d=2 baseline)
Uniform theorem: for homogeneous `H_p` of degree `D` on a cone chamber,
`W_p(s)=ζ(Ds)P_p(s)`, so for diagonal `p=(1^N)`, `Z_prim=Z_all/ζ(ds)`. Extra local factors arise
exactly from a prime-index linear self-similarity mapping the cone to a prime-scaled subcone and
permuting root factors. General exponent formulas (round 13):
```
B₂: P_p=[W_p-2^{-(p1+p4)s}W_{σ_B p}]/[(1-2^{-Ds})ζ(Ds)], σ_B(p)=(p2,p1,p4,p3);
G₂: E_p=[W_p-3^{-(p1+p5+p6)s}W_{σ_G p}]/[(1-3^{-Ds})ζ(Ds)], σ_G(p)=(p2,p1,p5,p6,p3,p4).
A₂: P_p=W_p/ζ(Ds) (no σ self-map).
```
For `p` all ones, B₂ `(e,D)=(2,4)`, G₂ `(e,D)=(3,6)` give diagonal local factor
`(1-q^{-es})/(1-q^{-Ds})=1/(1+q^{-Ds/2})`: `1/(1+2^{-2s})`, `1/(1+3^{-3s})`.

| type | d | root product | seed condition | primitive / special quotient | parity/congruence split |
|---|---:|---|---|---|---|
| A₁×A₁ / hypotenuse | 2 | `jk` or `m²+n²` | `gcd=1` (+ parity for primitive triple) | `Z_all/ζ(2s)` | no prime self-map |
| **A₂** | 3 | `jk(j+k)` | `gcd(j,k)=1` | `ξ_{A₂}/ζ(3s)` | no σ; level-2 twisted parity only |
| **B₂** | 4 | `uv(u+v)(u+2v)` | `u` odd, `gcd(u,v)=1` | `ξ_{B₂}/ζ(4s)`; `Z_Δ=ξ_{B₂}/[(1+2^{-2s})ζ(4s)]` | `σ_B`, `q=2` |
| **G₂** | 6 | `dn(d+n)(d+2n)(d+3n)(2d+3n)` | `3∤d`, `gcd(d,n)=1` | `A_{G₂}/ζ(6s)`; `S_R=A_{G₂}/[(1+3^{-3s})ζ(6s)]` | `σ_G`, `q=3` |
**Uniform:** Möbius `ζ(Ds)` factor; local prime `(q,e(p))` bookkeeping; diagonal quotient
`1/(1+q^{-Ds/2})`; positivity and absolute convergence in `Re s` large.
**Special:** B₂/G₂ have non-simply-laced root-length classes producing `q=2,3` 2×2 σ-systems;
A₂ is simply-laced with all roots equal length, hence no `q>1` local factor beyond `ζ(3s)`;
parity sectors need alternating twisted sums/level-2 values. Direct checks confirm B₂/G₂ seed
formulas at `s=2` (`4e-13`, `5e-20`) and local-factor identities exactly.
## 4. Negative integers, A₂ quotient, and comparison with B₂/G₂
Using Au's Theorem 4.1 evaluator (`f_A(x)=1+x`, `d=1`) we get exactly
```
ξ_{A₂}(0)=1/3,    ξ_{A₂}(-n)=0  for n=1,...,30 (and all n≥1 by Romik/Au).
```
Consequently `Z_prim(s)=ξ_{A₂}(s)/ζ(3s)` satisfies `Z_prim(0)=(1/3)/(-1/2)=-2/3`. Since
`ξ'_{A₂}(0)=log(2π)` and `3ζ'(0)/ζ(0)=3log(2π)`,
`d/ds log Z_prim|_0 = 3log(2π)-3log(2π)=0`, so **`Z_prim'(0)=0` exactly**. This is special:
round 13/14 gave `Z_Δ(0)=-3/8`, `Z_Δ'(0)=-(log2)/8`, `S_R(0)=-5/12`,
`S_R'(0)=½log2-(1/8)log3`.
**Orders at negative integers.** Au (arXiv:2412.11879v5 Thm 1.2, Conj 1.3) gives for A₂
`ord_{-2m}ξ_A2≥rank=2` and `ord_{-(2m+1)}ξ_A2≥1` (δ=1); exact equality is Conj 1.3. At `s=-2m`,
`ζ(3s)` has a simple trivial zero at `-6m`, so `ord Z_prim≥1` (simple under exact order 2), with
leading coefficient `ξ''(-2m)/(6ζ'(-6m))`. At `s=-(2m+1)`, `ζ(-3(2m+1))≠0`, so `Z_prim` has the
same zero order as `ξ` (conjecturally 1), with leading coefficient `ξ'(-a)/ζ(-3a)`. Thus
`Z_prim` vanishes at **every** negative integer (conjecturally simply); in contrast `Z_Δ` and
`S_R` have zeros at negative even integers but simple **poles** at negative odd integers.

Exact leading coefficients from Onodera's formulas (even via Au eq. (1.4), odd via Onodera):
```
s=-1: ξ'(-1)=(3ζ5+π²ζ3)/(12π⁴);          lead Z = 10(3ζ5+π²ζ3)/π⁴;
s=-2: ξ''(-2)=-(3/2)ζ3ζ5/π⁶;              lead Z = 2ζ3ζ5/(45ζ7);
s=-3: ξ'(-3)=-(4π⁶ζ5+21π⁴ζ7+2835ζ11)/(112π¹⁰);
      lead Z = 33(21π⁴ζ7+2835ζ11+4π⁶ζ5)/(28π¹⁰);
s=-4: ξ''(-4)=(135/8)(28ζ5ζ9+45ζ7²)/π¹²; lead Z = (2ζ5ζ9/1485+ζ7²/462)/ζ13.
```
Other quotient poles not cancelled: `s=ρ/3` from nontrivial zeros `ρ` of `ζ` (Re`=1/6` under
RH); `s=-2m/3` with `3∤m` from trivial zeros of `ζ`; negative half-integer poles of `ξ_A2`
(`-1/2,-3/2,...`); positive Witten poles `2/3,1/2` (Au's pole list). At negative even integers
where `3|-2m/3` the trivial-zero pole cancels against the zero of `ξ`, yielding the zero above.

| object | negative even `-2m` | negative odd `-(2m+1)` |
|---|---|---|
| `ξ_{A₂}` | zero order ≥2 (exact 2 conj.) | zero order ≥1 (exact 1 conj.) |
| `ξ_{B₂}`, `ξ_{G₂}` | zero order ≥2 (exact 2 conj.) | nonzero (verified; exact vanishing open) |
| `Z_prim(A₂)` | zero order ≥1 (simple conj.) | zero order ≥1 (simple conj.) |
| `Z_Δ(B₂)`, `S_R(G₂)` | zero order ≥1 (simple conj.) | simple pole with explicit residue (round 14) |
## 5. Literature check and novelty
- **D. Romik**, arXiv:1503.03776, *Acta Arith.* (2017): defines `ω(s)=ξ_{A₂}(s)`, proves
  `ω(0)=1/3`, `ω(-n)=0` for all `n≥1`, and records `ω(1)...ω(8)` including
  `ω(2)=π⁶/2835`, `ω(3)=20ζ9-2π²ζ7`, `ω(4)=19π¹²/273648375`; also the Bernoulli integral
  `ω(2n)=(-1)^{n+1}(2π)^{6n}/(6((2n)!)³)∫B_{2n}³`. Prior art for diagonal values and negative
  zeros; our primitive quotients and quotient negative behavior are not in it.
- **O. Espinosa, V. H. Moll**, *JNT* 116 (2006) 200–229 and *Ramanujan J.* 22 (2010) 55–99:
  Tornheim double-sum evaluation, even-weight symmetric Bernoulli triple integral (Cor. 2.2),
  diagonal formula (Cor. 2.3), and weight-8 sums in terms of `X`/log-gamma/Clausen integrals.
  Our `ζ(3,5)`-basis weight-8 display is equivalent packaging; the even-weight non-Eulerian
  nature of individual weight-8 values is consistent with their integral formulas.
- **J. G. Huard, K. S. Williams, Zhang Nan-Yue**, *Acta Arith.* 75 (1996): Tornheim recurrence
  and reduction to `T(m,0,n)=ζ(n,m)`; prior art for our exact reduction.
- **KMT** (Komori–Matsumoto–Tsumura), arXiv:0907.0955 and survey *Functional relations for
  zeta-functions of root systems* (2010), Theorem 3.1 relation (3.21): A₂ functional/even
  value-relation; length-class even rationality. Our general `P_p`/σ packaging extends the
  round-13 B₂/G₂ theorem; A₂ has no extra σ local factor.
- **K. C. Au**, arXiv:2412.11879v5 (Thm 1.2, Conj 1.3), arXiv:2412.17196v4 (Thm 4.1, Tables,
  Example 5.4) and Onodera's formulas (quoted in Au eq. (1.4), Remark 5.10): negative-integer
  vanishing/orders and explicit leading coefficients; prior art for `ξ(-n)=0` and order-2
  negative-even vanishing (conditional exactness). Our `Z_prim` zeros/poles and leading
  coefficients are corollaries.
- **Novelty search:** no web hit for `133/2073`, `2062/131601`, `4617899/1181820455`,
  `5048515654/5169504765603`; none for the primitive cubic quotient `ξ_A₂/ζ(3s)` at negative
  integers or `Z_prim'(0)=0`. Rational primitive seeds at `s=1` (`5/4,1/2,1/6,1/3,7/12`) have no
  hit in the primitive-seed interpretation (their parent Tornheim values are classical).
**Honest limits.** PSLQ/Eulerian statements are finite tests against single-zeta products at
60-digit precision; weight-10 non-membership is not a proof of motivic irreducibility. Simplicity
of `Z_prim` zeros at negative even/odd integers is conditional on Au's Conjecture 1.3 (equality
of orders); exact leading coefficients at negative odd integers rely on Onodera's formula as
quoted by Au/Wikipedia. `Z_prim'(0)=0` relies on `ξ_{A₂}'(0)=log(2π)` (Au–Onodera).
