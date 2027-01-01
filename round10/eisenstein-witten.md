# Round 10 — Eisensteinian invariants and rank-2 Witten zetas: area is not B₂, but area × side is G₂

**Date:** 2026-12-29 (round 10). **Script:** `../experiments/pythagorean_zeta_round10_eisenstein.py`.
**Output:** `../experiments/output_round10_eisenstein.txt`. **Read first:** `results/eisenstein-and-class-number-bridges.md`, `results/area-witten-and-general-proof.md`, `results/all-sides-and-class-number-three.md`, `round9/witten-so5.md`, `round8/connections.md`.

## 0. Summary / verdict

Seeds `(m,n)`: `m>n>0`, `gcd(m,n)=1`, `m≢n (mod 3)`. The 60° triangle has sides
`A=m²+mn+n²` (opposite 60°), `B=m²+2mn=m(m+2n)`, `C=n²+2mn=n(2m+n)`; the 120° twin has sides `A,C,D` with `D=m²−n²=(m−n)(m+n)`. Note `B=C+D`.

1. **Area alone is not a rank-2 Witten zeta (numeric + projective obstruction).**
   `Delta=(√3/4)BC=(√3/4)mn(2m+n)(m+2n)`. Its four linear factors have projective cross-ratio orbit `{4,1/4,−3,−1/3,4/3,3/4}`, whereas B₂/C₂ roots (in any basis) have harmonic orbit `{2,1/2,−1}`. Hence **no invertible linear change** (even over ℂ) takes the area quartic to the B₂ polynomial. Numerically `Z_E,area(s)` matches no tested quotient of `A₂/B₂/G₂` Witten zetas by elementary `ζ(s),L(s,χ_{−3}),ζ(ks),(1±3^{−ks}),2^{as}3^{bs}` factors across `s=2,3,4` (4550 normalisations tested); PSLQ at `s=2` finds no relation with coefficients `≤10^6`; `S_Q(2)/π^{2p}` is not a small rational. The twin area has the same cross-ratio obstruction.

2. **New positive theorem: `area × side` is a Witten G₂ zeta.**
   Let `R=BCD=mn(m−n)(m+n)(2m+n)(m+2n)`. With `d=m−n` (unimodular!),
   `R=d n(d+n)(d+2n)(d+3n)(2d+3n)=P_G2(d,n)`, the product of the six positive roots of G₂. Seed conditions become `d,n≥1`, `gcd(d,n)=1`, `3∤d`. Exactly

   ```
   S_R(s) := Σ_seeds R^{-s}
           = A_G2(s)/((1+3^{-3s}) ζ(6s))
           = ζ_G2(s)/(120^s (1+3^{-3s}) ζ(6s)),
   ```

   where `A_G2(s)=Σ_{u,v≥1}P_G2(u,v)^{-s}=120^{-s}ζ_G2(s)`. Since `Delta·D=Delta'·B=(√3/4)R` (`Delta'` the twin area),

   ```
   Σ_seeds (Delta·D)^{-s} = Σ_seeds (Delta'·B)^{-s}
     = (4/√3)^s A_G2(s)/((1+3^{-3s})ζ(6s))
     = (√3/90)^s ζ_G2(s)/((1+3^{-3s})ζ(6s)).
   ```

   Verified at `s=2,3,4` to `10^{-22}`–`10^{-39}`. At `s=2` (rational reconstruction from a 25-digit direct sum): `S_R(2)=115/1614176`, `Z_{Delta D}(2)=115/302658`. Witten's volume formula gives `ζ_G2(2k)∈ℚπ^{12k}` and `ζ(12k)∈ℚπ^{12k}`, so `Z_{Delta D}(2k)∈ℚ` for every `k≥1` (same mechanism as the B₂ area).

3. **Other invariants.** Hypotenuse/norm `A` is the known `W_E` (`ζL/ζ(2s)`). Inradius core `mn` has an exact `ζ(s)²,L(s,χ_{−3})²` formula (not Witten). Perimeter, split sides, twin area and `ABC` show no simple Witten/L-product match. `D·P60=(m²−n²)(2m+n)(m+2n)` is a harmonic/B₂ configuration, but the only integer projective maps have `|det|=3`: it reduces to a congruence-restricted B₂ primitive sum, not a full Witten zeta.

**Honesty.** Negative matches are numerical/finite-family tests, not proofs of non-existence (except the cross-ratio obstruction for linear equivalence of the area polynomial). The G₂ identity is proved algebraically below and checked numerically. Exact rational value at `s=2` uses Witten rationality plus stable rational reconstruction; `ζ_G2(2)/π^{12}=460/413756343` was reconstructed numerically to >30 digits, consistent with Witten rationality.

## 1. Exact invariant formulas

With `B=m²+2mn`, `C=n²+2mn`, `D=m²−n²`, `A=m²+mn+n²`:

```
A²=B²+C²−BC (60° opposite A),  A²=C²+D²+CD (120° opposite A),  B=C+D
P60=A+B+C=(2m+n)(m+2n),        P120=A+C+D=(2m+n)(m+n)
Delta=(√3/4)BC=(√3/4)mn(2m+n)(m+2n)
Delta'=(√3/4)CD=(√3/4)n(2m+n)(m−n)(m+n)
r_in=2Delta/P60=(√3/2)mn,      R_circ=A/√3.
```

With `d=m−n`: `BC=n(d+n)(d+3n)(2d+3n)`; `R=BCD=d n(d+n)(d+2n)(d+3n)(2d+3n)`; `D P60=d(d+2n)(d+3n)(2d+3n)`. All are homogeneous; scaling by `g` gives `g^{deg}`; `(m,n)↔(d,n)` has determinant 1.

## 2. Area alone: why B₂ fails and what the numerics say

In `t=m/n`, area lines are `{∞,0,−1/2,−2}`, cross-ratio orbit `{4,1/4,−3,−1/3,4/3,3/4}`. B₂/C₂ positive-root lines `{∞,0,−1,−2}` have orbit `{2,1/2,−1}`. They differ, so no `GL₂(ℂ)` makes the area quartic proportional to `mn(m+n)(m+2n)`. Twin area lines `{∞,−1/2,1,−1}` have the same non-harmonic orbit. In `(d,n)`, area core is `Q=n(d+n)(d+3n)(2d+3n)`: four of the six G₂ roots, not a four-root product.

Numerical values (`Z_E,area(s)=(4/√3)^s Σ_seeds Q^{-s}`):

| `s` | `S_Q(s)=Σ_seeds Q^{-s}` | `Z_E,area(s)` | `/A_A2` | `/A_B2` | `/A_G2` |
|---:|---:|---:|---:|---:|---:|
| 2 | 7.361349360681228×10⁻⁴ | 3.926052992363322×10⁻³ | 2.1707575×10⁻³ | 2.3460660×10⁻² | 10.31593 |
| 3 | 1.653808845198702×10⁻⁵ | 2.036964228189130×10⁻⁴ | 1.2146879×10⁻⁴ | 3.4834530×10⁻³ | 28.48270 |
| 4 | 3.989833944198618×10⁻⁷ | 1.134886099683163×10⁻⁵ | 6.2172112×10⁻⁶ | 5.1417373×10⁻⁴ | 82.69644 |

At `s=2`: PSLQ on `[S_Q,A_A2,A_B2,A_G2,ζ(2)²,ζ(2)L(2,χ),L(2,χ)²,1]` returns `None` for `maxcoeff=10^4,10^5,10^6`; rational reconstruction of `S_Q(2)/π^{2p}` and `Z_E,area(2)/π^{2p}` (`0≤p≤8`, denominator `≤10^5`) gives no hit. We enumerated 4550 elementary normalisations `2^{as}3^{bs}×ζ(ks)^{±1}×ζ(s)^{±1}×L(s,χ)^{±1}×(1±3^{-ks})^{±1}` and found **no constant ratio** across `s=2,3,4` within `10^-8`. This is finite-family evidence only; it does not exclude a more complicated expression (double zeta, Euler sum, linear combination).

## 3. Proof of the G₂ identity

Let `P_G2(u,v)=u v(u+v)(u+2v)(u+3v)(2u+3v)`, `A_G2(s)=Σ_{u,v≥1}P_G2(u,v)^{-s}`.

**Step 1 (unimodular reduction).** With `d=m−n`, `B=(d+n)(d+3n)`, `C=n(2d+3n)`, `D=d(d+2n)`, so `R=BCD=d n(d+n)(d+2n)(d+3n)(2d+3n)=P_G2(d,n)`. Also `m>n>0 ⇔ d>0,n>0`; `gcd(m,n)=1 ⇔ gcd(d,n)=1`; `m≢n (mod 3) ⇔ d≢0 (mod 3)`. Hence `S_R(s)=Σ_{d,n≥1,gcd=1,3∤d}P_G2(d,n)^{-s}`.

**Step 2 (3-divisibility self-similarity).** `(d,n)→(3n,d)` has determinant `−3`, maps the positive quadrant bijectively onto `{(D,N):3|D,N≥1}`, and `P_G2(3n,d)=27P_G2(d,n)`. Therefore `Σ_{3|d}P_G2(d,n)^{-s}=3^{-3s}A_G2(s)`, so `Σ_{3∤d}P_G2(d,n)^{-s}=(1−3^{-3s})A_G2(s)`.

**Step 3 (Möbius).** If `3∤d`, any `g|gcd(d,n)` has `3∤g` and `d/g≢0 (mod3)`. Since `P_G2` is homogeneous of degree 6,

```
S_R(s)=[Σ_{3∤g} μ(g)g^{-6s}]·(1−3^{-3s})A_G2(s)
      =[1/((1−3^{-6s})ζ(6s))]·(1−3^{-3s})A_G2(s)
      = A_G2(s)/((1+3^{-3s})ζ(6s)).
```

Since `ζ_G2(s)=120^s A_G2(s)` and `ΔD=Δ'B=(√3/4)R`, the corollaries follow. Witten's volume formula for G₂ (`N=6` positive roots) gives `ζ_G2(2k)∈ℚπ^{12k}`; dividing by `ζ(12k)∈ℚπ^{12k}` and multiplying by `(16/3)^k` proves `Σ(ΔD)^{-2k}∈ℚ`.

Direct seed sums vs formula (`M=400/220/120` for `s=2/3/4`):

| `s` | `S_R` direct | formula | difference |
|---:|---:|---:|---:|
| 2 | 7.12437801082409848739×10⁻⁵ | 7.12437801082409847989×10⁻⁵ | 7.5×10⁻²³ |
| 3 | 5.80604473153153621172×10⁻⁷ | 5.80604473153153621172×10⁻⁷ | 6.4×10⁻³² |
| 4 | 4.82466522999870342316×10⁻⁹ | 4.82466522999870342316×10⁻⁹ | 1.5×10⁻³⁹ |

Intermediate check at `s=2`: `Σ_{3|u}P_G2(u,v)^{-2}/A_G2(2)=0.00137174211248280` vs `3^{-6}=0.00137174211248285`. Direct seed sum to 25 digits equals `115/1614176`; multiplying by `16/3` gives `115/302658`. Also `A_G2(2)/π^{12}=23/297904566960` and `ζ_G2(2)/π^{12}=460/413756343` were reconstructed numerically (30+ digits).

## 4. Other invariants: exact inradius formula and negative Witten tests

**Inradius.** `r=(√3/2)mn`, and `S_mn(s)=Σ_seeds(mn)^{-s}`. Extending to ordered pairs with `m≠n mod3`, splitting residues mod 3, and Möbius inverting over `3∤g` gives (with `a=3^{-s}`, `L=L(s,χ_{−3})`)

```
S_mn(s)=[(1+2a−3a²)ζ(s)²−L(s,χ_{−3})²]/[4(1−a²)ζ(2s)].
```

So `Z_r(s)=(2/√3)^s S_mn(s)` is a product of Dirichlet L-values, not a rank-2 Witten zeta. Verified by partial seed sums: at `s=2`, `M·(formula−partial)` is `0.944,0.944,0.946,0.947` at `M=100,200,400,800`; at `s=3`, `M²·(formula−partial)` is `0.374,0.373,0.375,0.374` (the `O(1/M)`, `O(1/M²)` tails).

**Other seed series at `s=3`** (`M=600`, stable to ~10⁻¹¹; ratios to unnormalised Witten sums `A_A2,A_B2,A_G2`):

| invariant | value | `/A_A2` | `/A_B2` | `/A_G2` |
|---|---:|---:|---:|---:|
| `P60=(2m+n)(m+2n)` | 1.594088102×10⁻⁴ | 1.1708×10⁻³ | 3.3577×10⁻² | 274.54 |
| side `D=m²−n²` | 5.431733781×10⁻² | 0.398949 | 11.4410 | 9.355×10⁴ |
| side `B=m(m+2n)` | 2.428258810×10⁻³ | 1.7835×10⁻² | 0.51147 | 4182.1 |
| twin area core `C D` | 3.041050848×10⁻⁴ | 2.2336×10⁻³ | 6.4054×10⁻² | 523.74 |
| product `A B C` | 4.595161994×10⁻⁸ | 3.375e−7 | 9.679e−6 | 0.07914 |

No ratio matches a simple fixed elementary normalisation at `s=2,3,4`; each is far from a Witten quotient pattern. Perimeter has an extra cone restriction `1<u/v<2` in split variables and does not collapse like the inradius.

**Harmonic quartic `D·P60`.** In `(d,n)`, `D·P60=d(d+2n)(d+3n)(2d+3n)`; its four lines have harmonic cross-ratio, so it is projectively B₂. With `(u,v)=(d,d+3n)` (`det=3`), `P_B2(u,v)=u v(u+v)(u+2v)=3D·P60(d,n)`. Thus its seed sum is a congruence-restricted primitive B₂ sum (`u>0,v>u`, `v≡u mod 3`, `3∤u`), not a full Witten B₂ zeta. Numerically `S_{DP}/A_B2=0.00975775` at `s=2` and `0.000994916` at `s=3` — not a simple constant/elementary quotient.

**Products involving `A`.** `B·A`, `C·A`, `D·A` have harmonic cross-ratio over ℂ, but `A=(m−nω)(m−nω̄)` has conjugate non-real lines; no real (hence no integer) linear change can map them to rational B₂ roots. `A·B·C`, `A·B·D`, `A·C·D` do not match the G₂ six-line configuration. Among all products of three natural quadratic forms `{A,B,C,D,P60,P120}`, only `B·C·D` matches G₂.

## 5. Caveats, precision, and next steps

- **Precision.** Quartic/sextic seed sums at `s=2` use `M=400–1200`, tails `~M^{-5}`; errors `≤10⁻¹⁶` (quartic) and `≤10⁻²³` (sextic). Quadratic invariant sums at `s=2` have `O(1/M)` tails and were checked by constancy of `M·diff`; `s=3` has `O(1/M²)` tails. The inradius formula was derived algebraically and checked by tail scaling, not to 20 digits by brute force.
- **Negatives are not theorems.** The cross-ratio argument rigorously rules out a *single monomial linear change* to B₂/G₂. It does not rule out a linear combination of several Witten zetas, a double Dirichlet series, or a congruence-restricted identity; our finite elementary search is evidence only.
- **Witten rationality.** We use the Witten/Zagier volume theorem as cited in earlier rounds; we did not reprove it. The rational value `115/1614176` is a numerical rational reconstruction confirmed to 25 digits, supported by the reconstructed `ζ_G2(2)/π^{12}=460/413756343`.
- **Next steps.** (1) Compute exact Witten G₂ values `ζ_G2(4),ζ_G2(6)` and hence `Z_{Delta D}(2k)`; compare with G₂ representation-counting literature. (2) Analyze `Z_{Delta D}(s)=(4/√3)^s A_G2(s)/((1+3^{-3s})ζ(6s))`: poles at `s=ρ/6` (sixth-scaled zeros) from `1/ζ(6s)`, zeros of `1+3^{-3s}`, and G₂ Witten poles; derive an explicit formula akin to round 9. (3) Test whether the congruence-restricted B₂ sum for `D·P60` can be expressed through B₂ Witten plus Dirichlet-character twists mod 3. (4) Search automatically over products of natural side/perimeter factors in other imaginary-quadratic forests (`D=−4,−7,−8`) for analogous root-system configurations; the cross-ratio/signature method is cheap.
