# Round 13 — Joint area-angle zetas, harmonic sextics, twisted η(3z)^8, and symmetric-square moments

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round13_angle.py` → `../experiments/output_round13_angle.txt`.
**Read first:** `round9/{SUMMARY,witten-so5,novelty-and-headline}.md`, `round10/{SUMMARY,witten-contour-proof,unified-framework,eisenstein-witten}.md`, `round11/{g2-theory,SUMMARY}.md`, `round12/lean-md-corpus.md`, `results/{berggren-zeta-closed-form,area-witten-and-general-proof,eisenstein-and-class-number-bridges}.md`.

## 0. Verdict in one box

1. **Harmonic-polynomial realizations.** For Gaussian seeds `z=m+in`, `Δ=mn(m²−n²)=(1/4)Im(z⁴)`. For Eisenstein seeds `z_E=m−nω` (`ω=e^{2πi/3}`), `R=mn(m−n)(m+n)(2m+n)(m+2n)=−(2/(3√3))Im(z_E⁶)` and `ΔD=(√3/4)R=−(1/6)Im(z_E⁶)`. Thus Pythagorean area is a quartic harmonic theta object and Eisensteinian area×side (the `G₂` invariant) is a sextic one. Their theta series are `Θ₄=4f_{4.5.b.a}`, `Θ₆=6f_{3.7.b.a}`.
2. **Eisenstein twist with conductor `√−3`.** With `π=1−ω`, quadratic `χ_π(z)` mod `π` (`χ_{−3}(m−n)` on `z=m−nω`), and `π∤z`:
   `Σ χ_π(z)Re(z³)q^{N(z)} = 6η(3z)^8` (checked exactly for `n≤100`). This supplies the omitted `k=3 mod6` member of the Round-9 CM tower: weights `4,10,16,…`, level `9`, **trivial** nebentypus, CM by `Q(√−3)`.
3. **Exact twisted tree dictionary.** For `k≡3 (mod 6)`, `T_{k,χ}(u):=Σ_seeds χ_π(m−n)cos(kθ)N^{−u}` satisfies
   `T_{k,χ}(u)=½[L(u+k/2,f_{k,9})/L(2u,χ_{−3})−1]`, with `f_{3,9}=η(3z)^8`. Verified at `u=2,3,4` (diffs `3e−11, 5e−16, 3e−18`; `u=2` limited by direct truncation).
4. **Joint area-angle zeta `Z_G(s,t;k)=Σ_seeds Δ^{−s}c^{−t}e^{ikθ}`** is a Shintani/cone zeta in the interior (`Re s>0`); it has **no** finite Hecke-L or Euler-product factorization. The naive angular Fourier–Hecke expansion fails because `P_{4j}(w)−4` does not decay while Fourier coefficients decay only as `j^{s−1}`. Exact automorphic identities occur at `s=0` (single Hecke L/ζ(2u)) and at non-positive integers (finite Hecke-L combinations = positive area moments).
5. **New exact moment identities** at `s=−1,−2` (Gaussian) and `s=−2` (Eisensteinian) express positive area/angle moments in finite combinations of CM Hecke L-values. The `Δ²` and `R²` moments realize the two archimedean pieces of the **symmetric-square** decomposition of the weight-5 `4.5.b.a` and weight-7 `3.7.b.a` CM forms (not a single Euler product, and no Asai L-function). A twisted `R²χ_πcos3θ` moment gives an exact identity involving `η(3z)^8` and level-9 forms of weights 10 and 16 (numerical diff `3e−18`).
6. **Honest novelty:** Hecke theta series, `Θ_k=w_K f_k`, coefficients of `η(3z)^8`, and `s=0` angle moments are classical/known (§6). The harmonic sextic reading of `R`, the twisted level-9 dictionary, the joint moment identities and their symmetric-square reading are new explicit packaging/identities; no new L-function or newform is claimed.

## 1. Setup and harmonic identities

For `z=m+in` (`m>n>0`, `gcd=1`, `m+n` odd), `c=N(z)=m²+n²`, `θ=arg z`: `Δ=mn(m²−n²)=(1/4)Im(z⁴)=4^{−1}c²sin4θ`, hence
```
Z_G(s,t;k) := Σ_seeds Δ^{−s} c^{−t} e^{ikθ}
            = 4^s Σ_seeds c^{−(2s+t)} |sin4θ|^{−s} e^{ikθ},     w=2s+t.       (1.1)
```
For Eisenstein seeds `m>n>0`, `gcd=1`, `m≢n mod3`, `z_E=m−nω`, `N=z_Ez̄_E=m²+mn+n²`, `φ=arg z_E∈(−π/6,0)`, `R=mn(m−n)(m+n)(2m+n)(m+2n)`:
```
Im(z_E⁶) = −(3√3/2) R,     ΔD=(√3/4)R=−(1/6)Im(z_E⁶).                        (1.2)
```
Hecke's harmonic-polynomial theta theorem (unit orders `4` for `Z[i]`, `6` for `Z[ω]`) gives
```
Θ₄(q)=Σ_{z∈Z[i]} Re(z⁴) q^{N(z)} = 4 f_{4.5.b.a},   weight 5, level 4, χ_{−4};
Θ₆(q)=Σ_{z∈Z[ω]} Re(z⁶) q^{N(z)} = 6 f_{3.7.b.a},   weight 7, level 3, χ_{−3};
Θ_{3,χ}(q)=Σ_{π∤z} χ_π(z) Re(z³) q^{N(z)} = 6 η(3z)^8,  weight 4, level 9, trivial char.   (1.3)
```
First coefficients (script §1): `Θ₄/4=q−4q²+16q⁴−14q⁵−64q⁸+81q⁹+…`; `Θ₆/6=q−27q³+64q⁴−286q⁷+729q⁹+…`; `η(3z)^8=q−8q⁴+20q⁷−70q^{13}+64q^{16}+…`; `Θ_{3,χ}` matches `6η(3z)^8` for every `n≤100` (0 mismatches). For `k≡3 mod6` the same construction gives normalized CM newforms `f_{k,9}` of weight `k+1`, level 9, trivial character, CM by `Q(√−3)`; `k=3` is `η(3z)^8`.

## 2. Joint Gaussian area-angle zeta

### 2.1 Boundary `s=0`: classical Hecke L-values
For `k∈4Z`, the full primitive-odd Gaussian angle moments satisfy
```
P_k(u):=Σ_{primitive odd z} cos(kθ) N(z)^{−u}
      = 4 L(u,ψ_k)/[(1+ε_k2^{−u})ζ(2u)],   ψ_k((z))=(z/|z|)^k, ε_k=(−1)^{k/4},
```
with `L(u,ψ_k)=L_{new}(u+k/2,f_k)` for `f_k=4.(k+1).b.a`. Since `P_k(u)=4+8Σ_seeds cos(kθ)N^{−u}`,
```
Re Z_G(0,t;k) = ½[ L(t+k/2,f_k)/((1+ε_k2^{−t})ζ(2t)) − 1 ],    k∈4Z.        (2.1)
```
The seed sum with `sin(kθ)` is not a full-lattice Hecke object: `sin(kθ)` is the nontrivial reflection character of `D₄`, so its full-lattice sum vanishes and (2.1) captures only the `Re` part. Checked at `t=4,k=0`: direct `0.00165230965` vs formula diff `8.6e−15` (direct `M=120` tail).

### 2.2 Non-positive integers: finite Hecke-L combinations = positive moments
Using `Δ=(1/4)N²sin4θ`, full-lattice summation over primitive odd Gaussian integers (`D₄` orbit size 8) gives, for `k∈4Z` and `u=t+2s=t−2r` (`s=−r`):
```
Re Z_G(−2,t;k) = 1/256 [ P_k(u) − ½(P_{k+8}(u)+P_{|k−8|}(u)) ],   u=t−4;       (2.2)
Im Z_G(−1,t;k) = 1/64  [ P_{|k−4|}(u) − P_{k+4}(u) ],             u=t−2.       (2.3)
```
Parity selection is structural: `Δ^{2r}` is `D₄`-invariant and pairs with `cos(kθ)`; `Δ^{2r+1}` is the reflection character and pairs with `sin(kθ)`. The complementary component is a genuine cone/Shintani quantity not obtainable from full-lattice Hecke L-values. General `r` gives finite combinations of `P_{4j}(t−2r)` with rational coefficients from `(sin4θ)^{2r}`.

Numerical checks (`u=4`; script §3):
```
Gaussian Z(-2,8;0): direct 9.394645214701509e−5, formula 9.394645214728907e−5, diff −2.7e−16
Gaussian Re Z(-2,8;4): direct −2.6320481901943e−5, formula −2.6320481901888e−5, diff −5.5e−17
Gaussian Im Z(-1,6;4): direct 3.7578580858806e−4, formula 3.7578580858916e−4, diff −1.1e−15
```
For `k=0`, (2.2) becomes the **symmetric-square piece identity**
```
Z_G(−2,t;0) = [L_K(u)−L(u,ψ_8)] / [64 ζ(2u)(1+2^{−u})],     u=t−4,            (2.4)
L_K(u)=L(u,ψ_0)=ζ(u)L(u,χ_{−4}).
```
Here `ψ_8=ψ_4²`; `L(u,ψ_8)=L_{new}(u+4,f_9)` is the weight-9 form `4.9.b.a`. For `f_4=Ind_K^Q ψ_4`, `Sym²(Ind ψ_4)=Ind(ψ_4²)⊕χ_K`, i.e. `L(s,Sym²f_4)=L(s,Ind ψ_4²)L(s,χ_{−4})` (normalized/shifted). Equation (2.4) realizes the *difference* of the two pieces (Dedekind/principal piece minus `Ind ψ_8` piece), not their product; the full symmetric-square L-function is the product of both constituents.

### 2.3 Interior `Re s>0`: no finite Hecke L / Euler product
Writing `Δ^{−s}c^{−t}=4^s N^{−w}|sin4θ|^{−s}e^{ikθ}`, the Fourier coefficients of `|sin4θ|^{−s}` decay only as `j^{s−1}`. The lattice moments `P_{4j}(w)−4` do **not** tend to zero (at `w=4.2`, `P_{4j}−4` oscillates with magnitude `~0.008` for `k` up to 1280) because the seed angular measure is discrete. Thus the formal expansion `Z=4^s/8 Σ_j c_j(s,k)(P_{4j}(w)−4)` diverges termwise for `Re s>0`; numerical truncated sums at `s=0.6,w=4.2` oscillate with cutoff (`cut=20,50,100: Re −0.00133,−0.00148,−0.00085` vs direct `−0.000800`). Therefore `Z_G(s,t;k)` for interior `(s,t,k)` is a cone/Shintani zeta with no Euler product, no finite Hecke-L identity, and no Rankin–Selberg factorization in this variable—consistent with the non-Euler nature of Witten `B₂` zeta `Z_Δ(s)` at `s>0`.

## 3. Eisensteinian angle twists, `η(3z)^8`, and `R`-moments

Let `S_R(s,t;k)=Σ_seeds R^{−s}N^{−t}e^{ikφ}`. From (1.2), `R=(2/(3√3))N³|sin6φ|`, so `S_R(s,t;k)=(3√3/2)^sΣ N^{−w}|sin6φ|^{−s}e^{ikφ}`, `w=3s+t`. Full-lattice primitive (`π∤z`) sums are
```
P^E_k(u)=6 L_E(u,ψ_k)/[(1+η_k3^{−u})ζ(2u)],  k∈6Z, η_k=(−1)^{k/6},
P^E_k(u)=6+12Σ_seeds cos(kφ)N^{−u},                                               (3.1)
```
so the untwisted `s=0` angle twist recovers Round 9:
```
Σ_seeds cos(kφ)N^{−u}=½[ L(u+k/2,f_k)/((1+η_k3^{−u})ζ(2u))−1],  k∈6Z.             (3.2)
```
The new twisted level-9 case is `k≡3 mod6`. Define `χ_π(z)=χ_{−3}(m−n)` for `z=m−nω`. The Hecke character `μ((z))=χ_π(z)z^k` is unit-invariant, its theta series is `6f_{k,9}`, and scaling/primitive projection gives the exact **twisted angle theorem**
```
Σ_seeds χ_π(z) cos(kφ) N^{−u} = ½[ L(u+k/2,f_{k,9})/L(2u,χ_{−3}) − 1 ],   k≡3 mod6. (3.3)
```
The denominator is `L(2u,χ_{−3})` (rather than `(1+η3^{−u})ζ(2u)`) because rational scaling carries the quadratic character `χ_{−3}`. Numerical checks (`f_{3,9}=η(3z)^8`):
```
u=2, M=600: direct 0.00804817880557211, formula 0.00804817877687584, diff 2.9e−11 (truncation)
u=3, M=250: direct 0.00130420269034957, formula 0.00130420269035008, diff −5.2e−16
u=4, M=150: direct 0.00020210181746054, formula 0.00020210181746054, diff 2.6e−18
```
Exact `s=0` untwisted checks at `u=4`: `Q(i),k=4` diff `−3.6e−15`; `Q(√−3),k=6` diff `−2.9e−15`.

For `s=−2` (positive `R²` moments), `R²=(4/27)N⁶sin²6φ=(2/27)N⁶(1−cos12φ)`. For `k∈6Z` and `u=t−6`, full `D₆` orbit summation yields
```
Re S_R(−2,t;k)=1/162 [P^E_k(u)−½(P^E_{k+12}(u)+P^E_{|k−12|}(u))],                 (3.4)
```
and for the twisted character (`k≡3 mod6`), with `Q_M(u):=Σ_{primitive π∤z}χ_π(z)cos(Mφ)N^{−u}=6L(u+M/2,f_{M,9})/L(2u,χ_{−3})`,
```
Re S_{R,χ}(−2,t;k)=1/162 [Q_k(u)−½(Q_{k+12}(u)+Q_{|k−12|}(u))].                  (3.5)
```
For `k=3,u=4`: direct `2.39279671785356e−5`, formula `2.39279671785323e−5`, diff `3.4e−18`; compactly `Re S_{R,χ}(−2,10;3)=[L(u+3/2,η8)−½(L(u+9/2,f_{10})+L(u+15/2,f_{16}))]/(27L(2u,χ_{−3}))`, `u=4`. For `k=0`, (3.4) gives the `G₂` area² moment
```
S_R(−2,t;0)=[ζ_K(u)−L(u,ψ_{12})]/[27(1+3^{−u})ζ(2u)],   u=t−6,                   (3.6)
```
where `ζ_K=ζL(χ_{−3})`, `ψ_{12}=ψ_6²`, and `L(u,ψ_{12})=L_{new}(u+6,f_{13})` is the weight-13 form `3.13.b.a`. At `u=4`: direct `5.67346353140869e−5`, formula `5.67346353143072e−5`, diff `−2.2e−16`; `Re S_R(−2,10;6)` agrees to `−9.7e−17`. Again (3.6) is the difference of the two pieces of `Sym²(3.7.b.a)=Ind(ψ_6²)⊕χ_{−3}`; the full Sym² Euler product is their product.

## 4. CM newforms, coefficient formulas, Euler factors, and functional equations

All forms normalized `a₁=1`; `π` is a generator of a prime ideal above a split rational prime. Script §1 checks: prime coefficient formulas for `p≤200` all `True`; quadratic trace identities `4p³−a_p²=27M²(L²−p)²` (Eisenstein) and `4p³−a_p²=4b²(3a²−b²)²` (Gaussian) have 0 failures for `p≤150`.

| form | wt/level/char | CM | prime coefficients | local factors |
|---|---|---|---|---|
| `4.(k+1).b.a`, `k∈4Z` | `k+1`, `4`, `χ_{−4}` | `Q(i)` | split `p≡1(4)`: `a_p=π^k+π̄^k=2p^{k/2}cos(kθ_p)`; `p=2`: `a_2=(−1)^{k/4}2^{k/2}`; `p≡3(4)`: `a_p=0`, `a_{p²}=p^k` | split `(1−a_p p^{−s}+p^{k−2s})^{−1}`; inert `(1−p^{k−2s})^{−1}`; ramified `(1−a_2 2^{−s})^{−1}` |
| `3.(k+1).b.a`, `k∈6Z` | `k+1`, `3`, `χ_{−3}` | `Q(√−3)` | split `p≡1(3)`: `a_p=π^k+π̄^k`; `p=3`: `a_3=(−1)^{k/6}3^{k/2}`; `p≡2(3)`: `a_p=0`, `a_{p²}=p^k` | split `(1−a_p p^{−s}+p^{k−2s})^{−1}`; inert `(1−p^{k−2s})^{−1}`; ramified `(1−a_3 3^{−s})^{−1}` |
| `f_{k,9}`, `k≡3 mod6` (`k=3`: `η(3z)^8`) | `k+1`, `9`, trivial | `Q(√−3)` | split `p≡1(3)`: `a_p=χ_π(π)π^k+χ_π(π̄)π̄^k`; `p=3`: `a_3=0`; `p≡2(3)`: `a_p=0`, `a_{p²}=−p^k` | split `(1−a_p p^{−s}+p^{k−2s})^{−1}`; inert `(1+p^{k−2s})^{−1}`; `p=3`: `1` |
| `47.1.b.a` | `1`, `47`, `χ_{−47}` | `Q(√−47)` | split `p`: `a_p=ζ₅^e+ζ₅^{−e}` (`e`=class exponent of `𝔭` in `Cl=C₅`); inert `p`: `0`; ramified `47`: `a_{47}=1` | split `(1−a_p p^{−s}+p^{−2s})^{−1}`; inert `(1−p^{−2s})^{−1}`; ramified `(1−p^{−s})^{−1}` |

For `k=3`, equivalently `a_p=3pL−L³`, `4p=L²+27M²`, `L≡1 (mod3)` (or `a_p=2x³−18xy²` for `p=x²+3y²`, `x≡1 mod3`), `a_p=0` for `p=3` or `p≡2 mod3`, `a_{p²}=−p³`, `a_{49}=57` for `p=7`. For `47.1.b.a`, script matches `Tr(a_p)` for all primes `p≤30` (0 mismatches); Round 9 matched the full trace sequence `n≤2000`. Note `η(3z)^8` has **trivial** nebentypus: `p=2` inert has `a_4=−8=−2³` forcing local factor `(1+2^{3−2s})^{−1}`; `a_{25}=−125` confirms this.

### 4.1 Symmetric square / no Asai or Rankin–Selberg Euler product
For a dihedral CM form `f=Ind_K^Q ψ`, `L(s,Sym²f)=L(s,Ind_K^Q ψ²)L(s,χ_K)` (standard normalization/shifts). Identities (2.4) and (3.6) realize a linear combination of the two factors (`ζ_K` and `Ind ψ²`), while twisted `R²` identity (3.5) combines three level-9 CM Hecke characters (`k=3,9,15`). No single Rankin–Selberg, symmetric-square, or Asai Euler product equals the joint area-angle zeta or an interior specialization; the multiplicative objects are the individual Hecke L-functions in the finite combinations. **Functional-equation consequences:** each `L(s,f_{k,9})` has a weight-`k+1` level-9 modular functional equation; we used it to evaluate `L(s,η(3z)^8)` to 40 digits via the exact split at `y=1/3` (`f(−1/(9τ))=81τ⁴f(τ)`). The special-value identities (2.2)–(2.3), (3.4)–(3.5) are meromorphic in `t`, but these linear combinations satisfy no single completed functional equation and give no modular completion of `Z_Δ(s)`. The known `1/ζ(4s)` quarter-zero pole mechanism is unaffected.

## 5. Proof sketches

**Theorem A (twisted cubic theta).** On `Z[ω]`, `π=1−ω`, `χ_π(z)` is the quadratic character of `z mod π∈F₃`. For `k≡3 mod6`, `χ_π(u)u^k=1` for all six units, so `χ_π(z)z^k` defines an algebraic Hecke character of conductor `π` and infinity type `k`. Its theta series has weight `k+1`, level `|D_K|N(π)=3·3=9`, nebentypus `χ_Kω_c=χ_{−3}²=1`. Units contribute `6` to `q¹`, so dividing by `6` normalizes `a₁=1`; the split/inert/ramified coefficients are as in the table (at inert `p`, elements `pu` of norm `p²` contribute `6(−p^k)`). For `k=3` this gives `Θ_{3,χ}=6η(3z)^8`.

**Theorem B (twisted tree dictionary (3.3)).** `D(v):=Σ_{π∤z}χ_π(z)Re(z^k)N(z)^{−v}=6L(v,f_{k,9})`. Every `π∤z` writes uniquely `z=gw`, `g≥1`, `3∤g`, `w` primitive `π∤w`. Since `χ_π(gw)=χ_{−3}(g)χ_π(w)`, scaling gives `D(v)=L(2v−k,χ_{−3})P_{prim}(v)` with `P_{prim}(v)=6+12Σ_seedsχ_π(w)cos(kφ)N(w)^{k/2−v}` (6 units plus 12-element `D₆` orbits). Set `v=u+k/2` and solve: `6+12T_{k,χ}(u)=6L(u+k/2,f_{k,9})/L(2u,χ_{−3})`. ∎

**Theorem C (moment identities).** For Gaussian seeds, `Δ^{2r}` and `cos(kθ)` (`k∈4Z`) are `D₄`-invariant; `Δ^{2r+1}` and `sin(kθ)` carry the reflection character, so their product is invariant. The full primitive-odd sum over 8-element orbits equals `8` times the seed sum (units vanish for `Δ^{2r}`, and for odd powers); expanding `Δ=(1/4)N²sin4θ` gives (2.2)–(2.3). For Eisenstein seeds, `R²` and `cos(kφ)` (`k∈6Z`) or `χ_πcos(kφ)` (`k≡3 mod6`) are `D₆`-invariant; the full `π∤z` sum over 12-element orbits gives (3.4)–(3.5), with `Q_M=6L(u+M/2,f_{M,9})/L(2u,χ_{−3})`. ∎

## 6. Literature / novelty check (honest)

- **Classical Hecke theory:** harmonic theta series, CM newforms and their L-functions are standard (Round 9 sources: Hecke, Shimura, Walton 1949, LMFDB labels; arXiv:1111.0572; MathOverflow 498439). `4.5.b.a, 4.9.b.a, 3.7.b.a, 3.13.b.a, 47.1.b.a` are known forms; `47.1.b.a` is a weight-1 dihedral form from `Cl(Q(√−47))=C₅`.
- **`η(3z)^8` theta/coefficient formulas are known:** arXiv:0805.2461 (https://arxiv.org/abs/0805.2461, `Hook lengths and 3-cores`, Thm 2.1) gives `η(3z)^8=Σa*(n)q^n`, `a*(p)=2x³−18xy²` for `p=x²+3y²`, `x≡1 mod3`, `a*(p)=0` for `p=3` or `p≡2 mod3`; arXiv:1003.1157 (https://arxiv.org/abs/1003.1157) gives trace/character formulas; Huber–Liu–McLaughlin–Ye–Yuan–Zhang, *CM eta quotients*, Lemma 2.1 eq. (2.10), has `η(3z)^8=⅓Σ((m−2n+1)+(2m−n)ζ₃)³q^N`. Thus `Θ_{3,χ}=6η(3z)^8` is an equivalent classical theta identity, not a newform discovery.
- **`s=0` angle moments / bivariate angle zetas are adjacent prior art:** the 2026 Zenodo preprint *Metallic Thresholds and the Gaussian Root Arithmetic…* (`PAL`, https://zenodo.org/records/24894981) has Gaussian angular Hecke characters and a bivariate PAL zeta (height pair `(L_t,m)`, not `(Δ,c)`), plus a Hecke formula for even angular moments equivalent to (2.1)/`P_k`; Round 9 has the tree dictionary for `k∈4Z`/`6Z`.
- **Not found in searches:** the harmonic sextic `R=Im(z_E⁶)` realization of the Witten `G₂` invariant/area×side; the twisted `χ_π` dictionary (3.3) with denominator `L(2u,χ_{−3})`; the joint moment identities (2.2)–(2.6), (3.4)–(3.6); and the symmetric-square-piece reading of `Δ²/R²` moments. These are new explicit identities/packaging, modest in depth (elementary orbit/trigonometric identities + classical Hecke theory), not a new L-function or functoriality. Search date 2026-12-30; 2026 preprints are unreviewed.
- **Weak/negative claims:** no Euler product or Rankin–Selberg/Asai factorization of the interior area-angle zeta; no modular completion of `Z_Δ(s)` from these identities; `Θ_{3,χ}` identity already present in equivalent form; `P_k`/twisted-prime Euler factors are standard Hecke local factors.

## 7. Numerical summary and caveats

Script runtime ~9 s (mpmath 40 dps; double-precision direct seed sums for large `M`). High-precision confirmations: theta identity exact to `n≤100`; Gaussian/Eisenstein angle twists at `u=4` diffs `3e−15/3e−15`; twisted `η8` at `u=3,4` diffs `5e−16, 3e−18`; joint `Δ²/R²` moment identities at `u=4` diffs `≤1e−15`; twisted `R²` identity diff `3e−18`. At `u=2` direct twisted check `M=600` has diff `3e−11` (tail/double rounding; formula uses modular approximate-functional-equation value of `L(3.5,η8)`). Caveats: negative-`s` identities require analytic continuation in `t` beyond convergence (`Re u>1`); direct sums truncate at `m,n≤120` for moment checks (tails below `1e−15` at `u=4`); `Θ_{3,χ}` equality through `n≤100` is finite verification, supported by the Hecke-character proof; `47.1.b.a` prime trace check here is `p≤30` (Round 9 full `n≤2000`). No Lean or `~/lean` changes were made.
