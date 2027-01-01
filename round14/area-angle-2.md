# Round 14 — All-r joint area-angle identities, symmetric-power support, and the level-9 weight family

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round14_angle.py` → `../experiments/output_round14_angle.txt`.
**Read first:** `round13/area-angle.md`, `round9/SUMMARY.md`, `round10/SUMMARY.md`, `round11/g2-theory.md`, `round12/lean-md-corpus.md`.

## 0. Verdict in one box

1. **Exact all-`r` moment formulas.** For every `r≥1`, `k∈4Z`, Gaussian seeds have closed finite Hecke-L formulas for `Re Z_G(-2r,t;k)` and `Im Z_G(-(2r-1),t;k)` (eqs. (1)–(2)); Eisensteinian seeds have closed formulas for `Re S_R(-2r,t;k)` (`k∈6Z`), `Re S_{R,χ}(-2r,t;k)` (`k≡3 mod6`), and also the previously missing odd-`R` imaginary moments `Im S_R(-(2r-1),t;k)` and `Im S_{R,χ}(-(2r-1),t;k)` (eqs. (3)–(6)). All are finite sums of full-lattice CM Hecke L-values at a **common** unitary argument `u`.
2. **Generating functions.** Holding `u` fixed and shifting `t` with `r`, the moment series resum to explicit chamber sums with trigonometric kernels `1/(1−(4/27)X²sin²6φ)` etc.; they are not Euler products. The binomial coefficient weights satisfy the constant-cancellation identity `C(2r,r)+2Σ_{j=1}^r(−1)^j C(2r,r−j)=0`.
3. **Symmetric-power support, not symmetric-power factorization.** The characters in the `r`-th moment are exactly the `W_K`-restrictions of `ψ_k ⊗ Sym^{2r}(Ind ψ_4)` (Gaussian), `ψ_k ⊗ Sym^{2r}(Ind ψ_6)` (Eisensteinian), and `μ_k ⊗ Sym^{2r}(Ind ψ_6)` (twisted, `μ_k=χ_πψ_k`). For `r≥2` the moment is a binomial-weighted **linear combination** of the degree-2 constituent Hecke L-functions. It is not the `Sym^{2r}` Euler product (degree `2r+1`), nor a Rankin–Selberg/Asai L-function.
4. **Cone vs full lattice.** The `D₄`/`D₆`-invariant parity components (`Δ^{2r}cos(kθ)`, `Δ^{2r−1}sin(kθ)`, `R^{2r}cos(kφ)`, `R^{2r−1}sin(kφ)`, with `χ_π` where applicable) equal exactly `1/8` (Gaussian) or `1/12` (Eisensteinian) of a primitive full-lattice moment. The opposite-parity components are genuine chamber/Shintani sums; a chamber indicator has an infinite Fourier series, so no finite rational combination of full-lattice moments equals them (PSLQ tests find no relation).
5. **Level-9 infinite family.** Varying `r` in the twisted moments accesses every `f_{M,9}` with `M≡3 mod6`, i.e. **all weights `w=M+1≡4 mod6`, level 9, trivial character, CM by `Q(√−3)`**: weights `4,10,16,22,28,34,40,…`. This is the classical Hecke–Shimura CM family; the new point is that the twisted area-angle moments give explicit finite linear combinations of its members.
6. **Novelty.** Symmetric-power decompositions of dihedral CM forms, Hecke harmonic theta/L-functions, and the level-9 CM family (including `η(3z)^8`) are classical. The explicit all-`r,k` moment identities, the odd-`R` twisted/untwisted formulas, and the generating-function/binomial packaging were not found in the literature; they are modest new identities.

## 1. Notation and setup

Seeds and invariants are as in Round 13:

```
Gaussian:  z=m+in, m>n>0, gcd=1, m+n odd, N=m²+n²,
           Δ=mn(m²−n²)=(1/4)N² sin(4θ)=(1/4)Im(z⁴);
Eisensteinian: z=m−nω, m>n>0, gcd=1, m≢n (mod3), N=m²+mn+n²,
           R=mn(m−n)(m+n)(2m+n)(m+2n)
            = −(2/(3√3)) Im(z⁶) = −(2/(3√3))N³ sin(6φ).
```

Definitions: `Z_G(s,t;k)=Σ_seeds Δ^{-s}N^{-t}e^{ikθ}`, `S_R(s,t;k)=Σ_seeds R^{-s}N^{-t}e^{ikφ}`, and `S_{R,χ}` inserts `χ_π(z)=χ_{−3}(m−n)`. Full primitive lattice moments:

```
P_k(u)  = Σ_{primitive odd z∈Z[i]} cos(kθ)N^{-u} = 4 Re L(u,ψ_k)/[(1+ε_k2^{-u})ζ(2u)],  k∈4Z, ε_k=(−1)^{k/4};
P^E_k(u)= Σ_{primitive π∤z} cos(kφ)N^{-u}       = 6 Re L(u,ψ_k)/[(1+η_k3^{-u})ζ(2u)],  k∈6Z, η_k=(−1)^{k/6};
Q_M(u)  = Σ_{primitive π∤z} χ_π(z)cos(Mφ)N^{-u} = 6 L_new(u+M/2,f_{M,9})/L(2u,χ_{−3}), M≡3 mod6.
```

Here `L(u,ψ_k)` is the unitary Hecke L-function (argument `u`, not `u+k/2`). The asymptotic constants `P_k→4`, `P^E_k→6`, `Q_M→6` as `u→∞`.

## 2. All-`r` moment identities (Tasks 1–3)

Using `sin^{2r}x = 2^{-2r}C(2r,r)+2^{1−2r}Σ_{j=1}^r(−1)^jC(2r,r−j)cos(2jx)` and
`sin^{2r−1}x = 2^{2−2r}Σ_{j=0}^{r−1}(−1)^{r−1−j}C(2r−1,j)sin((2r−1−2j)x)`, together with orbit sizes `8` (Gaussian, `D₄`) and `12` (Eisensteinian, `D₆`), gives:

**Gaussian, even powers** (`u=t−4r`, `k∈4Z`):
```
Re Z_G(−2r,t;k) = 2^{−6r−3} [ C(2r,r) P_k(u)
                 + Σ_{j=1}^r (−1)^j C(2r,r−j)(P_{k+8j}(u)+P_{|k−8j|}(u)) ].             (1)
```
**Gaussian, odd powers** (`u=t−4r+2`, `A=4(2r−1−2j)`):
```
Im Z_G(−(2r−1),t;k) = 2^{−6r} Σ_{j=0}^{r−1} (−1)^{r−1−j} C(2r−1,j)
                       × [ P_{|k−A|}(u) − P_{k+A}(u) ].                                (2)
```
**Eisensteinian untwisted, even powers** (`u=t−6r`, `k∈6Z`):
```
Re S_R(−2r,t;k) = 1/(12·27^r) [ C(2r,r) P^E_k(u)
                 + Σ_{j=1}^r (−1)^j C(2r,r−j)(P^E_{k+12j}(u)+P^E_{|k−12j|}(u)) ].       (3)
```
**Eisensteinian twisted, even powers** (`u=t−6r`, `k≡3 mod6`): same as (3) with `P^E ↦ Q`:
```
Re S_{R,χ}(−2r,t;k) = 1/(12·27^r) [ C(2r,r) Q_k(u)
                 + Σ_{j=1}^r (−1)^j C(2r,r−j)(Q_{k+12j}(u)+Q_{|k−12j|}(u)) ].          (4)
```
**Eisensteinian odd powers** (`u=t−6r+3`, `A=6(2r−1−2j)`): both untwisted (`P^E`, `k∈6Z`) and twisted (`Q`, `k≡3 mod6`) satisfy
```
Im S_R^{(χ)}(−(2r−1),t;k) = −(1/12)(2/(3√3))^{2r−1} 2^{1−2r} Σ_{j=0}^{r−1} (−1)^{r−1−j} C(2r−1,j)
                            × [ P^{E,(χ)}_{|k−A|}(u) − P^{E,(χ)}_{k+A}(u) ].            (5,6)
```
Here the twisted `P` is `Q_M`; all `Q` indices are `≡3 mod6`. Equations (1)–(2) recover Round 13 at `r=1`; (3)–(4) recover Round 13 at `r=1`; (5)–(6) are new. The parity selection is structural: `Δ^{2r}cos(kθ)`, `Δ^{2r−1}sin(kθ)`, `R^{2r}cos(kφ)`, `R^{2r−1}sin(kφ)` (with `χ_π`) are `D₄`/`D₆`-invariant and vanish on unit/boundary orbits, so the primitive full-lattice sum is exactly `8` or `12` times the seed sum.

### Numerical validation (`u=6`, direct seed cutoff `M=120`, 40 dps)

Direct negative-`s` seed sums agree with (1)–(6) to `10^{-21}–10^{-25}` (tails `≲M^{-10}∼10^{-21}`):
```
Re Z_G(−4,14;0)       direct 2.12627634101962796388e−7   diff  2.7e−23
Re Z_G(−6,18;4)       direct −3.42727643041944396799e−9  diff −3.0e−25
Im Z_G(−5,16;8)       direct −2.74182114433555526583e−8  diff −3.3e−24
Re S_R(−4,18;6)       direct −5.26317562009345581255e−8  diff −7.5e−23
Re S_R(−6,24;0)       direct 1.62389558605357515559e−8   diff  5.1e−24
Im S_R(−3,15;12)      direct 2.73482627494790901529e−7   diff  3.9e−22
Re S_R,χ(−2,12;3)     direct 5.39646802016276533859e−7   diff  2.2e−22
Re S_R,χ(−6,24;9)     direct −1.50645788806090466889e−8  diff −1.3e−23
Im S_R,χ(−1,9;3)      direct −2.45537088462351428565e−6  diff −1.4e−21
Im S_R,χ(−5,21;9)     direct −4.8394692446271408764e−9   diff  8.5e−24
```
Also verified at `s=0`: untwisted Gaussian `k=8`, Eisensteinian `k=12`, and new twisted `k=9,15` (weights 10,16) at `u=6`, diffs `≤1.5e−20`. `L_tw_unitary(u,M)` matches the Round-13 normalized `L_tw_level9(u+M/2,M)` exactly at `(u,M)=(5,3),(5,9),(6,15),(6,21)`.

### 2.1 Exact derivation and `s=0` identities

The derivation is elementary but worth recording. Write `Δ^{2r}=4^{−2r}N^{4r}sin^{2r}4θ` and use the two trigonometric expansions quoted above. Multiplying by `cos(kθ)` or `sin(kθ)` turns each `cos(8jθ)cos(kθ)` into `½[cos((k+8j)θ)+cos((k−8j)θ)]` and each `sin(8jθ)sin(kθ)` into `½[cos((k−8j)θ)−cos((k+8j)θ)]`. Replacing `cos(mθ)` by `cos(|m|θ)` and summing over a primitive orbit (`8` for `D₄`, `12` for `D₆`) gives (1)–(2). For the Eisensteinian case use `R^{2r}=(4/27)^rN^{6r}sin^{2r}6φ` and `R^{2r−1}=−(2/(3√3))^{2r−1}N^{6r−3}sin^{2r−1}6φ`, giving (3)–(6). The `χ_π` factor is invariant under conjugation and under the even unit rotations, and changes sign under `−1`, matching `cos((6m+3)φ)` and `sin((6m+3)φ)`.

The boundary `s=0` identities are (Round 13 eqs. (2.1), (3.2), (3.3))
```
Re Z_G(0,t;k)      = ½[ L(t+k/2,f_k)/((1+ε_k2^{−t})ζ(2t)) − 1 ],       k∈4Z;
Σ_seeds cos(kφ)N^{−t}= ½[ L(t+k/2,f_k)/((1+η_k3^{−t})ζ(2t)) − 1 ],   k∈6Z;
Σ_seeds χ_π(z)cos(kφ)N^{−t}= ½[ L(t+k/2,f_{k,9})/L(2t,χ_{−3}) − 1 ], k≡3 mod6.
```
The new checks here are higher `k` (`Gaussian k=8`; `Eisensteinian k=12`; twisted `k=9,15`), all agreeing to `~10^{−20}`. The `Im` parts at `s=0` are again chamber sums (reflection-odd), with no full-lattice Hecke formula.

## 3. Generating functions in `r` and symmetric-power support (Tasks 1–2)

Holding `u` fixed and setting `t=u+4r` (or `u+6r`, etc.):
```
Σ_{r≥0} X^{2r} Re Z_G(−2r,u+4r;k)      = Σ_seeds N^{-u} cos(kθ) / [1−(X²/16)sin²4θ];
Σ_{r≥1} X^{2r−1} Im Z_G(−(2r−1),u+4r−2;k) = Σ_seeds N^{-u} sin(kθ)(X/4)sin4θ/[1−(X²/16)sin²4θ];
Σ_{r≥0} X^{2r} Re S_R^{(χ)}(−2r,u+6r;k) = Σ_seeds N^{-u} cos(kφ)[χ] / [1−(4/27)X²sin²6φ];
Σ_{r≥1} X^{2r−1} Im S_R^{(χ)}(−(2r−1),u+6r−3;k)= −Σ_seeds N^{-u} sin(kφ)[χ]·(2/(3√3))X sin6φ/[1−(4/27)X²sin²6φ].
```
These are genuinely chamber sums: the denominators mix infinitely many angular Fourier modes. The binomial weights satisfy `C(2r,r)+2Σ_{j=1}^r(−1)^jC(2r,r−j)=0` (checked `r=1..4`), which is why the `u→∞` constants `P→4`, `Q→6` cancel.

**Symmetric-power reading.** Expanding `Δ^{2r}∝(Im z⁴)^{2r}∝(z⁴−z̄⁴)^{2r}` produces characters `ψ_{k+8j}`, `|j|≤r`; `R^{2r}∝(Im z⁶)^{2r}` produces `ψ_{k+12j}`, `|j|≤r`. Since `Sym^{2r}(Ind ψ_m)|_{W_K} = ⊕_{j=−r}^r ψ_m^{2j}` (classical CM decomposition), the character support of the `r`-th moment is exactly:
```
Gaussian:          ψ_k ⊗ Sym^{2r}(Ind ψ_4)|_{W_K} = {ψ_{k+8j}: |j|≤r};
Eisensteinian:     ψ_k ⊗ Sym^{2r}(Ind ψ_6)|_{W_K} = {ψ_{k+12j}: |j|≤r};
Twisted:           μ_k ⊗ Sym^{2r}(Ind ψ_6)|_{W_K} = {χ_πψ_{k+12j}: |j|≤r}, μ_k=χ_πψ_k.
```
All terms share the same denominator (`(1+ε_k2^{−u})ζ(2u)`, `(1+η_k3^{−u})ζ(2u)`, or `L(2u,χ_{−3})`) because `ε_{k+8j}=ε_k`, `η_{k+12j}=η_k`. For `r=1, k=0`, this is the two pieces of `Sym²(4.5.b.a)` and (3.6) of Round 13. For `r=2, k=0`, `Re Z_G(−4,t;0)=2^{−15}[6P_0−8P_8+2P_{16}]`; the support `{0,8,16}` is `Sym⁴` support, but the combination is a weighted sum of three degree-2 L-values, not a degree-5 Euler product. Same for all `r≥2`: **support matches `Sym^{2r}`, the L-function does not factor as `Sym^{2r}`**. No Rankin–Selberg or Asai product enters.

## 4. Full-lattice vs cone, and non-combination (Task 2)

For the invariant parity components, the seed moment is literally a rational multiple of a full primitive lattice moment: `1/8` (Gaussian) or `1/12` (Eisensteinian). For the complementary components (`Δ^{even}sin(kθ)`, `Δ^{odd}cos(kθ)`, `R^{even}sin(kφ)`, `R^{odd}cos(kφ)`), the full-lattice sum vanishes by reflection antisymmetry; the seed sum is a Shintani/cone quantity. A chamber indicator on `(0,π/4)` or `(−π/6,0)` has an infinite Fourier series, so it cannot be written as a finite rational combination of full-lattice harmonic moments. Numerically at `u=6`, `Im Z_G(−2,10;4)=2.04060726603136111613e−7` and `Im S_R(−2,18;6)=−1.20200698503956256329e−7`; PSLQ against `[1,P_0,P_4,…,P_{28}]` (resp. `[1,P^E_0,P^E_6,…,P^E_{42}]`) with max coefficient `10^5` returns `None`. (The vanishing of `Im S_R(−1,t;0)` is the trivial `sin0=0` case, not a test.)

**All-`r,k` closed status.** Equations (1)–(6) are a complete closed formula for all invariant negative-integer moments; the combinatorial formula is explicit (binomial coefficients), no PSLQ or lookup needed. The interior `Re s>0` cone zeta still has no finite Hecke-L identity (Round 13 §2.3), and the complementary negative moments remain non-automorphic cone sums.

## 5. Twisted level-9 family: infinite weights and pattern (Task 3)

For `M≡3 mod6`, `χ_π ψ_M` is unit-invariant: `μ` units act with `ω^M=ω^{3(odd)}=1` and `χ_π(-1)=-1` cancels `(-1)^M`. Its theta series is the newform `f_{M,9}` of weight `w=M+1≡4 mod6`, level `9=|D_K|N(π)=3·3`, trivial nebentypus, CM by `Q(√−3)`. For fixed twisted `k≡3 mod6`, the `r`-th moment (3)–(6) involves precisely `M=k+12j`, `|j|≤r`, folded by `|·|`. For `k=3`:
```
r=1: M=3,9,15     -> weights 4,10,16
r=2: M=3,9,15,21,27 -> weights 4,10,16,22,28
r=3: M up to 39  -> weights 4,10,16,22,28,34,40
```
As `r→∞` every `M≡3 mod6` occurs, so **every weight `6m+4` level-9 CM newform** appears in the infinite family. Pattern formula: `f_{6m+3,9}`, weight `6m+4`, level `9`, trivial character, `m≥0`; prime coefficients `a_p=χ_π(π)π^{6m+3}+χ_π(π̄)π̄^{6m+3}` at split `p≡1 mod3`, `a_3=0`, `a_p=0` and `a_{p²}=−p^{6m+3}` at inert `p≡2 mod3`. The untwisted Gaussian/Eisensteinian towers are the analogous even-weight families `4.(k+1).b.a` (`k≡0 mod4`, weights `≡1 mod4`) and `3.(k+1).b.a` (`k≡0 mod6`, weights `≡1 mod6`).

## 6. Literature / novelty check (honest)

- **Classical:** Hecke harmonic theta series and harmonic Epstein zeta functions (`Andrianov`, St. Petersburg Math. J. 2008; `Zeta-functions of harmonic theta-series`, 2012); CM newforms and Hecke L-functions (`Hecke`, `Shimura`; `Hecke eigenforms with rational coefficients and complex multiplication`, arXiv:math/0511228, Theorem 1.4/2.2); symmetric-power decomposition of dihedral CM forms (`Raghuram–Shahidi`, arXiv:0707.1335, Lemma 4.1–4.2; `Newton–Thorne` arXiv:2507.23656 Appendix C Prop. C.1; Iwasawa-theory papers arXiv:1012.1680, 1109.4698); `η(3z)^8` as weight-4 level-9 CM newform (`Harmonic Maass forms associated with CM newforms`, arXiv:2210.07341, Example 2.5; arXiv:1803.06072). The infinite weight/level-9 family is immediate from Hecke–Shimura's theorem and is standard.
- **Not found in searches (search date 2026-12-30):** the explicit all-`r,k` formulas (1)–(6), especially the odd-`R` untwisted/twisted identities, the generating-function kernels, the binomial-weight symmetric-power-support statement, and the twisted level-9 moment dictionary for `r≥2`. These are new elementary identities packaging classical Hecke L-values; no new L-function, newform, or functoriality is claimed.
- **Negative claims:** no Euler product / Rankin–Selberg / Asai factorization for the joint area-angle zeta or its interior specialization; symmetric power `Sym^{2r}` is not equal to the moment for `r≥2`; chamber sums are not finite rational combinations of full-lattice Hecke moments.

## 7. Caveats and reproducibility

Script runtime ~9.7 s (mpmath 40 dps; Euler products over `p≤20000`; direct seed sums cutoff `M=120`). Direct negative-`s` checks at `u=6` have truncation tails `≲10^{-21}`. `L_tw_unitary` normalization was cross-checked against Round 13's shifted Euler product; all identities are exact for `Re u>1` and checked numerically away from the boundary. No Lean or `~/lean` files were modified. Write scope: `experiments/pythagorean_zeta_round14_angle.py`, `experiments/output_round14_angle.txt`, `round14/area-angle-2.md`.
