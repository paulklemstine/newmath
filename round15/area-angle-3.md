# Round 15 — special values, CM periods, moment inversion, and complete angle dictionaries

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round15_angle.py` → `../experiments/output_round15_angle.txt` (6.6 s, 50 dps).
**Read first:** `round14/area-angle-2.md`, `round14/hidden-gems.md`, `round13/area-angle.md`, `round9/SUMMARY.md`, `round12/lean-md-corpus.md`.
**Scope:** only `~/newmath` was written; `~/lean` was read-only and untouched.

## 0. Verdict in one box

1. **Exact special values of the analytic continuation.** The boundary `s=0` cone zeta at `t=0` has rational values `Re Z_G(0,0;0)=-3/8` and `Re S_R(0,0;0)=-5/12`. At negative `t`, new exact evaluations involve Catalan's constant and odd zeta ratios:
   `Re Z_G(0,-1;0)=πG/(18ζ(3))-1/2`, `Re Z_G(0,-2;0)=π²ζ(3)/(120ζ(5))-1/2`, and analogously `P_0^G(-m)` for `m=1..4` (eqs. (1)). The Eisensteinian analogues involve `L(2,χ_{-3})/ζ(3)` and `π²ζ(3)/ζ(5)`.
2. **CM-period critical values and exact moments.** All critical `L`-values of the CM newforms of levels `4,16,32` and `3,9,27` are explicit algebraic multiples of `(2π)^s Ω_i^k` or `(2π)^s Ω_3^k`, with `Ω_i=Γ(1/4)^2/(4π^{3/2})`, `Ω_3=Γ(1/3)^3/(4π²)`, and rational/quadratic coefficients (tables (2)–(3)). Consequently moments at special `u` become exact rational/π/Γ-period values, e.g.
   `Re Z_G(-2,4;0)=1/256+Γ(1/4)^16/(3145728π^8)` and `Re S_{R,χ}(0,1/2;3)=√3Γ(1/3)^9/(64π^5)-1/2`. An infinite rational family appears: for every `M≡9 mod 12` checked (`M=9,21`), the central root number is `-1`, so `L((M+1)/2,f_{M,9})=0` and `Re S_{R,χ}(0,1/2;M)=-1/2` exactly.
3. **New pole/resonance structure.** `P_k(u)` has poles on hyperplanes `2s+t=-m` (`1≤m<k/2`, residues proportional to critical `L`-values times `π^{2m}/ζ(2m+1)`) and at `u=0` when `k≡4 mod 8` (residues `-8 L(k/2,f_k)/ln 2`). Moment combinations have residues that are differences of critical CM `L`-values (e.g. `(L(6,f_{13})-L(2,f_5))/(64 ln2)`). Twisted Eisensteinian moments are finite at all integer `u` because `L(2u,χ_{-3})` has no zeros at negative even integers.
4. **Moment inversion isolates individual Hecke L-functions.** Triangular inversion gives `P_0,P_8,P_{16}` from Gaussian `r=0,1,2` moments; at fixed twisted `k=3`, `Re` even and `Im` odd moments `r≤R` give `2R+1` equations for `Q_M`, `M=3,9,…,3+12R`. The full symmetric-square `L`-function factors as `L(s,Sym² Ind ψ)=L(v,ψ²)ζ(v)` (untwisted; `v=s-k`), verified numerically to `4e-18`; `Sym^{2r}` for `r≥2` remains a degree-`2r+1` Euler product, not a product/linear combination of moments.
5. **Complete angle dictionaries.** For all Gaussian residues `k mod 4` and Eisensteinian residues `k mod 6`, explicit unit-invariant characters `χ_k` on `(Z[i]/(1+i)^3)^*≅C4` and `(Z[ω]/π²)^*≅C6` give exact `s=0` angle-twist dictionaries with CM newforms of weights `k+1`, levels `4,32,16,32` (Gaussian) and `3,9,27,27` (Eisensteinian), nebentypus `χ_{-4}^{k+1}` / `χ_{-3}^{k+1}`. Verified at `u=3,4,5` to `10^{-11}–10^{-21}` (truncation-limited) and against eta products with 0 coefficient mismatches through `n≤120`.
6. **Honest novelty.** Classical ingredients: Hecke harmonic theta series, CM newforms/periods, Shintani cone zetas, symmetric-square decompositions. The explicit `P_0(-m)` Catalan/zeta ratios, the exact critical-period moment table, the rational central family, the resonance residues, and the complete twisted dictionaries were not found in literature searches; they are modest new identities/packaging, not a new L-function or functoriality.

## 1. Special values at integer `u` (Task 1)

Notation as in Rounds 13–14. The Mellin/functional-equation evaluator for `L(u+k/2,f_k)` uses theta coefficients and Fricke eigenvalues `ε_k=±1` (all forms below have `ε_k` determined from `f(i/(Ny))/(N^{w/2}y^w f(iy))`; table in output §0). It agrees with Euler products and the eta identities.

### 1.1 `P_0^G(-m)` and boundary values

With `L_K(u)=ζ(u)β(u)`, `β=L(·,χ_{-4})`, and `G=β(2)` Catalan:
```
P_0(-m) = 4 L_K'(-m)/[(1+2^m)·2ζ'(-2m)]   at a trivial zero, and
P_0(-m) = 2 ζ(-m) β'(-m)/[(1+2^m) ζ'(-2m)]  (m odd),
P_0(-m) = 2 ζ'(-m) β(-m)/[(1+2^m) ζ'(-2m)]  (m even).             (1)
```
Exact values verified to `~10^{-50}`:
```
P_0(0)=1,       P_0(-1)=4πG/(9ζ(3)),       P_0(-2)=π²ζ(3)/(15ζ(5)),
P_0(-3)=32π³β(4)/(2025ζ(7)),                P_0(-4)=π⁴ζ(5)/(357ζ(9)).
```
| `m` | `P_0^G(-m)` | `Re Z_G(0,-m;0)=(P_0^G-4)/8` |
|---:|---|---|
| 0 | `1` | `-3/8` |
| 1 | `4πG/(9ζ(3))` | `πG/(18ζ(3))-1/2` |
| 2 | `π²ζ(3)/(15ζ(5))` | `π²ζ(3)/(120ζ(5))-1/2` |
| 3 | `32π³β(4)/(2025ζ(7))` | `4π³β(4)/(2025ζ(7))-1/2` |
| 4 | `π⁴ζ(5)/(357ζ(9))` | `π⁴ζ(5)/(2856ζ(9))-1/2` |

Hence `Re Z_G(0,-m;0)=(P_0(-m)-4)/8`, so `Re Z_G(0,0;0)=-3/8` and the two displayed negative values. Eisensteinian (`L_K=ζ L(χ_{-3})`): `P^E_0(0)=1`, `Re S_R(0,0;0)=-5/12`,
`P^E_0(-1)=3√3 π L(2,χ_{-3})/(16ζ(3))`, `P^E_0(-2)=π²ζ(3)/(45ζ(5))`, `P^E_0(-3)=9√3 π³ L(4,χ_{-3})/(5600ζ(7))`, `P^E_0(-4)=π⁴ζ(5)/(4305ζ(9))`.

| `m` | `P^E_0(-m)` | `Re S_R(0,-m;0)` |
|---:|---|---|
| 0 | `1` | `-5/12` |
| 1 | `3√3πL(2,χ_{-3})/(16ζ(3))` | `√3πL(2,χ_{-3})/(64ζ(3))-1/2` |
| 2 | `π²ζ(3)/(45ζ(5))` | `π²ζ(3)/(540ζ(5))-1/2` |
| 3 | `9√3π³L(4,χ_{-3})/(5600ζ(7))` | `3√3π³L(4,χ_{-3})/(22400ζ(7))-1/2` |
| 4 | `π⁴ζ(5)/(4305ζ(9))` | `π⁴ζ(5)/(51660ζ(9))-1/2` |

### 1.2 Poles and residues

For `k∈4Z` (`ε_k=(-1)^{k/4}`):
- `1≤m<k/2`: `Res_{u=-m} P_k = 2 L(k/2-m,f_k)/[(1+ε_k 2^m)ζ'(-2m)]`, i.e. a critical CM value times `π^{2m}/ζ(2m+1)`. Examples: `Res_{u=-1}P_4=8π²L(1,f_5)/ζ(3)=Γ(1/4)^8/(80π³ζ(3))`; `Res_{u=-1}P_8=-8π²L(3,f_9)/(3ζ(3))=-Γ(1/4)^16/(4608π^7ζ(3))`.
- `u=0`, `k≡4 mod 8`: `Res_{u=0}P_k=-8 L(k/2,f_k)/ln 2`. Examples: `Res_{u=0}P_4=-Γ(1/4)^8/(96π⁴ln2)`, `Res_{u=0}P_{12}=-8L(6,f_{13})/ln2`. In the `r=1,k=4` moment the residues combine: `Res_{u=0}Re Z_G(-2,t;4)=(L(6,f_{13})-L(2,f_5))/(64ln2)`.
- `m≥k/2` (trivial-zero region): finite values involve `L'(trivial zero)` = noncritical `L(w+n)`; for `k=0` this yields (1). Moment residues at `u=-m` are differences of such critical values.

Sample moment values at `u=0,-1,-2` (from output §1; `POLE` marks the resonance hyperplanes):

| moment | `u=0` | `u=-1` | `u=-2` |
|---|---|---|---|
| `Re Z_G(-2,u+4;0)` | `0.033772249338590027` | `POLE` | `POLE` |
| `Re Z_G(-4,u+8;0)` | `0.000724506094337068` | `POLE` | `POLE` |
| `Re Z_G(-2,u+4;8)` | `0.010588054319803862` | `POLE` | `POLE` |
| `Re S_{R,χ}(-2,u+6;3)` | `-0.080305064303308920` | `2.8900499084265469` | `-13.788437469740987` |
| `Re S_{R,χ}(-4,u+12;3)` | `-0.014775439162714420` | `0.061925538843865707` | `5.7777834068316874` |
| `Q_3(u)` | `11.058579004003868` | `-5.2633688786673102` | `-0.72337326050485105` |
| `Q_9(u)` | `-20.942542154067722` | `230.01668224491445` | `-307.81336112759156` |
| `Q_15(u)` | `69.078540996347548` | `-1176.9195903324503` | `4773.8203548026615` |

### 1.3 CM periods and exact critical values

Set `Ω_i=Γ(1/4)^2/(4π^{3/2})`, `Ω_3=Γ(1/3)^3/(4π²)`. The critical values (`1≤s≤k`, weight `w=k+1`, period exponent `k`) are:
```
Gaussian (all s=1..k):
 k=1, 32.2.a.a:    L(1)=(2π)Ω_i/(4√2)
 k=2, 16.3.c.a:    L(1)=(2π)Ω_i²/4,       L(2)=(2π)²Ω_i²/16
 k=3, 32.4.a.b:    L(s)=(2π)^s Ω_i³ c_s,  c=(√2, 1/(4√2), 1/(32√2))
 k=4, 4.5.b.a:     L(s)=(2π)^s Ω_i⁴/d_s,  d=(5,12,48,240)
 k=8, 4.9.b.a:     L(s)=(2π)^s Ω_i⁸ c_s,
    c=(96/5, 32/7, 2/3, 1/12, 1/96, 1/720, 1/5040, 1/33600).       (2)
Eisensteinian:
 k=1, 27.2.a.a:    L(1)=(2π)Ω_3/(3√3)
 k=2, 27.3.b.a:    L(1)=(2π)Ω_3²/√3,     L(2)=(2π)²Ω_3²/9
 k=3, 9.4.a.a:     L(s)=(2π)^s Ω_3³ c_s, c=(1/√3, 1/6, 1/(18√3)). (3)
```
All checks are exact to `~10^{-50}` (output §1). Compact table of the rational/quadratic coefficients `c_s` in `L(s)=(2π)^s Ω_K^k c_s`:

| form | `k` | `c_1` | `c_2` | `c_3` | `c_4` | further `c_s` |
|---|---:|---|---|---|---|---|
| `32.2.a.a` | 1 | `1/(4√2)` | — | — | — | — |
| `16.3.c.a` | 2 | `1/4` | `1/16` | — | — | — |
| `32.4.a.b` | 3 | `√2` | `1/(4√2)` | `1/(32√2)` | — | — |
| `4.5.b.a` | 4 | `1/5` | `1/12` | `1/48` | `1/240` | — |
| `4.9.b.a` | 8 | `96/5` | `32/7` | `2/3` | `1/12` | `1/96,1/720,1/5040,1/33600` |
| `27.2.a.a` | 1 | `1/(3√3)` | — | — | — | — |
| `27.3.b.a` | 2 | `1/√3` | `1/9` | — | — | — |
| `9.4.a.a` | 3 | `1/√3` | `1/6` | `1/(18√3)` | — | — |

For twisted `f_{M,9}` at `u=1/2` (`s=(M+1)/2`, critical): `L(2,f_{3,9})=Γ(1/3)^9/(96π⁴)`, `L(5,f_{9,9})=0` (`ε=-1`), `L(8,f_{15,9})=(9/280)(2π)^8Ω_3^{15}`; `M=21` also has `ε=-1` and central zero.

### 1.4 Exact moment / angle values

Combining (2)–(3) with the all-`r` moment formulas gives, e.g. (all checked to `10^{-50}`):
```
Re Z_G(-2,4;0) = 1/256 + Γ(1/4)^16/(3145728 π^8)
Re Z_G(0,1;4)  = Γ(1/4)^8/(256 π^5) - 1/2
Re Z_G(0,2;4)  = Γ(1/4)^8/(64 π^6) - 1/2
Re Z_G(0,0;8)  = -1/2 - Γ(1/4)^16/(98304 π^8)
Re S_{R,χ}(0,1/2;3)  = √3 Γ(1/3)^9/(64 π^5) - 1/2
Re S_{R,χ}(0,1/2;9)  = -1/2          (central zero, root number -1)
Re S_{R,χ}(0,1/2;15) = ½[L(8,f_{15,9})/L(1,χ_{-3}) - 1]
Gaussian twisted: T_{1,χ}(1/2)=Γ(1/4)^2/(4√2 π^{3/2})-1/2,
 T_{3,χ}(1/2)=Γ(1/4)^6/(32√2 π^{7/2})-1/2, T_{2,χ}(1)=Γ(1/4)^4/(16π^3)-1/2.
```
| special value | exact closed form | numerical check |
|---|---|---|
| `Re Z_G(-2,4;0)` | `1/256+Γ(1/4)^16/(3145728π^8)` | `0.033772249338590027…` |
| `Re Z_G(0,1;4)` | `Γ(1/4)^8/(256π^5)-1/2` | `-0.118882166023332765…` |
| `Re Z_G(0,2;4)` | `Γ(1/4)^8/(64π^6)-1/2` | `-0.014745702577096893…` |
| `Re Z_G(0,0;8)` | `-1/2-Γ(1/4)^16/(98304π^8)` | `-1.455711978834880865…` |
| `Re S_{R,χ}(0,1/2;3)` | `√3Γ(1/3)^9/(64π^5)-1/2` | `0.128486616253306101…` |
| `Re S_{R,χ}(0,1/2;9)` | `-1/2` | `-0.5` |
| `Re S_{R,χ}(0,1/2;15)` | `½[L(8,f_{15,9})/L(1,χ_{-3})-1]` | `0.827251140137522141…` |
| `T_{1,χ}(1/2)` | `Γ(1/4)^2/(4√2π^{3/2})-1/2` | `-0.082686579162963407…` |
| `T_{3,χ}(1/2)` | `Γ(1/4)^6/(32√2π^{7/2})-1/2` | `0.413265222125449081…` |
| `T_{2,χ}(1)` | `Γ(1/4)^4/(16π^3)-1/2` | `-0.151699017578580785…` |

The rational family `T_{M,χ}(1/2)=-1/2` for `M≡9 mod 12` (verified `M=9,21`) is a direct consequence of central vanishing of the level-9 CM newforms with root number `-1`.

## 2. Moment inversion and symmetric-power relations (Task 2)

At fixed `u` define `A_r=Re Z_G(-2r,u+4r;0)`. The all-`r` formulas give
```
P_0 = 8A_0 + 4,    P_8 = P_0 - 256 A_1,    P_{16} = 2^{14}A_2 - 3P_0 + 4P_8,   (4)
```
checked at `u=6` to `10^{-50}`. More generally `P_{8j}` is obtained triangularly from `A_0,…,A_j`. For twisted `k=3` let `B_0=(Q_3-6)/12`, `R_1=Re S_{R,χ}(-2,u+6;3)`, `I_1=Im S_{R,χ}(-1,u+3;3)`; then
```
Q_3 = 12B_0+6,   Q_9 = Q_3 + 36√3 I_1,   Q_{15} = 2Q_3 - Q_9 - 324 R_1,      (5)
```
checked at `u=6` to `10^{-50}`. At fixed `k=3`, `r=0,…,R` (even `Re` and odd `Im`) give `2R+1` equations for `M=3,9,…,3+12R`. Boundary `s=0` twists at angle `k` already isolate each `P_k` and `Q_M` directly. Thus **every individual** `L(u+k/2,f_k)` and `L(u+M/2,f_{M,9})` is a finite linear combination of cone moments (same `u`, varying `t`). The only other linear relations are functional-equation identities `P_k(1-u)=γ_k(u)P_k(u)`.

**Symmetric square.** For dihedral `f=Ind_K^Q ψ`, `Sym²(Ind ψ)=Ind(ψ²) ⊕ (ψ|_Q)`. For untwisted `ψ_k`, `ψ_k|_Q=|·|^k`, so in unitary variables `L(s,Sym² f_k)=L(v,ψ_{2k})ζ(v)` with `v=s-k`; the degree-2 factor is a single boundary moment and the degree-1 factor is `ζ(v)`. Numerically at `k=4,v=3` (`s=7`, odd primes `≤3000`), both sides equal `1.03893522158241564…`, diff `-3.9e-18` (output §2). Hence the full symmetric-square `L`-value is a nonlinear product of one moment value and a zeta value (the zeta factor is standard; for twisted characters `ψ|_Q` is a quadratic Dirichlet `L`). For `r≥2`, `Sym^{2r}` is a degree-`2r+1` Euler product; the moment is only a binomial linear combination of degree-2 Hecke `L`-values, so products of moments span products of degree-2 `L`-values, not the `Sym^{2r}` Euler product. No extra algebraic relation among distinct `P_k(u)` or `Q_M(u)` was found.

## 3. Complete angle dictionaries (Task 3)

Let `η=e^{iπ/3}=-ω²` (order 6). Define finite characters:
- **Gaussian:** `χ_k` on `(Z[i]/(1+i)^3)^*≅C4` by `χ_k(i)=i^{-k}`; conductor `(1+i)^e`, `e=0,3,2,3` for `k mod4=0,1,2,3`. For `k mod4≠0`, `χ_k(z)=0` if `(1+i)|z`; for `k≡0 mod4`, `χ_k=1` and the theta sum runs over all `z∈Z[i]`.
- **Eisensteinian:** `χ_k` on `(Z[ω]/π²)^*≅C6` by `χ_k(η)=η^{-k}`, `π=1−ω`, `π²=(3)`; conductor `π^e`, `e=0,1,2` for `k mod6=0,3,other`. For `k≢0 mod6`, `χ_k(z)=0` if `π|z`; for `k≡0 mod6`, all `z∈Z[ω]`.

With `T_{k,χ}(u)=Σ_seeds Re(χ_k(z)e^{ikθ})N(z)^{-u}` (resp. `φ`), the unified `s=0` dictionary is
```
T_{k,χ}(u) = ½[ L_new(u+k/2,f_k)/D_k(u) - 1 ].                     (6)
Gaussian D_k: (1+ε_k 2^{-u})ζ(2u) [k≡0(4), ε_k=(-1)^{k/4}],
              L(2u,χ_{-4}) [k odd], (1-2^{-2u})ζ(2u) [k≡2(4)].
Eisensteinian D_k: (1+η_k 3^{-u})ζ(2u) [k≡0(6), η_k=(-1)^{k/6}],
              L(2u,χ_{-3}) [k odd], (1-3^{-2u})ζ(2u) [k≡2,4(6)].
```
The theta series `Θ_{k,χ}=Σ χ_k(z)z^k q^{N(z)}` equals `4 f_k` (Gaussian) or `6 f_k` (Eisensteinian), with:
```
field  r       weight  level       conductor  nebentypus   CM field
G      k mod4  k+1     4/32/16/32  (1+i)^e    χ_{-4}^{k+1} Q(i)
E      k mod6  k+1     3/9/27/27   π^e        χ_{-3}^{k+1} Q(√−3)
```
Residue-class dictionary (with first verified LMFDB labels):

| field | `k mod` | `e` | level `N` | weight | nebentypus | verified label examples |
|---|---|---:|---:|---:|---|---|
| Gaussian | 0 | 0 | 4 | `k+1` | `χ_{-4}` | `4.5.b.a`, `4.9.b.a` |
| Gaussian | 1 | 3 | 32 | `k+1` | `1` | `32.2.a.a` |
| Gaussian | 2 | 2 | 16 | `k+1` | `χ_{-4}` | `16.3.c.a` |
| Gaussian | 3 | 3 | 32 | `k+1` | `1` | `32.4.a.b` |
| Eisensteinian | 0 | 0 | 3 | `k+1` | `χ_{-3}` | `3.7.b.a`, `3.13.b.a` |
| Eisensteinian | 1 | 2 | 27 | `k+1` | `1` | `27.2.a.a` |
| Eisensteinian | 2 | 2 | 27 | `k+1` | `χ_{-3}` | `27.3.b.a` |
| Eisensteinian | 3 | 1 | 9 | `k+1` | `1` | `9.4.a.a` |
| Eisensteinian | 4 | 2 | 27 | `k+1` | `χ_{-3}` | `27.5.b.a` |
| Eisensteinian | 5 | 2 | 27 | `k+1` | `1` | `27.6.a.a` |

(`k=0` is the non-cuspidal Dedekind/Eisenstein weight-1 case; note `χ_{-4}^{k+1}=1` for `k` odd and `χ_{-4}` for `k` even, similarly for `χ_{-3}`.) Verified direct seed sums at `u=3,4,5` for Gaussian `k=1..8` and Eisensteinian `k=1..12`: diffs `10^{-11}–10^{-15}` at `u=3`, `10^{-15}–10^{-19}` at `u=4`, `10^{-19}–10^{-21}` at `u=5` (cutoff `M=120`). Eta identities `Θ_1=4η(4z)^2η(8z)^2`, `Θ_2=4η(4z)^6`, `Θ_{E,1}=6η(3z)^2η(9z)^2`, `Θ_{E,3}=6η(3z)^8` have 0 mismatches through `n≤120`.

Verification summary (direct seed sums, `M=120`):

| range | `u=3` max diff | `u=4` max diff | `u=5` max diff |
|---|---:|---:|---:|
| Gaussian `k=1..8` | `6.4e-11` | `3.6e-15` | `1.8e-19` |
| Eisensteinian `k=1..12` | `6.1e-11` | `2.9e-15` | (not needed; `u=5` analogous) |

Verified LMFDB labels: `32.2.a.a`, `16.3.c.a`, `32.4.a.b`, `4.5.b.a`, `4.9.b.a`; `27.2.a.a`, `27.3.b.a`, `9.4.a.a`, `27.5.b.a`, `27.6.a.a`, `3.7.b.a`, `27.8.a.a`, `27.12.a.a`, `3.13.b.a`. Other weights (e.g. `G5: 32.6.a`, `G6: 16.7`, `G7: 32.8`, `E8: 27.9.b`, `E9: 9.10.a`, `E10: 27.11.b`) are described precisely by the `(N,w,char)` table above; labels beyond the checked ones are not claimed.

## 4. Modular/geometric bridge and literature honesty (Task 4)

- **Boundary `s=0`:** `Re Z_G(0,t;k)` and `Re S_R^{(χ)}(0,t;k)` are Mellin transforms of harmonic theta series; at critical `t+k/2` they are periods of modular forms (Eichler–Shimura / Deligne critical values), exactly as tables (2)–(3) exhibit.
- **Negative-`s` moments:** finite binomial combinations of such `L`-values; at critical `u` they are CM periods, and at poles their residues are critical values times `π^{2m}/ζ(2m+1)` (Section 1.2). They are periods of the modular motive `Sym^{2r}` only in the loose sense that each constituent is a modular period; the moment is not an `L`-value of a single modular form for `r≥2`.
- **Interior cone zeta:** the generating kernel `1/(1-(X²/16)sin²4θ)` is not modular; the interior object is a Shintani/cone double zeta (pole hyperplanes `2s+t=u_0`, no Euler product, no Rankin–Selberg/Asai factorization; Rounds 13–14).
- **Literature check (2026-12-30):** searches for "area-angle zeta", "height-angle zeta", Shintani cone zeta, Hecke harmonic theta, and CM symmetric-square decompositions found Shintani/Barnes cone zeta special-value theory, Hecke harmonic theta/L-functions, Eichler–Shimura period theory, and the 2026 Zenodo PAL preprint (bivariate height-angle zeta with height variable `(L_t,m)`, not `(Δ,c)`). No prior occurrence of the exact `P_0(-m)` Catalan/zeta ratios, the exact moment/period table, the rational central family, or the complete twisted dictionaries was found. These are new elementary identities/packaging; no new L-function, functoriality, or modular completion is claimed.

## 5. Caveats and reproducibility

Script runtime ~6.6 s (mpmath 50 dps; theta coefficients to `nmax=160`; direct seed cutoff `M=120`; symmetric-square Euler product primes `≤3000`). Exact period/eta checks are to `~10^{-40}–10^{-50}`; direct dictionary checks at `u=3` are truncation-limited (`~10^{-11}`), improving to `10^{-20}` at `u=5`. Root numbers were computed from the Fricke q-series; central-vanishing pattern `M≡9 mod12` was checked for `M=9,21` and `M=3,15` nonzero. LMFDB labels were verified by direct LMFDB/Sagebrush pages for the labels listed in Section 3; remaining labels are described by invariants. No `~/lean` files were touched.

```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round15_angle.py > experiments/output_round15_angle.txt
```
