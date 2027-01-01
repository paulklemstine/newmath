# Class number 5: the primitive-element zeta, the weight-1 newform 47.1.b.a, and the finite part at s = 1

**Date:** 2026-12-29 (round 9). **Fields:** `D = −47, −79, −103, −127`.
**Experiments:** `../experiments/pythagorean_zeta_round9_h5.py` → `../experiments/output_round9_h5.txt` (runtime ~19 s).
**Related:** `results/area-witten-and-general-proof.md` §1, `round6/class-number-4.md`, `round8/connections.md` §3.

---

## 0. Summary

1. **Gauss reduction / class groups.** All four fields `D = −47, −79, −103, −127` have exactly five reduced primitive positive-definite forms; the multiplication table (computed by composing split-prime forms via CRT) is `C₅`. For each field the class of the split prime form of `2` is a generator `g`.
2. **Hypothesis confirmed at h = 5.** With `w_K = 2`, `h_K = 5`, and `χ_k(g)=ζ₅^k`:
   ```
   P_K(s) = (2/(5 ζ(2s))) · [ ζ_K(s) + 2 L_K(s,χ₁) + 2 L_K(s,χ₂) ],
   ```
   since `L_K(s,χ_{5−k}) = L_K(s,χ_k)` (each local factor is real: `1−2cos(2πke/5)p^{−s}+p^{−2s}`). Verified against direct primitive box sums for `D = −47` (M up to 1000, s = 2,3) and `D = −79` (M up to 800, s = 2,3). The s=2 box tail behaves as `−0.290/M²` (`−0.220/M²` for −79); the s=3 tail as `−0.109/M⁴` (`−0.084/M⁴`).
3. **Newform match.** LMFDB newform **47.1.b.a** (weight 1, level 47, character order 2, dim 2 over `ℚ(√5)`, `char_order=2`, `field_poly = [−1,−1,1]` = `x²−x−1`, `cm_discs=[−47]`, `artin_image=10.1`) has `q − 0.618034 q² − 1.618034 q³ + ...`; its split-prime coefficients are exactly `a_p = 2cos(2πe/5)` (`e` = class exponent of `𝔭`, `class = g^e`), inert `a_p=0`, ramified `a_{47}=1`. **All traces `Tr(a_n)` for `n = 1,…,2000` match the LMFDB trace list with 0 mismatches** (max rounding deviation `8.9e−16`).
4. **Residue.** From the character formula `(s−1)P_{−47}(s) → 12/(π√47) = 0.557163226102732921`; linear extrapolation from `s=1.0001, 1.00001` gives `0.557163225707548041`, difference `−3.95e−10`.
5. **Finite part derived and verified.** From the elementary identity `P_K(s)=Z_Q(s)/ζ(2s)` and Kronecker's second limit formula (principal form `Q=[1,1,(1−D)/4]`, `τ_K=(1+i√|D|)/2`):
   ```
   CT_{s=1} P_K(s) = (4π/(√|D| ζ(2))) · [ γ − log√|D| − log|η(τ_K)|² − ζ′(2)/ζ(2) ].
   ```
   For `D = −47`: `C_K = 1.13316863563012932584346`; theta-series evaluation of `Z_Q` near `s=1` and the character decomposition `(S₁+B)` both agree to the displayed digits (differences `6e−27` and `0.0`).

**Verdict:** No discrepancy found. The class-group character formula holds at `h=5`, the two conjugate order-5 Hecke L-functions are the two embeddings of the degree-2 weight-1 newform `47.1.b.a`, and the finite part is a Kronecker-limit (log η at the principal CM point) expression.

---

## 1. Reduced forms and class groups

All forms are `[a,b,c]` with discriminant `D=b²−4ac`, reduced (`|b| ≤ a ≤ c`, `b ≥ 0` when `|b|=a` or `a=c`). Norm form for `D ≡ 1 (mod 4)`: `N(a+bη)=a²+ab+((1−D)/4)b²`, `η=(1+√D)/2`, `w_K=2`.

| `D` | reduced forms | `Cl(K)` | generator `g` (class of prime 2) | cyclic order |
|---|---|---|---|---|
| `−47` | `[1,1,12]`, `[2,1,6]`, `[3,−1,4]`, `[3,1,4]`, `[2,−1,6]` | `C₅` | `[2,1,6]` | `1, g, g²=[3,−1,4], g³=[3,1,4], g⁴=[2,−1,6]` |
| `−79` | `[1,1,20]`, `[2,1,10]`, `[4,1,5]`, `[4,−1,5]`, `[2,−1,10]` | `C₅` | `[2,1,10]` | `1, g, g²=[4,1,5], g³=[4,−1,5], g⁴=[2,−1,10]` |
| `−103` | `[1,1,26]`, `[2,1,13]`, `[4,−3,7]`, `[4,3,7]`, `[2,−1,13]` | `C₅` | `[2,1,13]` | `1, g, g²=[4,−3,7], g³=[4,3,7], g⁴=[2,−1,13]` |
| `−127` | `[1,1,32]`, `[2,1,16]`, `[4,1,8]`, `[4,−1,8]`, `[2,−1,16]` | `C₅` | `[2,1,16]` | `1, g, g²=[4,1,8], g³=[4,−1,8], g⁴=[2,−1,16]` |

(The sorted lists in the output are ordered by `(a,b)`; the cyclic orders above follow the exponent maps `{class index → e}`.) For all four fields every nonidentity class has order 5, and conjugation `[a,b,c] ↦ [a,−b,c]` sends `g^e ↦ g^{−e}`, verified directly.

**Small split primes for `D=−47`** (`e` = exponent, `class = g^e`):
`2:e=1, 3:e=3, 5:inert, 7:e=4, 11:inert, 13:inert, 17:e=3, 19:inert, 23:inert, 29:inert, 31:inert, 37:e=3, 41:inert, 43:inert, 47:ram(e=0)`.

Multiplication table for `D = −47` (rows/cols = sorted class indices `0..4`):
```
0: [0,1,2,3,4]
1: [1,4,0,2,3]
2: [2,0,3,4,1]
3: [3,2,4,1,0]
4: [4,3,1,0,2]
```
Exponent map: `{0:0, 1:4, 2:1, 3:2, 4:3}` (generator `g = class 2 = [2,1,6]`).

---

## 2. Characters, Euler products and the h=5 formula

For `χ_k(g)=ζ₅^k` (`k=0,…,4`), at a split prime `p=𝔭𝔭̄` with `[𝔭]=g^{e_p}`:
```
L_p(s,χ_k) = [(1−ζ₅^{k e_p}p^{−s})(1−ζ₅^{−k e_p}p^{−s})]^{-1}
            = (1 − 2cos(2π k e_p/5) p^{−s} + p^{−2s})^{-1},
```
which is real. Inert primes contribute `(1−p^{−2s})^{−1}`; ramified `p=47` has trivial class (odd `h`), contributing `(1−p^{−s})^{−1}`. Hence `L_K(s,χ_{5−k})=L_K(s,χ_k)` and
```
P_K(s) = (2/(5 ζ(2s))) [ ζ_K(s) + 2L_K(s,χ₁) + 2L_K(s,χ₂) ].
```
Note `L_K(s,χ_0)=ζ_K(s)=ζ(s)L(s,χ_D)`; the principal Euler product was replaced by this exact value in the “exact” formula column below (the all-Euler shift is shown for comparison).

### 2.1 `D = −47`, Euler products over primes `P = 200000`

| `s` | `ζ_K(s)` exact | `L_K(s,χ₁)` | `L_K(s,χ₂)` | formula (trivial exact) | formula (all Euler) |
|---|---|---|---|---|---|
| 2 | 2.381138272219221 | 0.9310576607190555 | 0.7013814211378759 | 2.08662856347402499 | 2.08662822796843453 |
| 3 | 1.417596014411518 | 1.005644887916368 | 0.8353679567331794 | 2.00507454929242484 | 2.00507454929187356 |

At `s=2` the exact-vs-Euler difference for `ζ_K` is `9.078e−7` (principal Euler tail); at `s=3` it is `1.402e−12`. The all-Euler formula shifts by `−3.355e−7` and `−5.513e−13` respectively.

### 2.2 Direct primitive box sums (norm form `a²+ab+12b²`, `gcd(a,b)=1`)

| `s` | `M` | direct box sum | direct − formula | `(direct−formula)·M²` or `·M⁴` |
|---|---|---|---|---|
| 2 | 200 | 2.086621353948762 | −7.2095e−6 | −0.28838 |
| 2 | 400 | 2.086626752432821 | −1.8110e−6 | −0.28977 |
| 2 | 600 | 2.086627758205326 | −8.0527e−7 | −0.28990 |
| 2 | 800 | 2.086628110562786 | −4.5291e−7 | −0.28986 |
| 2 | 1000 | 2.086628273387456 | −2.9009e−7 | −0.29009 |
| 3 | 200 | 2.005074549224884 | −6.7541e−11 | −0.10807 |
| 3 | 400 | 2.005074549288165 | −4.2597e−12 | −0.10905 |
| 3 | 600 | 2.005074549291582 | −8.4244e−13 | −0.10918 |
| 3 | 800 | 2.005074549292158 | −2.6690e−13 | −0.10932 |
| 3 | 1000 | 2.005074549292315 | −1.1013e−13 | −0.11013 |

The `s=2` discrepancy is the anisotropic box tail `≈ −0.290/M²`; the `s=3` discrepancy is `≈ −0.109/M⁴` (with float64 summation noise at `10⁻¹³`). No anomaly.

### 2.3 Residue at `s=1` (`D = −47`)

Prediction `12/(π√47) = 0.557163226102732921`.

| `s` | `1.05` | `1.02` | `1.01` | `1.005` | `1.001` | `1.0001` | `1.00001` |
|---|---|---|---|---|---|---|---|
| `(s−1)P_K(s)` | 0.61484486 | 0.57998853 | 0.56853558 | 0.56283942 | 0.55829688 | 0.55727656 | 0.55717456 |

Linear extrapolation from the last two points: `0.557163225707548041`, difference `−3.95e−10`. Confirms the `h`-independent residue at `h=5`.

---

## 3. The weight-1 newform `47.1.b.a` and the coefficient match

**URL fetched:** `https://www.lmfdb.org/api/mf_newforms/?_format=json&label=47.1.b.a`
(the API returned the JSON record, cached locally as `/tmp/opencode/lmfdb_47.json`; later repeated requests hit LMFDB's reCAPTCHA, so the script falls back to that cache and then to an embedded trace list).

Record: `label=47.1.b.a`, `weight=1`, `level=47`, `dim=2`, `char_order=2`, `char_conductor=47`, `field_poly=[−1,−1,1]` (root `β=(1+√5)/2`), `cm_discs=[−47]`, `artin_image=10.1`, `artin_field=5.1.2209.1`.
`qexp_display`: `q+(−1+β)q²−βq³+(1−β)q⁴−q⁶+⋯`.
Thus `a₂=β−1=(√5−1)/2=2cos(2π/5)=+0.618034` and `a₃=−β=−(1+√5)/2=2cos(4π/5)=−1.618034`.

For the order-5 Hecke character with generator `g=[2,1,6]`, the local coefficient at a split prime `p` is `a_p = 2cos(2π e_p/5)`; the two embeddings of `ℚ(√5)` give `2cos(2πe/5)` and `2cos(4πe/5)`. The norm-1 newform trace is `a_p+a_p'` = `4` for `e=0` and `−1` for `e≠0`. At `p=47` (ramified) the local factor is `(1−47^{−s})^{−1}` so `a_{47}=1` (trace 2). Table for primes `p ≤ 100` (extracted from the output):

| `p` | type | `e` | `2cos(2πe/5)` | exact `a_p` | our trace | LMFDB trace |
|---|---|---|---|---|---|---|
| 2 | split | 1 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 3 | split | 3 | −1.618034 | `−(1+√5)/2` | −1 | −1 |
| 5 | inert | – | 0 | 0 | 0 | 0 |
| 7 | split | 4 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 11 | inert | – | 0 | 0 | 0 | 0 |
| 13 | inert | – | 0 | 0 | 0 | 0 |
| 17 | split | 3 | −1.618034 | `−(1+√5)/2` | −1 | −1 |
| 19 | inert | – | 0 | 0 | 0 | 0 |
| 23 | inert | – | 0 | 0 | 0 | 0 |
| 29 | inert | – | 0 | 0 | 0 | 0 |
| 31 | inert | – | 0 | 0 | 0 | 0 |
| 37 | split | 3 | −1.618034 | `−(1+√5)/2` | −1 | −1 |
| 41 | inert | – | 0 | 0 | 0 | 0 |
| 43 | inert | – | 0 | 0 | 0 | 0 |
| 47 | ram | 0 | – | 1 | 2 | 2 |
| 53 | split | 1 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 59 | split | 4 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 61 | split | 4 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 67 | inert | – | 0 | 0 | 0 | 0 |
| 71 | split | 2 | −1.618034 | `−(1+√5)/2` | −1 | −1 |
| 73 | inert | – | 0 | 0 | 0 | 0 |
| 79 | split | 2 | −1.618034 | `−(1+√5)/2` | −1 | −1 |
| 83 | split | 0 | +2.000000 | 2 | 4 | 4 |
| 89 | split | 1 | +0.618034 | `(√5−1)/2` | −1 | −1 |
| 97 | split | 1 | +0.618034 | `(√5−1)/2` | −1 | −1 |

**Full trace match.** Using the local factors above (multiplicativity, recurrence `c_k=a_p c_{k−1}−c_{k−2}` for split primes, `a_{p^{2m}}=1`, `a_{p^{2m+1}}=0` for inert, `a_{47^k}=1` for ramified), the traces `Tr(a_n)` for all `n=1,…,2000` match LMFDB `traces` with **0 mismatches**, max deviation from integer `8.88e−16`. Since `qexp_display` fixes `a_2` and `a_3` and the traces distinguish `e=0` from `e≠0`, this identifies the L-function of `47.1.b.a` with `L_K(s,χ₁)` (and its conjugate `L_K(s,χ₂)` with the `√5`-conjugate form).

---

## 4. Second field `D = −79` and structure checks

`D = −79`: `O_K = ℤ[(1+√−79)/2]`, norm `a²+ab+20b²`; `h=5`, `Cl=C₅`, generator `g=[2,1,10]`. Euler products over primes `P=100000`:

| `s` | `ζ_K(s)` exact | `L(χ₁)` | `L(χ₂)` | formula | box `M=800` | diff (`·M²`/`·M⁴`) |
|---|---|---|---|---|---|---|
| 2 | 2.039942055024551 | 1.047754766520759 | 0.6918639586797401 | 2.03975275907218183 | 2.039752415596887 | −3.43e−7 (`−0.2198`) |
| 3 | 1.333056584945335 | 1.053859462551961 | 0.8247316808402234 | 2.00138539768505786 | 2.001385397684847 | −2.11e−13 (`−0.0862`) |

Tail constants are stable (`s=2`: `−0.2184,−0.2195,−0.2197,−0.2198` at `M=200,400,600,800`; `s=3`: `−0.0819,−0.0828,−0.0837,−0.0862`). Same picture; no discrepancy.

`D = −103` and `D = −127`: reduced forms and C₅ multiplication tables verified (`h=5`, all nonidentity classes order 5, conjugation = inverse); no box/Euler verification was needed beyond what is reported in the output, but the class groups are structurally confirmed. Forms: `−103`: `[1,1,26],[2,±1,13],[4,±3,7]`; `−127`: `[1,1,32],[2,±1,16],[4,±1,8]`.

---

## 5. Finite part at `s = 1` (derived and checked)

**Elementary reduction.** Every nonzero `z∈O_K` factors uniquely as `z=m·z₀` with `m≥1` and `z₀` primitive, and `N(m z₀)=m²N(z₀)`. Hence
```
Z_Q(s) := Σ_{(a,b)≠(0,0)} Q(a,b)^{-s} = ζ(2s) P_K(s),    Q=[1,1,(1−D)/4] principal norm form.
```
Equivalently `Z_Q = w ζ_principal = (w/h) Σ_χ L_K(s,χ)` (character orthogonality), which recovers the round-5 formula. At `s=1`, `P_K(s)=Z_Q(s)/ζ(2s)` has residue `(2π/√D)/(π²/6)=12/(π√D)`.

**Kronecker limit.** For `Q=[1,1,(1−D)/4]`, `τ_K=(1+i√D)/2`, `√|D|/2=Im τ_K`, Kronecker's second limit formula gives
```
FP_{s=1} Z_Q(s) = (4π/√|D|) · [ γ − log√|D| − log|η(τ_K)|² ].
```
Writing `1/ζ(2s)=c₀+c₁t+⋯` (`c₀=1/ζ(2)`, `c₁=−2ζ′(2)/ζ(2)²`) and `A_Z=2π/√D`:
```
CT_{s=1} P_K(s) = FP_Z/ζ(2) − 2A_Z ζ′(2)/ζ(2)²
                 = (4π/(√|D| ζ(2))) [ γ − log√|D| − log|η(τ_K)|² − ζ′(2)/ζ(2) ].
```
In character language `S₁ := Σ_{χ≠1} L(1,χ) = (h/w)FP_Z − B`, `B=FP_{s=1}ζ_K = γL(1,χ_D)+L′(1,χ_D)`, and `C_K=(w/(hζ(2)))(S₁+B−2A ζ′(2)/ζ(2))` with `A=Res ζ_K=L(1,χ_D)=2πh/(w√D)`; this is identical to the displayed formula.

**Numerical verification for `D=−47`** (`h=5`, `w=2`, `τ_K=(1+i√47)/2`, `q=−e^{−π√47}`):
```
log|η(τ_K)|²                = −1.79480617646161318079
FP Z_Q principal (theta)   =  0.8192528722287226995148
FP Z_Q principal (η formula)=  0.8192528722287226995148   diff = 9.9e−27
FP ζ_K (from ζ(s)L(s,χ_D))  = −0.14650992389588863953
(1/w) Σ_c FP Z_{Q_c}        = −0.14650992389587950854   diff = 9.1e−15
L(1,χ₁) [theta partials]    =  0.64666083128645259894
L(1,χ₂) [theta partials]    =  0.45066022094739052973
2L(1,χ₁)+2L(1,χ₂)           =  2.1946421044676862573
S₁ = (h/w)FP Z_Q − FP ζ_K   =  2.1946421044676953883    diff = 9.1e−15
CT_{s=1} P_K(s) = 1.13316863563012932584346
```
The three computations of `CT` (theta Epstein finite part, closed Kronecker-η formula, character decomposition `S₁+B`) agree to `10⁻²⁶`/`10⁻¹⁵` (the `10⁻¹⁵` is the finite-difference accuracy in `B`; the first two agree to `6e−27`). The independent theta-series evaluation uses
`θ_Q(t)=2/(√|D| t)·θ_{Q*}(4/(|D|t))`, `Q*(x,y)=Cx²−Bxy+Ay²`, and Mellin splitting at `t=1`; the dual sum needs `Qmax=300` for `10⁻²⁷` accuracy (with `Qmax=80` one sees a `10⁻¹⁰` truncation artifact).

**What is assumed.** The only non-elementary input is the classical Kronecker second limit formula; we verified both it and the resulting finite part numerically. A fully formal proof would need this limit formula (or a direct Mellin/theta derivation) plus the elementary identity `Z_Q=ζ(2s)P_K`; no Lean formalization was attempted here.

---

## 6. Honest limitations / open items

- All box-sum verification is numerical (float64 sums for `s=2,3`; `s=3` residuals reach `10⁻¹³` and are at summation-noise level). Euler products are truncated at `P=200000` (`D=−47`) and `P=100000` (`D=−79`), explaining the `O(P^{1−s})` principal-character shifts; nontrivial-character Euler products converge much faster because their coefficients oscillate.
- `L_K(s,χ_k)=L_K(s,χ_{5−k})` is real here because the class group is abelian and `χ̄(I)=χ(I^{−1})` pairs `𝔭,𝔭̄`; this is not a claim that Hecke L-functions of arbitrary order are real.
- The LMFDB API response was successfully fetched once and cached; later automated requests were reCAPTCHA-blocked. The full trace check (`n≤2000`) used the cached JSON; the script has an offline fallback of the first 100 traces.
- Finite part formula is for `D<0` fundamental with `w=2` (the same expression holds for any imaginary quadratic principal form with `w=2`; `w=4,6` need the corresponding unit/eta normalization). It is stated for the principal form with `A=1`; for a non-principal reduced form the extra `log A` term appears in the general Kronecker formula.
- Open: the same identification for `h=7` fields (`D=−71`, dim-3 weight-1 newform over a real cubic field), and a Lean formalization of the class-group character decomposition and Kronecker finite part.
