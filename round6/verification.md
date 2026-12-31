# Independent mathematical audit — round 6 verification

**Scope.** Read `README.md`, `results/{berggren-zeta-closed-form,all-sides-and-class-number-three,
area-witten-and-general-proof,eisenstein-and-class-number-bridges,riemann-zeros-and-class-groups}.md`,
`experiments/*.py`, and `experiments/README.md`. Re-derived the main identities from scratch and ran
independent mpmath/numpy checks (scripts in `/tmp/opencode/audit[1-6].py`).
**Bottom line: every major formula is correct.** The only substantive correction is a prose sign
error in the Eisensteinian Hecke-twist explanation; two claims are logically overstated
(RH "iff" via pole positions; second moment called merely heuristic), and one minor convention
point (`ζ_{B2}` normalization) needs to be stated explicitly.

## Verdict table

| # | Claim | Verdict |
|---|---|---|
| 1 | Berggren tree zeta `Z(s)=½(ζ(s)L(s,χ₄)/((1+2⁻ˢ)ζ(2s))−1)`, residue `1/(2π)`, continuation to `Re>1/2` | **CONFIRMED** |
| 2 | Leg zetas `Z_a`, `Z_b` formulas and double-pole leading coefficient `1/π²` | **CONFIRMED** |
| 3 | General class-group theorem `P_K=(w_K/(h_K ζ(2s)))Σ_χ L_K(s,χ)` | **CONFIRMED** (proof valid, incl. ramified primes) |
| 4 | Residue `12/(π√|D|)` independent of `h,w` | **CONFIRMED** |
| 5 | Eisensteinian forest zeta `W_E` and boundary term `6·3⁻ˢ` | **CONFIRMED** |
| 6 | Area zeta `= ζ_{B2}/(6^s(1+2⁻²ˢ)ζ(4s))`, exact values, rationality, Lambek–Moser constant | **CONFIRMED** (with normalization clarified) |
| 7 | Gaussian angle twists `4|k` | **CONFIRMED** (all `4|k` by derivation; k=4,8 numerically) |
| 8 | `Q(√−3)` angle twist k=6 and its "ramified sign" explanation | **Formula CONFIRMED; explanation CORRECTED** |
| 9 | Second moment `Σ_{n≤X}a(n)² ~ (H(1)/4)X log X`, "constant NOT verified" | **CORRECTED / stronger than stated**: constant is provable and two-term asymptotics match data |

---

## 1. Berggren tree zeta — CONFIRMED

Derivation checked step by step. Let `S(s)=Σ_{z∈ℤ[i] primitive, N(z) odd}N(z)^{-s}`.
- Every seed gives 8 associates, the 4 units give the rest: `S=4+8Z`.
- Primitive odd-norm ⇒ no inert primes and no `1+i`; at each split `p=ππ̄`, `z` uses at most one of
  `π,π̄`, with 2 choices per exponent `k≥1`: local factor
  `1+2Σ_{k≥1}p^{-ks}=(1+p^{-s})/(1-p^{-s})`.
- Hence `S/4=∏_{p≡1(4)}(1+p^{-s})/(1-p^{-s})`.
- Euler factors of `ζ(s)L(s,χ₄)/ζ(2s)`: at 2, `(1-2^{-2s})/(1-2^{-s})=1+2^{-s}`; at `p≡1`,
  `(1-p^{-2s})/(1-p^{-s})²=(1+p^{-s})/(1-p^{-s})`; at `p≡3`, `(1-p^{-2s})/[(1-p^{-s})(1+p^{-s})]=1`.
  Thus `T=S/4=ζL/((1+2^{-s})ζ(2s))`, and `Z=(T-1)/2`. ✔
- Pole at `s=1`: `Res=½·(π/4)/[(3/2)(π²/6)]=1/(2π)`. ✔
- Meromorphic on `Re s>1/2`: numerator meromorphic, `ζ(2s)` zero-free for `Re(2s)>1`,
  `1+2^{-s}` zeros only on `Re s=0`. One simple pole at `s=1`. ✔
- Count `a(c)=2^{ω(c)-1}` for admissible `c` (all primes ≡1 mod 4), zero else: consistent with the
  Euler product and with direct sums.

Independent numeric check (direct seed sum `m²+n²≤C`, gcd=1, m+n odd):
`direct` vs closed form (mpmath, 50 dps).

| s | C | direct | formula | diff |
|---|---|---|---|---|
| 2 | 4·10⁶ | 0.056840269277 | 0.056840309066 | −3.98e−8 (tail ~C⁻¹) |
| 3 | 10⁶ | 0.008832357288 | 0.008832357288 | −7.2e−14 |
| 4 | 2·10⁵ | 0.001652309647 | 0.001652309647 | −2.4e−16 |

`(s−1)Z(s)` at `s=1.1,1.01,1.001,1.0001` = `0.144638, 0.157652, 0.159004, 0.159140` → `1/(2π)=0.159155`. ✔

## 2. Leg zetas — CONFIRMED

`u=m−n, v=m+n` gives `0<u<v`, both odd, coprime. Möbius:
`S=Σ_{u,v odd,coprime}(uv)^{-s}=(Σ_{d odd}μ(d)d^{-2s})(Σ_{u odd}u^{-s})²
= [(1-2^{-s})²/((1-2^{-2s})ζ(2s))]ζ(s)²`, so `Z_a=(S-1)/2`. ✔
For `b=2mn`: ordered `m+n` odd primitive pairs total
`T=2^{1-s}(1-2^{-s})ζ²/((1+2^{-s})ζ(2s))`, and `Z_b=2^{-s}T/2`. ✔
Double poles: `½·(1/3)·1/ζ(2)=1/π²` and `¼·(2/3)·1/ζ(2)=1/π²`. ✔

| s | direct `Z_a` (U=2000/1500) | formula | direct `Z_b` (M=3000/1500) | formula |
|---|---|---|---|---|
| 2 | 0.249707 (tail) | 0.250000 | 0.124935 (tail) | 0.125000 |
| 3 | 0.052342003 | 0.052342118 | 0.019726488 | 0.019726504 |

Möbius-accelerated sums at s=2 agree with `1/4`, `1/8` to `1e−20`; at s=3 to `1e−31`.
`(s−1)²Z_a,Z_b` at `s=1.0001` = `0.101354, 0.101333` → `1/π²=0.101321` (from above; consistent).

## 3. General class-group theorem and residue — CONFIRMED

Proof audited line by line. `P_K=w_KΣ_{primitive principal ideals}N(I)^{-s}`; constant `w_K` on
generators is right. Orthogonality `1_{[I]=1}=(1/h)Σ_χ χ(I)` is standard finite-abelian duality.
Local factors of `S_χ=Σ_{primitive ideals}χ(I)N(I)^{-s}`:
- split `(p)=𝔭𝔭̄`: `1+t/(1−t)+t̄/(1−t̄)=(1−p^{-2s})/[(1−t)(1−t̄)]`, using `tt̄=χ((p))p^{-2s}=p^{-2s}`. ✔
- inert: `1=(1-p^{-2s})·(1-p^{-2s})^{-1}`. ✔
- ramified `(p)=𝔭²`: `𝔭²=(p)` principal ⇒ `χ(𝔭)²=1`, so `χ(𝔭)=±1` (**true**; the class of any
  ramified prime is 2-torsion). Then
  `1+χ(𝔭)p^{-s}=(1-p^{-2s})/(1-χ(𝔭)p^{-s})`. ✔
No missing local factors at 2,3 or other ramified primes; `S_χ=L_K(s,χ)/ζ(2s)` is exact. The
sum over `χ` then gives the theorem for `Re s>1`. The "residue independent of `h`" argument is right:
only `χ=1` has a pole, `Res ζ_K=2πh/(w√|D|)`, so the `w,h` cancel and the result is `12/(π√|D|)`.

Independent explicit tests (direct primitive lattice sums vs Euler/character formulas):
- `D=−20` (`h=2,w=2`), `P=(ζ_K+L(χ_{−4})L(χ_5))/ζ(2s)`: s=2 diff `−8.5e−7` (tail), s=3 diff
  `−4.3e−13`. Ramified primes differ: `𝔭₂` is non-principal (`χ=−1`, local `1−2^{-s}`), `𝔭₅=(√−5)`
  is principal (`χ=+1`, local `1+5^{-s}`); the product formula reproduces both.
  Residue check: `(s−1)P` at `1.0001` = `0.854255` → `12/(π√20)=0.854115`. ✔
- `D=−23` (`h=3,w=2`), independent Euler product for an order-3 class-group character (principal vs
  nonprincipal split primes detected by representation `p=x²+xy+6y²`), formula
  `(2/3)(ζ_K+2L(χ))/ζ(2s)`: s=2 diff `−8.0e−7` (tails), s=3 diff `−3.9e−13`. ✔

## 4. Eisensteinian forest zeta and gotchas — CONFIRMED

`K=ℚ(√−3)`, `w=6`, `ζ_K=ζL(·,χ_{−3})`. Primitive elements in the `m>n>0` wedge come in generic
orbits of 12; the exceptional `v_𝔭∈{0,1}` points at norm 3 (unit multiples of `1−ω`) are excluded by
`m≡n (mod 3)`. Hence `P_3=6ζ_K/ζ(2s)=6+6·3^{-s}+12W_E^{all}` and the restricted sum
`P_3/(1+3^{-s})=6+12W_E`, giving `W_E=½(ζ_K/((1+3^{-s})ζ(2s))−1)`. ✔
Check: `m−n≡m+2n (mod 3)`, and `3|(m²+mn+n²)` ⇔ `m≡n mod3` for primitive pairs. ✔

| s | direct `W_E` (C) | formula | diff |
|---|---|---|---|
| 2 | 0.0343466377 (10⁶) | 0.0343467755 | −1.4e−7 |
| 3 | 0.0036134259 (3·10⁵) | 0.0036134259 | −7.7e−13 |

Direct primitive-element count at s=3: `P_3=6.2671893003` matches `6ζ_K/ζ(2s)` to `4e−11`, matches
`12W_E^{all}+6+6·3^{-s}`; the boundary term `6·3^{-s}` is real and omission breaks the identity. ✔
`W_E^{all}=½(ζ_K/ζ(2s)−1−3^{-s})` also matches (diff `1e−12` at s=3). ✔

## 5. Area zeta = Witten B₂ — CONFIRMED (with normalization clarified)

- `Δ=mn(m²−n²)=d n(n+d)(2n+d)` with `d=m−n≥1` odd, `gcd(d,n)=1`.
- Möbius over odd `g=gcd(d,n)`: factor `g⁴`, giving `Z_Δ=A_odd/((1−2^{-4s})ζ(4s))`.
- Even `d=2e`: `Δ=4·e n(e+n)(2e+n)`, and swapping `e↔n` shows `A_even=2^{-2s}A_all`; hence
  `A_odd=(1-2^{-2s})A_all` and `Z_Δ=A_all/((1+2^{-2s})ζ(4s))`. ✔ (The `2e+n` vs `e+2n` detail is
  harmless by summation symmetry; verified carefully.)
- The `6^s` is **correct and necessary** if `ζ_{B₂}` is the Witten dimension zeta. For `B₂` with
  fundamental weights, `dim V_{a,b}=(a+1)(b+1)(a+b+2)(2a+b+3)/6`; setting `x=a+1,y=b+1` gives
  `dim=xy(x+y)(2x+y)/6`, so
  `ζ_{B₂}(s)=Σ_{a,b≥0}(dim V_{a,b})^{-s}=6^sΣ_{x,y≥1}[xy(x+y)(2x+y)]^{-s}=6^s A_all(s)`.
  The unshifted sum is `A_all`, NOT `ζ_{B₂}`. (So `A_all(2)=π^8/302400`, `ζ_{B₂}(2)=π^8/8400`.)
- Witten rationality applies to `ζ_{B₂}(2k)=Σ(dim V_λ)^{-2k}∈ℚπ^{8k}`. Since `ζ(8k)∈ℚπ^{8k}` and
  `6^{2k},1+2^{-4k}∈ℚ`, `Z_Δ(2k)∈ℚ`. **The implication as stated is valid** under this normalization.
- Exact values verified independently to 26–32 digits (mpmath `A_all`, M=350/160/60):

| s | computed `Z_Δ(s)` | claimed | diff |
|---|---|---|---|
| 2 | 0.0294117647058091 | 1/34 | −7.3e−14 (M=350 tail) |
| 4 | 0.000772938856609891250676331 | 1437/1859138 | −5.7e−26 |
| 6 | 0.0000214348665833292082489316 | 20757175/968383680827 | −3.1e−32 |

Also `36·A_all(2)=1.129587025720` vs `π^8/8400=1.129587025723`; direct shifted-dim sum gives same. ✔
- Residue: Euler–Maclaurin on `m>n`: with `t=n/m`, integral
  `∫x^{1-4s}dx·∫₀¹[t(1-t²)]^{-s}dt` has residue `(1/4)∫₀¹[t(1-t²)]^{-1/2}dt=Γ(1/4)²/(8√(2π))`
  for `A_all`. Then `Res Z_Δ=Res A_all/[(3/2)ζ(2)]=Γ(1/4)²/(2√2 π^{5/2})`; Tauberian factor
  `2Res` gives `Γ(1/4)²/(√2 π^{5/2})=0.53133995`. Direct counts reproduce
  `155,501,1618` at `X=10⁵,10⁶,10⁷`. ✔

## 6. Hecke angle twists — CONFIRMED; one explanation corrected

For `4|k`, the weighted primitive odd-norm Gaussian sum is
`C_k=4+8Σ_w cos(kθ(w))c(w)^{-s}`. Euler product:
`C_k=4L(s,ψ_k)(1-ψ_k(𝔭₂)2^{-s})/[(1-2^{-2s})ζ(2s)]`, `ψ_k(𝔭₂)=e^{iπk/4}`.
Solving gives the stated formula exactly. (Ramified factor is the `(1−e^{iπk/4}2^{-s})` term.) ✔
Independent runs (Euler product primes ≤10⁵; direct seeds `C=6·10⁵/1.5·10⁵`):

| twist | s | direct | formula | diff |
|---|---|---|---|---|
| k=4 | 2 | −0.014745702574 | −0.014745701952 | −6.2e−10 |
| k=4 | 3 | −0.002496815968 | −0.002496815968 | −6.7e−15 |
| k=8 | 2 | −0.035197429198 | −0.035197428818 | −3.8e−10 |
| k=8 | 3 | −0.006829155302 | −0.006829155302 | −3.1e−18 |

**Eisenstein k=6:** formula `Σ_{primitive z∈ℤ[ω]}e^{6iθ}N(z)^{-s}=6L(s,ψ_6)/ζ(2s)` is **correct**
(direct s=2 diff `6e−8`, s=3 diff `1.7e−12`). **But** the explanatory gotcha
"`e^{−iπk/6}=+1` for k=6" is false: the ramified prime `1−ω` has angle `−π/6`, so
`ψ_6(𝔭₃)=e^{−iπ}=-1`, and the code correctly uses local factor `(1+3^{-s})^{-1}`.
No extra factor is needed not because `ψ=+1` but because the primitive sum includes `v_𝔭∈{0,1}`,
so its local factor is `1+ψ_6(𝔭)3^{-s}=1−3^{-s}=(1-3^{-2s})/(1+3^{-s})`, matching `L/ζ(2s)`.
The formula and numerics are right; the prose sign is wrong.

## 7. Second moment — constant actually follows from Selberg–Delange

`Σ b(n)^2 n^{-s}=∏_{p≡1}(1+3p^{-s})/(1-p^{-s})=ζ(s)^2H(s)` with
`H(s)=∏_{p≡1}(1+2p^{-s}-3p^{-2s})∏_{p≡3}(1-p^{-s})²(1-2^{-s})²`.
Since `H(s)=(1-2^{-s})²L(s,χ₄)²A(s)` with `A(s)` absolutely convergent for `Re s>1/2`, `H` is
analytic near `s=1` and `H(1)≠0` (`L(1,χ₄)=π/4`). Selberg–Delange therefore gives rigorously
`Σ_{n≤X}a(n)² ~ (H(1)/4)X log X` (up to the harmless `n=1` convention).
Independently: `H(1)=0.08566529537`, `H(1)/4=0.02141632384` (agrees with "≈0.0857"; conditionally
computed partial product at 10⁶ =0.0856657). Moreover the two-term expansion
`H(1)/4 + [(2γ−1)H(1)+H′(1)]/(4log X)` with computed `H′(1)/H(1)=3.87076` predicts
`0.03078, 0.02766, 0.02736` at `X=10⁴,10⁶,2·10⁶`, matching the measured
`0.03093, 0.02765, 0.02736` to ~5 digits. So the slow "convergence from above" is exactly the
`1/log X` term, not a discrepancy in the constant. ✔

## 8. Experiments/README gotchas checklist

- `mpmath.dirichlet` residue indexing: **confirmed** — `[0,1,0,-1]` gives `L(1)=π/4`,
  `L(2)=Catalan=0.915965594...`; listed character lists are correct.
- Unit-ideal correction `−1/2` / `T=1+2Z`: **confirmed** (all formulas with `−1` inside `½` match
  direct sums; omitting it shifts by `1/2`).
- Eisenstein boundary `6·3^{-s}`: **confirmed** numerically and by the norm-3 orbit; the all-seeds vs
  Zimhoni distinction `(1+3^{-s})` is correct.
- Ramified cancellation `χ(𝔭)=±1`: **confirmed** (see D=−20 signs above; no missing local factor).
- Eisenstein `e^{−iπk/6}` sign: **incorrect as written**, see §6.
- "for `k` not divisible by 4 need a finite unit character": correct (unit invariance forces `4|k`
  for `(z/|z|)^k`; otherwise twist by a character of `μ₄`/`μ₆`).

## 9. Prioritized remaining doubts

1. **RH "iff" via poles is overstated.** `Z`'s denominator gives poles at `s=ρ/2` only if the
   numerator `ζ(s)L(s,χ₄)` does not cancel. "RH ⇔ all poles in the strip lie on `Re=1/4`" is not
   proved: RH ⇒ location, and a pole off `Re=1/4` ⇒ RH false, but the converse needs non-cancellation
   at every zero. Similarly "`P_K` shares poles at `ρ/2` for every `K`" is generic, not proven;
   numerator cancellation is not ruled out. The workspace usually says "modulo cancellations"; make
   that explicit everywhere (including README headline).
2. **Witten rationality is cited, not proved.** The algebra `ζ_{B₂}=6^sA_all` and exact values
   k=1,2,3 are solid, but `Z_Δ(2k)∈ℚ` rests on the standard Witten/Zagier rationality theorem for
   `Σ(dim V_λ)^{-2k}` (not reproved here). State the normalization (dimension zeta, not unshifted
   `A_all`) whenever citing it; there is no factor-6 error.
3. **Analytic inputs for the class-group theorem** (finiteness of `Cl`, unit group, entire-ness and
   nonvanishing at `1` of nontrivial class-group Hecke L-functions, and the analytic class number
   formula used for the residue) are standard but unproved here. Local Euler factors — the only
   genuinely delicate part — check out.
4. **Eisenstein k=6 gotcha sign** should be corrected in `experiments/README.md` and
   `results/eisenstein-and-class-number-bridges.md`; only k=6 was numerically checked for
   `ℚ(√−3)` (the derivation covers all `6|k`).
5. **Not independently audited:** character twists `Z_ψ`, the `d=2` cousin (spot-checked only via
   existing output), perimeter decomposition, the Lean/formalization claims, and the non-zeta
   sections (factoring/lattice/circuit results). These are outside this round's requested scope.
