# Round 14 — Selberg-zeta cancellation: exact divisor, proof, and numerical values

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round14_selberg.py`. **Output:**
`../experiments/output_round14_selberg.txt`. **Read first:**
`round13/{SUMMARY,quantum-bridge,scaled-zero-signal,growth-attack}.md`,
`round11/{close-the-gap,g2-theory}.md`.

## 0. Verdict in one box
1. **Exact divisor of standard `PSL(2,Z)\H` Selberg zeta.** For `Z_S(s)=det(1-L_s^2)`
1. (Mayer/Gauss-map transfer operator): in `Re s>0`, simple zero at `s=1`, zeros at `s=1/2±ir_j`
1. (Maass cusp forms), zeros at `s=ρ/2` for nontrivial zeros `ρ` of `ζ`, and a simple pole only at
1. `s=1/2`; `s=0` is a simple pole on the boundary. **Negative integers are zeros, not poles**;
1. poles are at `s=1/2-k` (`k≥0`). `s=1` is **not** canceled in the standard normalization.
2. **Unconditional cancellation theorem (given standard Selberg divisor).** No RH, simplicity of ζ
2. zeros, or non-cancellation of `A_B2(ρ/4)`, `A_G2(ρ/6)` is needed: `Z_Δ(s)Z_S(2s)` has exactly one
2. pole in `Re s>0`, simple at `1/3`, residue `Z_S(2/3)(-c'/3)`; `S_R(s)Z_S(3s)` has exactly one
2. pole, simple at `1/5`, residue `Z_S(3/5)Res_{1/5}S_R`. At `1/2,1/4,ρ/4` (resp. `1/3,1/6,ρ/6`)
2. pole/zero pairs cancel or leave a zero, never a pole. Simplicity/non-cancellation is needed only
2. for order/nonzero-value claims at scaled zeros.
3. **Numerics (Mayer determinant, stable to `N=60`).** `Z_S(2/3)=-5.8551078550233162±9e-15`,
3. `Z_S(3/5)=-12.823550472283024±3.2e-14`. Checks pass: zeros at `s=1`, at `ρ_1/2=1/4+7.06736257i`,
3. first Maass `1/2+9.533695i`; `εZ_S(1/2+ε)` has finite limit (simple pole).
4. **Residues.** `Res_{1/3}[Z_ΔZ_S(2s)]=+0.5805564918093370±1e-14`,
4. `Res_{1/5}[S_RZ_S(3s)]=+0.3176043500429796±3e-14`.
5. **Consequences.** Scaled zeros are determinant zeros of `L_{2s},L_{3s}`; `Z_S` removes the
5. `1/ζ(4s),1/ζ(6s)` poles by order-matching with those zeros. No new closed value identity for
5. `Z_Δ,S_R` and no closed-manifold spectral determinant formula follows; result is a structural
5. cancellation plus two residue identities in `Z_S(2/3),Z_S(3/5)`.

## 1. Exact Selberg divisor and conventions
For `X=PSL(2,Z)\H`, `Z_S(s)=∏_p∏_{k≥0}(1-N(p)^{-s-k})` (`Re s>1`), with standard meromorphic
continuation (Hejhal; Vignéras; Mayer):
- `s=1`: simple zero (**not** canceled). `s=1/2±ir_j` (`j≥1`): zeros of multiplicity equal to Maass
- eigenspace dimension (`λ_j=1/4+r_j²`). `s=ρ/2` (`ρ` nontrivial ζ zero): zero order equal to order
- of `ρ`; `Re=1/4` under RH.
- `s=1/2`: simple pole. `s=1/2-k` (`k≥1`): simple poles. `s=0`: simple pole on the boundary of `Re
- s>0`.
- Negative integers: **zeros**, not poles: `-6k-j` (`j=1,2,3,4,6`) order `2k+1`; `-6k-5` order
- `2k+3`.

In open `Re s>0` the only pole is `s=1/2`; zeros are `1`, `1/2±ir_j`, `ρ/2`. This corrects Round
13's "poles at `1/2` and negative integers": negative integers are trivial zeros. For a congruence
cover the analogous standard divisor applies; topological multiplicities depend on genus/cusps and
exceptional eigenvalues can add real zeros `s_j∈(0,1)` from `λ_j<1/4`.

**Scattering determinant.** `φ(s)=√πΓ(s-1/2)ζ(2s-1)/(Γ(s)ζ(2s))` is **finite** at `s=1/2`
(`φ(1/2)=-1`; the `Γ` pole is canceled by the `1/ζ(2s)` zero), and has poles at `ρ/2` (zeros of
`ζ(2s)`), `s=1`, and `s=1/2-k` (`k≥1`). The `Z_S` zeros at `ρ/2` match poles of `det φ`; the `Z_S`
pole at `1/2` is the topological cusp pole, not a `φ` pole.

**References.** Hejhal, LNM 548 (1976) and LNM 1001 (1983); Vignéras, Astérisque 61 (1979), 235–249;
Mayer, Bull. AMS 25 (1991), Thm 2 (`Z(s)=det(1-L_s)det(1+L_s)`, singularities `s_k=(1-k)/2`);
explicit `PSL(2,Z)` divisor in *On the Modulus of the Selberg Zeta-Functions in the Critical Strip*
(2015) and Wikipedia summary (`poles 1/2-N`, zeros at poles of `det φ`). Witten zetas: Zhai, Acta
Arith. 105 (2002), Lemma 5.2; Au, arXiv:2412.17196, Prop. 3.3/§11, Cor. 5.2/Ex. 5.5;
Bridges–Brindle–Bringmann–Franke, arXiv:2303.11864, Thm 5.14; Komori–Matsumoto–Tsumura,
arXiv:0907.0972; Essouabri (1997), Thm 3.

## 2. Rigorous cancellation theorem
Let
```
A_B2(s)=ξ_B2(s)=Σ_{m,n≥1}[mn(m+n)(m+2n)]^{-s},
Z_Δ(s)=A_B2(s)/[(1+2^{-2s})ζ(4s)],
A_G2(s)=ξ_G2(s)=Σ_{u,v≥1}[uv(u+v)(u+2v)(u+3v)(2u+3v)]^{-s},
S_R(s)=A_G2(s)/[(1+3^{-3s})ζ(6s)].
```
Published continuations (Zhai/Au/BBBF/KMT; Au for G2): `A_B2` has only simple poles `1/2,1/3` in `Re
s>0`, `A_G2` only `1/3,1/5`, with nonzero residues `c/2, -c'/3` (B2) and `9r_{1/3}/(2π²)`,
`r_{1/5}/[(1+3^{-3/5})ζ(6/5)]` (G2). The factors `1+2^{-2s}`, `1+3^{-3s}` vanish only on `Re s=0`
(`s=-iπ(2k+1)/(2ln2)`, `-iπ(2k+1)/(3ln3)`), so no poles in `Re s>0`; they are nonzero at `ρ/4,ρ/6`
since `0<Re ρ<1` gives `|2^{-ρ/2}|,|3^{-ρ/2}|<1`. Mordell–Tornheim representations add no further
positive poles.

**Theorem (PSL(2,Z) base surface).** Assume the standard Selberg divisor above and the positive pole
sets of `A_B2,A_G2`. Then in `Re s>0`:
```
Z_Δ(s)Z_S(2s): unique pole, simple at 1/3, Res_{1/3}=Z_S(2/3)(-c'/3);
S_R(s)Z_S(3s): unique pole, simple at 1/5,
  Res_{1/5}=Z_S(3/5) r_{1/5}/[(1+3^{-3/5})ζ(6/5)].
```
Proof by local bookkeeping:
1. **`s=1/2`, `s=1/4` (prod. 1).** At `1/2`, `Z_Δ` simple pole (`Res=c/2≠0`) meets simple zero of
1. `Z_S` at `1` (`2s=1`): finite product (nonzero for PSL(2,Z)), no pole. At `1/4`, simple pole of
1. `Z_S(2s)` meets simple zero of `Z_Δ` from `1/ζ(4s)~4s-1=4(s-1/4)`: finite product; zero if
1. `A_B2(1/4)=0`, never a pole.
2. **`s=ρ/4` (prod. 1).** `1/ζ(4s)` pole order `m_ρ` (order of zero `ρ`); `Z_S(2s)` zero order `m_ρ`
2. at `2s=ρ/2` (standard divisor equals pole order of `det φ`). Quotient `Z_S(2s)/ζ(4s)` is
2. holomorphic and nonzero at `ρ/4`; if `A_B2(ρ/4)=0` product has an extra zero. **No simplicity of
2. `ρ`, no `A_B2(ρ/4)≠0`, needed.**
3. **`s=1/3` (prod. 1).** `Z_Δ` simple pole `Res=-c'/3≠0`; `Z_S(2/3)` is finite nonzero since
3. `2/3>1/2` real and the only real zero in `Re s>1/2` is `s=1`; `Z_S(2s)` regular at `2s=2/3`.
3. Unique positive pole, simple.
4. **Maass zeros (prod. 1).** At `1/4±ir/2` (`2s=1/2±ir`), `Z_S(2s)=0`; `Z_Δ` analytic there
4. (positive poles only `1/2,1/3`): zeros, not poles.
5. **Product 2.** Identically: `s=1/3` simple `S_R` pole canceled by simple `Z_S(3s)` zero at
5. `3s=1`; `s=1/6` simple `S_R` zero from `1/ζ(6s)` canceled by simple `Z_S(3s)` pole at `3s=1/2`;
5. at `ρ/6`, order-`m_ρ` pole of `1/ζ(6s)` matches order-`m_ρ` zero at `3s=ρ/2`; at `1/5`, simple
5. `S_R` pole survives with `Z_S(3/5)` finite nonzero (`3/5>1/2`, `3/5≠1`); at `1/6±ir/3`, zeros not
5. poles.

**Conditional/unconditional.** With the standard Selberg divisor accepted, pole cancellation is
unconditional; no RH is used (RH only places `ρ/2` on `Re s=1/4`). Simplicity of ζ zeros and
`A_B2(ρ/4)≠0`, `A_G2(ρ/6)≠0` for all zeros are **not proved here** and are needed only for exact
nonzero values/orders at `ρ/4,ρ/6`, not for cancellation. Negative-plane cancellations are outside
scope.

## 3. Corrections to Round-13 `quantum-bridge.md`
- **Correct:** zeros of `Z_S` at `1`, `1/2±ir_j`, `ρ/2`; simple pole at `1/2`; `Z_S(2s)` zeros
- `ρ/4`, pole `1/4`; `Z_S(3s)` zeros `ρ/6`, pole `1/6`; residue reductions to `Z_S(2/3),Z_S(3/5)`.
- **Correction 1:** negative integers are **zeros** of `Z_S`, not poles; poles are `s=0` and `1/2-k`
- (`k≥0`), only `1/2` in `Re s>0`. Also `φ(1/2)=-1` is finite, so the `1/2` pole is topological.
- **Correction 2:** the `1/3` residue is `Z_S(2/3)(-c'/3)` with `c'=0.2974615529812602...`; Round 13
- wrote `Z_S(2/3)·C/3` ("C as in round 10"), ambiguous and wrong sign if `C=c`.
- **Correction 3:** "conditional on simplicity of listed zeros" is too strong; order matching alone
- cancels `ρ/4,ρ/6` poles. Simplicity and non-cancellation matter only for extra zero/value claims.

## 4. Numerical method: Mayer transfer-operator determinant
Mayer's identity on `D(1,3/2)`:
```
(L_s f)(z)=Σ_{n≥1}(z+n)^{-2s}f(1/(z+n)),
Z_S(s)=det(1-L_s^2)=det(1-L_s)det(1+L_s).
```
In basis `b_j(z)=(z-1)^j`, `w=z-1`, `L_s b_j(z)=Σ_n(-1)^j(n+w)^j(n+1+w)^{-(2s+j)}=Σ_{m=0}^j
binom(j,m)(-1)^m Σ_n(n+1+w)^{-(2s+j-m)}`. Expanding in `w`, using `Σ_{n≥1}(n+1)^{-(a+k)}=ζ(a+k)-1`
(`p=j-m`):
```
M_{k,j}(s)=Σ_{p=0}^j binom(j,p)(-1)^{j-p+k} binom(2s+p+k-1,k)[ζ(2s+p+k)-1].
```
Only `2N-1` zeta values per `s`. Truncating to `N×N` gives `det(I-M_N^2)`. Convergence `N=15,...,60`
at 55 digits is geometric: for `2/3`, errors at `N=40,50,60` are `~1.9e-11, ~1.9e-14, 8.8e-15`; for
`3/5`, `~3.2e-14` at `N=60` (max of `|Z_N-Z_{N-5}|` and second-difference estimate). Precision 55
digits is below these bars.

**Values (N=60, conservative error bars):**
```
Z_S(2/3) = -5.8551078550233161776  ± 8.8e-15
Z_S(3/5) = -12.8235504722830235460 ± 3.2e-14
```
Nearby (`N=50`, stability `<1e-12`): `Z_S(0.55)=-31.16510530`, `Z_S(0.6)=-12.82355047`,
`Z_S(0.7)=-4.21474622`, `Z_S(0.75)=-2.65451636`, `Z_S(0.8)=-1.68021585`, `Z_S(0.9)=-0.57518042`,
`Z_S(1.2)=0.53739999`, `Z_S(1.5)=0.82308381`, `Z_S(2)=0.9537995977872...`.

**Divisor checks:** `det(1-L_1^2)` at `s=1` is `4.4e-17` (N=50), while `Z_S(1-1e-6)/1e-6→4.25859`
(simple zero). At `s=ρ_1/2=0.25+7.067362570867i` (`γ_1=14.1347...`), `|Z_S|=2.3e-17` (N=45), offset
`|Z_S(s+1e-3)|=0.0021924885` (zero at `ρ/2`). At first Maass `s=1/2+i·9.53369526135` (`λ_1≈91.14`),
`|Z_S|=1.7e-12` (N=45), offset `0.02769088` (Maass zero; slower tail at `Re=1/2`). Pole at `1/2`:
`εZ_S(1/2+ε)=-1.880384...` (`ε=1e-3`) and `-1.816663...` (`ε=1e-2`), finite limit/simple pole. These
checks fix the normalization.

## 5. Residues of the cancellation products
Script constants:
```
c  = Γ(1/4)^2/(√2π^{5/2}) = 0.5313399499584218...,
c' = |ζ(1/3)|(1+2^{-1/3})/[(1+2^{-2/3})ζ(4/3)] = 0.2974615529812602...,
Res_{1/3}Z_Δ = -c'/3 = -0.0991538509937534...;
r_{1/3} = Γ(1/3)^3/(2^{8/3}3^{3/2}π) = 0.1854854457537176...,
Res_{1/3}S_R = 9r_{1/3}/(2π²) = 0.0845712221048698...,
r_{1/5} = (2^{-1/5}+18^{-1/5})ζ(1/5)/5 = -0.2101256907204727...,
Res_{1/5}S_R = r_{1/5}/[(1+3^{-3/5})ζ(6/5)] = -0.0247672710244681....
```
Hence
```
Res_{1/3}[Z_Δ(s)Z_S(2s)] = Z_S(2/3)(-c'/3) = +0.58055649180933696 ± 8.7e-16;
Res_{1/5}[S_R(s)Z_S(3s)] = Z_S(3/5)Res_{1/5}S_R = +0.31760435004297963 ± 7.9e-16.
```
Both `Z_S` values and both primary residues are negative, so both product residues are positive;
values stable to ~13 digits. These are the first direct numerical evaluations of the two product
residues.

## 6. Consequences and open items
1. **Transfer-operator reading.** `Z_S(2s)=det(1-L_{2s}^2)` vanishes at `s=ρ/4` exactly where
1. `L_{2s}` has eigenvalue `±1`; `Z_S(3s)` vanishes at `s=ρ/6` where `L_{3s}` has eigenvalue `±1`.
1. Scaled zeros are precisely classical Gauss-map determinant zeros canceling the `1/ζ(4s),1/ζ(6s)`
1. poles of `Z_Δ,S_R`. This is not a finite quantum graph or Laplace spectrum claim.
2. **What is gained.** `Z_ΔZ_S(2s)=A_B2 det(1-L_{2s}^2)/[(1+2^{-2s})ζ(4s)]` and `S_RZ_S(3s)=A_G2
2. det(1-L_{3s}^2)/[(1+3^{-3s})ζ(6s)]` are meromorphic with positive divisor: one simple pole plus
2. zeros (including Maass zeros at `1/4±ir/2`, `1/6±ir/3`). No new closed value identity for
2. `Z_Δ,S_R` at regular points and no closed form for `Z_S(2/3),Z_S(3/5)` follows; the products'
2. residues are known pole residues times these new Selberg constants.
3. **No spectral determinant formula for the Witten zeta itself.** The product is a determinant
3. times the Witten factor `A/[ζ]`, not a single pure determinant; the Round-13 Laplace pole-lattice
3. obstruction remains.
4. **Still open/honest scope.** Simplicity of ζ zeros; non-cancellation `A_B2(ρ/4)≠0`, `A_G2(ρ/6)≠0`
4. for all zeros (Round 13 tested only 8 B2 zeros); values at `ρ/4,ρ/6`; congruence-cover versions
4. require their standard divisor/scattering determinant (exceptional eigenvalues/extra cusps alter
4. topological multiplicities); `(L*)` is untouched.

## 7. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round14_selberg.py > output_round14_selberg.txt
```
Runtime ≈49 s at 55-digit precision; the script prints `N`-convergence, divisor checks, nearby
values, exact constants, and both residues. All new files are under `~/newmath`; `~/lean` was never
modified.
