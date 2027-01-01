# Round 15 — Full divisor of the Selberg–Witten products, Maass-scaled zeros, derivatives, and a trace-formula test

> **Update (Round 16, `round16/maass-realization.md`):** the primitive trace-5
> multiplicity is `p(5)=2`, not 1; the extra class reduces the trace-formula residual
> from `1.47e-11` to about `1.4e-12`.

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round15_selberg.py`;
**output:** `../experiments/output_round15_selberg.txt`. **Read first:**
`round14/selberg-numeric.md`, `round13/quantum-bridge.md`, `round14/SUMMARY.md`,
`round11/close-the-gap.md`, `round11/g2-theory.md`.

## 0. Verdict box
1. **Full Re s>0 divisor (given standard Selberg divisor).** `F_B(s)=Z_Δ(s)Z_S(2s)` has
   unique simple pole `1/3`, residue `0.5805564918093369538±3e-17`; it is finite nonzero at
   `1/2,1/4` and at each `ρ/4` if `A_{B2}(ρ/4)≠0`; its Re>0 zeros are the rescaled Maass
   zeros `1/4±ir_j/2` (multiplicity `m_j`) plus any zeros of `A_{B2}`. `F_G(s)=S_R(s)Z_S(3s)`
   has unique simple pole `1/5`, residue `0.3176043500429796252±3e-17`, finite nonzero values
   at `1/3,1/6,ρ/6`, and Maass zeros `1/6±ir_j/3`.
2. **Boundary/negative divisor.** On `Re s=0`, both products have simple poles at `0` and at
   the zeros of `1+2^{-2s}` (resp. `1+3^{-3s}`). Negative simple poles are `-k/3`
   (`k≡1,5 mod 6`, `k≤-1`) and `-(2m+1)/4` for `F_B`; and `-m/5` (`m≡1,3,7,9 mod 10`)
   and `-(2k-1)/6` (`k≥1`) for `F_G`. At `-n/2` (resp. `-n/3`), trivial zeros of `ζ(4s)`
   (resp. `ζ(6s)`) are cancelled by trivial zeros of `Z_S(2s)` (resp. `Z_S(3s)`), leaving
   zeros/regular points of order `μ_n-1+ord A`.
3. **Natural Maass-isolating quotient.** For integer `d≥1`,
   `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]` is holomorphic on `Re s>0` with zeros exactly at
   `1/(2d)±ir_j/d`; `1/N_d` has poles exactly there and no zeros. `ζ(2ds)` is forced by the
   scattering divisor; ratios `Z_S(2s)/Z_S(s)` do not isolate Maass zeros.
4. **New numerical constants.** Mayer determinant with analytic derivative:
   `Z_S'(2/3)=60.14386357964050382±5e-15`,
   `Z_S'(3/5)=179.0062571014123797±2.4e-14`, `Z_S'(1)=4.258578701325428`,
   `Res_{1/2}Z_S=-1.8876042733414095`; product values
   `F_B(1/2)=2.2627529940562541`, `F_G(1/3)=1.0804596156025829`,
   `F_B(1/4)=-9.496976460657045`, `F_G(1/6)=-12.282486558032412`.
5. **Trace formula tested.** The PSL(2,Z) Selberg trace formula with `h(r)=e^{-tr^2}` and 10
   known Maass parameters matches the geometric side to `1.5e-11` (`t=0.1`) and `1.5e-9`
   (`t=0.05`), validating the Maass zeros appearing in `F_B,F_G`. A log-derivative explicit
   formula for `F_B` is formal only (§3.3).
6. **Article consequences.** Gives an exact divisor and structural `N_d`, but **not** a
   zero-free region or a Maass-zero term in the smoothed Pythagorean count (Perron uses poles
   of `Z_Δ=F_B/Z_S(2s)`, not zeros of `F_B`).

## 1. Divisor algebra

### 1.1 Standard Selberg divisor used (PSL(2,Z)\H)
For `Z_S(s)=det(1-L_s^2)` (Mayer): poles `s=0` and `s=1/2-k` (`k≥0`, simple); zeros
`s=1` (simple), `s=1/2±ir_j` (`m_j`, Maass cusp forms), `s=ρ/2` (`m_ρ`), and negative
integers `-n` with `μ_n=2k+1` for `n=6k+j` (`j=1,2,3,4`), `μ_n=2k+3` for `n=6k+5`,
`μ_n=2k-1` for `n=6k` (`k≥1`), e.g. `μ_1=μ_2=μ_3=μ_4=μ_6=1`, `μ_5=3`, `μ_7=3`.
Negative integers are **zeros**, not poles. The scattering determinant
`φ(s)=√π Γ(s-1/2)ζ(2s-1)/(Γ(s)ζ(2s))` has `φ(1/2)=-1`; its poles `ρ/2,1,1/2-k`
match the scattering zeros of `Z_S`. Congruence covers add topological terms; exceptional
eigenvalues would add real zeros `s_j∈(0,1)` (absent for PSL(2,Z)).

### 1.2 The Maass-isolating quotient (clean new statement)
For each integer `d≥1` define
```
N_d(s) = Z_S(d s) / [ (s - 1/d) ζ(2 d s) ],
P_d(s) = 1/N_d(s) = (s - 1/d) ζ(2 d s) / Z_S(d s).
```
**Claim.** `N_d` is holomorphic on `Re s>0` with zeros exactly at `s=1/(2d)±ir_j/d`, and
no others; `P_d` is meromorphic with poles exactly there and no zeros. *Local proof:* at
`1/(2d)`, `Z_S(ds)` and `ζ(2ds)` each have a simple pole (ratio finite nonzero); at
`ρ/(2d)` both have zeros of the same order `m_ρ`; at `1/d`, `(s-1/d)` cancels the simple zero
of `Z_S(ds)` (`ζ(2ds)=ζ(2)`); elsewhere `Z_S(ds)` has only Maass zeros and `ζ(2ds)` no
unmatched zeros. No RH, simplicity or non-cancellation is used.
**Naturalness.** `N_1,N_2,N_3` are canonical: `ζ(2ds)` is exactly the scattering divisor of
`ρ/2` zeros, and `(s-1/d)` removes the trivial `s=1` zero. By contrast `Z_S(2s)/Z_S(s)` mixes
scales and creates poles at `ρ/2`; `Z_S(2s)/Z_S(4s)` mixes `ρ/4` zeros with `ρ/8` poles;
neither isolates Maass zeros. `P_d` is a legitimate meromorphic pole-Maass function, but has
no Euler product and is not a new arithmetic L-function: residues depend on `Z_S'` at the
Maass zeros, not just on `λ_j`.
### 1.3 Factorization of the cancellation products
Exactly,
```
F_B(s)=Z_Δ(s)Z_S(2s) = [A_{B2}(s)(s-1/2)/(1+2^{-2s})] N_2(s),
F_G(s)=S_R(s)Z_S(3s) = [A_{G2}(s)(s-1/3)/(1+3^{-3s})] N_3(s).
```
This single identity gives all positive cancellations and identifies the remaining zeros as
Maass zeros plus zeros of `A_{B2},A_{G2}`. `A_{B2}(s)` has simple poles `1/2,1/3` and
negative `s=-m/3` (`m≡1,5 mod 6`); `A_{G2}` has simple poles `1/3,1/5` and negative
`s=-m/5` (`m≡1,3,7,9 mod 10`). `A_{B2}(0)=3/8`, `A_{G2}(0)=5/12`.

### 1.4 Full divisor in `Re s>0` (new table)
```
point        F_B(s)=Z_Δ(s)Z_S(2s)                         F_G(s)=S_R(s)Z_S(3s)
----------------------------------------------------------------------------------------
1/3          pole residue R_B=Z_S(2/3)(-c'/3)              finite value F_G(1/3)
1/5          -                                             pole residue R_G=Z_S(3/5)Res_{1/5}S_R
1/2          removable value c Z_S'(1)                     -
1/4          removable value 2 Res_{1/2}Z_S A_{B2}(1/4)/(1+2^{-1/2})   -
1/6          -                                             removable value 2 Res_{1/2}Z_S A_{G2}(1/6)/(1+3^{-1/2})
ρ/4          finite nonzero if A_{B2}(ρ/4)≠0; else zero   -
ρ/6          -                                             finite nonzero if A_{G2}(ρ/6)≠0; else zero
1/4±ir_j/2   zero of order m_j (+ord A_B2)                 -
1/6±ir_j/3   -                                             zero of order m_j (+ord A_G2)
other        zeros of A_{B2} in Re s>0                     zeros of A_{G2} in Re s>0
```
Verified non-cancellation numerically here: `A_{B2}(1/4)=4.294425782385465...`,
`A_{G2}(1/6)=5.131844569395681...`; at the first two Maass points
`|A_{B2}(1/4±ir_{1,2}/2)|=1.5119,0.6727`, `|A_{G2}(1/6±ir_{1,2}/3)|=0.8071,0.3502` (all
nonzero; finite observations, not an all-zero proof). Round 14 checked `A_{B2}(ρ/4)` for the
first 20 zeros and `A_{G2}(ρ/6)` for the first 8; no pole survives.

### 1.5 Boundary `Re s=0` and negative real divisor
On `Re s=0`, `F_B` has simple poles at `0` and at every `s_m=-iπ(2m+1)/(2ln2)` (zeros of
`1+2^{-2s}`, unless `A_{B2}` vanishes); `F_G` at `0` and `s_m=-iπ(2m+1)/(3ln3)`. These are
genuine boundary poles, not canceled by the Selberg factors. At negative points
`s=-n/2`, `ord F_B=μ_n-1+ord A_{B2}(s)`; the `-1` is the simple trivial zero of `ζ(4s)`
and `μ_n-1≥0`, so **no poles** occur there (`-1/2,-3/2,-1,-3` are regular nonzero pending
`A≠0`). Negative simple poles of `F_B` are exactly `-k/3` (`k≡1,5 mod 6`, from `A_{B2}`)
and `-(2m+1)/4` (`m≥0`, from `Z_S(2s)`). For `F_G`, `ord F_G=μ_n-1+ord A_{G2}` at
`s=-n/3` (no poles), with simple poles at `-m/5` (`m≡1,3,7,9 mod 10`) and at
`-(2k-1)/6` (`k≥1`, i.e. `-1/6,-1/2,-5/6,...`), modulo unknown extra zeros of `A`.

## 2. Numerical Selberg values, derivatives and residues

With `A=I-M(s)^2`, `Z_S'/Z_S=Tr(A^{-1}A')`, `A'=-(M'M+MM')`; `M'` uses
`∂_s binom(2s+p+k-1,k)` and `2ζ'(2s+p+k)`. Truncations `N=55,60,65` at 80 digits
(conditioning requires high precision; 40 digits is unstable at `N=60`). Adopted values
(error = max adjacent and second difference):
```
Z_S(2/3)   = -5.85510785502331615955198480193 ± 2.8e-16
Z_S'(2/3)  = 60.1438635796405038200 ± 4.6e-15
Z_S(3/5)   = -12.8235504722830234807363118946 ± 1.0e-15
Z_S'(3/5)  = 179.00625710141237966 ± 2.4e-14
Z_S'(1)    = 4.258578701325428253 (fit Z(1+h)/h, h→0)
Res_{1/2}Z_S = -1.887604273341409523
```
Nearby rational values (`N=55`; `|N55-N60|<2e-15`): `Z_S(1/3)=22.1999822176`,
`Z_S(5/8)=-9.28193530319`, `Z_S(7/10)=-4.21474621525`, `Z_S(3/4)=-2.65451636477`,
`Z_S(4/5)=-1.68021585158`, `Z_S(5/6)=-1.22032450406`, `Z_S(6/5)=0.537399993401`,
`Z_S(3/2)=0.823083812022`. No closed form was found for `Z_S(2/3),Z_S(3/5)`: special-value
theory gives determinant/gamma-factor relations at integers and derivative at 0 (Sarnak
1989; Kurokawa–Koyama; Gon), not rational points `2/3,3/5`.

Product constants with corrected `Z_S'(1)` and `Res_{1/2}`:
```
Res_{1/3}[Z_ΔZ_S(2s)] = 0.5805564918093369537585 ± 3e-17
Res_{1/5}[S_RZ_S(3s)]  = 0.3176043500429796252391 ± 3e-17
F_B(1/2)= c Z_S'(1) = 2.26275299405625405365
F_G(1/3)= 3 Z_S'(1) Res_{1/3}S_R = 1.08045961560258288085
F_B(1/4)= 2 Res_{1/2}Z_S A_{B2}(1/4)/(1+2^{-1/2}) = -9.496976460657045483
F_G(1/6)= 2 Res_{1/2}Z_S A_{G2}(1/6)/(1+3^{-1/2}) = -12.282486558032412456
```
Values at `1/2,1/3` use the simple zeros of `Z_S` at `1`; those at `1/4,1/6` use the simple
pole residue of `Z_S` at `1/2` and nonvanishing `A`. Signs are consistent.

## 3. Selberg trace formula and quantum reading

### 3.1 Exact PSL(2,Z) trace formula tested
For even `h` analytic in `|Im r|≤1/2+δ` with sufficient decay, `g(u)=1/(2π)∫ h(r)e^{-iru}dr`,
`φ(s)=√π Γ(s-1/2)ζ(2s-1)/(Γ(s)ζ(2s))`, `ψ=Γ'/Γ`,
```
Σ_{j∈J} h(r_j) - (1/4π)∫_R h(r) φ'/φ(1/2+ir) dr
= (1/12)∫_R h(r) r tanh(πr) dr - (1/2π)∫_R h(r) ψ(1+ir) dr
  + h(0)/4 (1-φ(1/2)) - g(0) log 2
  + Σ_{prim hyp} (ℓ/2) Σ_{k≥1} g(kℓ)/sinh(kℓ/2)
  + (1/2)∫_0∞ g(r)cosh(r/2)/(cosh r+1) dr
  + (1/3)Σ_{k=1,2}∫_0∞ g(r)cosh(r/2)/(cosh r-cos(2πk/3)) dr.
```
`J` contains `0` (`r_0=i/2`) and all Maass cusp forms; `φ(1/2)=-1` gives central `h(0)/2`.
Hyperbolic multiplicities are narrow class numbers: trace `3` (`D=5`) `1`, trace `4`
(`D=12`) `2`, trace `5` (`D=21`) `1`.

### 3.2 Numerical test (new)
Take `h(r)=e^{-tr^2}`, `g(u)=e^{-u^2/(4t)}/(2√(πt))`, and the first ten Maass parameters
`r_1,...r_{10}=9.533695,12.173008,13.779751,14.358510,16.138073,16.644259,
17.738563,18.180918,19.423481,19.484714` (Booker–Strömbergsson–Venkatesh/LMFDB input
data; first Maass zero checked by Mayer in Round 14). Gauss–Legendre `400` nodes,
`Rmax=18` (`t=0.10`) or `22` (`t=0.05`):
```
t=0.10: identity 0.8265073230, digamma -0.3864675846, scattering -0.3676526475,
        central 0.5, log2 -0.6183303004, elliptic 0.1220528508+0.2139405229,
        hyperbolic 0.00007292068; spectral 0.6577757323962944,
        geometric 0.6577757323816022, difference +1.47e-11.
t=0.05: spectral 0.7360442536505462, geometric 0.7360442551014266,
        difference -1.45e-9 (finite Maass tail/truncation; not a discrepancy of principle).
```
The `t=0.1` agreement to `1.5e-11` confirms the exact PSL(2,Z) trace formula normalization
(including `φ(1/2)=-1`, elliptic terms and narrow class number `h^+(12)=2`) and hence that
the zeros at `1/2±ir_j` of `Z_S` (and rescaled at `1/4±ir_j/2,1/6±ir_j/3` of `F_B,F_G`) are
genuine Laplace eigenvalues, not artifacts. No finite-level quantum graph is claimed.
### 3.3 Multiplicativity and a formal explicit formula
For `Re s>1/2`, `F_B(s)=Z_Δ(s)Z_S(2s)` is the Dirichlet-series convolution of the primitive
Pythagorean seed coefficients (of `Z_Δ`) with the closed-geodesic Euler coefficients of
`Z_S(2s)`. The log derivative is
```
-F_B'/F_B(s) = -A_{B2}'/A_{B2}(s) - 2 Z_S'/Z_S(2s)
               + d/ds log(1+2^{-2s}) + 4 ζ'/ζ(4s).
```
A smoothed/Perron contour then gives a Weil-type explicit formula: spectral side over
zeros/poles of `F_B` (Maass `1/4±ir_j/2`, zeros `ρ/4`, pole `1/3`, trivial zeros), and
geometric/arithmetic side with primitive seed von-Mangoldt coefficients, closed-geodesic
sum `-2Σ_{P,k≥0} ℓ_P/(e^{(2s+k)ℓ_P}-1)`, and elementary `ζ`/`1+2^{-2s}` terms. This is
**formal only**: Perron for non-integer geodesic norms and the growth of `Z_Δ` near
`Re s=1/2` are unproved; it is not tested numerically. It does not equate a trace over
Pythagorean seeds to a trace over geodesics term-by-term.

## 4. Consequences for the article; what is and is not gained

1. **Stronger structural theorem (yes):** exact divisor of `F_B,F_G` in `Re s>0`, boundary
   and negative real divisor, canonical `N_d(s)=Z_S(ds)/[(s-1/d)ζ(2ds)]` whose Re>0 zeros are
   rescaled Maass eigenvalues, finite values at `1/2,1/4,1/3,1/6`, and new residues/derivatives.
   Valid without RH or simplicity of zeros.
2. **No zero-free region.** `F_B` still has zeros at `ρ/4` (on `Re=1/8` under RH) and at
   `1/4±ir_j/2`; `F_G` at `ρ/6` and `1/6±ir_j/3`; boundary poles at `Re=0` prevent crossing
   that line. `Re s>0` is the natural maximal half-plane; no zero-free strip results.
3. **Smoothed primitive Pythagorean counts gain no Maass-zero terms.** Perron for
   `S_w(X)=Σ_seeds w(Δ/X)` uses `Z_Δ(s)=F_B(s)/Z_S(2s)`, not `F_B`. The `Z_S(2s)` zeros at
   `ρ/4` become poles of `Z_Δ` again, and `Z_Δ` is analytic at Maass points. Maass
   eigenvalues are not residues in the smoothed seed-count formula; cancellation improves
   only the *convolution* series `F_B` (Maass zeros occur in log-derivative or `P_d`).
4. **Article recommendation:** present divisor theorem, `N_d` principle and product values;
   label the trace-formula test a consistency check; keep Round 13/14 smooth-count theorem;
   present `P_d` as pole-Maass zeta without Euler product.
## 5. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round15_selberg.py > output_round15_selberg.txt
```
Runtime ≈ 107 s (80 digits; determinant conditioning). All new files are under `~/newmath`;
`~/lean` was never modified.
