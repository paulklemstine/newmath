# Round 13 — Quantum/spectral bridges for the B₂/G₂ Witten zetas and rational-scale zeros
> **Correction (Round 14, `round14/selberg-numeric.md`):** for the modular-surface Selberg
> zeta, negative integers are **trivial zeros**, not poles; the only pole in `Re s>0` is
> `s=1/2` (with `φ(1/2)=-1` finite). The cancellation theorem
> `Z_Δ(s)Z_S(2s)` / `S_R(s)Z_S(3s)` has only poles `1/3` / `1/5` in `Re s>0` holds
> **without** simplicity or non-cancellation hypotheses; the residue at `1/3` is
> `Z_S(2/3)(-c'/3)` (sign/constant as in Round 14). Numerical values are now computed in
> Round 14: `Z_S(2/3)=-5.8551078550233162±9e-15`, `Z_S(3/5)=-12.823550472283024±3.2e-14`.

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round13_quantum.py`.
**Output:** `../experiments/output_round13_quantum.txt`.
**Read first:** `round11/g2-theory.md`, `round11/scaled-zeros-theorem.md`,
`round10/witten-contour-proof.md`, `round10/eisenstein-witten.md`,
`round10/unified-framework.md`, `round9/witten-so5.md`,
`results/area-witten-and-general-proof.md`, `results/eisenstein-and-class-number-bridges.md`.
Catalog inspected read-only: `Physics/QuantumGroupDeterminant.lean`,
`Physics/QuantumSL2Braiding.lean`, `Physics/QuantumCasimirRT.lean`,
`NumberTheory/Zeta.lean`, `NumberTheory/SpectralZeta.lean`,
`Applications/NahmSums/{Discriminant,DiscriminantSet,QPochhammer}.lean`,
`Algebra/WittenZetaLeadingResidue.lean`, `Speculative/NumberTheory/ZetaQuantumGroup.lean`,
`Bridges/RuelleTransferSemantics.lean`, `Applications/SelbergCensus/*`.

## 0. Verdict in one box
1. **Chern–Simons / quantum groups.** `ζ_{B₂}(s)` and `ζ_{G₂}(s)` are exactly the
   representation-dimension sums of `Spin(5)≅Sp(4)` and `G₂`. The known q-deformed
   Chern–Simons Witten zeta `ζ_G(s;q₀)=Σ_{R∈I_K}(dim_q R)^{-s}` satisfies
   `lim_{K→∞}ζ_G(s;q₀)=|Z_G| ζ_G(s)` (arXiv:2410.01492). We tested this for `Spin(5)`
   (`|Z|=2`) and `G₂` (`|Z|=1`) at `s=2,4`; ratios approach 1 as `K` grows. This gives
   exact, falsifiable formulas for `Z_Δ(2k)` and `S_R(2k)` as normalised large-level limits
   of quantum-dimension sums (Chern–Simons Rényi-entropy data). The identity is known;
   its application to `Z_Δ,S_R` is new packaging.
2. **Spectral zeta / Laplacian.** The abstract operator `A e_λ = dim(V_λ) e_λ` has
   spectral zeta `ξ_G`. Its zeta-determinants are explicit:
   `det_ζ A_{B₂}=2^{1/4}(2π)^{-3/2}`, `det_ζ A_{G₂}=√6(2π)^{-5/2}` (plus scaled
   `ζ_G` versions). But **no closed-manifold Laplace–Beltrami operator** can have
   spectral zeta `ξ_{B₂}` or `ξ_{G₂}`: positive poles `{1/2,1/3}` and `{1/3,1/5}`
   violate the Laplace pole lattice `d/2−k` (spacing 1). This is a clean obstruction.
3. **Scaled zeros as Selberg resonances.** The modular-surface Selberg zeta `Z_S(s)`
   has zeros at `s=ρ/2` (nontrivial zeros of `ζ`), so `Z_S(2s)` vanishes at `ρ/4` and
   `Z_S(3s)` at `ρ/6`. Thus the scaled-zero poles of `Z_Δ` and `S_R` are exactly
   determinant zeros of the Gauss-map transfer operator at doubled/tripled argument.
   A new exact cancellation statement follows: `Z_Δ(s)Z_S(2s)` has only the simple pole
   `s=1/3` in `Re s>0`, and `S_R(s)Z_S(3s)` has only the simple pole `s=1/5`.
4. **Nahm sums.** The catalog has only rank-4 discriminant/q-Pochhammer files
   (`{8,12,16}`), no B₂/G₂ Nahm data and no q-series evaluator. No concrete overlap or
   new identity was found; honest negative.
5. **Novelty.** Witten zeta, Witten's 2d-YM volume formula, Selberg zero locations,
   scattering determinant, and the q-deformed limit are classical/known. New packaging:
   the explicit rational values as normalized quantum-dimension limits, exact spectral
   determinants and values at 0, the Laplace obstruction, and the Selberg-zeta
   cancellation theorem for the primitive Witten zetas.

## 1. Witten / Chern–Simons / WZW interpretation
### 1.1 Exact representation sums and values
With shifted dominant weights `m,n≥1` (resp. `u,v≥1`), the Weyl dimension formulas are
```
dim_{Spin(5)} V = mn(m+n)(m+2n)/6,
dim_{G₂} V      = uv(u+v)(u+2v)(u+3v)(2u+3v)/120,
```
so `ξ_{B₂}=A_{B₂}` and `ξ_{G₂}=A_{G₂}` are the Witten zeta functions
`ζ_G(s)=Σ_λ dim(V_λ)^{-s}` with `ζ_{B₂}=6^s ξ_{B₂}`, `ζ_{G₂}=120^s ξ_{G₂}`.
Using the exact `Z_Δ(2k),S_R(2k)` of rounds 5/11 and
`Z_Δ=ξ_{B₂}/[(1+2^{-2s})ζ(4s)]`, `S_R=ξ_{G₂}/[(1+3^{-3s})ζ(6s)]`, the script obtains:
| `k` | `ζ_{B₂}(2k)/π^{8k}` | `ζ_{G₂}(2k)/π^{12k}` | `Z_Δ(2k)` | `S_R(2k)` |
|---:|---|---|---|---|
| 1 | `1/8400` | `460/413756343` | `1/34` | `115/1614176` |
| 2 | `479/42882840000` | `130650448/111561626244564761265` | `1437/1859138` | `155147407/32157134143800832` |
| 3 | `830287/709072845304824000` | `7160389116760398976/5653641816809442152955684794258337447` | `20757175/968383680827` | `1398513499367265425/4175902883662659256341124206592` |
Numerically `ζ_{B₂}(2)=1.1295870257…`, `ζ_{G₂}(2)=1.0275705272…`.
Witten's original interpretation is 2d Yang–Mills on a genus-`g` surface: at `q=1` the
partition function is `Σ_λ dim(V_λ)^{2-2g}`, the symplectic volume of the moduli space
of flat `G`-connections, so `ζ_G(2k)` (`g=k+1`) is a moduli-space volume. Our `Z_Δ(2k)`
and `S_R(2k)` are explicit rational factors of these volumes.

**Chern–Simons / WZW.** In 3d Chern–Simons at level `K`, the quantum group
`U_q(g)` at `q₀=e^{2πi/(K+h∨)}` has integrable representations `I_K` and quantum
dimensions `dim_q R = ∏_{α>0} [⟨λ+ρ,α∨⟩]_q/[⟨ρ,α∨⟩]_q`. The q-deformed Witten zeta
`ζ_G(s;q₀)=Σ_{R∈I_K}(dim_q R)^{-s}` is a finite sum of inverse powers of quantum
dimensions; it controls Rényi entropies of multi-boundary Chern–Simons states
(arXiv:2410.01492, eqs. (3.5),(4.14)). Its large-level limit is
```
lim_{K→∞} ζ_G(s;q₀) = |Z_G| ζ_G(s)    (Re s ≥ 2),
```
the factor `|Z_G|` being the number of abelian anyons/center orbits (`|Z_{Spin(5)}|=2`,
`|Z_{G₂}|=1`). We verified this directly from the paper's modular `S_{0R}` formulas:
```
K:      10        20        40        80        160
qW_B2(2)/(2ζ_B2(2)): 1.04922  1.01222  1.00307  1.000787  1.000201
qW_G2(2)/ζ_G2(2):     1.01684  1.00373  1.00101  1.000270  1.000071
K:      10        20        40        80
qW_B2(4)/(2ζ_B2(4)): 1.002585 1.000689 1.000187 1.000049
qW_G2(4)/ζ_G2(4):     1.000370 1.000097 1.000027 1.000007
```
Consequently the exact testable identities are
```
Z_Δ(2k) = lim_{K→∞} ζ_{B₂}(2k;q₀) / [ 2 · 6^{2k} (1+2^{-4k}) ζ(8k) ],
S_R(2k) = lim_{K→∞} ζ_{G₂}(2k;q₀) / [ 120^{2k} (1+3^{-6k}) ζ(12k) ].
```
**Honesty on Seifert/Poincaré sphere.** The `SU(2)` WRT invariant of `Σ(2,3,5)` is the
Lawrence–Zagier q-series/mock-theta object, not a Witten zeta. General Seifert WRT
invariants are finite sums over dominant weights/quantum dimensions; the classical
Witten zeta is the `K→∞` limit, not the finite-`K` invariant. No exact equality between
`S_R`/`Z_Δ` and a finite-level WRT invariant was found.

## 2. Spectral zeta, Laplacian, determinants, obstruction
Define the abstract diagonal operator on `ℓ²(P⁺)` by `A e_λ = dim(V_λ)e_λ`
(multiplicity 1). Its spectral zeta is `ξ_G(s)=Tr A^{-s}`. Using the values at 0
(Au; Rutard, arXiv:2312.04725; Au–Onodera):
```
ξ_{B₂}(0)=3/8,   ξ'_{B₂}(0)=(3/2)ln(2π)−(1/4)ln2,
ξ_{G₂}(0)=5/12,  ξ'_{G₂}(0)=(5/2)ln(2π)−(1/2)ln2−(1/2)ln3.
```
Hence the zeta-regularized determinants `det_ζ = exp(−ζ'(0))` are
```
det_ζ A_{B₂} = 2^{1/4}/(2π)^{3/2} = 0.0755070836…,
det_ζ A_{G₂} = √6/(2π)^{5/2}      = 0.0247528924…,
det_ζ ζ_{B₂} = 2^{-1/8}3^{-3/8}/(2π)^{3/2} = 0.0385639026…,
det_ζ ζ_{G₂} = 2^{-3/4}3^{1/12}5^{-5/12}/(2π)^{5/2} = 0.0033674444….
```
For our rational combinations the script also gives (new explicit value)
```
S_R(0)=−5/12,  S_R'(0)=½ln2−⅛ln3 = 0.2092470542…,
Z_Δ(0)=−3/8,   Z_Δ'(0)=−(ln2)/8 = −0.0866433976….
```
**Obstruction.** A Laplace–Beltrami operator on a closed `d`-manifold has spectral-zeta
poles at `s=d/2−k` (`k=0,1,2,…`), spacing 1, rightmost pole `d/2`. `ξ_{B₂}` has positive
poles `1/2,1/3` (spacing `1/6`); `ξ_{G₂}` has `1/3,1/5` (spacing `2/15`). For `B₂`,
`d=1` is forced but the next pole would be `−1/2`, not `1/3`; for `G₂`, `d=2/3` is not
an integer. Equivalently the effective Weyl dimensions are `2r/N=1` (`B₂`) and `2/3`
(`G₂`), fractional. The flag-manifold `SU(3)/T²` Laplacian has quadratic Casimir
eigenvalues, not the quartic/sextic dimension products, so no eigenvalue match either.
Witten zeta is a height zeta of the flag variety, not a Laplacian spectral zeta.

## 3. Scaled zeros as Selberg-zeta resonances (concrete model)
Let `Z_S(s)` be the Selberg zeta of the modular surface `PSL(2,Z)\H`. Standard facts:
`Z_S` has zeros at `s=1` (eigenvalue 0), at `s=1/2±ir_j` (Maass cusp forms), and at
`s=ρ/2` for nontrivial zeros `ρ` of `ζ`; it has a simple pole at `s=1/2` (and poles at
`1/2−N`). The scattering determinant
```
φ(s)=√π Γ(s−1/2)ζ(2s−1)/(Γ(s)ζ(2s))
```
has poles at `s=ρ/2`, and `Z_S(s)=det(1−L_s)det(1+L_s)` for the Gauss-map transfer
operator `L_s` (Mayer). Hence `Z_S(2s)` has zeros at `s=ρ/4` and a pole at `s=1/4`;
`Z_S(3s)` has zeros at `s=ρ/6` and a pole at `s=1/6`.

**Theorem candidate (exact divisor identity, conditional only on the standard Selberg
divisor and simplicity of the listed zeros).** In `Re s>0`:
- `Z_Δ(s)` has simple poles `1/2,1/3`, poles at `ρ/4`, and a simple zero at `1/4`;
- `S_R(s)` has simple poles `1/3,1/5`, poles at `ρ/6`, and a simple zero at `1/6`.
Multiplying by the Selberg zeta cancels the scaled-zero line, the main pole, and the
zero/pole mismatch:
```
Z_Δ(s) Z_S(2s)  has only the simple pole s=1/3 in Re s>0,
S_R(s) Z_S(3s)  has only the simple pole s=1/5 in Re s>0.
```
Residues reduce to Selberg values at rational points:
```
Res_{1/3}[Z_Δ(s)Z_S(2s)] = Z_S(2/3) · C/3,
Res_{1/5}[S_R(s)Z_S(3s)] = Z_S(3/5) · r_{1/5}/[(1+3^{-3/5})ζ(6/5)],
```
with `C` as in round 10 and `r_{1/5}=(2^{-1/5}+18^{-1/5})ζ(1/5)/5` (round 11).
This is a concrete, falsifiable identity: it predicts the entire positive divisor of
the products; evaluating `Z_S(2/3), Z_S(3/5)` numerically is the next test.

**Numerical check of the mechanism.** With `ρ_n=1/2+iγ_n`:
```
n   γ_n            γ_n/4          γ_n/6          |1/φ(ρ_n/2+10^{-8})|
1   14.13472514    3.533681285    2.355787524    1.94336e−8
2   21.02203964    5.255509910    3.503673273    1.87212e−8
3   25.01085758    6.252714395    4.168476263    1.84705e−8
4   30.42487613    7.606219031    5.070812688    1.75317e−8
5   32.93506159    8.233765397    5.489176931    1.73830e−8
```
The derivative of `1/φ` at `ρ₁/2` equals `Γ(s₀)2ζ'(ρ)/(√π Γ(s₀−1/2)ζ(ρ−1))` to
relative error `4.7×10^{-61}`, and `|1/φ(ρ₁/2+ε)|` scales linearly
(`0.01985, 0.001947, 1.944e−4, 1.943e−5` at `ε=10^{-2},10^{-3},10^{-4},10^{-5}`).
Residues of `1/ζ(4s)` at `ρ_n/4` match `1/(4ζ'(ρ_n))` to 12 digits for `n=1,2,3`.
Thus the scaled-zero poles are determinant zeros of the modular geodesic-flow transfer
operator at `2s`/`3s`: a precise classical-dynamical interpretation, not a finite quantum
graph; no finite-level quantum spectrum is claimed.

## 4. Nahm sums / modular quantum invariants: catalog check
Catalog `Applications/NahmSums/` contains only `Discriminant.lean` (rank-4 Hessian
determinant invariant), `DiscriminantSet.lean` (`{8,12,16}` characterisation) and
`QPochhammer.lean` (degrees of finite `(q;q)_n`): no B₂/G₂ Nahm datum, no sum
evaluation, no q-series evaluator. Related assets: `Algebra/WittenZetaLeadingResidue.lean`
(universal leading residue; G₂ instance immediate, round 11), `NumberTheory/SpectralZeta.lean`
and `Zeta.lean` (oriented-double Euler-product zeta), `Physics/QuantumGroupDeterminant.lean`
(`M_q(2)` quantum determinant), `Speculative/NumberTheory/ZetaQuantumGroup.lean`
(Casimir tests only), `Bridges/RuelleTransferSemantics.lean` (finite transfer operator),
`Applications/SelbergCensus/*` (Selberg class census). No overlap with the B₂/G₂
Dirichlet series: Nahm sums are q-hypergeometric modular objects with exponential/dilogarithmic
radial asymptotics, not Witten zeta values. Honest negative, not a conjecture.

## 5. Novelty and honesty check (URLs verified via search/fetch)
- **Known/classical:** Witten zeta, Weyl dimension sums, `ζ_G(2k)∈Qπ^{2kN}` (Witten;
  Zagier; Komori–Matsumoto–Tsumura, https://arxiv.org/abs/0907.0972); values/derivatives
  at nonpositive integers (Au, https://arxiv.org/abs/2412.17196; Rutard,
  https://arxiv.org/abs/2312.04725); Witten's 2d-YM moduli-volume interpretation
  (Witten 1991; https://arxiv.org/abs/2311.02731); q-deformed Witten zeta limit
  `|Z_G|ζ_G(s)` (https://arxiv.org/abs/2410.01492); Selberg zeros at `ρ/2`, scattering
  determinant and transfer-operator determinant
  (https://en.wikipedia.org/wiki/Selberg_zeta_function,
  https://arxiv.org/html/math/0504073v2, https://arxiv.org/html/0804.4837v1,
  https://arxiv.org/html/1503.00525v3, https://arxiv.org/html/1710.00603v3);
  Laplace spectral-zeta pole lattice (standard).
- **New packaging/results here:** exact rational values as normalized large-level
  quantum-dimension limits; explicit zeta-determinants of the abstract Witten
  operators; `S_R(0),S_R'(0)`; the pole-lattice obstruction; and especially the exact
  Selberg-zeta cancellation `Z_Δ Z_S(2s)`, `S_R Z_S(3s)` in `Re s>0`, residues at `1/3,1/5`.
- **Speculative / not proved:** interpreting the poles as a physical quantum spectrum
  (only the classical transfer-operator determinant zero-set is proved); numerical
  evaluation of `Z_S(2/3),Z_S(3/5)` and the residue formulas; non-cancellation of
  `A_{B₂}(ρ/4)`, `A_{G₂}(ρ/6)`; the Perron growth hypothesis `(L)` from round 10.
  No claim about RH, new L-functions, or finite-level WRT invariants.
