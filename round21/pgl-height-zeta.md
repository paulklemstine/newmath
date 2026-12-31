# Round 21 — PGL Bruhat–Tits rational height-zeta family, exact log-periodic cusp tail, and ReciprocalZeroHarmonics calibration

> **Correction (Round 22, `round22/pgl-numeric.md`):** the statement below that vertical
> poles `s_{k,m}` have residues divided by `ζ(d²k)` is correct only for the real pole
> `m=0`. For `m≠0`, the divisor is `ζ(d s_{k,m})` (checked numerically; differences up to
> 13.4% in tested cases).


**Date:** 2026-12-30. **Scope:** read-only inspection of `~/lean/Catalog` and `/tmp/opencode/formal-papers`; all new work is under `~/newmath`. **Script:** `../experiments/pythagorean_zeta_round21_pgl.py`; **output:** `../experiments/output_round21_pgl.txt` (exit 0). No file under `~/lean` was created or modified.

## 0. Verdict box
1. **Exact rank-general rational form (new).** For the Catalog Lean height model (`Algebra/PGLQuotient/VertexModel.lean`), with `w=q^{s/d}` and `P_n(q)=∏_{k=1}^n(q^k-1)`,
   \[
   Z_d(s)=\sum_{g\in\mathbb N^{d-1}}\frac{q^{s\,\mathrm{heightExp}(g)/d}}{|\mathrm{Aut}(g)|}
   =\frac{1+w+\cdots+w^{d-1}}{(q^d-1)P_{d-1}(q)\prod_{k=1}^{d-1}(q^k-w)}.
   \]
   This is proved algebraically from Catalog `twZMass_succ` (CAS-verified `d=1..7`; exact direct vertex enumeration matches for `d=2,3,4`).
2. **Correction to Round 20:** the continuation is rational in `w`, so poles are **not** only on the lattice `s=d+2π i m d/log q`. They are the `d-1` vertical lattices
   \[
   s=dk+\frac{2\pi i m d}{\log q},\qquad k=1,\ldots,d-1,\quad m\in\mathbb Z,
   \]
   all simple, with residues `Res_k` given below. The first pole on the real axis is `s=d`; further real poles occur at `2d,...,d(d-1)`. The periodic vertical lattice is exact (`Z_d(s+2π i d/log q)=Z_d(s)`), and zeros lie on `Re s=0` at `s=2π i n/log q` for `d∤n`.
3. **Exact log-periodic cusp tail (new).** With `c_k` the partial-fraction coefficient of `F_d(w)` at `w=q^k` and `{x}=x-⌊x⌋`,
   \[
   M_d(T)=\sum_{\mathrm{height}>T}\frac1{|\mathrm{Aut}|}
   =\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}\,q^{k\{d\log_q T\}}\qquad(T\ge1).
   \]
   This sharpens Catalog `cuspTail_asymptotic` (two-sided `Θ(T^{-d})`) to an exact finite sum of periodic terms. Its leading term is explicit; the log-average of `T^d M_d(T)` is `−Res_{s=d}Z_d/ d`, and the Fourier coefficients equal pole-residue coefficients `−Res_k/s_{k,-m}`.
4. **Primitive rational-scale zeta.** `Z_d^{prim}(s)=Z_d(s)/ζ(ds)` has simple poles at every scaled ζ zero `ρ/d` with residue `Z_d(ρ/d)/(dζ'(ρ))` (for simple `ρ`) and a simple zero at `s=1/d`; crucially `Z_d(ρ/d)≠0` for every nontrivial zero because `1<|q^{ρ/d^2}|<q`, so there is **no non-cancellation caveat** in this rational model (unlike `A_{B2}(ρ/4)`, `A_{G2}(ρ/6)`).
5. **ReciprocalZeroHarmonics bridge.** Catalog `criticalZero_pair_inv` scales exactly: the pair `(1/2±it)/d` contributes `d/(1/4+t²)>0`. Window sums for `Z_Δ` (`d=4`), theta (`d=2`), `G₂` (`d=6`) and Maass poles are therefore positive certificates; 60-zero and Maass checks agree exactly. Vieta polynomials `∏(q^k-w)`, `1+w+…+w^{d-1}` and rational height truncations give exact rational chords. The vertical pole lattice has the exact symmetric reciprocal identity `∑_{m∈ℤ}(dk+2π i m d/log q)^{-1}=(log q/(2d))\coth(k log q/2)`.
6. **Selberg/Maass comparison (honest).** PGL tail log-periodicity comes from an equally spaced vertical pole lattice; Maass/Selberg poles `w_j/d` are irregularly spaced. They share the Mellin residue principle and `d`-scaling (with Mayer `Z_S'(1)=4.258578701325428`, `R_1=ζ(2)/Z_S'(1)=0.3862636297730653`), but there is no literal periodic identity for Maass. Details and conditional status are separated below.

## 1. Exact Catalog extraction (statements, not generated md)

### 1.1 The Catalog `PGLQuotient` package (`~/lean/Catalog/Algebra/PGLQuotient/`)
* **Model (`VertexModel.lean`).** `Vertex d := Fin (d-1) → ℕ`, `g_k=λ_k−λ_{k+1}`, `lam g i = Σ_{k≥i} gapAt g k`. `endDim g = Σ_{i,j}(λ_i+1−λ_j)` (Lean `ℕ` subtraction), `blockRank g i = #{j≤i:λ_j=λ_i}`, `autOrder q g = q^{endDim}∏_i(1−q^{−blockRank})`, `vertexWeight q g = (autOrder q g)^{-1}`. `heightExp g = Σ_k(d−1−k)g_k`, `resExp g=Σ_k k(d−1−k)g_k`, `pairExp g=Σ_k(k+1)(d−1−k)g_k`, `height q g = q^{heightExp g/d}`. Proved: `sum_lam_sub_eq_pairExp`, `pairExp_eq` (`=heightExp+resExp`), `vertexWeight_le` (`≤(1−q⁻¹)^{-d}q^{-pairExp}`), `vertexWeight_ge` (`≥q^{-d²}q^{-pairExp}`).
* **Threshold (`HeightThreshold.lean`).** `height_pow : height q g ^ s = (q^{s/d})^{heightExp g}`; `summable_weight_height_of_lt`; `not_summable_weight_height_of_ge`; headline `summable_weight_height_iff : Summable (fun g => vertexWeight q g * height q g ^ s) ↔ s < d`. Ray `rayVertex d n` gives `heightExp= (d−1)n`, `pairExp=(d−1)n`.
* **Rank two (`HeightZetaRankTwo.lean`).** `heightZeta q d s = ∑' g, vertexWeight q g * height q g^s`; `heightZeta_rank_two : Z_2(s)=1/(q(q−1)(q²−1))+q^{s/2}/((q−1)²q(q−q^{s/2}))` for `s<2`; `vertexMass_rank_two=2/((q−1)²(q²−1))`; `vertexVolume_rank_two=2/((q−1)(q²−1))`; `heightZeta_rank_two_unbounded`.
* **Peeling/rationality (`TwistedWeight.lean`, `HeightZetaGeneral.lean`).** `sigmaExp`, `firstBlockSize`, `twWeight`; `twWeight_zero_zero`; `twWeight_cons_zero/succ`; `twZ`; `twZMass_succ` (row-peeling recursion); `twZ_rational` (rational in `w` for `0≤w<q`); headline `heightZeta_rational_general : ∃P Q∈ℝ[X], ∀s<d, Q(q^{s/d})≠0 ∧ heightZeta q d s = P(q^{s/d})/Q(q^{s/d})`; `heightZeta_unbounded_general` for `d≥2`.
* **Cusp tail (`CuspTail.lean`).** `cuspTail q d T = ∑' g : {g // T<height q g}, vertexWeight q g`. Proved `tailMass_le`, `cuspTail_upper`, `cuspTail_lower`, and headline `cuspTail_asymptotic : ∃c,C>0, ∀T≥1, cT^{-d}≤cuspTail q d T≤CT^{-d}`.
* **Volume (`VolumeAlgebra.lean`, `VertexVolumeGeneral.lean`).** `Pfac`, `Jfac`, `Cfac`, `NumV`, `DenV`; `NumV_rec`; `twMass_succ`; `twMass_eq`; headline `vertexVolume_general_rank : ∑' g : Vertex d, vertexWeight q g = d/(Pfac q d * Pfac q (d−1))`; `vertexVolume_general_pgl : (q−1)*…`. Related `OpenStratum.openStratum_mass`, `VertexVolumeRankThree`, `VertexVolumeConsistency` (rank-4 consistency).

### 1.2 `ReciprocalZeroHarmonics` (`~/lean/Catalog/Algebra/ReciprocalZeroHarmonics/`)
* **`Core.lean`:** `harmonicSum s = Σ_{ρ∈s} ρ⁻¹` (Multiset, multiplicity-sensitive); `harmonicSum_eq_neg_deriv_div` (Vieta `H(s)=−P'(0)/P(0)` for all nonzero roots); `conj_harmonicSum`, `windowSum_real` (symmetric windows real); `inv_add_conj_inv`; `criticalZero t=⟨1/2,t⟩`; `criticalZero_pair_inv : (1/2+it)⁻¹+(1/2−it)⁻¹=1/(1/4+t²)`; `pairedOrdinates`; `harmonicSum_pairedOrdinates`; `harmonicSum_pairedOrdinates_pos` (positive iff multiset nonempty).
* **`Rationality.lean`:** `harmonicSum_roots_rat` (exact rational `−P'(0)/P(0)` for `P∈ℚ[X]`, `P(0)≠0`); `harmonicSum_roots_isRational`; `harmonicSum_sqrtTwo_singleton_irrational` (Galois-stability boundary); `quadratic_singleton_chord_rat_iff`; `quadratic_pair_chord`; `localFactor_chord` (Ihara local factor chord = eigenvalue λ); `localFactor_chord_rat_iff`.
* **`Convergence.lean`:** `pairedTerm g n=1/(1/4+g n²)`; `summable_renormalized_of_rvm`; `harmonicSum_range_eq_sum`; `tendsto_pairedHarmonic`; `tail_bound_of_separated` (`Σ_{n≥N}≤1/(a²N)`); `not_summable_unpaired` (unpaired divergence).
* **`WindowDichotomy.lean`:** `windowSum_pairedOrdinates`; `windowSum_pairedOrdinates_pos_of_mem` (`≥1/(1/4+T²)`); `windowSum_pairedOrdinates_eq_zero_iff : windowSum(pairedOrdinates S) T=0 ↔ ∀t∈S, T<|t|`.
* `PrimeChords.lean` (`primeChord_mul`, `primeChord_not_injective`), `GraphOperations.lean` (`chord_cartesian_add`, `total_chord_eq_zero`) are usable but not needed here; `SublevelZeroEqDivisors` is just `N%x=0↔x∣N`.

### 1.3 Other inspected files
`Applications/SelbergCensus/{Census,Dirichlet}.lean` is a finite-invariant countability model (`SelbergDatum`, `toTuple_injective`, `exists_equiv_nat`, `census_length`), not analytic Selberg-class theory. `/tmp/opencode/formal-papers/PaperLib/NumberTheory/SelbergZeta/CompactSurfacePillar.lean` proves `selberg_compactSurface_analyticContinuation` (entire compact-surface `selbergZeta`, simple zero at 1, phase functional equation) and `summable_primitiveGeodesic_norm_rpow_neg_of_isCocompactTorsionFree`; `LanglandsTrace/SelbergScattering.lean` has one-cusp/scattering determinant (`IsSingleCuspAtInfty`, `IsCofiniteOneCuspGroup`, `scatteringDet_functional_eq`). It has no cusp-tail log-periodic formula (compact surfaces have no cusps), consistent with our use of the noncompact `PSL(2,ℤ)` Mayer model from Rounds 14–19.

## 2. Rank-general rational-scale theorem

Let `q>1`, `d≥2`, `F_d(w)=Z_d((d/\log q)\log w)` for `w>0`, `P_n(q)=∏_{j=1}^n(q^j−1)`, `N_d(w)=Σ_{i=0}^{d-1}w^i`, and define `c_k` by
\[
F_d(w)=C_0+\sum_{k=1}^{d-1}\frac{c_k}{q^k-w},\qquad
c_k=\frac{N_d(q^k)}{(q^d-1)P_{d-1}(q)\prod_{j=1,j\ne k}^{d-1}(q^j-q^k)}.
\]
**Theorem 1 (rational identity; proved algebraically from `twZMass_succ`, CAS-checked `d≤7`).**
\[
F_d(w)=\frac{N_d(w)}{(q^d-1)P_{d-1}(q)\prod_{k=1}^{d-1}(q^k-w)}.
\]
*Proof route:* `twZMass_succ` gives `M_N(c,j;w)`; `M_N(0,0;w)` equals the displayed rational function (base `M_0(c,j)=1/(q^{j+1}−1)`; induction using `twWeight_cons_zero/succ` and the geometric sum in the top gap). Rank-two matches `heightZeta_rank_two` exactly. Rank-three/rank-four explicit forms are printed in the output; e.g. `F_3(w)=(1+w+w²)/[(q−1)³(q+1)(q²+q+1)(q−w)(q²−w)]`.

**Corollaries (proved; residues verified symbolically `d≤6` and numerically at `q=2`):**
* Poles of `Z_d(s)=F_d(q^{s/d})` are simple at `w=q^k`, i.e. `s_{k,m}=dk+2π i m d/\log q` (`k=1..d-1`, `m∈ℤ`), with `Res_{k,m}=Res_k` independent of `m`:
  \[
  \operatorname{Res}_{s_{k,m}}Z_d
  =\frac{(-1)^k\,d\,N_d(q^k)}
  {\log q\;q^{k(2d-k-1)/2}(q^d-1)P_{d-1}(q)P_{k-1}(q)P_{d-1-k}(q)}.
  \]
  For `k=1` this is `−d/[\log q\,q^{d-1}(q−1)P_{d-2}(q)P_{d-1}(q)]` (Round-20 critical residue confirmed). At `q=2`: `d=2: −1.442695`; `d=3: k=1,2 = −0.360674, +0.541011`; `d=4: −0.011450, +0.048662, −0.055819`; `d=5: −6.815e−5, 6.560e−4, −2.251e−3, 2.401e−3`.
* `Z_d(s+2π i d/\log q)=Z_d(s)`; zeros are simple at `w=ζ_d^j` (`j=1..d-1`) plus images, i.e. `s=2π i n/\log q` with `d∤n`; there are no other zeros/poles. `Z_d` has no pole at `w=∞`.
* `A_d(N)=[w^N]F_d` satisfies `A_d(0)=1/[q^{d(d−1)/2}(q^d−1)P_{d-1}(q)]=1/|GL_d(𝔽_q)|` and `A_d(N)=Σ_{k=1}^{d-1}c_k q^{−k(N+1)}` for `N≥1`.

**Correction / novelty relative Round 20.** Round 20 only saw the `w=q` factor and called `s=d+2π i k d/\log q` the "rightmost poles". In fact `F_d` has `d-1` pole lattices on `Re s=d,2d,...,d(d-1)`; the `s=d` lattice governs the leading `T→∞` cusp tail and the later lattices give the exact `T^{-2d},...,T^{-(d-1)d}` terms. The rational formula itself is new relative to Catalog; the web-preprint `arXiv:2607.28433` (see §6) studies the full lattice-minima height `max_j S_j` (with different explicit `d=3,4,5` denominators) and explicitly leaves the periodic refinement open.

## 3. Exact log-periodic cusp tail and Fourier/pole identity

**Theorem 2 (exact cusp tail; proved from Theorem 1; verified numerically to `≤4×10^{-17}`).** For all `T≥1`, with `L=\log_q T` and `\{x\}=x-\lfloor x\rfloor`,
\[
M_d(T):=\sum_{g:\,T<\mathrm{height}(g)}\mathrm{vertexWeight}(g)
=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}\,q^{k\{dL\}}.
\]
*Proof:* `M_d(T)=Σ_{N>\lfloor dL\rfloor}A_d(N)` and geometric summation of `A_d(N)=Σ_k c_k q^{−k(N+1)}`; at integer `dL` the bound `N>dL` is `N≥dL+1`, matching the same floor formula.
* **Rank two:** only `k=1`, `c_1=(q−1)^{-2}`, giving `M_2(T)=T^{-2}q^{\{2L\}-1}/(q−1)^3`, exactly Round 20 and compatible with `CuspTail.cuspTail_asymptotic`.
* **Leading term / sharp oscillation:** the `k=1` coefficient is
  `A_d=c_1/[q(q−1)]=1/[q^{d-1}(q−1)^2P_{d-1}(q)P_{d-2}(q)]`,
  so `T^d M_d(T)=A_d q^{\{dL\}}+O(T^{-d})`;
  `liminf_{T→∞}T^dM_d(T)=A_d`, `limsup=qA_d`. The log-average over one period in `\log T` is
  \[
  \langle T^dM_d(T)\rangle=\frac{A_d(q-1)}{\log q}
  =\frac1{q^{d-1}(q-1)P_{d-1}(q)P_{d-2}(q)\log q}
  =-\frac{\operatorname{Res}_{s=d}Z_d}{d}.
  \]
  Numerically at `q=2`: `d=2: 0.7213475204`; `d=3: 0.1202245867`; `d=4: 0.0028624902` (closed forms and quadrature agree to all digits printed).
* **Fourier = vertical pole lattice:** Fourier expanding `q^{k\{dL\}}` on `[0,1)` gives coefficient
  `c_k/[q^k(k\log q-2π i m)] = -Res_k/s_{k,-m}`, i.e.
  \[
  M_d(T)=-\sum_{k=1}^{d-1}\sum_{m\in\mathbb Z}
  \frac{\operatorname{Res}_k}{s_{k,m}}\,T^{-s_{k,m}}
  \]
  in symmetric `m`-truncation. Checked at `d=2,3,4`, `q=2`, `T=1.7/2.3`: symmetric `|m|≤800` sums match `M_d(T)` to `2.5×10^{-5}`, `2.7×10^{-6}`, `1.4×10^{-8}` (truncation `O(1/M)`), and Fourier coefficients match to `<10^{-30}`.

## 4. Primitive rational-scale height zeta

Define the primitive analogue `Z_d^{prim}(s)=Z_d(s)/ζ(ds)` (the PGL analogue of `Z_L/ζ(2s)` in the theta family and of the Round-11–15 `Z_all/ζ(ds)` scaling). **Theorem 3 (proved from Theorem 1):**
* For every nontrivial zero `ρ` of `ζ` (`0<Reρ<1`), set `w=q^{ρ/d²}`. Then `1<|w|<q^{1/d²}<q`; hence `N_d(w)≠0` (it vanishes only on `|w|=1,w≠1`) and `|q^k-w|>0` for `k≥1`, so `Z_d(ρ/d)` is finite nonzero. Therefore `Z_d/ζ(ds)` has a pole at `s=ρ/d` of the same order as `ρ`, with residue `Z_d(ρ/d)/(dζ'(ρ))` for simple `ρ` (higher derivatives at multiple zeros). Under RH all these lie on `Re s=1/(2d)`; no RH is needed for location/nonvanishing.
* Trivial zeros `ρ=−2n` give poles at `s=−2n/d`, residue `Z_d(−2n/d)/(dζ'(−2n))`, again with `Z_d(−2n/d)≠0` (`|w|<1`).
* The `ζ(ds)` pole gives a simple zero at `s=1/d` with derivative `dZ_d(1/d)` (`d*Z_d(1/d)` values at `q=2`: `1.80005, 0.17266, 0.00276185` for `d=2,3,4`); numerator zeros `s=2π i n/\log q` (`d∤n`) remain zeros. Original rational poles `s_{k,m}` remain poles with residues divided by `ζ(d²k)` (nonzero as `d²k≥4`).
* `d=1` is separate: `Z_1=1/(q−1)`, so `Z_1^{prim}=1/[(q−1)ζ(s)]` has simple poles at all ζ zeros.
* Sample nonvanishing values (first zero `γ_1=14.134725`): at `q=2`, `|Z_2(ρ_1/2)|=0.08144`, residue `0.0513 magnitude`; `|Z_3(ρ_1/3)|=0.01479`; `|Z_4(ρ_1/4)|=0.0003396`; nontrivial and trivial residues are nonzero in all tested cases (`d=2,3,4`, `q=2,3`).

This removes the `A_{B2}(ρ/4)≠0`-type numerical hypothesis in the rational PGL model: nonvanishing is structural from the modulus range.

## 5. ReciprocalZeroHarmonics: certificates, windows, and pole distributions

### 5.1 Scaled critical-line identity and window certificates (proved; direct corollary)
For any `d>0` and `t∈ℝ`,
\[
\frac1{(1/2+it)/d}+\frac1{(1/2-it)/d}=\frac{d}{1/4+t^2}.
\]
Thus for a multiset `S` of real ordinates, `harmonicSum` of the `d`-scaled paired multiset equals `d·harmonicSum(pairedOrdinates S)`. A Catalog window `|Im|≤T` becomes `|t|≤dT`, and
`windowSum=0 ⇔ ∀t∈S, dT<|t|`; if nonempty, `Re windowSum ≥ d/(1/4+(dT)^2)>0`. This extends `Core.criticalZero_pair_inv`, `harmonicSum_pairedOrdinates`, and `WindowDichotomy.windowSum_pairedOrdinates_eq_zero_iff` to the rational scales `d=2,3,4,6` used by theta/`B₂`/`G₂`/Maass.
* **60 Riemann zeros** (first 20 via `mpmath`, 21–40 Round-18 cache, 41–60 Round-19 cache): `Σ_{j≤60} d/(1/4+γ_j²)` equals `0.0189629199, 0.0379258397, 0.0758516795, 0.1137775192` for `d=1,2,4,6` (ratios `1,2,4,6` exactly to 12 digits). For `Z_Δ` (`d=4`): `T=3.530148<γ_1/4` gives window sum `0`; `T=3.537215` gives `0.0199959553` with lower bound `0.019956073`; `T=5.250254` still one zero and the same sum. This is a finite-window certificate in the exact sense of `windowSum_pairedOrdinates_eq_zero_iff`.
* **Maass poles** `w_j/d=(1/2±ir_j)/d`: pair contribution `d/(1/4+r_j²)`. First ten Maass ordinates give partial sums `0.0467352509, 0.0934705019, 0.1402057528, 0.2804115057` for `d=1,2,3,6` (ratios `1,2,3,6`); the `N_2` and `N_3` windows at `T=r_1/d` are positive and saturate `d/(1/4+(dT)^2)` for the included root (`0.021943938`, `0.032915906`).
* Boundary `Re s=0`: paired `±it` contribute `0`, so positivity genuinely requires `Re>0`; the `Z_d` numerator zeros at `2π i n/\log q` are the equality/vanishing case, analogous to the log-periodic `Re=0` poles of `Z_Δ` (`1+2^{-2s}=0`) and `S_R` (`1+3^{-3s}=0`).

### 5.2 Vieta certificates and exact vertical-lattice harmonic sum
* For integer prime power `q`, `Q_d(w)=∏_{k=1}^{d-1}(q^k-w)∈ℚ[w]` has nonzero roots `q^k`, and Catalog `harmonicSum_roots_rat` gives the exact rational chord
  `−Q_d'(0)/Q_d(0)=Σ_{k=1}^{d-1}q^{−k}=(1−q^{−(d-1)})/(q−1)`; at `q=2,d=4`, both sides `7/8`. `N_d(w)=1+…+w^{d-1}` gives chord `−N_d'(0)/N_d(0)=−1`. The height truncation `P_N(w)=Σ_{n≤N}A_d(n)w^n∈ℚ[w]` has rational chord `−A_d(1)/A_d(0)`; at `q=2,d=3,N=4`, `A_d(0..4)=(1/168,1/96,5/384,13/1536,29/6144)` and chord `−7/4`.
* **Vertical pole lattice:** for `σ=dk>0`, `a=2πd/\log q`, the symmetric Mittag-Leffler sum
  \[
  \sum_{m\in\mathbb Z}\frac1{dk+2π i m d/\log q}
  =\frac{\log q}{2d}\coth\!\left(\frac{k\log q}{2}\right)
  \]
  (real; pair terms `2dk/((dk)²+(ma)²)>0`). This is the infinite-lattice analogue of `criticalZero_pair_inv` + `tail_bound_of_separated`; symmetric truncations at `|m|≤200` match to `6.1e−5, 4.0e−5, 8.1e−5, 1.5e−4` for `(d,q,k)=(2,2,1),(3,2,1),(3,2,2),(4,3,2)`, error `O(1/M)`.

### 5.3 `Z_Δ`, theta, and Maass distributions
Catalog lacks quarter/scaled zeros; combining our Round 15–19 models with the scaled pair lemma gives: `Z_Δ` scaled ζ-zero pairs `ρ/4` contribute `4/(1/4+γ²)`; theta `Z_L` scaled zeros `ρ/2` contribute `2/(1/4+γ²)`; `G₂` contributes `6/(1/4+γ²)`; Maass divisor `N_d(s)=Z_S(ds)/[(s−1/d)ζ(2ds)]` poles `w_j/d` contribute `d/(1/4+r_j²)`. All are positive and `windowSum` certifies nonempty windows; no new zeros are proved, only exact distribution identities/certificates.

## 6. Selberg/Maass cusp-tail calibration (conditional/numerical)

Using Round 14–19 Mayer values (`Z_S'(1)=4.258578701325428`, `Res_{1/2}Z_S=−1.8876042733414095`, `Z_S(2/3)=−5.855107855023316`, `Z_S(3/5)=−12.823550472283023`):
* `Q_d(s)=ζ(2ds)/Z_S(ds)=Q_1(ds)` has main pole `s=1/d` with `Res_{1/d}Q_d=R_1/d`, `R_1=ζ(2)/Z_S'(1)=0.3862636297730653`, so the smoothed positive count main coefficient is `R_1` (d-independent) and scaled Maass poles are `w_j/d` with residues `ρ_j/d` (amplitude `c_j=ρ_j/w_j` d-independent). This is the same `d`-scaling and residue-to-leading-coefficient rule as PGL: PGL tail log-average `=−Res_{s=d}Z_d/d`, Maass main coefficient `=d·Res_{s=1/d}Q_d`.
* `N_d(1/(2d))=−4d Res_{1/2}Z_S` is the finite removable value at the scattering/cusp point: `7.550417, 15.100834, 22.651251` for `d=1,2,3`; this is the analytic analogue of the Catalog `1/2` removable cancellation.
* **Difference:** PGL `M_d(T)` is *exactly* log-periodic because its poles form the equally spaced vertical lattices `dk+2π i m d/\log q` and `F_d` is rational in `w`. Maass/Selberg `Q_d` has irregular pole imaginary parts `r_j/d` (not an arithmetic progression) and complex residues `c_j`; its log-`X` oscillation is almost-periodic, not periodic. Thus the PGL identity does **not** literally match a Maass cusp-tail period; what transfers is the exact Mellin residue principle, `d`-scaling, positivity of paired reciprocal sums, and the sharp pole/residue bookkeeping. The compact-surface `formal-papers` Selberg zeta is entire and has no cusp tail; the noncompact `PSL(2,ℤ)` cusp is represented by Mayer's determinant, matching our calibration constants.

## 7. Status, new theorem candidates, and prior art

**Proved/verified algebraically (not yet Lean-formalized):** Theorems 1–3 (rational identity, all-rank residue/pole/zero law, exact cusp-tail identity and Fourier-pole correspondence), primitive nonvanishing/residue law, scaled pair/window and vertical coth identity, Vieta certificates. CAS checks cover `d≤7` (rational identity), `d≤6` (residues), exact coefficient-tail and Fourier checks; direct vertex enumeration matches `d=2,3,4`.
**Numerical observations:** primitive residues at `ρ_j/d` (`d=2,3,4`, `q=2,3`, first three zeros), 60-zero and Maass window sums and ratios, finite-lattice truncation errors. No zero-freeness/simplicity of ζ or Maass zeros is proved; simple-zero residue formulas are conditional on simplicity (higher-order principal parts otherwise).
**Conditional on standard Selberg/Mayer theory:** the `Q_d,N_d` divisor, `R_1`, removable `N_d(1/(2d))` values and calibration; the PGL model itself is unconditional.
**New theorem candidates (precise, ready to formalize/verify):**
* **T1 (all-rank rational law):** `heightZeta q d s = N_d(q^{s/d})/[(q^d−1)P_{d-1}(q)∏_{k=1}^{d-1}(q^k−q^{s/d})]` for all real `s<d`, with the all-rank residue formula of §2 (extends `heightZeta_rational_general` from existence to explicit `P,Q`).
* **T2 (exact cusp tail):** the finite periodic sum of §3, with sharp constants `liminf=A_d`, `limsup=qA_d`, log-average `−Res_{s=d}Z_d/d`, and Fourier coefficient identity `c_k/[q^k(k logq−2π i m)]=−Res_k/s_{k,−m}`.
* **T3 (primitive scaled zeros):** for `d≥2`, `Z_d(ρ/d)≠0` for every ζ zero `ρ` with `0<Reρ<1`, and `Res_{s=ρ/d}(Z_d/ζ(ds))=Z_d(ρ/d)/(dζ'(ρ))`; analogous trivial-zero and `s=1/d` statements.
* **T4 (RZH scaled transfer):** the scaled pair/window identity of §5.1 and the vertical coth identity of §5.2; finite-window positivity gives zero certificates for `Z_Δ`, theta, `G₂` and Maass divisor poles.

**Speculative/future:** (i) extend Theorem 1 and the exact periodic expansion to the full lattice-minima height `max_j S_j` of `arXiv:2607.28433`; the same rational-cone decomposition should yield finite sums of periodic terms for each cone chamber. (ii) Develop the analytic explicit formula for `Z_d^{prim}`; unlike `B₂/G₂`, non-cancellation is automatic, but vertical growth of `Z_d(s)` in `Re s=1/(2d)+it` still controls Perron remainders. (iii) Formalize Theorem 1–3 and the scaled pair/window lemma in a standalone `~/newmath/lean/` module (never `~/lean`).

**Prior art (web check, 2026-12-30):** arXiv:2607.28433, *Vertex volumes, lattice-minima tails, and height zeta functions for the standard arithmetic quotient of PGL_d* (July 2026), proves the vertex volume, `L^r` threshold `r<d`, `T^{-d}` tail bounds, rational continuation in `q^{s/d}`, critical coefficient formula, and explicit `d=3,4,5` rational functions for the full lattice-minima height; its Remark 4.2 explicitly leaves the periodic `log_q T` refinement open and §6 lists it as a problem. Our work supplies the exact rank-general closed rational form for Catalog's `heightExp` model, all vertical pole lattices/residues, exact finite periodic cusp-tail sum, primitive scaled-zero theorem, and ReciprocalZeroHarmonics calibration. Classical building/zeta references (Soulé, Harder, Ihara–PGL₃ zeta) cover vertex/edge zeta functions, not this positive-moment height tail.

## 8. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round21_pgl.py > output_round21_pgl.txt
```
Runtime < 1 min (sympy/mpmath); all new files are under `~/newmath`; `~/lean` untouched.
