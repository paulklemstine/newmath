# Round 24 — Tree depth vs hypotenuse: branch spectra, subtree zetas, and the depth–height transition

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round24_depth.py`.
**Output:** `../experiments/output_round24_depth.txt` (exit 0, ~3.6 s).
**Files read:** `round24/suggested-directions.md` (directions 2,3), `round24/paper-submitted.tex`,
`results/berggren-zeta-closed-form.md`, `round13/scaled-zero-signal.md`,
`round15/function-field-2.md`, `round17/maass-2.md`, `round12/lean-md-corpus.md`,
and the two Lean-corpus papers named there (read-only). `~/lean` was not modified.

## 0. Verdict box
1. **Spectral dichotomy is real, but the suggested guess is backwards.** The Berggren
   3x3 matrices have exact eigenvalues `A:{1,1,1}`, `C:{1,1,1}` (single Jordan block of
   size 3; `(A-I)^3=0`, `‖(A-I)^2‖_F=8`) and `B:{3+2√2,-1,3-2√2}`. In the 2x2
   Euclid-seed representation, `A,C` are parabolic (`tr=2,det=1`, spectral radius 1)
   and `B` is hyperbolic (`det=-1`, eigenvalues `1±√2`, spectral radius `1+√2`).
   Thus **pure `A^n` and `C^n` DO grow polynomially in hypotenuse**
   (`c_A=2n²+6n+5`, `c_C=4n²+8n+5`, quadratic), while `B^n` grows like `(3+2√2)^n`.
   The assessment's "all three spectral radii >1" is false; "A,C grow polynomially"
   is true *only for pure branches*.
2. **Mixed words avoiding B are not polynomial.** `P=M_A M_C=[[2,3],[1,2]]` has
   `tr=4,det=1`, spectral radius `2+√3`; hence `c((CA)^n)` grows per letter like
   `2+√3=3.732050807...`, the maximal periodic rate among binary words length ≤14
   (exhaustive check). The polynomial `A^n,C^n` rays are only two sparse exceptions.
3. **Exact branch/subtree zetas.** The B branch has exact Binet/geometric meromorphic
   continuation `Z_B(s)=α^{-s}Σ_{k≥0}(-1)^k binom(s+k-1,k) r^k/(1-λ^{-(s+2k)})`,
   with `λ=3+2√2`, `α=(10+7√2)/4`, `β=(10-7√2)/4`, `r=β/α`: abscissa **0**,
   simple poles `s=-2k+2πim/logλ` (`k≥0,m∈Z`), residue `1/logλ=0.567296...` at `s=0`.
   A/C branches have abscissa **1/2**, simple poles at `s=1/2` with residues `1/(2√2)`
   and `1/4`. Alternating `CA` has abscissa **0**, and a nonzero Binet constant `γ=1/3`
   forces poles on every line `Re s=-k`, not only even `k`.
4. **Subtree classification by spectral radius.** For fixed word `g` of length `L`,
   `Σ_n c(g^n)^{-s}` has abscissa `0` if `ρ(M_g)>1` (hyperbolic/loxodromic), `1/2`
   if parabolic (`det=1,|tr|=2`), and diverges for all `s` if elliptic (none in the
   positive monoid). All 9840 nonempty words of length ≤8: 9824 hyperbolic, 16
   parabolic (exactly pure `A^n,C^n`), 0 elliptic. `B` is hyperbolic despite `tr=2`
   because `det=-1`.
5. **Depth–height pressure.** With `S_n(s)=Σ_{|w|=n}c(w)^{-s}` and
   `P(s)=lim n^{-1}log S_n(s)`, the full tree has `P(1)=0` (height abscissa 1); the
   naive silver pressure `log3-s logλ` gives only lower bound `s≥log3/logλ=0.623238...`.
   The avoiding-B binary subtree has numerical abscissa `σ_AC≈0.827` (1/n fit to
   depth 22); unconditional rigorous window `[log2/logλ,1]=[0.393,1]`, and
   `log2/log(2+√3)=0.526` if the maximal binary periodic rate is uniform. No closed
   form is claimed.
6. **Fractal/Hausdorff language.** Berggren node sets are countable, hence literal
   Hausdorff dimension 0. The abscissa measures the **height growth exponent** `β`
   in `N_D(H)=H^{β+o(1)}`: pure B `β=0`, pure A/C `β=1/2`, alternating CA `β=0`,
   binary avoiding B `β≈0.827`, full tree `β=1`. Do not confuse this with the
   projective limit set dimension.
7. **No new Maass/Selberg spectrum.** Depth pressure is a Ruelle eigenvalue of a 2x2
   matrix cocycle, not a Selberg/Maass eigenvalue. Ideal silver depth poles lie on
   `Re s=0.6232` with imaginary spacing `2π/logλ=3.5644`, not matching Round-17
   Maass zeros `r_j` (9.5337, 12.1730, 13.7798, 14.3585, ...). Round-17 residues come
   from `Q_d(s)=ζ(2ds)/Z_S(ds)` and do not transfer to Berggren depth grading.
8. **Paper-submitted audit (relevant part).** The draft mis-scales the Gaussian sum:
   `Σ_{Z²\0}(m²+n²)^{-s/2}=4ζ(s/2)L(s/2,χ_4)`, not `4ζ(s)L(s,χ_4)`; hence its
   `Z_prim=4L(s,χ_4)` and clean tree quotient are invalid, and its table rows for
   the tree drop factors / predict finite values at poles. The correct closed form is
   the one in `results/berggren-zeta-closed-form.md` (recomputation gives
   `Z_T(2)=0.0568403091`, not the rounded `0.0568386165` there). The depth/branch
   analysis below uses only the verified height closed form as a known theorem.

## 1. Exact matrices and branch growth
In seed coordinates `(m,n)` with `c=m²+n²` and root `(2,1)`, the moves are
`M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`. They match the 3x3
Berggren matrices on `(3,4,5)` and all enumerated words:
`A(2,1)=(3,2)↔(5,12,13)`, `B(2,1)=(5,2)↔(21,20,29)`, `C(2,1)=(4,1)↔(15,8,17)`.

| branch | seed after `n` | `c(n)=hypotenuse` | growth | 2x2 type |
|---|---|---|---|---|
| `A^n` | `(n+2,n+1)` | `2n²+6n+5` | quadratic | parabolic, `ρ=1` |
| `C^n` | `(2n+2,1)` | `4n²+8n+5` | quadratic | parabolic, `ρ=1` |
| `B^n` | Pell/NSW | `αλ^n+βλ^{-n}` | `λ=3+2√2` | hyperbolic, `ρ=1+√2` |

Here `λ=5.8284271247`, `α=4.974873734153`, `β=0.025126265847`. The B sequence
`5,29,169,985,5741,33461,...` obeys `c_{n+1}=6c_n-c_{n-1}`; `c_B(n)/λ^n→α`, so
the paper's `c(w)≤5λ^{|w|}` is sharp at `n=0` and asymptotically sharp with `α<5`.
The 3x3 Jordan block explains quadratic growth: `A,C` are unipotent parabolics in the
symmetric-square representation, so hypotenuse grows quadratically, not exponentially.

For a general word `w=a_L...a_1`, `M_w=M_{a_L}...M_{a_1}`. If `ρ(w)` is its spectral
radius, then along repeated blocks `c(w^n)=Θ(ρ(w)^{2n})` when hyperbolic; the
per-letter hypotenuse rate is `ρ(w)^{2/|w|}`. Maximal value is `λ`, approached only by
words with increasingly long B-runs. Representative words (script table):

| `g` | `L` | `tr M_g` | type | `ρ` | hyp rate per letter |
|---|---:|---:|---|---:|---:|
| `A` | 1 | 2 | parabolic | 1 | 1 |
| `B` | 1 | 2 | hyperbolic (`det=-1`) | 2.41421 | 5.828427 |
| `C` | 1 | 2 | parabolic | 1 | 1 |
| `CA`/`AC` | 2 | 4 | hyperbolic | 3.73205 | 3.732051 (`2+√3`) |
| `ABA` | 3 | 6 | hyperbolic | 6.16228 | 3.361199 |
| `BC` | 2 | 4 | hyperbolic | 4.23607 | 4.236068 |
| `ABC` | 3 | 8 | hyperbolic | 8.12311 | 4.040931 |

## 2. Depth slices and pressure of the full ternary tree
Let `S_n(s)=Σ_{|w|=n}c(w)^{-s}`, `P_n(s)=log(S_n/S_{n-1})`. Enumeration to depth 12
(`3^12=531441` nodes) gives:

| `s` | `S_6` | `S_9` | `S_12` | `P_8` | `P_10` | `P_12` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 7.8892 | 33.93 | 145.98 | +0.4863 | +0.4864 | +0.4864 |
| 0.623 | 2.7268 | 7.7291 | 21.934 | +0.3473 | +0.3476 | +0.3477 |
| 0.75 | 0.93902 | 1.7711 | 3.3524 | +0.2116 | +0.2125 | +0.2129 |
| 0.9 | 0.27654 | 0.33377 | 0.40765 | +0.0629 | +0.0658 | +0.0675 |
| 1.0 | 0.12560 | 0.11561 | 0.10898 | −0.0273 | −0.0217 | −0.0178 |
| 1.2 | 0.027727 | 0.016051 | 0.010007 | −0.1817 | −0.1645 | −0.1508 |
| 1.5 | 0.0034418 | 0.0012301 | 0.00054188 | −0.3419 | −0.2932 | −0.2541 |
| 2.0 | 0.00016424 | 3.849e−5 | 1.321e−5 | −0.4801 | −0.3891 | −0.3256 |

At `s=1`, `S_n(1)` decays only subexponentially (0.1256 at `n=6`, 0.1090 at `n=12`)
and `P_n(1)→0` from below, consistent with
`Z(s)=½(ζ(s)L(s,χ_4)/((1+2^{-s})ζ(2s))−1)` and height abscissa 1. The naive
`S_n(s)≥3^n(5λ^n)^{-s}` gives `P(s)≥log3-s logλ`, whose zero is the old silver
value `σ0=0.623238...`. The deficit `1−σ0` comes from parabolic reservoirs
`A^n,C^n` and near-parabolic words (already emphasized in the earlier Lean paper).

**Rigorous depth–height sandwich.** Every seed move increases `m+n` by ≥2
(`A`: `2(m−n)≥2`; `B`: `2m≥2`; `C`: `2n≥2`), so `m+n≥2n+3` and
`(2n+3)²/2≤c(w)`. With `c(w)≤5λ^n` (paper Theorem 4.2):
```
3^n (5λ^n)^{-s} ≤ S_n(s) ≤ 3^n ((2n+3)^2/2)^{-s}   (s≥0),
log3 - s logλ ≤ P(s) ≤ log3.
```
The script checks the pointwise bounds and `S_n(1)` inequalities at `n=6,9,12`
(`n=12`: lower `6.9e-5`, actual `0.1090`, upper `1.46e3`).

## 3. Branch and subtree zetas
### 3.1 B branch (Pell/Binet)
`c_B(n)=αλ^n+βλ^{-n}=αλ^n(1+rλ^{-2n})`, `r=β/α≈0.0050506`. Expanding
`(1+rλ^{-2n})^{-s}` and summing the geometric series gives, initially for `Re s>0`,
```
Z_B(s) = α^{-s} Σ_{k≥0} (-1)^k binom(s+k-1,k) r^k / (1 - λ^{-(s+2k)}).
```
This is exact meromorphic continuation to `ℂ` (`r^k` beats polynomial growth of the
binomial coefficient on compact sets away from poles). Poles: `s=-2k+2πim/logλ`
(`k≥0,m∈Z`). Residues: `1/logλ=0.5672963286` at `s=0`; nonzero `≈0.141824` at
`s=-2`; complex nonzero at `m≠0`. Checks match direct sums at `s=2,1+i,0.5+2i` to
`10^{-40}`. Abscissa `0`; `N_B(H)=O(log H)` (height exponent 0). On the real axis
the series is positive; no complex-zero claim is made.

### 3.2 A and C branches (parabolic, quadratic)
`c_A=2(n+a)(n+b)`, `a=(3+i)/2,b=(3−i)/2`; `c_C=4(n+1+i/2)(n+1−i/2)`. Hence
`Z_A(s)=Σ(2n²+6n+5)^{-s}`, `Z_C(s)=Σ(4n²+8n+5)^{-s}`. Both converge for
`Re s>1/2`, diverge at `1/2`. Binomial/at-infinity expansion gives meromorphic
continuation with simple poles `s=1/2,0,−1/2,−1,−3/2,...`; leading residues are
`Res_{1/2}Z_A=1/(2√2)=0.3535533906`, `Res_{1/2}Z_C=1/4=0.25`. Partial-sum checks at
`s=1/2`: `Σ_{n<N}c_A^{-1/2}−(1/√2)log N→−0.06015...`, and for C with `(1/2)log N`
`→0.22363...`. Height exponent `1/2`; node sets are countable.

### 3.3 Alternating CA/AC branch
`P=M_A M_C=[[2,3],[1,2]]` is **not** symmetric; `tr=4,det=1`, eigenvalues `2±√3`.
`c_n=‖P^n(2,1)‖²` has a nonzero constant term:
`c_n=α_CA λ_AC^n+β_CA λ_AC^{-n}+γ_CA` with `λ_AC=(2+√3)²=7+4√3=13.92820323`,
`α_CA=4.64273441`, `β_CA=0.02393226`, `γ_CA=1/3` (checks `n=0..4`:
`5,65,901,12545,174725`). Three-term Binet expansion gives abscissa `0` and poles
`s=-k+2πim/logλ_AC` (`k≥0,m∈Z`), residue `1/logλ_AC=0.379662859` at `s=0`.
Nonzero `γ` yields every negative integer line, unlike symmetric B (only `Re s=-2k`).
Per-letter rate `√λ_AC=2+√3`.

### 3.4 General repeated-word classification and avoiding-B subtree
For fixed `g` of length `L`: hyperbolic (`ρ>1`) -> `c(g^n)=Θ(ρ^{2n})`, abscissa `0`,
Binet poles `Re s=-k` (or `-2k` if symmetric) and `Re s=0`; parabolic (`det=1,|tr|=2`)
-> `Θ(n²)`, abscissa `1/2`, simple pole at `1/2` plus half-integer ladder; elliptic
(`det=1,|tr|<2`) -> bounded orbit, divergent for all `s` (none in monoid). Exhaustive
check of all 9840 nonempty words length ≤8: 9824 hyperbolic, 16 parabolic (exactly
`A^n,C^n`), 0 elliptic.

For the binary subtree `{A,C}*`, mixed words are hyperbolic; the joint spectral radius
of `{M_A,M_C}` is expected `2+√3` per letter in hypotenuse (all periodic words length
≤14 attain max at alternating `3.732050808`). Depth pressure to depth 22 plus
`P_n=P(s)+c(s)/n` extrapolation gives `σ_AC≈0.8271`; honestly `P_22(0.8)=-0.0014` is
still negative while fit limit is `+0.0108`, so this is numerical, not proved.
Unconditional bounds: `log2/logλ≤σ_AC≤1` (`[0.393,1]`); if the maximal binary periodic
rate governs all words, lower bound improves to `log2/log(2+√3)=0.526324`. Robust
qualitative conclusion: **avoiding B is not a polynomial subtree**.

Palindromic words (`w=w^{rev}`, count `3^{ceil(n/2)}`) contain `B^n`-type and mixed
exponential words; spot checks `n=4,8,12` give max hypotenuses
`5.74e3,6.63e6,7.65e9` (max rate approaching `λ`); exact abscissa not computed.

## 4. Depth vs height: transfer operator, pressure, and Maass honesty
Define `F(x,s)=Σ_w x^{|w|}c(w)^{-s}`. For fixed `s>0`, its radius in `x` is
`R(s)=e^{-P(s)}`, where `P(s)` is pressure of the projective matrix cocycle on `ℙ¹`
with weight `‖M_a v‖^{-2s}`. Thus full ternary `R(1)=1` (height abscissa 1, exact
closed form), `R(s)<1` for `s<1`, `R(s)>1` for `s>1`; binary avoiding B has
`R_AC(σ_AC)=1` numerically; ideal silver model `c(w)→λ^{|w|}` gives
`F_id(x,s)=1/(1-3xλ^{-s})` with pole lines `Re s=log3/logλ=0.623239...`, imaginary
spacing `2π/logλ=3.564428`.

The pressure has a rigorous Ruelle-operator form: on projective coordinate `u=n/m`,
`(L_s f)(u)=Σ_{M∈{A,B,C}}‖M(1,u)‖^{-2s} f(M·u)`. Its leading eigenvalue is `e^{P(s)}`;
at `s=1` it is 1. This is a finite-alphabet **matrix-cocycle** operator, not the
Selberg/Mayer operator of Round 17. There `Z_S(s)=det(1-L_s^{Mayer})^{-1}` is built
from `PSL(2,Z)` closed geodesics with norms `N(P)`, and `Q_d(s)=ζ(2ds)/Z_S(ds)` has
poles at scaled Maass zeros `w_j=1/2+ir_j`, residues `ζ(1+2ir_j)/Z_S'(w_j)`. None of
the `r_j` appear in the Berggren operator; ideal depth poles `3.564428 k` differ from
the first four `r_j` by `5.97,5.04,3.09,0.10` and lie on `Re s=0.6232`, not `1/2`.
The true height zeta's zeros satisfy `ζ(s)L(s,χ_4)=(1+2^{-s})ζ(2s)` (arithmetic
zeta/L zeros, not Maass eigenvalues). Honest verdict: **depth–height transition gives
a real pressure phase transition at `s=1` (full) and `s≈0.827` (binary), plus toy
complex Ruelle resonances; no new Selberg trace formula, Maass eigenvalues, or
Riemann zeros.** Round-17 Maass results remain a separate `PSL(2,Z)` construction.

## 5. Audits, prior corpus, and novelty calibration
- **Suggested claim:** "A,C grow polynomially (likely false, all spectral radii >1)."
  Verdict: true for pure `A^n,C^n` (quadratic, spectral radius 1 with Jordan block);
  false if extended to the `{A,C}` subtree (mixed words hyperbolic, rate `2+√3`).
- **Already in Lean corpus:** depth-graded silver Ihara zeta
  `(1-3(1+√2)^{-2s})^{-1}`, critical line `Re s=log3/(2log(1+√2))`, residue
  `1/(2log(1+√2))`, parabolic spine formulas and Pell spine are in
  `Papers/research_the_riemann_hypothesis_for_the_berggren_tree...` (Theorem 4.3, §6;
  summary item 4 in `round12/lean-md-corpus.md`). Do not present as new. The exact
  height closed form/abscissa 1 are from earlier rounds.
- **New/verified here:** exact branch zeta formulas (B Binet pole lattice; A/C residues;
  CA constant-term Binet; fixed-word classification), exhaustive short-word
  classification, binary avoiding-B pressure/abscissa estimate, rigorous depth–height
  sandwich, explicit negative Maass comparison. Ingredients are classical
  (Binet/Perron–Frobenius/SL2(Z) dynamics); only tree-subtree packaging is new.
- **Submitted paper (relevant errors):** displayed Dedekind factorization confuses
  `(m²+n²)^{-s/2}` with `(m²+n²)^{-s}`; the former is `4ζ(s/2)L(s/2,χ_4)`, so
  `Z_prim=4L(s,χ_4)` and clean `ζ(s)` cancellation fail. The unscaled-tree table row
  drops `ζ(s)` and `ζ(2s)` structure; the `α=1/2` row predicts a finite value at `s=2`
  where `Z_T(s/2)` has a pole. The exact `results/` closed form is the reliable one.

## 6. Reproduce
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round24_depth.py > output_round24_depth.txt
```
Uses NumPy/SymPy/mpmath only; writes nothing outside `~/newmath`. `~/lean` read-only.
