# Round 27 — Investigation 2: congruence transfer operators, phase diagram, and Lean bracket

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round27_congruence.py`. **Output:**
`../experiments/output_round27_congruence.txt` (exit 0, ~150 s). **Files read:** `round27/plan.md`
(Investigation 2), `round27/latest-paper.tex` (Ruelle section), `round26/frontier3-ruelle.md`,
`round26/blueprint.md`, `round26/lean-parabolic.md`, `round25/transfer-subtree-audit.md`,
`round24/depth-branches.md`, and read-only `lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean`.
`~/lean` was not modified.

## 0. Verdict box

1. **BGS is the wrong theorem for this group.** `<A,C> = Γ_θ = <S,T²>` is an index-3 non-uniform **lattice**
   in `PSL2(Z)` (Round 25), not a thin subgroup. It contains `Γ(2)`; mod odd `p` its reduction is the full
   `SL2(F_p)` (verified p=3,5,7,11,13,17,19; A,C have order p). BGS super-approximation concerns
   Zariski-dense **thin** subgroups and unweighted Cayley graphs; here the unweighted lattice gap is
   classical Selberg 3/16 / property (τ), and "new representation resonances" are ordinary
   finite-dimensional representation theory of `SL2(F_p)`, not a thin-group phenomenon.
2. **A mod-p transfer operator is defined only as a cocycle, not by reducing u.** The analytic variable
   `u∈[0,1]` cannot be reduced mod p. What is well defined is `(L_{s,p}Φ)(u,g)=Σ_{a=A,C}|F_a'(u)|^s Φ(F_a
   u,\bar a g)` on `[0,1]×SL2(F_p)`, Fourier-decomposed into twisted operators `L_{s,ρ}` on `[0,1]→V_ρ`.
   This is a skew-product dynamical cocycle; parabolic run-regularized blocks are needed to avoid cusp
   spectral pollution.
3. **BGS would not imply Hypothesis 2A even if stated correctly.** BGS controls an unweighted averaging
   operator on the finite group; `L_{s,ρ}` is a u-dependent weighted composition operator at the pressure
   root `s=δ_AC`. A uniform twisted gap needs a weighted/noncommutative Dolgopyat-type estimate not supplied
   by BGS. Hypothesis 2A is unproved by the plan's citation; we test it numerically.
4. **Phase diagram extended and stabilized.** Reconfirmed `δ_AB=δ_BC=0.7194980248`, `δ(no
   AA/CC)=0.6717113045`, `δ(no BB in AB)=0.6695182303`; max A-run `R=1..8` increases monotonically
   `0.6717113→0.7857583` toward `δ_AC`; directed forbidden `AC` in `{A,C}*` gives exact abscissa `1/2`; a
   new two-interval run-block operator gives the full ternary no-`B²` dimension `δ_noB2=0.9784356645`
   (N=8,10,12 stable). Full tree remains `δ=1`.
5. **Hypothesis 2B is only partially supported and scheme-dependent.** Among the three spectra mapped in
   Round 26, AC has the larger relative resonance gap `0.45666/0.82895=0.551` vs AB/BC
   `0.28093/0.71950=0.390`. But constrained secondary resonances were not mapped, and the operator
   eigenvalue-gap proxy `1-|λ₂|` does **not** put AC first (AC 0.036, AB 0.103, constrained 0.022–0.032). No
   rigorous gap is proved.
6. **Twisted experiment: no approach to δ_AC.** Using period-p Hurwitz sums for Steinberg and all
   principal-series characters, `ρ_ρ(δ_AC)` stays in `0.22–0.27` for p=5..19 (no trend toward 1). Thresholds
   are `σ_p≈0.596–0.658`, complex zeros have `Re s≈0.60–0.65`, gaps `δ_AC−Re(s_res)≈0.17–0.23`. This is
   consistent with a uniform twisted gap (stronger than 2A's `ε₀>0`), not a proof; cuspidal irreps were not
   tested.
7. **Lean bracket correction.** Plan line 15 (`0.68<δ_AC<0.72`) is false. `δ_AC=0.8289509287±2e-9`; even
   Round 25's finite sub-IFS gives `δ_AC>0.80`. `ParabolicSubmonoid.lean` proves summability at `σ₀=49/50`,
   i.e. only the true but weak rigorous **upper** bound `δ_AC≤49/50`. Correct two-sided target is
   `[0.80,0.86]` (or safely `[0.80,49/50]`); no false proof attempted.

## 1. Theory critique: BGS vs the {A,C} transfer operator

**Proved lattice facts.** With `S=[[0,-1],[1,0]]`, `T=[[1,1],[0,1]]`, `A=T²S`, `C=T²`, so
`<A,C>=<S,T²>=Γ_θ`, index 3 in `PSL2(Z)`, covolume π, two cusps, order-2 torsion; conjugate to `Γ0(2)`, not
`Γ0(4)`. Since `Γ_θ` is the preimage in `PSL2(Z)` of a subgroup of order 2 in `PSL2(F_2)≅S_3`, it contains
`Γ(2)`. For odd p, `Γ(2)` surjects onto `SL2(F_p)`; hence reductions of `A,C` generate all of `SL2(F_p)`.
The script checked `|<A,C> mod p|=p(p²−1)` and `ord(A)=ord(C)=p` for p=3..19.

**What BGS actually says.** BGS super-approximation applies to a finitely generated Zariski-dense subgroup
`Λ⊂SL2(Z)` (typically thin) and gives a uniform spectral gap for averaging operators on `ℓ²(SL2(F_p))` built
from a fixed generating set (and congruence variants). It is a tool where automorphic input is unavailable
and a new representation-theoretic gap must be manufactured. For `Γ_θ`, a finite-index subgroup of
`PSL2(Z)`, the quotients are congruence quotients of a lattice; the unweighted gap follows from Selberg's
`3/16`/property (τ) for `SL2(Z)`. The plan's phrase that reductions "generate finite-index congruence
groups" is imprecise: the generated group is the finite quotient `SL2(F_p)`, not a subgroup of `SL2(Z)`.
"New representation resonances" are the standard irreps of `SL2(F_p)` (Steinberg, principal series,
cuspidal/discrete series, small Weil pieces), not a thin-group novelty.

**Existence and definition of the p-operator.** There is no canonical reduction of the real coordinate
`u=n/m∈[0,1]` mod p (m is not invertible for all rational points in the limit set; u is analytic). However
`M_A,M_C∈SL2(Z)` reduce mod p, and the monoid action on the group coordinate gives the well-defined
skew-product transfer operator
```
(L_{s,p}Φ)(u,g) = Σ_{a∈{A,C}} |F_a'(u)|^s Φ(F_a(u), \bar M_a g)
```
on functions on `[0,1]×SL2(F_p)` (left/right conventions can be swapped; the spectrum is unchanged under
contragredient). Its `ρ`-isotypic components are the matrix-cocycle operators
```
(L_{s,ρ} f)(u) = Σ_a |F_a'(u)|^s ρ(M_a) f(F_a u),
```
with transpose/bookkeeping so inserted matrices multiply in the same order as word matrices. This is a
dynamical cocycle ("congruence twist"), not a p-adic reduction of `L_s`.

**Hypotheses needed for a uniform gap; blueprint flaws.** To deduce `δ_AC−σ₁(p)≥ε₀` uniformly one needs at
least: (i) a uniform spectral gap for every nontrivial finite-group twist `ρ` at `s=δ_AC`, including
cuspidal irreps of dimension growing with p; (ii) control of the *weighted* operator `Σ |F_a'|^s ρ(a)`, not
only the unweighted random walk — weights vary with u and concentrate near parabolic cusps, so BGS
averaging-operator statements do not directly apply; (iii) analytic continuation/stability below `Re s=1/2`
if resonances went there (in our experiment they stay above 1/2); (iv) a derivative bound converting an
eigenvalue gap at `s=δ_AC` into an `s`-gap. What is true without BGS: for fixed p and nontrivial unitary
`ρ`, `L_{s,ρ}` has spectral radius `<1` at `s=δ_AC` if the representation has no common invariant vector
(A,C generate the full group); `1` at `s=δ_AC` occurs only for the trivial representation (Perron–Frobenius
block operator). Thus each fixed p has a positive gap; uniformity in p is the real question. Replace "BGS
implies uniform ε₀" in plan/paper by this conditional/empirical statement and do not call `Γ_θ` thin.

## 2. Forbidden-word phase diagram (high-precision δ)

Binary/single-run values use Chebyshev collocation with exact Hurwitz-zeta sums of infinite parabolic runs
(N=10 agreement ~1e-10). Full ternary `no B²` uses a new compact two-interval run-block operator on
`J_A=[1/2,1]`, `J_C=[0,1/3]`, `I_B=[1/3,1/2]`; every run sum is uniformly convergent and exact via Hurwitz
zeta; N=8,10,12 agree to 1e-9.

| constraint / submonoid | δ | notes |
|---|---:|---|
| `{A,C}*` no AC (directed) | `0.5000000000` | exact: words `A^a C^c`, height `~a²(4c²+1)`, double sum `2s>1` |
| `{A,B}*` no `B²` | `0.6695182303` | Fibonacci binary block |
| `{A,C}*` no `CC` (= no `AA`) | `0.6717113045` | A↔C conjugacy equality |
| `{A,C}*`, max A-run 1 | `0.6717113047` | same as no `A²` |
| `{A,B}*` = `{B,C}*` | `0.7194980248` | block operators agree to 6.7e-12 |
| `{A,C}*`, max A-run 2 (no `A³`) | `0.7207287200` | Hurwitz run-tail |
| `{A,C}*`, max A-run 3 (no `A⁴`) | `0.7447904942` | |
| `{A,C}*`, max A-run 4..8 | `0.7592868, 0.7690577, 0.7761314, 0.7815126, 0.7857583` | R=4..8; deficit at R=8 is `0.04319` |
| `{A,C}*` (no B) | `0.8289509287` | Round 26; exact limit R→∞ |
| `{A,B,C}*` with no `B²` | `0.9784356645` | new two-interval operator; N=12 |
| `{A,B,C}*` full | `1.0000000000` | branches tile `[0,1]`; simple pole at s=1 |

**Monotonicity and pole audit.** Relaxing constraints increases δ: max A-run `R=1..8` is strictly increasing
toward `δ_AC`; adding B to `{A,C}*` raises δ to `0.9784` once `B²` is forbidden, and to 1 with no
restriction. Every proper constrained submonoid listed has δ<1, so its height series converges absolutely at
s=1 and has no s=1 pole. Full ternary remains the unique case with simple pole at s=1 (residue `1/(2π)`). No
closed form is known for any nontrivial δ except directed AC abscissa `1/2` and full tree `1`.

**Hypothesis 2B check.** The δ ordering is clean and reproducible, but the "relative gap-to-dimension" claim
depends on which gap is used. Using Round-26 **resonance** gaps (finite window `Im≤30`, converged roots): AC
has `Δ/δ=0.45666/0.82895=0.551`, AB/BC has `0.28093/0.71950=0.390`, so AC leads among these three. However
no converged secondary-resonance list was computed here for constrained binary submonoids (only excluded
real-axis roots at the s=1/2 zeta-pole artifact), and the **operator eigenvalue gap** `1-|λ₂(L_δ^{ind})|`
gives AC 0.036, AB 0.103, no-BB-AB 0.022, max-run 1/2/3 0.028/0.031/0.032 — ordering constrained operators
*above* AC in relative terms `(1-|λ₂|)/δ≈1.16` vs `1.25–1.46`. Thus Hypothesis 2B is at best a resonance-gap
statement on the three mapped operators, not a theorem; the asymptotic spectral gap of even AC remains
unproved (possible accumulation toward `Re s=1/2` at high frequency; Round 26 caveat).

## 3. Congruence/twisted operator experiment

**Method.** For p=5,7,11,13,17,19 the script constructs:
- the Steinberg representation of dimension p by projecting the permutation representation on `P¹(F_p)`
  (`p+1` dimensions) onto the sum-zero subspace;
- all principal-series representations `Ind_B^G χ_k` (dimension p+1) for `k=1..(p-1)/2` (complex characters
  of `F_p^×`; quadratic `k=(p-1)/2` splits into two irreps, none trivial); and evaluates the uniformly
  contracting block operator over words `C^m A^n` (`m,n≥1`) using `y=1-u` Chebyshev collocation on
  `[0,1/2]`. The `n`-sum is evaluated exactly by splitting `n mod p` (A has order p) and using Hurwitz zeta;
  the `m>M` tail is expanded and summed by period-p Hurwitz zeta. The scalar/trivial validation root is
  `0.8289514116` vs adopted `0.8289509287` (difference `<5e-7` at N=5,M=10,J=4); p=19 convergence N=4..6 and
  M=8..15 moves `ρ(δ)` by `<3e-6`.

**Representation scope caveat.** We tested all nontrivial irreps appearing in the permutation/Borel-induced
families (Steinberg and all principal series). Cuspidal/discrete-series irreps (dimension p−1) and the Weil
small irreps (dimension (p±1)/2, present e.g. for p=5) are **not** constructed here. Since twisting is by a
finite group, a worst-case resonance could in principle sit in an untested cuspidal sector; the numerical
gap below is evidence over the tested sectors, not a proof over all irreps.

**Results (worst tested candidate per p).**

| p | best rep | dim | `ρ_ρ(δ_AC)` | threshold `σ_p` (`ρ=1`) | resonance `s_res` | `δ_AC−Re s_res` |
|---:|---|---:|---:|---:|---|---:|
| 5 | Pr1 | 6 | 0.220252 | 0.657666 | `0.626843+0.071498i` | 0.202108 |
| 7 | Pr2 | 8 | 0.252949 | 0.610322 | `0.610322` real | 0.218629 |
| 11 | Pr4 | 12 | 0.265480 | 0.605516 | `0.605516` real | 0.223435 |
| 13 | Pr1 | 14 | 0.217340 | 0.617942 | `0.617942` real | 0.211009 |
| 17 | Pr1 | 18 | 0.233069 | 0.606666 | `0.606666` real | 0.222285 |
| 19 | Pr8 | 20 | 0.246505 | 0.595797 | `0.595797` real | 0.233154 |

(For p≥7 Newton on the eigenbranch found a zero on the real axis at the threshold; for p=5 the crossing
eigenvalue has phase ≈−0.93 and the actual determinant zero moves to `0.626843+0.071498i`, still `Re>1/2`.)

**Interpretation.** `ρ_ρ(δ_AC)` fluctuates around `0.24` with no approach to 1 as p grows; thresholds and
zero real parts sit in `0.60–0.66`, well below `δ_AC=0.82895`. Hence `δ_AC−σ₁(p)` stays near `0.17–0.23` and
shows no sign of tending to 0 — the plan's falsification criterion is **not** met. This is consistent with a
uniform twisted gap and even with a stronger uniform `ρ(δ)≤r₀<1`, but it is a finite-p numerical observation
only. It does not rescue the BGS justification; a proof would require weighted expansion over all irreps
including cuspidal ones. All quoted real parts are above the natural `Re s=1/2` parabolic convergence
threshold; below it the Hurwitz tail is meromorphic continuation, not an absolutely convergent operator
series.

## 4. Lean bracket correction (`ParabolicSubmonoid.lean`)

Round 27's plan asks for a two-sided Lean bracket `0.68<δ_AC<0.72`. That is **false**:
`δ_AC=0.8289509287±2e-9` (Round 26), already excluded by Round 25's finite sub-IFS lower bound `δ_AC>0.80`
and by `λ(0.80,M=80)=1.0689>1`. Existing read-only `ParabolicSubmonoid.lean` proves `Summable (fun w =>
height w ^ (-(49/50 : ℝ)))`, i.e. convergence at `σ₀=49/50=0.98`. Convergence at `σ₀` implies `δ_AC≤σ₀`, so
its rigorous consequence is the **upper bound `δ_AC≤49/50`** (true but weak); it proves neither a lower
bound nor `0.703` nor `0.68..0.72`, and is not a sharp-dimension statement. The honest formalization target
is `[0.80,0.86]` (lower: finite sub-IFS/tail positivity; upper: Round-25 Collatz/tail rational certificate),
or the currently safe weaker target `[0.80,49/50]`. Neither new certificate is in Lean yet; do not state or
encode a false `0.68<δ_AC<0.72` theorem or axiomatize it.

## 5. Proved / numerical / conjectural ledger

**Proved (exact/algebraic).**
- `<A,C>=Γ_θ` is an index-3 lattice containing `Γ(2)`; reductions mod odd p are all `SL2(F_p)`; A,C have
  order p there. No reduction of analytic `u` exists; the skew cocycle `L_{s,p}` and twists `L_{s,ρ}` are
  well defined.
- `{A,C}*` avoiding directed `AC` has abscissa `1/2`; full `{A,B,C}*` has `δ=1` and simple pole at s=1; all
  listed proper submonoids have `δ<1` (no s=1 pole). The Lean file gives `δ_AC≤49/50`. Unweighted expansion
  for `Γ_θ mod p` follows from Selberg/property (τ), not BGS thin-group super-approximation.

**Computer-assisted/numerical.**
- Phase diagram table above, notably `δ_noB2(full)=0.9784356645` and max-A-run sequence; block collocation
  convergence reported.
- Twisted `ρ_ρ(δ_AC)=0.22–0.27`, thresholds `σ_p=0.596–0.658`, zeros/gaps `δ_AC−Re s_res=0.17–0.23` for
  p=5..19 (Steinberg + all principal series; N/M/J convergence checked).
- Round-26 resonance gaps `0.45666` (AC), `0.28093` (AB/BC) and operator eigenvalue-gap proxy table; neither
  establishes 2B in general.

**Conjectural/open.**
- Uniform twisted gap `sup_{p,ρ≠1} ρ_ρ(δ_AC)<1` (including cuspidal reps) and hence any `ε₀>0` for
  `δ_AC−σ₁(p)`; weighted Dolgopyat/expander proof absent.
- Asymptotic resonance gap for AC/AB/BC and all constrained submonoids; exact closed form for `δ_AC`,
  `δ_noB2`, and the max-A-run sequence.
- Any resonance-gap ordering underlying Hypothesis 2B beyond the three mapped operators; hidden resonances
  with `Re s>0.65` in constrained or cuspidal twisted sectors.
- Lean formalization of `[0.80,0.86]` (or `[0.80,49/50]`) via rational certificates; plan's `0.68..0.72`
  bracket must be deleted.

## 6. Reproduce

```
cd ~/newmath/experiments
python3 pythagorean_zeta_round27_congruence.py > output_round27_congruence.txt
```
Runtime ~150 s (NumPy/SymPy/mpmath); writes nothing outside `~/newmath`; `~/lean` was read-only and untouched.
