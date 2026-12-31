# Round 28 — Track 1: Induced (jump) congruence Ruelle operator for `{A,C}*`
**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round28_induced_ruelle.py`.
**Output:** `../experiments/output_round28_induced_ruelle.txt` (exit 0, ~100 s).
**Files read:** `round28/directive.md` (Track 1), `round27/investigation2-bgs.md`,
`round26/frontier3-ruelle.md`, `round25/transfer-subtree-audit.md`,
`experiments/pythagorean_zeta_round26_ruelle.py`, `pythagorean_zeta_round27_congruence.py`,
`output_round27_congruence.txt`. `~/lean` was not modified (read-only).

## 0. Verdict box
1. **Baseline confirmed, with one important qualification.** `<A,C> = Γ_θ = <S,T²>`
   is an index-3 non-uniform **lattice** in `PSL2(Z)` (covolume π, two cusps,
   contains `Γ(2)`), **not** a thin subgroup. Its mod-`p` reductions are all of
   `SL2(F_p)` for p=5,7,11,13,17,19,23,29,31 (BFS orders `p(p²−1)`), and `A,C`
   are unipotent of order `p`. `δ_AC = 0.8289509287 ± 2e-9` is reconfirmed by
   independent scalar computations at p=1 and p=5 (N=10 gives `0.828950928850`).
2. **“BGS congruence spectral gap” is not a valid theorem here.** BGS
   super-approximation concerns unweighted averaging on Zariski-dense thin
   groups. For `Γ_θ`, the unweighted expansion gap is Selberg `3/16`/property
   (τ) for a lattice. The *weighted, u-dependent* twisted Ruelle operator at
   `s=δ_AC` is a different object; uniform positivity of its twisted resonance
   gap is an independent weighted-Dolgopyat-type statement, not supplied by
   BGS or Selberg. Track 1's assumptions are meaningful only as a numerical
   conjecture/test, not as a consequence of BGS.
3. **Exact induced operator implemented.** The block operator on `C^m A^n`
   (`m,n≥1`) is strictly contracting and removes the parabolic fixed orbits.
   Because `A^p=C^p=I` in `SL2(F_p)`, all `ρ(A)^n, ρ(C)^m` tails are p-periodic
   and collapse exactly to finite sums of Hurwitz zeta values; the `m>M` tail
   is expanded in `w=1/(m+a0)` and summed mod p, with closed-form analytic
   tail. The periodic unipotent tails have **only** Hurwitz poles at
   `2s+k=1`, i.e. `s=(1−k)/2`, with residue the projector `P_A` (and `P_C`):
   these lie at the absolute-convergence boundary `Re s=1/2` and further left,
   not at interior resonances. All reported roots have `Re s>0.54`.
4. **Round 27 resonance values have a real audit error.** For p≥7 Round 27
   reported `s_res = σ_thr`, the real point where the spectral radius crosses
   1 (`|λ|=1`). At that point the maximizing eigenvalue is complex (phases
   ≈ −1.43, +1.45, −1.39 for p=7,11,19), so `det(I−L_{s,ρ})` does **not**
   vanish. Genuine zeros `σ₁(p)` of the Fredholm determinant are lower in real
   part; corrected gaps `Δ_p=δ_AC−Re σ₁(p)` are larger by ~0.015–0.042.
   (For p=5 Round 27 did find the true complex zero `0.626843±0.071498i`.)
5. **Corrected leading twisted zeros and gaps (p=5..31).** Using the worst
   principal/Steinberg sector at each p and Newton on `det(I−L)=0` at
   N=6,M=12,J=5 (error ≤ ~2e-6):

   | p | sector | dim | `ρ_ρ(δ)` | `σ_thr` | `σ₁(p)` | `Δ_p` |
   |---:|---|---:|---:|---:|---|---:|
   | 5 | Pr1 | 6 | 0.220255 | 0.657666 | `0.626844±0.071498i` | 0.202107 |
   | 7 | Pr2 | 8 | 0.252949 | 0.610322 | `0.594636` | 0.234315 |
   | 11 | Pr4 | 12 | 0.265479 | 0.605516 | `0.584259` | 0.244692 |
   | 13 | Pr1 | 14 | 0.217340 | 0.617942 | `0.575843±0.075982i` | 0.253108 |
   | 17 | Pr1 | 18 | 0.233071 | 0.606666 | `0.588174±0.064414i` | 0.240777 |
   | 19 | Pr8 | 20 | 0.246505 | 0.595797 | `0.576706` | 0.252245 |
   | 23 | Pr8 | 24 | 0.222963 | 0.579872 | `0.567437` | 0.261514 |
   | 29 | Pr10 | 30 | 0.241275 | 0.589967 | `0.565142` | 0.263809 |
   | 31 | Pr8 | 32 | 0.213600 | 0.555467 | `0.541799` | 0.287152 |
6. **Falsification outcome.** `Δ_p` stays a stable positive floor `0.202–0.287`
   over p=5..31; no drift to 0. `ρ_ρ(δ)` stays `0.214–0.265` with no trend
   toward 1. The specific “Δ_p→0” concern is **not supported numerically**.
   This is not a proof of a uniform `ε₀`.
7. **Representation scope.** Direct construction covers Steinberg and all
   principal series (quadratic reducible principal included, spectrum union).
   For p=5,7,11,13,17 we additionally decomposed the module
   `V=Ind_U1 ⊕ Ind_Uψ ⊕ Ind_Uψ^ν` (ν non-square) by central class sums into
   all `p+4` isotypic sectors, i.e. **all irreps** including discrete series.
   In every case the largest `ρ_sector(δ)` equals the direct principal/Steinberg
   maximum (omitted discrete sectors never dominate at s=δ_AC for p≤17).
   For p≥19 discrete sectors were not individually tested (honest caveat).
8. **Raw collocation defect verified.** Uninduced two-branch Chebyshev
   collocation at s=δ (p=5 Pr1) has `max|λ|=1.000285` with 8 eigenvalues within
   0.05 of 1 at N=20 (10 at N=30): the expected non-compact parabolic pollution.
   The induced block operator is compact and converges cleanly.

## 1. Baseline audit and what “congruence spectral gap” can mean
**Exact lattice facts (proved).** With `S=[[0,-1],[1,0]]`, `T=[[1,1],[0,1]]`,
`C=T²`, `A=T²S`, so `<A,C>=<S,T²>=Γ_θ`, index 3 in `PSL2(Z)`, conjugate to
`Γ0(2)` (not `Γ0(4)`), covolume π, two cusps, order-2 torsion. Since it is the
preimage in `PSL2(Z)` of a subgroup of order 2 in `PSL2(F_2)`, it contains
`Γ(2)`, which surjects onto `SL2(F_p)` for odd p. Script confirms mod-p group
orders equal `p(p²−1)` for all nine primes, with `ord(A)=ord(C)=p` (unipotent).
**δ_AC (confirmed).** Induced block operator `C^m A^n` with exact n-Hurwitz
sum and m-tail gives scalar roots: N=5 `0.828951411562`; N=6 `0.828950926311`;
N=8 `0.828950923861`; N=10,M=30,J=10 `0.828950928850`, matching Round 26's
adopted `0.8289509287 ± 2e-9`. Periodic p=5 grouping agrees with p=1 to
`<1e-12` (operator matrices to `9.2e-14`).
**Three distinct “congruence gap” notions.**
- *(i) Unweighted lattice expansion:* `SL2(F_p)` Cayley/Hecke gap from
  `Γ_θ`; follows from Selberg `3/16`/property (τ), uniform in p, unrelated to
  the weighted transfer operator. Calling this “BGS for a thin group” is wrong.
- *(ii) Twisted Ruelle resonance gap:* for each nontrivial irrep ρ of
  `SL2(F_p)`, `det(I−L_{s,ρ})` has a rightmost zero `σ₁(ρ)`, and
  `Δ_p = δ_AC − max_{ρ≠1} Re σ₁(ρ)`. This is the meaningful (and numerically
  testable) congruence spectral gap for the dynamical cocycle.
- *(iii) Spectral-radius proxy:* `ρ_ρ(δ)=ρ_spec(L_{δ,ρ})<1`; the real point
  where `ρ_s=1` is a unit-circle crossing of `|λ|`, **not** a zero of
  `det(I−L)` unless `λ=+1`. Round 27 conflated (iii) with (ii).
**Well-posedness.** The real analytic coordinate `u∈[0,1]` has no reduction
mod p; what exists is the skew-product cocycle on `[0,1]×SL2(F_p)`,
`(L_{s,p}Φ)(u,g)=Σ_{a=A,C}|F_a'(u)|^s Φ(F_a u,\bar a g)`, Fourier-decomposed
into twisted operators `L_{s,ρ}` on `[0,1]→V_ρ`. The representation space and
column/transpose convention are specified in §2. This is well-defined; the
“BGS implies uniform gap” proof idea is not valid.

## 2. Exact induced jump operator and periodic-Hurwitz tails
**Induced blocks (proved algebra).** Parse mixed words at `C→A` transitions as
`C^m A^n`, `m,n≥1`, with `F_{A^n C^m}=F_A^n∘F_C^m`, matrix `M_w=A^n C^m`. Put
```
A_m(u)=1+u(2m−1),  B_m(u)=1+2mu,  R_m=B_m/A_m,
D_{n,m}=n A_m+B_m=A_m(n+R_m),  |F_{A^n C^m}'(u)|=D_{n,m}^{-2},
1−F_{A^n C^m}(u)=1/(n+R_m).
```
On `y=1−u∈[0,1/2]`, expanding `f(1−y)=Σ_k c_k y^k`, the `n`-sum is exact in
Hurwitz zeta for `Re z>1` (`z=2s+k`):
```
Σ_{n≥1} ρ(A^n)(n+R)^{-z} = p^{-z} Σ_{r=1}^p ρ(A^r) ζ(z,(r+R)/p).
```
The pure `C`-run jump tail similarly reads, with `ρ(C)^k` `p`-periodic,
```
Σ_{k≥1} ρ(C)^k |(F_C^k)'(u)|^s
 = (2u)^{-2s} p^{-2s} Σ_{r=1}^p ρ(C^r) ζ(2s,(r+1/(2u))/p),
```
and symmetric `A`-runs in `y=1−u` give `(1+ny)^{-2s}`. For the `m>M` tail,
set `a0=(1−u)/(2u)`, `w=1/(m+a0)`, `δ=1/2`; expand
`ζ(z,(r+1+δw)/p)=Σ_j (−1)^j(z)_j/j! δ^j w^j ζ(z+j,(r+1)/p)` and use
```
Σ_{m>M, m≡r' mod p} (m+a0)^{-(2s+j)}
 = p^{-(2s+j)} ζ(2s+j,(m0(r')+a0)/p),
```
with `m0(r')` the smallest integer `>M` congruent to `r'` mod p. The script
implements this vectorized; scalar p=1 vs p=5 operator equality is `9.2e−14`.
Column-vector convention uses `ρ(M_w)^T`; since `M_w=A^n C^m`, the built
coefficient is `(ρ(C)^m)^T (ρ(A)^n)^T`, the correct composition order.
**Poles from finite-order unipotents (exact analysis).** `ζ(z,q)` has a simple
pole at `z=1` with residue 1. Because `A^p=C^p=I`,
`Σ_{n≥1}ρ(A^n)(n+R)^{-z}` has a simple pole at `z=1` with residue
`p^{-1}Σ_{r=1}^p ρ(A^r)=P_A` (the projector onto `A`-invariant vectors).
In the block at `z=2s+k`, these are poles at `s=(1−k)/2`: `1/2, 0, −1/2,…`.
Analogous poles arise from the `m`/`C` sum with residue `P_C`. For the
trivial representation `P_A=P_C=1`, giving the genuine parabolic boundary
`Re s=1/2`. For nontrivial principal/Steinberg reps `P_A,P_C` are nonzero,
so the meromorphic continuation has a pole at `Re s=1/2`; this is a boundary
pole, not a resonance above `Re s=1/2`. All roots reported below have
`Re σ₁ > 0.54 > 1/2`, inside the absolutely convergent operator domain.
**Representation audit.** Principal series `Ind_B^χ_k` (`k=1..(p−1)/2`, dim
`p+1`) and Steinberg (dim p, projected from permutation rep on `P¹(F_p)`) were
tested for homomorphism/unitarity/order: max hom error `1.4e−15`, unitarity
`2.3e−16`, `A^p/C^p=I` error `4.8e−15`. Missing direct reps are discrete
series dim `p−1` (and quadratic split dim `(p−1)/2`). For p=5,7,11,13,17 the
full module `V=Ind_U1⊕Ind_Uψ⊕Ind_Uψ^ν` (dim `3(p²−1)`, ν non-square) gave
exactly `p+4` isotypic sectors under a random central class-sum operator; the
largest nontrivial `ρ_sector(δ)` matched the direct principal/Steinberg max to
all printed digits (`0.22025183, 0.25294935, 0.26548012, 0.21734001,
0.23306942`). Thus no hidden discrete-series dominance at `s=δ_AC` for p≤17.

## 3. Leading nontrivial resonances and congruence gaps
**Method.** For each p in {5,7,11,13,17,19,23,29,31}: evaluate `ρ_ρ(δ)` at
N=5,M=10,J=4 for all direct candidates, pick the worst; find the real spectral
radius crossing `σ_thr` (`ρ_ρ(σ_thr)=1`); then solve `det(I−L_{s,ρ})=0` by
complex Newton from seeds near the crossing (including complex offsets), refine
the best root at N=6,M=12,J=5, and set `σ₁(p)` = rightmost found zero with
`Re>0.5` (all zeros found are in the absolutely convergent region). The table
in §0 records the results; `σ_thr` is shown for comparison but is **not** the
resonance for p≥7.
**Round 27 errata.** In Round 27's table p=5..19, the column `s_res` equals
`σ_thr` for p=7,11,13,17,19, while the crossing eigenvalues have phases
`−1.43, +1.45, −1.06, +0.87, −1.39` (not 0). Actual leading zeros are
`0.594636` (p=7), `0.584259` (p=11), `0.575843±0.075982i` (p=13),
`0.588174±0.064414i` (p=17), `0.576706` (p=19), so Round 27's quoted gaps
`0.218629, 0.223435, 0.211009, 0.222285, 0.233154` must be replaced by
`0.234315, 0.244692, 0.253108, 0.240777, 0.252245`. Only the p=5 complex root
was correct there. The error is caused by equating `|λ|=1` with `λ=1`.
**Falsification.** Across p=5..31, `Δ_p` has min `0.202107` and max `0.287152`
(sequence increasing roughly from 0.202 to 0.287 after p=5, no decay to 0),
while `ρ_ρ(δ)` has range `0.2136–0.2655` with no drift toward 1. Hence the
directive's drift-to-zero falsification test is **failed to falsify**: observed
numerics show a positive floor. However this is finite-p finite-N evidence.
**Honest limits/no uniform proof.** For p≥19 only principal+Steinberg sectors
were tested (full irrep decomposition verified only p≤17); leading zeros were
searched in the worst `ρ(δ)` sector and near the real crossing, not exhaustive
over all high-Im complex zeros or all sectors; and the weighted noncommutative
Dolgopyat/expander estimate remains absent. Therefore no theorem
`inf_p Δ_p ≥ ε₀ > 0` is proved; the exact obstruction is the lack of a
uniform weighted twisted Ruelle gap (BGS/Selberg only control unweighted
finite-group expansion), plus the untested discrete-series/high-frequency
sectors for p≥19. Below `Re s=1/2` the operator is a meromorphic continuation
and zeros there would need separate zeta-renormalization.

## 4. Convergence, stability, and raw-collocation comparison
- Scalar δ_AC convergence: N=5 error `~5.5e−7`, N=6 error `~2.4e−9`,
  N=8 error `~4.8e−9`, N=10 matches adopted to `~1e−10`.
- Twisted roots at N=4,5,6 and M/J checks (table in output):
  p=5 Pr1: `0.6268418+0.0714911i` → `0.6268426+0.0714978i` →
  `0.6268440+0.0714977i`; p=13 Pr1: `0.5758406+0.0759761i` →
  `0.5758451+0.0759822i` → `0.5758429+0.0759820i`; p=19 Pr8:
  `0.5767058` → `0.5767077` → `0.5767061`; p=31 Pr8:
  `0.5417948` → `0.5417984` → `0.5417988`. N=6,M=12,J=5 vs N=6,M=15,J=6
  agrees to `<1e−8` in all tested cases. N=5→N=6 root shifts are `0.2–2.3e−6`.
- Raw uninduced twisted collocation (p=5 Pr1 at s=δ_AC): N=20 gives
  `max|λ|=1.000285`, 8 eigenvalues within 0.05 of 1, min`|1−λ|=0.0003`;
  N=30 gives `max|λ|=1.000202`, 10 near 1, min `0.0002`. This confirms the
  parabolic pollution and justifies the induced block operator.
- Periodic pure C-run check (p=5 Pr1, u=0.37, 200 blocks): finite block sum
  equals Hurwitz finite-block sum to machine precision (`6.7e−16`; script also
  notes asymptotic tail beyond k=500 is ~0.042 at s=δ, supplied analytically).

## 5. Proved / numerical / interpretive ledger
**Proved (exact algebra / identities).**
- `<A,C>=Γ_θ` is an index-3 lattice in `PSL2(Z)` containing `Γ(2)`; mod odd p
  reduction is `SL2(F_p)`, `A,C` unipotent of order p.
- No reduction of analytic `u`; twisted cocycle `L_{s,ρ}` is well-defined.
- Induced block identities, pure C/A-run Hurwitz identities, and periodic
  p-grouping are exact for `Re s>1/2`; Hurwitz poles at `s=(1−k)/2` with
  residues `P_A,P_C` are boundary/continuation poles, not interior resonances.
- Full-irrep module decomposition for p=5,7,11,13,17 gives all `p+4` isotypic
  sectors and shows omitted discrete sectors do not dominate `ρ(δ)` there.
**Numerical (computer-assisted, finite truncation).**
- `δ_AC=0.8289509287±2e-9` reconfirmed; scalar periodic p-independence.
- Corrected twisted leading zeros `σ₁(p)` and gaps `Δ_p` for all nine primes
  (table §0), with convergence N=4..6/M,J checks and root error `~2e−6`.
- `Δ_p ∈ [0.202,0.287]` stable positive floor; `ρ_ρ(δ) ∈ [0.214,0.265]`.
- Raw uninduced collocation parabolic cluster defect observed.
- Round 27 resonance table corrected (spectral crossing ≠ determinant zero).
**Interpretive / conjectural / open.**
- Uniform twisted resonance gap `inf_p Δ_p > 0` (and its weighted Dolgopyat
  proof) remains open; BGS thin-group super-approximation is not applicable.
- Hidden high-frequency or discrete-series resonances for p≥19 are not
  excluded numerically; all-irrep check was done only p≤17.
- Meaning of meromorphic continuation below `Re s=1/2` and possible
  zeta-renormalized zeros remain open, as in Round 26.
- Directive overclaims corrected: “BGS congruence gap” (invalid), “σ_res =
  spectral-radius crossing” (only for λ=1), and “uniform positive floor”
  (observed numerically, not proved).

## 6. Reproduce
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round28_induced_ruelle.py > output_round28_induced_ruelle.txt
```
Runtime ~100 s (NumPy/SymPy/SciPy/mpmath; single-thread BLAS env set by script);
writes nothing outside `~/newmath`; `~/lean` was never modified.
