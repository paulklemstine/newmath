# Round 35 baseline audit — PART I claims, PART II feasibility, and cautions

**Date:** 2027-01-01.
**Scope:** independent audit of `round35/directive.md` PART I against the repository (Rounds 1–34) and audit of PART II Tracks 1–5.
**Read-only boundary:** `/home/raver1975/lean` was never modified; `git -C /home/raver1975/lean status --short` is empty. All outputs are under `/home/raver1975/newmath/round35` or `/home/raver1975/newmath/experiments` with prefix `round35`.
**Script / output / JSON:** `experiments/round35_baseline_audit.py` → `experiments/output_round35_baseline_audit.txt` → `experiments/round35_baseline_audit.json`: **103 checks, 103 passed, 0 failed**.
**Snapshot caveat:** at audit start the Lean tree had exactly the baseline 24 `BerggrenZeta` + 13 `Prove2meBridge` = 37 directive modules. During the audit, concurrent Round35 Track-1 agents created the three new modules `BrandtLevel14Commutativity.lean`, `SchottkyGenus4Gram.lean`, and `MacWilliamsDualCertificate.lean`, so the observed tree at script end was 26+14=40 files (all scanned, no forbidden declaration tokens). Their Round35 builds/axioms were not yet available and are not part of this baseline audit.

## 0. Verdict box

1. **Recurring false items and current directive.** `Z_T(2)=0.05684015` is absent; the true value is `0.0568403090661582444309459705992… = 6G/π²−1/2`. The stale `δ_AC≈0.703` and “certified two-sided Lean bracket” appear only inside the directive’s own “false” sentence; actual `δ_AC=0.8289509286538316` (`0.8289509287±2e-9`), and `ParabolicSubmonoid.lean` proves only the upper bounds `height^-(19/20)` and `height^-(49/50)`, no lower bound or bracket. PART I no longer repeats the `τ(p)+p^10+p^11` Saito–Kurokawa formula; it prints the correct `a_p(E4E6Δ)+p^10+p^11=2784,107352` and “NOT τ(p)”.
2. **Dangerous omissions / imprecision remaining in PART I.** Item 2 lists `D=5,23,31,47,71` without the prior “D=5 not entire” caveat: the D=5 class-labelled difference is **not entire** (value `0.68501710505369` at `s=1`, pole at `s=2πi/log2`), `TwinForestD5` is a finite `ZMod 2` model, and `D=31` has no dedicated Lean file (only `GenericPoleCancellation.modelD31`). Item 4 still says “Python S12/S16/S18/S22/S24 over Q(√144169)”: only `S24` is 2-dimensional over `Q(√144169)`; `S12,S16,S18,S22` are 1-dimensional rational spaces, and `S28` is over `Q(√18209)`.
3. **Lean baseline is real but finite-scope.** All 24+13 baseline modules exist; Round34 logs record `8051`/`8732` build jobs and `283`/`158` axiom-checked declarations, all using only `[propext, Classical.choice, Quot.sound]`, with no `sorryAx`/`trustCompiler`. Many theorems are finite/algebraic models, not analytic all-`n` or global theorems.
4. **All Round34 headline numbers and LP/genus numbers reproduce** from their outputs/JSON and from independent checks in the audit script (§1). In particular the 8D/24D MacWilliams tables, genus-4 D4 counts, genus-3 Miyawaki constants, Faure `<r>` values, and cavity-QED shifts all match.
5. **PART II is feasible, with hard corrections.** Brandt level-14 matrices are `B(3)=[[1,3],[3,1]]`, `B(5)=[[3,3],[3,3]]` (`a_3=-2, a_5=0`). Three-loop Leech minimum is `det(2T3)=32` (not 8), attained by Gram `[[4,-2,-2],[-2,4,0],[-2,0,4]]`; rootful minimum is `4`, ratio `8`. The Round34 LP output contains only the scalar dual multiplier `y` and derived bounds—not `A,b,c,x`—and no JSON. Round34 cavity JSON stores mode diagnostics only, not the sampled `ψ_m(x,y)` arrays. Hofstadter flux `1/3` on `16×16` is incompatible with a periodic torus (`ΦL²=256/3`).

## 1. PART I claim-by-claim audit

| PART I claim | Actual verified | Evidence | Status / correction |
|---|---|---|---|
| §1 `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`; det `+1,+1,−1`; `N_A²=N_C²=0` | Exact | audit §B | **TRUE** |
| §1 `Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4})`, `Res_{s=1}=π` | `L(1,χ_{-4})=π/4`; `4·(π/4)=π` | audit §B; `ClosedForm.lean` | **TRUE** |
| §1 `Z_T(s)=[1/(2(1+2^{-s}))](ζL/ζ(2s)−1−2^{-s})` | Evaluates to `0.0568403090661582444309459705992…`; numeric omitted in directive | audit §B | **TRUE**; if printed use this value, never `0.05684015` |
| §1 Perron leakage `O(X^{1/2}/(1+|t|))` | `|Re(...)|≤πX^{1/2}/√(1/4+t²)`; grid max ratio 1 | `round34/baseline-audit.md`; `PerronKernel.lean` | **TRUE** (constant explicit) |
| §1 Rational Scale Principle `Z_{H^α}(s)=Z_H(αs)` | Definitional under repo convention | `round34/baseline-audit.md` | **TRUE by definition**; analytic functoriality not formalized |
| §2 pole-cancellation modules `NonAbelianTraceCancellation`, `FiniteAbelianPoleCancellation`, `GenericPoleCancellation` | Present; finite-group linear algebra with abstract residue | audit §A/§B; `Prove2meBridge/*.lean` | **TRUE**; finite algebra only |
| §2 `D=5,23,31,47,71` | D5 difference `2L(s,χ_{-4})L(s,χ_5)/[(1−2^{-s})(1+5^{-s})ζ(2s)]`; value `0.68501710505369` at `s=1`; pole `2πi/log2`; `TwinForestD5` has `abbrev ClassGroup5 := ZMod 2`; D23/47/71 files exist; **D31 has no dedicated file**, only `GenericPoleCancellation.modelD31` | audit §B; `TwinForestD5.lean`; `GenericPoleCancellation.lean` | **INCOMPLETE/CAUTION**: D=5 is **not entire**; D=31 only generic model; do not upgrade to analytic theorems |
| §3 IFS `g_C=x/(1+2x)` on `[0,1/3]`, `g_B=1/(2+x)` on `[1/3,1/2]`, `g_A=1/(2−x)` on `[1/2,1]` | These are the **images** of `[0,1]`; maps are defined on `[0,1]` | audit §B | **AMBIGUOUS wording**; say images |
| §3 “two-sided Lean bracket δ_AC≈0.703<1” quoted as false | Actual `δ_AC=0.8289509286538316` (`0.8289509287±2e-9`); `0.703` is wrong by `0.12595`; `ParabolicSubmonoid` proves only `Summable height^-(19/20)` and `-(49/50)`, no lower-bound/bracket theorem | audit §B; `round32_phase_weyl.json`; `ParabolicSubmonoid.lean` | **QUOTED CLAIM FALSE**; bracketed correction is correct; never reprint as fact |
| §3 `δ_AB=0.719498024836644`, `δ_no_run=0.398073004662983` | JSON: `0.7194980248366437`, `0.3980730046629834` | audit §B | **TRUE numerically** |
| §3 Selberg lengths det+1 `2 arccosh(|tr|/2)`, det−1 `2 arcsinh(|tr|/2)` | `B: 1.7627471740`, `AB: 2.8872709504`, `AC: 2.6339157938`; `A,C` parabolic length 0 | audit §B | **TRUE for hyperbolic words**; `|tr|>2` needed only for det+1 |
| §4 quaternion forms: raw diffs `4f11, 6f14, 4f15`; Q11/Q14 counts | Q11 counts `(4,4,8,20)/(0,12,12,12)`, diff `4f11`; Q14 counts `(6,0,6,6)/(0,6,18,0)`, diff `6f14=(6,-6,-12,6)`; `f14=q−q²−2q³+q⁴+0q⁵+2q⁶+q⁷…` | audit §B | **TRUE**; Lean finite `n≤4` counts |
| §4 `C8=11520t^8−16128t^6+6720t^4−840t²+15`; `P8` root value 103680; theta shell 24,883,200; `S12/S16/S18/S22/S24` over `Q(√144169)`, `S28` over `Q(√18209)` | `C8(1)=1287`; `16(2·1287+112·18+126·15)=103680`; `240·103680=24883200`; only `S24` is 2D over `Q(√144169)`, `S12,S16,S18,S22` rational 1D; S28 over `Q(√18209)` | audit §B; `output_round28_e8_tower.txt`; `output_round30_s28_gkp.txt` | **PARTIAL**: fix the field statement for S12–S22; P8 vs shell distinction is correctly stated |
| §4 `SymplecticHermiteLadder` values `1<2/√3<√2<2<4`; Leech shell3 `16,773,120` | Values exact but are ordinary Hermite invariants; Leech `q^3=16,773,120`; 11-design is classical property | `round34/baseline-audit.md`; `ERRATA.md` §13 | **TRUE values**; name misleading; no Leech construction in Lean |
| §4 SK: `χ10/χ12` lifts of weight18 `E6Δ`/weight22 `E4E6Δ`; `a_p+p^10+p^11=2784,107352` at p=2,3, NOT `τ(p)` | `E4E6Δ` coefficients `(1,-288,-128844,-2014208)`; `−288+2048+1024=2784`, `−128844+177147+59049=107352`; `τ` formula gives false `3048,236448`; `E6Δ` gives `240,21960` | audit §B; `output_round33_genus2_narain.txt` | **TRUE as current**; old τ formula false |
| §4 Round33 8D LP: radial `L_k^(3)`, 20-point grid, `F_LP≥F_E8`, min gap `1.0889256e-3` | 20 rows parsed, `F_LP≥F_E8` 20/20, min `1.0889256e-3` at `(.15,.15)` | audit §C; `output_round33_macwilliams_gkp.txt` | **TRUE numerically**; GKP/fundamental-domain relaxation only |
| §4 Round34 24D LP: radial `L_k^(11)`, `F_LP≥F_Λ24`, min margin `4.49513e-5`; max primal-dual `9.895e-15` normalized; exact certificates at 2 points; mean rel gaps `0.232689` vs `0.102133` | 20 rows parsed; min margin `4.49513e-5` at `(.15,.15)`; max unnormalized gap `5.768e-17`; normalized `9.895e-15`; `shells=2000 violations=0` twice; mean relative gaps match; `Λ24` tighter only 4/20 (all `σ=.15`) | audit §C; `output_round34_leech_macwilliams.txt` | **TRUE numerically**; exact `Fraction` certificates certify the rounded finite LP/bounds, not transcendental kernel without interval arithmetic |
| §4 genus2 `E8²−D16+` unweighted genus-2 theta equal | Verified `0` differences on 76 T in Round32; both genus-1 theta `E4²` | `round32/track3-gkp-siegel.md` | **TRUE** |
| §5 Round34 2D cavity-QED: open-vs-closed `σ_DC +12.265%` g=.25 (p=.0078), `+13.695%` g=.50 (p=.0156); vs matched single max σ `2.038%`, IPR20 `1.869%`; flat null `23.894%`; pure pole `0.005%`; checks pass | JSON confirms all. **Caveat:** `D2_scale` vs matched single is `21.664%` (>5%) at g=.50, so “all <5%” is only true for σ/IPR20, not all observables; H5A verdict is MIXED / 3-aperture-specific NOT ESTABLISHED | audit §C; `round34_cavity_qed_2d_ldos.json` | **TRUE as stated per observable**; carry 3-aperture-specific negative verdict |
| §6 Lean inventory `37 modules` = 24 BerggrenZeta + 13 Prove2meBridge | All 37 baseline modules present; current tree 40 due to concurrent Round35 writes; forbidden-token scan clean; Round34 logs 8051/8732 jobs and 283/158 declarations standard axioms only | audit §A; `round34/output_round34_lean_track1_*` | **TRUE baseline**; snapshot caveat for the 3 new Round35 modules |

### 1.1 Independent summary of key recomputed values

- `Z_T(2)=0.0568403090661582444309459705992…`; `L(1,χ_{-4})=π/4`; `Res=π`.
- `δ_AC=0.8289509286538316`, `δ_AB=0.7194980248366437`, `δ_no_run=0.3980730046629834`.
- SK eigenvalues: `2784, 107352`; false τ values: `3048, 236448`; χ10: `240, 21960`.
- `S8(Sp_{2g}(Z))` dimensions `(1,0,0,1)` for `g=1..4`; `S12(Sp6(Z))` 1D.
- 8D LP minimum gap `1.0889256e-3` at `(0.15,0.15)`; 24D LP min margin `4.49513e-5`; 24D Status all 0; 24D exact certificates at `(0.15,0.20)` and `(0.30,0.35)`.
- Genus-4 D4: `r_{E8²}=7,257,600`, `r_{D16+}=2,096,640`, diff `5,160,960`; ratios `1,-1,2,6,-12,40`.
- Genus-3: `15Θ_D24+−23Θ_E8³+8Θ_Λ24 = 529,920(X12^(3)+70F12^(3))`; Siegel operator `529,920χ12`; cusp part `37,094,400 F12^(3)`.
- Faure: `W_AC` 137 heights `<r>=0.535991` CI `[0.496437,0.576296]`; `W_no_run` 37 heights `<r>=0.558580` CI `[0.482143,0.638130]`; extended 81 `<r>=0.595268`; `Δ_17=0.183583189175`, `Δ_19=0.157718695748`, min p=5..19 `0.105806179622` at p=5; null max `|Δ|=0`, max `|λ−1|=5.109e-15`.

### 1.2 Recurring false / dangerous items quick checklist

| Item often misquoted | Correct value / statement | Directive check |
|---|---|---|
| `Z_T(2)=0.05684015` | `0.0568403090661582444309459705992… = 6G/π²−1/2` | Stale value absent from Round35 PART I |
| `δ_AC≈0.703`, “two-sided Lean bracket” | `δ_AC=0.8289509286538316` (`0.8289509287±2e-9`); Lean only `≤19/20` (and `49/50`) | Appears only as quoted false claim; do not reuse |
| `D=5` difference entire | **Not entire**: `0.68501710505369` at `s=1`; pole `s=2πi/log2`; `TwinForestD5` finite `ZMod 2` | Current item 2 omits the caveat; flag |
| `D=31` dedicated module | No `DihedralForestD31.lean`; only `GenericPoleCancellation.modelD31` | Current item 2 lists D=31 generically; flag |
| `λ_{χ12}(T(p))=τ(p)+p^10+p^11` | Correct: `a_p(E4E6Δ)+p^10+p^11 = 2784,107352`; τ formula gives false `3048,236448` | Directive now correct and says “NOT τ(p)” |
| `S12/S16/S18/S22/S24 over Q(√144169)` | Only `S24` is 2D over `Q(√144169)`; `S12,S16,S18,S22` rational 1D; `S28` over `Q(√18209)` | Still imprecise in item 4; flag |
| `P8=103680` as theta coefficient | `103680` is zonal root value; theta shell coefficient is `240·103680=24,883,200` | Directive states both correctly |
| Lean inventory `37` | Baseline `24+13=37` present; Round35 concurrent writes bring current tree to `26+14=40` | Baseline TRUE; verify Round35 build/axioms separately |
| 3-loop Leech gap `8` (guess) | `min det(2T3)=32`; rootful min `4`; ratio `8` | Correct in §3 below |

## 2. Track 1 audits

### 2.1 `MacWilliamsDualCertificate.lean`
- **Weak-duality statement is correct.** For `A∈M_{m×n}(ℚ)`, `b∈ℚ^m`, `c∈ℚ^n`, `x≥0`, `Ax≤b`, `y≥0`, `A^T y≥c`:
  `c^T x ≤ (A^T y)^T x = y^T(Ax) ≤ y^T b = b^T y`.
  Checked on 200 random rational feasible instances; no sign or transpose error. Note this is a generic finite-dimensional LP fact (Farkas/weak duality) and is not by itself a quantum-information theorem.
- **Printed exact fractions.** `output_round34_leech_macwilliams.txt` §5 (lines 123–169) prints:
  `PI_LO=3141592653589793238462643383279/10^30`, `PI_UP=39269908169872415480783042291/12500000000000000000000000000` (`UP−LO=1e-30`);
  benchmark 1 `(Δ,σ)=(.15,.20)`: `alpha_frac=5009/400`, `y_frac=423299135319721/604462909807314587353088`, `F_lo=0.987627464698641`, `F_LP24=0.987627464698640`, `F_hi=0.987627464698641`, `F_shell_upper=1.007858027883`;
  benchmark 2 `(.30,.35)`: `alpha_frac=20441/4900`, `y_frac=8224175597869415/9223372036854775808`, `F_lo=F_LP24=F_hi=0.054391650822327`, `F_shell_upper=0.054749154318`;
  both: `shells=2000 violations=0`, `exact bracket contains D(y_frac): True`, `min(y+z_j−U_j)=0`, `tail_zero_cert=True`.
- **Insufficient standalone data for a concrete LP certificate.** The script saved **no JSON** (no `round34_leech_macwilliams.json`). The output contains no matrix `A`, no `b`, no `c` vector, and no primal `x`; it prints only scalar `y_frac`, `alpha_frac`, π brackets, `F_hi` and `F_shell_upper` fractions and aggregates. The full 10,000-shell LP (`m=10000`) and 2,000-shell rational U_j certificate are deterministic code objects in `pythagorean_zeta_round34_leech_macwilliams.py` (`solve_shell_lp`, `exact_dual_certificate`), involving `exp(-alpha r²)` and rational `U_j=1/S_24(x_j)`. To instantiate Lean weak duality meaningfully, export a small explicit rational `A,b,c,x,y` (e.g., a 4–8 variable rounded sub-LP with exact `Fraction` entries) and certify that instance; do not claim the full transcendental fidelity bound from printed scalar `y` alone. Note `F_shell_upper` is a much looser rational bound (`1.007858` vs `0.987627`; `0.054749` vs `0.054392`).

### 2.2 `SchottkyGenus4Gram.lean`
- `T_D4 = [[2,-1,-1,-1],[-1,2,0,0],[-1,0,2,0],[-1,0,0,2]]` (equivalently `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]`): symmetric, diagonal all 2, leading principal minors `2,3,4,4`, determinant `4`. All positive ⇒ positive definite by Sylvester’s criterion. The directive’s “principal minors 2,3,4,4” is **TRUE** for the star ordering (central node first).
- `GL4(Z)` invariance is exact: `det(U^T T U)=det(U)^2 det(T)=det(T)` since `det U=±1`. Verified on 50 random unimodular products including determinant `−1`; even-lattice diagonal parity (`T_ii∈2Z`, hence all diagonal entries of `U^T T U` even) is preserved. This is a general linear-algebra identity and holds for any symmetric `T4`, not only D4.
- Caution: do not claim this certifies a genus-4 modular form; it is finite matrix algebra plus Sylvester determinants.

### 2.3 `BrandtLevel14Commutativity.lean`
- Derived independently from the level-14 Eichler-order norm forms `Q14_0, Q14_1` (`QuaternionX014.lean`): for `p∤14`, `B(p)_{i0}=Q_i(p)/|O_0^×|` with `Q14_0(1)=6`, `Q14_1(1)=0`, and row sum `p+1`; equivalently `B(p)_{i0}=r_{Q_i}(p)/6`.
  - `p=3`: `Q14_0(3)=6`, `Q14_1(3)=18` ⇒ **`B14(3)=[[1,3],[3,1]]`**; eigenvalues `4` (Eisenstein `(1,1)`) and `−2` (cusp `(1,−1)`).
  - `p=5`: `Q14_0(5)=18`, `Q14_1(5)=18` ⇒ **`B14(5)=[[3,3],[3,3]]`**; eigenvalues `6` (Eisenstein `(1,1)`) and `0` (cusp `(1,−1)`).
- Direct right-ideal enumeration using the Round31 `O_14 = <1, 7i, 3i+j, h>` builders reproduces exactly: `p=3` gives 4 ideals per class with row counts `[1,3]` and `[3,1]`; `p=5` gives 6 ideals per class with rows `[3,3]` and `[3,3]`.
- `B14(3)B14(5)=B14(5)B14(3)=[[12,12],[12,12]]`. Both are symmetric, so left/right convention is unambiguous here. Row sums are `p+1`; the cusp coefficient is `a_3(f14)=−2`, `a_5(f14)=0` (`f14=η(τ)η(2τ)η(7τ)η(14τ)=q−q²−2q³+q⁴+0q⁵+2q⁶+q⁷−…`), and Ramanujan–Petersson holds: `(-2)²=4≤12`, `0≤20`.
- Cautions: these are finite matrices for primes `p∤14`; `B(5)` has rank 1 and eigenvalue 0 (do not assert invertibility). For `p=2,7` dividing the level one must use the level-`14` `U_p`/modified operator, not this formula. The directive’s specification `(p+1, a_p(f14))` and `p∈{3,5}` is **CORRECT**.

## 3. Track 2 audits (genus-4 Schottky / genus-3 Leech gap)

- **GL4(Z) invariance is exact** (as above): `det(U^T T4 U)=det(T4)` for all `U∈GL4(Z)`, and positive definiteness is preserved. The four proposed root Gram matrices are unimodularly inequivalent (distinct determinants): `T_D4=[[2,-1,-1,-1],[-1,2,0,0],[-1,0,2,0],[-1,0,0,2]]` det `4`, `T_A4` (Cartan chain, det `5`), `T_A3⊕A1` det `8`, `T_A2⊕A2` det `9`; all have even diagonal and are positive definite (Sylvester leading minors positive).
- **Genus-4 D4 counts independently reproduced** from exact E8/D16 root coordinates: `r_{E8²}^{(4)}=7,257,600`, `r_{D16+}^{(4)}=2,096,640`, difference `5,160,960`; this agrees with Round34 output and the published Schottky ratios `1,−1,2,6,−12,40`.
- **Genus-3 Leech gap: `min det(2T3)=32`, not 8.** In the repository convention `2T3` is the Gram matrix of `(v1,v2,v3)`. Leech minimal vectors have `v²=4`, so `G_ii=4`; for distinct non-parallel minimal vectors `G_ij∈{−2,−1,0,1,2}` (inner product `±4` means parallel, rank drop). The algebraic minimum positive determinant over all such matrices is `20` at patterns such as `(G_ij)=(-2,-2,-1)`, but no such triple exists in the Leech shell: using exact shell-2 vectors (`196,560` vectors, histogram `{-4:1,-2:4600,-1:47104,0:93150,1:47104,2:4600,4:1}` in standard normalization), for one representative of each pair inner-product class no triple with determinant 20 occurs.
  The minimum realized value is **32**, with explicit exact integer shell vectors indices `(0, 191959, 195667)` and Gram `[[4,-2,-2],[-2,4,0],[-2,0,4]]` (integer dot matrix `[[32,-16,-16],[-16,32,0],[-16,0,32]]`), determinant `32`.
  For comparison, rootful Niemeier lattices have `v²=2`; the A3 root triple Gram `[[2,-1,0],[-1,2,-1],[0,-1,2]]` has determinant **4**, so the Leech/rootful ratio is `32/4=8`.
  This matches the 3D Hermite bound: `det(Gram) ≥ μ³/γ_3³ = μ³/2` (since `γ_3=2^{1/3}`), giving `4` for `μ=2` and `32` for `μ=4`; both are sharp. (The genus-2 analogue in Round33 is `μ²/γ_2²=3μ²/4`, giving `3` and `12`.)
- **H2B caution:** among `E8³, D24+, Λ24` no pairwise genus-1-isospectral pair exists (root counts `720,1104,0`); a nonzero genus-3 cusp combination needs an additional lattice or explicit combination (Round34 already documents this). Round33 genus-2 values and conventions are consistent.

## 4. Track 3 audits (12-mode Leech GKP + Steane)

- **Mapping caveat is real.** Round32 uses `7 * N_SHOTS` independent inner blocks (`X = rng.normal(0, seff, size=(7*N_SHOTS, d))`, reshaped `(N_SHOTS,7)`) because `[[7,1,3]]` Steane needs 7 outer qubits. Its inner block model is `L/2L` characters: a 4-mode E8 block (8 real dims) yields `2^8=256` logical classes (“8 inner logical bits”, i.e. 4 logical qubits) and Round32 uses only two mod-2 functionals `φ_X, φ_Z` per outer qubit. A 12-mode Leech block has 24 real dims and `2^24` classes (24 bits / 12 logical qubits). The directive’s “12-mode Leech Λ24-GKP + [[7,1,3]] Steane” must specify whether it uses 7 Leech blocks (84 modes), or extracts 14 specific mod-2 functionals (7 X/7 Z) from one Leech block; it cannot silently identify one 12-mode block with 7 Steane physical qubits. This is the same ad-hoc mapping boundary flagged in Round32.
- **Thermal noise is not defined in existing code.** Round32 and Round34 GKP code contain no `thermal`, `nbar`, `n_bar` or `n_th` implementation; the only noise is the finite-energy envelope plus pure loss:
  `σ_tot² = σ_0² + sinh(2Δ²)/4 + cosh²(Δ²) γ/(2(1−γ))`, `σ_0=0.25`, `σ_eff=σ_tot/√π`.
  In `[q,p]=i` units with vacuum variance `1/2`, a thermal state of mean photon number `n̄_th` has per-quadrature variance `n̄_th+1/2`; in the alternative vacuum-variance-1 convention, it is `2n̄_th+1`. The excess over vacuum is `n̄_th` in the first convention (so a thermal attenuator with transmittance `1−γ` adds `(1−γ)n̄_th`, not automatically `2n̄_th`), whereas `2n̄_th+1` already includes the vacuum term. Round35 must state which convention is used and how it enters the decoder-rescaled variance; using `2n̄+1` naively in the current vacuum-1/2 code would double-count vacuum.
- **LP ceiling comparison cautions:** 24D LP values in `output_round34_leech_macwilliams.txt` are for the radial shell relaxation at unit covolume (volume 1; volume-8 variants exist), not a bound for concatenated 7-block codes. Round34 already reports that `Λ24` relative gap is smaller than E8 only at `σ=0.15` (4/20) and mean relative gaps `0.232689` vs `0.102133`; therefore “12-mode Λ24 gains threshold over 4-mode E8” is not automatic and must be tested at matched normalization/volume.
- The Round34 exact Leech decoder (`leech_decode_batch`) and shell-2 data exist and are fast enough for the requested MC (`50,000+` shots per point); Round34’s direct-MC cross-checks used 50k/20k samples in seconds.

## 5. Track 4 audits (SFF, number variance, affine p=23)

- **Data availability.** `round34_faure_rmt.json` contains `H4A.sets` with raw `heights` (positive `Im` values) and `methods.power.unfolding` parameters (`C,beta,raw_mean_spacing,normalization_factor`), but not precomputed unfolded arrays. Counts: `W_no_run_T150_band` = 37 heights (max `Im=147.614834`); `W_no_run_T150_extended_Re0.20` = 81; `W_AC_T100_band_N128` = 137 (max `Im=100.096743`). Thus `W_AC` already meets `≥120`, while `W_no_run` leading band does not; Round34 estimates `T≈450`, `N≈500` and `~10^5 CPU-s` or more for `≥80`/`≥120` leading-band levels. The JSON also stores `r_values` and spacing histograms, so a shuffled-spacing null is straightforward.
- **SFF definitions/cautions.** The directive’s `K(τ)=1/N |Σ e^{−iτγ̃_n}|²` is one standard convention, but it must state whether `τ` is in radians or in units of the mean level spacing (`2π` factor). With `N=37` the single-spectrum SFF fluctuates wildly and a Gaussian time-window or ensemble smoothing is mandatory; our diagnostic (unfolded `u_n = normalization_factor·C·t_n^β`, `K(τ)=|Σe^{-2πiτu_n}|²/N`) gives, e.g., `K(0.5,1,1.5)=(0.210,0.210,0.129)` for `W_no_run` vs `(0.345,2.358,0.297)` for `W_AC`, with 200-shuffle null standard deviations of order `0.5–1.0`, illustrating that 37 levels cannot resolve a ramp/plateau. Number variance from sliding windows at `L=10` gives `9.78` (37 levels) vs `5.44` (137 levels), with very few independent windows; report bootstrap/window uncertainties and compare to GOE/GUE/Poisson ensembles at the same `N`.
- **Unfolding caution.** `W_AC` power fit has `β=1.605295`, `W_no_run` `β=1.032331`; linear/log-poly unfolding shifts `<0.002` in `<r>` (Round34), but SFF at small `τ` is more sensitive to the smooth density. Use both power and local/unfolded variants, and preserve the `Re` band definition.
- **Affine p=23 is feasible.** `|SL2(F23)|=23(23²−1)=12144`, and the nonzero dual character orbit is a single orbit of size `p²−1=528` (verified; main lift has no fixed point, null lift `t_g=(M_g−I)v0` has unique fixed point `−v0=(22,21) mod 23`, `t_A^null=(-1,-1)`, `t_C^null=(4,0)`, translation rank 2). Operator dimensions `(N+1)(p²−1)` are `4752, 13200, 17424, 21648` for `N=8,24,32,40`. A representative `top_vals` call at p=23 took about `1.3 s` at N=8 and `3.1 s` at N=40 in this environment (12-worker scan parallelizes over rows). Round34’s `p=17,19` H4B block took `1121.9 s` on 12 workers (p=19 discovery `285.9 s`; p=17 `764.6 s`); p=23 scales roughly by `528/360=1.467` in `d` and will be on the order of ~20–40 minutes with the same grid, so feasible. The finite discovery box `Re∈[0,0.4], Im∈[0,10]` remains a logical limitation (winners at p=5,7,13 had `Im≈8.3–9.8`, near the top edge); extend Im or state the box.

## 6. Track 5 audits (Hofstadter topological lattice in 2D cavity modes)

- **Mode data are NOT in the Round34 JSON.** `round34_cavity_qed_2d_ldos.json` stores `model.cavity.profiles` = per-geometry `profile_ipr` arrays of length 8 and `FD_mode_data` = `fd_ks`, residuals, aperture overlap, top-row RMS; it does **not** store the sampled `ψ_m(x,y)` matrices for `L=20` (`400×8`) or `L=16` (`256×8`). They must be recomputed from `round34_cavity_qed_2d_ldos.py` (`solve_modes`, `sample_profiles`, `normalize_profiles`; FD grid `N=80`, band `k_center=50`), which is cheap. The JSON also contains 2 literal `NaN` tokens (closed-cavity `top_rms_inside/outside`), so it is not strict JSON under default `json.dumps` (Python accepts it; forbid NaN in Round35 outputs).
- **Topological lattice/flux geometry.** With periodic boundary conditions on an `L×L` torus, the flux per plaquette `Φ=p/q` must satisfy `Φ L² ∈ Z` (total flux integer). `L=12` works for both `Φ=1/4` (`36`) and `Φ=1/3` (`48`); `L=16` works for `Φ=1/4` (`64`) but **not** for `Φ=1/3` (`256/3`), unless twisted boundary conditions or a magnetic unit cell of size `q=3` dividing `L` are used. Use `L=12` (or `L=15/18/24`) for `Φ=1/3`, and state the gauge (`e^{2πiΦ …}` phases, Landau/Harper gauge).
- **Bott index definition and audit.** Specify `B=(1/2π) Im Tr log(U V U† V†)` with `U=P e^{2πiX/L}P+(1−P)`, `V=P e^{2πiY/L}P+(1−P)`, the projector `P` (which occupied Hofstadter bands, or the Hermitian part of the coupled electronic system), and periodic torus. Integer quantization `|B−round(B)|<1e−6` only holds inside a spectral gap; define `Δ_top` as the many-body/one-particle spectral gap enclosing the Fermi level, and check stability as the coupling `g_LM` varies. The lattice-coupled system is non-Hermitian if the Round34 complex `ω_m−iγ_m/2` are used; Bott index requires a Hermitian projector—use the closed-cavity Hermitian reference or the Hermitian part and state this explicitly.
- **Uniform-field null control.** The phrase “spatially uniform-field null” is ambiguous: distinguish (i) flat mode coupling `ψ_m(r)=1/√N` (the Round34 `flat_3ap`/`flat_single` null), (ii) spatially uniform magnetic-field null, and (iii) closed-cavity reference. Define which is which, keep the same `Φ`, `L`, `g_LM`, Fermi level and convergence checks, and report parity (both Bott indices quantized and whether the gap closes). No Hofstadter/Bott/Hartree–Fock code exists in the repository yet (checked `round34_cavity_qed_2d_ldos.py`), so Round35 must implement all of it.
- **H5B Hartree–Fock.** Fix filling, spin treatment, interaction convention (`U n_up n_down` on-site Hubbard), double-counting, convergence criterion, and the localization observable before claiming interaction-driven localization; direct HF on 144–256 sites plus 8 cavity modes is cheap (matrix size ~152–264), but self-consistency and the Hermiticity/particle-number/trace checks must be logged.

## 7. Consolidated cautions and contradictions

1. **Never reprint** `Z_T(2)=0.05684015`, `δ_AC=0.703`, or “two-sided Lean bracket”; use `0.056840309066158…`, `0.8289509287±2e-9`, and `δ_AC≤19/20` (Lean upper bound only).
2. **D=5** is listed in the pole-cancellation hierarchy but is **not entire** (`0.68501710505369` at `s=1`, pole at `2πi/log2`); `D=31` has no dedicated module. Keep the caveat explicit in any restatement.
3. **Saito–Kurokawa** uses `a_p(E4E6Δ)+p^10+p^11` (`2784, 107352`), never `τ(p)+…` (`3048, 236448`).
4. **E8 tower fields:** only `S24` needs `Q(√144169)`; `S12,S16,S18,S22` are 1-dimensional rational; `S28` needs `Q(√18209)`. `P8=103680` is the zonal root value; theta shell coefficient is `24,883,200`.
5. **LP exactness:** the Round34 output has no explicit `A,b,c,x`; recompute/export a small rational LP before Lean instantiation. A `Fraction` certificate certifies the rounded finite LP/bounds, not the transcendental kernel without interval arithmetic; `F_LP` is a GKP/fundamental-domain relaxation, not the full non-lattice MacWilliams cone.
6. **Genus-3 Leech:** minimum `det(2T3)=32` (explicit Gram `[[4,-2,-2],[-2,4,0],[-2,0,4]]`), rootful minimum `4`; ratio `8`. Do not confuse the Fourier index `T` with the vector Gram `2T`; state the convention.
7. **Track3 mapping/thermal:** one 12-mode Leech block has `2^24` mod-2 classes, not 7 outer qubits; specify 7 blocks or 14 functionals. Thermal noise `n̄_th` is not implemented in Round32/34; `2n̄+1` is the vacuum-1 convention, while the code uses vacuum `1/2` where a thermal state has variance `n̄+1/2` and excess `n̄`.
8. **Track4 finite-size:** `W_no_run` has only 37 leading-band heights at `T=150`; `≥120` is not reachable without much higher `T/N` (Round34 estimate `T≈450`, `N≈500`, `~10^5 CPU-s`). SFF with 37 levels is noise-dominated; smoothed/ensemble/bootstrap and shuffled-spacing null are mandatory. `W_AC` has 137 heights. `p=23` is feasible (orbit size 528, dims to 21,648) but budget tens of minutes and keep the Im≤10 box caveat.
9. **Track5 data/geometry:** full `ψ_m(x,y)` are not in JSON (recompute from Round34 script); `16×16` with `Φ=1/3` violates `ΦL²∈Z`; define Bott projector/gap, use Hermitian reference for non-Hermitian losses, and disambiguate the “uniform-field” null.
10. **Concurrent writes:** the three Round35 Track-1 Lean modules appeared during this audit. The baseline 37-module statement is verified, but Round35 build/axiom logs for the 40-module milestone must be checked separately after Track 1 completes. `/home/raver1975/lean` remains clean.

## 8. Artifacts and reproduce

```bash
cd /home/raver1975/newmath
python3 experiments/round35_baseline_audit.py \
  > experiments/output_round35_baseline_audit.txt
git -C /home/raver1975/lean status --short   # expected empty
```

- `experiments/round35_baseline_audit.py` — independent audit script (103 checks; read-only on `/home/raver1975/lean`; writes only its JSON under `~/newmath/experiments/round35_baseline_audit.json`).
- `experiments/output_round35_baseline_audit.txt` — full `PASS/FAIL` log (103 passed, 0 failed).
- `experiments/round35_baseline_audit.json` — machine-readable checks, Lean file snapshot, Brandt level-14 matrices, explicit Leech triple, SFF diagnostic, p=23 orbit data.
- `round35/baseline-audit.md` — this report.

## 9. Requested-item checklist

- **Part I recurring items:** `Z_T(2)=0.056840309066158…` (stale `0.05684015` absent); `δ_AC=0.8289509286538316` not `0.703` and no two-sided Lean bracket (`ParabolicSubmonoid` upper bound `19/20` only); `D=5` not entire and `D=31` no dedicated module; `τ(p)` SK formula false, corrected `a_p(E4E6Δ)+p^10+p^11=2784,107352`; Lean inventory `24+13=37` baseline present; Round34 numbers, 8D/24D MacWilliams values, genus-4 D4 and genus-3 H2B values all confirmed.
- **Track 1 MacWilliams:** weak-duality statement checked; printed exact fractions are `y_frac` and derived bounds, no `A,b,c,x`, no JSON; export a small explicit rational LP witness before Lean instantiation.
- **Track 1 Schottky:** `T_D4` leading principal minors `2,3,4,4`, det `4`; exact `GL4(Z)` determinant invariance and even diagonal parity.
- **Track 1 Brandt level14:** explicit `B14(3)=[[1,3],[3,1]]`, `B14(5)=[[3,3],[3,3]]`; eigenvalues `4,−2` and `6,0`; `a_3(f14)=−2`, `a_5(f14)=0`; independent ideal enumeration confirms.
- **Track 2 genus4/3:** exact `GL4(Z)` invariance; D4 counts independent; 3-loop Leech `min det(2T3)=32` (not 8), rootful `4`, ratio `8`; Hermite `μ³/2` bound; conventions and H2B combination cautions.
- **Track 3:** `12`-mode Leech = 24 real dims / `2^24` mod-2 classes vs 7-qubit Steane; same ad-hoc mapping caveat; thermal `n̄_th` undefined in Round32/34, with vacuum `1/2` vs `1` convention warning (`2n̄+1` vs `n̄+1/2`).
- **Track 4:** `round34_faure_rmt.json` has 37 `W_no_run`, 81 extended, 137 `W_AC` heights plus unfolding parameters; `≥120` infeasible in `W_no_run` leading band without much larger `T/N`; SFF needs smoothing and shuffled null; affine `p=23` feasible (`|SL2(F23)|=12144`, orbit 528, dims 4752–21648).
- **Track 5:** full `ψ_m(x,y)` absent from Round34 JSON (only diagnostics; recompute from script); `16×16` `Φ=1/3` violates total-flux integrality; Bott projector/gap and uniform-field null need explicit definitions; no existing Bott/Hofstadter/HF code.
