# Round 29 baseline audit — PART I & PART III vs repository

**Date:** 2026-12-31. **Scope:** audit every PART I claim in `round29/directive.md` against the
actual repository and Round-28 artifacts; check Round-28 correction consequences; identify
PART III deliverables. `/home/raver1975/lean` was not touched (read-only).
**Script/output:** `experiments/round29_baseline_audit.py` → `experiments/output_round29_baseline_audit.txt`
(148 passed, 1 failed — the single FAIL is the directive's rounded `Z_T(2)` value).
**Lean checked:** `cd ~/newmath/lean/berggren-zeta && lake build` → exit 0, “Build completed
successfully (8041 jobs)”; `lake env lean scripts/check_axioms.lean` → exit 0, every printed
declaration depends only on `[propext, Classical.choice, Quot.sound]`.
**Snapshot caveat:** during this audit (13:23–13:27) parallel agents created
`lean/berggren-zeta/BerggrenZeta/InducedJumpMap.lean` and
`experiments/{pythagorean_zeta_round29_e8_s24_d71.py,output_round29_e8_s24_d71.txt}`; they were
not part of the 14-file PART I inventory or of the build/axiom result above. Nothing from those
files was modified by this audit.

## 0. Verdict box

1. **Baseline constant `Z_T(2)`**: the exact identity `Z_T(2)=6G/π²-1/2` is correct, but its
   value is `0.056840309066...`, **not** `0.05684015` as printed in PART I §1 (correction F6).
2. **D=5** is **not** an entire two-forest difference: the class-labelled difference has
   denominator `(1-2^{-s})(1+5^{-s})ζ(2s)` and is finite at `s=1` with value `0.6850171051`
   (F1). `TwinForestD5.lean` proves only finite `ZMod 2` algebra.
3. **D=23, D=31, D=47** cos/φ-weighted identities, form discriminants, and primitive
   `/ζ(2s)` versions are **confirmed** (D=47 weights sum to zero; D=23/47 checked here
   independently, D=31 via the 1-dimensional space and Hecke relation). `D=31` is `31.1.b.a`,
   not an eta-product.
4. **`δ_AC`**: actual `0.8289509287±2e-9`; the value `0.703` is false, and Lean has **no**
   two-sided Hausdorff bracket. It proves only
   `theorem parabolic_height_summable : Summable (fun w : List Bool => (height w) ^ (-(19/20 : ℝ)))`
   (`ParabolicSubmonoid.lean:2721-2724`), i.e. the upper bound `δ_AC≤19/20`.
5. **Induced jump maps**: matrix powers, derivatives, interval images and derivative bounds
   `9/25`, `1/4` are all **correct**; the derivative bounds are sharp at `k=1`, endpoints
   `x=1/3` and `y=1/2`. `p`-periodicity holds for every `p`.
6. **Selberg lengths**: det+1 formula needs `|tr|>2`; `A,C` are parabolic (`tr=2`, `ℓ=0`);
   det−1 glide formula `2 asinh(|tr|/2)` is correct (B: `1.762747...`).
7. **Tunnell**: PART I reverses the parity identities; correct are `2A=B` (odd) and `2C=D`
   (even), with counterexamples `n=27,34` (F4).
8. **E8/Gegenbauer**: PART I's corrected `C_8^{(3)}`, values `1287,18,15`, root-shell sum
   `103680`, higher `k=12,14,18,20` identifications, and `dim S24=2` are **correct**.
   The inner-product counts `(126,56,56,1,1)` and zonal counts `(126,112,2)` are consistent.
9. **Lean inventory**: all 14 PART I modules exist with no `sorry/admit/native_decide/axiom`;
   build exits 0 at 8041 jobs and `check_axioms` exits 0 with standard axioms only. Scope is
   finite/algebraic for D=5/D=23/D=47/boundary/Perron and conditional for E8 shell sums.
10. **Applied baseline**: E8/Leech counts and exact N=2 TMM fractions are accurate, but the
    Leech 1 bpw gain and the Λ_AC device advantages are falsified by Round 28; see §D.
11. **PART III**: `experiments/round29_audit.py`, its output, `E8HarmonicTower.lean`,
    ERRATA Round-29 entries, and the README Round-29 table are still outstanding; other
    Track 2/4/5 scripts/outputs were absent at the audit snapshot (see §F).

## A. Statements that are TRUE as written (verified)

| Claim in directive (PART I) | Actual verified fact | Evidence path/line | Status |
|---|---|---|---|
| §1 Berggren parameter matrices `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`; dets `+1,-1,+1`; `N_A²=N_C²=0` | Exact; `N_A=[[1,-1],[1,-1]]`, `N_C=[[0,2],[0,0]]`; `M_A(2,1)=(5,12,13)`, `M_B(2,1)=(21,20,29)`, `M_C(2,1)=(15,8,17)` | `experiments/round29_baseline_audit.py` §B; `InducedJumpMap.lean:44-76,98-112` | TRUE |
| §1 D4 boundary: `Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4})`, `Res_{s=1}=π`, `Z_T(s)=[1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)-1-2^{-s})`, `Z_T(2)=6G/π²-1/2` | Exact; direct primitive `(m,n)` tree sum at `R≤1200` is `0.0568401985`, diff `-1.11e-7`; residue `4·(π/4)=π`. Numerical value differs — see false table F6 | `round25/SUMMARY.md:10-15`; `ClosedForm.lean:19`; audit output lines 54, 56-58 | TRUE (identity) |
| §1 Perron leakage `M(t;X)=O(X^{1/2}/(1+|t|))` | True; stronger explicit bound `|Re(...)| ≤ 4π√X/(1+|t|)` via `perron_kernel_abs_le : |perronKernel θ t| ≤ 4/(1+|t|)` | `BerggrenZeta/PerronKernel.lean:12,49-70,73-89`; audit §B | TRUE (algebraic bound only) |
| §1 Rational Scale Principle `Z_{H^α}(s)=Z_H(αs)`; `s0→s0/α` | True under the repo's definition `H^α(x)=H(x)^α`; NOT the same as scaling the domain. Analytic functoriality is not formalized in Lean | `paper/pythagorean-trees-rational-scaling-audited-v26.tex:55-71`; `round25/lean-boundary-audit.md:128` | TRUE by definition; analytic part unaudited |
| §2 D=23: `Q1=x²+xy+6y²`, `Q2±=2x²±xy+3y²`; `Z_{Q2+}=Z_{Q2-}`; `½(Z_{Q1}-Z_{Q2+})=L(s,f23)`, `f23=η(τ)η(23τ)∈S1(Γ0(23),χ_{-23})` | Exact. `disc=-23`; reflection `(x,y)↦(x,-y)`; coefficient match `n≤10^6` in Round27 (0 mismatch), independently `n≤200` here; primitive version divides by `ζ(2s)` | `round27/investigation1-d23-47.md:58-60,134-136`; `round26/SUMMARY.md:21-29`; audit lines 74-78 | TRUE; primitive `/ζ(2s)` |
| §2 D=31: `Q1=x²+xy+8y²`, `Q2±=2x²±xy+4y²`; `½(Z_{Q1}-Z_{Q2+})=L(s,f31)∈S1(Γ0(31),χ_{-31})` | Exact; `disc=-31`; form is `31.1.b.a` (dim 1), matched `n≤2000` in Round27; primitive `/ζ(2s)`; Hecke `a(p²)=a(p)²-χ_{-31}(p)` verified here for p≤13 | `round27/investigation1-d23-47.md:166-174`; audit lines 79-84 | TRUE; `f31 ≠ η(τ)η(31τ)` (caution U5) |
| §2 D=47: forms `Q1=x²+xy+12y²`, `Q2±=2x²±xy+6y²`, `Q3±=3x²±xy+4y²`; `L1=½(Z_Q1+(φ-1)Z_Q2-φZ_Q3)`, `L2=½(Z_Q1-φZ_Q2+(φ-1)Z_Q3)`; `1+(φ-1)-φ=0` | Exact; all discriminants `-47`; `r_Q2+=r_Q2-`, `r_Q3+=r_Q3-`; coefficient pairs match the cos formula (`cos 2π/5=(φ-1)/2`, `cos 4π/5=-φ/2`, max diff 0); primitive divides by `ζ(2s)` with no extra local factors; orbit `47.1.b.a` dim 2 over `Q(√5)` | `round27/investigation1-d23-47.md:114-148,214-220`; `round28/lean-track2.md:56-102`; audit lines 85-94 | TRUE |
| §3 induced matrices/powers `M_A^k=[[k+1,-k],[k,1-k]]`, `M_C^k=[[1,2k],[0,1]]`; `g_A^k=1-(1-x)/(1+k(1-x))`, `g_C^k=x/(1+2kx)`; derivatives `(1+k(1-x))^{-2}`, `(1+2kx)^{-2}`; `g_A^k([0,1/3])⊂[1/2,1]`, `g_C^k([1/2,1])⊂[0,1/3]`; derivatives `≤9/25`, `≤1/4`; `M_A^p≡M_C^p≡I mod p` | Exact for all `k≥1`; derivative bounds sharp at `k=1`: `g_A'(1/3)=9/25`, `g_C'(1/2)=1/4`; images: `g_A^k([0,1/3])=[k/(k+1),1-2/(3+2k)]`, `g_C^k([1/2,1])=[1/(2k+2),1/(2k+1)]`; `M_A^p=I+pN_A≡I mod p`, `M_C^p=I+pN_C≡I mod p` for every `p` | `InducedJumpMap.lean:78-136,142-357`; audit lines 96-125 | TRUE (see wording caution F5) |
| §4 Hurwitz `Z_H(s)=24(1-2^{1-s})ζ(s)ζ(s-1)` | Exact (norm of Hurwitz quaternion); primitive version `/ζ(2s)`; `θ_H = θ_{D4}` | `round25/SUMMARY.md:34-38`; `round25/hurwitz-waldspurger-audit.md:25` | TRUE |
| §4 `P4=a⁴+b⁴+c⁴-3(a²b²+b²c²+c²a²)` ⇒ `Θ_{P4}∈S_{11/2}(Γ0(4))` | True; `θ_{P4}=6 f_{11/2}`, `S_{11/2}(Γ0(4))` spanned by `f_{11/2}`; `P4=H4/2` | `round26/SUMMARY.md:37-49`; `round27/SUMMARY.md:13-17` | TRUE |
| §4 `Z_{E8}(s)=240ζ(s)ζ(s-3)`; `1/720(Z_{E8^{⊕3}}-Z_{Λ24})=L(s,Δ)` | True with E8 norm exponent `(½‖v‖²)^{-s}` (q-height `n`); `θ_{E8}=E4`, `θ_{E8³}=E4³`, `θ_{Λ24}=E4³-720Δ`, hence difference `720Στ(n)q^n`. If using `(‖v‖²)^{-s}` multiply by `2^{-s}` | `paper/pythagorean-trees-rational-scaling-audited-v26.tex:383-386,444`; `round26/SUMMARY.md:67-75` | TRUE; note convention |
| §4 `C_k^{(3)}(t)=Σ_m (-1)^m (k-m+2)!/[2 m!(k-2m)!](2t)^{k-2m}`; `C8(t)=11520t^8-16128t^6+6720t^4-840t^2+15`; `C8(1)=1287`, `C8(1/2)=18`, `C8(0)=15` | Exact; satisfies Gegenbauer ODE `(1-t²)y''-7ty'+112y=0` and 8D zonal PDE; `C_k(1)=1287,6188,11628,33649,53130` for `k=8,12,14,18,20` | `BerggrenZeta/E8HarmonicDelta.lean:297-299`; `round28/track3-e8-tower.md:10-20`; audit §G | TRUE (corrected C8; old wrong polynomial is ERRATA §7) |
| §4 `P8` shell n=1 sum `=103680`; `Θ_{E8,P8}/c_{P8}(1)=Δ` | Exact. For fixed root `r0`, inner-product counts are `2:1, -2:1, 1:56, -1:56, 0:126` (sum 240). Because `C8` is even, `Σ_{r∈R} C8(r·v/2)=2C8(1)+112C8(1/2)+126C8(0)`, times `‖v‖^8=16` → `16(2·1287+112·18+126·15)=103680`. `c_{P8}(1)=24,883,200=720·34,560`; `Θ=720·34560 Δ`; `P8^{zon}=720 P8^{Round27}` | `BerggrenZeta/E8HarmonicDelta.lean:312,351,373,392`; `round28/lean-track2.md:129-148`; `round28/track3-e8-tower.md:10-20,173-187`; audit lines 161-166 | TRUE (see multiplicity distinction U4) |
| §4 Higher `k`: `k12→S16=C E4Δ`, `k14→S18=C E6Δ`, `k18→S22=C E4E6Δ`, `k20→S24=C f24+ ⊕ C f24-` over `Q(√144169)` | Exact; constants `c_{P_k}(1)=252,887,040; 729,907,200; 7,514,357,760; 30,470,307,840`; `dim S16=S18=S22=1`, `dim S24=2`; `T2` matrix `[[696,1],[20736000,384]]`, `a2(f24±)=540±12√144169`; `H20^W` dim 2 so P20 not unique | `round28/track3-e8-tower.md:32-52,126-171`; `round28/SUMMARY.md:35-42`; audit lines 162-171 | TRUE; `P20` non-unique |
| §5 Lean inventory of 14 modules, zero sorry, standard axioms | All 14 files exist; no `sorry`/`admit`/`native_decide`/axiom declaration; build exit 0 (8041 jobs); `check_axioms` exit 0, all printed declarations use only `[propext, Classical.choice, Quot.sound]` | `BerggrenZeta.lean`; `scripts/check_axioms.lean`; `ERRATA.md:104-111`; audit §A | TRUE for the 14 listed files; scope caveats in §C |

## B. Statements that are FALSE or need correction

| Claim in directive (PART I) | Actual verified fact | Evidence path/line | Correction/status |
|---|---|---|---|
| §2 D=5: “`Z_F1-Z_F2=2 L(s,χ_{-4})L(s,χ_5)` (claim ‘entire; genus character’)” | `T_1-T_g = 2 L(s,χ_{-4})L(s,χ_5) / [(1-2^{-s})(1+5^{-s})ζ(2s)]`; finite at `s=1` with value `2A_{χ_g}(1)=0.6850171051`, but **not entire** (denominator has `1-2^{-s}`, `1+5^{-s}`, `ζ(2s)`; e.g. pole at `s=2πi/log2`); no two forests — one connected signed graph | `round25/forest-d5-audit.md:11,13,16,102,137-138`; `round25/SUMMARY.md:43-54`; `TwinForestD5.lean:27,52-112`; audit §C | **FALSE** as “entire”; replace by formula with denominator, or state class-labelled Hecke difference; Lean covers only finite `ZMod 2` |
| §3 `σ_a({A,C}*) = δ_AC ≈ 0.703 < 1` “certified two-sided Lean 4 Hausdorff bracket” | Actual `δ_AC = 0.8289509287 ± 2e-9`; Lean proves only the upper bound `δ_AC ≤ 19/20` (and retained `49/50`), no lower bound, no sharp bracket, no analytic continuation | `ParabolicSubmonoid.lean:2721-2724` (`theorem parabolic_height_summable : Summable (fun w : List Bool => (height w) ^ (-(19/20 : ℝ)))`), `2761-2768`; `round26/frontier3-ruelle.md:190-191`; `round28/track1-induced-ruelle.md:14-15`; `ERRATA.md:115-116`; audit line 179 | **FALSE**; use 0.8289509287±2e-9 and say Lean has only upper bound `19/20` |
| §3 Selberg: “even-B det+1 words `ℓ=2 arccosh(½|tr|)`; odd-B det−1 glide reflections `ℓ=2 arcsinh(½|tr|)`” | Even-B/det+1 formula holds only for hyperbolic `|tr|>2`; parabolic `A,C` have `tr=2` and give `ℓ=0`, not closed geodesics. Odd-B/det−1 formula is correct: `B` gives `2 asinh(1)=1.762747=2 ln(1+√2)`, equal to half the translation length of `B²`; naive det+1 formula gives 0 for B | `round27/investigation5-selberg-maass.md:29-32,113-124`; audit §F | **PARTIALLY FALSE/INCOMPLETE**; state hyperbolic condition and parabolic exception |
| §4 Tunnell: “`A(n)=2B(n)` odd / `C(n)=2D(n)` even” | Reversed. Standard Tunnell is `2A_n=B_n` for odd `n`, `2C_n=D_n` for even `n`; counterexamples: `n=27`: `A=8,B=16` (`2A=B`), `n=34`: `C=4,D=8` (`2C=D`) | `round27/investigation3-tunnell.md:8-11,42-44`; audit lines 167-168 | **FALSE** as written; write `2A=B` / `2C=D` |
| §3 IFS: “`g_C=x/(1+2x)` on `[0,1/3]`, `g_B=1/(2+x)` on `[1/3,1/2]`, `g_A=1/(2-x)` on `[1/2,1]`” | The maps are defined on `[0,1]`; their images are `g_C([0,1])=[0,1/3]`, `g_B([0,1])=[1/3,1/2]`, `g_A([0,1])=[1/2,1]`. On `[0,1/3]`, `g_C` has image `[0,1/5]`, not `[0,1/3]` | `round28/application3-photonic-acoustic.md:39-40`; `output_round28_application3_devices.txt:4-6`; audit §E lines 124-125 | **DOMAIN WORDING FALSE/AMBIGUOUS**; rewrite “on `[0,1]`, images …” |
| §1 `Z_T(2)=6G/π²-1/2 ≈ 0.05684015` | Exact value `0.056840309066...`; the quoted `0.05684015` differs by `1.59e-7` | `experiments/round29_baseline_audit.py` §B; output lines 54-55 | **NUMERICAL CORRECTION** |

## C. Conditional, unaudited, or scope-limited statements (do not overclaim)

| Item | Verified scope / gap | Evidence path/line | Status |
|---|---|---|---|
| TwinForestD5 Lean | Proves only finite `ZMod 2` Fourier algebra (`classDifference_eq_weighted_char`) and local split-factor identity; no analytic Euler product, Hecke L-function, entireness, or two-tree theorem | `TwinForestD5.lean:27,52-112`; `ERRATA.md:104-111,117-118` | CONDITIONAL/FINITE |
| D=23/D=31/D=47 Lean | `CubicForestD23.lean` proves only coefficient/reflection/C3 character algebra; `DihedralForestD47.lean` only finite reflection, golden-ratio weight and C5 character algebra. No analytic Epstein convergence, residue `2π/√D`, primitive `1/ζ(2s)`, newform identification, or entireness | `CubicForestD23.lean:134-164`; `DihedralForestD47.lean:217,253,279,324`; `ERRATA.md:104-111`; `round28/lean-track2.md:99-102` | CONDITIONAL/FINITE |
| BoundaryCorrection / PerronKernel Lean | `BoundaryCorrection` is coefficient-level partition only; `PerronKernel` is the algebraic kernel bound only (no Perron formula, `Res=π`, zero resonances, Mellin smoothing) | `BoundaryCorrection.lean:828,842`; `PerronKernel.lean:12,49,73`; `lean/berggren-zeta/README.md:72-102` | CONDITIONAL/FINITE |
| E8HarmonicDelta Lean | Genuine Mathlib Laplacian theorem `zonal8_harmonic`; shell results conditional on abstract `E8RootShell R v` with 240 roots and counts `(126,56,56,1,1)` at `(0,1,-1,2,-2)`. Explicit 240-root set, distribution proof, modularity, and `34560Δ` are not formalized | `E8HarmonicDelta.lean:238,312,373,392`; `round28/lean-track2.md:143-148`; `ERRATA.md:97-103` | CONDITIONAL/FINITE |
| δ_AC numerical value | Computer-assisted collocation, not a Lean bracket. Independent N=8: `0.828950923861`, N=10,M=30: `0.828950928850`; p=1 vs p=5 agrees to `9.2e-14` | `round26/frontier3-ruelle.md:90-93`; `output_round28_induced_ruelle.txt:32-39`; audit line 179 | NUMERICAL |
| Track-1 Δ_p / uniform gap | Round-28 corrected leading zeros give `Δ_p∈[0.202107,0.287152]` (`p=5..31`); all-irrep decomposition verified only `p≤17`, for `p≥19` only principal/Steinberg; no uniform `inf_p Δ_p>0` theorem; BGS thin-group argument is not applicable | `round28/track1-induced-ruelle.md:14-15,55-66,170-184`; `output_round28_induced_ruelle.txt:156,215-223` | NUMERICAL; UNPROVED |
| D=31 eta-product | `η(τ)η(31τ)` is **not** on `Γ0(31)` with scalar character: `1+31=32` gives eta T-multiplier `e^{2πi/3}`; use `31.1.b.a` theta form, not a D=23-style eta shortcut | `round27/investigation1-d23-47.md:172-174`; audit line 84 | CAUTION |
| E8 norm convention | `Z_{E8}=240ζ(s)ζ(s-3)` uses q-height `n=½‖v‖²`; with `(‖v‖²)^{-s}` there is an extra `2^{-s}` | `paper/pythagorean-trees-rational-scaling-audited-v26.tex:444`; `round26/frontier4-e8-delta.md:60` | CONVENTION |
| Zonal vs inner-product multiplicities | Inner-product counts for a fixed root are `(126,56,56,1,1)` at `(0,1,-1,2,-2)`. For even `C8`, `±1` and `±2` combine to zonal counts `(126,112,2)` at arguments `0,±1/2,±1`, giving `16·(2·1287+112·18+126·15)=103680`. Both are consistent, not competing | `E8HarmonicDelta.lean:312,351,392`; `round28/lean-track2.md:129-141`; audit §G | CLARIFICATION |

## D. Numerical baselines and applied results (PART I §3, §4, §6)

| Claim / item | Verified numerical result | Evidence path/line | Status |
|---|---|---|---|
| δ_AC | `0.8289509287 ± 2e-9`; N=8 `0.828950923861`, N=10 `0.828950928850`; p=1 vs p=5 equal to `9.2e-14` | `output_round28_induced_ruelle.txt:32-39`; audit line 179 | CONFIRMED |
| Δ_p for `p=5..31` | `[0.202107, 0.234315, 0.244692, 0.253108, 0.240777, 0.252245, 0.261514, 0.263809, 0.287152]`; min 0.202107, max 0.287152; `ρ_ρ(δ)∈[0.2136,0.2655]` | `output_round28_induced_ruelle.txt:156,215-223` | NUMERICAL |
| Round-28 mandatory audit | `SUMMARY: 36 passed, 0 failed` | `output_round28_audit.txt:38` | CONFIRMED |
| E8/Leech shell counts | E8 shells 0..5: `1+240+2160+6720+17520+30240=56881`; shell6 `=60480`; 16-bit E8 leftover `65536-56881=8655`. Leech shell3 `=16,773,120`; `16,773,120/16,777,216=4095/4096=99.975586%` (`99.976%` rounded), `4096` spare codes; Leech shells are spherical 11-designs (shell3 is not a 12-design: `l=12` mean `3.709`); E8 shells are 7-designs (8-design iff `τ(n)=0`) | `output_round28_application2_llm_compression.txt:13,16,22,40-41`; `round28/track4-llm-quant.md:10-19`; `round28/application2-llm-compression.md:18-26`; audit §H | CONFIRMED (counts/designs) |
| Application2 quantization results | 1.0 bpw Leech shell3 SQNR `5.664 dB`; scalar 1-bit block-gain `4.582 dB`; gain `+1.082 dB` (`+1.211` norm, `+1.267` vs strict fixed scalar) — **fails ≥+1.5 dB**; Application2 best oracle `+1.27 dB`, fair FP16-gain-matched `+1.09 dB`, fixed-scale `+0.68 dB`. 2.0 bpw E8 balanced `10.446 dB`, naive `10.389`, scalar `9.305`, D4* balanced `9.869`. Literal Turyn formula `{(a+x,b+x,a+b+x)}` with full E8 gives `E8³` (720 roots), not Leech; corrected polarization needed. `P8` bias reduction only 5.20% transformed / 0.72% original; E8 shell6 is one W(E8) orbit of 60,480 so balanced truncation is structurally infeasible. Codebook 402.6 MB int8; exhaustive GPU decode ~1.28 ms/block | `round28/track4-llm-quant.md:21-38,126-152`; `round28/application2-llm-compression.md:12-52,62-71`; `ERRATA.md:121-130` | FALSIFIED headline claims; exact numbers |
| Application3 exact N=2 fractions | `1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3`; sum exactly 1; layers `H:1/5,L:1/20,H:1/12,L:1/6,H:1/10,L:1/15,H:1/3` | `output_round28_photonic_tmm.txt:14-24,134-143`; `output_round28_application3_devices.txt:65`; audit lines 188-190 | CONFIRMED |
| Application3 TMM energy & acoustic prototype | Optical Track-5 max `|R+T-1|=4.796e-13 < 10^{-12}`; Application3 max `1.89e-15`; acoustic `1.332e-15`. 30 cm N=2 acoustic layers `[60,15,25,50,30,20,100] mm`; stop bands `2276.8-3004.7 Hz`, `3746.4-4906.9 Hz`; passband resonances `1027.61`, `3414.38 Hz`; 60 Hz `T=.971`, 200 Hz `T=.771`; transparent needle `3414.4 Hz T=.984 Q≈51` | `output_round28_photonic_tmm.txt:128,150`; `output_round28_application3_devices.txt:142,168,174-213`; `round28/application3-photonic-acoustic.md:20-36,125-146` | CONFIRMED numerically; device claims falsified |
| Application3 device interpretation | Λ_AC has no consistent coverage/ripple advantage over symmetric Cantor/quarter-wave controls (N=2 optical cov01 .0092 vs .1366/.2085; acoustic N=3 .1751 vs .3397/.5692); low-hum blocking falsified; high-whine only partial; 2D cavity/Pollicott–Ruelle/lasing link unsupported (physical fractal Weyl exponent would be `1+δ/2` or `1+δ`, not `δ`); Branch-B contrast strong only in ideal binary lossless model | `round28/application3-photonic-acoustic.md:22-36,74-116,175-195`; `round28/track5-fractal-filter.md:10-15,73-110`; `ERRATA.md:131-135` | FALSIFIED / INTERPRETIVE |

## E. Round-28 correction consistency (must not contradict)

- **Track 1:** `Δ_p` shifted to `[0.202,0.287]` (corrected actual zeros; Round 27 had conflated `|λ|=1` spectral-radius crossing with `det(I-L)=0`). PART I does not state `Δ_p`, so no direct contradiction; the PART I line-37 repetition of `0.703`/“two-sided bracket” is the only `δ` contradiction, and is itself marked “audit” (resolved above). Note PART II Track 2 scan `Re s∈[0.25,0.72]` is consistent with all Round-28 `Re σ₁(p)≤0.626844` but is below `δ_AC=0.8289509`; H2A's wording `[0.25,δ_AC]` should be reconciled.
- **Track 2 C8 correction:** PART I §4 already uses the corrected polynomial `11520t^8-16128t^6+6720t^4-840t^2+15`; consistent with `E8HarmonicDelta.lean` and `ERRATA.md:91-103`. The old Round-28-directive polynomial `½(3003t^8-5460t^6+3150t^4-588t^2+21)` must not reappear (it gives 63 at `t=1` and fails the ODE).
- **Track 3 P8 normalization:** PART I's `P8` shell sum `103680` is the zonal `P8^{zon}=720 P8^{Round27}` (root value `103680` vs Round27 `144`); consistent with `θ_{E8,P8}=24,883,200Δ`. Track 3 also established `dim H20^W=2`, so `P20` is not unique up to scale; PART I's `k20→S24` statement remains true.
- **Track 4 / Application2:** PART I's counts are accurate, but “need audit results” must list the falsifications: Leech 1 bpw fails the +1.5 dB criterion; E8 balanced truncation cannot reduce `P8` bias meaningfully (shell6 is one W(E8) orbit); literal Turyn formula is wrong; 16.7M Leech hardware LUT is unverified.
- **Track 5 / Application3:** exact fractions are correct; device-level claims must carry the Round-28 negative/mixed results: no consistent Λ_AC coverage/ripple win, low hum passes (`60 Hz T=.971`), high-whine needle `3.414 kHz T=.984`, 2D cavity/Ruelle correspondence unsupported, Branch-B switch ideal-lossless only.
- **Consistency verdict:** no PART I claim contradicts the corrected C8 or `P8^{zon}=720P8`; contradictions are the stale `0.703`/two-sided bracket (F2), the incomplete Selberg rule (F3), the reversed Tunnell identities (F4), the D=5 “entire” wording (F1), and the missing applied falsifications (D table).

## F. PART III audit requirements vs currently present artifacts

| PART III requirement | Present at audit time? | What must be produced in Round 29 |
|---|---|---|
| 1. `experiments/round29_audit.py` → `output_round29_audit.txt`, independently cross-checking all complex Ruelle resonances across N=24,32,40; exact S24 Wronskian determinant & D=71 Hecke multiplicativity; 100% bit-exact uint24 Turyn codec; lossless limit `|R+T-1|<1e-12` and passive lossy `R+T≤1` in acoustic TMM solver | `round29_audit.py` MISSING; `output_round29_audit.txt` MISSING; Track3 script/output appeared at 13:27 as `experiments/{pythagorean_zeta_round29_e8_s24_d71.py,output_round29_e8_s24_d71.txt}`; other Track 2/4/5 scripts/outputs missing | Create the audit script/output with the four explicit cross-checks (Ruelle N=24/32/40; S24 Wronskian + D=71 Hecke; bit-exact codec; acoustic TMM energy/passivity bounds), parse the actual Round-29 outputs, and record PASS/FAIL for each |
| 2. Lean build & axiom check inside `lean/berggren-zeta/`: 0 sorrys, 0 errors, standard axioms only | 14 listed PART I modules: PASS (8041 jobs; check_axioms exit 0). Parallel Track 1 `BerggrenZeta/InducedJumpMap.lean` appeared at 13:23; `E8HarmonicTower.lean` missing at audit time; `BerggrenZeta.lean` and `scripts/check_axioms.lean` do not yet import/check either Track-1 module | Finish `InducedJumpMap.lean` and `E8HarmonicTower.lean`, update `BerggrenZeta.lean` + `scripts/check_axioms.lean` + `lean/berggren-zeta/README.md`, re-run `lake build` and `lake env lean scripts/check_axioms.lean`, confirm zero forbidden tokens and only `[propext, Classical.choice, Quot.sound]` |
| 3. Brutal errata logging in `ERRATA.md` | No Round-29 section at audit time (last entry Round 28 §8, `ERRATA.md:113-137`) | Append every Round-29 falsification/collinearity/numerical caveat/bottleneck, including any Track-2 `N=24/32/40` discard, Track-3 degeneracy, Track-4/Track-5 negative results, and baseline corrections in this report |
| 4. `README.md` concise Round-29 summary table linking scripts, outputs, OpenSCAD, Lean modules | No Round-29 table at audit time | Add table linking `experiments/pythagorean_zeta_round29_complex_ruelle.py`, `experiments/pythagorean_zeta_round29_e8_s24_d71.py`, `experiments/round29_llm_turyn_hessian.py`, `experiments/round29_acoustic_lossy_2d.py`, `experiments/berggren_n2_acoustic_tube.scad`, `experiments/round29_audit.py`, outputs, and new Lean modules |
| Track deliverables: Track2 `experiments/pythagorean_zeta_round29_complex_ruelle.py` + output; Track4 `experiments/round29_llm_turyn_hessian.py` + output; Track5 `experiments/round29_acoustic_lossy_2d.py` + output + `experiments/berggren_n2_acoustic_tube.scad` | All missing at audit time (except Track3 present) | Produce all deliverables and ensure the mandatory audit script cross-checks them |

## G. Pre-launch cautions for all Round-29 tracks

1. **Use the audited baseline constants:** `δ_AC=0.8289509287±2e-9` (never `0.703`; never call the Lean result a two-sided bracket). `ParabolicSubmonoid` proves only `Summable` at exponent `19/20` (plus the retained `49/50`).
2. **Lean scope:** `TwinForestD5`, `CubicForestD23`, `DihedralForestD47`, `BoundaryCorrection`, `PerronKernel`, `E8HarmonicDelta` are finite/algebraic or conditional; do not cite them as analytic theorems. Verify the newly arriving Track-1 modules by build and axiom check after they are imported.
3. **E8 multiplicity bookkeeping:** inner-product counts `(126,56,56,1,1)` at `(0,1,-1,2,-2)` are not the zonal averaging counts `(126,112,2)` at `(0,±1/2,±1)`; the directive's Track-1 witness uses the latter (2,112,126) and is correct because `C12` is even. `P8^{zon}=720P8^{Round27}`; `P20` is not unique.
4. **Track 2:** do not equate a real spectral-radius crossing `|λ|=1` with a zero of `det(I-L_{s,ρ})`; require complex Newton roots with convergence `N=24,32,40` <1e-8; report truncation artifacts; `p≥19` discrete sectors remain untested in Round 28; uniform `inf_p Δ_p>0` remains unproved (BGS/Selberg does not supply the weighted twisted gap). The §3 scan box `Re s∈[0.25,0.72]` lies below `δ_AC`; state exactly which box is used and include `Re s` up to `δ_AC` if claiming H2A literally.
5. **Track 3:** verify the `2×2` shell-(1,2) coefficient determinant explicitly and report collinearity if zero; remember `S24` has dimension 2 and `P20` is only the zonal choice; for D=71 verify all three class-group conjugate forms and the stated Hecke relations `a(mn)=a(m)a(n)`, `a(p²)=a(p)²-χ_{-71}(p)`; do not reuse the D=23 eta-product shortcut for D=31/71 without checking multipliers.
6. **Track 4:** the literal Turyn formula `{(a+x,b+x,a+b+x)}` gives `E8³`, not Leech; use the polarized Lepowsky–Meurman/Turyn construction. Do not conflate Leech shell3's 24-bit shape index with a gain-included 1.0 bpw code; report gain bits explicitly. Leech shell3 count is `16,773,120=4095/4096` of `2^24` (99.975586%, not exactly 99.976%), and its 11-design property does not imply a +1.5 dB SQNR win (Round-28 measured +1.082 dB).
7. **Track 5:** enforce `|R+T-1|<1e-12` for lossless limits and `R+T≤1` for the passive lossy solver; keep exact rational N=2 fractions and layer ordering; report the known 30 cm stop bands and the low-hum falsification (`60 Hz T=.971`, `200 Hz T=.771`) honestly; do not claim a rigorous 2D cavity–Pollicott–Ruelle correspondence; export the parametric OpenSCAD file and record `±0.2 mm` jitter effects. Before any acoustic lossy resonance, specify the boundary condition and verify the passivity inequality numerically.
8. **Repository hygiene:** write only under `~/newmath`; do not modify `/home/raver1975/lean`; keep scripts/outputs with `round29` prefix in `experiments/`; update `ERRATA.md` and both READMEs; ensure final `round29_audit.py` parses actual outputs rather than hard-coded strings.

## H. Detailed algebra notes and endpoint checks

- **Tree matrices:** `N_A=[[1,-1],[1,-1]]`, `N_C=[[0,2],[0,0]]`; both square to zero,
  so `(I+N)^k=I+kN` for all `k`. Explicitly
  `M_A^k=[[k+1,-k],[k,1-k]]` and `M_C^k=[[1,2k],[0,1]]`; modulo `p`, `M_A^p=I+pN_A≡I`,
  `M_C^p=I+pN_C≡I` entrywise (verified for `p=1,...,12` in the audit and proved for all
  `k,p` in `InducedJumpMap.lean`).
- **Derivatives:** writing `u=1-x`,
  `g_A^k(x)=1-u/(1+ku)`, differentiating with `du/dx=-1` gives
  `(g_A^k)'(x)=(1+ku)^{-2}=(1+k(1-x))^{-2}`.
  On `x∈[0,1/3]`, `u∈[2/3,1]`; the denominator is minimal at `k=1,u=2/3`, giving `9/25`.
  Similarly `g_C^k(y)=y/(1+2ky)` gives `(1+2ky)^{-2}`, minimized at `k=1,y=1/2`,
  giving `1/4`.
- **Interval images:** `g_A^k([0,1/3])` has endpoints `g_A^k(0)=k/(k+1)` and
  `g_A^k(1/3)=1-2/(3+2k)`, hence is contained in `[1/2,1]` (equality at the lower endpoint
  only for `k=1`). `g_C^k([1/2,1])` has endpoints `1/(2k+2)` and `1/(2k+1)`, hence is
  contained in `(0,1/3]` (right endpoint `1/3` only at `k=1`). The audit includes the exact
  endpoints separately from the interior grid.
- **Selberg length derivation:** for det+1 and `|tr|>2`, the eigenvalues are
  `(tr±√(tr²-4))/2` and the translation length is `2 arccosh(|tr|/2)`. For det−1,
  `M²` is det+1 with `tr(M²)=tr(M)²+2=2(1+tr²/2)`, so
  `ℓ(M)=½ℓ(M²)=½·2 arccosh(1+tr²/2)=2 asinh(|tr|/2)`. `B` has `tr=2, det=-1`, so
  `ℓ(B)=2 asinh(1)=1.7627471740` (the audit also verifies `½ℓ(B²)=1.7627471740`); the naive
  det+1 formula on B gives `2 arccosh(1)=0` (wrong). `A` and `C` have `tr=2, det=+1`
  and are parabolic, so they have no geodesic translation length.
- **Gegenbauer shell sum:** with `r0=(1,1,0,...,0)` and the 240 E8 roots, the histogram of
  `r·r0` is `{2:1, -2:1, 1:56, -1:56, 0:126}`. For a root `v`, `‖v‖²=2` and
  `‖v‖^8=(√2)^8=16`; the argument of `C8` is `(r·v)/(√2‖v‖)=(r·v)/2`. Since `C8` is even,
  the sum is `16(2·1287+112·18+126·15)=16·6480=103680`. Also
  `P8RootSum(v)=Σ(r·v)^8-30‖v‖^8=624-480=144`. Thus the Round-27 root value `144` and
  zonal root value `103680=720·144` are consistent (`P8^{zon}=720P8^{Round27}`).
- **E8 shells n=1,2:** direct enumeration gives 240 and 2160 vectors
  (`240σ3(1)`, `240σ3(2)`). The `T2` matrix was re-derived from exact `E4`, `Δ` coefficients:
  `B1=E4³Δ` has `q1=1,q2=696`, `B2=Δ²` has `q1=0,q2=1`; the matrix
  `[[696,1],[20736000,384]]` has trace 1080, determinant `-20,468,736`, and discriminant
  `24²·144,169`, giving eigenvalues `540±12√144169`. The audit confirms the `k=8,12,14,18,20`
  shell sums at `n=1,2` and `c_P20(2)/c_P20(1)=14136/41`.
- **δ_AC independent check:** the audit's Chebyshev collocation uses the induced block operator
  `C^m A^n` with the Hurwitz-zeta tails and obtains `N=8,M=30: 0.828950923861` and
  `N=10,M=30: 0.828950928850`, matching Round 28's adopted value to `<2e-9`. This is a
  numerical check; no Lean lower bound exists.
- **D=5 coefficient check:** using all signed primitive solutions of `a²+5b²=c²`
  (`gcd(|a|,|b|)=1`, class label `c mod 4`) through `c≤250`, the difference `T_1-T_g`
  matches `2L(χ_{-4})L(χ_5)/[(1-2^{-s})(1+5^{-s})ζ(2s)]` coefficient-by-coefficient with
  max error 0. The denominator has a zero at `s=2πi/log 2` (checked numerically), confirming
  non-entireness.
- **D=23/D=31/D=47 checks:** direct representation sums were compared with the pentagonal
  eta-product (D=23), Möbius-square primitive convolution (all three), the golden-ratio
  weights (D=47), and the Hecke relation `a(p²)=a(p)²-χ_{-31}(p)` (D=31) through `n≤200`;
  all checks passed with zero mismatch.

## I. Reproduction

```bash
cd ~/newmath
python3 experiments/round29_baseline_audit.py > experiments/output_round29_baseline_audit.txt
cd ~/newmath/lean/berggren-zeta && lake build && lake env lean scripts/check_axioms.lean
```

Audit script summary: `SUMMARY: 148 passed, 1 failed`; the one FAIL is the directive's
`Z_T(2)≈0.05684015` vs exact `0.056840309066`. All other checks passed (including D=5, D=23/31/47,
IFS matrices/derivatives/images, Selberg lengths, Gegenbauer/E8 shell sums, S24 `T2`, δ_AC
collocation, Round-28 output checks, and Lean inventory/token hygiene).
