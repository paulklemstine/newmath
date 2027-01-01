# Round 31 baseline audit — PART I claims vs actual repository

**Date:** 2026-12-31. **Scope:** independently audit every PART I item of `round31/directive.md`
against Rounds 1–30 artifacts and check mathematical feasibility/meaning of the four Round-31
tracks. `/home/raver1975/lean` was read-only and untouched (`git -C ~/lean status --short` empty).
**Script/output:** `experiments/round31_baseline_audit.py` →
`experiments/output_round31_baseline_audit.txt`: **130 passed, 0 failed** (the script explicitly
tests both correct values and the directive's printed wrong values; the directive's known wrong
values are reported as FALSE findings below, not as script failures).
**Snapshot caveat:** at audit start the machine was saturated by a running Round-30 Track-3 job
(`output_round30_weyl_bgs.txt` had only 33 lines and ended at
`Refining every N=16 root independently at N=32, 48, 64 (same seed).`; it was not complete).
During the audit concurrent Round-31 agents created
`lean/prove2me-bridge/Prove2meBridge/FiniteAbelianPoleCancellation.lean` (17:38),
`experiments/round31_cavity_3aperture_2d.py`/output/JSON (17:38–17:40), and
`lean/berggren-zeta/Scratch.lean` (17:42); none is part of the Round-30 baseline.

## 0. Verdict box

1. **`Z_T(2)`:** the identity `6G/π²−1/2` is exact and equals
   `0.0568403090661582444309459706…`; the directive's printed `0.05684015` is false
   (`|diff|=1.59066e-7`). Its own parenthetical gives the right value.
2. **`D=5`:** the displayed equality `Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5)` is missing the
   denominator; actual is
   `2L(s,χ_{-4})L(s,χ_5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1` with value
   `0.685017105054…`, and **not entire** (pole at `s=2πi/log 2`). The directive's parenthetical
   ("audit: actual has local/ζ(2s) factors") is correct; the display is incomplete.
   `TwinForestD5.lean` is finite `ZMod 2` algebra only.
3. **`δ_AC`:** actual `0.8289509286538317` (`0.8289509287±2e-9`, N=24/32/40; Round-30 partial
   output confirms N=32/48/64 to `2.22e-16`). The directive's `0.703` is false.
   Lean proves only the upper bound `δ_AC≤19/20` (plus retained `49/50`); **no lower bound and no
   two-sided bracket**.
4. **`D=71`:** all seven forms are correct reduced primitive forms of disc `-71`; weights are
   correct. "Three conjugate weight-1 D7 newforms" is misleading: it is **one** LMFDB orbit
   `71.1.b.a` of dimension 3 over `3.3.49.1`, with `Cl(-71)=C_7` and `Gal(H/Q)=D_7` (order 14).
   The directive lists `Q3=[3,±1,6]` before `Q4=[4,±3,5]`, reversed vs class-group powers
   `g²=[4,−3,5]`, `g³=[3,1,6]`; ascending weights in the listed order give **9 Hecke
   violations** for `p≤19` (trace still matches).
5. **Lean inventory:** exactly 17 `BerggrenZeta` modules and 9 baseline `Prove2meBridge` modules
   exist, zero `sorry/admit/native_decide/axiom`; prior Round-30 logs: builds 8044/8728 jobs,
   `check_axioms` 108/40 declarations, standard axioms only. `GenericPoleCancellation.character_sum_zero`
   is already stated for arbitrary finite `[Group G] [Fintype G]`, not only cyclic `C_n`.
6. **Higher-dimensional baseline:** `Hurwitz`, `P4` (θ_{P4}=6 f_{11/2}), `E8`, `Leech`, `C8`,
   `P8=103680` (zonal root value), tower `k12,14,18,20,24`, `S24` and `S28` matrices are all
   numerically confirmed. Quaternion `B_{11,∞}` leading identity is `Θ_{Q0}−Θ_{Q1}=4 f11`;
   raw difference starts `(4,−8,−4,8)`, normalized by 4 gives `(1,−2,−1,2)`.
7. **GKP Hermite invariants:** the five values are correct as standard Hermite invariants
   `γ(L)=min‖v‖²/covol(L)^{2/d}` (unit-covolume squared minimum): `1, 2/√3, √2, 2, 4`.
   The word "symplectic" is neither defined nor used in Round 30; and the ordering does **not**
   imply GKP error ordering at fixed per-quadrature `σ`.
8. **Track feasibility:** all four tracks are numerically/algebraically testable, but Track 1's
   `β≈δ_AC` label conflicts with `ERRATA.md` §8 (`1+δ/2` or `1+δ` for a 2D cavity); Track 2's
   finite-abelian theorem is already covered by the existing general theorem; Track 3 must define
   `Δ_env` and pure-loss convention and handle the even-coefficient parity obstruction for
   `f14/f15`; Track 4 starts from a falsified single-aperture H5A and must compare at matched
   width and equal spectral window.

## 1. Claim-by-claim audit table

| Part-I claim | Actual verified | Evidence | Status / correction |
|---|---|---|---|
| §1 `M_A`, `M_B`, `M_C`; dets `+1,-1,+1`; `N_A²=N_C²=0` | Exact; triples `(5,12,13)`, `(21,20,29)`, `(15,8,17)` | audit §B; `round29_baseline_audit.py` | **TRUE** |
| §1 `Z_{Z[i]}=4ζ(s)L(s,χ_{-4})`, `Res_{s=1}=π` | `4·1·(π/4)=π` | audit §B; `ClosedForm.lean` | **TRUE** |
| §1 `Z_T(2)=6G/π²−1/2≈0.05684015` | `0.05684030906615824443094597…`; `\|diff\|=1.59066e-7` | audit §B; `round29/baseline-audit.md` | **FALSE as printed**; use `0.056840309066…` |
| §1 Perron leakage `O(X^{1/2}/(1+\|t\|))` | Explicit `\|Re(πX^{1/2+it}/(1/2+it))\|≤πX^{1/2}/√(1/4+t²)`; numeric max ratio 1.0 | audit §B; `PerronKernel.lean` | **TRUE** |
| §1 Rational Scale `Z_{H^α}(s)=Z_H(αs)` | Definitional under repo `H^α(x)=H(x)^α`; analytic functoriality not formalized | `round29/baseline-audit.md` §A | **TRUE by definition; caveat** |
| §2 `GenericPoleCancellation` for finite cyclic `C_n`: Σχ=0; odd `n`: `1+2Σcos=0` | Already proved for arbitrary finite `[Group G] [Fintype G]` (`character_sum_zero`) and `odd_cosine_combination` | `lean/prove2me-bridge/Prove2meBridge/GenericPoleCancellation.lean:60,171` | **TRUE; general already** |
| §2 `D=5`: `Z_{F1}−Z_{F2}=2L(s,χ_{-4})L(s,χ_5)` ("entire"?) | `2L(s,χ_{-4})L(s,χ_5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`; at `s=1`: `0.685017105054`; pole at `s=2πi/log 2` | audit §C; `ERRATA.md` §9 | **INCOMPLETE / NOT ENTIRE**; parenthetical audit note correct |
| §2 `D=23`, `D=31`, `D=47` weights/forms | Discs `-23` (3), `-31` (3), `-47` (5) reduced primitive forms; weights sum 0 to `<1e-30`; `D=31` is `31.1.b.a` not `ηη31` | audit §C; `round27/investigation1-d23-47.md`; `ERRATA.md` §9 | **TRUE; use `/ζ(2s)` and `31.1.b.a`** |
| §2 `D=71` forms and heptagonal weights | Seven forms disc `-71`, primitive; `1+2cos(2πj/7)+2cos(4πj/7)+2cos(6πj/7)=0` for j=1,2,3 | audit §C; `output_round29_e8_s24_d71.txt` | **TRUE for forms/identity** |
| §2 `D=71`: "three conjugate weight-1 D7 newforms" | One orbit `71.1.b.a`, dim 3 over `y³−y²−2y+1` (`3.3.49.1`), CM by `Q(√−71)`; PARI first coeffs match; `Cl=C_7`, `Gal(H/Q)=D_7` | audit §C; `round29/track3-e8-s24-d71.md:22,104,155` | **MISLEADING label**; say "three embeddings of one orbit" |
| §2 `D=71` list order `Q3=[3,±1,6]`, `Q4=[4,±3,5]` | Class-group order is `Q1→Q2→Q4→Q3` (`g²=[4,−3,5]`, `g³=[3,1,6]`) | audit §C; `output_round30_baseline_audit.txt:80-81` | **ORDER CAUTION**; listed ascending weights → 9 Hecke violations for p≤19 |
| §3 IFS maps "`g_C` on `[0,1/3]`, `g_B` on `[1/3,1/2]`, `g_A` on `[1/2,1]`" | Maps are defined on `[0,1]`; those intervals are their **images**: `g_C([0,1])=[0,1/3]`, etc. | audit §D; `round29/baseline-audit.md:100` | **DOMAIN WORDING FALSE/AMBIGUOUS** |
| §3 `δ_AC≈0.703` with two-sided Lean bracket | Actual `0.8289509286538317`; Lean only `Summable height^{-(19/20)}` ⇒ `δ_AC≤19/20` (also `49/50`, no lower bound) | audit §A/D; `ParabolicSubmonoid.lean:2721`; `round29_resonance_table.json` | **FALSE**; never use `0.703` or "two-sided bracket" |
| §3 `InducedJumpMap`: `M_A^k=I+kN_A`, `M_C^k=I+kN_C`, p-periodicity, derivatives `9/25`, `1/4` | Exact k=1..12; sharp at k=1, x=1/3 and y=1/2; Lean theorem names present | audit §A/D; `InducedJumpMap.lean:78,88,125,132,237,255,322,327` | **TRUE** |
| §3 Round-29 atlas N=24/32/40, p=5,7,11,13 | δ agreement `<1e-15`; 24 roots Im≤30; `Δ_p=0.202106887, 0.234314870, 0.235746694, 0.223647665`; principal dominates; `Δ_ess=0.355511067` | audit §D; `output_round29_complex_ruelle.txt`; JSON | **TRUE numerically** |
| §3 Selberg lengths: det+1 `2 arccosh(\|tr\|/2)`, det−1 `2 arcsinh(\|tr\|/2)` | Correct for `\|tr\|>2`; `B` gives `2 asinh(1)=1.7627471740`; `AB` `2 asinh(2)=2.8872709504`; `AC` `2 arccosh(2)=2.6339157938`; `A,C` parabolic `tr=2` give 0 | audit §D | **TRUE but incomplete**; state hyperbolic condition and parabolic exception |
| §4 Hurwitz `Z_H=24(1−2^{1−s})ζ(s)ζ(s−1)` | Matches D4/Hurwitz theta coefficients at q-height `n=‖v‖²/2`, n≤10: `24,24,96,24,144,…` | audit §E | **TRUE** |
| §4 `P4→S_{11/2}(Γ0(4))`; Tunnell | `P4=H4/2`; `θ_{P4}=6f_{11/2}` n≤10; Round-26 output `θ_{H4}=12f_{11/2}`. Tunnell in repo: `2A=B` odd, `2C=D` even | audit §E; `output_round26_quads_harmonic.txt:52,64`; `round27/investigation3-tunnell.md:42-43` | **TRUE; apply ERRATA §9 Tunnell parity** |
| §4 `Z_{E8}=240ζ(s)ζ(s−3)`; `(1/720)(Z_{E8^3}−Z_{Λ24})=L(s,Δ)`; Leech `n2=196560, n3=16773120` | `θ_{E8}=E4`, `θ_{Λ24}=E4³−720Δ`: coefficients `1,0,196560,16773120`; `n3/2^24=99.975586%` | audit §E | **TRUE; clarify `Z_{E8^3}` = Epstein zeta of E8⊕E8⊕E8, not `(Z_{E8})³`** |
| §4 `C8=11520t^8−16128t^6+6720t^4−840t²+15`; `P8` shell sum `103680` | Exact Gegenbauer(8,3); `C8(1)=1287`, `C8(1/2)=18`, `C8(0)=15`; ODE holds; zonal value at a root `16(2·1287+112·18+126·15)=103680` | audit §E; `E8HarmonicDelta.lean:392`; `output_round28_e8_tower.txt:42` | **TRUE; 103680 is root value, shell q¹ coefficient = 240×103680 = 24,883,200 = 720·34,560** |
| §4 tower `k8,12,14,18,20` (`S24` over `Q(√144169)`), `k24` (`S28` over `Q(√18209)`) | `C_k` formula equals Gegenbauer for all six k; `S24 T2=[[696,1],[20736000,384]]`, disc `24²·144169`; `S28 T2=[[108936,116424],[-108000,-117216]]`, disc `216²·18209` (`18209=131·139`) | audit §E; `round30/track4-s28-gkp.md:48-55` | **TRUE; `P20` nonunique (dim H20^W=2)** |
| §4 Round-30 weight-2 `B_{11,∞}` norm-form difference gives `f11=η²η(11τ)²` | Forms `Q0,Q1` positive definite, Gram det `121/16`; `Theta_Q0(0..4)=[1,4,4,8,20]`, `Theta_Q1(0..4)=[1,0,12,12,12]`; `Θ_Q0−Θ_Q1=4f11` through n=200; f11=`q−2q²−q³+2q⁴+q⁵+2q⁶−2q⁷+…` | audit §F; `round30/track4-s28-gkp.md:11-14`; `output_round30_s28_gkp.txt:154` | **TRUE as `4 f11`; raw difference is (4,−8,−4,8), normalized /4 gives (1,−2,−1,2)** |
| §4 GKP "symplectic Hermite invariants" `γ(Z²)=1<γ(A2)=2/√3<γ(D4)=√2<γ(E8)=2<γ(Λ24)=4` | Values are standard Hermite invariants `γ=min²/covol^{2/d}`: 1, 1.154701, 1.414214, 2, 4; strict ordering true. Round-30 script used `L_unit` and `√π L_unit`, never "symplectic Hermite" | audit §E; `pythagorean_zeta_round30_s28_gkp.py:1485-1495`; `round30/track4-s28-gkp.md:88-92` | **VALUES TRUE; name/definition nonstandard, not in repo; does not determine P_L ordering** |
| §5 2D open-cavity baseline: Round-30 single aperture `w_B=1/6` sweep vs Ruelle | H5A **FALSIFIED**: `G_max=0.068467254`, `G_lead=1.845065e-5`, nearest PR gap `Δ_5=0.202107` (66.12% away); `kmax 14→18` changes `G_max` ×9.73 (`0.06847→0.66598`); `G_max04∈[0.0255,0.0834]` over sweep | audit §G; `round30/track5-cavity-benchtop.md`; `round30_cavity_ruelle_sweep.json` | **BASELINE IS NEGATIVE; do not assume PR correlation** |
| §6 BerggrenZeta 17 modules; Prove2meBridge 9 modules | Exactly the 17 listed files exist; 9 listed bridge files exist (plus concurrent untracked `FiniteAbelianPoleCancellation.lean`); zero forbidden tokens; root imports all 17 | audit §A | **TRUE at snapshot** |
| §6 build/axioms implied baseline | Prior Round-30 logs: `berggren-zeta` 8044 jobs, `check_axioms` 108 declarations; `prove2me-bridge` 8728 jobs, 40 declarations; all standard axioms only | audit §A; `round30/output_round30_lean_track1_*` | **PRIOR LOGS VERIFIED; not re-run here under load** |

## 2. Round-30 applied results that Round-31 agents must carry forward

| Round-30 item | Verified result | Evidence | Status |
|---|---|---|---|
| Track 2 Leech codec | Codec parity PASS (85,900 B; exhaustive 16,773,120 indices 0 mismatches). H2A global-scale Leech 1.02 bpw loses to binary sign in Recall@10 (0.1040 vs 0.2358); per-24D 1.67 bpw gives 0.3638. H2B router only dominates at τ=2. | `round30/SUMMARY.md:46-58`; `round30/track2-leech24-rag.md` | Mixed / falsified headline |
| Track 4 H4A `S24→S28` | Confirmed: det `3032440064803570723061760000≠0`; `a2=−4140±108√18209`, `a3=−643140±20736√18209`; PARI matches n≤60 | `round30/track4-s28-gkp.md:10,46-62` | Confirmed |
| Track 4 H4B `X0(11)` | Confirmed: maximal order of `B=(-1,-11)` class number 2; `Θ_Q0−Θ_Q1=4f11` n≤200; PARI `dim S2(Γ0(11))=1` | `round30/track4-s28-gkp.md:11-14` | Confirmed (with factor 4) |
| Track 4 H4C GKP | Exact decoders validated; unit-covolume U falsifies uniform suppression (only A2 better at σ=0.25, +0.49 dB); standard GKP lattice G at σ=0.25 gives A2 +3.04, D4 +4.37, E8 +12.89, Leech +38.51 dB; at σ=0.35 D4 −0.38, E8 −0.56, A2 +1.16, Leech +2.31 dB | `round30/track4-s28-gkp.md:15,118-150` | Normalization-dependent |
| Track 5 H5A cavity | Falsified (see table above): 0.06847 vs PR ≥0.202; truncation-dependent ×9.73 | `round30/track5-cavity-benchtop.md:12-13,108-120` | Falsified |
| Track 5 H5B chirp | Pass: measured centers 2644.19/4325.26 Hz; error 0.2088%/0.0974% vs lossy TMM (`<1.5%`) | `round30/track5-cavity-benchtop.md:137-142` | Pass |
| Track 3 Weyl/BGS | **Not completed**: Round-30 summary lists it PENDING; output at audit time only reaches discovery (`220` candidates → `217` N=16 roots) and has no Weyl fit or `p=17,19,23` Δ_p table; no track3 report or `round30_audit.py` exists at snapshot | `round30/SUMMARY.md:89-97`; `output_round30_weyl_bgs.txt` | **Deferred/incomplete** |

## 3. Feasibility and cautions for the Round-31 tracks

1. **Track 1 (Weyl β).** Use `δ_AC=0.8289509287±2e-9`, never `0.703`. No Weyl fit exists in
   Round 29/30: the Round-29 atlas has only 24 roots for `Im≤30`, strict `<1e-8` across
   `N=24,32,40` holds for only 10/24, `N=24` drifts up to `2.21e-4`, and `N=32→40` reaches
   `1.48e-7`. `ERRATA.md` §8 / `round28/application3-photonic-acoustic.md` §4 state that the
   physical 2D open-cavity fractal Weyl exponent is `α=(D+1)/2` giving `1+δ/2=1.414475`
   (repeller dim `δ`) or `1+δ=1.828951` (stable & unstable each `δ`), **not** `δ`; only an
   abstract 2D quantum-map toy gives `δ`. Fit `β` and report CIs/R² against all four values
   `{0.82895, 1, 1.41448, 1.82895}` rather than labelling `β≈δ_AC` as "Fractal Weyl".
   The Round-30 partial N=16 scan found 217 roots up to `Im≤100`; stability at `N=48/64` has not
   been completed, so high-T roots may be mostly unstable.
2. **Track 1 (p=17,19,23 BGS).** `Γ_θ` is an index-3 lattice containing `Γ(2)`, **not a thin
   group**; BGS does not apply. Use "twisted Ruelle gap" `Δ_p=δ_AC−max_{ρ≠1} Re σ1(p,ρ)` and
   define `Δ_∞`. Round 28 already reported low-N principal roots for p=17,19,23
   (`Δ=0.240777, 0.252245, 0.261514` at N=6) and p=29,31; Round 29's N=24/32/40 refinement
   changed p=11/13 values (e.g. p=13 `0.253108→0.223648`), so N-convergence is essential.
   Round-30 script notes `K_EM=8` Euler–Maclaurin noise scales like `p^{2k−1}` and switched H3B
   to `K_EM=4`; log the `K_EM` and Chebyshev N stability. All-irrep decomposition was only done
   for `p≤17` (Round 28) and `p=5..13` (Round 29); `p=19,23` discrete series are untested unless
   you build them.
3. **Track 2 (FiniteAbelianPoleCancellation).** `GenericPoleCancellation.character_sum_zero`
   already proves `∑g χ(g)=0` for any finite group `[Group G] [Fintype G]`, and
   `character_orthogonality` handles `∑χ(g)·R=0`; the `C_2×C_2` case is a direct corollary.
   Class-group check: `h(-84)=h(-120)=4`, both `[2,2]`. Keep the honest scope note: this is
   finite character orthogonality with an abstract residue `R`, not analytic pole cancellation.
4. **Track 2 (QuaternionX011).** Round-30 names the forms `Q0` (principal) and `Q1`
   (nonprincipal); the directive calls them `Q1^(11), Q2^(11)`. Both are positive definite
   (leading principal minors all positive, Gram determinant `121/16`), and exact counts are
   `Θ_Q0(0..4)=[1,4,4,8,20]`, `Θ_Q1(0..4)=[1,0,12,12,12]`. The raw difference is
   `(4,−8,−4,8)` at `n=1..4`, i.e. `4f11`; the "normalized difference (1,−2,−1,2)" must
   explicitly divide by 4. No integral-lattice theta difference can equal `f11` itself because
   every lattice theta coefficient for `n≥1` is even (`x↔−x`).
5. **Track 3 (GKP envelope/loss).** `Δ_env` and `γ_loss` are **not defined anywhere in the
   Round-30 code/reports**; Round 30 only used pure Gaussian displacement noise with `σ∈{0.25,0.30,0.35}`
   and ideal lattice sums. Define explicitly: envelope functional (e.g. `exp(−Δ_env·…)` on
   lattice sum or density), whether applied to q and p symmetrically, and state normalization;
   pure-loss convention (`η=1−γ_loss` vs attenuation), covariance map (in vacuum units
   `V→ηV+(1−η)/2·I`), and whether finite-energy envelope distortion is included. Do not claim
   "exact physical loss threshold" from 200k Monte Carlo per point without variance reduction:
   Round 30's Leech G σ=0.25 had 0 direct events in 200k (importance sampling gave
   `1.1071e-7±8.18e-9`). The Hermite ordering does not guarantee error ordering: at σ=0.35 under
   G, D4/E8 are worse than Z² (−0.38/−0.56 dB) despite larger γ.
6. **Track 3 (X0(14)/15).** `dim S2(Γ0(14))=dim S2(Γ0(15))=1` (PARI); the eta products
   `ηη2η7η14` and `ηη3η5η15` exactly match the unique normalized newforms through n=30
   (`f14=q−q²−2q³+q⁴+…`, `f15=q−q²−q³−q⁴+q⁵+…`), with 0 Hecke-multiplicativity violations for
   coprime `mn≤30`. The phrase "Eichler orders of levels 14 and 15" is ambiguous: a definite
   quaternion algebra of discriminant `D` with Eichler level `M` gives modular level `D·M`
   (e.g. `B_{2,∞}` with `M=7`, or `B_{7,∞}` with `M=2`, for level 14; `B_{3,∞}` with `M=5`
   or `B_{5,∞}` with `M=3` for level 15). Also `f14,f15` have odd coefficients (`a(1)=1`), so a
   raw difference of two lattice theta series (always even) cannot equal them; expect a factor
   2 or 4 (as in `4f11`), or divide explicitly and state the normalization.
7. **Track 4 (3 apertures).** Exact gaps are `[1/5,1/4]` (1/20), `[1/3,1/2]` (1/6),
   `[3/5,2/3]` (1/15), sum `17/60`; the concurrent script correctly uses these and matches
   `[11/40,67/120]` for the matched single aperture. But Round-30 H5A already falsified the
   single-aperture correspondence: at `w_B=1/6`, `G_max=0.06847`, nearest PR gap `0.202107`
   (66% away), and `G_max` is truncation-dependent (×9.73 when `kmax` 14→18). The Round-30
   sweep gives `G_max=0.07555` at `w=0.25` and `0.11561` at `w=0.291667`, with low-γ
   `G_max04≤0.0834`; a 17/60 aperture will not reach PR scales 0.202–0.456 unless the
   multi-aperture geometry changes the low-lying spectrum dramatically. Report matched-width
   parity, same `kmax`, `N=48` vs `N=36/60` resolution (smallest gap is 1/20 = 2.4 cells at N=48
   and 1.8 cells at N=36), and carry the Round-29/30 negative prior result.
8. **Lean hygiene.** Baseline is exactly 17 `BerggrenZeta` modules and 9 baseline
   `Prove2meBridge` modules (`Definitions/` has 12 files), all free of forbidden tokens; prior
   builds/axiom logs are standard. A concurrent untracked
   `FiniteAbelianPoleCancellation.lean` appeared during this audit at 17:38; Track 2 must update
   `Prove2meBridge.lean`/`Basic.lean` and `scripts/check_axioms.lean` and re-run the full build.
   `ParabolicSubmonoid` still gives only the upper bound; do not describe it as a two-sided
   bracket.

## 4. Reproduction

```bash
cd ~/newmath
python3 experiments/round31_baseline_audit.py > experiments/output_round31_baseline_audit.txt
git -C ~/lean status --short   # expected empty
```

Audit script summary: **130 passed, 0 failed** (`elapsed ~7.5 s`). The checks cover matrices,
`Z_T(2)`, D=5/D=71 exact values, all reduced-form counts, PARI D=71 dimension/coefficients,
IFS domains/derivatives/powers, `δ_AC` JSON and Round-30 partial output, Round-29 atlas gaps,
Selberg lengths, Hurwitz/P4/E8/Leech/S24/S28, GKP Hermite invariants, quaternion `Q0/Q1`
counts, f11/f14/f15 eta products and Hecke relations, Round-30 cavity/aperture results, and
Lean module/token/prior-axiom-log inventory.
