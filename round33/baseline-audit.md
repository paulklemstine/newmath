# Round 33 baseline audit — PART I claims, PART II track feasibility, and errata

**Date:** 2026-12-31 (UTC 2027-01-01 03:18).
**Scope:** independent audit of `round33/directive.md` PART I against the repository (Rounds 1–32), and mathematical/feasibility audit of Tracks 1–5.
**Read-only boundary:** `/home/raver1975/lean` was not modified (`git -C /home/raver1975/lean status --short` empty); all writes are under `/home/raver1975/newmath/round33` and `/home/raver1975/newmath/experiments`.
**Script/output:** `experiments/round33_baseline_audit.py` → `experiments/output_round33_baseline_audit.txt`: **95 checks, 95 passed, 0 failed**.
**Snapshot caveat:** at audit start the Lean tree had exactly the 31 baseline modules (20 `BerggrenZeta` + 11 `Prove2meBridge`).
During the audit, concurrent Round-33 Track-2 agents created `BerggrenZeta/QuaternionX015.lean` (21:14 local) and `BerggrenZeta/QuaternionNormBounds.lean`; the audit script lists them as post-snapshot extras and does not count them as Round-32 baseline.

## 0. Verdict box

1. **PART I is mostly correct.** The three known bad values remain dangerous if re-printed: `Z_T(2)=0.05684015` is false (true `0.05684030906615824443094597…`, difference `1.59066e-7`); the `D=5` class-labelled difference is **not entire** (it has `(1−2^{-s})(1+5^{-s})ζ(2s)` in the denominator); `δ_AC≈0.703` and a "two-sided Lean bracket" are false (`δ_AC=0.8289509286538317`, Lean proves only `δ_AC≤19/20`).
2. **New mathematical erratum in Track 4 (not in Part I).** `χ12` is **not** the Saito–Kurokawa lift of `Δ` (weight 12); `SK: S_{2k−2}(SL2)→S_k(Sp4(Z))` maps `Δ` to weight `7` (odd, hence zero). `χ12` is the SK lift of the unique weight-22 level-1 newform `f22` (`a_2=-288, a_3=-128844`), so `λ_{χ12}(T(p))=a_p(f22)+p^{11}+p^{10}`. The directive's `τ(p)+p^{11}+p^{10}` gives `3048, 236448` at `p=2,3`, contradicting Round 32's `2784, 107352`.
3. **Track 4 Niemeier pairing caution.** Among `E8^3, D24+, D12^2, Λ24` the root counts are `720, 1104, 528, 0` — all distinct. There is **no genus-1-isospectral pair** among these four, so "every pairwise difference of genus1-isospectral lattices" is vacuous unless isospectral pairs (e.g. `D16+E8`/`E8^3` or `A17E7`/`D10E7^2`) are included. Pairwise differences of the four listed lattices are not cusp forms.
4. **Track 1/3/5 cautions.** Burchards' arXiv:2502.09514 is correctly cited, but its E8/Leech optimality is **conditional on numerically checked assumptions** and is about ideal infinite-energy distance, not finite-energy logical fidelity; the 8D radial basis uses `C_k^{(3)}` (`d=8`, `λ=3`, `n=4` modes). `M_B` has `det=-1`, so it is not in `SL2(Z)⋉Z²`; use `GL2(Z)⋉Z²` or omit `B` (W_no-run uses only A,C). The top-8 longest-lived modes are a survival-biased extreme tail across 11 bands (mean `γ≈0.0138` vs global mean `0.3188`), so a "same mean" randomized null is ambiguous.

## 1. PART I claim-by-claim audit

| PART I claim | Actual verified | Evidence path | Correction / status |
|---|---|---|---|
| §1 `M_A,M_B,M_C`, dets `+1,-1,+1`, `N_A²=N_C²=0` | Exact; `N_A=[[1,-1],[1,-1]]`, `N_C=[[0,2],[0,0]]` | audit §B | **TRUE** |
| §1 `Z_{Z[i]}=4ζ(s)L(s,χ_{-4})`, `Res_{s=1}=π` | `4·(π/4)=π` | audit §B; `lean/berggren-zeta/BerggrenZeta/ClosedForm.lean` | **TRUE** |
| §1 `Z_T(s)=[1/(2(1+2^{-s}))](ζL/ζ(2s)−1−2^{-s})`, `Z_T(2)≈0.05684015` | `0.05684030906615824443094597…`; `|diff|=1.59066e-7`; exact `6G/π²−1/2` | audit §B; `round29/baseline-audit.md` | **FALSE as printed**; use `0.056840309066…` |
| §1 Perron leakage `O(X^{1/2}/(1+|t|))` | `|Re(πX^{1/2+it}/(1/2+it))|≤πX^{1/2}/√(1/4+t²)`; grid max ratio `1.0000000000` | audit §B; `lean/berggren-zeta/BerggrenZeta/PerronKernel.lean` | **TRUE** (explicit constant) |
| §1 Rational Scale Principle `Z_{H^α}(s)=Z_H(αs)` | Definitional under repo convention `H^α(x)=H(x)^α`; analytic functoriality not formalized | `round29/baseline-audit.md` | **TRUE by definition**; caveat |
| §2 `NonAbelianTraceCancellation.lean`: finite `G`, `ρ:G→GL_n(C)`, no invariant vector ⇒ `Σρ(g)=0`, `Σtr(ρ(g))R=0`; S3 2D irrep | `HasNoInvariantVector`, `group_average_eq_zero`, `trace_sum_eq_zero`, `trace_mul_residue_zero`, `rhoS3_invariant_free` exist | audit §A; `lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean` | **TRUE**; finite-dimensional linear algebra only, `R` abstract |
| §2 `FiniteAbelianPoleCancellation.lean` arbitrary finite abelian; `GenericPoleCancellation.lean` "(R30): cyclic" | First is general `[CommGroup G] [Fintype G]`. Second's `character_sum_zero` is already general `[Group G] [Fintype G]`; `character_orthogonality` is cyclic | audit §A; `lean/prove2me-bridge/Prove2meBridge/{FiniteAbelianPoleCancellation,GenericPoleCancellation}.lean` | **TRUE but "cyclic" is incomplete**: use "generic finite-group character sum; cyclic instances/odd-cosine theorem" |
| §2 disc `D=5` caveat "local/ζ(2s) factors not entire; TwinForestD5 finite Z/2" | `2L(s,χ_{-4})L(s,χ_5)/[(1−2^{-s})(1+5^{-s})ζ(2s)]`; at `s=1` `0.68501710505369`; pole at `2πi/log2`; `TwinForestD5` has `abbrev ClassGroup5 := ZMod 2` | audit §C; `lean/berggren-zeta/BerggrenZeta/TwinForestD5.lean` | **TRUE**; no analytic two-forest theorem |
| §2 disc `D=23,31,47,71` modules `CubicForestD23`, `DihedralForestD47/71` | `CubicForestD23`, `DihedralForestD47`, `DihedralForestD71` exist; `D=31` has **no dedicated file**, only `modelD31` in `GenericPoleCancellation` (disc −31, `C3`) | audit §A,§C; `lean/.../{CubicForestD23,DihedralForestD47,DihedralForestD71}.lean` | **PARTIAL**: no `DihedralForestD31.lean`; all are finite/algebraic models |
| §3 IFS `g_C=x/(1+2x) ([0,1/3])`, `g_B=1/(2+x) ([1/3,1/2])`, `g_A=1/(2−x) ([1/2,1])` | Maps are defined on `[0,1]`; those are their images: `g_C=[0,1/3]`, `g_B=[1/3,1/2]`, `g_A=[1/2,1]` | audit §D | **DOMAIN WORDING AMBIGUOUS**: say images, not domains |
| §3 `δ_AC≈0.703<1`; "certified two-sided Lean bracket" | `δ_AC=0.8289509286538316` (`N=32/48/64`: `…317/…315/…316`). `ParabolicSubmonoid.lean` proves only `Summable (height^{-(19/20)})` and `height^{-(49/50)}`; no lower-bound/bracket theorem | audit §D; `lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean:2721,2761` | **FALSE**; say numerical `0.8289509287±2e-9`, Lean upper bound `≤19/20` only |
| §3 `InducedJumpMap`: `M_A^k=I+kN_A`, etc.; derivative bounds `9/25`, `1/4` | Verified in earlier audits and present in `InducedJumpMap.lean` | `round32/baseline-audit.md`; `lean/.../InducedJumpMap.lean` | **TRUE** |
| §3 `W_AC,W_AB,W_no-run`; `δ=0.828950928653832, 0.719498024836644, 0.398073004662983`; H1A/H1B falsified; no-run β≈0.826; BGS shrink | JSON adopted: `0.8289509286538316`, `0.7194980248366437`, `0.3980730046629834`; H1A unique accepted `50/94/17`; no-run `β[10,100]=0.825752±0.019040`; BGS no-run `0.07307..0.12668` all `<` AC `0.20211..0.23642` | audit §D; `experiments/round32_phase_weyl.json`; `round32/track1-phase-weyl.md` | **TRUE numerically**; all Weyl fits remain range-dependent/not established |
| §3 "`W_no-run` … 4-state SFT lim sup" / "convex-cocompact" wording | The allowed language `A,C` with no `A^3,C^3` is a subshift, not a monoid; its **full** limit set has hull `[3−2√2,1/√2]=[0.1715728753,0.7071067812]` (e.g. periodic word `ACC` fixed at `3−2√2`). The block-boundary return section maps `[1/2,1]` into `[6/11,5/7]`; ambient group `<A,C>=Γ_θ` is a finite-index non-uniform lattice with cusps, not convex-cocompact | audit §D; `round32/baseline-audit.md` §§0,2 (earlier correct hull); `round32/track1-phase-weyl.md:21` | **MISLEADING**: "zero parabolic cusps" holds only for the subshift limit set; do not call the group/monoid convex-cocompact. Round32's `Λ_no_run⊂[6/11,5/7]` is only a block-section bound, not the full limit set |
| §3 Selberg lengths: det+1 `2arccosh(|tr|/2)`, det−1 `2arcsinh(|tr|/2)`; require `|tr|>2` | `B: 2asinh(1)=1.7627471740`, `AB: 2asinh(2)=2.8872709504`, `AC: 2arccosh(2)=2.6339157938`; `A,C` (`tr=2`) parabolic length 0 | audit §D | **TRUE for hyperbolic words**; keep `|tr|>2` and parabolic exception |
| §4 `QuaternionX011 → f11=η²η11²`; `QuaternionX014 → Θ(Q14_0)−Θ(Q14_1)=6f14`; Python `Q15 → 4f15` | Q11 counts `Q0=(4,4,8,20)`, `Q1=(0,12,12,12)`, raw diff `(4,−8,−4,8)=4f11`; Q14 counts `(6,0,6,6)` and `(0,6,18,0)`, raw diff `(6,−6,−12,6)=6f14`; Q15 counts `(4,4,0,12)` and `(0,8,4,16)`, raw diff `(4,−4,−4,−4)=4f15`; eta leading coefficients match | audit §E; `experiments/output_round31_gkp_lossy.txt:288-345`; `lean/.../QuaternionX011.lean`, `QuaternionX014.lean` | **TRUE**; Lean Q11/Q14 proves only finite `n≤4` counts/algebra, not all-`n` theta or analytic Eisenstein decomposition. Q15 is Python only (as stated) |
| §4 "normalized difference (1,−1,−1,−1)" for level 15 | `(Θ(Q15_0)−Θ(Q15_1))/4=(1,−1,−1,−1)` = leading coefficients of `f15`; raw difference is `(4,−4,−4,−4)` | audit §E; `output_round31_gkp_lossy.txt:317-319` | **TRUE as normalized**; state divisor 4 |
| §4 `E8` `Z=240ζ(s)ζ(s−3)`; `(1/720)(Z_{E8^3}−Z_{Λ24})=L(s,Δ)`; Leech shells `196560,16773120` (99.976%) | `θ_E8=E4`, `θ_Leech=E4^3−720Δ`; `θ_E8^3−θ_Leech=720Δ`; Leech `q^2,q^3 = 196560,16773120`, `16773120/2^24=99.975586%` | audit §E; `experiments/output_round28_e8_tower.txt` | **TRUE**; clarify `Z_{E8^3}` is Epstein zeta of `E8⊕E8⊕E8`, not `(Z_E8)^3` |
| §4 `C8(t)=11520t^8−16128t^6+6720t^4−840t^2+15`; `P8` root value `103680`; shell coeff `24,883,200`; `S12,S16,S18,S22,S24` over `Q(√144169)`, `S28` over `Q(√18209)` | `C_8^{(3)}` exact; `C8(1)=1287`; zonal root `16(2·1287+112·18+126·15)=103680`; `240·103680=24883200`; S24 T2 `[[696,1],[20736000,384]]`, disc `24²·144169`; S28 `a2=−4140±108√18209` (`18209=131·139`) | audit §E; `output_round28_e8_tower.txt`; `output_round30_s28_gkp.txt` | **TRUE**; note only `S24` needs `Q(√144169)`; `S12,S16,S18,S22` are 1-dimensional rational spaces; `103680` is the zonal root value, not the theta shell coefficient |
| §4 `SymplecticHermiteLadder`: `γ=1<2/√3<√2<2<4` | `LatticeData.hermite = minNormSq/detGram^(1/rank)`; Gram dets `1,3,4,1,1` (E8 encoded) and min norms² `1,1,2,2,4`; values exact | audit §E; `lean/berggren-zeta/BerggrenZeta/SymplecticHermiteLadder.lean:427-488` | **VALUES TRUE; NAME MISLEADING**: standard Hermite invariants, not "symplectic". Lean encodes E8 det and Leech data as cited constants; no Leech construction |
| §4 "GKP Hermite invariants are ordinary Hermite invariants not 'symplectic'; ordering does not determine error ordering" | Confirmed by definition above; Round31/30 showed D4/E8 worse than square at `σ=0.35` while Hermite order is fixed | `ERRATA.md` §11,§13; `round31/track3-gkp-loss.md` | **TRUE caution** |
| §4 Round32 GKP+Steane: soft beats hard; threshold shifts negative; weight8 zero; weight10 `−80640χ10`; weight12 `15D24+−23E8^3+8Λ24=529920χ12`; `χ10 T2,3=240,21960`; `χ12 T2,3=2784,107352` | Output confirms all; hard ANY Δ=.20 `γ_th(E8)=0.08629` vs A2 `0.09415` shift `−0.00786`; soft `0.10267` vs `0.12435` shift `−0.02168`; soft beats hard 28/28 cells (ratios 1.33–3.61 E8, 2.10–3.30 A2); weight8 0 mismatches over 76 T | audit §E; `experiments/output_round32_gkp_siegel.txt`; `round32/track3-gkp-siegel.md` | **TRUE**; note `χ12` Hecke values are correct but the Track-4 SK identification is wrong (see §2 below) |
| §5 High-k scattering: unitarity max `2.396e-14`, pole stability `~7.7e-5`, H4A falsified, `γ_min` ranges and widths | JSON: unitarity max `2.3955066e-14` (44 rows all pass), reciprocity `2.3083e-14`; `M→1.5M` max rel `6.48696e-5`, combined with margin `7.71937e-5`; 668 production poles; `γ_min` 3-ap `0.00484644..0.04886281`, single `0.00365886..0.03035880`; H4A falsified; widths `1/20+1/6+1/15=17/60`, matched single `67/120−11/40=17/60` | audit §F; `experiments/round32_semiclassical_poles.json`; `round32/track4-semiclassical.md` | **TRUE**; pole accuracy is only `~1e-5..1e-4`, not `1e-10`; no PR-gap convergence |
| §6 Lean inventory `20+11=31` modules | At audit start exactly the 20 + 11 listed; all 20 baseline BerggrenZeta modules imported by `BerggrenZeta.lean`; no `sorry/admit/native_decide/axiom` declaration lines | audit §A | **TRUE at snapshot**; concurrently added Round33 files are outside Part I baseline. Part III's `22+12=34` is the expected post-Track-2 count, not the baseline |

## 1.1 Independent numerical snapshot (all recomputed by the audit script)

| Quantity | Recomputed value | Source / check |
|---|---:|---|
| `Z_T(2)=6G/π²−1/2` | `0.0568403090661582444309459705992` | mpmath; differs from `0.05684015` by `1.590661582e-7` |
| `D=5` class-difference at `s=1` | `0.68501710505369` | `2L(1,χ_{-4})L(1,χ_5)/[(1−1/2)(1+1/5)ζ(2)]` |
| `δ_AC` (`N=32,48,64`) | `0.8289509286538317, 0.8289509286538315, 0.8289509286538316` | `round32_phase_weyl.json` |
| `δ_AB`, `δ_no-run` | `0.7194980248366437`, `0.3980730046629834` | same JSON |
| Full `W_no-run` limit-set endpoints | `3−2√2=0.171572875254`, `1/√2=0.707106781187` | periodic words `ACC` and `CAA`; audit §D |
| Block-section images on `[1/2,1]` | `CA:[4/7,3/5]`, `CAA:[7/10,5/7]`, `CCA:[6/11,5/9]`, `CCAA:[11/16,9/13]` | finite block IFS; audit §D |
| `W_no-run` BGS gaps `p=5,7,11,13,17` | `0.126680966, 0.099447425, 0.073074301, 0.082270579, 0.113342675` | `round32_phase_weyl.json` H1B |
| `C_8^{(3)}` / `P_8` root / theta shell | `11520t^8−16128t^6+6720t^4−840t²+15` / `103680` / `24,883,200` | sympy; `output_round28_e8_tower.txt` |
| S24 / S28 Hecke fields | `Q(√144169)` (T2 `[[696,1],[20736000,384]]`) / `Q(√18209)` (`a2=−4140±108√18209`) | `output_round28_e8_tower.txt`; `output_round30_s28_gkp.txt` |
| Q11 / Q14 / Q15 counts `n=1..4` | `(4,4,8,20)/(0,12,12,12)`; `(6,0,6,6)/(0,6,18,0)`; `(4,4,0,12)/(0,8,4,16)` | direct `[-2,2]^4` enumeration; matches output |
| Raw theta differences | `4f11`, `6f14`, `4f15` | same; leading `f11,f14,f15` from eta products |
| Hermite invariants | `1, 2/√3=1.154700538, √2=1.414213562, 2, 4` | Gram dets `1,3,4,1,1`; min norms² `1,1,2,2,4` |
| High-k unitarity / reciprocity max | `2.3955066e-14` / `2.3083e-14` | `round32_semiclassical_poles.json` |
| High-k pole stability (M only / combined) | `6.48696e-5` / `7.71937e-5` | same JSON |
| Top-8 mean `γ` (3-ap / single) vs global mean | `0.0138077 / 0.0103241` vs `0.318812 / 0.302464` | audit §I from JSON |

## 2. Saito–Kurokawa: exact relation and the Track-4 error

The Saito–Kurokawa/Maass lift maps `f∈S_{2k−2}(SL2(Z))` to a Siegel cusp form of weight `k` on `Sp4(Z)`, with standard Hecke normalization `λ(T(p))=a_p(f)+p^{k-1}+p^{k-2}`.

- For `k=12`, input weight is `2k−2=22`, not `12`. PARI (`mfinit([1,w,1],1)`, `mfcoefs`) gives `τ(2,3)=(−24,252)`, the weight-18 newform `a_2,a_3=(−528,−4284)`, and the weight-22 newform `a_2,a_3=(−288,−128844)`.
- `dim S_12(Sp4(Z))=1` (spanned by `χ12`) and `dim S_22(SL2)=1`, so `χ12` is the SK lift of the unique weight-22 level-1 newform `f22`. Hence
  `λ_{χ12}(T(p)) = a_p(f22) + p^{11} + p^{10}`.
  At `p=2`: `−288+2048+1024=2784`; at `p=3`: `−128844+177147+59049=107352`, matching Round 32's `χ12` output exactly.
- The directive's formula using Ramanujan `τ` gives `τ(2)+2^11+2^10=−24+3072=3048` and `τ(3)+3^11+3^10=252+236448=236448`, contradicting Round 32 (`2784, 107352`). The stated "χ12, Saito–Kurokawa lift of Δ" is therefore **false**. (`SK` of `Δ`, weight 12, would have weight `k=7`; odd-weight Siegel forms on `Sp4(Z)` vanish since `−I` is in the group.)
- Cross-check for `χ10`: `k=10`, input weight `18`, `f18` has `a_2,a_3=(−528,−4284)`; `−528+2^9+2^8=240`, `−4284+3^9+3^8=21960`, matching Round 32's `χ10` values. Thus both `χ10=SK(f18)` and `χ12=SK(f22)` are Maass-space lifts; neither is a lift of `Δ`.

## 3. Track feasibility, mathematical checks, and cautions

### Track 1 — finite-energy MacWilliams LP for E8 / Λ24

- **Citation:** `arXiv:2502.09514v2`, **"Continuous-Variable Quantum MacWilliams Identities"**, sole author **Ansgar G. Burchards**, submitted 13 Feb 2025, revised 27 Mar 2025, 26 pages (20 main + 6 appendices), quant-ph/math.MG. The paper derives CV MacWilliams identities for trace-class operators, a quantum Cohn–Elkies bound, and a CV Levenshtein bound; it argues ideal E8 and Leech GKP codes achieve optimal **distances**. The full text states E8/Leech optimality **conditional on Assumptions 1–2** (maxima of quotients `f8(√2 x)/f̂8(αx)` and `f24(√24 x)/f̂24(αx)`, verified only numerically/plots, "we do not provide formal proofs of the assumptions"), and explicitly says approximate GKP distances are not continuous at `ε=0` and the bounds are not tight for approximate codes.
- **Correction:** do not write "proved ideal infinite-energy GKP optimality" without "conditional on numerically verified Assumptions 1–2" and "distance, not finite-energy logical fidelity." The paper does not provide the finite-energy fidelity LP; that target is open/plausible, not established by the citation.
- **Dimension/normalization:** E8 is a 4-mode GKP code: symplectic dimension `n=4`, real phase space `d=2n=8` (`4 q + 4 p`), so radial Gegenbauer index is `λ=(d−2)/2=3`, not `λ=1` or `2`. `C_k^{(3)}(1)=binom(k+5,5)`; in particular `C_8^{(3)}(1)=1287` and `C_8^{(3)}(t)=11520t^8−16128t^6+6720t^4−840t²+15` matches `E8HarmonicDelta.lean`. The kernel factors as `e^{-r²/(2σ_eff²)}` with `σ_eff²=1/(2Δ_env²+1/σ²)` (e.g. `Δ_env=.20, σ=.25 ⇒ σ_eff=0.2493773`), whereas Round 31's finite-energy GKP envelope has variance `sinh(2Δ_env²)/4=0.0200213` at `Δ_env=.20`; these are different noise models and must not be equated.
- **Feasibility cautions:** (i) restricting a code by a "squeezing Δ_env" via damping the displacement kernel is not the same as a finite mean-photon/energy constraint on the code state; a rigorous bound for "any 4-mode code of squeezing Δ_env" needs an explicit energy constraint and a proof that radial symplectically-invariant averaging is legitimate. (ii) Any Fourier transform in the MacWilliams identity must state its convention: with `f̂(ξ)=∫_{R^8} f(x)e^{-2πix·ξ}dx`, an 8D Gaussian of variance `σ²` transforms to `e^{-2π²σ²|ξ|²}`; with `e^{-ix·ξ}` the `2π` changes. (iii) A finite Gegenbauer truncation + LP dual gap `<1e-8` certifies the truncated LP, not the infinite-dimensional tail; a rigorous claim needs an analytic tail bound. (iv) The Round 31–32 empirical "fidelity" is a lattice-decoding logical failure probability with explicit `σ0=0.25` and `σ_eff=√σ_tot²/√π` conventions; the LP target must match this definition (ANY vs X/Z, 256 logical Paulis vs two selected bits). The falsification test `F_LP≥F_E8` is necessary but weak (a loose upper bound passes automatically).

### Track 2 — `QuaternionX015`, `QuaternionNormBounds`, `SiegelGramInvariance`

- Level-15 counts and normalized difference check out precisely (see §1 table): `Q15_0=(4,4,0,12)`, `Q15_1=(0,8,4,16)`, raw difference `(4,−4,−4,−4)=4f15`, normalized `(1,−1,−1,−1)`. `Q15_0/Q15_1` forms are those printed in `output_round31_gkp_lossy.txt:303-320`; the identity is verified only through `n≤30` in Python. Lean can formalize finite counts and leading coefficients, not modularity or the all-`n` theta identity without substantial analytic work.
- `SiegelGramInvariance`: mathematically standard (`T(v1,v2)` PSD follows from Cauchy–Schwarz; for the 2×2 Gram matrix and `U∈GL2(Z)`, `T'=UᵀTU` gives `det T'=(det U)² det T`; for unimodular `U`, `det U=±1`, so `det T'=det T`; even-lattice diagonal entries are even because `vᵢ·vᵢ∈2Z`). No issue once "unimodular `U∈GL2(Z)`" is stated explicitly.

### Track 3 — affine `SL2(Z)⋉Z²`

- `M_A=[[2,−1],[1,0]]` and `M_C=[[1,2],[0,1]]` are in `SL2(Z)` (`det=+1`), but `M_B=[[2,1],[1,0]]` has **`det=−1`**, so it is not in `SL2(Z)⋉Z²`. `W_no-run` uses only `A,C`, so either (a) restrict the affine lift to `⟨(M_A,t_A),(M_C,t_C)⟩ ⊂ SL2(Z)⋉Z²`, or (b) use `GL2(Z)⋉Z²` (finite quotient `GL2(F_p)⋉F_p²`) and rebuild the representation theory (Round 31/32 used `SL2(F_p)` irreps).
- Example non-degenerate translations `t_A=(1,0)`, `t_C=(0,1)` have no common fixed point modulo `p=5,7,11,13` (checked). The null coboundary `t_g=(M_g−I)v0`: with `v0=(1,0)`, `t_A=(1,1)`, `t_C=(0,0)` has common fixed point `−v0=(−1,0)` mod `p`; with `v0=(0,1)`, `t_A=(−1,−1)`, `t_C=(2,0)` (both nonzero) and the same fixed point. The affine action is conjugate by translation `x→x+v0` to the linear action, so the twisted weights are cohomologous and `Δ_p^aff=0` should hold.
- Composition convention must be specified: for maps `x→M_g x+t_g`, the translation of a word `g h` is `t_g+M_g t_h`; do not simply add the letter translations. If `W_no-run` is induced on blocks `C^m A^n`, the block translation is the accumulated affine translation of that block and the twist is `e^{2πi ξ·t_w/p}`. Also note `p=5,7,11,13` all odd, so `2` is invertible in `F_p`; the `B` determinant issue is separate from the coboundary test.

### Track 4 — Niemeier genus-2 and Narain bootstrap

- For any even unimodular rank-24 lattice with `r` roots (vectors of norm² 2), `θ_L = E4³ + (r−720)Δ`. Verified coefficients:
  - `E8^3`: `r=720`, `θ=E4³`, `q^1..3=(720,179280,16954560)`
  - `D24+`: `r=1104`, `θ=E4³+384Δ`, `q^1..3=(1104,170064,17051328)`
  - `D12^2` (Niemeier lattice with root system `D12^2`; **not** the orthogonal sum `D12⊕D12`, which has determinant 16): `r=2·264=528`, `θ=E4³−192Δ`, `q^1..3=(528,183888,16906176)`
  - `Λ24`: `r=0`, `θ=E4³−720Δ`, `q^1..3=(0,196560,16773120)`
- The four root counts `720,1104,528,0` are pairwise distinct, so **no pair among these four is genus-1-isospectral**. Pairwise genus-2 theta differences are not cusp forms (their Siegel operator is the nonzero genus-1 theta difference). A cuspidal weight-12 combination needs both `Σc_i=0` and `Σc_i r_i=0`: Round 32's `15Θ_D24+−23Θ_E8³+8Θ_Λ24=529920χ12` works; another valid combination using `D12^2` is `15Θ_D12^2−11Θ_E8³−4Θ_Λ24` (genus-1 theta zero). Genuine isospectral Niemeier pairs elsewhere are e.g. `D16+E8`/`E8³` (`r=720`), `A17E7`/`D10E7^2` (`432`), `A11D7E6`/`E6^4` (`288`), `A9^2D6`/`D6^4` (`240`), `A5^4D4`/`D4^6` (`144`).
- `χ12` SK identification and Hecke eigenvalues: see §2. The directive's `λ_{χ12}(T(p))=τ(p)+p^{11}+p^{10}` is **false**; use `a_p(f22)+p^{11}+p^{10}`.
- H4B: Leech has no roots, so every nonzero `v` has `v²≥4`, hence `a,c≥2`. For `T=[[a,b/2],[b/2,c]]`, `det(2T)=4ac−b²`; `b=±3` with `a=c=2` would give `|v1∓v2|²=2`, impossible in Leech, while `b=±2` occurs (Leech shell-2 inner-product histogram has `4600` partners with inner product 2 for each vector), so `min det(2T)=12` (e.g. `T=[[2,1],[1,2]]`). Any rootful Niemeier lattice has roots of norm² 2; two distinct roots with inner product 0 or 1 give `det(2T)=4` or `3`, so Leech is uniquely maximal among rootful Niemeier lattices. State the lattice normalization (`√π` or unit covolume) and whether `r_L^{(2)}(T)>0` is required; also "Narain CFT / sphere-packing equivalence" is a heuristic framing unless the exact CFT central charge and lattice normalization are fixed.

### Track 5 — top `M=8` longest-lived modes

All poles in `experiments/round32_semiclassical_poles.json` are stored as `[Re k, Im k]` with `Im k<0`; the directive's convention `k_m=ω_m−iγ_m/2` is **exactly** `ω_m=Re k`, `γ_m=−2 Im k`. The 22 bands (11 `k_center` × 2 geometries) contain `349` (3-aperture) and `319` (matched single) production poles. Sorting by smallest `γ` gives the top 8:

| # | 3-aperture `k` | `γ` | band | single `k` | `γ` | band |
|---:|---|---:|---:|---|---:|---:|
| 1 | `50.282807764−0.002423222i` | 0.004846443 | 50 | `72.269102196−0.001829430i` | 0.003658859 | 75 |
| 2 | `72.271989795−0.002740638i` | 0.005481277 | 75 | `50.283005227−0.002769853i` | 0.005539706 | 50 |
| 3 | `100.542269422−0.003087304i` | 0.006174609 | 100 | `199.697308274−0.005033995i` | 0.010067991 | 200 |
| 4 | `275.409679544−0.007920555i` | 0.015841109 | 275 | `100.539342729−0.005314553i` | 0.010629105 | 100 |
| 5 | `50.712078808−0.008120661i` | 0.016241322 | 50 | `224.840179316−0.006133856i` | 0.012267712 | 225 |
| 6 | `199.698400233−0.009663343i` | 0.019326686 | 200 | `50.675667068−0.006172319i` | 0.012344638 | 50 |
| 7 | `47.899089282−0.010282291i` | 0.020564582 | 50 | `72.926954209−0.006889767i` | 0.013779533 | 75 |
| 8 | `224.918357805−0.010992935i` | 0.021985870 | 225 | `275.405335442−0.007152679i` | 0.014305358 | 275 |

- **Statistics:** top-8 mean `γ` is `0.0138077` (3-ap) and `0.0103241` (single); the all-pole means are `0.318812` and `0.302464`. The top 8 are an extreme tail (4–5% of the global mean), dominated by a few bands (3-ap: three in band 50, two in 225; single: two in 50, two in 75), with **no modes from bands 125,150,175,250,300**. They are not "one longest-lived mode per band."
- **Scaling:** frequencies `ω=Re k` are dimensionless `kL` with cavity `[0,1]^2`; under dilation `L→aL`, `ω→ω/a` and `γ→γ/a`, so `Q=ω/γ` is invariant. The tight-binding electronic energies are `O(1)` while `ω≈48..275`; if `k_m` enters coherently, resonance detunings are huge unless the Hamiltonian is scaled/rotated. If instead the modes are Lindblad loss channels, use `L_m=√γ_m a_m` (trace-preserving) rather than a non-Hermitian `H_eff` with `Im ω_m`; Part III explicitly asks for Lindblad sanity checks.
- **Randomization null caution:** "same mean `γ̄`" is ambiguous between the top-8 means (`0.0138`/`0.0103`) and the full-pole means (`0.3188`/`0.3025`). The null must state which, use multiple seeds, and ideally draw 8 modes from the full pole pool (or match both mean and distribution) because selection of the 8 smallest `γ` creates order-statistic bias. Coupling normalization should also be checked (if `g_LM` is fixed for all modes, matching only the mean `γ` does not match total decay rate `Σγ_m` or `Σγ_m²`). A 5% shift threshold needs a definition relative to which baseline and an uncertainty estimate over random seeds.

## 4. Requested-item checklist

- `Z_T(2)`, `D=5`, `δ_AC`/Lean `19/20`: **FALSE printed values confirmed false; corrections in §1**.
- Lean inventory `20+11=31`: **verified at snapshot**; post-snapshot concurrent files listed in header.
- `W_no-run` "zero parabolic cusps"/convex-cocompact: **subshift limit set only**; full hull `[3−2√2,1/√2]`, section `[6/11,5/7]`; group `Γ_θ` has cusps.
- Round32 Weyl/BGS/χ10/χ12/GKP/scattering values: **all confirmed**; SK interpretation error in Track 4 corrected in §2.
- Track 1 citation: **Burchards, arXiv:2502.09514**; conditional numerical assumptions, distance not fidelity; 8D `C_k^{(3)}` normalization verified.
- Track 3 affine: **`M_B` det −1**; use `GL2` or omit `B`; null coboundary fixed-point check in §3.
- Track 4 Niemeier: **root counts 720,1104,528,0 all distinct**; no pairwise isospectral pair among the four; `D12^2` means Niemeier glued lattice, not `D12⊕D12`.
- Track 5: **complex poles exist**, top-8 table in §3; mean-`γ` null ambiguity and frequency-unit cautions flagged.
- Level 15 normalized difference: **correct** as `(Θ(Q15_0)−Θ(Q15_1))/4=(1,−1,−1,−1)`; raw difference is `4×` this.
- `/home/raver1975/lean` read-only: **clean**; no writes outside `/home/raver1975/newmath`.

## 5. Track feasibility summary

| Track | Feasibility verdict | Required fix / main risk |
|---|---|---|
| 1 MacWilliams LP | **Feasible numerically** as a radial 8D LP, but the "rigorous finite-energy bound for any code" claim is **not yet well-posed** from the stated kernel alone | define code energy vs noise damping, 8D `C_k^{(3)}` normalization, Fourier `2π` convention, infinite-tail bound, and match Round31–32 fidelity/loss conventions |
| 2 Lean QuaternionX015/NormBounds/Gram | **Feasible** for finite counts/algebra; all-`n` theta/modularity not feasible as finite Lean | count facts are `n≤4`; state divisor 4 for Q15 (6 for Q14); no analytic modularity from finite enumeration |
| 3 Affine SL2/Z² | **Feasible** for `{A,C}` and `SL2(F_p)`; **bug** if `M_B` is included in `SL2` | use `GL2(Z)⋉Z²` or omit `B`; specify affine composition `t_g+M_g t_h`; verify null coboundary `Δ=0`; `t_A,t_C` example checked |
| 4 Genus-2 Niemeier/Narain | **Feasible** for theta differences and Maass/SK checks; as-written pairwise test **vacuous** | root counts `720,1104,528,0` distinct; use explicit cuspidal combinations (e.g. `15Θ_D24+−23Θ_E8³+8Θ_Λ24`); correct SK input to `f22` (not `Δ`) |
| 5 Cavity-QED Berggren modes | **Feasible** as a numerical tight-binding + loss model; physical resonance interpretation needs care | complex `k_m` convention correct; top-8 across only 5 bands and huge `ω` vs tight-binding bandwidth; randomize from full invariant distribution and match `Σγ`/`Σγ²` as well as mean |

## 6. Reproduction and artifacts

```bash
cd /home/raver1975/newmath
python3 experiments/round33_baseline_audit.py > experiments/output_round33_baseline_audit.txt
git -C /home/raver1975/lean status --short   # expected empty
```

The script checks: Lean inventory and baseline module names/imports (read-only); `Z_T(2)`, Perron constant, `D=5` formula and pole; IFS images, full vs block-boundary `W_no-run` limit sets, all Round-32 phase JSON values and BGS gaps, Selberg lengths; E8 Gegenbauer/`P8`/theta coefficients, S24/S28 fields, quaternion Q11/Q14/Q15 counts and eta-product leading terms, Hermite invariants, Round-32 GKP/Siegel output values; high-`k` unitarity/pole stability/γ ranges/width arithmetic; `M_B` determinant and affine fixed-point tests; Niemeier theta coefficients and cuspidal combinations; top-8 Track-5 poles; and 8D radial Gegenbauer/Gaussian normalization checks.
