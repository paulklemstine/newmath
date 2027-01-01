# Round 30 — summary (COMPLETE: baseline, Lean Track 1, Tracks 2, 3, 4, 5)

**Date:** 2026-12-31. **Status:** Round 30 complete (Round 30A + Track 3). All files under
`~/newmath/`; `~/lean` untouched (clean `git status`). Saved directive:
`round30/directive.md`. Mandatory audit: `experiments/round30_audit.py` →
`output_round30_audit.txt`: **36/36 checks pass**.

## 0. Headline box (completed items)

1. **Baseline audit (`baseline-audit.md`): 217 passed, 3 failed.** The failures are the
   directive's known text errors:
   - `Z_T(2)` printed as `0.05684015`; exact `6G/π²−1/2 = 0.056840309066158...`
     (`|diff|=1.59e-7`);
   - `D=5` difference is not entire: actual
     `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1` with value
     `0.6850171051`, pole at `s=2πi/log2`; `TwinForestD5.lean` is finite `ZMod 2` only;
   - `δ_AC` is `0.8289509286538317`, not `≈0.703`; Lean proves only
     `Summable height^{-(19/20)}` (upper bound `≤19/20`), no lower bound/two-sided bracket.
   Other audit notes: directive `D=71` Q3/Q4 listing is swapped relative to class-group
   order (ascending weights in listed order match LMFDB trace but fail Hecke
   multiplicativity: 9 violations for p≤19); `Gal(H/Q)=D7` is not the class group
   (`Cl=C7`). `S28` dimension 2 and `T2` matrix verified. H4B quaternion order
   `O=Z+Zi+Z(1+j)/2+Z(i+k)/2` for `B=(-1,-11)` works (`θ_O−θ_I=4 f11`). All Round-29
   applied numbers confirmed.
2. **Track 1 Lean (`lean-track1.md`): PASS.**
   - `BerggrenZeta/DihedralForestD71.lean`: all seven reduced forms of disc `-71`,
     reflection/representative/primitive/formal-`Z` equalities `Q2±,Q3±,Q4±`, exact
     heptagonal cosine cancellation via `ζ_7=exp(2πi/7)`, finite `C7` character algebra.
     Analytic gap documented (no Epstein convergence/residue/newform identification).
   - `Prove2meBridge/GenericPoleCancellation.lean`: general finite-group character
     orthogonality (`character_sum_zero`, `character_orthogonality`), concrete
     `AddChar`/`ZMod` characters, cyclic character/cosine sums, odd-order cosine
     combination `odd_cosine_combination`, and `CyclicFormModel` over
     `RamanujanPetersson.Hurwitz.BQF` with models for `D=5,23,31,47,71` and character/cosine
     pole-cancellation corollaries.
   - `Prove2meBridge/NewmathLinks.lean`: explicit Bourbaki-root `E8Lattice`,
     `E8_shortest_vec_dominance`, `E8_root_exists`,
     `normShellCount_eq_zero_of_lt_shortest`, `E8_epsteinZeta`; Gaussian Möbius primitive
     count `gaussianPrimitiveCount_eq_mobiusSum`.
   - Build: `berggren-zeta` exit 0 (8044 jobs), `prove2me-bridge` exit 0 (8728 jobs).
     Axiom checks exit 0: 108 and 40 declarations respectively, only standard axioms
     `[propext, Classical.choice, Quot.sound]` (or `[propext, Quot.sound]` for pure
     integer reflection lemmas). No `sorry`/`admit`/`native_decide` in new/changed files.
3. **Track 2 uint24 Leech-24 vector-DB and Model A/B router
   (`track2-leech24-rag.md`): H2A global-scale FAIL, H2B threshold-dependent.**
   - Codec parity PASS: Round-29 codec gives exactly 85,900 bytes tables (SHA-256
     `e7d3820defd865c667a3d1dd82c341e22980e5a3ca0984e74b9f872f7258558b`);
     1000/1000 random shell-3 roundtrips; exhaustive all 16,773,120 indices 0 mismatches.
   - H2A (50,000 unit 768D embeddings, 1000 queries): binary sign R@10 `0.2358`;
     Leech 1.02 bpw global scale R@10 `0.1040` (−55.89% relative; FAILS +15%);
     Leech 1.67 bpw per-24D scale R@10 `0.3638` (+54.28% relative, +0.1280 absolute);
     global scale loses 71.41% vs per-24D; >3% loss already at 2 blocks/scale
     (1.3333 bpw, 16.79%).
   - H2B (12-layer suite, 256 blocks/setting): router `τ=2` gives 1.8333 bpw and
     `12.7245 dB` SQNR vs chord `11.7643 dB` (+0.9601 dB strict dominance); pure Leech
     `11.0368 dB @1.6667 bpw`, pure E8 `12.6387 dB @2.0 bpw`. Router fails at most other
     thresholds (e.g. −0.4231 dB at τ≈11–15) and at Model A α=1.0 where E8 beats Leech
     by +3.5408 dB despite identical `κ_diag=1`.
4. **Track 4 `S28`, `X0(11)`, GKP (`track4-s28-gkp.md`): H4A/H4B CONFIRMED; H4C
   normalization-dependent.**
   - H4A: determinant
     `det[[c1(1),c1(2)],[c2(1),c2(2)]] = 3032440064803570723061760000 != 0`;
     eigenforms over `Q(√18209)` with `a2=-4140±108√18209`,
     `a3=-643140±20736√18209`; 0 Hecke violations; PARI matches through n=60.
   - H4B: maximal order of `B=(-1,-11)` (class number 2), explicit forms
     `Q0=x1²+x2²+3x3²+3x4²+x1x3+x2x4`,
     `Q1=2x1²+4x2²+3x3²+2x4²+4x1x2+2x1x3+x1x4+5x2x3+3x2x4+2x3x4`,
     with `Θ_{Q0}−Θ_{Q1}=4 η(τ)²η(11τ)²` exactly for all n≤200; 0 Hecke violations
     (601 pairs).
   - H4C: 200k samples per cell; decoders validated (Leech shell counts, facet checks).
     Unit-covolume (U) at σ=0.25: only A2 suppresses (+0.49 dB); D4 −1.68, E8 −3.42,
     Leech −5.66 dB. Standard GKP logical lattice `√π L_unit` (G) at σ=0.25:
     A2 +3.04 dB, D4 +4.37 dB, E8 +12.89 dB, Leech +38.51 dB (3.85 orders;
     `P_L(Leech)=1.1071e-7±8.18e-9` vs square `7.8535e-4`). At σ=0.35 ordering crosses:
     D4 −0.38 dB, E8 −0.56 dB vs square; A2 +1.16 dB, Leech +2.31 dB remain better.
5. **Track 5 cavity/acoustic (`track5-cavity-benchtop.md`): H5A FALSIFIED; H5B PASS.**
   - H5A: at `w_B=1/6`, converged 2D cavity `G_max=0.06847`, `G_lead=1.845e-5`; nearest
     PR gap `Δ5=0.202107` (66.12% away), `Δ_AB=0.280934` (75.63% away),
     `Δ_ess=0.355511` (80.74% away). `G_max` vs `w_B` gives Pearson `r=+0.959671`,
     Spearman `ρ=+0.964286`, but increasing `k_max` 14→18 changes `G_max` by ×9.73,
     exposing truncation/PML dependence. Round-29 19 resonances reproduced to
     `8.20e-7`.
   - H5B PASS: 200–6000 Hz 4 s log chirp, +20.0000 dB white noise, H1 deconvolution
     recovers stop-band centers `2644.19 Hz` and `4325.26 Hz`; errors `0.2088%` and
     `0.0974%` vs lossy TMM (`0.1300%`,`0.0326%` vs lossless), all <1.5%.
   - OpenSCAD refined: wall 2.4 mm, 18.4 mm outer radius, two 6-hole flange couplers,
     20-vertex non-self-intersecting profile (Round29 had 12); no `openscad` binary so no
     STL render.
6. **Track 3 (COMPLETE, 2026-12-31):** `experiments/pythagorean_zeta_round30_weyl_bgs.py`
   → `experiments/output_round30_weyl_bgs.txt` (exit 0, runtime `3604.2 s`) and
   `experiments/round30_weyl_resonances.json`; report
   `round30/track3-weyl-bgs.md`.
   - **H3A (T≤100, N=32/48/64):** 23,659-point N=16 discovery grid → 220 local minima
     → 217 unique roots; 149 inside-strip candidates `Re∈[0.25,δ_AC]`, `0≤Im≤100`.
     Exactly **51 accepted**; **90 fail `|s48−s64|<1e-6`** (all `Im>50`: 44 in
     `[50,75]`, 46 in `[75,100]`), 8 fail residual `≤1e-6`, 0 missing. Unstabilized
     roots were never included in Weyl fits. Accepted max `Im=49.885093`, max
     `|s48−s64|=7.094e-07`; Round-29 H2A 25/25 roots reproduced to `2.109e-09`.
   - **H3A Weyl fit:** range-dependent/undecided. `T∈[10,100]`: `β=0.996028±0.039009`
     (`R²=0.87988`, 95% CI `[0.918518,1.073538]`); `T∈[20,100]`:
     `β=0.728307±0.040036` (`R²=0.80728`, CI `[0.648618,0.807996]`); complete
     stabilized range `T∈[10,49]`: `β=1.502629±0.021650` (`R²=0.99217`, CI
     `[1.458801,1.546458]`). The [10,100] β≈1 is an artifact of the post-T≈50
     rejection plateau; the complete stable range rejects both 0.829 and 1. H3A
     fractal-Weyl/parabolic test is **not established** at N≤64.
   - **H3B (p=17,19,23):** Round-29 `K_EM=8` is numerically unstable for p≥17
     (Hsum diagnostic at p=23,k=8,N=12: K=2/4/6 give ~5.7–6.2e-6,
     K=8 gives `1.435e-04`); H3B uses `K_EM=4`. Worst principal-type roots at
     N=32/48/64: p=17 k=3 `σ1=0.592527030+0.037101999i`, `Δ17=0.236423899`;
     p=19 k=7 `σ1=0.596645757+0.026014128i`, `Δ19=0.232305172`;
     p=23 k=7 `σ1=0.588708245+0.035485750i`, `Δ23=0.240242683`. All have
     `|s48−s64|=0` (residuals `3.3e-11`, `5.6e-09`, `2.5e-11`). Floor over p=5..23
     remains `0.202106887` (p=5); no drift to 0 observed (finite-p evidence only).
   - Per-prime H3B wall time: p=17 `67.1 s`, p=19 `81.1 s`, p=23 `150.2 s`.
   - **Round 31 Track 1 reuses this exact computation** (no duplicate run):
     `experiments/pythagorean_zeta_round31_weyl_bgs.py`,
     `experiments/output_round31_weyl_bgs.txt`,
     `experiments/round31_weyl_resonances.json` (adds 95% CI and per-prime runtime
     fields), and `round31/weyl-bgs.md`.

## 1. Mandatory Round-30 audit and final status

- `experiments/round30_audit.py` → `experiments/output_round30_audit.txt`: **36/36 PASS**.
  Independently verifies: reused 85,900-byte uint24 codec parity and an independent
  100-vector roundtrip; stability of all 51 accepted Weyl roots and exclusion of all 90
  stability failures; p=17,19,23 BGS gaps and runtimes; S28 determinant/Hecke checks and
  independent f11 eta-product coefficients; H5B chirp recovery <1.5%; optical TMM energy
  conservation; dual Lean build (8045 berggren / 8729 bridge jobs) and standard axioms;
  clean `~/lean`.
- `round30/SUMMARY.md`, `ERRATA.md` §11, `paper/round30-addendum.md`, and README are
  updated. Round 31 Track 1 reuses the Track-3 computation; see `round31/SUMMARY.md`.
