# Round 31 — summary: Weyl/BGS completion, Lean finite-abelian/X0(11), finite-energy GKP, 3-aperture cavity

**Date:** 2026-12-31. **Scope:** pure mathematics, Lean 4 verification, bosonic QEC, 2D
open-cavity wave physics only (no LLM/vector-compression or acoustic-fabrication work).
All files under `~/newmath/`; `~/lean` untouched (clean `git status`). Directive:
`round31/directive.md`. Mandatory audit: `experiments/round31_audit.py` →
`output_round31_audit.txt`: **58/58 checks pass**.

## 0. Headline box

1. **Baseline audit (`baseline-audit.md`): 130 passed, 0 failed.**
   - Confirms errors in the directive baseline:
     \(Z_{\mathcal T}(2)=0.056840309066158\ldots\) not `0.05684015`;
     \(D=5\) difference not entire (local/\(\zeta(2s)\) factors, pole at \(s=2\pi i/\log2\));
     \(\delta_{AC}=0.8289509286538317\) not `0.703`, and `ParabolicSubmonoid.lean` gives
     only the upper bound \(\le19/20\), no lower bound/two-sided bracket.
   - \(D=71\): forms and cancellation structurally correct, but directive’s \(Q_3/Q_4\)
     listing is swapped relative to class-group powers; ascending weights in listed order
     match the trace but give 9 Hecke violations for \(p\le19\). One LMFDB orbit `71.1.b.a`
     (dim 3 over `3.3.49.1`), \(\mathrm{Cl}(-71)=C_7\), \(\mathrm{Gal}(H/\mathbb Q)=D_7\).
   - `GenericPoleCancellation.lean` already states character orthogonality for arbitrary
     finite `[Group G] [Fintype G]`, not only cyclic groups.
   - \(E_8\): `103680` is the zonal root value; theta shell coefficient is `24,883,200`.
     \(S_{28}\) determinant/discriminant and \(\Theta_{Q_0}-\Theta_{Q_1}=4f_{11}\) confirmed.
   - GKP Hermite invariants `1, 2/√3, √2, 2, 4` are correct as standard Hermite invariants,
     but “symplectic” is not defined in Round 30 and their ordering does not determine GKP
     error ordering.
2. **Track 1 — Fractal Weyl law and large-\(p\) BGS gaps
   (`weyl-bgs.md`, `experiments/round31_weyl_resonances.json`): H1A not established; H1B
   evidence for positive floor.**
   - 149 inside-strip candidates; **51 accepted**, **90 fail** \(|s_{48}-s_{64}|<10^{-6}\)
     (all at \(\mathrm{Im}>50\)), 8 fail residual criterion. Max accepted
     \(|s_{48}-s_{64}|=7.094\times10^{-7}\); no unstabilized root was included.
   - Weyl fits are range-dependent: \(\beta=0.996028\pm0.039009\), \(R^2=0.87988\)
     for \(T\in[10,100]\); \(\beta=0.728307\pm0.040036\), \(R^2=0.80728\) for \([20,100]\);
     \(\beta=1.502629\pm0.021650\), \(R^2=0.99217\) on the complete stabilized range
     \([10,49]\). The first fit is contaminated by the post-\(T\approx50\) rejection
     plateau; the complete stable range rejects both \(0.829\) and \(1\).
   - Large \(p\): after fixing Round-29 `K_EM=8` instability for \(p\ge17\) (`K_EM=4`),
     \[
     \Delta_{17}=0.236423899,\quad \Delta_{19}=0.232305172,\quad
     \Delta_{23}=0.240242683,
     \]
     all \(|s_{48}-s_{64}|=0\); floor over \(p=5..23\) remains \(0.202106887\) at \(p=5\).
     Runtimes: 67.1 s, 81.1 s, 150.2 s. Uniform positivity not proved; BGS is the wrong
     citation (\(\Gamma_\theta\) is index 3, not thin).
3. **Track 2 Lean (`lean-track2.md`): complete.**
   - `Prove2meBridge/FiniteAbelianPoleCancellation.lean`: general finite abelian
     character orthogonality for `[CommGroup G] [Fintype G]`, non-identity witness,
     geometric-series proof, `character_pole_cancellation`, `class_sum_residue_zero`,
     cyclic \(C_n\) and \(C_2\times C_2\) instances, `BiquadraticFormModel` with
     `modelD84` and `modelD120`.
   - `BerggrenZeta/QuaternionX011.lean`: explicit quaternary forms `Q0,Q1`, exact
     sum-of-squares positive definiteness, exact counts
     `r_Q0(1..4)=(4,4,8,20)`, `r_Q1(1..4)=(0,12,12,12)`,
     `thetaDiff_values=(4,-8,-4,8)`, `normalizedDiff_values=(1,-2,-1,2)`,
     `normalizedDiff_eq_f11Leading`, `common_eisenstein_cancellation`,
     `classResidue_zero`.
   - `Prove2meBridge/NewmathLinks.lean` updated. Both builds exit 0:
     `berggren-zeta` 8045 jobs, `prove2me-bridge` 8729 jobs; axiom checks exit 0
     (72 bridge and 134 berggren declarations, standard axioms only); no
     `sorry`/`admit`/`native_decide`.
4. **Track 3 finite-energy/lossy GKP and \(X_0(14),X_0(15)\)
   (`track3-gkp-loss.md`): H3A falsified for \(E_8\), Leech conditional; H3B confirmed.**
   - Exact model: finite-energy envelope \(|ψ_Δ\rangle=e^{-Δ^2 n}|0_L\rangle\) gives
     per-quadrature variance \(\sigma_{\rm env}^2=\sinh(2\Delta^2)/4\) after decoder rescaling;
     pure loss adds \(\cosh^2(\Delta^2)\gamma/(2(1-\gamma))\); base
     \(\sigma_0=0.25\) (Round-30 convention), total variance displayed in report.
   - Direct MC: 75 points × 200,000 trajectories = 15,000,000 trajectories, Wilson 95% CIs;
     importance-sampling refinement 200,000 per (Δ, lattice) with CI, ESS, SE.
   - \(E_8\) never reaches 10× over \(A_2\): maximum IS ratio `1.6421` at
     \((\Delta=0.20,\gamma=0.01)\); ideal control only `6.5104×`.
   - Leech exceeds 10× only at ideal control (`3055×`), \(\Delta=0.20,\gamma=0\)
     (`51.37×`), \(\gamma=0.01\) (`25.10×`), \(\gamma=0.02\) (`13.35×`). For
     \(\Delta=0.20\), the 10× loss threshold is
     \(\gamma_{10}=0.025019\) (4-batch 95% CI `[0.024506,0.025553]`); no \(\gamma\ge0\)
     gives 10× at \(\Delta=0.30\). Complete erosion thresholds: Leech `0.083106`
     (\(\Delta=0.20\)), `0.039291` (\(\Delta=0.30\)); \(E_8\) advantage lost at
     `0.040388` (\(\Delta=0.20\)).
   - H3B confirmed: explicit quaternary forms from Eichler orders satisfy
     \[
     \Theta(Q14_0)-\Theta(Q14_1)=6f_{14},\qquad
     \Theta(Q15_0)-\Theta(Q15_1)=4f_{15}
     \]
     for all \(1\le n\le30\), with exact constants 6 and 4; shared Eisenstein parts cancel
     (`Θ0=E+3f14`, `Θ1=E−3f14`; `Θ0=E+2f15`, `Θ1=E−2f15`); Hecke multiplicativity 0
     violations over all 59 coprime pairs \(mn\le30\), prime-square checks 0 violations,
     PARI `mfcoefs` 0 mismatches through \(n=30\).
5. **Track 4 three-aperture 2D cavity (`track4-3aperture.md`): H4A falsified as stated.**
   - Three apertures widths \(1/20+1/6+1/15=17/60\): at \(N=48\),
     \(G_{\max}=0.07901\), \(G_{\max04}=0.07901\), \(G_{\rm lead}=3.422\times10^{-4}\);
     19/19 resonances matched N36/N48 (max relative `2.194e-3`).
   - Nearest Pollicott–Ruelle gap is \(\Delta_5=0.202106887\), relative deviation
     **60.91%** (no match). Matched-total-width single-aperture control (`17/60`) gives
     \(G_{\max}=0.09685\), nearest PR deviation **52.08%**: the 3-aperture cavity is
     worse in PR proximity than the matched single port.
   - Decay-gap shift 3-aperture minus matched single: \(G_{\max}-0.01784\) (−18.42%),
     \(G_{\rm lead}+3.243\times10^{-4}\); vs single \(w_B=1/6\): \(G_{\max}+0.01054\)
     (+15.40%).
   - Finite-size/window artifacts remain: \(k_{\max}=14\to18\) changes 3-aperture
     \(G_{\max}\) by ×8.46 (`0.07901→0.66811`) and \(G_{\max04}\) by 20.9%; N36→N48
     \(G_{\max}\) diff is 6.253% vs 15.586% for matched single; PML diff 0.00% vs 0.27%.
   - Scale sweep \(\lambda\in\{0.6,0.8,1.0,1.2,1.4\}\): 3-aperture \(G_{\max}\) vs
     \(\lambda\) Pearson \(+0.9440\) (\(p=0.0158\)), Spearman \(+1.000\); matched single
     Pearson \(+0.7802\), Spearman \(+0.700\). This is aperture-size smoothness only;
     PR gaps are constants, so a PR-gap correlation is undefined.
   - Conservation/passivity checks: closed-square max relative error `0.00254`; zero
     resonances with \(\mathrm{Im}\,k>0\); time-domain energy monotone decreasing for both
     geometries; Round-30 \(w_B=1/6\) 19 resonances reproduced to `4.696e-13`.

## 1. Mandatory audit and Lean checks

- `experiments/round31_audit.py` → `output_round31_audit.txt`: **58/58 PASS**.
  Independently checks: Weyl JSON accepted roots stable and all 90 stability failures
  excluded; p=17/19/23 gaps and runtimes; 75 direct + 75 IS GKP rows with CIs, N=200000,
  ESS; threshold and E8/Leech ratios; independent eta-product coefficients and Hecke checks
  for f14/f15; cavity passivity, matched-width parity, energy monotonicity, reproduction;
  forbidden-token checks; dual Lean builds/axioms; clean `~/lean`.
- `lean/berggren-zeta`: `lake build` exit 0 (8045 jobs); `scripts/check_axioms.lean` exit 0.
- `lean/prove2me-bridge`: `lake build` exit 0 (8729 jobs); `scripts/check_axioms.lean` exit 0.
- No `sorry`/`admit`/`native_decide` in new/changed Lean files.

## 2. Next steps (Round 32)

1. Extend the Weyl scan beyond \(N=64\) or use a Möbius-adapted basis to confirm high-\(T\)
   roots and resolve the Weyl exponent.
2. Prove uniform large-\(p\) gap (or find counterexample); replace BGS heuristic with exact
   cocycle/finite-representation analysis.
3. Extend GKP finite-energy/loss analysis with non-Gaussian and squeezing overhead models;
   investigate Leech near-term advantage at small \(\gamma\).
4. Improve 2D cavity resolution near sub-cell apertures; test higher \(k_{\max}\) and
   different aperture placements; perhaps use a scattering-matrix solver with exact boundary flux.
5. Formalize level-14/15 quaternion form coefficients and D71 analytic gap notes in Lean.
