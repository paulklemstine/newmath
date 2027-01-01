# Round-31 addendum: Weyl/BGS completion, finite-abelian and \(X_0(11)\) Lean, finite-energy GKP, 3-aperture cavity

**Date:** 2026-12-31. All files under `~/newmath`; `~/lean` untouched. Complete reports in
`round31/`; mandatory audit `experiments/round31_audit.py` passed **58/58** checks
(`experiments/output_round31_audit.txt`).

## 1. Baseline and directive corrections

`round31/baseline-audit.md`: 130/130 checks pass against actual repo facts. Corrections to
the directive baseline include \(Z_{\mathcal T}(2)=0.056840309066158\ldots\),
\(D=5\) not entire, \(\delta_{AC}=0.8289509286538317\) (not `0.703`; Lean gives only
upper bound \(\le 19/20\)), swapped \(D=71\) \(Q_3/Q_4\) ordering (ascending listed weights
give 9 Hecke violations \(p\le19\)), `GenericPoleCancellation` already arbitrary finite
group, E8 zonal root value `103680` vs theta shell coefficient `24,883,200`, and GKP
Hermite values are standard but not “symplectic”.

## 2. Track 1 — Fractal Weyl law and large-p BGS gaps

From `round31/weyl-bgs.md` and `round31_weyl_resonances.json`:
- 149 strip candidates; **51 accepted**, **90 fail** \(|s_{48}-s_{64}|<10^{-6}\) (all
  \(\mathrm{Im}>50\)), 8 fail residual. Max accepted \(|s_{48}-s_{64}|=7.094\times10^{-7}\).
- Weyl fits: \([10,100]\) \(\beta=0.996028\pm0.039009\), \(R^2=0.87988\), CI
  \([0.918518,1.073538]\); \([20,100]\) \(\beta=0.728307\pm0.040036\), \(R^2=0.80728\),
  CI \([0.648618,0.807996]\); complete stable \([10,49]\)
  \(\beta=1.502629\pm0.021650\), \(R^2=0.99217\), CI \([1.458801,1.546458]\).
  Fractal Weyl law is **not established** at \(N\le64\).
- Large \(p\) (`K_EM=4`): \(\Delta_{17}=0.236423899\),
  \(\Delta_{19}=0.232305172\), \(\Delta_{23}=0.240242683\); all
  \(|s_{48}-s_{64}|=0\); floor over \(p\le23\) is \(0.202106887\) at \(p=5\). Runtimes:
  67.1, 81.1, 150.2 s. Uniform proof is open; BGS is not the right citation.

## 3. Track 2 — Lean

- `Prove2meBridge/FiniteAbelianPoleCancellation.lean`: general finite abelian
  character orthogonality for `[CommGroup G] [Fintype G]`, non-identity witness,
  geometric-series proof, `character_pole_cancellation`, `class_sum_residue_zero`,
  cyclic \(C_n\) and \(C_2\times C_2\) instances, `BiquadraticFormModel` with `modelD84`
  and `modelD120`.
- `BerggrenZeta/QuaternionX011.lean`: explicit `Q0,Q1`, sum-of-squares positive
  definiteness, exact representation counts `r_Q0(1..4)=(4,4,8,20)`,
  `r_Q1(1..4)=(0,12,12,12)`, `thetaDiff_values=(4,-8,-4,8)`,
  `normalizedDiff_values=(1,-2,-1,2)`, `normalizedDiff_eq_f11Leading`,
  `common_eisenstein_cancellation`, `classResidue_zero`.
- Builds exit 0: `berggren-zeta` 8045 jobs, `prove2me-bridge` 8729 jobs; axiom checks exit 0
  (134 and 72 declarations respectively, standard axioms only); no
  `sorry`/`admit`/`native_decide`.

## 4. Track 3 — Finite-energy/lossy GKP and level-14/15 quaternion forms

From `round31/track3-gkp-loss.md`:
- Model: finite-energy envelope \(|ψ_\Delta\rangle=e^{-\Delta^2 n}|0_L\rangle\);
  after decoder rescaling the variance is \(\sinh(2\Delta^2)/4\); pure loss contributes
  \(\cosh^2(\Delta^2)\gamma/(2(1-\gamma))\); base \(\sigma_0=0.25\). Direct MC:
  75 points × 200,000 = 15,000,000 trajectories (Wilson 95% CIs); IS refinement 200,000
  per (Δ, lattice).
- **H3A falsified for \(E_8\):** \(E_8/A_2\) max IS ratio `1.6421` at
  \((\Delta=0.20,\gamma=0.01)\); ideal control only `6.5104×`. **Leech:** >10× only at
  ideal (`3055×`), \(\Delta=.20,\gamma=0\) (`51.37×`), \(\gamma=.01\) (`25.10×`),
  \(\gamma=.02\) (`13.35×`); \(\gamma_{10}=0.025019\) (4-batch CI `[0.024506,0.025553]`)
  for \(\Delta=.20\); no \(\gamma\ge0\) at \(\Delta=.30\). Complete erosion thresholds:
  Leech `0.083106` (\(\Delta=.20\)), `0.039291` (\(\Delta=.30\)); E8 `0.040388`
  (\(\Delta=.20\)).
- **H3B confirmed:** \(\Theta(Q14_0)-\Theta(Q14_1)=6f_{14}\) and
  \(\Theta(Q15_0)-\Theta(Q15_1)=4f_{15}\) for all \(1\le n\le30\), with exact constants
  6 and 4; shared Eisenstein parts cancel; Hecke multiplicativity 0 violations over 59
  coprime pairs \(mn\le30\), prime-square 0 violations, PARI 0 mismatches through \(n=30\).

## 5. Track 4 — Three-aperture 2D cavity

From `round31/track4-3aperture.md`: **H4A falsified as stated.** Three apertures total
\(17/60\) give \(G_{\max}=0.07901\) versus matched single-aperture control \(0.09685\);
nearest PR gap \(0.202107\) is 60.91% from the 3-aperture \(G_{\max}\) and 52.08% from
the matched single control. Finite-size/window drift remains dominant (\(k_{\max}=14\to18\)
changes \(G_{\max}\) by ×8.46 for 3-aperture). Scale-sweep correlations with aperture size
are +0.9440 (Pearson) and +1.000 (Spearman) for 3-aperture, but this is not a correlation
with constant PR gaps.
