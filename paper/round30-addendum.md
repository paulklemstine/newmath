# Round-30 addendum: Track 3 (Weyl law / large-p BGS), interim results, and audit

**Date:** 2026-12-31. Complete reports in `round30/`; mandatory `round30_audit.py` passed
**36/36** (`experiments/output_round30_audit.txt`). All under `~/newmath`; `~/lean`
untouched.

## 1. Completed Round-30A deliverables (see `round30/SUMMARY.md`)

- Baseline audit: 217/220 checks passed; three known directive text errors (\(Z_T(2)\),
  \(D=5\) “entire”, \(\delta_{AC}\approx0.703\)/two-sided bracket).
- Track 1 Lean: `DihedralForestD71.lean`, `GenericPoleCancellation.lean`, expanded
  `NewmathLinks.lean`; both Lean projects built, standard axioms only.
- Track 2 Leech-24 vector DB/router: codec parity PASS; global-scale Leech 1.02 bpw fails
  the +15% Recall@10 target (`0.1040` vs binary sign `0.2358`); per-24D-scale Leech
  `0.3638` (+54.28% relative); model router dominates at \(\tau=2\) (+0.9601 dB) but not
  generally.
- Track 4 \(S_{28}\)/\(X_0(11)\)/GKP: \(S_{28}\) two-shell determinant
  `3032440064803570723061760000` and eigenforms over \(\mathbb Q(\sqrt{18209})\);
  \(Q_0,Q_1\) over \(B=(-1,-11)\) satisfy \(\Theta_{Q_0}-\Theta_{Q_1}=4\eta^2\eta_{11}^2\)
  to \(n\le200\); GKP ordering depends on normalization and at \(\sigma=0.35\) \(D_4/E_8\)
  become worse than square while \(A_2\)/Leech stay better.
- Track 5: H5A cavity-to-Ruelle gap correlation falsified; H5B chirp recovery PASS
  (<0.21% error vs 1.5%); OpenSCAD refined but not rendered.

## 2. Round-30 Track 3 (deferred, completed as Round 31 Track 1)

From `round30/track3-weyl-bgs.md` and `experiments/round30_weyl_resonances.json`:

- 23,659-point \(N=16\) discovery grid → 220 local minima → 217 unique roots; 149 inside
  the protocol strip \(\mathrm{Re}\in[0.25,\delta_{AC}]\), \(0\le\mathrm{Im}\le100\).
  **51 accepted**, **90 fail** \(|s_{48}-s_{64}|<10^{-6}\) (all at \(\mathrm{Im}>50\)),
  8 fail residual criterion. Accepted max \(\mathrm{Im}=49.885093\); max accepted
  \(|s_{48}-s_{64}|=7.094\times10^{-7}\). Unstabilized roots excluded from every fit.
- Weyl fits are range-dependent/undecided:
  - \(T\in[10,100]\): \(\beta=0.996028\pm0.039009\), \(R^2=0.87988\), 95% CI
    \([0.918518,1.073538]\);
  - \(T\in[20,100]\): \(\beta=0.728307\pm0.040036\), \(R^2=0.80728\), CI
    \([0.648618,0.807996]\);
  - complete stabilized range \(T\in[10,49]\): \(\beta=1.502629\pm0.021650\),
    \(R^2=0.99217\), CI \([1.458801,1.546458]\).
  The \([10,100]\) \(\beta\approx1\) fit is contaminated by the post-\(T\approx50\)
  rejection plateau; the complete stable range rejects both \(0.829\) and \(1\). Fractal Weyl
  law is **not established** at \(N\le64\).
- H3B large-\(p\) gaps (after correcting Round-29 `K_EM=8` instability for \(p\ge17\),
  using `K_EM=4`):
  \[
  \Delta_{17}=0.236423899,\qquad \Delta_{19}=0.232305172,\qquad
  \Delta_{23}=0.240242683,
  \]
  all with \(|s_{48}-s_{64}|=0\); floor over \(p\le23\) remains \(0.202106887\) at \(p=5\).
  Per-prime runtimes: 67.1 s, 81.1 s, 150.2 s. Finite-\(p\) evidence only; uniform proof
  open. BGS is not the right citation because \(\Gamma_\theta\) is index 3, not thin.
- Round-31 Track 1 reuses this computation without duplication.

## 3. Mandatory audit

`experiments/round30_audit.py` → `output_round30_audit.txt`: **36/36 PASS**, covering codec
parity, Weyl stability/exclusion, BGS gaps, \(S_{28}\)/f11 Hecke and eta coefficients,
H5B errors, dual Lean builds/axioms, and clean `~/lean`.
