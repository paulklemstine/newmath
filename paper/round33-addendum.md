# Round-33 addendum: MacWilliams LP, Lean X0(15)/norm bounds/Siegel Gram, affine super-approximation, genus-2 Niemeier, Cavity-QED null

**Date:** 2026-12-31. All files under `~/newmath`; `~/lean` untouched.
Mandatory audit `experiments/round33_audit.py` → **70/70 PASS**
(`experiments/output_round33_audit.txt`). Full synthesis: `round33/SUMMARY.md`.

## 1. Baseline corrections

`round33/baseline-audit.md` (95/95 checks):
- \(Z_{\mathcal T}(2)=0.056840309066158\ldots\), not `0.05684015`.
- \(D=5\) difference is not entire.
- \(\delta_{AC}=0.8289509287\pm2\times10^{-9}\), not `0.703`; Lean proves only
  `≤19/20`, no two-sided bracket.
- `W_no-run` zero-cusp claim is only for the subshift limit set; \(\langle A,C\rangle\)
  remains non-uniform with cusps.
- **Saito–Kurokawa:** \(\chi_{12}\) is the SK lift of weight-22 `f22=E4*E6*Δ`
  (`a2=-288`, `a3=-128844`); correct formula
  \(\lambda_{\chi_{12}}(T(p))=a_p(f_{22})+p^{10}+p^{11}\), giving `2784, 107352`.
  The directive formula with \(\tau(p)\) gives `3048, 236448` and is false;
  SK of \(\Delta\) would have odd weight 7.
- Niemeier root counts \(720,1104,528,0\) for \(E_8^3,D_{24}^+,D_{12}^2,\Lambda_{24}\);
  no pairwise genus-1-isospectral pair.
- `P8` zonal root value `103680`; theta shell coefficient `24,883,200`.
- \(M_B\) has determinant \(-1\), so affine lift should use \(\mathrm{GL}_2(\mathbb Z)\ltimes\mathbb Z^2\)
  or omit \(B\).
- Top-8 longest-lived Round32 poles span only a few of 11 bands; mean \(\gamma\approx0.0138\)
  vs global 0.3188.

## 2. Track 1 — Regularized finite-energy quantum MacWilliams LP

From `round33/track1-macwilliams-gkp.md`, `output_round33_macwilliams_gkp.txt`:
- Kernel \(K_{\Delta,\sigma}(r)=e^{-\Delta^2r^2}e^{-r^2/(2\sigma^2)}\) expanded in
  8D radial Laguerre \(L_k^{(3)}\), Gegenbauer \(C_8^{(3)},C_{12}^{(3)},C_{14}^{(3)}\)
  exact; Laguerre expansion error `2.22e-16`, radial Fourier vs Bessel `1.27e-14`.
- Convex shell LP via `scipy.optimize.linprog` (HiGHS) with continuous dual certificate.
- Across all 20 points \((\Delta,\sigma)\in\{.15,.20,.25,.30\}\times\{.15,.20,.25,.30,.35\}\):
  \[
  F_{\rm LP}(\Delta,\sigma)\ge F_{E_8}(\Delta,\sigma).
  \]
  Minimum gap `1.0889256e-3` at `(0.15,0.15)`; relative gap `0.11%` low noise to `25.4%`
  at `(0.30,0.35)`.
- Falsification checks: max primal-dual gap `2.723e-9` (volume 1),
  `3.793e-10` (volume 8), both < `1e-8`; continuous dual violation `5.55e-17`;
  no \(F_{\rm LP}<F_{E_8}\).
- Scope: certified upper bound for GKP lattice codes/volume-1 decoding regions; relaxation
  of full non-lattice MacWilliams LP (open). The larger-Δ gap is dominated by the
  literal kernel vs Round31 photon-number envelope difference.

## 3. Track 2 Lean

- `QuaternionX015.lean`: level-15 forms, SOS positive definiteness, counts
  `Q15_0=(4,4,0,12)`, `Q15_1=(0,8,4,16)`, `thetaDiff=(4,-4,-4,-4)=4f15`,
  `normalizedDiff=(1,-1,-1,-1)`, formal \(C_2\) Eisenstein/residue cancellation.
- `QuaternionNormBounds.lean`: integer Cauchy–Schwarz, reduction-step inequalities,
  integral Gram matrices for \(4Q15_0,8Q15_1\), division-free coordinate bounds including
  \(Q\le4\) boxes.
- `SiegelGramInvariance.lean`: 2×2 Gram PSD via Cauchy–Schwarz,
  \(\det(U^TTU)=\det T\) for \(\det U=\pm1\), even-lattice diagonal parity.
- Builds: `berggren-zeta` 8049 jobs, `prove2me-bridge` 8731 jobs; axiom checks exit 0
  (246 and 117 declarations), standard axioms only; no forbidden tokens.

## 4. Track 3 — affine super-approximation and Faure bands

From `round33/track3-affine-faure.md`, `experiments/round33_affine_faure.json`:
- Gauge-covariant affine lift with \(t_A=(1,0),t_C=(0,1)\), no common fixed point mod
  \(p=5,7,11,13\).
- Affine gaps:
  \[
  \Delta_5^{\rm aff}=0.105806179622,\quad
  \Delta_7^{\rm aff}=0.131128591636,\quad
  \Delta_{11}^{\rm aff}=0.171061377515,\quad
  \Delta_{13}^{\rm aff}=0.172104979129.
  \]
  All positive; min `0.105806` at \(p=5\); finite box
  \(\mathrm{Re}\in[0,0.40],\mathrm{Im}\in[0,10]\); no theorem for all \(p\).
- \(N=24,32,40\): all 16 winners accepted, max \(|s_{32}-s_{40}|=7.775e-15\), max
  residual `4.648e-12`.
- Coboundary null control PASS: \(t_g=(M_g-I)v_0\), \(v_0=(1,2)\); 12/12 cases
  \(\Delta_{\rm null}=0\), residuals ≤ `7.333e-15`.
- Literal fixed-\(\xi\) scalar twist fails null control (\(\Delta_{\rm lit}=0.0044\)–0.0213);
  gauge-covariant block operator required.
- **H3B falsified:** \(\mathcal W_{AC}\) has cleaner vertical band gap:
  max empty Re strip `0.344636356921` vs `0.024150428455`; top gaps `0.344636357050`
  vs `0.022640151355`; normalized `0.415750010` vs `0.060668340`.

## 5. Track 4 — genus-2 Niemeier / Narain

From `round33/track4-genus2-narain.md`:
- Exact genus-2 coefficients for all 29 PSD \(T\) with \(0\le a,c\le2\) across
  \(E_8^3,D_{24}^+,D_{12}^2,\Lambda_{24},D_{16}^++E_8\).
- Root counts/genus-1 constants: \(E_8^3(720,0)\), \(D_{24}^+(1104,384)\),
  \(D_{12}^2(528,-192)\), \(\Lambda_{24}(0,-720)\), \(D_{16}^++E_8(720,0)\).
  No pairwise genus-1-isospectral pair among the four named lattices; extended pair
  \(E_8^3,D_{16}^++E_8\) is isospectral with genus-2 difference 0.
- Nonzero \(\chi_{12}\) combinations verified:
  \[
  15\Theta_{D_{24}^+}-23\Theta_{E_8^3}+8\Theta_{\Lambda_{24}}=529920\,\chi_{12},
  \]
  \[
  11\Theta_{E_8^3}-15\Theta_{D_{12}^2}+4\Theta_{\Lambda_{24}}=126720\,\chi_{12}.
  \]
- SK audit: \(\lambda_{\chi_{12}}(T(2))=2784,\ \lambda_{\chi_{12}}(T(3))=107352\);
  correct formula \(a_p(E_4E_6\Delta)+p^{11}+p^{10}\), not \(\tau(p)+\cdots\).
- H4B: Leech minimum \(\det(2T)=12\) at \(T=(2,\pm2,2)\) with \(r=904{,}176{,}000\);
  rootful tested min3 at \(T=(1,\pm1,1)\); bound \(\det(2T)\ge3(\mu(L)/2)^2\);
  not `det=16` at \(T=2I\).

## 6. Track 5 — Cavity QED multifractal switch: negative

From `round33/track5-cavity-qed.md`, `experiments/round33_cavity_qed_berggren.json`:
- Periodic Aubry–André chain (\(L_e=64,128,\lambda=0.5,\alpha=(\sqrt5-1)/2\), 24 phases)
  coupled to top-8 longest-lived modes from `round32_semiclassical_poles.json` band
  `k_center=300` via
  \[
  H_{\rm tot}(g)=\begin{pmatrix}H_{AA}&gB\\ gB^T&\operatorname{diag}(\omega_m-300-i\gamma_m/2)\end{pmatrix}.
  \]
- Top-8 mean \(\gamma\): `0.071025697016` (3ap) vs `0.054456587864` (single, +30.426%);
  mean \(\omega\) diff `-0.052229996571`.
- Crossover exists: \(\mathrm{IPR}_{128}\) `0.018536830→0.092087`; \(D_{2,\rm scale}\)
  `1.186420775→0.451463` (3ap), `→0.433927` (single).
- 3ap vs single max |shift|: `IPR64 3.377%`, `IPR128 5.317%` (only ≥5%, at \(g=0.50\)),
  `D2_scale 4.169%`, `D2box64 1.553%`, `D2box128 1.067%`. No clean systematic shift:
  all \(D_{2,\rm scale}\) shifts positive, IPR128 non-positive.
- Uniform-decay null max |shift| ≤ `0.527%`/`0.492%`/`1.247%`; permutation null ≤
  `0.518%`/`0.998%`. \(g_{\rm half}\): 3ap `0.451617`, single `0.433259` (+4.237%),
  uniform null `0.452902` (−0.284%), permutation null `0.451704` (−0.019%).
- Audit checks: Hermiticity residuals `0.000e+00`, anti-Hermitian part exact,
  Lindblad trace max `1.110e-16`, random-state `2.781e-17`, γ=0 Hermiticity residual 0,
  explicit M=8 identity residuals `6.939e-18`/`1.505e-36`; mean γ preserved to 0.
- Verdict: literal all-observables <5% vs both controls fails only at `IPR128(g=0.50)`,
  but no clean shift; H5A reported NEGATIVE/FALSIFIED.

## 7. Mandatory audit

`experiments/round33_audit.py` → `output_round33_audit.txt`: **70/70 PASS**, covering
LP gap/order, affine null control and N-stability, SK Hecke values, genre-2 extraction,
Cavity-QED Hermiticity/Lindblad/null controls, dual Lean builds (8049/8731 jobs, standard
axioms), module counts 22/12, and clean `~/lean`.
