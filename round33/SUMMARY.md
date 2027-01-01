# Round 33 — summary: MacWilliams LP, Lean \(X_0(15)\)/norm bounds/Siegel Gram, affine super-approximation, genus-2 Niemeier, Cavity-QED null

**Date:** 2026-12-31. **Scope:** pure math, Lean 4, CV quantum information, mathematical wave physics only. All files under `~/newmath/`; `~/lean` untouched (clean `git status`). Directive: `round33/directive.md`. Mandatory audit: `experiments/round33_audit.py` → `output_round33_audit.txt`: **70/70 checks pass**.

## 0. Headline box

1. **Baseline audit (`baseline-audit.md`): 95/95 checks pass.**
   - Confirmed recurring baseline issues: \(Z_{\mathcal T}(2)=0.056840309066158\ldots\); \(D=5\) difference not entire; \(\delta_{AC}=0.8289509287\pm2e-9\) (not `0.703`; Lean only upper bound `≤19/20`); `W_no-run` zero-cusp statement holds only for the subshift limit set (full hull \([3-2\sqrt2,1/\sqrt2]\), block section \([6/11,5/7]\)), while \(\langle A,C\rangle=\Gamma_\theta\) remains non-uniform with cusps.
   - **Saito–Kurokawa error:** \(\chi_{12}\) is the SK lift of the weight-22 newform \(f_{22}=E_4E_6\Delta\) (\(a_2=-288, a_3=-128844\)), so \(\lambda_{\chi_{12}}(T(p))=a_p(f_{22})+p^{10}+p^{11}\) gives `2784, 107352`. The directive’s \(\tau(p)+p^{10}+p^{11}\) gives `3048, 236448` and is false; \(\mathrm{SK}(\Delta)\) would land in odd weight 7, not 12.
   - **Niemeier caution:** \(E_8^3,D_{24}^+,D_{12}^2,\Lambda_{24}\) have root counts `720,1104,528,0` — no pairwise genus-1-isospectral pair; pairwise theta differences are not cusp forms. Explicit cuspidal combinations are required.
   - **Track 1 citation:** arXiv:2502.09514 is Ansgar G. Burchards, *Continuous-Variable Quantum MacWilliams Identities*; ideal infinite-energy \(E_8\)/Leech optimality is conditional on numerically verified assumptions, not finite-energy logical fidelity. 8D normalization \(d=8,\lambda=3,C_k^{(3)}(1)=\binom{k+5}{5}\) verified.
   - **Track 3:** \(M_B\) has determinant \(-1\), so it is not in \(\mathrm{SL}_2(\mathbb Z)\ltimes\mathbb Z^2\); use \(\mathrm{GL}_2\ltimes\mathbb Z^2\) or omit \(B\) (the no-run subshift uses only \(A,C\)).
   - **Track 5 caution:** top-8 longest-lived modes exist as complex \(k=\omega-i\gamma/2\), but span only a few of 11 bands, mean \(\gamma\approx0.0138\) vs global \(0.3188\), \(\omega\approx48\)–275.
   - Level-15 raw difference is \(4f_{15}\), normalized \((1,-1,-1,-1)\) correct. Lean baseline inventory 20+11=31 verified.
2. **Track 1 — MacWilliams LP (`track1-macwilliams-gkp.md`): H1A/H1B pass falsification checks.**
   - Literal kernel \(K_{\Delta,\sigma}(r)=e^{-\Delta^2r^2}e^{-r^2/(2\sigma^2)}\) expanded in the 8D radial Laguerre eigenbasis \(L_k^{(3)}\) (Gegenbauer \(C_8^{(3)},C_{12}^{(3)},C_{14}^{(3)}\) exact; Laguerre expansion error `2.22e-16`; radial Fourier transform vs Bessel `1.27e-14`). Convex shell LP via `scipy.optimize.linprog` (HiGHS) with continuous dual certificate.
   - Across all 20 grid points \((\Delta,\sigma)\in\{0.15,0.20,0.25,0.30\}\times\{0.15,0.20,0.25,0.30,0.35\}\): **\(F_{\rm LP}\ge F_{E_8}\) everywhere**. Minimum gap `1.0889256e-3` at \((0.15,0.15)\); relative gap `0.11%` at low noise, `25.4%` at \((0.30,0.35)\). Larger-\(\Delta\) gap is dominated by the difference between the directive’s literal damping and the Round-31 photon-number envelope, quantified in report.
   - Max primal-dual gap `2.723e-9 < 1e-8` (volume 1), `3.793e-10` (volume 8); discrete dual residual `0.0`; continuous dual violation `5.55e-17`; no \(F_{\rm LP}<F_{E_8}\) violation.
   - Scope caveat: rigorous upper bound for GKP lattice codes / decoding regions that are volume-1 fundamental domains; a relaxation of the full non-lattice bosonic MacWilliams LP, which remains open.
3. **Track 2 Lean (`lean-track2.md`): all three modules built, standard axioms only.**
   - `QuaternionX015.lean`: level-15 forms `Q15_0,Q15_1`; SOS positive definiteness; counts `Q15_0=(4,4,0,12)`, `Q15_1=(0,8,4,16)`; `thetaDiff=(4,-4,-4,-4)=4f15`; `normalizedDiff=(1,-1,-1,-1)`; formal \(C_2\) common-Eisenstein/residue cancellation.
   - `QuaternionNormBounds.lean`: integer Cauchy–Schwarz \((x\cdot y)^2\le(x\cdot x)(y\cdot y)\); symmetric Gram forms and exact reduction-step inequalities; integral Gram matrices for \(4Q15_0, 8Q15_1\); division-free coordinate bounds including \(Q\le4\) boxes.
   - `SiegelGramInvariance.lean`: \(2\times2\) Gram matrix, PSD/determinant via Cauchy–Schwarz; \(\det(U^T T U)=\det T\) for \(\det U=\pm1\); even-lattice diagonal parity theorems.
   - Builds: `berggren-zeta` 8049 jobs; `prove2me-bridge` 8731 jobs; axiom checks exit 0 (246 and 117 declarations), standard axioms only; no forbidden tokens.
4. **Track 3 — affine super-approximation & Faure bands (`track3-affine-faure.md`, `round33_affine_faure.json`): H3A positive finite-\(p\) evidence; H3B falsified.**
   - Affine lift with \(t_A=(1,0), t_C=(0,1)\); no common fixed point mod \(p\) for \(p=5,7,11,13\); gauge-covariant block operator.
   - Affine gaps:
     - \(p=5\): \(\sigma_1^{\rm aff}=0.292266825041+9.657515828925i\), \(\Delta_5^{\rm aff}=0.105806179622\)
     - \(p=7\): \(0.266944413027+8.262808842995i\), \(\Delta_7^{\rm aff}=0.131128591636\)
     - \(p=11\): \(0.227011627148+0.483890500504i\), \(\Delta_{11}^{\rm aff}=0.171061377515\)
     - \(p=13\): \(0.225968025534+9.824461678133i\), \(\Delta_{13}^{\rm aff}=0.172104979129\)
     All positive, min `0.105806` at \(p=5\), no decay with \(p\) in this finite sample; scanned box \(\mathrm{Re}\in[0,0.40],\mathrm{Im}\in[0,10]\) only; no theorem \(\inf_p\Delta_p^{\rm aff}>0\).
   - \(N=24,32,40\): all 16 winners accepted, max \(|s_{32}-s_{40}|=7.775e-15\), max residual `4.648e-12`.
   - **Coboundary null control PASS:** \(t_g=(M_g-I)v_0\), \(v_0=(1,2)\), common fixed point \(-v_0\bmod p\); \(|λ-1|\le7.333e-15\) at \(s=\delta_N\); \(\Delta_{\rm null}=0\) for all 12 \((p,N)\).
   - **Erratum:** literal fixed-\(\xi\) scalar twist without dual action \(\xi\mapsto M_w^{-T}\xi\) is not gauge-invariant and fails null control (\(\Delta_{\rm lit}=0.0044\)–0.0213 >0); gauge-covariant block operator required.
   - **H3B falsified:** \(\mathcal W_{AC}\) has the cleaner vertical band gap: max empty Re strip `0.344636356921` vs `0.024150428455` for \(\mathcal W_{\text{no-run}}\); top gaps `0.344636357050` vs `0.022640151355`; normalized `0.415750010` vs `0.060668340`. Common-window controls confirm.
5. **Track 4 — genus-2 Niemeier / Narain (`track4-genus2-narain.md`): H4A corrected/verified; H4B confirmed.**
   - Exact genus-2 coefficients for all 29 PSD \(T\) with \(0\le a,c\le2\) (20 positive definite) across \(E_8^3\), \(D_{24}^+\), \(D_{12}^2\), \(\Lambda_{24}\), \(D_{16}^++E_8\).
   - Root counts / genus-1 constants: \(E_8^3(720,c=0)\), \(D_{24}^+(1104,c=384)\), \(D_{12}^2(528,c=-192)\), \(\Lambda_{24}(0,c=-720)\), \(D_{16}^++E_8(720,c=0)\). The four directive-named lattices are all distinct at genus 1; no pairwise genus-1-isospectral pair among them. The extended pair \(\{E_8^3,D_{16}^++E_8\}\) is isospectral with genus-2 difference \(0=0\cdot\chi_{12}\).
   - Nonzero \(\chi_{12}\) extractions verified:
     \[
     15\Theta_{D_{24}^+}-23\Theta_{E_8^3}+8\Theta_{\Lambda_{24}}=529920\,\chi_{12},
     \]
     \[
     11\Theta_{E_8^3}-15\Theta_{D_{12}^2}+4\Theta_{\Lambda_{24}}=126720\,\chi_{12}.
     \]
   - **Saito–Kurokawa audit:** \(\lambda_{\chi_{12}}(T(2))=2784\), \(\lambda_{\chi_{12}}(T(3))=107352\); in general
     \[
     \lambda_{\chi_{12}}(T(p))=a_p(E_4E_6\Delta)+p^{11}+p^{10},
     \]
     with \(a_2=-288, a_3=-128844\). The directive’s formula using \(\tau(p)\) is false.
   - **H4B:** Leech uniquely has minimal genus-2 Gram determinant \(12\) at \(T=(2,\pm2,2)\) with \(r=904{,}176{,}000\); rootful tested lattices have minimum \(3\) at \(T=(1,\pm1,1)\). Sharp bound \(\det(2T)\ge3(\mu(L)/2)^2\), correcting the guessed \(\det=16\) at \(T=2I\).
6. **Track 5 — Cavity QED multifractal switch (`track5-cavity-qed.md`): H5A falsified / negative.**
   - Model: periodic Aubry–André chain (\(L_e=64,128,t=1,\alpha=(\sqrt5-1)/2,\lambda=0.5\), 24 phases) coupled to top-8 longest-lived modes from `round32_semiclassical_poles.json` at band `k_center=300` via \(H_{\rm tot}(g)=[[H_{AA},gB],[gB^T,\mathrm{diag}(\omega_m-300-i\gamma_m/2)]]\); IPR and \(D_{2,\rm scale}=-\log(\mathrm{IPR}_{128}/\mathrm{IPR}_{64})/\log2\) over the middle 50% electronic-dominated states (weight ≥0.5).
   - Poles: 3ap `n_found=29`, single `n_found=27`; top-8 mean \(\gamma\) `0.071025697016` vs `0.054456587864` (+30.426%), mean \(\omega\) difference `-0.052229996571`.
   - Crossover exists: \(\mathrm{IPR}_{128}\) `0.018536830→0.092087` (3ap); \(D_{2,\rm scale}\) `1.186420775→0.451463` (3ap), `→0.433927` (single).
   - Max |shift| 3ap vs 17/60 single: `IPR64 3.377%`, `IPR128 5.317%` (only point ≥5%, at \(g=0.50\)), `D2_scale 4.169%`, `D2box64 1.553%`, `D2box128 1.067%`. No clean systematic shift: all \(D_{2,\rm scale}\) shifts positive (3ap slightly less multifractal), IPR128 shifts non-positive.
   - Randomized/uniform-decay nulls (same mean, exact mean residual 0): max |shift| ≤ `0.527%` (IPR64), `0.492%` (IPR128), `1.247%` (D2_scale); permutation null ≤ `0.518%` (IPR128), `0.998%` (D2_scale). Crossover location \(g_{\rm half}\): 3ap `0.451617`, single `0.433259` (+4.237%), uniform null `0.452902` (−0.284%), permutation null `0.451704` (−0.019%).
   - Audit checks: Hermiticity residuals `0.000e+00`; anti-Hermitian part matches \(-i\,\mathrm{diag}(0,\gamma)\) exactly; Lindblad trace max `1.110e-16`, random state `2.781e-17`, \(\gamma=0\) Hermiticity residual `0.000e+00`, explicit \(M=8\) identity residuals `6.939e-18` (3ap), `1.505e-36` (single); null-control mean \(\gamma\) preserved exactly.
   - Verdict: literal “all observables <5% vs both controls” fails at one point (`IPR128(g=0.50)=-5.317%`); vs both randomized nulls all observables <5%; no clean cavity-induced switch. Logged as NEGATIVE/FALSIFIED.

## 1. Mandatory audit and Lean checks

`experiments/round33_audit.py` → `output_round33_audit.txt`: **70/70 PASS**, covering:
- Track 1: 20-point grid parsed, \(F_{\rm LP}\ge F_{E_8}\) all points, min gap `1.0889256e-3`, primal-dual gaps `2.723e-9` and `3.793e-10 < 1e-8`, continuous dual violation `5.55e-17`, Poisson normalization `4.547e-13`.
- Track 3: four affine winners accepted at N=24/32/40 with gaps `0.105806179622,0.131128591636,0.171061377515,0.172104979129`, null-control `Δ=0` in 12/12 cases with residuals ≤ `7.33e-15`, literal twist fails null control, H3B falsified.
- Track 4: SK eigenvalues `2784,107352` verified against `a_p(E4E6Δ)+p^{10}+p^{11}`, directive formula flagged false; Leech minimum `12` and bound; χ12 combinations `529920`/`126720`.
- Track 5: Hermiticity/anti-Hermitian/Lindblad checks pass, randomized null control exact, H5A falsified, shifts exact.
- Lean dual builds: `berggren-zeta` 8049 jobs, `prove2me-bridge` 8731 jobs; axiom checks exit 0; no `sorryAx`/`trustCompiler`; standard axioms only; module counts 22 and 12; `~/lean` clean.

## 2. Corrections / errata (also in `ERRATA.md` §16)

- Directive baseline corrections listed above (Z_T(2), D=5, δ_AC/0.703/two-sided bracket, SK/χ12, Niemeier isospectrality, Tunnell parity etc. from earlier rounds).
- Track 1 scope: LP bound is for GKP lattice codes / volume-1 fundamental domains, not full non-lattice bosonic MacWilliams LP; literal kernel vs Round31 envelope difference is explicit.
- Track 3: literal fixed-\(\xi\) scalar twist fails coboundary null control; gauge-covariant block operator required. H3B falsified (W_AC is cleaner than W_no_run).
- Track 4: SK formula corrected; directive’s \(\tau(p)\) formula false; Leech minimum is 12, not 16.
- Track 5: H5A falsified/no clean shift; audit checks pass.
- Lean scope notes: `QuaternionX015` is finite/algebraic; no analytic Eisenstein decomposition formalized; `SiegelGramInvariance` finite linear algebra; Leech invariants remain cited data in `SymplecticHermiteLadder` from Round32.

## 3. Artifacts

- Reports: `round33/{baseline-audit,track1-macwilliams-gkp,lean-track2,track3-affine-faure,track4-genus2-narain,track5-cavity-qed}.md`
- Scripts/outputs: `experiments/pythagorean_zeta_round33_{macwilliams_gkp,affine_faure,genus2_narain}.py`, `experiments/round33_{baseline_audit,audit}.py`, `experiments/round33_cavity_qed_berggren.py`, outputs and JSON datasets under `experiments/`
- New Lean: `lean/berggren-zeta/BerggrenZeta/{QuaternionX015,QuaternionNormBounds}.lean`; `lean/prove2me-bridge/Prove2meBridge/SiegelGramInvariance.lean`
- Mandatory audit: `experiments/round33_audit.py` → `output_round33_audit.txt` (70/70 PASS)
- `~/lean` untouched.
