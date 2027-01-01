# Round 33 Track 1 — Regularized finite-energy quantum MacWilliams LP bounds for E8 GKP codes

**Date:** 2026-12-31 (Round 33). **Script:** `../experiments/pythagorean_zeta_round33_macwilliams_gkp.py` (678 lines).
**Output:** `../experiments/output_round33_macwilliams_gkp.txt` (exit 0, 172 lines, solver-reported 13.66 s, wall 14.16 s).
**Environment:** Python 3.12.3; numpy 2.5.2; scipy 1.18.1 (HiGHS via `scipy.optimize.linprog`); deterministic seeds `SEED=20261233` and `SEED+1`, `SEED+7`.
**Scope:** exact symbolic checks for the 8D radial Fourier/Gegenbauer/Laguerre basis; float64 LP for `F_LP`; radial-conditional Monte Carlo for `F_E8`. `/home/raver1975/lean` is read-only and was never touched; all writes are under `/home/raver1975/newmath`.

## 0. Verdict in one box

1. **H1A — kernel expansion and LP constructed.** The literal damped kernel `K_{Delta,sigma}(r) = exp(-Delta^2 r^2) exp(-r^2/(2 sigma^2)) = exp(-alpha r^2)`, `alpha = Delta^2 + 1/(2 sigma^2)`, is expanded in the 8D radial Laguerre eigenbasis `psi_{k,s}(r) = L_k^{(3)}(r^2/s^2) exp(-r^2/(2 s^2))` with `s^2=1/alpha`: `K=(16/81) sum_{k>=0} 3^{-k} psi_{k,s}` (M=80 verification max error `2.220e-16`), with Fourier transform `K_hat(y)=exp(-y^2/(4 alpha))/(16 alpha^4)` verified against the Bessel/Hankel transform of Burchards Eq. (6) to `1.266e-14`. The Gegenbauer polynomials `C_k^{(3)}` from `BerggrenZeta/E8HarmonicTower.lean` (`c(k,m)` formula) are reproduced exactly for k=0..20, including `C_8^(3)`, `C_12^(3)`, `C_14^(3)` and `C_k^{(3)}(1)=C(k+5,k)`. The convex LP gives a rigorous finite-energy upper bound `F_LP(Delta,sigma)` on logical fidelity: all 20 grid points have HiGHS status 0, max primal-dual gap `2.723e-09 < 1e-8`, max continuous dual feasibility violation `5.551e-17`.
2. **H1B — `F_LP >= F_E8` everywhere; E8 is tight at low noise.** Over all 20 points (`Delta in {0.15,0.20,0.25,0.30}`, `sigma in {0.15,0.20,0.25,0.30,0.35}`), the minimum gap is `1.0889256e-03` at `Delta=0.15, sigma=0.15` (`F_LP=0.99987801`, `F_E8=0.99878908`). The minimum over the sigma grid occurs at `sigma=0.15` for every Delta (relative gaps `0.1089%`–`1.8215%`); at `sigma=0.35` relative gaps are `8.50%`–`25.36%`. The gap is **not monotone** in sigma: it peaks near `sigma=0.25` (`eps_gap=0.04947`–`0.16136`). With the same literal kernel on both sides (`sigma_prime=sigma/sqrt(1+2 Delta^2 sigma^2)`), the geometric relaxation gap is only `1.34e-04`–`1.26e-02`, and at `sigma=0.15` it is `1.34e-04`–`1.38e-04`. Thus E8 approaches the regularized LP bound tightly at low noise; at larger Delta the total gap is dominated by the convention mismatch between the directive's broad `exp(-Delta^2 r^2)` damping and the Round-31 photon-number envelope `sinh(2 Delta^2)/4` (§1, §7).
3. **Falsification — PASS on every stated criterion.** LP dual feasibility and primal-dual gap `<1e-8`: **PASS** (`2.723e-09` volume 1; `3.793e-10` volume 8; discrete dual residual `0.0`; scipy-vs-analytic dual `1.388e-17`). `F_LP >= F_E8` at all 20 grid points: **PASS** (min margin `1.0889256e-03`; also PASS for same-literal-kernel matching, min `1.337723e-04`, and for K=2 MacWilliams covolume, min `1.5892e-06`). No violation flags a normalization or symplectic-Fourier-transform bug.

## 1. Framework and conventions (arXiv:2502.09514)

Source read: A. G. Burchards, *Continuous-Variable Quantum MacWilliams Identities*, arXiv:2502.09514v2 (27 Mar 2025). Used equations:
- **Unitary Fourier convention (Eq. (5)-(6)):** `f_hat(y) = (2 pi)^{-N} int f(x) e^{-i y.x} dx`; for radial f, `f_hat(y) = y^{-(N-1)} int_0^inf dr J_{N-1}(y r) r^N f(r)`. For N=4: `J_3`, `y^{-3}`, `r^4`.
- **Displacement and characteristic functions (Eq. (10), (14)):** `D(xi)=exp(-i xi^T Omega x_hat)`, `[x_hat_j,x_hat_k]=i Omega_jk`, `chi_O(xi)=tr(D(xi)^† O)`, `O=(2 pi)^{-N} int chi_O(xi) D(xi) d xi`.
- **Weight distributions (Eq. (15)-(16); GKP specialization Eqs. (37)-(38)):** `A(r)=int_{|xi|=r}|chi_O(xi)|^2 d xi`, `B(r)=int_{|xi|=r} tr(D(xi) O D(xi)^† O^†) d xi`; for a GKP code `A(r)=K^2 sum_{d in D} N_d delta(r-d)`, `B(r)=K sum_{d in D^perp} N_d^perp delta(r-d)`, with stabilizer lattice `L`, symplectic dual `L^perp={xi: xi^T Omega l in 2 pi Z for all l in L}`, and `K=[L^perp:L]^{1/2}`.
- **MacWilliams identity (Eq. (21), (40)):** `B(r)=r^N int_0^inf dx J_{N-1}(r x)/x^{N-1} A(x)`, equivalently `int_0^inf f(r) B(r) dr = int_0^inf f_hat(x) A(x) dx`. Normalizations (Eq. (42)-(43)): `int A=(2 pi)^N tr(Pi^2)`, `int B=(2 pi)^N (tr Pi)^2`; for a rank-K projector `tr Pi=K`. Consequences used: `0 <= A <= K B` (Cauchy-Schwarz), and for a code of distance d, `A(r)/(K B(r)) >= 1-epsilon` for `r<d` (Eq. (62)).
- **Approximate error detection (Eq. (62)-(63)):** for channel `N=sum_r p(r) N_r` the postselected error is `p_error = 1 - int p(r) A(r)/S(r) dr / int p(r) K B(r)/S(r) dr`. This is a different functional from the Voronoi logical error `P_L` of Rounds 31-32; it stays near 1 at high noise for ideal lattice theta combs (§7).
- **Covolume/GKP relations (Sec. 3.2.4, Sec. 4):** `covol(L) covol(L^perp)=(2 pi)^{2N}`, `[L^perp:L]=K^2`, hence `covol(L)=K(2 pi)^N`. For N=4, K=2: `covol(L)=2(2 pi)^4=32 pi^4`, `covol(L^perp)=(2 pi)^8/(32 pi^4)=8 pi^4`, and `covol(L)/covol(L^perp)=4=K^2` (verified in script Section 3, output lines 38-44).
- **Quantum Cohn-Elkies bound (Theorem 1, Eq. (1), (64)-(66)):** for bounded nonzero nonnegative radial `f_hat` with bounded Fourier transform f satisfying `f(x)>=0` on `[0,d)` and `f(x)<=0` on `[d,inf)`, every `[[N,K,d,epsilon]]`-QEDC obeys `K <= (1/(1-epsilon)) sup_{x in [0,d]} f(x)/f_hat(x)`. Theorem 3 gives the ideal E8 result `K d^8 <= (4 pi)^4/(1-epsilon)` for `d <= d_8^(max) ≈ 3.4286`, with E8 GKP distance `2^{7/8} sqrt(pi) ≈ 3.251`, conditional on Assumption 1 (numerically checked in the paper).
- **Finite-energy envelope (Appendix C):** `E_Delta = exp(-Delta^2 n_hat)`; its displacement representation is Gaussian with `T=tanh(Delta^2/2)`, and near the origin the enveloped characteristic function is `propto exp(-||xi||^2 (1/T - T)/8)`. The paper leaves finite-energy fidelity LP bounds open (§7).

**Two finite-energy conventions (essential for H1B).**
- *Literal directive kernel* (used in the LP): `K_{Delta,sigma}(r)=e^{-Delta^2 r^2}e^{-r^2/(2 sigma^2)}=exp(-alpha r^2)` with `alpha=Delta^2+1/(2 sigma^2)`, i.e. Gaussian width `sigma_prime=1/sqrt(2 alpha)=sigma/sqrt(1+2 Delta^2 sigma^2)`. On the grid `2 Delta^2 sigma^2 in [0.0010125,0.02205]`, so the literal Delta damping changes the width by at most `1.09%`; it is a broad regularizer, not the dominant finite-energy effect.
- *Round-31/32 empirical envelope*: Round-31's Mehler calculation gives physical variance `sinh(2 Delta^2)/4` after the deterministic `cosh(Delta^2)` decoder rescaling. In unit-covolume coordinates (`sigma_eff=sigma_phys/sqrt(pi)`), `sigma_eff^2 = sigma^2 + sinh(2 Delta^2)/(4 pi)`. This term ranges from `0.003582` (`Delta=0.15`) to `0.014403` (`Delta=0.30`), up to `64%` of `sigma^2` at `sigma=0.15`.

**Empirical fidelity `F_E8`.** Exactly the Round-31/32 convention-G quantity: with `x ~ N(0, sigma_eff^2 I_8)` in unit-covolume coordinates, decode to the nearest point of E8; `P_L=P(nearest point != 0)=P(x not in Vor(E8))`, `F_E8=1-P_L`. For unit-covolume E8, `Vor(E8)={x: |x.r|<=1 for all 240 roots r}` (roots have `|r|^2=2`), so `R(theta)=1/max_{r in Phi(E8)} theta.r` and
`F_E8 = E_{theta ~ uniform(S^7)}[ gamma(4, R(theta)^2/(2 sigma_eff^2)) ]`,
where `gamma(4,.)` is the regularized lower incomplete gamma (`scipy.special.gammainc`).

## 2. 8D radial Gegenbauer/Laguerre expansion (H1A-1)

**Gegenbauer.** `E8HarmonicTower.lean` defines `c(k,m) = (-1)^m (k-m+2)! / (2 m! (k-2m)!) 2^{k-2m}`, the coefficient of `t^{k-2m}` in `C_k^{(3)}(t)`. The script reproduces this with exact `Fraction` coefficients and matches the recurrence `(n+1)C_{n+1}=2(n+3)t C_n-(n+5)C_{n-1}` and `scipy.special.eval_gegenbauer(k,3,t)` for k=0..20; it checks `C_8^(3)=11520t^8-16128t^6+6720t^4-840t^2+15`, `C_12^(3)`, `C_14^(3)` exactly and `C_8^(3)(1)=1287`, `C_12^(3)(1)=6188`, `C_14^(3)(1)=11628`. Since the kernel is radial, its angular Gegenbauer expansion has only k=0 (`C_0^{(3)}=1`); the nontrivial basis is radial.

**Radial Laguerre eigenbasis.** With `psi_{k,s}(r)=L_k^{(3)}(r^2/s^2) exp(-r^2/(2 s^2))`, the exact 8D radial Fourier transform is `psi_hat_{k,s}(y)=(-1)^k s^8 psi_{k,1/s}(y)` (Bessel-quadrature check for k=0..3 at s=1.3, y=0.8: max diff `1.421e-14`). Proof sketch: for `g_s(x)=g(x/s)`, `g_hat_s(y)=s^8 g_hat(s y)`; the radial 8D oscillator eigenfunctions `L_k^{(3)}(|x|^2)e^{-|x|^2/2}` are eigenfunctions of the unitary Fourier transform with eigenvalue `(-1)^k` (Hermite total degree 2k). Thus the Laguerre order is `d/2-1=3`, matching `C_k^{(3)}`.

**Gaussian expansion.** The generalized Laguerre generating function `sum_k L_k^{(3)}(u)t^k=(1-t)^{-4} exp(-u t/(1-t))` with `t=1/3` gives `exp(-u/2)=(16/81) sum_{k>=0} 3^{-k} L_k^{(3)}(u)`. Multiplying by `e^{-u/2}` with `u=alpha r^2` and `s^2=1/alpha` gives `K_{Delta,sigma}(r)=exp(-alpha r^2)=(16/81) sum_{k>=0} 3^{-k} psi_{k,s}(r)`. Applying the Fourier eigenrelation gives
`K_hat(y)=(16/81) alpha^{-4} sum_{k>=0} 3^{-k}(-1)^k psi_{k,sqrt(alpha)}(y)=exp(-y^2/(4 alpha))/(16 alpha^4)`.
Both are verified with M=80 at `alpha in {4,5.6,12,22.3}` on sample radii: max position error `2.220e-16`, max Fourier error `2.711e-19` (output lines 18-20). Direct Bessel check `y^{-3} int_0^inf J_3(y r) r^4 e^{-a r^2} dr` vs analytic Gaussian on `(a,y) in {(0.5,0.7),(1.0,2.0),(3.0,0.4)}`: max error `1.266e-14`; over the 20 grid alphas at y=1: `1.294e-14`.

**Poisson/MacWilliams theta normalization.** For E8 (`det=1`, `r_{E8}(n)=240 sigma_3(n)` at norm squared 2n), `Theta_E8(alpha)=1+240 sum_{n>=1} sigma_3(n)e^{-2 alpha n}`. Poisson summation gives `Theta_E8(alpha)=(pi/alpha)^4 Theta_E8(pi^2/alpha)` (the det=1 case of Burchards Eq. (6),(40)). Verified at `alpha=0.5,1,2,3` with max abs difference `4.547e-13`.

## 3. Rigorous convex LP bound `F_LP` (H1A-2)

**Volume/covolume input.** In the unit-covolume convention of Rounds 30-32 the nearest-logical decoding region is `Vor(L^perp)` of volume 1. The MacWilliams/GKP relation fixes this normalization: `covol(L) covol(L^perp)=(2 pi)^{2N}` and `[L^perp:L]=K^2`; for N=4, K=2, `covol(L^perp)=8 pi^4=8 x` the Round-31 reference `sqrt(pi) E8` cell `pi^4`. The equal-covolume comparison with Round-31 uses volume 1; the K=2 convention uses volume 8 (both reported).

**Rearrangement lemma.** For any measurable `D subset R^8` of volume V and any decreasing radial `K>=0`, `int_D K dx <= int_{B_V} K dx`, where `B_V` is the ball of volume V. Proof: layer cake, `int_D K = int_0^inf |{x in D: K(x)>t}| dt <= int_0^inf min(V, |{K>t}|) dt = int_{B_V} K`. This is a relaxation of the full MacWilliams cone: it keeps the covolume/volume normalization and drops the lattice discreteness. It is valid for every GKP lattice decoding region (a fundamental domain) and for any volume-V subset of phase space.

**Primal LP.** For fixed `alpha` and target volume V (`V=1` or `8`), partition `[0,R_max]` into m shells `[r_j,r_{j+1}]` with volumes `omega_j=V8(r_{j+1})-V8(r_j)`, `V8(r)=pi^4 r^8/24`. For any measurable D, let `g_j=|D cap shell_j|/omega_j in [0,1]`. Since K is decreasing, `K(r)<=K(r_j)` on shell j, so
`int_D K dx <= sum_j omega_j K(r_j) g_j + int_{r>R_max} K dx`.
The finite LP maximizes the right side subject to `sum_j omega_j g_j=V`, `0<=g_j<=1` (`m=10000`, `R_max=max(min(3,sqrt(28/alpha)), 1.1 R_1 8^{1/8})`), with exact tail `I_norm*gammaincc(4, alpha R_max^2)`, `I_norm=(pi/alpha)^4`.

**Dual LP and rigorous continuous certificate.** The dual is `min_y { y V + sum_j omega_j max(K(r_j)-y,0) }` over `y` (at optimum `0<y<1`). For any y>0 the function `lambda(r)=max(K(r)-y,0)` satisfies `lambda(r)>=0` and `lambda(r)+y>=K(r)` for all r, so weak duality gives `int_D K dx <= D_exact(y) := y V + int_{R^8} max(K(r)-y,0) dx` for every measurable D of volume V. With `z=-ln y`, `{K>y}=B(0,sqrt(z/alpha))`, and `int_{B} K dx=(pi/alpha)^4 gamma(4,z)`, `|B|=(pi/alpha)^4 z^4/24`; hence
`D_exact(y)=y V + (pi/alpha)^4 [ gamma(4,z) - y z^4/24 ]`.
The reported **`F_LP=D_exact(y_LP)/I_norm`** is therefore a certified upper bound independent of the shell mesh; the LP supplies the near-optimal multiplier `y_LP` and its solver certificate. The exact rearrangement optimum is the ball of volume V: `F_ball=gamma(4, alpha (V^{1/8} R_1)^2)`, `R_1=(24/pi^4)^{1/8}=0.8393661846`.

**Solver results (`scipy.optimize.linprog`, HiGHS, `method='highs'`, `presolve=False`).**
- All 40 LPs (20 points x V=1,8) return `status=0` (optimal).
- Max primal-dual gap: `2.723e-09` (V=1), `3.793e-10` (V=8), both `<1e-8`.
- Discrete dual feasibility residual `0.0`; continuous dual feasibility max violation `5.551e-17` (V=1), `4.250e-17` (V=8).
- `scipy` dual vs independent sorted-threshold analytic dual: max `1.388e-17`.
- Primal volume residual (HiGHS tolerance): max `1.196e-07`; primal bound residual `0.0`.
- `F_LP - F_ball` (mesh/dual excess): max `4.353e-07` (V=1), `1.959e-07` (V=8).
- HiGHS presolve is disabled (`presolve=False`, script lines 434-440) for determinism: at an earlier `m=20000` development run, the point `(Delta=0.30, sigma=0.30, V=1)` returned HiGHS status 4 with presolve enabled while `presolve=False` returned status 0. At the final `m=10000`, all 40 LPs return status 0 both with and without presolve; the script retains a `highs-ds` fallback if a solve ever fails.
- The discrete shell primal/dual values (`primal_disc`, `dual_disc` in output lines 88-107) have an `O(Delta r)` left-endpoint mesh excess visible at low noise (up to `1.00098`); `F_LP` is the exact continuous dual `dual_cont`, which is `<1` at all 20 grid points.

## 4. Empirical E8 fidelity and cross-checks (H1B input)

**Exact decoder.** `dec_E8` is the two-coset `D8` nearest-vector decoder of Round-31: `_dec_D8(X)` vs `_dec_D8(X-1/2)+1/2`, choose the closer. Validated against the exact 240-facet test `max_r |x.r|>1` on 200,000 samples at `sigma=0.17` and `0.23`: `0` mismatches at both (output lines 26-27).

**Radial-conditional Monte Carlo.** With `N_DIR=2,000,000` fixed-seed unit directions, `R(theta)` has min `0.708525`, max `0.968482`, mean `0.833965` (output line 28). Conditional on `theta`, the Gaussian success probability is exact: `gammainc(4, R(theta)^2/(2 sigma^2))`; the standard error is the sample std over directions divided by `sqrt(N_DIR)`. Max standard error over the grid: `4.775e-05` (`F_E8_K2`: `4.832e-05`).

**Cross-checks.**

| check | direct / Round-31 value | radial-exact MC value | inside 95% interval? |
|---|---:|---:|---|
| direct MC, `sigma=0.20` (400k) | `0.970422 [0.970150,0.970686]` | `0.970282 +- 2.34e-05` | yes |
| direct MC, `sigma=0.25` (400k) | `0.800658 [0.800023,0.801286]` | `0.800636 +- 7.75e-05` | yes |
| ideal `sigma_eff=0.141047` (`P_L`) | `13/200000=6.5e-05 [3.80e-05,1.11e-04]` | `6.019373e-05 +- 1.38e-07` | yes |
| `Delta=0.20` envelope, `sigma_eff=0.162072` (`P_L`) | `265/200000=1.325e-03 [1.17e-03,1.49e-03]` | `1.294898e-03 +- 1.94e-06` | yes |
| `Delta=0.30` envelope, `sigma_eff=0.185191` (`P_L`) | `2224/200000=1.112e-02 [1.07e-02,1.16e-02]` | `1.130411e-02 +- 1.13e-05` | yes |

The direct-MC rows are from `output` lines 29-30; the Round-31 rows are from `experiments/output_round31_gkp_lossy.txt` lines 53, 58, 63 and are reproduced in `output` lines 31-33.

## 5. H1B grid: F_LP vs F_E8 (all 20 points)

`alpha=Delta^2+1/(2 sigma^2)`, `sigma_prime=sigma/sqrt(1+2 Delta^2 sigma^2)`, `sigma_eff=sqrt(sigma^2+sinh(2 Delta^2)/(4 pi))`. `F_E8` is at `sigma_eff` (Round-31/32 convention G). `eps_gap=F_LP-F_E8`; `eps_gap_lit=F_LP-F_E8(sigma_prime)` (same literal kernel both sides). `F_LP_K2`, `F_E8_K2` use volume 8 (K=2 MacWilliams covolume; `F_E8_K2=F_E8(sigma_eff/2^{3/8})`).

| Delta | sigma | sigma_prime | sigma_eff | F_LP | F_E8 | eps_gap | rel_gap | eps_gap_lit | F_LP_K2 | F_E8_K2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 0.15 | 0.1499241 | 0.1614998 | 0.99987801 | 0.99878908 | 1.0889e-03 | 0.001089 | 1.3779e-04 | 0.99999999 | 0.99999840 |
| 0.15 | 0.20 | 0.1998202 | 0.2087635 | 0.97594953 | 0.95284603 | 2.3103e-02 | 0.023673 | 5.3644e-03 | 0.99975880 | 0.99886160 |
| 0.15 | 0.25 | 0.2496492 | 0.2570646 | 0.81495285 | 0.76548177 | 4.9471e-02 | 0.060704 | 1.2618e-02 | 0.98520147 | 0.97318214 |
| 0.15 | 0.30 | 0.2993943 | 0.3059121 | 0.55272386 | 0.50866096 | 4.4063e-02 | 0.079720 | 1.1083e-02 | 0.89545648 | 0.86448875 |
| 0.15 | 0.35 | 0.3490393 | 0.3550805 | 0.32847754 | 0.30056525 | 2.7912e-02 | 0.084975 | 6.6353e-03 | 0.71520152 | 0.67739917 |
| 0.20 | 0.15 | 0.1498652 | 0.1699205 | 0.99987924 | 0.99698038 | 2.8989e-03 | 0.002899 | 1.3674e-04 | 0.99999999 | 0.99999213 |
| 0.20 | 0.20 | 0.1996808 | 0.2153439 | 0.97615664 | 0.93617014 | 3.9987e-02 | 0.040963 | 5.3380e-03 | 0.99976283 | 0.99797754 |
| 0.20 | 0.25 | 0.2493773 | 0.2624366 | 0.81625140 | 0.73776240 | 7.8489e-02 | 0.096158 | 1.2603e-02 | 0.98542085 | 0.96609492 |
| 0.20 | 0.30 | 0.2989258 | 0.3104400 | 0.55517041 | 0.48636365 | 6.8807e-02 | 0.123938 | 1.1123e-02 | 0.89679357 | 0.84963081 |
| 0.20 | 0.35 | 0.3482975 | 0.3589888 | 0.33123485 | 0.28744254 | 4.3792e-02 | 0.132209 | 6.6962e-03 | 0.71826054 | 0.66120671 |
| 0.25 | 0.15 | 0.1497895 | 0.1802030 | 0.99988080 | 0.99234498 | 7.5358e-03 | 0.007537 | 1.3540e-04 | 0.99999999 | 0.99995915 |
| 0.25 | 0.20 | 0.1995019 | 0.2235467 | 0.97642048 | 0.91100929 | 6.5411e-02 | 0.066991 | 5.3042e-03 | 0.99976791 | 0.99616376 |
| 0.25 | 0.25 | 0.2490291 | 0.2692083 | 0.81790980 | 0.70199455 | 1.1592e-01 | 0.141721 | 1.2584e-02 | 0.98569830 | 0.95549665 |
| 0.25 | 0.30 | 0.2983266 | 0.3161852 | 0.55830569 | 0.45888282 | 9.9423e-02 | 0.178080 | 1.1173e-02 | 0.89849077 | 0.84983675 |
| 0.25 | 0.35 | 0.3473507 | 0.3639686 | 0.33478162 | 0.27143962 | 6.3342e-02 | 0.189204 | 6.7744e-03 | 0.72215796 | 0.64056370 |
| 0.30 | 0.15 | 0.1496972 | 0.1920974 | 0.99988268 | 0.98167014 | 1.8213e-02 | 0.018215 | 1.3377e-04 | 0.99999999 | 0.99980247 |
| 0.30 | 0.20 | 0.1992839 | 0.2332411 | 0.97673921 | 0.87529067 | 1.0145e-01 | 0.103865 | 5.2630e-03 | 0.99977398 | 0.99256160 |
| 0.30 | 0.25 | 0.2486055 | 0.2773111 | 0.81992041 | 0.65855693 | 1.6136e-01 | 0.196804 | 1.2560e-02 | 0.98603064 | 0.94026817 |
| 0.30 | 0.30 | 0.2975991 | 0.3231121 | 0.56212123 | 0.42705797 | 1.3506e-01 | 0.240274 | 1.1233e-02 | 0.90053139 | 0.80472708 |
| 0.30 | 0.35 | 0.3462039 | 0.3700019 | 0.33911894 | 0.25310233 | 8.6017e-02 | 0.253647 | 6.8701e-03 | 0.72686662 | 0.61562501 |

(Table cells are rounded; full 10-decimal values are in `output_round33_macwilliams_gkp.txt` lines 62-81.)

**Per-point LP certificates (from output lines 88-107; `y_LP` is the LP multiplier used in the exact continuous dual).**

| Delta | sigma | y_LP | primal_disc | dual_disc | F_LP = dual_cont | F_ball | gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 0.15 | 1.6e-07 | 1.0009732764 | 1.0009732764 | 0.9998780096 | 0.9998780096 | 1.717e-14 |
| 0.15 | 0.20 | 1.4751e-04 | 0.9769354122 | 0.9769354088 | 0.9759495268 | 0.9759495194 | 1.360e-11 |
| 0.15 | 0.25 | 3.51802e-03 | 0.8157168351 | 0.8157168243 | 0.8149528491 | 0.8149525746 | 2.532e-10 |
| 0.15 | 0.30 | 1.966127e-02 | 0.5531873263 | 0.5531873149 | 0.5527238613 | 0.5527237922 | 1.146e-09 |
| 0.15 | 0.35 | 5.554603e-02 | 0.3287222526 | 0.3287222447 | 0.3284775444 | 0.3284774405 | 2.723e-09 |
| 0.20 | 0.15 | 1.5e-07 | 1.0009749396 | 1.0009749395 | 0.9998792390 | 0.9998792390 | 1.694e-14 |
| 0.20 | 0.20 | 1.4567e-04 | 0.9771428614 | 0.9771428580 | 0.9761566434 | 0.9761566395 | 1.350e-11 |
| 0.20 | 0.25 | 3.47402e-03 | 0.8170170581 | 0.8170170473 | 0.8162514013 | 0.8162511860 | 2.513e-10 |
| 0.20 | 0.30 | 1.941516e-02 | 0.5556365032 | 0.5556364917 | 0.5551704122 | 0.5551703803 | 1.137e-09 |
| 0.20 | 0.35 | 5.485006e-02 | 0.3314821023 | 0.3314820943 | 0.3312348529 | 0.3312348005 | 2.698e-09 |
| 0.25 | 0.15 | 1.5e-07 | 1.0009770597 | 1.0009770596 | 0.9998808016 | 0.9998808016 | 1.665e-14 |
| 0.25 | 0.20 | 1.4339e-04 | 0.9774071061 | 0.9774071027 | 0.9764204756 | 0.9764204703 | 1.334e-11 |
| 0.25 | 0.25 | 3.41327e-03 | 0.8186777869 | 0.8186777761 | 0.8179098013 | 0.8179097984 | 2.476e-10 |
| 0.25 | 0.30 | 1.913143e-02 | 0.5587748480 | 0.5587748365 | 0.5583056928 | 0.5583054082 | 1.122e-09 |
| 0.25 | 0.35 | 5.396587e-02 | 0.3350321550 | 0.3350321470 | 0.3347816207 | 0.3347816116 | 2.651e-09 |
| 0.30 | 0.15 | 1.5e-07 | 1.0009796234 | 1.0009796234 | 0.9998826845 | 0.9998826845 | 1.629e-14 |
| 0.30 | 0.20 | 1.4071e-04 | 0.9777263321 | 0.9777263287 | 0.9767392112 | 0.9767391979 | 1.312e-11 |
| 0.30 | 0.25 | 3.35349e-03 | 0.8206907082 | 0.8206906975 | 0.8199204060 | 0.8199202116 | 2.433e-10 |
| 0.30 | 0.30 | 1.877197e-02 | 0.5625943242 | 0.5625943127 | 0.5621212285 | 0.5621207933 | 1.098e-09 |
| 0.30 | 0.35 | 5.299732e-02 | 0.3393731494 | 0.3393731412 | 0.3391189417 | 0.3391186727 | 2.640e-09 |

All 20 points have `dual_feas = 0.0`, `feas_bounds = 0.0`, `cont_viol <= 5.6e-17`, and `scipy_vs_analytic <= 1.4e-17`; `feas_vol` ranges from `4.9e-08` to `1.2e-07`. The LP multipliers `y_LP` range from `1.5e-07` (`sigma=0.15`) to `0.05554603` (`sigma=0.35`, `Delta=0.15`). The `F_LP - F_ball` excess (mesh/dual discretization) is at most `4.353e-07`.

**Quantitative error budget.**

| effect | size | where |
|---|---:|---|
| Laguerre expansion truncation (M=80) | `2.220e-16` | position, output line 19 |
| Laguerre Fourier expansion truncation (M=80) | `2.711e-19` | Fourier, output line 20 |
| Gaussian radial Fourier vs Bessel quadrature | `1.266e-14` | output line 14 |
| E8 theta Poisson identity | `4.547e-13` | output line 151 |
| decoder vs facet test | `0` mismatches / 400,000 | output lines 26-27 |
| `F_E8` Monte Carlo standard error | max `4.775e-05` | output line 122 |
| LP primal-dual gap (V=1) | max `2.723e-09` | output line 111 |
| `F_LP` vs exact ball optimum | max `4.353e-07` | output line 118 |
| LP continuous dual feasibility violation | max `5.551e-17` | output line 117 |
| LP primal volume residual | max `1.196e-07` | output line 114 |

**Why this is a MacWilliams relaxation, not the full weight-enumerator LP.** The full two-point data are nonnegative functions `A(r),B(r)` tied by `int f B = int f_hat A` for every radial f, with `int A=(2 pi)^4 K=2(2 pi)^4` and `int B=(2 pi)^4 K^2=4(2 pi)^4`. For a lattice code these are delta combs on `L` and `L^perp` with `[L^perp:L]=K^2=4`; the MacWilliams identity determines `covol(L^perp)=8 pi^4` and hence the unit-covolume normalization `det=1`. Our LP keeps only this covolume/volume constraint and maximizes the Gaussian kernel over all measurable decoding regions of that volume. It is therefore a rigorous *relaxation*: its optimum is an upper bound for every lattice code. It is not a bound for arbitrary non-lattice codes unless one additionally restricts the decoding region; the full finite-energy positivity-cone LP over `A,B` for all trace-class codes remains an open problem in the literature.

## 6. Falsification checks (explicit pass/fail)

1. **LP status / primal-dual gap.** Min status `0` for both volumes. Max `|primal-dual| = 2.723e-09` (V=1), `3.793e-10` (V=8), both `<1e-8`: **PASS**.
2. **Dual feasibility.** Discrete dual residual `0.0`; continuous dual max violation `5.551e-17` (V=1), `4.250e-17` (V=8): **PASS**.
3. **`F_LP >= F_E8`.** All 20 points: min gap `1.0889256e-03` (`Delta=0.15,sigma=0.15`): **PASS**. Same-literal-kernel min gap `1.337723e-04`: **PASS**. K=2 covolume min gap `1.5892e-06`: **PASS**. No violations.
4. **Low-noise tightness.** At `sigma=0.15` relative gaps are `0.1089%`, `0.2899%`, `0.7537%`, `1.8215%` for `Delta=0.15,0.20,0.25,0.30`; matched literal gaps are `1.34e-04`–`1.38e-04`. At `sigma=0.35` relative gaps are `8.50%`–`25.36%`, matched gaps `6.64e-03`–`6.87e-03`. The minimum over the sigma grid is at `sigma=0.15` for every Delta, but the gap is not monotone in sigma (peaks near `sigma=0.25`).
5. **Normalization cross-checks.** E8 decoder vs facet test: 0 mismatches on 400,000 samples; radial MC vs direct MC consistent; three Round-31 controls reproduced inside Wilson intervals; E8 theta Poisson identity `4.547e-13`; Bessel radial Fourier check `1.266e-14`; Laguerre expansion `2.220e-16`.

## 7. Proved / numerical / falsified / open

**Proved / exact.** (i) Gegenbauer `C_k^{(3)}` from the Lean `c(k,m)` formula for k=0..20, with explicit `k=8,12,14` polynomials and `C_k(1)=C(k+5,k)`. (ii) Exact 8D radial Fourier eigenrelation `psi_hat_{k,s}=(-1)^k s^8 psi_{k,1/s}` and Laguerre expansion `exp(-alpha r^2)=(16/81) sum 3^{-k} psi_{k,1/sqrt(alpha)}`, `K_hat(y)=exp(-y^2/(4 alpha))/(16 alpha^4)`. (iii) MacWilliams/GKP covolume relations and the E8 theta Poisson identity. (iv) Rearrangement lemma and dual certificate: `lambda(r)=max(K(r)-y,0)` proves `int_D K <= D_exact(y)` for every measurable D of volume V and every y>0; `F_LP=D_exact(y_LP)/I_norm`.

**Numerical only.** (i) All HiGHS LP solves (status, primal/dual values, dual multiplier `y_LP`, `F_LP` table); primal volume residuals up to `1.196e-07` (solver tolerance). (ii) `F_E8` values from `N_DIR=2,000,000` fixed-seed directions with exact radial conditioning (max SE `4.775e-05`); direct-MC and Round-31 control cross-checks use 400,000 / 200,000 samples with Wilson intervals.

**Falsified / negative results.** (i) None of the stated falsification criteria failed. (ii) "Gap decreases monotonically with noise" is **not** supported: the gap peaks near `sigma=0.25`; only the minimum-at-low-noise claim holds. (iii) The literal kernel `exp(-Delta^2 r^2) exp(-r^2/(2 sigma^2))` does **not** reproduce the Round-31 photon-number envelope quantitatively: its width damping is at most `1.09%` on the grid, whereas the Round-31 envelope shifts `sigma_eff` by up to `37%` relative to `sigma` at `Delta=0.30, sigma=0.15`. The total `eps_gap` includes this convention gap; `eps_gap_lit` isolates the geometric LP gap.

**Open / honest scope limitations.** (i) `F_LP` is a rigorous upper bound for 4-mode GKP **lattice** decoding regions (fundamental domains of volume 1; or volume 8 in the K=2 MacWilliams convention). It is a relaxation of the full Burchards weight-distribution LP: it uses the MacWilliams covolume normalization but not the full positivity cone of `A(r),B(r)` for arbitrary non-lattice bosonic codes. A finite-energy LP for all trace-class 4-mode codes remains open (Burchards §7; Xiao, arXiv:2607.14920 §7). (ii) `F_E8` is the Voronoi Gaussian success probability in the Round-31/32 twirling/width approximation, not a full finite-energy QEC simulation. In the K=2 MacWilliams convention the E8 logical lattice is `2^{3/8}` times the Round-31 reference `sqrt(pi) E8`; the script reports both equal-covolume (primary, matching Rounds 31-32) and K=2 volume-8 columns. (iii) The error-detection fidelity `A/(K B)` of Burchards Eq. (62)-(63) is a different functional; it stays near 1 even at high noise for ideal lattice theta combs and does not match Round-31 `P_L`, so it was not used as `F_E8`.

## 8. Output map and reproduction

`experiments/output_round33_macwilliams_gkp.txt` (172 lines): lines 1-20 Fourier/Gegenbauer/Laguerre checks; 22-33 E8 roots, decoder validation, radial MC, direct-MC and Round-31 cross-checks; 35-45 MacWilliams covolume relations and LP self-test; 47-81 H1B definitions and the 20-point grid; 83-107 per-point LP certificates; 109-139 aggregate falsification checks and low-noise tightness; 141-151 Poisson/theta normalization; 153-172 summary and runtime.

Script map: `gegenbauer_lean_coeffs` (line 99), `gegenbauer_poly_float` (114), `radial_fourier_gaussian_check` (172), `psi_lag`/`psi_lag_hat` (195/200), `kernel_laguerre_r`/`kernel_laguerre_FT` (222/230), `_e8_roots`/`dec_E8`/`facets_E8` (262/296/307), `F_E8` (337), `solve_shell_lp` (406), grid/H1B loop and falsification prints (lines 505-620), Poisson theta check (641-660).

Reproduce:
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round33_macwilliams_gkp.py \
  > experiments/output_round33_macwilliams_gkp.txt
```
Exit code 0; solver-reported runtime 13.66 s (wall 14.16 s) in the recorded run. No files outside `~/newmath` were written; `/home/raver1975/lean` was read-only and untouched.
