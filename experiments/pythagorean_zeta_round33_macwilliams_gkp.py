#!/usr/bin/env python3
"""
Round 33 / Track 1:
  Regularized finite-energy quantum MacWilliams LP bounds for E8 GKP codes.

  H1A: Expand the damped finite-energy displacement kernel
           K_{Delta,sigma}(r) = exp(-Delta_env^2 r^2) exp(-r^2/(2 sigma^2))
       in the 8D radial Laguerre / Gegenbauer basis aligned with
       BerggrenZeta/E8HarmonicTower.lean, and build a convex linear program
       (scipy.optimize.linprog, HiGHS) whose optimum gives a rigorous
       finite-energy upper bound F_LP(Delta_env, sigma) on the logical
       fidelity of a 4-mode GKP code.

  H1B: Compare the empirical finite-energy E8-GKP fidelity from the
       Round 31/32 convention-G model, sigma_eff^2 = sigma^2 +
       sinh(2 Delta^2)/(4 pi), against F_LP on
       Delta_env in {0.15, 0.20, 0.25, 0.30}, sigma in [0.15, 0.35].
       Report the optimality gap eps_gap = F_LP - F_E8.

  Falsification:
       (i) LP dual feasibility and primal-dual gap < 1e-8 at every point;
      (ii) F_LP(Delta,sigma) >= F_E8(Delta,sigma) at every grid point.

  Mathematical setting (unit-covolume convention of Rounds 30-32):
    - 4 modes, N = 4, real phase-space dimension d = 8.
    - Reference logical lattice: sqrt(pi) * L_unit with L_unit unit covolume;
      for E8, L_unit = E8 (shortest vector squared 2), so the Voronoi cell
      {|x|^2 <= |x-l|^2 for all l in E8} = {|x.r| <= 1 for all 240 roots r}.
    - A Gaussian displacement x ~ N(0, sigma_eff^2 I_8) in unit-covolume
      coordinates is decoded to the nearest lattice point; the logical
      fidelity is F(L) = P[x in Vor(L)].
    - The Round 31/32 photon-number envelope E_Delta = exp(-Delta^2 n_hat)
      contributes the per-quadrature variance sinh(2 Delta^2)/4 in physical
      coordinates, i.e. sinh(2 Delta^2)/(4 pi) in unit-covolume coordinates,
      so sigma_eff^2 = sigma^2 + sinh(2 Delta^2)/(4 pi).
    - The directive's literal kernel K_{Delta,sigma}(r) =
      exp(-Delta^2 r^2) exp(-r^2/(2 sigma^2)) = exp(-alpha r^2),
      alpha = Delta^2 + 1/(2 sigma^2), is expanded in the radial Laguerre
      basis and used in the LP.
    - The LP is the radial rearrangement / bathtub relaxation of the
      MacWilliams-GKP covolume constraint: any nearest-logical decoding
      region of a 4-mode GKP lattice encoding K=2 has phase-space volume
      det(L_perp) = (2 pi)^4/K = 8 pi^4 (in Burchards' convention), equal
      to volume 1 in the Round 31 unit-covolume coordinates (or volume 8 in
      the rescaled convention where the reference lattice is sqrt(pi)*E8).
      Over all measurable regions of fixed volume, the kernel integral is
      maximized by a ball, whose mass is given by an incomplete gamma
      function.  The finite LP is a discretized version with a verified dual
      certificate.

/home/raver1975/lean is read-only and is never touched.  All files written are
under /home/raver1975/newmath.
"""
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from math import pi, sqrt, sinh, cosh, tanh, erf, exp, comb, factorial, gamma

import numpy as np
from scipy.optimize import linprog
from scipy.special import jv, eval_genlaguerre, eval_gegenbauer, gammainc, gammaincc
from scipy.integrate import quad

SEED = 20261233
Z95 = 1.959963984540054
T0 = time.time()

N_MODES = 4
DIM = 2 * N_MODES            # 8
K_LOG = 2                    # qubit: K = 2
K_SQUARED = K_LOG ** 2      # 4
R_BALL_1 = (24.0 / pi ** 4) ** (1.0 / 8.0)   # radius of 8D ball of volume 1
S7 = pi ** 4 / 3.0          # surface area of S^7


def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def wilson_ci(k, n, z=Z95):
    if n == 0:
        return 0.0, 1.0
    ph = k / n
    den = 1.0 + z * z / n
    cen = (ph + z * z / (2.0 * n)) / den
    half = sqrt(ph * (1.0 - ph) / n + z * z / (4.0 * n * n)) / den
    return max(0.0, cen - half), min(1.0, cen + half)


# =============================================================================
# 1. 8D radial Gegenbauer / Laguerre machinery
# =============================================================================
banner("SECTION 1 - 8D radial Fourier transform, Gegenbauer and Laguerre bases")


def gegenbauer_lean_coeffs(k):
    """Exact coefficients of C_k^(3)(t) from the formula in
    BerggrenZeta/E8HarmonicTower.lean:
        c(k,m) = (-1)^m * (k-m+2)! / (2 m! (k-2m)!) * 2^(k-2m),
    coefficient of t^(k-2m).  Returns dict exponent -> Fraction.
    """
    out = {}
    for m in range(k // 2 + 1):
        coeff = Fraction((-1) ** m * factorial(k - m + 2),
                          2 * factorial(m) * factorial(k - 2 * m))
        coeff *= Fraction(2) ** (k - 2 * m)
        out[k - 2 * m] = coeff
    return out


def gegenbauer_poly_float(k):
    """C_k^(3)(t) as a dict exponent -> float via the recurrence
       (n+1) C_{n+1} = 2(n+3) t C_n - (n+5) C_{n-1}, C_0=1, C_1=6t.
    """
    if k == 0:
        return {0: 1.0}
    if k == 1:
        return {1: 6.0}
    c_prev = {0: 1.0}
    c_cur = {1: 6.0}
    for n in range(1, k):
        c_next = {}
        for e, v in c_cur.items():
            c_next[e + 1] = c_next.get(e + 1, 0.0) + 2.0 * (n + 3) * v / (n + 1)
        for e, v in c_prev.items():
            c_next[e] = c_next.get(e, 0.0) - (n + 5) * v / (n + 1)
        c_prev, c_cur = c_cur, c_next
    return c_cur


def eval_poly_dict(poly, t):
    return sum(v * t ** e for e, v in poly.items())


C8_KNOWN = {8: 11520, 6: -16128, 4: 6720, 2: -840, 0: 15}
C12_KNOWN = {12: 372736, 10: -878592, 8: 760320, 6: -295680,
             4: 50400, 2: -3024, 0: 28}
C14_KNOWN = {14: 1966080, 12: -5591040, 10: 6150144, 8: -3294720,
             6: 887040, 4: -110880, 2: 5040, 0: -36}

lean_ok = True
rec_ok = True
for k in range(0, 21):
    lc = gegenbauer_lean_coeffs(k)
    rf = gegenbauer_poly_float(k)
    for e in set(lc) | set(rf):
        if abs(float(lc.get(e, 0)) - rf.get(e, 0.0)) > 1e-9:
            rec_ok = False
    # sample check against scipy
    for t in (0.0, 0.25, 0.5, 1.0):
        val = eval_poly_dict({e: float(v) for e, v in lc.items()}, t)
        if abs(val - eval_gegenbauer(k, 3, t)) > 1e-9:
            lean_ok = False

print("Gegenbauer C_k^(3), k=0..20: Lean c(k,m) formula vs recurrence: %s; vs scipy: %s"
      % (rec_ok, lean_ok))
print("C_8^(3)  == 11520 t^8 -16128 t^6 +6720 t^4 -840 t^2 +15 : %s"
      % (dict(gegenbauer_lean_coeffs(8)) == {e: Fraction(v) for e, v in C8_KNOWN.items()}))
print("C_12^(3) == 372736 t^12 -878592 t^10 +760320 t^8 -295680 t^6 +50400 t^4 -3024 t^2 +28 : %s"
      % (dict(gegenbauer_lean_coeffs(12)) == {e: Fraction(v) for e, v in C12_KNOWN.items()}))
print("C_14^(3) == 1966080 t^14 -5591040 t^12 +6150144 t^10 -3294720 t^8 +887040 t^6 -110880 t^4 +5040 t^2 -36 : %s"
      % (dict(gegenbauer_lean_coeffs(14)) == {e: Fraction(v) for e, v in C14_KNOWN.items()}))
print("C_k^(3)(1) = C(k+5,k): k=8 -> %d, k=12 -> %d, k=14 -> %d (expected 1287, 6188, 11628)"
      % (comb(13, 5), comb(17, 5), comb(19, 5)))

# ---- Radial Fourier transform in d=8 (Burchards Eq. (5),(6), N=4) ----
#   f_hat(y) = (2 pi)^-4 int exp(-i y.x) f(|x|) dx
#             = y^-3 int_0^inf J_3(y r) r^4 f(r) dr.
def radial_fourier_gaussian_check():
    pairs = [(0.5, 0.7), (1.0, 2.0), (3.0, 0.4)]
    maxerr = 0.0
    rows = []
    for a, y in pairs:
        val = quad(lambda r: jv(3, y * r) * r ** 4 * np.exp(-a * r * r),
                   0.0, np.inf, limit=300)[0] / y ** 3
        ana = np.exp(-y * y / (4.0 * a)) / (16.0 * a ** 4)
        rows.append((a, y, val, ana, abs(val - ana)))
        maxerr = max(maxerr, abs(val - ana))
    return rows, maxerr


rows, maxerr = radial_fourier_gaussian_check()
print("Gaussian radial Fourier pair f(r)=e^{-a r^2} -> f_hat(y)=e^{-y^2/(4a)}/(16 a^4):")
for a, y, val, ana, err in rows:
    print("  a=%.2f y=%.2f  Bessel=%.15e  analytic=%.15e  |diff|=%.2e"
          % (a, y, val, ana, err))
print("max |Bessel - analytic| = %.3e" % maxerr)

# ---- Radial Laguerre eigenbasis of the 8D Fourier transform ----
#   psi_{k,s}(r) = L_k^(3)(r^2/s^2) exp(-r^2/(2 s^2))
#   psi_hat_{k,s}(y) = (-1)^k s^8 L_k^(3)(s^2 y^2) exp(-s^2 y^2/2)
def psi_lag(k, r, s):
    u = (r / s) ** 2
    return eval_genlaguerre(k, 3, u) * np.exp(-0.5 * u)


def psi_lag_hat(k, y, s):
    u = (s * y) ** 2
    return ((-1) ** k) * s ** 8 * eval_genlaguerre(k, 3, u) * np.exp(-0.5 * u)


s_test = 1.3
y_test = 0.8
lag_fourier_errs = []
for k in range(4):
    val = quad(lambda r: jv(3, y_test * r) * r ** 4 * psi_lag(k, r, s_test),
               0.0, np.inf, limit=400)[0] / y_test ** 3
    lag_fourier_errs.append(abs(val - psi_lag_hat(k, y_test, s_test)))
print("Radial Fourier eigenbasis psi_{k,s}, k=0..3 (s=%.2f,y=%.2f): max |Bessel - (-1)^k s^8 psi_k(s y)| = %.3e"
      % (s_test, y_test, max(lag_fourier_errs)))

# Laguerre expansion of the directive kernel.
# For alpha = Delta^2 + 1/(2 sigma^2) and s^2 = 1/alpha:
#   K(r) = exp(-alpha r^2) = (16/81) sum_{k>=0} 3^{-k} psi_{k,s}(r).
# Fourier:
#   K_hat(y) = exp(-y^2/(4 alpha))/(16 alpha^4)
#             = (16/81) alpha^{-4} sum_{k>=0} 3^{-k} (-1)^k psi_{k,s}(y)
# with the same s^2 = 1/alpha (since psi_hat = (-1)^k s^8 psi(s y)).
def kernel_laguerre_r(alpha, r, M=80):
    s = 1.0 / sqrt(alpha)
    out = np.zeros_like(np.asarray(r, dtype=float))
    for k in range(M):
        out += (16.0 / 81.0) * (3.0 ** (-k)) * psi_lag(k, r, s)
    return out


def kernel_laguerre_FT(alpha, y, M=80):
    # psi_hat_{k,s}(y) = (-1)^k s^8 psi_{k,1/s}(y); with s^2 = 1/alpha, 1/s = sqrt(alpha).
    s_dual = sqrt(alpha)
    out = np.zeros_like(np.asarray(y, dtype=float))
    for k in range(M):
        out += (16.0 / 81.0) * (alpha ** (-4)) * (3.0 ** (-k)) * ((-1) ** k) * psi_lag(k, y, s_dual)
    return out


r_test = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5])
y_test_arr = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5])
lag_r_err = 0.0
lag_f_err = 0.0
for alpha in (4.0, 5.6, 12.0, 22.3):
    lag_r_err = max(lag_r_err, float(np.max(np.abs(
        kernel_laguerre_r(alpha, r_test, 80) - np.exp(-alpha * r_test ** 2)))))
    lag_f_err = max(lag_f_err, float(np.max(np.abs(
        kernel_laguerre_FT(alpha, y_test_arr, 80)
        - np.exp(-y_test_arr ** 2 / (4.0 * alpha)) / (16.0 * alpha ** 4)))))
print("Angular Gegenbauer expansion of a radial kernel has only k=0 (C_0^(3)=1); the radial Laguerre")
print("functions psi_{k,s} diagonalize the 8D Fourier transform with eigenvalue (-1)^k.")
print("Kernel check: Laguerre expansion K = (16/81) sum 3^-k psi_k, M=80, alpha in {4,5.6,12,22.3}:")
print("  max |K_Laguerre(r) - exp(-alpha r^2)| = %.3e" % lag_r_err)
print("  max |K_hat_Laguerre(y) - exp(-y^2/(4alpha))/(16 alpha^4)| = %.3e" % lag_f_err)


# =============================================================================
# 2. E8 lattice: exact nearest-vector decoder, Voronoi facets, empirical F_E8
# =============================================================================
banner("SECTION 2 - E8 Voronoi cell, exact decoder, empirical finite-energy fidelity")


def _e8_roots():
    R = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((1, -1), repeat=2):
            v = np.zeros(8)
            v[i] = si
            v[j] = sj
            R.append(v)
    for signs in product((1, -1), repeat=8):
        if sum(1 for s in signs if s == -1) % 2 == 0:
            R.append(np.array(signs, dtype=float) / 2.0)
    return np.array(R)


E8_ROOTS = _e8_roots()
print("E8 roots: count=%d, all |r|^2=2: %s"
      % (len(E8_ROOTS), bool(np.allclose(np.sum(E8_ROOTS ** 2, axis=1), 2.0))))

H8 = np.full(8, 0.5)


def _dec_D8(y):
    r = np.rint(y)
    frac = y - r
    s = np.sum(r, axis=1).astype(np.int64)
    odd = (s & 1) != 0
    idx = np.argmax(np.abs(frac), axis=1)
    adjust = np.sign(frac[np.arange(len(y)), idx])
    adjust = np.where(adjust == 0, 1.0, adjust)
    r2 = r.copy()
    r2[np.arange(len(y)), idx] += np.where(odd, adjust, 0.0)
    return r2


def dec_E8(X):
    """Exact nearest-vector decoder for E8: returns bool array (decoded != 0)."""
    r1 = _dec_D8(X)
    d1 = np.sum((X - r1) ** 2, axis=1)
    y2 = X - H8
    r2 = _dec_D8(y2) + H8
    d2 = np.sum((X - r2) ** 2, axis=1)
    best = np.where((d1 <= d2)[:, None], r1, r2)
    return np.any(best != 0, axis=1)


def facets_E8(X):
    return np.max(np.abs(X @ E8_ROOTS.T), axis=1) > 1.0


# ---- decoder validation against the Voronoi facet description ----
rng_val = np.random.default_rng(SEED + 7)
val_rows = []
for sig in (0.17, 0.23):
    Xv = rng_val.standard_normal((200000, 8)) * sig
    mis = int(np.sum(dec_E8(Xv) != facets_E8(Xv)))
    val_rows.append((sig, mis))
    print("Decoder validation sigma=%.2f N=200000: nearest-vector vs facet mismatches = %d" % (sig, mis))

# ---- uniform-sphere directions and radial extent of Vor(E8) ----
# For a unit direction theta, Vor(E8) = {|x.r| <= 1 for all roots r} has
# radial extent R(theta) = 1 / max_r (theta.r) (the max is positive because
# both r and -r are roots).  The Gaussian success probability is then exactly
# P(|X|^2 <= R(theta)^2) = P(chi^2_8 <= R^2/sigma^2) averaged over theta.
N_DIR = 2000000
CHUNK = 50000
rng_dir = np.random.default_rng(SEED)
rmax_dir = np.empty(N_DIR)
for start in range(0, N_DIR, CHUNK):
    Z = rng_dir.standard_normal((CHUNK, 8))
    Z /= np.linalg.norm(Z, axis=1, keepdims=True)
    rmax_dir[start:start + CHUNK] = 1.0 / np.max(Z @ E8_ROOTS.T, axis=1)
print("Directional radial-extent MC: N=%d unit directions, R(theta) min=%.6f max=%.6f mean=%.6f"
      % (N_DIR, rmax_dir.min(), rmax_dir.max(), rmax_dir.mean()))


def F_E8(sigma):
    """Gaussian mass of Vor(E8) at per-quadrature std sigma (unit-covolume)."""
    q = gammainc(4.0, 0.5 * (rmax_dir / sigma) ** 2)
    mean = float(np.mean(q))
    se = float(np.std(q, ddof=1) / sqrt(len(q)))
    return mean, se


def F_ball(sigma):
    return float(gammainc(4.0, 0.5 * (R_BALL_1 / sigma) ** 2))


# ---- cross-check radial MC against direct 8D Gaussian sampling ----
rng_direct = np.random.default_rng(SEED + 1)
N_DIRECT = 400000
for sig in (0.20, 0.25):
    cnt = 0
    for start in range(0, N_DIRECT, CHUNK):
        Xd = rng_direct.standard_normal((CHUNK, 8)) * sig
        cnt += int(np.sum(~facets_E8(Xd)))
    p_dir = cnt / N_DIRECT
    lo, hi = wilson_ci(cnt, N_DIRECT)
    f_rad, se_rad = F_E8(sig)
    print("Direct-vs-radial sigma=%.2f: direct F=%.6f [%.6f,%.6f] (events %d/%d); radial F=%.6f +- %.2e"
          % (sig, p_dir, lo, hi, cnt, N_DIRECT, f_rad, 1.96 * se_rad))

# ---- cross-check against Round 31 ideal and envelope controls ----
# Round 31 output lines 53,58,63: E8 ideal 13/200000 => 6.5e-5 [3.80e-5,1.11e-4]
# (sigma_eff=0.141047); Delta=0.20 envelope control 265/200000 => 1.325e-3
# [1.17e-3,1.49e-3] (sigma_eff=0.162072); Delta=0.30 envelope control
# 2224/200000 => 1.112e-2 [1.07e-2,1.16e-2] (sigma_eff=0.185191).
r31_checks = [
    ("ideal", 0.141047, 13, 200000, "6.5e-05 [3.80e-05,1.11e-04]"),
    ("Delta=0.20 envelope", 0.162072, 265, 200000, "1.325e-03 [1.17e-03,1.49e-03]"),
    ("Delta=0.30 envelope", 0.185191, 2224, 200000, "1.112e-02 [1.07e-02,1.16e-02]"),
]
for name, sig, k, n, reprot in r31_checks:
    f, se = F_E8(sig)
    lo, hi = wilson_ci(k, n)
    print("Round31 cross-check %-20s sigma_eff=%.6f: radial P_L=%.6e +- %.2e; Round31 %d/%d=%.6e [%.2e,%.2e] inside=%s"
          % (name, sig, 1.0 - f, 1.96 * se, k, n, k / n, lo, hi,
             lo <= 1.0 - f <= hi))


# =============================================================================
# 3. Finite-energy kernel and the rigorous LP bound F_LP
# =============================================================================
banner("SECTION 3 - Finite-energy kernel and convex LP bound F_LP")

# Covolume relations from the CV MacWilliams identity for GKP codes
# (Burchards arXiv:2502.09514, Sec. 3.2.4 Eqs. (37),(38) and Sec. 4):
#   covol(L) = K (2 pi)^N,   covol(L_perp) = (2 pi)^(2N)/covol(L),
#   [L_perp : L] = K^2.
covol_stab = K_LOG * (2.0 * pi) ** N_MODES
covol_logical = (2.0 * pi) ** (2 * N_MODES) / covol_stab
index_check = covol_stab / covol_logical
print("MacWilliams/GKP covolume relations (N=%d, K=%d):" % (N_MODES, K_LOG))
print("  covol(stabilizer L)      = K (2 pi)^N   = %.12f = %.6f pi^4" % (covol_stab, covol_stab / pi ** 4))
print("  covol(logical L^perp)    = (2pi)^(2N)/covol(L) = %.12f = %.6f pi^4" % (covol_logical, covol_logical / pi ** 4))
print("  [L^perp : L] = K^2       = %.12f (K^2 = %d)" % (index_check, K_SQUARED))
print("  Round31 reference sqrt(pi)*E8 covol = pi^4; ratio covol(L^perp)/pi^4 = %.12f (= 2^3 = 8)" % (covol_logical / pi ** 4))
print("  => in Round31 unit-covolume coordinates the K=2 logical cell has volume 1 in the equal-covolume")
print("     comparison convention, or volume 8 if the reference lattice is sqrt(pi)*E8.")


def V8(r):
    return pi ** 4 / 24.0 * np.asarray(r, dtype=float) ** 8


def solve_shell_lp(alpha, volume=1.0, m=20000):
    """Radial shell LP upper bound on int_D exp(-alpha |x|^2) dx over measurable
    D in R^8 with |D| = volume.

    Shells [r_j, r_{j+1}] have volumes omega_j = V8(r_{j+1}) - V8(r_j).
    For any D let g_j = |D cap shell_j| / omega_j in [0,1]; then
        int_D K dx <= sum_j omega_j K(r_j) g_j + int_{r>Rmax} K dx
    because K is decreasing and K(r) <= K(r_j) on shell j.  The LP maximizes
    the linear right-hand side subject to sum omega_j g_j = volume,
    0 <= g_j <= 1.  Its dual is
        min_y { y*volume + sum_j omega_j max(K(r_j) - y, 0) }.
    The discrete primal/dual values are compared to the exact continuous dual
    value at the LP multiplier y:
        D_exact(y) = y*volume + int_{R^8} max(exp(-alpha|x|^2)-y, 0) dx,
    which is a rigorous upper bound for every 0 < y < 1 and is evaluated in
    closed form with incomplete gamma functions.
    """
    # Adapt R_max so that K(R_max) is not a denormal (~e^-28) and the shell
    # volume at R_max exceeds both volume targets comfortably.
    Rmax = min(3.0, sqrt(28.0 / alpha))
    Rmax = max(Rmax, 1.1 * R_BALL_1 * (8.0 ** (1.0 / 8.0)))
    edges = np.linspace(0.0, Rmax, m + 1)
    rl = edges[:-1]
    rr = edges[1:]
    omega = V8(rr) - V8(rl)
    Kleft = np.exp(-alpha * rl ** 2)
    c = omega * Kleft
    t_lp = time.time()
    res = linprog(-c, A_eq=omega[None, :], b_eq=np.array([volume]),
                   bounds=(0.0, 1.0), method='highs',
                   options={'presolve': False})
    if res.status != 0 or res.eqlin is None:
        # robust fallback: allow HiGHS presolve and dual simplex
        res = linprog(-c, A_eq=omega[None, :], b_eq=np.array([volume]),
                       bounds=(0.0, 1.0), method='highs-ds')
    dt_lp = time.time() - t_lp
    I_norm = (pi / alpha) ** 4          # int_{R^8} exp(-alpha |x|^2) dx
    tail = I_norm * float(gammaincc(4.0, alpha * Rmax ** 2))
    primal = float(-res.fun) + tail
    # discrete dual from scipy marginals
    y = -float(res.eqlin.marginals[0])
    s = np.maximum(c - omega * y, 0.0)
    dual = y * volume + float(np.sum(s)) + tail
    # exact continuous dual at the LP multiplier y (0 < y < 1)
    if 0.0 < y < 1.0:
        z = -np.log(y)
        cont_dual = y * volume + I_norm * (
            float(gammainc(4.0, z)) - y * z ** 4 / 24.0)
    else:
        # trivial fallback: y >= 1 gives dual value y*volume; y <= 0 is not
        # expected (K(0)=1 and volume >= 1 force 0 < y < 1).
        cont_dual = y * volume + I_norm * float(gammainc(4.0, alpha * Rmax ** 2)) + tail
    # independent analytic dual optimum from sorted K values
    order = np.argsort(-Kleft)
    cum = np.cumsum(omega[order])
    idx = int(np.searchsorted(cum, volume))
    idx = min(idx, m - 1)
    y_opt = float(Kleft[order[idx]])
    dual_opt = y_opt * volume + float(np.sum(omega * np.maximum(Kleft - y_opt, 0.0))) + tail
    # feasibility residuals
    x = res.x
    primal_feas_vol = abs(float(np.dot(omega, x)) - volume)
    primal_feas_bounds = max(0.0, float(-np.min(x)), float(np.max(x) - 1.0))
    # verify continuous dual feasibility lambda(r)+y >= K(r) on a dense radius grid
    r_chk = np.linspace(0.0, Rmax, 10001)
    lam_chk = np.maximum(np.exp(-alpha * r_chk ** 2) - y, 0.0)
    cont_dual_viol = float(max(0.0, np.max(np.exp(-alpha * r_chk ** 2) - lam_chk - y)))
    dual_feas = float(np.max(np.maximum(c - omega * y - s, 0.0)))
    dual_nonneg = float(-np.min(s))
    closed = float(gammainc(4.0, alpha * (R_BALL_1 * volume ** (1.0 / 8.0)) ** 2))
    return dict(status=int(res.status), success=bool(res.success), nit=int(res.nit),
                dt=dt_lp, m=m, Rmax=Rmax,
                primal_norm=primal / I_norm,
                dual_norm=cont_dual / I_norm,
                discrete_dual_norm=dual / I_norm,
                analytic_dual_norm=dual_opt / I_norm,
                closed_form=closed,
                duality_gap=abs(primal - dual),
                cont_vs_closed=(cont_dual / I_norm - closed),
                scipy_vs_analytic=abs(dual - dual_opt),
                primal_feas_vol=primal_feas_vol,
                primal_feas_bounds=primal_feas_bounds,
                dual_feas=dual_feas, cont_dual_viol=cont_dual_viol,
                dual_nonneg=dual_nonneg,
                y=y, I_norm=I_norm, tail=tail)


# quick self-test of the LP at one point
test_lp = solve_shell_lp(5.6, volume=1.0, m=4000)
print("LP self-test alpha=5.6 volume=1 m=4000: status=%d primal_disc=%.10f dual_disc=%.10f "
      "continuous_dual=%.10f closed=%.10f gap=%.2e feas=(%.1e,%.1e) dualfeas=%.1e contviol=%.1e"
      % (test_lp['status'], test_lp['primal_norm'], test_lp['discrete_dual_norm'],
         test_lp['dual_norm'], test_lp['closed_form'], test_lp['duality_gap'],
         test_lp['primal_feas_vol'], test_lp['primal_feas_bounds'],
         test_lp['dual_feas'], test_lp['cont_dual_viol']))


# =============================================================================
# 4. H1A/H1B grid: F_LP, F_E8, optimality gaps, falsification
# =============================================================================
banner("SECTION 4 - H1AB grid: F_LP vs empirical F_E8 and falsification checks")

DELTAS = [0.15, 0.20, 0.25, 0.30]
SIGMAS = [0.15, 0.20, 0.25, 0.30, 0.35]

# Round 31/32 envelope variance per quadrature in unit-covolume coordinates:
#   physical envelope variance = sinh(2 Delta^2)/4
#   unit-covolume variance     = sinh(2 Delta^2)/(4 pi)
def sigma_eff_round31(Delta, sigma):
    return sqrt(sigma ** 2 + sinh(2.0 * Delta ** 2) / (4.0 * pi))


rows = []
for Delta in DELTAS:
    for sigma in SIGMAS:
        alpha = Delta ** 2 + 1.0 / (2.0 * sigma ** 2)
        sigma_prime = 1.0 / sqrt(2.0 * alpha)   # literal kernel Gaussian width
        sigma_eff = sigma_eff_round31(Delta, sigma)
        lp = solve_shell_lp(alpha, volume=1.0, m=10000)
        F_LP = lp['dual_norm']                # certified continuous dual bound
        F_E8_r31, se_r31 = F_E8(sigma_eff)
        F_E8_lit, se_lit = F_E8(sigma_prime)
        # K=2 MacWilliams covolume convention: volume 8 in unit coords
        lp8 = solve_shell_lp(alpha, volume=8.0, m=10000)
        F_LP_K2 = lp8['dual_norm']
        F_E8_K2, se_K2 = F_E8(sigma_eff / (8.0 ** (1.0 / 8.0)))
        eps_gap = F_LP - F_E8_r31
        eps_gap_lit = F_LP - F_E8_lit
        rel_gap = eps_gap / F_LP
        rows.append(dict(Delta=Delta, sigma=sigma, alpha=alpha,
                          sigma_prime=sigma_prime, sigma_eff=sigma_eff,
                          F_LP=F_LP, F_E8=F_E8_r31, se_FE8=se_r31,
                          F_E8_lit=F_E8_lit, se_FE8_lit=se_lit,
                          F_LP_K2=F_LP_K2, F_E8_K2=F_E8_K2, se_FE8_K2=se_K2,
                          eps_gap=eps_gap, eps_gap_lit=eps_gap_lit,
                          rel_gap=rel_gap, lp=lp, lp8=lp8))

print("Grid: Delta_env in %s, sigma in %s; N_DIR=%d directions." % (DELTAS, SIGMAS, N_DIR))
print("Definitions:")
print("  alpha       = Delta^2 + 1/(2 sigma^2)")
print("  sigma_prime = 1/sqrt(2 alpha)   [literal kernel Gaussian width]")
print("  sigma_eff   = sqrt(sigma^2 + sinh(2 Delta^2)/(4 pi))  [Round31/32 envelope in unit-covolume coords]")
print("  F_LP        = certified LP dual upper bound (volume=1 in Round31 unit-covolume convention)")
print("  F_E8        = Gaussian mass of Vor(E8) at sigma_eff (Round31/32 convention G)")
print("  F_LP_K2     = same LP with volume=8 (Burchards K=2 MacWilliams logical covolume)")
print("  F_E8_K2     = Vor(E8) mass at sigma_eff/2^(3/8) (same K=2 covolume convention)")
print("")
header = ("Delta  sigma  alpha    s_prime  s_eff    F_LP         F_E8(R31)    "
          "eps_gap      eps_gap_lit  rel_gap   F_LP_K2      F_E8_K2")
print(header)
print("-" * len(header))
for r in rows:
    print("%.2f   %.2f   %8.5f %.7f %.7f %.10f %.10f %.10f %.10f %.6f %.10f %.10f"
          % (r['Delta'], r['sigma'], r['alpha'], r['sigma_prime'], r['sigma_eff'],
             r['F_LP'], r['F_E8'], r['eps_gap'], r['eps_gap_lit'],
             r['rel_gap'], r['F_LP_K2'], r['F_E8_K2']))

print("\nPer-point LP certificates (solver status, primal/dual gap, feasibility):")
print("(primal_disc/dual_disc are the discrete shell-LP values with left-endpoint K; the O(Delta r)")
print(" mesh excess is visible at low noise.  dual_cont is the exact continuous dual at the LP")
print(" multiplier y, is a rigorous upper bound, and equals the reported F_LP.)")
print("Delta sigma m     status nit primal_disc  dual_disc    dual_cont    y_LP       F_ball       gap         "
      "feas_vol  feas_bounds dual_feas cont_viol scipy_vs_analytic")
for r in rows:
    lp = r['lp']
    print("%.2f  %.2f  %-5d %d      %3d %.10f %.10f %.10f %.8f %.10f %.3e %.1e %.1e   %.1e   %.1e   %.1e"
          % (r['Delta'], r['sigma'], lp['m'], lp['status'], lp['nit'],
             lp['primal_norm'], lp['discrete_dual_norm'], lp['dual_norm'],
             lp['y'], lp['closed_form'], lp['duality_gap'],
             lp['primal_feas_vol'], lp['primal_feas_bounds'],
             lp['dual_feas'], lp['cont_dual_viol'],
             lp['scipy_vs_analytic']))

# ---- aggregate falsification checks ----
max_duality_gap = max(r['lp']['duality_gap'] for r in rows)
max_duality_gap_8 = max(r['lp8']['duality_gap'] for r in rows)
max_dual_feas = max(r['lp']['dual_feas'] for r in rows)
max_primal_feas = max(r['lp']['primal_feas_vol'] for r in rows)
max_bounds_feas = max(r['lp']['primal_feas_bounds'] for r in rows)
min_gap_r31 = min(r['eps_gap'] for r in rows)
min_gap_lit = min(r['eps_gap_lit'] for r in rows)
min_gap_K2 = min(r['F_LP_K2'] - r['F_E8_K2'] for r in rows)
min_lp_status = min(r['lp']['status'] for r in rows)
min_lp_status_8 = min(r['lp8']['status'] for r in rows)
max_scipy_analytic = max(r['lp']['scipy_vs_analytic'] for r in rows)
max_closed_excess = max(r['F_LP'] - r['lp']['closed_form'] for r in rows)
max_closed_excess_8 = max(r['F_LP_K2'] - r['lp8']['closed_form'] for r in rows)
max_cont_viol = max(r['lp']['cont_dual_viol'] for r in rows)
max_cont_viol_8 = max(r['lp8']['cont_dual_viol'] for r in rows)

print("\nFALSIFICATION AND AGGREGATE CHECKS")
print("  min LP solver status (0 = optimal): %d (volume=1), %d (volume=8)"
      % (min_lp_status, min_lp_status_8))
print("  max primal-dual gap (volume=1): %.3e  < 1e-8 : %s" % (max_duality_gap, max_duality_gap < 1e-8))
print("  max primal-dual gap (volume=8): %.3e  < 1e-8 : %s" % (max_duality_gap_8, max_duality_gap_8 < 1e-8))
print("  max discrete dual feasibility residual: %.3e" % max_dual_feas)
print("  max primal volume residual: %.3e" % max_primal_feas)
print("  max primal bound residual: %.3e" % max_bounds_feas)
print("  max |scipy dual - analytic sorted dual|: %.3e" % max_scipy_analytic)
print("  max continuous dual feasibility violation: %.3e (volume=1), %.3e (volume=8)"
      % (max_cont_viol, max_cont_viol_8))
print("  max (F_LP - closed-form ball) [mesh/dual overestimate]: %.3e (volume=1), %.3e (volume=8)"
      % (max_closed_excess, max_closed_excess_8))
print("  min (F_LP - F_E8_Round31) over grid: %.10f  >= 0 : %s" % (min_gap_r31, min_gap_r31 >= 0.0))
print("  min (F_LP - F_E8_literal) over grid: %.10f  >= 0 : %s" % (min_gap_lit, min_gap_lit >= 0.0))
print("  min (F_LP_K2 - F_E8_K2) over grid:   %.10f  >= 0 : %s" % (min_gap_K2, min_gap_K2 >= 0.0))
print("  max F_E8 Monte Carlo standard error over grid: %.3e (F_E8_K2: %.3e)"
      % (max(r['se_FE8'] for r in rows), max(r['se_FE8_K2'] for r in rows)))
print("  max relative gap eps_gap/F_LP over grid: %.6f" % max(r['rel_gap'] for r in rows))
print("  min relative gap eps_gap/F_LP over grid: %.6f" % min(r['rel_gap'] for r in rows))

# Low-noise tightness criterion: at sigma=0.15, report gaps and compare with high noise.
low = [r for r in rows if abs(r['sigma'] - 0.15) < 1e-12]
high = [r for r in rows if abs(r['sigma'] - 0.35) < 1e-12]
print("\nLow-noise tightness test (sigma=0.15 vs sigma=0.35):")
for r in low:
    print("  sigma=0.15 Delta=%.2f: F_LP=%.10f F_E8=%.10f eps_gap=%.3e eps_gap_lit=%.3e rel_gap=%.6f"
          % (r['Delta'], r['F_LP'], r['F_E8'], r['eps_gap'], r['eps_gap_lit'], r['rel_gap']))
for r in high:
    print("  sigma=0.35 Delta=%.2f: F_LP=%.10f F_E8=%.10f eps_gap=%.3e eps_gap_lit=%.3e rel_gap=%.6f"
          % (r['Delta'], r['F_LP'], r['F_E8'], r['eps_gap'], r['eps_gap_lit'], r['rel_gap']))
print("  eps_gap at sigma=0.15 strictly smaller than at sigma=0.35 for every Delta: %s"
      % all(l['eps_gap'] < h['eps_gap'] for l, h in zip(low, high)))
print("  the minimum gap over the sigma grid occurs at sigma=0.15 for every Delta (gap is not monotone in sigma between 0.15 and 0.35):")
for Delta in DELTAS:
    rr = [r for r in rows if abs(r['Delta'] - Delta) < 1e-12]
    vals = [r['eps_gap'] for r in rr]
    print("    Delta=%.2f gaps at sigma=%s: %s; min at sigma=%.2f"
          % (Delta, [r['sigma'] for r in rr], ["%.3e" % v for v in vals],
             rr[int(np.argmin(vals))]['sigma']))

# ---- independent MacWilliams theta-series / Fourier normalization check ----
banner("SECTION 5 - MacWilliams theta-series / Poisson normalization check")
print("E8 theta series: Theta_E8(alpha) = sum_{l in E8} exp(-alpha |l|^2) = 1 + 240 sum sigma_3(n) e^{-2 alpha n}")
print("Poisson/MacWilliams (Burchards Eq. (6),(21),(40)): Theta_L(alpha) = (pi/alpha)^4 Theta_{L*}(pi^2/alpha) for det L=1.")
def sigma3(n):
    return sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
max_theta_err = 0.0
for alpha in (0.5, 1.0, 2.0, 3.0):
    lhs = 1.0 + 240.0 * sum(sigma3(n) * exp(-2.0 * alpha * n) for n in range(1, 120))
    rhs = (pi / alpha) ** 4 * (1.0 + 240.0 * sum(sigma3(m) * exp(-2.0 * pi * pi * m / alpha) for m in range(1, 120)))
    max_theta_err = max(max_theta_err, abs(lhs - rhs))
    print("  alpha=%.1f: LHS=%.12f RHS=%.12f |diff|=%.2e" % (alpha, lhs, rhs, abs(lhs - rhs)))
print("  max |Theta_L(alpha) - (pi/alpha)^4 Theta_{L*}(pi^2/alpha)| = %.3e" % max_theta_err)

# Also verify the radial FT of the literal kernel equals the Gaussian formula
# used by the LP at every grid alpha (max abs relative error).
max_ft_err = 0.0
for r in rows:
    a = r['alpha']
    y = 1.0
    val = quad(lambda rr: jv(3, y * rr) * rr ** 4 * np.exp(-a * rr * rr), 0.0, np.inf, limit=200)[0] / y ** 3
    ana = np.exp(-y * y / (4.0 * a)) / (16.0 * a ** 4)
    max_ft_err = max(max_ft_err, abs(val - ana))
print("  max |Bessel radial FT - analytic Gaussian FT| over grid at y=1: %.3e" % max_ft_err)

# ---- summary of conventions ----
banner("SECTION 6 - Summary of normalization and interpretation")
print("1. Empirical F_E8 follows Rounds 31-32 exactly: x ~ N(0, sigma_eff^2 I_8) in unit-covolume")
print("   coordinates; P_L = P(nearest point of E8 to x is nonzero) = P(x not in Vor(E8));")
print("   F_E8 = 1 - P_L.  Envelope: sigma_eff^2 = sigma^2 + sinh(2 Delta^2)/(4 pi).")
print("2. The directive's literal kernel K = exp(-Delta^2 r^2) exp(-r^2/(2 sigma^2)) = exp(-alpha r^2)")
print("   has alpha = Delta^2 + 1/(2 sigma^2), i.e. Gaussian width sigma_prime = sigma/sqrt(1+2 Delta^2 sigma^2).")
print("   It is expanded in the 8D Laguerre eigenbasis psi_{k,s}(r)=L_k^(3)(r^2/s^2)e^{-r^2/(2s^2)},")
print("   s^2=1/alpha: K=(16/81) sum_k 3^{-k} psi_{k,s}; verified error %.2e." % lag_r_err)
print("3. F_LP is the certified LP dual upper bound over all measurable regions of volume 1 in R^8")
print("   (equal-covolume convention of Rounds 30-32).  The only MacWilliams input is the covolume relation")
print("   covol(L) covol(L^perp)=(2 pi)^(2N), [L^perp:L]=K^2, which fixes the unit-covolume normalization.")
print("4. Scope caveat: this is a rigorous upper bound for GKP lattice codes (and for any decoding")
print("   region that is a fundamental domain of volume 1); it is a relaxation of the full")
print("   MacWilliams LP for non-lattice bosonic codes, which remains open in the literature")
print("   (Burchards arXiv:2502.09514 Sec. 7; Xiao arXiv:2607.14920 Sec. 7).")
print("\nTotal runtime: %.2f s" % (time.time() - T0))
