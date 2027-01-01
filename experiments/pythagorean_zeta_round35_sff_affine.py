#!/usr/bin/env python3
"""
Round 35 -- Track 4: Long-range spectral form factor (SFF) & number variance
of Faure's leading band (H4A) and affine SL2(Z) semidirect Z^2
super-approximation gap at p=23 (H4B).

H4A (SFF linear ramp & number variance)
    Input: unfolded leading-band imaginary heights {gamma_n} of W_no_run and
    W_AC from round34_faure_rmt.json (computed in Round 34 from the Chebyshev
    N=128/160 stabilized resonances of pythagorean_zeta_round32_phase_weyl.py).
    The Round-34 W_no_run list has only 37 leading-band heights (Im<=150) and
    81 extended-band heights (Re in [0.20,delta]); here we additionally scan
    W_no_run for Im in (150,300] at N=128 (same grid/flags as Round 34) and
    cross-check every new root at N=160, giving a >=120-level W_no_run
    extended-band sequence.  The leading-band W_no_run count is also reported.

    Definitions (fixed before looking at the result):
      * Unfolding (Round-34 primary power law): fit log(rank) = log C + beta log t
        by OLS; raw levels x_n = C t_n^beta; normalised spacings
        s_n = (x_{n+1}-x_n)/mean(diff(x)); unfolded levels
        u_1 = 1, u_{n+1} = u_n + s_n, so the mean spacing is exactly 1.
      * Spectral form factor: K(tau) = (1/N) |sum_n exp(-i tau u_n)|^2,
        tau in [0,10].  This is the directive's convention exp(-i tau gamma).
        With exp(-2 pi i tau' u), the standard RMT variable is tau' = tau/(2 pi).
      * Gaussian smoothing in tau: K_sigma(tau) = (G_sigma * K)(tau) with a
        normalised Gaussian of width sigma = 0.05 on the even extension
        K(-tau)=K(tau).  All theory/Monte Carlo curves are smoothed with the
        same kernel.
      * Null (i) shuffled-spacing Poisson null: randomly permute the N-1
        observed spacings and rebuild the levels (keeps P(s) exactly, destroys
        all long-range correlations); plus an i.i.d. Exp(1) Poisson null.
        The exact shuffled-spacing mean is
          K_ren(tau) = 1 + (2/N) Re sum_{k=1}^{N-1} (N-k) e_k / C(N-1,k),
        where e_k are the elementary symmetric polynomials of exp(-i tau s_j).
      * (ii)/(iii) finite-N GOE/GUE Monte Carlo ensembles at the same N
        (N x N Wigner matrices, semicircle unfolding, mean spacing rescaled
        to 1) with the identical estimator and smoothing.  Asymptotic theory in
        this convention: GUE K(tau)=tau' for tau'<=1, =1 for tau'>=1;
        GOE K(tau)=2 tau'-tau' ln(1+2 tau') for tau'<=1,
        =2-tau' ln((2tau'+1)/(2tau'-1)) for tau'>=1, tau'=tau/(2pi).
      * Linear ramp test: OLS fit K_sigma(tau) = a + b tau on tau in [0.5,5.0]
        (sensitivity windows [0.5,3.0], [1.0,5.0], [0.5,6.0], [1.0,4.0]).
        Null distributions of b come from the same shuffled-spacing realisations
        and from the GOE/GUE Monte Carlo ensembles at the same N.
      * Number variance:
          Sigma^2(L) = Var( #{ n : t < u_n <= t+L } ),  t over the window starts
        on a grid of step 0.05 in [u_1, u_N-L] (sliding windows), L in
        [0.5,10].  Independent non-overlapping windows give a chi-square 95% CI.
        Benchmarks: Poisson L; GUE sine-kernel exact
        L - 2 int_0^L (L-s) (sin(pi s)/(pi s))^2 ds; GOE/GUE finite-N MC.

H4B (Affine super-approximation at p=23)
    Same gauge-covariant affine-twisted block operator as Rounds 33/34 on
    V_p\\{0} for W_no_run with t_A=(1,0), t_C=(0,1):
        (hat L_{s,xi} hat f)(x,xi_out)
          = sum_{m,n in {1,2}} D_{n,m}(x)^{-2s}
              exp(2*pi*i*(xi_in . t_w)/p) hat f(F_{A^n C^m}(x), xi_in),
        xi_in = M_w^{-T} xi_out,
        Delta_p^aff = delta(W_no_run) - max_{xi != 0} Re sigma1^aff(p,xi).
    p=23 has p^2-1 = 528 nonzero characters forming a single orbit, so all
    xi != 0 give the same sigma1^aff.  Discovery scan at N=8 on
    Re in [0,0.40] step 0.01, Im in [0,10] step 0.05 (8241 points, k=4,
    ncv=12, tol=1e-6, threshold 0.30); top 4 roots by Re refined independently
    at N in {24,32,40}; accepted iff |lambda-1| <= 1e-6 at all N and
    |s32-s40| < 1e-6.  Coboundary null control t_g=(M_g-I)v0, v0=(1,2)
    (t_A=(-1,-1), t_C=(4,0)) must give Delta_null = 0 and |lambda-1| < 1e-10
    at s=delta_N for N=24,32,40.  Linear lift t=0 is also checked at N=40.

Read-only outside ~/newmath: ~/lean and ~/newmath/lean are never touched.
Writes ONLY inside ~/newmath/experiments:
  - stdout (redirected to output_round35_sff_affine.txt)
  - round35_sff_affine.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import json
import time
import math
import platform
import numpy as np
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter1d
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import pythagorean_zeta_round32_phase_weyl as r32
import pythagorean_zeta_round33_affine_faure as r33

T0 = time.time()
OUT = []


def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


# ===========================================================================
# Inputs & settings
# ===========================================================================
R34_JSON = os.path.join(HERE, 'round34_faure_rmt.json')
R32_JSON = os.path.join(HERE, 'round32_phase_weyl.json')
R33_JSON = os.path.join(HERE, 'round33_affine_faure.json')
R34 = json.load(open(R34_JSON))
R32 = json.load(open(R32_JSON))
R33 = json.load(open(R33_JSON))

DELTA_NO_RUN = float(R32['delta']['adopted']['W_no_run'])
DELTA_AC = float(R32['delta']['adopted']['W_AC'])

# H4A extension (W_no_run, Im in (150, 300])
SIGMA0 = 0.25
T_EXT_OLD = 150.0
T_EXT_NEW = 300.0
N_NORUN_SCAN = 128
N_NORUN_STAB = 160
NORUN_RE = np.round(np.arange(0.20, 0.4001, 0.0025), 5)
# overlap by two grid points (149.9375, 150.0) with Round 34's Im<=150 scan
NORUN_IM_NEW = np.round(np.arange(149.9375, T_EXT_NEW + 0.001, 0.0625), 5)
NORUN_THRESH = 0.5
NORUN_RES_TOL = 1e-6
NORUN_STAB_TOL = 1e-6

# H4A SFF / number variance
TAU_MAX = 10.0
N_TAU = 2001
TAU = np.linspace(0.0, TAU_MAX, N_TAU)
TAU_STEP = float(TAU[1] - TAU[0])
TAU_COARSE_IDX = np.arange(0, N_TAU, 4)          # 501 points, step 0.02
TAU_REPORT = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.285, 8.0, 10.0]
TAU_REPORT_IDX = np.array([int(np.argmin(np.abs(TAU - tv))) for tv in TAU_REPORT])
SIGMA_SMOOTH = 0.05
SIGMA_SENS = (0.025, 0.05, 0.1)
RAMP_WINDOW = (0.5, 5.0)
RAMP_WINDOWS_SENS = ((0.5, 3.0), (1.0, 5.0), (0.5, 6.0), (1.0, 4.0))
PLATEAU_WINDOW = (7.0, 10.0)
L_REPORT = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0]
L_GRID = np.round(np.arange(0.5, 10.0001, 0.25), 5)
NV_DS = 0.05
N_NULL = 1000
N_POIS = 500
N_ENS = 500
SEED = 20260101

# H4B
P23 = 23
N_DISC = 8
N_LIST = (24, 32, 40)
RES_TOL = 1e-6
STAB_TOL = 1e-6
TOP_K_REFINE = 6
DISC_RE = np.round(np.arange(0.0, 0.4001, 0.01), 4)
DISC_IM = np.round(np.arange(0.0, 10.0001, 0.05), 4)
DISC_THRESH = 0.30
SCAN_K = 4
SCAN_NCV = 12
SCAN_TOL = 1e-6
N_WORKERS = min(12, os.cpu_count() or 1)


# ===========================================================================
# H4A: W_no_run extension T=150 -> 300 (Round-34 protocol)
# ===========================================================================
def _scan_norun_worker(args):
    s, N, ntail = args
    try:
        O = r32.op_AC_finite(r32.colloc(N, 0.5), s, r32.BLOCKS_NO_RUN, None)
        return float(np.min(np.abs(1.0 - np.linalg.eigvals(O))))
    except Exception:
        return float('nan')


def _newton_norun_worker(args):
    seed, N, bounds, maxiter = args
    try:
        s, lam, rho, it = r32.newton_trivial_two_phase(
            seed, 'W_no_run', N, ntail=400, bounds=bounds)
        return (complex(seed), complex(s),
                (float(abs(lam - 1.0)) if lam is not None else None), int(it))
    except Exception:
        return (complex(seed), None, None, 0)


def refine_norun_roots(roots, N, bounds, maxiter=12):
    jobs = [(complex(z), int(N), bounds, int(maxiter)) for z in roots]
    with Pool(N_WORKERS) as pool:
        out = pool.map(_newton_norun_worker, jobs, chunksize=1)
    res = []
    for seed, s, resid, it in out:
        res.append({'seed': [seed.real, seed.imag], 'N': int(N),
                    's': [float(s.real), float(s.imag)] if s is not None else None,
                    'residual': resid, 'iters': it})
    return res


def dedup_roots(roots, tol=1e-5):
    uniq = []
    for z in sorted(roots, key=lambda z: (z.imag, z.real)):
        if not any(abs(z - u) < tol for u in uniq):
            uniq.append(z)
    return uniq


def extend_norun_T300():
    """Scan W_no_run on Re in [0.20,0.40], Im in (150,300] at N=128 and
    cross-check new roots at N=160; merge with Round-34 stabilized roots."""
    t_start = time.time()
    old_rows = R34['H4A']['extension_norun']['roots_stable']
    old_roots = [complex(r_[0], r_[1]) for r_ in old_rows]
    pts = [complex(r_, i_) for r_ in NORUN_RE for i_ in NORUN_IM_NEW]
    p('  W_no_run extension scan: N=%d, Re in [%.4f,%.4f] step %.4f (%d values),'
      % (N_NORUN_SCAN, NORUN_RE[0], NORUN_RE[-1],
         NORUN_RE[1] - NORUN_RE[0], len(NORUN_RE)))
    p('    Im in [%.4f,%.4f] step %.4f (%d values; 2-point overlap with'
      ' Round-34 Im<=%.1f scan), %d points; threshold %.2f; old Round-34 roots: %d'
      % (NORUN_IM_NEW[0], NORUN_IM_NEW[-1], NORUN_IM_NEW[1] - NORUN_IM_NEW[0],
         len(NORUN_IM_NEW), T_EXT_OLD, len(pts), NORUN_THRESH, len(old_roots)))
    jobs = [(z, N_NORUN_SCAN, 400) for z in pts]
    with Pool(N_WORKERS) as pool:
        vals = pool.map(_scan_norun_worker, jobs, chunksize=256)
    G = np.array(vals, dtype=float).reshape(len(NORUN_RE), len(NORUN_IM_NEW))
    n_nan = int(np.sum(~np.isfinite(G)))
    mins = r32.local_minima_grid(G, NORUN_RE, NORUN_IM_NEW, thresh=NORUN_THRESH)
    seeds = []
    for z, v in mins:
        if not any(abs(z - u) < 1e-6 for u in seeds):
            seeds.append(z)
    p('  Scan finished in %.1f s; %d NaN, %d grid local minima, %d unique seeds.'
      % (time.time() - t_start, n_nan, len(mins), len(seeds)))
    bounds = (0.0, 0.90, T_EXT_NEW + 10.0)
    ref = refine_norun_roots(seeds, N_NORUN_SCAN, bounds, maxiter=12)
    roots128 = []
    for row in ref:
        if (row['s'] is not None and row['residual'] is not None
                and row['residual'] <= NORUN_RES_TOL):
            z = complex(*row['s'])
            if z.imag >= -1e-5:
                roots128.append(z)
    roots128 = dedup_roots(roots128, tol=1e-5)
    p('  N=%d Newton: %d seeds -> %d converged unique roots with residual<=%.0e.'
      % (N_NORUN_SCAN, len(seeds), len(roots128), NORUN_RES_TOL))
    ref160 = refine_norun_roots(roots128, N_NORUN_STAB, bounds, maxiter=5)
    roots_new = []
    new_rows = []
    for z, row in zip(roots128, ref160):
        ok = (row['s'] is not None and row['residual'] is not None
              and row['residual'] <= NORUN_RES_TOL)
        z160 = complex(*row['s']) if row['s'] is not None else None
        dstab = float(abs(z160 - z)) if z160 is not None else None
        stable = bool(ok and dstab is not None and dstab < NORUN_STAB_TOL)
        new_rows.append({'N128': [float(z.real), float(z.imag)],
                          'N160': row['s'], 'residual_N160': row['residual'],
                          'abs_diff_128_160': dstab, 'stable': stable})
        if stable:
            roots_new.append(z160)
    roots_new = dedup_roots(roots_new, tol=1e-5)
    # merge, deduplicate against old roots (old roots are the N=160 values)
    merged = dedup_roots(old_roots + roots_new, tol=1e-5)
    n_old_kept = sum(1 for z in old_roots
                      if any(abs(z - w) < 1e-5 for w in merged))
    band_roots = [z for z in merged if z.real >= SIGMA0 - 1e-9 and z.imag > 1e-9]
    ext_roots = [z for z in merged if z.real >= 0.20 - 1e-9 and z.imag > 1e-9]
    p('  N=%d cross-check: %d/%d new roots stable (|s128-s160|<%.0e,'
      ' residual<=%.0e).'
      % (N_NORUN_STAB, len(roots_new), len(roots128), NORUN_STAB_TOL,
         NORUN_RES_TOL))
    p('  Merged: %d old + %d new = %d unique roots (%d old retained);'
      ' Im max %.4f.' % (len(old_roots), len(roots_new), len(merged),
                          n_old_kept, max(z.imag for z in merged)))
    p('  Re in [%.2f,delta]: %d positive-Im roots; Re in [0.20,delta]: %d.'
      % (SIGMA0, len(band_roots), len(ext_roots)))
    p('  Extension runtime: %.1f s.' % (time.time() - t_start))
    return {
        'settings': {
            'N_scan': N_NORUN_SCAN, 'N_stab': N_NORUN_STAB,
            'Re': [float(NORUN_RE[0]), float(NORUN_RE[-1]),
                   float(NORUN_RE[1] - NORUN_RE[0])],
            'Im_new': [float(NORUN_IM_NEW[0]), float(NORUN_IM_NEW[-1]),
                        float(NORUN_IM_NEW[1] - NORUN_IM_NEW[0])],
            'threshold': NORUN_THRESH, 'res_tol': NORUN_RES_TOL,
            'stab_tol': NORUN_STAB_TOL,
            'old_source': 'round34_faure_rmt.json H4A.extension_norun.roots_stable',
        },
        'n_scan_points': int(len(pts)), 'n_scan_nan': n_nan,
        'n_local_minima': int(len(mins)), 'n_seeds': int(len(seeds)),
        'n_unique_N128': int(len(roots128)),
        'n_stable_N128_N160': int(len(roots_new)),
        'n_old_roots': int(len(old_roots)),
        'n_old_retained_after_merge': int(n_old_kept),
        'n_merged_unique': int(len(merged)),
        'n_band_Re_ge_0.25_Im_gt_0': int(len(band_roots)),
        'n_extended_Re_ge_0.20_Im_gt_0': int(len(ext_roots)),
        'roots_stable_new': [[float(z.real), float(z.imag)] for z in roots_new],
        'refinement_rows_new': new_rows,
        'roots_merged': [[float(z.real), float(z.imag)] for z in merged],
        'band_heights': [float(z.imag) for z in sorted(band_roots, key=lambda z: z.imag)],
        'extended_heights': [float(z.imag) for z in sorted(ext_roots, key=lambda z: z.imag)],
        'runtime_seconds': float(time.time() - t_start),
    }


# ===========================================================================
# H4A: SFF / number variance machinery
# ===========================================================================
def unfold_levels(heights):
    """Round-34 power-law unfolding; returns spacings and unit-spacing levels."""
    t = np.sort(np.asarray(heights, dtype=float))
    n = len(t)
    ranks = np.arange(1, n + 1, dtype=float)
    A = np.vstack([np.ones(n), np.log(t)]).T
    coef, *_ = np.linalg.lstsq(A, np.log(ranks), rcond=None)
    a, beta = float(coef[0]), float(coef[1])
    C = math.exp(a)
    raw = C * t ** beta
    diffs = np.diff(raw)
    raw_mean = float(diffs.mean())
    spacings = diffs / raw_mean
    u = np.concatenate([[1.0], 1.0 + np.cumsum(spacings)])
    return {
        'C': C, 'beta': beta, 'raw_mean_spacing': raw_mean,
        'normalization_factor': float(1.0 / raw_mean),
        'spacings': spacings, 'u': u,
    }


def eval_K(u, tau=TAU):
    u = np.asarray(u, dtype=float)
    Z = np.exp(-1j * np.outer(tau, u))
    return (np.abs(Z.sum(axis=1)) ** 2) / float(len(u))


def smooth_K(K, sigma=SIGMA_SMOOTH):
    """Gaussian smoothing in tau on the even extension K(-tau)=K(tau)."""
    return gaussian_filter1d(np.asarray(K, dtype=float),
                              sigma=sigma / TAU_STEP, mode='mirror',
                              truncate=5.0)


def K_gue_asym(tau):
    tp = np.asarray(tau, dtype=float) / (2.0 * math.pi)
    return np.where(tp <= 1.0, tp, 1.0)


def K_goe_asym(tau):
    tp = np.asarray(tau, dtype=float) / (2.0 * math.pi)
    out = np.empty_like(tp, dtype=float)
    low = tp <= 1.0
    out[low] = 2.0 * tp[low] - tp[low] * np.log1p(2.0 * tp[low])
    hi = ~low
    out[hi] = 2.0 - tp[hi] * np.log((2.0 * tp[hi] + 1.0) / (2.0 * tp[hi] - 1.0))
    return out


def K_gue_finite_N(tau, N):
    """Exact finite-N GUE sine-kernel mean form factor (tau'=tau/(2pi))."""
    tau = np.asarray(tau, dtype=float)
    Nf = float(N)
    s = np.linspace(-Nf, Nf, 200001)
    f = np.sinc(s) ** 2
    out = np.empty_like(tau)
    for i, tv in enumerate(tau):
        tp = tv / (2.0 * math.pi)
        if tp == 0.0:
            out[i] = Nf
            continue
        integ = np.trapezoid((Nf - np.abs(s)) * f * np.cos(2.0 * math.pi * tp * s), s)
        disc = np.sin(math.pi * tp * Nf) ** 2 / (math.pi * tp) ** 2
        out[i] = 1.0 + disc / Nf - integ / Nf
    return out


def fit_slope(Ks, lo, hi, tau=TAU):
    m = (tau >= lo) & (tau <= hi)
    x = tau[m]
    y = np.asarray(Ks, dtype=float)[m]
    A = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    ss = float(((y - pred) ** 2).sum())
    sst = float(((y - y.mean()) ** 2).sum())
    dof = len(x) - 2
    s2 = ss / dof
    se = math.sqrt(s2 / float(((x - x.mean()) ** 2).sum()))
    return {
        'window': [float(lo), float(hi)], 'intercept': float(coef[0]),
        'slope': float(coef[1]), 'se_regression': float(se),
        'r2': float(1.0 - ss / sst) if sst > 0 else None,
        'n_points': int(len(x)),
    }


def nv_sliding(u, L, ds=NV_DS):
    u = np.asarray(u, dtype=float)
    hi = u[-1] - L
    if hi <= u[0]:
        return None
    n_starts = int(math.floor((hi - u[0]) / ds)) + 1
    ts = u[0] + np.arange(n_starts) * ds
    c = np.searchsorted(u, ts + L, side='right') - np.searchsorted(u, ts, side='right')
    return float(np.var(c, ddof=1))


def nv_independent(u, L):
    u = np.asarray(u, dtype=float)
    n_win = int(math.floor((u[-1] - u[0]) / L))
    if n_win < 3:
        return None
    edges = u[0] + np.arange(n_win + 1) * L
    c = (np.searchsorted(u, edges[1:], side='right')
         - np.searchsorted(u, edges[:-1], side='right'))
    s2 = float(np.var(c, ddof=1))
    dof = n_win - 1
    lo = dof * s2 / float(chi2.ppf(0.975, dof))
    hi = dof * s2 / float(chi2.ppf(0.025, dof))
    return {'n_windows': int(n_win), 'variance': s2,
            'ci95_low': float(lo), 'ci95_high': float(hi)}


def sigma2_gue_exact(L):
    s = np.linspace(0.0, float(L), 4001)
    f = np.sinc(s) ** 2
    return float(float(L) - 2.0 * np.trapezoid((float(L) - s) * f, s))


def renewal_exact_K(spacings, tau=TAU):
    """Exact expected SFF for a random permutation of the given spacings."""
    sp = np.asarray(spacings, dtype=float)
    N = len(sp) + 1
    ks = np.arange(1, N, dtype=float)
    combv = np.array([math.comb(N - 1, int(k)) for k in ks], dtype=float)
    out = np.empty(len(tau), dtype=float)
    for i, tv in enumerate(tau):
        z = np.exp(-1j * tv * sp)
        coef = np.array([1.0 + 0j])
        for zj in z:
            coef = np.concatenate([coef, [0.0 + 0j]]) + np.concatenate([[0.0 + 0j], zj * coef])
        ek = coef[1:]
        out[i] = float(1.0 + (2.0 / N) * np.sum((N - ks) * np.real(ek / combv)))
    return out


def rmt_sample_spectrum(rng, N, kind):
    if kind == 'GUE':
        A = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
        M = (A + A.conj().T) / (2.0 * math.sqrt(N))
    elif kind == 'GOE':
        A = rng.normal(size=(N, N))
        M = (A + A.T) / math.sqrt(2.0 * N)
    else:
        raise ValueError(kind)
    ev = np.linalg.eigvalsh(M)
    x = np.clip(ev / 2.0, -1.0, 1.0)
    u = N * (x * np.sqrt(1.0 - x * x) / math.pi
             + np.arcsin(x) / math.pi + 0.5)
    sp = np.diff(u)
    u = u / float(sp.mean())
    return u


def _rmt_batch_worker(args):
    kind, N, seed, n_samples = args
    rng = np.random.default_rng(seed)
    nt = len(TAU)
    nr = len(TAU_REPORT_IDX)
    nl = len(L_REPORT)
    Ksm = np.empty((n_samples, nt), dtype=np.float32)
    Krep = np.empty((n_samples, nr), dtype=np.float64)
    slopes = np.empty(n_samples, dtype=np.float64)
    nvs = np.empty((n_samples, nl), dtype=np.float64)
    sp_std = np.empty(n_samples, dtype=np.float64)
    n_gt2 = np.empty(n_samples, dtype=np.float64)
    n_gt15 = np.empty(n_samples, dtype=np.float64)
    min_sp = np.empty(n_samples, dtype=np.float64)
    for i in range(n_samples):
        u = rmt_sample_spectrum(rng, N, kind)
        d = np.diff(u)
        sp_std[i] = float(d.std(ddof=1))
        n_gt2[i] = float(np.sum(d > 2.0))
        n_gt15[i] = float(np.sum(d > 1.5))
        min_sp[i] = float(d.min())
        K = eval_K(u)
        Ks = smooth_K(K)
        Ksm[i] = Ks.astype(np.float32)
        Krep[i] = K[TAU_REPORT_IDX]
        slopes[i] = fit_slope(Ks, *RAMP_WINDOW)['slope']
        for j, L in enumerate(L_REPORT):
            nvs[i, j] = nv_sliding(u, L)
    return {'kind': kind, 'N': int(N), 'n_samples': int(n_samples),
            'Ksm': Ksm, 'Krep': Krep, 'slopes': slopes, 'nvs': nvs,
            'sp_std': sp_std, 'n_gt2': n_gt2, 'n_gt15': n_gt15,
            'min_sp': min_sp}


def _shuffle_batch_worker(args):
    spacings, seed, n_samples = args
    sp = np.asarray(spacings, dtype=float)
    N = len(sp) + 1
    rng = np.random.default_rng(seed)
    nt = len(TAU)
    nr = len(TAU_REPORT_IDX)
    nl = len(L_REPORT)
    Ksm = np.empty((n_samples, nt), dtype=np.float32)
    Krep = np.empty((n_samples, nr), dtype=np.float64)
    slopes = np.empty(n_samples, dtype=np.float64)
    nvs = np.empty((n_samples, nl), dtype=np.float64)
    for i in range(n_samples):
        u = np.concatenate([[1.0], 1.0 + np.cumsum(rng.permutation(sp))])
        K = eval_K(u)
        Ks = smooth_K(K)
        Ksm[i] = Ks.astype(np.float32)
        Krep[i] = K[TAU_REPORT_IDX]
        slopes[i] = fit_slope(Ks, *RAMP_WINDOW)['slope']
        for j, L in enumerate(L_REPORT):
            nvs[i, j] = nv_sliding(u, L)
    return {'kind': 'shuffle', 'N': int(N), 'n_samples': int(n_samples),
            'Ksm': Ksm, 'Krep': Krep, 'slopes': slopes, 'nvs': nvs}


def _poisson_batch_worker(args):
    N, seed, n_samples = args
    rng = np.random.default_rng(seed)
    nt = len(TAU)
    nr = len(TAU_REPORT_IDX)
    nl = len(L_REPORT)
    Ksm = np.empty((n_samples, nt), dtype=np.float32)
    Krep = np.empty((n_samples, nr), dtype=np.float64)
    slopes = np.empty(n_samples, dtype=np.float64)
    nvs = np.empty((n_samples, nl), dtype=np.float64)
    for i in range(n_samples):
        sp = rng.exponential(1.0, size=N - 1)
        u = np.concatenate([[0.0], np.cumsum(sp)])
        K = eval_K(u)
        Ks = smooth_K(K)
        Ksm[i] = Ks.astype(np.float32)
        Krep[i] = K[TAU_REPORT_IDX]
        slopes[i] = fit_slope(Ks, *RAMP_WINDOW)['slope']
        for j, L in enumerate(L_REPORT):
            nvs[i, j] = nv_sliding(u, L)
    return {'kind': 'poisson_exp', 'N': int(N), 'n_samples': int(n_samples),
            'Ksm': Ksm, 'Krep': Krep, 'slopes': slopes, 'nvs': nvs}


def _run_parallel_batches(worker, base_args, n_samples, n_batches=12):
    """Split n_samples into n_batches deterministic seeded batches."""
    sizes = [n_samples // n_batches + (1 if i < n_samples % n_batches else 0)
             for i in range(n_batches)]
    jobs = []
    for i, sz in enumerate(sizes):
        if sz > 0:
            jobs.append(tuple(base_args) + (SEED + 1000 * i, sz))
    # order: worker(kind, N, seed, n) vs shuffle(spacings, seed, n) vs poisson(seed, N, n)
    with Pool(min(len(jobs), N_WORKERS)) as pool:
        outs = pool.map(worker, jobs, chunksize=1)
    keys = [k for k in outs[0].keys() if k not in ('kind', 'N', 'n_samples')]
    return {k: np.concatenate([o[k] for o in outs], axis=0) for k in keys}


def _summary_dist(x):
    x = np.asarray(x, dtype=float)
    return {'mean': float(x.mean()), 'std': float(x.std(ddof=1)),
            'q05': float(np.quantile(x, 0.05)),
            'q50': float(np.quantile(x, 0.50)),
            'q95': float(np.quantile(x, 0.95))}


def _safe_z(obs, arr):
    sd = float(np.asarray(arr, dtype=float).std(ddof=1))
    if not np.isfinite(sd) or sd <= 0.0:
        return None
    return float((obs - float(np.asarray(arr, dtype=float).mean())) / sd)


def analyse_set(label, heights, meta, mc_cache, source_desc):
    """Compute SFF, nulls, GOE/GUE ensembles, ramp fits and number variance."""
    t_start = time.time()
    unf = unfold_levels(heights)
    sp = unf['spacings']
    u = unf['u']
    N = len(u)
    K_raw = eval_K(u)
    K_sm = smooth_K(K_raw)
    # sensitivity to smoothing width
    K_sens = {}
    for sig in SIGMA_SENS:
        Ks = smooth_K(K_raw, sigma=sig)
        K_sens['%g' % sig] = {
            'K_smooth_at_report_tau': [float(Ks[i]) for i in TAU_REPORT_IDX],
            'ramp_fit': fit_slope(Ks, *RAMP_WINDOW),
        }
    # shuffled-spacing renewal null
    sh = _run_parallel_batches(_shuffle_batch_worker, (sp,), N_NULL)
    # i.i.d. exponential Poisson null
    po = _run_parallel_batches(_poisson_batch_worker, (N,), N_POIS)
    # GOE/GUE finite-N ensembles (cached by N)
    for kind in ('GOE', 'GUE'):
        key = (kind, N)
        if key not in mc_cache:
            mc_cache[key] = _run_parallel_batches(_rmt_batch_worker, (kind, N), N_ENS)
    mc_goe = mc_cache[('GOE', N)]
    mc_gue = mc_cache[('GUE', N)]
    # exact shuffled-spacing mean
    K_ren_exact = renewal_exact_K(sp)
    K_sh_mean = sh['Ksm'].mean(axis=0).astype(float)
    K_po_mean = po['Ksm'].mean(axis=0).astype(float)
    K_goe_mean = mc_goe['Ksm'].mean(axis=0).astype(float)
    K_gue_mean = mc_gue['Ksm'].mean(axis=0).astype(float)
    K_gue_theory = K_gue_asym(TAU)
    K_goe_theory = K_goe_asym(TAU)
    K_gue_fin = K_gue_finite_N(TAU[TAU_REPORT_IDX], N)
    # per-report-tau comparison table
    rep = []
    for j, idx in enumerate(TAU_REPORT_IDX):
        obs = float(K_sm[idx])
        shv = sh['Ksm'][:, idx].astype(float)
        gov = mc_goe['Ksm'][:, idx].astype(float)
        guv = mc_gue['Ksm'][:, idx].astype(float)
        rep.append({
            'tau': float(TAU[idx]),
            'K_raw': float(K_raw[idx]),
            'K_smooth': obs,
            'shuffle_mean': float(shv.mean()),
            'shuffle_std': float(shv.std(ddof=1)),
            'shuffle_q05': float(np.quantile(shv, 0.05)),
            'shuffle_q95': float(np.quantile(shv, 0.95)),
            'p_shuffle_ge_obs': float(np.mean(shv >= obs)),
            'z_shuffle': _safe_z(obs, shv),
            'poisson_exp_mean': float(po['Ksm'][:, idx].mean()),
            'poisson_exp_q05': float(np.quantile(po['Ksm'][:, idx], 0.05)),
            'poisson_exp_q95': float(np.quantile(po['Ksm'][:, idx], 0.95)),
            'poisson_exact_K': float(1.0 + 2.0 / (N * TAU[idx] ** 2)),
            'shuffle_exact_renewal': float(K_ren_exact[idx]),
            'GOE_mc_mean': float(gov.mean()),
            'GOE_mc_std': float(gov.std(ddof=1)),
            'GOE_mc_q05': float(np.quantile(gov, 0.05)),
            'GOE_mc_q95': float(np.quantile(gov, 0.95)),
            'p_GOE_ge_obs': float(np.mean(gov >= obs)),
            'z_GOE': _safe_z(obs, gov),
            'GUE_mc_mean': float(guv.mean()),
            'GUE_mc_std': float(guv.std(ddof=1)),
            'GUE_mc_q05': float(np.quantile(guv, 0.05)),
            'GUE_mc_q95': float(np.quantile(guv, 0.95)),
            'p_GUE_ge_obs': float(np.mean(guv >= obs)),
            'z_GUE': _safe_z(obs, guv),
            'GUE_asym': float(K_gue_theory[idx]),
            'GOE_asym': float(K_goe_theory[idx]),
            'GUE_finite_N_formula': float(K_gue_fin[j]),
        })
    # ramp fits
    fit_main = fit_slope(K_sm, *RAMP_WINDOW)
    fit_sens = {('%g-%g' % w): fit_slope(K_sm, w[0], w[1])
                 for w in RAMP_WINDOWS_SENS}
    sh_slopes = sh['slopes']
    goe_slopes = mc_goe['slopes']
    gue_slopes = mc_gue['slopes']
    b_obs = fit_main['slope']
    ramp_fit = dict(fit_main)
    ramp_fit.update({
        'slope_shuffle': _summary_dist(sh_slopes),
        'slope_poisson_exp': _summary_dist(po['slopes']),
        'slope_GOE_MC': _summary_dist(goe_slopes),
        'slope_GUE_MC': _summary_dist(gue_slopes),
        'slope_GUE_asym_smoothed': fit_slope(smooth_K(K_gue_theory), *RAMP_WINDOW)['slope'],
        'slope_GOE_asym_smoothed': fit_slope(smooth_K(K_goe_theory), *RAMP_WINDOW)['slope'],
        'slope_shuffle_exact_smoothed': fit_slope(smooth_K(K_ren_exact), *RAMP_WINDOW)['slope'],
        'p_shuffle_ge_obs': float(np.mean(sh_slopes >= b_obs)),
        'p_GOE_ge_obs': float(np.mean(goe_slopes >= b_obs)),
        'p_GUE_ge_obs': float(np.mean(gue_slopes >= b_obs)),
        'p_shuffle_le_obs': float(np.mean(sh_slopes <= b_obs)),
        'p_GOE_le_obs': float(np.mean(goe_slopes <= b_obs)),
        'p_GUE_le_obs': float(np.mean(gue_slopes <= b_obs)),
        'sensitivity_windows': fit_sens,
    })
    # plateau mean over [7,10]
    pl = (TAU >= PLATEAU_WINDOW[0]) & (TAU <= PLATEAU_WINDOW[1])
    plateau = {
        'window': list(PLATEAU_WINDOW),
        'K_smooth_mean': float(K_sm[pl].mean()),
        'shuffle_mean': float(sh['Ksm'][:, pl].mean()),
        'GOE_mc_mean': float(mc_goe['Ksm'][:, pl].mean()),
        'GUE_mc_mean': float(mc_gue['Ksm'][:, pl].mean()),
        'p_shuffle_ge_obs': float(np.mean(sh['Ksm'][:, pl].mean(axis=1) >= K_sm[pl].mean())),
        'p_GOE_ge_obs': float(np.mean(mc_goe['Ksm'][:, pl].mean(axis=1) >= K_sm[pl].mean())),
        'p_GUE_ge_obs': float(np.mean(mc_gue['Ksm'][:, pl].mean(axis=1) >= K_sm[pl].mean())),
    }
    # number variance
    nv_curve = [nv_sliding(u, L) for L in L_GRID]
    nv_rep = []
    for j, L in enumerate(L_REPORT):
        ind = nv_independent(u, L)
        shv = sh['nvs'][:, j]
        gov = mc_goe['nvs'][:, j]
        guv = mc_gue['nvs'][:, j]
        obs = float(nv_sliding(u, L))
        nv_rep.append({
            'L': float(L),
            'sigma2_sliding': obs,
            'sigma2_independent': ind['variance'] if ind else None,
            'independent_n_windows': ind['n_windows'] if ind else None,
            'ci95_low_independent': ind['ci95_low'] if ind else None,
            'ci95_high_independent': ind['ci95_high'] if ind else None,
            'poisson_theory': float(L),
            'GUE_sine_exact': float(sigma2_gue_exact(L)),
            'shuffle_mean': float(shv.mean()),
            'shuffle_q05': float(np.quantile(shv, 0.05)),
            'shuffle_q95': float(np.quantile(shv, 0.95)),
            'p_shuffle_ge_obs': float(np.mean(shv >= obs)),
            'GOE_mc_mean': float(gov.mean()),
            'GOE_mc_q05': float(np.quantile(gov, 0.05)),
            'GOE_mc_q95': float(np.quantile(gov, 0.95)),
            'p_GOE_ge_obs': float(np.mean(gov >= obs)),
            'GUE_mc_mean': float(guv.mean()),
            'GUE_mc_q05': float(np.quantile(guv, 0.05)),
            'GUE_mc_q95': float(np.quantile(guv, 0.95)),
            'p_GUE_ge_obs': float(np.mean(guv >= obs)),
        })
    # spacing completeness diagnostics
    diag = {
        'n_spacings': int(len(sp)),
        'spacing_mean': float(sp.mean()),
        'spacing_std': float(sp.std(ddof=1)),
        'min_spacing': float(sp.min()),
        'max_spacing': float(sp.max()),
        'n_spacings_gt_1.5': int(np.sum(sp > 1.5)),
        'n_spacings_gt_2.0': int(np.sum(sp > 2.0)),
        'GOE_mc_spacing_std_mean': float(mc_goe['sp_std'].mean()),
        'GOE_mc_n_gt2_q95': float(np.quantile(mc_goe['n_gt2'], 0.95)),
        'GOE_mc_n_gt15_q95': float(np.quantile(mc_goe['n_gt15'], 0.95)),
        'GUE_mc_spacing_std_mean': float(mc_gue['sp_std'].mean()),
        'GUE_mc_n_gt2_q95': float(np.quantile(mc_gue['n_gt2'], 0.95)),
        'GUE_mc_n_gt15_q95': float(np.quantile(mc_gue['n_gt15'], 0.95)),
    }
    elapsed = time.time() - t_start
    p('')
    p('  SET %s  (n=%d, source=%s)' % (label, N, source_desc))
    p('    unfolding: C=%.12f beta=%.12f raw_mean=%.12f; spacing std=%.6f,'
      ' min=%.6f, max=%.6f, #>1.5=%d, #>2=%d'
      % (unf['C'], unf['beta'], unf['raw_mean_spacing'],
         diag['spacing_std'], diag['min_spacing'], diag['max_spacing'],
         diag['n_spacings_gt_1.5'], diag['n_spacings_gt_2.0']))
    p('    GOE/GUE MC at N=%d: spacing std %.4f/%.4f; #sp>2 q95 %.1f/%.1f'
      % (N, diag['GOE_mc_spacing_std_mean'], diag['GUE_mc_spacing_std_mean'],
         diag['GOE_mc_n_gt2_q95'], diag['GUE_mc_n_gt2_q95']))
    p('    %-7s %10s %10s %10s %10s %10s %10s %10s %10s'
      % ('tau', 'K_raw', 'K_sm', 'shuf_mean', 'shuf_q05', 'shuf_q95',
         'GOE_mean', 'GUE_mean', 'GUE_asym'))
    for row in rep:
        p('    %-7.3f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f'
          % (row['tau'], row['K_raw'], row['K_smooth'],
             row['shuffle_mean'], row['shuffle_q05'], row['shuffle_q95'],
             row['GOE_mc_mean'], row['GUE_mc_mean'], row['GUE_asym']))
    p('    ramp fit [%.1f,%.1f]: slope=%.6f +/- %.6f (reg), R2=%.4f;'
      ' theory GUE=%.4f GOE=%.4f; shuffle mean=%.4f sd=%.4f;'
      ' GOE MC=%.4f+/-%.4f; GUE MC=%.4f+/-%.4f'
      % (RAMP_WINDOW[0], RAMP_WINDOW[1], fit_main['slope'],
         fit_main['se_regression'], fit_main['r2'],
         ramp_fit['slope_GUE_asym_smoothed'],
         ramp_fit['slope_GOE_asym_smoothed'],
         ramp_fit['slope_shuffle']['mean'], ramp_fit['slope_shuffle']['std'],
         ramp_fit['slope_GOE_MC']['mean'], ramp_fit['slope_GOE_MC']['std'],
         ramp_fit['slope_GUE_MC']['mean'], ramp_fit['slope_GUE_MC']['std']))
    p('      p(slope >= obs): shuffle=%.4f GOE=%.4f GUE=%.4f'
      % (ramp_fit['p_shuffle_ge_obs'], ramp_fit['p_GOE_ge_obs'],
         ramp_fit['p_GUE_ge_obs']))
    p('    plateau [7,10]: K_sm=%.4f; shuffle=%.4f GOE=%.4f GUE=%.4f'
      ' (p_shuf=%.4f p_GOE=%.4f p_GUE=%.4f)'
      % (plateau['K_smooth_mean'], plateau['shuffle_mean'],
         plateau['GOE_mc_mean'], plateau['GUE_mc_mean'],
         plateau['p_shuffle_ge_obs'], plateau['p_GOE_ge_obs'],
         plateau['p_GUE_ge_obs']))
    p('    number variance:')
    p('      %-5s %10s %10s %10s %10s %10s %10s %10s %10s'
      % ('L', 'obs', 'indep', 'CIlow', 'CIhigh', 'shuf', 'GOE', 'GUE', 'Pois'))
    for row in nv_rep:
        p('      %-5.1f %10.4f %10s %10s %10s %10.4f %10.4f %10.4f %10.4f'
          % (row['L'], row['sigma2_sliding'],
             '%.4f' % row['sigma2_independent'] if row['sigma2_independent'] is not None else 'na',
             '%.4f' % row['ci95_low_independent'] if row['ci95_low_independent'] is not None else 'na',
             '%.4f' % row['ci95_high_independent'] if row['ci95_high_independent'] is not None else 'na',
             row['shuffle_mean'], row['GOE_mc_mean'], row['GUE_mc_mean'],
             row['poisson_theory']))
    p('    runtime %.1f s.' % elapsed)

    return {
        'label': label,
        'n_heights': int(N),
        'heights': [float(x) for x in np.sort(np.asarray(heights, dtype=float))],
        'meta': meta,
        'source': source_desc,
        'unfolding': {
            'method': 'power',
            'formula': 'log(rank)=log C+beta log t (OLS); spacings=diff(C t^beta)/mean; u_1=1, u_{n+1}=u_n+s_n',
            'C': unf['C'], 'beta': unf['beta'],
            'raw_mean_spacing': unf['raw_mean_spacing'],
            'normalization_factor': unf['normalization_factor'],
            'spacings_mean': float(sp.mean()),
            'spacings': [float(x) for x in sp],
            'u_levels': [float(x) for x in u],
        },
        'spacing_diagnostics': diag,
        'sff': {
            'definition': 'K(tau)=(1/N)|sum_n exp(-i tau u_n)|^2; tau in [0,10]',
            'tau_step': TAU_STEP,
            'sigma_smooth': SIGMA_SMOOTH,
            'tau_report': TAU_REPORT,
            'K_raw_at_report_tau': [float(K_raw[i]) for i in TAU_REPORT_IDX],
            'K_smooth_at_report_tau': [float(K_sm[i]) for i in TAU_REPORT_IDX],
            'K_smooth_curve_tau': [float(TAU[i]) for i in TAU_COARSE_IDX],
            'K_smooth_curve': [float(K_sm[i]) for i in TAU_COARSE_IDX],
            'shuffle_mean_curve': [float(K_sh_mean[i]) for i in TAU_COARSE_IDX],
            'poisson_exp_mean_curve': [float(K_po_mean[i]) for i in TAU_COARSE_IDX],
            'GOE_mc_mean_curve': [float(K_goe_mean[i]) for i in TAU_COARSE_IDX],
            'GUE_mc_mean_curve': [float(K_gue_mean[i]) for i in TAU_COARSE_IDX],
            'GUE_asym_curve': [float(K_gue_theory[i]) for i in TAU_COARSE_IDX],
            'GOE_asym_curve': [float(K_goe_theory[i]) for i in TAU_COARSE_IDX],
            'shuffle_exact_renewal_at_report_tau': [float(K_ren_exact[i]) for i in TAU_REPORT_IDX],
            'shuffle_exact_renewal_curve': [float(K_ren_exact[i]) for i in TAU_COARSE_IDX],
            'report_table': rep,
            'smoothing_sensitivity': K_sens,
            'ramp_fit': ramp_fit,
            'plateau': plateau,
            'mc_ensemble_sizes': {'GOE': int(N_ENS), 'GUE': int(N_ENS),
                                   'shuffle': int(N_NULL),
                                   'poisson_exp': int(N_POIS)},
        },
        'number_variance': {
            'definition': 'Sigma^2(L)=Var(#{n: t<u_n<=t+L}) over sliding windows of step %.2f in [u_1,u_N-L]' % NV_DS,
            'L_grid': [float(x) for x in L_GRID],
            'sigma2_sliding_curve': [float(x) for x in nv_curve],
            'report_table': nv_rep,
        },
        'runtime_seconds': float(elapsed),
    }


def run_h4a():
    t_h4a = time.time()
    p('=' * 78)
    p('H4A: SFF linear ramp & number variance on unfolded Faure band heights')
    p('=' * 78)
    p('Inputs: %s, %s' % (os.path.basename(R34_JSON), os.path.basename(R32_JSON)))
    p('delta(W_no_run)=%.16f  delta(W_AC)=%.16f'
      % (DELTA_NO_RUN, DELTA_AC))
    p('Convention: K(tau)=(1/N)|sum_n exp(-i tau u_n)|^2; standard RMT',
      "variable tau'=tau/(2 pi).")
    p('Smoothing: Gaussian in tau, sigma=%.3f; ramp fit window [%.1f,%.1f].'
      % (SIGMA_SMOOTH, RAMP_WINDOW[0], RAMP_WINDOW[1]))

    # ---- 1. Round-34 reproduction of unfolding ----
    p('')
    p('[1] Round-34 input audit: reproduce stored power-law unfolding')
    audit_rows = []
    for key in ('W_no_run_atlas_T100_band', 'W_no_run_T150_band',
                 'W_no_run_T150_extended_Re0.20', 'W_AC_atlas_T100_band',
                 'W_AC_T100_band_N128'):
        s = R34['H4A']['sets'][key]
        unf = unfold_levels(s['heights'])
        st = s['methods']['power']['unfolding']
        sp34 = np.array(s['methods']['power']['spacing_stats']['spacings'])
        row = {
            'label': key, 'n': int(len(s['heights'])),
            'C_recomputed': unf['C'], 'C_round34': float(st['C']),
            'beta_recomputed': unf['beta'], 'beta_round34': float(st['beta']),
            'raw_mean_recomputed': unf['raw_mean_spacing'],
            'raw_mean_round34': float(st['raw_mean_spacing']),
            'max_abs_diff_C': abs(unf['C'] - float(st['C'])),
            'max_abs_diff_beta': abs(unf['beta'] - float(st['beta'])),
            'max_abs_diff_raw_mean': abs(unf['raw_mean_spacing'] - float(st['raw_mean_spacing'])),
            'max_abs_diff_spacings': float(np.max(np.abs(unf['spacings'] - sp34))),
        }
        audit_rows.append(row)
        p('  %-32s n=%-3d C=%.12f beta=%.12f raw_mean=%.12f |'
          ' maxdiff C=%.1e beta=%.1e raw_mean=%.1e spacings=%.1e'
          % (key, row['n'], row['C_recomputed'], row['beta_recomputed'],
             row['raw_mean_recomputed'],
             row['max_abs_diff_C'], row['max_abs_diff_beta'],
             row['max_abs_diff_raw_mean'], row['max_abs_diff_spacings']))

    # ---- 2. W_no_run extension ----
    p('')
    p('[2] W_no_run extension T=150 -> 300 (N=128 scan, N=160 cross-check)')
    ext = extend_norun_T300()

    # ---- 3. Build sets ----
    p('')
    p('[3] H4A sets')
    sets = []
    for key, meta in (
        ('W_AC_T100_band_N128',
         {'system': 'W_AC', 'band': 'leading Re in [0.25,0.828951]',
          'T': 100.1, 'note': 'Round-34 primary set (137 heights)'}),
        ('W_no_run_T300_extended_Re0.20',
         {'system': 'W_no_run', 'band': 'extended Re in [0.20,0.398073]',
          'T': 300.0, 'note': 'new T=300 extension merged with Round-34 roots'}),
        ('W_no_run_T300_band',
         {'system': 'W_no_run', 'band': 'leading Re in [0.25,0.398073]',
          'T': 300.0, 'note': 'new T=300 extension merged with Round-34 roots'}),
        ('W_no_run_T150_extended_Re0.20',
         {'system': 'W_no_run', 'band': 'extended Re in [0.20,0.398073]',
          'T': 150.0, 'note': 'Round-34 set (81 heights)'}),
        ('W_no_run_T150_band',
         {'system': 'W_no_run', 'band': 'leading Re in [0.25,0.398073]',
          'T': 150.0, 'note': 'Round-34 set (37 heights)'}),
        ('W_AC_atlas_T100_band',
         {'system': 'W_AC', 'band': 'leading Re in [0.25,0.828951]',
          'T': 100.0, 'note': 'Round-32 atlas (48 heights)'}),
        ('W_no_run_atlas_T100_band',
         {'system': 'W_no_run', 'band': 'leading Re in [0.25,0.398073]',
          'T': 100.0, 'note': 'Round-32 atlas (16 heights)'}),
    ):
        if key == 'W_no_run_T300_extended_Re0.20':
            heights = ext['extended_heights']
            src = 'round35 extension merged with round34 H4A.extension_norun.roots_stable'
        elif key == 'W_no_run_T300_band':
            heights = ext['band_heights']
            src = 'round35 extension merged with round34 H4A.extension_norun.roots_stable'
        else:
            heights = R34['H4A']['sets'][key]['heights']
            src = 'round34_faure_rmt.json H4A.sets.%s.heights' % key
        sets.append((key, heights, meta, src))
        p('  %-36s n=%-4d  %s' % (key, len(heights), src))

    # ---- 4. Analyse each set ----
    p('')
    p('[4] SFF, ensemble/null comparisons, ramp fit, number variance')
    mc_cache = {}
    sets_out = {}
    for key, heights, meta, src in sets:
        sets_out[key] = analyse_set(key, heights, meta, mc_cache, src)

    # ---- 5. Summary table ----
    p('')
    p('[5] H4A summary')
    p('  %-36s %5s %9s %9s %9s %9s %9s %9s'
      % ('set', 'n', 's_sm(1)', 's_sm(2)', 's_sm(4)', 'slope', 'NV(4)', 'NV(10)'))
    summary = []
    for key, _, _, _ in sets:
        r_ = sets_out[key]
        rep = {row['tau']: row for row in r_['sff']['report_table']}
        nvr = {row['L']: row for row in r_['number_variance']['report_table']}
        row = {
            'label': key, 'n_heights': r_['n_heights'],
            'K_smooth_1': rep[1.0]['K_smooth'],
            'K_smooth_2': rep[2.0]['K_smooth'],
            'K_smooth_4': rep[4.0]['K_smooth'],
            'ramp_slope': r_['sff']['ramp_fit']['slope'],
            'ramp_slope_se_reg': r_['sff']['ramp_fit']['se_regression'],
            'p_shuffle_ge_slope': r_['sff']['ramp_fit']['p_shuffle_ge_obs'],
            'p_GOE_ge_slope': r_['sff']['ramp_fit']['p_GOE_ge_obs'],
            'p_GUE_ge_slope': r_['sff']['ramp_fit']['p_GUE_ge_obs'],
            'nv_L4': nvr[4.0]['sigma2_sliding'],
            'nv_L10': nvr[10.0]['sigma2_sliding'],
            'spacing_std': r_['spacing_diagnostics']['spacing_std'],
            'n_spacings_gt2': r_['spacing_diagnostics']['n_spacings_gt_2.0'],
        }
        summary.append(row)
        p('  %-36s %5d %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f'
          % (key, row['n_heights'], row['K_smooth_1'], row['K_smooth_2'],
             row['K_smooth_4'], row['ramp_slope'], row['nv_L4'], row['nv_L10']))
    p('')
    p('  Theoretical GUE asymptotics (smoothed): K(1)=%.4f K(2)=%.4f K(4)=%.4f;'
      ' ramp slope=%.4f; NV(4)=%.4f NV(10)=%.4f'
      % (float(smooth_K(K_gue_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(1.0)]]),
         float(smooth_K(K_gue_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(2.0)]]),
         float(smooth_K(K_gue_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(4.0)]]),
         float(fit_slope(smooth_K(K_gue_asym(TAU)), *RAMP_WINDOW)['slope']),
         sigma2_gue_exact(4.0), sigma2_gue_exact(10.0)))
    p('  Theoretical GOE asymptotics (smoothed): K(1)=%.4f K(2)=%.4f K(4)=%.4f;'
      ' ramp slope=%.4f'
      % (float(smooth_K(K_goe_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(1.0)]]),
         float(smooth_K(K_goe_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(2.0)]]),
         float(smooth_K(K_goe_asym(TAU))[TAU_REPORT_IDX[TAU_REPORT.index(4.0)]]),
         float(fit_slope(smooth_K(K_goe_asym(TAU)), *RAMP_WINDOW)['slope'])))
    p('  H4A runtime %.1f s.' % (time.time() - t_h4a))

    return {
        'definition': {
            'leading_band': 'sigma0=0.25 <= Re(s) <= delta(W), 0 < Im(s) <= T',
            'sigma0': SIGMA0,
            'delta_W_no_run': DELTA_NO_RUN,
            'delta_W_AC': DELTA_AC,
            'unfolding': 'power law log(rank)=log C+beta log t; mean spacing normalised to 1',
            'SFF': 'K(tau)=(1/N)|sum_n exp(-i tau u_n)|^2, tau in [0,10]',
            'smoothing': 'Gaussian in tau, sigma=%.3f, even extension' % SIGMA_SMOOTH,
            'ramp_window': list(RAMP_WINDOW),
            'number_variance': 'Var(#{n: t<u_n<=t+L}) over sliding windows step %.2f' % NV_DS,
            'nulls': ['shuffled_spacing_renewal', 'poisson_exponential', 'GOE_MC', 'GUE_MC'],
            'seed': SEED,
        },
        'round34_reproduction': audit_rows,
        'extension_norun_T300': ext,
        'sets': sets_out,
        'summary': summary,
    }


# ===========================================================================
# H4B: affine gap at p=23
# ===========================================================================
def _affine_newton_worker(args):
    seed, p_, N, tA, tC = args
    try:
        op = r33.AffineOp(N, p_, tA, tC)
        s, lam, it = r33.newton_affine(
            seed, op, k=6, maxiter=30, tol=1e-11, h=1e-5, maxstep=0.05,
            bounds=(-0.05, 0.45, 12.0))
        return (complex(seed), complex(s),
                (float(abs(lam - 1.0)) if lam is not None else None), int(it))
    except Exception:
        return (complex(seed), None, None, 0)


def run_h4b():
    t_h4b = time.time()
    p('')
    p('=' * 78)
    p('H4B: affine SL2(Z) semidirect Z^2 super-approximation gap at p=%d' % P23)
    p('=' * 78)
    v0 = np.array(r33.V0_NULL, dtype=np.int64)
    tA_null = tuple(int(z) for z in ((r33.MA - np.eye(2, dtype=np.int64)) @ v0))
    tC_null = tuple(int(z) for z in ((r33.MC - np.eye(2, dtype=np.int64)) @ v0))
    p('Main lift t_A=%s t_C=%s; coboundary null v0=%s -> t_A_null=%s t_C_null=%s'
      % (r33.TA, r33.TC, r33.V0_NULL, tA_null, tC_null))

    # ---- exact algebra ----
    fp_main = r33.common_fixed_points(P23, [(r33.MA, r33.TA), (r33.MC, r33.TC)])
    fp_main3 = r33.common_fixed_points(P23, [(r33.MA, r33.TA),
                                             (r33.MB, r33.TB),
                                             (r33.MC, r33.TC)])
    fp_null = r33.common_fixed_points(P23, [(r33.MA, tA_null),
                                            (r33.MC, tC_null)])
    orb = r33.orbit_data(P23, r33.TA, r33.TC)
    single, reach = r33.verify_single_orbit(orb)
    tws_main = [tuple(int(z % P23) for z in r33.block_translation(m, n, r33.TA, r33.TC))
                 for (m, n) in r33.BLOCKS]
    tws_null = [tuple(int(z % P23) for z in r33.block_translation(m, n, tA_null, tC_null))
                 for (m, n) in r33.BLOCKS]
    rk_main = r33.vector_rank_mod_p(tws_main, P23)
    rk_null = r33.vector_rank_mod_p(tws_null, P23)
    p('  main fixed points (A,C): %s; (A,B,C): %s' % (fp_main, fp_main3))
    p('  null fixed point: %s (= -v0 mod p %s); |V_p\\{0}|=%d; single orbit=%s (%d/%d)'
      % (fp_null, [int(-v0[0] % P23), int(-v0[1] % P23)], orb['d'], single, reach, orb['d']))
    p('  span(t_w main)=F_p^2 rank %d; span(t_w null) rank %d' % (rk_main, rk_null))
    p('  t_w main: %s' % tws_main)
    p('  t_w null: %s' % tws_null)

    # ---- discovery scan N=8 ----
    p('')
    p('  Discovery at N=%d: Re in [%.2f,%.2f] step %.2f (%d), Im in [%.2f,%.2f]'
      ' step %.2f (%d), %d points, k=%d, ncv=%d, tol=%.0e, threshold %.2f'
      % (N_DISC, DISC_RE[0], DISC_RE[-1], DISC_RE[1] - DISC_RE[0], len(DISC_RE),
         DISC_IM[0], DISC_IM[-1], DISC_IM[1] - DISC_IM[0], len(DISC_IM),
         len(DISC_RE) * len(DISC_IM), SCAN_K, SCAN_NCV, SCAN_TOL, DISC_THRESH))
    jobs = [(P23, N_DISC, float(r_), [float(x) for x in DISC_IM],
             SCAN_K, SCAN_NCV, SCAN_TOL) for r_ in DISC_RE]
    with Pool(N_WORKERS) as pool:
        res_rows = pool.map(r33._scan_row, jobs, chunksize=1)
    res_rows.sort(key=lambda t: t[0])
    G = np.array([r_[1] for r_ in res_rows], dtype=float)
    n_nan = int(np.sum(~np.isfinite(G)))
    mins = r33.grid_local_minima(G, DISC_RE, DISC_IM, DISC_THRESH)
    seeds = []
    for (r_, i_, v) in mins:
        z = complex(r_, i_)
        if not any(abs(z - u) < 1e-6 for u in seeds):
            seeds.append(z)
    p('  scan: %d points, %d NaN, %d local minima, %d unique seeds (%.1f s)'
      % (G.size, n_nan, len(mins), len(seeds), time.time() - t_h4b))
    roots8 = r33.seeds_to_roots(P23, seeds, N=N_DISC, k=6, maxiter=20, tol=1e-9)
    p('  N=%d Newton on seeds: %d unique roots' % (N_DISC, len(roots8)))
    p('  Top N=%d roots by Re:' % N_DISC)
    for zi, z in enumerate(roots8[:6]):
        p('    N8#%d  Re=%.9f  Im=%.9f' % (zi + 1, z.real, z.imag))

    # ---- refinement at N=24,32,40 ----
    top = roots8[:TOP_K_REFINE]
    p('')
    p('  Independent refinement of top %d N=%d roots at N in %s'
      % (len(top), N_DISC, list(N_LIST)))
    ref_jobs = [(z8, P23, N, r33.TA, r33.TC) for z8 in top for N in N_LIST]
    with Pool(min(len(ref_jobs), N_WORKERS)) as pool:
        ref_out = pool.map(_affine_newton_worker, ref_jobs, chunksize=1)
    cand_rows = []
    for ci, z8 in enumerate(top):
        rec = {}
        for j, N in enumerate(N_LIST):
            seed, s, resid, it = ref_out[ci * len(N_LIST) + j]
            rec[int(N)] = {
                's': [float(s.real), float(s.imag)] if s is not None else None,
                'residual': resid, 'iters': it,
            }
        ok = all(rec[int(N)]['s'] is not None for N in N_LIST)
        final_res = {}
        if ok:
            for N in N_LIST:
                op = r33.AffineOp(int(N), P23, r33.TA, r33.TC)
                vals = r33.top_vals(op, complex(*rec[int(N)]['s']), k=6, tol=1e-12)
                final_res[str(N)] = float(np.min(np.abs(1.0 - vals))) if len(vals) else None
            z24 = complex(*rec[24]['s'])
            z32 = complex(*rec[32]['s'])
            z40 = complex(*rec[40]['s'])
            d24_32 = float(abs(z24 - z32))
            d32_40 = float(abs(z32 - z40))
            resmax = float(max(rec[int(N)]['residual'] for N in N_LIST))
            final_res_max = float(max(final_res.values()))
        else:
            d24_32 = d32_40 = resmax = final_res_max = None
        accepted = bool(ok and resmax is not None and resmax <= RES_TOL
                         and final_res_max is not None and final_res_max <= RES_TOL
                         and d32_40 is not None and d32_40 < STAB_TOL)
        row = {
            'rank_at_N8': ci + 1,
            'N8': [float(z8.real), float(z8.imag)],
            'N24': rec[24]['s'], 'N32': rec[32]['s'], 'N40': rec[40]['s'],
            'residuals_newton': {str(N): rec[int(N)]['residual'] for N in N_LIST},
            'residuals_direct_at_final_s': final_res,
            'iters': {str(N): rec[int(N)]['iters'] for N in N_LIST},
            'd24_32': d24_32, 'd32_40': d32_40,
            'accepted': accepted,
            'sigma1_re': rec[40]['s'][0] if ok else None,
            'sigma1_im': rec[40]['s'][1] if ok else None,
            'Delta_p_aff': (float(DELTA_NO_RUN - rec[40]['s'][0]) if ok else None),
        }
        cand_rows.append(row)
    accepted_rows = sorted([r_ for r_ in cand_rows if r_['accepted']],
                            key=lambda r_: -r_['sigma1_re'])
    winner = accepted_rows[0] if accepted_rows else None
    p('  %-4s %-18s %-18s %-14s %-11s %-11s %-11s %-4s'
      % ('rank', 'Re(sigma1)', 'Im(sigma1)', 'Delta_p_aff', '|s32-s40|',
         'max res', 'direct res', 'acc'))
    for r_ in cand_rows:
        if r_['sigma1_re'] is None:
            p('  %-4d FAILED' % r_['rank_at_N8'])
        else:
            fres_vals = [v for v in r_['residuals_direct_at_final_s'].values()
                          if v is not None]
            nres_vals = [v for v in r_['residuals_newton'].values()
                          if v is not None]
            p('  %-4d %+16.12f %+16.12f %14.9f %11.3e %11.3e %11.3e %-4s'
              % (r_['rank_at_N8'], r_['sigma1_re'], r_['sigma1_im'],
                 r_['Delta_p_aff'], r_['d32_40'],
                 max(nres_vals) if nres_vals else float('nan'),
                 max(fres_vals) if fres_vals else float('nan'),
                 'YES' if r_['accepted'] else 'no'))
    if winner is not None:
        p('  WINNER p=%d: sigma1^aff=%.12f%+.12fj  Delta_%d^aff=%.12f'
          % (P23, winner['sigma1_re'], winner['sigma1_im'], P23,
             winner['Delta_p_aff']))
        p('    |s32-s40|=%.3e  max Newton residual=%.3e  max direct residual=%.3e'
          % (winner['d32_40'], max(winner['residuals_newton'].values()),
             max(winner['residuals_direct_at_final_s'].values())))
        p('    N24=%s' % (winner['N24'],))
        p('    N32=%s' % (winner['N32'],))
        p('    N40=%s' % (winner['N40'],))
    else:
        p('  WINNER p=%d: NONE ACCEPTED' % P23)
    n_bigger_rejected = sum(
        1 for r_ in cand_rows
        if (not r_['accepted']) and r_['sigma1_re'] is not None
        and winner is not None and r_['sigma1_re'] > winner['sigma1_re'])
    p('  candidates with Re>winner rejected: %d' % n_bigger_rejected)

    # ---- coboundary null control ----
    p('')
    p('  Coboundary null control at p=%d, N in %s:' % (P23, list(N_LIST)))
    delta_N = {int(N): r33.delta_no_run_N(N) for N in N_LIST}
    for N in N_LIST:
        p('    delta(W_no_run, N=%d) = %.16f' % (N, delta_N[int(N)]))
    null_jobs = [(complex(delta_N[int(N)], 0.0), P23, N, tA_null, tC_null)
                  for N in N_LIST]
    with Pool(min(len(null_jobs), N_WORKERS)) as pool:
        null_out = pool.map(_affine_newton_worker, null_jobs, chunksize=1)
    null_rows = []
    p('    %-3s %-3s %-18s %-18s %-12s %-12s %-12s'
      % ('p', 'N', 's_null Re', 's_null Im', '|s_null-delta|',
         '|lam-1| at delta', 'Delta_null'))
    for N, (seed, s, resid, it) in zip(N_LIST, null_out):
        dN = delta_N[int(N)]
        op = r33.AffineOp(int(N), P23, tA_null, tC_null)
        vals = r33.top_vals(op, dN, k=4, tol=1e-12)
        minres = float(np.min(np.abs(1.0 - vals))) if len(vals) else float('nan')
        if s is not None:
            Delta_null = float(dN - s.real)
            s_re, s_im = float(s.real), float(s.imag)
            abs_s = float(abs(s - dN))
        else:
            Delta_null = None
            s_re = s_im = abs_s = None
        if s is not None:
            p('    %-3d %-3d %+16.12f %+16.12f %12.3e %12.3e %12.3e'
              % (P23, N, s_re, s_im, abs_s, minres, Delta_null))
        else:
            p('    %-3d %-3d NEWTON FAILED (minres=%.3e)' % (P23, N, minres))
        null_rows.append({
            'p': P23, 'N': int(N), 'delta_N': dN,
            's_null': [s_re, s_im],
            'abs_s_minus_delta': abs_s,
            'min_abs_lambda_minus_1_at_delta': minres,
            'Delta_null': Delta_null,
            'newton_residual': resid,
            'iters': it,
        })
    max_abs_null = max(abs(r_['Delta_null']) for r_ in null_rows
                        if r_['Delta_null'] is not None)
    max_minres = max(r_['min_abs_lambda_minus_1_at_delta'] for r_ in null_rows)
    p('    => null control: max |Delta_null| = %.3e, max |lambda-1| at delta = %.3e'
      % (max_abs_null, max_minres))
    p('       PASS (<1e-10): %s'
      % (max_abs_null < 1e-10 and max_minres < 1e-10))

    # ---- linear lift check ----
    dN40 = delta_N[40]
    op_lin = r33.AffineOp(40, P23, (0, 0), (0, 0))
    vals_lin = r33.top_vals(op_lin, dN40, k=4, tol=1e-12)
    minres_lin = float(np.min(np.abs(1.0 - vals_lin))) if len(vals_lin) else float('nan')
    fp_lin = r33.common_fixed_points(P23, [(r33.MA, (0, 0)), (r33.MC, (0, 0))])
    p('  linear lift t=0 p=%d N=40: min|1-lambda| at delta_N = %.3e; fixed points %s'
      % (P23, minres_lin, fp_lin))

    # ---- full p table 5..23 ----
    gaps = {}
    for pv in (5, 7, 11, 13, 17, 19):
        g = R34['H4B']['summary_table'][str(pv)]
        gaps[pv] = dict(g)
        gaps[pv]['source'] = 'round34_faure_rmt.json H4B.summary_table'
    if winner is not None:
        gaps[P23] = {
            'p': P23, 'source': 'this work (round35)',
            'sigma1_re': winner['sigma1_re'],
            'sigma1_im': winner['sigma1_im'],
            'Delta_p_aff': winner['Delta_p_aff'],
            'Delta_over_delta': winner['Delta_p_aff'] / DELTA_NO_RUN,
            'd32_40': winner['d32_40'],
            'max_residual': float(max(winner['residuals_direct_at_final_s'].values())),
            'accepted': winner['accepted'],
        }
    delta_vals = [gaps[pv]['Delta_p_aff'] for pv in (5, 7, 11, 13, 17, 19, 23) if pv in gaps]
    min_delta = min(delta_vals)
    min_p = [pv for pv in (5, 7, 11, 13, 17, 19, 23)
             if pv in gaps and abs(gaps[pv]['Delta_p_aff'] - min_delta) < 1e-15][0]
    p('')
    p('  Full affine gap table p in {5,7,11,13,17,19,23}:')
    p('    %-3s %-18s %-18s %-14s %-12s %-12s'
      % ('p', 'Re(sigma1)', 'Im(sigma1)', 'Delta_p^aff', 'Delta/delta', '|s32-s40|'))
    for pv in (5, 7, 11, 13, 17, 19, 23):
        if pv in gaps:
            g = gaps[pv]
            p('    %-3d %+16.12f %+16.12f %14.12f %12.9f %12.3e'
              % (pv, g['sigma1_re'], g['sigma1_im'], g['Delta_p_aff'],
                 g['Delta_over_delta'], g['d32_40']))
    p('  min Delta_p^aff = %.12f at p=%d; all positive: %s'
      % (min_delta, min_p, all(x > 0 for x in delta_vals)))
    p('  H4B runtime %.1f s.' % (time.time() - t_h4b))

    return {
        'p': P23,
        'exact_algebra': {
            'common_fixed_points': {
                'main_AC': [list(z) for z in fp_main],
                'main_ABC': [list(z) for z in fp_main3],
                'null_AC': [list(z) for z in fp_null],
                'minus_v0_mod_p': [int(-v0[0] % P23), int(-v0[1] % P23)],
            },
            'orbit': {'size': int(orb['d']), 'single_orbit': bool(single),
                      'reachable': int(reach),
                      'span_rank_main': int(rk_main),
                      'span_rank_null': int(rk_null)},
            'tws_main': [list(z) for z in tws_main],
            'tws_null': [list(z) for z in tws_null],
        },
        'discovery': {
            'N_disc': N_DISC,
            'Re': [float(DISC_RE[0]), float(DISC_RE[-1]),
                   float(DISC_RE[1] - DISC_RE[0])],
            'Im': [float(DISC_IM[0]), float(DISC_IM[-1]),
                   float(DISC_IM[1] - DISC_IM[0])],
            'n_scan_points': int(G.size), 'scan_nan': n_nan,
            'n_local_minima': int(len(mins)),
            'n_seeds': int(len(seeds)),
            'n_unique_roots_N8': int(len(roots8)),
            'all_roots_N8': [[float(z.real), float(z.imag)] for z in roots8],
            'top6_roots_N8': [[float(z.real), float(z.imag)] for z in roots8[:6]],
        },
        'refined_candidates': cand_rows,
        'winner': winner,
        'sigma1_aff': winner['sigma1_re'] if winner else None,
        'sigma1_aff_im': winner['sigma1_im'] if winner else None,
        'Delta_p_aff': winner['Delta_p_aff'] if winner else None,
        'Delta_over_delta': (winner['Delta_p_aff'] / DELTA_NO_RUN) if winner else None,
        'n_candidates_with_Re_gt_winner_rejected': int(n_bigger_rejected),
        'null_control': {
            'v0': list(r33.V0_NULL),
            'tA_null': list(tA_null), 'tC_null': list(tC_null),
            'delta_N': {str(N): delta_N[int(N)] for N in N_LIST},
            'rows': null_rows,
            'max_abs_Delta_null': float(max_abs_null),
            'max_minres_at_delta': float(max_minres),
            'pass_lt_1e_10': bool(max_abs_null < 1e-10 and max_minres < 1e-10),
        },
        'linear_lift_check': {
            'p': P23, 'N': 40,
            'min_abs_lambda_minus_1': minres_lin,
            'common_fixed_points': [list(z) for z in fp_lin],
        },
        'summary_table_all_p': {str(pv): gaps[pv] for pv in (5, 7, 11, 13, 17, 19, 23)
                                 if pv in gaps},
        'min_Delta_p_aff': float(min_delta),
        'min_Delta_p': int(min_p),
        'all_positive': bool(all(x > 0 for x in delta_vals)),
        'runtime_seconds': float(time.time() - t_h4b),
    }


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    results = {
        'script': 'pythagorean_zeta_round35_sff_affine.py',
        'date': '2027-01-01',
        'python': platform.python_version(),
        'numpy': np.__version__,
        'cpus': os.cpu_count(),
        'workers': N_WORKERS,
        'inputs': {
            'round34_faure_rmt_json': 'round34_faure_rmt.json',
            'round32_phase_weyl_json': 'round32_phase_weyl.json',
            'round33_affine_faure_json': 'round33_affine_faure.json',
            'modules': ['pythagorean_zeta_round32_phase_weyl.py',
                         'pythagorean_zeta_round33_affine_faure.py'],
        },
        'settings': {
            'SIGMA0': SIGMA0, 'T_EXT_OLD': T_EXT_OLD, 'T_EXT_NEW': T_EXT_NEW,
            'N_NORUN_SCAN': N_NORUN_SCAN, 'N_NORUN_STAB': N_NORUN_STAB,
            'NORUN_THRESH': NORUN_THRESH, 'NORUN_RES_TOL': NORUN_RES_TOL,
            'NORUN_STAB_TOL': NORUN_STAB_TOL,
            'TAU_MAX': TAU_MAX, 'N_TAU': N_TAU, 'TAU_STEP': TAU_STEP,
            'SIGMA_SMOOTH': SIGMA_SMOOTH, 'SIGMA_SENS': list(SIGMA_SENS),
            'RAMP_WINDOW': list(RAMP_WINDOW),
            'PLATEAU_WINDOW': list(PLATEAU_WINDOW),
            'L_REPORT': list(L_REPORT), 'NV_DS': NV_DS,
            'N_NULL': N_NULL, 'N_POIS': N_POIS, 'N_ENS': N_ENS,
            'SEED': SEED,
            'P23': P23, 'N_DISC': N_DISC, 'N_LIST': list(N_LIST),
            'RES_TOL': RES_TOL, 'STAB_TOL': STAB_TOL,
            'TOP_K_REFINE': TOP_K_REFINE,
            'DISC_RE': [float(DISC_RE[0]), float(DISC_RE[-1]),
                         float(DISC_RE[1] - DISC_RE[0])],
            'DISC_IM': [float(DISC_IM[0]), float(DISC_IM[-1]),
                         float(DISC_IM[1] - DISC_IM[0])],
            'DISC_THRESH': DISC_THRESH, 'SCAN_K': SCAN_K,
            'SCAN_NCV': SCAN_NCV, 'SCAN_TOL': SCAN_TOL,
            'DELTA_NO_RUN': DELTA_NO_RUN, 'DELTA_AC': DELTA_AC,
            'POISSON_R_EXACT': 2.0 * math.log(2.0) - 1.0,
            'GOE_R_REF': 0.5307, 'GUE_R_REF': 0.5996,
        },
    }
    results['H4A'] = run_h4a()
    results['H4B'] = run_h4b()

    # verdicts
    sets = results['H4A']['sets']
    wac = sets['W_AC_T100_band_N128']
    nor_ext = sets['W_no_run_T300_extended_Re0.20']
    nor_band = sets['W_no_run_T300_band']
    h4b = results['H4B']
    verdicts = {
        'H4A_W_AC_n': wac['n_heights'],
        'H4A_W_no_run_T300_band_n': nor_band['n_heights'],
        'H4A_W_no_run_T300_extended_n': nor_ext['n_heights'],
        'H4A_W_AC_at_least_120_levels': bool(wac['n_heights'] >= 120),
        'H4A_W_no_run_extended_at_least_120_levels': bool(nor_ext['n_heights'] >= 120),
        'H4A_W_no_run_band_at_least_120_levels': bool(nor_band['n_heights'] >= 120),
        'H4A_W_AC_ramp_slope': wac['sff']['ramp_fit']['slope'],
        'H4A_W_AC_p_shuffle_ge_slope': wac['sff']['ramp_fit']['p_shuffle_ge_obs'],
        'H4A_W_AC_p_GOE_ge_slope': wac['sff']['ramp_fit']['p_GOE_ge_obs'],
        'H4A_W_AC_p_GUE_ge_slope': wac['sff']['ramp_fit']['p_GUE_ge_obs'],
        'H4A_W_no_run_ext_ramp_slope': nor_ext['sff']['ramp_fit']['slope'],
        'H4A_W_no_run_ext_p_shuffle_ge_slope': nor_ext['sff']['ramp_fit']['p_shuffle_ge_obs'],
        'H4A_W_no_run_ext_p_GOE_ge_slope': nor_ext['sff']['ramp_fit']['p_GOE_ge_obs'],
        'H4A_W_no_run_ext_p_GUE_ge_slope': nor_ext['sff']['ramp_fit']['p_GUE_ge_obs'],
        'H4A_W_AC_nv_L10': [row for row in wac['number_variance']['report_table']
                              if row['L'] == 10.0][0]['sigma2_sliding'],
        'H4A_W_no_run_ext_nv_L10': [row for row in nor_ext['number_variance']['report_table']
                                     if row['L'] == 10.0][0]['sigma2_sliding'],
        'H4B_p23_Delta': h4b['Delta_p_aff'],
        'H4B_p23_d32_40': h4b['winner']['d32_40'] if h4b['winner'] else None,
        'H4B_p23_all_N_accepted': bool(h4b['winner'] and h4b['winner']['accepted']),
        'H4B_p23_positive': bool(h4b['Delta_p_aff'] is not None and h4b['Delta_p_aff'] > 0),
        'H4B_null_control_pass': h4b['null_control']['pass_lt_1e_10'],
        'H4B_null_max_abs_Delta': h4b['null_control']['max_abs_Delta_null'],
        'H4B_null_max_minres': h4b['null_control']['max_minres_at_delta'],
        'H4B_all_gaps_positive_p5_to_23': h4b['all_positive'],
        'H4B_min_Delta_p_aff_p5_to_23': h4b['min_Delta_p_aff'],
        'H4B_min_Delta_p': h4b['min_Delta_p'],
    }
    for k, v in verdicts.items():
        p('VERDICT %-46s %s' % (k, v))
    results['verdicts'] = verdicts
    results['runtime_seconds'] = float(time.time() - T0)

    p('')
    p('Total runtime: %.1f s.' % results['runtime_seconds'])
    out_json = os.path.join(HERE, 'round35_sff_affine.json')
    with open(out_json, 'w') as fh:
        json.dump(results, fh, indent=1, allow_nan=False)
    p('Wrote %s' % out_json)
    p('=' * 78)


if __name__ == '__main__':
    main()
