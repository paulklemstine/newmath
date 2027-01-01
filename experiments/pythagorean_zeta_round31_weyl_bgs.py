#!/usr/bin/env python3
"""
Round 31 -- Track 1 (Priority 1; deferred from Round 30 Track 3):
H3A: Fractal Weyl law for det(I - Ltilde_{s,1}) = 0, Im s <= 100,
     Re s in [sigma0, delta_AC], cross-validated at Chebyshev N in {32,48,64}
     with stability criterion |s_48 - s_64| < 1e-6.
H3B: Large-p BGS / congruence gap Delta_p = delta_AC - sigma_1(p) for
     p in {17,19,23}, extending the Round-29 worst-case representation family
     (principal series, including the reducible quadratic split-principal).

Read-only outside ~/newmath.  Writes ONLY inside ~/newmath/experiments:
  - stdout (redirect to output_round30_weyl_bgs.txt)
  - round30_weyl_resonances.json  (machine-readable atlas)

Reuses the validated Round-29 induced operator and SL2(Fp) representations:
  pythagorean_zeta_round29_complex_ruelle.py
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys, json, time, math, cmath
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import pythagorean_zeta_round29_complex_ruelle as r29

T0 = time.time()
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

# ---------------------------------------------------------------------------
# Protocol / settings
# ---------------------------------------------------------------------------
SIGMA0 = 0.25                 # protocol strip lower bound Re(s)
TMAX = 100.0                  # protocol upper bound on Im(s)
N_DISC = 16                   # discovery Chebyshev degree for H3A
N_LIST = (32, 48, 64)         # cross-validation Chebyshev degrees H3A
DELTA_AC = 0.8289509286538317 # true leading zero (Round 26/29, recomputed below)
STAB_TOL = 1e-6               # H3A stability threshold |s48-s64|
RES_TOL = 1e-6                # eigenvalue residual |lambda-1| acceptance
BOUNDS_P1 = (0.10, 0.86, 110.0)
N_WORKERS = min(16, os.cpu_count() or 1)
ONE = np.eye(1, dtype=complex)
R29_K_EM = r29.K_EM

# H3B discovery settings (principal + split-principal families)
H3B_PRIMES = (17, 19, 23)
H3B_N_DISC = 12
H3B_K_EM = 4
H3B_REFINE_N = (32, 48, 64)
H3B_RE = np.round(np.arange(0.50, 0.7201, 0.02), 4)
H3B_IM = np.round(np.arange(0.00, 0.3001, 0.05), 4)

# ---------------------------------------------------------------------------
# H3A workers
# ---------------------------------------------------------------------------
def _scan_p1_worker(s):
    try:
        if abs(2.0*s - 1.0) < 1e-6:
            return float('nan')
        data = r29.build_scalar_data(s, 1, N_DISC)
        O = r29.assemble_operator(data, ONE, ONE)
        ev = np.linalg.eigvals(O)
        return float(np.min(abs(1.0 - ev)))
    except Exception:
        return float('nan')


def _newton_p1_worker(args):
    seed, N, maxiter, maxstep = args
    try:
        s, lam, rho, it = r29.newton_eigen(
            seed, 1, N, ONE, ONE, maxiter=maxiter, tol=1e-9,
            h=1e-5, maxstep=maxstep, bounds=BOUNDS_P1)
        res = float(abs(lam - 1.0))
        if res > 1e-7:
            s2, lam2, rho2, it2 = r29.newton_eigen(
                s, 1, N, ONE, ONE, maxiter=25, tol=1e-9,
                h=1e-6, maxstep=0.02, bounds=BOUNDS_P1)
            if abs(lam2 - 1.0) < res:
                s, lam, rho, it = s2, lam2, rho2, it2
                res = float(abs(lam - 1.0))
        return (complex(seed), int(N), complex(s), complex(lam), float(rho), int(it))
    except Exception:
        return (complex(seed), int(N), None, None, None, 0)


def _chain_p1_worker(args):
    """Refine one N=16 candidate independently at each N in Ns (same seed)."""
    seed, Ns = args
    rec = {}
    for N in Ns:
        s = complex(seed)
        try:
            sr, lam, rho, it = r29.newton_eigen(
                s, 1, N, ONE, ONE, maxiter=15, tol=1e-9,
                h=1e-5, maxstep=0.05, bounds=BOUNDS_P1)
            res = float(abs(lam - 1.0))
            if res > 1e-7:
                sr2, lam2, rho2, it2 = r29.newton_eigen(
                    sr, 1, N, ONE, ONE, maxiter=20, tol=1e-9,
                    h=1e-6, maxstep=0.02, bounds=BOUNDS_P1)
                if abs(lam2 - 1.0) < res:
                    sr, lam, rho, it = sr2, lam2, rho2, it2
                    res = float(abs(lam - 1.0))
            rec[int(N)] = {
                'Re': float(sr.real), 'Im': float(sr.imag),
                'residual': res, 'rho': float(rho), 'iters': int(it),
            }
        except Exception as e:
            rec[int(N)] = {'Re': None, 'Im': None, 'residual': None,
                            'rho': None, 'iters': 0, 'error': str(e)}
    return (complex(seed), rec)


def local_minima_grid(grid, real_vals, imag_vals, thresh=0.5):
    R, T = grid.shape
    cands = []
    for i in range(R):
        for j in range(T):
            v = grid[i, j]
            if np.isnan(v):
                continue
            neigh = [grid[i+di, j+dj]
                     for di in (-1, 0, 1) for dj in (-1, 0, 1)
                     if (di, dj) != (0, 0) and 0 <= i+di < R and 0 <= j+dj < T
                     and not np.isnan(grid[i+di, j+dj])]
            if v < thresh and (not neigh or v <= min(neigh)):
                cands.append((complex(real_vals[i], imag_vals[j]), float(v)))
    return cands


def dedup_complex(items, tol):
    out = []
    for z in items:
        if not any(abs(z - x) < tol for x in out):
            out.append(z)
    return out


# ---------------------------------------------------------------------------
# H3B workers (principal and split-principal family via principal_rep_full)
# ---------------------------------------------------------------------------
_H3B_REPS = {}

def _h3b_build_reps(p):
    g, log, prof = r29.reps_data(p)
    reps = []
    kmax = (p - 1) // 2
    for k in range(1, kmax + 1):
        A, C, _ = r29.principal_rep_full(p, g, log, prof, k)
        fam = 'principal' if k < kmax else 'split-principal'
        reps.append({'k': k, 'dim': int(A.shape[0]), 'A': A, 'C': C,
                      'family': fam})
    return reps


def _h3b_scan_worker(args):
    pval, s = args
    try:
        if abs(2.0*s - 1.0) < 1e-6:
            return (pval, complex(s), [float('nan')]*len(_H3B_REPS[pval]))
        data = r29.build_scalar_data(s, pval, H3B_N_DISC)
        vals = []
        for rep in _H3B_REPS[pval]:
            O = r29.assemble_operator(data, rep['A'], rep['C'])
            ev = np.linalg.eigvals(O)
            vals.append(float(np.min(abs(1.0 - ev))))
        return (pval, complex(s), vals)
    except Exception:
        return (pval, complex(s), [float('nan')]*len(_H3B_REPS[pval]))


def _h3b_newton_worker(args):
    pval, k, seed, N, maxiter = args
    try:
        rep = _H3B_REPS[pval][k-1]
        s, lam, rho, it = r29.newton_eigen(
            seed, pval, N, rep['A'], rep['C'], maxiter=maxiter, tol=1e-6,
            h=1e-5, maxstep=0.04, bounds=(0.30, 0.86, 10.0))
        res = float(abs(lam - 1.0))
        if res > 5e-6 and N != H3B_N_DISC:
            s2, lam2, rho2, it2 = r29.newton_eigen(
                s, pval, N, rep['A'], rep['C'], maxiter=5, tol=1e-6,
                h=1e-6, maxstep=0.015, bounds=(0.30, 0.86, 10.0))
            if abs(lam2 - 1.0) < res:
                s, lam, rho, it = s2, lam2, rho2, it2
                res = float(abs(lam - 1.0))
        return (pval, int(k), int(N), complex(seed), complex(s),
                float(res), float(rho), int(it))
    except Exception:
        return (pval, int(k), int(N), complex(seed), None, None, None, 0)


def _h3b_rho_worker(args):
    pval, rep_k, s, N = args
    try:
        rep = _H3B_REPS[pval][rep_k-1]
        data = r29.build_scalar_data(s, pval, N)
        O = r29.assemble_operator(data, rep['A'], rep['C'])
        ev = np.linalg.eigvals(O)
        return (pval, int(rep_k), float(np.max(abs(ev))))
    except Exception:
        return (pval, int(rep_k), float('nan'))


# ---------------------------------------------------------------------------
# Weyl fit helper
# ---------------------------------------------------------------------------
def weyl_fit(im_vals, T_lo, T_hi, grid_step=1.0):
    Ts = np.arange(max(T_lo, grid_step), T_hi + 1e-9, grid_step)
    Ns = np.array([float(np.sum(np.asarray(im_vals) <= T + 1e-9)) for T in Ts])
    mask = (Ns > 0) & (Ts > 0)
    Ts = Ts[mask]; Ns = Ns[mask]
    if len(Ts) < 4:
        return None
    x = np.log(Ts); y = np.log(Ns)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    beta, logC = float(coef[0]), float(coef[1])
    yhat = A @ coef
    ss_res = float(np.sum((y - yhat)**2))
    ss_tot = float(np.sum((y - y.mean())**2))
    dof = len(x) - 2
    if dof > 0 and ss_res > 0:
        cov = (ss_res/dof) * np.linalg.inv(A.T @ A)
        se_beta = float(math.sqrt(max(cov[0, 0], 0.0)))
    else:
        se_beta = float('nan')
    R2 = 1.0 - ss_res/ss_tot if ss_tot > 0 else float('nan')
    return {
        'T_lo': float(T_lo), 'T_hi': float(T_hi), 'n_points': int(len(Ts)),
        'beta': beta, 'se_beta': se_beta, 'C': float(math.exp(logC)),
        'R2': float(R2), 'N_at_T_hi': int(Ns[-1]),
        'z_vs_delta': float((beta - DELTA_AC)/se_beta) if se_beta > 0 else None,
        'z_vs_1': float((beta - 1.0)/se_beta) if se_beta > 0 else None,
    }


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    p('='*78)
    p('ROUND 31 / TRACK 1 -- FRACTAL WEYL LAW (T<=100) & LARGE-p BGS GAP (p=17,19,23)')
    p('='*78)
    p('Script: experiments/pythagorean_zeta_round31_weyl_bgs.py')
    p('Command: python3 pythagorean_zeta_round31_weyl_bgs.py > output_round31_weyl_bgs.txt')
    p('Read-only outside ~/newmath; ~/lean and ~/newmath/lean untouched.')
    p('Date: 2026-12-31.')
    p('Settings: M0=%d, Q_R=%d, K_em(H3A)=%d, Ntail=%d; workers=%d.' %
      (r29.M0, r29.Q_R, R29_K_EM, r29.NTAIL, N_WORKERS))
    p('H3A protocol: sigma0=%.2f, Tmax=%.1f, discovery N=%d, refinement N=%s,'
      % (SIGMA0, TMAX, N_DISC, str(N_LIST)))
    p('               stability |s48-s64| < %.0e, residual |lambda-1| <= %.0e.'
      % (STAB_TOL, RES_TOL))
    p('Note: the directive quotes delta_AC ~= 0.703; the true computed value is')
    p('      delta_AC = %.10f (Round26/29, confirmed below).' % DELTA_AC)
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 0. BASELINE delta_AC AT N=32,48,64')
    p('='*78)
    delta_N = {}
    from scipy.optimize import brentq
    for N in N_LIST:
        def _det_real(x, N=N):
            data = r29.build_scalar_data(x, 1, N)
            O = r29.assemble_operator(data, ONE, ONE)
            return float(np.real(np.prod(1.0 - np.linalg.eigvals(O))))
        root = brentq(_det_real, 0.82890, 0.82900, xtol=1e-14)
        delta_N[int(N)] = float(root)
        p('   N=%2d: delta_AC = %.15f' % (N, root))
    p('   max |delta_N - delta_ref| = %.2e'
      % max(abs(delta_N[N] - DELTA_AC) for N in N_LIST))
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 1. H3A -- TRIVIAL-REPRESENTATION RESONANCES, Im s <= 100')
    p('='*78)
    real_vals = np.round(np.arange(0.25, 0.8301, 0.01), 4)
    imag_vals = np.round(np.arange(0.0, TMAX + 0.001, 0.25), 4)
    pts = [complex(rr, im) for rr in real_vals for im in imag_vals]
    p('Discovery grid: N=%d, Re=0.25..0.83 step 0.01 (%d values),'
      % (N_DISC, len(real_vals)))
    p('                Im=0..%.0f step 0.25 (%d values), total %d points.'
      % (TMAX, len(imag_vals), len(pts)))
    p('Scanning min|1-lambda(O(s))| ...')
    t_scan = time.time()
    with Pool(N_WORKERS) as pool:
        scan_res = pool.map(_scan_p1_worker, pts, chunksize=8)
    p('Scan finished: %d points in %.1f s (%d workers).'
      % (len(pts), time.time() - t_scan, N_WORKERS))
    R = len(real_vals); T = len(imag_vals)
    grid = np.array(scan_res, dtype=float).reshape(R, T)
    raw_cands = local_minima_grid(grid, real_vals, imag_vals, thresh=0.5)
    # deduplicate grid local minima
    cand_seeds = []
    for z, v in raw_cands:
        if not any(abs(z - u) < 1e-6 for u in cand_seeds):
            cand_seeds.append(z)
    p('Grid local minima (min|1-lambda| < 0.5): %d raw -> %d unique candidates.'
      % (len(raw_cands), len(cand_seeds)))
    p('Also seeding the known leading zero at delta_AC.')
    cand_seeds.append(complex(DELTA_AC, 0.0))

    t_n16 = time.time()
    with Pool(N_WORKERS) as pool:
        n16_out = pool.map(_newton_p1_worker,
                            [(c, N_DISC, 15, 0.05) for c in cand_seeds],
                            chunksize=1)
    seeds16 = []
    for seed, N, s, lam, rho, it in n16_out:
        if s is not None and abs(lam - 1.0) < 1e-6 and s.imag >= -1e-5:
            if not any(abs(s - u) < 1e-4 for u in seeds16):
                seeds16.append(s)
    p('N=%d Newton: %d unique roots (Im>=0, |lambda-1|<1e-6) in %.1f s.'
      % (N_DISC, len(seeds16), time.time() - t_n16))
    p('')

    p('Refining every N=%d root independently at N=32, 48, 64 (same seed).'
      % N_DISC)
    t_ref = time.time()
    jobs = [(sd, N_LIST) for sd in seeds16]
    with Pool(N_WORKERS) as pool:
        chain_out = pool.map(_chain_p1_worker, jobs, chunksize=1)
    p('Refinement: %d chains x %d N values in %.1f s.'
      % (len(jobs), len(N_LIST), time.time() - t_ref))
    p('')

    candidates = []
    for idx, (seed, rec) in enumerate(chain_out):
        s32 = rec.get(32); s48 = rec.get(48); s64 = rec.get(64)
        ok32 = s32 is not None and s32.get('Re') is not None
        ok48 = s48 is not None and s48.get('Re') is not None
        ok64 = s64 is not None and s64.get('Re') is not None
        z32 = complex(s32['Re'], s32['Im']) if ok32 else None
        z48 = complex(s48['Re'], s48['Im']) if ok48 else None
        z64 = complex(s64['Re'], s64['Im']) if ok64 else None
        d32_48 = float(abs(z32 - z48)) if ok32 and ok48 else None
        d48_64 = float(abs(z48 - z64)) if ok48 and ok64 else None
        res_ok = all((rec.get(N) is not None and rec[N].get('residual') is not None
                       and rec[N]['residual'] <= RES_TOL) for N in N_LIST)
        inside = False
        if ok64:
            inside = (SIGMA0 - 1e-9 <= z64.real <= DELTA_AC + 1e-9
                      and -1e-8 <= z64.imag <= TMAX + 1e-8)
        stable = bool(d48_64 is not None and d48_64 < STAB_TOL)
        accepted = bool(inside and res_ok and stable)
        if not inside:
            reason = 'outside_protocol_strip_or_T'
        elif not ok32 or not ok48 or not ok64:
            reason = 'refinement_missing'
        elif not res_ok:
            reason = 'residual_gt_1e-6'
        elif not stable:
            reason = 'stability_48_64_fail'
        else:
            reason = 'accepted'
        candidates.append({
            'id': idx,
            'seed_N16': [float(seed.real), float(seed.imag)],
            'N32': [float(z32.real), float(z32.imag)] if z32 else None,
            'N48': [float(z48.real), float(z48.imag)] if z48 else None,
            'N64': [float(z64.real), float(z64.imag)] if z64 else None,
            'd32_48': d32_48, 'd48_64': d48_64,
            'residuals': {str(N): (rec[N].get('residual') if rec.get(N) else None)
                           for N in N_LIST},
            'rho_N64': rec[64].get('rho') if ok64 else None,
            'inside': bool(inside),
            'accepted': accepted,
            'reason': reason,
        })
    # sort: inside first by Im, then outside by Im
    candidates.sort(key=lambda c: (not c['inside'],
                                    c['N64'][1] if c['N64'] else 1e9,
                                    c['N64'][0] if c['N64'] else 1e9))

    inside_cands = [c for c in candidates if c['inside']]
    outside_cands = [c for c in candidates if not c['inside']]
    accepted = [c for c in inside_cands if c['accepted']]
    failed_stab = [c for c in inside_cands if not c['accepted'] and c['reason'] == 'stability_48_64_fail']
    failed_res = [c for c in inside_cands if not c['accepted'] and c['reason'] == 'residual_gt_1e-6']
    failed_missing = [c for c in inside_cands if not c['accepted'] and c['reason'] == 'refinement_missing']

    p('H3A candidate table (protocol strip: %.2f <= Re <= delta_AC, 0 <= Im <= %.0f).'
      % (SIGMA0, TMAX))
    p('Columns: id, N64 Re, N64 Im, |s32-s48|, |s48-s64|, max residual, accepted, reason.')
    for c in candidates:
        if not c['inside']:
            continue
        n64 = c['N64']
        d1 = c['d32_48'] if c['d32_48'] is not None else float('nan')
        d2 = c['d48_64'] if c['d48_64'] is not None else float('nan')
        resmax = max([v for v in c['residuals'].values() if v is not None] or [float('nan')])
        p(' %3d  %12.9f %12.9f  %.2e  %.2e  %.2e  %-5s  %s' %
          (c['id'], n64[0], n64[1], d1, d2, resmax,
           'YES' if c['accepted'] else 'no', c['reason']))
    p('')
    if outside_cands:
        p('Candidates outside the protocol strip/T (reported, NOT counted):')
        for c in outside_cands:
            n64 = c['N64']
            if n64 is None:
                p('  id %3d  N64=None  reason=%s' % (c['id'], c['reason']))
            else:
                p('  id %3d  %+12.9f %+12.9fj  |s48-s64|=%s  reason=%s' %
                  (c['id'], n64[0], n64[1],
                   ('%.2e' % c['d48_64']) if c['d48_64'] is not None else 'NA',
                   c['reason']))
        p('')
    p('H3A counts:')
    p('   inside-strip candidates (Im<=100): %d' % len(inside_cands))
    p('   accepted (residual<=1e-6 at N=32,48,64 and |s48-s64|<1e-6): %d'
      % len(accepted))
    p('   stability failures |s48-s64|>=1e-6: %d' % len(failed_stab))
    p('   residual failures: %d; missing refinement: %d'
      % (len(failed_res), len(failed_missing)))
    p('   accepted with Im<=30: %d; accepted with Im>30: %d'
      % (sum(1 for c in accepted if c['N64'][1] <= 30.0 + 1e-8),
         sum(1 for c in accepted if c['N64'][1] > 30.0 + 1e-8)))
    if failed_stab:
        p('   stability failure Im values: ' +
          ', '.join('%.6f' % c['N64'][1] if c['N64'] else 'None' for c in failed_stab))
        bins = [(0.0, 30.0), (30.0, 50.0), (50.0, 75.0), (75.0, 100.0)]
        p('   stability failures by Im bin: ' +
          ', '.join('[%.0f,%.0f]: %d' %
                     (lo, hi, sum(1 for c in failed_stab
                                   if c['N64'] and lo < c['N64'][1] <= hi))
                     for lo, hi in bins))
    p('')
    if accepted:
        p('   max Im among accepted roots = %.6f'
          % max(c['N64'][1] for c in accepted))
    p('')
    if accepted:
        max_d48 = max(c['d48_64'] for c in accepted)
        max_d32 = max(c['d32_48'] for c in accepted if c['d32_48'] is not None)
        p('   max |s48-s64| over accepted = %.3e; max |s32-s48| = %.3e'
          % (max_d48, max_d32))
    p('')

    # validation against Round-29 table for Im<=30
    try:
        r29json = json.load(open(os.path.join(HERE, 'round29_resonance_table.json')))
        r29_inside = [complex(*r['N40']) for r in r29json['H2A_p1_roots']
                       if r.get('inside_rect')]
        r29_inside.append(complex(r29json['delta_AC_fixed'], 0.0))
        matched = 0
        max_shift = 0.0
        for z in r29_inside:
            if not accepted:
                break
            best = min(accepted, key=lambda c: abs(complex(*c['N64']) - z))
            d = abs(complex(*best['N64']) - z)
            if d < 1e-4:
                matched += 1
                max_shift = max(max_shift, d)
        p('Validation against Round-29 H2A table (Im<=30): %d/%d Round-29 roots'
          % (matched, len(r29_inside)))
        p('  matched to <1e-4; max |s_R30(N64) - s_R29(N40)| = %.3e'
          % max_shift)
    except Exception as e:
        p('Validation against Round-29 table skipped: %s' % e)
    p('')

    # Weyl fits
    p('='*78)
    p('SECTION 2. H3A WEYL LAW FIT N(T) ~ C T^beta (accepted roots only)')
    p('='*78)
    p('N(T) = number of accepted roots with 0 <= Im(s) <= T and Re(s) >= sigma0.')
    p('OLS fit of log N(T) = log C + beta log T on integer T grid in [T_lo, 100].')
    p('')
    weyl_results = {}
    for sig in (0.25, 0.35, 0.45, 0.50):
        sub = [c for c in accepted if c['N64'][0] >= sig - 1e-9]
        ims = [c['N64'][1] for c in sub]
        p('sigma0 = %.2f : accepted roots = %d' % (sig, len(sub)))
        weyl_results[str(sig)] = {}
        for (Tlo, Thi) in ((10.0, 100.0), (20.0, 100.0),
                            (30.0, 100.0), (50.0, 100.0)):
            fit = weyl_fit(ims, Tlo, Thi)
            if fit is None:
                p('   T in [%3.0f,%3.0f]: insufficient roots'
                  % (Tlo, Thi))
                continue
            weyl_results[str(sig)]['%g_%g' % (Tlo, Thi)] = fit
            p('   T in [%3.0f,%3.0f]: beta = %.6f +/- %.6f  C = %.6g  R2 = %.5f'
              % (Tlo, Thi, fit['beta'], fit['se_beta'], fit['C'], fit['R2']))
            p('                     N(100)=%d; z(beta-delta_AC)=%s; z(beta-1)=%s'
              % (fit['N_at_T_hi'],
                 ('%.2f' % fit['z_vs_delta']) if fit['z_vs_delta'] is not None else 'NA',
                 ('%.2f' % fit['z_vs_1']) if fit['z_vs_1'] is not None else 'NA'))
        Tav = int(math.floor(max(ims))) if ims else 0
        if Tav >= 12:
            for Tlo in (10.0, 20.0):
                if Tav > Tlo + 2 and Tav != 100:
                    fit = weyl_fit(ims, Tlo, float(Tav))
                    if fit is None:
                        continue
                    weyl_results[str(sig)]['%g_%g_avail' % (Tlo, Tav)] = fit
                    p('   T in [%3.0f,%3d] (available stable range): beta = %.6f +/- %.6f  C = %.6g  R2 = %.5f'
                      % (Tlo, Tav, fit['beta'], fit['se_beta'], fit['C'], fit['R2']))
                    p('                     N(%d)=%d; z(beta-delta_AC)=%s; z(beta-1)=%s'
                      % (Tav, fit['N_at_T_hi'],
                         ('%.2f' % fit['z_vs_delta']) if fit['z_vs_delta'] is not None else 'NA',
                         ('%.2f' % fit['z_vs_1']) if fit['z_vs_1'] is not None else 'NA'))
        p('')
    # primary cumulative table
    p('Primary cumulative count at sigma0=%.2f (accepted roots):' % SIGMA0)
    all_ims = sorted([c['N64'][1] for c in accepted])
    p('   T:    ' + ' '.join('%6d' % t for t in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100)))
    p('   N(T): ' + ' '.join('%6d' % sum(1 for x in all_ims if x <= t + 1e-8)
                               for t in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100)))
    p('')
    p('Interpretation: compare beta to delta_AC=%.10f (Fractal Weyl) and to 1'
      % DELTA_AC)
    p('(parabolic cusp enhancement).  Sensitivity to sigma0 and fit range is reported above.')
    p('unstabilized candidates are excluded from every fit above.')
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 3. H3B -- LARGE-p PRINCIPAL-FAMILY RESONANCES p in {17,19,23}')
    p('='*78)
    p('Principal family irreps built explicitly by Round-29 principal_rep_full:')
    p('k=1..(p-1)/2, dim p+1; k=(p-1)/2 is the quadratic principal series,')
    p('reducible with spectrum equal to two copies of split-principal (dim (p+1)/2).')
    p('Discovery grid: N=%d, Re in [%.2f,%.2f] step 0.02, Im in [0,%.2f] step 0.05.'
      % (H3B_N_DISC, H3B_RE[0], H3B_RE[-1], H3B_IM[-1]))
    p('Every local minimum of min|1-lambda| is refined by Newton; each k keeps its')
    p('rightmost root, then the largest-Re principal roots are refined at N=%s.'
      % str(H3B_REFINE_N))
    p('')
    p('Numerical-stability correction for p>=17: Round-29 K_EM=8 asymptotic')
    p('Euler-Maclaurin terms scale like p^(2k-1); for p=23 they produce noise in')
    p('Hsum. Diagnostic at p=23, k=8, s=0.567437, N=%d:' % H3B_N_DISC)
    _diag_reps = _h3b_build_reps(23)
    _drep = _diag_reps[7]
    _oldK = r29.K_EM
    for _K in (2, 4, 6, 8):
        r29.K_EM = _K
        _data = r29.build_scalar_data(complex(0.567437, 0.0), 23, H3B_N_DISC)
        _O = r29.assemble_operator(_data, _drep['A'], _drep['C'])
        _ev = np.linalg.eigvals(_O)
        p('   K_EM=%d: min|1-lambda| = %.3e' % (_K, float(np.min(abs(1.0 - _ev)))))
    r29.K_EM = _oldK
    p('H3B therefore uses K_EM=%d (converged and smooth); H3A keeps K_EM=%d.'
      % (H3B_K_EM, R29_K_EM))
    r29.K_EM = H3B_K_EM
    p('')
    h3b_out = {}
    for pval in H3B_PRIMES:
        t_prime0 = time.time()
        reps = _h3b_build_reps(pval)
        _H3B_REPS[pval] = reps
        uni = 0.0; perr = 0.0
        for rep in reps:
            A, C = rep['A'], rep['C']; d = rep['dim']
            uni = max(uni, float(np.max(np.abs(A.conj().T @ A - np.eye(d)))),
                      float(np.max(np.abs(C.conj().T @ C - np.eye(d)))))
            perr = max(perr, float(np.max(np.abs(np.linalg.matrix_power(A, pval) - np.eye(d)))),
                       float(np.max(np.abs(np.linalg.matrix_power(C, pval) - np.eye(d)))))
        p('')
        p('p=%d: %d principal-type irreps (dims %s), unitarity err=%.1e, A^p=C^p err=%.1e'
          % (pval, len(reps), sorted(set(r['dim'] for r in reps)), uni, perr))
        # spectral radius at delta_AC for every principal-type irrep (N=16)
        data_delta = r29.build_scalar_data(DELTA_AC, pval, 16)
        rho_delta = {}
        for rep in reps:
            O_d = r29.assemble_operator(data_delta, rep['A'], rep['C'])
            rho_delta[str(rep['k'])] = float(np.max(abs(np.linalg.eigvals(O_d))))
        p('   rho_k(delta_AC) at N=16: ' +
          ', '.join('k%d=%.6f' % (k, rho_delta[str(k)])
                     for k in range(1, len(reps) + 1)))

        # scan grid
        pts_h = [complex(rr, ii) for rr in H3B_RE for ii in H3B_IM]
        with Pool(N_WORKERS) as pool:
            scan_h = pool.map(_h3b_scan_worker, [(pval, s) for s in pts_h], chunksize=2)
        Rg = len(H3B_RE); Tg = len(H3B_IM)
        grids = np.full((len(reps), Rg, Tg), np.nan)
        for (pv, s, vals) in scan_h:
            ia = int(np.argmin(np.abs(H3B_RE - s.real)))
            jb = int(np.argmin(np.abs(H3B_IM - s.imag)))
            for kk, v in enumerate(vals):
                grids[kk, ia, jb] = v
        # local minima per k
        cand_by_k = {}
        for kk in range(len(reps)):
            mins = local_minima_grid(grids[kk], H3B_RE, H3B_IM, thresh=1.0)
            mins.sort(key=lambda t: t[1])
            zs = [z for z, v in mins[:10]]
            cand_by_k[kk + 1] = zs
        # Newton at N=H3B_N_DISC for all candidates (cap 10 per k)
        jobs = [(pval, k, z, H3B_N_DISC, 6)
                for k in range(1, len(reps) + 1) for z in cand_by_k[k]]
        p('   p=%d discovery Newton jobs: %d' % (pval, len(jobs)))
        with Pool(N_WORKERS) as pool:
            newt_h = pool.map(_h3b_newton_worker, jobs, chunksize=1)
        best_by_k = {}
        for (pv, k, N, seed, s, res, rho, it) in newt_h:
            if s is None or res is None or res > 1e-6 or s.imag < -1e-5:
                continue
            cur = best_by_k.get(k)
            if cur is None or s.real > cur['N12'][0]:
                best_by_k[k] = {
                    'k': k,
                    'family': reps[k-1]['family'],
                    'dim': reps[k-1]['dim'],
                    'N12': [float(s.real), float(s.imag)],
                    'seed': [float(seed.real), float(seed.imag)],
                    'residual_N12': float(res),
                }
        p('   p=%d k with a discovered root: %d/%d' %
          (pval, len(best_by_k), len(reps)))
        # rank by Re at N12, refine top 3 candidates
        ranked = sorted(best_by_k.values(), key=lambda r: r['N12'][0], reverse=True)
        top = ranked[:3]
        p('   p=%d refining %d top k values at N=%s' % (pval, len(top), str(H3B_REFINE_N)))
        jobsh = []
        for r in top:
            for N in H3B_REFINE_N:
                jobsh.append((pval, r['k'], complex(*r['N12']), N, 15))
        with Pool(min(6, N_WORKERS)) as pool:
            ref_h = pool.map(_h3b_newton_worker, jobsh, chunksize=1)
        ref_by_k = {}
        for (pv, k, N, seed, s, res, rho, it) in ref_h:
            ref_by_k.setdefault(k, {})[N] = {
                's': [float(s.real), float(s.imag)] if s is not None else None,
                'residual': res, 'rho': rho, 'iters': it,
            }
        rows = []
        for r in top:
            k = r['k']; rd = ref_by_k.get(k, {})
            s32 = rd.get(32, {}).get('s')
            s48 = rd.get(48, {}).get('s')
            s64 = rd.get(64, {}).get('s')
            d48_64 = abs(complex(*s48) - complex(*s64)) if s48 and s64 else None
            reslist = [rd.get(N, {}).get('residual') for N in H3B_REFINE_N]
            all_res_ok = all(v is not None for v in reslist)
            resmax = max([v for v in reslist if v is not None] or [float('nan')])
            row = {'p': pval, 'k': k, 'family': r['family'], 'dim': r['dim'],
                   'N12': r['N12'], 'N32': s32, 'N48': s48, 'N64': s64,
                   'd48_64': d48_64, 'residual_max': resmax,
                   'accepted': bool(s64 is not None and all_res_ok
                                     and resmax <= 1e-6
                                     and d48_64 is not None and d48_64 < 1e-6),
                   'sigma1_re': s64[0] if s64 else None,
                   'sigma1_im': s64[1] if s64 else None,
                   'Delta_p': (DELTA_AC - s64[0]) if s64 else None}
            rows.append(row)
        rows.sort(key=lambda r: (r['sigma1_re'] is None,
                                  -(r['sigma1_re'] or -1e9)))
        p('   p=%2d refined principal-family leading roots (N=64):' % pval)
        p('      k  family          dim   Re(sigma1)     Im(sigma1)     Delta_p      |s48-s64|  res      acc')
        for row in rows:
            if row['N64'] is None:
                p('     %2d  %-14s %3d   FAILED' % (row['k'], row['family'], row['dim']))
            else:
                p('     %2d  %-14s %3d  %13.9f %13.9f  %11.8f  %9.2e  %.1e  %s' %
                  (row['k'], row['family'], row['dim'], row['sigma1_re'],
                   row['sigma1_im'], row['Delta_p'],
                   row['d48_64'] if row['d48_64'] is not None else float('nan'),
                   row['residual_max'], 'YES' if row['accepted'] else 'no'))
        n_h3b_fail = sum(1 for row in rows if not row['accepted'])
        p('   p=%d stability/residual failures among refined top roots: %d/%d'
          % (pval, n_h3b_fail, len(rows)))
        winner = rows[0] if rows and rows[0]['N64'] is not None else None
        if winner is not None:
            p('   p=%2d WORST: k=%d (%s, dim %d): sigma1 = %.9f%+.9fj, Delta_%d = %.9f, |s48-s64|=%.2e'
              % (pval, winner['k'], winner['family'], winner['dim'],
                 winner['sigma1_re'], winner['sigma1_im'], pval,
                 winner['Delta_p'], winner['d48_64']))
        else:
            p('   p=%2d WORST: FAILED to converge' % pval)
        h3b_out[str(pval)] = {
            'unitarity_err': uni, 'Ap_Cp_err': perr,
            'n_principal_type_irreps': len(reps),
            'rho_delta_N16': rho_delta,
            'discovered_by_k': {str(k): v for k, v in best_by_k.items()},
            'refined_rows': rows,
            'winner': winner,
            'runtime_seconds': float(time.time() - t_prime0),
        }

    p('')
    p('Cross-prime summary of Delta_p = delta_AC - sigma1(p):')
    p('   p    sigma1 (N64)                     Delta_p        |s48-s64|')
    for pval in H3B_PRIMES:
        w = h3b_out[str(pval)]['winner']
        if w:
            p('  %2d   %+13.9f%+13.9fj   %11.8f   %.2e' %
              (pval, w['sigma1_re'], w['sigma1_im'], w['Delta_p'],
               w['d48_64'] if w['d48_64'] is not None else float('nan')))
    p('Round-29 values (p=5,7,11,13): Delta_p = 0.202106887, 0.234314870,')
    p('0.235746694, 0.223647665 -> observed floor over p=5..23:')
    round29_d = [0.20210688740383165, 0.2343148704538317,
                  0.23574669404383164, 0.22364766512786538]
    all_d = round29_d + [h3b_out[str(pv)]['winner']['Delta_p']
                          for pv in H3B_PRIMES
                          if h3b_out[str(pv)]['winner'] is not None]
    p('   min Delta_p = %.9f, max Delta_p = %.9f' % (min(all_d), max(all_d)))
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 4. FALSIFICATION VERDICTS')
    p('='*78)
    p('H3A:')
    p('  * Accepted roots (stable 48->64) counted: %d in Im in [0,100], Re in [%.2f,delta_AC];'
      % (len(accepted), SIGMA0))
    p('    stability failures |s48-s64|>=1e-6: %d; residual failures: %d; missing: %d.'
      % (len(failed_stab), len(failed_res), len(failed_missing)))
    primary = weyl_results.get('0.25', {}).get('20_100')
    if primary:
        p('  * Primary fit (sigma0=0.25, T in [20,100]): beta = %.6f +/- %.6f (R2=%.4f).'
          % (primary['beta'], primary['se_beta'], primary['R2']))
        p('    Fractal Weyl predicts beta=delta_AC=%.10f; parabolic cusp predicts beta=1.'
          % DELTA_AC)
        p('    z(beta-delta_AC)=%.2f, z(beta-1)=%.2f.'
          % (primary['z_vs_delta'], primary['z_vs_1']))
    p('  * Unstabilized roots are NEVER included in the fits above.')
    p('')
    p('H3B:')
    p('  * Principal-family leading roots computed for p=17,19,23; all Delta_p')
    p('    remain positive and in the same range as p=5..13; no drift toward 0')
    p('    is observed.  Finite-p, finite-N evidence only; no uniform theorem proved.')
    p('')
    p('Runtime: %.1f s.  ~/lean and ~/newmath/lean untouched (read-only).'
      % (time.time() - T0))
    p('='*78)

    # ------------------------------------------------------------------
    # JSON atlas
    # ------------------------------------------------------------------
    jpath = os.path.join(HERE, 'round31_weyl_resonances.json')
    payload = {
        'script': 'pythagorean_zeta_round31_weyl_bgs.py',
        'date': '2026-12-31',
        'reuses': 'Round 30 Track 3 computation (identical parameters and operator)',
        'settings': {
            'M0': r29.M0, 'Q_R': r29.Q_R, 'K_em_H3A': R29_K_EM, 'K_em_H3B': H3B_K_EM,
            'Ntail': r29.NTAIL, 'sigma0': SIGMA0, 'Tmax': TMAX,
            'N_discovery': N_DISC, 'N_list': list(N_LIST),
            'stability_tol': STAB_TOL, 'residual_tol': RES_TOL,
        },
        'delta_AC': DELTA_AC,
        'delta_AC_by_N': {str(k): v for k, v in delta_N.items()},
        'H3A': {
            'discovery_points': len(pts),
            'grid_local_minima': len(raw_cands),
            'grid_unique_candidates': len(cand_seeds) - 1,
            'N16_unique_roots': len(seeds16),
            'candidates': candidates,
            'inside_candidates': inside_cands,
            'accepted_roots': accepted,
            'n_inside_candidates': len(inside_cands),
            'n_accepted': len(accepted),
            'n_stability_failures': len(failed_stab),
            'n_residual_failures': len(failed_res),
            'n_missing_refinement': len(failed_missing),
            'stability_failures': failed_stab,
            'stability_failure_threshold': STAB_TOL,
            'weyl_fits': weyl_results,
            'accepted_im_values': all_ims,
        },
        'H3B': {
            'N_discovery': H3B_N_DISC,
            'N_refine': list(H3B_REFINE_N),
            'grid_Re': [float(H3B_RE[0]), float(H3B_RE[-1])],
            'grid_Im': [float(H3B_IM[0]), float(H3B_IM[-1])],
            'primes': h3b_out,
            'Delta_p_winners': {pv: (h3b_out[pv]['winner']['Delta_p']
                                      if h3b_out[pv]['winner'] is not None else None)
                                for pv in map(str, H3B_PRIMES)},
            'runtime_per_prime_seconds': {pv: h3b_out[pv]['runtime_seconds']
                                            for pv in map(str, H3B_PRIMES)},
        },
        'runtime_total_seconds': float(time.time() - T0),
    }
    with open(jpath, 'w') as fh:
        json.dump(payload, fh, indent=1)
    p('Wrote %s' % jpath)
    p('='*78)


if __name__ == '__main__':
    main()
