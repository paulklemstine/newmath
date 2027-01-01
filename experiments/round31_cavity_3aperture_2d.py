#!/usr/bin/env python3
"""
Round 31 Track 4 -- H4A: 3-aperture Generation-N=2 2D open Helmholtz cavity
vs matched-total-width single-aperture control and Pollicott-Ruelle gaps.

Deliverables:
  * experiments/output_round31_cavity_3aperture_2d.txt
  * experiments/round31_cavity_3aperture_2d.json

Geometry
--------
Unit-square cavity [0,1]^2, rigid (Neumann) walls on x=0,1 and y=0.
Escape apertures lie on y=1 and open into PML chimneys.  The Generation-N=2
deleted Berggren branch-B intervals are the exact rational intervals

    (1/5, 1/4)   width 1/20
    (1/3, 1/2)   width 1/6
    (3/5, 2/3)   width 1/15

with total width 1/20 + 1/6 + 1/15 = 17/60.

Three configurations are computed at production N=48 and convergence N=36:
  A) 3-aperture N=2: all three B-gaps on y=1.
  B) matched single aperture: width 17/60 centred at 5/12 (the midpoint of the
     middle B-gap), exact interval [11/40, 67/120].
  C) single aperture w_B=1/6: the Round-30 baseline, [1/3, 1/2].

The solver is the Round-30 cell-centred finite-volume Helmholtz solver,
generalised to a union of apertures: each top-row cavity cell exchanges flux
with the chimney with weight equal to the fraction of its top face covered by
the union of apertures (exact even when the endpoints are not on cell faces).
M = diag(s_y), s_y(y)=1+i*sigma*((y-1)/d_pml)^2 in every chimney column and
1 in the cavity; generalised eigenproblem K u = k^2 M u, resonance Re k>0,
decay gamma=-Im k > 0, Q=Re k/(2 gamma).

Convergence protocol (identical to Round 30):
  production N=48, dN=24, sigma=8.0, nk=30, nshifts=8, Re k<14;
  check      N=36, dN=18, sigma=6.0, nk=30, nshifts=8.
A N=48 resonance is accepted only if the nearest N=36 resonance has
|k48-k36|/|k48| < 0.02.  Gap observables on accepted N=48 resonances:
  G_lead = gamma_(2)-gamma_(1)
  G_max  = max_j (gamma_(j+1)-gamma_(j))
  G_max04= max consecutive gap restricted to gamma<=0.4.

Pollicott-Ruelle references are read from round29_resonance_table.json and,
if present at run time, round31_weyl_resonances.json.  Because each PR gap is
a constant (independent of cavity geometry), a Pearson/Spearman correlation
between G_phys and a constant PR gap is mathematically undefined (zero
variance).  We therefore report exact relative proximity to every PR gap at
each geometry, and Pearson/Spearman correlations of G_phys against aperture
scale separately for the 3-aperture and matched single-aperture families.

Usage:
    python3 experiments/round31_cavity_3aperture_2d.py
    (> experiments/output_round31_cavity_3aperture_2d.txt)
"""

import json
import math
import os
import sys
import time
from fractions import Fraction

# keep BLAS single-threaded for deterministic, contention-friendly sparse solves
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.stats import pearsonr, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------
# 0. Exact rational geometry and protocol constants
# ----------------------------------------------------------------------------
B1 = (Fraction(1, 5), Fraction(1, 4))       # width 1/20
B2 = (Fraction(1, 3), Fraction(1, 2))       # width 1/6
B3 = (Fraction(3, 5), Fraction(2, 3))       # width 1/15
B_GAPS = (B1, B2, B3)
W_B1 = B1[1] - B1[0]
W_B2 = B2[1] - B2[0]
W_B3 = B3[1] - B3[0]
W_TOT = W_B1 + W_B2 + W_B3               # 17/60
assert W_B1 == Fraction(1, 20)
assert W_B2 == Fraction(1, 6)
assert W_B3 == Fraction(1, 15)
assert W_TOT == Fraction(17, 60)
AP_CENTER = Fraction(5, 12)             # midpoint of B2 = [1/3,1/2]
MATCHED_SINGLE = (AP_CENTER - W_TOT / 2, AP_CENTER + W_TOT / 2)
assert MATCHED_SINGLE == (Fraction(11, 40), Fraction(67, 120))
assert MATCHED_SINGLE[1] - MATCHED_SINGLE[0] == W_TOT
SINGLE_W6 = B2

N_PROD, DN_PROD, SIGMA_PROD = 48, 24, 8.0
N_CONV, DN_CONV, SIGMA_CONV = 36, 18, 6.0
KMAX = 14.0
NK_PROD, NSHIFTS_PROD = 30, 8
NK_CONV, NSHIFTS_CONV = 30, 8
TOPK_CONV = 0.02

SWEEP_SCALES = [Fraction(3, 5), Fraction(4, 5), Fraction(1, 1),
                 Fraction(6, 5), Fraction(7, 5)]


def scaled_3aperture(scale):
    """Scale every B-gap about its own centre by rational `scale`."""
    out = []
    for lo, hi in B_GAPS:
        c = (lo + hi) / 2
        half = (hi - lo) / 2 * scale
        out.append((c - half, c + half))
    return tuple(out)


def matched_single(scale):
    half = W_TOT / 2 * scale
    return ((AP_CENTER - half, AP_CENTER + half),)


MATCHED_SINGLE_APS = (MATCHED_SINGLE,)


def fr_tuple_float(t):
    return [(float(a), float(b)) for a, b in t]


# ----------------------------------------------------------------------------
# 1. Generalized multi-aperture FV Helmholtz solver
# ----------------------------------------------------------------------------
def build_open_cavity(N, dN, sigma, apertures):
    """Cell-centred FV Helmholtz cavity [0,1]^2 with a union of apertures.

    `apertures` is a list/tuple of disjoint intervals (lo, hi) on y=1.
    A top-row cavity cell exchanges flux with the chimney with weight equal
    to the fraction of its top face covered by the union of apertures.
    PML stretching s_y(y)=1+i*sigma*t^2 in chimney columns; Dirichlet at the
    far chimney end; zero-flux Neumann elsewhere.
    Returns (A, K, M, mass, coords, h, top_frac, aperture_overlap).
    """
    h = 1.0 / N
    d_pml = dN * h
    idx = {}
    active = []

    def add(i, j):
        if (i, j) not in idx:
            idx[(i, j)] = len(active)
            active.append((i, j))

    for i in range(N):
        for j in range(N):
            add(i, j)

    # exact fractional top-face aperture weights for the union of intervals
    top_frac = {}
    for i in range(N):
        x0 = i * h
        x1 = (i + 1) * h
        ov = 0.0
        for lo, hi in apertures:
            a = max(x0, lo)
            b = min(x1, hi)
            if b > a:
                ov += b - a
        # disjointness guard: no aperture overlap should exceed the cell width
        frac = min(max(ov / h, 0.0), 1.0)
        if frac > 1e-12:
            top_frac[i] = frac
            for j in range(N, N + dN):
                add(i, j)
    aperture_overlap = float(sum(top_frac.values()) * h)

    n = len(active)

    def sy(y):
        if y <= 1.0:
            return 1.0 + 0j
        t = min((y - 1.0) / d_pml, 1.0)
        return 1.0 + 1j * sigma * t * t

    rows, cols, vals = [], [], []
    mass = np.zeros(n, dtype=complex)
    for k, (i, j) in enumerate(active):
        yc = (j + 0.5) * h
        mass[k] = sy(yc)
        diag = 0j
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = i + di, j + dj
            if nj == N + dN:
                yface = (j + 1) * h
                diag += (1.0 / sy(yface)) / (h * h)
                continue
            if (ni, nj) not in idx:
                continue
            if j == N - 1 and dj == 1 and nj == N:
                frac = top_frac.get(i, 0.0)
                if frac <= 0.0:
                    continue
                yface = (j + 1) * h
                wgt = frac * (1.0 / sy(yface)) / (h * h)
            elif dj == 0:
                wgt = sy(yc) / (h * h)
            else:
                yface = (j + 1) * h if dj == 1 else j * h
                wgt = (1.0 / sy(yface)) / (h * h)
            diag += wgt
            nk = idx[(ni, nj)]
            rows.append(k)
            cols.append(nk)
            vals.append(-wgt)
        rows.append(k)
        cols.append(k)
        vals.append(diag)
    K = sp.csc_matrix((vals, (rows, cols)), shape=(n, n))
    M = sp.diags(mass)
    A = (sp.diags(1.0 / mass) @ K).tocsc()
    coords = np.array([((i + 0.5) * h, (j + 0.5) * h)
                        for (i, j) in active])
    return A, K, M, mass, coords, h, top_frac, aperture_overlap


def find_resonances(N, dN, sigma, apertures, kmax=KMAX, nk=NK_PROD,
                     nshifts=NSHIFTS_PROD):
    """Shift-invert sparse eigensolves; returns dict with raw resonances."""
    A, K, M, mass, coords, h, top_frac, overlap = build_open_cavity(
        N, dN, sigma, apertures)
    t0 = time.time()
    shifts = np.linspace(1.0, kmax * kmax, nshifts)
    allk = []
    for sh in shifts:
        try:
            ev, _ = spla.eigs(A, k=nk, sigma=sh, which='LM',
                               tol=1e-10, maxiter=5000)
            kk = np.sqrt(ev)
            kk = np.where(kk.real < 0, -kk, kk)
            allk.append(kk)
        except Exception as exc:  # pragma: no cover
            print('  eigs warning at shift', sh, exc)
    allk = np.concatenate(allk) if allk else np.array([])
    sel = ((allk.real > 2.5) & (allk.real < kmax)
           & (allk.imag > -3.0) & (allk.imag < 0.05))
    allk = allk[sel]
    out = []
    for z in sorted(allk, key=lambda z: (z.real, z.imag)):
        if all(abs(z - o) > 2e-4 for o in out):
            out.append(complex(z))
    n_top_cols = len(top_frac)
    return {
        'resonances': out,
        'unknowns': int(A.shape[0]),
        'n_top_cols': n_top_cols,
        'top_frac': {int(i): float(f) for i, f in top_frac.items()},
        'aperture_overlap': float(overlap),
        'runtime_s': time.time() - t0,
    }


def closed_square_check(N=36):
    """Cell-centred FV Neumann square eigenvalues vs pi^2(m^2+n^2)."""
    h = 1.0 / N
    n = N * N
    rows, cols, vals = [], [], []
    for i in range(N):
        for j in range(N):
            r = i * N + j
            diag = 0.0
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < N and 0 <= nj < N:
                    diag += 1.0 / (h * h)
                    rows.append(r)
                    cols.append(ni * N + nj)
                    vals.append(-1.0 / (h * h))
            rows.append(r)
            cols.append(r)
            vals.append(diag)
    K = sp.csc_matrix((vals, (rows, cols)), shape=(n, n))
    ev, _ = spla.eigs(K, k=9, sigma=0.01, which='LM')
    ev = np.sort(ev.real)
    ev = ev[ev > 1e-6]
    exact = []
    for m in range(6):
        for nn in range(6):
            v = (np.pi ** 2) * (m * m + nn * nn)
            if v > 1e-9:
                exact.append(v)
    exact = np.array(sorted(exact)[:8])
    return ev[:8], exact


def match_resonances(res_a, res_b, tol=TOPK_CONV):
    """Match each resonance in a to nearest in b; keep pairs < tol relative."""
    out = []
    if not res_b:
        return out
    for z in res_a:
        j = int(np.argmin([abs(z - w) for w in res_b]))
        w = res_b[j]
        rel = abs(z - w) / abs(z)
        if rel < tol:
            out.append((z, w, rel))
    return out


def decay_metrics(resonances):
    """Decay-rate gap observables from a list of complex k (Im k <= 0)."""
    g = np.sort(-np.asarray(resonances).imag)
    gaps = np.diff(g)
    if len(g) < 2:
        return {'n': len(g), 'gammas': g, 'G_lead': float('nan'),
                'G_max': float('nan'), 'G_max_interval': (float('nan'),
                                                           float('nan')),
                'G_max04': float('nan'), 'gaps': gaps}
    imax = int(np.argmax(gaps))
    low = g <= 0.4
    gl = g[low]
    g04 = float(np.max(np.diff(gl))) if len(gl) > 1 else float('nan')
    return {
        'n': int(len(g)),
        'gammas': g,
        'G_lead': float(g[1] - g[0]),
        'G_max': float(gaps[imax]),
        'G_max_interval': (float(g[imax]), float(g[imax + 1])),
        'G_max04': g04,
        'gaps': gaps,
    }


# ----------------------------------------------------------------------------
# 2. Pollicott-Ruelle references (Round 29 JSON + optional Round 31 Weyl JSON)
# ----------------------------------------------------------------------------
def _walk_numbers(obj, path='', hits=None):
    """Collect (path, float) for scalar numbers in a JSON object."""
    if hits is None:
        hits = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            _walk_numbers(v, path + '/' + str(k), hits)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk_numbers(v, path + '/' + str(i), hits)
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        hits.append((path, float(obj)))
    return hits


def load_pr_reference():
    path29 = os.path.join(HERE, 'round29_resonance_table.json')
    with open(path29) as fh:
        tab = json.load(fh)
    delta = float(tab['delta_AC_fixed'])
    ess = float(tab['H2A_essential_gap'])
    re_roots = [float(r['N40'][0]) for r in tab['H2A_p1_roots']
                 if float(r['N40'][0]) < delta - 1e-9]
    ess_check = delta - max(re_roots)
    principal = {}
    for r in tab['H2B_family_roots']:
        if r['family'] == 'principal':
            p = int(r['p'])
            if p not in principal or float(r['Delta_p']) < principal[p]:
                principal[p] = float(r['Delta_p'])
    ref = {
        'round29_path': 'round29_resonance_table.json',
        'delta_AC': delta,
        'Delta_ess': ess,
        'Delta_ess_recomputed': ess_check,
        'rightmost_nonleading_Re': max(re_roots),
        'Delta_p_principal': {str(p): principal[p]
                               for p in sorted(principal)},
        'Delta_re_to_half': delta - 0.5,
        'Delta_AB_round26': 0.28093411,
        'Delta_AC_round26': 0.45666,
    }
    # Round 30 finite-window reference values from its JSON, if present
    p30 = os.path.join(HERE, 'round30_cavity_ruelle_sweep.json')
    if os.path.exists(p30):
        with open(p30) as fh:
            t30 = json.load(fh)
        ref['round30_pr_reference'] = t30.get('pr_reference')
    # Optional Round 31 Weyl atlas
    p31 = os.path.join(HERE, 'round31_weyl_resonances.json')
    weyl = {'path': 'round31_weyl_resonances.json', 'present': False,
            'extracted_gap_like_values': {}, 'extracted_Re_values': {}}
    if os.path.exists(p31):
        weyl['present'] = True
        with open(p31) as fh:
            t31 = json.load(fh)
        nums = _walk_numbers(t31)
        for pth, val in nums:
            pl = pth.lower()
            if any(tok in pl for tok in ('delta', 'gap')) and 0.0 < val < 2.0:
                weyl['extracted_gap_like_values'][pth] = val
            if (any(tok in pl for tok in ('/s', '/re', '/real',
                                           '/n40', '/root'))
                    and 0.0 < val < 1.0):
                weyl['extracted_Re_values'][pth] = val
        weyl['top_level_keys'] = list(t31.keys()) if isinstance(t31, dict) else None
    ref['round31_weyl'] = weyl
    return ref


def pr_gap_list(pr):
    """Flat list of (label, value) PR gaps used for proximity tests."""
    out = [('Delta_5 (R29 principal p=5)', pr['Delta_p_principal']['5']),
           ('Delta_13 (R29 principal p=13)', pr['Delta_p_principal']['13']),
           ('Delta_7 (R29 principal p=7)', pr['Delta_p_principal']['7']),
           ('Delta_11 (R29 principal p=11)', pr['Delta_p_principal']['11']),
           ('Delta_AB (R26 finite window)', pr['Delta_AB_round26']),
           ('Delta_ess (R29 H2A)', pr['Delta_ess']),
           ('Delta_AC (R26 finite window)', pr['Delta_AC_round26'])]
    gv = pr['round31_weyl'].get('extracted_gap_like_values', {})
    for k in sorted(gv):
        out.append(('R31 Weyl ' + k, gv[k]))
    return out


# ----------------------------------------------------------------------------
# 3. Time-domain energy / passivity audit
# ----------------------------------------------------------------------------
def time_domain_energy_audit(apertures, N=36, dN=18, sigma=0.0):
    """Damped wave evolution on the FV grid; verifies monotone energy decay."""
    A0, K0, M0, mass0, coords0, h0, _, _ = build_open_cavity(
        N, dN, sigma, apertures)
    x0 = coords0[:, 0]
    y0 = coords0[:, 1]
    u0 = np.exp(-((x0 - 0.35) ** 2 + (y0 - 0.35) ** 2)
                 / (2.0 * 0.07 ** 2)).astype(complex)
    damp = np.where(y0 > 1.0,
                     8.0 * np.clip((y0 - 1.0) / 0.5, 0.0, 1.0) ** 2, 0.0)
    dt = 0.008
    u_prev = u0.copy()
    u = u0.copy()

    def energy(u, u_prev):
        ut = (u - u_prev) / dt
        return float(0.5 * np.real(np.vdot(ut, ut))
                      + 0.5 * np.real(np.vdot(u, K0 @ u)))

    ts, Es = [], []
    for step in range(1, 2501):
        Ku = K0 @ u
        u_new = (2.0 * u - u_prev - dt * dt * Ku
                  - damp * dt * (u - u_prev))
        u_prev, u = u, u_new
        if step % 250 == 0:
            ts.append(step * dt)
            Es.append(energy(u, u_prev))
    ts = np.array(ts)
    Es = np.array(Es)
    mask_fit = ts >= 2.0
    slope, _ = np.polyfit(ts[mask_fit], np.log(Es[mask_fit]), 1)
    return {
        't': [float(t) for t in ts],
        'E': [float(e) for e in Es],
        'monotone_decreasing': bool(np.all(np.diff(Es) < 0)),
        'rate': float(-slope),
        'gamma_eff': float(-slope / 2.0),
    }


# ----------------------------------------------------------------------------
# 4. Helpers for printing and JSON
# ----------------------------------------------------------------------------
def res_to_list(res):
    return [[float(z.real), float(z.imag)] for z in res]


def fmt_gammas(gammas):
    return ' '.join('%.5f' % g for g in gammas)


def analyze_geometry(label, apertures, N48_res, N36_res, do_pml=False,
                      do_kmax18=False):
    """Full analysis of one aperture configuration at N=48 and N=36."""
    res48 = N48_res['resonances']
    res36 = N36_res['resonances']
    # passivity / sign audit
    pos48 = [z for z in res48 if z.imag > 0.0]
    pos36 = [z for z in res36 if z.imag > 0.0]
    res48_np = [z for z in res48 if z.imag <= 0.0]
    res36_np = [z for z in res36 if z.imag <= 0.0]
    pairs = match_resonances(res48_np, res36_np, tol=TOPK_CONV)
    z48_conv = [p[0] for p in pairs]
    z36_conv = [p[1] for p in pairs]
    max_rel = max((p[2] for p in pairs), default=float('nan'))
    met48 = decay_metrics(z48_conv)
    met36 = decay_metrics(z36_conv)
    met48_raw = decay_metrics(res48_np)
    met36_raw = decay_metrics(res36_np)
    rel_gmax_grid = (abs(met36['G_max'] - met48['G_max'])
                      / met48['G_max'] * 100.0
                      if met48['G_max'] == met48['G_max']
                      and met48['G_max'] > 0 else float('nan'))
    out = {
        'label': label,
        'apertures': [[float(a), float(b)] for a, b in apertures],
        'total_width_float': float(sum(b - a for a, b in apertures)),
        'N48': {
            'unknowns': N48_res['unknowns'],
            'n_raw': len(res48),
            'n_positive_im': len(pos48),
            'runtime_s': N48_res['runtime_s'],
            'resonances': res_to_list(res48),
            'n_top_cols': N48_res['n_top_cols'],
            'aperture_overlap': N48_res['aperture_overlap'],
        },
        'N36': {
            'unknowns': N36_res['unknowns'],
            'n_raw': len(res36),
            'n_positive_im': len(pos36),
            'runtime_s': N36_res['runtime_s'],
            'resonances': res_to_list(res36),
            'n_top_cols': N36_res['n_top_cols'],
            'aperture_overlap': N36_res['aperture_overlap'],
        },
        'n_matched': len(pairs),
        'n48_nonpassive_excluded': len(pos48),
        'n36_nonpassive_excluded': len(pos36),
        'max_rel_diff': float(max_rel),
        'G_lead': met48['G_lead'],
        'G_max': met48['G_max'],
        'G_max_interval': list(met48['G_max_interval']),
        'G_max04': met48['G_max04'],
        'G_max_N36': met36['G_max'],
        'G_max04_N36': met36['G_max04'],
        'G_lead_N36': met36['G_lead'],
        'rel_G_max_grid_pct': float(rel_gmax_grid),
        'n_gammas': int(met48['n']),
        'G_max_raw': met48_raw['G_max'],
        'G_max04_raw': met48_raw['G_max04'],
        'G_max_N36_raw': met36_raw['G_max'],
        'gammas_N48_converged': [float(g) for g in met48['gammas']],
        'gaps_N48_converged': [float(g) for g in met48['gaps']],
        'gammas_N48_raw': [float(g) for g in met48_raw['gammas']],
        'gammas_N36_raw': [float(g) for g in met36_raw['gammas']],
    }
    if do_pml:
        pml = find_resonances(N_CONV, 24, 8.0, apertures, kmax=KMAX,
                               nk=NK_CONV, nshifts=NSHIFTS_CONV)
        pml_res = [z for z in pml['resonances'] if z.imag <= 0.0]
        pp = match_resonances(res36_np, pml_res, tol=TOPK_CONV)
        metp = decay_metrics([p[1] for p in pp])
        out['pml_variation'] = {
            'matched': len(pp),
            'n_base': len(res36_np),
            'max_rel_diff': float(max((p[2] for p in pp),
                                       default=float('nan'))),
            'G_max_base': met36['G_max'],
            'G_max_pml_alt': metp['G_max'],
            'rel_G_max_pct': float(
                abs(metp['G_max'] - met36['G_max']) / met36['G_max'] * 100.0)
            if met36['G_max'] > 0 else float('nan'),
            'runtime_s': pml['runtime_s'],
        }
    if do_kmax18:
        k18 = find_resonances(N_PROD, DN_PROD, SIGMA_PROD, apertures,
                               kmax=18.0, nk=40, nshifts=12)
        k18_res = [z for z in k18['resonances'] if z.imag <= 0.0]
        met18 = decay_metrics(k18_res)
        out['kmax18_control'] = {
            'n_raw': len(k18['resonances']),
            'runtime_s': k18['runtime_s'],
            'G_max': met18['G_max'],
            'G_max04': met18['G_max04'],
            'G_lead': met18['G_lead'],
            'factor_G_max': float(met18['G_max'] / met48['G_max'])
            if met48['G_max'] > 0 else float('nan'),
            'rel_G_max04_pct': float(
                abs(met18['G_max04'] - met48['G_max04'])
                / met48['G_max04'] * 100.0)
            if met48['G_max04'] > 0 else float('nan'),
            'gammas': [float(g) for g in met18['gammas']],
        }
    return out


def report_geometry(out, pr_gaps):
    print('\n--- %s ---' % out['label'])
    print('  apertures = %s'
          % ', '.join('[%.6f, %.6f]' % (a, b) for a, b in out['apertures']))
    print('  total width = %.9f; aperture overlap N48 = %.9f (N48 top cols=%d)'
          % (out['total_width_float'], out['N48']['aperture_overlap'],
             out['N48']['n_top_cols']))
    print('  N48: unknowns=%d, raw=%d, positive-Im=%d, %.1f s'
          % (out['N48']['unknowns'], out['N48']['n_raw'],
             out['N48']['n_positive_im'], out['N48']['runtime_s']))
    print('  N36: unknowns=%d, raw=%d, positive-Im=%d, %.1f s'
          % (out['N36']['unknowns'], out['N36']['n_raw'],
             out['N36']['n_positive_im'], out['N36']['runtime_s']))
    print('  matched within 2%%: %d/%d N48 resonances; max |dk|/|k| = %.3e'
          % (out['n_matched'], out['N48']['n_raw'], out['max_rel_diff']))
    print('  N48 converged gammas = ' + fmt_gammas(
        np.array(out['gammas_N48_converged'])))
    print('  metrics N48: G_lead=%.6e, G_max=%.5f between (%.5f,%.5f), '
          'G_max04=%.5f'
          % (out['G_lead'], out['G_max'], out['G_max_interval'][0],
             out['G_max_interval'][1], out['G_max04']))
    print('  metrics N36: G_lead=%.6e, G_max=%.5f, G_max04=%.5f'
          % (out['G_lead_N36'], out['G_max_N36'], out['G_max04_N36']))
    print('  N36/N48 G_max relative difference = %.3f%%'
          % out['rel_G_max_grid_pct'])
    nearest = min(pr_gaps, key=lambda kv: abs(kv[1] - out['G_max']))
    print('  nearest PR gap to G_max: %s = %.9f; abs diff = %.6f; '
          'relative deviation = %.2f%%'
          % (nearest[0], nearest[1], abs(nearest[1] - out['G_max']),
             abs(nearest[1] - out['G_max']) / nearest[1] * 100.0))
    for name, val in pr_gaps:
        print('    %-40s %.9f  G_max/PR=%.4f  rel dev=%.2f%%'
              % (name, val, out['G_max'] / val,
                 abs(val - out['G_max']) / val * 100.0))
    if 'pml_variation' in out:
        pv = out['pml_variation']
        print('  PML variation N36 (18,6)->(24,8): matched=%d/%d, '
              'max |dk|/|k|=%.3e, G_max %.5f -> %.5f (%.2f%%)'
              % (pv['matched'], pv['n_base'], pv['max_rel_diff'],
                 pv['G_max_base'], pv['G_max_pml_alt'],
                 pv['rel_G_max_pct']))
    if 'kmax18_control' in out:
        kc = out['kmax18_control']
        print('  kmax=18 control N48: raw=%d, G_max=%.5f (x%.2f), '
              'G_max04=%.5f (%.1f%% change), G_lead=%.6e'
              % (kc['n_raw'], kc['G_max'], kc['factor_G_max'],
                 kc['G_max04'], kc['rel_G_max04_pct'], kc['G_lead']))
    print('  PASSIVITY: N48 resonances with Im k>0 = %d; N36 = %d'
          % (out['N48']['n_positive_im'], out['N36']['n_positive_im']))


# ----------------------------------------------------------------------------
# 5. Main
# ----------------------------------------------------------------------------
def main():
    t_start = time.time()
    print('=' * 78)
    print('ROUND 31 TRACK 4 (H4A): 3-APERTURE GENERATION-N=2 2D OPEN CAVITY')
    print('vs MATCHED-TOTAL-WIDTH SINGLE APERTURE AND POLLICOTT-RUELLE GAPS')
    print('=' * 78)

    # ------------------------------------------------------------------
    print('\n[SECTION 0] EXACT GEOMETRY AND POLLICOTT-RUELLE REFERENCES')
    print('-' * 78)
    print('Cavity [0,1]^2, Neumann walls, apertures on y=1 into PML chimneys.')
    print('Generation N=2 deleted Berggren B-gaps (exact rationals):')
    for (lo, hi) in B_GAPS:
        print('  (%s, %s) = (%.9f, %.9f), width %s = %.9f'
              % (lo, hi, float(lo), float(hi), hi - lo, float(hi - lo)))
    print('Total 3-aperture width = %s + %s + %s = %s = %.12f'
          % (W_B1, W_B2, W_B3, W_TOT, float(W_TOT)))
    print('Matched-total-width single-aperture control: width %s, centred 5/12:'
          % W_TOT)
    print('  [%s, %s] = [%.9f, %.9f]'
          % (MATCHED_SINGLE[0], MATCHED_SINGLE[1],
             float(MATCHED_SINGLE[0]), float(MATCHED_SINGLE[1])))
    print('Single-aperture baseline (Round 30): w_B=1/6, [1/3,1/2]')
    print('PARITY ASSERTIONS: 3-ap total width == matched single width == %s:'
          % W_TOT)
    print('  %s' % (sum(Fraction(b - a) for a, b in B_GAPS)
                     == MATCHED_SINGLE[1] - MATCHED_SINGLE[0] == W_TOT))
    print('Discretisation: cell-centred FV, K u = k^2 M u, M=diag(s_y),')
    print('  s_y=1+i*sigma*((y-1)/d_pml)^2 in chimney; production N=%d dN=%d '
          'sigma=%.1f nk=%d nshifts=%d kmax=%.1f;'
          % (N_PROD, DN_PROD, SIGMA_PROD, NK_PROD, NSHIFTS_PROD, KMAX))
    print('  convergence N=%d dN=%d sigma=%.1f; matching tol %.0f%%.'
          % (N_CONV, DN_CONV, SIGMA_CONV, TOPK_CONV * 100))
    print('Observables: G_lead=gamma_(2)-gamma_(1); G_max=max consecutive '
          'gamma gap;')
    print('  G_max04=same restricted to gamma<=0.4.')

    pr = load_pr_reference()
    print('\nPollicott-Ruelle references:')
    print('  delta_AC (round29 JSON)              = %.12f'
          % pr['delta_AC'])
    print('  rightmost nonleading Re(s) (p=1)    = %.12f'
          % pr['rightmost_nonleading_Re'])
    print('  Delta_ess (round29 JSON)            = %.12f'
          % pr['Delta_ess'])
    print('  Delta_ess recomputed                 = %.12f (diff %.2e)'
          % (pr['Delta_ess_recomputed'],
             abs(pr['Delta_ess'] - pr['Delta_ess_recomputed'])))
    for p in sorted(pr['Delta_p_principal']):
        print('  Delta_%s (principal, p=%s)              = %.12f'
              % (p, p, pr['Delta_p_principal'][p]))
    print('  delta_AC - 1/2                      = %.12f'
          % pr['Delta_re_to_half'])
    print('  Delta_AB (Round26 finite window)    = %.8f'
          % pr['Delta_AB_round26'])
    print('  Delta_AC (Round26 finite window)    = %.5f'
          % pr['Delta_AC_round26'])
    weyl = pr['round31_weyl']
    if weyl['present']:
        print('  round31_weyl_resonances.json: PRESENT')
        print('    top-level keys: %s' % weyl.get('top_level_keys'))
        print('    gap-like values extracted: %d; Re-like values: %d'
              % (len(weyl['extracted_gap_like_values']),
                 len(weyl['extracted_Re_values'])))
        for k in sorted(weyl['extracted_gap_like_values']):
            print('    %s = %.12f' % (k, weyl['extracted_gap_like_values'][k]))
    else:
        print('  round31_weyl_resonances.json: NOT PRESENT at run time; '
              'Round 29 JSON is the sole PR source.')
    pr_gaps = pr_gap_list(pr)
    print('  PR gap set for proximity tests (%d values): %s'
          % (len(pr_gaps),
             ', '.join('%.6f' % v for _, v in sorted(pr_gaps,
                                                       key=lambda kv: kv[1]))))
    print('  NOTE: a PR gap is a constant independent of cavity geometry, so '
          'Pearson/Spearman')
    print('  between G_phys and a PR gap is undefined (zero variance).  We '
          'report (i) exact')
    print('  relative proximity to every PR gap and (ii) Pearson/Spearman of '
          'G_phys against')
    print('  aperture scale lambda separately for the 3-aperture and matched '
          'single-aperture families.')

    # ------------------------------------------------------------------
    print('\n[SECTION 1] SOLVER VALIDATION: CLOSED SQUARE + PASSIVITY')
    print('-' * 78)
    ev_cl, ex_cl = closed_square_check(N_CONV)
    rel_cl = np.abs(ev_cl - ex_cl) / ex_cl
    print('Closed Neumann square check (N=%d): max rel err k^2 vs '
          'pi^2(m^2+n^2) = %.5f' % (N_CONV, float(np.max(rel_cl))))
    print('  first 6 FD k^2:', ' '.join('%.4f' % v for v in ev_cl[:6]))
    print('  exact      k^2:', ' '.join('%.4f' % v for v in ex_cl[:6]))

    print('\nTime-domain energy audit (damped wave, N=%d, dt=0.008, 2500 '
          'steps, sponge in chimney):' % N_CONV)
    td3 = time_domain_energy_audit(
        fr_tuple_float(tuple((lo, hi) for lo, hi in B_GAPS)))
    tdm = time_domain_energy_audit(fr_tuple_float(MATCHED_SINGLE_APS))
    print('  3-aperture:    E(t=2..20)=%s'
          % ' '.join('%.1f' % e for e in td3['E']))
    print('                  monotone_decreasing=%s, rate=%.5f, '
          'gamma_eff=%.5f'
          % (td3['monotone_decreasing'], td3['rate'], td3['gamma_eff']))
    print('  matched single: E(t=2..20)=%s'
          % ' '.join('%.1f' % e for e in tdm['E']))
    print('                  monotone_decreasing=%s, rate=%.5f, '
          'gamma_eff=%.5f'
          % (tdm['monotone_decreasing'], tdm['rate'], tdm['gamma_eff']))
    print('  PASS (energy decreases monotonically in both): %s'
          % (td3['monotone_decreasing'] and tdm['monotone_decreasing']))

    # ------------------------------------------------------------------
    print('\n[SECTION 2] PRIMARY CONFIGURATIONS (N48 production, N36 check)')
    print('-' * 78)
    geoms = [
        ('A: 3-aperture Generation N=2 (B-gaps 1/20+1/6+1/15)',
         tuple((lo, hi) for lo, hi in B_GAPS), True, True),
        ('B: matched single aperture w_tot=17/60 centred 5/12',
         MATCHED_SINGLE_APS, True, True),
        ('C: single aperture w_B=1/6 [1/3,1/2] (Round-30 baseline)',
         (SINGLE_W6,), True, True),
    ]
    primary = {}
    for label, ap_frac, do_pml, do_k18 in geoms:
        ap = fr_tuple_float(ap_frac)
        r48 = find_resonances(N_PROD, DN_PROD, SIGMA_PROD, ap,
                               kmax=KMAX, nk=NK_PROD,
                               nshifts=NSHIFTS_PROD)
        r36 = find_resonances(N_CONV, DN_CONV, SIGMA_CONV, ap,
                               kmax=KMAX, nk=NK_CONV,
                               nshifts=NSHIFTS_CONV)
        out = analyze_geometry(label, ap, r48, r36, do_pml=do_pml,
                                do_kmax18=do_k18)
        primary[label[0]] = out
        report_geometry(out, pr_gaps)

    # Round-30 JSON reproduction check at single w_B=1/6
    p30 = os.path.join(HERE, 'round30_cavity_ruelle_sweep.json')
    repro = {'checked': False}
    if os.path.exists(p30):
        with open(p30) as fh:
            t30 = json.load(fh)
        e8 = [e for e in t30['sweep'] if e['m48'] == 8][0]
        ref = [complex(a, b) for a, b in e8['N48']['resonances']]
        got = [complex(a, b) for a, b in primary['C']['N48']['resonances']]
        rels = []
        for z in ref:
            j = int(np.argmin([abs(z - w) for w in got]))
            rels.append(abs(got[j] - z) / abs(z))
        repro = {
            'checked': True,
            'n_ref': len(ref),
            'n_got': len(got),
            'max_rel_diff': float(max(rels)) if rels else None,
            'round30_G_max': float(e8['G_max']),
            'round31_G_max': float(primary['C']['G_max']),
        }
        print('\n[CHECK] Round-30 N=48 single-aperture w_B=1/6 reproduction:')
        print('  n_ref=%d, n_got=%d, max relative |dk|/|k| = %.3e'
              % (len(ref), len(got), max(rels)))
        print('  Round30 G_max=%.5f, Round31 G_max=%.5f'
              % (e8['G_max'], primary['C']['G_max']))
        print('  PASS (<1e-5): %s' % ('YES' if max(rels) < 1e-5 else 'NO'))

    # ------------------------------------------------------------------
    print('\n[SECTION 3] SCALE SWEEP (N48 production + N36 convergence check)')
    print('-' * 78)
    print('Family S(lambda): 3 B-gaps scaled about their centres by lambda;')
    print('Family C(lambda): single aperture width lambda*17/60 centred 5/12.')
    print('Both families use identical production N=%d dN=%d sigma=%.1f nk=%d '
          'nshifts=%d and'
          % (N_PROD, DN_PROD, SIGMA_PROD, NK_PROD, NSHIFTS_PROD))
    print('convergence N=%d dN=%d sigma=%.1f; resonances accepted only if '
          'matched within %.0f%%.'
          % (N_CONV, DN_CONV, SIGMA_CONV, TOPK_CONV * 100))
    sweep_rows = []
    for lam in SWEEP_SCALES:
        ap3 = fr_tuple_float(scaled_3aperture(lam))
        apc = fr_tuple_float(matched_single(lam))
        w = float(W_TOT * lam)
        if lam == 1:
            o3 = primary['A']
            oc = primary['B']
        else:
            r48_3 = find_resonances(N_PROD, DN_PROD, SIGMA_PROD, ap3,
                                     kmax=KMAX, nk=NK_PROD,
                                     nshifts=NSHIFTS_PROD)
            r36_3 = find_resonances(N_CONV, DN_CONV, SIGMA_CONV, ap3,
                                     kmax=KMAX, nk=NK_CONV,
                                     nshifts=NSHIFTS_CONV)
            o3 = analyze_geometry('S(lambda=%s)' % lam, ap3, r48_3, r36_3)
            r48_c = find_resonances(N_PROD, DN_PROD, SIGMA_PROD, apc,
                                     kmax=KMAX, nk=NK_PROD,
                                     nshifts=NSHIFTS_PROD)
            r36_c = find_resonances(N_CONV, DN_CONV, SIGMA_CONV, apc,
                                     kmax=KMAX, nk=NK_CONV,
                                     nshifts=NSHIFTS_CONV)
            oc = analyze_geometry('C(lambda=%s)' % lam, apc, r48_c, r36_c)
        row = {
            'lambda': str(lam), 'lambda_float': float(lam),
            'total_width': w,
            'S_3aperture': o3,
            'C_single': oc,
            'G_max_shift_S_minus_C': o3['G_max'] - oc['G_max'],
            'rel_shift_pct': (o3['G_max'] - oc['G_max']) / oc['G_max']
            * 100.0 if oc['G_max'] > 0 else float('nan'),
        }
        sweep_rows.append(row)
        print('lambda=%.2f (total width=%.6f):' % (float(lam), w))
        for tag, o in (('3-ap', o3), ('matched single', oc)):
            print('  %-14s G_max=%.5f G_max04=%.5f G_lead=%.3e '
                  'n_matched=%d/%d max|dk|/|k|=%.2e '
                  'N36/N48 diff=%.2f%%'
                  % (tag, o['G_max'], o['G_max04'], o['G_lead'],
                     o['n_matched'], o['N48']['n_raw'], o['max_rel_diff'],
                     o['rel_G_max_grid_pct']))
        print('  shift S-C: G_max=%+.5f (%+.2f%%)'
              % (row['G_max_shift_S_minus_C'], row['rel_shift_pct']))

    lam_arr = np.array([r['lambda_float'] for r in sweep_rows])
    w_arr = np.array([r['total_width'] for r in sweep_rows])
    corr = {}
    print('\n[CORRELATION] over %d sweep scales (N48 converged):' % len(sweep_rows))
    for key, label in (('G_max', 'G_max'), ('G_max04', 'G_max04'),
                        ('G_lead', 'G_lead')):
        s_vals = np.array([r['S_3aperture'][key] for r in sweep_rows])
        c_vals = np.array([r['C_single'][key] for r in sweep_rows])
        try:
            prs, pps = pearsonr(lam_arr, s_vals)
            sps, pss = spearmanr(lam_arr, s_vals)
            prc, ppc = pearsonr(lam_arr, c_vals)
            spc, spc_p = spearmanr(lam_arr, c_vals)
            pr_sc, pp_sc = pearsonr(s_vals, c_vals)
            sp_sc, sp_sc_p = spearmanr(s_vals, c_vals)
        except Exception as exc:  # constant series
            prs = pps = sps = pss = prc = ppc = spc = spc_p = pr_sc = \
                pp_sc = sp_sc = sp_sc_p = float('nan')
            print('  correlation warning (%s): %s' % (label, exc))
        corr[key] = {
            '3ap_vs_lambda_pearson_r': float(prs),
            '3ap_vs_lambda_pearson_p': float(pps),
            '3ap_vs_lambda_spearman_rho': float(sps),
            '3ap_vs_lambda_spearman_p': float(pss),
            'single_vs_lambda_pearson_r': float(prc),
            'single_vs_lambda_pearson_p': float(ppc),
            'single_vs_lambda_spearman_rho': float(spc),
            'single_vs_lambda_spearman_p': float(spc_p),
            '3ap_vs_single_pearson_r': float(pr_sc),
            '3ap_vs_single_pearson_p': float(pp_sc),
            '3ap_vs_single_spearman_rho': float(sp_sc),
            '3ap_vs_single_spearman_p': float(sp_sc_p),
        }
        print('  %-8s 3-ap vs lambda: Pearson r=%+.6f (p=%.4g), '
              'Spearman rho=%+.6f (p=%.4g)'
              % (label, prs, pps, sps, pss))
        print('  %-8s single vs lambda: Pearson r=%+.6f (p=%.4g), '
              'Spearman rho=%+.6f (p=%.4g)'
              % (label, prc, ppc, spc, spc_p))
        print('  %-8s 3-ap vs matched single: Pearson r=%+.6f (p=%.4g), '
              'Spearman rho=%+.6f (p=%.4g)'
              % (label, pr_sc, pp_sc, sp_sc, sp_sc_p))

    # Round30 reference correlation with all 7 widths (from its JSON/output)
    r30_corr = {}
    if os.path.exists(p30):
        with open(p30) as fh:
            t30 = json.load(fh)
        w30 = np.array([e['w_B'] for e in t30['sweep']])
        g30 = np.array([e['G_max'] for e in t30['sweep']])
        g30_04 = np.array([e['G_max04'] for e in t30['sweep']])
        r_r = pearsonr(w30, g30)
        s_r = spearmanr(w30, g30)
        r_r04 = pearsonr(w30, g30_04)
        s_r04 = spearmanr(w30, g30_04)
        r30_corr = {
            'n': len(w30),
            'G_max_pearson_r': float(r_r[0]),
            'G_max_pearson_p': float(r_r[1]),
            'G_max_spearman_rho': float(s_r[0]),
            'G_max_spearman_p': float(s_r[1]),
            'G_max04_pearson_r': float(r_r04[0]),
            'G_max04_pearson_p': float(r_r04[1]),
            'G_max04_spearman_rho': float(s_r04[0]),
            'G_max04_spearman_p': float(s_r04[1]),
        }
        print('\nRound-30 reference (7 single-aperture widths, N48):')
        print('  G_max vs w_B: Pearson r=%+.6f (p=%.4g), Spearman rho=%+.6f '
              '(p=%.4g)'
              % (r_r[0], r_r[1], s_r[0], s_r[1]))
        print('  G_max04 vs w_B: Pearson r=%+.6f (p=%.4g), Spearman rho=%+.6f '
              '(p=%.4g)'
              % (r_r04[0], r_r04[1], s_r04[0], s_r04[1]))

    # ------------------------------------------------------------------
    print('\n[SECTION 4] H4A EVALUATION: 3-APERTURE vs MATCHED SINGLE CONTROL')
    print('-' * 78)
    A = primary['A']
    B = primary['B']
    C = primary['C']
    print('Primary N48 comparison:')
    print('  %-34s %10s %10s %10s %10s %10s'
          % ('geometry', 'G_max', 'G_max04', 'G_lead', 'G_max_N36',
             'grid diff%'))
    for o in (A, B, C):
        print('  %-34s %10.5f %10.5f %10.3e %10.5f %10.3f'
              % (o['label'][:34], o['G_max'], o['G_max04'], o['G_lead'],
                 o['G_max_N36'], o['rel_G_max_grid_pct']))
    print('Decay-gap shift A(3-ap) - B(matched single): G_max = %+.5f '
          '(%+.2f%%), G_max04 = %+.5f, G_lead = %+.3e'
          % (A['G_max'] - B['G_max'],
             (A['G_max'] - B['G_max']) / B['G_max'] * 100.0,
             A['G_max04'] - B['G_max04'], A['G_lead'] - B['G_lead']))
    print('Decay-gap shift A(3-ap) - C(single 1/6):     G_max = %+.5f '
          '(%+.2f%%), G_max04 = %+.5f, G_lead = %+.3e'
          % (A['G_max'] - C['G_max'],
             (A['G_max'] - C['G_max']) / C['G_max'] * 100.0,
             A['G_max04'] - C['G_max04'], A['G_lead'] - C['G_lead']))

    def min_rel_to_pr(o):
        return min(abs(v - o['G_max']) / v for _, v in pr_gaps)

    minA, minB, minC = min_rel_to_pr(A), min_rel_to_pr(B), min_rel_to_pr(C)
    print('\nMinimum relative deviation of G_max from any PR gap:')
    print('  A 3-aperture:      %.4f%%' % (minA * 100.0))
    print('  B matched single:  %.4f%%' % (minB * 100.0))
    print('  C single w_B=1/6:  %.4f%%' % (minC * 100.0))

    # Diffraction-artifact suppression metrics (pre-registered:
    # smaller is better for grid discrepancy and kmax drift)
    grid_A, grid_B = A['rel_G_max_grid_pct'], B['rel_G_max_grid_pct']
    kmax_A = A['kmax18_control']['factor_G_max']
    kmax_B = B['kmax18_control']['factor_G_max']
    kmax04_A = A['kmax18_control']['rel_G_max04_pct']
    kmax04_B = B['kmax18_control']['rel_G_max04_pct']
    pml_A = A['pml_variation']['rel_G_max_pct']
    pml_B = B['pml_variation']['rel_G_max_pct']
    print('\nDiffraction / finite-size stability metrics (A vs B):')
    print('  N36->N48 G_max rel diff:      A %.3f%%  vs  B %.3f%%  -> A '
          'better: %s' % (grid_A, grid_B, grid_A < grid_B))
    print('  kmax 14->18 G_max factor:     A x%.2f  vs  B x%.2f  -> A better: '
          '%s' % (kmax_A, kmax_B, kmax_A < kmax_B))
    print('  kmax 14->18 G_max04 rel diff: A %.1f%%  vs  B %.1f%%  -> A '
          'better: %s' % (kmax04_A, kmax04_B, kmax04_A < kmax04_B))
    print('  PML (18,6)->(24,8) G_max diff:A %.2f%%  vs  B %.2f%%  -> A '
          'better: %s' % (pml_A, pml_B, pml_A < pml_B))
    print('  N36 matching rate:            A %d/%d  vs  B %d/%d'
          % (A['n_matched'], A['N48']['n_raw'],
             B['n_matched'], B['N48']['n_raw']))

    suppress_supports = bool(grid_A < grid_B and kmax_A < kmax_B
                              and pml_A < pml_B)
    corr_supports = bool(minA < minB)
    print('\nH4A PRE-REGISTERED CRITERIA:')
    print('  (i) multi-scale escape suppresses finite-size 2D diffraction '
          'artifacts:')
    print('      requires A better than matched B on N36/N48 G_max diff, '
          'kmax drift, PML')
    print('      drift -> %s' % ('SUPPORTED' if suppress_supports
                                   else 'NOT SUPPORTED'))
    print('  (ii) multi-scale escape improves correspondence to PR spectrum:')
    print('      requires min relative PR deviation(A) < (B) and < (C) '
          '-> %s'
          % ('SUPPORTED' if (minA < minB and minA < minC)
             else 'NOT SUPPORTED'))
    print('  (iii) if either fails, H4A is FALSIFIED as stated -> %s'
          % ('FALSIFIED' if not (suppress_supports
                                  and minA < minB and minA < minC)
             else 'SUPPORTED'))
    print('  NOTE: Pearson/Spearman between G_phys and a constant PR gap is '
          'undefined;')
    print('  the sweep correlations above test how G_phys scales with aperture '
          'size,')
    print('  and the proximity table tests whether it approaches a PR gap.')

    # ------------------------------------------------------------------
    # Honest mechanism note
    print('\n[SECTION 5] MECHANISM / INTERPRETATION')
    print('-' * 78)
    print('At matched total aperture width %s, the 3-aperture boundary '
          'splits the' % W_TOT)
    print('escape into three ports of widths 1/20, 1/6, 1/15 on y=1: '
          '%.6f, %.6f, %.6f.'
          % (float(W_B1), float(W_B2), float(W_B3)))
    print('The two extra ports (1/20 and 1/15) are sub-cell at N36/N48 '
          'depending on')
    print('alignment: N48 h=%.6f, so 1/20=%.2f cells, 1/6=%.2f cells, '
          '1/15=%.2f cells;'
          % (1.0 / N_PROD, float(W_B1) * N_PROD, float(W_B2) * N_PROD,
             float(W_B3) * N_PROD))
    print('N36 h=%.6f: %.2f, %.2f, %.2f cells.  The top-face flux weighting is '
          'exact in'
          % (1.0 / N_CONV, float(W_B1) * N_CONV, float(W_B2) * N_CONV,
             float(W_B3) * N_CONV))
    print('area but sub-cell aperture placement/field variation is not resolved.')

    # ------------------------------------------------------------------
    json_path = os.path.join(HERE, 'round31_cavity_3aperture_2d.json')
    with open(json_path, 'w') as fh:
        json.dump({
            'script': 'round31_cavity_3aperture_2d.py',
            'date': '2026-12-31',
            'exact_geometry': {
                'B_gaps': [[str(a), str(b)] for a, b in B_GAPS],
                'widths': [str(W_B1), str(W_B2), str(W_B3)],
                'total_width': str(W_TOT),
                'matched_single': [str(MATCHED_SINGLE[0]),
                                    str(MATCHED_SINGLE[1])],
                'single_w_B': [str(SINGLE_W6[0]), str(SINGLE_W6[1])],
            },
            'settings': {
                'N_prod': N_PROD, 'dN_prod': DN_PROD,
                'sigma_prod': SIGMA_PROD, 'nk_prod': NK_PROD,
                'nshifts_prod': NSHIFTS_PROD,
                'N_conv': N_CONV, 'dN_conv': DN_CONV,
                'sigma_conv': SIGMA_CONV, 'nk_conv': NK_CONV,
                'nshifts_conv': NSHIFTS_CONV,
                'kmax': KMAX, 'match_tol': TOPK_CONV,
                'sweep_scales': [str(s) for s in SWEEP_SCALES],
            },
            'pr_reference': pr,
            'pr_gaps': [{'label': k, 'value': v} for k, v in pr_gaps],
            'closed_square_check': {
                'N': N_CONV,
                'max_rel_err_k2': float(np.max(rel_cl)),
                'fd_k2': [float(v) for v in ev_cl],
                'exact_k2': [float(v) for v in ex_cl],
            },
            'time_domain_audit': {'3aperture': td3,
                                    'matched_single': tdm},
            'round30_reproduction': repro,
            'primary': primary,
            'sweep': sweep_rows,
            'correlations': corr,
            'round30_reference_correlations': r30_corr,
            'h4a': {
                'min_rel_pr_dev_3aperture': minA,
                'min_rel_pr_dev_matched_single': minB,
                'min_rel_pr_dev_single_w6': minC,
                'diffraction_suppression_supported': suppress_supports,
                'pr_proximity_improved_A_vs_B': bool(minA < minB),
                'pr_proximity_improved_A_vs_all': bool(minA < minB
                                                         and minA < minC),
                'verdict': ('SUPPORTED'
                             if (suppress_supports and minA < minB
                                 and minA < minC)
                             else 'FALSIFIED'),
            },
        }, fh, indent=1)
    print('\nWrote JSON to %s' % json_path)
    print('Total runtime: %.1f s' % (time.time() - t_start))
    return 0


if __name__ == '__main__':
    sys.exit(main())
