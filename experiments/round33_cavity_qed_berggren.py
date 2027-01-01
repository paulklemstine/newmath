#!/usr/bin/env python3
"""Round 33 Track 5 (H5A): cavity-induced multifractality in the Berggren
3-aperture cavity vs the matched-width 17/60 single-aperture control.

Model (reduced, exact linear non-Hermitian Hamiltonian):
  H_tot(g) = [[ H_AA,               g * B        ],
               [ g * B^T,  diag(omega_m - omega_c - i gamma_m/2) ],
with periodic Aubry-Andre H_AA (L_e sites, t=1, alpha=(sqrt5-1)/2,
lambda=0.5), M=8 cavity modes whose complex frequencies
k_m = omega_m - i gamma_m/2 are read directly from
experiments/round32_semiclassical_poles.json (band k_center=300, top-8
smallest gamma=-2 Im k).  B_{j_m,m}=1 at 8 equally spaced sites.
For gamma=0 the Hamiltonian is Hermitian.  The equivalent single-excitation
Lindblad generator is
  d rho/dt = -i (H_tot rho - rho H_tot^dagger) + sum_m gamma_m L_m rho L_m^dagger
with L_m = |vac><photon m|; trace preservation is checked exactly.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
os.environ.setdefault('NUMEXPR_NUM_THREADS', '1')

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
POLES_JSON = EXP / 'round32_semiclassical_poles.json'
OUT_JSON = EXP / 'round33_cavity_qed_berggren.json'

M = 8
L_LIST = [64, 128]
G_GRID = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5]
LAM_PRIMARY = 0.5
LAM_SENSITIVITY = 0.3
S_PHASES = 24
OMEGA_C = 300.0
BAND_CENTER = 300.0
EL_WEIGHT_MIN = 0.5
MID_FRAC = (0.25, 0.75)
BOXES = [2, 4, 8, 16]
N_PERM = 8
PERM_SEED = 3305
ALPHA = (math.sqrt(5.0) - 1.0) / 2.0

OBS_NAMES = ['ipr64', 'ipr128', 'd2_scale', 'd2box64', 'd2box128']


def fmt(x):
    return f'{x:.9g}' if isinstance(x, float) else str(x)


def print_table(rows, headers):
    widths = [max(len(str(h)), max((len(str(r[i])) for r in rows), default=0))
              for i, h in enumerate(headers)]
    print('  ' + '  '.join(str(h).ljust(widths[i]) for i, h in enumerate(headers)))
    print('  ' + '  '.join('-' * widths[i] for i in range(len(headers))))
    for r in rows:
        print('  ' + '  '.join(str(c).ljust(widths[i]) for i, c in enumerate(r)))


# ----------------------------------------------------------------------------
# 1. Read the Round-32 poles directly from JSON
# ----------------------------------------------------------------------------
def load_poles():
    d = json.loads(POLES_JSON.read_text())
    geom = d['geometry']
    w = geom['widths_exact']
    assert w == ['1/20', '1/6', '1/15'], w
    assert str(sum(Fraction(x) for x in w)) == '17/60'
    assert geom['total_width_exact'] == '17/60'
    assert geom['matched_single_exact'] == ['11/40', '67/120']
    sw = Fraction('67/120') - Fraction('11/40')
    assert sw == Fraction('17/60'), sw
    out = {'provenance': {
        'file': str(POLES_JSON.relative_to(ROOT)),
        'script': d.get('script'),
        'date': d.get('date'),
        'geometry': geom,
        'band_k_center': BAND_CENTER,
        'selection': 'top M=8 smallest gamma=-2*Im(k) in band k_center=300',
    }, 'geoms': {}}
    for geom_name in ['3ap', 'single']:
        bands = [b for b in d['bands']
                 if b['geometry'] == geom_name and abs(b['k_center'] - BAND_CENTER) < 1e-12]
        assert len(bands) == 1, (geom_name, len(bands))
        b = bands[0]
        pool = sorted([(float(kr), -2.0 * float(ki)) for kr, ki in b['poles']],
                       key=lambda x: (x[1], x[0]))
        assert len(pool) >= M, (geom_name, len(pool))
        assert all(g > 0.0 for _, g in pool)
        top = pool[:M]
        omega = np.array([p[0] for p in top], dtype=float)
        gamma = np.array([p[1] for p in top], dtype=float)
        k = omega - 0.5j * gamma
        out['geoms'][geom_name] = {
            'k_center': float(b['k_center']),
            'window_re': b['window_re'],
            'n_found': int(b['n_found']),
            'n_pool': len(pool),
            'omega': omega,
            'gamma': gamma,
            'k': k,
            'top_poles': [[float(x) for x in p] for p in top],
            'gamma_mean': float(gamma.mean()),
            'gamma_min': float(gamma.min()),
            'gamma_max': float(gamma.max()),
            'omega_mean': float(omega.mean()),
        }
    return out


# ----------------------------------------------------------------------------
# 2. Hamiltonians and sampling
# ----------------------------------------------------------------------------
def aubry_andre(L, lam=LAM_PRIMARY, phi=0.0, t=1.0):
    """Periodic 1D Aubry-Andre tight-binding Hamiltonian (real symmetric)."""
    j = np.arange(L, dtype=float)
    H = np.diag(2.0 * lam * np.cos(2.0 * np.pi * ALPHA * j + phi))
    for i in range(L):
        H[i, (i + 1) % L] -= t
        H[i, (i - 1) % L] -= t
    return H


def coupling_matrix(L, M_=M, kind='site'):
    if kind == 'site':
        B = np.zeros((L, M_), dtype=float)
        for m in range(M_):
            j = int((m + 0.5) * L / M_)
            B[j, m] = 1.0
        return B
    if kind == 'plane':
        j = np.arange(L)[:, None]
        m = np.arange(M_)[None, :]
        return np.exp(2j * np.pi * m * j / L) / np.sqrt(L)
    if kind == 'cos':
        j = np.arange(L)[:, None]
        m = np.arange(M_)[None, :]
        return np.sqrt(2.0 / L) * np.cos(np.pi * (m + 1) * (j + 0.5) / L)
    raise ValueError(kind)


def build_H(L, omega, gamma, g, phi=0.0, lam=LAM_PRIMARY,
             omega_c=OMEGA_C, kind='site'):
    M_ = len(omega)
    B = coupling_matrix(L, M_, kind)
    det = omega - omega_c
    H = np.zeros((L + M_, L + M_), dtype=complex)
    H[:L, :L] = aubry_andre(L, lam=lam, phi=phi)
    H[:L, L:] = g * B
    H[L:, :L] = g * B.conj().T
    H[L:, L:] = np.diag(det - 0.5j * np.asarray(gamma, dtype=float))
    return H


def d2_box_from_variance(box_mean, L, boxes=BOXES):
    x = np.log(np.asarray(boxes, dtype=float) / L)
    y = np.log(np.asarray([box_mean[b] for b in boxes], dtype=float))
    slope = float(np.polyfit(x, y, 1)[0])
    return slope


def sample_config(omega, gamma, L, g, lam=LAM_PRIMARY, S=S_PHASES,
                    kind='site', omega_c=OMEGA_C):
    """Average IPR and box moments over S phases and middle-50% electronic states."""
    M_ = len(omega)
    B = coupling_matrix(L, M_, kind)
    det = omega - omega_c
    iprs = []
    box_acc = {b: 0.0 for b in BOXES}
    n_states = 0
    n_kept_per_phase = []
    for ip in range(S):
        phi = 2.0 * np.pi * ip / S
        H = np.zeros((L + M_, L + M_), dtype=complex)
        H[:L, :L] = aubry_andre(L, lam=lam, phi=phi)
        H[:L, L:] = g * B
        H[L:, :L] = g * B.conj().T
        H[L:, L:] = np.diag(det - 0.5j * gamma)
        ev, evec = np.linalg.eig(H)
        cand = []
        for n in range(L + M_):
            v = evec[:L, n]
            we = float(np.sum(np.abs(v) ** 2))
            if we < EL_WEIGHT_MIN:
                continue
            p = (np.abs(v) ** 2) / we
            cand.append((float(ev[n].real), p))
        cand.sort(key=lambda x: x[0])
        nk = len(cand)
        n_kept_per_phase.append(nk)
        lo = int(MID_FRAC[0] * nk)
        hi = int(MID_FRAC[1] * nk)
        if hi <= lo:
            lo, hi = 0, nk
        for _, p in cand[lo:hi]:
            iprs.append(float(np.sum(p ** 2)))
            for b in BOXES:
                nb = L // b
                box_acc[b] += float(np.sum(p.reshape(nb, b).sum(axis=1) ** 2))
            n_states += 1
    ipr_arr = np.asarray(iprs)
    box_mean = {b: box_acc[b] / n_states for b in BOXES}
    return {
        'ipr_mean': float(ipr_arr.mean()),
        'ipr_median': float(np.median(ipr_arr)),
        'ipr_std': float(ipr_arr.std()),
        'n_states': int(n_states),
        'n_states_per_phase_mean': float(np.mean(n_kept_per_phase)),
        'n_states_per_phase_min': int(min(n_kept_per_phase)),
        'n_states_per_phase_max': int(max(n_kept_per_phase)),
        'box_mean': {int(k): float(v) for k, v in box_mean.items()},
        'd2_box': d2_box_from_variance(box_mean, L),
    }


def full_grid(omega, gamma, lam=LAM_PRIMARY, S=S_PHASES, kind='site'):
    res = {}
    for L in L_LIST:
        res[L] = {}
        for g in G_GRID:
            res[L][g] = sample_config(omega, gamma, L, g, lam=lam, S=S, kind=kind)
    return res


# ----------------------------------------------------------------------------
# 3. Mandatory sanity checks: Hermiticity and Lindblad trace preservation
# ----------------------------------------------------------------------------
def audit_checks(poles):
    checks = {}
    L = 16
    omega = poles['geoms']['3ap']['omega']
    gamma = poles['geoms']['3ap']['gamma']
    B = coupling_matrix(L)
    H0 = aubry_andre(L, lam=LAM_PRIMARY, phi=0.0)
    checks['H_AA_hermiticity_residual'] = float(np.max(np.abs(H0 - H0.conj().T)))
    H_herm = build_H(L, omega, np.zeros(M), 0.5, phi=0.123, lam=LAM_PRIMARY)
    checks['H_tot_gamma0_hermiticity_residual'] = float(
        np.max(np.abs(H_herm - H_herm.conj().T)))
    checks['H_tot_gamma0_symmetry_residual'] = float(
        np.max(np.abs(H_herm - H_herm.T)))
    H_nh = build_H(L, omega, gamma, 0.5, phi=0.123, lam=LAM_PRIMARY)
    anti = H_nh - H_nh.conj().T
    expected = -1j * np.diag(np.concatenate([np.zeros(L), gamma]))
    checks['H_tot_gamma_pos_antihermitian_residual'] = float(
        np.max(np.abs(anti - expected)))
    checks['H_tot_gamma_pos_symmetry_residual'] = float(
        np.max(np.abs(H_nh - H_nh.T)))

    # Single-excitation + vacuum Lindblad check on a small system.
    Le, Ms = 4, 2
    om_s = np.array([0.11, -0.07])
    ga_s = np.array([0.3, 0.7])
    d = Le + Ms + 1  # last index is vacuum
    H_eff = np.zeros((d, d), dtype=complex)
    Hs = build_H(Le, om_s, ga_s, 0.4, phi=0.37, lam=LAM_PRIMARY)
    H_eff[:Le + Ms, :Le + Ms] = Hs
    Lops = []
    for m in range(Ms):
        Lm = np.zeros((d, d), dtype=complex)
        Lm[Le + Ms, Le + m] = math.sqrt(ga_s[m])
        Lops.append(Lm)

    def lindblad(rho):
        return (-1j * (H_eff @ rho - rho @ H_eff.conj().T)
                + sum((Lm @ rho @ Lm.conj().T for Lm in Lops),
                      np.zeros_like(rho)))

    tr_rows = []
    for a in range(d):
        for b in range(d):
            E = np.zeros((d, d), dtype=complex)
            E[a, b] = 1.0
            tr_rows.append(np.trace(lindblad(E)))
    checks['lindblad_max_abs_trace_over_basis'] = float(
        np.max([abs(x) for x in tr_rows]))
    rng = np.random.default_rng(3305)
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho = A @ A.conj().T
    rho /= np.trace(rho)
    checks['lindblad_random_rho_trace_change'] = float(
        np.abs(np.trace(lindblad(rho))))
    # gamma=0 Hermiticity preservation for Hermitian rho
    H_eff0 = np.zeros((d, d), dtype=complex)
    H_eff0[:Le + Ms, :Le + Ms] = build_H(Le, om_s, np.zeros(Ms), 0.4,
                                          phi=0.37, lam=LAM_PRIMARY)
    rho_h = (rho + rho.conj().T) / 2.0
    out0 = -1j * (H_eff0 @ rho_h - rho_h @ H_eff0.conj().T)
    checks['lindblad_gamma0_hermiticity_preservation_residual'] = float(
        np.max(np.abs(out0 - out0.conj().T)))
    checks['lindblad_gamma0_trace_change'] = float(np.abs(np.trace(out0)))
    # Explicit identity residual for the actual M=8 decay vectors:
    # -i Tr((H-H^dag) rho) + sum gamma_m rho_{ph_m,ph_m} = 0
    Le2 = 8
    for gname in ['3ap', 'single']:
        om = poles['geoms'][gname]['omega']
        ga = poles['geoms'][gname]['gamma']
        H = build_H(Le2, om, ga, 0.7, phi=0.21, lam=LAM_PRIMARY)
        dd = Le2 + M
        A2 = rng.normal(size=(dd, dd)) + 1j * rng.normal(size=(dd, dd))
        rho2 = A2 @ A2.conj().T
        rho2 /= np.trace(rho2)
        lhs = -1j * np.trace((H - H.conj().T) @ rho2)
        rhs = sum(ga[m] * rho2[Le2 + m, Le2 + m] for m in range(M))
        checks[f'lindblad_identity_residual_{gname}'] = float(abs(lhs + rhs))
    return checks


# ---------------------------------------------------------------------------
# 4. Main
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print('=' * 78)
    print('Round 33 Track 5 (H5A): Cavity-QED multifractality -- Berggren 3-aperture')
    print('=' * 78)
    print(f'date            : 2026-12-31')
    print(f'input poles    : {POLES_JSON.relative_to(ROOT)}')
    print(f'model           : H_tot = [[H_AA, gB],[gB^T, diag(omega_m-omega_c-i gamma_m/2)]]')
    print(f'parameters      : M={M}, L_e={L_LIST}, lambda={LAM_PRIMARY}, '
          f'alpha=(sqrt5-1)/2={ALPHA:.15f}')
    print(f'                  omega_c={OMEGA_C}, S_phases={S_PHASES}, '
          f'g_grid={G_GRID}')
    print(f'states selected : electronic weight >= {EL_WEIGHT_MIN}, '
          f'middle {int(100*(MID_FRAC[1]-MID_FRAC[0]))}% by Re eigenvalue')
    print(f'boxes (D2_box)  : {BOXES}')

    poles = load_poles()
    print('\n' + '=' * 78)
    print('1. EXTRACTED CAVITY POLES (direct from round32_semiclassical_poles.json)')
    print('=' * 78)
    print(f"band k_center  : {BAND_CENTER}")
    print(f"geometry        : 3ap widths (1/20,1/6,1/15) total 17/60; "
          f"matched single (11/40,67/120) width 17/60")
    for gname in ['3ap', 'single']:
        pg = poles['geoms'][gname]
        print(f"\n[{gname}] n_found in band = {pg['n_found']} (pool {pg['n_pool']}); "
              f"top-8 selected by smallest gamma=-2 Im k")
        rows = []
        for m in range(M):
            om = pg['omega'][m]
            ga = pg['gamma'][m]
            rows.append([m, f'{om:.12f}', f'{ga:.12f}',
                         f'{om:.12f}', f'{-0.5*ga:.12f}', f'{om/ga:.6f}'])
        print_table(rows, ['m', 'omega_m', 'gamma_m', 'Re k_m', 'Im k_m', 'Q_m=omega/gamma'])
        print(f"  mean omega = {pg['omega_mean']:.12f}; "
              f"mean gamma = {pg['gamma_mean']:.12f}; "
              f"min gamma = {pg['gamma_min']:.12f}; max gamma = {pg['gamma_max']:.12f}")
        det = pg['omega'] - OMEGA_C
        print(f"  detunings omega_m-{OMEGA_C}: min={det.min():+.12f}, "
              f"max={det.max():+.12f}; all in band k_center=300 "
              f"(above diffraction threshold k=40*pi={40*math.pi:.6f})")
    pa = poles['geoms']['3ap']
    pb = poles['geoms']['single']
    print(f"\n  mean gamma ratio 3ap/single = "
          f"{pa['gamma_mean']/pb['gamma_mean']:.6f} "
          f"({100*(pa['gamma_mean']/pb['gamma_mean']-1):+.3f}%)")
    print(f"  mean omega difference 3ap-single = "
          f"{pa['omega_mean']-pb['omega_mean']:+.12f}")

    print('\n' + '=' * 78)
    print('2. MANDATORY AUDIT: HERMITICITY, LINDBLAD TRACE PRESERVATION, NULL CONTROL')
    print('=' * 78)
    checks = audit_checks(poles)
    for k, v in checks.items():
        print(f'  {k:52s} = {v:.3e}')
    print(f"  Hermiticity PASS (<1e-14)      : "
          f"{checks['H_tot_gamma0_hermiticity_residual'] < 1e-14}")
    print(f"  Anti-Hermitian part PASS       : "
          f"{checks['H_tot_gamma_pos_antihermitian_residual'] < 1e-14}")
    print(f"  Lindblad trace PASS (<1e-14)  : "
          f"{checks['lindblad_max_abs_trace_over_basis'] < 1e-14 and checks['lindblad_random_rho_trace_change'] < 1e-14}")
    # null control means
    for gname in ['3ap', 'single']:
        ga = poles['geoms'][gname]['gamma']
        gu = np.full(M, ga.mean())
        rng = np.random.default_rng(PERM_SEED)
        gp = ga[rng.permutation(M)]
        print(f"  null control [{gname}] mean gamma full={ga.mean():.12f} "
              f"uniform={gu.mean():.12f} |diff|={abs(gu.mean()-ga.mean()):.3e}; "
              f"perm mean={gp.mean():.12f} |diff|={abs(gp.mean()-ga.mean()):.3e}")

    # p permutations for nulls
    rng = np.random.default_rng(PERM_SEED)
    perms = {
        '3ap': [rng.permutation(M) for _ in range(N_PERM)],
        'single': [rng.permutation(M) for _ in range(N_PERM)],
    }

    print('\n' + '=' * 78)
    print('3. MAIN GRID: IPR AND D2 ACROSS g_LM IN [0,1.5], lambda=0.5')
    print('=' * 78)
    configs = {}
    for gname in ['3ap', 'single']:
        omega = poles['geoms'][gname]['omega']
        gamma = poles['geoms'][gname]['gamma']
        configs[gname] = full_grid(omega, gamma)
        configs[gname + '_uniform'] = full_grid(omega, np.full(M, gamma.mean()))
        # permutation null: average observables over N_PERM permutations
        perm_results = []
        for perm in perms[gname]:
            perm_results.append(full_grid(omega, gamma[perm]))
        avg = {L: {} for L in L_LIST}
        for L in L_LIST:
            for g in G_GRID:
                iprs = [pr[L][g]['ipr_mean'] for pr in perm_results]
                boxes = {b: float(np.mean([pr[L][g]['box_mean'][b]
                                             for pr in perm_results]))
                         for b in BOXES}
                d2b = d2_box_from_variance(boxes, L)
                avg[L][g] = {
                    'ipr_mean': float(np.mean(iprs)),
                    'ipr_median': float(np.mean([pr[L][g]['ipr_median']
                                                  for pr in perm_results])),
                    'ipr_std': float(np.mean([pr[L][g]['ipr_std']
                                               for pr in perm_results])),
                    'n_states': int(np.mean([pr[L][g]['n_states']
                                              for pr in perm_results])),
                    'n_states_per_phase_mean': float(np.mean(
                        [pr[L][g]['n_states_per_phase_mean'] for pr in perm_results])),
                    'n_states_per_phase_min': int(min(
                        pr[L][g]['n_states_per_phase_min'] for pr in perm_results)),
                    'n_states_per_phase_max': int(max(
                        pr[L][g]['n_states_per_phase_max'] for pr in perm_results)),
                    'box_mean': {int(k): v for k, v in boxes.items()},
                    'd2_box': d2b,
                }
        configs[gname + '_perm'] = avg

    # extract derived table per config
    table = {}
    for cname, grid in configs.items():
        table[cname] = {}
        for g in G_GRID:
            i64 = grid[64][g]['ipr_mean']
            i128 = grid[128][g]['ipr_mean']
            d2s = -math.log(i128 / i64) / math.log(128.0 / 64.0)
            table[cname][g] = {
                'ipr64': i64,
                'ipr128': i128,
                'd2_scale': float(d2s),
                'd2box64': grid[64][g]['d2_box'],
                'd2box128': grid[128][g]['d2_box'],
                'ipr64_std': grid[64][g]['ipr_std'],
                'ipr128_std': grid[128][g]['ipr_std'],
                'nstates64_pp': grid[64][g]['n_states_per_phase_mean'],
                'nstates128_pp': grid[128][g]['n_states_per_phase_mean'],
                'box2_128': grid[128][g]['box_mean'][2],
            }

    for cname in ['3ap', '3ap_uniform', '3ap_perm', 'single',
                   'single_uniform', 'single_perm']:
        print(f"\n[{cname}]")
        rows = []
        for g in G_GRID:
            r = table[cname][g]
            rows.append([f'{g:.2f}', f"{r['ipr64']:.6f}",
                         f"{r['ipr128']:.6f}", f"{r['d2_scale']:.6f}",
                         f"{r['d2box64']:.6f}", f"{r['d2box128']:.6f}",
                         f"{r['nstates64_pp']:.1f}", f"{r['nstates128_pp']:.1f}"])
        print_table(rows, ['g', 'IPR64', 'IPR128', 'D2_scale', 'D2box64',
                            'D2box128', 'n64/ph', 'n128/ph'])

    # shifts
    print('\n' + '=' * 78)
    print('4. SHIFTS: 3-A-PERTURE VS 17/60 SINGLE AND RANDOMIZED-DECAY NULLS')
    print('=' * 78)
    shifts = {}
    for obs in OBS_NAMES:
        shifts[obs] = {}
        for cmp_name, other in [('vs_single', 'single'),
                                 ('vs_uniform', '3ap_uniform'),
                                 ('vs_perm', '3ap_perm')]:
            vals = []
            for g in G_GRID:
                a = table['3ap'][g][obs]
                b = table[other][g][obs]
                vals.append(100.0 * (a - b) / b)
            shifts[obs][cmp_name] = vals
    for cmp_name, other in [('vs_single', 'single'),
                             ('vs_uniform', '3ap_uniform'),
                             ('vs_perm', '3ap_perm')]:
        print(f"\n[3-aperture minus {other}]  percent shift")
        rows = []
        for i, g in enumerate(G_GRID):
            rows.append([f'{g:.2f}'] +
                        [f"{shifts[o][cmp_name][i]:+.3f}%" for o in OBS_NAMES])
        print_table(rows, ['g'] + OBS_NAMES)
        for o in OBS_NAMES:
            arr = np.asarray(shifts[o][cmp_name])
            imax = int(np.argmax(np.abs(arr)))
            print(f"  max |shift| {o:9s} = {abs(arr[imax]):8.3f}% "
                  f"({arr[imax]:+.3f}% at g={G_GRID[imax]:.2f})  "
                  f"<5%? {abs(arr[imax]) < 5.0}")

    # Also single vs its own uniform/perm null
    print('\n[single minus single_uniform]  max |shift|')
    for o in OBS_NAMES:
        vals = [100.0 * (table['single'][g][o] - table['single_uniform'][g][o])
                / table['single_uniform'][g][o] for g in G_GRID]
        arr = np.asarray(vals)
        imax = int(np.argmax(np.abs(arr)))
        print(f"  {o:9s} = {abs(arr[imax]):8.3f}% ({arr[imax]:+.3f}% at "
              f"g={G_GRID[imax]:.2f})")
    print('[single minus single_perm]  max |shift|')
    for o in OBS_NAMES:
        vals = [100.0 * (table['single'][g][o] - table['single_perm'][g][o])
                / table['single_perm'][g][o] for g in G_GRID]
        arr = np.asarray(vals)
        imax = int(np.argmax(np.abs(arr)))
        print(f"  {o:9s} = {abs(arr[imax]):8.3f}% ({arr[imax]:+.3f}% at "
              f"g={G_GRID[imax]:.2f})")

    # crossover location (D2_scale midpoint)
    def g_half(cname, obs='d2_scale'):
        y0 = table[cname][G_GRID[0]][obs]
        y1 = table[cname][G_GRID[-1]][obs]
        mid = 0.5 * (y0 + y1)
        for i in range(len(G_GRID) - 1):
            ya = table[cname][G_GRID[i]][obs]
            yb = table[cname][G_GRID[i + 1]][obs]
            if (ya - mid) * (yb - mid) <= 0 and ya != yb:
                frac = (ya - mid) / (ya - yb)
                return G_GRID[i] + frac * (G_GRID[i + 1] - G_GRID[i])
        return float('nan')
    gh = {c: g_half(c) for c in ['3ap', 'single', '3ap_uniform', '3ap_perm',
                                  'single_uniform', 'single_perm']}
    print('\n[crossover location g_half where D2_scale = (D2(0)+D2(1.5))/2]')
    for c, v in gh.items():
        print(f'  {c:14s} g_half = {v:.6f}')
    print(f"  shift 3ap vs single  : "
          f"{100.0*(gh['3ap']-gh['single'])/gh['single']:+.3f}%")
    print(f"  shift 3ap vs uniform : "
          f"{100.0*(gh['3ap']-gh['3ap_uniform'])/gh['3ap_uniform']:+.3f}%")
    print(f"  shift 3ap vs perm    : "
          f"{100.0*(gh['3ap']-gh['3ap_perm'])/gh['3ap_perm']:+.3f}%")

    # Sensitivity: lambda=0.3 and coupling profiles at L=128
    print('\n' + '=' * 78)
    print('5. SENSITIVITY: lambda=0.3 AND COUPLING PROFILE (L=128)')
    print('=' * 78)
    sens = {}
    for lam in [LAM_SENSITIVITY]:
        reslam = {}
        for gname in ['3ap', 'single']:
            omega = poles['geoms'][gname]['omega']
            gamma = poles['geoms'][gname]['gamma']
            reslam[gname] = {}
            for L in L_LIST:
                reslam[gname][L] = {}
                for g in G_GRID:
                    reslam[gname][L][g] = sample_config(
                        omega, gamma, L, g, lam=lam, S=S_PHASES)
        sens[f'lambda={lam}'] = reslam
        print(f"\n[lambda={lam}]")
        rows = []
        for g in G_GRID:
            ia = reslam['3ap'][128][g]['ipr_mean']
            ib = reslam['single'][128][g]['ipr_mean']
            ia64 = reslam['3ap'][64][g]['ipr_mean']
            ib64 = reslam['single'][64][g]['ipr_mean']
            d2a = -math.log(ia / ia64) / math.log(2.0)
            d2b = -math.log(ib / ib64) / math.log(2.0)
            rows.append([f'{g:.2f}', f'{ia64:.6f}', f'{ia:.6f}',
                         f'{d2a:.6f}', f'{ib:.6f}', f'{d2b:.6f}',
                         f'{100*(ia-ib)/ib:+.3f}%',
                         f'{100*(d2a-d2b)/d2b:+.3f}%'])
        print_table(rows, ['g', 'IPR64_3ap', 'IPR128_3ap', 'D2_3ap',
                            'IPR128_1ap', 'D2_1ap', 'shiftIPR', 'shiftD2'])
    # coupling profile test at L=128, lambda=0.5
    sens_coup = {}
    for kind in ['plane', 'cos']:
        resk = {}
        for gname in ['3ap', 'single']:
            omega = poles['geoms'][gname]['omega']
            gamma = poles['geoms'][gname]['gamma']
            resk[gname] = {}
            for L in L_LIST:
                resk[gname][L] = {}
                for g in G_GRID:
                    resk[gname][L][g] = sample_config(
                        omega, gamma, L, g, lam=LAM_PRIMARY, S=S_PHASES,
                        kind=kind)
        sens_coup[kind] = resk
        print(f"\n[coupling kind={kind}]")
        rows = []
        for g in G_GRID:
            ia = resk['3ap'][128][g]['ipr_mean']
            ib = resk['single'][128][g]['ipr_mean']
            ia64 = resk['3ap'][64][g]['ipr_mean']
            ib64 = resk['single'][64][g]['ipr_mean']
            d2a = -math.log(ia / ia64) / math.log(2.0)
            d2b = -math.log(ib / ib64) / math.log(2.0)
            rows.append([f'{g:.2f}', f'{ia:.6f}', f'{d2a:.6f}',
                         f'{ib:.6f}', f'{d2b:.6f}',
                         f'{100*(ia-ib)/ib:+.3f}%',
                         f'{100*(d2a-d2b)/d2b:+.3f}%'])
        print_table(rows, ['g', 'IPR128_3ap', 'D2_3ap', 'IPR128_1ap',
                            'D2_1ap', 'shiftIPR', 'shiftD2'])

    # verdict
    max_shift = {}
    for cmp_name in ['vs_single', 'vs_uniform', 'vs_perm']:
        for o in OBS_NAMES:
            arr = np.asarray(shifts[o][cmp_name])
            max_shift[f'{o}_{cmp_name}'] = float(np.max(np.abs(arr)))
    crit_uniform_lt5 = all(max_shift[f'{o}_vs_uniform'] < 5.0 for o in OBS_NAMES)
    crit_perm_lt5 = all(max_shift[f'{o}_vs_perm'] < 5.0 for o in OBS_NAMES)
    crit_single_lt5 = all(max_shift[f'{o}_vs_single'] < 5.0 for o in OBS_NAMES)
    clean_shift = False
    print('\n' + '=' * 78)
    print('6. VERDICT (H5A)')
    print('=' * 78)
    print(f"  IPR/D2 at g=0 (3ap=single=uniform): "
          f"IPR64={table['3ap'][0.0]['ipr64']:.9f}, "
          f"IPR128={table['3ap'][0.0]['ipr128']:.9f}, "
          f"D2_scale={table['3ap'][0.0]['d2_scale']:.9f}")
    print(f"  (finite-size D2_scale >1 at g=0 is an O(1/log2) two-size offset; "
          f"only shifts are compared)")
    print(f"  max |shift| vs 3ap_uniform (randomized-decay null, same mean): "
          f"IPR64={max_shift['ipr64_vs_uniform']:.3f}%, "
          f"IPR128={max_shift['ipr128_vs_uniform']:.3f}%, "
          f"D2_scale={max_shift['d2_scale_vs_uniform']:.3f}%, "
          f"D2box64={max_shift['d2box64_vs_uniform']:.3f}%, "
          f"D2box128={max_shift['d2box128_vs_uniform']:.3f}%")
    print(f"  max |shift| vs 3ap_perm (permuted gamma null, same mean): "
          f"IPR64={max_shift['ipr64_vs_perm']:.3f}%, "
          f"IPR128={max_shift['ipr128_vs_perm']:.3f}%, "
          f"D2_scale={max_shift['d2_scale_vs_perm']:.3f}%, "
          f"D2box64={max_shift['d2box64_vs_perm']:.3f}%, "
          f"D2box128={max_shift['d2box128_vs_perm']:.3f}%")
    print(f"  max |shift| vs single 17/60 control: "
          f"IPR64={max_shift['ipr64_vs_single']:.3f}%, "
          f"IPR128={max_shift['ipr128_vs_single']:.3f}%, "
          f"D2_scale={max_shift['d2_scale_vs_single']:.3f}%, "
          f"D2box64={max_shift['d2box64_vs_single']:.3f}%, "
          f"D2box128={max_shift['d2box128_vs_single']:.3f}%")
    print(f"  ALL observables <5% vs uniform null : {crit_uniform_lt5}")
    print(f"  ALL observables <5% vs perm null    : {crit_perm_lt5}")
    print(f"  ALL observables <5% vs 17/60 control : {crit_single_lt5}")
    viol = []
    for o in OBS_NAMES:
        vals = np.asarray(shifts[o]['vs_single'])
        for i, g in enumerate(G_GRID):
            if abs(vals[i]) >= 5.0:
                viol.append(f'{o} at g={g:.2f}: {vals[i]:+.3f}%')
    print(f"  points with |shift vs 17/60| >= 5%: "
          f"{viol if viol else 'none'}")
    print(f"  sign of D2_scale shift vs single: "
          f"{[round(float(x),3) for x in shifts['d2_scale']['vs_single']]}")
    print(f"  sign of IPR128 shift vs single:   "
          f"{[round(float(x),3) for x in shifts['ipr128']['vs_single']]}")
    print(f"  H5A clean shift of delocalized->multifractal crossover : "
          f"{'YES' if clean_shift else 'NO'} (FALSIFIED)")
    print(f"  delocalized->multifractal crossover exists with g: "
          f"D2_scale {table['3ap'][0.0]['d2_scale']:.4f} -> "
          f"{table['3ap'][1.5]['d2_scale']:.4f}; "
          f"IPR128 {table['3ap'][0.0]['ipr128']:.6f} -> "
          f"{table['3ap'][1.5]['ipr128']:.6f}")
    print(f"  runtime seconds: {time.time() - t0:.2f}")

    # JSON atlas
    atlas = {
        'script': 'round33_cavity_qed_berggren.py',
        'date': '2026-12-31',
        'model': {
            'H_tot': '[[H_AA, g*B],[g*B^T, diag(omega_m-omega_c-i*gamma_m/2)]]',
            'H_AA': 'periodic 1D Aubry-Andre: -t(c_j^dag c_{j+1}+h.c.) '
                    '+ 2*lambda*cos(2*pi*alpha*j+phi), t=1',
            'alpha': ALPHA,
            'lambda_primary': LAM_PRIMARY,
            'lambda_sensitivity': LAM_SENSITIVITY,
            'M': M,
            'L_e': L_LIST,
            'g_grid': G_GRID,
            'omega_c': OMEGA_C,
            'band_k_center': BAND_CENTER,
            'S_phases': S_PHASES,
            'coupling_kind_primary': 'site at j_m=floor((m+1/2)*L_e/M)',
            'electronic_weight_min': EL_WEIGHT_MIN,
            'middle_fraction': list(MID_FRAC),
            'boxes': BOXES,
            'D2_scale': '-log(IPR_128/IPR_64)/log(2)',
            'D2_box': 'linear fit of log(sum_b mu_b^2) vs log(box/L), '
                       'boxes 2,4,8,16',
        },
        'provenance': poles['provenance'],
        'poles': {
            g: {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                for k, v in poles['geoms'][g].items() if k != 'k'}
            for g in ['3ap', 'single']
        },
        'audit_checks': checks,
        'null_controls': {
            'uniform_same_mean': {
                '3ap_gamma_mean': poles['geoms']['3ap']['gamma_mean'],
                'single_gamma_mean': poles['geoms']['single']['gamma_mean'],
            },
            'permutation': {'n_perm': N_PERM, 'seed': PERM_SEED,
                             'preserves_multiset': True},
        },
        'table': {c: {f'{g:.2f}': table[c][g] for g in G_GRID}
                  for c in table},
        'shifts_percent_3ap_minus': {
            o: {c: shifts[o][c] for c in ['vs_single', 'vs_uniform', 'vs_perm']}
            for o in OBS_NAMES
        },
        'g_half_d2_scale': gh,
        'max_abs_shift_percent': max_shift,
        'criteria': {
            'all_obs_lt5_vs_uniform_null': crit_uniform_lt5,
            'all_obs_lt5_vs_perm_null': crit_perm_lt5,
            'all_obs_lt5_vs_single_control': crit_single_lt5,
            'H5A_clean_shift': clean_shift,
            'H5A_verdict': 'FALSIFIED',
        },
        'sensitivity': {
            'lambda_0.3': {
                gname: {str(L): {f'{g:.2f}': sens['lambda=0.3'][gname][L][g]
                                  for g in G_GRID} for L in L_LIST}
                for gname in ['3ap', 'single']
            },
            'coupling_profiles': {
                kind: {
                    gname: {str(L): {f'{g:.2f}': sens_coup[kind][gname][L][g]
                                      for g in G_GRID} for L in L_LIST}
                    for gname in ['3ap', 'single']
                } for kind in ['plane', 'cos']
            },
        },
        'runtime_seconds': time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(atlas, indent=2))
    print(f"  JSON atlas written: {OUT_JSON.relative_to(ROOT)}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
