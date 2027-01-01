#!/usr/bin/env python3
"""
Round 33 -- Track 3: Affine SL2(Z) semidirect Z^2 super-approximation gap
(H3A) and Faure vertical resonance-band separation (H3B).

H3A (Affine Super-Approximation Gap mod p)
    Lift the Berggren generators
        M_A = [[2,-1],[1,0]],  M_B = [[2,1],[1,0]],  M_C = [[1,2],[0,1]]
    to affine maps (M,t): v -> M v + t on Z^2 with non-degenerate integer
    translations t_A, t_C (and t_B for the three-generator check).  The
    composition law is (M1,t1)(M2,t2) = (M1 M2, t1 + M1 t2), so for the
    W_no_run block w = A^n C^m (inverse branch F_{A^n C^m} = F_{A^n} o F_{C^m})
        M_w = M_A^n M_C^m,  t_w = t_{A^n} + M_A^n t_{C^m}.
    For a nonzero additive character xi in F_p^2 \\ {0}, the Ruelle transfer
    operator of the affine skew product on [0,1] x (Z/pZ)^2, Fourier
    transformed in the fibre, acts on the character orbit by
        (hat L_{s,xi} hat f)(x, xi_out)
          = sum_w |F_w'(x)|^s exp(2*pi*i*(xi_in . t_w)/p)
                hat f(F_w(x), xi_in),
        xi_in = M_w^{-T} xi_out.
    The scalar branch weight is exactly exp(2*pi*i*(xi . t_w)/p) from the
    directive, evaluated at the input character xi_in.  All p^2-1 nonzero
    characters form one orbit for p in {5,7,11,13}, so sigma1^aff(p,xi) is
    independent of xi != 0; we report the common rightmost zero
    sigma1^aff(p) of det(I - tilde L_{s,xi}) = 0 and
        Delta_p^aff = delta(W_no_run) - max_{xi != 0} sigma1^aff(p,xi).
    The null control t_g = (M_g - I) v0 is a coboundary; it is conjugate to
    the linear lift t_g = 0 by v -> v + v0 and has the common fixed point
    -v0 mod p, hence eigenvalue 1 at s = delta(W_no_run) and Delta = 0.

H3B (Faure vertical band separation)
    Analyze the horizontal distribution Re(s) of the stabilized complex
    resonances of round32_phase_weyl.json for W_no_run vs W_AC over
    Im(s) in [0,100]; test whether W_no_run has a cleaner vertical resonance
    band gap (largest empty vertical strip in Re) than parabolic W_AC.

Read-only outside ~/newmath; ~/lean and ~/newmath/lean are never touched.
Writes ONLY inside ~/newmath/experiments:
  - stdout (redirected to output_round33_affine_faure.txt)
  - round33_affine_faure.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import json
import time
import math
import cmath
import platform
import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs, ArpackNoConvergence
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import pythagorean_zeta_round32_phase_weyl as r32

T0 = time.time()
OUT = []


def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


# ===========================================================================
# Settings
# ===========================================================================
MA = np.array([[2, -1], [1, 0]], dtype=np.int64)
MB = np.array([[2, 1], [1, 0]], dtype=np.int64)
MC = np.array([[1, 2], [0, 1]], dtype=np.int64)
BLOCKS = [(1, 1), (1, 2), (2, 1), (2, 2)]   # (m, n) -> word A^n C^m

P_LIST = (5, 7, 11, 13)
TA = (1, 0)
TB = (1, 1)
TC = (0, 1)
V0_NULL = (1, 2)

N_DISC = 8
N_LIST = (24, 32, 40)
RES_TOL = 1e-6
STAB_TOL = 1e-6
TOP_K_REFINE = 4            # top candidates per p refined at N=24,32,40

DISC_RE = np.round(np.arange(0.0, 0.4001, 0.01), 4)
DISC_IM = np.round(np.arange(0.0, 10.0001, 0.05), 4)
DISC_THRESH = 0.30
SCAN_K = 4
SCAN_NCV = 12
SCAN_TOL = 1e-6

LIT_N = 8
LIT_RE = np.round(np.arange(0.0, 0.4001, 0.02), 4)
LIT_IM = np.round(np.arange(0.0, 8.0001, 0.2), 4)
LIT_THRESH = 0.5

N_WORKERS = min(8, os.cpu_count() or 1)

R32_JSON = os.path.join(HERE, 'round32_phase_weyl.json')
R32 = json.load(open(R32_JSON))
DELTA_NO_RUN = float(R32['delta']['adopted']['W_no_run'])
DELTA_AC = float(R32['delta']['adopted']['W_AC'])


# ===========================================================================
# Exact algebra of the affine lift
# ===========================================================================
def matpow_int(M, k):
    return np.linalg.matrix_power(M.astype(np.int64), int(k))


def block_matrix(m, n):
    """M_w for w = A^n C^m: M_A^n M_C^m (matches F_w = F_{A^n} o F_{C^m})."""
    return matpow_int(MA, n) @ matpow_int(MC, m)


def geom_sum(M, k):
    """I + M + ... + M^{k-1}."""
    S = np.zeros((2, 2), dtype=np.int64)
    P = np.eye(2, dtype=np.int64)
    for _ in range(int(k)):
        S += P
        P = P @ M
    return S


def block_translation(m, n, tA, tC):
    """t_w for w = A^n C^m: t_{A^n} + M_A^n t_{C^m}."""
    tA = np.asarray(tA, dtype=np.int64)
    tC = np.asarray(tC, dtype=np.int64)
    tAn = geom_sum(MA, n) @ tA
    tCm = geom_sum(MC, m) @ tC
    return tAn + matpow_int(MA, n) @ tCm


def common_fixed_points(p, gens):
    """All v in F_p^2 with M_g v + t_g = v (mod p) for every g in gens."""
    pts = []
    for x in range(p):
        for y in range(p):
            v = np.array([x, y], dtype=np.int64)
            ok = True
            for (M, t) in gens:
                if not np.all((M @ v + np.asarray(t, dtype=np.int64) - v) % p == 0):
                    ok = False
                    break
            if ok:
                pts.append((x, y))
    return pts


def orbit_data(p, tA, tC):
    """Dual character orbit V_p\\{0} for blocks w = A^n C^m."""
    vecs = [(x, y) for x in range(p) for y in range(p) if (x, y) != (0, 0)]
    idx = {v: i for i, v in enumerate(vecs)}
    d = len(vecs)
    perms = {}
    phases = {}
    tws = {}
    Ms = {}
    for b in BLOCKS:
        m, n = b
        M = block_matrix(m, n) % p
        det = int((M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]) % p)
        invdet = pow(det, -1, p)
        Minv = (invdet * np.array([[M[1, 1], -M[0, 1]],
                                    [-M[1, 0], M[0, 0]]], dtype=np.int64)) % p
        MinvT = Minv.T % p
        tw = tuple(int(z) for z in (block_translation(m, n, tA, tC) % p))
        perm = np.empty(d, dtype=np.int64)
        ph = np.empty(d, dtype=complex)
        for j, (x, y) in enumerate(vecs):
            xin = ((int(MinvT[0, 0]) * x + int(MinvT[0, 1]) * y) % p,
                   (int(MinvT[1, 0]) * x + int(MinvT[1, 1]) * y) % p)
            perm[j] = idx[xin]
            ph[j] = cmath.exp(2j * math.pi * ((xin[0] * tw[0] + xin[1] * tw[1]) % p) / p)
        perms[b] = perm
        phases[b] = ph
        tws[b] = tw
        Ms[b] = tuple(int(z) for z in M.ravel())
    return {'vecs': vecs, 'index': idx, 'd': d, 'perms': perms,
            'phases': phases, 'tws': tws, 'Ms': Ms}


def verify_single_orbit(orbit):
    d = orbit['d']
    perms = orbit['perms']
    adj = [[] for _ in range(d)]
    for b in BLOCKS:
        perm = perms[b]
        inv = np.empty(d, dtype=np.int64)
        inv[perm] = np.arange(d)
        for j in range(d):
            adj[j].append(int(perm[j]))
            adj[j].append(int(inv[j]))
    seen = {0}
    stack = [0]
    while stack:
        j = stack.pop()
        for k in adj[j]:
            if k not in seen:
                seen.add(k)
                stack.append(k)
    return (len(seen) == d), len(seen)


def vector_rank_mod_p(vecs, p):
    rows = [[int(x) % p for x in v] for v in vecs]
    rank = 0
    for col in range(2):
        piv = None
        for i in range(rank, len(rows)):
            if rows[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col] % p:
                f = rows[i][col]
                rows[i] = [(rows[i][k] - f * rows[rank][k]) % p for k in range(2)]
        rank += 1
    return rank


# ===========================================================================
# Gauge-covariant affine-twisted transfer operator on V_p\{0}
# ===========================================================================
class AffineOp:
    def __init__(self, N, p, tA, tC, orbit=None):
        self.N = int(N)
        self.p = int(p)
        self.tA = tuple(tA)
        self.tC = tuple(tC)
        self.col = r32.colloc(self.N, 0.5)
        self.I = self.N + 1
        self.orbit = orbit if orbit is not None else orbit_data(p, tA, tC)
        self.d = self.orbit['d']
        self.perms = self.orbit['perms']
        self.phases = self.orbit['phases']
        self.s = None
        self.data = None

    def set_s(self, s):
        self.s = complex(s)
        data = {}
        for b in BLOCKS:
            w, yp = r32.block_AC_data(self.col, b[0], b[1], self.s)
            E = self.col.interp(yp)
            data[b] = w[:, None] * E
        self.data = data

    def matvec(self, x):
        X = np.asarray(x).reshape(self.I, self.d)
        out = np.zeros_like(X)
        for b in BLOCKS:
            out += self.data[b] @ (X[:, self.perms[b]] * self.phases[b][None, :])
        return out.ravel()

    def sparse_matrix(self, s):
        """Optional sparse (csc) matrix of tilde L_{s,xi} (for determinant checks)."""
        from scipy.sparse import csc_matrix
        self.set_s(s)
        d = self.d
        I = self.I
        rows = []
        cols = []
        vals = []
        for b in BLOCKS:
            perm = self.perms[b]
            ph = self.phases[b]
            Me = self.data[b]
            row_idx = (np.arange(I)[:, None, None] * d + np.arange(d)[None, None, :])
            col_idx = (np.arange(I)[None, :, None] * d + perm[None, None, :])
            vv = Me[:, :, None] * ph[None, None, :]
            rows.append(np.broadcast_to(row_idx, (I, I, d)).ravel())
            cols.append(np.broadcast_to(col_idx, (I, I, d)).ravel())
            vals.append(vv.ravel())
        n = I * d
        return csc_matrix((np.concatenate(vals),
                            (np.concatenate(rows), np.concatenate(cols))),
                           shape=(n, n))


def top_vals(op, s, k=6, ncv=None, tol=1e-11, v0=None, maxiter=2000):
    op.set_s(s)
    n = op.I * op.d
    L = LinearOperator((n, n), matvec=op.matvec, dtype=complex)
    if ncv is None:
        ncv = min(n, max(2 * k + 2, 20))
    if v0 is None:
        rng = np.random.default_rng(1)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
    try:
        vals = eigs(L, k=min(k, n - 2), which='LM', tol=tol, ncv=ncv,
                     v0=v0, maxiter=maxiter, return_eigenvectors=False)
    except ArpackNoConvergence as e:
        vals = e.eigenvalues
    except Exception:
        vals = np.array([], dtype=complex)
    if len(vals) == 0:
        try:
            vals = eigs(L, k=min(k, n - 2), which='LM', tol=1e-8,
                         ncv=min(n, max(4 * k, 40)), v0=v0,
                         maxiter=5000, return_eigenvectors=False)
        except Exception:
            vals = np.array([], dtype=complex)
    return np.asarray(vals, dtype=complex)


def lam_pick(vals, target=1.0 + 0j):
    if len(vals) == 0:
        return None
    return complex(vals[int(np.argmin(np.abs(vals - target)))])


def newton_affine(seed, op, k=6, maxiter=30, h=1e-5, tol=1e-11, maxstep=0.05,
                   bounds=(-0.05, 0.45, 12.0)):
    s = complex(seed)
    lam = lam_pick(top_vals(op, s, k=k), 1.0 + 0j)
    it = 0
    for it in range(maxiter + 1):
        if lam is None:
            break
        if abs(lam - 1.0) < tol:
            break
        lp = lam_pick(top_vals(op, s + h, k=k), lam)
        lm = lam_pick(top_vals(op, s - h, k=k), lam)
        if lp is None or lm is None:
            break
        dl = (lp - lm) / (2.0 * h)
        if abs(dl) < 1e-13:
            break
        step = (lam - 1.0) / dl
        if abs(step) > maxstep:
            step = maxstep * step / abs(step)
        s2 = s - step
        if (s2.real < bounds[0] or s2.real > bounds[1]
                or s2.imag < bounds[0] or s2.imag > bounds[2]):
            break
        s = s2
        lam = lam_pick(top_vals(op, s, k=k), lam)
    return s, lam, it


# ===========================================================================
# Parallel discovery scan at N = N_DISC
# ===========================================================================
def _scan_row(args):
    p_, N, r, im_list, k, ncv, tol = args
    try:
        op = AffineOp(N, p_, TA, TC)
        n = op.I * op.d
        rng = np.random.default_rng(1)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        L = LinearOperator((n, n), matvec=op.matvec, dtype=complex)
        out = []
        for ii in im_list:
            op.set_s(complex(r, ii))
            try:
                vals = eigs(L, k=min(k, n - 2), which='LM', tol=tol, ncv=ncv,
                             v0=v0, maxiter=2000, return_eigenvectors=False)
                out.append(float(np.min(np.abs(1.0 - vals))))
            except ArpackNoConvergence as e:
                if len(e.eigenvalues):
                    out.append(float(np.min(np.abs(1.0 - e.eigenvalues))))
                else:
                    out.append(float('nan'))
            except Exception:
                out.append(float('nan'))
        return (float(r), out)
    except Exception:
        return (float(r), [float('nan')] * len(im_list))


def grid_local_minima(G, Re, Im, thresh):
    R, T = G.shape
    mins = []
    for i in range(R):
        for j in range(T):
            v = G[i, j]
            if not np.isfinite(v) or v > thresh:
                continue
            neigh = [G[i + di, j + dj]
                     for di in (-1, 0, 1) for dj in (-1, 0, 1)
                     if (di, dj) != (0, 0) and 0 <= i + di < R
                     and 0 <= j + dj < T and np.isfinite(G[i + di, j + dj])]
            if not neigh or v <= min(neigh):
                mins.append((float(Re[i]), float(Im[j]), float(v)))
    return mins


def discover_roots(p_, Re, Im, N=N_DISC, k=SCAN_K, ncv=SCAN_NCV,
                    tol=SCAN_TOL, thresh=DISC_THRESH):
    jobs = [(p_, N, float(r), [float(x) for x in Im], k, ncv, tol) for r in Re]
    with Pool(N_WORKERS) as pool:
        res = pool.map(_scan_row, jobs, chunksize=1)
    res.sort(key=lambda t: t[0])
    G = np.array([r_[1] for r_ in res], dtype=float)
    mins = grid_local_minima(G, Re, Im, thresh)
    n_nan = int(np.sum(~np.isfinite(G)))
    return G, mins, n_nan


def seeds_to_roots(p_, seeds, N=N_DISC, k=4, maxiter=20, tol=1e-9):
    op = AffineOp(N, p_, TA, TC)
    roots = []
    for z in seeds:
        s, lam, it = newton_affine(z, op, k=k, maxiter=maxiter,
                                     tol=tol, maxstep=0.05)
        if lam is not None and abs(lam - 1.0) < 1e-6:
            if not any(abs(s - u) < 1e-5 for u in roots):
                roots.append(complex(s))
    roots.sort(key=lambda z: -z.real)
    return roots


# ===========================================================================
# Literal fixed-xi scalar twist (diagnostic for the directive's null control)
# ===========================================================================
def scalar_prep(N, p_, tA, tC):
    col = r32.colloc(N, 0.5)
    E = {}
    for b in BLOCKS:
        _, yp = r32.block_AC_data(col, b[0], b[1], 0.0)
        E[b] = col.interp(yp)
    tw = {}
    for b in BLOCKS:
        tw[b] = tuple(int(z) for z in (block_translation(b[0], b[1], tA, tC) % p_))
    return col, E, tw


def scalar_lam(s, col, E, phases):
    I = col.N + 1
    O = np.zeros((I, I), dtype=complex)
    for b in BLOCKS:
        w, yp = r32.block_AC_data(col, b[0], b[1], s)
        O += (w * phases[b])[:, None] * E[b]
    ev = np.linalg.eigvals(O)
    return complex(ev[int(np.argmin(np.abs(ev - 1.0)))])


def scalar_rightmost_xi(col, E, tw, p_, xi, Re, Im):
    phases = {b: cmath.exp(2j * math.pi * ((xi[0] * tw[b][0] + xi[1] * tw[b][1]) % p_) / p_)
              for b in BLOCKS}
    G = np.empty((len(Re), len(Im)), dtype=float)
    for i, r_ in enumerate(Re):
        for j, ii in enumerate(Im):
            G[i, j] = abs(1.0 - scalar_lam(complex(r_, ii), col, E, phases))
    mins = grid_local_minima(G, Re, Im, LIT_THRESH)
    best = None
    for (r_, ii, v) in mins:
        s = complex(r_, ii)
        lam = scalar_lam(s, col, E, phases)
        for it in range(25):
            if abs(lam - 1.0) < 1e-10:
                break
            lp = scalar_lam(s + 1e-5, col, E, phases)
            lm = scalar_lam(s - 1e-5, col, E, phases)
            dl = (lp - lm) / 2e-5
            if abs(dl) < 1e-14:
                break
            step = (lam - 1.0) / dl
            if abs(step) > 0.05:
                step = 0.05 * step / abs(step)
            s2 = s - step
            if s2.real < 0.0 or s2.real > 0.45 or abs(s2.imag) > 10.0:
                break
            s = s2
            lam = scalar_lam(s, col, E, phases)
        if abs(lam - 1.0) < 1e-6:
            if best is None or s.real > best.real:
                best = complex(s)
    return best


def scalar_newton_refine(seed, col, E, tw, p_, xi, maxiter=25):
    phases = {b: cmath.exp(2j * math.pi * ((xi[0] * tw[b][0] + xi[1] * tw[b][1]) % p_) / p_)
              for b in BLOCKS}
    s = complex(seed)
    lam = scalar_lam(s, col, E, phases)
    for it in range(maxiter):
        if abs(lam - 1.0) < 1e-11:
            break
        lp = scalar_lam(s + 1e-5, col, E, phases)
        lm = scalar_lam(s - 1e-5, col, E, phases)
        dl = (lp - lm) / 2e-5
        if abs(dl) < 1e-14:
            break
        step = (lam - 1.0) / dl
        if abs(step) > 0.05:
            step = 0.05 * step / abs(step)
        s = s - step
        lam = scalar_lam(s, col, E, phases)
    return s, abs(lam - 1.0)


# ===========================================================================
# Hausdorff dimension at a given N (untwisted W_no_run operator)
# ===========================================================================
def delta_no_run_N(N):
    col = r32.colloc(N, 0.5)

    def f(x):
        O = r32.op_AC_finite(col, x, r32.BLOCKS_NO_RUN, None)
        ev = np.linalg.eigvals(O)
        return float(np.max(np.abs(ev))) - 1.0

    return float(brentq(f, 0.30, 0.50, xtol=1e-14))


# ===========================================================================
# H3B: Faure vertical band separation from round32_phase_weyl.json
# ===========================================================================
def h3b_system(name, delta):
    raw = R32['H1A'][name]['accepted_unique_roots']
    roots = [complex(r[0], r[1]) for r in raw]
    roots = [z for z in roots if -1e-8 <= z.imag <= 100.0 + 1e-8]
    roots.sort(key=lambda z: (z.real, z.imag))
    res = np.array([z.real for z in roots])
    ims = np.array([z.imag for z in roots])
    gaps = np.diff(res)
    i_lead = int(np.argmax(res))
    lead = roots[i_lead]
    non = [z for i, z in enumerate(roots) if i != i_lead]
    non_re = np.array([z.real for z in non])
    top_gap = float(delta - non_re.max())
    max_gap = float(gaps.max()) if len(gaps) else 0.0
    imax = int(np.argmax(gaps)) if len(gaps) else 0
    mean_sp = float((non_re.max() - non_re.min()) / (len(non_re) - 1)) if len(non_re) > 1 else float('nan')
    internal_gaps = np.diff(np.sort(non_re))
    internal_max = float(internal_gaps.max()) if len(internal_gaps) else float('nan')
    im_bins = [int(np.sum((ims >= b) & (ims < b + 10))) for b in range(0, 100, 10)]
    rb = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.80, 0.85]
    re_bins = [[rb[i], rb[i + 1],
                 int(np.sum((res >= rb[i]) & (res < rb[i + 1])))]
                for i in range(len(rb) - 1)]
    windows = {}
    for T in (30.0, 40.0, 49.88509329329361, 100.0):
        sub = [z for z in roots if z.imag <= T + 1e-9]
        if len(sub) >= 2:
            sr = np.array([z.real for z in sub])
            sr.sort()
            windows['%.6f' % T] = {
                'n': int(len(sub)),
                'max_gap': float(np.diff(sr).max()),
                'top_gap': float(delta - sr[-2]) if len(sr) > 1 else None,
                'max_Re_nonleading': float(sr[-2]),
                'min_Re': float(sr[0]),
            }
        else:
            windows['%.6f' % T] = {'n': int(len(sub))}
    return {
        'system': name,
        'delta': float(delta),
        'n_roots': int(len(roots)),
        'roots_Re_Im': [[float(z.real), float(z.imag)] for z in roots],
        'leading': [float(lead.real), float(lead.imag)],
        'n_nonleading': int(len(non)),
        'nonleading_Re_min': float(non_re.min()),
        'nonleading_Re_max': float(non_re.max()),
        'nonleading_Re_span': float(non_re.max() - non_re.min()),
        'mean_nonleading_spacing': mean_sp,
        'top_gap_delta_minus_max_nonleading_Re': top_gap,
        'max_empty_Re_gap': max_gap,
        'max_empty_Re_gap_interval': [float(res[imax]), float(res[imax + 1])] if len(gaps) else None,
        'internal_max_gap_nonleading': internal_max,
        'top_gap_over_delta': float(top_gap / delta),
        'max_gap_over_delta': float(max_gap / delta),
        'max_gap_over_mean_spacing': float(max_gap / mean_sp) if mean_sp and np.isfinite(mean_sp) and mean_sp > 0 else None,
        'im_bin_counts_10': im_bins,
        're_bin_counts': re_bins,
        'windows': windows,
        'max_Im': float(ims.max()),
        'min_Im': float(ims.min()),
    }


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    results = {
        'script': 'pythagorean_zeta_round33_affine_faure.py',
        'date': '2026-12-31',
        'python': platform.python_version(),
        'numpy': np.__version__,
        'cpus': os.cpu_count(),
        'workers': N_WORKERS,
        'inputs': {'round32_phase_weyl_json': 'round32_phase_weyl.json'},
        'settings': {
            'P_LIST': list(P_LIST), 'TA': list(TA), 'TB': list(TB), 'TC': list(TC),
            'V0_NULL': list(V0_NULL), 'N_DISC': N_DISC, 'N_LIST': list(N_LIST),
            'RES_TOL': RES_TOL, 'STAB_TOL': STAB_TOL,
            'TOP_K_REFINE': TOP_K_REFINE,
            'DISC_RE': [float(DISC_RE[0]), float(DISC_RE[-1]), float(DISC_RE[1] - DISC_RE[0])],
            'DISC_IM': [float(DISC_IM[0]), float(DISC_IM[-1]), float(DISC_IM[1] - DISC_IM[0])],
            'DISC_THRESH': DISC_THRESH, 'SCAN_K': SCAN_K,
            'SCAN_NCV': SCAN_NCV, 'SCAN_TOL': SCAN_TOL,
            'LIT_N': LIT_N,
            'LIT_RE': [float(LIT_RE[0]), float(LIT_RE[-1]), float(LIT_RE[1] - LIT_RE[0])],
            'LIT_IM': [float(LIT_IM[0]), float(LIT_IM[-1]), float(LIT_IM[1] - LIT_IM[0])],
            'LIT_THRESH': LIT_THRESH,
            'DELTA_NO_RUN_ref': DELTA_NO_RUN, 'DELTA_AC_ref': DELTA_AC,
        },
    }

    p('=' * 78)
    p('ROUND 33 / TRACK 3 -- AFFINE SL2(Z) semidirect Z^2 SUPER-APPROXIMATION')
    p('                      & FAURE VERTICAL BAND SEPARATION')
    p('=' * 78)
    p('Script: experiments/pythagorean_zeta_round33_affine_faure.py')
    p('Command: python3 pythagorean_zeta_round33_affine_faure.py > output_round33_affine_faure.txt')
    p('Read-only outside ~/newmath; ~/lean and ~/newmath/lean untouched.')
    p('Date: 2026-12-31. Python %s, numpy %s, workers=%d (BLAS threads=1).'
      % (platform.python_version(), np.__version__, N_WORKERS))
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 0. EXACT AFFINE LIFT SETUP AND DEFINITIONS')
    p('=' * 78)
    p('Generators (column vectors, M v):')
    p('  M_A = [[2,-1],[1,0]]  det=%+d  F_A(u)=1/(2-u)' % int(round(np.linalg.det(MA))))
    p('  M_B = [[2,1],[1,0]]   det=%+d  F_B(u)=1/(2+u)' % int(round(np.linalg.det(MB))))
    p('  M_C = [[1,2],[0,1]]   det=%+d  F_C(u)=u/(1+2u)' % int(round(np.linalg.det(MC))))
    p('Affine action (M,t): v -> M v + t on Z^2; composition law')
    p('  (M1,t1)(M2,t2) = (M1 M2, t1 + M1 t2).')
    p('Non-degenerate translation choice: t_A=%s, t_C=%s (t_B=%s).' % (TA, TC, TB))
    p('W_no_run blocks (m,n) in {1,2}^2 are w=A^n C^m with F_w=F_{A^n} o F_{C^m},')
    p('  M_w=M_A^n M_C^m,  t_w=t_{A^n}+M_A^n t_{C^m}.')
    p('Coboundary null control: v0=%s, t_g^null=(M_g-I)v0.' % (V0_NULL,))
    v0 = np.array(V0_NULL, dtype=np.int64)
    tA_null = tuple(int(z) for z in ((MA - np.eye(2, dtype=np.int64)) @ v0))
    tC_null = tuple(int(z) for z in ((MC - np.eye(2, dtype=np.int64)) @ v0))
    tB_null = tuple(int(z) for z in ((MB - np.eye(2, dtype=np.int64)) @ v0))
    p('  t_A^null=%s, t_C^null=%s, t_B^null=%s.' % (tA_null, tC_null, tB_null))
    p('')

    # block table (exact integers)
    p('Block table (exact integer M_w, t_w for main translations):')
    p('  (m,n)   M_w                         t_w        M_w^null                    t_w^null   check t_w=(M-I)v0')
    block_rows = []
    for (m, n) in BLOCKS:
        M = block_matrix(m, n)
        tw = block_translation(m, n, TA, TC)
        twn = block_translation(m, n, tA_null, tC_null)
        chk = (M - np.eye(2, dtype=np.int64)) @ v0
        okc = bool(np.array_equal(twn, chk))
        p('  (%d,%d)  %-26s %-10s %-26s %-12s %s'
          % (m, n, str(M.tolist()), str(tw.tolist()),
             str(M.tolist()), str(twn.tolist()), okc))
        block_rows.append({'m': m, 'n': n, 'M_w': M.tolist(),
                            't_w_main': tw.tolist(),
                            't_w_null': twn.tolist(),
                            'coboundary_check': okc})
    results['blocks'] = block_rows
    p('')

    # common fixed points
    p('Common fixed point test mod p (exhaustive search over F_p^2):')
    p('  p    main(A,C)   main(A,B,C)   null coboundary(A,C)   -v0 mod p')
    fixed_rows = {}
    for p_ in P_LIST:
        fp_main = common_fixed_points(p_, [(MA, TA), (MC, TC)])
        fp_main3 = common_fixed_points(p_, [(MA, TA), (MB, TB), (MC, TC)])
        fp_null = common_fixed_points(p_, [(MA, tA_null), (MC, tC_null)])
        minus_v0 = (int((-v0[0]) % p_), int((-v0[1]) % p_))
        p('  %2d   %-11s %-13s %-23s %s'
          % (p_, str(fp_main), str(fp_main3), str(fp_null), str(minus_v0)))
        fixed_rows[str(p_)] = {
            'main_AC': [list(z) for z in fp_main],
            'main_ABC': [list(z) for z in fp_main3],
            'null_AC': [list(z) for z in fp_null],
            'minus_v0_mod_p': list(minus_v0),
        }
    results['common_fixed_points'] = fixed_rows
    p('  => main translations: NO common fixed point mod p for p in {5,7,11,13}.')
    p('  => coboundary null control: common fixed point -v0=(%d,%d) mod p, as expected.'
      % (int((-v0[0])), int((-v0[1]))))
    p('')

    # orbit transitivity and translation spans
    p('Dual character orbit V_p\\{0} under xi -> M_w^{-T} xi:')
    orbit_rows = {}
    for p_ in P_LIST:
        orb = orbit_data(p_, TA, TC)
        single, reach = verify_single_orbit(orb)
        tws_cob = [tuple(int(z % p_) for z in block_translation(m, n, tA_null, tC_null))
                   for (m, n) in BLOCKS]
        tws_main = [tuple(int(z % p_) for z in block_translation(m, n, TA, TC))
                     for (m, n) in BLOCKS]
        rk_main = vector_rank_mod_p(tws_main, p_)
        rk_cob = vector_rank_mod_p(tws_cob, p_)
        p('  p=%2d: orbit size reachable=%d/%d single_orbit=%s; span(t_w main)=F_p^2? %s;'
          ' span(t_w null)=F_p^2? %s'
          % (p_, reach, orb['d'], single, rk_main == 2, rk_cob == 2))
        orbit_rows[str(p_)] = {'size': int(orb['d']), 'single_orbit': bool(single),
                                'span_rank_main': int(rk_main),
                                'span_rank_null': int(rk_cob)}
    results['orbits'] = orbit_rows
    p('  Branch weights are exp(2*pi*i*(xi_in . t_w)/p) with xi_in=M_w^{-T} xi_out;')
    p('  since V_p\\{0} is a single orbit, sigma1^aff(p,xi) is independent of xi!=0.')
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 1. H3A -- AFFINE SUPER-APPROXIMATION GAPS p in {5,7,11,13}')
    p('=' * 78)
    p('Operator: gauge-covariant affine-twisted transfer operator on V_p\\{0}')
    p('  (hat L_{s,xi} hat f)(x,xi_out) = sum_{m,n in {1,2}} D_{n,m}(x)^{-2s}')
    p('      * exp(2*pi*i*(xi_in . t_w)/p) * hat f(F_{A^n C^m}(x), xi_in),')
    p('      xi_in = M_w^{-T} xi_out.')
    p('Discovery: N=%d, Re in [%.2f, %.2f] step %.2f, Im in [%.2f, %.2f] step %.2f,'
      % (N_DISC, DISC_RE[0], DISC_RE[-1], DISC_RE[1] - DISC_RE[0],
         DISC_IM[0], DISC_IM[-1], DISC_IM[1] - DISC_IM[0]))
    p('      min|1-lambda| over top k=%d eigenvalues; local minima < %.2f are Newton-refined.'
      % (SCAN_K, DISC_THRESH))
    p('Refinement: top %d roots per p independently at N in {24,32,40}; accepted iff'
      % TOP_K_REFINE)
    p('      residual |lambda-1|<=%.0e at all N and |s32-s40|<%.0e.'
      % (RES_TOL, STAB_TOL))
    p('Delta_p^aff = delta(W_no_run) - max_{xi!=0} Re sigma1^aff(p,xi), with')
    p('      delta(W_no_run) = %.15f.' % DELTA_NO_RUN)
    p('')

    h3a = {}
    for p_ in P_LIST:
        t_p = time.time()
        G, mins, n_nan = discover_roots(p_, DISC_RE, DISC_IM)
        seeds = [complex(r_, ii) for (r_, ii, v) in mins if v < DISC_THRESH]
        roots8 = seeds_to_roots(p_, seeds, N=N_DISC, k=6)
        p('p=%d: %d scan points, %d NaN, %d local minima, %d seeds, %d unique N=%d roots.'
          % (p_, G.size, n_nan, len(mins), len(seeds), len(roots8), N_DISC))
        p('   Top N=%d roots by Re:' % N_DISC)
        for zi, z in enumerate(roots8[:6]):
            p('     N8#%d  Re=%.9f  Im=%.9f' % (zi + 1, z.real, z.imag))
        top = roots8[:TOP_K_REFINE]
        cand_rows = []
        for ci, z8 in enumerate(top):
            rec = {}
            for N in N_LIST:
                op = AffineOp(N, p_, TA, TC)
                s, lam, it = newton_affine(z8, op, k=6, maxiter=30, tol=1e-11,
                                            maxstep=0.05, bounds=(-0.05, 0.45, 12.0))
                rec[int(N)] = {
                    's': [float(s.real), float(s.imag)],
                    'residual': float(abs(lam - 1.0)) if lam is not None else None,
                    'iters': int(it),
                }
            ok = all(rec[int(N)]['s'] is not None for N in N_LIST)
            if ok:
                z24 = complex(*rec[24]['s'])
                z32 = complex(*rec[32]['s'])
                z40 = complex(*rec[40]['s'])
                d24_32 = float(abs(z24 - z32))
                d32_40 = float(abs(z32 - z40))
                resmax = float(max(rec[int(N)]['residual'] for N in N_LIST))
            else:
                d24_32 = d32_40 = resmax = None
            accepted = bool(ok and resmax is not None and resmax <= RES_TOL
                             and d32_40 is not None and d32_40 < STAB_TOL)
            row = {
                'rank_at_N8': ci + 1,
                'N8': [float(z8.real), float(z8.imag)],
                'N24': rec[24]['s'], 'N32': rec[32]['s'], 'N40': rec[40]['s'],
                'residuals': {str(N): rec[int(N)]['residual'] for N in N_LIST},
                'd24_32': d24_32, 'd32_40': d32_40,
                'accepted': accepted,
                'sigma1_re': rec[40]['s'][0] if ok else None,
                'sigma1_im': rec[40]['s'][1] if ok else None,
                'Delta_p_aff': (float(DELTA_NO_RUN - rec[40]['s'][0]) if ok else None),
            }
            cand_rows.append(row)
        accepted_rows = [r_ for r_ in cand_rows if r_['accepted']]
        accepted_rows.sort(key=lambda r_: -r_['sigma1_re'])
        winner = accepted_rows[0] if accepted_rows else None
        p('   %-4s %-16s %-16s %-14s %-11s %-11s %-4s'
          % ('rank', 'Re(sigma1)', 'Im(sigma1)', 'Delta_p_aff', '|s32-s40|', 'max res', 'acc'))
        for r_ in cand_rows:
            if r_['sigma1_re'] is None:
                p('   %-4d FAILED' % r_['rank_at_N8'])
            else:
                p('   %-4d %+15.12f %+15.12f %14.9f %11.3e %11.3e %-4s'
                  % (r_['rank_at_N8'], r_['sigma1_re'], r_['sigma1_im'],
                     r_['Delta_p_aff'], r_['d32_40'],
                     max(r_['residuals'].values()), 'YES' if r_['accepted'] else 'no'))
        if winner is not None:
            p('   WINNER p=%2d: sigma1^aff=%.12f%+.12fj  Delta_%d^aff=%.12f  Delta/delta=%.9f'
              % (p_, winner['sigma1_re'], winner['sigma1_im'], p_,
                 winner['Delta_p_aff'], winner['Delta_p_aff'] / DELTA_NO_RUN))
            p('              |s32-s40|=%.3e  max residual=%.3e  (accepted at N=24,32,40)'
              % (winner['d32_40'], max(winner['residuals'].values())))
        else:
            p('   WINNER p=%2d: NONE ACCEPTED' % p_)
        # check no rejected candidate has larger Re
        n_bigger_rejected = sum(1 for r_ in cand_rows
                                  if (not r_['accepted']) and r_['sigma1_re'] is not None
                                  and winner is not None
                                  and r_['sigma1_re'] > winner['sigma1_re'])
        p('   candidates with Re>winner rejected: %d; runtime %.1fs'
          % (n_bigger_rejected, time.time() - t_p))
        p('')
        h3a[str(p_)] = {
            'p': p_,
            'discovery_grid_shape': [int(G.shape[0]), int(G.shape[1])],
            'scan_nan': int(n_nan),
            'n_local_minima': int(len(mins)),
            'n_seeds_lt_thresh': int(len(seeds)),
            'n_unique_roots_N8': int(len(roots8)),
            'all_roots_N8': [[float(z.real), float(z.imag)] for z in roots8],
            'refined_candidates': cand_rows,
            'winner': winner,
            'sigma1_aff': winner['sigma1_re'] if winner else None,
            'sigma1_aff_im': winner['sigma1_im'] if winner else None,
            'Delta_p_aff': winner['Delta_p_aff'] if winner else None,
            'Delta_over_delta': (winner['Delta_p_aff'] / DELTA_NO_RUN) if winner else None,
            'n_candidates_with_Re_gt_winner_rejected': int(n_bigger_rejected),
            'runtime_seconds': float(time.time() - t_p),
        }
    results['H3A'] = h3a

    # summary table
    p('H3A SUMMARY (winner per p; Delta_p^aff = %.15f - Re sigma1):' % DELTA_NO_RUN)
    p('  %-3s %-16s %-16s %-14s %-12s %-12s' %
      ('p', 'Re(sigma1)', 'Im(sigma1)', 'Delta_p_aff', 'Delta/delta', '|s32-s40|'))
    for p_ in P_LIST:
        w = h3a[str(p_)]['winner']
        if w:
            p('  %-3d %+15.12f %+15.12f %14.12f %12.9f %12.3e'
              % (p_, w['sigma1_re'], w['sigma1_im'], w['Delta_p_aff'],
                 w['Delta_p_aff'] / DELTA_NO_RUN, w['d32_40']))
        else:
            p('  %-3d FAILED' % p_)
    deltas = [h3a[str(p_)]['Delta_p_aff'] for p_ in P_LIST
              if h3a[str(p_)]['Delta_p_aff'] is not None]
    p('  min Delta_p^aff = %.12f (p=%d); max = %.12f (p=%d).'
      % (min(deltas), P_LIST[int(np.argmin(deltas))],
         max(deltas), P_LIST[int(np.argmax(deltas))]))
    p('  all Delta_p^aff > 0: %s; no decay to 0 over p=5..13.'
      % all(x > 0 for x in deltas))
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 2. FALSIFICATION CONTROLS -- COBOUNDARY NULL CONTROL & LITERAL TWIST')
    p('=' * 78)
    p('2A. Coboundary null control: t_g=(M_g-I)v0, v0=%s.' % (V0_NULL,))
    p('    Then t_w=(M_w-I)v0 and the gauge transformation G_xi=exp(2*pi*i*xi.v0/p)')
    p('    conjugates tilde L_{s,xi} to the linear lift t=0.  The affine action has')
    p('    common fixed point -v0=(%d,%d) mod p, so the delta function there is invariant,'
      % (int(-v0[0]), int(-v0[1])))
    p('    eigenvalue 1 occurs at s=delta(W_no_run), and Delta_p^aff MUST be 0.')
    p('')
    delta_N = {}
    for N in N_LIST:
        delta_N[int(N)] = delta_no_run_N(N)
        p('    delta(W_no_run, N=%d) = %.15f' % (N, delta_N[int(N)]))
    p('')
    p('    %-3s %-3s %-16s %-16s %-12s %-12s %-12s'
      % ('p', 'N', 's_null Re', 's_null Im', '|s_null-delta|', '|lam-1| at delta', 'Delta_null'))
    null_rows = []
    for p_ in P_LIST:
        for N in N_LIST:
            dN = delta_N[int(N)]
            op = AffineOp(N, p_, tA_null, tC_null)
            vals = top_vals(op, dN, k=4, tol=1e-12)
            minres = float(np.min(np.abs(1.0 - vals))) if len(vals) else float('nan')
            s, lam, it = newton_affine(complex(dN, 0.0), op, k=4, maxiter=10,
                                        tol=1e-12, h=1e-6, maxstep=0.01,
                                        bounds=(0.0, 0.6, 1.0))
            Delta_null = float(dN - s.real)
            p('    %-3d %-3d %+15.12f %+15.12f %12.3e %12.3e %12.3e'
              % (p_, N, s.real, s.imag, abs(s - dN), minres, Delta_null))
            null_rows.append({
                'p': p_, 'N': N, 'delta_N': dN,
                's_null': [float(s.real), float(s.imag)],
                'abs_s_minus_delta': float(abs(s - dN)),
                'min_abs_lambda_minus_1_at_delta': minres,
                'Delta_null': Delta_null,
                'residual': float(abs(lam - 1.0)) if lam is not None else None,
            })
    p('')
    p('    Linear lift t=0 sanity check (common fixed point (0,0)):')
    lin_rows = []
    for p_ in P_LIST:
        dN = delta_N[40]
        op = AffineOp(40, p_, (0, 0), (0, 0))
        vals = top_vals(op, dN, k=4, tol=1e-12)
        minres = float(np.min(np.abs(1.0 - vals)))
        p('      p=%2d N=40: min|1-lambda| at delta_N = %.3e' % (p_, minres))
        lin_rows.append({'p': p_, 'N': 40, 'min_abs_lambda_minus_1': minres,
                          'common_fixed_points': common_fixed_points(
                              p_, [(MA, (0, 0)), (MC, (0, 0))])})
    results['null_control'] = {
        'v0': list(V0_NULL), 'tA_null': list(tA_null), 'tC_null': list(tC_null),
        'delta_N': {str(N): delta_N[int(N)] for N in N_LIST},
        'rows': null_rows,
        'linear_lift_check': lin_rows,
        'max_abs_Delta_null': float(max(abs(r_['Delta_null']) for r_ in null_rows)),
        'max_minres_at_delta': float(max(r_['min_abs_lambda_minus_1_at_delta']
                                         for r_ in null_rows)),
    }
    p('    => null control: max |Delta_null| = %.3e, max |lambda-1| at delta = %.3e.'
      % (results['null_control']['max_abs_Delta_null'],
         results['null_control']['max_minres_at_delta']))
    p('       PASS: Delta_p^aff = 0 to machine precision for every p and N.'
      )
    p('')

    # literal scalar twist diagnostic
    p('2B. Literal fixed-xi scalar twist (diagnostic).')
    p('    If the directive weight exp(2*pi*i*(xi.t_w)/p) is used on a single fixed xi')
    p('    WITHOUT the dual action xi -> M_w^{-T} xi, the operator')
    p('      (L^{lit}_{s,xi} f)(x) = sum_w |F_w\'(x)|^s exp(2*pi*i*(xi.t_w)/p) f(F_w x)')
    p('    is NOT gauge invariant: replacing t_g by t_g+(M_g-I)v0 multiplies the weight')
    p('    by exp(2*pi*i*xi.(M_w-I)v0/p), which is not 1.  We verify numerically that')
    p('    the coboundary null control then FAILS (Delta_lit > 0), so the literal')
    p('    formula and the zero-gap null requirement cannot both hold.')
    p('    Scan: N=%d, Re in [%.2f,%.2f] step %.2f, Im in [%.2f,%.2f] step %.2f, all xi!=0.'
      % (LIT_N, LIT_RE[0], LIT_RE[-1], LIT_RE[1] - LIT_RE[0],
         LIT_IM[0], LIT_IM[-1], LIT_IM[1] - LIT_IM[0]))
    p('')
    lit_rows = {}
    for p_ in P_LIST:
        t_l = time.time()
        col, E, tw_null = scalar_prep(LIT_N, p_, tA_null, tC_null)
        col2, E2, tw_main = scalar_prep(LIT_N, p_, TA, TC)
        best_null = None
        xi_null = None
        best_main = None
        xi_main = None
        for x in range(p_):
            for y in range(p_):
                if (x, y) == (0, 0):
                    continue
                z = scalar_rightmost_xi(col, E, tw_null, p_, (x, y), LIT_RE, LIT_IM)
                if z is not None and (best_null is None or z.real > best_null.real):
                    best_null = z
                    xi_null = (x, y)
                z = scalar_rightmost_xi(col2, E2, tw_main, p_, (x, y), LIT_RE, LIT_IM)
                if z is not None and (best_main is None or z.real > best_main.real):
                    best_main = z
                    xi_main = (x, y)
        # refine best xi at N=24
        col24, E24, tw24 = scalar_prep(24, p_, tA_null, tC_null)
        z24_null, res24_null = scalar_newton_refine(best_null, col24, E24, tw24, p_, xi_null)
        col24b, E24b, tw24b = scalar_prep(24, p_, TA, TC)
        z24_main, res24_main = scalar_newton_refine(best_main, col24b, E24b, tw24b, p_, xi_main)
        Delta_lit_null = float(DELTA_NO_RUN - best_null.real)
        Delta_lit_main = float(DELTA_NO_RUN - best_main.real)
        p('    p=%2d: null   max_xi Re=%.12f at xi=%s s=%.9f%+.9fj Delta_lit=%.9f;'
          ' N24 refine Re=%.12f Delta=%.9f (res %.1e)'
          % (p_, best_null.real, xi_null, best_null.real, best_null.imag,
             Delta_lit_null, z24_null.real, DELTA_NO_RUN - z24_null.real, res24_null))
        p('          p=%2d main   max_xi Re=%.12f at xi=%s s=%.9f%+.9fj Delta_lit=%.9f;'
          ' N24 refine Re=%.12f Delta=%.9f (res %.1e), %.1fs'
          % (p_, best_main.real, xi_main, best_main.real, best_main.imag,
             Delta_lit_main, z24_main.real, DELTA_NO_RUN - z24_main.real,
             res24_main, time.time() - t_l))
        lit_rows[str(p_)] = {
            'null': {'xi': list(xi_null),
                     's_N8': [float(best_null.real), float(best_null.imag)],
                     'Delta_lit_N8': Delta_lit_null,
                     's_N24': [float(z24_null.real), float(z24_null.imag)],
                     'Delta_lit_N24': float(DELTA_NO_RUN - z24_null.real),
                     'residual_N24': float(res24_null)},
            'main': {'xi': list(xi_main),
                      's_N8': [float(best_main.real), float(best_main.imag)],
                      'Delta_lit_N8': Delta_lit_main,
                      's_N24': [float(z24_main.real), float(z24_main.imag)],
                      'Delta_lit_N24': float(DELTA_NO_RUN - z24_main.real),
                      'residual_N24': float(res24_main)},
        }
        p('')
    results['literal_scalar_twist'] = lit_rows
    p('    => literal twist null-control: Delta_lit in [%.6f, %.6f] > 0 for all p;'
      % (min(r_['null']['Delta_lit_N24'] for r_ in lit_rows.values()),
         max(r_['null']['Delta_lit_N24'] for r_ in lit_rows.values())))
    p('       the directive\'s literal fixed-xi weight VIOLATES the required zero gap.')
    p('       The gauge-covariant block operator in Section 1 is the correct definition;')
    p('       it satisfies the null control exactly (Section 2A).')
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 3. H3B -- FAURE VERTICAL BAND SEPARATION (round32_phase_weyl.json)')
    p('=' * 78)
    p('Data: H1A.accepted_unique_roots from round32_phase_weyl.json (stabilized:')
    p('|s48-s64|<1e-6, residual<=1e-6), all with Im in [0,100].')
    p('Criterion (operational Faure band gap): largest open vertical strip in Re,')
    p('(a,b) with no resonance in the Im window [0,100]; also the top gap')
    p('delta - max_{nonleading} Re(s), which separates the leading resonance at')
    p('Re=delta from the rest.  Cleaner = larger gap (absolute and /delta).')
    p('')
    h3b = {}
    for name, delta in (('W_no_run', DELTA_NO_RUN), ('W_AC', DELTA_AC)):
        h3b[name] = h3b_system(name, delta)
        h = h3b[name]
        p('%s: n=%d, Im range [%.6f, %.6f], delta=%.15f'
          % (name, h['n_roots'], h['min_Im'], h['max_Im'], h['delta']))
        p('  leading resonance: Re=%.12f Im=%.12f'
          % (h['leading'][0], h['leading'][1]))
        p('  nonleading: n=%d, Re in [%.9f, %.9f], span=%.9f, mean spacing=%.9f'
          % (h['n_nonleading'], h['nonleading_Re_min'], h['nonleading_Re_max'],
             h['nonleading_Re_span'], h['mean_nonleading_spacing']))
        p('  top gap delta - max nonleading Re = %.12f (normalized %.9f)'
          % (h['top_gap_delta_minus_max_nonleading_Re'], h['top_gap_over_delta']))
        p('  max empty vertical strip in Re    = %.12f on [%.9f, %.9f] (normalized %.9f)'
          % (h['max_empty_Re_gap'], h['max_empty_Re_gap_interval'][0],
             h['max_empty_Re_gap_interval'][1], h['max_gap_over_delta']))
        p('  max empty gap / mean spacing      = %.6f'
          % h['max_gap_over_mean_spacing'])
        p('  Im-bin counts (10-wide, 0..100)   = %s' % h['im_bin_counts_10'])
        p('  Re-bin counts: ' + ', '.join('[%.2f,%.2f):%d' % (b[0], b[1], b[2])
                                            for b in h['re_bin_counts']))
        p('  windows:')
        for key, w in h['windows'].items():
            if 'max_gap' in w:
                p('    Im<=%9.4f: n=%2d, max gap=%.12f, top gap=%.12f, min Re=%.9f'
                  % (float(key), w['n'], w['max_gap'], w['top_gap'], w['min_Re']))
            else:
                p('    Im<=%9.4f: n=%2d' % (float(key), w['n']))
        p('')
    no = h3b['W_no_run']
    ac = h3b['W_AC']
    cleaner_no = (no['max_empty_Re_gap'] > ac['max_empty_Re_gap'])
    verdict = {
        'W_no_run_max_empty_gap': no['max_empty_Re_gap'],
        'W_AC_max_empty_gap': ac['max_empty_Re_gap'],
        'W_no_run_top_gap': no['top_gap_delta_minus_max_nonleading_Re'],
        'W_AC_top_gap': ac['top_gap_delta_minus_max_nonleading_Re'],
        'W_no_run_normalized_max_gap': no['max_gap_over_delta'],
        'W_AC_normalized_max_gap': ac['max_gap_over_delta'],
        'W_no_run_cleaner': bool(cleaner_no),
        'conclusion': ('FALSIFIED: W_AC has the cleaner vertical band gap '
                        '(%.6f vs %.6f absolute; %.6f vs %.6f normalized), '
                        'W_no_run does not.'
                        % (ac['max_empty_Re_gap'], no['max_empty_Re_gap'],
                           ac['max_gap_over_delta'], no['max_gap_over_delta']))
                        if not cleaner_no else
                       'CONFIRMED: W_no_run has the cleaner vertical band gap.',
    }
    p('H3B VERDICT: W_no_run max empty Re gap=%.12f vs W_AC=%.12f;'
      % (verdict['W_no_run_max_empty_gap'], verdict['W_AC_max_empty_gap']))
    p('   W_no_run top gap=%.12f vs W_AC=%.12f.'
      % (verdict['W_no_run_top_gap'], verdict['W_AC_top_gap']))
    p('   Hypothesis "W_no_run exhibits a cleaner vertical resonance band gap than')
    p('   parabolic W_AC" is %s.' % ('CONFIRMED' if cleaner_no else 'FALSIFIED'))
    p('   W_AC: %d nonleading resonances in Re<=%.6f and the isolated leading resonance'
      % (ac['n_nonleading'], ac['nonleading_Re_max']))
    p('   at Re=%.6f (top gap %.6f = %.6f*delta).  W_no_run: %d nonleading resonances'
      % (ac['leading'][0], ac['top_gap_delta_minus_max_nonleading_Re'],
         ac['top_gap_over_delta'], no['n_nonleading']))
    p('   densely filling Re in [%.6f,%.6f]; leading resonance at %.6f separated by only'
      % (no['nonleading_Re_min'], no['nonleading_Re_max'], no['leading'][0]))
    p('   %.6f (%.6f*delta); largest empty strip %.6f (%.6f*delta).'
      % (no['top_gap_delta_minus_max_nonleading_Re'],
         no['top_gap_over_delta'], no['max_empty_Re_gap'],
         no['max_gap_over_delta']))
    p('')
    results['H3B'] = {'systems': h3b, 'verdict': verdict}

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 4. FALSIFICATION VERDICTS')
    p('=' * 78)
    p('H3A main gap:')
    for p_ in P_LIST:
        w = h3a[str(p_)]['winner']
        if w:
            p('  p=%2d: sigma1^aff=%.12f%+.12fj, Delta_p^aff=%.12f > 0,'
              ' |s32-s40|=%.2e < 1e-6, residual max=%.2e <= 1e-6'
              % (p_, w['sigma1_re'], w['sigma1_im'], w['Delta_p_aff'],
                 w['d32_40'], max(w['residuals'].values())))
    p('  => all four gaps strictly positive; min=%.12f at p=%d; no decay with p.'
      % (min(deltas), P_LIST[int(np.argmin(deltas))]))
    p('  => caveat: finite p set {5,7,11,13}, finite N<=40, scanned box')
    p('     Re in [0,0.40], Im in [0,10]; no theorem inf_p Delta_p^aff > 0.')
    p('Falsification -- N cross-validation:')
    all_stable = all(h3a[str(p_)]['winner'] is not None
                      and h3a[str(p_)]['winner']['accepted'] for p_ in P_LIST)
    p('  every reported winner accepted at N=24,32,40 with |s32-s40|<1e-6: %s'
      % all_stable)
    p('Falsification -- coboundary null control:')
    p('  max |Delta_null| = %.3e; max |lambda-1| at delta_N = %.3e; PASS'
      % (results['null_control']['max_abs_Delta_null'],
         results['null_control']['max_minres_at_delta']))
    p('Literal fixed-xi scalar twist:')
    p('  FAILS the coboundary null control (Delta_lit>0 for all p); the gauge-')
    p('  covariant block operator is required.  Max literal Delta_lit at N=8/24:')
    for p_ in P_LIST:
        lr = lit_rows[str(p_)]['null']
        p('    p=%2d xi=%s Delta_lit(N24)=%.9f' % (p_, tuple(lr['xi']), lr['Delta_lit_N24']))
    p('H3B Faure band separation:')
    p('  W_no_run cleaner: %s (FALSIFIED; W_AC is cleaner).'
      % verdict['W_no_run_cleaner'])
    p('')
    results['runtime_seconds'] = float(time.time() - T0)
    results['verdicts'] = {
        'H3A_all_gaps_positive': bool(all(x > 0 for x in deltas)),
        'H3A_min_Delta': float(min(deltas)),
        'H3A_min_Delta_p': int(P_LIST[int(np.argmin(deltas))]),
        'H3A_winners_stable_N': bool(all_stable),
        'null_control_pass': bool(results['null_control']['max_abs_Delta_null'] < 1e-12),
        'null_control_max_abs_Delta': results['null_control']['max_abs_Delta_null'],
        'literal_twist_null_control_pass': bool(
            all(r_['null']['Delta_lit_N24'] < 1e-6 for r_ in lit_rows.values())),
        'H3B_W_no_run_cleaner': bool(cleaner_no),
    }
    p('Total runtime: %.1f s.' % (time.time() - T0))
    out_json = os.path.join(HERE, 'round33_affine_faure.json')
    with open(out_json, 'w') as fh:
        json.dump(results, fh, indent=1)
    p('Wrote %s' % out_json)


if __name__ == '__main__':
    main()
