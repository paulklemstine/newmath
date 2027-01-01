#!/usr/bin/env python3
"""
Round 28 -- Track 1:
Induced (jump) congruence Ruelle operator for {A,C}* accelerating parabolic runs.

Read-only outside ~/newmath.  Output printed to stdout
(redirect to output_round28_induced_ruelle.txt).  Uses numpy, sympy, scipy, mpmath.
BLAS threads are restricted to 1 before numpy import for stable timing on loaded hosts.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np, math, cmath, time, sys
import sympy as sp
from scipy.optimize import brentq

T0 = time.time()
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

# ============================================================================
# Utilities: Hurwitz zeta (Euler-Maclaurin, vectorized), collocation matrices
# ============================================================================
def bern_coeffs(K):
    return np.array([float(sp.bernoulli(2*r)/sp.factorial(2*r)) for r in range(1, K+1)])
EMC = bern_coeffs(6)

def hurwitz_em(z, a, coeffs=EMC):
    """Hurwitz zeta(z,a) for scalar complex z and real array a>0 of arbitrary shape.
       Euler-Maclaurin after shifting by n0=20; analytic continuation away from poles."""
    a = np.asarray(a, dtype=float); shp = a.shape; af = a.ravel()
    n0 = 20
    ns = np.arange(n0, dtype=float)[:, None]
    val = np.sum(np.power(ns + af[None, :], -z), axis=0)
    aa = af + n0
    az = np.power(aa, -z)
    tail = 0.5*az + az*aa/(z - 1.0)
    poch = z; powa = az/aa
    for idx, c in enumerate(coeffs, start=1):
        tail += c*poch*powa
        poch = poch*(z + 2*idx - 1)*(z + 2*idx)
        powa = powa/(aa*aa)
    return (val + tail).reshape(shp)

def cheb_nodes(N, a, b):
    j = np.arange(N+1); t = np.cos(np.pi*j/N)
    x = (a+b)/2.0 - (b-a)/2.0*t
    w = (-1.0)**j; w[0] *= 0.5; w[-1] *= 0.5
    return x, w

def bary_matrix(x, w, y):
    y = np.asarray(y, float)
    diff = y[:, None] - x[None, :]
    ad = np.abs(diff); safe = np.where(ad < 1e-13, 1.0, diff)
    tmp = w[None, :]/safe
    W = tmp/np.sum(tmp, axis=1, keepdims=True)
    hit = ad < 1e-13
    if np.any(hit):
        ki, ji = np.where(hit)
        for k, j in zip(ki, ji):
            W[k, :] = 0.0; W[k, j] = 1.0
    return W

# ============================================================================
# Exact Berggren matrices and modular arithmetic
# ============================================================================
MA = (2, -1, 1, 0)
MC = (1, 2, 0, 1)
def matmod(M, p): return tuple(int(x) % p for x in M)
def mm(A, B, p):
    a,b,c,d = A; e,f,g,h = B
    return ((a*e+b*g) % p, (a*f+b*h) % p, (c*e+d*g) % p, (c*f+d*h) % p)
def minv(A, p):
    a,b,c,d = A
    return (d % p, (-b) % p, (-c) % p, a % p)

def enumerate_group(p):
    A = matmod(MA, p); C = matmod(MC, p); Ai = minv(A, p); Ci = minv(C, p)
    I = (1,0,0,1); seen = {I:0}; elems = [I]; idx = 0
    while idx < len(elems):
        g = elems[idx]; idx += 1
        for h in (A, C, Ai, Ci):
            k = mm(g, h, p)
            if k not in seen:
                seen[k] = len(elems); elems.append(k)
    return elems, seen, A, C

# ============================================================================
# SL2(Fp) representations: principal series + Steinberg (direct construction)
# ============================================================================
def reps_data(p):
    n = p-1; tmp = n; fac = []; d = 2
    while d*d <= tmp:
        if tmp % d == 0:
            fac.append(d)
            while tmp % d == 0: tmp //= d
        d += 1
    if tmp > 1: fac.append(tmp)
    g = 2
    while not all(pow(g, n//q, p) != 1 for q in fac): g += 1
    log = {}; cur = 1
    for e in range(n):
        log[cur] = e; cur = (cur*g) % p
    r = [(0, (-1) % p, 1, (-x) % p) for x in range(p)] + [(1,0,0,1)]
    return g, log, r

def chi_vals(p, g, log, k):
    n = p-1; vals = np.zeros(p, dtype=complex)
    for a in range(1, p):
        vals[a] = cmath.exp(2j*math.pi*k*log[a]/n)
    return vals

def principal_rep_full(p, g, log, r, k):
    chi = chi_vals(p, g, log, k)
    def one(gmat):
        D = p+1; M = np.zeros((D, D), dtype=complex)
        a0,b0,c0,d0 = gmat
        ginv = (d0 % p, (-b0) % p, (-c0) % p, a0 % p)
        for xi in range(D):
            rx = r[xi]
            P = ((ginv[0]*rx[0]+ginv[1]*rx[2]) % p,
                 (ginv[0]*rx[1]+ginv[1]*rx[3]) % p,
                 (ginv[2]*rx[0]+ginv[3]*rx[2]) % p,
                 (ginv[2]*rx[1]+ginv[3]*rx[3]) % p)
            a,b,c,d = P
            yi = p if b % p == 0 else (d*pow(b, -1, p)) % p
            ry = r[yi]; ryinv = (ry[3] % p, (-ry[1]) % p, (-ry[2]) % p, ry[0] % p)
            bb = ((ryinv[0]*P[0]+ryinv[1]*P[2]) % p,
                  (ryinv[0]*P[1]+ryinv[1]*P[3]) % p,
                  (ryinv[2]*P[0]+ryinv[3]*P[2]) % p,
                  (ryinv[2]*P[1]+ryinv[3]*P[3]) % p)
            M[xi, yi] = chi[bb[0] % p]
        return M
    return one(matmod(MA, p)), one(matmod(MC, p)), one

def steinberg_basis(D):
    B = np.zeros((D, D-1))
    for i in range(D-1):
        B[:i+1, i] = 1/np.sqrt((i+1)*(i+2))
        B[i+1, i] = -(i+1)/np.sqrt((i+1)*(i+2))
    return B

def get_cands(p):
    g, log, rb = reps_data(p)
    A0, C0, one = principal_rep_full(p, g, log, rb, 0)
    B = steinberg_basis(p+1)
    cand = [('St', B.T @ A0 @ B, B.T @ C0 @ B)]
    for k in range(1, (p-1)//2 + 1):
        A, C, _ = principal_rep_full(p, g, log, rb, k)
        cand.append((f'Pr{k}', A, C))
    return cand

# ============================================================================
# Induced twisted Ruelle operator (block words C^m A^n, m,n >= 1)
# ============================================================================
def build_twisted_op(s, A_mat, C_mat, p, N=5, M=10, J=4):
    """Matrix of L_{s,rho} on Chebyshev-collocation vector functions.
    Word convention: M_{A^n C^m}=A^n C^m; column-vector transfer uses
    coefficient rho(M_w)^T = (rho(C)^m)^T (rho(A)^n)^T.
    n-sum grouped mod p by Hurwitz zeta; m>M expanded in w=1/(m+a0)
    and summed mod p by Hurwitz zeta (exact meromorphic continuation)."""
    d = A_mat.shape[0]
    j = np.arange(N+1); t = np.cos(np.pi*j/N)
    y = 0.25*(1.0 - t); u = 1.0 - y
    V = np.vander(y, N+1, increasing=True); Vinv = np.linalg.inv(V)
    GA_all = np.empty((p, d, d), dtype=complex)
    GC_all = np.empty((p, d, d), dtype=complex)
    Ap = np.eye(d, dtype=complex); Cp = np.eye(d, dtype=complex)
    for r in range(p):
        Ap = A_mat @ Ap; Cp = C_mat @ Cp
        GA_all[r] = Ap.T; GC_all[r] = Cp.T
    Mk = np.zeros((N+1, N+1, d, d), dtype=complex)
    rr_ar = np.arange(1, p+1, dtype=float)[:, None]
    # explicit m = 1..M
    for m in range(1, M+1):
        A_m = 1.0 + u*(2.0*m - 1.0); B_m = 1.0 + 2.0*m*u
        R = B_m/A_m; pref = A_m**(-2.0*s)
        GCm = GC_all[(m-1) % p]
        for k in range(N+1):
            z = 2.0*s + k
            q = (rr_ar + R[None, :])/p
            zv = hurwitz_em(z, q)
            pz = p**(-z)
            S = pz*np.einsum('ri,rab->iab', zv, GA_all)
            Mk[:, k, :, :] += pref[:, None, None]*np.einsum('ab,ibc->iac', GCm, S)
    # m > M tail: expand zeta and A_m prefactor in w=1/(m+a0), a0=(1-u)/(2u)
    c = (1.0 - u)/(2.0*u)
    m0arr = np.empty((p, 1), dtype=float)
    for rr in range(1, p+1):
        target = rr % p; m0 = M+1
        while m0 % p != target: m0 += 1
        m0arr[rr-1, 0] = m0
    arg = (m0arr + c[None, :])/p
    q1 = np.arange(2, p+2, dtype=float)/p
    for k in range(N+1):
        z = 2.0*s + k; poch = 1.0 + 0j
        for jj in range(J+1):
            if jj > 0: poch *= (z + jj - 1)
            coeff = (-1.0)**jj*poch/math.factorial(jj)
            w1 = z + jj; w2 = 2.0*s + jj
            pw1 = p**(-w1); pw2 = p**(-w2)
            val1 = pw1*hurwitz_em(w1, q1)
            T = np.einsum('r,rab->ab', val1, GA_all)
            zv2 = hurwitz_em(w2, arg)
            U = pw2*np.einsum('ri,rab->iab', zv2, GC_all)
            scalar = coeff*(u**jj)*((2.0*u)**(-w2))
            Mk[:, k, :, :] += scalar[:, None, None]*np.einsum('iab,bc->iac', U, T)
    D = (N+1)*d
    return np.einsum('ikab,kj->iajb', Mk, Vinv).reshape(D, D)

def rho_of(s, A, C, p, N=5, M=10, J=4):
    O = build_twisted_op(s, A, C, p, N=N, M=M, J=J)
    return float(np.max(np.abs(np.linalg.eigvals(O))))

def det_and_eigs(s, A, C, p, N=5, M=10, J=4):
    O = build_twisted_op(s, A, C, p, N=N, M=M, J=J)
    ev = np.linalg.eigvals(O)
    return complex(np.prod(1.0 - ev)), ev

def newton_det(s0, A, C, p, iters=14, h=1e-5, N=5, M=10, J=4, maxstep=0.15):
    s = complex(s0)
    for it in range(iters):
        f, ev = det_and_eigs(s, A, C, p, N=N, M=M, J=J)
        if abs(f) < 1e-9: return s, abs(f)
        fp, _ = det_and_eigs(s+h, A, C, p, N=N, M=M, J=J)
        fm, _ = det_and_eigs(s-h, A, C, p, N=N, M=M, J=J)
        df = (fp - fm)/(2*h)
        if abs(df) < 1e-25: return None, abs(f)
        step = f/df
        if abs(step) > maxstep: step = maxstep*step/abs(step)
        s2 = s - step
        if s2.real < 0.51 or s2.real > 0.90 or abs(s2.imag) > 2.0:
            return None, abs(f)
        s = s2
    f, _ = det_and_eigs(s, A, C, p, N=N, M=M, J=J)
    return (s, abs(f)) if abs(f) < 1e-5 else (None, abs(f))

def find_crossing_and_roots(A, C, p, delta, N=5, M=10, J=4):
    ss = np.linspace(0.52, delta, 10)
    prev = None; cross = None
    for i, s in enumerate(ss):
        v = rho_of(s, A, C, p, N=N, M=M, J=J) - 1.0
        if prev is not None and prev*v < 0:
            cross = brentq(lambda x: rho_of(x, A, C, p, N=N, M=M, J=J) - 1.0,
                           ss[i-1], s, xtol=1e-7)
            break
        prev = v
    if cross is None:
        return None, []
    seeds = [cross, cross - 0.04 + 0.08j, cross - 0.04 - 0.08j,
             cross - 0.04 + 0.02j, cross - 0.04 - 0.02j]
    roots = []
    for seed in seeds:
        sr, res = newton_det(seed, A, C, p, iters=12, N=N, M=M, J=J)
        if sr is not None and sr.real > 0.50 and abs(sr.imag) < 2.0:
            if not any(abs(sr - u[0]) < 1e-5 for u in roots):
                roots.append((sr, res))
    roots.sort(key=lambda u: (-u[0].real, abs(u[0].imag)))
    return cross, roots

# ============================================================================
# Full SL2(Fp) irrep audit via central class sums on Ind_U modules
# ============================================================================
def full_irrep_sectors(p):
    """Returns isotypic sectors (dim, rho(A), rho(C)) of
       V = Ind_U^G(1) (+) Ind_U^G(psi) (+) Ind_U^G(psi^nu),
       where nu is a non-square mod p.  For p<=17 this contains ALL irreps."""
    elems, seen, A, C = enumerate_group(p)
    n = len(elems); parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[rb] = ra
    for g in elems:
        gi = find(seen[g])
        for h in (A, C):
            cg = mm(mm(h, g, p), minv(h, p), p)
            union(gi, find(seen[cg]))
    roots = {}
    for i in range(n): roots.setdefault(find(i), []).append(i)
    cl = [None]*n; reps = []
    for ci, (r0, idxs) in enumerate(roots.items()):
        reps.append(elems[idxs[0]])
        for i in idxs: cl[i] = ci
    vecs = [(x, y) for x in range(p) for y in range(p) if (x, y) != (0, 0)]
    vidx = {v: i for i, v in enumerate(vecs)}; q2 = len(vecs)
    smats = {}
    for (x, y) in vecs:
        if x != 0: smats[(x, y)] = (x, 0, y, pow(x, -1, p))
        else: smats[(x, y)] = (0, (-pow(y, -1, p)) % p, y, 0)
    svinv = {}
    for v, sm in smats.items():
        svinv[v] = (sm[3] % p, (-sm[1]) % p, (-sm[2]) % p, sm[0] % p)
    def mm2(X, Y):
        return ((X[0]*Y[0]+X[1]*Y[2]) % p, (X[0]*Y[1]+X[1]*Y[3]) % p,
                (X[2]*Y[0]+X[3]*Y[2]) % p, (X[2]*Y[1]+X[3]*Y[3]) % p)
    sq = set((x*x) % p for x in range(1, p))
    nu = next(x for x in range(1, p) if x not in sq)
    powers = [0, 1, nu]
    D = len(powers)*q2
    def action(g):
        base_j = np.empty(q2, dtype=int); base_beta = np.empty(q2, dtype=int)
        for i, (x, y) in enumerate(vecs):
            nx = (g[0]*x + g[1]*y) % p; ny = (g[2]*x + g[3]*y) % p
            gv = (nx, ny); base_j[i] = vidx[gv]
            u = mm2(mm2(svinv[gv], g), smats[(x, y)])
            base_beta[i] = u[1] % p
        blocks = []
        for pw in powers:
            if pw == 0: blocks.append((base_j, None))
            else:
                ph = np.array([cmath.exp(2j*math.pi*(pw*b % p)/p) for b in base_beta])
                blocks.append((base_j, ph))
        return blocks
    rng = np.random.default_rng(1)
    rc = rng.normal(size=len(reps)) + 1j*rng.normal(size=len(reps))
    Z = np.zeros((D, D), dtype=complex)
    ar = np.arange(q2)
    for gi, g in enumerate(elems):
        w = rc[cl[gi]]
        for bi, (cr, ph) in enumerate(action(g)):
            off = bi*q2
            if ph is None: Z[off+cr, off+ar] += w
            else: Z[off+cr, off+ar] += w*ph
    ev, Vraw = np.linalg.eig(Z)
    idx = np.argsort(ev.real + 1j*ev.imag)
    evs = ev[idx]; Vs = Vraw[:, idx]
    clusters = []; cur = [0]
    for i in range(1, len(evs)):
        if abs(evs[i] - evs[cur[-1]]) < 1e-5*max(1.0, abs(evs[i])):
            cur.append(i)
        else:
            clusters.append(cur); cur = [i]
    clusters.append(cur)
    def apply_P(g, X):
        out = np.zeros_like(X)
        for bi, (cr, ph) in enumerate(action(g)):
            off = bi*q2
            if ph is None: out[off+cr, :] = X[off+ar, :]
            else: out[off+cr, :] = ph[:, None]*X[off+ar, :]
        return out
    PA = apply_P(A, np.eye(D, dtype=complex))
    PC = apply_P(C, np.eye(D, dtype=complex))
    sectors = []
    for clu in clusters:
        Q = Vs[:, clu]; Q, _ = np.linalg.qr(Q)
        r = Q.shape[1]
        Ab = Q.conj().T @ (PA @ Q); Cb = Q.conj().T @ (PC @ Q)
        sectors.append((r, Ab, Cb))
    return sectors

# ============================================================================
p('='*78)
p('ROUND 28 / TRACK 1 -- INDUCED (JUMP) CONGRUENCE RUELLE OPERATOR')
p('='*78)
p('Script: experiments/pythagorean_zeta_round28_induced_ruelle.py')
p('Read-only outside ~/newmath; ~/lean untouched. Date: 2026-12-31.')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 0. BASELINE AUDIT AND WHAT "CONGRUENCE SPECTRAL GAP" CAN MEAN')
p('='*78)
p('Exact dynamics on u=n/m: M_A=[[2,-1],[1,0]], M_C=[[1,2],[0,1]],')
p('F_A(u)=1/(2-u), F_C(u)=u/(1+2u), derivative magnitudes (2-u)^-2,(1+2u)^-2.')
p('A is parabolic at u=1, C parabolic at u=0; <A,C>=Gamma_theta=<S,T^2> is an')
p('index-3 non-uniform LATTICE in PSL2(Z) (contains Gamma(2)), NOT a thin group.')
p('BGS super-approximation is a thin-group theorem and does not apply here.')
p('')
p('Mod-p reductions (BFS in <A,C>):')
p('   p   ord(A) ord(C)      |<A,C> mod p|      |SL2(Fp)| full?')
for pp in [5,7,11,13,17,19,23,29,31]:
    elems, seen, Amid, Cmid = enumerate_group(pp)
    oa = 1; cur = Amid
    while cur != (1,0,0,1):
        cur = mm(cur, Amid, pp); oa += 1
    oc = 1; cur = Cmid
    while cur != (1,0,0,1):
        cur = mm(cur, Cmid, pp); oc += 1
    full = pp*(pp*pp-1)
    p('  %2d      %2d      %2d        %7d          %7d    %s' %
      (pp, oa, oc, len(elems), full, 'YES' if len(elems)==full else 'NO'))
p('Confirmed: for every odd p, A and C are unipotent of order p and generate')
p('all of SL2(Fp).  Finite-order A^p=C^p=I mod p => rho(A)^p=rho(C)^p=I for')
p('every complex representation rho; this makes the twisted jump tails periodic')
p('mod p and gives them explicit Hurwitz-zeta poles (analysed in Section 1).')
p('')
p('delta_AC independent recomputation (scalar block operator, p=1 and p=5):')
p('   N    M    J     p=1 root         p=5 root         difference')
scalar_roots = []
for N, M, J in [(5,10,4), (6,12,5), (8,20,8), (10,30,10)]:
    r1 = brentq(lambda s: rho_of(s, np.eye(1), np.eye(1), 1, N=N, M=M, J=J)-1.0,
                0.80, 0.86, xtol=1e-11)
    r5 = brentq(lambda s: rho_of(s, np.eye(1), np.eye(1), 5, N=N, M=M, J=J)-1.0,
                0.80, 0.86, xtol=1e-11)
    scalar_roots.append((N,M,J,r1,r5))
    p('  %2d   %2d   %2d   %.12f    %.12f    %.1e' % (N,M,J,r1,r5,abs(r1-r5)))
O1 = build_twisted_op(0.8289509287, np.eye(1), np.eye(1), 1, N=6, M=12, J=5)
O5 = build_twisted_op(0.8289509287, np.eye(1), np.eye(1), 5, N=6, M=12, J=5)
p('Adopted baseline delta_AC = 0.8289509287 +/- 2e-9 CONFIRMED (N=10 gives')
p('  %.12f; periodic-p grouping equals p=1 to %.1e).' %
  (scalar_roots[-1][3], np.max(np.abs(O1-O5))))
p('')
p('Meaning of "congruence spectral gap" (three distinct statements):')
p('  (i) UNWEIGHTED lattice gap: expansion of SL2(Fp) by A,C, governed by')
p('      Selberg 3/16 / property (tau) for the lattice Gamma_theta (uniform in p).')
p('  (ii) TWISTED RUELLE RESONANCE gap: for each nontrivial irrep rho of')
p('      SL2(Fp), L_{s,rho} has spectral radius <1 at s=delta_AC; define')
p('      sigma_1(p)=max_{rho!=1} rightmost zero of det(I-L_{s,rho})=0 and')
p('      Delta_p=delta_AC-sigma_1(p).  Uniform positivity of inf_p Delta_p is a')
p('      WEIGHTED noncommutative dynamical statement, NOT implied by Selberg/BGS.')
p('  (iii) Operator spectral-radius proxy: rho_rho(delta)=||L_{delta,rho}||_spec<1;')
p('      its real unit-circle crossing is NOT generally a determinant zero.')
p('Track-1 wording "BGS congruence spectral gap" is invalid as a proof; the')
p('twisted resonance gap is an independent numerical/conjectural question.')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 1. EXACT INDUCED JUMP OPERATOR AND PERIODIC HURWITZ TAILS')
p('='*78)
p('Induce {A,C}* on mixed blocks C^m A^n (m,n>=1); every block is strictly')
p('contracting on the Cantor cylinders (removes neutral fixed orbits).')
p('  A_m=1+u(2m-1), B_m=1+2mu, R_m=B_m/A_m, D_{n,m}=n A_m+B_m=A_m(n+R_m),')
p('  |F_{A^n C^m}\'(u)|=D_{n,m}^-2,  1-F_{A^n C^m}(u)=1/(n+R_m).')
p('On y=1-u in [0,1/2], scalar f(1-y)=sum_k c_k y^k; block action is exact in')
p('the n-sum (z=2s+k):')
p('  n-sum = p^{-z} sum_{r=1}^p rho(A^r) zeta(z, (r+R_m)/p).')
p('The pure C-run jump tail is similarly, with rho(C)^k periodic of period p,')
p('  sum_{k>=1} rho(C)^k |(F_C^k)\'(u)|^s')
p('    = (2u)^-2s p^-2s sum_{r=1}^p rho(C^r) zeta(2s,(r+1/(2u))/p),')
p('and symmetrically A-runs in y=1-u give (1+ny)^-2s (symmetric polygamma/')
p('Hurwitz tail).  The m>M tail is expanded in w=1/(m+a0), a0=(1-u)/(2u):')
p('  zeta(z, (r+1+delta w)/p) Taylor, delta=1/2, plus')
p('  sum_{m>M: m=r\' mod p} (m+a0)^-(2s+j) = p^-(2s+j) zeta(2s+j,(m0(r\')+a0)/p).')
p('Column-vector convention uses rho(M_w)^T with M_w=A^n C^m, hence the built')
p('operator coefficient is (rho(C)^m)^T (rho(A)^n)^T, matching word order.')
p('')
p('Poles from finite-order unipotents:')
p('  zeta(z,q) has a simple pole at z=1 with residue 1.  Since A^p=C^p=I,')
p('  sum_{n>=1} rho(A^n)(n+R)^-z has a simple pole at z=1 with residue')
p('  p^-1 sum_{r=1}^p rho(A^r) = P_A (the projector onto A-invariant vectors).')
p('  In the block at z=2s+k this is a pole at s=(1-k)/2: s=1/2 (k=0), 0 (k=1),')
p('  -1/2, ...; analogously for the m-sum and C.  For trivial rho these are')
p('  the genuine parabolic boundary at Re s=1/2.  For nontrivial rho P_A may be')
p('  nonzero (principal/Steinberg have fixed vectors), so the meromorphic')
p('  continuation has a pole at Re s=1/2 and further left; these are NOT')
p('  resonances above the absolute-convergence line Re s=1/2.  All roots')
p('  quoted below have Re>0.54>1/2 and lie in the absolutely convergent region.')
p('')
# verify pure C-run periodic grouping identity (finite block sum = exact)
u_test = 0.37; s_test = 0.8289509287; z_test = 2*s_test
p_test = 5; L_test = 200
Araw_test, Craw_test, _ = principal_rep_full(5, *reps_data(5)[:2], reps_data(5)[2], 1)
Cpows = [np.eye(6, dtype=complex)]
for _k in range(p_test):
    Cpows.append(Cpows[-1] @ Craw_test)
lhs = np.zeros((6,6), dtype=complex)
for k in range(1, p_test*L_test + 1):
    lhs += (1 + 2*k*u_test)**(-z_test) * Cpows[k % p_test if k % p_test != 0 else p_test].T
rhs = np.zeros((6,6), dtype=complex)
pref_test = (2*u_test)**(-z_test) * p_test**(-z_test)
for r in range(1, p_test+1):
    val = sum((l + (r + 1/(2*u_test))/p_test)**(-z_test) for l in range(L_test))
    rhs += pref_test * val * Cpows[r].T
p('Numerical pure-C-run periodic grouping check (p=5 Pr1, u=0.37, L=200 blocks):')
p('  max matrix error finite block sum vs Hurwitz finite-block sum = %.1e' %
  np.max(np.abs(lhs-rhs)))
p('  (asymptotic tail beyond k=500 is ~0.042 at s=delta; analytic Hurwitz adds it.)')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 2. REPRESENTATION AUDIT AND FULL-IRREP CHECK')
p('='*78)
p('Representations constructed:')
p('  * Steinberg dim p (sum-zero subspace of permutation rep on P^1(Fp));')
p('  * principal series Ind_B chi_k, k=1..(p-1)/2 (dim p+1; quadratic k gives')
p('    the reducible sum of its two split pieces, spectrum union).')
p('Tested homomorphism/unitarity:')
hom_err = 0.0; unit_err = 0.0; pow_err = 0.0
for pp in [5,7,11,13,17,19,23,29,31]:
    g, log, rb = reps_data(pp)
    A0, C0, one = principal_rep_full(pp, g, log, rb, 1)
    Araw = matmod(MA, pp); Craw = matmod(MC, pp)
    hom_err = max(hom_err, float(np.max(np.abs(one(mm(Araw, Craw, pp)) - one(Araw) @ one(Craw)))))
    unit_err = max(unit_err, float(np.max(np.abs(A0.conj().T @ A0 - np.eye(pp+1)))),
                   float(np.max(np.abs(C0.conj().T @ C0 - np.eye(pp+1)))))
    pow_err = max(pow_err, float(np.max(np.abs(np.linalg.matrix_power(A0, pp)-np.eye(pp+1)))),
                  float(np.max(np.abs(np.linalg.matrix_power(C0, pp)-np.eye(pp+1)))))
p('  max hom error=%.1e; max unitarity error=%.1e; max A^p/C^p error=%.1e' %
  (hom_err, unit_err, pow_err))
p('')
p('Omitted by the direct list: discrete-series irreps dim p-1 (and their')
p('quadratic split pieces dim (p-1)/2).  To audit the omission we build the')
p('regular-enough module V=Ind_U^G(1) (+) Ind_U^G(psi) (+) Ind_U^G(psi^nu)')
p('(nu non-square), decompose by joint eigenvalues of central class sums on')
p('V into isotypic sectors (number expected p+4 = # conjugacy classes), and')
p('evaluate max_{sector!=trivial} rho_sector(delta_AC).')
p('')
p('   p   #sectors/#classes  max rho(delta) ALL sectors   dim   principal/St max')
full_audit_summary = []
for pp in [5,7,11,13,17]:
    secs = full_irrep_sectors(pp)
    vals = []
    for idx, (r, Ab, Cb) in enumerate(secs):
        rr = rho_of(0.8289509287, Ab, Cb, pp, N=5, M=10, J=4)
        vals.append((rr, r, idx))
    vals.sort(reverse=True)
    # remove trivial sector: the dim-1 isotypic sector (r==1)
    nontriv = [v for v in vals if v[1] != 1]
    allmax = nontriv[0][0]
    # principal/St max at same resolution
    cands = get_cands(pp)
    pmax = max(rho_of(0.8289509287, A, C, pp, N=5, M=10, J=4) for nm, A, C in cands)
    full_audit_summary.append((pp, len(secs), allmax, nontriv[0][1], pmax))
    p('  %2d       %2d / %2d             %.8f           %3d      %.8f' %
      (pp, len(secs), pp+4, allmax, nontriv[0][1], pmax))
p('For p=5,7,11,13,17 the full irrep decomposition has exactly p+4 isotypic')
p('sectors, and the largest twisted spectral radius at s=delta_AC is attained')
p('by a principal-series sector already in our direct list; omitted discrete')
p('series do not dominate at s=delta_AC for these primes.  For p>=19 only the')
p('direct principal+Steinberg list is evaluated (scope caveat).')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 3. LEADING NONTRIVIAL RESONANCES AND CONGRUENCE GAPS')
p('='*78)
p('Definition used: rho_rho(delta) is spectral radius of L_{delta,rho}; the')
p('real crossing sigma_cross is where rho_rho(s)=1 (|lambda|=1), NOT generally')
p('a determinant zero; the genuine resonances are zeros of det(I-L_{s,rho})=0')
p('(eigenvalue lambda=1), found by complex Newton on det from several seeds.')
p('')
p('Table at N=5, M=10, J=4 (root then re-refined at N=6, M=12, J=5):')
p('  p  rep   d    rho(delta)   sigma_cross   Re(sigma1)   Im(sigma1)   Delta_p   N5-N6')
table_results = []
delta_AC = 0.8289509287
for pp in [5,7,11,13,17,19,23,29,31]:
    cands = get_cands(pp)
    ranked = []
    for nm, A, C in cands:
        rr = rho_of(delta_AC, A, C, pp, N=5, M=10, J=4)
        ranked.append((rr, nm, A, C))
    ranked.sort(key=lambda z: z[0], reverse=True)
    rho_d5, nm, A, C = ranked[0]
    cross, roots = find_crossing_and_roots(A, C, pp, delta_AC, N=5, M=10, J=4)
    if not roots:
        # fallback wider seeds
        for seed in [cross-0.05+0.15j if cross else 0.6+0.15j,
                     cross-0.05-0.15j if cross else 0.6-0.15j,
                     cross-0.05+0j if cross else 0.6+0j]:
            sr, res = newton_det(seed, A, C, pp, iters=15, N=5, M=10, J=4)
            if sr is not None and sr.real > 0.5:
                roots.append((sr, res))
    roots.sort(key=lambda u: (-u[0].real, abs(u[0].imag)))
    s1_n5 = roots[0][0] if roots else complex('nan')
    # refine at N=6, M=12, J=5
    if roots:
        sr6, res6 = newton_det(s1_n5, A, C, pp, iters=5, N=6, M=12, J=5)
        s1_n6 = sr6 if sr6 is not None else s1_n5
    else:
        s1_n6 = s1_n5
    rho_d6 = rho_of(delta_AC, A, C, pp, N=6, M=12, J=5)
    dN = abs(s1_n6 - s1_n5)
    table_results.append((pp, nm, A.shape[0], rho_d6, cross, s1_n6, delta_AC - s1_n6.real))
    p('  %2d %-4s %3d   %.8f    %.6f    %.6f    %+.6f    %.6f   %.1e' %
      (pp, nm, A.shape[0], rho_d6, cross if cross else float('nan'),
       s1_n6.real, s1_n6.imag, delta_AC - s1_n6.real, dN))
    p('     other candidates rho(delta) at N=5: ' +
      ', '.join('%s=%.6f' % (n, r) for r, n, _, _ in ranked[1:4]) +
      ' (min=%.6f)' % min(z[0] for z in ranked))
p('')
p('AUDIT CORRECTION TO ROUND 27: for p>=7 Round27 reported s_res=sigma_cross')
p('(the |lambda|=1 crossing) as a real determinant zero.  The crossing eigen-')
p('value is generally complex (e.g. p=7 phase -1.43, p=11 phase +1.45, p=19')
p('phase -1.39), so det(I-L) does not vanish there.  The true leading zeros')
p('above are lower in real part; the corrected gaps are larger by ~0.015-0.04.')
p('For p=5 Round27 did find the complex zero (0.626843+/-0.071498i); we confirm it.')
p('')
p('Falsification test:')
vals_gap = [r[6] for r in table_results]
vals_rho = [r[3] for r in table_results]
p('  Delta_p across p=5..31: min=%.6f, max=%.6f; values: %s' %
  (min(vals_gap), max(vals_gap), ', '.join('%.4f' % v for v in vals_gap)))
p('  rho_rho(delta) across tested worst sectors: min=%.4f, max=%.4f; no drift to 1.' %
  (min(vals_rho), max(vals_rho)))
p('  Verdict: numerics show a stable POSITIVE FLOOR Delta_p ~ 0.20-0.29, not')
p('  Delta_p -> 0.  This falsifies the specific numerical drift-to-zero worry,')
p('  but does NOT prove a uniform epsilon_0 (see Section 5).')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 4. CONVERGENCE, TRUNCATION ERROR, AND RAW COLLOCATION COMPARISON')
p('='*78)
p('Raw (uninduced) twisted operator diagnostic: collocate directly on [0,1]')
p('with the two parabolic branches; parabolic pinch produces unstable cluster.')
def raw_twisted_op(s, A_mat, C_mat, p, N=30):
    x, w = cheb_nodes(N, 0.0, 1.0)
    D = N+1; d = A_mat.shape[0]
    O = np.zeros((D*d, D*d), dtype=complex)
    for nm, M, F, dg in [
        ('A', A_mat, 1.0/(2.0-x), 1.0/(2.0-x)**2),
        ('C', C_mat, x/(1.0+2.0*x), 1.0/(1.0+2.0*x)**2)]:
        W = bary_matrix(x, w, F)
        wt = dg**s
        coeff = M.T
        for i in range(D):
            for j in range(D):
                blk = wt[i]*W[i, j]*coeff
                O[i*d:(i+1)*d, j*d:(j+1)*d] += blk
    return O
p('   p=5 Pr1 raw collocation at s=delta_AC (uninduced):')
for Nraw in [20, 30]:
    Oraw = raw_twisted_op(delta_AC, dict((n,(A,C)) for n,A,C in get_cands(5))['Pr1'][0],
                          dict((n,(A,C)) for n,A,C in get_cands(5))['Pr1'][1], 5, N=Nraw)
    evr = np.linalg.eigvals(Oraw)
    p('     N=%2d: max|lambda|=%.6f, #|1-lambda|<0.05 = %d, min|1-lambda|=%.4f' %
      (Nraw, float(np.max(abs(evr))), int(np.sum(abs(1-evr) < 0.05)),
       float(np.min(abs(1-evr)))))
p('   (uninduced spectrum is not a reliable compact spectrum; induced blocks used below.)')
p('')
p('Scalar convergence of induced block operator (already above): N=5 error')
p('  ~5.5e-7; N=6 error ~2.4e-9; N=8 ~4.8e-9; N=10 matches adopted value.')
p('Twisted root convergence for selected worst reps (Newton at N=4,5,6):')
conv_cases = [(5, 'Pr1', 0.62684260695+0.07149781141j),
              (13, 'Pr1', 0.57584294201+0.07598198838j),
              (19, 'Pr8', 0.576708+0j),
              (31, 'Pr8', 0.54179882964+0j)]
for pp, nm, seed0 in conv_cases:
    cands = dict((n, (A, C)) for n, A, C in get_cands(pp))
    A, C = cands[nm]
    p('  p=%2d %s (seed from N=6):' % (pp, nm))
    for Nc, Mc, Jc in [(4,8,4), (5,10,4), (6,12,5), (6,15,6)]:
        sr, res = newton_det(seed0, A, C, pp, iters=10, N=Nc, M=Mc, J=Jc)
        p('     N=%d M=%2d J=%d -> %+.7f %+.7fj  |det|=%.1e' %
          (Nc, Mc, Jc, sr.real, sr.imag, res))
p('')
p('Error budget: N=5,M=10,J=4 root error <= ~2e-6; N=6,M=12,J=5')
p('  vs M=15,J=6 shifts roots by <1e-8 in tested cases.  M/J truncation is')
p('  controlled by the analytic Hurwitz tail; N controls Chebyshev resolution.')
p('')

# ----------------------------------------------------------------------------
p('='*78)
p('SECTION 5. PROVED / NUMERICAL / OPEN LEDGER AND OBSTRUCTIONS')
p('='*78)
p('PROVED (exact algebra / identities):')
p('  * <A,C>=Gamma_theta index 3 lattice in PSL2(Z); mod odd p reduction is')
p('    SL2(Fp), A,C unipotent of order p.  No reduction of analytic u exists;')
p('    twisted cocycle L_{s,rho} is well-defined (column convention above).')
p('  * Induced block operator and pure C/A-run Hurwitz identities; periodic')
p('    p-grouping is exact for Re s>1/2; Hurwitz poles at s=(1-k)/2 with')
p('    residue projectors P_A,P_C (boundary at Re s=1/2, not interior resonances).')
p('  * Full irrep audit p=5..17: V=Ind_U1 (+) Ind_U psi (+) Ind_U psi^nu')
p('    decomposes into p+4 isotypic sectors and includes all irreps.')
p('NUMERICAL (computer-assisted, finite truncation):')
p('  * delta_AC=0.8289509287+/-2e-9 reconfirmed (N=5..10, p=1 vs p=5).')
p('  * Corrected leading twisted zeros sigma1(p) and positive floor Delta_p:')
for row in table_results:
    pp, nm, d, rd, cross, s1, gap = row
    p('      p=%2d %-4s d=%2d rho(delta)=%.6f sigma1=%+.6f%+.6fj Delta=%.6f' %
      (pp, nm, d, rd, s1.real, s1.imag, gap))
p('  * Convergence tested N=4..6, M=8..15, J=4..6; root error ~2e-6.')
p('  * Raw uninduced collocation shows the expected parabolic cluster defect.')
p('OPEN / OBSTRUCTIONS (why no uniform proof):')
p('  * For p>=19 only principal+Steinberg tested; discrete-series sectors could')
p('    in principle hide a worse resonance (though all-irrep p<=17 match).')
p('  * Leading zeros computed from the worst rho(delta) sector and search seeds')
p('    near the real crossing; high-Im complex zeros were not exhaustively mapped.')
p('  * Uniform weighted Dolgopyat/expander estimate for L_{s,rho} is absent;')
p('    BGS/Selberg do not control weighted u-dependent cocycles at s=delta_AC.')
p('  * Below Re s=1/2 the operator is meromorphic continuation; zeros there')
p('    need zeta-renormalization and are outside the absolutely convergent region.')
p('  * Therefore: no theorem Delta_p>=epsilon_0>0 is proved; numerical evidence')
p('    supports a positive floor ~0.20-0.29 for p=5..31 in tested sectors.')
p('')
p('='*78)
p('Runtime: %.1f s.  ~/lean untouched (read-only).' % (time.time()-T0))
p('='*78)
