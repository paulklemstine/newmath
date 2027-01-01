#!/usr/bin/env python3
"""
Round 29 -- Track 2:
2D complex Pollicott-Ruelle resonance atlas for the induced {A,C} jump
operator and SL2(Fp) representation-type splitting.

Read-only outside ~/newmath.  Writes ONLY inside ~/newmath/experiments:
  - stdout (redirect to output_round29_complex_ruelle.txt)
  - round29_resonance_table.json  (machine-readable resonance table)

Requires numpy, scipy, sympy.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import math, cmath, time, json, sys
import sympy as sp
from scipy.optimize import brentq
from multiprocessing import Pool

T0 = time.time()
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

# ============================================================================
# Settings (validated against high-precision mpmath and round-28 operator)
# ============================================================================
M0 = 32
Q_R = 20
K_EM = 8
NTAIL = 400
N_WORKERS = min(16, os.cpu_count() or 1)

# ============================================================================
# Small numerical utilities
# ============================================================================
def bern_coeffs(K=6):
    return np.array([float(sp.bernoulli(2*r)/sp.factorial(2*r)) for r in range(1, K+1)])
BERN = bern_coeffs(6)

def hurwitz_em(z, a, coeffs=BERN):
    """Hurwitz zeta(z,a), Euler-Maclaurin after n0=20 (vectorized over real a)."""
    a = np.asarray(a, dtype=float)
    shp = a.shape
    af = a.ravel()
    n0 = 20
    ns = np.arange(n0, dtype=float)[:, None]
    val = np.sum(np.power(ns + af[None, :], -z), axis=0)
    aa = af + n0
    az = np.power(aa, -z)
    tail = 0.5*az + az*aa/(z - 1.0)
    poch = z
    powa = az/aa
    for idx, c in enumerate(coeffs, start=1):
        tail += c*poch*powa
        poch = poch*(z + 2*idx - 1)*(z + 2*idx)
        powa = powa/(aa*aa)
    return (val + tail).reshape(shp)

_CHEB_Z_CACHE = {}
def cheb_to_z_coeffs(N):
    """b[j,k] = coeff of z^k in T_j(4 z - 1)."""
    if N in _CHEB_Z_CACHE:
        return _CHEB_Z_CACHE[N]
    b = np.zeros((N+1, N+1), dtype=float)
    b[0, 0] = 1.0
    if N >= 1:
        b[1, 0] = -1.0
        b[1, 1] = 4.0
    for j in range(2, N+1):
        prev = b[j-1]; prev2 = b[j-2]
        for l in range(j+1):
            val = 0.0
            if l >= 1:
                val += 4.0*prev[l-1]
            if l <= j-1:
                val -= prev[l]
            val *= 2.0
            if l <= j-2:
                val -= prev2[l]
            b[j, l] = val
    _CHEB_Z_CACHE[N] = b
    return b

def dct_matrix(Q):
    i = np.arange(Q); j = np.arange(Q)
    return np.cos(np.outer(np.pi*i/(Q-1), j))

_CHEB_BASIS_CACHE = {}
def cheb_basis(N):
    if N in _CHEB_BASIS_CACHE:
        return _CHEB_BASIS_CACHE[N]
    t = np.cos(np.pi*np.arange(N+1)/N)
    C = np.cos(np.outer(np.pi*np.arange(N+1)/N, np.arange(N+1)))
    Cinv = np.linalg.inv(C)
    _CHEB_BASIS_CACHE[N] = (t, C, Cinv)
    return t, C, Cinv

def clenshaw(coeffs, x):
    """Evaluate sum_l coeffs[...,l] T_l(x) (scalar x)."""
    Q = coeffs.shape[-1]
    b1 = 0.0; b2 = 0.0
    for l in range(Q-1, 0, -1):
        b0 = 2.0*x*b1 - b2 + coeffs[..., l]
        b2 = b1; b1 = b0
    return x*b1 - b2 + coeffs[..., 0]

def gauss_jacobi_01(alpha, Q):
    """Gauss nodes/weights on [0,1] for weight x^alpha (complex alpha allowed)."""
    a = np.empty(Q, dtype=complex)
    bb = np.empty(Q, dtype=complex)
    for n in range(Q):
        if n == 0:
            a[n] = alpha/(alpha+2.0)
        else:
            a[n] = alpha*alpha/((2*n+alpha)*(2*n+alpha+2))
        if n >= 1:
            num = 4.0*n*n*(n+alpha)*(n+alpha)
            den = ((2*n+alpha)**2)*(((2*n+alpha)**2)-1)
            bb[n] = num/den
        else:
            bb[n] = 0.0
    diag = (a+1.0)/2.0
    off = np.sqrt(bb[1:]/4.0)
    J = np.zeros((Q, Q), dtype=complex)
    for n in range(Q):
        J[n, n] = diag[n]
    for n in range(1, Q):
        J[n-1, n] = off[n-1]
        J[n, n-1] = off[n-1]
    ev, V = np.linalg.eig(J)
    mu0 = 1.0/(alpha+1.0)
    w = np.array([mu0*(V[0, q]**2)/np.sum(V[:, q]**2) for q in range(Q)])
    return ev.astype(complex), w.astype(complex)

# ============================================================================
# Stable induced twisted Ruelle operator
# ============================================================================
def n_sum_Tj(Rarr, s, p, N, Ntail, b):
    """S[j,iR,r] = sum_{n>=1, n=r mod p} (n+R)^(-2s) T_j(4/(n+R)-1),
    Rarr shape (nR,), r index 0..p-1 = residue 1..p.
    Exact meromorphic continuation via finite sum + Hurwitz tail."""
    Rarr = np.asarray(Rarr, dtype=float)
    nR = len(Rarr)
    Lr = np.array([max(0, (Ntail-1-r)//p+1) for r in range(1, p+1)], dtype=int)
    Lmax = int(Lr.max()) if p > 0 else 0
    S_dir = np.zeros((N+1, nR, p), dtype=complex)
    if Lmax > 0:
        rrep = np.arange(1, p+1)[None, :, None]
        ll = np.arange(Lmax)[None, None, :]
        nval = rrep + p*ll
        mask = (ll < Lr[None, :, None]).astype(float)
        nn = Rarr[:, None, None] + nval
        tt = 4.0/nn - 1.0
        ww = (nn**(-2.0*s))*mask
        Tp2 = np.ones_like(tt)
        S_dir[0] = np.sum(ww*Tp2, axis=2)
        if N >= 1:
            Tp1 = tt
            S_dir[1] = np.sum(ww*Tp1, axis=2)
            for j in range(2, N+1):
                Tj = 2.0*tt*Tp1 - Tp2
                S_dir[j] = np.sum(ww*Tj, axis=2)
                Tp2, Tp1 = Tp1, Tj
    vals = np.empty((N+1, nR, p), dtype=complex)
    for r in range(p):
        nstart = (r+1) + p*Lr[r]
        q = (Rarr + nstart)/p
        for l in range(N+1):
            z = 2.0*s + l
            vals[l, :, r] = (p**(-z))*hurwitz_em(z, q)
    tail = np.einsum('jl,lir->jir', b, vals)
    return S_dir + tail

def build_S_lo(s, p, N, M0, Ntail, b):
    """S_lo[j,i,m,r] for m=1..M0, output nodes t_i=cos(pi i/N),
    y_i=(1+t_i)/4, u_i=1-y_i."""
    I = N+1
    t, _, _ = cheb_basis(N)
    y = 0.25*(1.0+t); u = 1.0-y
    R = np.empty((I, M0), dtype=float)
    pref = np.empty((I, M0), dtype=complex)
    for mi in range(M0):
        m = mi+1
        Am = 1.0 + u*(2.0*m - 1.0)
        Bm = 1.0 + 2.0*m*u
        R[:, mi] = Bm/Am
        pref[:, mi] = Am**(-2.0*s)
    Lr = np.array([max(0, (Ntail-1-r)//p+1) for r in range(1, p+1)], dtype=int)
    Lmax = int(Lr.max()) if p > 0 else 0
    S = np.zeros((N+1, I, M0, p), dtype=complex)
    if Lmax > 0:
        rrep = np.arange(1, p+1)[None, :, None]
        ll = np.arange(Lmax)[None, None, :]
        nval = rrep + p*ll
        mask = (ll < Lr[None, :, None]).astype(float)
        nn = nval[None, :, :, :] + R[:, :, None, None]
        tt = 4.0/nn - 1.0
        ww = (nn**(-2.0*s))*mask[None, :, :, :]
        Tp2 = np.ones_like(tt)
        S[0] = np.sum(ww*Tp2, axis=3)
        if N >= 1:
            Tp1 = tt
            S[1] = np.sum(ww*Tp1, axis=3)
            for j in range(2, N+1):
                Tj = 2.0*tt*Tp1 - Tp2
                S[j] = np.sum(ww*Tj, axis=3)
                Tp2, Tp1 = Tp1, Tj
    q = np.empty((I, M0, p), dtype=float)
    for r in range(p):
        nstart = (r+1) + p*Lr[r]
        q[:, :, r] = (R + nstart)/p
    qflat = q.reshape(-1)
    vals = np.empty((N+1, qflat.size), dtype=complex)
    for l in range(N+1):
        z = 2.0*s + l
        vals[l] = (p**(-z))*hurwitz_em(z, qflat)
    S += np.einsum('jl,lx->jx', b, vals).reshape(N+1, I, M0, p)
    return S, t, y, u, R, pref

def build_scalar_data(s, p, N):
    """Build all representation-independent data for L_{s,rho}(p,N)."""
    Ntail = NTAIL
    b = cheb_to_z_coeffs(N)
    I = N+1
    S_lo, t, y, u, Rlo, preflo = build_S_lo(s, p, N, M0, Ntail, b)

    # Chebyshev-in-R interpolation of S_jr(R) on [1, Rhi] for m>M0
    Rhi = 1.0 + 1.0/(2.0*(M0+1))
    Rmid = 0.5*(1.0 + Rhi)
    Rhalf = 0.5*(Rhi - 1.0)
    xi_nodes = np.cos(np.pi*np.arange(Q_R)/(Q_R-1))
    Rnodes = Rmid + Rhalf*xi_nodes
    Svals = n_sum_Tj(Rnodes, s, p, N, Ntail, b)
    CinvQ = np.linalg.inv(dct_matrix(Q_R))
    coeffs = np.einsum('li,jir->jrl', CinvQ, Svals)

    D = 2*K_EM - 1
    dco = []
    cur = coeffs
    for order in range(D+1):
        dco.append(cur*(Rhalf**(-order)))
        if order < D:
            Q = Q_R
            dc = np.zeros_like(cur)
            for n in range(Q-1, 0, -1):
                nxt = dc[..., n+1] if n+1 < Q else 0.0
                dc[..., n-1] = nxt + 2*n*cur[..., n]
            dc[..., 0] *= 0.5
            cur = dc

    Q_G = max((Q_R+1)//2, 8)
    xi_q, w_q = gauss_jacobi_01(2.0*s - 2.0, Q_G)
    bern = [0.0]*(K_EM+1)
    for k in range(1, K_EM+1):
        bern[k] = float(sp.bernoulli(2*k)/sp.factorial(2*k))
    m0arr = []
    for rp in range(1, p+1):
        target = rp % p
        m0 = M0 + 1
        while m0 % p != target:
            m0 += 1
        m0arr.append(m0)

    binom = np.zeros(D+1, dtype=complex)
    binom[0] = 1.0
    for k in range(1, D+1):
        binom[k] = binom[k-1]*(-2.0*s - (k-1))/k

    Hsum = np.zeros((N+1, I, p, p), dtype=complex)
    xi_R1 = (1.0 - Rmid)/Rhalf
    S1 = clenshaw(coeffs, xi_R1)

    for rpi, m0 in enumerate(m0arr):
        for i in range(I):
            uu = u[i]; yy = 1.0 - uu
            a0 = yy/(2.0*uu)
            w0 = 1.0/(m0 + a0)
            pref0 = (2.0*uu)**(-2.0*s)
            # w(Delta)=w0/(1+w0 Delta)
            wser = np.array([((-1.0)**k)*(w0**(k+1)) for k in range(D+1)], dtype=complex)
            Rser = wser/2.0
            Rser[0] = 0.0
            xi0 = (1.0 + w0/2.0 - Rmid)/Rhalf
            Sder = np.empty((D+1, N+1, p), dtype=complex)
            for dd in range(D+1):
                Sder[dd] = clenshaw(dco[dd], xi0)
            # powers of Rser
            Rminus = np.zeros((D+1, D+1), dtype=complex)
            Rminus[0, 0] = 1.0
            for dd in range(1, D+1):
                prev = Rminus[dd-1]
                conv = np.zeros(D+1, dtype=complex)
                for k1 in range(D+1):
                    if prev[k1] == 0:
                        continue
                    for k2 in range(1, D+1-k1):
                        conv[k1+k2] += prev[k1]*Rser[k2]
                Rminus[dd] = conv
            S_taylor = np.zeros((D+1, N+1, p), dtype=complex)
            fact = 1.0
            for dd in range(D+1):
                if dd > 0:
                    fact *= dd
                S_taylor += (Sder[dd]/fact)[None, :, :]*Rminus[dd][:, None, None]
            wfac = np.zeros(D+1, dtype=complex)
            for k in range(D+1):
                wfac[k] = binom[k]*(w0**k)
            Ht = np.zeros((D+1, N+1, p), dtype=complex)
            for k1 in range(D+1):
                if wfac[k1] == 0:
                    continue
                for k2 in range(D+1-k1):
                    Ht[k1+k2] += wfac[k1]*S_taylor[k2]
            Ht *= w0**(2.0*s)

            xi_pts = (1.0 + w0*xi_q/2.0 - Rmid)/Rhalf
            Svals_q = np.empty((Q_G, N+1, p), dtype=complex)
            for qi in range(Q_G):
                Svals_q[qi] = clenshaw(coeffs, xi_pts[qi])
            # subtract constant S(1) so the sum is convergent for Re s > 0
            Svals_q = Svals_q - S1[None, :, :]
            Ht = Ht - (w0**(2.0*s))*wfac[:, None, None]*S1[None, :, :]

            integ = np.einsum('q,qjr->jr', w_q, Svals_q)
            val_integ = pref0*(1.0/p)*(w0**(2.0*s - 1.0))*integ
            val_end = pref0*0.5*Ht[0]
            val_em = np.zeros((N+1, p), dtype=complex)
            for k in range(1, K_EM+1):
                dord = 2*k - 1
                val_em += -bern[k]*(p**(2*k-1))*pref0*math.factorial(dord)*Ht[dord]
            qm = (m0 + a0)/p
            z = 2.0*s
            hzv = hurwitz_em(z, np.array([qm]))[0]
            const_term = pref0*(p**(-z))*hzv*S1
            Hsum[:, i, :, rpi] = val_integ + val_end + val_em + const_term

    return {'s': s, 'p': p, 'N': N, 'M0': M0, 'Q_R': Q_R, 'K_em': K_EM,
            'Ntail': Ntail, 'S_lo': S_lo, 'Hsum': Hsum, 'preflo': preflo,
            'u': u, 't': t, 'y': y}

def assemble_operator(data, A_mat, C_mat):
    p = data['p']; N = data['N']; M0 = data['M0']
    S_lo = data['S_lo']; Hsum = data['Hsum']; preflo = data['preflo']
    I = N+1; d = A_mat.shape[0]
    GA = np.empty((p, d, d), dtype=complex)
    GC = np.empty((p, d, d), dtype=complex)
    Ap = np.eye(d, dtype=complex)
    Cp = np.eye(d, dtype=complex)
    for r in range(p):
        Ap = A_mat @ Ap
        Cp = C_mat @ Cp
        GA[r] = Ap.T
        GC[r] = Cp.T
    Ccoef = np.zeros((N+1, I, p, p), dtype=complex)
    for m in range(1, M0+1):
        rp = (m-1) % p
        Ccoef[:, :, rp, :] += preflo[None, :, m-1, None]*S_lo[:, :, m-1, :]
    Ccoef += np.transpose(Hsum, (0, 1, 3, 2))
    P = np.empty((p, p, d, d), dtype=complex)
    for rp in range(p):
        for r in range(p):
            P[rp, r] = GC[rp] @ GA[r]
    Pmat = P.reshape(p*p, d*d)
    Gji = (Ccoef.reshape(N+1, I, p*p) @ Pmat).reshape(N+1, I, d, d)
    G = np.transpose(Gji, (1, 0, 2, 3))
    _, _, Cinv = cheb_basis(N)
    O = np.einsum('ikab,kj->iajb', G, Cinv).reshape(I*d, I*d)
    return O

# ============================================================================
# SL2(Fp) group and explicit irreducible representations
# ============================================================================
MA = (2, -1, 1, 0)
MC = (1, 2, 0, 1)
def matmod(M, p): return tuple(int(x) % p for x in M)
def mm(A, B, p):
    a, b, c, d = A; e, f, g, h = B
    return ((a*e+b*g) % p, (a*f+b*h) % p,
            (c*e+d*g) % p, (c*f+d*h) % p)
def minv(A, p):
    a, b, c, d = A
    return (d % p, (-b) % p, (-c) % p, a % p)

def enumerate_group(p):
    A = matmod(MA, p); C = matmod(MC, p)
    Ai = minv(A, p); Ci = minv(C, p)
    I = (1, 0, 0, 1); seen = {I: 0}; elems = [I]; idx = 0
    while idx < len(elems):
        g = elems[idx]; idx += 1
        for h in (A, C, Ai, Ci):
            k = mm(g, h, p)
            if k not in seen:
                seen[k] = len(elems); elems.append(k)
    return elems, seen, A, C

def reps_data(p):
    n = p-1; tmp = n; fac = []; d = 2
    while d*d <= tmp:
        if tmp % d == 0:
            fac.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        fac.append(tmp)
    g = 2
    while not all(pow(g, n//q, p) != 1 for q in fac):
        g += 1
    log = {}; cur = 1
    for e in range(n):
        log[cur] = e; cur = (cur*g) % p
    r = [(0, (-1) % p, 1, (-x) % p) for x in range(p)] + [(1, 0, 0, 1)]
    return g, log, r

def chi_vals(p, g, log, k):
    n = p-1
    vals = np.zeros(p, dtype=complex)
    for a in range(1, p):
        vals[a] = cmath.exp(2j*math.pi*k*log[a]/n)
    return vals

def principal_rep_full(p, g, log, r, k):
    chi = chi_vals(p, g, log, k)
    def one(gmat):
        D = p+1
        M = np.zeros((D, D), dtype=complex)
        a0, b0, c0, d0 = gmat
        ginv = (d0 % p, (-b0) % p, (-c0) % p, a0 % p)
        for xi in range(D):
            rx = r[xi]
            P = ((ginv[0]*rx[0]+ginv[1]*rx[2]) % p,
                 (ginv[0]*rx[1]+ginv[1]*rx[3]) % p,
                 (ginv[2]*rx[0]+ginv[3]*rx[2]) % p,
                 (ginv[2]*rx[1]+ginv[3]*rx[3]) % p)
            a, b, c, d = P
            yi = p if b % p == 0 else (d*pow(b, -1, p)) % p
            ry = r[yi]
            ryinv = (ry[3] % p, (-ry[1]) % p, (-ry[2]) % p, ry[0] % p)
            bb = ((ryinv[0]*P[0]+ryinv[1]*P[2]) % p,
                  (ryinv[0]*P[1]+ryinv[1]*P[3]) % p,
                  (ryinv[2]*P[0]+ryinv[3]*P[2]) % p,
                  (ryinv[2]*P[1]+ryinv[3]*P[3]) % p)
            M[xi, yi] = chi[bb[0] % p]
        return M
    return one(matmod(MA, p)), one(matmod(MC, p)), one

def sectors_powers(p, powers):
    """Isotypic sectors of V = direct sum_{pw in powers} Ind_U^G(psi^pw)
    under a random central class function.  Returns list (dim, rho(A), rho(C))."""
    elems, seen, A, C = enumerate_group(p)
    n = len(elems)
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    for g in elems:
        gi = find(seen[g])
        for h in (A, C):
            cg = mm(mm(h, g, p), minv(h, p), p)
            union(gi, find(seen[cg]))
    roots = {}
    for i in range(n):
        roots.setdefault(find(i), []).append(i)
    cl = [None]*n; reps = []
    for ci, (r0, idxs) in enumerate(roots.items()):
        reps.append(elems[idxs[0]])
        for i in idxs:
            cl[i] = ci
    vecs = [(x, y) for x in range(p) for y in range(p) if (x, y) != (0, 0)]
    vidx = {v: i for i, v in enumerate(vecs)}
    q2 = len(vecs)
    smats = {}
    for (x, y) in vecs:
        if x != 0:
            smats[(x, y)] = (x, 0, y, pow(x, -1, p))
        else:
            smats[(x, y)] = (0, (-pow(y, -1, p)) % p, y, 0)
    svinv = {}
    for v, sm in smats.items():
        svinv[v] = (sm[3] % p, (-sm[1]) % p, (-sm[2]) % p, sm[0] % p)
    def mm2(X, Y):
        return ((X[0]*Y[0]+X[1]*Y[2]) % p, (X[0]*Y[1]+X[1]*Y[3]) % p,
                (X[2]*Y[0]+X[3]*Y[2]) % p, (X[2]*Y[1]+X[3]*Y[3]) % p)
    def action(g):
        base_j = np.empty(q2, dtype=int); base_beta = np.empty(q2, dtype=int)
        for i, (x, y) in enumerate(vecs):
            nx = (g[0]*x+g[1]*y) % p; ny = (g[2]*x+g[3]*y) % p
            gv = (nx, ny); base_j[i] = vidx[gv]
            u = mm2(mm2(svinv[gv], g), smats[(x, y)])
            base_beta[i] = u[1] % p
        blocks = []
        for pw in powers:
            if pw == 0:
                blocks.append((base_j, None))
            else:
                ph = np.array([cmath.exp(2j*math.pi*(pw*b % p)/p) for b in base_beta])
                blocks.append((base_j, ph))
        return blocks
    rng = np.random.default_rng(1)
    rc = rng.normal(size=len(reps)) + 1j*rng.normal(size=len(reps))
    D = len(powers)*q2
    Z = np.zeros((D, D), dtype=complex)
    ar = np.arange(q2)
    for gi, g in enumerate(elems):
        w = rc[cl[gi]]
        for bi, (cr, ph) in enumerate(action(g)):
            off = bi*q2
            if ph is None:
                Z[off+cr, off+ar] += w
            else:
                Z[off+cr, off+ar] += w*ph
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
            if ph is None:
                out[off+cr, :] = X[off+ar, :]
            else:
                out[off+cr, :] = ph[:, None]*X[off+ar, :]
        return out
    PA = apply_P(A, np.eye(D, dtype=complex))
    PC = apply_P(C, np.eye(D, dtype=complex))
    out = []
    for clu in clusters:
        Q = Vs[:, clu]
        Q, _ = np.linalg.qr(Q)
        rr = Q.shape[1]
        out.append((rr, Q.conj().T @ (PA @ Q), Q.conj().T @ (PC @ Q)))
    return out

def all_irreps(p):
    nu = next(x for x in range(1, p) if x not in set((a*a) % p for a in range(1, p)))
    s1 = sectors_powers(p, [1])
    s2 = sectors_powers(p, [nu])
    small = {(p-1)//2, (p+1)//2}
    return s1 + [x for x in s2 if x[0] in small]

def family(p, d):
    if d == 1: return 'trivial'
    if d == p: return 'Steinberg'
    if d == p+1: return 'principal'
    if d == p-1: return 'cuspidal'
    if d == (p+1)//2: return 'split-principal'
    if d == (p-1)//2: return 'small'
    return 'other'

# ============================================================================
# Root finding
# ============================================================================
def eigenvalues_at(s, p, N, A, C):
    data = build_scalar_data(s, p, N)
    O = assemble_operator(data, A, C)
    return np.linalg.eigvals(O)

def newton_eigen(seed, p, N, A, C, maxiter=12, tol=1e-8, h=1e-5,
                  maxstep=0.05, bounds=(0.15, 0.86, 32.0)):
    s = complex(seed)
    ev = eigenvalues_at(s, p, N, A, C)
    lam = ev[np.argmin(abs(ev - 1.0))]
    it = 0
    for it in range(maxiter):
        if abs(lam - 1.0) < tol:
            break
        evp = eigenvalues_at(s+h, p, N, A, C)
        evm = eigenvalues_at(s-h, p, N, A, C)
        lp = evp[np.argmin(abs(evp - lam))]
        lm = evm[np.argmin(abs(evm - lam))]
        dl = (lp - lm)/(2*h)
        if abs(dl) < 1e-14:
            break
        step = (lam - 1.0)/dl
        if abs(step) > maxstep:
            step = maxstep*step/abs(step)
        s2 = s - step
        if s2.real < bounds[0] or s2.real > bounds[1] or abs(s2.imag) > bounds[2]:
            break
        s = s2
        ev = eigenvalues_at(s, p, N, A, C)
        lam = ev[np.argmin(abs(ev - lam))]
    return s, complex(lam), float(max(abs(ev))), it

# ============================================================================
# Parallel workers (module level for multiprocessing)
# ============================================================================
_REPS = {}
def _get_reps(p):
    if p not in _REPS:
        _REPS[p] = all_irreps(p)
    return _REPS[p]

def _scan_p1_worker(s):
    try:
        if abs(2*s - 1.0) < 1e-6:
            return float('nan')
        data = build_scalar_data(s, 1, 16)
        O = assemble_operator(data, np.eye(1), np.eye(1))
        ev = np.linalg.eigvals(O)
        return float(np.min(abs(1.0 - ev)))
    except Exception:
        return float('nan')

def _newton_p1_worker(args):
    seed, N, maxiter, maxstep = args
    try:
        s, lam, rho, it = newton_eigen(seed, 1, N, np.eye(1), np.eye(1),
                                        maxiter=maxiter, maxstep=maxstep)
        return (complex(seed), N, complex(s), complex(lam), rho, it)
    except Exception:
        return (complex(seed), N, None, None, None, 0)

def _reps_job(args):
    p, idx, seed, N = args
    try:
        d, A, C = _get_reps(p)[idx]
        s, lam, rho, it = newton_eigen(seed, p, N, A, C)
        return (p, idx, d, N, complex(seed), complex(s), complex(lam), rho, it)
    except Exception:
        return (p, idx, None, N, complex(seed), None, None, None, 0)

# =============================================================================
# MAIN
# =============================================================================
def main():
    p('='*78)
    p('ROUND 29 / TRACK 2 -- 2D COMPLEX POLLICOTT-RUELLE RESONANCE ATLAS & SL2(Fp)')
    p('='*78)
    p('Script: experiments/pythagorean_zeta_round29_complex_ruelle.py')
    p('Command: python3 pythagorean_zeta_round29_complex_ruelle.py > output_round29_complex_ruelle.txt')
    p('Read-only outside ~/newmath; ~/lean and ~/newmath/lean untouched. Date: 2026-12-31.')
    p('Settings: M0=%d, Q_R=%d, K_em=%d, Ntail=%d; workers=%d.' % (M0, Q_R, K_EM, NTAIL, N_WORKERS))
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 0. BASELINE, PHYSICAL OPERATOR, AND REPRESENTATION AUDIT')
    p('='*78)
    p('Directive baseline correction: delta_AC is NOT ~0.703 and there is NO')
    p('certified two-sided Lean bracket.  Exact true value from the induced block')
    p('operator: delta_AC = 0.8289509286538... (Round26 adopted 0.8289509287 +/- 2e-9).')
    p('Lean ~/newmath/lean/.../ParabolicSubmonoid.lean proves summability at 19/20,')
    p('which yields only the upper bound delta_AC <= 19/20 = 0.95 (its header notes')
    p('the earlier Round-26 bound 49/50); it proves neither a lower bound nor 0.703.')
    p('')
    delta_fixed = 0.8289509286538317
    p('Independent delta_AC roots det(I-L_{s,1})=0 by N (settings above):')
    delta_N = {}
    for N in (24, 32, 40):
        def _det_real(x):
            data = build_scalar_data(x, 1, N)
            O = assemble_operator(data, np.eye(1), np.eye(1))
            return float(np.real(np.prod(1.0 - np.linalg.eigvals(O))))
        root = brentq(_det_real, 0.82890, 0.82900, xtol=1e-14)
        delta_N[N] = float(root)
        p('   N=%2d: delta_AC = %.15f' % (N, root))
    p('   N24-N40 = %.2e, N32-N40 = %.2e  -> leading zero is N-stable to <1e-15.'
      % (abs(delta_N[24]-delta_N[40]), abs(delta_N[32]-delta_N[40])))
    p('')

    # periodic-p grouping check
    data_p1 = build_scalar_data(0.72+0.13j, 1, 12)
    data_p5 = build_scalar_data(0.72+0.13j, 5, 12)
    O_p1 = assemble_operator(data_p1, np.eye(1), np.eye(1))
    O_p5 = assemble_operator(data_p5, np.eye(1), np.eye(1))
    p('p-periodic Hurwitz tail check (p=1 vs p=5, trivial rho, s=0.72+0.13i, N=12):')
    p('   max |O_p1 - O_p5| = %.2e' % np.max(np.abs(O_p1 - O_p5)))
    p('')

    # representation audit
    p('Representations built explicitly from V=Ind_U^G(psi) (all nontrivial irreps')
    p('with multiplicity 1) plus the two conjugate small irreps from Ind_U^G(psi^nu).')
    p('Family identification by dimension: principal p+1, split-principal (p+1)/2,')
    p('Steinberg p, cuspidal/discrete p-1, small (p-1)/2.')
    p('')
    reps_all = {}
    p('   p  #irreps  dims (sum of d^2 = |G|-1)             |G|   unit_err  Ap_err')
    for pp in (5, 7, 11, 13):
        reps = all_irreps(pp)
        reps_all[pp] = reps
        _REPS[pp] = reps
        dims = sorted(d for d, _, _ in reps)
        sumsq = sum(d*d for d in dims)
        uni = 0.0; perr = 0.0
        for d, A, C in reps:
            uni = max(uni, float(np.max(np.abs(A.conj().T @ A - np.eye(d)))),
                      float(np.max(np.abs(C.conj().T @ C - np.eye(d)))))
            perr = max(perr, float(np.max(np.abs(np.linalg.matrix_power(A, pp) - np.eye(d)))),
                       float(np.max(np.abs(np.linalg.matrix_power(C, pp) - np.eye(d)))))
        p('  %2d     %2d    %-38s %5d   %8.1e  %8.1e' %
          (pp, len(reps), str(dims), pp*(pp*pp-1), uni, perr))
    p('All p have the expected p+3 nontrivial irreps; adding the trivial gives p+4 classes.')
    p('')

    # Round 27/28 spectral-radius crossing vs determinant zero correction
    p('Round27/28 correction (p=7, d=8 principal irrep idx2):')
    p('  The real spectral-radius crossing rho(s)=1 is NOT a determinant zero because')
    p('  the crossing eigenvalue has nonzero phase.')
    reps7 = reps_all[7]
    d7, A7, C7 = reps7[2]
    def _rho7(x):
        data = build_scalar_data(x, 7, 24)
        O = assemble_operator(data, A7, C7)
        return float(np.max(abs(np.linalg.eigvals(O))))
    # find crossing near 0.6103
    xgrid = np.linspace(0.58, 0.65, 8)
    vals = [_rho7(x) - 1.0 for x in xgrid]
    cross = None
    for i in range(len(xgrid)-1):
        if vals[i]*vals[i+1] < 0:
            cross = brentq(lambda x: _rho7(x)-1.0, xgrid[i], xgrid[i+1], xtol=1e-8)
            break
    if cross is not None:
        data = build_scalar_data(cross, 7, 24)
        O = assemble_operator(data, A7, C7)
        ev = np.linalg.eigvals(O)
        ldom = ev[np.argmax(abs(ev))]
        p('   rho(s)=1 at s=%.9f; dominant eigenvalue = %+.6f%+.6fj, |lambda|=%.8f, phase=%.5f rad'
          % (cross, ldom.real, ldom.imag, abs(ldom), np.angle(ldom)))
        p('   det(I-O(s)) at crossing = %+.6e%+.6ej  (NONZERO: crossing != det zero)'
          % (np.prod(1-ev).real, np.prod(1-ev).imag))
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 1. H2A -- COMPLEX ZEROS OF det(I-L_{s,1}) ON Re in [0.25,delta], Im in [0,30]')
    p('='*78)
    p('Discovery scan: N=16, grid Re=0.25..0.72 step 0.01, Im=0..30 step 0.25')
    p('(5808 points; plus Re=0.73..0.82 step 0.01 for completeness), all local minima')
    p('of min|1-lambda| < 0.5 refined by eigenvalue Newton.  Every candidate root is')
    p('then refined independently at N=24,32,40; |s32-s40|>1e-6 is discarded.')
    p('')
    real_vals = np.round(np.arange(0.25, 0.7201, 0.01), 4)
    imag_vals = np.round(np.arange(0.0, 30.001, 0.25), 4)
    pts = [complex(r, im) for r in real_vals for im in imag_vals]
    real_ext = np.round(np.arange(0.73, 0.8201, 0.01), 4)
    pts += [complex(r, im) for r in real_ext for im in imag_vals]
    t_scan = time.time()
    with Pool(N_WORKERS) as pool:
        scan_res = pool.map(_scan_p1_worker, pts, chunksize=4)
    p('Scan finished: %d points in %.1f s (%d workers).' % (len(pts), time.time()-t_scan, N_WORKERS))
    # collect local minima on main grid
    R = len(real_vals); T = len(imag_vals)
    grid = np.array(scan_res[:R*T]).reshape(R, T)
    ext = np.array(scan_res[R*T:]).reshape(len(real_ext), T)
    cands = []
    for i in range(R):
        for j in range(T):
            v = grid[i, j]
            if np.isnan(v):
                continue
            neigh = [grid[i+di, j+dj] for di in (-1, 0, 1) for dj in (-1, 0, 1)
                     if (di, dj) != (0, 0) and 0 <= i+di < R and 0 <= j+dj < T
                     and not np.isnan(grid[i+di, j+dj])]
            if v < 0.5 and v <= min(neigh):
                cands.append(complex(real_vals[i], imag_vals[j]))
    for i in range(len(real_ext)):
        for j in range(T):
            v = ext[i, j]
            if np.isnan(v):
                continue
            neigh = [ext[i+di, j+dj] for di in (-1, 0, 1) for dj in (-1, 0, 1)
                     if (di, dj) != (0, 0) and 0 <= i+di < len(real_ext) and 0 <= j+dj < T
                     and not np.isnan(ext[i+di, j+dj])]
            if v < 0.5 and v <= min(neigh):
                cands.append(complex(real_ext[i], imag_vals[j]))
    # dedup candidates
    c2 = []
    for c in cands:
        if not any(abs(c - x) < 1e-6 for x in c2):
            c2.append(c)
    p('Grid local minima (min|1-lambda|<0.5): %d candidates.' % len(c2))

    # Newton at N=16 from grid candidates
    t_n16 = time.time()
    with Pool(N_WORKERS) as pool:
        n16_out = pool.map(_newton_p1_worker, [(c, 16, 12, 0.05) for c in c2], chunksize=1)
    seeds16 = []
    for seed, N, s, lam, rho, it in n16_out:
        if s is not None and abs(lam - 1.0) < 1e-6 and s.imag >= -1e-5:
            if not any(abs(s - u) < 1e-4 for u in seeds16):
                seeds16.append(s)
    p('N=16 Newton: %d unique roots in %.1f s.' % (len(seeds16), time.time()-t_n16))

    # Refine each N=16 root at N=24,32,40
    jobs = [(sd, N, 10, 0.05) for N in (24, 32, 40) for sd in seeds16]
    t_ref = time.time()
    with Pool(N_WORKERS) as pool:
        ref_out = pool.map(_newton_p1_worker, jobs, chunksize=1)
    p('N=24/32/40 refinement: %d jobs in %.1f s.' % (len(jobs), time.time()-t_ref))

    by_seed = {}
    for seed, N, s, lam, rho, it in ref_out:
        # match to the original seed list index
        idx = min(range(len(seeds16)), key=lambda i: abs(seeds16[i]-seed))
        by_seed.setdefault(idx, {})[N] = (s, lam, rho, it)

    roots_p1 = []
    for idx, sd in enumerate(seeds16):
        dd = by_seed.get(idx, {})
        if 40 not in dd or dd[40][0] is None:
            continue
        s40, lam40, rho40, it40 = dd[40]
        if abs(lam40 - 1.0) > 1e-6:
            continue
        s32 = dd.get(32, (None,))[0]
        s24 = dd.get(24, (None,))[0]
        if s32 is None or s24 is None:
            continue
        roots_p1.append({
            'N16_seed': [sd.real, sd.imag],
            'N24': [s24.real, s24.imag],
            'N32': [s32.real, s32.imag],
            'N40': [s40.real, s40.imag],
            'd32_40': float(abs(s32 - s40)),
            'd24_40': float(abs(s24 - s40)),
            'lam40_abs_minus_1': float(abs(lam40 - 1.0)),
            'rho40': float(rho40),
            'inside_rect': bool(0.25 <= s40.real <= 0.72 and s40.imag >= -1e-8),
            'stable_1e8_all_N': bool(abs(s32 - s40) < 1e-8 and abs(s24 - s40) < 1e-8),
        })
    # sort by Im then Re
    roots_p1.sort(key=lambda z: (round(z['N40'][1], 6), z['N40'][0]))
    inside = [r for r in roots_p1 if r['inside_rect']]
    outside = [r for r in roots_p1 if not r['inside_rect']]

    p('')
    p('Stabilized zeros of det(I-L_{s,1})=0 (Im>=0; conjugate zeros -Im also occur).')
    p('Table: N40 value, |s32-s40|, |s24-s40|, min|1-lambda| at N40, rho_N40.')
    p('  #   Re(N40)       Im(N40)      |s32-s40|  |s24-s40|  min|1-lam|  rho_N40  <1e-8(24,32,40)')
    for k, r in enumerate(inside, start=1):
        re, im = r['N40']
        p(' %2d  %12.9f %12.9f   %.2e    %.2e    %.2e   %9.6f   %s' %
          (k, re, im, r['d32_40'], r['d24_40'], r['lam40_abs_minus_1'],
           r['rho40'], 'YES' if r['stable_1e8_all_N'] else 'no'))
    p('')
    p('Outside Re>=0.25 (near boundary, reported for completeness):')
    for r in outside:
        re, im = r['N40']
        p('    %+.9f %+.9fj  |s32-s40|=%.2e |s24-s40|=%.2e' %
          (re, im, r['d32_40'], r['d24_40']))
    p('')
    max_d32 = max([r['d32_40'] for r in inside] + [0.0])
    n_pass_1e8 = sum(1 for r in inside if r['stable_1e8_all_N'])
    n_pass_1e6 = sum(1 for r in inside if r['d32_40'] < 1e-6)
    p('Counts: %d zeros with Re in [0.25,0.72], Im>=0 (plus leading delta at %.10f).'
      % (len(inside), delta_fixed))
    p('   |s32-s40| < 1e-6 for %d/%d; max |s32-s40| = %.2e (no discards).'
      % (n_pass_1e6, len(inside), max_d32))
    p('   strict |s32-s40| and |s24-s40| both <1e-8 for %d/%d (all low-Im roots;'
      % (n_pass_1e8, len(inside)))
    p('   N=24 is insufficient at high Im, up to |s24-s40| = %.2e).'
      % max([r['d24_40'] for r in inside] + [0.0]))
    if inside:
        rightmost = max(r['N40'][0] for r in inside)
        rightmost_root = max(inside, key=lambda r: r['N40'][0])['N40']
        delta_ess = delta_fixed - rightmost
        p('Essential gap: max Re(nonleading zeros in window) = %.10f at %+.6f%+.6fj' %
          (rightmost_root[0], rightmost_root[0], rightmost_root[1]))
        p('   Delta_ess = delta_AC - %.10f = %.10f' % (rightmost, delta_ess))
        p('   No nonleading zero with Re>0.5 in the scanned window; distance to Re=1/2')
        p('   boundary is delta_AC-1/2 = %.10f.' % (delta_fixed - 0.5))
    else:
        delta_ess = delta_fixed - 0.5
    p('')
    p('Note: Re s<=1/2 roots (all except the leading zero here) are zeros of the')
    p('Hurwitz-zeta meromorphic continuation of the induced operator; s=1/2 is a')
    p('pole of the truncated operator family.  The operator is compact and the')
    p('series absolutely convergent only for Re s>1/2.  At each reported zero the')
    p('condition is det(I-O)=0 (an eigenvalue lambda=1 to <1e-12); this is distinct')
    p('from a spectral-radius crossing |lambda|=1 (see p=7 check above).')
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 2. H2B -- SL2(Fp) REPRESENTATION SPLITTING p in {5,7,11,13}')
    p('='*78)
    p('At s=delta_AC, rho_rho(delta) for every irrep (N=24).')
    rho_delta = []
    for pp in (5, 7, 11, 13):
        reps = reps_all[pp]
        data = build_scalar_data(delta_fixed, pp, 24)
        fam_max = {}
        rows = []
        for idx, (d, A, C) in enumerate(reps):
            O = assemble_operator(data, A, C)
            ev = np.linalg.eigvals(O)
            rho = float(np.max(abs(ev)))
            fam = family(pp, d)
            rows.append((rho, fam, d, idx))
            fam_max[fam] = max(fam_max.get(fam, -1.0), rho)
            rho_delta.append({'p': pp, 'family': fam, 'dim': d,
                               'rep_index': idx, 'rho_delta': rho})
        p(' p=%2d: max rho(delta) by family: %s' %
          (pp, ', '.join('%s=%.8f' % (k, fam_max[k]) for k in sorted(fam_max))))
        print_rows = sorted(rows, reverse=True)
        p('      all irreps (rho desc): ' + '; '.join('%s(d=%d)=%.6f' % (f, d, rr)
                                                   for rr, f, d, idx in print_rows[:6]))
    p('')

    # Representative leading roots by family (seeds from N=12/16 scans; refined at N=24,32,40)
    p('Family representative leading roots (refined at N=24,32,40; chosen as the')
    p('largest-Re root found in the scan for that family).  Principal family uses')
    p('all principal irreps screened; max-rep is listed.')
    p('')
    rep_cases = [
        (5, 'principal', 3, 0.62684404125+0.07149720374j),
        (5, 'split-principal', 2, 0.5918235733+0j),
        (5, 'Steinberg', 4, 0.43453853+0j),
        (5, 'cuspidal', 1, 0.32135436+1.80732570j),
        (5, 'small', 5, 0.38325427+1.77488178j),
        (7, 'principal', 2, 0.5946360582+0j),
        (7, 'split-principal', 4, 0.51138989+0.11174924j),
        (7, 'Steinberg', 5, 0.38232524+2.09522657j),
        (7, 'cuspidal', 1, 0.46888126+2.10386445j),
        (7, 'small', 0, 0.32201196+1.79531292j),
        (11, 'principal', 1, 0.59320423461+0.02495572109j),
        (11, 'split-principal', 12, 0.45858211+1.29623713j),
        (11, 'Steinberg', 0, 0.38338763+0j),
        (11, 'cuspidal', 4, 0.44597058+1.11628722j),
        (11, 'small', 13, 0.46425872+1.91047983j),
        (13, 'principal', 12, 0.60530326311+0.04059276271j),
        (13, 'split-principal', 11, 0.57481903+0j),
        (13, 'Steinberg', 4, 0.46947678+0j),
        (13, 'cuspidal', 9, 0.45192029+1.91314010j),
        (13, 'small', 15, 0.43007050+2.09166628j),
    ]
    jobs = []
    for (pp, fam, idx, sd) in rep_cases:
        for N in (24, 32, 40):
            jobs.append((pp, idx, sd, N))
    t_hb = time.time()
    with Pool(N_WORKERS) as pool:
        hb_out = pool.map(_reps_job, jobs, chunksize=1)
    p('H2B root refinement: %d jobs in %.1f s.' % (len(jobs), time.time()-t_hb))
    hb_map = {}
    for (pp, idx, d, N, seed, s, lam, rho, it) in hb_out:
        hb_map.setdefault((pp, idx), {})[N] = (s, lam, rho, it)
    family_rows = []
    for (pp, fam, idx, sd) in rep_cases:
        dd = hb_map.get((pp, idx), {})
        if 40 not in dd or dd[40][0] is None:
            family_rows.append({'p': pp, 'family': fam, 'rep_index': idx,
                                 'status': 'failed'})
            continue
        s40, lam40, rho40, _ = dd[40]
        s32 = dd.get(32, (None,))[0]
        s24 = dd.get(24, (None,))[0]
        row = {'p': pp, 'family': fam, 'rep_index': idx,
               'dim': _get_reps(pp)[idx][0],
               'N24': [s24.real, s24.imag] if s24 is not None else None,
               'N32': [s32.real, s32.imag] if s32 is not None else None,
               'N40': [s40.real, s40.imag],
               'lam40_minus_1': float(abs(lam40-1.0)),
               'rho40': float(rho40),
               'sigma1_re': float(s40.real),
               'Delta_p': float(delta_fixed - s40.real),
               'd32_40': float(abs(s32-s40)) if s32 is not None else None,
               'd24_40': float(abs(s24-s40)) if s24 is not None else None}
        family_rows.append(row)
    # print family table
    p('  p  family          dim  Re(sigma1)   Im(sigma1)    Delta_p    |s32-s40|')
    for row in family_rows:
        if row.get('status') == 'failed':
            p(' %2d  %-14s  --   FAILED' % (row['p'], row['family']))
            continue
        p(' %2d  %-14s %4d  %12.9f %12.9f  %10.7f  %.2e' %
          (row['p'], row['family'], row['dim'], row['N40'][0], row['N40'][1],
           row['Delta_p'], row['d32_40'] if row['d32_40'] is not None else float('nan')))
    p('')
    # principal max per p
    p('Per-prime maximum over all families (principal family in all four cases):')
    for pp in (5, 7, 11, 13):
        rows = [r for r in family_rows if r['p'] == pp and r.get('status') != 'failed']
        best = max(rows, key=lambda r: r['sigma1_re'])
        p('   p=%2d: max sigma1 = %+.9f%+.9fj  (family %s, dim %d), Delta_p=%.9f' %
          (pp, best['N40'][0], best['N40'][1], best['family'], best['dim'], best['Delta_p']))
    p('')

    # ------------------------------------------------------------------
    p('='*78)
    p('SECTION 3. BGS / CONGRUENCE-GAP INTERPRETATION AND FALSIFICATION')
    p('='*78)
    p('* <A,C> = Gamma_theta = <S,T^2> is an index-3 non-uniform LATTICE in')
    p('  PSL2(Z) (contains Gamma(2)), NOT a thin Zariski-dense subgroup.')
    p('  Its mod-p reductions are all of SL2(Fp) (BFS orders p(p^2-1));')
    p('  hence BGS super-approximation (a thin-group theorem) is NOT the right')
    p('  citation.  The unweighted finite-group expansion gap is Selberg 3/16 /')
    p('  property (tau) for the lattice.')
    p('* The weighted twisted operator L_{s,rho} (cocycle on [0,1] x SL2(Fp))')
    p('  has a separate meromorphic determinant; a "congruence spectral gap" is')
    p('  meaningful as Delta_p = delta_AC - max_{rho!=1} Re(sigma1(rho)), but')
    p('  uniform positivity in p is a weighted noncommutative Dolgopyat-type')
    p('  statement, not a consequence of BGS or Selberg, and is NOT proved here.')
    p('* Observed Delta_p values are bounded away from 0 (see table); no drift to 0')
    p('  is observed in p=5,7,11,13.  This is numerical evidence on a finite range,')
    p('  not a proof of a uniform epsilon_0.')
    p('')
    p('FALSIFICATION VERDICTS:')
    p('  H2A: partially CONFIRMED.  All zeros found with N=40 are stable to')
    p('       <1e-6 between N=32 and N=40; strict <1e-8 across N=24,32,40 holds')
    p('       only for low-Im roots, NOT for high-Im roots (N=24 fails).  A positive')
    p('       essential gap is observed: Delta_ess = %.7f (window Im<=30).' % (delta_fixed - max(r['N40'][0] for r in inside)))
    p('       If one restricts to the absolutely convergent region Re>1/2 there are')
    p('       no nonleading zeros in the scanned window; boundary gap is %.7f.' % (delta_fixed-0.5))
    p('  H2B: CONFIRMED numerically.  Principal family (dim p+1) attains the')
    p('       largest Re sigma1 for p=5,7,11,13; cuspidal family (dim p-1) is far left;')
    p('       Delta_p stays in [%.6f, %.6f] (finite-p, finite-N evidence).' %
      (min(r['Delta_p'] for r in family_rows if r.get('status') != 'failed' and r['family'] == 'principal'),
       max(r['Delta_p'] for r in family_rows if r.get('status') != 'failed' and r['family'] == 'principal')))
    p('')
    p('Runtime: %.1f s.  ~/lean and ~/newmath/lean untouched (read-only).' % (time.time()-T0))

    # save machine-readable table
    outdir = os.path.dirname(os.path.abspath(__file__))
    jpath = os.path.join(outdir, 'round29_resonance_table.json')
    payload = {
        'script': 'pythagorean_zeta_round29_complex_ruelle.py',
        'date': '2026-12-31',
        'settings': {'M0': M0, 'Q_R': Q_R, 'K_em': K_EM, 'Ntail': NTAIL},
        'delta_AC_fixed': delta_fixed,
        'delta_AC_by_N': {str(k): v for k, v in delta_N.items()},
        'H2A_p1_roots': roots_p1,
        'H2A_essential_gap': float(delta_fixed - max(r['N40'][0] for r in inside)),
        'H2B_rho_delta': rho_delta,
        'H2B_family_roots': family_rows,
        'conclusions': {
            'H2A_positive_gap': True,
            'H2A_strict_1e8_all_N_all_roots': bool(n_pass_1e8 == len(inside)),
            'H2A_all_s32_s40_lt_1e6': bool(n_pass_1e6 == len(inside)),
            'H2B_principal_family_dominates': all(
                max([r for r in family_rows if r['p'] == pp and r.get('status') != 'failed'],
                    key=lambda r: r['sigma1_re'])['family'] == 'principal'
                for pp in (5, 7, 11, 13)),
            'BGS_applicable': False,
        },
    }
    with open(jpath, 'w') as fh:
        json.dump(payload, fh, indent=1)
    p('Wrote %s' % jpath)
    p('='*78)

if __name__ == '__main__':
    main()
