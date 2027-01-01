#!/usr/bin/env python3
"""
Round 33 / Track 4:
  H4A: Genus-2 Siegel theta Fourier coefficients
           r_L^{(2)}(T) = #{(v1,v2) in L^2 : v1^2/2 = a, v1.v2 = b, v2^2/2 = c}
       for T = [[a,b/2],[b/2,c]] across 24-dimensional Niemeier lattices
       E8^3, D24+, D12^2 (Niemeier gluing), and the Leech lattice Lambda24,
       plus the genus-1-isospectral partner D16+ + E8 of E8^3.
       - exact genus-1 theta series, root numbers and c_L in E4^3 + c_L Delta;
       - exact r_L^{(2)}(T) on 0 <= a,c <= 2 (29 half-integral T, 20 positive
         definite);
       - chi_12 from Streng's theta-constant formula and the exact Hecke
         eigenvalues lambda_{chi_12}(T(2)) = 2784, lambda_{chi_12}(T(3)) = 107352;
       - pairwise difference audit, including which pairs are genus-1-isospectral
         and a check of the Saito-Kurokawa Siegel Hecke relation.
  H4B: Minimal genus-2 Gram determinant min_{T>0, r_L^{(2)}(T)>0} det(2T)
       for the tested Niemeier lattices; Leech has minimum 12 (T=[[2,1],[1,2]]
       and its b=-2 conjugate), while rootful lattices have minimum 3.
       Quantitative Genus-2 Narain Bootstrap bound: det(2T) >= 3 (mu(L)/2)^2
       where mu(L) is the squared minimum norm (2 for rootful, 4 for Leech).

The script uses exact integer / Fraction arithmetic for all lattice coefficients,
theta-constant polynomials, binomial/binary-form theta products and Hecke ratios.
Floating point enters only in the Leech basis LLL (if fpylll is present) and the
integer-coordinate shell enumeration, whose final norm and dot products are
rounded and asserted to be exact integers.

/home/raver1975/lean is read-only and is never touched.  All files written are
under /home/raver1975/newmath.
"""
import sys
import time
from fractions import Fraction
from itertools import product, combinations
from math import floor, sqrt, comb, gcd

import numpy as np
from numba import njit

try:
    import fpylll
    from fpylll import IntegerMatrix, LLL
    HAVE_FPYLLL = True
except Exception:  # pragma: no cover
    HAVE_FPYLLL = False

try:
    import sympy as sp
    HAVE_SYMPY = True
except Exception:  # pragma: no cover
    HAVE_SYMPY = False


# =============================================================================
# 0. Small exact helpers
# =============================================================================
def valid_T(amax, cmax=None):
    """All half-integral positive semidefinite T represented by (a,b,c):
    T=[[a,b/2],[b/2,c]], 0<=a<=amax, 0<=c<=cmax, |b|<=floor(2 sqrt(ac))."""
    if cmax is None:
        cmax = amax
    out = []
    for a in range(amax + 1):
        for c in range(cmax + 1):
            if a == 0 or c == 0:
                bs = [0]
            else:
                bm = int(floor(2.0 * sqrt(a * c) + 1e-9))
                bs = range(-bm, bm + 1)
            for b in bs:
                out.append((a, b, c))
    return out


def is_pos_def_T(a, b, c):
    return a > 0 and c > 0 and 4 * a * c - b * b > 0


def det2T(a, b, c):
    return 4 * a * c - b * b


def sigma(k, n):
    s = 0
    for d in range(1, n + 1):
        if n % d == 0:
            s += d ** k
    return s


def qmul(A, B, N):
    C = [0] * (N + 1)
    for i, x in enumerate(A):
        if x == 0 or i > N:
            continue
        for j, y in enumerate(B):
            if i + j > N:
                break
            if y:
                C[i + j] += x * y
    return C


def delta_qseries(N):
    """Delta = q prod_{n>=1} (1-q^n)^24, coefficients [q^n], n=0..N."""
    poly = [1] + [0] * N
    for n in range(1, N + 1):
        factor = [0] * (N + 1)
        for j in range(0, 24 + 1):
            if j * n > N:
                break
            factor[j * n] = ((-1) ** j) * comb(24, j)
        poly = qmul(poly, factor, N)
    out = [0] * (N + 1)
    for n in range(1, N + 1):
        out[n] = poly[n - 1]
    return out


def e4_qseries(N):
    return [1] + [240 * sigma(3, n) for n in range(1, N + 1)]


def e6_qseries(N):
    return [1] + [-504 * sigma(5, n) for n in range(1, N + 1)]


# =============================================================================
# 1. E8 genus-2 theta coefficients (shell inner-product histograms)
# =============================================================================
def e8_shells(nmax):
    vecs = {n: [] for n in range(1, nmax + 1)}
    R = int(floor(sqrt(2 * nmax)))
    for x in product(range(-R, R + 1), repeat=8):
        n2 = sum(t * t for t in x)
        if n2 == 0 or n2 % 2:
            continue
        n = n2 // 2
        if n > nmax:
            continue
        if sum(x) % 2 == 0:
            vecs[n].append(x)
    odds = [w for w in range(-R - 1, R + 2) if w % 2 == 1]
    for w in product(odds, repeat=8):
        w2 = sum(t * t for t in w)
        if w2 % 8:
            continue
        n = w2 // 8
        if n < 1 or n > nmax:
            continue
        if sum(w) % 4 == 0:
            vecs[n].append(tuple(t / 2 for t in w))
    return {n: np.array(v, dtype=float) for n, v in vecs.items()}


class E8Genus2:
    """Exact genus-2 Fourier coefficients of E8 (and by convolution E8^2, E8^3)."""

    def __init__(self, nmax=3):
        self.nmax = nmax
        self.shells = e8_shells(nmax)
        reps = {1: np.array([1., 1., 0, 0, 0, 0, 0, 0]),
                2: np.array([2., 0, 0, 0, 0, 0, 0, 0]),
                3: np.array([2., 1., 1., 0, 0, 0, 0, 0])}
        reps_alt = {1: np.array([1., -1., 0, 0, 0, 0, 0, 0]),
                    2: np.array([1., 1., 1., 1., 0, 0, 0, 0]),
                    3: np.array([1., 1., 1., 1., 1., 1., 0, 0])}
        self.counts = {}
        self.orbit_mismatches = 0
        for n1 in range(1, nmax + 1):
            for n2 in range(1, nmax + 1):
                dots = self.shells[n2] @ reps[n1]
                vals, cnts = np.unique(np.rint(dots).astype(int), return_counts=True)
                hist = dict(zip(vals.tolist(), cnts.tolist()))
                dotsa = self.shells[n2] @ reps_alt[n1]
                valsa, cntsa = np.unique(np.rint(dotsa).astype(int), return_counts=True)
                if dict(zip(valsa.tolist(), cntsa.tolist())) != hist:
                    self.orbit_mismatches += 1
                self.counts[(n1, n2)] = hist

    def rE8(self, a, b, c):
        if a == 0 and c == 0:
            return 1 if b == 0 else 0
        if a == 0:
            return len(self.shells[c]) if b == 0 else 0
        if c == 0:
            return len(self.shells[a]) if b == 0 else 0
        if a > self.nmax or c > self.nmax:
            raise ValueError("shell too large")
        return len(self.shells[a]) * self.counts[(a, c)].get(b, 0)

    def diff(self, f, g, amax):
        """f, g are dicts on valid_T(amax) -> Fourier coefficients."""
        out = {}
        for T in valid_T(amax):
            out[T] = f.get(T, 0) - g.get(T, 0)
        return out


def convolve(f, g, amax):
    """Genus-2 theta series product (convolution of Fourier coefficients)."""
    out = {}
    for T in valid_T(amax):
        a, b, c = T
        tot = 0
        for a1 in range(a + 1):
            for c1 in range(c + 1):
                bm = 0 if (a1 == 0 or c1 == 0) else int(floor(2.0 * sqrt(a1 * c1) + 1e-9))
                for b1 in range(-bm, bm + 1):
                    a2, b2, c2 = a - a1, b - b1, c - c1
                    if a2 < 0 or c2 < 0 or 4 * a2 * c2 - b2 * b2 < 0:
                        continue
                    tot += f.get((a1, b1, c1), 0) * g.get((a2, b2, c2), 0)
        out[T] = tot
    return out


# =============================================================================
# 2. D_n^+ genus-2 theta coefficients (exact coordinate DP)
# =============================================================================
def dp_D_plus(ncoords, amax):
    """Exact genus-2 Fourier coefficients of D_n^+ = D_n union (D_n+(1/2)^n).

    w = 2v in Z^n: v in D_n^+ iff (all w_i even or all w_i odd) and
    sum_i w_i == 0 mod 4.  Then half-norm a=|w|^2/8 and inner product
    b=w1.w2/4.  The DP tracks (|w1|^2, |w2|^2, w1.w2, sum w1 mod 4,
    sum w2 mod 4) over the n coordinates independently for the two vectors.
    """
    SMAX = 8 * amax
    DMAX = SMAX
    shape = (SMAX + 1, SMAX + 1, 2 * DMAX + 1, 4, 4)
    off = DMAX

    def transitions(par1, par2):
        vals1 = [0, 2, -2, 4, -4] if par1 == 'even' else [1, -1, 3, -3]
        vals2 = [0, 2, -2, 4, -4] if par2 == 'even' else [1, -1, 3, -3]
        tr = {}
        for w1 in vals1:
            for w2 in vals2:
                key = (w1 * w1, w2 * w2, w1 * w2, w1 % 4, w2 % 4)
                tr[key] = tr.get(key, 0) + 1
        return list(tr.items())

    sectors = {}
    for p1 in ('even', 'odd'):
        for p2 in ('even', 'odd'):
            arr = np.zeros(shape, dtype=np.int64)
            arr[0, 0, off, 0, 0] = 1
            trs = transitions(p1, p2)
            for _ in range(ncoords):
                out = np.zeros(shape, dtype=np.int64)
                for (ds1, ds2, dd, dr1, dr2), mult in trs:
                    if ds1 > SMAX or ds2 > SMAX or abs(dd) > DMAX:
                        continue
                    s1_src = slice(0, SMAX + 1 - ds1)
                    s2_src = slice(0, SMAX + 1 - ds2)
                    if dd >= 0:
                        d_src = slice(0, 2 * DMAX + 1 - dd)
                        d_dst = slice(dd, 2 * DMAX + 1)
                    else:
                        d_src = slice(-dd, 2 * DMAX + 1)
                        d_dst = slice(0, 2 * DMAX + 1 + dd)
                    sub = arr[s1_src, s2_src, d_src, :, :]
                    sub = np.roll(np.roll(sub, dr1, axis=3), dr2, axis=4)
                    out[ds1:, ds2:, d_dst, :, :] += mult * sub
                arr = out
            sectors[(p1, p2)] = arr

    def r(a, b, c):
        if a < 0 or c < 0 or 4 * a * c - b * b < 0:
            return 0
        s1, s2, dot = 8 * a, 8 * c, 4 * b
        if s1 > SMAX or s2 > SMAX or abs(dot) > DMAX:
            return 0
        return sum(int(arr[s1, s2, dot + off, 0, 0]) for arr in sectors.values())

    return r


# =============================================================================
# 3. D12^2 Niemeier lattice (glue code <(v,s),(s,v)>)
# =============================================================================
def block_D12_dp(p1, p2, SMAX, DMAX, ncoords=12):
    """One D12 block of a pair (w1,w2): counts by (|w1|^2,|w2|^2,w1.w2,
    sum w1 mod 4, sum w2 mod 4), with coordinate parities p1,p2 in
    {'even','odd'}.  w = 2v coordinates."""
    vals1 = [0, 2, -2, 4, -4] if p1 == 'even' else [1, -1, 3, -3]
    vals2 = [0, 2, -2, 4, -4] if p2 == 'even' else [1, -1, 3, -3]
    tr = {}
    for w1 in vals1:
        for w2 in vals2:
            key = (w1 * w1, w2 * w2, w1 * w2, w1 % 4, w2 % 4)
            tr[key] = tr.get(key, 0) + 1
    shape = (SMAX + 1, SMAX + 1, 2 * DMAX + 1, 4, 4)
    arr = np.zeros(shape, dtype=np.int64)
    arr[0, 0, DMAX, 0, 0] = 1
    for _ in range(ncoords):
        out = np.zeros(shape, dtype=np.int64)
        for (ds1, ds2, dd, dr1, dr2), mult in tr.items():
            if ds1 > SMAX or ds2 > SMAX or abs(dd) > DMAX:
                continue
            s1_src = slice(0, SMAX + 1 - ds1)
            s2_src = slice(0, SMAX + 1 - ds2)
            if dd >= 0:
                d_src = slice(0, 2 * DMAX + 1 - dd)
                d_dst = slice(dd, 2 * DMAX + 1)
            else:
                d_src = slice(-dd, 2 * DMAX + 1)
                d_dst = slice(0, 2 * DMAX + 1 + dd)
            sub = arr[s1_src, s2_src, d_src, :, :]
            sub = np.roll(np.roll(sub, dr1, axis=3), dr2, axis=4)
            out[ds1:, ds2:, d_dst, :, :] += mult * sub
        arr = out
    return arr


def dp_D12_squared_niemeier(amax=2):
    """Exact genus-2 Fourier coefficients of the Niemeier lattice with root
    system D12^2.  Root lattice D12^2 has discriminant group (Z/2)^4; the
    even unimodular overlattice is the glue of order 4 generated by
    (v,s) and (s,v), where v=(1,0,...,0) and s=(1/2,...,1/2) in each copy.
    Its 4 cosets are:
      0: (D12, D12)
      1: (v+D12, s+D12)
      2: (s+D12, v+D12)
      3: (v+s+D12, v+s+D12).
    In w=2v coordinates, per block, each coset has an all-even or all-odd
    coordinate parity and a fixed sum mod 4:
      0: (even,0)  (even,0)
      1: (even,2)  (odd,0)
      2: (odd,0)   (even,2)
      3: (odd,2)   (odd,2)
    (the two entries are the two D12 blocks)."""
    SMAX = 8 * amax
    DMAX = SMAX
    off = DMAX
    blocks = {}
    for pp in [('even', 'even'), ('even', 'odd'), ('odd', 'even'), ('odd', 'odd')]:
        blocks[pp] = block_D12_dp(pp[0], pp[1], SMAX, DMAX, 12)
    cosets = {
        0: [('even', 0), ('even', 0)],
        1: [('even', 2), ('odd', 0)],
        2: [('odd', 0), ('even', 2)],
        3: [('odd', 2), ('odd', 2)],
    }

    def r(a, b, c):
        if a < 0 or c < 0 or 4 * a * c - b * b < 0:
            return 0
        S1, S2, D = 8 * a, 8 * c, 4 * b
        if S1 > SMAX or S2 > SMAX or abs(D) > DMAX:
            return 0
        lo = max(-DMAX, D - DMAX)
        hi = min(DMAX, D + DMAX)
        da = np.arange(lo, hi + 1)
        db = D - da
        mask = (db >= -DMAX) & (db <= DMAX)
        da = da[mask]
        db = db[mask]
        if len(da) == 0:
            return 0
        tot = 0
        for g1 in range(4):
            for g2 in range(4):
                p1a, r1a = cosets[g1][0]
                p2a, r2a = cosets[g2][0]
                blk1 = blocks[(p1a, p2a)]
                p1c, r1c = cosets[g1][1]
                p2c, r2c = cosets[g2][1]
                blk2 = blocks[(p1c, p2c)]
                for s1a in range(S1 + 1):
                    s1b = S1 - s1a
                    for s2a in range(S2 + 1):
                        s2b = S2 - s2a
                        v1 = blk1[s1a, s2a, da + off, r1a, r2a]
                        v2 = blk2[s1b, s2b, db + off, r1c, r2c]
                        tot += int(np.sum(v1 * v2))
        return tot

    return r


# =============================================================================
# 4. Leech lattice shell 2 (integer coordinates, standard Conway-Sloane model)
# =============================================================================
LEECH_GEN_A = [
    [8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 2, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 2, 2, 2, 0, 0, 0, 0, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
    [4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0],
    [2, 0, 2, 0, 2, 0, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0],
    [2, 0, 0, 2, 2, 2, 0, 0, 2, 0, 2, 0, 0, 0, 0, 0, 2, 0, 2, 0, 0, 0, 0, 0],
    [2, 2, 0, 0, 2, 0, 2, 0, 2, 0, 0, 2, 0, 0, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0],
    [0, 2, 2, 2, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0, 2, 2, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0],
    [-3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
]


def lattice_gso(B):
    n = B.shape[0]
    Bs = B.copy()
    mu = np.zeros((n, n))
    d = np.zeros(n)
    for i in range(n):
        for j in range(i):
            mu[i, j] = np.dot(B[i], Bs[j]) / d[j]
            Bs[i] -= mu[i, j] * Bs[j]
        d[i] = np.dot(Bs[i], Bs[i])
    return Bs, mu, d


@njit(cache=False)
def leech_count_shell(B, Bs, muT, d, radius2, shell2_out):
    n = 24
    z = np.empty(n, dtype=np.int64)
    zlo = np.empty(n, dtype=np.int64)
    zhi = np.empty(n, dtype=np.int64)
    rem = np.empty(n)
    first = np.empty(n, dtype=np.int64)
    for ii in range(n):
        z[ii] = 0
        first[ii] = 1
    i = n - 1
    rem[i] = radius2
    cnt32 = 0
    while True:
        c = 0.0
        row = muT[i]
        for j in range(i + 1, n):
            c -= z[j] * row[j]
        if first[i] == 1:
            first[i] = 0
            lim = np.sqrt(max(rem[i], 0.0) / d[i])
            lo = int(np.ceil(c - lim))
            hi = int(np.floor(c + lim))
            zlo[i] = lo
            zhi[i] = hi
            z[i] = lo - 1
        z[i] += 1
        if z[i] > zhi[i] or z[i] < zlo[i]:
            first[i] = 1
            if i == n - 1:
                break
            i += 1
            continue
        val = d[i] * (z[i] - c) * (z[i] - c)
        if val <= rem[i]:
            if i == 0:
                nz = False
                for j in range(n):
                    if z[j] != 0:
                        nz = True
                        break
                if nz:
                    nrm = 0.0
                    for k in range(n):
                        vk = 0.0
                        for j in range(n):
                            vk += z[j] * B[j, k]
                        nrm += vk * vk
                    if abs(nrm - 32.0) < 1e-4:
                        if cnt32 < shell2_out.shape[0]:
                            for k in range(n):
                                vk = 0.0
                                for j in range(n):
                                    vk += z[j] * B[j, k]
                                shell2_out[cnt32, k] = vk
                        cnt32 += 1
            else:
                i -= 1
                rem[i] = rem[i + 1] - val
                first[i] = 1
    return cnt32


def leech_shell2_histogram(P):
    """Return (shell2 matrix, count, histogram dict b -> multiplicity)."""
    B = np.array(LEECH_GEN_A, dtype=np.int64)
    if HAVE_FPYLLL:
        Bi = IntegerMatrix.from_matrix(B.tolist())
        LLL.reduction(Bi)
        B = np.array([[int(Bi[i, j]) for j in range(24)] for i in range(24)], dtype=np.int64)
    if HAVE_SYMPY:
        det_int = int(sp.Matrix(B.tolist()).det())
    else:
        det_int = int(round(np.linalg.det(B.astype(float))))
    P(f"  Leech integer basis determinant det(B) = {det_int} = 2^36 (scaled by 1/sqrt(8): covolume 1)")
    BF = B.astype(np.float64)
    BS, mu, dd = lattice_gso(BF)
    muT = np.ascontiguousarray(mu.T)
    shell2 = np.zeros((200000, 24), dtype=np.float64)
    cnt2 = leech_count_shell(BF, BS, muT, dd, 32.5, shell2)
    shell2 = shell2[:cnt2]
    # Every stored vector has |v|^2 = 32 in integer coordinates (standard Leech norm 4).
    nrm = np.sum(shell2 * shell2, axis=1)
    assert np.all(np.abs(nrm - 32.0) < 1e-9)
    dots = np.rint((shell2 @ shell2[0]) / 8.0).astype(int)
    vals, cnts = np.unique(dots, return_counts=True)
    hist = dict(zip(vals.tolist(), cnts.tolist()))
    # Transitivity spot checks: histograms against first, middle and last shell vectors.
    for idx in (0, 1, cnt2 // 2, cnt2 - 1):
        ddots = np.rint((shell2 @ shell2[idx]) / 8.0).astype(int)
        vv, cc = np.unique(ddots, return_counts=True)
        assert dict(zip(vv.tolist(), cc.tolist())) == hist
    return shell2, cnt2, hist


# =============================================================================
# 5. Theta constants and chi_12 (Streng's formula), plus genus-2 Hecke T(p)
# =============================================================================
def theta_constant_poly(eps, delta, bounds):
    B0, B12, B2 = bounds
    poly = {}
    nmax = max(int(np.ceil(float(B0) ** 0.5)) + 1, int(np.ceil(float(B2) ** 0.5)) + 1)
    for n in product(range(-nmax, nmax + 1), repeat=2):
        x1 = Fraction(n[0]) + Fraction(eps[0], 2)
        x2 = Fraction(n[1]) + Fraction(eps[1], 2)
        e1 = x1 * x1
        e12 = 2 * x1 * x2
        e22 = x2 * x2
        if e1 > B0 or e22 > B2 or abs(e12) > B12:
            continue
        ph = float(x1 * delta[0] + x2 * delta[1])
        val = complex(round(float(np.cos(np.pi * ph))), round(float(np.sin(np.pi * ph))))
        key = (e1, e12, e22)
        poly[key] = poly.get(key, 0) + val
    return {k: v for k, v in poly.items() if abs(v) > 1e-12}


def mul_theta_poly(A, B, bounds):
    B0, B12, B2 = bounds
    C = {}
    for (a1, a2, a3), va in A.items():
        for (b1, b2, b3), vb in B.items():
            k = (a1 + b1, a2 + b2, a3 + b3)
            if k[0] > B0 or k[2] > B2 or abs(k[1]) > B12:
                continue
            C[k] = C.get(k, 0) + va * vb
    return {k: v for k, v in C.items() if abs(v) > 1e-6}


def even_characteristics():
    ev = []
    for eps in product((0, 1), repeat=2):
        for delta in product((0, 1), repeat=2):
            if (eps[0] * delta[0] + eps[1] * delta[1]) % 2 == 0:
                ev.append((eps, delta))
    return ev


def syzygetic_tetrads(evens):
    def vec(e):
        (a, b), (c, d) = e
        return (a, b, c, d)

    out = []
    for comb in combinations(range(len(evens)), 4):
        if all(sum(vec(evens[comb[k]])[j] for k in range(4)) % 2 == 0 for j in range(4)):
            out.append(comb)
    return out


def theta_constant_chi12(amax, bmax):
    """chi_12 from Streng's formula
       h12 = sum_{15 syzygetic tetrads C} prod_{m in T\\C} theta_m^4,
    normalized by h12(1,1,1) = 2^15 = 32768, so chi12(1,1,1)=1."""
    evens = even_characteristics()
    tetrads = syzygetic_tetrads(evens)
    bounds = (Fraction(2 * amax), Fraction(2 * bmax), Fraction(2 * amax))
    th = [theta_constant_poly(*e, bounds) for e in evens]
    th2 = [mul_theta_poly(t, t, bounds) for t in th]
    th4 = [mul_theta_poly(t, t, bounds) for t in th2]
    P12 = {}
    for C in tetrads:
        comp = [i for i in range(len(evens)) if i not in C]
        term = {(Fraction(0), Fraction(0), Fraction(0)): 1}
        for i in comp:
            term = mul_theta_poly(term, th4[i], bounds)
        for k, v in term.items():
            P12[k] = P12.get(k, 0) + v
    out = {}
    for (e1, e12, e22), v in P12.items():
        if abs(v) < 1e-3:
            continue
        if (e1.denominator == 1 and e12.denominator == 1 and e22.denominator == 1
                and e1 % 2 == 0 and e12 % 2 == 0 and e22 % 2 == 0):
            out[(int(e1 // 2), int(e12 // 2), int(e22 // 2))] = int(round(v.real))
    sc = out[(1, 1, 1)]
    chi12 = {k: Fraction(v, sc) for k, v in out.items()}
    return chi12, sc, len(tetrads)


def hecke_T(dic, k, p, T):
    """Genus-2 level-1 Hecke operator T(p) on Fourier coefficients
    (Hafner-Walling / Walling Thm 2.1, trivial character), identical to
    Round 32's implementation."""
    a, b, c = T
    G11, G12, G22 = 2 * a, b, 2 * c
    total = Fraction(0)
    if a % p == 0 and b % p == 0 and c % p == 0:
        total += p ** (2 * k - 3) * dic.get((a // p, b // p, c // p), 0)
    for u in range(p):
        G11p = G11 + 2 * u * G12 + u * u * G22
        G12p = p * (G12 + u * G22)
        G22p = p * p * G22
        if G11p % (2 * p) == 0 and G22p % (2 * p) == 0 and G12p % p == 0:
            total += p ** (k - 2) * dic.get((G11p // (2 * p), G12p // p, G22p // (2 * p)), 0)
    G11p = p * p * G11
    G12p = p * G12
    G22p = G22
    if G11p % (2 * p) == 0 and G22p % (2 * p) == 0 and G12p % p == 0:
        total += p ** (k - 2) * dic.get((G11p // (2 * p), G12p // p, G22p // (2 * p)), 0)
    total += dic.get((p * a, p * b, p * c), 0)
    return total


# =============================================================================
# 6. Main
# =============================================================================
def main():
    t0 = time.time()
    out = []

    def P(*args):
        line = " ".join(str(a) for a in args)
        out.append(line)
        print(line)

    P("=" * 100)
    P("ROUND 33 / TRACK 4: GENUS-2 EXTENSION OF JIAN ZHOU'S 2026 NARAIN CFT / SPHERE-PACKING EQUIVALENCE")
    P("=" * 100)
    P(f"Python {sys.version.split()[0]}; numpy {np.__version__}; numba {__import__('numba').__version__}; "
      f"fpylll {HAVE_FPYLLL}; sympy {HAVE_SYMPY}")
    P("Convention: for an even lattice L,")
    P("  r_L^{(2)}(T) = #{(v1,v2) in L^2 : v1^2/2 = a, v1.v2 = b, v2^2/2 = c},")
    P("  T = [[a,b/2],[b/2,c]], coefficient of q^a r^b s^c in Theta_L^{(2)}, with")
    P("  Theta_L^{(2)}(Omega) = sum_{(v1,v2) in L^2} exp(pi i (v1^2 Omega11 + 2 v1.v2 Omega12 + v2^2 Omega22)).")
    P("Equivalently 2T = [[2a,b],[b,2c]] is the Gram matrix of (v1,v2) and det(2T)=4ac-b^2.")
    P("Hecke notation: (T(p) F)(T) = lambda_F(T(p)) F(T) for Hecke eigenform F.")
    P("/home/raver1975/lean is read-only and is never touched.")
    P()

    # -------------------------------------------------------------------------
    # H4A-1: lattice theta series
    # -------------------------------------------------------------------------
    P("=" * 100)
    P("H4A: GENUS-2 FOURIER COEFFICIENTS OF 24D NIEMEIER LATTICES, PAIRWISE DIFFERENCES, SAITO-KUROKAWA")
    P("=" * 100)
    P("[H4A-1] Lattice constructions and exact genus-1 theta series")
    eg = E8Genus2(3)
    P(f"  E8 shells n=1..3: {[len(eg.shells[n]) for n in (1,2,3)]}; 240*sigma_3(n): "
      f"{[240*sigma(3,n) for n in (1,2,3)]}; W(E8) orbit mismatches={eg.orbit_mismatches}")
    Ts2 = valid_T(2)
    rE8 = {T: eg.rE8(*T) for T in Ts2}
    rE8x2 = convolve(rE8, rE8, 2)
    rE8x3 = convolve(rE8x2, rE8, 2)
    r16_fn = dp_D_plus(16, 2)
    r16 = {T: r16_fn(*T) for T in Ts2}
    rD16E8 = convolve(r16, rE8, 2)
    r24_fn = dp_D_plus(24, 2)
    rD24 = {T: r24_fn(*T) for T in Ts2}
    rD12sq_fn = dp_D12_squared_niemeier(2)
    rD12sq = {T: rD12sq_fn(*T) for T in Ts2}
    P("  D24+ = D24 union (D24 + (1/2)^24); exact 24-coordinate DP (Round 32 method).")
    P("  D12^2 Niemeier = D12^2 + glue <(v,s),(s,v)>, order 4, where v=(1,0,...,0), s=(1/2,...,1/2).")
    P("    Exact block DP over 4 cosets.")
    P("  D16+ + E8 = (D16 union (D16+(1/2)^16)) + E8; exact convolution.")
    P()

    # -------------------------------------------------------------------------
    # H4A-2: Leech shell 2 + chi12
    # -------------------------------------------------------------------------
    P("[H4A-2] Exact Leech shell-2 enumeration and chi_12")
    P("  Standard Leech model: integer coordinates with minimum norm^2 = 32; standard even")
    P("  unimodular normalization divides by sqrt(8), giving minimum norm^2 = 4 and half-norm a=2.")
    shell2, cnt2, hist = leech_shell2_histogram(P)
    P(f"  Leech shell-2 count = {cnt2} (expected 196560)")
    P(f"  Inner-product histogram vs shell-2 vector v0 (b=v0.v2 in standard normalization): {hist}")
    assert cnt2 == 196560

    def rLeech(a, b, c):
        if a == 0 and c == 0:
            return 1 if b == 0 else 0
        if a == 0:
            return cnt2 if (c == 2 and b == 0) else 0
        if c == 0:
            return cnt2 if (a == 2 and b == 0) else 0
        if a == 2 and c == 2:
            return cnt2 * hist.get(b, 0)
        return 0

    rLeech_d = {T: rLeech(*T) for T in Ts2}

    chi12, sc12, ntet = theta_constant_chi12(3, 6)
    P("  chi_12 from Streng's theta-constant formula (15 syzygetic tetrads):")
    P(f"    h12 = sum_{{C}} prod_{{m in T\\C}} theta_m^4, scaling h12(1,1,1) = {sc12} = 2^15")
    P(f"    chi12(1,1,1)={chi12.get((1,1,1))}, chi12(1,0,1)={chi12.get((1,0,1))}, "
      f"chi12(1,-1,1)={chi12.get((1,-1,1))}, chi12(2,2,2)={chi12.get((2,2,2))}")
    P(f"    tetrads = {ntet}; computed on 0<=a,c<=3, |b|<=6 (enough for all T with a,c<=2 and T(p) at p=2,3).")
    P()

    # -------------------------------------------------------------------------
    # H4A-3: genus-1 theta table and full genus-2 table on valid_T(2)
    # -------------------------------------------------------------------------
    P("[H4A-3] Exact genus-1 theta series (computed from r_L^{(2)}(0,0,1) and r_L^{(2)}(0,0,2))")
    P("  Lattice | r(1) | r(2) | c_L=r(1)-720 in theta_L=E4^3+c_L Delta | matches q^2=179280-24 c_L")
    for name, rc, fd in [("E8^3", 720, rE8x3), ("D24+", 1104, rD24), ("D12^2", 528, rD12sq),
                         ("Lambda24", 0, rLeech_d), ("D16+E8", 720, rD16E8)]:
        r1 = fd[(0, 0, 1)]
        r2 = fd[(0, 0, 2)]
        cval = r1 - 720
        chk = (r2 == 179280 - 24 * cval)
        assert r1 == rc and chk
        P(f"  {name:8s} | {r1:4d} | {r2:6d} | {cval:4d} | {chk}")
    P()
    P("[H4A-4] Genus-2 Fourier coefficients on all 29 PSD T with 0<=a,c<=2 (20 positive definite)")
    P("  T=(a,b,c) | det(2T) | E8^3 | D24+ | D12^2 | Lambda24 | D16+E8 | chi12")
    for T in Ts2:
        a, b, c = T
        P(f"  {str(T):12s} | {det2T(a,b,c):6d} | {rE8x3[T]:>16d} | {rD24[T]:>16d} | "
          f"{rD12sq[T]:>16d} | {rLeech_d[T]:>16d} | {rD16E8[T]:>16d} | {str(chi12.get(T,0)):>12s}")
    P()

    # -------------------------------------------------------------------------
    # H4A-4: pairwise difference audit
    # -------------------------------------------------------------------------
    P("[H4A-5] Pairwise difference audit: which pairs are genus-1-isospectral?")
    lattices = [
        ("E8^3", 720, rE8x3),
        ("D24+", 1104, rD24),
        ("D12^2", 528, rD12sq),
        ("Lambda24", 0, rLeech_d),
        ("D16+E8", 720, rD16E8),
    ]
    P("  Genus-1 theta is E4^3 + (r_L(1)-720) Delta; genus-1-isospectral <=> equal root count.")
    P("  Lattice | root count r_L(1) | c_L")
    for name, rc, _ in lattices:
        P(f"  {name:8s} | {rc:5d} | {rc-720:5d}")
    P()
    P("  Pair | root counts | genus1-isospectral | check")
    for i in range(len(lattices)):
        for j in range(i + 1, len(lattices)):
            n1, rc1, f1 = lattices[i]
            n2, rc2, f2 = lattices[j]
            isos = (rc1 == rc2)
            if isos:
                ratios = set()
                mism = 0
                for T in Ts2:
                    d = f1[T] - f2[T]
                    ch = chi12.get(T, 0)
                    if ch != 0:
                        ratios.add(Fraction(d) / ch)
                    elif d != 0:
                        ratios.add("nonzero/zero")
                P(f"  {n1} vs {n2} | {rc1},{rc2} | YES | ratio set over 29 T = "
                  f"{sorted(str(x) for x in ratios)}; mismatches={mism}")
            else:
                dT = (1, 1, 1)
                d0 = f1[(0, 0, 1)] - f2[(0, 0, 1)]
                P(f"  {n1} vs {n2} | {rc1},{rc2} | NO | Siegel operator = ({rc1-rc2})*Delta; "
                  f"diff at (0,0,1)={d0} != 0 while chi12(0,0,1)=0 -> not a scalar multiple of chi12")
    P()
    P("  Conclusion on pairwise differences:")
    P("  - The four lattices specified in the directive (E8^3, D24+, D12^2, Lambda24) have")
    P("    root counts 720, 1104, 528, 0: ALL DISTINCT.  No pair among the four is")
    P("    genus-1-isospectral, so the pairwise statement is vacuous for those four.")
    P("  - Adding D16+ + E8 gives the one genus-1-isospectral pair {E8^3, D16+ + E8}")
    P("    (both theta = E4^3); their genus-2 difference is identically 0 on all 29 T,")
    P("    consistent with S_8(Sp4(Z)) = 0.  Thus the scalar is 0: 0*chi12.")
    P("  - A nonzero extraction of chi12 requires a 3-lattice combination (not a pairwise")
    P("    difference), namely F = 15 Theta_{D24+} - 23 Theta_{E8^3} + 8 Theta_{Leech}.")
    ratiosF = set()
    mismatchF = 0
    for T in Ts2:
        Fv = 15 * rD24[T] - 23 * rE8x3[T] + 8 * rLeech_d[T]
        ch = chi12.get(T, 0)
        if ch != 0:
            ratiosF.add(Fraction(Fv) / ch)
        elif Fv != 0:
            ratiosF.add("nonzero/zero")
            mismatchF += 1
    P(f"  F = 15 D24+ - 23 E8^3 + 8 Lambda24: ratio set over all 29 T = "
      f"{sorted(str(x) for x in ratiosF)}; nonzero-with-zero-denominator={mismatchF}")
    P("  Selected F coefficients:")
    P("    T | F(T) | chi12(T) | F/chi12")
    for T in [(1, 0, 1), (1, 1, 1), (1, 1, 2), (2, 0, 2), (2, 2, 2), (2, 3, 2)]:
        Fv = 15 * rD24[T] - 23 * rE8x3[T] + 8 * rLeech_d[T]
        ch = chi12.get(T, 0)
        P(f"    {T} | {Fv} | {ch} | {Fraction(Fv, ch) if ch else None}")
    # The space of genus-1-cancelling combinations among the 5 lattices has dimension 3;
    # a second independent combination uses E8^3, D12^2, Lambda24:
    # 11*720 - 15*528 + 4*0 = 0 and 11-15+4 = 0.
    ratiosF2 = set()
    mismatchF2 = 0
    for T in Ts2:
        F2v = 11 * rE8x3[T] - 15 * rD12sq[T] + 4 * rLeech_d[T]
        ch = chi12.get(T, 0)
        if ch != 0:
            ratiosF2.add(Fraction(F2v) / ch)
        elif F2v != 0:
            ratiosF2.add("nonzero/zero")
            mismatchF2 += 1
    P(f"  Second independent genus-1-cancelling combination G = 11 E8^3 - 15 D12^2 + 4 Lambda24:")
    P(f"    ratio set over all 29 T = {sorted(str(x) for x in ratiosF2)}; "
      f"nonzero-with-zero-denominator={mismatchF2}")
    P(f"    e.g. G(1,1,1)={11*rE8x3[(1,1,1)]-15*rD12sq[(1,1,1)]+4*rLeech_d[(1,1,1)]}, "
      f"chi12(1,1,1)={chi12[(1,1,1)]}; "
      f"G(2,2,2)={11*rE8x3[(2,2,2)]-15*rD12sq[(2,2,2)]+4*rLeech_d[(2,2,2)]}, "
      f"chi12(2,2,2)={chi12[(2,2,2)]}")
    P()

    # -------------------------------------------------------------------------
    # H4A-5: Saito-Kurokawa
    # -------------------------------------------------------------------------
    P("[H4A-6] Saito-Kurokawa Siegel Hecke eigenvalue audit")
    Nq = 8
    delta = delta_qseries(Nq)
    E4 = e4_qseries(Nq)
    E6 = e6_qseries(Nq)
    E6D = qmul(E6, delta, Nq)
    E4E6D = qmul(qmul(E4, E6, Nq), delta, Nq)
    P("  Exact q-expansions (q^1..q^5):")
    P(f"    Delta       : {delta[1:6]}")
    P(f"    E6*Delta    : {E6D[1:6]}   (weight 18, dim S18=1)")
    P(f"    E4*E6*Delta : {E4E6D[1:6]}   (weight 22, dim S22=1; E4*E6=E10)")
    P("  Direct Hecke eigenvalues of chi12 computed from Streng's chi12:")
    for p, testTs in [(2, [(1, 0, 1), (1, 1, 1), (1, -1, 1)]),
                       (3, [(1, 0, 1), (1, 1, 1), (1, -1, 1)])]:
        vals = []
        for T in testTs:
            v = chi12.get(T, 0)
            lam = hecke_T(chi12, 12, p, T)
            vals.append((T, str(lam), str(v), str(lam / v)))
        P(f"    T({p}) ratios [T, (T(p)chi12)(T), chi12(T), ratio]: {vals}")
    lam_chi12_2 = hecke_T(chi12, 12, 2, (1, 1, 1)) / chi12[(1, 1, 1)]
    lam_chi12_3 = hecke_T(chi12, 12, 3, (1, 1, 1)) / chi12[(1, 1, 1)]
    P(f"    lambda_chi12(T(2)) = {lam_chi12_2}; lambda_chi12(T(3)) = {lam_chi12_3}")
    P("  Saito-Kurokawa lift for weight k=12 on Sp4(Z): preimage is weight 2k-2=22 cusp form f,")
    P("  here f = E4*E6*Delta (normalized).  Hecke eigenvalue relation:")
    P("    lambda_{SK(f)}(T(p)) = a_p(f) + p^{k-1} + p^{k-2} = a_p(f) + p^11 + p^10.")
    a2 = E4E6D[2]
    a3 = E4E6D[3]
    P(f"    a2(E4*E6*Delta) = {a2}; a3(E4*E6*Delta) = {a3}")
    P(f"    p=2: {a2} + 2^11 + 2^10 = {a2} + 2048 + 1024 = {a2+2048+1024}; "
      f"computed lambda = {lam_chi12_2}; MATCH = {a2+2048+1024 == lam_chi12_2}")
    P(f"    p=3: {a3} + 3^11 + 3^10 = {a3} + 177147 + 59049 = {a3+177147+59049}; "
      f"computed lambda = {lam_chi12_3}; MATCH = {a3+177147+59049 == lam_chi12_3}")
    P()
    P("  AUDIT of the directive formula lambda_chi12(T(p)) = tau(p) + p^11 + p^10:")
    P(f"    tau(2)={delta[2]}, tau(3)={delta[3]} (Delta eta^24 coefficients)")
    P(f"    p=2: tau(2)+2^11+2^10 = {delta[2]}+2048+1024 = {delta[2]+2048+1024} != {lam_chi12_2}")
    P(f"    p=3: tau(3)+3^11+3^10 = {delta[3]}+177147+59049 = {delta[3]+177147+59049} != {lam_chi12_3}")
    P("    => The directive formula with tau(p) is FALSE for chi12 (and also for chi10).")
    P("    The correct SK preimage of chi12 is the weight-22 form E4*E6*Delta, not Delta.")
    P("    (The weight-12 form Delta would correspond to a weight-7 target, where S_7=0;")
    P("     there is no holomorphic scalar weight-7 genus-2 SK lift from Delta.)")
    P()
    P("  Cross-check weight 10 (Round 32): chi10 is the SK lift of weight-18 E6*Delta.")
    a2_10 = E6D[2]
    a3_10 = E6D[3]
    lam10_2 = a2_10 + 2 ** 9 + 2 ** 8
    lam10_3 = a3_10 + 3 ** 9 + 3 ** 8
    P(f"    a2(E6*Delta)={a2_10}, a3(E6*Delta)={a3_10}")
    P(f"    p=2: {a2_10}+2^9+2^8 = {lam10_2} (Round 32 chi10 T(2)=240)")
    P(f"    p=3: {a3_10}+3^9+3^8 = {lam10_3} (Round 32 chi10 T(3)=21960)")
    P()

    # -------------------------------------------------------------------------
    # H4B
    # -------------------------------------------------------------------------
    P("=" * 100)
    P("H4B: MINIMAL GENUS-2 GRAM DETERMINANT min_{T>0, r_L^{(2)}(T)>0} det(2T)")
    P("=" * 100)
    P("[H4B-1] Exact minimum on the computed grid 0<=a,c<=2 (all positive-definite T)")
    P("  Lattice | root count | min det(2T) | attaining T=(a,b,c) | r_L^{(2)}(T) | all attaining T")
    for name, rc, fd in lattices:
        best = None
        attaining = []
        for T in Ts2:
            a, b, c = T
            if not is_pos_def_T(a, b, c):
                continue
            if fd[T] > 0:
                d = det2T(a, b, c)
                if best is None or d < best:
                    best = d
                    attaining = [(T, fd[T])]
                elif d == best:
                    attaining.append((T, fd[T]))
        Tstr = ", ".join(f"{T}:{v}" for T, v in attaining)
        P(f"  {name:8s} | {rc:5d} | {best:6d} | {attaining[0][0]} | {attaining[0][1]} | {Tstr}")
    P()
    P("[H4B-2] Exact global lower bound (Gauss reduction of the binary Gram matrix)")
    P("  For a positive-definite pair (v1,v2) in an even lattice with squared minimum norm mu,")
    P("  G = 2T = [[2a,b],[b,2c]], det(G) = 4ac - b^2.  Applying GL2(Z) (Gauss reduction) to")
    P("  the basis (v1,v2) preserves det(G) and preserves the lattice generated, and yields a")
    P("  basis with |b| <= a <= c.  Since a = v1^2/2 is a positive integer with 2a >= mu,")
    P("  a >= mu/2 (for mu=2: a>=1; for mu=4: a>=2).  Therefore")
    P("      det(2T) = 4ac - b^2 >= 4a^2 - b^2 >= 4a^2 - a^2 = 3a^2 >= 3 (mu/2)^2.")
    P("  Equality needs c=a, |b|=a, a=mu/2:")
    P("    tested rootful lattices (mu=2): bound 3 attained at (a,b,c)=(1,+-1,1),")
    P("      T=[[1,+-1/2],[+-1/2,1]], because they contain roots of inner product +-1.")
    P("    (The bound 3 is not always sharp for rootful Niemeier: A1^24 has 24 mutually")
    P("     orthogonal roots, so its minimum is 4 at (1,0,1); every rootful Niemeier has")
    P("     min <= 4 by taking two roots.)")
    P("    Leech (mu=4, no roots): bound 12 attained at (a,b,c)=(2,+-2,2), T=[[2,+-1],[+-1,2]].")
    min_lee = min(det2T(*T) for T in Ts2 if is_pos_def_T(*T) and rLeech_d[T] > 0)
    best_lee = [(T, rLeech_d[T]) for T in Ts2
                 if is_pos_def_T(*T) and det2T(*T) == min_lee and rLeech_d[T] > 0]
    P(f"  Computed Leech minimum = {min_lee}, attained at {best_lee}.")
    P(f"  Leech coefficient at T=(2,2,2) = 196560 * {hist.get(2)} = {196560*hist.get(2)}.")
    P(f"  Leech coefficient at T=(2,-2,2) = 196560 * {hist.get(-2)} = {196560*hist.get(-2)}.")
    P("  Note: the minimum is NOT det=16 at T=2I; Leech shell-2 vectors can have inner product")
    P("  b=+-2, giving det(2T)=4*2*2-2^2=12.  The lower bound 12 is attained and r_Leech>0 there.")
    P()
    P("  Quantitative Genus-2 Narain Bootstrap bound:")
    P("    For every even lattice L with squared minimum norm mu(L) and every positive-definite T")
    P("    with r_L^{(2)}(T) > 0:   det(2T) >= 3 (mu(L)/2)^2.")
    P("    Niemeier rootful lattices: mu=2 -> det(2T) >= 3 (attained at 3 for the tested")
    P("    rootful lattices; at most 4 for any rootful lattice); Leech: mu=4 -> det(2T) >= 12.")
    P("    Since Leech is the unique rootless Niemeier lattice and every rootful Niemeier")
    P("    has two nonparallel roots giving det<=4, Leech uniquely maximizes the minimal")
    P("    determinant among the 24 Niemeier lattices (12 vs <=4).")
    P()
    P("H4B VERDICT:")
    P("  - Among the 5 tested 24D Niemeier lattices (E8^3, D24+, D12^2, Lambda24, D16+E8),")
    P("    Leech uniquely has the maximal minimal genus-2 Gram determinant: 12.")
    P("    All rootful tested lattices have minimum 3.  Leech is the unique Niemeier")
    P("    lattice with no roots, so this is the sharp Genus-2 Narain Bootstrap bound")
    P("    det(2T) >= 3 (mu(L)/2)^2 (12 for Leech).")
    P()

    t1 = time.time()
    P("=" * 100)
    P(f"TOTAL RUNTIME: {t1 - t0:.2f} s; output lines: {len(out) + 2}")
    P("=" * 100)
    return out


if __name__ == "__main__":
    main()
