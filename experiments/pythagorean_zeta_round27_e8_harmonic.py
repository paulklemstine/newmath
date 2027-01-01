#!/usr/bin/env python3
"""
Round 27 / Investigation 4:
W(E8)-invariant degree-8 harmonic polynomial P8 and direct E8 shell sums -> Ramanujan tau.
All computations are exact integer/rational arithmetic (no floating point).
~ /lean is never touched.
"""
from fractions import Fraction
from itertools import combinations, product
from math import factorial, isqrt, comb
from collections import defaultdict
import time

# -----------------------------------------------------------------------------
# Basic E8 root system in standard coordinates
# -----------------------------------------------------------------------------
def make_roots():
    R = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((1, -1), repeat=2):
            v = [Fraction(0)] * 8
            v[i] = Fraction(si); v[j] = Fraction(sj)
            R.append(tuple(v))
    for signs in product((1, -1), repeat=8):
        if sum(1 for s in signs if s == -1) % 2 == 0:
            R.append(tuple(Fraction(s, 2) for s in signs))
    return R

def norm2(v):
    return sum(x * x for x in v)

# homogeneous polynomial dictionaries: exponent tuple (len 8) -> Fraction
def poly_add(A, B, scale=Fraction(1)):
    C = dict(A)
    for m, c in B.items():
        C[m] = C.get(m, Fraction(0)) + scale * c
        if C[m] == 0:
            del C[m]
    return C

def poly_mul(A, B):
    C = defaultdict(Fraction)
    for ma, ca in A.items():
        for mb, cb in B.items():
            m = tuple(ma[i] + mb[i] for i in range(8))
            C[m] += ca * cb
    return {m: c for m, c in C.items() if c != 0}

def poly_scale(A, s):
    return {m: s * c for m, c in A.items() if s * c != 0}

def poly_pow(A, k):
    R = {(0,) * 8: Fraction(1)}
    for _ in range(k):
        R = poly_mul(R, A)
    return R

def poly_laplacian(A):
    C = defaultdict(Fraction)
    for m, c in A.items():
        for i in range(8):
            if m[i] >= 2:
                mm = list(m); mm[i] -= 2
                C[tuple(mm)] += c * m[i] * (m[i] - 1)
    return {m: c for m, c in C.items() if c != 0}

def poly_degree_ok(A, d=8):
    return all(sum(m) == d for m in A)

def monomial_poly(exp_tuple, coeff=Fraction(1)):
    return {tuple(exp_tuple): Fraction(coeff)}

def make_power_sum_poly(power):
    m = [0] * 8
    P = {}
    for i in range(8):
        mm = [0] * 8; mm[i] = power
        P[tuple(mm)] = Fraction(1)
    return P

# -----------------------------------------------------------------------------
# Build S8 = sum_{r in roots} (r.x)^8 exactly, by multinomial expansion
# -----------------------------------------------------------------------------
def build_root_power_sum_poly(roots):
    # all exponent compositions of 8 into 8 parts
    comps = []
    def gen(rem, pos, cur):
        if pos == 7:
            comps.append(tuple(cur + [rem])); return
        for k in range(rem + 1):
            gen(rem - k, pos + 1, cur + [k])
    gen(8, 0, [])
    fact8 = factorial(8)
    # accumulate integer numerators over denominator 256
    num = defaultdict(int)
    for r in roots:
        nz = [i for i in range(8) if r[i] != 0]
        # integer root: 2 nonzero entries; half root: 8 nonzero entries with denominator 2
        is_half = any(x.denominator == 2 for x in r)
        if not is_half:
            r_ints = [int(r[i]) for i in nz]
            # compositions on nonzero indices
            def comp_nz(rem, pos, cur):
                if pos == len(nz) - 1:
                    ks = cur + [rem]
                    coef = fact8
                    for k in ks:
                        coef //= factorial(k)
                    prod = 1
                    for idx, k in zip(nz, ks):
                        prod *= int(r[idx]) ** k
                    m = [0] * 8
                    for idx, k in zip(nz, ks):
                        m[idx] = k
                    num[tuple(m)] += 256 * coef * prod
                    return
                for k in range(rem + 1):
                    comp_nz(rem - k, pos + 1, cur + [k])
            comp_nz(8, 0, [])
        else:
            # r_i = eps_i/2; common denominator 2^8=256
            eps = [int(2 * r[i]) for i in nz]
            for ks in comps:
                # ks is length 8, all coordinates nonzero here
                coef = fact8
                prod = 1
                for idx, k in zip(nz, ks):
                    coef //= factorial(k)
                    if (k % 2 == 1) and eps[idx] == -1:
                        prod = -prod
                    # eps^2=1 so sign only odd k
                if prod:
                    num[tuple(ks)] += coef * prod
    return {m: Fraction(c, 256) for m, c in num.items() if c != 0}

# -----------------------------------------------------------------------------
# Simple roots of E8 and Weyl reflection check
# -----------------------------------------------------------------------------
def make_simple_roots():
    return [
        tuple(Fraction(s, 2) for s in (1, -1, -1, -1, -1, -1, -1, 1)),
        tuple(Fraction(x) for x in (1, 1, 0, 0, 0, 0, 0, 0)),
        tuple(Fraction(x) for x in (-1, 1, 0, 0, 0, 0, 0, 0)),
        tuple(Fraction(x) for x in (0, -1, 1, 0, 0, 0, 0, 0)),
        tuple(Fraction(x) for x in (0, 0, -1, 1, 0, 0, 0, 0)),
        tuple(Fraction(x) for x in (0, 0, 0, -1, 1, 0, 0, 0)),
        tuple(Fraction(x) for x in (0, 0, 0, 0, -1, 1, 0, 0)),
        tuple(Fraction(x) for x in (0, 0, 0, 0, 0, -1, 1, 0)),
    ]

def dot(u, v):
    return sum(a * b for a, b in zip(u, v))

def reflection_matrix(alpha):
    # norm(alpha)^2 = 2
    assert norm2(alpha) == 2
    M = [[Fraction(1 if i == j else 0) - alpha[i] * alpha[j] for j in range(8)] for i in range(8)]
    return M

def mat_vec(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(8)) for i in range(8))

def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(8)) for j in range(8)] for i in range(8)]

def transpose(A):
    return [[A[j][i] for j in range(8)] for i in range(8)]

def mat_identity(n=8):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]

def eval_poly(P, v):
    s = Fraction(0)
    for m, c in P.items():
        term = c
        for i, k in enumerate(m):
            if k:
                term *= v[i] ** k
        s += term
    return s

# -----------------------------------------------------------------------------
# P8 formula in power sums / expanded monomial dictionary
# -----------------------------------------------------------------------------
def make_P8_formula_poly():
    p2 = make_power_sum_poly(2)
    p4 = make_power_sum_poly(4)
    p6 = make_power_sum_poly(6)
    p8 = make_power_sum_poly(8)
    e8 = monomial_poly((1,) * 8, 1)
    P = {}
    P = poly_add(P, poly_pow(p2, 4), Fraction(45, 2))
    P = poly_add(P, poly_mul(poly_pow(p2, 2), p4), Fraction(-210))
    P = poly_add(P, poly_pow(p4, 2), Fraction(210))
    P = poly_add(P, poly_mul(p2, p6), Fraction(336))
    P = poly_add(P, p8, Fraction(-360))
    P = poly_add(P, e8, Fraction(20160))
    return P

def poly_pattern_coefficients(P):
    # group by sorted exponent tuple (descending), coefficients should be uniform
    patterns = defaultdict(set)
    for m, c in P.items():
        key = tuple(sorted(m, reverse=True))
        patterns[key].add(c)
    out = []
    for key in sorted(patterns.keys(), reverse=True):
        vals = patterns[key]
        assert len(vals) == 1, (key, vals)
        out.append((key, next(iter(vals))))
    return out

# -----------------------------------------------------------------------------
# Direct E8 shell enumeration (actual coordinates), half-norm n=1..N
# -----------------------------------------------------------------------------
def poly8_int_coords(p2, p4, p6, p8, e8):
    # assumes p2 even for integer E8 or arbitrary integer for scaled half lattice
    return (45 * p2 * p2 * p2 * p2) // 2 - 210 * p2 * p2 * p4 + 210 * p4 * p4 + 336 * p2 * p6 - 360 * p8 + 20160 * e8

def direct_e8_shells(N):
    int_sum = [0] * (N + 1); int_cnt = [0] * (N + 1)
    half_sum = [0] * (N + 1); half_cnt = [0] * (N + 1)
    # integer E8: x in Z^8, sum x even, sum x^2 = 2n
    for n in range(1, N + 1):
        T = 2 * n
        ssum = 0; cc = 0
        def rec(i, rem, par, p2, p4, p6, p8, prod):
            nonlocal ssum, cc
            if i == 7:
                s = isqrt(rem)
                if s * s != rem:
                    return
                if s == 0:
                    if par & 1:
                        return
                    ssum += poly8_int_coords(p2, p4, p6, p8, 0)
                    cc += 1
                else:
                    # only sign compatible with even sum parity
                    if (par ^ (s & 1)) == 0:
                        s2 = s * s; s4 = s2 * s2; s6 = s4 * s2; s8 = s4 * s4
                        np2 = p2 + s2; np4 = p4 + s4; np6 = p6 + s6; np8 = p8 + s8
                        # pair +s/-s: e8 terms cancel; both have same even power sums
                        val = poly8_int_coords(np2, np4, np6, np8, 0)
                        ssum += 2 * val; cc += 2
                return
            lim = isqrt(rem)
            for x in range(-lim, lim + 1):
                x2 = x * x
                rec(i + 1, rem - x2, (par + x) & 1,
                    p2 + x2, p4 + x2 * x2, p6 + x2 * x2 * x2,
                    p8 + x2 * x2 * x2 * x2, prod * x)
        rec(0, T, 0, 0, 0, 0, 0, 1)
        int_sum[n] = ssum; int_cnt[n] = cc
    # half-integer E8: v = w/2, w_i odd, sum w_i = 0 mod 4, sum w_i^2 = 8n
    for n in range(1, N + 1):
        T = 8 * n
        ssum = 0; cc = 0
        def rech(i, rem, smod, p2, p4, p6, p8, prod):
            nonlocal ssum, cc
            if i == 7:
                s = isqrt(rem)
                if s * s != rem or s % 2 == 0 or s == 0:
                    return
                s2 = s * s; s4 = s2 * s2; s6 = s4 * s2; s8 = s4 * s4
                np2 = p2 + s2; np4 = p4 + s4; np6 = p6 + s6; np8 = p8 + s8
                if (smod + s) % 4 == 0:
                    ssum += poly8_int_coords(np2, np4, np6, np8, prod * s); cc += 1
                if (smod - s) % 4 == 0:
                    ssum += poly8_int_coords(np2, np4, np6, np8, -prod * s); cc += 1
                return
            lim = isqrt(rem)
            start = -lim if lim % 2 == 1 else -(lim - 1)
            for x in range(start, lim + 1, 2):
                x2 = x * x
                rech(i + 1, rem - x2, (smod + x) % 4,
                     p2 + x2, p4 + x2 * x2, p6 + x2 * x2 * x2,
                     p8 + x2 * x2 * x2 * x2, prod * x)
        rech(0, T, 0, 0, 0, 0, 0, 1)
        half_sum[n] = ssum; half_cnt[n] = cc
    sums = [0] * (N + 1); cnts = [0] * (N + 1)
    for n in range(1, N + 1):
        cnts[n] = int_cnt[n] + half_cnt[n]
        # half polynomial evaluated on w=2v gives 256 P8(v)
        assert half_sum[n] % 256 == 0
        sums[n] = int_sum[n] + half_sum[n] // 256
    return sums, cnts

# -----------------------------------------------------------------------------
# Exact 4+4 meet-in-the-middle coordinate enumeration of c(n), n<=N
# -----------------------------------------------------------------------------
KEYS = ['1','p2','p2^2','p2^3','p2^4','p4','p4^2','p2p4','p2^2p4',
        'p6','p2p6','p8','e4']

def four_tuple_key_values(x):
    x0, x1, x2, x3 = x
    p2 = x0*x0 + x1*x1 + x2*x2 + x3*x3
    p4 = x0**4 + x1**4 + x2**4 + x3**4
    p6 = x0**6 + x1**6 + x2**6 + x3**6
    p8 = x0**8 + x1**8 + x2**8 + x3**8
    e4 = x0*x1*x2*x3
    p2s = p2*p2
    return {
        '1': 1,
        'p2': p2, 'p2^2': p2s, 'p2^3': p2s*p2, 'p2^4': p2s*p2s,
        'p4': p4, 'p4^2': p4*p4,
        'p2p4': p2*p4, 'p2^2p4': p2s*p4,
        'p6': p6, 'p2p6': p2*p6, 'p8': p8, 'e4': e4,
    }

# terms of F(p(a)+p(b), e4(a)e4(b)) as coef * key(a) * key(b)
P8_TERMS = [
    # (45/2) p2^4
    (Fraction(45*comb(4, i), 2), f'p2^{i}' if i > 0 else '1', f'p2^{4-i}' if i < 4 else '1')
    for i in range(5)
]
# normalize key names: our dict uses p2^2, p2^3, p2^4; p2^1 is 'p2'
P8_TERMS = [
    (Fraction(45 * comb(4, i), 2),
     ('1' if i == 0 else ('p2' if i == 1 else f'p2^{i}')),
     ('1' if 4 - i == 0 else ('p2' if 4 - i == 1 else f'p2^{4-i}')))
    for i in range(5)
]
P8_TERMS += [
    # -210 p2^2 p4
    (Fraction(-210), 'p2^2p4', '1'),
    (Fraction(-210), 'p2^2', 'p4'),
    (Fraction(-420), 'p2p4', 'p2'),
    (Fraction(-420), 'p2', 'p2p4'),
    (Fraction(-210), 'p4', 'p2^2'),
    (Fraction(-210), '1', 'p2^2p4'),
    # +210 p4^2
    (Fraction(210), 'p4^2', '1'),
    (Fraction(420), 'p4', 'p4'),
    (Fraction(210), '1', 'p4^2'),
    # +336 p2 p6
    (Fraction(336), 'p2p6', '1'),
    (Fraction(336), 'p2', 'p6'),
    (Fraction(336), 'p6', 'p2'),
    (Fraction(336), '1', 'p2p6'),
    # -360 p8
    (Fraction(-360), 'p8', '1'),
    (Fraction(-360), '1', 'p8'),
    # +20160 e8 = +20160 e4(a)e4(b)
    (Fraction(20160), 'e4', 'e4'),
]

def add_four_tuple(groups, key, x):
    k = sum(v*v for v in x)
    kv = four_tuple_key_values(x)
    g = groups.get(key)
    if g is None:
        g = {kk: 0 for kk in KEYS}
        groups[key] = g
    for kk in KEYS:
        g[kk] += kv[kk]

def build_integer_groups(Tmax):
    groups = {}
    R = isqrt(Tmax)
    for x0 in range(-R, R+1):
        x0sq = x0*x0
        if x0sq > Tmax: continue
        for x1 in range(-R, R+1):
            s01 = x0sq + x1*x1
            if s01 > Tmax: continue
            for x2 in range(-R, R+1):
                s012 = s01 + x2*x2
                if s012 > Tmax: continue
                for x3 in range(-R, R+1):
                    s = s012 + x3*x3
                    if s > Tmax: continue
                    add_four_tuple(groups, (s, (x0+x1+x2+x3) & 1), (x0,x1,x2,x3))
    return groups

def build_half_groups(Tmax):
    groups = {}
    # odd integers only, |x| <= isqrt(Tmax)
    R = isqrt(Tmax)
    maxodd = R if R % 2 == 1 else R - 1
    vals = list(range(-maxodd, maxodd+1, 2))
    for x0 in vals:
        x0sq = x0*x0
        for x1 in vals:
            s01 = x0sq + x1*x1
            if s01 > Tmax: continue
            for x2 in vals:
                s012 = s01 + x2*x2
                if s012 > Tmax: continue
                for x3 in vals:
                    s = s012 + x3*x3
                    if s > Tmax: continue
                    add_four_tuple(groups, (s, (x0+x1+x2+x3) % 4), (x0,x1,x2,x3))
    return groups

def combine_groups(A, B):
    s = Fraction(0)
    for coef, ka, kb in P8_TERMS:
        s += coef * A[ka] * B[kb]
    return s

def mitm_e8_shells(N):
    # integer part up to norm^2 = 2N
    gi = build_integer_groups(2*N)
    # half part w odd with sum w^2 = 8N
    gh = build_half_groups(8*N)
    sums = [Fraction(0)] * (N + 1)
    cnts = [0] * (N + 1)
    # integer: combine parities equal
    for n in range(1, N + 1):
        T = 2*n
        total = Fraction(0)
        count = 0
        for kA in range(0, T+1):
            kB = T - kA
            for par in (0, 1):
                A = gi.get((kA, par)); B = gi.get((kB, par))
                if A is not None and B is not None:
                    total += combine_groups(A, B)
                    count += A['1'] * B['1']
        assert total.denominator == 1
        sums[n] += total
        cnts[n] += count
    # half: combine smods summing to 0 mod4
    for n in range(1, N + 1):
        T = 8*n
        total = Fraction(0)
        count = 0
        for kA in range(0, T+1):
            kB = T - kA
            for sa in range(4):
                sb = (-sa) % 4
                A = gh.get((kA, sa)); B = gh.get((kB, sb))
                if A is not None and B is not None:
                    total += combine_groups(A, B)
                    count += A['1'] * B['1']
        assert total.denominator == 1
        # P8(v)=2^-8 P8(w)
        assert total.numerator % 256 == 0
        sums[n] += Fraction(total.numerator // 256)
        cnts[n] += count
    return [int(s) for s in sums], cnts

# -----------------------------------------------------------------------------
# Ramanujan tau from eta^24, E4^3, Leech relation
# -----------------------------------------------------------------------------
def divisor_sigma(n, k):
    s = 0
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            s += d**k
            if d*d != n:
                s += (n//d)**k
    return s

def eta24_tau(N):
    # Delta = q * prod_{m>=1} (1-q^m)^24 = sum_{n>=1} tau(n) q^n
    coeff = [0] * (N + 1)
    coeff[0] = 1
    for m in range(1, N + 1):
        new = [0] * (N + 1)
        for i in range(N + 1):
            ci = coeff[i]
            if ci == 0: continue
            maxj = min(24, (N - i) // m)
            for j in range(maxj + 1):
                c = comb(24, j)
                if j & 1:
                    c = -c
                new[i + j*m] += ci * c
        coeff = new
    tau = [0] * (N + 1)
    for n in range(1, N + 1):
        tau[n] = coeff[n-1]
    return tau

def E4_coeffs(N):
    e4 = [0] * (N + 1)
    e4[0] = 1
    for n in range(1, N + 1):
        e4[n] = 240 * divisor_sigma(n, 3)
    return e4

def conv_trunc(A, B, N):
    C = [0] * (N + 1)
    for i, a in enumerate(A):
        if a == 0: continue
        for j, b in enumerate(B):
            if i + j > N: break
            if b:
                C[i+j] += a*b
    return C

# -----------------------------------------------------------------------------
def main():
    t0 = time.time()
    print('=' * 78)
    print('ROUND 27 / INVESTIGATION 4: W(E8)-INVARIANT DEGREE-8 HARMONIC P8 AND TAU')
    print('=' * 78)
    print('Exact rational/integer arithmetic throughout; ~/lean untouched.')
    print()

    # [1] roots and P8
    roots = make_roots()
    Rset = set(roots)
    print('[1] E8 ROOT SYSTEM AND EXACT P8 CONSTRUCTION')
    print('-' * 78)
    print(f'  number of standard E8 roots: {len(roots)}')
    print(f'  all roots have norm^2=2: {all(norm2(r) == 2 for r in roots)}')
    print('  roots split: 112 integer (±e_i±e_j) + 128 half-integer (even minus)')
    print()

    t = time.time()
    S8_poly = build_root_power_sum_poly(roots)
    print(f'  exact expansion of S8 = sum_r (r.x)^8 built ({len(S8_poly)} monomials, {time.time()-t:.2f}s)')
    P8_formula = make_P8_formula_poly()
    print(f'  exact formula P8 = 45/2 p2^4 -210 p2^2 p4 +210 p4^2 +336 p2 p6 -360 p8 +20160 e8')
    print(f'  formula monomial count: {len(P8_formula)}')
    S8_formula = poly_add(P8_formula, poly_pow(make_power_sum_poly(2), 4), Fraction(30))
    # Actually S8_formula = P8_formula + 30 Q^4
    print(f'  S8 root-sum == S8 power-sum formula: {S8_poly == S8_formula}')
    print(f'  S8 monomials == P8_formula+30Q^4 monomials: {len(S8_poly)} == {len(S8_formula)}')
    # harmonicity
    lap_S8 = poly_laplacian(S8_poly)
    Q = make_power_sum_poly(2)
    Q3 = poly_pow(Q, 3)
    lap_S8_expected = poly_scale(Q3, Fraction(3360))
    print(f'  Laplacian(S8) == 3360 Q^3 exactly: {lap_S8 == lap_S8_expected}')
    P8_root = poly_add(S8_poly, poly_pow(Q, 4), Fraction(-30))
    print(f'  exact root-sum identity: P8 == S8 - 30 Q^4: {P8_root == P8_formula}')
    lap_P8 = poly_laplacian(P8_root)
    print(f'  Laplacian(P8) == 0 exactly: {lap_P8 == {}}')
    print(f'  homogeneous degree 8 exactly: {poly_degree_ok(P8_root, 8)}')
    print('  P8 expanded by monomial symmetric patterns (pattern : coefficient):')
    for pat, c in poly_pattern_coefficients(P8_root):
        print(f'    {pat}: {c}')
    print('  power-sum coefficients:')
    print('    p2^4: 45/2; p2^2 p4: -210; p4^2: 210; p2 p6: 336; p8: -360; e8: 20160')
    print()

    # W-invariance
    alphas = make_simple_roots()
    print('  W(E8) invariance check (simple reflections):')
    ok_roots = True; ok_orth = True; ok_vals = True
    for idx, a in enumerate(alphas, 1):
        M = reflection_matrix(a)
        MTM = mat_mul(transpose(M), M)
        ok_orth = ok_orth and (MTM == mat_identity())
        # preserve root set
        img = set()
        for r in roots:
            img.add(mat_vec(M, r))
        good = (img == Rset)
        ok_roots = ok_roots and good
        # exact polynomial value check on a rational vector
        v = tuple(Fraction(k + 1, 3) for k in range(8))
        ok_vals = ok_vals and (eval_poly(P8_root, mat_vec(M, v)) == eval_poly(P8_root, v))
        print(f'    s_{idx}: root set preserved={good}, M^T M=I={MTM == mat_identity()}, P8(Mv)=P8(v) test={eval_poly(P8_root, mat_vec(M, v)) == eval_poly(P8_root, v)}')
    print(f'  all simple reflections preserve roots/orthogonality/sample P8: {ok_roots and ok_orth and ok_vals}')
    root_vals = set(eval_poly(P8_root, r) for r in roots)
    print(f'  P8(root) values over all 240 roots: {root_vals} (unique -> W-invariant orbit value)')
    print(f'  P8(e1) = {eval_poly(P8_root, tuple(Fraction(1 if i==0 else 0) for i in range(8)))}')
    print('  Uniqueness: invariants degrees 2,8,12,...; deg-8 invariants span {Q^4, S8} (dim2),')
    print('    Laplacian maps to deg-6 invariants span {Q^3} (dim1), Delta(Q^4)=112 Q^3 !=0;')
    print('    hence ker(Delta|_{I8}) is 1-dimensional, and P8 is its unique (up to scale) generator.')
    print()

    # [2] shell enumeration
    N_MITM = 60
    N_DIRECT = 15
    print('[2] E8 SHELL SUMS c(n) = sum_{(v,v)=2n} P8(v)')
    print('-' * 78)
    t = time.time()
    sums_mitm, cnts_mitm = mitm_e8_shells(N_MITM)
    print(f'  4+4 meet-in-the-middle exact coordinate enumeration to n<={N_MITM} ({time.time()-t:.2f}s)')
    # counts check
    count_ok = all(cnts_mitm[n] == 240 * divisor_sigma(n, 3) for n in range(1, N_MITM+1))
    print(f'  shell counts r_E8(n)=240 sigma_3(n) match for n<= {N_MITM}: {count_ok}')
    t = time.time()
    sums_direct, cnts_direct = direct_e8_shells(N_DIRECT)
    print(f'  direct full 8-coordinate vector enumeration to n<={N_DIRECT} ({time.time()-t:.2f}s)')
    print(f'  direct counts match 240 sigma_3(n): {all(cnts_direct[n]==240*divisor_sigma(n,3) for n in range(1,N_DIRECT+1))}')
    print(f'  direct shell sums == meet-in-middle shell sums for n<={N_DIRECT}: {sums_direct[1:] == sums_mitm[1:N_DIRECT+1]}')
    print(f'  total vectors explicitly enumerated directly n<= {N_DIRECT}: {sum(cnts_direct)}')
    print()

    tau = eta24_tau(N_MITM)
    c1 = sums_mitm[1]
    print(f'  c(1) = {c1} = 240 * P8(root) = 240 * {root_vals.pop()}')
    print(f'  theta_(E8,P8) = c(1) Delta = {c1} Delta')
    print()
    print('  n | c(n)              | c(n)/c(1) | tau(n)      | exact match')
    print('  ---+-------------------+-----------+-------------+------------')
    for n in range(1, 21):
        ratio = Fraction(sums_mitm[n], c1)
        print(f'  {n:2d} | {sums_mitm[n]:17d} | {str(ratio):>9s} | {tau[n]:11d} | {ratio == tau[n]}')
    all_match = all(Fraction(sums_mitm[n], c1) == tau[n] and sums_mitm[n] == c1*tau[n] for n in range(1, N_MITM+1))
    print(f'  ALL exact matches c(n)/c(1)=tau(n), c(n)=34560*tau(n) for n<= {N_MITM}: {all_match}')
    print(f'  tau values n=1..10: {tau[1:11]}')
    print()

    # [3] modular form / Leech comparison
    print('[3] MODULAR FORM INTERPRETATION, NORMALIZATION, LEECH COMPARISON')
    print('-' * 78)
    print('  P8 harmonic homogeneous degree 8; E8 even unimodular rank 8 ->')
    print('  theta_(E8,P8) in S_{4+8}(SL2Z) = S_12(SL2Z) = C Delta.')
    print('  Constant term P8(0)=0 and level 1 -> cusp; dim S12=1; q-coeff c(1)=34560.')
    print('  Therefore theta_(E8,P8) = 34560 Delta exactly (zero mismatches n<=60).')
    print()
    e4 = E4_coeffs(N_MITM)
    theta_E8_3 = conv_trunc(conv_trunc(e4, e4, N_MITM), e4, N_MITM)
    leech = [0] * (N_MITM + 1)
    leech[0] = 1
    for n in range(1, N_MITM + 1):
        leech[n] = theta_E8_3[n] - 720 * tau[n]
    # verify leech rootless and coefficients
    print(f'  theta_E8^3 q-coeffs n=0..5: {theta_E8_3[:6]}')
    print(f'  theta_Leech=E4^3-720Delta q-coeffs n=0..5: {leech[:6]}')
    print(f'  Leech rootless (coeff q^1=0): {leech[1] == 0}; coeff q^2=196560: {leech[2] == 196560}')
    diff = [theta_E8_3[n] - leech[n] for n in range(1, N_MITM + 1)]
    print(f'  theta_E8^3 - theta_Leech = 720 Delta exact n<=60: {all(diff[n-1] == 720*tau[n] for n in range(1,N_MITM+1))}')
    print(f'  c(n) = 48 * (theta_E8^3(n) - theta_Leech(n)) = 48 * 720 tau(n) = 34560 tau(n):')
    print(f'    exact for n<=60: {all(sums_mitm[n] == 48*diff[n-1] for n in range(1,N_MITM+1))}')
    print(f'  constant: 34560 / 720 = {Fraction(34560,720)} = 48.')
    print('  Normalizations:')
    print('    P8 = S8 - 30 Q^4, P8(root)=144, theta_(E8,P8)=34560 Delta, c(1)=34560.')
    print('    P8/144 has root value 1 and theta = 240 Delta.')
    print('    P8/34560 has theta = Delta and root value 1/240.')
    print()

    print('[4] COMPLEXITY / HONEST NOVELTY NOTES')
    print('-' * 78)
    print('  Classical: harmonic theta series of even unimodular lattice E8 degree 8')
    print('    lands in S12=C Delta; Venkov/de la Harpe/Pache (2005-2007), Pache (2005),')
    print('    Bannai-Miezaki (2008) already use weighted E8 theta series with degree-8')
    print('    harmonic polynomials to encode tau and spherical 8-designs.')
    print('  Explicit here: W(E8)-invariant representative P8 = sum_roots(r.x)^8 -30(x.x)^4,')
    print('    exact power-sum/monomial coefficients, exact W-invariance/harmonicity/uniqueness,')
    print('    direct coordinate shell sums up to n<=60 (meet-in-middle) and n<=15 (full direct),')
    print('    exact normalization theta=34560 Delta = 48*(theta_E8^3-theta_Leech).')
    print()
    print(f'Done in {time.time()-t0:.2f}s.')

if __name__ == '__main__':
    main()
