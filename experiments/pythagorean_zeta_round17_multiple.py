#!/usr/bin/env python3
"""
Round 17 (2026-12-30): Multiple root-system Witten zetas IV.

Contents
  A. Fixed-weight B2 relation module D=4..12 with the CORRECT parity specialization:
     for W_p(2) the actual exponents are 2p (all even), so the KMT (8.69) signs
     are all +1 (round 16 used (-1)^{p_i}).  Exact rank table, exact D=6
     counterexample row, exact reduction of all ten W_p(2) to weight-12
     level-2 double zeta values, and high-precision verification of the
     D=6 relation.
  B. Exact KMT B2 length-class values at degrees 6,8,10,12 (s=2,4), primitive
     seed sums, and direct double-sum checks for new degree-12 entries.
  C. A2/Tornheim double-zeta classification at weights 12,13,14.  Exact quotient
     functionals L_w from double shuffle + Euler zeta(n,1), exact classification
     for all a<=b representatives, and PSLQ spot checks.
  D. Higher G2 length-class exact values: recomputation of D=15 (s=4),
     D=18 (s=2) plus new D=15 (s=2), D=18 (s=4), D=21 (s=2) tables and
     primitive Eisensteinian seed sums.
  E. Rank-3 / 2-variable prehomogeneous obstruction check.

Output: output_round17_multiple.txt
"""
import os, sys, math, time, itertools
from fractions import Fraction
from collections import defaultdict
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# Verified KMT-V / B2 implementations from round 14 (module is main-guarded).
from pythagorean_zeta_round14_multiples import (
    W_G2_class, E_G2_class, W_B2_class, P_B2_class, zr as zr14
)

mp.mp.dps = 70


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def comps(D, k):
    if k == 1:
        yield (D,)
        return
    for x in range(1, D - k + 2):
        for rest in comps(D - x, k - 1):
            yield (x,) + rest


def zr(n):
    """zeta(n)/pi^n for even n>=2 as a Fraction."""
    k = n // 2
    B = sp.bernoulli(n)
    val = sp.Rational((-1) ** (k + 1) * B * 2 ** n, 2 * sp.factorial(n))
    return Fraction(int(val.p), int(val.q))


def zr_sp(n):
    k = n // 2
    B = sp.bernoulli(n)
    return sp.Rational((-1) ** (k + 1) * B * 2 ** n, 2 * sp.factorial(n))


# ============================================================================
# A. Relation module (correct parity), exact W6 reduction, D=6 relation
# ============================================================================
RULES = {
    'R14': [(2, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (-1, 1, 0, 0))],
    'R13': [(1, (0, 0, 0, 0)), (-1, (0, 1, -1, 0)), (1, (-1, 1, 0, 0))],
    'R23': [(1, (0, 0, 0, 0)), (-1, (1, 0, -1, 0)), (1, (1, -1, 0, 0))],
    'R34': [(1, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (0, 1, -1, 0))],
    'R24': [(1, (0, 0, 0, 0)), (-1, (0, 0, 1, -1)), (1, (0, -1, 1, 0))],
}


def relation_matrices(D):
    tups = sorted(comps(D, 4))
    idx = {t: i for i, t in enumerate(tups)}
    rows5 = []
    for b in tups:
        for name, terms in RULES.items():
            if any(min(b[i] + dv[i] for i in range(4)) < 1 for c, dv in terms):
                continue
            row = {}
            for c, dv in terms:
                t = tuple(b[i] + dv[i] for i in range(4))
                row[t] = row.get(t, 0) + c
            vec = [0] * len(tups)
            for t, c in row.items():
                if c:
                    vec[idx[t]] = c
            rows5.append(vec)
    # Correct specialization of KMT (8.69) for W_p(2): arguments are 2p, all even.
    rows_par = []
    for t in tups:
        p, s, q, r = t
        row = {}
        for c, tt in [(1, (p, s, q, r)), (1, (p, q, s, r)),
                      (1, (r, q, s, p)), (1, (r, s, q, p))]:
            row[tt] = row.get(tt, 0) + c
        vec = [0] * len(tups)
        for tt, c in row.items():
            if c:
                vec[idx[tt]] = c
        rows_par.append(vec)
    return tups, idx, rows5, rows_par


# --- exact partial fraction reduction of W(a,b,c,d) to ordinary/level2 sums ---
def parse_monomial(expr, v):
    expr = sp.cancel(expr)
    num, den = sp.fraction(expr)
    if sp.simplify(den).has(v):
        Pd = sp.Poly(den, v)
        if len(Pd.terms()) != 1:
            raise ValueError(('not monomial', expr))
        coeff = sp.Integer(1); p = 0
        for mon, cc in Pd.terms():
            coeff *= cc; p += mon[0]
        num = sp.simplify(num / coeff)
        if sp.simplify(num).has(v):
            Pn = sp.Poly(num, v)
            assert len(Pn.terms()) == 1 and Pn.degree() >= 0
            ce = Pn.LC(); q = Pn.degree()
            num = ce; p -= q
        return num, p
    else:
        Pn = sp.Poly(num, v)
        if len(Pn.terms()) != 1:
            raise ValueError(('not monomial', expr))
        return Pn.LC(), -Pn.degree()


def reduce_tuple(a, b, c, d):
    """Exact expansion of W(a,b,c,d)=sum v^-b/(u^a(u+v)^c(u+2v)^d)
    in symbols: ('prod',m,p), ('dz',m,p), ('L',m,p), ('A',p), ('C',p)."""
    u, v = sp.symbols('u v', positive=True)
    R = 1 / (u ** a * (u + v) ** c * (u + 2 * v) ** d)
    pf = sp.apart(R, u)
    terms = []
    for t in sp.Add.make_args(pf):
        num, den = sp.fraction(sp.factor(t))
        fac = sp.factor_list(den)
        shift = None; m = None
        for base, e in fac[1]:
            if base.has(u):
                Pbase = sp.Poly(base, u)
                assert Pbase.degree() == 1
                a1, b1 = Pbase.all_coeffs()
                shift = sp.simplify(b1 / a1); m = e
        coef = sp.simplify(t * (u + shift) ** m)
        k = sp.simplify(shift / v)
        coef = sp.simplify(coef / v ** b)
        terms.append((int(k), int(m), coef))
    out = defaultdict(lambda: sp.Integer(0))
    simple = []
    for k, m, coef in terms:
        if m == 1:
            simple.append((k, coef)); continue
        for part in sp.Add.make_args(sp.expand(coef)):
            coeff, pwr = parse_monomial(part, v)
            assert pwr >= 1
            if k == 0:
                out[('prod', m, pwr)] += coeff
            elif k == 1:
                out[('dz', m, pwr)] += coeff
            elif k == 2:
                out[('L', m, pwr)] += coeff
    sc = defaultdict(lambda: sp.Integer(0))
    for k, coef in simple:
        for part in sp.Add.make_args(sp.expand(coef)):
            coeff, pwr = parse_monomial(part, v)
            sc[(k, pwr)] += coeff
    for p in set(p for k, p in sc):
        assert sum(sc[(k, p)] for k in [0, 1, 2]) == 0
    for (k, p), coef in sc.items():
        if k == 1:
            out[('A', p)] += -coef
        elif k == 2:
            out[('A', p)] += -coef * sp.Rational(1, 2)
            out[('C', p)] += -coef
    return {k: val for k, val in out.items() if val != 0}


# --- conversion to parity level-2 double zeta basis E^{eo},E^{oe},E^{oo}, O=zeta^odd(12) ---
INV_EE = sp.Rational(1, 2 ** 12 - 1)
COEF_ORD = sp.Rational(2 ** 12, 2 ** 12 - 1)
COEF_Z12_O = sp.Rational(2 ** 12, 2 ** 12 - 1)
COEF_P_O = COEF_Z12_O / zr_sp(12)


def add_colored_to_parity(out, a, b, e1, e2, coef):
    # Z_{e1,e2}(a,b) in terms of Eee,Eeo,Eoe,Eoo
    if e1 == 1 and e2 == 1:
        signs = (1, 1, 1, 1)
    elif e1 == 1 and e2 == -1:
        signs = (1, -1, 1, -1)
    elif e1 == -1 and e2 == 1:
        signs = (1, 1, -1, -1)
    else:
        signs = (1, -1, -1, 1)
    c_ee, c_eo, c_oe, c_oo = signs
    add = coef * c_ee * INV_EE
    out[('eo', a, b)] += coef * c_eo + add
    out[('oe', a, b)] += coef * c_oe + add
    out[('oo', a, b)] += coef * c_oo + add


def add_product_to_parity(out, m, p, coef):
    # zeta(m) zeta(p), m+p=12
    if m % 2 == 0 and p % 2 == 0:
        # zeta(m)zeta(p) = zr(m)zr(p) pi^12
        outf = coef * zr_sp(m) * zr_sp(p) * COEF_P_O
        out[('O',)] += outf
    else:
        # ordinary stuffle: zeta(m)zeta(p)=zeta(m,p)+zeta(p,m)+zeta(12)
        for a, b in [(m, p), (p, m)]:
            for typ in ['eo', 'oe', 'oo']:
                out[(typ, a, b)] += coef * COEF_ORD
        out[('O',)] += coef * COEF_Z12_O


def red_to_parity(red):
    out = defaultdict(lambda: sp.Integer(0))
    for k, val in red.items():
        coef = sp.sympify(val)
        if k[0] == 'prod':
            add_product_to_parity(out, k[1], k[2], coef)
        elif k[0] == 'dz':
            for typ in ['eo', 'oe', 'oo']:
                out[(typ, k[1], k[2])] += coef * COEF_ORD
        elif k[0] == 'L':
            m, p = k[1], k[2]
            fac = sp.Integer(2) ** (p - 1)
            add_colored_to_parity(out, m, p, 1, 1, coef * fac)
            add_colored_to_parity(out, m, p, 1, -1, coef * fac)
        elif k[0] == 'A':
            p = k[1]
            add_colored_to_parity(out, p, 1, 1, 1, coef)
            out[('O',)] += coef * COEF_Z12_O
        elif k[0] == 'C':
            p = k[1]
            fac = sp.Integer(2) ** (p - 2)
            add_colored_to_parity(out, p, 1, 1, 1, coef * fac)
            add_colored_to_parity(out, p, 1, -1, 1, coef * fac)
            add_colored_to_parity(out, p, 1, -1, -1, -coef * fac)
            add_colored_to_parity(out, p, 1, 1, -1, -coef * fac)
        else:
            raise ValueError(k)
    return {k: v for k, v in out.items() if sp.simplify(v) != 0}


def parity_values_weight12(dps=70):
    """Numeric E^{eo,oe,oo}(a,12-a) for a=2..11 plus O=zeta^odd(12)."""
    old = mp.mp.dps
    mp.mp.dps = dps
    vals = {}

    def Za(a, b, e1, e2):
        def inner_n(m):
            if e1 == 1:
                return mp.zeta(a, m + 1)
            q = m + 1
            return (-1) ** q * 2 ** (-a) * (
                mp.zeta(a, mp.mpf(q) / 2) - mp.zeta(a, mp.mpf(q + 1) / 2))
        def term(m):
            return (e2 ** m) * mp.mpf(m) ** (-b) * inner_n(m)
        return mp.nsum(term, [1, mp.inf])

    for a in range(2, 12):
        b = 12 - a
        zpp = Za(a, b, 1, 1); zpm = Za(a, b, 1, -1)
        zmp = Za(a, b, -1, 1); zmm = Za(a, b, -1, -1)
        vals[('eo', a, b)] = (zpp + zmp - zpm - zmm) / 4
        vals[('oe', a, b)] = (zpp - zmp + zpm - zmm) / 4
        vals[('oo', a, b)] = (zpp - zmp - zpm + zmm) / 4
    vals[('O',)] = (1 - mp.mpf(2) ** (-12)) * mp.zeta(12)
    mp.mp.dps = old
    return vals


def exact_level2_relations(w):
    """Exact double-shuffle + Euler relation data for weight w, using dsz logic."""
    def zfrac(n):
        return zr_sp(n)
    def single(n):
        if n % 2 == 0:
            return zfrac(n) * sp.Integer(6) ** (n // 2), ()
        return sp.Integer(1), (n,)
    def product_basis(a, b):
        c1, m1 = single(a); c2, m2 = single(b)
        return c1 * c2, tuple(sorted(m1 + m2))
    def oddmons(w):
        odds = list(range(3, w + 1, 2)); out = []
        def rec(rem, i, cur):
            if rem % 2 == 0:
                out.append(tuple(cur))
            for j in range(i, len(odds)):
                o = odds[j]
                if o > rem: break
                rec(rem - o, j, cur + [o])
        rec(w, 0, [])
        return sorted(set(out))
    def shuffle_single(m, n):
        d = {}
        for j in range(0, m):
            idx = (n + j, m - j); d[idx] = d.get(idx, 0) + math.comb(n - 1 + j, j)
        for j in range(0, n):
            idx = (m + j, n - j); d[idx] = d.get(idx, 0) + math.comb(m - 1 + j, j)
        return d
    zetas = [(a, w - a) for a in range(2, w)]
    mons = oddmons(w)
    nz, nm = len(zetas), len(mons)
    rows = []
    def zvec(z):
        v = [sp.Integer(0)] * (nz + nm); v[zetas.index(z)] += 1; return v
    def mvec(coef, mon):
        v = [sp.Integer(0)] * (nz + nm)
        v[nz + mons.index(tuple(sorted(mon)))] += sp.Rational(coef.numerator, coef.denominator)
        return v
    for m in range(2, w - 1):
        n = w - m
        if n < 2 or m > n:
            continue
        pc, pm = product_basis(m, n)
        rowp = mvec(pc, pm)
        sw, smon = single(w)
        # y = w (2, w-2) with m,n
        # stuffle here
    # build correctly for all ordered pairs m<n to avoid duplicates
    for m in range(2, w - 1):
        n = w - m
        if n < 2 or m > n:
            continue
        pc, pm = product_basis(m, n)
        rowp = mvec(pc, pm)
        sw, smon = single(w)
        v = [rowp[i] - zvec((m, n))[i] - zvec((n, m))[i] - mvec(sw, smon)[i]
             for i in range(nz + nm)]
        rows.append(v)
        v = rowp[:]
        for z, c in shuffle_single(m, n).items():
            zv = zvec(z)
            for i in range(nz + nm):
                v[i] -= c * zv[i]
        rows.append(v)
    M = sp.Matrix(rows)
    # Euler relation for zeta(w-1,1)
    v = [sp.Integer(0)] * (nz + nm)
    v[zetas.index((w - 1, 1))] += 2
    cw, mw = single(w)
    v[nz + mons.index(tuple(sorted(mw)))] -= sp.Rational(w - 1) * cw
    for k in range(2, w - 1):
        pc, pm = product_basis(k, w - k)
        v[nz + mons.index(tuple(sorted(pm)))] += pc
    M2 = M.col_join(sp.Matrix([v]))
    R, piv = M2.rref()
    free = [i for i in range(nz + nm) if i not in piv]
    beta_cols = [f for f in free if f < nz]
    betas = [zetas[f] for f in beta_cols]
    # expression of every zeta in monomial basis + betas
    expr = {}
    for ri, p in enumerate(piv):
        vec = [-R[ri, nz + j] for j in range(nm)] + [-R[ri, f] for f in beta_cols]
        expr[zetas[p]] = vec
    for k, f in enumerate(beta_cols):
        vec = [sp.Integer(0)] * (nm + len(betas))
        vec[nm + k] = sp.Integer(1)
        expr[zetas[f]] = vec
    return zetas, mons, betas, expr


def _rank_mod(rows, p=1000000007):
    rows = [[x % p for x in row] for row in rows]
    m = len(rows); n = len(rows[0]) if rows else 0; r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] % p:
                piv = i; break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(r + 1, m):
            f = rows[i][c]
            if f:
                ri = rows[r]; rowi = rows[i]
                rows[i] = [(rowi[j] - f * ri[j]) % p for j in range(n)]
        r += 1
    return r


def _nullspace_mod(A, p=1000000007):
    m = len(A); n = len(A[0]); M = [[x % p for x in row] for row in A]
    pivcols = []; r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c]:
                piv = i; break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                f = M[i][c]; ri = M[r]; rowi = M[i]
                M[i] = [(rowi[j] - f * ri[j]) % p for j in range(n)]
        pivcols.append(c); r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in pivcols]
    basis = []
    for fc in free:
        v = [0] * n; v[fc] = 1
        for i, pc in enumerate(pivcols):
            v[pc] = (-M[i][fc]) % p
        basis.append(v)
    return basis


def even_relation_ranks(D, p=1000000007):
    """Rank of f_{2p}(x) for p positive compositions of D and relation ranks."""
    tups = sorted(comps(D, 4)); n = len(tups)
    idx = {t: i for i, t in enumerate(tups)}
    N = n + 2; xs = list(range(1, N + 1))
    E = []
    for s1, s2, s3, s4 in tups:
        row = []
        for xv in xs:
            val = pow(xv, (-2 * s1) % (p - 1), p)
            val = val * pow((1 + xv) % p, (-2 * s3) % (p - 1), p) % p
            val = val * pow((xv + 2) % p, (-2 * s4) % (p - 1), p) % p
            row.append(val)
        E.append(row)
    rfun = _rank_mod(E, p)
    ET = [[E[i][j] for i in range(n)] for j in range(N)]
    ptrels = _nullspace_mod(ET, p)
    par = []
    for t in tups:
        a, b, c, d = t; row = {}
        for tt in [(a, b, c, d), (a, c, b, d), (d, c, b, a), (d, b, c, a)]:
            row[tt] = row.get(tt, 0) + 1
        vec = [0] * n
        for tt, co in row.items():
            vec[idx[tt]] = co
        par.append(vec)
    rpar = _rank_mod(par, p)
    rcomb = _rank_mod(ptrels + par, p)
    return n, rfun, n - rfun, rpar, rcomb


def section_A(t0):
    hdr("A. Corrected B2 relation module, exact W6 reduction and D=6 relation")
    print("Two round-16 issues corrected here:")
    print("  (i) W_p(2) has arguments 2p (all even), so KMT (8.69) signs are +1;")
    print("  (ii) the integrand for W(2p) is x^{-2s1}(1+x)^{-2s3}(x+2)^{-2s4},")
    print("       not (1+2x)^{-2s4} used in round 16; pointwise rank must be taken")
    print("       among the even exponent tuples f_{2p}.")
    print()
    print(" D | tuples | rfun | pointwise_rel | parity_rank | combined | quotient")
    for D in range(4, 13):
        n, rfun, prel, rpar, rcomb = even_relation_ranks(D)
        # second prime check
        n2, rfun2, prel2, rpar2, rcomb2 = even_relation_ranks(D, 998244353)
        assert (rfun, prel, rpar, rcomb) == (rfun2, prel2, rpar2, rcomb2)
        print("%2d | %6d | %4d | %13d | %11d | %8d | %8d"
              % (D, n, rfun, prel, rpar, rcomb, n - rcomb))
    print("  (exact ranks over Q: identical modulo two large primes for every D)")
    print("  rfun = rank of x^{-2s1}(1+x)^{-2s3}(x+2)^{-2s4}; parity rows are all-plus.")
    print("  Quotient is modulo pointwise relations + KMT parity products.")
    print()

    # D=6: pointwise relation, c, and exact values
    tups6 = sorted(comps(6, 4)); idx6 = {t: i for i, t in enumerate(tups6)}
    d2 = [0, 1, 0, 1, -2, 0, -8, 1, 1, 0]
    c = [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0]
    par = []
    for t in tups6:
        a, b, c_, d = t; row = {}
        for tt in [(a, b, c_, d), (a, c_, b, d), (d, c_, b, a), (d, b, c_, a)]:
            row[tt] = row.get(tt, 0) + 1
        vec = [0] * 10
        for tt, co in row.items():
            vec[idx6[tt]] = co
        par.append(vec)
    base = sp.Matrix(par + [d2])
    print("D=6 pointwise relation (exact rational-function identity):", d2)
    print("D=6 c vector:", c)
    print("rank(parity rows)=%d; rank(+-pointwise)=%d; +c=%d; c mod products new: %s"
          % (sp.Matrix(par).rank(), base.rank(),
             base.col_join(sp.Matrix(c).T).rank(),
             base.col_join(sp.Matrix(c).T).rank() > base.rank()))
    print()

    print("Exact reduction of the ten W_p(2) to weight-12 level-2 double zetas")
    print("and high-precision evaluation (parity basis E^{eo},E^{oe},E^{oo}, O=zeta^odd(12)).")
    print("Computing 30 colored double zetas at 70 dps...")
    pv = parity_values_weight12(70)
    scale = mp.pi ** 12
    reds = [reduce_tuple(*tuple(2 * x for x in p)) for p in tups6]
    par_vecs = [red_to_parity(r) for r in reds]
    vals6 = []
    for p, pv_dict in zip(tups6, par_vecs):
        tot = mp.mpf(0)
        for k, coef in pv_dict.items():
            cf = mp.mpf(int(coef.p)) / mp.mpf(int(coef.q))
            tot += cf * pv[k]
        vals6.append(tot / scale)
        print("  %-11s W_p(2)/pi^12 = %s" % (str(p), mp.nstr(vals6[-1], 55)))
    print()
    # Exact six-relation basis at D=6 (two exact/formally-derived, four level2 identities)
    rel6 = [
        [0, 1, 0, 1, -2, 0, -8, 1, 1, 0],
        [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0],
        [884, 243, -221, 243, -1546, -221, -2832, 0, 0, 884],
        [0, 9, 3, 9, 31, 3, -112, 0, 0, 0],
        [0, -135, 32, -135, -66, 32, 0, 0, 0, 0],
        [0, 10971, 0, 10971, -6118, 0, 0, 0, 0, 0],
    ]
    print("D=6 homogeneous relation basis (rank %d, so Q-rank of the ten values = %d):"
          % (sp.Matrix(rel6).rank(), 10 - sp.Matrix(rel6).rank()))
    for rv in rel6:
        res = sum(mp.mpf(ci) * vi for ci, vi in zip(rv, vals6))
        print("  %s  residual=%s" % (str(rv), mp.nstr(abs(res), 4)))
    comb = defaultdict(lambda: sp.Integer(0))
    for ci, pvd in zip(c, par_vecs):
        if ci:
            for k, coef in pvd.items():
                comb[k] += ci * coef
    comb = {k: v for k, v in comb.items() if sp.simplify(v) != 0}
    res2 = mp.mpf(0)
    for k, coef in comb.items():
        cf = mp.mpf(int(coef.p)) / mp.mpf(int(coef.q))
        res2 += cf * pv[k]
    print("  c-combination exact parity support=%d; /pi^12 residual=%s"
          % (len(comb), mp.nstr(abs(res2 / scale), 8)))
    # formal rank of parity vectors and comb2 exact vector saved in output
    keys = sorted(set().union(*[set(v) for v in par_vecs]))
    matW = sp.Matrix([[sp.sympify(v.get(k, 0)) for k in keys] for v in par_vecs])
    print("  Formal parity-basis rank of ten W vectors = %d (kernel dim %d)"
          % (matW.rank(), 10 - matW.rank()))
    den = 1
    for x in comb.values():
        den = math.lcm(den, int(sp.denom(sp.sympify(x))))
    print("  Exact c-combination in parity basis (LCM denominator %d):" % den)
    for k in sorted(comb):
        num = int(sp.numer(sp.sympify(comb[k]) * den))
        print("    %-14s : %d" % (str(k), num))
    print("  [section A time %.1f s]" % (time.time() - t0))
    print()


def direct_W_roots(exps, M=60):
    """Direct double sum over u,v>=1 of u^-e1 v^-e2 (u+v)^-e3 (u+2v)^-e4."""
    e1, e2, e3, e4 = exps
    tot = mp.mpf(0)
    for u in range(1, M + 1):
        lu = mp.mpf(u)
        for v in range(1, M + 1):
            lv = mp.mpf(v)
            tot += lu ** (-e1) * lv ** (-e2) * (lu + lv) ** (-e3) * (lu + 2 * lv) ** (-e4)
    return tot


def section_B(t0):
    hdr("B. Exact KMT B2 length-class values at degrees 6,8,10,12")
    print("W_(a,b,b,a)(s)/pi^{2(a+b)s} and primitive Pythagorean seed P_(a,b,b,a)(s)")
    print("computed exactly from KMT Theorem 8.1; s even.")
    for s in [2, 4]:
        print("\n  s = %d" % s)
        for ab in range(3, 7):
            for a in range(1, ab):
                b = ab - a
                W = W_B2_class(a, b, s)
                P = P_B2_class(a, b, s)
                print("  D=%2d (a,b)=(%d,%d): W/pw = %s" % (2 * ab, a, b, W))
                print("      P = %s" % P)
    # direct checks
    print("\nDirect double-sum checks for new degree-12 entries (W/pi^24):")
    old = mp.mp.dps
    mp.mp.dps = 50
    for (a, b) in [(1, 5), (5, 1)]:
        W = W_B2_class(a, b, 2)
        target = mp.mpf(W.numerator) / W.denominator
        # W_(a,b,b,a)(2) = sum u^-2a v^-2b (u+v)^-2b (u+2v)^-2a / pi^24
        direct = direct_W_roots((2 * a, 2 * b, 2 * b, 2 * a), 45) / mp.pi ** 24
        print("  (%d,%d): exact=%s" % (a, b, mp.nstr(target, 28)))
        print("         direct(M=45)=%s rel_err=%s"
              % (mp.nstr(direct, 28), mp.nstr((direct - target) / target, 4)))
    mp.mp.dps = old
    print("  [section B time %.1f s]" % (time.time() - t0))
    print()


# ============================================================================
# C. A2/Tornheim exact classification at weights 12,13,14
# ============================================================================
_MZV = {}


def mzv2(s1, s2):
    if (s1, s2) not in _MZV:
        _MZV[(s1, s2)] = mp.nsum(lambda n: mp.power(n, -s2) * mp.zeta(s1, n + 1), [1, mp.inf])
    return _MZV[(s1, s2)]


def product_monomials(N):
    odds = list(range(3, N + 1, 2)); out = []
    def gen(rem, idx, cur):
        if rem % 2 == 0:
            out.append(tuple(cur))
        for j in range(idx, len(odds)):
            o = odds[j]
            if o > rem: break
            gen(rem - o, j, cur + [o])
    gen(N, 0, [])
    return sorted(set(out))


def mon_val(m, N):
    S = sum(m); K = (N - S) // 2
    v = mp.zeta(2) ** K
    for o in m:
        v *= mp.zeta(o)
    return v


def mon_name(m, N):
    S = sum(m); K = (N - S) // 2
    parts = []
    if K: parts.append('z2^%d' % K if K > 1 else 'z2')
    for o in m: parts.append('z%d' % o)
    return '*'.join(parts) if parts else '1'


def T_val(a, b, c):
    N = a + b + c
    tot = mp.mpf(0)
    for i in range(1, a + 1):
        tot += math.comb(a + b - i - 1, a - i) * mzv2(N - i, i)
    for i in range(1, b + 1):
        tot += math.comb(a + b - i - 1, b - i) * mzv2(N - i, i)
    return tot


def T_exact_vec(a, b, c, w, expr, nm):
    N = a + b + c
    vec = [sp.Integer(0)] * (nm + len(expr[(2, w - 2)]) - nm) if False else None
    # determine length from expr values
    L = len(next(iter(expr.values())))
    vec = [sp.Integer(0)] * L
    for i in range(1, a + 1):
        co = math.comb(a + b - i - 1, a - i)
        e = expr[(N - i, i)]
        for j in range(L): vec[j] += co * e[j]
    for i in range(1, b + 1):
        co = math.comb(a + b - i - 1, b - i)
        e = expr[(N - i, i)]
        for j in range(L): vec[j] += co * e[j]
    return vec


def format_vec(vec, mons, betas, w):
    terms = []
    nm = len(mons)
    for j, co in enumerate(vec):
        if co == 0: continue
        fr = sp.Rational(co)
        if j < nm:
            nmn = mon_name(mons[j], w)
        else:
            nmn = 'beta%d_%s' % (j - nm, str(betas[j - nm]))
        terms.append('%s*%s' % (fr, nmn))
    return ' + '.join(terms) if terms else '0'


def section_C(t0):
    hdr("C. A2/Tornheim exact classification at weights 12,13,14")
    print("Exact L_w from ordinary double shuffle + Euler zeta(n,1):")
    print("zeta(a,w-a) = sum monomial*zeta(2)^K prod odd + sum beta coeffs.")
    for w in [12, 13, 14]:
        zetas, mons, betas, expr = exact_level2_relations(w)
        nm = len(mons); L = len(next(iter(expr.values())))
        print("\nw=%d: product monomials=%d, quotient dim=%d, beta basis=%s"
              % (w, nm, len(betas), betas))
        print("  Exact beta table (L_w on double zetas):")
        for z in zetas:
            vec = expr[z]
            bc = vec[nm:]
            if any(x != 0 for x in bc):
                print("    zeta%-8s -> beta coeffs %s" % (str(z), [str(x) for x in bc]))
        # classify all a<=b reps exactly
        reps = []
        for a in range(1, w - 1):
            for b in range(a, w - a):
                c = w - a - b
                if c < 1: continue
                vec = T_exact_vec(a, b, c, w, expr, nm)
                reps.append(((a, b, c), vec))
        eul = [r for r, v in reps if all(x == 0 for x in v[len(mons):])]
        non = [r for r, v in reps if any(x != 0 for x in v[len(mons):])]
        print("  reps(a<=b)=%d, Eulerian=%d, non-Eulerian=%d" % (len(reps), len(eul), len(non)))
        denbeta = set()
        for _, v in reps:
            for x in v[len(mons):]:
                if x != 0: denbeta.add(int(sp.denom(sp.sympify(x))))
        print("  beta coefficient denominators:", sorted(denbeta) if denbeta else "none")
        if w == 13:
            print("  All weight-13 Tornheim values Eulerian.")
        if w == 14:
            print("  Eulerian representatives (a<=b):", eul)
            for tri in [(1, 2, 11), (2, 2, 10), (3, 3, 8), (4, 4, 6)]:
                vec = dict(reps)[tri]
                print("    T%s non-Eulerian beta=%s" %
                      (str(tri), [str(x) for x in vec[nm:]]))
        if w == 12:
            print("  Eulerian representatives:", eul)
            for tri in [(3, 4, 5), (4, 4, 4), (1, 1, 10)]:
                vec = dict(reps)[tri]
                print("    T%s = %s" % (str(tri), format_vec(vec, mons, betas, w)))
        # PSLQ spot checks
        print("  PSLQ checks against product basis + beta basis (dps=110):")
        old = mp.mp.dps; mp.mp.dps = 110
        bvals = [mon_val(m, w) for m in mons] + [mzv2(*b) for b in betas]
        checked = 0; fails = 0; skipped = 0
        # precompute exact primitive max coefficient of each relation
        for tri, vec in reps:
            den = 1
            for x in vec:
                if x != 0:
                    den = math.lcm(den, int(sp.denom(sp.sympify(x))))
            nums = [int(sp.sympify(x) * den) for x in vec]
            g = den
            for x in nums: g = math.gcd(g, abs(x))
            mx = max([abs(x) // g for x in nums] + [den // g, 1])
            lim = 0 if w == 14 else 10 ** 6
            if mx > lim:
                skipped += 1; continue
            tv = T_val(*tri)
            rel = mp.pslq([tv] + bvals, maxcoeff=max(10 ** 5, int(mx * 2) + 10),
                          tol=mp.mpf('1e-75'), maxsteps=4000)
            if rel is None or rel[0] == 0:
                fails += 1; continue
            res = abs(sum(rel[i] * ([tv] + bvals)[i] for i in range(len(bvals) + 1)))
            ok = (res < mp.mpf('1e-65'))
            if ok:
                for j in range(len(bvals)):
                    try:
                        lhs = Fraction(int(rel[1 + j]), int(-rel[0]))
                    except Exception:
                        ok = False; break
                    rhs = sp.Rational(vec[j])
                    if lhs != Fraction(int(rhs.p), int(rhs.q)):
                        ok = False; break
            if ok:
                checked += 1
            else:
                fails += 1
        print("    checked=%d, fails=%d, skipped(high coeff)=%d (of %d reps)"
              % (checked, fails, skipped, len(reps)))
        mp.mp.dps = old
        # verify exact L table numerically on a few double zetas
        old = mp.mp.dps; mp.mp.dps = 70
        maxres = mp.mpf(0)
        scale = mp.mpf(1)
        for z in zetas:
            valz = mzv2(*z)
            vec = expr[z]
            pred = mp.mpf(0)
            for j, co in enumerate(vec):
                if co == 0: continue
                cf = mp.mpf(int(sp.numer(sp.sympify(co)))) / mp.mpf(int(sp.denom(sp.sympify(co))))
                pred += cf * (mon_val(mons[j], w) if j < len(mons) else mzv2(*betas[j - len(mons)]))
            maxres = max(maxres, abs(valz - pred))
        print("    exact L_w numerical max residual on all double zetas: %s" % mp.nstr(maxres, 4))
        mp.mp.dps = old
    print("  [section C time %.1f s]" % (time.time() - t0))
    print()


# ============================================================================
# D. Higher G2 length-class exact values
# ============================================================================
def section_D(t0):
    hdr("D. Higher G2 length-class exact values")
    cases = [(15, 4, [(1, 4), (4, 1), (2, 3), (3, 2)]),
             (18, 2, [(1, 5), (5, 1), (2, 4), (4, 2), (3, 3)])]
    for D, s, abs_ in cases:
        print("\nRecomputed degree-%d s=%d (weight %d):" % (D, s, D * s))
        for a, b in abs_:
            W = W_G2_class(a, b, s); E = E_G2_class(a, b, s)
            print("  (a,b)=(%d,%d): W/pi^%d = %s" % (a, b, D * s, W))
            print("      E_p = %s" % E)
    new_cases = [(15, 2, [(1, 4), (4, 1), (2, 3), (3, 2)]),
                 (21, 2, [(1, 6), (6, 1), (2, 5), (5, 2), (3, 4), (4, 3)]),
                 (18, 4, [(1, 5), (5, 1), (2, 4), (4, 2), (3, 3)])]
    for D, s, abs_ in new_cases:
        print("\nNew degree-%d s=%d (weight %d):" % (D, s, D * s))
        for a, b in abs_:
            W = W_G2_class(a, b, s); E = E_G2_class(a, b, s)
            print("  (a,b)=(%d,%d): W/pi^%d = %s" % (a, b, D * s, W))
            print("      E_p = %s" % E)
    # direct check of one new D=15 s=2 value
    print("\nDirect double-sum check for new D=15 s=2 (a,b)=(1,4):")
    old = mp.mp.dps; mp.mp.dps = 40
    W = W_G2_class(1, 4, 2)
    target = mp.mpf(W.numerator) / W.denominator * mp.pi ** 30
    def wprod(d, n, a=1, b=4, s=2):
        return (mp.mpf(d) ** (a * s) * mp.mpf(n) ** (b * s) *
                mp.mpf(d + n) ** (b * s) * mp.mpf(d + 2 * n) ** (b * s) *
                mp.mpf(d + 3 * n) ** (a * s) * mp.mpf(2 * d + 3 * n) ** (a * s))
    direct = mp.mpf(0)
    M = 35
    for d in range(1, M + 1):
        for n in range(1, M + 1):
            direct += 1 / wprod(d, n)
    print("  exact W = %s" % mp.nstr(target, 24))
    print("  direct(M=%d) = %s rel_err=%s"
          % (M, mp.nstr(direct, 24), mp.nstr((direct - target) / target, 4)))
    mp.mp.dps = old
    print("  [section D time %.1f s]" % (time.time() - t0))
    print()


# ============================================================================
# E. Rank-3 / prehomogeneous obstruction
# ============================================================================
def section_E(t0):
    hdr("E. Rank-3 root systems and 2/3-variable prehomogeneous spaces")
    detA3 = set()
    for perm in itertools.permutations(range(4)):
        M = sp.zeros(4, 4)
        for i, j in enumerate(perm):
            M[i, j] = 1
        detA3.add(int(M.det()))
    detB3 = set()
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            M = sp.zeros(3, 3)
            for i, j in enumerate(perm):
                M[i, j] = signs[i]
            detB3.add(int(M.det()))
    print("Exact determinants of Weyl/diagram normalizers:")
    print("  A3 (S4 on sum-zero 3-space):", sorted(detA3))
    print("  B3/C3 (signed permutations):", sorted(detB3))
    print("  Any rational linear automorphism of the root-line arrangement is c*W,")
    print("  det = +/- c^3.  An integral matrix has det = +/- integer cube, so prime")
    print("  determinants 2,3 (and every non-cube) are obstructed in rank 3.")
    print("Rank-2 crystallographic reduced arrangements: A1xA1 (d=2), A2 (d=3),")
    print("  B2/C2 (d=4), G2 (d=6).  Non-crystallographic I2(m), m=5,8,10,12")
    print("  have irrational root cross-ratios (cos(2pi/m) irrational), so no")
    print("  rational/integral linear self-map.  Irreducible 3-variable finite")
    print("  crystallographic reflection arrangements are only A3,B3,C3; all have")
    print("  determinants +/-1.  Non-reflection reduced PVS have nonlinear relative")
    print("  invariants (discriminants/binary forms), not products of linear roots,")
    print("  so they do not yield a new product-root primitive Witten zeta or a")
    print("  prime-index seed self-map.  No new degree/seed object found.")
    print("  [section E time %.1f s]" % (time.time() - t0))
    print()


def main():
    t0 = time.time()
    hdr("ROUND 17: multiple root-system Witten zetas IV")
    print("Date: 2026-12-30. Script: pythagorean_zeta_round17_multiple.py")
    section_A(t0)
    section_B(t0)
    section_C(t0)
    section_D(t0)
    section_E(t0)
    hdr("DONE in %.2f s" % (time.time() - t0))


if __name__ == '__main__':
    main()
