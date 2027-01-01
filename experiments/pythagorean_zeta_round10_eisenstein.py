#!/usr/bin/env python3
"""
Round 10 (2026-12-29): Eisensteinian forest invariants vs rank-2 Witten zetas.

Seeds: m > n > 0, gcd(m,n)=1, m != n (mod 3).
Sides (60-degree triangle):
    A = m^2 + m n + n^2   (opposite 60 deg)
    B = m^2 + 2 m n = m(m+2n)
    C = n^2 + 2 m n = n(2m+n)
Twin side / difference of adjacent sides:
    D = m^2 - n^2 = (m-n)(m+n)
Areas:
    Delta  = (sqrt(3)/4) B C = (sqrt(3)/4) m n (2m+n)(m+2n)
    Delta' = (sqrt(3)/4) C D = (sqrt(3)/4) n(2m+n)(m-n)(m+n)

Key result proved/verified here:
    R = B C D = m n (m-n)(m+n)(2m+n)(m+2n)
              = P_G2(m-n, n) = d n (d+n)(d+2n)(d+3n)(2d+3n), d=m-n.
    sum_seeds R^{-s} = A_G2(s) / ((1 + 3^{-3s}) zeta(6s))
                     = zeta_G2(s) / (120^s (1+3^{-3s}) zeta(6s)).
Consequently (Delta D) = (sqrt(3)/4) R and Delta' B = (sqrt(3)/4) R:
    sum_seeds (Delta D)^{-s} = (4/sqrt(3))^s A_G2(s)/((1+3^{-3s}) zeta(6s))
                             = (sqrt(3)/90)^s zeta_G2(s)/((1+3^{-3s}) zeta(6s)).

Area alone does NOT match a rank-2 Witten zeta: its four linear factors have
cross-ratio orbit {4,1/4,-3,-1/3,4/3,3/4}, not the harmonic B2 value 2.

Requires mpmath, sympy.  Runtime a few seconds.
"""
import math
import time
import mpmath as mp
import sympy as sp

mp.mp.dps = 40

# ---------------------------------------------------------------------------
# utilities
# ---------------------------------------------------------------------------

def seed_pairs(M):
    for m in range(2, M + 1):
        for n in range(1, m):
            if (m - n) % 3 != 0 and math.gcd(m, n) == 1:
                yield m, n

def seed_sum(func, s, M):
    tot = mp.mpf(0)
    for m, n in seed_pairs(M):
        tot += mp.mpf(func(m, n)) ** (-s)
    return tot

def all_pairs_sum(func, s, M):
    tot = mp.mpf(0)
    for u in range(1, M + 1):
        for v in range(1, M + 1):
            tot += mp.mpf(func(u, v)) ** (-s)
    return tot

def PG2(u, v):
    return u * v * (u + v) * (u + 2 * v) * (u + 3 * v) * (2 * u + 3 * v)

def Q_area(m, n):       # area core B*C
    return m * n * (2 * m + n) * (m + 2 * n)

def R_G2(m, n):         # B*C*D
    return m * n * (m - n) * (m + n) * (2 * m + n) * (m + 2 * n)

def A_witten(kind, s, M):
    if kind == 'A2':
        return all_pairs_sum(lambda u, v: u * v * (u + v), s, M)
    if kind == 'B2':
        return all_pairs_sum(lambda u, v: u * v * (u + v) * (u + 2 * v), s, M)
    if kind == 'G2':
        return all_pairs_sum(PG2, s, M)
    raise ValueError(kind)

def is_rat(x, tol=mp.mpf('1e-11'), maxden=10**5):
    """Very small-denominator rational recognition (necessary-condition test)."""
    f = mp.frac(x)
    # use continued fraction / Fraction-like via mpmath pslq
    rel = mp.pslq([x, mp.mpf(1)], maxcoeff=maxden)
    if rel is None:
        return None
    p, q = rel
    if p == 0:
        return None
    r = -mp.mpf(q) / p
    if abs(x - r) < tol:
        return (rel[0], rel[1], r)
    return None

# ---------------------------------------------------------------------------
# A. symbolic identities and line configurations
# ---------------------------------------------------------------------------

def cross_ratio_orbit(points):
    """Six cross-ratio values of four points on P^1 (points finite complex or 'inf')."""
    def vec(x):
        return (1, 0) if x == 'inf' else (x, 1)
    def det(u, v):
        return u[0] * v[1] - u[1] * v[0]
    a, b, c, d = (vec(p) for p in points)
    den = det(a, d) * det(b, c)
    z = det(a, c) * det(b, d) / den
    orb = [z, 1 / z, 1 - z, 1 / (1 - z), z / (z - 1), (z - 1) / z]
    out = []
    for val in orb:
        v = complex(val)
        out.append((round(v.real, 5), round(v.imag, 5)))
    return tuple(sorted(out))

def section_A():
    print("=" * 76)
    print("A. Algebraic identities, factorizations, and cross-ratio invariants")
    print("=" * 76)
    m, n, d = sp.symbols('m n d')
    A = m**2 + m*n + n**2
    B = m**2 + 2*m*n
    C = n**2 + 2*m*n
    D = m**2 - n**2
    print("Sides: A=%s, B=%s, C=%s, D=%s" % (sp.expand(A), sp.expand(B),
                                              sp.expand(C), sp.expand(D)))
    print("  B = C + D :", sp.simplify(B - (C + D)))
    print("  A^2 - (B^2 + C^2 - B*C) =", sp.simplify(A**2 - (B**2 + C**2 - B*C)))
    print("  A^2 - (C^2 + D^2 + C*D) =", sp.simplify(A**2 - (C**2 + D**2 + C*D)))
    print("Perimeters: P60=A+B+C =", sp.factor(A+B+C),
          ", P120=A+C+D =", sp.factor(A+C+D))
    Q = sp.expand(B * C)
    print("Area core B*C =", sp.factor(Q))
    print("Inradius core: 2*Delta/P60 =", sp.simplify(B*C/(A+B+C)), "* sqrt(3)/2")
    print("Circumradius core: A/sqrt(3), since A = sqrt(3)*R_circ")
    # change d = m-n
    sub = {m: d + n}
    print("In (d,n)=(m-n,n):")
    print("  B*C =", sp.factor(Q.subs(sub)))
    print("  B*C*D =", sp.factor((B*C*D).subs(sub)))
    u, v = sp.symbols('u v')
    P_G2 = u*v*(u+v)*(u+2*v)*(u+3*v)*(2*u+3*v)
    print("  P_G2(d,n) - B*C*D(m=d+n) =",
          sp.simplify(P_G2.subs({u: d, v: n}) - (B*C*D).subs(sub)))
    print("  R=BCD = P_G2(d,n): explicit factorization "
          "d*n*(d+n)*(d+2n)*(d+3n)*(2d+3n)")
    # D * P60 transformation to B2 (index 3)
    P60 = sp.factor(A+B+C)
    DP = sp.expand(D*P60)
    uu = d
    vv = d + 3*n
    PB = uu*vv*(uu+vv)*(uu+2*vv)
    print("D*P60 in (d,n):", sp.factor(DP.subs(sub)))
    print("With (u,v)=(d,d+3n) (det=3): P_B2(u,v) =",
          sp.factor(PB), " = 3*D*P60:", sp.simplify(PB - 3*DP.subs(sub)))
    # cross ratios (m/n coordinate)
    w = complex(-0.5, 3**0.5 / 2)
    wb = w.conjugate()
    sets4 = {
        'B2 roots (m,n,m+n,m+2n)': ['inf', 0, -1, -2],
        'area60 B*C': ['inf', 0, -0.5, -2],
        'twin area C*D': ['inf', -0.5, 1, -1],
        'D*P60': [1, -1, -0.5, -2],
        'B*A': [0, -2, w, wb],
    }
    print("\nCross-ratio orbits of four linear factors (projective invariant):")
    for name, pts in sets4.items():
        print("  %-26s %s" % (name, cross_ratio_orbit(pts)))
    print("  => area60/twin area are NOT projectively B2 (orbit 4... vs 2,1/2,-1).")
    print("  => D*P60 IS harmonic/B2 (all rational, but map has det 3, not +-1).")
    print("  => B*A etc. match over C only, requiring non-real linear maps.")
    print()

# ---------------------------------------------------------------------------
# B. positive G2 identity
# ---------------------------------------------------------------------------

def section_B():
    print("=" * 76)
    print("B. The positive theorem: R=BCD=(4/sqrt3)*Delta*D is a Witten G2 zeta")
    print("=" * 76)
    print("Identity: S_R(s) = sum_seeds R^{-s}")
    print("          = A_G2(s) / ((1+3^{-3s}) zeta(6s))")
    print("          = zeta_G2(s) / (120^s (1+3^{-3s}) zeta(6s)).")
    print("Here A_G2(s)=sum_{u,v>=1} P_G2(u,v)^{-s}=120^{-s} zeta_G2(s).")
    print("And sum_seeds (Delta*D)^{-s} = sum_seeds (Delta'*B)^{-s}:")
    print("          = (4/sqrt3)^s A_G2(s)/((1+3^{-3s}) zeta(6s))")
    print("          = (sqrt3/90)^s zeta_G2(s)/((1+3^{-3s}) zeta(6s)).")
    print()
    configs = [(2, 400, 200, 160), (3, 220, 120, 80), (4, 120, 80, 50)]
    for s, MR, MG, _ in configs:
        SR = seed_sum(R_G2, s, MR)
        AG = A_witten('G2', s, MG)
        fac = (1 + mp.power(3, -3*s)) * mp.zeta(6*s)
        pred = AG / fac
        Z = (4 / mp.sqrt(3))**s * SR
        Zpred = (mp.sqrt(3) / 90)**s * (120**s * AG) / fac
        print("  s=%d: direct S_R = %s" % (s, mp.nstr(SR, 26)))
        print("        formula    = %s" % mp.nstr(pred, 26))
        print("        diff       = %s   (rel %s)" %
              (mp.nstr(SR - pred, 5), mp.nstr((SR - pred)/SR, 5)))
        print("        Z_{Delta D} direct=%s formula=%s diff=%s" %
              (mp.nstr(Z, 22), mp.nstr(Zpred, 22), mp.nstr(Z - Zpred, 5)))
    # exact rational at s=2
    SR2 = mp.mpf(115) / 1614176
    Z2 = mp.mpf(115) / 302658
    direct = seed_sum(R_G2, 2, 500)
    print("\n  Exact values at s=2 (Witten rationality + reconstruction):")
    print("    S_R(2) = 115/1614176 =", mp.nstr(SR2, 25),
          "; direct diff =", mp.nstr(direct - SR2, 5))
    print("    Z_{Delta D}(2) = 115/302658 =", mp.nstr(Z2, 25),
          "; direct diff =", mp.nstr((16/mp.mpf(3))*direct - Z2, 5))
    # reconstruct zeta_G2(2)/pi^12
    A2hp = A_witten('G2', 2, 500)
    y = A2hp / mp.pi**12
    print("    Numerically zeta_G2(2)/pi^12 = 120^2*A_G2(2)/pi^12 =",
          mp.nstr(120**2 * y, 30))
    print("    Reconstructed rational zeta_G2(2)/pi^12 = 460/413756343 =",
          mp.nstr(mp.mpf(460)/413756343, 30))
    print("    (cf. also A_G2(2)/pi^12 = 23/297904566960)")
    # intermediate 3-adic relation check
    s = 2
    AG = A_witten('G2', s, 160)
    excluded = all_pairs_sum(lambda k, n: PG2(3*k, n), s, 60)
    print("    Check sum_{3|u} P_G2(u,v)^{-2} / A_G2(2) =",
          mp.nstr(excluded / AG, 20), " vs 3^{-6} =",
          mp.nstr(mp.power(3, -6), 20))
    print()

# ---------------------------------------------------------------------------
# C. area alone: negative tests
# ---------------------------------------------------------------------------

def section_C():
    print("=" * 76)
    print("C. Area alone: numerical tests against Witten zetas and L-products")
    print("=" * 76)
    vals = {}
    configs = [(2, 1200, {'A2': 300, 'B2': 250, 'G2': 180}),
               (3, 400, {'A2': 150, 'B2': 120, 'G2': 80}),
               (4, 200, {'A2': 100, 'B2': 80, 'G2': 50})]
    for s, MQ, MM in configs:
        SQ = seed_sum(Q_area, s, MQ)
        Zarea = (4 / mp.sqrt(3))**s * SQ
        vals[s] = {'SQ': SQ, 'Z': Zarea, 'W': {}}
        print("  s=%d: S_Q=sum_seeds Q^{-s}=%s" % (s, mp.nstr(SQ, 24)))
        print("        Z_E,area=(4/sqrt3)^s S_Q=%s" % mp.nstr(Zarea, 24))
        for kind in ['A2', 'B2', 'G2']:
            W = A_witten(kind, s, MM[kind])
            vals[s]['W'][kind] = W
            print("        ratio S_Q/A_%s = %s" % (kind, mp.nstr(SQ/W, 15)))
    print("\n  Ratios do not agree with any tested elementary normalisation.")
    # PSLQ at s=2
    SQ2 = vals[2]['SQ']
    z2 = mp.zeta(2)
    L2 = mp.dirichlet(2, [0, 1, -1])
    basis = [SQ2, vals[2]['W']['A2'], vals[2]['W']['B2'], vals[2]['W']['G2'],
             z2*z2, z2*L2, L2*L2, mp.mpf(1)]
    print("  PSLQ at s=2 on [S_Q, A_A2, A_B2, A_G2, zeta(2)^2, zeta(2)L, L^2, 1]:")
    for mc in [10**4, 10**5, 10**6]:
        rel = mp.pslq(basis, maxcoeff=mc)
        print("    maxcoeff %-8d -> %s" % (mc, rel))
    # simple rational*pi^p test
    hits = []
    for p in range(0, 17, 2):
        for label, x in [('S_Q', SQ2), ('Z', vals[2]['Z'])]:
            r = is_rat(x / mp.pi**p)
            if r:
                hits.append((label, p, r))
    print("  Rational test S_Q(2)/pi^p or Z_E,area(2)/pi^p (den<=1e5, tol 1e-11):",
          "no hits" if not hits else hits)
    # enumerated elementary-factor constant test
    def factors(s):
        z = mp.zeta(s); L = mp.dirichlet(s, [0, 1, -1])
        z2s = mp.zeta(2*s); z4s = mp.zeta(4*s); z6s = mp.zeta(6*s)
        base = {
            '1': mp.mpf(1), 'z2s': z2s, '1/z2s': 1/z2s, 'z4s': z4s,
            '1/z4s': 1/z4s, 'z6s': z6s, '1/z6s': 1/z6s,
            'z^2': z*z, 'L^2': L*L, 'zL': z*L,
            '1/z': 1/z, '1/L': 1/L, '1/z^2': 1/(z*z), '1/L^2': 1/(L*L),
        }
        loc = {}
        for k in [1, 2, 3]:
            for sign, tag in [(1, '+'), (-1, '-')]:
                v = 1 + sign * mp.power(3, -k*s)
                loc['(1%s3^-%ds)' % (tag, k)] = v
                loc['1/(1%s3^-%ds)' % (tag, k)] = 1/v
        out = {}
        for bn, bv in base.items():
            for ln in ['1'] + list(loc):
                lv = loc.get(ln, mp.mpf(1))
                for a in [-2, -1, 0, 1, 2]:
                    for b in [-2, -1, 0, 1, 2]:
                        fac = (2**a * 3**b)**s * bv * lv
                        out[(bn, ln, a, b)] = fac
        return out
    fs = {s: factors(s) for s in [2, 3, 4]}
    found = []
    for kind in ['A2', 'B2', 'G2']:
        for key in fs[2]:
            cs = [vals[s]['SQ'] / (vals[s]['W'][kind] * fs[s][key]) for s in [2, 3, 4]]
            spread = max(cs) / min(cs) - 1 if min(cs) > 0 else 10**9
            # also allow sign
            if min(cs) < 0:
                spread = abs(max(cs) / min(cs) - 1)
            if abs(spread) < mp.mpf('1e-8'):
                found.append((kind, key, cs))
    print("  Enumerated %d elementary normalisations x 3 Witten zetas;" % len(fs[2]))
    print("  constant-ratio matches across s=2,3,4:", "none" if not found else found[:5])
    print("  (Caveat: this rules out only this finite elementary family.)")
    print()

# ---------------------------------------------------------------------------
# D. other invariants
# ---------------------------------------------------------------------------

def section_D():
    print("=" * 76)
    print("D. Other invariants: inradius, perimeter, sides, and index-3 B2 candidate")
    print("=" * 76)
    # inradius core m*n exact formula
    print("Inradius: r=(sqrt3/2) m n, so Z_r=(2/sqrt3)^s * S_mn(s),")
    print("  S_mn(s)=[(1+2*3^{-s}-3^{1-2s}) zeta(s)^2 - L(s,chi_{-3})^2]")
    print("          / [4 (1-3^{-2s}) zeta(2s)].")
    for s in [2, 3]:
        z = mp.zeta(s); L = mp.dirichlet(s, [0, 1, -1]); a = mp.power(3, -s)
        form = ((1 + 2*a - 3*a*a)*z*z - L*L) / (4*mp.zeta(2*s)*(1-mp.power(3, -2*s)))
        print("  s=%d formula S_mn=%s" % (s, mp.nstr(form, 20)))
        for M in [100, 200, 400, 800]:
            direct = seed_sum(lambda m, n: m*n, s, M)
            scale = (form - direct) * (M if s == 2 else M**2)
            print("    M=%4d direct=%s  diff=%s  M^%d*diff=%s" %
                  (M, mp.nstr(direct, 15), mp.nstr(form - direct, 5),
                   1 if s == 2 else 2, mp.nstr(scale, 5)))
    print("  (M*diff / M^2*diff approaches a constant: O(1/M) and O(1/M^2) tails.)")
    # other functions at s=3 (fast convergence)
    s = 3
    W = {k: A_witten(k, s, {'A2': 150, 'B2': 120, 'G2': 80}[k])
         for k in ['A2', 'B2', 'G2']}
    funcs = {
        'perimeter P=(2m+n)(m+2n)': lambda m, n: (2*m+n)*(m+2*n),
        'side D=m^2-n^2': lambda m, n: m*m - n*n,
        'side B=m(m+2n)': lambda m, n: m*(m+2*n),
        'twin area core C*D': lambda m, n: n*(2*m+n)*(m*m - n*n),
        'product A*B*C': lambda m, n: (m*m+m*n+n*n)*m*(m+2*n)*n*(2*m+n),
        'D*P60 (index-3 B2 config)': lambda m, n: (m*m-n*n)*(2*m+n)*(m+2*n),
    }
    print("\nOther seed sums at s=3 (M=600) and ratios to A2/B2/G2 Witten sums:")
    for name, f in funcs.items():
        val = seed_sum(f, s, 600)
        print("  %-28s value=%s" % (name, mp.nstr(val, 16)))
        print("      /A_A2=%s  /A_B2=%s  /A_G2=%s" %
              (mp.nstr(val/W['A2'], 10), mp.nstr(val/W['B2'], 10),
               mp.nstr(val/W['G2'], 10)))
    # D*P60 index-3 check and ratios at s=2,3
    print("\nD*P60 = D*(P60): harmonic (B2 line config) but only via det-3 map.")
    print("  With d=m-n, (u,v)=(d,d+3n): P_B2(u,v)=3*D*P60(d,n).")
    print("  Thus its seed sum is a congruence-restricted B2 primitive sum")
    print("  (v>u, v=u mod3, 3 nmid u), not a full Witten B2 zeta.")
    for s, M, MB in [(2, 500, 220), (3, 300, 120)]:
        val = seed_sum(funcs['D*P60 (index-3 B2 config)'], s, M)
        B2 = A_witten('B2', s, MB)
        print("  s=%d S_DP=%s  S_DP/A_B2=%s" %
              (s, mp.nstr(val, 18), mp.nstr(val/B2, 14)))
    print()

# ---------------------------------------------------------------------------
# E. summary
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    section_A()
    section_B()
    section_C()
    section_D()
    print("=" * 76)
    print("DONE in %.2f s" % (time.time() - t0))
    print("=" * 76)

if __name__ == "__main__":
    main()
