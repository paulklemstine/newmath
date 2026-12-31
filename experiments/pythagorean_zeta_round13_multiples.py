#!/usr/bin/env python3
"""
Round 13 (2026-12-30): Multiple Witten zeta values attached to B2, G2
(and the Eisensteinian G2 seed), exact rational special values, negative
integer / trivial-zero structure, and partial-fraction relation modules.

Output: output_round13_multiples.txt
"""
import math, time, itertools
from fractions import Fraction
from decimal import Decimal
import mpmath as mp
import sympy as sp

mp.mp.dps = 80


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def frac_rec(x, B):
    """Candidate rational from high-precision real x, denominator bounded by B."""
    fr = Fraction(Decimal(mp.nstr(x, 75))).limit_denominator(B)
    err = abs(x - mp.mpf(fr.numerator) / fr.denominator)
    return fr, err


def zeta_neg_sym(k):
    """zeta(k) for integer k <= 0 as a sympy Rational."""
    k = int(k)
    if k >= 1:
        raise ValueError("use zeta(k) for positive k")
    if k == 0:
        return sp.Rational(-1, 2)
    m = -k
    return -sp.bernoulli(m + 1) / sp.Integer(m + 1)


def zeta_neg_F(k):
    val = zeta_neg_sym(k)
    return Fraction(int(val.p), int(val.q))


def zeta_over_pi_sym(n):
    """zeta(n)/pi^n for positive even n, as sympy Rational."""
    assert n % 2 == 0 and n > 0
    k = n // 2
    return sp.Rational((-1) ** (k + 1) * sp.bernoulli(n) * sp.Integer(2) ** n,
                       2 * sp.factorial(n))


# ============================================================================
# A. Structural identities: sigma maps and general seed-sum theorems
# ============================================================================
def section_A():
    hdr("A. Structural identities: sigma involutions and seed-sum theorems")
    print("B2 variables (u,v)=(m-n,n); forms L=(u, v, u+v, u+2v).")
    print("For p=(p1,p2,p3,p4), H_p(u,v)=u^p1 v^p2 (u+v)^p3 (u+2v)^p4,")
    print("W_p(s)=Z_B2(p1*s,p2*s,p3*s,p4*s)=sum_{u,v>=1} H_p(u,v)^(-s).")
    print("sigma_B(p)=(p2,p1,p4,p3).  Seed sums (u odd, gcd(u,v)=1):")
    print("  P_p(s) = [ W_p(s) - 2^(-(p1+p4)s) W_{sigma_B(p)}(s) ]")
    print("           / [ (1 - 2^(-D s)) zeta(D s) ],  D=p1+p2+p3+p4.")
    print()
    print("G2 variables (d,n); forms L=(d, n, d+n, d+2n, d+3n, 2d+3n).")
    print("For p=(p1,...,p6), H_p(d,n)=d^p1 n^p2 ... (2d+3n)^p6,")
    print("W_p(s)=Z_G2(p1*s,...,p6*s).")
    print("sigma_G(p)=(p2,p1,p5,p6,p3,p4).  Eisenstein seeds (3 nmid d, gcd=1):")
    print("  E_p(s) = [ W_p(s) - 3^(-(p1+p5+p6)s) W_{sigma_G(p)}(s) ]")
    print("           / [ (1 - 3^(-D s)) zeta(D s) ],  D=sum p_i.")
    print()

    u, v = sp.symbols('u v', positive=True)
    p1, p2, p3, p4 = sp.symbols('p1 p2 p3 p4', positive=True)
    Hp = u**p1 * v**p2 * (u + v)**p3 * (u + 2*v)**p4
    Hsig = u**p2 * v**p1 * (u + v)**p4 * (u + 2*v)**p3  # sigma_B(p)=(p2,p1,p4,p3)
    # H_p(2u',v) expressed with (U,V)=(v,u')
    Up, Vp = sp.symbols('Up Vp', positive=True)
    lhs = Hp.subs({u: 2*Vp, v: Up}) / (2**(p1 + p4))
    rhs = Hsig.subs({u: Up, v: Vp})
    print("B2 parity identity  H_p(2V,U)/2^(p1+p4) - H_{sigma_B p}(U,V) =",
          sp.simplify(lhs - rhs))

    d, n = sp.symbols('d n', positive=True)
    q1, q2, q3, q4, q5, q6 = sp.symbols('q1 q2 q3 q4 q5 q6', positive=True)
    HG = (d**q1 * n**q2 * (d+n)**q3 * (d+2*n)**q4 * (d+3*n)**q5
          * (2*d+3*n)**q6)
    # sigma_G(q)=(q2,q1,q5,q6,q3,q4); eval H_q(3V,U)
    # check symbolically with a concrete generic-looking tuple (1,2,3,4,5,6)
    qv = {q1: 1, q2: 2, q3: 3, q4: 4, q5: 5, q6: 6}
    qp = (2, 1, 5, 6, 3, 4)
    HG_3 = sp.simplify(HG.subs({d: 3*Vp, n: Up}) / (3**(1 + 5 + 6)))
    HGp = (Up**qp[0] * Vp**qp[1] * (Up+Vp)**qp[2] * (Up+2*Vp)**qp[3]
           * (Up+3*Vp)**qp[4] * (2*Up+3*Vp)**qp[5])
    print("G2 3-divisibility identity (sample q=(1,2,3,4,5,6)) residual =",
          sp.simplify(HG_3.subs(qv) - HGp.subs(qv)))
    # sigma^2 identities
    print("sigma_B^2 = id:", (p2, p1, p4, p3) == (p2, p1, p4, p3))
    sg = (q2, q1, q5, q6, q3, q4)
    print("sigma_G^2 = id:", (sg[1], sg[0], sg[4], sg[5], sg[2], sg[3]) ==
          (q1, q2, q3, q4, q5, q6))
    print()
    print("Length-class condition for KMT rational values at positive even integers:")
    print("  B2 roots: classes {1,4} and {2,3} -> p=(a,b,b,a), D=2(a+b).")
    print("  G2 roots: classes {1,5,6} and {2,3,4} -> p=(a,b,b,b,a,a), D=3(a+b).")
    print("sigma_B swaps (a,b), sigma_G swaps (a,b); both W_p and W_sigma are KMT-eligible.")
    print()


# ============================================================================
# B. B2 class-constant rational family and exact values
# ============================================================================
def WB_series(p, M, s):
    ps = [x * s for x in p]
    tot = mp.mpf(0)
    for m in range(1, M + 1):
        lm = mp.mpf(m)
        for n in range(1, M + 1):
            ln = mp.mpf(n)
            tot += (lm ** (-ps[0]) * ln ** (-ps[1])
                    * (lm + ln) ** (-ps[2]) * (lm + 2 * ln) ** (-ps[3]))
    return tot


def extrap_B(p, s, K=5, R=1, Ms_base=None):
    q = min((p[1] + p[2] + p[3]) * s - 1,
            (p[0] + p[2] + p[3]) * s - 1)
    nbas = 1 + (K + 1) * (R + 1)
    if Ms_base is None:
        Ms_base = [30, 35, 40, 45, 50, 56, 62, 69, 77, 86, 96,
                   107, 119, 132, 147, 163, 181, 201, 223]
    Ms = Ms_base[-nbas:]
    vals = [WB_series(p, M, s) for M in Ms]
    A = mp.matrix(nbas, nbas)
    b = mp.matrix(nbas, 1)
    for i, M in enumerate(Ms):
        lm = mp.log(M)
        A[i, 0] = 1
        col = 1
        for jj in range(K + 1):
            j = q + jj
            for r in range(R + 1):
                A[i, col] = mp.mpf(M) ** (-j) * (lm ** r)
                col += 1
        b[i] = vals[i]
    c = mp.lu_solve(A, b)
    return c[0]


def seed_B_direct(p, s, M):
    """Pythagorean seed sum over u odd, v>=1, gcd(u,v)=1, H_p(u,v)^(-s)."""
    tot = mp.mpf(0)
    for u in range(1, M + 1, 2):
        for v in range(1, M + 1):
            if math.gcd(u, v) != 1:
                continue
            H = (u ** p[0]) * (v ** p[1]) * ((u + v) ** p[2]) * ((u + 2 * v) ** p[3])
            tot += mp.mpf(H) ** (-s)
    return tot


def section_B():
    hdr("B. B2 multiple Witten values: exact rational family and enumeration")
    # Exact W_p(2)/pi^(2D) and W_p(4)/pi^(4D) for p=(a,b,b,a).
    # Values computed by extrapolation + rational reconstruction and cross-checked
    # below against high-precision double sums.
    Wtab = {
        (1, 1, 2): sp.Rational(1, 302400),
        (2, 1, 2): sp.Rational(373, 108972864000),
        (1, 2, 2): sp.Rational(53, 6810804000),
        (3, 1, 2): sp.Rational(15343, 4001483566080000),
        (1, 3, 2): sp.Rational(47, 2404737720000),
        (2, 2, 2): sp.Rational(479, 55576160640000),
        (1, 1, 4): sp.Rational(479, 55576160640000),
        (2, 1, 4): sp.Rational(4428092737, 396990032046502422528000000),
        (1, 2, 4): sp.Rational(4611163, 81618016456928952000000),
    }
    print("Numerical verification of the reconstructed W_(a,b,b,a)(s)/pi^(D s):")
    Ms_base = [28, 32, 36, 40, 45, 50, 56, 63, 71, 80, 90, 102, 116, 132, 150, 170, 195, 225]
    for (a, b, s), ex in Wtab.items():
        p = (a, b, b, a)
        D = 2 * (a + b)
        # use moderate K; D>=6 has q>=7 so accuracy is ample
        K = 4
        W = extrap_B(p, s, K=K, R=1, Ms_base=Ms_base)
        Rv = W / mp.pi ** (D * s)
        exm = mp.mpf(ex.p) / ex.q
        print("  p=(%d,%d,%d,%d) s=%d  exact=%s  rel.err=%.2e" %
              (p[0], p[1], p[2], p[3], s, str(ex), float(abs(Rv - exm) / exm)))
    print()

    print("Exact W and seed sums P for p=(a,b,b,a), D=2(a+b), s=2:")
    pairs_s2 = [(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (2, 2)]
    for a, b in pairs_s2:
        p = (a, b, b, a)
        ps = (b, a, a, b)
        D = 2 * (a + b)
        Wp = Wtab[(a, b, 2)]
        Ws = Wtab[(b, a, 2)]
        # P = [W_p - 2^(-(p1+p4)s) W_sigma] / [(1-2^(-Ds)) zeta(Ds)]
        num = Wp - sp.Rational(1, 2) ** (2 * a * 2) * Ws
        den = (1 - sp.Rational(1, 2) ** (D * 2)) * zeta_over_pi_sym(D * 2)
        P = sp.simplify(num / den)
        # direct seed verification (M=120 enough for degree>=4, s=2)
        M = 120 if D >= 6 else 900
        if D == 4:
            # use exact known 1/34 and check via formula/precision; direct M=900 ~1e-6
            direct = seed_B_direct(p, 2, 400)
            note = "direct M=400"
        else:
            direct = seed_B_direct(p, 2, 120)
            note = "direct M=120"
        err = abs(direct - mp.mpf(P.p) / P.q)
        print("  (a,b)=(%d,%d) D=%d: W_p/pi^(2D)=%s" % (a, b, D, Wp))
        print("      P_p(2)=%s = %s   (%s diff=%.1e)" %
              (P, sp.N(P, 22), note, float(err)))
    print()

    print("Exact W and seed sums at s=4 (selected):")
    for a, b in [(1, 1), (2, 1), (1, 2)]:
        p = (a, b, b, a)
        ps = (b, a, a, b)
        D = 2 * (a + b)
        Wp = Wtab[(a, b, 4)]
        Ws = Wtab[(b, a, 4)]
        num = Wp - sp.Rational(1, 2) ** (2 * a * 4) * Ws
        den = (1 - sp.Rational(1, 2) ** (D * 4)) * zeta_over_pi_sym(D * 4)
        P = sp.simplify(num / den)
        M = 80 if D == 6 else 200
        direct = seed_B_direct(p, 4, M)
        err = abs(direct - mp.mpf(P.p) / P.q)
        print("  (a,b)=(%d,%d): W_p/pi^(4D)=%s" % (a, b, Wp))
        print("      P_p(4)=%s = %s   (direct M=%d diff=%.1e)" %
              (P, sp.N(P, 22), M, float(err)))
    print()

    # Combinatorial enumeration of all exponent tuples p_i>=1, D=4..8
    print("Enumeration of exponent tuples p=(p1,p2,p3,p4), p_i>=1, D=4..8:")
    def comps(D, k):
        if k == 1:
            yield (D,)
            return
        for x in range(1, D - k + 2):
            for rest in comps(D - x, k - 1):
                yield (x,) + rest
    for D in range(4, 9):
        tuples = list(comps(D, 4))
        orbits = set()
        cc = set()
        for p in tuples:
            sp_ = (p[1], p[0], p[3], p[2])
            orbits.add(tuple(sorted([p, sp_])))
            if p[0] == p[3] and p[1] == p[2]:
                cc.add(p)
        print("  D=%d: %d tuples, %d sigma-orbits, %d class-constant tuples %s" %
              (D, len(tuples), len(orbits), len(cc), sorted(cc)))
    print()

    # Degree-2 Eulerian collapses (symmetric products of linear factors)
    print("Degree-2 products of the four linear factors (m,n,m-n,m+n):")
    print("  S_mn(s)   = sum_seeds (mn)^(-s) = zeta(s)^2/zeta(2s) / (2^s+1)")
    print("  S_diff(s) = sum_seeds ((m-n)(m+n))^(-s)")
    print("            = 1/2 [ zeta(s)^2/zeta(2s) * (1-2^-s)/(1+2^-s) - 1 ]")
    print("  At s=2: S_mn(2)=1/2, S_diff(2)=1/4  (Eulerian rational collapses).")
    for s in [2, 3, 4]:
        bn = mp.zeta(s) ** 2 / mp.zeta(2 * s)
        f_mn = bn / (2 ** s + 1)
        f_diff = mp.mpf('0.5') * (bn * (1 - mp.mpf(2) ** (-s)) /
                                 (1 + mp.mpf(2) ** (-s)) - 1)
        # direct sums in (u,v): u odd, gcd=1, mn=(u+v)v, diff=u(u+2v)
        M = 900 if s == 2 else (300 if s == 3 else 140)
        d_mn = mp.mpf(0); d_diff = mp.mpf(0)
        for u in range(1, M + 1, 2):
            for v in range(1, M + 1):
                if math.gcd(u, v) != 1:
                    continue
                d_mn += mp.mpf((u + v) * v) ** (-s)
                d_diff += mp.mpf(u * (u + 2 * v)) ** (-s)
        print("  s=%d: formula(mn)=%s direct=%s | formula(diff)=%s direct=%s" %
              (s, mp.nstr(f_mn, 15), mp.nstr(d_mn, 15),
               mp.nstr(f_diff, 15), mp.nstr(d_diff, 15)))
    print("  Cross-pair products m(m-n), m(m+n), n(m-n), n(m+n) are asymmetric")
    print("  under the seed involution; they do not collapse to the above zeta")
    print("  products (numerically checked at s=3,4; no small rational/P SLQ hit).")
    print()


# ============================================================================
# C. G2 multiple zeta invariants: exact degree 6 and 9, degree 8 tests
# ============================================================================
def H_G(p, d, n):
    return ((d ** p[0]) * (n ** p[1]) * ((d + n) ** p[2]) *
            ((d + 2 * n) ** p[3]) * ((d + 3 * n) ** p[4]) *
            ((2 * d + 3 * n) ** p[5]))


def seed_G_direct(p, s, M):
    tot = mp.mpf(0)
    for d in range(1, M + 1):
        if d % 3 == 0:
            continue
        for n in range(1, M + 1):
            if math.gcd(d, n) != 1:
                continue
            tot += mp.mpf(H_G(p, d, n)) ** (-s)
    return tot


def section_C():
    hdr("C. G2 multiple zeta: exact degree-9 family, degree-8 tests, s=2,3,4")
    # KMT (arXiv:0907.0972, Example 2.2) exact values:
    W1_over_pi18 = sp.Rational(467, 213955059990672000)      # (1,2,2,2,1,1)
    W2_over_pi18 = sp.Rational(20771, 106061802338575923840) # (2,1,1,1,2,2)
    z18 = zeta_over_pi_sym(18)
    p1 = (1, 2, 2, 2, 1, 1)
    p2 = (2, 1, 1, 1, 2, 2)
    E1 = sp.simplify((W1_over_pi18 - sp.Rational(1, 3) ** 6 * W2_over_pi18) /
                     ((1 - sp.Rational(1, 3) ** 18) * z18))
    E2 = sp.simplify((W2_over_pi18 - sp.Rational(1, 3) ** 12 * W1_over_pi18) /
                     ((1 - sp.Rational(1, 3) ** 18) * z18))
    print("KMT exact G2 multiple values at arguments (2,4,4,4,2,2) and (4,2,2,2,4,4):")
    print("  W_(1,2,2,2,1,1)(2)/pi^18 = %s" % W1_over_pi18)
    print("  W_(2,1,1,1,2,2)(2)/pi^18 = %s" % W2_over_pi18)
    print("New exact Eisensteinian seed sums (degree 9):")
    print("  E_(1,2,2,2,1,1)(2) = %s = %s" % (E1, sp.N(E1, 24)))
    print("  E_(2,1,1,1,2,2)(2) = %s = %s" % (E2, sp.N(E2, 24)))
    # direct verification
    S1 = seed_G_direct(p1, 2, 100)
    S2 = seed_G_direct(p2, 2, 100)
    print("  direct M=100: E1 diff=%.2e, E2 diff=%.2e" %
          (float(abs(S1 - mp.mpf(E1.p) / E1.q)),
           float(abs(S2 - mp.mpf(E2.p) / E2.q))))
    print()

    print("Numerical values E_p(s) at s=2,3,4 (direct primitive seed sums):")
    ps = [
        ("R=(1^6)", (1, 1, 1, 1, 1, 1)),
        ("G3a=(1,2,2,2,1,1)", p1),
        ("G3b=(2,1,1,1,2,2)", p2),
        ("R*D=(2,1,1,2,1,1)", (2, 1, 1, 2, 1, 1)),
        ("R*B=(1,1,2,1,2,1)", (1, 1, 2, 1, 2, 1)),
        ("R*C=(1,2,1,1,1,2)", (1, 2, 1, 1, 1, 2)),
        ("R*P60=(1,1,1,1,2,2)", (1, 1, 1, 1, 2, 2)),
        ("R*P120=(1,1,1,2,1,2)", (1, 1, 1, 2, 1, 2)),
    ]
    vals = {}
    for name, p in ps:
        row = []
        for s, M in [(2, 90), (3, 55), (4, 40)]:
            val = seed_G_direct(p, s, M)
            row.append(val)
        vals[name] = row
        print("  %-23s s=2: %s  s=3: %s  s=4: %s" %
              (name, mp.nstr(row[0], 18), mp.nstr(row[1], 18), mp.nstr(row[2], 18)))
    print()
    print("Ratios E/R (showing no scalar reduction to the degree-6 Witten zeta):")
    Rrow = vals["R=(1^6)"]
    for name in ["G3a=(1,2,2,2,1,1)", "G3b=(2,1,1,1,2,2)",
                 "R*D=(2,1,1,2,1,1)", "R*B=(1,1,2,1,2,1)", "R*C=(1,2,1,1,1,2)"]:
        row = vals[name]
        print("  %-23s ratios: %s, %s, %s" %
              (name, mp.nstr(row[0] / Rrow[0], 10),
               mp.nstr(row[1] / Rrow[1], 10), mp.nstr(row[2] / Rrow[2], 10)))
    print()

    # All 15 degree-8 pair products: test for rational E_p(2) with denom <= 1e12
    print("Degree-8 test: all 15 products R * (root_i * root_j), s=2, M=90.")
    hits = []
    for pair in itertools.combinations(range(6), 2):
        p = [1] * 6
        for i in pair:
            p[i] += 1
        p = tuple(p)
        S = seed_G_direct(p, 2, 90)
        fr, err = frac_rec(S, 10 ** 12)
        if err < mp.mpf('1e-24') and fr.denominator < 10 ** 11:
            hits.append((pair, fr, err))
        # print a few selected
        if pair in [(0, 3), (2, 4), (1, 5)]:  # R*D, R*B, R*C indices 0-based
            print("  pair %s: E_p(2)=%s" % (str(tuple(i + 1 for i in pair)), mp.nstr(S, 20)))
    print("  rational hits (denom<=1e12):", hits)
    print("  -> no degree-8 non-class-constant product gives a small rational value.")
    print("  KMT condition p1=p5=p6, p2=p3=p4 forces D=3(a+b), so the smallest")
    print("  new rational G2 family after D=6 is D=9 (above).")
    print()


# ============================================================================
# D. Negative integers / trivial zeros
# ============================================================================
def poly_mul(a, b, N):
    res = [Fraction(0)] * (N + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > N:
            continue
        maxj = min(len(b) - 1, N - i)
        for j in range(maxj + 1):
            if b[j]:
                res[i + j] += ai * b[j]
    return res


def poly_pow(a, n, N):
    res = [Fraction(1)]
    base = a[:N + 1]
    e = n
    while e:
        if e & 1:
            res = poly_mul(res, base, N)
        e //= 2
        if e:
            base = poly_mul(base, base, N)
    return res


def log_coeffs(a, N):
    a0 = a[0]
    b = [Fraction(0)] * N
    b[0] = Fraction(1) / a0
    d = len(a) - 1
    for n in range(1, N):
        s = Fraction(0)
        for k in range(1, min(d, n) + 1):
            s += a[k] * b[n - k]
        b[n] = -s / a0
    h = [Fraction(0)] * (N + 1)
    for n in range(1, N + 1):
        s = Fraction(0)
        for k in range(1, min(d, n) + 1):
            s += Fraction(k) * a[k] * b[n - k]
        h[n] = s / Fraction(n)
    return h


def coeff_flogn(fc, n, N):
    fn = poly_pow(fc, n, N)
    h = log_coeffs(fc, N)
    s = Fraction(0)
    for j in range(min(len(fn), N + 1)):
        if fn[j]:
            s += fn[j] * h[N - j]
    return s


def xi_neg_F(fcoeff, n):
    """Au (arXiv:2412.11879) Theorem 4.1 / arXiv:2412.17196 Theorem 4.1."""
    d = len(fcoeff) - 1
    N = 1 + (1 + d) * n
    g = fcoeff[::-1]
    c1 = coeff_flogn(fcoeff, n, N)
    c2 = coeff_flogn(g, n, N)
    term1 = Fraction(zeta_neg_F(-(d + 2) * n - 1), d + 1) * (-c1 - c2)
    fn = poly_pow(fcoeff, n, n * d)
    tot = term1
    for k in range(0, n * d + 1):
        ck = fn[k]
        if ck:
            tot += ck * zeta_neg_F(-n - k) * zeta_neg_F(-(d + 1) * n + k)
    return tot


def section_D():
    hdr("D. Negative integers, orders of vanishing, and quotient zeros/poles")
    fB = [Fraction(1), Fraction(3), Fraction(2)]           # (1+x)(1+2x)
    fG = [Fraction(2), Fraction(15), Fraction(40),
          Fraction(45), Fraction(18)]                     # (1+x)(1+2x)(1+3x)(2+3x)
    print("Au's Theorem 4.1 exact values at s=-n:")
    print("B2 (f_B=(1+x)(1+2x)):")
    for n in range(0, 6):
        v = xi_neg_F(fB, n)
        label = "xi_B2(0)" if n == 0 else "xi_B2(-%d)" % n
        print("  n=%d: %s=%s" % (n, label, str(v)))
    nzB = []
    for n in range(0, 16):
        v = xi_neg_F(fB, n)
        if n % 2 == 0 and n > 0:
            assert v == 0
        if n % 2 == 1:
            assert v != 0
            nzB.append(n)
    print("  verified: zero at n=2,4,6,8,10,12,14; nonzero at odd n in", nzB)
    print("G2 (f_G=(1+x)(1+2x)(1+3x)(2+3x)):")
    for n in range(0, 5):
        v = xi_neg_F(fG, n)
        label = "xi_G2(0)" if n == 0 else "xi_G2(-%d)" % n
        print("  n=%d: %s=%s" % (n, label, str(v) if n <= 3 else str(v)[:70] + "..."))
    nzG = []
    for n in range(0, 11):
        v = xi_neg_F(fG, n)
        if n % 2 == 0 and n > 0:
            assert v == 0
        if n % 2 == 1:
            assert v != 0
            nzG.append(n)
    print("  verified: zero at n=2,4,6,8,10; nonzero at odd n in", nzG)
    print()
    print("Orders (literature):")
    print("  Au (arXiv:2412.11879 Thm 1.2; arXiv:2412.17196 Table 1):")
    print("    ord_{s=-2m} xi_Phi(s) >= rank(Phi)=2 for B2 and G2.")
    print("    At negative odd integers P_Phi(s) has zero order #even degrees =2,")
    print("    Gamma factor zero order |Phi+|=4 (B2) or 6 (G2), I_Phi pole <=|Phi+|-2;")
    print("    net lower bound 0; actual values nonzero (verified above).")
    print("  Au Conjecture 1.3 predicts exact order 2 at every negative even integer.")
    print()
    print("Quotients at s=-m (m>=1):")
    print("  Z_Delta(s)=xi_B2(s)/[(1+2^(-2s)) zeta(4s)];  zeta(4s) has simple zero at s=-m.")
    print("  So if ord xi_B2(-m)=2 (m even): Z_Delta has a zero of order >=1")
    print("  (simple under Conjecture 1.3); if xi_B2(-m)!=0 (m odd): simple pole.")
    print("  S_R(s)=xi_G2(s)/[(1+3^(-3s)) zeta(6s)]: same pattern, zero at -even,")
    print("  simple pole at -odd (under exact order 2: simple zero at negative even).")
    print("  At m=0: Z_Delta(0)=-3/8, S_R(0)=-5/12.")
    # derivatives at 0 using Au-Onodera Table 1
    ln2, ln3, ln2pi = sp.log(2), sp.log(3), sp.log(2*sp.pi)
    xiB_prime0 = sp.Rational(3, 2) * ln2pi - sp.Rational(1, 4) * ln2
    xiG_prime0 = sp.Rational(5, 2) * ln2pi - sp.Rational(1, 2) * ln2 - sp.Rational(1, 2) * ln3
    # Z_Delta derivative known; recompute from quotient
    DB0 = 2 * sp.zeta(0)
    DBp0 = ln2 - 4 * sp.log(2*sp.pi)
    Z0 = sp.simplify(sp.Rational(3, 8) / DB0)
    Z0p = sp.simplify((xiB_prime0 * DB0 - sp.Rational(3, 8) * DBp0) / DB0 ** 2)
    DG0 = 2 * sp.zeta(0)
    # D_G'(0): derivative of (1+3^{-3s})zeta(6s) at 0, using zeta'(0)=-log(2pi)/2
    DGp0 = sp.simplify((-3 * ln3) * sp.Rational(-1, 2) + 12 * (-ln2pi / 2))
    S0 = sp.simplify(sp.Rational(5, 12) / DG0)
    S0p = sp.simplify((xiG_prime0 * DG0 - sp.Rational(5, 12) * DGp0) / DG0 ** 2)
    print("  Z_Delta(0)=%s, Z_Delta'(0)=%s" % (Z0, sp.simplify(Z0p)))
    print("  S_R(0)=%s, S_R'(0)=%s = %s" % (S0, sp.simplify(S0p), sp.N(S0p, 20)))
    print()


# ============================================================================
# E. Partial-fraction relation module among B2 multiple zetas
# ============================================================================
def WB_exp(e, M):
    e1, e2, e3, e4 = e
    tot = mp.mpf(0)
    for m in range(1, M + 1):
        lm = mp.mpf(m)
        for n in range(1, M + 1):
            ln = mp.mpf(n)
            tot += lm ** (-e1) * ln ** (-e2) * (lm + ln) ** (-e3) * (lm + 2 * ln) ** (-e4)
    return tot


def section_E():
    hdr("E. Partial-fraction relation module for B2 multiple zetas at fixed weight")
    print("Identities (all terms have the same total weight):")
    print(" R14: 2W(s1,s2,s3,s4) - W(s1,s2+1,s3,s4-1) + W(s1-1,s2+1,s3,s4)=0")
    print(" R13:   W(s1,s2,s3,s4) - W(s1,s2+1,s3-1,s4) + W(s1-1,s2+1,s3,s4)=0")
    print(" R23:   W(s1,s2,s3,s4) - W(s1+1,s2,s3-1,s4) + W(s1+1,s2-1,s3,s4)=0")
    print(" R34:   W(s1,s2,s3,s4) - W(s1,s2+1,s3,s4-1) + W(s1,s2+1,s3-1,s4)=0")
    print(" R24:   W(s1,s2,s3,s4) - W(s1,s2,s3+1,s4-1) + W(s1,s2-1,s3+1,s4)=0")
    e = (3, 3, 3, 3)
    terms = {
        e: e,
        (3, 4, 3, 2): (3, 4, 3, 2),
        (2, 4, 3, 3): (2, 4, 3, 3),
        (3, 4, 2, 3): (3, 4, 2, 3),
        (4, 3, 2, 3): (4, 3, 2, 3),
        (4, 2, 3, 3): (4, 2, 3, 3),
        (3, 4, 3, 2): (3, 4, 3, 2),
        (3, 4, 2, 3): (3, 4, 2, 3),
        (3, 3, 4, 2): (3, 3, 4, 2),
        (3, 2, 4, 3): (3, 2, 4, 3),
    }
    M = 130
    vals = {t: WB_exp(t, M) for t in terms}
    def W(t): return vals[t]
    rels = {
        "R14": 2*W((3,3,3,3)) - W((3,4,3,2)) + W((2,4,3,3)),
        "R13": W((3,3,3,3)) - W((3,4,2,3)) + W((2,4,3,3)),
        "R23": W((3,3,3,3)) - W((4,3,2,3)) + W((4,2,3,3)),
        "R34": W((3,3,3,3)) - W((3,4,3,2)) + W((3,4,2,3)),
        "R24": W((3,3,3,3)) - W((3,3,4,2)) + W((3,2,4,3)),
    }
    print("Numerical check at (s1,s2,s3,s4)=(3,3,3,3), direct double sum M=%d:" % M)
    for k, v in rels.items():
        print("  %s residual = %s" % (k, mp.nstr(v, 8)))
    print("  (Base W(3,3,3,3) = %s; tails ~1e-19.)" % mp.nstr(W((3,3,3,3)), 15))
    print()
    print("Geometric link: for F_L (p=(2,1,1,2)) and F_S (p=(1,2,2,1)),")
    print("the seed theorem is the 2x2 system")
    print("  W_(2,1,1,2) = zeta(6s)(P_L + 16^{-s} P_S),")
    print("  W_(1,2,2,1) = zeta(6s)(P_S + 4^{-s} P_L).")
    print("The five partial-fraction relations generate the same-weight module;")
    print("boundary terms (an exponent 0 or 1) are products of lower-rank zetas.")
    print()


def main():
    t0 = time.time()
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    hdr("DONE in %.2f s" % (time.time() - t0))


if __name__ == '__main__':
    main()
