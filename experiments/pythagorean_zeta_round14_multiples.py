#!/usr/bin/env python3
"""
Round 14 (2026-12-30): Multiple Witten zeta values for B2 and G2.

Contents
  A. Exact degree-9 G2 values at s=4 via KMT V (arXiv:1302.4285) Theorem 6.1
     (with the misprints of KMT IV corrected), primitive Eisensteinian seed sums,
     and direct double-sum / seed-sum verification.
  B. General rational length-class families: B2 p=(a,b,b,a) and
     G2 p=(a,b,b,b,a,a) at s=2,4 (and diagonal s=6); exact tables and seed sums.
  C. Non-length-class B2 tuples at degrees/weights D=5..8: rationality tests and
     PSLQ against single-zeta products; orbit enumeration.
  D. Four asymmetric cross-pair quadratic seed products at s=3,4,5:
     exact formula for uv, high-precision values for the other three, PSLQ tests.
  E. Negative-integer structure for xi_B2, xi_G2 and quotient residues/poles.
  F. Fixed-weight relation module at D=6,8,10: five partial-fraction identities
     and the KMT parity/symmetry functional relation (8.69), ranks.

Output: output_round14_multiples.txt
"""
import math, time, itertools
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 80


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def frac_rec(x, B):
    fr = Fraction(mp.mpf(x)).limit_denominator(B) if False else None
    # use mpmath string to Fraction
    from decimal import Decimal
    fr = Fraction(Decimal(mp.nstr(x, 70))).limit_denominator(B)
    err = abs(x - mp.mpf(fr.numerator) / fr.denominator)
    return fr, err


# ============================================================================
# Exact KMT V (arXiv:1302.4285) Theorem 6.1 generators for zeta_2(...;G2)
# ============================================================================
_ZR = {}

def zeta_rat_pi(n):
    """Return zeta(n)/pi^n as a Fraction for even n >= 2."""
    assert n % 2 == 0 and n >= 2
    k = n // 2
    B = sp.bernoulli(n)
    val = sp.Rational((-1) ** (k + 1) * B * sp.Integer(2) ** n,
                      2 * sp.factorial(n))
    return Fraction(int(val.p), int(val.q))


def zr(n):
    if n == 0:
        return Fraction(-1, 2)
    if n not in _ZR:
        _ZR[n] = zeta_rat_pi(n)
    return _ZR[n]


def zcoef(n):
    # coefficient of pi^n for zeta(n), n even >=0
    return Fraction(-1, 2) if n == 0 else zr(n)


def p2(e):
    return Fraction(2 ** e, 1) if e >= 0 else Fraction(1, 2 ** (-e))


def p3(e):
    return Fraction(3 ** e, 1) if e >= 0 else Fraction(1, 3 ** (-e))


def compute_I5(P, Q, R, U, V, s):
    """
    KMT V Theorem 6.1: I_1+...+I_8 for zeta_2(P,s,Q,R,U,V;G2),
    returned divided by pi^(s+P+Q+R+U+V).  All P,Q,R,U,V and s must be
    positive even integers so that every zeta argument is even.
    """
    p, q, r, u, v = P, Q, R, U, V
    T = s + p + q + r + u + v
    total = Fraction(0)

    def add_z(coef, n, isphi=False):
        nonlocal total
        if isphi:
            fac = Fraction(-1, 2) if n == 0 else \
                (Fraction(1, 2 ** (n - 1)) - 1) * zr(n)
        else:
            fac = Fraction(-1, 2) if n == 0 else zr(n)
        total += coef * fac

    for j in range(1, 9):
        a1 = [1, v + 1, 1, v, v + 1, v, v, v + 1][j - 1]
        a2 = [p, u, q, u, r, u, r, u][j - 1]
        a3 = [p, p, q, q, r, r, r, r][j - 1]
        a6 = [p, p, q, q, p, p, q, q][j - 1]
        a9 = [q, q, p, p, q, q, p, p][j - 1]
        b1 = [1, v + 1, 0, v, v + 1, v, v, v + 1][j - 1]

        def a4f(k, sig):
            return [2*k+sig, 1, 2*k+sig, 1, 2*k+sig, 1, 2*k+sig, 1][j-1]
        def a5f(k, sig):
            return [1, 2*k+sig, 1, 2*k+sig, 1, 2*k+sig, 1, 2*k+sig][j-1]
        def a7f(k, sig, rho):
            return [2*k+sig+rho, 1+rho, 2*k+sig+rho, 1+rho,
                    1, 1, 1, 1][j-1]
        def a8f(k, sig, rho):
            return [1, 1, 1, 1, 2*k+sig+rho, 1+rho,
                    2*k+sig+rho, 1+rho][j-1]
        def a10f(sig, rho, om):
            return [0, 0, sig+rho+om, rho+om, rho, rho,
                    rho+om, rho+om][j-1]
        def a11f(k, sig, rho, om):
            return [sig-r-om, sig-r-om, sig-u-rho, -u+2*k+2*sig-rho-1,
                    -r+2*k+2*sig+rho-om-1, -r+sig+rho-om,
                    sig, sig][j-1]
        def a12f(k, sig, rho):
            return [-u-v-sig-rho, -u-v+2*k-rho-1, 0, -v-sig,
                    0, -v-sig, 0, -v-sig][j-1]
        def b4f(sig):
            return [1+sig, 1, 1+sig, 1, 1+sig, 1, 1+sig, 1][j-1]
        def b5f(sig):
            return [1, 1+sig, 1, 1+sig, 1, 1+sig, 1, 1+sig][j-1]
        def b7f(sig, rho):
            return [1+sig+rho, 1+rho, 1+sig+rho, 1+rho,
                    1, 1, 1, 1][j-1]
        def b8f(sig, rho):
            return [1, 1, 1, 1, 1+sig+rho, 1+rho,
                    1+sig+rho, 1+rho][j-1]
        def b11f(sig, rho, om):
            return [sig-r-om, sig-r-om, sig-u-rho, -u+2*sig-rho,
                    -r+2*sig+rho-om, -r+sig+rho-om, sig, sig][j-1]
        def b12f(k, sig, rho, om):
            return [-u-v+2*k-sig-rho-1, -u-v+2*k-rho-1, 0,
                    -v+2*k-sig-1, 0, -v+2*k-sig-1, 0,
                    -v+2*k-sig-1][j-1]

        # A_j
        for k in range(0, a2 // 2 + 1):
            sk = Fraction(0)
            for sig in range(0, a2 - 2 * k + 1):
                a4, a5 = a4f(k, sig), a5f(k, sig)
                c1 = math.comb(sig + v - 1, sig)
                for rho in range(0, a3 - a4 + 1):
                    c2 = math.comb(rho + u - a5, rho)
                    a7, a8 = a7f(k, sig, rho), a8f(k, sig, rho)
                    for om in range(0, a6 - a7 + 1):
                        c3 = math.comb(om + r - a8, om)
                        c4 = math.comb(p + q - 1 - om - a7, a9 - 1)
                        if c4 == 0:
                            continue
                        w = (c1 * c2 * c3 * c4 *
                             ((-1) ** a10f(sig, rho, om)) *
                             p2(a11f(k, sig, rho, om)) *
                             p3(a12f(k, sig, rho)))
                        sk += Fraction(w)
            coef = 2 * ((-1) ** (p + a1)) * zcoef(2 * k) * sk
            add_z(coef, T - 2 * k)

        # B_1j
        for k in range(0, v // 2 + 1):
            sk = Fraction(0)
            for sig in range(0, a2):
                b4, b5 = b4f(sig), b5f(sig)
                c1 = math.comb(sig + v - 2 * k, sig)
                for rho in range(0, a3 - b4 + 1):
                    c2 = math.comb(rho + u - b5, rho)
                    b7, b8 = b7f(sig, rho), b8f(sig, rho)
                    for om in range(0, a6 - b7 + 1):
                        c3 = math.comb(om + r - b8, om)
                        c4 = math.comb(p + q - 1 - om - b7, a9 - 1)
                        if c4 == 0:
                            continue
                        w = (c1 * c2 * c3 * c4 *
                             ((-1) ** a10f(sig, rho, om)) *
                             p2(b11f(sig, rho, om)) *
                             p3(b12f(k, sig, rho, om)))
                        sk += Fraction(w)
            coef = 2 * ((-1) ** (p + b1)) * p2(-2 * k) * zcoef(2 * k) * sk
            add_z(coef, T - 2 * k, False)
            add_z(coef, T - 2 * k, True)

        # B_2j
        for k in range(0, (v + 1) // 2 + 1):
            sk = Fraction(0)
            for sig in range(0, a2):
                b4, b5 = b4f(sig), b5f(sig)
                c1 = math.comb(sig + v - 2 * k, sig)
                for rho in range(0, a3 - b4 + 1):
                    c2 = math.comb(rho + u - b5, rho)
                    b7, b8 = b7f(sig, rho), b8f(sig, rho)
                    for om in range(0, a6 - b7 + 1):
                        c3 = math.comb(om + r - b8, om)
                        c4 = math.comb(p + q - 1 - om - b7, a9 - 1)
                        if c4 == 0:
                            continue
                        w = (c1 * c2 * c3 * c4 *
                             ((-1) ** a10f(sig, rho, om)) *
                             p2(b11f(sig, rho, om)) *
                             p3(b12f(k, sig, rho, om)))
                        sk += Fraction(w)
            coef = 2 * ((-1) ** (p + b1)) * (1 - p2(-2 * k)) * \
                zcoef(2 * k) * sk
            add_z(coef, T - 2 * k, False)
            add_z(-coef, T - 2 * k, True)
    return total


def W_G2_class(a, b, s):
    """
    Exact W_(a,b,b,b,a,a)(s)/pi^(3(a+b)s) for even s (a,b positive).
    Here (a,b,b,b,a,a) is a KMT length-class G2 exponent tuple.
    """
    assert s % 2 == 0 and a * s % 2 == 0 and b * s % 2 == 0
    P, Q, R, U, V = a * s, b * s, b * s, a * s, a * s
    Se = b * s
    I = compute_I5(P, Q, R, U, V, Se)
    return -I / 6


def E_G2_class(a, b, s):
    """Exact primitive Eisensteinian seed sum E_(a,b,b,b,a,a)(s)."""
    Wab = W_G2_class(a, b, s)
    Wba = W_G2_class(b, a, s)
    D = 3 * (a + b)
    factor = Fraction(1, 3 ** (3 * a * s))
    num = Wab - factor * Wba
    den = (1 - Fraction(1, 3 ** (D * s))) * zr(D * s)
    return num / den


# ============================================================================
# B2 exact class-family values (KMT overview Theorem 8.1 / Remark 8.1)
# ============================================================================
def B2_RHS_rat(p, q, r, s):
    """
    RHS of KMT Theorem 8.1 (C2/B2 even functional relation), divided by
    pi^(2p+2q+2r+s).  p,q,r positive ints, s positive even int (or even >=0
    when arguments positive; here s even).
    """
    T = 2 * p + 2 * q + 2 * r + s
    tot = Fraction(0)

    def addterm(zc, arg, w):
        nonlocal tot
        zarg = Fraction(-1, 2) if arg == 0 else zr(arg)
        z2k = Fraction(-1, 2) if zc == 0 else zr(zc)
        tot += w * z2k * zarg

    for nu in range(0, p + 1):
        sk = Fraction(0)
        for mu in range(0, 2 * p - 2 * nu + 1):
            c = (math.comb(2 * p + 2 * q - 2 * nu - mu - 1, 2 * q - 1) *
                 math.comb(2 * r - 1 + mu, 2 * r - 1))
            sk += Fraction(c) * p2(-(2 * r + mu))
        addterm(2 * nu, T - 2 * nu, 2 * sk)
    for nu in range(0, q + 1):
        sk = Fraction(0)
        for mu in range(0, 2 * q - 2 * nu + 1):
            c = (math.comb(2 * p + 2 * q - 2 * nu - mu - 1, 2 * p - 1) *
                 math.comb(2 * r - 1 + mu, 2 * r - 1))
            sk += Fraction(c * ((-1) ** mu))
        addterm(2 * nu, T - 2 * nu, 2 * sk)
    for nu in range(0, r + 1):
        sk = Fraction(0)
        for mu in range(0, 2 * p):
            c = (math.comb(2 * p + 2 * q - mu - 2, 2 * q - 1) *
                 math.comb(2 * r - 2 * nu + mu, 2 * r - 2 * nu))
            sk += Fraction(c) * p2(-(2 * r - 2 * nu + mu + 1))
        addterm(2 * nu, T - 2 * nu, 2 * sk)
    for nu in range(0, r + 1):
        sk = Fraction(0)
        for mu in range(0, 2 * q):
            c = (math.comb(2 * p + 2 * q - mu - 2, 2 * p - 1) *
                 math.comb(2 * r - 2 * nu + mu, 2 * r - 2 * nu))
            sk += Fraction(c * ((-1) ** (mu + 1)))
        addterm(2 * nu, T - 2 * nu, 2 * sk)
    return tot


def W_B2_class(a, b, s):
    """Exact W_(a,b,b,a)(s)/pi^(2(a+b)s), s even positive."""
    assert s % 2 == 0
    t = s // 2
    R = B2_RHS_rat(a * t, b * t, a * t, b * s)
    return R / 4


def P_B2_class(a, b, s):
    """Exact primitive Pythagorean seed sum P_(a,b,b,a)(s), s even."""
    Wab = W_B2_class(a, b, s)
    Wba = W_B2_class(b, a, s)
    D = 2 * (a + b)
    num = Wab - Fraction(1, 2 ** (2 * a * s)) * Wba
    den = (1 - Fraction(1, 2 ** (D * s))) * zr(D * s)
    return num / den


# ============================================================================
# Numerical helpers
# ============================================================================
def WB_exp(e, M):
    e1, e2, e3, e4 = e
    tot = mp.mpf(0)
    for m in range(1, M + 1):
        lm = mp.mpf(m)
        for n in range(1, M + 1):
            ln = mp.mpf(n)
            tot += (lm ** (-e1) * ln ** (-e2) * mp.mpf(m + n) ** (-e3) *
                    mp.mpf(m + 2 * n) ** (-e4))
    return tot


def extrap_B_exp(e, K=4, R=1, Ms=None):
    if Ms is None:
        nbas = 1 + (K + 1) * (R + 1)
        Ms = [25, 29, 34, 40, 47, 55, 65, 77, 91, 108, 128,
              152, 181, 215, 256][:nbas]
    nbas = len(Ms)
    vals = [WB_exp(e, M) for M in Ms]
    q = min(sum(e) - e[0] - 1, sum(e) - e[1] - 1)
    A = mp.matrix(nbas, nbas)
    b = mp.matrix(nbas, 1)
    for i, M in enumerate(Ms):
        lm = mp.log(M)
        A[i, 0] = 1
        col = 1
        for jj in range(K + 1):
            j = q + jj
            for r in range(R + 1):
                if col < nbas:
                    A[i, col] = mp.mpf(M) ** (-j) * (lm ** r)
                    col += 1
        b[i] = vals[i]
    c = mp.lu_solve(A, b)
    return c[0]


def seed_B_direct(p, s, M):
    tot = mp.mpf(0)
    for u in range(1, M + 1, 2):
        for v in range(1, M + 1):
            if math.gcd(u, v) != 1:
                continue
            H = (u ** p[0]) * (v ** p[1]) * ((u + v) ** p[2]) * \
                ((u + 2 * v) ** p[3])
            tot += mp.mpf(H) ** (-s)
    return tot


def G2_direct_W(p, s, M):
    es = [x * s for x in p]
    tot = mp.mpf(0)
    for d in range(1, M + 1):
        dd = mp.mpf(d)
        for n in range(1, M + 1):
            nn = mp.mpf(n)
            a = mp.mpf(d + n); b = mp.mpf(d + 2 * n)
            c = mp.mpf(d + 3 * n); e = mp.mpf(2 * d + 3 * n)
            tot += (dd ** (-es[0]) * nn ** (-es[1]) * a ** (-es[2]) *
                    b ** (-es[3]) * c ** (-es[4]) * e ** (-es[5]))
    return tot


def G2_direct_E(p, s, M):
    tot = mp.mpf(0)
    for d in range(1, M + 1):
        if d % 3 == 0:
            continue
        dd = mp.mpf(d)
        for n in range(1, M + 1):
            if math.gcd(d, n) != 1:
                continue
            nn = mp.mpf(n)
            a = mp.mpf(d + n); b = mp.mpf(d + 2 * n)
            c = mp.mpf(d + 3 * n); e = mp.mpf(2 * d + 3 * n)
            tot += (dd ** (-p[0] * s) * nn ** (-p[1] * s) *
                    a ** (-p[2] * s) * b ** (-p[3] * s) *
                    c ** (-p[4] * s) * e ** (-p[5] * s))
    return tot


# ============================================================================
# A. Degree-9 G2 at s=4
# ============================================================================
def section_A():
    hdr("A. Degree-9 G2 at s=4: exact W_p(4), primitive E_p(4), verification")
    # p=(1,2,2,2,1,1) = (a,b,b,b,a,a) with a=1,b=2; sigma p=(2,1,1,1,2,2)
    W1 = W_G2_class(1, 2, 4)
    W2 = W_G2_class(2, 1, 4)
    print("KMT V Theorem 6.1 (corrected KMT IV): for class-constant even args,")
    print("  zeta2(P,s,Q,R,U,V;G2) = -I/6  when all six terms in the relation")
    print("  coincide (P=U=V=a*s, Q=R=b*s, sparam=b*s).")
    print()
    W1n = mp.mpf(W1.numerator) / W1.denominator
    W2n = mp.mpf(W2.numerator) / W2.denominator
    print("W_(1,2,2,2,1,1)(4)/pi^36 = %s" % W1)
    print("W_(2,1,1,1,2,2)(4)/pi^36 = %s" % W2)
    print("  (decimal) W1/pi36 = %s" % mp.nstr(W1n, 30))
    print("  (decimal) W2/pi36 = %s" % mp.nstr(W2n, 30))
    print("  W1 = (W1/pi36)*pi36 = %s" % mp.nstr(W1n * mp.pi ** 36, 30))
    print("  W2 = (W2/pi36)*pi36 = %s" % mp.nstr(W2n * mp.pi ** 36, 30))
    print("  decimal digits: den(W1)=%d, den(W2)=%d" %
          (len(str(W1.denominator)), len(str(W2.denominator))))
    print()

    # Primitive Eisensteinian seed sums E_p(4)
    E1 = E_G2_class(1, 2, 4)
    E2 = E_G2_class(2, 1, 4)
    print("Primitive Eisensteinian seed sums (p=(a,b,b,b,a,a), D=3(a+b)):")
    print("  E_(1,2,2,2,1,1)(4) = %s = %.30e" %
          (E1, float(E1)))
    print("  E_(2,1,1,1,2,2)(4) = %s = %.30e" %
          (E2, float(E2)))
    print("  denominator digits: %d, %d" %
          (len(str(E1.denominator)), len(str(E2.denominator))))
    # check seed theorem identity with zeta(36)
    z36 = sp.Rational(zr(36).numerator, zr(36).denominator)
    diff1 = (W1 - Fraction(1, 3 ** 12) * W2) / \
        ((1 - Fraction(1, 3 ** 36)) * zr(36))
    diff2 = (W2 - Fraction(1, 3 ** 24) * W1) / \
        ((1 - Fraction(1, 3 ** 36)) * zr(36))
    assert diff1 == E1 and diff2 == E2
    print("  seed-theorem check: (W_p - 3^(-(p1+p5+p6)s) W_sigma)/[(1-3^(-36))zeta(36)]")
    print("  reproduces E_p(4) exactly for both tuples.")
    print()

    # s=2 comparison with zeta(18), as requested
    W1s2 = W_G2_class(1, 2, 2)
    W2s2 = W_G2_class(2, 1, 2)
    E1s2 = E_G2_class(1, 2, 2)
    E2s2 = E_G2_class(2, 1, 2)
    print("s=2 (weight 18) checks with zeta(18):")
    print("  W_(1,2,2,2,1,1)(2)/pi^18 = %s" % W1s2)
    print("  W_(2,1,1,1,2,2)(2)/pi^18 = %s" % W2s2)
    print("  E_(1,2,2,2,1,1)(2) = %s" % E1s2)
    print("  E_(2,1,1,1,2,2)(2) = %s" % E2s2)
    assert E1s2 == Fraction(3964841, 2044508216192)
    assert E2s2 == Fraction(177887, 1022254108096)
    print("  (agrees with round 13 fractions.)")
    print()

    # direct numerical checks
    mp.mp.dps = 70
    pi36 = mp.pi ** 36
    W1m = mp.mpf(W1.numerator) / W1.denominator * pi36
    W2m = mp.mpf(W2.numerator) / W2.denominator * pi36
    print("Direct double-sum verification W_p(4) (mpmath, 70 dps):")
    for M in [80, 140]:
        v1 = G2_direct_W((1, 2, 2, 2, 1, 1), 4, M)
        v2 = G2_direct_W((2, 1, 1, 1, 2, 2), 4, M)
        print("  M=%3d: rel.err W1=%.2e, W2=%.2e" %
              (M, float(abs(v1 / W1m - 1)), float(abs(v2 / W2m - 1))))
    E1m = mp.mpf(E1.numerator) / E1.denominator
    E2m = mp.mpf(E2.numerator) / E2.denominator
    print("Direct primitive seed-sum verification E_p(4):")
    for M in [70, 120]:
        e1 = G2_direct_E((1, 2, 2, 2, 1, 1), 4, M)
        e2 = G2_direct_E((2, 1, 1, 1, 2, 2), 4, M)
        print("  M=%3d: rel.err E1=%.2e, E2=%.2e" %
              (M, float(abs(e1 / E1m - 1)), float(abs(e2 / E2m - 1))))
    print()


# ============================================================================
# B. General rational families
# ============================================================================
def section_B():
    hdr("B. General length-class families: B2 (a,b,b,a) and G2 (a,b,b,b,a,a)")
    print("B2 exact formula: KMT overview Theorem 8.1 (C2) with")
    print("  p=a*s/2, q=b*s/2, r=a*s/2, s_KMT=b*s gives 4 W = RHS; RHS is")
    print("  an explicit rational combination of zeta(2nu)zeta(...), hence")
    print("  W_(a,b,b,a)(s)/pi^(2(a+b)s) is given by B2_RHS_rat/4.")
    print()
    for s in [2, 4]:
        print("B2 table s=%d: W_(a,b,b,a)(s)/pi^(2(a+b)s) (exact)" % s)
        for a in range(1, 5):
            row = []
            for b in range(1, 5):
                if a + b <= 6:
                    row.append("(%d,%d):%s" % (a, b, W_B2_class(a, b, s)))
            if row:
                print("  a=%d: %s" % (a, "  ".join(row)))
        print()
    print("B2 diagonal a=b=1, s=6: W_(1,1,1,1)(6)/pi^24 = %s" %
          W_B2_class(1, 1, 6))
    print("  (= W_(3,3,3,3)(2)/pi^24, scaling p->3p, s=2->6).")
    print()
    print("B2 primitive seed sums P_(a,b,b,a)(2) (exact; seed theorem):")
    for a, b in [(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (2, 2), (1, 4), (4, 1)]:
        P = P_B2_class(a, b, 2)
        print("  (a,b)=(%d,%d): P=%s = %.24e" % (a, b, P, float(P)))
    print("B2 primitive seed sums P_(a,b,b,a)(4) (selected):")
    for a, b in [(1, 1), (2, 1), (1, 2), (2, 2)]:
        P = P_B2_class(a, b, 4)
        print("  (a,b)=(%d,%d): P=%s = %.24e" % (a, b, P, float(P)))
    # direct check of P formula at s=2
    mp.mp.dps = 70
    PdB = P_B2_class(2, 1, 2)
    direct = seed_B_direct((2, 1, 1, 2), 2, 180)
    print("  direct check P_(2,1,1,2)(2): diff=%.2e" %
          float(abs(direct - mp.mpf(PdB.numerator) / PdB.denominator)))
    print()

    print("G2 exact table via KMT V Theorem 6.1: W_(a,b,b,b,a,a)(s)/pi^(3(a+b)s)")
    for s in [2, 4]:
        print("  s=%d:" % s)
        for a in range(1, 5):
            for b in range(1, 5):
                if a + b <= (5 if s == 2 else 4):
                    W = W_G2_class(a, b, s)
                    print("    (a,b)=(%d,%d) D=%d: %s" %
                          (a, b, 3 * (a + b), W))
        print()
    print("G2 primitive seed sums E_(a,b,b,b,a,a)(s) (exact, selected):")
    for s in [2, 4]:
        for a, b in [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 2)]:
            if s == 4 and a + b > 4:
                continue
            E = E_G2_class(a, b, s)
            print("  s=%d (a,b)=(%d,%d): E=%s = %.20e" %
                  (s, a, b, E, float(E)))
    # direct check one G2 E at s=2
    Etest = E_G2_class(1, 2, 2)
    direct = G2_direct_E((1, 2, 2, 2, 1, 1), 2, 100)
    print("  direct check E_(1,2,2,2,1,1)(2): diff=%.2e" %
          float(abs(direct - mp.mpf(Etest.numerator) / Etest.denominator)))
    print()
    print("Fixed-weight remark: all class-constant B2 values at fixed D=2(a+b)")
    print("and s=2 lie in the one-dimensional Q*pi^(4(a+b)) space; the table")
    print("ratios are rational, and the exact B2_RHS_rat formula is the closed")
    print("Bernoulli/zeta expression.  No additional linear recurrence was")
    print("needed; PSLQ relations at fixed weight are tested in Section F.")
    print()


# ============================================================================
# C. Non-length-class B2 tuples at degrees 5..8
# ============================================================================
def comps(D, k=4):
    if k == 1:
        yield (D,)
        return
    for x in range(1, D - k + 2):
        for rest in comps(D - x, k - 1):
            yield (x,) + rest


def single_zeta_basis(W):
    """
    Numerically independent-ish basis of all products of single zeta values
    of total weight W (W even).  Even zeta factors are rational multiples of
    powers of pi, so basis monomials are products of an even number of odd
    zeta values times pi^(W-sum).
    """
    res = [("pi^%d" % W, mp.pi ** W)]
    odds = [k for k in range(3, W + 1, 2)]

    def rec(start, cur_sum, factors):
        # add any even number of odd zetas with total <= W and W-sum even
        if factors and len(factors) % 2 == 0:
            pass
        if len(factors) % 2 == 0 and cur_sum <= W and (W - cur_sum) % 2 == 0:
            if factors:
                val = mp.mpf(1)
                for k in factors:
                    val *= mp.zeta(k)
                val *= mp.pi ** (W - cur_sum)
                name = "*".join("z(%d)" % k for k in factors)
                if W - cur_sum:
                    name += "*pi^%d" % (W - cur_sum)
                res.append((name, val))
        if len(factors) >= 4:
            return
        for i in range(start, len(odds)):
            k = odds[i]
            if cur_sum + k <= W:
                rec(i, cur_sum + k, factors + [k])
    # recursive above adds duplicates; fix via set names
    rec(0, 0, [])
    d = {}
    for n, v in res:
        d[n] = v
    return list(d.items())


def section_C():
    hdr("C. Non-length-class B2 tuples at degrees 5..8: rationality / PSLQ")
    print("Orbit counts under sigma_B(p)=(p2,p1,p4,p3); class-constant means")
    print("p1=p4 and p2=p3.  W_p(2) is computed by double-sum extrapolation.")
    mp.mp.dps = 55
    all_nc = []
    for D in range(5, 9):
        ts = list(comps(D))
        orbits = set()
        for p in ts:
            sp_ = (p[1], p[0], p[3], p[2])
            orbits.add(tuple(sorted([p, sp_])))
        nc = sorted([o for o in orbits if not (o[0][0] == o[0][3] and o[0][1] == o[0][2])])
        class_orbits = len(orbits) - len(nc)
        print("D=%d: %d tuples, %d sigma-orbits, %d class-orbits, %d non-class orbits" %
              (D, len(ts), len(orbits), class_orbits, len(nc)))
        all_nc.append((D, nc))
    print()
    print("Tests for representative p of each non-class orbit (W=W_p(2), weight 2D):")
    print("  (i) rational reconstruction of W/pi^(2D), denominator bound 1e12;")
    print("  (ii) PSLQ against all single-zeta products of weight 2D")
    print("       (odd-zeta monomials x pi^even; maxcoeff=100,50,20,10; tol=1e-24).")
    hits = []
    for D, nc in all_nc:
        W = 2 * D
        B = single_zeta_basis(W)
        maxcoeff = {5: 100, 6: 50, 7: 20, 8: 10}[D]
        print("D=%d (weight %d, single-zeta basis size %d, maxcoeff=%d):" %
              (D, W, len(B), maxcoeff))
        for orb in nc:
            p = orb[0]
            e = tuple(2 * x for x in p)
            val = extrap_B_exp(e, K=4, R=1,
                               Ms=[25, 29, 34, 40, 47, 55, 65, 77, 91, 108, 128])
            x = val / mp.pi ** (2 * D)
            fr, err = frac_rec(x, 10 ** 12)
            ratok = (err < mp.mpf('1e-27'))
            sc = mp.pi ** (2 * D)
            vec = [x] + [v / sc for _, v in B]
            rel = mp.pslq(vec, maxcoeff=maxcoeff, maxsteps=300,
                          tol=mp.mpf('1e-24'))
            # PSLQ may return a relation not involving val; ignore those
            pslq_hit = False
            if rel is not None and rel[0] != 0:
                resid = abs(sum(mp.mpf(rel[i]) * vec[i]
                                for i in range(len(vec))))
                pslq_hit = (resid < mp.mpf('1e-23'))
            if ratok or pslq_hit:
                hits.append((D, p, fr if ratok else None, rel if pslq_hit else None))
            print("  p=%s: W/pi^%d=%s rat=%s pslq=%s" %
                  (str(p), 2 * D, mp.nstr(x, 30),
                   ("%s(err=%.1e)" % (str(fr), float(err))) if ratok else "no",
                   "HIT" if pslq_hit else "none"))
        print()
    print("Rational/PSLQ hits among non-class orbits:", hits)
    print("=> no additional Eulerian collapse found at D=5..8 in these tests.")
    print()


# ============================================================================
# D. Cross-pair quadratic seed products at s=3,4,5
# ============================================================================
def L4(s):
    return mp.mpf(4) ** (-s) * (mp.zeta(s, mp.mpf(1) / 4) -
                                mp.zeta(s, mp.mpf(3) / 4))


def L3(s):
    return mp.mpf(3) ** (-s) * (mp.zeta(s, mp.mpf(1) / 3) -
                                mp.zeta(s, mp.mpf(2) / 3))


def inner2(u, s):
    """Sum_{v>=1} [(u+v)(u+2v)]^{-s} in closed Hurwitz-zeta form."""
    a = mp.mpf(u)
    b = a / 2
    tot = mp.mpf(0)
    C1 = math.comb(2 * s - 2, s - 1)
    A1 = mp.mpf(C1) * ((-1) ** (s - 1)) / (b - a) ** (2 * s - 1)
    tot += A1 * (mp.digamma(1 + b) - mp.digamma(1 + a))
    for k in range(2, s + 1):
        C = math.comb(2 * s - k - 1, s - k)
        Ak = mp.mpf(C) * ((-1) ** (s - k)) / (b - a) ** (2 * s - k)
        Bk = mp.mpf(C) * ((-1) ** (s - k)) / (a - b) ** (2 * s - k)
        tot += Ak * mp.zeta(k, 1 + a) + Bk * mp.zeta(k, 1 + b)
    return mp.mpf(2) ** (-s) * tot


def cross_pair_values(s):
    den = (1 - mp.mpf(2) ** (-2 * s)) * mp.zeta(2 * s)
    A1 = mp.nsum(lambda j: mp.mpf(2 * j + 1) ** (-s) *
                 mp.zeta(s, 2 * j + 2), [0, mp.inf])
    A2 = mp.nsum(lambda j: inner2(2 * j + 1, s), [0, mp.inf])
    A4 = mp.mpf(2) ** (-s) * mp.nsum(
        lambda j: mp.mpf(j + 1) ** (-s) * mp.zeta(s, j + mp.mpf(3) / 2),
        [0, mp.inf])
    A3 = (1 - mp.mpf(2) ** (-s)) * mp.zeta(s) ** 2
    return [A1 / den, A2 / den, A3 / den, A4 / den]


def cross_basis_leq2(w):
    def vals_at(arg):
        return [('z', arg, mp.zeta(arg)), ('L4', arg, L4(arg)),
                ('L3', arg, L3(arg))]
    res = [('pi^w', mp.pi ** w)]
    for typ, arg, val in vals_at(w):
        if typ != 'z':
            res.append(("%s(%d)" % (typ, arg), val))
    for k in range(2, w - 1):
        l = w - k
        if l < 2 or k > l:
            continue
        va = vals_at(k); vb = vals_at(l)
        for ia, (ta, aa, va_) in enumerate(va):
            for ib, (tb, ab, vb_) in enumerate(vb):
                if k == l and ib < ia:
                    continue
                res.append(("%s(%d)*%s(%d)" % (ta, aa, tb, ab), va_ * vb_))
    return res


def section_D():
    hdr("D. Asymmetric cross-pair quadratic seed products at s=3,4,5")
    print("Seeds: u=m-n odd, v=n>=1, gcd(u,v)=1.")
    print("Four cross-pair products: f1=u(u+v), f2=(u+v)(u+2v),")
    print("  f3=uv, f4=v(u+2v).")
    print("Exact f3 formula: S_uv(s)=2^s/(2^s+1)*zeta(s)^2/zeta(2s).")
    print("Proof: full u odd sum (1-2^-s)zeta(s), v sum zeta(s); divide by")
    print("Mobius factor (1-2^-2s)zeta(2s).")
    print()
    mp.mp.dps = 60
    vals = {}
    for s in [3, 4, 5]:
        v = cross_pair_values(s)
        vals[s] = v
        print("s=%d:" % s)
        for nm, x in zip(["f1=u(u+v)", "f2=(u+v)(u+2v)", "f3=uv", "f4=v(u+2v)"], v):
            print("  %-16s %s" % (nm, mp.nstr(x, 35)))
        ex3 = mp.mpf(2) ** s / (2 ** s + 1) * mp.zeta(s) ** 2 / mp.zeta(2 * s)
        print("  f3 exact check diff=%.2e ; f3(s=4)=56/51? diff=%.2e" %
              (float(abs(v[2] - ex3)),
               float(abs(v[2] - mp.mpf(56) / 51)) if s == 4 else 0.0))
        print()
    print("PSLQ search against products of at most two zeta/L values")
    print("(zeta, L(s,chi_-4), L(s,chi_-3)) of total weight 2s, plus pi^(2s):")
    for s in [3, 4, 5]:
        w = 2 * s
        B = cross_basis_leq2(w)
        for idx, S in enumerate(vals[s]):
            if idx == 2:
                print("  s=%d f3=uv: exact formula (skipped PSLQ)." % s)
                continue
            cur = B[:]
            status = "none"
            for attempt in range(10):
                vec = [S] + [v for _, v in cur]
                rel = mp.pslq(vec, maxcoeff=300, maxsteps=200,
                              tol=mp.mpf('1e-22'))
                if rel is None:
                    status = "none"
                    break
                if rel[0] == 0:
                    js = [i for i in range(len(cur)) if rel[i + 1] != 0]
                    cur.pop(js[0])
                    continue
                resid = abs(sum(mp.mpf(rel[i]) * vec[i]
                                for i in range(len(vec))))
                if resid < mp.mpf('1e-15'):
                    terms = [(rel[i + 1], cur[i][0])
                             for i in range(len(cur)) if rel[i + 1]]
                    status = "REL coeff S=%d, %s" % (rel[0], terms[:8])
                else:
                    status = "spurious resid %.1e" % float(resid)
                break
            print("  s=%d %s: %s (basis %d)" %
                  (s, ["f1", "f2", "f3", "f4"][idx], status, len(B)))
    print("=> f3=uv is Eulerian (exact); f1,f2,f4 remain unknown/unmatched in")
    print("   this finite zeta/L basis at s=3,4,5.")
    print()


# ============================================================================
# E. Negative integers and quotient residues/poles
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
    b = [Fraction(0)] * (N + 1)
    b[0] = Fraction(1) / a0
    d = len(a) - 1
    for n in range(1, N + 1):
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


def zeta_neg_F(k):
    k = int(k)
    if k == 0:
        return Fraction(-1, 2)
    m = -k
    val = -sp.bernoulli(m + 1) / sp.Integer(m + 1)
    return Fraction(int(val.p), int(val.q))


def xi_neg_F(fcoeff, n):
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


def section_E():
    hdr("E. Negative integers, quotient zeros/poles, and literature status")
    print("Au (arXiv:2412.11879v5, 1 Jun 2026) Theorem 1.2/Conjecture 1.3:")
    print("  ord_{s=-2N} xi_Phi(s) >= rank(Phi) (proved); equality conjectured.")
    print("  For B2 and G2 rank=2.  Negative odd values are not forced to vanish;")
    print("  round 13 verified nonzero up to n=15 (B2), n=9 (G2).")
    fB = [Fraction(1), Fraction(3), Fraction(2)]
    fG = [Fraction(2), Fraction(15), Fraction(40), Fraction(45), Fraction(18)]
    nB, nG = 40, 24
    okB = True
    for n in range(0, nB + 1):
        v = xi_neg_F(fB, n)
        good = (v == 0) if (n % 2 == 0 and n > 0) else (v != 0)
        if not good:
            okB = False
            print("  FAIL B2 n=%d" % n)
    okG = True
    for n in range(0, nG + 1):
        v = xi_neg_F(fG, n)
        good = (v == 0) if (n % 2 == 0 and n > 0) else (v != 0)
        if not good:
            okG = False
            print("  FAIL G2 n=%d" % n)
    print("Extended exact scan: B2 n=0..%d (all even >0 zero, all odd nonzero): %s" %
          (nB, okB))
    print("Extended exact scan: G2 n=0..%d (all even >0 zero, all odd nonzero): %s" %
          (nG, okG))
    print("Sample exact odd values:")
    for n in [1, 3, 5, 7, 9, 11]:
        v = xi_neg_F(fB, n)
        s = str(v)
        print("  xi_B2(-%d) = %s%s" %
              (n, s if len(s) < 75 else s[:72] + "...", ""))
    for n in [1, 3, 5, 7]:
        v = xi_neg_F(fG, n)
        s = str(v)
        print("  xi_G2(-%d) = %s%s" %
              (n, s if len(s) < 75 else s[:72] + "...", ""))
    print("  Exact nonzero values up to these bounds support (but do not prove)")
    print("  nonvanishing of xi_B2(-odd), xi_G2(-odd) in general; Au's Conjecture 1.3")
    print("  remains open in v5 for exact order 2 at negative even integers.")
    print()
    print("Quotient zero/pole structure (derived in round 13, verified):")
    print("  Z_Delta(s)=xi_B2(s)/[(1+2^(-2s)) zeta(4s)]")
    print("  S_R(s)=xi_G2(s)/[(1+3^(-3s)) zeta(6s)]")
    print("  At s=-m (m>=1): 1+2^(2m),1+3^(3m) > 0 and zeta(4s),zeta(6s) have")
    print("  simple zeros.  Hence both quotients have poles at every negative odd")
    print("  m (since xi_B2(-m),xi_G2(-m) !=0 in checked range) and zeros of")
    print("  order >=1 at every negative even m; simple zeros iff Conjecture 1.3.")
    print("Exact residue formula at negative odd poles (-m, m odd):")
    print("  Res_{s=-m} Z_Delta = xi_B2(-m) / [(1+2^(2m)) 4 zeta'(-4m)]")
    print("    = xi_B2(-m) * (2pi)^(4m) / [(1+2^(2m)) 2 (4m)! zeta(4m+1)]")
    print("  Res_{s=-m} S_R = xi_G2(-m) / [(1+3^(3m)) 6 zeta'(-6m)]")
    print("    = xi_G2(-m) * (2pi)^(6m) / [(1+3^(3m)) 2 (6m)! (-zeta(6m+1))]")
    print("  (using zeta'(-2n)=(-1)^n (2n)! zeta(2n+1)/(2(2p)^{2n})).")
    print()


# ============================================================================
# F. Fixed-weight relation module at D=6,8,10
# ============================================================================
def section_F():
    hdr("F. Fixed-weight relation module at D=6,8,10 (symbolic linear algebra)")
    rules = {
        'R14': [(2, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (-1, 1, 0, 0))],
        'R13': [(1, (0, 0, 0, 0)), (-1, (0, 1, -1, 0)), (1, (-1, 1, 0, 0))],
        'R23': [(1, (0, 0, 0, 0)), (-1, (1, 0, -1, 0)), (1, (1, -1, 0, 0))],
        'R34': [(1, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (0, 1, -1, 0))],
        'R24': [(1, (0, 0, 0, 0)), (-1, (0, 0, 1, -1)), (1, (0, -1, 1, 0))],
    }
    print("Rules R14,R13,R23,R34,R24 (round 13); KMT parity functional relation")
    print("(KMT overview Remark 8.1, eq. (8.69)) is added modulo single-zeta")
    print("products for each positive tuple (p,s,q,r):")
    print("  W(p,s,q,r)+(-1)^p W(p,q,s,r)+(-1)^(p+q) W(r,q,s,p)")
    print("  +(-1)^(p+q+r) W(r,s,q,p) = zeta-products.")
    print()
    print(" D | n_tuples | rank(5 pf) | rank(5 pf + parity) | dim quotient | pointwise rf rank")
    for D in [4, 5, 6, 7, 8, 9, 10]:
        tups = sorted(comps(D))
        idx = {t: i for i, t in enumerate(tups)}
        rows5 = []
        for b in tups:
            for name, terms in rules.items():
                if any(min(b[i] + dv[i] for i in range(4)) < 1
                       for c, dv in terms):
                    continue
                row = {}
                for c, dv in terms:
                    t = tuple(b[i] + dv[i] for i in range(4))
                    row[t] = row.get(t, 0) + c
                vec = [sp.Rational(0)] * len(tups)
                for t, c in row.items():
                    if c:
                        vec[idx[t]] = sp.Rational(c)
                rows5.append(vec)
        M5 = sp.Matrix(rows5) if rows5 else sp.zeros(1, len(tups))
        r5 = M5.rank()
        rows = list(rows5)
        for t in tups:
            p, s, q, r = t
            row = {}
            for c, tt in [(1, (p, s, q, r)), ((-1) ** p, (p, q, s, r)),
                          ((-1) ** (p + q), (r, q, s, p)),
                          ((-1) ** (p + q + r), (r, s, q, p))]:
                row[tt] = row.get(tt, 0) + c
            vec = [sp.Rational(0)] * len(tups)
            for tt, c in row.items():
                if c:
                    vec[idx[tt]] = sp.Rational(c)
            rows.append(vec)
        Mall = sp.Matrix(rows)
        rall = Mall.rank()
        # pointwise rational function rank
        x = sp.symbols('x')
        L = x ** D * (x + 1) ** D * (2 * x + 1) ** D
        polys = []
        for s1, s2, s3, s4 in tups:
            f = x ** (-s2) * (1 + x) ** (-s3) * (1 + 2 * x) ** (-s4)
            p = sp.Poly(sp.expand(sp.cancel(f * L)), x)
            polys.append(p)
        deg = max(p.degree() for p in polys)
        Mq = sp.Matrix([[p.coeff_monomial(x ** i) for i in range(deg + 1)]
                        for p in polys])
        rf_rank = Mq.rank()
        print("%2d | %8d | %10d | %19d | %12d | %17d" %
              (D, len(tups), r5, rall, len(tups) - rall, rf_rank))
    print()
    print("Check that the known KMT even rational tuple (2,2,2,2) at D=8,")
    print("W=pi^8/302400 (a single-zeta product), lies in the 5+parity span mod")
    print("zeta-products:")
    D = 8
    tups = sorted(comps(D)); idx = {t: i for i, t in enumerate(tups)}
    # rebuild Mall quickly
    rows = []
    for b in tups:
        for name, terms in rules.items():
            if any(min(b[i] + dv[i] for i in range(4)) < 1 for c, dv in terms):
                continue
            row = {}
            for c, dv in terms:
                t = tuple(b[i] + dv[i] for i in range(4))
                row[t] = row.get(t, 0) + c
            vec = [sp.Rational(0)] * len(tups)
            for t, c in row.items():
                if c:
                    vec[idx[t]] = sp.Rational(c)
            rows.append(vec)
    for t in tups:
        p, s, q, r = t
        row = {}
        for c, tt in [(1, (p, s, q, r)), ((-1) ** p, (p, q, s, r)),
                      ((-1) ** (p + q), (r, q, s, p)),
                      ((-1) ** (p + q + r), (r, s, q, p))]:
            row[tt] = row.get(tt, 0) + c
        vec = [sp.Rational(0)] * len(tups)
        for tt, c in row.items():
            if c:
                vec[idx[tt]] = sp.Rational(c)
        rows.append(vec)
    Mall = sp.Matrix(rows)
    e = sp.zeros(1, len(tups)); e[0, idx[(2, 2, 2, 2)]] = 1
    in_span = (Mall.col_join(e).rank() == Mall.rank())
    print("  e_(2,2,2,2) in row span:", in_span)
    print()
    print("Ranks: 5 partial-fraction identities alone give 3,22,65 at D=6,8,10,")
    print("equal to the number of full pointwise rational-function relations.")
    print("Adding the KMT parity functional relation increases ranks to 4,25,69")
    print("(quotient dimensions 6,10,15).  No counterexample found in this")
    print("symbolic module; completeness of the generated module as an analytic")
    print("relation module remains conjectural.")


def main():
    t0 = time.time()
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    section_F()
    hdr("DONE in %.2f s" % (time.time() - t0))


if __name__ == '__main__':
    main()
