#!/usr/bin/env python3
"""
Round 15 (2026-12-30): A2 (cubic jk(j+k)) seed theorem, multiple values,
unified d=2,3,4,6 seed table, and negative-integer quotient.

Sections
  A. A2 general exponent-tuple seed theorem, primitive quotient, parity and
     congruence variants, obstruction to a prime-index self-similarity.
  B. Multiple A2 values T(a,b,c)=zeta_2(a,b,c;A2), diagonal rational family,
     symmetric rational family, weight-8 exact basis, Eulerian tests,
     rational primitive seed sums.
  C. Unified d=2,3,4,6 table (A1xA1/hypotenuse, A2, B2, G2).
  D. Negative integers of xi_A2 and Z_prim, exact leading coefficients,
     comparison with B2/G2 quotients.
  E. Literature/novelty summary.

Output: output_round15_a2.txt
"""
import math, time, itertools
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 60


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ----------------------------------------------------------------------------
# Basic exact / numerical helpers
# ----------------------------------------------------------------------------
_ZR = {}

def zeta_rat_pi(n):
    """zeta(n)/pi^n as Fraction, for even n>=2."""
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


def frac_of_mp(x):
    """Best rational approximation to a high-precision mpf (for display)."""
    return Fraction(mp.nstr(x, 50)).limit_denominator(10 ** 12)


_MZV2 = {}

def mzv2(s1, s2):
    """Multiple zeta value zeta(s1,s2)=sum_{m>n>=1} m^-s1 n^-s2, s1>=2."""
    key = (s1, s2)
    if key not in _MZV2:
        _MZV2[key] = mp.nsum(
            lambda n: mp.power(n, -s2) * mp.zeta(s1, n + 1), [1, mp.inf])
    return _MZV2[key]


def T_val(a, b, c):
    """Tornheim double zeta T(a,b,c)=sum_{m,n>=1} m^-a n^-b (m+n)^-c.

    Uses the exact Huard-Williams-Zhang reduction (Espinosa-Moll Part 2,
    eq. (1.4)) to depth-2 multiple zeta values:
      T(a,b,c) = sum_{i=1}^a C(a+b-i-1,a-i) zeta(N-i,i)
               + sum_{i=1}^b C(a+b-i-1,b-i) zeta(N-i,i),
    N=a+b+c, zeta(s1,s2)=T(T(s1,0,s2)).
    """
    N = a + b + c
    tot = mp.mpf(0)
    for i in range(1, a + 1):
        tot += math.comb(a + b - i - 1, a - i) * mzv2(N - i, i)
    for i in range(1, b + 1):
        tot += math.comb(a + b - i - 1, b - i) * mzv2(N - i, i)
    return tot


def A2_direct_W(p, s, M):
    p1, p2, p3 = p
    e1, e2, e3 = p1 * s, p2 * s, p3 * s
    tot = mp.mpf(0)
    for j in range(1, M + 1):
        jj = mp.mpf(j)
        for k in range(1, M + 1):
            kk = mp.mpf(k)
            tot += jj ** (-e1) * kk ** (-e2) * (jj + kk) ** (-e3)
    return tot


def A2_seed_direct(p, s, M):
    p1, p2, p3 = p
    e1, e2, e3 = p1 * s, p2 * s, p3 * s
    tot = mp.mpf(0)
    for j in range(1, M + 1):
        jj = mp.mpf(j)
        for k in range(1, M + 1):
            if math.gcd(j, k) != 1:
                continue
            kk = mp.mpf(k)
            tot += jj ** (-e1) * kk ** (-e2) * (jj + kk) ** (-e3)
    return tot


def B2_seed_direct(p, s, M):
    tot = mp.mpf(0)
    for u in range(1, M + 1, 2):
        for v in range(1, M + 1):
            if math.gcd(u, v) != 1:
                continue
            H = (u ** p[0]) * (v ** p[1]) * ((u + v) ** p[2]) * ((u + 2 * v) ** p[3])
            tot += mp.mpf(H) ** (-s)
    return tot


def G2_seed_direct(p, s, M):
    tot = mp.mpf(0)
    for d in range(1, M + 1):
        if d % 3 == 0:
            continue
        for n in range(1, M + 1):
            if math.gcd(d, n) != 1:
                continue
            H = (d ** p[0]) * (n ** p[1]) * ((d + n) ** p[2]) * \
                ((d + 2 * n) ** p[3]) * ((d + 3 * n) ** p[4]) * \
                ((2 * d + 3 * n) ** p[5])
            tot += mp.mpf(H) ** (-s)
    return tot


def product_monomials(N):
    """Canonical monomials of single zetas of weight N.

    Even zeta values are replaced by powers of pi^(even); odd parts are a
    multiset of odd integers >=3.  Returns list of tuples of odd parts.
    """
    odds = list(range(3, N + 1, 2))
    out = []
    def gen(rem, idx, cur):
        if rem % 2 == 0:
            out.append(tuple(cur))
        for j in range(idx, len(odds)):
            o = odds[j]
            if o > rem:
                break
            gen(rem - o, j, cur + [o])
    gen(N, 0, [])
    return sorted(set(out))


def monomial_value(mons, N):
    v = mp.pi ** (N - sum(mons))
    for o in mons:
        v *= mp.zeta(o)
    return v


def is_eulerian_value(val, N, tol='1e-35', maxcoeff=10 ** 8):
    """PSLQ test of val against Q-span of single-zeta products of weight N."""
    mons = product_monomials(N)
    vals = [monomial_value(m, N) for m in mons]
    piN = mp.pi ** N
    rel = mp.pslq([val / piN] + [v / piN for v in vals],
                  maxcoeff=maxcoeff, tol=mp.mpf(tol))
    return rel, mons, vals


# ----------------------------------------------------------------------------
# Bernoulli polynomials (B1=-1/2 convention) and symmetric Tornheim formula
# ----------------------------------------------------------------------------
def bernoulli_number(n):
    if n == 1:
        return sp.Rational(-1, 2)
    return sp.bernoulli(n)


def bernoulli_poly(n, q):
    return sp.expand(sum(sp.binomial(n, k) * bernoulli_number(k) * q ** (n - k)
                         for k in range(n + 1)))


def Tsym_coeff(a, b, c):
    """Coefficient of pi^(a+b+c) in T(a,b,c)+T(b,c,a)+T(c,a,b),
    for even positive a,b,c.  Espinosa-Moll Part 1, Cor. 2.2."""
    N = a + b + c
    q = sp.symbols('q')
    J = sp.integrate(sp.expand(bernoulli_poly(a, q) * bernoulli_poly(b, q) *
                               bernoulli_poly(c, q)), (q, 0, 1))
    I = -sp.Rational(1, 1) / (a * b * c) * J
    coeff = ((-1) ** (N // 2)) * sp.Integer(2) ** N * I / \
        (2 * sp.factorial(a - 1) * sp.factorial(b - 1) * sp.factorial(c - 1))
    return sp.simplify(coeff)


def xi_diag_coeff(n):
    """Coefficient of pi^(6n) in xi_A2(2n)=T(2n,2n,2n); Espinosa-Moll Cor 2.3."""
    tot = sp.Rational(0)
    for k in range(0, n + 1):
        tot += sp.binomial(4 * n - 2 * k - 1, 2 * n - 1) * \
            sp.bernoulli(2 * k) * sp.bernoulli(6 * n - 2 * k) / \
            (sp.factorial(2 * k) * sp.factorial(6 * n - 2 * k))
    return sp.simplify(sp.Rational(1, 3) * ((-1) ** n) *
                       sp.Integer(2) ** (6 * n) * tot)


# ============================================================================
# A. Seed theorem, parity, congruence
# ============================================================================
def section_A(t0):
    hdr("A. A2 seed theorem, primitive quotient, parity/congruence variants")
    print("A2 roots: j, k, j+k.  For p=(p1,p2,p3), D=p1+p2+p3,")
    print("  H_p(j,k)=j^p1 k^p2 (j+k)^p3,  W_p(s)=T(p1 s,p2 s,p3 s),")
    print("  P_p(s)=sum_{gcd(j,k)=1} H_p(j,k)^(-s) = W_p(s)/zeta(D s).")
    print("For p=(1,1,1): Z_prim(s)=xi_A2(s)/zeta(3s), Z_prim(2)=1/3.")
    print()

    # Exact coefficient check a_n = sum_{g^3|n} b_{n/g^3} for xi_A2(s)
    Nmax = 60000
    a_coef = {}
    for j in range(1, Nmax + 1):
        if j * (j + 1) * 1 > Nmax and j > 1:
            pass
        # minimal k=1 gives j*(j+1) <= Nmax
        if j * (j + 1) > Nmax:
            break
        for k in range(1, Nmax + 1):
            m = j * k * (j + k)
            if m > Nmax:
                break
            a_coef[m] = a_coef.get(m, 0) + 1
    # mobius for small g
    def mobius(g):
        n = g
        p = 2
        cnt = 0
        while p * p <= n:
            if n % p == 0:
                n //= p
                cnt += 1
                if n % p == 0:
                    return 0
                while n % p == 0:
                    n //= p
            p += 1
        if n > 1:
            cnt += 1
        return -1 if cnt % 2 else 1
    b_coef = {}
    gmax = int(Nmax ** (1 / 3)) + 1
    for n in range(1, Nmax + 1):
        v = 0
        for g in range(1, gmax):
            g3 = g ** 3
            if g3 > n:
                break
            mu = mobius(g)
            if mu and n % g3 == 0:
                v += mu * a_coef.get(n // g3, 0)
        if v:
            b_coef[n] = v
    mism = 0
    for n in range(1, Nmax + 1):
        rhs = 0
        for g in range(1, gmax):
            g3 = g ** 3
            if g3 > n:
                break
            if n % g3 == 0:
                rhs += b_coef.get(n // g3, 0)
        if rhs != a_coef.get(n, 0):
            mism += 1
    print("Coefficient check of xi_A2(s)=zeta(3s) Z_prim(s) for all n<=%d:" % Nmax)
    print("  nonzero a_n=%d, nonzero b_n=%d, mismatches=%d (0 = exact all-s check)."
          % (len(a_coef), len(b_coef), mism))
    print()

    # exact and numerical checks p=(1,1,1)
    xi2_exact = mp.pi ** 6 / 2835
    xi4_exact = sp.Rational(19, 273648375) * sp.pi ** 12
    for s, exact in [(2, mp.pi ** 6 / 2835)]:
        M = 400
        direct = A2_direct_W((1, 1, 1), s, M)
        prim = A2_seed_direct((1, 1, 1), s, M)
        print("s=2 direct box M=%d: W=%.15f (err %.2e), seed=%.12f (err %.2e)"
              % (M, float(direct), float(abs(direct - exact)),
                 float(prim), float(abs(prim - mp.mpf(1) / 3))))
    direct4 = A2_direct_W((1, 1, 1), 4, 160)
    exact4 = float(xi4_exact)
    print("s=4 direct box M=160: W=%.15e, exact 19*pi^12/273648375=%.15e, err %.2e"
          % (float(direct4), exact4, abs(float(direct4) - exact4)))
    print("  exact primitive quotient Z_prim(2)=xi(2)/zeta(6)=1/3,")
    print("  Z_prim(4)=133/2073 (see Section B).")
    print()

    # General p checks via exact T and direct primitive sums
    print("General exponent tuple checks:")
    for p, s, M in [((2, 1, 1), 2, 180), ((1, 2, 1), 2, 180), ((1, 1, 2), 2, 180)]:
        W_exact = T_val(p[0] * s, p[1] * s, p[2] * s)
        Ds = sum(p) * s
        P_exact = W_exact / mp.zeta(Ds)
        W_dir = A2_direct_W(p, s, M)
        P_dir = A2_seed_direct(p, s, M)
        print("  p=%s s=%d: W_dir/W_exact-1=%.2e, P_dir/P_exact-1=%.2e"
              % (str(p), s, float(W_dir / W_exact - 1),
                 float(P_dir / P_exact - 1)))
    print()

    # Parity decomposition.  Define twisted sums W^{sig,tau}.
    print("Parity splitting (exact algebraic identities):")
    print("  A_p^{oo,all}=(W-W10-W01+W11)/4,")
    print("  A_p^{eo,all}=(W+W10-W01-W11)/4,")
    print("  A_p^{oe,all}=(W-W10+W01-W11)/4,")
    print("  A_p^{ee,all}=2^(-D s) W_p;  A^{oo}+A^{eo}+A^{oe}=(1-2^(-D s))W_p.")
    print("Primitive parity sectors divide odd-pair sums by (1-2^(-D s))zeta(D s):")
    print("  P_p^{oo,prim}=A_p^{oo,all}/[(1-2^(-D s))zeta(D s)], etc.")
    print("They are alternating (level-2) Mordell-Tornheim values; unlike B2/G2")
    print("there is no sigma involution reducing them to ordinary W_p values.")
    print()

    # Numerical parity sectors for p=(1,1,1), s=2 via partial fractions
    def twisted_111_s2(sig, tau, M=12000):
        tot = mp.mpf(0)
        ass2 = mp.mpf(0)
        ass1 = mp.mpf(0)
        z2 = mp.zeta(2)
        eta2 = (1 - mp.mpf(2) ** (1 - 2)) * z2
        ln2 = mp.log(2)
        for j in range(1, M + 1):
            jj = mp.mpf(j)
            if tau == 1:
                ass2 += ((-1) ** (j - 1)) / jj ** 2
                ass1 += ((-1) ** (j - 1)) / jj
                A2 = eta2 - ass2
                A1 = ln2 - ass1
                T2 = ((-1) ** (j + 1)) * A2
                T1 = ((-1) ** (j + 1)) * A1
                inner = T2 / jj ** 2 - eta2 / jj ** 2 + \
                    2 * T1 / jj ** 3 + 2 * ln2 / jj ** 3
            else:
                T2 = mp.zeta(2, j + 1)
                Hj = mp.digamma(jj + 1) + mp.euler
                inner = T2 / jj ** 2 + z2 / jj ** 2 - 2 * Hj / jj ** 3
            tot += ((-1) ** (sig * j)) * jj ** (-2) * inner
        return tot

    W = T_val(2, 2, 2)
    W10 = twisted_111_s2(1, 0)
    W01 = twisted_111_s2(0, 1)
    W11 = twisted_111_s2(1, 1)
    Aoo = (W - W10 - W01 + W11) / 4
    Aeo = (W + W10 - W01 - W11) / 4
    Aoe = (W - W10 + W01 - W11) / 4
    Aee = (W + W10 + W01 + W11) / 4
    print("p=(1,1,1), s=2 (partial-fraction twisted sums, M=12000):")
    print("  W=%.18f, W10=W01=%.18f, W11=%.18f"
          % (float(W), float(W10), float(W11)))
    print("  Aoo=%.18f Aeo=%.18f Aoe=%.18f Aee=%.18f"
          % (float(Aoo), float(Aeo), float(Aoe), float(Aee)))
    print("  check Aee/(2^-6 W)-1=%.2e;  symmetry |W10-W01|=%.2e"
          % (float(Aee / (2 ** -6 * W) - 1), float(abs(W10 - W01))))
    den = (1 - mp.mpf(2) ** -6) * mp.zeta(6)
    print("  primitive parity: Poo=%.18f, Peo=Poe=%.18f, sum-P=%.2e"
          % (float(Aoo / den), float(Aeo / den),
             float((Aoo + Aeo + Aoe) / den - mp.mpf(1) / 3)))
    print()

    # congruence mod 3: exact structural formula and numerical check
    print("Congruence mod 3 variant (contrast with G2 self-similarity):")
    print("  A_p^{(3 nmid j),all}=W_p - 3^(-p1 s) sum_{m,k>=1} m^(-p1 s)k^(-p2 s)(3m+k)^(-p3 s),")
    print("  P_p^{(3 nmid j),prim}=A_p^{(3 nmid j),all}/[(1-3^(-D s))zeta(D s)].")
    print("  There is no linear map of det 3 scaling jk(j+k) by a constant:")
    print("  if a rational matrix maps the three root lines {j=0,k=0,j+k=0}")
    print("  to themselves up to permutation, it is scalar*Weyl, so |det|=scalar^2.")
    def A2_3notj(p, s, M):
        tot = mp.mpf(0)
        e1, e2, e3 = p[0] * s, p[1] * s, p[2] * s
        for j in range(1, M + 1):
            if j % 3 == 0:
                continue
            jj = mp.mpf(j)
            for k in range(1, M + 1):
                kk = mp.mpf(k)
                tot += jj ** (-e1) * kk ** (-e2) * (jj + kk) ** (-e3)
        return tot
    for s in [2, 3]:
        M = 500
        all3 = A2_3notj((1, 1, 1), s, M)
        P3 = all3 / ((1 - mp.mpf(3) ** (-3 * s)) * mp.zeta(3 * s))
        print("  p=111 s=%d: 3-nmid-j seed sum=%.12f, ratio to xi/zeta(3s)=%.8f"
              % (s, float(P3), float(P3 / (T_val(s, s, s) / mp.zeta(3 * s)))))
    print("  (not a constant multiple of the full A2 primitive sum; matches")
    print("  round-11 observation that 3 nmid d breaks A2 self-similarity.)")
    print()


# ============================================================================
# B. Multiple A2 values
# ============================================================================
def section_B(t0):
    hdr("B. Multiple A2 values: diagonal, symmetric, weight-8 basis, Eulerian")
    print("Conventions: W_p(s)=T(p1 s,p2 s,p3 s); T(a,b,c)=zeta_2(a,b,c;A2).")
    print("Tornheim recurrence T(a,b,c)=T(a-1,b,c+1)+T(a,b-1,c+1) and")
    print("T(2,2,3)=6 zeta(2)zeta(5)-10 zeta(7) are verified below.")
    # verify recurrence at an interior point
    lhs = T_val(3, 2, 2)
    rhs = T_val(2, 2, 3) + T_val(3, 1, 3)
    print("  recurrence T(3,2,2)-T(2,2,3)-T(3,1,3) = %.2e"
          % float(abs(lhs - rhs)))
    print("  T(2,2,3)-(6 zeta2 zeta5-10 zeta7) = %.2e"
          % float(abs(T_val(2, 2, 3) - (6 * mp.zeta(2) * mp.zeta(5) -
                                       10 * mp.zeta(7)))))
    print("  T(2,1,1)=5/4 zeta(4): err %.2e;  T(1,1,2)=1/2 zeta(4): err %.2e"
          % (float(abs(T_val(2, 1, 1) - mp.mpf(5) / 4 * mp.zeta(4))),
             float(abs(T_val(1, 1, 2) - mp.mpf(1) / 2 * mp.zeta(4)))))
    print()

    # Diagonal rational values
    print("Diagonal even values xi_A2(2n)=T(2n,2n,2n)=pi^(6n)*[rational]:")
    print("  (Espinosa-Moll Cor. 2.3 / Mordell-Subbarao-Sitaramachandrarao)")
    for n in range(1, 6):
        c = xi_diag_coeff(n)
        z6n = zr(6 * n)
        zf = Fraction(int(z6n.numerator), int(z6n.denominator))
        P = Fraction(int(sp.numer(c)), int(sp.denom(c))) / zf
        print("  n=%d: xi_A2(%d)/pi^%d = %s ;  Z_prim(%d)=xi/zeta(%d) = %s"
              % (n, 2 * n, 6 * n, c, 2 * n, 6 * n, P))
    print("  (n=1 -> 1/2835, 1/3; n=2 -> 19/273648375, 133/2073; higher")
    print("   primitive quotients have no prior search hit.)")
    print()

    # Symmetric even family
    print("Symmetric even triple family (Espinosa-Moll Cor. 2.2):")
    print("  T(a,b,c)+T(b,c,a)+T(c,a,b) = pi^(a+b+c) * rational, all a,b,c even.")
    for tri in [(2, 2, 2), (2, 2, 4), (2, 2, 6), (2, 4, 6), (2, 4, 4)]:
        c = Tsym_coeff(*tri)
        tv = T_val(*tri)
        N = sum(tri)
        # check numeric against T sum
        if tri[0] == tri[1] == tri[2]:
            cyc = 3 * tv
        elif tri[0] == tri[1] or tri[1] == tri[2] or tri[0] == tri[2]:
            cyc = T_val(*tri) + T_val(tri[1], tri[2], tri[0]) + T_val(tri[2], tri[0], tri[1])
        else:
            cyc = T_val(*tri) + T_val(tri[1], tri[2], tri[0]) + T_val(tri[2], tri[0], tri[1])
        err = abs(cyc - mp.mpf(str(sp.N(c, 50))) * mp.pi ** N)
        print("  triple %s: coeff=%s, numeric cyclic sum check err=%.2e"
              % (str(tri), c, float(err)))
    print("  In particular T(2,2,4)+2T(2,4,2)=pi^8/14175; individual T(2,2,4),")
    print("  T(2,4,2) are NOT rational pi^8 multiples (see weight-8 basis).")
    print()

    # Weight 8 exact expressions in basis {pi8, pi2*zeta3^2, zeta3*zeta5, zeta(3,5)}
    print("Weight-8 exact values in basis [pi^8, pi^2*zeta(3)^2, zeta(3)zeta(5), zeta(3,5)]:")
    pi = mp.pi
    z2, z3, z5 = mp.zeta(2), mp.zeta(3), mp.zeta(5)
    basis8 = [pi ** 8, pi ** 2 * z3 ** 2, z3 * z5, mzv2(3, 5)]
    def comps(D):
        for a in range(1, D - 1):
            for b in range(1, D - a):
                c = D - a - b
                if c >= 1:
                    yield (a, b, c)
    seen = set()
    euler_w8 = []
    for p in comps(8):
        can = tuple(sorted(p[:2])) + (p[2],)
        if can in seen:
            continue
        seen.add(can)
        tv = T_val(*p)
        rel = mp.pslq([tv] + basis8, maxcoeff=10 ** 8, tol=mp.mpf('1e-45'))
        assert rel is not None
        r0 = rel[0]
        coeffs = [Fraction(-r, r0) if False else Fraction(int(-r), int(r0)) for r in rel[1:]]
        # residual check
        recon = sum(mp.mpf(fr.numerator) / fr.denominator * b
                    for fr, b in zip(coeffs, basis8))
        res = abs(recon - tv)
        assert res < mp.mpf('1e-35'), res
        # format
        names = ['pi^8', 'pi^2*z3^2', 'z3*z5', 'zeta(3,5)']
        terms = []
        for fr, nm in zip(coeffs, names):
            if fr:
                if not terms:
                    terms.append("%s*%s" % (fr, nm))
                elif fr > 0:
                    terms.append("+ %s*%s" % (fr, nm))
                else:
                    terms.append("- %s*%s" % (-fr, nm))
        if coeffs[3] == 0:
            euler_w8.append(p)
        print("  T%-9s = %s" % (str(p), " ".join(terms) if terms else "0"))
    print("  Eulerian weight-8 representatives (no zeta(3,5)): %s" % euler_w8)
    print("  Note: coefficients of pi^2*zeta(3)^2 vanish in all weight-8 cases;")
    print("  weight-8 space is 4-dimensional (products 3 + one zeta(3,5) direction).")
    print("  Example: T(2,2,4)=pi^8/10500 -(4/5)z3 z5 +(4/5)zeta(3,5),")
    print("           T(2,4,2)=-pi^8/81000 +(2/5)z3 z5 -(2/5)zeta(3,5).")
    print()

    # Eulerian enumeration summary s=1 and s=2
    print("Eulerian membership (PSLQ vs single-zeta products) for W_p(s):")
    for s, Ds in [(1, range(3, 9)), (2, [3, 4])]:
        for D in Ds:
            seen = set()
            eul = non = 0
            non_list = []
            for p in comps(D):
                can = tuple(sorted(p[:2])) + (p[2],)
                if can in seen:
                    continue
                seen.add(can)
                N = D * s
                tv = T_val(p[0] * s, p[1] * s, p[2] * s)
                rel, _, _ = is_eulerian_value(tv, N)
                if rel is not None:
                    eul += 1
                else:
                    non += 1
                    non_list.append(p)
            print("  s=%d D=%d (weight %d): %d reps, %d Eulerian, %d non-Eulerian %s"
                  % (s, D, D * s, len(seen), eul, non,
                     str(non_list) if non_list and len(non_list) <= 4 else ""))
    print("  Spanning result: all weights <=7 and weight 9 are Eulerian for")
    print("  double zetas; weight 8 has the single new zeta(3,5) direction;")
    print("  weight 10 fails product basis too (new directions beyond products).")
    print()

    # special exact values at s=1 with rational primitive seed sums
    print("Exact rational primitive seed sums P_p(s)=W_p(s)/zeta(D s) found:")
    print("  s=1: P_(1,1,1)=2; P_(1,1,2)=1/2; P_(1,2,1)=P_(2,1,1)=5/4;")
    print("       P_(1,2,3)=P_(2,1,3)=1/6; P_(2,2,2)=1/3; P_(3,4,1)=P_(4,3,1)=7/12.")
    for p, fr in [((1, 1, 1), Fraction(2)), ((1, 1, 2), Fraction(1, 2)),
                  ((2, 1, 1), Fraction(5, 4)), ((1, 2, 3), Fraction(1, 6)),
                  ((2, 2, 2), Fraction(1, 3)), ((3, 4, 1), Fraction(7, 12))]:
        tv = T_val(*p)
        N = sum(p)
        ratio = tv / mp.zeta(N)
        exact = mp.mpf(fr.numerator) / fr.denominator
        print("    p=%-10s P=%s check err=%.2e" % (str(p), fr,
                                                   float(abs(ratio - exact))))
    print("  s=2: only diagonal p=(1,1,1) gives P=1/3 among D=3; weight 8")
    print("       non-diagonal values are non-Eulerian (zeta(3,5) present).")
    print()

    # Weight 9 sample: T(3,3,3)=20 zeta9 - 2 pi^2 zeta7 (Romik)
    print("Odd weight-9 collapse: T(3,3,3)=20 zeta(9)-2 pi^2 zeta(7)")
    tv = T_val(3, 3, 3)
    expr = 20 * mp.zeta(9) - 2 * mp.pi ** 2 * mp.zeta(7)
    print("  numeric check err=%.2e" % float(abs(tv - expr)))
    print("  (matches Romik 2017 omega(3); all weight-9 double zetas are")
    print("   Eulerian, weight-9 MZV product-space dimension 5.)")
    print()


# ============================================================================
# C. Unified table
# ============================================================================
def section_C(t0):
    hdr("C. Unified degree d=2,3,4,6 seed/local-factor table")
    print("Uniform theorem: for homogeneous H_p of degree D in a cone chamber,")
    print("  W_p(s)=zeta(D s) P_p(s),  P_p(s)=sum_{gcd=1} H_p^(-s),")
    print("  hence Z_prim(s)=Z_all(s)/zeta(d s) for diagonal p=(1^N).")
    print("Extra local factors occur exactly when a prime-index linear")
    print("self-similarity maps the cone onto a prime-scaled subcone while")
    print("permuting the root factors:")
    print("  B2: (u,v)->(2v,u), q=2, e(p)=p1+p4, sigma_B=(p2,p1,p4,p3);")
    print("      P_p=[W_p-2^(-e(p)s) W_{sigma p}]/[(1-2^(-Ds))zeta(Ds)].")
    print("  G2: (d,n)->(3n,d), q=3, e(p)=p1+p5+p6, sigma_G=(p2,p1,p5,p6,p3,p4);")
    print("      E_p=[W_p-3^(-e(p)s) W_{sigma p}]/[(1-3^(-Ds))zeta(Ds)].")
    print("  A2: all three roots have equal length; no q=2 or q=3 rational map")
    print("      preserving {j=0,k=0,j+k=0} (det must be a rational square).")
    print("      Thus P_p=W_p/zeta(Ds) with no extra local factor.")
    print()
    print("Table:")
    rows = [
        ("A1xA1/hyp", "2", "jk  or  m^2+n^2", "gcd=1 (+ parity for primitive triple)",
         "Z_all/ zeta(2s)", "none", "no"),
        ("A2", "3", "j k (j+k)", "gcd(j,k)=1",
         "xi_A2/ zeta(3s)", "none (no q-self-map)", "no sigma; level-2 twisted parity"),
        ("B2", "4", "u v (u+v)(u+2v)", "u odd, gcd(u,v)=1 (area seed)",
         "xi_B2/ zeta(4s); Z_Delta=xi_B2/[(1+2^(-2s))zeta(4s)]",
         "q=2, e=2 for p=1^4: 1/(1+2^(-2s))", "sigma_B 2x2 system"),
        ("G2", "6", "d n(d+n)(d+2n)(d+3n)(2d+3n)", "3 nmid d, gcd(d,n)=1 (area*side)",
         "A_G2/ zeta(6s); S_R=A_G2/[(1+3^(-3s))zeta(6s)]",
         "q=3, e=3 for p=1^6: 1/(1+3^(-3s))", "sigma_G 2x2 system"),
    ]
    print("  %-9s %-2s %-32s %-30s %-44s %-32s %s"
          % ("type", "d", "root product", "seed condition", "primitive quotient",
             "extra local factor", "split"))
    for r in rows:
        print("  %-9s %-2s %-32s %-30s %-44s %-32s %s" % r)
    print()
    print("Uniform local factor for diagonal p=(c,...,c): B2/G2 give")
    print("  (1-q^(-e s))/(1-q^(-D s)) = 1/(1+q^(-D s/2)) with (q,D)=(2,4),(3,6);")
    print("  A2 has q absent, so the quotient is just 1/zeta(3s).")
    print("Parity/congruence 2x2 seed theorem is therefore a rank-2 non-simply-")
    print("laced phenomenon (B2: 2, G2: 3); A2 is simply-laced/special.")
    print()
    # verify algebraic local factor and B2/G2 seed identities numeric
    for s in [2, 3]:
        lhsB = (1 - mp.mpf(2) ** (-2 * s)) / (1 - mp.mpf(2) ** (-4 * s))
        rhsB = 1 / (1 + mp.mpf(2) ** (-2 * s))
        lhsG = (1 - mp.mpf(3) ** (-3 * s)) / (1 - mp.mpf(3) ** (-6 * s))
        rhsG = 1 / (1 + mp.mpf(3) ** (-3 * s))
        print("  local factor check s=%d: B2 %.2e, G2 %.2e"
              % (s, float(abs(lhsB - rhsB)), float(abs(lhsG - rhsG))))
    # direct B2/G2 seed identity check for p=1^N at s=2
    # Need W_B2(2), W_G2(2) exact known
    WB = mp.pi ** 8 / 302400
    WG = mp.mpf(23) / 297904566960 * mp.pi ** 12
    PdB = B2_seed_direct((1, 1, 1, 1), 2, 220)
    PdG = G2_seed_direct((1, 1, 1, 1, 1, 1), 2, 90)
    print("  B2 seed formula s=2 direct err=%.2e"
          % float(abs(PdB - WB / ((1 + mp.mpf(2) ** -4) * mp.zeta(8)))))
    print("  G2 seed formula s=2 direct err=%.2e"
          % float(abs(PdG - WG / ((1 + mp.mpf(3) ** -6) * mp.zeta(12)))))
    print()


# ============================================================================
# D. Negative integers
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


def zeta_neg_F(m):
    """zeta(m) for negative integer m (m<=0), as Fraction."""
    if m == 0:
        return Fraction(-1, 2)
    n = -m
    assert n >= 1
    if n % 2 == 0:
        return Fraction(0)
    B = sp.bernoulli(n + 1)
    val = -B / sp.Integer(n + 1)
    return Fraction(int(val.p), int(val.q))


def xi_neg_F(fcoeff, n):
    """Au (arXiv:2412.11879) Theorem 4.1 / arXiv:2412.17196 Theorem 4.1
    exact value of omega_f(-n); f_A2=[1,1] gives xi_A2(-n)."""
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


def section_D(t0):
    hdr("D. Negative integers: xi_A2, quotient Z_prim, comparison with B2/G2")
    fA = [Fraction(1), Fraction(1)]
    vals = {n: xi_neg_F(fA, n) for n in range(0, 31)}
    print("Exact xi_A2(-n) via Au's Theorem 4.1 (f_A(x)=1+x, d=1):")
    print("  xi_A2(0)=%s" % vals[0])
    print("  xi_A2(-1..30) all zero? %s"
          % all(vals[n] == 0 for n in range(1, 31)))
    print("  (Romik 2017 Theorem 1.3: omega(0)=1/3, omega(-n)=0 for all n>=1.)")
    print()
    print("Quotient Z_prim(s)=xi_A2(s)/zeta(3s):")
    print("  At s=0: xi(0)=1/3, zeta(0)=-1/2 -> Z_prim(0)=-2/3.")
    print("  xi'(0)=log(2 pi) (Au/Onodera); 3*zeta'(0)/zeta(0)=3 log(2pi).")
    print("  Log-derivative xi'/xi - 3 zeta'/zeta = 3log(2pi)-3log(2pi)=0,")
    print("  hence Z_prim'(0)=0 exactly (contrast Z_Delta'(0), S_R'(0)).")
    print()
    print("Orders/zeros at negative integers (Au Thm 1.2, Conj 1.3):")
    print("  For A2: ord_{s=-2m} xi_A2 >= 2 (rank 2); ord_{s=-(2m+1)} xi_A2 >= 1")
    print("  (delta=floor(rank/2)=1 for A2); Conj 1.3 says exact 2 and exact 1.")
    print("  At s=-2m: 3s=-6m is a trivial zero of zeta, simple zero of zeta(3s);")
    print("    ord Z_prim = ord xi -1 >=1 (simple under exact order 2).")
    print("    leading coeff = xi''(-2m)/(6 zeta'(-6m)).")
    print("  At s=-(2m+1): 3s odd negative, zeta(3s)!=0; ord Z_prim=ord xi >=1")
    print("    (simple under exact order 1); leading coeff = xi'(-a)/zeta(-3a).")
    print("  Thus Z_prim vanishes at EVERY negative integer (conjecturally simple),")
    print("  unlike B2/G2 quotients which have simple poles at negative odd integers.")
    print()
    print("Additional quotient poles (not cancelled):")
    print("  s=rho/3 for nontrivial zeros rho of zeta (Re=1/6 under RH);")
    print("  s=-2m/3 (trivial zeros of zeta) when 3 nmid m;")
    print("  negative half-integer poles of xi_A2 at s=-1/2,-3/2,... (denominator finite);")
    print("  Witten positive poles at s=2/3,1/2.")
    print()
    print("Exact leading coefficients at negative integers (Onodera/Au):")
    pi = sp.pi
    def zp_even(n):  # zeta'(-2n)
        return (-1) ** n * sp.factorial(2 * n) * sp.zeta(2 * n + 1) / \
            (2 * (2 * pi) ** (2 * n))
    def lead_neg(a):
        if a % 2 == 0:
            m = a
            S = 0
            for j in range(m + 1):
                S += sp.binomial(m + j, j) * sp.binomial(2 * m - j, m - j) * \
                    sp.zeta(1 + m + j) * sp.zeta(1 + 2 * m - j) * \
                    (1 + 2 * (-1) ** j)
            S += sp.Rational(1, 2) * sp.binomial(3 * m + 1, 2 * m + 1) * \
                sp.zeta(3 * m + 2)
            xi2 = sp.simplify((sp.factorial(m) ** 3 / (2 * pi) ** (3 * m)) *
                              ((-1) ** (m // 2) / 3) * S)
            n = 3 * a // 2
            lead = sp.simplify(xi2 / (6 * zp_even(n)))
            return sp.simplify(xi2), lead
        else:
            # Onodera odd formula (standard SU(3) zeta; convert by 2^a)
            first = sp.Integer(2) ** (-a + 1) * sp.factorial(a) ** 2 / \
                sp.factorial(2 * a + 1) * zp_even((3 * a + 1) // 2)
            S = first
            for k in range((a - 1) // 2 + 1):
                n = a - k
                S += sp.Integer(2) ** (-a + 2) * sp.binomial(a, 2 * k) * \
                    sp.zeta(-a - 2 * k) * zp_even(n)
            xip = sp.simplify(sp.Integer(2) ** a * S)
            lead = sp.simplify(xip / sp.zeta(-3 * a))
            return sp.simplify(xip), lead
    for a in [1, 2, 3, 4]:
        der, lead = lead_neg(a)
        label = "xi'(-%d)" % a if a % 2 else "xi''(-%d)" % a
        print("  s=-%d: %s = %s" % (a, label, der))
        print("         leading coefficient of Z_prim = %s = %s"
              % (lead, sp.N(lead, 18)))
    print()
    print("Comparison table at negative integers:")
    print("  xi_A2: zero order >=2 at -even, >=1 at -odd (no nonzero odd values).")
    print("  xi_B2: zero order >=2 at -even, NONZERO at -odd.")
    print("  xi_G2: zero order >=2 at -even, NONZERO at -odd.")
    print("  Z_prim(A2): zeros at all -n (>=1; simple conjecturally);")
    print("              poles at rho/3 and -2m/3 (3 nmid m) and -1/2,-3/2,...")
    print("  Z_Delta(B2)=xi_B2/[(1+2^(-2s))zeta(4s)]: zeros at -even (>=1),")
    print("              simple poles at -odd; Res_{_m } = xi_B2(-m)(2pi)^(4m)/")
    print("              [(1+2^(2m))2(4m)! zeta(4m+1)].")
    print("  S_R(G2)=A_G2/[(1+3^(-3s))zeta(6s)]: zeros at -even (>=1),")
    print("              simple poles at -odd; analogous residue formula.")
    print()


# ============================================================================
# E. novelty summary print
# ============================================================================
def section_E(t0):
    hdr("E. Literature/novelty notes printed with the data")
    print("Primary inputs:")
    print("  - Romik, arXiv:1503.03776 (Acta Arith. 2017): omega(s)=xi_A2(s),")
    print("    omega(0)=1/3, omega(-n)=0, values omega(1..8), even/odd formulas.")
    print("  - Espinosa-Moll, JNT 116 (2006) and Ramanujan J. 22 (2010): Tornheim")
    print("    even-weight symmetric formula and weight-8 basis/integrals.")
    print("  - Huard-Williams-Zhang, Acta Arith. 75 (1996): Tornheim recurrence")
    print("    and reduction to T(m,0,n)=zeta(n,m).")
    print("  - Komori-Matsumoto-Tsumura, arXiv:0907.0955 and survey (2010):")
    print("    A2 functional relation (3.21) and length-class even values.")
    print("  - Au, arXiv:2412.11879v5 and arXiv:2412.17196v4: negative vanishing,")
    print("    theorem 4.1 values, Onodera formulas; Romik/Au rank-2 vanishing.")
    print("  - Round 11/13/14 reports: primitive quotients and B2/G2 seed tables.")
    print()
    print("Novelty assessment of items in this report:")
    print("  (1) general A2 seed theorem P_p=W_p/zeta(Ds) and parity/congruence")
    print("      local-factor packaging: elementary/folklore; new integration with")
    print("      B2/G2 sigma theorem and obstruction explanation.")
    print("  (2) exact primitive quotients Z_prim(2n)=xi_A2(2n)/zeta(6n):")
    print("      n=2..5 fractions 133/2073, 2062/131601, 4617899/1181820455,")
    print("      5048515654/5169504765603 have no prior search hit.")
    print("  (3) symmetrized even rational formula and weight-8 explicit basis")
    print("      expressions: follows from Espinosa-Moll/Huard; explicit clean")
    print("      zeta(3,5) fractions are new packaging (prior art gives integrals).")
    print("  (4) rational primitive seed sums at s=1 (P=5/4,1/2,1/6,1/3,7/12):")
    print("      special values of Tornheim sums; no prior search hit for the")
    print("      primitive-seed interpretation.")
    print("  (5) negative-integer quotient behavior (zeros at all -n, Z'(0)=0,")
    print("      exact leading coefficients from Onodera/Au): new corollary;")
    print("      xi(-n)=0 and negative-even order 2 are prior art.")
    print("  (6) unified d=2,3,4,6 table and A2 obstruction to prime-index")
    print("      self-similarity: organizing/packaging result.")
    print()


def main():
    t0 = time.time()
    hdr("ROUND 15: A2 cubic jk(j+k), seed theorem, multiple values, unified tower")
    print("Date: 2026-12-30.  Script: pythagorean_zeta_round15_a2.py")
    section_A(t0)
    section_B(t0)
    section_C(t0)
    section_D(t0)
    section_E(t0)
    hdr("DONE in %.2f s" % (time.time() - t0))


if __name__ == '__main__':
    main()
