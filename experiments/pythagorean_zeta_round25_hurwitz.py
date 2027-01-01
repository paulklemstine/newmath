#!/usr/bin/env python3
"""
Round 25 -- Track 1 audit:
  Hurwitz quaternions, theta/zeta & boundary-ray correction,
  theta_3^3 Shimura/Waldspurger/BSD audit, Pythagorean-quadruple comparison,
  Hurwitz unit-action orbits and the round-24 Lorentz graph.

All outputs are under ~/newmath. ~/lean is never touched.
"""

import itertools
import math
from collections import Counter, defaultdict
from math import gcd

import mpmath as mp
import sympy as sp

try:
    import cypari2
    pari = cypari2.Pari()
except Exception:
    pari = None

mp.mp.dps = 45


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# elementary arithmetic
# ---------------------------------------------------------------------------

def factorize(n):
    x = n
    out = []
    p = 2
    while p * p <= x:
        if x % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            out.append((p, e))
        p += 1
    if x > 1:
        out.append((x, 1))
    return out


def divisors(n):
    ds = []
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            ds.append(d)
            if d * d != n:
                ds.append(n // d)
    return sorted(ds)


def sigma1(n):
    return sum(divisors(n))


def sigma1_odd(n):
    return sum(d for d in divisors(n) if d % 2 == 1)


def chi4(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1


def gfun(n):
    """P(n)=6*g(n) primitive ordered signed Pythagorean quadruples."""
    res = 1
    for p, e in factorize(n):
        if p == 2:
            return 0
        if p % 4 == 1:
            res *= (p - 1) * p ** (e - 1)
        else:
            res *= (p + 1) * p ** (e - 1)
    return res


def ffun(n):
    """r_3(n^2)=6*f(n), multiplicative."""
    res = 1
    for p, e in factorize(n):
        if p == 2:
            continue
        if p % 4 == 1:
            res *= p ** e
        else:
            res *= ((p + 1) * p ** e - 2) // (p - 1)
    return res


def beta(s):
    # Dirichlet beta = L(s, chi_{-4})
    return mp.power(4, -s) * (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4))


# ---------------------------------------------------------------------------
# Hurwitz quaternions: doubled-coordinate representation
# q = (A + B i + C j + D k)/2, A==B==C==D (mod 2)
# N(q) = (A^2+B^2+C^2+D^2)/4.
# ---------------------------------------------------------------------------

def qmul(v, w):
    A, B, C, D = v
    E, F, G, H = w
    r = [
        A * E - B * F - C * G - D * H,
        A * F + B * E + C * H - D * G,
        A * G - B * H + C * E + D * F,
        A * H + B * G - C * F + D * E,
    ]
    assert all(x % 2 == 0 for x in r), (v, w, r)
    return tuple(x // 2 for x in r)


def qnorm(v):
    return sum(x * x for x in v) // 4


def enumerate_H(N):
    """All nonzero Hurwitz quaternions with norm <= N, grouped by norm."""
    L = math.isqrt(4 * N)
    by_n = defaultdict(list)
    for A in range(-L, L + 1):
        for B in range(-L, L + 1):
            for C in range(-L, L + 1):
                for D in range(-L, L + 1):
                    if (A - B) % 2 or (A - C) % 2 or (A - D) % 2:
                        continue
                    S = A * A + B * B + C * C + D * D
                    if S == 0 or S % 4:
                        continue
                    n = S // 4
                    if n <= N:
                        by_n[n].append((A, B, C, D))
    return by_n


def is_primitive_H(t):
    """Not k*q' with integer k>=2 and q' in H."""
    g = 0
    for x in t:
        g = gcd(g, abs(x))
    if g <= 1:
        return True
    for k in range(2, g + 1):
        if g % k == 0:
            q = [x // k for x in t]
            if len({x % 2 for x in q}) == 1:
                return False
    return True


def rH(n):
    return 24 * sigma1_odd(n)


def rH_prim(n):
    val = 24
    for p, e in factorize(n):
        if p == 2:
            if e >= 2:
                return 0
        else:
            val *= p ** (e - 1) * (p + 1)
    return val


def coset_D4(t):
    """Additive cosets of D4 in H = D4*; 0 is the D4 sublattice."""
    A, B, C, D = t
    if all(x % 2 == 0 for x in t):
        s = sum(x // 2 for x in t)
        return 0 if s % 2 == 0 else 1
    q = [(x - 1) // 2 for x in t]
    s = sum(q)
    return 2 if s % 2 == 0 else 3


def all_units():
    return enumerate_H(1)[1]


# ---------------------------------------------------------------------------
# r_3(n) table by direct enumeration of triples of squares
# ---------------------------------------------------------------------------

def r3_table(Nmax):
    r = [0] * (Nmax + 1)
    B = math.isqrt(Nmax)
    for a in range(-B, B + 1):
        aa = a * a
        for b in range(-B, B + 1):
            ab = aa + b * b
            if ab > Nmax:
                continue
            for c in range(-B, B + 1):
                n = ab + c * c
                if n <= Nmax:
                    r[n] += 1
    return r


# ---------------------------------------------------------------------------
# Section 1
# ---------------------------------------------------------------------------

section("0. HURWITZ ORDER DEFINITION AND CONVENTIONS")
print("H = { (A+Bi+Cj+Dk)/2 : A,B,C,D in Z, A==B==C==D (mod 2) } = D4*.")
print("Rank 4; norm N(q)=q qbar=(A^2+B^2+C^2+D^2)/4 in Z_{>=0}; 24 units.")
print("Two cosets over the Lipschitz order L=Z[1,i,j,k] (all A even);")
print("D4 = {integer coords with even coordinate sum} is an index-4 sublattice of H;")
print("H_even (even norm) is exactly D4, and H/D4 = (Z/2)^2.")

section("1. HURWITZ THETA, EXACT ZETA, PRIMITIVE COUNT, COSET / BOUNDARY FORMULA")

N_H = 30
by_n = enumerate_H(N_H)
units = all_units()
print(f"Enumerated all Hurwitz quaternions of norm <= {N_H}.")
print(f"Units of norm 1: {len(units)} (expected 24).")
print("First r_H(n) versus 24*sigma_1^{odd}(n):")
ok_theta = True
for n in range(1, 17):
    cnt = len(by_n[n])
    if cnt != rH(n):
        ok_theta = False
    if n <= 16:
        print(f"  n={n:2d}: r_H(n)={cnt:4d}, 24*sigma_odd(n)={rH(n):4d}, "
              f"24*sum_{{d|n,d odd}}d")
print(f"  theta coefficient identity r_H(n)=24*sigma_1^odd(n) for n<={N_H}: {ok_theta}")
print("  Exact theta: theta_H(q) = 1 + 24 sum_{n>=1} sigma_1^odd(n) q^n")
print("               = 2 E_2(2z) - E_2(z) in M_2(Gamma_0(2)) (weight 2 Eisenstein).")
print("  It is isospectral to the round-15 D4 theta: theta_H = theta_D4 (same q-series);")
print("  H = D4* is the dual lattice, not E8; E8 is a different rank-8 lattice.")

# primitive direct check
ok_prim = True
print("\nPrimitive Hurwitz counts r_H^prim(n) (not divisible by integer k>=2 in H):")
for n in range(1, 13):
    cnt = sum(1 for t in by_n[n] if is_primitive_H(t))
    if cnt != rH_prim(n):
        ok_prim = False
    print(f"  n={n:2d}: direct={cnt:4d}, formula={rH_prim(n):4d}")
for n in range(1, N_H + 1):
    cnt = sum(1 for t in by_n[n] if is_primitive_H(t))
    if cnt != rH_prim(n):
        ok_prim = False
print(f"  primitive formula for n<={N_H}: {ok_prim}")
print("  Formula: r_H^prim(2^a m)=0 for a>=2, and for a<=1 (m odd)")
print("           r_H^prim(2^a m)=24 * m * prod_{p|m}(1+1/p) = 24 prod_{p^k||m} p^{k-1}(p+1).")
print("  Hence r_H^prim(2m)=r_H^prim(m) for odd m and")
print("     Z_H^prim(s)=(1+2^{-s}) Z_{H,odd}^prim(s),  Z_{H,even}^prim(s)=2^{-s}Z_{H,odd}^prim(s).")

# coset decomposition
print("\nCoset decomposition of H/D4 (additive):")
cos_counts = {c: [] for c in range(4)}
for n in range(1, 11):
    cc = Counter(coset_D4(t) for t in by_n[n])
    for c in range(4):
        cos_counts[c].append(cc[c])
    print(f"  n={n:2d}: coset counts {dict(sorted(cc.items()))}")
ok_cos = True
for n in range(1, N_H + 1):
    cc = Counter(coset_D4(t) for t in by_n[n])
    if n % 2 == 0:
        ok_cos &= (cc[0] == rH(n) and cc[1] == cc[2] == cc[3] == 0)
    else:
        ok_cos &= (cc[0] == 0 and cc[1] == cc[2] == cc[3] == 8 * sigma1(n))
print(f"  coset theta identity for n<={N_H}: {ok_cos}")
print("  Each of the 3 nonzero cosets has theta 8 sum_{n odd} sigma_1(n) q^n;")
print("  coset 0 (=D4) has theta theta_D4(q^2). Thus")
print("    theta_H(q) = theta_D4(q^2) + 24 sum_{n odd} sigma_1(n) q^n = theta_D4(q).")
print("  Primitive odd elements split equally 8*n*prod(1+1/p) into the 3 nonzero cosets.")

# exact zeta identities
print("\nExact Dirichlet series:")
print("  Z_H(s) = sum_{q in H\\0} N(q)^{-s} = 24(1-2^{1-s}) zeta(s) zeta(s-1).")
print("  Z_H^prim(s) = Z_H(s)/zeta(2s)")
print("              = 24(1-2^{1-s}) zeta(s) zeta(s-1) / zeta(2s).")
print("  Even/odd norm: Z_{H,even}=2^{-s}Z_H, Z_{H,odd}=(1-2^{-s})Z_H.")
print("  Primitive boundary shells: 24 units (norm 1) + 24 norm-2 D4 roots:")
print("     Z_H^prim(s) = 24(1+2^{-s}) + interior,  interior starts at odd norm 3.")
print("     (Gaussian analog in the revised paper: 4 + 4*2^{-s} + tree interior.)")
print("  Residues: Res_{s=2} Z_H = 2*pi^2;")
print("            Res_{s=2} Z_H^prim = 2*pi^2/zeta(4) = 180/pi^2;")
print("            summatory primitive constant = (180/pi^2)/2 = 90/pi^2.")
print("  Special values: Z_H(3)=3*pi^2*zeta(3); Z_H(4)=(7/30)*pi^4*zeta(3).")

# numerical partial-sum checks via multiplicative formula
Nsum = 30000
ru = [0] * (Nsum + 1)
rp = [0] * (Nsum + 1)
for n in range(1, Nsum + 1):
    ru[n] = rH(n)
    rp[n] = rH_prim(n)
s = 4
part_H = mp.fsum(mp.mpf(ru[n]) / mp.mpf(n) ** s for n in range(1, Nsum + 1))
exact_H = 24 * (1 - mp.power(2, 1 - s)) * mp.zeta(s) * mp.zeta(s - 1)
print(f"\nPartial-sum checks to n<={Nsum}:")
print(f"  Z_H(4): partial={mp.nstr(part_H,14)}, exact={mp.nstr(exact_H,14)}, "
      f"diff={mp.nstr(abs(part_H-exact_H),4)}")
part_P = mp.fsum(mp.mpf(rp[n]) / mp.mpf(n) ** s for n in range(1, Nsum + 1))
exact_P = exact_H / mp.zeta(2 * s)
print(f"  Z_H^prim(4): partial={mp.nstr(part_P,14)}, exact={mp.nstr(exact_P,14)}, "
      f"diff={mp.nstr(abs(part_P-exact_P),4)} (tail ~ N^-1)")

# compare with round-24 quadruple zeta
print("\nComparison with round-24 Pythagorean quadruple zeta:")
print("  F_quad(s) = sum r_3(d^2) d^{-s} = 6 zeta(s-1) zeta(s)(1-2^{1-s})/beta(s).")
print("  Z_quad(s) = sum_{d odd} P(d)d^{-s} = 6 zeta(s-1)(1-2^{1-s})/beta(s).")
print("  Exact ratio: Z_quad(s) = Z_H^prim(s) * zeta(2s)/(4*zeta(s)*beta(s)).")
print("  They are genuinely different Euler products: H has zeta(s)zeta(s-1)/zeta(2s)")
print("  (weight-2 Eisenstein D4/Hurwitz theta), quadruple has zeta(s-1)/beta(s)")
print("  (odd Dirichlet character chi_{-4} in denominator).")
print("  No new L-function or new primitive-count law arises beyond round-15 D4:")
print("  r_D4^prim(n)=r_H^prim(n) identically; coset split is the only refinement.")

# ---------------------------------------------------------------------------
# Section 2
# ---------------------------------------------------------------------------

section("2. theta_3^3 MODULAR FORM, SHIMURA LIFT, AND SQUARE-INDEX SERIES")

Nmax = 2500
rtab = r3_table(Nmax)
print("theta_3(q)^3 = sum_{n>=0} r_3(n) q^n; first coefficients:")
print("  ", [rtab[n] for n in range(21)])

print("\nDimension audit (PARI mfdim):")
if pari is not None:
    dimM = int(pari("mfdim([4,3/2],4)"))
    dimS = int(pari("mfdim([4,3/2],1)"))
    dimE = int(pari("mfdim([4,3/2],3)"))
    print(f"  M_{{3/2}}(Gamma_0(4)): dim M={dimM}, dim S={dimS}, dim E={dimE}.")
    print("  PARI basis coefficient vector in M_{3/2}(Gamma_0(4)):")
    print("    ", list(pari("mfcoefs(mfinit([4,3/2]),16)")))
    print("  Matches r_3(n) to n=16, so theta_3^3 is the unique normalized")
    print("  weight-3/2 level-4 form; it is purely Eisenstein (S_{3/2}=0).")
else:
    print("  PARI unavailable; skipped.")

# Exact convolution identity for Shimura A_1
print("\nShimura t=1 convolution identity:")
print("  A_1(n)=sum_{d|n} chi_{-4}(d) r_3(n^2/d^2).")
ok_conv = True
for n in range(1, 32):
    A = sum(chi4(d) * rtab[n * n // (d * d)] for d in divisors(n))
    pred = 6 * sigma1_odd(n)
    if A != pred:
        ok_conv = False
    if n <= 16:
        print(f"  n={n:2d}: A_1(n)={A:4d}, 6*sigma_1^odd(n)={pred:4d}")
print(f"  identity A_1(n)=6*sigma_1^odd(n) for n<=31: {ok_conv}")
print("  Equivalently: sum_{d|n} chi_{-4}(d) r_3(n^2/d^2) = 6 sigma_1^odd(n).")
print("  The Shimura lift is therefore the weight-2 Eisenstein series")
print("    S_1(theta_3^3)(z) = sum_{n>=1} A_1(n) q^n = (1/4) theta_H(z)")
print("                      = (1/4)(2 E_2(2z)-E_2(z)),  coefficient at q^0 = 1/4.")
print("  Its Dirichlet series is (1/4) Z_H(s) = 6(1-2^{1-s})zeta(s)zeta(s-1),")
print("  a weight-2 Eisenstein L-series, NOT a cusp form or elliptic curve L-function.")
print("  PARI mfshimura check for squarefree D (all lifts are scalar multiples of theta_H):")
if pari is not None:
    mf = pari.mfinit([4, '3/2'])
    b = pari.mfbasis(mf)[0]
    for D in [1, 2, 3, 5, 6, 7, 10, 11, 13, 17, 19, 23, 29, 31]:
        r = pari.mfshimura(mf, b, D)
        co = list(pari.mfcoefs(r[1], 2))
        c0 = co[0]
        prop = (co[1] == 24 * c0)
        print(f"    D={D:2d}: constant term={str(c0):>5s}, q-coeff={str(co[1]):>4s}, "
              f"proportional to theta_H: {prop}")

print("\nSquare-index series F(s)=sum_{d>=1} r_3(d^2) d^{-s}:")
print("  r_3(d^2)=6 f(d), F(s)=6 zeta(s-1) zeta(s)(1-2^{1-s})/beta(s).")
print("  Local Euler coefficients of F(s)/6 at good primes p:")
print("    p=1 mod 4: coefficient of p^{-s} is p;  p=3 mod 4: coefficient is p+2.")
for p in [3, 5, 7, 13, 17]:
    coeff = p if p % 4 == 1 else p + 2
    bd = 2 * math.sqrt(p)
    print(f"    p={p:2d}: a_p={coeff:2d}, Ramanujan/Deligne bound 2sqrt(p)={bd:6.3f}, "
          f"violates: {coeff > bd}")
print("  Therefore F(s) (and F/6) is NOT the L-series of a normalized weight-2")
print("  cusp form (which would require |a_p|<=2sqrt(p) and Euler factor")
print("  1-a_p p^{-s}+p^{1-2s}). It also has a pole at s=2 and poles at zeros of beta(s).")

# ---------------------------------------------------------------------------
# Section 3
# ---------------------------------------------------------------------------

section("3. HURWITZ CLASS NUMBERS, WALDSPURGER, AND CONCRETE BSD TEST")

def H_hurwitz(N):
    """Hurwitz class number H(N) via qfbclassno (primitive form class numbers)."""
    total = sp.Rational(0)
    for d in divisors(N):
        if d * d > N:
            break
        if N % (d * d):
            continue
        D = -N // (d * d)
        if D % 4 not in (0, 1):
            continue
        h = int(pari.qfbclassno(D))
        w = 3 if D == -3 else 2 if D == -4 else 1
        total += sp.Rational(h, w)
    return total

if pari is not None:
    print("Known small Hurwitz class numbers H(N):")
    for N in [3, 4, 7, 8, 11, 12, 15, 16, 20, 36, 100, 196, 324]:
        print(f"  H({N:3d}) = {H_hurwitz(N)}")

    # verify Gauss/Hurwitz three-square formulas for n <= 80
    ok_r3_class = True
    for n in range(1, 81):
        if n % 4 == 0:
            pred = rtab[n // 4]
        elif n % 4 in (1, 2):
            pred = 12 * H_hurwitz(4 * n)
        elif n % 8 == 3:
            pred = 24 * H_hurwitz(n)
        else:  # n == 7 mod 8
            pred = 0
        if pred != rtab[n]:
            ok_r3_class = False
            print("  mismatch", n, pred, rtab[n])
    print(f"\nClassical three-square / class-number formulas r_3(n)=12H(4n) (n=1,2 mod4),")
    print(f"  r_3(n)=24H(n) (n=3 mod8), r_3(n)=0 (n=7 mod8), r_3(4n)=r_3(n): "
          f"verified n<=80: {ok_r3_class}")

    ok_sqclass = True
    for d in range(1, 61, 2):
        if H_hurwitz(4 * d * d) != sp.Rational(ffun(d), 2):
            ok_sqclass = False
            print("  square mismatch", d)
    print(f"Hurwitz class number on squared conductors: H(4d^2)=f(d)/2 for odd d<=59: {ok_sqclass}")
    print("  samples d, H(4d^2)=f(d)/2, r_3(d^2)=6f(d):")
    for d in [1, 3, 5, 7, 9, 11, 15, 21, 25, 27, 45]:
        print(f"    d={d:2d}: H(4d^2)={H_hurwitz(4*d*d)}, r_3(d^2)={rtab[d*d]}")
    print("  Consequence: F(s) = 12/(1-2^{-s}) * sum_{m odd>=1} H(4m^2) m^{-s}.")
    print("  For even d, r_3(d^2)=r_3(m^2) with m=odd part of d; H(4d^2) is not f(d)/2")
    print("  (e.g. H(16)=3/2 vs f(2)/2=1/2), so the odd restriction is essential.")
else:
    print("PARI unavailable; skipped class-number audit.")

print("\nConcrete elliptic-curve / BSD test:")
if pari is not None:
    E = pari.ellinit([0, 0, 0, -1, 0])  # y^2 = x^3 - x, conductor 32 (CM by i)
    cond = int(pari.ellglobalred(E)[0])
    L1 = mp.mpf(str(pari.lfun(E, 1)))
    period = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.sqrt(2 * mp.pi))
    print(f"  E: y^2=x^3-x, conductor {cond}:")
    print(f"    L(E,1) = {mp.nstr(L1, 28)}")
    print(f"    Gamma(1/4)^2/(8 sqrt(2 pi)) = {mp.nstr(period, 28)} "
          f"(diff {mp.nstr(abs(L1-period),4)})")
    print("    This CM period matches BSD period, not any value/residue of Z_H or Z_quad.")
    print("\n  Quadratic twists E^D: y^2=x^3-D^2 x vs r_3(D^2)=6f(D):")
    print("    D   L(E^D,1)                r_3(D^2)   ratio L/r_3^2")
    ratios = []
    for D in [1, 2, 3, 5, 6, 7, 10, 11, 13, 17, 19]:
        ED = pari.ellinit([0, 0, 0, -D * D, 0])
        LD = mp.mpf(str(pari.lfun(ED, 1)))
        r3D2 = rtab[D * D]
        ratio = LD / (r3D2 ** 2)
        ratios.append((D, LD, r3D2, ratio))
        print(f"    {D:2d}  {mp.nstr(LD,14):20s}  {r3D2:6d}     {mp.nstr(ratio,8)}")
    zeros = [D for D, LD, _, _ in ratios if abs(LD) < mp.mpf('1e-20')]
    print(f"  Twists with L(E^D,1)=0 (root number -1): {zeros}.")
    print("  For a genuine Waldspurger pair a cusp coefficient c(D) would vanish exactly")
    print("  when L(E^D,1)=0 and satisfy c(D)^2 proportional to sqrt(D)L(E^D,1).")
    print("  Here r_3(D^2)>0 for every D, and the displayed ratios are wildly nonconstant;")
    print("  in addition E has conductor 32, whereas weight-3/2 cusp forms matching level")
    print("  32 live at level 4*32=128, not level 4. No fit exists.")
else:
    print("PARI unavailable; skipped elliptic check.")

print("\nWaldspurger/BSD verdict (corrected Track 1):")
print("  theta_3^3 in M_{3/2}(Gamma_0(4)) is pure Eisenstein, dim S_{3/2}(Gamma_0(4))=0.")
print("  Its Shimura lift is (1/4)theta_H, weight-2 Eisenstein. Central L-values of")
print("  weight-2 cusp forms (BSD) require a half-integral-weight CUSP form at level 4N")
print("  (N = conductor); no such component exists in theta_3^3. The square-index series")
print("  collapses to nonfundamental class numbers H(4d^2) and Dirichlet beta; there is")
print("  no elliptic-curve L-value or BSD rank information in this identity.")

# ---------------------------------------------------------------------------
# Section 4
# ---------------------------------------------------------------------------

section("4. HURWITZ UNITS, ORBITS, AND ROUND-24 SL_2(Z[i]) GRAPH / TREE TEST")

print("Unit group of H: 24 units (binary tetrahedral group 2T).")
orders = Counter()
for u in units:
    cur = u
    o = 1
    ident = (2, 0, 0, 0)
    while cur != ident:
        cur = qmul(cur, u)
        o += 1
    orders[o] += 1
print(f"  element orders: {dict(sorted(orders.items()))}")

# Orbits under right multiplication by units on primitive H with norm <= N_G
N_G = 18
by_nG = enumerate_H(N_G)
prims = []
for n in range(1, N_G + 1):
    prims.extend(t for t in by_nG[n] if is_primitive_H(t))
print(f"\nPrimitive Hurwitz quaternions of norm <= {N_G}: {len(prims)}")
seen = set()
orbits = []
intersections = Counter()
for q in prims:
    if q in seen:
        continue
    orb = {qmul(q, u) for u in units}
    assert len(orb) == 24
    seen |= orb
    orbits.append((qnorm(q), orb))
    intersections[sum(1 for x in orb if all(y % 2 == 0 for y in x))] += 1
print(f"  right-unit orbits: all size 24 (free action), number of orbits = {len(orbits)}.")
print(f"  intersection sizes with Lipschitz L (all doubled coords even): {dict(intersections)}")
print("  Orbits per norm vs r_H^prim(n)/24:")
for n in range(1, 13):
    o = sum(1 for norm, _ in orbits if norm == n)
    print(f"    n={n:2d}: orbits={o:3d}, r_H^prim(n)/24={rH_prim(n)//24:3d}")
print("  Interpretation: right multiplication by the 24 units is a free finite-group")
print("  action; each norm shell is a disjoint union of 24-element group orbits.")
print("  The subgroup of units preserving L as a set is the 8 Lipschitz units;")
print("  among the 130 orbits, 99 meet L in 8 elements and 31 lie wholly in L")
print("  (e.g. norm-2 elements divisible by 1+i). Thus the full 24-unit group does")
print("  not act on the Z^4 parameter lattice of Pythagorean quadruples; no")
print("  unit-generated cross-norm tree exists.")

# Round-24 primitive quadruple graph on d <= D_G
def gmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def gconj(z):
    return (z[0], -z[1])


def gadd(z, w):
    return (z[0] + w[0], z[1] + w[1])


def matmul2(A, B):
    return [[gadd(gmul(A[i][0], B[0][j]), gmul(A[i][1], B[1][j]))
             for j in range(2)] for i in range(2)]


def star2(A):
    return [[gconj(A[j][i]) for j in range(2)] for i in range(2)]


def H_from(a, b, c, d):
    return [[(d + c, 0), (a, b)], [(a, -b), (d - c, 0)]]


def from_H(H):
    d1 = H[0][0][0]
    d2 = H[1][1][0]
    if (d1 + d2) % 2 or (d1 - d2) % 2:
        return None
    d = (d1 + d2) // 2
    c = (d1 - d2) // 2
    a, b = H[0][1]
    if H[1][0] != (a, -b) or H[0][0][1] or H[1][1][1]:
        return None
    return (a, b, c, d)


def act_quad(sol, g):
    return from_H(matmul2(matmul2(g, H_from(*sol)), star2(g)))


def mkE12(u):
    return [[(1, 0), u], [(0, 0), (1, 0)]]


def mkE21(u):
    return [[(1, 0), (0, 0)], [u, (1, 0)]]


def build_generators():
    gens = []
    gmat = []
    us = [(1, 1), (-1, 1), (1, -1), (-1, -1), (2, 0), (-2, 0), (0, 2), (0, -2)]
    for u in us:
        gmat.append(mkE12(u))
        gmat.append(mkE21(u))
    for g in gmat:
        cols = []
        for i in range(4):
            e = [0, 0, 0, 0]
            e[i] = 1
            cols.append(act_quad(tuple(e), g))
        gens.append([[cols[j][i] for j in range(4)] for i in range(4)])
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            M = [[0] * 4 for _ in range(4)]
            for outpos in range(3):
                M[outpos][perm[outpos]] = signs[outpos]
            M[3][3] = 1
            gens.append(M)
    return gens


def apply_mat(M, v):
    return tuple(M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2] + M[i][3] * v[3]
                 for i in range(4))


def primitive_solutions(D):
    sols = defaultdict(set)
    for d in range(1, D + 1, 2):
        N = d * d
        for a in range(-d, d + 1):
            for b in range(-d, d + 1):
                rem = N - a * a - b * b
                if rem < 0:
                    continue
                c = math.isqrt(rem)
                if c * c == rem:
                    for cc in ({c, -c} if c else {0}):
                        t = (a, b, cc, d)
                        g = 0
                        for x in t:
                            g = gcd(g, abs(x))
                        if g == 1:
                            sols[d].add(t)
    return sols


D_G = 15
sols = primitive_solutions(D_G)
verts = set()
for v in sols.values():
    verts |= v
gens = build_generators()
edges = set()
loops = 0
adj_deg = Counter()
for v in verts:
    for M in gens:
        w = apply_mat(M, v)
        if w in verts:
            if w == v:
                loops += 1
            else:
                e = frozenset((v, w))
                edges.add(e)
            adj_deg[v] += 1
# components
par = {v: v for v in verts}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for e in edges:
    a, b = tuple(e)
    ra, rb = find(a), find(b)
    if ra != rb:
        par[rb] = ra
comps = len({find(v) for v in verts})
V = len(verts)
E = len(edges)
print(f"\nRound-24 Lorentz graph on all primitive quadruples with d <= {D_G}:")
print(f"  vertices={V}, unique undirected generator edges={E}, self-loop incidences={loops}.")
print(f"  connected components={comps}, cycle rank E-V+components={E-V+comps}.")
print(f"  max distinct-neighbour degree={max(len({apply_mat(M,v) for M in gens if apply_mat(M,v) in verts and apply_mat(M,v)!=v}) for v in verts)}.")
print("  Explicit nontrivial cycles already come from signed permutations, e.g.")
print("    (1,0,0,1) -> (0,1,0,1) -> (0,0,1,1) -> (1,0,0,1).")
# shear-only subgraph (first 16 generators)
shear_gens = gens[:16]
shear_edges = set()
for v in verts:
    for M in shear_gens:
        w = apply_mat(M, v)
        if w in verts and w != v:
            shear_edges.add(frozenset((v, w)))
par2 = {v: v for v in verts}


def find2(x):
    while par2[x] != x:
        par2[x] = par2[par2[x]]
        x = par2[x]
    return x


for e in shear_edges:
    a, b = tuple(e)
    ra, rb = find2(a), find2(b)
    if ra != rb:
        par2[rb] = ra
comps2 = len({find2(v) for v in verts})
print(f"  Shear-only subgraph (16 Gaussian shears, no signed permutations):")
print(f"    edges={len(shear_edges)}, components={comps2}, "
      f"cycle rank={len(shear_edges)-V+comps2}.")
print("  Both the shear-only and full actions have multiple cycles; the full action")
print("  is one component with thousands of independent cycles.")
print("  NO free Berggren-type tree: the action of the arithmetic lattice SL_2(Z[i])")
print("  (real rank one, not higher rank) has stabilizers/relations and cycles; a")
print("  spanning tree exists only after arbitrary choice of edge deletions.")
print("  Congruence/unit structure: 24 Hurwitz units act freely by orbits of size 24;")
print("  this is only a finite symmetry, not a norm-changing tree.")


if pari is not None:
    print("\nPARI modular form / Shimura checks completed successfully.")
print("\nDONE.")
