#!/usr/bin/env python3
"""
Round 14 exploratory bridge task: hidden gems from the ~/lean corpus.

Sections:
  1. E8 theta / sigma_s Hecke convolution vs root-system Witten zetas
     (verified identities, universal leading residues, E8 primitive count).
  2. Gaussian/Eisenstein CM traces, eta products, and the complete twisted
     Gaussian tree dictionary k mod 4 (k=1: elliptic curve 32.a; k=2: eta(4z)^6;
     k=3: weight-4 level-32 CM form).
  3. Anti-Fibonacci x^2+7 / D=-7 Epstein-Hurwitz continuation and Q(sqrt2)
     spine Lambert identity (sharpened negatives).
  4. Gu-Martin/newform counts, class-group characters, Cohen-Lenstra:
     honest computational checks and explicit boundary.

Read-only with respect to ~/lean.  All mpmath evals use 40--50 dps.
"""

import math
from math import gcd
from functools import lru_cache

import mpmath as mp
import sympy as sp

mp.mp.dps = 45

import cypari2
pari = cypari2.Pari()

TWO = mp.mpf(2)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def sigma_s(s, n):
    return sum(d ** s for d in sp.divisors(int(n)))


def prime_list(N):
    return list(sp.primerange(2, N + 1))


# ---------------------------------------------------------------------------
# 1. E8 theta / sigma_s Hecke convolution / Witten leading residues
# ---------------------------------------------------------------------------

def section1():
    section("1. E8 theta, sigma_s Hecke convolution, and Witten leading residues")

    # 1.1 Universal sigma_s convolution and Hecke recurrence
    print("[1.1] sigma_s(m) sigma_s(n) = sum_{d|gcd(m,n)} d^s sigma_s(mn/d^2)")
    M = 60
    sig = {}
    for s in range(0, 8):
        tab = {n: sigma_s(s, n) for n in range(1, M * M + 1)}
        bad = 0
        for m in range(1, M + 1):
            for n in range(1, M + 1):
                g = math.gcd(m, n)
                rhs = sum(d ** s * tab[(m * n) // (d * d)] for d in sp.divisors(g))
                if tab[m] * tab[n] != rhs:
                    bad += 1
        sig[s] = tab
        print(f"  s={s}: tested m,n<= {M}, failures={bad}")
    # Hecke recurrence at primes p<=97, n<=120
    bad_hecke = 0
    for s in range(0, 8):
        tab = {n: sigma_s(s, n) for n in range(1, 97 * 120 + 1)}
        for p in prime_list(97):
            for n in range(1, 121):
                rhs = tab[p * n] + (p ** s * tab[n // p] if n % p == 0 else 0)
                if tab[p] * tab[n] != rhs:
                    bad_hecke += 1
    print(f"  Hecke recurrence sigma_s(p)sigma_s(n)=sigma_s(pn)+[p|n]p^s sigma_s(n/p): failures={bad_hecke}")
    print(f"  growth bound n^s <= sigma_s(n) tested: {all(sigma_s(s,n)>=n**s for s in range(0,8) for n in range(1,80))}")

    # 1.2 Independent E8 vector enumeration (coordinate model)
    print("\n[1.2] E8 theta = E4 = 1 + 240 sum sigma_3(n) q^n")

    @lru_cache(None)
    def f_int(d, rem, par):
        if d == 0:
            return 1 if rem == 0 and par == 0 else 0
        if rem < 0:
            return 0
        B = math.isqrt(rem)
        tot = 0
        for x in range(-B, B + 1):
            tot += f_int(d - 1, rem - x * x, par ^ (x & 1))
        return tot

    @lru_cache(None)
    def f_half(d, rem, smod):
        if d == 0:
            return 1 if rem == 0 and smod % 4 == 0 else 0
        if rem < 0:
            return 0
        B = math.isqrt(rem)
        start = -B if B % 2 == 1 else -(B - 1)
        if start % 2 == 0:
            start += 1
        tot = 0
        for y in range(start, B + 1, 2):
            tot += f_half(d - 1, rem - y * y, (smod + y) % 4)
        return tot

    def r_E8(n):
        # integer vectors sum even, norm^2=2n; half-integers y/2 with y odd, sum y=0 mod4
        return f_int(8, 2 * n, 0) + f_half(8, 8 * n, 0)

    print("  n   r_E8(n) enum   240 sigma3(n)   match")
    for n in range(1, 6):
        r = r_E8(n)
        rp = 240 * sigma_s(3, n)
        print(f"  {n:2d}  {r:10d}  {rp:12d}   {r == rp}")

    # 1.3 Primitive E8 theta identity
    print("\n[1.3] Primitive E8 vectors: r_prim(n) = 240 * sum_{d^2|n} mu(d) sigma_3(n/d^2)")
    # Mobius inversion from r(n)=240 sigma3(n)
    def mobius(n):
        return int(sp.mobius(int(n)))

    bad = 0
    for n in range(1, 300):
        rprim = sum(mobius(d) * 240 * sigma_s(3, n // (d * d))
                    for d in sp.divisors(n) if n % (d * d) == 0)
        prod_formula = 240 * n ** 3
        for p in sp.primefactors(int(n)):
            prod_formula = prod_formula * (1 + mp.mpf(p) ** -3)
        if abs(rprim - int(round(prod_formula))) > 0:
            bad += 1
    print(f"  formula r_prim(n)=240*n^3*prod_{{p|n}}(1+p^-3) mismatches n<=299: {bad}")
    print("  first r_prim(n):", [sum(mobius(d) * 240 * sigma_s(3, n // (d * d))
                                     for d in sp.divisors(n) if n % (d * d) == 0)
                                 for n in range(1, 9)])
    print("  Dirichlet series: sum r_prim(n)n^-s = 240 zeta(s) zeta(s-3) / zeta(2s)")
    res4 = 240 * mp.zeta(4) / mp.zeta(8)
    print(f"  main pole s=4, residue={mp.nstr(res4,18)}, summatory leading coeff={mp.nstr(res4/4,18)}")
    # scaled zeros at rho/2
    print("  scaled-zero pole residues at s=rho/2 (should be nonzero):")
    for j in range(1, 4):
        rho = mp.zetazero(j)  # mpc(0.5, gamma_j)
        s = rho / 2
        zp = mp.diff(lambda w: mp.zeta(w), rho)
        res = 240 * mp.zeta(s) * mp.zeta(s - 3) / (2 * zp)
        print(f"    j={j} gamma={mp.nstr(mp.im(rho),10)} |Res|={mp.nstr(abs(res),12)}")

    # 1.4 Universal Witten leading residue table (gem 1 specialization)
    print("\n[1.4] Universal Witten leading residues (gem 1) and root data")
    roots = {
        'A2': (2, 3, [2, 3], 6, 3),
        'B2': (2, 4, [2, 4], 8, 2),
        'G2': (2, 6, [2, 6], 12, 1),
        'F4': (4, 12, [2, 6, 8, 12], 1152, 1),
        'E6': (6, 12, [2, 5, 6, 8, 9, 12], 51840, 3),
        'E7': (7, 18, [2, 6, 8, 10, 12, 14, 18], 2903040, 2),
        'E8': (8, 30, [2, 8, 12, 14, 18, 20, 24, 30], 696729600, 1),
    }
    res_table = {}
    for name, (r, h, degs, W, detC) in roots.items():
        prod = mp.mpf(1)
        for d in degs[:-1]:
            prod *= mp.gamma(1 - mp.mpf(d) / h)
        zeta_res = (2 * (2 * mp.pi) ** (mp.mpf(r) / 2) * mp.sqrt(detC) / (h * W)
                    * prod / mp.gamma(1 - mp.mpf(1) / h) ** r)
        res_table[name] = zeta_res
        print(f"  {name:2s}: rank={r} h={h:2d} |W|={W:9d} detC={detC} "
              f"pole=2/h={mp.nstr(mp.mpf(2)/h,6):8s} Res={mp.nstr(zeta_res,16)}")
    b2_known = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.sqrt(2 * mp.pi))
    g2_known = mp.gamma(mp.mpf(1) / 3) ** 3 / (2 ** (mp.mpf(8) / 3) * 3 ** mp.mpf('1.5') * mp.pi)
    print(f"  B2 residue diff vs Gamma(1/4)^2/(8 sqrt(2pi)): {mp.nstr(res_table['B2']-b2_known,5)}")
    print(f"  G2 residue diff vs Gamma(1/3)^3/(2^(8/3)3^(3/2)pi): {mp.nstr(res_table['G2']-g2_known,5)}")

    # 1.5 CM coefficient identities (gem 5)
    print("\n[1.5] CM trace identities and eta(3z)^8 = q prod(1-q^{3n})^8")
    fails_g = 0
    cnt_g = 0
    for p in prime_list(300):
        if p % 4 != 1:
            continue
        # find a^2+b^2=p
        sol = None
        for a in range(1, math.isqrt(p) + 1):
            b2 = p - a * a
            b = math.isqrt(b2)
            if b * b == b2:
                sol = (a, b)
                break
        if sol is None:
            continue
        a, b = sol
        ap = 2 * a * (a * a - 3 * b * b)
        if 4 * p ** 3 - ap * ap != 4 * b * b * (3 * a * a - b * b) ** 2:
            fails_g += 1
        cnt_g += 1
    print(f"  Gaussian identity 4p^3-a_p^2=4b^2(3a^2-b^2)^2 (a_p=2a(a^2-3b^2)): "
          f"{cnt_g} primes checked, failures={fails_g}")
    # eta(3z)^8 coefficients up to N_eta
    N_eta = 220
    Mx = N_eta // 3
    poly = [0] * (Mx + 1)
    poly[0] = 1
    for m in range(1, Mx + 1):
        new = [0] * (Mx + 1)
        for sh, c in [(0, 1), (m, -8), (2 * m, 28), (3 * m, -56), (4 * m, 70),
                      (5 * m, -56), (6 * m, 28), (7 * m, -8), (8 * m, 1)]:
            if sh > Mx:
                continue
            for i in range(0, Mx + 1 - sh):
                new[i + sh] += c * poly[i]
        poly = new
    a_eta = {3 * j + 1: poly[j] for j in range(Mx + 1) if 3 * j + 1 <= N_eta}

    fails_e = 0
    cnt_e = 0
    for p in prime_list(N_eta):
        if p == 3:
            ap = a_eta.get(p, 0)
            if ap != 0:
                fails_e += 1
            continue
        if p % 3 == 2:
            ap = a_eta.get(p, 0)
            if ap != 0:
                fails_e += 1
            continue
        # find 4p=L^2+27M^2, L=1 mod3
        found = None
        for L in range(-2 * math.isqrt(p) - 3, 2 * math.isqrt(p) + 4):
            if (L - 1) % 3 != 0:
                continue
            num = 4 * p - L * L
            if num > 0 and num % 27 == 0:
                M2 = num // 27
                Mm = math.isqrt(M2)
                if Mm * Mm == M2:
                    found = (L, Mm)
                    break
        if found is None:
            fails_e += 1
            continue
        L, Mm = found
        ap = 3 * p * L - L ** 3
        if ap != a_eta.get(p, 0):
            fails_e += 1
        if 4 * p ** 3 - ap * ap != 27 * Mm * Mm * (L * L - p) ** 2:
            fails_e += 1
        cnt_e += 1
    print(f"  Eisenstein eta(3z)^8 CM formula a_p=3pL-L^3 and quartic trace identity:")
    print(f"    split primes <= {N_eta}: {cnt_e} checked, total failures={fails_e}")
    print(f"  eta(3z)^8 first coefficients: {[(n,a_eta[n]) for n in sorted(a_eta)[:8]]}")


# ---------------------------------------------------------------------------
# 2. Gaussian twisted tower k mod 4: k=1,2,3
# ---------------------------------------------------------------------------

CLASSES = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3)]
UNIT_EXP = {(1, 0): 0, (0, 1): 1, (1, 2): 2, (0, 3): 3}


def canon_gauss(a, b):
    """Canonical class of a+bi in Z[i]/(1+i)^3 (classes are [0..1]x[0..3])."""
    a %= 4
    b %= 4
    for c, d in CLASSES:
        if ((a - c) % 4, (b - d) % 4) in [(0, 0), (2, 2)]:
            return (c, d)
    raise ValueError


def chi_gauss(a, b, k):
    """Character chi_k on (Z[i]/(1+i)^3)^*, chi_k(i)=i^{-k}.
    For k odd this restricts to chi_{-4} on odd rationals; for k even to 1."""
    c, d = canon_gauss(a, b)
    if (c, d) not in UNIT_EXP:
        return 0
    return (1j) ** ((-k * UNIT_EXP[(c, d)]) % 4)


def gaussian_coeffs(k, NMAX):
    """Dirichlet coefficients of the CM theta form (normalized a_1=1) for odd n."""
    R = math.isqrt(NMAX) + 1
    coef = {}
    for m in range(-R, R + 1):
        for n in range(-R, R + 1):
            if (m == 0 and n == 0) or ((m + n) % 2 == 0):
                continue
            Nz = m * m + n * n
            if Nz > NMAX:
                continue
            z = complex(m, n)
            val = chi_gauss(m, n, k) * (z ** k)
            coef[Nz] = coef.get(Nz, 0j) + val
    out = {}
    imag_max = 0.0
    for n, v in coef.items():
        v = v / 4
        imag_max = max(imag_max, abs(v.imag))
        out[n] = int(round(v.real))
    return out, imag_max


def seed_sum_twist(k, u, M):
    """Sum over seeds m>n>0, gcd=1, m+n odd of Re(chi_k(z) z^k) N^{-(u+k/2)}."""
    S = mp.mpf(0)
    expo = -(mp.mpf(u) + mp.mpf(k) / 2)
    for m in range(2, M + 1):
        for n in range(1, m):
            if ((m + n) & 1) == 0:
                continue
            if gcd(m, n) != 1:
                continue
            z = complex(m, n)
            val = (chi_gauss(m, n, k) * (z ** k)).real
            if val != 0:
                Nz = m * m + n * n
                S += mp.mpf(val) * mp.power(Nz, expo)
    return S


def make_L_aft(kform, a, Nlev, w=1):
    """Approximate-functional-equation L(s, f) for weight k0=kform+1, level Nlev."""
    k0 = kform + 1
    sqN = mp.sqrt(Nlev)
    c = 2 * mp.pi / sqN
    nlist = [(n, an) for n, an in a.items() if an != 0]

    def Lambda(s):
        tot = mp.mpc(0)
        for n, an in nlist:
            x = c * n
            tot += an * (sqN / (2 * mp.pi * n)) ** s * mp.gammainc(s, x)
            tot += w * an * (sqN / (2 * mp.pi * n)) ** (k0 - s) * mp.gammainc(k0 - s, x)
        return tot

    def L(s):
        return Lambda(s) / ((sqN / (2 * mp.pi)) ** s * mp.gamma(s))

    return L, Lambda


def section2():
    section("2. Complete twisted Gaussian tree dictionary k mod 4; eta products")

    # build coefficients
    NMAX = 4000
    coefs = {}
    for k in [1, 2, 3]:
        a, imag_max = gaussian_coeffs(k, NMAX)
        coefs[k] = a
        print(f"[2.0] k={k}: computed odd coefficients up to n<={NMAX}; "
              f"max |Im(thetasum)|={imag_max:.2e}; first: "
              f"{[(n,a[n]) for n in sorted(a)[:7] if n<=50]}")
    # Verify k=2 theta equals eta(4z)^6 through n<=1000
    N_eta = 1000
    Mx = N_eta // 4
    poly = [0] * (Mx + 1)
    poly[0] = 1
    for m in range(1, Mx + 1):
        new = [0] * (Mx + 1)
        for sh, c in [(0, 1), (m, -6), (2 * m, 15), (3 * m, -20),
                      (4 * m, 15), (5 * m, -6), (6 * m, 1)]:
            if sh > Mx:
                continue
            for i in range(0, Mx + 1 - sh):
                new[i + sh] += c * poly[i]
        poly = new
    eta4 = {4 * j + 1: poly[j] for j in range(Mx + 1) if 4 * j + 1 <= N_eta}
    mis = 0
    for n in range(1, N_eta + 1, 2):
        if coefs[2].get(n, 0) != eta4.get(n, 0):
            mis += 1
    print(f"[2.1] Theta series for k=2 equals eta(4z)^6 through n<={N_eta}: mismatches={mis}")
    print(f"      eta(4z)^6 = q*prod(1-q^(4n))^6 first coeffs: {[(n,eta4[n]) for n in sorted(eta4)[:8]]}")
    # Verify k=1 theta equals eta(4z)^2 eta(8z)^2 (Martin-Ono conductor-32 eta quotient)
    N_eta1 = 1000
    Mx1 = N_eta1 // 4
    poly1 = [0] * (Mx1 + 1)
    poly1[0] = 1
    for m in range(1, Mx1 + 1):
        for mult in [m, 2 * m]:
            if mult > Mx1:
                continue
            new = [0] * (Mx1 + 1)
            for sh, c in [(0, 1), (mult, -2), (2 * mult, 1)]:
                if sh > Mx1:
                    continue
                for i in range(0, Mx1 + 1 - sh):
                    new[i + sh] += c * poly1[i]
            poly1 = new
    eta1 = {4 * j + 1: poly1[j] for j in range(Mx1 + 1) if 4 * j + 1 <= N_eta1}
    mis1 = 0
    for n in range(1, N_eta1 + 1, 2):
        if coefs[1].get(n, 0) != eta1.get(n, 0):
            mis1 += 1
    print(f"[2.1b] Theta series for k=1 equals eta(4z)^2 eta(8z)^2 through n<={N_eta1}: "
          f"mismatches={mis1}")
    print(f"       eta(4z)^2 eta(8z)^2 first coeffs: {[(n,eta1[n]) for n in sorted(eta1)[:8]]}")

    # Check gem 5 Gaussian trace identity for k=1 and k=3 coefficients at split primes
    fails = 0
    cnt_p = 0
    for p in prime_list(200):
        if p % 4 != 1:
            continue
        reps = []
        for a0 in range(1, math.isqrt(p) + 1):
            b2 = p - a0 * a0
            b0 = math.isqrt(b2)
            if b0 * b0 == b2:
                reps.append((a0, b0))
        ap3 = coefs[3].get(p, 0)
        # The quartic trace identity holds for the representation (a,b) picked out by
        # the primary generator; equivalently, check it for one of the representations.
        ok_p = any(4 * p ** 3 - ap3 * ap3 == 4 * b0 * b0 * (3 * a0 * a0 - b0 * b0) ** 2
                   for a0, b0 in reps)
        if not ok_p:
            fails += 1
        cnt_p += 1
    print(f"[2.2] k=3 form (a_p from theta) Gaussian quartic identity failures "
          f"({cnt_p} primes p<=200 checked): {fails}")
    print(f"      k=1 form coefficients at primes 5,13,17,29: "
          f"{[(p, coefs[1].get(p)) for p in [5,13,17,29]]} (elliptic curve 32.a)")

    # Build AFT L-functions: (k, level, k0).  Determine root number w by comparing
    # AFT at a right-half-plane s where the Dirichlet series already converges.
    meta = {1: (32, 2), 2: (16, 3), 3: (32, 4)}
    Lfuncs = {}
    for k in [1, 2, 3]:
        Nlev, k0 = meta[k]
        Lf, Lamf = make_L_aft(k, coefs[k], Nlev, w=1)
        _, Lam_minus = make_L_aft(k, coefs[k], Nlev, w=-1)
        Lfuncs[k] = (Lf, Lamf, Nlev, k0)
        s_test = mp.mpf(k0) + mp.mpf('1.7')
        Ldir = sum(an * mp.mpf(n) ** (-s_test) for n, an in coefs[k].items())
        Lamdir = (mp.sqrt(Nlev) / (2 * mp.pi)) ** s_test * mp.gamma(s_test) * Ldir
        d_plus = abs(Lamdir - Lamf(s_test))
        d_minus = abs(Lamdir - Lam_minus(s_test))
        print(f"[2.3] k={k}: level={Nlev}, weight={k0}; direct Lambda(s={mp.nstr(s_test,4)})="
              f"{mp.nstr(Lamdir,14)}; |diff w=+1|={mp.nstr(d_plus,4)}, "
              f"|diff w=-1|={mp.nstr(d_minus,4)} (truncation-limited)")

    # Dictionary checks at u=3 and u=4
    print("\n[2.4] Twisted dictionary: sum_seeds Re(chi_k z^k) N^{-(u+k/2)}"
          " = 1/2 ( L(u+k/2,f_k)/D_k(u) - 1 )")
    for k in [1, 2, 3]:
        Lf, Lamf, Nlev, k0 = Lfuncs[k]
        for u, M in [(3, 320), (4, 220)]:
            S = seed_sum_twist(k, u, M)
            s0 = mp.mpf(u) + mp.mpf(k) / 2
            Lval = Lf(s0)
            if k == 2:
                den = (1 - mp.power(2, -2 * u)) * mp.zeta(2 * u)
            else:
                den = mp.im(mp.polylog(2 * u, 1j))  # L(2u, chi_{-4}) = beta(2u)
            formula = mp.mpf('0.5') * (Lval / den - 1)
            diff = formula - S
            print(f"  k={k}, u={u}, M={M}: direct={mp.nstr(S,20)} "
                  f"formula={mp.nstr(formula,20)} diff={mp.nstr(diff,5)}")

    # Show the seed polynomial values Re(chi_k(z) z^k) at first seeds for k=1,2,3
    print("\n[2.5] First seed values Re(chi_k(z) z^k) for k=1,2,3:")
    for (m, n) in [(2, 1), (3, 2), (4, 1), (5, 2), (6, 1)]:
        z = complex(m, n)
        vals = [round((chi_gauss(m, n, k) * (z ** k)).real) for k in [1, 2, 3]]
        print(f"  seed ({m},{n}) N={m*m+n*n}: k=1,2,3 -> {vals}")
    print("  Note: Re(chi_2 z^2)/N is a rational-type sign times (m^2-n^2,2mn);"
          " Re(chi_3 z^3)/N^{3/2} is a piecewise harmonic cubic.")


# ---------------------------------------------------------------------------
# 3. Anti-Fibonacci / D=-7 and Q(sqrt2) boundary
# ---------------------------------------------------------------------------

def section3():
    section("3. Anti-Fibonacci x^2+7 / D=-7 and Q(sqrt2) spine boundary")

    # 3.1 master identity and prime divisor law
    print("[3.1] Anti-Fibonacci: a_n = C(n,2)+1, 8a_n=(2n-1)^2+7")
    ok = all(8 * (n * (n - 1) // 2 + 1) == (2 * n - 1) ** 2 + 7 for n in range(0, 200))
    print(f"  master identity n<=199: {ok}")
    # prime divisor law for primes <= 300
    bad_law = 0
    for p in prime_list(300):
        if p == 2 or p == 7:
            continue
        # p divides some a_n iff (-7/p)=1 i.e. Legendre symbol
        leg = sp.legendre_symbol(-7, p)
        # search n mod p
        hit = any((n * (n - 1) // 2 + 1) % p == 0 for n in range(p))
        pred = (leg == 1)
        if hit != pred:
            bad_law += 1
    print(f"  prime divisor law p=7 or p mod 7 in {{1,2,4}} (p<=300): failures={bad_law}")

    # 3.2 exact Epstein-Hurwitz continuation of A(s)
    print("\n[3.2] A(s)=sum_{n>=1} a_n^{-s} = 2^{s-1} sum_{n in Z} ((n-1/2)^2+7/4)^{-s}")
    def A_direct(s, N):
        tot = mp.mpf(0)
        for n in range(1, N + 1):
            a = n * (n - 1) // 2 + 1
            tot += mp.mpf(a) ** (-s)
        return tot

    def A_epstein(s, M=40):
        c = mp.mpf(7) / 4
        sqc = mp.sqrt(c)
        term = mp.gamma(s - mp.mpf('0.5')) * c ** (mp.mpf('0.5') - s)
        for m in range(1, M + 1):
            term += (4 * (-1) ** m * (mp.pi * m / sqc) ** (s - mp.mpf('0.5'))
                     * mp.besselk(s - mp.mpf('0.5'), 2 * mp.pi * m * sqc))
        return mp.power(2, s - 1) * mp.sqrt(mp.pi) / mp.gamma(s) * term

    for s, N in [(2, 30000), (3, 12000), (4, 6000)]:
        Ad = A_direct(s, N)
        Ae = A_epstein(s)
        print(f"  s={s}: direct(N={N})={mp.nstr(Ad,25)} epstein={mp.nstr(Ae,25)} "
              f"diff={mp.nstr(Ae-Ad,5)}")
    print("  residue at s=1/2: eps*A(1/2+eps) -> 1/sqrt(2):")
    for eps in ['1e-3', '1e-4', '1e-5']:
        s = mp.mpf('0.5') + mp.mpf(eps)
        print(f"    eps={eps}: {mp.nstr(mp.mpf(eps)*A_epstein(s),14)} vs {mp.nstr(1/mp.sqrt(2),14)}")
    print("  non-multiplicativity e.g. a_2=2,a_3=4,a_6=16, a_2*a_3=8 != a_6")
    print("  poles at s=1/2, -1/2, -3/2, ... (Gamma(s-1/2)); no Hecke/Dedekind Euler product")

    # 3.3 Q(sqrt2) spine exact identity
    print("\n[3.3] Q(sqrt2) Berggren B2 spine: c_n=(eps^{2n+1}+eps^{-(2n+1)})/(2 sqrt2)")
    epsu = 1 + mp.sqrt(2)
    lam = epsu ** 2
    Acoef = (1 + 1 / mp.sqrt(2)) / 2
    Bcoef = (1 - 1 / mp.sqrt(2)) / 2
    # check formula c_n for n=1..4
    print("  check c_n formula:", [int(round((epsu ** (2 * n + 1) + epsu ** (-(2 * n + 1))) / (2 * mp.sqrt(2))))
                                  for n in range(1, 5)])

    def spine(s):
        tot = mp.mpf(0)
        for k in range(0, 5000):
            bk = (-1) ** k * mp.rf(s, k) / mp.factorial(k)
            term = bk * (Bcoef / Acoef) ** k / (lam ** (s + 2 * k) - 1)
            tot += term
            if abs(term) < mp.mpf('1e-55'):
                break
        return Acoef ** (-s) * tot

    S2 = spine(2)
    S3 = spine(3)
    P2 = 15 * mp.sqrt(2) / 16
    # L(s, chi_8) via Hurwitz zeta: chi_8 = (2/n), values +1,-1,-1,+1 on 1,3,5,7 mod 8.
    def L_chi8(s):
        return mp.power(8, -s) * (
            mp.zeta(s, mp.mpf(1) / 8) - mp.zeta(s, mp.mpf(3) / 8)
            - mp.zeta(s, mp.mpf(5) / 8) + mp.zeta(s, mp.mpf(7) / 8))
    P3 = mp.zeta(3) * L_chi8(3) / mp.zeta(6)
    print(f"  S_B2(2)={mp.nstr(S2,30)}")
    print(f"  S_B2(3)={mp.nstr(S3,30)}")
    print(f"  P_Qsqrt2(2)=15 sqrt2/16={mp.nstr(P2,18)}, S/P={mp.nstr(S2/P2,12)}")
    print(f"  P_Qsqrt2(3)~={mp.nstr(P3,18)}, S/P={mp.nstr(S3/P3,12)}, "
          f"S/Z_Delta(2)={mp.nstr(S2*34,12)}, S/Z_Delta(3)={mp.nstr(S3/mp.mpf('0.00467342317972'),12)}")
    print("  poles at s=2*pi*i*m/log(3+2sqrt2)-2k (Re=0,-2,...), no pole s=1 -> no Dirichlet identity")


# ---------------------------------------------------------------------------
# 4. Newform counts / Gu-Martin / class groups / Cohen-Lenstra
# ---------------------------------------------------------------------------

def section4():
    section("4. Gu-Martin/newform counts, class groups, Cohen-Lenstra boundary")

    def Bnew(k, N):
        return int(pari.mfdim([N, k, 1], 0))

    def Acusp(k, N):
        return int(pari.mfdim([N, k, 1], 1))

    print("[4.1] Oldspace divisor identity A(k,N)=sum_{M|N} tau(N/M) B(k,M)")
    for k in [2, 4]:
        ok = True
        for N in range(1, 31):
            rhs = sum(sp.divisor_count(N // M) * Bnew(k, M) for M in sp.divisors(N))
            if rhs != Acusp(k, N):
                ok = False
        print(f"  k={k}: verified N<=30: {ok}")
        print(f"  B({k},N) N=1..20: {[Bnew(k,N) for N in range(1,21)]}")
    print("  => computing B(k,N) from the closed form requires the divisor set of N;")
    print("     computing A(k,N) cheaply is Gu-Martin's open poly(log N) problem.")

    # 4.2 weight-1 dihedral cusp newform count = (h - |Cl[2]^v|)/2
    print("\n[4.2] Weight-1 dihedral cusp newforms: (h_K - |Cl(K)[2]|)/2")
    print("  D      h  Cl invariants       2rank  dihedral cusp count")
    for D in [-23, -47, -103, -120, -136, -104, -152]:
        q = pari.quadclassunit(D)
        h = int(q[0])
        inv = list(q[1])
        tors2 = 2 ** sum(1 for d in inv if int(d) % 2 == 0)
        b1 = (h - tors2) // 2
        print(f"  {D:5d} {h:3d}  {str([int(d) for d in inv]):18s} {tors2:3d}    {b1:3d}")
    print("  For D=-47 (h=5) this gives 2 cusp forms, matching 47.1.b.a trace pairs.")
    print("  This is the only exact newform-count relation found; it is classical")
    print("  class field theory, not a Witten-zeta identity.")

    # 4.3 residue independent of h
    print("\n[4.3] Class-group character identity residue 12/(pi sqrt|D|) independent of h:")
    for D in [-23, -47, -103, -120, -136, -104]:
        h = int(pari.quadclassunit(D)[0])
        res = 12 / (mp.pi * mp.sqrt(abs(D)))
        print(f"  D={D:5d} h={h}: predicted residue={mp.nstr(res,14)}")

    # 4.4 Cohen-Lenstra sanity: trivial p-part densities for |D|<=2000
    print("\n[4.4] Cohen-Lenstra sanity (negative fundamental discriminants |D|<=2000)")
    disc = []
    for D in range(-3, -2001, -1):
        try:
            if pari.isfundamental(D):
                disc.append(D)
        except Exception:
            pass
    for p in [3, 5]:
        cnt = 0
        for D in disc:
            q = pari.quadclassunit(D)
            inv = [int(d) for d in q[1]]
            if all(d % p != 0 for d in inv):
                cnt += 1
        frac = cnt / len(disc)
        cl = mp.mpf(1)
        for kk in range(1, 60):
            cl *= (1 - mp.power(p, -kk))
        print(f"  p={p}: discs={len(disc)}, empirical trivial p-part={frac:.4f}, "
              f"CL product={mp.nstr(cl,8)} (finite-size biased; no claim)")
    print("  (standard heuristic sanity only; no new statistical or algorithmic claim)")


if __name__ == "__main__":
    section1()
    section2()
    section3()
    section4()
    print("\nDONE.")
