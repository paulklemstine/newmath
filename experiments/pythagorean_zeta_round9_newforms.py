#!/usr/bin/env python3
"""
Round 9: angle-twisted Berggren/Eisensteinian tree series are CM newforms.

Contents
  1. Exact q-expansions of the harmonic theta series
        Theta_k(tau) = sum_{z in O_K} H_k(z) q^{N(z)},  H_k(z)=Re(z^k),
     for K=Q(i) (k=4,8,12,16) and K=Q(sqrt(-3)) (k=6,12,18), compared with
     LMFDB CM newforms 4.(k+1).b.a and 3.(k+1).b.a.
  2. Exact proportionality Theta_k = w_K * f_k (w_K = #units = 4 or 6).
  3. Numerical verification of the tree/newform L-function identity
        T_k(u) = sum_{tree} cos(k theta_w) c_w^{-u}
               = (1/2) [ L(u+k/2, f_k) / ((1 + eps_k p^{-u}) zeta(2u)) - 1 ],
     with p=2, eps_k=(-1)^{k/4} for Q(i), and p=3, eps_k=(-1)^{k/6} for Q(sqrt-3).
  4. Checks of L(s,f_k)=Re L(s-k/2, psi_k), where psi_k((z))=(z/|z|)^k.

Requires mpmath (for the numerical Euler products / tree sums).  All
coefficients of Theta_k are computed with exact Python integers.
"""
import math
import mpmath as mp

mp.mp.dps = 30

# --------------------------------------------------------------------------
# Exact arithmetic in Z[i] and Z[omega], omega^2 + omega + 1 = 0
# --------------------------------------------------------------------------

def gaussian_pow(m, n, k):
    """Exact (m+ni)^k as (real, imag) integers."""
    ar, ai = 1, 0
    br, bi = m, n
    e = k
    while e:
        if e & 1:
            ar, ai = ar * br - ai * bi, ar * bi + ai * br
        br, bi = br * br - bi * bi, 2 * br * bi
        e >>= 1
    return ar, ai


def eisenstein_mul(x, y):
    """Multiply (a+b*w)(c+d*w) with w^2=-1-w."""
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def eisenstein_pow(a, b, k):
    """Exact (a+b*w)^k as a pair (A,B) in the basis 1,w."""
    res = (1, 0)
    base = (a, b)
    e = k
    while e:
        if e & 1:
            res = eisenstein_mul(res, base)
        base = eisenstein_mul(base, base)
        e >>= 1
    return res


def theta_gaussian(k, Nmax):
    """b[n] = sum_{z in Z[i], N(z)=n} Re(z^k), exact integers, 0<=n<=Nmax."""
    b = [0] * (Nmax + 1)
    B = math.isqrt(Nmax) + 1
    for m in range(-B, B + 1):
        for n in range(-B, B + 1):
            N = m * m + n * n
            if 0 < N <= Nmax:
                re, _ = gaussian_pow(m, n, k)
                b[N] += re
    return b


def theta_eisenstein(k, Nmax):
    """b[n] = sum_{z in Z[w], N(z)=n} Re(z^k), exact integers, 0<=n<=Nmax."""
    b = [0] * (Nmax + 1)
    B = 2 * math.isqrt(Nmax) + 3
    for a in range(-B, B + 1):
        for c in range(-B, B + 1):
            N = a * a - a * c + c * c
            if 0 < N <= Nmax:
                A, C = eisenstein_pow(a, c, k)
                # z^k = A + C*w, Re(w) = -1/2, so 2*Re = 2A - C.
                two_re = 2 * A - C
                assert two_re % 2 == 0, (k, a, c, A, C)
                b[N] += two_re // 2
    return b


# --------------------------------------------------------------------------
# LMFDB q-expansion data (normalized newforms, a_1=1)
# Sources: LMFDB API / newform pages (see round9/cm-newforms.md for URLs)
# --------------------------------------------------------------------------

LMFDB_4_5_a = [1, -4, 0, 16, -14, 0, 0, -64, 81, 56, 0, 0, -238, 0, 0,
               256, 322, -324, 0, -224, 0, 0, 0, 0, -429, 952, 0, 0, 82, 0,
               0, -1024, 0, -1288, 0, 1296, 2162, 0, 0, 896, -3038, 0, 0, 0,
               -1134, 0, 0, 0, 2401, 1716]

LMFDB_3_7_a = [1, 0, -27, 64, 0, 0, -286, 0, 729, 0, 0, -1728, 506, 0, 0,
               4096, 0, 0, -10582, 0, 7722, 0, 0, 0, 15625, 0, -19683,
               -18304, 0, 0, 35282, 0, 0, 0, 0, 46656, -89206]

LMFDB_4_9_a = [1, 16, 0, 256, -1054, 0, 0, 4096, 6561, -16864, 0, 0, -478,
               0, 0, 65536, -63358, 104976, 0, -269824, 0, 0, 0, 0, 720291,
               -7648, 0, 0, -1407838, 0, 0, 1048576, 0, -1013728, 0, 1679616,
               925922, 0, 0, -4317184, 3577922]

# Sparse data from LMFDB q-expansions (absence = coefficient 0).
SPARSE_4_13_a = {
    1: 1, 2: -64, 4: 4096, 5: 23506, 8: -262144, 9: 531441,
    10: -1504384, 13: 6911282, 16: 16777216, 17: -47295038,
    18: -34012224, 20: 96280576, 25: 308391411, 26: -442322048,
    29: -173439758, 32: -1073741824, 34: 3026882432, 36: 2176782336,
    37: -2050092718, 40: -6161956864, 41: -2285065118, 45: 12492052146,
    49: 13841287201, 50: -19737050304, 52: 28308611072, 53: -43462597358,
    58: 11100144512, 61: -47844884878, 64: 68719476736, 65: 162456594692,
    68: -193720475648, 72: -139314069504, 73: -119852347678,
    74: 131205933952, 80: 394365239296, 81: 282429536481, 82: 146244167552,
    85: -1111717163228, 89: 907573615522, 90: -799491337344,
    97: 502341690242, 98: -885842380864,
}

SPARSE_4_17_a = {1: 1, 2: 256, 4: 65536, 5: 329666, 8: 16777216}

SPARSE_3_13_a = {
    1: 1, 3: 729, 4: 4096, 7: -153502, 9: 531441, 12: 2985984,
    13: -9397582, 16: 16777216, 19: 17886962, 21: -111902958,
    25: 244140625, 27: 387420489, 28: -628744192, 31: -530187838,
    36: 2176782336, 37: 2826257618, 39: -6850837278, 43: -235885102,
    48: 12230590464, 49: 9721576803, 52: -38492495872, 57: 13039595298,
    61: 74063873522, 63: -81577256382, 64: 68719476736,
    67: -151031344462, 73: 104459767778, 75: 177978515625,
    76: 73264996352, 79: -444304748158, 81: 282429536481,
    84: -458354515968, 91: 1442547632164, 93: -386506933902,
    97: -1662757858942,
}

SPARSE_3_19_a = {1: 1, 3: -19683, 4: 262144, 7: 77549186}


def compare_coeffs(name, b, w, expected, sparse=False, Ncompare=None):
    """Compare b[n]/w with expected (list dense or dict sparse)."""
    if sparse:
        maxn = max(expected) if Ncompare is None else min(Ncompare, max(expected))
        maxn = min(maxn, len(b) - 1)
    else:
        maxn = len(expected) if Ncompare is None else min(Ncompare, len(expected))
        maxn = min(maxn, len(b) - 1)
    bad = []
    for n in range(1, maxn + 1):
        got = b[n] // w if b[n] % w == 0 else None
        exp = expected.get(n, 0) if sparse else expected[n - 1]
        if got != exp:
            bad.append((n, got, exp))
    status = "OK" if not bad else f"FAIL ({bad[:3]})"
    print(f"    {name}: compared n<= {maxn}: {status}; "
          f"a_1..a_10 = {[b[n]//w for n in range(1, 11)]}")
    return not bad


# --------------------------------------------------------------------------
# Euler products for newforms f_k and for Hecke L(s,psi_k)
# --------------------------------------------------------------------------

def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, math.isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if s[i]]


def rep_as_sum_squares(p):
    """For p=1 mod 4, return a,b>0 with p=a^2+b^2."""
    for a in range(1, math.isqrt(p) + 1):
        r = p - a * a
        b = math.isqrt(r)
        if b * b == r and b > 0:
            return a, b
    raise ValueError(p)


def rep_norm_eisenstein(p):
    """For p=1 mod 3, return a,b>=0 with p=a^2+ab+b^2."""
    for a in range(0, math.isqrt(p) + 1):
        for b in range(0, math.isqrt(p) + 1):
            if a * a + a * b + b * b == p:
                return a, b
    raise ValueError(p)


def L_newform_gaussian(k, s, P=200000, primes=None):
    """Euler product of L(s,f_k) for f_k = Theta_k/4 (level 4, char chi_-4)."""
    eps = (-1) ** (k // 4)
    a2 = eps * 2 ** (k // 2)
    L = mp.mpf(1)
    if primes is None:
        primes = primes_upto(P)
    for p in primes:
        if p == 2:
            L /= (1 - a2 * mp.power(2, -s))
        elif p % 4 == 1:
            a, b = rep_as_sum_squares(p)
            re, _ = gaussian_pow(a, b, k)
            ap = 2 * re
            L /= (1 - ap * mp.power(p, -s) + mp.power(p, k - 2 * s))
        else:  # inert, chi_-4(p) = -1, a_p = 0
            L /= (1 - mp.power(p, k - 2 * s))
    return L


def L_newform_eisenstein(k, s, P=120000, primes=None):
    """Euler product of L(s,f_k) for f_k = Theta_k/6 (level 3, char chi_-3)."""
    eta = (-1) ** (k // 6)
    a3 = eta * 3 ** (k // 2)
    L = mp.mpf(1)
    if primes is None:
        primes = primes_upto(P)
    for p in primes:
        if p == 3:
            L /= (1 - a3 * mp.power(3, -s))
        elif p % 3 == 1:
            a, b = rep_norm_eisenstein(p)  # p=a^2+ab+b^2 = N(a-b*w)
            A, C = eisenstein_pow(a, -b, k)
            re = (2 * A - C) // 2
            ap = 2 * re
            L /= (1 - ap * mp.power(p, -s) + mp.power(p, k - 2 * s))
        else:  # inert, chi_-3(p) = -1, a_p = 0
            L /= (1 - mp.power(p, k - 2 * s))
    return L


def L_hecke_gaussian(k, u, P=200000, primes=None):
    """Re L(u,psi_k) for psi_k((z))=(z/|z|)^k, K=Q(i)."""
    eta = (-1) ** (k // 4)  # psi_k at (1+i), angle pi/4
    L = 1 / (1 - eta * mp.power(2, -u))
    if primes is None:
        primes = primes_upto(P)
    for p in primes:
        if p == 2:
            continue
        if p % 4 == 1:
            a, b = rep_as_sum_squares(p)
            re, _ = gaussian_pow(a, b, k)
            # e^{ik theta_pi}+e^{-ik theta_pi}=2 Re(z^k)/p^{k/2}
            ap = 2 * re / mp.power(p, k / 2)
            L *= 1 / (1 - ap * mp.power(p, -u) + mp.power(p, -2 * u))
        else:
            L *= 1 / (1 - mp.power(p, -2 * u))
    return mp.re(L)


def L_hecke_eisenstein(k, u, P=120000, primes=None):
    """L(u,psi_k) for psi_k((z))=(z/|z|)^k, K=Q(sqrt(-3)) (it is real for 6|k)."""
    eta = (-1) ** (k // 6)  # psi_k(1-w) = exp(-i k pi/6) = (-1)^{k/6}
    L = 1 / (1 - eta * mp.power(3, -u))
    if primes is None:
        primes = primes_upto(P)
    for p in primes:
        if p == 3:
            continue
        if p % 3 == 1:
            a, b = rep_norm_eisenstein(p)  # p=a^2+ab+b^2=N(a-b*w)
            A, C = eisenstein_pow(a, -b, k)
            re = (2 * A - C) // 2
            ap = 2 * re / mp.power(p, k / 2)
            L *= 1 / (1 - ap * mp.power(p, -u) + mp.power(p, -2 * u))
        else:
            L *= 1 / (1 - mp.power(p, -2 * u))
    return mp.re(L)


# --------------------------------------------------------------------------
# Direct tree angle sums
# --------------------------------------------------------------------------

def tree_gaussian(k, u, C=200000):
    """sum over Euclidean seeds m>n>0, gcd=1, m+n odd, m^2+n^2<=C."""
    tot = mp.mpf(0)
    M = math.isqrt(C) + 1
    for m in range(2, M + 1):
        for n in range(1, m):
            c = m * m + n * n
            if c > C:
                break
            if (m + n) % 2 == 0 or math.gcd(m, n) != 1:
                continue
            tot += mp.mpf(math.cos(k * math.atan2(n, m))) * mp.power(c, -u)
    return tot


def tree_eisenstein(k, u, C=120000):
    """Zimhoni seeds m>n>0, gcd=1, m != n (mod 3), c=m^2+mn+n^2."""
    tot = mp.mpf(0)
    M = math.isqrt(C) + 1
    for m in range(2, M + 1):
        for n in range(1, m):
            c = m * m + m * n + n * n
            if c > C:
                break
            if math.gcd(m, n) != 1 or (m - n) % 3 == 0:
                continue
            # z = m - n*w = m + n/2 - i sqrt(3) n/2
            theta = math.atan2(-math.sqrt(3) * n / 2, m + n / 2)
            tot += mp.mpf(math.cos(k * theta)) * mp.power(c, -u)
    return tot


def main():
    print("=" * 78)
    print("Round 9 - harmonic theta series, CM newforms, and tree angle series")
    print("=" * 78)

    print("\n[1] Gaussian integers: Theta_k = sum_{z in Z[i]} Re(z^k) q^{N(z)}")
    print("    Claim: Theta_k = 4 * f_k, f_k = LMFDB 4.(k+1).b.a (CM by Q(i)).")
    tests_g = [
        (4, 60, LMFDB_4_5_a, False, "4.5.b.a", "kappa_4"),
        (8, 45, LMFDB_4_9_a, False, "4.9.b.a", "kappa_8"),
        (12, 60, SPARSE_4_13_a, True, "4.13.b.a", "kappa_12"),
        (16, 30, SPARSE_4_17_a, True, "4.17.b.a", "kappa_16"),
    ]
    for k, Nmax, exp, sparse, label, _ in tests_g:
        b = theta_gaussian(k, Nmax)
        assert b[1] == 4
        print(f"  k={k} (weight {k+1}, LMFDB {label}), Nmax={Nmax}, b_1={b[1]}")
        ok = compare_coeffs(f"Theta_{k}/4 vs {label}", b, 4, exp, sparse=sparse)
        assert ok

    print("\n[2] Eisenstein integers: Theta_k = sum_{z in Z[w]} Re(z^k) q^{N(z)}")
    print("    Claim: Theta_k = 6 * f_k, f_k = LMFDB 3.(k+1).b.a (CM by Q(sqrt-3)).")
    tests_e = [
        (6, 60, LMFDB_3_7_a, False, "3.7.b.a"),
        (12, 60, SPARSE_3_13_a, True, "3.13.b.a"),
        (18, 24, SPARSE_3_19_a, True, "3.19.b.a"),
    ]
    for k, Nmax, exp, sparse, label in tests_e:
        b = theta_eisenstein(k, Nmax)
        assert b[1] == 6
        print(f"  k={k} (weight {k+1}, LMFDB {label}), Nmax={Nmax}, b_1={b[1]}")
        ok = compare_coeffs(f"Theta_{k}/6 vs {label}", b, 6, exp, sparse=sparse)
        assert ok

    print("\n[3] Newform L-function vs Hecke L-function:")
    print("    L(s,f_k) = Re L(s-k/2, psi_k),  psi_k((z))=(z/|z|)^k.")
    primes = primes_upto(200000)
    primes3 = primes_upto(120000)
    for k in (4, 8, 12):
        for u in (mp.mpf(2), mp.mpf(3)):
            s = u + k / 2
            Lf = L_newform_gaussian(k, s, primes=primes)
            Lh = L_hecke_gaussian(k, u, primes=primes)
            print(f"  Q(i), k={k}, u={float(u):.0f}: L(u+k/2,f)={mp.nstr(Lf,14)}  "
                  f"Re L(u,psi)={mp.nstr(Lh,14)}  diff={mp.nstr(Lf-Lh,3)}")
    for k in (6, 12):
        for u in (mp.mpf(2), mp.mpf(3)):
            s = u + k / 2
            Lf = L_newform_eisenstein(k, s, primes=primes3)
            Lh = L_hecke_eisenstein(k, u, primes=primes3)
            print(f"  Q(sqrt-3), k={k}, u={float(u):.0f}: "
                  f"L(u+k/2,f)={mp.nstr(Lf,14)}  "
                  f"Re L(u,psi)={mp.nstr(Lh,14)}  diff={mp.nstr(Lf-Lh,3)}")

    print("\n[4] Tree angle-twisted series vs newform L-function:")
    print("    Q(i): T_k(u) = 1/2 [ L(u+k/2,f_k)/((1+eps_k 2^{-u}) zeta(2u)) - 1 ]")
    print("          eps_k = (-1)^{k/4}.")
    for k in (4, 8, 12):
        eps = (-1) ** (k // 4)
        for u in (mp.mpf(2), mp.mpf(3)):
            direct = tree_gaussian(k, u, C=200000)
            Lf = L_newform_gaussian(k, u + k / 2, primes=primes)
            formula = (Lf / ((1 + eps * mp.power(2, -u)) * mp.zeta(2 * u)) - 1) / 2
            print(f"  k={k:2d} u={float(u):.0f}: direct={mp.nstr(direct,12):>18s}  "
                  f"formula={mp.nstr(formula,12):>18s}  diff={mp.nstr(direct-formula,3)}")

    print("\n    Q(sqrt-3): T_k(u) = 1/2 [ L(u+k/2,f_k)/((1+eta 3^{-u}) zeta(2u)) - 1 ]")
    print("               eta = (-1)^{k/6}.")
    for k in (6, 12):
        eta = (-1) ** (k // 6)
        for u in (mp.mpf(2), mp.mpf(3)):
            direct = tree_eisenstein(k, u, C=120000)
            Lf = L_newform_eisenstein(k, u + k / 2, primes=primes3)
            formula = (Lf / ((1 + eta * mp.power(3, -u)) * mp.zeta(2 * u)) - 1) / 2
            print(f"  k={k:2d} u={float(u):.0f}: direct={mp.nstr(direct,12):>18s}  "
                  f"formula={mp.nstr(formula,12):>18s}  diff={mp.nstr(direct-formula,3)}")

    print("\n[5] First q-series coefficients of the theta series (exact integers):")
    k = 4
    b4 = theta_gaussian(4, 12)
    print("  Theta_4 = 4q - 16q^2 + 64q^4 - 56q^5 - 256q^8 + 324q^9 + 224q^10 "
          "- 952q^13 + ...")
    print("  check coeffs b_n (k=4, n=1..12):", b4[1:13])
    b8 = theta_gaussian(8, 12)
    print("  Theta_8 = 4q + 64q^2 + 1024q^4 - 4216q^5 + 26244q^8 - 67456q^10 "
          "- 1912q^13 + ...")
    print("  check coeffs b_n (k=8, n=1..12):", b8[1:13])
    b6 = theta_eisenstein(6, 12)
    print("  Theta_6 = 6q - 162q^3 + 384q^4 - 1716q^7 + 4374q^9 - 10368q^12 "
          "+ ...")
    print("  check coeffs b_n (k=6, n=1..12):", b6[1:13])

    print("\nAll exact coefficient checks passed.")


if __name__ == "__main__":
    main()
