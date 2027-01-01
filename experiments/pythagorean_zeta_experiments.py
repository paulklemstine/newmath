#!/usr/bin/env python3
"""
Numerical verification of the Berggren-tree zeta identities found 2026-12-29.

Experiments
  1. Closed form of the Berggren tree zeta function Z(s).
  2. A family of character-twisted Berggren zeta functions Z_psi(s).
  3. The d=2 ("Q(sqrt(-2))") Pythagorean cousin S_2(s).
  4. Angle-twisted (Hecke L-function) identities for k = 4 and k = 8.
  5. The residue limit (s-1) Z(s) -> 1/(2 pi).

Requires: mpmath.  All checks use direct truncation of the defining series at
moderate cutoffs and compare with closed forms / Euler products.
"""
import math
import mpmath as mp

mp.mp.dps = 30


# ---------------------------------------------------------------- utilities
def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if s[i]:
            s[i * i :: i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if s[i]]


def admissible_weights(N):
    """a(c) = 2^(omega(c)-1) if c>1 odd and all prime factors = 1 (mod 4), else 0."""
    w = [0] * (N + 1)
    for c in range(2, N + 1):
        if c % 2 == 0:
            continue
        x, ok, omega, d = c, True, 0, 2
        while d * d <= x:
            if x % d == 0:
                omega += 1
                if d % 4 != 1:
                    ok = False
                    break
                while x % d == 0:
                    x //= d
            d += 1
        if ok and x > 1:
            omega += 1
            if x % 4 != 1:
                ok = False
        if ok:
            w[c] = 2 ** (omega - 1)
    return w


def seeds_upto(C):
    """Yield (m, n, c=m^2+n^2) for Euclid seeds 0 < n < m, gcd=1, m+n odd, c <= C."""
    M = int(math.isqrt(C)) + 2
    for m in range(2, M):
        for n in range(1, m):
            c = m * m + n * n
            if c > C:
                break
            if math.gcd(m, n) == 1 and (m + n) % 2 == 1:
                yield m, n, c


# ---------------------------------------------------------------- Experiment 1
def exp1_closed_form(N=400000):
    print("== 1. Berggren tree zeta closed form ==")
    w = admissible_weights(N)
    for s in [mp.mpf(2), mp.mpf(3)]:
        direct = sum(w[c] * mp.power(c, -s) for c in range(2, N + 1) if w[c])
        formula = (
            mp.zeta(s) * mp.dirichlet(s, [0, 1, 0, -1]) /
            ((1 + mp.power(2, -s)) * mp.zeta(2 * s)) - 1
        ) / 2
        print(f"  s={float(s):.0f}  direct={mp.nstr(direct, 12):>16s}  "
              f"formula={mp.nstr(formula, 12):>16s}  diff={mp.nstr(direct - formula, 3)}")
    print()


# ---------------------------------------------------------------- Experiment 2
def exp2_twists(N=400000):
    print("== 2. Character-twisted Berggren zeta Z_psi(s) ==")
    w = admissible_weights(N)
    cases = [
        ("principal mod 1", [1], 1, 4),
        ("chi4 mod 4", [0, 1, 0, -1], 4, 4),
        ("principal mod 3", [0, 1, 1], 3, 12),
        ("chi_3 mod 3 (odd)", [0, 1, -1], 3, 12),
        ("chi_5 mod 5 (even)", [0, 1, -1, -1, 1], 5, 20),
    ]
    chi4 = [0, 1, 0, -1]
    for name, vals, per, mod in cases:
        for s in [mp.mpf(2), mp.mpf(3)]:
            direct = sum(w[c] * vals[c % per] * mp.power(c, -s)
                         for c in range(2, N + 1) if w[c])
            psi = [vals[n % per] for n in range(mod)]
            psi2 = [v * v for v in psi]
            psi_chi4 = [vals[n % per] * chi4[n % 4] for n in range(mod)]
            L = mp.dirichlet(s, psi) * mp.dirichlet(s, psi_chi4)
            L /= (1 + vals[2 % per] * mp.power(2, -s)) * mp.dirichlet(2 * s, psi2)
            formula = (L - 1) / 2
            print(f"  {name:22s} s={float(s):.0f} direct={mp.nstr(direct, 10):>14s} "
                  f"formula={mp.nstr(formula, 10):>14s} diff={mp.nstr(direct - formula, 3)}")
    print()


# ---------------------------------------------------------------- Experiment 3
def exp3_d2(M=900):
    print("== 3. d=2 cousin S_2(s) = sum_{m,n>=1, gcd=1} (m^2+2n^2)^(-s) ==")
    chi_m8 = [0, 1, 0, 1, 0, -1, 0, -1]

    def direct(s):
        tot = mp.mpf(0)
        for m in range(1, M + 1):
            mm = m * m
            n = 1
            while mm + 2 * n * n <= 2 * M * M:
                if math.gcd(m, n) == 1:
                    tot += mp.power(mm + 2 * n * n, -s)
                n += 1
        return tot

    for s in [mp.mpf(2), mp.mpf(3)]:
        K = mp.zeta(s) * mp.dirichlet(s, chi_m8)   # zeta_{Q(sqrt(-2))}(s)
        formula = K / (2 * mp.zeta(2 * s)) - mp.mpf(1) / 2 - mp.power(2, -s) / 2
        d = direct(s)
        print(f"  s={float(s):.0f}  direct={mp.nstr(d, 10):>14s}  "
              f"formula={mp.nstr(formula, 10):>14s}  diff={mp.nstr(d - formula, 3)}")
    print()


# ---------------------------------------------------------------- Experiment 4
def exp4_hecke(k_list=(4, 8), C=300000, P=200000):
    print("== 4. Angle-twisted (Hecke L-function) identities ==")
    print("   sum_w cos(k theta(w)) c(w)^{-s}")
    print("     = 1/2 ( L(s,psi_k) (1 - e^{i pi k/4} 2^{-s}) / ((1-2^{-2s}) zeta(2s)) - 1 )")
    pr = primes_upto(P)

    def rep(a):
        for x in range(1, int(math.isqrt(a)) + 1):
            r = a - x * x
            y = math.isqrt(r)
            if y * y == r:
                return x, y

    def L_psik(k, s):
        prod = (1 - mp.exp(1j * mp.pi * k / 4) * mp.power(2, -s)) ** (-1)
        for p in pr:
            if p == 2:
                continue
            if p % 4 == 3:
                prod *= (1 - mp.power(p, -2 * s)) ** (-1)
            else:
                a, b = rep(p)
                z = complex(a, b)
                ek = (z / abs(z)) ** k
                x = complex(ek.real, ek.imag) * float(mp.power(p, -s))
                prod *= 1 / ((1 - x) * (1 - x.conjugate()))
        return prod

    for k in k_list:
        for s in [mp.mpf(2), mp.mpf(3)]:
            d = sum(mp.mpf(math.cos(k * math.atan2(n, m))) * mp.power(c, -s)
                    for m, n, c in seeds_upto(C))
            L = L_psik(k, s)
            f = (L * (1 - mp.exp(1j * mp.pi * k / 4) * mp.power(2, -s))
                 / ((1 - mp.power(2, -2 * s)) * mp.zeta(2 * s)) - 1) / 2
            print(f"  k={k} s={float(s):.0f}  direct={mp.nstr(d, 12):>18s}  "
                  f"formula={mp.nstr(mp.re(f), 12):>18s}  diff={mp.nstr(d - mp.re(f), 3)}")
    print()


# ---------------------------------------------------------------- Experiment 5
def exp5_residue():
    print("== 5. Residue: (s-1) Z(s) -> 1/(2 pi) ==")
    def Z(s):
        # closed form for the limit (accurate near s=1 unlike the direct series)
        return (mp.zeta(s) * mp.dirichlet(s, [0, 1, 0, -1]) /
                ((1 + mp.power(2, -s)) * mp.zeta(2 * s)) - 1) / 2
    target = 1 / (2 * mp.pi)
    for s in [mp.mpf("1.1"), mp.mpf("1.01"), mp.mpf("1.001"), mp.mpf("1.0001")]:
        val = (s - 1) * Z(s)
        print(f"  s={mp.nstr(s, 6):>8s}  (s-1)Z(s)={mp.nstr(val, 14):>16s}  "
              f"1/(2pi)={mp.nstr(target, 14):>16s}")
    print()


if __name__ == "__main__":
    exp1_closed_form()
    exp2_twists()
    exp3_d2()
    exp4_hecke()
    exp5_residue()
