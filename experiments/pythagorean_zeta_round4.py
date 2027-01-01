#!/usr/bin/env python3
"""
Round 4 experiments (2026-12-29):
  A. Both leg zeta functions have closed forms:
       Z_a(s) = 1/2 ( (1-2^-s)/(1+2^-s) * zeta(s)^2/zeta(2s) - 1 )
       Z_b(s) = 2^{-2s} * zeta(s)^2 / ((1+2^-s) zeta(2s))
     with double poles at s=1, leading coefficient 1/pi^2.
  B. Class number 3: D=-23, class group C_3, formula
       P_K(s) = (2/3) (zeta_K(s) + L(s,chi) + L(s,chi_bar)) / zeta(2s)
     where L(s,chi) is the Hecke L-function of an order-3 class group character.

Requires: mpmath.
"""
import math
import mpmath as mp

mp.mp.dps = 30


def seeds_upto(C):
    M = int(math.isqrt(C)) + 2
    for m in range(2, M):
        for n in range(1, m):
            if m * m + n * n <= C and math.gcd(m, n) == 1 and (m + n) % 2 == 1:
                yield m, n


# ---------------------------------------------------------------- A
def experiment_A(C=1500000):
    print("== A. Leg zeta functions closed forms ==")
    def Za(s):
        return ((1 - mp.power(2, -s)) / (1 + mp.power(2, -s)) * mp.zeta(s) ** 2 / mp.zeta(2 * s) - 1) / 2

    def Zb(s):
        return mp.power(2, -2 * s) * mp.zeta(s) ** 2 / ((1 + mp.power(2, -s)) * mp.zeta(2 * s))

    for s in [mp.mpf(2), mp.mpf(3)]:
        da = sum(mp.power(m * m - n * n, -s) for m, n in seeds_upto(C))
        db = sum(mp.power(2 * m * n, -s) for m, n in seeds_upto(C))
        print(f"  s={float(s):.0f}")
        print(f"    Z_a direct={mp.nstr(da,12):>16s}  formula={mp.nstr(Za(s),12):>16s}  diff={mp.nstr(da-Za(s),3)}")
        print(f"    Z_b direct={mp.nstr(db,12):>16s}  formula={mp.nstr(Zb(s),12):>16s}  diff={mp.nstr(db-Zb(s),3)}")
    print("  double-pole coefficients: (s-1)^2 Z -> 1/pi^2 =", mp.nstr(1/mp.pi**2, 12))
    for s in [mp.mpf('1.01'), mp.mpf('1.001'), mp.mpf('1.0001')]:
        print(f"    s={mp.nstr(s,6):>7s}  (s-1)^2 Z_a={mp.nstr((s-1)**2*Za(s),10)}"
              f"  (s-1)^2 Z_b={mp.nstr((s-1)**2*Zb(s),10)}")
    print()


# ---------------------------------------------------------------- B
def experiment_B(P=40000):
    print("== B. Class number 3, D=-23: P = (2/3)(zeta_K + L(chi) + L(chibar))/zeta(2s) ==")
    D = -23

    def reduce_form(a, b, c):
        for _ in range(1000):
            if a > c:
                a, b, c = c, -b, a
            b = b % (2 * a)
            if b > a:
                b -= 2 * a
            c = (b * b - D) // (4 * a)
            if a > c:
                continue
            if a == c and b < 0:
                b = -b
                continue
            return (a, b, c)
        raise RuntimeError

    reds = set()
    for a in range(1, 6):
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if a <= c and abs(b) <= a and not (a == c and b < 0) and not (abs(b) == a and b < 0):
                    if math.gcd(math.gcd(a, abs(b)), c) == 1:
                        reds.add((a, b, c))
    print("  reduced forms:", sorted(reds))
    cls = {(1, 1, 6): 0, (2, 1, 3): 1, (2, -1, 3): 2}

    def form_class(p):
        for b in range(0, 2 * p):
            if (b * b - D) % (4 * p) == 0:
                c = (b * b - D) // (4 * p)
                return cls[reduce_form(p, b, c)]
        return None

    def primes_upto(n):
        s = bytearray(b"\x01") * (n + 1); s[:2] = b"\x00\x00"
        for i in range(2, int(n ** 0.5) + 1):
            if s[i]:
                s[i * i::i] = b"\x00" * (((n - i * i) // i) + 1)
        return [i for i in range(2, n + 1) if s[i]]

    def kronecker_D(p):
        if p == 23:
            return 0
        r = pow((-23) % p, (p - 1) // 2, p)
        return 1 if r == 1 else -1

    omega = mp.exp(2j * mp.pi / 3)

    def L_class(s, power=1):
        prod = mp.mpf(1)
        for p in primes_upto(P):
            if p == 23:
                prod *= (1 - mp.power(23, -s)) ** (-1)
                continue
            if kronecker_D(p) == -1:
                prod *= (1 - mp.power(p, -2 * s)) ** (-1)
            else:
                e = form_class(p) % 3
                w = omega ** (e * power)
                prod *= 1 / ((1 - w * mp.power(p, -s)) * (1 - w.conjugate() * mp.power(p, -s)))
        return prod

    chi_m23 = [0] * 23
    for n in range(1, 23):
        chi_m23[n] = 1 if pow(n % 23, 11, 23) == 1 else -1

    def prim_sum(Q, s, M=320):
        tot = mp.mpf(0)
        for a in range(-M, M + 1):
            for b in range(-M, M + 1):
                if a == 0 and b == 0:
                    continue
                if math.gcd(abs(a), abs(b)) != 1:
                    continue
                tot += mp.power(Q(a, b), -s)
        return tot

    for s in [mp.mpf(2), mp.mpf(3)]:
        Pval = prim_sum(lambda a, b: a * a + a * b + 6 * b * b, s)
        zK = mp.zeta(s) * mp.dirichlet(s, chi_m23)
        L1 = L_class(s, 1)
        L2 = L_class(s, 2)
        f = mp.mpf(2) / 3 * (zK + L1 + L2) / mp.zeta(2 * s)
        print(f"  s={float(s):.0f}: direct={mp.nstr(Pval,12):>14s}  formula={mp.nstr(mp.re(f),12):>14s}"
              f"  diff={mp.nstr(Pval-mp.re(f),3)}  (Im L1 = {mp.nstr(mp.im(L1),3)})")
    print()


if __name__ == "__main__":
    experiment_A()
    experiment_B()
