#!/usr/bin/env python3
"""
Round 3 experiments (2026-12-29):
  A. The residue of P_K is 12/(pi sqrt|D|), independent of h_K (check D=-20, h=2).
  B. Class number 2: P_K(s) = [zeta_K(s) + L(s,chi_{d1}) L(s,chi_{d2})] / zeta(2s)
     for D = d1 d2 (any factorisation into fundamental discriminants):
       D=-20 = (-4)(5), D=-15 = 5(-3), D=-24 = 8(-3).
  C. Counting error A(X) = sum_{c<=X} a(c) vs X/(2pi); the poles of Z at rho/2
     predict error ~ X^{1/4} under RH.  (Numerical tables up to 1.5e6.)

Requires: mpmath, numpy.
"""
import math
import mpmath as mp
import numpy as np

mp.mp.dps = 30

# ---------------------------------------------------------------- characters
chi_m4 = [0, 1, 0, -1]
chi_m3 = [0, 1, -1]
chi_5  = [0, 1, -1, -1, 1]
chi_8  = [0, 1, 0, -1, 0, -1, 0, 1]     # Kronecker (2/n)-type character mod 8
chi_m8 = [0, 1, 0, 1, 0, -1, 0, -1]


def prod_char(a, pa, b, pb):
    m = pa * pb
    out = [0] * m
    for n in range(1, m):
        out[n] = a[n % pa] * b[n % pb]
    return out


chi_m20 = prod_char(chi_m4, 4, chi_5, 5)
chi_m15 = prod_char(chi_m3, 3, chi_5, 5)
chi_m24 = prod_char(chi_m3, 3, chi_8, 8)


def prim_sum(Q, s, M=500):
    tot = mp.mpf(0)
    for a in range(-M, M + 1):
        for b in range(-M, M + 1):
            if a == 0 and b == 0:
                continue
            if math.gcd(abs(a), abs(b)) != 1:
                continue
            tot += mp.power(Q(a, b), -s)
    return tot


# ---------------------------------------------------------------- A
def experiment_A():
    print("== A. Residue of P_K independent of h (D=-20, h=2) ==")
    def P20(s):
        return (mp.zeta(s) * mp.dirichlet(s, chi_m20)
                + mp.dirichlet(s, chi_m4) * mp.dirichlet(s, chi_5)) / mp.zeta(2 * s)
    for s in [mp.mpf("1.01"), mp.mpf("1.001"), mp.mpf("1.0001")]:
        print(f"  s={mp.nstr(s,6):>7s}  (s-1)P = {mp.nstr((s-1)*P20(s),12)}  "
              f"12/(pi sqrt20) = {mp.nstr(12/(mp.pi*mp.sqrt(20)),12)}")
    print()


# ---------------------------------------------------------------- B
def experiment_B():
    print("== B. Class number 2: P_K = [zeta_K + L(chi_d1)L(chi_d2)] / zeta(2s) ==")
    cases = [
        ("D=-20 (Q(sqrt(-5)))",  lambda a, b: a*a + 5*b*b,     chi_m20, chi_m4, chi_5),
        ("D=-15 (Q(sqrt(-15)))", lambda a, b: a*a + a*b + 4*b*b, chi_m15, chi_m3, chi_5),
        ("D=-24 (Q(sqrt(-6)))",  lambda a, b: a*a + 6*b*b,     chi_m24, chi_m3, chi_8),
    ]
    for name, Q, chiD, c1, c2 in cases:
        for s in [mp.mpf(2), mp.mpf(3)]:
            d = prim_sum(Q, s)
            f = (mp.zeta(s) * mp.dirichlet(s, chiD)
                 + mp.dirichlet(s, c1) * mp.dirichlet(s, c2)) / mp.zeta(2 * s)
            print(f"  {name:24s} s={float(s):.0f}: direct={mp.nstr(d,12):>14s} "
                  f"formula={mp.nstr(f,12):>14s} diff={mp.nstr(d-f,3)}")
        print()


# ---------------------------------------------------------------- C
def experiment_C(N=1_500_000):
    print("== C. A(X) = sum_{c<=X} a(c) vs X/(2pi) (poles at rho/2 -> X^{1/4}) ==")
    spf = np.arange(N + 1, dtype=np.int32)
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            spf[i * i::i] = np.minimum(spf[i * i::i], i)
    a = np.zeros(N + 1, dtype=np.int64)
    for n in range(3, N + 1, 2):
        x = n; om = 0; ok = True
        while x > 1:
            p = int(spf[x])
            if p % 4 != 1:
                ok = False; break
            om += 1
            while x % p == 0:
                x //= p
        if ok:
            a[n] = 1 << (om - 1)
    A = np.cumsum(a)
    print("  X          A(X)      X/(2pi)       err     err/X^(1/4)  err/X^(1/2)")
    for X in [10**3, 3 * 10**3, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6, 1_500_000]:
        Ax = int(A[X]); lin = X / (2 * math.pi); err = Ax - lin
        print(f"  {X:9d} {Ax:9d} {lin:12.2f} {err:10.2f}   {err/X**0.25:10.3f}  {err/X**0.5:10.4f}")
    print()


if __name__ == "__main__":
    experiment_A()
    experiment_B()
    experiment_C()
