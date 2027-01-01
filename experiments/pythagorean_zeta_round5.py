#!/usr/bin/env python3
"""
Round 5 experiments (2026-12-29):
  A. The area zeta of primitive Pythagorean triples is a Witten B2 zeta:
        Z_area(s) = xi_{B2}(s) / ((1 + 2^{-2s}) zeta(4s)),
     where xi_{B2}(s) = sum_{m,n>=1} [m n (m+n) (m+2n)]^{-s}.
     Exact rational values: Z_area(2)=1/34, Z_area(4)=1437/1859138,
     Z_area(6)=20757175/968383680827.
  B. Area counting: #seeds with area <= X ~ c sqrt(X), c = Gamma(1/4)^2/(sqrt(2) pi^{5/2}).
  C. Second moment: sum_{n<=X} a(n)^2 / (X log X) (trend).
  D. Perimeter: reduction to a symmetric part + alternating double sum (no Euler product).

Requires: mpmath, numpy.
"""
import math
import mpmath as mp
import numpy as np

mp.mp.dps = 40


def Z_area_direct(s, D=500, N=500):
    tot = mp.mpf(0)
    for d in range(1, 2 * D, 2):
        for n in range(1, N + 1):
            if math.gcd(d, n) == 1:
                tot += mp.power(d * n * (d + n) * (2 * n + d), -s)
    return tot


def A_all_direct(s, M=1200):
    tot = mp.mpf(0)
    for m in range(1, M + 1):
        for n in range(1, M + 1):
            tot += mp.power(m * n * (m + n) * (m + 2 * n), -s)
    return tot


def experiment_A():
    print("== A. Z_area(s) = A_all(s)/((1+2^{-2s}) zeta(4s))  (Witten B2) ==")
    for s in [2, 3]:
        za = Z_area_direct(s, 400, 400)
        aa = A_all_direct(s, 900)
        pred = aa / ((1 + mp.power(2, -2 * s)) * mp.zeta(4 * s))
        print(f"  s={s}: direct Z_area = {mp.nstr(za, 14)}   A_all-based = {mp.nstr(pred, 14)}")
    print("  exact rational probes:")
    for s, num, den in [(2, 1, 34), (4, 1437, 1859138), (6, 20757175, 968383680827)]:
        v = Z_area_direct(s, 600 if s < 6 else 300, 600 if s < 6 else 300)
        frac = mp.mpf(num) / den
        print(f"    s={s}: numeric={mp.nstr(v, 22)}   {num}/{den}={mp.nstr(frac, 22)}"
              f"   diff={mp.nstr(v-frac, 3)}")
    print("  consistency: area counting constant from Witten residue:")
    c = mp.gamma(mp.mpf(1) / 4) ** 2 / (mp.sqrt(2) * mp.pi ** (mp.mpf(5) / 2))
    print("    Gamma(1/4)^2/(sqrt(2) pi^{5/2}) =", mp.nstr(c, 14))
    print()


def experiment_B():
    print("== B. Area counting #seeds with area <= X ==")
    def count_area(X):
        cnt = 0
        m = 2
        while m * (m - 1) * (2 * m - 1) <= X or m * (m * m - 1) <= X:
            for n in range(1, m):
                a = m * n * (m * m - n * n)
                if a <= X and math.gcd(m, n) == 1 and (m + n) % 2 == 1:
                    cnt += 1
            m += 1
        return cnt
    for X in [10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8]:
        c = count_area(X)
        print(f"  X={X:9d}: count={c:6d}   count/sqrt(X)={c / math.sqrt(X):.4f}")
    c_lm = mp.gamma(mp.mpf(1) / 4) ** 2 / (mp.sqrt(2) * mp.pi ** (mp.mpf(5) / 2))
    print("  limit: Gamma(1/4)^2/(sqrt(2) pi^{5/2}) =", mp.nstr(c_lm, 6))
    print()


def experiment_C():
    print("== C. second moment sum_{n<=X} a(n)^2 / (X log X) ==")
    N = 2_000_000
    isp = np.ones(N + 1, dtype=bool); isp[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    b = np.ones(N + 1, dtype=np.int64)
    b[2::2] = 0
    for p in np.nonzero(isp)[0]:
        if p == 2:
            continue
        if p % 4 == 1:
            b[p::p] *= 2
        else:
            b[p::p] = 0
    a = b // 2
    M2 = np.cumsum(a.astype(np.int64) ** 2)
    for X in [10 ** 4, 10 ** 5, 10 ** 6, 2 * 10 ** 6]:
        print(f"  X={X:8d}: M2/(X logX) = {int(M2[X]) / (X * math.log(X)):.5f}")
    print("  (predicted constant H(1)/4 with partial-product H(1) ~ 0.0857 => ~0.0214;")
    print("   convergence from above is slow)")
    print()


def experiment_D():
    print("== D. Perimeter reduction ==")
    # S_o + S_e = 1/2(zeta(s)^2/zeta(2s) - 1), D = S_o - S_e
    for s in [2, 3]:
        # direct S_o = sum_{u<v, v odd, gcd=1} (uv)^{-s} with cutoff U
        U = 4000
        So = 0.0; Se = 0.0
        for u in range(1, U):
            for v in range(u + 1, U):
                if math.gcd(u, v) == 1:
                    t = (u * v) ** (-float(s))
                    if v % 2 == 1:
                        So += t
                    if u % 2 == 1:
                        Se += t
        F = 0.5 * (float(mp.zeta(s) ** 2 / mp.zeta(2 * s)) - 1)          # all coprime u<v
        Foo = 0.5 * ((1 - 2.0 ** (-float(s))) / (1 + 2.0 ** (-float(s)))
                     * float(mp.zeta(s) ** 2 / mp.zeta(2 * s)) - 1)        # both odd, u<v
        print(f"  s={s}: F(all)={F:.6f}  Foo(both odd)={Foo:.6f}  F+Foo={F+Foo:.6f}"
              f"  S_o+S_e={So+Se:.6f}")
        print(f"          S_o={So:.6f}, S_e={Se:.6f}, D=S_o-S_e={So-Se:.6f},"
              f"  (F+Foo+D)/2={(F+Foo+So-Se)/2:.6f}")
        print(f"          Z_per(s) = 2^-s S_o = {(2.0**-float(s))*So:.8f}")
    print()


if __name__ == "__main__":
    experiment_A()
    experiment_B()
    experiment_C()
    experiment_D()
