#!/usr/bin/env python3
"""
Round 2 experiments (2026-12-29): the primitive-element zeta across imaginary
quadratic class-number-one fields, the Eisensteinian forest zeta, and the
Q(sqrt(-3)) Hecke angle-twist.

Experiments
  A. Universal primitive-element zeta: P_K(s) = w_K * zeta_K(s)/zeta(2s)
     for K = Q(i), Q(sqrt(-2)), Q(sqrt(-3)), Q(sqrt(-7)).
  B. Class-number residues: Res P_K = 12 h_K/(pi sqrt|D_K|).
  C. Eisensteinian forest zeta (Zimhoni 2020 trees):
     sum_{m>n>0, gcd=1, m != n mod 3} (m^2+mn+n^2)^(-s)
       = 1/2 ( zeta(s)L(s,chi_-3) / ((1+3^-s) zeta(2s)) - 1 ).
  D. Q(sqrt(-3)) Hecke angle-twist (infinity type 6):
     sum_{primitive z in Z[omega]} e^{6 i theta(z)} N(z)^(-s)
       = 6 L(s, psi_6) / zeta(2s).

Requires: mpmath.
"""
import math
import mpmath as mp

mp.mp.dps = 30


def prim_sum(Q, s, M=500):
    """Sum over primitive (a,b) != (0,0), |a|,|b| <= M, of Q(a,b)^(-s)."""
    tot = mp.mpf(0)
    for a in range(-M, M + 1):
        for b in range(-M, M + 1):
            if a == 0 and b == 0:
                continue
            if math.gcd(abs(a), abs(b)) != 1:
                continue
            q = Q(a, b)
            if q > 0:
                tot += mp.power(q, -s)
    return tot


# ---------------------------------------------------------------- A and B
def experiment_A_B():
    fields = [
        ("Q(i), D=-4",       lambda a, b: a*a + b*b,       4, 1, 4, [0, 1, 0, -1]),
        ("Q(sqrt(-2)), D=-8", lambda a, b: a*a + 2*b*b,     2, 1, 8, [0, 1, 0, 1, 0, -1, 0, -1]),
        ("Q(sqrt(-3)), D=-3", lambda a, b: a*a - a*b + b*b, 6, 1, 3, [0, 1, -1]),
        ("Q(sqrt(-7)), D=-7", lambda a, b: a*a + a*b + 2*b*b, 2, 1, 7, [0, 1, 1, -1, 1, -1, -1]),
    ]
    print("== A. P_K(s) = w_K * zeta_K(s)/zeta(2s) ==")
    for name, Q, w, h, D, chi in fields:
        for s in [mp.mpf(2), mp.mpf(3)]:
            d = prim_sum(Q, s)
            f = w * mp.zeta(s) * mp.dirichlet(s, chi) / mp.zeta(2 * s)
            print(f"  {name:20s} w={w} s={float(s):.0f}: direct={mp.nstr(d,10):>12s} "
                  f"formula={mp.nstr(f,10):>12s} diff={mp.nstr(d-f,3)}")
        # residue formula Res = 12 h /(pi sqrt D)
        print(f"      Residue prediction 12h/(pi sqrt D) = {mp.nstr(12*h/(mp.pi*mp.sqrt(D)),12)}"
              f"   (w * L(1,chi)/zeta(2) = {mp.nstr(w*mp.dirichlet(1,chi)/mp.zeta(2),12)})")
        print()


# ---------------------------------------------------------------- C
def experiment_C(C=400000):
    print("== C. Eisensteinian forest zeta (Zimhoni seeds) ==")

    def W3_forest(s, exclude_mod3=True):
        tot = mp.mpf(0)
        B = int(math.isqrt(C)) + 2
        for b in range(1, B):
            a = 2 * b + 1
            while a * a - a * b + b * b <= C:
                if math.gcd(a, b) == 1 and (not exclude_mod3 or (a + b) % 3 != 0):
                    tot += mp.power(a * a - a * b + b * b, -s)
                a += 1
        return tot

    for s in [mp.mpf(2), mp.mpf(3)]:
        d = W3_forest(s)
        L = mp.zeta(s) * mp.dirichlet(s, [0, 1, -1])
        f = (L / ((1 + mp.power(3, -s)) * mp.zeta(2 * s)) - 1) / 2
        print(f"  forest s={float(s):.0f}: direct={mp.nstr(d,12)} formula={mp.nstr(f,12)} diff={mp.nstr(d-f,3)}")
    print("  (all seeds, incl. multiples of (1-omega)):")
    for s in [mp.mpf(2), mp.mpf(3)]:
        d = W3_forest(s, exclude_mod3=False)
        f = (mp.zeta(s) * mp.dirichlet(s, [0, 1, -1]) / mp.zeta(2 * s) - 1 - mp.power(3, -s)) / 2
        print(f"  all    s={float(s):.0f}: direct={mp.nstr(d,12)} formula={mp.nstr(f,12)} diff={mp.nstr(d-f,3)}")
    print()


# ---------------------------------------------------------------- D
def experiment_D(s=mp.mpf(2), M=250, P=60000):
    print("== D. Q(sqrt(-3)) Hecke angle-twist (infinity type 6) ==")
    def primes_upto(n):
        sv = bytearray(b"\x01") * (n + 1); sv[:2] = b"\x00\x00"
        for i in range(2, int(n ** 0.5) + 1):
            if sv[i]:
                sv[i*i::i] = b"\x00" * (((n - i*i)//i) + 1)
        return [i for i in range(2, n + 1) if sv[i]]

    def rep3(p):
        for b in range(1, int(math.isqrt(p)) + 2):
            d = 4 * p - 3 * b * b
            if d < 0:
                break
            r = math.isqrt(d)
            if r * r == d and (r + b) % 2 == 0:
                a = (r + b) // 2
                if a * a - a * b + b * b == p:
                    return a, b

    def L_psi6(s):
        prod = (1 + mp.power(3, -s)) ** (-1)
        for p in primes_upto(P):
            if p == 3:
                continue
            if p % 3 == 2:
                prod *= (1 - mp.power(p, -2 * s)) ** (-1)
            else:
                a, b = rep3(p)
                z = complex(a - 0.5 * b, math.sqrt(3) / 2 * b)
                e6 = (z / abs(z)) ** 6
                x = complex(e6.real, e6.imag) * float(mp.power(p, -s))
                prod *= 1 / ((1 - x) * (1 - x.conjugate()))
        return prod

    tot = 0j
    for a in range(-M, M + 1):
        for b in range(-M, M + 1):
            if a == 0 and b == 0:
                continue
            if math.gcd(abs(a), abs(b)) != 1:
                continue
            q = a * a - a * b + b * b
            if q > 2 * M * M:
                continue
            z = complex(a - 0.5 * b, math.sqrt(3) / 2 * b)
            tot += (z / abs(z)) ** 6 * float(mp.power(q, -s))
    f = 6 * L_psi6(s) / mp.zeta(2 * s)
    print(f"  s={float(s):.0f}: direct = {mp.nstr(mp.re(tot),10)} (imag {mp.nstr(mp.im(tot),3)})")
    print(f"         6 L(s,psi_6)/zeta(2s) = {mp.nstr(mp.re(f),10)}   diff = {mp.nstr(mp.re(tot)-mp.re(f),3)}")
    print()


if __name__ == "__main__":
    experiment_A_B()
    experiment_C()
    experiment_D()
