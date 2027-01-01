#!/usr/bin/env python3
"""Round 11 catalog experiments: oriented spectral zeta quotient and B2 spine."""
import math
import mpmath as mp

mp.mp.dps = 60


def spectral_zeta_C(s):
    """Catalog Mobius.OInt.spectralZetaC s = zeta(s)^2 (1 - 2^{-s})."""
    return mp.zeta(s) ** 2 * (1 - mp.power(2, -s))


def area_denom(s):
    return (1 + mp.power(2, -2 * s)) * mp.zeta(4 * s)


def area_spectral_quotient(s):
    return spectral_zeta_C(2 * s) * mp.zeta(4 * s) / (
        mp.zeta(2 * s) ** 2 * spectral_zeta_C(4 * s)
    )


def test_area_identity():
    print("== Task 1: oriented spectral zeta quotient ==")
    print("spectralZetaC(x) = zeta(x)^2 * (1 - 2^{-x})")
    print("Compare 1/D(s) with SC(2s) zeta(4s)/(zeta(2s)^2 SC(4s))")
    points = [mp.mpf(2), mp.mpf(3), mp.mpc(2, 1), mp.mpc(3, 2), mp.mpc("1.5", "3.2")]
    for s in points:
        lhs = 1 / area_denom(s)
        rhs = area_spectral_quotient(s)
        rel = abs(lhs - rhs) / abs(lhs)
        print(f"  s={s}: relerr={mp.nstr(rel, 8)}")
    # Exact s=2: A_all(2)=pi^8/302400, Z_Delta(2)=1/34.
    pi = mp.pi
    A2 = pi ** 8 / 302400
    Z2 = A2 / area_denom(mp.mpf(2))
    print(f"  s=2: A_all(2)*formula = {mp.nstr(Z2, 30)}, 1/34 = {mp.nstr(mp.mpf(1)/34, 30)}")
    # Quarter-period odd points: 1 + 2^{-2s} = 0, SC(4s)=0, while SC(2s) != 0.
    pp = 2 * mp.pi / mp.log(2) * 1j
    print("  odd quarter-period points s=-(2m+1)*periodPoint/4:")
    for m in range(-3, 4):
        s = -(2 * m + 1) * pp / 4
        val1 = abs(1 + mp.power(2, -2 * s))
        val2 = abs(spectral_zeta_C(4 * s))
        val3 = abs(spectral_zeta_C(2 * s))
        print(
            f"    m={m:2d}: |1+2^(-2s)|={mp.nstr(val1, 5)}, "
            f"|SC(4s)|={mp.nstr(val2, 5)}, |SC(2s)|={mp.nstr(val3, 5)}"
        )
    # Even quarter-period points (s=periodPoint/2) cancel in the ratio: both SC(2s),SC(4s) vanish?
    print("  even quarter-period point s=periodPoint/2:")
    s = pp / 2
    print(
        f"    |SC(2s)|={mp.nstr(abs(spectral_zeta_C(2*s)), 5)}, "
        f"|SC(4s)|={mp.nstr(abs(spectral_zeta_C(4*s)), 5)}, "
        f"|1+2^(-2s)|={mp.nstr(abs(1+mp.power(2,-2*s)), 5)}"
    )


def b2_seed(n):
    m, q = 1, 0
    for _ in range(n):
        m, q = 2 * m + q, m
    return m, q


def b2_iter(n):
    a, b, c = 3, 4, 5
    for _ in range(n):
        a, b, c = a + 2 * b + 2 * c, 2 * a + b + 2 * c, 2 * a + 2 * b + 3 * c
    return a, b, c


def test_b2_spine():
    print("\n== Task 3: B2 Berggren spine all-n checks ==")
    print("b2Seed 0..9:", [b2_seed(n) for n in range(10)])
    # Conic alternation, B2iter formula, leg difference, hypotenuse recurrence
    hyp = []
    ok = True
    for n in range(1000):
        m, q = b2_seed(n)
        sign = (-1) ** n
        if m * m - 2 * m * q - q * q != sign:
            ok = False
            print("  conic fail at", n)
            break
        hyp.append(m * m + q * q)
        if n + 1 <= 200:
            a, b, c = b2_iter(n)
            mpair, qpair = b2_seed(n + 1)
            if not (
                a == mpair * mpair - qpair * qpair
                and b == 2 * mpair * qpair
                and c == mpair * mpair + qpair * qpair
            ):
                ok = False
                print("  B2iter bridge fail at", n, (a, b, c), (mpair, qpair))
                break
            if b - a != (-1) ** n:
                ok = False
                print("  leg diff fail at", n)
                break
            if a * a + b * b != c * c:
                ok = False
                print("  pyth fail at", n)
                break
    print("  conic alternation n<1000:", ok)
    rec_ok = all(hyp[n + 2] == 6 * hyp[n + 1] - hyp[n] for n in range(len(hyp) - 2))
    print("  hyp recurrence H(n+2)=6H(n+1)-H(n) for n<998:", rec_ok)
    print("  first hyp:", hyp[:8])
    # Completeness check: enumerate all m>0, n>=0, m<=M solving m^2-2mn-n^2=±1.
    M = 200000
    found = set()
    for q in range(0, M + 1):
        for val in (1, -1):
            # (m-q)^2 - 2 q^2 = val  ->  m = q + sqrt(2q^2 + val)
            r2 = 2 * q * q + val
            if r2 < 0:
                continue
            r = math.isqrt(r2)
            if r * r == r2:
                m = q + r
                if 0 < m <= M:
                    found.add((m, q))
    generated = set()
    k = 0
    while True:
        p = b2_seed(k)
        if p[0] > M:
            break
        generated.add(p)
        k += 1
    # If M bound on m, there might be generated pair with m>M but q<M not relevant;
    # every found pair with m<=M must be generated; check both directions with bound.
    found_bounded = {p for p in found if p[0] <= M}
    gen_bounded = {p for p in generated if p[0] <= M}
    print(f"  completeness enumeration m<={M}: found={len(found_bounded)}, generated={len(gen_bounded)}, equal={found_bounded == gen_bounded}")
    if found_bounded != gen_bounded:
        print("    diff found-gen:", sorted(found_bounded - gen_bounded)[:5])
        print("    diff gen-found:", sorted(gen_bounded - found_bounded)[:5])
    # check all m<=M with n<=m maybe our loop q runs up to M so includes m<=M only n=q<=M; okay.
    print("  generated pairs up to m<=200000:", len(gen_bounded), sorted(gen_bounded)[:8], "...", sorted(gen_bounded)[-2:])


if __name__ == "__main__":
    test_area_identity()
    test_b2_spine()
