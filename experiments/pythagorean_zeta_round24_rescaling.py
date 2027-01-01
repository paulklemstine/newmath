#!/usr/bin/env python3
"""
Round 24 -- rational rescalings and zeta isolation for the Berggren/Gaussian tree.

Main identities verified here (all for Re(s) sufficiently large; meromorphic continuation
extends them where indicated):

  w = s/2,  chi = chi_{-4},  L(w) = L(w, chi_{-4})

  Z_T(w)       = sum_{primitive triples (a,b,c)} c^{-w}
               = 1/2 ( zeta(w) L(w) / ((1 + 2^{-w}) zeta(2w)) - 1 )

  Z_T^{1/2}(s) = Z_T(s/2)
               = 1/2 ( zeta(s/2) L(s/2) / ((1 + 2^{-s/2}) zeta(s)) - 1 )

  Lattice sums (height sqrt(c)):
    Z_all(s)  = sum_{(m,n)!=0} (m^2+n^2)^{-s/2}
              = 4 zeta(s/2) L(s/2)                         [NOT 4 zeta(s)L(s)]
    Z_prim(s) = sum_{gcd(m,n)=1} (m^2+n^2)^{-s/2}
              = Z_all(s)/zeta(s)
              = 4 zeta(s/2) L(s/2)/zeta(s)                 [NOT 4 L(s)]
    Z_odd(s)  = sum_{m+n odd} (m^2+n^2)^{-s/2}
              = (1 - 2^{-s/2}) Z_all(s)
              = 4 (1 - 2^{-s/2}) zeta(s/2) L(s/2)
    S_odd(s)  = sum_{gcd=1, m+n odd} (m^2+n^2)^{-s/2}       (includes 4 units)
              = Z_prim(s)/(1 + 2^{-s/2})
              = 4 zeta(s/2) L(s/2)/((1 + 2^{-s/2}) zeta(s))
              = 8 Z_T^{1/2}(s) + 4.

  Hence the exact "working identity" isolating zeta:
    zeta(s) = Z_all(s)/Z_prim(s)
            = Z_all(s) / ((1 + 2^{-s/2})(8 Z_T^{1/2}(s) + 4))
            = Z_odd(s) / ((1 - 2^{-s}) (8 Z_T^{1/2}(s) + 4)).

  All integer Pythagorean triples = linear scalings (ka,kb,kc), C = kc:
    Z_all,lin^{1/2}(s) = zeta(s/2) Z_T^{1/2}(s),   ratio = zeta(s/2) (not zeta(s)).
  Square/parameter scalings (km,kn), C = k^2 c:
    Z_all,sq^{1/2}(s)  = zeta(s) Z_T^{1/2}(s)
                       = 1/2 ( zeta(s/2)L(s/2)/(1+2^{-s/2}) - zeta(s) ),
    ratio = zeta(s), BUT this is not the set of all integer triples.

Requires: mpmath, numpy.
"""
import math
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 35

CHI4 = [0, 1, 0, -1]  # chi_{-4}(n), n mod 4


def L(s):
    return mp.dirichlet(s, CHI4)


# Closed forms in the rescaled variable s (height sqrt(c) has exponent s)
def Z_T_half(s):
    w = s / 2
    return (mp.zeta(w) * L(w) / ((1 + mp.power(2, -w)) * mp.zeta(2 * w)) - 1) / 2


def Z_all_lat(s):
    w = s / 2
    return 4 * mp.zeta(w) * L(w)


def Z_prim_lat(s):
    w = s / 2
    return 4 * mp.zeta(w) * L(w) / mp.zeta(2 * w)


def Z_odd_lat(s):
    w = s / 2
    return (1 - mp.power(2, -w)) * Z_all_lat(s)


def S_odd_lat(s):
    w = s / 2
    return 4 * mp.zeta(w) * L(w) / ((1 + mp.power(2, -w)) * mp.zeta(2 * w))


def build_tables(N):
    """SPF + multiplicative coefficients for n <= N."""
    spf = np.zeros(N + 1, dtype=np.int32)
    lim = int(math.isqrt(N))
    for i in range(2, lim + 1):
        if spf[i] == 0:
            sl = spf[i * i::i]
            mask = sl == 0
            sl[mask] = i
    rem = spf[2:] == 0
    idx = np.nonzero(rem)[0] + 2
    spf[idx] = idx

    # arrays indexed 0..N
    omega = np.zeros(N + 1, dtype=np.int8)
    adm = np.zeros(N + 1, dtype=np.bool_)
    prod1 = np.zeros(N + 1, dtype=np.int32)  # product (e_p+1) over p=1 mod 4
    bad = np.zeros(N + 1, dtype=np.int16)    # number of inert p=3 mod4 with odd exponent
    cnt = np.zeros(N + 1, dtype=np.int8)     # exponent of spf
    adm[1] = True
    prod1[1] = 1
    s = spf.tolist()
    om = [0] * (N + 1)
    ad = [False] * (N + 1)
    pr = [0] * (N + 1)
    bd = [0] * (N + 1)
    ct = [0] * (N + 1)
    ad[1] = True
    pr[1] = 1
    for n in range(2, N + 1):
        p = s[n]
        m = n // p
        if m % p == 0:
            ct[n] = ct[m] + 1
            om[n] = om[m]
            if p % 4 == 1:
                e = ct[n]  # new exponent of p
                pr[n] = pr[m] // e * (e + 1)
            else:
                pr[n] = pr[m]
        else:
            ct[n] = 1
            om[n] = om[m] + 1
            if p % 4 == 1:
                pr[n] = pr[m] * 2
            else:
                pr[n] = pr[m]
        ad[n] = ad[m] and (p % 4 == 1)
        if p % 4 == 3:
            if m % p == 0:
                # old exponent ct[m]: if odd, it was counted; new exponent even removes it
                if ct[m] % 2 == 1:
                    bd[n] = bd[m] - 1
                else:
                    bd[n] = bd[m] + 1
            else:
                bd[n] = bd[m] + 1
        else:
            bd[n] = bd[m]
    omega[:] = np.array(om, dtype=np.int8)
    adm[:] = np.array(ad, dtype=np.bool_)
    prod1[:] = np.array(pr, dtype=np.int32)
    bad[:] = np.array(bd, dtype=np.int16)
    cnt[:] = np.array(ct, dtype=np.int8)

    # r2(n) = 4 prod1(n) if all inert exponents even else 0
    r2 = np.zeros(N + 1, dtype=np.int64)
    ok = bad == 0
    ok[0] = False
    r2[ok] = 4 * prod1[ok].astype(np.int64)

    # tree coefficient a(n) = 2^{omega-1} on admissible n>1 (odd automatically since 2 not 1 mod4)
    a_tree = np.zeros(N + 1, dtype=np.int64)
    nz = adm & (np.arange(N + 1) > 1)
    a_tree[nz] = 2 ** (omega[nz].astype(np.int64) - 1)

    # S_odd coefficient: 4 at n=1; 4*2^omega on admissible n>1
    s_odd = np.zeros(N + 1, dtype=np.int64)
    s_odd[1] = 4
    s_odd[nz] = 4 * (2 ** omega[nz].astype(np.int64))

    # primitive all-pairs coefficient: cprim(n) = sum_{d^2|n} mu(d) r2(n/d^2)
    # compute with Mobius up to sqrt(N)
    M = int(math.isqrt(N))
    mu = np.ones(M + 1, dtype=np.int8)
    isp = np.ones(M + 1, dtype=bool)
    isp[:2] = False
    for i in range(2, int(math.isqrt(M)) + 1):
        if isp[i]:
            isp[i * i::i] = False
    mu[0] = 0
    for p in np.nonzero(isp)[0]:
        mu[p::p] = -mu[p::p]
        if p * p <= M:
            mu[p * p::p * p] = 0
    cprim = r2.copy()
    for d in range(2, M + 1):
        if mu[d] != 0:
            d2 = d * d
            cprim[d2::d2] += int(mu[d]) * r2[1:N // d2 + 1]
    # explanation: n=d2*m, cprim[n] += mu[d]*r2[m] (loop updates n=d2,2d2,...)
    # Build r2_odd coefficients (n odd only)
    r2_odd = r2.copy()
    r2_odd[0::2] = 0
    return r2, a_tree, s_odd, cprim, r2_odd


def corrected_sum(coeffs, N, u, residue):
    """sum_{n<=N} coeffs[n] n^{-u}, plus pole tail residue * X^{1-u}/(u-1)."""
    idx = np.nonzero(coeffs[: N + 1])[0]
    ns = idx.astype(np.float64)
    cs = coeffs[idx].astype(np.float64)
    val = np.sum(cs * np.power(ns, -u))
    X = N + 0.5
    tail = residue * X ** (1.0 - u) / (u - 1.0)
    return mp.mpf(float(val)) + mp.mpf(float(tail)), mp.mpf(float(val)), mp.mpf(float(tail))


def main():
    t0 = time.time()
    N = 1_000_000
    print("=" * 78)
    print("Round 24 rescaling / isolation numerical verification")
    print(f"mpmath dps={mp.mp.dps}; direct coefficient sieve N={N}")
    print("=" * 78)
    r2, a_tree, s_odd, cprim, r2_odd = build_tables(N)
    print(f"[sieve built in {time.time()-t0:.1f}s]")

    # ---------- exact coefficient checks ----------
    # Verify the Dirichlet-series identities coefficient-by-coefficient (all s at once)
    # 1. Z_prim coeff = S_odd(coeff) + 2^{-u} S_odd => cprim(n) = s_odd(n) + s_odd(n/2)
    pred = s_odd.copy()
    # n even: shift s_odd by factor 1/2 in index
    pred[2::2] += s_odd[1:N // 2 + 1]
    bad1 = np.count_nonzero((pred - cprim)[: N + 1])
    # 2. Z_odd coeff = (1-2^{-u}) Z_all coeff => r2_odd(n) = r2(n) - r2(n/2) for even n
    pred2 = r2.copy()
    pred2[2::2] -= r2[1:N // 2 + 1]
    bad2 = np.count_nonzero((pred2 - r2_odd)[: N + 1])
    # 3. tree: 8 a_tree + 4 delta_{n=1} = s_odd
    pred3 = 8 * a_tree
    pred3[1] += 4
    bad3 = np.count_nonzero((pred3 - s_odd)[: N + 1])
    print("\n-- Exact coefficient checks (0 mismatches expected for n<=N) --")
    print(f"  Z_prim(n) = S_odd(n) + S_odd(n/2):       mismatches = {bad1}")
    print(f"  Z_odd(n)  = Z_all(n) - Z_all(n/2):       mismatches = {bad2}")
    print(f"  S_odd(n)  = 8*Z_T(n) + 4*[n=1]:          mismatches = {bad3}")

    # ---------- direct sums at s=3,4,5 with pole-tail correction ----------
    print("\n-- Direct Dirichlet sums (pole-tail corrected) vs closed forms --")
    print("   u = s/2.  Tail correction: R * N^{1-u}/(u-1).")
    print(f"   {'s':>4s} {'object':>9s} {'direct+tail':>22s} {'closed form':>22s} {'abs diff':>11s}")
    for s_int in (3, 4, 5):
        s = mp.mpf(s_int)
        u = s / 2
        rows = [
            ("Z_T^1/2", a_tree, 1 / (2 * mp.pi), Z_T_half(s)),
            ("S_odd", s_odd, 4 / mp.pi, S_odd_lat(s)),
            ("Z_all", r2, mp.pi, Z_all_lat(s)),
            ("Z_prim", cprim, mp.pi / mp.zeta(2), Z_prim_lat(s)),
            ("Z_odd", r2_odd, mp.pi / 2, Z_odd_lat(s)),
        ]
        for name, arr, res, exact in rows:
            tot, raw, tail = corrected_sum(arr, N, float(u), res)
            print(f"   {s_int:4d} {name:>9s} {mp.nstr(tot,18):>22s} {mp.nstr(exact,18):>22s}"
                  f" {mp.nstr(abs(tot-exact),3):>11s}")

    # ---------- quotient and scaling identities at s=3,4,5 ----------
    print("\n-- Quotient / rescaling identities (closed form, 35 dps) --")
    for s_int in (3, 4, 5):
        s = mp.mpf(s_int)
        zt = Z_T_half(s)
        za = Z_all_lat(s)
        zp = Z_prim_lat(s)
        so = S_odd_lat(s)
        zo = Z_odd_lat(s)
        lin = mp.zeta(s / 2) * zt
        par = mp.zeta(s) * zt
        par_formula = (mp.zeta(s / 2) * L(s / 2) / (1 + mp.power(2, -s / 2)) - mp.zeta(s)) / 2
        print(f"  s={s_int}:")
        print(f"    Z_all/Z_prim - zeta(s)                    = {mp.nstr(za/zp - mp.zeta(s),3)}")
        print(f"    Z_all/((1+2^(-s/2))*(8 Z_T+4)) - zeta(s) = {mp.nstr(za/((1+mp.power(2,-s/2))*(8*zt+4)) - mp.zeta(s),3)}")
        print(f"    Z_odd/((1-2^(-s))*(8 Z_T+4)) - zeta(s)   = {mp.nstr(zo/((1-mp.power(2,-s))*(8*zt+4)) - mp.zeta(s),3)}")
        print(f"    8 Z_T + 4 - S_odd                        = {mp.nstr(8*zt+4-so,3)}")
        print(f"    Z_all,lin/(zeta(s/2)*Z_T) - 1            = {mp.nstr(lin/(mp.zeta(s/2)*zt)-1,3)}")
        print(f"    Z_all,sq/(zeta(s)*Z_T) - 1               = {mp.nstr(par/(mp.zeta(s)*zt)-1,3)}")
        print(f"    Z_all,sq - 1/2(...)                      = {mp.nstr(par-par_formula,3)}")
        print(f"    [paper's Z_prim=4L(s)]: Z_prim - 4L(s,chi) = {mp.nstr(zp - 4*L(s),6)}")
        print(f"    [paper's Z_T^1/2]=2L(s)/...: Z_T - 2L(s)/(1+2^(-s/2)) = "
              f"{mp.nstr(zt - 2*L(s)/(1+mp.power(2,-s/2)),6)}")

    # ---------- poles at first Riemann zeros ----------
    print("\n-- Non-cancellation of numerator at first 5 Riemann zeros s=rho --")
    print("   Z_T^{1/2}(s) has a pole at s=rho with residue")
    print("   Res = (1/2) * zeta(rho/2) L(rho/2,chi) / ((1+2^{-rho/2}) zeta'(rho)).")
    for k in range(1, 6):
        rho = mp.zetazero(k)
        z_half = mp.zeta(rho / 2)
        L_half = L(rho / 2)
        fac = 1 + mp.power(2, -rho / 2)
        zp = mp.diff(mp.zeta, rho)
        res = (z_half * L_half / (fac * zp)) / 2
        print(f"  k={k}: gamma={mp.nstr(rho.imag,12):>10s} |zeta(rho/2)|={mp.nstr(abs(z_half),6):>9s}"
              f" |L(rho/2)|={mp.nstr(abs(L_half),6):>9s} |Res|={mp.nstr(abs(res),6):>9s}")

    # ---------- special values / Laurent data ----------
    print("\n-- Selected special values --")
    print("  s=0: Z_T^(1/2) = -3/8 = -0.375;  S_odd = 1")
    print("  s=1: Z_T^(1/2) = -1/2 (simple zero of 1/zeta(s) cancels; regular); S_odd = 0")
    print("  s=4: Z_T^(1/2) = Z_T(2) =", mp.nstr(Z_T_half(mp.mpf(4)),18))
    print("  s=6: Z_T^(1/2) = Z_T(3) =", mp.nstr(Z_T_half(mp.mpf(6)),18))
    print(f"  Res_{{s=2}} Z_T^(1/2) = {mp.nstr((mp.mpf(1)/(2*mp.pi))*2,15)} (1/pi = {mp.nstr(1/mp.pi,15)})")
    print(f"  Res_{{s=2}} S_odd     = {mp.nstr(8/mp.pi,15)}")
    print(f"  Res_{{s=2}} Z_all     = {mp.nstr(2*mp.pi,15)}")
    print(f"  Res_{{s=2}} Z_prim    = {mp.nstr(2*mp.pi/mp.zeta(2),15)}")

    # ---------- perimeter / area rescaling sanity ----------
    print("\n-- Other natural heights: exact series and alpha-scaling --")
    # Area: Z_Delta(w) = A_B2(w)/((1+2^{-2w}) zeta(4w)), A_B2 = xi_B2
    # so Z_Delta^alpha(s) = Z_Delta(alpha s).  Verify at alpha=1/2 (s=2 -> w=1):
    # poles of Z_Delta^1/2 at s=2w: main s=1 (from w=1/2), scaled zeros s=rho/2 (Re 1/4).
    print("  area:   Z_Delta^a(s) = A_B2(a s)/((1+2^{-2 a s}) zeta(4 a s));")
    print("          poles at s=1/(2a), s=rho/(4a) (from 1/zeta(4a s)), local Re=0.")
    print("  legs:   Z_a^a(s)=Z_a(a s), Z_b^a(s)=Z_b(a s) with round-4 closed forms;")
    print("          for a=1/2 denominators become zeta(s), numerators zeta(s/2)^2.")
    print("  perim:  p=2m(m+n)=2uv, u<v<2u, gcd(u,v)=1, v odd:")
    print("          Z_per^a(s)=2^{-a s} sum_{u<v<2u, gcd=1, v odd} (uv)^{-a s}.")
    # Numerical check of corrected perimeter region at w=2
    W = 2000
    Sp = mp.mpf(0)
    for u in range(1, W):
        for v in range(u + 1, min(2 * u, W)):
            if v % 2 == 1 and math.gcd(u, v) == 1:
                Sp += mp.power(u * v, -2)
    # direct primitive triple perimeter sum with c up to N via tree seeds
    Zper_direct = mp.mpf(0)
    for m in range(2, int(math.isqrt(4 * W)) + 3):
        if 2 * m * (m + 1) > 4 * W:
            break
        for n in range(1, m):
            if math.gcd(m, n) == 1 and (m + n) % 2 == 1:
                p = 2 * m * (m + n)
                if p <= 4 * W:  # modest direct cutoff
                    Zper_direct += mp.power(p, -2)
    print(f"  perimeter(s=2) restricted double sum (U={W}) = {mp.nstr(Sp/4,12)}")
    print(f"  perimeter(s=2) direct triples p<=8000         = {mp.nstr(Zper_direct,12)}")
    print(f"  [round-5 unrestricted-region value 0.07991341 is NOT Z_per(2)]")

    print(f"\n[done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
