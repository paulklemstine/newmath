#!/usr/bin/env python3
r"""
Round 11 numerical tests: primitive-vs-all Dirichlet series and the factor 1/zeta(d s).

Tests:
  1. d=2  F=m^2+n^2 on Z^2\{0}          all = zeta(2s) * prim
  2. d=3  F=j k(j+k), j,k>=1            all = zeta(3s) * prim; prim(s=2)=1/3
  3. d=4  area F=d n(d+n)(2n+d)         gcd-primitive = all/zeta(4s);
                                         Pythagorean seed sum = all/((1+2^{-2s}) zeta(4s))
  4. d=6  G2 form P_G2(u,v)             seed sum = all/((1+3^{-3s}) zeta(6s))
  5. generic positive quartics: m^4+n^4 and (m^2+n^2)^2, all = zeta(4s) prim
  6. non-homogeneous F=m^2+n^2+1        identity fails
All analytic constants use mpmath (30 dps); finite sums use numpy float64.
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 30


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def L_chi4(s):
    """Dirichlet beta L(s, chi_4) = 4^{-s}(zeta(s,1/4)-zeta(s,3/4))."""
    return mp.power(4, -s) * (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4))


def beta(s):
    return L_chi4(s)


# ---------------------------------------------------------------- d=2
def test_d2():
    hdr("1. d=2: F=m^2+n^2 on Z^2\\{0}; all = zeta(2s) * prim")
    for s, N in [(2.0, 1500), (3.0, 1000)]:
        js = np.arange(1, N + 1, dtype=np.int64)
        # positive quadrant m,n >= 1
        jj = js[:, None]
        kk = js[None, :]
        F = (jj.astype(np.float64) ** 2) + (kk.astype(np.float64) ** 2)
        vals = F ** (-s)
        all_q = vals.sum()
        gcdmask = np.gcd(jj, kk) == 1
        prim_q = vals[gcdmask].sum()
        # full lattice: 4 quadrants + 4 axes (m,0),(0,m); primitive axes only (+-1,0),(0,+-1)
        axis_all = np.sum((js.astype(np.float64) ** 2) ** (-s))  # m^{-2s}, m=1..N
        all_full = 4.0 * (all_q + axis_all)
        prim_full = 4.0 * (prim_q + 1.0)
        # analytic
        all_an = 4 * mp.zeta(s) * beta(s)
        prim_an = all_an / mp.zeta(2 * s)
        ratio = all_full / prim_full
        ratio_an = float(mp.zeta(2 * s))
        print(f"\n  s={s:g}, box 1<=m,n<={N}:")
        print(f"    all  direct   = {all_full:.12f}")
        print(f"    all  analytic = {float(all_an):.12f}   diff={all_full-float(all_an):+.3e}")
        print(f"    prim direct   = {prim_full:.12f}")
        print(f"    prim analytic = {float(prim_an):.12f}   diff={prim_full-float(prim_an):+.3e}")
        print(f"    all/prim      = {ratio:.10f},  zeta(2s)={ratio_an:.10f}, diff={ratio-ratio_an:+.3e}")


# ---------------------------------------------------------------- d=3
def a2_sums(N, s):
    """All and primitive sums over 1<=j,k<=N of [j k (j+k)]^{-s}."""
    allsum = 0.0
    primsum = 0.0
    ks = np.arange(1, N + 1, dtype=np.int64)
    kf = ks.astype(np.float64)
    for j in range(1, N + 1):
        vals = (float(j) * kf * (float(j) + kf)) ** (-s)
        allsum += vals.sum()
        mask = np.gcd(j, ks) == 1
        primsum += vals[mask].sum()
    return allsum, primsum


def test_d3():
    hdr("2. d=3: F=j k (j+k), j,k>=1; all = zeta(3s) * prim")
    print("  Direct rectangular sums (ratio converges slowly for small s):")
    for s, Ns in [(0.75, [250, 500, 1000, 2000]), (1.0, [500, 1000, 2000, 4000]),
                  (2.0, [500, 1000])]:
        target = float(mp.zeta(3 * s))
        print(f"\n  s={s:g}: target zeta(3s)={target:.10f}")
        rows = []
        for N in Ns:
            A, P = a2_sums(N, s)
            R = A / P
            rows.append((N, A, P, R))
            print(f"    N={N:5d}  all={A:.10f}  prim={P:.10f}  ratio={R:.10f}  diff={R-target:+.3e}")
        # Richardson extrapolation for error ~ N^{-(3s-2)} (tail scaling)
        alpha = 3 * s - 2
        if len(rows) >= 2:
            N1, _, _, R1 = rows[-2]
            N2, _, _, R2 = rows[-1]
            q = (N2 / N1) ** (-alpha)
            ext = (R2 - q * R1) / (1 - q)
            print(f"    extrap (last two, N^-({alpha:.2f})) = {ext:.10f}  "
                  f"diff(target)={ext-target:+.3e}")
    # s=2 exact check primitive = 1/3 (tail ~ N^-4, N=1000 is plenty)
    A, P = a2_sums(1000, 2.0)
    print(f"\n  s=2, N=1000: primitive sum P = {P:.13f}; 1/3 = {1/3:.13f}; "
          f"diff = {P-1/3:+.3e}")
    print(f"  all sum A = {A:.13f};  pi^6/2835 = {float(mp.pi**6/2835):.13f}; "
          f"diff = {A-float(mp.pi**6/2835):+.3e}")
    print(f"  A/P = {A/P:.13f}; zeta(6) = {float(mp.zeta(6)):.13f}")

    # Exact coefficient-level check: a_n = sum_{g^3|n} p_{n/g^3}
    print("\n  Exact coefficient check a_n = sum_{g^3|n} p_{n/g^3} for n<=Nmax:")
    for Nmax in [200000, 2000000]:
        a = np.zeros(Nmax + 1, dtype=np.int32)
        p = np.zeros(Nmax + 1, dtype=np.int32)
        jmax = int(math.isqrt(Nmax))
        npairs = 0
        for j in range(1, jmax + 1):
            # k^2 + j k - Nmax/j <= 0
            rem = Nmax // j
            kmax = int((-j + math.isqrt(j * j + 4 * rem)) // 2)
            while (kmax + 1) * (j * (j + kmax + 1)) <= Nmax:
                kmax += 1
            while kmax > 0 and kmax * (j * (j + kmax)) > Nmax:
                kmax -= 1
            if kmax < 1:
                continue
            ks = np.arange(1, kmax + 1, dtype=np.int64)
            fs = j * ks * (j + ks)
            npairs += len(fs)
            np.add.at(a, fs, 1)
            mask = np.gcd(j, ks) == 1
            np.add.at(p, fs[mask], 1)
        # expected all coefficients from primitive ones
        b = np.zeros(Nmax + 1, dtype=np.int32)
        gmax = int(round(Nmax ** (1 / 3))) + 2
        for g in range(1, gmax + 1):
            g3 = g * g * g
            if g3 > Nmax:
                break
            b[g3::g3] += p[1:(Nmax // g3) + 1]
        mism = int(np.count_nonzero(a != b))
        nz = int(np.count_nonzero(a))
        print(f"    Nmax={Nmax:8d}: pairs with F<=Nmax = {npairs:7d}, "
              f"nonzero coefficients = {nz:6d}, mismatches = {mism}")


# ---------------------------------------------------------------- d=4 area
def test_d4_area():
    hdr("3. d=4 area: F=d n(d+n)(2n+d), d,n>=1")
    print("  Gcd-primitive: P = all/zeta(4s); Pythagorean seed (d odd, gcd=1):")
    print("  Z_Delta = all/((1+2^{-2s}) zeta(4s)) = P/(1+2^{-2s})")
    for s, N in [(2.0, 500), (3.0, 250)]:
        js = np.arange(1, N + 1, dtype=np.int64)
        jj = js[:, None]
        kk = js[None, :]
        jf = jj.astype(np.float64)
        kf = kk.astype(np.float64)
        F = jf * kf * (jf + kf) * (2 * kf + jf)
        vals = F ** (-s)
        A_all = vals.sum()
        gcdmask = np.gcd(jj, kk) == 1
        P_gcd = vals[gcdmask].sum()
        seedmask = gcdmask & ((jj % 2) == 1)
        Z_seed = vals[seedmask].sum()
        z4 = float(mp.zeta(4 * s))
        z2s = float(mp.zeta(2 * s))
        P_formula = float(mp.mpf(A_all) / mp.zeta(4 * s))
        Z_formula = float(mp.mpf(A_all) / ((1 + mp.power(2, -2 * s)) * mp.zeta(4 * s)))
        print(f"\n  s={s:g}, box N={N}:")
        print(f"    A_all        = {A_all:.12f}")
        print(f"    P_gcd direct = {P_gcd:.12f}   A_all/zeta(4s) = {P_formula:.12f}   "
              f"diff={P_gcd-P_formula:+.3e}")
        print(f"    Z_seed direct= {Z_seed:.12f}   formula        = {Z_formula:.12f}   "
              f"diff={Z_seed-Z_formula:+.3e}")
        print(f"    Z_seed/P_gcd = {Z_seed/P_gcd:.12f};  1/(1+2^(-2s)) = "
              f"{1/(1+2**(-2*s)):.12f}")
    # exact value Z_Delta(2)=1/34
    s, N = 2.0, 500
    js = np.arange(1, N + 1, dtype=np.int64)
    jj, kk = js[:, None], js[None, :]
    F = jj.astype(np.float64) * kk.astype(np.float64) * (jj.astype(np.float64) + kk.astype(np.float64)) * (2 * kk.astype(np.float64) + jj.astype(np.float64))
    vals = F ** (-s)
    mask = (np.gcd(jj, kk) == 1) & ((jj % 2) == 1)
    Z = vals[mask].sum()
    print(f"\n  Z_Delta(2) direct = {Z:.15f}; 1/34 = {1/34:.15f}; diff={Z-1/34:+.2e}")


# ---------------------------------------------------------------- d=6 G2
def test_d6_g2():
    hdr("4. d=6 G2: P_G2(u,v)=u v(u+v)(u+2v)(u+3v)(2u+3v)")
    print("  Seeds gcd(u,v)=1, 3∤u: S_R = A_G2/((1+3^{-3s}) zeta(6s))")
    for s, N in [(2.0, 140), (3.0, 70)]:
        js = np.arange(1, N + 1, dtype=np.int64)
        uu, vv = js[:, None], js[None, :]
        uf, vf = uu.astype(np.float64), vv.astype(np.float64)
        P = uf * vf * (uf + vf) * (uf + 2 * vf) * (uf + 3 * vf) * (2 * uf + 3 * vf)
        vals = P ** (-s)
        A = vals.sum()
        mask = (np.gcd(uu, vv) == 1) & ((uu % 3) != 0)
        S = vals[mask].sum()
        form = float(mp.mpf(A) / ((1 + mp.power(3, -3 * s)) * mp.zeta(6 * s)))
        print(f"\n  s={s:g}, N={N}:")
        print(f"    A_G2 direct   = {A:.12e}")
        print(f"    S_R direct    = {S:.12e}")
        print(f"    formula       = {form:.12e}   diff={S-form:+.3e}")
    # intermediate 3-divisibility and exact rational at s=2
    s, N = 2.0, 140
    js = np.arange(1, N + 1, dtype=np.int64)
    uu, vv = js[:, None], js[None, :]
    uf, vf = uu.astype(np.float64), vv.astype(np.float64)
    P = uf * vf * (uf + vf) * (uf + 2 * vf) * (uf + 3 * vf) * (2 * uf + 3 * vf)
    vals = P ** (-2.0)
    A = vals.sum()
    mask3 = (uu % 3) == 0
    div3 = vals[np.broadcast_to(mask3, vals.shape)].sum()
    print(f"\n  s=2: sum_(3|u) P^{-2}/A = {div3/A:.15f}; 3^{-6} = {3**-6:.15f}")
    print(f"  S_R(2) direct = {vals[(np.gcd(uu, vv) == 1) & ((uu % 3) != 0)].sum():.15e}")
    print(f"  115/1614176   = {115/1614176:.15e}")
    # A_G2(2) from rational reconstruction of round 10: 23/297904566960 * pi^12
    A_pred = float(mp.mpf(23) / 297904566960 * mp.pi ** 12)
    print(f"  A_G2(2) direct= {A:.15e}")
    print(f"  23/297904566960*pi^12 = {A_pred:.15e}  rel diff={(A-A_pred)/A_pred:+.2e}")


# ---------------------------------------------------------------- generic quartics
def generic_quartic_sums(N, s, kind):
    """Full-lattice sums over Z^2\\{0}; returns all, prim, analytic_all, analytic_prim."""
    js = np.arange(1, N + 1, dtype=np.int64)
    jj, kk = js[:, None], js[None, :]
    jf, kf = jj.astype(np.float64), kk.astype(np.float64)
    if kind == "m4+n4":
        F = jf ** 4 + kf ** 4
        axis = np.sum(js.astype(np.float64) ** (-4 * s))
        all_an = None
    elif kind == "(m2+n2)^2":
        F = (jf ** 2 + kf ** 2) ** 2
        axis = np.sum(js.astype(np.float64) ** (-4 * s))
        all_an = 4 * mp.zeta(2 * s) * beta(2 * s)
    vals = F ** (-s)
    all_q = vals.sum()
    prim_q = vals[np.gcd(jj, kk) == 1].sum()
    all_full = 4.0 * (all_q + axis)
    prim_full = 4.0 * (prim_q + 1.0)  # primitive axes: (+-1,0),(0,+-1), F=1
    prim_an = None if all_an is None else all_an / mp.zeta(4 * s)
    return all_full, prim_full, all_an, prim_an


def test_generic_quartic():
    hdr("5. Generic positive definite quartics (Z^2\\{0})")
    for kind in ["m4+n4", "(m2+n2)^2"]:
        print(f"\n  F = {kind}:")
        for s, N in [(1.0, 1200), (2.0, 800)]:
            A, P, Aan, Pan = generic_quartic_sums(N, s, kind)
            z4 = float(mp.zeta(4 * s))
            print(f"    s={s:g} N={N}: all={A:.10f} prim={P:.10f} "
                  f"A/P={A/P:.10f} zeta(4s)={z4:.10f} diff={A/P-z4:+.2e}")
            if Aan is not None:
                print(f"      analytic all={float(Aan):.10f} diff={A-float(Aan):+.2e}; "
                      f"analytic prim={float(Pan):.10f} diff={P-float(Pan):+.2e}")


# ---------------------------------------------------------------- non-homogeneous
def test_nonhomogeneous():
    hdr("6. Non-homogeneous F=m^2+n^2+1 (Z^2\\{0}) -- identity should FAIL")
    for s, N in [(2.0, 1200), (3.0, 700)]:
        js = np.arange(1, N + 1, dtype=np.int64)
        jj, kk = js[:, None], js[None, :]
        jf, kf = jj.astype(np.float64), kk.astype(np.float64)
        F = jf ** 2 + kf ** 2 + 1.0
        vals = F ** (-s)
        all_full = 4.0 * (vals.sum() + np.sum((js.astype(np.float64) ** 2 + 1.0) ** (-s)))
        prim_full = 4.0 * (vals[np.gcd(jj, kk) == 1].sum() + 2.0 ** (-s))
        z2s = float(mp.zeta(2 * s))
        print(f"  s={s:g}, N={N}: all={all_full:.10f} prim={prim_full:.10f}")
        print(f"    all/prim = {all_full/prim_full:.8f}; zeta(2s)={z2s:.8f}; "
              f"diff={all_full/prim_full-z2s:+.3e}  (identity fails)")


if __name__ == "__main__":
    test_d2()
    test_d3()
    test_d4_area()
    test_d6_g2()
    test_generic_quartic()
    test_nonhomogeneous()
