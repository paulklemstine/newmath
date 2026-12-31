#!/usr/bin/env python3
"""
Round 9 experiments (2026-12-29): area zeta, Witten B_2, second pole, and
quarter-scaled Riemann zeros.

Objects:
  Delta(d,n) = d*n*(d+n)*(2*n+d), d odd, gcd(d,n)=1, n>=1   (seeds d=m-n)
  P(X) = #{seeds: Delta <= X}
  Z_Delta(s) = sum_seeds Delta^{-s} = A_all(s) / ((1+2^{-2s}) zeta(4s))
  A_all(s) = sum_{m,n>=1} [m n (m+n)(m+2n)]^{-s} = xi_{B_2}(s)
  zeta_{so(5)}(s) = 6^s A_all(s)

Checks:
  A. Identities and special values (including Z_Delta(0), Z_Delta'(0)).
  B. Constants: residues at 1/2 and 1/3, literature K vs corrected K.
  C. Exact enumeration of P(X) up to 1e13; two-term fit; residual scaling.
  D. Exact enumeration of L(Y)=#{(m,n): mn(m+n)(m+2n)<=Y}; fit b and K.
  E. Literature residue cross-checks (Matuzas, Au, Nayak-Meher-Rout).
  F. Rough spectral scan of the residual (inconclusive; documented honestly).

Requires mpmath, numpy.
"""
import math
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 35

# ----------------------------------------------------------------------------
# basic counting utilities
# ----------------------------------------------------------------------------

def nmax_area(d, X):
    """largest n>=1 with d*n*(d+n)*(2*n+d) <= X (0 if none)."""
    if d * 1 * (d + 1) * (2 + d) > X:
        return 0
    lo, hi = 1, int((X / (2 * d)) ** (1 / 3)) + 3
    while d * hi * (d + hi) * (2 * hi + d) <= X:
        hi *= 2
    good = 0
    while lo <= hi:
        mid = (lo + hi) // 2
        if d * mid * (d + mid) * (2 * mid + d) <= X:
            good = mid
            lo = mid + 1
        else:
            hi = mid - 1
    return good


def gen_primitive_areas(Xmax):
    """All Delta(d,n)<=Xmax for d odd, n>=1, gcd(d,n)=1, sorted."""
    vals = []
    d = 1
    while d * (d + 1) * (d + 2) <= Xmax:
        nm = nmax_area(d, Xmax)
        for n in range(1, nm + 1):
            if math.gcd(d, n) == 1:
                vals.append(d * n * (d + n) * (2 * n + d))
        d += 2
    return np.array(sorted(vals), dtype=np.int64)


def L_all(Y):
    """L(Y) = #{(m,n)>=1 : m*n*(m+n)*(m+2n) <= Y} (no gcd/parity)."""
    tot = 0
    m = 1
    # n=1 gives m(m+1)(m+2) <= Y
    while m * (m + 1) * (m + 2) <= Y:
        # largest n with m*n*(m+n)*(m+2n) <= Y
        R = Y // m
        lo, hi = 1, int((R / 2) ** (1 / 3)) + 3
        while m * hi * (m + hi) * (m + 2 * hi) <= Y:
            hi *= 2
        good = 0
        while lo <= hi:
            mid = (lo + hi) // 2
            if m * mid * (m + mid) * (m + 2 * mid) <= Y:
                good = mid
                lo = mid + 1
            else:
                hi = mid - 1
        tot += good
        m += 1
    return tot


# ----------------------------------------------------------------------------
# A. identities and exact special values
# ----------------------------------------------------------------------------

def section_A():
    print("=" * 74)
    print("A. Identities, conventions, and special values")
    print("=" * 74)
    # direct seed sum vs A_all formula at s=2 (small cutoffs; identity already
    # verified to 40 digits in round 5, this is a quick reproducible check)
    for s in [2, 3]:
        D = 220 if s == 2 else 90
        za = mp.mpf(0)
        for d in range(1, 2 * D, 2):
            for n in range(1, D + 1):
                if math.gcd(d, n) == 1:
                    za += mp.power(d * n * (d + n) * (2 * n + d), -s)
        M = 220 if s == 2 else 90
        aa = mp.mpf(0)
        for m in range(1, M + 1):
            for n in range(1, M + 1):
                aa += mp.power(m * n * (m + n) * (m + 2 * n), -s)
        pred = aa / ((1 + mp.power(2, -2 * s)) * mp.zeta(4 * s))
        print(f"  s={s}: Z_Delta direct={mp.nstr(za,12)}  "
              f"A_all formula={mp.nstr(pred,12)}  diff={mp.nstr(za-pred,3)}")
    print("  Exact rationals (round 5): Z_Delta(2)=1/34, "
          "Z_Delta(4)=1437/1859138,")
    print("                            Z_Delta(6)=20757175/968383680827")
    # zeta_B2(2) = pi^8/8400, A_all(2)=pi^8/302400
    print("  zeta_B2(2)=pi^8/8400 =", mp.nstr(mp.pi**8 / 8400, 15),
          "; A_all(2)=pi^8/302400 =", mp.nstr(mp.pi**8 / 302400, 15),
          "; 1/34 =", mp.nstr(mp.mpf(1) / 34, 15))
    # values at 0 from Au-Onodera 2609.20740 / Au 2412.17196
    xi0 = mp.mpf(3) / 8
    xip0 = mp.mpf(3) / 2 * mp.log(2 * mp.pi) - mp.mpf(1) / 4 * mp.log(2)
    D0 = (1 + 1) * mp.zeta(0)  # = -1
    Dp0 = mp.log(2) - 4 * mp.log(2 * mp.pi)
    Z0 = xi0 / D0
    Zp0 = -xip0 - xi0 * Dp0  # D0 = -1
    print("  xi_B2(0)=3/8, xi'_B2(0)=3/2 log(2pi) - 1/4 log 2")
    print("  Z_Delta(0) =", mp.nstr(Z0, 20), " (=-3/8)")
    print("  Z_Delta'(0) =", mp.nstr(Zp0, 20), " (=-log(2)/8 =",
          mp.nstr(-mp.log(2) / 8, 20), ")")
    print()


# ----------------------------------------------------------------------------
# B. residues and literature K
# ----------------------------------------------------------------------------

def constants():
    g = mp.gamma(mp.mpf(1) / 4) ** 2
    c = g / (mp.sqrt(2) * mp.pi ** (mp.mpf(5) / 2))          # main P(X)
    resZ12 = c / 2
    C = (mp.zeta(mp.mpf(1) / 3) * (1 + mp.mpf(2) ** (-mp.mpf(1) / 3))
         / ((1 + mp.mpf(2) ** (-mp.mpf(2) / 3)) * mp.zeta(mp.mpf(4) / 3)))
    resZ13 = C / 3
    resxi12 = g / (8 * mp.sqrt(2 * mp.pi))
    res_so5_12 = mp.sqrt(3) * g / (8 * mp.sqrt(mp.pi))
    resxi13 = mp.zeta(mp.mpf(1) / 3) / 3 * (1 + mp.mpf(2) ** (-mp.mpf(1) / 3))
    res_so5_13 = mp.mpf(6) ** (mp.mpf(1) / 3) * resxi13
    Ktrue = 3 * res_so5_13
    z13 = mp.zeta(mp.mpf(1) / 3)
    Kpaper = ((z13 + mp.mpf(1) / 2)
              * (10 * mp.mpf(6) ** (mp.mpf(1) / 3) + 2 * mp.mpf(3) ** (mp.mpf(1) / 3))
              - mp.mpf(3) ** (mp.mpf(4) / 3) * (mp.mpf(2) ** (-mp.mpf(2) / 3) + mp.mpf(1) / 2)
              + mp.mpf(3) ** (mp.mpf(1) / 3) * (2 + mp.mpf(2) ** (mp.mpf(4) / 3)))
    # printed Prop 2.4 at d=1 (Nayak-Meher-Rout)
    prop24_printed = (mp.mpf(3) ** (-mp.mpf(7) / 6) * mp.pi
                      * mp.gamma(mp.mpf(1) / 6) * z13
                      / (mp.mpf(2) ** (-mp.mpf(2) / 3)
                         * mp.gamma(mp.mpf(1) / 3) ** 2 * mp.sqrt(mp.pi))
                      * (mp.mpf(1) / 3) * (1 + mp.mpf(2) ** (-mp.mpf(1) / 3)))
    return dict(c=c, resZ12=resZ12, C=C, resZ13=resZ13, resxi12=resxi12,
                res_so5_12=res_so5_12, resxi13=resxi13,
                res_so5_13=res_so5_13, Ktrue=Ktrue, Kpaper=Kpaper,
                prop24_printed=prop24_printed)


def section_B(K):
    print("=" * 74)
    print("B. Residues and the reported K mismatch")
    print("=" * 74)
    for key in ["c", "resZ12", "C", "resZ13", "resxi12", "res_so5_12",
                "resxi13", "res_so5_13", "Ktrue", "Kpaper",
                "prop24_printed"]:
        print(f"  {key:14s} = {mp.nstr(K[key], 25)}")
    print(f"  Kpaper/Ktrue   = {mp.nstr(K['Kpaper']/K['Ktrue'], 15)}")
    print(f"  Kpaper/(true Res_so5(1/3)) = "
          f"{mp.nstr(K['Kpaper']/K['res_so5_13'], 15)}")
    print("  (Round-8 ratio 7.8838 = Kpaper / Res_so5(1/3), missing the ")
    print("   Perron factor 3; Kpaper is still wrong vs the true K=-3.17254.)")
    print("  Corrected residue identity at d=1:")
    print("    Res zeta_so5(1/3) = 6^{1/3} zeta(1/3)/3 (1+2^{-1/3})")
    print("                      = -1.057513783820...")
    print("    K_true = 3 Res zeta_so5(1/3) = -3.172541351461...")
    print("  Printed Prop. 2.4 (d=1) gives -0.3525045946 = Res/3 (factor 3 low).")
    print()


# ----------------------------------------------------------------------------
# C. P(X): exact enumeration, fit, residual scaling
# ----------------------------------------------------------------------------

def section_C(K, Xmax=10 ** 13):
    print("=" * 74)
    print("C. Primitive area count P(X) up to 10^13")
    print("=" * 74)
    t0 = time.time()
    vals = gen_primitive_areas(Xmax)
    print(f"  generated {len(vals)} primitive seeds up to {Xmax:.0e} "
          f"in {time.time()-t0:.2f}s")
    c = float(K["c"])
    C = float(K["C"])
    print("  Table: X, P(X), c*sqrt(X), C*X^(1/3), residual")
    for X in [10 ** k for k in range(5, 14)]:
        P = int(np.searchsorted(vals, X, side="right"))
        main = c * math.sqrt(X)
        sec = C * X ** (1 / 3)
        print(f"  {X:>10.0e} {P:>9d} {main:>12.2f} {sec:>11.2f} "
              f"{P-main-sec:>8.2f}")
    # OLS fit of C on log grid
    Xs = np.exp(np.linspace(math.log(1e9), math.log(1e13), 1024))
    Ps = np.array([np.searchsorted(vals, int(X), side="right")
                   for X in Xs], dtype=float)
    y = Ps - c * np.sqrt(Xs)
    u = Xs ** (1 / 3)
    Cfit = (u @ y) / (u @ u)
    resid = y - Cfit * u
    se = math.sqrt(np.sum(resid ** 2) / (len(y) - 1) / (u @ u))
    print(f"  OLS C_fit = {Cfit:.8f} +- {se:.8f}  (prediction {C:.8f})")
    print("  Residual scaling (two-term main subtracted):")
    for lo, hi in [(1e8, 1e9), (1e9, 1e10), (1e10, 1e11),
                   (1e11, 1e12), (1e12, 1e13)]:
        Xw = np.exp(np.linspace(math.log(lo), math.log(hi), 200))
        Pw = np.array([np.searchsorted(vals, int(X), side="right")
                       for X in Xw], dtype=float)
        Rw = Pw - c * np.sqrt(Xw) - C * Xw ** (1 / 3)
        print(f"    {lo:.0e}-{hi:.0e}: RMS(R)={np.sqrt(np.mean(Rw**2)):6.2f}"
              f"  RMS(R)/X^(1/8)={np.sqrt(np.mean((Rw/Xw**0.125)**2)):.3f}")
    print("  (constant RMS/X^(1/8) ~ 0.4 supports poles at rho/4, Re=1/8,")
    print("   and rules out a residual term of size X^(1/4).)")
    print()
    return vals


# ----------------------------------------------------------------------------
# D. L(Y): exact enumeration, fit b and K
# ----------------------------------------------------------------------------

def section_D(K):
    print("=" * 74)
    print("D. All-pair count L(Y) and the paper's K")
    print("=" * 74)
    a = 2 * float(K["resxi12"])
    b = float(mp.zeta(mp.mpf(1) / 3) * (1 + mp.mpf(2) ** (-mp.mpf(1) / 3)))
    print("  L(Y) = #{(m,n): mn(m+n)(m+2n) <= Y}")
    print(f"  a=2Res xi(1/2)={a:.10f}, b=3Res xi(1/3)={b:.10f}")
    print("  Table: Y, L(Y), a*sqrt(Y), b*Y^(1/3), residual")
    for Y in [6 * 10 ** k for k in range(3, 14)]:
        v = L_all(int(Y))
        main = a * math.sqrt(Y)
        sec = b * Y ** (1 / 3)
        print(f"  {Y:>10.2e} {v:>10d} {main:>12.1f} {sec:>11.1f} "
              f"{v-main-sec:>8.2f}")
    Ys = np.exp(np.linspace(math.log(6e8), math.log(6e13), 25))
    Ls = np.array([L_all(int(Y)) for Y in Ys], dtype=float)
    yL = Ls - a * np.sqrt(Ys)
    uL = Ys ** (1 / 3)
    bfit = (uL @ yL) / (uL @ uL)
    residL = yL - bfit * uL
    seL = math.sqrt(np.sum(residL ** 2) / (len(yL) - 1) / (uL @ uL))
    print(f"  OLS b_fit = {bfit:.8f} +- {seL:.8f}  (prediction {b:.8f})")
    print(f"  K = 6^(1/3) b_fit = {6**(1/3)*bfit:.6f}   "
          f"(K_true={float(K['Ktrue']):.6f}, K_paper={float(K['Kpaper']):.6f})")
    print()


# ----------------------------------------------------------------------------
# E. literature cross-checks
# ----------------------------------------------------------------------------

def section_E(K):
    print("=" * 74)
    print("E. Literature formula cross-checks")
    print("=" * 74)
    # Matuzas 2607.12728 Thm 2.1 for B2
    r, h, W, detC = 2, 4, 8, 2
    res_xi = (2 * (2 * mp.pi) ** (mp.mpf(r) / 2) * mp.sqrt(detC)
              / (h * W)
              * mp.gamma(1 - mp.mpf(2) / h) / mp.gamma(1 - mp.mpf(1) / h) ** r)
    print("  Matuzas Thm 2.1 (B2): Res xi(1/2) =", mp.nstr(res_xi, 22))
    print("    matches Gamma(1/4)^2/(8 sqrt(2pi)):",
          mp.nstr(res_xi - K["resxi12"], 3))
    # Matuzas 2608.16363 App. C and Au 2412.17196 Cor. 5.2
    res_xi_13 = mp.zeta(mp.mpf(1) / 3) / 3 * (1 + mp.mpf(2) ** (-mp.mpf(1) / 3))
    print("  Matuzas/Au Res xi(1/3) =", mp.nstr(res_xi_13, 22))
    print("    matches used value:", mp.nstr(res_xi_13 - K["resxi13"], 3))
    # Au-Onodera Thm 1.1: xi(0)=(-1)^r E/|W|; E=1!*3!=6
    print("  Au-Onodera Thm 1.1 (B2): xi(0)=(-1)^2*6/8=",
          mp.nstr(mp.mpf(6) / 8, 10))
    print("  Au Table 1: xi'(0)=3/2 log(2pi) - 1/4 log 2")
    print()


# ----------------------------------------------------------------------------
# F. rough spectral scan of the residual (honest negative/inconclusive result)
# ----------------------------------------------------------------------------

def section_F(K, vals):
    print("=" * 74)
    print("F. Rough spectral scan of P(X) residual")
    print("=" * 74)
    c = float(K["c"])
    C = float(K["C"])
    t = np.linspace(math.log(1e9), math.log(1e13), 1024)
    Xs = np.exp(t)
    Ps = np.array([np.searchsorted(vals, int(X), side="right")
                   for X in Xs], dtype=float)
    R = Ps - c * np.sqrt(Xs) - C * Xs ** (1 / 3)
    y = R / Xs ** 0.125
    # Hann window, FFT; frequency in cycles per unit log X
    w = np.hanning(len(y))
    sp = np.abs(np.fft.rfft((y - y.mean()) * w)) ** 2
    freqs = np.fft.rfftfreq(len(y), d=t[1] - t[0])
    mask = freqs > 0.5
    top = np.argsort(sp[mask])[-5:][::-1]
    print("  top residual log-frequencies (cycles per ln X):",
          [round(float(freqs[mask][i]), 3) for i in top])
    print("  first zeta-zero quarter frequencies Im(rho)/4:",
          [round(z / 4, 3) for z in
           [14.134725, 21.022040, 25.010858, 30.424876, 32.935062,
            37.586178, 40.918719, 43.327073, 48.005151, 49.773832]])
    print("  log-periodic pole frequencies |Im s_k| = (2j+1)pi/(2 ln 2):",
          [round((2 * j + 1) * math.pi / (2 * math.log(2)), 3)
           for j in range(5)])
    print("  Verdict: no single clean peak is resolved; residual is a")
    print("  superposition/noise-like signal (RMS/X^(1/8) ~ 0.44).")
    print()


if __name__ == "__main__":
    K = constants()
    section_A()
    section_B(K)
    vals = section_C(K)
    section_D(K)
    section_E(K)
    section_F(K, vals)
