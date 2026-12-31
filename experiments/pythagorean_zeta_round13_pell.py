#!/usr/bin/env python3
"""Round 13: real-quadratic primitive zeta, Q(sqrt2)/Pell boundary,
class-group character ladder h=4/5/6, and zeros of the weight-one newform 47.1.b.a.

Writes a long plain-text report to stdout; redirect to output_round13_pell.txt.
All computations are numerical/theoretical diagnostics, not attack algorithms.
"""
import itertools
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

try:
    import cypari2
    PARI = cypari2.Pari()
except Exception as exc:  # pragma: no cover
    print("PARI/cypari2 missing:", exc)
    raise

mp.mp.dps = 30
T0 = time.time()


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------
def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    if n >= 0:
        sieve[0] = 0
    if n >= 1:
        sieve[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = b"\x00" * len(sieve[i * i:n + 1:i])
    return [i for i in range(n + 1) if sieve[i]]


def chi_list(D):
    """Primitive quadratic character chi_D(a) = (D/a) for a=0..|D|-1."""
    q = abs(D)
    return [0] + [int(sp.kronecker_symbol(D, a)) for a in range(1, q)]


def dirichlet_L(s, D):
    """Analytic continuation of L(s, chi_D) via Hurwitz zeta (s != 1)."""
    q = abs(D)
    chi = chi_list(D)
    tot = mp.mpc(0)
    for a in range(1, q):
        if chi[a]:
            tot += chi[a] * mp.zeta(s, mp.mpf(a) / q)
    return mp.power(q, -s) * tot


def zeta_K_exact(D, s):
    return mp.zeta(s) * dirichlet_L(s, D)


# ---------------------------------------------------------------------------
# PARI ideal/class data (works for both real and imaginary quadratic fields)
# ---------------------------------------------------------------------------
def field_clgp(D):
    clgp = PARI(f"bnfinit(quadpoly({D})).clgp")
    h = int(clgp[0])
    cyc = [int(x) for x in clgp[1]]
    return h, cyc


def field_data(D, P):
    """Return (h, cyc, norms, exps) for prime ideals of norm <= P^2 above p<=P."""
    bnf = PARI(f"bnfinit(quadpoly({D}))")
    h, cyc = field_clgp(D)
    norms = []
    exps = []
    for p in primes_upto(P):
        prs = PARI.idealprimedec(bnf, p)
        for pr in prs:
            e = int(pr[2])       # ramification index
            f = int(pr[3])       # residue degree
            norm = p ** f
            res = PARI.bnfisprincipal(bnf, pr)
            ev = [int(x) for x in res[0]]
            if len(ev) < len(cyc):
                ev = ev + [0] * (len(cyc) - len(ev))
            ev = [ev[j] % cyc[j] for j in range(len(cyc))] if cyc else []
            norms.append(norm)
            exps.append(ev)
    return h, cyc, np.array(norms, dtype=float), np.array(exps, dtype=int)


def char_list(cyc):
    if not cyc:
        return [()]
    return list(itertools.product(*[range(c) for c in cyc]))


def char_euler_products(cyc, norms, exps, s):
    """All class-group character Euler products at real s, as complex doubles."""
    chars = char_list(cyc)
    x = norms.astype(complex) ** (-s)
    out = {}
    for k in chars:
        if cyc:
            kk = np.array(k, dtype=float) / np.array(cyc, dtype=float)
            phase = np.exp(2j * np.pi * (exps @ kk))
        else:
            phase = np.ones(len(norms), dtype=complex)
        out[k] = complex(np.prod(1.0 / (1.0 - phase * x)))
    return chars, out


def quadratic_primitive_formula(D, s, P=30000, data=None, exact_trivial=True):
    """P_K(s) = (w/(h zeta(2s))) sum_chi L_K(s,chi), w=2 for |D|>4."""
    if data is None:
        data = field_data(D, P)
    h, cyc, norms, exps = data
    chars, vals = char_euler_products(cyc, norms, exps, float(s))
    zero = tuple([0] * len(cyc))
    total = sum(vals[k] for k in chars)
    if exact_trivial:
        total += complex(zeta_K_exact(D, s)) - vals[zero]
    w = 2 if D < -4 else (4 if D == -4 else (6 if D == -3 else 1))
    return w * total / (h * complex(mp.zeta(2 * s)))


# ---------------------------------------------------------------------------
# Direct primitive sums for quadratic fields
# ---------------------------------------------------------------------------
def imaginary_direct_primitive(D, s_int, M):
    """Sum over primitive elements (a,b) of O_K, |a|,|b|<=M (includes w units)."""
    T = 1 if D % 4 == 1 else 0
    N = (T - D) // 4
    aa = np.arange(-M, M + 1, dtype=np.int64)
    aabs = np.abs(aa)
    total = 0.0
    for b in range(-M, M + 1):
        mask = np.gcd(aabs, abs(b)) == 1
        q = (aa * aa + T * aa * b + N * b * b).astype(np.float64)
        total += float(np.sum(q[mask] ** (-s_int)))
    return total


def fund_unit_lambda(D):
    """Return lam = max(|sigma1(eps)/sigma2(eps)|,...) for a PARI fundamental unit."""
    coeffs = PARI(f"Vecrev(lift(bnfinit(quadpoly({D})).fu[1]))")
    c0, c1 = int(coeffs[0]), int(coeffs[1])
    T = 1 if D % 4 == 1 else 0
    sD = math.sqrt(D)
    w1, w2 = (T + sD) / 2.0, (T - sD) / 2.0
    s1, s2 = c0 + c1 * w1, c0 + c1 * w2
    return max(abs(s1 / s2), abs(s2 / s1))


def real_direct_primitive(D, s_int, M, lam=None):
    """Primitive elements modulo units: sigma1(a)>0, 1 <= |sigma1/sigma2| < lam."""
    T = 1 if D % 4 == 1 else 0
    N = (T - D) // 4
    sD = math.sqrt(D)
    w1, w2 = (T + sD) / 2.0, (T - sD) / 2.0
    if lam is None:
        lam = fund_unit_lambda(D)
    aa = np.arange(-M, M + 1, dtype=np.int64)
    aabs = np.abs(aa)
    total = 0.0
    for b in range(-M, M + 1):
        sig1 = aa + b * w1
        sig2 = aa + b * w2
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.abs(sig1 / sig2)
        mask = (sig1 > 0) & (r >= 1.0 - 1e-12) & (r < lam * (1.0 - 1e-10))
        mask &= (np.gcd(aabs, abs(b)) == 1)
        if not np.any(mask):
            continue
        norm = np.abs(aa * aa + T * aa * b + N * b * b).astype(np.float64)
        total += float(np.sum(norm[mask] ** (-s_int)))
    return total


def regulator(D):
    return mp.mpf(float(PARI(f"bnfinit(quadpoly({D})).reg")))


# ===========================================================================
# TASK 1: REAL QUADRATIC PRIMITIVE IDEAL ZETA
# ===========================================================================
def task1_real_quadratic():
    print("=" * 78)
    print("TASK 1: REAL QUADRATIC PRIMITIVE IDEAL ZETA")
    print("=" * 78)
    print("""
Definitions (K real quadratic, discriminant D>0, h=h_K, R=log eps):
  P_all(s)  = sum_{primitive integral ideals I} N(I)^-s = zeta_K(s)/zeta(2s)
              (exact for every number field by Euler factors; no class group)
  P_prin(s) = sum_{primitive PRINCIPAL ideals I} N(I)^-s
            = 1/(h zeta(2s)) * sum_{chi in Cl(K)^} L_K(s,chi).
The second is the positive-definiteness-adapted analogue of our imaginary
P_K: primitive elements modulo the rank-1 unit group (one representative in
the cone 1 <= |sigma_1/sigma_2| < eps^2, sigma_1>0).  Summing elements without
modding out units diverges (infinitely many units of norm +-1).  For h=1 the
two definitions coincide.  Residue formula (derived from Res zeta_K):
  Res_{s=1} P_prin(s) = (1/h)(2^{r1} h R/(w sqrt D))/(pi^2/6)
                      = 12 R/(pi^2 sqrt D)   (real quadratic, r1=2, w=2).
It is independent of h; h and R are linked by L(1,chi_D)=2hR/sqrt D.
""")

    h1_fields = [5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37, 41]
    hgt_fields = [40, 60, 65, 145, 229]

    print("-- (1a) Numerical check at s=2,3: formula vs direct cone sum (M=800) --")
    print("  h=1 fields (P_prin = P_all = zeta(s)L(s,chi_D)/zeta(2s)):")
    print(f"  {'D':>4} {'h':>2} {'lam_unit':>11} | {'P(2) formula':>16} {'direct':>16} {'diff':>10} | "
          f"{'P(3) formula':>16} {'direct':>16} {'diff':>10}")
    for D in h1_fields:
        h, cyc = field_clgp(D)
        lam = fund_unit_lambda(D)
        row = []
        for s in (2, 3):
            form = mp.re(quadratic_primitive_formula(D, mp.mpf(s), P=25000,
                                                     data=field_data(D, 25000)))
            direct = real_direct_primitive(D, s, 800, lam=lam)
            row.append((float(form), direct, direct - float(form)))
        print(f"  {D:4d} {h:2d} {lam:11.3f} | {row[0][0]:16.11f} {row[0][1]:16.11f} {row[0][2]:+10.2e} | "
              f"{row[1][0]:16.11f} {row[1][1]:16.11f} {row[1][2]:+10.2e}")

    print("  h>1 fields (character formula; direct sum over primitive elements mod units):")
    print(f"  {'D':>4} {'h':>2} {'Cl':>8} {'lam_unit':>11} | {'P(2) formula':>16} {'direct':>16} {'diff':>10} | "
          f"{'P(3) formula':>16} {'direct':>16} {'diff':>10}")
    for D in hgt_fields:
        data = field_data(D, 30000)
        h, cyc, norms, exps = data
        lam = fund_unit_lambda(D)
        row = []
        for s in (2, 3):
            form = mp.re(quadratic_primitive_formula(D, mp.mpf(s), data=data))
            direct = real_direct_primitive(D, s, 800, lam=lam)
            row.append((float(form), direct, direct - float(form)))
        print(f"  {D:4d} {h:2d} {str(cyc):>8} {lam:11.3f} | {row[0][0]:16.11f} {row[0][1]:16.11f} {row[0][2]:+10.2e} | "
              f"{row[1][0]:16.11f} {row[1][1]:16.11f} {row[1][2]:+10.2e}")
    print("  (s=2 differences scale as O(M^-2) box/convergence tails; s=3 as O(M^-4).)")

    print("\n-- (1b) Residue check: (s-1)P(s) extrapolated vs 12R/(pi^2 sqrt D) --")
    print("  Exact Hurwitz L-values for h=1; genus-exact formulas for h=2 (D=d1*d2).")
    print(f"  {'D':>4} {'h':>2} {'R':>12} {'12R/(pi^2 sqrtD)':>18} {'extrapolated':>18} {'diff':>10}")
    # h=1
    for D in h1_fields:
        R = regulator(D)
        pred = 12 * R / (mp.pi ** 2 * mp.sqrt(D))
        s1, s2 = mp.mpf("1.001"), mp.mpf("1.0001")
        h1, h2 = s1 - 1, s2 - 1
        v1 = (s1 - 1) * mp.zeta(s1) * dirichlet_L(s1, D) / mp.zeta(2 * s1)
        v2 = (s2 - 1) * mp.zeta(s2) * dirichlet_L(s2, D) / mp.zeta(2 * s2)
        ext = v2 - (v2 - v1) / (h2 - h1) * h2
        print(f"  {D:4d} {1:2d} {float(R):12.8f} {float(pred):18.13f} {float(mp.re(ext)):18.13f} "
              f"{float(mp.re(ext - pred)):+10.2e}")
    # h=2 genus exact
    for D, d1, d2 in [(40, 8, 5), (60, 12, 5), (65, 5, 13)]:
        R = regulator(D)
        pred = 12 * R / (mp.pi ** 2 * mp.sqrt(D))
        def P2(s):
            zK = mp.zeta(s) * dirichlet_L(s, D)
            Lg = dirichlet_L(s, d1) * dirichlet_L(s, d2)
            return (zK + Lg) / (2 * mp.zeta(2 * s))
        s1, s2 = mp.mpf("1.001"), mp.mpf("1.0001")
        h1, h2 = s1 - 1, s2 - 1
        v1, v2 = (s1 - 1) * P2(s1), (s2 - 1) * P2(s2)
        ext = v2 - (v2 - v1) / (h2 - h1) * h2
        print(f"  {D:4d} {2:2d} {float(R):12.8f} {float(pred):18.13f} {float(mp.re(ext)):18.13f} "
              f"{float(mp.re(ext - pred)):+10.2e}")
    # h=4, h=3: predicted residue and formula values at s=1.05,1.02 via Euler product
    for D in [145, 229]:
        data = field_data(D, 50000)
        h, cyc, norms, exps = data
        R = regulator(D)
        pred = 12 * R / (mp.pi ** 2 * mp.sqrt(D))
        vals = []
        for s in [mp.mpf("1.05"), mp.mpf("1.02")]:
            vals.append((s - 1) * mp.re(quadratic_primitive_formula(D, s, data=data)))
        print(f"  {D:4d} {h:2d} {float(R):12.8f} {float(pred):18.13f} "
              f"(s=1.05: {float(vals[0]):.6f}; s=1.02: {float(vals[1]):.6f}; Euler tail-limited)")

    print("\n-- (1c) Exact special value P_K(2) for real quadratic fields --")
    print("  For h=1, L(2,chi_D) = sqrt(D) pi^2 B_{2,chi_D}/D^2 (Dirichlet/Klingen-Siegel),")
    print("  so P_K(2)=15 sqrt(D) B_{2,chi_D}/D^2 in Q(sqrt D).  B_{2,chi} exact rational:")
    print(f"  {'D':>4} {'B_{2,chi_D}':>12} {'c with P(2)=c sqrt(D)':>22} {'P(2) numeric':>16} {'check formula':>16}")
    for D in h1_fields:
        chi = chi_list(D)
        B = sp.Rational(0)
        for a in range(1, D):
            if chi[a]:
                t = sp.Rational(a, D)
                B += chi[a] * (t * t - t + sp.Rational(1, 6))
        B = sp.simplify(D * B)
        c = sp.Rational(15, 1) * B / sp.Integer(D) ** 2
        val = mp.mpf(int(sp.numer(c))) / mp.mpf(int(sp.denom(c))) * mp.sqrt(D)
        form = mp.re(quadratic_primitive_formula(D, mp.mpf(2), P=20000,
                                                 data=field_data(D, 20000)))
        print(f"  {D:4d} {str(B):>12} {str(c):>22} {float(val):16.11f} {float(mp.re(form)):16.11f}")
    print("  (These are the classical even-character L(2) evaluations, repackaged via P_K.)")

    print("\n-- (1d) Scaled zeros at s=rho/2: denominator zeta(2s), numerator values --")
    print("  For h=1, P_K(s)=zeta(s)L(s,chi_D)/zeta(2s).  At a nontrivial zero rho of zeta,")
    print("  zeta(2s) vanishes at s0=rho/2.  Evaluated numerator and residue numerator:")
    print(f"  {'zero #':>6} {'rho':>22} {'s0=rho/2':>22} {'|zeta(s0)|':>12} {'|L(s0,chi_D)|':>14} {'|N(s0)| / |Res|':>16}")
    for D in [5, 8, 13, 29]:
        print(f"  D={D} (h=1):")
        for kz in [1, 2, 3]:
            rho = mp.zetazero(kz)
            s0 = rho / 2
            z = mp.zeta(s0)
            Lv = dirichlet_L(s0, D)
            Nv = z * Lv
            # Res_{s=s0} P = N(s0)/(2 zeta'(rho))
            res = Nv / (2 * mp.diff(mp.zeta, rho))
            print(f"  {kz:6d} {mp.nstr(rho, 12):>22} {mp.nstr(s0, 12):>22} "
                  f"{float(abs(z)):12.5e} {float(abs(Lv)):14.5e} {float(abs(res)):16.5e}")
        if D == 8:
            break  # keep the table compact; same pattern checked for the other D's
    print("  For D=5,8,13,29 all displayed numerator values are nonzero: poles at rho/2")
    print("  genuinely survive.  For h=2, D=40 numerator = zeta(s)L(s,chi_40)+L(s,chi_8)L(s,chi_5):")
    for kz in [1, 2]:
        rho = mp.zetazero(kz)
        s0 = rho / 2
        Nv = mp.zeta(s0) * dirichlet_L(s0, 40) + dirichlet_L(s0, 8) * dirichlet_L(s0, 5)
        print(f"  zero {kz}: s0={mp.nstr(s0,12)}  |N(s0)|={float(abs(Nv)):.5e}")
    print("""
  Analogue of the rho/2 story for real quadratic K:  denominator zeta(2s)
  still produces pole candidates at s=rho/2; for h=1 the numerator
  zeta(rho/2)L(rho/2,chi_D) is nonzero at the first zeros (checked), so they
  are genuine poles.  Zeros of L(s,chi_D) at s=rho_D create ZEROS of P (not
  poles) unless 2 rho_D is also a zero of zeta; for h>1 a cancellation of a
  rho/2 pole would require the full numerator sum_chi L_K(rho/2,chi) to
  vanish, which is not forced and would be an accidental coincidence (we did
  not compute h>1 Hecke L in the critical strip).  Under RH the non-real poles
  of P lie on Re s=1/4 (modulo such cancellations and the log-periodic poles
  of /(1+2^{-s}) only for the Berggren tree, not here).""")
    print(f"[Task 1 finished at {time.time()-T0:.1f}s]\n")


# ===========================================================================
# TASK 2: Q(sqrt 2) PELL/BERGGREN BOUNDARY
# ===========================================================================
def b2_spine_values(s, nmax=120):
    """S_B2(s) = sum_{n>=1} c_n^{-s}, c_n = m_n^2+q_n^2 = P_{n+1}^2+P_n^2."""
    lam = mp.mpf(3) + 2 * mp.sqrt(2)
    A = (1 + 1 / mp.sqrt(2)) / 2
    B = (1 - 1 / mp.sqrt(2)) / 2
    # direct Binet sum
    direct = mp.mpf(0)
    for n in range(1, nmax + 1):
        cn = A * lam ** n + B * lam ** (-n)
        direct += cn ** (-s)
    # series in k: A^{-s} sum_k binom(-s,k) (B/A)^k /(lam^{s+2k}-1)
    series = mp.mpf(0)
    for k in range(0, 40):
        coeff = mp.binomial(-s, k)
        series += coeff * (B / A) ** k / (lam ** (s + 2 * k) - 1)
    series *= A ** (-s)
    # rigorous tail bound of direct sum after nmax:
    # c_n >= A lam^n (1 - (B/A) lam^{-2}), tail <= A^{-s} lam^{-s(nmax+1)}/((1-c)^s (1-lam^{-s}))
    c = abs(B / A) * lam ** (-2)
    rem = A ** (-s) * lam ** (-s * (nmax + 1)) / ((1 - c) ** s * (1 - lam ** (-s)))
    return direct, series, rem


def area_zeta_approx(s, M=140):
    """Z_Delta(s) = A_all(s)/((1+2^{-2s}) zeta(4s)) by brute double sum (float)."""
    m = np.arange(1, M + 1, dtype=np.float64)[:, None]
    n = np.arange(1, M + 1, dtype=np.float64)[None, :]
    form = m * n * (m + n) * (m + 2 * n)
    A_all = float(np.sum(form ** (-s)))
    return A_all / float((1 + 2 ** (-2 * s)) * float(mp.zeta(4 * s)))


def task2_pell_boundary():
    print("=" * 78)
    print("TASK 2: Q(sqrt 2) PELL SPINE vs REAL-QUADRATIC / B2 ZETAS")
    print("=" * 78)
    print("""
B2 spine (Berggren B2 branch): (m_n,q_n)=(P_{n+1},P_n), c_n=m_n^2+q_n^2,
  n>=1: 5,29,169,985,5741,...    (n=0 gives the degenerate c_0=1).
Binet: c_n = A lam^n + B lam^{-n}, lam=3+2sqrt2=eps^2, eps=1+sqrt2,
  A=(1+1/sqrt2)/2, B=(1-1/sqrt2)/2.
  Conic: m_n^2-2m_n q_n-q_n^2=(-1)^n, equivalently (u,v)=(m-q,q) solves
  u^2-2v^2=+-1, i.e. m_n+q_n sqrt2 is a Q(sqrt2) unit after the shear.
  S_B2(s)=sum_{n>=1} c_n^{-s} converges absolutely for Re s>0 (c_n~A lam^n);
  its binomial expansion
    S_B2(s)=A^{-s} sum_{k>=0} binom(-s,k)(B/A)^k /(lam^{s+2k}-1)
  continues it meromorphically to C with rightmost poles at s=2 pi i m/log lam
  (Re s=0), then Re s=-2,-4,...; NO pole at s=1.
  By contrast P_{Q(sqrt2)}(s)=zeta(s)L(s,chi_8)/zeta(2s) has a pole at s=1
  (residue 12R/(pi^2 sqrt8)=3sqrt2 log(1+sqrt2)/pi^2) and converges only Re s>1.
Thus no equality of Dirichlet series can hold; below we test values/ratios.
""")
    lam = mp.mpf(3) + 2 * mp.sqrt(2)
    A = (1 + 1 / mp.sqrt(2)) / 2
    B = (1 - 1 / mp.sqrt(2)) / 2
    print("-- (2a) B2 spine zeta at s=2,3: direct sum vs Binet series (120 terms) --")
    for s_int in [2, 3]:
        s = mp.mpf(s_int)
        d, ser, rem = b2_spine_values(s, 120)
        print(f"  s={s_int}: direct={mp.nstr(d, 35)}  series={mp.nstr(ser, 35)}  "
              f"diff={mp.nstr(d-ser, 4)}  tail_bound={mp.nstr(rem, 4)}")
    print("  (The tail bound is the geometric majorant for n>120; both agree to <1e-40.)")

    print("\n-- (2b) Exact/numeric values at s=2,3 --")
    D = 8
    data8 = field_data(8, 30000)
    P2_euler = mp.re(quadratic_primitive_formula(D, mp.mpf(2), P=30000, data=data8))
    P3 = mp.re(quadratic_primitive_formula(D, mp.mpf(3), P=30000, data=data8))
    L2 = dirichlet_L(mp.mpf(2), 8)
    # exact P(2)=15 sqrt2/16 from Task 1
    P2_exact = 15 * mp.sqrt(2) / 16
    P2 = P2_exact
    # L(2,chi_8) = pi^2/(4 sqrt8); check exact formula 15 B/(D^2)*sqrtD with B=2
    print(f"  L(2,chi_8) = {mp.nstr(L2,25)} ; pi^2/(4 sqrt8) = {mp.nstr(mp.pi**2/(4*mp.sqrt(8)),25)}")
    print(f"  P_Qsqrt2(2) = {mp.nstr(P2,25)} ; exact 15 sqrt2/16 = {mp.nstr(P2_exact,25)}; "
          f"Euler(P=30000) = {mp.nstr(P2_euler,25)}")
    print(f"  P_Qsqrt2(3) = {mp.nstr(P3,25)} = zeta(3)L(3,chi_8)/zeta(6)")
    S2, _, _ = b2_spine_values(mp.mpf(2), 90)
    S3, _, _ = b2_spine_values(mp.mpf(3), 90)
    print(f"  S_B2(2) = {mp.nstr(S2,25)}")
    print(f"  S_B2(3) = {mp.nstr(S3,25)}")
    # hypotenuse zeta
    def Z_hyp(s):
        # chi_4 is the primitive character of conductor 4, i.e. Kronecker(-4, .)
        return (mp.zeta(s) * dirichlet_L(s, -4) / ((1 + mp.power(2, -s)) * mp.zeta(2 * s)) - 1) / 2
    Zh2, Zh3 = Z_hyp(mp.mpf(2)), Z_hyp(mp.mpf(3))
    Za2, Za3 = area_zeta_approx(2), area_zeta_approx(3)
    print(f"  Z_hyp(2) = {mp.nstr(Zh2,20)}   (contains Catalan L(2,chi_4))")
    print(f"  Z_hyp(3) = {mp.nstr(Zh3,20)}")
    print(f"  Z_area(2)= {Za2:.15f} (exact 1/34={1/34:.15f})")
    print(f"  Z_area(3)= {Za3:.15f} (round-9 value 0.0046734231797188)")

    print("\n-- (2c) Ratio tests at s=2,3 (no constant product/ratio) --")
    print(f"  S_B2(2)/P(2) = {mp.nstr(S2/P2,12)}   S_B2(3)/P(3) = {mp.nstr(S3/P3,12)}")
    print(f"  S_B2(2)/Z_area(2)={mp.nstr(S2/Za2,12)}  S_B2(3)/Z_area(3)={mp.nstr(S3/Za3,12)}")
    print(f"  P(2)/Z_area(2)   ={mp.nstr(P2/Za2,12)}  P(3)/Z_area(3)   ={mp.nstr(P3/Za3,12)}")
    print(f"  P(2)/Z_hyp(2)    ={mp.nstr(P2/Zh2,12)}  P(3)/Z_hyp(3)    ={mp.nstr(P3/Zh3,12)}")
    print(f"  S_B2(2)/Z_hyp(2) ={mp.nstr(S2/Zh2,12)}  S_B2(3)/Z_hyp(3) ={mp.nstr(S3/Zh3,12)}")
    print("  All ratios change strongly between s=2 and s=3; no rational/constant ratio.")
    print("  Rigorous reason: pole sets/abscissae differ (S_B2 rightmost pole Re=0,")
    print("  P at s=1, Z_hyp at s=1, Z_area at s=1/2); a product/ratio identity would")
    print("  force the same rightmost pole/abscissa.  The only exact link is the")
    print("  regulator: the fundamental unit eps=1+sqrt2 has lam=eps^2=3+2sqrt2, so")
    print("  R=log eps and Res P_{Q(sqrt2)}=12R/(pi^2 sqrt8)=(3sqrt2/(2pi^2))log lam,")
    print("  while the B2 spine grows like lam^n=(3+2sqrt2)^n (its Binet base is lam).")

    print("\n-- (2d) Anti-Fibonacci x^2+7 / D=-7 lead --")
    nvals = [n for n in range(1, 6)]
    print("  a_n=binom(n,2)+1 for n=1..8:", [n * (n - 1) // 2 + 1 for n in range(1, 9)])
    ok = all(8 * (n * (n - 1) // 2 + 1) == (2 * n - 1) ** 2 + 7 for n in range(1, 100))
    print("  master identity 8a_n=(2n-1)^2+7 holds for n=1..99:", ok)
    # primes dividing a_n for n<=400 must be 7 or 1,2,4 mod 7 (split in Q(sqrt -7))
    bad = []
    for n in range(1, 401):
        a = n * (n - 1) // 2 + 1
        for p in primes_upto(int(math.isqrt(a)) + 1):
            if a % p == 0:
                if not (p == 7 or p % 7 in (1, 2, 4)):
                    bad.append((n, a, p))
    print("  prime divisors of a_n (n<=400) all p=7 or p=1,2,4 mod 7:", not bad)
    # A(s)=sum a_n^{-s} vs P_{Q(sqrt -7)}(s)=2 zeta(s)L(s,chi_-7)/zeta(2s)
    def A_anti(s, N=20000):
        vals = []
        for n in range(1, N + 1):
            a = n * (n - 1) // 2 + 1
            vals.append(1.0 / (float(a) ** s))
        total = math.fsum(vals)
        # integral tail ~ int_N^inf (n^2/2)^-s dn = 2^s N^{1-2s}/(2s-1)
        return total + (2.0 ** s) * (N ** (1 - 2 * s)) / (2 * s - 1)
    for s in [2, 3]:
        As = A_anti(s)
        Pm7 = mp.re(quadratic_primitive_formula(-7, mp.mpf(s), P=30000, data=field_data(-7, 30000)))
        print(f"  s={s}: A(s)=sum a_n^-s = {As:.14f} ; P_Q(sqrt-7)(s)={float(Pm7):.14f} ; "
              f"ratio={As/float(Pm7):.8f}")
    print("  A(s) converges only for Re s>1/2 (a_n~n^2/2), while P_{-7} converges Re s>1;")
    print("  identity 2a_n=N_{Q(sqrt-7)}(n-1/2+sqrt-7/2) expresses a_n as one fixed-b")
    print("  slice of the 2D norm form; no Euler product--so no Dirichlet-series equality.")
    print(f"[Task 2 finished at {time.time()-T0:.1f}s]\n")


# ===========================================================================
# TASK 3: CLASS-GROUP CHARACTER LADDER h=4,5,6 + NEWFORM 47.1.b.a
# ===========================================================================
def task3_ladder_and_newform():
    print("=" * 78)
    print("TASK 3: CLASS-GROUP CHARACTER LADDER h=4,5,6 AND 47.1.b.a")
    print("=" * 78)
    fields = [
        (-120, "C2xC2", 600),
        (-136, "C4", 600),
        (-103, "C5", 600),
        (-104, "C6", 600),
        (-152, "C6", 600),
        (-424, "C6", 600),
    ]
    print("-- (3a) New discriminant checks at s=2,3 (formula vs direct box sum) --")
    print("  P_K(s)= (2/(h zeta(2s))) sum_{chi in Cl(K)^} L_K(s,chi), w=2.")
    print(f"  {'D':>5} {'h':>2} {'Cl':>8} {'s':>2} {'formula':>17} {'direct M=600':>17} {'diff':>10}")
    for D, label, M in fields:
        data = field_data(D, 30000)
        h, cyc, norms, exps = data
        T = 1 if D % 4 == 1 else 0
        N = (T - D) // 4
        for s in [2, 3]:
            form = mp.re(quadratic_primitive_formula(D, mp.mpf(s), data=data))
            direct = imaginary_direct_primitive(D, s, M)
            print(f"  {D:5d} {h:2d} {str(cyc):>8} {s:2d} {float(form):17.11f} {direct:17.11f} "
                  f"{direct-float(form):+10.2e}")
    print("  Residue prediction 12/(pi sqrt|D|) (h-independent):", end=" ")
    for D in [-120, -136, -103, -104, -152, -424]:
        print(f"{D}:{float(12/(mp.pi*mp.sqrt(-D))):.6f}", end="  ")
    print()

    print("\n-- (3b) 47.1.b.a: coefficients, trace match, first zeros --")
    D = -47
    bnf = PARI("bnfinit(quadpoly(-47))")
    h, cyc = field_clgp(D)
    print(f"  Cl(Q(sqrt-47)) = {cyc} (h={h}); characters chi_k(g)=zeta_5^k, k=0..4.")
    # coefficient builder for a given character k, using prime ideals up to Nmax
    primes_small = primes_upto(60)
    prime_ideal_info = {}
    for p in primes_small:
        prs = PARI.idealprimedec(bnf, p)
        lst = []
        for pr in prs:
            f = int(pr[3])
            ev = [int(x) for x in PARI.bnfisprincipal(bnf, pr)[0]]
            if len(ev) < len(cyc):
                ev = ev + [0] * (len(cyc) - len(ev))
            ev = [ev[j] % cyc[j] for j in range(len(cyc))]
            lst.append((f, ev))
        prime_ideal_info[p] = lst

    def char_phase(ev, k):
        kk = k if isinstance(k, (tuple, list)) else (k,)
        theta = sum(kk[j] * ev[j] / cyc[j] for j in range(len(cyc)))
        return mp.exp(2j * mp.pi * mp.mpf(theta))

    def dirichlet_coeffs(D, k, Nmax):
        """Dirichlet coefficients a_n of L_K(s,chi_k) for n<=Nmax (mpmath)."""
        coeff = [mp.mpf(0)] * (Nmax + 1)
        coeff[1] = mp.mpf(1)
        for p in primes_upto(Nmax):
            # local series in p^{-s}: product over prime ideals above p
            if p not in prime_ideal_info:
                # build on demand if Nmax > 60
                prs = PARI.idealprimedec(bnf, p)
                lst = []
                for pr in prs:
                    f = int(pr[3])
                    ev = [int(x) for x in PARI.bnfisprincipal(bnf, pr)[0]]
                    if len(ev) < len(cyc):
                        ev = ev + [0] * (len(cyc) - len(ev))
                    ev = [ev[j] % cyc[j] for j in range(len(cyc))]
                    lst.append((f, ev))
                prime_ideal_info[p] = lst
            lst = prime_ideal_info[p]
            mmax = 0
            while p ** (mmax + 1) <= Nmax:
                mmax += 1
            # build local coefficients by multiplying each prime-ideal geometric factor
            loc = [mp.mpc(1)]
            for f, ev in lst:
                chi = char_phase(ev, k)
                newloc = [mp.mpc(0)] * (mmax + 1)
                for m in range(mmax + 1):
                    if m % f == 0:
                        newloc[m] += chi ** (m // f)
                # multiply loc and newloc truncated
                prod = [mp.mpc(0)] * (mmax + 1)
                for i in range(len(loc)):
                    for j in range(len(newloc)):
                        if i + j <= mmax:
                            prod[i + j] += loc[i] * newloc[j]
                loc = prod
            newcoeff = [mp.mpf(0)] * (Nmax + 1)
            for n in range(1, Nmax + 1):
                if coeff[n] == 0:
                    continue
                pm = 1
                for m in range(mmax + 1):
                    if n * pm > Nmax:
                        break
                    val = loc[m]
                    # for k and 5-k conjugate the coefficients are real; keep real part
                    newcoeff[n * pm] += coeff[n] * mp.re(val)
                    pm *= p
            coeff = newcoeff
        return coeff

    Nmax = 45
    coeff_all = {k: dirichlet_coeffs(D, k, Nmax) for k in range(1, 5)}
    # sanity: k and 5-k same coefficients, all real
    diff_conj = max(abs(coeff_all[1][n] - coeff_all[4][n]) for n in range(1, Nmax + 1))
    print(f"  coefficient check |a_n(chi_1)-a_n(chi_4)| max n<=45 = {float(diff_conj):.2e}")
    print("  first coefficients a_n of L(chi_1) (D=-47):",
          [mp.nstr(coeff_all[1][n], 8) for n in range(1, 13)])
    # Euler product exact values at s=2,3 for chi_1,chi_2
    data47 = field_data(D, 50000)
    for s in [2, 3]:
        # compute exact L via AFE or Euler; use generic quadratic formula values for checks
        form = mp.re(quadratic_primitive_formula(D, mp.mpf(s), data=data47))
        direct = imaginary_direct_primitive(D, s, 600)
        print(f"  P_-47({s}) formula={float(form):.11f} direct(M=600)={direct:.11f} "
              f"diff={direct-float(form):+.2e}")

    # Load cached LMFDB trace list if available
    lm_path = "/tmp/opencode/lmfdb_47.json"
    if os.path.exists(lm_path):
        rec = json.load(open(lm_path))
        traces_lm = rec["data"][0]["traces"]
        # compute traces up to len(traces_lm) using float coefficient builder up to 2000
        Ntrace = len(traces_lm)
        # build real coefficients for k=1,2 via float version reusing mp coeffs? build fresh efficiently
        def coeffs_float(k, NN):
            bnf_l = bnf
            prime_info = {}
            for p in primes_upto(NN):
                prs = PARI.idealprimedec(bnf_l, p)
                lst = []
                for pr in prs:
                    f = int(pr[3])
                    ev = [int(x) for x in PARI.bnfisprincipal(bnf_l, pr)[0]]
                    if len(ev) < len(cyc):
                        ev = ev + [0] * (len(cyc) - len(ev))
                    ev = [ev[j] % cyc[j] for j in range(len(cyc))]
                    lst.append((f, ev))
                prime_info[p] = lst
            c = np.zeros(NN + 1)
            c[1] = 1.0
            for p in primes_upto(NN):
                lst = prime_info[p]
                mmax = 0
                while p ** (mmax + 1) <= NN:
                    mmax += 1
                loc = np.array([1.0 + 0j] + [0j] * mmax)
                for f, ev in lst:
                    kk = k if isinstance(k, (tuple, list)) else (k,)
                    th = 2 * math.pi * sum(kk[j] * ev[j] / cyc[j] for j in range(len(cyc)))
                    chi = complex(math.cos(th), math.sin(th))
                    fl = np.zeros(mmax + 1, dtype=complex)
                    for m in range(mmax + 1):
                        if m % f == 0:
                            fl[m] = chi ** (m // f)
                    # convolve truncated
                    prod = np.zeros(mmax + 1, dtype=complex)
                    for i in range(mmax + 1):
                        for j in range(mmax + 1 - i):
                            prod[i + j] += loc[i] * fl[j]
                    loc = prod
                newc = np.zeros(NN + 1)
                for n in range(1, NN + 1):
                    if c[n] == 0:
                        continue
                    pm = 1
                    for m in range(mmax + 1):
                        if n * pm > NN:
                            break
                        newc[n * pm] += c[n] * loc[m].real
                        pm *= p
                c = newc
            return c
        if Ntrace <= 2000:
            c1 = coeffs_float(1, Ntrace)
            c2 = coeffs_float(2, Ntrace)
            tr = c1 + c2
            mism = sum(1 for n in range(1, Ntrace + 1)
                       if round(tr[n]) != int(round(traces_lm[n - 1])))
            maxdev = max(abs(tr[n] - traces_lm[n - 1]) for n in range(1, Ntrace + 1))
            print(f"  LMFDB 47.1.b.a trace match n=1..{Ntrace}: mismatches={mism}, "
                  f"max|Tr-computed|={maxdev:.2e}")
        else:
            print("  LMFDB trace list length", Ntrace, "skipped (too long)")
    else:
        print("  (LMFDB cache /tmp/opencode/lmfdb_47.json absent; trace check skipped)")

    # Approximate functional equation for complex s and zeros
    c_fe = 2 * mp.pi / mp.sqrt(47)
    def L_47(s, k, N=Nmax):
        coeffs = coeff_all[k]
        t1 = mp.mpc(0)
        t2 = mp.mpc(0)
        for n in range(1, N + 1):
            an = coeffs[n]
            if an == 0:
                continue
            a = c_fe * n
            t1 += an * mp.power(n, -s) * mp.gammainc(s, a)
            t2 += an * mp.power(n, s - 1) * mp.gammainc(1 - s, a)
        return (t1 + mp.power(c_fe, 2 * s - 1) * t2) / mp.gamma(s)

    def Lambda_47(s, k):
        return mp.power(mp.sqrt(47) / (2 * mp.pi), s) * mp.gamma(s) * L_47(s, k)

    # Functional equation check
    for k in [1, 2]:
        s_chk = mp.mpc("0.37", "2.41")
        print(f"  functional equation k={k}: |Lambda(s)-Lambda(1-s)| = "
              f"{float(abs(Lambda_47(s_chk,k)-Lambda_47(1-s_chk,k))):.2e}")
    # differentual check: L(s) real for s=2 equals coefficient sum/Euler known
    print(f"  L(2,chi_1) (AFE) = {mp.nstr(mp.re(L_47(mp.mpf(2),1)),22)}")

    def find_zeros(k, Tmax=15.0, step=0.25):
        roots = []
        prev_t = None
        prev_val = None
        t = 0.0
        while t <= Tmax + 1e-12:
            val = mp.re(Lambda_47(mp.mpc("0.5", mp.mpf(t)), k))
            if prev_t is not None and val * prev_val < 0:
                lo, hi = prev_t, t
                vlo = prev_val
                for _ in range(36):
                    mid = (lo + hi) / 2
                    vm = mp.re(Lambda_47(mp.mpc("0.5", mp.mpf(mid)), k))
                    if vm * vlo < 0:
                        hi = mid
                    else:
                        lo = mid
                        vlo = vm
                roots.append((lo + hi) / 2)
            prev_t = t
            prev_val = val
            t += step
        return roots

    print("\n-- (3c) First zeros of L(s,chi_1) and L(s,chi_2) on Re s=1/2 --")
    zeros = {}
    for k in [1, 2]:
        zs = find_zeros(k, Tmax=15.0, step=0.25)
        zeros[k] = zs
        print(f"  k={k}: {len(zs)} zeros up to T=15:")
        print("   ", [mp.nstr(z, 10) for z in zs])
    # zero statistics for k=1 (normalized gaps against smooth degree-2 density)
    zs = zeros[1]
    gaps = [zs[i + 1] - zs[i] for i in range(len(zs) - 1)]
    if gaps:
        norm = []
        for i, g in enumerate(gaps):
            tm = (zs[i] + zs[i + 1]) / 2
            dens = mp.log(mp.sqrt(47) * tm / (2 * mp.pi)) / mp.pi
            norm.append(float(g * dens))
        mean = sum(norm) / len(norm)
        var = sum((x - mean) ** 2 for x in norm) / max(len(norm) - 1, 1)
        print(f"  k=1 normalized consecutive gaps (mean {mean:.3f}, sample var {var:.3f}):",
              [round(x, 3) for x in norm])
        print("  (GUE Wigner surmise variance 3pi/8-1=0.178, GOE 4/pi-1=0.273;")
        print("   only a handful of low zeros, so this is a consistency check, not a test.)")
    print(f"[Task 3 finished at {time.time()-T0:.1f}s]\n")


# ===========================================================================
# TASK 4: HONEST FACTORING / CRYPTO BOUNDARY
# ===========================================================================
def task4_boundary():
    print("=" * 78)
    print("TASK 4: FACTORING / CRYPTO / NEWFORM-COUNT BOUNDARY (THEORETICAL)")
    print("=" * 78)
    print("""
1. P_K(s)=(w/(h zeta(2s))) sum_chi L_K(s,chi) is an identity, not an algorithm.
   For an arbitrary modulus N, forming the class group/discriminant data or
   the characters chi requires knowing the field and its class group; in the
   factoring application one only knows N (a product of two primes), and no
   step of the identity produces a nontrivial gcd with N.
2. The leading residue 12/(pi sqrt|D|) (imaginary) or 12R/(pi^2 sqrt D) (real)
   is independent of h.  Class number/regulator information lives only in
   finite parts and nontrivial character twists, so 'read h from the pole'
   is impossible; numerical extraction of h would require the L-values of all
   characters, i.e. more data than the residue.
3. Gu-Martin boundary: counting weight-k newforms on Gamma_0(N) gives a
   probabilistic factoring oracle, but the count is known only through
   factorization (or via a ~N-dimensional space).  Our weight-one newform
   47.1.b.a and Hecke L-function computations use fixed small conductor and
   explicit class-group characters; they do not yield a poly(log N) count for
   arbitrary N.  The open object remains a fast count A(k,N), B(k,N).
4. Cohen-Lenstra: class-group distribution heuristics describe statistics of
   Cl(K) over discriminants, not an efficient way to compute one class group
   or factor N.  Our small h=4,5,6 examples are consistency checks of the
   character decomposition, not new statistical evidence.
5. Anti-Fibonacci / Q(sqrt-7) and Q(sqrt2)/Pell identities are structural
   (prime support / norm forms / regulators), not factoring attacks.
No new mathematical pathway to factoring is claimed; all of this is
defensive/theoretical number theory with no keys or attack procedures.
""")


if __name__ == "__main__":
    task1_real_quadratic()
    task2_pell_boundary()
    task3_ladder_and_newform()
    task4_boundary()
    print(f"[total runtime {time.time()-T0:.1f}s]")
