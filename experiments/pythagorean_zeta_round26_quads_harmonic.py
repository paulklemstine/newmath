#!/usr/bin/env python3
"""
Round 26 Frontier 2: harmonic-weighted 3D Pythagorean quadruples
a^2 + b^2 + c^2 = d^2, harmonic theta series on Z^3, modular-form dimensions,
Shimura/Waldspurger/BSD audit.

Everything is written under ~/newmath.  ~/lean is never touched.

Sections:
  1. Spherical harmonics P2, P3, H4 and the octahedral shell-sum theorem.
  2. Modular dimensions (PARI) for weights k+3/2 on Gamma_0(4).
  3. Direct lattice quadruple enumeration (d <= 120) and theta coefficients
     (n <= 400), including primitive shells.
  4. Exact coefficients c_H4(d) for d <= 10000 via the Shimura convolution,
     primitive sieve, local Euler factors, and the exact Dirichlet identity.
  5. Shimura lifts, Waldspurger scope, weight-2 newform tests, central values.
"""

import math
from math import gcd, isqrt

import mpmath as mp
import sympy as sp

try:
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(256 * 1024 * 1024)
    HAVE_PARI = True
except Exception:
    pari = None
    HAVE_PARI = False

mp.mp.dps = 35

DMAX = 10000       # exact coefficient / sieve horizon in height d
DDIRECT = 120      # direct ordered-signed quadruple enumeration horizon
NTHETA = 400       # direct lattice theta horizon in norm n


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# elementary arithmetic
# ---------------------------------------------------------------------------

def mobius_sieve(N):
    mu = [0] * (N + 1)
    mu[1] = 1
    primes = []
    comp = [False] * (N + 1)
    for i in range(2, N + 1):
        if not comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            v = i * p
            if v > N:
                break
            comp[v] = True
            if i % p == 0:
                mu[v] = 0
                break
            mu[v] = -mu[i]
    return mu, primes


def chi4(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1


def gfun(n):
    """Round-24 primitive count multiplier: P_prim(n)=6*g(n)."""
    x = n
    res = 1
    p = 2
    while p * p <= x:
        if x % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            if p == 2:
                return 0
            if p % 4 == 1:
                res *= (p - 1) * p ** (e - 1)
            else:
                res *= (p + 1) * p ** (e - 1)
        p += 1
    if x > 1:
        p = x
        if p == 2:
            return 0
        if p % 4 == 1:
            res *= (p - 1)
        else:
            res *= (p + 1)
    return res


# ---------------------------------------------------------------------------
# 1. Spherical harmonics and octahedral symmetry
# ---------------------------------------------------------------------------

def section1():
    section("1. SPHERICAL HARMONICS ON Z^3 AND OCTAHEDRAL SYMMETRY")
    a, b, c = sp.symbols("a b c")
    P2 = a**2 - b**2
    P3 = a * b * c
    H4 = 5 * (a**4 + b**4 + c**4) - 3 * (a**2 + b**2 + c**2) ** 2

    def lap(f):
        return sp.expand(sp.diff(f, a, 2) + sp.diff(f, b, 2) + sp.diff(f, c, 2))

    print("Harmonic polynomials used:")
    print("  P2(a,b,c) = a^2 - b^2           (degree 2)")
    print("  P3(a,b,c) = a*b*c               (degree 3)")
    print("  H4(a,b,c) = 5(a^4+b^4+c^4) - 3(a^2+b^2+c^2)^2  (degree 4)")
    print("Laplacian checks:", lap(P2), lap(P3), lap(H4))
    assert lap(P2) == 0 and lap(P3) == 0 and lap(H4) == 0

    print("\nOctahedral average argument (signed permutations O_h, |O_h|=48):")
    print("  The shell S_n={v in Z^3 : |v|^2=n} is O_h-invariant, so")
    print("    sum_{v in S_n} P(v) = sum_{v in S_n} avg_{g in O_h} P(gv).")
    print("  An O_h-invariant homogeneous polynomial involves only even powers")
    print("  a^2,b^2,c^2.  Harmonic O_h-invariants exist in degrees:")
    print("    degree 0: 1;  degree 2: none (a^2+b^2+c^2 not harmonic);")
    print("    degree 3: none (all monomials have odd total degree);")
    print("    degree 4: 1-dimensional, spanned by H4.")
    print("  Therefore shell sums vanish identically for every harmonic P of")
    print("  degree 2 or 3, and every degree-4 harmonic gives a scalar multiple")
    print("  of the H4 shell sum.  In particular theta_P2 = theta_P3 = 0 identically.")
    print("  (Also P3 is odd under v -> -v, which alone forces sum=0.)")

    # Diagnostic: restriction to c odd is not O_h invariant and is nonmodular.
    # Accumulate for a few small d inside the main direct enumeration below.
    return P2, P3, H4


# ---------------------------------------------------------------------------
# 2. PARI dimension table and modular-form basis
# ---------------------------------------------------------------------------

def section2():
    section("2. MODULAR-FORM DIMENSIONS FOR HARMONIC THETA SERIES (PARI)")
    print("For P of degree k on Z^3: theta_P(tau)=sum_v P(v) q^{|v|^2} has")
    print("weight k+3/2 on Gamma_0(4) (standard half-integral multiplier;")
    print("trivial nebentypus for the even k realised here).")
    print("\nDimensions of M, S, E for weight k+3/2 on Gamma_0(4):")
    print("  k    weight    dim M   dim S   dim E")
    rows = []
    for k in [0, 1, 2, 3, 4, 5]:
        w = f"{2*k+3}/2"
        if HAVE_PARI:
            M = int(pari(f"mfdim([4,{w},1],4)"))
            S = int(pari(f"mfdim([4,{w},1],1)"))
            E = int(pari(f"mfdim([4,{w},1],3)"))
        else:
            M = S = E = None
        rows.append((k, w, M, S, E))
        print(f"  {k:<4d} {w:<8s} {M:>6} {S:>7} {E:>7}")
    print("\nConsequences for Z^3 harmonic theta series:")
    print("  k=2, weight 7/2: dim S=0; moreover theta_P2=0 by octahedral symmetry.")
    print("  k=3, weight 9/2: dim S=1, but theta_P3=0 on Z^3 (parity/cubic symmetry).")
    print("  k=4, weight 11/2: dim S=1; theta_H4 is a nonzero pure cusp form.")
    print("  k=0, weight 3/2: dim M=1, dim S=0; theta_{Z^3}=theta_3^3 is Eisenstein.")

    if HAVE_PARI:
        print("\nPARI basis forms (nonzero q-coefficients):")
        for w in ["7/2", "9/2", "11/2"]:
            mf_c = pari(f"mfinit([4,{w},1],1)")
            Bc = pari.mfbasis(mf_c)
            print(f"  weight {w}: cusp dim {len(Bc)}")
            if len(Bc) >= 1:
                F = pari(f"mfbasis(mfinit([4,{w},1],1))[1]")
                cs = list(map(int, pari.mfcoefs(F, 16)))
                print(f"    normalized cusp form coeffs q^0..q^16: {cs}")
        # Full M_7/2 Eisenstein basis
        F71 = pari("mfbasis(mfinit([4,7/2,1]))[1]")
        F72 = pari("mfbasis(mfinit([4,7/2,1]))[2]")
        print("  weight 7/2 full-space basis (both Eisenstein):")
        print("   ", list(map(int, pari.mfcoefs(F71, 10))))
        print("   ", list(map(int, pari.mfcoefs(F72, 10))))
    return rows


# ---------------------------------------------------------------------------
# 3 & 4. Exact coefficients from PARI newforms, primitive sieve, direct checks
# ---------------------------------------------------------------------------

def build_coefficients():
    """Return fcoefs, A_g, b, bprim for the main computation."""
    if not HAVE_PARI:
        raise RuntimeError("PARI/cypari2 is required for the exact coefficient computation")

    # Unique normalized cusp form f of weight 11/2 level 4
    fform = pari("mfbasis(mfinit([4,11/2,1],1))[1]")
    fcoefs = list(map(int, pari.mfcoefs(fform, DMAX)))  # q^0..q^DMAX

    # Unique normalized weight-10 level-2 newform g (Shimura lift)
    gform = pari("mfbasis(mfinit([2,10,1],1))[1]")
    A = list(map(int, pari.mfcoefs(gform, DMAX)))       # q^0..q^DMAX
    assert fcoefs[0] == 0 and fcoefs[1] == 1
    assert A[0] == 0 and A[1] == 1 and A[2] == 16

    mu, primes = mobius_sieve(DMAX)

    # b(d) = a_f(d^2) = sum_{e|d, e odd} mu(e) chi_{-4}(e) e^4 A(d/e)
    b = [0] * (DMAX + 1)
    for e in range(1, DMAX + 1, 2):
        if mu[e] == 0:
            continue
        coeff = mu[e] * chi4(e) * e**4
        for k in range(1, DMAX // e + 1):
            if A[k]:
                b[e * k] += coeff * A[k]

    # primitive sieve: b_prim(d)=sum_{k|d} mu(k) k^4 b(d/k)
    bprim = [0] * (DMAX + 1)
    for k in range(1, DMAX + 1):
        if mu[k] == 0:
            continue
        coeff = mu[k] * k**4
        for m in range(1, DMAX // k + 1):
            bprim[k * m] += coeff * b[m]

    return fcoefs, A, b, bprim, mu, primes


def direct_quadruples(H4_expr, DDIRECT):
    """Direct enumeration of ordered signed a^2+b^2+c^2=d^2, d<=DDIRECT."""
    out = {}
    # c_odd diagnostic accumulators for d=3,5,7
    codd_diag = {}
    for d in range(1, DDIRECT + 1):
        d2 = d * d
        d4 = d2 * d2
        sP2 = sP3 = sH4 = 0
        pP2 = pP3 = pH4 = 0
        cnt = pcnt = 0
        codd_P2 = 0
        for a in range(-d, d + 1):
            a2 = a * a
            a4 = a2 * a2
            rem1 = d2 - a2
            if rem1 < 0:
                continue
            for b in range(-d, d + 1):
                b2 = b * b
                rem = rem1 - b2
                if rem < 0:
                    continue
                cc = isqrt(rem)
                if cc * cc != rem:
                    continue
                b4 = b2 * b2
                cs = [0] if cc == 0 else [cc, -cc]
                for c in cs:
                    c2 = c * c
                    c4 = c2 * c2
                    p2 = a2 - b2
                    p3 = a * b * c
                    h4 = 5 * (a4 + b4 + c4) - 3 * d4
                    sP2 += p2
                    sP3 += p3
                    sH4 += h4
                    cnt += 1
                    if c % 2 != 0:
                        codd_P2 += (a2 - c2)
                    if gcd(gcd(abs(a), abs(b)), abs(c)) == 1:
                        pP2 += p2
                        pP3 += p3
                        pH4 += h4
                        pcnt += 1
        out[d] = dict(sP2=sP2, sP3=sP3, sH4=sH4,
                      pP2=pP2, pP3=pP3, pH4=pH4,
                      cnt=cnt, pcnt=pcnt)
        if d in (3, 5, 7):
            codd_diag[d] = codd_P2
    return out, codd_diag


def direct_theta(H4_expr, N):
    """Direct theta coefficients for |v|^2<=N."""
    a, b, c = sp.symbols("a b c")
    P2 = a**2 - b**2
    P3 = a * b * c

    def ev(expr, av, bv, cv):
        return int(expr.subs({a: av, b: bv, c: cv}))

    # Compile evaluators for speed
    fP2 = sp.lambdify((a, b, c), P2, "math")
    fP3 = sp.lambdify((a, b, c), P3, "math")
    fH4 = sp.lambdify((a, b, c), H4_expr, "math")

    tP2 = [0] * (N + 1)
    tP3 = [0] * (N + 1)
    tH4 = [0] * (N + 1)
    B = isqrt(N)
    for av in range(-B, B + 1):
        a2 = av * av
        for bv in range(-B, B + 1):
            ab2 = a2 + bv * bv
            if ab2 > N:
                continue
            for cv in range(-B, B + 1):
                n = ab2 + cv * cv
                if n > N:
                    continue
                tP2[n] += fP2(av, bv, cv)
                tP3[n] += fP3(av, bv, cv)
                tH4[n] += fH4(av, bv, cv)
    return tP2, tP3, tH4


def section3(fcoefs, A, b, bprim, mu, primes):
    section("3. DIRECT QUADRUPLE / LATTICE ENUMERATION AND PRIMITIVE SHELLS")
    a, bvar, c = sp.symbols("a b c")
    H4 = 5 * (a**4 + bvar**4 + c**4) - 3 * (a**2 + bvar**2 + c**2) ** 2

    # Direct theta series to n<=NTHETA
    tP2, tP3, tH4 = direct_theta(H4, NTHETA)
    okP2 = all(x == 0 for x in tP2)
    okP3 = all(x == 0 for x in tP3)
    diffs = [tH4[n] - 12 * fcoefs[n] for n in range(NTHETA + 1)]
    print(f"Direct lattice theta series for |v|^2 <= {NTHETA}:")
    print(f"  theta_P2 identically zero: {okP2}")
    print(f"  theta_P3 identically zero: {okP3}")
    print(f"  max |theta_H4(n) - 12*f_{{11/2}}(n)|: {max(abs(x) for x in diffs)}")
    print("  theta_H4 coefficients q^0..q^12:",
          [tH4[n] for n in range(13)])
    print("  12*f_{11/2} q^0..q^12:          ",
          [12 * fcoefs[n] for n in range(13)])
    assert okP2 and okP3 and all(x == 0 for x in diffs)

    # Direct quadruple shells d<=DDIRECT
    direct, codd_diag = direct_quadruples(H4, DDIRECT)
    allP2zero = all(direct[d]["sP2"] == 0 and direct[d]["pP2"] == 0
                    for d in range(1, DDIRECT + 1))
    allP3zero = all(direct[d]["sP3"] == 0 and direct[d]["pP3"] == 0
                    for d in range(1, DDIRECT + 1))
    maxH4diff = max(abs(direct[d]["sH4"] - 12 * b[d])
                    for d in range(1, DDIRECT + 1))
    maxPrimdiff = max(abs(direct[d]["pH4"] - 12 * bprim[d])
                      for d in range(1, DDIRECT + 1))
    count_ok = True
    for d in range(1, DDIRECT + 1):
        if d % 2 == 1:
            if direct[d]["pcnt"] != 6 * gfun(d):
                count_ok = False
        else:
            if direct[d]["pcnt"] != 0:
                count_ok = False
    print(f"\nDirect ordered-signed enumeration of a^2+b^2+c^2=d^2 for d<={DDIRECT}:")
    print(f"  all-shell and primitive P2 sums zero: {allP2zero}")
    print(f"  all-shell and primitive P3 sums zero: {allP3zero}")
    print(f"  max |c_H4(d) - 12*b(d)| (all shells): {maxH4diff}")
    print(f"  max |c_H4^prim(d) - 12*b_prim(d)|:   {maxPrimdiff}")
    print(f"  primitive count equals 6*g(d) for odd d, 0 for even d: {count_ok}")
    assert allP2zero and allP3zero and maxH4diff == 0 and maxPrimdiff == 0 and count_ok
    print("  sample d, all c_H4(d), primitive c_H4^prim(d), primitive count P(d):")
    for d in [1, 2, 3, 4, 5, 7, 9, 11, 15, 21, 25, 45, 63, 75, 99]:
        if d <= DDIRECT:
            print(f"    d={d:3d}: c_H4={direct[d]['sH4']:>12d}, "
                  f"c_H4^prim={direct[d]['pH4']:>12d}, P(d)={direct[d]['pcnt']:>6d}")

    print("\nDiagnostic: restricting to the c-odd coordinate sector is NOT")
    print("O_h-invariant and breaks the shell cancellation (not a lattice theta):")
    for d in sorted(codd_diag):
        print(f"  d={d}: sum_{'{a,b,c in Z, c odd}'} (a^2-c^2) = {codd_diag[d]}"
              f"  vs full shell sum 0")

    # Verify b(d)=a_f(d^2) against PARI half-integral coefficients for d<=100
    kmax = isqrt(DMAX)
    okb = all(b[d] == fcoefs[d * d] for d in range(1, kmax + 1))
    print(f"\nExact check b(d)=a_f(d^2) for 1<=d<={kmax} (d^2<={DMAX}): {okb}")
    assert okb
    # Verify primitive vanish at even d and odd pattern
    ok_even = all(bprim[d] == 0 for d in range(2, DMAX + 1, 2))
    print(f"Primitive harmonic coefficients vanish at every even d (2..{DMAX}): {ok_even}")
    assert ok_even


# ---------------------------------------------------------------------------
# 4. Shimura lift, exact Dirichlet series and local factors
# ---------------------------------------------------------------------------

def eval_poly_coeffs(A, p, chi, k, emax):
    """Coefficients of [1 - chi*p^4 T]/(1 - A_p T + p^(2k-1-1?) T^2).

    Weight 10: denominator 1 - A_p T + p^9 T^2, numerator 1 - chi*p^4 T.
    """
    # general weight 10 only
    assert k == 10
    d1 = -A[p]
    d2 = p**9
    n1 = -chi * p**4
    e = [0] * (emax + 1)
    e[0] = 1
    if emax >= 1:
        e[1] = n1 - d1 * e[0]
    for j in range(2, emax + 1):
        e[j] = -(d1 * e[j - 1] + d2 * e[j - 2])
    return e


def section4(fcoefs, A, b, bprim, primes):
    section("4. SHIMURA LIFT, EXACT DIRICHLET SERIES, PRIMITIVE LOCAL FACTORS")
    if HAVE_PARI:
        def shimura_lift(weight_str, D=1):
            expr = (f"mftmp=mfinit([4,{weight_str},1],1); "
                    f"Ftmp=mfbasis(mftmp)[1]; "
                    f"mfshimura(mftmp,Ftmp,{D})[2]")
            return pari(expr)

        # Shimura lifts of the unique cusp forms of weights 9/2 and 11/2
        for w, wtlift in [("9/2", 8), ("11/2", 10)]:
            G = shimura_lift(w, 1)
            cs = list(map(int, pari.mfcoefs(G, 12)))
            print(f"lift wt {w} -> weight {wtlift} coeffs {cs}")

        print("Shimura D-scalars for f_{11/2} (lift q^1 vs a_f(D)):")
        for D in [1, 2, 3, 5, 6, 7, 10]:
            G = shimura_lift("11/2", D)
            q1 = list(map(int, pari.mfcoefs(G, 1)))[1]
            print(f"  D={D:2d} lift q^1={q1:5d} a_f(D)={fcoefs[D]:5d}")

        # Verify the D=1 lift equals the weight-10 newform coefficients A
        liftcoefs = list(map(int, pari.mfcoefs(shimura_lift("11/2", 1), 40)))
        okA = all(liftcoefs[n] == A[n] for n in range(1, 41))
        print(f"  D=1 lift equals the weight-10 level-2 newform g to q^40: {okA}")
        assert okA

    print("\nExact Shimura-convolution identity (verified for 1<=d<=100):")
    print("  A_g(n) = sum_{e|n, e odd} chi_{-4}(e) e^4 a_f((n/e)^2)")
    print("  b(d)   = a_f(d^2) = sum_{e|d, e odd} mu(e) chi_{-4}(e) e^4 A_g(d/e)")
    print("  c_H4(d) = 12 b(d)  for all d (theta_H4 = 12 f_{11/2}).")

    print("\nExact Dirichlet series over height d:")
    print("  C_H4(s)     = sum_{d>=1} c_H4(d) d^{-s} = 12 L(g,s) / L(s-4, chi_{-4})")
    print("  C_H4^prim(s)= sum_{d>=1} c_H4^prim(d) d^{-s}"
          " = 12 L(g,s) / [zeta(s-4) L(s-4, chi_{-4})]")
    print("  where g is the unique normalized weight-10 level-2 newform.")
    print("  Primitive sieve: c_H4^prim(d)=sum_{k|d} mu(k) k^4 c_H4(d/k).")

    # Local factor checks
    print("\nLocal Euler factor audit (coefficients of b and b_prim at p^e):")
    ok_all = True
    for p in [2, 3, 5, 7, 11, 13]:
        emax = 0
        while p ** (emax + 1) <= DMAX:
            emax += 1
        if p == 2:
            pred = [16**e for e in range(emax + 1)]
        else:
            pred = eval_poly_coeffs(A, p, chi4(p), 10, emax)
        predprim = [pred[0]] + [pred[e] - p**4 * pred[e - 1] for e in range(1, emax + 1)]
        act = [b[p**e] for e in range(emax + 1)]
        actprim = [bprim[p**e] for e in range(emax + 1)]
        ok = (act == pred and actprim == predprim)
        ok_all = ok_all and ok
        print(f"  p={p:2d}, chi={chi4(p):2d}, A_p={A[p]:>8d}, e=0..{emax}: match={ok}")
        if not ok:
            print("    actual b:", act, "pred:", pred)
            print("    actual bprim:", actprim, "predprim:", predprim)
    assert ok_all
    print("  p=2 nonprimitive: 1/(1-16*2^{-s}) = 1/(1-2^{4-s}); primitive factor 1.")
    print("  p odd nonprimitive: (1-chi(p)p^{4-s})/(1-A_p p^{-s}+p^{9-2s}).")
    print("  p odd primitive:   (1-p^{4-s})(1-chi(p)p^{4-s})/(1-A_p p^{-s}+p^{9-2s}).")

    # Numerical check of the Dirichlet identity at s=9
    s = 9
    Cnum = mp.mpf(0)
    Cprimnum = mp.mpf(0)
    for d in range(1, DMAX + 1):
        if b[d]:
            Cnum += 12 * b[d] * mp.mpf(d) ** (-s)
        if bprim[d]:
            Cprimnum += 12 * bprim[d] * mp.mpf(d) ** (-s)
    Lg9 = mp.mpf(0)
    for n in range(1, DMAX + 1):
        if A[n]:
            Lg9 += A[n] * mp.mpf(n) ** (-s)
    # beta(5)=L(5,chi_{-4}) = 5*pi^5/1536 (classical)
    beta5 = 5 * mp.pi**5 / 1536
    zeta5 = mp.zeta(5)
    target = 12 * Lg9 / beta5
    targetprim = 12 * Lg9 / (zeta5 * beta5)
    print(f"\nNumerical partial-sum check at s={s}, d<={DMAX}:")
    print(f"  partial C_H4(9)      = {mp.nstr(Cnum, 18)}")
    print(f"  12 L(g,9)/beta(5)    = {mp.nstr(target, 18)}")
    print(f"  difference           = {mp.nstr(Cnum - target, 6)} (tail ~ D^{{-3.5}})")
    print(f"  partial C_H4^prim(9) = {mp.nstr(Cprimnum, 18)}")
    print(f"  target / (zeta(5)beta(5)) = {mp.nstr(targetprim, 18)}")
    print(f"  difference           = {mp.nstr(Cprimnum - targetprim, 6)}")

    # central value L(g,5) via PARI
    if HAVE_PARI:
        val = pari("mf=mfinit([2,10,1],1); F=mfbasis(mf)[1]; "
                   "L=lfunmf(mf,F); lfun(L,5)*1.0")
        print(f"\nCentral value of weight-10 newform g (unnormalized center s=5):")
        print(f"  L(g,5) = {val}")
        print("  (PARI lfunmf; no elliptic curve enters.)")


# ---------------------------------------------------------------------------
# 5. Weight-2 newform / BSD audit
# ---------------------------------------------------------------------------

def section5(A, b, primes):
    section("5. WEIGHT-2 NEWFORM / WALSPURGER / BSD AUDIT")
    print("Shimura weight formula: weight k+3/2=(k+1)+1/2 lifts to weight 2(k+1)=2k+2.")
    print("  k=2 -> weight 6 (no cusp from Z^3 since theta_P2=0)")
    print("  k=3 -> weight 8 (theta_P3=0; S_{9/2} cusp abstractly nonzero)")
    print("  k=4 -> weight 10 (theta_H4=12 f_{11/2}, lift g of level 2)")
    print("  k=0 -> weight 2 but theta_3^3 is Eisenstein, lift is weight-2 Eisenstein.")
    print("Therefore k>0 never yields an elliptic-curve (weight 2) L-function.")

    if HAVE_PARI:
        # Weight-2 newforms N=11,14,15,32
        print("\nKnown weight-2 newforms (PARI):")
        for N in [11, 14, 15, 32]:
            F = pari(f"mfbasis(mfinit([{N},2,1],0))[1]")
            cs = list(map(int, pari.mfcoefs(F, 8)))
            Lval = pari(f"mf=mfinit([{N},2,1],0); F=mfbasis(mf)[1]; "
                        f"L=lfunmf(mf,F); lfun(L,1)*1.0")
            print(f"  N={N:2d}: coeffs={cs}, L(1)={Lval}")

    # Show c_H4(p) growth vs weight-2 Deligne bound
    print("\nGrowth comparison c_H4(p) vs weight-2 bound 2 sqrt(p):")
    ps = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 97, 997]
    for p in ps:
        if p <= DMAX:
            cp = 12 * b[p]
            bd = 2 * math.sqrt(p)
            print(f"  p={p:4d}: c_H4(p)={cp:>22d}, 2sqrt(p)={bd:9.4f}, "
                  f"|c|/(2sqrt(p))={abs(cp)/bd:12.3f}")
    print("  Growth is ~p^{9/2} (coefficient of weight-10 L-function),")
    print("  wildly beyond the weight-2 Deligne bound; no scaling can match")
    print("  a weight-2 newform (N=11,14,15,32) coefficientwise.")
    print("  The natural numerator center is Re s=5 (weight 10; normalized u=s-9/2")
    print("  has center 1/2), while L(s-4,chi_{-4}) has center Re s=9/2;")
    print("  the quotient has no single functional-equation center.")
    print("  There is no scaling to an elliptic-curve center or L-function.")
    print("\nWaldspurger: for f_{11/2}, coefficients at fundamental discriminants")
    print("(e.g. a_f(D), with mfshimura(f,D)=a_f(D)*g verified above) relate")
    print("to central values of quadratic twists of the weight-10 form g at")
    print("center s=5 (normalized 1/2).  This is weight-10 Waldspurger, not")
    print("weight-2 BSD.  The quadruple heights d^2 are square (nonfundamental)")
    print("arguments; the square-index series is a Shimura convolution quotient.")
    print("No elliptic curve L-value or BSD rank statement arises.")


def main():
    P2, P3, H4 = section1()
    section2()
    fcoefs, A, b, bprim, mu, primes = build_coefficients()
    section3(fcoefs, A, b, bprim, mu, primes)
    section4(fcoefs, A, b, bprim, primes)
    section5(A, b, primes)
    print("\nDone.  Round 26 Frontier 2; ~/lean untouched.")


if __name__ == "__main__":
    main()
