#!/usr/bin/env python3
"""
Round 11 (2026-12-29): The G2 identity for the Eisensteinian forest,
poles/residues, counting asymptotics, exact rational special values,
and analogous B2-multiple-Witten invariants in the Pythagorean forest.
"""
import math, time, itertools, bisect
import mpmath as mp
import sympy as sp

mp.mp.dps = 60

# ============================================================================
# A. Symbolic verification of the identites and constants
# ============================================================================
def section_A():
    print("=" * 78)
    print("A. Symbolic identities, seed conditions, constants")
    print("=" * 78)
    m, n, d, u, v = sp.symbols('m n d u v')
    A = m**2 + m*n + n**2
    B = m**2 + 2*m*n
    C = n**2 + 2*m*n
    D = m**2 - n**2
    P60 = sp.factor(A + B + C)
    P120 = sp.factor(A + C + D)
    print("A =", sp.expand(A), "; B =", sp.expand(B), "; C =", sp.expand(C), "; D =", sp.factor(D))
    print("B - (C+D) =", sp.simplify(B - (C + D)))
    print("A^2 - (B^2+C^2-B*C) =", sp.simplify(A**2 - (B**2 + C**2 - B*C)))
    print("A^2 - (C^2+D^2+C*D) =", sp.simplify(A**2 - (C**2 + D**2 + C*D)))
    print("P60 = A+B+C =", P60, "; P120 = A+C+D =", P120)
    # area, inradius, circumradius cores
    Delta_div = sp.factor(B*C)
    r_in_core = sp.simplify(2*(B*C)/P60)   # Delta=(sqrt3/4)*B*C, r=2Delta/P60
    print("B*C =", Delta_div, "  => Delta = (sqrt(3)/4)*B*C")
    print("r_in = 2*Delta/P60 = (sqrt(3)/2)*", sp.factor(r_in_core))
    print("R_circ = A/sqrt(3)")
    # substitute d=m-n (m=d+n)
    sub = {m: d + n}
    Bc = sp.factor(B.subs(sub)); Cc = sp.factor(C.subs(sub)); Dc = sp.factor(D.subs(sub))
    R = sp.factor((B*C*D).subs(sub))
    PG2 = u*v*(u+v)*(u+2*v)*(u+3*v)*(2*u+3*v)
    print("In (d,n)=(m-n,n): B =", Bc, ", C =", Cc, ", D =", Dc)
    print("R = B*C*D =", R)
    print("R - P_G2(d,n) =", sp.simplify(R - PG2.subs({u: d, v: n})))
    print("Delta*D = Delta'*B = (sqrt(3)/4)*R  (Delta'=(sqrt(3)/4)*C*D)")
    print("m>n>0, gcd(m,n)=1, m!=n mod 3  <=>  d,n>=1, gcd(d,n)=1, 3 nmid d")
    # 3-divisibility self-similarity
    T = PG2.subs({u: 3*n, v: d})
    print("P_G2(3n,d) / P_G2(d,n) =", sp.simplify(T / PG2.subs({u: d, v: n})))
    # Pythagorean natural B2 forms
    Delta_py = sp.factor(D * (m*n))  # wrong variable? compute directly below
    Delta_py = sp.expand(m*n*(m**2 - n**2))
    B2 = u*v*(u+v)*(u+2*v)
    print("Pythagorean area mn(m^2-n^2) =", sp.factor(Delta_py.subs(sub)),
          " = P_B2(d,n)")
    FL = sp.factor((d*(d+2*n))*(d*n*(d+n)*(d+2*n)))
    FS = sp.factor((d*n*(d+n))*(d*n*(d+n)*(d+2*n)))
    print("New Pythagorean sextics: F_L=(m^2-n^2)*Delta =", FL)
    print("                         F_S=(mn)*Delta      =", FS)
    # even d relations
    print("F_L(2u,n) - 16*F_S(n,u) =", sp.simplify(FL.subs({d:2*u,n:n}) - 16*FS.subs({d:n,n:u})))
    print("F_S(2u,n) - 4*F_L(n,u)  =", sp.simplify(FS.subs({d:2*u,n:n}) - 4*FL.subs({d:n,n:u})))
    print("B2 multiple zeta: Z_L(s)=Z_B2(2s,s,s,2s), Z_S(s)=Z_B2(s,2s,2s,s)")
    print("P_L(s)=[Z_L-16^-s Z_S]/[(1-2^-6s)zeta(6s)]")
    print("P_S(s)=[Z_S-4^-s Z_L]/[(1-2^-6s)zeta(6s)]")
    print()

# ============================================================================
# B. High precision verification, special values, gamma formulas
# ============================================================================
def seeds_es(M):
    for m in range(2, M+1):
        for n in range(1, m):
            if (m-n) % 3 != 0 and math.gcd(m, n) == 1:
                yield m, n

def seeds_py(M):
    for m in range(2, M+1):
        for n in range(1, m):
            if (m+n) % 2 == 1 and math.gcd(m, n) == 1:
                yield m, n

def PG2(d, n):
    return d*n*(d+n)*(d+2*n)*(d+3*n)*(2*d+3*n)

def R_seed(m, n):
    return m*n*(m-n)*(m+n)*(2*m+n)*(m+2*n)

def A_G2(s, M):
    tot = mp.mpf(0)
    for u in range(1, M+1):
        for v in range(1, M+1):
            tot += mp.mpf(PG2(u, v)) ** (-s)
    return tot

def section_B():
    print("=" * 78)
    print("B. Direct verification and special-value consistency")
    print("=" * 78)
    r13 = mp.gamma(mp.mpf(1)/3)**3 / (2**(mp.mpf(8)/3)*3**(mp.mpf(3)/2)*mp.pi)
    r_mat = (2 * (2*mp.pi)**1 * mp.sqrt(1) / (6*12)) * mp.gamma(mp.mpf(2)/3) / mp.gamma(mp.mpf(5)/6)**2
    print("r_{1/3} = Gamma(1/3)^3/(2^(8/3) 3^(3/2) pi) =", mp.nstr(r13, 35))
    print("Matuzas formula (r=2,h=6,|W|=12,detC=1):    ", mp.nstr(r_mat, 35))
    print("relative difference =", mp.nstr((r_mat-r13)/r13, 5))
    # G2 KMT/Witten multiple zeta values A_G2(2k)/pi^(12k)
    a2 = sp.Rational(23, 297904566960)
    a4 = sp.Rational(8165653, 1445838676129559305994400000)
    a6 = sp.Rational(55940539974690617, 131888156302530666544150214880458495963616000000)
    print("Literature (Komori-Matsumoto-Tsumura) A_G2(2k)/pi^(12k):")
    print("  k=1:", a2)
    print("  k=2:", a4)
    print("  k=3:", a6)
    for k, a, M in [(1,a2,180),(2,a4,110),(3,a6,60)]:
        directA = A_G2(2*k, M)
        pred = mp.mpf(sp.N(a, 55)) * mp.pi**(12*k)
        print("  k=%d direct A_G2(M=%d) vs a*pi^(12k): reldiff=%s" %
              (k, M, mp.nstr((directA-pred)/pred, 5)))
    # Direct seed sums vs formula at s=2,3,4
    configs = [(2, 500, 200), (3, 260, 120), (4, 130, 70)]
    for s, MR, MG in configs:
        SR = mp.fsum(mp.mpf(R_seed(m, n))**(-s) for m, n in seeds_es(MR))
        pred = A_G2(s, MG) / ((1 + mp.power(3, -3*s)) * mp.zeta(6*s))
        print("s=%d: direct S_R=%s" % (s, mp.nstr(SR, 30)))
        print("       formula   =%s   diff=%s" % (mp.nstr(pred, 30), mp.nstr(SR-pred, 5)))
        Z = (4/mp.sqrt(3))**s * SR
        Zp = (mp.sqrt(3)/90)**s * (120**s * A_G2(s, MG)) / ((1+mp.power(3,-3*s))*mp.zeta(6*s))
        print("       Z_DeltaD direct=%s formula=%s diff=%s" %
              (mp.nstr(Z, 24), mp.nstr(Zp, 24), mp.nstr(Z-Zp, 5)))
    print()

# ============================================================================
# C. Poles, residues, counting coefficients
# ============================================================================
def constants():
    r13 = mp.gamma(mp.mpf(1)/3)**3 / (2**(mp.mpf(8)/3)*3**(mp.mpf(3)/2)*mp.pi)
    z15 = mp.zeta(mp.mpf(1)/5)
    r15 = (mp.power(2, -mp.mpf(1)/5) + mp.power(18, -mp.mpf(1)/5)) / 5 * z15
    D13 = (1 + mp.power(3, -1)) * mp.zeta(2)
    D15 = (1 + mp.power(3, -mp.mpf(3)/5)) * mp.zeta(mp.mpf(6)/5)
    c = 27 * r13 / (2 * mp.pi**2)
    cp = 5 * r15 / D15
    return dict(r13=r13, r15=r15, D13=D13, D15=D15, c=c, cp=cp)

def section_C():
    print("=" * 78)
    print("C. Poles/residues of xi_G2 and S_R; counting coefficients")
    print("=" * 78)
    C = constants()
    print("xi_G2 poles (Au arXiv:2412.17196, Thm 3.2 & Cor 5.2, Ex 5.5, Conj 5.6):")
    print("  s=1/3 (simple): Res = Gamma(1/3)^3/(2^(8/3)3^(3/2)pi) =", mp.nstr(C['r13'], 30))
    print("  s=1/5 (simple): Res = (2^-1/5+18^-1/5)/5 * zeta(1/5) =", mp.nstr(C['r15'], 30))
    print("  all other poles: s=k/5, k<=1, k in {1,3,7,9} mod 10 (k=1 is 1/5; next k=-1 -> -1/5)")
    print("S_R = xi_G2/[(1+3^(-3s)) zeta(6s)]: poles in Re s>0: 1/3, 1/5 only")
    print("  Res_{1/3} S_R =", mp.nstr(C['r13']/C['D13'], 24), " ; c=3 Res =", mp.nstr(C['c'], 25))
    print("  Res_{1/5} S_R =", mp.nstr(C['r15']/C['D15'], 24), " ; c'=5 Res =", mp.nstr(C['cp'], 25))
    print("  additional poles: zeros of 1+3^(-3s) at s=-i*pi(2m+1)/(3 ln3) (Re=0),")
    print("  and zeros of zeta(6s) at s=rho/6 (Re=1/12 under RH; trivial zeros s=-n/3).")
    print("Under RH+growth/non-cancellation:")
    print("  N(X)=c X^(1/3)+c' X^(1/5)+ sum_rho c_rho X^(rho/6)+O(X^(-1/5))")
    print("  c_rho=xi_G2(rho/6)/[(1+3^(-rho/2)) rho zeta'(rho)]  (nontrivial zeros)")
    print()

# ============================================================================
# D. Counting seeds up to 1e20
# ============================================================================
def count_seeds(Xmax):
    vals = []
    d = 1
    while d*(d+1)*(d+2)*(d+3)*(2*d+3) <= Xmax:
        if d % 3 != 0:
            n = 1
            while True:
                P = PG2(d, n)
                if P > Xmax:
                    break
                if math.gcd(d, n) == 1:
                    vals.append(P)
                n += 1
        d += 1
    vals.sort()
    return vals

def section_D():
    print("=" * 78)
    print("D. Direct counting N(X)=#{seeds: R<=X}, X<=10^20")
    print("=" * 78)
    C = constants()
    c, cp = C['c'], C['cp']
    Xmax = 10**20
    t = time.time()
    vals = count_seeds(Xmax)
    print("enumerated %d seeds with R<=10^20 in %.2f s" % (len(vals), time.time()-t))
    print("   X          N(X)       cX^(1/3)+c'X^(1/5)     residual    X^(1/12)")
    for k in range(6, 21, 2):
        X = 10**k
        N = bisect.bisect_right(vals, X)
        pred = c*mp.mpf(X)**(mp.mpf(1)/3) + cp*mp.mpf(X)**(mp.mpf(1)/5)
        x12 = mp.mpf(X)**(mp.mpf(1)/12)
        print("%10.0e %10d  %20.4f  %10.4f  %10.3f" %
              (X, N, float(pred), float(N-pred), float(x12)))
    # OLS using numpy
    import numpy as np
    Xs = np.logspace(10, 20, 501)
    Ns = np.array([bisect.bisect_right(vals, x) for x in Xs], dtype=float)
    A = np.column_stack([Xs**(1/3), Xs**(1/5)])
    coef, *_ = np.linalg.lstsq(A, Ns, rcond=None)
    cpfix = np.sum(Xs**(1/5) * (Ns - float(c)*Xs**(1/3))) / np.sum(Xs**(2/5))
    print("OLS fit on 501 log-spaced X in [1e10,1e20]:")
    print("  c_fit  = %.10f  (pred %.10f, rel %.2e)" %
          (coef[0], float(c), (coef[0]-float(c))/float(c)))
    print("  c'_fit = %.10f  (pred %.10f, rel %.2e)" %
          (coef[1], float(cp), (coef[1]-float(cp))/float(cp)))
    print("  with c fixed at predicted value: c'_fit = %.10f (rel %.2e)" %
          (cpfix, (cpfix-float(cp))/float(cp)))
    print("Residual RMS in two-decade windows, compared with X^(1/12):")
    pred = float(c)*Xs**(1/3) + float(cp)*Xs**(1/5)
    res = Ns - pred
    for lo in [10, 12, 14, 16, 18]:
        mask = (Xs >= 10**lo) & (Xs < 10**(lo+2))
        rms = float(np.sqrt(np.mean(res[mask]**2)))
        xmid = 10**(lo+1)
        print("  [1e%d,1e%d): RMS=%.3f  RMS/Xmid^(1/12)=%.3f" %
              (lo, lo+2, rms, rms/xmid**(1/12)))
    print()

# ============================================================================
# E. Exact rational values from G2 Witten special values
# ============================================================================
def section_E():
    print("=" * 78)
    print("E. Exact rational values S_R(2k), Z_DeltaD(2k)")
    print("=" * 78)
    a = {1: sp.Rational(23, 297904566960),
         2: sp.Rational(8165653, 1445838676129559305994400000),
         3: sp.Rational(55940539974690617, 131888156302530666544150214880458495963616000000)}
    print("Using Witten rationality zeta_G2(2k) in Q*pi^(12k), A_G2=120^-s zeta_G2,")
    print("zeta(12k)/pi^(12k) in Q and S_R=A_G2/[(1+3^-3s)zeta(6s)]:")
    for k in [1,2,3]:
        N = 6*k
        zeta_over_pi = (sp.Rational(-1,1)**(N+1) * sp.bernoulli(2*N)
                        * sp.Integer(2)**(2*N) / (2*sp.factorial(2*N)))
        SR = a[k] / ((1 + sp.Rational(1,3)**(6*k)) * zeta_over_pi)
        Z = sp.Rational(16,3)**k * SR
        print("s=%d:" % (2*k))
        print("  zeta(12k)/pi^(12k) =", zeta_over_pi)
        print("  S_R(%d)=%s" % (2*k, sp.factor(SR)))
        print("         =", sp.N(SR, 36))
        print("  Z_DeltaD(%d)=%s" % (2*k, sp.factor(Z)))
        print("         =", sp.N(Z, 36))
    print("Check S_R(2)=115/1614176 and Z(2)=115/302658; S_R(4)=155147407/32157134143800832.")
    print()

# ============================================================================
# F. Analogous invariants in Pythagorean forest (B2 multiple Witten zeta)
# ============================================================================
def section_F():
    print("=" * 78)
    print("F. New Pythagorean invariants: B2 multiple Witten zeta specializations")
    print("=" * 78)
    print("Seeds m>n>0, gcd=1, m+n odd; d=m-n odd. Delta=d n(d+n)(d+2n).")
    print("F_L=(m^2-n^2)Delta=d^2 n(d+n)(d+2n)^2 ; F_S=mn Delta=d n^2(d+n)^2(d+2n)")
    print("Exact identities with Z_B2(s1,s2,s3,s4)=sum [u^s1 v^s2(u+v)^s3(u+2v)^s4]^-1:")
    print("  P_L(s)=[Z_B2(2s,s,s,2s)-16^-s Z_B2(s,2s,2s,s)]/[(1-2^-6s)zeta(6s)]")
    print("  P_S(s)=[Z_B2(s,2s,2s,s)-4^-s Z_B2(2s,s,s,2s)]/[(1-2^-6s)zeta(6s)]")
    print("At s=2: P_L(2)=13/4146, P_S(2)=29/4146 (and full sums")
    print("  Z_L(2)=zeta(12)(P_L+P_S/256), Z_S(2)=zeta(12)(P_S+P_L/16)).")
    # direct verification
    for name, fun, exact in [
        ('P_L', lambda d,n: d*d*n*(d+n)*(d+2*n)**2, sp.Rational(13,4146)),
        ('P_S', lambda d,n: d*n*n*(d+n)**2*(d+2*n), sp.Rational(29,4146))]:
        for M in [400, 800]:
            S = mp.fsum(mp.mpf(fun(d, n))**(-2)
                        for d in range(1, M+1, 2) for n in range(1, M+1)
                        if math.gcd(d, n) == 1)
            ex = mp.mpf(sp.N(exact, 55))
            print("  %s direct M=%d: %s  diff to %s = %s" %
                  (name, M, mp.nstr(S, 40), exact, mp.nstr(S-ex, 5)))
    # verify full B2 relations numerically for Z_L, Z_S at s=2
    M = 150
    ZL = mp.fsum(mp.mpf(d*d*n*(d+n)*(d+2*n)**2)**(-2)
                 for d in range(1, M+1) for n in range(1, M+1))
    ZS = mp.fsum(mp.mpf(d*n*n*(d+n)**2*(d+2*n))**(-2)
                 for d in range(1, M+1) for n in range(1, M+1))
    z12 = mp.zeta(12)
    predZL = z12*(mp.mpf(13)/4146 + mp.mpf(29)/4146/256)
    predZS = z12*(mp.mpf(29)/4146 + mp.mpf(13)/4146/16)
    print("  Full B2 sums at s=2 (M=%d): ZL=%s vs pred=%s diff=%s" %
          (M, mp.nstr(ZL, 22), mp.nstr(predZL, 22), mp.nstr(ZL-predZL, 5)))
    print("                              ZS=%s vs pred=%s diff=%s" %
          (mp.nstr(ZS, 22), mp.nstr(predZS, 22), mp.nstr(ZS-predZS, 5)))
    print("  KMT theorem: at even s=2k, exponents (4k,2k,2k,4k)/(2k,4k,4k,2k)")
    print("  are positive even and constant on B2 root lengths => P_L(2k),P_S(2k) in Q.")
    print()
    # F2. Exhaustive degree-6 products of natural quadratic factors at s=2 (high precision)
    print("F2. Rationality scan at s=2 over degree-6 products of 3 natural quadratics:")
    M = 120
    # ES
    names = ['A','B','C','D','P60','P120']
    dvals = []; nvals = []
    for d in range(1, M+1):
        if d % 3: 
            for n in range(1, M+1):
                if math.gcd(d,n)==1: dvals.append(d); nvals.append(n)
    q = {
        'A': lambda d,n: d*d+3*d*n+3*n*n,
        'B': lambda d,n: (d+n)*(d+3*n),
        'C': lambda d,n: n*(2*d+3*n),
        'D': lambda d,n: d*(d+2*n),
        'P60': lambda d,n: (d+2*n)*(d+3*n),
        'P120': lambda d,n: (d+n)*(d+2*n),
    }
    qs = {k: [f(d,n) for d,n in zip(dvals,nvals)] for k,f in q.items()}
    es_hits = []
    for sub in itertools.combinations(names,3):
        F = [qs[sub[0]][i]*qs[sub[1]][i]*qs[sub[2]][i] for i in range(len(dvals))]
        S = mp.fsum(mp.mpf(x)**(-2) for x in F)
        rel = mp.pslq([S, mp.mpf(1)], maxcoeff=10**7, tol=mp.mpf('1e-12'))
        if rel is not None:
            p, qq = rel
            if p != 0:
                es_hits.append((sub, -mp.mpf(qq)/p))
    print("  Eisenstein degree-6 rational hits:", [(s, str(r)) for s,r in es_hits])
    # PY
    names = ['a','b','c','s','r','s_a','s_b']
    dp=[]; np_=[]
    for d in range(1, M+1, 2):
        for n in range(1, M+1):
            if math.gcd(d,n)==1: dp.append(d); np_.append(n)
    q2 = {
        'a': lambda d,n: d*(d+2*n),
        'b': lambda d,n: 2*n*(d+n),
        'c': lambda d,n: d*d+2*d*n+2*n*n,
        's': lambda d,n: (d+n)*(d+2*n),
        'r': lambda d,n: d*n,
        's_a': lambda d,n: n*(d+2*n),
        's_b': lambda d,n: d*(d+n),
    }
    qs2 = {k: [f(d,n) for d,n in zip(dp,np_)] for k,f in q2.items()}
    py_hits = []
    for sub in itertools.combinations(names,3):
        F = [qs2[sub[0]][i]*qs2[sub[1]][i]*qs2[sub[2]][i] for i in range(len(dp))]
        S = mp.fsum(mp.mpf(x)**(-2) for x in F)
        rel = mp.pslq([S, mp.mpf(1)], maxcoeff=10**6, tol=mp.mpf('1e-12'))
        if rel is not None:
            p, qq = rel
            if p != 0:
                py_hits.append((sub, -mp.mpf(qq)/p))
    uniq = {}
    for s, r in py_hits:
        uniq.setdefault(str(r), []).append(s)
    print("  Pythagorean degree-6 rational hits grouped by value:")
    for r, subs in uniq.items():
        print("    ", r, " -> ", subs[:4])
    print("  (Products with c (irreducible d^2+2dn+2n^2) give no rational hit.)")
    # A2 cubic negative
    for s in [2,3]:
        S = mp.fsum(mp.mpf(d*n*(d+n))**(-s)
                    for d in range(1, 501) for n in range(1, 501)
                    if d%3 and math.gcd(d,n)==1)
        AA = mp.fsum(mp.mpf(u*v*(u+v))**(-s)
                     for u in range(1, 180) for v in range(1, 180))
        print("  A2 cubic subset d*n*(d+n), s=%d: S=%s, S/A_A2=%s (not constant)" %
              (s, mp.nstr(S, 14), mp.nstr(S/AA, 10)))
    print()

def main():
    t0 = time.time()
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    section_F()
    print("=" * 78)
    print("DONE in %.2f s" % (time.time()-t0))
    print("=" * 78)

if __name__ == '__main__':
    main()
