#!/usr/bin/env python3
"""
Round 24 audit of round24/paper-submitted.tex.
Numerical verification of exact identities, scaling errors, table rows,
pole at Riemann zeros, log-derivative identity, and the spectral detector.
Output is also written to experiments/output_round24_audit.txt by the caller.
"""
import math, sys
import mpmath as mp
import numpy as np

mp.mp.dps = 35
CHI4 = [0, 1, 0, -1]

def L4(s):
    return mp.dirichlet(s, CHI4)

def Z_Zi_exact(s):
    return 4 * mp.zeta(s/2) * L4(s/2)

def Z_Zi_paper(s):
    return 4 * mp.zeta(s) * L4(s)

def Z_prim_exact(s):
    return 4 * mp.zeta(s/2) * L4(s/2) / mp.zeta(s)

def Z_T_exact(s):
    return mp.mpf('0.5') * (mp.zeta(s/2) * L4(s/2) / ((1 + mp.power(2, -s/2)) * mp.zeta(s)) - 1)

def T_unscaled_exact(u):
    return mp.mpf('0.5') * (mp.zeta(u) * L4(u) / ((1 + mp.power(2, -u)) * mp.zeta(2*u)) - 1)

def Q_quad_exact(s):
    return mp.zeta(s) * Z_T_exact(s)

def T_all_exact(s):
    return mp.zeta(s/2) * Z_T_exact(s)

def seeds(maxc):
    out = []
    mmax = int(math.isqrt(maxc)) + 2
    for m in range(2, mmax):
        for n in range(1, m):
            c = m*m + n*n
            if c > maxc:
                break
            if ((m - n) & 1) and math.gcd(m, n) == 1:
                out.append((m, n, c))
    return out

def direct_T_unscaled(s, maxc):
    return mp.fsum(mp.mpf(c)**(-s) for (_, _, c) in seeds(maxc))

def direct_Z_T(s, maxc):
    return mp.fsum(mp.mpf(c)**(-s/2) for (_, _, c) in seeds(maxc))

def direct_D_lattice(s, M):
    tot = mp.mpf(0)
    for m in range(-M, M+1):
        for n in range(-M, M+1):
            if m == 0 and n == 0:
                continue
            q = m*m + n*n
            if q <= M*M:
                tot += mp.power(q, -s/2)
    return tot

def direct_P_lattice(s, M):
    tot = mp.mpf(0)
    for m in range(-M, M+1):
        for n in range(-M, M+1):
            if m == 0 and n == 0:
                continue
            if math.gcd(abs(m), abs(n)) != 1:
                continue
            q = m*m + n*n
            if q <= M*M:
                tot += mp.power(q, -s/2)
    return tot

print("="*78)
print("ROUND 24 AUDIT OF paper-submitted.tex -- exact numerical checks")
print("="*78)

print("\n[A] Gaussian lattice zeta: Eq (4) scaling, s vs s/2")
for sval in [4, 5]:
    s = mp.mpf(sval)
    d = direct_D_lattice(s, 45)
    exact = Z_Zi_exact(s)
    paper = Z_Zi_paper(s)
    print(f"  s={sval}: direct(box 45)={mp.nstr(d,12)}")
    print(f"         correct 4 zeta(s/2)L(s/2,chi)={mp.nstr(exact,12)}  diff={mp.nstr(d-exact,4)}")
    print(f"         paper   4 zeta(s)L(s,chi)    ={mp.nstr(paper,12)}  ratio exact/paper={mp.nstr(exact/paper,8)}")

print("\n[B] Primitive Gaussian lattice: Eq (8) and Möbius factor")
for sval in [4, 5]:
    s = mp.mpf(sval)
    d = direct_P_lattice(s, 35)
    exact = Z_prim_exact(s)
    paper = 4 * L4(s)
    print(f"  s={sval}: direct(box 35)={mp.nstr(d,12)}")
    print(f"         correct 4 zeta(s/2)L(s/2)/zeta(s)={mp.nstr(exact,12)} diff={mp.nstr(d-exact,4)}")
    print(f"         paper   4 L(s,chi)              ={mp.nstr(paper,12)} ratio exact/paper={mp.nstr(exact/paper,8)}")

print("\n[C] Primitive tree series: Eq (9), unscaled and sqrt-height")
maxc = 150000
print("  unscaled T(s)=sum c^-s:")
for sval in [2, 3]:
    u = mp.mpf(sval)
    d = direct_T_unscaled(u, maxc)
    corr = T_unscaled_exact(u)
    row139 = 2/(1+mp.power(2,-u)) * L4(2*u)/mp.zeta(2*u)
    print(f"    s={sval}: direct={mp.nstr(d,10)} correct={mp.nstr(corr,10)} diff={mp.nstr(d-corr,4)}")
    print(f"           table row139 formula={mp.nstr(row139,10)} (wrong by factor {mp.nstr(row139/corr,6)})")
print("  rescaled Z_T(s)=sum c^(-s/2):")
for sval in [3, 4]:
    s = mp.mpf(sval)
    d = direct_Z_T(s, maxc)
    corr = Z_T_exact(s)
    row140 = 2/(1+mp.power(2,-s/2)) * L4(s)
    print(f"    s={sval}: direct={mp.nstr(d,10)} correct={mp.nstr(corr,10)} diff={mp.nstr(d-corr,4)}")
    print(f"           table row140 formula={mp.nstr(row140,10)} (wrong by factor {mp.nstr(row140/corr,6)})")

print("\n[D] T_all (ordinary k* triple) and quadratic k^2 series")
for sval in [3, 4]:
    s = mp.mpf(sval)
    zt = Z_T_exact(s)
    tall = T_all_exact(s)
    quad = Q_quad_exact(s)
    row141 = 2/(1+mp.power(2,-s/2)) * mp.zeta(s) * L4(s)
    print(f"  s={sval}: Z_T={mp.nstr(zt,10)}")
    print(f"         T_all=zeta(s/2)Z_T={mp.nstr(tall,10)};  T_all/Z_T={mp.nstr(tall/zt,10)} vs zeta(s/2)={mp.nstr(mp.zeta(s/2),10)}")
    print(f"         Q=zeta(s)Z_T    ={mp.nstr(quad,10)};  Q/Z_T    ={mp.nstr(quad/zt,10)} vs zeta(s)={mp.nstr(mp.zeta(s),10)}")
    print(f"         table row141 (2/(1+2^-s/2))zeta(s)L(s)={mp.nstr(row141,10)} ratio row/Q={mp.nstr(row141/quad,6)}")
    # direct sum over T_all (ordinary multiples) and k^2 series for s=3 only
    if sval == 3:
        d1 = mp.fsum(mp.mpf(c*k)**(-s/2) for (_,_,c) in seeds(maxc) for k in range(1,6))
        d2 = mp.fsum(mp.mpf(c*k*k)**(-s/2) for (_,_,c) in seeds(maxc) for k in range(1,6))
        print(f"         [partial k<=5 check s=3: ordinary={mp.nstr(d1,10)}, k^2={mp.nstr(d2,10)}; truncated]")

print("\n[E] True sqrt-height pole at first Riemann zero")
rho1 = mp.mpf('0.5') + 1j*mp.im(mp.zetazero(1))
res_exact = mp.zeta(rho1/2)*L4(rho1/2)/(2*(1+mp.power(2,-rho1/2))*mp.diff(mp.zeta, rho1))
print(f"  rho1 = {mp.nstr(rho1,12)}")
print(f"  predicted residue of Z_T at rho1 = {mp.nstr(res_exact,10)}")
for eps in ['1e-3', '1e-4']:
    e = mp.mpf(eps)
    num = (e * Z_T_exact(rho1 + e))
    print(f"  (s-rho1)Z_T(s) at s=rho1+{eps}: {mp.nstr(num,10)}")
print(f"  Q(rho1) = zeta(rho1)Z_T(rho1) = {mp.nstr(Q_quad_exact(rho1),10)} (not zero)")
print(f"  table claimed row141 expression at rho1 (has factor zeta(rho1)) = 0 identically")

print("\n[F] Logarithmic derivatives: Eq (11) and corrected isolation identity")
s = mp.mpf('3')
ZZ = Z_Zi_exact(s)
lhs = -mp.diff(lambda z: mp.log(Z_Zi_exact(z)), s)
std_s = -mp.diff(lambda z: mp.log(mp.zeta(z)), s) - mp.diff(lambda z: mp.log(L4(z)), s)
corr_rhs = -mp.mpf('0.5')*(mp.diff(lambda z: mp.log(mp.zeta(z)), s/2)
                          + mp.diff(lambda z: mp.log(L4(z)), s/2))
print(f"  -Z_Zi'/Z_Zi at s=3 = {mp.nstr(lhs,12)}")
print(f"  correct -(1/2)(zeta'/zeta+L'/L)(s/2) = {mp.nstr(corr_rhs,12)}")
print(f"  paper Eq(11) RHS -zeta'/zeta-L'/L at s=3 = {mp.nstr(std_s,12)}")
# corrected isolation identity
x = mp.power(2, -s/2)
lhs_zeta = -mp.diff(mp.zeta, s)/mp.zeta(s)
rhs_id = (-mp.diff(lambda z: mp.log(Z_Zi_exact(z)), s)
          - (mp.log(2)/2)*x/(1+x)
          + mp.diff(lambda z: mp.log(4+8*Z_T_exact(z)), s))
paper_line123_actual = (-mp.diff(lambda z: mp.log(Z_Zi_exact(z)), s)
                 + mp.diff(lambda z: mp.log(Z_T_exact(z)), s)
                 - mp.power(2,-s/2)*mp.log(2)/(2*(1+mp.power(2,-s/2))))
print(f"  -zeta'/zeta at s=3 = {mp.nstr(lhs_zeta,12)}")
print(f"  corrected identity RHS = {mp.nstr(rhs_id,12)} diff={mp.nstr(rhs_id-lhs_zeta,4)}")
print(f"  paper line 123 with actual defined functions = {mp.nstr(paper_line123_actual,12)}")
print("  (paper line 123 equals -zeta'/zeta only if the false Eq(4)/Eq(9) are used)")

print("\n[G] Spectral detector S(t;X) numerical test")
# primitive triples c <= X^2, and k with k*sqrt(c) <= X
def detector_terms(X):
    ns = []; ws = []
    for (_,_,c) in seeds(int(X*X)+2):
        sqc = math.sqrt(c)
        kmax = int(X/sqc)
        for k in range(1, kmax+1):
            n = k*sqc
            ns.append(n); ws.append(1.0/math.sqrt(n))
    return np.array(ns), np.array(ws)

gammas = [float(mp.im(mp.zetazero(j))) for j in range(1,8)]
print("  gamma_1..7:", [round(g,4) for g in gammas])
for X in [60.0, 120.0]:
    ns, ws = detector_terms(X)
    logs = np.log(ns)
    tgrid = np.arange(0.0, 38.0001, 0.02)
    vals = np.empty_like(tgrid)
    chunk = 80
    for i in range(0, len(tgrid), chunk):
        tt = tgrid[i:i+chunk]
        vals[i:i+chunk] = (np.cos(np.outer(tt, logs)) @ ws)
    # local maxima in t>=2
    mask = tgrid >= 2.0
    idx = np.where(mask)[0]
    lm = [j for j in range(idx[0]+1, len(tgrid)-1)
          if vals[j] > vals[j-1] and vals[j] >= vals[j+1]]
    lm_sorted = sorted(lm, key=lambda j: vals[j], reverse=True)
    print(f"\n  X={X}: #terms={len(ns)}, S(0)={vals[0]:.4g}, max|S| t>=2 ~ {vals[max(lm)]:.4g}")
    print("  top local maxima (t>=2):")
    for j in lm_sorted[:8]:
        nearest = min(gammas, key=lambda g: abs(g-tgrid[j]))
        print(f"    t={tgrid[j]:8.3f}  S={vals[j]:10.4g}  nearest gamma={nearest:.4f} dist={abs(nearest-tgrid[j]):.3f}")
    print("  values at zeta ordinates and local comparison:")
    for g in gammas[:5]:
        j = int(round(g/0.02))
        loc = vals[max(0,j-5):j+6]
        is_lm = vals[j] == loc.max()
        rank_frac = (vals[mask] <= vals[j]).mean()
        print(f"    gamma={g:8.4f}: S={vals[j]:10.4g}, local_max={is_lm}, percentile_t>=2={rank_frac:.3f}, local_max_val={loc.max():10.4g}")
    # growth in X at t=gamma1 for nested X
    print("  growth of S(t;X) at t=gamma_1 and t=0:")
    for XX in [20.0, 40.0, 80.0, 160.0]:
        n2, w2 = detector_terms(XX)
        t = gammas[0]
        sval = float(np.cos(t*np.log(n2)) @ w2)
        print(f"    X={XX:6.1f}: S(gamma1;X)={sval:12.4g}  S(0;X)={w2.sum():12.4g}  ratio={sval/w2.sum():.4g}")
print("\nDone.")
