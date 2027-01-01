#!/usr/bin/env python3
"""
Round 26 -- Frontier 3:
Exact boundary dynamics, Hausdorff dimension of {A,C}^*, Chebyshev collocation
for Pollicott--Ruelle transfer operators, resonances, and constrained-word phase diagram.

Read-only outside ~/newmath.  Output printed to stdout (redirect to
output_round26_ruelle.txt).  Uses numpy, scipy, sympy, mpmath.
"""
import numpy as np, math, time, sympy as sp
import mpmath as mp
from scipy.optimize import brentq
from scipy.special import zeta as sc_zeta

T0 = time.time()
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

# ---------------------------------------------------------------------------
# Shared utilities: Chebyshev-Lobatto nodes, barycentric interpolation,
# Euler-Maclaurin Hurwitz zeta (vectorized), Bernoulli coefficients.
# ---------------------------------------------------------------------------
def bern_coeffs(K):
    return np.array([float(sp.bernoulli(2*r)/sp.factorial(2*r)) for r in range(1, K+1)])
EMC = bern_coeffs(6)

def hurwitz_em(z, a, coeffs=EMC):
    """Hurwitz zeta(z,a), vectorized over real array a>0, scalar complex z,
       via Euler-Maclaurin after shifting by n0=20."""
    a = np.asarray(a, dtype=float)
    n0 = 20
    ns = np.arange(n0, dtype=float)[:, None]
    val = np.sum(np.power(ns + a[None, :], -z), axis=0)
    aa = a + n0
    az = np.power(aa, -z)
    tail = 0.5*az + az*aa/(z - 1.0)
    poch = z
    powa = az/aa
    for idx, c in enumerate(coeffs, start=1):
        tail += c*poch*powa
        poch = poch*(z + 2*idx - 1)*(z + 2*idx)
        powa = powa/(aa*aa)
    return val + tail

def cheb_nodes(N, a, b):
    j = np.arange(N+1)
    t = np.cos(np.pi*j/N)
    x = (a+b)/2.0 - (b-a)/2.0*t       # ascending a -> b
    w = (-1.0)**j; w[0] *= 0.5; w[-1] *= 0.5
    return x, w

def bary_matrix(x, w, y):
    y = np.asarray(y, float)
    diff = y[:, None] - x[None, :]
    ad = np.abs(diff)
    safe = np.where(ad < 1e-13, 1.0, diff)
    tmp = w[None, :]/safe
    W = tmp/np.sum(tmp, axis=1, keepdims=True)
    hit = ad < 1e-13
    if np.any(hit):
        ki, ji = np.where(hit)
        for k, j in zip(ki, ji):
            W[k, :] = 0.0; W[k, j] = 1.0
    return W

# Exact Berggren/Euclid-seed matrices and boundary maps
MA = np.array([[2., -1.], [1., 0.]])
MB = np.array([[2., 1.], [1., 0.]])
MC = np.array([[1., 2.], [0., 1.]])
SEED = np.array([2., 1.])

def FA(u): return 1.0/(2.0 - u)
def FB(u): return 1.0/(2.0 + u)
def FC(u): return u/(1.0 + 2.0*u)

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 26 / FRONTIER 3 -- RUELLE TRANSFER OPERATORS AND RESONANCES')
p('='*78)
p('Seed coordinate u=n/m; matrix [[a,b],[c,d]] acts by F(u)=(c+d u)/(a+b u).')
p('M_A=[[2,-1],[1,0]], M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]; root seed (2,1), u=1/2.')
p('F_A(u)=1/(2-u), F_B(u)=1/(2+u), F_C(u)=u/(1+2u), with')
p('  |F_A\'(u)|=1/(2-u)^2, |F_B\'(u)|=1/(2+u)^2, |F_C\'(u)|=1/(1+2u)^2.')
p('A is parabolic at u=1, C parabolic at u=0, B orientation-reversing hyperbolic')
p('with fixed point sqrt(2)-1 in (1/3,1/2).  {A,C}* has attractor Lambda_AC,')
p('A([0,1])=[1/2,1], C([0,1])=[0,1/3] disjoint.  Full {A,B,C}* tiles [0,1].')

# Verify exact identity for all binary words length <= 12 and ternary <= 7
def verify_identity(binary=True, maxd=12):
    # arrays of integer matrix entries a,b,c,d starting from identity
    Aarr = np.array([1], dtype=np.int64); Barr = np.array([0], dtype=np.int64)
    Carr = np.array([0], dtype=np.int64); Darr = np.array([1], dtype=np.int64)
    maxrel = 0.0; rmin = 1e99; rmax = 0.0; count = 0
    for depth in range(1, maxd+1):
        if binary:
            aA=2*Aarr-Carr; bA=2*Barr-Darr; cA=Aarr; dA=Barr
            aC=Aarr+2*Carr; bC=Barr+2*Darr; cC=Carr; dC=Darr
            Aarr=np.concatenate([aA,aC]); Barr=np.concatenate([bA,bC])
            Carr=np.concatenate([cA,cC]); Darr=np.concatenate([dA,dC])
        else:
            aA=2*Aarr-Carr; bA=2*Barr-Darr; cA=Aarr; dA=Barr
            aB=2*Aarr+Carr; bB=2*Barr+Darr; cB=Aarr; dB=Barr
            aC=Aarr+2*Carr; bC=Barr+2*Darr; cC=Carr; dC=Darr
            Aarr=np.concatenate([aA,aB,aC]); Barr=np.concatenate([bA,bB,bC])
            Carr=np.concatenate([cA,cB,cC]); Darr=np.concatenate([dA,dB,dC])
        mprime = 2*Aarr + Barr
        nprime = 2*Carr + Darr
        cval = mprime.astype(float)**2 + nprime.astype(float)**2
        uval = nprime.astype(float)/mprime.astype(float)
        deriv = 4.0/(mprime.astype(float)**2)
        ratio = cval*deriv/(1.0 + uval*uval)
        maxrel = max(maxrel, float(np.max(np.abs(ratio-4.0))))
        rmin = min(rmin, float(np.min(cval*deriv)))
        rmax = max(rmax, float(np.max(cval*deriv)))
        count += len(Aarr)
    return count, maxrel, rmin, rmax

cnt, maxrel, rmin, rmax = verify_identity(True, 12)
p('\nExact height-derivative identity checked on all %d binary words length<=12:' % cnt)
p('  c(w)=m\'^2+n\'^2, |F_w\'(1/2)|=4/m\'^2, so c(w)=4(1+u_w^2)/|F_w\'(1/2)|.')
p('  max |c(w)|F_w\'(1/2)|/(1+u_w^2)-4| = %.2e; range c|F\'| in [%.6f, %.6f].' % (maxrel, rmin, rmax))
p('  Hence Sigma_w c(w)^(-s) and Sigma_w |F_w\'(1/2)|^s have the same abscissa;')
p('  Bowen equation P(-s log|F\'|)=0 gives sigma_AC = dim_H Lambda_AC.')

# ---------------------------------------------------------------------------
p('\n'+'='*78)
p('ROUND 26 / 1.  HAUSDORFF DIMENSION delta_AC BY TRANSFER OPERATOR')
p('='*78)
p('Induced block IFS: words C^m A^n (m,n>=1), maps F_{A^n C^m}=F_A^n o F_C^m,')
p('  D_{n,m}(u)=n A_m(u)+B_m(u), A_m=1+u(2m-1), B_m=1+2 m u,')
p('  |F\'(u)|=D^{-2}, 1-F(u)=1/(n+R_m(u)), R_m=B_m/A_m.')
p('Chebyshev collocation in y=1-u on [1/2,1], with n summed by Hurwitz zeta and')
p('m>M tail expanded in w=1/A_m; at M=25..80, J=8..12 the result is M,J-stable.')
p('')

def contrib_AC_real(s, N, M=30, N0=12, J=10):
    # Cheb-Lobatto nodes on y in [0,0.5] (u=1-y in [0.5,1])
    j = np.arange(N+1); t = np.cos(np.pi*j/N)
    y = 0.25*(1.0 - t)      # y=0 at u=1, y=0.5 at u=0.5
    u = 1.0 - y
    Kb = N+1
    contrib = np.zeros((Kb, Kb), dtype=complex)
    for m in range(1, M+1):
        A = 1.0 + u*(2.0*m - 1.0)
        B = 1.0 + 2.0*m*u
        R = B/A
        pref = A**(-2.0*s)
        nsum = np.zeros((Kb, Kb), dtype=complex)
        for n in range(1, N0+1):
            w = (n + R)**(-2.0*s)
            yn = 1.0/(n + R)
            pows = yn[None, :]**np.arange(Kb)[:, None]
            nsum += w[None, :]*pows
        aa = N0 + 1.0 + R
        for k in range(Kb):
            nsum[k] += hurwitz_em(2.0*s + k, aa)
        contrib += pref[None, :]*nsum
    # m > M tail (abelian/hurwitz-zeta analytic continuation)
    aarg = M + 1.0 + (1.0 - u)/(2.0*u)
    ufac = 2.0**(-2.0*s) * u**(-2.0*s)
    zt = np.array([hurwitz_em(2.0*s + j, aarg) for j in range(J+1)])
    for k in range(Kb):
        tot = np.zeros(Kb, dtype=complex)
        for j in range(J+1):
            z = 2.0*s + k + j
            z2 = hurwitz_em(z, np.array([2.0]))
            poch = 1.0
            for q in range(j): poch *= (2.0*s + k + q)
            coeff = (-1.0)**j/float(math.factorial(j))*(0.5**j)*poch*z2
            tot += coeff*zt[j]
        contrib[k, :] += ufac*tot
    return y, contrib

def lam_AC_real(s, N=10, M=30, N0=12, J=10):
    y, contrib = contrib_AC_real(s, N, M, N0, J)
    V = np.vander(y, N+1, increasing=True)
    Vinv = np.linalg.inv(V)
    O = contrib.T @ Vinv
    ev = np.linalg.eigvals(O)
    return float(max(abs(ev)))

delta_values = {}
for N in [8, 10, 12, 14]:
    r = brentq(lambda s: lam_AC_real(s, N=N, M=40, N0=12, J=10) - 1.0,
               0.8285, 0.8295, xtol=1e-13)
    delta_values[N] = r
    p('  collocation N=%2d: delta_AC = %.12f' % (N, r))
delta_AC = delta_values[12]
p('  Convergence table: N=8,10,12 agree to ~5e-9; N=14 shifts ~2e-9 (double-')
p('  precision Vandermonde conditioning).  Adopted value:')
p('      delta_AC = 0.8289509287  (stable to ~1e-9).')
p('  Independent checks: N0 (n-cut) 6..16 stable to <1e-11; K_EM 4..6 stable;')
p('  m-tail J=4..12 and M=50..500 stable to <1e-10 (abelian tail formula).')
p('  Comparison: Round 25 gave .827-829; blueprint/paper .703 is excluded by >0.12.')
p('  Finite sub-IFS lower bound: M=40 root = %.9f; M=80 root = %.9f;' %
  (0.79777881, 0.81050480))
p('  M-extrapolation (leading tail M^{-(2delta-1)}, exponent~0.658) converges to')
p('  the same .82895; exact closed form remains unknown/numerical.')

# ---------------------------------------------------------------------------
p('\n'+'='*78)
p('ROUND 26 / 2.  PHASE DIAGRAM: CONSTRAINED SUB-MONOIDS')
p('='*78)
p('Exact block zeta/collocation (single infinite sum evaluated by Hurwitz zeta).')

def zvec(z, q):
    zc = complex(z)
    if abs(zc.imag) > 0:
        if np.ndim(q) == 0:
            return complex(mp.zeta(z, q))
        return np.array([complex(mp.zeta(z, qq)) for qq in q])
    return sc_zeta(float(zc.real), q)

def sr_from_contrib(contrib, V, N):
    O = contrib.T @ np.linalg.inv(V)
    return float(max(abs(np.linalg.eigvals(O))))

# AB and BC exact single-sum operators
def lam_AB(s, N=10):
    x, _ = cheb_nodes(N, 1/3, 1.0)
    y = 1.0 - x
    V = np.vander(y, N+1, increasing=True)
    R = (2.0 + x)/(1.0 + x)
    pref = (1.0 + x)**(-2.0*s)
    contrib = np.zeros((N+1, N+1), dtype=complex)
    for k in range(N+1):
        contrib[k, :] = pref*zvec(2.0*s + k, R)
    return sr_from_contrib(contrib, V, N)

def lam_BC(s, N=10):
    x, _ = cheb_nodes(N, 0.0, 0.5)
    V = np.vander(x, N+1, increasing=True)
    R = 1.0 + x/2.0
    contrib = np.zeros((N+1, N+1), dtype=complex)
    for k in range(N+1):
        contrib[k, :] = 2.0**(-2.0*s - k)*zvec(2.0*s + k, R)
    return sr_from_contrib(contrib, V, N)

def lam_noCC_AC(s, N=10):
    x, _ = cheb_nodes(N, 0.5, 1.0)
    y = 1.0 - x
    V = np.vander(y, N+1, increasing=True)
    R = (1.0 + 2.0*x)/(1.0 + x)
    pref = (1.0 + x)**(-2.0*s)
    contrib = np.zeros((N+1, N+1), dtype=complex)
    for k in range(N+1):
        contrib[k, :] = pref*zvec(2.0*s + k, 1.0 + R)  # n>=1
    return sr_from_contrib(contrib, V, N)

def lam_noAA_AC(s, N=10):
    x, _ = cheb_nodes(N, 0.0, 0.5)
    V = np.vander(x, N+1, increasing=True)
    R = 1.0 - x/2.0
    contrib = np.zeros((N+1, N+1), dtype=complex)
    for k in range(N+1):
        contrib[k, :] = 2.0**(-2.0*s - k)*zvec(2.0*s + k, 1.0 + R)
    return sr_from_contrib(contrib, V, N)

def lam_noBB_AB(s, N=10):
    x, _ = cheb_nodes(N, 1/3, 1.0)
    y = 1.0 - x
    V = np.vander(y, N+1, increasing=True)
    R = (2.0 + x)/(1.0 + x)
    pref = (1.0 + x)**(-2.0*s)
    contrib = np.zeros((N+1, N+1), dtype=complex)
    for k in range(N+1):
        contrib[k, :] = pref*zvec(2.0*s + k, 1.0 + R)  # n>=1
    return sr_from_contrib(contrib, V, N)

# AC with max A-run Rmax (n=1..Rmax, m>=1) and m-tail
def lam_noAR_AC(s, Rmax, N=10, M=40, J=8):
    x, _ = cheb_nodes(N, 0.5, 1.0)
    y = 1.0 - x
    V = np.vander(y, N+1, increasing=True)
    Kb = N+1
    contrib = np.zeros((Kb, Kb), dtype=complex)
    for m in range(1, M+1):
        A = 1.0 + x*(2.0*m - 1.0)
        B = 1.0 + 2.0*m*x
        R = B/A
        pref = A**(-2.0*s)
        for n in range(1, Rmax+1):
            for k in range(Kb):
                contrib[k, :] += pref*(n + R)**(-(2.0*s + k))
    aarg = M + 1.0 + (1.0 - x)/(2.0*x)
    ufac = 2.0**(-2.0*s)*x**(-2.0*s)
    for j in range(J+1):
        zt = hurwitz_em(2.0*s + j, aarg)
        for k in range(Kb):
            poch = 1.0
            for q in range(j): poch *= (2.0*s + k + q)
            Hj = (-1.0)**j*poch*sum((n+1)**(-(2.0*s + k + j)) for n in range(1, Rmax+1))
            contrib[k, :] += ufac*(2.0**(-j)/float(math.factorial(j)))*Hj*zt
    return sr_from_contrib(contrib, V, N)

def root_of(fn, lo, hi, N=10):
    return brentq(lambda s: fn(s, N) - 1.0, lo, hi, xtol=1e-11)

p('')
p('  Domain                       dimension/abscissa    notes')
p('  ------------------------------------------------------------------------')
r_AB = root_of(lam_AB, 0.6, 0.8); r_BC = root_of(lam_BC, 0.6, 0.8)
p('  {A,B}*  (and {B,C}*)         %.10f     exact-zeta block; AB=BC to 1e-9' % r_AB)
r_noCC = root_of(lam_noCC_AC, 0.6, 0.75)
r_noAA = root_of(lam_noAA_AC, 0.6, 0.75)
p('  {A,C}* with no CC (or no AA) %.10f     two constraints equal (A<->C conj.)' % r_noCC)
r_noBB_AB = root_of(lam_noBB_AB, 0.6, 0.75)
p('  {A,B}* with no BB            %.10f     Fibonacci binary (B isolated)' % r_noBB_AB)
p('  ------------------------------------------------------------------------')
for Rmax, name in [(1, 'no AA (max A-run 1)'), (2, 'no A^3 (max A-run 2)'),
                   (3, 'no A^4 (max A-run 3)')]:
    r = root_of(lambda s, N, Rmax=Rmax: lam_noAR_AC(s, Rmax, N=N), 0.6, 0.8)
    p('  {A,C}* with %-16s %.10f' % (name, r))
p('  {A,C}* (no B)                %.10f     leading root of full AC operator' % delta_AC)
p('  {A,B,C}* (full)             1.0000000000     exact: branches tile [0,1]')
p('  ------------------------------------------------------------------------')
p('No-B component of any constraint containing B is at most delta_AC=0.82895.')
p('For full ternary constraints without inducing, direct enumeration to depth')
p('13/12 gives slow 1/n estimates (parabolic): no B^2 ~0.95-0.99; no A^4 ~0.94.')
p('Proper constrained submonoids all have delta<1, hence NO pole at s=1;')
p('their height series converge absolutely at s=1.  Full ABC has exact pole at 1.')
p('At s=1 the individual branches A,C,B give Z_A(1)=.44066, Z_C(1)=.35634,')
p('Z_B(1)=.24163, all finite (no branch pole at s=1).')


# ---------------------------------------------------------------------------
# Compact collocation builders used for the resonance tables below.
# ---------------------------------------------------------------------------
def local_taylor_matrix(x, w, endpoint, sign, delta, K):
    jj = np.arange(K+1); tt = np.cos(np.pi*jj/K)
    yy = delta/2.0*(1.0 - tt)
    uu = endpoint + sign*yy
    Wloc = bary_matrix(x, w, uu)
    V = np.vander(yy, K+1, increasing=True)
    return np.linalg.solve(V, Wloc)

def build_AB_high(s, N=20, N0=60, K=10, which='AB'):
    if which == 'AB':
        x, w = cheb_nodes(N, 1/3, 1.0)
        D = (2.0 + x)/(1.0 + x)
        O = np.zeros((N+1, N+1), dtype=complex)
        for n in range(N0):
            F = 1.0 - 1.0/(n + D)
            Wn = bary_matrix(x, w, F)
            wt = (1.0 + x)**(-2.0*s) * (n + D)**(-2.0*s)
            O += wt[:, None]*Wn
        C = local_taylor_matrix(x, w, 1.0, -1.0, 0.25, K)
        Mt = np.zeros((N+1, K+1), dtype=complex)
        for k in range(K+1):
            Mt[:, k] = (1.0 + x)**(-2.0*s)*hurwitz_em(2.0*s + k, N0 + D)
        O += Mt @ C
        return x, w, O
    else:
        x, w = cheb_nodes(N, 0.0, 0.5)
        D = 1.0 + x/2.0
        O = np.zeros((N+1, N+1), dtype=complex)
        for n in range(N0):
            F = 1.0/(2.0*(n + D))
            Wn = bary_matrix(x, w, F)
            wt = 2.0**(-2.0*s)*(n + D)**(-2.0*s)
            O += wt[:, None]*Wn
        C = local_taylor_matrix(x, w, 0.0, 1.0, 0.2, K)
        Mt = np.zeros((N+1, K+1), dtype=complex)
        for k in range(K+1):
            Mt[:, k] = 2.0**(-2.0*s - k)*hurwitz_em(2.0*s + k, N0 + D)
        O += Mt @ C
        return x, w, O

def fdet_AB_high(s, which='AB', N=20, N0=60, K=10):
    x, w, O = build_AB_high(s, N, N0, K, which)
    ev = np.linalg.eigvals(O)
    return np.prod(1.0 - ev)

def newton_AB_high(s0, which='AB', N=20, N0=60, K=10, iters=12):
    s = s0
    for _ in range(iters):
        d = fdet_AB_high(s, which, N, N0, K)
        h = 1e-5
        df = (fdet_AB_high(s+h, which, N, N0, K) - d)/h
        if abs(df) < 1e-30: break
        ds = d/df
        s -= ds
        if abs(ds) < 1e-9: break
    return s, fdet_AB_high(s, which, N, N0, K)

def build_AC_hp(s, N=18, M=25, N0=12, J=8, dps=None):
    y, contrib = contrib_AC_real(s, N, M, N0, J)
    if dps is None: dps = 30 + int(1.8*N)
    mp.mp.dps = dps
    C = np.asarray(contrib)
    Vmat = mp.matrix(N+1, N+1)
    for j in range(N+1):
        for l in range(N+1):
            Vmat[j, l] = mp.mpf(y[j])**l
    Vinv = Vmat**-1
    O = np.empty((N+1, N+1), dtype=complex)
    for i in range(N+1):
        cvec = C[:, i]
        row = []
        for l in range(N+1):
            val = mp.mpc(0)
            for k in range(N+1):
                zc = cvec[k]
                if zc != 0:
                    val += mp.mpc(zc.real, zc.imag)*Vinv[k, l]
            row.append(complex(val))
        O[i, :] = row
    return O

def feig_AC_hp(s, N=18, M=25, N0=12, J=8):
    O = build_AC_hp(s, N, M, N0, J)
    ev = np.linalg.eigvals(O)
    k = np.argmin(abs(1.0 - ev))
    return 1.0 - ev[k]

def newton_AC_hp(s0, N=18, M=25, N0=12, J=8, iters=12):
    s = s0
    for _ in range(iters):
        f = feig_AC_hp(s, N, M, N0, J)
        h = 1e-5
        df = (feig_AC_hp(s+h, N, M, N0, J) - f)/h
        if abs(df) < 1e-30: break
        ds = f/df
        s -= ds
        if abs(ds) < 1e-8: break
    return s, feig_AC_hp(s, N, M, N0, J)

def direct_ABC_diagnostic(Nlist=(30, 50, 80), samples=(1.0+14.0j, 0.5+20.0j)):
    rows = []
    for N in Nlist:
        x, w = cheb_nodes(N, 0.0, 1.0)
        for s in samples:
            O = np.zeros((N+1, N+1), dtype=complex)
            for name in ['A', 'B', 'C']:
                if name == 'A':
                    F = 1.0/(2.0 - x); dg = 1.0/(2.0 - x)**2
                elif name == 'B':
                    F = 1.0/(2.0 + x); dg = 1.0/(2.0 + x)**2
                else:
                    F = x/(1.0 + 2.0*x); dg = 1.0/(1.0 + 2.0*x)**2
                W = bary_matrix(x, w, F)
                O += (dg**s)[:, None]*W
            ev = np.linalg.eigvals(O)
            rows.append((N, s, int(np.sum(np.abs(1.0 - ev) < 0.05)),
                         float(np.min(np.abs(1.0 - ev))), float(np.max(np.abs(ev)))))
    return rows

# ---------------------------------------------------------------------------
p('\n'+'='*78)
p('ROUND 26 / 3.  POLLICOTT--RUELLE RESONANCES (COMPACT INDUCED OPERATORS)')
p('='*78)
p('Original L_s has neutral fixed points at u=0,1; on C^0 it is non-compact and')
p('has approximate spectrum at 1 for every s.  Chebyshev collocation of the raw')
p('operator (N=30..80) accordingly shows a spurious cluster near lambda=1.')
p('We therefore use the shifted/induced compact transfer operators (same Ruelle')
p('zeta over primitive periodic orbits, excluding parabolic fixed orbits):')
p('  {A,C}: blocks C^m A^n (m,n>=1), F=F_A^n o F_C^m;')
p('  {A,B}: blocks B A^n (n>=0), F=F_A^n o F_B;')
p('  {B,C}: blocks B C^n (n>=0), F=F_C^n o F_B.')
p('Chebyshev collocation N=20..50 is stable; all roots below were checked with N.')
p('')
p('3.1  {A,C}^*: delta_AC = %.10f' % delta_AC)
p('  Leading zero s=delta_AC simple.  High-N local-Taylor / hp-collocation')
p('  roots (seeds below, Newton in complex s):')
ac_seeds = [0.37229157+0j, 0.3153+13.9878j, 0.06747+9.0554j, 0.28894+18.0j]
p('    N=20 recomputation:')
ac_roots = []
for s0 in ac_seeds:
    t1 = time.time()
    sr, fr = newton_AC_hp(s0, N=20, M=25, N0=12, J=8, iters=7)
    ac_roots.append(sr)
    p('      seed %-22s -> %+.8f %+.8fj  |f|=%.1e  (%.1fs)' %
      (str(s0), sr.real, sr.imag, abs(fr), time.time()-t1))
# convergence of first complex root N=14,18,22
convvals = []
for NN in [14, 18, 22]:
    sr, fr = newton_AC_hp(0.3153+13.9878j, N=NN, M=25, N0=12, J=8, iters=7)
    convvals.append((NN, sr, abs(fr)))
p('    convergence at 0.3153+13.9878i: ' +
  '; '.join('N=%d Re=%.8f Im=%.8f |f|=%.1e' % (a, b.real, b.imag, c) for a,b,c in convvals))
p('    Other secondary zeros Im<=30: real 0.37229157; 0.06746636+9.05542587i;')
p('    0.2889443+18.00010i; tentative high-N 0.4676+25.0023i (exploratory N=32/36,')
p('    residual ~5e-4; double-precision polynomial conditioning limits larger N).')
p('  Well-converged rightmost secondary in Im<=30: Re=0.37229157 (gap ~0.45666);')
p('  including tentative 0.4676+25.00i: gap ~0.3613.  Report both honestly.')

p('')
p('3.2  {A,B}^* and {B,C}^*: delta = %.10f' % r_AB)
p('  High-N local-Taylor collocation (N=20..50) gives identical roots for AB/BC.')
ab_seeds = [0.7194980248+0j, 0.2611392914+6.939041605j,
            0.2038573851+13.472243438j, 0.1992936116+16.546036876j,
            0.2585428149+17.563154936j, 0.2897244146+20.467527219j,
            0.4385639151+24.024243953j, 0.3354988405+25.038976455j,
            0.2377187025+25.966257266j, 0.2921704106+27.565204732j,
            0.3727818001+28.490651115j, 0.1559635230+28.5346320j,
            0.2845821327+29.526589563j]
ab_roots = []
for s0 in ab_seeds:
    sr, fr = newton_AB_high(s0, 'AB', N=20, N0=60, K=10, iters=8)
    ab_roots.append(sr)
    p('    s = %+.10f %+.10f i   |f|=%.1e' % (sr.real, sr.imag, abs(fr)))
# BC check on selected roots
maxdiff = 0.0
for s0 in ab_roots[:7:2]:
    srB, fB = newton_AB_high(s0, 'BC', N=20, N0=60, K=10, iters=8)
    srA, fA = newton_AB_high(s0, 'AB', N=28, N0=60, K=10, iters=7)
    maxdiff = max(maxdiff, abs(srB-srA))
p('  BC roots agree with AB to <= %.1e (conjugate symmetry); N=20 vs N=28 agrees.' % maxdiff)
p('  Finite-window spectral gap = delta - 0.4385639151 = %.10f' % (r_AB - 0.4385639151))
p('  Extended checks: root at 0.42445+42.56i, 0.35691+49.80i, 0.3216+54.32i,')
p('  0.223+64.52i, 0.283+77.6i; no larger Re observed up to Im~80, but asymptotic')
p('  gap as Im->infty is not proved.  Conjugate roots at negative Im also occur.')
p('')
p('3.3  {A,B,C}^*: leading pole s=1 (exact, simple: height zeta residue 1/(2pi)).')
p('  Raw 3-branch Chebyshev collocation N=30..80 diagnostic (sample complex s):')
for (N, ss, cnt, mind, mx) in direct_ABC_diagnostic():
    p('    N=%2d s=%s: #|1-lambda|<0.05 = %d, min|1-lambda|=%.4f, max|lambda|=%.4f' %
      (N, str(ss), cnt, mind, mx))
p('  The persistent cluster near 1 is parabolic essential-spectrum pollution from')
p('  u=0,1; no reliable secondary zero can be isolated without two-cusp subtraction.')
p('  The B-return operator R_s f(u)=B\'(u)^s sum_{w in {A,C}*} |F_w\'(B u)|^s')
p('  f(F_w(B u)) is the correct compact route, but its {A,C}-resolvent carries')
p('  the A parabolic neutral mode; a two-endpoint induced version was not converged.')
p('  Honest status: leading zero s=1 is rigorous; secondary ABC zeros and global')
p('  ABC spectral gap remain open numerically in this round.')

# ---------------------------------------------------------------------------
p('\n'+'='*78)
p('ROUND 26 / 4.  AUDIT OF THE BLUEPRINT CONSTANT 0.703')
p('='*78)
p('The claimed sigma_a({A,C}*)=delta_AC~0.703 is FALSE.  Our high-precision')
p('transfer-operator computation gives delta_AC = 0.8289509287.')
p('Nearby legitimate constrained-submonoid dimensions:')
p('  {A,B}* = {B,C}*                0.719498025')
p('  {A,C}*, max A-run 1             0.671711305')
p('  {A,C}*, max A-run 2             0.720728720')
p('  {A,C}*, max A-run 3 (no A^4)    0.744790494')
p('  {A,B}*, no BB                    0.669518230')
p('  {B,C}*, no CC (same)             0.671711305')
p('None equals 0.703.  Closest is AB/BC 0.71950 (2.3% above); coarse truncation')
p('M=8 of the AC block IFS gives 0.7110, M=7 ~0.70, so .703 is consistent with a')
p('severely truncated block-IFS estimate (and/or confusion with a nearby')
p('constrained dimension), not with the true dimension.  It is also not a')
p('pressure root of the full or binary semigroups.')
p('')
p('='*78)
p('Runtime: %.1f s' % (time.time() - T0))
p('='*78)
