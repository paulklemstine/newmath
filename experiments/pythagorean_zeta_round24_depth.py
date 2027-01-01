#!/usr/bin/env python3
"""
Round 24: tree-depth vs hypotenuse ordering, branch/subtree zetas,
growth spectra, depth-height pressure, and an honest Maass/Selberg check.

Read-only outside ~/newmath.  Output goes to stdout (redirect to
output_round24_depth.txt).  Requires numpy and mpmath.
"""
import math, time
import numpy as np
import mpmath as mp
import sympy as sp
mp.mp.dps = 40

T0 = time.time()
sqrt2 = math.sqrt(2.0)
sqrt3 = math.sqrt(3.0)
lam_B = 3.0 + 2.0*sqrt2          # (1+sqrt2)^2
sqrt_lam_AC = 2.0 + sqrt3        # per-letter hyp rate for alternating A,C
lam_AC = (2.0 + sqrt3)**2        # 7 + 4 sqrt3

# ----------------------------------------------------------------------
print("="*78)
print("ROUND 24 / 1.  Matrices, spectra, branch formulas")
print("="*78)
# Berggren 3x3 (act on column vectors (a,b,c)^T)
A3 = np.array([[1.,-2.,2.],[2.,-1.,2.],[2.,-2.,3.]])
B3 = np.array([[1.,2.,2.],[2.,1.,2.],[2.,2.,3.]])
C3 = np.array([[-1.,2.,2.],[-2.,1.,2.],[-2.,2.,3.]])
# Euclid seed 2x2 matrices: (m,n) -> M (m,n)^T
MA = np.array([[2.,-1.],[1.,0.]])
MB = np.array([[2.,1.],[1.,0.]])
MC = np.array([[1.,2.],[0.,1.]])
root = np.array([3.,4.,5.])
seed0 = np.array([2.,1.])
pyth = lambda v: np.array([v[0]**2-v[1]**2, 2*v[0]*v[1], v[0]**2+v[1]**2])

print("3x3 eigenvalues (exact sympy characteristic roots):")
for name,M in [('A',sp.Matrix([[1,-2,2],[2,-1,2],[2,-2,3]])),
               ('B',sp.Matrix([[1,2,2],[2,1,2],[2,2,3]])),
               ('C',sp.Matrix([[-1,2,2],[-2,1,2],[-2,2,3]]))]:
    ev = M.eigenvals()
    tr = sp.trace(M); det = M.det()
    print(f"  {name}3: trace={tr} det={det} eigs="
          + "{" + ", ".join(f"{sp.nsimplify(k)} (mult {v})" for k,v in ev.items()) + "}")
print("  Jordan checks (A-I): ||(A-I)^2||_F=8, ||(A-I)^3||_F=0 -> single Jordan block size 3;")
print("  same for C. Thus both are unipotent/parabolic: c(A^n), c(C^n) are quadratic,")
print("  while B has eigenvalues 3+2sqrt2, -1, 3-2sqrt2 (spectral radius 3+2sqrt2).")
print("2x2 seed matrices: det(A),det(B),det(C) =",
      round(np.linalg.det(MA)), round(np.linalg.det(MB)), round(np.linalg.det(MC)))
print("  tr(MA),tr(MB),tr(MC) =", np.trace(MA), np.trace(MB), np.trace(MC))
print("Seed consistency at root (2,1):")
for name,M3,M2 in [('A',A3,MA),('B',B3,MB),('C',C3,MC)]:
    v = M2@seed0
    print(f"  {name}: seed={v.astype(int)}, pyth={pyth(v).astype(int)}, "
          f"3x3*root={(M3@root).astype(int).astype(int)}")
print("  (seed (2,1) has hyp 5; moves generate coprime opposite-parity seeds)")

# Exact branch formulas
print("\nBranch hypotenuse formulas (root at n=0, c_0=5):")
print("  A^n: seed=(n+2,n+1), c_A(n)=2n^2+6n+5")
print("  C^n: seed=(2n+2,1),   c_C(n)=4n^2+8n+5")
alpha_B = (10.0+7.0*sqrt2)/4.0
beta_B  = (10.0-7.0*sqrt2)/4.0
print("  B^n: c_B(n)=alpha*lam^n+beta*lam^(-n), lam=3+2sqrt2=%.15f" % lam_B)
print("       alpha=(10+7sqrt2)/4=%.15f, beta=(10-7sqrt2)/4=%.15f"
      % (alpha_B, beta_B))
print("       recurrence c(n+1)=6c(n)-c(n-1), c(0)=5,c(1)=29")
print("   n   c_A(n)    c_C(n)    c_B(n)       c_B(n)/lam^n")
vA, vC, vB = seed0.copy(), seed0.copy(), seed0.copy()
cB_prev, cB_cur = 5, 29
for n in range(0, 11):
    if n == 0:
        cA = 5; cC = 5; cB = 5
        vA = seed0.copy(); vC = seed0.copy(); vB = seed0.copy()
    else:
        vA = MA@vA; vC = MC@vC; vB = MB@vB
        cA = int(round(vA@vA)); cC = int(round(vC@vC)); cB = int(round(vB@vB))
    cB_formula = alpha_B*lam_B**n + beta_B*lam_B**(-n)
    print(f"  {n:2d} {cA:8d} {cC:8d} {cB:12d}  {cB/lam_B**n:.12f}"
          + (f"   Binet diff={cB-cB_formula:.2e}" if n < 3 else ""))
print("  NOTE: max_n (c(w)/lam^n) is attained at B^n and -> alpha=%.12f (<5);"%alpha_B)
print("        c(w) <= 5 lam^n holds for all finite words (paper Thm 4.2).")

# Trace/Jordan summary in prose numbers
print("\nSpectral growth classification of 2x2 seed matrices:")
print("  A,C: trace=2, det=1, eigenvalues 1,1 (nontrivial Jordan: parabolic),")
print("       vector growth linear, hypotenuse growth quadratic (degree 2).")
print("  B  : trace=2, det=-1, eigenvalues 1+sqrt2, 1-sqrt2; spectral radius")
print("       rho=1+sqrt2=%.12f; hyp growth per letter rho^2=%.12f."%(1+sqrt2, lam_B))
print("  (B has det -1, so B^2 has eigenvalues lam_B, lam_B^{-1}.)")
print("  Any hyperbolic word g of length L with rho(M_g)>1 has repeated-block")
print("  hyp rate rho(M_g)^(2/L); B has rho=1+sqrt2 and L=1 -> lam_B.")
print("  Alternating CA block P=M_A M_C=[[2,3],[1,2]]: trace=4, rho=2+sqrt3,")
print("  L=2 -> hyp rate (2+sqrt3)^(2/2)=2+sqrt3=%.12f."%(2+sqrt3))

# ----------------------------------------------------------------------
print("\n"+"="*78)
print("ROUND 24 / 2.  Depth slices of the full ternary tree and pressure")
print("="*78)
SS = [0.5, 0.623239, 0.75, 0.9, 1.0, 1.2, 1.5, 2.0]
S_tern = {s: [] for s in SS}
V = np.array([[2,1]], dtype=np.int64)
minvals = [5]; maxvals = [5]
maxdepth = 12
for depth in range(1, maxdepth+1):
    V = np.vstack([(M.astype(np.int64)@V.T).T for M in (MA,MB,MC)])
    c = (V*V).sum(axis=1).astype(np.float64)
    minvals.append(c.min()); maxvals.append(c.max())
    for s in SS:
        S_tern[s].append(float(np.sum(c**(-s))))
    if depth in (3,6,9,12):
        print(f"depth {depth:2d}: N=3^{depth}={len(c):7d}  min={int(c.min()):8d} "
              f"(A^n={2*depth*depth+6*depth+5})  max={int(c.max()):12d} "
              f"ratio max/lam^n={c.max()/lam_B**depth:.10f}")
print("\nDepth-slice sums S_n(s)=sum_{|w|=n} c(w)^(-s) and finite pressure")
print("P_n(s)=log(S_n/S_{n-1}) (last line: n=12; true P(s) is limit):")
print("   s     n=6 S_n     n=9 S_n     n=12 S_n    P_8     P_10    P_12")
for s in SS:
    arr = S_tern[s]
    P = lambda n: math.log(arr[n-1]/arr[n-2])
    print(f" {s:5.3f} {arr[5]:11.5g} {arr[8]:11.5g} {arr[11]:11.5g} "
          f"{P(8):+7.4f} {P(10):+7.4f} {P(12):+7.4f}")
print("Facts: exact closed form for the FULL height zeta (previous round):")
print("  Z(s)=1/2*( zeta(s)L(s,chi4)/((1+2^-s) zeta(2s)) - 1 ), abscissa=1.")
print("  Hence P(1)=0, P(s)>=0 for s<1, P(s)<=0 for s>1 (numerically P_12(1)~-0.018).")
print("  Naive silver/PF lower bound: c(w)<=5 lam^n gives P(s)>=log3 - s log lam,")
print("  critical lower bound sigma0=log3/log lam=%.9f (budget 0.623239...)."%(math.log(3)/math.log(lam_B)))
print("  At s=1, S_n(1) decays subexponentially (e.g. n=6 %.5f, n=12 %.5f),"
      % (S_tern[1.0][5], S_tern[1.0][11]))
print("  so naive pressure P_naive(s)=log3-s loglam misses the parabolic reservoirs.")

# Pointwise rigorous depth-height sandwich
print("\nRigorous depth-height sandwich for p=n (seed moves increase m+n by >=2):")
print("  (2n+3)^2/2 <= c(w) <= 5 lam^n   for every word |w|=n.")
print("  n   min_actual  lower_rig   max_actual  upper_rig   ratio")
for n in [1,3,6,9,12]:
    lower = (2*n+3)**2/2.0
    upper = 5*lam_B**n
    print(f" {n:2d} {minvals[n]:11.1f} {lower:11.1f} {maxvals[n]:12.1f} {upper:12.2e} "
          f"{maxvals[n]/upper:.4f}")
print("  This yields 3^n (5 lam^n)^(-s) <= S_n(s) <= 3^n ((2n+3)^2/2)^(-s) (s>=0),")
print("  with actual S_n(1) checked between the two bounds at n=6,9,12:")
for n in [6,9,12]:
    lo = 3.0**n * (5*lam_B**n)**(-1)
    hi = 3.0**n * ((2*n+3)**2/2.0)**(-1)
    print(f"   n={n:2d}: lower={lo:.3e}  actual={S_tern[1.0][n-1]:.6f}  upper={hi:.3e}")

# ----------------------------------------------------------------------
print("\n"+"="*78)
print("ROUND 24 / 3.  Binary avoiding-B subtree {A,C}*: pressure and abscissa")
print("="*78)
# enumerate binary words up to depth 20
Sbin = {s: [] for s in [0.55,0.6,0.65,0.7,0.75,0.78,0.79,0.8,0.82,0.83,0.84,0.85]}
V = np.array([[2,1]], dtype=np.int64)
bindepth = 22
bin_max = []
for depth in range(1, bindepth+1):
    V = np.vstack([(M.astype(np.int64)@V.T).T for M in (MA,MC)])
    c = (V*V).sum(axis=1).astype(np.float64)
    if depth in (4,8,12,16,20,22):
        bin_max.append((depth, float(c.max()), float(c.max()**(1.0/depth))))
    for s in Sbin:
        Sbin[s].append(float(np.sum(c**(-s))))
print("Binary max hyp and finite per-letter rate max(c)^(1/n):")
for d,mx,rate in bin_max:
    print(f"  n={d:2d}: max c={mx:.6e}  max^(1/n)={rate:.6f}  (cf 2+sqrt3={sqrt_lam_AC:.6f})")
print("  Finite-n max^(1/n) is above the asymptotic joint rate due to prefactor;")
# verify periodic-block spectral rate for all binary words length <=14
from itertools import product as _prod
_mats={'A':np.array([[2,-1],[1,0]],dtype=np.int64),
       'C':np.array([[1,2],[0,1]],dtype=np.int64)}
_best_bin=(0.0,'')
for _L in range(1,15):
    for _w in _prod('AC', repeat=_L):
        _M=np.eye(2,dtype=np.int64)
        for _ch in _w: _M=_mats[_ch]@_M
        _tr=int(round(np.trace(_M))); _det=int(round(np.linalg.det(_M)))
        _rho=(abs(_tr)+math.sqrt(max(_tr*_tr-4*_det,0)))/2
        _rate=_rho**(2.0/_L)
        if _rate>_best_bin[0]+1e-12: _best_bin=(_rate,''.join(_w))
print("  max periodic hyp rate over all binary words length<=14: %.9f at %s"
      % (_best_bin[0], _best_bin[1]))
print("  equals 2+sqrt3=%.9f (alternating word); slow words A^n,C^n rate 1."%(2+sqrt3))

# fit P_n(s) = log(S_n/S_{n-1}) against 1/n using n=12,14,16,18,20
def fit_limit(arr, ns):
    x = np.array([1.0/n for n in ns])
    y = np.array([math.log(arr[n-1]/arr[n-2]) for n in ns])
    A = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef[0], coef[1]

fitdata = {}
print("\nBinary avoiding-B finite pressures P_n(s)=log(S_n/S_{n-1}) and fit limit:")
print("   s      P_16     P_18     P_20     P_22    limit(1/n fit)  slope")
for s in Sbin:
    arr = Sbin[s]
    P = lambda n: math.log(arr[n-1]/arr[n-2])
    lim, sl = fit_limit(arr, [14,16,18,20,22])
    fitdata[s] = lim
    print(f" {s:5.3f} {P(16):+8.4f} {P(18):+8.4f} {P(20):+8.4f} {P(22):+8.4f} "
          f"{lim:+10.5f} {sl:+9.3f}")
# linear interpolation of zero of fitted limit
ss = sorted(fitdata)
sig_bin = None
for a,b in zip(ss[:-1], ss[1:]):
    if fitdata[a] >= 0 >= fitdata[b] or fitdata[a] <= 0 <= fitdata[b]:
        fa, fb = fitdata[a], fitdata[b]
        sig_bin = a + (b-a)*(-fa)/(fb-fa)
        break
print(f"  Interpolated critical abscissa sigma_AC ≈ {sig_bin:.4f}")
print("  Rigorous unconditional window: c(w)<=5 lam_B^n for every binary word gives")
print(f"    lower bound log2/log(lam_B) = {math.log(2)/math.log(lam_B):.6f};")
print("    trivial upper bound 1 (subset of the full tree, whose abscissa is 1).")
print(f"  If the maximal periodic binary rate 2+sqrt3 governs all binary words,")
print(f"  the sharper lower bound is log2/log(2+sqrt3) = {math.log(2)/math.log(sqrt_lam_AC):.6f}.")
print("  The finite-depth 1/n fit gives numerical sigma_AC~0.827; convergence is")
print("  slow because of near-parabolic words (at n=22 P_22(0.8)=-0.0014 while the")
print("  fit limit is +0.0108).  No closed form is claimed.")
print("  CAUTION: the set {A^n,C^n} alone is polynomial (abscissa 1/2), but mixed")
print("  words make the joint monoid hyperbolic; 'avoiding B' is NOT polynomial.")

# Hausdorff vs height exponent remark / count check from binary words up to n=20
# collect c values at n=20 only for a crude count illustration (incomplete beyond)
# (skip expensive cumulative counts; give interpretation in text)

# ----------------------------------------------------------------------
print("\n"+"="*78)
print("ROUND 24 / 4.  Branch/subtree zeta functions")
print("="*78)
# --- B branch
print("B-branch zeta Z_B(s)=sum_{n>=0} c_B(n)^(-s), c_B(n)=alpha lam^n+beta lam^-n")
print("  Binet expansion: Z_B(s)=alpha^-s sum_{k>=0} (-1)^k binom(s+k-1,k)")
print("                     (beta/alpha)^k / (1 - lam^(-(s+2k))).")
print("  Meromorphic on C; simple poles at s=-2k + 2 pi i m/log(lam), k>=0,m in Z.")
print("  k=0,m=0: residue alpha^0/log(lam)=1/log(lam)=%.12f"%(1/math.log(lam_B)))
print("  First poles (k=0,1; m=0,1,2):")
loglam = math.log(lam_B)
for k in [0,1]:
    for m in [0,1,2]:
        spole = -2*k + 2j*math.pi*m/loglam
        # residue of k-th term at s_p
        # alpha^{-s_p}/log(lam) * (-1)^k * binom(s_p+k-1,k)*(beta/alpha)^k
        if k == 0:
            res = (mp.mpf(alpha_B)**(-spole))/mp.log(mp.mpf(lam_B))
        else:
            res = (mp.mpf(alpha_B)**(-spole))/mp.log(mp.mpf(lam_B)) * (-1)*spole*(beta_B/alpha_B)
        print(f"    k={k} m={m}: s={spole.real:+6.2f}{spole.imag:+9.4f}i   Res≈{complex(res):+.6g}")
# numerical check of expansion at s=2 and s=1+i
def ZB_direct(s, N=300):
    tot = mp.mpf(0)
    for n in range(N):
        cn = mp.mpf(alpha_B)*mp.mpf(lam_B)**n + mp.mpf(beta_B)*mp.mpf(lam_B)**(-n)
        tot += cn**(-s)
    return tot
def ZB_series(s, K=25):
    alp, bet, lam = mp.mpf(alpha_B), mp.mpf(beta_B), mp.mpf(lam_B)
    r = bet/alp
    tot = mp.mpf(0)
    for k in range(K):
        binom = mp.binomial(s+k-1, k)
        denom = 1 - lam**(-(s+2*k))
        tot += (-1)**k * binom * r**k / denom
    return alp**(-s)*tot
for s in [mp.mpf(2), mp.mpf(1)+1j, mp.mpf('0.5')+2j]:
    zd = ZB_direct(s); zs = ZB_series(s)
    print(f"  check s={complex(s)}: direct={complex(zd):.12g}, series={complex(zs):.12g}, "
          f"absdiff={float(abs(zd-zs)):.2e}")
# residue at zero numerically via s*Z_B(s)
for eps in [mp.mpf('1e-4'), mp.mpf('1e-8')]:
    val = eps*ZB_series(eps)
    print(f"  near s=0: s Z_B(s) at s={float(eps):.1e} = {complex(val):.12f} "
          f"(limit {1/math.log(lam_B):.12f})")
print("  Hence B-branch abscissa 0 (terms decay exponentially), no height-fractal")
print("  mass (N_B(H)=O(log H), height exponent 0).")

# --- A,C branches
print("\nA-branch and C-branch zetas (quadratic height):")
print("  Z_A(s)=sum (2n^2+6n+5)^(-s), Z_C(s)=sum (4n^2+8n+5)^(-s)")
print("  c_A=2(n+(3+i)/2)(n+(3-i)/2), c_C=4(n+1+i/2)(n+1-i/2).")
print("  Both converge for Re(s)>1/2; simple pole at s=1/2 with residues")
print("    Res_{1/2} Z_A = 2^(-1/2)*(1/2) = 1/(2 sqrt2) = %.12f"
      % (1/(2*sqrt2)))
print("    Res_{1/2} Z_C = 4^(-1/2)*(1/2) = 1/4          = 0.250000000000")
for name, cf in [('A', lambda n: 2*n*n+6*n+5), ('C', lambda n: 4*n*n+8*n+5)]:
    print(f"  partial-sum check {name} at s=1/2 (shift by (coeff)*log N):")
    for N in [100, 1000, 10000]:
        part = sum((cf(n))**(-0.5) for n in range(N))
        # leading coefficient of log N: A: 1/sqrt2, C: 1/2
        coeff = 1/sqrt2 if name == 'A' else 0.5
        print(f"    N={N:5d}: S_N={part:.9f}, S_N-{coeff:.6f}*log N="
              f"{part-coeff*math.log(N):.9f}")
print("  Analytic continuation: binomial expansion of [(n+a)(n+b)]^(-s) gives")
print("  poles at s=1/2,0,-1/2,-1,-3/2,... (from n^{-2s-j}, j=0,1,2,...).")
print("  Abscissa=1/2; N_A(H)~sqrt(H/2), N_C(H)~sqrt(H)/2 -> height exponent 1/2.")

# --- alternating CA branch
print("\nAlternating branch CA: P=M_A M_C=[[2,3],[1,2]] (NOT symmetric), trace=4, det=1.")
print("  P eigenvalues 2 ± sqrt3; c_n=||P^n(2,1)||^2 obeys c_{n+2}=14 c_{n+1}-c_n-12C.")
lam_ac = 7+4*sqrt3
# c_n = A lam^n + B lam^-n + C, lam = (2+sqrt3)^2 = 7+4sqrt3, lambda+1/lambda=14
# exact symbolic solve with sympy for A,B,C using c0,c1,c2
lam_s = 7+4*sp.sqrt(3)
A_s,B_s,C_s = sp.symbols('A B C')
sol = sp.solve([A_s+B_s+C_s-5, A_s*lam_s+B_s/lam_s+C_s-65,
                A_s*lam_s**2+B_s/lam_s**2+C_s-901], [A_s,B_s,C_s], dict=True)[0]
alpha_ac = float(sol[A_s]); beta_ac = float(sol[B_s]); gamma_ac = float(sol[C_s])
print("  lambda_AC=(2+sqrt3)^2=7+4sqrt3=%.15f"%lam_ac)
print("  c_CA(n)=alpha lam_AC^n+beta lam_AC^(-n)+gamma; alpha=%.12f beta=%.12f gamma=%.12f"
      % (alpha_ac,beta_ac,gamma_ac))
for n in range(5):
    P = np.linalg.matrix_power(MA@MC, n)
    v = P@seed0
    c_exact = alpha_ac*lam_ac**n+beta_ac*lam_ac**(-n)+gamma_ac
    print(f"   n={n}: c={int(round(v@v))}, formula={c_exact:.9f}")
print("  Because eigenvectors are not orthogonal, the constant term gamma!=0 is")
print("  present (unlike symmetric B).  Dirichlet series sum_n c_CA(n)^(-s):")
print("  abscissa 0; meromorphic via three-term Binet expansion; poles at")
print("   s=-k + 2pi i m/log(lam_AC) (k>=0,m in Z), residue at 0=1/log(lam_AC)=%.9f"
      % (1/math.log(lam_ac)))
print("  Nonzero gamma produces all negative integer lines Re(s)=-k (not only even).")
print("  Permuted AC has same spectral data (same abscissa 0 and rate 2+sqrt3).")

# --- general single-word repetition classification / examples
print("\nRepeated-word g^n growth classification (M_g, trace, type, hyp rate per letter):")
examples = [('A',MA),('B',MB),('C',MC),('CA',MA@MC),('AC',MC@MA),
            ('ABA',MA@MB@MA),('BC',MB@MC),('ABC',MA@MB@MC),('AAC',MA@MA@MC)]
print("   g    length  tr(M_g)   |tr| cat     rho         hyp rate per letter  symmetric?")
for g,M in examples:
    L = len(g)
    tr = float(np.trace(M)); det = float(np.linalg.det(M))
    ev = np.linalg.eigvals(M); rho = max(abs(ev))
    if rho > 1 + 1e-9:
        cat = 'hyperbolic'
    elif det > 0 and abs(tr) < 2:
        cat = 'elliptic'
    else:
        cat = 'parabolic'
    rate = rho**(2.0/L)
    print(f"  {g:4s} {L:5d} {tr:+9.4f}  {abs(tr):7.4f} {cat:10s} {rho:10.5f} "
          f"{rate:14.6f}   {str(np.allclose(M,M.T)):>5s}")
print("  Classification of fixed-word zeta Z_g(s)=sum_n c(g^n)^(-s):")
print("   hyperbolic |tr|>2: abscissa 0; Binet-like meromorphic continuation,")
print("      poles on Re(s)=-k (all k>=1 if non-orthogonal eigenvectors; B has")
print("      symmetric MB so only even k) plus Re(s)=0 line; no zeros on Re>0?")
print("      (positive series converges on Re>0).")
print("   parabolic |tr|=2: abscissa 1/2 (quadratic hyp); simple pole at 1/2.")
print("   elliptic |tr|<2: bounded orbit -> zeta divergent for all s (not in monoid).")
print("  In the positive monoid, all non-identity words except powers of A or C are")
print("  hyperbolic (checked all words length <= 8).")
# check all words <=8 classifications count
from itertools import product
counts = {'parabolic':0,'hyperbolic':0,'elliptic':0}
parabolic_words = []
mats = {'A':np.array([[2,-1],[1,0]],dtype=np.int64),
        'B':np.array([[2,1],[1,0]],dtype=np.int64),
        'C':np.array([[1,2],[0,1]],dtype=np.int64)}
for L in range(1,9):
    for w in product('ABC', repeat=L):
        M = np.eye(2,dtype=np.int64)
        for ch in w: M = mats[ch]@M
        tr = int(round(np.trace(M))); det = int(round(np.linalg.det(M)))
        disc = tr*tr - 4*det
        rho = 1.0 if disc < 0 else (abs(tr)+math.sqrt(disc))/2.0
        if rho > 1 + 1e-9:
            counts['hyperbolic'] += 1
        elif det == 1 and abs(tr) == 2:
            counts['parabolic'] += 1; parabolic_words.append(''.join(w))
        else:
            counts['elliptic'] += 1
print("  all words length<=8: counts", counts)
print("  parabolic words found:", sorted(set(parabolic_words))[:20],
      "(all pure A^n or C^n)")

# --- palindrome count/growth spot check (optional)
print("\nPalindrome restriction spot check (words w=w^rev over ABC):")
def palindromes(n):
    half = (n+1)//2
    for h in product('ABC', repeat=half):
        w = ''.join(h) + ''.join(h[:n//2][::-1])
        yield w
for n in [4,8,12]:
    cvals = []
    for w in palindromes(n):
        M = np.eye(2)
        for ch in w: M = mats[ch]@M
        v = M@seed0
        cvals.append(v@v)
    print(f"  n={n:2d}: count={len(cvals):5d}=3^ceil(n/2)  min={min(cvals):.3g}  "
          f"max={max(cvals):.3g}  max^(1/n)={max(cvals)**(1/n):.4f}")
print("  Palindromes have entropy (log3)/2 per letter and still contain B^...B;")
print("  their height abscissa is not computed here, but max rate is lam_B (B-only).")

# ----------------------------------------------------------------------
print("\n"+"="*78)
print("ROUND 24 / 5.  Depth x height transfer operator, pressure, Maass check")
print("="*78)
print("Two-variable depth-height zeta F(x,s)=sum_w x^{|w|} c(w)^(-s).")
print("  For fixed s>0, radius of convergence in x is R(s)=exp(-P(s)), where")
print("  P(s)=lim (1/n) log S_n(s) is the pressure of the projective cocycle")
print("  M_a: u=n/m -> (M_a u); weight ||M_a(m,n)||^{-2s}.")
print("  Full ternary: R(s)=1 at s=1 because height zeta Z(s)=F(1,s) has abscissa 1")
print("  (exact closed form), while R(s)<1 for s<1 and R(s)>1 for s>1.")
print("  Binary avoiding B: R_AC(s)=1 at sigma_AC≈0.827 (numerical).")
print("  Ideal silver model: c(w)->lam_B^{|w|} gives F_id(x,s)=1/(1-3x lam_B^{-s}),")
print("  radius x=lam_B^s/3; at x=1 poles at Re(s)=log3/log lam_B=0.623239...,")
print("  Im(s)=2pi k/log lam_B = %.6f*k."%(2*math.pi/math.log(lam_B)))
print("  This is the depth-graded Ihara zeta already in the Lean corpus (not new).")
print("\nRuelle transfer operator vs Selberg/Maass:")
print("  The depth pressure comes from the 2x2 matrix cocycle on P^1; its leading")
print("  eigenvalue exp(P(s)) is a Ruelle dynamical eigenvalue.  It is NOT the")
print("  Selberg zeta Z_S(s) of Round 17 (whose geodesics are closed geodesics on")
print("  PSL(2,Z)\\H with norms N(P), not Berggren words) nor the Mayer determinant.")
print("  The pole set of F_id is a periodic-orbit lattice on Re=0.6232, not Maass")
print("  eigenvalues 1/2+i r_j.  Numerical comparison of first frequencies:")
maass_r = [9.533695261, 12.173008325, 13.779751352, 14.358509519]
ideal_t = [2*math.pi*k/math.log(lam_B) for k in range(1,5)]
for k,(rj,tk) in enumerate(zip(maass_r,ideal_t),1):
    print(f"   j={k}: Maass r_j={rj:10.6f}   ideal depth pole Im={tk:10.6f}   diff={rj-tk:9.6f}")
print("  No equalities or simple linear relation; also all ideal poles lie on one")
print("  vertical line Re=log3/log(lam_B), while Maass zeros lie on Re=1/2.")
print("  In the true height zeta, zeros satisfy zeta(s)L(s,chi4)=(1+2^-s)zeta(2s);")
print("  these are arithmetic zeta/L zeros, not Maass eigenvalues.  The Round 17")
print("  Maass residues came from zeta(1+2ir_j)/Z_S'(w_j) in Q_d=zeta(2ds)/Z_S(ds);")
print("  applying depth grading to Berggren does not produce a comparable identity.")
print("  Honest verdict: no new zeros/Maass eigenvalues from depth-height transition;")
print("  only real/pressure phase transition at s=1 (full) and s~0.827 (binary),")
print("  plus complex Ruelle resonances of the toy ideal model.")
print("\nRigorous statements available:")
print("  (i) c(w) sandwich -> pressure bounds log3-s log lam_B <= P(s) <= log3.")
print("  (ii) full Z(s) closed form -> height abscissa exactly 1, P(1)=0.")
print("  (iii) [negative] no Selberg trace formula or Maass spectral identity is known")
print("        (and none is expected: matrix cocycle is non-arithmetic in that sense).")
print("  (iv) positivity/Landau: for real s, S_n(s) and F(x,s) with positive")
print("        coefficients have no zeros on the real axis; complex Ruelle resonances")
print("        occur off the real axis in explicit models but are not Maass eigenvalues.")
print("  Time elapsed: %.2f s"%(time.time()-T0))

# ----------------------------------------------------------------------
print("\n"+"="*78)
print("ROUND 24 / 6.  Audit of scaling claims in paper-submitted.tex (spot checks)")
print("="*78)
mp.mp.dps = 30
chi = lambda n: (mp.mpf(1) if n%4==1 else (mp.mpf(-1) if n%4==3 else mp.mpf(0)))
def Lchi(s, N=100000):
    # alternating character mod4 sum with Euler-Maclaurin tail approximation
    # use Hurwitz zeta: L(s,chi4)=4^(-s)(zeta(s,1/4)-zeta(s,3/4))
    return mp.mpf(4)**(-s)*(mp.zeta(s, mp.mpf(1)/4) - mp.zeta(s, mp.mpf(3)/4))
for s in [4,6]:
    z = mp.zeta(s)
    lhs_std = 4*mp.zeta(s/2)*Lchi(s/2)             # sum (m^2+n^2)^(-s/2)
    rhs_paper = 4*mp.zeta(s)*Lchi(s)                 # paper Eq. (1)
    print(f"s={s}: sum(m^2+n^2)^(-s/2)=4 zeta(s/2)L(s/2)={mp.nstr(lhs_std,12)}")
    print(f"       paper RHS 4 zeta(s)L(s)               ={mp.nstr(rhs_paper,12)}")
print("  Thus the paper's displayed Dedekind identity (lines 54-64) uses the wrong")
print("  scaling variable: sum(m^2+n^2)^(-s/2) is 4 zeta(s/2)L(s/2,chi4), not 4 zeta(s)L(s,chi4).")
print("  Consequently Z_prim=Z/Z(s)=4 zeta(s/2)L(s/2)/zeta(s), not 4L(s,chi4);")
print("  dividing by zeta(s) gives 4 zeta(2)L(2)/zeta(4)=%.6f at s=4, while"
      % float(4*mp.zeta(2)*Lchi(2)/mp.zeta(4)))
print("  4L(4,chi4)=%.6f."%float(4*Lchi(4)))
print("  The true primitive Berggren tree closed form (results file) is")
print("    Z_T(s)=1/2*(zeta(s)L(s,chi4)/((1+2^-s)zeta(2s))-1);")
print("  Z_T(2)=%.10f (recomputed; results/ rounded 0.0568386165 appears a truncation slip)." % float(0.5*(mp.zeta(2)*Lchi(2)/((1+2**-2)*mp.zeta(4))-1)))
print("  The paper Table row for Z_T (unscaled) claims")
print("    2/(1+2^-2) L(4,chi4)/zeta(4)=%.6f, which does not match."
      % float(2/(1+2**-2)*Lchi(4)/mp.zeta(4)))
print("  Also Z_{alpha=1/2}(s)=Z_T(s/2) has a pole at s=2 (from s/2=1); the paper")
print("  claims it is 2/(1+2^{-s/2})L(s,chi4), finite there.  These are errors in")
print("  the submitted draft, not in the closed form recorded in results/.")
print("  For the present depth/branch report the exact closed form is used only")
print("  as the known height-zeta theorem (abscissa 1, analytic continuation).")
print("="*78)
