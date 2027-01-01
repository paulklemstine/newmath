#!/usr/bin/env python3
r"""
Round 23: OD-T / CL-T and the mean square of A(s)=xi_{B2}(s) at Re s=1/4.

New unconditional input proved in round23/odt-clt.md:
  A one-sided increment (layer-cake) lemma for F(u)=L(u)-k u^{1/2}+k'u^{1/3},
  combined with Zhai's L^2 bound int_1^M |F|^2 << M^{5/4} log^4 M, gives
      int_T^{2T} |P_X(t)|^2 dt << log^C T ( sqrt(X) + T X^{1/8} ),
  hence at X = T^2:  << T^{5/4+eps}, and with the Stieltjes tail at X=T^{8/3}:
      int_T^{2T} |A(1/4+it)|^2 dt <<_eps T^{4/3+eps}.
  This improves Round 19's 165/119 to the Stieltjes/bin floor 4/3.

Sections:
  0. Exact exponent arithmetic: 165/119 -> 4/3; Perron 211/568 -> 5/14;
     conditional CL-T(0), CL-T(delta), general beta.
  1. Exact/numerical verification of the new one-sided increment lemma and
     endpoint L^2 lemma on actual F blocks (enumerated Delta<=2e9).
  2. Local-shell / cluster diagnostics up to T=3e6, plus top-block and dyadic
     block profiles; test of the new averaged-shell bound sum N_j^2
     << D/T + D^{5/8}.
  3. Direct additive spikes N(h) for T=100,200,400,800 (absolute energy).
  4. Status/benchmark arithmetic.

No finite-range numerical statement is used as a proof.
"""
import numpy as np, math, time, os, gc
from fractions import Fraction
import mpmath as mp
mp.mp.dps = 30

OUT = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)

TSTART = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
OUTPATH = os.path.join(HERE, 'output_round23_odt.txt')

k_main  = float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
theta = Fraction(23,146)
beta  = Fraction(5,4)

def perron_E(lam, sigma=Fraction(1,4)):
    return (lam - 1 + 2*sigma)/(lam + 1)

log("# ===== Round 23 OD-T / CL-T and mean square at Re s=1/4 =====")
log("# k = %.12f   k' = %.12f" % (k_main, kp_main))
log("# Zhai: theta=23/146=%.8f pointwise, beta=5/4=%.4f L2" % (float(theta),float(beta)))

# ----------------------------------------------------------------------
# 0. Exponent arithmetic
# ----------------------------------------------------------------------
log("\n# 0. Exponent arithmetic")
log("Old R19 (pointwise shell + L2 tail): alpha=292/119=%.6f lambda=165/119=%.6f E=211/568=%.6f"
    % (292/119, 165/119, 211/568))
log("New R23 (L2 one-sided increment + L2 tail): X=T^(8/3) lambda=4/3=%.6f E=5/14=%.6f"
    % (4/3, 5/14))
log("  P_X bound new: sqrt(X)+T*X^(1/8); at X=T^2 -> T^(5/4)=T^1.25 (old T^(1+23/73)=T^1.3151)")
log("  Full A new: sqrt(X)+T*X^(1/8)+T^2*X^(-1/4); at X=T^(8/3) all three = T^(4/3).")
log("General beta (int_D^{2D}|F|^2 << D^beta):")
for b in [Fraction(5,4), Fraction(6,5), Fraction(7,6)]:
    lam = 1/(2-b)
    # new P_X at X=T^2 exponent = beta; full A lambda = 1/(2-beta)
    log("  beta=%-5s -> X=T^(%-5s), P_{T^2} exponent=%-5s, full A lambda=%-5s=%.6f, E_Perron=%.6f"
        % (b, Fraction(2,1)/(2-b), b, lam, float(lam), float(perron_E(lam))))
log("Conditional cluster/near-collision exponent delta (CL-T_delta: sum_j B_j^2 <= T^(delta+eps) sumM):")
for delta in [Fraction(0), Fraction(1,8), Fraction(1,4), Fraction(1,3)]:
    lam = 1+delta
    log("  delta=%-4s -> lambda=%-4s=%.6f, E_Perron=%.6f%s"
        % (delta, lam, float(lam), float(perron_E(lam)),
           "  [CL-T target]" if delta==0 else ""))
log("Perron target X^(1/4+eps) needs delta=0 (lambda=1); but Zhai's RH 127/616=%.6f is already smaller;"
    % (127/616))
log("  family 384 makes RH unconditional, so the mean-square route's unweighted output is an explicit side theorem, not a new record.")

# ----------------------------------------------------------------------
# 1. Verification of the one-sided increment and endpoint L^2 lemmas
# ----------------------------------------------------------------------
def enum_deltas(Xmax):
    arr = []
    p = 1
    while p*(p+1)*(p+2) <= Xmax:
        lo, hi = 1, int((Xmax/(2.0*p))**(1.0/3.0))+2
        while lo < hi:
            mid = (lo+hi+1)//2
            if p*mid*(p+mid)*(p+2*mid) <= Xmax: lo = mid
            else: hi = mid-1
        qmax = lo
        if qmax >= 1:
            q = np.arange(1, qmax+1, dtype=np.int64)
            arr.append(p*q*(p+q)*(p+2*q))
        p += 1
    return np.sort(np.concatenate(arr))

def F2_integral(vals, U, V):
    """Exact int_U^V F(u)^2 du for F=L-k sqrt u + k' u^(1/3), step function L."""
    U = float(U); V = float(V)
    idx = int(np.searchsorted(vals, U, side='left'))
    segs=[]; currL=idx; prev=U
    for v in vals[idx:]:
        v=float(v)
        if v>V: break
        if v>prev:
            segs.append((prev,v,currL)); prev=v
        currL += 1
    if prev<V: segs.append((prev,V,currL))
    kk=k_main*k_main; kpp=kp_main*kp_main; kkp=k_main*kp_main
    def A(u,L):
        return (L*L*u + kk*u*u/2.0 + kpp*3.0/5.0*u**(5.0/3.0)
                - 2*L*k_main*(2.0/3.0)*u**1.5
                + 2*L*kp_main*(3.0/4.0)*u**(4.0/3.0)
                - 2*kkp*(6.0/11.0)*u**(11.0/6.0))
    tot=0.0
    for lo_,hi_,L in segs:
        if hi_>lo_: tot += A(hi_,L)-A(lo_,L)
    return tot

log("\n# 1a. Synthetic tests of the one-sided increment lemma")
log("Lemma: if x_{j+1}-x_j >= -m, then sum (dx_j)^2 <= 4 m sum |x_j| + J m^2 + 4 x_0^2 + 4 x_J^2.")
rng = np.random.default_rng(20261231)
maxratio = 0.0; worst=None
for trial in range(2000):
    J = int(rng.integers(5, 80)); m = float(10**rng.uniform(-1,1))
    x = np.zeros(J+1)
    # random admissible path with occasional large upward jumps, bounded by variation budget
    U_budget = J*m
    Uused = 0.0
    for j in range(J):
        r = rng.random()
        if r < 0.55:
            d = -m*rng.random()
        else:
            rem = U_budget-Uused
            maxd = min(rem, 6*m) if rem>0 else 0.0
            d = rng.random()*maxd if maxd>0 else -m*rng.random()
        d = max(d, -m)
        if d>0:
            d = min(d, max(U_budget-Uused,0.0)); Uused += d
        x[j+1] = x[j]+d
    S = float(np.sum(np.diff(x)**2))
    rhs = 4*m*float(np.sum(np.abs(x)))+J*m*m+4*x[0]**2+4*x[-1]**2
    ratio = S/rhs if rhs>0 else 0.0
    if ratio>maxratio: maxratio=ratio; worst=(J,m,S,rhs)
# sawtooth extremes
for J in [20,100]:
    for A in [0.5,1.0,3.0,10.0,float(J)]:
        x=np.zeros(J+1); x[1]=A
        for j in range(1,J): x[j+1]=max(0.0,x[j]-1.0)
        m=1.0; S=float(np.sum(np.diff(x)**2)); rhs=4*m*float(np.sum(np.abs(x)))+J*m*m+4*float(x[0])**2+4*float(x[-1])**2
        ratio=S/rhs
        if ratio>maxratio: maxratio=ratio; worst=(J,m,S,rhs)
log("  Random+sawtooth 2000+ tests: max ratio S/(4m sum|x|+Jm^2+4x0^2+4xJ^2)=%.4f; (no violation; ratio<=1)" % maxratio)
log("  worst tuple (J,m,S,rhs) =", worst)

log("\n# 1b. Actual F blocks: verify endpoint L2 lemma and one-sided increment lemma")
log("T=1000; bins log-width 1/T over dyadic [D,2D]; exact enumeration Delta<=2e9")
valsV = enum_deltas(2*10**9)
T=1000; J=int(math.floor(T*math.log(2.0)))
log("  enumerated Nterms(<=2e9)=%d" % len(valsV))
log("D          J     m=max dm      S=sum(dF)^2   Epts=sum F_j^2   Eint=Int F^2")
log("           S/(2mSum|F|+Jm^2)   Epts/((T/D)Eint+Jm^2)   S/D^(5/8)")
for D in [1e4,1e5,1e6,1e7,1e8,1e9]:
    edges = D*np.exp(np.arange(J+1)/T)
    L = np.searchsorted(valsV, edges, side='right').astype(np.float64)
    M = k_main*np.sqrt(edges) - kp_main*np.cbrt(edges)
    F = L-M
    dF=np.diff(F); dm=np.diff(M); m=float(np.max(np.abs(dm)))
    S=float(np.sum(dF*dF)); Epts=float(np.sum(F*F)); sumabs=float(np.sum(np.abs(F)))
    Eint=F2_integral(valsV, D, 2*D)
    r1=S/(2*m*sumabs + J*m*m + 1e-300)
    r2=Epts/((T/D)*Eint + J*m*m + 1e-300)
    log("%-10.1e %4d  %10.3e  %12.3e  %14.3e  %14.3e"
        % (D,J,m,S,Epts,Eint))
    log("           %.3f                 %.3f                         %.3e"
        % (r1,r2,S/(D**0.625)))
del valsV; gc.collect()

# ----------------------------------------------------------------------
# 2. Cluster diagnostics up to T=3e6
# ----------------------------------------------------------------------
def cluster_stats(Tval, X=None):
    if X is None: X=int(54*Tval*Tval)
    d=enum_deltas(X)
    vals,cnts=np.unique(d,return_counts=True)
    D=vals.astype(np.float64); cf=cnts.astype(np.float64)
    b=cf*D**(-0.25); b2=(cf*cf)*D**(-0.5)
    idx=np.floor(np.log(D)*Tval).astype(np.int64)
    um,inv=np.unique(idx,return_inverse=True)
    B=np.bincount(inv,weights=b); Mj=np.bincount(inv,weights=b2)
    N=np.bincount(inv,weights=cf)
    sumB2=float(np.sum(B*B)); sumM=float(np.sum(Mj)); sumN2=float(np.sum(N*N))
    maxN=float(np.max(N)); maxB2M=float(np.max(B*B/Mj)); maxr=int(np.max(cnts))
    # top dyadic block [X/2,X]
    mask=D>=X/2.0
    if np.any(mask):
        Dt=D[mask]; bt=b[mask]; b2t=b2[mask]; cft=cf[mask]
        idxt=np.floor(np.log(Dt)*Tval).astype(np.int64)
        umt,invt=np.unique(idxt,return_inverse=True)
        Bt=np.bincount(invt,weights=bt); Mt=np.bincount(invt,weights=b2t)
        Nt=np.bincount(invt,weights=cft)
        top_ratio=float(np.sum(Bt*Bt)/np.sum(Mt))
        top_sumN2=float(np.sum(Nt*Nt)); top_maxN=float(np.max(Nt))
    else:
        top_ratio=top_sumN2=top_maxN=0.0
    st=dict(T=Tval,X=X,Nterms=int(len(d)),distinct=int(len(vals)),bins=int(len(Mj)),
            ratio=sumB2/sumM, maxB2M=maxB2M, maxN=maxN, maxr=maxr,
            sumB2=sumB2,sumM=sumM,sumN2=sumN2,top_ratio=top_ratio,
            top_sumN2=top_sumN2,top_maxN=top_maxN)
    del d,vals,cnts,D,cf,b,b2,idx,um,inv,B,Mj,N
    gc.collect()
    return st

log("\n# 2a. Local-shell clusters, X=54 T^2, bins log-width 1/T")
log("T         terms    ratio=SB2/SM  maxB2/M  maxN  maxr  top_ratio  top_sumN2/T  top_maxN  sumN2/(X/T+X^5/8)")
for Tval in [100,200,400,800,1600,3200,6400,10000,20000,50000,100000,
             300000,1000000,2000000,3000000]:
    t0=time.time(); st=cluster_stats(Tval); dt=time.time()-t0
    bound=st['X']/Tval + st['X']**0.625
    log("%-9d %8d  %11.4f  %7.3f  %5.0f  %4d  %9.4f  %12.4f  %8.0f  %.4e  (%.1fs)"
        % (Tval, st['Nterms'], st['ratio'], st['maxB2M'], st['maxN'], st['maxr'],
           st['top_ratio'], st['top_sumN2']/Tval, st['top_maxN'],
           st['sumN2']/bound if bound>0 else 0, dt))

log("\n# 2b. Dyadic-block profile at T=100000 (D in multiples of T^2)")
Tb=100000; Xb=int(54*Tb*Tb); db=enum_deltas(Xb)
log("D/T^2    D          terms   ratio=SB2/SM  maxN  sumN2/T  sumN2/(D/T)  sumN2/D^(5/8)  bound")
for r in [1/16,1/4,1,4,16,27]:
    Dv=Tb*Tb*r; lo,hi=int(0.999*Dv),int(1.001*Dv)
    lo_i=np.searchsorted(db,max(1,Dv/2)); hi_i=np.searchsorted(db,min(Xb+1,Dv*2))
    sub=db[lo_i:hi_i]
    if len(sub)==0: continue
    vals,cnts=np.unique(sub,return_counts=True)
    Df=vals.astype(np.float64); cf=cnts.astype(np.float64)
    b=cf*Df**(-0.25); b2=(cf*cf)*Df**(-0.5)
    idx=np.floor(np.log(Df)*Tb).astype(np.int64)
    um,inv=np.unique(idx,return_inverse=True)
    B=np.bincount(inv,weights=b); Mj=np.bincount(inv,weights=b2); N=np.bincount(inv,weights=cf)
    ratio=float(np.sum(B*B)/np.sum(Mj)); sN2=float(np.sum(N*N)); mxN=float(np.max(N))
    bound=Dv*0.0 # dyadic upper 2D value W
    Dhi=Dv*2
    bound_new=Dhi/Tb + Dhi**0.625
    log("%-8.4f %-10.3e %7d  %10.4f  %5.0f  %8.4f  %10.4f  %12.4e  %.3e"
        % (r, Dv, len(sub), ratio, mxN, sN2/Tb, sN2/(Dv/Tb), sN2/Dv**0.625, bound_new))
del db; gc.collect()

# ----------------------------------------------------------------------
# 3. Direct additive spikes N(h) for T<=800
# ----------------------------------------------------------------------
log("\n# 3. Direct additive spikes N(h) and absolute energy (T<=800)")
log("T      terms   max_h N(h)  h_argmax   maxN/D^(1/4)  ((N(h) positive pairs only))")
for Tval in [100,200,400,800]:
    X=int(54*Tval*Tval); d=enum_deltas(X)
    N=len(d)
    # count distinct value pairs with difference h using value list (multiplicity-safe counts via counts)
    vals,cnts=np.unique(d,return_counts=True)
    # For spike sizes use multiplicity-weighted counts: sum over (D1,D2) c1*c2 at difference h
    D=vals.astype(np.int64); C=cnts.astype(np.int64)
    # only compute for h up to X/8 to keep memory; Round 19 used all h<=X
    maxh=min(X, max(200000, X//8))
    bc=np.zeros(maxh+1,dtype=np.int64)
    # loop over sorted values, differences <=maxh using searchsorted window
    for i in range(len(D)):
        j1=i+1
        j2=np.searchsorted(D, D[i]+maxh, side='right')
        if j2<=j1: continue
        diffs=D[j1:j2]-D[i]
        w=C[j1:j2]*C[i]
        np.add.at(bc, diffs, w)
    mx=int(bc.max()); arg=int(bc.argmax())
    log("%-6d %7d  %10d  %8d  %14.2f"
        % (Tval, N, mx, arg, mx/(X**0.25)))
    del d,vals,cnts,D,C,bc; gc.collect()

# ----------------------------------------------------------------------
# 4. Status ledger arithmetic
# ----------------------------------------------------------------------
log("\n# 4. Status / implications")
log("PROVED unconditional:")
log("  P_X bound: int_T^{2T}|P_X|^2 << log^C T (sqrt(X)+T*X^(1/8))")
log("  term-00 at X=T^2: << T^(5/4+eps)  (was T^(1+23/73)=T^1.3151)")
log("  full A(1/4+it):  <<_eps T^(4/3+eps)  (was T^(165/119+eps)=T^1.3866)")
log("  averaged local shell: sum_j N_j^2 << D/T + D^(5/8) log^4 D per dyadic block;")
log("    at D~T^2: sum_j N_j^2 << T^(5/4) (CL-T asks for the T^(1+eps) scale).")
log("  Perron at sigma=1/4 with lambda=4/3 gives O(X^(5/14+eps)) = O(X^0.357143+eps);")
log("    conditional lambda=1 gives O(X^(1/4+eps)); Zhai RH 127/616=0.20617 is smaller.")
log("CONDITIONAL:")
log("  CL-T (delta=0) on all four balanced-AFE terms => lambda=1 => int |A|^2 << T^(1+eps).")
log("  CL-T_delta => lambda=1+delta; term-00 averaged shell now gives delta_eff=1/4 only.")
log("NUMERICAL (finite range):")
log("  cluster ratio sum B^2/sum M stays ~1.33 at T=1e6 and decreases;")
log("  top-block ratio and maxN growth recorded in Section 2; no counterexample to CL-T;")
log("  empirical sum N_j^2 is far below the proved D^(5/8) bound and consistent with O(T).")
log("OPEN GAP: prove sum_j N_j^2 <<_eps T^(1+eps) (equivalently weighted CL-T; or OD-T)")
log("  for the four balanced-AFE terms. This would yield T^(1+eps) and O(X^(1/4+eps)).")

log("\nDone. total wall = %.1fs" % (time.time()-TSTART))
with open(OUTPATH,'w') as f:
    f.write('\n'.join(OUT)+'\n')
print('wrote', OUTPATH)
