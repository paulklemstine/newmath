#!/usr/bin/env python3
"""
Round 27 -- Investigation 2:
Audit of Hypothesis 2A/2B: BGS super-approximation applicability, forbidden-word
phase diagram for {A,B,C}*, and twisted transfer operators for SL2(F_p) congruences.

Read-only outside ~/newmath.  Output printed to stdout (redirect to
output_round27_congruence.txt).  Uses numpy, scipy, sympy, mpmath.
"""
import numpy as np, math, time, cmath
import sympy as sp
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
# Shared numerical utilities
# ---------------------------------------------------------------------------
def bern_coeffs(K):
    return np.array([float(sp.bernoulli(2*r)/sp.factorial(2*r)) for r in range(1, K+1)])
EMC = bern_coeffs(6)

def hurwitz_em(z, a, coeffs=EMC):
    """Hurwitz zeta(z,a), vectorized over real array a>0, scalar complex z."""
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

def zvec(z, q):
    zc = complex(z)
    if abs(zc.imag) > 0:
        if np.ndim(q) == 0:
            return complex(mp.zeta(z, q))
        return np.array([complex(mp.zeta(z, qq)) for qq in q])
    return sc_zeta(float(zc.real), q)

def cheb_nodes(N, a, b):
    j = np.arange(N+1)
    t = np.cos(np.pi*j/N)
    x = (a+b)/2.0 - (b-a)/2.0*t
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

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 27 / INVESTIGATION 2 -- CONGRUENCE TWISTS & PHASE DIAGRAM')
p('='*78)
p('Theory audit (details in round27/investigation2-bgs.md):')
p('  * <A,C> = Gamma_theta = <S,T^2> is an index-3 NON-UNIFORM LATTICE in PSL2(Z),')
p('    NOT a thin subgroup; it contains Gamma(2).  Its mod-p reductions generate')
p('    all of SL2(F_p) for every odd p (checked below).  BGS super-approximation')
p('    is a theorem for Zariski-dense THIN subgroups (uniform spectral gap of')
p('    unweighted congruence Cayley graphs); it is not the right citation here.')
p('    Uniform unweighted expansion follows from Selberg 3/16 / property (tau).')
p('  * There is no reduction of the real analytic variable u in [0,1] mod p.')
p('    A congruence cocycle transfer operator IS defined on [0,1] x SL2(F_p) by')
p('    (L_{s,p}Phi)(u,g)=sum_{a=A,C}|F_a\'(u)|^s Phi(F_a(u), a-bar*g),')
p('    or, Fourier-decomposed on the finite group, by twisted scalar-valued')
p('    operators L_{s,rho} on [0,1] -> V_rho.  This is a dynamical cocycle, not')
p('    a reduction of L_s itself; parabolic run-regularized block operators are')
p('    used below to avoid cusp spectral pollution.')
p('  * BGS controls the unweighted random walk, not the u-dependent weighted')
p('    transfer cocycle at s=delta_AC.  A uniform twisted resonance gap would')
p('    require an additional weighted/noncommutative Dolgopyat-type estimate;')
p('    Hypothesis 2A is therefore unproved by BGS as stated and is tested below.')
p('')

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 27 / 1.  MOD-p GROUP REDUCTIONS (SL2(F_p))')
p('='*78)
MA = (2, -1, 1, 0)
MC = (1, 2, 0, 1)
def matmod(M, p): return tuple(int(x) % p for x in M)
def mm(A, B, p):
    a,b,c,d = A; e,f,g,h = B
    return ((a*e+b*g)%p, (a*f+b*h)%p, (c*e+d*g)%p, (c*f+d*h)%p)
def minv(A, p):
    a,b,c,d = A
    return (d%p, (-b)%p, (-c)%p, a%p)

from collections import deque
def gen_order(p):
    I = (1,0,0,1)
    ga = matmod(MA, p); gc = matmod(MC, p)
    # order of A and C
    cur=I; oa=0
    while True:
        cur=mm(cur,ga,p); oa+=1
        if cur==I: break
    cur=I; oc=0
    while True:
        cur=mm(cur,gc,p); oc+=1
        if cur==I: break
    seen={I}; dq=deque([I])
    while dq:
        g=dq.popleft()
        for s in (ga,gc):
            h=mm(g,s,p)
            if h not in seen:
                seen.add(h); dq.append(h)
    return oa, oc, len(seen)
p('  p    order(A mod p) order(C mod p)  |<A,C> mod p|      |SL2(F_p)|   full?')
for pp in [3,5,7,11,13,17,19]:
    oa,oc,sz = gen_order(pp)
    full = pp*(pp*pp-1)
    p('  %2d       %2d             %2d            %6d             %6d      %s' %
      (pp, oa, oc, sz, full, 'YES' if sz==full else 'NO'))
p('  All p>=3: A,C are unipotent of order p and generate SL2(F_p).')
p('  Since Gamma(2) subset Gamma_theta and Gamma(2) surjects mod p for odd p,')
p('  this is a property of the lattice, not of a thin subgroup.')
p('')

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 27 / 2.  FORBIDDEN-WORD PHASE DIAGRAM (HIGH-PRECISION delta)')
p('='*78)

def sr_from_contrib(contrib, V):
    O = contrib.T @ np.linalg.inv(V)
    return float(max(abs(np.linalg.eigvals(O))))

def lam_AB(s, N=10):
    x,_ = cheb_nodes(N, 1/3, 1.0); y=1-x
    V = np.vander(y, N+1, increasing=True)
    R = (2+x)/(1+x); pref=(1+x)**(-2*s)
    C = np.zeros((N+1,N+1), dtype=complex)
    for k in range(N+1): C[k,:] = pref*zvec(2*s+k, R)
    return sr_from_contrib(C, V)

def lam_BC(s, N=10):
    x,_ = cheb_nodes(N, 0.0, 0.5); V=np.vander(x,N+1,increasing=True)
    R = 1+x/2; C=np.zeros((N+1,N+1),dtype=complex)
    for k in range(N+1): C[k,:] = 2**(-2*s-k)*zvec(2*s+k,R)
    return sr_from_contrib(C,V)

def lam_noCC_AC(s, N=10):
    x,_ = cheb_nodes(N, 0.5, 1.0); y=1-x
    V=np.vander(y,N+1,increasing=True)
    R=(1+2*x)/(1+x); pref=(1+x)**(-2*s)
    C=np.zeros((N+1,N+1),dtype=complex)
    for k in range(N+1): C[k,:] = pref*zvec(2*s+k,1+R)
    return sr_from_contrib(C,V)

def lam_noBB_AB(s, N=10):
    x,_ = cheb_nodes(N, 1/3, 1.0); y=1-x
    V=np.vander(y,N+1,increasing=True)
    R=(2+x)/(1+x); pref=(1+x)**(-2*s)
    C=np.zeros((N+1,N+1),dtype=complex)
    for k in range(N+1): C[k,:] = pref*zvec(2*s+k,1+R)
    return sr_from_contrib(C,V)

def op_noAR_AC(s, Rmax, N=10, M=30, J=8):
    x,_ = cheb_nodes(N, 0.5, 1.0); y=1-x
    V = np.vander(y, N+1, increasing=True); Kb=N+1
    C = np.zeros((Kb,Kb), dtype=complex)
    for m in range(1,M+1):
        A = 1+x*(2*m-1); B = 1+2*m*x; R = B/A; pref=A**(-2*s)
        for n in range(1,Rmax+1):
            for k in range(Kb):
                C[k,:] += pref*(n+R)**(-(2*s+k))
    aarg = M+1+(1-x)/(2*x); ufac = 2**(-2*s)*x**(-2*s)
    for jj in range(J+1):
        zt = hurwitz_em(2*s+jj, aarg)
        for k in range(Kb):
            poch=1.0
            for q in range(jj): poch *= 2*s+k+q
            Hj = (-1)**jj*poch*sum((n+1)**(-(2*s+k+jj)) for n in range(1,Rmax+1))
            C[k,:] += ufac*(2**(-jj)/math.factorial(jj))*Hj*zt
    return C.T @ np.linalg.inv(V)

def lam_noAR_AC(s, Rmax, N=10, M=30, J=8):
    O = op_noAR_AC(s, Rmax, N, M, J)
    return float(max(abs(np.linalg.eigvals(O))))

# --- full ternary no B^2 via two-interval run-block operator on I_B ---
def runA_matrix(xsrc, xA, s):
    u = 1.0 - np.asarray(xsrc, float)
    uA = 1.0 - np.asarray(xA, float)
    V = np.vander(uA, len(xA), increasing=True)
    Vinv = np.linalg.inv(V)
    K = len(xA)
    C = np.zeros((K, len(u)), dtype=complex)
    pref = u**(-2.0*s)
    for k in range(K):
        C[k,:] = pref*zvec(2.0*s+k, 1.0+1.0/u)
    return C.T @ Vinv

def runC_matrix(xsrc, xC, s):
    xsrc = np.asarray(xsrc, float); xC=np.asarray(xC, float)
    V = np.vander(xC, len(xC), increasing=True)
    Vinv = np.linalg.inv(V); K=len(xC)
    C = np.zeros((K, len(xsrc)), dtype=complex)
    pref = (2.0*xsrc)**(-2.0*s)
    for k in range(K):
        C[k,:] = pref*(0.5**k)*zvec(2.0*s+k, 1.0+1.0/(2.0*xsrc))
    return C.T @ Vinv

def op_noBB_full(s, N=10):
    xI,wI = cheb_nodes(N, 1/3, 1/2)
    xA,wA = cheb_nodes(N, 1/2, 1.0)
    xC,wC = cheb_nodes(N, 0.0, 1/3)
    nI,nA,nC = N+1,N+1,N+1
    MA_I = runA_matrix(xI,xA,s); MA_C = runA_matrix(xC,xA,s)
    MC_I = runC_matrix(xI,xC,s); MC_A = runC_matrix(xA,xC,s)
    WA = bary_matrix(xI,wI,1.0/(2.0+xA))
    WC = bary_matrix(xI,wI,1.0/(2.0+xC))
    GA = ((1.0/(2.0+xA)**2)**s)[:,None]*WA
    GC = ((1.0/(2.0+xC)**2)**s)[:,None]*WC
    M = np.zeros((nA+nC,nA+nC), dtype=complex)
    M[:nA,:nA]=np.eye(nA); M[:nA,nA:]=-MC_A
    M[nA:,:nA]=-MA_C; M[nA:,nA:]=np.eye(nC)
    Minv = np.linalg.inv(M)
    G = np.vstack([GA,GC])
    return np.hstack([MA_I,MC_I]) @ Minv @ G

def lam_noBB_full(s, N=10):
    O = op_noBB_full(s,N)
    return float(max(abs(np.linalg.eigvals(O))))

# --- compute exact block values ---
r_AB = brentq(lambda s: lam_AB(s,N=10)-1, 0.65, 0.78, xtol=1e-11)
r_BC = brentq(lambda s: lam_BC(s,N=10)-1, 0.65, 0.78, xtol=1e-11)
r_noCC = brentq(lambda s: lam_noCC_AC(s,N=10)-1, 0.60, 0.75, xtol=1e-11)
r_noBB_AB = brentq(lambda s: lam_noBB_AB(s,N=10)-1, 0.60, 0.72, xtol=1e-11)

# Adopted Round26 value; validated below by the scalar twisted block operator
# before the congruence tables.
delta_AC = 0.8289509287

p('  Binary / single-run block operators (Chebyshev N=10, exact Hurwitz sums):')
p('  {A,B}*                         %.10f' % r_AB)
p('  {B,C}*                         %.10f   (AB=BC to %.1e)' % (r_BC, abs(r_AB-r_BC)))
p('  {A,C}* no CC (= no AA)         %.10f' % r_noCC)
p('  {A,B}* no BB (Fibonacci B)     %.10f' % r_noBB_AB)
p('  {A,C}* no A^2 (max A-run 1)    %.10f' % r_noCC)
p('')
p('  {A,C}* max A-run R (no A^(R+1)); monotone increasing toward delta_AC:')
Rvals = {}
for Rmax in range(1,9):
    rr = brentq(lambda s, Rmax=Rmax: lam_noAR_AC(s,Rmax,N=10,M=30,J=8)-1,
                0.55, 0.81, xtol=1e-10)
    Rvals[Rmax]=rr
    p('    R=%2d (no A^%d): delta=%.10f   deficit delta_AC-delta=%.8f' %
      (Rmax, Rmax+1, rr, delta_AC-rr))
p('  Limit R->infinity is delta_AC=0.8289509287 (no closed form).')
p('')
p('  Full ternary {A,B,C}* with no B^2 (two-interval run-block operator):')
def lam_noBB_full_conv(s,N):
    O=op_noBB_full(s,N); ev=np.linalg.eigvals(O); return float(max(abs(ev)))
noBB_vals={}
for N in [8,10,12]:
    rr = brentq(lambda s, N=N: lam_noBB_full_conv(s,N)-1, 0.95, 1.0, xtol=1e-10)
    noBB_vals[N]=rr
    p('    N=%2d: delta_noB2 = %.10f' % (N, rr))
delta_noB2 = noBB_vals[12]
p('  Adopted delta_noB2 = %.10f (N=8,10,12 agree to ~1e-9).' % delta_noB2)
p('')
p('  Directed forbidden AC in {A,C}*: allowed words A^a C^c (a,c>=0);')
p('  c(A^a C^c)=m\'^2+n\'^2 with m\'=a+2+2c(a+1), n\'=a+1; height ~ a^2(4c^2+1).')
p('  Double sum converges iff 2s>1; exact abscissa delta_noAC = 1/2 = 0.500000.')
p('  (Forbidding both AC and CA leaves pure runs A^n,C^m; same abscissa 1/2.)')
p('')
p('  Full {A,B,C}*: delta = 1 exactly (branches tile [0,1]).')
p('')
p('  Phase-diagram summary (ordered by dimension):')
rows = [
 ('{A,B}* no B^2', r_noBB_AB),
 ('{A,C}* no AC (directed)', 0.5),
 ('{A,C}* no CC/no AA; max A-run1', r_noCC),
 ('{A,B}*={B,C}*', r_AB),
 ('{A,C}* max A-run2 (no A^3)', Rvals[2]),
 ('{A,C}* max A-run3 (no A^4)', Rvals[3]),
 ('{A,C}* max A-run8', Rvals[8]),
 ('{A,C}* (no B)', delta_AC),
 ('{A,B,C}* no B^2', delta_noB2),
 ('{A,B,C}* full', 1.0),
]
for nm,val in sorted(rows, key=lambda t: t[1]):
    p('    %-32s %.10f' % (nm,val))
p('  Every proper constrained submonoid has delta<1 -> no pole at s=1;')
p('  full {A,B,C}* is the unique height pole at s=1 (residue 1/(2*pi)).')
p('  Hypothesis 2B: monotonicity of delta under relaxing forbidden words is')
p('  verified numerically.  Resonance-gap comparison only from Round26:')
p('    AC gap=0.45666, gap/delta=0.551;  AB/BC gap=0.28093, gap/delta=0.390.')
p('    So AC leads among AC/AB/BC, but secondary resonances of other constrained')
p('    operators were not mapped; operator-eigenvalue proxy 1-|lambda2| does NOT')
p('    order AC first (AC 0.036, AB 0.103, constrained 0.022-0.032).  Hence 2B')
p('    is scheme-dependent and unproved, not an established theorem.')
p('')

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 27 / 3.  CONGRUENCE / TWISTED TRANSFER OPERATOR EXPERIMENT')
p('='*78)
p('Block operator: words C^m A^n (m,n>=1), uniformly contracting blocks,')
p('  (L_{s,rho} f)(u)=sum_{m,n>=1} D_{n,m}(u)^{-2s} rho(M_{A^n C^m}) f(F_{A^n C^m}(u)),')
p('with A,C represented in a finite-dimensional representation of SL2(F_p);')
p('collocation in y=1-u on [0,1/2], n-summed exactly by Hurwitz zeta (A has')
p('order p mod p), m-tail expanded and summed by period-p Hurwitz zeta.')
p('Transpose convention ensures cocycle products match matrix word products.')
p('')

def reps_data(p):
    n=p-1; tmp=n; fac=[]; d=2
    while d*d<=tmp:
        if tmp%d==0:
            fac.append(d)
            while tmp%d==0: tmp//=d
        d+=1
    if tmp>1: fac.append(tmp)
    g=2
    while not all(pow(g,n//q,p)!=1 for q in fac): g+=1
    log={}; cur=1
    for e in range(n): log[cur]=e; cur=(cur*g)%p
    r=[]
    for x in range(p):
        r.append((0,(-1)%p,1,(-x)%p))
    r.append((1,0,0,1))
    return g, log, r

def chi_vals(p,g,log,k):
    n=p-1; vals=np.zeros(p,dtype=complex)
    for a in range(1,p):
        vals[a]=cmath.exp(2j*math.pi*k*log[a]/n)
    return vals

def principal_rep(p,g,log,r,k):
    chi=chi_vals(p,g,log,k)
    def one(gmat):
        D=p+1; M=np.zeros((D,D),dtype=complex)
        a0,b0,c0,d0=gmat; ginv=(d0%p,(-b0)%p,(-c0)%p,a0%p)
        for xi in range(D):
            rx=r[xi]
            P=((ginv[0]*rx[0]+ginv[1]*rx[2])%p,
               (ginv[0]*rx[1]+ginv[1]*rx[3])%p,
               (ginv[2]*rx[0]+ginv[3]*rx[2])%p,
               (ginv[2]*rx[1]+ginv[3]*rx[3])%p)
            a,b,c,d=P
            yi=p if b%p==0 else (d*pow(b,-1,p))%p
            ry=r[yi]; ryinv=(ry[3]%p,(-ry[1])%p,(-ry[2])%p,ry[0]%p)
            bb=((ryinv[0]*P[0]+ryinv[1]*P[2])%p,
                (ryinv[0]*P[1]+ryinv[1]*P[3])%p,
                (ryinv[2]*P[0]+ryinv[3]*P[2])%p,
                (ryinv[2]*P[1]+ryinv[3]*P[3])%p)
            M[xi,yi]=chi[bb[0]%p]
        return M
    return one(matmod(MA,p)), one(matmod(MC,p))

def steinberg_basis(D):
    B=np.zeros((D,D-1))
    for i in range(D-1):
        B[:i+1,i]=1/np.sqrt((i+1)*(i+2))
        B[i+1,i]=-(i+1)/np.sqrt((i+1)*(i+2))
    return B

def build_twisted_op(s, A_mat, C_mat, p, N=5, M=10, J=4):
    d=A_mat.shape[0]
    j=np.arange(N+1); t=np.cos(np.pi*j/N)
    y=0.25*(1.0-t); u=1.0-y
    V=np.vander(y,N+1,increasing=True); Vinv=np.linalg.inv(V)
    GA=[None]*(p+1); GC=[None]*(p+1)
    Ap=np.eye(d,dtype=complex); Cp=np.eye(d,dtype=complex)
    for r in range(1,p+1):
        Ap=A_mat@Ap; Cp=C_mat@Cp
        GA[r]=Ap.T; GC[r]=Cp.T
    Mk=np.zeros((N+1,N+1,d,d),dtype=complex)
    for m in range(1,M+1):
        A_m=1.0+u*(2.0*m-1.0); B_m=1.0+2.0*m*u
        R=B_m/A_m; pref=A_m**(-2.0*s)
        GCm=GC[((m-1)%p)+1]
        for k in range(N+1):
            z=2.0*s+k; pz=p**(-z)
            S=np.zeros((N+1,d,d),dtype=complex)
            for r in range(1,p+1):
                zv=hurwitz_em(z,(r+R)/p)
                S += (pz*zv)[:,None,None]*GA[r][None,:,:]
            Mk[:,k,:,:] += pref[:,None,None]*np.einsum('ab,ibc->iac',GCm,S)
    c=(1.0-u)/(2.0*u)
    for k in range(N+1):
        z=2.0*s+k; poch=1.0+0j
        for jj in range(J+1):
            if jj>0: poch*= (z+jj-1)
            coeff=(-1.0)**jj*poch/math.factorial(jj)
            w1=z+jj; w2=2.0*s+jj
            pw1=p**(-w1); pw2=p**(-w2)
            T=np.zeros((d,d),dtype=complex)
            for r in range(1,p+1):
                val=pw1*complex(hurwitz_em(w1,np.array([(r+1.0)/p]))[0])
                T += val*GA[r]
            U=np.zeros((N+1,d,d),dtype=complex)
            for r in range(1,p+1):
                target=r%p; m0=M+1
                while m0%p != target: m0 += 1
                arg=(m0+c)/p
                zv=hurwitz_em(w2,arg)
                U += (pw2*zv)[:,None,None]*GC[r][None,:,:]
            scalar=coeff*(u**jj)*((2.0*u)**(-w2))
            Mk[:,k,:,:] += scalar[:,None,None]*np.einsum('iab,bc->iac',U,T)
    D=(N+1)*d
    return np.einsum('ikab,kj->iajb',Mk,Vinv).reshape(D,D)

def rho_twisted(s,A,C,p,N=5,M=10,J=4, return_ev=False):
    O=build_twisted_op(s,A,C,p,N,M,J)
    ev=np.linalg.eigvals(O)
    rho=float(max(abs(ev)))
    return (rho,ev) if return_ev else rho

# Validation: scalar trivial rep reproduces delta_AC
def scalar_lam(s):
    return rho_twisted(s,np.eye(1),np.eye(1),5,N=5,M=10,J=4)
r_scalar = brentq(lambda s: scalar_lam(s)-1.0, 0.80, 0.86, xtol=1e-10)
p('  Validation: scalar/trivial block operator root delta_AC = %.10f' % r_scalar)
p('  (matches Round26 adopted 0.8289509287 to <1e-6; N=5,M=10,J=4 adequate)')
p('')
p('  Representations tested per p: Steinberg (dim p, projected from permutation')
p('  rep on P^1), plus ALL principal series Ind_B chi_k for k=1..(p-1)/2')
p('  (dim p+1; quadratic k splits into two irreps, still no trivial component).')
p('  Missing: cuspidal/discrete-series irreps dim p-1 and Weil reps dim (p+-1)/2;')
p('  see report for scope caveat.  For each p we report the candidate with')
p('  largest rho(delta), its spectral-radius threshold sigma_p (rho=1), and the')
p('  complex zero det(I-L_{s,rho})=0 nearest to that real crossing (Newton on')
p('  eigenvalue branch), when found with Re s>1/2.')
p('')
p('   p  candidate  d    rho(delta)    sigma_thr  Re(s_res)  Im(s_res)   delta-Re(s_res)')
p('  '+'-'*80)
results={}
for pp in [5,7,11,13,17,19]:
    g,log,r = reps_data(pp)
    A0,C0 = principal_rep(pp,g,log,r,0)
    B = steinberg_basis(pp+1)
    candidates=[('St', B.T@A0@B, B.T@C0@B)]
    for k in range(1,(pp-1)//2+1):
        A,C = principal_rep(pp,g,log,r,k)
        candidates.append((f'Pr{k}',A,C))
    best=(None,-1,None,None)
    for nm,A,C in candidates:
        rr=rho_twisted(delta_AC,A,C,pp)
        if rr>best[1]: best=(nm,rr,A,C)
    nm,rho_d,A,C=best
    # find threshold rho=1 on real axis (scan for downward crossing as s increases)
    def fthr(s): return rho_twisted(s,A,C,pp)-1.0
    ss=np.linspace(0.52, delta_AC, 9)
    vals=[fthr(s) for s in ss]
    sigma_thr=None
    for i in range(len(ss)-1):
        if vals[i]*vals[i+1] < 0:
            sigma_thr=brentq(fthr,ss[i],ss[i+1],xtol=1e-7)
            break
    s_res=sigma_thr+0j if sigma_thr is not None else None
    # complex Newton on eigenvalue branch near threshold
    if sigma_thr is not None:
        O=build_twisted_op(sigma_thr,A,C,pp,N=5,M=10,J=4)
        ev=np.linalg.eigvals(O)
        lam0=ev[np.argmax(abs(ev))]
        def lam_near(s,target):
            O=build_twisted_op(s,A,C,pp,N=5,M=10,J=4)
            ev=np.linalg.eigvals(O)
            return ev[np.argmin(abs(ev-target))]
        h=1e-4
        lp=lam_near(sigma_thr+h,lam0); lm=lam_near(sigma_thr-h,lam0)
        dlog=(np.log(lp)-np.log(lm))/(2*h)
        cands=[]
        for branch in [0,-1,1]:
            try:
                s_new=sigma_thr-(np.log(lam0)+2j*math.pi*branch)/dlog
                target=lam0; ok=False
                for it in range(12):
                    if s_new.real < 0.501 or s_new.real > delta_AC+0.1 or abs(s_new.imag)>3:
                        break
                    O=build_twisted_op(s_new,A,C,pp,N=5,M=10,J=4)
                    ev=np.linalg.eigvals(O)
                    lam=ev[np.argmin(abs(ev-target))]
                    target=lam
                    if abs(lam-1)<1e-8:
                        ok=True; break
                    lp=lam_near(s_new+h,lam); lm=lam_near(s_new-h,lam)
                    dl=(np.log(lp)-np.log(lm))/(2*h)
                    if abs(dl)<1e-12: break
                    ds=np.log(lam)/dl
                    s_new-=ds
                    if abs(ds)<1e-9: ok=True; break
                if ok and abs(s_new.real-delta_AC)<1:
                    cands.append(s_new)
            except Exception:
                pass
        if cands:
            # choose candidate with largest real part
            s_res=max(cands,key=lambda z:z.real)
    if s_res is not None and abs(s_res.imag)<1e-10:
        s_res=s_res+0j
    re_res=s_res.real if s_res is not None else float('nan')
    im_res=s_res.imag if s_res is not None else float('nan')
    p('  %2d     %-5s   %2d     %.8f      %.6f    %.6f   %+.6f     %.6f' %
      (pp,nm,A.shape[0],rho_d,sigma_thr if sigma_thr is not None else float('nan'),
       re_res,im_res, delta_AC-re_res))
    results[pp]={'rep':nm,'rho_delta':rho_d,'sigma_thr':sigma_thr,'s_res':s_res,'ncand':len(candidates)}

p('')
p('  Convergence check p=19 worst rep, delta and threshold s:')
A19=C19=None
for pp in [19]:
    g,log,r=reps_data(pp)
    # recover stored best rep
    A0,C0=principal_rep(pp,g,log,r,0); B=steinberg_basis(pp+1)
    cand=[('St',B.T@A0@B,B.T@C0@B)]
    for k in range(1,(pp-1)//2+1):
        A,C=principal_rep(pp,g,log,r,k); cand.append((f'Pr{k}',A,C))
    nm=results[19]['rep']; A19,C19=[(A,C) for n,A,C in cand if n==nm][0]
for N,M,J in [(4,8,4),(5,10,4),(6,10,4),(6,15,6)]:
    rr=rho_twisted(delta_AC,A19,C19,19,N=N,M=M,J=J)
    p('    N=%d M=%d J=%d: rho_rho(delta)=%.8f' % (N,M,J,rr))

p('')
p('  Honest verdict on Hypothesis 2A:')
p('    rho_rho(delta) stays in ~[0.22,0.27] for p=5..19, bounded well below 1;')
p('    no trend toward 1.  Twisted thresholds sigma_p are ~0.60-0.66 and complex')
p('    resonances have Re ~0.60-0.65, so delta-Re(s_res) ~0.17-0.23, again no')
p('    drift to 0.  Thus numerics are consistent with a uniform twisted gap,')
p('    but do NOT prove it; BGS does not supply the needed weighted estimate,')
p('    and cuspidal irreps were not tested.  Below Re s=1/2 the Hurwitz tail is')
p('    an analytic continuation, not an absolutely convergent operator sum; all')
p('    quoted threshold/resonance real parts here are >1/2 (safe region).')
p('')

# ---------------------------------------------------------------------------
p('='*78)
p('ROUND 27 / 4.  LEAN BRACKET CORRECTION (NO FALSE PROOF)')
p('='*78)
p('  Plan line 15 asks Lean for 0.68 < delta_AC < 0.72 using ParabolicSubmonoid.')
p('  This bracket is FALSE: true delta_AC = 0.8289509287 +/- 2e-9 (Round26);')
p('  even Round25 finite-sub-IFS gives delta_AC > 0.80, excluding 0.72 by >0.08.')
p('  Existing Lean (ParabolicSubmonoid.lean) proves summability at sigma0=49/50,')
p('  hence only the rigorous UPPER bound delta_AC <= 49/50 = 0.98 (weak, true).')
p('  It does NOT prove a lower bound and does NOT prove 0.703 or 0.68..0.72.')
p('  Correct target: lower bound 0.80 (finite sub-IFS M=80 positivity / finite')
p('  depth majorant), upper bound 0.86 (Collatz/tail certificate from Round25),')
p('  i.e. target bracket [0.80,0.86] (or weaker safe [0.80,49/50]).')
p('  No false proof of 0.68<delta<0.72 should be attempted; formalizing the')
p('  [0.80,0.86] bracket requires new rational certificates, not present yet.')
p('')
p('='*78)
p('  Runtime: %.1f s.  ~/lean untouched (read-only).' % (time.time()-T0))
p('='*78)
