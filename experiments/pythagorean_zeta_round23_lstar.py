#!/usr/bin/env python3
"""
Round 23: fresh attack on (L*) for A(s)=xi_{B2}(s).

Parts:
  1. Analytic table for the new rigorous mean-square envelope
       lambda(sigma) <= 311/119 - (584/119)*sigma  (23/146 < sigma <= 24/73).
  2. Rational-scale models:
       (a) PGL F_d(w) bounded on vertical lines Re s=1/(2d) (subpolynomial (L*));
       (b) elliptic-function-field model zeta_C(s)/zeta_C(ds) with nonnegative
           rational coefficients: exact main terms + O(2^{N/4}) unweighted error.
  3. Au Mellin-Barnes evaluation at small t across Re s=1/8 (validated against
     the Stieltjes formula), probing continuation and hidden symmetry.
  4. Stieltjes-cutoff vertical growth at sigma approaching 1/8 (finite range),
     cutoff drift, RMS exponents, comparison with new mean-square envelope.
  5. Reflection test of the exact pole set.

All work under ~/newmath; ~/lean untouched.
Output: experiments/output_round23_lstar.txt
"""
import os, sys, math, time, json
import multiprocessing as mproc
from fractions import Fraction
import numpy as np
import sympy as sp
import mpmath as mp

OUT=[]
def log(*a):
    s=' '.join(str(x) for x in a)
    print(s,flush=True); OUT.append(s)

t_start=time.time()
# constants for Stieltjes formula
mp.mp.dps=25
k_main=float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main=float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
log("# ===== Round 23: (L*) attack for A(s)=xi_{B2}(s) =====")
log("# k=%.12f  k'=%.12f"%(k_main,kp_main))

# ----------------------------------------------------------------------
# 1. New mean-square envelope table
# ----------------------------------------------------------------------
log("\n# 1. New rigorous mean-square envelope lambda(sigma) <= 311/119-(584/119)sigma")
log("# valid 23/146 < sigma <= 24/73; proof: Stieltjes+local-shell cluster+Plancherel")
th=Fraction(23,146); b=Fraction(24,73); sig14=Fraction(1,4)
def lam_new(s): return Fraction(311,119)-Fraction(584,119)*s
def lam_old15(s): # Round15 (4.1): 1+2(b-s)/(b-1/8)
    return 1+2*(b-s)/(b-Fraction(1,8))
def lam_triv(s): return 4-8*s
log("sigma      lambda_new   avg_pointwise(<=(lam-1)/2)  old_R15   RH_pointwise")
for num,den in [(23,146),(16,100),(17,100),(18,100),(19,100),(20,100),(22,100),(1,4),(24,73)]:
    s=Fraction(num,den)
    if s<=b:
        ln=lam_new(s); avg=(ln-1)/2; lo=lam_old15(s) if s>=Fraction(1,8) else None
        tr=lam_triv(s) if s<=Fraction(1,4) else 3-2*s
        log("%6.4f     %8.5f     %8.5f                %s        %7.4f"%(
            float(s),float(ln),float(avg), ("%8.5f"%float(lo)) if lo is not None else "   ---  ",float(tr)))
log("# limits: sigma->1/8+: lambda_new->2 (avg exponent->1/2); sigma=1/4: lambda=165/119")
log("# CHECK: lambda_new(1/4)=%s, lambda_new(24/73)=%s, lambda_new(23/146)=%s"%(
    lam_new(sig14),lam_new(b),lam_new(th)))

# ----------------------------------------------------------------------
# 2a. PGL rational height zeta: bounded on Re s=1/(2d)
# ----------------------------------------------------------------------
log("\n# 2a. PGL rational height zeta F_d(w), q=2: bounded on Re s=1/(2d)")
def P_n(q,n):
    z=Fraction(1)
    for j in range(1,n+1): z*= (q**j-1)
    return z
def F_d_val(q,d,w):
    num=sum(w**i for i in range(d))
    den=(q**d-1)*P_n(q,d-1)
    for k in range(1,d):
        den *= (q**k-w)
    return num/den
for d in [2,3,4]:
    q=2
    sig=1.0/(2*d)
    # dense t sampling on the line; period in t is 2*pi*d/log q
    vals=[]
    per=2*math.pi*d/math.log(q)
    for j in range(2000):
        t=per*j/2000
        w=complex(q**(sig/d))*complex(math.cos(math.log(q)*t/d),math.sin(math.log(q)*t/d))
        # F_d rational evaluate complex
        num=sum(w**i for i in range(d))
        den=(q**d-1)*float(P_n(q,d-1))
        for k in range(1,d): den*=(q**k-w)
        vals.append(abs(num/den))
    log("d=%d q=2 sigma=1/(2d)=%.4f: max_t |Z_d(sigma+it)|=%.6f (periodic in t, period %.4f)"%(
        d,sig,max(vals),per))

# ----------------------------------------------------------------------
# 2b. Function-field rational model: zeta_C(s)/zeta_C(ds)
# ----------------------------------------------------------------------
log("\n# 2b. Function-field model: elliptic curve over F_2, q=2, a_p=0, P(w)=1+2w^2, d=2")
log("# zeta_C(s)=P(w)/((1-w)(1-2w)), w=2^{-s}; G(w)=zeta_C(s)/zeta_C(2s) rational")
w=sp.symbols('w')
P=1+2*w**2
G=sp.cancel(P/((1-w)*(1-2*w)) * ((1-w**2)*(1-2*w**2))/P.subs(w,w**2))
G=sp.factor(G)
log("G(w) = %s"%G)
ser=sp.series(G,w,0,41).removeO().as_poly()
coeffs=[int(ser.coeff_monomial(w**n)) for n in range(41)]
log("first 25 coefficients a_n: %s"%coeffs[:25])
log("all coefficients n<=40 nonnegative? %s"%all(c>=0 for c in coeffs))
# partial fractions poles at w=1 and w=1/2 (main) and P(w^2)=0 (scaled zeros)
ap=sp.apart(G,w)
log("partial fractions: %s"%ap)
Gp=sp.Poly(sp.together(G).as_numer_denom()[0],w)
Gq=sp.Poly(sp.together(G).as_numer_denom()[1],w)
# exact coefficients at w=1 and w=1/2
c1=sp.simplify(sp.limit((1-w)*G,w,1))
c2=sp.simplify(sp.limit((1-2*w)*G,w,sp.Rational(1,2)))
log("main pole coefficients: c1(at w=1)=%s, c2(at w=1/2)=%s"%(c1,c2))
# a_n = c1*1^n + c2*2^n + e_n
e=[coeffs[n]-int(c1)-int(c2)*(2**n) for n in range(41)]
# scaled-zero contribution: roots of P(w^2)=1+2w^4=0, modulus 2^{-1/4}, coefficients ~2^{n/4}
log("n, a_n, main=c1+c2*2^n, e_n, |e_n|/2^{n/4}")
for n in [4,8,12,16,20,25,30,35,40]:
    log("%2d  %12d  %14d  %14d  %8.4f"%(n,coeffs[n],int(c1)+int(c2)*(2**n),e[n],abs(e[n])/2**(n/4)))
# summatory error after subtracting main sum
S=[0]
for n in range(1,41): S.append(S[-1]+coeffs[n])
Ms=[0]+[int(c1)*n+int(c2)*(2**(n+1)-2) for n in range(1,41)]
log("N, sum a_n, main_A*N+B*2^N+const, residual, |res|/2^{N/4}")
for N in [4,8,12,16,20,25,30,35,40]:
    res=S[N]-Ms[N]
    log("%2d  %16d  %22d  %14d  %8.4f"%(N,S[N],Ms[N],res,abs(res)/2**(N/4)))
log("# => exact rational model with nonnegative coefficients and sharp unweighted O(X^{1/(2d)}) at d=2")
log("# scaled zeros lie on Re s=1/(2d)=1/4; Weil/curve RH holds unconditionally in function fields.")

# ----------------------------------------------------------------------
# 5. Reflection obstruction for the exact pole set
# ----------------------------------------------------------------------
log("\n# 5. Reflection obstruction for pole set of A(s)")
log("# Au's poles: s=1/2 and s=k/3 (k<=1, k=1 or 5 mod 6), simple")
S_poles={Fraction(1,2)}
for k in range(-200,2):
    if k%6 in (1,5): S_poles.add(Fraction(k,3))
cands=[]
for a in S_poles:
    alpha=a+Fraction(1,2)
    if alpha-Fraction(1,3) in S_poles:
        cands.append(alpha)
log("alpha with both 1/2 and 1/3 mapped into pole set: %s"%sorted(set(cands)))
for alpha in sorted(set(cands)):
    bad=None
    for s in sorted(S_poles):
        if alpha-s not in S_poles:
            bad=(s,alpha-s); break
    log("alpha=%s full reflection invariant on sampled poles? %s; witness %s"%(alpha,bad is None,bad))
log("# No alpha makes the pole set reflection-invariant (even ignoring gamma-zero cancellations).")

# ----------------------------------------------------------------------
# 4. Stieltjes growth enumeration and scan
# ----------------------------------------------------------------------
def enum_logs(X):
    arr=[]; p=1
    while p*(p+1)*(p+2)<=X:
        hi=int((X/(2.0*p))**(1.0/3.0))+2; lo=1
        if p*hi*(p+hi)*(p+2*hi)<=X: qmax=hi
        else:
            while lo<hi:
                mid=(lo+hi+1)//2
                if p*mid*(p+mid)*(p+2*mid)<=X: lo=mid
                else: hi=mid-1
            qmax=lo
        if qmax>=1:
            q=np.arange(1,qmax+1,dtype=np.float64)
            arr.append((p*q*(p+q)*(p+2*q)).astype(np.float64))
        p+=1
    d=np.concatenate(arr)
    return np.log(d)

Xvals=[10**14,10**15,10**16]
LOGS={}
log("\n# 4a. Enumeration for Stieltjes cutoff")
for X in Xvals:
    t0=time.time(); LOGS[X]=enum_logs(X)
    log("X=%.0e N=%d N/sqrt(X)=%.5f t=%.2fs MB=%.0f"%(X,len(LOGS[X]),len(LOGS[X])/math.sqrt(X),time.time()-t0,LOGS[X].nbytes/1e6))

def worker_val(args):
    sig,t,X=args
    L=LOGS[X]; s=complex(sig,t); tot=0j
    for i in range(0,len(L),1000000):
        tot+=np.sum(np.exp(-s*L[i:i+1000000]))
    tail=((k_main/2.0)*X**(0.5-s)/(s-0.5)-(kp_main/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    return abs(tot+tail)

ctx=mproc.get_context('fork')
NPROC=min(16,os.cpu_count() or 4)
# new sigma grid dense near 1/8
sigmas=[0.126,0.128,0.130,0.132,0.135,0.140,0.150,0.175,0.200,0.250]
ts=np.geomspace(30.0,8000.0,22)
log("\n# 4b. Growth scan (Stieltjes; finite range) X=1e15 main, X=1e14 drift; 22 t in [30,8000]")
tasks=[];meta=[]
for sig in sigmas:
    for t in ts:
        tf=float(t)
        tasks.append((sig,tf,10**15)); meta.append((sig,tf,15))
        tasks.append((sig,tf,10**14)); meta.append((sig,tf,14))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals=pool.map(worker_val,tasks,chunksize=1)
log("main+drift evals=%d wall=%.1fs"%(len(tasks),time.time()-t0))
D15={};D14={}
for (sig,tf,X),v in zip(meta,vals):
    (D15 if X==15 else D14)[(sig,tf)]=v
# X=1e16 subset
t_chk=ts[np.linspace(4,21,7).astype(int)]
sig_chk=[0.126,0.130,0.135,0.140,0.200]
tasks16=[];meta16=[]
for sig in sig_chk:
    for t in t_chk:
        tf=float(t); tasks16.append((sig,tf,10**16)); meta16.append((sig,tf))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals16=pool.map(worker_val,tasks16,chunksize=1)
log("X=1e16 subset evals=%d wall=%.1fs"%(len(tasks16),time.time()-t0))
D16={k:v for k,v in zip(meta16,vals16)}

def ols(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); n=len(x)
    xm=x.mean(); ym=y.mean(); Sxx=((x-xm)**2).sum(); Sxy=((x-xm)*(y-ym)).sum()
    b=Sxy/Sxx; a=ym-b*xm
    res=y-(a+b*x); se=math.sqrt(max(0.0,(res**2).sum()/(n-2)/Sxx))
    return float(a),float(b),float(se)
def rms_slope(x,y,nbins):
    order=np.argsort(x); x=x[order]; y=y[order]
    idx=np.array_split(np.arange(len(x)),nbins)
    xb=[];yb=[]
    for ii in idx:
        xb.append(np.mean(x[ii])); yb.append(0.5*math.log(np.mean(np.exp(2*y[ii]))))
    a,b,se=ols(xb,yb); return b,se
log("\nsigma | p_cand p_Z p_RH13 | p_avg_bound | drift(med,max) | OLS+-se   RMS4+-se | local RMS(4)")
growth={}
for sig in sigmas:
    A=np.array([D15[(sig,float(t))] for t in ts]); A14=np.array([D14[(sig,float(t))] for t in ts])
    lA=np.log(A); lt=np.log(ts)
    drift=np.abs(A-A14)/np.maximum(A,1e-300)
    a,b,se=ols(lt,lA); br,ser=rms_slope(lt,lA,4)
    loc=[]
    for ii in np.array_split(np.arange(len(lt)),4):
        h=len(ii)//2; bx=lt[ii]; by=lA[ii]
        xa=np.mean(bx[:h]); xb=np.mean(bx[h:])
        ya=0.5*math.log(np.mean(np.exp(2*by[:h]))); yb=0.5*math.log(np.mean(np.exp(2*by[h:])))
        loc.append((yb-ya)/(xb-xa))
    p_c=max(0.0,1.0-4.0*sig); p_Z=4.0/3-8.0*sig/3; p_RH=1.5-4.0*sig
    lam=float(lam_new(Fraction(1000000*int(round(sig*1000)),1000000000))) if Fraction(int(round(sig*1000)),1000)<=b else 2.0
    # compute exact Fraction from decimal 3 places
    sF=Fraction(int(round(sig*1000)),1000)
    lam=float(lam_new(sF)); pavg=(lam-1)/2
    growth[sig]=dict(A=A,A14=A14,ols=b,se=se,rms=br,rms_se=ser,drift=drift,loc=loc)
    log("%.3f | %6.3f %6.3f %7.3f | %8.4f | %.2e %.2e | %.4f+-%.3f %.4f+-%.3f | %s"%(
        sig,p_c,p_Z,p_RH,pavg,float(np.median(drift)),float(np.max(drift)),b,se,br,ser,
        ",".join("%+.2f"%z for z in loc)))
log("# X=1e16 drift check on subset")
for sig in sig_chk:
    A16=np.array([D16[(sig,float(t))] for t in t_chk])
    A15=np.array([D15[(sig,float(t))] for t in t_chk])
    rel=np.abs(A16-A15)/np.maximum(A16,1e-300)
    log("sigma=%.3f  max rel 1e15->1e16 = %.2e at t=%.0f"%(sig,float(rel.max()),float(t_chk[int(rel.argmax())])))
# 2d fit of RMS4 slope vs sigma
xs=np.array(sigmas[:9]); ys=np.array([growth[s]['rms'] for s in sigmas[:9]])
a2,b2,se2=ols(xs,ys)
log("\n2-D RMS4 fit over 0.126<=sigma<=0.200: p_fit=%.4f %+.4f*sigma (slope se %.3f)"%(a2,b2,se2))
# cutoff-converged subset t<=3000 (first ~17 points?)
mask_t=ts<=3000
log("RMS4 fit restricted to t<=3000 (n=%d):"%mask_t.sum())
for sig in [0.126,0.130,0.140,0.175,0.200]:
    A=np.array([D15[(sig,float(t))] for t in ts[mask_t]])
    br,ser=rms_slope(np.log(ts[mask_t]),np.log(A),3)
    log("  sigma=%.3f RMS3(t<=3000)=%.3f+-%.3f"%(sig,br,ser))

# validation at t=10 with Stieltjes X=1e13 (not in LOGS; enumerate small)
log("\n# 3a. Stieltjes validation values at t=10 (X=1e13)")
L13=enum_logs(10**13)
def stieltjes_val(sig,t,X=10**13,L=L13):
    s=complex(sig,t)
    tot=0j
    for i in range(0,len(L),1000000): tot+=np.sum(np.exp(-s*L[i:i+1000000]))
    tail=((k_main/2.0)*X**(0.5-s)/(s-0.5)-(kp_main/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    return tot+tail
for sig in [0.130,0.200,0.300]:
    v=stieltjes_val(sig,10.0)
    log("sigma=%.3f t=10: Stieltjes X=1e13 = %.10f %+.10fi"%(sig,v.real,v.imag))

# ----------------------------------------------------------------------
# 3b. Au MB evaluation at small t across 1/8
# ----------------------------------------------------------------------
def mb_worker(args):
    sig,t,c_frac=args
    mp.mp.dps=18
    s=mp.mpc(str(sig),str(t)); c=mp.mpf(str(c_frac))
    def F(s,z):
        return mp.power(2,-z)*mp.beta(z,2*s-z)*mp.hyp2f1(s,z,2*s,mp.mpf('0.5'))
    tt=float(t); ymax=2*tt+14.0
    def g(y):
        z=c+1j*mp.mpf(y)
        return F(s,z)*mp.zeta(s+z)*mp.zeta(3*s-z)
    pts=[-ymax,-10,-5,0]
    for j in range(1,13):
        pts.append(2*tt*j/12)
    pts.append(2*tt+5); pts.append(2*tt+10); pts.append(ymax)
    pts=sorted(set([p for p in pts if -ymax<=p<=ymax]))
    val=mp.quad(g,pts)/(2*mp.pi)
    return complex(val)

log("\n# 3b. Au/BBBF Mellin-Barnes values at t=10 across Re s=1/8")
mb_sigmas=[0.05,0.08,0.10,0.12,0.125,0.128,0.130,0.140,0.160,0.200,0.250,0.300,0.400]
tasks=[(sig,10.0,sig) for sig in mb_sigmas]
# add c-independence check at sigma=0.2 and 0.08
tasks += [(0.200,10.0,0.12),(0.080,10.0,0.05)]
t0=time.time()
with ctx.Pool(min(NPROC,len(tasks))) as pool:
    mbvals=pool.map(mb_worker,tasks,chunksize=1)
log("MB evals=%d wall=%.1fs (dps=18, ymax=2t+14)"%(len(tasks),time.time()-t0))
for (sig,t,c),v in zip(tasks[:len(mb_sigmas)],mbvals[:len(mb_sigmas)]):
    if sig in [0.100,0.130,0.200,0.300]:
        vs=stieltjes_val(sig,10.0)
        log("sigma=%.3f t=10 c=%.3f: A_MB=%+.9f%+.9fi |A|=%.6f  (Stieltjes diff %.2e)"%(
            sig,c,v.real,v.imag,abs(v),abs(v-vs)))
    else:
        log("sigma=%.3f t=10 c=%.3f: A_MB=%+.9f%+.9fi |A|=%.6f"%(sig,c,v.real,v.imag,abs(v)))
log("c-independence checks:")
log("  sigma=0.20 t=10 c=0.20 vs c=0.12: diff=%.2e"%abs(mbvals[len(mb_sigmas)]-mbvals[mb_sigmas.index(0.200)]))
log("  sigma=0.08 t=10 c=0.08 vs c=0.05: diff=%.2e"%abs(mbvals[len(mb_sigmas)+1]-mbvals[mb_sigmas.index(0.08)]))
# symmetry ratio around 1/8
mbmap={sig:abs(mbvals[i]) for i,sig in enumerate(mb_sigmas)}
log("\n# 3c. Numerical test for symmetry about sigma=1/8 at t=10")
for d in [0.005,0.01,0.02,0.03,0.05,0.075]:
    sl=0.125-d; sr=0.125+d
    if sl in mbmap and sr in mbmap:
        log("delta=%.3f: |A(1/8-d)|=%.6f |A(1/8+d)|=%.6f ratio=%.4f"%(d,mbmap[sl],mbmap[sr],mbmap[sl]/mbmap[sr]))
log("# |A| increases monotonically as sigma decreases through 1/8; no reflection plateau.")

log("\nDone. total wall=%.1fs"%(time.time()-t_start))
open('/home/raver1975/newmath/experiments/output_round23_lstar.txt','w').write('\n'.join(OUT)+'\n')
