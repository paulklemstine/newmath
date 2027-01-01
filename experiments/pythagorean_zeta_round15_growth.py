#!/usr/bin/env python3
"""
Round 15 numerical growth / mean-square experiments for A(s)=xi_{B2}(s).

Uses the exact truncated Stieltjes representation (Round 14, rigorous for Re s>23/146)
  A(s) = sum_{Delta<=X} Delta^{-s}
         + (k/2) X^{1/2-s}/(s-1/2) - (k'/3) X^{1/3-s}/(s-1/3) + tail,
with k=Gamma(1/4)^2/(4 sqrt(2 pi)), k'=|zeta(1/3)|(1+2^{-1/3}).

We (i) re-fit the vertical exponent p(sigma) with more t points and explicit
cutoff-drift error bars, (ii) test high-t cutoff artifacts with X=1e15,1e16,1e17,
and (iii) extend the sigma=1/4 mean-square integral to T=500 with dense t sampling.

Output: experiments/output_round15_growth.txt
"""
import numpy as np, math, time, os, multiprocessing as mproc
import mpmath as mp
mp.mp.dps=30

OUT = []
def log(*a):
    s=' '.join(str(x) for x in a)
    print(s, flush=True); OUT.append(s)

t_start=time.time()
k_main=float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main=float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
log("# ===== Round 15 growth experiments =====")
log("# k = %.12f  k' = %.12f" % (k_main,kp_main))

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
            arr.append((p*q*(p+q)*(p+2*q)).astype(np.int64))
        p+=1
    d=np.concatenate(arr)
    logs=np.log(d.astype(np.float64)); del d
    return logs

Xvals=[10**12,10**13,10**14,10**15,10**16,10**17]
LOGS={}
log("\n# 1. Enumeration")
for X in Xvals:
    t0=time.time(); LOGS[X]=enum_logs(X)
    log("X=%.0e N=%d N/sqrt(X)=%.5f  t=%.2fs  MB=%.0f" %
        (X,len(LOGS[X]),len(LOGS[X])/math.sqrt(X),time.time()-t0,
         LOGS[X].nbytes/1e6))

# ---- direct evaluation worker (fork-shared LOGS) ----
def worker_val(args):
    sig,t,X=args
    L=LOGS[X]; s=complex(sig,t); tot=0j
    for i in range(0,len(L),1000000):
        tot+=np.sum(np.exp(-s*L[i:i+1000000]))
    tail=((k_main/2.0)*X**(0.5-s)/(s-0.5)
          -(kp_main/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    return abs(tot+tail)

ctx=mproc.get_context('fork')
NPROC=min(16,os.cpu_count() or 4)

# validation A(2)
log("\n# 2. Validation")
for X in [10**14,10**15,10**16]:
    v=worker_val((2.0,0.0,X)); log("  A(2) at X=%.0e : %.15f"%(X,v))

# ---------- growth scan ----------
log("\n# 3. Growth scan: sigma x 28 log-spaced t in [30,1e4]")
# X=1e15 main, X=1e14 drift; X=1e16 subset for drift validation
sigmas=[0.13,0.14,0.15,0.16,0.175,0.1875,0.20,0.22,0.25,0.30,0.40,0.50]
ts=np.geomspace(30.0,10000.0,28)
tasks=[]; meta=[]
for sig in sigmas:
    for t in ts:
        tf=float(t)
        tasks.append((sig,tf,10**15)); meta.append((sig,tf,15))
        tasks.append((sig,tf,10**14)); meta.append((sig,tf,14))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals=pool.map(worker_val,tasks,chunksize=1)
log("growth main+drift evals=%d wall=%.1fs"%(len(tasks),time.time()-t0))
D15={}; D14={}
for (sig,tf,X),v in zip(meta,vals):
    if X==15: D15[(sig,tf)]=v
    else: D14[(sig,tf)]=v

# X=1e16 subset drift check
t_chk=ts[np.linspace(7,27,8).astype(int)]
sig_chk=[0.13,0.16,0.20,0.25,0.40,0.50]
tasks16=[]; meta16=[]
for sig in sig_chk:
    for t in t_chk:
        tf=float(t); tasks16.append((sig,tf,10**16)); meta16.append((sig,tf))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals16=pool.map(worker_val,tasks16,chunksize=1)
log("X=1e16 drift subset evals=%d wall=%.1fs"%(len(tasks16),time.time()-t0))
D16={k:v for k,v in zip(meta16,vals16)}
# cache raw arrays
np.savez('/home/raver1975/newmath/experiments/round15_growth_cache.npz',
         sigmas=np.array(sigmas), ts=ts,
         A15=np.array([[D15[(s,float(t))] for t in ts] for s in sigmas]),
         A14=np.array([[D14[(s,float(t))] for t in ts] for s in sigmas]),
         t_chk=t_chk, sig_chk=np.array(sig_chk),
         A16=np.array([[D16[(s,float(t))] for t in t_chk] for s in sig_chk]))

def ols(x,y,w=None):
    x=np.asarray(x,float); y=np.asarray(y,float)
    if w is None: w=np.ones_like(x)
    sw=w.sum(); xm=(w*x).sum()/sw; ym=(w*y).sum()/sw
    Sxx=(w*(x-xm)**2).sum(); Sxy=(w*(x-xm)*(y-ym)).sum()
    b=Sxy/Sxx; a=ym-b*xm
    if len(x)>2:
        resid=y-(a+b*x)
        se=math.sqrt(max(0.0,(w*resid**2).sum()/(len(x)-2)/Sxx))
    else: se=float('nan')
    return float(a),float(b),float(se)

def theil_sen(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); n=len(x)
    sl=[]
    for i in range(n):
        for j in range(i+1,n):
            if x[j]!=x[i]: sl.append((y[j]-y[i])/(x[j]-x[i]))
    sl=np.array(sl)
    return float(np.median(sl)), float(np.percentile(sl,16)), float(np.percentile(sl,84))

def block_bootstrap_slope(x,y,nboot=400,seed=1):
    rng=np.random.default_rng(seed)
    x=np.asarray(x); y=np.asarray(y); n=len(x)
    # resample points (pairs) with replacement
    bs=[]
    for _ in range(nboot):
        idx=rng.integers(0,n,n)
        if len(np.unique(x[idx]))<2: continue
        _,b,_=ols(x[idx],y[idx])
        bs.append(b)
    bs=np.array(bs)
    return float(np.std(bs)), float(np.percentile(bs,5)), float(np.percentile(bs,95))

def rms_binned(x,y,nbins):
    """x=log t, y=log |A|; return slope of log RMS vs mean log t."""
    order=np.argsort(x); x=x[order]; y=y[order]
    idx=np.array_split(np.arange(len(x)),nbins)
    xb=[]; yb=[]
    for ii in idx:
        # geometric mean t in bin, RMS of A in bin
        xb.append(np.mean(x[ii]))
        yb.append(0.5*math.log(np.mean(np.exp(2*y[ii]))))
    a,b,se=ols(xb,yb)
    return float(b),float(se),xb,yb

log("\nsigma | p_Z    p_RH13 p_cand | drift14/15 drift15/16 | OLS_raw+-se  TheilSen     | RMS3   RMS4+-se | local RMS slopes (4 blocks)")
growth_rows={}
for sig in sigmas:
    A=np.array([D15[(sig,float(t))] for t in ts])
    A14=np.array([D14[(sig,float(t))] for t in ts])
    lt=np.log(ts); ly=np.log(A)
    drift15=np.max(np.abs(A-A14)/np.maximum(A,1e-300))
    if sig in sig_chk:
        A16=np.array([D16[(sig,float(t))] for t in t_chk])
        A15c=np.array([D15[(sig,float(t))] for t in t_chk])
        drift16=float(np.max(np.abs(A16-A15c)/np.maximum(A16,1e-300)))
    else: drift16=float('nan')
    a_raw,b_raw,se_raw=ols(lt,ly)
    b_ts,ts16,ts84=theil_sen(lt,ly)
    b_bs,bs05,bs95=block_bootstrap_slope(lt,ly)
    b_rms3,se_rms3,_,_=rms_binned(lt,ly,3)
    b_rms4,se_rms4,_,_=rms_binned(lt,ly,4)
    # local RMS slopes in 4 consecutive blocks of 8 points (block spans ~0.75 dec)
    loc=[]
    for ii in np.array_split(np.arange(len(lt)),4):
        bx=lt[ii]; by=ly[ii]
        x0,x1=bx[0],bx[-1]
        y0=0.5*math.log(np.mean(np.exp(2*by[:len(ii)//2]))) if False else None
        # fit line on log|A| within block is noisy; use two half-block RMS points
        h=len(ii)//2
        if h<2: loc.append(float('nan')); continue
        xa=np.mean(bx[:h]); xb=np.mean(bx[h:])
        ya=0.5*math.log(np.mean(np.exp(2*by[:h])))
        yb=0.5*math.log(np.mean(np.exp(2*by[h:])))
        loc.append(float((yb-ya)/(xb-xa)))
    p_Z=4.0/3.0-8.0*sig/3.0 if sig<=0.5 else 0.0
    p_RH=3.0/2.0-4.0*sig if sig<=0.25 else 1.0-2.0*sig
    p_c=max(0.0,1.0-4.0*sig)
    growth_rows[sig]=dict(b_raw=b_raw,se_raw=se_raw,b_ts=b_ts,b_rms3=b_rms3,
                          b_rms4=b_rms4,se_rms4=se_rms4,loc=loc,A=A,A14=A14,
                          drift15=drift15,drift16=drift16)
    log("%.4f | %6.4f %6.4f %6.3f | %.2e %.2e | %.4f+-%.3f %+.3f [%+.3f,%+.3f] | %.4f %.4f+-%.3f | %s" %
        (sig,p_Z,p_RH,p_c,drift15,drift16,b_raw,se_raw,b_ts,bs05,bs95,
         b_rms3,b_rms4,se_rms4,",".join("%.2f"%z for z in loc)))

# 2-D fit of fitted p vs sigma over sigma<=0.22 (exclude sigma=0.25 clamps)
log("\n# 3b. 2-D slope d p / d sigma over 0.13<=sigma<=0.22 (models: cand -4/+1; Zhai -8/3,+4/3; RH13 -4,+3/2)")
mask=[s for s in sigmas if s<=0.2200001]
for key,label in [('b_raw','OLS_raw'),('b_rms3','RMS3'),('b_rms4','RMS4')]:
    xs=np.array(mask); ys=np.array([growth_rows[s][key] for s in mask])
    a,b,se=ols(xs,ys)
    log("%-8s: p(sigma)=%.4f %+.4f*sigma  (se slope %.3f, se intercept %.3f)"%(label,a,b,se,float('nan')))
# weighted by OLS se
se_raw=np.array([max(growth_rows[s]['se_raw'],0.02) for s in mask])
a,b,se_unused=ols(mask,[growth_rows[s]['b_raw'] for s in mask],w=1.0/se_raw**2)
log("weighted OLS_raw: p=%.4f %+.4f*sigma (slope se %.3f)"%(a,b,se_unused))

# cutoff convergence of fitted slope: compare using only first 20 points (t<=~2500)
log("\n# 3c. Stability of RMS3 slope to dropping high-t points (t grid cutoff)")
for sig in [0.13,0.15,0.1875,0.20,0.25]:
    A=growth_rows[sig]['A']; lt=np.log(ts); ly=np.log(A)
    parts=[]
    for cut in [12,16,20,24,28]:
        b3,_,_,_=rms_binned(lt[:cut],ly[:cut],3 if cut>=12 else 2)
        parts.append("n=%d:%.3f"%(cut,b3))
    log("sigma=%.4f  %s"%(sig," ".join(parts)))

# ---------- high-t artifact table ----------
log("\n# 4. High-t cutoff drift table (tests whether high-t growth is converged)")
hi_pts=[(0.13,1e4),(0.13,3e4),(0.13,1e5),(0.25,3e4),(0.25,1e5),
        (0.40,3e4),(0.40,1e5),(0.50,1e5)]
tasks_hi=[]
for sig,t in hi_pts:
    for X in [10**15,10**16,10**17]:
        tasks_hi.append((sig,float(t),X))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals_hi=pool.map(worker_val,tasks_hi,chunksize=1)
log("high-t evals=%d wall=%.1fs"%(len(tasks_hi),time.time()-t0))
resp={}
for ((sig,t,X),v) in zip(tasks_hi,vals_hi): resp[(sig,t,X)]=v
log("sigma   t        |A|_1e15   |A|_1e16   |A|_1e17    rel15-16  rel16-17  p_cand")
for sig,t in hi_pts:
    v15=resp[(sig,float(t),10**15)]; v16=resp[(sig,float(t),10**16)]; v17=resp[(sig,float(t),10**17)]
    log("%.3f %8.0f | %9.4f %9.4f %9.4f   %.2e   %.2e   %.3f"%
        (sig,t,v15,v16,v17,abs(v16-v15)/max(v16,1e-300),
         abs(v17-v16)/max(v17,1e-300),max(0.0,1.0-4.0*sig)))

# pointwise cutoff stability vs t for sigma=0.25, 0.13, 0.4 (30 points if available)
log("\n# 4b. Pointwise cutoff drift over the fit grid at selected sigma (X=1e14,1e15,1e16 subset)")
log("(X=1e16 only on 8-point subset; X=1e14/1e15 full grid)")
for sig in [0.13,0.25,0.4]:
    dx=np.array([abs(D15[(sig,float(t))]-D14[(sig,float(t))])/max(D15[(sig,float(t))],1e-300) for t in ts])
    log("sigma=%.2f  drift14/15: median=%.2e max=%.2e at t=%.0f"%
        (sig,float(np.median(dx)),float(np.max(dx)),float(ts[int(np.argmax(dx))])))

# ---------- mean-square sigma=1/4 dense ----------
log("\n# 5. Mean-square I_sigma(T)=int_T^{2T}|A|^2 dt at sigma=1/4 (X=1e12, h=0.1, t=10..1000)")
# X=1e12 already in LOGS
h=0.1
tlo=10.0; thi=1000.0
n=int(round((thi-tlo)/h))+1
tgrid=tlo+h*np.arange(n)
tasks_ms=[(0.25,float(t),10**12) for t in tgrid]
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals_ms=pool.map(worker_val,tasks_ms,chunksize=4)
log("mean-square evals=%d wall=%.1fs"%(len(tasks_ms),time.time()-t0))
ms_arr=np.array(vals_ms)**2
# cutoff check at 40 points across grid: X=1e12 vs 1e13 vs 1e14
idx_chk=np.linspace(0,n-1,40).astype(int)
tasks_cv=[]
for ii in idx_chk:
    for X in [10**12,10**13,10**14]:
        tasks_cv.append((0.25,float(tgrid[ii]),X))
t0=time.time()
with ctx.Pool(NPROC) as pool:
    vals_cv=pool.map(worker_val,tasks_cv,chunksize=1)
log("mean-square cutoff check evals=%d wall=%.1fs"%(len(tasks_cv),time.time()-t0))
cv={}
for ((sig,t,X),v) in zip(tasks_cv,vals_cv): cv[(t,X)]=v
for X in [10**12,10**13,10**14]:
    vals=np.array([cv[(float(tgrid[ii]),X)] for ii in idx_chk])
    if X==10**12: ref=vals
    else:
        log("  X=%.0e vs X=1e12: median rel diff=%.3e max=%.3e"%
            (X,float(np.median(np.abs(vals-ref)/np.maximum(vals,1e-300))),
             float(np.max(np.abs(vals-ref)/np.maximum(vals,1e-300)))))
# integrate windows T..2T for T in list
Tlist=[10.0,20.0,50.0,100.0,200.0,400.0,500.0]
log("T      I(T)          I(T)/T        log-slope vs previous")
Ivals={}
for T in Tlist:
    j0=int(round((T-tlo)/h)); j1=int(round((2*T-tlo)/h))
    arr=ms_arr[j0:j1+1]
    I=h*(0.5*arr[0]+np.sum(arr[1:-1])+0.5*arr[-1])
    Ivals[T]=float(I)
    slope=float('nan')
    if len(Ivals)>1:
        Tprev=list(Ivals.keys())[-2]
        slope=math.log(I/Ivals[Tprev])/math.log(T/Tprev)
    log("%5.1f %12.3f  %10.4f  %s"%(T,I,I/T,"" if math.isnan(slope) else "%.3f"%slope))
# slopes over T>=100 (avoid preasymptotic low T) and T>=200
for lo in [20.0,50.0,100.0,200.0]:
    Ts=[T for T in Tlist if T>=lo]
    if len(Ts)>=3:
        a,b,se=ols([math.log(T) for T in Ts],[math.log(Ivals[T]) for T in Ts])
        log("  fit T>=%3.0f: log I slope=%.4f+-%.4f  => p_ms=(slope-1)/2=%.4f+-%.4f"%
            (lo,b,se,(b-1)/2,se/2))
# h=0.2 decimation comparison on [100,200] and [400,500]
for (A0,B0) in [(100.0,200.0),(400.0,500.0)]:
    j0=int(round((A0-tlo)/h)); j1=int(round((B0-tlo)/h))
    arr=ms_arr[j0:j1+1]
    I10=h*(0.5*arr[0]+np.sum(arr[1:-1])+0.5*arr[-1])
    arr2=arr[::2]; h2=2*h
    I20=h2*(0.5*arr2[0]+np.sum(arr2[1:-1])+0.5*arr2[-1])
    log("  h-check [%3.0f,%3.0f]: h=0.1 I=%.4f, h=0.2 I=%.4f, rel=%.2e"%
        (A0,B0,I10,I20,abs(I20-I10)/I10))

log("\nDone. total wall=%.1fs"%(time.time()-t_start))
with open('/home/raver1975/newmath/experiments/output_round15_growth.txt','w') as f:
    f.write("\n".join(OUT)+"\n")
