#!/usr/bin/env python3
"""
Round 15 symbolic/small-n benchmark checks for the universal Perron barrier and
Euler-product examples (task 1/2).

Outputs: experiments/output_round15_benchmarks.txt
"""
import numpy as np, math, mpmath as mp
mp.mp.dps=30
OUT=[]
def log(*a):
    s=' '.join(str(x) for x in a); print(s); OUT.append(s)

log("# ===== Round 15 benchmark checks =====")

# 1. Perron barrier table for A(s), alpha=1/8: E=(sigma+p)/(1+p)
log("\n# 1. Perron exponents for A (alpha=1/8), boundary formula and optimized")
def E(sig,p): return (sig+p)/(1.0+p)
for name,pfun in [
    ("Zhai p_Z=4/3-8s/3", lambda s: max(0.0,4.0/3.0-8.0*s/3.0)),
    ("RH13 p_RH=3/2-4s (s<=1/4),1-2s (1/4..1/2),0", lambda s: 1.5-4*s if s<=0.25 else max(0.0,1-2*s)),
    ("chirp p_cand=max(0,1-4s)", lambda s: max(0.0,1.0-4.0*s)),
    ("bounded p=0", lambda s: 0.0),
]:
    vals=[]
    for sig in [1/8,0.13,0.15,0.1875,0.2,0.25,0.3,0.4,0.5]:
        vals.append((sig,E(sig,pfun(sig))))
    smin,pmin=min(vals,key=lambda z:z[1])
    log("%-48s: " % name + " ".join("s=%.4f:E=%.4f"%(s,e) for s,e in vals) +
        " | min E=%.4f at s=%.4f"%(pmin,smin))

log("\n# 1b. Boundary t^p -> E=(1/8+p)/(1+p)")
for p in [0.0,0.25,0.5,1.0,1.5,7/2]:
    log("p=%.3f -> E=%.6f"%(p,(1/8+p)/(1+p)))

# 2. General k,d Perron exponent and residue examples
log("\n# 2. Z_{k,d}(s)=zeta(k s)/zeta(d s), alpha=1/(2d)")
for (k,d) in [(1,1),(2,1),(3,2),(1,2),(5,2),(4,1),(2,2)]:
    alpha=1/(2*d)
    if k>=d:
        p0=0.0
    else:
        p0=(d-k)/(2*d)
    E0=(alpha+p0)/(1+p0)
    pole="pole 1/k=%s vs alpha=%.4f"%(str(round(1/k,6)),alpha)
    # main term exists if k<2d and k!=d
    if k==d: mt="Z=1 (cancellation)"
    elif k<2*d: mt="main term X^(1/k)/zeta(d/k), k=%.0f" % k
    else: mt="no pole right of alpha"
    log("k=%d d=%d alpha=%.4f p0=%.4f E=%.4f | %s | %s"%(k,d,alpha,p0,E0,pole,mt))

# 3. Coefficient checks for simple Euler products
log("\n# 3. Coefficients of Euler-product examples (small n)")
N=24
def coeffs_mult(fun):
    a=[]
    for n in range(1,N+1):
        # factor n
        m=n; fac={}; p=2
        while p*p<=m:
            while m%p==0: fac[p]=fac.get(p,0)+1; m//=p
            p+=1
        if m>1: fac[m]=fac.get(m,0)+1
        val=1
        for p,e in fac.items():
            val*=fun(e)
        a.append(val)
    return a
def local_geometric_ratio(k,d,e):
    # coeff of X^e in (1-X^d)/(1-X^k): 1_{k|e} - 1_{e>=d, k|(e-d)}
    return (1 if e%k==0 else 0) - (1 if (e>=d and (e-d)%k==0) else 0)
# lambda: zeta(2s)/zeta(s), local 1/(1+X)
lam=coeffs_mult(lambda e:(-1)**e)
# mu^2: zeta(s)/zeta(2s), local 1+X
mu2=coeffs_mult(lambda e:1 if e in (0,1) else 0)
# zeta(3s)/zeta(2s), local (1-X^2)/(1-X^3)
z32=coeffs_mult(lambda e: (1 if e%3==0 else 0) - (1 if e>=2 and (e-2)%3==0 else 0))
# zeta(5s)/zeta(2s)
z52=coeffs_mult(lambda e: (1 if e%5==0 else 0) - (1 if e>=2 and (e-2)%5==0 else 0))
for name,a in [("zeta(2s)/zeta(s) [lambda]",lam),("zeta(s)/zeta(2s) [mu^2]",mu2),
               ("zeta(3s)/zeta(2s)",z32),("zeta(5s)/zeta(2s)",z52)]:
    log("%-28s n=1..%d: %s"%(name,N,a))
    log("   min=%d  all>=0? %s"%(min(a),all(x>=0 for x in a)))

# E8 primitive coefficients
def sigma3(n):
    s=0
    for d in range(1,n+1):
        if n%d==0: s+=d**3
    return s
def mobius(n):
    m=n; cnt=0; p=2
    while p*p<=m:
        if m%p==0:
            m//=p; cnt+=1
            if m%p==0: return 0
            while m%p==0: m//=p
        p+=1
    if m>1: cnt+=1
    return -1 if cnt%2 else 1
def e8_prim(n):
    # r_prim(n)=sum_{d^2|n} mu(d) sigma3(n/d^2)
    return 240*sum(mobius(d)*sigma3(n//(d*d)) for d in range(1,int(math.isqrt(n))+1) if n%(d*d)==0)
def e8_formula(n):
    # 240 prod_{p^e||n} p^{3(e-1)}(p^3+1)
    m=n; val=240; p=2
    while p*p<=m:
        if m%p==0:
            e=0
            while m%p==0: m//=p; e+=1
            val*=p**(3*(e-1))*(p**3+1)
        p+=1
    if m>1: val*= (m**3+1)
    return val
vals=[e8_prim(n) for n in range(1,25)]
form=[e8_formula(n) for n in range(1,25)]
log("\nE8 primitive r_prim(n), n=1..24: %s"%vals)
log("formula matches Möbius inversion: %s ; all nonnegative? %s ; min=%d"%(
    vals==form, all(v>=0 for v in vals), min(vals)))
# verify r_E8(n)=sum_{d^2|n} r_prim(n/d^2)=240 sigma3(n) for n<=100
ok=True
for n in range(1,101):
    s=sum(e8_prim(n//(d*d)) for d in range(1,int(math.isqrt(n))+1) if n%(d*d)==0)
    if s!=240*sigma3(n): ok=False
log("E8 reconstruction sum_{d^2|n} r_prim(n/d^2)=240 sigma3(n) for n<=100: %s"%ok)

# 4. Classification check: local coefficient at X^d for products k_i>=d
log("\n# 4. Local nonnegativity obstruction for products prod zeta(k_i s)/zeta(d s), all k_i>=d")
def semigroup_rep_count(d,ks):
    # number of tuples n_i>=0 with sum k_i n_i=d
    # DP
    dp=[0]*(d+1); dp[0]=1
    for k in ks:
        for j in range(k,d+1):
            dp[j]+=dp[j-k]
    return dp[d]
bad=0; good=0
for d in range(1,7):
    for ks in [(k,) for k in range(d,d+5)]+[(k1,k2) for k1 in range(d,d+4) for k2 in range(k1,d+4)]:
        ad=semigroup_rep_count(d,ks)
        coeff=ad-1
        if coeff<0: bad+=1
        else:
            good+=1
            log("  d=%d ks=%s a_d=%d coeff(X^d)=%d (only >=0 when some k_i=d; here %s)"%
                (d,ks,ad,coeff,any(k==d for k in ks)))
log("Tested %d cases with k_i>=d: negative coeff at X^d in %d; nonnegative only when k_i=d in %d cases"%(bad+good,bad,good))

# 5. Hardy-convexity mean-square envelope from known inputs
log("\n# 5. Rigorous mean-square exponent lambda(sigma) for int_T^{2T}|A|^2 << T^{1+eta}")
log("# inputs: pointwise p_RH=3/2-4s on (1/8,1/4]; Zhai mean-square at b=24/73 lambda=1; PL p=1-2s on [1/4,1/2]")
b=24/73.0; a=1/8.0
def lam_new(s):
    if s<=b:
        return 1.0 + 2.0*(b-s)/(b-a)
    else:
        return 1.0
for s in [0.13,0.15,0.1875,0.2,0.25,b,0.35,0.4,0.5]:
    p_pt=3/2-4*s if s<=0.25 else 1-2*s
    lam_pt=1+2*p_pt
    log("sigma=%.4f  pointwise-lambda=%.4f  convexity-lambda=%.4f  (saving=%.4f)"%
        (s,lam_pt,lam_new(s),lam_pt-lam_new(s)))
log("At sigma=1/4: lambda_new=%.6f = 211/119 ; unweighted from MS: E=%.6f (pointwise Perron E=%.6f)"%
    (lam_new(0.25),0.25+(lam_new(0.25)-1)/2,E(0.25,0.5)))
# residues check for zeta(3s)/zeta(2s) and E8 leading
log("\n# 6. Sample leading constants/residues")
log("Res_{s=1/3} zeta(3s)/zeta(2s) = 1/(3 zeta(2/3)) = %.12f ; Perron main coeff X^(1/3) = 1/zeta(2/3)=%.12f"%(
    1/(3*float(mp.zeta(2/3))),1/float(mp.zeta(2/3))))
log("Res_{s=4} 240 zeta(s)zeta(s-3)/zeta(2s) = 240 zeta(4)/zeta(8) = %.12f"%(240*float(mp.zeta(4))/float(mp.zeta(8))))

with open('/home/raver1975/newmath/experiments/output_round15_benchmarks.txt','w') as f:
    f.write("\n".join(OUT)+"\n")
