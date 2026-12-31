#!/usr/bin/env python3
"""Round 20 deep-dive quick checks:
1. Berggren hypotenuse zeta zero-collapse Z(rho) = -1/2 at zeta zeros.
2. PGL_2 height-zeta exact log-periodic tail formula and residue average.
3. PGL_d residue recurrence R_d(q), numerical table d=2..6.
4. E8 primitive representation count prime characterization.
"""
import mpmath as mp
mp.mp.dps = 40

print("=== 1. Berggren tree zeta at zeta zeros: Z(rho) = -1/2 ===")
def Z_tree(s):
    # T(s)=zeta(s)L(s,chi4)/((1+2^-s) zeta(2s)); Z=(T-1)/2.
    # beta(s)=L(s,chi4) via mpmath.dirichlet
    # mpmath Dirichlet character chi4: [0,1,0,-1] for n mod 4 with n=1 ->1, n=3 ->-1
    beta = mp.dirichlet(s, [0, 1, 0, -1])
    T = mp.zeta(s) * beta / ((1 + mp.power(2, -s)) * mp.zeta(2*s))
    return (T - 1)/2, T

for k in range(1, 7):
    rho = mp.zetazero(k)
    Zval, Tval = Z_tree(rho)
    print(f"rho_{k} = {mp.nstr(rho, 18)}  T={mp.nstr(Tval, 8)}  Z+1/2={mp.nstr(Zval+mp.mpf('0.5'), 8)}")

# also at a zero of L(s,chi4): find via Hardy-like search? Use mpmath findroot on beta on critical line near known values
print("\nzeros of beta(s)=L(s,chi4) on critical line (approx):")
# use mpmath findroot starting from rough scan
import math
def beta_c(z):
    return mp.dirichlet(z, [0,1,0,-1])
# scan sign changes of Im/Re? beta has real coefficients; on 1/2+it complex.
# Use mpmath.zeta-like: mpmath has no dirichlet zero helper; scan small t using mpmath.findroot from guesses from literature (6.0209, 10.2437...)
for guess in [6.0209489, 10.2437703]:
    try:
        z0 = mp.findroot(beta_c, mp.mpc(0.5, guess))
    except Exception as e:
        z0 = None
    if z0 is not None:
        Zval, Tval = Z_tree(z0)
        print(f"beta zero ~ {mp.nstr(z0, 14)}  Z+1/2={mp.nstr(Zval+mp.mpf('0.5'), 8)}")

print("\n=== 2. PGL_2 height zeta tail formula ===")
def pgl2_tail_exact(q, X):
    # sum over n with q^{n/2}>X of weights; n=0 weight w0; n>=1 w_n=1/((q-1)^2 q^{n+1})
    # use exact integer N: smallest n with q^{n/2}>X -> n > 2 log_q X
    y = mp.log(X)/mp.log(q)
    # handle numerically: N = floor(2y), tail n>=N+1
    N = int(mp.floor(2*y))
    # ensure strict > handling
    while q**(mp.mpf(N)/2) <= X:
        N += 1
    while N > 0 and q**(mp.mpf(N-1)/2) > X:
        N -= 1
    # sum from n=N to inf (where n=N is first > X)
    # n>=max(N,1)
    start = max(N, 1)
    tail = mp.mpf(1)/((q-1)**2) * q**(-(start+1)) / (1 - mp.mpf(1)/q)
    if N == 0:  # include n=0 weight
        tail += 1/(q*(q-1)*(q**2-1))
    return tail
for q in [2, 3]:
    print(f"q={q}, residue at s=2 = {-2/((q-1)**2*q*mp.log(q))}")
    Cmean = 1/(q*(q-1)**2*mp.log(q))
    print(f"  mean constant -Res/2 = {mp.nstr(Cmean, 15)}")
    for X in [mp.mpf('3.1'), mp.mpf('8.7'), mp.mpf('17.3')]:
        T = pgl2_tail_exact(q, X)
        y = mp.log(X)/mp.log(q)
        # exact formula for N>=1: tail = X^-2 * q^{frac(2y)-1}/(q-1)^3 ?
        # careful: for N=floor(2y), first n=N+1, tail=q^{-(N+1+1)}? recompute direct sum check
        # direct sum over n=1..Nmax
        s=0
        for n in range(0, 200):
            alpha = q**(mp.mpf(n)/2)
            if alpha > X:
                w = (1/(q*(q-1)*(q**2-1))) if n==0 else 1/((q-1)**2 * q**(n+1))
                s += w
        print(f"  X={X}: exact={mp.nstr(T,15)} direct={mp.nstr(s,15)} X^2*T={mp.nstr(X**2*T,15)}")

print("\n=== 3. PGL_d residue recurrence R_d(q) ===")
# Use recursion for H_d(w;c,j) at w=q:
# H_d(c,j) = K_d(j) [ H_{d-1}(c+1,j+1) + r(c) H_{d-1}(c+1,0) ] with r(c)=q^{d-1}/(q^{(d-1)(c+1)}-q^{d-1})
# for c=0 r(0) singular; residue at s=d uses limit w^{d-1}/(q^{d-1}-w^{d-1}) ~ -d/((d-1)(s-d) ln q)
# Base H_1(c,j) = 1/(q^{1+j}-1).
def H_reg(d, c, j, q):
    # regular H_d(c,j) evaluated at w=q for c>=1; assumes denominators nonzero
    if d == 1:
        return mp.mpf(1)/(q**(1+j)-1)
    K = 1/(q**(d-1) * (q**(j+1)-1))  # check K? K_d(j)=1/(q^{d? wait n+2=d, n+2+j=d+j?})
    # from formula K=(q^(n+2+j)*(1-q^{-(1+j)}))^-1 with n+2=d => q^(d+j)*(1-q^{-(1+j)}) = q^(d-1)*(q^(1+j)-1)
    K = 1/(q**(d-1) * (q**(j+1)-1))
    term1 = H_reg(d-1, c+1, j+1, q)
    denom = q**((d-1)*(c+1)) - q**(d-1)
    term2 = (q**(d-1)/denom) * H_reg(d-1, c+1, 0, q)
    return K*(term1+term2)
for q in [mp.mpf(2), mp.mpf(3), mp.mpf(5)]:
    print(f"q={q}:")
    for d in range(2,7):
        # Res = K_d(0)*(-d/((d-1)lnq))*H_{d-1}(1,0)
        K0 = 1/(q**(d-1)*(q-1))
        Rd = K0 * (-mp.mpf(d)/((d-1)*mp.log(q))) * H_reg(d-1,1,0,q)
        # tail mean C = -Rd/d
        C = -Rd/d
        print(f"  d={d}: Res={mp.nstr(Rd,14)}  meanC={mp.nstr(C,14)}")

print("\n=== 4. E8 primitive representation count prime characterization ===")
def sigma3(n):
    return sum(d**3 for d in range(1,n+1) if n%d==0)
def rE8(n):
    return 240*sigma3(n)
def rprim(n):
    # Mobius square inversion
    import math
    s=0
    d=1
    while d*d <= n:
        if n%(d*d)==0:
            # mobius(d)
            x=d; cnt=0; p=2; mu=1
            while p*p<=x:
                if x%p==0:
                    x//=p; cnt+=1
                    if x%p==0: mu=0; break
                    mu=-mu
                p+=1
            if mu!=0 and x>1: mu=-mu
            s += mu*rE8(n//(d*d))
        d+=1
    return s
bad=[]
for n in range(1,200):
    formula = 240 * n**3 * mp.mpf(1)
    # product over distinct primes
    x=n; p=2; prod=mp.mpf(1)
    while p*p<=x:
        if x%p==0:
            prod *= (1+mp.mpf(1)/p**3)
            while x%p==0: x//=p
        p+=1
    if x>1: prod *= (1+mp.mpf(1)/x**3)
    f = 240*n**3*prod
    if abs(rprim(n)-f) > 1e-6:
        bad.append((n,rprim(n),f))
print("formula mismatches n<200:", len(bad), bad[:3])
# prime characterization for n>=2
mis=[]
for n in range(2,200):
    isp = all(n%d for d in range(2,int(n**0.5)+1))
    eq = (rprim(n) == 240*(n**3+1))
    if eq != isp: mis.append((n,isp,rprim(n)))
print("prime-characterization mismatches n=2..199:", mis[:5], "count", len(mis))
