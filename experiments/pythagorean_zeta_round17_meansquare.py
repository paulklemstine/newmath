#!/usr/bin/env python3
r"""
Round 17: mean-square at Re s=1/4 for A(s)=xi_{B2}(s).

Numerical additions to Round 16 (which reached T=14000 at X=1e17):
  (1) Window-shape dependence of the leading T log T coefficient at X=1e15
      (reliable up to T about 5000-6000 by Round-16 cutoff scan):
      integrate |A|^2 over [aT,bT] for several (a,b), normalize by
      length*log(T_geom), compare the fitted leading coefficient.
  (2) Cumulative-model comparison on the same grid (T log T vs T log^2 T).
  (3) Diagonal / partial-polynomial P_T = sum_{Delta<=54 T^2} Delta^{-1/4-it}
      at larger T (up to 10000): exact diagonal, NUFFT mean square, ratio and
      asymptotic coefficient, compared with the full A coefficient.
  (4) Extra sigma grid at X=1e14: sigma = 0.22,0.24,0.26,0.28,0.32,0.35,0.45
      plus reference 0.25, fitted cumulative exponent on [1000,3000].
No theorem is inferred from finite-range numerics.

Output: experiments/output_round17_meansquare.txt
"""
import numpy as np, math, time, gc, os
import mpmath as mp
mp.mp.dps = 30

OUT = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)

TSTART = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
OUTPATH = os.path.join(HERE, 'output_round17_meansquare.txt')

k_main  = float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
log("# ===== Round 17 mean-square at Re s=1/4 for A(s)=xi_{B2}(s) =====")
log("# k = %.12f  k' = %.12f" % (k_main, kp_main))
log("# NUFFT on uniform grid dt=0.1 with analytic Stieltjes tail.")

def enum_logs(X):
    arr = []
    p = 1
    while p*(p+1)*(p+2) <= X:
        lo, hi = 1, int((X/(2.0*p))**(1.0/3.0))+2
        if p*hi*(p+hi)*(p+2*hi) <= X:
            qmax = hi
        else:
            while lo < hi:
                mid = (lo+hi+1)//2
                if p*mid*(p+mid)*(p+2*mid) <= X: lo = mid
                else: hi = mid-1
            qmax = lo
        if qmax >= 1:
            q = np.arange(1, qmax+1, dtype=np.float64)
            arr.append((p*q*(p+q)*(p+2*q)).astype(np.int64))
        p += 1
    d = np.concatenate(arr)
    logs = np.log(d.astype(np.float64))
    del d
    return logs

def nufft_partial(logs, sigma, M=2**19, dt=0.1, K=9, sigma_factor=4.0,
                  chunk=2_000_000):
    P = 2*math.pi/dt
    h = P/M
    tmax = math.pi/h
    sig = sigma_factor/tmax
    g = np.zeros(M, dtype=np.float64)
    n = len(logs)
    inv2s2 = 1.0/(2.0*sig*sig)
    for start in range(0, n, chunk):
        L = logs[start:start+chunk]
        c = np.exp(-sigma*L)
        u = L/h
        n0 = np.floor(u).astype(np.int64)
        for kk in range(-K, K+1):
            idx = (n0+kk) % M
            d = (n0+kk)*h - L
            w = c*np.exp(-d*d*inv2s2)
            g += np.bincount(idx, weights=w, minlength=M)
    F = np.fft.fft(g)
    tm = np.arange(M, dtype=np.float64)*dt
    amp = (math.sqrt(2*math.pi)*sig/h)*np.exp(-0.5*sig*sig*tm*tm)
    A = np.zeros(M, dtype=np.complex128)
    mask = tm < 0.98*tmax
    A[mask] = F[mask]/amp[mask]
    return A, tm, h, tmax, sig

def add_tail(A, tm, sigma, X, k=k_main, kp=kp_main):
    s = sigma + 1j*tm
    with np.errstate(divide='ignore', invalid='ignore'):
        tail = ((k/2.0)*X**(0.5-s)/(s-0.5)
                - (kp/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    A = A + tail
    bad = ~np.isfinite(A)
    A[bad] = 0.0
    return A

def trapz_I(A, a, b, dt=0.1):
    i0 = int(round(a/dt)); i1 = int(round(b/dt))
    if i1 >= len(A): return float('nan')
    x = np.abs(A[i0:i1+1])**2
    return float(dt*(0.5*x[0] + np.sum(x[1:-1]) + 0.5*x[-1]))

# ----------------------------------------------------------------------
# 1. X=1e15 grid, window-shape dependence and cumulative fits
# ----------------------------------------------------------------------
log("\n# 1. X=1e15 grid: window shape and cumulative fits")
t0 = time.time()
X15 = 10**15
L15 = enum_logs(X15)
A15, tm15, _, tmax15, _ = nufft_partial(L15, 0.25, M=2**19)
A15 = add_tail(A15, tm15, 0.25, X15)
log("  X=1e15 N=%d  M=2^19  tmax=%.0f  time=%.1fs"
    % (len(L15), tmax15, time.time()-t0))
del L15; gc.collect()

log("\nWindow integrals W(a,b;T)=int_{aT}^{bT}|A|^2 dt, normalized by")
log("L=(b-a)T and log(sqrt(a*b)*T); leading coefficient should be ~constant.")
log("T     (a,b)   W             W/(L log Tmid)    W/(L)      ")
for T in [300, 500, 800, 1000, 1500, 2000, 2500]:
    for (a,b) in [(1.0,2.0),(1.0,1.5),(1.5,2.0),(1.0,3.0),(2.0,3.0),(2.0,4.0)]:
        if b*T > 6000: continue
        W = trapz_I(A15, a*T, b*T)
        Lw = (b-a)*T
        Tmid = math.sqrt(a*b)*T
        log("%5d (%.1f,%.1f) %12.2f   %12.4f   %12.4f"
            % (T, a, b, W, W/(Lw*math.log(Tmid)), W/Lw))

# cumulative from t=10 to 6000
h = 0.1
i0 = int(round(10.0/h)); i1 = int(round(6000.0/h))
arr = np.abs(A15[:i1+1])**2
cum = np.zeros_like(arr)
cum[i0+1:] = np.cumsum(0.5*h*(arr[i0+1:]+arr[i0:-1]))
def cumI15(T):
    return float(cum[int(round(T/h))])

log("\nCumulative F(T)=int_10^T |A|^2 dt, X=1e15: model fits")
log("range          power_lam | TlogT(A,B) rms       | Tlog2T(C,D,E) rms")
for Tmin, Tmax in [(100,2000),(100,4000),(500,3000),(500,5000),(1000,5000),(2000,5000)]:
    tt = np.linspace(Tmin, Tmax, 240)
    yy = np.array([cumI15(x) for x in tt])
    lx = np.log(tt); ly = np.log(yy)
    lam = np.polyfit(lx, ly, 1)[0]
    X1 = np.column_stack([tt*np.log(tt), tt])
    c1 = np.linalg.lstsq(X1, yy, rcond=None)[0]
    r1 = np.sqrt(np.mean(((X1@c1-yy)/yy)**2))
    X2 = np.column_stack([tt*np.log(tt)**2, tt*np.log(tt), tt])
    c2 = np.linalg.lstsq(X2, yy, rcond=None)[0]
    r2 = np.sqrt(np.mean(((X2@c2-yy)/yy)**2))
    log("[%5d,%5d]  %.4f     | (%.4f,%.2f) %.2e | (%.4f,%.2f,%.1f) %.2e"
        % (Tmin, Tmax, lam, c1[0], c1[1], r1, c2[0], c2[1], c2[2], r2))

log("\nWindow I(T)=int_T^{2T}|A|^2 dt at X=1e15 (compare Round-16 X=1e17 values):")
log("T       I(T)          I/T        I/(T log T)   I/(T log^2 T)")
for T in [100, 300, 500, 1000, 2000, 3000, 4000, 5000]:
    I = trapz_I(A15, T, 2*T); l = math.log(T)
    log("%5d %12.2f %12.4f %12.4f %12.4f" % (T, I, I/T, I/(T*l), I/(T*l*l)))
del A15; gc.collect()

# ----------------------------------------------------------------------
# 2. Diagonal / truncated polynomial at larger T
# ----------------------------------------------------------------------
log("\n# 2. Partial Dirichlet polynomial P_T=sum_{Delta<=54T^2} Delta^{-1/4-it}")
log("T      X          N      distinct  diag=sum r^2 D^-1/2   diag/logT  I(P_T)      I(P)/diag  I(P)/(TlogT)")
def diag_from_logs(L):
    d = np.rint(np.exp(L)).astype(np.int64)
    vals, cnts = np.unique(d, return_counts=True)
    return float(np.sum(cnts.astype(np.float64)**2 * vals.astype(np.float64)**(-0.5))), len(vals)

for Tval in [1000, 3000, 6000, 10000]:
    X = int(54*Tval*Tval)
    Lp = enum_logs(X)
    dsum, ndist = diag_from_logs(Lp)
    Ap, tmp, _, tmaxp, _ = nufft_partial(Lp, 0.25, M=2**19)
    IP = trapz_I(Ap, Tval, 2*Tval)
    log("%5d  %.2e  %7d  %7d  %14.2f      %8.4f  %11.2f  %.4f     %.4f"
        % (Tval, X, len(Lp), ndist, dsum, dsum/math.log(Tval), IP,
           IP/(Tval*dsum), IP/(Tval*math.log(Tval))))
    del Lp, Ap; gc.collect()

# ----------------------------------------------------------------------
# 3. Extra sigma values at X=1e14
# ----------------------------------------------------------------------
log("\n# 3. Extra sigma calibration at X=1e14 (reliable T<=3000)")
L14 = enum_logs(10**14)
sigmas = [0.20, 0.22, 0.24, 0.25, 0.26, 0.28, 0.30, 0.32, 0.35, 0.40, 0.45, 0.50]
Asig = {}
for sig in sigmas:
    t0 = time.time()
    A, tm2, _, _, _ = nufft_partial(L14, sig, M=2**19)
    A = add_tail(A, tm2, sig, 10**14)
    Asig[sig] = A
    log("  computed sigma=%.3f (%.1fs)" % (sig, time.time()-t0))
    gc.collect()
del L14; gc.collect()

log("\nSigma calibration: I(3000)/(3000 log 3000), I(3000)/3000, cumulative lam_[1000,3000]")
log("sigma   I(3000)/(3000log)   I(3000)/3000    lam_[1000,3000]   lam_[500,2000]")
for s in sigmas:
    A = Asig[s]
    I3 = trapz_I(A, 3000, 6000)  # not available (grid tmax 26214 yes available)
    # use window T=3000 -> [3000,6000]
    # cumulative exponent on [1000,3000]
    j0 = int(round(10.0/h))
    def cval(T):
        j = int(round(T/h))
        a2 = np.abs(A[j0:j+1])**2
        c = np.zeros_like(a2)
        c[1:] = np.cumsum(0.5*h*(a2[1:]+a2[:-1]))
        return float(c[-1])
    lam13 = math.log(cval(3000)/cval(1000))/math.log(3.0)
    lam52 = math.log(cval(2000)/cval(500))/math.log(4.0)
    log("%.3f   %18.5f   %12.3f    %12.4f      %12.4f"
        % (s, I3/(3000*math.log(3000)), I3/3000, lam13, lam52))
del Asig; gc.collect()

log("\nDone. total wall = %.1fs" % (time.time()-TSTART))
with open(OUTPATH, 'w') as f:
    f.write("\n".join(OUT)+"\n")
print("wrote", OUTPATH)
