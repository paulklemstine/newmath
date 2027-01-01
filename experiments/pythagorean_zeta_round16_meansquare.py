#!/usr/bin/env python3
r"""
Round 16: mean-square / boundedness at Re s = 1/4 for A(s)=xi_{B2}(s).

Numerical part:
  (1) Exact Stieltjes representation A(s)=sum_{Delta<=X} Delta^{-s}
      +(k/2)X^{1/2-s}/(s-1/2)-(k'/3)X^{1/3-s}/(s-1/3)+tail, with
      k=Gamma(1/4)^2/(4 sqrt(2 pi)), k'=|zeta(1/3)|(1+2^{-1/3}).
      The finite sum is evaluated on a uniform t-grid by a Gaussian NUFFT
      (exact to ~1e-10 for t below the design band), making T up to 14000
      feasible.  Tail terms are added analytically.
  (2) Mean square I_sigma(T)=int_T^{2T}|A(sigma+it)|^2 dt for sigma=1/4
      with X=1e12..1e17 (cutoff convergence), cumulative model fits
      (T log T vs T log^2 T vs power), and sigma calibration
      (0.2,0.25,0.3,1/3,3/8,0.4,0.5).
  (3) Diagonal / off-diagonal diagnostics: truncated Dirichlet polynomial
      P_T(t)=sum_{Delta<=54 T^2} Delta^{-1/4-it}; additive-energy (FFT)
      absolute off-diagonal kernel vs the actual signed off-diagonal.
  (4) E8 theta benchmark Z_E8(s)=240 zeta(s)zeta(s-3): exact mean-square
      constant C_E8 T^8(1+o(1)); primitive quotient pole pathology.

Output: experiments/output_round16_meansquare.txt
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
OUTPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       'output_round16_meansquare.txt')
k_main  = float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
log("# ===== Round 16 mean-square / boundedness at Re s=1/4 =====")
log("# k = %.12f   k' = %.12f" % (k_main, kp_main))
log("# NUFFT: uniform t grid dt=0.1; partial Stieltjes sum + analytic tail.")

# ----------------------------------------------------------------------
# enumeration and NUFFT
# ----------------------------------------------------------------------
def enum_logs(X):
    """Logs of Delta=pq(p+q)(p+2q) for all p,q>=1 with Delta<=X (with repetition)."""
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
    """Return partial sum P(t_m)=sum_j exp(-sigma L_j) exp(-i t_m L_j)
    on t_m=m*dt, m=0..M-1, using a Gaussian NUFFT.
    M=2**19: tmax=pi/h=26214; M=2**20: tmax=52429 (design band)."""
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
    # avoid exact pole at t=0 for sigma=1/3,1/2; t=0 never used below
    with np.errstate(divide='ignore', invalid='ignore'):
        tail = ((k/2.0)*X**(0.5-s)/(s-0.5)
                - (kp/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    A = A + tail
    bad = ~np.isfinite(A)
    A[bad] = 0.0
    return A

def win_I(A, T, dt=0.1):
    i0 = int(round(T/dt)); i1 = int(round(2*T/dt))
    if i1 >= len(A): return float('nan')
    a = np.abs(A[i0:i1+1])**2
    return float(dt*(0.5*a[0] + np.sum(a[1:-1]) + 0.5*a[-1]))

# ----------------------------------------------------------------------
# 1. validation of representation / NUFFT
# ----------------------------------------------------------------------
log("\n# 1. Validation of Stieltjes + NUFFT")
logs12 = enum_logs(10**12)
A_chk, tm_chk, _, _, _ = nufft_partial(logs12, 0.25, M=2**19)
A_chk = add_tail(A_chk, tm_chk, 0.25, 10**12)
# direct partial sums at sample t
for t in [100.0, 1000.0, 5000.0]:
    m = int(round(t/0.1))
    s = complex(0.25, tm_chk[m]); tot = 0j
    for i in range(0, len(logs12), 2_000_000):
        tot += np.sum(np.exp(-s*logs12[i:i+2_000_000]))
    Xv = 10**12
    tail = ((k_main/2)*Xv**(0.5-s)/(s-0.5)
            - (kp_main/3)*Xv**(1/3-s)/(s-1/3))
    direct = tot + tail
    log("  X=1e12 t=%6.0f  |A| direct=%.8f  NUFFT=%.8f  abs diff=%.2e"
        % (t, abs(direct), abs(A_chk[m]), abs(A_chk[m]-direct)))
# A(2) check
for X in [10**12]:
    L = logs12
    val = np.sum(np.exp(-2.0*L))
    val += (k_main/2)*X**(0.5-2)/(2-0.5) - (kp_main/3)*X**(1/3-2)/(2-1/3)
    log("  A(2) at X=1e12: %.15f (expected 0.031377417381186)" % val)
del A_chk; gc.collect()

# ----------------------------------------------------------------------
# 2. sigma=1/4: cutoff convergence and large-T mean square
# ----------------------------------------------------------------------
log("\n# 2. Mean square at sigma=1/4: cutoff scan X=1e12..1e17")
Xlist = [10**12, 10**13, 10**14, 10**15, 10**16, 10**17]
Agrid = {}
Xmax = Xlist[-1]
for X, M in [(10**12,2**19),(10**13,2**19),(10**14,2**19),
             (10**15,2**19),(10**16,2**19),(10**17,2**20)]:
    t0 = time.time()
    L = logs12 if X == 10**12 else enum_logs(X)
    A, tm, hh, tmax, sg = nufft_partial(L, 0.25, M=M)
    A = add_tail(A, tm, 0.25, X)
    Agrid[X] = A
    log("  X=%.0e N=%d M=%d tmax=%.0f time=%.1fs"
        % (X, len(L), M, tmax, time.time()-t0))
    if X != 10**12: del L
    gc.collect()

ref = Agrid[10**17]
log("\nWindow I(T)=int_T^{2T}|A(1/4+it)|^2 dt: cutoff convergence (I_X / I_1e17)")
log("T      I_1e17       I12/I17  I13/I17  I14/I17  I15/I17  I16/I17")
for T in [100, 500, 1000, 3000, 5000, 7000, 9000, 10000, 14000]:
    v = {X: win_I(Agrid[X], T) for X in Xlist}
    log("%6d %12.2f   %s" % (T, v[10**17],
        " ".join("%.5f" % (v[X]/v[10**17]) for X in Xlist[:-1])))

# detailed table using X=1e17
log("\nDetailed sigma=1/4 table (X=1e17, t<=28000; reliable T<=14000)")
log("T       I(T)          I/T          I/(T log T)  I/(T log^2 T)")
Ttab = [10,20,50,100,150,200,300,400,500,700,1000,1500,2000,3000,4000,5000,7000,10000,14000]
for T in Ttab:
    I = win_I(ref, T); l = math.log(T)
    log("%5d %13.2f %12.4f %11.4f %11.4f" % (T, I, I/T, I/(T*l), I/(T*l*l)))

# cumulative from t=10
h = 0.1
i_start = int(round(10.0/h))
i_end = int(round(16000.0/h))
arr = np.abs(ref[:i_end+1])**2
cum = np.zeros_like(arr)
cum[i_start+1:] = np.cumsum(0.5*h*(arr[i_start+1:]+arr[i_start:-1]))
def cumI(T):
    return float(cum[int(round(T/h))])

log("\nCumulative F(T)=int_10^T |A|^2 dt: model fits")
log("range          power_lam | TlogT(A,B) rms        | Tlog2T(C,D,E) rms         | TlogT+const(A,B,C) rms")
for Tmin, Tmax in [(100,3000),(100,6000),(100,10000),(500,10000),
                   (1000,10000),(2000,12000),(5000,14000)]:
    tt = np.linspace(Tmin, Tmax, 300)
    yy = np.array([cumI(x) for x in tt])
    lx = np.log(tt); ly = np.log(yy)
    lam = np.polyfit(lx, ly, 1)[0]
    X1 = np.column_stack([tt*np.log(tt), tt])
    c1 = np.linalg.lstsq(X1, yy, rcond=None)[0]
    r1 = np.sqrt(np.mean(((X1@c1-yy)/yy)**2))
    X2 = np.column_stack([tt*np.log(tt)**2, tt*np.log(tt), tt])
    c2 = np.linalg.lstsq(X2, yy, rcond=None)[0]
    r2 = np.sqrt(np.mean(((X2@c2-yy)/yy)**2))
    X3 = np.column_stack([tt*np.log(tt), tt, np.ones_like(tt)])
    c3 = np.linalg.lstsq(X3, yy, rcond=None)[0]
    r3 = np.sqrt(np.mean(((X3@c3-yy)/yy)**2))
    log("[%5d,%5d]  %.4f     | (%.4f,%.2f) %.2e | (%.4f,%.2f,%.1f) %.2e | (%.4f,%.2f,%.1f) %.2e"
        % (Tmin, Tmax, lam, c1[0], c1[1], r1, c2[0], c2[1], c2[2], r2,
           c3[0], c3[1], c3[2], r3))

log("\nLocal cumulative slopes dlogF/dlogT:")
for T1, T2 in [(100,300),(300,1000),(1000,3000),(3000,6000),(6000,12000)]:
    s = math.log(cumI(T2)/cumI(T1))/math.log(T2/T1)
    lmid = math.log(math.sqrt(T1*T2))
    log("  %5d-%5d: %.4f  (TlogT with subleading: 1+1/log=%.4f; pure Tlog2: 1+2/log=%.4f)"
        % (T1, T2, s, 1+1/lmid, 1+2/lmid))

# ----------------------------------------------------------------------
# 3. partial Dirichlet polynomial and additive-energy diagnostics
# ----------------------------------------------------------------------
log("\n# 3. Partial Dirichlet sum P_T(t)=sum_{Delta<=54T^2} Delta^{-1/4-it}")
log("T     N      distinct  diag_actual   I(P_T)     I(P)/diag   I(P)/(TlogT)  I(A)/(TlogT)")
def diag_actual_from_logs(L, T):
    d = np.rint(np.exp(L)).astype(np.int64)
    vals, cnts = np.unique(d, return_counts=True)
    return float(T*np.sum(cnts.astype(np.float64)**2 * vals.astype(np.float64)**(-0.5)))
for Tval in [1000, 3000, 8000]:
    X = int(54*Tval*Tval)
    L = enum_logs(X)
    da = diag_actual_from_logs(L, Tval)
    A, tm2, _, _, _ = nufft_partial(L, 0.25, M=2**19)
    IP = win_I(A, Tval)
    IA = win_I(ref, Tval)
    log("%5d %6d %8d  %12.1f %11.1f  %.4f      %.4f         %.4f"
        % (Tval, len(L), len(np.unique(np.rint(np.exp(L)).astype(np.int64))),
           da, IP, IP/da, IP/(Tval*math.log(Tval)), IA/(Tval*math.log(Tval))))
    del L, A; gc.collect()

log("\nAdditive-energy absolute off-diagonal bound vs actual signed off-diagonal")
log("(b_Delta=r(Delta)Delta^{-1/4}, Delta<=54T^2; C(h)=sum b_D b_{D+h};")
log(" abs bound = 2 sum_{h>=1} C(h) min(T, X/h), X~54T^2)")
log("T     N      distinct  diag_actual  abs_offdiag  abs_off/T^2  actual_off  actual/diag")
for Tval in [200, 400]:
    X = int(54*Tval*Tval)
    # enumerate integer deltas
    arr = []; p = 1
    while p*(p+1)*(p+2) <= X:
        lo, hi = 1, int((X/(2.0*p))**(1/3.0))+2
        while lo < hi:
            mid = (lo+hi+1)//2
            if p*mid*(p+mid)*(p+2*mid) <= X: lo = mid
            else: hi = mid-1
        if lo >= 1:
            q = np.arange(1, lo+1, dtype=np.int64)
            arr.append(p*q*(p+q)*(p+2*q))
        p += 1
    d = np.concatenate(arr); N = len(d)
    r = np.bincount(d, minlength=X+1).astype(np.float64)
    idx = np.arange(X+1, dtype=np.float64)
    b = np.zeros(X+1); b[1:] = r[1:]*idx[1:]**(-0.25)
    Mfft = 1
    while Mfft < 2*X+2: Mfft *= 2
    Fb = np.fft.rfft(b, Mfft)
    C = np.fft.irfft(Fb*np.conj(Fb), Mfft)[:X+1]
    diag = float(Tval*np.sum(b*b))
    hs = np.arange(1, X+1, dtype=np.float64)
    kern = np.minimum(Tval, X/hs)
    off_abs = float(2*np.sum(C[1:]*kern))
    # actual signed off-diagonal of P_T via NUFFT on the same b
    # note logs with multiplicity equals P_T
    L = np.log(d.astype(np.float64))
    A, tm2, _, _, _ = nufft_partial(L, 0.25, M=2**19)
    IP = win_I(A, Tval)
    actual_off = IP - diag
    log("%4d %6d %8d  %11.1f %12.1f   %10.3f  %11.1f   %+.4f"
        % (Tval, N, len(np.unique(d)), diag, off_abs, off_abs/(Tval*Tval),
           actual_off, actual_off/diag))
    del d, r, b, Fb, C, L, A; gc.collect()

log("\nBenchmarks for the leading coefficient:")
log("  diagonal prediction from term00: sum_{Delta<=54T^2} r(Delta)^2 Delta^{-1/2}")
log("  asymptotic leading coefficient ~ k = %.4f times log T (up to lower order)" % k_main)
log("  classical model Z(s)=zeta(2s): int_T^{2T}|zeta(1/2+2it)|^2 dt ~ T log T (coeff 1)")

# ----------------------------------------------------------------------
# 4. sigma calibration
# ----------------------------------------------------------------------
log("\n# 4. Mean square at other sigma (X=1e14; t<=26000, reliable T<=3000)")
sigmas = [0.2, 0.25, 0.3, 1.0/3.0, 0.375, 0.4, 0.5]
L14 = enum_logs(10**14)
Asig = {}
Asig[0.25] = Agrid[10**14]
for sig in sigmas:
    if sig == 0.25: continue
    A, tm2, _, _, _ = nufft_partial(L14, sig, M=2**19)
    A = add_tail(A, tm2, sig, 10**14)
    Asig[sig] = A
    log("  computed sigma=%.4f" % sig)
    gc.collect()
del L14

log("\nI_sigma(T)/T and I_sigma(T)/(T log T) at X=1e14")
log("T      " + "  ".join("sig=%.3f" % s for s in sigmas))
for T in [50,100,200,500,1000,2000,3000]:
    row = []
    for s in sigmas:
        I = win_I(Asig[s], T); l = math.log(T)
        row.append("%8.3f/%4.2f" % (I/T, I/(T*l)))
    log("%5d  " % T + "  ".join(row))

log("\nEffective cumulative exponent lambda(sigma) on [1000,3000] (X=1e14)")
log("sigma   I(3000)/(3000log3000)  I(3000)/3000   lam_[1000,3000]")
for s in sigmas:
    A = Asig[s]
    # cumulative from t=10 to 3000
    i0 = int(round(10/h)); i1 = int(round(3000/h))
    a2 = np.abs(A[i0:i1+1])**2
    c = np.zeros_like(a2); c[1:] = np.cumsum(0.5*h*(a2[1:]+a2[:-1]))
    def cval(T):
        return float(c[int(round(T/h))-i0])
    lam = math.log(cval(3000)/cval(1000))/math.log(3.0)
    I3 = win_I(A, 3000)
    log("%.4f  %22.4f  %12.2f   %.4f" % (s, I3/(3000*math.log(3000)), I3/3000, lam))
del Asig; gc.collect()

# ----------------------------------------------------------------------
# 5. E8 benchmarck and crude zeta(2s) check
# ----------------------------------------------------------------------
log("\n# 5. E8 theta zeta benchmark Z_E8(s)=240 zeta(s) zeta(s-3)")
aE = mp.mpf(3)/4; bE = mp.mpf(15)/4
Cmean = mp.zeta(2*aE)*mp.zeta(2*bE)*mp.zeta(aE+bE)**2/mp.zeta(2*(aE+bE))
CE8 = mp.mpf(240)**2*Cmean*mp.mpf(255)/8/(2*mp.pi)**7
log("  mean |zeta(3/4+it) zeta(15/4+it)|^2 -> C = %.12f" % float(Cmean))
log("  C_E8 = lim_{T->inf} T^{-8} int_T^{2T}|Z_E8(1/4+it)|^2 dt = %.12f" % float(CE8))
chi = lambda s: mp.power(mp.pi, s-mp.mpf(1)/2)*mp.gamma((1-s)/2)/mp.gamma(s/2)
for t in [10, 100, 1000]:
    s = mp.mpc(mp.mpf(1)/4, t)
    Z = 240*mp.zeta(s)*mp.zeta(s-3)
    Zfe = 240*chi(s)*chi(s-3)*mp.zeta(1-s)*mp.zeta(4-s)
    Zp = 240*mp.zeta(s)*mp.zeta(s-3)/mp.zeta(2*s)
    log("  t=%4d |Z_E8|=%.6e |FE|/|Z|=%.12f |Z_prim|/t^{7/2}=%.4f"
        % (t, float(abs(Z)), float(abs(Zfe)/abs(Z)),
           float(abs(Zp)/t**3.5)))
log("  E8 primitive has denominator zeta(2s); under RH poles at rho/2 lie on Re s=1/4,")
log("  so its literal L^2 mean on Re s=1/4 diverges; its pointwise size ~ t^{7/2+o(1)}.")

log("\nDone. total wall = %.1fs" % (time.time()-TSTART))
with open(OUTPATH, 'w') as f:
    f.write("\n".join(OUT)+"\n")
print("wrote", OUTPATH)
