#!/usr/bin/env python3
"""
Round 14 numerical/analytic-growth experiments for A(s)=xi_{B2}(s).

Representation used (valid for Re s > 23/146 rigorously by Zhai's F bound,
and in fact meromorphically with absolutely convergent tail for Re s > 23/146):
  A(s) = sum_{Delta <= X} Delta^{-s}
         + (k/2) X^{1/2-s}/(s-1/2)
         - (k'/3) X^{1/3-s}/(s-1/3)
         - s * int_X^infty F(u) u^{-s-1} du,
with L(u)=#{(p,q): p q (p+q)(p+2q) <= u}=k u^{1/2}-k' u^{1/3}+F(u).

The truncation tail is estimated empirically by comparing cutoffs
X=1e12, 1e13, 1e14, 1e15, and the Au Mellin-Barnes integral is used as an
independent check at s=0.3+10i.

Outputs:
  experiments/output_round14_growth.txt
"""
import numpy as np
import math, time, os, mpmath as mp
import multiprocessing as mproc

mp.mp.dps = 25
t_start = time.time()

# ---------- constants ----------
k_main = float(mp.gamma(mp.mpf(1)/4)**2 / (4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3)) * (1 + mp.power(2, -mp.mpf(1)/3)))

def enum_deltas(X):
    """All Delta = p*q*(p+q)*(p+2q) <= X, p,q >= 1, with multiplicity."""
    arr = []
    p = 1
    while p*(p+1)*(p+2) <= X:
        hi = int((X/(2.0*p))**(1.0/3.0)) + 2
        lo = 1
        if p*hi*(p+hi)*(p+2*hi) <= X:
            qmax = hi
        else:
            while lo < hi:
                mid = (lo+hi+1)//2
                if p*mid*(p+mid)*(p+2*mid) <= X:
                    lo = mid
                else:
                    hi = mid-1
            qmax = lo
        if qmax >= 1:
            q = np.arange(1, qmax+1, dtype=np.int64)
            arr.append(p*q*(p+q)*(p+2*q))
        p += 1
    return np.concatenate(arr) if arr else np.array([], dtype=np.int64)

Xvals = [10**12, 10**13, 10**14, 10**15]
LOGS = {}
print("# ===== Round 14 growth experiments =====")
print("# k = %.12f  k' = %.12f" % (k_main, kp_main))
print("\n# 1. Lattice enumeration and log(Delta) arrays")
for X in Xvals:
    t0 = time.time()
    d = enum_deltas(X)
    LOGS[X] = np.log(d.astype(np.float64))
    print("X=%1.0e  N=%d  N/sqrt(X)=%.5f  enum+log=%.2fs" %
          (X, len(d), len(d)/math.sqrt(X), time.time()-t0))
    del d

def A_stieltjes(sigma, t, X):
    """Truncated Stieltjes sum + pole boundary terms at cutoff X."""
    s = complex(sigma, t)
    logs = LOGS[X]
    tot = 0j
    N = len(logs)
    chunk = 500000
    for i in range(0, N, chunk):
        tot += np.sum(np.exp(-s*logs[i:i+chunk]))
    tail = ((k_main/2.0)*X**(0.5-s)/(s-0.5)
            - (kp_main/3.0)*X**(1.0/3.0-s)/(s-1.0/3.0))
    return tot + tail

# worker globals (fork-shared LOGS)
def worker_abs(args):
    sigma, t, X = args
    return abs(A_stieltjes(sigma, t, X))

def worker_msq(args):
    sigma, t, X = args
    return abs(A_stieltjes(sigma, t, X))**2

# ---------- 2. Validate against direct / Mellin-Barnes ----------
print("\n# 2. Validation")
print("A(2) at cutoffs 1e12..1e15:")
for X in Xvals:
    v = A_stieltjes(2.0, 0.0, X)
    print("  X=%1.0e  A(2)=%.15f" % (X, v.real))

def F_hyp(s, z):
    return (mp.power(2, -z) * mp.beta(z, 2*s-z)
            * mp.hyper([s, z], [2*s], mp.mpf('0.5')))

def A_mb(sig, t, c, dh=0.05, Ypad=8.0):
    # Au Formula (2.1): 1/(2pi) int F(s,c+iy) zeta(s+z) zeta(3s-z) dy
    # (exponentially small residue terms omitted; negligible at t=10)
    s = mp.mpc(sig, t)
    c = mp.mpf(c)
    ymin, ymax = -Ypad, 2*t + Ypad
    n = int((ymax - ymin)/dh)
    tot = mp.mpf(0)
    for j in range(n+1):
        y = ymin + j*dh
        z = mp.mpc(c, y)
        val = F_hyp(s, z) * mp.zeta(s+z) * mp.zeta(3*s-z)
        w = 0.5 if j in (0, n) else 1.0
        tot += w*val
    return tot*dh/(2*mp.pi)

t0 = time.time()
mb_val = A_mb(0.3, 10.0, 0.3, dh=0.05, Ypad=8.0)
st_val = A_stieltjes(0.3, 10.0, 10**13)
print("MB check at s=0.3+10i: MB=%.10f%+.10fi |MB|=%.10f" %
      (float(mb_val.real), float(mb_val.imag), float(abs(mb_val))))
print("              Stieltjes X=1e13=%.10f%+.10fi |S|=%.10f  |diff|=%.3e  (%.1fs)" %
      (st_val.real, st_val.imag, abs(st_val), abs(complex(mb_val)-st_val),
       time.time()-t0))

# ---------- 3. Vertical growth scan ----------
print("\n# 3. Vertical growth scan (X=1e14 main, X=1e13 tail check)")
sigmas = [0.13, 0.135, 0.14, 0.145, 0.15, 0.16, 0.175, 0.1875,
          0.2, 0.22, 0.25, 0.3, 0.4, 0.5]
ts = np.geomspace(10.0, 3000.0, 24)
tasks = []
for sig in sigmas:
    for t in ts:
        tf = float(t)
        tasks.append((sig, tf, 10**14))
        tasks.append((sig, tf, 10**13))
ctx = mproc.get_context('fork')
t0 = time.time()
with ctx.Pool(processes=min(16, os.cpu_count() or 4)) as pool:
    vals = pool.map(worker_abs, tasks)
print("growth scan evals:", len(tasks), "wall=%.1fs" % (time.time()-t0))
A_main = {}
A_aux = {}
for (sig, tf, X), v in zip(tasks, vals):
    if X == 10**14:
        A_main[(sig, tf)] = v
    else:
        A_aux[(sig, tf)] = v

# Selected high-cutoff X=1e15 tail checks
tasks_high = []
chk_sigs = [0.13, 0.14, 0.16, 0.1875, 0.25, 0.3]
chk_ts = [10.0, 100.0, 1000.0, 3000.0]
for sig in chk_sigs:
    for tf in chk_ts:
        tasks_high.append((sig, tf, 10**15))
        tasks_high.append((sig, tf, 10**14))
t0 = time.time()
with ctx.Pool(processes=min(16, os.cpu_count() or 4)) as pool:
    vals_high = pool.map(worker_abs, tasks_high)
print("high-cutoff stability evals:", len(tasks_high), "wall=%.1fs" % (time.time()-t0))
A_high = {}
A_high_ref = {}
for (sig, tf, X), v in zip(tasks_high, vals_high):
    if X == 10**15:
        A_high[(sig, tf)] = v
    else:
        A_high_ref[(sig, tf)] = v

def ols_slope(x, y):
    x = np.asarray(x); y = np.asarray(y)
    if len(x) < 3:
        return float('nan'), float('nan')
    xm, ym = x.mean(), y.mean()
    Sxx = np.sum((x-xm)**2)
    Sxy = np.sum((x-xm)*(y-ym))
    b = Sxy/Sxx
    resid = y - (ym + b*(x-xm))
    se = math.sqrt(np.sum(resid**2)/(len(x)-2)/Sxx)
    return float(b), float(se)

print("\nsigma | p_Z      p_RH13   p_cand | slope_raw +/- se | slope_RMS | RMS/t^p_cand (win1,win2,win3) | max_rel_diff(13 vs14) | max|A|")
rows_growth = {}
for sig in sigmas:
    ys = np.array([A_main[(sig, float(t))] for t in ts])
    ya = np.array([A_aux[(sig, float(t))] for t in ts])
    lts = np.log(ts)
    sl_raw, se_raw = ols_slope(lts, np.log(ys))
    # 3 log-bins RMS
    idx = np.array_split(np.arange(len(ts)), 3)
    bin_t = []; bin_rms = []; bin_ratio = []
    p_cand = max(0.0, 1.0-4.0*sig)
    for ii in idx:
        tt = np.mean(ts[ii])
        rr = math.sqrt(np.mean(ys[ii]**2))
        bin_t.append(math.log(tt)); bin_rms.append(math.log(rr))
        bin_ratio.append(rr/(tt**p_cand))
    sl_rms, _ = ols_slope(bin_t, bin_rms)
    rel_diff = np.max(np.abs(ys-ya)/np.maximum(ys, 1e-300))
    p_Z = 4.0/3.0 - 8.0*sig/3.0 if sig <= 0.5 else 0.0
    p_RH = (1.5 - 4.0*sig) if sig <= 0.25 else (1.0 - 2.0*sig)
    rows_growth[sig] = (sl_raw, se_raw, sl_rms, p_cand, bin_ratio, rel_diff, ys.max())
    print("%.4f | %7.4f  %7.4f  %6.3f | %7.4f +/- %.3f | %7.4f | %.3f, %.3f, %.3f | %.3e | %.3f" %
          (sig, p_Z, p_RH, p_cand, sl_raw, se_raw, sl_rms,
           bin_ratio[0], bin_ratio[1], bin_ratio[2], rel_diff, ys.max()))

print("\n# 3b. High-cutoff stability (X=1e14 vs X=1e15) and high-t table")
rows_ht = {}
for sig in chk_sigs:
    print("sigma=%.4f" % sig)
    for tf in chk_ts:
        v14 = A_high_ref[(sig, tf)]
        v15 = A_high[(sig, tf)]
        v13 = A_main.get((sig, tf), float('nan'))
        rows_ht[(sig, tf)] = (v15, v14, abs(v15-v14)/max(v15, 1e-300))
        print("  t=%6.0f  |A|_1e15=%.4f  |A|_1e14=%.4f  rel_diff=%.2e" %
              (tf, v15, v14, abs(v15-v14)/max(v15, 1e-300)))

# Additional high-t at sigma=0.13 and 0.14 (X=1e14 vs 1e15)
print("\n# High-t at sigma=0.13: values and p_cand=0.48")
for tf in [5000.0, 10000.0, 20000.0]:
    tasklist = [(0.13, tf, 10**15), (0.13, tf, 10**14)]
    with ctx.Pool(processes=2) as pool:
        vv = pool.map(worker_abs, tasklist)
    print("  t=%6.0f |A|_1e15=%.4f |A|_1e14=%.4f | t^0.48=%.2f" %
          (tf, vv[0], vv[1], tf**0.48))

# ---------- 4. Mean-square integrals ----------
print("\n# 4. Mean-square integrals I_sigma(T)=int_T^{2T}|A(sigma+it)|^2 dt")
print("# X=1e13, trapezoid step h=0.1; tail check at T=10 with X=1e12")
Tlist_main = [10.0, 20.0, 50.0, 100.0]
Tlist_extra = {0.25: [200.0]}
sig_ms = [0.25, 0.2, 0.15]
h = 0.1
X_ms = 10**13
X_ms_chk = 10**12

# Build all tasks for integration
ms_tasks = []
for sig in sig_ms:
    Tlist = Tlist_main + Tlist_extra.get(sig, [])
    for T in Tlist:
        n = int(round(T/h))
        for j in range(n+1):
            ms_tasks.append((sig, T + j*h, X_ms))
# tail-check tasks T=10 X=1e12
ms_chk_tasks = []
for sig in sig_ms:
    n = int(round(10.0/h))
    for j in range(n+1):
        ms_chk_tasks.append((sig, 10.0 + j*h, X_ms_chk))

print("mean-square evals:", len(ms_tasks)+len(ms_chk_tasks))
t0 = time.time()
with ctx.Pool(processes=min(16, os.cpu_count() or 4)) as pool:
    ms_vals = pool.map(worker_msq, ms_tasks)
    ms_chk_vals = pool.map(worker_msq, ms_chk_tasks)
print("mean-square wall=%.1fs" % (time.time()-t0))

# unpack
pos = 0
Ivals = {}
for sig in sig_ms:
    Tlist = Tlist_main + Tlist_extra.get(sig, [])
    for T in Tlist:
        n = int(round(T/h))
        arr = np.array(ms_vals[pos:pos+n+1])
        pos += n+1
        integ = h*(0.5*arr[0] + np.sum(arr[1:-1]) + 0.5*arr[-1])
        Ivals[(sig, T)] = float(integ)

pos = 0
Ichk = {}
for sig in sig_ms:
    n = int(round(10.0/h))
    arr = np.array(ms_chk_vals[pos:pos+n+1])
    pos += n+1
    Ichk[sig] = float(h*(0.5*arr[0] + np.sum(arr[1:-1]) + 0.5*arr[-1]))

print("\nsigma | T     I(T)        I(T)/(T*t^{2p_cand}?)  I/T       rel_tail_check(T=10,1e12 vs1e13)")
for sig in sig_ms:
    Tlist = Tlist_main + Tlist_extra.get(sig, [])
    p_cand = max(0.0, 1.0-4.0*sig)
    for T in Tlist:
        I = Ivals[(sig, T)]
        print("%.3f  | %5.1f  %11.3f  I/T=%.4f   (X1e12/X1e13 at T=10: %.5f)" %
              (sig, T, I, I/T, Ichk[sig]/Ivals[(sig, 10.0)]))
    if len(Tlist) >= 3:
        xl = [math.log(T) for T in Tlist]
        yl = [math.log(Ivals[(sig, T)]) for T in Tlist]
        sl, se = ols_slope(xl, yl)
        p_ms = (sl - 1.0)/2.0
        print("  -> mean-square log-slope = %.4f +/- %.4f, p_ms=(slope-1)/2 = %.4f +/- %.4f; pred 1+2p_cand=%.3f" %
              (sl, se, p_ms, se/2.0, 1.0+2.0*p_cand))

# summary slope of growth using RMS windows (for report convenience)
print("\n# 5. Summary of fitted exponents vs models")
print("sigma  p_num_RMS  p_Z      p_RH13   p_cand")
for sig in sigmas:
    sl_raw, se_raw, sl_rms, p_cand, bin_ratio, rel_diff, mx = rows_growth[sig]
    p_Z = 4.0/3.0 - 8.0*sig/3.0 if sig <= 0.5 else 0.0
    p_RH = (1.5 - 4.0*sig) if sig <= 0.25 else (1.0 - 2.0*sig)
    print("%.4f  %8.4f  %7.4f  %7.4f  %6.3f" % (sig, sl_rms, p_Z, p_RH, p_cand))

print("\nDone. total wall=%.1fs" % (time.time()-t_start))
