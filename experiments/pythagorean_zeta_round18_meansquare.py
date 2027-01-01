#!/usr/bin/env python3
r"""
Round 18: mean square of A(s)=xi_{B2}(s) at Re s=1/4, beyond T^{419/273}.

Output: experiments/output_round18_meansquare.txt

Sections:
  1. Exact exponent arithmetic: new unconditional beta=5/4 -> 3/2;
     Perron/unweighted exponents; Hardy-convexity envelope.
  2. Direct verification of Zhai's L^2 bound int_1^T |F|^2 ~ c T^{5/4}
     from exact lattice counts (exact piecewise integration).
  3. Signed off-diagonal (OD-T) numerics:
       - NUFFT mean square vs diagonal for X=54 T^2, T up to 10000;
       - direct exact signed kernel sum, true |kernel| bound, Round-16 loose
         min(T,X/h) bound, near/far split, additive spikes N(h);
       - cluster diagnostic sum B_j^2 / sum M_j for log-width 1/T bins.
  4. Benchmark models: E8 constant, cusp-form line T^2 and gamma ratio,
     signed zeta quotient T^{1/2} log, resonant provable model
     Z_res(s)=zeta(2s)^2 (T log^4 T), structural comparison.

No statement from finite-range numerics is used as a proof.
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
OUTPATH = os.path.join(HERE, 'output_round18_meansquare.txt')

k_main  = float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
log("# ===== Round 18 mean-square at Re s=1/4 for A(s)=xi_{B2}(s) =====")
log("# k = %.12f   k' = %.12f" % (k_main, kp_main))
log("# theta_Zhai=23/146=%.8f; old beta=749/584=%.8f; new beta=5/4"
    % (23/146, 749/584))

# ----------------------------------------------------------------------
# 1. Exact exponent arithmetic
# ----------------------------------------------------------------------
log("\n# 1. Exponents: general lambda(beta)=1+1/(7-4 beta), Perron E(lam)")
def lam_from_beta(beta):
    return 1 + Fraction(1, 7 - 4*beta)

def E_perron(lam, sigma=Fraction(1,4)):
    # (lam - 1 + 2 sigma)/(lam + 1)
    return (lam - 1 + 2*sigma)/(lam + 1)

rows = [
    ("pointwise F<<u^theta only", Fraction(1) + 2*Fraction(23,146)),
    ("pointwise+L1 Zhai (R17)", Fraction(749,584)),
    ("Zhai Lemma 3.2 L2 (R18)", Fraction(5,4)),
    ("natural F<<u^{1/8} conjecture", Fraction(5,4)),
]
for name, beta in rows:
    lam = lam_from_beta(beta)
    E = E_perron(lam)
    log("%-34s beta=%-9s=%.6f  lambda=%-10s=%.6f  E_Perron(1/4)=%-10s=%.6f"
        % (name, beta, float(beta), lam, float(lam), E, float(E)))

lam_old = Fraction(419,273)
lam_new = Fraction(3,2)
log("Old R17 lambda = 419/273 = %.6f; new unconditional lambda = 3/2 = 1.5"
    % float(lam_old))
log("Perron at sigma=1/4: old E=565/1384=%.6f; new E=2/5=%.6f; ideal lam=1 gives 1/4=0.25"
    % (float(E_perron(lam_old)), float(E_perron(lam_new))))
log("Comparison: Zhai RH unweighted exponent 127/616=%.6f; Wild 1/4+log=0.25"
    % (127/616))
log("No improvement: E_Perron at lam=419/273,3/2,1 are 0.40824,0.4,0.25, all >=127/616.")

# Hardy convexity envelope with lambda(1/4)=3/2, lambda(24/73)=1
a = Fraction(24,73); b = Fraction(1,4)
log("\nHardy convexity: lambda(sigma) <= 1 + (1/2)(a-sigma)/(a-b), a=24/73,b=1/4")
best = None
for j in range(0,101):
    sig = b + (a-b)*Fraction(j,100)
    lam = 1 + Fraction(1,2)*(a-sig)/(a-b)
    E = (lam - 1 + 2*sig)/(lam + 1)
    if best is None or E < best[0]:
        best = (E, sig, lam)
log("  sample min E on [1/4,24/73]: E=%s=%.6f at sigma=%s, lam=%s"
    % (best[0], float(best[0]), best[1], best[2]))
log("  endpoint sigma=24/73, lam=1: E=24/73=%.6f; no unweighted improvement."
    % (24/73))

# ----------------------------------------------------------------------
# 2. Zhai Lemma 3.2: exact piecewise integration of F^2
# ----------------------------------------------------------------------
def enum_deltas(Xmax):
    arr = []
    p = 1
    while p*(p+1)*(p+2) <= Xmax:
        lo, hi = 1, int((Xmax/(2.0*p))**(1.0/3.0))+2
        if p*hi*(p+hi)*(p+2*hi) <= Xmax:
            qmax = hi
        else:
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

def F2_integral(vals, U, V, k=k_main, kp=kp_main):
    """Exact integral over [U,V] of (L(u)-k u^{1/2}+kp u^{1/3})^2."""
    U = float(U); V = float(V)
    idx = int(np.searchsorted(vals, U, side='left'))
    segs = []
    currL = idx
    prev = U
    for v in vals[idx:]:
        v = float(v)
        if v > V: break
        if v > prev:
            segs.append((prev, v, currL))
            prev = v
        currL += 1
    if prev < V:
        segs.append((prev, V, currL))
    kk = k*k; kpp = kp*kp; kkp = k*kp
    def A(u, L):
        return (L*L*u + kk*u*u/2 + kpp*3.0/5.0*u**(5.0/3.0)
                - 2*L*k*(2.0/3.0)*u**1.5
                + 2*L*kp*(3.0/4.0)*u**(4.0/3.0)
                - 2*kkp*(6.0/11.0)*u**(11.0/6.0))
    tot = 0.0
    for lo_, hi_, L in segs:
        if hi_ > lo_:
            tot += A(hi_, L) - A(lo_, L)
    return tot

log("\n# 2. Exact verification of Zhai L2 bound: int_U^{2U} |F(u)|^2 du")
Umax = 30000000
t0 = time.time()
valsF = enum_deltas(2*Umax)
log("  enumerated all Delta <= %d: N_terms=%d (%.1fs)"
    % (2*Umax, len(valsF), time.time()-t0))
prevI = None; prevU = None
for U in [10**3, 10**4, 10**5, 10**6, 10**7, 3*10**7]:
    I = F2_integral(valsF, U, 2*U)
    slope = ""
    if prevI is not None:
        sl = math.log(I/prevI)/math.log(U/prevU)
        slope = "  log-slope=%.4f" % sl
    log("  U=%9d  I(U)=%14.3f  I(U)/U^(5/4)=%.5f%s"
        % (U, I, I/U**1.25, slope))
    prevI, prevU = I, U
log("  => L2 exponent 5/4 is numerically stable; combined with R17 gives lambda=3/2.")
del valsF; gc.collect()

# ----------------------------------------------------------------------
# 3. OD-T numerics: NUFFT mean square, exact kernel sums, additive spikes
# ----------------------------------------------------------------------
def enum_logs(X):
    return np.log(enum_deltas(X).astype(np.float64))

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
    return A, tm

def trapz_I(A, a, b, dt=0.1):
    i0 = int(round(a/dt)); i1 = int(round(b/dt))
    x = np.abs(A[i0:i1+1])**2
    return float(dt*(0.5*x[0] + np.sum(x[1:-1]) + 0.5*x[-1]))

log("\n# 3a. Partial polynomial P_T=sum_{Delta<=54T^2} Delta^{-1/4-it}: NUFFT")
log("T      X          N      distinct   diag          I(P_T)        signed_OD   OD/diag   OD/(TlogT)")
for Tval in [200, 400, 800, 1600, 3200, 6400, 10000]:
    t0 = time.time()
    X = int(54*Tval*Tval)
    d = enum_deltas(X)
    vals, cnts = np.unique(d, return_counts=True)
    diag = float(Tval*np.sum(cnts.astype(np.float64)**2 * vals.astype(np.float64)**(-0.5)))
    logs = np.log(d.astype(np.float64))
    A, tm = nufft_partial(logs, 0.25)
    IP = trapz_I(A, Tval, 2*Tval)
    OD = IP - diag
    log("%5d  %.2e  %7d  %7d  %12.2f  %12.2f  %12.2f  %+.4f  %+.4f  (%.1fs)"
        % (Tval, X, len(d), len(vals), diag, IP, OD, OD/diag,
           OD/(Tval*math.log(Tval)), time.time()-t0))
    del d, vals, cnts, logs, A, tm; gc.collect()

log("\n# 3b. Direct exact kernel off-diagonal, abs bounds, additive spikes")
log("T      diag     signed_OD   true_abs_off  loose_abs_off  true_abs/diag loose/diag")
log("       maxN(h) h_argmax   D^{1/4} ratio  near_pairs(<=X/T)")
for Tval in [100, 200, 400]:
    X = int(54*Tval*Tval)
    d = enum_deltas(X)
    vals, cnts = np.unique(d, return_counts=True)
    D = vals.astype(np.float64)
    b = cnts.astype(np.float64)*D**(-0.25)
    diag = float(Tval*np.sum(cnts.astype(np.float64)**2*D**(-0.5)))
    N = len(vals)
    signed = 0.0; abs_true = 0.0; abs_loose = 0.0
    near_signed = 0.0; far_signed = 0.0
    for i in range(N-1):
        D1 = D[i]; b1 = b[i]
        D2 = D[i+1:]; b2 = b[i+1:]
        delta = np.log(D2/D1)
        h = D2 - D1
        K = (np.sin(2*Tval*delta) - np.sin(Tval*delta))/delta
        w = 2.0*b1*b2
        signed += np.sum(w*K)
        abs_true += np.sum(w*np.minimum(Tval, 2.0/delta))
        abs_loose += np.sum(w*np.minimum(Tval, X/np.maximum(h,1.0)))
        nm = h <= (D1/Tval)
        near_signed += np.sum(w[nm]*K[nm])
        far_signed += np.sum(w[~nm]*K[~nm])
    # additive spikes on all terms (with multiplicity)
    ds = np.sort(d)
    diffs = []
    for i in range(len(ds)-1):
        dd = ds[i+1:] - ds[i]
        diffs.append(dd[dd != 0])
    alld = np.concatenate(diffs)
    # count max N(h) via sort/bincount on differences (max h<=X)
    bc = np.bincount(alld.astype(np.int64), minlength=X+1)
    mx = int(bc.max()); arg = int(bc.argmax())
    near = int(np.sum(bc[1:min(X, int(X/Tval))+1]))
    log("%5d  %8.1f  %+10.2f  %12.1f  %13.1f  %11.3f  %8.3f"
        % (Tval, diag, signed, abs_true, abs_loose,
           abs_true/diag, abs_loose/diag))
    log("       %6d %8d  %8.2f %6.2f  %10d"
        % (mx, arg, X**0.25, mx/X**0.25, near))
    log("       near_signed=%+10.2f  far_signed=%+10.2f  (h<=Delta/T vs h>Delta/T)"
        % (near_signed, far_signed))
    del d, vals, cnts, D, b, ds, diffs, alld, bc; gc.collect()

log("\n# 3c. Cluster diagnostic for log-width 1/T bins: B_j=sum b, M_j=sum b^2")
log("T      bins    sumM        sumB2/sumM   maxB2/M   maxB")
for Tval in [100, 200, 400, 800, 1600, 3200, 6400]:
    X = int(54*Tval*Tval)
    d = enum_deltas(X)
    vals, cnts = np.unique(d, return_counts=True)
    D = vals.astype(np.float64)
    b = cnts.astype(np.float64)*D**(-0.25)
    idx = np.floor(np.log(D)/(1.0/Tval)).astype(np.int64)
    um, inv = np.unique(idx, return_inverse=True)
    B = np.bincount(inv, weights=b)
    M = np.bincount(inv, weights=b*b)
    neff = B*B/M
    log("%5d  %6d  %10.4f  %10.4f  %9.3f  %8.4f"
        % (Tval, len(um), np.sum(M), np.sum(B*B)/np.sum(M),
           neff.max(), np.max(np.abs(B))))
    del d, vals, cnts, D, b, idx, um, inv, B, M, neff; gc.collect()

# ----------------------------------------------------------------------
# 4. Benchmarks: exact constants and exponents
# ----------------------------------------------------------------------
log("\n# 4. Benchmarks")
# E8 all exact constant
C_E8 = (mp.mpf(240)**2 * mp.mpf(255)/8 / (2*mp.pi)**7
        * mp.zeta(mp.mpf(3)/2) * mp.zeta(mp.mpf(15)/2)
        * mp.zeta(mp.mpf(9)/2)**2 / mp.zeta(9))
log("E8 all: C_E8 = %.15f  (mean square ~ C_E8 T^8, exponent 8)" % float(C_E8))
log("E8 primitive: poles at rho/2 on Re=1/4; literal line mean square diverges;")
log("  typical size t^{7/2+o(1)}, hence not an L2 bounded-on-line model.")

# cusp form gamma ratio check
log("\nCusp form line: |L(1/4+it)|^2 ~ t |L(3/4-it)|^2, exponent 2 in T.")
for k in [2, 4, 12]:
    a = (k-1)/2.0
    for tt in [100, 1000]:
        val = float(abs(mp.gamma(mp.mpf(3)/4 + a - 1j*tt)
                        / mp.gamma(mp.mpf(1)/4 + a + 1j*tt))**2 / tt)
        if tt == 1000:
            log("  weight k=%2d (a=%.1f): |Gamma ratio|^2/t at t=1000: %.8f (->1)" % (k, a, val))
log("  exact leading constant: int_T^{2T}|L(1/4+it)|^2 dt ~ (3/2) C_f T^2,")
log("  C_f = sum_n |a_n|^2 n^{-3/2} (for sigma>1/2 mean square).")

# signed zeta quotient chi factor
log("\nSigned Z(s)=zeta(2s)/zeta(s): exponent 1/2 (with log under RH).")
for tt in [100, 1000, 10000]:
    chi = (mp.mpf(1)/4 + 1j*tt)
    # chi(s)=pi^{s-1/2} Gamma((1-s)/2)/Gamma(s/2)
    chival = mp.power(mp.pi, chi-mp.mpf(1)/2)*mp.gamma((1-chi)/2)/mp.gamma(chi/2)
    ratio = float(abs(chival)**2 / (tt/(2*mp.pi))**mp.mpf('0.5'))
    log("  t=%5d: |chi(1/4+it)|^2 / (t/2pi)^{1/2} = %.6f"
        % (tt, ratio))

# resonant provable model
log("\nNew provable resonant model Z_res(s)=zeta(2s)^2:")
log("  on Re s=1/4: Z_res(1/4+it)=zeta(1/2+2it)^2;")
log("  int_T^{2T}|Z_res|^2 dt = (1/2) int_{2T}^{4T}|zeta(1/2+iu)|^4 du")
log("  ~ (1/(2 pi^2)) T log^4 T  (Ingham 1926), constant=%.6f."
    % (1/(2*math.pi**2)))
log("  Structural feature: the two critical-line zeta factors coincide in frequency,")
log("  so the 2D Mellin-Barnes average collapses to a classical 1-variable fourth moment.")
log("  For B2 the frequencies t+y and 3t-y differ for every y except one resonant slice;")
log("  the y-integration over non-coincident frequencies produces the additive OD-T sum.")

log("\nDone. total wall = %.1fs" % (time.time()-TSTART))
with open(OUTPATH, 'w') as f:
    f.write("\n".join(OUT) + "\n")
print("wrote", OUTPATH)
