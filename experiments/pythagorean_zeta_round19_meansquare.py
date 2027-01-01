#!/usr/bin/env python3
r"""
Round 19: mean square of A(s)=xi_{B2}(s) at Re s=1/4.

Output: experiments/output_round19_meansquare.txt

Sections:
  1. Exact exponent arithmetic for the new bin/local-shell theorem:
        theta = 23/146 (Zhai pointwise F bound)
        beta  = 5/4    (Zhai L2 bound for F)
        lambda(theta,beta) = 1 + theta/(theta + 3/2 - beta)
     -> lambda = 165/119 = 1.38655... (unconditional, beats 3/2).
     Perron exponents, Hardy convexity, conditional theta=1/8 -> 4/3.
  2. Exact F^2 scaling to U=1e11 (testing sharpness of beta=5/4).
  3. Arithmetic structure of Delta=pq(p+q)(p+2q):
       - multiplicity r(Delta), scaling Delta(gp,gq)=g^4 Delta(p,q);
       - local shell occupancy N_j in log-width 1/T bins, T up to 1e6;
       - cluster ratio sum B_j^2 / sum M_j, max B_j^2/M_j, max N_j;
       - direct additive spikes N(h) for T<=800.
  4. Signed off-diagonal via NUFFT up to T=40000/80000.
  5. Benchmarks/transfer: E8, cusp, signed zeta, Z_Delta, Perron table.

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
OUTPATH = os.path.join(HERE, 'output_round19_meansquare.txt')

k_main  = float(mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
theta = Fraction(23,146)
beta  = Fraction(5,4)

log("# ===== Round 19 mean-square at Re s=1/4 for A(s)=xi_{B2}(s) =====")
log("# k = %.12f   k' = %.12f" % (k_main, kp_main))
log("# theta_Zhai=23/146=%.8f ; beta_Zhai=5/4=%.4f" % (float(theta), float(beta)))

# ----------------------------------------------------------------------
# 1. Exact exponent arithmetic: new bin theorem
# ----------------------------------------------------------------------
def lam_bin(th, be):
    # Stieltjes/bin balance: max(sqrt(X), T X^th) vs T^2 X^(be-3/2).
    # If th >= (be-1)/2 the T X^th term balances the tail;
    # otherwise the sqrt(X) term dominates and lambda = 1/(2-be).
    if th >= (be - 1)/2:
        return 1 + th/(th + Fraction(3,2) - be)
    return Fraction(1, 2 - be)

def alpha_bin(th, be):
    if th >= (be - 1)/2:
        return 1/(th + Fraction(3,2) - be)
    return Fraction(2, 2 - be)

def E_perron(lam, sigma=Fraction(1,4)):
    return (lam - 1 + 2*sigma)/(lam + 1)

log("\n# 1. Exponent arithmetic: bin/local-shell bound + Stieltjes L2 tail")
log("Formula (theta>=(beta-1)/2): alpha=1/(theta+3/2-beta), lambda=1+theta/(theta+3/2-beta).")
log("For theta<(beta-1)/2 the sqrt(X) term dominates: alpha=2/(2-beta), lambda=1/(2-beta)=4/3.")
log("CL-T on all four balanced-AFE terms gives lambda=1 directly (no Stieltjes tail).")
rows = [
    ("Zhai theta=23/146, beta=5/4 [PROVED]", Fraction(23,146), Fraction(5,4)),
    ("Huxley generic theta=1/6, beta=5/4", Fraction(1,6), Fraction(5,4)),
    ("conjectural theta=1/8, beta=5/4", Fraction(1,8), Fraction(5,4)),
    ("theta=1/16 (<1/8, sqrt(X)-dominated), beta=5/4", Fraction(1,16), Fraction(5,4)),
]
for name, th, be in rows:
    al = alpha_bin(th,be); la = lam_bin(th,be); E = E_perron(la)
    log("%-42s theta=%-8s beta=%-5s alpha=%-10s=%.6f lambda=%-10s=%.6f E_Perron=%-10s=%.6f"
        % (name, th, be, al, float(al), la, float(la), E, float(E)))

lam_new = lam_bin(theta,beta)
alpha_new = alpha_bin(theta,beta)
log("\nNew unconditional: alpha=%s=%.6f, lambda=%s=%.6f"
    % (alpha_new, float(alpha_new), lam_new, float(lam_new)))
log("Compare: old R17 lambda=419/273=%.6f ; R18 lambda=3/2=1.500000"
    % (419/273))
log("Perron E=(lambda-1/2)/(lambda+1): old 565/1384=%.6f ; R18 2/5=0.400000 ; new %s=%.6f ; ideal lam=1 -> 1/4=0.25"
    % (float(E_perron(Fraction(419,273))), E_perron(lam_new), float(E_perron(lam_new))))
log("Zhai RH unweighted 127/616=%.6f ; new Perron still larger -> no unweighted improvement." % (127/616))

# boundary and residue exponents at optimal X=T^alpha
log("\nAt optimal X=T^alpha (alpha=%s):" % alpha_new)
log("  polynomial P_X: T X^theta -> exponent 1+theta*alpha = %s = %.6f"
    % (1+theta*alpha_new, float(1+theta*alpha_new)))
log("  tail main T^2 X^(beta-3/2): exponent 2+(beta-3/2)*alpha = %s = %.6f"
    % (2+(beta-Fraction(3,2))*alpha_new, float(2+(beta-Fraction(3,2))*alpha_new)))
log("  boundary T X^(2theta-1/2): exponent 1+(2theta-1/2)*alpha = %s = %.6f"
    % (1+(2*theta-Fraction(1,2))*alpha_new, float(1+(2*theta-Fraction(1,2))*alpha_new)))
log("  residue X^(1/2)/T: exponent alpha/2-1 = %s = %.6f"
    % (alpha_new/2-1, float(alpha_new/2-1)))

# sigma-dependent bound from same bin method
log("\nSigma-dependent bound: lambda(sigma) = lambda(1/4) - 2*alpha*(sigma-1/4)")
sig0 = Fraction(1,4)
sig_hit = sig0 + (lam_new-1)/(2*alpha_new)
log("  lambda(sigma)=%s - %s*(sigma-1/4); reaches 1 at sigma=%s=%.6f (compare Zhai 24/73=%.6f)"
    % (lam_new, 2*alpha_new, sig_hit, float(sig_hit), 24/73))

# Hardy convexity envelope with new anchor and Zhai point (24/73,1)
a = Fraction(24,73); b = Fraction(1,4)
best = None
for j in range(0,401):
    sig = b + (a-b)*Fraction(j,400)
    lam = 1 + (lam_new-1)*(a-sig)/(a-b)
    E = (lam - 1 + 2*sig)/(lam + 1)
    if best is None or E < best[0]:
        best = (E, sig, lam)
log("Hardy convexity with (1/4,%s) and (24/73,1): min E=%s=%.6f at sigma=%s, lam=%s"
    % (lam_new, best[0], float(best[0]), best[1], best[2]))
log("  (minimum at 24/73; no unweighted improvement; new anchor lowers envelope but not floor.)")

# ----------------------------------------------------------------------
# 2. Zhai L2 scaling at larger U (sharpness of beta=5/4)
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

log("\n# 2. Exact verification of beta=5/4: int_U^{2U}|F(u)|^2 du")
Umax = 10**11
t0 = time.time()
valsF = enum_deltas(2*Umax)
log("  enumerated all Delta <= %d: N_terms=%d (%.1fs)"
    % (2*Umax, len(valsF), time.time()-t0))
prevI = None; prevU = None
for U in [10**3, 10**4, 10**5, 10**6, 10**7, 10**8, 10**9, 10**10, 10**11]:
    I = F2_integral(valsF, U, 2*U)
    slope = ""
    if prevI is not None:
        sl = math.log(I/prevI)/math.log(U/prevU)
        slope = "  log-slope=%.4f" % sl
    log("  U=%12d  I(U)=%18.3f  I(U)/U^(5/4)=%.5f%s"
        % (U, I, I/U**1.25, slope))
    prevI, prevU = I, U
log("  => beta=5/4 stable over 8 decades; no power improvement in L2 input.")
del valsF; gc.collect()

# ----------------------------------------------------------------------
# 3. Arithmetic structure and cluster diagnostics
# ----------------------------------------------------------------------
def cluster_stats(Tval, X=None):
    if X is None: X = int(54*Tval*Tval)
    d = enum_deltas(X)
    vals, cnts = np.unique(d, return_counts=True)
    D = vals.astype(np.float64)
    cf = cnts.astype(np.float64)
    b = cf * D**(-0.25)
    b2 = (cf*cf) * D**(-0.5)
    # bin index by log(D)/(1/T)
    idx = np.floor(np.log(D)*Tval).astype(np.int64)
    um, inv = np.unique(idx, return_inverse=True)
    B = np.bincount(inv, weights=b)
    M = np.bincount(inv, weights=b2)
    N = np.bincount(inv, weights=cf)
    sumB2 = float(np.sum(B*B)); sumM = float(np.sum(M))
    maxN = float(np.max(N)) if len(N) else 0.0
    maxB2M = float(np.max(B*B/M)) if len(M) else 0.0
    maxr = int(np.max(cnts))
    nterms = int(len(d)); ndistinct = int(len(vals)); nbins = int(len(M))
    del d, vals, cnts, D, cf, b, b2, idx, um, inv, B, M, N
    gc.collect()
    return dict(T=Tval, X=X, Nterms=nterms, distinct=ndistinct,
                sumB2=sumB2, sumM=sumM, ratio=sumB2/sumM,
                maxB2M=maxB2M, maxN=maxN, maxr=maxr,
                bins=nbins)

log("\n# 3a. Local shell occupancy / cluster diagnostics, X=54 T^2")
log("T        X            terms    distinct  occ_bins  sumM     sumB2/sumM  maxB2/M   maxN_j   maxr(Delta)")
for Tval in [100, 200, 400, 800, 1600, 3200, 6400, 10000,
             20000, 50000, 100000, 300000, 1000000]:
    t0 = time.time()
    st = cluster_stats(Tval)
    log("%-8d %.3e  %8d %8d %9d %9.4f %10.4f %9.3f %8.2f %8d  (%.1fs)"
        % (Tval, st['X'], st['Nterms'], st['distinct'], st['bins'],
           st['sumM'], st['ratio'], st['maxB2M'], st['maxN'], st['maxr'],
           time.time()-t0))

# check cluster ratio for several bin widths at T=10000
log("\n# 3b. Bin-width robustness at T=10000 (width lambda/T in log)")
T0 = 10000; X0 = int(54*T0*T0)
d0 = enum_deltas(X0)
vals0, cnts0 = np.unique(d0, return_counts=True)
D0 = vals0.astype(np.float64); cf0 = cnts0.astype(np.float64)
b0 = cf0*D0**(-0.25); b20 = (cf0*cf0)*D0**(-0.5)
for lamw in [0.5, 1.0, 2.0, 4.0]:
    idxw = np.floor(np.log(D0)/(lamw/T0)).astype(np.int64)
    umw, invw = np.unique(idxw, return_inverse=True)
    Bw = np.bincount(invw, weights=b0)
    Mw = np.bincount(invw, weights=b20)
    Nw = np.bincount(invw, weights=cf0)
    log("  width=%.1f/T: bins=%d sumB2/sumM=%.4f maxB2/M=%.3f maxN=%.2f"
        % (lamw, len(Mw), np.sum(Bw*Bw)/np.sum(Mw),
           np.max(Bw*Bw/Mw), np.max(Nw)))
del d0, vals0, cnts0, D0, cf0, b0, b20; gc.collect()

# representation multiplicity and g^4 scaling check at X=1e8
log("\n# 3c. Representation multiplicity r(Delta) and scaling Delta(gp,gq)=g^4 Delta(p,q)")
Xr = 10**8
dr = enum_deltas(Xr)
valsr, cntsr = np.unique(dr, return_counts=True)
maxr = int(cntsr.max()); argmaxr = int(valsr[np.argmax(cntsr)])
log("  Delta<=%d: terms=%d distinct=%d max r(Delta)=%d at Delta=%d"
    % (Xr, len(dr), len(valsr), maxr, argmaxr))
# check scaling on a few primitive seeds
log("  scaling examples: Delta(1,1)=6, Delta(2,2)=96=2^4*6, Delta(3,3)=486=3^4*6")
# count fraction of terms with gcd(p,q)>1 for Delta<=1e6
Xg = 10**6
# enumerate with gcd flag
frac_num = 0; frac_den = 0
p = 1
while p*(p+1)*(p+2) <= Xg:
    q = 1
    while p*q*(p+q)*(p+2*q) <= Xg:
        frac_den += 1
        if math.gcd(p,q) > 1: frac_num += 1
        q += 1
    p += 1
log("  Delta<=1e6: terms=%d, nonprimitive (gcd(p,q)>1) fraction=%.4f"
    % (frac_den, frac_num/max(1,frac_den)))
del dr, valsr, cntsr; gc.collect()

# direct additive spikes N(h) for T<=800
log("\n# 3d. Direct additive spikes N(h), exact kernel sums, near/far")
log("T      diag     signed_OD   true_abs_off  loose_abs_off  true/diag loose/diag")
log("       maxN(h) h_argmax   D^{1/4} ratio  near_pairs(<=X/T)  near_signed far_signed")
for Tval in [100, 200, 400, 800]:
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
    ds = np.sort(d)
    diffs = []
    for i in range(len(ds)-1):
        dd = ds[i+1:] - ds[i]
        diffs.append(dd[dd != 0])
    alld = np.concatenate(diffs)
    bc = np.bincount(alld.astype(np.int64), minlength=X+1)
    mx = int(bc.max()); arg = int(bc.argmax())
    near = int(np.sum(bc[1:min(X, int(X/Tval))+1]))
    log("%5d  %8.1f  %+10.2f  %12.1f  %13.1f  %11.3f  %8.3f"
        % (Tval, diag, signed, abs_true, abs_loose,
           abs_true/diag, abs_loose/diag))
    log("       %6d %8d  %8.2f %6.2f  %10d  %+10.2f %+10.2f"
        % (mx, arg, X**0.25, mx/X**0.25, near, near_signed, far_signed))
    del d, vals, cnts, D, b, ds, diffs, alld, bc; gc.collect()

# ----------------------------------------------------------------------
# 4. NUFFT signed off-diagonal at larger T
# ----------------------------------------------------------------------
def nufft_partial(logs, sigma, M, dt=0.1, K=9, sigma_factor=4.0, chunk=2_000_000):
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

log("\n# 4. NUFFT signed OD for P_T=sum_{Delta<=54T^2} Delta^{-1/4-it}")
log("T        X            N      distinct  diag          I(P_T)        signed_OD   OD/diag   OD/(TlogT)")
for Tval in [200, 400, 800, 1600, 3200, 6400, 10000, 20000, 40000]:
    t0 = time.time()
    X = int(54*Tval*Tval)
    d = enum_deltas(X)
    vals, cnts = np.unique(d, return_counts=True)
    diag = float(Tval*np.sum(cnts.astype(np.float64)**2 * vals.astype(np.float64)**(-0.5)))
    logs = np.log(d.astype(np.float64))
    # choose M so tmax > 2T*1.1
    M = 1 << 20
    while 0.1*M/2 < 2.2*Tval:
        M <<= 1
    A, tm = nufft_partial(logs, 0.25, M=M, dt=0.1)
    IP = trapz_I(A, Tval, 2*Tval)
    OD = IP - diag
    log("%-8d %.2e  %7d  %7d  %12.2f  %12.2f  %12.2f  %+.4f  %+.4f  (%.1fs, M=%d)"
        % (Tval, X, len(d), len(vals), diag, IP, OD, OD/diag,
           OD/(Tval*math.log(Tval)), time.time()-t0, M))
    del d, vals, cnts, logs, A, tm; gc.collect()

# ----------------------------------------------------------------------
# 5. Benchmarks and transfer
# ----------------------------------------------------------------------
log("\n# 5. Benchmarks / transfer")
C_E8 = (mp.mpf(240)**2 * mp.mpf(255)/8 / (2*mp.pi)**7
        * mp.zeta(mp.mpf(3)/2) * mp.zeta(mp.mpf(15)/2)
        * mp.zeta(mp.mpf(9)/2)**2 / mp.zeta(9))
log("E8 all: C_E8 = %.15f (mean square ~ C_E8 T^8, exponent 8)" % float(C_E8))
log("E8 primitive: poles at rho/2 on Re=1/4; literal line mean square diverges.")
log("Cusp form line: int_T^{2T}|L(1/4+it)|^2 dt ~ (3/2) C_f T^2 (exponent 2).")
log("Signed Z=zeta(2s)/zeta(s): exponent 1/2 (with log under RH).")
log("Z_res=zeta(2s)^2: mean square ~ (1/(2 pi^2)) T log^4 T = T^{1+o(1)}.")
log("New A(s) bound: exponent 165/119=%.6f, between signed Z (1/2) and cusp (2),"
    % float(lam_new))
log("  much below E8 all (8), above target 1.")
log("Z_Delta(s)=A(s)/[(1+2^{-2s})zeta(4s)] on Re=1/4: |1/zeta(1+4it)| << log^C t")
log("  (standard zero-free region; under RH t^eps), so same T^{165/119+eps} bound.")
log("  At sigma>1/4 the same bin/tail method gives lambda(sigma)<=%s - %s*(sigma-1/4),"
    % (lam_new, 2*alpha_new))
log("  reaching lambda=1 at sigma=24/73; no improvement at sigma=1/8.")
log("Weighted smoothed theorem (Round 11): O(X^{1/8+eps}) under RH via polynomial bounds;")
log("  unchanged by the new mean-square bound.")
log("Perron unweighted: new E=211/568=%.6f vs old 2/5=0.4; still > Zhai 127/616=%.6f."
    % (float(E_perron(lam_new)), 127/616))

log("\nDone. total wall = %.1fs" % (time.time()-TSTART))
with open(OUTPATH, 'w') as f:
    f.write("\n".join(OUT) + "\n")
print("wrote", OUTPATH)
