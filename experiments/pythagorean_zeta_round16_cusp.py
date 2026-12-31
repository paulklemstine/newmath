#!/usr/bin/env python3
r"""
Round 16 (2026-12-30): Primitive cusp-form L-function quotients
    Z_{f,d}(s) = L(s,f) / zeta(d s),   d = 2,4,6,
as oscillatory scaled-zero objects with no main pole.

Theory tested numerically:
  * normalized coefficients lambda_f(n) = a_n / n^((k-1)/2),
    L(s,f) = sum lambda_f(n) n^-s, entire, FE s <-> 1-s;
  * b_n = sum_{m^d | n} mu(m) lambda_f(n/m^d) = coefficients of L(s,f)/zeta(ds);
  * poles at s = rho/d (zeros of zeta) unless cancelled by L(rho/d,f)=0,
    zero at s=1/d, no geometric main pole; under RH (kernel-checked in family 384)
    smoothed sums are pure zero sums + O_{w,eps}(X^{1/(2d)+eps});
  * frequency detection for Delta (1.12.a.a), 32.2.a.a (weight 2, CM Q(i)),
    9.4.a.a (weight 4, CM Q(sqrt-3)) and d=2,4,6;
  * direct evaluation of L(rho/d,f), residue amplitude/phase prediction;
  * exact Z(0,f) = -2 L(0,f), independent of d.

Coefficients:
  Delta: tau(n) exact via PARI mfcoefs; lambda = tau(n)/n^(11/2).
  32.2.a.a = eta(4z)^2 eta(8z)^2: a_n = (1/4) sum_{N(w)=n} chi_1(w) w, w in Z[i].
  9.4.a.a  = eta(3z)^8:          a_n = (1/6) sum_{N(w)=n} chi_3(w) w^3, w in Z[omega].
  Both CM forms are generated exactly by compiled C lattice enumerations (int64).

Usage:
  python3 pythagorean_zeta_round16_cusp.py [NMAX] > output_round16_cusp.txt
  (default NMAX = 10^7; optional smaller value only for quick tests)
"""
import os, sys, math, time, subprocess, gc, tempfile
import numpy as np
import mpmath as mp
import cypari2

mp.mp.dps = 30
T0 = time.time()
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10**7
TMP = tempfile.mkdtemp(prefix="round16_cusp_", dir="/tmp/opencode")
NGRID = 6000
XMIN = 2.0
MFFT = 1 << 18
NZERO = 20
NK = 7          # first K frequencies for null tests
NAMP = 4        # direct L(rho/d,f) amplitude check for first NAMP zeros

def log(msg):
    print(f"[time {time.time()-T0:7.2f}s] {msg}", flush=True)

def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)

def wrap(x):
    return (x + np.pi) % (2 * np.pi) - np.pi

# ============================================================================
# 0. Riemann zeros
# ============================================================================
hdr("0. Riemann zeros and parameter summary")
mp.mp.dps = 40
GAMMA = np.array([float(mp.zetazero(j).imag) for j in range(1, NZERO + 1)])
RHOS = [mp.zetazero(j) for j in range(1, NAMP + 1)]
ZETAP = [mp.diff(mp.zeta, r) for r in RHOS]
mp.mp.dps = 30
print("First 12 ordinates gamma_j:")
print("  " + "  ".join(f"{g:.6f}" for g in GAMMA[:12]))
print(f"NMAX = {NMAX:,}; log-X grid N={NGRID}, X in [{XMIN}, {0.995*NMAX:.6g}]")
print(f"FFT zero-padding M={MFFT}; direct amplitude check for first {NAMP} zeros")

# ============================================================================
# 1. Coefficients lambda_f(n)
# ============================================================================
hdr("1. Coefficients: Delta via PARI; CM forms via exact lattice sums")
log("computing Delta coefficients (PARI mfcoefs)")
pari = cypari2.Pari()
pari.allocatemem(12 * 1024**3)
v = pari(f"mfcoefs(mfDelta(), {NMAX})")
tau = np.fromiter((float(x) for x in v), dtype=np.float64, count=NMAX + 1)
del v
aD_small = tau[:401].copy()
log(f"Delta tau(n) converted; first coeffs = {tau[1:9]}")

C_GAUSS = r'''
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  long N=atol(argv[1]); long R=(long)sqrt((double)N)+1;
  int64_t *a=calloc((size_t)N+1,sizeof(int64_t));
  if(!a) return 2;
  for(long x=-R;x<=R;x++){
    double rem=(double)N-(double)x*(double)x;
    if(rem<0) continue;
    long ymax=(long)sqrt(rem);
    for(long y=-ymax;y<=ymax;y++){
      long n=x*x+y*y; if(n==0||n>N) continue;
      if(((x+y)&1)==0) continue;       /* (1+i) divides x+iy */
      int r;
      if(x&1){ r = (((y-(x-1))%4+4)%4==0) ? 0 : 2; }
      else   { r = (((y-(x+1))%4+4)%4==0) ? 1 : 3; }
      long val = (r==0)?x:(r==1)?y:(r==2)?-x:-y;
      a[n]+=val;
    }
  }
  FILE*f=fopen(argv[2],"wb");
  fwrite(a,sizeof(int64_t),(size_t)N+1,f); fclose(f);
  free(a); return 0;
}
'''
C_EIS = r'''
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  long N=atol(argv[1]); long B=(long)(2.0*sqrt((double)N/3.0))+3;
  int64_t *a=calloc((size_t)N+1,sizeof(int64_t));
  if(!a) return 2;
  for(long b=-B;b<=B;b++){
    double disc=4.0*(double)N-3.0*(double)b*(double)b;
    if(disc<0) continue;
    double s=sqrt(disc);
    long amin=(long)ceil(((double)b-s)/2.0);
    long amax=(long)floor(((double)b+s)/2.0);
    for(long aa=amin;aa<=amax;aa++){
      long n=aa*aa-aa*b+b*b; if(n==0||n>N) continue;
      long c=(aa+b)%3; if(c<0)c+=3; if(c==0) continue;
      int chi=(c==1)?1:-1;
      /* z^3 = A + Bw; 2 Re(z^3)=2A-B, w=e^{2pi i/3} */
      __int128 A=(__int128)aa*aa*aa - 3*(__int128)aa*b*b + (__int128)b*b*b;
      __int128 Bb=3*(__int128)aa*aa*b - 3*(__int128)aa*b*b;
      __int128 re2=2*A-Bb;
      a[n] += (int64_t)(chi*(long long)re2);
    }
  }
  FILE*f=fopen(argv[2],"wb");
  fwrite(a,sizeof(int64_t),(size_t)N+1,f); fclose(f);
  free(a); return 0;
}
'''
for nm, src in [("gauss", C_GAUSS), ("eis", C_EIS)]:
    cpath = os.path.join(TMP, nm + ".c")
    with open(cpath, "w") as f:
        f.write(src)
    subprocess.run(["gcc", "-O3", "-march=native", "-o", os.path.join(TMP, nm), cpath, "-lm"], check=True)
log("compiled lattice enumerators")
t = time.time()
subprocess.run([os.path.join(TMP, "gauss"), str(NMAX), os.path.join(TMP, "ag.bin")], check=True)
subprocess.run([os.path.join(TMP, "eis"), str(NMAX), os.path.join(TMP, "ae.bin")], check=True)
log(f"C lattice enumerations done in {time.time()-t:.2f}s")

ag = np.fromfile(os.path.join(TMP, "ag.bin"), dtype=np.int64).astype(np.float64)
ag /= 4.0
ae = np.fromfile(os.path.join(TMP, "ae.bin"), dtype=np.int64).astype(np.float64)
ae /= 12.0
for fn in ("ag.bin", "ae.bin"):
    try: os.remove(os.path.join(TMP, fn))
    except OSError: pass
print("32.2.a.a integer check max|a-round(a)| =", np.max(np.abs(ag - np.round(ag))))
print("9.4.a.a  integer check max|a-round(a)| =", np.max(np.abs(ae - np.round(ae))))
print("32.2.a.a first coeffs:", np.round(ag[1:16]).astype(int).tolist())
print("9.4.a.a  first coeffs:", np.round(ae[1:16]).astype(int).tolist())
a32_small = ag[:401].copy()
a9_small = ae[:401].copy()

narr = np.arange(NMAX + 1, dtype=np.float64)
lamD = np.zeros(NMAX + 1, dtype=np.float64)
lamD[1:] = tau[1:] / np.power(narr[1:], 5.5)
del tau
lam32 = np.zeros(NMAX + 1, dtype=np.float64)
lam32[1:] = ag[1:] / np.sqrt(narr[1:])
del ag
lam9 = np.zeros(NMAX + 1, dtype=np.float64)
lam9[1:] = ae[1:] / np.power(narr[1:], 1.5)
del ae
gc.collect()
print("max |lambda| on range: Delta %.4f, 32.2.a.a %.4f, 9.4.a.a %.4f" %
      (np.max(np.abs(lamD)), np.max(np.abs(lam32)), np.max(np.abs(lam9))))

# Mobius up to sqrt(NMAX)
MSIEVE = int(math.isqrt(NMAX)) + 3
def mobius_sieve(n):
    mu = np.ones(n + 1, dtype=np.int8); mu[0] = 0
    comp = bytearray(n + 1); primes = []
    for i in range(2, n + 1):
        if not comp[i]:
            primes.append(i); mu[i] = -1
        for p in primes:
            v = i * p
            if v > n: break
            comp[v] = 1
            if i % p == 0:
                mu[v] = 0; break
            mu[v] = -mu[i]
    return mu
MU = mobius_sieve(MSIEVE)
log(f"Mobius sieve to {MSIEVE} done")

FORMS = [
    dict(name="Delta", label="1.12.a.a", k=12, N=1, w=1, lam=lamD, asmall=aD_small),
    dict(name="f32",   label="32.2.a.a", k=2,  N=32, w=-1, lam=lam32, asmall=a32_small),
    dict(name="f9",    label="9.4.a.a",  k=4,  N=9,  w=1,  lam=lam9,  asmall=a9_small),
]

# Check eta-product values against explicit products for n<=60 (integer exact)
def eta_product_coeff(steps_powers, Nmax):
    arr = [0] * (Nmax + 1); arr[0] = 1
    for step, power in steps_powers:
        for k in range(1, Nmax // step + 1):
            coeffs = [math.comb(power, j) * ((-1) ** j) for j in range(power + 1)]
            new = [0] * (Nmax + 1)
            for i, val in enumerate(arr):
                if val:
                    for j, c in enumerate(coeffs):
                        idx = i + step * k * j
                        if idx > Nmax: break
                        new[idx] += val * c
            arr = new
    return arr
prod32 = eta_product_coeff([(4, 2), (8, 2)], 63)
prod9 = eta_product_coeff([(3, 8)], 63)
chk32 = np.array([prod32[n - 1] for n in range(1, 61)], dtype=float)
chk9 = np.array([prod9[n - 1] for n in range(1, 61)], dtype=float)
print("eta check 32.2.a.a max diff n<=60:", np.max(np.abs(a32_small[1:61] - chk32)))
print("eta check 9.4.a.a  max diff n<=60:", np.max(np.abs(a9_small[1:61] - chk9)))

# ============================================================================
# 2. Completed L-functions, Fricke signs, Z(0) = -2 L(0,f)
# ============================================================================
hdr("2. L-normalization, Fricke signs, Z(0,f) = -2 L(0,f)")

def fricke_check(form):
    N, k, w, a = form["N"], form["k"], form["w"], form["asmall"]
    M = len(a) - 1
    n = np.arange(1, M + 1, dtype=np.float64)
    y = 0.5
    q = np.exp(-2 * np.pi * y)
    f_y = np.sum(a[1:] * q**n)
    q2 = np.exp(-2 * np.pi / (N * y))
    f_inv = np.sum(a[1:] * q2**n)
    ratio = f_inv / (N**(k / 2) * y**k * f_y * (complex(1j)**k).real)
    return ratio

for form in FORMS:
    r = fricke_check(form)
    print(f"{form['name']:>5} ({form['label']}): Fricke ratio = {r:+.12f}  (expected {form['w']:+d}, err {abs(r-form['w']):.1e})")

def make_Lnorm(form, M=300):
    N, k, w = form["N"], form["k"], form["w"]
    a = form["asmall"][:M + 1]
    coeffs = [mp.mpf(float(x)) for x in a[1:]]
    aexp = mp.mpf(k - 1) / 2
    y0 = 1 / mp.sqrt(N)
    ik = mp.mpc(0, 1) ** k
    def fiy(y):
        q = mp.e ** (-2 * mp.pi * y)
        s = mp.mpf(0)
        for c in reversed(coeffs):
            s = s * q + c
        return s * q
    def Lnorm(sn):
        ss = sn + aexp
        def integ(y):
            fy = fiy(y)
            t1 = y ** (ss - 1)
            t2 = w * mp.power(N, mp.mpf(k) / 2 - ss) * ik * y ** (k - ss - 1)
            return fy * (t1 + t2)
        I = mp.quad(integ, [y0, y0 + 0.5, y0 + 2, y0 + 5, mp.inf])
        return mp.power(2 * mp.pi, ss) / mp.gamma(ss) * I
    return Lnorm

for form in FORMS:
    t = time.time()
    form["L"] = make_Lnorm(form, M=300)
    L2_int = form["L"](mp.mpf(2))
    # direct series at s=2 over the full coefficient range
    n = np.arange(1, NMAX + 1, dtype=np.float64)
    L2_dir = float(np.sum(form["lam"][1:] / (n * n)))
    L0 = form["L"](mp.mpf(0))
    form["Z0"] = float(-2 * mp.re(L0))
    print(f"{form['name']:>5}: L(2) integral={float(mp.re(L2_int)):.12f}, direct(Nmax)={L2_dir:.12f}, diff={float(mp.re(L2_int))-L2_dir:+.2e}")
    print(f"       L(0)={float(mp.re(L0)):.15f},  Z(0)=-2 L(0)={form['Z0']:+.15f}  (d-independent)  [{time.time()-t:.2f}s]")
    del n

# ============================================================================
# 3. Spectrum engine
# ============================================================================
def build_b(lam, d):
    b = lam.copy()
    M = int(round(NMAX ** (1.0 / d)))
    while (M + 1) ** d <= NMAX: M += 1
    while M ** d > NMAX: M -= 1
    for m in range(2, M + 1):
        if MU[m] == 0: continue
        sh = m ** d
        if sh > NMAX: break
        L = NMAX // sh
        b[sh:sh * (L + 1):sh] += MU[m] * lam[1:L + 1]
    return b

def make_grid():
    t = np.linspace(np.log(XMIN), np.log(0.995 * NMAX), NGRID)
    X = np.exp(t)
    idx = np.minimum(np.floor(X).astype(np.int64), NMAX)
    return t, X, idx

def window_fft(t, res):
    n = len(t)
    w = np.hanning(n)
    y = (res - res.mean()) * w
    F = np.fft.rfft(y, MFFT)
    freq = 2 * np.pi * np.fft.rfftfreq(MFFT, d=t[1] - t[0])
    amp = np.abs(F) * 2 / w.sum()
    return freq, amp, w

def projection(t, res, w, f0):
    y = (res - res.mean()) * w
    c = np.sum(y * np.exp(-1j * f0 * t)) / w.sum()
    return c

def null_tests(t, res, freq, amp, fpred, label, nK=NK, seed=20261230):
    K = min(nK, len(fpred))
    fpred = np.asarray(fpred[:K], dtype=float)
    band = (freq >= max(0.2, fpred[0] - 1.0)) & (freq <= fpred[-1] + 1.2)
    fb = freq[band]; ab = amp[band]
    sab = np.sort(ab); nb = len(sab)
    def interp(f):
        return np.interp(f, freq, amp)
    Ap = interp(fpred)
    pvals = np.maximum((nb - np.searchsorted(sab, Ap)) / nb, 1.0 / nb)
    Tobs = float(-2 * np.sum(np.log(pvals)))
    rng = np.random.default_rng(seed)
    Ts = []
    for _ in range(20):
        rf = rng.uniform(fb[0], fb[-1], size=(10000, K))
        ar = np.interp(rf, freq, amp)
        pos = np.searchsorted(sab, ar)
        pv = np.maximum((nb - pos) / nb, 1.0 / nb)
        Ts.append(-2 * np.sum(np.log(pv), axis=1))
    Ts = np.concatenate(Ts)
    p_rand = (np.sum(Ts >= Tobs) + 1) / (len(Ts) + 1)
    ds = np.linspace(-1.0, 1.0, 2001)
    St = np.array([np.sum(interp(fpred + dd) ** 2) for dd in ds])
    Sobs = float(np.sum(Ap ** 2))
    p_trans = (np.sum(St >= Sobs) + 1) / (len(ds) + 1)
    # shuffled-residual null at exact predicted frequencies
    n = len(t)
    w = np.hanning(n); wsum = w.sum()
    yw = (res - res.mean()) * w
    E = np.exp(-1j * np.outer(fpred, t))
    cobs = (E @ yw) / wsum
    stat_obs = float(np.sum(np.abs(cobs) ** 2))
    nsh = 500
    cnt = 0
    for _ in range(nsh):
        rsh = rng.permutation(res)
        ysh = (rsh - rsh.mean()) * w
        csh = (E @ ysh) / wsum
        if np.sum(np.abs(csh) ** 2) >= stat_obs:
            cnt += 1
    p_shuf = (cnt + 1) / (nsh + 1)
    print(f"  Null tests {label} (K={K} predicted frequencies):")
    print("    single-frequency empirical p: " + " ".join(f"{p:.4f}" for p in pvals))
    print(f"    Fisher T={Tobs:.3f}; random-freq p={p_rand:.4g} (200k draws); translation p={p_trans:.4g}; shuffle p={p_shuf:.4g} ({nsh} perms)")
    return dict(pvals=pvals, T=Tobs, p_rand=float(p_rand), p_trans=float(p_trans), p_shuf=float(p_shuf))

def analyze(form, d):
    name = form["name"]; lam = form["lam"]; Z0 = form["Z0"]
    hdr(f"3. {name} ({form['label']})  d={d}   Z=L(s,f)/zeta({d}s)")
    t0 = time.time()
    b = build_b(lam, d)
    # Dirichlet convolution check at s=2
    n = np.arange(1, NMAX + 1, dtype=np.float64)
    sb2 = float(np.sum(b[1:] / (n * n)))
    target = float(mp.re(form["L"](mp.mpf(2)) / mp.zeta(2 * d)))
    print(f"  Dirichlet-convolution check at s=2: sum b_n n^-2 = {sb2:.10f}, L(2)/zeta(2d)={target:.10f}, diff={sb2-target:+.2e}")
    del n

    t, X, idx = make_grid()
    nn = np.arange(NMAX + 1, dtype=np.longdouble)
    cb = np.cumsum(b, dtype=np.longdouble)
    nb = nn * b
    cnb = np.cumsum(nb, dtype=np.longdouble)
    nb2 = nn * nn * b
    cnb2 = np.cumsum(nb2, dtype=np.longdouble)
    del nb, nb2, nn
    S = np.asarray(cb[idx] - cnb[idx] / X, dtype=np.longdouble)
    res = np.asarray((S - Z0) / np.power(X, 1.0 / (2 * d)), dtype=np.float64)
    # raised triangular weight w2(y)=y(1-y)_+ : w2(0)=0, no Abel constant Z(0)
    S2 = np.asarray(cnb[idx] / X - cnb2[idx] / (X * X), dtype=np.float64)
    res2 = S2 / np.power(X, 1.0 / (2 * d))
    del cb, cnb, cnb2, b, S, S2
    gc.collect()
    residbin = 2 * np.pi / (t[-1] - t[0])
    print(f"  grid: t in [{t[0]:.3f},{t[-1]:.3f}], resolution 2pi/Delta t = {residbin:.4f}")
    print(f"  residual after subtracting Z(0): mean={res.mean():+.4f}, std={res.std():.4f}, min={res.min():+.4f}, max={res.max():+.4f}")
    # values at sample X
    for Xs in (1e3, 1e4, 1e5, 1e6, 0.9 * NMAX):
        if Xs < 0.995 * NMAX:
            k = int(np.searchsorted(X, Xs))
            k = min(k, NGRID - 1)
            print(f"    S(X) at X~{X[k]:.3e}: (S-Z0)/X^(1/(2d)) = {res[k]:+.4f}")
    freq, amp, w = window_fft(t, res)
    print(f"  Hann FFT spectrum: computed [{time.time()-t0:.2f}s]")
    print("  Predicted frequencies gamma_j/d, local peak (within 1.2 res), exact projection amplitudes:")
    print(f"  {'j':>2} {'f_pred':>8} {'f_peak':>8} {'err':>8} {'amp_pk':>8} {'amp_proj':>8} {'bg':>8} {'proj/bg':>7} {'pk/bg':>7}")
    for j in range(1, min(8, NZERO) + 1):
        f0 = GAMMA[j - 1] / d
        m = np.abs(freq - f0) < 1.2 * residbin
        if m.any():
            ii = np.where(m)[0]; kk = ii[np.argmax(amp[ii])]
            fpk = freq[kk]; apk = amp[kk]
        else:
            fpk = np.nan; apk = np.nan
        bgmask = (np.abs(freq - f0) < 4 * residbin) & (np.abs(freq - f0) > 1.0 * residbin)
        bg = float(np.median(amp[bgmask])) if bgmask.any() else float("nan")
        c = projection(t, res, w, f0)
        aproj = 2 * abs(c)
        mark = "*" if abs(fpk - f0) > 0.5 * residbin else " "
        print(f"  {j:2d} {f0:8.4f} {fpk:8.4f} {fpk-f0:+8.4f}{mark} {apk:8.5f} {aproj:8.5f} {bg:8.5f} {aproj/bg:7.2f} {apk/bg:7.2f}")
    nt = null_tests(t, res, freq, amp, GAMMA[:NK] / d,
                    f"{name} d={d} (gamma/{d})")

    # direct L(rho/d,f) and residue amplitude/phase prediction
    print(f"  Direct L(rho_j/d,f) and residue test (first {NAMP} zeros; C = d L / [rho(rho+d) zeta'(rho)]):")
    print(f"  {'j':>2} {'f_pred':>8} {'|L(rho/d,f)|':>13} {'2|C|_pred':>10} {'2|C|_obs':>10} {'obs/pred':>8} {'dphase':>9}")
    for j in range(1, NAMP + 1):
        rho = RHOS[j - 1]
        Lval = form["L"](rho / d)
        C = d * Lval / (rho * (rho + d) * ZETAP[j - 1])
        pred = 2 * float(abs(C)); pphase = float(mp.arg(C))
        f0 = float(mp.im(rho) / d)
        c = projection(t, res, w, f0)
        obs = 2 * abs(c); ophase = float(np.angle(c))
        print(f"  {j:2d} {f0:8.4f} {float(abs(Lval)):13.6f} {pred:10.5f} {obs:10.5f} {obs/pred:8.4f} {wrap(ophase-pphase):+9.4f}")

    # Sensitivity: raised triangular w2(y)=y(1-y)_+ (no Abel constant at s=0)
    freq2, amp2, w2 = window_fft(t, res2)
    print(f"  raised-triangular sensitivity w2(y)=y(1-y)_+: mean={res2.mean():+.5f}, std={res2.std():.5f}")
    print(f"  {'j':>2} {'f_pred':>8} {'f_peak':>8} {'err':>8} {'amp_pk':>8} {'amp_proj':>8} {'proj/bg':>7}")
    for j in range(1, 5):
        f0 = GAMMA[j - 1] / d
        m = np.abs(freq2 - f0) < 1.2 * residbin
        ii = np.where(m)[0]; kk = ii[np.argmax(amp2[ii])]
        bg = float(np.median(amp2[(np.abs(freq2 - f0) < 4 * residbin) & (np.abs(freq2 - f0) > residbin)]))
        c2 = projection(t, res2, w2, f0); ap = 2 * abs(c2)
        mark = "*" if abs(freq2[kk] - f0) > 0.5 * residbin else " "
        print(f"  {j:2d} {f0:8.4f} {freq2[kk]:8.4f} {freq2[kk]-f0:+8.4f}{mark} {amp2[kk]:8.5f} {ap:8.5f} {ap/bg:7.2f}")
    print(f"  done {name} d={d} [{time.time()-t0:.2f}s]", flush=True)
    return res, t, w, freq, amp, residbin, nt

# ============================================================================
# 4. Run all nine spectra
# ============================================================================
ALL = {}
for form in FORMS:
    for d in (2, 4, 6):
        ALL[(form["name"], d)] = analyze(form, d)

# ============================================================================
# 5. Summary / Selberg divisor check constants
# ============================================================================
hdr("5. Summary of nulls and Selberg-cancellation arithmetic")
for form in FORMS:
    for d in (2, 4, 6):
        nt = ALL[(form["name"], d)][-1]
        print(f"  {form['name']:>5} d={d}: Fisher p={nt['p_rand']:.4g}, trans p={nt['p_trans']:.4g}, shuffle p={nt['p_shuf']:.4g}; pvals=["
              + ",".join(f"{p:.3g}" for p in nt["pvals"]) + "]")
print("\nSelberg cancellation algebra (aligned product F_{f,d}(s)=L(s,f) Z_S((d/2)s)/zeta(ds)):")
print("  s=1/d   : zero of 1/zeta(ds) cancels pole of Z_S((d/2)s) at u=1/2 -> finite nonzero (unless L(1/d,f)=0)")
print("  s=2/d   : simple zero from Z_S(u=1), not cancelled (no geometric pole in cusp quotient)")
print("  s=r/d   : zero of Z_S((d/2)s) at u=rho/2 cancels pole of 1/zeta(ds); leaves ord L(rho/d,f)")
print("  s=1/d +- 2 i r_j/d : Maass zeros become zeros (multiplicity m_j), not poles")
print("  s=-2m/d : pole of 1/zeta(ds) cancelled by Selberg zero u=-m, order mu_m-1+ord L")
print("  s=-(2k-1)/d (k>=1): simple poles from Z_S((d/2)s) at u=1/2-k (unless L zero)")
print("  s=0     : boundary pole from Z_S(0); outside Re s>0")
print("\nAll done in %.2f s. ~/lean was not modified." % (time.time() - T0))
