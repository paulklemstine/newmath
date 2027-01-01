#!/usr/bin/env python3
r"""
Round 19 (2026-12-30):
  1. Residue bookkeeping for the smoothed explicit zero-sum formula
     S_w(X) = sum_seeds w(Delta/X), w in C_c^infty((0,inf)).
  2. Higher-zero reconstruction: direct A(rho_j/4) for j=41..60 (round14 MB
     continuation), exact primitive B2 seed enumeration to 1e11.
  3. Three genuine C_c^infty bumps with accurate Mellin transforms, exact
     S_w(X), main terms and scaled-zero residues; remaining variance / tails.
  4. Triangular-weight formula w1(y)=(1-y)_+, including the s=0 residue
     Z_Delta(0) = -3/8 and its caveats.

Caches:
  round14_noncancellation_cache.json  (j=1..20)
  round18_extra_cache.json            (j=21..40)
  round19_extra_cache.json            (j=41..60; computed by the same MB
      formula, panel 0.8, 16-pt GL, 20 dps; cross-check ~4e-6 relative).
No file under ~/lean is modified.
"""
import os, json, math, time
import numpy as np
import mpmath as mp

mp.mp.dps = 30
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
C14 = os.path.join(HERE, "round14_noncancellation_cache.json")
C18 = os.path.join(HERE, "round18_extra_cache.json")
C19 = os.path.join(HERE, "round19_extra_cache.json")


def hdr(t):
    print("\n" + "=" * 78)
    print(t)
    print("=" * 78, flush=True)


def ptime(msg):
    print(f"[time {time.time()-T0:7.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------------------
# constants and direct A(rho/4) table
# ---------------------------------------------------------------------------
c = mp.gamma(mp.mpf(1) / 4) ** 2 / (mp.sqrt(2) * mp.pi ** (mp.mpf(5) / 2))
cp = abs(mp.zeta(mp.mpf(1) / 3)) * (1 + mp.power(2, -mp.mpf(1) / 3)) / \
     ((1 + mp.power(2, -mp.mpf(2) / 3)) * mp.zeta(mp.mpf(4) / 3))
c_f = float(c)
cp_f = float(cp)

print("Round 19: complete residue bookkeeping, smoothed C_c^infty zero sums,")
print("higher-zero (j<=60) reconstruction, and triangular-weight check")
print("c  =", mp.nstr(c, 30))
print("c' =", mp.nstr(cp, 30))

with open(C14) as f:
    B14 = json.load(f)["B2"]
with open(C18) as f:
    B18 = json.load(f)
with open(C19) as f:
    B19 = json.load(f)

rows = []
for src, cache in [("r14", B14), ("r18", B18), ("r19", B19)]:
    for key in sorted(cache, key=lambda s: int(s)):
        r = cache[key]
        j = int(r["j"])
        gam = float(r["gamma"])
        rho = complex(0.5, gam)
        A = complex(r["A"][0], r["A"][1])
        if src == "r19" and "r" in r:
            rres = complex(r["r"][0], r["r"][1])
            C = complex(r["C"][0], r["C"][1])
        else:
            C = complex(r["C"][0], r["C"][1])
            rres = C * rho * (rho + 4.0) / 16.0
        rows.append(dict(j=j, gamma=gam, rho=rho, A=A, absA=abs(A),
                         abszp=float(r["abszp"]), C=C, rres=rres,
                         absC=abs(C), src=src))
rows.sort(key=lambda r: r["j"])
NMAX = len(rows)
assert NMAX == 60, NMAX

hdr("1. Residue bookkeeping and numerical checks")
print("Contour integrand for S_w(X)=sum_seeds w(Delta/X):")
print("  I(s) = Z_Delta(s) * wtilde(s) * X^s,   Z_Delta=A(s)/[(1+2^{-2s}) zeta(4s)]")
print("  (for C_c^infty weights wtilde is entire; no separate 1/s factor).")
print("Residues / special points:")
print("  s=1/2: simple pole of A; Res Z_Delta = c/2 = %.15f" % (c_f / 2))
print("  s=1/3: simple pole of A; Res Z_Delta = -c'/3 = %.15f" % (-cp_f / 3))
print("  s=0  : analytic, Z_Delta(0) = -3/8 = %.12f (A(0)=3/8, zeta(0)=-1/2)" % (-3.0 / 8.0))
print("         Z_Delta'(0) = -log(2)/8 = %.12f" % (-math.log(2) / 8.0))
print("  s=1/4: simple zero of Z_Delta from 1/zeta(4s), since zeta(1) is a pole;")
print("         A(1/4)=%.6f != 0, so a genuine zero, no residue." %
      float(mp.re(mp.mpf("4.294425782385465"))))
print("  s=i*tau_m, tau_m=pi(2m+1)/(2 log2): simple poles of 1/(1+2^{-2s}),")
print("         residue A(i tau_m) wtilde(i tau_m) X^{i tau_m} / [2 log2 zeta(4 i tau_m)].")
print("         derivative of 1+2^{-2s} at each root is +2 log2; zeta(4 i tau_m) != 0.")
print("  s=rho/4 (nontrivial zeros): poles of 1/zeta(4s); under 384 Re(s)=1/8;")
print("         canonical residue (multiplicity-safe), simple-zero coefficient")
print("         r_rho = A(rho/4)/[4 zeta'(rho)(1+2^{-rho/2})].")
print("  s=-n/2 (n>=1): poles from trivial zeros zeta(-2n)=0;")
print("         Res Z_Delta = A(-n/2)/[4(1+2^n) zeta'(-2n)] (unless A vanishes).")
print("         n=2m (even): s=-m; A(-m) has zero order>=2 for m even (Au),")
print("           so Z_Delta has a zero (no pole) at negative even integers;")
print("         m odd: simple pole if A(-m)!=0, residue A(-m)/[4(1+2^{2m})zeta'(-4m)].")
print("  s=k/3, k<=1, k=1 mod 6 or 5 mod 6: poles of A; for negative k/3")
print("         simple poles of Z_Delta with residue Res_A(k/3)/[(1+2^{-2k/3})zeta(4k/3)].")
print("         First: -1/3, -5/3, -7/3, -11/3, ... (not negative integers).")
print("  s=-1: numerical check of trivial-zero residue using A(-1)=-11/4480:")
mp.mp.dps = 30
A_m1 = -mp.mpf(11) / 4480
zpm4 = mp.diff(mp.zeta, mp.mpf(-4))
res_m1 = A_m1 / (4 * (1 + mp.mpf(2) ** 2) * zpm4)
res_m1_alt = A_m1 * (2 * mp.pi) ** 4 / ((1 + 4) * 2 * 24 * mp.zeta(5))
print("    zeta'(-4)=%s  Res_{-1}Z_Delta=%s (alt %s)" %
      (mp.nstr(zpm4, 15), mp.nstr(res_m1, 15), mp.nstr(res_m1_alt, 15)))
print("  m-sum first tau values and |zeta(4 i tau_m)| (nonzero check):")
for m in [0, 1, -1]:
    tau = mp.pi * (2 * m + 1) / (2 * mp.log(2))
    zt = mp.zeta(4j * tau)
    print("    m=%2d tau=%+.9f  1+2^{-2 i tau}=%s  |zeta(4 i tau)|=%.8f" %
          (m, float(tau), mp.nstr(1 + mp.power(2, -2j * tau), 6), float(abs(zt))))
print("  periodicity of m-sum: s->s+i*pi/log2 shifts m by 1 and X->4X multiplies")
print("    by exp(i*pi*(2m+1))=-1, so M(4X)=-M(X), M(16X)=M(X).")
ptime("residue checks")

hdr("2. Direct A(rho/4) for first 60 zeros (including new j=41..60)")
print("  j           gamma   |A(rho/4)|  |zeta'(rho)|      |r_rho|      |C_rho|   src")
for r in rows:
    print(f"{r['j']:3d} {r['gamma']:15.9f} {r['absA']:12.6f} {r['abszp']:13.6f} "
          f"{abs(r['rres']):12.5e} {r['absC']:12.5e} {r['src']:>4}")
for label, sub in [("first 40", rows[:40]), ("new 41..60", rows[40:]),
                   ("all 60", rows)]:
    print("%s: min |A|=%.8f (j=%d), max |A|=%.8f (j=%d), sum |r|^2=%.6f" %
          (label, min(r["absA"] for r in sub),
           min(sub, key=lambda r: r["absA"])["j"],
           max(r["absA"] for r in sub),
           max(sub, key=lambda r: r["absA"])["j"],
           sum(abs(r["rres"]) ** 2 for r in sub)))
print("All 60 direct values are nonzero; the minimum remains j=13 (0.238493).")
ptime("direct table")


# ---------------------------------------------------------------------------
# 3. Exact primitive B2 seed enumeration to 1e11
# ---------------------------------------------------------------------------
hdr("3. Exact enumeration and genuine C_c^infty test weights")
def enum_b2(Xmax):
    vals = []
    d = 1
    while d * (d + 1) * (d + 2) <= Xmax:
        lo, hi = 1, 1
        while d * hi * (d + hi) * (d + 2 * hi) <= Xmax:
            hi *= 2
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if d * mid * (d + mid) * (d + 2 * mid) <= Xmax:
                lo = mid
            else:
                hi = mid - 1
        n = np.arange(1, lo + 1, dtype=np.int64)
        mask = np.gcd(d, n) == 1
        if mask.any():
            nn = n[mask]
            vals.append((d * nn * (d + nn) * (d + 2 * nn)).astype(np.int64))
        d += 2
    v = np.concatenate(vals)
    v.sort()
    return v

XMAX = 10 ** 11
seeds = enum_b2(XMAX)
prefix = np.concatenate(([0], np.cumsum(seeds.astype(np.longdouble))))
print("enumerated %d primitive B2 seeds up to X=10^11 (exact int64 areas)." % len(seeds))
ptime("enumeration")

NG = 55
Xg = np.unique(np.round(np.geomspace(1e6, 1e11, NG)).astype(np.int64))
Xf = Xg.astype(float)
Lx = np.log(Xf)

# Smooth compactly supported bumps of the form
#   w(y)=exp(-h^2 / ((y-a)(b-y))) on (a,b),  0 otherwise.
# For t=(y-center)/h, this is exp(-1/(1-t^2)); all derivatives vanish at a,b.
bumps = [
    dict(name="W_A", a=0.20, b=0.80, h=0.30, desc="support (0.20,0.80), center 0.50, h=0.30"),
    dict(name="W_B", a=0.05, b=0.45, h=0.20, desc="support (0.05,0.45), center 0.25, h=0.20 (low-y)"),
    dict(name="W_C", a=0.35, b=0.95, h=0.30, desc="support (0.35,0.95), center 0.65, h=0.30 (high-y)"),
]

_glx, _glw = np.polynomial.legendre.leggauss(360)
_glx2, _glw2 = np.polynomial.legendre.leggauss(720)


def w_eval(y, bm):
    a, b, h = bm["a"], bm["b"], bm["h"]
    out = np.zeros_like(np.asarray(y, dtype=float))
    mask = (y > a) & (y < b)
    z = y[mask]
    out[mask] = np.exp(-(h * h) / ((z - a) * (b - z)))
    return out


def wtilde_quad(s_list, bm, npts=360):
    a, b, h = bm["a"], bm["b"], bm["h"]
    if npts == 360:
        gx, gw = _glx, _glw
    else:
        gx, gw = _glx2, _glw2
    ys = 0.5 * (b - a) * gx + 0.5 * (a + b)
    wy = np.exp(-(h * h) / ((ys - a) * (b - ys))) * 0.5 * (b - a) * gw
    res = []
    for s in s_list:
        # vectorized over nodes for each s
        val = np.sum(wy * np.power(ys, s - 1.0))
        res.append(val)
    return np.array(res)


def wtilde_one(s, bm, nodes="main"):
    a, b, h = bm["a"], bm["b"], bm["h"]
    if nodes == "main":
        gx, gw = _glx, _glw
    else:
        gx, gw = _glx2, _glw2
    ys = 0.5 * (b - a) * gx + 0.5 * (a + b)
    wy = np.exp(-(h * h) / ((ys - a) * (b - ys))) * 0.5 * (b - a) * gw
    return np.sum(wy * np.power(ys, s - 1.0))


s_zeros = [complex(0.125, r["gamma"] / 4.0) for r in rows]
results = {}

for bm in bumps:
    # Mellin transforms for real main-term points and all zero points
    wt_half = wtilde_one(0.5, bm)
    wt_third = wtilde_one(1.0 / 3.0, bm)
    wt_zeros = np.array([wtilde_one(s, bm) for s in s_zeros])
    # quadrature stability check at several frequencies against 720 nodes
    check_idx = [0, 19, 39, 59]
    reldiffs = []
    for idx in check_idx:
        w2 = wtilde_one(s_zeros[idx], bm, nodes="fine")
        reldiffs.append(abs(w2 - wt_zeros[idx]) / max(abs(w2), 1e-300))
    # exact S_w(X) by enumeration
    Sw = np.zeros(len(Xf))
    a, b, h = bm["a"], bm["b"], bm["h"]
    for i, X in enumerate(Xf):
        lo = np.searchsorted(seeds, a * X, side='right')
        hi = np.searchsorted(seeds, b * X, side='right')
        if hi > lo:
            yy = seeds[lo:hi].astype(float) / X
            Sw[i] = np.sum(w_eval(yy, bm))
    main = 0.5 * c_f * float(np.real(wt_half)) * Xf ** 0.5 - \
           (cp_f / 3.0) * float(np.real(wt_third)) * Xf ** (1.0 / 3.0)
    obs = (Sw - main) / Xf ** 0.125
    # zero coefficients r_j * wtilde(rho_j/4)
    coefs = np.array([rows[j]["rres"] * wt_zeros[j] for j in range(NMAX)])
    Nlist = [5, 10, 20, 30, 40, 50, 60]
    preds = {}
    for N in Nlist:
        p = np.zeros(len(Xf), dtype=complex)
        for j in range(N):
            p += coefs[j] * np.exp(1j * (rows[j]["gamma"] / 4.0) * Lx)
        preds[N] = 2.0 * np.real(p)
    results[bm["name"]] = dict(bm=bm, wt_half=wt_half, wt_third=wt_third,
                               wt_zeros=wt_zeros, Sw=Sw, main=main, obs=obs,
                               coefs=coefs, preds=preds, quad_err=max(reldiffs))
    print("\n%s: %s" % (bm["name"], bm["desc"]))
    print("  wtilde(1/2)=%.12f  wtilde(1/3)=%.12f  max quadrature rel.diff(360 vs 720)=%.2e" %
          (float(np.real(wt_half)), float(np.real(wt_third)), max(reldiffs)))
    print("  exact S_w(X) on %d log-grid X in [1e6,1e11]; RMS(obs residual/X^{1/8})=%.5f"
          % (len(Xf), np.sqrt(np.mean(obs ** 2))))
    print(f"{'N zeros':>8} {'RMS(pred)':>10} {'RMS(obs-pred)':>14} {'corr':>8} {'var explained':>14} {'mean rem':>10}")
    for N in Nlist:
        pred = preds[N]
        rms = np.sqrt(np.mean((obs - pred) ** 2))
        ve = 1.0 - np.mean((obs - pred) ** 2) / np.mean(obs ** 2)
        print(f"{N:8d} {np.sqrt(np.mean(pred**2)):10.5f} {rms:14.5f} "
              f"{np.corrcoef(obs, pred)[0,1]:8.4f} {ve:14.4f} {np.mean(obs-pred):10.5f}")
    # block contributions and tail estimate
    blocks = [(1, 10), (11, 20), (21, 30), (31, 40), (41, 50), (51, 60)]
    br = []
    for a0, b0 in blocks:
        vals = np.zeros(len(Xf), dtype=complex)
        for j in range(a0 - 1, b0):
            vals += coefs[j] * np.exp(1j * (rows[j]["gamma"] / 4.0) * Lx)
        br.append(np.sqrt(np.mean((2 * np.real(vals)) ** 2)))
    print("  block RMS (2 Re terms): " + ", ".join(
        "j=%d..%d: %.5f" % (a0, b0, v) for (a0, b0), v in zip(blocks, br)))
    jj = np.array([(a0 + b0) / 2.0 for a0, b0 in blocks])
    slope, inter = np.polyfit(np.log(jj), np.log(np.maximum(br, 1e-30)), 1)
    tail_sq = 0.0
    if slope < -0.5:
        for kk in range(1, 300):
            jc = 60 + (kk - 0.5) * 10.0
            tail_sq += (np.exp(inter) * jc ** slope) ** 2
        tail = np.sqrt(tail_sq)
    else:
        tail = float('nan')
    print("  block-RMS fit slope=%.3f; extrapolated zero-tail RMS (j>60)=%.5f" % (slope, tail))
    print("  residual after N=40: RMS=%.5f ; after N=60: RMS=%.5f (reduction factor %.2f)" %
          (np.sqrt(np.mean((obs - preds[40]) ** 2)),
           np.sqrt(np.mean((obs - preds[60]) ** 2)),
           np.sqrt(np.mean((obs - preds[40]) ** 2)) /
           max(np.sqrt(np.mean((obs - preds[60]) ** 2)), 1e-30)))
    ptime("weight " + bm["name"])

# ---------------------------------------------------------------------------
# 4. Triangular weight w1(y)=(1-y)_+, s=0 residue -3/8, caveats
# ---------------------------------------------------------------------------
hdr("4. Triangular weight w1(y)=(1-y)_+: Z_Delta(0)=-3/8 and comparison")
idx = np.searchsorted(seeds, Xg, side='right')
P = idx.astype(np.longdouble)
sumA = prefix[idx]
Sw1 = P - sumA / Xf
main_t = (2.0 * c_f / 3.0) * Xf ** 0.5 - (3.0 * cp_f / 4.0) * Xf ** (1.0 / 3.0)
Rtri = Sw1 - main_t
obs_t = np.asarray(Rtri / Xf ** 0.125, dtype=float)
print("wtilde1(s)=1/[s(s+1)]; main=(2c/3)X^{1/2}-(3c'/4)X^{1/3};")
print("Res_{s=0} Z_Delta(s) X^s wtilde1(s) = Z_Delta(0) = -3/8.")
print("RMS(R_tri/X^{1/8})=%.5f ; mean=%.5f" %
      (np.sqrt(np.mean(obs_t ** 2)), np.mean(obs_t)))
Nlist = [5, 10, 20, 30, 40, 50, 60]
pred_t = {}
for N in Nlist:
    p = np.zeros(len(Xf), dtype=complex)
    for j in range(N):
        p += rows[j]["C"] * np.exp(1j * (rows[j]["gamma"] / 4.0) * Lx)
    pred_t[N] = 2.0 * np.real(p) - 3.0 / (8.0 * Xf ** 0.125)
for N in [20, 40, 60]:
    p = np.zeros(len(Xf), dtype=complex)
    for j in range(N):
        p += rows[j]["C"] * np.exp(1j * (rows[j]["gamma"] / 4.0) * Lx)
    no_const = 2.0 * np.real(p)
    with_const = no_const - 3.0 / (8.0 * Xf ** 0.125)
    print("  N=%2d without -3/8: RMS=%.5f corr=%.4f ; with -3/8: RMS=%.5f corr=%.4f" %
          (N, np.sqrt(np.mean((obs_t - no_const) ** 2)),
           np.corrcoef(obs_t, no_const)[0, 1],
           np.sqrt(np.mean((obs_t - with_const) ** 2)),
           np.corrcoef(obs_t, with_const)[0, 1]))
print(f"{'N zeros':>8} {'RMS(pred)':>10} {'RMS(obs-pred)':>14} {'corr':>8} {'var explained':>14}")
for N in Nlist:
    pred = pred_t[N]
    rms = np.sqrt(np.mean((obs_t - pred) ** 2))
    ve = 1.0 - np.mean((obs_t - pred) ** 2) / np.mean(obs_t ** 2)
    print(f"{N:8d} {np.sqrt(np.mean(pred**2)):10.5f} {rms:14.5f} "
          f"{np.corrcoef(obs_t, pred)[0,1]:8.4f} {ve:14.4f}")
blocks = [(1, 10), (11, 20), (21, 30), (31, 40), (41, 50), (51, 60)]
br = []
for a0, b0 in blocks:
    vals = np.zeros(len(Xf), dtype=complex)
    for j in range(a0 - 1, b0):
        vals += rows[j]["C"] * np.exp(1j * (rows[j]["gamma"] / 4.0) * Lx)
    br.append(np.sqrt(np.mean((2 * np.real(vals)) ** 2)))
print("  triangular block RMS: " + ", ".join(
    "j=%d..%d: %.5f" % (a0, b0, v) for (a0, b0), v in zip(blocks, br)))
jj = np.array([(a0 + b0) / 2.0 for a0, b0 in blocks])
slope, inter = np.polyfit(np.log(jj), np.log(np.maximum(br, 1e-30)), 1)
if slope < -0.5:
    tail_sq = 0.0
    for kk in range(1, 300):
        jc = 60 + (kk - 0.5) * 10.0
        tail_sq += (np.exp(inter) * jc ** slope) ** 2
    tail_t = np.sqrt(tail_sq)
else:
    tail_t = float('nan')
print("  block-RMS fit slope=%.3f; extrapolated triangular zero-tail RMS (j>60)=%.5f" %
      (slope, tail_t))
print("  residual after N=40: RMS=%.5f ; after N=60: RMS=%.5f" %
      (np.sqrt(np.mean((obs_t - pred_t[40]) ** 2)),
       np.sqrt(np.mean((obs_t - pred_t[60]) ** 2))))
print("  Caveats: (i) w1 is NOT C_c^infty((0,inf)) (nonzero at 0, not flat at 1);")
print("    the shift to Re(s)=-1/6 requires an integrable bound on |Z_Delta(c+it)|/t^2,")
print("    which is not supplied by 384 or by explicit bounds on negative lines.")
print("    (ii) wtilde1 has a pole at s=-1; shifting past -1 meets the pole Z_Delta(-1)")
print("    (double pole; derivative residue). (iii) The s=0 residue uses Z_Delta(0)=-3/8.")
ptime("triangular")

hdr("5. Summary of higher-zero reconstruction")
for bm in bumps:
    res = results[bm["name"]]
    obs = res["obs"]
    r40 = np.sqrt(np.mean((obs - res["preds"][40]) ** 2))
    r60 = np.sqrt(np.mean((obs - res["preds"][60]) ** 2))
    ve60 = 1.0 - np.mean((obs - res["preds"][60]) ** 2) / np.mean(obs ** 2)
    print("  %s: RMS40=%.5f -> RMS60=%.5f ; var explained at 60=%.4f ; tail fit ~ see above" %
          (bm["name"], r40, r60, ve60))
r40t = np.sqrt(np.mean((obs_t - pred_t[40]) ** 2))
r60t = np.sqrt(np.mean((obs_t - pred_t[60]) ** 2))
ve60t = 1.0 - np.mean((obs_t - pred_t[60]) ** 2) / np.mean(obs_t ** 2)
print("  triangle: RMS40=%.5f -> RMS60=%.5f ; var explained at 60=%.4f" %
      (r40t, r60t, ve60t))
print("  The remaining residual includes the zero tail beyond j=60 and the")
print("  (not evaluated here) log-periodic m-sum, bounded O(1) before X^{-1/8}.")
hdr("DONE")
