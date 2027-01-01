#!/usr/bin/env python3
r"""
Round 14 (2026-12-30):
Direct non-cancellation tests of the scaled-zero factors for three root-system streams:
  B2: A_B2(s)=sum_{u,v>=1}[uv(u+v)(u+2v)]^{-s},      s = rho/4  (N=30 zeros)
  A2: A_A2(s)=sum_{j,k>=1}[jk(j+k)]^{-s},            s = rho/3  (8 zeros)
  G2: A_G2(s)=sum_{u,v>=1}[uv(u+v)(u+2v)(u+3v)(2u+3v)]^{-s}, s = rho/6 (8 zeros)
and comparison with triangular-smoothed seed-count spectra.

Continuation formulas (derived from Mellin-Barnes; signs/coefficients checked
numerically against exact values and residues):
  B2 (D=4), 0<c<2 sigma:
    A_B2(s)=I_c+B2(s)+[F(s,1-s)+F(s,3s-1)] zeta(4s-1),
    F(s,z)=int f_B(x)^{-s} x^{z-1}dx, f_B=(1+x)(1+2x).
  A2 (D=3), 0<c<sigma, in region sigma<13/24 (hence at s=rho/3):
    A_A2(s)=I_c+A2(s)+2 B(1-s,2s-1) zeta(3s-1).
  G2 (D=6), 0<c<4 sigma, in region sigma<7/30 (hence at s=rho/6):
    A_G2(s)=I_c+G2(s)+[F_G(s,1-s)+F_G(s,5s-1)] zeta(6s-1).
All three are evaluated at the first nontrivial zeta zeros rho=1/2+i gamma_j.
The results are numerical observations, not a proof of non-cancellation for all zeros.
"""
import os, sys, math, time, subprocess, bisect, gc, json
import numpy as np
import mpmath as mp
from scipy import stats

mp.mp.dps = 25
T0 = time.time()
CACHE_PATH = "/home/raver1975/newmath/experiments/round14_noncancellation_cache.json"
try:
    with open(CACHE_PATH) as _f:
        CACHE = json.load(_f)
except Exception:
    CACHE = {"B2": {}, "A2": {}, "G2": {}}
for _k in ("B2", "A2", "G2", "err", "streams"):
    CACHE.setdefault(_k, {})

def _save_cache():
    with open(CACHE_PATH, "w") as _f:
        json.dump(CACHE, _f)

def _pack_row(row):
    out = {}
    for k, v in row.items():
        if isinstance(v, complex):
            out[k] = [v.real, v.imag]
        else:
            out[k] = v
    return out

def _unpack_row(d):
    out = dict(d)
    for k in ("A", "C"):
        if k in out and isinstance(out[k], list):
            out[k] = complex(out[k][0], out[k][1])
    return out

TMP = f"/tmp/opencode/round14_nc_{os.getpid()}"
os.makedirs(TMP, exist_ok=True)


def hdr(t):
    print("\n" + "=" * 78)
    print(t)
    print("=" * 78, flush=True)


def ptime(msg):
    print(f"[time {time.time()-T0:7.1f}s] {msg}", flush=True)


# ============================================================================
# 0. zeros and constants
# ============================================================================
hdr("0. Zeros, constants, and stream coefficients")
NZ_B2 = 20
N_FAM = 8
gamma = np.array([float(mp.zetazero(n).imag) for n in range(1, NZ_B2 + 1)])
rho_list = [mp.mpf('0.5') + 1j * mp.mpf(repr(float(g))) for g in gamma]

c_B2 = mp.gamma(mp.mpf(1)/4)**2 / (mp.sqrt(2) * mp.pi**(mp.mpf(5)/2))
cp_B2 = abs(mp.zeta(mp.mpf(1)/3)) * (1 + mp.power(2, -mp.mpf(1)/3)) / \
        ((1 + mp.power(2, -mp.mpf(2)/3)) * mp.zeta(mp.mpf(4)/3))

r13_G2 = mp.gamma(mp.mpf(1)/3)**3 / (2**(mp.mpf(8)/3) * 3**(mp.mpf(3)/2) * mp.pi)
r15_G2 = (mp.power(2, -mp.mpf(1)/5) + mp.power(18, -mp.mpf(1)/5)) / 5 * mp.zeta(mp.mpf(1)/5)
c_G2 = 27 * r13_G2 / (2 * mp.pi**2)
cp_G2 = 5 * r15_G2 / ((1 + mp.power(3, -mp.mpf(3)/5)) * mp.zeta(mp.mpf(6)/5))

res23_xi_A2 = mp.gamma(mp.mpf(1)/3)**2 / (3 * mp.gamma(mp.mpf(2)/3))
res23_Z_A2 = res23_xi_A2 / mp.zeta(2)
res12_Z_A2 = mp.zeta(mp.mpf(1)/2) / mp.zeta(mp.mpf(3)/2)
S23_A2 = res23_Z_A2 * mp.mpf(9)/10
S12_A2 = res12_Z_A2 * mp.mpf(4)/3

print("First 20 gamma_j and scaled frequencies:")
for j, g in enumerate(gamma, 1):
    print(f"  j={j:2d} gamma={g:17.10f}  gamma/4={g/4:11.7f}  gamma/3={g/3:11.7f}  gamma/6={g/6:11.7f}")
print(f"\nB2 constants: c={mp.nstr(c_B2,16)}, c'={mp.nstr(cp_B2,16)}")
print(f"G2 constants: r13={mp.nstr(r13_G2,16)}, r15={mp.nstr(r15_G2,16)}, c={mp.nstr(c_G2,16)}, c'={mp.nstr(cp_G2,16)}")
print(f"A2 constants: Res_(2/3)xi={mp.nstr(res23_xi_A2,16)}, Res_(1/2)xi={mp.nstr(mp.zeta(mp.mpf(1)/2),16)}")


# ============================================================================
# quadrature helper: composite Gauss-Legendre on [-T,T]
# ============================================================================
_GL_CACHE = {}


def t_nodes(T, panel, nper):
    key = (round(float(T), 12), round(float(panel), 12), int(nper))
    if key in _GL_CACHE:
        return _GL_CACHE[key]
    npan = max(2, int(np.ceil(2 * float(T) / float(panel))))
    edges = np.linspace(-float(T), float(T), npan + 1)
    x0, w0 = np.polynomial.legendre.leggauss(int(nper))
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (b - a) * x0 + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * w0)
    out = (np.concatenate(xs), np.concatenate(ws))
    _GL_CACHE[key] = out
    return out


# ============================================================================
# 1. A_B2 continuation
# ============================================================================
def Ff_B2(s, z):
    a = 2 * s - z
    return mp.power(2, -s) * mp.beta(a, z) * mp.hyp2f1(s, a, 2 * s, mp.mpf(1)/2)


def eval_A_B2(s, c=mp.mpf('0.125'), T=30, panel=0.5, nper=16, resid=True):
    tv, wv = t_nodes(T, panel, nper)
    tot = mp.mpc(0)
    for t, w in zip(tv, wv):
        z = c + 1j * mp.mpf(float(t))
        tot += mp.mpf(float(w)) * Ff_B2(s, z) * mp.zeta(s + z) * mp.zeta(3*s - z)
    I = tot / (2 * mp.pi)
    if not resid:
        return I, I
    R = (Ff_B2(s, 1 - s) + Ff_B2(s, 3*s - 1)) * mp.zeta(4*s - 1)
    return I + R, I


# ============================================================================
# 2. A_A2 continuation
# ============================================================================
def eval_A_A2(s, c=mp.mpf(1)/12, T=20, panel=0.25, nper=16):
    tv, wv = t_nodes(T, panel, nper)
    tot = mp.mpc(0)
    for t, w in zip(tv, wv):
        z = c + 1j * mp.mpf(float(t))
        tot += mp.mpf(float(w)) * mp.beta(z, s - z) * mp.zeta(s + z) * mp.zeta(2*s - z)
    I = tot / (2 * mp.pi)
    R = 2 * mp.beta(1 - s, 2*s - 1) * mp.zeta(3*s - 1)
    return I + R, I


# ============================================================================
# 3. A_G2 continuation: fast fixed-node evaluation of F_G(s,z)
# ============================================================================
def _gl_nodes(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b-a)*x + 0.5*(a+b), 0.5*(b-a)*w


_XI, _WI = _gl_nodes(0.0, 0.125, 60)
_XM, _WM = _gl_nodes(0.125, 0.875, 120)
_FG_N = 18


def _exp_series(L, n):
    E = np.zeros(n, dtype=np.complex128)
    E[0] = 1.0
    for k in range(1, n):
        E[k] = sum(j * L[j] * E[k-j] for j in range(1, k+1)) / k
    return E


def _k_series_G2(s, a):
    L = np.zeros(_FG_N, dtype=np.complex128)
    for n in range(1, _FG_N):
        L[n] = -(a - 1) / n - s * ((-1)**(n+1)) * (1 + 2**n + 2**(-n)) / n
    return (2.0**(-s)) * _exp_series(L, _FG_N)


def _h_series_G2(s, z):
    L = np.zeros(_FG_N, dtype=np.complex128)
    for n in range(1, _FG_N):
        L[n] = -(z - 1) / n + s * ((0.5)**n + (2/3)**n + (1/3)**n) / n
    return (18.0**(-s)) * _exp_series(L, _FG_N)


def FG_G2(s, z):
    """Mellin transform int_0^1 t^{z-1}(1-t)^{4s-z-1} q(t)^{-s} dt,
    q(t)=(1+t)(1+2t)(2+t), analytically continued via 18-term endpoint
    subtraction at both endpoints; accurate to ~1e-12 on the required domain."""
    s = np.complex128(s)
    z = np.complex128(z)
    a = 4*s - z
    ks = _k_series_G2(s, a)
    t = _XI
    logq = np.log1p(t) + np.log1p(2*t) + np.log(2+t)
    k = np.exp((a - 1) * np.log1p(-t) - s * logq)
    poly = np.zeros_like(t, dtype=np.complex128)
    for n in range(_FG_N - 1, -1, -1):
        poly = poly * t + ks[n]
    A = 0.125
    seg1 = np.sum(_WI * t**(z - 1) * (k - poly)) + \
           np.sum(ks * np.power(A, z + np.arange(_FG_N)) / (z + np.arange(_FG_N)))

    hs = _h_series_G2(s, z)
    y = _XI
    L = (z - 1) * np.log1p(-y) - s * (np.log1p(-y/2) + np.log1p(-2*y/3) + np.log1p(-y/3))
    h = np.exp(-s * np.log(18.0 + 0j) + L)
    polyh = np.zeros_like(y, dtype=np.complex128)
    for n in range(_FG_N - 1, -1, -1):
        polyh = polyh * y + hs[n]
    seg3 = np.sum(_WI * y**(a - 1) * (h - polyh)) + \
           np.sum(hs * np.power(A, a + np.arange(_FG_N)) / (a + np.arange(_FG_N)))

    tm = _XM
    logqm = np.log1p(tm) + np.log1p(2*tm) + np.log(2+tm)
    mid = np.sum(_WM * np.exp((z - 1) * np.log(tm) + (a - 1) * np.log1p(-tm) - s * logqm))
    return seg1 + seg3 + mid


def eval_A_G2(s, c=1.0/6.0, T=30, panel=0.5, nper=16, use_resid=True):
    tv, wv = t_nodes(T, panel, nper)
    sr, si = float(np.real(s)), float(np.imag(s))
    tot = 0j
    for t, w in zip(tv, wv):
        z = complex(c, float(t))
        fg = FG_G2(complex(sr, si), z)
        z1 = mp.zeta(mp.mpc(sr + c, si + float(t)))
        z2 = mp.zeta(mp.mpc(5*sr - c, 5*si - float(t)))
        tot += float(w) * fg * complex(float(z1.real), float(z1.imag)) * complex(float(z2.real), float(z2.imag))
    I = tot / (2 * np.pi)
    if not use_resid:
        return complex(I), complex(I)
    z1 = 1 - s
    z2 = 5*s - 1
    Fz = FG_G2(s, z1) + FG_G2(s, z2)
    zeta6 = mp.zeta(mp.mpc(6*sr - 1, 6*si))
    R = Fz * complex(float(zeta6.real), float(zeta6.imag))
    return complex(I + R), complex(I)


# ============================================================================
# 4. Validations
# ============================================================================
hdr("1. Validations of continuation formulas and Gauss-Legendre accuracy")
# B2 s=2 I_c alone
t0 = time.time()
I_B2_2, _ = eval_A_B2(mp.mpf(2), c=mp.mpf('0.5'), T=20, panel=0.25, nper=16, resid=False)
ex_B2_2 = mp.pi**8 / 302400
print(f"B2 at s=2: I_c={mp.nstr(I_B2_2,16)}, exact pi^8/302400={mp.nstr(ex_B2_2,16)}, rel.diff={mp.nstr(abs(I_B2_2-ex_B2_2)/ex_B2_2,4)} ({time.time()-t0:.1f}s)")

# A2 s=2 I_c alone; residues at 1/2 and 2/3
t0 = time.time()
tv, wv = t_nodes(15, 0.25, 16)
tot = mp.mpc(0)
for t, w in zip(tv, wv):
    z = mp.mpf(1) + 1j * mp.mpf(float(t))
    tot += mp.mpf(float(w)) * mp.beta(z, 2-z) * mp.zeta(2+z) * mp.zeta(4-z)
I_A2_2 = tot / (2*mp.pi)
ex_A2_2 = mp.pi**6 / 2835
print(f"A2 at s=2: I_c={mp.nstr(I_A2_2,16)}, exact pi^6/2835={mp.nstr(ex_A2_2,16)}, rel.diff={mp.nstr(abs(I_A2_2-ex_A2_2)/ex_A2_2,4)} ({time.time()-t0:.1f}s)")
for eps in [mp.mpf('1e-6'), mp.mpf('1e-7')]:
    ss = mp.mpf(1)/2 + eps
    res = eps * 2 * mp.beta(1-ss, 2*ss-1) * mp.zeta(3*ss-1)
    print(f"  A2 residue at 1/2 eps={mp.nstr(eps,2)}: {mp.nstr(res,14)} vs zeta(1/2)={mp.nstr(mp.zeta(mp.mpf(1)/2),14)}")
for eps in [mp.mpf('1e-6'), mp.mpf('1e-7')]:
    ss = mp.mpf(2)/3 + eps
    # region sigma>13/24: single residue term B(1-s,2s-1)*zeta(3s-1)
    res = eps * mp.beta(1-ss, 2*ss-1) * mp.zeta(3*ss-1)
    print(f"  A2 residue at 2/3 eps={mp.nstr(eps,2)}: {mp.nstr(res,14)} vs Gamma(1/3)^2/(3Gamma(2/3))={mp.nstr(res23_xi_A2,14)}")

# G2 s=2 I_c alone exact A_G2(2)
t0 = time.time()
I_G2_2, _ = eval_A_G2(complex(2,0), c=1.0, T=15, panel=0.5, nper=16, use_resid=False)
ex_G2_2 = float(23 * mp.pi**12 / 297904566960)
print(f"G2 at s=2: I_c={I_G2_2.real:.16e} ({I_G2_2.imag:.2e}i), exact 23*pi^12/297904566960={ex_G2_2:.16e}, rel.diff={abs(I_G2_2-ex_G2_2)/ex_G2_2:.2e} ({time.time()-t0:.1f}s)")
# G2 residues: at 1/3 single F(1-s) term in region sigma>7/30; at 1/5 both F terms
for eps in [1e-5, 1e-6]:
    ss = 1.0/3.0 + eps
    res = eps * FG_G2(ss, 1-ss) * complex(mp.zeta(mp.mpc(6*ss-1, 0)))
    print(f"  G2 residue at 1/3 eps={eps:.0e}: {res.real:.12f} vs r13={float(r13_G2):.12f}")
for eps in [1e-5, 1e-6]:
    ss = 0.2 + eps
    res = eps * (FG_G2(ss, 1-ss) + FG_G2(ss, 5*ss-1)) * complex(mp.zeta(mp.mpc(6*ss-1, 0)))
    print(f"  G2 residue at 1/5 eps={eps:.0e}: {res.real:.12f} vs r15={float(r15_G2):.12f}")
# FG_G2 convergence test
zc = complex(1/6, 0.3); sc = complex(1/12, 2.3558)
print(f"FG_G2 spot value at s=1/12+2.3558i, z=1/6+0.3i: {FG_G2(sc, zc)}")
ptime("validations done")


# ============================================================================
# 5. B2 direct evaluation for first 30 zeros
# ============================================================================
hdr("2. B2 direct evaluation A_B2(rho/4) for first 20 zeros")
B2_rows = []
for j, (g, rho) in enumerate(zip(gamma, rho_list), 1):
    tau = abs(float(rho.imag)) / 4.0
    T = max(18.0, 2.2 * tau + 6.0)
    s = rho / 4
    t0 = time.time()
    if str(j) in CACHE["B2"]:
        row = _unpack_row(CACHE["B2"][str(j)])
        cached = True
    else:
        A, I = eval_A_B2(s, c=mp.mpf('0.125'), T=T, panel=0.5, nper=14)
        zp = mp.diff(mp.zeta, rho)
        C = 4 * A / ((1 + mp.power(2, -rho/2)) * rho * (rho + 4) * zp)
        row = dict(j=j, gamma=float(g), T=T, absA=float(abs(A)), argA=float(mp.arg(A)),
                   A=complex(float(mp.re(A)), float(mp.im(A))),
                   absC=float(abs(C)), argC=float(mp.arg(C)),
                   C=complex(float(mp.re(C)), float(mp.im(C))),
                   abszp=float(abs(zp)), absrho=float(abs(rho)))
        CACHE["B2"][str(j)] = _pack_row(row)
        _save_cache()
        cached = False
    B2_rows.append(row)
    print(f" j={j:2d} T={row['T']:5.1f} |A|={row['absA']:12.8f} argA={row['argA']:+8.4f} "
          f"2|C|={2*row['absC']:10.6f} argC={row['argC']:+8.4f} "
          f"|zeta'|={row['abszp']:8.4f} ({time.time()-t0:.1f}s{' cached' if cached else ''})", flush=True)

# error control on selected zeros: vary c and T and quadrature
hdr("3. B2 error control: c, T, quadrature panel/nper variations")
if "B2" not in CACHE["err"]:
    ed = {}
    for j in [1, 2, 8, 20]:
        row = B2_rows[j-1]; rho = rho_list[j-1]; s = rho / 4; T0b = row['T']
        Aref = mp.mpc(row['A'].real, row['A'].imag)
        A1, _ = eval_A_B2(s, c=mp.mpf('0.10'), T=T0b + 8, panel=0.5, nper=14)
        rel1 = float(abs(A1 - Aref) / abs(Aref))
        ed[str(j)] = {"rel1": rel1}
        if j in (1, 8):
            A2v, _ = eval_A_B2(s, c=mp.mpf('0.125'), T=T0b, panel=0.25, nper=14)
            ed[str(j)]["rel2"] = float(abs(A2v - Aref) / abs(Aref))
    CACHE["err"]["B2"] = ed; _save_cache()
for j in [1, 2, 8, 20]:
    ed = CACHE["err"]["B2"][str(j)]
    line = f" j={j:2d}: rel.change c=0.10,T+8 = {ed['rel1']:.4g}"
    if "rel2" in ed:
        line += f"; panel=0.25 = {ed['rel2']:.4g}"
    print(line, flush=True)


# ============================================================================
# 6. A2 direct evaluation first 8 zeros
# ============================================================================
hdr("4. A2 direct evaluation A_A2(rho/3) for first 8 zeros")
A2_rows = []
for j, (g, rho) in enumerate(zip(gamma[:N_FAM], rho_list[:N_FAM]), 1):
    s = rho / 3
    t0 = time.time()
    if str(j) in CACHE["A2"]:
        row = _unpack_row(CACHE["A2"][str(j)])
        cached = True
    else:
        A, I = eval_A_A2(s, c=mp.mpf(1)/12, T=20, panel=0.25, nper=16)
        zp = mp.diff(mp.zeta, rho)
        C = 3 * A / (rho * (rho + 3) * zp)
        row = dict(j=j, gamma=float(g), absA=float(abs(A)), argA=float(mp.arg(A)),
                   A=complex(float(mp.re(A)), float(mp.im(A))),
                   absC=float(abs(C)), argC=float(mp.arg(C)),
                   C=complex(float(mp.re(C)), float(mp.im(C))))
        CACHE["A2"][str(j)] = _pack_row(row)
        _save_cache()
        cached = False
    A2_rows.append(row)
    print(f" j={j:2d} |A|={row['absA']:12.8f} argA={row['argA']:+8.4f} "
          f"2|C|={2*row['absC']:10.6f} argC={row['argC']:+8.4f} ({time.time()-t0:.1f}s{' cached' if cached else ''})", flush=True)

hdr("5. A2 error control")
if "A2" not in CACHE["err"]:
    ed = {}
    for j in [1, 2, 8]:
        row = A2_rows[j-1]; rho = rho_list[j-1]; s = rho / 3
        Aref = mp.mpc(row['A'].real, row['A'].imag)
        A1, _ = eval_A_A2(s, c=mp.mpf(1)/18, T=25, panel=0.25, nper=16)
        A2v, _ = eval_A_A2(s, c=mp.mpf(1)/12, T=25, panel=0.125, nper=16)
        ed[str(j)] = {"rel1": float(abs(A1-Aref)/abs(Aref)), "rel2": float(abs(A2v-Aref)/abs(Aref))}
    CACHE["err"]["A2"] = ed; _save_cache()
for j in [1, 2, 8]:
    ed = CACHE["err"]["A2"][str(j)]
    print(f" j={j:2d}: rel.change c=1/18,T=25 = {ed['rel1']:.4g}; panel=0.125 = {ed['rel2']:.4g}", flush=True)


# ============================================================================
# 7. G2 direct evaluation first 8 zeros
# ============================================================================
hdr("6. G2 direct evaluation A_G2(rho/6) for first 8 zeros")
G2_rows = []
for j, (g, rho) in enumerate(zip(gamma[:N_FAM], rho_list[:N_FAM]), 1):
    s = rho / 6
    sv = complex(float(mp.re(s)), float(mp.im(s)))
    tau = abs(float(rho.imag)) / 6.0
    T = max(24.0, 4.0 * tau + 8.0)
    t0 = time.time()
    if str(j) in CACHE["G2"]:
        row = _unpack_row(CACHE["G2"][str(j)])
        cached = True
    else:
        A, I = eval_A_G2(sv, c=1.0/6.0, T=T, panel=0.5, nper=16)
        zp = mp.diff(mp.zeta, rho)
        C = 6 * complex(A) / ((1 + mp.power(3, -rho/2)) * rho * (rho + 6) * zp)
        row = dict(j=j, gamma=float(g), T=T, absA=float(abs(A)), argA=float(math.atan2(A.imag, A.real)),
                   A=complex(A), absC=float(abs(C)), argC=float(mp.arg(C)),
                   C=complex(float(mp.re(C)), float(mp.im(C))))
        CACHE["G2"][str(j)] = _pack_row(row)
        _save_cache()
        cached = False
    G2_rows.append(row)
    print(f" j={j:2d} T={row['T']:5.1f} |A|={row['absA']:12.8f} argA={row['argA']:+8.4f} "
          f"2|C|={2*row['absC']:10.6f} argC={row['argC']:+8.4f} ({time.time()-t0:.1f}s{' cached' if cached else ''})", flush=True)

hdr("7. G2 error control")
if "G2" not in CACHE["err"]:
    ed = {}
    for j in [1, 2, 8]:
        row = G2_rows[j-1]; rho = rho_list[j-1]; s = rho / 6
        sv = complex(float(mp.re(s)), float(mp.im(s))); Aref = row['A']
        A1, _ = eval_A_G2(sv, c=1.0/12.0, T=row['T']+10, panel=0.5, nper=16)
        A2v, _ = eval_A_G2(sv, c=1.0/6.0, T=row['T'], panel=0.25, nper=16)
        ed[str(j)] = {"rel1": float(abs(A1-Aref)/abs(Aref)), "rel2": float(abs(A2v-Aref)/abs(Aref))}
    CACHE["err"]["G2"] = ed; _save_cache()
for j in [1, 2, 8]:
    ed = CACHE["err"]["G2"][str(j)]
    print(f" j={j:2d}: rel.change c=1/12,T+10 = {ed['rel1']:.3e}; panel=0.25 = {ed['rel2']:.3e}", flush=True)
ptime("all direct evaluations done")


# ============================================================================
# 8. Stream spectra: observed projections
# ============================================================================
hdr("8. Observed triangular-smoothed stream projections")

def window_projection(t, res, freqs):
    w = np.hanning(len(t)); wsum = w.sum()
    y = (res - res.mean()) * w
    out = []
    for f in freqs:
        c = np.sum(y * np.exp(-1j * f * t)) / wsum
        out.append(c)
    return np.array(out)

# ---------- B2 stream ----------
def enum_b2(Xmax):
    vals = []
    d = 1
    while d*(d+1)*(d+2) <= Xmax:
        lo, hi = 1, 1
        while d*hi*(d+hi)*(d+2*hi) <= Xmax:
            hi *= 2
        while lo < hi:
            mid = (lo+hi+1)//2
            if d*mid*(d+mid)*(d+2*mid) <= Xmax:
                lo = mid
            else:
                hi = mid-1
        n = np.arange(1, lo+1, dtype=np.int64)
        mm = np.gcd(d, n) == 1
        if mm.any():
            nn = n[mm]
            vals.append((d*nn*(d+nn)*(d+2*nn)).astype(np.int64))
        d += 2
    v = np.concatenate(vals); v.sort()
    return v

if "B2" in CACHE["streams"]:
    sd = CACHE["streams"]["B2"]
    coefB2 = np.array([complex(a, b) for a, b in sd["coef"]])
    print(f"B2 stream cached ({sd['count']:,} seeds); residual std={sd['std']:.5f}", flush=True)
else:
    t0 = time.time()
    XMAX_B2 = 10**16
    vB2 = enum_b2(XMAX_B2)
    prefB2 = np.empty(len(vB2)+1, dtype=np.longdouble); prefB2[0] = 0
    np.cumsum(vB2.astype(np.longdouble), out=prefB2[1:])
    NGRID = 8000
    tB2 = np.linspace(np.log(1e6), np.log(10**16 * 0.99), NGRID)
    XB2 = np.exp(tB2)
    idxB2 = np.searchsorted(vB2, np.floor(XB2).astype(np.int64), side='right')
    PB2 = idxB2.astype(np.longdouble)
    SwB2 = PB2 - prefB2[idxB2] / XB2.astype(np.longdouble)
    cB2f = float(c_B2); cpB2f = float(cp_B2)
    mainB2 = (2*cB2f/3)*XB2**0.5 - (3*cpB2f/4)*XB2**(1/3)
    resB2 = np.asarray((SwB2 - mainB2) / XB2**(1/8), dtype=float)
    fB2 = gamma[:NZ_B2] / 4.0
    coefB2 = window_projection(tB2, resB2, fB2)
    stdB2 = float(resB2.std())
    print(f"B2 stream enumerated {len(vB2):,} seeds in {time.time()-t0:.1f}s; residual std={stdB2:.5f}", flush=True)
    CACHE["streams"]["B2"] = {"count": int(len(vB2)), "std": stdB2, "coef": [[float(c.real), float(c.imag)] for c in coefB2]}
    _save_cache()
    del vB2, prefB2, PB2, SwB2, idxB2, XB2, tB2, resB2
    gc.collect()

# ---------- G2 stream ----------
def enum_g2(Xmax):
    vals = []
    d = 1
    while True:
        p0 = d*1*(d+1)*(d+2)*(d+3)*(2*d+3)
        if p0 > Xmax:
            break
        if d % 3 != 0:
            n = 1
            while True:
                v = d*n*(d+n)*(d+2*n)*(d+3*n)*(2*d+3*n)
                if v > Xmax:
                    break
                if math.gcd(d, n) == 1:
                    vals.append(v)
                n += 1
        d += 1
    vals.sort()
    return vals

if "G2" in CACHE["streams"]:
    sd = CACHE["streams"]["G2"]
    coefG2 = np.array([complex(a, b) for a, b in sd["coef"]])
    print(f"G2 stream cached ({sd['count']:,} seeds); residual std={sd['std']:.5f}", flush=True)
else:
    t0 = time.time()
    XMAX_G2 = 10**20
    vG2 = enum_g2(XMAX_G2)
    prefG2 = [0]*(len(vG2)+1)
    srun = 0
    for i, x in enumerate(vG2):
        srun += x; prefG2[i+1] = srun
    NGRID = 8000
    tG2 = np.linspace(np.log(1e6), np.log(10**20 * 0.99), NGRID)
    XG2 = np.exp(tG2)
    idxG2 = np.array([bisect.bisect_right(vG2, int(x)) for x in XG2])
    PG2 = idxG2.astype(np.longdouble)
    sumG = np.array([prefG2[i] for i in idxG2], dtype=np.longdouble)
    SwG2 = PG2 - sumG / XG2.astype(np.longdouble)
    cGf = float(c_G2); cpGf = float(cp_G2)
    mainG2 = (3*cGf/4)*XG2**(1/3) + (5*cpGf/6)*XG2**(1/5)
    resG2 = np.asarray((SwG2 - mainG2) / XG2**(1/12), dtype=float)
    fG2 = gamma[:N_FAM] / 6.0
    coefG2 = window_projection(tG2, resG2, fG2)
    stdG2 = float(resG2.std())
    print(f"G2 stream enumerated {len(vG2):,} seeds in {time.time()-t0:.1f}s; residual std={stdG2:.5f}", flush=True)
    CACHE["streams"]["G2"] = {"count": int(len(vG2)), "std": stdG2, "coef": [[float(c.real), float(c.imag)] for c in coefG2]}
    _save_cache()
    del vG2, prefG2, PG2, sumG, SwG2, idxG2, XG2, tG2, resG2
    gc.collect()

# ---------- A2 stream (compiled C enumeration) ----------
A2_C_SOURCE = r'''
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef long long ll;
static int cmp_ll(const void *a, const void *b){ll x=*(const ll*)a,y=*(const ll*)b;return (x>y)-(x<y);}
int main(int argc,char**argv){
    ll X=atoll(argv[1]); const char*out=argv[2];
    size_t cap=1u<<20,n=0; ll*v=(ll*)malloc(cap*sizeof(ll));
    for(ll j=1;j*(j+1)<=X;j++){
        long double D=(long double)j*(long double)j+4.0L*(long double)X/(long double)j;
        ll kmax=(ll)((-(long double)j+sqrtl(D))/2.0L);
        if(kmax<1) continue;
        while((__int128)j*(kmax+1)*(j+kmax+1)<=X) kmax++;
        while(kmax>=1 && (__int128)j*kmax*(j+kmax)>X) kmax--;
        for(ll k=1;k<=kmax;k++){
            ll a=j,b=k; while(b){ll t=a%b;a=b;b=t;}
            if(a!=1) continue;
            if(n==cap){cap*=2;v=(ll*)realloc(v,cap*sizeof(ll));}
            v[n++]=(ll)((__int128)j*k*(j+k));
        }
    }
    qsort(v,n,sizeof(ll),cmp_ll);
    FILE*f=fopen(out,"wb"); fwrite(&n,sizeof(size_t),1,f); fwrite(v,sizeof(ll),n,f); fclose(f);
    fprintf(stderr,"a2_enum n=%zu\n",n); return 0;
}
'''

def enum_a2(Xmax):
    src = os.path.join(TMP, "a2enum.c"); exe = os.path.join(TMP, "a2enum"); binp = os.path.join(TMP, "a2.bin")
    with open(src, "w") as f: f.write(A2_C_SOURCE)
    subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, src, "-lm"], check=True)
    subprocess.run([exe, str(Xmax), binp], check=True)
    with open(binp, "rb") as f:
        n = np.fromfile(f, dtype=np.uint64, count=1)[0]
        v = np.fromfile(f, dtype=np.int64)
    assert len(v) == int(n)
    return np.sort(v)

if "A2" in CACHE["streams"]:
    sd = CACHE["streams"]["A2"]
    coefA2 = np.array([complex(a, b) for a, b in sd["coef"]])
    print(f"A2 stream cached ({sd['count']:,} seeds); residual std={sd['std']:.5f}", flush=True)
else:
    t0 = time.time()
    vA2 = enum_a2(10**11)
    prefA2 = np.empty(len(vA2)+1, dtype=np.longdouble); prefA2[0] = 0
    np.cumsum(vA2.astype(np.longdouble), out=prefA2[1:])
    NGRID = 8000
    tA2 = np.linspace(np.log(1e3), np.log(10**11 * 0.99), NGRID)
    XA2 = np.exp(tA2)
    idxA2 = np.searchsorted(vA2, np.floor(XA2).astype(np.int64), side='right')
    PA2 = idxA2.astype(np.longdouble)
    SwA2 = PA2 - prefA2[idxA2] / XA2.astype(np.longdouble)
    s23 = float(S23_A2); s12 = float(S12_A2)
    mainA2 = s23 * XA2**(2/3) + s12 * XA2**0.5
    resA2 = np.asarray((SwA2 - mainA2) / XA2**(1/6), dtype=float)
    fA2 = gamma[:N_FAM] / 3.0
    coefA2 = window_projection(tA2, resA2, fA2)
    stdA2 = float(resA2.std())
    print(f"A2 stream enumerated {len(vA2):,} seeds in {time.time()-t0:.1f}s; residual std={stdA2:.5f}", flush=True)
    CACHE["streams"]["A2"] = {"count": int(len(vA2)), "std": stdA2, "coef": [[float(c.real), float(c.imag)] for c in coefA2]}
    _save_cache()
    del vA2, prefA2, PA2, SwA2, idxA2, XA2, tA2, resA2
    gc.collect()


def print_cmp(title, rows, coefs):
    print(f"\n  {title}: observed vs predicted")
    print(f"  {'j':>2} {'2|C| pred':>10} {'2|coef| obs':>11} {'ratio':>8} {'dphase':>9}")
    for row, cf in zip(rows, coefs):
        obs = 2 * abs(cf); obsph = float(np.angle(cf))
        dph = float((obsph - row['argC'] + np.pi) % (2*np.pi) - np.pi)
        print(f"  {row['j']:2d} {2*row['absC']:10.6f} {obs:11.6f} {obs/(2*row['absC']):8.4f} {dph:+9.5f}")

print_cmp("B2 (first 20)", B2_rows, coefB2)
print_cmp("A2 (first 8)", A2_rows, coefA2)
print_cmp("G2 (first 8)", G2_rows, coefG2)


# ============================================================================
# 9. B2 statistics
# ============================================================================
hdr("9. B2 statistics over the first 20 zeros")
absA = np.array([r['absA'] for r in B2_rows])
absC = np.array([r['absC'] for r in B2_rows])
absZ = np.array([r['abszp'] for r in B2_rows])
absR = np.array([r['absrho'] for r in B2_rows])
lA = np.log(absA); lZ = np.log(absZ); lR = np.log(absR)
med = float(np.median(absA))
print(f"|A| summary: min={absA.min():.6f} (j={B2_rows[int(absA.argmin())]['j']}), max={absA.max():.6f}, "
      f"mean={absA.mean():.6f}, median={med:.6f}, max/min={absA.max()/absA.min():.2f}, min/median={absA.min()/med:.4f}")
qs = np.percentile(absA, [0, 10, 25, 50, 75, 90, 100])
print("|A| percentiles 0,10,25,50,75,90,100: " + " ".join(f"{q:.5f}" for q in qs))
print("Smallest 5 |A|:")
for k in np.argsort(absA)[:5]:
    print(f"  j={B2_rows[k]['j']:2d} |A|={absA[k]:.6f} ratio_to_median={absA[k]/med:.4f} argA={B2_rows[k]['argA']:+.4f}")
print("Largest 5 |A|:")
for k in np.argsort(absA)[-5:][::-1]:
    print(f"  j={B2_rows[k]['j']:2d} |A|={absA[k]:.6f} ratio_to_median={absA[k]/med:.4f}")
print("\nCorrelations (n=20):")
for name, x in [("log|zeta'(rho)|", lZ), ("log|rho|", lR), ("|zeta'(rho)|", absZ), ("|rho|", absR)]:
    pr, pp = stats.pearsonr(lA, x)
    sr, sp = stats.spearmanr(lA, x)
    print(f"  log|A| vs {name:16s}: Pearson r={pr:+.4f} (p={pp:.3g}), Spearman rho={sr:+.4f} (p={sp:.3g})")
pr, pp = stats.pearsonr(np.log(absC), lZ)
print(f"  log|C| vs log|zeta'|      : Pearson r={pr:+.4f} (p={pp:.3g})")
# predicted vs observed amplitudes over 30 (window leakage expected at high j)
obs30 = 2 * np.abs(coefB2)
pred30 = 2 * absC
pr, pp = stats.pearsonr(np.log(pred30), np.log(obs30))
print(f"  log predicted vs log observed first 20: Pearson r={pr:+.4f} (p={pp:.3g})")
print("  Note: B2 j>=6 suffer Hann leakage between close lines; first 5 are isolated.")

# Any anomalously small? compare ratio min to 1/sqrt? just report no value < threshold
print(f"  Values below 0.1: {int(np.sum(absA<0.1))}; below 0.2: {int(np.sum(absA<0.2))}; below 0.3: {int(np.sum(absA<0.3))}")

hdr("DONE")
print(f"Total elapsed: {time.time()-T0:.1f}s")
