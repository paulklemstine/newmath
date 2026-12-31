#!/usr/bin/env python3
r"""
Round 19 -- rigorous smoothed Maass asymptotic, extended residues/Fourier tests,
and gap/residue statistics for the positive generalized Pythagorean count.

All new files under ~/newmath; ~/lean is never modified.

Objects (Rounds 16--18):
  Q_d(s) = zeta(2 d s) / Z_S(d s) = Q_1(d s)
         = sum_{n>=1} sum_M w(M) (n^2 N_M)^(-d s) = sum_x c_x (x^d)^(-s),
  c_x = sum_{n^2 N_M=x} w(M) > 0,
  S_{d,m}(Y^d) = sum_{x<=Y} c_x (1 - (x/Y)^d)^m
               = main + 2 Re sum_j a_j^(d,m) Y^(1/2+i r_j) + error,
  a_j^(d,m) = (Res_{w_j}Q_1 / d) * M_m(w_j/d),
  M_m(z) = m! / [z(z+1)...(z+m)].
For m=1, a_j^(d,1)=c_j d/(w_j+d), c_j=Res_{w_j}Q_1/w_j.

Sections:
  0. positive expansion atoms Y<=1e6 and validation at s=5
  1. new Mayer-transfer-operator Maass roots/residues j=11..15 and selected pair 34,35
  2. smoothed count with weights (1-y)^m, m=1,2,3; d=1,2,3; Fourier/pole fits
  3. gap / two-point statistics with 50 LMFDB parities vs 50 Riemann zeros
"""
import os, math, time
import numpy as np
import mpmath as mp
from math import gcd, isqrt, factorial
from scipy import stats
from scipy.special import erf

mp.mp.dps = 60
T0 = time.time()
SKIP_MAYER = bool(os.environ.get('ROUND19_SKIP_MAYER'))


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


# ---------------------------------------------------------------------------
# 0. positive generalized expansion (Round 17--18 code)
# ---------------------------------------------------------------------------
def reduced_forms(D):
    r = math.sqrt(D)
    forms = set()
    for b in range(1, isqrt(D) + 1):
        if (b * b - D) % 4:
            continue
        M = (D - b * b) // 4
        if M <= 0:
            continue
        for d in range(1, isqrt(M) + 1):
            if M % d:
                continue
            for a0 in {d, M // d}:
                for a in (a0, -a0):
                    c = -M // a if a > 0 else M // (-a)
                    if a * c != -M:
                        continue
                    if abs(r - 2 * abs(a)) < b < r and gcd(gcd(abs(a), b), abs(c)) == 1:
                        forms.add((a, b, c))
    return forms


def next_reduced(f, D):
    a, b, c = f
    r = math.sqrt(D)
    C = abs(c)
    q = math.floor((b + r) / (2 * C)) if c > 0 else -math.floor((b + r) / (2 * C))
    bp = -b + 2 * c * q
    return (c, bp, (bp * bp - D) // (4 * c))


def narrow_class_number(D):
    fs = reduced_forms(D)
    seen = set()
    nc = 0
    for f in fs:
        if f in seen:
            continue
        nc += 1
        g = f
        while g not in seen:
            seen.add(g)
            g = next_reduced(g, D)
    return nc


def chebyshev_T(j, s):
    if j == 0:
        return 2
    if j == 1:
        return s
    a, b = 2, s
    for _ in range(2, j + 1):
        a, b = b, s * b - a
    return b


def total_class_number(t):
    D = t * t - 4
    tot = 0
    g = 1
    while g * g <= D:
        if D % (g * g) == 0:
            d0 = D // (g * g)
            if d0 > 0 and d0 % 4 in (0, 1):
                tot += narrow_class_number(d0)
        g += 1
    return tot


def primitive_multiplicities(Tmax):
    p, c = {}, {}
    for t in range(3, Tmax + 1):
        c[t] = total_class_number(t)
        sub = 0
        for s in range(3, t):
            for j in range(2, 12):
                val = chebyshev_T(j, s)
                if val == t:
                    sub += p.get(s, 0)
                if val >= t:
                    break
        p[t] = c[t] - sub
    return p, c


def build_expansion(Ymax):
    Tmax = int(math.sqrt(Ymax)) + 10
    pm, _ = primitive_multiplicities(Tmax)
    norms = []
    for t in range(3, Tmax + 1):
        pc = pm[t]
        if pc <= 0:
            continue
        N = math.exp(2 * math.acosh(t / 2))
        if N > Ymax:
            break
        Mmax = int(math.floor(math.log(Ymax) / math.log(N) + 1e-12))
        q = [1.0] * (Mmax + 1)
        for M in range(1, Mmax + 1):
            q[M] = q[M - 1] / (1.0 - N ** (-M))
        coeff = [0.0] * (Mmax + 1)
        coeff[0] = 1.0
        for _ in range(pc):
            new = [0.0] * (Mmax + 1)
            for a in range(Mmax + 1):
                if coeff[a] == 0.0:
                    continue
                for b in range(Mmax + 1 - a):
                    new[a + b] += coeff[a] * q[b]
            coeff = new
        powers = [N ** M for M in range(Mmax + 1)]
        norms.append((powers, coeff, t, pc))
    geo = []

    def dfs(start, prod, wt):
        geo.append((prod, wt))
        for i in range(start, len(norms)):
            powers, coeff, _, _ = norms[i]
            for M in range(1, len(powers)):
                p2 = prod * powers[M]
                if p2 > Ymax * (1 + 1e-12):
                    break
                dfs(i + 1, p2, wt * coeff[M])

    dfs(0, 1.0, 1.0)
    xs = []
    for prod, wt in geo:
        nmax = isqrt(int(Ymax / prod + 1e-9))
        for n in range(1, nmax + 1):
            x = n * n * prod
            if x <= Ymax * (1 + 1e-12):
                xs.append((x, wt))
    xs.sort()
    arrx = np.array([a[0] for a in xs], dtype=float)
    w = np.array([a[1] for a in xs], dtype=float)
    return arrx, w, geo, len(norms)


# ---------------------------------------------------------------------------
# Mayer determinant and derivative, extended residues
# ---------------------------------------------------------------------------
def mayer_matrix(s, N, deriv=False):
    s = mp.mpc(s)
    zs = [mp.zeta(2 * s + r) - 1 for r in range(2 * N - 1)]
    zsp = [2 * mp.zeta(2 * s + r, derivative=1) for r in range(2 * N - 1)] if deriv else None
    B = [[mp.mpc(0)] * N for _ in range(N)]
    Bp = [[mp.mpc(0)] * N for _ in range(N)] if deriv else None
    for p in range(N):
        for k in range(N):
            r = p + k
            a = 2 * s + r
            bn = mp.gamma(a) / (mp.gamma(a - k) * mp.factorial(k))
            B[p][k] = ((-1) ** k) * bn * zs[r]
            if deriv:
                dlog = 2 * (mp.digamma(a) - mp.digamma(a - k))
                Bp[p][k] = ((-1) ** k) * (bn * dlog * zs[r] + bn * zsp[r])
    M = mp.matrix(N, N)
    Mp = mp.matrix(N, N) if deriv else None
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p) * ((-1) ** (j - p))
            for k in range(N):
                M[k, j] += c * B[p][k]
                if deriv:
                    Mp[k, j] += c * Bp[p][k]
    return (M, Mp) if deriv else M


def ZS(s, N, deriv=False):
    if not deriv:
        M = mayer_matrix(s, N)
        return mp.det(mp.eye(N) - M * M)
    M, Mp = mayer_matrix(s, N, True)
    I = mp.eye(N)
    A = I - M * M
    Ap = -(Mp * M + M * Mp)
    d = mp.det(A)
    X = (A ** -1) * Ap
    tr = mp.mpf(0)
    for i in range(N):
        tr += X[i, i]
    return d, d * tr


# First-ten Round-17 Maass data
R10 = [9.53369526135303, 12.1730083247227, 13.7797513516446,
       14.3585095185363, 16.1380731679864, 16.6442592016030,
       17.7385633804780, 18.1809178345328, 19.4234814708221,
       19.4847138547385]
C10 = [complex(-0.0113172176198, -0.056457544566057),
       complex(0.0055960768836937, -0.020607646607837),
       complex(0.013142838844788, -0.022621980564081),
       complex(-0.01804044535984, -0.0080215222485611),
       complex(0.0094501896907442, -0.0058203180072279),
       complex(-0.0042868827990882, -0.010662588417125),
       complex(0.0055097955855748, -0.0081645798341555),
       complex(-0.0058197086841187, -0.0063188455489551),
       complex(0.051728790697795, 0.0023024379479618),
       complex(-0.050295052837838, -0.017355738416832)]
R1 = 0.3862636297730653  # zeta(2)/Z_S'(1)

MAASS50 = [
    (9.53369526, 'o'), (12.1730083, 'o'), (13.7797513, 'e'),
    (14.3585095, 'o'), (16.1380731, 'o'), (16.6442592, 'o'),
    (17.7385633, 'e'), (18.1809178, 'o'), (19.4234814, 'e'),
    (19.4847138, 'o'), (20.1066946, 'o'), (21.3157959, 'e'),
    (21.4790575, 'o'), (22.1946739, 'o'), (22.7859084, 'e'),
    (23.2013961, 'o'), (23.2637115, 'o'), (24.1123527, 'e'),
    (24.4197154, 'o'), (25.0508548, 'o'), (25.8262437, 'e'),
    (26.0569177, 'o'), (26.1520854, 'e'), (26.4469964, 'o'),
    (27.2843840, 'o'), (27.3327080, 'e'), (27.7759207, 'o'),
    (28.5102777, 'o'), (28.5307476, 'e'), (28.8633943, 'e'),
    (29.1375875, 'o'), (29.5463881, 'o'), (30.2790484, 'o'),
    (30.4043270, 'o'), (30.4106788, 'e'), (31.0565339, 'o'),
    (31.5265821, 'e'), (31.5662754, 'e'), (31.9161824, 'o'),
    (32.0184064, 'o'), (32.5081177, 'e'), (32.8911702, 'e'),
    (32.9324655, 'o'), (33.4923312, 'o'), (33.5709896, 'o'),
    (34.0278842, 'e'), (34.1859699, 'o'), (34.4562715, 'e'),
    (34.6953104, 'o'), (35.4316646, 'o')]


print("Round 19 -- smoothed Maass asymptotic, extended residues, gap statistics")
print("Q_d(s)=zeta(2ds)/Z_S(ds)=sum_x c_x (x^d)^(-s); poles at 1/d and (1/2+-i r_j)/d.")

hdr("0. Positive generalized expansion Q_1 and atoms up to Y=1e6")
YMAX = 1.0e6
arrx, w, geo, nnorms = build_expansion(YMAX)
print(f"primitive norm groups={nnorms}, geodesic-multiset atoms N_M<=1e6={len(geo)}, "
      f"generalized atoms x=n^2N_M<=1e6={len(arrx)}")
print("first x atoms: " + ", ".join(f"{x:.5f}" for x in arrx[:10]))
partial5 = float(np.sum(w * arrx ** (-5.0)))
mp.mp.dps = 60
Z5 = ZS(mp.mpf(5), 40, False)
Q15 = mp.zeta(10) / Z5
print(f"sum_(x<=1e6) c_x x^-5 = {partial5:.17g}")
print(f"Mayer Q_1(5)=zeta(10)/Z_S(5) = {mp.nstr(Q15,18)} ; "
      f"|diff| = {mp.nstr(abs(partial5-Q15),4)}")
pref = np.cumsum(w)
print(f"C_1(Y) checks: C_1(1e6)={pref[-1]:.6f}, R_1*1e6={R1*1e6:.6f}, "
      f"(C-main)/sqrt(Y)={(pref[-1]-R1*1e6)/1000:.6f}")

# ---------------------------------------------------------------------------
# 1. extended Maass roots/residues via Mayer determinant derivative
# ---------------------------------------------------------------------------
hdr("1. Extended Mayer roots/residues: j=11..15 and near-degenerate pair 34,35")
new_data = []
if not SKIP_MAYER:
    # (index j, initial r, Mayer N, dps)
    targets = [(11, MAASS50[10][0], 70, 80),
               (12, MAASS50[11][0], 74, 85),
               (13, MAASS50[12][0], 76, 85),
               (14, MAASS50[13][0], 78, 85),
               (15, MAASS50[14][0], 80, 90)]
    print("Refined roots j=11..15 (two Newton steps from LMFDB 8-digit input):")
    print(f"{'j':>2} {'N':>3} {'dps':>3} {'r_LMFDB':>12} {'r_Mayer':>16} "
          f"{'r_M-r_L':>10} {'|Z(r_L)|':>10} {'|Z(r_M)|':>10} {'eps?':>4}")
    for j, r0, N, dps in targets:
        mp.mp.dps = dps
        w0 = mp.mpc(mp.mpf('0.5'), mp.mpf(str(r0)))
        z0, zp0 = ZS(w0, N, True)
        step0 = z0 / zp0
        r1 = w0.imag - step0.imag
        w1 = mp.mpc(mp.mpf('0.5'), r1)
        z1, zp1 = ZS(w1, N, True)
        step1 = z1 / zp1
        r_fin = r1 - step1.imag
        wfin = mp.mpc(mp.mpf('0.5'), r_fin)
        zeta_val = mp.zeta(2 * wfin)
        ResQ = zeta_val / zp1
        cj = ResQ / wfin
        new_data.append(dict(j=j, r=float(r_fin), ResQ=complex(ResQ), c=complex(cj),
                             N=N, zres=float(abs(z1)), step=float(abs(step1)),
                             zp=float(abs(zp1))))
        print(f"{j:2d} {N:3d} {dps:3d} {r0:12.8f} {mp.nstr(r_fin,16):>16} "
              f"{float(r_fin - mp.mpf(str(r0))):+10.2e} {mp.nstr(abs(z0),4):>10} "
              f"{mp.nstr(abs(z1),4):>10}  (j={MAASS50[j-1][1]})")
        print(f"      ResQ={mp.nstr(ResQ,14)}  |ResQ|={mp.nstr(abs(ResQ),8)}  "
              f"|c_j|={mp.nstr(abs(cj),8)}  |Z'|={mp.nstr(abs(zp1),8)}")
    print("\nSelected near-degenerate pair j=34,35 (one Newton step from LMFDB values;")
    print("derivative/residue at tabulated root, N=98, dps=100):")
    for j, r0, N, dps in [(34, MAASS50[33][0], 98, 100),
                          (35, MAASS50[34][0], 98, 100)]:
        mp.mp.dps = dps
        w0 = mp.mpc(mp.mpf('0.5'), mp.mpf(str(r0)))
        z0, zp0 = ZS(w0, N, True)
        step0 = z0 / zp0
        r_new = w0.imag - step0.imag
        ResQ = mp.zeta(2 * w0) / zp0
        cj = ResQ / w0
        new_data.append(dict(j=j, r=float(r_new), ResQ=complex(ResQ), c=complex(cj),
                             N=N, zres=float(abs(z0)), step=float(abs(step0)),
                             zp=float(abs(zp0)), approx=True))
        print(f"j={j:2d} N={N} r_L={r0:11.7f} r_N={mp.nstr(r_new,12)} "
              f"step={mp.nstr(abs(step0),4)} |Z|={mp.nstr(abs(z0),4)} "
              f"|Z'|={mp.nstr(abs(zp0),6)} |ResQ|={mp.nstr(abs(ResQ),6)} "
              f"|c|={mp.nstr(abs(cj),6)} (parity {MAASS50[j-1][1]})")
else:
    # fast debug placeholder: only old residues; no new Mayer evaluations
    print("[ROUND19_SKIP_MAYER set: skipping expensive Mayer roots/residues]")
    for j in range(11, 16):
        new_data.append(dict(j=j, r=MAASS50[j-1][0], ResQ=0.0 + 0.0j,
                             c=0.0 + 0.0j, N=0, zres=0.0, step=0.0, zp=0.0))
    for j in (34, 35):
        new_data.append(dict(j=j, r=MAASS50[j-1][0], ResQ=0.0 + 0.0j,
                             c=0.0 + 0.0j, N=0, zres=0.0, step=0.0, zp=0.0, approx=True))

# combined known residues list, sorted by r (first 15 contiguous; pair 34/35 separately)
known = []
for j in range(10):
    known.append(dict(j=j + 1, r=R10[j], c=C10[j], ResQ=C10[j] * complex(0.5, R10[j]), src='R17'))
for d in new_data:
    if d['j'] <= 15:
        known.append(dict(j=d['j'], r=d['r'], c=d['c'], ResQ=d['ResQ'], src='R19'))
R15 = [d['r'] for d in known]
C15 = [d['c'] for d in known]
print("\nCombined first-15 Mayer residues (j, r_j, |ResQ|, |c_j|, arg c_j):")
for d in known:
    print(f"  {d['j']:2d} {d['r']:13.8f} {abs(d['ResQ']):10.5f} "
          f"{abs(d['c']):10.6f} {math.atan2(d['c'].imag, d['c'].real):+9.4f}")
pair = [d for d in new_data if d['j'] >= 34]
known_all = known + [dict(j=d['j'], r=d['r'], c=d['c'], ResQ=d['ResQ'], src='pair') for d in pair]

# ---------------------------------------------------------------------------
# 2. smoothed count, pole prediction, Fourier fits, d=1,2,3
# ---------------------------------------------------------------------------
hdr("2. Smoothed count with W_m(y)=(1-y)^m; exact atoms; pole predictions")
NGRID = 2048
YMIN = 100.0
ts = np.linspace(math.log(YMIN), math.log(YMAX), NGRID)
Yg = np.exp(ts)
# prefix sums of w*x^p for p=0..9
maxpow = 9
prefp = [np.cumsum(w * (arrx ** p)) for p in range(maxpow + 1)]


def S_smoothed(d, m, Y):
    """S_{d,m}(Y^d)=sum_{x<=Y} c_x (1-(x/Y)^d)^m exactly from atoms."""
    idx = np.searchsorted(arrx, Y * (1 + 1e-12), side='right')
    out = np.zeros_like(Y)
    for k in range(m + 1):
        p = d * k
        Mv = np.where(idx > 0, prefp[p][np.maximum(idx - 1, 0)], 0.0)
        term = math.comb(m, k) * Mv / (Y ** p)
        out += (-1) ** k * term
    return out


def main_coeff(d, m):
    # R1 * m! d^m / prod_{k=0}^m (1+k d)
    prod = 1
    for k in range(m + 1):
        prod *= (1 + k * d)
    return R1 * factorial(m) * (d ** m) / prod


def coeff_a(d, m, r_j, c_j):
    # a=(ResQ/d) M_m(w_j/d), M_m(z)=m!/[z(z+1)...(z+m)];
    # after cancellation a_j^(d,m)=c_j m!/prod_{k=1}^m(w_j/d+k)
    #                         =c_j/prod_{k=1}^m(1+w_j/(kd)).
    s = complex(0.5, r_j) / d
    z = complex(s)
    val = factorial(m) * c_j
    for k in range(1, m + 1):
        val = val / (z + k)
    return val


def predict(rs, cs, d, m):
    a = np.array([coeff_a(d, m, r, c) for r, c in zip(rs, cs)])
    # residual normalized by Y^(1/2)
    P = np.zeros(NGRID, dtype=complex)
    for aj, rj in zip(a, rs):
        P += aj * np.exp(1j * rj * ts)
    return 2.0 * P.real, a


print(f"grid N={NGRID}, Y in [{YMIN:.0f}, {YMAX:.0e}], log-range={ts[-1]-ts[0]:.3f}, "
      f"Fourier resolution ~{2*math.pi/(ts[-1]-ts[0]):.3f}")
print("Reconstruction of normalized residual R=(S-main)/sqrt(Y) by predicted poles:")
print("  d m  J   R2      corr    RMS     std(R)")
for d in (1, 2, 3):
    for m in (1, 2, 3):
        S = S_smoothed(d, m, Yg)
        main = main_coeff(d, m) * Yg
        R = (S - main) / np.sqrt(Yg)
        for J in (10, 15):
            pred, aa = predict(R15[:J], C15[:J], d, m)
            pred = pred - np.mean(pred)
            Rx = R - np.mean(R)
            r2 = 1 - np.var(Rx - pred) / np.var(Rx)
            corr = np.corrcoef(Rx, pred)[0, 1]
            rms = np.std(Rx - pred)
            if J == 15:
                print(f" {d:2d} {m:2d} {J:2d}  {r2:6.4f}  {corr:6.4f}  {rms:7.5f}  {np.std(R):7.5f}")
            else:
                print(f" {d:2d} {m:2d} {J:2d}  {r2:6.4f}  {corr:6.4f}  {rms:7.5f}")

# include selected high-frequency pair 34/35 (non-contiguous J) for m=3
print("\nEffect of adding the selected high-frequency pair j=34,35 (known residues):")
for d in (1, 2, 3):
    m = 3
    S = S_smoothed(d, m, Yg)
    R = (S - main_coeff(d, m) * Yg) / np.sqrt(Yg)
    Rx = R - np.mean(R)
    rs17 = R15[:15] + [d['r'] for d in pair]
    cs17 = C15[:15] + [d['c'] for d in pair]
    pred, _ = predict(rs17, cs17, d, m)
    pred = pred - np.mean(pred)
    print(f"  d={d}, m=3, 15+pair(34,35): R2={1-np.var(Rx-pred)/np.var(Rx):.4f}, "
          f"corr={np.corrcoef(Rx,pred)[0,1]:.4f}, RMS={np.std(Rx-pred):.5f}")

# joint linear least squares fit for first 8 frequencies (same u=log Y grid)
def fit_amplitudes(R, rs):
    # columns 1, cos(r u), sin(r u); model=2 Re(a e^{iru})=p cos + q sin,
    # a=(p/2) - i(q/2); include constant to absorb the finite-window mean.
    cols = [np.ones_like(ts)]
    for r in rs:
        cols.append(np.cos(r * ts))
        cols.append(np.sin(r * ts))
    A = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(A, R, rcond=None)
    amps = []
    for k in range(len(rs)):
        p, q = coef[1 + 2 * k], coef[2 + 2 * k]
        amps.append(complex(p / 2.0, -q / 2.0))
    cond = np.linalg.cond(A)
    return np.array(amps), cond


print("\nJoint Fourier least-squares fit on R (m=3, first 8 frequencies):")
print("  d  j   |a_obs|   |a_pred|  ratio   dphase(rad)   cond(A)")
for d in (1, 2, 3):
    m = 3
    S = S_smoothed(d, m, Yg)
    R = (S - main_coeff(d, m) * Yg) / np.sqrt(Yg)
    amps_obs, cond = fit_amplitudes(R, R15[:8])
    amps_pred = np.array([coeff_a(d, m, R15[j], C15[j]) for j in range(8)])
    for j in range(8):
        ao, ap = amps_obs[j], amps_pred[j]
        conds = f"{cond:9.2f}" if j == 0 else " " * 9
        print(f" {d:2d} {j+1:2d} {abs(ao):9.6f} {abs(ap):9.6f} "
              f"{abs(ao)/abs(ap):6.3f} {np.angle(ao)-np.angle(ap):+11.4f} {conds}")

print("\nPredicted coefficients for newly computed poles j=11..15 (m=3, d=1,2,3):")
print(f"{'j':>2} {'r_j':>10} {'|c_j|':>9} {'|a^(1,3)|':>10} {'|a^(2,3)|':>10} {'|a^(3,3)|':>10}")
for j in range(10, 15):
    vals = [abs(coeff_a(d, 3, R15[j], C15[j])) for d in (1, 2, 3)]
    print(f"{j+1:2d} {R15[j]:10.5f} {abs(C15[j]):9.5f} "
          f"{vals[0]:10.6f} {vals[1]:10.6f} {vals[2]:10.6f}")

# Hann direct projections for first two isolated lines at m=3 as cross-check
win = np.hanning(NGRID)
sw = win.sum()
print("\nDirect Hann projection at r_1,r_2 (m=3): amplitudes/phase vs prediction")
for d in (1, 2, 3):
    m = 3
    S = S_smoothed(d, m, Yg)
    R = (S - main_coeff(d, m) * Yg) / np.sqrt(Yg)
    Rx = R - np.mean(R)
    for j in (0, 1):
        a_obs = np.sum(win * Rx * np.exp(-1j * R15[j] * ts)) / sw
        a_pred = coeff_a(d, m, R15[j], C15[j])
        # For real signal 2Re(a e^{iru}), Hann projection without factor 2 gives a
        print(f"  d={d} j={j+1}: |a_obs|={abs(a_obs):.6f} |a_pred|={abs(a_pred):.6f} "
              f"ratio={abs(a_obs)/abs(a_pred):.3f} "
              f"dphase={np.angle(a_obs)-np.angle(a_pred):+.4f}")

# ---------------------------------------------------------------------------
# 3. gap / pair statistics and residue comparison
# ---------------------------------------------------------------------------
hdr("3. Gap, two-point and residue statistics: 50 LMFDB Maass vs 50 Riemann zeros")
mp.mp.dps = 20
maass_r = np.array([p[0] for p in MAASS50])
par = np.array([p[1] for p in MAASS50])
odd_mask = par == 'o'
even_mask = par == 'e'
gammas = np.array([float(mp.zetazero(k).imag) for k in range(1, 51)])


def unfold_maass(rv):
    jj = np.arange(1, len(rv) + 1) - 0.5
    a = np.sum(jj * rv ** 2) / np.sum(rv ** 4)
    xi = a * rv ** 2
    return xi, a


def norm_gaps(xi):
    s = np.diff(xi)
    return s / np.mean(s)


def Nriem(T):
    return T / (2 * np.pi) * (np.log(T / (2 * np.pi)) - 1) + 7.0 / 8.0


xiM, aM = unfold_maass(maass_r)
xiO, aO = unfold_maass(maass_r[odd_mask])
xiE, aE = unfold_maass(maass_r[even_mask])
sM, sO, sE = norm_gaps(xiM), norm_gaps(xiO), norm_gaps(xiE)
sR = norm_gaps(Nriem(gammas))
print(f"counts: odd={odd_mask.sum()}, even={even_mask.sum()}; empirical Weyl a: "
      f"all={aM:.5f}, odd={aO:.5f}, even={aE:.5f} (low-r Weyl 1/12={1/12:.5f})")
print(f"normalized NN gap variance: all={np.var(sM):.4f} (N={len(sM)}), "
      f"odd={np.var(sO):.4f} (N={len(sO)}), even={np.var(sE):.4f} (N={len(sE)}), "
      f"Riemann50={np.var(sR):.4f} (N={len(sR)})")
print("theoretical variances: GUE=0.1781, GOE=0.2732, Poisson=1.0")


def cdf_gue(s):
    a = 4.0 / np.pi
    return (32.0 / np.pi ** 2) * (
        np.sqrt(np.pi) / (4.0 * a ** 1.5) * erf(np.sqrt(a) * s)
        - s * np.exp(-a * s * s) / (2.0 * a))


def cdf_goe(s):
    return 1.0 - np.exp(-np.pi * s * s / 4.0)


def cdf_pois(s):
    return 1.0 - np.exp(-s)


print("\nKS tests of normalized NN gaps (GUE, GOE, Poisson):")
for name, g in [('Maass all', sM), ('Maass odd', sO), ('Maass even', sE), ('Riemann50', sR)]:
    kg = stats.kstest(g, cdf_gue)
    ko = stats.kstest(g, cdf_goe)
    kp = stats.kstest(g, cdf_pois)
    print(f"  {name:10s}: GUE D={kg.statistic:.3f} p={kg.pvalue:.4f} | "
          f"GOE D={ko.statistic:.3f} p={ko.pvalue:.4f} | "
          f"Poisson D={kp.statistic:.3f} p={kp.pvalue:.2e}")

# two-point correlation on unit-mean unfolded coordinates
def pair_corr_forward(pts, smax=2.0, bw=0.25):
    pts = np.sort(pts)
    d = []
    for i in range(len(pts)):
        dd = pts[i + 1:] - pts[i]
        d.extend(dd[dd < smax])
    d = np.array(d)
    bins = np.arange(0.0, smax + 1e-9, bw)
    cnt, _ = np.histogram(d, bins=bins)
    centers = 0.5 * (bins[:-1] + bins[1:])
    g = cnt / (len(pts) * bw)
    return centers, g


def pair_corr_circle(x, L, smax=2.0, bw=0.25):
    x = np.sort(np.mod(x, L))
    N = len(x)
    d = []
    for i in range(N):
        dd = np.abs(x - x[i])
        dd = np.minimum(dd, L - dd)
        dd = dd[dd > 1e-12]
        d.extend(dd[dd < smax])
    d = np.array(d)  # each unordered pair appears twice (i->j and j->i)
    bins = np.arange(0.0, smax + 1e-9, bw)
    cnt, _ = np.histogram(d, bins=bins)
    centers = 0.5 * (bins[:-1] + bins[1:])
    return centers, cnt / (2.0 * N * bw)


# normalize unfolded positions to unit mean spacing over their span
ptsM = xiM / np.mean(np.diff(xiM))
ptsO = xiO / np.mean(np.diff(xiO))
ptsE = xiE / np.mean(np.diff(xiE))
ptsR = Nriem(gammas) / np.mean(np.diff(Nriem(gammas)))
centers, gM = pair_corr_forward(ptsM)
_, gO = pair_corr_forward(ptsO)
_, gE = pair_corr_forward(ptsE)
_, gR = pair_corr_forward(ptsR)
bw = centers[1] - centers[0]
gGUE = np.array([1 - (np.sin(np.pi * c) / (np.pi * c)) ** 2 for c in centers])
p_odd = odd_mask.sum() / len(maass_r)
# proper independent mixture of two GUE sectors with densities p and 1-p
def g_gue_scaled(c):
    x = np.pi * c
    return np.where(np.abs(x) < 1e-12, 0.0, 1 - (np.sin(x) / x) ** 2)


gMix = p_odd ** 2 * g_gue_scaled(p_odd * centers) + \
       (1 - p_odd) ** 2 * g_gue_scaled((1 - p_odd) * centers) + 2 * p_odd * (1 - p_odd)
gPois = np.ones_like(centers)
print(f"\nPair correlation g(s), bins bw={bw:.2f}, centers: "
      + " ".join(f"{c:.2f}" for c in centers))
print("  Maass all : " + " ".join(f"{v:.2f}" for v in gM))
print("  Maass odd : " + " ".join(f"{v:.2f}" for v in gO))
print("  Maass even: " + " ".join(f"{v:.2f}" for v in gE))
print("  Riemann50 : " + " ".join(f"{v:.2f}" for v in gR))
print("  pure GUE  : " + " ".join(f"{v:.2f}" for v in gGUE))
print("  GUE mix   : " + " ".join(f"{v:.2f}" for v in gMix))
print("  Poisson   : " + " ".join(f"{v:.2f}" for v in gPois))

# Monte-Carlo CUE/Poisson pair-correlation nulls (N=50, parity mixture p_odd)
def cue_points(N, rng):
    Z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    Q = Q * (d / np.abs(d))[None, :]
    ang = np.sort(np.angle(np.linalg.eigvals(Q)))
    return N * ang / (2 * math.pi)  # [0,N) unit mean spacing


def mix_sim(rng, kind='cue'):
    No, Ne = int(odd_mask.sum()), int(even_mask.sum())
    Ntot = No + Ne
    # independent sectors embedded on common circle of length Ntot with densities
    if kind == 'cue':
        xo = cue_points(No, rng) * (Ntot / No)
        xe = cue_points(Ne, rng) * (Ntot / Ne)
    else:
        xo = np.sort(rng.uniform(0, Ntot, No))
        xe = np.sort(rng.uniform(0, Ntot, Ne))
    return np.concatenate([xo, xe])


def stat_L2(gvec, ref):
    return float(np.sum((gvec - ref) ** 2) * bw)


# observed pair correlation for all 50 on line; simulate circle pair correlation with same bins
NSIM = 200
rng = np.random.default_rng(19019)
# observed forward pair corr on line; compare to circle sims with length 50
T_obs_mix = stat_L2(gM, gMix)
T_obs_gue = stat_L2(gM, gGUE)
# For sims use circle pair corr up to 2.0; bin grid matches centers (includes 0-.25)
Ts_mix, Ts_gue, Ts_pois = [], [], []
for _ in range(NSIM):
    x = mix_sim(rng, 'cue')
    _, gg = pair_corr_circle(x, 50.0, smax=2.0, bw=bw)
    Ts_mix.append(stat_L2(gg, gMix))
    Ts_gue.append(stat_L2(gg, gGUE))
    xp = mix_sim(rng, 'pois')
    _, gp = pair_corr_circle(xp, 50.0, smax=2.0, bw=bw)
    Ts_pois.append(stat_L2(gp, gMix))
Ts_mix = np.array(Ts_mix); Ts_gue = np.array(Ts_gue); Ts_pois = np.array(Ts_pois)
p_mix = (np.sum(Ts_mix >= T_obs_mix) + 1) / (NSIM + 1)
p_gue_vs_sim = (np.sum(Ts_gue >= T_obs_gue) + 1) / (NSIM + 1)
p_mix_vs_pois = (np.sum(Ts_pois >= T_obs_mix) + 1) / (NSIM + 1)
print(f"\nPair-correlation L2 statistics (bins up to s=2, {NSIM} MC sims):")
print(f"  obs vs GUE mixture: T={T_obs_mix:.3f}, sim mean={Ts_mix.mean():.3f}, p={p_mix:.4f}")
print(f"  obs vs pure GUE   : T={T_obs_gue:.3f}, sim mean={Ts_gue.mean():.3f}, p={p_gue_vs_sim:.4f}")
print(f"  Poisson-mix sim vs mix theory: mean T={Ts_pois.mean():.3f}, p_mix={p_mix_vs_pois:.3f}")

# permutation test: cross-parity enrichment among pairs with raw gap < delta
print("\nCross-parity near-degeneracies and parity-label permutation tests:")
raw = np.array([p[0] for p in MAASS50])
par_bool = odd_mask.copy()
rngp = np.random.default_rng(19020)
for delta in (0.12, 0.20):
    pair_idx = [(i, j) for i in range(50) for j in range(i + 1, 50)
                if raw[j] - raw[i] < delta]
    ncross = sum(1 for i, j in pair_idx if par_bool[i] != par_bool[j])
    # permute parity labels preserving 32 odd / 18 even
    cnt_cross = []
    for _ in range(20000):
        perm = rngp.permutation(par_bool)
        c = sum(1 for i, j in pair_idx if perm[i] != perm[j])
        cnt_cross.append(c)
    cnt_cross = np.array(cnt_cross)
    p_cross = (np.sum(cnt_cross >= ncross) + 1) / (len(cnt_cross) + 1)
    print(f"  pairs with raw gap<{delta:.2f}: {len(pair_idx)} pairs, "
          f"cross-parity={ncross}, permutation p(>={ncross})={p_cross:.4f}; "
          f"null mean={cnt_cross.mean():.2f}")

# same-parity pair counts / smallest same-sector gaps
print("\nClosest pairs with raw gap<0.12 (indices, parity, gap):")
for i in range(50):
    for j in range(i + 1, 50):
        dr = raw[j] - raw[i]
        if dr < 0.12:
            print(f"  ({i+1:2d},{j+1:2d}) {par[i]}/{par[j]} dr={dr:.4f}")

# residue vs nearest opposite-parity gap for known residues
print("\nKnown residues vs nearest opposite-parity Maass distance (among 50):")
print(f"{'j':>2} {'par':>3} {'r_j':>10} {'|ResQ|':>9} {'nearest opp dr':>14} {'|c_j|':>9} {'src':>5}")
gaps_opp = []
res_vals = []
for d in sorted(known_all, key=lambda z: z['j']):
    j = d['j']
    pj = par[j - 1]
    mask = par != pj
    dr = float(np.min(np.abs(raw[mask] - raw[j - 1])))
    gaps_opp.append(dr); res_vals.append(abs(d['ResQ']))
    print(f"{j:2d} {pj:>3} {d['r']:10.5f} {abs(d['ResQ']):9.5f} "
          f"{dr:14.4f} {abs(d['c']):9.5f} {d['src']:>5}")
if not SKIP_MAYER:
    rho_sp, p_sp = stats.spearmanr(np.log(gaps_opp), np.log(res_vals))
    print(f"  Spearman(log nearest-opposite gap, log|ResQ|), n={len(gaps_opp)}: "
          f"rho={rho_sp:+.3f}, p={p_sp:.4f} (small n, outliers j=9,10,34,35)")

# Monte-Carlo power / sample-size illustration for GUE vs GOE vs Poisson spacing
print("\nFinite-sample KS discrimination illustration (i.i.d. Wigner surmise spacings):")
rngs = np.random.default_rng(19021)

# use tabulated inverse CDF for GUE/GOE
grid = np.linspace(0, 5, 40000)
cdfg = np.maximum.accumulate(cdf_gue(grid))
cdfgo = np.maximum.accumulate(cdf_goe(grid))
cdfp = cdf_pois(grid)
for Ns in (31, 18):
    Ds_gue_gue, Ds_gue_goe, Ds_goe_gue, Ds_pois_gue = [], [], [], []
    for _ in range(1000):
        u = rngs.uniform(0, 1, Ns)
        sg = np.interp(u, cdfg, grid)
        ug = rngs.uniform(0, 1, Ns)
        so = np.interp(ug, cdfgo, grid)
        sp = -np.log(rngs.uniform(0, 1, Ns))
        # KS statistic of sample against GUE and GOE CDF
        def ksD(x, cdf):
            xs = np.sort(x)
            nn = len(xs)
            return max(np.max(np.abs(cdf(xs) - (np.arange(nn) + 1) / nn)),
                       np.max(np.abs(cdf(xs) - np.arange(nn) / nn)))
        Ds_gue_gue.append(ksD(sg, cdf_gue))
        Ds_gue_goe.append(ksD(sg, cdf_goe))
        Ds_goe_gue.append(ksD(so, cdf_gue))
        Ds_pois_gue.append(ksD(sp, cdf_gue))
    print(f"  N={Ns} true-GUE: median KS(GUE)={np.median(Ds_gue_gue):.3f}, "
          f"median KS(GOE)={np.median(Ds_gue_goe):.3f}; "
          f"true-GOE median KS(GUE)={np.median(Ds_goe_gue):.3f}; "
          f"true-Poisson median KS(GUE)={np.median(Ds_pois_gue):.3f}")

print(f"\nTotal runtime: {time.time()-T0:.1f}s")
