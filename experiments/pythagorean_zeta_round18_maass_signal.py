#!/usr/bin/env python3
r"""
Round 18 -- numerical detection of rescaled Maass frequencies in the positive
generalized Maass-Pythagorean count, spectral/gap statistics, and Mayer checks.

All files under ~/newmath; ~/lean is never modified.

Main objects (Rounds 16--17):
  Q_d(s) = zeta(2 d s) / Z_S(d s) = Q_1(d s)
         = sum_{n>=1} sum_M w(M) (n^2 N_M)^(-d s),   w(M)>0,
  C_d(X) = sum_{n^2 N_M <= X^(1/d)} w(M) = C_1(X^(1/d)).
  Poles of Q_1 in Re s>0: s=1 and w_j=1/2+i r_j (Maass zeros).
  Res_{w_j} Q_1 = zeta(1+2 i r_j)/Z_S'(w_j),  c_j=ResQ/w_j.

Smoothed triangular count:
  S_d(X) = sum_{x^d<=X} c_x (1 - x^d/X),  x=n^2 N_M,  c_x=sum w(M).
  Asymptotic (conditional on contour growth, formal for sharp/triangular):
  S_d(X) = R_1 X^(1/d) d/(d+1)
           + 2 Re sum_j [ c_j d/(w_j+d) X^(w_j/d) ] + error,
  frequency in t_X=log X is r_j/d, normalized residual oscillates at r_j/d.

Sections:
  0. positive expansion atoms and validation to Y=10^6
  1. smoothed count, Hann periodogram at d=1,2, peaks and amplitude checks
  2. reconstruction from first ten Maass poles, sensitivity
  3. null tests (random frequency, translation, shuffle, Riemann baseline)
  4. gap/pair statistics: LMFDB level-1 Maass eigenvalues vs Riemann zeros,
     parity-sector level crossings, and selective Mayer determinant checks
"""
import math, time
import numpy as np
import mpmath as mp
from math import gcd, isqrt
from scipy import stats

mp.mp.dps = 20
T0 = time.time()


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


# ---------------------------------------------------------------------------
# primitive closed geodesics / positive generalized expansion (Round 17 code)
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
    p = {}
    c = {}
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
# Mayer determinant for validation and selective new roots
# ---------------------------------------------------------------------------
def mayer_det(s, N, dps=80):
    mp.mp.dps = dps
    s = mp.mpc(s)
    zs = [mp.zeta(2 * s + r) - 1 for r in range(2 * N - 1)]
    B = [[mp.mpc(0)] * N for _ in range(N)]
    for p in range(N):
        for k in range(N):
            rr = p + k
            a = 2 * s + rr
            bn = mp.gamma(a) / (mp.gamma(a - k) * mp.factorial(k))
            B[p][k] = ((-1) ** k) * bn * zs[rr]
    M = mp.matrix(N, N)
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p) * ((-1) ** (j - p))
            for k in range(N):
                M[k, j] += c * B[p][k]
    return mp.det(mp.eye(N) - M * M)


def mayer_newton_real_r(r0, N, dps, h='1e-4'):
    """One complex Newton step w -> w - Z/Z' at Re w=1/2, finite-difference Z'."""
    mp.mp.dps = dps
    s = mp.mpc('0.5', str(r0))
    z0 = mayer_det(s, N, dps)
    hh = mp.mpf(h)
    zpl = mayer_det(s + hh, N, dps)
    zmi = mayer_det(s - hh, N, dps)
    zp = (zpl - zmi) / (2 * hh)
    step = z0 / zp
    r1 = s.imag - step.imag
    # evaluate residual at new point (real part snapped to 1/2)
    z1 = mayer_det(mp.mpc('0.5', r1), N, dps)
    return z0, z1, r1, step


# Round-17 first ten Maass data (r_j and c_j = Res Q_1 / w_j)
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
R1 = 0.3862636297730653  # zeta(2)/Z_S'(1), Round 17

# First 50 level-1 Maass eigenvalues from LMFDB (labels 1.1--1.50), 8 digits;
# symmetries from the same table (o=odd, e=even).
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


print("Round 18 -- rescaled Maass frequencies in the positive generalized count")
print("Q_d(s)=zeta(2ds)/Z_S(ds); C_d(X)=C_1(X^(1/d));")
print("triangular smoothed residual / X^(1/(2d)) oscillates at r_j/d.")

# ---------------------------------------------------------------------------
# 0. positive expansion, atoms, validation
# ---------------------------------------------------------------------------
hdr("0. Positive generalized expansion of Q_1 and atom list up to Y=10^6")
YMAX = 1.0e6
arrx, w, geo, nnorms = build_expansion(YMAX)
print(f"primitive norm groups={nnorms}, geodesic-multiset atoms N_M<=1e6={len(geo)}, "
      f"generalized atoms x=n^2 N_M<=1e6={len(arrx)}")
print(f"first x atoms: {', '.join(f'{x:.5f}' for x in arrx[:10])}")
# validation of the positive expansion at s=5 against Mayer Q_1(5)
partial5 = float(np.sum(w * arrx ** (-5.0)))
mp.mp.dps = 60
Z5 = mayer_det(mp.mpf(5), 40, 60)
Q15 = mp.zeta(10) / Z5
print(f"sum_(x<=1e6) c_x x^-5 = {partial5:.17g}")
print(f"Mayer Q_1(5)=zeta(10)/Z_S(5) = {mp.nstr(Q15,18)} ; "
      f"|diff| = {mp.nstr(abs(partial5 - Q15),4)}")
pref = np.cumsum(w)
prefx = np.cumsum(w * arrx)
prefx2 = np.cumsum(w * arrx * arrx)


def C1(Y):
    k = np.searchsorted(arrx, Y * (1 + 1e-12), side='right')
    return float(pref[k - 1]) if k > 0 else 0.0


print("C_1(Y) vs R_1 Y (exact atom enumeration):")
print(f"{'Y':>9} {'C_1(Y)':>15} {'R_1 Y':>15} {'(C-main)/sqrt(Y)':>18}")
for Y in [10, 100, 1000, 10000, 100000, 1000000]:
    cv = C1(Y)
    print(f"{Y:9d} {cv:15.6f} {R1*Y:15.6f} {(cv-R1*Y)/math.sqrt(Y):18.6f}")

# ---------------------------------------------------------------------------
# 1. smoothed count and periodogram, d=1 and d=2
# ---------------------------------------------------------------------------
hdr("1. Smoothed count S_d(X), residual and Hann periodogram (Y range 10..1e6)")
NGRID = 4096
YMIN = 10.0
MFFT = 131072
rng = np.random.default_rng(20261230)


def spectral_data(d):
    ts = np.linspace(math.log(YMIN ** d), math.log(YMAX ** d), NGRID)
    X = np.exp(ts)
    xd = arrx ** d if d == 1 else arrx ** 2
    pref_d = prefx if d == 1 else prefx2
    k = np.searchsorted(xd, X * (1 + 1e-12), side='right')
    P = np.where(k > 0, pref[np.maximum(k - 1, 0)], 0.0)
    Qd = np.where(k > 0, pref_d[np.maximum(k - 1, 0)], 0.0)
    S = P - Qd / X
    main = R1 * X ** (1.0 / d) * d / (d + 1.0)
    res = (S - main) / X ** (1.0 / (2.0 * d))
    x = res - np.mean(res)
    win = np.hanning(NGRID)
    F = np.fft.rfft(x * win, MFFT)
    freq = np.fft.rfftfreq(MFFT, d=(ts[1] - ts[0])) * 2 * np.pi
    power = np.abs(F)
    return dict(ts=ts, X=X, S=S, res=res, x=x, freq=freq, power=power, d=d)


def peak_table(sd, J=10):
    ts, res, freq, power, d = sd['ts'], sd['res'], sd['freq'], sd['power'], sd['d']
    print(f"d={d}: residual std={np.std(res):.6f}, mean={np.mean(res):.6f}; "
          f"resolution=2pi/Dt={2*np.pi/(ts[-1]-ts[0]):.4f}, "
          f"zero-padded bin={freq[1]-freq[0]:.5f}")
    print(f"{'j':>2} {'r_j/d':>9} {'f_peak':>9} {'err':>8} {'A_peak':>9} "
          f"{'A_pred':>9} {'peak/bg':>8} {'P_exact':>9}")
    for j in range(J):
        f0 = R10[j] / d
        mask = (freq > f0 - 0.35 / d) & (freq < f0 + 0.35 / d)
        kk = np.where(mask)[0][np.argmax(power[mask])]
        fpk = freq[kk]
        ppk = power[kk]
        bgmask = ((freq > f0 - 1.5 / d) & (freq < f0 + 1.5 / d) &
                  (np.abs(freq - f0) > 0.35 / d))
        bg = np.median(power[bgmask])
        ap_base = C10[j] * d / (0.5 + d + 1j * R10[j])
        ap_phys = 2 * abs(ap_base)
        amp_peak = 2 * ppk / (NGRID / 2.0)
        pexact = np.interp(f0, freq, power)
        print(f"{j+1:2d} {f0:9.4f} {fpk:9.4f} {fpk-f0:+8.4f} {amp_peak:9.6f} "
              f"{ap_phys:9.6f} {ppk/bg:8.2f} {pexact:9.4f}")
    # direct Hann projection at exact r_j
    win = np.hanning(NGRID)
    sw = win.sum()
    x = sd['x']
    print("  exact-frequency Hann projections a_obs vs a_pred=c_j d/(w_j+d):")
    print(f"  {'j':>2} {'|a_obs|':>10} {'|a_pred|':>10} {'ratio':>7} {'dphase(rad)':>12}")
    for j in range(J):
        f0 = R10[j] / d
        a_obs = np.sum(win * x * np.exp(-1j * f0 * ts)) / sw
        a_pred = C10[j] * d / (0.5 + d + 1j * R10[j])
        print(f"  {j+1:2d} {abs(a_obs):10.6f} {abs(a_pred):10.6f} "
              f"{abs(a_obs)/abs(a_pred):7.3f} {np.angle(a_obs)-np.angle(a_pred):+12.4f}")


sd1 = spectral_data(1)
peak_table(sd1, 10)
sd2 = spectral_data(2)
peak_table(sd2, 10)

# reconstruction from predicted first J Maass poles
hdr("2. Numerical reconstruction from first Maass poles (d=1, d=2)")
for d, sd in [(1, sd1), (2, sd2)]:
    ts, res = sd['ts'], sd['res']
    u = ts if d == 1 else ts / 2.0
    print(f"d={d}: predicted S residual = 2 Re sum_j a_j e^(i r_j u), "
          f"a_j=c_j d/(w_j+d), u=log Y")
    print(f"  {'J':>3} {'R^2(pred)':>10} {'corr':>8} {'rms residual':>13}")
    for J in [1, 2, 3, 5, 8, 10]:
        pred = np.zeros_like(res)
        for j in range(J):
            ap = C10[j] * d / (0.5 + d + 1j * R10[j])
            pred += 2 * np.real(ap * np.exp(1j * R10[j] * u))
        r2 = 1 - np.var(res - pred) / np.var(res)
        corr = np.corrcoef(res, pred)[0, 1]
        print(f"  {J:3d} {r2:10.4f} {corr:8.4f} {np.std(res-pred):13.6f}")

# sensitivity to Ymin and window (first two peaks)
hdr("2b. Sensitivity of first peak locations/amplitudes to Ymin (d=1, Hann)")
print(f"{'Ymin':>6} {'f1_peak':>9} {'A1_peak':>9} {'A1_pred':>9} "
      f"{'f2_peak':>9} {'A2_peak':>9} {'A2_pred':>9}")
for ym in [1.0, 2.0, 10.0, 100.0]:
    N = 4096
    ts = np.linspace(math.log(ym), math.log(YMAX), N)
    Y = np.exp(ts)
    k = np.searchsorted(arrx, Y * (1 + 1e-12), side='right')
    P = np.where(k > 0, pref[np.maximum(k - 1, 0)], 0.0)
    Q = np.where(k > 0, prefx[np.maximum(k - 1, 0)], 0.0)
    res = (P - Q / Y - 0.5 * R1 * Y) / np.sqrt(Y)
    F = np.fft.rfft((res - np.mean(res)) * np.hanning(N), MFFT)
    freq = np.fft.rfftfreq(MFFT, d=(ts[1] - ts[0])) * 2 * np.pi
    power = np.abs(F)
    vals = []
    for j in [0, 1]:
        f0 = R10[j]
        mask = (freq > f0 - 0.35) & (freq < f0 + 0.35)
        kk = np.where(mask)[0][np.argmax(power[mask])]
        vals += [freq[kk], 2 * power[kk] / (N / 2.0)]
    ap1 = 2 * abs(C10[0] / (1.5 + 1j * R10[0]))
    ap2 = 2 * abs(C10[1] / (1.5 + 1j * R10[1]))
    print(f"{ym:6.0f} {vals[0]:9.4f} {vals[1]:9.6f} {ap1:9.6f} "
          f"{vals[2]:9.4f} {vals[3]:9.6f} {ap2:9.6f}")

# ---------------------------------------------------------------------------
# 3. null tests
# ---------------------------------------------------------------------------
hdr("3. Null tests on the d=1 Hann periodogram")
freq, power = sd1['freq'], sd1['power']
P_at = lambda f: np.interp(f, freq, power)
J = 10
P_R = np.array([P_at(r) for r in R10])
stat = lambda vals: np.sum(np.log(vals + 1e-9))
obs_stat = stat(P_R)
print(f"observed first-10 log-power sum = {obs_stat:.4f}; P(r_j) = "
      + ", ".join(f"{v:.3f}" for v in P_R))

# single-frequency empirical p-values (Monte Carlo uniform on [5,30])
rf = rng.uniform(5.0, 30.0, 200000)
pf = P_at(rf)
print("single-frequency empirical p-values (200000 uniform frequencies in [5,30]):")
for j in range(J):
    p = (np.sum(pf >= P_R[j]) + 1) / (len(pf) + 1)
    print(f"  j={j+1:2d} r={R10[j]:8.4f} P={P_R[j]:9.4f} p={p:.5f}")

# random frequency-set null, same J=10
NDRAWS = 100000
rset = rng.uniform(5.0, 30.0, (NDRAWS, J))
Pset = P_at(rset.ravel()).reshape(NDRAWS, J)
srand = np.sum(np.log(Pset + 1e-9), axis=1)
p_rand = (np.sum(srand >= obs_stat) + 1) / (NDRAWS + 1)
print(f"random 10-frequency set null (100000 draws): p={p_rand:.5f}, "
      f"random median stat={np.median(srand):.3f}, max={srand.max():.3f}")

# translation comb null delta in [-2,2]
R10np = np.array(R10)
deltas = np.linspace(-2.0, 2.0, 40001)
Fmat = R10np[None, :] + deltas[:, None]
Pd = P_at(Fmat.ravel()).reshape(len(deltas), J)
sd_stat = np.sum(np.log(Pd + 1e-9), axis=1)
p_trans = np.mean(sd_stat >= obs_stat)
print(f"translation comb null delta in [-2,2]: p={p_trans:.5f}; "
      f"argmax delta={deltas[np.argmax(sd_stat)]:+.4f}, max stat={sd_stat.max():.3f}")

# residual shuffle null (1000 permutations), direct Hann projections
win = np.hanning(NGRID)
x1 = sd1['x']
obs_shuf = np.sum(np.log(np.array(
    [abs(np.sum(win * x1 * np.exp(-1j * f * sd1['ts']))) ** 2
     for f in R10]) + 1e-12))
cnt = 0
NSH = 1000
for _ in range(NSH):
    xp = rng.permutation(x1)
    st = np.sum(np.log(np.array(
        [abs(np.sum(win * xp * np.exp(-1j * f * sd1['ts']))) ** 2
         for f in R10]) + 1e-12))
    if st >= obs_shuf:
        cnt += 1
print(f"residual shuffle null (1000 permutations): p={(cnt+1)/(NSH+1):.5f}")

# Riemann baseline frequencies gamma_j/2 (uncancelled Selberg zeros at rho/2)
mp.mp.dps = 20
gammas10 = np.array([float(mp.zetazero(k).imag) for k in range(1, 11)])
base_lines = []
for scale, label in [(0.5, 'gamma_j/2'), (1.0, 'gamma_j')]:
    vals = np.array([P_at(f * scale) for f in gammas10])
    st = stat(vals)
    pr = (np.sum(srand >= st) + 1) / (NDRAWS + 1)
    base_lines.append((label, st, pr, vals))
    print(f"Riemann baseline {label}: stat={st:.4f}, random-set p={pr:.5f}, "
          f"P values = " + ", ".join(f"{v:.2f}" for v in vals))

# ---------------------------------------------------------------------------
# 4. gap / pair statistics and selective Mayer checks for r_11..r_30
# ---------------------------------------------------------------------------
hdr("4. Spectral statistics: first 50 Maass eigenvalues vs 50 Riemann zeros")
mp.mp.dps = 20
maass_r = np.array([p[0] for p in MAASS50])
maass_p = [p[1] for p in MAASS50]
print("LMFDB first-10 vs Round-17 values: max |diff| = "
      f"{np.max(np.abs(maass_r[:10]-np.array(R10))):.3e} (LMFDB tabulated 8 digits)")
gammas = np.array([float(mp.zetazero(k).imag) for k in range(1, 51)])


def unfold_maass(rv):
    # empirical smooth counting Nbar(r)=a r^2 fitted to ranks j-1/2
    jj = np.arange(1, len(rv) + 1) - 0.5
    a = np.sum(jj * rv ** 2) / np.sum(rv ** 4)
    xi = a * rv ** 2
    return xi, a


def perhaps_norm_gaps(xi):
    s = np.diff(xi)
    return s / np.mean(s)


def Nriem(T):
    return T / (2 * np.pi) * (np.log(T / (2 * np.pi)) - 1) + 7.0 / 8.0


xiM, aM = unfold_maass(maass_r)
sM = perhaps_norm_gaps(xiM)
sR = perhaps_norm_gaps(Nriem(gammas))
# parity sectors
xiO, aO = unfold_maass(np.array([p[0] for p in MAASS50 if p[1] == 'o']))
xiE, aE = unfold_maass(np.array([p[0] for p in MAASS50 if p[1] == 'e']))
sO = perhaps_norm_gaps(xiO)
sE = perhaps_norm_gaps(xiE)
print(f"empirical Weyl fit a: all={aM:.6f}, odd={aO:.6f}, even={aE:.6f} "
      f"(theoretical low-T Weyl 1/12={1/12:.6f})")
print(f"normalized nearest-neighbor gap variance: all={np.var(sM):.4f} "
      f"(N={len(sM)}), odd={np.var(sO):.4f} (N={len(sO)}), "
      f"even={np.var(sE):.4f} (N={len(sE)}), Riemann50={np.var(sR):.4f} "
      f"(GUE Wigner surmise var=0.1781)")
print(f"min normalized gap: all={np.min(sM):.4f}, odd={np.min(sO):.4f}, "
      f"even={np.min(sE):.4f}, Riemann={np.min(sR):.4f}")

# KS tests against GUE Wigner surmise and Poisson, and two-sample KS
from scipy.special import erf


def cdf_gue(s):
    a = 4.0 / np.pi
    return (32.0 / np.pi ** 2) * (
        np.sqrt(np.pi) / (4.0 * a ** 1.5) * erf(np.sqrt(a) * s)
        - s * np.exp(-a * s * s) / (2.0 * a))


def cdf_pois(s):
    return 1.0 - np.exp(-s)


for name, g in [('Maass all', sM), ('Maass odd', sO), ('Maass even', sE),
                ('Riemann50', sR)]:
    ks_g = stats.kstest(g, cdf_gue)
    ks_p = stats.kstest(g, cdf_pois)
    print(f"  {name:10s}: KS GUE D={ks_g.statistic:.3f} p={ks_g.pvalue:.4f}; "
          f"KS Poisson D={ks_p.statistic:.3f} p={ks_p.pvalue:.3e}")
print(f"  two-sample KS Maass(all) vs Riemann: D={stats.ks_2samp(sM, sR).statistic:.3f}, "
      f"p={stats.ks_2samp(sM, sR).pvalue:.4f}")
print(f"  two-sample KS Maass(odd) vs Riemann: D={stats.ks_2samp(sO, sR).statistic:.3f}, "
      f"p={stats.ks_2samp(sO, sR).pvalue:.4f}")

# pair correlation g(s) on unfolded points (unit mean spacing)
def pair_corr(xi, smax=2.0, bw=0.25):
    pts = np.sort(xi)
    pts = pts / np.mean(np.diff(pts))  # normalize to unit mean spacing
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


for name, xi in [('Maass all', xiM), ('Maass odd', xiO), ('Riemann50', Nriem(gammas))]:
    c, g = pair_corr(xi)
    print(f"pair correlation {name:10s}: " + " ".join(f"{v:.2f}" for v in g))
print("  pair correlation GUE        : " + " ".join(
    f"{1-(np.sin(np.pi*c)/(np.pi*c))**2:.2f}" for c in pair_corr(xiM)[0]))
print("  pair correlation GUE mixture: " + " ".join(
    f"{0.5*(1+1-(np.sin(np.pi*c)/(np.pi*c))**2):.2f}" for c in pair_corr(xiM)[0]))
print("  (bins centers: " + " ".join(f"{c:.2f}" for c in pair_corr(xiM)[0]) + ")")

# smallest same-parity and opposite-parity gaps among first 50
pairs = []
for i in range(len(MAASS50)):
    for j in range(i + 1, len(MAASS50)):
        dr = MAASS50[j][0] - MAASS50[i][0]
        if dr < 0.12:
            pairs.append((dr, i + 1, j + 1, MAASS50[i][1], MAASS50[j][1]))
pairs.sort()
print("closest Maass pairs with dr<0.12 among first 50 (j_i,j_j, parity, dr):")
for dr, i, j, pi, pj in pairs:
    print(f"  ({i:2d},{j:2d}) {pi}/{pj} dr={dr:.4f}")

# cross-distance Maass-Riemann (raw frequencies)
cross = np.min(np.abs(maass_r[:, None] - gammas[None, :]), axis=1)
print(f"Maass vs Riemann50 raw cross nearest distance: "
      f"min={cross.min():.5f}, mean={cross.mean():.4f} "
      f"(uniform expectation ~ {np.mean(np.diff(gammas)) / 4:.3f})")

# selective Mayer determinant checks at r_11, r_20, r_30
hdr("4b. Selective Mayer determinant checks for new Maass roots r_11..r_30")
# (index j, LMFDB r_j, Mayer N, dps)
checks = [(11, MAASS50[10][0], 70, 80),
          (20, MAASS50[19][0], 84, 100),
          (30, MAASS50[29][0], 94, 110)]
print(f"{'j':>2} {'r_LMFDB':>12} {'N':>3} {'r_Mayer':>13} {'r_M-r_L':>10} "
      f"{'|Z(r_L)|':>10} {'|Z(r_M)|':>10}")
for jj, rl, N, dps in checks:
    t0 = time.time()
    z0, z1, r1, step = mayer_newton_real_r(rl, N, dps)
    print(f"{jj:2d} {rl:12.7f} {N:3d} {mp.nstr(r1,12):>13} "
          f"{mp.nstr(r1-mp.mpf(str(rl)),4):>10} {mp.nstr(abs(z0),4):>10} "
          f"{mp.nstr(abs(z1),4):>10}   ({time.time()-t0:.1f}s)", flush=True)

print(f"\nTotal runtime: {time.time()-T0:.1f}s")
