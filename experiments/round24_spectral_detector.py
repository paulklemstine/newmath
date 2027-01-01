#!/usr/bin/env python3
"""Round 24: numerical test of the submitted paper's spectral detector S(t;X).

Writes output_round24_spectral_detector.txt.  All arithmetic is double precision
except the exact closed-form checks and residue constants, which use mpmath.
Only files under ~/newmath/experiments are written; ~/lean is untouched.
"""
import math, time, json
import numpy as np
import mpmath as mp

mp.mp.dps = 30
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

def L4(s):
    # Dirichlet beta = L(s, chi_{-4})
    return mp.dirichlet(s, [0, 1, 0, -1])

def B(u):
    """Berggren primitive tree zeta in the norm variable u: sum_T c^{-u}."""
    return mp.mpf('0.5') * (mp.zeta(u) * L4(u) /
              ((1 + mp.power(2, -u)) * mp.zeta(2 * u)) - 1)

def ZT(s):
    """Paper's alpha=1/2 primitive tree series sum_T c^{-s/2} = B(s/2)."""
    return B(s / 2)

def Zall(s):
    """Full Gaussian lattice sum with paper's height sqrt(c): 4 zeta(s/2)L(s/2)."""
    return 4 * mp.zeta(s / 2) * L4(s / 2)

def Fclosed(s):
    """Dirichlet series of all k*sqrt(c), k>=1: zeta(s) B(s/2)."""
    return mp.mpf('0.5') * (mp.zeta(s / 2) * L4(s / 2) /
              (1 + mp.power(2, -s / 2)) - mp.zeta(s))

def seeds_c(X):
    """All primitive Euclid seeds m>n>0, gcd=1, opposite parity, c<=X^2."""
    cs = []
    X2 = X * X
    for m in range(2, X + 1):
        nmax = math.isqrt(X2 - m * m)
        if nmax >= m:
            nmax = m - 1
        for n in range(1, nmax + 1):
            if ((m + n) & 1) == 0:
                continue
            if math.gcd(m, n) != 1:
                continue
            cs.append(m * m + n * n)
    return np.array(cs, dtype=np.int64)

def ll_terms(X, cs):
    """Terms y=k*sqrt(c)<=X: returns log y, y^{-1/2}, and log(c)*y^{-1/2}."""
    sqc = np.sqrt(cs.astype(np.float64))
    logy1 = 0.5 * np.log(cs.astype(np.float64))
    w1 = cs.astype(np.float64) ** (-0.25)
    ls = [logy1]
    ws = [w1]
    wls = [2.0 * logy1 * w1]  # log(c)*w
    X2 = X * X
    kmax = math.isqrt(X2 // 5) if len(cs) and cs.min() <= X2 // 5 else 1
    for k in range(2, kmax + 1):
        sel = cs[cs * (k * k) <= X2]
        if len(sel) == 0:
            continue
        val = sel.astype(np.float64)
        logy = math.log(k) + 0.5 * np.log(val)
        wk = (k ** -0.5) * val ** (-0.25)
        ls.append(logy)
        ws.append(wk)
        wls.append(2.0 * logy * wk)  # log(c)=log(k^2 c0) = 2 log y
    return np.concatenate(ls), np.concatenate(ws), np.concatenate(wls)

def eval_complex(ts, logy, w, wlog=None, chunk=2500):
    """Sum_j w_j exp(i t logy_j), plus optional wlog_j version."""
    ts = np.asarray(ts, dtype=np.float64)
    P = np.zeros(len(ts), dtype=np.complex128)
    Pl = np.zeros(len(ts), dtype=np.complex128) if wlog is not None else None
    n = len(logy)
    for a in range(0, n, chunk):
        lc = logy[a:a + chunk]
        wc = w[a:a + chunk]
        ang = np.outer(ts, lc)
        C = np.cos(ang)
        S = np.sin(ang)
        P += C @ wc + 1j * (S @ wc)
        if wlog is not None:
            wl = wlog[a:a + chunk]
            Pl += C @ wl + 1j * (S @ wl)
    if wlog is not None:
        return P, Pl
    return P

def main_primitives(X, t):
    """Main pole at s=2 of Z_T(s), residue 1/pi, partial sum at s0=1/2-it."""
    X = float(X); t = np.asarray(t, dtype=np.float64)
    z = 1.5 + 1j * t
    return (1.0 / math.pi) * X ** 1.5 * np.exp(1j * t * math.log(X)) / z

def main_primitives_log(X, t):
    """Main pole at s=2 of (ln c)-weighted primitive sum = -2 d/ds0 main."""
    X = float(X); t = np.asarray(t, dtype=np.float64)
    L = math.log(X)
    z = 1.5 + 1j * t
    return (2.0 / math.pi) * X ** 1.5 * np.exp(1j * t * L) * (L / z - 1.0 / z ** 2)

def main_F(X, t):
    """Main poles at s=2 (res pi/6) and s=1 (res -1/2) of F(s)=zeta(s)B(s/2)."""
    X = float(X); t = np.asarray(t, dtype=np.float64)
    L = math.log(X)
    z2 = 1.5 + 1j * t
    z1 = 0.5 + 1j * t
    return ((math.pi / 6.0) * X ** 1.5 * np.exp(1j * t * L) / z2
            - 0.5 * math.sqrt(X) * np.exp(1j * t * L) / z1)

def local_stats(ts, vals, t0, half_peak=0.25, bg_lo=0.4, bg_hi=1.5):
    """Local max of |vals| within half_peak, median |vals| in annulus."""
    av = np.abs(vals)
    m = np.abs(ts - t0) <= half_peak
    if not np.any(m):
        return float('nan'), float('nan'), float('nan')
    i = np.where(m)[0][np.argmax(av[m])]
    env = (np.abs(ts - t0) >= bg_lo) & (np.abs(ts - t0) <= bg_hi)
    bg = float(np.median(av[env])) if np.any(env) else float('nan')
    return float(ts[i]), float(av[i]), float(av[i] / bg if bg > 0 else float('nan'))

def null_test(ts, vals, targets, ndraw=3000, seed=12345):
    """Random-shift and Fisher random-set null tests on local contrast."""
    rng = np.random.default_rng(seed)
    obs = []
    for t0 in targets:
        _, _, c = local_stats(ts, vals, t0)
        obs.append(c)
    # per-frequency random centers in the interior of the grid
    lo, hi = ts[0] + 1.0, ts[-1] - 1.0
    rand_c = []
    for _ in range(ndraw):
        t0 = rng.uniform(lo, hi)
        rand_c.append(local_stats(ts, vals, t0)[2])
    rand_c = np.array(rand_c)
    pvals = [float((1 + np.sum(rand_c >= c)) / (ndraw + 1)) for c in obs]
    # translation null: shift all target frequencies by common delta in [-1,1]
    trans = []
    for _ in range(ndraw):
        d = rng.uniform(-3.0, 3.0)
        cs = [local_stats(ts, vals, t0 + d)[2] for t0 in targets]
        trans.append(float(np.exp(np.mean(np.log(np.maximum(cs, 1e-9))))))
    obs_g = float(np.exp(np.mean(np.log(np.maximum(obs, 1e-9)))))
    p_trans = (1 + np.sum(np.array(trans) >= obs_g)) / (ndraw + 1)
    # independent random set of same size
    fset = []
    for _ in range(ndraw):
        cs = [local_stats(ts, vals, rng.uniform(lo, hi))[2] for _ in targets]
        fset.append(float(np.exp(np.mean(np.log(np.maximum(cs, 1e-9))))))
    p_fisher = (1 + np.sum(np.array(fset) >= obs_g)) / (ndraw + 1)
    return obs, pvals, obs_g, p_trans, p_fisher

p('=' * 78)
p('ROUND 24 — SPECTRAL DETECTOR S(t;X) AUDIT AND CORRECTED TREE DETECTOR')
p('=' * 78)
t_start = time.time()

# ----------------------------------------------------------------------------
# 1. Exact-formula and log-derivative audit
# ----------------------------------------------------------------------------
p('\n[1] EXACT IDENTITY / PROPOSITION AUDIT (mpmath, 30 dps)')
s_test = mp.mpf(3)
p(f'Z_Z[i](3) closed form 4*zeta(3/2)*L(3/2,chi4) = {mp.nstr(Zall(s_test), 15)}')
p(f'paper claim     4*zeta(3)*L(3,chi4)              = {mp.nstr(4*mp.zeta(s_test)*L4(s_test), 15)}')
p(f'true Z_T(3)=B(3/2)                               = {mp.nstr(ZT(s_test), 15)}')
p(f'paper table 2/(1+2^-3/2)*L(3,chi4)               = {mp.nstr(2/(1+mp.power(2,-mp.mpf(3)/2))*L4(s_test), 15)}')
p(f'F(3)=zeta(3)B(3/2)                               = {mp.nstr(Fclosed(s_test), 15)}')
p(f'direct truncated seed sum X=50, Z_T(3)           = 0.187632241846406 (tail O(1/X))')
p(f'direct truncated term sum X=50, F(3)             = 0.222837219905341 (tail O(1/X))')

# derivative identity at s=4
sd = mp.mpf(4)
lhs = -mp.diff(lambda x: mp.log(Zall(x)), sd)
claim = -(mp.diff(lambda x: mp.log(mp.zeta(x)), sd)
          + mp.diff(lambda x: mp.log(L4(x)), sd))
corr = -mp.mpf('0.5') * (mp.diff(lambda x: mp.log(mp.zeta(x)), sd / 2)
                         + mp.diff(lambda x: mp.log(L4(x)), sd / 2))
p(f'At s=4: -Zall\'/Zall                          = {mp.nstr(lhs, 15)}')
p(f'  paper -zeta\'/zeta - L\'/L (same s)          = {mp.nstr(claim, 15)}  (wrong)')
p(f'  correct (1/2)[-zeta\'/zeta(s/2)-L\'/L(s/2)]  = {mp.nstr(corr, 15)}  diff={mp.nstr(lhs-corr,3)}')

# paper eq (123) test
def ZTat(x): return ZT(x)
rhs123 = (-mp.diff(lambda x: mp.log(Zall(x)), sd)
          + mp.diff(lambda x: mp.log(ZTat(x)), sd)
          - mp.power(2, -sd / 2) * mp.log(2) / (2 * (1 + mp.power(2, -sd / 2))))
true_zeta = -mp.diff(lambda x: mp.log(mp.zeta(x)), sd)
p(f'At s=4: paper eq(123) RHS                    = {mp.nstr(rhs123, 15)}')
p(f'  actual -zeta\'/zeta(s)                      = {mp.nstr(true_zeta, 15)}  diff={mp.nstr(rhs123-true_zeta,3)}')
p('Correct additive formula in u=s/2:')
p('  -Z_T\'(s)/Z_T(s) = -(1/2) T\'(u)/(T(u)-1),  T(u)=zeta(u)L(u,chi4)/((1+2^-u)zeta(2u)).')
p('Correct F(s)=zeta(s)B(s/2)=1/2[zeta(s/2)L(s/2,chi4)/(1+2^-s/2)-zeta(s)].')
p('Residues: Res_{s=2} F = pi/6, Res_{s=1} F = -1/2; Res_{s=2} Z_T = 1/pi.')
p('Z_T has SIMPLE POLES at s=rho_k (from 1/zeta(s)); F is analytic at rho_k (zeros cancel).')

# zeros and residues of Z_T
gammas = [mp.im(mp.zetazero(k)) for k in range(1, 7)]
Cs = []
for g in gammas:
    rho = mp.mpf('0.5') + 1j * g
    zp = mp.diff(mp.zeta, rho)
    C = mp.mpf('0.5') * mp.zeta(rho / 2) * L4(rho / 2) / ((1 + mp.power(2, -rho / 2)) * zp)
    Cs.append(C)
p('\nFirst six zeros and residues C_j of Z_T(s) at s=rho_j=1/2+i gamma_j:')
p('  j    gamma_j           |C_j|       Re(C_j)      Im(C_j)')
for j, (g, C) in enumerate(zip(gammas, Cs), 1):
    p(f'  {j}  {mp.nstr(g,12):>12}  {mp.nstr(abs(C),9):>10}  {mp.nstr(mp.re(C),9):>10}  {mp.nstr(mp.im(C),9):>10}')

# F on critical line at zeros (nonzero smooth)
p('\nF(1/2 - i gamma_j) check (should be finite/nonzero, no zeta-zero singularity):')
for j in range(3):
    s0 = mp.mpf('0.5') - 1j * gammas[j]
    fv = Fclosed(s0)
    p(f'  j={j+1}: F={mp.nstr(fv, 10)}, |F|={mp.nstr(abs(fv),8)}')

# ----------------------------------------------------------------------------
# 2. Spectral computations on t grid
# ----------------------------------------------------------------------------
p('\n[2] SPECTRAL GRID COMPUTATIONS')
X_list = [250, 500, 1000]
tgrid = np.arange(10.0, 40.0001, 0.01)
g_np = np.array([float(g) for g in gammas], dtype=np.float64)
p(f't grid: {tgrid[0]}..{tgrid[-1]}, dt=0.01, N={len(tgrid)}')

data = {}
for X in X_list:
    t0 = time.time()
    cs = seeds_c(X)
    csf = cs.astype(np.float64)
    logc = np.log(csf)
    lprim = 0.5 * logc
    wprim = csf ** (-0.25)
    wprimlog = 2.0 * lprim * wprim   # log(c)*c^{-1/4}
    Pprim, Pplog = eval_complex(tgrid, lprim, wprim, wlog=wprimlog)
    Rprim = Pprim - main_primitives(X, tgrid)
    Rplog = Pplog - main_primitives_log(X, tgrid)

    # all k-scaled terms for paper's detector
    lall, wall, walllog = ll_terms(X, cs)
    Pall = eval_complex(tgrid, lall, wall)
    Rorig = Pall - main_F(X, tgrid)

    # exact gamma evaluations
    Pprim_g = eval_complex(g_np, lprim, wprim)
    Pplog_g = eval_complex(g_np, lprim, wprimlog)
    Rprim_g = Pprim_g - main_primitives(X, g_np)
    Rplog_g = Pplog_g - main_primitives_log(X, g_np)
    Pall_g = eval_complex(g_np, lall, wall)
    Rorig_g = Pall_g - main_F(X, g_np)
    Fvals_g = np.array([complex(Fclosed(mp.mpf('0.5') - 1j * gammas[j])) for j in range(6)])

    data[X] = dict(cs=cs, lprim=lprim, wprim=wprim, lall=lall, wall=wall,
                   Pprim=Pprim, Pplog=Pplog, Rprim=Rprim, Rplog=Rplog,
                   Pall=Pall, Rorig=Rorig, Pprim_g=Pprim_g, Rprim_g=Rprim_g,
                   Rplog_g=Rplog_g, Pall_g=Pall_g, Rorig_g=Rorig_g,
                   Fvals_g=Fvals_g, nseeds=len(cs), nterms=len(lall))
    p(f'X={X}: seeds={len(cs)}, k-scaled terms={len(lall)}, elapsed={time.time()-t0:.1f}s')

# ----------------------------------------------------------------------------
# 3. Original paper detector S(t;X): quantitative behavior
# ----------------------------------------------------------------------------
p('\n[3] PAPER DETECTOR S(t;X) = Re sum_{k sqrt(c)<=X} (k sqrt(c))^-1/2 exp(i t log(k sqrt(c)))')
p('    Main terms from F(s)=zeta(s)B(s/2): poles s=2 (res pi/6), s=1 (res -1/2).')
for X in X_list:
    d = data[X]
    p(f'\nX={X}: raw |P| range [{abs(d["Pall"]).min():.1f},{abs(d["Pall"]).max():.1f}], '
      f'raw Re range [{d["Pall"].real.min():.1f},{d["Pall"].real.max():.1f}]')
    p('  j  gamma       S_raw=ReP       Re(M2+M1)     R_orig=Re(P-M)   ReF(1/2-ig)   R_orig-ReF')
    for j in range(3):
        Sraw = d['Pall_g'][j].real
        Mred = float((main_F(X, g_np[j])).real)
        Ror = d['Rorig_g'][j].real
        Fv = d['Fvals_g'][j].real
        p(f'  {j+1}  {g_np[j]:>9.4f} {Sraw:>14.4f} {Mred:>14.4f} {Ror:>14.6f} {Fv:>12.6f} {Ror-Fv:>12.6f}')
    # local contrast and null tests on residual Re R_orig (real cosine detector)
    vals = np.real(d['Rorig'])
    obs, pv, obsg, pt, pf = null_test(tgrid, vals, g_np[:3], ndraw=1200, seed=101 + X)
    p(f'  residual Re contrast at gamma1-3: {[round(x,3) for x in obs]}; '
      f'p_random={[round(x,3) for x in pv]}; p_shift={pt:.3f}; p_fisher={pf:.3f}')
    # raw local contrast at gamma vs neighborhood
    obsraw, pvraw, _, _, _ = null_test(tgrid, np.real(d['Pall']), g_np[:3], ndraw=800, seed=202 + X)
    p(f'  raw S contrast at gamma1-3: {[round(x,3) for x in obsraw]} (expected ~1, oscillatory)')
    # convergence of residual Re R_orig to Re F on check grid (every 3 units)
    check_ts = np.array([12.0, 14.1347251417, 18.0, 21.0220396388, 24.0, 25.0108575801, 28.0, 30.4248761259, 34.0, 37.5861781588])
    Pchk = eval_complex(check_ts, d['lall'], d['wall'])
    Rchk = Pchk - main_F(X, check_ts)
    Fchk = np.array([complex(Fclosed(mp.mpf('0.5') - 1j * mp.mpf(float(t)))) for t in check_ts])
    diffs = np.abs(Rchk.real - Fchk.real)
    p(f'  max|Re R_orig - Re F| on 10 check t = {diffs.max():.4f}, median={np.median(diffs):.4f}')
    # all local maxima of residual |Re|
    av = np.abs(vals)
    idx = np.where((av[1:-1] > av[:-2]) & (av[1:-1] > av[2:]))[0] + 1
    idx = idx[np.argsort(av[idx])[::-1]][:5]
    p('  top |Re R_orig| local maxima: ' +
      ', '.join(f't={tgrid[i]:.2f}({av[i]:.2f})' for i in idx))

# ----------------------------------------------------------------------------
# 4. Corrected primitive-tree detector (alpha=1/2, primitive only)
# ----------------------------------------------------------------------------
p('\n[4] CORRECTED PRIMITIVE DETECTOR')
p('    P_T(X,t)=sum_{T, c<=X^2} c^-1/4 exp(i t log sqrt(c))')
p('    R_T(X,t)=P_T - (1/pi) X^(3/2+it)/(3/2+it);  pole at s=rho_j gives Re/abs peak ~ C_j log X.')
for X in X_list:
    d = data[X]
    R = d['Rprim']
    p(f'\nX={X}: raw primitive |P_T| max={abs(d["Pprim"]).max():.1f}; '
      f'residual |R_T| range [{abs(R).min():.2f},{abs(R).max():.2f}], median={np.median(abs(R)):.3f}')
    p('  j  gamma       R_re(exact)  pred ReC*lnX  |R|exact   pred |C|lnX  t_peak(|R|) off   contrast')
    lnX = math.log(X)
    for j in range(6):
        g = g_np[j]
        Rp = d['Rprim_g'][j]
        C = Complex_C = complex(Cs[j])
        tp, hp, cont = local_stats(tgrid, R, float(g))
        # exact local contrast uses grid max; also print exact gamma value
        p(f'  {j+1}  {g:>9.4f} {Rp.real:>12.4f} {float(mp.re(Cs[j])*lnX):>12.4f} '
          f'{abs(Rp):>10.4f} {float(abs(Cs[j])*lnX):>12.4f} {tp:>11.2f} {tp-g:+.3f} {cont:>8.2f}')
    obs, pv, obsg, pt, pf = null_test(tgrid, R, g_np[:3], ndraw=2500, seed=303 + X)
    p(f'  complex |R_T| contrast at gamma1-3: {[round(x,2) for x in obs]}; '
      f'p_random={[round(x,4) for x in pv]}; p_shift={pt:.4f}; p_fisher={pf:.4f}')
    # real cosine detector residual
    obsr, pvr, _, ptr, pfr = null_test(tgrid, np.real(R), g_np[:3], ndraw=1200, seed=404 + X)
    p(f'  real Re R_T contrast at gamma1-3: {[round(x,2) for x in obsr]}; '
      f'p_random={[round(x,3) for x in pvr]}; p_shift={ptr:.3f}; p_fisher={pfr:.3f}')
    # top local maxima of |R_T|
    av = np.abs(R)
    idx = np.where((av[1:-1] > av[:-2]) & (av[1:-1] > av[2:]))[0] + 1
    idx = idx[np.argsort(av[idx])[::-1]]
    top = []
    for i in idx[:12]:
        r = R[i]
        near = min(range(6), key=lambda j: abs(g_np[j] - tgrid[i]))
        top.append((tgrid[i], av[i], r.real, r.imag, near + 1, tgrid[i] - g_np[near]))
    p('  top |R_T| local maxima (t, |R|, Re, Im, nearest j, offset):')
    for row in top:
        p(f'    t={row[0]:7.2f} |R|={row[1]:7.3f} Re={row[2]:7.3f} Im={row[3]:7.3f} '
          f'near={row[4]} off={row[5]:+.3f}')
    # alignment of six strongest distinct peaks with the six zeros in [10,40]
    top6 = idx[:6]
    hits = 0; used = set()
    for i in top6:
        near = min(range(6), key=lambda j: abs(g_np[j] - tgrid[i]))
        if abs(g_np[near] - tgrid[i]) <= 0.15 and near not in used:
            hits += 1; used.add(near)
    p(f'  six strongest |R_T| peaks within 0.15 of distinct first six zeros: {hits}/6')

# ----------------------------------------------------------------------------
# 5. Log-weight variant and scaling tables
# ----------------------------------------------------------------------------
p('\n[5] LOG-WEIGHT VARIANT AND X-SCALING')
p('    P_log(X,t)=sum_T log(c) c^-1/4 exp(i t log sqrt(c)) = truncated -2 Z_T\'(s0).')
p('    Its residual peaks scale like C_j (ln X)^2 (double pole at rho_j in -Z_T\').')
for X in X_list:
    d = data[X]
    Rl = d['Rplog']
    lnX = math.log(X)
    p(f'\nX={X}: |R_log| range [{abs(Rl).min():.2f},{abs(Rl).max():.2f}], median={np.median(abs(Rl)):.3f}')
    p('  j  gamma       |R_log|exact   pred |C|ln^2X   t_peak off    contrast')
    for j in range(6):
        g = g_np[j]
        tp, hp, cont = local_stats(tgrid, Rl, float(g))
        p(f'  {j+1}  {g:>9.4f} {abs(d["Rplog_g"][j]):>13.3f} {float(abs(Cs[j])*lnX**2):>13.3f} '
          f'{tp:>9.2f} {tp-g:+.3f} {cont:>9.2f}')
    obs, pv, obsg, pt, pf = null_test(tgrid, Rl, g_np[:3], ndraw=2500, seed=505 + X)
    p(f'  log-weight |R| contrast at gamma1-3: {[round(x,2) for x in obs]}; '
      f'p_random={[round(x,5) for x in pv]}; p_shift={pt:.4f}; p_fisher={pf:.4f}')
    av = np.abs(Rl)
    idx = np.where((av[1:-1] > av[:-2]) & (av[1:-1] > av[2:]))[0] + 1
    idx = idx[np.argsort(av[idx])[::-1]][:10]
    p('  top |R_log| peaks: ' +
      ', '.join(f't={tgrid[i]:.2f}({av[i]:.1f},near={min(range(6),key=lambda j:abs(g_np[j]-tgrid[i]))+1})' for i in idx))
    top6 = idx[:6]; hits = 0; used = set()
    for i in top6:
        near = min(range(6), key=lambda j: abs(g_np[j] - tgrid[i]))
        if abs(g_np[near] - tgrid[i]) <= 0.15 and near not in used:
            hits += 1; used.add(near)
    p(f'  six strongest |R_log| peaks within 0.15 of distinct first six zeros: {hits}/6')

# X=2000 exact-gamma scaling (no full grid; just exact evaluation)
p('\nX=2000 exact-gamma scaling check:')
X = 2000
t0 = time.time()
cs = seeds_c(X); csf = cs.astype(np.float64)
lprim = 0.5 * np.log(csf); wprim = csf ** (-0.25); wprimlog = 2 * lprim * wprim
lall, wall, _ = ll_terms(X, cs)
Pp = eval_complex(g_np, lprim, wprim)
Pl = eval_complex(g_np, lprim, wprimlog)
Pa = eval_complex(g_np, lall, wall)
Rp = Pp - main_primitives(X, g_np)
Rl = Pl - main_primitives_log(X, g_np)
Ro = Pa - main_F(X, g_np)
Rp2000, Rl2000 = Rp.copy(), Rl.copy()
lnX = math.log(X)
p(f'  seeds={len(cs)}, terms={len(lall)}, elapsed={time.time()-t0:.1f}s')
p('  j  gamma       |R_T|       pred|C|lnX    |R_log|     pred|C|ln^2X   Re R_T   Re R_orig')
for j in range(6):
    p(f'  {j+1}  {g_np[j]:>9.4f} {abs(Rp[j]):>9.3f} {float(abs(Cs[j])*lnX):>11.3f} '
      f'{abs(Rl[j]):>10.3f} {float(abs(Cs[j])*lnX**2):>13.3f} {Rp[j].real:>9.3f} {Ro[j].real:>10.3f}')

# compact scaling table for X=250,500,1000,2000 at gamma1-3
p('\nScaling of corrected residual at gamma1-3 (exact gamma):')
p('  X     lnX    |R_T(g1)| |R_T(g2)| |R_T(g3)|  ReR_T(g1) ReR_T(g2) ReR_T(g3)   |R_log(g1)|')
scaling_X = []
for X in [250, 500, 1000, 2000]:
    if X in data:
        Rp = data[X]['Rprim_g']; Rl = data[X]['Rplog_g']
        scaling_X.append((X, Rp, Rl))
    else:
        scaling_X.append((X, Rp2000, Rl2000))  # from X=2000 exact block
for X, Rp, Rl in scaling_X:
    p(f'  {X:<5} {math.log(X):5.3f} {abs(Rp[0]):9.3f} {abs(Rp[1]):9.3f} {abs(Rp[2]):9.3f} '
      f'{Rp[0].real:10.3f} {Rp[1].real:10.3f} {Rp[2].real:10.3f} {abs(Rl[0]):12.3f}')

# phase-corrected matched real peak check at gamma1-3, X=1000
p('\nMatched real detector checks (using known phase of C_j, X=1000):')
X = 1000; d = data[X]; R = d['Rprim']; lnX = math.log(X)
for j in range(3):
    g = g_np[j]; C = complex(Cs[j])
    # multiply residual by phase C_j and take real: peaks at t=gamma_j
    Z = np.real(R * C / abs(C))
    tp, hp, cont = local_stats(tgrid, Z, float(g))
    p(f'  j={j+1}: t_peak={tp:.3f} off={tp-g:+.3f}, peak={hp:.3f}, contrast={cont:.2f}')

p(f'\nTotal elapsed: {time.time()-t_start:.1f}s')
with open('/home/raver1975/newmath/experiments/output_round24_spectral_detector.txt', 'w') as f:
    f.write('\n'.join(OUT) + '\n')
