#!/usr/bin/env python3
"""
Round 24 -- critical identity audit + honest ML/GUE feasibility experiment.

Writes only under ~/newmath/experiments (output_round24_ml_assessment.txt).
Read-only ~/lean is never touched.

Parts:
  A. Exact identity checks (lattice/primitive/tree/all-triples/alpha=1/2,
     paper formulas vs corrected formulas, log-derivative and detector probe).
  B. Primitive Berggren tree features vs first 100 Riemann zero gaps:
       - univariate correlations (permutation max-statistic)
       - 5-fold ridge / random-forest CV prediction vs target-permutation null
       - cross-correlation over lags vs cyclic-shift null
     and a spectral null test of local tree-feature sequences at gamma_j/2 and
     gamma_j/4 (no neural nets / no claim of trained model beyond these simple
     regressors).
"""
import math, time, json, sys
import numpy as np
import mpmath as mp
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

mp.mp.dps = 30
rng = np.random.default_rng(20261231)
t_start = time.time()
def P(*a): print(*a, flush=True)

CHI4 = [0, 1, 0, -1]
def Lchi(s): return mp.dirichlet(s, CHI4)

# ------------------------------------------------------------------ Part A
A_MATS = [((1,-2,2),(2,-1,2),(2,-2,3)),
          ((1,2,2),(2,1,2),(2,2,3)),
          ((-1,2,2),(-2,1,2),(-2,2,3))]
LETTERS = 'ABC'

def matvec(M, v):
    return (M[0][0]*v[0]+M[0][1]*v[1]+M[0][2]*v[2],
            M[1][0]*v[0]+M[1][1]*v[1]+M[1][2]*v[2],
            M[2][0]*v[0]+M[2][1]*v[1]+M[2][2]*v[2])

def gen_tree(Cmax=None, Dmax=None, with_words=True):
    """BFS/DFS over Berggren tree; root (3,4,5) depth 0."""
    root = (3, 4, 5, 0, '')
    stack = [root]
    out = []
    while stack:
        a, b, c, d, w = stack.pop()
        out.append((a, b, c, d, w))
        if Dmax is not None and d >= Dmax:
            continue
        for k, M in enumerate(A_MATS):
            na, nb, nc = matvec(M, (a, b, c))
            if Cmax is not None and nc > Cmax:
                continue
            stack.append((na, nb, nc, d+1, w + LETTERS[k] if with_words else ''))
    out.sort(key=lambda x: (x[2], x[4]))  # by hypotenuse, word tiebreak
    return out

def ZT(w):
    """Correct unscaled primitive Berggren tree zeta: sum_T c^{-w}."""
    return mp.mpf('0.5') * (mp.zeta(w) * Lchi(w) /
            ((1 + mp.power(2, -w)) * mp.zeta(2*w)) - 1)

def ZT_alpha_half(s):
    """Correct alpha=1/2 series sum_T c^{-s/2} = ZT(s/2)."""
    return ZT(mp.mpf(s)/2)

def Z_prim_lattice_scaled(s):
    """Correct primitive Gaussian lattice sum sum_{gcd(m,n)=1}(m^2+n^2)^{-s/2}."""
    return 4 * mp.zeta(mp.mpf(s)/2) * Lchi(mp.mpf(s)/2) / mp.zeta(s)

def Z_all_lattice_scaled(s):
    return 4 * mp.zeta(mp.mpf(s)/2) * Lchi(mp.mpf(s)/2)

def section_A():
    P('='*78)
    P('PART A. Exact identity checks (mpmath 30 dps; direct sums finite cutoff)')
    P('='*78)

    # A1. all / primitive lattice sums at s=4 (exponent s/2=2 on norm)
    s = 4
    M = 350
    direct_all = mp.mpf(0); direct_prim = mp.mpf(0)
    for m in range(-M, M+1):
        for n in range(-M, M+1):
            if m == 0 and n == 0: continue
            N = m*m + n*n
            term = mp.power(N, -mp.mpf(s)/2)
            direct_all += term
            if math.gcd(abs(m), abs(n)) == 1:
                direct_prim += term
    true_all = Z_all_lattice_scaled(s)
    true_prim = Z_prim_lattice_scaled(s)
    paper_all = 4 * mp.zeta(s) * Lchi(s)            # paper eq (63)
    paper_prim = 4 * Lchi(s)                        # paper Thm 3.1
    P('\nA1. Lattice sums at s=%d, |m|,|n|<=%d (s/2=2 on norm):' % (s, M))
    P('  direct all      = %s' % mp.nstr(direct_all, 14))
    P('  correct all     = 4 zeta(s/2)L(s/2) = %s  (diff %s)' %
      (mp.nstr(true_all, 14), mp.nstr(direct_all-true_all, 3)))
    P('  paper all       = 4 zeta(s)L(s)     = %s  (diff %s)' %
      (mp.nstr(paper_all, 14), mp.nstr(direct_all-paper_all, 3)))
    P('  direct prim     = %s' % mp.nstr(direct_prim, 14))
    P('  correct prim    = 4 zeta(s/2)L(s/2)/zeta(s) = %s  (diff %s)' %
      (mp.nstr(true_prim, 14), mp.nstr(direct_prim-true_prim, 3)))
    P('  paper prim      = 4 L(s) = %s  (diff %s)' %
      (mp.nstr(paper_prim, 14), mp.nstr(direct_prim-paper_prim, 3)))
    P('  ratio correct prim/all = zeta(s) = %s ; paper claims L(s)=%s' %
      (mp.nstr(mp.zeta(s), 10), mp.nstr(Lchi(s), 10)))

    # A2. Tree closed form and scaled alpha=1/2
    Cmax = 200000
    nodes = gen_tree(Cmax=Cmax, with_words=False)
    P('\nA2. Berggren tree nodes with c<=%d: %d (asymptotic c/(2pi)=%.1f)' %
      (Cmax, len(nodes), Cmax/(2*math.pi)))
    try:
        ev = [np.max(np.abs(np.linalg.eigvals(np.array(M, dtype=float)))) for M in A_MATS]
        P('  matrix spectral radii A,B,C = %.6f, %.6f, %.6f (A,C parabolic, B hyperbolic)' %
          tuple(ev))
        P('  (external guess "all three rho>1" is false: A,C have rho=1 and polynomial branch growth)')
        for nm, idx in [('A',0),('C',2)]:
            v=(3,4,5); cs=[5]
            for _ in range(5):
                v=matvec(A_MATS[idx], v); cs.append(v[2])
            P('  %s-only branch c(n), n=0..5: %s (quadratic polynomial growth)' % (nm, cs))
    except Exception as e:
        P('  spectral radius check failed:', e)
    for w in [3, 4, 5]:
        direct = sum(mp.power(c, -w) for a,b,c,d,_ in nodes)
        true = ZT(w)
        P('  unscaled w=%d: direct=%s  correct=%s  diff=%s' %
          (w, mp.nstr(direct,15), mp.nstr(true,15), mp.nstr(direct-true,3)))
    P('\n  alpha=1/2 series at s=4,5 (height sqrt(c)):')
    for s in [4, 5]:
        direct = sum(mp.power(c, -mp.mpf(s)/2) for a,b,c,d,_ in nodes)
        true = ZT_alpha_half(s)
        paper = 2 / (1 + mp.power(2, -mp.mpf(s)/2)) * Lchi(s)
        P('    s=%d direct=%s  correct=%s  diff=%s | paper=%s  diff=%s' %
          (s, mp.nstr(direct,14), mp.nstr(true,14), mp.nstr(direct-true,3),
           mp.nstr(paper,12), mp.nstr(direct-paper,4)))
    # paper Table row 1 printed formula
    s = 4
    paper_row1 = 2/(1+mp.power(2,-s))*Lchi(2*s)/mp.zeta(2*s)
    direct_unscaled = sum(mp.power(c, -s) for a,b,c,d,_ in nodes)
    P('\n  paper Table row-1 formula at s=4: %s vs direct %s (diff %s)' %
      (mp.nstr(paper_row1,12), mp.nstr(direct_unscaled,12),
       mp.nstr(direct_unscaled-paper_row1,4)))

    # A3. All integer Pythagorean triples T_all = k*(primitive triple)
    s = 4
    cs = [c for a,b,c,d,_ in nodes]
    direct_T = sum(mp.power(c, -mp.mpf(s)/2) for c in cs)
    num = mp.mpf(0)
    for c in cs:
        K = Cmax // c
        for k in range(1, K+1):
            num += mp.power(k*c, -mp.mpf(s)/2)
    ratio = num / direct_T
    P('\nA3. All-triples alpha=1/2 truncated at C<=%d, s=%d:' % (Cmax, s))
    P('  direct truncated ratio Z_Tall/Z_T = %s' % mp.nstr(ratio, 10))
    P('  zeta(s/2)=zeta(2) = %s   | zeta(s)=zeta(4)=%s' %
      (mp.nstr(mp.zeta(mp.mpf(s)/2), 10), mp.nstr(mp.zeta(s), 10)))
    P('  (paper eq (87) claims ratio zeta(s); actual all-triples ratio is zeta(s/2))')
    P('  square-scaled subset (k^2 c) gives zeta(s): truncated direct check at s=4:')
    num2 = mp.mpf(0)
    for c in cs:
        K = math.isqrt(Cmax // c)
        for k in range(1, K+1):
            num2 += mp.power(k*k*c, -mp.mpf(s)/2)
    P('  square-scaled/Z_T = %s (zeta(4)=%s)' %
      (mp.nstr(num2/direct_T, 8), mp.nstr(mp.zeta(s), 8)))

    # A4. logarithmic derivative claim check at s=3
    s = mp.mpf(3)
    lhs = -mp.diff(mp.zeta, s)/mp.zeta(s)
    Zall = lambda z: 4*mp.zeta(z/2)*Lchi(z/2)
    # paper RHS: -Zall'/Zall + ZT'/ZT - 2^{-s/2}ln2/[2(1+2^{-s/2})]
    dlog_all = mp.diff(lambda z: mp.log(Zall(z)), s)
    dlog_T = mp.diff(lambda z: mp.log(ZT(z)), s)
    paper_rhs = -dlog_all + dlog_T - (mp.power(2,-s/2)*mp.log(2))/(2*(1+mp.power(2,-s/2)))
    P('\nA4. Log-derivative isolation at s=3:')
    P('  -zeta\'/zeta = %s' % mp.nstr(lhs, 12))
    P('  paper RHS    = %s  (diff %s)' % (mp.nstr(paper_rhs, 12), mp.nstr(lhs-paper_rhs, 4)))
    # note Zall derivative in paper uses Z_Zi(s)=4z(s)L(s) wrongly vs true 4z(s/2)L(s/2)
    # true isolation would involve Q-1 in denominator, not just log derivative.

    # A5. detector probe S(t;X)
    X = 150.0
    max_c = int(X*X)
    sub = gen_tree(Cmax=max_c, with_words=False)
    logs = []; ws = []
    for a,b,c,d,_ in sub:
        k = 1
        while k*math.sqrt(c) <= X + 1e-12:
            r = k*math.sqrt(c)
            logs.append(math.log(r)); ws.append(1.0/math.sqrt(r))
            k += 1
    logs = np.array(logs); ws = np.array(ws)
    tg = np.linspace(5.0, 40.0, 2400)
    # evaluate in chunks
    Svals = np.empty_like(tg)
    for i in range(0, len(tg), 200):
        tt = tg[i:i+200][:,None]
        Svals[i:i+200] = (np.cos(tt*logs[None,:]) @ ws)
    P('\nA5. Paper detector S(t;X=%.0f), %d terms, t-grid [5,40] N=%d:' %
      (X, len(logs), len(tg)))
    zeros = [float(mp.im(8*mp.zetazero(j))) for j in range(1,6)]  # placeholder? replace below
    zeros = [float(mp.zetazero(j).imag) for j in range(1,6)]
    for j, gam in enumerate(zeros, 1):
        v = float(np.cos(gam*logs) @ ws)
        rank = float(np.mean(np.abs(Svals) >= abs(v)))
        # local prominence +-0.5 around gam compared to global max
        near = np.abs(tg - gam) <= 0.5
        P('  gamma_%d=%.4f |S|=%.4f  grid rank fraction=%.3f  local/global max=%.3f' %
          (j, gam, abs(v), rank, np.max(np.abs(Svals[near]))/np.max(np.abs(Svals))))
    P('  global max |S| %.3f at t=%.3f; median |S| %.3f' %
      (np.max(np.abs(Svals)), tg[np.argmax(np.abs(Svals))], np.median(np.abs(Svals))))

# ------------------------------------------------------------------ Part B
FEATURE_NAMES = ['depth','log_c','a_over_c','b_over_c','a_over_b','n_over_m',
                 'frac_A','frac_B','frac_C','switches','last_A','last_B','last_C',
                 'c_mod8','c_mod3','c_mod5','c_mod7','c_mod16']

def node_features(a, b, c, d, w):
    # identify odd/even legs; recover Euclid m,n
    if a % 2 == 1:
        o, e = a, b
    else:
        o, e = b, a
    m = math.isqrt((c + o)//2)
    n = math.isqrt((c - o)//2)
    # sanity fallback
    if m*m != (c+o)//2 or n*n != (c-o)//2:
        m = max(m,1); n = min(n,m-1)
    if d == 0:
        fa = fb = fc = 0.0; sw = 0.0; la = lb = lc = 0.0
    else:
        ca = w.count('A'); cb = w.count('B'); cc = w.count('C')
        fa, fb, fc = ca/d, cb/d, cc/d
        sw = sum(1 for i in range(len(w)-1) if w[i] != w[i+1]) / max(1, len(w)-1)
        last = w[-1]
        la, lb, lc = (1.0 if last=='A' else 0.0,
                      1.0 if last=='B' else 0.0,
                      1.0 if last=='C' else 0.0)
    return [d, math.log(c), a/c, b/c, a/b if b else 0.0, n/m,
            fa, fb, fc, sw, la, lb, lc,
            (c % 8)/8.0, (c % 3)/3.0, (c % 5)/5.0, (c % 7)/7.0, (c % 16)/16.0]

def section_B():
    P('\n' + '='*78)
    P('PART B. ML/GUE feasibility and local-statistics null tests')
    P('='*78)
    Cmax = 1000000
    t0 = time.time()
    nodes = gen_tree(Cmax=Cmax, with_words=True)
    P('Generated %d primitive Berggren nodes with c<=%d in %.2fs' %
      (len(nodes), Cmax, time.time()-t0))
    # limit? use all 159k
    feats = np.array([node_features(*nd) for nd in nodes], dtype=float)
    X = feats
    logc = X[:, FEATURE_NAMES.index('log_c')]
    cvals = np.array([nd[2] for nd in nodes], dtype=float)
    depths = X[:, FEATURE_NAMES.index('depth')]
    P('Depth range %d..%d; log c range %.2f..%.2f; feature dim %d' %
      (int(depths.min()), int(depths.max()), logc.min(), logc.max(), X.shape[1]))
    P('Feature names: ' + ', '.join(FEATURE_NAMES))

    # zero gaps: first 101 zeros -> 100 normalized gaps
    t0 = time.time()
    tz = np.array([float(mp.zetazero(j).imag) for j in range(1, 102)])
    gaps_raw = np.diff(tz)
    mid = 0.5*(tz[:-1] + tz[1:])
    # unfold by N'(T), N(T)~T/(2pi)(log(T/2pi)-1)+7/8
    dens = np.log(mid/(2*math.pi))/(2*math.pi)
    g = gaps_raw * dens
    P('\nFirst 100 Riemann zeros (mpmath in %.2fs): normalized gap mean %.4f, var %.4f, min %.4f' %
      (time.time()-t0, g.mean(), g.var(ddof=1), g.min()))
    # KS vs GUE Wigner surmise and Poisson
    gue_cdf = lambda s: stats.norm.cdf(0)  # placeholder replaced below
    from scipy.special import erf
    def gue_cdf_fn(s):
        s = np.asarray(s, float)
        return erf(2*s/math.sqrt(math.pi)) - (4*s/math.pi)*np.exp(-4*s*s/math.pi)
    ks_gue = stats.kstest(g, gue_cdf_fn)
    ks_pois = stats.kstest(g, lambda s: 1-np.exp(-np.asarray(s)))
    P('  KS vs GUE Wigner surmise: D=%.3f p=%.3f | KS vs Poisson D=%.3f p=%.2g' %
      (ks_gue.statistic, ks_gue.pvalue, ks_pois.statistic, ks_pois.pvalue))
    mid50 = 0.5*(tz[:50]+tz[1:51])
    g50 = np.diff(tz[:51]) * np.log(mid50/(2*math.pi))/(2*math.pi)
    P('  First 50 zeros normalized gap var = %.4f (compare round18 0.112)' %
      np.var(g50, ddof=1))
    P('  First 10 normalized gaps: ' + ' '.join('%.3f'%x for x in g[:10]))

    # B1. binned tree features (100 bins by log c quantile) vs zero gaps
    M = len(g)
    order = np.argsort(logc, kind='stable')
    bins = np.array_split(order, M)
    Xb = np.array([[X[idx, j].mean() for j in range(X.shape[1])] for idx in bins])
    # feature std across bins
    Xb_std = Xb.std(axis=0); keep = Xb_std > 1e-14
    Xbs = Xb[:, keep]
    names_keep = [FEATURE_NAMES[j] for j in range(X.shape[1]) if keep[j]]
    P('\nB1. Tree features binned into %d equal-count log-c bins; kept %d variable features' %
      (M, len(names_keep)))
    # univariate Pearson/Spearman and permutation max-stat
    r_pear = np.array([abs(stats.pearsonr(Xbs[:,j], g)[0]) for j in range(Xbs.shape[1])])
    r_spear = np.array([abs(stats.spearmanr(Xbs[:,j], g)[0]) for j in range(Xbs.shape[1])])
    nperm = 5000
    max_null_p = np.empty(nperm); max_null_s = np.empty(nperm)
    Xz = (Xbs - Xbs.mean(axis=0))/np.where(Xbs.std(axis=0)>0, Xbs.std(axis=0), 1)
    RX = np.column_stack([stats.rankdata(Xbs[:,j]) for j in range(Xbs.shape[1])])
    RXz = (RX - RX.mean(axis=0))/np.where(RX.std(axis=0)>0, RX.std(axis=0), 1)
    for b in range(nperm):
        gp = rng.permutation(g)
        gpz = (gp-gp.mean())/gp.std()
        max_null_p[b] = np.abs(Xz.T @ gpz / M).max()
        rg = stats.rankdata(gp)
        rgz = (rg-rg.mean())/rg.std()
        max_null_s[b] = np.abs(RXz.T @ rgz / M).max()
    P('  max |Pearson r| over %d features: obs %.3f (%s), FWER permutation p=%.3f' %
      (len(names_keep), r_pear.max(), names_keep[int(np.argmax(r_pear))],
       (1+np.sum(max_null_p >= r_pear.max()))/(nperm+1)))
    P('  max |Spearman r|: obs %.3f (%s), FWER permutation p=%.3f' %
      (r_spear.max(), names_keep[int(np.argmax(r_spear))],
       (1+np.sum(max_null_s >= r_spear.max()))/(nperm+1)))
    P('  individual top-5 Pearson (feature, |r|, raw p):')
    pvals = [stats.pearsonr(Xbs[:,j], g)[1] for j in range(Xbs.shape[1])]
    for j in np.argsort(-r_pear)[:5]:
        P('    %-10s %.3f (p=%.3f)' % (names_keep[j], r_pear[j], pvals[j]))

    # B2. CV prediction target permutation tests (ridge and random forest)
    P('\nB2. 5-fold CV prediction of zero gaps from 100 tree-bin features')
    kf = list(KFold(n_splits=5, shuffle=True, random_state=7).split(Xbs))
    def cv_score(model_fn, Xin, yin):
        pred = np.empty_like(yin, dtype=float)
        for tr, te in kf:
            mod = model_fn()
            mod.fit(Xin[tr], yin[tr])
            pred[te] = mod.predict(Xin[te])
        ss_res = np.sum((yin-pred)**2); ss_tot = np.sum((yin-yin.mean())**2)
        r2 = 1 - ss_res/ss_tot
        corr = np.corrcoef(pred, yin)[0,1]
        return r2, corr, pred
    ridge_fn = lambda: make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3,3,25)))
    rf_fn = lambda: RandomForestRegressor(n_estimators=60, max_depth=4, random_state=3, n_jobs=-1)
    for label, mfn, nperm_cv in [('ridge', ridge_fn, 1000), ('RF', rf_fn, 100)]:
        t0=time.time()
        r2_obs, corr_obs, _ = cv_score(mfn, Xbs, g)
        null_r2 = np.empty(nperm_cv); null_corr = np.empty(nperm_cv)
        for b in range(nperm_cv):
            gp = rng.permutation(g)
            null_r2[b], null_corr[b], _ = cv_score(mfn, Xbs, gp)
        p_r2 = (1+np.sum(null_r2 >= r2_obs))/(nperm_cv+1)
        p_corr = (1+np.sum(np.abs(null_corr) >= abs(corr_obs)))/(nperm_cv+1)
        P('  %s: obs CV R2=%+.3f corr=%+.3f | perm p(R2)=%.3f p(|corr|)=%.3f | null R2 mean %+.3f sd %.3f (%.1fs)' %
          (label, r2_obs, corr_obs, p_r2, p_corr, null_r2.mean(), null_r2.std(), time.time()-t0))
    # reverse direction: predict tree feature bin means from zero gaps? quick ridge CV R2 per feature
    # skip detailed; max univariate already covers linear alignment.

    # B3. cross-correlation over lags with cyclic-shift null (window max slid around circle)
    P('\nB3. Max |cross-correlation| over feature (100 bins) vs gaps over lags -10..10;')
    P('    null = same window maximum under all cyclic shifts of the gap sequence.')
    max_lag = 10
    lags = np.arange(-max_lag, max_lag+1) % M
    # circular cross-correlation cc_j[k] = corr(X_j[n], g[n-k]) via FFT
    CC = np.zeros((Xbs.shape[1], M))
    for j in range(Xbs.shape[1]):
        xj = Xbs[:,j] - Xbs[:,j].mean()
        gj = g - g.mean()
        if xj.std()==0: continue
        cc = np.fft.irfft(np.fft.rfft(xj, n=M)*np.conj(np.fft.rfft(gj, n=M)), n=M)
        CC[j] = np.abs(cc)/(np.linalg.norm(xj)*np.linalg.norm(gj))
    # pick best feature/lag within window
    sub = CC[:, lags]
    jbest, libest = np.unravel_index(np.argmax(sub), sub.shape)
    obs_max = sub[jbest, libest]
    # For each circular shift s of g, window W+s slides; max over features and window
    maxlag_over_features = CC.max(axis=0)  # per circular lag, best feature
    null_sh = np.array([maxlag_over_features[(lags + s) % M].max() for s in range(M)])
    P('  obs max |r| = %.3f (feature %s, lag %d) | cyclic-shift null mean %.3f 95%% %.3f max %.3f; p=%.3f' %
      (obs_max, names_keep[jbest], int(lags[libest]) if lags[libest]<=M//2 else int(lags[libest]-M),
       null_sh.mean(), np.quantile(null_sh,0.95), null_sh.max(),
       np.mean(null_sh >= obs_max)))

    # B4. Scaled-zero spectral test on local feature sequences (bins in log c)
    P('\nB4. Spectral null test on log-height binned local tree features (c<=%d)' % Cmax)
    Nb = 512
    edges = np.linspace(logc.min(), logc.max(), Nb+1)
    which = np.clip(np.digitize(logc, edges)-1, 0, Nb-1)
    centers = 0.5*(edges[:-1]+edges[1:])
    seqs = {}
    # counts normalized to density per unit c (log bins), and feature means
    cnt = np.bincount(which, minlength=Nb).astype(float)
    seqs['count_density'] = cnt / np.exp(centers)
    for j, nm in enumerate(FEATURE_NAMES):
        arr = np.bincount(which, weights=X[:,j], minlength=Nb)/np.maximum(cnt,1)
        seqs[nm] = arr
    zeros7 = [float(mp.zetazero(j).imag) for j in range(1,8)]
    win = np.hanning(Nb)
    Nfft = 8192
    freqs = np.fft.rfftfreq(Nfft, d=(centers[1]-centers[0]))
    omega = 2*math.pi*freqs
    def periodogram(y):
        y = y - np.polyval(np.polyfit(centers, y, 4), centers)
        y = y * win
        F = np.fft.rfft(y, n=Nfft)
        return np.log(np.maximum(np.abs(F)**2, 1e-300))
    rng2 = np.random.default_rng(77)
    nnull_freq = 4000
    results = []
    for nm, y in seqs.items():
        logpg = periodogram(y)
        for d in [2,4]:
            fvals = np.array([gam/d for gam in zeros7])
            obs = np.interp(fvals, omega, logpg).sum()
            lo, hi = fvals.min(), fvals.max()
            ilo = np.searchsorted(omega, lo); ihi = np.searchsorted(omega, hi)
            idx = rng2.integers(ilo, max(ilo+1, ihi), size=(nnull_freq, len(fvals)))
            null = logpg[idx].sum(axis=1)
            p = (1+np.sum(null >= obs))/(nnull_freq+1)
            i1 = np.searchsorted(omega, 1.0)
            idxf = rng2.integers(i1, len(omega), size=(nnull_freq, len(fvals)))
            null_full = logpg[idxf].sum(axis=1)
            p_full = (1+np.sum(null_full >= obs))/(nnull_freq+1)
            results.append((nm, d, obs, p, p_full))
    results.sort(key=lambda r: r[3])
    P('  %d tests = %d sequences x 2 scalings (d=2,4), each over 7 zero lines; degree-4 detrend + Hann FFT;' % (len(results), len(seqs)))
    P('  p-value against 4000 random frequency sets in matching band (and full band):')
    for nm,d,obs,p,pf in results[:8]:
        P('    %-14s d=%d  sum logP=%.2f  p_band=%.4f  p_fullband=%.4f' % (nm,d,obs,p,pf))
    P('  p_band<0.05: %d / %d (expected false positives %.1f); min p=%.4f (Bonferroni threshold %.4f)' %
      (sum(1 for r in results if r[3]<0.05), len(results), 0.05*len(results),
       min(r[3] for r in results), 0.05/len(results)))

if __name__ == '__main__':
    section_A()
    section_B()
    P('\nTotal runtime %.1fs' % (time.time()-t_start))
