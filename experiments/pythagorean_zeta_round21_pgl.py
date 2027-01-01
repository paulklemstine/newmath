#!/usr/bin/env python3
"""
Round 21: PGL Bruhat--Tits rational height-zeta family, exact rank-general
residue / periodic pole lattice / log-periodic cusp-tail identity, primitive
scaled zero zeta, and ReciprocalZeroHarmonics / Selberg--Maass calibration.

All computations are read-only w.r.t. ~/lean.  Output is plain text.
"""
import json, math, os, sys
from fractions import Fraction
from functools import lru_cache

import sympy as sp
import mpmath as mp

mp.mp.dps = 50

print("=" * 78)
print("ROUND 21 PGL HEIGHT ZETA: exact rational family, residues, tails, zeros")
print("=" * 78)

q_s, w_s = sp.symbols('q w', positive=True)

# ---------------------------------------------------------------------------
# 0. Catalog definitions, implemented literally
# ---------------------------------------------------------------------------
def P_lean(d, q):
    """Pfac q n = prod_{k=1}^n (q^k - 1)."""
    if d <= 0:
        return sp.Integer(1)
    return sp.prod([q**k - 1 for k in range(1, d + 1)])


def vertex_data(d, gaps, qnum):
    """gaps = tuple length d-1 in Lean Vertex d, qnum numeric mpmath/sympy."""
    # lam_i = sum_{k>=i} gap_k, for i=0..d-1
    lam = []
    for i in range(d):
        s = 0
        for k in range(i, d - 1):
            s += gaps[k]
        lam.append(s)
    endDim = sum(max(0, lam[i] + 1 - lam[j]) for i in range(d) for j in range(d))  # Lean Nat subtraction
    blockRank = []
    for i in range(d):
        blockRank.append(sum(1 for j in range(i + 1) if lam[j] == lam[i]))
    aut = qnum**endDim
    for r in blockRank:
        aut *= (1 - qnum**(-r))
    weight = 1 / aut
    heightExp = sum((d - 1 - k) * gaps[k] for k in range(d - 1))
    return weight, heightExp, aut


def F_direct(d, qnum, w, cutoff=14):
    """Direct sum over all gap vectors 0<=g_k<=cutoff (small d test)."""
    import itertools
    tot = 0.0
    for gaps in itertools.product(range(cutoff + 1), repeat=d - 1):
        wt, he, _ = vertex_data(d, gaps, qnum)
        tot += wt * (w ** he)
    return tot


# ---------------------------------------------------------------------------
# 1. Symbolic recursion (Catalog twZMass_succ) and closed rank-general formula
# ---------------------------------------------------------------------------
print("\n[1] SYMBOLIC ROW-PEELING AND CLOSED RANK-GENERAL RATIONAL FORM")
print("    Catalog: twZMass_succ, heightZeta_rational_general, HeightZetaRankTwo")

@lru_cache(maxsize=None)
def M_tw(N, c, j):
    """M_N(c,j;w) = sum over Vertex(N+1) of w^heightExp * twWeight(q,c,j)."""
    if N == 0:
        return sp.Integer(1) / (q_s**(j + 1) - 1)
    K = 1 / (q_s**N * (q_s**(j + 1) - 1))
    t1 = M_tw(N - 1, c + 1, j + 1)
    t2 = w_s**N / (q_s**(N * (c + 1)) - w_s**N) * M_tw(N - 1, c + 1, 0)
    return sp.factor(K * (t1 + t2))


def F_closed(d):
    num = sum(w_s**i for i in range(d))
    den = (q_s**d - 1) * P_lean(d - 1, q_s) * sp.prod([q_s**k - w_s for k in range(1, d)])
    return sp.factor(num / den)


print("    check F_d(w) = N_d(w) / [(q^d-1) P_{d-1}(q) prod_{k=1}^{d-1}(q^k-w)]")
for d in range(1, 8):
    Frec = sp.factor(M_tw(d - 1, 0, 0))
    Fcl = F_closed(d)
    ok = sp.simplify(Frec - Fcl) == 0
    print(f"      d={d}: closed_form_match={ok}   denominator_w_degree={sp.degree(sp.denom(sp.together(Fcl)), w_s)}")

print("    explicit low-rank closed forms:")
for d in (2, 3, 4):
    print(f"      d={d}: F_d(w) = {F_closed(d)}")

print("    direct vertex-enumeration check at q=2, w=1 (d=2,3,4):")
for d, cut in ((2, 30), (3, 24), (4, 16)):
    val_rat = float(F_closed(d).subs({q_s: 2, w_s: 1}))
    val_dir = F_direct(d, 2.0, 1.0, cutoff=cut)
    print(f"      d={d} cutoff={cut}: rational={val_rat:.12f} direct={val_dir:.12f} diff={abs(val_rat-val_dir):.2e}")

# ---------------------------------------------------------------------------
# 2. Partial fractions and residues of Z_d(s) at s = d*k + 2 pi i m d/log q
# ---------------------------------------------------------------------------
print("\n[2] PARTIAL FRACTIONS, POLE LATTICE, AND RESIDUE FORMULA (ALL RANKS)")

def c_k_sym(d, k):
    """Residue coefficient c_k in F_d(w) = C + sum c_k/(q^k-w)."""
    num = sum(q_s**(k * i) for i in range(d))  # N_d(q^k)
    others = sp.prod([q_s**j - q_s**k for j in range(1, d) if j != k])
    return sp.factor(num / ((q_s**d - 1) * P_lean(d - 1, q_s) * others))

def Res_k_formula(d, k):
    """Residue in s at s = d*k + 2 pi i m d/log q (independent of m)."""
    Ndk = sum(q_s**(k * i) for i in range(d))
    # denominator signature simplified: (-1)^(k-1) q^{k(2d-k-3)/2} P_{k-1} P_{d-1-k}
    prod_other = (-1)**(k - 1) * q_s**(sp.Rational(k * (2 * d - k - 3), 2)) * P_lean(k - 1, q_s) * P_lean(d - 1 - k, q_s)
    return sp.factor(-d * Ndk / (sp.log(q_s) * q_s**k * (q_s**d - 1) * P_lean(d - 1, q_s) * prod_other))

def Res_k_direct(d, k):
    # from F(w) near w=q^k: F ~ c_k/(q^k-w); w-q^k ~ w'(s0)(s-s0), w'=(log q/d)q^k
    # so Res_s = - c_k / ((log q/d) q^k) = - d c_k/(log q q^k)
    return sp.factor(-d * c_k_sym(d, k) / (sp.log(q_s) * q_s**k))

for d in range(2, 7):
    ok_all = all(sp.simplify(Res_k_formula(d, k) - Res_k_direct(d, k)) == 0 for k in range(1, d))
    print(f"    d={d}: residue formula matches direct derivative for k=1..{d-1}: {ok_all}")
    # rank-2 and k=1 critical residue formula of Round 20
    R1 = Res_k_formula(d, 1)
    R1_expected = -d / (sp.log(q_s) * q_s**(d - 1) * (q_s - 1) * P_lean(d - 2, q_s) * P_lean(d - 1, q_s))
    print(f"         k=1 formula matches -d/[logq q^(d-1)(q-1)P_(d-2)P_(d-1)]: "
          f"{sp.simplify(R1 - R1_expected) == 0}")
print("    numeric residues at q=2:")
for d in range(2, 6):
    vals = [float(Res_k_formula(d, k).subs(q_s, 2)) for k in range(1, d)]
    print(f"      d={d}: Res_{{s={d}k}} = " + ", ".join(f"k={k}: {v:.8f}" for k, v in enumerate(vals, 1)))
print("    pole sets: s = d*k + 2*pi*i*m*d/log(q), k=1..d-1, m in Z")
print("    (the first pole on the real axis is s=d; later real poles at 2d,...,d(d-1))")
print("    periodicity: Z_d(s + 2*pi*i*d/log q) = Z_d(s)")
print("    zeros: N_d(w)=0 at w^d=1, w!=1  => s = 2*pi*i*n/log q with d not | n")

# ---------------------------------------------------------------------------
# 3. Exact log-periodic cusp tail
# ---------------------------------------------------------------------------
print("\n[3] EXACT LOG-PERIODIC CUSP TAIL IDENTITY")
print("    Catalog: cuspTail_asymptotic (order T^-d); here exact finite sum")

def c_k_num(d, k, q):
    """c_k at numeric q using mpmath."""
    Ndk = sum(q**(k * i) for i in range(d))
    P = lambda n: mp.fprod([q**j - 1 for j in range(1, n + 1)]) if n > 0 else mp.mpf(1)
    others = mp.fprod([q**j - q**k for j in range(1, d) if j != k])
    return Ndk / ((q**d - 1) * P(d - 1) * others)

def cusp_tail_exact(d, q, T):
    """M_d(T) = sum_{k=1}^{d-1} c_k/[q^k(q^k-1)] T^{-kd} q^{k {d log_q T}}."""
    L = mp.log(T) / mp.log(q)
    M = d * L
    frac = M - mp.floor(M)
    tot = mp.mpf(0)
    for k in range(1, d):
        ck = c_k_num(d, k, q)
        tot += ck / (q**k * (q**k - 1)) * T**(-k * d) * q**(k * frac)
    return tot

def A_coeff_from_c(d, q, N):
    """Coefficient [w^N] F_d(w), for N>=1, from partial fractions."""
    tot = mp.mpf(0)
    for k in range(1, d):
        ck = c_k_num(d, k, q)
        tot += ck * q**(-k * (N + 1))
    return tot

def cusp_tail_by_coeffs(d, q, T, Nmax=400):
    L = mp.log(T) / mp.log(q)
    M = d * L
    N0 = int(mp.floor(M)) + 1
    return mp.fsum(A_coeff_from_c(d, q, N) for N in range(N0, N0 + Nmax))

print("    verify exact formula against partial-fraction coefficient tail:")
for d in (2, 3, 4, 5):
    for q in (2, 3):
        errs = []
        for T in (1.3, 2.0, 5.0, 10.0):
            ex = cusp_tail_exact(d, q, T)
            cf = cusp_tail_by_coeffs(d, q, T, Nmax=300)
            errs.append(abs(ex - cf))
        print(f"      d={d} q={q}: max |exact - coeff_tail| over T=1.3..10 = {float(max(errs)):.2e}")

print("    rank-2 exact closed form check: M_2(T)=T^-2 q^{{2log_q T}-1}/(q-1)^3")
for q in (2, 3, 5):
    for T in (1.3, 4.7, 12.0):
        L = mp.log(T) / mp.log(q)
        frac = 2 * L - mp.floor(2 * L)
        r2 = T**(-2) * q**(frac - 1) / (q - 1)**3
        ex = cusp_tail_exact(2, q, T)
        print(f"      q={q} T={T}: diff={float(abs(r2-ex)):.2e}", end=";")
    print()

print("    leading log-periodic coefficient and sharp oscillation limits:")
for d in (2, 3, 4, 5):
    for q in (2, 3):
        # leading k=1 coefficient A = c1/[q(q-1)] = 1/[q^{d-1}(q-1)^2 P_{d-1}P_{d-2}]
        P = lambda n: mp.fprod([q**j - 1 for j in range(1, n + 1)]) if n > 0 else mp.mpf(1)
        A = 1 / (q**(d - 1) * (q - 1)**2 * P(d - 1) * P(d - 2))
        Res1 = float(Res_k_formula(d, 1).subs(q_s, q).evalf())
        avg = -Res1 / d
        avg_formula = 1 / (q**(d - 1) * (q - 1) * P(d - 1) * P(d - 2) * mp.log(q))
        # numerical integral of A*q^u over u in [0,1]
        numint = A * (q - 1) / mp.log(q)
        print(f"      d={d} q={q}: A={mp.nstr(A,10)} liminf={mp.nstr(A,8)} limsup={mp.nstr(A*q,8)} "
              f"-Res/d={mp.nstr(avg,10)} closed={mp.nstr(avg_formula,10)} int={mp.nstr(numint,10)}")

print("    Fourier coefficient check for exact periodic function (m=0,1,2; d=2,3 q=2):")
for (d, q) in ((2, 2), (3, 2)):
    for k in range(1, d):
        ck = c_k_num(d, k, q)
        for m in (0, 1, 2):
            # integral of q^{k u} e^{-2*pi*i*m*u} on [0,1]
            bm = mp.quad(lambda u: q**(k*u) * mp.e**(-2j*mp.pi*m*u), [0, 1])
            coeff_exact = ck / (q**k * (q**k - 1)) * bm
            coeff_formula = ck / (q**k * (k*mp.log(q) - 2j*mp.pi*m))
            if abs(coeff_exact - coeff_formula) > 1e-30:
                print("      WARN", d, k, m, abs(coeff_exact - coeff_formula))
    print(f"      d={d} q={q}: Fourier coefficients match c_k/[q^k(k logq - 2 pi i m)] for tested k,m")

print("    Fourier / vertical-pole-lattice representation check (symmetric m):")
print("      M_d(T) = -sum_{k=1}^{d-1} sum_m Res_k/(dk+i*tau_m) T^{-dk-i*tau_m}, tau_m=2*pi*m*d/logq")
for (d, q, T) in ((2, 2, 1.7), (3, 2, 1.7), (4, 2, 2.3)):
    exact = cusp_tail_exact(d, q, T)
    tau0 = 2 * mp.pi * d / mp.log(q)
    sm = mp.mpf(0)
    Mmax = 800
    for k in range(1, d):
        ck = c_k_num(d, k, q)
        Rk = -d * ck / (mp.log(q) * q**k)
        for m in range(-Mmax, Mmax + 1):
            s_km = mp.mpc(d * k, m * tau0)
            sm += -Rk / s_km * T**(-s_km)
    print(f"      d={d} q={q} T={T}: exact={mp.nstr(exact,14)} pole_sum(M={Mmax})={mp.nstr(sm.real,14)} diff={mp.nstr(abs(exact-sm),4)}")

# ---------------------------------------------------------------------------
# 4. Primitive rational-scale height zeta Z_d^{prim} = Z_d / zeta(d s)
# ---------------------------------------------------------------------------
print("\n[4] PRIMITIVE HEIGHT ZETA Z_prim(s)=Z_d(s)/zeta(d*s): scaled-zero poles")

def Z_d_complex(d, q, s):
    """F_d(q^{s/d}) in mpmath complex."""
    w = mp.e**(s * mp.log(q) / d)
    num = sum(w**i for i in range(d))
    P = lambda n: mp.fprod([q**j - 1 for j in range(1, n + 1)]) if n > 0 else mp.mpf(1)
    den = (q**d - 1) * P(d - 1) * mp.fprod([q**k - w for k in range(1, d)])
    return num / den

print("    nontrivial zeta zeros: Z_d(rho/d) nonzero (|w| in (1,q)); residue = Z_d(rho/d)/(d zeta'(rho))")
gammas = []
for j in range(1, 6):
    z = mp.zetazero(j)
    gammas.append(z.imag)
for dtype, q in [(2, 2), (3, 2), (4, 2), (2, 3), (3, 3)]:
    print(f"    d={dtype}, q={q}:")
    for j, gam in enumerate(gammas[:3], 1):
        rho = mp.mpc(0.5, gam) if j == 0 else mp.mpc(0.5, gam)
        s0 = rho / dtype
        w = mp.e**(s0 * mp.log(q) / dtype)
        Zd = Z_d_complex(dtype, q, s0)
        # numerical derivative of zeta at rho
        zp = mp.diff(mp.zeta, rho)
        res = Zd / (dtype * zp)
        print(f"      j={j}: gamma={mp.nstr(gam,8)} |w|={mp.nstr(abs(w),6)} Z_d(rho/d)={mp.nstr(Zd,8)} Res={mp.nstr(res,8)}")
    # trivial zero -2: s=-2/d
    s0 = mp.mpf(-2) / dtype
    Zd = Z_d_complex(dtype, q, s0)
    zpm2 = mp.diff(mp.zeta, -2)
    res_triv = Zd / (dtype * zpm2)
    print(f"      trivial s=-2/d: Z_d={mp.nstr(Zd,8)} Res={mp.nstr(res_triv,8)} nonzero={abs(Zd)>1e-20}")
    # zero at s=1/d from pole of zeta(ds): derivative of Z_prim
    # Z_d(s)/zeta(ds) ~ Z_d(1/d)*(d(s-1/d)), since zeta(ds)~1/(d(s-1/d))
    s1 = mp.mpf(1) / dtype
    Zd1 = Z_d_complex(dtype, q, s1)
    print(f"      simple zero at s=1/d: d*Z_d(1/d)={mp.nstr(dtype*Zd1,8)} (nonzero)")
    # zero on Re=0 at s=2*pi*i/log q (n=1, not divisible by d)
    s_im = mp.mpc(0, 2 * mp.pi / mp.log(q))
    Zim = Z_d_complex(dtype, q, s_im)
    print(f"      numerator zero at s=2*pi*i/logq: |Z_d|={mp.nstr(abs(Zim),4)}")

# ---------------------------------------------------------------------------
# 5. ReciprocalZeroHarmonics connections
# ---------------------------------------------------------------------------
print("\n[5] RECIPROCAL-ZERO-HARMONICS: Vieta, scaled pairs, windows, pole lattice")

# 5a. Polynomial Vieta certificates Q_d and N_d
print("  (a) exact Vieta certificates for w-pole and numerator polynomials (q=2,d=4)")
q0, d0 = 2, 4
w = sp.symbols('w')
Qd = sp.prod([q0**k - w for k in range(1, d0)])
Nd = sum(w**i for i in range(d0))
hQ = sp.simplify(-sp.diff(Qd, w).subs(w, 0) / Qd.subs(w, 0))
hN = sp.simplify(-sp.diff(Nd, w).subs(w, 0) / Nd.subs(w, 0))
sum_inv_roots_Q = sum(Fraction(1, q0**k) for k in range(1, d0))
print(f"      Q_d(0)={Qd.subs(w,0)} ; -Q'(0)/Q(0)={hQ} ; sum q^-k={sum_inv_roots_Q} match={hQ==sum_inv_roots_Q}")
print(f"      N_d(0)={Nd.subs(w,0)} ; -N'(0)/N(0)={hN} ; sum over nontrivial 4th roots = -1 match={hN==-1}")

# 5b. truncated height polynomial rational chord
print("  (b) rational truncation of F_d: P_N(w)=sum_{n<=N} A_d(n) w^n, q=2,d=3")
d0, q0 = 3, 2
# exact rational A_d(N) via partial fractions c_k rational
def ck_rat(d, k, q):
    Ndk = sum(q**(k * i) for i in range(d))
    P = lambda n: math.prod([q**j - 1 for j in range(1, n + 1)]) if n > 0 else 1
    others = math.prod([q**j - q**k for j in range(1, d) if j != k])
    return Fraction(Ndk, (q**d - 1) * P(d - 1) * others)

def A_rat(d, q, N):
    if N == 0:
        P = lambda n: math.prod([q**j - 1 for j in range(1, n + 1)]) if n > 0 else 1
        qharm = math.prod(q**k for k in range(1, d))
        return Fraction(1, (q**d - 1) * P(d - 1) * qharm)
    return sum((ck_rat(d, k, q) * Fraction(1, q**(k * (N + 1))) for k in range(1, d)), Fraction(0))

Avals = [A_rat(d0, q0, N) for N in range(5)]
print(f"      A_d(0..4) = {Avals}")
print(f"      -P_4'(0)/P_4(0) = -A_1/A_0 = {(-Avals[1]/Avals[0])} (exact rational Vieta chord)")

# 5c. scaled pair identity and windows
# 60 Riemann zero ordinates: first 20 via mpmath, 21..40 from round18 cache, 41..60 from round19 cache
def load_gammas_60():
    g = []
    # first 20 from mpmath (cache if possible)
    for j in range(1, 21):
        g.append(float(mp.zetazero(j).imag))
    for fn in ["round18_extra_cache.json", "round19_extra_cache.json"]:
        path = os.path.join(os.path.dirname(__file__), fn)
        try:
            data = json.load(open(path))
            for key in sorted(data.keys(), key=lambda z: int(z)):
                g.append(float(data[key]["gamma"]))
        except Exception as e:
            print("cache load warning", fn, e)
    return g[:60]

gammas60 = load_gammas_60()
print(f"  (c) 60 Riemann zero ordinates loaded (first={gammas60[0]:.6f}, last={gammas60[-1]:.6f})")
for d in (1, 2, 4, 6):
    pair_sum = mp.fsum(d / (mp.mpf('0.25') + gam**2) for gam in gammas60)
    # compare to d * base paired sum
    base = mp.fsum(1 / (mp.mpf('0.25') + gam**2) for gam in gammas60)
    print(f"      scale d={d}: sum_60 d/(1/4+gamma^2) = {mp.nstr(pair_sum,12)} ; ratio to base = {mp.nstr(pair_sum/base,12)}")
# window certificate (Catalog windowSum_pairedOrdinates_eq_zero_iff scaled)
gamma1 = gammas60[0]
for d in (4,):
    Tcuts = [gamma1 / d * 0.999, gamma1 / d * 1.001, gammas60[1] / d * 0.999]
    for T in Tcuts:
        included = [gam for gam in gammas60 if gam <= d * T]
        wsum = mp.fsum(d / (mp.mpf('0.25') + gam**2) for gam in included)
        lower = d / (mp.mpf('0.25') + (d * T)**2) if included else mp.mpf(0)
        print(f"      d={d} T={T:.6f}: #zeros={len(included)} windowSum={mp.nstr(wsum,10)} lower={mp.nstr(lower,8)} zero_iff={len(included)==0}")

# 5d. Maass scaled poles
r_maass = [9.53369526135303, 12.1730083247227, 13.7797513516446, 14.3585095185363,
           16.1380731679864, 16.6442592016030, 17.7385633804780, 18.1809178345328,
           19.4234814708221, 19.4847138547385]
print("  (d) Maass/Selberg poles w_j/d=(1/2+ir_j)/d: pair contribution d/(1/4+r_j^2)")
for d in (1, 2, 3, 6):
    s = mp.fsum(d / (mp.mpf('0.25') + r**2) for r in r_maass)
    base = mp.fsum(1 / (mp.mpf('0.25') + r**2) for r in r_maass)
    print(f"      d={d}: partial sum first 10 = {mp.nstr(s,12)} ; ratio to d=1 = {mp.nstr(s/base,12)}")
# window at first Maass ordinate
r1 = r_maass[0]
for d in (2, 3):
    T = r1 / d
    wsum = mp.fsum(d / (mp.mpf('0.25') + r**2) for r in r_maass if r <= d * T)
    lower = d / (mp.mpf('0.25') + (d * T)**2)
    print(f"      N_{d} window T=r1/d={T:.6f}: sum={mp.nstr(wsum,10)} lower={mp.nstr(lower,8)} positive={wsum>0}")

# 5e. vertical pole lattice coth identity and tail bound
print("  (e) exact vertical pole-lattice reciprocal identity:")
print("      sum_{m in Z} 1/(d k + 2*pi*i*m*d/log q) = (log q/(2d)) coth(k log q/2)")
for (d, q, k) in ((2, 2, 1), (3, 2, 1), (3, 2, 2), (4, 3, 2)):
    exact = mp.log(q) / (2 * d) * mp.coth(k * mp.log(q) / 2)
    tau0 = 2 * mp.pi * d / mp.log(q)
    sigma = d * k
    for Mwind in (20, 200):
        sm = mp.fsum(1 / mp.mpc(sigma, m * tau0) for m in range(-Mwind, Mwind + 1))
        if Mwind == 200:
            print(f"      d={d} q={q} k={k}: exact={mp.nstr(exact,12)} sum(M=200)={mp.nstr(sm.real,12)} imag={mp.nstr(sm.imag,4)} err={mp.nstr(abs(exact-sm),4)}")

# ---------------------------------------------------------------------------
# 6. Selberg/Mayer calibration constants from our reports
# ---------------------------------------------------------------------------
print("\n[6] SELBERG/MAASS CALIBRATION USING MAYER VALUES FROM ROUNDS 14-19")
Zs_prime_1 = mp.mpf("4.258578701325428253")
R1 = mp.zeta(2) / Zs_prime_1
Res_half = mp.mpf("-1.887604273341409523")
Zs_2_3 = mp.mpf("-5.855107855023316160")
Zs_3_5 = mp.mpf("-12.823550472283023481")
print(f"    Mayer Z_S'(1) = {mp.nstr(Zs_prime_1,16)}  =>  R1 = zeta(2)/Z_S'(1) = {mp.nstr(R1,16)}")
print(f"    Res_{{1/2}} Z_S = {mp.nstr(Res_half,16)}")
print(f"    removable N_d(1/(2d)) = -4 d Res_{{1/2}} Z_S: d=1,2,3 -> "
      + ", ".join(mp.nstr(-4*d*Res_half,10) for d in (1,2,3)))
print("    residue-to-leading-coefficient structure:")
print("      PGL tail: log-average of T^d M_d(T) = -Res_{s=d} Z_d / d")
print("      Maass positive count: main coefficient R_1 = d * Res_{s=1/d} Q_d")
for d in (2, 3, 4):
    q = 2
    Rk = float(Res_k_formula(d, 1).subs(q_s, q).evalf())
    print(f"      PGL d={d} q=2: Res_d={Rk:.10f}, -Res_d/d={-Rk/d:.10f}")
print("      Q_d=zeta(2ds)/Z_S(ds): Res_{1/d}Q_d=R1/d -> main coeff R1 (d-independent)")

# Compare log-periodic PGL Fourier coefficients with pole residues
print("    PGL Fourier coeff of T^{kd}M_k(T) at e^{2 pi i m M}: c_k/[q^k(k logq - 2 pi i m)] = -Res_k/s_{k,-m}")
print("      (checked numerically via the symmetric pole-lattice sum above)")

print("\n" + "=" * 78)
print("SUMMARY (exact formulas, for report):")
print("  F_d(w) = (1+w+...+w^{d-1}) / [(q^d-1) P_{d-1}(q) prod_{k=1}^{d-1}(q^k-w)]")
print("  poles: s=dk + 2*pi*i*m*d/log q (k=1..d-1, m in Z), all simple")
print("  Res_k = (-1)^k d N_d(q^k) / [logq q^{k(2d-k-1)/2}(q^d-1)P_{d-1}P_{k-1}P_{d-1-k}]")
print("  M_d(T) = sum_{k=1}^{d-1} c_k/[q^k(q^k-1)] T^{-kd} q^{k{d log_q T}}")
print("  Z_prim=Z_d/zeta(ds): poles at rho/d (all zeta zeros) with residues Z_d(rho/d)/(d zeta'(rho))")
print("=" * 78)
