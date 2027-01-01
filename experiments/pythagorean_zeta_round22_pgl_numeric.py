#!/usr/bin/env python3
"""
Round 22: independent exact/numerical verification of the Round-21 PGL
Bruhat--Tits height-zeta family, exact cusp tail, primitive scaled zeros,
and ReciprocalZeroHarmonics calibration.

Read-only with respect to ~/lean.  Output is plain text.
Conventions (Catalog Algebra/PGLQuotient/VertexModel.lean):
  Vertex d = Fin(d-1) -> N, gaps g; lam_i = sum_{k>=i} g_k;
  endDim = sum_{i,j} max(0, lam_i+1-lam_j);
  blockRank i = #{j<=i : lam_j=lam_i};
  vertexWeight = 1/(q^endDim * prod_i (1-q^{-blockRank i}));
  heightExp = sum_k (d-1-k) g_k;  height = q^{heightExp/d};
  Z_d(s) = sum_g vertexWeight * height^s;  F_d(w)=Z_d((d/logq)log w).
This is the GL-normalised *vertex* model (not the finite group PGL_d(F_q),
and not the PGL-normalised mass (q-1)*vertexWeight).
"""
import math, sys
from fractions import Fraction
from functools import lru_cache
import sympy as sp
import mpmath as mp

mp.mp.dps = 50
PUNCT = "-" * 78

# ---------------------------------------------------------------------------
# Catalog exact vertex model
# ---------------------------------------------------------------------------
def vertex_weight_exact(d, gaps, q):
    lam = [sum(gaps[k] for k in range(i, d - 1)) for i in range(d)]
    endDim = sum(max(0, lam[i] + 1 - lam[j]) for i in range(d) for j in range(d))
    ranks = [sum(1 for j in range(i + 1) if lam[j] == lam[i]) for i in range(d)]
    # aut = q^endDim * prod (q^r-1)/q^r = q^(endDim-sum r) prod(q^r-1)
    num = q ** sum(ranks)
    den = (q ** endDim) * math.prod(q ** r - 1 for r in ranks)
    return Fraction(num, den)

def height_exp(d, gaps):
    return sum((d - 1 - k) * gaps[k] for k in range(d - 1))

def enum_coeffs(d, q, Ncut):
    """Exact A_d(N) = sum_{heightExp=N} vertexWeight for 0<=N<=Ncut."""
    A = [Fraction(0) for _ in range(Ncut + 1)]
    wts = [d - 1 - k for k in range(d - 1)]
    gaps = [0] * (d - 1)
    def rec(k, rem, he):
        if k == d - 1:
            A[he] += vertex_weight_exact(d, gaps, q)
            return
        maxg = rem // wts[k]
        for g in range(maxg + 1):
            gaps[k] = g
            rec(k + 1, rem - g * wts[k], he + g * wts[k])
    rec(0, Ncut, 0)
    return A

def P_frac(n, q):
    val = 1
    for j in range(1, n + 1):
        val *= q ** j - 1
    return val

def c_k_exact(d, k, q):
    Ndk = sum(q ** (k * i) for i in range(d))
    others = math.prod(q ** j - q ** k for j in range(1, d) if j != k)
    return Fraction(Ndk, (q ** d - 1) * P_frac(d - 1, q) * others)

def A_partial_fraction(d, q, N):
    """[w^N]F_d(w) from c_k; exact rational for all N>=0."""
    if N == 0:
        qharm = math.prod(q ** k for k in range(1, d))
        return Fraction(1, (q ** d - 1) * P_frac(d - 1, q) * qharm)
    return sum((c_k_exact(d, k, q) * Fraction(1, q ** (k * (N + 1)))
                for k in range(1, d)), Fraction(0))

def A_taylor_closed(d, q, Nmax):
    """Exact Taylor coefficients of N_d(w)/[(q^d-1)P_{d-1}(q) prod(q^k-w)]."""
    Dc = (q ** d - 1) * P_frac(d - 1, q)
    poly = [Fraction(1)]
    for k in range(1, d):
        nxt = [Fraction(0)] * (len(poly) + 1)
        for j, a in enumerate(poly):
            nxt[j] += q ** k * a
            nxt[j + 1] -= a
        poly = nxt
    D = [Dc * a for a in poly]          # degree d-1
    D0 = D[0]
    A = []
    for n in range(Nmax + 1):
        num_n = Fraction(1) if n < d else Fraction(0)
        s = num_n
        for j in range(1, min(n, len(D) - 1) + 1):
            s -= D[j] * A[n - j]
        A.append(s / D0)
    return A

def tail_from_c(d, q, cks, Nstart):
    """Exact sum_{N>=Nstart} A_d(N) from partial fractions."""
    return sum((cks[k] * Fraction(1, q ** (k * Nstart)) / (q ** k - 1)
                for k in range(1, d)), Fraction(0))

def robust_floor(x):
    nr = mp.nint(x)
    if abs(x - nr) < mp.mpf('1e-35'):
        return int(nr)
    return int(mp.floor(x))

def tail_periodic_exact(d, q, cks, floorM):
    """Exact M_d(T) where floorM=floor(d log_q T): sum c_k/[q^k(q^k-1)] q^{-k floorM}."""
    return sum((cks[k] * Fraction(1, q ** (k * (floorM + 1)) * (q ** k - 1))
                for k in range(1, d)), Fraction(0))

def cusp_tail_mp(d, q, T):
    L = mp.log(T) / mp.log(q)
    floorM = robust_floor(d * L)
    tot = mp.mpf(0)
    for k in range(1, d):
        ck = mp.mpf(c_k_exact(d, k, q).numerator) / mp.mpf(c_k_exact(d, k, q).denominator)
        tot += ck / (q ** k * (q ** k - 1)) * mp.e ** (-k * floorM * mp.log(q))
    return tot

def Fd_mp(d, q, w):
    num = sum(w ** i for i in range(d))
    den = (q ** d - 1) * P_frac(d - 1, q)
    for k in range(1, d):
        den *= (q ** k - w)
    return num / den

def Z_d_mp(d, q, s):
    return Fd_mp(d, q, mp.e ** (s * mp.log(q) / d))

def c_k_mp(d, k, q):
    f = c_k_exact(d, k, q)
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)

print(PUNCT)
print("ROUND 22: INDEPENDENT NUMERICAL/EXACT CHECK OF PGL HEIGHT-ZETA CLAIMS")
print(PUNCT)
print("Catalog conventions implemented literally from VertexModel.lean.")
print("NOTE: finite-group |PGL_d(F_q)| is not enumerated; the height model is the")
print("      Bruhat--Tits vertex quotient, GL-normalised mass 1/|Aut|.")

# ---------------------------------------------------------------------------
# 1. Exact enumeration / coefficients / rational function / residues
# ---------------------------------------------------------------------------
print("\n[1] EXACT COEFFICIENTS FROM VERTEX ENUMERATION vs RATIONAL FORMULA [EXACT]")
NCUT = {2: 40, 3: 28, 4: 20}
COMBOS = [(d, q) for d in (2, 3, 4) for q in (2, 3, 5)]
max_mismatch = 0
for (d, q) in COMBOS:
    Ncut = NCUT[d]
    Aenum = enum_coeffs(d, q, Ncut)
    Arec = A_taylor_closed(d, q, Ncut)
    mism = sum(1 for N in range(Ncut + 1) if Aenum[N] != Arec[N])
    max_mismatch = max(max_mismatch, mism)
    F1 = Fraction(d, P_frac(d, q) * P_frac(d - 1, q))  # exact F_d(1)
    cks = {k: c_k_exact(d, k, q) for k in range(1, d)}
    total_from_enum = sum(Aenum) + tail_from_c(d, q, cks, Ncut + 1)
    ok_total = (total_from_enum == F1)
    print(f"  d={d} q={q} Ncut={Ncut}: enum==Taylor mismatches={mism}; "
          f"A0={Aenum[0]} A1={Aenum[1]} A2={Aenum[2]}")
    print(f"       F_d(1)={F1}  finite_enum+exact_tail matches F_d(1): {ok_total}")
print(f"  total coefficient mismatches across all 9 cases = {max_mismatch}")

print("\n[1b] PARTIAL FRACTIONS, RESIDUE FORMULA, POLES [ALGEBRAIC + NUMERICAL]")
q_sym, w_sym = sp.symbols('q w', positive=True)
def P_sym(n):
    return sp.prod([q_sym ** j - 1 for j in range(1, n + 1)])
def F_closed_sym(d):
    return (sum(w_sym ** i for i in range(d)) /
            ((q_sym ** d - 1) * P_sym(d - 1) *
             sp.prod([q_sym ** k - w_sym for k in range(1, d)])))
def c_k_sym(d, k):
    Ndk = sum(q_sym ** (k * i) for i in range(d))
    others = sp.prod([q_sym ** j - q_sym ** k for j in range(1, d) if j != k])
    return Ndk / ((q_sym ** d - 1) * P_sym(d - 1) * others)
def Res_formula_sym(d, k):
    # report formula: (-1)^k d N_d(q^k) /
    # [logq q^{k(2d-k-1)/2}(q^d-1)P_{d-1}P_{k-1}P_{d-1-k}]
    Ndk = sum(q_sym ** (k * i) for i in range(d))
    return ((-1) ** k * d * Ndk /
            (sp.log(q_sym) * q_sym ** sp.Rational(k * (2 * d - k - 1), 2) *
             (q_sym ** d - 1) * P_sym(d - 1) * P_sym(k - 1) * P_sym(d - 1 - k)))
for d in range(2, 7):
    res_ok = all(sp.simplify(Res_formula_sym(d, k) -
                             (-d * c_k_sym(d, k) / (sp.log(q_sym) * q_sym ** k))) == 0
                 for k in range(1, d))
    # partial fraction identity checked by cross-multiplying at sample q too
    pf_ok = True
    for q0 in (2, 3, 5):
        Fq = F_closed_sym(d).subs(q_sym, q0)
        C0 = sp.simplify(Fq - sum(c_k_sym(d, k).subs(q_sym, q0) / (q0 ** k - w_sym)
                                  for k in range(1, d))).subs(w_sym, 0)
        rhs = C0 + sum(c_k_sym(d, k).subs(q_sym, q0) / (q0 ** k - w_sym)
                       for k in range(1, d))
        if sp.simplify(Fq - rhs) != 0:
            pf_ok = False
    print(f"  d={d}: Res_k formula == -d c_k/(log q q^k) symbolically: {res_ok}; "
          f"partial-fraction decomposition q=2,3,5: {pf_ok}")

print("  numeric residues Res_{s=dk} (m-independent) at q=2,3:")
for q in (2, 3):
    for d in (2, 3, 4):
        vals = [float(Res_formula_sym(d, k).subs(q_sym, q).evalf()) for k in range(1, d)]
        print(f"    q={q} d={d}: " + ", ".join(f"k={k}:{v:.10f}" for k, v in enumerate(vals, 1)))
print("  direct pole check at s=s_{k,m}, m=0,1,2 (q=2,d=3):")
for m in (0, 1, 2):
    for k in (1, 2):
        s0 = mp.mpc(3 * k, m * 2 * mp.pi * 3 / mp.log(2))
        eps = mp.mpf('1e-20')
        # numerical derivative F(w(s)); residue via c_k formula
        ck = c_k_mp(3, k, 2)
        res_direct = -3 * ck / (mp.log(2) * 2 ** k)
        # verify w=q^k and periodicity values
        w0 = mp.e ** (s0 * mp.log(2) / 3)
    if m == 0:
        sA = mp.mpc(0.7, 1.1)
        per = 2 * mp.pi * 3 / mp.log(2)
        errper = abs(Z_d_mp(3, 2, sA + 1j * per) - Z_d_mp(3, 2, sA))
        print(f"    periodicity |Z(s+i*2pi*3/log2)-Z(s)| = {mp.nstr(errper,4)}")
        break
print(f"    |w(s_{{k,m}})-q^k| max over k=1,2 m=0,1,2: "
      f"{mp.nstr(max(abs(mp.e**(mp.mpc(3*k,m*2*mp.pi*3/mp.log(2))*mp.log(2)/3)-2**k) for k in (1,2) for m in (0,1,2)),4)}")

# ---------------------------------------------------------------------------
# 2. Exact cusp-tail identity, oscillation, Fourier pole sum
# ---------------------------------------------------------------------------
print("\n[2] EXACT LOG-PERIODIC CUSP TAIL [EXACT + NUMERICAL]")
print("  M_d(T)=sum_k c_k/[q^k(q^k-1)] q^{-k floor(d log_q T)},")
print("  equivalent to report form with T^{-kd}q^{k{d log_q T}}.")
Ttests = [1.0, None, None, 1.3, 5.0]  # entries 1,2 replaced by q, q^2
for (d, q) in COMBOS:
    Ncut = NCUT[d]
    Aenum = enum_coeffs(d, q, Ncut)
    cks = {k: c_k_exact(d, k, q) for k in range(1, d)}
    Ts = [Ttests[0], float(q), float(q ** 2), Ttests[3], Ttests[4]]
    mism = 0
    for T in Ts:
        floorM = robust_floor(d * mp.log(mp.mpf(T)) / mp.log(q))
        N0 = floorM + 1
        # direct enumerated counts for N0<=N<=Ncut, exact analytic tail after Ncut
        enum_part = sum(Aenum[N] for N in range(N0, Ncut + 1)) if N0 <= Ncut else Fraction(0)
        if N0 <= Ncut:
            M_direct = enum_part + tail_from_c(d, q, cks, Ncut + 1)
        else:
            M_direct = tail_from_c(d, q, cks, N0)
        M_closed = tail_periodic_exact(d, q, cks, floorM)
        if M_direct != M_closed:
            mism += 1
    # compare with A_partial_fraction from N0 for generic T=1.3 too
    print(f"  d={d} q={q}: exact enum+tail == periodic closed form at 5 T values "
          f"(including T=1,q,q^2,1.3,5): mismatches={mism}")
# print one explicit rational value
d,q=2,2; cks={1:c_k_exact(2,1,2)}
print(f"  example q=2,d=2: c_1={cks[1]}; M_2(1)=1/2, M_2(2)=1/4, "
      f"M_2(1.3) floor={robust_floor(2*mp.log(1.3)/mp.log(2))} value="
      f"{tail_periodic_exact(2,2,cks,robust_floor(2*mp.log(1.3)/mp.log(2)))}")

print("\n[2b] LIMINF / LIMSUP, LOG-AVERAGE, FOURIER=POLE COEFFICIENTS [NUMERICAL]")
for q in (2, 3):
    for d in (2, 3, 4):
        c1 = c_k_exact(d, 1, q)
        c1_mp = c_k_mp(d, 1, q)
        A = c1 / (q * (q - 1))
        Res1 = -d * c1_mp / (mp.log(q) * q)   # numeric with log
        avg_res = -Res1 / d
        avg_formula = mp.log(q)  # placeholder overwritten below
        P_dm1 = P_frac(d - 1, q); P_dm2 = P_frac(d - 2, q) if d >= 3 else 1
        A_mp = mp.mpf(A.numerator) / A.denominator
        avg_closed = mp.mpf(1) / (q ** (d - 1) * (q - 1) * P_dm1 * P_dm2 * mp.log(q))
        c1_mp = c_k_mp(d, 1, q)
        avg_quad = mp.quad(lambda u: A_mp * q ** u, [0, 1])
        # liminf/limsup sequences with floor n and frac=0 or frac=1-1/n^2, n=60
        n = 60
        u_hi = mp.mpf(1) - mp.mpf(1) / (n * n)
        term_lo = mp.mpf(0); term_hi = mp.mpf(0)
        for k in range(1, d):
            ck = c_k_mp(d, k, q)
            base = ck / (q ** k * (q ** k - 1)) * q ** (-k * n)
            term_lo += q ** n * base
            term_hi += q ** (n + u_hi) * base
        print(f"  q={q} d={d}: A={mp.nstr(A_mp,9)} liminf-seq={mp.nstr(term_lo,9)} "
              f"limsup-seq={mp.nstr(term_hi,9)} qA={mp.nstr(A_mp*q,9)}")
        print(f"       -Res1/d={mp.nstr(avg_res,14)} closed={mp.nstr(avg_closed,14)} "
              f"quad={mp.nstr(avg_quad,14)}")

print("\n[2c] FOURIER COEFFICIENTS AND SYMMETRIC POLE-LATTICE SUM [NUMERICAL]")
max_fourier_err = mp.mpf(0)
for (d,q) in COMBOS:
    for k in range(1, d):
        ck = c_k_mp(d, k, q)
        Rk = -d * ck / (mp.log(q) * q ** k)
        for m in range(0, 4):
            lhs = ck / (q ** k * (k * mp.log(q) - 2j * mp.pi * m))
            rhs = -Rk / mp.mpc(d * k, -2 * mp.pi * m * d / mp.log(q))
            max_fourier_err = max(max_fourier_err, abs(lhs - rhs))
print(f"  max |c_k/[q^k(k logq-2pi i m)] + Res_k/s_{{k,-m}}| over k,m<=3, 9 cases = "
      f"{mp.nstr(max_fourier_err,4)}")
for (d, q, T, Mmax) in ((2, 2, 1.7, 400), (3, 2, 1.7, 400), (4, 2, 2.3, 400),
                        (2, 3, 1.7, 400), (3, 3, 2.0, 400)):
    exact = cusp_tail_mp(d, q, T)
    tau0 = 2 * mp.pi * d / mp.log(q)
    sm = mp.mpf(0)
    for k in range(1, d):
        ck = c_k_mp(d, k, q)
        Rk = -d * ck / (mp.log(q) * q ** k)
        for m in range(-Mmax, Mmax + 1):
            s_km = mp.mpc(d * k, m * tau0)
            sm += -Rk / s_km * T ** (-s_km)
    print(f"  d={d} q={q} T={T} M={Mmax}: exact={mp.nstr(exact,12)} "
          f"pole_sum={mp.nstr(sm.real,12)} |diff|={mp.nstr(abs(exact-sm),4)}")

# ---------------------------------------------------------------------------
# 3. Primitive quotient, nonvanishing, residues, Möbius, smoothed explicit formula
# ---------------------------------------------------------------------------
print("\n[3] PRIMITIVE ZETA Z_d^{prim}(s)=Z_d(s)/zeta(ds) [EXACT + NUMERICAL]")
print("  Exact nonvanishing proof for nontrivial zero rho: w=q^{rho/d^2},")
print("  1<|w|<q^{1/d^2}<q => N_d(w)!=0 and |q^k-w|>0; check with actual zeros.")
NZ = 25
gammas = [mp.zetazero(j).imag for j in range(1, NZ + 1)]
rhos = [mp.mpc(mp.mpf('0.5'), g) for g in gammas]
zetap = [mp.diff(mp.zeta, rho) for rho in rhos]
print(f"  first {NZ} ordinates loaded; first={mp.nstr(gammas[0],8)} last={mp.nstr(gammas[-1],8)}")
# structural circle bound and grid min
max_circle_check = mp.mpf(0)
for q in (2, 3):
    for d in (2, 3, 4):
        R = mp.e ** (mp.log(q) / (2 * d * d))
        numlb = (R ** d - 1) / (R + 1) if R > 1 else mp.mpf(0)
        denom_ub = (q ** d - 1) * P_frac(d - 1, q)
        for k in range(1, d):
            denom_ub *= (q ** k + R)
        bound = numlb / denom_ub
        min_grid = min(abs(Fd_mp(d, q, R * mp.e ** (2j * mp.pi * j / 720)))
                       for j in range(720))
        ok = bool(min_grid >= bound - mp.mpf('1e-45') and bound > 0)
        if not ok: max_circle_check += 1
        if q == 2:
            print(f"    q=2 d={d}: R=q^(1/(2d^2))={mp.nstr(R,8)} "
                  f"analytic_lb={mp.nstr(bound,7)} grid_min={mp.nstr(min_grid,7)} ok={ok}")
print(f"  circle lower-bound failures q=2,3 d=2,3,4: {max_circle_check}")

# detailed first 3 zeros q=2 d=2,3,4
for d in (2, 3, 4):
    print(f"  q=2 d={d}, first three scaled zeros rho/d:")
    for j in range(3):
        rho = rhos[j]; s0 = rho / d
        w = mp.e ** (s0 * mp.log(2) / d)
        Zd = Z_d_mp(d, 2, s0)
        res = Zd / (d * zetap[j])
        print(f"    j={j+1} gamma={mp.nstr(gammas[j],8)} |w|={mp.nstr(abs(w),7)} "
              f"Z_d={mp.nstr(Zd,8)} Res={mp.nstr(res,8)}")
print("  summary over 9 (q,d) cases, first 25 zeros + trivial n=1..5:")
for q in (2, 3, 5):
    for d in (2, 3, 4):
        minZ = min(abs(Z_d_mp(d, q, rho / d)) for rho in rhos)
        minR = min(abs(Z_d_mp(d, q, rho / d) / (d * zp)) for rho, zp in zip(rhos, zetap))
        minZtr = min(abs(Z_d_mp(d, q, mp.mpf(-2 * n) / d)) for n in range(1, 6))
        minRtr = min(abs(Z_d_mp(d, q, mp.mpf(-2 * n) / d) /
                         (d * mp.diff(mp.zeta, mp.mpf(-2 * n)))) for n in range(1, 6))
        print(f"    q={q} d={d}: min|Z(rho/d)|={mp.nstr(minZ,5)} "
              f"min|Res_rho|={mp.nstr(minR,5)} min|Z(-2n/d)|={mp.nstr(minZtr,5)} "
              f"min|Res_triv|={mp.nstr(minRtr,5)}")

print("\n[3b] ZEROS AND PRINCIPAL PARTS [NUMERICAL CHECK OF EXACT STATEMENTS]")
for d in (2, 3, 4):
    for q in (2, 3):
        s1 = mp.mpf(1) / d
        Z1 = Z_d_mp(d, q, s1)
        print(f"    s=1/d zero of Z_prim: q={q} d={d} d*Z_d(1/d)={mp.nstr(d*Z1,9)} "
              f"positive={bool(Z1>0)}")
# Laurent residue test and numerator zeros
for (d, q) in ((2, 2), (3, 2), (4, 2), (2, 3)):
    s0 = rhos[0] / d
    res = Z_d_mp(d, q, s0) / (d * zetap[0])
    eps = mp.mpf('1e-18')
    val = (eps) * (Z_d_mp(d, q, s0 + eps) / mp.zeta(d * (s0 + eps)))
    print(f"    Laurent check q={q} d={d}: |eps*Z_prim(s0+eps)/Res -1| = "
          f"{mp.nstr(abs(val/res - 1),4)}")
for (d, q) in ((2, 2), (3, 2), (2, 3)):
    n0 = 1
    while n0 % d == 0: n0 += 1
    s0 = mp.mpc(0, 2 * mp.pi * n0 / mp.log(q))
    print(f"    numerator zero q={q} d={d} n={n0}: |Z_d(s0)|={mp.nstr(abs(Z_d_mp(d,q,s0)),4)} "
          f"|zeta(ds0)|={mp.nstr(abs(mp.zeta(d*s0)),5)} "
          f"|Z_prim(s0)|={mp.nstr(abs(Z_d_mp(d,q,s0)/mp.zeta(d*s0)),4)}")

print("\n[3c] ORIGINAL POLES UNDER PRIMITIVISATION: m=0 vs m!=0 [DISCREPANCY CHECK]")
for (d, q) in ((2, 2), (3, 2), (2, 3)):
    for m in (0, 1):
        s0 = mp.mpc(d, 2 * mp.pi * m * d / mp.log(q))  # k=1
        c1 = c_k_mp(d, 1, q)
        R1 = -d * c1 / (mp.log(q) * q)
        sep = R1 / mp.zeta(d * s0)
        naive = R1 / mp.zeta(d * d)
        print(f"    q={q} d={d} k=1 m={m}: s0={mp.nstr(s0.real,3)}+"
              f"{mp.nstr(s0.imag,5)}i  Res/zeta(d*s0)={mp.nstr(sep,8)}  "
              f"Res/zeta(d^2)={mp.nstr(naive,8)}  rel_diff={mp.nstr(abs(sep/naive-1),4)}")

print("\n[3d] MÖBIUS INVERSION OF 1/zeta(ds) [EXACT ARITHMETIC + NUMERICAL]")
def mobius_sieve(N):
    mu = [0] * (N + 1); mu[1] = 1
    lp = [0] * (N + 1); primes = []
    for i in range(2, N + 1):
        if lp[i] == 0:
            lp[i] = i; primes.append(i); mu[i] = -1
        for p in primes:
            if p > lp[i] or i * p > N: break
            lp[i * p] = p
            if p == lp[i]: mu[i * p] = 0
            else: mu[i * p] = -mu[i]
    return mu
MU = mobius_sieve(400000)
bad_conv = sum(1 for n in range(1, 201)
               if sum(MU[d] for d in range(1, n + 1) if n % d == 0) != (1 if n == 1 else 0))
print(f"  exact divisor convolution sum_{{d|n}} mu(d)=delta_{{n1}} for n<=200: failures={bad_conv}")
for (d, q, s) in ((2, 2, mp.mpf('1.25')), (3, 2, mp.mpf('0.85')),
                  (4, 2, mp.mpf('0.65')), (2, 3, mp.mpf('1.3'))):
    Zd = Z_d_mp(d, q, s)
    direct = Zd / mp.zeta(d * s)
    errs = []
    for M in (10, 100, 1000, 5000):
        mob = mp.fsum(MU[n] * mp.e ** (-d * s * mp.log(n)) for n in range(1, M + 1))
        errs.append((M, abs(Zd * mob - direct) / abs(direct)))
    print(f"  q={q} d={d} s={mp.nstr(s,4)} (ds>1): relative errors vs quotient " +
          ", ".join(f"M={M}:{mp.nstr(e,3)}" for M, e in errs))

print("\n[3e] SMOOTHED PRIMITIVE SHELL: SCALED-ZERO OSCILLATION [NUMERICAL]")
print("  Gaussian test phi(u)=exp(-u^2/(2H^2)); direct double sum (Möbius pushforward)")
print("  vs nontrivial scaled zero pairs + trivial-zero poles for X<1 (small-height shell).")
Hsm = 0.4
def gauss(u): return math.exp(-0.5 * (u / Hsm) ** 2)
def S_d_gauss(d, q, A, Y):
    a = math.log(q) / d; ly = math.log(Y)
    Nmin = max(0, int(math.floor((ly - 8 * Hsm) / a)))
    Nmax = int(math.ceil((ly + 8 * Hsm) / a))
    tot = 0.0
    for N in range(Nmin, Nmax + 1):
        if 0 <= N < len(A):
            tot += A[N] * gauss(ly - N * a)
    return tot
def Mhat_gauss(s):
    return Hsm * mp.sqrt(2 * mp.pi) * mp.e ** (Hsm * Hsm * s * s / 2)
for (d, q, X, Nmax) in ((2, 2, mp.mpf('1e-6'), 400000),
                        (2, 3, mp.mpf('1e-6'), 400000),
                        (3, 2, mp.mpf('1e-6'), 15000),
                        (4, 2, mp.mpf('1e-6'), 5000)):
    Ntop = int(d * math.log(float(X) * Nmax ** d * math.e ** (12 * Hsm)) / math.log(q)) + 20
    Af = [float(A_partial_fraction(d, q, N)) for N in range(max(0, Ntop) + 1)]
    Xf = float(X)
    direct = 0.0
    for n in range(1, Nmax + 1):
        if MU[n]:
            direct += MU[n] * S_d_gauss(d, q, Af, Xf * (n ** d))
    zsum = mp.mpf(0)
    for j in range(20):
        s0 = rhos[j] / d
        res = Z_d_mp(d, q, s0) / (d * zetap[j])
        zsum += 2 * (Mhat_gauss(s0) * res * mp.e ** (-s0 * mp.log(X))).real
    tsum = mp.mpf(0)
    for n in range(1, 9):
        s0 = mp.mpf(-2 * n) / d
        res = Z_d_mp(d, q, s0) / (d * mp.diff(mp.zeta, mp.mpf(-2 * n)))
        tsum += (Mhat_gauss(s0) * res * mp.e ** (-s0 * mp.log(X))).real
    pred = zsum + tsum
    rel = (mp.mpf(direct) - pred) / pred
    print(f"  q={q} d={d} X={mp.nstr(X,3)} nmax={Nmax}: direct={direct:.12e} "
          f"predicted={mp.nstr(pred,12)} rel_resid={mp.nstr(abs(rel),4)}")
    if d == 2 and q == 2:
        print(f"     nontrivial-zero part={mp.nstr(zsum,12)}, trivial-zero part={mp.nstr(tsum,12)}")

# ---------------------------------------------------------------------------
# 4. ReciprocalZeroHarmonics checks
# ---------------------------------------------------------------------------
print("\n[4] RECIPROCAL-ZERO-HARMONICS: SCALED PAIRS, WINDOWS, VIETA, COTH [EXACT+NUM]")
t_sym, d_sym = sp.symbols('t d', positive=True)
pair_expr = sp.simplify(1 / ((sp.Rational(1, 2) + sp.I * t_sym) / d_sym) +
                        1 / ((sp.Rational(1, 2) - sp.I * t_sym) / d_sym))
print("  exact pair identity equals d/(1/4+t^2):",
      sp.simplify(pair_expr - d_sym / (sp.Rational(1, 4) + t_sym ** 2)) == 0)
base = mp.fsum(1 / (mp.mpf('0.25') + g * g) for g in gammas)
for d in (1, 2, 3, 4, 6):
    scaled = mp.fsum(d / (mp.mpf('0.25') + g * g) for g in gammas)
    print(f"  first {NZ} zeros, d={d}: sum d/(1/4+gamma^2)={mp.nstr(scaled,12)} "
          f"ratio to d=1={mp.nstr(scaled/base,12)}")
for d in (2, 3):
    g1, g2 = gammas[0], gammas[1]
    for label, T in (("below g1/d", g1 / d * mp.mpf('0.999')),
                     ("just above g1/d", g1 / d * mp.mpf('1.001')),
                     ("between g1,g2", (g1 + g2) / (2 * d) if d == 1 else (g1 + g2) / (2 * d)),
                     ("above g2/d", g2 / d * mp.mpf('1.001'))):
        incl = [g for g in gammas if g <= d * T]
        # complex symmetric harmonic sum
        wsum = mp.fsum(1 / ((mp.mpf('0.5') + 1j * g) / d) +
                       1 / ((mp.mpf('0.5') - 1j * g) / d) for g in incl)
        paired = mp.fsum(d / (mp.mpf('0.25') + g * g) for g in incl)
        lb = d / (mp.mpf('0.25') + (d * T) ** 2) if incl else mp.mpf(0)
        print(f"  d={d} window {label} T={mp.nstr(T,8)}: #zeros={len(incl)} "
              f"Re_sum={mp.nstr(wsum.real,10)} paired={mp.nstr(paired,10)} "
              f"lower={mp.nstr(lb,8)} positive={bool(wsum.real>0)}")
print("  Vieta chords (exact rationals):")
for q in (2, 3, 5):
    for d in (2, 3, 4):
        chordQ = sum(Fraction(1, q ** k) for k in range(1, d))
        # polynomial Q_d(w)=prod(q^k-w): -Q'(0)/Q(0)=sum q^{-k}
        wv = sp.symbols('w')
        Qd = sp.prod([q ** k - wv for k in range(1, d)])
        Nd = sum(wv ** i for i in range(d))
        hQ = sp.simplify(-sp.diff(Qd, wv).subs(wv, 0) / Qd.subs(wv, 0))
        hN = sp.simplify(-sp.diff(Nd, wv).subs(wv, 0) / Nd.subs(wv, 0))
        ok = (sp.Rational(chordQ.numerator, chordQ.denominator) == hQ and hN == -1)
        if (q, d) in ((2, 2), (2, 3), (2, 4), (3, 4), (5, 3)):
            print(f"    q={q} d={d}: -Q'(0)/Q(0)={hQ} sum q^-k={chordQ} "
                  f"-N'(0)/N(0)={hN} ok={ok}")
# rational truncation chord
for (q, d, N) in ((2, 3, 4), (3, 2, 5), (2, 4, 6)):
    Avals = [A_partial_fraction(d, q, n) for n in range(N + 1)]
    chord = -Avals[1] / Avals[0]
    Pn = sum(sp.Rational(a.numerator, a.denominator) * sp.symbols('w') ** n
             for n, a in enumerate(Avals))
    wv = sp.symbols('w')
    h = sp.simplify(-sp.diff(Pn, wv).subs(wv, 0) / Pn.subs(wv, 0))
    print(f"    q={q} d={d} N={N}: A(0..2)={Avals[:3]} -A1/A0={chord} "
          f"exact_poly_chord={h} match={h == sp.Rational(chord.numerator, chord.denominator)}")

print("  vertical lattice coth identity:")
for (d, q, k) in ((2, 2, 1), (3, 2, 1), (3, 2, 2), (4, 3, 2), (2, 3, 1), (3, 5, 1)):
    exact = mp.log(q) / (2 * d) * mp.coth(k * mp.log(q) / 2)
    tau0 = 2 * mp.pi * d / mp.log(q)
    errs = []
    for M in (100, 400):
        sm = mp.fsum(1 / mp.mpc(d * k, m * tau0) for m in range(-M, M + 1))
        errs.append(abs(sm - exact))
    print(f"    d={d} q={q} k={k}: exact={mp.nstr(exact,12)} "
          f"err(M=100)={mp.nstr(errs[0],4)} err(M=400)={mp.nstr(errs[1],4)} "
          f"imag_max={mp.nstr(abs(mp.fsum(1/mp.mpc(d*k,m*tau0) for m in range(-400,401)).imag),3)}")

print("\n" + PUNCT)
print("DONE.  All computations read-only w.r.t. ~/lean.")
print(PUNCT)
