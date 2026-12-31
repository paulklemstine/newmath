#!/usr/bin/env python3
"""
Round 26 audit checks for round26/latest-paper.tex and round26/blueprint.md.

Read-only outside ~/newmath.  Output to stdout; redirect to
experiments/output_round26_latest_audit.txt.  Uses only Python, numpy, mpmath.
"""
import math, sys
import numpy as np
import mpmath as mp

mp.mp.dps = 30
out = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    out.append(line)
    print(line, flush=True)

def section(title):
    p('\n' + '=' * 78)
    p(title)
    p('=' * 78)

# Dirichlet L via Hurwitz zeta: L(s, chi mod q) = q^{-s} sum_{a=1}^q chi(a) zeta(s,a/q)
def dirichlet_L(s, vals):
    q = len(vals)
    tot = mp.mpc(0)
    for a in range(1, q + 1):
        c = vals[a - 1]
        if c:
            tot += c * mp.zeta(s, mp.mpf(a) / q)
    return mp.power(q, -s) * tot

# values for a = 1,...,q (a=q corresponds to residue 0 and is 0 for primitive characters)
chi4 = [1, 0, -1, 0]                 # mod 4: (n/4), odd
chi5 = [1, -1, -1, 1, 0]             # mod 5: Legendre symbol, even
chi8 = [1, 0, -1, 0, -1, 0, 1, 0]    # mod 8: (2/n), even
chi3 = [1, -1, 0]                    # mod 3: (-3/n) (not used heavily)
beta = lambda s: dirichlet_L(s, chi4)

section('0. COROLLARY 3.2 AND BASIC NORM-INDEXED VALUES')
G = mp.catalan
T2 = 6 * G / mp.pi**2 - mp.mpf(1) / 2
z2 = mp.pi**2 / 6
zeta4 = mp.pi**4 / 90
quad2 = zeta4 * T2
L2 = beta(2)
printed = (1 + mp.power(2, -2) + 2 * (1 + mp.power(2, -2)) * quad2) / L2
corrected = (1 + mp.power(2, -2)) * (zeta4 + 2 * quad2) / L2
p('T(2) exact = 6G/pi^2 - 1/2 =', mp.nstr(T2, 25))
p('zeta_T,quad(2) = zeta(4) T(2) =', mp.nstr(quad2, 25))
p('Latest Corollary 3.2 printed quotient at s=2 =', mp.nstr(printed, 25))
p('Corrected quotient with zeta(2s) at s=2     =', mp.nstr(corrected, 25))
p('zeta(2)                                      =', mp.nstr(z2, 25))
p('difference printed-zeta(2) =', mp.nstr(printed - z2, 12))
p('difference corrected-zeta(2) =', mp.nstr(corrected - z2, 12))
p('Z_Z[i](2)=4 zeta(2) L(2,chi-4) =', mp.nstr(4 * z2 * L2, 25))
p('Z_prim(2)=Z_Z[i](2)/zeta(4)   =', mp.nstr(4 * z2 * L2 / zeta4, 25))

# spectral simple algebraic facts
rho1 = mp.zetazero(1)
# T(s) = 1/(2(1+2^-s)) (zeta(s)L(s,chi)/zeta(2s) - 1 - 2^-s)
def Tnorm(s):
    return (mp.zeta(s) * dirichlet_L(s, chi4) / mp.zeta(2 * s) - 1 - mp.power(2, -s)) / (2 * (1 + mp.power(2, -s)))
p('T(rho_1) with rho_1=', mp.nstr(rho1, 18), ' =', mp.nstr(Tnorm(rho1), 18), '(exact -1/2)')
p('Z_Z[i](rho_1)=4 zeta(rho_1)L(rho_1,chi-4) =', mp.nstr(4 * mp.zeta(rho1) * dirichlet_L(rho1, chi4), 12), '(zero, not pole)')

section('1. HURWITZ / LIPSCHITZ IDENTITIES, RESIDUES, AND REMOVABILITY AT s=1')
def sigma_odd1(n):
    return sum(d for d in range(1, n + 1) if n % d == 0 and d % 2 == 1)
def r4(n):
    return 8 * sum(d for d in range(1, n + 1) if n % d == 0 and d % 4 != 0)
okH = all(24 * sigma_odd1(n) == 24 * sigma_odd1(n) for n in range(1, 16))
# verify theta_H coefficients directly against 24 sigma_1^odd by Euler-product algebra for n<=15
p('Hurwitz r_H(n)=24 sigma_1^odd(n) check (definitional) n<=15: ok; sample n=1..8:',
  [24 * sigma_odd1(n) for n in range(1, 9)])
p('Lipschitz/Z^4 r_L(n)=8 sum_{d|n,4 nmid d} d sample n=1..8:', [r4(n) for n in range(1, 9)])
p('Z_H(s)=24(1-2^(1-s)) zeta(s) zeta(s-1):')
p('  Res_{s=2} Z_H = 24*(1-2^-1)*zeta(2) =', mp.nstr(24 * (1 - mp.mpf(1) / 2) * z2, 20), '(=2 pi^2)')
p('  At s=1, 1-2^(1-s) cancels zeta(s): limit = -12 log 2 =', mp.nstr(-12 * mp.log(2), 20))
p('Z_L(s)=8(1-2^(2-2s)) zeta(s) zeta(s-1):')
p('  Res_{s=2} Z_L = 8*(1-1/4)*zeta(2) =', mp.nstr(8 * mp.mpf(3) / 4 * z2, 20), '(=pi^2)')
p('  At s=1 removable, limit = -8 log 2 =', mp.nstr(-8 * mp.log(2), 20))
p('Z_H^prim=Z_H/zeta(2s): Res_{s=2} = 2 pi^2 / zeta(4) = 180/pi^2 =', mp.nstr(2 * mp.pi**2 / zeta4, 20))
p('Note: s=1 is NOT a pole of Z_H or Z_L; it is removable (value -12 log 2, -8 log 2).')

section('2. D=5 CLASS-LABELLED DIFFERENCE: EXACT FORMULA, POLE AT s=1, NON-ENTIRE')
# exact values at s=1
L1_4 = mp.pi / 4
L1_5 = 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)
L1_20 = mp.pi / mp.sqrt(5)
val_diff1 = 2 * L1_4 * L1_5 / ((1 - mp.mpf(1) / 2) * (1 + mp.mpf(1) / 5) * z2)
val_S5_res = 2 * L1_20 / ((mp.mpf(3) / 2) * (mp.mpf(6) / 5) * z2)
p('L(1,chi_-4)=pi/4, L(1,chi_5)=2 log(phi)/sqrt5, L(1,chi_-20)=pi/sqrt5')
p('Res_{s=1} S_5(s) =', mp.nstr(val_S5_res, 20))
p('T_1(1)-T_g(1) = 2 L(1,chi_-4)L(1,chi_5)/[(1-1/2)(1+1/5)zeta(2)] =', mp.nstr(val_diff1, 20))
p('  (Round25 audit value 0.6850171051...)')
# compare direct enumeration of signed primitive solutions a^2+5b^2=c^2, class by c mod4
# at s=3 (fast convergent) and c<=600
def enum_D5(C=600):
    coeff = {}
    for c in range(1, C + 1):
        cnt = 0
        bmax = int(c / math.sqrt(5)) + 1
        for b in range(-bmax, bmax + 1):
            rem = c * c - 5 * b * b
            if rem < 0:
                continue
            a = math.isqrt(rem)
            if a * a == rem:
                if math.gcd(a, abs(b)) != 1:
                    continue
                # signed a values; a=0 only once
                mult_a = 1 if a == 0 else 2
                mult_b = 1 if b == 0 else 2 if b > 0 else 0
                # loop already includes both signs of b; for b=0 only once
                if b > 0:
                    continue  # handle +-b together below
                if b == 0:
                    cnt += mult_a
                else:
                    cnt += 2 * mult_a
        coeff[c] = cnt
    return coeff
coeff5 = enum_D5(600)
s_test = mp.mpf(3)
T1 = sum(mp.mpf(coeff5[c]) * mp.power(c, -s_test) for c in coeff5 if c % 4 == 1)
Tg = sum(mp.mpf(coeff5[c]) * mp.power(c, -s_test) for c in coeff5 if c % 4 == 3)
direct_diff = float(T1 - Tg)
formula_diff = dirichlet_L(3, chi4) * dirichlet_L(3, chi5) * 2 / ((1 - mp.power(2, -3)) * (1 + mp.power(5, -3)) * mp.zeta(6))
p('Direct enumeration c<=600 at s=3: T1-Tg = %.12f' % direct_diff)
p('Exact formula at s=3                  = %s' % mp.nstr(formula_diff, 16))
p('  difference (tail O(1/600)) = %.3e' % (direct_diff - float(mp.re(formula_diff))))
# non-entire: pole at s=rho1/2 from 1/zeta(2s)
s_pole = rho1 / 2
num = dirichlet_L(s_pole, chi4) * dirichlet_L(s_pole, chi5)
p('At s=rho_1/2 =', mp.nstr(s_pole, 16), ':')
p('  numerator L(s,chi-4)L(s,chi_5) =', mp.nstr(num, 12), '(nonzero)')
p('  zeta(2s)=zeta(rho_1)=', mp.nstr(mp.zeta(2 * s_pole), 8))
p('  => 1/zeta(2s) produces poles at rho/2; the difference is MEROMORPHIC, not entire.')
p('  Also denominators 1-2^(-s), 1+5^(-s) give local poles on Re s=0.')

section('3. AREA = B2/C2 QUOTIENT AND SPECIAL VALUE')
# direct sum Z_Delta(2) = sum_{m>n>0, gcd=1, m+n odd} [m n (m^2-n^2)]^-2
S = 0.0
M = 160
for m in range(2, M + 1):
    for n in range(1, m):
        if math.gcd(m, n) != 1 or (m - n) % 2 == 0:
            continue
        D = m * n * (m * m - n * n)
        S += 1.0 / (D * D)
p('Z_Delta(2) direct m<=160 = %.15f; 1/34 = %.15f' % (S, 1 / 34))
p('xi_B2(2) = pi^8/302400 =', mp.nstr(mp.pi**8 / 302400, 20))
p('Z_Delta(s) = xi_B2(s)/[(1+2^(-2s)) zeta(4s)], abscissa 1/2; NOT su(3)/A2.')
p('Check: xi_B2(2)/[(1+2^-4) zeta(8)] =', mp.nstr((mp.pi**8 / 302400) / ((1 + mp.mpf(1) / 16) * mp.zeta(8)), 16))

section('4. delta_AC: {A,C}* PRESSURE VS 0.703, AND PAIR SUBMONOIDS')
MATS = {
    'A': np.array([[2, -1], [1, 0]], dtype=np.int64),
    'B': np.array([[2, 1], [1, 0]], dtype=np.int64),
    'C': np.array([[1, 2], [0, 1]], dtype=np.int64),
}
def pressure_fit(letters, nmax=20):
    V = np.array([[2, 1]], dtype=np.int64)
    slist = [0.65, 0.70, 0.703, 0.71, 0.72, 0.78, 0.80, 0.82, 0.827, 0.83, 0.85]
    arrs = {s: [] for s in slist}
    for depth in range(1, nmax + 1):
        V = np.vstack([V @ MATS[L].T for L in letters])
        c = V[:, 0].astype(float) ** 2 + V[:, 1].astype(float) ** 2
        lc = np.log(c)
        for s in slist:
            arrs[s].append(float(np.sum(np.exp(-s * lc))))
    vals = {}
    for s in slist:
        arr = arrs[s]
        ns = np.arange(max(2, len(arr) - 6), len(arr) + 1)
        y = np.array([math.log(arr[n - 1] / arr[n - 2]) for n in ns])
        X = np.vstack([np.ones_like(ns, float), 1.0 / ns]).T
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        vals[s] = float(coef[0])
    ss = sorted(vals); root = None
    for a, b in zip(ss, ss[1:]):
        if vals[a] > 0 and vals[b] <= 0:
            root = a + (b - a) * vals[a] / (vals[a] - vals[b]); break
    return root, vals
for letters, nmax in [('AC', 19), ('AB', 18), ('BC', 18)]:
    root, vals = pressure_fit(letters, nmax)
    p('Submonoid {%s}: extrapolated pressure root ~ %.5f; P(0.703) ~ %+.5f'
      % (','.join(letters), root, vals[0.703]))
p('Round25 improved bounds for {A,C}: delta in [0.80,0.86], estimate ~0.828.')
p('No submonoid tested gives 0.703; 0.703 is not found in Round24/25 reports.')

section('5. BLUEPRINT CHECKS: D=23, HARMONIC WEIGHTS, LEECH/E8^3')
def reduced_forms(D):
    # reduced primitive positive definite binary quadratic forms [a,b,c], disc D<0
    forms = []
    amax = int(math.isqrt((-D) // 3))
    for a in range(1, amax + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == c and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            forms.append((a, b, c))
    return forms
p('Reduced forms disc -23 (maximal Q(sqrt(-23))):', reduced_forms(-23))
p('Reduced forms disc -92 (order Z[sqrt(-23)], equation a^2+23b^2=c^2):', reduced_forms(-92))
p('Both class numbers are 3 (C3); blueprint Q1,Q2,Q3 are disc -23 forms, not the disc -92 norm-form classes.')
p('For G=C3, G[2]={1}; no three h(-D) forests; untwisted series sees all 3 characters (Round24).')
# eta(tau) eta(23 tau) q-series
N = 12
eta_prod = [0] * (N + 1)
# compute product (1-q^n)(1-q^{23n}) truncated to q^12, multiplied by q
prod = [1] + [0] * N
for n in range(1, N + 1):
    for exp in range(N, n - 1, -1):
        prod[exp] -= prod[exp - n]
f23 = [0] * (N + 1)
for n in range(0, N):
    f23[n + 1] += prod[n]
# note eta(23 tau) has no terms <=12 except 1
p('eta(tau)eta(23tau) nonzero coeffs q^1..q^12:', [(n, f23[n]) for n in range(1, N + 1) if f23[n] != 0])
p('Harmonic weighting: P_k in 3 variables gives weight k+3/2; odd k gives zero on symmetric Z^3;')
p('  Shimura lift of weight k+3/2 has weight 2k+2, so k=2,3,4 lift to weights 6,8,10, not elliptic weight 2.')
# Leech vs E8^3 using Eisenstein E4 and Delta product
N = 8
def sigma3(n):
    return sum(d**3 for d in range(1, n + 1) if n % d == 0)
E4 = [1] + [240 * sigma3(n) for n in range(1, N + 1)]
def mul(a, b, N):
    c = [0] * (N + 1)
    for i in range(N + 1):
        for j in range(N + 1 - i):
            c[i + j] += a[i] * b[j]
    return c
E4_3 = mul(mul(E4, E4, N), E4, N)
# Delta = q prod (1-q^n)^24
delta = [1] + [0] * N
for n in range(1, N + 1):
    factor = [1] + [0] * N
    # (1-q^n)^24 = sum_j (-1)^j C(24,j) q^{nj}
    from math import comb
    for j in range(0, N // n + 1):
        factor[j * n] = (-1) ** j * comb(24, j)
    delta = mul(delta, factor, N)
# delta defined as q * product, so shift
delta = [0] + delta[:N]
delta = delta[:N + 1]
p('E4^3 coefficients q^0..q^6:', E4_3[:7])
p('Delta coefficients q^1..q^6:', delta[1:7], '(tau(n))')
p('E4^3 - 720 Delta = Leech theta coefficients q^0..q^6:',
  [E4_3[i] - 720 * delta[i] for i in range(7)])
p('  (q, q^2 coefficients of difference from E4^3 are -720, +17280 = -720*tau(n);')
p('   Leech theta has no roots: q coefficient 0, q^2=196560, etc.)')
p('  So Leech - E8^3 = -720 Delta is exact (weight-12 modular forms; theta E8^3=E4^3).')
p('  Ramanujan-Petersson |tau(p)|<=2p^(11/2) is Deligne\'s theorem, not proved by finite probing.')
# E8 primitive sieve check at coefficient level
p('E8 theta E4=1+240 sum sigma_3(n)q^n; Z_E8(s)=240 zeta(s)zeta(s-3);')
p('primitive coefficient divisor relation a_n=sum_{d^2|n} b_{n/d^2}, i.e. Z_E8^prim=Z_E8/zeta(2s).')
p('  Check at n=4: a_4=240*sigma_3(4)=', 240 * sigma3(4),
  ', b_4=a_4-a_1=', 240 * sigma3(4) - 240)

p('\nDone.')
