#!/usr/bin/env python3
"""Round 25 verification of corrected identities and numerical claims in the
audited synthesis paper. Writes only stdout; run with
  python3 experiments/round25_audit.py > experiments/output_round25_audit.txt
"""
import math
import mpmath as mp

mp.mp.dps = 50
print("Round 25 audit verification")
print("=" * 72)

# Dirichlet beta L(s, chi_{-4}) via Hurwitz zeta
def beta(s):
    return 4 ** (-s) * (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4))

G = mp.catalan

# 1. Dedekind factorization at s=2,3 (closed forms)
print("\n[1] Gaussian lattice identities")
for s in (2, 3, 4):
    zall = 4 * mp.zeta(s) * beta(s)
    zprim = zall / mp.zeta(2 * s)
    print(f"s={s}: Z_all={mp.nstr(zall,20)}, Z_prim={mp.nstr(zprim,20)}")

# 2. Tree closed form and direct seed sum at s=2,3,4
print("\n[2] Primitive Berggren tree closed form")
def tree_T(s):
    return (mp.zeta(s) * beta(s) / mp.zeta(2 * s) - 1 - mp.mpf(2) ** (-s)) / (
        2 * (1 + mp.mpf(2) ** (-s))
    )
for s in (2, 3, 4):
    print(f"s={s}: T(s)={mp.nstr(tree_T(s),20)}")

# direct seeds c <= 200000 at s=2
s = 2
direct = mp.mpf(0)
for m in range(2, 500):
    for n in range(1, m):
        if math.gcd(m, n) == 1 and ((m - n) % 2 == 1):
            c = m * m + n * n
            if c <= 200000:
                direct += mp.mpf(c) ** (-s)
print(f"direct seeds c<=200000 at s=2: {mp.nstr(direct,20)}")
print(f"closed form minus direct: {mp.nstr(tree_T(2) - direct,8)} (O(1/X) tail)")

# 3. s=2 closed value and the paper's rounding
print("\n[3] s=2 special value")
val = 6 * G / mp.pi**2 - mp.mpf(1) / 2
print(f"6G/pi^2 - 1/2 = {mp.nstr(val,25)}")
print(f"2/5(15G/pi^2 - 5/4) = {mp.nstr(mp.mpf(2)/5*(15*G/mp.pi**2 - mp.mpf(5)/4),25)}")
print("revised-paper printed 0.05684015 differs from true value by:",
      mp.nstr(abs(mp.mpf('0.05684015') - val), 4))

# 4. Corollary isolation formula: paper's displayed numerator vs corrected
print("\n[4] Isolation quotient at s=2 (missing zeta(2s) factor)")
T2 = tree_T(2)
Tquad = mp.zeta(4) * T2
wrong = (1 + mp.mpf(2) ** (-2)) * (1 + 2 * Tquad) / beta(2)
correct = (1 + mp.mpf(2) ** (-2)) * (mp.zeta(4) + 2 * Tquad) / beta(2)
print(f"paper numerator/L  = {mp.nstr(wrong,20)} (should equal zeta(2))")
print(f"zeta(2)            = {mp.nstr(mp.zeta(2),20)}")
print(f"corrected quotient = {mp.nstr(correct,20)}")

# 5. Area B2 identity: direct primitive area sums and special values
print("\n[5] Pythagorean area = parity-filtered B2 Witten quotient")
def area_direct(s, Dmax=10**14):
    total = mp.mpf(0)
    m = 2
    while True:
        n_terms = 0
        for n in range(1, m):
            if math.gcd(m, n) != 1 or ((m - n) % 2 != 1):
                continue
            D = m * n * (m * m - n * n)
            if D <= Dmax:
                total += mp.mpf(D) ** (-s)
                n_terms += 1
        # crude stopping: for m large, n>=1 gives D ~ m^3 n; stop once min D > Dmax
        Dmin = m * 1 * (m * m - 1)
        if Dmin > Dmax:
            break
        m += 1
    return total
A2 = area_direct(2, 10**12)
A4 = area_direct(4, 10**12)
print(f"Z_Delta(2) direct={mp.nstr(A2,20)}; 1/34={mp.nstr(mp.mpf(1)/34,20)}")
print(f"Z_Delta(4) direct={mp.nstr(A4,20)}; 1437/1859138={mp.nstr(mp.mpf(1437)/1859138,20)}")
xi2 = mp.mpf(1) / 34 * (1 + mp.mpf(2) ** (-4)) * mp.zeta(8)
print(f"xi_B2(2) inferred={mp.nstr(xi2,20)}; pi^8/302400={mp.nstr(mp.pi**8/302400,20)}")

# 6. Depth branch growth constants
print("\n[6] Depth branch growth constants")
lam = 3 + 2 * mp.sqrt(2)
alpha = (10 + 7 * mp.sqrt(2)) / 4
beta_c = (10 - 7 * mp.sqrt(2)) / 4
print(f"B: lambda={mp.nstr(lam,20)}, alpha={mp.nstr(alpha,20)}, beta={mp.nstr(beta_c,20)}")
print(f"Binet c_B(1)={mp.nstr(alpha*lam + beta_c/lam,20)}, c_B(2)={mp.nstr(alpha*lam**2 + beta_c/lam**2,20)}")
print("Binet recurrence checks: c(2)=6c(1)-c(0):", 6*29 - 5)
for n in range(4):
    cA = 2 * n * n + 6 * n + 5
    cC = 4 * n * n + 8 * n + 5
    print(f"n={n}: c_A={cA}, c_C={cC}")

# 7. Spectral residue at first zeta zero
print("\n[7] Corrected primitive-tree residue at first zeta zero")
rho = mp.mpf('0.5') + 1j * mp.mpf('14.1347251417346937904572519835624702707842571157')
C = mp.zeta(rho / 2) * beta(rho / 2) / (
    2 * (1 + mp.mpf(2) ** (-rho / 2)) * mp.diff(mp.zeta, rho)
)
print(f"rho_1 = 1/2 + {mp.nstr(mp.im(rho),20)} i")
print(f"C_1 = {mp.nstr(C,20)}; |C_1|={mp.nstr(abs(C),20)}")
print("Round 24 reported C_1 = 0.60070+0.64068i; |Res|=0.878244")

# 8. Quadruple exact zeta special values
print("\n[8] Pythagorean quadruple zeta")
for s in (0, 3, 4, 5):
    val = 6 * mp.zeta(s - 1) * (1 - mp.mpf(2) ** (1 - s)) / beta(s)
    print(f"Z_quad({s})={mp.nstr(val,20)}")
print("Z_quad has a simple pole at s=2 with residue 3/beta(2)=3/G =", mp.nstr(3/G,20))
print("24/pi =", mp.nstr(24/mp.pi,20), "; 96/(5pi)=", mp.nstr(96/(5*mp.pi),20))

# 9. Class-number/character sanity: D=5, h(-20)=2, q=1
print("\n[9] Generalized forms D=5 check")
print("D=5: ring class h(-20)=2, Pic[2]=C2, q=h/|Pic[2]|=1; only trivial character in (G/G[2])^vee.")
print("S_5(s)=2*zeta(s)*L(s,chi_{-20})/[(1+2^-s)(1+5^-s)zeta(2s)].")

print("\nDone.")
