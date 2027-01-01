#!/usr/bin/env python3
"""
Round 13 cross-disciplinary bridge computations:
  (1) Witten B2/G2 exact values, q-deformed Witten zeta large-level limit
      (quantum dimensions / Chern-Simons integrable representations),
  (2) spectral determinants and pole-lattice obstruction for Laplacian models,
  (3) Selberg scattering determinant test of scaled-zero poles at rho/4, rho/6.
All outputs also printed to stdout; run with python3.
"""
import mpmath as mp
from sympy import Rational, pi, bernoulli, simplify, nsimplify, factorint

mp.mp.dps = 60

print("=" * 78)
print("ROUND 13 QUANTUM / SPECTRAL BRIDGE COMPUTATIONS")
print("=" * 78)

# ---------------------------------------------------------------------------
# 1. Exact Witten values and our rational invariants
# ---------------------------------------------------------------------------
print("\n[1] Exact Witten zeta values and Z_Delta, S_R")
# zeta(2m) / pi^(2m) = (-1)^(m+1) B_{2m} (2pi)^(2m)/(2 (2m)!)/pi^(2m)
def zeta_even_ratio(k):
    # zeta(2k)/pi^(2k)
    from sympy import factorial, Abs
    B = bernoulli(2*k)
    return Rational((-1)**(k+1) * 2**(2*k-1), factorial(2*k)) * B

# Known zeta_B2(2) = pi^8/8400; reconstruct from Z_Delta(2)=1/34 and formula
zB2_2 = Rational(1, 8400) * pi**8
# Exact Z_Delta values from round 5
ZDelta = {2: Rational(1,34), 4: Rational(1437,1859138), 6: Rational(20757175,968383680827)}
# Exact S_R values from round 11
SR = {
    2: Rational(115,1614176),
    4: Rational(155147407,32157134143800832),
    6: Rational(1398513499367265425,4175902883662659256341124206592),
}
for k in [1,2,3]:
    s = 2*k
    # Z_Delta(s) = (zeta_B2(s)/6^s) / ((1+2^{-2s}) zeta(4s))
    zB2 = simplify(6**s * (1 + Rational(1, 2**(2*s))) * zeta_even_ratio(4*k) * pi**(8*k) * ZDelta[s])
    # S_R(s) = (zeta_G2(s)/120^s) / ((1+3^{-3s}) zeta(6s))
    zG2 = simplify(120**s * (1 + Rational(1, 3**(3*s))) * zeta_even_ratio(6*k) * pi**(12*k) * SR[s])
    print(f"s={s}: Z_Delta(s) = {ZDelta[s]}")
    print(f"      zeta_B2(s)/pi^{8*k} = {simplify(zB2/pi**(8*k))}")
    print(f"      S_R(s) = {SR[s]}")
    print(f"      zeta_G2(s)/pi^{12*k} = {simplify(zG2/pi**(12*k))}")
    # numerical check of exact values
    print(f"      numeric Z_Delta(s)={mp.nstr(mp.mpf(ZDelta[s].p)/ZDelta[s].q, 20)}"
          f"  S_R(s)={mp.nstr(mp.mpf(SR[s].p)/SR[s].q, 20)}")

# ---------------------------------------------------------------------------
# 2. q-deformed Witten zeta: quantum dimensions at level K
# ---------------------------------------------------------------------------
print("\n[2] q-deformed Witten zeta large-level test (Chern-Simons / quantum dimensions)")
def qnum(n, K, hdual):
    # q = exp(2 pi i/(K+hdual)), [n]_q = sin(pi n/(K+hdual))/sin(pi/(K+hdual))
    x = mp.pi / (K + hdual)
    return mp.sin(n*x) / mp.sin(x)

def S0R_Sp4(a1, a2, K):
    # Appendix B.2 of arXiv:2410.01492, N=2
    l = [a1 + a2, a2]
    M = mp.matrix([[mp.sin(mp.pi*(3-i)*(2 + l[j-1] - j + 1)/(K+3))
                    for j in (1,2)] for i in (1,2)])
    return -mp.sqrt(2)/(K+3) * mp.det(M)

def qdim_B2(a1, a2, K):
    return abs(S0R_Sp4(a1,a2,K) / S0R_Sp4(0,0,K))

def S0R_G2(a1, a2, K):
    # Appendix B.4 of arXiv:2410.01492
    den = 3*(K+4)
    args = [mp.pi*(a1+1)/(K+4),
            mp.pi*(a2+1)/den,
            mp.pi*(a1+a2+2)/(K+4),
            mp.pi*(2*a1+a2+3)/(K+4),
            mp.pi*(3*a1+a2+4)/den,
            mp.pi*(3*a1+2*a2+5)/den]
    prod = mp.mpf(1)
    for x in args:
        prod *= mp.sin(x)
    return 64*prod/(mp.sqrt(3)*(K+4))

def qdim_G2(a1, a2, K):
    return abs(S0R_G2(a1,a2,K) / S0R_G2(0,0,K))

def qWitten_B2(s, K):
    tot = mp.mpf(0)
    for a1 in range(K+1):
        for a2 in range(K+1-a1):
            tot += mp.power(qdim_B2(a1,a2,K), -s)
    return tot

def qWitten_G2(s, K):
    tot = mp.mpf(0)
    for a1 in range(K//2+1):
        for a2 in range(K-2*a1+1):
            tot += mp.power(qdim_G2(a1,a2,K), -s)
    return tot

# exact targets
zB2_2_num = mp.pi**8/8400
zG2_2_num = mp.mpf(460)/413756343 * mp.pi**12
print("Targets: zeta_B2(2)=pi^8/8400 =", mp.nstr(zB2_2_num,20))
print("         zeta_G2(2)=460/413756343*pi^12 =", mp.nstr(zG2_2_num,20))
print("         |Z(Spin5)| zeta_B2(2) =", mp.nstr(2*zB2_2_num,20))
print("         |Z(G2)| zeta_G2(2) =", mp.nstr(zG2_2_num,20))
print("Finite-level q-deformed sums at s=2 (should -> |Z| zeta_G(2)):")
print(f"{'K':>5} {'qW_B2(2)':>22} {'ratio to 2*zB2(2)':>20} {'qW_G2(2)':>22} {'ratio to zG2(2)':>20}")
for K in [10,20,40,80,160]:
    b = qWitten_B2(2,K)
    g = qWitten_G2(2,K)
    print(f"{K:5d} {mp.nstr(b,18):>22} {mp.nstr(b/(2*zB2_2_num),10):>20} "
          f"{mp.nstr(g,18):>22} {mp.nstr(g/zG2_2_num,10):>20}")

# s=4 smaller K (cost ~K^2)
zB2_4 = simplify(6**4*(1+Rational(1,2**8))*zeta_even_ratio(8)*pi**16*ZDelta[4])
zG2_4 = simplify(120**4*(1+Rational(1,3**12))*zeta_even_ratio(12)*pi**24*SR[4])
zB2_4_num = mp.mpf(str(zB2_4.evalf(50)))
zG2_4_num = mp.mpf(str(zG2_4.evalf(50)))
print("\nFinite-level q-deformed sums at s=4:")
print("Targets: zeta_B2(4) =", mp.nstr(zB2_4_num,20), " zeta_G2(4) =", mp.nstr(zG2_4_num,20))
for K in [10,20,40,80]:
    b = qWitten_B2(4,K)
    g = qWitten_G2(4,K)
    print(f"K={K:4d} qW_B2(4)/(2 zB2(4))={mp.nstr(b/(2*zB2_4_num),10):>15}"
          f"  qW_G2(4)/zG2(4)={mp.nstr(g/zG2_4_num,10):>15}")

# ---------------------------------------------------------------------------
# 3. Spectral determinants of the abstract Witten operator and values at 0
# ---------------------------------------------------------------------------
print("\n[3] Spectral determinants of the abstract operator A e_lambda = dim(V_lambda) e_lambda")
# log det = -zeta'(0)
logdet_xi_B2 = -(mp.mpf(3)/2*mp.log(2*mp.pi) - mp.mpf(1)/4*mp.log(2))
logdet_z_B2 = -(mp.mpf(3)/8*mp.log(6) + mp.mpf(3)/2*mp.log(2*mp.pi) - mp.mpf(1)/4*mp.log(2))
logdet_xi_G2 = -(mp.mpf(5)/2*mp.log(2*mp.pi) - mp.mpf(1)/2*mp.log(2) - mp.mpf(1)/2*mp.log(3))
logdet_z_G2 = -(mp.mpf(5)/12*mp.log(120) + mp.mpf(5)/2*mp.log(2*mp.pi) - mp.mpf(1)/2*mp.log(2) - mp.mpf(1)/2*mp.log(3))
print("xi_B2:  zeta(0)=3/8, zeta'(0)=3/2 ln(2pi)-1/4 ln2")
print("        log det =", mp.nstr(logdet_xi_B2,20), " det =", mp.nstr(mp.exp(logdet_xi_B2),20))
print("zeta_B2: log det =", mp.nstr(logdet_z_B2,20), " det =", mp.nstr(mp.exp(logdet_z_B2),20))
print("xi_G2:  zeta(0)=5/12, zeta'(0)=5/2 ln(2pi)-1/2 ln2-1/2 ln3")
print("        log det =", mp.nstr(logdet_xi_G2,20), " det =", mp.nstr(mp.exp(logdet_xi_G2),20))
print("zeta_G2: log det =", mp.nstr(logdet_z_G2,20), " det =", mp.nstr(mp.exp(logdet_z_G2),20))

# S_R and Z_Delta values at 0 and derivative, via known A, zeta at 0
# A_G2(0)=5/12, A_G2'(0)=xi_G2'(0)
# D(s)=(1+3^{-3s}) zeta(6s)
A0 = mp.mpf(5)/12
A0p = mp.mpf(5)/2*mp.log(2*mp.pi) - mp.mpf(1)/2*mp.log(2) - mp.mpf(1)/2*mp.log(3)
# zeta'(0)=-1/2 log(2pi), zeta(0)=-1/2
D0 = 2*(-mp.mpf(1)/2)
D0p = -3*mp.log(3)*(-mp.mpf(1)/2) + 2*6*(-mp.mpf(1)/2*mp.log(2*mp.pi))
SR0 = A0/D0
SR0p = (A0p*D0 - A0*D0p)/(D0**2)
print("S_R(0) =", mp.nstr(SR0,20), " (exact -5/12 =", mp.nstr(-mp.mpf(5)/12,20), ")")
print("S_R'(0) =", mp.nstr(SR0p,20),
      " predicted 1/2 ln2 -1/8 ln3 =", mp.nstr(mp.mpf(1)/2*mp.log(2)-mp.mpf(1)/8*mp.log(3),20))
# Z_Delta(0), Z_Delta'(0) known
print("Z_Delta(0) = -3/8, Z_Delta'(0) = -ln2/8 =", mp.nstr(-mp.log(2)/8,20))

# ---------------------------------------------------------------------------
# 4. Pole-lattice obstruction for Laplace-Beltrami spectral zeta
# ---------------------------------------------------------------------------
print("\n[4] Pole lattice obstruction")
print("xi_B2 positive poles: 1/2, 1/3 (spacing 1/6)")
print("xi_G2 positive poles: 1/3, 1/5 (spacing 2/15)")
print("Laplace-Beltrami on closed d-manifold: poles at d/2 - k, spacing 1.")
print("Thus B2 would require d=1 and no 1/3 pole; G2 would require d=2/3 non-integer.")
print("Obstruction: neither is the spectral zeta of a closed-manifold Laplace-Beltrami operator.")

# ---------------------------------------------------------------------------
# 5. Selberg scattering determinant: poles at rho/2 and scaled zeros rho/4, rho/6
# ---------------------------------------------------------------------------
print("\n[5] Selberg scattering determinant and scaled-zero test")
def phi_scat(s):
    # determinant of scattering matrix for PSL(2,Z)
    return mp.sqrt(mp.pi) * mp.gamma(s - mp.mpf(1)/2) * mp.zeta(2*s - 1) / (mp.gamma(s) * mp.zeta(2*s))

def inv_phi(s):
    return 1/phi_scat(s)

print("First nontrivial zeros rho = 1/2 + i gamma, and predicted poles:")
print(f"{'n':>2} {'gamma':>18} {'gamma/4':>18} {'gamma/6':>18} {'|1/phi(rho/2)|':>18}")
for n in range(1,6):
    rho = mp.zetazero(n)
    gamma = mp.im(rho)
    s0 = rho/2
    # evaluate 1/phi very near s0 to show zero
    val = abs(inv_phi(s0 + mp.mpf('1e-8')))
    print(f"{n:2d} {mp.nstr(gamma,15):>18} {mp.nstr(gamma/4,15):>18} "
          f"{mp.nstr(gamma/6,15):>18} {mp.nstr(val,6):>18}")

# derivative check at first zero
rho1 = mp.zetazero(1)
s0 = rho1/2
# derivative of g=1/phi at s0 using formula g'(s0)=Gamma(s0)*2 zeta'(rho)/(sqrt(pi)Gamma(s0-1/2)zeta(rho-1))
gprime_formula = (mp.gamma(s0) * 2 * mp.diff(mp.zeta, rho1)
                  / (mp.sqrt(mp.pi) * mp.gamma(s0 - mp.mpf(1)/2) * mp.zeta(rho1 - 1)))
gprime_numeric = mp.diff(inv_phi, s0)
print("\nDerivative of 1/phi at s0=rho1/2:")
print("  formula =", mp.nstr(gprime_formula,20))
print("  numeric =", mp.nstr(gprime_numeric,20))
print("  relative diff =", mp.nstr(abs(gprime_formula-gprime_numeric)/abs(gprime_formula),5))

# Verify linear vanishing of 1/phi near s0
print("\n|1/phi(rho1/2 + eps)| vs eps:")
for eps in [mp.mpf('1e-2'),mp.mpf('1e-3'),mp.mpf('1e-4'),mp.mpf('1e-5')]:
    print("  eps=", mp.nstr(eps,3), " |1/phi|=", mp.nstr(abs(inv_phi(s0+eps)),8))

# Verify that 1/zeta(4s) and 1/zeta(6s) have poles at rho/4, rho/6 (residue formula)
print("\nResidue check at s=rho/4 for 1/zeta(4s): predicted 1/(4 zeta'(rho))")
for n in [1,2,3]:
    rho = mp.zetazero(n)
    s = rho/4
    eps = mp.mpf('1e-12')
    numeric = eps / mp.zeta(4*(s+eps))
    predicted = 1/(4*mp.diff(mp.zeta, rho))
    print(f"n={n}: numeric~{mp.nstr(numeric,12)} predicted={mp.nstr(predicted,12)}")

print("\nDone.")
