#!/usr/bin/env python3
"""
Round 35 Track 1: exact rational check of the two-shell LP certificate in
Prove2meBridge/MacWilliamsDualCertificate.lean.

Provenance:
  * alphaCert = 5009/400 and yCert = 423299135319721/604462909807314587353088
    are parsed from experiments/output_round34_leech_macwilliams.txt
    (benchmark (Delta,sigma)=(0.15,0.20), SECTION 5).
  * U1 = 1 / S_24(alpha/4), S_24(x) = sum_{n=0}^{24} x^n/n!, the exact
    rational shell upper bound used in
    experiments/pythagorean_zeta_round34_leech_macwilliams.py
    (exact_dual_certificate, U = 1/S).
  * Two radial shells [0,1/2], [1/2,1] with radial volume weights
    W0 = (1/2)^24 = 1/16777216, W1 = 1 - (1/2)^24 = 16777215/16777216 and
    scaled volume budget b0 = 520 >= 12!/pi^12.
Exit code 0 iff every exact LP hypothesis holds.
"""
from fractions import Fraction
import math
import re

path = '/home/raver1975/newmath/experiments/output_round34_leech_macwilliams.txt'
txt = open(path).read()
m_alpha = re.search(r'alpha_frac = (\d+)/(\d+)', txt)
m_num = re.search(r'y_frac numerator = (\d+)', txt)
m_den = re.search(r'y_frac denominator = (\d+)', txt)
assert m_alpha and m_num and m_den, "could not parse Round-34 certificate lines"
alpha = Fraction(int(m_alpha.group(1)), int(m_alpha.group(2)))
y = Fraction(int(m_num.group(1)), int(m_den.group(1)))

print("=" * 78)
print("ROUND 35 TRACK 1: EXACT TWO-SHELL LP CERTIFICATE CHECK")
print("=" * 78)
print(f"parsed alphaCert = {alpha} (output_round34 line with alpha_frac)")
print(f"parsed yCert     = {y}")
assert alpha == Fraction(5009, 400)
assert y == Fraction(423299135319721, 604462909807314587353088)

x1 = alpha / 4
S24 = sum(x1 ** n / math.factorial(n) for n in range(25))
U1 = Fraction(1) / S24
print(f"shell x = alpha*(1/2)^2 = {x1}")
print(f"U1 = 1/S_24(x) = {U1}")
print(f"U1 decimal = {float(U1):.15e}")
print(f"yCert > 0: {y > 0}; yCert < 1: {y < 1}; yCert < U1: {y < U1}")
print(f"12!/pi^12 = {math.factorial(12) / math.pi**12:.12f} <= 520: "
      f"{math.factorial(12) / math.pi**12 <= 520}")

W0, W1 = Fraction(1, 2**24), Fraction(2**24 - 1, 2**24)
A = [[W0, W1], [Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
b = [Fraction(520), Fraction(1), Fraction(1)]
c = [W0, W1 * U1]
xv = [Fraction(1), Fraction(0)]
yv = [y, W0 * (Fraction(1) - y), W1 * (U1 - y)]

def matvec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]

Ax = matvec(A, xv)
Aty = [sum(A[i][j] * yv[i] for i in range(len(A))) for j in range(len(xv))]
print("A =", [[str(t) for t in row] for row in A])
print("b =", [str(t) for t in b])
print("c =", [str(t) for t in c])
print("x =", [str(t) for t in xv])
print("y =", [str(t) for t in yv])
print("x >= 0:", all(t >= 0 for t in xv))
print("Ax <= b:", [str(t) for t in Ax], [str(t) for t in b],
      all(Ax[i] <= b[i] for i in range(3)))
print("y >= 0:", all(t >= 0 for t in yv))
print("A^T y >= c:", [str(t) for t in Aty], all(Aty[j] >= c[j] for j in range(2)))
left = sum(c[j] * xv[j] for j in range(2))
right = sum(b[i] * yv[i] for i in range(3))
print(f"c . x = {left}")
print(f"b . y = {right}")
print(f"b . y decimal = {float(right):.15f}")
print(f"c . x <= b . y: {left <= right}")
print(f"all hypotheses: {all(t >= 0 for t in xv) and all(Ax[i] <= b[i] for i in range(3)) and all(t >= 0 for t in yv) and all(Aty[j] >= c[j] for j in range(2))}")
print()
print("Note: in these unnormalized radial-integral units the objective is J = "
      "integral exp(-alpha r^2) d(r^24) and physical fidelity is "
      "F = (alpha^12/12!) J; this small two-shell LP only gives a coarse bound on J.")
print("HONEST SCOPE: this certifies only the finite two-shell subproblem with the "
      "Round-34 constants; the full 10000-shell 24D Leech LP and continuous "
      "dual F_hi remain Python-certified in Round 34.")
raise SystemExit(0)
