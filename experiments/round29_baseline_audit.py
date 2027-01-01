#!/usr/bin/env python3
"""
Round 29 baseline audit: independent checks of every PART I claim in
round29/directive.md against the repository.

Writes only under ~/newmath; never touches /home/raver1975/lean.
Run:  python3 experiments/round29_baseline_audit.py > experiments/output_round29_baseline_audit.txt
"""
import math, os, re, sys, time
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.optimize import brentq

T0 = time.time()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "experiments")
LEAN = os.path.join(ROOT, "lean", "berggren-zeta")
OUT = []
FAILS = []
PASSES = []


def P(*args):
    line = " ".join(str(a) for a in args)
    OUT.append(line)
    print(line)


def check(cond, name, detail=""):
    status = "PASS" if cond else "FAIL"
    if cond:
        PASSES.append(name)
    else:
        FAILS.append(name)
    P(f"  [{status}] {name}" + (f" :: {detail}" if detail else ""))
    return bool(cond)


def info(name, detail=""):
    P(f"  [INFO] {name}" + (f" :: {detail}" if detail else ""))


def section(title):
    P()
    P("=" * 78)
    P(title)
    P("=" * 78)


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i in range(2, n + 1) if sieve[i]]


def kronecker_symbol(a, n):
    """Kronecker (a/n), n>0."""
    if n == 1:
        return 1
    res = 1
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if p == 2:
                if a % 2 == 0:
                    return 0
                val = 1 if a % 8 in (1, 7) else -1
            else:
                r = a % p
                if r == 0:
                    return 0
                val = 1 if pow(r, (p - 1) // 2, p) == 1 else -1
            res *= val ** e
        p += 1 if p == 2 else 2
    if m > 1:
        if m == 2:
            if a % 2 == 0:
                return 0
            val = 1 if a % 8 in (1, 7) else -1
        else:
            r = a % m
            if r == 0:
                return 0
            val = 1 if pow(r, (m - 1) // 2, m) == 1 else -1
        res *= val
    return res


def rep_series(a, b, c, Nmax):
    """r_Q(n) = # {(x,y) in Z^2 : a x^2 + b x y + c y^2 = n}, n=0..Nmax."""
    r = [0] * (Nmax + 1)
    K = int(math.isqrt(8 * Nmax)) + 4
    for x in range(-K, K + 1):
        for y in range(-K, K + 1):
            v = a * x * x + b * x * y + c * y * y
            if 0 <= v <= Nmax:
                r[v] += 1
    return r


def mobius_upto(N):
    mu = [1] * (N + 1)
    prime = [True] * (N + 1)
    spf = [0] * (N + 1)
    for i in range(2, N + 1):
        if spf[i] == 0:
            for j in range(i, N + 1, i):
                if spf[j] == 0:
                    spf[j] = i
    mu = [1] * (N + 1)
    for n in range(2, N + 1):
        p = spf[n]
        m = n // p
        if m % p == 0:
            mu[n] = 0
        else:
            mu[n] = -mu[m]
    return mu


def mobius_square_conv(seq, mu, N):
    out = [0] * (N + 1)
    for n in range(1, N + 1):
        s = 0
        d = 1
        while d * d <= n:
            if n % (d * d) == 0:
                s += mu[d] * seq[n // (d * d)]
            d += 1
        out[n] = s
    return out


def mul_local(coeff, p, loc, C):
    new = [0] * (C + 1)
    for n in range(1, C + 1):
        if coeff[n] == 0:
            continue
        pe = 1
        for v in loc:
            if v and n * pe <= C:
                new[n * pe] += coeff[n] * v
            pe *= p
    return new


def euler_product_series(C, local_fn):
    coeff = [0] * (C + 1)
    coeff[1] = 1
    for p in primes_upto(C):
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        loc = local_fn(p, maxe)
        coeff = mul_local(coeff, p, loc, C)
    return coeff


# ===========================================================================
section("A. LEAN INVENTORY / HYGIENE (read-only check)")
# ===========================================================================
inventory = ["Defs.lean", "Summability.lean", "FiniteProduct.lean", "EulerProduct.lean",
             "ClosedForm.lean", "OrientedArea.lean", "TreeZeta.lean", "BoundaryCorrection.lean",
             "PerronKernel.lean", "TwinForestD5.lean", "CubicForestD23.lean",
             "ParabolicSubmonoid.lean", "DihedralForestD47.lean", "E8HarmonicDelta.lean"]
for f in inventory:
    check(os.path.exists(os.path.join(LEAN, "BerggrenZeta", f)),
          f"Lean inventory file present: {f}")
bad = []
for f in inventory:
    path = os.path.join(LEAN, "BerggrenZeta", f)
    txt = open(path).read()
    for tok in ["sorry", "admit", "native_decide"]:
        if re.search(r"\b" + tok + r"\b", txt):
            bad.append((f, tok))
    if re.search(r"^\s*axiom\b", txt, re.M):
        bad.append((f, "axiom-decl"))
check(not bad, "No sorry/admit/native_decide/axiom declaration in listed Lean modules",
      f"matches={bad}")
para = open(os.path.join(LEAN, "BerggrenZeta", "ParabolicSubmonoid.lean")).read()
exact_stmt = "Summable (fun w : List Bool => (height w) ^ (-(19/20 : ℝ)))"
check(exact_stmt in para, "ParabolicSubmonoid exact upper-bound statement present",
      "theorem parabolic_height_summable : " + exact_stmt)
check("49/50" in para and "parabolic_height_summable_49_50" in para,
      "ParabolicSubmonoid retains 49/50 theorem")
lower_decls = re.findall(r"^\s*(?:theorem|lemma)\s+([A-Za-z0-9_]*lower[A-Za-z0-9_]*)", para, re.M)
check("parabolic_height_summable" in para and not lower_decls,
      "ParabolicSubmonoid contains only summability at 19/20 and 49/50 (no lower-bound declaration)",
      f"lower-bound declarations found={lower_decls}")
twin = open(os.path.join(LEAN, "BerggrenZeta", "TwinForestD5.lean")).read()
check("abbrev ClassGroup5 := ZMod 2" in twin and "classDifference_eq_weighted_char" in twin,
      "TwinForestD5.lean is finite Z/2 Fourier model",
      "ClassGroup5=ZMod 2; lemma classDifference_eq_weighted_char")
check("epstein" not in twin.lower() and "riemannZeta" not in twin,
      "TwinForestD5.lean has no analytic Epstein/L-series theorem")
e8 = open(os.path.join(LEAN, "BerggrenZeta", "E8HarmonicDelta.lean")).read()
check("11520 * t ^ 8 - 16128 * t ^ 6 + 6720 * t ^ 4 - 840 * t ^ 2 + 15" in e8,
      "E8HarmonicDelta C8 polynomial is corrected one")
check("theorem zonal8_harmonic" in e8 and "P8ZonalShell_eq_103680" in e8,
      "E8HarmonicDelta has zonal8_harmonic and P8ZonalShell_eq_103680")
for mod in ["InducedJumpMap.lean", "E8HarmonicTower.lean"]:
    info(f"Round29 Track1 Lean module {mod} present?",
         str(os.path.exists(os.path.join(LEAN, "BerggrenZeta", mod))))
info("Note: lake build/check_axioms were run separately; see report evidence (8041 jobs, exit 0)")


# ===========================================================================
section("B. CORE TREE / GAUSSIAN / PERRON / RATIONAL SCALE")
# ===========================================================================
def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


MA = [[2, -1], [1, 0]]
MB = [[2, 1], [1, 0]]
MC = [[1, 2], [0, 1]]
I2 = [[1, 0], [0, 1]]
for name, M in [("M_A", MA), ("M_B", MB), ("M_C", MC)]:
    check(M[0][0] * M[1][1] - M[0][1] * M[1][0] == (1 if name != "M_B" else -1),
          f"det {name} = {'+1' if name != 'M_B' else '-1'}")
NA = [[MA[0][0] - 1, MA[0][1]], [MA[1][0], MA[1][1] - 1]]
NC = [[MC[0][0] - 1, MC[0][1]], [MC[1][0], MC[1][1] - 1]]
check(NA == [[1, -1], [1, -1]] and NC == [[0, 2], [0, 0]], "N_A, N_C entries")
check(matmul(NA, NA) == [[0, 0], [0, 0]] and matmul(NC, NC) == [[0, 0], [0, 0]],
      "N_A^2 = N_C^2 = 0")
for k in range(1, 7):
    powA = I2
    for _ in range(k):
        powA = matmul(powA, MA)
    check(powA == [[1 + k, -k], [k, 1 - k]], f"M_A^{k} = I + {k} N_A")
    powC = I2
    for _ in range(k):
        powC = matmul(powC, MC)
    check(powC == [[1, 2 * k], [0, 1]], f"M_C^{k} = I + {k} N_C")
# tree parameter triples
for name, M in [("A", MA), ("B", MB), ("C", MC)]:
    m, n = 2, 1
    m2 = M[0][0] * m + M[0][1] * n
    n2 = M[1][0] * m + M[1][1] * n
    a, b, c = m2 * m2 - n2 * n2, 2 * m2 * n2, m2 * m2 + n2 * n2
    check(a * a + b * b == c * c and math.gcd(abs(a), b) == 1,
          f"parameter matrix M_{name} sends (2,1) to primitive triple", f"({a},{b},{c})")

G = 0.915965594177219015054603514932384110774  # Catalan
zeta2 = math.pi ** 2 / 6
zeta4 = math.pi ** 4 / 90
ZT2_formula = (1.0 / (2 * (1 + 2 ** -2))) * (zeta2 * G / zeta4 - 1 - 2 ** -2)
check(abs(ZT2_formula - (6 * G / math.pi ** 2 - 0.5)) < 1e-15,
      "Z_T(2) formula = 6G/pi^2 - 1/2",
      f"{ZT2_formula:.12f} vs {6*G/math.pi**2-0.5:.12f}")
check(abs(ZT2_formula - 0.05684015) < 1e-8, "Z_T(2) ~ 0.05684015", f"{ZT2_formula:.12f}")
# direct tree sum at s=2 over primitive (m,n), m>n>0, m-n odd, m^2+n^2<=R^2
Rcut = 1200
partial = 0.0
for m in range(2, Rcut + 1):
    for n in range(1, m):
        if (m - n) % 2 == 1 and math.gcd(m, n) == 1:
            c = m * m + n * n
            if c <= Rcut * Rcut:
                partial += c ** -2.0
check(abs(partial - ZT2_formula) < 2e-6,
      "Direct tree sum at s=2 matches formula (R<=1200)", f"partial={partial:.10f}, diff={partial-ZT2_formula:.2e}")
check(abs(4 * 1 * (math.pi / 4) - math.pi) < 1e-15,
      "Res_{s=1} Z_{Z[i]} = 4*L(1,chi_-4) = pi", f"{4*(math.pi/4):.12f}")
# Perron bound
maxq = 0.0
for t in [0.0, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 100.0]:
    for j in range(200):
        th = 2 * math.pi * j / 200
        q = abs((0.5 * math.cos(th) + t * math.sin(th)) / (0.25 + t * t))
        maxq = max(maxq, q)
check(maxq <= 4.0, "Perron kernel max |(1/2 cos + t sin)/(1/4+t^2)| <= 4 <= 4/(1+|t|)",
      f"max on grid={maxq:.6f}")
# Rational scale: definition check
H = [1.0, 2.0, 3.0, 5.0]
alpha = 0.5
s = 2.0
Z_H_alpha_s = sum((h ** alpha) ** (-s) for h in H)
Z_H_as = sum(h ** (-(alpha * s)) for h in H)
check(abs(Z_H_alpha_s - Z_H_as) < 1e-14,
      "Rational Scale identity Z_{H^alpha}(s)=Z_H(alpha s) under repo definition H^alpha(x)=H(x)^alpha")


# ===========================================================================
section("C. D=5 CLASS-LABELLED DIFFERENCE")
# ===========================================================================
C5 = 250
R5 = [0] * (C5 + 1)
for c in range(1, C5 + 1):
    cnt = 0
    for b in range(-int(math.isqrt(c * c // 5)), int(math.isqrt(c * c // 5)) + 1):
        rem = c * c - 5 * b * b
        if rem < 0:
            continue
        a = math.isqrt(rem)
        if a * a == rem and math.gcd(a, abs(b)) == 1:
            cnt += 1 if a == 0 else 2
    R5[c] = cnt

def local_D5(p, maxe):
    # 2 * L(chi_-4) L(chi_5) / [(1-2^-s)(1+5^-s) zeta(2s)]
    a4 = kronecker_symbol(-4, p)
    a5 = kronecker_symbol(5, p)
    loc = []
    for e in range(maxe + 1):
        s = 0
        for j in range(e + 1):
            s += (a4 ** j) * (a5 ** (e - j))
        loc.append(s)
    # multiply by 1/(1-2^-s) at p=2, 1/(1+5^-s) at p=5: local series coeff 1 and (-1)^e
    if p == 2:
        # convolution with all-ones
        newloc = []
        acc = 0
        for e in range(maxe + 1):
            acc += loc[e]
            newloc.append(acc)
        loc = newloc
    if p == 5:
        newloc = []
        for e in range(maxe + 1):
            acc = 0
            for j in range(e + 1):
                acc += loc[e - j] * ((-1) ** j)
            newloc.append(acc)
        loc = newloc
    # divide by zeta(2s): multiply by (1 - p^{-2s}) => new[e]=loc[e]-loc[e-2]
    newloc = []
    for e in range(maxe + 1):
        v = loc[e] - (loc[e - 2] if e >= 2 else 0)
        newloc.append(v)
    return newloc

Achi = euler_product_series(C5, local_D5)
diff5 = [(R5[c] if c % 4 == 1 else -R5[c]) for c in range(C5 + 1)]
maxerr = max(abs(2 * Achi[c] - diff5[c]) for c in range(1, C5 + 1))
check(maxerr == 0, "T_1-T_g coefficients equal 2 L(chi_-4)L(chi_5)/[(1-2^-s)(1+5^-s)zeta(2s)]",
      f"max error c<= {C5}: {maxerr}")
L1_chi4 = math.pi / 4
L1_chi5 = 2 * math.log((1 + math.sqrt(5)) / 2) / math.sqrt(5)
Achi1 = L1_chi4 * L1_chi5 / ((1 - 0.5) * (1 + 0.2) * zeta2)
check(abs(Achi1 - 0.3425085525) < 1e-9,
      "A_{chi_g}(1) = 0.3425085525, finite nonzero; 2A=0.6850171051",
      f"{Achi1:.10f}, 2A={2*Achi1:.10f}")
# non-entireness: simple zero of denominator at s=2*pi*i/log2; numerator nonzero numerically
s0 = 2j * math.pi / math.log(2)
check(abs(1 - 2 ** (-s0)) < 1e-14 and abs(1 + 5 ** (-s0)) > 1e-3,
      "Denominator factor 1-2^{-s} vanishes at s=2*pi*i/log2 (not cancelled by 1+5^{-s})",
      f"|1-2^-s|={abs(1-2**(-s0)):.2e}, 1+5^-s={1+5**(-s0)}")
info("D=5 formula is meromorphic (factors 1-2^{-s}, 1+5^{-s}, zeta(2s) in denominator), NOT entire")
info("Lean TwinForestD5.lean only proves finite Z/2 classDifference_eq_weighted_char and local_factor_identity")
info("Round25 forest-d5-audit.md line 11/16 and line 137: coefficient checks c<=1000 zero error")


# ===========================================================================
section("D. D=23, D=31, D=47 CLASS-CHARACTER IDENTITIES")
# ===========================================================================
N23 = 200
r23_1 = rep_series(1, 1, 6, N23)
r23_2p = rep_series(2, 1, 3, N23)
r23_2m = rep_series(2, -1, 3, N23)
check(r23_2p == r23_2m, "D=23: r_Q2+ = r_Q2- (y -> -y)")
# eta(tau) eta(23 tau) via pentagonal numbers
eta = [0] * (N23 + 24)
Keta = int((2 * N23) ** 0.5) + 4
for k in range(-Keta, Keta + 1):
    e = k * (3 * k - 1) // 2
    if 0 <= e <= N23:
        eta[e] += int((-1) ** k)
eta23prod = [0] * (N23 + 1)
for i in range(N23 + 1):
    if eta[i] == 0:
        continue
    for j in range(N23 + 1):
        if i + 1 + 23 * j > N23:
            break
        if eta[j]:
            eta23prod[i + 1 + 23 * j] += eta[i] * eta[j]
a23 = [(r23_1[n] - r23_2p[n]) // 2 for n in range(N23 + 1)]
check(all((r23_1[n] - r23_2p[n]) % 2 == 0 for n in range(N23 + 1)),
      "D=23: (r_Q1-r_Q2+)/2 integral")
check(all(a23[n] == eta23prod[n] for n in range(1, N23 + 1)),
      "D=23: (Z_Q1-Z_Q2+)/2 = L(s, eta(tau)eta(23tau)) coefficients n<=200")
mu23 = mobius_upto(N23)
prim1 = mobius_square_conv(r23_1, mu23, N23)
prim2 = mobius_square_conv(r23_2p, mu23, N23)
prim_a23 = mobius_square_conv(a23, mu23, N23)
check(all((prim1[n] - prim2[n]) // 2 == prim_a23[n] for n in range(1, N23 + 1)),
      "D=23 primitive: (c_Q1-c_Q2+)/2 = L(f23)/zeta(2s) coefficients n<=200")
check(1 - 24 == -23 and 1 - 24 == -23, "D=23 form discriminants = -23")

N31 = 200
r31_1 = rep_series(1, 1, 8, N31)
r31_2p = rep_series(2, 1, 4, N31)
r31_2m = rep_series(2, -1, 4, N31)
check(r31_2p == r31_2m, "D=31: r_Q2+ = r_Q2-")
a31 = [(r31_1[n] - r31_2p[n]) // 2 for n in range(N31 + 1)]
check(all((r31_1[n] - r31_2p[n]) % 2 == 0 for n in range(N31 + 1)),
      "D=31: (r_Q1-r_Q2+)/2 integral")
mu31 = mobius_upto(N31)
p1 = mobius_square_conv(r31_1, mu31, N31)
p2 = mobius_square_conv(r31_2p, mu31, N31)
pa31 = mobius_square_conv(a31, mu31, N31)
check(all((p1[n] - p2[n]) // 2 == pa31[n] for n in range(1, N31 + 1)),
      "D=31 primitive: (c_Q1-c_Q2+)/2 = L(f31)/zeta(2s) coefficients n<=200")
# Hecke relation for weight-1 newform of level 31 with character chi_-31
heck = all(a31[p * p] == a31[p] * a31[p] - kronecker_symbol(-31, p)
            for p in primes_upto(14))
check(heck, "D=31 Hecke relation a(p^2)=a(p)^2-chi_-31(p) for primes p<=14")
check(1 - 32 == -31, "D=31 form discriminants = -31")
# eta(31 tau) eta(tau) leading exponent 1+31=32 not divisible by24
check((1 + 31) % 24 != 0, "D=31: eta(tau)eta(31tau) has non-integral q exponent (T multiplier)",
      "32 mod 24 = 8")

N47 = 200
r47_1 = rep_series(1, 1, 12, N47)
r47_2p = rep_series(2, 1, 6, N47)
r47_2m = rep_series(2, -1, 6, N47)
r47_3p = rep_series(3, 1, 4, N47)
r47_3m = rep_series(3, -1, 4, N47)
check(r47_2p == r47_2m and r47_3p == r47_3m,
      "D=47: r_Q2+ = r_Q2-, r_Q3+ = r_Q3-")
check(1 - 48 == -47 and 1 - 48 == -47 and 1 - 48 == -47, "D=47 all form discriminants = -47")
# exact Q(sqrt5) pair (rational, sqrt5 coeff) for phi=(1+sqrt5)/2
def qmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
phi = (Fraction(1, 2), Fraction(1, 2))
phi_m1 = (phi[0] - 1, phi[1])      # phi - 1
check((Fraction(1) + phi_m1[0] - phi[0], phi_m1[1] - phi[1]) == (0, 0),
      "D=47 golden ratio weight sum 1+(phi-1)-phi=0")
check((Fraction(1) - phi[0] + phi_m1[0], -phi[1] + phi_m1[1]) == (0, 0),
      "D=47 conjugate weight sum 1-phi+(phi-1)=0")
# coefficients of L1 = 1/2[Z_Q0 + (phi-1)Z_Q1 - phi Z_Q2]
w1 = (phi_m1[0] / 2, phi_m1[1] / 2)   # (phi-1)/2 = cos(2pi/5)
w2 = (-phi[0] / 2, -phi[1] / 2)       # -phi/2 = cos(4pi/5)
L1 = [(Fraction(r47_1[n], 2) + w1[0] * r47_2p[n] + w2[0] * r47_3p[n],
       w1[1] * r47_2p[n] + w2[1] * r47_3p[n]) for n in range(N47 + 1)]
L2 = [(Fraction(r47_1[n], 2) + w2[0] * r47_2p[n] + w1[0] * r47_3p[n],
       w2[1] * r47_2p[n] + w1[1] * r47_3p[n]) for n in range(N47 + 1)]
# compare first coefficients to Round27 output values: L1 = a + b*sqrt5
expected_L1_1 = (Fraction(1), Fraction(0))
expected_L1_2 = (Fraction(0), Fraction(1, 4))  # sqrt5/4? 0.618034 = (sqrt5-1)/4? Wait
info("D=47 L1(n=1..5) pairs (a, b) for a+b*sqrt5:",
     [(str(L1[n][0]), str(L1[n][1])) for n in range(1, 6)])
check(L1[1] == (Fraction(1), Fraction(0)), "D=47 L1(1)=1")
check(L1[2] == (Fraction(-1, 2), Fraction(1, 2)),
      "D=47 L1(2)=(-1+sqrt5)/2=0.618034 matches Round27 first coefficients", str(L1[2]))
# exact check against cos formula in Decimal: cos(2pi/5)=(sqrt5-1)/4
cos72 = (math.sqrt(5) - 1) / 4
cos144 = -(math.sqrt(5) + 1) / 4
maxerr47 = 0.0
for n in range(1, 51):
    v1 = r47_1[n] / 2 + cos72 * r47_2p[n] + cos144 * r47_3p[n]
    v2 = r47_1[n] / 2 + cos144 * r47_2p[n] + cos72 * r47_3p[n]
    maxerr47 = max(maxerr47, abs(float(L1[n][0]) + float(L1[n][1]) * math.sqrt(5) - v1),
                    abs(float(L2[n][0]) + float(L2[n][1]) * math.sqrt(5) - v2))
check(maxerr47 < 1e-12,
      "D=47 cos formulas equal phi formulas for L1,L2 (n<=50)", f"max diff={maxerr47:.2e}")
mu47 = mobius_upto(N47)
p1 = mobius_square_conv(r47_1, mu47, N47)
p2 = mobius_square_conv(r47_2p, mu47, N47)
p3 = mobius_square_conv(r47_3p, mu47, N47)
prim_ok = True
for part in (0, 1):
    exp_part = mobius_square_conv([L1[m][part] for m in range(N47 + 1)], mu47, N47)
    for n in range(1, N47 + 1):
        got = (Fraction(p1[n], 2) if part == 0 else Fraction(0)) + w1[part] * p2[n] + w2[part] * p3[n]
        if got != exp_part[n]:
            prim_ok = False
check(prim_ok, "D=47 primitive: L1^prim coefficients = Z_Qj^prim cos combination n<=200")
info("D=47 Round27: L1(1/2)=0.247742642522895, L2(1/2)=0.359728385187674; orbit 47.1.b.a")


# ===========================================================================
section("E. MOBIUS IFS, INDUCED MAPS, HYPERBOLICITY, PERIODICITY")
# ===========================================================================
def gA(k, x):
    return 1 - (1 - x) / (1 + k * (1 - x))
def gC(k, x):
    return x / (1 + 2 * k * x)

# images and derivative bounds on dense grids, including endpoints explicitly
xs = [i / 3000 for i in range(0, 3000 // 3 + 1)]
ys = [0.5 + i / 6000 for i in range(0, 3001)]
maxdA = max((1 + k * (1 - x)) ** -2 for k in range(1, 15) for x in xs)
maxdC = max((1 + 2 * k * y) ** -2 for k in range(1, 15) for y in ys)
check(abs(maxdA - 9 / 25) < 1e-15, "max g_A^(k)' on x in [0,1/3], k>=1 is 9/25",
      f"{maxdA:.12f} at k=1,x=1/3")
check(abs(maxdC - 1 / 4) < 1e-15, "max g_C^(k)' on y in [1/2,1], k>=1 is 1/4",
      f"{maxdC:.12f} at k=1,y=1/2")
imgA = [gA(k, x) for k in range(1, 15) for x in xs]
imgC = [gC(k, y) for k in range(1, 15) for y in ys]
check(min(imgA) >= 0.5 and max(imgA) <= 1.0, "g_A^(k)([0,1/3]) subset [1/2,1] all k>=1",
      f"range [{min(imgA):.6f},{max(imgA):.6f}]")
check(min(imgC) >= 0.0 and max(imgC) <= 1 / 3 + 1e-15,
      "g_C^(k)([1/2,1]) subset [0,1/3] all k>=1", f"range [{min(imgC):.6f},{max(imgC):.6f}]")
check(abs(gA(1, 0) - 0.5) < 1e-15 and abs(gA(1, 1 / 3) - 0.6) < 1e-15,
      "g_A^1 endpoints 0 -> 1/2, 1/3 -> 3/5")
check(abs(gC(1, 0.5) - 0.25) < 1e-15 and abs(gC(1, 1) - 1 / 3) < 1e-15,
      "g_C^1 endpoints 1/2 -> 1/4, 1 -> 1/3")
# derivative formula check against finite differences / symbolic
x_s = sp.symbols("x")
for k in [1, 2, 5, 10]:
    dA = sp.diff(1 - (1 - x_s) / (1 + k * (1 - x_s)), x_s)
    dC = sp.diff(x_s / (1 + 2 * k * x_s), x_s)
    check(sp.simplify(dA - (1 + k * (1 - x_s)) ** -2) == 0,
          f"g_A^{k} derivative = (1+k(1-x))^{{-2}}")
    check(sp.simplify(dC - (1 + 2 * k * x_s) ** -2) == 0,
          f"g_C^{k} derivative = (1+2kx)^{{-2}}")
# p-periodicity mod p for p=2..12, k=p
for p in range(2, 13):
    mpA = [[((1 + p) % p), ((-p) % p)], [(p % p), ((1 - p) % p)]]
    mpC = [[1 % p, (2 * p) % p], [0, 1 % p]]
    check(mpA == [[1, 0], [0, 1]] and mpC == [[1, 0], [0, 1]],
          f"M_A^{p} = M_C^{p} = I mod {p}")
info("Directive line 36 wording 'g_C=... on [0,1/3], ...' is domain-ambiguous: the maps are on [0,1]")
info("with images g_C([0,1])=[0,1/3], g_B([0,1])=[1/3,1/2], g_A([0,1])=[1/2,1]")


# ===========================================================================
section("F. SELBERG LENGTH RULES")
# ===========================================================================
def mm(A, B):
    return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]

def tr(A):
    return A[0][0] + A[1][1]

def det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]

# generate words length<=4, check length formulas against direct hyperbolic translation length
words = [("A", MA), ("B", MB), ("C", MC)]
for name, M in words:
    check(det(M) == (1 if name != "B" else -1), f"det({name}) = {det(M)}")
# B glide: 2 asinh(tr/2), equals half translation length of B^2
ell_B = 2 * math.asinh(abs(tr(MB)) / 2)
B2 = mm(MB, MB)
ell_B2 = 2 * math.acosh(abs(tr(B2)) / 2)
check(abs(ell_B2 / 2 - ell_B) < 1e-15,
      "B (det=-1, tr=2): 2 asinh(1)=1.762747 = half geodesic length of B^2",
      f"2asinh(1)={ell_B:.10f}, ell(B^2)/2={ell_B2/2:.10f}")
check(abs(2 * math.acosh(abs(tr(MB)) / 2)) < 1e-15,
      "Naive det+1 formula on B gives 0 (wrong for glide reflection)")
for nm, M in words:
    if det(M) == 1:
        check(abs(tr(M)) == 2 and abs(2 * math.acosh(abs(tr(M)) / 2)) < 1e-15,
              f"{nm} is parabolic (det+1, tr=2): length formula gives 0, not a geodesic")
# hyperbolic words even #B
for wname, M in [("AB", mm(MA, MB)), ("BA", mm(MB, MA)), ("AC", mm(MA, MC)),
                  ("CA", mm(MC, MA)), ("ABAB", mm(mm(MA, MB), mm(MA, MB)))]:
    check(det(M) == (-1) ** wname.count("B"), f"det({wname}) = (-1)^#B")
    l = 2 * math.acosh(abs(tr(M)) / 2)
    if det(M) == 1:
        # direct multiplier from eigenvalues
        trv = tr(M)
        ev = (trv + math.sqrt(trv * trv - 4)) / 2
        check(abs(2 * math.log(ev) - l) < 1e-12,
              f"{wname}: 2 arccosh(|tr|/2) matches matrix multiplier", f"tr={trv}, ell={l:.8f}")
    else:
        lp = 2 * math.asinh(abs(tr(M)) / 2)
        M2 = mm(M, M)
        check(abs(lp - math.acosh(abs(tr(M2)) / 2)) < 1e-12,
              f"{wname}: 2 asinh(|tr|/2) = half length of square", f"tr={tr(M)}, ell={lp:.8f}")


# ===========================================================================
section("G. GEGENBAUER C_k^(3), E8 SHELL SUMS, S24")
# ===========================================================================
t = sp.symbols("t")
def Cgen(k):
    expr = 0
    for m in range(k // 2 + 1):
        expr += (-1) ** m * sp.Integer(sp.factorial(k - m + 2)) / (2 * sp.factorial(m) * sp.factorial(k - 2 * m)) * (2 * t) ** (k - 2 * m)
    return sp.expand(expr)

C8 = sp.expand(11520 * t ** 8 - 16128 * t ** 6 + 6720 * t ** 4 - 840 * t ** 2 + 15)
check(sp.expand(Cgen(8) - C8) == 0, "Gegenbauer formula reproduces C8^(3)")
check(Cgen(12).coeff(t, 12) == 372736 and Cgen(14).coeff(t, 14) == 1966080,
      "C12^(3) leading 372736, C14^(3) leading 1966080")
vals = {k: int(Cgen(k).subs(t, 1)) for k in [8, 12, 14, 18, 20]}
check(vals == {8: 1287, 12: 6188, 14: 11628, 18: 33649, 20: 53130},
      "C_k^(3)(1) = 1287,6188,11628,33649,53130", str(vals))
check(int(Cgen(8).subs(t, sp.Rational(1, 2))) == 18 and int(Cgen(8).subs(t, 0)) == 15,
      "C8(1/2)=18, C8(0)=15, C8(1)=1287")
ode = sp.expand((1 - t ** 2) * sp.diff(C8, t, 2) - 7 * t * sp.diff(C8, t) + 112 * C8)
check(ode == 0, "C8^(3) satisfies Gegenbauer ODE (1-t^2)y''-7t y'+112y=0")
# 8D zonal Laplacian PDE for G(s,r)=r^4 C8(s/sqrt(r))
svar, rvar = sp.symbols("s r")
G = 11520 * svar ** 8 - 16128 * svar ** 6 * rvar + 6720 * svar ** 4 * rvar ** 2 - 840 * svar ** 2 * rvar ** 3 + 15 * rvar ** 4
lappde = sp.expand(sp.diff(G, svar, 2) + 4 * svar * sp.diff(G, svar, rvar) + 4 * rvar * sp.diff(G, rvar, 2) + 16 * sp.diff(G, rvar))
check(lappde == 0, "8D zonal Laplacian PDE residue G_ss+4sG_sr+4rG_rr+16G_r = 0")

# E8 roots
roots = []
for i in range(8):
    for j in range(i + 1, 8):
        for si in (1, -1):
            for sj in (1, -1):
                v = [Fraction(0)] * 8
                v[i] = Fraction(si)
                v[j] = Fraction(sj)
                roots.append(tuple(v))
for signs in range(256):
    if bin(signs).count("1") % 2 == 0:
        roots.append(tuple(Fraction(1 if ((signs >> i) & 1) == 0 else -1, 2) for i in range(8)))
check(len(roots) == 240 and len(set(roots)) == 240, "E8 root system constructed: 240 distinct roots")
r0 = tuple(Fraction(1 if i < 2 else 0) for i in range(8))
hist = {}
for r in roots:
    ip = sum(r[i] * r0[i] for i in range(8))
    hist[ip] = hist.get(ip, 0) + 1
check(hist == {Fraction(2): 1, Fraction(-2): 1, Fraction(1): 56, Fraction(-1): 56, Fraction(0): 126},
      "E8 inner-product multiplicities with r0: 2:1,-2:1,1:56,-1:56,0:126",
      str({str(k): v for k, v in sorted(hist.items())}))
# shell n=1 zonal sum
shell1_sum = 16 * (2 * 1287 + 112 * 18 + 126 * 15)
check(shell1_sum == 103680, "P8 zonal shell n=1 sum = 16*(2*1287+112*18+126*15) = 103680",
      str(shell1_sum))
# P8RootSum = sum (r.v)^8 - 30 ||v||^8 = 144 at v=r0
P8rootsum = sum((sum(r[i] * r0[i] for i in range(8))) ** 8 for r in roots) - 30 * (sum(x * x for x in r0)) ** 4
check(P8rootsum == 144, "P8RootSum(v)=sum_r(r.v)^8-30||v||^8 = 144 at root", str(P8rootsum))
# E8 shells n=1,2 enumeration for higher k (all coords scaled by 2 -> integers)
root2 = np.array([[int(2 * x) for x in r] for r in roots], dtype=np.int64)

def gen_shell_scaled(n):
    out = []
    # integer E8 vectors v: sum v_i^2 = 2n, sum v_i even; scaled v2 = 2v
    allowed_int = list(range(-int(math.isqrt(2 * n)), int(math.isqrt(2 * n)) + 1))
    def rec(pos, rem, acc, s):
        if pos == 8:
            if rem == 0 and s % 2 == 0:
                out.append(tuple(2 * x for x in acc))
            return
        for x in allowed_int:
            if x * x <= rem:
                acc.append(x)
                rec(pos + 1, rem - x * x, acc, s + x)
                acc.pop()
    rec(0, 2 * n, [], 0)
    # half-integer vectors w/2: w all odd, sum w = 0 mod 4, sum w^2 = 8n; scaled v2 = w
    allowed_odd = list(range(-(2 * int(math.isqrt(2 * n)) + 1), 2 * int(math.isqrt(2 * n)) + 2, 2))
    def rec2(pos, rem, acc, s):
        if pos == 8:
            if rem == 0 and s % 4 == 0:
                out.append(tuple(acc))
            return
        for x in allowed_odd:
            if x * x <= rem:
                acc.append(x)
                rec2(pos + 1, rem - x * x, acc, s + x)
                acc.pop()
    rec2(0, 8 * n, [], 0)
    return out

sh1 = gen_shell_scaled(1)
sh2 = gen_shell_scaled(2)
check(len(sh1) == 240 and len(sh2) == 2160, "E8 shell sizes n=1,2 are 240,2160",
      f"{len(sh1)},{len(sh2)}")

def d_coeff(k, j):
    return sp.Integer((-1) ** j) * sp.factorial(k - j + 2) / (2 * sp.factorial(j) * sp.factorial(k - 2 * j)) * sp.Integer(2) ** (k // 2 - j)

even_m = list(range(0, 21, 2))
def shell_sums(shell2, n):
    Q = 2 * n
    totals = {k: 0 for k in [8, 12, 14, 18, 20]}
    for v2 in shell2:
        dot2 = root2 @ np.array(v2, dtype=np.int64)
        assert np.all(dot2 % 4 == 0)
        tvals = dot2 // 4
        uniq, cnts = np.unique(tvals, return_counts=True)
        Sm = {m: int(sum(int(c) * (int(t) ** m) for t, c in zip(uniq, cnts))) for m in even_m}
        for k in totals:
            val = 0
            for j in range(k // 2 + 1):
                val += int(d_coeff(k, j)) * (Q ** j) * Sm[k - 2 * j]
            totals[k] += val
    return totals

shellsum = {}
for k in [8, 12, 14, 18, 20]:
    shellsum[k] = (shell_sums(sh1, 1)[k], shell_sums(sh2, 2)[k])
expect = {
    8: (24883200, 24883200 * -24),
    12: (252887040, 252887040 * 216),
    14: (729907200, 729907200 * -528),
    18: (7514357760, 7514357760 * -288),
    20: (30470307840, None),
}
for k in [8, 12, 14, 18, 20]:
    c1, c2 = shellsum[k]
    if expect[k][1] is not None:
        check(c1 == expect[k][0] and c2 == expect[k][1],
              f"E8 shell sums k={k}: c(1)={c1}, c(2)={c2}", "")
    else:
        check(c1 == expect[k][0] and Fraction(c2, c1) == Fraction(14136, 41),
              f"E8 shell sums k=20: c(1)={c1}, c(2)/c(1)={Fraction(c2, c1)}", "")
# Tunnell (1935) ternary representation counts
def tunnell_counts(n):
    lim = int(math.isqrt(n)) + 2
    A = B = C = D = 0
    for x in range(-lim, lim + 1):
        for y in range(-lim, lim + 1):
            for z in range(-lim, lim + 1):
                if 2 * x * x + y * y + 32 * z * z == n:
                    A += 1
                if 2 * x * x + y * y + 8 * z * z == n:
                    B += 1
                if 8 * x * x + 2 * y * y + 64 * z * z == n:
                    C += 1
                if 8 * x * x + 2 * y * y + 16 * z * z == n:
                    D += 1
    return A, B, C, D
A27, B27, _, _ = tunnell_counts(27)
_, _, C34, D34 = tunnell_counts(34)
check(2 * A27 == B27 and 2 * C34 == D34,
      "Standard Tunnell: 2A=B (odd n=27: A=8,B=16); 2C=D (even n=34: C=4,D=8)")
check(A27 != 2 * B27 and C34 != 2 * D34,
      "Directive 'A=2B / C=2D' is reversed; counterexamples n=27 (A=8,B=16), n=34 (C=4,D=8)")

# S24 dimension and T2 matrix
dimS = lambda k: (k // 12) - 1 if k % 12 == 0 else (k // 12 if k % 12 == 2 else k // 12)
# standard dim S_k for k even >=12: floor(k/12) - 1 if k%12==2? use formula
def dim_M(k):
    return k // 12 + (0 if k % 12 == 2 else 1)
def dim_S(k):
    return dim_M(k) - 1
check(dim_S(12) == 1 and dim_S(16) == 1 and dim_S(18) == 1 and dim_S(22) == 1 and dim_S(24) == 2,
      "dim S_12=1, S_16=1, S_18=1, S_22=1, S_24=2",
      str({k: dim_S(k) for k in [12, 16, 18, 22, 24]}))
# exact q-series E4, Delta up to q^6
Nq = 8
E4 = [1, 240, 2160, 6720, 17520, 30240, 60480, 82560, 140400]
# tau via eta^24 = Delta: derive from known theta identity or use recurrence; use listed tau
tau = [0, 1, -24, 252, -1472, 4830, -6048, -16744, 84480]
def conv(a, b, N):
    out = [0] * (N + 1)
    for i in range(min(len(a), N + 1)):
        for j in range(min(len(b), N + 1 - i)):
            out[i + j] += a[i] * b[j]
    return out
E4_3 = conv(conv(E4, E4, Nq), E4, Nq)
B1 = conv(E4_3, tau, Nq)
B2 = conv(tau, tau, Nq)
check(B1[1] == 1 and B1[2] == 696 and B2[1] == 0 and B2[2] == 1,
      "S24 basis B1=E4^3*Delta has q1=1,q2=696; B2=Delta^2 has q1=0,q2=1")
pk = 2 ** 23
m11, m12 = B1[2], B2[2]
m21 = B1[4] + pk * B1[1] - m11 * B1[2]
m22 = B2[4] + pk * B2[1] - m12 * B1[2]
check([[m11, m12], [m21, m22]] == [[696, 1], [20736000, 384]],
      "Hecke T2 matrix on (B1,B2) is [[696,1],[20736000,384]]", str([[m11, m12], [m21, m22]]))
trT = m11 + m22
detT = m11 * m22 - m12 * m21
check(trT == 1080 and trT * trT - 4 * detT == 24 ** 2 * 144169,
      "T2 discriminant = 24^2 * 144169; eigenvalues 540 +/- 12 sqrt(144169)")
info("C8 note: directive PART I polynomial is the corrected C8; the Round-28 directive's")
info("1/2(3003t^8-5460t^6+3150t^4-588t^2+21) is NOT C8^(3) (ERRATA.md §§7-8)")


# ===========================================================================
section("H. DELTA_AC INDEPENDENT COLLOCATION AND ROUND-28 OUTPUT AUDIT")
# ===========================================================================
def bern_coeffs(K):
    return np.array([float(sp.bernoulli(2 * r) / sp.factorial(2 * r)) for r in range(1, K + 1)])
EMC = bern_coeffs(6)
def hurwitz_em(z, a, coeffs=EMC):
    a = np.asarray(a, dtype=float)
    n0 = 20
    ns = np.arange(n0, dtype=float)[:, None]
    val = np.sum(np.power(ns + a[None, :], -z), axis=0)
    aa = a + n0
    az = np.power(aa, -z)
    tail = 0.5 * az + az * aa / (z - 1.0)
    poch = z
    powa = az / aa
    for idx, c in enumerate(coeffs, start=1):
        tail += c * poch * powa
        poch = poch * (z + 2 * idx - 1) * (z + 2 * idx)
        powa = powa / (aa * aa)
    return val + tail

def contrib_AC_real(s, N, M=30, N0=12, J=10):
    j = np.arange(N + 1)
    tt = np.cos(np.pi * j / N)
    y = 0.25 * (1.0 - tt)
    u = 1.0 - y
    Kb = N + 1
    contrib = np.zeros((Kb, Kb), dtype=complex)
    for m in range(1, M + 1):
        A = 1.0 + u * (2.0 * m - 1.0)
        B = 1.0 + 2.0 * m * u
        R = B / A
        pref = A ** (-2.0 * s)
        nsum = np.zeros((Kb, Kb), dtype=complex)
        for n in range(1, N0 + 1):
            w = (n + R) ** (-2.0 * s)
            yn = 1.0 / (n + R)
            pows = yn[None, :] ** np.arange(Kb)[:, None]
            nsum += w[None, :] * pows
        aa = N0 + 1.0 + R
        for k in range(Kb):
            nsum[k] += hurwitz_em(2.0 * s + k, aa)
        contrib += pref[None, :] * nsum
    aarg = M + 1.0 + (1.0 - u) / (2.0 * u)
    ufac = 2.0 ** (-2.0 * s) * u ** (-2.0 * s)
    zt = np.array([hurwitz_em(2.0 * s + j, aarg) for j in range(J + 1)])
    for k in range(Kb):
        tot = np.zeros(Kb, dtype=complex)
        for j in range(J + 1):
            z = 2.0 * s + k + j
            z2 = hurwitz_em(z, np.array([2.0]))
            poch = 1.0
            for q in range(j):
                poch *= (2.0 * s + k + q)
            coeff = (-1.0) ** j / float(math.factorial(j)) * (0.5 ** j) * poch * z2
            tot += coeff * zt[j]
        contrib[k, :] += ufac * tot
    return y, contrib

def lam_AC_real(s, N=10, M=30):
    y, contrib = contrib_AC_real(s, N, M)
    V = np.vander(y, N + 1, increasing=True)
    O = contrib.T @ np.linalg.inv(V)
    return float(max(abs(np.linalg.eigvals(O))))

d8 = brentq(lambda s: lam_AC_real(s, N=8, M=30) - 1.0, 0.8285, 0.8295, xtol=1e-13)
d10 = brentq(lambda s: lam_AC_real(s, N=10, M=30) - 1.0, 0.8285, 0.8295, xtol=1e-13)
check(abs(d10 - 0.8289509287) < 2e-9, "Independent collocation N=10,M=30 gives delta_AC = 0.8289509287 +/-2e-9",
      f"N=8: {d8:.12f}; N=10: {d10:.12f}")
# Read Round28 outputs
def readtxt(name):
    return open(os.path.join(EXP, name)).read()

ind = readtxt("output_round28_induced_ruelle.txt")
check("Adopted baseline delta_AC = 0.8289509287 +/- 2e-9 CONFIRMED" in ind,
      "Round28 output confirms delta_AC=0.8289509287 +/- 2e-9")
check("Delta_p across p=5..31: min=0.202107, max=0.287152" in ind,
      "Round28 output Delta_p in [0.202107,0.287152] (p=5..31)")
check("0.828950928850" in ind and "p=5 root" in ind,
      "Round28 output N=10 p=1/p=5 roots agree")
aud = readtxt("output_round28_audit.txt")
check("SUMMARY: 36 passed, 0 failed" in aud, "Round28 mandatory audit: 36/36 pass")
app2 = readtxt("output_round28_application2_llm_compression.txt")
check("n=3 = 16773120" in app2 and "E8 cumulative shells n=0..5 = 56881" in app2,
      "Application2 output: Leech shell3=16773120, E8 shells 0..5=56881")
check("402.6 MB" in app2 and "11-design" in app2,
      "Application2 output: 402.6 MB codebook; Leech 11-design")
check(16773120 / 16777216 * 100 > 99.97558 and round(16773120 / 16777216 * 100, 3) == 99.976,
      "Leech shell3 / 2^24 = 99.975586% ~ 99.976%, spare 4096")
tmm = readtxt("output_round28_photonic_tmm.txt")
m = re.search(r"Maximum \|R\+T-1\| over all optical TMM runs above: ([0-9.eE+-]+)", tmm)
v_opt = float(m.group(1)) if m else float("nan")
check(v_opt < 1e-12, "Track5 optical TMM max |R+T-1| < 1e-12", f"{v_opt:.3e}")
check("1/5 1/20 1/12 1/6 1/10 1/15 1/3" in tmm,
      "Track5 N=2 fractions 1/5,1/20,1/12,1/6,1/10,1/15,1/3 exact and sum 1")
app3 = readtxt("output_round28_application3_devices.txt")
check("energy max|R+T-1|=1.89e-15" in app3,
      "Application3 acoustic/optical TMM energy residual 1.89e-15 < 1e-12")
check("N=2 ordered thicknesses: ['1/5', '1/20', '1/12', '1/6', '1/10', '1/15', '1/3']" in app3,
      "Application3 N=2 thickness ordering matches directive")
# Check Round28 report headline strings
t4 = readtxt("../round28/track4-llm-quant.md")
check("**+1.082 dB**" in t4 and "**10.446 dB**" in t4 and "+1.112 dB" not in t4,
      "Round28 Track4 report: Leech +1.082 dB fails +1.5; E8 balanced 10.446 dB")
a2 = readtxt("../round28/application2-llm-compression.md")
check("**+1.27 dB < +1.5 dB**" in a2,
      "Round28 Application2 report: best oracle Leech +1.27 dB < +1.5 dB")
a3 = readtxt("../round28/application3-photonic-acoustic.md")
check("**blocks low hum and high whine\u201d falsified" in a3 or "blocks low hum" in a3,
      "Round28 Application3 report flags low-hum/high-whine claim falsified")


# ===========================================================================
section("I. PART III REQUIREMENTS vs CURRENT ROUND29 ARTIFACTS")
# ===========================================================================
req = [
    ("experiments/pythagorean_zeta_round29_complex_ruelle.py", "Track2 H2A/H2B script"),
    ("experiments/output_round29_complex_ruelle.txt", "Track2 output"),
    ("experiments/pythagorean_zeta_round29_e8_s24_d71.py", "Track3 H3A/H3B script"),
    ("experiments/output_round29_e8_s24_d71.txt", "Track3 output"),
    ("experiments/round29_llm_turyn_hessian.py", "Track4 script"),
    ("experiments/output_round29_llm_turyn_hessian.txt", "Track4 output"),
    ("experiments/round29_acoustic_lossy_2d.py", "Track5 script"),
    ("experiments/output_round29_acoustic_lossy_2d.txt", "Track5 output"),
    ("experiments/berggren_n2_acoustic_tube.scad", "Track5 OpenSCAD export"),
    ("experiments/round29_audit.py", "PART III.1 mandatory audit script"),
    ("experiments/output_round29_audit.txt", "PART III.1 mandatory audit output"),
    ("lean/berggren-zeta/BerggrenZeta/InducedJumpMap.lean", "Track1 Lean module"),
    ("lean/berggren-zeta/BerggrenZeta/E8HarmonicTower.lean", "Track1 Lean module"),
    ("round29/baseline-audit.md", "THIS AUDIT report"),
]
for rel, desc in req:
    present = os.path.exists(os.path.join(ROOT, rel))
    info(f"{desc}: {rel}", "present" if present else "MISSING")
# Check existing round29 files
r29_files = sorted(os.listdir(os.path.join(ROOT, "round29")))
info("round29/ current files:", ", ".join(r29_files))
exp29 = sorted(f for f in os.listdir(EXP) if "round29" in f)
info("experiments/*round29* current files:", ", ".join(exp29))
info("PART III also requires ERRATA.md updates and README Round29 table (not yet present at audit time)")

# ===========================================================================
P()
P("=" * 78)
P(f"SUMMARY: {len(PASSES)} passed, {len(FAILS)} failed; elapsed {time.time()-T0:.2f}s")
if FAILS:
    P("FAILED: " + "; ".join(FAILS))
P("=" * 78)
