#!/usr/bin/env python3
"""
Round 26 -- Frontier 4: E8 theta / primitive sieve, Leech vs E8^3, Ramanujan Delta,
and octonion/Hurwitz lattice ladder.

All computations are exact integer arithmetic except where mpmath high-precision
evaluations are explicitly used.  ~/lean is never touched.
"""
import math
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 50
N = 300          # main coefficient horizon for theta/Delta
N_TABLE = 25     # small table printed

# ---------- basic arithmetic ----------
def divisors(n):
    out = []
    for d in range(1, int(math.isqrt(n)) + 1):
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
    return sorted(out)

def prime_factors(n):
    fs = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            fs.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        fs.append(m)
    return fs

def sigma(k, n):
    if n == 0:
        return 0
    return sum(d ** k for d in divisors(n))

def mobius_sieve(n):
    mu = [1] * (n + 1)
    primes = []
    is_comp = [False] * (n + 1)
    mu[0] = 0
    for i in range(2, n + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > n:
                break
            is_comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            mu[i * p] = -mu[i]
    return mu

def series_mul(a, b, n):
    """Multiply two q-series truncated at q^n (lists a,b of length >= n+1)."""
    c = [0] * (n + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > n:
            continue
        for j, bj in enumerate(b):
            if i + j > n:
                break
            if bj:
                c[i + j] += ai * bj
    return c

# ---------- E4, E6, E4^3, Delta ----------
qE4 = [0] * (N + 1)
qE4[0] = 1
for n in range(1, N + 1):
    qE4[n] = 240 * sigma(3, n)

qE6 = [0] * (N + 1)
qE6[0] = 1
for n in range(1, N + 1):
    qE6[n] = -504 * sigma(5, n)

qE4sq = series_mul(qE4, qE4, N)
qE4cu = series_mul(qE4sq, qE4, N)
qE6sq = series_mul(qE6, qE6, N)

# Delta = q * prod_{m>=1} (1-q^m)^24, exact integer arithmetic
prod = [0] * (N + 1)  # product without leading q, up to q^N
prod[0] = 1
for m in range(1, N + 1):
    # multiply prod by sum_{j=0}^{24} (-1)^j C(24,j) q^{j m}
    new = [0] * (N + 1)
    terms = [(j * m, ((-1) ** j) * math.comb(24, j)) for j in range(25) if j * m <= N]
    for i, ai in enumerate(prod):
        if ai == 0:
            continue
        for sh, coef in terms:
            if i + sh > N:
                break
            new[i + sh] += ai * coef
    prod = new
tau = [0] * (N + 1)
for n in range(1, N + 1):
    tau[n] = prod[n - 1]   # Delta = q * prod

known_tau = [1, -24, 252, -1472, 4830, -6048, -16744, 84480, -113643,
             -115920, 534612, -370944, -577738, 401856, 1217160, 987136,
             -6905934, 2727432, 10661420, -7109760]

print("=" * 78)
print("ROUND 26 / FRONTIER 4: E8, LEECH, RAMANUJAN DELTA, OCTONION LADDER")
print("=" * 78)

# ---------- 1. E8 theta identity, direct enumeration, primitive sieve ----------
print("\n[1] E8 THETA, DIRECT ENUMERATION, PRIMITIVE SIEVE, RATIONAL SCALE")
print("-" * 78)

def count_int_sum_squares(k, S, parity_mod, target):
    """ordered k-tuples x in Z with sum x_i^2 = S and sum x_i = target mod parity_mod"""
    B = math.isqrt(S)
    dp = {(0, 0): 1}
    for _ in range(k):
        nd = {}
        for (sm, par), c in dp.items():
            for x in range(-B, B + 1):
                ns = sm + x * x
                if ns > S:
                    continue
                key = (ns, (par + x) % parity_mod)
                nd[key] = nd.get(key, 0) + c
        dp = nd
    return dp.get((S, target), 0)

def count_e8_reps(n):
    """# vectors in E8 (standard coordinate model) with (v,v)/2 = n."""
    # integer part: sum x_i^2 = 2n, sum x_i even
    ni = count_int_sum_squares(8, 2 * n, 2, 0)
    # half-integer part: y_i = 2 x_i odd, sum y_i^2 = 8n, sum y_i divisible by 4
    S = 8 * n
    B = math.isqrt(S)
    odd = [y for y in range(-B, B + 1) if y % 2 != 0]
    dp = {(0, 0): 1}
    for _ in range(8):
        nd = {}
        for (sm, r), c in dp.items():
            for y in odd:
                ns = sm + y * y
                if ns > S:
                    continue
                key = (ns, (r + y) % 4)
                nd[key] = nd.get(key, 0) + c
        dp = nd
    nh = dp.get((S, 0), 0)
    return ni + nh

print("Direct E8 enumeration in standard coordinates vs 240*sigma_3(n):")
enum_ok = True
for n in range(1, 9):
    cnt = count_e8_reps(n)
    pred = 240 * sigma(3, n)
    ok = (cnt == pred)
    enum_ok &= ok
    print(f"  n={n}: enumerated={cnt}, 240*sigma3={pred}, match={ok}")
print(f"  All n<=8 matched: {enum_ok}")

print("\nq-expansion check theta_E8 = E4 = 1 + 240 sum sigma_3(n) q^n:")
print("  E4 coefficients n=0..10:", qE4[:11])

# exact primitive sieve on coefficients
mu = mobius_sieve(N)
rprim = [0] * (N + 1)
for n in range(1, N + 1):
    s = 0
    d = 1
    while d * d <= n:
        if n % (d * d) == 0:
            s += mu[d] * qE4[n // (d * d)]
        d += 1
    rprim[n] = s

def rprim_closed(n):
    num = 240 * (n ** 3)
    den = 1
    for p in prime_factors(n):
        num *= (p ** 3 + 1)
        den *= p ** 3
    assert num % den == 0
    return num // den

prim_ok = all(rprim[n] == rprim_closed(n) for n in range(1, N + 1))
print(f"\nPrimitive sieve r_prim(n)=sum_{{d^2|n}} mu(d) r(n/d^2) = "
      f"240 n^3 prod_{{p|n}}(1+p^-3): match n<= {N}: {prim_ok}")
print("  r_prim(n) n=1..12:", rprim[1:13])

# special values and comparison with Round 15
print("\nSpecial values Z_E8(s)=240 zeta(s) zeta(s-3), "
      "Z_E8^prim(s)=Z_E8(s)/zeta(2s):")
def ZE8(s):
    return 240 * mp.zeta(s) * mp.zeta(s - 3)

def ZE8p(s):
    return ZE8(s) / mp.zeta(2 * s)

checks = [
    ("Z_prim(0)", ZE8p(0), mp.mpf(2)),
    ("Z_prim(2)", ZE8p(2), -300 / mp.pi ** 2),
    ("Z_prim(5)", ZE8p(5), 3742200 * mp.zeta(5) / mp.pi ** 8),
    ("Z_prim(6)", ZE8p(6), mp.mpf(162162000) / 691 * mp.zeta(3) / mp.pi ** 6),
    ("Z_all(1)=240*zeta'(-2)", -60 * mp.zeta(3) / mp.pi ** 2, 240 * mp.diff(mp.zeta, -2)),
    ("Z_prim(1)", -360 * mp.zeta(3) / mp.pi ** 4, -60 * mp.zeta(3) / mp.pi ** 2 / mp.zeta(2)),
]
for name, val, target in checks:
    print(f"  {name:26s} = {mp.nstr(val, 30):34s} diff={mp.nstr(val - target, 6)}")

# residues (main pole s=4, all vs primitive)
res_all = 240 * mp.zeta(4)
res_prim = res_all / mp.zeta(8)
print(f"  Res_(s=4) Z_E8        = 240*zeta(4) = (8/3)pi^4 = {mp.nstr(res_all, 25)}")
print(f"  Res_(s=4) Z_E8^prim   = 25200/pi^4                = {mp.nstr(res_prim, 25)}")
print(f"  summatory constant primitive Res/4 = 6300/pi^4    = {mp.nstr(res_prim/4, 25)}")
print("  Note: at s=1 the factor zeta(s) pole is cancelled by the trivial zero zeta(-2)=0;")
print("  the only pole of Z_E8 is s=4 (simple); trivial zeros of zeta(2s) are cancelled in Z_prim.")

# direct partial sums for primitive zeta
Msum = 5000
print(f"\nDirect primitive coefficient partial sums (N={Msum}) vs closed formula:")
for sval in [5, 6]:
    direct = math.fsum(rprim_closed(n) / (n ** sval) for n in range(1, Msum + 1))
    exact = float(ZE8p(sval))
    print(f"  s={sval}: partial={direct:.12f}, closed={exact:.12f}, "
          f"diff={direct-exact:.3e} (tail O(N^(1-s)))")

# rational-scale shifts: H = norm^alpha, Z_alpha(s)=Z_E8(alpha s)
print("\nRational scale alpha (height H = norm^alpha, Z_alpha(s)=Z_E8(alpha s)):")
print("  alpha | conv.Re s | main pole | Res all | Res prim | zeta-pole line Re s | Z_prim(0)")
for alpha in [Fraction(1, 4), Fraction(1, 2), Fraction(1, 1)]:
    a = float(alpha)
    pole = 4 / a
    la = mp.mpf(alpha.numerator) / alpha.denominator
    r_all = 240 * mp.zeta(4) / la
    r_pr = r_all / mp.zeta(8)
    line = 1 / (4 * a)
    z0 = 240 * mp.zeta(0) * mp.zeta(-3) / mp.zeta(0)
    print(f"  {str(alpha):5s} | {4/a:8.3f} | {pole:9.3f} | {mp.nstr(r_all,10):9s} | "
          f"{mp.nstr(r_pr,10):9s} | {line:7.3f} | {mp.nstr(z0,5)}")
print("  Here s=rho/(2*alpha) are poles of the primitive quotient; under RH they lie on Re(s)=1/(4 alpha).")
print("  alpha=1/2 -> poles at s=rho (line Re=1/2); alpha=1/4 -> poles at s=2*rho (line Re=1).")

# ---------- 2/3. Leech vs E8^3 and Delta ----------
print("\n[2/3] LEECH vs E8^3, DELTA COEFFICIENTS, PRIMITIVE QUOTIENT")
print("-" * 78)

# identities among modular forms
delta_from_E = [qE4cu[n] - qE6sq[n] for n in range(N + 1)]
assert delta_from_E[0] == 0
assert all(delta_from_E[n] == 1728 * tau[n] for n in range(1, N + 1))
print("Identity E4^3 - E6^2 = 1728*Delta verified coefficientwise n<=%d: True" % N)

# E12 coefficient check: E4^3 = E12 + (432000/691) Delta
E12_ok = True
for n in range(1, min(N, 30) + 1):
    rhs = Fraction(65520 * sigma(11, n), 691) + Fraction(432000 * tau[n], 691)
    if rhs != Fraction(qE4cu[n], 1):
        E12_ok = False
print("Identity E4^3 = E12 + (432000/691) Delta (exact fractions n<=30):", E12_ok)
print("Identity E12 = 1 + (65520/691) sum sigma_11(n) q^n; Leech = E12 - (65520/691) Delta.")

# Leech theta = E4^3 - 720 Delta
thetaLeech = [0] * (N + 1)
thetaLeech[0] = 1
for n in range(1, N + 1):
    thetaLeech[n] = qE4cu[n] - 720 * tau[n]

print("\nTheta Leech = E4^3 - 720 Delta = 1 + 0 q + 196560 q^2 + 16773120 q^3 + ...")
print("  coefficients n=0..8:", thetaLeech[:9])
print("  Check rootless r_Leech(1)=0:", thetaLeech[1] == 0,
      " r_Leech(2)=196560:", thetaLeech[2] == 196560,
      " r_Leech(3)=16773120:", thetaLeech[3] == 16773120)

# recover tau from difference
diff_theta = [thetaLeech[n] - qE4cu[n] for n in range(N + 1)]  # = -720 tau
recovered = [0] * (N + 1)
for n in range(1, N + 1):
    assert diff_theta[n] % 720 == 0
    recovered[n] = -diff_theta[n] // 720
tau_recovered_ok = all(recovered[n] == tau[n] for n in range(1, N + 1))
print("\nTau recovered as tau(n) = (theta_E8^3(n) - theta_Leech(n))/720:",
      f"match exact eta^24 tau n<= {N}: {tau_recovered_ok}")
print("  First 20 tau(n) vs known Ramanujan values:")
print("   n : tau(n)        known        match")
for n in range(1, 21):
    print(f"  {n:2d} : {tau[n]:12d} {known_tau[n-1]:12d} {tau[n]==known_tau[n-1]}")
assert tau[:21] == [0] + known_tau

# multiplicativity / Hecke checks
mult_ok = True
for a in range(1, 80):
    for b in range(1, 80):
        if a * b <= N and math.gcd(a, b) == 1:
            if tau[a * b] != tau[a] * tau[b]:
                mult_ok = False
print("\nTau multiplicative on coprime products (a*b<=%d): %s" % (N, mult_ok))
hecke_ok = True
for p in [2, 3, 5, 7, 11, 13]:
    e = 1
    while p ** (e + 1) <= N:
        if tau[p ** (e + 1)] != tau[p] * tau[p ** e] - (p ** 11) * tau[p ** (e - 1)]:
            hecke_ok = False
        e += 1
print("Hecke recurrence tau(p^{e+1})=tau(p)tau(p^e)-p^11 tau(p^{e-1}) for p=2,3,5,7,11,13:", hecke_ok)

# Ramanujan/Deligne bounds
print("\nRamanujan-Petersson / Deligne checks:")
simple_comp = [False] * (N + 1)
primes = []
for i in range(2, N + 1):
    if not simple_comp[i]:
        primes.append(i)
        for j in range(i * i, N + 1, i):
            simple_comp[j] = True
prime_bound_ok = True
max_ratio = 0.0
argmax = None
for p in primes:
    # exact |tau(p)| <= 2 p^{11/2}  <=> tau(p)^2 <= 4 p^11
    if tau[p] ** 2 > 4 * (p ** 11):
        prime_bound_ok = False
    ratio = abs(tau[p]) / (2 * mp.power(p, 5.5))
    if ratio > max_ratio:
        max_ratio = float(ratio)
        argmax = p
print(f"  |tau(p)| <= 2 p^(11/2) exact check for all primes p<={N}: {prime_bound_ok}")
print(f"  max_p |tau(p)|/(2 p^(11/2)) = {max_ratio:.6f} at p={argmax}")
# general Deligne bound |tau(n)| <= d(n) n^{11/2}
def dcount(n):
    c = 1
    for p in prime_factors(n):
        a = 0
        m = n
        while m % p == 0:
            a += 1
            m //= p
        c *= a + 1
    return c
gen_bound_ok = all(abs(tau[n]) <= dcount(n) * mp.power(n, 5.5) for n in range(1, N + 1))
print(f"  |tau(n)| <= d(n) n^(11/2) for all n<={N}: {gen_bound_ok}")

# primitive theta-difference quotient
print("\nPrimitive theta-difference quotient Q(s) = (Z_Leech - Z_E8^3)/zeta(2s) = -720 L(Delta,s)/zeta(2s):")
bcoef = [0] * (N + 1)  # primitive-sieved difference coefficients
for n in range(1, N + 1):
    s = 0
    d = 1
    while d * d <= n:
        if n % (d * d) == 0:
            s += mu[d] * diff_theta[n // (d * d)]
        d += 1
    bcoef[n] = s

def tauprim(n):
    s = 0
    d = 1
    while d * d <= n:
        if n % (d * d) == 0:
            s += mu[d] * tau[n // (d * d)]
        d += 1
    return s

b_ok = all(bcoef[n] == -720 * tauprim(n) for n in range(1, N + 1))
print(f"  Primitive coefficient identity b(n) = sum_{{d^2|n}} mu(d) diff(n/d^2) = -720 sum mu(d) tau(n/d^2): {b_ok}")
print("  b(n) n=1..8:", bcoef[1:9])
print("  diff(n)=theta_Leech(n)-theta_E8^3(n) = -720 tau(n); tauprim(n) n=1..8:",
      [tauprim(n) for n in range(1, 9)])

# numeric evaluation at s=12 and s=10 (absolutely convergent for Re s>13/2)
print("\nNumeric evaluation of Q(s) at s=12 and s=10 (N=%d exact coefficients):" % N)
for sval in [12, 10]:
    partial_b = math.fsum(bcoef[n] / (n ** sval) for n in range(1, N + 1))
    Lun = math.fsum(tau[n] / (n ** sval) for n in range(1, N + 1))
    zeta2s = float(mp.zeta(2 * sval))
    rhs = -720 * Lun / zeta2s
    print(f"  s={sval}: sum b_n n^-s = {partial_b:.12f}, "
          f"-720 L_un(s)/zeta(2s) = {rhs:.12f}, diff={partial_b-rhs:.3e}")
    print(f"         L_un(s)=sum tau(n)n^-s = {Lun:.12f}")

print("\nDivisor / singularity dictionary for Q(s) = -720 L_un(Delta,s)/zeta(2s):")
print("  - L_un(Delta,s)=sum tau(n)n^-s is entire (Hecke, weight 12); FE s <-> 12-s;")
print("    trivial zeros at s=0,-1,-2,...; nontrivial zeros in 0<Re s<12 (Re=6 under RH).")
print("  - 1/zeta(2s) has simple poles at s=rho/2, rho a nontrivial zeta zero (Re=1/4 under RH),")
print("    a zero at s=1/2, and trivial-zero cancellations at s=-k (k>=1): both L_un and zeta(2s)")
print("    vanish to order 1 at s=-k, so Q is regular there; at s=0, L_un(0)=0 and zeta(0)=-1/2,")
print("    so Q(0)=0 (simple zero).")
print("  - Therefore Q is meromorphic, has NO main pole, poles at rho/2 (Re=1/4 under RH),")
print("    zeros at Delta zeros (Re=6 unnormalized), at s=0, and at s=1/2.")
print("  - Relation to Round-16 normalized quotient: with L_norm(s)=L_un(s+11/2),")
print("    Z_{Delta,2}(s)=L_norm(s)/zeta(2s)=L_un(s+11/2)/zeta(2s); Q(s) != shift of Z_{Delta,2}")
print("    because Q(s+11/2) = -720 L_norm(s)/zeta(2s+11), denominator shifted by 11 as well.")

# ---------- 4. Hurwitz / octonion / E8 ----------
print("\n[4] HURWITZ QUATERNIONS, E8 = H^2 CONGRUENCE, OCTONIONS")
print("-" * 78)

def mulq(x, y):
    x0, x1, x2, x3 = x
    y0, y1, y2, y3 = y
    return (x0 * y0 - x1 * y1 - x2 * y2 - x3 * y3,
            x0 * y1 + x1 * y0 + x2 * y3 - x3 * y2,
            x0 * y2 - x1 * y3 + x2 * y0 + x3 * y1,
            x0 * y3 + x1 * y2 - x2 * y1 + x3 * y0)

def h_mul(a, b):
    """Hurwitz product, elements represented by (A,B,C,D)/2 with A..D same parity."""
    n = mulq(a, b)
    assert all(v % 2 == 0 for v in n)
    return tuple(v // 2 for v in n)

def hnorm(a):
    return sum(x * x for x in a) // 4

# enumerate Hurwitz elements with norm <= 2*Nsmall
def hurwitz_shells(Nn):
    R = int(math.isqrt(4 * Nn)) + 1
    bynorm = {}
    for A in range(-R, R + 1):
        for B in range(-R, R + 1):
            for C in range(-R, R + 1):
                for D in range(-R, R + 1):
                    if (A % 2) == (B % 2) == (C % 2) == (D % 2):
                        t = (A, B, C, D)
                        nm = hnorm(t)
                        if nm <= Nn:
                            bynorm.setdefault(nm, []).append(t)
    return bynorm

Hsmall = hurwitz_shells(2 * 6)  # enough for pairs total norm <=12 (E8 q<=6)
units_H = Hsmall.get(1, [])
print(f"  Hurwitz units (norm 1): {len(units_H)} -> D4 theta / binary tetrahedral 2T")

# cosets modulo ideal (1+i)H: build ideal elements up to max needed norm
ideal = set()
for nm, els in Hsmall.items():
    for h in els:
        ideal.add(h_mul((2, 2, 0, 0), h))   # (1+i)*h, with 1+i=(2+2i)/2

# count E8 pairs (alpha,beta) in H^2 with N(alpha)+N(beta)=2n, alpha-beta in (1+i)H
print("  E8 model {(a,b) in H^2 : a = b mod (1+i)H}; shell counts:")
pair_ok = True
for n in range(1, 7):
    total = 0
    for nm1 in range(0, 2 * n + 1):
        nm2 = 2 * n - nm1
        for a in Hsmall.get(nm1, []):
            for b in Hsmall.get(nm2, []):
                d = tuple(a[i] - b[i] for i in range(4))
                if d in ideal:
                    total += 1
    pred = 240 * sigma(3, n)
    ok = (total == pred)
    pair_ok &= ok
    print(f"    n={n}: pairs={total}, 240*sigma3={pred}, match={ok}")
print(f"  E8=H^2 congruence model matched n<=6: {pair_ok}")
print("  Octonions: Cayley-Dickson double of H; nonassociative, norm multiplicative")
print("  (composition algebra). Integral octonions / Coxeter-Kirmse rings model E8 roots")
print("  (240 units), but there is no associative 'maximal order' zeta independent of E8.")
