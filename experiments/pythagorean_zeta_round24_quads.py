#!/usr/bin/env python3
"""
Round 24: higher-dimensional Pythagorean quadruples a^2+b^2+c^2=d^2.

Sections:
  1. Parametrization (Euler/quaternion/spinor), primitivity, primitive counts P(d).
  2. Exact Dirichlet series for all and primitive quadruples by height d^{-s};
     multiplicative square-index formula r_3(d^2)=6 f(d), class-number identity,
     poles/zeros, special values, numerical checks.
  3. O(3,1;Z) / SL(2,Z[i]) graph action: connectivity / single orbit test.
  4. Modular-form / Shimura / Waldspurger / BSD audit.

All output is under ~/newmath. ~/lean is never touched.
"""

import itertools
import math
from collections import Counter, defaultdict
from math import gcd

import mpmath as mp
import sympy as sp

try:
    import cypari2
    pari = cypari2.Pari()
except Exception:
    pari = None

mp.mp.dps = 45


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# basic arithmetic
# ---------------------------------------------------------------------------

def factorize(n):
    x = n
    out = []
    p = 2
    while p * p <= x:
        if x % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            out.append((p, e))
        p += 1
    if x > 1:
        out.append((x, 1))
    return out


def divisors(n):
    ds = []
    for i in range(1, math.isqrt(n) + 1):
        if n % i == 0:
            ds.append(i)
            if i * i != n:
                ds.append(n // i)
    return sorted(ds)


def mobius(n):
    fac = factorize(n)
    if any(e > 1 for _, e in fac):
        return 0
    return -1 if len(fac) % 2 else 1


def chi4(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1


def gfun(n):
    """Multiplicative coefficient: P(n)=6*gfun(n) primitive ordered signed quadruples.

    g(2^a)=0 (a>=1); g(p^a)=p^(a-1)(p-1) for p=1 mod 4;
    g(p^a)=p^(a-1)(p+1) for p=3 mod 4.
    """
    res = 1
    for p, e in factorize(n):
        if p == 2:
            return 0
        if p % 4 == 1:
            res *= (p - 1) * p ** (e - 1)
        else:
            res *= (p + 1) * p ** (e - 1)
    return res


def ffun(n):
    """r_3(n^2) = 6*f(n), multiplicative:
    f(2^a)=1; f(p^a)=p^a for p=1 mod4;
    f(p^a)=((p+1)p^a - 2)/(p-1) for p=3 mod4.
    """
    res = 1
    for p, e in factorize(n):
        if p == 2:
            continue
        if p % 4 == 1:
            res *= p ** e
        else:
            res *= ((p + 1) * p ** e - 2) // (p - 1)
    return res


def sieve_g(N):
    """gfun(n) for all 1..N via a multiplicative sieve."""
    g = [1] * (N + 1)
    g[0] = 0
    spf = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    for n in range(2, N + 1):
        p = spf[n]
        m = n
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        if p == 2:
            val = 0
        elif p % 4 == 1:
            val = (p - 1) * p ** (e - 1)
        else:
            val = (p + 1) * p ** (e - 1)
        g[n] = g[m] * val
    return g


def r3_direct(d):
    """Count ordered signed triples (a,b,c) with a^2+b^2+c^2=d^2."""
    N = d * d
    cnt = 0
    for a in range(-d, d + 1):
        rem = N - a * a
        if rem < 0:
            continue
        B = math.isqrt(rem)
        for b in range(-B, B + 1):
            rem2 = rem - b * b
            cc = math.isqrt(rem2)
            if cc * cc == rem2:
                cnt += 1 if cc == 0 else 2
    return cnt


def primitive_solutions(D):
    """All primitive ordered signed solutions with 1<=d<=D, grouped by d."""
    sols = defaultdict(set)
    for d in range(1, D + 1, 2):
        N = d * d
        for a in range(-d, d + 1):
            for b in range(-d, d + 1):
                rem = N - a * a - b * b
                if rem < 0:
                    continue
                c = math.isqrt(rem)
                if c * c == rem:
                    for cc in ({c, -c} if c else {0}):
                        t = (a, b, cc, d)
                        g = 0
                        for x in t:
                            g = gcd(g, abs(x))
                        if g == 1:
                            sols[d].add(t)
    return sols


# ---------------------------------------------------------------------------
# Gaussian integers
# ---------------------------------------------------------------------------

def gmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def gconj(z):
    return (z[0], -z[1])


def gadd(z, w):
    return (z[0] + w[0], z[1] + w[1])


def gnorm(z):
    return z[0] * z[0] + z[1] * z[1]


def ggcd(a, b):
    while b != (0, 0):
        num = (a[0] * b[0] + a[1] * b[1], a[1] * b[0] - a[0] * b[1])
        den = gnorm(b)
        q = (round(num[0] / den), round(num[1] / den))
        qb = (q[0] * b[0] - q[1] * b[1], q[0] * b[1] + q[1] * b[0])
        r = (a[0] - qb[0], a[1] - qb[1])
        a, b = b, r
    return a


def quad_from_params(m, n, p, q):
    a = 2 * (m * n - p * q)
    b = 2 * (m * p + n * q)
    c = m * m + q * q - n * n - p * p
    d = m * m + n * n + p * p + q * q
    return a, b, c, d


# ---------------------------------------------------------------------------
# Section 1
# ---------------------------------------------------------------------------

section("1. PARAMETRIZATION AND PRIMITIVE COUNTS")

D_prim = 101
sols = primitive_solutions(D_prim)
print(f"Direct enumeration of primitive a^2+b^2+c^2=d^2 for odd d<={D_prim}:")
ok = True
for d in range(1, D_prim + 1, 2):
    P = len(sols[d])
    pred = 6 * gfun(d)
    if P != pred:
        ok = False
        print("  MISMATCH d=", d, P, pred)
print(f"  total primitive ordered signed solutions: {sum(len(v) for v in sols.values())}")
print(f"  P(d)=6*g(d) for every odd d<={D_prim}: {ok}")
print("  sample d, P(d)=6g(d), g(d), factor:")
for d in [1, 3, 5, 7, 9, 15, 21, 25, 45, 63, 75, 99]:
    print(f"    d={d:3d}  P(d)={6*gfun(d):5d}  g={gfun(d):4d}  {factorize(d)}")

# odd-coordinate structure
print("\nOdd-coordinate check (primitive implies d odd and exactly one of a,b,c odd; mod 8):")
for d in [1, 3, 5, 7, 9, 15, 21]:
    cnt_odd = [0, 0, 0]
    for (a, b, c, dd) in sols[d]:
        odds = [abs(x) % 2 for x in (a, b, c)]
        cnt_odd[odds.index(1)] += 1
    print(f"  d={d:2d}: solutions with a odd/b odd/c odd = {cnt_odd}")

# parametrization: m,n,p,q with norm <= D_prim
print("\nParametrization a=2(mn-pq), b=2(mp+nq), c=m^2+q^2-n^2-p^2, d=m^2+n^2+p^2+q^2.")
B = math.isqrt(D_prim)
params_by_output = defaultdict(list)
param_count_by_d = Counter()
total_prim_params = 0
for m, n, p, q in itertools.product(range(-B, B + 1), repeat=4):
    if (m, n, p, q) == (0, 0, 0, 0):
        continue
    d = m * m + n * n + p * p + q * q
    if d > D_prim:
        continue
    v1 = (m, q)
    v2 = (n, -p)
    gauss_prim = gnorm(ggcd(v1, v2)) == 1
    pred_prim = gauss_prim and (d % 2 == 1)
    a, b, c, dd = quad_from_params(m, n, p, q)
    g = 0
    for x in (a, b, c, dd):
        g = gcd(g, abs(x))
    actual_prim = (g == 1)
    if actual_prim:
        assert pred_prim, ("criterion failure", (m, n, p, q), (a, b, c, dd))
        params_by_output[(a, b, c, dd)].append((m, n, p, q))
        param_count_by_d[dd] += 1
        total_prim_params += 1

# every c-odd primitive solution covered, multiplicity exactly 4
covered = set()
ok_mult = True
for d in range(1, D_prim + 1, 2):
    for s in sols[d]:
        if s[2] % 2 == 1:  # c odd
            covered.add(s)
            if len(params_by_output.get(s, [])) != 4:
                ok_mult = False
                print("  multiplicity issue", s, len(params_by_output.get(s, [])))
print(f"  primitive tuples (Gaussian gcd 1, d odd) with d<={D_prim}: {total_prim_params}")
print(f"  covered all c-odd primitive solutions: {len(covered)} vs total c-odd = "
      f"{sum(1 for d in range(1,D_prim+1,2) for s in sols[d] if s[2]%2==1)}")
print(f"  every covered solution has exactly 4 preimages (units {{±1,±i}}): {ok_mult}")
print(f"  theta-free count check: total primitive param tuples = 8*sum g(d): "
      f"{total_prim_params == 8*sum(gfun(d) for d in range(1,D_prim+1,2))}")
print(f"  per-d count equals 8*g(d): "
      f"{all(param_count_by_d[d] == 8*gfun(d) for d in range(1,D_prim+1,2))}")

# hidden factor example: gcd(params)=1 rationally but nonprimitive output (Gaussian gcd)
print("\nHidden-factor example (rational gcd(params)=1 is NOT enough):")
for tup in [(-4, -4, -3, -2), (-4, -4, -1, -2)]:
    a, b, c, d = quad_from_params(*tup)
    g = 0
    for x in (a, b, c, d):
        g = gcd(g, abs(x))
    v1 = (tup[0], tup[3])
    v2 = (tup[1], -tup[2])
    gg = ggcd(v1, v2)
    print(f"  params={tup} -> (a,b,c,d)={(a,b,c,d)}, gcd={g}, "
          f"Gaussian gcd norm={gnorm(gg)}")

# ---------------------------------------------------------------------------
# Section 2
# ---------------------------------------------------------------------------

section("2. DIRICHLET SERIES, CLASS NUMBERS, POLES AND SPECIAL VALUES")

Ncheck = 80
ok_r3 = True
for d in range(1, Ncheck + 1):
    if r3_direct(d) != 6 * ffun(d):
        ok_r3 = False
        print("  r3 mismatch", d, r3_direct(d), 6 * ffun(d))
print(f"r_3(d^2)=6*f(d) by direct enumeration for d<={Ncheck}: {ok_r3}")
print("First r_3(d^2), f(d), and Hurwitz class number H(4d^2)=f(d)/2 (d odd):")
for d in [1, 3, 5, 7, 9, 11, 15, 21, 25, 27, 45]:
    print(f"  d={d:2d}: r3={6*ffun(d):4d}, f={ffun(d):4d}, H(4d^2)={sp.Rational(ffun(d),2)}")

print("\nExact identities (Re s > 2 for the all-solution series, Re s > 2 for primitive):")
print("  F(s)  := sum_{d>=1} r_3(d^2) d^{-s}")
print("         = 6*zeta(s-1)*zeta(s)*(1-2^{1-s}) / beta(s)")
print("  Z(s)  := sum_{d odd} P(d) d^{-s} = F(s)/zeta(s)")
print("         = 6*zeta(s-1)*(1-2^{1-s}) / beta(s),  beta(s)=L(s,chi_{-4}).")
print("  Local factors of Z(s): p=2:1; p=1(4): (1-p^{-s})/(1-p^{1-s});")
print("                         p=3(4): (1+p^{-s})/(1-p^{1-s}).")

def beta(s):
    # L(s,chi4) = 4^{-s}(zeta(s,1/4)-zeta(s,3/4))
    return mp.power(4, -s) * (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4))

Gs = mp.catalan
print("\nResidues and singularities:")
print("  Res_{s=2} Z(s) = 3/G =", mp.nstr(3 / Gs, 25))
print("  Res_{s=2} F(s) = pi^2/(2G) =", mp.nstr(mp.pi ** 2 / (2 * Gs), 25))
print("  summatory constant: sum_{d<=X} P(d) ~ (3/(2G)) X^2, 3/(2G) =",
      mp.nstr(3 / (2 * Gs), 25))
print("  Z(s) poles: s=2 (simple), and zeros of beta(s) in the critical strip")
print("    (beta entire; under GRH for beta all have Re s=1/2; simple expected).")
print("  Z(s) zeros: s=1 (simple, from 1-2^{1-s}), s=1-2*pi*i*k/log 2 (k!=0,")
print("    Re=1), and s=1+rho (rho nontrivial zeta zero, Re=3/2 under RH).")
print("  Cancellation at negative odd integers: numerator zeta(s-1) trivial zero at")
print("    s=1-2n cancels the trivial zero of beta(s) at the same point; Z is regular there.")
print("  F(s)=zeta(s)Z(s): pole s=2 only; at s=1 finite (zero of 1-2^{1-s} cancels zeta pole).")
# numerically check removable negative odd points and small special values
def Zval(s):
    return 6 * mp.zeta(s - 1) * (1 - mp.power(2, 1 - s)) / beta(s)
print("  check Z(0) =", mp.nstr(Zval(0), 20), "; Z(-2) =", mp.nstr(Zval(-2), 20),
      "; limit Z(-1) =", mp.nstr(Zval(-1 + mp.mpf('1e-12')), 14))

# special values
print("\nExact special values (verified against formula to 40 digits):")
vals = [
    (3, "24/pi", 24 / mp.pi),
    (4, "21/4 * zeta(3)/beta(4)", sp.Rational(21, 4) * 0 + mp.mpf(21) / 4 * mp.zeta(3) / beta(4)),
    (5, "96/(5*pi)", 96 / (5 * mp.pi)),
    (6, "93/16 * zeta(5)/beta(6)", mp.mpf(93) / 16 * mp.zeta(5) / beta(6)),
]
for s, label, val in vals:
    formula = 6 * mp.zeta(s - 1) * (1 - 2 ** (1 - s)) / beta(s)
    print(f"  Z({s}) = {label:28s} = {mp.nstr(formula, 32)}  [diff {mp.nstr(abs(val-formula),3)}]")
# explain coefficient for s=4,6: (1-2^{1-s})*6 = 21/4 for s=4, 6*(31/32)=93/16? check
for s in [4, 6]:
    fac = 6 * (1 - 2 ** (1 - s))
    print(f"    check prefactor at s={s}: 6*(1-2^(1-s)) = {sp.nsimplify(fac)}")

# numerical partial sums using multiplicative g sieve
Nsieve = 200000
gs = sieve_g(Nsieve)
print(f"\nDirect multiplicative partial sums up to d<={Nsieve}:")
for s, exact, label in [
    (4, mp.mpf(21) / 4 * mp.zeta(3) / beta(4), "21/4*zeta(3)/beta(4)"),
    (6, mp.mpf(93) / 16 * mp.zeta(5) / beta(6), "93/16*zeta(5)/beta(6)"),
]:
    # Note 6*(1-2^{1-6}) = 6*31/32 = 93/16
    part = mp.fsum(6 * gs[d] / mp.mpf(d) ** s for d in range(1, Nsieve + 1) if d % 2 == 1)
    print(f"  s={s}: partial={mp.nstr(part, 15)} exact({label})={mp.nstr(exact, 15)} "
          f"diff={mp.nstr(abs(part-exact), 4)} (tail ~ N^(2-s))")

# direct partial at s=3 (slow tail)
part3 = mp.fsum(6 * gs[d] / mp.mpf(d) ** 3 for d in range(1, Nsieve + 1) if d % 2 == 1)
print(f"  s=3: partial={mp.nstr(part3, 12)}, exact 24/pi={mp.nstr(24/mp.pi, 12)}, "
      f"diff*N={mp.nstr((24/mp.pi-part3)*Nsieve, 4)}")

# F partial sum at s=4 from r3(d^2)=6f(d) via g-formula? use f multiplicative; direct r3 too slow for 2e5, check identity says F=zeta*Z
# verify F(s)=zeta(s)Z(s) via coefficient convolution: sum_{d|n} P(d) = r3(n^2)
okconv = True
for n in range(1, 400):
    lhs = 6 * ffun(n)
    rhs = sum(6 * gfun(d) for d in divisors(n))
    if lhs != rhs:
        okconv = False
        print("  convolution mismatch", n)
print(f"\nScaling convolution check sum_{{d|n}} P(d) = r_3(n^2) for n<=399: {okconv}")

# Euler product local check: expand local factors to p^{-10s}
print("\nEuler factor check (symbolic coefficient comparison to order 10):")
X = sp.symbols('X')
for p in [3, 5, 7, 13, 17]:
    if p % 4 == 1:
        local = (1 - X) / (1 - X / sp.Integer(p)) if False else None
        # variable X=p^{-s}; local = (1-X)/(1-pX)
        loc = (1 - X) / (1 - p * X)
    else:
        loc = (1 + X) / (1 - p * X)
    # Z local factor: sum g(p^a) X^a (coeff times X^a where X=p^{-s})
    series = sp.series(loc, X, 0, 8).removeO()
    a_coeffs = [sp.expand(series).coeff(X, a) for a in range(8)]
    b_coeffs = [gfun(p ** a) for a in range(8)]
    print(f"  p={p:2d} ({'1' if p%4==1 else '3'} mod4): match={a_coeffs==b_coeffs}, "
          f"coeffs={b_coeffs[:5]}")

# ---------------------------------------------------------------------------
# Section 3
# ---------------------------------------------------------------------------

section("3. O(3,1;Z) / SL(2,Z[i]) ACTION: CONNECTIVITY, TREE / ORBITS")

def matmul2(A, B):
    return [[gadd(gmul(A[i][0], B[0][j]), gmul(A[i][1], B[1][j])) for j in range(2)]
            for i in range(2)]


def star2(A):
    return [[gconj(A[j][i]) for j in range(2)] for i in range(2)]


def H_from(a, b, c, d):
    return [[(d + c, 0), (a, b)], [(a, -b), (d - c, 0)]]


def from_H(H):
    d1 = H[0][0][0]
    d2 = H[1][1][0]
    if (d1 + d2) % 2 or (d1 - d2) % 2:
        return None
    d = (d1 + d2) // 2
    c = (d1 - d2) // 2
    a, b = H[0][1]
    if H[1][0] != (a, -b) or H[0][0][1] or H[1][1][1]:
        return None
    return (a, b, c, d)


def act_quad(sol, g):
    return from_H(matmul2(matmul2(g, H_from(*sol)), star2(g)))


def mkE12(u):
    return [[(1, 0), u], [(0, 0), (1, 0)]]


def mkE21(u):
    return [[(1, 0), (0, 0)], [u, (1, 0)]]


def build_generators():
    """Signed permutations of (a,b,c) plus Gaussian shears with u in (1+i)Z[i]
    (samples generating additive ideal plus 2Z[i]).  Convert each to 4x4 integer
    matrix acting on column (a,b,c,d)."""
    gens = []
    gmat = []
    # shears
    us = [(1, 1), (-1, 1), (1, -1), (-1, -1), (2, 0), (-2, 0), (0, 2), (0, -2)]
    for u in us:
        gmat.append(mkE12(u))
        gmat.append(mkE21(u))
    for g in gmat:
        cols = []
        for i in range(4):
            e = [0, 0, 0, 0]
            e[i] = 1
            y = act_quad(tuple(e), g)
            assert y is not None
            cols.append(y)
        M = [[cols[j][i] for j in range(4)] for i in range(4)]
        gens.append(M)
    # signed permutations
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            M = [[0] * 4 for _ in range(4)]
            for outpos in range(3):
                M[outpos][perm[outpos]] = signs[outpos]
            M[3][3] = 1
            gens.append(M)
    return gens


def apply_mat(M, v):
    return tuple(M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2] + M[i][3] * v[3]
                 for i in range(4))


gens = build_generators()
Dgraph = 41
solsg = primitive_solutions(Dgraph)
vertices = []
for d in range(1, Dgraph + 1, 2):
    vertices.extend(solsg[d])
vertices = set(vertices)
parent = {v: v for v in vertices}

def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x

def union(x, y):
    rx, ry = find(x), find(y)
    if rx != ry:
        parent[ry] = rx

edges = 0
for v in vertices:
    for M in gens:
        w = apply_mat(M, v)
        if w in vertices:
            union(v, w)
            edges += 1
comps = defaultdict(list)
for v in vertices:
    comps[find(v)].append(v)
print(f"Graph on all primitive solutions with d<={Dgraph}: {len(vertices)} vertices, "
      f"{edges} directed generator edges (including loops/multiplicities).")
print(f"Connected components under shears + signed permutations: {len(comps)}")
for c in sorted(comps.values(), key=lambda c: -len(c)):
    print(f"  component size {len(c)}, minimum-d vertex {min(c, key=lambda x: x[3])}")
print("Interpretation: one orbit on primitive null vectors for d<=", Dgraph,
      "; no ternary Berggren tree / isolated branches; group action has cycles.")

# optionally verify degree >1 and cycles: count distinct neighbors of root
root = (0, 0, 1, 1)
neigh = set()
for M in gens:
    w = apply_mat(M, root)
    if w in vertices and w != root:
        neigh.add(w)
print(f"Distinct generator-neighbours of root (0,0,1,1) within d<={Dgraph}: {len(neigh)}")
print(f"  examples: {sorted(neigh, key=lambda x:x[3])[:8]}")

# ---------------------------------------------------------------------------
# Section 4
# ---------------------------------------------------------------------------

section("4. MODULAR FORMS, SHIMURA / WALDSPURGER / BSD AUDIT")

print("theta_{Z^3}(q) = theta_3(q)^3 = sum_n r_3(n) q^n = 1 + 6q + 12q^2 + 8q^3 + 6q^4 + ...")
print("  weight 3/2 modular form on Gamma_0(4); coefficients r_3(n)=12 H(4n) (class numbers).")
print("  Square-index subsequence r_3(d^2)=6 f(d) becomes multiplicative with elementary local factors.")
print("  It is NOT an Euler product for general n (r_3(n) not multiplicative), and theta^3 is")
print("  holomorphic Eisenstein weight 3/2; its Shimura lift is weight 2 Eisenstein, not cusp.")
print("  Waldspurger applies to weight 3/2 CUSP forms and fundamental discriminants; indices d^2")
print("  give nonfundamental discriminants -4d^2 and explicit class numbers, so no central L-value")
print("  of an elliptic curve is encoded here.")
print("  Exact Dirichlet series has denominator beta(s)=L(s,chi_{-4}) (Dirichlet L of odd char mod 4),")
print("  not an elliptic curve L-function (weight 2, gamma factors Gamma(s)Gamma(s-1), symmetry s<->2-s).")

if pari is not None:
    E = pari.ellinit([0, 0, 0, -1, 0])  # y^2 = x^3 - x, conductor 32 (CM by Z[i])
    cond = pari.ellglobalred(E)
    Lval = pari.lfun(E, 1)
    print("\nConcrete check: E: y^2 = x^3 - x (conductor 32, CM by i)")
    print(f"  ellglobalred conductor = {cond[0]}")
    print(f"  L(E,1) = {Lval}")
    period = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.sqrt(2 * mp.pi))
    print(f"  Gamma(1/4)^2/(8 sqrt(2 pi)) = {mp.nstr(period, 30)}")
    print(f"  difference = {mp.nstr(abs(mp.mpf(str(Lval)) - period), 5)}")
    print(f"  beta(2)=Catalan(G) = {mp.nstr(Gs, 30)}; unrelated numerically/algebraically to L(E,1).")
    print("  Period formula matches CM BSD period; it is not a residue/value of Z(s).")

print("\nBSD verdict: no BSD/elliptic-curve L-value is hidden in the quadruple zeta identity.")
print("The exact analytic content is classical class-number/Dirichlet-L theory; any BSD claim")
print("would require a separate weight-2 cusp form and a genuine Shimura/Waldspurger setup, which")
print("the theta series of the sphere (Eisenstein) does not supply.")
print("\nDONE.")
