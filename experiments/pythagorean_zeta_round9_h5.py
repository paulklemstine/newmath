#!/usr/bin/env python3
"""
Round 9 experiments (2026-12-29): class number 5, weight-1 newform 47.1.b.a,
and the finite part of P_K(s) at s = 1.

Fields:
  D = -47 : O_K = Z[(1+sqrt(-47))/2], N(a+b eta) = a^2+ab+12b^2, h=5, Cl=C5
  D = -79 : N(a+b eta) = a^2+ab+20b^2, h=5, Cl=C5   (second verification field)
  D = -103: N(a+b eta) = a^2+ab+26b^2, h=5, Cl=C5   (structure check)
  D = -127: N(a+b eta) = a^2+ab+32b^2, h=5, Cl=C5   (structure check)

Tasks:
  1. Gauss reduction of forms, multiplication table via split-prime composition,
     confirm Cl(K) = C5 and find a generator (we choose g = class of (2,1,c),
     so that the class exponent e of prime 2 is 1).
  2. Build the five class-group characters chi_k(g)=zeta_5^k; compute
     L_K(s,chi_k) by Euler products over primes <= P (P=200000 for D=-47,
     P=100000 for D=-79).  Since L(s,chi_k)=L(s,chi_{5-k}) is real, only k=1,2
     are needed:
        P_K(s) = (2/(5 zeta(2s))) [ zeta_K(s) + 2 L(s,chi_1) + 2 L(s,chi_2) ].
  3. Direct box sums of primitive elements (gcd(a,b)=1) for D=-47 at s=2,3,
     M up to 1000, with empirical O(M^-2)/O(M^-4) tail fits, plus residue check
     (s-1)P_K(s) -> 12/(pi sqrt(47)).
  4. Fetch LMFDB newform 47.1.b.a (q-expansion / traces) and match with the
     order-5 class-group Hecke L-function: for split p, a_p = 2 cos(2 pi e/5)
     (e = exponent of the class of p), inert p: 0, ramified p=47: 1.
     Compare traces a_n+a_n' with the LMFDB trace list for all n <= 2000.
  5. Verify the formula for D=-79 at s=2,3; check reduced forms/C5 for
     D=-103 and D=-127.
  6. Finite part at s=1.  Using the elementary identity
        P_K(s) = Z_Q(s)/zeta(2s),  Z_Q(s)=sum_{(a,b)!=0} N(a+b eta)^{-s},
     Kronecker's limit formula gives the constant term
        C_K = (4 pi/(sqrt|D| zeta(2))) [ gamma - log sqrt|D|
                                         - log|eta(tau_K)|^2 - zeta'(2)/zeta(2) ],
     tau_K = (1+i sqrt|D|)/2 (principal form [1,1,(1-D)/4]).
     We verify this against an independent fast theta-series evaluation of
     Z_Q(s) near s=1, and decompose C_K via zeta_K and sum_{chi!=1} L(1,chi).
  7. Optional: theta-series partial zetas over the 5 reduced forms at s=1
     give L(1,chi_1), L(1,chi_2) explicitly and check the character sum at s=1.

Requires: numpy, mpmath; curl for the LMFDB API (fallback to cached JSON or
embedded first 100 traces if offline).
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
import mpmath as mp

mp.mp.dps = 50

P_MAIN = 200000
P_SECOND = 100000

# First 100 traces of a_n (in Q(sqrt 5)) for LMFDB newform 47.1.b.a,
# used only if the API cannot be reached.  traces[n-1] = Tr(a_n).
TRACE_FALLBACK = [
    2, -1, -1, 1, 0, -2, -1, -2, 1, 0, 0, 2, 0, 3, 0, 0, -1, 2, 0, 0, -2, 0,
    0, 1, 2, 0, -2, -3, 0, 0, 0, 2, 0, -2, 0, -2, -1, 0, 0, 0, 0, 1, 0, 0, 0,
    0, 2, 0, 1, -1, 3, 0, -1, 1, 0, 1, 0, 0, -1, 0, -1, 0, 2, -1, 0, 0, 0, 2,
    0, 0, -1, -1, 0, -2, -1, 0, 0, 0, -1, 0, 0, 0, 4, -1, 0, 0, 0, 0, -1, 0,
    0, 0, 0, -1, 0, -1, -1, -3, 0, 1,
]


# ---------------------------------------------------------------------------
# Basic number theory (adapted from round 6)
# ---------------------------------------------------------------------------
def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if s[i]]


def tonelli(n, p):
    """A square root of n mod odd prime p, or None if a non-residue."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        s += 1
        q //= 2
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


def reduce_form(a, b, c, D):
    """Gauss-reduce a primitive positive-definite form (a,b,c) of disc D."""
    if a < 0:
        a, b, c = -a, -b, -c
    for _ in range(1000):
        if a > c:
            a, b, c = c, -b, a
        b %= 2 * a
        if b > a:
            b -= 2 * a
        c = (b * b - D) // (4 * a)
        if a > c:
            continue
        if a == c and b < 0:
            b = -b
            continue
        return (a, b, c)
    raise RuntimeError("reduction did not terminate")


def reduced_forms(D):
    """All reduced primitive positive-definite forms of discriminant D."""
    out = set()
    amax = int(math.isqrt(abs(D) // 3)) + 2
    for a in range(1, amax + 1):
        for b in range(-a, a + 1):
            if (b - D) % 2 != 0:
                continue
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if a > c:
                continue
            if math.gcd(math.gcd(a, abs(b)), abs(c)) != 1:
                continue
            if abs(b) > a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            out.add((a, b, c))
    return sorted(out)


def split_b(D, p):
    """b mod 2p with b^2 = D mod 4p if p splits/ramifies, else None."""
    if p == 2:
        for b in range(0, 4):
            if (b * b - D) % 8 == 0:
                return b
        return None
    if D % p == 0:
        return 0 if D % 2 == 0 else p
    r = tonelli(D % p, p)
    if r is None:
        return None
    par = D % 2
    b = r if (r % 2 == par) else r + p
    assert (b * b - D) % (4 * p) == 0
    return b % (2 * p)


def prep_field(D, P):
    """For every prime <= P: splitting type and reduced-form class index."""
    rf = reduced_forms(D)
    idx = {f: i for i, f in enumerate(rf)}
    data = []
    for p in primes_upto(P):
        if D % p == 0:
            b = split_b(D, p)
            c = (b * b - D) // (4 * p)
            data.append((p, "ram", idx[reduce_form(p, b, c, D)]))
        else:
            b = split_b(D, p)
            if b is None:
                data.append((p, "inert", None))
            else:
                c = (b * b - D) // (4 * p)
                data.append((p, "split", idx[reduce_form(p, b, c, D)]))
    return rf, idx, data


def compose_via_primes(D, p, b_p, q, b_q):
    """Compose two split-prime forms [p,b_p,*], [q,b_q,*] via CRT."""
    inv = pow(p, -1, q)
    k = (((b_q - b_p) // 2) * inv) % q
    B = b_p + 2 * p * k
    assert (B * B - D) % (4 * p * q) == 0
    c = (B * B - D) // (4 * p * q)
    return reduce_form(p * q, B, c, D)


def multiplication_table(D, rf, idx):
    """Class-group multiplication table from split-prime representatives."""
    reps = {}
    for p in primes_upto(5000):
        if p == 2 or D % p == 0:
            continue
        b = split_b(D, p)
        if b is None:
            continue
        c = (b * b - D) // (4 * p)
        e = idx[reduce_form(p, b, c, D)]
        reps.setdefault(e, []).append((p, b))
    h = len(rf)
    for e in range(h):
        assert len(reps.get(e, [])) >= 2, (D, e, reps.get(e))
    table = [[0] * h for _ in range(h)]
    for i in range(h):
        for j in range(h):
            p, b = reps[i][0]
            q, bq = reps[j][0] if reps[j][0][0] != p else reps[j][1]
            table[i][j] = idx[compose_via_primes(D, p, b, q, bq)]
    return table


def c5_structure(D, rf, idx):
    """Return table, identity, generator g (class of prime above 2), exponent map."""
    h = len(rf)
    assert h == 5, (D, h)
    table = multiplication_table(D, rf, idx)
    ident = next(i for i in range(h) if all(table[i][j] == j for j in range(h)))
    # generator = class of the split prime form (2,1,(1-D)/8); all our D == 1 mod 8
    gform = (2, 1, (1 - D) // 8)
    g = idx.get(gform)
    if g is None or g == ident:
        g = next(i for i in range(h) if i != ident)
    # verify g has order 5
    cur = ident
    seen = []
    for k in range(5):
        seen.append(cur)
        cur = table[cur][g]
    assert len(set(seen)) == 5 and cur == ident
    exp = {c: k for k, c in enumerate(seen)}
    return table, ident, g, exp


def kronecker_prime(a, p):
    if p == 2:
        if a % 2 == 0:
            return 0
        return 1 if a % 8 in (1, 7) else -1
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def kronecker(a, n):
    """Kronecker symbol (a/n), n != 0."""
    if n == 0:
        return 0
    if n < 0:
        return (-1 if a < 0 else 1) * kronecker(a, -n)
    res = 1
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            k = kronecker_prime(a, p)
            if k == 0:
                return 0
            res *= k ** e
        p += 1 if p == 2 else 2
    if m > 1:
        res *= kronecker_prime(a, m)
    return res


def chi_list(d):
    q = abs(d) if d != 1 else 1
    if q == 1:
        return [0, 1]
    return [0] + [kronecker(d, n) for n in range(1, q)]


# ---------------------------------------------------------------------------
# Characters of C5 and Hecke L-functions by Euler products
# ---------------------------------------------------------------------------
COS1 = [2 * mp.cos(2 * mp.pi * e / 5) for e in range(5)]  # chi_1 local angle
COS2 = [2 * mp.cos(4 * mp.pi * e / 5) for e in range(5)]  # chi_2 local angle


def L_pair_C5(data, s, exp_map):
    """Return (L0_euler, L1, L2) where Lk = L_K(s, chi_k), chi_k(g)=zeta_5^k.

    L0_euler is the truncated trivial-character Euler product (for comparison
    with the exact zeta_K(s)=zeta(s)L(s,chi_D)); L1,L2 are exact products over
    primes in data.  All three are real.
    """
    L0 = mp.mpf(1)
    L1 = mp.mpf(1)
    L2 = mp.mpf(1)
    for p, typ, ix in data:
        x = mp.power(p, -s)
        if typ == "inert":
            f = 1 / (1 - x * x)
            L0 *= f
            L1 *= f
            L2 *= f
        elif typ == "ram":
            e = exp_map[ix]
            assert e == 0, ("ramified class not trivial in C5", p, e)
            f = 1 / (1 - x)
            L0 *= f
            L1 *= f
            L2 *= f
        else:
            e = exp_map[ix]
            # k=0: local factor 1/(1-x)^2
            L0 *= 1 / ((1 - x) * (1 - x))
            L1 *= 1 / (1 - COS1[e] * x + x * x)
            L2 *= 1 / (1 - COS2[e] * x + x * x)
    return L0, L1, L2


def zeta_K_exact(D, s):
    """zeta_K(s) = zeta(s) L(s, chi_D), for s != 1."""
    return mp.zeta(s) * mp.dirichlet(s, chi_list(D))


def formula_C5(D, s, L1, L2, L0=None):
    if L0 is None:
        L0 = zeta_K_exact(D, s)
    return (mp.mpf(2) / 5) * (L0 + 2 * L1 + 2 * L2) / mp.zeta(2 * s)


# ---------------------------------------------------------------------------
# Direct box sums of primitive elements
# ---------------------------------------------------------------------------
def prim_box(Q, s_int, M):
    """Sum Q(a,b)^(-s) over gcd(a,b)=1, |a|,|b| <= M (float64)."""
    total_rows = []
    aa = np.arange(-M, M + 1, dtype=np.int64)
    aabs = np.abs(aa)
    for b in range(-M, M + 1):
        q = Q(aa, b)
        g = np.gcd(aabs, abs(b))
        mask = (g == 1) & (q > 0)
        qf = q[mask].astype(np.float64)
        total_rows.append(float(np.sum(1.0 / qf ** s_int)))
    return math.fsum(total_rows)


def norm_form(D):
    C = (1 - D) // 4
    return lambda a, b: a * a + a * b + C * b * b


# ---------------------------------------------------------------------------
# Fast theta-series evaluation of Epstein zeta Z_Q(s) = sum' Q(m,n)^(-s)
# ---------------------------------------------------------------------------
def q_values(A, B, C, Qmax):
    N = int(mp.sqrt(mp.mpf(Qmax) / mp.mpf(min(A, C)))) + 4
    vals = []
    for m in range(-N, N + 1):
        for n in range(-N, N + 1):
            if m == 0 and n == 0:
                continue
            q = A * m * m + B * m * n + C * n * n
            if q <= Qmax:
                vals.append(q)
    return vals


def Z_theta(s, A, B, C, Qmax=80, Qmax_dual=300):
    """Epstein zeta of Q(m,n)=A m^2+B mn+C n^2 (D=B^2-4AC<0) via theta/Mellin.

    Exact for Re s > 1 and meromorphic continuation to all s != 1:
      theta_Q(t) = 2/(sqrt|D| t) * theta_{Q*}(4/(|D| t)),  Q*(x,y)=C x^2-Bxy+A y^2.
    The dual sum is evaluated at argument pi*(4/|D|)*Q*, so it needs a larger
    Qmax_dual than the direct sum (for D=-47, c=4/47; Qmax_dual=300 makes the
    neglected tail < exp(-80)).
    """
    D = -(B * B - 4 * A * C)
    sqrtD = mp.sqrt(D)
    qs = q_values(A, B, C, Qmax)
    qss = q_values(C, -B, A, Qmax_dual)
    I1 = mp.mpf(0)
    I2 = mp.mpf(0)
    c = mp.mpf(4) / D
    for q in qs:
        a = mp.pi * q
        I1 += a ** (-s) * mp.gammainc(s, a)
    for q in qss:
        a = mp.pi * c * q
        I2 += a ** (s - 1) * mp.gammainc(1 - s, a)
    I2 *= 2 / sqrtD
    I3 = 2 / sqrtD / (s - 1) - 1 / s
    return (mp.pi ** s / mp.gamma(s)) * (I1 + I2 + I3)


def epstein_finite_part_theta(A, B, C, hs=("1e-3", "1e-4", "1e-5")):
    """Constant term of Z_Q(s) at s=1 via symmetric evaluations + quadratic fit.

    F(h)=[Z(1+h)+Z(1-h)]/2 = C0 + c2 h^2 + c4 h^4 + ...; fit in x=h^2.
    """
    xs = []
    ys = []
    for hstr in hs:
        h = mp.mpf(hstr)
        y = (Z_theta(1 + h, A, B, C) + Z_theta(1 - h, A, B, C)) / 2
        xs.append(h * h)
        ys.append(y)
    # Lagrange extrapolation of degree 2 polynomial in x to x=0
    total = mp.mpf(0)
    for i in range(3):
        li = mp.mpf(1)
        for j in range(3):
            if i != j:
                li *= (-xs[j]) / (xs[i] - xs[j])
        total += ys[i] * li
    return total


# ---------------------------------------------------------------------------
# LMFDB newform 47.1.b.a
# ---------------------------------------------------------------------------
def fetch_lmfdb_47():
    url = "https://www.lmfdb.org/api/mf_newforms/?_format=json&label=47.1.b.a"
    rec = None
    source = None
    try:
        out = subprocess.run(
            ["curl", "-sS", "-L", "--max-time", "30", "-A", "Mozilla/5.0",
             "-H", "Accept: application/json", url],
            capture_output=True, text=True, timeout=40,
        )
        if out.returncode == 0 and out.stdout.strip().startswith("{"):
            data = json.loads(out.stdout)
            rec = data["data"][0]
            source = "LMFDB API (curl)"
    except Exception as exc:  # noqa: BLE001
        print(f"  [LMFDB curl failed: {exc!r}]")
    if rec is None and os.path.exists("/tmp/opencode/lmfdb_47.json"):
        try:
            with open("/tmp/opencode/lmfdb_47.json") as fh:
                rec = json.load(fh)["data"][0]
            source = "cached JSON /tmp/opencode/lmfdb_47.json"
        except Exception as exc:  # noqa: BLE001
            print(f"  [cached LMFDB JSON failed: {exc!r}]")
    if rec is None:
        rec = {
            "label": "47.1.b.a",
            "qexp_display": "q+(-1+beta)q^2-beta q^3+(1-beta)q^4-q^6+...",
            "field_poly": [-1, -1, 1],
            "char_order": 2,
            "dim": 2,
            "weight": 1,
            "level": 47,
            "cm_discs": [-47],
            "traces": TRACE_FALLBACK,
            "artin_image": "10.1",
        }
        source = "embedded fallback (first 100 traces)"
    return rec, url, source


def newform_trace_sequence(D, exp_map, data, N):
    """Traces a_n + a_n' (n=1..N) of the order-5 character L-function.

    Local factors:
      split p, class exponent e:  1/(1 - a_p x + x^2), a_p=2cos(2 pi e/5),
                                  conjugate a_p'=2cos(4 pi e/5);
      inert p:                    (1-x^2)^(-1) (a_p=0, chi(p)=-1);
      ramified p (p=47):          (1-x)^(-1) (a_p=1).
    """
    # smallest prime factor sieve
    spf = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    type_by_p = {p: (typ, ix) for p, typ, ix in data if p <= N}
    local = {}
    for p in primes_upto(N):
        typ, ix = type_by_p[p]
        maxk = 1
        while p ** (maxk + 1) <= N:
            maxk += 1
        seq1 = [1.0]
        seq2 = [1.0]
        if typ == "split":
            e = exp_map[ix]
            a = float(COS1[e])
            b = float(COS2[e])
            seq1.append(a)
            seq2.append(b)
            for k in range(2, maxk + 1):
                seq1.append(a * seq1[-1] - seq1[-2])
                seq2.append(b * seq2[-1] - seq2[-2])
        elif typ == "inert":
            for k in range(1, maxk + 1):
                v = 1.0 if k % 2 == 0 else 0.0
                seq1.append(v)
                seq2.append(v)
        else:  # ramified, a_p = 1
            for k in range(1, maxk + 1):
                seq1.append(1.0)
                seq2.append(1.0)
        for k in range(1, maxk + 1):
            local[(p, k)] = (seq1[k], seq2[k])
    traces = []
    vals = []
    for n in range(1, N + 1):
        x = n
        v1 = 1.0
        v2 = 1.0
        while x > 1:
            p = spf[x]
            k = 0
            while x % p == 0:
                x //= p
                k += 1
            c1, c2 = local[(p, k)]
            v1 *= c1
            v2 *= c2
        traces.append(v1 + v2)
        vals.append((v1, v2))
    return traces, vals


def coeff_label(e):
    if e == 0:
        return "2"
    if e in (1, 4):
        return "(sqrt5-1)/2"
    return "-(1+sqrt5)/2"


def run_D47(print_out):
    D = -47
    name = "Q(sqrt(-47))"
    print("=" * 78)
    print(f"PRIMARY FIELD: {name}, D = {D}, O_K = Z[(1+sqrt(-47))/2]")
    print("  norm form N(a+b eta) = a^2 + a b + 12 b^2,  w_K = 2")
    print("=" * 78)
    rf, idx, data = prep_field(D, P_MAIN)
    h = len(rf)
    table, ident, g, exp_map = c5_structure(D, rf, idx)
    print(f"Reduced primitive positive-definite forms (Gauss reduction): h = {h}")
    for i, f in enumerate(rf):
        print(f"  class {i}: {f}   (g^{exp_map[i]})")
    print("Class-group multiplication table (rows/cols = class indices):")
    for i in range(h):
        print(f"  {i}: {table[i]}")
    print(f"Generator: g = class {g} = {rf[g]} = reduced form of prime 2")
    print(f"Exponent map class -> e (class = g^e): {exp_map}")
    # verify conjugation = inverse
    inv_ok = True
    for i, (a, b, c) in enumerate(rf):
        j = idx[(a, -b, c)] if (a, -b, c) in idx else idx[reduce_form(a, -b, c, D)]
        if (exp_map[i] + exp_map[j]) % 5 != 0:
            inv_ok = False
    print(f"Conjugation class [a,-b,c] = inverse (g^e -> g^(-e)): {inv_ok}")
    print("Small primes: splitting type and class exponent e (class = g^e):")
    small_line = []
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if D % p == 0:
            small_line.append(f"{p}:ram(e=0)")
            continue
        b = split_b(D, p)
        if b is None:
            small_line.append(f"{p}:inert")
        else:
            c = (b * b - D) // (4 * p)
            i = idx[reduce_form(p, b, c, D)]
            small_line.append(f"{p}:split(e={exp_map[i]})")
    print("  " + ", ".join(small_line))
    print(f"Euler-product prime cut-off for D=-47: P = {P_MAIN}")
    print("Formula: P_K(s) = (2/(5 zeta(2s))) [zeta_K + 2L(chi_1)+2L(chi_2)]")
    print()

    Q = norm_form(D)
    M_list = [200, 400, 600, 800, 1000]
    results = {}
    for s_int in [2, 3]:
        s = mp.mpf(s_int)
        L0e, L1, L2 = L_pair_C5(data, s, exp_map)
        L0 = zeta_K_exact(D, s)
        f_exact = formula_C5(D, s, L1, L2, L0)
        f_euler = formula_C5(D, s, L1, L2, L0e)
        results[s_int] = (f_exact, f_euler, L0, L0e, L1, L2)
        print(f"s = {s_int}:")
        print(f"  L(chi_0)=zeta_K exact = {mp.nstr(L0, 16)}")
        print(f"  L(chi_0) Euler (P={P_MAIN}) = {mp.nstr(L0e, 16)}"
              f"   (exact-Euler = {mp.nstr(L0 - L0e, 4)})")
        print(f"  L(chi_1)=L(chi_4) = {mp.nstr(L1, 16)}")
        print(f"  L(chi_2)=L(chi_3) = {mp.nstr(L2, 16)}")
        print(f"  formula P_K({s_int}) [trivial char exact] = {mp.nstr(f_exact, 18)}")
        print(f"  formula P_K({s_int}) [all Euler products] = {mp.nstr(f_euler, 18)}")
        print(f"  (all-Euler shift = {mp.nstr(f_euler - f_exact, 4)})")
        for M in M_list:
            direct = prim_box(Q, s_int, M)
            diff = direct - float(f_exact)
            scale = M ** 2 if s_int == 2 else M ** 4
            print(f"  box M={M:4d}: direct = {direct:.15f}   "
                  f"direct-formula = {diff:+.4e}   "
                  f"(diff*M^{2 if s_int == 2 else 4} = {diff * scale:+.5f})")
        print()

    # residue check
    print("-" * 78)
    print("Residue check from the character formula, D=-47:")
    target = 12 / (mp.pi * mp.sqrt(47))
    print(f"  prediction 12/(pi sqrt(47)) = {mp.nstr(target, 18)}")
    print("  s             (s-1)P_K(s)          L(chi_1)          L(chi_2)")
    vals = []
    for sval in ["1.05", "1.02", "1.01", "1.005", "1.001", "1.0001", "1.00001"]:
        s = mp.mpf(sval)
        L0 = zeta_K_exact(D, s)
        L1 = L_pair_C5(data, s, exp_map)[1]
        L2 = L_pair_C5(data, s, exp_map)[2]
        Pval = formula_C5(D, s, L1, L2, L0)
        f = (s - 1) * Pval
        vals.append((sval, f))
        print(f"  {sval:>8s}  {mp.nstr(f, 18):>18s}  {mp.nstr(L1, 14):>16s}  "
              f"{mp.nstr(L2, 14):>16s}")
    x1 = mp.mpf(vals[-2][0]) - 1
    x2 = mp.mpf(vals[-1][0]) - 1
    f1, f2 = vals[-2][1], vals[-1][1]
    intercept = (x1 * f2 - x2 * f1) / (x1 - x2)
    print(f"  linear extrapolation of last two points to s=1: {mp.nstr(intercept, 18)}")
    print(f"  intercept - target = {mp.nstr(intercept - target, 4)}")
    print()

    # ---- newform match ----
    print("-" * 78)
    print("Match with weight-1 newform 47.1.b.a (LMFDB):")
    rec, url, source = fetch_lmfdb_47()
    traces_lmfdb = rec.get("traces", [])
    print(f"  URL: {url}")
    print(f"  retrieved from: {source}")
    print(f"  label={rec.get('label')} weight={rec.get('weight')} level={rec.get('level')} "
          f"dim={rec.get('dim')} char_order={rec.get('char_order')} "
          f"field_poly={rec.get('field_poly')} cm_discs={rec.get('cm_discs')}")
    print(f"  qexp_display: {rec.get('qexp_display')}")
    print()
    print("  Table for primes p <= 100: e = class exponent (class = g^e);")
    print("  for split p, a_p = 2cos(2 pi e/5) in Q(sqrt5); inert a_p=0; ram a_p=1.")
    print("  'our tr' = a_p + a_p' ; LMFDB trace = Tr(a_p).")
    data_by_p = {p: (typ, ix) for p, typ, ix in data}
    print("  p    type    e    a_p (numeric)   exact a_p        our tr   LMFDB tr  ok")
    for p in primes_upto(100):
        typ, ix = data_by_p[p]
        if typ == "inert":
            e_str, ap_str, exact, tr, ltr = "-", "0", "0", 0.0, traces_lmfdb[p - 1] if p - 1 < len(traces_lmfdb) else None
        elif typ == "ram":
            e_str, ap_str, exact, tr, ltr = "0", "1", "1", 2.0, traces_lmfdb[p - 1] if p - 1 < len(traces_lmfdb) else None
        else:
            e = exp_map[ix]
            ap = float(COS1[e])
            apc = float(COS2[e])
            e_str = str(e)
            ap_str = f"{ap:+.6f}"
            exact = coeff_label(e)
            tr = ap + apc
            ltr = traces_lmfdb[p - 1] if p - 1 < len(traces_lmfdb) else None
        ok = "YES" if ltr is not None and abs(tr - ltr) < 1e-6 else ("n/a" if ltr is None else "NO")
        print(f"  {p:<4d} {typ:<6s} {e_str:>3s}  {ap_str:>13s}   {exact:<15s} "
              f"{tr:6.1f}   {str(ltr):>7s}  {ok}")
    print()
    Ncheck = min(2000, len(traces_lmfdb))
    if Ncheck > 0:
        tr_seq, _ = newform_trace_sequence(D, exp_map, data, Ncheck)
        mism = 0
        max_dev = 0.0
        for n in range(1, Ncheck + 1):
            tval = tr_seq[n - 1]
            round_t = round(tval)
            dev = abs(tval - round_t)
            max_dev = max(max_dev, dev)
            if round_t != traces_lmfdb[n - 1]:
                mism += 1
        print(f"  Full trace check for n=1..{Ncheck} "
              f"({source}): mismatches={mism}, max|trace-round|= {max_dev:.2e}")
    print()

    # ---- finite part ----
    print("-" * 78)
    print("Finite part at s=1 for D=-47:")
    print("  theta-series Epstein finite parts for all 5 reduced forms:")
    fp_list = []
    for f in rf:
        fp = epstein_finite_part_theta(*f)
        fp_list.append(fp)
        print(f"    form {f}: FP Z_Q(s) = {mp.nstr(fp, 22)}")
    FPZ = fp_list[0]
    sqrtD = mp.sqrt(47)
    tau = (1 + 1j * sqrtD) / 2
    q = mp.exp(2j * mp.pi * tau)
    eta = mp.exp(mp.log(q) / 24) * mp.qp(q)
    log_eta_sq = 2 * mp.re(mp.log(eta))
    FP_eta = (4 * mp.pi / sqrtD) * (mp.euler - mp.log(sqrtD) - log_eta_sq)
    print(f"  tau_K = (1+i sqrt47)/2, log|eta(tau_K)|^2 = {mp.nstr(log_eta_sq, 22)}")
    print(f"  FP Z_Q principal (theta) = {mp.nstr(FPZ, 22)}")
    print(f"  FP Z_Q principal (Kronecker eta formula) = {mp.nstr(FP_eta, 22)}")
    print(f"  difference = {mp.nstr(FPZ - FP_eta, 4)}")
    # B = FP zeta_K from two independent routes
    L1chi = mp.pi * 5 / sqrtD  # L(1,chi_D)=2 pi h/(w sqrt D), h=5,w=2
    def g_of_t(t):
        return mp.zeta(1 + t) * mp.dirichlet(1 + t, chi_list(D)) - L1chi / t
    ts = [mp.mpf("1e-4"), mp.mpf("5e-5"), mp.mpf("2.5e-5")]
    gs = [g_of_t(t) for t in ts]
    # quadratic extrapolation in t to t=0
    B_zetaK = mp.mpf(0)
    for i in range(3):
        li = mp.mpf(1)
        for j in range(3):
            if i != j:
                li *= (-ts[j]) / (ts[i] - ts[j])
        B_zetaK += gs[i] * li
    B_theta = sum(fp_list) / 2  # sum_c FP Z_Qc = w * FP zeta_K, w=2
    print(f"  FP zeta_K (from zeta(s)L(s,chi_D), quadratic extrap) = {mp.nstr(B_zetaK, 22)}")
    print(f"  (1/w) sum_c FP Z_Qc = {mp.nstr(B_theta, 22)}  diff = {mp.nstr(B_theta - B_zetaK, 4)}")
    # S1 = sum_{chi != 1} L(1,chi)
    S1 = mp.mpf(5) / 2 * FPZ - B_zetaK
    # individual L(1,chi_k) from theta partial zetas
    nontriv_L = {}
    for k in [1, 2]:
        tot = mp.mpc(0)
        for i in range(5):
            tot += mp.exp(2j * mp.pi * k * exp_map[i] / 5) * fp_list[i]
        nontriv_L[k] = mp.re(tot / 2)
    print(f"  L(1,chi_1) from theta partials = {mp.nstr(nontriv_L[1], 20)}")
    print(f"  L(1,chi_2) from theta partials = {mp.nstr(nontriv_L[2], 20)}")
    print(f"  2 L(1,chi_1)+2 L(1,chi_2) = {mp.nstr(2*nontriv_L[1]+2*nontriv_L[2], 20)}")
    print(f"  S1 = (h/w) FP Z_Q - FP zeta_K = {mp.nstr(S1, 20)}"
          f"   diff = {mp.nstr(S1 - (2*nontriv_L[1]+2*nontriv_L[2]), 4)}")
    z2 = mp.zeta(2)
    zp2 = mp.diff(mp.zeta, 2)
    C_theta = FPZ / z2 - (4 * mp.pi / sqrtD) * zp2 / (z2 * z2)
    C_eta = (4 * mp.pi / (sqrtD * z2)) * (
        mp.euler - mp.log(sqrtD) - log_eta_sq - zp2 / z2)
    C_char = (mp.mpf(2) / 5) / z2 * (
        S1 + B_zetaK - 2 * (mp.pi * 5 / sqrtD) * zp2 / z2)
    print("  Finite part C_K = constant term of P_K(s) at s=1:")
    print(f"    C_K (from theta FP Z_Q) = {mp.nstr(C_theta, 24)}")
    print(f"    C_K (Kronecker eta formula) = {mp.nstr(C_eta, 24)}"
          f"  diff = {mp.nstr(C_theta - C_eta, 4)}")
    print(f"    C_K (character decomposition S1+B) = {mp.nstr(C_char, 24)}"
          f"  diff = {mp.nstr(C_theta - C_char, 4)}")
    print(f"    zeta(2) = {mp.nstr(z2, 20)}, zeta'(2) = {mp.nstr(zp2, 20)}")
    print()
    return rf, idx, data, exp_map, results


def run_D79(print_out):
    D = -79
    print("=" * 78)
    print("SECOND FIELD: Q(sqrt(-79)), D = -79, O_K = Z[(1+sqrt(-79))/2]")
    print("  norm form N(a+b eta) = a^2 + a b + 20 b^2, w_K = 2")
    print("=" * 78)
    rf, idx, data = prep_field(D, P_SECOND)
    h = len(rf)
    table, ident, g, exp_map = c5_structure(D, rf, idx)
    print(f"Reduced primitive positive-definite forms: h = {h}")
    for i, f in enumerate(rf):
        print(f"  class {i}: {f}   (g^{exp_map[i]})")
    print("Class-group multiplication table:")
    for i in range(h):
        print(f"  {i}: {table[i]}")
    print(f"Generator: g = class {g} = {rf[g]} = reduced form of prime 2")
    print(f"Exponent map class -> e: {exp_map}")
    inv_ok = True
    for i, (a, b, c) in enumerate(rf):
        j = idx[(a, -b, c)] if (a, -b, c) in idx else idx[reduce_form(a, -b, c, D)]
        if (exp_map[i] + exp_map[j]) % 5 != 0:
            inv_ok = False
    print(f"Conjugation class = inverse: {inv_ok}")
    print(f"Euler-product prime cut-off: P = {P_SECOND}")
    print("Formula: P_K(s) = (2/(5 zeta(2s))) [zeta_K + 2L(chi_1)+2L(chi_2)]")
    print()
    Q = norm_form(D)
    for s_int in [2, 3]:
        s = mp.mpf(s_int)
        L0e, L1, L2 = L_pair_C5(data, s, exp_map)
        L0 = zeta_K_exact(D, s)
        f_exact = formula_C5(D, s, L1, L2, L0)
        print(f"s = {s_int}:")
        print(f"  L(chi_0)=zeta_K exact = {mp.nstr(L0, 16)}")
        print(f"  L(chi_1)=L(chi_4) = {mp.nstr(L1, 16)}")
        print(f"  L(chi_2)=L(chi_3) = {mp.nstr(L2, 16)}")
        print(f"  formula P_K({s_int}) = {mp.nstr(f_exact, 18)}")
        for M in [200, 400, 600, 800]:
            direct = prim_box(Q, s_int, M)
            diff = direct - float(f_exact)
            scale = M ** 2 if s_int == 2 else M ** 4
            print(f"  box M={M:4d}: direct = {direct:.15f}   "
                  f"direct-formula = {diff:+.4e}   "
                  f"(diff*M^{2 if s_int == 2 else 4} = {diff * scale:+.5f})")
        print()
    print()


def check_structure_only(D):
    rf, idx, data = prep_field(D, 1000)
    h = len(rf)
    table, ident, g, exp_map = c5_structure(D, rf, idx)
    print(f"D = {D}: reduced forms (h={h}):")
    for i, f in enumerate(rf):
        print(f"  class {i}: {f}   (g^{exp_map[i]})")
    print(f"  multiplication table rows: {table}")
    print(f"  generator g = class {g} = {rf[g]}, exponent map = {exp_map}")
    inv_ok = True
    for i, (a, b, c) in enumerate(rf):
        j = idx[(a, -b, c)] if (a, -b, c) in idx else idx[reduce_form(a, -b, c, D)]
        if (exp_map[i] + exp_map[j]) % 5 != 0:
            inv_ok = False
    print(f"  Cl(K) = C5 (all nonidentity order 5); conjugation=inverse: {inv_ok}")
    print()


if __name__ == "__main__":
    t0 = time.time()
    print("=" * 78)
    print("ROUND 9: class number 5, weight-1 newform 47.1.b.a, finite part at s=1")
    print("=" * 78)
    print()
    run_D47(print)
    print(f"[time so far: {time.time() - t0:.1f}s]")
    print()
    run_D79(print)
    print(f"[time so far: {time.time() - t0:.1f}s]")
    print()
    print("=" * 78)
    print("STRUCTURE CHECKS FOR D = -103 AND D = -127")
    print("=" * 78)
    check_structure_only(-103)
    check_structure_only(-127)
    print(f"[total time: {time.time() - t0:.1f}s]")
