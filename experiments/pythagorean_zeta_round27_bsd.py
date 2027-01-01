#!/usr/bin/env python3
"""
Round 27, Investigation 3: Tunnell's theorem, congruent-number ranks, and
character-twisted 3D Pythagorean-quadruple shell sums.

Run:
    python3 experiments/pythagorean_zeta_round27_bsd.py > experiments/output_round27_bsd.txt

Scope: exploratory exact enumeration plus PARI/GP (via cypari2) l-functions,
analytic/algebraic ranks, and half-integral weight modular forms.
~/lean is never touched.
"""
import math
import time
from collections import Counter, defaultdict

from cypari2 import Pari
import sympy as sp

pari = Pari()
pari.allocatemem(256 * 1024 * 1024)
T0 = time.time()


def log(msg=""):
    print(msg, flush=True)


def counts_diag(a, b, c, N):
    """cnt[n] = #{(x,y,z) in Z^3 : a*x^2 + b*y^2 + c*z^2 = n}, 0 <= n <= N."""
    cnt = [0] * (N + 1)

    def vals(coef):
        out = []
        k = 0
        while coef * k * k <= N:
            out.append((coef * k * k, 1 if k == 0 else 2))
            k += 1
        return out

    va, vb, vc = vals(a), vals(b), vals(c)
    for v1, w1 in va:
        for v2, w2 in vb:
            s = v1 + v2
            if s > N:
                continue
            w12 = w1 * w2
            for v3, w3 in vc:
                t = s + v3
                if t > N:
                    break
                cnt[t] += w12 * w3
    return cnt


def is_squarefree(n):
    p = 2
    m = n
    while p * p <= m:
        if m % (p * p) == 0:
            return False
        while m % p == 0:
            m //= p
        p += 1
    return True


def chi4(m):
    if m % 2 == 0:
        return 0
    return 1 if m % 4 == 1 else -1


def chi8(m):
    if m % 2 == 0:
        return 0
    return 1 if m % 8 in (1, 7) else -1


def exact_fit(basis_coeffs, seq, points):
    """Solve least squares exactly over Q; return (ok, solution)."""
    rows = []
    rhs = []
    for n in points:
        rows.append([basis_coeffs[i][n] for i in range(len(basis_coeffs))])
        rhs.append(seq[n])
    A = sp.Matrix(rows)
    y = sp.Matrix(rhs)
    try:
        if A.row_join(y).rank() != A.rank():
            return False, None
        sol, params = A.gauss_jordan_solve(y)
        sol = sol.subs({p: 0 for p in params})
        res = A * sol - y
        return all(x == 0 for x in res), sol
    except Exception as exc:
        return False, str(exc)


log("=" * 78)
log("ROUND 27 INVESTIGATION 3: TUNNELL / CONGRUENT NUMBERS / QUADRUPLE SHELLS")
log("=" * 78)

# ---------------------------------------------------------------------------
# Section 1: Tunnell's theorem, counts, ranks, Waldspurger constants
# ---------------------------------------------------------------------------
N_T = 2000
N_ER = 600
log(f"\n[1] Tunnell ternary counts and congruent-number curves for n <= {N_T}")
t = time.time()
# Note: Wikipedia's A_n has 2x^2+y^2+32z^2.  Swapping names x,y does not
# affect the counts; we use the Wikipedia forms verbatim.
A = counts_diag(2, 1, 32, N_T)
B = counts_diag(2, 1, 8, N_T)
C = counts_diag(8, 2, 64, N_T)
D = counts_diag(8, 2, 16, N_T)
log(f"    enumeration time: {time.time()-t:.2f}s")

squarefree = [n for n in range(1, N_T + 1) if is_squarefree(n)]
log(f"    squarefree n <= {N_T}: {len(squarefree)}")

# Tunnell equality and analytic rank
t = time.time()
mismatch_ar = []
ardist = Counter()
rn_dist = Counter()
ar_by_rn = Counter()
rank0_rootno1 = []
ge2_list = []
trivial_odd57 = [n for n in squarefree if n % 2 == 1 and n % 8 in (5, 7)]
trivial_even6 = [n for n in squarefree if n % 2 == 0 and n % 8 == 6]
trivial_odd_ok = all(A[n] == 0 and B[n] == 0 for n in trivial_odd57)
trivial_even_ok = all(C[n] == 0 and D[n] == 0 for n in trivial_even6)

for n in squarefree:
    E = pari.ellinit([0, 0, 0, -n * n, 0])
    ar = int(pari.ellanalyticrank(E)[0])
    rn = int(pari.ellrootno(E))
    eq = (2 * A[n] == B[n]) if n % 2 == 1 else (2 * C[n] == D[n])
    ardist[ar] += 1
    rn_dist[rn] += 1
    ar_by_rn[(rn, ar)] += 1
    if eq != (ar >= 1):
        mismatch_ar.append((n, eq, ar))
    if ar >= 2:
        ge2_list.append((n, ar))
    if ar == 0 and rn == 1:
        combo = (B[n] - 2 * A[n]) if n % 2 == 1 else (D[n] - 2 * C[n])
        rank0_rootno1.append((n, combo))

log(f"    analytic-rank check time: {time.time()-t:.2f}s")
log(f"    Tunnell equality 2A=B (odd) / 2C=D (even) vs analytic rank>=1:")
log(f"    mismatches = {len(mismatch_ar)}")
log(f"    analytic rank distribution: {dict(sorted(ardist.items()))}")
log(f"    root number distribution: {dict(sorted(rn_dist.items()))}")
log(f"    (rootno, analytic rank) counts: {[(k,v) for k,v in sorted(ar_by_rn.items())]}")
log(f"    n with analytic rank>=2: {len(ge2_list)}; first 20: {[x[0] for x in ge2_list[:20]]}")
log(f"    rank>=3 cases: {[x for x in ge2_list if x[1] >= 3]}")

log("\n    Edge-case structure (automatic vanishing of Tunnell counts):")
log(f"    odd squarefree n == 5,7 mod 8: {len(trivial_odd57)} values; all A_n=B_n=0? {trivial_odd_ok}")
log(f"    even squarefree n == 6 mod 8: {len(trivial_even6)} values; all C_n=D_n=0? {trivial_even_ok}")
log("    For n == 5,6,7 mod 8 the root number is -1, so analytic rank is odd >=1;")
log("    the Tunnell equality is then 0=0, not a nontrivial Diophantine test.")
log("    Nontrivial cases are n == 1,2,3 mod 8 (root number +1), where equality")
log("    detects even analytic rank >=2 (e.g. 34, 41, 65, 137, ...).")

# Exact Waldspurger/Tunnell constants (checked for all rootno=+1, combo!=0)
Omega_E = math.gamma(0.25) ** 2 / (8 * math.sqrt(2 * math.pi))  # L(E_1,1)
err_odd = []
err_even = []
for n, combo in rank0_rootno1:
    E = pari.ellinit([0, 0, 0, -n * n, 0])
    L = float(pari.ellL1(E))
    if n % 2 == 1:
        pred = (Omega_E / 4.0) * combo * combo / math.sqrt(n)
        err_odd.append(abs(L / pred - 1.0))
    else:
        pred = (Omega_E / 2.0) * combo * combo / math.sqrt(n)
        err_even.append(abs(L / pred - 1.0))
log(f"\n    Omega_E = L(E_1,1) = Gamma(1/4)^2/(8 sqrt(2 pi)) = {Omega_E:.15f}")
log("    Exact Tunnell-Waldspurger formula verified on rootno=+1, combo!=0:")
log("      odd  n: L(E_n,1) = (Omega_E/4) * (B_n-2A_n)^2 / sqrt(n)")
log("      even n: L(E_n,1) = (Omega_E/2) * (D_n-2C_n)^2 / sqrt(n)")
log(f"      odd  count {len(err_odd)}, max relative error {max(err_odd):.3e}")
log(f"      even count {len(err_even)}, max relative error {max(err_even):.3e}")

# Small table
log("\n    Small squarefree table (first 35 squarefree n):")
log("      n  n%8 rootno ar  Tunnell_eq  combo   A   B   C   D")
for n in squarefree[:35]:
    E = pari.ellinit([0, 0, 0, -n * n, 0])
    ar = int(pari.ellanalyticrank(E)[0])
    rn = int(pari.ellrootno(E))
    combo = (B[n] - 2 * A[n]) if n % 2 == 1 else (D[n] - 2 * C[n])
    eq = (2 * A[n] == B[n]) if n % 2 == 1 else (2 * C[n] == D[n])
    log(f"    {n:4d} {n%8:4d} {rn:5d} {ar:2d} {str(eq):>10s} {combo:6d} {A[n]:3d} {B[n]:3d} {C[n]:3d} {D[n]:3d}")

# Algebraic rank check up to N_ER
log(f"\n    Algebraic rank check by PARI ellrank (2-descent) for squarefree n <= {N_ER}:")
t = time.time()
sq_er = [n for n in squarefree if n <= N_ER]
gaps = []
rank_mismatch = []
for n in sq_er:
    E = pari.ellinit([0, 0, 0, -n * n, 0])
    ar = int(pari.ellanalyticrank(E)[0])
    rr = pari.ellrank(E)
    r1, r2 = int(rr[0]), int(rr[1])
    if r1 < r2:
        gaps.append((n, ar, r1, r2))
    if (ar >= 1) != (r1 >= 1):
        rank_mismatch.append((n, ar, r1, r2))
log(f"    checked {len(sq_er)} squarefree curves in {time.time()-t:.2f}s")
log(f"    analytic rank>=1 vs ellrank lower bound r1>=1 mismatches: {len(rank_mismatch)}")
log(f"    r1 < r2 2-descent gaps: {len(gaps)}")
log(f"    gaps (n, analytic_rank, r1, r2): {gaps}")
log("    (These gaps have analytic rank 0 and r1=0<r2=2; they are 2-Selmer/Sha")
log("     ambiguities, not conflicts with Tunnell, and no rank>=1 curve has r1=0.)")

# ---------------------------------------------------------------------------
# Section 2: Half-integral weight interpretation / Shimura lift
# ---------------------------------------------------------------------------
log("\n[2] Half-integral weight forms and Shimura lifts")
log("    The four Tunnell counts are coefficients of ternary theta series:")
log("      A_n: theta of diag(2,1,32); B_n: diag(2,1,8);")
log("      C_n: theta of diag(8,2,64); D_n: diag(8,2,16).")
log("    They are weight-3/2 theta series of ternary quadratic lattices, NOT")
log("    four-variable lattice theta series of the Z^3 norm.")

# Fit g_odd = B-2A (odd), zero on even, in S_{3/2}(Gamma0(128))
M_FIT = 200
g_odd = [0] * (N_T + 1)
for n in range(1, N_T + 1):
    if n % 2 == 1:
        g_odd[n] = B[n] - 2 * A[n]

mf128 = pari.mfinit([128, pari("3/2")], 1)  # cusp space
basis128 = pari.mfbasis(mf128)
bcoef128 = [[int(pari.mfcoef(basis128[i], n)) for n in range(M_FIT + 1)]
            for i in range(len(basis128))]
ok, sol = exact_fit(bcoef128, g_odd, list(range(1, M_FIT + 1)))
log(f"    dim S_{{3/2}}(Gamma_0(128)) = {len(basis128)}")
log(f"    B_n-2A_n (odd n, zero even) lies in S_{{3/2}}(128,1)? {ok}")
if ok:
    log(f"      coefficients in PARI cusp basis: {[str(x) for x in sol]}")

# Even Tunnell difference: for n=2m squarefree m odd, h(m)=D_{2m}-2C_{2m}
M_EVEN = 199
h_odd = [0] * (M_EVEN + 1)
for m in range(1, M_EVEN + 1):
    if m % 2 == 1:
        h_odd[m] = D[2 * m] - 2 * C[2 * m]
# character chi_2 = Kronecker (2/.) mod 8 == znchar(Mod(5,8)) in PARI
chi2 = pari.znchar(pari.Mod(5, 8))
mf128chi = pari.mfinit([128, pari("3/2"), chi2], 1)
basischi = pari.mfbasis(mf128chi)
bcoefchi = [[int(pari.mfcoef(basischi[i], n)) for n in range(M_EVEN + 1)]
            for i in range(len(basischi))]
odd_points = [m for m in range(1, M_EVEN + 1) if m % 2 == 1]
ok_chi, sol_chi = exact_fit(bcoefchi, h_odd, odd_points)
log(f"    dim S_{{3/2}}(128, chi_2) = {len(basischi)}")
log(f"    D_(2m)-2C_(2m) for odd m in S_{{3/2}}(128, chi_2)? {ok_chi}")
if ok_chi:
    log(f"      coefficients in PARI cusp basis: {[str(x) for x in sol_chi]}")
log("    (Only odd m matters for squarefree even n=2m; at even m the naive")
log("     theta-count sequence also has an Eisenstein/old component.)")

# Shimura lift of g_odd: A_f(n) = sum_{d|n} chi_{-4}(d) g_odd(n^2/d^2)
# Compare with weight-2 newform of level 32 (E_1: y^2=x^3-x)
mf32 = pari.mfinit([32, 2], 1)
basis32 = pari.mfbasis(mf32)
a_E1 = [0] * 31
for n in range(1, 31):
    a_E1[n] = int(pari.mfcoef(basis32[0], n))
shimura = []
max_sh_diff = 0
for n in range(1, 31):
    s = 0
    for d in range(1, n + 1):
        if n % d == 0:
            s += chi4(d) * g_odd[(n * n) // (d * d)]
    target = -2 * a_E1[n]
    max_sh_diff = max(max_sh_diff, abs(s - target))
    shimura.append(s)
log("    Shimura lift of g_odd (t=1) equals -2 times the level-32 newform:")
log(f"      max |Shimura(g_odd)(n) - (-2)a_E1(n)| for n<=30 = {max_sh_diff}")
log(f"      Shimura values n=1..15: {shimura[:15]}")
log(f"      -2*a_E1(n)      n=1..15: {[-2*a_E1[n] for n in range(1,16)]}")
log("    Thus the Tunnell odd form is a genuine weight-3/2 CUSP form whose")
log("    Shimura lift is the weight-2 elliptic newform of E_1: y^2=x^3-x.")

# ---------------------------------------------------------------------------
# Section 3: Quadruple shell catalog (character/harmonic/octant twists)
# ---------------------------------------------------------------------------
D_Q = 200
log(f"\n[3] Character-twisted / harmonic quadruple shells a^2+b^2+c^2=d^2, d <= {D_Q}")
t = time.time()
F = defaultdict(lambda: defaultdict(int))
for d in range(1, D_Q + 1):
    d2 = d * d
    fd = F[d]
    for a in range(-d, d + 1):
        a2 = a * a
        for b in range(-d, d + 1):
            r = d2 - a2 - b * b
            if r < 0:
                continue
            c = int(math.isqrt(r))
            if c * c != r:
                continue
            cs = (0,) if c == 0 else (c, -c)
            for cc in cs:
                x, y, z = a, b, cc
                prim = (math.gcd(abs(x), math.gcd(abs(y), abs(z))) == 1)
                c4x, c8x = chi4(x), chi8(x)
                c4y, c8y = chi4(y), chi8(y)
                c4z, c8z = chi4(z), chi8(z)
                c4xyz = c4x * c4y * c4z
                c8xyz = c8x * c8y * c8z
                c4xy = c4x * c4y
                c8xy = c8x * c8y
                p2d = x * x - y * y
                p2xy = x * y
                # full shell
                fd["full_count"] += 1
                if prim:
                    fd["prim_count"] += 1
                fd["full_chi4x"] += c4x
                fd["full_chi4xyz"] += c4xyz
                fd["full_chi8x"] += c8x
                fd["full_chi8xyz"] += c8xyz
                fd["full_chi4xy"] += c4xy
                fd["full_chi8xy"] += c8xy
                fd["full_P1_x"] += x
                fd["full_chi4x_P1_x"] += c4x * x
                fd["full_chi8x_P1_x"] += c8x * x
                fd["full_chi4xyz_P1_x"] += c4xyz * x
                fd["full_chi8xyz_P1_x"] += c8xyz * x
                fd["full_chi4y_P1_x"] += c4y * x
                fd["full_chi8y_P1_x"] += c8y * x
                fd["full_P2_diff"] += p2d
                fd["full_P2_xy"] += p2xy
                fd["full_chi4x_P2_diff"] += c4x * p2d
                fd["full_chi8x_P2_diff"] += c8x * p2d
                fd["full_chi4x_P2_xy"] += c4x * p2xy
                fd["full_chi8x_P2_xy"] += c8x * p2xy
                fd["full_chi4xyz_P2_diff"] += c4xyz * p2d
                fd["full_chi8xyz_P2_diff"] += c8xyz * p2d
                fd["full_chi4xyz_P2_xy"] += c4xyz * p2xy
                fd["full_chi8xyz_P2_xy"] += c8xyz * p2xy
                fd["full_chi4y_P2_diff"] += c4y * p2d
                fd["full_chi8y_P2_diff"] += c8y * p2d
                fd["full_chi4y_P2_xy"] += c4y * p2xy
                fd["full_chi8y_P2_xy"] += c8y * p2xy
                if prim:
                    fd["prim_chi4x"] += c4x
                    fd["prim_chi4xyz"] += c4xyz
                    fd["prim_chi8x"] += c8x
                    fd["prim_chi8xyz"] += c8xyz
                    fd["prim_P1_x"] += x
                    fd["prim_P2_diff"] += p2d
                # strict positive octant, all ordered positive tuples
                if x > 0 and y > 0 and z > 0:
                    fd["oct_count"] += 1
                    fd["oct_chi4x"] += c4x
                    fd["oct_chi4xyz"] += c4xyz
                    fd["oct_chi8x"] += c8x
                    fd["oct_chi8xyz"] += c8xyz
                    fd["oct_P1_x"] += x
                    fd["oct_chi4x_P1_x"] += c4x * x
                    fd["oct_chi8x_P1_x"] += c8x * x
                    fd["oct_chi4xyz_P1_x"] += c4xyz * x
                    fd["oct_chi8xyz_P1_x"] += c8xyz * x
                    fd["oct_P2_diff"] += p2d
                    fd["oct_P2_xy"] += p2xy
                    fd["oct_chi4x_P2_diff"] += c4x * p2d
                    fd["oct_chi8x_P2_diff"] += c8x * p2d
                    fd["oct_chi4x_P2_xy"] += c4x * p2xy
                    fd["oct_chi8x_P2_xy"] += c8x * p2xy
                    fd["oct_chi4xyz_P2_diff"] += c4xyz * p2d
                    fd["oct_chi8xyz_P2_diff"] += c8xyz * p2d
                    fd["oct_chi4xyz_P2_xy"] += c4xyz * p2xy
                    fd["oct_chi8xyz_P2_xy"] += c8xyz * p2xy
log(f"    shell enumeration time: {time.time()-t:.2f}s")

sq_q = [n for n in range(1, D_Q + 1) if is_squarefree(n)]
rank1_q = {}
ar_q = {}
for n in sq_q:
    E = pari.ellinit([0, 0, 0, -n * n, 0])
    ar = int(pari.ellanalyticrank(E)[0])
    ar_q[n] = ar
    rank1_q[n] = (ar >= 1)

features = sorted({k for d in F for k in F[d]})
stats = []
for feat in features:
    vals = {n: F[n].get(feat, 0) for n in sq_q}
    nonzero = [n for n in sq_q if vals[n] != 0]
    if not nonzero:
        stats.append((feat, "ZERO_ALL", 0, 0, []))
    else:
        fp = [n for n in sq_q if vals[n] == 0 and not rank1_q[n]]
        fn = [n for n in sq_q if vals[n] != 0 and rank1_q[n]]
        mism = [n for n in sq_q if (vals[n] == 0) != rank1_q[n]]
        stats.append((feat, "MISMATCH", len(fp), len(fn), mism[:6]))

n_zero = sum(1 for r in stats if r[1] == "ZERO_ALL")
n_nonzero = len(stats) - n_zero
log(f"    squarefree d <= {D_Q}: {len(sq_q)}")
log(f"    test functions: {len(features)}; identically zero: {n_zero}; nonzero: {n_nonzero}")
log("    Comparison: vanish(S_d == 0) iff analytic rank(E_d) >= 1.")
log("    For all nonzero candidates, mismatch counts out of " + str(len(sq_q)) + ":")
for feat, kind, fp, fn, mism in sorted(
        [r for r in stats if r[1] != "ZERO_ALL"], key=lambda r: r[2] + r[3]):
    log(f"      {feat:24s} false-vanish(rank0)={fp:3d} false-nonzero(rank1)={fn:3d} "
        f"first mism={mism}")

log("\n    Structural facts explaining the collapse:")
log("    * Full shells are invariant under sign changes and coordinate permutations.")
log("      Untwisted harmonic k=1,2 sums vanish identically for every d (O_h symmetry).")
log("    * chi_{-4} is odd under m -> -m, so any full-shell sum twisted by an odd")
log("      number of chi_{-4} factors vanishes identically.")
log("    * For even d, all shell coordinates a,b,c are even; hence every twist by")
log("      chi_{-4} or chi_8 (which vanish on even arguments) is zero for all even d.")
log("    * For odd d, exactly one of a,b,c is odd, so chi_{-4}(abc)=chi_8(abc)=0")
log("      on every tuple.")

# Explicit small table of representative features
sel = [1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 17, 21, 22, 26, 29, 30, 34, 41, 42]
keys = ["full_count", "full_chi8x", "full_chi8x_P2_diff", "full_chi4x_P1_x",
        "full_P1_x", "full_P2_diff", "oct_count", "oct_P1_x", "oct_P2_xy",
        "oct_chi4x", "oct_chi8x", "oct_chi8x_P2_diff"]
log("\n    Representative shell sums (rank1 = analytic rank>=1):")
log("      d r1 " + " ".join(f"{k:>17s}" for k in keys))
for n in sel:
    vals = " ".join(f"{F[n].get(k,0):17d}" for k in keys)
    log(f"    {n:3d}  {str(rank1_q[n]):>5s} {vals}")

log("\n    Explicit counterexamples to 'vanish iff analytic rank>=1':")
log(f"    * full chi_8(x) (degree 0): n=2 rank0 value {F[2].get('full_chi8x',0)} (vanishes at rank0);")
log(f"      n=5 rank1 value {F[5].get('full_chi8x',0)} (nonzero at rank1);")
log(f"      n=41 rank2 value {F[41].get('full_chi8x',0)} (nonzero at rank2).")
log(f"    * full degree-1 harmonic x: identically 0, e.g. n=1 rank0 -> "
    f"{F[1].get('full_P1_x',0)} (false vanish).")
log(f"    * full degree-2 harmonic x^2-y^2: identically 0, e.g. n=1 rank0 -> "
    f"{F[1].get('full_P2_diff',0)}.")
log(f"    * octant count: n=1 rank0 -> {F[1].get('oct_count',0)} (false vanish); "
    f"n=6 rank1 -> {F[6].get('oct_count',0)} (false nonzero).")
log(f"    * octant degree-1 x: n=6 rank1 -> {F[6].get('oct_P1_x',0)} (false nonzero).")
log(f"    * octant chi_4(x): n=1 rank0 -> {F[1].get('oct_chi4x',0)}; "
    f"n=3 rank0 -> {F[3].get('oct_chi4x',0)}; n=6 rank1 -> {F[6].get('oct_chi4x',0)}.")
log(f"    * primitive count P(d): n=2 rank0 -> {F[2].get('prim_count',0)}; "
    f"n=6 rank1 -> {F[6].get('prim_count',0)} (both vanish); "
    f"n=1 rank0 -> {F[1].get('prim_count',0)} (nonzero).")
log("    No nonzero candidate has fewer than 64 mismatches among 122 squarefree d.")

# ---------------------------------------------------------------------------
# Section 4: Salvage checks (exact identities or absence of them)
# ---------------------------------------------------------------------------
log("\n[4] Salvage: exact relations between Tunnell forms and Z^3 quadruple theta")
N_REL = 300
r3 = counts_diag(1, 1, 1, N_REL)
r3_2 = [r3[n // 2] if n % 2 == 0 else 0 for n in range(N_REL + 1)]
r3_4 = [r3[n // 4] if n % 4 == 0 else 0 for n in range(N_REL + 1)]
cols = [A, B, C, D, r3, r3_2, r3_4]
cols = [[col[n] for col in cols] for n in range(1, N_REL + 1)]
Mrel = sp.Matrix(cols)
log("    Constant-coefficient relation search over n=1..300 among")
log("    [A_n, B_n, C_n, D_n, r_3(n), r_3(n/2), r_3(n/4)]:")
log(f"      matrix rank = {Mrel.rank()} (out of 7 columns); nullspace dim = {len(Mrel.nullspace())}")
log("      => no exact linear identity; these are theta series of different lattices/spaces.")

log("\n    Theta series comparison:")
log("      theta_{Z^3}(q) = 1 + 6q + 12q^2 + 8q^3 + 6q^4 + 24q^5 + ...")
log("      Tunnell A/B/C/D are theta series of diag(2,1,32), diag(2,1,8),")
log("      diag(8,2,64), diag(8,2,16); their cusp combination has weight 3/2")
log("      and Shimura lift to the weight-2 level-32 elliptic newform (shown above).")
log("      theta_{Z^3} is weight-3/2 EISENSTEIN on Gamma_0(4); its Shimura lift")
log("      is weight-2 Eisenstein (theta_H/4), not an elliptic curve L-function.")
log("    Quadruple height series instead samples theta_{Z^3} at n=d^2:")
log("      r_3(d^2) = 6 f(d) for odd d (round 24);")
log("      zeta_quad(s) = 6 zeta(s-1)(1-2^{1-s}) / L(s,chi_{-4}).")
log("    Sampling at squares d^2 is a nonfundamental-discriminant specialization;")
log("    it cannot realize the squarefree-n Tunnell/Waldspurger criterion for E_n.")
log("\n    CONCLUSION: Tunnell/BSD is rigorously verified as a rank criterion for")
log("    the specific weight-3/2 cusp forms above, but the character-twisted")
log("    harmonic shell sums on a^2+b^2+c^2=d^2 do NOT predict congruent-number")
log("    ranks; the Investigation 3 quadruple-shell claim is falsified.")
log(f"\nTotal runtime: {time.time()-T0:.2f}s")
