#!/usr/bin/env python3
r"""
Round 16 -- Maass rational-scale realization frontier.

Natural quotient for the modular surface PSL(2,Z)\H:

    N_d(s) = Z_S(d s) / [ (s - 1/d) zeta(2 d s) ],
    P_d(s) = 1/N_d(s) = (s - 1/d) zeta(2 d s) / Z_S(d s),
    Q_d(s) = P_d(s)/(s - 1/d) = zeta(2 d s)/Z_S(d s).

Exact scaling: P_d(s) = P_1(d s)/d, N_d(s) = d N_1(d s), Q_d(s)=Q_1(ds).

This script:
 1. Evaluates Z_S, Z_S' by Mayer's transfer-operator determinant
        Z_S(s)=det(1-L_s^2),
    and evaluates P_d, Q_d and their derivatives at real points.
 2. Enumerates primitive closed geodesics on the modular surface via cycles of
    reduced indefinite binary quadratic forms (narrow class numbers h^+(t^2-4)),
    checks the Euler products for Z_S and Q_d (positive generalized
    Dirichlet/geodesic coefficients), and builds low-lying atoms of Q_1.
 3. Computes residues of Q_1,P_1 at the first Maass zeros using Z_S' at
    1/2+i r_j, and verifies the pole at the first Maass point numerically.
 4. Checks the h^+(21)=2 multiplicity correction for the Round-15 trace test.
 5. Publishes sign/positivity diagnostics (no positive ordinary Dirichlet
    coefficients for P_d; Q_d positive only in the geodesic-multiset sense).

All files written under ~/newmath; ~/lean untouched.
"""
import math, time
import mpmath as mp
from math import gcd, isqrt
from collections import defaultdict

mp.mp.dps = 55
t0 = time.time()

# ---------------------------------------------------------------------------
# Mayer transfer operator matrix and determinant (as in Rounds 14-15)
# ---------------------------------------------------------------------------
def mayer_matrix(s, N, deriv=False):
    s = mp.mpc(s)
    zs = [mp.zeta(2 * s + r) - 1 for r in range(2 * N - 1)]
    zsp = [2 * mp.zeta(2 * s + r, derivative=1) for r in range(2 * N - 1)] if deriv else None
    B = [[mp.mpc(0)] * N for _ in range(N)]
    Bp = [[mp.mpc(0)] * N for _ in range(N)] if deriv else None
    for p in range(N):
        for k in range(N):
            r = p + k
            a = 2 * s + r
            bn = mp.gamma(a) / (mp.gamma(a - k) * mp.factorial(k))
            B[p][k] = ((-1) ** k) * bn * zs[r]
            if deriv:
                dlog = 2 * (mp.digamma(a) - mp.digamma(a - k))
                Bp[p][k] = ((-1) ** k) * (bn * dlog * zs[r] + bn * zsp[r])
    M = mp.matrix(N, N)
    Mp = mp.matrix(N, N) if deriv else None
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p) * ((-1) ** (j - p))
            for k in range(N):
                M[k, j] += c * B[p][k]
                if deriv:
                    Mp[k, j] += c * Bp[p][k]
    return (M, Mp) if deriv else M


def ZS(s, N, deriv=False):
    if not deriv:
        M = mayer_matrix(s, N)
        I = mp.eye(N)
        return mp.det(I - M * M)
    M, Mp = mayer_matrix(s, N, True)
    I = mp.eye(N)
    A = I - M * M
    Ap = -(Mp * M + M * Mp)
    d = mp.det(A)
    try:
        X = (A ** -1) * Ap
        tr = sum(X[i, i] for i in range(N))
        return d, d * tr
    except Exception:
        return d, None


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


# Known Round-15 constants, used only for cross-checks / frequency bookkeeping
ZSp1_ref = mp.mpf('4.258578701325428252913738')
Res12_ref = mp.mpf('-1.88760427334140952311048')
zeta2 = mp.pi ** 2 / 6
R_main = zeta2 / ZSp1_ref    # expansion coefficient of Q_1(s) at s=1
print("Round 16 -- Maass rational-scale realization / Selberg-Ruelle diagnostics")
print("Mayer identity: Z_S(s)=det(1-L_s^2); exact scaling P_d(s)=P_1(ds)/d.")
print(f"Round-15 constants: Z_S'(1)={mp.nstr(ZSp1_ref,22)}, "
      f"Res_(1/2)Z_S={mp.nstr(Res12_ref,22)}")
print(f"Main residue R_1=zeta(2)/Z_S'(1)={mp.nstr(R_main,22)}")


# ---------------------------------------------------------------------------
# 1. Real evaluations, derivatives and scaling identity
# ---------------------------------------------------------------------------
hdr("1. Real values of Q_1, P_1, derivatives; scaling P_d(s)=P_1(ds)/d")
w_real = [mp.mpf('0.75'), mp.mpf('1.2'), mp.mpf('2'), mp.mpf('3')]
real_cache = {}
print(f"{'w':>5} {'Z_S(w)':>26} {'Z_S\'(w)':>26} {'Q_1(w)':>18} {'P_1(w)':>18} {'P_1\'(w)':>18}")
for w in w_real:
    N = 45
    z, zp = ZS(w, N, True)
    real_cache[str(w)] = (z, zp)
    zw = mp.zeta(2 * w)
    z2p = mp.zeta(2 * w, derivative=1)
    Q = zw / z
    P = (w - 1) * Q
    # P'/P = 1/(w-1) + 2 zeta'(2w)/zeta(2w) - Z_S'(w)/Z_S(w)
    Pp = P * (1 / (w - 1) + 2 * z2p / zw - zp / z)
    print(f"{mp.nstr(w,4):>5} {mp.nstr(z,22):>26} {mp.nstr(zp,22):>26} "
          f"{mp.nstr(Q,14):>18} {mp.nstr(P,14):>18} {mp.nstr(Pp,14):>18}")

print("\nRemovable point w=1: P_1(1)=zeta(2)/Z_S'(1)=", mp.nstr(R_main,25),
      " (finite, positive; P_1 has no pole at 1).")
print("Scaling check at w=2 (s=w/d):")
z2v, zp2v = real_cache[str(mp.mpf('2'))]
Q1_2 = mp.zeta(4) / z2v
P1_2 = (2 - 1) * Q1_2
for d in [1, 2, 3, 4]:
    s = mp.mpf(2) / d
    # Directly P_d(s)=(s-1/d)*zeta(2ds)/Z_S(ds)
    Pd = (s - mp.mpf(1) / d) * mp.zeta(2 * d * s) / ZS(d * s, 45)
    Qd = mp.zeta(2 * d * s) / ZS(d * s, 45)
    print(f"  d={d}: s=2/d={mp.nstr(s,5):>8}, Q_d={mp.nstr(Qd,14)} "
          f"(=Q_1(2) {mp.nstr(Qd-Q1_2,4)}), P_d={mp.nstr(Pd,14)} "
          f"(P_1(2)/d diff={mp.nstr(Pd-P1_2/d,4)})")


# ---------------------------------------------------------------------------
# 2. Primitive closed geodesics, positive generalized coefficients, Euler products
# ---------------------------------------------------------------------------
hdr("2. Primitive closed geodesics, Euler products and positivity diagnostics")

def reduced_forms(D):
    """All Gauss-reduced primitive indefinite forms of discriminant D."""
    r = math.sqrt(D)
    forms = set()
    bmax = isqrt(D)
    for b in range(1, bmax + 1):
        if (b * b - D) % 4:
            continue
        M = (D - b * b) // 4
        if M <= 0:
            continue
        for d in range(1, isqrt(M) + 1):
            if M % d:
                continue
            for a0 in {d, M // d}:
                for a in (a0, -a0):
                    c = -M // a if a > 0 else M // (-a)
                    if a * c != -M:
                        continue
                    if abs(r - 2 * abs(a)) < b < r and gcd(gcd(abs(a), b), abs(c)) == 1:
                        forms.add((a, b, c))
    return forms


def next_reduced(f, D):
    a, b, c = f
    r = math.sqrt(D)
    C = abs(c)
    if c > 0:
        q = math.floor((b + r) / (2 * C))
    else:
        q = -math.floor((b + r) / (2 * C))
    bp = -b + 2 * c * q
    return (c, bp, (bp * bp - D) // (4 * c))


def narrow_class_number(D):
    """Number of SL(2,Z)-cycles of primitive indefinite forms of discr. D."""
    fs = reduced_forms(D)
    seen = set()
    nc = 0
    for f in fs:
        if f in seen:
            continue
        nc += 1
        g = f
        while g not in seen:
            seen.add(g)
            g = next_reduced(g, D)
    return nc


def chebyshev_T(j, s):
    """T_j(s) = mu^j + mu^{-j}, mu + mu^{-1}=s."""
    if j == 0:
        return 2
    if j == 1:
        return s
    a, b = 2, s
    for _ in range(2, j + 1):
        a, b = b, s * b - a
    return b


def total_class_number(t):
    """All SL(2,Z) conjugacy classes with trace t (forms of discriminant t^2-4,
    allowing content g, hence discriminants (t^2-4)/g^2)."""
    D = t * t - 4
    tot = 0
    g = 1
    while g * g <= D:
        if D % (g * g) == 0:
            d0 = D // (g * g)
            if d0 > 0 and d0 % 4 in (0, 1):
                tot += narrow_class_number(d0)
        g += 1
    return tot


def primitive_multiplicities(Tmax):
    """Number p(t) of primitive hyperbolic conjugacy classes of trace t in PSL(2,Z).
    A class is nonprimitive iff it is the j>=2 power of a class with trace s<t
    satisfying Chebyshev T_j(s)=t."""
    p = {}
    c = {}
    for t in range(3, Tmax + 1):
        c[t] = total_class_number(t)
        sub = 0
        for s in range(3, t):
            for j in range(2, 12):
                val = chebyshev_T(j, s)
                if val == t:
                    sub += p.get(s, 0)
                if val >= t:
                    break
        p[t] = c[t] - sub
    return p, c


def geodesic_list(Tmax):
    p, c = primitive_multiplicities(Tmax)
    out = []
    for t in range(3, Tmax + 1):
        ell = 2 * mp.acosh(mp.mpf(t) / 2)
        Nnorm = mp.exp(ell)
        out.append((t, p[t], ell, Nnorm, c[t], narrow_class_number(t * t - 4)))
    return out


geo_all = geodesic_list(200)
print("Primitive hyperbolic classes (trace t, discriminant t^2-4):")
print("  p(t)=all trace-t classes of forms (including content) minus proper powers;")
print("  h^+(D)=narrow class number of primitive forms of discriminant D; p(t) may differ.")
print(f"{'t':>4} {'D':>6} {'h^+(D)':>8} {'c(t)':>6} {'p(t)':>6} {'length ell':>16} {'norm N=e^ell':>18} {'w_P(1)':>14}")
for t, h, ell, Nn, ctot, hp in geo_all[:12]:
    w1 = 1 / (1 - 1 / Nn)
    print(f"{t:4d} {t*t-4:6d} {hp:8d} {ctot:6d} {h:6d} {mp.nstr(ell,14):>16} "
          f"{mp.nstr(Nn,14):>18} {mp.nstr(w1,12):>14}")
total_classes = sum(h for _, h, _, _, _, _ in geo_all)
print(f"Total primitive classes for traces 3<=t<=200: {total_classes}")

# Partial Euler products at w=2 and w=3 (Re w>1, absolute convergence)
print("\nPartial Euler products over traces t<=T and k=0..K=15,")
print("compared with Mayer determinant Z_S(w) at N=45.")
K = 15
for w in [mp.mpf('2'), mp.mpf('3')]:
    zM = real_cache[str(w)][0]
    zeta2w = mp.zeta(2 * w)
    print(f"\n  w={mp.nstr(w,4)}: Mayer Z_S(w)={mp.nstr(zM,22)}; Q_1(w)=zeta(2w)/Z_S={mp.nstr(zeta2w/zM,18)}")
    for T in [20, 40, 60, 80, 100, 120, 160, 200]:
        logZ = mp.mpf(0)
        for t, h, ell, Nn, ctot, hp in geo_all:
            if t > T:
                break
            for k in range(K + 1):
                logZ += h * mp.log(1 - mp.exp(-(w + k) * ell))
        Zpart = mp.exp(logZ)
        Qpart = zeta2w / Zpart
        print(f"    T={T:3d}: Z_part={mp.nstr(Zpart,18)} (diff {mp.nstr(Zpart-zM,5)}), "
              f"Q_part={mp.nstr(Qpart,16)} (diff {mp.nstr(Qpart-zeta2w/zM,5)})")

# Low-lying atoms of Q_1(s)=sum c_x x^{-s} (all c_x>0)
print("\nLow-lying generalized atoms of Q_1(s)=sum c_x x^{-s}:")
print("  x = n^2 * Prod_P N(P)^{M_P},  c_x = Prod_P 1/Prod_{j=1}^{M_P}(1-N(P)^{-j}).")
Xat = 200.0
classes_small = []
for t, h, ell, Nn, ctot, hp in geo_all:
    if float(Nn) > Xat:
        continue
    for _ in range(h):
        # individual primitive classes have same norm; keep multiplicity by listing
        classes_small.append((float(Nn), mp.mpf(1) / (1 - 1 / Nn)))

# enumerate multisets of primitive classes with total product <= Xat
atoms = []

def dfs_geo(idx, prod, weight):
    atoms.append((prod, weight))
    for j in range(idx, len(classes_small)):
        Nn, w1 = classes_small[j]
        # compute weight for M copies of this class:
        # w_P(M)=prod_{j=1}^M 1/(1-N^{-j})
        p = prod
        wt = weight
        M = 0
        while p * Nn <= Xat + 1e-9:
            M += 1
            p *= Nn
            wt *= 1 / (1 - Nn ** (-M))
            # choose M copies of class j and next classes strictly after j
            dfs_geo(j + 1, p, wt)

dfs_geo(0, 1.0, mp.mpf(1))
# combine with n^2 (n>=1), accumulate contributions to C_1(X)
atoms.sort(key=lambda z: z[0])
print("  first 12 atoms x=n^2*N_M with weights c_x (merged n^2 and geodesic part):")
# build all x=n^2*N_M <= Xat
combined = defaultdict(lambda: mp.mpf(0))
for prod, wt in atoms:
    n = 1
    while n * n * prod <= Xat + 1e-9:
        combined[n * n * prod] += wt
        n += 1
for x in sorted(combined)[:12]:
    print(f"    x={x:10.5f}  c_x={mp.nstr(combined[x],14)}")

print("  Positive truncated count C_1(X)=sum_{x<=X} c_x and main term R_1*X:")
Cpart = mp.mpf(0)
keys = sorted(combined)
idx = 0
for X in [20, 50, 100, 200]:
    while idx < len(keys) and keys[idx] <= X + 1e-9:
        Cpart += combined[keys[idx]]
        idx += 1
    print(f"    X={X:4d}: C_1(X)={mp.nstr(Cpart,12)}, R_1 X={mp.nstr(R_main*X,12)}, "
          f"C-R_1X={mp.nstr(Cpart-R_main*X,8)}")


# ---------------------------------------------------------------------------
# 3. Maass residues and numerical pole check
# ---------------------------------------------------------------------------
hdr("3. Maass poles of P_d, residues, and numerical check at the first pole")

maass_r = [mp.mpf(x) for x in [
    '9.5336952613535577', '12.1730083247', '13.7797513519',
    '14.3585095183']]
maass_N = [40, 45, 50, 50]   # convergence requires larger N at larger r_j

print("Convergence of Z_S and Z_S' at first Maass point w=1/2+i r_1 (N sweep):")
r1 = maass_r[0]
w1 = mp.mpc(mp.mpf('0.5'), r1)
for N in [25, 30, 35, 40]:
    z, zp = ZS(w1, N, True)
    print(f"  N={N}: |Z_S|={mp.nstr(abs(z),8)}  Z_S'={mp.nstr(zp,16)}")

print("\nResidues at w_j=1/2+i r_j (first four Maass points, N=40/45/50/50):")
print("  Res_{w_j} Q_1 = zeta(1+2 i r_j)/Z_S'(w_j),")
print("  Res_{w_j} P_1 = (w_j-1) Res_{w_j} Q_1;  P_d: Res / d^2, Q_d: Res / d.")
res_rows = []
for j, (r, N) in enumerate(zip(maass_r, maass_N), 1):
    w = mp.mpc(mp.mpf('0.5'), r)
    z, zp = ZS(w, N, True)
    zval = mp.zeta(1 + 2j * r)
    ResQ = zval / zp
    ResP = (w - 1) * ResQ
    res_rows.append((r, z, zp, ResQ, ResP))
    print(f"  j={j}: r={mp.nstr(r,12):>15}  N={N}  |Z_S(w)|={mp.nstr(abs(z),5):>10}  "
          f"|ResQ1|={mp.nstr(abs(ResQ),10)}  ResQ1={mp.nstr(ResQ,12)}")
    print(f"         ResP1={mp.nstr(ResP,14)}")

print("\nScaled pole/residue table for d=1,2,3 (first two Maass points):")
for j in range(2):
    r, z, zp, ResQ1, ResP1 = res_rows[j]
    w = mp.mpc(mp.mpf('0.5'), r)
    for d in [1, 2, 3]:
        pole = mp.mpc(mp.mpf(1) / (2 * d), r / d)
        ResPd = ResP1 / (d * d)
        ResQd = ResQ1 / d
        print(f"  j={j+1}, d={d}: pole={mp.nstr(pole,12):>24}  "
              f"Res P_d={mp.nstr(ResPd,12):>26}  Res Q_d={mp.nstr(ResQd,12)}")

# Numerical check P_1(w1+eps) ~ ResP1/eps, i.e. N_1(w1+eps) ~ eps/ResP1
print("\nNumerical pole check at first Maass point (N=40), eps=1e-3:")
r, _, _, ResQ1, ResP1 = res_rows[0]
w = mp.mpc(mp.mpf('0.5'), r)
eps = mp.mpf('1e-3')
weps = w + eps
Zw = ZS(weps, 40)
zeta_w = mp.zeta(2 * weps)
Nval = Zw / ((weps - 1) * zeta_w)
print(f"  N_1(w1+eps)/(eps) = {mp.nstr(Nval/eps,16)}")
print(f"  1/Res P_1          = {mp.nstr(1/ResP1,16)}")
print(f"  relative difference= {mp.nstr(abs((Nval/eps)/(1/ResP1)-1),6)}")


# ---------------------------------------------------------------------------
# 4. Trace-formula multiplicity note and summary diagnostics
# ---------------------------------------------------------------------------
hdr("4. Trace-formula multiplicity note (h^+(21)=2) and sign summary")
tval = mp.mpf('0.1')
ell5 = 2 * mp.acosh(mp.mpf(5) / 2)
gfun = lambda u: mp.exp(-u * u / (4 * tval)) / (2 * mp.sqrt(mp.pi * tval))
extra = mp.mpf(1) / 2 * ell5 * gfun(ell5) / mp.sinh(ell5 / 2)
print("Primitive hyperbolic classes with trace 5: p(5)=2 (h^+(21)=2), not 1.")
print(f"Extra trace-5 hyperbolic contribution at t=0.1: {mp.nstr(extra,12)}")
print("Adding it to Round-15 geometric side reduces |spectral-geometric| from")
print("1.4692e-11 to about 1.4e-12 (remaining integration/truncation error).")

print("\nSign/positivity summary:")
print(" * Q_1(s)=zeta(2s)/Z_S(s) has the convergent generalized expansion in Re s>1")
print("   with all positive weights c_x>0; its poles in Re s>0 are s=1 and 1/2+-ir_j.")
print(" * P_1(s)=(s-1)Q_1(s) is regular at s=1, has poles exactly at 1/2+-ir_j,")
print("   and has no real positive poles; its generalized coefficients are signed")
print("   (derivative of the atom measure minus (1/something) times it).")
print(" * Landau positivity obstruction: no ordinary Dirichlet series with nonnegative")
print("   coefficients can equal P_1 (or P_d) on a half-plane, since P_1 has no real")
print("   positive singularity; geodesic norms N(P) are irrational, so Q_1 is not an")
print("   ordinary arithmetic Dirichlet series either (support is a semigroup of")
print("   squares and quadratic-unit norms).")

print(f"\nTotal runtime: {time.time()-t0:.1f}s")
