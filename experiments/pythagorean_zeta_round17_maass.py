#!/usr/bin/env python3
r"""
Round 17 -- rescaled Maass spectrum, positive generalized expansion of Q_d,
residues, transfer-operator finite truncations, and a Maass-Pythagorean count.

Definitions (all under ~/newmath; ~/lean untouched):
    Z_S(s) = det(1-L_s^2)  (Mayer transfer operator, PSL(2,Z)\H),
    N_d(s) = Z_S(d s) / [(s-1/d) zeta(2 d s)],
    P_d(s) = 1/N_d(s) = (s-1/d) zeta(2 d s)/Z_S(d s),
    Q_d(s) = zeta(2 d s)/Z_S(d s) = Q_1(d s).

Exact positive generalized expansion (Re s > 1/d):
    Q_d(s) = sum_{n>=1} sum_M w(M) (n^2 N_M)^(-d s),
    N_M = prod_P N(P)^(M_P),
    w(M) = prod_P [prod_{j=1}^{M_P} (1-N(P)^(-j))]^(-1) > 0.

Sections:
 0. constants / scattering determinant check
 1. extended rational-point Z_S values and derivatives
 2. operator trace identity -log det(1-L_w^2)=sum_m Tr(L_w^{2m})/m
 3. Maass zeros r_j (j=1..10), residues, eigenvalues and finite-Mayer truncations
 4. positive generalized expansion, first atoms, partial sum at s=5
 5. generalized Maass-Pythagorean count C_1(Y) and first Maass oscillations
"""
import math, time
import mpmath as mp
import numpy as np
from math import gcd, isqrt
from bisect import bisect_right

mp.mp.dps = 60
t0 = time.time()


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


# ---------------------------------------------------------------------------
# Mayer matrix and determinant, as in Rounds 14--16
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


def ZS(s, N, deriv=False, return_mat=False):
    if not deriv:
        M = mayer_matrix(s, N)
        d = mp.det(mp.eye(N) - M * M)
        return (d, M) if return_mat else d
    M, Mp = mayer_matrix(s, N, True)
    I = mp.eye(N)
    A = I - M * M
    Ap = -(Mp * M + M * Mp)
    d = mp.det(A)
    X = (A ** -1) * Ap
    zp = d * sum(X[i, i] for i in range(N))
    if return_mat:
        return d, zp, M, Mp
    return d, zp


def np_matrix(M):
    N = M.rows
    return np.array([[complex(M[i, j]) for j in range(N)] for i in range(N)], dtype=complex)


def closest_signed_eigenvalue(M, Mp):
    """Return (eps, lambda_N, lambda_N') for the eigenvalue nearest +1 or -1."""
    A = np_matrix(M)
    Ap = np_matrix(Mp)
    vals, R = np.linalg.eig(A)
    dp = float(np.min(np.abs(vals - 1.0)))
    dm = float(np.min(np.abs(vals + 1.0)))
    target = 1.0 if dp <= dm else -1.0
    eps = 1 if target > 0 else -1
    idx = int(np.argmin(np.abs(vals - target)))
    lam = vals[idx]
    rvec = R[:, idx]
    valsL, L = np.linalg.eig(A.T)
    idxL = int(np.argmin(np.abs(valsL - lam)))
    lvec = L[:, idxL]
    denom = lvec @ rvec
    lam_p = (lvec @ (Ap @ rvec)) / denom if abs(denom) > 0 else complex('nan')
    return eps, lam, lam_p


# ---------------------------------------------------------------------------
# primitive hyperbolic classes / narrow class numbers
# ---------------------------------------------------------------------------
def reduced_forms(D):
    r = math.sqrt(D)
    forms = set()
    for b in range(1, isqrt(D) + 1):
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
    q = math.floor((b + r) / (2 * C)) if c > 0 else -math.floor((b + r) / (2 * C))
    bp = -b + 2 * c * q
    return (c, bp, (bp * bp - D) // (4 * c))


def narrow_class_number(D):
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
    if j == 0:
        return 2
    if j == 1:
        return s
    a, b = 2, s
    for _ in range(2, j + 1):
        a, b = b, s * b - a
    return b


def total_class_number(t):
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


def phi_scattering(s):
    s = mp.mpc(s)
    if abs(s - mp.mpf('0.5')) < mp.mpf('1e-50'):
        return mp.mpf(-1)  # finite limit: Gamma pole cancels 1/zeta(1) zero
    return mp.sqrt(mp.pi) * mp.gamma(s - mp.mpf('0.5')) * mp.zeta(2 * s - 1) / (
        mp.gamma(s) * mp.zeta(2 * s))


print("Round 17 -- Maass spectrum, positive generalized expansion Q_d, operator traces")
print("Mayer identity: Z_S(s)=det(1-L_s^2); Q_d(s)=zeta(2 d s)/Z_S(d s)=Q_1(d s).")
ZSp1 = mp.mpf('4.258578701325428252913738')
R_main = (mp.pi ** 2 / 6) / ZSp1
print(f"R_1 = Res_(s=1) Q_1 = zeta(2)/Z_S'(1) = {mp.nstr(R_main,25)}")

# ---------------------------------------------------------------------------
# 0. scattering determinant/product check
# ---------------------------------------------------------------------------
hdr("0. Scattering determinant normalisation and product check")
print(f"phi(1/2) = {mp.nstr(phi_scattering(mp.mpf('0.5')),20)}  (expected -1)")
for sv in ['0.7', '0.75', '1.3', '1.6']:
    s = mp.mpf(sv)
    prodv = phi_scattering(s) * phi_scattering(1 - s)
    print(f"  s={sv:>4}: |phi(s)phi(1-s)-1| = {mp.nstr(abs(prodv-1),5)}")

# ---------------------------------------------------------------------------
# 1. rational-point values and derivatives of Z_S
# ---------------------------------------------------------------------------
hdr("1. Extended rational-point values/derivatives of Z_S (Mayer N=50)")
rats = [('1/4', mp.mpf(1) / 4), ('1/3', mp.mpf(1) / 3), ('2/5', mp.mpf(2) / 5),
        ('3/5', mp.mpf(3) / 5), ('2/3', mp.mpf(2) / 3), ('3/4', mp.mpf(3) / 4),
        ('4/5', mp.mpf(4) / 5), ('5/6', mp.mpf(5) / 6), ('5/4', mp.mpf(5) / 4),
        ('4/3', mp.mpf(4) / 3), ('3/2', mp.mpf(3) / 2), ('5/2', mp.mpf(5) / 2),
        ('5', mp.mpf(5))]
print("    w                      Z_S(w)                      Z_S'(w)                Z_S'/Z_S")
for lab, w in rats:
    z, zp = ZS(w, 50, True)
    print(f"{lab:>5} {mp.nstr(z,20):>28} {mp.nstr(zp,20):>28} {mp.nstr(zp / z,18):>24}")
# cross-check two Round-15 values at N=60 (already stable at N=50)
for lab, w in [('2/3', mp.mpf(2) / 3), ('3/5', mp.mpf(3) / 5)]:
    z50, zp50 = ZS(w, 50, True)
    z60, zp60 = ZS(w, 60, True)
    print(f"  stability {lab}: |ZN50-ZN60|={mp.nstr(abs(z50-z60),5)}, "
          f"|Z'N50-Z'N60|={mp.nstr(abs(zp50-zp60),5)}")

# ---------------------------------------------------------------------------
# 2. operator trace identity -log det(1-L_w^2) = sum_m Tr(L_w^{2m})/m
# ---------------------------------------------------------------------------
hdr("2. Mayer operator trace identity at real w=2,3 (N=25)")
Ntr = 25
for wv in [mp.mpf(2), mp.mpf(3)]:
    M = mayer_matrix(wv, Ntr)
    I = mp.eye(Ntr)
    detv = mp.det(I - M * M)
    M2 = M * M
    P = mp.eye(Ntr)
    trace_sum = mp.mpf(0)
    traces = []
    for m in range(1, 9):
        P = P * M2
        tr = sum(P[i, i] for i in range(Ntr))
        traces.append(tr)
        trace_sum += tr / m
    print(f"w={mp.nstr(wv,3)}: Tr(L_w^2),...,Tr(L_w^16) = "
          + ", ".join(mp.nstr(t,8) for t in traces[:4]) + ", ...")
    print(f"   -sum_(m<=8) Tr(L_w^(2m))/m = {mp.nstr(-trace_sum,18)} ; "
          f"log det(1-L_w^2) = {mp.nstr(mp.log(detv),18)} ; diff = "
          f"{mp.nstr(abs(-trace_sum-mp.log(detv)),4)}")

# ---------------------------------------------------------------------------
# 3. Maass zeros, residues, parity and finite-Mayer convergence
# ---------------------------------------------------------------------------
hdr("3. Maass zeros j=1..10, residues, parity and finite-rank Mayer convergence")
r_init = ['9.533695261353558', '12.173008324679', '13.779751351891',
          '14.358509518259', '16.138073171731', '16.644259201',
          '17.738563381', '18.18091864', '19.42348148', '19.484714338']
# truncation orders chosen from Round-14/16 and Round-17 convergence tests
Nlist = [42, 46, 50, 52, 56, 60, 64, 72, 75, 75]

maass_data = []
print("Newton refinement of zeros of Z_S(1/2+i r) by Mayer determinant;")
print("Res_{w_j} Q_1 = zeta(1+2 i r_j)/Z_S'(w_j),  Res P_1=(w_j-1)Res Q_1,")
print("c_j = Res Q_1/w_j (the d-independent Perron amplitude).")
for j, (r0s, Nh) in enumerate(zip(r_init, Nlist), 1):
    r0 = mp.mpf(r0s)
    w = mp.mpc(mp.mpf('0.5'), r0)
    z_init, zp_init = ZS(w, Nh, True)
    step = z_init / zp_init
    w = w - step
    # snap real part to 1/2 (exact Maass line); truncated roots approach it
    w = mp.mpc(mp.mpf('0.5'), w.imag)
    z, zp, M, Mp = ZS(w, Nh, True, True)
    step2 = z / zp
    r_val = w.imag - step2.imag
    w = mp.mpc(mp.mpf('0.5'), r_val)
    zval = mp.zeta(2 * w)
    ResQ = zval / zp
    ResP = (w - 1) * ResQ
    cj = ResQ / w
    eps, lam, lam_p = closest_signed_eigenvalue(M, Mp)
    maass_data.append(dict(j=j, r=w.imag, w=w, ResQ=ResQ, ResP=ResP, c=cj,
                           eps=eps, lam=lam, lam_p=lam_p, Nh=Nh,
                           z=z, zp=zp))
    print(f"j={j:2d} N={Nh}: r={mp.nstr(w.imag,16)}  lambda=1/4+r^2={mp.nstr(mp.mpf('0.25')+w.imag**2,14)}")
    print(f"      |Z_S(w)|={mp.nstr(abs(z),5)}  |step2|={mp.nstr(abs(step2),5)}  eps={eps:+d}  "
          f"|lam_N-eps|={abs(lam-eps):.2e}  lam'={lam_p.real:+.6f}{lam_p.imag:+.6f}i")
    print(f"      ResQ1={mp.nstr(ResQ,14)}   |ResQ|={mp.nstr(abs(ResQ),8)}")
    print(f"      ResP1={mp.nstr(ResP,14)}   c_j={mp.nstr(cj,14)}  |c_j|={mp.nstr(abs(cj),8)}")
    print(f"      |Z_S'(w)|={mp.nstr(abs(zp),10)}  |zeta(1+2ir)|={mp.nstr(abs(zval),10)}")

print("\nFirst 10 Perron amplitudes c_j = Res Q_1/w_j (independent of d):")
print(f"{'j':>2} {'r_j':>17} {'eps':>4} {'|ResQ|':>10} {'|c_j|':>10} {'arg c_j':>10} {'lambda_j':>14}")
for d in maass_data:
    print(f"{d['j']:2d} {mp.nstr(d['r'],15):>17} {d['eps']:+4d} "
          f"{mp.nstr(abs(d['ResQ']),10):>10} {mp.nstr(abs(d['c']),10):>10} "
          f"{mp.nstr(mp.arg(d['c']),8):>10} {mp.nstr(mp.mpf('0.25')+d['r']**2,12):>14}")

print("\nRescaling check: pole s_j=w_j/d, Res Q_d=ResQ1/d, Res P_d=ResP1/d^2;")
for d in maass_data[:3]:
    for dd in [1, 2, 3]:
        print(f"  j={d['j']}, d={dd}: pole={mp.nstr(d['w']/dd,12):>26}  "
              f"ResQ_d={mp.nstr(d['ResQ']/dd,12):>26}  ResP_d={mp.nstr(d['ResP']/(dd*dd),12)}")

print("\nFinite-dimensional Mayer convergence of residues and nearest +-1 eigenvalues:")
for idx, Ns in [(0, [20, 25, 30, 35, 42]), (9, [50, 60, 70])]:
    d = maass_data[idx]
    rj = d['r']
    wj = mp.mpc(mp.mpf('0.5'), rj)
    zvalj = mp.zeta(2 * wj)
    print(f"  j={idx+1}, r={mp.nstr(rj,14)}, parity eps={d['eps']:+d}, ResQ_final={mp.nstr(d['ResQ'],12)}")
    for Nt in Ns:
        zt, zpt, Mt, Mpt = ZS(wj, Nt, True, True)
        RQ = zvalj / zpt
        epst, lamt, lamp = closest_signed_eigenvalue(Mt, Mpt)
        print(f"    N={Nt:2d}: |lam_N-({d['eps']:+d})|={abs(lamt-d['eps']):.3e}  "
              f"ResQ_N={mp.nstr(RQ,12):>26}  |ResQ_N-ResQ_final|={mp.nstr(abs(RQ-d['ResQ']),5)}")

# ---------------------------------------------------------------------------
# 4. primitive geodesics, positive generalized expansion, partial sum at s=5
# ---------------------------------------------------------------------------
hdr("4. Positive generalized expansion of Q_1: atoms and partial sum at s=5")
Tmax = 115
pmult, ctot = primitive_multiplicities(Tmax)
Ymax = 10000.0
print(f"Primitive multiplicities p(t) computed through t={Tmax}; Ymax={Ymax:.0f}.")
print("p(3..14) = " + ", ".join(f"{t}:{pmult[t]}" for t in range(3, 15)))

# grouped norm coefficients: p(t) primitive classes share the same norm N_t.
# For one class prod_{k>=0}(1-x N^{-k})^{-1} = sum_M x^M / prod_{j<=M}(1-N^{-j}).
norms = []
for t in range(3, Tmax + 1):
    pc = pmult[t]
    if pc <= 0:
        continue
    ell = 2 * mp.acosh(mp.mpf(t) / 2)
    Nn = mp.exp(ell)
    Nf = float(Nn)
    if Nf > Ymax:
        break
    Mmax = int(math.floor(math.log(Ymax) / math.log(Nf) + 1e-12))
    q = [1.0] * (Mmax + 1)
    for M in range(1, Mmax + 1):
        q[M] = q[M - 1] / (1.0 - Nf ** (-M))
    # convolution of pc copies of q, truncated at Mmax
    coeff = [0.0] * (Mmax + 1)
    coeff[0] = 1.0
    for _ in range(pc):
        new = [0.0] * (Mmax + 1)
        for a in range(Mmax + 1):
            if coeff[a] == 0.0:
                continue
            for b in range(Mmax + 1 - a):
                new[a + b] += coeff[a] * q[b]
        coeff = new
    # scale Nf^M for atom product
    powers = [Nf ** M for M in range(Mmax + 1)]
    norms.append((powers, coeff, t, pc))

geo_atoms = []


def dfs_geo(start, prod, wt):
    geo_atoms.append((prod, wt))
    for i in range(start, len(norms)):
        powers, coeff, _, _ = norms[i]
        for M in range(1, len(powers)):
            p2 = prod * powers[M]
            if p2 > Ymax * (1.0 + 1e-12):
                break
            dfs_geo(i + 1, p2, wt * coeff[M])


dfs_geo(0, 1.0, 1.0)
geo_atoms.sort(key=lambda z: z[0])
print(f"Generated {len(geo_atoms)} geodesic-multiset atoms N_M <= {Ymax:.0f} "
      f"from {len(norms)} distinct norms.")
# prefix sums for B(Z)=sum_{N_M<=Z} w(M)
gprods = [a[0] for a in geo_atoms]
gpref = [0.0] * len(geo_atoms)
acc = 0.0
for i, (_, wt) in enumerate(geo_atoms):
    acc += wt
    gpref[i] = acc


def B_geo(Z):
    if Z < 1.0:
        return 0.0
    k = bisect_right(gprods, Z * (1.0 + 1e-12))
    return gpref[k - 1] if k > 0 else 0.0


def C1(Y):
    s = 0.0
    nmax = isqrt(int(Y + 1e-9))
    for n in range(1, nmax + 1):
        s += B_geo(Y / (n * n))
    return s


# first atoms x = n^2 N_M, merged by x
first_atoms = []
for prod, wt in geo_atoms:
    if prod > 200.0:
        break
    n = 1
    while n * n * prod <= 200.0 * (1 + 1e-12):
        first_atoms.append((n * n * prod, wt))
        n += 1
first_atoms.sort(key=lambda z: z[0])
merged = []
for x, wt in first_atoms:
    if merged and abs(x - merged[-1][0]) <= 1e-9 * max(1.0, x):
        merged[-1] = (merged[-1][0], merged[-1][1] + wt)
    else:
        merged.append((x, wt))
print("First 10 generalized atoms x=n^2 N_M of Q_1 and positive weights c_x:")
for x, wt in merged[:10]:
    print(f"    x={x:10.5f}  c_x={wt:.10f}")

# partial sum of the positive expansion at s=5 vs Mayer Q_1(5)
wtest = mp.mpf(5)
Z5, Z5p = ZS(wtest, 40, True)
Q1_5 = mp.zeta(2 * wtest) / Z5
partial5 = mp.mpf(0)
count_terms = 0
for prod, wt in geo_atoms:
    n = 1
    while n * n * prod <= Ymax * (1 + 1e-12):
        x = n * n * prod
        partial5 += mp.mpf(wt) * mp.mpf(x) ** (-5)
        count_terms += 1
        n += 1
print(f"Partial positive expansion sum_(x<=10^4) c_x x^(-5) = {mp.nstr(partial5,20)}")
print(f"Mayer Q_1(5) = zeta(10)/Z_S(5) = {mp.nstr(Q1_5,20)}  "
      f"(terms={count_terms}, |diff|={mp.nstr(abs(partial5-Q1_5),5)})")

# ---------------------------------------------------------------------------
# 5. generalized Maass-Pythagorean count C_1(Y)
# ---------------------------------------------------------------------------
hdr("5. Generalized Maass-Pythagorean count C_1(Y) and first Maass oscillations")
print("C_1(Y)=sum_{n^2 N_M <= Y} w(M);  C_d(X)=C_1(X^(1/d)).")
print("Predicted: C_1(Y) = R_1 Y + 2 Re sum_j c_j Y^(1/2+i r_j) + remainder.")
Ys = [100, 200, 500, 1000, 2000, 5000, 10000]
print(f"{'Y':>6} {'C_1(Y)':>13} {'R_1 Y':>13} {'C-main':>11} "
      f"{'Maass(J=10)':>13} {'C-main-Maass':>14}")
rlist = [d['r'] for d in maass_data]
clist = [d['c'] for d in maass_data]
for Y in Ys:
    cv = C1(Y)
    main = float(R_main) * Y
    maass = mp.mpf(0)
    for rj, cj in zip(rlist, clist):
        maass += cj * mp.exp(mp.mpc(0, rj) * mp.log(Y))
    # 2 Re (Y^(1/2) sum c_j e^{i r_j log Y})
    maass_val = float(2 * mp.sqrt(Y) * mp.re(maass))
    print(f"{Y:6d} {cv:13.6f} {main:13.6f} {cv-main:11.5f} "
          f"{maass_val:13.5f} {cv-main-maass_val:14.5f}")

print(f"\nTotal runtime: {time.time()-t0:.1f}s")
