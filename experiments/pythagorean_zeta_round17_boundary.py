#!/usr/bin/env python3
"""
Round 17 -- Cryptographic/factoring, quantum/spectral, and cross-link boundary audit.

Writes ONLY under ~/newmath (this script lives in experiments/ with prefix round17).
/home/raver1975/lean is never touched.

Sections:
  1. Genus-1 primitive-pair oracle vs point counting: exact P_0 formula, h recovery,
     naive quotient failure, complexity/input-size estimates.
  2. Twisted genus-2 inverse from finite prefixes; untwisted Berlekamp-Massey
     reconstruction of union-of-Frobenius denominator; prefix-length table.
  3. Small point/class-number verification costs; curve point counting via PARI;
     exponential search-space table for direct enumeration.
  4. Cusp/newform/Gu-Martin boundary: oldspace divisor law via PARI; no fast count.
  5. Spectral truncations: Mayer N x N determinant convergence for Z_S(2/3);
     finite-N eigenvalues at first Maass point; truncated Witten sum for Z_Delta(2)=1/34.
  6. Level-statistics diagnostics: scaled zeta zero gaps are identical to unscaled
     after unfolding; first four Maass eigenvalues are too few for a test.
"""
import math, time, cmath
from fractions import Fraction
import mpmath as mp
import sympy as sp
import cypari2

pari = cypari2.Pari()
pari.allocatemem(128 * 1024 * 1024)
t_start = time.time()


def hdr(t):
    print("\n" + "=" * 78)
    print(t)
    print("=" * 78, flush=True)


# ---------------------------------------------------------------------------
# Exact truncated power series over Q
# ---------------------------------------------------------------------------
def ser_mul(a, b, H):
    res = [Fraction(0)] * (H + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > H:
            continue
        lim = min(H - i, len(b) - 1)
        for j in range(lim + 1):
            bj = b[j]
            if bj:
                res[i + j] += ai * bj
    return res


def ser_inv(a, H):
    if a[0] == 0:
        raise ZeroDivisionError
    inv0 = Fraction(1, 1) / a[0]
    r = [Fraction(0)] * (H + 1)
    r[0] = inv0
    la = min(len(a) - 1, H)
    for n in range(1, H + 1):
        s = Fraction(0)
        for i in range(1, min(n, la) + 1):
            if a[i]:
                s += a[i] * r[n - i]
        r[n] = -s * inv0
    return r


def ser_div(a, b, H):
    return ser_mul(a, ser_inv(b, H), H)


def pad(poly, H):
    out = [Fraction(0)] * (H + 1)
    for i, c in enumerate(poly):
        if i > H:
            break
        out[i] = Fraction(c)
    return out


def coeffs_to_int_if_possible(seq):
    return [int(v) if v.denominator == 1 else str(v) for v in seq]


# ---------------------------------------------------------------------------
# 1. Genus-1 oracle reduction
# ---------------------------------------------------------------------------
hdr("1. GENUS-1 PRIMITIVE-PAIR ORACLE: h RECOVERY AND COMPLEXITY")
print("For E/F_q, h=#E(F_q), the exact character formula is")
print("  P_0(x)=1/h [ hatP(1;x) + (h-1) q x^6(1-x)/((1-x^4)(1-qx^3)) ],")
print("with zeta_A(x^4)=P_C(x^4)/(1-qx^4), P_C(y)=1-(q+1-h)y+q y^2.")


def genus1_series(q, h, H=30):
    # A_n(k): class-indexed effective divisors, classes k=0..h-1
    Amax = H // 3 + 2

    def A(n):
        if n == 0:
            return [1] + [0] * (h - 1)
        if n == 1:
            return [0] + [1] * (h - 1)
        return [q ** (n - 1)] * h

    Avec = [A(n) for n in range(Amax + 1)]
    Qhat = [Fraction(0)] * (H + 1)   # sum_k Q_k = sum_k \hat Q? here \hat Q(1)
    Q0 = [Fraction(0)] * (H + 1)     # class-0 pairs only
    for u in range(1, Amax + 1):
        for v in range(0, u):
            deg = 3 * u + v
            if deg > H:
                continue
            au = Avec[u]
            av = Avec[v]
            c_all = sum(au[k] * av[k] for k in range(h))
            Qhat[deg] += c_all
            Q0[deg] += au[0] * av[0]

    # P_C(x^4)
    PC4 = pad([1, 0, 0, 0, -(q + 1 - h), 0, 0, 0, q], H)
    one_minus_qx4 = pad([1, 0, 0, 0, -q], H)
    # hatP(1)= Qhat(1)*(1-qx^4)/P_C(x^4)
    Phat1 = ser_mul(ser_mul(Qhat, one_minus_qx4, H), ser_inv(PC4, H), H)
    # naive Q_0 / zeta_A(x^4) = Q0*(1-qx^4)/P_C(x^4)
    naive = ser_mul(ser_mul(Q0, one_minus_qx4, H), ser_inv(PC4, H), H)
    # nontrivial character term: q x^6(1-x)/((1-x^4)(1-qx^3))
    num = pad([0, 0, 0, 0, 0, 0, q, -q], H)
    den = ser_mul(pad([1, 0, 0, 0, -1], H), pad([1, 0, 0, -q], H), H)
    nontriv = ser_div(num, den, H)
    P0 = [(Phat1[i] + (h - 1) * nontriv[i]) / h for i in range(H + 1)]
    return P0, naive, Phat1


q, h = 3, 4
P0, naive, Phat1 = genus1_series(q, h, 20)
print(f"\nCheck E/F_3: y^2=x^3+x, h=4, C_4:")
print("  height h :", [6, 9, 11, 12, 13, 14])
print("  P_0      :", [P0[i].numerator for i in [6, 9, 11, 12, 13, 14]])
print("  naive    :", [str(naive[i]) for i in [6, 9, 11, 12, 13, 14]])
print(f"  coefficient x^13 of naive Q_0/zeta_A(x^4) = {naive[13]} (negative, not a count)")

# Affine h-dependence of coefficients at heights 11 and 14
print("\nAffine dependence of P_0 coefficients on h (fixed q):")
recovery = {}
for qq in [3, 5]:
    vals = {}
    for hh in [2, 3, 4]:
        P, _, _ = genus1_series(qq, hh, 14)
        vals[hh] = (P[11], P[14])
    # fit c = a + b*h using h=2,3
    (c11_2, c14_2), (c11_3, c14_3) = vals[2], vals[3]
    b11 = c11_3 - c11_2
    a11 = c11_2 - 2 * b11
    b14 = c14_3 - c14_2
    a14 = c14_2 - 2 * b14
    recovery[qq] = (a11, b11, a14, b14)
    print(f"  q={qq}: [x^11]P_0 = {a11} + ({b11}) h ; [x^14]P_0 = {a14} + ({b14}) h")
    # verify on actual data
    for hh in [2, 3, 4]:
        P, _, _ = genus1_series(qq, hh, 14)
        assert P[11] == a11 + b11 * hh
        assert P[14] == a14 + b14 * hh

print("\nRecovery from oracle coefficients (q, [x^11]P_0, [x^14]P_0):")
cases = [(3, 4), (5, 3), (5, 4), (5, 5)]
for qq, hh in cases:
    P, _, _ = genus1_series(qq, hh, 14)
    a11, b11, a14, b14 = recovery[qq]
    h_rec = (P[11] - a11) / b11
    h_rec14 = (P[14] - a14) / b14
    print(f"  q={qq}, true h={hh}: c11={P[11]}, c14={P[14]} -> h_rec(11)={h_rec}, h_rec(14)={h_rec14}")
print("=> PrimitivePairCount(E/F_q,H) with H>=14 reduces in O(H) rational arithmetic to #E(F_q).")
print("   But #E(F_q) is already deterministic polynomial-time by Schoof (poly(log q));")
print("   the oracle is not efficiently computable without the very data it reveals.")

print("\nDirect-enumeration search-space scaling (q=3; pairs of functions pole degree <=H/3):")
for H in [6, 9, 12, 15, 18, 21, 24, 30]:
    a = H // 3
    # ordered pairs (m,n) with deg m=a, deg n<=a roughly q^{2a}
    print(f"  H={H:2d}: q^(2*a) ~ 3^{2*a} = 3^{2*a:d} ~ {math.log10(3**(2*a)):.2f} digits")
print("   An oracle returning H coefficients has input/output size O(H log q) bits,")
print("   while naive enumeration costs q^{O(H)}; the analytic character formula needs")
print("   the class group and its L-polynomials as input (or already computed).")

# ---------------------------------------------------------------------------
# 2. Twisted genus-2 inverse and BM prefix reconstruction
# ---------------------------------------------------------------------------
hdr("2. TWISTED GENUS-2 INVERSE: FINITE PREFIXES AND UNTWISTED BM")

# Curve y^2=x^5+x^4+2x^3+2x over F3; Cl=C2 x C2, labels 0,1,2,3
def A2(n):
    if n == 0:
        return [1, 0, 0, 0]
    if n == 1:
        return [0, 1, 1, 0]
    if n == 2:
        return [3, 0, 0, 1]
    if n == 3:
        return [0, 3, 3, 3]
    return [3 ** (n - 2)] * 4


chars = [
    [1, 1, 1, 1],
    [1, 1, -1, -1],
    [1, -1, 1, -1],
    [1, -1, -1, 1],
]
# L_A(x,chi) for nontrivial chars (coefficients low->high)
L_nontriv = {
    1: [1, 0, 2, -3],
    2: [1, 0, 2, -3],
    3: [1, -2, 4, -3],
}


def Qhat_chi(chi, H):
    out = [Fraction(0)] * (H + 1)
    umax = H // 3 + 1
    A = [A2(n) for n in range(umax + 1)]
    for u in range(1, umax + 1):
        for v in range(0, u):
            deg = 3 * u + v
            if deg > H:
                continue
            c = sum(chi[k] * A[u][k] * A[v][k] for k in range(4))
            out[deg] += c
    return out


print("Twisted series division recovers L_A(x,chi) from hatQ/hatP:")
for chi_idx in [1, 2, 3]:
    chi = chars[chi_idx]
    L = L_nontriv[chi_idx]
    for H in [10, 14, 18, 22]:
        Q = Qhat_chi(chi, H)
        Lx4 = pad([L[0], 0, 0, 0, L[1], 0, 0, 0, L[2], 0, 0, 0, L[3]], H)
        P = ser_mul(Q, ser_inv(Lx4, H), H)
        # recover Q/P series; starts at x^6 (leading order)
        start = 6
        # Divide shifted series: we know Q/P = L(x^4), constant 1.
        Qs = Q[start:] + [Fraction(0)] * start
        Ps = P[start:] + [Fraction(0)] * start
        ratio = ser_div(Qs[:H + 1], Ps[:H + 1], H)
        got = []
        for j in range(4):
            idx = 4 * j
            if idx <= H - start:
                got.append(int(ratio[idx]) if ratio[idx].denominator == 1 else str(ratio[idx]))
            else:
                got.append(None)
        print(f"  chi={chi_idx}, prefix H={H:2d}: recovered coeffs at x^(0,4,8,12) = {got} (expected {L})")

# Build untwisted P_0 to H=120
H0 = 120
P0_twisted = [Fraction(0)] * (H0 + 1)
for chi_idx in range(4):
    chi = chars[chi_idx]
    Q = Qhat_chi(chi, H0)
    if chi_idx == 0:
        # trivial: zeta_A(x^4)=P_C(x^4)/(1-3x^4)
        PC4 = pad([1, 0, 0, 0, -1, 0, 0, 0, -2, 0, 0, 0, -3, 0, 0, 0, 9], H0)
        one_m3 = pad([1, 0, 0, 0, -3], H0)
        Pchi = ser_mul(ser_mul(Q, one_m3, H0), ser_inv(PC4, H0), H0)
    else:
        L = L_nontriv[chi_idx]
        Lx4 = pad([L[0], 0, 0, 0, L[1], 0, 0, 0, L[2], 0, 0, 0, L[3]], H0)
        Pchi = ser_mul(Q, ser_inv(Lx4, H0), H0)
    for i in range(H0 + 1):
        P0_twisted[i] += Pchi[i] / 4

print("\nUntwisted P_0 first nonzero coefficients (h: value):")
nz = [(i, P0_twisted[i]) for i in range(H0 + 1) if P0_twisted[i] != 0]
print("  " + ", ".join(f"{i}:{v.numerator}" if v.denominator == 1 else f"{i}:{v}" for i, v in nz[:16]))
print("  all coefficients integral:",
      all(v.denominator == 1 for v in P0_twisted))


def berlekamp_massey(seq):
    # returns connection polynomial C (C[0]=1, sum C[i] s[n-i]=0)
    C = [Fraction(1)]
    B = [Fraction(1)]
    L = 0
    m = 1
    b = Fraction(1)
    for n in range(len(seq)):
        d = Fraction(seq[n])
        for i in range(1, L + 1):
            if i < len(C):
                d += C[i] * seq[n - i]
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d / b
            need = len(B) + m
            if len(C) < need:
                C += [Fraction(0)] * (need - len(C))
            for j in range(len(B)):
                C[j + m] -= coef * B[j]
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    return L, C[:L + 1]


print("\nBerlekamp-Massey on untwisted P_0 (R16 denominator degree 42; numerator also degree 42):")
seq = [int(v) for v in P0_twisted]
for T in [40, 60, 80, 84, 86, 88, 90, 100, 110, 121]:
    L, C = berlekamp_massey(seq[:T])
    # predict held-out terms T..120
    ok = True
    if T < len(seq):
        for n in range(T, len(seq)):
            pred = -sum(C[i] * seq[n - i] for i in range(1, L + 1))
            if pred != seq[n]:
                ok = False
                break
    print(f"  prefix terms={T:3d}: BM order={L:3d}, predicts all held-out terms={ok}")

# ---------------------------------------------------------------------------
# 3. Point-count / class-number verification costs
# ---------------------------------------------------------------------------
hdr("3. VERIFICATION COST: SMALL POINT COUNTS AND EXPONENTIAL ENUMERATION")


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


t0 = time.time()
tot_curves = 0
for p in [3, 5, 7, 11]:
    counts = {}
    for a in range(p):
        for b in range(p):
            disc = (-16 * (4 * a * a * a + 27 * b * b)) % p
            if disc == 0:
                continue
            N = p + 1 + sum(legendre(x * x * x + a * x + b, p) for x in range(p))
            counts[N] = counts.get(N, 0) + 1
            tot_curves += 1
    print(f"  F_{p:2d}: {sum(counts.values()):3d} smooth curves; #E range {min(counts)}..{max(counts)}, "
          f"distinct values {sorted(counts)}")
print(f"  exhaustive enumeration time for all four fields: {time.time()-t0:.4f}s")

# PARI point counting on larger prime fields (academic scaling only, no keys)
print("\nPARI ellcard point-counting scaling (not ECDLP; no cryptographic targets):")
for bits in [20, 40, 60]:
    p = int(sp.nextprime(2 ** bits + 12345))
    E = pari.ellinit([1, 1], p)
    t0 = time.time()
    N = int(pari.ellcard(E))
    dt = time.time() - t0
    print(f"  p~2^{bits} ({p.bit_length()} bits): #E = {N}, time = {dt:.4f}s")

# Class-indexed data size vs direct enumeration
print("\nGenus-2 example: A_n(k) table is tiny and exact; direct ring enumeration to height 14")
print("was already feasible (Round 16), while generic height-H enumeration grows like q^{2H/3}.")

# ---------------------------------------------------------------------------
# 4. Cusp/newform/Gu-Martin boundary via PARI
# ---------------------------------------------------------------------------
hdr("4. NEWFORM COUNTS / GU-MARTIN BOUNDARY (PARI mfdim)")


def Bnew(k, N):
    return int(pari.mfdim([N, k, 1], 0))


def Acusp(k, N):
    return int(pari.mfdim([N, k, 1], 1))


t0 = time.time()
print("Oldspace divisor identity A(k,N)=sum_{M|N} tau(N/M) B(k,M):")
for k in [2, 4]:
    ok = True
    for N in range(1, 31):
        rhs = sum(sp.divisor_count(N // M) * Bnew(k, M) for M in sp.divisors(N))
        if rhs != Acusp(k, N):
            ok = False
    print(f"  k={k}: verified N<=30: {ok}")
print("  B(2,N), N=1..20:", [Bnew(2, N) for N in range(1, 21)])
print("  B(4,N), N=1..20:", [Bnew(4, N) for N in range(1, 21)])
print(f"  PARI timings N<=30: {time.time()-t0:.3f}s")
print("  mfdim is fast once N is factored (it uses divisor sums), but recovering B(k,N)")
print("  from A(k,N) requires the divisor set/factorization of N; a poly(log N) count")
print("  is exactly Gu-Martin's open problem and would give probabilistic factoring.")
print("  Cusp quotient Z_{f,d} involves one fixed L-function; it gives no newform-space count.")

# ---------------------------------------------------------------------------
# 5. Spectral truncations
# ---------------------------------------------------------------------------
hdr("5. SPECTRAL TRUNCATIONS: MAYER DETERMINANT AND WITTEN SUM")
mp.mp.dps = 30

def mayer_matrix(s, N):
    s = mp.mpc(s)
    zs = [mp.zeta(2 * s + r) - 1 for r in range(2 * N - 1)]
    B = [[mp.mpc(0)] * N for _ in range(N)]
    for p in range(N):
        for k in range(N):
            r = p + k
            a = 2 * s + r
            bn = mp.gamma(a) / (mp.gamma(a - k) * mp.factorial(k))
            B[p][k] = ((-1) ** k) * bn * zs[r]
    M = mp.matrix(N, N)
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p) * ((-1) ** (j - p))
            for k in range(N):
                M[k, j] += c * B[p][k]
    return M


def ZS_finite(s, N):
    M = mayer_matrix(s, N)
    I = mp.eye(N)
    return mp.det(I - M * M)


Zref = mp.mpf('-5.8551078550233161775654214795544395')
print("Finite N x N Mayer truncation at s=2/3 (reference Z_S(2/3) = -5.8551078550...):")
for N in [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20]:
    val = ZS_finite(mp.mpf(2) / 3, N)
    print(f"  N={N:2d}: Z_S^(N) = {mp.nstr(val.real, 16):>22s}  |err| = {mp.nstr(abs(val - Zref), 4)}")
print("  => finite truncations converge, but N=15 still has error ~5e-4; no small finite")
print("     determinant matches Z_S(2/3). In fact Z_S is entire of order 2 with infinitely")
print("     many zeros, while det(I-M^2) for an N x N matrix is a polynomial of degree <=2N.")

print("\nFinite-N eigenvalues of Mayer L_s at first Maass point w1=1/2+i*r1:")
r1 = mp.mpf('9.53369526135355755434')
w1 = mp.mpf('0.5') + 1j * r1
for N in [2, 4, 6, 8, 10, 12, 14, 16, 18]:
    M = mayer_matrix(w1, N)
    E = mp.eig(M, left=False, right=False)
    dplus = min(abs(z - 1) for z in E)
    dminus = min(abs(z + 1) for z in E)
    print(f"  N={N:2d}: min|lambda-1|={mp.nstr(dplus, 5):>10s}, min|lambda+1|={mp.nstr(dminus, 5):>10s}, "
          f"|Z_S^(N)(w1)|={mp.nstr(abs(ZS_finite(w1, N)), 4)}")
print("  At the true Maass zero Z_S(w1)=0, so L_{w1} has eigenvalue +1 or -1; finite N")
print("  only approaches this. Residues require Z_S'(w1) and zeta(1+2ir1), not finite data.")

print("\nTruncated Witten B2 representation sum for Z_Delta(2)=1/34:")
z8 = mp.zeta(8)
denom = 36 * (1 + mp.mpf(2) ** -4) * z8
target = mp.mpf(1) / 34
for M in [5, 10, 20, 40, 80, 160]:
    S = mp.mpf(0)
    for m in range(1, M + 1):
        for n in range(1, M + 1):
            dim = mp.mpf(m * n * (m + n) * (m + 2 * n)) / 6
            S += dim ** -2
    val = S / denom
    print(f"  cutoff m,n<={M:3d}: partial Z_Delta(2) = {mp.nstr(val, 18):>22s}  err = {mp.nstr(val - target, 4)}")
print("  => convergence to 1/34, never exact at finite cutoff; no finite-dimensional")
print("     representation truncation reproduces 1/34 exactly.")
print("  Quantum/spectral reading: a finite qubit Hamiltonian with algebraic/rational")
print("  entries has a finite spectrum; Z_S has infinitely many Maass/Selberg zeros and")
print("  residues involving zeta(1+2ir_j), so no natural exact finite qubit Hamiltonian.")
print("  QPE on a truncated operator would need block-encoding; no efficient construction")
print("  is known. Even coding N eigenvalues needs dimension ~N (Weyl law N(T)~T^2/12).")

# ---------------------------------------------------------------------------
# 6. Level-statistics diagnostics
# ---------------------------------------------------------------------------
hdr("6. LEVEL-STATISTICS DIAGNOSTICS")
gammas = [
    14.134725141734695, 21.022039638771555, 25.010857580145687,
    30.424876125859513, 32.93506158773919, 37.58617815882567,
    40.918719012147495, 43.32707328091499, 48.00515088116716,
    49.7738324776723, 52.97032147771446, 56.44624769706339,
    59.34704400260235, 60.83177852460981, 65.1125440480816,
    67.07981052949417, 69.54640171117398, 72.0671576744819,
    75.70469069908393, 77.1448400688748,
]


def normalized_gaps(freqs, scale=1):
    # local unfolding of zeros of L(scale*s): zeros are rho/scale, so mean spacing
    # at f is (1/scale) * 2*pi / log((scale*f)/(2*pi)).
    gaps = []
    for a, b in zip(freqs[:-1], freqs[1:]):
        mid = (a + b) / 2
        t_orig = mid * scale
        mean = (1.0 / scale) * 2 * math.pi / math.log(t_orig / (2 * math.pi))
        gaps.append((b - a) / mean)
    m = sum(gaps) / len(gaps)
    var = sum((g - m) ** 2 for g in gaps) / len(gaps)
    return gaps, m, var


g1, m1, v1 = normalized_gaps(gammas, scale=1)
g4, m4, v4 = normalized_gaps([x / 4 for x in gammas], scale=4)
print(f"First 20 zeta zeros: unfolded gap mean={m1:.4f}, variance={v1:.4f}")
print(f"Scaled zeros gamma_j/4: mean={m4:.4f}, variance={v4:.4f}; max|gap difference|={max(abs(a-b) for a,b in zip(g1,g4)):.2e}")
print("=> rescaling d only rescales frequencies/mean density; normalized gap statistics are")
print("   identically the same. No new independent level-statistics test is created by d-scaling.")
maass = [9.53369526135, 12.1730083247, 13.7797513519, 14.3585095183]
print("First four Maass eigenvalues r_j:", maass)
print("Raw gaps:", [round(b - a, 4) for a, b in zip(maass[:-1], maass[1:])])
print("=> n=4 is far too small for GUE/GOE/Poisson discrimination; any level-statistics")
print("   claim would need hundreds of Maass eigenvalues plus zero cross-correlations.")

print("\nDONE. elapsed = %.2fs" % (time.time() - t_start))
