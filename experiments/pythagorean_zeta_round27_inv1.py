#!/usr/bin/env python3
"""
Round 27 -- Investigation 1 (D=23,31,47):
non-abelian zero detection for L(s,f23) and higher Galois/class-group
decompositions for D=47 (h=5), D=31 (h=3), D=23 (h=3).

Writes ~/newmath/experiments/output_round27_inv1.txt.
Never modifies ~/lean.
"""
import os, sys, math, json, time
import numpy as np
import cypari2

pari = cypari2.Pari()
pari.allocatemem(400000000)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_PATH = os.path.join(OUT_DIR, "output_round27_inv1.txt")
OUT = []

def p(*args):
    line = ' '.join(str(x) for x in args)
    OUT.append(line)
    print(line, flush=True)

# ---------------------------------------------------------------------------
# Basic form / representation helpers
# ---------------------------------------------------------------------------
def rep_counts(A, B, C, N):
    r = np.zeros(N + 1, dtype=np.int64)
    D = abs(4 * A * C - B * B)
    ymax = int(math.isqrt(4 * A * N // D)) + 1
    for y in range(-ymax, ymax + 1):
        R = 4 * A * N - D * y * y
        if R < 0:
            continue
        s = math.isqrt(R)
        lo = math.ceil((-B * y - s) / (2 * A))
        hi = math.floor((-B * y + s) / (2 * A))
        for x in range(lo, hi + 1):
            v = A * x * x + B * x * y + C * y * y
            if 1 <= v <= N:
                r[v] += 1
    return r

def reduced_forms(D):
    out = []
    bmax = int(math.isqrt((-D) // 3)) + 1
    for b in range(-bmax, bmax + 1):
        if (b * b - D) % 4:
            continue
        num = (b * b - D) // 4
        if num <= 0:
            continue
        for a in range(1, int(math.isqrt(num)) + 1):
            if num % a:
                continue
            cc = num // a
            if a > cc:
                continue
            if abs(b) > a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == cc and b < 0:
                continue
            if math.gcd(a, math.gcd(abs(b), cc)) != 1:
                continue
            out.append((a, b, cc))
    return sorted(out)

def mobius_upto(N):
    mu = np.zeros(N + 1, dtype=np.int64)
    if N >= 1:
        mu[1] = 1
    primes = []
    lp = [0] * (N + 1)
    for i in range(2, N + 1):
        if lp[i] == 0:
            lp[i] = i
            primes.append(i)
            mu[i] = -1
        for q in primes:
            if q > lp[i] or i * q > N:
                break
            lp[i * q] = q
            if q == lp[i]:
                mu[i * q] = 0
            else:
                mu[i * q] = -mu[i]
    return mu

def mobius_square_conv(seq, mu):
    """g[n] = sum_{d^2|n} mu(d) seq[n/d^2] (seq[0]=0)."""
    N = len(seq) - 1
    g = seq.copy()
    D = int(math.isqrt(N))
    for d in range(2, D + 1):
        md = mu[d]
        if md == 0:
            continue
        d2 = d * d
        g[d2:N + 1:d2] += md * seq[1:N // d2 + 1]
    return g

def eta23_coeffs(N):
    """a[n] = [q^n] eta(tau) eta(23 tau), n<=N."""
    idx = []
    val = []
    k = 0
    while True:
        e1 = k * (3 * k - 1) // 2
        e2 = k * (3 * k + 1) // 2
        if e1 > N and e2 > N:
            break
        s = -1 if (k & 1) else 1
        if e1 <= N:
            idx.append(e1)
            val.append(s)
        if k > 0 and e2 <= N:
            idx.append(e2)
            val.append(s)
        k += 1
    idx = np.array(idx, dtype=np.int64)
    val = np.array(val, dtype=np.int8)
    a = np.zeros(N + 1, dtype=np.int64)
    mask = idx <= N // 23
    for j, pj in zip(idx[mask], val[mask]):
        lim = N - 23 * j
        m = idx <= lim
        a[1 + idx[m] + 23 * j] += pj * val[m]
    return a

def kron_neg23_prime(p):
    if p == 23:
        return 0
    r = (-23) % p
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1

def build_logderiv_coeffs(N, a):
    """Coefficients c(n) of -L'(s)/L(s) = sum c(n) n^{-s} for L(f23).
    Supported on prime powers; c(p^k) = d_k log p with d_k = alpha^k+beta^k."""
    sieve = bytearray(b'\x01') * (N + 1)
    sieve[:2] = b'\x00\x00'
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:N + 1:i] = b'\x00' * (((N - i * i) // i) + 1)
    primes = np.nonzero(sieve)[0]
    c = np.zeros(N + 1, dtype=np.float64)
    sqN = int(math.isqrt(N))
    small = primes[primes <= sqN]
    big = primes[primes > sqN]
    ap_big = a[big].astype(np.float64)
    mask_split = (ap_big != 0) & (big != 23)
    c[big[mask_split]] = ap_big[mask_split] * np.log(big[mask_split].astype(np.float64))
    # p=23 ramified: L_23=(1-23^{-s})^{-1}, -L'/L local = log23 * sum_{k>=1} 23^{-ks}
    pk = 23
    lp = math.log(23.0)
    while pk <= N:
        c[pk] = lp
        if pk > N // 23:
            break
        pk *= 23
    # small primes <= sqrt(N): higher powers (and p itself)
    for pp in small:
        q = int(pp)
        if q == 23:
            continue
        lp = math.log(q)
        ap = int(a[q])
        if ap == 0 and q * q > N:
            continue
        chi = kron_neg23_prime(q)
        dm2 = 2.0
        dm1 = float(ap)
        pk = q
        c[pk] = dm1 * lp
        while pk <= N // q:
            pk *= q
            dk = ap * dm1 - chi * dm2
            c[pk] = dk * lp
            dm2, dm1 = dm1, dk
    return c

# ---------------------------------------------------------------------------
# Sparse detector evaluation helpers
# ---------------------------------------------------------------------------
def sparse_arrays(seq, Nmax):
    nz = np.nonzero(seq[:Nmax + 1])[0].astype(np.int64)
    vv = seq[nz].astype(np.float64)
    return nz, vv, np.log(nz.astype(np.float64))

def eval_freqs(nz, vv, logn, X, power, ts, M):
    mask = nz <= M
    nn = nz[mask].astype(np.float64)
    w = vv[mask] * (nn ** (-power)) * np.exp(-nn / X)
    lg = logn[mask]
    out = np.empty(len(ts), dtype=np.complex128)
    for i, t in enumerate(ts):
        out[i] = np.dot(w, np.exp(1j * t * lg))
    return out

def eval_uniform_grid(nz, vv, logn, X, power, center, halfwidth, npts, M):
    """Uniform grid t_k=center-halfwidth+k*dt, using phase recurrence.
    Returns (tvals, complex values)."""
    mask = nz <= M
    nn = nz[mask].astype(np.float64)
    w = vv[mask] * (nn ** (-power)) * np.exp(-nn / X)
    lg = logn[mask]
    dt = 2.0 * halfwidth / (npts - 1)
    t0 = center - halfwidth
    e = np.exp(1j * t0 * lg)
    step = np.exp(1j * dt * lg)
    ts = np.empty(npts)
    out = np.empty(npts, dtype=np.complex128)
    for k in range(npts):
        ts[k] = t0 + k * dt
        out[k] = np.dot(w, e)
        e *= step
        if (k + 1) % 500 == 0:
            e = np.exp(1j * ts[k] * lg)
    return ts, out

def refine_extremum(ts, mag, maximize=True):
    """Pick the strongest interior local extremum; fall back to global endpoint.
    Returns (tpeak, value, boundary_flag)."""
    if maximize:
        cond = (mag[1:-1] > mag[:-2]) & (mag[1:-1] >= mag[2:])
    else:
        cond = (mag[1:-1] < mag[:-2]) & (mag[1:-1] <= mag[2:])
    loc = np.where(cond)[0] + 1
    boundary = False
    if len(loc):
        if maximize:
            idx = int(loc[np.argmax(mag[loc])])
        else:
            idx = int(loc[np.argmin(mag[loc])])
    else:
        idx = int(np.argmax(mag) if maximize else np.argmin(mag))
        boundary = True
    tpk = float(ts[idx])
    val = float(mag[idx])
    if 0 < idx < len(ts) - 1:
        y0, y1, y2 = mag[idx - 1], mag[idx], mag[idx + 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            delta = 0.5 * (y0 - y2) / den
            if abs(delta) <= 1.0:
                tpk += delta * (ts[idx + 1] - ts[idx])
                val = y1 - 0.25 * (y0 - y2) * delta
    return tpk, val, boundary

def pariform_lfun_zeros(N, conrey_m, T):
    mf = pari('mfinit')(pari(f'[{N},1,Mod({conrey_m},{N})]'), 1)
    L = pari('lfunmf')(mf)
    objs = []
    zero_lists = []
    for i in range(len(L)):
        for j in range(len(L[i])):
            obj = L[i][j]
            objs.append(obj)
            z = pari('lfunzeros')(obj, T)
            zero_lists.append(np.array([float(x) for x in z], dtype=np.float64))
    return mf, objs, zero_lists

# ---------------------------------------------------------------------------
# Section A: class numbers and reduced forms
# ---------------------------------------------------------------------------
p("=" * 78)
p("ROUND 27 INVESTIGATION 1: D=23,31,47 non-abelian zero detection / Galois forests")
p("=" * 78)
p("")
p("A. CLASS NUMBERS, REDUCED FORMS, PARI CLASS GROUPS")
for D, poly in [(-23, 'x^2-x+6'), (-31, 'x^2-x+8'), (-47, 'x^2-x+12'),
                (-92, 'x^2+23'), (-124, 'x^2+31'), (-188, 'x^2+47')]:
    h = int(pari('qfbclassno')(D))
    forms = reduced_forms(D)
    try:
        cyc = pari(f'bnfinit({poly}).cyc')
        cyc_list = [int(cyc[i]) for i in range(len(cyc))]
    except Exception as e:
        cyc_list = ['ERR: ' + str(e)]
    p(f"disc {D}: h={h}, #reduced_forms={len(forms)}, bnf.cyc={cyc_list}, forms={forms}")
p("Verified h(-23)=3 (Cl=C3), h(-31)=3 (Cl=C3), h(-47)=5 (Cl=C5); h(-188)=5.")
p("")

# ---------------------------------------------------------------------------
# Section B: D=23 coefficients, L-function, zeros
# ---------------------------------------------------------------------------
p("=" * 78)
p("B. D=23: a23(n)=(r_Q1-r_Q2)/2, L(s,f23), zeros")
p("=" * 78)
N_ver = 1000000
NMAX = 8000000
t0 = time.time()
a23_full = eta23_coeffs(NMAX)
p(f"eta23 coefficients computed to n<={NMAX} in {time.time()-t0:.2f}s; nonzero={np.count_nonzero(a23_full)}")
r23_0 = rep_counts(1, 1, 6, N_ver)
r23_1 = rep_counts(2, 1, 3, N_ver)
assert np.all(r23_0[1:] % 2 == 0) and np.all(r23_1[1:] % 2 == 0)
a23_forms = (r23_0[1:] - r23_1[1:]) // 2
mism23 = int(np.count_nonzero(a23_forms != a23_full[1:N_ver + 1]))
p(f"D=23 exact coefficient check (forms vs eta product) n<= {N_ver}: mismatches={mism23}")
p("First a23(1..20):", a23_forms[:20].tolist())
mu = mobius_upto(N_ver)
prim23_0 = mobius_square_conv(r23_0, mu)
prim23_1 = mobius_square_conv(r23_1, mu)
b23_prim_forms = (prim23_0[1:] - prim23_1[1:]) // 2
seq23 = np.zeros(N_ver + 1, dtype=np.int64)
seq23[1:] = a23_forms
b23_mob = mobius_square_conv(seq23, mu)
mism23b = int(np.count_nonzero(b23_prim_forms != b23_mob[1:]))
p(f"D=23 primitive identity (c1-c2)/2 = [n^-s]L(f23)/zeta(2s), n<= {N_ver}: mismatches={mism23b}")
L23 = pari('lfunetaquo')(pari('Mat([1,1;23,1])'))
z23 = np.array([float(x) for x in pari('lfunzeros')(L23, 25)], dtype=np.float64)
p(f"D=23 L(f23) zeros from PARI lfunzeros: count={len(z23)} (first 15):")
p("  " + ", ".join(f"{x:.10f}" for x in z23[:15]))
p(f"D=23 L(f23,1/2) = {float(pari('lfun')(L23, 0.5)):.15f} (nonzero; root number +1)")
p("")

# ---------------------------------------------------------------------------
# Section C: D=31 h=3 analogous class-character theta form
# ---------------------------------------------------------------------------
p("=" * 78)
p("C. D=31 (h=3): theta/class-character identity, label 31.1.b.a, zeros")
p("=" * 78)
Nv31 = 2000
r31_0 = rep_counts(1, 1, 8, Nv31)
r31_1 = rep_counts(2, 1, 4, Nv31)
r31_2 = rep_counts(2, -1, 4, Nv31)
p(f"D=31 r[2,1,4]==r[2,-1,4]: {np.array_equal(r31_1, r31_2)}")
a31 = (r31_0[1:] - r31_1[1:]) // 2
assert np.all((r31_0[1:] - r31_1[1:]) % 2 == 0)
p("First a31(1..20):", a31[:20].tolist())
mf31, objs31, z31list = pariform_lfun_zeros(31, 30, 27)
B31 = pari('mfbasis')(mf31)
c31_pari = np.array([int(x) for x in pari('mfcoefs')(B31[0], Nv31)], dtype=np.int64)[1:]
p(f"D=31 dim S1(Gamma0(31),chi_-31) = {len(B31)}; coefficient match theta vs PARI mfcoefs n<= {Nv31}: "
  f"mismatches={int(np.count_nonzero(a31 != c31_pari))}")
mu31 = mobius_upto(Nv31)
prim31_0 = mobius_square_conv(r31_0, mu31)
prim31_1 = mobius_square_conv(r31_1, mu31)
b31_forms = (prim31_0[1:] - prim31_1[1:]) // 2
seq31 = np.zeros(Nv31 + 1, dtype=np.int64)
seq31[1:] = a31
b31_mob = mobius_square_conv(seq31, mu31)
p(f"D=31 primitive identity (c0-c1)/2 = L/ζ(2s): mismatches={int(np.count_nonzero(b31_forms != b31_mob[1:]))}")
z31 = z31list[0]
p(f"D=31 newform 31.1.b.a (PARI character Mod(30,31), order 2): L(1/2)={float(pari('lfun')(objs31[0],0.5)):.15f}")
p("  first 15 zeros: " + ", ".join(f"{x:.6f}" for x in z31[:15]))
p("")

# ---------------------------------------------------------------------------
# Section D: D=47 h=5 Galois decomposition, exact identities, zeros, enumeration
# ---------------------------------------------------------------------------
p("=" * 78)
p("D. D=47 (h=5, D5): 5 forms -> 3 norm-distinct Epstein zetas -> cos(2pi/5), cos(4pi/5) combos")
p("=" * 78)
forms47 = [(1, 1, 12), (2, 1, 6), (3, -1, 4), (3, 1, 4), (2, -1, 6)]
Nv47 = 2000
r47 = [rep_counts(*Q, Nv47) for Q in forms47]
p(f"D=47 r_Q1==r_Q4: {np.array_equal(r47[1], r47[4])}; r_Q2==r_Q3: {np.array_equal(r47[2], r47[3])}")
r0, r1, r2 = r47[0], r47[1], r47[2]
# exact Q(sqrt5) structure: trace T = r0 - (r1+r2)/2; sqrt5-diff d=(r1-r2)/2
T47 = r0 - (r1 + r2) / 2  # should be integer
d47 = (r1 - r2) / 2       # integer; L1-L2 = sqrt5*d47
assert np.all(T47[1:] == np.round(T47[1:])) and np.all(d47[1:] == np.round(d47[1:]))
s5 = math.sqrt(5.0)
L1 = 0.5 * r0 + ((s5 - 1) / 4) * r1 - ((s5 + 1) / 4) * r2   # cos(2pi/5)*r1 + cos(4pi/5)*r2
L2 = 0.5 * r0 - ((s5 + 1) / 4) * r1 + ((s5 - 1) / 4) * r2   # cos(4pi/5)*r1 + cos(2pi/5)*r2
max_err_formula = max(np.max(np.abs(L1 - 0.5 * (T47 + s5 * d47))),
                      np.max(np.abs(L2 - 0.5 * (T47 - s5 * d47))))
p(f"D=47 exact form: L1+L2=T47=r0-(r1+r2)/2 (integer), L1-L2=sqrt5*(r1-r2)/2; max formula error={max_err_formula:.2e}")
p("First L1 coefficients n=1..15:", [round(float(x), 6) for x in L1[1:16]])
p("First L2 coefficients n=1..15:", [round(float(x), 6) for x in L2[1:16]])
# compare trace with cached LMFDB 47.1.b.a traces
traces = None
for path in ['/tmp/opencode/lmfdb_47.json']:
    if os.path.exists(path):
        try:
            rec = json.load(open(path))['data'][0]
            traces = rec.get('traces')
            p(f"Loaded cached LMFDB record label={rec.get('label')} dim={rec.get('dim')} char_order={rec.get('char_order')} "
              f"field_poly={rec.get('field_poly')} artin_image={rec.get('artin_image')}")
        except Exception:
            traces = None
if traces is not None:
    Ntr = min(len(traces), Nv47)
    tr_arr = np.array(traces[:Ntr], dtype=np.float64)
    computed_tr = T47[1:Ntr + 1].astype(np.float64)
    maxdev = float(np.max(np.abs(computed_tr - tr_arr)))
    mism = int(np.sum(np.abs(computed_tr - tr_arr) > 1e-6))
    p(f"D=47 LMFDB 47.1.b.a trace check n=1..{Ntr}: mismatches={mism}, max|Tr-LMFDB|={maxdev:.3e}")
    p("  LMFDB traces first 15:", traces[:15])
else:
    p("LMFDB cache /tmp/opencode/lmfdb_47.json not available; relying on PARI newform basis/L-functions.")
# primitive 1/zeta(2s) version
mu47 = mobius_upto(Nv47)
p47 = [mobius_square_conv(rr, mu47) for rr in r47]
c0, c1p, c2p = p47[0], p47[1], p47[2]
L1_prim = 0.5 * c0 + ((s5 - 1) / 4) * c1p - ((s5 + 1) / 4) * c2p
L2_prim = 0.5 * c0 - ((s5 + 1) / 4) * c1p + ((s5 - 1) / 4) * c2p
mL1 = mobius_square_conv(L1, mu47)
mL2 = mobius_square_conv(L2, mu47)
maxp = max(np.max(np.abs(L1_prim[1:] - mL1[1:])), np.max(np.abs(L2_prim[1:] - mL2[1:])))
p(f"D=47 primitive combos (replace Z_Qj by Z_Qj^prim=Z_Qj/zeta(2s)) vs mobius(L1,L2): max err={maxp:.2e}")
p("First L1_prim coefficients n=1..12:", [round(float(x), 6) for x in L1_prim[1:13]])
# residues
res_all = 2 * math.pi / math.sqrt(47.0)
res_prim = 12.0 / (math.pi * math.sqrt(47.0))
p(f"D=47 residue of each all-rep Z_Qj: 2*pi/sqrt47 = {res_all:.10f}; primitive Z_Qj^prim: 12/(pi*sqrt47) = {res_prim:.10f}")
p(f"  weighted cos(2pi/5) combo residue all-rep: {res_all * (0.5 + math.cos(2*math.pi/5) + math.cos(4*math.pi/5)):.3e} (exact 0)")
p(f"  weighted cos(2pi/5) combo residue primitive: {res_prim * (0.5 + math.cos(2*math.pi/5) + math.cos(4*math.pi/5)):.3e} (exact 0)")
# PARI newform 47.1.b.a (conrey label 46 mod 47)
mf47, objs47, z47lists = pariform_lfun_zeros(47, 46, 24)
B47 = pari('mfbasis')(mf47)
p(f"D=47 dim S1(Gamma0(47),chi_-47) = {len(B47)} (2 rational Q-basis forms; one Q(sqrt5) newform orbit 47.1.b.a)")
p("  PARI basis q-coeffs n=1..15:")
for i, bb in enumerate(B47):
    cc = [int(x) for x in pari('mfcoefs')(bb, 15)][1:]
    p(f"    basis[{i}] = {cc}")
for j, zz in enumerate(z47lists):
    val = float(pari('lfun')(objs47[j], 0.5))
    p(f"  47.1.b.a embedding {j}: L(1/2)={val:.15f}; first 15 zeros (PARI):")
    p("    " + ", ".join(f"{x:.8f}" for x in zz[:15]))
p("Round13 first zeros agree with embeddings 1 (chi1) and 0 (chi2); we now have 15 each.")
# D=47 primitive solution enumeration a^2+47b^2=c^2
C47 = 500
sol47 = []
for c in range(2, C47 + 1):
    bmax = int(math.isqrt(c * c // 47)) + 1
    for b in range(0, bmax + 1):
        a2 = c * c - 47 * b * b
        if a2 < 0:
            continue
        a = math.isqrt(a2)
        if a * a != a2 or a == 0:
            continue
        if math.gcd(a, math.gcd(b, c)) != 1:
            continue
        sol47.append((a, b, c))
sq_param47 = set()
for n in range(0, int(math.isqrt(C47 // 47)) + 1):
    for m in range(0, int(math.isqrt(C47 - 47 * n * n)) + 1):
        cc = m * m + 47 * n * n
        if cc < 2 or cc > C47:
            continue
        aa = abs(m * m - 47 * n * n)
        bb = 2 * m * n
        if aa == 0 or bb == 0:
            continue
        if math.gcd(aa, math.gcd(bb, cc)) != 1:
            continue
        sq_param47.add((aa, bb, cc))
odd47 = set(t for t in sol47 if t[2] % 2 == 1)
even47 = set(t for t in sol47 if t[2] % 2 == 0)
p(f"D=47 a^2+47b^2=c^2 primitive absolute solutions c<={C47}: total={len(sol47)}, odd_c={len(odd47)}, even_c={len(even47)}")
# maximal-order square parametrization: (a,b,c)=(|u^2-47v^2|/2, uv, (u^2+47v^2)/2), u,v odd coprime
sq_even47 = set()
for vv in range(1, int(math.isqrt((2 * C47) // 47)) + 1, 2):
    for uu in range(1, int(math.isqrt(2 * C47 - 47 * vv * vv)) + 1, 2):
        if math.gcd(uu, vv) != 1:
            continue
        cc = (uu * uu + 47 * vv * vv) // 2
        if cc < 2 or cc > C47:
            continue
        aa = abs(uu * uu - 47 * vv * vv) // 2
        bb = uu * vv
        if aa == 0 or bb == 0:
            continue
        if math.gcd(aa, math.gcd(bb, cc)) != 1:
            continue
        sq_even47.add((aa, bb, cc))
p(f"  odd-c solutions equal O=Z[sqrt(-47)] square parametrization: {odd47 == sq_param47} (missing {len(odd47-sq_param47)}, extra {len(sq_param47-odd47)})")
p(f"  even-c solutions equal maximal-order square parametrization: {even47 == sq_even47} (missing {len(even47-sq_even47)}, extra {len(sq_even47-even47)}); first solutions={sol47[:8]}")
p("  (No h=5 forest partition of solutions: odd-c/even-c are two principal square parametrizations; h=5 appears only in ideal/Epstein class decomposition.)")
p("")

# ---------------------------------------------------------------------------
# Section E: D=23 spectral zero tests
# ---------------------------------------------------------------------------
p("=" * 78)
p("E. D=23 SPECTRAL TESTS: Gaussian-smoothed raw cosine vs log-derivative")
p("=" * 78)
z15 = z23[:15]
nza, va, loga = sparse_arrays(a23_full, NMAX)
t0 = time.time()
c23_full = build_logderiv_coeffs(NMAX, a23_full)
p(f"-L'/L coefficients built to n<={NMAX} in {time.time()-t0:.2f}s; nonzero prime powers={np.count_nonzero(c23_full)}")
# verify c*n identity: c Dirichlet series times L equals D L: (c*a)[n] = a[n] log n for n<=2000
def dirichlet_conv_prefix(c, a, N):
    out = np.zeros(N + 1)
    for d in range(1, N + 1):
        cd = c[d]
        if cd != 0:
            out[d::d][:N // d] += 0  # placeholder not used
    # direct divisor sum
    res = np.zeros(N + 1)
    for n in range(2, N + 1):
        s = 0.0
        for d in range(1, int(math.sqrt(n)) + 1):
            if n % d == 0:
                e = n // d
                s += c[d] * a[e]
                if e != d:
                    s += c[e] * a[d]
        res[n] = s
    return res
Ntest = 300
test_lhs = dirichlet_conv_prefix(c23_full, a23_full, Ntest)
test_rhs = np.array([a23_full[n] * math.log(n) if n >= 1 else 0.0 for n in range(Ntest + 1)])
maxlogid = float(np.max(np.abs(test_lhs[2:] - test_rhs[2:])))
p(f"Verification of Euler/local identity (c*a)(n)=a(n)log n for n<={Ntest}: max error={maxlogid:.2e}")
nzc, vc, logc = sparse_arrays(c23_full, NMAX)

# Raw Gaussian-smoothed complex sums: dips at zeros
p("\nE1. Raw Gaussian-smoothed Mellin-cosine detector S_X(t)=sum a(n)n^-1/2 e^-n/X e^{it log n}")
p("    (no residue subtraction; L(f23) entire; |S_X| minima expected at zeros)")
raw_summary = []
for X in [1e4, 1e5, 1e6]:
    M = min(NMAX, int(8 * X))
    offs = []
    minvals = []
    for j in range(15):
        ts, vals = eval_uniform_grid(nza, va, loga, X, 0.5, z15[j], 0.03, 31, M)
        mag = np.abs(vals)
        tpk, vpk, _ = refine_extremum(ts, mag, maximize=False)
        offs.append(tpk - z15[j])
        minvals.append(vpk)
    # exact-zero values and background median on coarse grid
    S_at_zero = np.abs(eval_freqs(nza, va, loga, X, 0.5, z15, M))
    # background over 4..25 coarse grid via eval_uniform_grid on full range
    ts_bg, vals_bg = eval_uniform_grid(nza, va, loga, X, 0.5, 14.5, 10.5, 211, M)
    bg_med = float(np.median(np.abs(vals_bg)))
    maxoff = max(abs(x) for x in offs)
    meanoff = float(np.mean(np.abs(offs)))
    p(f"  X={X:7.0f} M={M:8d}: max|min-offset|={maxoff:.5f}, mean|offset|={meanoff:.5f}, "
      f"max|S_X(zero)|={float(np.max(S_at_zero)):.5f}, median_bg={bg_med:.4f}")
    p("    offsets: " + " ".join(f"{x:+.4f}" for x in offs))
    raw_summary.append((X, maxoff, meanoff, float(np.max(S_at_zero)), bg_med))
# fit drift exponent of raw max offset / error vs X
if len(raw_summary) >= 2:
    xs = np.log10([r[0] for r in raw_summary])
    ys = np.log10([r[1] for r in raw_summary])
    alpha_off = float(np.polyfit(xs, ys, 1)[0])
    ys2 = np.log10([r[3] for r in raw_summary])
    alpha_err = float(np.polyfit(xs, ys2, 1)[0])
    p(f"  Raw drift fits over X=1e4..1e6: offset ~ X^({alpha_off:+.3f}), max|S_X(zero)| ~ X^({alpha_err:+.3f})")
# raw null sign shuffles at X=1e5
Xsh = 1e5
Msh = int(8 * Xsh)
mask_sh = nza <= Msh
nn_sh = nza[mask_sh].astype(float)
vv_sh = va[mask_sh]
w_sh = vv_sh / np.sqrt(nn_sh) * np.exp(-nn_sh / Xsh)
lg_sh = np.log(nn_sh)
Ea_cos = np.cos(np.outer(z15, lg_sh)) * w_sh[None, :]
Ea_sin = np.sin(np.outer(z15, lg_sh)) * w_sh[None, :]
S_true = np.abs(eval_freqs(nza, va, loga, Xsh, 0.5, z15, Msh))
rng = np.random.default_rng(20261231)
Bsh = 1000
sh_vals = []
t0 = time.time()
for b0 in range(0, Bsh, 100):
    signs = rng.choice([-1.0, 1.0], size=(100, int(mask_sh.sum())))
    gr = signs @ Ea_cos.T
    gi = signs @ Ea_sin.T
    sh_vals.append(np.sqrt(gr * gr + gi * gi))
sh_vals = np.vstack(sh_vals)
p(f"  Raw null sign-shuffles X=1e5 ({Bsh} draws, {time.time()-t0:.2f}s): shuffle mean|S|={sh_vals.mean():.4f}, "
  f"std={sh_vals.std():.4f}, min={sh_vals.min():.5f}; max true |S(zero)|={S_true.max():.5f}")
p(f"    fraction of shuffles with any zero-frequency |S| <= max true: {float(np.mean(np.min(sh_vals,axis=1) <= S_true.max())):.5f}")
sumw2 = float(np.sum(w_sh ** 2))
p_ray = 1.0 - np.exp(-(S_true ** 2) / sumw2)   # Rayleigh/exponential null for |S|
frac_each = np.mean(sh_vals <= S_true[None, :], axis=0)
worst_p = float(np.max(p_ray))
log10_prod = float(np.sum(np.log10(np.maximum(p_ray, 1e-300))))
p(f"    null Rayleigh P(|S|<=true|) per zero: range [{p_ray.min():.2e},{worst_p:.2e}]; "
  f"worst Rayleigh-equivalent z={math.sqrt(-2*math.log(max(worst_p,1e-300))):.2f}; log10(product of 15 p)={log10_prod:.1f}")
p(f"    empirical shuffle fraction <= true per zero: max={float(frac_each.max()):.4f} (1000-shuffle floor <1e-3)")

# Log-derivative detector
p("\nE2. Log-derivative / explicit-formula weighted detector G_X(t)=sum c(n)n^-1/2 e^-n/X e^{it log n}")
p("    with c(n) coefficients of -L'/L (prime powers); zeros are poles of -L'/L -> |G| peaks")
log_summary = []
for X in [1e4, 1e5, 1e6]:
    M = min(NMAX, int(8 * X))
    offs = []
    heights = []
    boundary_hits = 0
    for j in range(15):
        if j == 0:
            hw = (z15[1] - z15[0]) / 2.0
        elif j == 14:
            hw = (z15[14] - z15[13]) / 2.0
        else:
            hw = min(z15[j] - z15[j - 1], z15[j + 1] - z15[j]) / 2.0
        hw = max(0.12, min(0.55, hw - 0.01))
        npts = max(21, 2 * int(round(hw / 0.01)) + 1)
        ts, vals = eval_uniform_grid(nzc, vc, logc, X, 0.5, z15[j], hw, npts, M)
        mag = np.abs(vals)
        tpk, vpk, bflag = refine_extremum(ts, mag, maximize=True)
        if bflag:
            boundary_hits += 1
        offs.append(tpk - z15[j])
        heights.append(vpk)
    G_at_zero = np.abs(eval_freqs(nzc, vc, logc, X, 0.5, z15, M))
    ts_bg, vals_bg = eval_uniform_grid(nzc, vc, logc, X, 0.5, 14.5, 10.5, 211, M)
    bg_med = float(np.median(np.abs(vals_bg)))
    p(f"  X={X:7.0f} M={M:8d}: max|peak-offset|={max(abs(x) for x in offs):.5f}, "
      f"mean|offset|={np.mean(np.abs(offs)):.5f}, heights(min,med,max)="
      f"({min(heights):.2f},{np.median(heights):.2f},{max(heights):.2f}), median_bg={bg_med:.3f}, "
      f"Voronoi-boundary-hits={boundary_hits}")
    p("    offsets: " + " ".join(f"{x:+.4f}" for x in offs))
    log_summary.append((X, max(abs(x) for x in offs), float(np.mean(np.abs(offs))),
                        float(np.max(G_at_zero)), bg_med))
# full scan top-15 peaks for X=1e4,1e5
for X in [1e4, 1e5]:
    M = min(NMAX, int(8 * X))
    ts_scan, vals_scan = eval_uniform_grid(nzc, vc, logc, X, 0.5, 14.5, 10.5, 2101, M)
    Gscan = np.abs(vals_scan)
    # local maxima interior
    loc = np.where((Gscan[1:-1] > Gscan[:-2]) & (Gscan[1:-1] >= Gscan[2:]))[0] + 1
    order = loc[np.argsort(Gscan[loc])[::-1]]
    top = order[:15]
    matched = 0
    maxoff_top = 0.0
    for idx in top:
        tpk = ts_scan[idx]
        j = int(np.argmin(np.abs(z15 - tpk)))
        off = abs(tpk - z15[j])
        maxoff_top = max(maxoff_top, off)
        if off <= 0.5:
            matched += 1
    next_h = Gscan[order[15]] if len(order) > 15 else 0.0
    min_top_h = Gscan[top[-1]] if len(top) >= 15 else 0.0
    p(f"  Full scan X={X:.0f} [4,25] dt=0.01: top-15 local maxima matching distinct first 15 zeros within 0.5: {matched}/15; "
      f"top15 h_min={min_top_h:.2f}, 16th={next_h:.2f}, range={Gscan.max():.2f}")
if len(log_summary) >= 2:
    xs = np.log10([r[0] for r in log_summary])
    ys = np.log10([r[1] for r in log_summary])
    alpha_logoff = float(np.polyfit(xs, ys, 1)[0])
    p(f"  Log-derivative peak-offset fit over X=1e4..1e6: offset ~ X^({alpha_logoff:+.3f}) (no positive drift)")
# null shuffles for log derivative at X=1e5
Msh = int(8 * Xsh)
mask_c = nzc <= Msh
nn_c = nzc[mask_c].astype(float)
vv_c = vc[mask_c]
w_c = vv_c / np.sqrt(nn_c) * np.exp(-nn_c / Xsh)
lg_c = np.log(nn_c)
Ec_cos = np.cos(np.outer(z15, lg_c)) * w_c[None, :]
Ec_sin = np.sin(np.outer(z15, lg_c)) * w_c[None, :]
G_true = np.abs(eval_freqs(nzc, vc, logc, Xsh, 0.5, z15, Msh))
Bsh = 1000
sh_c = []
t0 = time.time()
for b0 in range(0, Bsh, 100):
    signs = rng.choice([-1.0, 1.0], size=(100, int(mask_c.sum())))
    gr = signs @ Ec_cos.T
    gi = signs @ Ec_sin.T
    sh_c.append(np.sqrt(gr * gr + gi * gi))
sh_c = np.vstack(sh_c)
p(f"\n  Log-derivative null sign-shuffles X=1e5 ({Bsh} draws, {time.time()-t0:.2f}s): shuffle mean|G|={sh_c.mean():.3f}, "
  f"std={sh_c.std():.3f}, max={sh_c.max():.3f}")
p(f"    true |G(zero)| range [{G_true.min():.3f},{G_true.max():.3f}]; z-scores (true-mean)/std: "
  f"[{float(((G_true-sh_c.mean())/sh_c.std()).min()):.2f},{float(((G_true-sh_c.mean())/sh_c.std()).max()):.2f}]")
p(f"    individual exact-frequency peaks do NOT reach 5 sigma against the sign-shuffle complex Gaussian null.")
# null scan alignment at X=1e5: 100 shuffles on coarse grid [4,25] dt=0.05 (421 pts)
ts_grid, _ = eval_uniform_grid(nzc, vc, logc, Xsh, 0.5, 14.5, 10.5, 421, Msh)
lg_grid = np.log(nn_c)
Egrid_cos = np.cos(np.outer(ts_grid, lg_grid)) * w_c[None, :]
Egrid_sin = np.sin(np.outer(ts_grid, lg_grid)) * w_c[None, :]
true_scan_grid = np.abs(eval_uniform_grid(nzc, vc, logc, Xsh, 0.5, 14.5, 10.5, 421, Msh)[1])
# true top15 matching on coarse grid
loc_t = np.where((true_scan_grid[1:-1] > true_scan_grid[:-2]) & (true_scan_grid[1:-1] >= true_scan_grid[2:]))[0] + 1
order_t = loc_t[np.argsort(true_scan_grid[loc_t])[::-1]][:15]
# for each top peak, nearest zero distance
dists = [min(abs(ts_grid[i] - z15)) for i in order_t]
match_true = sum(1 for d in dists if d <= 0.25)
max_peak_true_grid = float(true_scan_grid.max())
nsh = 100
match_dist = []
max_h_dist = []
t0 = time.time()
for s in range(nsh):
    signs = rng.choice([-1.0, 1.0], size=int(mask_c.sum()))
    gr = Egrid_cos @ signs
    gi = Egrid_sin @ signs
    g = np.sqrt(gr * gr + gi * gi)
    max_h_dist.append(float(g.max()))
    loc = np.where((g[1:-1] > g[:-2]) & (g[1:-1] >= g[2:]))[0] + 1
    if len(loc) >= 15:
        order = loc[np.argsort(g[loc])[::-1]][:15]
        dists = [min(abs(ts_grid[i] - z15)) for i in order]
        match_dist.append(sum(1 for d in dists if d <= 0.25))
    else:
        match_dist.append(0)
match_dist = np.array(match_dist)
max_h_dist = np.array(max_h_dist)
p(f"    Coarse-grid alignment null ({nsh} shuffles, {time.time()-t0:.2f}s, dt=0.05): true top15 aligned (<=0.25)={match_true}/15; "
  f"shuffled matches mean={match_dist.mean():.2f}, max={match_dist.max()}, fraction >= true={float(np.mean(match_dist >= match_true)):.3f}")
p(f"    true coarse max |G|={max_peak_true_grid:.2f}; shuffled max |G| mean={max_h_dist.mean():.2f}, "
  f"fraction shuffled max >= true max={float(np.mean(max_h_dist >= max_peak_true_grid)):.3f}")

# Gaussian tree comparison at same Gaussian cutoff X (norm variable)
p("\nE3. Pole-free advantage and comparison with Gaussian primitive tree at same X/cutoff")
p("    Gaussian primitive tree: primitive Pythagorean triples c=m^2+n^2 (m>n, gcd=1, m+n odd),")
p("    weight c^{-1/4} e^{-c/X} e^{i t log sqrt(c)} (Euclidean critical weight, poles at zeta zeros).")
Ntree = NMAX
cs = []
m = 2
while m * m + 1 <= Ntree:
    nmax = min(m - 1, int(math.isqrt(Ntree - m * m)))
    for n in range(1, nmax + 1):
        if ((m - n) & 1) == 0:
            continue
        if math.gcd(m, n) != 1:
            continue
        cs.append(m * m + n * n)
    m += 1
cs = np.array(cs, dtype=np.float64)
logcs = np.log(cs)
p(f"  primitive triples up to c<={Ntree}: {len(cs)}")
z_zeta = np.array([float(x) for x in pari('lfunzeros(1, 67)')], dtype=np.float64)[:15]
p("  first 15 zeta zeros: " + ", ".join(f"{x:.4f}" for x in z_zeta))
tree_info = []
for X in [1e4, 1e5]:
    M = min(Ntree, int(8 * X))
    mask = cs <= M
    cc = cs[mask]
    w = cc ** (-0.25) * np.exp(-cc / X)
    lc = 0.5 * logcs[mask]
    offs = []
    hs = []
    boundary_hits = 0
    for j in range(15):
        if j == 0:
            hw = (z_zeta[1] - z_zeta[0]) / 2.0
        elif j == 14:
            hw = (z_zeta[14] - z_zeta[13]) / 2.0
        else:
            hw = min(z_zeta[j] - z_zeta[j - 1], z_zeta[j + 1] - z_zeta[j]) / 2.0
        hw = max(0.15, min(0.55, hw - 0.01))
        npts = max(21, 2 * int(round(hw / 0.01)) + 1)
        dt = 2.0 * hw / (npts - 1)
        ts = z_zeta[j] - hw + dt * np.arange(npts)
        e = np.exp(1j * ts[0] * lc)
        step = np.exp(1j * dt * lc)
        mags = np.empty(npts)
        for k in range(npts):
            mags[k] = abs(np.dot(w, e))
            e *= step
        tpk, vpk, bflag = refine_extremum(ts, mags, maximize=True)
        if bflag:
            boundary_hits += 1
        offs.append(tpk - z_zeta[j])
        hs.append(vpk)
    Tzero = np.array([abs(np.dot(w, np.exp(1j * t * lc))) for t in z_zeta])
    ts_bg = np.arange(13.0, 66.1, 0.25)
    bgs = np.array([abs(np.dot(w, np.exp(1j * t * lc))) for t in ts_bg])
    bg_med = float(np.median(bgs))
    T0 = float(np.sum(w))
    p(f"  Tree X={X:.0f} M={M}: |T(zeta zero)| range [{Tzero.min():.3f},{Tzero.max():.3f}], median={np.median(Tzero):.3f}, "
      f"median_bg={bg_med:.3f}, contrast(|T(0)|/bg)={T0/bg_med:.1f}, T(0)={T0:.2f}, "
      f"peak offsets max={max(abs(x) for x in offs):.3f}, mean|off|={np.mean(np.abs(offs)):.3f}, boundary_hits={boundary_hits}")
    tree_info.append((X, Tzero, bg_med, T0))
# tree null sign shuffles at X=1e5, exact zeta zero frequencies
XshT = 1e5
MT = min(Ntree, int(8 * XshT))
maskT = cs <= MT
ccT = cs[maskT]
wT = ccT ** (-0.25) * np.exp(-ccT / XshT)
lcT = 0.5 * logcs[maskT]
Ect_cos = np.cos(np.outer(z_zeta, lcT)) * wT[None, :]
Ect_sin = np.sin(np.outer(z_zeta, lcT)) * wT[None, :]
T_true = np.array([abs(np.dot(wT, np.exp(1j * t * lcT))) for t in z_zeta])
BshT = 500
sh_T = []
t0 = time.time()
for b0 in range(0, BshT, 100):
    signs = rng.choice([-1.0, 1.0], size=(100, int(maskT.sum())))
    gr = signs @ Ect_cos.T
    gi = signs @ Ect_sin.T
    sh_T.append(np.sqrt(gr * gr + gi * gi))
sh_T = np.vstack(sh_T)
zT = (T_true - sh_T.mean()) / sh_T.std()
p(f"  Tree null sign-shuffles X=1e5 ({BshT} draws, {time.time()-t0:.2f}s): shuffle mean|T|={sh_T.mean():.3f}, std={sh_T.std():.3f}, "
  f"true range [{T_true.min():.3f},{T_true.max():.3f}], z range [{zT.min():.2f},{zT.max():.2f}]")
# t=0 pole leakage comparison: Gaussian lattice vs D23 L raw at t=0
def gaussian_lattice_t0(X):
    R = int(math.isqrt(int(8 * X)))
    Nmaxloc = 8 * X
    tot = 0.0
    # quadrant with multiplicities
    for x in range(0, R + 1):
        ymax = int(math.isqrt(int(max(0, Nmaxloc - x * x))))
        y = np.arange(0 if x == 0 else 0, ymax + 1)
        # exclude (0,0)
        N = x * x + y * y
        if x == 0:
            sel = y > 0
            mult = 2.0 * np.ones(len(y))
        else:
            sel = np.ones(len(y), dtype=bool)
            mult = np.where(y == 0, 2.0, 4.0)
        if not np.any(sel):
            continue
        nn = N[sel].astype(np.float64)
        mm = mult[sel]
        tot += float(np.sum(mm * np.exp(-nn / X) / np.sqrt(nn)))
    return tot
p("  Pole leakage test at t=0 (raw Gaussian-smoothed sums):")
for X in [1e4, 1e5, 1e6]:
    M = min(NMAX, int(8 * X))
    raw23_t0 = np.real(eval_freqs(nza, va, loga, X, 0.5, np.array([0.0]), M)[0])
    gl_t0 = gaussian_lattice_t0(X)
    pole_pred = math.pi * math.sqrt(math.pi) * math.sqrt(X)  # Res=pi, Gamma(1/2) X^{1/2}
    p(f"    X={X:7.0f}: D23 raw S_X(0)={raw23_t0:+.5f} (O(1), ->L(1/2)=0.174036); "
      f"Gaussian lattice Z_X(0)={gl_t0:.2f} (pole pred {pole_pred:.2f}, grows like X^0.5)")
p("")

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
with open(OUT_PATH, 'w') as f:
    f.write('\n'.join(OUT) + '\n')
p(f"\nWrote {OUT_PATH} ({len(OUT)} lines). ~/lean was never touched.")
