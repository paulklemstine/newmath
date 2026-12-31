#!/usr/bin/env python3
# Round 17: general class-group convolution / character inversion, public
# genus-2 cyclic-C3 example over F3, ray-class twists over F3[t], and exact
# checks of the formulas.  Writes only under ~/newmath; ~/lean untouched.
import itertools, math, cmath
from collections import Counter

print("="*78)
print("ROUND 17: general class-group convolution, cyclic C3, ray-class twists")
print("="*78)

# ---------------------------------------------------------------------------
# Basic F3 polynomial arithmetic (low -> high coefficients)
# ---------------------------------------------------------------------------
p = 3

def ptrim(a):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                  for i in range(n)])

def psub(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
                  for i in range(n)])

def pmul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i+j] = (c[i+j] + x*y) % p
    return ptrim(c)

def pdivmod(a, b):
    a = ptrim(a[:]); b = ptrim(b[:])
    inv = pow(b[-1], -1, p)
    q = [0]*max(1, len(a)-len(b)+1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        sh = len(a)-len(b); c = (a[-1]*inv) % p; q[sh] = c
        for j, bj in enumerate(b):
            a[sh+j] = (a[sh+j] - c*bj) % p
        a = ptrim(a)
    return ptrim(q), a

def pmod(a, b):
    return pdivmod(a, b)[1]

def pmonic(a):
    a = ptrim(a)
    inv = pow(a[-1], -1, p)
    return ptrim([(x*inv) % p for x in a])

def pgcd(a, b):
    a = ptrim(a[:]); b = ptrim(b[:])
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, pmod(a, b)
    return pmonic(a)

def peval(a, x):
    r = 0
    for c in reversed(a):
        r = (r*x + c) % p
    return r

def monic_polys(d):
    # monic of exact degree d, low -> high
    out = []
    for cs in itertools.product(range(p), repeat=d):
        out.append(ptrim(list(cs) + [1]))
    return out

# ---------------------------------------------------------------------------
# Generic finite abelian group (cyclic or C2xC2), convolution helpers
# ---------------------------------------------------------------------------
class Cyc:
    def __init__(self, n):
        self.n = n
        self.neg = [(-i) % n for i in range(n)]
    def add(self, i, j):
        return (i+j) % self.n

class C2C2:
    def __init__(self):
        self.n = 4
        self.neg = [0, 1, 2, 3]
    def add(self, i, j):
        return i ^ j

def compute_QP(A, G, H):
    """Given A[k][n] partial counts, return Q_k, P_k on group G, height<=H.
       Q_k = sum_l zeta_l(x^4) P_{k-l};  height 3u+v."""
    ncl = G.n
    Q = [[0]*(H+1) for _ in range(ncl)]
    for k in range(ncl):
        nmax = len(A[k])-1
        for u in range(1, min(nmax, H//3)+1):
            Au = A[k][u]
            if not Au:
                continue
            for v in range(0, u):
                h = 3*u+v
                if h > H:
                    break
                if v <= nmax and A[k][v]:
                    Q[k][h] += Au*A[k][v]
    P = [[0]*(H+1) for _ in range(ncl)]
    for h in range(H+1):
        for k in range(ncl):
            val = Q[k][h]
            for d in range(1, h//4+1):
                for l in range(ncl):
                    if d < len(A[l]) and A[l][d]:
                        kml = G.add(k, G.neg[l])
                        val -= A[l][d]*P[kml][h-4*d]
            P[k][h] = val
    return Q, P

def cyclotomic_chars(n):
    return [[cmath.exp(2j*math.pi*r*k/n) for k in range(n)] for r in range(n)]

def C2C2_chars():
    out = []
    for r in range(2):
        for s in range(2):
            row = []
            for k in range(4):
                i = k & 1; j = (k >> 1) & 1
                row.append((-1.0)**((r*i+s*j) % 2))
            out.append(row)
    return out

def dft(P, chars):
    out = []
    n = len(chars[0])
    for ch in chars:
        arr = []
        for h in range(len(P[0])):
            arr.append(sum(ch[k]*P[k][h] for k in range(n)))
        out.append(arr)
    return out

def L_coeffs_from_A(A, chars, maxn):
    out = []
    for ch in chars:
        out.append([sum(ch[k]*A[k][n] for k in range(len(ch)))
                    for n in range(maxn+1)])
    return out

def verify_convolution(hatQ, hatP, Lcoeff, H):
    worst = 0.0
    ok = True
    for chi in range(len(hatQ)):
        for h in range(H+1):
            s = 0j
            for n, b in enumerate(Lcoeff[chi]):
                if 4*n > h:
                    break
                s += b*hatP[chi][h-4*n]
            diff = abs(s - hatQ[chi][h])
            worst = max(worst, diff)
            if diff > 1e-6:
                ok = False
    return ok, worst

def recover_L_from_ratio(hatQ, hatP, Lcoeff, chi, H):
    '''Recover L_A(x,chi) coefficients b_n (n up to len(Lcoeff[chi])-1)
       from hatQ = L(x^4) hatP, at the leading order of hatP.'''
    lead = next((i for i in range(H+1) if abs(hatP[chi][i]) > 1e-7), None)
    if lead is None:
        return None
    rec = []
    for k in range(len(Lcoeff[chi])):
        idx = lead + 4*k
        if idx > H:
            break
        val = hatQ[chi][idx] if idx <= H else 0j
        for n in range(k):
            if idx-4*n >= 0:
                val -= rec[n]*hatP[chi][idx-4*n]
        b = val/hatP[chi][lead]
        if abs(b.imag) < 1e-7:
            b = b.real
        rec.append(b)
    return lead, rec

# ---------------------------------------------------------------------------
# [1] New example: genus 2 over F3 with Cl = C3 (prime order => cyclic)
#     C: y^2 = x^5 + 2x^4 + 2x^3 + x^2 + 2
#     N1=1, N2=11, P_C(T)=1-3T+5T^2-9T^3+9T^4, h=3.
# ---------------------------------------------------------------------------
print("\n[1] NEW GENUS-2 CYCLIC C3 EXAMPLE over F3")
f5 = [2, 0, 1, 2, 2, 1]   # 2 + x^2 + 2x^3 + 2x^4 + x^5
q = 3; gcur = 2; h = 3; H = 30
# point counts N1,N2 and P_C(T)
def count_affine_f(fpoly, d):
    # GF(3^d) using x^d?  just use irreducible modulus for d=1,2
    if d == 1:
        return sum(1 for x in range(3) if peval(fpoly, x) in (0, 1))
    # F9 = F3[i], i^2=2 (x^2+1)
    els = [(a, b) for a in range(3) for b in range(3)]
    def m9(u, v):
        return ((u[0]*v[0] + 2*u[1]*v[1]) % 3,
                (u[0]*v[1] + u[1]*v[0]) % 3)
    def e9(coef, z):
        r = (0, 0)
        for c in reversed(coef):
            r = m9(r, z); r = ((r[0]+c) % 3, r[1])
        return r
    cnt = 0
    for z in els:
        val = e9(fpoly, z)
        cnt += sum(1 for y in els if m9(y, y) == val)
    return cnt
# N1
N1 = 1
for x in range(3):
    v = peval(f5, x)
    N1 += 1 if v == 0 else (2 if v == 1 else 0)
N2 = 1 + count_affine_f(f5, 2)
S1 = 4 - N1; S2 = 10 - N2; e2 = (S1*S1 - S2)//2
Pc = [1, -S1, e2, -3*S1, 9]
assert Pc == [1, -3, 5, -9, 9] and sum(Pc) == 3
print("    f(x)=x^5+2x^4+2x^3+x^2+2; N1=%d N2=%d; P_C(T)=%s; h=P_C(1)=%d"
      % (N1, N2, Pc, h))

# partial zeta coefficients from closed points degree<=3:
# A_0=[1,0,0]; A_1=[0,0,0]; A_2=[3,1,1]; A_3=[0,3,3]; A_n=[3^(n-2)]*3 for n>=4.
# Explain degree-2 points: 3 principal (x in F3, y^2=2 over F9) and 2 over
# x^2+1 (classes +-g). Degree-3 points: 6, split 3/3 in classes +-g.
Nmax = H//3 + 2
A_c3 = [[0]*(Nmax+1) for _ in range(3)]
A_c3[0][0] = 1
A_c3[0][2] = 3; A_c3[1][2] = 1; A_c3[2][2] = 1
A_c3[0][3] = 0; A_c3[1][3] = 3; A_c3[2][3] = 3
for n in range(4, Nmax+1):
    for k in range(3):
        A_c3[k][n] = 3**(n-2)
# check total zeta coefficients P_C(x)/(1-3x)
def zeta_from_P(Pcoef, q, N):
    out = []
    for n in range(N+1):
        v = Pcoef[n] if n < len(Pcoef) else 0
        if n >= 1:
            v += q*out[n-1]
        out.append(v)
    return out
zser = zeta_from_P(Pc, q, Nmax)
assert all(sum(A_c3[k][n] for k in range(3)) == zser[n]
           for n in range(Nmax+1))
print("    A_n(k) base: n=2 -> %s, n=3 -> %s, n>=4 -> 3^(n-2) each; sums match zeta_A."
      % ([A_c3[k][2] for k in range(3)], [A_c3[k][3] for k in range(3)]))

G3 = Cyc(3)
Q3, P3 = compute_QP(A_c3, G3, H)
chars3 = cyclotomic_chars(3)
hatQ3 = dft(Q3, chars3)
hatP3 = dft(P3, chars3)
Lc3_small = [row[:4] for row in L_coeffs_from_A(A_c3, chars3, 4)]
# trivial character uses the full rational zeta_A; nontrivial b_n=0 for n>=4
Lc3_full = []
for chi in range(3):
    if chi == 0:
        Lc3_full.append(zser[:H//4+1])
    else:
        row = [0]*(H//4+1)
        for n in range(4):
            row[n] = Lc3_small[chi][n]
        Lc3_full.append(row)
Lc3 = Lc3_small
ok3, worst3 = verify_convolution(hatQ3, hatP3, Lc3_full, H)
print("    convolution Q_k=sum_l zeta_l(x^4)P_{k-l} and hatQ=L_A(x^4,chi)hatP:")
print("      verified all 3 characters through x^%d; max error %.2e -> %s"
      % (H, worst3, "OK" if ok3 else "FAIL"))
print("    L_A(x,chi) coefficients b_0..b_3:")
for chi in range(3):
    print("      chi_%d: %s" % (chi, [round(x.real if abs(x.imag) < 1e-8 else x, 4)
                                     for x in Lc3[chi]]))
for chi in range(1, 3):
    lead, rec = recover_L_from_ratio(hatQ3, hatP3, Lc3, chi, H)
    print("    inverse from ratio chi_%d: leading height %d, recovered %s"
          % (chi, lead, [round(x, 4) for x in rec]))
print("    P_0 coeffs h=6,9,11,12,14:", [P3[0][x] for x in [6, 9, 11, 12, 14]])
print("    Q_0 coeffs h=6,9,11,12,14:", [Q3[0][x] for x in [6, 9, 11, 12, 14]])
print("    P_k at h=14 (classes 0,1,2):", [P3[k][14] for k in range(3)])
# nontrivial L polynomials factor (1-x)(1+x+3x^2), Frobenius eigenvalues
print("    nontrivial L_A=(1-x)(1+x+3x^2); Frobenius eigenvalues of 1+x+3x^2:",
      [complex(-0.5, math.sqrt(11)/2), complex(-0.5, -math.sqrt(11)/2)])

# direct coordinate-ring enumeration of genus-2 C3 curve through height 14
def g2_elements_deg(n):
    # L(n inf) basis {x^i:2i<=n} union {x^j y:2j+5<=n}
    B = []
    i = 0
    while 2*i <= n:
        B.append(('x', [0]*i + [1])); i += 1
    j = 0
    while 2*j+5 <= n:
        B.append(('y', [0]*j + [1])); j += 1
    els = []
    if n == 0:
        return [((c,), (0,)) for c in (1, 2)]
    for coeffs in itertools.product(range(3), repeat=len(B)):
        Px = [0]; Qy = [0]
        for c, (kind, poly) in zip(coeffs, B):
            if c:
                if kind == 'x':
                    Px = padd(Px, [(c*t) % 3 for t in poly])
                else:
                    Qy = padd(Qy, [(c*t) % 3 for t in poly])
        dP = 2*(len(Px)-1) if not (len(Px) == 1 and Px[0] == 0) else -1
        dQ = 2*(len(Qy)-1)+5 if not (len(Qy) == 1 and Qy[0] == 0) else -1
        if max(dP, dQ) == n:
            els.append((tuple(Px), tuple(Qy)))
    return els

def g2_eval(el, x, y):
    Px, Qy = el
    v = 0
    for c in reversed(Px):
        v = (v*x + c) % 3
    w = 0
    for c in reversed(Qy):
        w = (w*x + c) % 3
    return (v + w*y) % 3

# affine F9 points of curve y^2=f5(x)
els9 = [(a, b) for a in range(3) for b in range(3)]
def m9(u, v):
    return ((u[0]*v[0] + 2*u[1]*v[1]) % 3,
            (u[0]*v[1] + u[1]*v[0]) % 3)
def e9(coef, z):
    r = (0, 0)
    for c in reversed(coef):
        r = m9(r, z); r = ((r[0]+c) % 3, r[1])
    return r
pts9 = []
for z in els9:
    val = e9(f5, z)
    for y in els9:
        if m9(y, y) == val:
            pts9.append((z, y))
# no affine F3 points; evaluate over F9 using tuple arithmetic
def g2_eval9(el, x, y):
    Px, Qy = el
    v = (0, 0)
    for c in reversed(Px):
        v = m9(v, x); v = ((v[0]+c) % 3, v[1])
    w = (0, 0)
    for c in reversed(Qy):
        w = m9(w, x); w = ((w[0]+c) % 3, w[1])
    wy = m9(w, y)
    return ((v[0]+wy[0]) % 3, (v[1]+wy[1]) % 3)
EL = {n: g2_elements_deg(n) for n in range(5)}
mask = {}
for n in range(1, 5):
    for el in EL[n]:
        mm = 0
        for idx, (z, y) in enumerate(pts9):
            if g2_eval9(el, z, y) == (0, 0):
                mm |= 1 << idx
        mask[el] = mm
all_d = Counter(); prim_d = Counter()
for a in range(1, 5):
    for b in range(0, a):
        hh = 3*a+b
        if hh > 14:
            continue
        if b == 0:
            cnt = len(EL[a])*len(EL[0])//4
            all_d[hh] += cnt; prim_d[hh] += cnt
            continue
        raw_all = 0; raw_prim = 0
        for e1 in EL[a]:
            for e2 in EL[b]:
                raw_all += 1
                if (mask[e1] & mask[e2]) == 0:
                    raw_prim += 1
        all_d[hh] += raw_all//4; prim_d[hh] += raw_prim//4
print("    direct ring: raw counts n=0..4 ->", [len(EL[n]) for n in range(5)])
print("    direct all pairs h<=14:", dict(sorted(all_d.items())))
print("    direct prim pairs h<=14:", dict(sorted(prim_d.items())))
assert all(all_d.get(hh, 0) == Q3[0][hh] for hh in range(15))
assert all(prim_d.get(hh, 0) == P3[0][hh] for hh in range(15))
print("    direct counts match analytic Q_0 and P_0 through h=14 [OK]")

# ---------------------------------------------------------------------------
# [2] Ray class / congruence extension over F3[t] (genus 0 PID)
#     A=F3[t], modulus m irreducible of degree 2 or 3.
#     Ray class group Cl_m = (A/m)^*/F3^* (cyclic of order (3^d-1)/2).
# ---------------------------------------------------------------------------
def ring_mod_poly(f, m):
    return pmod(f, m)

def find_field_generator(m):
    d = len(m)-1
    els = []
    for cs in itertools.product(range(3), repeat=d):
        els.append(tuple(ptrim(list(cs))))
    # identity (1,0,...)
    one = tuple([1]+[0]*(d-1))
    def mul(a, b):
        return tuple(ptrim(list(pmod(pmul(list(a), list(b)), m))) +
                     [0]*(d-len(ptrim(list(pmod(pmul(list(a), list(b)), m))))))
    # simpler: always pad
    def rmul(a, b):
        r = pmod(pmul(list(a), list(b)), m)
        r = ptrim(r) + [0]*d
        return tuple(r[:d])
    order = 3**d - 1
    for g in els:
        if g == (0,)*d:
            continue
        cur = one; seen = set()
        for k in range(order):
            seen.add(cur)
            cur = rmul(cur, g)
        if len(seen) == order and cur == one:
            return g, rmul
    raise RuntimeError("no generator")

def build_field_log(m):
    d = len(m)-1
    g, rmul = find_field_generator(m)
    one = tuple([1]+[0]*(d-1))
    log = {}
    cur = one
    order = 3**d - 1
    for k in range(order):
        log[cur] = k
        cur = rmul(cur, g)
    return d, log, rmul

def build_ray_A(m, H):
    d = len(m)-1
    N = (3**d - 1)//2
    d, log, rmul = build_field_log(m)
    Nmax = H//3 + 2
    A = [[0]*(Nmax+1) for _ in range(N)]
    # n < d: enumerate monic polynomials directly
    for n in range(min(d, Nmax+1)):
        for f in monic_polys(n):
            r = pmod(f, m)
            if len(r) == 1 and r[0] == 0:
                continue
            rr = tuple(ptrim(r) + [0]*d)[:d]
            k = log[rr] % N
            A[k][n] += 1
    # n >= d: every nonzero residue occurs 3^(n-d) times; each quotient class
    # has 2 residues (r and -r), so each class gets 2*3^(n-d) monic polynomials
    for n in range(d, Nmax+1):
        per = 2 * (3**(n-d))
        for k in range(N):
            A[k][n] = per
    return N, A

def ray_analysis(label, m, H=30, Hdirect=18):
    print("\n[2] RAY CLASS TWIST: %s  (F3[t], m=%s)" % (label, m))
    d = len(m)-1
    N, A = build_ray_A(m, H)
    zeta_m = [sum(A[k][n] for k in range(N)) for n in range(H//3+2)]
    # check zeta_{A,m} = (1-x^d)/(1-3x)
    expected = []
    for n in range(len(zeta_m)):
        val = 3**n - (3**(n-d) if n >= d else 0)
        expected.append(val)
    assert zeta_m == expected
    print("    Cl_m = C_%d, |Cl_m|=%d; sum_k zeta_k = (1-x^%d)/(1-3x) verified."
          % (N, N, d))
    G = Cyc(N)
    Q, P = compute_QP(A, G, H)
    chars = cyclotomic_chars(N)
    hatQ = dft(Q, chars); hatP = dft(P, chars)
    maxln = d-1
    Lc = L_coeffs_from_A(A, chars, maxln)   # small rows for printing/recovery
    # full rows for convolution verification: trivial char has rational zeta,
    # nontrivial characters have polynomial degree <= d-1
    Lc_full = []
    for chi in range(N):
        if chi == 0:
            Lc_full.append([sum(A[k][n] for k in range(N))
                             for n in range(H//4+1)])
        else:
            row = [0]*(H//4+1)
            for n in range(maxln+1):
                row[n] = Lc[chi][n]
            # verify vanishing beyond degree d-1 (not just truncate)
            for n in range(maxln+1, H//4+1):
                row[n] = sum(chars[chi][k]*A[k][n] for k in range(N))
            Lc_full.append(row)
    ok, worst = verify_convolution(hatQ, hatP, Lc_full, H)
    print("    hatQ_m(chi)=L_{A,m}(x^4,chi) hatP_m(chi) for all %d chars through x^%d:"
          % (N, H), "OK" if ok else "FAIL", "(max err %.2e)" % worst)
    if N <= 5:
        for chi in range(N):
            print("      L(x,chi_%d) coeffs b_0..b_%d: %s" %
                  (chi, maxln, [round(x.real if abs(x.imag) < 1e-8 else x, 4)
                                for x in Lc[chi]]))
    else:
        # show distinct recovered nontrivial L-polynomials
        uniq = {}
        for chi in range(1, N):
            key = tuple(round(x.real, 5) if abs(x.imag) < 1e-7 else
                        (round(x.real, 5), round(x.imag, 5)) for x in Lc[chi])
            uniq.setdefault(key, []).append(chi)
        print("      %d nontrivial chars give %d distinct L-polynomials:" %
              (N-1, len(uniq)))
        for key, chis in list(uniq.items())[:6]:
            print("        L coeffs %s  (characters %s%s)" %
                  (key, chis[:5], "..." if len(chis) > 5 else ""))
    # twisted inverse on a few nontrivial characters and trivial
    recovered_ok = True
    def fmt_num(z):
        if isinstance(z, complex):
            if abs(z.imag) < 1e-5:
                z = z.real
            else:
                return (round(z.real, 5), round(z.imag, 5))
        return round(float(z), 5)
    shown = 0
    for chi in [0] + list(range(1, min(N, 5))):
        lead, rec = recover_L_from_ratio(hatQ, hatP, Lc, chi, H)
        exp = Lc[chi]
        gotc = [complex(x) for x in rec]
        expc = [complex(x) for x in exp]
        good = (len(gotc) >= len(expc) and
                all(abs(gotc[i]-expc[i]) < 1e-4 for i in range(len(expc))))
        if not good:
            recovered_ok = False
        if chi == 0 or shown < 2:
            print("    inverse chi=%d: leading height %d, rec %s"
                  % (chi, lead, [fmt_num(x) for x in rec]))
            if chi != 0:
                shown += 1
    print("    twisted inverse recovered L(x,chi) from hatQ/hatP [%s]"
          % ("OK" if recovered_ok else "FAIL"))
    # direct element pair enumeration for functions f == 1 mod m
    def ray_funcs(deg):
        # f = 1 + m*h; exact degree deg; include deg 0 -> {1}
        if deg == 0:
            return [[1]]
        e = deg - d
        if e < 0:
            return []
        out = []
        for cs in itertools.product(range(3), repeat=e+1):
            if cs[-1] == 0:
                continue
            h = list(cs)
            f = padd([1], pmul(m, h))
            if len(f)-1 == deg:
                out.append(f)
        return out
    maxdeg = max(0, (Hdirect)//3)
    F = {n: ray_funcs(n) for n in range(maxdeg+1)}
    all_d = Counter(); prim_d = Counter()
    for a in range(1, maxdeg+1):
        if not F[a]:
            continue
        for b in range(0, a):
            hh = 3*a+b
            if hh > Hdirect:
                continue
            if not F[b]:
                continue
            for f in F[a]:
                for g in F[b]:
                    all_d[hh] += 1
                    if len(pgcd(f, g)) == 1:
                        prim_d[hh] += 1
    print("    direct f==1 mod m: element counts deg 0..%d: %s"
          % (maxdeg, [len(F[n]) for n in range(maxdeg+1)]))
    print("    direct all pairs h<=%d: %s" % (Hdirect, dict(sorted(all_d.items()))))
    print("    direct prim pairs h<=%d: %s" % (Hdirect, dict(sorted(prim_d.items()))))
    ok_d = all(all_d.get(hh, 0) == Q[0][hh] for hh in range(Hdirect+1)) and \
           all(prim_d.get(hh, 0) == P[0][hh] for hh in range(Hdirect+1))
    print("    direct ray-conductor pairs match analytic ray Q_0/P_0 [%s]" %
          ("OK" if ok_d else "FAIL"))
    return N, A, Q, P, Lc

# degree 2 irreducible t^2+1
m2 = [1, 0, 1]     # t^2+1
ray_analysis("degree-2 modulus", m2, H=30, Hdirect=14)
# degree 3 irreducible t^3+2t+1
m3 = [1, 2, 0, 1]  # t^3+2t+1
ray_analysis("degree-3 modulus (13 ray characters)", m3, H=30, Hdirect=18)

# ---------------------------------------------------------------------------
# [3] Summary table / sanity: genus-1 blindness and general data
# ---------------------------------------------------------------------------
print("\n[3] Summary checks")
print("    General theorem: Q_k(x)=sum_l zeta_l(x^4)P_{k-l}(x);")
print("      hatQ(chi;x)=L_A(x^4,chi)hatP(chi;x);")
print("      P_0=(1/h) sum_chi hatQ(chi)/L_A(x^4,chi).")
print("    Genus 1 blindness: L_A(x,chi)=1-x for every nontrivial chi;")
print("      P_0 depends only on (q,h), not on Cl=C4 vs C2xC2.")
print("    New cyclic C3 genus-2 curve: full convolution and character inversion")
print("      verified, including direct coordinate-ring primitive counts through h=14.")
print("    Ray-class twists: convolution/inversion verified for C4 and C13 ray")
print("      groups over F3[t], with exact direct primitive counts; ray L-functions")
print("      recovered by twisted division.")
print("="*78)
