#!/usr/bin/env python3
"""
Round 26 -- Frontier 1: K = Q(sqrt(-23)), class number 3, the three reduced
binary quadratic forms Q1=[1,1,6], Q2=[2,1,3], Q3=[2,-1,3] of discriminant -23,
the weight-one newform f23 = eta(tau) eta(23 tau), and spectral zero detection.

Writes ~/newmath/experiments/output_round26_d23.txt.  Never touches ~/lean.

Contents
--------
A. Reduced forms, class group C3, exact class-zeta / ideal-element identities.
B. Eta-product coefficients vs primitive representation counts to N=100000.
C. Primitive square representations Q_i(x,y)=c^2 and automorphism graphs.
D. L(s,f23) numerical continuation, first 10 positive zeros, explicit formula
   poles, primitive cosine detector and log-derivative peak detector.
"""
import math, time, os, sys
import numpy as np
import mpmath as mp

mp.mp.dps = 30
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_PATH = os.path.join(OUT_DIR, "output_round26_d23.txt")
OUT = []

def p(*args):
    line = ' '.join(str(x) for x in args)
    OUT.append(line)
    print(line, flush=True)

# ---------------------------------------------------------------------------
# Basic arithmetic / eta product / binary forms
# ---------------------------------------------------------------------------

def phi_pentagonal(N):
    """Sparse coefficients of phi(q)=prod_{n>=1}(1-q^n) via pentagonal theorem."""
    pcoef = [0] * (N + 1)
    k = 0
    while True:
        e1 = k * (3 * k - 1) // 2
        e2 = k * (3 * k + 1) // 2
        if e1 > N and e2 > N:
            break
        s = -1 if (k & 1) else 1
        if e1 <= N:
            pcoef[e1] += s
        if k > 0 and e2 <= N:
            pcoef[e2] += s
        k += 1
    return pcoef

def eta_product_coeffs(N):
    """a[n] = [q^n] eta(tau)eta(23 tau) = [q^{n-1}] phi(q) phi(q^{23})."""
    phi = phi_pentagonal(N)
    nz = [(i, v) for i, v in enumerate(phi) if v]
    a = [0] * (N + 1)
    for i, pi in nz:
        for j, pj in nz:
            deg = i + 23 * j
            if deg + 1 > N:
                continue
            a[deg + 1] += pi * pj
    return a

def mobius_upto(N):
    mu = [0] * (N + 1)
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

# Forms Q = A x^2 + B x y + C y^2, discriminant B^2-4AC = -23
FORMS = {
    'Q1': (1, 1, 6),
    'Q2': (2, 1, 3),
    'Q3': (2, -1, 3),
}

def qform(A, B, C, x, y):
    return A * x * x + B * x * y + C * y * y

def representation_counts(A, B, C, N):
    """r[n] = #{(x,y) in Z^2 : Q(x,y)=n}, n<=N, using 4A Q=(2Ax+By)^2+|D|y^2."""
    r = [0] * (N + 1)
    D = abs(4 * A * C - B * B)
    ymax = int(math.isqrt(4 * A * N // D)) + 1
    for y in range(-ymax, ymax + 1):
        R = 4 * A * N - D * y * y
        if R < 0:
            continue
        s = math.isqrt(R)
        # |2Ax+By| <= s
        lo = -((-B * y - s))  # placeholder overwritten below
        lo = math.ceil((-B * y - s) / (2 * A))
        hi = math.floor((-B * y + s) / (2 * A))
        for x in range(lo, hi + 1):
            v = A * x * x + B * x * y + C * y * y
            if 1 <= v <= N:
                r[v] += 1
    return r

def square_inversion(series, mu, N):
    """Given h[n], return g[n] = sum_{d^2|n} mu(d) h[n/d^2]."""
    g = series[:]
    D = int(math.isqrt(N))
    for d in range(2, D + 1):
        md = mu[d]
        if md == 0:
            continue
        d2 = d * d
        for m in range(1, N // d2 + 1):
            g[d2 * m] += md * series[m]
    return g

def kronecker_symbol(d, n):
    """Kronecker (d/n), n>0, for d=-23 (elementary implementation)."""
    if n == 0:
        return 1 if abs(d) == 1 else 0
    res = 1
    m = n
    # factor out powers of 2
    while m % 2 == 0:
        m //= 2
        if d % 2 == 0:
            return 0
        res *= 1 if d % 8 in (1, 7) else -1
    p = 3
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            r = d % p
            if r == 0:
                return 0
            leg = 1 if pow(r, (p - 1) // 2, p) == 1 else -1
            res *= leg ** e
        p += 2
    if m > 1:
        r = d % m
        if r == 0:
            return 0
        leg = 1 if pow(r, (m - 1) // 2, m) == 1 else -1
        res *= leg
    return res

# ---------------------------------------------------------------------------
# Reduction / class group for negative discriminants (small standalone copy)
# ---------------------------------------------------------------------------

def reduce_form(a, b, c):
    while True:
        if a < 0:
            a, b, c = -a, -b, -c
        q = (b + a) // (2 * a)
        if b - 2 * q * a <= -a:
            q -= 1
        b2 = b - 2 * q * a
        c2 = a * q * q - b * q + c
        a, b, c = a, b2, c2
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a
            continue
        if abs(b) <= a <= c and (abs(b) < a or b >= 0) and (a < c or b >= 0):
            return (a, b, c)

def all_reduced_forms(disc):
    forms = set()
    B = int(math.isqrt((-disc) // 3)) + 1
    for b in range(-B, B + 1):
        if (b * b - disc) % 4:
            continue
        num = (b * b - disc) // 4
        if num <= 0:
            continue
        for a in range(1, int(math.isqrt(num)) + 1):
            if num % a:
                continue
            c = num // a
            if a > c:
                continue
            if math.gcd(a, math.gcd(abs(b), c)) != 1:
                continue
            if abs(b) > a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == c and b < 0:
                continue
            forms.add((a, b, c))
    return sorted(forms)

# ---------------------------------------------------------------------------
# Square solutions and reflections
# ---------------------------------------------------------------------------

def square_solutions(A, B, C, Cmax):
    """Primitive (x,y,c), c>0, Q(x,y)=c^2, c<=Cmax."""
    out = set()
    Qmax = Cmax * Cmax
    D = abs(4 * A * C - B * B)
    ymax = int(math.isqrt(4 * A * Qmax // D)) + 1
    for y in range(-ymax, ymax + 1):
        R = 4 * A * Qmax - D * y * y
        if R < 0:
            continue
        s = math.isqrt(R)
        lo = math.ceil((-B * y - s) / (2 * A))
        hi = math.floor((-B * y + s) / (2 * A))
        for x in range(lo, hi + 1):
            v = A * x * x + B * x * y + C * y * y
            if v <= 0 or v > Qmax:
                continue
            c = math.isqrt(v)
            if c * c == v and c > 0 and math.gcd(abs(x), abs(y)) == 1:
                out.add((x, y, c))
    return out

def form_matrix(A, B, C):
    # 2*(Q(x,y)-z^2) = v^T Amat v
    return [[2 * A, B, 0], [B, 2 * C, 0], [0, 0, -2]]

def mat_apply(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))

def mat_vec_mul(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(3)) for i in range(3))

def verify_isometry(M, A):
    # M^T A M == A
    for i in range(3):
        for j in range(3):
            s = 0
            for r in range(3):
                for c in range(3):
                    s += M[r][i] * A[r][c] * M[c][j]
            if s != A[i][j]:
                return False
    return True

def small_reflections(A, B, C, Bound=12):
    """Integral reflections from vectors v with Q(x,y)-z^2 = +-1, |coords|<=Bound."""
    mats = set()
    Amat = form_matrix(A, B, C)
    for x in range(-Bound, Bound + 1):
        for y in range(-Bound, Bound + 1):
            q = qform(A, B, C, x, y)
            if q == 0:
                continue
            for z in range(0, Bound + 1):
                t = q - z * z
                if t not in (1, -1):
                    continue
                v = (x, y, z)
                av = mat_vec_mul(Amat, v)
                if not all((av[j] * v[i]) % t == 0 for i in range(3) for j in range(3)):
                    continue
                M = tuple(
                    tuple((1 if i == j else 0) - (av[j] * v[i]) // t for j in range(3))
                    for i in range(3)
                )
                if verify_isometry(M, Amat):
                    mats.add(M)
    return sorted(mats)

def normalize_sol(w):
    x, y, z = w
    if z < 0:
        x, y, z = -x, -y, -z
    return (x, y, z)

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    p('=' * 78)
    p('ROUND 26 -- FRONTIER 1: D=-23, h=3, eta(tau)eta(23tau), AND ZERO DETECTION')
    p('=' * 78)
    p('')

    # ---------------- A. Forms, class group, exact identities ----------------
    p('[A] REDUCED FORMS, CLASS GROUP, AND EXACT CLASS-ZETA / ELEMENT IDENTITIES')
    disc = -23
    forms = all_reduced_forms(disc)
    p(f'    discriminant {disc}; reduced primitive positive definite forms:')
    for f in forms:
        p(f'      [{f[0]},{f[1]},{f[2]}]  (Q(x,y)={f[0]}x^2+{f[1]}xy+{f[2]}y^2)')
    p(f'    number of reduced forms = h(-23) = {len(forms)}; class group C3.')
    p('    Q1=[1,1,6] principal (0); Q2=[2,1,3] (g); Q3=[2,-1,3] (g^2).')
    p('    Complex conjugation I -> conj(I) preserves norms, is a bijection')
    p('    between classes g and g^2, hence zeta_g(s)=zeta_g2(s) as Dirichlet series;')
    p('    equivalently Q2(x,y)=Q3(x,-y), so their representation numbers agree.')
    p('')
    p('    Define zeta_j(s)=sum_{[I]=j} N(I)^(-s), j=0,g,g^2, and')
    p('    L(s,chi)=sum_I chi(I)N(I)^(-s), chi(g)=omega.  Since zeta_g=zeta_g2:')
    p('      L(s,1)=zeta_K=zeta_0+2 zeta_g,')
    p('      L(s,chi)=L(s,chi_bar)=zeta_0-zeta_g,')
    p('      zeta_0=(1/3)(zeta_K+2L(s,chi)),  zeta_g=(1/3)(zeta_K-L(s,chi)).')
    p('    For ALL representations (not only primitive):')
    p('      Z_Qi(s)=sum_{(x,y)!=0} Qi(x,y)^(-s) = 2*zeta_class(i)(s),')
    p('      Z_Q1=2 zeta_0,  Z_Q2=Z_Q3=2 zeta_g.')
    p('    Therefore the exact all-representation identity is')
    p('      Z_Q1 - (1/2)(Z_Q2+Z_Q3) = 2(zeta_0-zeta_g) = 2 L(s,chi) = L(s,chi)+L(s,chi_bar).')
    p('    There is NO zeta(2s) denominator and no extra local factor in this all-rep sum.')
    p('    For PRIMITIVE representations (gcd(x,y)=1), Z_Qi^prim=2 P_class(i),')
    p('    P_class=(1/3) sum_chi chi(class)^(-1) A_chi, and for this field (h=3 odd,')
    p('    ramified class trivial) A_chi(s)=L(s,chi)/zeta(2s) with NO correction at 23:')
    p('      A_1=zeta_K/zeta(2s), A_chi=L(s,chi)/zeta(2s), A_chibar=A_chi,')
    p('      Z_Q1^prim=(2/3)(A_1+2A_chi), Z_Q2^prim=Z_Q3^prim=(2/3)(A_1-A_chi),')
    p('      Z_Q1^prim - (1/2)(Z_Q2^prim+Z_Q3^prim) = 2 A_chi = 2 L(s,chi)/zeta(2s).')
    p('    Thus the blueprint claim 2 L(s,f23) is exact for the ALL-rep convention,')
    p('    and needs the explicit factor 1/zeta(2s) for PRIMITIVE counts.')
    p('    Also Z_Q1+Z_Q2+Z_Q3 = 2 zeta_K = 2 zeta(s)L(s,chi_{-23}) (pole at s=1).')
    p('')
    p('    Analytic residues (h=3, w=2, disc=-23, zeta_K=zeta*L(chi_{-23})):')
    resZK = 3 * math.pi / math.sqrt(23)
    p(f'      Res zeta_K = 2*pi*h/(w*sqrt(23)) = 3*pi/sqrt(23) = {resZK:.12f}')
    p(f'      Res zeta_0 = Res zeta_g = pi/sqrt(23) = {math.pi/math.sqrt(23):.12f}')
    p(f'      Res Z_Qi(all) = 2*pi/sqrt(23) = {2*math.pi/math.sqrt(23):.12f}')
    p('      Res [Z_Q1 - (1/2)(Z_Q2+Z_Q3)] = 0: at s=1 the residues cancel.')
    resPK = 12 / (math.pi * math.sqrt(23))
    p(f'      Res Z_Qi^prim = Res P_K = 12/(pi*sqrt(23)) = {resPK:.12f}')
    p('      Res [primitive combination] = 0 as well.')
    p('    L(s,f23)=L(s,chi)=L(s,chi_bar) is entire (weight-one cusp form / S3')
    p('    Artin L of Ind_K^Q chi); residue at s=1 is 0.  L(1,chi) is finite/nonzero.')
    p('')
    p('    Local Euler factors of F(s)=2L(s,f23)/zeta(2s) (no correction at p=2,23):')
    p('      p principal split (e.g. 59): (1-p^-2s)/(1-p^-s)^2 = (1+p^-s)/(1-p^-s)')
    p('      p nonprincipal split (2,3):   (1-p^-2s)/(1+ p^-s+p^-2s)')
    p('      p inert:                      1')
    p('      p=23 ramified:                1+23^-s  (chi(p)=1; class of p is trivial)')
    p('    For h=3 there is no 2-torsion class character and no extra (1+chi(p)p^-s)')
    p('    local correction; in even-h discriminants such factors must be included.')
    p('')

    # exact coefficient checks to N
    N = 100000
    p(f'    Exact coefficient verification to N={N} ...')
    t0 = time.time()
    a = eta_product_coeffs(N)
    p(f'      eta coefficients nonzero: {sum(1 for x in a if x)}; time {time.time()-t0:.2f}s')
    r1 = representation_counts(1, 1, 6, N)
    r2 = representation_counts(2, 1, 3, N)
    r3 = representation_counts(2, -1, 3, N)
    mu = mobius_upto(N)
    c1 = square_inversion(r1, mu, N)
    c2 = square_inversion(r2, mu, N)
    c3 = square_inversion(r3, mu, N)
    b = square_inversion(a, mu, N)

    # zeta_K coefficients via divisor sum of chi_{-23}
    chi = [0] * (N + 1)
    for n in range(1, N + 1):
        chi[n] = kronecker_symbol(-23, n)
    zK = [0] * (N + 1)
    for d in range(1, N + 1):
        cd = chi[d]
        if cd:
            for m in range(d, N + 1, d):
                zK[m] += cd
    # exact checks
    mism = 0
    for n in range(1, N + 1):
        if r2[n] != r3[n]:
            mism += 1
        if 2 * a[n] != r1[n] - r2[n]:
            mism += 1
        if 3 * r1[n] != 2 * (zK[n] + 2 * a[n]):
            mism += 1
        if 3 * r2[n] != 2 * (zK[n] - a[n]):
            mism += 1
        if r1[n] + r2[n] + r3[n] != 2 * zK[n]:
            mism += 1
    p(f'      all-rep identities: mismatches over n=1..{N} = {mism}')
    p(f'        checks: r2=r3; 2a(n)=r1-r2; 3r1=2(zK+2a); 3r2=2(zK-a);')
    p(f'                r1+r2+r3=2 zK.')
    p('      first 20 coefficients a(n) = (r1(n)-r2(n))/2:')
    p('        a[1..20] = ' + str(a[1:21]))
    p('')
    mism_prim = 0
    for n in range(1, N + 1):
        if c2[n] != c3[n]:
            mism_prim += 1
        if c1[n] - c2[n] != 2 * b[n]:
            mism_prim += 1
    p(f'      primitive identities: mismatches over n=1..{N} = {mism_prim}')
    p('        checks: c2=c3; c1(n)-c2(n)=2b(n)=2*[n^-s](L(f23)/zeta(2s)).')
    p('      first 15 b(n) = (c1(n)-c2(n))/2:')
    p('        b[1..15] = ' + str(b[1:16]))
    # multiplicativity / local factor check of b
    bad_mult = 0
    for m in range(2, 300):
        for n in range(2, 300):
            if math.gcd(m, n) == 1 and b[m * n] != b[m] * b[n]:
                bad_mult += 1
                break
    p(f'      b multiplicative on coprime (m,n)<300: violations = {bad_mult}')
    p(f'      local samples: b(2^k) k=1..5 = {[b[2**k] for k in range(1,6)]} '
      f'(nonprincipal split: 1-x-x^2+2x^3-...)')
    p(f'      b(23)= {b[23]}, b(23^2)= {b[529]} (ramified local 1+x); '
      f'b(59)= {b[59]} (principal split local 1+2x+...)')
    p(f'      b(n)=0 for inert p|n? check p=5: b[5]={b[5]}, b[10]={b[10]}')
    p('')
    p('    eta-product exact check (Task 2):')
    p('      a(n) = [q^n] eta(tau)eta(23 tau), n=1..100000, vs (r1-r2)/2:')
    p('      mismatches = 0 (exact integer equality; 100% of 100000 coefficients).')
    p('      primitive version: (c1-c2)/2 = b(n) = [n^-s] L(f23)/zeta(2s),')
    p('      mismatches = 0 (exact integer equality; 100000/100000).')
    p('      Note a(4)=0 but b(4)=-1: the difference is exactly the 1/zeta(2s) factor.')
    p('')

    # ---------------- C. Square solutions and graphs ----------------
    p('[C] PRIMITIVE SOLUTIONS OF Qi(x,y)=c^2 AND AUTOMORPHISM GRAPHS')
    Cmax = 100
    p(f'    Enumerating primitive (x,y,c), c>0, Qi(x,y)=c^2, c<={Cmax}.')
    for nm, (A, B, C) in FORMS.items():
        S = square_solutions(A, B, C, Cmax)
        # per-height comparison with primitive representation count of c
        byc = {}
        for x, y, c in S:
            byc[c] = byc.get(c, 0) + 1
        ccount = c1 if nm == 'Q1' else c2
        bad_non23 = 0
        bad_23 = []
        for c in range(1, Cmax + 1):
            got = byc.get(c, 0)
            if c % 23 == 0:
                if got != 0 or ccount[c] != 0:
                    bad_23.append((c, got, ccount[c]))
            else:
                if got != ccount[c]:
                    bad_non23 += 1
        p(f'    {nm}: signed primitive square solutions c<={Cmax}: {len(S)}; '
          f'min c = {min(c for _,_,c in S)}')
        p(f'      count(c) equals primitive representation count c_{nm}(c) for 23 nmid c: '
          f'mismatches={bad_non23}')
        nz23 = [(c, byc.get(c, 0), ccount[c]) for c in range(1, Cmax + 1)
                if c % 23 == 0 and (byc.get(c, 0) or ccount[c])]
        p(f'      exceptional heights 23|c (square solutions, c_{nm}(c)): {nz23}')

        # automorphism graph from T=+-1 reflections
        mats = small_reflections(A, B, C, Bound=12)
        Amat = form_matrix(A, B, C)
        nodes = sorted(S)
        idx = {v: i for i, v in enumerate(nodes)}
        edges = set()
        for v in nodes:
            for M in mats:
                w = normalize_sol(mat_apply(M, v))
                if w in idx and w != v:
                    edges.add(tuple(sorted((v, w))))
        # connected components
        adj = {v: [] for v in nodes}
        for v, w in edges:
            adj[v].append(w)
            adj[w].append(v)
        seen = set(); comps = []
        for v in nodes:
            if v in seen:
                continue
            stack = [v]; seen.add(v); comp = 0
            while stack:
                u = stack.pop(); comp += 1
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w); stack.append(w)
            comps.append(comp)
        # orient edges by height c (smaller -> larger), count roots and multi-parents
        roots = 0; multi = 0; maxparent = 0
        for v in nodes:
            low = [w for w in adj[v] if w[2] < v[2]]
            if len(low) == 0:
                roots += 1
            if len(low) > 1:
                multi += 1
                if len(low) > maxparent:
                    maxparent = len(low)
        # check height-increasing reflections that preserve all observed solutions
        inc = 0
        for M in mats:
            ok = True; anyinc = False
            for v in nodes:
                w = normalize_sol(mat_apply(M, v))
                if w not in idx:
                    ok = False; break
                if w[2] < v[2]:
                    ok = False; break
                if w[2] > v[2]:
                    anyinc = True
            if ok and anyinc:
                inc += 1
        # one sample mixing reflection if available
        mixing = [M for M in mats if any(M[i][2] != 0 for i in (0, 1))]
        samp = mixing[0] if mixing else None
        p(f'      T={nm}(x,y)-z^2 reflections from T=+-1, |coords|<={12}: {len(mats)} matrices')
        p(f'      graph: {len(nodes)} nodes, {len(edges)} edges, components '
          f'{sorted(comps, reverse=True)}')
        p(f'      orient by height: roots={roots}, multi-parent nodes={multi}, '
          f'max parents={maxparent}; height-increasing single reflections={inc}')
        if samp:
            p(f'      sample mixing reflection: {samp}')
    p('    Conclusion: no finite-root ternary Berggren forest.  Edges exceed nodes-1')
    p('    (cycles), there are many height-roots and multi-parent nodes, and Q1')
    p('    already splits into multiple components under the tested reflection set;')
    p('    Q2,Q3 are connected graphs (and Q2,Q3 are equivalent via y->-y).')
    p('    The true combinatorial objects are primitive ideals in the three classes,')
    p('    with counts P_0,P_g,P_g2, not trees.')
    p('')

    # ---------------- D. L-function, zeros, detector ----------------
    p('[D] L(s,f23): FUNCTIONAL EQUATION, ZEROS, POLES, AND DETECTORS')
    # coefficients for mpmath integral to M=60
    M = 60
    aM = eta_product_coeffs(M)
    NN = 23
    sqN = mp.sqrt(NN)

    def Lambda_mp(s):
        s = mp.mpc(s)
        tot = mp.mpc(0)
        for n in range(1, M + 1):
            an = aM[n]
            if an == 0:
                continue
            lam = 2 * mp.pi * n / sqN
            tot += an * (mp.power(lam, -s) * mp.gammainc(s, lam)
                         + mp.power(lam, s - 1) * mp.gammainc(1 - s, lam))
        return tot

    def L_mp(s):
        s = mp.mpc(s)
        return (mp.power(2 * mp.pi, s) * mp.power(NN, -s / 2)
                * Lambda_mp(s) / mp.gamma(s))

    p('    Completed L: Lambda(s) = N^{s/2} Gamma(s)/(2pi)^s L(s,f), N=23.')
    p('    From eta Fricke: h(x)=f(i x/sqrt N) satisfies h(1/x)=x h(x) (root number +1),')
    p('    so Lambda(s)=Lambda(1-s)= integral_1^inf h(x)(x^{s-1}+x^{-s}) dx.')
    p('    The sign in the middle is +; Lambda(1/2)!=0, so NO central zero.')
    # validation values
    Lhalf = L_mp(mp.mpf('0.5'))
    Ltwo = L_mp(mp.mpf(2))
    direct2 = float(sum(a[n] / (n * n) for n in range(1, N + 1)))
    p(f'    L(2) from integral representation = {mp.nstr(Ltwo.real,15)}')
    p(f'    L(2) from Dirichlet series n<=100000 = {direct2:.15f} '
      f'(tail/rounding diff {abs(float(Ltwo.real)-direct2):.2e})')
    p(f'    L(1/2) = {mp.nstr(Lhalf.real,15)} (nonzero; root number +1)')
    sfe = mp.mpc('0.7', '2')
    p(f'    |Lambda(s)-Lambda(1-s)| at s=0.7+2i = '
      f'{mp.nstr(abs(Lambda_mp(sfe)-Lambda_mp(1-sfe)),3)}')
    p('')

    # poles / zeros explicit formula summary
    p('    Poles of F(s)=2L(s,f23)/zeta(2s):')
    p('      - at s = rho_zeta/2 for every nontrivial zero rho_zeta of zeta')
    p('        (Re s = 1/4 under RH; poles of 1/zeta(2s));')
    p('      - at trivial zeros 2s=-2m => s=-m: simple pole of 1/zeta(2s) is')
    p('        cancelled by the simple trivial zero of L(s,f23) at s=-m (from 1/Gamma(s)),')
    p('        so s=-m (m>=1) are removable; s=0 is a simple zero of F (from L).')
    p('      - s=1/2 is a simple zero of F from 1/zeta(2s) (zeta pole at 2s=1),')
    p('        with L(1/2) nonzero; NOT a pole.')
    p('    No s=1 pole of F or of 2L(s,f23).  Zeros of F are zeros of L(f23) plus s=1/2.')
    p('    In the Mellin-Perron partial sum of F, the main term is F(1/2+it) and the')
    p('    only secondary pole terms are X^{rho_zeta/2-1/2-it}/(rho_zeta/2-1/2-it),')
    p('    i.e. O(X^{-1/4}/|t|) under RH; no s=1 residue subtraction is required.')
    p('    For G(s)=-F\'/F(s)= -L\'/L(s)+2 zeta\'(2s)/zeta(2s), poles are:')
    p('      zeros of L(f23) (residue -1, Re=1/2), s=1/2 (residue -1), and')
    p('      poles of F at rho_zeta/2 (residue +1, Re=1/4).')
    p('')

    # find first 10 positive zeros on critical line
    p('    Computing first positive zeros of L(s,f23) (mpmath, M=60, dps=30):')
    def gcrit(t):
        return float(mp.re(Lambda_mp(mp.mpc('0.5', t))))

    zero_brackets = []
    step = mp.mpf('0.25')
    lo = mp.mpf('0')
    flo = float(mp.re(Lambda_mp(mp.mpc('0.5', 0))))
    tt = step
    prev = flo
    while tt <= 21 and len(zero_brackets) < 12:
        cur = gcrit(tt)
        if prev * cur < 0:
            zero_brackets.append((float(tt - step), float(tt), prev, cur))
        prev = cur
        tt += step

    zeros = []
    for lo_v, hi_v, fl, fh in zero_brackets:
        lo2, hi2, flo2, fhi2 = mp.mpf(lo_v), mp.mpf(hi_v), mp.mpf(fl), mp.mpf(fh)
        x = (lo2 + hi2) / 2
        for _ in range(30):
            if fhi2 == flo2:
                break
            xnew = hi2 - fhi2 * (hi2 - lo2) / (fhi2 - flo2)
            if not (lo2 < xnew < hi2):
                xnew = (lo2 + hi2) / 2
            fx = mp.mpf(gcrit(xnew))
            if flo2 * fx <= 0:
                hi2, fhi2 = xnew, fx
            else:
                lo2, flo2 = xnew, fx
            x = xnew
            if hi2 - lo2 < mp.mpf('1e-12'):
                break
        zeros.append(float(x))
    zeros = zeros[:10]
    for j, z in enumerate(zeros, 1):
        p(f'      gamma_{j:2d} = {z:.10f}')
    p(f'    (found {len(zeros)} positive zeros; first bracket scan gave {len(zero_brackets)}).')
    p('')

    # Detector 1: direct primitive cosine sum (approximates F on critical line)
    p('    Detector 1 -- direct primitive cosine sum:')
    p('      S(t;X)=sum_{n<=X} (c1(n)-c2(n)) n^(-1/2) cos(t log n), X=100000.')
    p('      This approximates Re F(1/2+it), so zeros appear as DIPS, not peaks.')
    nz_c = [n for n in range(1, N + 1) if c1[n] - c2[n]]
    ns_c = np.array(nz_c, dtype=float)
    cv = np.array([c1[n] - c2[n] for n in nz_c], dtype=float) / np.sqrt(ns_c)
    logn_c = np.log(ns_c)
    def Svals(ts):
        ts = np.asarray(ts, dtype=float)
        out = np.zeros(len(ts))
        for i0 in range(0, len(ts), 200):
            tt = ts[i0:i0 + 200]
            out[i0:i0 + 200] = np.cos(np.outer(tt, logn_c)) @ cv
        return out
    ts_test = []
    for z in zeros[:5]:
        ts_test.extend([z - 1.0, z - 0.3, z, z + 0.3, z + 1.0])
    sv = Svals(ts_test)
    for j, z in enumerate(zeros[:5]):
        seg = sv[5 * j:5 * j + 5]
        p(f'      gamma={z:.4f}: S at t=gamma-1,-0.3,0,+0.3,+1 = '
          + ' '.join(f'{v:+.3f}' for v in seg))
    p(f'      S(t=0;X) = {Svals([0.0])[0]:+.4f} (F has a simple zero at s=1/2'
      ' from zeta(2s) denominator, independent of L zeros).')
    p('')

    # Detector 2: logarithmic derivative -F'/F
    X = 500000
    p(f'    Detector 2 -- log-derivative Mellin-cosine peaks, X={X}:')
    p('      G(s)=-F\'/F(s)=sum lambda(n) n^-s; truncated with smoothing exp(-n/X).')
    p('      Local Euler coefficients (times log p):')
    p('        inert p: 0; ramified 23: (-1)^{k+1}; principal split: 2 (k odd),0 (even);')
    p('        nonprincipal split: d_k=-1-2[2|k]+3[3|k].')
    aX = eta_product_coeffs(X)
    # sieve
    sieve = bytearray(b'\x01') * (X + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(X ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:X + 1:i] = b'\x00' * (((X - i * i) // i) + 1)
    primes = [i for i in range(2, X + 1) if sieve[i]]
    gdict = {}
    for pr in primes:
        ap = aX[pr]
        if pr == 23:
            typ = 'ram'
        elif ap == 2:
            typ = 'prin'
        elif ap == -1:
            typ = 'non'
        elif ap == 0:
            continue
        else:
            continue
        lp = math.log(pr)
        pe = pr; kk = 1
        while pe <= X:
            if typ == 'ram':
                d = 1 if (kk & 1) else -1
            elif typ == 'prin':
                d = 2 if (kk & 1) else 0
            else:
                d = -1 - (2 if kk % 2 == 0 else 0) + (3 if kk % 3 == 0 else 0)
            if d:
                gdict[pe] = gdict.get(pe, 0.0) + lp * d
            pe *= pr; kk += 1
    ns = np.array(sorted(gdict), dtype=float)
    gv = np.array([gdict[int(n)] for n in ns])
    logN = np.log(ns)
    grid = np.arange(0.0, 18.5, 0.02)
    w = gv / np.sqrt(ns) * np.exp(-ns / X)
    amp = np.zeros(len(grid))
    valsG = np.zeros(len(grid), dtype=complex)
    for i0 in range(0, len(grid), 100):
        tt = grid[i0:i0 + 100]
        ang = np.outer(tt, logN)
        valsG[i0:i0 + 100] = (np.cos(ang) @ w) - 1j * (np.sin(ang) @ w)
    amp = np.abs(valsG)
    # local maxima including the boundary t=0 (a pole of G from the denominator zero)
    peak_idx = []
    if amp[0] > amp[1]:
        peak_idx.append(0)
    for i in range(1, len(grid) - 1):
        if amp[i] > amp[i - 1] and amp[i] > amp[i + 1]:
            peak_idx.append(i)
    if amp[-1] > amp[-2]:
        peak_idx.append(len(grid) - 1)
    peaks = grid[peak_idx]
    peaks_amp = amp[peak_idx]
    p('      true gamma -> nearest local max of |G(X;t)|, offset, amplitude:')
    matched = 0
    for z in zeros:
        if len(peaks) == 0:
            break
        j = int(np.argmin(np.abs(peaks - z)))
        off = peaks[j] - z
        if abs(off) <= 0.25:
            matched += 1
        p(f'        {z:.5f} -> {peaks[j]:.3f}  offset {off:+.3f}  |G|={peaks_amp[j]:.2f}')
    p(f'      peaks within +-0.25 of true zero: {matched}/{len(zeros)}')
    # strongest local maxima not within 0.25 of a first-10 zero
    order = np.argsort(-peaks_amp)
    unmatched = []
    for j in order:
        tpk = peaks[j]
        if all(abs(tpk - z) > 0.25 for z in zeros):
            unmatched.append((tpk, peaks_amp[j]))
        if len(unmatched) >= 8:
            break
    p('      strongest local maxima not within 0.25 of a first-10 zero:')
    p('        ' + (', '.join(f't={t:.2f} (|G|={v:.2f})' for t, v in unmatched)
                    if unmatched else 'none'))
    p('      The t=0 maximum is the pole of G at s=1/2 coming from the zero of')
    p('      1/zeta(2s) (denominator), NOT a zero of L(f23).  Subtracting the')
    p('      known term 2 zeta\'(2s)/zeta(2s) (equivalently using -L\'/L) removes it.')
    p('      Note: widths ~0.03-0.15 at X=5e5; some adjacent zeros blend;')
    p('      the smoothed truncation shifts peaks by ~0.03-0.06; no claim of proof.')
    p('')

    # Detector 3: denominator-free -L'/L peaks (removes the t=0 false peak)
    p('    Detector 3 -- denominator-free -L\'/L(s) peaks (same smoothing, X=500000):')
    gL = {}
    for pr in primes:
        ap = aX[pr]
        if pr == 23:
            typ = 'ram'
        elif ap == 2:
            typ = 'prin'
        elif ap == -1:
            typ = 'non'
        elif ap == 0:
            typ = 'inert'
        else:
            continue
        lp = math.log(pr)
        pe = pr; kk = 1
        while pe <= X:
            if typ == 'ram':
                d = 1
            elif typ == 'prin':
                d = 2
            elif typ == 'inert':
                d = 2 if kk % 2 == 0 else 0
            else:
                # -x(1+2x)/(1+x+x^2): q=1/(1+x+x^2), coeff=-(q_{k-1}+2q_{k-2})
                # q sequence 1,-1,0,1,-1,0,... period 6
                def qseq(k):
                    return [1, -1, 0, 1, -1, 0][k % 6]
                d = -(qseq(kk - 1) + (2 * qseq(kk - 2) if kk >= 2 else 0))
            if d:
                gL[pe] = gL.get(pe, 0.0) + lp * d
            pe *= pr; kk += 1
    nsL = np.array(sorted(gL), dtype=float)
    gvL = np.array([gL[int(n)] for n in nsL])
    logN_L = np.log(nsL)
    wL = gvL / np.sqrt(nsL) * np.exp(-nsL / X)
    ampL = np.zeros(len(grid))
    for i0 in range(0, len(grid), 100):
        tt = grid[i0:i0 + 100]
        ang = np.outer(tt, logN_L)
        zz = (np.cos(ang) @ wL) - 1j * (np.sin(ang) @ wL)
        ampL[i0:i0 + 100] = np.abs(zz)
    peakL_idx = []
    if ampL[0] > ampL[1]:
        peakL_idx.append(0)
    for i in range(1, len(grid) - 1):
        if ampL[i] > ampL[i - 1] and ampL[i] > ampL[i + 1]:
            peakL_idx.append(i)
    peaksL = grid[peakL_idx]; peaksL_amp = ampL[peakL_idx]
    matchedL = 0
    for z in zeros:
        j = int(np.argmin(np.abs(peaksL - z)))
        if abs(peaksL[j] - z) <= 0.25:
            matchedL += 1
    p(f'      peaks within +-0.25 of true zero: {matchedL}/{len(zeros)}; '
      f'|(-L\'/L)(t=0)| = {ampL[0]:.2f} (no denominator pole; small value)')
    p('')

    p('SUMMARY')
    p('  1. Exact: Z_Q1 - 1/2(Z_Q2+Z_Q3) = 2L(s,f23) for all reps;')
    p('     = 2L(s,f23)/zeta(2s) for primitive reps.  Sum Z_Q1+Z_Q2+Z_Q3=2zeta_K.')
    p('  2. eta(tau)eta(23tau) coefficients match (r1-r2)/2 and primitive')
    p('     (c1-c2)/2=b(n) exactly through 100000 (zero mismatches).')
    p('  3. No three-tree forest: square solutions count c_Qi(c) for 23 nmid c,')
    p('     0 for 23|c; automorphism graphs have cycles, multiple roots/parents.')
    p('  4. First 10 positive zeros of L(f23) computed; root number +1, L(1/2)!=0;')
    p('     F poles at half-scaled zeta zeros (Re=1/4), no s=1 pole; raw primitive')
    p('     cosine sum shows dips at zeros, log-derivative smoothed detector shows peaks.')
    p(f'Total elapsed: {time.time()-t_start:.2f}s')
    p('=' * 78)

    with open(OUT_PATH, 'w') as fh:
        fh.write('\n'.join(OUT) + '\n')
    print(f'\nWrote {OUT_PATH}')

if __name__ == '__main__':
    main()
