#!/usr/bin/env python3
"""
Round 25 -- Audit of Track 2: class-number forests and isolation of
nonprincipal L-functions for a^2 + D b^2 = c^2, with special attention to D=5.

Outputs are prefixed round25; ~/lean is never touched.
Reuses the pure-Python binary-quadratic-form / class-group routines from
pythagorean_zeta_round24_forms.py (read-only import).
"""
import math, os, sys, cmath
from collections import Counter, deque, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pythagorean_zeta_round24_forms as r24

# ---------------------------------------------------------------------------
# Dirichlet / Kronecker helpers and series builders
# ---------------------------------------------------------------------------

def is_squarefree(n):
    n = abs(n)
    if n == 0:
        return False
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True

def is_fundamental_disc(d):
    if d == 0:
        return False
    if d % 4 == 1:
        return is_squarefree(d)
    if d % 4 == 0:
        m = d // 4
        return m % 4 in (2, 3) and is_squarefree(m)
    return False

def kronecker(a, n):
    """Kronecker symbol (a/n), n>0, correct at p=2 (uses a mod 8)."""
    if n == 0:
        return 1 if abs(a) == 1 else 0
    res = 1
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if p == 2:
                if a % 2 == 0:
                    return 0
                val = 1 if a % 8 in (1, 7) else -1
            else:
                r = a % p
                if r == 0:
                    return 0
                v = pow(r, (p - 1) // 2, p)
                val = 1 if v == 1 else -1
            res *= val ** e
        p += 1 if p == 2 else 2
    if m > 1:
        p = m
        if p == 2:
            if a % 2 == 0:
                return 0
            val = 1 if a % 8 in (1, 7) else -1
        else:
            r = a % p
            if r == 0:
                return 0
            v = pow(r, (p - 1) // 2, p)
            val = 1 if v == 1 else -1
        res *= val
    return res

def primes_upto(C):
    sieve = [True] * (C + 1)
    for i in range(2, int(C ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, C + 1, i):
                sieve[j] = False
    return [p for p in range(2, C + 1) if sieve[p]]

def mul_local(coeff, p, loc, C):
    new = [0] * (C + 1)
    for n in range(1, C + 1):
        if coeff[n] == 0:
            continue
        pe = 1
        for e, c in enumerate(loc):
            if c == 0:
                continue
            if n * pe > C:
                break
            new[n * pe] += coeff[n] * c
            pe *= p
    return new

def build_A1_from_split_primes(D, C):
    """Coefficients of A_1 = sum_{split-only ideals} N(I)^-s (integral, exact)."""
    coeff = [0] * (C + 1)
    coeff[1] = 1
    for p in primes_upto(C):
        if p == 2 or D % p == 0:
            continue
        if kronecker(-4 * D, p) != 1:
            continue
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        loc = [1] + [2] * maxe
        coeff = mul_local(coeff, p, loc, C)
    return coeff

def build_A1_formula(D, C):
    """Coefficients of zeta(s)L(s,chi_{-4D}) / ((1+2^-s) prod_{p|D}(1+p^-s) zeta(2s))."""
    coeff = [0] * (C + 1)
    coeff[1] = 1
    for p in primes_upto(C):
        chi = kronecker(-4 * D, p)
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        # local of zeta*L / zeta(2s): (1-x^2)/((1-x)(1-chi*x))
        base = []
        for e in range(maxe + 1):
            # 1/((1-x)(1-chi x)) coefficients = sum_{k=0}^e chi^k
            s = 0
            for k in range(e + 1):
                s += chi ** k
            base.append(s)
        loc = []
        for e in range(maxe + 1):
            v = base[e]
            if e >= 2:
                v -= base[e - 2]
            loc.append(v)
        coeff = mul_local(coeff, p, loc, C)
    # corrections: divide by (1+2^-s) and by (1+p^-s) for each p|D
    corr = [(2, -1, -1)]
    for p in primes_upto(D):
        if p != 2 and D % p == 0:
            corr.append((p, -1, -1))
    for (p, s, exp) in corr:
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        loc = [0] * (maxe + 1)
        # (1 - s x)^-1 with s=-1 => (1+x)^-1 = sum (-x)^e
        for e in range(maxe + 1):
            loc[e] = (s ** e) if exp == -1 else ((-s) if e == 1 else (1 if e == 0 else 0))
        coeff = mul_local(coeff, p, loc, C)
    return coeff

def build_A_chi_g(D, C):
    """Nonprincipal C2 class character split-only series directly from split primes."""
    forms, idx, mult, orders, idxi = r24.class_group_order(D)
    primes = r24.split_primes_with_classes(D, C, forms, idx)
    coeff = [0] * (C + 1)
    coeff[1] = 1
    for p, gi in primes:
        eps = 1 if gi == idxi else -1
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        loc = [1] + [2 * (eps ** e) for e in range(1, maxe + 1)]
        coeff = mul_local(coeff, p, loc, C)
    return coeff

def build_Lprod_over_zeta2(d1, d2, C, corr):
    """Series of L(s,chi_d1)L(s,chi_d2)/zeta(2s) times correction factors."""
    coeff = [0] * (C + 1)
    coeff[1] = 1
    for p in primes_upto(C):
        a1 = kronecker(d1, p)
        a2 = kronecker(d2, p)
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        base = []
        for e in range(maxe + 1):
            s = 0
            for k in range(e + 1):
                s += (a1 ** k) * (a2 ** (e - k))
            base.append(s)
        loc = []
        for e in range(maxe + 1):
            v = base[e]
            if e >= 2:
                v -= base[e - 2]
            loc.append(v)
        coeff = mul_local(coeff, p, loc, C)
    for (p, s, exp) in corr:
        maxe = 0
        pp = 1
        while pp * p <= C:
            pp *= p
            maxe += 1
        loc = [0] * (maxe + 1)
        if exp == 1:
            loc[0] = 1
            if maxe >= 1:
                loc[1] = -s
        elif exp == -1:
            for e in range(maxe + 1):
                loc[e] = s ** e
        coeff = mul_local(coeff, p, loc, C)
    return coeff

# ---------------------------------------------------------------------------
# D=5 enumeration, parametrisation and graph experiments
# ---------------------------------------------------------------------------

def enumerate_abs_solutions(D, C):
    """(a,b,c) with a>=0,b>=0,c>0, gcd(a,b)=1, a^2+D b^2=c^2."""
    out = []
    for c in range(1, C + 1):
        for b in range(0, math.isqrt(c * c // D) + 1):
            rem = c * c - D * b * b
            if rem < 0:
                break
            a = math.isqrt(rem)
            if a * a == rem and math.gcd(a, b) == 1:
                out.append((a, b, c))
    return out

def principal_param(D, C):
    out = Counter()
    for m in range(0, int(math.isqrt(C)) + 1):
        for n in range(0, int(math.isqrt(C // D)) + 1):
            c = m * m + D * n * n
            if c == 0 or c > C:
                continue
            if math.gcd(m, n) != 1 or math.gcd(m, D) != 1:
                continue
            if D % 2 == 1 and (m + n) % 2 == 0:
                continue
            if D % 2 == 0 and m % 2 == 0:
                continue
            a = abs(m * m - D * n * n)
            b = 2 * m * n
            if math.gcd(a, b) == 1:
                out[(a, b, c)] += 1
    return out

def nonprincipal_param_D5(C):
    """Nonprincipal class via the reduced form [2,2,3] of discriminant -20."""
    out = Counter()
    N = int(math.sqrt(C / 2)) + 6
    for m in range(-N, N + 1):
        for n in range(-N, N + 1):
            if m == 0 and n == 0:
                continue
            c = 2 * m * m + 2 * m * n + 3 * n * n
            if c > C:
                continue
            if math.gcd(abs(m), abs(n)) != 1:
                continue
            a = 2 * abs(m * m + m * n - n * n)
            b = abs(n * (2 * m + n))
            if a == 0:
                a = 0
            if math.gcd(a, b) != 1:
                continue
            out[(a, b, c)] += 1
    return out

def gen_orthogonal_matrices(D, B):
    """All integral M with M^T diag(1,D,-1) M = diag(1,D,-1), entries <= B."""
    def q(v):
        return v[0] * v[0] + D * v[1] * v[1] - v[2] * v[2]
    def vecs(val):
        out = []
        for a in range(-B, B + 1):
            for b in range(-B, B + 1):
                t = a * a + D * b * b - val
                if t < 0:
                    continue
                c = math.isqrt(t)
                if c * c == t:
                    out.append((a, b, c))
                    if c:
                        out.append((a, b, -c))
        return out
    Us = vecs(1)
    Vs = vecs(D)
    res = set()
    for u in Us:
        for v in Vs:
            if u[0] * v[0] + D * u[1] * v[1] - u[2] * v[2] != 0:
                continue
            z = (u[1] * v[2] - u[2] * v[1],
                 u[2] * v[0] - u[0] * v[2],
                 u[0] * v[1] - u[1] * v[0])
            if z[1] % D:
                continue
            w = (z[0], z[1] // D, -z[2])
            if q(w) != -1:
                continue
            for s in (1, -1):
                ww = tuple(s * x for x in w)
                M = ((u[0], v[0], ww[0]),
                     (u[1], v[1], ww[1]),
                     (u[2], v[2], ww[2]))
                if max(abs(x) for row in M for x in row) <= B:
                    res.add(M)
    return sorted(res)

def mm(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))

def inv3(M):
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, i = M[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    co = [[e * i - f * h, -(d * i - f * g), d * h - e * g],
          [-(b * i - c * h), a * i - c * g, -(a * h - b * g)],
          [b * f - c * e, -(a * f - c * d), a * e - b * d]]
    return tuple(tuple(round(co[i][j] / det) for j in range(3)) for i in range(3))

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("ROUND 25 -- TRACK 2 AUDIT: CLASS-NUMBER FORESTS AND L-FUNCTION ISOLATION")
    print("=" * 78)
    print()

    # ---------------- A. D=5 formula and class split ----------------
    D = 5
    C = 1000
    forms, idx, mult, orders, idxi = r24.class_group_order(D)
    h = len(forms)
    g2 = sum(1 for o in orders if o <= 2)
    q = h // g2
    print("[A] D=5: ring O=Z[sqrt(-5)], discriminant -20 (maximal order)")
    print(f"    reduced forms: {forms}; class group orders {orders}")
    print(f"    h(-20)={h}, |G[2]|={g2}, q=h/|G[2]|={q}, w=2")
    print("    G=C2=G[2], so G/G[2] is trivial: only the trivial character")
    print("    appears in S_5 = (w/q) sum_{chi in (G/G[2])^} A_chi = 2 A_1.")
    print("    Explicit formula:")
    print("      S_5(s) = 2 * zeta(s) L(s,chi_{-20}) /")
    print("               ((1+2^-s)(1+5^-s) zeta(2s)).")
    R = r24.R_table(D, C)
    A1_split = build_A1_from_split_primes(D, C)
    A1_formula = build_A1_formula(D, C)
    # S_5 = 2 A_1, so A_1 coeff should be R[c]/2
    err_sp = max(abs(A1_split[c] - R[c] / 2.0) for c in range(1, C + 1))
    err_form = max(abs(A1_split[c] - A1_formula[c]) for c in range(1, C + 1))
    print(f"    c<= {C}: max|A_1(split)-R_5(c)/2| = {err_sp:.2e}; "
          f"max|A_1(split)-formula| = {err_form:.2e}")
    print(f"    sum R_5(c) for c<= {C} = {sum(R[1:])} (signed primitive solutions)")

    # class split by ideal class (for D=5 this is exactly c mod 4)
    R_principal = sum(R[c] for c in range(1, C + 1) if c % 4 == 1)
    R_nonprincipal = sum(R[c] for c in range(1, C + 1) if c % 4 == 3)
    Achi = build_A_chi_g(D, C)
    diff_err = max(abs((R[c] if c % 4 == 1 else -R[c]) - 2 * Achi[c])
                   for c in range(1, C + 1))
    print("    Ideal-class split T_1 (c=1 mod4) + T_g (c=3 mod4) = S_5:")
    print(f"    equations c<= {C}: principal solutions {R_principal}, "
          f"nonprincipal {R_nonprincipal}")
    print(f"    max |(T_1-T_g coefficient) - 2 A_{'{chi_g}'}(coefficient)| = {diff_err:.2e}")
    print("    A_chi_g(s) = L(s,chi_{-4}) L(s,chi_5) /")
    print("                 ((1-2^-s)(1+5^-s) zeta(2s)).")
    corr5 = [(2, 1, -1), (5, -1, -1)]
    Achi_formula = build_Lprod_over_zeta2(-4, 5, C, corr5)
    err_achi = max(abs(Achi[c] - Achi_formula[c]) for c in range(1, C + 1))
    print(f"    exact coefficient check of this factorization: max error {err_achi:.2e}")
    # residues / analytic values
    L1_chi20 = math.pi / math.sqrt(5.0)
    res_S5 = 2 * L1_chi20 / ((1 + 0.5) * (1 + 0.2) * (math.pi ** 2 / 6))
    print(f"    L(1,chi_-20) = pi/sqrt(5) = {L1_chi20:.10f}")
    print(f"    Res_{{s=1}} S_5 = 20/(3 pi sqrt5) = {res_S5:.10f}")
    L1_chi4 = math.pi / 4
    L1_chi5 = 2 * math.log((1 + math.sqrt(5)) / 2) / math.sqrt(5)
    Achi_at1 = L1_chi4 * L1_chi5 / ((1 - 0.5) * (1 + 0.2) * (math.pi ** 2 / 6))
    print(f"    A_chi_g(1) = {Achi_at1:.10f} (finite, nonzero); "
          f"2 A_chi_g(1) = {2*Achi_at1:.10f}")
    print("    chi_{-20}: primitive real odd Dirichlet char, conductor 20, no pole at 1.")
    print("    chi_g: unramified real order-2 Hecke class character; "
          "L(s,chi_g)=L(s,chi_-4)L(s,chi_5); no pole at 1.")
    print()

    # ---------------- B. D=5 parametrisation ----------------
    print("[B] D=5 explicit enumeration and coprime-pair parametrisation")
    S = enumerate_abs_solutions(D, C)
    Sset = set(S)
    print(f"    c<={C}: {len(S)} absolute primitive solutions "
          f"(a>=0,b>=0); b=0 solutions: {[x for x in S if x[1]==0]}; "
          f"a=0: {[x for x in S if x[0]==0]}")
    P = principal_param(D, C)
    N = nonprincipal_param_D5(C)
    print(f"    principal square parametrisation (m+n sqrt-5)^2:")
    print(f"      (|m^2-5n^2|, 2mn, m^2+5n^2), count={len(P)}, "
          f"multiplicity set={set(P.values())}")
    print(f"    nonprincipal parametrisation via form [2,2,3]:")
    print(f"      (2|m^2+mn-n^2|, |n(2m+n)|, 2m^2+2mn+3n^2), count={len(N)}, "
          f"multiplicity set={set(N.values())}")
    print(f"    P subset S: {set(P)<=Sset}; N subset S: {set(N)<=Sset}; "
          f"P cap N={len(set(P)&set(N))}; union misses {len(Sset-(set(P)|set(N)))}")
    print(f"    P = {{c=1 mod4}}? {set(P)=={s for s in S if s[2]%4==1}}; "
          f"N = {{c=3 mod4}}? {set(N)=={s for s in S if s[2]%4==3}}")
    print()

    # ---------------- C. Graph / matrix search ----------------
    print("[C] D=5 natural integral orthogonal transformations")
    mats = gen_orthogonal_matrices(D, 25)
    posmats = []
    for M in mats:
        ok = True
        for v in S:
            w = mm(M, v)
            if not (w[0] > 0 and w[1] > 0 and w[2] > 0):
                ok = False
                break
        if ok:
            posmats.append(M)
    print(f"    matrices with entries <=25 in O(Q_5,Z): {len(mats)}; "
          f"those mapping all positive c<={C} solutions to positive: {len(posmats)}")
    for k, M in enumerate(posmats):
        # test class action on sample / all edges
        edges = [(v, mm(M, v)) for v in S if mm(M, v) in Sset]
        cm = Counter((v[2] % 4, w[2] % 4) for v, w in edges)
        print(f"      G{k}: {M}  edges_in_set={len(edges)} class_map={dict(cm)}")
    # directed DAG from the 8 positive-cone matrices
    parents = {v: set() for v in S}
    edge_pairs = set()
    for M in posmats:
        for v in S:
            w = mm(M, v)
            if w in Sset and w != v:
                edge_pairs.add((v, w))
                parents[w].add(v)
    n_edges = len(edge_pairs)
    roots = [v for v in S if not parents[v]]
    multi = [v for v in S if len(parents[v]) > 1]
    print(f"    directed positive-cone graph: unique edges={n_edges}, "
          f"minimal roots={len(roots)} (classes {dict(Counter(x[2]%4 for x in roots))}), "
          f"nodes with >1 parent={len(multi)}")
    print(f"      sample roots: {roots[:8]}")
    print(f"      sample multi-parent nodes: {multi[:5]}")
    # reach from boundary (1,0,1)
    seen = {(1, 0, 1)}
    dq = deque([(1, 0, 1)])
    while dq:
        v = dq.popleft()
        for M in posmats:
            w = mm(M, v)
            if w in Sset and w not in seen:
                seen.add(w)
                dq.append(w)
    print(f"    descendants of (1,0,1) under the 8 positive matrices: "
          f"{len(seen)}/{len(S)} solutions, classes {dict(Counter(x[2]%4 for x in seen))}")
    # explicit class mixing
    M_mix1 = ((0, 5, 2), (1, 4, 2), (2, 10, 5))
    M_mix2 = ((0, 5, 2), (-1, 4, 2), (-2, 10, 5))
    print("    explicit class-mixing positive-cone matrices:")
    print(f"      G2(1,4,9) = {mm(M_mix1,(1,4,9))} (c: 1 mod4 -> 3 mod4)")
    print(f"      G2(2,1,3) = {mm(M_mix1,(2,1,3))} (c: 3 mod4 -> 1 mod4)")
    print(f"      G1(1,0,1) = {mm(M_mix2,(1,0,1))}")
    # full signed graph within cutoff using all small matrices and inverses
    Sall = set()
    for c in range(1, C + 1):
        for b in range(-math.isqrt(c * c // D), math.isqrt(c * c // D) + 1):
            rem = c * c - D * b * b
            if rem < 0:
                continue
            a = math.isqrt(rem)
            if a * a == rem and math.gcd(abs(a), abs(b)) == 1:
                if a:
                    Sall.add((a, b, c))
                    Sall.add((-a, b, c))
                else:
                    Sall.add((0, b, c))
    allmats = sorted(set(mats + [inv3(M) for M in mats]))
    seen_all = set()
    comps = []
    for s in sorted(Sall):
        if s in seen_all:
            continue
        dq = [s]
        seen_all.add(s)
        comp = []
        while dq:
            v = dq.pop()
            comp.append(v)
            for M in allmats:
                w = mm(M, v)
                if w[2] < 0:
                    w = (-w[0], -w[1], -w[2])
                if w[2] == 0 or w[2] > C:
                    continue
                if w in Sall and w not in seen_all:
                    seen_all.add(w)
                    dq.append(w)
        comps.append(comp)
    print(f"    full signed solutions c<={C}: {len(Sall)}; with all {len(allmats)} "
          f"small matrices (entries<=25) + inverses: {len(comps)} component(s), "
          f"sizes {[len(x) for x in comps[:5]]}")
    print()

    # ---------------- D. D=6,10,13,15 ----------------
    print("[D] D=6,10,13,15: groups, visible characters, nonprincipal L factorizations")
    Dlist = [5, 6, 10, 13, 15]
    C2 = 500
    pairs = {
        5: (-4, 5),
        6: (-3, 8),
        10: (-8, 5),
        13: (-4, 13),
        15: (-3, 5),
    }
    corrs = {
        5: [(2, 1, -1), (5, -1, -1)],
        6: [(2, 1, -1), (3, 1, -1)],
        10: [(2, 1, -1), (5, 1, -1)],
        13: [(2, 1, -1), (13, -1, -1)],
        15: [(2, -1, 1), (2, 1, -1), (3, 1, -1), (5, 1, -1)],
    }
    formula_text = {
        5: "L(chi_-4)L(chi_5) / [(1-2^-s)(1+5^-s) zeta(2s)]",
        6: "L(chi_-3)L(chi_8) / [(1-2^-s)(1-3^-s) zeta(2s)]",
        10: "L(chi_-8)L(chi_5) / [(1-2^-s)(1-5^-s) zeta(2s)]",
        13: "L(chi_-4)L(chi_13) / [(1-2^-s)(1+13^-s) zeta(2s)]",
        15: "(1+2^-s)L(chi_-3)L(chi_5) / [(1-2^-s)(1-3^-s)(1-5^-s) zeta(2s)]",
    }
    for D in Dlist:
        forms, idx, mult, orders, idxi = r24.class_group_order(D)
        h = len(forms)
        g2 = sum(1 for o in orders if o <= 2)
        q = h // g2
        w = 4 if D == 1 else 2
        print(f"  D={D}: disc={-4*D}, forms={forms}, h={h}, "
              f"orders={orders}, |G[2]|={g2}, q={q}, w/q={w/q:.1f}")
        # coefficient check of the total odd-part formula
        coset_id, chars, qq = r24.quotient_characters(forms, mult, orders, idxi)
        pred, _ = r24.predicted_odd_coeffs(D, C2, forms, idx, coset_id, chars, qq)
        RR = r24.R_table(D, C2)
        mism = 0
        maxdiff = 0.0
        for c in range(1, C2 + 1, 2):
            dif = abs(pred[c] - RR[c])
            maxdiff = max(maxdiff, dif)
            if dif > 1e-4:
                mism += 1
        print(f"    total odd coefficients c<={C2}: #visible chars q={q}, "
              f"max|pred-R|={maxdiff:.2e}, mismatches={mism}")
        # A1 formula check
        A1s = build_A1_from_split_primes(D, C2)
        A1f = build_A1_formula(D, C2)
        e1 = max(abs(A1s[c] - A1f[c]) for c in range(1, C2 + 1))
        print(f"    A_1 closed form max error (all c<={C2}) = {e1:.2e}")
        if D == 15:
            print("      (A_1 uses the imprimitive Kronecker symbol (-60/.), "
                  "which equals chi_{-15} on odd integers.)")
        if g2 == 2:  # G=C2
            Achi = build_A_chi_g(D, C2)
            d1, d2 = pairs[D]
            Af = build_Lprod_over_zeta2(d1, d2, C2, corrs[D])
            ea = max(abs(Achi[c] - Af[c]) for c in range(1, C2 + 1))
            print(f"    A_chi_g = {formula_text[D]}; max coeff error = {ea:.2e}")
            print(f"    chi_g factors: conductor {abs(d1)} (sign {1 if d1>0 else -1}) x "
                  f"conductor {abs(d2)} (sign {1 if d2>0 else -1}); real order 2; no pole at 1")
        if D % 4 == 3:
            even = [x for x in enumerate_abs_solutions(D, 100) if x[2] % 2 == 0][:4]
            print(f"    D=15 note: odd-height part is governed by O=Z[sqrt(-15)] "
                  f"(disc -60); even-height solutions exist, e.g. {even}")
    print()

    # ---------------- E. summary table ----------------
    print("[E] Summary: contributing classes and visible characters")
    print("  D   G (Cl)      h  |G[2]| q  visible in untwisted total        nonprincipal isolation")
    for D in Dlist + [11, 14, 21]:
        forms, idx, mult, orders, idxi = r24.class_group_order(D)
        h = len(forms)
        g2 = sum(1 for o in orders if o <= 2)
        q = h // g2
        shape = dict(sorted(Counter(orders).items()))
        if D in Dlist:
            iso = "class-labelled diff T_1-T_g isolates A_chi_g (genus)"
        elif D == 14:
            iso = "G[2] labels isolate quartic pair; quotient sees order2"
        elif D == 21:
            iso = "4 class labels isolate all 3 genus chars; total only trivial"
        else:
            iso = "G[2]=1: all 3 ring-class chars already in total"
        print(f"  {D:<3} {str(shape):<12} {h:<2} {g2:<6} {q:<2} "
              f"q={q} character(s)                  {iso}")
    print()
    print("VERDICT: h(-D) disconnected trees / D=5 two-tree isolation is NOT supported.")
    print("The correct untwisted formula sees (G/G[2])^, not G^; D=5,6,10,13,15 have")
    print("G=C2=G[2] and q=1, so only the trivial quotient character appears. The")
    print("two ideal classes are real (c mod 4 for D=5), but they are neither tree")
    print("components nor O(Q)-orbits; class-labelled Fourier inversion isolates the")
    print("genus Hecke L-function only after local corrections, and not L(s,chi_-20).")
    print("=" * 78)

if __name__ == "__main__":
    main()
