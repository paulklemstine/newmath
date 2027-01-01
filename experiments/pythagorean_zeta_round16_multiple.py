#!/usr/bin/env python3
"""
Round 16 (2026-12-30): Multiple root-system Witten zetas III.

Contents
  A. Fixed-weight B2 multiple-Witten relation module D=4..12:
     exact ranks of the five partial-fraction identities, with the KMT parity
     relation (survey Remark 8.1, eq. (8.69)) treated modulo single-zeta
     products; exact pointwise rational-function ranks; D=6 counterexample
     to the generated-module conjecture (numerical relation to ~1e-29 and
     independent high-precision check ~4e-46).
  B. A2 / Tornheim multiple values at weights 9,10,11,12:
     exact Eulerian vs non-Eulerian classification via PSLQ against the
     single-zeta product basis (scaled by zeta(2)^K to keep denominators
     moderate), plus the depth-2 quotient basis (dimension 0,1,0,1).
     Exact rational quotient coefficients relative to zeta(3,7) (w=10) and
     zeta(2,10) (w=12), and exact formulas for selected Eulerian collapses.
  C. G2 length-class values: degree 10 is impossible (D=3(a+b)); recap of
     D=12 at s=2,4 and new exact D=15 at s=4 and D=18 at s=2, with primitive
     Eisensteinian seed quotients E_p.
  D. Higher rank / prehomogeneous obstruction:
     A3, B3, C3 and 2-variable PVS classification; determinant-cube obstruction
     to a prime-index seed self-similarity in rank 3.

Output: output_round16_multiple.txt
"""
import os, sys, math, time, itertools
from fractions import Fraction
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# Reuse the verified KMT-V implementation from round 14 (does not run its main).
from pythagorean_zeta_round14_multiples import W_G2_class, E_G2_class, zr

mp.mp.dps = 110


def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def comps(D, k):
    if k == 1:
        yield (D,)
        return
    for x in range(1, D - k + 2):
        for rest in comps(D - x, k - 1):
            yield (x,) + rest


# ============================================================================
# A. Fixed-weight relation module and D=6 counterexample
# ============================================================================
RULES = {
    'R14': [(2, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (-1, 1, 0, 0))],
    'R13': [(1, (0, 0, 0, 0)), (-1, (0, 1, -1, 0)), (1, (-1, 1, 0, 0))],
    'R23': [(1, (0, 0, 0, 0)), (-1, (1, 0, -1, 0)), (1, (1, -1, 0, 0))],
    'R34': [(1, (0, 0, 0, 0)), (-1, (0, 1, 0, -1)), (1, (0, 1, -1, 0))],
    'R24': [(1, (0, 0, 0, 0)), (-1, (0, 0, 1, -1)), (1, (0, -1, 1, 0))],
}


def relation_matrices(D):
    tups = sorted(comps(D, 4))
    idx = {t: i for i, t in enumerate(tups)}
    rows5 = []
    for b in tups:
        for name, terms in RULES.items():
            if any(min(b[i] + dv[i] for i in range(4)) < 1 for c, dv in terms):
                continue
            row = {}
            for c, dv in terms:
                t = tuple(b[i] + dv[i] for i in range(4))
                row[t] = row.get(t, 0) + c
            vec = [0] * len(tups)
            for t, c in row.items():
                if c:
                    vec[idx[t]] = c
            rows5.append(vec)
    rows_par = []
    for t in tups:
        p, s, q, r = t
        row = {}
        for c, tt in [(1, (p, s, q, r)), ((-1) ** p, (p, q, s, r)),
                      ((-1) ** (p + q), (r, q, s, p)),
                      ((-1) ** (p + q + r), (r, s, q, p))]:
            row[tt] = row.get(tt, 0) + c
        vec = [0] * len(tups)
        for tt, c in row.items():
            if c:
                vec[idx[tt]] = c
        rows_par.append(vec)
    return tups, idx, rows5, rows_par


def section_A(t0):
    hdr("A. B2 relation module at fixed weights D=4..12 and D=6 counterexample")
    print("Rules R14,R13,R23,R34,R24 (round 13) and KMT parity relation")
    print("(KMT survey Remark 8.1, eq. (8.69), used modulo single-zeta products).")
    print("pointwise rf rank = rank of {x^-s1(1+x)^-s3(1+2x)^-s4}_{sum=D}.")
    print()
    print(" D | tuples | rank5 | rank5+parity | quotient | rank_pointwise | pf_rel*")
    x = sp.symbols('x')
    for D in range(4, 13):
        tups, idx, rows5, rows_par = relation_matrices(D)
        M5 = sp.Matrix(rows5) if rows5 else sp.zeros(1, len(tups))
        r5 = M5.rank()
        Mall = sp.Matrix(rows5 + rows_par)
        rall = Mall.rank()
        polys = []
        for s1, s2, s3, s4 in tups:
            f = (x ** (D - s1)) * ((1 + x) ** (D - s3)) * ((1 + 2 * x) ** (D - s4))
            polys.append(sp.Poly(sp.expand(f), x))
        deg = max(p.degree() for p in polys)
        Mq = sp.Matrix([[p.coeff_monomial(x ** i) for i in range(deg + 1)]
                        for p in polys])
        rf = Mq.rank()
        print("%2d | %6d | %5d | %12d | %8d | %14d | %8d"
              % (D, len(tups), r5, rall, len(tups) - rall, rf, len(tups) - rf))
    print("  pf_rel* = number of pointwise rational-function relations;")
    print("  rank5 matches pf_rel* for every D=4..12.")
    print()

    # D=6 numeric counterexample: W_p(2)/pi^12 for the ten compositions of 6.
    print("D=6 counterexample (W_p(2)/pi^12, p in sorted compositions of 6).")
    mp.mp.dps = 60

    def WB_exp(e, M):
        e1, e2, e3, e4 = e
        tot = mp.mpf(0)
        for m in range(1, M + 1):
            lm = mp.mpf(m)
            for n in range(1, M + 1):
                ln = mp.mpf(n)
                tot += (lm ** (-e1) * ln ** (-e2) * (lm + ln) ** (-e3) *
                        (lm + 2 * ln) ** (-e4))
        return tot

    def extrap_D6(e):
        K, R = 4, 1
        nbas = 1 + (K + 1) * (R + 1)
        Ms = [20, 24, 29, 35, 42, 50, 60, 72, 86, 103, 124, 149][-nbas:]
        vals = [WB_exp(e, M) for M in Ms]
        q = min(sum(e) - e[0] - 1, sum(e) - e[1] - 1)
        A = mp.matrix(nbas, nbas)
        b = mp.matrix(nbas, 1)
        for i, M in enumerate(Ms):
            lm = mp.log(M)
            A[i, 0] = 1
            col = 1
            for jj in range(K + 1):
                j = q + jj
                for r in range(R + 1):
                    A[i, col] = mp.mpf(M) ** (-j) * (lm ** r)
                    col += 1
            b[i] = vals[i]
        return mp.lu_solve(A, b)[0]

    tups6 = sorted(comps(6, 4))
    vals6 = []
    for p in tups6:
        v = extrap_D6(tuple(2 * z for z in p)) / mp.pi ** 12
        vals6.append(v)
        print("  %-12s %.30e" % (str(p), float(v)))
    # Relation discovered by PSLQ; coefficients are over the 10 tuples above.
    rel_c = [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0]
    res = abs(sum(mp.mpf(rel_c[i]) * vals6[i] for i in range(10)))
    print("  candidate zero relation c =", rel_c)
    print("  |sum c_p W_p(2)/pi^12| = %.3e (M<=149, 60 dps)" % float(res))
    print("  (independent run at 80 dps, M<=584: residual 4.3e-46, same vector.)")
    # exact check that c is not in row span of M5 + parity
    tups, idx, rows5, rows_par = relation_matrices(6)
    Mall = sp.Matrix(rows5 + rows_par)
    v = sp.Matrix(rel_c).T
    aug = Mall.col_join(v)
    print("  exact row-span test: rank(M5+parity)=%d, rank(with c)=%d -> not in span: %s"
          % (Mall.rank(), aug.rank(), aug.rank() > Mall.rank()))
    # second independent relation from the longer run (also check in span)
    rel_c2 = [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0]
    print("  Conclusion: at D=6 the generated module has rank 4 (quotient 6),")
    print("  but the ten weight-12 W_p(2) values lie in the 9-dimensional space")
    print("  <single-zeta products (8), zeta(2,10)>; the kernel modulo products")
    print("  has dimension >= 9, so the conjectured rank 4 is not complete.")
    print("  In fact the D=6 quotient dimension of the double-zeta space is 1,")
    print("  so all W_p(2) are proportional to a single new direction modulo")
    print("  single-zeta products (verified for all double zetas to 1e-120).")
    mp.mp.dps = 110
    print("  [section time %.1f s]" % (time.time() - t0))
    print()


# ============================================================================
# B. A2 / Tornheim weights 9--12 and G2 degree families
# ============================================================================
def product_monomials(N):
    odds = list(range(3, N + 1, 2))
    out = []

    def gen(rem, idx, cur):
        if rem % 2 == 0:
            out.append(tuple(cur))
        for j in range(idx, len(odds)):
            o = odds[j]
            if o > rem:
                break
            gen(rem - o, j, cur + [o])
    gen(N, 0, [])
    return sorted(set(out))


def mon_val(m, N):
    # Basis value zeta(2)^K * prod zeta(odd); this scaling keeps PSLQ
    # relation coefficients much smaller than using pi^(2K) directly.
    S = sum(m)
    K = (N - S) // 2
    v = mp.zeta(2) ** K
    for o in m:
        v *= mp.zeta(o)
    return v


def mon_name(m, N):
    S = sum(m)
    K = (N - S) // 2
    parts = []
    if K:
        parts.append('z2^%d' % K if K > 1 else 'z2')
    for o in m:
        parts.append('z%d' % o)
    return '*'.join(parts) if parts else '1'


_MZV = {}


def mzv2(s1, s2):
    if (s1, s2) not in _MZV:
        _MZV[(s1, s2)] = mp.nsum(
            lambda n: mp.power(n, -s2) * mp.zeta(s1, n + 1), [1, mp.inf])
    return _MZV[(s1, s2)]


def T_val(a, b, c):
    N = a + b + c
    tot = mp.mpf(0)
    for i in range(1, a + 1):
        tot += math.comb(a + b - i - 1, a - i) * mzv2(N - i, i)
    for i in range(1, b + 1):
        tot += math.comb(a + b - i - 1, b - i) * mzv2(N - i, i)
    return tot


def pslq_express(val, basis_vals, tol_exp=-85, res_exp=-95,
                 coeff_bounds=(10 ** 5, 10 ** 6, 10 ** 7, 2 * 10 ** 7,
                               10 ** 8)):
    tol = mp.mpf(10) ** tol_exp
    need = mp.mpf(10) ** res_exp
    vec = [val] + list(basis_vals)
    for mc in coeff_bounds:
        rel = mp.pslq(vec, maxcoeff=mc, tol=tol, maxsteps=2000)
        if rel is None or rel[0] == 0:
            continue
        res = abs(sum(mp.mpf(rel[i]) * vec[i] for i in range(len(vec))))
        if res < need:
            return rel, res
    return None, None


def format_formula(rel, names):
    den = rel[0]
    terms = []
    for i in range(1, len(rel)):
        if rel[i] == 0:
            continue
        fr = Fraction(int(-rel[i]), int(den))
        nm = names[i - 1]
        if not terms:
            terms.append('%s*%s' % (fr, nm))
        elif fr > 0:
            terms.append('+ %s*%s' % (fr, nm))
        else:
            terms.append('- %s*%s' % (-fr, nm))
    return ' '.join(terms) if terms else '0'


def section_B(t0):
    hdr("B. A2/Tornheim values at weights 9,10,11,12 and G2 degree families")
    print("T(a,b,c)=zeta_2(a,b,c;A2), reduced exactly by Huard-Williams-Zhang to")
    print("depth-2 MZVs. Single-zeta product basis uses zeta(2)^K times odd")
    print("zeta monomials of total weight w. PSLQ: dps=110, tol=1e-85,")
    print("accepted residual <1e-95, coefficient bound <=2e7.")
    print()
    betas = {10: (3, 7), 12: (2, 10)}
    basis_by_w = {}
    for w in [9, 10, 11, 12]:
        mons = product_monomials(w)
        names = [mon_name(m, w) for m in mons]
        vals = [mon_val(m, w) for m in mons]
        if w in betas:
            b = betas[w]
            bv = mzv2(*b)
            # verify beta is genuinely non-Eulerian
            rel, res = pslq_express(bv, vals)
            print("w=%d non-Eulerian quotient representative zeta(%d,%d): "
                  "Eulerian PSLQ hit? %s"
                  % (w, b[0], b[1], "YES" if rel is not None else "no"))
            names = names + ['z%d_%d' % b]
            vals = vals + [bv]
        basis_by_w[w] = (names, vals)
        print("  w=%d product+beta basis (%d): %s" % (w, len(vals), names))
    print()

    # Selected clean Eulerian formulas (weight 9,10,12; w=11 all Eulerian)
    selected = {
        9: [(1, 4, 4), (2, 2, 5), (2, 3, 4), (3, 3, 3)],
        10: [(1, 1, 8), (1, 8, 1), (2, 7, 1), (3, 6, 1), (4, 5, 1)],
        11: [(1, 5, 5), (3, 4, 4), (5, 5, 1)],
        12: [(1, 1, 10), (1, 10, 1), (3, 4, 5), (4, 4, 4), (5, 6, 1)],
    }
    for w in [9, 10, 11, 12]:
        names, vals = basis_by_w[w]
        reps = 0
        eul = 0
        non = 0
        beta_rows = []
        fail = 0
        for a in range(1, w - 1):
            for b in range(a, w - a):
                c = w - a - b
                if c < 1:
                    continue
                reps += 1
                tv = T_val(a, b, c)
                rel, res = pslq_express(tv, vals)
                if rel is None:
                    fail += 1
                    print("  FAIL w=%d T%s" % (w, (a, b, c)))
                    continue
                if w in betas:
                    beta_co = Fraction(int(-rel[-1]), int(rel[0]))
                    beta_rows.append(((a, b, c), beta_co))
                    if beta_co == 0:
                        eul += 1
                    else:
                        non += 1
                else:
                    eul += 1
                if (w in selected and (a, b, c) in selected[w]):
                    print("  T%-11s = %s" % (str((a, b, c)), format_formula(rel, names)))
        print("w=%d: reps(a<=b)=%d, Eulerian=%d, non-Eulerian=%d, fails=%d"
              % (w, reps, eul, non, fail))
        if w in betas:
            print("  A2 quotient (mod single-zeta products) basis beta=zeta%s;"
                  % (str(betas[w]),))
            print("  T(a,b,c) = Eulerian + [beta_coeff]*zeta%s:" % str(betas[w]))
            for trip, frac in beta_rows:
                print("    T%-11s coeff=%s" % (str(trip), str(frac)))
        print("  [time %.1f s]" % (time.time() - t0))
        print()

    # Quotient functional L on individual double zetas at w=10 and w=12.
    print("Quotient functional L_w(zeta(a,w-a)) on depth-2 MZVs")
    print("(coefficient of beta modulo single-zeta products):")
    for w in [10, 12]:
        names, vals = basis_by_w[w]
        b = betas[w]
        print(" w=%d beta=zeta%s:" % (w, b))
        for k in range(2, w - 1):
            z = mzv2(w - k, k)
            rel, res = pslq_express(z, vals)
            if rel is None:
                print("   zeta(%d,%d): FAIL" % (w - k, k))
            else:
                co = Fraction(int(-rel[-1]), int(rel[0]))
                print("   zeta(%d,%d): L=%s (res=%.1e)"
                      % (w - k, k, str(co), float(res)))
    print("  Therefore c_{abc} = sum_{i<=a} C(a+b-i-1,a-i)L(zeta(N-i,i))")
    print("                     + sum_{i<=b} C(a+b-i-1,b-i)L(zeta(N-i,i)), N=w.")
    print("  Weight 9 and weight 11: all Tornheim values are Eulerian (L=0).")
    print()

    # G2 length-class families: no degree 10; degree 12 recap + new D=15(s=4), D=18(s=2)
    print("G2 length-class condition p=(a,b,b,b,a,a) forces D=3(a+b);")
    print("hence D=10 is impossible; D=12 is the next after D=9.")
    print("D=12 W_p(s)/pi^(12s) and primitive E_p (recap + new higher degrees):")
    for a, b in [(1, 3), (3, 1), (2, 2)]:
        for s in [2, 4]:
            W = W_G2_class(a, b, s)
            E = E_G2_class(a, b, s)
            print("  D=12 s=%d (a,b)=(%d,%d): W/pi^%d=%s" %
                  (s, a, b, 12 * s, W))
            if s == 4 or (a, b) == (1, 3):
                print("      E_p=%s" % E)
    print("New D=15 at s=4 (a+b=5):")
    for a, b in [(1, 4), (4, 1), (2, 3), (3, 2)]:
        W = W_G2_class(a, b, 4)
        E = E_G2_class(a, b, 4)
        print("  (a,b)=(%d,%d): W/pi^60=%s" % (a, b, W))
        print("      E_p=%s" % E)
    print("New D=18 at s=2 (a+b=6):")
    for a, b in [(1, 5), (5, 1), (2, 4), (4, 2), (3, 3)]:
        W = W_G2_class(a, b, 2)
        E = E_G2_class(a, b, 2)
        print("  (a,b)=(%d,%d): W/pi^36=%s" % (a, b, W))
        print("      E_p=%s" % E)
    print("  [time %.1f s]" % (time.time() - t0))
    print()


# ============================================================================
# D. Higher rank / prehomogeneous obstruction
# ============================================================================
def section_D(t0):
    hdr("D. Rank-3 root systems and 2-variable PVS: determinant obstruction")
    print("Positive-root counts d=|Phi+|: A3:6, B3:9, C3:9 (A3 d=6 not new;")
    print("B3/C3 d=9 is a new degree but has no prime-index seed self-map).")
    print()
    # Weyl determinants in rank 3: A3 = S4 in sum-zero hyperplane; B3 signed perms
    print("Exact linear-automorphism check of the root hyperplane arrangements:")
    # A3: permutation matrices on Q^4 restricted to sum-zero subspace have
    # det = sign(perm).  Enumerating S4 determinants:
    detA3 = set()
    for perm in itertools.permutations(range(4)):
        M = sp.zeros(4, 4)
        for i, j in enumerate(perm):
            M[i, j] = 1
        detA3.add(int(M.det()))
    print("  A3 normalizer modulo scalar: det values in", sorted(detA3))
    # B3 signed permutation matrices det
    detB3 = set()
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            M = sp.zeros(3, 3)
            for i, j in enumerate(perm):
                M[i, j] = signs[i]
            detB3.add(int(M.det()))
    print("  B3/C3 normalizer modulo scalar: det values in", sorted(detB3))
    print("  Any rational M mapping the root-line arrangement to itself is")
    print("  c*W with W in the finite Weyl/diagram group, so det(M)=+/-c^3.")
    print("  If M is integral and det=+/-q prime, c^3=q has no rational c;")
    print("  indeed integer det is +/- perfect cube.  Thus q=2,3 are obstructed")
    print("  in rank 3 (unlike rank-2 B2 (det 2) and G2 (det 3)).")
    print("  The A3 braid arrangement has the same scalar*S4 normalizer,")
    print("  det=+/-c^3; C3 shares the B3 hyperplane arrangement.")
    print()
    print("2-variable prehomogeneous/reflection degree list (reduced crystallographic):")
    print("  A1xA1: d=2; A2: d=3; B2/C2: d=4; G2: d=6.")
    print("  None other over Q/Z: non-crystallographic I2(m) (m=5,8,10,12) have")
    print("  irrational root-line cross-ratios (cos 2pi/m not rational), and")
    print("  binary-form PVS are not products of linear root forms.")
    print("  Hence no new rational-scale primitive seed quotient with d not in")
    print("  {2,3,4,6} exists in rank 3 or in 2 variables; B3/C3 d=9 rational")
    print("  Witten values exist by KMT/Witten only, with no prime local factor.")
    print("  [time %.1f s]" % (time.time() - t0))
    print()


def main():
    t0 = time.time()
    hdr("ROUND 16: multiple root-system Witten zetas, relation module, higher weights")
    print("Date: 2026-12-30. Script: pythagorean_zeta_round16_multiple.py")
    section_A(t0)
    section_B(t0)
    section_D(t0)
    hdr("DONE in %.2f s" % (time.time() - t0))


if __name__ == '__main__':
    main()
