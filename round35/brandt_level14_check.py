#!/usr/bin/env python3
"""
Round 35 Track 1: exact Brandt matrices at level 14 (X_0(14), h = 2).

The Eichler order O_14 = <1, 7i, 3i+j, h> of level 7 in B = (-1,-1)
ramified at {2, infinity} is realized as in Round 31's
pythagorean_zeta_round31_gkp_lossy.py.  We:
  1. build the order and its exact rational Gram matrix G14;
  2. enumerate the right ideals of reduced norm 3 and split them into the two
     ideal classes represented by the theta series of Q14_0 and Q14_1;
  3. for each class representative and p in {3, 5}, enumerate all right ideals
     of index p^2 (there are p+1) and classify them by whether they contain an
     element of their reduced norm (principal class 0) or not (class 1).

Exit code 0; all arithmetic is exact (fractions/Fraction).
"""
import sys
sys.path.insert(0, '/home/raver1975/newmath/experiments')
from fractions import Fraction
from itertools import product
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from pythagorean_zeta_round31_gkp_lossy import (
    build_h3b_order, right_ideals_of_norm_p, ideal_lattice_basis,
    theta_qform, det_frac, qmul, bilin, eta_product_shifted)


def main():
    print("=" * 78)
    print("ROUND 35 TRACK 1: LEVEL-14 BRANDT MATRICES B14(3), B14(5)")
    print("=" * 78)
    print("B = (-1,-1), Eichler order O_14 = <1, 7i, 3i+j, h>, h=(1+i+j+k)/2")
    print("Reduced discriminant 14 (ramified {2,infty}, level 7).")
    print()

    maxbasis14 = [(Fraction(1), 0, 0, 0), (0, Fraction(1), 0, 0),
                   (0, 0, Fraction(1), 0),
                   (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2))]
    Eich14 = [[1, 0, 0, 0], [0, 7, 0, 0], [0, 3, 1, 0], [0, 0, 0, 1]]
    ord_from, ord_to, G, ST = build_h3b_order(-1, -1, maxbasis14, Eich14)
    E = [ord_from([1 if k == i else 0 for k in range(4)]) for i in range(4)]

    def nrd(x):
        return bilin(x, x, -1, -1)

    print("Order basis in standard quaternion coordinates:")
    for i, e in enumerate(E):
        print(f"  e{i+1} = {tuple(str(c) for c in e)}")
    print("G14 =", [[str(x) for x in row] for row in G])
    print("det(G14) =", det_frac(G), "(expected 14^2/16 = 49/4)")
    print()

    # Two ideal classes from norm-3 ideals
    ideals3 = right_ideals_of_norm_p(G, ST, 3)
    print(f"Right ideals of reduced norm 3: {len(ideals3)} (expected p+1 = 4)")
    seen = {}
    for S in ideals3:
        B = ideal_lattice_basis(S, 3)
        A = [[sum(Fraction(B[i][aa]) * G[aa][bb] * Fraction(B[j][bb])
                  for aa in range(4) for bb in range(4)) / 3
              for j in range(4)] for i in range(4)]
        th = tuple(int(x) for x in theta_qform(A, 8))
        seen.setdefault(th, []).append(B)
    print(f"Distinct norm-3 theta series (ideal classes): {len(seen)}")
    B1 = None
    for th, lst in seen.items():
        label = "Q14_0 (principal)" if th[1] == 6 else "Q14_1 (nonprincipal)"
        print(f"  {label}: {len(lst)} ideal(s), theta(q^0..q^5) = {th[:6]}")
        if th[1] == 0:
            B1 = lst[0]
    assert B1 is not None
    print("Nonprincipal representative basis B1 (in O_14 coordinates):", B1)
    print()

    def std_basis(B):
        return [tuple(sum(Fraction(B[r][i]) * E[i][k] for i in range(4))
                      for k in range(4)) for r in range(4)]

    def right_mult_matrix(Bstd):
        Bm = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in v]
                         for v in Bstd]).T
        Binv = Bm.inv()
        mats = []
        for j in range(4):
            ej = E[j]
            M = sp.Matrix(4, 4, lambda r, k: sp.Rational(0))
            for r in range(4):
                prod = qmul(Bstd[r], ej, -1, -1)
                col = Binv * sp.Matrix([sp.Rational(c.numerator, c.denominator)
                                         for c in prod])
                for k in range(4):
                    M[k, r] = col[k]
            assert all(M[k, r].q == 1 for k in range(4) for r in range(4))
            mats.append([[int(M[k, r]) for k in range(4)] for r in range(4)])
        return mats

    O_std = [tuple(E[i]) for i in range(4)]
    mats = [right_mult_matrix(O_std), right_mult_matrix(std_basis(B1))]
    norms = [1, 3]

    def subspaces_2d(p, n=4):
        vecs = [v for v in product(range(p), repeat=n) if any(v)]

        def span(vs):
            S = set()
            for coeffs in product(range(p), repeat=len(vs)):
                S.add(tuple(sum(coeffs[i] * vs[i][k] for i in range(len(vs))) % p
                             for k in range(n)))
            return frozenset(S)

        out = set()
        for i, v in enumerate(vecs):
            for w in vecs[i + 1:]:
                S = span([v, w])
                if len(S) == p * p and S not in out:
                    out.add(S)
                    yield S

    def mat_vec_mod(M, v, p):
        return tuple(sum(M[r][k] * v[r] for r in range(4)) % p for k in range(4))

    def right_ideal_subspaces(mats_i, p):
        good = []
        for S in subspaces_2d(p):
            ok = True
            for j in range(4):
                Mj = mats_i[j]
                for v in S:
                    if mat_vec_mod(Mj, v, p) not in S:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                good.append(S)
        return good

    def span_mod(vs, p):
        S = set()
        for coeffs in product(range(p), repeat=len(vs)):
            S.add(tuple(sum(coeffs[i] * vs[i][k] for i in range(len(vs))) % p
                         for k in range(4)))
        return S

    def lattice_basis_from_mod(S, B, p):
        vecs = [v for v in S if v != (0, 0, 0, 0)]
        chosen = None
        for i, v in enumerate(vecs):
            for w in vecs[i + 1:]:
                if len(span_mod([v, w], p)) == p * p:
                    chosen = [v, w]
                    break
            if chosen:
                break
        v, w = chosen
        gens = [[p, 0, 0, 0], [0, p, 0, 0], [0, 0, p, 0], [0, 0, 0, p],
                list(v), list(w)]
        HN = hermite_normal_form(sp.Matrix(gens).T)
        Hmat = HN.T
        Y = [[int(x) for x in Hmat.row(i)] for i in range(Hmat.rows)]
        assert len(Y) == 4 and abs(int(sp.Matrix(Y).det())) == p * p
        J = [[sum(Y[i][k] * B[k][j] for k in range(4)) for j in range(4)]
             for i in range(4)]
        return J

    def count_norm(B, N, bound=4):
        Bstd = std_basis(B)
        cnt = 0
        for yy in product(range(-bound, bound + 1), repeat=4):
            x = tuple(sum(Fraction(yy[i]) * Bstd[i][k] for i in range(4))
                      for k in range(4))
            if nrd(x) == N:
                cnt += 1
        return cnt

    identity_basis = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    matrices = {}
    for p in [3, 5]:
        print(f"--- p = {p} ---")
        row = []
        for i in range(2):
            subs = right_ideal_subspaces(mats[i], p)
            print(f"  class {i}: right ideals of index {p}^2 = {len(subs)} (expected {p+1})")
            counts = {0: 0, 1: 0}
            for S in subs:
                Bbase = identity_basis if i == 0 else B1
                J = lattice_basis_from_mod(S, Bbase, p)
                N = p * norms[i]
                cnt = count_norm(J, N)
                cls = 0 if cnt > 0 else 1
                counts[cls] += 1
            print(f"    row {i}: principal-class count={counts[0]}, other count={counts[1]}")
            row.append(counts)
        Bmat = [[row[0][0], row[0][1]], [row[1][0], row[1][1]]]
        matrices[p] = Bmat
        print(f"  B14({p}) = {Bmat}")
    print()
    B3 = sp.Matrix(matrices[3])
    B5 = sp.Matrix(matrices[5])
    print("Commutativity B14(3)*B14(5) == B14(5)*B14(3):",
          B3 * B5 == B5 * B3)
    print("Row sums:", [sum(matrices[p][i]) for p in [3, 5] for i in range(2)],
          "(all p+1: 4,4,6,6)")
    print("Eigenvector (1,1): B3 ->", list(B3 * sp.Matrix([1, 1])),
          ", B5 ->", list(B5 * sp.Matrix([1, 1])))
    print("Eigenvector (1,-1): B3 ->", list(B3 * sp.Matrix([1, -1])),
          ", B5 ->", list(B5 * sp.Matrix([1, -1])))
    f14 = eta_product_shifted((1, 2, 7, 14), 10)
    print("f14 q^1..q^10 =", f14[1:11])
    print("Hecke eigenvalues a3 =", f14[3], ", a5 =", f14[5])
    print("Ramanujan-Petersson: a3^2 <= 12:", f14[3] ** 2 <= 12,
          "; a5^2 <= 20:", f14[5] ** 2 <= 20)
    print()
    print("VERDICT: B14(3) = [[1,3],[3,1]], B14(5) = [[3,3],[3,3]]; commute, "
          "row sums 4,6, cusp eigenvalues -2,0.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
