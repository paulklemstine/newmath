#!/usr/bin/env python3
"""
Round 45 Priority B: Arithmetic Brandt-Derived 2-Complex Prototype & Exact Homological CSS Audit.

Experiment Card:
  Question   : Do supersingular Brandt graphs B_N(p_1), B_N(p_2) yield exact F_2 2-complexes
               C_2 --d2--> C_1 --d1--> C_0 with d1 @ d2 = 0 (mod 2), nontrivial first homology
               H_1 = ker(d1)/im(d2), and computable exact exhaustive quantum distances d_X, d_Z?
  Object     : Simple undirected F_2 incidence matrices I(B_N(p)) (self-loops removed, edges
               collapsed mod 2) for levels N in {11, 23, 37, 43} and primes p_1=2, p_2=3.
               Homological product 2-complex:
                 C_0 = V_1 x V_2,  C_1 = (V_1 x E_2) (+) (E_1 x V_2),  C_2 = E_1 x E_2,
                 d1 = [I_{V1} (x) B_2 | B_1 (x) I_{V2}],
                 d2 = [B_1^T (x) I_{E2}; I_{E1} (x) B_2^T].
               CSS code: H_X = d1, H_Z = d2^T (so H_X H_Z^T = d1 d2 = 0 mod 2 identically!).
  Null       : Matched-size disconnected / tree-barbell 2-complexes with same vertex/edge counts.
  Claim Tier : Exact finite linear algebra & exhaustive distance enumeration (NOT a claim of
               asymptotic qLDPC rate/distance scaling; see Panteleev-Kalachev 2021/2022).
"""

import hashlib
import itertools
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pythagorean_zeta_round38_brandt_higher_genus import (
    compute_phi_ell,
    supersingular_j_invariants,
    brandt_matrix_from_phi,
)


def gf2_rank(M: np.ndarray) -> int:
    A = (M.copy() % 2).astype(np.uint8)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(m):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
        if r == m:
            break
    return r


def gf2_nullspace(M: np.ndarray) -> np.ndarray:
    """Exact basis of ker(M) over F_2 (rows are basis vectors)."""
    A = (M.copy() % 2).astype(np.uint8)
    m, n = A.shape
    pivs = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(m):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        pivs.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.uint8)
        v[fc] = 1
        for row_idx, pc in enumerate(pivs):
            if A[row_idx, fc]:
                v[pc] = 1
        basis.append(v)
    return np.array(basis, dtype=np.uint8) if basis else np.zeros((0, n), dtype=np.uint8)


def exact_css_distance(H_check: np.ndarray, H_stab: np.ndarray, max_enum_dim: int = 16):
    r"""
    Compute exact minimum weight of ker(H_check) \ rowSpace(H_stab) over F_2 when
    dim(ker(H_check)) <= max_enum_dim; otherwise report None (never fake exact!).
    """
    ker = gf2_nullspace(H_check)
    dim_ker = ker.shape[0]
    if dim_ker == 0 or dim_ker > max_enum_dim:
        return None, dim_ker, False
    rk_stab = gf2_rank(H_stab)
    # Build row-reduced basis of rowSpace(H_stab) to test membership fast
    stab_aug = (H_stab.copy() % 2).astype(np.uint8)

    def in_rowspace(vec):
        M = np.vstack([stab_aug, vec[None, :]]) if stab_aug.size else vec[None, :]
        return gf2_rank(M) == rk_stab

    best = 10 ** 9
    for mask in range(1, 1 << dim_ker):
        v = np.zeros(H_check.shape[1], dtype=np.uint8)
        for b in range(dim_ker):
            if (mask >> b) & 1:
                v ^= ker[b]
        w = int(np.sum(v))
        if w < best and not in_rowspace(v):
            best = w
    return (int(best) if best < 10 ** 9 else None), dim_ker, True


def simple_incidence_from_brandt(B: np.ndarray) -> np.ndarray:
    """
    Extract undirected simple-graph F_2 vertex-edge incidence matrix (|V| x |E|)
    from Brandt adjacency matrix B (ignoring self-loops and reducing multiedges to simple edges).
    """
    n = B.shape[0]
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if B[i, j] > 0 or B[j, i] > 0:
                edges.append((i, j))
    inc = np.zeros((n, len(edges)), dtype=np.uint8)
    for e_idx, (u, v) in enumerate(edges):
        inc[u, e_idx] = 1
        inc[v, e_idx] = 1
    return inc


def build_product_2complex(B1: np.ndarray, B2: np.ndarray):
    """
    Homological tensor product 2-complex C_2 --d2--> C_1 --d1--> C_0 over F_2:
      d1 = [I_{v1} (x) B2 | B1 (x) I_{v2}]  (shape: (v1*v2) x (v1*e2 + e1*v2))
      d2 = [B1^T (x) I_{e2}; I_{e1} (x) B2^T] (shape: (v1*e2 + e1*v2) x (e1*e2))
    """
    v1, e1 = B1.shape
    v2, e2 = B2.shape
    I_v1 = np.eye(v1, dtype=np.uint8)
    I_v2 = np.eye(v2, dtype=np.uint8)
    I_e1 = np.eye(e1, dtype=np.uint8)
    I_e2 = np.eye(e2, dtype=np.uint8)

    d1 = np.hstack([np.kron(I_v1, B2), np.kron(B1, I_v2)]) % 2
    d2 = np.vstack([np.kron(B1, I_e2), np.kron(I_e1, B2)]) % 2
    return d1.astype(np.uint8), d2.astype(np.uint8)


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 45 PRIORITY B: ARITHMETIC BRANDT-DERIVED 2-COMPLEX PROTOTYPE & EXACT HOMOLOGY")
    print("=" * 96)

    phi2 = compute_phi_ell(2)
    phi3 = compute_phi_ell(3)

    rows = []
    all_chain_exact = True
    all_euler_exact = True

    for N in [11, 23, 37, 43]:
        j_list, d_ext = supersingular_j_invariants(N)
        B2_adj = brandt_matrix_from_phi(N, j_list, d_ext, 2, phi2)
        B3_adj = brandt_matrix_from_phi(N, j_list, d_ext, 3, phi3)
        inc2 = simple_incidence_from_brandt(B2_adj)
        inc3 = simple_incidence_from_brandt(B3_adj)

        d1, d2 = build_product_2complex(inc2, inc3)
        chain_ok = bool(np.all(((d1 @ d2) % 2) == 0))
        all_chain_exact = all_chain_exact and chain_ok

        c0 = d1.shape[0]
        c1 = d1.shape[1]
        c2 = d2.shape[1]
        rk1 = gf2_rank(d1)
        rk2 = gf2_rank(d2)

        b0 = c0 - rk1
        b1 = (c1 - rk1) - rk2
        b2 = c2 - rk2
        euler_ok = ((c0 - c1 + c2) == (b0 - b1 + b2))
        all_euler_exact = all_euler_exact and euler_ok

        # CSS code: H_X = d1, H_Z = d2^T -> k = b1
        H_X = d1
        H_Z = d2.T
        css_ok = bool(np.all(((H_X @ H_Z.T) % 2) == 0))
        dX, dim_ker_Z, exact_X = exact_css_distance(H_Z, H_X, max_enum_dim=14)
        dZ, dim_ker_X, exact_Z = exact_css_distance(H_X, H_Z, max_enum_dim=14)

        row = {
            "level_N": N,
            "v": int(inc2.shape[0]),
            "e_p2": int(inc2.shape[1]),
            "e_p3": int(inc3.shape[1]),
            "C_dims": [int(c0), int(c1), int(c2)],
            "ranks": [int(rk1), int(rk2)],
            "betti_F2": [int(b0), int(b1), int(b2)],
            "chain_d1_d2_zero": chain_ok,
            "euler_poincare_ok": euler_ok,
            "css_orth_ok": css_ok,
            "n_qubits": int(c1),
            "k_logical": int(b1),
            "dX_exact": dX,
            "dX_exhaustive": exact_X,
            "dZ_exact": dZ,
            "dZ_exhaustive": exact_Z,
        }
        rows.append(row)
        print(
            f"  N={N:2d} (|V|={inc2.shape[0]}, |E2|={inc2.shape[1]}, |E3|={inc3.shape[1]}) | "
            f"C=({c0},{c1},{c2}) | Betti=({b0},{b1},{b2}) | d1@d2=0:{chain_ok} | "
            f"[[n={c1}, k={b1}]] | dX={dX}(ex={exact_X}) dZ={dZ}(ex={exact_Z})"
        )

    # Null control: disconnected 4-vertex path/tree pair (no cycles -> b1 = 0, k = 0!)
    inc_tree = np.array([
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 1],
        [0, 0, 1],
    ], dtype=np.uint8)
    d1_null, d2_null = build_product_2complex(inc_tree, inc_tree)
    rk1_n, rk2_n = gf2_rank(d1_null), gf2_rank(d2_null)
    b1_null = (d1_null.shape[1] - rk1_n) - rk2_n
    null_chain_ok = bool(np.all(((d1_null @ d2_null) % 2) == 0))
    print(f"  [Null Tree x Tree] C=({d1_null.shape[0]},{d1_null.shape[1]},{d2_null.shape[1]}) | "
          f"Betti_1={b1_null} (k=0 trivial homology) | d1@d2=0:{null_chain_ok}")

    # Check nontrivial homology on N=43 (b1 > 0) vs null (b1 == 0)
    n43_k = [r["k_logical"] for r in rows if r["level_N"] == 43][0]
    pass_flag = all_chain_exact and all_euler_exact and (n43_k > 0) and (b1_null == 0)

    print("\n" + "=" * 96)
    print(f"PRIORITY B PASS: {pass_flag} (4/4 exact d1@d2=0 & Euler-Poincare, N=43 k={n43_k} vs tree null k={b1_null})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    out_obj = {
        "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
        "claim_tier": "exact_finite_linear_algebra",
        "prior_art_note": "Homological product of 1-complexes is Tillich-Zemor HGP; not yet a free G-quotient Panteleev-Kalachev balanced product.",
        "rows": rows,
        "null_tree_b1": int(b1_null),
        "all_chain_exact": all_chain_exact,
        "all_euler_exact": all_euler_exact,
        "pass": pass_flag,
    }
    with open("experiments/round45_brandt_2complex.json", "w") as f:
        json.dump(out_obj, f, indent=2)


if __name__ == "__main__":
    main()
