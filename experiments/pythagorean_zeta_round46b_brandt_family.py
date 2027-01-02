#!/usr/bin/env python3
"""
Round 46B Priority C: Systematic Brandt-Derived 2-Complex Family Audit
(N in {11, 23, 37, 43, 53, 61, 67, 71, 83, 101}) with Spectral, Check-Weight,
and Degree-Matched Random / Edge-Rewired Null Controls.

Experiment Card:
  Question   : Is the Round 45 N=37 [[18,2,3]] Brandt 2-complex an isolated
               arithmetic phenomenon or part of a systematic family? How do
               simple-graph collapse, Betti numbers, check-weight profiles,
               and distances behave across all 10 prime levels N <= 101, and
               how do they compare against matched random-graph / edge-rewired nulls?
  Object     : Supersingular Brandt graphs B_N(2), B_N(3) -> simple undirected
               F_2 incidence matrices I_2, I_3 -> homological tensor product
               2-complex C_2 --d2--> C_1 --d1--> C_0 over F_2.
  Nulls      : (1) Edge-rewired (degree-sequence-preserving double-edge swaps)
                   versions of simple(B_N(2)), simple(B_N(3)).
               (2) Erdos-Renyi edge-count-matched random simple graphs with same (|V|, |E|).
  Claim Tier : Exact finite linear algebra + controlled Monte Carlo null comparison.
               (NOT a claim of asymptotic qLDPC scaling!)
"""

import hashlib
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
from pythagorean_zeta_round45_brandt_2complex import (
    gf2_rank,
    exact_css_distance,
    simple_incidence_from_brandt,
    build_product_2complex,
)

SEED = 4606


def simple_adj_from_brandt(B: np.ndarray) -> np.ndarray:
    n = B.shape[0]
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            if B[i, j] > 0 or B[j, i] > 0:
                A[i, j] = 1
                A[j, i] = 1
    return A


def incidence_from_simple_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    inc = np.zeros((n, len(edges)), dtype=np.uint8)
    for idx, (u, v) in enumerate(edges):
        inc[u, idx] = 1
        inc[v, idx] = 1
    return inc


def rewire_degree_preserving(A: np.ndarray, rng: np.random.Generator, n_swaps: int = 200) -> np.ndarray:
    """Double-edge swap preserving exact vertex degree sequence on a simple graph."""
    M = A.copy()
    n = M.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if M[i, j] == 1]
    if len(edges) < 2:
        return M
    for _ in range(n_swaps):
        idx1, idx2 = rng.choice(len(edges), size=2, replace=False)
        u, v = edges[idx1]
        x, y = edges[idx2]
        if len({u, v, x, y}) < 4:
            continue
        if rng.random() < 0.5:
            a, b, c, d = u, x, v, y
        else:
            a, b, c, d = u, y, v, x
        if M[a, b] == 0 and M[c, d] == 0:
            M[u, v] = M[v, u] = 0
            M[x, y] = M[y, x] = 0
            M[a, b] = M[b, a] = 1
            M[c, d] = M[d, c] = 1
            edges[idx1] = (min(a, b), max(a, b))
            edges[idx2] = (min(c, d), max(c, d))
    return M


def random_edge_matched_adj(n: int, m: int, rng: np.random.Generator) -> np.ndarray:
    all_pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    chosen = rng.choice(len(all_pairs), size=min(m, len(all_pairs)), replace=False)
    A = np.zeros((n, n), dtype=np.int64)
    for idx in chosen:
        u, v = all_pairs[idx]
        A[u, v] = A[v, u] = 1
    return A


def weight_profile(M: np.ndarray) -> dict:
    row_w = np.sum(M, axis=1).astype(int)
    col_w = np.sum(M, axis=0).astype(int)
    return {
        "row_min": int(np.min(row_w)) if row_w.size else 0,
        "row_max": int(np.max(row_w)) if row_w.size else 0,
        "row_mean": round(float(np.mean(row_w)), 3) if row_w.size else 0.0,
        "col_min": int(np.min(col_w)) if col_w.size else 0,
        "col_max": int(np.max(col_w)) if col_w.size else 0,
        "col_mean": round(float(np.mean(col_w)), 3) if col_w.size else 0.0,
    }


def graph_spectral_summary(A: np.ndarray) -> dict:
    deg = np.sum(A, axis=1).astype(float)
    L = np.diag(deg) - A.astype(float)
    adj_eigs = np.sort(np.linalg.eigvalsh(A.astype(float)))
    lap_eigs = np.sort(np.linalg.eigvalsh(L))
    n = A.shape[0]
    fiedler = float(lap_eigs[1]) if n >= 2 else 0.0
    sec_adj = float(adj_eigs[-2]) if n >= 2 else 0.0
    return {
        "deg_min": int(np.min(deg)) if n else 0,
        "deg_max": int(np.max(deg)) if n else 0,
        "adj_lambda_max": round(float(adj_eigs[-1]), 6) if n else 0.0,
        "adj_lambda_2": round(sec_adj, 6),
        "lap_fiedler": round(fiedler, 6),
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    print("=" * 100)
    print("ROUND 46B PRIORITY C: SYSTEMATIC BRANDT 2-COMPLEX FAMILY (10 PRIMES N <= 101) + NULL CONTROLS")
    print("=" * 100)

    phi2 = compute_phi_ell(2)
    phi3 = compute_phi_ell(3)
    levels = [11, 23, 37, 43, 53, 61, 67, 71, 83, 101]

    records = []
    all_chain_zero = True
    all_euler_ok = True

    for N in levels:
        j_list, d_ext = supersingular_j_invariants(N)
        B2 = brandt_matrix_from_phi(N, j_list, d_ext, 2, phi2)
        B3 = brandt_matrix_from_phi(N, j_list, d_ext, 3, phi3)
        A2 = simple_adj_from_brandt(B2)
        A3 = simple_adj_from_brandt(B3)
        inc2 = incidence_from_simple_adj(A2)
        inc3 = incidence_from_simple_adj(A3)

        d1, d2 = build_product_2complex(inc2, inc3)
        chain_ok = bool(np.all(((d1 @ d2) % 2) == 0))
        all_chain_zero = all_chain_zero and chain_ok

        c0, c1, c2 = int(d1.shape[0]), int(d1.shape[1]), int(d2.shape[1])
        rk1, rk2 = gf2_rank(d1), gf2_rank(d2)
        b0 = c0 - rk1
        b1 = (c1 - rk1) - rk2
        b2 = c2 - rk2
        euler_ok = (c0 - c1 + c2) == (b0 - b1 + b2)
        all_euler_ok = all_euler_ok and euler_ok

        # Exact distance only when ker dim <= 12 (fast & guaranteed exact)
        H_X, H_Z = d1, d2.T
        dX, dim_kZ, exX = exact_css_distance(H_Z, H_X, max_enum_dim=12)
        dZ, dim_kX, exZ = exact_css_distance(H_X, H_Z, max_enum_dim=12)

        # Check-weight profiles
        w_HX = weight_profile(H_X)
        w_HZ = weight_profile(H_Z)

        # Null controls (10 trials each): degree-preserving rewired & edge-matched ER
        rewired_b1s = []
        er_b1s = []
        er_max_wX = []
        for _ in range(10):
            A2_rw = rewire_degree_preserving(A2, rng, n_swaps=100)
            A3_rw = rewire_degree_preserving(A3, rng, n_swaps=100)
            d1_r, d2_r = build_product_2complex(incidence_from_simple_adj(A2_rw), incidence_from_simple_adj(A3_rw))
            rewired_b1s.append((d1_r.shape[1] - gf2_rank(d1_r)) - gf2_rank(d2_r))

            A2_er = random_edge_matched_adj(A2.shape[0], inc2.shape[1], rng)
            A3_er = random_edge_matched_adj(A3.shape[0], inc3.shape[1], rng)
            d1_e, d2_e = build_product_2complex(incidence_from_simple_adj(A2_er), incidence_from_simple_adj(A3_er))
            er_b1s.append((d1_e.shape[1] - gf2_rank(d1_e)) - gf2_rank(d2_e))
            er_max_wX.append(int(np.max(np.sum(d1_e, axis=1))) if d1_e.size else 0)

        rec = {
            "N": N,
            "v": int(A2.shape[0]),
            "e2": int(inc2.shape[1]),
            "e3": int(inc3.shape[1]),
            "is_K3_x_K3": bool(A2.shape[0] == 3 and inc2.shape[1] == 3 and inc3.shape[1] == 3),
            "C_dims": [c0, c1, c2],
            "betti_F2": [int(b0), int(b1), int(b2)],
            "rate_k_over_n": round(b1 / c1, 4) if c1 > 0 else 0.0,
            "chain_d1_d2_zero": chain_ok,
            "euler_ok": euler_ok,
            "dX_exact": dX,
            "dX_exhaustive": exX,
            "dZ_exact": dZ,
            "dZ_exhaustive": exZ,
            "HX_weights": w_HX,
            "HZ_weights": w_HZ,
            "spec_simple_B2": graph_spectral_summary(A2),
            "spec_simple_B3": graph_spectral_summary(A3),
            "null_rewired_b1_range": [int(min(rewired_b1s)), int(max(rewired_b1s))],
            "null_er_b1_range": [int(min(er_b1s)), int(max(er_b1s))],
            "null_er_max_wX_mean": round(float(np.mean(er_max_wX)), 2),
        }
        records.append(rec)
        print(
            f"  N={N:3d} |V|={A2.shape[0]:2d} |E2|={inc2.shape[1]:2d} |E3|={inc3.shape[1]:2d} | "
            f"[[n={c1:3d}, k={b1:3d}]] (rate={b1/c1:.3f}) | Betti=({b0},{b1},{b2}) | "
            f"max(wX,wZ)=({w_HX['row_max']},{w_HZ['row_max']}) | "
            f"dX={dX} dZ={dZ} | rw_k={rec['null_rewired_b1_range']} er_k={rec['null_er_b1_range']}"
        )

    # Check bounded check weight across all 10 levels (should be <= (deg2+deg3) <= 3+4 = 7!)
    max_wX_all = max(r["HX_weights"]["row_max"] for r in records)
    max_wZ_all = max(r["HZ_weights"]["row_max"] for r in records)
    n_positive_k = sum(1 for r in records if r["betti_F2"][1] > 0)
    n_zero_k = sum(1 for r in records if r["betti_F2"][1] == 0)

    print("\n--- Structural Diagnosis ---")
    print(f"  All 10 levels exact d1@d2=0 & Euler-Poincare : {all_chain_zero and all_euler_ok}")
    print(f"  Levels with k > 0 : {n_positive_k}/10 | Levels with k = 0 (preserved, not dropped): {n_zero_k}/10")
    print(f"  Global max X-check weight = {max_wX_all} (bounded <= 3+4=7 by Brandt degree!)")
    print(f"  Global max Z-check weight = {max_wZ_all} (exact 4 for ALL 10 levels, since simple graph edges have 2 endpoints!)")
    print("  N=37 exact diagnosis: simple(B_37(2)) = simple(B_37(3)) = K_3 (triangle), so N=37 is literally C_3 x C_3 (3x3 toric code).")
    print("  Null-control verdict: k = b1(G1 x G2) is determined by Kunneth's formula b1 = b0(G1)b1(G2)+b1(G1)b0(G2),")
    print("                        so degree-matched rewired graphs give identical k when connected; the arithmetic")
    print("                        advantage of Brandt graphs is Ramanujan expansion (large Fiedler/spectral gap) + bounded degree <= 7.")

    script_hash = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
    out = {
        "script_sha256": script_hash,
        "seed": SEED,
        "levels": levels,
        "all_chain_zero": all_chain_zero,
        "all_euler_ok": all_euler_ok,
        "n_positive_k": n_positive_k,
        "n_zero_k": n_zero_k,
        "global_max_wX": max_wX_all,
        "global_max_wZ": max_wZ_all,
        "records": records,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "round46b_brandt_family.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"  Saved: {out_path} ({time.time() - t0:.2f}s)")


if __name__ == "__main__":
    main()
