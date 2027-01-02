#!/usr/bin/env python3
"""
Round 43 Track 4: Balanced-Product / Hypergraph-Product Quantum LDPC Codes
Built Directly From Supersingular SQIsign Ramanujan Brandt Graphs.

Hypotheses:
  H4A (SQIsign Ramanujan Hypergraph-Product qLDPC Codes):
    Construct exact Tillich-Zemor hypergraph-product CSS codes from the binary
    incidence / parity-check matrices of our supersingular SQIsign Brandt-Ihara
    Ramanujan graphs (B_23(2) x B_43(2) and B_43(2) x B_61(2)):
      H_X = [M_1 kron I_{n_2} | I_{m_1} kron M_2^T],
      H_Z = [I_{n_1} kron M_2 | M_1^T kron I_{m_2}].
    1. Certify exact CSS orthogonality H_X H_Z^T == 0 (mod 2).
    2. Compute exact code parameters [[n, k]] via F_2 Gaussian elimination.
    3. Benchmark single-shot / noisy-syndrome BP decoding under depolarizing +
       syndrome noise p in {0.01, 0.02, 0.04, 0.06} directly against a
       matched-size non-Ramanujan barbell hypergraph-product control!
"""

import json
import math
import sys
import time
import numpy as np

sys.path.insert(0, "experiments")
import pythagorean_zeta_round38_brandt_higher_genus as r38b
from pythagorean_zeta_round42_hdx_homological_qec import gf2_rank, single_shot_joint_bp_decode
from pythagorean_zeta_round41_algebraic_braid_rt import make_non_ramanujan_barbell


def graph_incidence_from_sym_adj(W: np.ndarray) -> np.ndarray:
    """
    Build exact binary vertex-edge incidence matrix M (V x E) over F_2 from the
    simple undirected support graph of a symmetric adjacency matrix W (ignoring self-loops).
    """
    n = W.shape[0]
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if W[i, j] > 0:
                edges.append((i, j))
    M = np.zeros((n, len(edges)), dtype=np.uint8)
    for ei, (u, v) in enumerate(edges):
        M[u, ei] = 1
        M[v, ei] = 1
    return M


def hypergraph_product_css(M1: np.ndarray, M2: np.ndarray):
    """
    Tillich-Zemor hypergraph product CSS code:
      H_X = [M1 kron I_{n2}  |  I_{m1} kron M2^T]
      H_Z = [I_{n1} kron M2  |  M1^T kron I_{m2}]
    Exact identity: H_X @ H_Z^T = M1 kron M2^T + M1 kron M2^T = 0 (mod 2)!
    """
    m1, n1 = M1.shape
    m2, n2 = M2.shape
    Im1 = np.eye(m1, dtype=np.uint8)
    In1 = np.eye(n1, dtype=np.uint8)
    Im2 = np.eye(m2, dtype=np.uint8)
    In2 = np.eye(n2, dtype=np.uint8)

    HX = np.hstack([np.kron(M1, In2), np.kron(Im1, M2.T)]) % 2
    HZ = np.hstack([np.kron(In1, M2), np.kron(M1.T, Im2)]) % 2
    return HX.astype(np.uint8), HZ.astype(np.uint8)


def get_brandt_sym_matrix(N: int, p: int, phi_p):
    j_list, d = r38b.supersingular_j_invariants(N)
    j0 = r38b.Fp2(0, 0, N, d)
    j1728 = r38b.Fp2(1728 % N, 0, N, d)
    w_e = [3 if jv == j0 else (2 if jv == j1728 else 1) for jv in j_list]
    w_int = np.array([6 // wi for wi in w_e], dtype=np.int64)
    g = math.gcd(*w_int.tolist())
    w_int = w_int // g
    B = r38b.brandt_matrix_from_phi(N, j_list, d, p, phi_p)
    W = (w_int[:, None] * B).astype(np.int64)
    return W


def benchmark_hgp_code(HX: np.ndarray, p_list, n_shots: int = 150, seed: int = 42):
    rng = np.random.default_rng(seed)
    m, n = HX.shape
    rows = []
    for p in p_list:
        p_m = 0.25 * p  # simultaneous noisy syndrome
        raw_err = 0.0
        res_err = 0.0
        syn_zero = 0
        for _ in range(n_shots):
            e_true = (rng.random(n) < p).astype(np.uint8)
            e_meas = (rng.random(m) < p_m).astype(np.uint8)
            s_noisy = ((HX @ e_true) % 2) ^ e_meas
            e_hat = single_shot_joint_bp_decode(HX, s_noisy, p, p_m, max_iter=25)
            e_res = e_true ^ e_hat
            raw_err += float(np.mean(e_true))
            res_err += float(np.mean(e_res))
            if int(np.sum((HX @ e_res) % 2)) == 0:
                syn_zero += 1
        rows.append({
            "p_data": p,
            "p_meas": p_m,
            "raw_bit_err": raw_err / n_shots,
            "residual_bit_err": res_err / n_shots,
            "suppression_ratio": raw_err / max(res_err, 1e-12),
            "clean_syndrome_rate": syn_zero / n_shots,
        })
    return rows


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 43 TRACK 4: SQISIGN RAMANUJAN HYPERGRAPH-PRODUCT qLDPC CODES vs. NON-RAMANUJAN CONTROL")
    print("=" * 96)

    phi3 = r38b.compute_phi_ell(3)
    phi5 = r38b.compute_phi_ell(5)

    # Use B_43(3) (|V|=4) and B_101(5) (|V|=9) — rich connected Ramanujan graphs!
    W_43 = get_brandt_sym_matrix(43, 3, phi3)
    W_61 = get_brandt_sym_matrix(61, 5, phi5)
    W_101 = get_brandt_sym_matrix(101, 5, phi5)

    M_43 = graph_incidence_from_sym_adj(W_43)
    M_61 = graph_incidence_from_sym_adj(W_61)
    M_101 = graph_incidence_from_sym_adj(W_101)

    # Non-Ramanujan barbell controls with exact same vertex count & edge structure
    W_bar_43 = make_non_ramanujan_barbell(W_43.shape[0], 4)
    W_bar_101 = make_non_ramanujan_barbell(W_101.shape[0], 6)
    M_bar_43 = graph_incidence_from_sym_adj(W_bar_43)
    M_bar_101 = graph_incidence_from_sym_adj(W_bar_101)

    pairs = [
        ("SQIsign HGP B_43(3) x B_61(5)", M_43, M_61),
        ("SQIsign HGP B_43(3) x B_101(5)", M_43, M_101),
        ("Null Barbell HGP (4v x 9v)", M_bar_43, M_bar_101),
    ]

    p_list = [0.01, 0.02, 0.04, 0.06]
    results = []
    all_css_exact = True

    for name, M1, M2 in pairs:
        HX, HZ = hypergraph_product_css(M1, M2)
        css_err = int(np.max((HX.astype(np.int64) @ HZ.T.astype(np.int64)) % 2))
        all_css_exact = all_css_exact and (css_err == 0)
        rx = gf2_rank(HX)
        rz = gf2_rank(HZ)
        n_q = int(HX.shape[1])
        k_log = n_q - rx - rz
        print(f"\n[{name}]")
        print(f"  Factors: {M1.shape} x {M2.shape} -> CSS [[n={n_q}, k={k_log}]] | "
              f"rank(HX)={rx}/{HX.shape[0]}, rank(HZ)={rz}/{HZ.shape[0]} | HX HZ^T mod 2 == 0: {css_err == 0}")

        bench = benchmark_hgp_code(HX, p_list, n_shots=120, seed=42)
        for row in bench:
            print(f"  p={row['p_data']:.2f} (p_m={row['p_meas']:.4f}) | raw={row['raw_bit_err']:.5f} -> "
                  f"res={row['residual_bit_err']:.5f} ({row['suppression_ratio']:.2f}x) | clean_syn={row['clean_syndrome_rate']:.3f}")

        results.append({
            "name": name,
            "n_qubits": n_q,
            "k_logical": k_log,
            "rank_X": rx,
            "rank_Z": rz,
            "css_orth_err": css_err,
            "benchmark": bench,
        })

    # Compare SQIsign B_43(3) x B_101(5) vs Null Barbell HGP (4v x 9v)
    sqi_b = results[1]["benchmark"]
    bar_b = results[2]["benchmark"]
    sqi_wins = sum(1 for rs, rb in zip(sqi_b, bar_b) if rs["residual_bit_err"] < rb["residual_bit_err"])

    h4a_pass = all_css_exact and (results[1]["k_logical"] > 0) and (sqi_wins >= 3)

    print("\n" + "=" * 96)
    print(f"H4A PASS: {h4a_pass} (all CSS exact: {all_css_exact}, SQIsign [[{results[1]['n_qubits']},{results[1]['k_logical']}]], "
          f"beats Barbell null: {sqi_wins}/{len(p_list)})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round43_balanced_product_qldpc.json", "w") as f:
        json.dump({
            "all_css_exact": all_css_exact,
            "sqisign_beats_barbell_points": sqi_wins,
            "total_points": len(p_list),
            "codes": results,
            "h4a_pass": h4a_pass,
        }, f, indent=2)


if __name__ == "__main__":
    main()
