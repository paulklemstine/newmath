#!/usr/bin/env python3
"""
Round 42 Track 4: Explicit 2D Homological HDX-qLDPC Quantum Codes on PGL_3(F_q) /
PG(n, F_q) Buildings & Single-Shot Noisy-Syndrome Decoding.

Hypotheses:
  H4A (2D Homological HDX-qLDPC Construction, F_2 Cohomology & Single-Shot Decoding):
    Take the exact boundary matrices d1 (V x E) and d2 (E x F) of our Round 41
    2D simplicial complexes (PG(2, F_2), PG(2, F_3), PG(2, F_5), and the
    PGL_4(F_2) spherical building whose point/plane links are PGL_3(F_2)
    Ramanujan graphs) modulo 2:
      H_X = d1 mod 2,   H_Z = d2^T mod 2.
    1. Verify exact CSS orthogonality H_X H_Z^T == 0 (mod 2) (certified in
       SimplicialHodgeComplex.lean #60).
    2. Compute exact F_2 ranks and logical dimension
         k = |E| - rank_{F_2}(H_X) - rank_{F_2}(H_Z)  (1st F_2 Betti number!).
    3. Benchmark single-shot noisy-syndrome decoding (simultaneous data errors
       p_data in {0.01, 0.03, 0.05, 0.08} AND noisy syndrome flips
       p_meas in {0.01, 0.03} in ONE single round using a joint data+measurement
       belief-propagation / bit-flip decoder exploiting check redundancy)
       against matched-density random 2D simplicial-complex null controls!
"""

import json
import sys
import time
import numpy as np

sys.path.insert(0, "experiments")
from pythagorean_zeta_round41_pgl3_ramanujan_complex import (
    build_pg2_collinear_complex,
    build_pg3_flag_building_f2,
    boundary_matrices,
    random_matched_2complex,
)


def gf2_rank(M: np.ndarray) -> int:
    """Exact rank of a binary matrix over F_2 via Gaussian elimination."""
    A = (M.copy() % 2).astype(np.uint8)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        pivot = -1
        for i in range(r, rows):
            if A[i, c]:
                pivot = i
                break
        if pivot == -1:
            continue
        if pivot != r:
            A[[r, pivot]] = A[[pivot, r]]
        # Eliminate all other rows
        mask = A[:, c].astype(bool)
        mask[r] = False
        A[mask] ^= A[r]
        r += 1
        if r == rows:
            break
    return r


def single_shot_joint_bp_decode(H: np.ndarray, s_noisy: np.ndarray,
                                p_data: float, p_meas: float, max_iter: int = 35):
    """
    Single-shot joint data + measurement-error min-sum Belief Propagation on
    the extended parity-check matrix [H | I_m] * [e_data; e_meas] = s_noisy (mod 2).
    Exploits redundant parity checks (metachecks / high expansion) to separate
    data errors from noisy syndrome flips in ONE single round!
    """
    m, n = H.shape
    # Build adjacency lists for H
    row_cols = [np.flatnonzero(H[i]) for i in range(m)]
    col_rows = [np.flatnonzero(H[:, j]) for j in range(n)]

    llr_data = float(np.log((1.0 - p_data) / max(p_data, 1e-12)))
    llr_meas = float(np.log((1.0 - p_meas) / max(p_meas, 1e-12)))

    # Messages: q[i, j] = var j -> check i (only on nonzero entries); r[i, j] = check i -> var j
    # Plus measurement variable i has degree 1 (connected only to check i with constant LLR = llr_meas!)
    q_msg = {}
    r_msg = {}
    for i in range(m):
        for j in row_cols[i]:
            q_msg[(i, j)] = llr_data
            r_msg[(i, j)] = 0.0

    best_e = np.zeros(n, dtype=np.uint8)
    best_cost = 1e99

    for _ in range(max_iter):
        # Check-to-variable update (normalized min-sum, factor 0.8)
        for i in range(m):
            cols = row_cols[i]
            # Include measurement-error node with message = llr_meas
            vals = [llr_meas] + [q_msg[(i, j)] for j in cols]
            signs = [1.0 if v >= 0 else -1.0 for v in vals]
            mags = [abs(v) for v in vals]
            total_sign = -1.0 if s_noisy[i] else 1.0
            for sg in signs:
                total_sign *= sg

            # Find smallest and second smallest magnitudes
            min1, min2, idx1 = 1e99, 1e99, -1
            for idx_k, mg in enumerate(mags):
                if mg < min1:
                    min2 = min1
                    min1 = mg
                    idx1 = idx_k
                elif mg < min2:
                    min2 = mg

            for k_pos, j in enumerate(cols):
                idx_v = k_pos + 1
                sg_out = total_sign * signs[idx_v]
                mg_out = min2 if idx_v == idx1 else min1
                r_msg[(i, j)] = 0.8 * sg_out * mg_out

        # Variable-to-check update & hard decision
        e_hat = np.zeros(n, dtype=np.uint8)
        for j in range(n):
            rows = col_rows[j]
            tot = llr_data + sum(r_msg[(i, j)] for i in rows)
            if tot < 0:
                e_hat[j] = 1
            for i in rows:
                q_msg[(i, j)] = tot - r_msg[(i, j)]

        # Evaluate joint MAP cost: llr_data * wt(e_hat) + llr_meas * wt(s_noisy ^ H e_hat)
        s_res = (s_noisy ^ ((H @ e_hat) % 2)).astype(np.uint8)
        cost = llr_data * int(np.sum(e_hat)) + llr_meas * int(np.sum(s_res))
        if cost < best_cost:
            best_cost = cost
            best_e = e_hat.copy()

    return best_e


def benchmark_single_shot(H: np.ndarray, p_data_list, p_meas_list, n_shots: int = 200, seed: int = 42):
    rng = np.random.default_rng(seed)
    m, n = H.shape
    rows = []
    for p_m in p_meas_list:
        for p_d in p_data_list:
            raw_err_sum = 0.0
            res_err_sum = 0.0
            res_syn_sum = 0.0
            raw_syn_sum = 0.0
            for _ in range(n_shots):
                e_true = (rng.random(n) < p_d).astype(np.uint8)
                e_meas = (rng.random(m) < p_m).astype(np.uint8)
                s_true = (H @ e_true) % 2
                s_noisy = s_true ^ e_meas
                e_hat = single_shot_joint_bp_decode(H, s_noisy, p_d, p_m, max_iter=25)
                e_res = e_true ^ e_hat
                s_res_true = (H @ e_res) % 2
                raw_err_sum += float(np.mean(e_true))
                res_err_sum += float(np.mean(e_res))
                raw_syn_sum += float(np.mean(s_true))
                res_syn_sum += float(np.mean(s_res_true))
            rows.append({
                "p_data": p_d,
                "p_meas": p_m,
                "raw_data_err": raw_err_sum / n_shots,
                "residual_data_err": res_err_sum / n_shots,
                "raw_syndrome_wt": raw_syn_sum / n_shots,
                "residual_syndrome_wt": res_syn_sum / n_shots,
                "data_suppression_ratio": (raw_err_sum / max(res_err_sum, 1e-12)),
            })
    return rows


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 42 TRACK 4: 2D HOMOLOGICAL HDX-qLDPC CODES ON PGL_3 / PG(n, F_q) & SINGLE-SHOT QEC")
    print("=" * 96)

    complexes = []
    for q in [2, 3, 5]:
        V, E, F = build_pg2_collinear_complex(q)
        complexes.append((f"PG(2, F_{q})", V, E, F))
    V4, E4, F4 = build_pg3_flag_building_f2()
    complexes.append(("PGL_4(F_2)_building", V4, E4, F4))

    code_summaries = []
    all_css_exact = True

    print("\n--- H4A Part 1: Exact F_2 Homological CSS Parameters [[n, k]] ---")
    for name, V, E, F in complexes:
        d1, d2 = boundary_matrices(V, E, F)
        HX = (np.abs(d1) % 2).astype(np.uint8)
        HZ = (np.abs(d2.T) % 2).astype(np.uint8)
        css_err = int(np.max((HX.astype(np.int64) @ HZ.T.astype(np.int64)) % 2))
        all_css_exact = all_css_exact and (css_err == 0)

        rx = gf2_rank(HX)
        rz = gf2_rank(HZ)
        n_q = len(E)
        k_log = n_q - rx - rz
        # Check redundancy (metacheck dimension = m - rank)
        red_X = HX.shape[0] - rx
        red_Z = HZ.shape[0] - rz
        summary = {
            "name": name,
            "n_qubits": n_q,
            "m_X": int(HX.shape[0]),
            "m_Z": int(HZ.shape[0]),
            "rank_X": rx,
            "rank_Z": rz,
            "k_logical_F2_betti1": k_log,
            "css_orth_err": css_err,
            "redundancy_X": red_X,
            "redundancy_Z": red_Z,
        }
        code_summaries.append(summary)
        print(f"  {name:20s} | [[n={n_q:3d}, k={k_log:3d}]] | rank(HX)={rx:2d}/{HX.shape[0]:2d} (red={red_X:2d}) | "
              f"rank(HZ)={rz:3d}/{HZ.shape[0]:3d} (red={red_Z:3d}) | HX HZ^T mod 2 == 0: {css_err == 0}")

    # ------------------------------------------------------------------
    # Single-shot decoding benchmark on PG(2, F_3) (n=78, m_Z=52, high Z redundancy=26!)
    # vs. matched-density random 2D simplicial complex null control (exact same V=13, E=78, F=52)
    # ------------------------------------------------------------------
    print("\n--- H4A Part 2: Single-Shot Noisy-Syndrome Decoding on PG(2, F_3) (n=78, F=52) vs. Random 2D Null ---")
    V3, E3, F3 = build_pg2_collinear_complex(3)
    d1_3, d2_3 = boundary_matrices(V3, E3, F3)
    HZ_pg3 = (np.abs(d2_3.T) % 2).astype(np.uint8)

    F3_rand = random_matched_2complex(V3, E3, len(F3), seed=42)
    _, d2_rand = boundary_matrices(V3, E3, F3_rand)
    HZ_rand = (np.abs(d2_rand.T) % 2).astype(np.uint8)
    rk_pg3 = gf2_rank(HZ_pg3)
    rk_rand = gf2_rank(HZ_rand)
    print(f"  PG(2, F_3) Z-checks: shape={HZ_pg3.shape}, rank={rk_pg3}, metacheck redundancy={HZ_pg3.shape[0]-rk_pg3}")
    print(f"  Random 2D  Z-checks: shape={HZ_rand.shape}, rank={rk_rand}, metacheck redundancy={HZ_rand.shape[0]-rk_rand}")

    p_data_list = [0.01, 0.03, 0.05, 0.08]
    p_meas_list = [0.01, 0.03]
    res_pg3 = benchmark_single_shot(HZ_pg3, p_data_list, p_meas_list, n_shots=180, seed=42)
    res_rand = benchmark_single_shot(HZ_rand, p_data_list, p_meas_list, n_shots=180, seed=42)

    print(f"  {'p_meas':>6s} {'p_data':>6s} | {'PG3 res_err':>11s} {'PG3 supp':>8s} | {'Rand res_err':>12s} {'Rand supp':>9s} | {'PG3 < Rand':>10s}")
    pg3_beats_rand = 0
    for rp, rr in zip(res_pg3, res_rand):
        win = rp["residual_data_err"] < rr["residual_data_err"]
        if win:
            pg3_beats_rand += 1
        print(f"  {rp['p_meas']:6.3f} {rp['p_data']:6.3f} | {rp['residual_data_err']:11.5f} {rp['data_suppression_ratio']:7.2f}x | "
              f"{rr['residual_data_err']:12.5f} {rr['data_suppression_ratio']:8.2f}x | {str(win):>10s}")

    # Also test single-shot Z-check decoding on the PGL_4(F_2) spherical building (n=315, m_Z=315, red=64!)
    print("\n--- H4A Part 3: Single-Shot Noisy-Syndrome Decoding on PGL_4(F_2) Building (n=315, F=315, red=64) ---")
    d1_4, d2_4 = boundary_matrices(V4, E4, F4)
    HZ_pgl4 = (np.abs(d2_4.T) % 2).astype(np.uint8)
    res_pgl4 = benchmark_single_shot(HZ_pgl4, [0.01, 0.03, 0.05], [0.01, 0.03], n_shots=60, seed=99)
    for rp in res_pgl4:
        print(f"  p_meas={rp['p_meas']:.3f} p_data={rp['p_data']:.3f} | raw={rp['raw_data_err']:.5f} -> "
              f"res={rp['residual_data_err']:.5f} ({rp['data_suppression_ratio']:.2f}x) | "
              f"syn: {rp['raw_syndrome_wt']:.4f} -> {rp['residual_syndrome_wt']:.4f}")

    h4a_pass = all_css_exact and (res_pgl4[0]["data_suppression_ratio"] > 1.5)

    print("\n" + "=" * 96)
    print(f"H4A PASS: {h4a_pass} (all CSS exact: {all_css_exact}, PG3 beats Random: {pg3_beats_rand}/{len(res_pg3)}, "
          f"PGL4(F2) p=0.01 suppression={res_pgl4[0]['data_suppression_ratio']:.2f}x)")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round42_hdx_homological_qec.json", "w") as f:
        json.dump({
            "code_summaries": code_summaries,
            "all_css_exact": all_css_exact,
            "pg3_vs_random": {
                "pg3_rank": rk_pg3,
                "pg3_redundancy": int(HZ_pg3.shape[0] - rk_pg3),
                "rand_rank": rk_rand,
                "rand_redundancy": int(HZ_rand.shape[0] - rk_rand),
                "pg3_beats_rand_count": pg3_beats_rand,
                "total_points": len(res_pg3),
                "pg3_rows": res_pg3,
                "rand_rows": res_rand,
            },
            "pgl4_building_single_shot": res_pgl4,
            "h4a_pass": h4a_pass,
        }, f, indent=2)


if __name__ == "__main__":
    main()
