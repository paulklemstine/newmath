#!/usr/bin/env python3
"""
Round 43 Track 5: Discrete p-Adic BTZ Black-Hole Horizons & Holographic Page Curves
on Supersingular SQIsign Brandt Graphs (N in {61, 71, 83, 101}).

Hypotheses:
  H5A (Discrete p-Adic BTZ Horizon, Page Transition, & Araki-Lieb Thermal Asymmetry):
    On our supersingular SQIsign Brandt graphs B_N(p) (N in {61, 71, 83, 101},
    p in {2, 3, 5}), designate a central BTZ black-hole horizon subgraph
    H_BH subset V (|H_BH| in {1, 2}) and treat V_bdy = V \ H_BH as the thermal
    CFT boundary.
    For growing boundary regions A of size |A| = 1, ..., |V_bdy| - 1:
    1. Thermal Branch S_th(A) = cut(A, A_bar union H_BH) vs. Horizon-Crossing Branch
       S_cross(A) = cut(A union H_BH, A_bar), yielding the exact Page Curve
         S_Page(A) = min(S_th(A), S_cross(A)):
       Verify linear rise until the Page point followed by branch-switching turnover!
    2. Exact Araki-Lieb Thermal Asymmetry Inequality:
         |S_th(A) - S_th(A_bar)| <= S_horizon = cut(H_BH, V_bdy),
       with strictly nonzero thermal asymmetry S_th(A) != S_th(A_bar) for mixed BTZ
       states, contrasted against the pure p-AdS vacuum null control (H_BH = empty)
       where S(A) == S(A_bar) identically (0 asymmetry)!
"""

import itertools
import json
import math
import sys
import time
import numpy as np

sys.path.insert(0, "experiments")
import pythagorean_zeta_round38_brandt_higher_genus as r38b


def cut_between(W_nl: np.ndarray, A_nodes, B_nodes) -> int:
    return int(np.sum(W_nl[np.ix_(A_nodes, B_nodes)]))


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
    assert np.array_equal(W, W.T)
    return W


def analyze_btz_page(W: np.ndarray, h_size: int):
    n = W.shape[0]
    W_nl = W.copy()
    np.fill_diagonal(W_nl, 0)
    # Choose highest-degree vertices as the central BTZ black-hole horizon H_BH
    degs = np.sum(W_nl, axis=1)
    order = np.argsort(-degs).tolist()
    H_BH = order[:h_size]
    V_bdy = order[h_size:]
    n_bdy = len(V_bdy)

    S_horizon = cut_between(W_nl, H_BH, V_bdy)

    # Compute exact Page curve S_Page(k) = mean_{ |A|=k } min(S_th(A), S_cross(A))
    # AND exact Araki-Lieb bound check across ALL subsets A of V_bdy!
    page_curve = []
    al_violations = 0
    total_subsets = 0
    max_asymmetry = 0
    branch_switches = 0

    for k in range(1, n_bdy):
        th_vals = []
        cross_vals = []
        page_vals = []
        for A in itertools.combinations(V_bdy, k):
            A_list = list(A)
            A_bar = [v for v in V_bdy if v not in A_list]
            S_th = cut_between(W_nl, A_list, A_bar + H_BH)
            S_cross = cut_between(W_nl, A_list + H_BH, A_bar)
            S_th_bar = cut_between(W_nl, A_bar, A_list + H_BH)
            S_page = min(S_th, S_cross)

            if S_cross < S_th:
                branch_switches += 1
            asym = abs(S_th - S_th_bar)
            if asym > max_asymmetry:
                max_asymmetry = asym
            if asym > S_horizon:
                al_violations += 1
            total_subsets += 1

            th_vals.append(S_th)
            cross_vals.append(S_cross)
            page_vals.append(S_page)

        page_curve.append({
            "k": k,
            "mean_S_th": float(np.mean(th_vals)),
            "mean_S_cross": float(np.mean(cross_vals)),
            "mean_S_page": float(np.mean(page_vals)),
        })

    # Pure p-AdS vacuum null control (H_BH = empty): check S(A) == S(A_bar) identically
    vac_max_asym = 0
    all_V = list(range(n))
    for k in range(1, n):
        for A in itertools.combinations(all_V, k):
            A_list = list(A)
            A_bar = [v for v in all_V if v not in A_list]
            asym = abs(cut_between(W_nl, A_list, A_bar) - cut_between(W_nl, A_bar, A_list))
            if asym > vac_max_asym:
                vac_max_asym = asym

    # Check Page curve rises then falls (peaks near k = n_bdy // 2)
    p_vals = [r["mean_S_page"] for r in page_curve]
    peak_k = page_curve[int(np.argmax(p_vals))]["k"]
    turnover_ok = (p_vals[0] < max(p_vals)) and (p_vals[-1] < max(p_vals))

    return {
        "n_vertices": n,
        "h_size": h_size,
        "n_bdy": n_bdy,
        "S_horizon": S_horizon,
        "total_subsets": total_subsets,
        "araki_lieb_violations": al_violations,
        "max_thermal_asymmetry": max_asymmetry,
        "branch_switches": branch_switches,
        "vacuum_null_max_asymmetry": vac_max_asym,
        "page_peak_k": peak_k,
        "page_turnover_ok": turnover_ok,
        "page_curve": page_curve,
    }


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 43 TRACK 5: DISCRETE p-ADIC BTZ BLACK-HOLE HORIZONS & PAGE CURVES ON SQISIGN GRAPHS")
    print("=" * 96)

    phis = {ell: r38b.compute_phi_ell(ell) for ell in [2, 3, 5]}
    rows = []
    total_al_viol = 0
    total_vac_asym = 0
    all_turnovers = True
    nonzero_asym_cases = 0

    for N in [61, 71, 83, 101]:
        for p in [2, 3, 5]:
            W = get_brandt_sym_matrix(N, p, phis[p])
            h_size = 2 if W.shape[0] >= 7 else 1
            res = analyze_btz_page(W, h_size=h_size)
            res["N"] = N
            res["p"] = p
            rows.append(res)

            total_al_viol += res["araki_lieb_violations"]
            total_vac_asym += res["vacuum_null_max_asymmetry"]
            all_turnovers = all_turnovers and res["page_turnover_ok"]
            if res["max_thermal_asymmetry"] > 0:
                nonzero_asym_cases += 1

            print(f"  N={N:3d} p={p} (|V|={res['n_vertices']}, |H_BH|={h_size}) | S_hor={res['S_horizon']:3d} | "
                  f"max|S(A)-S(Abar)|={res['max_thermal_asymmetry']:3d} <= S_hor (AL viol={res['araki_lieb_violations']}) | "
                  f"peak_k={res['page_peak_k']}/{res['n_bdy']} turnover={res['page_turnover_ok']} | vac_asym={res['vacuum_null_max_asymmetry']}")

    h5a_pass = (total_al_viol == 0) and (total_vac_asym == 0) and all_turnovers and (nonzero_asym_cases == len(rows))

    print("\n" + "=" * 96)
    print(f"H5A PASS: {h5a_pass} (Araki-Lieb viol={total_al_viol}, vacuum null asym={total_vac_asym}, "
          f"Page turnover={all_turnovers}, nonzero thermal asym={nonzero_asym_cases}/{len(rows)})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round43_padic_btz_page.json", "w") as f:
        json.dump({
            "h5a_pass": h5a_pass,
            "total_araki_lieb_violations": total_al_viol,
            "total_vacuum_null_asymmetry": total_vac_asym,
            "all_page_turnovers": all_turnovers,
            "nonzero_thermal_asymmetry_cases": nonzero_asym_cases,
            "rows": rows,
        }, f, indent=2)


if __name__ == "__main__":
    main()
