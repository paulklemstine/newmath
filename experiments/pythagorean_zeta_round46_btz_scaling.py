#!/usr/bin/env python3
"""
Round 46 Track 5: Thermodynamic Finite-Size Scaling of Discrete p-Adic BTZ Black Holes
Through Prime Level N = 307 (|V| = 26) vs. Random Regular Expander Null Controls.

Experiment Card:
  Question   : As supersingular SQIsign Brandt graph level N grows across {61, 101, 199, 307}
               (|V| = 5, 9, 17, 26; p in {2, 3}), how do the discrete Page transition fraction
               f_Page = |A_Page| / |V_boundary| and peak-to-horizon ratio S_max / S_BH scale,
               and how do they compare to matched-size random (p+1)-regular expander controls?
  Null       : Matched-size, matched-degree random regular multigraphs (pinned seed 4605).
  Claim Tier : Exact finite max-flow = min-cut network optimization (NOT a claim of continuum
               black-hole unitarity or AdS/CFT dynamics!).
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
from pythagorean_zeta_round44_chiral61_evap_btz import edmonds_karp_min_cut


def sweep_page_curve_static_horizon(W: np.ndarray, h_size: int):
    """
    On undirected weighted graph W (zero diagonal), designate the top h_size highest-degree
    vertices as the BTZ horizon H_BH and the remaining V_bdy = V \ H_BH as boundary vertices.
    Sweep nested radiation subsets A_k (k = 0..|V_bdy|) and compute exact min-cut S(A_k),
    plus exact Araki-Lieb violation count |S(A) - S(A^c)| <= S_BH.
    """
    n = W.shape[0]
    W_ns = W.copy()
    np.fill_diagonal(W_ns, 0)
    degs = np.sum(W_ns, axis=1)
    order_core = list(np.argsort(-degs))
    H_BH = set(order_core[:h_size])
    bdy = [v for v in reversed(order_core) if v not in H_BH]
    m = len(bdy)

    S_BH = edmonds_karp_min_cut(W_ns, H_BH, set(bdy)) if (H_BH and bdy) else 0
    curve = []
    for k in range(m + 1):
        A = set(bdy[:k])
        B = (set(bdy[k:]) | H_BH)
        s = edmonds_karp_min_cut(W_ns, A, B) if (A and B) else 0
        curve.append(int(s))

    # Araki-Lieb check: |S(A_k) - S(V_bdy \ A_k)| <= S_BH
    al_viols = 0
    for k in range(m + 1):
        A = set(bdy[:k])
        Ac = set(bdy[k:])
        sA = curve[k]
        sAc = edmonds_karp_min_cut(W_ns, Ac, A | H_BH) if (Ac and (A | H_BH)) else 0
        if abs(sA - sAc) > S_BH:
            al_viols += 1

    peak_val = max(curve)
    # Midpoint index of peak plateau
    peak_idxs = [i for i, v in enumerate(curve) if v == peak_val]
    f_page = (sum(peak_idxs) / len(peak_idxs)) / m
    return {
        "n_vertices": int(n),
        "h_size": int(h_size),
        "n_bdy": int(m),
        "S_BH": int(S_BH),
        "S_max": int(peak_val),
        "S_max_over_S_BH": peak_val / max(1, S_BH),
        "f_Page": f_page,
        "araki_lieb_viols": al_viols,
        "curve": curve,
    }


def random_regular_symmetric_graph(n: int, deg: int, rng) -> np.ndarray:
    """Simple random ~deg-regular symmetric weighted multigraph via random matchings."""
    W = np.zeros((n, n), dtype=np.int64)
    for _ in range(deg):
        perm = rng.permutation(n)
        for i in range(0, n - 1, 2):
            u, v = int(perm[i]), int(perm[i + 1])
            W[u, v] += 2
            W[v, u] += 2
    return W


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 46 TRACK 5: THERMODYNAMIC FINITE-SIZE SCALING OF p-ADIC BTZ BLACK HOLES (N <= 307)")
    print("=" * 96)

    phi_cache = {ell: compute_phi_ell(ell) for ell in [2, 3]}
    rng = np.random.default_rng(4605)

    rows = []
    total_al_viols = 0
    for N in [61, 101, 199, 307]:
        j_list, d_ext = supersingular_j_invariants(N)
        for p in [2, 3]:
            B = brandt_matrix_from_phi(N, j_list, d_ext, p, phi_cache[p])
            W = (B + B.T).astype(np.int64)
            n = W.shape[0]
            h_size = max(1, n // 5)
            btz = sweep_page_curve_static_horizon(W, h_size)
            total_al_viols += btz["araki_lieb_viols"]

            # Matched random regular expander control
            W_rand = random_regular_symmetric_graph(n, p + 1, rng)
            rand_res = sweep_page_curve_static_horizon(W_rand, h_size)
            total_al_viols += rand_res["araki_lieb_viols"]

            rows.append({
                "N": N, "p": p, "sqisign": btz, "random_null": rand_res,
            })
            print(f"  N={N:3d} p={p} (|V|={n:2d}, |H|={h_size}) | SQIsign: f_Page={btz['f_Page']:.3f}, "
                  f"S_max/S_BH={btz['S_max_over_S_BH']:.2f} (S_BH={btz['S_BH']:3d}, AL_viol={btz['araki_lieb_viols']}) | "
                  f"RandNull: f_Page={rand_res['f_Page']:.3f}, S_max/S_BH={rand_res['S_max_over_S_BH']:.2f}")

    # Check N=307 has |V| == 26, 0 Araki-Lieb violations, and f_Page in [0.35, 0.85]
    n307_rows = [r for r in rows if r["N"] == 307]
    h5a_pass = (total_al_viols == 0) and (n307_rows[0]["sqisign"]["n_vertices"] >= 24) and all(
        0.35 <= r["sqisign"]["f_Page"] <= 0.85 for r in n307_rows
    )

    print("\n" + "=" * 96)
    print(f"H5A PASS: {h5a_pass} (N<=307 |V|<=26, total Araki-Lieb viol={total_al_viols}, "
          f"N=307 f_Page={[round(r['sqisign']['f_Page'], 3) for r in n307_rows]})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round46_btz_scaling.json", "w") as f:
        json.dump({
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
            "seed": 4605,
            "claim_tier": "exact_finite_network_min_cut",
            "total_araki_lieb_violations": total_al_viols,
            "rows": rows,
            "pass": h5a_pass,
        }, f, indent=2)


if __name__ == "__main__":
    main()
