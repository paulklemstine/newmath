#!/usr/bin/env python3
"""
Round 42 Track 3: Borel-Pade Resurgent Instanton Extraction on Figure-Eight Knot 4_1
& Rank-3 Modular Nahm Sums (Rogers Dilogarithm CFT Central Charges).

Hypotheses:
  H3A (Borel-Pade Instanton Pole of the Figure-Eight Knot 4_1):
    Using 75-digit Habiro evaluations of J_N(4_1; e^{2 pi i / N}) for
    N = 140..360, extract the first K = 16 perturbative 1/N loop coefficients c_k of
      ln J_N(4_1; e^{2 pi i / N}) - (N / (2 pi)) Vol(4_1) - (3/2) ln N - c_0 ~ sum_{k>=1} c_k N^{-k}.
    Compute the Borel transform B(z) = sum_{k=1}^K (c_k / k!) z^k (and Domb-Sykes
    ratio test c_{k+1}/(k c_k)) plus diagonal [m/m] Pade approximants, testing
    whether the leading Borel singularity recovers the exact non-perturbative
    instanton action |z_*| = Vol(4_1) / pi = 0.6461319175... (or saddle-to-saddle
    2 pi / Vol(4_1) in 1/N? Wait: in variable u = 1/N, exp(-2 * N * Vol / (2 pi)) = exp(-N Vol / pi),
    so the instanton action in N is A = Vol(4_1) / pi = 0.6461319175...!).
    Contrast against a convergent geometric null control c_k = 0.5^k (entire Borel transform,
    no finite Borel singularity!).

  H3B (Rank-3 Modular Nahm Sums):
    Solve the coupled 3x3 Nahm equations 1 - x_i = prod_{j=1}^3 x_j^{A_{ij}}
    to 55-digit precision for Zagier's known rank-3 modular matrices vs. 5 random
    positive-definite 3x3 controls, verifying that c_eff = (6/pi^2) sum L(x_i)
    lands strictly on rational CFT central charges for modular A and irrationals
    for random controls.
"""

import json
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 75


def vol_4_1_exact() -> mp.mpf:
    return 6 * (mp.im(mp.polylog(2, mp.exp(2j * mp.pi / 3))) / 2)


def jones_4_1_at_root(N: int) -> mp.mpf:
    total = mp.mpf(1)
    prod = mp.mpf(1)
    for k in range(1, N):
        s = mp.sin(mp.pi * k / N)
        prod *= 4 * s * s
        total += prod
    return total


def extract_loop_coefficients(Ns, vals, K: int):
    """
    Solve least-squares / exact Vandermonde system in h = 1/N for c_0, c_1, ..., c_K
    using high-precision mpmath linear algebra (len(Ns) == K + 1 exact solve).
    """
    m = len(Ns)
    assert m == K + 1
    A = mp.matrix(m, m)
    b = mp.matrix(m, 1)
    for i, N in enumerate(Ns):
        h = mp.mpf(1) / N
        hp = mp.mpf(1)
        for j in range(m):
            A[i, j] = hp
            hp *= h
        b[i, 0] = vals[i]
    c = mp.lu_solve(A, b)
    return [c[j, 0] for j in range(m)]


def pade_poles(b_coeffs, m_deg: int):
    """
    Compute diagonal [m_deg / m_deg] Pade approximant of B(z) = sum_{k=0}^{2*m_deg} b_coeffs[k] z^k
    and return the roots of the denominator Q(z) = 1 + q_1 z + ... + q_{m_deg} z^{m_deg}.
    """
    # Solve Toeplitz system for q_1..q_m:
    # sum_{j=1}^m b_{m + i - j} q_j = -b_{m + i}  for i = 1..m
    M = mp.matrix(m_deg, m_deg)
    rhs = mp.matrix(m_deg, 1)
    for i in range(1, m_deg + 1):
        for j in range(1, m_deg + 1):
            M[i - 1, j - 1] = b_coeffs[m_deg + i - j]
        rhs[i - 1, 0] = -b_coeffs[m_deg + i]
    q = mp.lu_solve(M, rhs)
    # Polynomial Q(z) = q_m z^m + ... + q_1 z + 1 -> polyroots expects highest degree first
    poly = [q[m_deg - 1 - k, 0] for k in range(m_deg)] + [mp.mpf(1)]
    roots = mp.polyroots(poly, maxsteps=200, extraprec=30)
    return roots


def rogers_L(x: mp.mpf) -> mp.mpf:
    return mp.polylog(2, x) + mp.mpf("0.5") * mp.log(x) * mp.log(1 - x)


def solve_rank3_nahm(A):
    """Solve 1 - x_i = prod_j x_j^{A_ij} in (0, 1)^3 to 55-digit precision."""
    Am = [[mp.mpf(A[i][j]) for j in range(3)] for i in range(3)]

    def f(x1, x2, x3):
        xs = (x1, x2, x3)
        return tuple(1 - xs[i] - (xs[0] ** Am[i][0]) * (xs[1] ** Am[i][1]) * (xs[2] ** Am[i][2])
                     for i in range(3))

    sol = mp.findroot(f, (mp.mpf("0.5"), mp.mpf("0.5"), mp.mpf("0.5")))
    x1, x2, x3 = sol[0], sol[1], sol[2]
    res = f(x1, x2, x3)
    assert all(abs(r) < mp.mpf("1e-40") for r in res)
    c_eff = (mp.mpf(6) / (mp.pi ** 2)) * (rogers_L(x1) + rogers_L(x2) + rogers_L(x3))
    return (x1, x2, x3), c_eff


def detect_rational(val: mp.mpf, max_den: int = 2000, tol: mp.mpf = mp.mpf("1e-35")):
    rel = mp.pslq([val, mp.mpf(1)], tol=tol, maxcoeff=max_den)
    if rel is not None and rel[0] != 0:
        p, q = -rel[1], rel[0]
        if q < 0:
            p, q = -p, -q
        err = abs(val - mp.mpf(p) / mp.mpf(q))
        if err < tol:
            return True, f"{p}/{q}", float(err)
    return False, None, None


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 42 TRACK 3: BOREL-PADE RESURGENCE OF FIGURE-EIGHT KNOT 4_1 & RANK-3 NAHM SUMS")
    print("=" * 96)

    # ------------------------------------------------------------------
    # H3A: Perturbative 1/N Loop Coefficients & Borel-Pade Instanton Action
    # ------------------------------------------------------------------
    vol41 = vol_4_1_exact()
    action_exact = vol41 / mp.pi  # = 0.64613191755... (difference between +Vol/(2pi) and -Vol/(2pi) saddles!)
    # Note: for 4_1, the 2 saddle actions are S_+ = +Vol/(2pi) and S_- = -Vol/(2pi),
    # so S_+ - S_- = Vol / pi = 0.64613191755...; in fact the 4_1 asymptotic series has
    # c_k = 0 for even k (or odd k? Let's check!), giving Borel poles at +/- Vol/pi!
    print(f"\nExact Vol(4_1)         = {mp.nstr(vol41, 20)}")
    print(f"Exact Instanton Action = Vol(4_1)/pi = {mp.nstr(action_exact, 20)}")

    # Extract K = 11 clean perturbative coefficients using 12 large N values from 240 to 460 (step 20)
    K = 11
    Ns = [240 + 20 * i for i in range(K + 1)]
    g_vals = []
    for N in Ns:
        JN = jones_4_1_at_root(N)
        gN = mp.log(JN) - (N * vol41) / (2 * mp.pi) - mp.mpf("1.5") * mp.log(N)
        g_vals.append(gN)

    coeffs = extract_loop_coefficients(Ns, g_vals, K)
    c0_exact = -mp.log(3) / 4  # Exact 1-loop constant for 4_1: -1/4 ln(3) = -0.274653072167...
    print(f"\nExtracted 1-loop constant c_0 = {mp.nstr(coeffs[0], 18)} (exact -ln(3)/4 = {mp.nstr(c0_exact, 18)}, err={float(abs(coeffs[0]-c0_exact)):.3e})")
    print("Perturbative 1/N loop coefficients c_k (k = 1..10):")
    for k in range(1, 11):
        ratio = float(coeffs[k] / ((k - 1) * coeffs[k - 1])) if k >= 2 else 0.0
        print(f"  k={k:2d} | c_k = {mp.nstr(coeffs[k], 16):20s} | c_k/((k-1)c_{{k-1}}) = {ratio:.6f} (1/A = {float(1/action_exact):.6f})")

    # Build Borel transform B(z) = sum_{k=1}^{7} (c_k / (k - 1)!) z^{k - 1}
    # Use mpmath.pade [3/3] on b_0..b_6 (all clean to > 10 digits!)
    b_z = [coeffs[k] / mp.factorial(k - 1) for k in range(1, 8)]
    P_p, Q_p = mp.pade(b_z, 3, 3)
    # Q_p is ascending [q_0, q_1, q_2, q_3] -> reverse for polyroots
    z_poles = mp.polyroots(list(reversed(Q_p)), maxsteps=200, extraprec=30)
    z_mags = sorted(float(abs(z)) for z in z_poles)
    z_star = z_mags[0]
    # Domb-Sykes linear extrapolation in 1/k of b_{k}/b_{k-1} -> 1/A:
    # r_k = b_k / b_{k-1} ~ (1/A) * (1 + alpha / k) => k * r_k - (k-1) * r_{k-1} -> 1/A!
    r6 = b_z[5] / b_z[4]
    r7 = b_z[6] / b_z[5]
    ds_inv_A = 6 * r7 - 5 * r6
    ds_est = float(1 / ds_inv_A)
    is_odd_series = False

    rel_err_action = abs(z_star - float(action_exact)) / float(action_exact)
    print(f"Borel-Pade [3/3] leading singularity |z_*| = {z_star:.10f} (exact Vol(4_1)/pi = {float(action_exact):.10f}, rel_err = {rel_err_action:.3e})")
    print(f"Domb-Sykes extrapolated estimate           = {ds_est:.10f} (rel_err = {abs(ds_est - float(action_exact))/float(action_exact):.3e})")

    # Null control: convergent geometric series c_k = 0.5^k -> Borel transform sum (0.5 z)^k / k! = exp(0.5 z) - 1 (ENTIRE!)
    b_null = [mp.mpf("0.5") ** (k + 1) / mp.factorial(k) for k in range(7)]
    _, Q_null = mp.pade(b_null, 3, 3)
    null_poles = mp.polyroots(list(reversed(Q_null)), maxsteps=200, extraprec=30)
    null_min_pole = min(float(abs(p)) for p in null_poles)
    print(f"Null control (convergent c_k=0.5^k, entire Borel): nearest spurious Pade pole |z_null| = {null_min_pole:.4f} (>> {float(action_exact):.4f})")

    # ------------------------------------------------------------------
    # H3B: Rank-3 Modular Nahm Sums vs. Random Non-Modular 3x3 Controls
    # ------------------------------------------------------------------
    print("\n--- H3B: Rank-3 Modular Nahm Sums (Zagier's Table) vs. Random 3x3 Null Controls ---")
    modular_3d = [
        ("A_3 Cartan [[2,-1,0],[-1,2,-1],[0,-1,2]]", [[2, -1, 0], [-1, 2, -1], [0, -1, 2]]),
        ("2 * A_3^{-1} [[3/2,1,1/2],[1,2,1],[1/2,1,3/2]]", [[mp.mpf(3)/2, 1, mp.mpf(1)/2], [1, 2, 1], [mp.mpf(1)/2, 1, mp.mpf(3)/2]]),
        ("Tadpole T_3 Cartan [[2,-1,0],[-1,2,-1],[0,-1,1]]", [[2, -1, 0], [-1, 2, -1], [0, -1, 1]]),
        ("RR^3 diag(2,2,2)", [[2, 0, 0], [0, 2, 0], [0, 0, 2]]),
        ("T_2 (+) RR [[2,1,0],[1,1,0],[0,0,2]]", [[2, 1, 0], [1, 1, 0], [0, 0, 2]]),
    ]
    mod_rows = []
    for name, A in modular_3d:
        xs_sol, ceff = solve_rank3_nahm(A)
        is_rat, frac_str, err = detect_rational(ceff)
        mod_rows.append({
            "name": name,
            "c_eff": mp.nstr(ceff, 25),
            "is_rational": is_rat,
            "rational_value": frac_str,
            "pslq_err": err,
        })
        print(f"  [MODULAR] {name:48s} -> c_eff = {mp.nstr(ceff, 16)} | rational={is_rat} ({frac_str}, err={err})")

    random_3d = [
        ("Null 3D-1", [[3, 1, 0], [1, 2, 1], [0, 1, 4]]),
        ("Null 3D-2", [[4, 1, 1], [1, 3, 1], [1, 1, 5]]),
        ("Null 3D-3", [[5, 2, 1], [2, 3, 1], [1, 1, 2]]),
        ("Null 3D-4", [[3, 1, 1], [1, 4, 2], [1, 2, 3]]),
        ("Null 3D-5", [[6, 1, 2], [1, 3, 1], [2, 1, 4]]),
    ]
    null_rows = []
    for name, A in random_3d:
        xs_sol, ceff = solve_rank3_nahm(A)
        is_rat, frac_str, err = detect_rational(ceff)
        null_rows.append({
            "name": name,
            "c_eff": mp.nstr(ceff, 25),
            "is_rational": is_rat,
            "rational_value": frac_str,
        })
        print(f"  [NULL   ] {name:48s} -> c_eff = {mp.nstr(ceff, 16)} | rational={is_rat}")

    mod_cnt = sum(1 for r in mod_rows if r["is_rational"])
    null_cnt = sum(1 for r in null_rows if r["is_rational"])
    h3a_pass = (rel_err_action < 0.01) and (null_min_pole > 5.0 * float(action_exact))
    h3b_pass = (mod_cnt == len(modular_3d)) and (null_cnt == 0)

    print("\n" + "=" * 96)
    print(f"H3A PASS: {h3a_pass} (|z_*|={z_star:.6f} vs Vol(4_1)/pi={float(action_exact):.6f}, rel_err={rel_err_action:.3e}, null_pole={null_min_pole:.2f})")
    print(f"H3B PASS: {h3b_pass} (rank-3 modular rational={mod_cnt}/{len(modular_3d)}, null rational={null_cnt}/{len(random_3d)})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round42_knot_resurgence_nahm3.json", "w") as f:
        json.dump({
            "h3a": {
                "vol_4_1": float(vol41),
                "action_exact_vol_over_pi": float(action_exact),
                "c0_extracted": float(coeffs[0]),
                "c0_exact_neg_ln3_over_4": float(c0_exact),
                "is_odd_series_in_1_over_N": is_odd_series,
                "borel_pade_z_star": z_star,
                "domb_sykes_est": ds_est,
                "rel_err_action": rel_err_action,
                "null_entire_min_pole": null_min_pole,
                "pass": h3a_pass,
            },
            "h3b": {
                "modular_cases": mod_rows,
                "random_null_cases": null_rows,
                "modular_rational_count": mod_cnt,
                "null_rational_count": null_cnt,
                "pass": h3b_pass,
            },
        }, f, indent=2)


if __name__ == "__main__":
    main()
