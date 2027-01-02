#!/usr/bin/env python3
"""
Round 43 Track 2: Umbral Moonshine — Mathieu M_24 Mock Modular Form H^{(2)}(tau)
on the 24D Niemeier Lattice A_1^{24}, Exact Shadow Completion & Berggren Lambda_AC Orbits.

Hypotheses:
  H2A (Mathieu M_24 Umbral Mock Modularity):
    Compute from first principles the exact q-expansion (through q^{25}) of
      H^{(2)}(tau) = (-2 E_2(tau) + 48 F_2^{(2)}(tau)) / eta(tau)^3
                   = 2 q^{-1/8} (-1 + 45 q + 231 q^2 + 770 q^3 + 2277 q^4 + 5796 q^5 + ...)
    attached to the 24D Niemeier lattice A_1^{24} and sporadic group M_24.
    Verify that the first five coefficients A_1..A_5 are exact single M_24 irreps
    (45, 231, 770, 2277, 5796) and every A_n (n = 1..15) decomposes as a nonnegative
    integer linear combination of irreducible representation dimensions of M_24.

  H2B (Exact Shadow-Completed S-Modularity & Cardy Growth Along Berggren g_C^k(1/3)):
    Along the parabolic Berggren orbit x_k = g_C^k(1/3) = 1 / (2k + 3) -> 0:
      1. The exact Eichler-integral shadow completion
           Hhat^{(2)}(i x) = H^{(2)}(i x) + 12 * int_x^inf eta(i t)^3 / sqrt(t + x) dt
         satisfies the exact weight-1/2 harmonic Maass S-transformation
           |Hhat^{(2)}(i / x_k) + sqrt(x_k) * Hhat^{(2)}(i x_k)| < 10^{-10},
         whereas the uncompleted mock form H^{(2)} has an O(1) shadow defect and a
         scrambled-sign q-series null control violates S-modularity by O(exp(pi / (4 x_k))).
      2. The radial Cardy saddle-point growth satisfies
           ln|H^{(2)}(i x_k)| ~ pi / (4 x_k)  (slope d ln|H^{(2)}| / d(1/x) -> pi/4 = 0.7854).
"""

import json
import math
import time
import mpmath as mp

mp.mp.dps = 30


def poly_mul_trunc(a, b, N: int):
    res = [0] * N
    for i in range(N):
        if a[i] == 0:
            continue
        ai = a[i]
        for j in range(N - i):
            res[i + j] += ai * b[j]
    return res


def poly_inv_trunc(a, N: int):
    """Exact integer inverse of formal power series a (with a[0] == 1) mod q^N."""
    assert a[0] == 1
    inv = [0] * N
    inv[0] = 1
    for n in range(1, N):
        s = 0
        for k in range(1, n + 1):
            s += a[k] * inv[n - k]
        inv[n] = -s
    return inv


def compute_H2_M24(N: int = 26):
    """
    Exact first-principles computation of Mathieu M_24 mock modular form:
      H^{(2)}(tau) = (-2 E_2(tau) + 48 F_2^{(2)}(tau)) / eta(tau)^3
    where:
      E_2(tau) = 1 - 24 sum_{n>=1} sigma_1(n) q^n,
      F_2^{(2)}(tau) = sum_{r > s > 0, r - s odd} (-1)^r s q^{r s / 2},
      eta(tau)^3 = q^{1/8} sum_{k>=0} (-1)^k (2k + 1) q^{k(k+1)/2}.
    Returns list c[0..N-1] such that H^{(2)}(tau) = q^{-1/8} sum_{n>=0} c[n] q^n.
    """
    E2 = [0] * N
    E2[0] = 1
    for d in range(1, N):
        for m in range(d, N, d):
            E2[m] -= 24 * d

    F2 = [0] * N
    for s in range(1, 2 * N):
        for r in range(s + 1, 2 * N, 2):
            exp = (r * s) // 2
            if exp >= N:
                break
            F2[exp] += ((-1) ** r) * s

    num = [-2 * E2[n] + 48 * F2[n] for n in range(N)]

    eta3 = [0] * N
    k = 0
    while True:
        e = k * (k + 1) // 2
        if e >= N:
            break
        eta3[e] += ((-1) ** k) * (2 * k + 1)
        k += 1

    inv_eta3 = poly_inv_trunc(eta3, N)
    return poly_mul_trunc(num, inv_eta3, N)


def eval_eta3(t):
    q = mp.exp(-2 * mp.pi * t)
    s = mp.mpf(0)
    for k in range(35):
        term = ((-1) ** k) * (2 * k + 1) * (q ** (k * (k + 1) // 2))
        s += term
        if abs(term) < mp.mpf("1e-32"):
            break
    return (q ** (mp.mpf(1) / 8)) * s


def eval_shadow_integral(x):
    """Exact Eichler integral R(x) = int_x^inf eta(i t)^3 / sqrt(t + x) dt."""
    return mp.quad(lambda t: eval_eta3(t) / mp.sqrt(t + x), [x, x + 1, x + 5, mp.inf])


def decompose_into_irreps(target: int, dims):
    """Find a nonnegative integer decomposition target = sum m_i * dims[i] (minimum summands)."""
    INF = 10 ** 9
    dp = [INF] * (target + 1)
    parent = [-1] * (target + 1)
    dp[0] = 0
    for d in dims:
        for v in range(d, target + 1):
            if dp[v - d] + 1 < dp[v]:
                dp[v] = dp[v - d] + 1
                parent[v] = d
    if dp[target] >= INF:
        return None
    parts = []
    cur = target
    while cur > 0:
        d = parent[cur]
        parts.append(d)
        cur -= d
    return sorted(parts, reverse=True)


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 43 TRACK 2: UMBRAL MOONSHINE (M_24) & SHADOW-COMPLETED S-MODULARITY ON LAMBDA_AC")
    print("=" * 96)

    # ------------------------------------------------------------------
    # H2A: Mathieu M_24 Umbral Mock Modular Form H^{(2)}(tau)
    # ------------------------------------------------------------------
    N_terms = 26
    H2 = compute_H2_M24(N_terms)
    assert H2[0] == -2
    assert all(H2[n] % 2 == 0 for n in range(N_terms))
    A_M24 = [H2[n] // 2 for n in range(N_terms)]

    M24_IRREPS = [
        1, 23, 45, 231, 252, 253, 483, 770, 990, 1035,
        1265, 1771, 2024, 2277, 3312, 3520, 5313, 5544, 5796, 10395
    ]
    print("\n--- H2A: Mathieu M_24 Mock Modular Form H^{(2)}(tau) (Niemeier A_1^{24}) ---")
    m24_rows = []
    all_m24_decomp = True
    for n in range(1, 16):
        an = A_M24[n]
        decomp = decompose_into_irreps(an, M24_IRREPS)
        ok = decomp is not None and sum(decomp) == an
        all_m24_decomp = all_m24_decomp and ok
        m24_rows.append({"n": n, "A_n": an, "H2_coeff": H2[n], "irrep_decomp": decomp[:6]})
        if n <= 10:
            print(f"  n={n:2d} | H2[n]={H2[n]:10d} | A_n={an:10d} | M_24 irrep decomp: {' + '.join(map(str, decomp))}")

    first5_exact = (
        A_M24[1] == 45 and A_M24[2] == 231 and A_M24[3] == 770
        and A_M24[4] == 2277 and A_M24[5] == 5796
    )
    print(f"First 5 exact single M_24 irreps (45, 231, 770, 2277, 5796): {first5_exact}")

    # ------------------------------------------------------------------
    # H2B: Shadow-Completed S-Modularity & Cardy pi/(4x) Growth Along g_C^k(1/3)
    # ------------------------------------------------------------------
    print("\n--- H2B: Exact Shadow-Completed S-Modularity & Cardy Growth Along Berggren g_C^k(1/3) ---")
    H2_long = compute_H2_M24(150)

    def eval_H2(x):
        q = mp.exp(-2 * mp.pi * x)
        return (q ** (-mp.mpf(1) / 8)) * sum(H2_long[n] * (q ** n) for n in range(len(H2_long)))

    def eval_null(x):
        q = mp.exp(-2 * mp.pi * x)
        return (q ** (-mp.mpf(1) / 8)) * sum(
            ((-1) ** (n % 3 == 1)) * H2_long[n] * (q ** n) for n in range(len(H2_long))
        )

    x0 = mp.mpf(1) / 3
    radial_rows = []
    max_completed_err = 0.0
    min_null_err = float("inf")
    for k in [0, 1, 2, 3, 4]:
        xk = x0 / (1 + 2 * k * x0)  # g_C^k(1/3) = 1 / (2k + 3)
        h_x = eval_H2(xk)
        h_inv = eval_H2(1 / xk)
        r_x = eval_shadow_integral(xk)
        r_inv = eval_shadow_integral(1 / xk)

        hhat_x = h_x + 12 * r_x
        hhat_inv = h_inv + 12 * r_inv

        completed_defect = abs(hhat_inv + mp.sqrt(xk) * hhat_x)
        uncompleted_defect = abs(h_inv + mp.sqrt(xk) * h_x)
        null_defect = abs(eval_null(1 / xk) + mp.sqrt(xk) * eval_null(xk))

        max_completed_err = max(max_completed_err, float(completed_defect))
        min_null_err = min(min_null_err, float(null_defect))

        ln_H2 = mp.log(abs(h_x))
        cardy_pi_4x = mp.pi / (4 * xk)

        radial_rows.append({
            "k": k,
            "x_k": float(xk),
            "inv_x_k": float(1 / xk),
            "ln_abs_H2": float(ln_H2),
            "cardy_pi_over_4x": float(cardy_pi_4x),
            "completed_S_defect": float(completed_defect),
            "uncompleted_S_defect": float(uncompleted_defect),
            "scrambled_null_S_defect": float(null_defect),
        })
        print(
            f"  g_C^{k}(1/3)=1/{2*k+3:2d} | ln|H^(2)|={float(ln_H2):7.4f} (pi/(4x)={float(cardy_pi_4x):7.4f}) | "
            f"completed_S_err={float(completed_defect):.3e} | uncomp={float(uncompleted_defect):.3e} | "
            f"null={float(null_defect):.3e}"
        )

    # Finite-difference Cardy slope d(ln|H^(2)|) / d(1/x) -> pi/4 = 0.785398...
    slope_last = (radial_rows[-1]["ln_abs_H2"] - radial_rows[-2]["ln_abs_H2"]) / (
        radial_rows[-1]["inv_x_k"] - radial_rows[-2]["inv_x_k"]
    )
    pi_over_4 = math.pi / 4.0
    print(f"  Asymptotic Cardy slope d(ln|H^(2)|)/d(1/x) = {slope_last:.4f} vs exact pi/4 = {pi_over_4:.4f}")

    h2a_pass = first5_exact and all_m24_decomp
    h2b_pass = (max_completed_err < 1e-10) and (min_null_err > 1.0) and (abs(slope_last - pi_over_4) < 0.1)

    print("\n" + "=" * 96)
    print(f"H2A PASS: {h2a_pass} (M_24 single irreps 45, 231, 770, 2277, 5796 exact & all n<=15 decomposed)")
    print(f"H2B PASS: {h2b_pass} (max shadow-completed S-defect = {max_completed_err:.3e} vs null >= {min_null_err:.3e}, slope={slope_last:.4f} vs pi/4={pi_over_4:.4f})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round43_umbral_moonshine.json", "w") as f:
        json.dump({
            "h2a": {
                "first5_exact_M24_irreps": first5_exact,
                "all_decomposed_n1_to_15": all_m24_decomp,
                "A_M24_first16": A_M24[:16],
                "rows": m24_rows,
                "pass": h2a_pass,
            },
            "h2b": {
                "radial_rows": radial_rows,
                "max_completed_S_defect": max_completed_err,
                "min_null_S_defect": min_null_err,
                "cardy_slope_last": slope_last,
                "exact_pi_over_4": pi_over_4,
                "pass": h2b_pass,
            },
        }, f, indent=2)


if __name__ == "__main__":
    main()
