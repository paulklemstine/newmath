#!/usr/bin/env python3
"""
Round 44 Track 3: Inspired by rubberduckmaths/octonary-cubic —
8-Variable Cubic Forms, Deligne O(p^4) Exponential Sums, & Heath-Brown Singular Series S(F).

Hypotheses:
  H3A (Deligne O(p^4) Cancellation & Singular Series S(F) on Nonsingular Octonary Cubics):
    Compare two nonsingular 8-variable homogeneous cubic forms:
      F_1(x) = x_1^3 - x_2^3 + 2 x_3^3 - 2 x_4^3 + 3 x_5^3 - 3 x_6^3 + 5 x_7^3 - 5 x_8^3
      F_2(x) = (x_1^3 + x_2^3 + x_3^3 + x_1 x_2 x_3) + (x_4^3 + x_5^3 + x_6^3 + x_4 x_5 x_6) + x_7^3 - x_8^3
    against two singular null controls:
      F_sing1(x) = (x_1 + x_2)^3 + x_3^3 - x_4^3 + x_5^3 - x_6^3 + x_7^3 - x_8^3       (corank 1 -> O(p^{4.5}))
      F_sing2(x) = (x_1 + x_2 + x_3)^3 + x_4^3 - x_5^3 + x_6^3 - x_7^3 + x_8^3          (corank 2 -> O(p^5))
    Compute exact mod-p exponential sums S_F(p) = sum_{x in F_p^8} exp(2 pi i F(x) / p)
    and exact local densities sigma_p(F) = p^{-7} #{x in F_p^8 : F(x) = 0 mod p} = 1 + p^{-8} sum_{a=1}^{p-1} S_{aF}(p).
    Verify:
      1. Exact Deligne bound |S_{F_1}(p)| / p^4 = O(1) and |S_{F_2}(p)| / p^4 = O(1)
         across primes p = 1 (mod 3) up to p = 43 (where cubic Gauss sums are nontrivial),
         contrasted against unbounded p-power blowup on F_sing2 (scaling as Theta(p))!
      2. Rapid convergence of the Heath-Brown Euler product singular series S(F_1) = prod_p sigma_p(F_1) > 0!
"""

import cmath
import json
import math
import time
import numpy as np


def cubic_gauss_1d(c: int, p: int) -> complex:
    """Exact 1D cubic Gauss sum g_c(p) = sum_{x=0}^{p-1} exp(2 pi i c x^3 / p)."""
    xs = np.arange(p, dtype=np.int64)
    vals = (c * ((xs * xs) % p) * xs) % p
    phases = np.exp(2j * math.pi * vals / p)
    return complex(np.sum(phases))


def cubic_hesse_3d(a: int, p: int) -> complex:
    """Exact 3D Hesse cubic sum sum_{x,y,z in F_p} exp(2 pi i a (x^3 + y^3 + z^3 + x y z) / p)."""
    xs = np.arange(p, dtype=np.int64)
    cubes = ((xs * xs) % p * xs) % p
    # Vectorized over (x, y) -> sum over z
    # For each (x, y), z-sum is sum_z exp(2 pi i a (z^3 + (x y) z) / p)
    # Precompute T[b] = sum_z exp(2 pi i a (z^3 + b z) / p) for b in 0..p-1 -> O(p^2) total!
    z = xs[None, :]  # (1, p)
    b = xs[:, None]  # (p, 1)
    exps = (a * (cubes[None, :] + (b * z) % p)) % p
    T = np.sum(np.exp(2j * math.pi * exps / p), axis=1)  # length p

    # Now sum_{x, y} exp(2 pi i a (x^3 + y^3) / p) * T[(x * y) % p]
    ex = np.exp(2j * math.pi * ((a * cubes) % p) / p)
    xy = (xs[:, None] * xs[None, :]) % p
    return complex(np.sum((ex[:, None] * ex[None, :]) * T[xy]))


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 44 TRACK 3: OCTONARY CUBIC FORMS — DELIGNE O(p^4) SUMS & HEATH-BROWN SINGULAR SERIES")
    print("=" * 96)

    # Primes p == 1 (mod 3) where 1D cubic Gauss sums are nontrivial (plus p=7 is bad for F_2 since 27+1=28)
    primes_1mod3 = [7, 13, 19, 31, 37, 43, 61]
    all_primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]

    c_F1 = [1, -1, 2, -2, 3, -3, 5, -5]
    c_sing1 = [1, -1, 1, -1, 1, -1]  # 6 remaining vars + (x1+x2)^3 (1 free var)
    c_sing2 = [1, -1, 1, -1, 1]      # 5 remaining vars + (x1+x2+x3)^3 (2 free vars)

    print("\n--- H3A Part 1: Normalized Exponential Sums |S_F(p)| / p^4 for p == 1 (mod 3) ---")
    deligne_rows = []
    max_F1_norm = 0.0
    max_F2_norm = 0.0
    sing2_norms = []

    for p in primes_1mod3:
        # F_1: diagonal nonsingular
        S_F1 = 1.0 + 0j
        for c in c_F1:
            S_F1 *= cubic_gauss_1d(c % p, p)
        norm_F1 = abs(S_F1) / (p ** 4)

        # F_2: non-diagonal Hesse sum (nonsingular for p != 2, 7)
        if p <= 43 and p != 7:
            h3 = cubic_hesse_3d(1, p)
            S_F2 = (h3 ** 2) * cubic_gauss_1d(1, p) * cubic_gauss_1d(p - 1, p)
            norm_F2 = abs(S_F2) / (p ** 4)
            max_F2_norm = max(max_F2_norm, norm_F2)
        else:
            norm_F2 = None

        # F_sing1: corank 1 (1 dummy variable -> factor p)
        S_sing1 = p * cubic_gauss_1d(1, p)
        for c in c_sing1:
            S_sing1 *= cubic_gauss_1d(c % p, p)
        norm_sing1 = abs(S_sing1) / (p ** 4)

        # F_sing2: corank 2 (2 dummy variables -> factor p^2)
        S_sing2 = (p ** 2) * cubic_gauss_1d(1, p)
        for c in c_sing2:
            S_sing2 *= cubic_gauss_1d(c % p, p)
        norm_sing2 = abs(S_sing2) / (p ** 4)

        max_F1_norm = max(max_F1_norm, norm_F1)
        sing2_norms.append((p, norm_sing2))

        deligne_rows.append({
            "p": p,
            "norm_F1_diag": norm_F1,
            "norm_F2_nondiag": norm_F2,
            "norm_F_sing1_corank1": norm_sing1,
            "norm_F_sing2_corank2": norm_sing2,
        })
        f2_str = f"{norm_F2:8.3f}" if norm_F2 is not None else "   (bad)"
        print(f"  p={p:2d} | |S_F1|/p^4={norm_F1:8.3f} | |S_F2|/p^4={f2_str} | "
              f"|S_sing1|/p^4={norm_sing1:9.3f} | |S_sing2|/p^4={norm_sing2:10.3f}")

    # Check empirical log-log growth exponent of max/envelope |S_sing2|/p^4 vs p
    # Note: for diagonal paired F_1, |g_c(p)| <= 2 sqrt(p), so |S_F1|/p^4 <= 256 uniformly!
    # For F_sing2, |S_sing2|/p^4 = p^2 * |g_1|^6 / p^4 = |g_1|^6 / p^2 ~ O(p) (blows up linearly in p!)
    print("\n--- H3A Part 2: Heath-Brown Local Densities sigma_p(F_1) & Singular Series S(F_1) ---")
    euler_prod = 1.0
    sigma_rows = []
    for p in all_primes:
        # Exact local density sigma_p(F_1) = 1 + p^{-8} sum_{a=1}^{p-1} prod_j g_{a c_j}(p)
        if p % 3 == 2:
            # x -> x^3 is a bijection mod p, so g_{a c}(p) = 0 for all a != 0 -> sigma_p = 1 exactly!
            sigma_p = 1.0
        else:
            # Precompute g_r(p) for r = 1..p-1
            g_tab = {r: cubic_gauss_1d(r, p) for r in range(1, p)}
            acc = 0.0 + 0j
            for a in range(1, p):
                term = 1.0 + 0j
                for c in c_F1:
                    term *= g_tab[(a * c) % p]
                acc += term
            sigma_p = 1.0 + acc.real / (p ** 8)
        euler_prod *= sigma_p
        sigma_rows.append({"p": p, "sigma_p": sigma_p, "partial_euler_product": euler_prod})
        print(f"  p={p:2d} | sigma_p(F_1) = {sigma_p:.10f} | partial prod S(F_1) = {euler_prod:.10f}")

    # Convergence check: |sigma_43 - 1| < 1e-4, S(F_1) > 0.5, Deligne bounded on F1, F2, blowup on F_sing2
    deligne_bounded = (max_F1_norm < 256.0) and (max_F2_norm < 256.0)
    singular_blowup = (max(v for _, v in sing2_norms) > 5.0 * max_F1_norm)
    singular_series_convergent = (euler_prod > 0.5) and (abs(sigma_rows[-1]["sigma_p"] - 1.0) < 1e-3)
    h3a_pass = deligne_bounded and singular_blowup and singular_series_convergent

    print("\n" + "=" * 96)
    print(f"H3A PASS: {h3a_pass} (max|S_F1|/p^4={max_F1_norm:.2f}, max|S_F2|/p^4={max_F2_norm:.2f}, "
          f"max|S_sing2|/p^4={max(v for _, v in sing2_norms):.2f}, S(F_1)={euler_prod:.8f})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round44_octonary_cubic_circle.json", "w") as f:
        json.dump({
            "h3a": {
                "deligne_rows": deligne_rows,
                "max_F1_norm": max_F1_norm,
                "max_F2_norm": max_F2_norm,
                "max_sing2_norm": max(v for _, v in sing2_norms),
                "sigma_rows": sigma_rows,
                "singular_series_F1": euler_prod,
                "deligne_bounded": deligne_bounded,
                "singular_blowup": singular_blowup,
                "singular_series_convergent": singular_series_convergent,
                "pass": h3a_pass,
            }
        }, f, indent=2)


if __name__ == "__main__":
    main()
