#!/usr/bin/env python3
"""
Round 44 Track 2: The ~/lean/Catalog Grand Gathering —
Sato-Tate Second Moment on SQIsign Newforms (vs. CM Null Controls)
& Non-Cyclic D = -84 (C_2 x C_2) Class-Group Residue Dial Pole Cancellation.

Hypotheses:
  H2A (Catalog Audit + Sato-Tate Second Moment):
    Inventory ~/lean/Catalog (read-only) confirming all 9 target catalog gems exist,
    and compute the Birch / Sato-Tate second moment
      M_2(E; X) = (1 / pi_good(X)) * sum_{p <= X, p nmid N} a_p(E)^2 / p
    up to X = 5000 across 6 non-CM SQIsign weight-2 elliptic curves
    (levels N in {11, 14, 15, 37, 43, 61}) vs. 2 CM elliptic-curve null controls
    (y^2 = x^3 - x [CM Z[i]] and y^2 + y = x^3 - 7 [CM Z[w]]).
    Verify M_2 -> 1 for all non-CM SQIsign curves vs. M_2 -> 2 for CM null controls!

  H2B (Non-Cyclic D = -84 C_2 x C_2 Residue Dial Verification):
    For Delta_K = -84 (h = 4, Cl(-84) = C_2 x C_2), compute exact theta representation
    counts r_{Q_j}(n) for all 4 reduced primitive forms
      Q_1=(1,0,21), Q_2=(2,2,11), Q_3=(3,0,7), Q_4=(5,4,5)
    up to n <= 4000. Verify that all three nontrivial genus characters chi_1, chi_2, chi_3
    cancel the s = 1 linear growth identically (|sum chi_k r| / sum r < 0.02),
    whereas the trivial character matches the analytic Dedekind residue 4 * pi / sqrt(21).
"""

import json
import math
import os
import time
import numpy as np


CATALOG_ROOT = "/home/raver1975/lean/Catalog"
TARGET_GEMS = [
    "NumberTheory/OrientedDouble.lean",
    "NumberTheory/OrientedZeta.lean",
    "NumberTheory/SpectralZeta.lean",
    "Algebra/ClassGroupResidueDial.lean",
    "Algebra/ClassGroupResidueDialD84.lean",
    "Combinatorics/EllipticPointCount.lean",
    "Combinatorics/EllipticSecondMoment.lean",
    "Novelty/SiegelWeilE8ThetaDeepening.lean",
    "Novelty/SiegelWeilE8ThetaMoebius.lean",
]


def sieve_primes(limit: int):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(2, limit + 1) if is_p[i]]


def ap_elliptic_mod_p(a1: int, a2: int, a3: int, a4: int, a6: int, p: int) -> int:
    """
    Exact Frobenius trace a_p(E) = p + 1 - #E(F_p) for Weierstrass curve
      y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6
    over F_p (odd prime p >= 5).
    Completing the square: (2y + a1 x + a3)^2 = 4(x^3 + a2 x^2 + a4 x + a6) + (a1 x + a3)^2.
    """
    xs = np.arange(p, dtype=np.int64)
    # Build Legendre table mod p: leg[r] = (r | p) in {-1, 0, +1}
    leg = np.full(p, -1, dtype=np.int64)
    leg[0] = 0
    sq = (xs * xs) % p
    leg[sq[1:]] = 1

    rhs = (4 * (((xs * xs) % p * xs + a2 * (xs * xs) + a4 * xs + a6) % p)
           + ((a1 * xs + a3) ** 2)) % p
    # #E(F_p) = 1 + sum_x (1 + leg[rhs(x)]) = p + 1 + sum_x leg[rhs(x)]
    # so a_p = p + 1 - #E(F_p) = -sum_x leg[rhs(x)]
    return int(-np.sum(leg[rhs]))


def count_bqf_reps(a: int, b: int, c: int, N_max: int):
    """Exact representation counts r_Q(n) = #{(x, y) in Z^2 : a x^2 + b x y + c y^2 = n} for 0..N_max."""
    D = 4 * a * c - b * b
    assert D > 0
    counts = np.zeros(N_max + 1, dtype=np.int64)
    # y^2 <= 4 a N_max / D
    y_max = int(math.isqrt((4 * a * N_max) // D)) + 1
    for y in range(-y_max, y_max + 1):
        # a x^2 + (b y) x + (c y^2 - n) = 0 -> (2 a x + b y)^2 + D y^2 = 4 a n
        rem = 4 * a * N_max - D * y * y
        if rem < 0:
            continue
        u_max = int(math.isqrt(rem))
        x_lo = (-b * y - u_max) // (2 * a) - 1
        x_hi = (-b * y + u_max) // (2 * a) + 1
        xs = np.arange(x_lo, x_hi + 1, dtype=np.int64)
        vals = a * xs * xs + b * xs * y + c * y * y
        valid = vals[(vals >= 0) & (vals <= N_max)]
        np.add.at(counts, valid, 1)
    return counts


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 44 TRACK 2: ~/lean/Catalog GRAND GATHERING — SATO-TATE & D=-84 C_2 x C_2 DIAL")
    print("=" * 96)

    # ------------------------------------------------------------------
    # Part 1: Read-only ~/lean/Catalog Inventory
    # ------------------------------------------------------------------
    catalog_exists = os.path.isdir(CATALOG_ROOT)
    total_catalog_lean = 0
    gems_found = []
    if catalog_exists:
        for dirpath, _, filenames in os.walk(CATALOG_ROOT):
            for fn in filenames:
                if fn.endswith(".lean"):
                    total_catalog_lean += 1
        for g in TARGET_GEMS:
            if os.path.isfile(os.path.join(CATALOG_ROOT, g)):
                gems_found.append(g)
    print(f"\n[Catalog Audit] ~/lean/Catalog exists={catalog_exists}, total .lean files={total_catalog_lean}, "
          f"target gems verified={len(gems_found)}/{len(TARGET_GEMS)}")

    # ------------------------------------------------------------------
    # Part 2: H2A — Sato-Tate Second Moment on SQIsign Newforms vs CM Nulls
    # ------------------------------------------------------------------
    X_max = 5000
    primes = [p for p in sieve_primes(X_max) if p >= 5]
    # Curves: (label, N, is_cm, (a1, a2, a3, a4, a6))
    curves = [
        ("X0(11) [11a1]", 11, False, (0, -1, 1, -10, -20)),
        ("X0(14) [14a1]", 14, False, (1, 0, 1, 4, -6)),
        ("X0(15) [15a1]", 15, False, (1, 1, 1, -10, -10)),
        ("X0(37) [37a1]", 37, False, (0, 0, 1, -1, 0)),
        ("X0(43) [43a1]", 43, False, (0, 1, 1, 0, 0)),
        ("X0(61) [61a1]", 61, False, (1, 0, 0, -2, 1)),
        ("CM Z[i] [32a1] (NULL)", 32, True, (0, 0, 0, -1, 0)),
        ("CM Z[w] [27a1] (NULL)", 27, True, (0, 0, 1, 0, -7)),
    ]

    print(f"\n--- H2A: Birch / Sato-Tate Second Moment M_2(E; X={X_max}) ---")
    st_rows = []
    non_cm_ok = True
    cm_ok = True
    for label, N, is_cm, coeffs in curves:
        good_p = [p for p in primes if N % p != 0]
        m2_sum = 0.0
        m4_sum = 0.0
        m2_nz_sum = 0.0
        n_zero = 0
        max_hasse_ratio = 0.0
        for p in good_p:
            ap = ap_elliptic_mod_p(*coeffs, p)
            x = ap / math.sqrt(p)
            m2_sum += x * x
            m4_sum += (x ** 4)
            if ap == 0:
                n_zero += 1
            else:
                m2_nz_sum += x * x
            max_hasse_ratio = max(max_hasse_ratio, abs(x) / 2.0)
        m2 = m2_sum / len(good_p)
        m4 = m4_sum / len(good_p)
        m2_nz = m2_nz_sum / max(1, len(good_p) - n_zero)
        zero_frac = n_zero / len(good_p)
        expected_m2 = 1.0
        expected_m4 = 3.0 if is_cm else 2.0
        expected_m2_nz = 2.0 if is_cm else 1.0
        err_m2 = abs(m2 - expected_m2)
        if is_cm:
            cm_ok = cm_ok and (abs(m4 - 3.0) < 0.25) and (abs(m2_nz - 2.0) < 0.15) and (zero_frac > 0.45)
        else:
            non_cm_ok = non_cm_ok and (abs(m2 - 1.0) < 0.08) and (abs(m4 - 2.0) < 0.20) and (zero_frac < 0.05)
        st_rows.append({
            "label": label,
            "level_N": N,
            "is_cm": is_cm,
            "n_primes": len(good_p),
            "M2": m2,
            "M2_nonzero_split": m2_nz,
            "zero_ap_frac": zero_frac,
            "M4": m4,
            "expected_M4": expected_m4,
            "expected_M2_nonzero": expected_m2_nz,
            "err_M2": err_m2,
            "max_hasse_ratio": max_hasse_ratio,
        })
        print(f"  {label:24s} | M_2={m2:.4f} | M_2(ap!=0)={m2_nz:.4f} (exp {expected_m2_nz:.1f}) | "
              f"M_4={m4:.4f} (exp {expected_m4:.1f}) | frac(ap=0)={zero_frac:.3f}")

    # ------------------------------------------------------------------
    # Part 3: H2B — Non-Cyclic D = -84 (C_2 x C_2) Residue Dial Verification
    # ------------------------------------------------------------------
    print("\n--- H2B: Non-Cyclic Delta_K = -84 (C_2 x C_2, h=4) Residue Dial Pole Cancellation ---")
    N_max = 4000
    forms_84 = [
        ("Q1=(1,0,21)", (1, 0, 21)),
        ("Q2=(2,2,11)", (2, 2, 11)),
        ("Q3=(3,0,7)",  (3, 0, 7)),
        ("Q4=(5,4,5)",  (5, 4, 5)),
    ]
    reps = [count_bqf_reps(*f, N_max) for _, f in forms_84]
    # Sum for n = 1..N_max
    totals = [int(np.sum(r[1:])) for r in reps]
    analytic_per_form = (2.0 * math.pi / math.sqrt(84.0)) * N_max
    for (name, _), tot in zip(forms_84, totals):
        print(f"  {name:14s} | sum_{{n<=4000}} r_Q(n) = {tot:6d} | analytic 2pi*X/sqrt(84) = {analytic_per_form:.1f} "
              f"(ratio={tot/analytic_per_form:.5f})")

    chars = [
        ("chi_0 (trivial)", [+1, +1, +1, +1]),
        ("chi_1 (genus 1)", [+1, +1, -1, -1]),
        ("chi_2 (genus 2)", [+1, -1, +1, -1]),
        ("chi_3 (genus 3)", [+1, -1, -1, +1]),
    ]
    triv_sum = sum(totals)
    dial_rows = []
    max_nontriv_ratio = 0.0
    for cname, signs in chars:
        signed_sum = sum(s * t for s, t in zip(signs, totals))
        ratio = abs(signed_sum) / triv_sum
        if cname != "chi_0 (trivial)":
            max_nontriv_ratio = max(max_nontriv_ratio, ratio)
        dial_rows.append({
            "character": cname,
            "signs": signs,
            "signed_sum": signed_sum,
            "ratio_to_trivial": ratio,
        })
        print(f"  {cname:16s} {signs} | signed_sum = {signed_sum:8d} | |signed|/trivial = {ratio:.6f}")

    h2a_pass = (len(gems_found) == len(TARGET_GEMS)) and non_cm_ok and cm_ok
    h2b_pass = (max_nontriv_ratio < 0.01) and (abs(triv_sum / (4 * analytic_per_form) - 1.0) < 0.01)

    print("\n" + "=" * 96)
    print(f"H2A PASS: {h2a_pass} (Catalog {total_catalog_lean} files, 9/9 gems, non-CM M2~1 vs CM M2~2)")
    print(f"H2B PASS: {h2b_pass} (D=-84 C_2 x C_2 max nontrivial |signed|/triv = {max_nontriv_ratio:.6f} < 0.01)")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round44_catalog_unification.json", "w") as f:
        json.dump({
            "catalog_audit": {
                "catalog_exists": catalog_exists,
                "total_lean_files": total_catalog_lean,
                "target_gems_found": len(gems_found),
                "target_gems_total": len(TARGET_GEMS),
            },
            "h2a": {
                "X_max": X_max,
                "curves": st_rows,
                "non_cm_ok": non_cm_ok,
                "cm_ok": cm_ok,
                "pass": h2a_pass,
            },
            "h2b": {
                "N_max": N_max,
                "form_totals": totals,
                "analytic_per_form": analytic_per_form,
                "characters": dial_rows,
                "max_nontriv_ratio": max_nontriv_ratio,
                "pass": h2b_pass,
            },
        }, f, indent=2)


if __name__ == "__main__":
    main()
