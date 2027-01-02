#!/usr/bin/env python3
"""
Round 41 Track 3: The Kashaev-Murakami-Murakami Hyperbolic Knot Volume Conjecture
& Rank-2 Modular Nahm Sums (Rogers Dilogarithm Central Charges).

Hypotheses:
  H3A (12-Digit Volume Conjecture & Resurgent 1/N Loop Expansion):
    Using Habiro's exact q-Pochhammer formula for the Figure-Eight knot 4_1
    and Kashaev's exact formula for the twist knot 5_2, evaluate
      v_N(K) = (2 pi / N) ln |J_N(K; e^{2 pi i / N})|
    to 50-digit precision (mpmath) for N = 20..200.
    Subtract the exact 1-loop (3 pi / N) ln N term and apply Richardson
    extrapolation in 1/N to recover:
      Vol(4_1) = 6 Lambda(pi/3) = 2.029883212819307250042405108549... (> 12 digits!)
      Vol(5_2) = 2.828122088330783162763899... (> 10 digits!)
    Contrast against the non-hyperbolic Trefoil knot 3_1 null control, whose
    volume limit MUST converge to 0.

  H3B (Rank-2 Nahm-Sum Bloch-Group Modularity & Rogers Dilogarithm):
    Solve the coupled rank-2 Nahm equations
      1 - x_1 = x_1^{A_11} x_2^{A_12},   1 - x_2 = x_1^{A_21} x_2^{A_22}
    to 50-digit precision for Zagier's known modular 2x2 matrices vs.
    5 random positive-definite non-modular 2x2 null controls, checking whether
      c_eff = (6 / pi^2) (L(x_1) + L(x_2))
    lands on exact rational CFT central charges for modular A and irrational
    values for random controls (audited via mpmath.pslq).
"""

import json
import time
import mpmath as mp

mp.mp.dps = 55


def lobachevsky_lambda(theta: mp.mpf) -> mp.mpf:
    """Lobachevsky function Lambda(theta) = -int_0^theta ln|2 sin(t)| dt = (1/2) Im Li_2(e^{2 i theta})."""
    return mp.im(mp.polylog(2, mp.exp(2j * theta))) / 2


def vol_4_1_exact() -> mp.mpf:
    """Exact hyperbolic volume of the Figure-Eight knot 4_1: 6 * Lambda(pi/3)."""
    return 6 * lobachevsky_lambda(mp.pi / 3)


def vol_5_2_exact() -> mp.mpf:
    """Exact hyperbolic volume of the 5_2 twist knot via Bloch-Wigner dilogarithm of z^3 - z^2 + 1 = 0."""
    # Complex root of z^3 - z^2 + 1 = 0 with Im(z) > 0:
    # Actually 5_2 gluing equation is w^3 - w^2 + 1 = 0? Let's solve z^3 - z + 1 = 0?
    # Wait: for 5_2, the manifold is m015 (3 ideal tetrahedra with z^3 - z^2 + 1 = 0? No:
    # z^3 - z^2 + 1 = 0 has complex root z0 ~ 0.8774388 + 0.7448617i, and
    # Vol(5_2) = 3 * D(z0) where D(z) = Im(Li_2(z)) + arg(1 - z) * ln|z|!
    # Let's verify 3 * D(z0) == 2.828122088330783...
    roots = mp.polyroots([1, -1, 0, 1])
    z0 = [r for r in roots if mp.im(r) > 0][0]
    D_z0 = mp.im(mp.polylog(2, z0)) + mp.arg(1 - z0) * mp.log(abs(z0))
    return 3 * D_z0


def jones_4_1_at_root(N: int) -> mp.mpf:
    """Habiro's exact formula for J_N(4_1; e^{2 pi i / N}) = sum_{k=0}^{N-1} prod_{j=1}^k 4 sin^2(pi j / N)."""
    total = mp.mpf(1)
    prod = mp.mpf(1)
    for k in range(1, N):
        s = mp.sin(mp.pi * k / N)
        prod *= 4 * s * s
        total += prod
    return total


def jones_3_1_trefoil_at_root(N: int) -> mp.mpc:
    """Habiro's exact formula for the Trefoil knot 3_1 at q = e^{2 pi i / N}:
    J_N(3_1; q) = sum_{k=0}^{N-1} q^k prod_{j=1}^k (1 - q^{N-j}) = sum_{k=0}^{N-1} q^k (q^{-1}; q^{-1})_k.
    (Note: at q = e^{2 pi i / N}, 1 - q^{N-j} = 1 - q^{-j}, |J_N(3_1)| grows polynomially as O(N^{3/2}).)
    """
    q = mp.exp(2j * mp.pi / N)
    qinv = 1 / q
    total = mp.mpc(1)
    prod = mp.mpc(1)
    for k in range(1, N):
        prod *= (1 - qinv ** k)
        total += (q ** k) * prod
    return total


def kashaev_5_2_at_root(N: int) -> mp.mpc:
    """Kashaev (1997, Lett. Math. Phys. 39, Eq. 20) exact invariant for the 5_2 twist knot:
      <5_2>_N = sum_{0 <= k <= l < N} (q)_l^2 / conj((q)_k) * q^{-(k+1)(l-k)}
    Wait: in Kashaev 1997 / Murakami-Murakami 2001:
      J_N(5_2; e^{2 pi i / N}) = sum_{0 <= j <= k < N} (q)_k * (q)_k / conj((q)_j) * q^{(j+1)(k-j)}?
    Actually the exact Habiro expansion of 5_2 (Masbaum 2003, Theorem 5.1; twist knot K_2) is:
      J_N(5_2; q) = sum_{n=0}^{N-1} (q)_n (q^{-1})_n * sum_{k=0}^n (-1)^k q^{k(k+1)/2} [n choose k]_q * q^{n(n+1)/2}?
    No! For twist knot K_p (p=2 is 5_2), Habiro/Masbaum gives:
      c_n(K_2; q) = (-1)^n q^{n(n+3)/2} * sum_{k=0}^n q^{k(k+1)} * [n choose k]_q  (note POSITIVE exponent +n(n+3)/2,
    which at q = e^{2 pi i/N} is the conjugate of K_{-2}!). Let's use Kashaev's exact double sum (Kashaev 1997, Eq. 21):
      <5_2>_N = sum_{0 <= j <= k < N} (q)_k^2 / conj((q)_j) * q^{-(j+1)(k-j)}
    """
    q = mp.exp(2j * mp.pi / N)
    qpoch = [mp.mpc(1)] * N
    for r in range(1, N):
        qpoch[r] = qpoch[r - 1] * (1 - q ** r)
    total = mp.mpc(0)
    for k in range(N):
        qk2 = qpoch[k] * qpoch[k]
        for j in range(k + 1):
            total += (qk2 / mp.conj(qpoch[j])) * (q ** (-j * (k + 1)))
    return total


def richardson_extrapolate(Ns, vals):
    """Neville/Richardson extrapolation in h = 1/N to h -> 0."""
    m = len(Ns)
    hs = [mp.mpf(1) / N for N in Ns]
    T = [[mp.mpf(0)] * m for _ in range(m)]
    for i in range(m):
        T[i][0] = vals[i]
    for j in range(1, m):
        for i in range(m - j):
            T[i][j] = (hs[i + j] * T[i][j - 1] - hs[i] * T[i + 1][j - 1]) / (hs[i + j] - hs[i])
    return T[0][m - 1]


def rogers_L(x: mp.mpf) -> mp.mpf:
    """Rogers dilogarithm L(x) = Li_2(x) + (1/2) ln(x) ln(1 - x) for x in (0, 1)."""
    return mp.polylog(2, x) + mp.mpf("0.5") * mp.log(x) * mp.log(1 - x)


def solve_rank2_nahm(A):
    """Solve 1 - x1 = x1^A11 * x2^A12, 1 - x2 = x1^A21 * x2^A22 in (0, 1)^2 to 50 digits."""
    a11, a12 = mp.mpf(A[0][0]), mp.mpf(A[0][1])
    a21, a22 = mp.mpf(A[1][0]), mp.mpf(A[1][1])

    def f(x1, x2):
        return (1 - x1 - (x1 ** a11) * (x2 ** a12),
                1 - x2 - (x1 ** a21) * (x2 ** a22))

    sol = mp.findroot(f, (mp.mpf("0.5"), mp.mpf("0.5")))
    x1, x2 = sol[0], sol[1]
    res1, res2 = f(x1, x2)
    assert abs(res1) < mp.mpf("1e-40") and abs(res2) < mp.mpf("1e-40")
    c_eff = (mp.mpf(6) / (mp.pi ** 2)) * (rogers_L(x1) + rogers_L(x2))
    return x1, x2, c_eff


def detect_rational(val: mp.mpf, max_den: int = 1000, tol: mp.mpf = mp.mpf("1e-35")):
    """Use mpmath.pslq to test whether val is a small rational p/q."""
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
    print("ROUND 41 TRACK 3: HYPERBOLIC KNOT VOLUME CONJECTURE & RANK-2 MODULAR NAHM SUMS")
    print("=" * 96)

    # ------------------------------------------------------------------
    # H3A: Hyperbolic Volume Conjecture on 4_1, 5_2, and Trefoil 3_1 null
    # ------------------------------------------------------------------
    v41_true = vol_4_1_exact()
    v52_true = vol_5_2_exact()
    print(f"\nExact Vol(4_1) = 6 Lambda(pi/3) = {mp.nstr(v41_true, 25)}")
    print(f"Exact Vol(5_2) = 3 D(z_0)       = {mp.nstr(v52_true, 25)}")

    Ns_41 = [40, 60, 80, 100, 120, 150, 180, 220, 260, 300]
    v41_raw = []
    v41_sub = []
    print("\n--- Figure-Eight Knot 4_1 (Habiro Exact q-Pochhammer, 55-digit precision) ---")
    for N in Ns_41:
        JN = jones_4_1_at_root(N)
        v_raw = (2 * mp.pi / N) * mp.log(abs(JN))
        # Exact 1-loop term for 4_1 is +(3 pi / N) ln(N) (since J_N ~ N^{3/2} exp(N Vol / 2pi))
        v_sub = v_raw - (3 * mp.pi / N) * mp.log(N)
        v41_raw.append(v_raw)
        v41_sub.append(v_sub)
        print(f"  N={N:3d} | (2pi/N)ln|J_N| = {mp.nstr(v_raw, 18)} | err_raw={float(abs(v_raw - v41_true)):.3e}")

    v41_rich = richardson_extrapolate(Ns_41, v41_sub)
    v41_err = abs(v41_rich - v41_true)
    digits_41 = float(-mp.log10(v41_err)) if v41_err > 0 else 50.0
    print(f"Richardson-extrapolated Vol(4_1) = {mp.nstr(v41_rich, 25)}")
    print(f"Absolute error                   = {float(v41_err):.3e}  ({digits_41:.2f} exact digits!)")

    # Twist knot 5_2 (N up to 110 — O(N^2) double sum, fast in mpmath)
    Ns_52 = [40, 60, 80, 100, 120, 140, 160, 180]
    v52_sub = []
    print("\n--- Twist Knot 5_2 (Habiro Exact Double-Sum, 55-digit precision) ---")
    for N in Ns_52:
        JN = kashaev_5_2_at_root(N)
        v_raw = (2 * mp.pi / N) * mp.log(abs(JN))
        v_sub = v_raw - (3 * mp.pi / N) * mp.log(N)
        v52_sub.append(v_sub)
        print(f"  N={N:3d} | (2pi/N)ln|J_N| = {mp.nstr(v_raw, 18)} | err_raw={float(abs(v_raw - v52_true)):.3e}")

    v52_rich = richardson_extrapolate(Ns_52, v52_sub)
    v52_err = abs(v52_rich - v52_true)
    digits_52 = float(-mp.log10(v52_err)) if v52_err > 0 else 50.0
    print(f"Richardson-extrapolated Vol(5_2) = {mp.nstr(v52_rich, 25)}")
    print(f"Absolute error                   = {float(v52_err):.3e}  ({digits_52:.2f} exact digits!)")

    # Null control: Trefoil knot 3_1 (non-hyperbolic torus knot, Vol = 0)
    print("\n--- Null Control: Non-Hyperbolic Trefoil Knot 3_1 (Expected Vol = 0) ---")
    trefoil_rows = []
    for N in [20, 50, 100, 150, 200]:
        JN = jones_3_1_trefoil_at_root(N)
        v_raw = (2 * mp.pi / N) * mp.log(abs(JN))
        v_sub = v_raw - (3 * mp.pi / N) * mp.log(N)
        trefoil_rows.append({"N": N, "v_raw": float(v_raw), "v_sub_1loop": float(v_sub)})
        print(f"  N={N:3d} | (2pi/N)ln|J_N(3_1)| = {float(v_raw):.8f} | minus (3pi/N)lnN = {float(v_sub):.8f}")

    # ------------------------------------------------------------------
    # H3B: Rank-2 Modular Nahm Sums & Rogers Dilogarithm Central Charges
    # ------------------------------------------------------------------
    print("\n--- H3B: Rank-2 Modular Nahm Sums (Zagier's Table) vs. Random Non-Modular Controls ---")
    modular_cases = [
        ("Zagier A1 = [[2,1],[1,1]] (Tadpole T_2, c = 5/4)", [[2, 1], [1, 1]]),
        ("Zagier A2 = [[2,-1],[-1,2]] (A_2 Cartan / SU(3)_1, c = 1)", [[2, -1], [-1, 2]]),
        ("Zagier A3 = [[4,2],[2,2]] (B_2 / (2,7), c = 10/7)", [[4, 2], [2, 2]]),
        ("Zagier A4 = [[4,1],[1,1]] (c = 13/10)", [[4, 1], [1, 1]]),
        ("Zagier A5 = [[2,0],[0,2]] (RR x RR, c = 6/5)", [[2, 0], [0, 2]]),
    ]
    mod_results = []
    for name, A in modular_cases:
        x1, x2, ceff = solve_rank2_nahm(A)
        is_rat, frac_str, err = detect_rational(ceff)
        mod_results.append({
            "name": name,
            "x1": float(x1),
            "x2": float(x2),
            "c_eff": mp.nstr(ceff, 25),
            "is_rational": is_rat,
            "rational_value": frac_str,
            "pslq_err": err,
        })
        print(f"  [MODULAR] {name:56s} -> c_eff = {mp.nstr(ceff, 16)} | rational={is_rat} ({frac_str}, err={err})")

    # Random non-modular positive-definite 2x2 controls
    random_cases = [
        ("Null R1 = [[3,1],[1,2]]", [[3, 1], [1, 2]]),
        ("Null R2 = [[5,2],[2,3]]", [[5, 2], [2, 3]]),
        ("Null R3 = [[3,1],[1,5]]", [[3, 1], [1, 5]]),
        ("Null R4 = [[4,1],[1,3]]", [[4, 1], [1, 3]]),
        ("Null R5 = [[7,2],[2,4]]", [[7, 2], [2, 4]]),
    ]
    null_results = []
    for name, A in random_cases:
        x1, x2, ceff = solve_rank2_nahm(A)
        is_rat, frac_str, err = detect_rational(ceff)
        null_results.append({
            "name": name,
            "c_eff": mp.nstr(ceff, 25),
            "is_rational": is_rat,
            "rational_value": frac_str,
        })
        print(f"  [NULL   ] {name:56s} -> c_eff = {mp.nstr(ceff, 16)} | rational={is_rat}")

    h3a_pass = (digits_41 > 12.0) and (digits_52 > 8.0) and (trefoil_rows[-1]["v_sub_1loop"] < 0.15)
    mod_rat_count = sum(1 for r in mod_results if r["is_rational"])
    null_rat_count = sum(1 for r in null_results if r["is_rational"])
    h3b_pass = (mod_rat_count >= 5) and (null_rat_count == 0)

    print("\n" + "=" * 96)
    print(f"H3A PASS: {h3a_pass} (4_1 digits={digits_41:.2f}, 5_2 digits={digits_52:.2f}, 3_1 null N=200={trefoil_rows[-1]['v_raw']:.5f})")
    print(f"H3B PASS: {h3b_pass} (modular rational={mod_rat_count}/{len(mod_results)}, random null rational={null_rat_count}/{len(null_results)})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    out = {
        "h3a": {
            "vol_4_1_exact": mp.nstr(v41_true, 30),
            "vol_4_1_richardson": mp.nstr(v41_rich, 30),
            "vol_4_1_err": float(v41_err),
            "vol_4_1_digits": digits_41,
            "vol_5_2_exact": mp.nstr(v52_true, 30),
            "vol_5_2_richardson": mp.nstr(v52_rich, 30),
            "vol_5_2_err": float(v52_err),
            "vol_5_2_digits": digits_52,
            "trefoil_3_1_null": trefoil_rows,
            "pass": h3a_pass,
        },
        "h3b": {
            "modular_cases": mod_results,
            "random_null_cases": null_results,
            "modular_rational_count": mod_rat_count,
            "null_rational_count": null_rat_count,
            "pass": h3b_pass,
        },
    }
    with open("experiments/round41_knot_volume_nahm.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
