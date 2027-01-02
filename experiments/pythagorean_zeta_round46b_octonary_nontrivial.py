#!/usr/bin/env python3
"""
Round 46B Priority B: Nontrivial Non-Paired Octonary Cubic Forms Audit
(Addressing Round 44-45 F_1(1,...,1)=0 Paired-Cancellation Caveat).

Experiment Card:
  Question   : Round 44-45's F_1 = sum((-1)^(i+1) c_i x_i^3) has the trivial paired
               zero (1,1,1,1,1,1,1,1). Do genuinely non-paired octonary cubics:
                 (1) F_pos = x1^3 + 2x2^3 + 3x3^3 + 5x4^3 + 7x5^3 + 11x6^3 + 13x7^3 + 17x8^3
                 (2) F_nd  = x1^3 + 2x2^3 + 3x3^3 + 5x4^3 + 7x5^3 + 11x6^3 + 13x7^3 + 17x8^3
                             + x1*x2*x3 + x4*x5*x6 + x6*x7*x8
               have NO trivial all-ones zero, satisfy Chevalley-Warning p | #Z_F(F_p)
               for primes p in {2, 3, 5, 7, 11}, admit smooth Hensel-liftable mod-p points
               (grad F != 0 mod p) lifting to Z/p^2 Z and Z/p^3 Z, and admit small
               nontrivial integer zeros?
  Null       : F_1 (retained as regression fixture with explicit F_1(1,...,1)=0 flag)
               AND singular/degenerate degree-8 form x1^8 + ... + x8^8 where CW fails
               at p = 2, 3, 5, 7 (deg >= n = 8).
  Claim Tier : Exact finite-field enumeration & exact modular Hensel lifting.
"""

import hashlib
import json
import os
import time
import numpy as np

SEED = 4607


def count_diagonal_mod_p(coeffs, p: int) -> int:
    """Exact count of solutions to sum c_i x_i^3 = 0 mod p in F_p^8 via 1D FFT/convolution."""
    dist = np.zeros(p, dtype=np.int64)
    dist[0] = 1
    for c in coeffs:
        single = np.zeros(p, dtype=np.int64)
        for x in range(p):
            single[(c * pow(x, 3, p)) % p] += 1
        nxt = np.zeros(p, dtype=np.int64)
        for r in range(p):
            if dist[r]:
                for s in range(p):
                    if single[s]:
                        nxt[(r + s) % p] += dist[r] * single[s]
        dist = nxt
    return int(dist[0])


def find_smooth_point_and_lift(eval_fn, grad_fn, p: int, rng: np.random.Generator):
    """Find a nonzero smooth mod-p root (F(x)=0 mod p, grad(x)!=0 mod p) and lift to p^2, p^3."""
    for _ in range(50000):
        x = [int(v) for v in rng.integers(0, p, size=8)]
        if all(v == 0 for v in x):
            continue
        if eval_fn(x) % p != 0:
            continue
        g = [gi % p for gi in grad_fn(x)]
        idx = next((i for i, gi in enumerate(g) if gi != 0), -1)
        if idx == -1:
            continue
        # Lift mod p -> mod p^2
        inv_g = pow(g[idx], -1, p)
        f1 = eval_fn(x)
        assert f1 % p == 0
        t1 = (-(f1 // p) * inv_g) % p
        x2 = list(x)
        x2[idx] += p * t1
        f2 = eval_fn(x2)
        assert f2 % (p * p) == 0
        # Lift mod p^2 -> mod p^3
        t2 = (-(f2 // (p * p)) * inv_g) % p
        x3 = list(x2)
        x3[idx] += (p * p) * t2
        f3 = eval_fn(x3)
        assert f3 % (p ** 3) == 0
        return {
            "found": True,
            "x_mod_p": x,
            "smooth_coord": idx,
            "grad_coord_mod_p": g[idx],
            "x_mod_p2": x2,
            "x_mod_p3": x3,
            "f_mod_p": int(f1 % p),
            "f_mod_p2": int(f2 % (p * p)),
            "f_mod_p3": int(f3 % (p ** 3)),
        }
    return {"found": False}


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    print("=" * 96)
    print("ROUND 46B PRIORITY B: NONTRIVIAL NON-PAIRED OCTONARY CUBICS & HENSEL LIFTING AUDIT")
    print("=" * 96)

    # 1. Regression fixture F_1 (paired cancellation)
    c_F1 = [1, -1, 2, -2, 3, -3, 5, -5]
    F1_eval = lambda x: sum(c * (xi ** 3) for c, xi in zip(c_F1, x))
    f1_ones = F1_eval([1] * 8)

    # 2. Genuinely non-paired all-positive diagonal cubic F_pos
    c_pos = [1, 2, 3, 5, 7, 11, 13, 17]
    Fpos_eval = lambda x: sum(c * (xi ** 3) for c, xi in zip(c_pos, x))
    Fpos_grad = lambda x: [3 * c * (xi ** 2) for c, xi in zip(c_pos, x)]
    fpos_ones = Fpos_eval([1] * 8)

    # 3. Non-diagonal, non-paired cubic F_nd
    def Fnd_eval(x):
        return (
            sum(c * (xi ** 3) for c, xi in zip(c_pos, x))
            + x[0] * x[1] * x[2]
            + x[3] * x[4] * x[5]
            + x[5] * x[6] * x[7]
        )

    def Fnd_grad(x):
        g = [3 * c * (xi ** 2) for c, xi in zip(c_pos, x)]
        g[0] += x[1] * x[2]
        g[1] += x[0] * x[2]
        g[2] += x[0] * x[1]
        g[3] += x[4] * x[5]
        g[4] += x[3] * x[5]
        g[5] += x[3] * x[4] + x[6] * x[7]
        g[6] += x[5] * x[7]
        g[7] += x[5] * x[6]
        return g

    fnd_ones = Fnd_eval([1] * 8)

    print(f"  [Regression F_1]  F_1(1,...,1)   = {f1_ones}  (CONFIRMED trivial paired zero!)")
    print(f"  [Target F_pos]    F_pos(1,...,1) = {fpos_ones} (nonzero; bad primes dividing 3*prod(c_i): {{2,3,5,7,11,13,17}})")
    print(f"  [Target F_nd]     F_nd(1,...,1)  = {fnd_ones} (nonzero; non-diagonal)")

    # Exact CW counts for F_pos across p in {2, 3, 5, 7, 11, 13, 17, 19}
    primes_cw = [2, 3, 5, 7, 11, 13, 17, 19]
    fpos_cw = []
    for p in primes_cw:
        cnt = count_diagonal_mod_p(c_pos, p)
        div_ok = (cnt % p == 0)
        lift = find_smooth_point_and_lift(Fpos_eval, Fpos_grad, p, rng)
        bad_prime = (p == 3) or any(c % p == 0 for c in c_pos)
        fpos_cw.append({
            "p": p,
            "count_Fp": cnt,
            "cw_divisible": div_ok,
            "is_bad_prime": bad_prime,
            "smooth_lift": lift,
        })
        print(
            f"    F_pos mod {p:2d}: #Z(F_p)={cnt:12d} | p|#Z:{div_ok} | bad:{str(bad_prime):5s} | "
            f"smooth_p3_lift:{lift['found']}"
        )

    # Non-diagonal F_nd: exact enumeration mod 2, 3; smooth Hensel lifting for p in {2, 3, 5, 7, 11, 13, 19}
    fnd_lifts = []
    for p in [2, 3, 5, 7, 11, 13, 19]:
        exact_cnt = None
        cw_div = None
        if p == 2:
            exact_cnt = sum(1 for m in range(256) if Fnd_eval([(m >> i) & 1 for i in range(8)]) % 2 == 0)
            cw_div = (exact_cnt % 2 == 0)
        elif p == 3:
            # 3^8 = 6561 -> instant exact enumeration!
            cnt3 = 0
            for m in range(3 ** 8):
                x = []
                v = m
                for _ in range(8):
                    x.append(v % 3)
                    v //= 3
                if Fnd_eval(x) % 3 == 0:
                    cnt3 += 1
            exact_cnt = cnt3
            cw_div = (cnt3 % 3 == 0)
        lift = find_smooth_point_and_lift(Fnd_eval, Fnd_grad, p, rng)
        fnd_lifts.append({
            "p": p,
            "exact_count_Fp": exact_cnt,
            "cw_divisible": cw_div,
            "smooth_lift": lift,
        })
        print(
            f"    F_nd  mod {p:2d}: exact_#Z={str(exact_cnt):>6s} | p|#Z={str(cw_div):>5s} | "
            f"smooth_p3_lift:{lift['found']}"
        )

    # Null control: homogeneous degree-8 monomial G_null(x) = x_1 * x_2 * ... * x_8
    # (deg = n = 8 violates Chevalley-Warning deg < n).
    # Exact count: #Z(F_p) = p^8 - (p-1)^8 === -1 (mod p) for EVERY prime p!
    null_deg8 = []
    for p in [2, 3, 5, 7]:
        cnt = p ** 8 - (p - 1) ** 8
        null_deg8.append({"p": p, "count_Fp": int(cnt), "mod_p": int(cnt % p), "div_by_p": (cnt % p == 0)})
        print(f"    [Null deg=8] prod(x_i) mod {p}: #Z(F_p)={cnt} (mod {p} = {cnt % p}) | p|#Z:{cnt % p == 0}")

    # Search small box [-2, 2]^8 for a nontrivial global integer zero of F_pos (note: F_pos has all positive coeffs,
    # so odd signs needed — e.g. x_1^3 + 2x_2^3 + ... = 0). Let's find a concrete nontrivial witness!
    # Meet-in-the-middle on [-2, 2]^4 + [-2, 2]^4 (625 + 625 = instant!)
    vals = [-2, -1, 0, 1, 2]
    left_map = {}
    for x0 in vals:
        for x1 in vals:
            for x2 in vals:
                for x3 in vals:
                    s = c_pos[0]*x0**3 + c_pos[1]*x1**3 + c_pos[2]*x2**3 + c_pos[3]*x3**3
                    if s not in left_map:
                        left_map[s] = (x0, x1, x2, x3)
    fpos_witness = None
    for x4 in vals:
        for x5 in vals:
            for x6 in vals:
                for x7 in vals:
                    s = c_pos[4]*x4**3 + c_pos[5]*x5**3 + c_pos[6]*x6**3 + c_pos[7]*x7**3
                    if -s in left_map:
                        cand = list(left_map[-s]) + [x4, x5, x6, x7]
                        if any(v != 0 for v in cand):
                            fpos_witness = cand
                            break
                if fpos_witness:
                    break
            if fpos_witness:
                break
        if fpos_witness:
            break

    print(f"  [F_pos nontrivial integer zero in [-2,2]^8]: {fpos_witness} -> F_pos = {Fpos_eval(fpos_witness) if fpos_witness else None}")

    all_cw_ok = all(r["cw_divisible"] for r in fpos_cw) and all(
        r["cw_divisible"] for r in fnd_lifts if r["cw_divisible"] is not None
    )
    # Note: for F_pos at p=3, grad F_pos = 3*c_i*x_i^2 === 0 mod 3 identically (every point is singular mod 3!).
    # So smooth lift must FAIL at p=3 for F_pos (confirming bad-prime obstruction!) and SUCCEED for all p != 3,
    # whereas for F_nd, the cross terms x1*x2*x3 give non-vanishing gradient even at p=3!
    fpos_p3_singular = not [r for r in fpos_cw if r["p"] == 3][0]["smooth_lift"]["found"]
    fpos_good_lifts = all(r["smooth_lift"]["found"] for r in fpos_cw if r["p"] != 3)
    fnd_all_lifts = all(r["smooth_lift"]["found"] for r in fnd_lifts)
    null_cw_violated = any(not r["div_by_p"] for r in null_deg8)

    print(f"  [Bad-prime p=3 check] F_pos has 0 smooth mod-3 points (3|grad F_pos): {fpos_p3_singular}")
    print(f"  [Good-prime lifts]    F_pos smooth p^3 lifts for all p!=3: {fpos_good_lifts}")
    print(f"  [Non-diagonal lifts]  F_nd smooth p^3 lifts for ALL p including p=3: {fnd_all_lifts}")
    print(f"  [Deg=8 null control]  Chevalley-Warning fails for deg=8 form: {null_cw_violated}")

    script_hash = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
    out = {
        "script_sha256": script_hash,
        "seed": SEED,
        "F1_ones": f1_ones,
        "Fpos_ones": fpos_ones,
        "Fnd_ones": fnd_ones,
        "Fpos_cw_and_lifts": fpos_cw,
        "Fnd_cw_and_lifts": fnd_lifts,
        "null_deg8": null_deg8,
        "Fpos_nontrivial_witness": fpos_witness,
        "all_cw_ok": all_cw_ok,
        "fpos_p3_singular_confirmed": fpos_p3_singular,
        "fpos_good_lifts_ok": fpos_good_lifts,
        "fnd_all_lifts_ok": fnd_all_lifts,
        "null_cw_violated": null_cw_violated,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "round46b_octonary_nontrivial.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"  Saved: {out_path} ({time.time() - t0:.2f}s)")


if __name__ == "__main__":
    main()
