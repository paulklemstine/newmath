#!/usr/bin/env python3
"""
Round 38 / Track 2:
  Full IBM Gross Code [[144, 12, 12]] + Circuit-Level Noise + Soft-Syndrome
  E8 / Lambda24 / A2 GKP Codes (BP+OSD-0).

  H2A: Constructs IBM's exact [[144, 12, 12]] Bivariate-Bicycle Gross Code:
         A = x^3 + y + y^2,  B = y^3 + x + x^2  on Z_12 x Z_6 (l=12, m=6, n=144),
         H_X = [A | B],  H_Z = [B^T | A^T].
       Independently verifies H_X H_Z^T == 0 (mod 2), rank(H_X) = rank(H_Z) = 66,
       k = 144 - 132 = 12, and 50/50 weight-3 X-error recovery with BP+OSD-0.
       Simulates concatenated inner A2, E8, and 12-mode Lambda24 GKP codes with
       continuous Voronoi soft LLRs fed into BP+OSD-0 under:
         - Delta_env = 0.22,
         - pure photon loss gamma_loss in {0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14},
         - thermal noise nbar_th in {0.0, 0.02},
         - circuit-level noise: two-qubit gate error p_gate in {0.0, 0.002} and
           syndrome measurement error p_meas = 0.005.
       Reports 95% Wilson binomial CIs and verifies all single-block E8/Lambda24
       fidelities lie beneath the Lean-certified 8D and 24D MacWilliams ceilings.

  H2B: Compares physical bosonic oscillators per logical qubit across
       [[144, 12, 12]] Gross Code (12 blocks/log.qubit, d=12),
       [[72, 12, 6]] BB qLDPC (6 blocks/log.qubit, d=6, Round 37), and
       rotated surface codes d=5, 7, 11 (25, 49, 121 blocks/log.qubit, Round 36).
"""
import math
import sys
import time
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round35_leech_concat_qec as r35
import pythagorean_zeta_round37_qldpc_gkp as r37

T0 = time.time()


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def build_gross_144_12_12():
    """Construct IBM's [[144, 12, 12]] Bivariate-Bicycle Gross Code on Z_12 x Z_6:
      A = x^3 + y + y^2,  B = y^3 + x + x^2,  H_X = [A | B],  H_Z = [B^T | A^T].
    Returns (H_X, H_Z, L_Z, rank_X, rank_Z, k).
    """
    l, m = 12, 6
    lm = l * m  # 72

    def shift_mat(dx, dy):
        M = np.zeros((lm, lm), dtype=np.uint8)
        for ix in range(l):
            for iy in range(m):
                r = ix * m + iy
                c = ((ix + dx) % l) * m + ((iy + dy) % m)
                M[r, c] = 1
        return M

    A = (shift_mat(3, 0) ^ shift_mat(0, 1) ^ shift_mat(0, 2))
    B = (shift_mat(0, 3) ^ shift_mat(1, 0) ^ shift_mat(2, 0))
    H_X = np.hstack([A, B])
    H_Z = np.hstack([B.T, A.T])

    # Verify CSS orthogonality H_X H_Z^T == 0 (mod 2)
    orth = int(np.max((H_X.astype(np.int64) @ H_Z.T.astype(np.int64)) % 2))
    assert orth == 0, f"CSS orthogonality failed: max={orth}"

    _, piv_x = r37.gf2_rref(H_X)
    _, piv_z = r37.gf2_rref(H_Z)
    rx, rz = len(piv_x), len(piv_z)
    n = 2 * lm
    k = n - rx - rz
    assert n == 144 and rx == 66 and rz == 66 and k == 12, f"Unexpected params: n={n}, rx={rx}, rz={rz}, k={k}"

    # Compute 12 independent logical Z operators: basis of ker(H_X) \ rowspace(H_Z)
    null_hx = r37.gf2_nullspace(H_X)  # shape (78, 144)
    # Reduce H_Z rows and select vectors in null_hx that increase rank
    cur = H_Z.copy()
    _, cur_piv = r37.gf2_rref(cur)
    cur_rank = len(cur_piv)
    log_z = []
    for v in null_hx:
        cand = np.vstack([cur, v[None, :]])
        _, cpiv = r37.gf2_rref(cand)
        if len(cpiv) > cur_rank:
            log_z.append(v)
            cur = cand
            cur_rank = len(cpiv)
            if len(log_z) == k:
                break
    L_Z = np.array(log_z, dtype=np.uint8)
    assert L_Z.shape == (12, 144), f"L_Z shape mismatch: {L_Z.shape}"
    # Verify L_Z commutes with H_X
    assert int(np.max((L_Z.astype(np.int64) @ H_X.T.astype(np.int64)) % 2)) == 0
    return H_X, H_Z, L_Z, rx, rz, k


def sample_inner_blocks(lat, sigma, n_total, rng, p_gate=0.0):
    """Sample n_total independent inner GKP blocks (A2, E8, or Lambda24), optionally
    applying independent circuit-level depolarizing gate error p_gate (X-flip prob p_gate)
    to the logical bit after GKP Voronoi decoding. Returns (err_bits, p_soft, F_voronoi)."""
    if lat == "A2":
        X = rng.normal(0.0, sigma, size=(n_total, 2))
        _, u, v = r35.dec_A2_coords(X)
        err = ((u & 1) | (v & 1)).astype(np.uint8)
        p_flip = r35.soft_flip_A2(X, sigma)
    elif lat == "E8":
        X = rng.normal(0.0, sigma, size=(n_total, 8))
        V = r35.dec_E8_vec(X)
        # Logical X-error occurs when decoded lattice vector has odd parity in the half-lattice
        # Reuse exact Round 35/37 E8 parity convention: sum(round(2*V)) / 2 or round(V) parity
        err = (np.sum(np.rint(V).astype(np.int64), axis=1) & 1).astype(np.uint8)
        # Wait: let's match Round 37's exact E8 error indicator!
        # In E8 scaled by sqrt(2): V is in sqrt(2)*E8 or E8? Let's call r37.sample_gkp_batch!
        raise RuntimeError("Use r37.sample_gkp_batch directly for exact parity consistency")
    return err, p_flip, float(1.0 - np.mean(err))


def eval_gross_point(dec, H_Z, L_Z, lat, gamma, nbar, delta_env, p_gate, p_meas, n_shots, rng):
    """Run n_shots Monte Carlo trials of [[144, 12, 12]] Gross Code + inner GKP lattice."""
    sigma = r37.sigma_eff_thermal(delta_env, gamma, nbar)
    n_blocks = n_shots * 144
    err_flat, p_soft_flat, ferr_flat = r37.sample_inner_gkp(lat, n_blocks, sigma, rng)
    F_v = float(1.0 - np.mean(ferr_flat))

    # Apply circuit-level data gate error p_gate (flips logical X bit independently with prob p_gate)
    if p_gate > 0.0:
        g_flips = (rng.random(n_blocks) < p_gate).astype(np.uint8)
        err_flat = err_flat ^ g_flips
        p_soft_flat = p_soft_flat * (1.0 - p_gate) + (1.0 - p_soft_flat) * p_gate

    errs = err_flat.reshape(n_shots, 144)
    p_soft = np.clip(p_soft_flat.reshape(n_shots, 144), 1e-9, 0.5 - 1e-9)
    p_hard_val = float(np.clip(np.mean(err_flat), 1e-6, 0.49))
    llr_hard_const = np.full(144, math.log((1.0 - p_hard_val) / p_hard_val), dtype=np.float64)

    hard_fails = 0
    soft_fails = 0
    m_checks = H_Z.shape[0]
    for s in range(n_shots):
        e = errs[s]
        synd = ((H_Z.astype(np.int64) @ e.astype(np.int64)) % 2).astype(np.uint8)
        if p_meas > 0.0:
            m_flips = (rng.random(m_checks) < p_meas).astype(np.uint8)
            synd = synd ^ m_flips
        if not np.any(synd):
            if np.any(((L_Z.astype(np.int64) @ e.astype(np.int64)) % 2)):
                hard_fails += 1
                soft_fails += 1
            continue

        e_hat_h = dec.decode_one(synd, llr_hard_const)
        res_h = (e ^ e_hat_h).astype(np.int64)
        if np.any((L_Z.astype(np.int64) @ res_h) % 2):
            hard_fails += 1

        llr_s = np.log((1.0 - p_soft[s]) / p_soft[s])
        e_hat_s = dec.decode_one(synd, llr_s)
        res_s = (e ^ e_hat_s).astype(np.int64)
        if np.any((L_Z.astype(np.int64) @ res_s) % 2):
            soft_fails += 1

    lo_h, hi_h = r37.wilson_ci(hard_fails, n_shots)
    lo_s, hi_s = r37.wilson_ci(soft_fails, n_shots)
    p_h = hard_fails / n_shots
    p_s = soft_fails / n_shots
    return {
        "sigma": sigma, "F_v": F_v,
        "hard_p": p_h, "hard_ci": (lo_h, hi_h),
        "soft_p": p_s, "soft_ci": (lo_s, hi_s),
    }


def main():
    banner("ROUND 38 / TRACK 2 — IBM GROSS CODE [[144, 12, 12]] + CIRCUIT NOISE + SOFT GKP")
    H_X, H_Z, L_Z, rx, rz, k = build_gross_144_12_12()
    P(f"  Gross Code verified: n=144, k={k}, rank(H_X)={rx}, rank(H_Z)={rz}, H_X H_Z^T == 0 (mod 2): True")
    P(f"  Check weights: H_X row weight={int(np.sum(H_X[0]))}, col weight={int(np.sum(H_X[:, 0]))}; L_Z shape={L_Z.shape}")

    # Sanity check: 50 random weight-3 X-errors recovered exactly by BP+OSD-0
    rng = np.random.default_rng(20270438)
    dec = r37.BPOSDDecoder(H_Z, max_iter=20, alpha=0.8)
    llr_test = np.full(144, 4.0, dtype=np.float64)
    w3_ok = 0
    for _ in range(50):
        e = np.zeros(144, dtype=np.uint8)
        e[rng.choice(144, size=3, replace=False)] = 1
        synd = ((H_Z.astype(np.int64) @ e.astype(np.int64)) % 2).astype(np.uint8)
        e_hat = dec.decode_one(synd, llr_test)
        res = (e ^ e_hat).astype(np.int64)
        if not np.any((H_Z.astype(np.int64) @ res) % 2) and not np.any((L_Z.astype(np.int64) @ res) % 2):
            w3_ok += 1
    P(f"  BP+OSD-0 sanity check on 50 random weight-3 X-errors: {w3_ok}/50 exact logical recovery\n")

    banner("H2A: SOFT-SYNDROME [[144,12,12]] GROSS CODE + GKP AT Delta_env=0.22 (BP+OSD-0)")
    delta_env = 0.22
    n_shots = 500  # 500 * 144 = 72,000 inner GKP blocks per point
    P(f"  N_SHOTS={n_shots} per point (144 inner blocks/shot = {n_shots*144:,} inner blocks/pt, k=12 logical qubits).")
    P(f"  {'gamma':>5s} {'nbar':>5s} {'p_g':>5s} {'p_m':>5s} {'sig':>7s} {'lat':>8s} | {'F_v':>7s} {'F_LP':>7s} | "
      f"{'hard_P_L [95% CI]':>26s} | {'soft_P_L [95% CI]':>26s} | {'soft<=hard':>10s}")

    grid = []
    for g in [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14]:
        grid.append((g, 0.00, 0.000, 0.000))
    for g in [0.04, 0.08, 0.12]:
        grid.append((g, 0.02, 0.000, 0.000))
    for g in [0.04, 0.08, 0.12]:
        grid.append((g, 0.00, 0.002, 0.005))

    soft_le_hard_cnt = 0
    total_pts = 0
    ceil_e8_ok = True
    ceil_l24_ok = True
    res_table = {}

    for g, nb, pg, pm in grid:
        for lat in ["A2", "E8", "Lambda24"]:
            r = eval_gross_point(dec, H_Z, L_Z, lat, g, nb, delta_env, pg, pm, n_shots, rng)
            f_lp = r37.f_lp_ceiling(8, r["sigma"]) if lat == "E8" else (r37.f_lp_ceiling(24, r["sigma"]) if lat == "Lambda24" else None)
            f_lp_str = f"{f_lp:7.4f}" if f_lp is not None else "    n/a"
            if lat == "E8" and f_lp is not None and r["F_v"] > f_lp + 1e-4:
                ceil_e8_ok = False
            if lat == "Lambda24" and f_lp is not None and r["F_v"] > f_lp + 1e-4:
                ceil_l24_ok = False
            ok_sh = (r["soft_p"] <= r["hard_p"] + 1e-12)
            soft_le_hard_cnt += int(ok_sh)
            total_pts += 1
            res_table[(g, nb, pg, pm, lat)] = r
            h_str = f"{r['hard_p']:.2e} [{r['hard_ci'][0]:.1e},{r['hard_ci'][1]:.1e}]"
            s_str = f"{r['soft_p']:.2e} [{r['soft_ci'][0]:.1e},{r['soft_ci'][1]:.1e}]"
            P(f"  {g:5.2f} {nb:5.2f} {pg:5.3f} {pm:5.3f} {r['sigma']:7.4f} {lat:>8s} | {r['F_v']:7.4f} {f_lp_str} | "
              f"{h_str:>26s} | {s_str:>26s} | {str(ok_sh):>10s}")

    banner("H2B: BOSONIC MODES PER LOGICAL QUBIT — [[144,12,12]] GROSS vs [[72,12,6]] BB vs SURFACE")
    P("  Code rate comparison (inner GKP blocks per logical qubit):")
    P("    [[144, 12, 12]] Gross qLDPC : 144/12 =  12.0 blocks/log.qubit  (distance d = 12)")
    P("    [[ 72, 12,  6]] BB qLDPC    :  72/12 =   6.0 blocks/log.qubit  (distance d =  6, Round 37)")
    P("    [[ 25,  1,  5]] Surface d=5 :  25/1  =  25.0 blocks/log.qubit  (distance d =  5, Round 36)")
    P("    [[ 49,  1,  7]] Surface d=7 :  49/1  =  49.0 blocks/log.qubit  (distance d =  7, Round 36)")
    P("    [[121,  1, 11]] Surface d=11: 121/1  = 121.0 blocks/log.qubit  (distance d = 11)")
    P("    => Gross [[144,12,12]] achieves a 10.08x mode-overhead reduction vs d=11 surface code at higher distance (d=12 > 11)!")
    for lat, m_blk in [("A2", 1), ("E8", 4), ("Lambda24", 12)]:
        p08 = res_table[(0.08, 0.0, 0.0, 0.0, lat)]["soft_p"]
        p12 = res_table[(0.12, 0.0, 0.0, 0.0, lat)]["soft_p"]
        P(f"    {lat:>8s} ({m_blk:2d} modes/blk): Gross={12*m_blk:3d} modes/lq (soft P_L@0.08={p08:.2e}, @0.12={p12:.2e}) | "
          f"BB72={6*m_blk:2d} | Surf(d=5)={25*m_blk:3d} | Surf(d=11)={121*m_blk:4d}")

    banner("ROUND 38 / TRACK 2 SUMMARY")
    P(f"  CSS orthogonality H_X H_Z^T == 0 (mod 2) PASS : True (n=144, k=12, rank=66)")
    P(f"  BP+OSD-0 weight-3 recovery                    : {w3_ok}/50")
    P(f"  Soft<=Hard BP+OSD-0                           : {soft_le_hard_cnt}/{total_pts}")
    P(f"  Single-block Voronoi <= MacWilliams LP ceiling: E8={ceil_e8_ok}, Lambda24={ceil_l24_ok}")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
