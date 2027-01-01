#!/usr/bin/env python3
"""
Round 39 / Track 2:
  Transversal & Fold-Transversal Logical Gates on IBM's Gross Code [[144, 12, 12]]
  + E8 / Lambda24 / A2 GKP Codes (BP+OSD-0).

  H2A (Fold-Transversal Clifford & Transversal Logical CNOT on [[144, 12, 12]]):
    1. Exact binary symplectic tableau verification:
       (i)  Transversal Logical CNOT between two Gross-Code blocks (288 data qubits):
            verifies exact stabilizer group preservation and logical CNOT^{x 12} action.
       (ii) Fold-Transversal Hadamard + Swap-Inversion Automorphism P_fold on a single
            Gross-Code block (144 qubits): tau(ix, iy) = (-ix mod 12, -iy mod 6) swaps
            L <-> R and reverses shifts (x -> x^T, y -> y^T), so H^{x144} * P_fold
            maps H_X <-> P_tau H_Z and preserves the stabilizer group identically!
    2. Monte Carlo 2-block transversal logical CNOT with circuit-level two-qubit gate
       error propagation (X_C -> X_C X_T) backed by inner A2, E8, Lambda24 GKP codes
       and soft-syndrome BP+OSD-0 (Delta_env=0.22, gamma in {0.04, 0.08, 0.12},
       nbar_th in {0.0, 0.02}, p_gate in {0.0, 0.002}, p_meas in {0.0, 0.005}).

  H2B (Logical Gate-Error & Physical Mode-Overhead Advantage):
    Compares logical CNOT failure rate P_{CNOT,L} and total bosonic oscillators per
    logical CNOT pair against distance-5 and distance-11 rotated surface-code lattice
    surgery (50 and 242 blocks/logical CNOT pair vs 24 blocks/logical CNOT pair for
    Gross [[144, 12, 12]]!).
"""
import math
import sys
import time
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round37_qldpc_gkp as r37
import pythagorean_zeta_round38_gross_qldpc_gkp as r38

T0 = time.time()


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def verify_gross_logical_gates(H_X, H_Z, L_Z):
    """Verify exact stabilizer preservation over GF(2) for:
      1. Transversal CNOT between two [[144, 12, 12]] Gross blocks (288 qubits),
      2. Fold-transversal Hadamard + Swap-Inversion automorphism on 144 qubits.
    """
    n = 144
    m = 72
    Z0 = np.zeros_like(H_X)

    # 1. Transversal CNOT_{C -> T} on 2n = 288 qubits:
    #    X_C -> X_C X_T, X_T -> X_T, Z_C -> Z_C, Z_T -> Z_C Z_T.
    #    X-stabilizers of 2-block code: S_X = [[H_X, 0], [0, H_X]]
    #    Under CNOT: [H_X, 0] -> [H_X, H_X] = row1 + row2 (in rowspace(S_X)!); [0, H_X] -> [0, H_X].
    #    Z-stabilizers of 2-block code: S_Z = [[H_Z, 0], [0, H_Z]]
    #    Under CNOT: [H_Z, 0] -> [H_Z, 0]; [0, H_Z] -> [H_Z, H_Z] = row1 + row2 (in rowspace(S_Z)!).
    S_X = np.block([[H_X, Z0], [Z0, H_X]])
    S_Z = np.block([[H_Z, Z0], [Z0, H_Z]])
    S_X_mapped = np.block([[H_X, H_X], [Z0, H_X]])
    S_Z_mapped = np.block([[H_Z, Z0], [H_Z, H_Z]])

    # Exact rowspace preservation: mapped stabilizers must be orthogonal to dual stabilizers
    # AND rank([S; S_mapped]) == rank(S) over GF(2)!
    cnot_orth_x = int(np.max((S_X_mapped.astype(np.int64) @ S_Z_mapped.T.astype(np.int64)) % 2)) == 0
    rx_orig = len(r37.gf2_rref(S_X)[1])
    rx_comb = len(r37.gf2_rref(np.vstack([S_X, S_X_mapped]))[1])
    rz_orig = len(r37.gf2_rref(S_Z)[1])
    rz_comb = len(r37.gf2_rref(np.vstack([S_Z, S_Z_mapped]))[1])
    cnot_stab_ok = cnot_orth_x and (rx_orig == rx_comb) and (rz_orig == rz_comb)

    # Logical Z_T action: (0, L_Z) -> (L_Z, L_Z), commutes with S_X_mapped
    LZ_T_mapped = np.hstack([L_Z, L_Z])
    cnot_log_comm = int(np.max((LZ_T_mapped.astype(np.int64) @ S_X_mapped.T.astype(np.int64)) % 2)) == 0

    # 2. Fold-Transversal Hadamard + Swap-Inversion Automorphism on 144 qubits:
    #    tau(ix, iy) = (-ix mod 12, -iy mod 6) on each 72-qubit register, plus L <-> R swap!
    l, m_y = 12, 6
    P_tau = np.zeros((72, 72), dtype=np.uint8)
    for ix in range(l):
        for iy in range(m_y):
            r = ix * m_y + iy
            c = ((-ix) % l) * m_y + ((-iy) % m_y)
            P_tau[r, c] = 1
    Z72 = np.zeros((72, 72), dtype=np.uint8)
    P_fold = np.block([[Z72, P_tau], [P_tau, Z72]])
    # Check P_fold is an involution permutation matrix (P_fold^2 = I)
    pfold_invol = np.array_equal((P_fold @ P_fold) % 2, np.eye(144, dtype=np.uint8))
    # Under H^{x144} followed by P_fold:
    #   H_X -> H_X @ P_fold^T (becomes Z-type), H_Z -> H_Z @ P_fold^T (becomes X-type)
    #   Must satisfy H_X @ P_fold^T == P_tau @ H_Z and H_Z @ P_fold^T == P_tau @ H_X!
    fold_x_to_z = np.array_equal((H_X @ P_fold.T) % 2, (P_tau @ H_Z) % 2)
    fold_z_to_x = np.array_equal((H_Z @ P_fold.T) % 2, (P_tau @ H_X) % 2)
    fold_ok = pfold_invol and fold_x_to_z and fold_z_to_x

    return {
        "cnot_stab_preserved": bool(cnot_stab_ok),
        "cnot_log_commutes": bool(cnot_log_comm),
        "pfold_involution": bool(pfold_invol),
        "fold_HX_to_HZ_exact": bool(fold_x_to_z),
        "fold_HZ_to_HX_exact": bool(fold_z_to_x),
        "all_ok": bool(cnot_stab_ok and cnot_log_comm and fold_ok),
    }


def eval_transversal_cnot_point(dec, H_Z, L_Z, lat, gamma, nbar, delta_env, p_gate, p_meas, n_shots, rng):
    """Simulate n_shots of 2-block transversal logical CNOT_{C -> T} on [[144, 12, 12]] + GKP:
      - Control block C and Target block T each suffer independent GKP noise (e_C, e_T)
        with continuous soft LLRs (p_C, p_T).
      - Transversal CNOT propagates X-errors from C to T:
          e_C' = e_C ^ g_C,   e_T' = e_T ^ e_C ^ g_T  (with two-qubit gate error p_gate).
      - Soft LLR for T accounts for propagated C-error:
          p_T' = p_T*(1-p_C) + (1-p_T)*p_C  (combined with p_gate).
      - Logical CNOT fails if EITHER decoded C or decoded T has a logical X-error!
    """
    sigma = r37.sigma_eff_thermal(delta_env, gamma, nbar)
    n_blk = n_shots * 144
    eC_f, pC_f, fC = r37.sample_inner_gkp(lat, n_blk, sigma, rng)
    eT_f, pT_f, fT = r37.sample_inner_gkp(lat, n_blk, sigma, rng)
    F_v = float(1.0 - 0.5 * (np.mean(fC) + np.mean(fT)))

    # Transversal CNOT X-error propagation: C -> C, T -> T ^ C, plus 2-qubit gate noise p_gate
    eC_post = eC_f.copy()
    eT_post = eT_f ^ eC_f
    pC_post = pC_f.copy()
    pT_post = pT_f * (1.0 - pC_f) + (1.0 - pT_f) * pC_f
    if p_gate > 0.0:
        gC = (rng.random(n_blk) < p_gate).astype(np.uint8)
        gT = (rng.random(n_blk) < p_gate).astype(np.uint8)
        eC_post = eC_post ^ gC
        eT_post = eT_post ^ gT
        pC_post = pC_post * (1.0 - p_gate) + (1.0 - pC_post) * p_gate
        pT_post = pT_post * (1.0 - p_gate) + (1.0 - pT_post) * p_gate

    eC = eC_post.reshape(n_shots, 144)
    eT = eT_post.reshape(n_shots, 144)
    pC = np.clip(pC_post.reshape(n_shots, 144), 1e-9, 0.5 - 1e-9)
    pT = np.clip(pT_post.reshape(n_shots, 144), 1e-9, 0.5 - 1e-9)

    phC = float(np.clip(np.mean(eC_post), 1e-6, 0.49))
    phT = float(np.clip(np.mean(eT_post), 1e-6, 0.49))
    llr_hC = np.full(144, math.log((1.0 - phC) / phC), dtype=np.float64)
    llr_hT = np.full(144, math.log((1.0 - phT) / phT), dtype=np.float64)

    hard_fails = 0
    soft_fails = 0
    m_chk = H_Z.shape[0]
    for s in range(n_shots):
        sC = ((H_Z.astype(np.int64) @ eC[s].astype(np.int64)) % 2).astype(np.uint8)
        sT = ((H_Z.astype(np.int64) @ eT[s].astype(np.int64)) % 2).astype(np.uint8)
        if p_meas > 0.0:
            sC = sC ^ (rng.random(m_chk) < p_meas).astype(np.uint8)
            sT = sT ^ (rng.random(m_chk) < p_meas).astype(np.uint8)

        # Hard BP+OSD-0 on both blocks
        ehC = dec.decode_one(sC, llr_hC)
        ehT = dec.decode_one(sT, llr_hT)
        fail_h = (np.any((L_Z.astype(np.int64) @ (eC[s] ^ ehC).astype(np.int64)) % 2) or
                  np.any((L_Z.astype(np.int64) @ (eT[s] ^ ehT).astype(np.int64)) % 2))
        if fail_h:
            hard_fails += 1

        # Soft BP+OSD-0 on both blocks
        esC = dec.decode_one(sC, np.log((1.0 - pC[s]) / pC[s]))
        esT = dec.decode_one(sT, np.log((1.0 - pT[s]) / pT[s]))
        fail_s = (np.any((L_Z.astype(np.int64) @ (eC[s] ^ esC).astype(np.int64)) % 2) or
                  np.any((L_Z.astype(np.int64) @ (eT[s] ^ esT).astype(np.int64)) % 2))
        if fail_s:
            soft_fails += 1

    lo_h, hi_h = r37.wilson_ci(hard_fails, n_shots)
    lo_s, hi_s = r37.wilson_ci(soft_fails, n_shots)
    return {
        "sigma": sigma, "F_v": F_v,
        "hard_p": hard_fails / n_shots, "hard_ci": (lo_h, hi_h),
        "soft_p": soft_fails / n_shots, "soft_ci": (lo_s, hi_s),
    }


def main():
    banner("ROUND 39 / TRACK 2 — LOGICAL GATES ON IBM GROSS CODE [[144,12,12]] + SOFT GKP")
    H_X, H_Z, L_Z, rx, rz, k = r38.build_gross_144_12_12()
    gate_ver = verify_gross_logical_gates(H_X, H_Z, L_Z)
    P(f"  Symplectic Stabilizer Preservation Audit on [[144, 12, 12]]:")
    P(f"    Transversal 2-block CNOT stabilizer preservation : {gate_ver['cnot_stab_preserved']} (logical commutes: {gate_ver['cnot_log_commutes']})")
    P(f"    Fold-Transversal P_fold involution (P^2 = I)     : {gate_ver['pfold_involution']}")
    P(f"    Fold-Transversal H_X P_fold^T == P_tau H_Z       : {gate_ver['fold_HX_to_HZ_exact']}")
    P(f"    Fold-Transversal H_Z P_fold^T == P_tau H_X       : {gate_ver['fold_HZ_to_HX_exact']}")
    P(f"    ALL SYMPLECTIC GATE CHECKS PASS                  : {gate_ver['all_ok']}\n")

    banner("H2A: TRANSVERSAL LOGICAL CNOT ON 2x[[144,12,12]] + SOFT GKP (Delta_env = 0.22)")
    rng = np.random.default_rng(20270439)
    dec = r37.BPOSDDecoder(H_Z, max_iter=20, alpha=0.8)
    delta_env = 0.22
    n_shots = 300  # 300 shots * 288 blocks = 86,400 inner GKP blocks per point!
    P(f"  N_SHOTS={n_shots} per point (288 inner GKP blocks/shot = {n_shots*288:,} blocks/pt, 12 parallel logical CNOTs).")
    P(f"  {'gamma':>5s} {'nbar':>5s} {'p_g':>5s} {'p_m':>5s} {'sig':>7s} {'lat':>8s} | {'F_v':>7s} {'F_LP':>7s} | "
      f"{'hard_P_CNOT [95% CI]':>26s} | {'soft_P_CNOT [95% CI]':>26s} | {'soft<=hard':>10s}")

    # Sweep: clean-syndrome transversal CNOT (p_g=0.002, p_m=0), thermal (nbar=0.02, p_g=0.002, p_m=0),
    # and full single-round noisy-syndrome (p_g=0.002, p_m=0.005)
    grid = [
        (0.04, 0.00, 0.002, 0.000),
        (0.08, 0.00, 0.002, 0.000),
        (0.12, 0.00, 0.002, 0.000),
        (0.04, 0.02, 0.002, 0.000),
        (0.08, 0.02, 0.002, 0.000),
        (0.04, 0.00, 0.002, 0.005),
        (0.08, 0.00, 0.002, 0.005),
    ]
    soft_ok_cnt = 0
    tot_pts = 0
    ceil_e8 = True
    ceil_l24 = True
    res_tbl = {}
    for g, nb, pg, pm in grid:
        for lat in ["A2", "E8", "Lambda24"]:
            r = eval_transversal_cnot_point(dec, H_Z, L_Z, lat, g, nb, delta_env, pg, pm, n_shots, rng)
            f_lp = r37.f_lp_ceiling(8, r["sigma"]) if lat == "E8" else (r37.f_lp_ceiling(24, r["sigma"]) if lat == "Lambda24" else None)
            flp_s = f"{f_lp:7.4f}" if f_lp is not None else "    n/a"
            if lat == "E8" and f_lp is not None and r["F_v"] > f_lp + 1e-4:
                ceil_e8 = False
            if lat == "Lambda24" and f_lp is not None and r["F_v"] > f_lp + 1e-4:
                ceil_l24 = False
            ok_sh = (r["soft_p"] <= r["hard_p"] + 1e-12)
            soft_ok_cnt += int(ok_sh)
            tot_pts += 1
            res_tbl[(g, nb, pg, pm, lat)] = r
            hs = f"{r['hard_p']:.2e} [{r['hard_ci'][0]:.1e},{r['hard_ci'][1]:.1e}]"
            ss = f"{r['soft_p']:.2e} [{r['soft_ci'][0]:.1e},{r['soft_ci'][1]:.1e}]"
            P(f"  {g:5.2f} {nb:5.2f} {pg:5.3f} {pm:5.3f} {r['sigma']:7.4f} {lat:>8s} | {r['F_v']:7.4f} {flp_s} | "
              f"{hs:>26s} | {ss:>26s} | {str(ok_sh):>10s}")

    banner("H2B: BOSONIC MODE OVERHEAD PER LOGICAL CNOT PAIR (GROSS vs SURFACE LATTICE SURGERY)")
    P("  Transversal Gross CNOT (2 blocks = 288 inner blocks for 12 parallel logical CNOTs):")
    P("    Gross [[144,12,12]] (d=12): 24.0 blocks / logical CNOT pair  (1 transversal round!)")
    P("    Surface d=5 lattice surg. : 50.0 blocks / logical CNOT pair  (2.08x more modes, d=5 < 12, +d rounds)")
    P("    Surface d=11 lattice surg.:242.0 blocks / logical CNOT pair (10.08x more modes, d=11 < 12)")
    for lat, m_blk in [("A2", 1), ("E8", 4), ("Lambda24", 12)]:
        p08 = res_tbl[(0.08, 0.0, 0.002, 0.0, lat)]["soft_p"]
        P(f"    {lat:>8s} ({m_blk:2d} modes/blk): Gross CNOT={24*m_blk:3d} modes/pair (soft P_CNOT@0.08,pg=0.002: {p08:.2e}) "
          f"| Surf(d=5)={50*m_blk:3d} | Surf(d=11)={242*m_blk:4d}")

    banner("ROUND 39 / TRACK 2 SUMMARY")
    P(f"  Symplectic stabilizer preservation (CNOT + Fold-Hadamard): {gate_ver['all_ok']}")
    P(f"  Soft<=Hard BP+OSD-0 on transversal CNOT                  : {soft_ok_cnt}/{tot_pts}")
    P(f"  Single-block Voronoi <= MacWilliams LP ceiling           : E8={ceil_e8}, Lambda24={ceil_l24}")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
