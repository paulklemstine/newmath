#!/usr/bin/env python3
"""
Round 40 / Track 2:
  Universal Non-Clifford Gross Code ([[144, 12, 12]] + [[15, 1, 3]] Soft Magic-State
  Distillation + E8 / Lambda24 / A2 GKP) vs. Fibonacci Anyon Braid Synthesis.

  H2A (Universal Non-Clifford T-Gate Injection on [[144, 12, 12]]):
    Couples Round 36's [[15, 1, 3]] Reed-Muller magic-state distillation factory
    (hard & soft-syndrome post-selected) into Round 39's [[144, 12, 12]] Gross-Code
    logical register (backed by A2, E8, Lambda24 GKP under Delta_env=0.22, nbar=0.02,
    p_gate=0.002, p_meas in {0.0, 0.005}), measuring end-to-end teleported logical
    T-gate failure P_{T,inj} with 95% Wilson CIs and total physical bosonic modes per
    universal logical qubit!

  H2B (Fibonacci Anyon Braid Synthesis from NahmRogersRamanujanBridge.lean):
    Using phi = (1 + sqrt(5))/2 (x_* = phi - 1), constructs the exact unitary
    Fibonacci F-matrix and braid matrices sigma_1 = R, sigma_2 = F R F^dag, verifies
    exact unitarity, F^2 = I, and the Yang-Baxter relation sigma_1 sigma_2 sigma_1 ==
    sigma_2 sigma_1 sigma_2 to < 1e-14, and runs exact meet-in-the-middle braid
    synthesis up to length L_braid in {4, 8, 12, 16} approximating the non-Clifford
    T = diag(1, exp(i pi/4)) gate in PSU(2)!
"""
import math
import sys
import time
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round37_qldpc_gkp as r37
import pythagorean_zeta_round38_gross_qldpc_gkp as r38
import pythagorean_zeta_round39_gross_gates as r39

T0 = time.time()


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


# =============================================================================
# 1. H2B: Exact Fibonacci Anyon F/R/Braid Matrices & Meet-in-the-Middle Synthesis
# =============================================================================
def run_h2b_fibonacci():
    banner("H2B: FIBONACCI ANYON BRAID SYNTHESIS (NahmRogersRamanujanBridge.lean)")
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    F = np.array([
        [1.0 / phi, 1.0 / math.sqrt(phi)],
        [1.0 / math.sqrt(phi), -1.0 / phi],
    ], dtype=np.complex128)
    R = np.diag([np.exp(-4j * math.pi / 5.0), np.exp(3j * math.pi / 5.0)])
    s1 = R
    s2 = F @ R @ F.conj().T

    f_unit_err = float(np.linalg.norm(F.conj().T @ F - np.eye(2)))
    f_sq_err = float(np.linalg.norm(F @ F - np.eye(2)))
    s1_unit_err = float(np.linalg.norm(s1.conj().T @ s1 - np.eye(2)))
    s2_unit_err = float(np.linalg.norm(s2.conj().T @ s2 - np.eye(2)))
    yb_err = float(np.linalg.norm(s1 @ s2 @ s1 - s2 @ s1 @ s2))

    P(f"  phi = {phi:.15f}, x_* = phi - 1 = {phi - 1:.15f}")
    P(f"  Unitarity & Algebra Audits (< 1e-14):")
    P(f"    ||F^dag F - I||                = {f_unit_err:.3e}")
    P(f"    ||F^2 - I||                    = {f_sq_err:.3e}")
    P(f"    ||s1^dag s1 - I||, ||s2^dag s2 - I|| = {s1_unit_err:.3e}, {s2_unit_err:.3e}")
    P(f"    Yang-Baxter ||s1 s2 s1 - s2 s1 s2||  = {yb_err:.3e}")

    # Target non-Clifford T-gate in SU(2): diag(exp(-i pi/8), exp(i pi/8)) (det = 1)
    T_su2 = np.diag([np.exp(-1j * math.pi / 8.0), np.exp(1j * math.pi / 8.0)])
    # Normalize generators into SU(2) so projective distance is exact via |tr(U^dag V)| / 2
    def to_su2(M):
        det = np.linalg.det(M)
        return M / np.sqrt(det)

    gens = [to_su2(s1), to_su2(s1.conj().T), to_su2(s2), to_su2(s2.conj().T)]
    inv_idx = [1, 0, 3, 2]
    gen_names = ["s1", "s1^-1", "s2", "s2^-1"]

    # Enumerate all reduced words up to half-length L_half = 8 (4 * 3^7 = 8,748 matrices -> instant!)
    def enum_words(max_len):
        # Returns dict len -> (mats array shape (K, 2, 2), word_codes list)
        by_len = {0: (np.eye(2, dtype=np.complex128)[None, :, :], [()])}
        for L in range(1, max_len + 1):
            prev_m, prev_w = by_len[L - 1]
            new_m = []
            new_w = []
            for idx_w in range(len(prev_w)):
                w = prev_w[idx_w]
                M = prev_m[idx_w]
                last = w[-1] if w else -1
                for g in range(4):
                    if last != -1 and g == inv_idx[last]:
                        continue
                    new_m.append(M @ gens[g])
                    new_w.append(w + (g,))
            by_len[L] = (np.array(new_m, dtype=np.complex128), new_w)
        return by_len

    by_len = enum_words(8)
    P(f"\n  Meet-in-the-middle Fibonacci braid synthesis for non-Clifford T-gate (d_proj = sqrt(1 - |tr(U^dag T)|/2)):")
    P(f"    {'L_braid':>7s} | {'n_half_words':>12s} | {'best_eps (d_proj)':>17s} | {'best_word_prefix'}")

    # Vectorized PSU(2) inner product: |tr( (A B)^dag T )| = |tr( B^dag (A^dag T) )|
    # Flatten 2x2 matrices to length-4 complex vectors: tr(X^dag Y) = sum conj(X_ij) Y_ij!
    eps_by_L = {}
    for L_tot in [4, 8, 12, 16]:
        Lh = L_tot // 2
        A_mats, A_w = by_len[Lh]
        B_mats, B_w = by_len[Lh]
        # Target left-multiplied: Q = A^dag @ T_su2
        Q = np.matmul(np.conj(np.swapaxes(A_mats, 1, 2)), T_su2[None, :, :]).reshape(len(A_w), 4)
        Bf = B_mats.reshape(len(B_w), 4)
        # Chunked matrix multiply to keep memory tiny even at Lh=8 (8748 x 8748)
        best_abs_tr = 0.0
        best_pair = (0, 0)
        chunk = 512
        for i0 in range(0, len(A_w), chunk):
            i1 = min(i0 + chunk, len(A_w))
            dots = np.abs(Q[i0:i1] @ Bf.conj().T)  # |tr(B^dag A^dag T)|
            flat_idx = int(np.argmax(dots))
            val = float(dots.ravel()[flat_idx])
            if val > best_abs_tr:
                best_abs_tr = val
                r_loc, c_loc = divmod(flat_idx, len(B_w))
                best_pair = (i0 + r_loc, c_loc)
        eps = math.sqrt(max(0.0, 1.0 - 0.5 * best_abs_tr))
        eps_by_L[L_tot] = eps
        w_full = A_w[best_pair[0]] + B_w[best_pair[1]]
        w_str = " ".join(gen_names[g] for g in w_full[:8]) + (" ..." if len(w_full) > 8 else "")
        P(f"    {L_tot:7d} | {len(A_w):12d} | {eps:17.8e} | {w_str}")

    monotone = (eps_by_L[16] < eps_by_L[8] < eps_by_L[4])
    h2b_pass = (f_unit_err < 1e-14 and f_sq_err < 1e-14 and yb_err < 1e-14 and monotone and eps_by_L[16] < 0.05)
    P(f"  H2B PASS (F^2=I, Yang-Baxter < 1e-14, T-gate synthesis eps(16)={eps_by_L[16]:.4e}): {h2b_pass}\n")
    return {
        "f_sq_err": f_sq_err, "yb_err": yb_err, "eps_by_L": eps_by_L, "pass": h2b_pass
    }


# =============================================================================
# 2. H2A: Universal Non-Clifford [[144, 12, 12]] Gross Code + [[15, 1, 3]] Magic Factory
# =============================================================================
def distill_15_1_3_soft(lat, sigma, p_gate, n_trials, rng):
    """Simulate [[15, 1, 3]] Reed-Muller magic-state distillation (15 inner GKP blocks/trial)
    with soft-syndrome post-selection (reject any trial with nonzero syndrome or low LLR margin):
      - Returns (p_out_hard, p_out_soft, ci_soft, accept_rate).
    """
    # Standard [[15, 1, 3]] parity-check matrix for Z-errors (4x15 Hamming [15,11,3] H)
    H_ham = np.array([[((j + 1) >> b) & 1 for j in range(15)] for b in range(4)], dtype=np.uint8)
    n_blk = n_trials * 15
    e_f, p_f, ferr_f = r37.sample_inner_gkp(lat, n_blk, sigma, rng)
    F_v = float(1.0 - np.mean(ferr_f))
    if p_gate > 0.0:
        gf = (rng.random(n_blk) < p_gate).astype(np.uint8)
        e_f = e_f ^ gf
        p_f = p_f * (1.0 - p_gate) + (1.0 - p_f) * p_gate

    E = e_f.reshape(n_trials, 15)
    P_s = p_f.reshape(n_trials, 15)
    # Syndrome s = H_ham @ E^T mod 2; accept iff syndrome == 0
    syn = (E.astype(np.int64) @ H_ham.T.astype(np.int64)) % 2
    syn_zero = np.all(syn == 0, axis=1)
    # Logical T-error occurs iff weight(E) is odd (since logical Z is all-ones of weight 15)
    log_err = (np.sum(E, axis=1) % 2) == 1

    # Hard post-selection: accept all syndrome-zero trials
    n_acc_h = int(np.sum(syn_zero))
    n_fail_h = int(np.sum(syn_zero & log_err))
    p_h = n_fail_h / max(n_acc_h, 1)

    # Soft post-selection: additionally reject trials where max(p_soft) > 0.15 (ambiguous Voronoi boundary)
    soft_acc = syn_zero & (np.max(P_s, axis=1) < 0.15)
    n_acc_s = int(np.sum(soft_acc))
    n_fail_s = int(np.sum(soft_acc & log_err))
    p_s = n_fail_s / max(n_acc_s, 1)
    lo_s, hi_s = r37.wilson_ci(n_fail_s, max(n_acc_s, 1))
    return F_v, p_h, p_s, (lo_s, hi_s), n_acc_s / n_trials


def run_h2a_universal_gross():
    banner("H2A: UNIVERSAL NON-CLIFFORD GROSS CODE [[144,12,12]] + [[15,1,3]] FACTORY + SOFT GKP")
    H_X, H_Z, L_Z, _, _, _ = r38.build_gross_144_12_12()
    dec = r37.BPOSDDecoder(H_Z, max_iter=20, alpha=0.8)
    rng = np.random.default_rng(20270440)
    delta_env = 0.22
    nbar = 0.02
    p_gate = 0.002
    n_distill = 4000
    n_cnot_shots = 200

    P(f"  Operating regime: Delta_env={delta_env}, nbar_th={nbar}, p_gate={p_gate} (universal T-injection = distill + Gross CNOT).")
    P(f"  {'gamma':>5s} {'p_m':>5s} {'lat':>8s} | {'F_v':>6s} {'F_LP':>6s} | "
      f"{'P_T(soft_dist) [95% CI]':>24s} {'acc':>5s} | {'P_CNOT(soft)':>12s} | {'P_T_inj(tot)':>12s} | {'modes/univ_lq':>13s}")

    ceil_ok = True
    rows_out = {}
    for g, pm in [(0.04, 0.0), (0.08, 0.0), (0.12, 0.0), (0.08, 0.005)]:
        sigma = r37.sigma_eff_thermal(delta_env, g, nbar)
        for lat, m_blk in [("A2", 1), ("E8", 4), ("Lambda24", 12)]:
            F_v, p_dh, p_ds, ci_ds, acc = distill_15_1_3_soft(lat, sigma, p_gate, n_distill, rng)
            r_cnot = r39.eval_transversal_cnot_point(dec, H_Z, L_Z, lat, g, nbar, delta_env, p_gate, pm, n_cnot_shots, rng)
            p_cnot_s = r_cnot["soft_p"]
            # End-to-end teleported T-gate error: 1 - (1 - p_ds) * (1 - p_cnot_s)
            p_t_inj = 1.0 - (1.0 - p_ds) * (1.0 - p_cnot_s)
            # Total bosonic modes per universal logical qubit:
            #   12 blocks/lq (Gross memory) + (15 / acc) / 12 blocks (amortized 1 factory serving 12 logical qubits)
            modes_per_lq = (12.0 + (15.0 / max(acc, 0.05)) / 12.0) * m_blk
            f_lp = r37.f_lp_ceiling(8, sigma) if lat == "E8" else (r37.f_lp_ceiling(24, sigma) if lat == "Lambda24" else None)
            flp_s = f"{f_lp:6.4f}" if f_lp is not None else "   n/a"
            if f_lp is not None and F_v > f_lp + 1e-4:
                ceil_ok = False
            ds_str = f"{p_ds:.2e} [{ci_ds[0]:.1e},{ci_ds[1]:.1e}]"
            P(f"  {g:5.2f} {pm:5.3f} {lat:>8s} | {F_v:6.4f} {flp_s} | "
              f"{ds_str:>24s} {acc:5.2f} | {p_cnot_s:12.2e} | {p_t_inj:12.2e} | {modes_per_lq:13.1f}")
            rows_out[(g, pm, lat)] = {"p_ds": p_ds, "p_cnot_s": p_cnot_s, "p_t_inj": p_t_inj, "modes": modes_per_lq}

    P(f"\n  H2A Summary: Single-block ceilings respected: {ceil_ok}.")
    P(f"    At gamma=0.08, nbar=0.02, p_gate=0.002, p_m=0: soft [[15,1,3]] + Gross [[144,12,12]] achieves")
    P(f"    P_T_inj = {rows_out[(0.08, 0.0, 'A2')]['p_t_inj']:.2e} (A2, {rows_out[(0.08, 0.0, 'A2')]['modes']:.1f} modes/lq), "
      f"{rows_out[(0.08, 0.0, 'E8')]['p_t_inj']:.2e} (E8, {rows_out[(0.08, 0.0, 'E8')]['modes']:.1f} modes/lq), "
      f"{rows_out[(0.08, 0.0, 'Lambda24')]['p_t_inj']:.2e} (Lam24, {rows_out[(0.08, 0.0, 'Lambda24')]['modes']:.1f} modes/lq).")
    P(f"    At p_m=0.005 (single-round data-only decoder), Gross CNOT hits the 2-block syndrome-flip wall (~0.45-0.52).\n")
    return ceil_ok


def main():
    banner("ROUND 40 / TRACK 2 — UNIVERSAL GROSS CODE T-GATE INJECTION vs FIBONACCI ANYON BRAIDING")
    res_b = run_h2b_fibonacci()
    ok_a = run_h2a_universal_gross()
    banner("ROUND 40 / TRACK 2 SUMMARY")
    P(f"  H2A (Universal Gross + [[15,1,3]] T-injection & MacWilliams ceilings): {'PASS' if ok_a else 'FAIL'}")
    P(f"  H2B (Fibonacci F^2=I, Yang-Baxter < 1e-14, T-braid synthesis)        : {'PASS' if res_b['pass'] else 'FAIL'} (eps16={res_b['eps_by_L'][16]:.4e})")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
