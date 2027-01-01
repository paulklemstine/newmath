#!/usr/bin/env python3
"""
Round 36 / Track 5:
  Non-Equilibrium / Floquet Topological 2D Cavity QED — Branch-B Aperture Quench
  Dynamics & Floquet pi-Mode Topological Switching.

  H5A (Sudden Branch-B Vacuum Quench):
    Initialize the 2D Hofstadter lattice (12x12, Phi=1/4, open boundary) in the
    closed-cavity ground state from Round 35 (round35_cavity_qed_topological.py),
    then abruptly switch on the spatially resolved 3-aperture Berggren cavity
    potential (g_LM = 1.5) at t = 0. Evolve the filled Slater determinant
    (nocc = 36 occupied orbitals) via exact matrix-exponential unitary propagation
    U(dt) = expm(-i H_post dt) over t in [0, 40], auditing:
      - exact unitarity ||U^dag U - I|| < 1e-12 & norm conservation | ||psi||^2 - 1 | < 1e-12,
      - many-body Loschmidt echo L(t) = |det(Phi(0)^dag Phi(t))|^2 (and single-state echo),
      - dynamical Bott index B(t) from projected position operators on Phi(t),
      - chiral edge-current persistence J_edge(t),
    benchmarked against the matched 17/60 single-aperture control and uniform flat null.

  H5B (Floquet Periodic Branch-B Modulation):
    Drive the cavity coupling periodically: g_LM(t) = g_0 + g_1 cos(Omega t)
    (g_0 = 0.75, g_1 = 0.75, Omega in {1.5, 2.5, 3.5}), compute the exact
    one-period Floquet operator U_F = prod_k expm(-i H(t_k) dt) (M_steps = 80),
    verify ||U_F^dag U_F - I|| < 1e-12, extract quasi-energies eps in [-Omega/2, Omega/2],
    and test whether periodic 3-aperture Berggren modulation opens anomalous Floquet
    pi-zone gaps (>5% over matched single-aperture and uniform flat controls).
"""
import json
import math
import sys
import time
from pathlib import Path
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import round35_cavity_qed_topological as r35q

T0 = time.time()
ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def chiral_edge_current(Phi, H_hof, L):
    """Compute net chiral current along the top edge (y = 0, x = 0..L-2) from the
    occupied projector P_occ = Phi @ Phi^dag:
      J_edge = sum_{x=0}^{L-2} 2 Im( H_{j, i} P_{i, j} ) where i=(x,0), j=(x+1,0).
    """
    P_occ = Phi @ Phi.conj().T
    J = 0.0
    for x in range(L - 1):
        i = 0 * L + x
        j = 0 * L + (x + 1)
        J += 2.0 * float(np.imag(H_hof[j, i] * P_occ[i, j]))
    return J


def bott_from_orbitals(Phi, L):
    """Real-space Bott index B(t) = (1 / 2 pi) Im tr log(U_X U_Y U_X^dag U_Y^dag)
    for an orthonormal occupied frame Phi of shape (N, nocc)."""
    N = L * L
    xs = np.array([idx % L for idx in range(N)], dtype=np.float64)
    ys = np.array([idx // L for idx in range(N)], dtype=np.float64)
    ex = np.exp(2j * np.pi * xs / L)
    ey = np.exp(2j * np.pi * ys / L)
    UX = Phi.conj().T @ (ex[:, None] * Phi)
    UY = Phi.conj().T @ (ey[:, None] * Phi)
    # Polar-unitarize projected operators? No: standard Loring-Hastings Bott index uses
    # C = UX @ UY @ UX.conj().T @ UY.conj().T directly, eigvals of C!
    C = UX @ UY @ UX.conj().T @ UY.conj().T
    eigs_C = np.linalg.eigvals(C)
    B = float(np.sum(np.angle(eigs_C)) / (2.0 * np.pi))
    return B


def build_cavity_Vreal(L=12):
    """Reuse exact Round-35 FD cavity modes & Round-32 poles to build the real Feshbach
    potential matrix V_real (diagonal, at g_LM = 1) for configs: closed, 3ap, single, flat."""
    poles, mode_data = r35q.load_cavity_data()
    cav = r35q.build_potentials(poles, mode_data, [L])
    V_mats = {}
    for cfg in ["closed", "3ap", "single", "flat"]:
        v_diag = np.asarray(cav["potentials"][L][cfg]["V_real"], dtype=np.complex128)
        V_mats[cfg] = np.diag(v_diag)
    return V_mats


def main():
    banner("ROUND 36 / TRACK 5 — NON-EQUILIBRIUM QUENCH & FLOQUET TOPOLOGICAL 2D CAVITY QED")
    L = 12
    N = L * L
    q_flux = 4
    nocc = N // q_flux  # 36 filled states (lowest Hofstadter Chern band, C = -1)
    g_quench = 1.5

    H_hof = r35q.build_hofstadter(L, 1, q_flux, periodic=False)
    V_mats = build_cavity_Vreal(L)

    # Verify flat uniform-field null parity: flat V_real == 0 up to machine precision!
    flat_v_norm = float(np.max(np.abs(V_mats["flat"])))
    P(f"  Lattice: {L}x{L} (N={N}), Phi=1/{q_flux}, nocc={nocc}, g_quench={g_quench}")
    P(f"  Uniform-field null check: max |V_real(flat)| = {flat_v_norm:.3e}")

    # Initial state: ground state of CLOSED cavity at g = g_quench (t < 0)
    H_init = H_hof + (g_quench ** 2) * V_mats["closed"]
    evals0, evecs0 = np.linalg.eigh(H_init)
    Phi0 = evecs0[:, :nocc].copy()
    B0 = bott_from_orbitals(Phi0, L)
    J0 = chiral_edge_current(Phi0, H_hof, L)
    P(f"  Initial closed-cavity ground state (g={g_quench}): Bott B(0) = {B0:+.12f}, J_edge(0) = {J0:+.6f}")

    # -------------------------------------------------------------------------
    # H5A: Sudden Branch-B Vacuum Quench (t in [0, 40])
    # -------------------------------------------------------------------------
    banner("H5A: SUDDEN BRANCH-B VACUUM QUENCH (closed -> {3ap, single, flat, closed}, t in [0, 40])")
    dt = 0.5
    n_steps = 80  # t = 0, 0.5, ..., 40.0
    t_grid = np.linspace(0.0, dt * n_steps, n_steps + 1)

    max_unitarity_err = 0.0
    max_norm_err = 0.0
    h5a_res = {}

    for cfg in ["3ap", "single", "flat", "closed"]:
        H_post = H_hof + (g_quench ** 2) * V_mats[cfg]
        U_step = expm(-1j * H_post * dt)
        u_err = float(np.linalg.norm(U_step.conj().T @ U_step - np.eye(N)))
        max_unitarity_err = max(max_unitarity_err, u_err)

        Phi = Phi0.copy()
        echo_mb = np.zeros(n_steps + 1)
        bott_t = np.zeros(n_steps + 1)
        jedge_t = np.zeros(n_steps + 1)
        n_err_cfg = 0.0

        for k in range(n_steps + 1):
            # Norm/orthonormality check
            n_err = float(np.max(np.abs(np.sum(np.abs(Phi) ** 2, axis=0) - 1.0)))
            n_err_cfg = max(n_err_cfg, n_err)
            # Many-body Loschmidt echo L(t) = |det(Phi0^dag Phi(t))|^2
            ov = Phi0.conj().T @ Phi
            echo_mb[k] = float(abs(np.linalg.det(ov)) ** 2)
            bott_t[k] = bott_from_orbitals(Phi, L)
            jedge_t[k] = chiral_edge_current(Phi, H_hof, L)
            if k < n_steps:
                Phi = U_step @ Phi

        max_norm_err = max(max_norm_err, n_err_cfg)
        min_echo = float(np.min(echo_mb))
        mean_echo = float(np.mean(echo_mb))
        max_bott_dev = float(np.max(np.abs(bott_t - np.round(bott_t))))
        mean_j = float(np.mean(jedge_t))
        h5a_res[cfg] = {
            "unitarity_err": u_err, "max_norm_err": n_err_cfg,
            "min_echo": min_echo, "mean_echo": mean_echo,
            "max_bott_quant_err": max_bott_dev,
            "bott_min": float(np.min(bott_t)), "bott_max": float(np.max(bott_t)),
            "mean_j_edge": mean_j,
            "echo_t": echo_mb.tolist(), "bott_t": bott_t.tolist(), "jedge_t": jedge_t.tolist(),
        }
        P(f"  [{cfg:<6s}] ||U^dag U-I||={u_err:.2e} norm_err={n_err_cfg:.2e} | "
          f"L_min={min_echo:.6f} L_mean={mean_echo:.6f} | "
          f"B in [{np.min(bott_t):+.6f},{np.max(bott_t):+.6f}] (quant<= {max_bott_dev:.2e}) | "
          f"mean J_edge={mean_j:+.6f}")

    # Quantitative 3-aperture specificity check vs matched 17/60 single & flat null
    echo_diff_3ap_single = abs(h5a_res["3ap"]["mean_echo"] - h5a_res["single"]["mean_echo"]) / max(h5a_res["single"]["mean_echo"], 1e-12) * 100.0
    echo_diff_3ap_flat = abs(h5a_res["3ap"]["mean_echo"] - h5a_res["flat"]["mean_echo"]) / max(h5a_res["flat"]["mean_echo"], 1e-12) * 100.0
    j_diff_3ap_single = abs(h5a_res["3ap"]["mean_j_edge"] - h5a_res["single"]["mean_j_edge"]) / max(abs(h5a_res["single"]["mean_j_edge"]), 1e-12) * 100.0
    P(f"\n  H5A Specificity: |mean_L(3ap - single)| = {echo_diff_3ap_single:.4f}% (<5%: {echo_diff_3ap_single < 5.0}), "
      f"|mean_L(3ap - flat)| = {echo_diff_3ap_flat:.4f}%, |mean_J(3ap - single)| = {j_diff_3ap_single:.4f}%\n")

    # -------------------------------------------------------------------------
    # H5B: Floquet Periodic Branch-B Modulation g_LM(t) = g0 + g1 cos(Omega t)
    # -------------------------------------------------------------------------
    banner("H5B: FLOQUET PERIODIC MODULATION g_LM(t) = 0.75 + 0.75 cos(Omega t) & pi-ZONE GAPS")
    g0, g1 = 0.75, 0.75
    M_steps = 80
    omegas = [1.5, 2.5, 3.5]
    h5b_res = {}
    max_floquet_u_err = 0.0

    for Om in omegas:
        T_per = 2.0 * math.pi / Om
        dt_f = T_per / M_steps
        h5b_res[str(Om)] = {}
        P(f"\n  Drive frequency Omega = {Om:.2f} (period T = {T_per:.4f}, M_steps = {M_steps}):")
        for cfg in ["3ap", "single", "flat", "closed"]:
            U_F = np.eye(N, dtype=np.complex128)
            V = V_mats[cfg]
            for m in range(M_steps):
                t_mid = (m + 0.5) * dt_f
                gt = g0 + g1 * math.cos(Om * t_mid)
                Ht = H_hof + (gt * gt) * V
                U_F = expm(-1j * Ht * dt_f) @ U_F
            u_err = float(np.linalg.norm(U_F.conj().T @ U_F - np.eye(N)))
            max_floquet_u_err = max(max_floquet_u_err, u_err)
            # Quasi-energies eps in [-Omega/2, Omega/2] via U_F = exp(-i H_F T)
            eigs_F = np.linalg.eigvals(U_F)
            eps = np.sort(-np.angle(eigs_F) / T_per)
            # Largest bulk quasi-energy gap & pi-zone boundary gap around +-Omega/2
            gaps = np.diff(eps)
            pi_gap = float((eps[0] + Om) - eps[-1])  # gap across +-Omega/2 zone boundary!
            max_gap = float(np.max(gaps))
            gap_nocc = float(eps[nocc] - eps[nocc - 1])
            h5b_res[str(Om)][cfg] = {
                "unitarity_err": u_err, "pi_gap": pi_gap,
                "max_bulk_gap": max_gap, "gap_at_nocc": gap_nocc,
            }
            P(f"    [{cfg:<6s}] ||U_F^dag U_F-I||={u_err:.2e} | pi-zone gap={pi_gap:.6f} | "
              f"gap@nocc={gap_nocc:.6f} | max_bulk_gap={max_gap:.6f}")

    # Check 3-aperture vs matched single Floquet pi-gap specificity
    max_pi_rel_diff = 0.0
    for Om in omegas:
        g3 = h5b_res[str(Om)]["3ap"]["pi_gap"]
        gs = h5b_res[str(Om)]["single"]["pi_gap"]
        gf = h5b_res[str(Om)]["flat"]["pi_gap"]
        rel_s = abs(g3 - gs) / max(gs, 1e-12) * 100.0
        rel_f = abs(g3 - gf) / max(gf, 1e-12) * 100.0
        max_pi_rel_diff = max(max_pi_rel_diff, rel_s)
        P(f"  Omega={Om:.2f}: |pi_gap(3ap-single)|={rel_s:.4f}%, |pi_gap(3ap-flat)|={rel_f:.4f}%")

    unitarity_pass = (max_unitarity_err < 1e-12 and max_floquet_u_err < 1e-12 and max_norm_err < 1e-12)
    flat_null_pass = (flat_v_norm < 1e-12)
    h5a_3ap_specific = (echo_diff_3ap_single >= 5.0)
    h5b_3ap_specific = (max_pi_rel_diff >= 5.0)

    out_json = {
        "script": "round36_cavity_qed_floquet_quench.py",
        "L": L, "Phi": 1.0 / q_flux, "nocc": nocc, "g_quench": g_quench,
        "audit": {
            "max_quench_unitarity_err": max_unitarity_err,
            "max_floquet_unitarity_err": max_floquet_u_err,
            "max_norm_err": max_norm_err,
            "flat_V_real_max_abs": flat_v_norm,
            "unitarity_pass_lt_1e_12": unitarity_pass,
            "flat_null_pass": flat_null_pass,
        },
        "H5A": h5a_res,
        "H5B": h5b_res,
        "verdicts": {
            "echo_diff_3ap_vs_single_pct": echo_diff_3ap_single,
            "echo_diff_3ap_vs_flat_pct": echo_diff_3ap_flat,
            "jedge_diff_3ap_vs_single_pct": j_diff_3ap_single,
            "max_pi_gap_diff_3ap_vs_single_pct": max_pi_rel_diff,
            "H5A_3ap_specific_ge_5pct": h5a_3ap_specific,
            "H5B_3ap_specific_ge_5pct": h5b_3ap_specific,
        },
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round36_cavity_qed_floquet_quench.json').write_text(json.dumps(out_json, indent=2))

    banner("ROUND 36 / TRACK 5 SUMMARY")
    P(f"  PASS Unitarity (<1e-12) : {unitarity_pass} (quench={max_unitarity_err:.2e}, floquet={max_floquet_u_err:.2e}, norm={max_norm_err:.2e})")
    P(f"  PASS Flat null parity   : {flat_null_pass} (max|V_flat|={flat_v_norm:.2e})")
    P(f"  H5A 3ap-specific quench (>=5% vs matched single): {h5a_3ap_specific} ({echo_diff_3ap_single:.4f}%)")
    P(f"  H5B 3ap-specific Floquet pi-gap (>=5% vs single): {h5b_3ap_specific} ({max_pi_rel_diff:.4f}%)")
    P(f"  Wrote experiments/round36_cavity_qed_floquet_quench.json; runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
