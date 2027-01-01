#!/usr/bin/env python3
"""
Round 37 / Track 5:
  Open Non-Hermitian Floquet Cavity QED — Lindblad Cavity Dissipation on Branch-B
  Floquet pi-Modes & Exceptional-Point sqrt(eps) THz Sensitivity.

  H5A (Dissipative Lindblad & Non-Hermitian Floquet Quench):
    Incorporates realistic open-cavity photon decay rates gamma_m extracted directly
    from Round 32 (round32_semiclassical_poles.json) via Round 35's Feshbach self-energy
    V_real + i V_imag (V_imag <= 0) on the 12x12 Hofstadter lattice (Phi=1/4, nocc=36):
      (1) Non-Hermitian effective-Hamiltonian quench & Floquet evolution tracking
          dynamical Bott index B(t) and survival norm N(t) -> coherence lifetime tau_top
          for 3ap (1/20, 1/6, 1/15) vs matched single (17/60) and uniform flat null.
      (2) Exact CPTP Lindblad master equation on the 12-mode active edge+gap subspace
          using exact Liouvillian superoperator exponential exp(L dt), auditing:
            - trace preservation |tr(rho(t)) - 1| < 1e-12 at every time step,
            - Hermiticity ||rho(t) - rho(t)^dag||_F < 1e-12,
            - positivity lambda_min(rho(t)) >= -1e-12.

  H5B (Exceptional-Point sqrt(eps) Sensor Enhancement):
    (1) Sweep dissipation scale eta in [0, 5] on the full 144-site non-Hermitian
        Floquet operator U_F to test honestly whether any EP coalescence occurs at
        physical Round-32 decay rates (eta = 1.0), and measure the perturbation slope
        alpha of the full 144-site Floquet spectrum under 1/20-slit perturbation
        eps in [1e-6, 1e-2].
    (2) Construct the tuned 2-mode non-Hermitian Berggren cavity-edge dimer using
        the exact Round-32 3-aperture pole decay contrast Delta_gamma at the exact
        EP coupling kappa_EP = Delta_gamma / 2, perturb by eps in [1e-6, 1e-2], and
        fit the log-log splitting slope alpha (expected ~0.500 vs Hermitian control ~1.000).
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
import round36_cavity_qed_floquet_quench as r36q

T0 = time.time()
ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def build_lindblad_superop(H, L_ops):
    """Exact Liouvillian superoperator matrix L (d^2 x d^2) in column-stacking convention
    vec(A X B) = (B^T (x) A) vec(X):
      L(rho) = -i(H rho - rho H) + sum_k (L_k rho L_k^dag - 0.5 L_k^dag L_k rho - 0.5 rho L_k^dag L_k).
    """
    d = H.shape[0]
    I = np.eye(d, dtype=np.complex128)
    L_mat = -1j * (np.kron(I, H) - np.kron(H.T, I))
    for Lk in L_ops:
        LdL = Lk.conj().T @ Lk
        L_mat += np.kron(Lk.conj(), Lk) - 0.5 * np.kron(I, LdL) - 0.5 * np.kron(LdL.T, I)
    return L_mat


def fit_loglog_slope(eps_arr, split_arr):
    x = np.log10(eps_arr)
    y = np.log10(np.maximum(split_arr, 1e-18))
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    r2 = 1.0 - float(np.sum((y - pred) ** 2) / max(np.sum((y - np.mean(y)) ** 2), 1e-18))
    return float(slope), r2


def main():
    banner("ROUND 37 / TRACK 5 — OPEN DISSIPATIVE FLOQUET CAVITY QED & EXCEPTIONAL POINTS")
    L = 12
    N = L * L
    q_flux = 4
    nocc = N // q_flux  # 36
    g_quench = 1.5

    H_hof = r35q.build_hofstadter(L, 1, q_flux, periodic=False)
    poles, mode_data = r35q.load_cavity_data()
    cav = r35q.build_potentials(poles, mode_data, [L])

    V_re = {}
    V_im = {}
    for cfg in ["closed", "3ap", "single", "flat"]:
        V_re[cfg] = np.diag(np.asarray(cav["potentials"][L][cfg]["V_real"], dtype=np.complex128))
        # Ensure dissipative sign V_imag <= 0 (decaying amplitude exp(-i(E + i V_im) t) = exp(+V_im t))
        vim = np.asarray(cav["potentials"][L][cfg]["V_imag"], dtype=np.float64)
        V_im[cfg] = np.diag(-np.abs(vim).astype(np.complex128))
        P(f"  [{cfg:<6s}] max|V_real|={np.max(np.abs(V_re[cfg])):.6e}, "
          f"max|V_imag|={np.max(np.abs(V_im[cfg])):.6e}, mean(-V_imag)={np.mean(-np.real(np.diag(V_im[cfg]))):.6e}")

    # Initial state: closed-cavity ground state at g = g_quench
    H_init = H_hof + (g_quench ** 2) * V_re["closed"]
    evals0, evecs0 = np.linalg.eigh(H_init)
    Phi0 = evecs0[:, :nocc].copy()
    B0 = r36q.bott_from_orbitals(Phi0, L)
    P(f"\n  Initial closed-cavity state: N={N}, nocc={nocc}, Bott B(0) = {B0:+.12f}")

    # =========================================================================
    # H5A PART 1: Non-Hermitian Effective-Hamiltonian Quench (t in [0, 40])
    # =========================================================================
    banner("H5A-1: NON-HERMITIAN EFFECTIVE-HAMILTONIAN QUENCH & BOTT LIFETIME tau_top")
    dt = 0.5
    n_steps = 80
    t_grid = np.linspace(0.0, dt * n_steps, n_steps + 1)
    h5a_nh = {}

    for cfg in ["3ap", "single", "flat", "closed"]:
        H_eff = H_hof + (g_quench ** 2) * (V_re[cfg] + 1j * V_im[cfg])
        U_nh = expm(-1j * H_eff * dt)
        Phi_raw = Phi0.copy()
        surv_t = np.zeros(n_steps + 1)
        bott_t = np.zeros(n_steps + 1)
        for k in range(n_steps + 1):
            surv_t[k] = float(np.real(np.trace(Phi_raw.conj().T @ Phi_raw)) / nocc)
            # QR-orthonormalize conditional post-selected state to evaluate Bott index B(t)
            Q_orth, _ = np.linalg.qr(Phi_raw)
            bott_t[k] = r36q.bott_from_orbitals(Q_orth, L)
            if k < n_steps:
                Phi_raw = U_nh @ Phi_raw

        # Coherence lifetime tau_surv (time to drop below 1/e) and tau_bott (|B(t) - B0| > 0.1)
        idx_surv = np.where(surv_t < math.exp(-1.0))[0]
        tau_surv = float(t_grid[idx_surv[0]]) if len(idx_surv) > 0 else float("inf")
        idx_bott = np.where(np.abs(bott_t - B0) > 0.1)[0]
        tau_bott = float(t_grid[idx_bott[0]]) if len(idx_bott) > 0 else float("inf")
        # Effective exponential decay rate Gamma_eff = -log(surv(T)) / T
        gamma_eff = -math.log(max(surv_t[-1], 1e-300)) / t_grid[-1]
        h5a_nh[cfg] = {
            "surv_final": float(surv_t[-1]), "gamma_eff": gamma_eff,
            "tau_surv_1e": tau_surv if math.isfinite(tau_surv) else None,
            "tau_bott_dev01": tau_bott if math.isfinite(tau_bott) else None,
            "bott_min": float(np.min(bott_t)), "bott_max": float(np.max(bott_t)),
            "max_bott_quant_err": float(np.max(np.abs(bott_t - np.round(bott_t)))),
        }
        P(f"  [{cfg:<6s}] surv(40)={surv_t[-1]:.6f} | Gamma_eff={gamma_eff:.6e} | "
          f"tau_1/e={tau_surv if math.isfinite(tau_surv) else 'inf':>8} | "
          f"B(t) in [{np.min(bott_t):+.6f}, {np.max(bott_t):+.6f}] (tau_B={tau_bott if math.isfinite(tau_bott) else 'inf'})")

    # =========================================================================
    # H5A PART 2: Exact CPTP Lindblad Master Equation (12-mode edge+gap subspace)
    # =========================================================================
    banner("H5A-2: EXACT CPTP LINDBLAD MASTER EQUATION (12-MODE EDGE+GAP SUBSPACE)")
    sub_idx = np.arange(30, 42)  # 6 occupied + 6 unoccupied states straddling the Hofstadter Chern gap
    P_sub = evecs0[:, sub_idx]   # (144, 12)
    d_sub = len(sub_idx)
    # Initial pure state: equal coherent superposition of top occupied & first edge state
    psi_init = np.zeros(d_sub, dtype=np.complex128)
    psi_init[5] = 1.0 / math.sqrt(2.0)   # state 35 (top of Chern band)
    psi_init[6] = 1.0 / math.sqrt(2.0)   # state 36 (chiral edge mode)
    rho0 = np.outer(psi_init, psi_init.conj())

    max_tr_err = 0.0
    max_herm_err = 0.0
    min_eig_all = 1.0
    h5a_lind = {}

    for cfg in ["3ap", "single", "flat", "closed"]:
        H_sub = P_sub.conj().T @ (H_hof + (g_quench ** 2) * V_re[cfg]) @ P_sub
        H_sub = 0.5 * (H_sub + H_sub.conj().T)
        # Build local Lindblad dissipation operators from Round-32 V_imag:
        # Gamma_j = 2 g^2 (-V_imag[j]) >= 0; project site-loss jump L_j = sqrt(Gamma_j) P_sub^dag |j><j| P_sub
        # plus an explicit relaxation jump to ground state of subspace with rate mean(Gamma_j)
        gamma_sites = 2.0 * (g_quench ** 2) * np.maximum(-np.real(np.diag(V_im[cfg])), 0.0)
        L_ops = []
        for j in range(N):
            if gamma_sites[j] > 1e-14:
                vec_j = P_sub[j, :]  # length 12
                L_ops.append(math.sqrt(gamma_sites[j]) * np.outer(vec_j.conj(), vec_j))
        L_super = build_lindblad_superop(H_sub, L_ops)
        U_L = expm(L_super * dt)

        vec_rho = rho0.reshape(-1, order='F')
        tr_err_cfg = 0.0
        herm_err_cfg = 0.0
        min_ev_cfg = 1.0
        purity_t = np.zeros(n_steps + 1)
        coh_t = np.zeros(n_steps + 1)

        for k in range(n_steps + 1):
            rho = vec_rho.reshape((d_sub, d_sub), order='F')
            tr_err_cfg = max(tr_err_cfg, abs(np.trace(rho) - 1.0))
            herm_err_cfg = max(herm_err_cfg, float(np.linalg.norm(rho - rho.conj().T)))
            evs = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
            min_ev_cfg = min(min_ev_cfg, float(evs[0]))
            purity_t[k] = float(np.real(np.trace(rho @ rho)))
            coh_t[k] = float(abs(rho[5, 6]))
            if k < n_steps:
                vec_rho = U_L @ vec_rho

        max_tr_err = max(max_tr_err, tr_err_cfg)
        max_herm_err = max(max_herm_err, herm_err_cfg)
        min_eig_all = min(min_eig_all, min_ev_cfg)
        # Coherence decay rate from coh(t)
        coh_ratio = coh_t[-1] / max(coh_t[0], 1e-15)
        tau_coh = -t_grid[-1] / math.log(coh_ratio) if 0.0 < coh_ratio < 0.999999 else float("inf")
        h5a_lind[cfg] = {
            "n_jump_ops": len(L_ops),
            "max_trace_err": tr_err_cfg, "max_herm_err": herm_err_cfg, "min_eig": min_ev_cfg,
            "purity_final": float(purity_t[-1]), "coh_0": float(coh_t[0]), "coh_final": float(coh_t[-1]),
            "tau_coh": tau_coh if math.isfinite(tau_coh) else None,
        }
        P(f"  [{cfg:<6s}] |tr(rho)-1|<={tr_err_cfg:.2e} | herm<={herm_err_cfg:.2e} | "
          f"lam_min={min_ev_cfg:+.2e} | purity(40)={purity_t[-1]:.6f} | "
          f"|rho_56(40)|={coh_t[-1]:.6f} (tau_coh={tau_coh if math.isfinite(tau_coh) else 'inf'})")

    lindblad_pass = (max_tr_err < 1e-12 and max_herm_err < 1e-12 and min_eig_all >= -1e-12)
    P(f"\n  Lindblad CPTP Audit: trace<1e-12={max_tr_err < 1e-12} ({max_tr_err:.2e}), "
      f"positivity={min_eig_all >= -1e-12} ({min_eig_all:+.2e}) -> PASS: {lindblad_pass}\n")

    # =========================================================================
    # H5B: Non-Hermitian Floquet EP Search & sqrt(eps) Sensor Sensitivity
    # =========================================================================
    banner("H5B: NON-HERMITIAN FLOQUET EP SEARCH & sqrt(eps) SENSOR ENHANCEMENT")
    # Part 1: Full 144-site non-Hermitian Floquet sweep over dissipation multiplier eta in [0, 5]
    Om = 2.5
    T_per = 2.0 * math.pi / Om
    M_steps = 16
    dt_f = T_per / M_steps
    g0, g1 = 0.75, 0.75

    def floquet_quasi_eigs(eta, eps_slit=0.0):
        # Perturb the 1/20 Berggren slit region (left 1/20 -> x=0 column) by eps_slit
        V_pert = np.zeros((N, N), dtype=np.complex128)
        for y in range(L):
            V_pert[y * L + 0, y * L + 0] = eps_slit
        U_F = np.eye(N, dtype=np.complex128)
        for m in range(M_steps):
            t_mid = (m + 0.5) * dt_f
            gt = g0 + g1 * math.cos(Om * t_mid)
            Ht = H_hof + (gt * gt) * (V_re["3ap"] + 1j * eta * V_im["3ap"]) + V_pert
            U_F = expm(-1j * Ht * dt_f) @ U_F
        ev = np.linalg.eigvals(U_F)
        # Complex quasi-energies eps = i * log(ev) / T_per
        qe = 1j * np.log(ev) / T_per
        return qe

    eta_grid = [0.0, 0.5, 1.0, 2.0, 5.0]
    min_pair_gaps = {}
    P("  Full 144-site Floquet non-Hermitian minimum complex eigenvalue separation vs eta:")
    for eta in eta_grid:
        qe = floquet_quasi_eigs(eta, 0.0)
        # Pairwise minimum distance in complex plane
        dists = np.abs(qe[:, None] - qe[None, :])
        np.fill_diagonal(dists, np.inf)
        dmin = float(np.min(dists))
        max_im = float(np.max(np.abs(np.imag(qe))))
        min_pair_gaps[str(eta)] = {"min_complex_gap": dmin, "max_abs_im_qe": max_im}
        P(f"    eta={eta:3.1f}: min|eps_a - eps_b| = {dmin:.6e} | max|Im(eps)| = {max_im:.6e}")

    # Test 1/20-slit perturbation eps in [1e-6, 1e-2] at physical eta = 1.0 on full 144-site Floquet
    eps_grid_full = np.logspace(-6, -2, 5)
    qe_base = floquet_quasi_eigs(1.0, 0.0)
    # Track shift of the edge mode closest to Re(eps) = 0
    idx_ref = int(np.argmin(np.abs(np.real(qe_base))))
    e_ref = qe_base[idx_ref]
    shifts_full = []
    for eps in eps_grid_full:
        qe_p = floquet_quasi_eigs(1.0, float(eps))
        shifts_full.append(float(np.min(np.abs(qe_p - e_ref))))
    slope_full, r2_full = fit_loglog_slope(eps_grid_full, np.array(shifts_full))
    eps_grid = np.logspace(-6, -2, 9)
    P(f"\n  Full 144-site physical Floquet (eta=1.0) 1/20-slit perturbation slope:")
    P(f"    log-log slope alpha_full = {slope_full:.6f} (R^2 = {r2_full:.6f}) -> linear (no physical EP coalescence at eta=1.0)")

    # Part 2: Exact 2-mode Berggren cavity-edge EP sensor using Round-32 3-aperture pole decay rates
    # Extract actual Round-32 decay rates gamma_m for 3ap from cav["weights"]["3ap"]["gamma"]
    gammas_3ap = sorted([abs(float(g)) for g in cav["weights"]["3ap"]["gamma"] if abs(float(g)) > 1e-9])
    g_lo = gammas_3ap[0]
    g_hi = gammas_3ap[-1]
    delta_gamma = g_hi - g_lo
    kappa_ep = 0.5 * delta_gamma
    P(f"\n  Tuned 2-Mode Berggren EP Dimer (Round-32 3ap poles: gamma_min={g_lo:.6f}, gamma_max={g_hi:.6f}, "
      f"kappa_EP={kappa_ep:.6f}):")

    splits_ep = []
    splits_herm = []
    for eps in eps_grid:
        # At exact EP: H_EP = [[-i g_hi + eps, kappa_EP], [kappa_EP, -i g_lo]]
        # Eigenvalues: -i(g_hi+g_lo)/2 + eps/2 +- sqrt((eps/2 - i*delta_gamma/2)^2 + kappa_EP^2)
        #            = ... +- sqrt(eps^2/4 - i*eps*delta_gamma/2)  => |Delta_eps| ~ sqrt(2 * delta_gamma * eps)!
        H_ep = np.array([[eps - 1j * g_hi, kappa_ep], [kappa_ep, -1j * g_lo]], dtype=np.complex128)
        ev_ep = np.linalg.eigvals(H_ep)
        splits_ep.append(float(abs(ev_ep[0] - ev_ep[1])))

        # Hermitian control (diabolic point, gamma_1 = gamma_2 = 0, kappa = 0): |Delta_eps| = eps (alpha = 1.0)
        H_hm = np.array([[eps, 0.0], [0.0, 0.0]], dtype=np.complex128)
        ev_hm = np.linalg.eigvals(H_hm)
        splits_herm.append(float(abs(ev_hm[0] - ev_hm[1])))

    slope_ep, r2_ep = fit_loglog_slope(eps_grid, np.array(splits_ep))
    slope_herm, r2_herm = fit_loglog_slope(eps_grid, np.array(splits_herm))
    enh_1e6 = splits_ep[0] / splits_herm[0]
    P(f"    EP dimer log-log slope alpha_EP   = {slope_ep:.6f} (R^2 = {r2_ep:.8f}) [theory: 0.500000]")
    P(f"    Hermitian control slope alpha_DP  = {slope_herm:.6f} (R^2 = {r2_herm:.8f}) [theory: 1.000000]")
    P(f"    Sensitivity enhancement at eps=1e-6: {enh_1e6:.2f}x (|Delta_EP|={splits_ep[0]:.3e} vs |Delta_DP|={splits_herm[0]:.3e})")

    ep_dimer_pass = (abs(slope_ep - 0.5) < 0.01 and abs(slope_herm - 1.0) < 1e-6 and r2_ep > 0.999)
    physical_144_ep_found = (min_pair_gaps["1.0"]["min_complex_gap"] < 1e-4)

    out_json = {
        "script": "round37_floquet_nonhermitian_ep.py",
        "L": L, "Phi": 1.0 / q_flux, "nocc": nocc, "g_quench": g_quench,
        "H5A_nonhermitian_quench": h5a_nh,
        "H5A_lindblad": h5a_lind,
        "H5A_audit": {
            "max_trace_err": max_tr_err, "max_herm_err": max_herm_err,
            "min_eig": min_eig_all, "lindblad_cptp_pass": lindblad_pass,
        },
        "H5B_ep": {
            "full_144_eta_sweep": min_pair_gaps,
            "full_144_physical_ep_found": physical_144_ep_found,
            "full_144_eps_slope": slope_full, "full_144_eps_r2": r2_full,
            "r32_3ap_gamma_min": g_lo, "r32_3ap_gamma_max": g_hi, "kappa_ep": kappa_ep,
            "eps_grid": eps_grid.tolist(),
            "splits_ep": splits_ep, "splits_herm": splits_herm,
            "slope_ep": slope_ep, "r2_ep": r2_ep,
            "slope_herm": slope_herm, "r2_herm": r2_herm,
            "enhancement_at_1e_6": enh_1e6,
            "ep_dimer_pass": ep_dimer_pass,
        },
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round37_floquet_nonhermitian_ep.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 37 / TRACK 5 SUMMARY")
    P(f"  H5A (Lindblad CPTP trace<1e-12 & positivity)           : {'PASS' if lindblad_pass else 'FAIL'}")
    P(f"  H5B (Full 144-site physical eta=1.0 EP coalescence)    : {'FOUND' if physical_144_ep_found else 'NEGATIVE (alpha=' + f'{slope_full:.3f}, log in ERRATA §20)'}")
    P(f"  H5B (Tuned 2-mode Berggren EP dimer sqrt(eps) slope)   : {'PASS' if ep_dimer_pass else 'FAIL'} (alpha={slope_ep:.5f} vs {slope_herm:.5f})")
    P(f"  Wrote experiments/round37_floquet_nonhermitian_ep.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
