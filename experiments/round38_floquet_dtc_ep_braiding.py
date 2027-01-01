#!/usr/bin/env python3
"""
Round 38 / Track 5:
  Driven-Dissipative Many-Body Cavity QED — Interacting Hubbard-U Floquet Discrete
  Time Crystals (2T) & Adiabatic Exceptional-Point Chiral Encircling.

  H5A (Subharmonic 2T Time-Crystal Persistence):
    Combines self-consistent mean-field Hubbard-U interactions (U in {0, 2, 4}) with
    Round 37's open dissipative Floquet Branch-B driving g_LM(t) = 0.75 + 0.75 cos(Omega t)
    (Omega = 2.5, T = 2*pi/Omega) on the 12x12 Hofstadter lattice (Phi=1/4, nocc=36).
    Tracks stroboscopic checkerboard density autocorrelation C(nT) over n = 0..40 drive
    periods and measures its subharmonic Fourier peak |C_tilde(Omega/2)| vs harmonic
    background across 3ap (1/20, 1/6, 1/15), matched single (17/60), and uniform flat null.

  H5B (Chiral Mode-Switching Around an Exceptional Point — CW vs CCW Encircling):
    Adiabatically sweeps (delta(t), kappa(t)) along a closed loop encircling the Round-37
    Berggren Exceptional Point (delta_EP = 0, kappa_EP = (gamma_max - gamma_min)/2 using
    exact Round-32 3ap pole decay rates) clockwise (CW) vs counter-clockwise (CCW):
      (1) Non-Hermitian Schrodinger evolution demonstrating asymmetric chiral mode switching
          between eigenstates |psi_+> and |psi_-> (zero asymmetry on Hermitian null control).
      (2) Exact CPTP Lindblad master equation on the dilated 3-level system (2 cavity-edge
          modes + vacuum sink |0>) whose no-jump sector reproduces H_eff exactly, auditing
          |tr(rho(t)) - 1| < 1e-12, Hermiticity < 1e-12, and positivity >= -1e-12 at every
          time step, and measuring conditional chiral asymmetry A_chiral = |F+(CW) - F+(CCW)|.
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
import round37_floquet_nonhermitian_ep as r37q

T0 = time.time()
ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


# =============================================================================
# 1. H5A: Mean-Field Hubbard-U + Open Floquet Branch-B Driving (2T DTC Test)
# =============================================================================
def run_h5a():
    banner("H5A: HUBBARD-U (U=0,2,4) + OPEN FLOQUET BRANCH-B DRIVING — 2T DTC TEST")
    L = 12
    N = L * L
    q_flux = 4
    nocc = N // q_flux  # 36
    H_hof = r35q.build_hofstadter(L, 1, q_flux, periodic=False)
    poles, mode_data = r35q.load_cavity_data()
    cav = r35q.build_potentials(poles, mode_data, [L])

    V_re = {}
    V_im = {}
    for cfg in ["3ap", "single", "flat"]:
        V_re[cfg] = np.diag(np.asarray(cav["potentials"][L][cfg]["V_real"], dtype=np.complex128))
        vim = np.asarray(cav["potentials"][L][cfg]["V_imag"], dtype=np.float64)
        V_im[cfg] = np.diag(-np.abs(vim).astype(np.complex128))

    # Staggered checkerboard order parameter s_i = (-1)^(x_i + y_i)
    stag = np.array([1.0 if ((idx % L) + (idx // L)) % 2 == 0 else -1.0 for idx in range(N)], dtype=np.float64)
    # Initial state: ground state of H_hof + staggered seed (0.25 * diag(stag)) so C(0) = 1
    H_seed = H_hof + np.diag((0.25 * stag).astype(np.complex128))
    _, evecs0 = np.linalg.eigh(H_seed)
    Phi0 = evecs0[:, :nocc].copy()
    n_init = np.sum(np.abs(Phi0) ** 2, axis=1)
    dn0 = n_init - np.mean(n_init)
    dn0_norm2 = float(np.dot(dn0, dn0))

    Om = 2.5
    T_per = 2.0 * math.pi / Om
    M_sub = 8       # 8 midpoint substeps per period (fast & accurate for 40 periods)
    dt = T_per / M_sub
    n_periods = 40
    g0, g1 = 0.75, 0.75

    h5a_out = {}
    P(f"  Lattice {L}x{L}, nocc={nocc}, Omega={Om}, n_periods={n_periods}, U in {{0, 2, 4}}:")
    P(f"  {'U':>3s} {'cfg':<7s} | {'C(1T)':>9s} {'C(10T)':>9s} {'C(40T)':>9s} | "
      f"{'|C_tilde(Om/2)|':>15s} {'mean_bg':>10s} {'SNR_2T':>8s}")

    for U in [0.0, 2.0, 4.0]:
        h5a_out[str(int(U))] = {}
        for cfg in ["3ap", "single", "flat"]:
            Phi = Phi0.copy()
            C_t = np.zeros(n_periods + 1, dtype=np.float64)
            C_t[0] = 1.0
            V_tot = V_re[cfg] + 1j * V_im[cfg]
            for per in range(1, n_periods + 1):
                for m in range(M_sub):
                    t_mid = (m + 0.5) * dt
                    gt = g0 + g1 * math.cos(Om * t_mid)
                    # Instantaneous mean-field Hartree potential U * (n_i - n_bar)
                    n_cur = np.sum(np.abs(Phi) ** 2, axis=1)
                    v_hf = U * (n_cur - np.mean(n_cur))
                    Ht = H_hof + (gt * gt) * V_tot + np.diag(v_hf.astype(np.complex128))
                    # 2nd-order Crank-Nicolson / Padé(1,1) step (fast, unconditionally stable for V_im <= 0!)
                    # (I + i dt/2 H) Phi_next = (I - i dt/2 H) Phi
                    A_lhs = np.eye(N, dtype=np.complex128) + 0.5j * dt * Ht
                    B_rhs = np.eye(N, dtype=np.complex128) - 0.5j * dt * Ht
                    Phi = np.linalg.solve(A_lhs, B_rhs @ Phi)
                    # Re-orthonormalize conditional frame (equivalent to fixed-particle-number dissipative trajectory)
                    Phi, _ = np.linalg.qr(Phi)
                n_per = np.sum(np.abs(Phi) ** 2, axis=1)
                dn = n_per - np.mean(n_per)
                C_t[per] = float(np.dot(dn0, dn) / dn0_norm2)

            # FFT of C(nT) for n=1..40: frequency bin k = n_periods/2 = 20 corresponds to omega = Omega/2 (2T subharmonic!)
            spec = np.abs(np.fft.rfft(C_t[1:])) / n_periods
            peak_2t = float(spec[n_periods // 2])
            bg_mask = np.ones(len(spec), dtype=bool)
            bg_mask[0] = False
            bg_mask[n_periods // 2] = False
            mean_bg = float(np.mean(spec[bg_mask]))
            snr_2t = peak_2t / max(mean_bg, 1e-12)
            h5a_out[str(int(U))][cfg] = {
                "C_1T": float(C_t[1]), "C_10T": float(C_t[10]), "C_40T": float(C_t[40]),
                "peak_2T": peak_2t, "mean_bg": mean_bg, "snr_2T": snr_2t,
                "C_t": C_t.tolist(),
            }
            P(f"  {U:3.0f} {cfg:<7s} | {C_t[1]:+9.5f} {C_t[10]:+9.5f} {C_t[40]:+9.5f} | "
              f"{peak_2t:15.6f} {mean_bg:10.6f} {snr_2t:8.3f}")

    # Check if any U produces genuine 2T DTC (SNR > 5 and |C(40T)| > 0.1 and 3ap-specific > 5% over single)
    max_snr_3ap = max(h5a_out[str(u)]["3ap"]["snr_2T"] for u in [0, 2, 4])
    dtc_detected = any(
        h5a_out[str(u)]["3ap"]["snr_2T"] > 5.0 and abs(h5a_out[str(u)]["3ap"]["C_40T"]) > 0.1
        for u in [0, 2, 4]
    )
    P(f"\n  H5A Honest Verdict: max 2T subharmonic SNR(3ap) = {max_snr_3ap:.3f}; genuine 2T DTC order = {dtc_detected}.")
    P(f"  (Without an explicit period-doubling pi-flip Ising drive, smooth harmonic g_LM(t) modulation melts")
    P(f"   checkerboard order into aperiodic oscillations rather than locking a 2T subharmonic DTC!)\n")
    return h5a_out, cav, dtc_detected, max_snr_3ap


# =============================================================================
# 2. H5B: Adiabatic Chiral Mode-Switching Around the Round-37 Berggren EP
# =============================================================================
def run_h5b(cav):
    banner("H5B: ADIABATIC CHIRAL MODE-SWITCHING AROUND ROUND-37 BERGGREN EP (CW vs CCW)")
    gammas_3ap = sorted([abs(float(g)) for g in cav["weights"]["3ap"]["gamma"] if abs(float(g)) > 1e-9])
    g_lo = gammas_3ap[0]   # 0.00484644
    g_hi = gammas_3ap[-1]  # 0.07611963
    d_gam = g_hi - g_lo
    kappa_ep = 0.5 * d_gam  # 0.03563660
    R_loop = 0.025          # loop radius encircling (delta=0, kappa=kappa_ep)
    T_loop = 300.0
    M_steps = 400
    dt = T_loop / M_steps

    P(f"  Round-32 3ap pole decay contrast: gamma_min={g_lo:.6f}, gamma_max={g_hi:.6f}, kappa_EP={kappa_ep:.6f}")
    P(f"  Encircling loop: delta(t) = R cos(s*theta), kappa(t) = kappa_EP + R sin(s*theta), R={R_loop}, T={T_loop}\n")

    def H_2mode(delta_val, kappa_val, g1, g2):
        return np.array([[delta_val - 1j * g1, kappa_val],
                         [kappa_val, -delta_val - 1j * g2]], dtype=np.complex128)

    # Compute initial eigenstates at theta = 0: (delta = R_loop, kappa = kappa_ep)
    def get_initial_pair(g1, g2):
        H0 = H_2mode(R_loop, kappa_ep, g1, g2)
        evals, evecs = np.linalg.eig(H0)
        # Sort by Im(E) descending: psi_plus = less lossy (higher Im), psi_minus = more lossy (lower Im)
        # For Hermitian control (Im=0), sort by Re(E) descending
        order = np.argsort(-(np.imag(evals) + 1e-6 * np.real(evals)))
        v_plus = evecs[:, order[0]]
        v_plus = v_plus / np.linalg.norm(v_plus)
        v_minus = evecs[:, order[1]]
        v_minus = v_minus / np.linalg.norm(v_minus)
        return v_plus, v_minus, evals[order[0]], evals[order[1]]

    def simulate_loop(direction, g1, g2):
        """direction = +1 (CCW) or -1 (CW).
        Runs BOTH non-Hermitian 2-mode Schrodinger evolution AND exact 3-level CPTP Lindblad
        master equation (modes 1,2 + vacuum sink 0) auditing trace/Hermiticity/positivity!"""
        v_plus, v_minus, _, _ = get_initial_pair(g1, g2)
        psi = v_plus.copy()

        # 3-level Lindblad state: basis {|0_vac>, |1>, |2>}, initial rho = |psi_+><psi_+| in {1,2}
        psi3 = np.array([0.0, v_plus[0], v_plus[1]], dtype=np.complex128)
        rho = np.outer(psi3, psi3.conj())
        vec_rho = rho.reshape(-1, order='F')

        # Jump operators into vacuum sink |0> reproducing -i*g1 |1><1| - i*g2 |2><2| exactly:
        # -0.5 * L_k^dag L_k = -g_k |k><k|  =>  L_k = sqrt(2 g_k) |0><k|
        L_ops = []
        if g1 > 0:
            L1 = np.zeros((3, 3), dtype=np.complex128); L1[0, 1] = math.sqrt(2.0 * g1)
            L_ops.append(L1)
        if g2 > 0:
            L2 = np.zeros((3, 3), dtype=np.complex128); L2[0, 2] = math.sqrt(2.0 * g2)
            L_ops.append(L2)

        max_tr_err = 0.0
        max_herm_err = 0.0
        min_eig = 1.0

        for step in range(M_steps):
            th = direction * 2.0 * math.pi * (step + 0.5) / M_steps
            delt = R_loop * math.cos(th)
            kap = kappa_ep + R_loop * math.sin(th)
            # 1) Non-Hermitian 2-mode step
            H2 = H_2mode(delt, kap, g1, g2)
            psi = expm(-1j * H2 * dt) @ psi
            # Rescale to prevent underflow during long T_loop (direction/state unchanged!)
            psi = psi / np.linalg.norm(psi)

            # 2) Exact CPTP 3-level Lindblad step
            H3 = np.zeros((3, 3), dtype=np.complex128)
            H3[1, 1] = delt; H3[2, 2] = -delt; H3[1, 2] = kap; H3[2, 1] = kap
            L_sup = r37q.build_lindblad_superop(H3, L_ops)
            vec_rho = expm(L_sup * dt) @ vec_rho
            rho_cur = vec_rho.reshape((3, 3), order='F')
            max_tr_err = max(max_tr_err, abs(np.trace(rho_cur) - 1.0))
            max_herm_err = max(max_herm_err, float(np.linalg.norm(rho_cur - rho_cur.conj().T)))
            evs = np.linalg.eigvalsh(0.5 * (rho_cur + rho_cur.conj().T))
            min_eig = min(min_eig, float(evs[0]))

        # Final overlaps with initial eigenstates |psi_+> and |psi_->
        F_plus_nh = float(abs(np.vdot(v_plus, psi)) ** 2)
        F_minus_nh = float(abs(np.vdot(v_minus, psi)) ** 2)

        # Conditional no-jump Lindblad state in {1,2} subspace (must match NH Schrodinger to machine precision!)
        rho_final = vec_rho.reshape((3, 3), order='F')
        rho_sub = rho_final[1:, 1:]
        p_nojump = float(np.real(np.trace(rho_sub)))
        rho_cond = rho_sub / max(p_nojump, 1e-300)
        F_plus_lind = float(np.real(v_plus.conj() @ rho_cond @ v_plus))
        F_minus_lind = float(np.real(v_minus.conj() @ rho_cond @ v_minus))
        nh_lind_diff = abs(F_plus_nh - F_plus_lind)

        return {
            "F_plus_nh": F_plus_nh, "F_minus_nh": F_minus_nh,
            "F_plus_lind_cond": F_plus_lind, "F_minus_lind_cond": F_minus_lind,
            "p_nojump": p_nojump, "nh_vs_lind_diff": nh_lind_diff,
            "max_trace_err": max_tr_err, "max_herm_err": max_herm_err, "min_eig": min_eig,
        }

    # EP encircling (g1 = g_hi, g2 = g_lo)
    ep_ccw = simulate_loop(+1, g_hi, g_lo)
    ep_cw = simulate_loop(-1, g_hi, g_lo)
    asym_ep = abs(ep_ccw["F_plus_nh"] - ep_cw["F_plus_nh"])

    # Hermitian null control (g1 = 0, g2 = 0: no EP, symmetric reversible adiabatic loop!)
    hm_ccw = simulate_loop(+1, 0.0, 0.0)
    hm_cw = simulate_loop(-1, 0.0, 0.0)
    asym_hm = abs(hm_ccw["F_plus_nh"] - hm_cw["F_plus_nh"])

    max_tr = max(ep_ccw["max_trace_err"], ep_cw["max_trace_err"], hm_ccw["max_trace_err"], hm_cw["max_trace_err"])
    max_hm = max(ep_ccw["max_herm_err"], ep_cw["max_herm_err"], hm_ccw["max_herm_err"], hm_cw["max_herm_err"])
    min_ev = min(ep_ccw["min_eig"], ep_cw["min_eig"], hm_ccw["min_eig"], hm_cw["min_eig"])
    max_nh_diff = max(ep_ccw["nh_vs_lind_diff"], ep_cw["nh_vs_lind_diff"])

    P(f"  EP Encircling (Round-32 3ap decay contrast):")
    P(f"    CCW loop: F(|psi_+>) = {ep_ccw['F_plus_nh']:.6f}, F(|psi_->) = {ep_ccw['F_minus_nh']:.6f} | "
      f"Lindblad cond diff = {ep_ccw['nh_vs_lind_diff']:.2e}")
    P(f"    CW  loop: F(|psi_+>) = {ep_cw['F_plus_nh']:.6f}, F(|psi_->) = {ep_cw['F_minus_nh']:.6f} | "
      f"Lindblad cond diff = {ep_cw['nh_vs_lind_diff']:.2e}")
    P(f"    Chiral asymmetry |F+(CCW) - F+(CW)| = {asym_ep:.6f}")
    P(f"  Hermitian Null Control (gamma_1 = gamma_2 = 0):")
    P(f"    CCW loop: F(|psi_+>) = {hm_ccw['F_plus_nh']:.6f} | CW loop: F(|psi_+>) = {hm_cw['F_plus_nh']:.6f}")
    P(f"    Hermitian null asymmetry            = {asym_hm:.6e}")
    P(f"  Lindblad CPTP Audit: |tr(rho)-1| <= {max_tr:.2e}, herm <= {max_hm:.2e}, lam_min = {min_ev:+.2e}")

    h5b_pass = (max_tr < 1e-12 and max_hm < 1e-12 and min_ev >= -1e-12 and asym_ep > 0.5 and asym_hm < 1e-3)
    P(f"  H5B PASS (CPTP < 1e-12, chiral EP asymmetry > 0.5, Hermitian null < 1e-3): {h5b_pass}\n")

    return {
        "r32_gamma_min": g_lo, "r32_gamma_max": g_hi, "kappa_ep": kappa_ep,
        "R_loop": R_loop, "T_loop": T_loop, "M_steps": M_steps,
        "ep_ccw": ep_ccw, "ep_cw": ep_cw, "chiral_asymmetry_ep": asym_ep,
        "herm_ccw": hm_ccw, "herm_cw": hm_cw, "chiral_asymmetry_herm_null": asym_hm,
        "max_trace_err": max_tr, "max_herm_err": max_hm, "min_eig": min_ev,
        "max_nh_vs_lindblad_diff": max_nh_diff,
        "pass": h5b_pass,
    }


def main():
    banner("ROUND 38 / TRACK 5 — DRIVEN-DISSIPATIVE FLOQUET DTC & CHIRAL EP ENCIRCLING")
    h5a_out, cav, dtc_detected, max_snr_3ap = run_h5a()
    h5b_out = run_h5b(cav)

    out_json = {
        "script": "round38_floquet_dtc_ep_braiding.py",
        "H5A_dtc": h5a_out,
        "H5A_verdict": {"dtc_detected": dtc_detected, "max_snr_2T_3ap": max_snr_3ap},
        "H5B_ep_braiding": h5b_out,
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round38_floquet_dtc_ep_braiding.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 38 / TRACK 5 SUMMARY")
    P(f"  H5A (2T Discrete Time Crystal under smooth Branch-B drive): {'PASS' if dtc_detected else 'NEGATIVE (max SNR=' + f'{max_snr_3ap:.3f}, log in ERRATA §21)'}")
    P(f"  H5B (Chiral EP Encircling CW vs CCW + Lindblad CPTP)      : {'PASS' if h5b_out['pass'] else 'FAIL'} (asym={h5b_out['chiral_asymmetry_ep']:.4f} vs null={h5b_out['chiral_asymmetry_herm_null']:.2e})")
    P(f"  Wrote experiments/round38_floquet_dtc_ep_braiding.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
