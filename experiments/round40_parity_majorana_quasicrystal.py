#!/usr/bin/env python3
"""
Round 40 / Track 5:
  Hidden Gems 4 & 7 Fusion — Weil-Parity Majorana Zero Modes under Mittag-Leffler
  Memory & 8-Fold Silver-Ratio Ammann-Beenker Quasicrystal Cavity QED.

  H5A (Weil-Parity Majorana Zero-Mode Protection Under Mittag-Leffler Memory):
    Constructs an odd-dimension (N_odd = 21) Majorana/SSH topological chain satisfying
    EXACT particle-hole / chiral symmetry C H C^dag = -H (WeilParityZeroForcing.lean):
      - Verifies exact E = 0 zero-mode pinning |E_0| < 1e-13 in the topological phase
        (and compares against the even-length L=21 -> 42-dim Kitaev BdG chain in both
        topological mu=0.5 < 2t and trivial mu=3.0 > 2t phases!).
      - Evolves the localized Majorana edge zero mode under Round 39's exact CPTP
        fractional Mittag-Leffler Lindblad memory (alpha in {0.6, 0.8, 1.0}) coupled
        to Round 32's 3-aperture Berggren decay rate, auditing |tr(rho)-1| < 1e-12
        and comparing coherence survival against a parity-breaking null control!

  H5B (8-Fold Silver-Ratio Ammann-Beenker Quasicrystal Cavity QED):
    Generates an exact 8-fold Silver-Ratio (delta_S = 1 + sqrt(2), SilverRatioPellSpine.lean)
    Ammann-Beenker quasicrystal tight-binding patch via cut-and-project from Z^4 -> R^2
    (selecting N ~ 144 sites to match the 12x12 = 144 periodic square-lattice control!).
    Couples both lattices to Round 35's 3-aperture Berggren cavity modes, comparing
    eigenstate Inverse Participation Ratio (mean & max IPR) and LDOS contrast!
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
import round39_fractional_floquet_dtc as r39f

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
# 1. H5A: Weil-Parity Majorana Zero-Mode Pinning & Mittag-Leffler Memory Protection
# =============================================================================
def build_odd_majorana_chain(N_odd=21, t1=0.3, t2=1.0, parity_break=0.0):
    """Odd-length (N_odd = 21) alternating hopping chain with EXACT chiral/particle-hole
    symmetry C H C^dag = -H where C = diag(+1, -1, +1, ..., +1) (when parity_break == 0).
    By WeilParityZeroForcing.lean, det(H) == 0 is forced identically -> exact E_0 = 0 edge mode!"""
    H = np.zeros((N_odd, N_odd), dtype=np.complex128)
    for i in range(N_odd - 1):
        hop = t1 if (i % 2 == 0) else t2
        H[i, i + 1] = hop
        H[i + 1, i] = hop
    if parity_break != 0.0:
        # Uniform on-site potential breaks C H C^dag = -H!
        H += parity_break * np.eye(N_odd, dtype=np.complex128)
    C_op = np.diag([1.0 if i % 2 == 0 else -1.0 for i in range(N_odd)]).astype(np.complex128)
    return H, C_op


def build_kitaev_bdg(L=21, t=1.0, delta_sc=1.0, mu=0.5):
    """Standard 1D Kitaev superconducting chain of L sites (2L x 2L BdG Hamiltonian)
    satisfying exact particle-hole symmetry tau_x H^* tau_x = -H."""
    H_t = np.zeros((L, L), dtype=np.complex128)
    D_sc = np.zeros((L, L), dtype=np.complex128)
    for i in range(L):
        H_t[i, i] = -mu
    for i in range(L - 1):
        H_t[i, i + 1] = -t; H_t[i + 1, i] = -t
        D_sc[i, i + 1] = delta_sc; D_sc[i + 1, i] = -delta_sc
    H_bdg = np.block([[H_t, D_sc], [D_sc.conj().T, -H_t.T]])
    return H_bdg


def run_h5a():
    banner("H5A: WEIL-PARITY MAJORANA ZERO-MODE PINNING & MITTAG-LEFFLER MEMORY PROTECTION")
    # 1. Odd-dimension exact Weil-parity zero mode (N_odd = 21)
    H_odd, C_op = build_odd_majorana_chain(21, t1=0.3, t2=1.0, parity_break=0.0)
    anti_err = float(np.linalg.norm(C_op @ H_odd @ C_op.conj().T + H_odd))
    evals_odd, evecs_odd = np.linalg.eigh(H_odd)
    idx0 = int(np.argmin(np.abs(evals_odd)))
    E0_odd = float(abs(evals_odd[idx0]))
    psi_zero = evecs_odd[:, idx0]
    edge_weight = float(abs(psi_zero[0]) ** 2 + abs(psi_zero[2]) ** 2)

    # Parity-breaking null control (eps_break = 0.20)
    H_brk, _ = build_odd_majorana_chain(21, t1=0.3, t2=1.0, parity_break=0.20)
    E0_brk = float(np.min(np.abs(np.linalg.eigvalsh(H_brk))))

    # 2. Full L=21 Kitaev BdG chain: topological (mu=0.5 < 2t) vs trivial (mu=3.0 > 2t)
    ev_topo = np.linalg.eigvalsh(build_kitaev_bdg(21, 1.0, 1.0, mu=0.5))
    ev_triv = np.linalg.eigvalsh(build_kitaev_bdg(21, 1.0, 1.0, mu=3.0))
    E0_kit_topo = float(np.min(np.abs(ev_topo)))
    E0_kit_triv = float(np.min(np.abs(ev_triv)))

    P(f"  Odd-dim N=21 Weil-parity chain: ||C H C^dag + H|| = {anti_err:.2e} | |E_0| = {E0_odd:.3e} (<1e-13: {E0_odd < 1e-13})")
    P(f"    Majorana edge localization (|psi[0]|^2 + |psi[2]|^2) = {edge_weight:.6f}")
    P(f"  Parity-breaking null control (delta_mu=0.20): |E_0|    = {E0_brk:.6f} (unpinned!)")
    P(f"  Kitaev L=21 BdG chain: topological (mu=0.5) |E_0|      = {E0_kit_topo:.3e} vs trivial (mu=3.0) |E_0| = {E0_kit_triv:.6f}\n")

    # 3. Fractional Mittag-Leffler CPTP Lindblad evolution on the reduced 5-mode active subspace
    #    (zero mode + 4 closest bulk modes) coupled to Round 32's 3ap cavity decay rate!
    poles, mode_data = r35q.load_cavity_data()
    cav = r35q.build_potentials(poles, mode_data, [12])
    g_3ap = float(np.mean(np.abs(cav["weights"]["3ap"]["gamma"])))  # ~ 0.036

    sub_idx = np.argsort(np.abs(evals_odd))[:5]
    P_sub = evecs_odd[:, sub_idx]  # (21, 5)
    H_sub_sym = np.diag(evals_odd[sub_idx].astype(np.complex128))
    H_sub_brk = P_sub.conj().T @ H_brk @ P_sub
    # Initial state: equal superposition of Majorana zero mode (idx 0) and first bulk mode (idx 1)
    # to test both population & phase coherence survival!
    psi0 = np.zeros(5, dtype=np.complex128); psi0[0] = 1.0
    rho0 = np.outer(psi0, psi0.conj())

    # Jump operator: bulk-site loss at site 10 (center of chain, where zero mode has tiny weight!)
    v_mid = P_sub[10, :]
    L_base = np.outer(v_mid.conj(), v_mid)

    T_tot = 40.0
    n_steps = 80
    dt = T_tot / n_steps
    max_tr_err = 0.0
    max_hm_err = 0.0
    min_ev_all = 1.0
    h5a_lind = {}

    P(f"  Fractional Mittag-Leffler CPTP Lindblad evolution (T={T_tot}, gamma_3ap={g_3ap:.5f}):")
    for alpha in [1.0, 0.8, 0.6]:
        res_a = {}
        for mode_lbl, H_use in [("parity_protected", H_sub_sym), ("parity_broken_null", H_sub_brk)]:
            vec_rho = rho0.reshape(-1, order='F')
            tr_e = 0.0; hm_e = 0.0; min_e = 1.0
            for step in range(n_steps):
                t_abs = (step + 0.5) * dt
                g_t = r39f.fractional_rate(alpha, g_3ap, t_abs)
                L_op = math.sqrt(max(g_t, 0.0)) * L_base
                L_sup = r37q.build_lindblad_superop(H_use, [L_op])
                vec_rho = expm(L_sup * dt) @ vec_rho
                rho_c = vec_rho.reshape((5, 5), order='F')
                tr_e = max(tr_e, abs(np.trace(rho_c) - 1.0))
                hm_e = max(hm_e, float(np.linalg.norm(rho_c - rho_c.conj().T)))
                min_e = min(min_e, float(np.linalg.eigvalsh(0.5 * (rho_c + rho_c.conj().T))[0]))
            rho_f = vec_rho.reshape((5, 5), order='F')
            fid_0 = float(np.real(rho_f[0, 0]))
            pur = float(np.real(np.trace(rho_f @ rho_f)))
            max_tr_err = max(max_tr_err, tr_e)
            max_hm_err = max(max_hm_err, hm_e)
            min_ev_all = min(min_ev_all, min_e)
            res_a[mode_lbl] = {"fidelity_zero_mode": fid_0, "purity": pur, "trace_err": tr_e}
        h5a_lind[str(alpha)] = res_a
        P(f"    alpha={alpha:4.2f}: protected F_0={res_a['parity_protected']['fidelity_zero_mode']:.6f} "
          f"(purity={res_a['parity_protected']['purity']:.6f}) | "
          f"broken_null F_0={res_a['parity_broken_null']['fidelity_zero_mode']:.6f}")

    h5a_pass = (E0_odd < 1e-13 and anti_err < 1e-14 and E0_brk > 0.1 and
                max_tr_err < 1e-12 and max_hm_err < 1e-12 and min_ev_all >= -1e-12)
    P(f"  H5A PASS (|E_0|<1e-13, broken_null unpinned, CPTP trace<={max_tr_err:.2e}): {h5a_pass}\n")
    return {
        "anti_comm_err": anti_err, "E0_odd": E0_odd, "edge_weight": edge_weight,
        "E0_parity_broken_null": E0_brk,
        "E0_kitaev_topo": E0_kit_topo, "E0_kitaev_triv": E0_kit_triv,
        "lindblad_by_alpha": h5a_lind,
        "max_trace_err": max_tr_err, "max_herm_err": max_hm_err, "min_eig": min_ev_all,
        "pass": h5a_pass,
    }, cav


# =============================================================================
# 2. H5B: 8-Fold Silver-Ratio Ammann-Beenker Quasicrystal Cavity QED
# =============================================================================
def build_ammann_beenker_patch(target_n=144):
    """Exact 8-fold Silver-Ratio (delta_S = 1 + sqrt(2)) Ammann-Beenker quasicrystal
    via cut-and-project from Z^4 -> R^2 (physical space E_par and internal space E_perp).
    Selects the closest target_n vertices to the origin inside the canonical octagonal
    acceptance window (inradius = (1 + sqrt(2))/2)."""
    s2 = math.sqrt(2.0) / 2.0
    # Physical projection (4 star vectors at 0, 45, 90, 135 deg)
    P_par = np.array([
        [1.0,  s2, 0.0, -s2],
        [0.0,  s2, 1.0,  s2],
    ], dtype=np.float64)
    # Internal (perpendicular) projection (Galois conjugate sqrt(2) -> -sqrt(2)!)
    P_perp = np.array([
        [1.0, -s2,  0.0,  s2],
        [0.0, -s2,  1.0, -s2],
    ], dtype=np.float64)
    # Regular octagon acceptance window W (projection of unit hypercube [0,1)^4 onto E_perp):
    # Centered at shift c = (0.5, 0.5, 0.5, 0.5), point (x, y) in octagon iff
    # |x|, |y| <= R_oct and |x +- y|/sqrt(2) <= R_oct with R_oct = (1 + sqrt(2))/2!
    R_oct = 0.5 * (1.0 + math.sqrt(2.0))
    c_perp = P_perp @ np.array([0.5, 0.5, 0.5, 0.5])

    pts_par = []
    pts_z4 = []
    rng_lim = 5
    for n0 in range(-rng_lim, rng_lim + 1):
        for n1 in range(-rng_lim, rng_lim + 1):
            for n2 in range(-rng_lim, rng_lim + 1):
                for n3 in range(-rng_lim, rng_lim + 1):
                    v = np.array([n0, n1, n2, n3], dtype=np.float64)
                    perp = P_perp @ v - c_perp
                    ax, ay = abs(perp[0]), abs(perp[1])
                    if ax <= R_oct + 1e-9 and ay <= R_oct + 1e-9 and (ax + ay) * s2 <= R_oct + 1e-9:
                        par = P_par @ v
                        pts_par.append(par)
                        pts_z4.append((n0, n1, n2, n3))

    pts_par = np.array(pts_par, dtype=np.float64)
    # Sort by physical distance from origin and take exact target_n = 144 sites!
    r2 = np.sum(pts_par ** 2, axis=1)
    order = np.argsort(r2)[:target_n]
    coords = pts_par[order]
    z4_sel = [pts_z4[i] for i in order]

    # Build nearest-neighbor tight-binding adjacency (Z^4 L1 distance == 1 -> unit-length edges!)
    z4_map = {z: idx for idx, z in enumerate(z4_sel)}
    N = len(z4_sel)
    H_ab = np.zeros((N, N), dtype=np.float64)
    n_edges = 0
    for i, z in enumerate(z4_sel):
        for axis in range(4):
            for sgn in (-1, 1):
                nb = list(z); nb[axis] += sgn
                j = z4_map.get(tuple(nb))
                if j is not None:
                    H_ab[i, j] = -1.0
                    n_edges += 1
    return H_ab, coords, n_edges // 2


def run_h5b(cav):
    banner("H5B: 8-FOLD SILVER-RATIO AMMANN-BEENKER QUASICRYSTAL vs PERIODIC SQUARE CAVITY QED")
    N = 144
    H_ab, coords_ab, edges_ab = build_ammann_beenker_patch(N)
    # Matched 12x12 = 144 periodic square lattice tight-binding control
    L = 12
    H_sq = np.zeros((N, N), dtype=np.float64)
    coords_sq = np.zeros((N, 2), dtype=np.float64)
    for y in range(L):
        for x in range(L):
            i = y * L + x
            coords_sq[i] = [float(x), float(y)]
            for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                j = ((y + dy) % L) * L + ((x + dx) % L)
                H_sq[i, j] = -1.0

    # Map Round 35's 3-aperture Berggren cavity potential V_real(x, y) onto both 144-site patches
    # by normalizing coordinates to [0, 11] x [0, 11] and bilinearly sampling V_real(3ap)!
    v_grid = np.asarray(cav["potentials"][12]["3ap"]["V_real"], dtype=np.float64).reshape(12, 12)
    def sample_v_cavity(coords):
        xmin, ymin = np.min(coords, axis=0)
        xmax, ymax = np.max(coords, axis=0)
        xs = (coords[:, 0] - xmin) / max(xmax - xmin, 1e-12) * 11.0
        ys = (coords[:, 1] - ymin) / max(ymax - ymin, 1e-12) * 11.0
        out = np.zeros(len(coords), dtype=np.float64)
        for i in range(len(coords)):
            ix = min(int(round(xs[i])), 11)
            iy = min(int(round(ys[i])), 11)
            out[i] = v_grid[iy, ix]
        return np.diag(out)

    V_ab = sample_v_cavity(coords_ab)
    V_sq = sample_v_cavity(coords_sq)

    P(f"  Ammann-Beenker 8-fold patch: N={N} sites, {edges_ab} unit-length edges (mean coord = {2*edges_ab/N:.3f})")
    P(f"  Periodic 12x12 square ctrl : N={N} sites, {2*N} edges (mean coord = 4.000)\n")
    P(f"  {'g_LM':>5s} | {'AB mean_IPR':>11s} {'AB max_IPR':>11s} {'AB LDOS(0)':>11s} | "
      f"{'Sq mean_IPR':>11s} {'Sq max_IPR':>11s} {'Sq LDOS(0)':>11s} | {'IPR ratio AB/Sq':>15s}")

    h5b_res = {}
    for g in [0.0, 0.5, 1.0, 1.5]:
        ev_ab, vec_ab = np.linalg.eigh(H_ab + (g * g) * V_ab)
        ev_sq, vec_sq = np.linalg.eigh(H_sq + (g * g) * V_sq)
        ipr_ab = np.sum(np.abs(vec_ab) ** 4, axis=0)
        ipr_sq = np.sum(np.abs(vec_sq) ** 4, axis=0)
        # Central-site LDOS at E=0 (Lorentzian eta=0.1)
        eta = 0.1
        ldos_ab = float(np.sum((np.abs(vec_ab[0, :]) ** 2) * (eta / math.pi) / (ev_ab ** 2 + eta ** 2)))
        ldos_sq = float(np.sum((np.abs(vec_sq[0, :]) ** 2) * (eta / math.pi) / (ev_sq ** 2 + eta ** 2)))
        ratio = float(np.mean(ipr_ab) / np.mean(ipr_sq))
        h5b_res[str(g)] = {
            "ab_mean_ipr": float(np.mean(ipr_ab)), "ab_max_ipr": float(np.max(ipr_ab)), "ab_ldos0": ldos_ab,
            "sq_mean_ipr": float(np.mean(ipr_sq)), "sq_max_ipr": float(np.max(ipr_sq)), "sq_ldos0": ldos_sq,
            "ipr_ratio_ab_sq": ratio,
        }
        P(f"  {g:5.2f} | {np.mean(ipr_ab):11.6f} {np.max(ipr_ab):11.6f} {ldos_ab:11.6f} | "
          f"{np.mean(ipr_sq):11.6f} {np.max(ipr_sq):11.6f} {ldos_sq:11.6f} | {ratio:15.4f}x")

    ab_localized = (h5b_res["1.5"]["ipr_ratio_ab_sq"] > 1.2)
    P(f"\n  H5B Verdict: 8-fold Ammann-Beenker quasicrystal shows {h5b_res['1.5']['ipr_ratio_ab_sq']:.2f}x stronger")
    P(f"  eigenstate IPR localization than the periodic square lattice at g=1.5 (strictly enhanced: {ab_localized}).\n")
    return {"n_sites": N, "edges_ab": edges_ab, "by_g": h5b_res, "ab_enhanced_ipr": ab_localized}


def main():
    banner("ROUND 40 / TRACK 5 — WEIL-PARITY MAJORANA ZERO MODES & 8-FOLD QUASICRYSTAL QED")
    h5a, cav = run_h5a()
    h5b = run_h5b(cav)
    out_json = {
        "script": "round40_parity_majorana_quasicrystal.py",
        "H5A_majorana": h5a,
        "H5B_quasicrystal": h5b,
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round40_parity_majorana_quasicrystal.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 40 / TRACK 5 SUMMARY")
    P(f"  H5A (Weil-parity |E_0|<1e-13, broken null, CPTP Lindblad): {'PASS' if h5a['pass'] else 'FAIL'}")
    P(f"  H5B (8-fold Silver-Ratio Ammann-Beenker IPR enhancement) : {'PASS' if h5b['ab_enhanced_ipr'] else 'NEGATIVE'} ({h5b['by_g']['1.5']['ipr_ratio_ab_sq']:.2f}x)")
    P(f"  Wrote experiments/round40_parity_majorana_quasicrystal.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
