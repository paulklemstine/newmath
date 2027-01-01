#!/usr/bin/env python3
"""
Round 37 / Track 4:
  H4A: Large-p Product-Group SL2(F_p) x SL2(F_p) Super-Approximation on cusp-free
       W_{no-run} extended from p <= 13 (Round 36) to p in {17, 19}:
         - Goursat surjectivity check,
         - Twisted transfer operator on St_p (x) St_p (dim p^2 = 289, 361),
           cross-validated across Chebyshev degrees N in {24, 32, 40} (|s32-s40| < 1e-6),
         - Exact diagonal-embedding null control (M_w, M_w) at s = delta (< 1e-10),
         - Exact single-factor null control (M_w, I) at s = s_single (< 1e-10).
  H4B: Exact Classical Berggren Lyapunov Exponent chi_cl of W_{no-run}:
         - Computed TWO independent ways and cross-checked to < 1e-11:
             (1) Thermodynamic derivative -d/ds lambda_0(s)|_{s=delta} (4th-order central diff),
             (2) Hellmann-Feynman SRB eigenfunction integral -(v_L^T L'_delta v_R)/(v_L^T v_R).
         - Compared directly against Round 36's emergent quantum OTOC rate lambda_L
           from round36_product_otoc.json, testing lambda_L <= chi_cl!
"""
import json
import math
import sys
import time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round36_product_otoc as r36

T0 = time.time()
ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def twisted_spectral_radius_product_fast(s, blocks, R1_list, R2_list, tol=1e-10, k=2, v0=None):
    """Fast real-float64 BLAS matmul for bipartite product-twisted transfer operator."""
    N1 = blocks[0][0].shape[0]
    d = R1_list[0].shape[0]
    B = [np.ascontiguousarray((blocks[b][1][:, None] ** s) * blocks[b][0], dtype=np.float64) for b in range(4)]
    R1 = [np.ascontiguousarray(R, dtype=np.float64) for R in R1_list]
    R2T = [np.ascontiguousarray(R.T, dtype=np.float64) for R in R2_list]

    def apply_branch(X, b):
        # X: (N1, d, d) -> B[b] @ X -> R1[b] @ T @ R2[b]^T
        T = (B[b] @ X.reshape(N1, d * d)).reshape(N1, d, d)
        T = np.matmul(R1[b], T)
        T = np.matmul(T, R2T[b])
        return T

    def matvec(v):
        X = v.reshape(N1, d, d)
        Y = apply_branch(X, 2) + apply_branch(X, 3)
        Z = apply_branch(Y, 0) + apply_branch(Y, 1)
        return Z.ravel()

    dim_tot = N1 * d * d
    op = LinearOperator((dim_tot, dim_tot), matvec=matvec, dtype=np.float64)
    vals = eigs(op, k=k, which='LM', tol=tol, v0=v0, return_eigenvectors=False)
    return float(np.sqrt(np.max(np.abs(vals))))


def untwisted_L_and_deriv(s, blocks):
    """Return full bipartite transfer operator L_s and its derivative dL_s/ds on C^{2(N+1)}."""
    N1 = blocks[0][0].shape[0]
    L01 = (blocks[0][1][:, None] ** s) * blocks[0][0] + (blocks[1][1][:, None] ** s) * blocks[1][0]
    L10 = (blocks[2][1][:, None] ** s) * blocks[2][0] + (blocks[3][1][:, None] ** s) * blocks[3][0]
    dL01 = ((blocks[0][1][:, None] ** s) * np.log(blocks[0][1][:, None]) * blocks[0][0] +
            (blocks[1][1][:, None] ** s) * np.log(blocks[1][1][:, None]) * blocks[1][0])
    dL10 = ((blocks[2][1][:, None] ** s) * np.log(blocks[2][1][:, None]) * blocks[2][0] +
            (blocks[3][1][:, None] ** s) * np.log(blocks[3][1][:, None]) * blocks[3][0])
    Z = np.zeros((N1, N1), dtype=np.float64)
    L = np.block([[Z, L01], [L10, Z]])
    dL = np.block([[Z, dL01], [dL10, Z]])
    return L, dL


def lead_eig_untwisted(s, blocks):
    L01 = (blocks[0][1][:, None] ** s) * blocks[0][0] + (blocks[1][1][:, None] ** s) * blocks[1][0]
    L10 = (blocks[2][1][:, None] ** s) * blocks[2][0] + (blocks[3][1][:, None] ** s) * blocks[3][0]
    ev = np.linalg.eigvals(L01 @ L10)
    return float(np.sqrt(np.max(np.real(ev))))


def main():
    banner("ROUND 37 / TRACK 4 — LARGE-p PRODUCT GAP (p=17,19) & CLASSICAL LYAPUNOV vs OTOC")

    delta_by_N = {N: r36.untwisted_delta(N) for N in [24, 32, 40]}
    delta = delta_by_N[40]
    blocks_by_N = {N: r36.build_branch_blocks(N) for N in [24, 32, 40]}
    P(f"  Untwisted Hausdorff dimension delta(W_{{no-run}}) = {delta:.15f}")

    # =========================================================================
    # H4B first (fast, <1 s) so we print exact classical Lyapunov exponent immediately
    # =========================================================================
    banner("H4B: CLASSICAL BERGGREN LYAPUNOV EXPONENT chi_cl vs ROUND 36 QUANTUM OTOC lambda_L")
    h4b_out = {"by_N": {}}
    max_thermo_err = 0.0
    for N in [24, 32, 40]:
        bl = blocks_by_N[N]
        dN = delta_by_N[N]
        # Method 1: 4th-order central finite difference for -lambda_0'(delta)
        h = 1e-5
        lm2 = lead_eig_untwisted(dN - 2 * h, bl)
        lm1 = lead_eig_untwisted(dN - h, bl)
        lp1 = lead_eig_untwisted(dN + h, bl)
        lp2 = lead_eig_untwisted(dN + 2 * h, bl)
        chi_fd = -(-lp2 + 8 * lp1 - 8 * lm1 + lm2) / (12 * h)

        # Method 2: Hellmann-Feynman SRB eigenfunction expectation -(v_L^T dL_delta v_R)/(v_L^T v_R)
        L_d, dL_d = untwisted_L_and_deriv(dN, bl)
        evals_R, evecs_R = np.linalg.eig(L_d)
        idx_R = int(np.argmax(np.real(evals_R)))
        vR = np.real(evecs_R[:, idx_R])
        evals_L, evecs_L = np.linalg.eig(L_d.T)
        idx_L = int(np.argmax(np.real(evals_L)))
        vL = np.real(evecs_L[:, idx_L])
        chi_hf = -float((vL @ (dL_d @ vR)) / (vL @ vR))
        lam0_check = float(np.real(evals_R[idx_R]))
        thermo_err = abs(chi_fd - chi_hf)
        max_thermo_err = max(max_thermo_err, thermo_err)
        h_srb = dN * chi_hf  # Pesin/Bowen-Manning entropy h_mu = delta * chi_cl
        h4b_out["by_N"][str(N)] = {
            "delta": dN, "lam0_at_delta": lam0_check,
            "chi_cl_fd": chi_fd, "chi_cl_hf": chi_hf,
            "thermo_identity_err": thermo_err, "h_srb": h_srb,
        }
        P(f"  N={N:2d}: delta={dN:.12f} | chi_cl(FD)={chi_fd:.12f} | chi_cl(HF)={chi_hf:.12f} | "
          f"|FD-HF|={thermo_err:.2e} | h_SRB=delta*chi_cl={h_srb:.10f} (h_top=ln2={math.log(2):.10f})")

    chi_cl = h4b_out["by_N"]["40"]["chi_cl_hf"]
    d36 = json.loads((EXP / 'round36_product_otoc.json').read_text())
    otoc_no_run = d36["H4B"]["sets"]["W_no_run_T300_extended_Re0.20"]
    otoc_ac = d36["H4B"]["sets"]["W_AC_T100_band_N128"]
    lam_L_nr = float(otoc_no_run["lambda_obs"])
    lam_L_pois = float(otoc_no_run["lambda_pois"])
    lam_L_ac = float(otoc_ac["lambda_obs"])
    bound_holds = (lam_L_nr <= chi_cl)
    P(f"\n  Comparison vs Round 36 OTOC scrambling rate (round36_product_otoc.json):")
    P(f"    Classical Berggren Lyapunov exponent chi_cl(W_{{no-run}}) = {chi_cl:.8f}")
    P(f"    Round 36 OTOC lambda_L(W_{{no-run}})                      = {lam_L_nr:.8f}  (ratio lambda_L/chi_cl = {lam_L_nr/chi_cl:.4f})")
    P(f"    Round 36 OTOC lambda_L(Poisson null)                    = {lam_L_pois:.8f}")
    P(f"    Round 36 OTOC lambda_L(W_AC)                            = {lam_L_ac:.8f}")
    P(f"    Inequality lambda_L <= chi_cl holds                     : {bound_holds}")
    P(f"    Honest caveat: as established in R36 ERRATA §19, lambda_L is universal dephasing (matched by")
    P(f"    Poisson null {lam_L_pois:.4f}), NOT true Lyapunov exponential scrambling; the thermodynamic")
    P(f"    identity chi_cl = -lambda_0'(delta) = <ln|T'|>_SRB is verified to {max_thermo_err:.2e}!\n")
    h4b_out.update({
        "chi_cl": chi_cl, "h_top": math.log(2.0), "h_srb": delta * chi_cl,
        "max_thermo_identity_err": max_thermo_err,
        "r36_lambda_L_no_run": lam_L_nr, "r36_lambda_L_pois": lam_L_pois,
        "r36_lambda_L_AC": lam_L_ac, "lambda_L_le_chi_cl": bound_holds,
    })

    # =========================================================================
    # H4A: Large-p Product-Group SL2(F_p) x SL2(F_p) Gap for p in {17, 19}
    # =========================================================================
    banner("H4A: LARGE-p PRODUCT-GROUP SL2(F_p) x SL2(F_p) SPECTRAL GAP (p = 17, 19)")
    h4a_out = {"delta": delta, "primes": {}}
    P(f"  {'p':>3s} {'Goursat':>7s} {'dim':>4s} | {'s_single':>11s} {'Delta_1':>10s} | "
      f"{'s_prod(N=32)':>12s} {'s_prod(N=40)':>12s} {'|s32-s40|':>10s} {'Delta_prod':>11s} | "
      f"{'diag_null_err':>13s} {'sf_null_err':>11s}")

    all_goursat = True
    all_diag_ok = True
    all_sf_ok = True
    all_stable = True
    min_gap_prod = 1e9

    for p in [17, 19]:
        tp0 = time.time()
        goursat_ok, tr1, tr2 = r36.verify_goursat_surjectivity(p)
        all_goursat = all_goursat and goursat_ok
        Q_st = r36.steinberg_basis(p)
        R_std = [r36.steinberg_rep_matrix(M, p, Q_st) for M in r36.MATS_STD]
        R_pair = [r36.steinberg_rep_matrix(M, p, Q_st) for M in r36.MATS_PAIRED]
        R_id = [np.eye(p, dtype=np.float64) for _ in range(4)]

        # Single-factor abscissa at N=32
        s_single = r36.find_abscissa(
            lambda s: r36.twisted_spectral_radius_single(s, blocks_by_N[32], R_std),
            s_hi=delta, s_guess=0.30
        )
        delta_1 = delta - s_single

        # Null control 1: single-factor embedding (M_w, I) at s_single -> rho == 1
        # Use deterministic rank-1 seed v0 = u (x) e_0 so ARPACK locks onto the p-fold degenerate
        # leading eigenspace immediately instead of fighting p-fold multiplicity!
        N1_32 = blocks_by_N[32][0][0].shape[0]
        v0_sf = np.zeros((N1_32, p, p), dtype=np.float64)
        v0_sf[:, :, 0] = 1.0
        rho_sf = twisted_spectral_radius_product_fast(s_single, blocks_by_N[32], R_std, R_id, tol=1e-11, k=2, v0=v0_sf.ravel())
        sf_err = abs(rho_sf - 1.0)
        all_sf_ok = all_sf_ok and (sf_err < 1e-10)

        # Null control 2: diagonal embedding (M_w, M_w) at s = delta -> rho == 1
        v0_diag = np.zeros((N1_32, p, p), dtype=np.float64)
        for i_d in range(p):
            v0_diag[:, i_d, i_d] = 1.0
        rho_diag = twisted_spectral_radius_product_fast(delta, blocks_by_N[32], R_std, R_std, tol=1e-11, k=2, v0=v0_diag.ravel())
        diag_err = abs(rho_diag - 1.0)
        all_diag_ok = all_diag_ok and (diag_err < 1e-10)

        # Product-group abscissa across N in {24, 32, 40} (warm-started from p=13's s_prod ~ 0.256)
        s_prod_N = {}
        prev_s = 0.256
        for N in [24, 32, 40]:
            s_prod_N[N] = r36.find_abscissa(
                lambda s: twisted_spectral_radius_product_fast(s, blocks_by_N[N], R_std, R_pair, tol=1e-10, k=2),
                s_hi=delta, s_guess=prev_s, tol=1e-9
            )
            prev_s = s_prod_N[N]
        d32_40 = abs(s_prod_N[32] - s_prod_N[40])
        gap_prod = delta - s_prod_N[40]
        min_gap_prod = min(min_gap_prod, gap_prod)
        all_stable = all_stable and (d32_40 < 1e-6)

        h4a_out["primes"][str(p)] = {
            "goursat_ok": goursat_ok, "tr1_mod_p": tr1, "tr2_mod_p": tr2,
            "rep_dim": p * p, "s_single": s_single, "Delta_single": delta_1,
            "s_prod_N24": s_prod_N[24], "s_prod_N32": s_prod_N[32], "s_prod_N40": s_prod_N[40],
            "d32_40": d32_40, "Delta_prod": gap_prod,
            "diag_null_rho_err": diag_err, "single_factor_null_rho_err": sf_err,
            "elapsed_s": time.time() - tp0,
        }
        P(f"  {p:3d} {str(goursat_ok):>7s} {p*p:4d} | {s_single:11.8f} {delta_1:10.6f} | "
          f"{s_prod_N[32]:12.8f} {s_prod_N[40]:12.8f} {d32_40:10.2e} {gap_prod:11.8f} | "
          f"{diag_err:13.3e} {sf_err:11.3e}  ({time.time()-tp0:.1f}s)")

    # Print full 6-prime summary (R36 p=5,7,11,13 + R37 p=17,19)
    P("\n  Full 6-Prime Product-Group Super-Approximation Series (p = 5..19):")
    for p_str in ["5", "7", "11", "13"]:
        pr = d36["H4A"]["primes"][p_str]
        P(f"    p={int(p_str):2d} (R36): Delta_1 = {pr['Delta_single']:.6f}, Delta_prod = {pr['Delta_prod']:.6f}")
    for p_str in ["17", "19"]:
        pr = h4a_out["primes"][p_str]
        P(f"    p={int(p_str):2d} (R37): Delta_1 = {pr['Delta_single']:.6f}, Delta_prod = {pr['Delta_prod']:.6f}")

    h4a_pass = (all_goursat and all_diag_ok and all_sf_ok and all_stable and min_gap_prod > 0.05)
    h4b_pass = (max_thermo_err < 1e-11 and bound_holds)

    out_json = {
        "script": "pythagorean_zeta_round37_product_lyapunov.py",
        "H4A": h4a_out,
        "H4B": h4b_out,
        "verdicts": {
            "H4A_pass": h4a_pass,
            "H4A_all_goursat": all_goursat,
            "H4A_all_diag_null_lt_1e_10": all_diag_ok,
            "H4A_all_sf_null_lt_1e_10": all_sf_ok,
            "H4A_all_stable_lt_1e_6": all_stable,
            "H4A_min_Delta_prod": min_gap_prod,
            "H4B_thermo_identity_lt_1e_11": (max_thermo_err < 1e-11),
            "H4B_lambda_L_le_chi_cl": bound_holds,
        },
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round37_product_lyapunov.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 37 / TRACK 4 SUMMARY")
    P(f"  H4A (SL2 x SL2 product gap p=17,19, Goursat & nulls): {'PASS' if h4a_pass else 'FAIL'}")
    P(f"  H4B (Exact chi_cl = -lambda_0'(delta) & lam_L<=chi) : {'PASS' if h4b_pass else 'FAIL'} (chi_cl = {chi_cl:.8f})")
    P(f"  Wrote experiments/round37_product_lyapunov.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
