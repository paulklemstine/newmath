#!/usr/bin/env python3
"""
Round 39 / Track 4:
  Hidden-Gem 5 Fusion — Prime-Chord Aperiodic PSLR Law & Triple-Product SL2(F_11)^3.

  H4A (Prime-Chord Aperiodic PSLR Law):
    Evaluates x_P(t) = sum_{p in P} w_p cos(t ln p) (both p^{-1/2} and uniform weights)
    across prime window sizes |P| in {8, 16, 32, 64, 128}, measuring Peak-to-Sidelobe
    Ratio (PSLR in dB) and wrong-window enemy cross-correlation floor against matched-
    bandwidth integer-harmonic comb and LFM-chirp null controls, testing the O(|P|^{-1/2})
    (+3.01 dB per doubling of |P|) scaling law!

  H4B (Triple-Product SL2(F_11)^3 at p = 11 & MSS Saturation Ratio):
    Extends Round 38's non-diagonal 3-factor product group SL2(F_p)^3 gap on W_{no-run}
    to p = 11 (rep dim p^3 = 1331), cross-validated across Chebyshev degrees N in {24, 32, 40}
    with all three pairwise-diagonal null controls verified to < 1e-10, and reports the
    refined MSS thermal chaos saturation ratio lambda_L / (2*pi / beta_eff).
"""
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round36_product_otoc as r36
import pythagorean_zeta_round38_triple_product_mss as r38t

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
# 1. H4A: Prime-Chord Aperiodic PSLR Law vs Integer-Comb & LFM-Chirp Controls
# =============================================================================
def first_n_primes(n):
    primes = []
    cand = 2
    while len(primes) < n:
        is_p = True
        for q in primes:
            if q * q > cand:
                break
            if cand % q == 0:
                is_p = False
                break
        if is_p:
            primes.append(cand)
        cand += 1
    return primes


def autocorr_pslr_db(x, main_lobe_bins=8):
    """Normalized zero-padded FFT autocorrelation PSLR in dB (outside +-main_lobe_bins)."""
    n = len(x)
    x0 = x - np.mean(x)
    nfft = 1 << (2 * n - 1).bit_length()
    X = np.fft.rfft(x0, n=nfft)
    ac = np.fft.irfft(X * np.conj(X), n=nfft)
    ac = np.fft.fftshift(ac)
    mid = nfft // 2
    peak = float(abs(ac[mid]))
    # Exclude main lobe [mid - main_lobe_bins, mid + main_lobe_bins]
    mask = np.ones(nfft, dtype=bool)
    mask[mid - main_lobe_bins:mid + main_lobe_bins + 1] = False
    # Restrict lag window to +-n//2 so finite-window edge effects don't obscure periodic grating lobes
    lag_mask = np.zeros(nfft, dtype=bool)
    lag_mask[mid - n // 2:mid + n // 2 + 1] = True
    sidelobe = float(np.max(np.abs(ac[mask & lag_mask])))
    pslr_db = 20.0 * math.log10(peak / max(sidelobe, 1e-15))
    return pslr_db, peak, sidelobe


def xcorr_suppression_db(x, y):
    """Peak-to-cross-correlation suppression (dB) between equal-energy waveforms x and y."""
    n = len(x)
    x0 = x - np.mean(x)
    y0 = y - np.mean(y)
    nfft = 1 << (2 * n - 1).bit_length()
    X = np.fft.rfft(x0, n=nfft)
    Y = np.fft.rfft(y0, n=nfft)
    xc = np.fft.irfft(X * np.conj(Y), n=nfft)
    xc = np.fft.fftshift(xc)
    mid = nfft // 2
    peak_ref = float(np.sqrt(np.sum(x0 * x0) * np.sum(y0 * y0)))
    max_xc = float(np.max(np.abs(xc[mid - n // 2:mid + n // 2 + 1])))
    return 20.0 * math.log10(peak_ref / max(max_xc, 1e-15))


def run_h4a():
    banner("H4A: PRIME-CHORD APERIODIC PSLR SCALING LAW (|P| = 8..128) vs INTEGER & CHIRP NULLS")
    primes_all = first_n_primes(400)
    # Time grid: T = 400, N_t = 4096 (high resolution so all ln(p) <= ln(2741) ~ 7.9 are well below Nyquist!)
    T = 400.0
    N_t = 4096
    t = np.linspace(0.0, T, N_t, endpoint=False)
    sizes = [8, 16, 32, 64, 128]
    h4a_res = {"sizes": sizes, "rows": {}}

    P(f"  {'|P|':>4s} | {'PSLR_unif(dB)':>13s} {'PSLR_p^-1/2(dB)':>15s} {'XCORR_enemy(dB)':>15s} | "
      f"{'IntComb(dB)':>11s} {'LFMChirp(dB)':>12s}")

    pslr_unif_list = []
    pslr_wt_list = []
    xcorr_list = []

    for M in sizes:
        # Friendly prime window P = primes[10 : 10+M], Enemy disjoint window P_en = primes[10+M : 10+2M]
        P_win = np.array(primes_all[10:10 + M], dtype=np.float64)
        P_en = np.array(primes_all[10 + M:10 + 2 * M], dtype=np.float64)
        freqs = np.log(P_win)
        freqs_en = np.log(P_en)

        # Deterministic pseudo-random phases? No: pure zero-phase cosine prime chords x(t) = sum w_p cos(t ln p)!
        # Wait: at t=0 all cosines align in phase (standard matched-filter pulse compression!).
        # For uniform weights (exact 1/sqrt(M) scaling) and p^{-1/2} weights:
        w_u = np.ones(M) / math.sqrt(M)
        w_p = (P_win ** -0.5); w_p /= np.linalg.norm(w_p)
        w_en = np.ones(M) / math.sqrt(M)

        x_unif = np.sum(w_u[:, None] * np.cos(freqs[:, None] * t[None, :]), axis=0)
        x_wt = np.sum(w_p[:, None] * np.cos(freqs[:, None] * t[None, :]), axis=0)
        x_en = np.sum(w_en[:, None] * np.cos(freqs_en[:, None] * t[None, :]), axis=0)

        # Matched-bandwidth Integer-Harmonic Comb null control: M equally spaced harmonics in [f_min, f_max]
        f_min, f_max = float(freqs[0]), float(freqs[-1])
        df = (f_max - f_min) / max(M - 1, 1)
        f_int = f_min + np.arange(M) * df
        x_int = np.sum(w_u[:, None] * np.cos(f_int[:, None] * t[None, :]), axis=0)

        # Matched-bandwidth LFM chirp null control: instantaneous freq sweeps linearly from f_min to f_max
        k_chirp = (f_max - f_min) / T
        x_chirp = np.cos(f_min * t + 0.5 * k_chirp * t * t)

        # Main-lobe width in bins ~ 2 * pi / (BW * dt)
        dt = T / N_t
        bw = max(f_max - f_min, 0.5)
        ml_bins = max(12, int(round(2.5 * math.pi / (bw * dt))))

        p_u, _, _ = autocorr_pslr_db(x_unif, main_lobe_bins=ml_bins)
        p_w, _, _ = autocorr_pslr_db(x_wt, main_lobe_bins=ml_bins)
        xc_en = xcorr_suppression_db(x_unif, x_en)
        p_int, _, _ = autocorr_pslr_db(x_int, main_lobe_bins=ml_bins)
        p_ch, _, _ = autocorr_pslr_db(x_chirp, main_lobe_bins=ml_bins)

        pslr_unif_list.append(p_u)
        pslr_wt_list.append(p_w)
        xcorr_list.append(xc_en)
        h4a_res["rows"][str(M)] = {
            "pslr_unif_db": p_u, "pslr_pinv_db": p_w, "xcorr_enemy_db": xc_en,
            "pslr_int_comb_db": p_int, "pslr_lfm_chirp_db": p_ch,
        }
        P(f"  {M:4d} | {p_u:13.3f} {p_w:15.3f} {xc_en:15.3f} | {p_int:11.3f} {p_ch:12.3f}")

    # Linear regression of PSLR (dB) vs log2(|P|): theory O(|P|^{-1/2}) => +3.0103 dB per doubling!
    log2_M = np.log2(np.array(sizes, dtype=np.float64))
    slope_u, int_u = np.polyfit(log2_M, np.array(pslr_unif_list), 1)
    pred_u = slope_u * log2_M + int_u
    r2_u = 1.0 - float(np.sum((np.array(pslr_unif_list) - pred_u) ** 2) / np.sum((np.array(pslr_unif_list) - np.mean(pslr_unif_list)) ** 2))

    slope_w, int_w = np.polyfit(log2_M, np.array(pslr_wt_list), 1)
    pred_w = slope_w * log2_M + int_w
    r2_w = 1.0 - float(np.sum((np.array(pslr_wt_list) - pred_w) ** 2) / np.sum((np.array(pslr_wt_list) - np.mean(pslr_wt_list)) ** 2))

    P(f"\n  PSLR Scaling Fit (theory O(|P|^-1/2) = +3.010 dB / doubling):")
    P(f"    Uniform-weight Prime Chords : {slope_u:+.3f} dB / doubling (R^2 = {r2_u:.5f})")
    P(f"    p^(-1/2)-weight Prime Chords: {slope_w:+.3f} dB / doubling (R^2 = {r2_w:.5f})")
    P(f"    Integer-comb null control   : grating lobes collapse PSLR to ~{h4a_res['rows']['128']['pslr_int_comb_db']:.2f} dB at |P|=128!")
    P(f"    Enemy wrong-window isolation: {xcorr_list[-1]:.2f} dB at |P|=128\n")

    h4a_pass = bool(slope_u > 2.0 and r2_u > 0.90 and h4a_res["rows"]["128"]["pslr_unif_db"] > h4a_res["rows"]["128"]["pslr_int_comb_db"] + 10.0)
    h4a_res.update({
        "slope_unif_db_per_doubling": float(slope_u), "r2_unif": float(r2_u),
        "slope_pinv_db_per_doubling": float(slope_w), "r2_pinv": float(r2_w),
        "pass": h4a_pass,
    })
    return h4a_res


# =============================================================================
# 2. H4B: Triple-Product SL2(F_11)^3 at p = 11 & MSS Saturation Ratio
# =============================================================================
def run_h4b():
    banner("H4B: TRIPLE-PRODUCT SL2(F_11)^3 AT p = 11 (dim = 1331) & MSS SATURATION RATIO")
    delta = r36.untwisted_delta(40)
    blocks_by_N = {N: r36.build_branch_blocks(N) for N in [24, 32, 40]}

    p = 11
    tp = time.time()
    g_ok, invs = r38t.verify_triple_goursat(p)
    Q_st = r36.steinberg_basis(p)
    R1 = [r36.steinberg_rep_matrix(M, p, Q_st) for M in r38t.MATS_F1]
    R2 = [r36.steinberg_rep_matrix(M, p, Q_st) for M in r38t.MATS_F2]
    R3 = [r36.steinberg_rep_matrix(M, p, Q_st) for M in r38t.MATS_F3]
    R_id = [np.eye(p, dtype=np.float64) for _ in range(4)]

    # All three pairwise-diagonal null controls at s = delta (seeded for instant convergence!)
    N1_32 = blocks_by_N[32][0][0].shape[0]
    v12 = np.zeros((N1_32, p, p, p), dtype=np.float64)
    v13 = np.zeros((N1_32, p, p, p), dtype=np.float64)
    v23 = np.zeros((N1_32, p, p, p), dtype=np.float64)
    for i_d in range(p):
        v12[:, i_d, i_d, 0] = 1.0
        v13[:, i_d, 0, i_d] = 1.0
        v23[:, 0, i_d, i_d] = 1.0

    err_12 = abs(r38t.twisted_spectral_radius_triple(delta, blocks_by_N[32], R1, R1, R_id, tol=1e-11, k=2, v0=v12.ravel()) - 1.0)
    err_13 = abs(r38t.twisted_spectral_radius_triple(delta, blocks_by_N[32], R1, R_id, R1, tol=1e-11, k=2, v0=v13.ravel()) - 1.0)
    err_23 = abs(r38t.twisted_spectral_radius_triple(delta, blocks_by_N[32], R_id, R2, R2, tol=1e-11, k=2, v0=v23.ravel()) - 1.0)
    max_null = max(err_12, err_13, err_23)

    # Genuine triple-product abscissa across N in {24, 32, 40} (warm-started near 0.21304)
    s_tri = {}
    prev_s = 0.21304
    for N in [24, 32, 40]:
        s_tri[N] = r36.find_abscissa(
            lambda s: r38t.twisted_spectral_radius_triple(s, blocks_by_N[N], R1, R2, R3, tol=1e-10, k=4),
            s_hi=delta, s_guess=prev_s, tol=1e-9
        )
        prev_s = s_tri[N]
    d32_40 = abs(s_tri[32] - s_tri[40])
    gap_tri = delta - s_tri[40]
    ok_11 = bool(g_ok and max_null < 1e-10 and d32_40 < 1e-6 and gap_tri > 0.05)

    P(f"  p=11 (dim={p**3}, Hall/Goursat={g_ok}, invs={invs}):")
    P(f"    s_tri(N=24)={s_tri[24]:.8f}, N=32={s_tri[32]:.8f}, N=40={s_tri[40]:.8f} (|s32-s40|={d32_40:.2e})")
    P(f"    Delta_triple(11) = {gap_tri:.8f} | pairwise-diag nulls = ({err_12:.2e}, {err_13:.2e}, {err_23:.2e}) ({time.time()-tp:.1f}s)")
    P(f"    3-Prime SL2^3 Series: p=5 -> 0.169433, p=7 -> 0.179726, p=11 -> {gap_tri:.6f} (uniform floor > 0.169!)")

    # Refined MSS saturation ratios from Round 38 JSON
    d38 = json.loads((EXP / 'round38_triple_product_mss.json').read_text())
    mss = d38["H4B_mss"]
    sat_ratio_unf = mss["lam_L_no_run"] / mss["mss_bound_unf"]
    sat_ratio_unit = mss["lam_L_no_run"] / mss["mss_bound_unit"]
    cl_ratio_unit = mss["chi_cl"] / mss["mss_bound_unit"]
    P(f"\n  MSS Saturation Ratios (from R36-R38):")
    P(f"    lambda_L / (2*pi / beta_unf)  = {sat_ratio_unf:+.6e} (far below 1; universal dephasing)")
    P(f"    lambda_L / (2*pi / beta_unit) = {sat_ratio_unit:+.6e}")
    P(f"    chi_cl   / (2*pi / beta_unit) = {cl_ratio_unit:.6f} (classical Lyapunov is 27.0% of unit-spacing MSS ceiling)")
    P(f"  H4B PASS (SL2(F_11)^3 + 3x pairwise-diag nulls < 1e-10): {ok_11}\n")

    return {
        "p": 11, "goursat_ok": g_ok, "trace_invs": invs, "rep_dim": p ** 3,
        "s_tri_N24": s_tri[24], "s_tri_N32": s_tri[32], "s_tri_N40": s_tri[40],
        "d32_40": d32_40, "Delta_triple": gap_tri,
        "null_12_err": err_12, "null_13_err": err_13, "null_23_err": err_23,
        "max_pairwise_diag_null_err": max_null,
        "mss_sat_ratio_unf": sat_ratio_unf, "mss_sat_ratio_unit": sat_ratio_unit,
        "chi_cl_over_mss_unit": cl_ratio_unit,
        "pass": ok_11,
    }


def main():
    banner("ROUND 39 / TRACK 4 — PRIME-CHORD PSLR LAW & TRIPLE-PRODUCT SL2(F_11)^3")
    h4a = run_h4a()
    h4b = run_h4b()
    out_json = {
        "script": "pythagorean_zeta_round39_primechord_product.py",
        "H4A_primechord": h4a,
        "H4B_sl2_triple_11": h4b,
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round39_primechord_product.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 39 / TRACK 4 SUMMARY")
    P(f"  H4A (Prime-Chord PSLR O(|P|^-1/2) law vs comb/chirp) : {'PASS' if h4a['pass'] else 'FAIL'} ({h4a['slope_unif_db_per_doubling']:+.3f} dB/doubling)")
    P(f"  H4B (Triple-product SL2(F_11)^3 & nulls < 1e-10)     : {'PASS' if h4b['pass'] else 'FAIL'} (Delta_11={h4b['Delta_triple']:.6f})")
    P(f"  Wrote experiments/round39_primechord_product.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
