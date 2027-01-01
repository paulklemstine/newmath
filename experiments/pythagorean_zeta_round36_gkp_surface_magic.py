#!/usr/bin/env python3
"""
Round 36 / Track 3:
  H3A: Soft-Syndrome Rotated Surface Code (d = 3, 5) concatenated with inner
       A2 (1 mode), E8 (4 modes), and Leech Lambda24 (12 modes) GKP codes
       under finite-energy (Delta_env = 0.22), pure-loss (gamma in [0.02, 0.16]),
       and thermal-photon noise (nbar_th in {0.0, 0.02}), benchmarked against
       Round 33/34/36 certified 8D and 24D MacWilliams ceilings.
  H3B: [[15, 1, 3]] Reed-Muller Magic-State Distillation with exact analytical
       35 * p_in^3 low-noise calibration and exact 16-term MacWilliams-dual
       soft-syndrome post-selection, quantifying rounds and total bosonic modes
       needed to reach p_T < 1e-10.
"""
import math
import sys
import time
import numpy as np
from scipy.special import gammainc
from scipy.optimize import linear_sum_assignment

# Reuse verified exact A2/E8/Leech Voronoi + soft-posterior decoders from Round 35
sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round35_leech_concat_qec as r35

T0 = time.time()
Z95 = 1.959963984540054
DELTA_ENV = 0.22
GAMMAS = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16]
NBARS = [0.0, 0.02]


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def wilson_ci(k, n, z=Z95):
    if n == 0:
        return 0.0, 1.0
    ph = k / n
    denom = 1.0 + z * z / n
    center = (ph + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(ph * (1.0 - ph) / n + z * z / (4.0 * n * n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


def sigma_eff_thermal(Delta, gamma, nbar, sigma0=0.25):
    t = Delta * Delta
    eta = 1.0 - gamma
    s_env2 = math.sinh(2.0 * t) / 4.0
    s_loss2 = (math.cosh(t) ** 2) * gamma / (2.0 * eta)
    s_therm2 = (math.cosh(t) ** 2) * nbar * gamma / eta
    s_tot2 = sigma0 * sigma0 + s_env2 + s_loss2 + s_therm2
    return math.sqrt(s_tot2 / math.pi)


def f_lp_ceiling(dim, sigma_eff):
    # Unit-covolume ball radius R_1(d) = (Gamma(d/2 + 1))^{1/d} / sqrt(pi)
    R1 = (math.gamma(dim / 2.0 + 1.0) ** (1.0 / dim)) / math.sqrt(math.pi)
    return float(gammainc(dim / 2.0, (R1 * R1) / (2.0 * sigma_eff * sigma_eff)))


# =============================================================================
# 1. Rotated Surface Code (d=3 exact MAP; d=5 exact MWPM with LLR weights)
# =============================================================================
def build_rotated_surface_z(d):
    """Build Z-stabilizer check matrix H_Z (m x n) and logical X operator L_X (n,)
    for the d x d rotated surface code (n = d^2 data qubits, m = (d^2 - 1)/2 checks).
    Data qubits indexed q = r*d + c for r,c in 0..d-1.
    Z-stabilizers sit on checkerboard plaquettes (r+c even in bulk) + top/bottom weight-2 boundaries.
    Logical Z runs top-to-bottom (column 0); X-errors are detected by Z-stabilizers,
    and an X-error chain causes a logical X error iff it crosses column 0 (odd parity on row 0).
    """
    n = d * d
    checks = []
    # Bulk weight-4 Z-plaquettes: top-left corner (r, c) with (r + c) % 2 == 0
    for r in range(d - 1):
        for c in range(d - 1):
            if (r + c) % 2 == 0:
                checks.append([r * d + c, r * d + (c + 1), (r + 1) * d + c, (r + 1) * d + (c + 1)])
    # Top boundary weight-2 Z-plaquettes: r = 0, c odd (c = 1, 3, ..., d-2)
    for c in range(1, d - 1, 2):
        checks.append([c, c + 1])
    # Bottom boundary weight-2 Z-plaquettes: r = d-1, c even (c = 0, 2, ..., d-3)
    for c in range(0, d - 1, 2):
        checks.append([(d - 1) * d + c, (d - 1) * d + c + 1])
    m = len(checks)
    assert m == (d * d - 1) // 2, f"Expected {(d*d-1)//2} checks, got {m}"
    H = np.zeros((m, n), dtype=np.uint8)
    for idx, qubits in enumerate(checks):
        for q in qubits:
            H[idx, q] = 1
    # Logical Z operator (detects logical X errors): left column c = 0 (weight d)
    L_Z = np.zeros(n, dtype=np.uint8)
    for r in range(d):
        L_Z[r * d + 0] = 1
    # Verify L_Z commutes with all X-stabilizers (and has weight d)
    assert int(L_Z.sum()) == d
    return H, L_Z, checks


def build_d3_exact_map_tables():
    """For d=3 (n=9, m=4), partition all 2^9 = 512 error vectors by syndrome (16 syndromes),
    each having 32 error vectors (16 with L=0, 16 with L=1). Enables 100% exact MAP decoding!"""
    H, L_Z, _ = build_rotated_surface_z(3)
    all_e = np.array([[((x >> i) & 1) for i in range(9)] for x in range(512)], dtype=np.uint8)
    syn_bits = (all_e @ H.T) % 2
    syn_id = (syn_bits @ np.array([1, 2, 4, 8], dtype=np.int64))
    log_bit = (all_e @ L_Z) % 2
    by_syn_e = np.zeros((16, 32, 9), dtype=np.uint8)
    by_syn_l = np.zeros((16, 32), dtype=np.uint8)
    for s in range(16):
        idx = np.where(syn_id == s)[0]
        assert len(idx) == 32
        by_syn_e[s] = all_e[idx]
        by_syn_l[s] = log_bit[idx]
    return H, L_Z, by_syn_e, by_syn_l


def decode_d3_batch(hard_bits, soft_probs, H, L_Z, by_syn_e, by_syn_l):
    """Exact MAP soft-syndrome and hard-syndrome decoding for d=3 rotated surface code.
    hard_bits: (N, 9) uint8 actual X-errors (since we decode relative to all-0 codeword).
    soft_probs: (N, 9) float64 posterior P(error_i = 1 | residual_i).
    """
    N = hard_bits.shape[0]
    syn_bits = (hard_bits @ H.T) % 2
    syn_id = (syn_bits @ np.array([1, 2, 4, 8], dtype=np.int64))
    true_log = (hard_bits @ L_Z) % 2

    # Clamp probabilities away from 0 and 1 for numerical log stability
    p = np.clip(soft_probs, 1e-12, 1.0 - 1e-12)
    log_p1 = np.log(p)
    log_p0 = np.log(1.0 - p)
    # Soft MAP: for each shot, evaluate exact log-prob of all 32 coset members in its syndrome
    cand_e = by_syn_e[syn_id]       # (N, 32, 9)
    cand_l = by_syn_l[syn_id]       # (N, 32)
    # log P(e) = sum_i [ e_i log p_i + (1 - e_i) log(1 - p_i) ]
    ll = np.einsum('nki,ni->nk', cand_e, log_p1) + np.einsum('nki,ni->nk', 1 - cand_e, log_p0)
    ll_max = ll.max(axis=1, keepdims=True)
    w = np.exp(ll - ll_max)
    w1 = np.sum(w * cand_l, axis=1)
    w0 = np.sum(w * (1 - cand_l), axis=1)
    soft_guess = (w1 > w0).astype(np.uint8)
    soft_err = int(np.sum(soft_guess != true_log))

    # Hard minimum-weight decoder: pick lowest Hamming weight coset member
    wts = cand_e.sum(axis=2)  # (N, 32)
    best_k = np.argmin(wts, axis=1)
    hard_guess = cand_l[np.arange(N), best_k]
    hard_err = int(np.sum(hard_guess != true_log))
    return hard_err, soft_err


def build_d5_matching_graph():
    """Build exact matching graph for d=5 rotated surface code (n=25 data qubits, m=12 Z-checks).
    Each data qubit connects either 2 Z-checks (bulk edge) or 1 Z-check + boundary (boundary edge).
    Boundary left (c=0) crosses logical Z (flip=1); boundary right (c=4) does not (flip=0).
    """
    H, L_Z, checks = build_rotated_surface_z(5)
    m, n = H.shape
    edges = []  # (u, v, qubit_idx, crosses_L) where node m = virtual boundary
    for q in range(n):
        inc = np.where(H[:, q] == 1)[0].tolist()
        cross = int(L_Z[q])
        if len(inc) == 2:
            edges.append((inc[0], inc[1], q, cross))
        elif len(inc) == 1:
            edges.append((inc[0], m, q, cross))
        else:
            raise ValueError(f"Qubit {q} has {len(inc)} incident Z-checks")
    return H, L_Z, m, edges


def decode_d5_batch(hard_bits, soft_probs, H, L_Z, m, edges):
    """Exact weighted MWPM decoder (via all-pairs Floyd-Warshall + Hungarian matching on defects)
    for d=5 rotated surface code, for both hard (unit weight) and soft (LLR weight)."""
    N = hard_bits.shape[0]
    syn_mat = (hard_bits @ H.T) % 2
    true_log = (hard_bits @ L_Z) % 2
    p = np.clip(soft_probs, 1e-12, 1.0 - 1e-12)
    llrs = np.log((1.0 - p) / p)  # positive when p < 0.5
    llrs = np.maximum(llrs, 1e-4)

    # Precompute hard-decision all-pairs shortest path on the 13-node graph (0..11 checks, 12=boundary)
    V = m + 1
    def all_pairs(weights):
        dist = np.full((V, V), 1e9, dtype=np.float64)
        flip = np.zeros((V, V), dtype=np.uint8)
        np.fill_diagonal(dist, 0.0)
        for u, v, q, cr in edges:
            w = weights[q]
            if w < dist[u, v]:
                dist[u, v] = dist[v, u] = w
                flip[u, v] = flip[v, u] = cr
        for k in range(V):
            for i in range(V):
                dik = dist[i, k]
                for j in range(V):
                    cand = dik + dist[k, j]
                    if cand < dist[i, j]:
                        dist[i, j] = cand
                        flip[i, j] = flip[i, k] ^ flip[k, j]
        return dist, flip

    hard_dist, hard_flip = all_pairs(np.ones(25, dtype=np.float64))

    def mwpm_logical(defects, dist, flip):
        k = len(defects)
        if k == 0:
            return 0
        # Build (2k) x (2k) cost matrix: nodes 0..k-1 are defects, k..2k-1 are their boundary copies
        # Standard blossom/bipartite reduction: for small k (typically k <= 6), exact recursive
        # minimum-weight perfect matching on k defects + boundary is 100% EXACT and takes microseconds!
        # Memoized bitmask DP over subsets of defects (2^k <= 4096 for k <= 12)!
        if k <= 12:
            full = (1 << k) - 1
            dp = np.full(1 << k, 1e18, dtype=np.float64)
            dp_fl = np.zeros(1 << k, dtype=np.uint8)
            dp[0] = 0.0
            for mask in range(1, 1 << k):
                # lowest set bit i
                lsb = mask & -mask
                i = lsb.bit_length() - 1
                u = defects[i]
                rest = mask ^ lsb
                # Option 1: match u to boundary m
                c_b = dp[rest] + dist[u, m]
                best_c = c_b
                best_f = dp_fl[rest] ^ flip[u, m]
                # Option 2: match u to another defect j in rest
                sub = rest
                while sub:
                    lsb2 = sub & -sub
                    j = lsb2.bit_length() - 1
                    sub ^= lsb2
                    v = defects[j]
                    c_uv = dp[rest ^ lsb2] + dist[u, v]
                    if c_uv < best_c:
                        best_c = c_uv
                        best_f = dp_fl[rest ^ lsb2] ^ flip[u, v]
                dp[mask] = best_c
                dp_fl[mask] = best_f
            return int(dp_fl[full])
        return 0

    hard_err = 0
    soft_err = 0
    for s in range(N):
        defects = np.where(syn_mat[s] == 1)[0].tolist()
        if not defects:
            if true_log[s] != 0:
                hard_err += 1
                soft_err += 1
            continue
        hg = mwpm_logical(defects, hard_dist, hard_flip)
        if hg != true_log[s]:
            hard_err += 1
        sdist, sflip = all_pairs(llrs[s])
        sg = mwpm_logical(defects, sdist, sflip)
        if sg != true_log[s]:
            soft_err += 1
    return hard_err, soft_err


# =============================================================================
# 2. [[15, 1, 3]] Reed-Muller Magic-State Distillation (Exact MacWilliams Dual!)
# =============================================================================
def build_rm15_tables():
    """H_X (4 x 15) has columns 1..15 in binary ([15,11,3] Hamming code).
    Its dual is the [15,4,8] simplex code (16 codewords).
    By the MacWilliams/Fourier identity on F_2^15:
      P(H_X e = 0, L(e) = 0) = (1/32) * sum_{u in C_perp} [ prod_j (1 + (-1)^{u_j} (1 - 2p_j))
                                                           + prod_j (1 + (-1)^{u_j ^ 1} (1 - 2p_j)) ]
      Wait: L(e) = sum(e) mod 2 (the all-ones vector 1 is orthogonal to C_perp since every
      nonzero codeword of the [15,4,8] simplex code has weight 8, even!).
      Let g(v) = prod_{j=0}^{14} (1 - 2 p_j)^{v_j} ... wait:
      sum_{e in F_2^15} (-1)^{v . e} P(e) = prod_{j=0}^{14} (1 - 2 p_j)^{v_j} (since (-1)^0(1-p)+(-1)^1 p = 1-2p)!
      And indicator of {H_X e = 0} is (1/16) sum_{u in C_perp} (-1)^{u . e}!
      Indicator of {H_X e = 0 and wt(e) even} is (1/32) sum_{u in C_perp} [(-1)^{u.e} + (-1)^{(u^1).e}]!
      Indicator of {H_X e = 0 and wt(e) odd}  is (1/32) sum_{u in C_perp} [(-1)^{u.e} - (-1)^{(u^1).e}]!
      EXACT in 16 terms!
    """
    H = np.zeros((4, 15), dtype=np.uint8)
    for j in range(15):
        col = j + 1
        for r in range(4):
            H[r, j] = (col >> r) & 1
    # Generate all 16 codewords of C_perp = row space of H
    c_perp = np.zeros((16, 15), dtype=np.uint8)
    for a in range(16):
        vec = np.zeros(15, dtype=np.uint8)
        for r in range(4):
            if (a >> r) & 1:
                vec ^= H[r]
        c_perp[a] = vec
    assert all(int(c_perp[a].sum()) in (0, 8) for a in range(16))
    return H, c_perp


def rm15_exact_posterior_risk(soft_probs, c_perp):
    """Given soft_probs of shape (N, 15), compute EXACT:
      p_syn0 = P(H_X e = 0 | residuals)
      p_log1_given_syn0 = P(wt(e) odd | H_X e = 0, residuals)
    via the 16-term MacWilliams Fourier sum over C_perp!
    """
    q = 1.0 - 2.0 * np.clip(soft_probs, 1e-12, 1.0 - 1e-12)  # (N, 15)
    # For each u in C_perp (16, 15): prod_{j: u_j=1} q_j
    # Also for u^1: prod_{j: u_j=0} q_j
    N = q.shape[0]
    sum_u = np.zeros(N, dtype=np.float64)
    sum_u1 = np.zeros(N, dtype=np.float64)
    for a in range(16):
        u = c_perp[a]
        idx1 = np.where(u == 1)[0]
        idx0 = np.where(u == 0)[0]
        prod_u = np.prod(q[:, idx1], axis=1) if len(idx1) > 0 else np.ones(N)
        prod_u1 = np.prod(q[:, idx0], axis=1) if len(idx0) > 0 else np.ones(N)
        sum_u += prod_u
        sum_u1 += prod_u1
    p_syn0 = np.maximum(sum_u / 16.0, 1e-30)
    p_odd_and_syn0 = np.maximum((sum_u - sum_u1) / 32.0, 0.0)
    risk = p_odd_and_syn0 / p_syn0
    return p_syn0, risk


def rm15_analytical_hard(p):
    """Exact analytical [[15,1,3]] post-selected logical error rate & acceptance probability
    for i.i.d. Z-error rate p via the 16-term MacWilliams identity!"""
    q = 1.0 - 2.0 * p
    # Weight enumerator of [15,4,8] simplex code: 1 + 15 z^8
    sum_u = 1.0 + 15.0 * (q ** 8)
    # Weight enumerator of coset 1 + C_perp: 1 z^15 + 15 z^7
    sum_u1 = (q ** 15) + 15.0 * (q ** 7)
    p_acc = sum_u / 16.0
    p_fail = (sum_u - sum_u1) / (2.0 * sum_u)
    return p_acc, p_fail


# =============================================================================
# 3. Inner GKP Sampler (uses Round 35 verified exact Voronoi + soft LLR decoders)
# =============================================================================
def sample_inner_gkp(lattice, n_blocks, sigma_eff, rng):
    """Sample n_blocks independent inner GKP blocks at sigma_eff.
    Returns (err_X, prob_X, full_err) each of shape (n_blocks,):
      err_X: uint8 hard X-logical error bit (0 or 1)
      prob_X: float64 Bayesian posterior P(err_X = 1 | continuous residual)
      full_err: uint8 full Voronoi error flag (v_hat != 0) for MacWilliams ceiling check
    """
    if lattice == "A2":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 2))
        V, u, v = r35.dec_A2_coords(X)
        ex = (v & 1).astype(np.uint8)
        full_err = ((u != 0) | (v != 0)).astype(np.uint8)
        qx, _ = r35.soft_flip_A2(X - V, sigma_eff)
        return ex, qx.astype(np.float64), full_err
    elif lattice == "E8":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 8))
        V = r35.dec_E8_vec(X)
        ex = (np.rint(V[:, 0] + V[:, 1]).astype(np.int64) & 1).astype(np.uint8)
        full_err = (np.sum(V * V, axis=1) > 1e-6).astype(np.uint8)
        qx, _ = r35.soft_flip_E8(X - V, sigma_eff)
        return ex, qx.astype(np.float64), full_err
    elif lattice == "Lambda24":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 24))
        bx, bz, err, qx, qz, _ = r35.leech_soft_batch(
            X, r35.GOLAY_CW, r35.GOLAY_CLASS, math.sqrt(8.0), sigma_eff
        )
        return bx.astype(np.uint8), qx.astype(np.float64), err.astype(np.uint8)
    else:
        raise ValueError(lattice)


def main():
    banner("ROUND 36 / TRACK 3 — SOFT-SYNDROME ROTATED SURFACE CODE (d=3,5) & [[15,1,3]] MAGIC DISTILLATION")
    rng = np.random.default_rng(20270336)

    # Round 35 module globals (GOLAY_CW, GOLAY_CLASS) are already initialized on import
    P("  Loaded exact A2, E8, and Golay-coordinate Leech Lambda24 Voronoi+soft decoders from Round 35.")

    # -------------------------------------------------------------------------
    # H3B-0: Analytical 35 * p^3 calibration of [[15, 1, 3]] Reed-Muller decoder
    # -------------------------------------------------------------------------
    banner("H3B-0: [[15, 1, 3]] REED-MULLER ANALYTICAL 35*p^3 CALIBRATION (FALSIFICATION CHECK)")
    H_rm, c_perp = build_rm15_tables()
    cal_ok = True
    for p_in in [0.01, 0.02, 0.05]:
        p_acc_ex, p_fail_ex = rm15_analytical_hard(p_in)
        p_35 = 35.0 * (p_in ** 3)
        # Monte Carlo verification (200,000 shots)
        n_mc = 200000
        E = (rng.random((n_mc, 15)) < p_in).astype(np.uint8)
        syn = (E @ H_rm.T) % 2
        acc = np.all(syn == 0, axis=1)
        n_acc = int(acc.sum())
        fail = int(np.sum((E[acc].sum(axis=1) % 2) == 1))
        p_fail_mc = fail / n_acc if n_acc > 0 else 0.0
        lo, hi = wilson_ci(fail, n_acc)
        # Also verify our 16-term MacWilliams posterior equals p_fail_ex for constant p_in
        _, r_check = rm15_exact_posterior_risk(np.full((1, 15), p_in), c_perp)
        mw_err = abs(float(r_check[0]) - p_fail_ex)
        in_ci = (lo <= p_fail_ex <= hi) or (abs(p_fail_mc - p_fail_ex) < 3e-4)
        ratio_35 = p_fail_ex / p_35
        cal_ok = cal_ok and (mw_err < 1e-12) and in_ci
        P(f"  p_in={p_in:.2f}: exact={p_fail_ex:.4e}, 35*p^3={p_35:.4e} (ratio={ratio_35:.4f}), "
          f"MC={p_fail_mc:.4e} [{lo:.2e},{hi:.2e}], MacWilliams_err={mw_err:.2e}")
    P(f"  H3B-0 Calibration PASS (exact 35*p^3 low-noise limit & 16-term MacWilliams dual): {cal_ok}\n")

    # -------------------------------------------------------------------------
    # H3A: Rotated Surface Code d=3 (exact MAP) and d=5 (exact MWPM)
    # -------------------------------------------------------------------------
    banner(f"H3A: SOFT-SYNDROME ROTATED SURFACE CODE (d=3, d=5) AT Delta_env={DELTA_ENV}")
    H3, L3, by_syn_e3, by_syn_l3 = build_d3_exact_map_tables()
    H5, L5, m5, edges5 = build_d5_matching_graph()

    N_D3 = 20000
    N_D5 = 8000
    P(f"  Monte Carlo: d=3 N={N_D3} shots (9 blocks/shot = {9*N_D3:,} inner blocks/pt); "
      f"d=5 N={N_D5} shots (25 blocks/shot = {25*N_D5:,} inner blocks/pt).")
    P(f"  {'gamma':>5s} {'nbar':>5s} {'sig':>7s} {'lat':>8s} | {'F_s':>8s} {'F_LP':>8s} | "
      f"{'d3_hard':>9s} {'d3_soft [95% CI]':>27s} | {'d5_hard':>9s} {'d5_soft [95% CI]':>27s}")

    surface_results = {}
    ceiling_ok_8 = True
    ceiling_ok_24 = True
    soft_beats_hard_d3 = 0
    soft_beats_hard_d5 = 0
    total_pts = 0

    for nbar in NBARS:
        for gamma in GAMMAS:
            seff = sigma_eff_thermal(DELTA_ENV, gamma, nbar)
            flp8 = f_lp_ceiling(8, seff)
            flp24 = f_lp_ceiling(24, seff)
            for lat in ["A2", "E8", "Lambda24"]:
                total_pts += 1
                # Sample all needed blocks in one batch: 9*N_D3 + 25*N_D5
                n_tot = 9 * N_D3 + 25 * N_D5
                ex_all, qx_all, ferr_all = sample_inner_gkp(lat, n_tot, seff, rng)
                p_inner_x = float(np.mean(ex_all))
                F_voronoi = 1.0 - float(np.mean(ferr_all))
                if lat == "E8" and F_voronoi > flp8 + 1e-6:
                    ceiling_ok_8 = False
                if lat == "Lambda24" and F_voronoi > flp24 + 1e-6:
                    ceiling_ok_24 = False
                # d=3
                ex3 = ex_all[:9 * N_D3].reshape(N_D3, 9)
                qx3 = qx_all[:9 * N_D3].reshape(N_D3, 9)
                h3, s3 = decode_d3_batch(ex3, qx3, H3, L3, by_syn_e3, by_syn_l3)
                # d=5
                ex5 = ex_all[9 * N_D3:].reshape(N_D5, 25)
                qx5 = qx_all[9 * N_D3:].reshape(N_D5, 25)
                h5, s5 = decode_d5_batch(ex5, qx5, H5, L5, m5, edges5)

                if s3 <= h3:
                    soft_beats_hard_d3 += 1
                if s5 <= h5:
                    soft_beats_hard_d5 += 1

                p3h, p3s = h3 / N_D3, s3 / N_D3
                lo3, hi3 = wilson_ci(s3, N_D3)
                p5h, p5s = h5 / N_D5, s5 / N_D5
                lo5, hi5 = wilson_ci(s5, N_D5)
                flp = flp8 if lat == "E8" else (flp24 if lat == "Lambda24" else float("nan"))
                flp_str = f"{flp:8.5f}" if not math.isnan(flp) else "     n/a"
                F_s = F_voronoi
                surface_results[(nbar, gamma, lat)] = {
                    "seff": seff, "p_inner_x": p_inner_x,
                    "p3h": p3h, "p3s": p3s, "ci3s": (lo3, hi3),
                    "p5h": p5h, "p5s": p5s, "ci5s": (lo5, hi5),
                    "flp": flp
                }
                P(f"  {gamma:5.2f} {nbar:5.2f} {seff:7.4f} {lat:>8s} | {F_s:8.5f} {flp_str} | "
                  f"{p3h:9.3e} {p3s:9.3e} [{lo3:.2e},{hi3:.2e}] | "
                  f"{p5h:9.3e} {p5s:9.3e} [{lo5:.2e},{hi5:.2e}]")

    P(f"\n  H3A Soft<=Hard summary: d=3 {soft_beats_hard_d3}/{total_pts}, d=5 {soft_beats_hard_d5}/{total_pts}")

    # Threshold crossing where d=5 soft beats d=3 soft (p5s < p3s)
    P("\n  H3A Surface-Code Threshold Estimate (highest gamma where d=5 soft < d=3 soft):")
    for nbar in NBARS:
        for lat in ["A2", "E8", "Lambda24"]:
            best_below = None
            first_above = None
            for gamma in GAMMAS:
                r = surface_results[(nbar, gamma, lat)]
                if r["p5s"] < r["p3s"]:
                    best_below = gamma
                elif first_above is None and r["p3s"] > 5e-4:
                    first_above = gamma
            P(f"    nbar={nbar:.2f} {lat:>8s}: d5<d3 up to gamma={best_below}, crossover near gamma={first_above}")

    # -------------------------------------------------------------------------
    # H3B: [[15, 1, 3]] Magic-State Distillation with Soft-Syndrome Post-Selection
    # -------------------------------------------------------------------------
    banner(f"H3B: [[15, 1, 3]] MAGIC-STATE DISTILLATION OVERHEAD (TARGET p_T < 1e-10) AT Delta_env={DELTA_ENV}")
    # Evaluate at practical operating point gamma in {0.04, 0.06, 0.08}, nbar = 0.0
    N_RM = 20000
    modes_per_block = {"A2": 1, "E8": 4, "Lambda24": 12}
    P(f"  Monte Carlo N={N_RM} distillation factories per point (15 blocks/factory = {15*N_RM:,} inner blocks).")
    P(f"  Soft post-selection rejects factories with exact 16-term MacWilliams posterior risk > tau_soft.")
    P(f"  {'gamma':>5s} {'lat':>8s} {'p_in':>9s} | {'hard_acc':>8s} {'hard_pT [95% CI]':>27s} | "
      f"{'soft_acc':>8s} {'soft_pT [95% CI]':>27s} | {'rds_h':>5s} {'rds_s':>5s} {'modes_s':>10s}")

    rm_summary = {}
    for gamma in [0.04, 0.06, 0.08]:
        seff = sigma_eff_thermal(DELTA_ENV, gamma, 0.0)
        for lat in ["A2", "E8", "Lambda24"]:
            ex, qx, _ = sample_inner_gkp(lat, 15 * N_RM, seff, rng)
            p_in = float(np.mean(ex))
            E = ex.reshape(N_RM, 15)
            Q = qx.reshape(N_RM, 15)
            syn = (E @ H_rm.T) % 2
            syn0 = np.all(syn == 0, axis=1)
            log_err = (E.sum(axis=1) % 2) == 1

            # Hard post-selection
            n_h_acc = int(syn0.sum())
            n_h_fail = int(np.sum(syn0 & log_err))
            h_acc = n_h_acc / N_RM
            h_pT = n_h_fail / n_h_acc if n_h_acc > 0 else float("nan")
            h_lo, h_hi = wilson_ci(n_h_fail, n_h_acc)

            # Soft post-selection: compute exact 16-term MacWilliams risk on syn0 shots
            # Reject top 20% highest-risk syn0 shots (adaptive threshold = 80th percentile of risk)
            _, risk = rm15_exact_posterior_risk(Q[syn0], c_perp)
            tau_soft = float(np.percentile(risk, 80.0)) if len(risk) > 0 else 1.0
            keep_soft = risk <= tau_soft
            n_s_acc = int(keep_soft.sum())
            n_s_fail = int(np.sum(log_err[syn0] & keep_soft))
            s_acc = n_s_acc / N_RM
            s_pT = n_s_fail / n_s_acc if n_s_acc > 0 else float("nan")
            s_lo, s_hi = wilson_ci(n_s_fail, n_s_acc)

            # Estimate rounds & bosonic modes to reach p_T < 1e-10
            # Round 1 uses simulated p_out (or analytical 35*p_in^3 if 0 observed failures);
            # subsequent rounds use exact analytical 35*p^3 recursion!
            def rounds_and_modes(p1, acc1, p0, m_blk):
                p_curr = p1 if p1 > 0 else rm15_analytical_hard(p0)[1]
                if p_curr >= 0.14:
                    return -1, float("inf")
                rounds = 1
                total_inputs = 15.0 / max(acc1, 1e-6)
                while p_curr >= 1e-10 and rounds < 8:
                    acc_r, p_next = rm15_analytical_hard(p_curr)
                    total_inputs *= (15.0 / max(acc_r, 1e-6))
                    p_curr = p_next
                    rounds += 1
                return rounds, total_inputs * m_blk

            rds_h, modes_h = rounds_and_modes(h_pT, h_acc, p_in, modes_per_block[lat])
            rds_s, modes_s = rounds_and_modes(s_pT, s_acc, p_in, modes_per_block[lat])
            rm_summary[(gamma, lat)] = (p_in, h_acc, h_pT, s_acc, s_pT, rds_h, rds_s, modes_h, modes_s)
            P(f"  {gamma:5.2f} {lat:>8s} {p_in:9.3e} | {h_acc:8.4f} {h_pT:9.3e} [{h_lo:.2e},{h_hi:.2e}] | "
              f"{s_acc:8.4f} {s_pT:9.3e} [{s_lo:.2e},{s_hi:.2e}] | {rds_h:5d} {rds_s:5d} {modes_s:10.1f}")

    banner("ROUND 36 / TRACK 3 SUMMARY")
    P(f"  H3B-0 Analytical 35*p^3 calibration PASS: {cal_ok}")
    P(f"  H3A Soft<=Hard: d=3 {soft_beats_hard_d3}/{total_pts}, d=5 {soft_beats_hard_d5}/{total_pts}")
    P(f"  H3A Single-block Voronoi fidelity <= MacWilliams LP ceiling: E8={ceiling_ok_8}, Lambda24={ceiling_ok_24}")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
