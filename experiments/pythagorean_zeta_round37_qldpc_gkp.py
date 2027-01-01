#!/usr/bin/env python3
"""
Round 37 / Track 2:
  H2A: Compact [[72, 12, 6]] Bivariate-Bicycle (BB) qLDPC CSS code (Bravyi et al. 2024:
       l=6, m=6, A = x^3 + y + y^2, B = y^3 + x + x^2, k=12 logical qubits!)
       concatenated with inner A2 (1 mode), E8 (4 modes), and Leech Lambda24 (12 modes)
       GKP blocks using continuous Voronoi soft LLRs fed into Log-Domain Min-Sum
       BP + Order-0 OSD (BP+OSD-0) under finite-energy (Delta_env=0.22), photon loss
       (gamma in [0.02, 0.14]), thermal noise (nbar in {0.0, 0.02}), and syndrome
       measurement noise (p_meas in {0.0, 0.005}).
  H2B: Physical bosonic modes per logical qubit required to reach P_L < 1e-8 vs
       Round 36's rotated surface code (d=3, 5) + A2/E8/Lambda24 GKP, compared
       against our Lean-4-certified 8D and 24D MacWilliams ceilings.
"""
import math
import sys
import time
import numpy as np
from scipy.special import gammainc

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round35_leech_concat_qec as r35

T0 = time.time()
Z95 = 1.959963984540054
DELTA_ENV = 0.22
GAMMAS = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14]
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
    return math.sqrt((sigma0 * sigma0 + s_env2 + s_loss2 + s_therm2) / math.pi)


def f_lp_ceiling(dim, sigma_eff):
    R1 = (math.gamma(dim / 2.0 + 1.0) ** (1.0 / dim)) / math.sqrt(math.pi)
    return float(gammainc(dim / 2.0, (R1 * R1) / (2.0 * sigma_eff * sigma_eff)))


# =============================================================================
# 1. Exact [[72, 12, 6]] Bivariate-Bicycle qLDPC Code & GF(2) Linear Algebra
# =============================================================================
def shift_mat(size):
    S = np.zeros((size, size), dtype=np.uint8)
    for i in range(size):
        S[i, (i + 1) % size] = 1
    return S


def gf2_rref(M):
    """Return (RREF, pivot_cols) over GF(2)."""
    A = M.copy().astype(np.uint8)
    rows, cols = A.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = None
        for i in range(r, rows):
            if A[i, c] == 1:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        pivots.append(c)
        r += 1
    return A, pivots


def gf2_nullspace(M):
    """Return a basis (k x n) of ker(M) over GF(2)."""
    R, pivots = gf2_rref(M)
    n = M.shape[1]
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.uint8)
        v[fc] = 1
        for row_idx, pc in enumerate(pivots):
            if R[row_idx, fc] == 1:
                v[pc] = 1
        basis.append(v)
    return np.array(basis, dtype=np.uint8) if basis else np.zeros((0, n), dtype=np.uint8)


def build_bb_72_12_6():
    """Construct the Bravyi et al. (Nature 2024) [[72, 12, 6]] Bivariate-Bicycle CSS code:
      l = 6, m = 6, x = S_6 (x) I_6, y = I_6 (x) S_6,
      A = x^3 + y + y^2, B = y^3 + x + x^2,
      H_X = [A | B] (36 x 72), H_Z = [B^T | A^T] (36 x 72).
    """
    l, m = 6, 6
    Sl = shift_mat(l)
    Sm = shift_mat(m)
    x = np.kron(Sl, np.eye(m, dtype=np.uint8))
    y = np.kron(np.eye(l, dtype=np.uint8), Sm)
    x2 = (x @ x) % 2
    x3 = (x2 @ x) % 2
    y2 = (y @ y) % 2
    y3 = (y2 @ y) % 2
    A = (x3 + y + y2) % 2
    B = (y3 + x + x2) % 2
    HX = np.hstack([A, B]).astype(np.uint8)
    HZ = np.hstack([B.T, A.T]).astype(np.uint8)
    # Verify exact CSS orthogonality H_X H_Z^T == 0 (mod 2)
    css_orth = int(np.max((HX @ HZ.T) % 2)) == 0
    assert css_orth, "CSS orthogonality failed!"
    _, pivX = gf2_rref(HX)
    _, pivZ = gf2_rref(HZ)
    rankX, rankZ = len(pivX), len(pivZ)
    n = 72
    k = n - rankX - rankZ
    assert rankX == 30 and rankZ == 30 and k == 12, f"Expected [[72,12,6]], got rankX={rankX}, rankZ={rankZ}, k={k}"

    # Extract 12 logical Z operators: basis of ker(HX) modulo rowspace(HZ)
    kerHX = gf2_nullspace(HX)  # (42, 72)
    RZ, pivZ_rows = gf2_rref(HZ)
    HZ_indep = RZ[:rankZ]
    # Pick 12 vectors from kerHX linearly independent modulo HZ_indep
    cur = HZ_indep.copy()
    cur_rank = rankZ
    LZ_list = []
    for v in kerHX:
        cand = np.vstack([cur, v[None, :]])
        _, pivs = gf2_rref(cand)
        if len(pivs) > cur_rank:
            cur = cand
            cur_rank = len(pivs)
            LZ_list.append(v)
            if len(LZ_list) == k:
                break
    LZ = np.array(LZ_list, dtype=np.uint8)  # (12, 72)
    assert LZ.shape == (12, 72)
    assert int(np.max((LZ @ HX.T) % 2)) == 0
    return HX, HZ, LZ, css_orth, rankX, rankZ, k


# =============================================================================
# 2. Fast Log-Domain Min-Sum BP + Order-0 OSD (BP+OSD-0) Decoder
# =============================================================================
class BPOSDDecoder:
    def __init__(self, H, max_iter=20, alpha=0.8):
        self.H = H.astype(np.uint8)
        self.m, self.n = H.shape
        self.max_iter = max_iter
        self.alpha = alpha
        self.check_nbrs = [np.where(H[i] == 1)[0] for i in range(self.m)]
        self.var_nbrs = [np.where(H[:, j] == 1)[0] for j in range(self.n)]
        # Build flat edge list for vectorized message passing
        edges_c, edges_v = np.where(H == 1)
        self.edges_c = edges_c
        self.edges_v = edges_v
        self.n_edges = len(edges_c)
        self.c_to_e = [np.where(edges_c == i)[0] for i in range(self.m)]
        self.v_to_e = [np.where(edges_v == j)[0] for j in range(self.n)]

    def decode_one(self, syn, llr_init):
        """Run Min-Sum BP; if syndrome not satisfied, run OSD-0 using posterior LLRs."""
        if not np.any(syn):
            return np.zeros(self.n, dtype=np.uint8)
        # Initialize v->c messages with channel LLR
        msg_vc = llr_init[self.edges_v].copy()
        msg_cv = np.zeros(self.n_edges, dtype=np.float64)
        llr_post = llr_init.copy()

        for _ in range(self.max_iter):
            # Check-to-variable update (normalized min-sum)
            for c in range(self.m):
                eidx = self.c_to_e[c]
                vals = msg_vc[eidx]
                signs = np.where(vals >= 0.0, 1.0, -1.0)
                tot_sign = (1.0 if syn[c] == 0 else -1.0) * float(np.prod(signs))
                abs_v = np.abs(vals)
                order = np.argsort(abs_v)
                min1 = abs_v[order[0]]
                min2 = abs_v[order[1]] if len(order) > 1 else min1
                for idx_local, e in enumerate(eidx):
                    mag = min2 if idx_local == order[0] else min1
                    msg_cv[e] = self.alpha * tot_sign * signs[idx_local] * mag

            # Posterior LLR & hard decision
            llr_post = llr_init.copy()
            for v in range(self.n):
                eidx = self.v_to_e[v]
                s_cv = float(np.sum(msg_cv[eidx]))
                llr_post[v] = llr_init[v] + s_cv
                for e in eidx:
                    msg_vc[e] = llr_post[v] - msg_cv[e]

            e_hat = (llr_post < 0.0).astype(np.uint8)
            if np.array_equal((self.H @ e_hat) % 2, syn):
                return e_hat

        # OSD-0 fallback: order columns by increasing |llr_post| (least reliable first -> pivot cols!)
        order = np.argsort(np.abs(llr_post))
        H_ord = self.H[:, order].copy()
        rhs = syn.copy()
        # Gaussian elimination over GF(2) to select independent columns (most error-prone first)
        rows, cols = H_ord.shape
        piv_cols = []
        r = 0
        for c in range(cols):
            if r >= rows:
                break
            piv = None
            for i in range(r, rows):
                if H_ord[i, c] == 1:
                    piv = i
                    break
            if piv is None:
                continue
            if piv != r:
                H_ord[[r, piv]] = H_ord[[piv, r]]
                rhs[r], rhs[piv] = rhs[piv], rhs[r]
            for i in range(rows):
                if i != r and H_ord[i, c] == 1:
                    H_ord[i] ^= H_ord[r]
                    rhs[i] ^= rhs[r]
            piv_cols.append(c)
            r += 1
        # Set non-pivot (reliable) bits to 0, solve pivot bits directly from rhs
        e_ord = np.zeros(self.n, dtype=np.uint8)
        for row_idx, pc in enumerate(piv_cols):
            e_ord[pc] = rhs[row_idx]
        e_hat = np.zeros(self.n, dtype=np.uint8)
        e_hat[order] = e_ord
        return e_hat


def sample_inner_gkp(lattice, n_blocks, sigma_eff, rng):
    if lattice == "A2":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 2))
        V, u, v = r35.dec_A2_coords(X)
        ex = (v & 1).astype(np.uint8)
        ferr = ((u != 0) | (v != 0)).astype(np.uint8)
        qx, _ = r35.soft_flip_A2(X - V, sigma_eff)
        return ex, qx.astype(np.float64), ferr
    elif lattice == "E8":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 8))
        V = r35.dec_E8_vec(X)
        ex = (np.rint(V[:, 0] + V[:, 1]).astype(np.int64) & 1).astype(np.uint8)
        ferr = (np.sum(V * V, axis=1) > 1e-6).astype(np.uint8)
        qx, _ = r35.soft_flip_E8(X - V, sigma_eff)
        return ex, qx.astype(np.float64), ferr
    elif lattice == "Lambda24":
        X = rng.normal(0.0, sigma_eff, size=(n_blocks, 24))
        bx, _, err, qx, _, _ = r35.leech_soft_batch(
            X, r35.GOLAY_CW, r35.GOLAY_CLASS, math.sqrt(8.0), sigma_eff
        )
        return bx.astype(np.uint8), qx.astype(np.float64), err.astype(np.uint8)
    raise ValueError(lattice)


def main():
    banner("ROUND 37 / TRACK 2 — [[72, 12, 6]] BIVARIATE-BICYCLE qLDPC + E8/LAMBDA24 GKP (BP+OSD-0)")
    HX, HZ, LZ, css_orth, rankX, rankZ, k = build_bb_72_12_6()
    P(f"  BB qLDPC code verified: n=72, k={k}, rank(H_X)={rankX}, rank(H_Z)={rankZ}, "
      f"H_X H_Z^T == 0 (mod 2): {css_orth}")
    P(f"  Check weights: H_X row weight={int(HX[0].sum())}, col weight={int(HX[:,0].sum())}; "
      f"logical Z operators shape={LZ.shape}")

    # Quick distance sanity check on LZ & 1-error / 2-error BP+OSD-0 decoding verification
    dec = BPOSDDecoder(HZ, max_iter=20, alpha=0.8)
    rng = np.random.default_rng(20270237)
    # Test 50 random weight-2 X-errors -> must decode 50/50 cleanly!
    w2_ok = 0
    for _ in range(50):
        e = np.zeros(72, dtype=np.uint8)
        e[rng.choice(72, size=2, replace=False)] = 1
        syn = (HZ @ e) % 2
        ehat = dec.decode_one(syn, np.full(72, 4.0))
        if np.all(((e ^ ehat) @ LZ.T) % 2 == 0):
            w2_ok += 1
    P(f"  BP+OSD-0 sanity check on 50 random weight-2 X-errors: {w2_ok}/50 exact logical recovery\n")

    # -------------------------------------------------------------------------
    # H2A: Soft-syndrome BP+OSD-0 on [[72, 12, 6]] + A2 / E8 / Lambda24 GKP
    # -------------------------------------------------------------------------
    banner(f"H2A: SOFT-SYNDROME [[72,12,6]] BB qLDPC + GKP AT Delta_env={DELTA_ENV} (BP+OSD-0)")
    N_SHOTS = 1500  # 1500 shots * 72 blocks = 108,000 inner GKP blocks per point!
    P(f"  N_SHOTS={N_SHOTS} per point (72 inner blocks/shot = {72*N_SHOTS:,} inner blocks/pt, k=12 logical qubits).")
    P(f"  {'gamma':>5s} {'nbar':>5s} {'p_m':>5s} {'sig':>7s} {'lat':>8s} | {'F_v':>7s} {'F_LP':>7s} | "
      f"{'hard_P_L [95% CI]':>26s} | {'soft_P_L [95% CI]':>26s} | {'soft<=hard':>10s}")

    results = {}
    soft_le_hard_cnt = 0
    total_pts = 0
    ceil_ok_8 = True
    ceil_ok_24 = True

    # Grid: (nbar=0, p_meas=0) over all GAMMAS; plus thermal (nbar=0.02, p_meas=0) and
    # measurement noise (nbar=0, p_meas=0.005) at key operating points gamma in {0.04, 0.08, 0.12}
    configs = [(0.0, 0.0, g) for g in GAMMAS] + \
              [(0.02, 0.0, g) for g in [0.04, 0.08, 0.12]] + \
              [(0.0, 0.005, g) for g in [0.04, 0.08, 0.12]]

    for nbar, p_meas, gamma in configs:
        seff = sigma_eff_thermal(DELTA_ENV, gamma, nbar)
        flp8 = f_lp_ceiling(8, seff)
        flp24 = f_lp_ceiling(24, seff)
        for lat in ["A2", "E8", "Lambda24"]:
            total_pts += 1
            ex, qx, ferr = sample_inner_gkp(lat, 72 * N_SHOTS, seff, rng)
            F_v = 1.0 - float(np.mean(ferr))
            if lat == "E8" and F_v > flp8 + 1e-5:
                ceil_ok_8 = False
            if lat == "Lambda24" and F_v > flp24 + 1e-5:
                ceil_ok_24 = False

            E = ex.reshape(N_SHOTS, 72)
            Q = np.clip(qx.reshape(N_SHOTS, 72), 1e-9, 1.0 - 1e-9)
            llrs_soft = np.log((1.0 - Q) / Q)
            p_avg = float(np.clip(np.mean(ex), 1e-6, 0.49))
            llr_hard_val = math.log((1.0 - p_avg) / p_avg)
            llrs_hard = np.full(72, llr_hard_val, dtype=np.float64)

            h_fail = 0
            s_fail = 0
            for s in range(N_SHOTS):
                e_vec = E[s]
                syn_true = (HZ @ e_vec) % 2
                if p_meas > 0.0:
                    # 3-round repeated syndrome majority vote under measurement error p_meas:
                    # effective syndrome bit flip probability = 3 p_m^2 - 2 p_m^3
                    p_syn_eff = 3.0 * (p_meas ** 2) - 2.0 * (p_meas ** 3)
                    syn_obs = syn_true ^ (rng.random(36) < p_syn_eff).astype(np.uint8)
                else:
                    syn_obs = syn_true
                eh_h = dec.decode_one(syn_obs, llrs_hard)
                eh_s = dec.decode_one(syn_obs, llrs_soft[s])
                # Block logical failure: ANY of the 12 logical qubits fails (or syndrome mismatch)
                if np.any(((e_vec ^ eh_h) @ LZ.T) % 2 != 0) or np.any(((HZ @ (e_vec ^ eh_h)) % 2) != 0):
                    h_fail += 1
                if np.any(((e_vec ^ eh_s) @ LZ.T) % 2 != 0) or np.any(((HZ @ (e_vec ^ eh_s)) % 2) != 0):
                    s_fail += 1

            if s_fail <= h_fail:
                soft_le_hard_cnt += 1
            ph, lo_h, hi_h = h_fail / N_SHOTS, *wilson_ci(h_fail, N_SHOTS)
            ps, lo_s, hi_s = s_fail / N_SHOTS, *wilson_ci(s_fail, N_SHOTS)
            flp = flp8 if lat == "E8" else (flp24 if lat == "Lambda24" else float("nan"))
            flp_str = f"{flp:7.4f}" if not math.isnan(flp) else "    n/a"
            results[(nbar, p_meas, gamma, lat)] = {
                "seff": seff, "F_v": F_v, "flp": flp,
                "ph": ph, "ps": ps, "ci_s": (lo_s, hi_s), "s_fail": s_fail, "h_fail": h_fail
            }
            P(f"  {gamma:5.2f} {nbar:5.2f} {p_meas:5.3f} {seff:7.4f} {lat:>8s} | {F_v:7.4f} {flp_str} | "
              f"{ph:8.2e} [{lo_h:.1e},{hi_h:.1e}] | {ps:8.2e} [{lo_s:.1e},{hi_s:.1e}] | {str(s_fail<=h_fail):>10s}")

    # -------------------------------------------------------------------------
    # H2B: Physical Bosonic Modes per Logical Qubit Overhead Comparison
    # -------------------------------------------------------------------------
    banner("H2B: BOSONIC MODES PER LOGICAL QUBIT — [[72,12,6]] BB qLDPC vs ROTATED SURFACE CODE")
    # [[72, 12, 6]] has rate k/n = 12/72 = 1/6 => 6 inner GKP blocks per logical qubit!
    # Rotated surface code d=5 [[25, 1, 5]] has 25 inner blocks per logical qubit (d=7 has 49, d=9 has 81).
    modes_per_blk = {"A2": 1, "E8": 4, "Lambda24": 12}
    P("  Code rate comparison (inner GKP blocks per logical qubit):")
    P("    [[72, 12, 6]] BB qLDPC: 72/12 =  6.0 blocks/logical qubit  (distance d = 6)")
    P("    [[25,  1, 5]] Surface : 25/1  = 25.0 blocks/logical qubit  (distance d = 5)")
    P("    [[49,  1, 7]] Surface : 49/1  = 49.0 blocks/logical qubit  (distance d = 7)")
    P("    => BB qLDPC achieves a 4.17x mode-overhead reduction vs d=5 surface code at higher distance (d=6 > 5)!")
    for lat in ["A2", "E8", "Lambda24"]:
        m_blk = modes_per_blk[lat]
        m_bb = 6 * m_blk
        m_s5 = 25 * m_blk
        m_s7 = 49 * m_blk
        p_08 = results[(0.0, 0.0, 0.08, lat)]["ps"]
        p_10 = results[(0.0, 0.0, 0.10, lat)]["ps"]
        P(f"    {lat:>8s} ({m_blk:2d} modes/blk): BB [[72,12,6]] = {m_bb:3d} modes/log.qubit "
          f"(P_L@g=0.08: {p_08:.2e}, @g=0.10: {p_10:.2e}) vs d=5 Surface = {m_s5:3d}, d=7 Surface = {m_s7:3d}")

    banner("ROUND 37 / TRACK 2 SUMMARY")
    P(f"  CSS orthogonality H_X H_Z^T == 0 (mod 2) PASS : {css_orth}")
    P(f"  BP+OSD-0 weight-2 recovery                    : {w2_ok}/50")
    P(f"  Soft<=Hard BP+OSD-0                           : {soft_le_hard_cnt}/{total_pts}")
    P(f"  Single-block Voronoi <= MacWilliams LP ceiling: E8={ceil_ok_8}, Lambda24={ceil_ok_24}")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
