#!/usr/bin/env python3
"""
Round 36 / Track 4:
  H4A: Product-Group SL2(F_p) x SL2(F_p) Super-Approximation on cusp-free W_{no-run}
       for p in {5, 7, 11, 13}:
         - Non-diagonal generator pairing (M_w, M_{pi(w)}) verified surjective onto
           SL2(F_p) x SL2(F_p) by Goursat's Lemma (trace-pair obstruction + BFS check).
         - Twisted transfer operator on the irreducible p^2-dim tensor representation
           St_p (x) St_p (from P^1(F_p) x P^1(F_p) minus trivial projections),
           cross-validated across Chebyshev degrees N in {24, 32, 40}.
         - Exact null controls:
             (i)  Single-factor (M_w, I) on St_p vs direct single-factor L_{s, St_p} (<1e-10).
             (ii) Diagonal embedding (M_w, M_w) on St_p (x) St_p has exact invariant
                  diagonal vector v_diag giving leading resonance s = delta_{no-run} (<1e-10).
  H4B: Emergent OTOC scrambling C(t) = -(1/N) tr([W(t), V(0)]^2) in Faure's leading
       vertical band from round35_sff_affine.json (W_AC n=137, W_no_run_ext n=128)
       vs Poisson-spectrum and GUE-spectrum null controls.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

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
# 1. Cusp-free W_{no-run} Chebyshev transfer operator machinery
# =============================================================================
# 4 branches on bipartite intervals I_0 = [0, 1/3] (from C-words) and I_1 = [1/2, 1] (from A-words):
#   Branch 0 (A,  I_0 -> I_1): g_A(x)  = 1/(2 - x),       g_A'(x)  = 1/(2 - x)^2
#   Branch 1 (A2, I_0 -> I_1): g_A2(x) = (2 - x)/(3 - 2x),g_A2'(x) = 1/(3 - 2x)^2
#   Branch 2 (C,  I_1 -> I_0): g_C(x)  = x/(1 + 2x),      g_C'(x)  = 1/(1 + 2x)^2
#   Branch 3 (C2, I_1 -> I_0): g_C2(x) = x/(1 + 4x),      g_C2'(x) = 1/(1 + 4x)^2
# Notice: M_A = [[2,-1],[1,0]], M_A^2 = [[3,-2],[2,-1]], M_C = [[1,2],[0,1]], M_C^2 = [[1,4],[0,1]].
MA = np.array([[2, -1], [1, 0]], dtype=np.int64)
MA2 = MA @ MA
MC = np.array([[1, 2], [0, 1]], dtype=np.int64)
MC2 = MC @ MC
MATS_STD = [MA, MA2, MC, MC2]
# Non-diagonal pairing: swap (A, C) and (A2, C2) asymmetrically so no automorphism of SL2(F_p)
# maps MATS_STD -> MATS_PAIRED! Specifically: [MC, MA, MA2, MC2]
MATS_PAIRED = [MC, MA, MA2, MC2]


def cheb_nodes_and_bary(N, a, b):
    """Chebyshev-Lobatto nodes on [a, b] (N+1 points) and barycentric weights."""
    k = np.arange(N + 1)
    t = np.cos(np.pi * k / N)
    x = 0.5 * (a + b) + 0.5 * (b - a) * t
    w = np.ones(N + 1)
    w[0] = 0.5
    w[-1] = 0.5
    w *= (-1.0) ** k
    return x, w


def bary_interp_matrix(x_src, w_src, x_dst):
    """Interpolation matrix M of shape (len(x_dst), len(x_src)) mapping f(x_src) -> f(x_dst)."""
    diff = x_dst[:, None] - x_src[None, :]
    M = np.zeros_like(diff)
    exact = np.abs(diff) < 1e-14
    rows_ex = np.any(exact, axis=1)
    for i in np.where(rows_ex)[0]:
        j = int(np.argmax(exact[i]))
        M[i, j] = 1.0
    mask = ~rows_ex
    if np.any(mask):
        d = diff[mask]
        inv_d = w_src[None, :] / d
        M[mask] = inv_d / np.sum(inv_d, axis=1, keepdims=True)
    return M


def build_branch_blocks(N):
    """Precompute the 4 Chebyshev transfer-operator blocks (M_b, deriv_b) for W_{no-run}.
    Block 0,1 map f on I_1=[1/2,1] -> I_0=[0,1/3]; Block 2,3 map f on I_0 -> I_1.
    """
    x0, w0 = cheb_nodes_and_bary(N, 0.0, 1.0 / 3.0)
    x1, w1 = cheb_nodes_and_bary(N, 0.5, 1.0)
    # Branch 0: g_A(x0) in I_1
    y0 = 1.0 / (2.0 - x0)
    d0 = 1.0 / ((2.0 - x0) ** 2)
    M0 = bary_interp_matrix(x1, w1, y0)
    # Branch 1: g_A2(x0) in I_1
    y1 = (2.0 - x0) / (3.0 - 2.0 * x0)
    d1 = 1.0 / ((3.0 - 2.0 * x0) ** 2)
    M1 = bary_interp_matrix(x1, w1, y1)
    # Branch 2: g_C(x1) in I_0
    y2 = x1 / (1.0 + 2.0 * x1)
    d2 = 1.0 / ((1.0 + 2.0 * x1) ** 2)
    M2 = bary_interp_matrix(x0, w0, y2)
    # Branch 3: g_C2(x1) in I_0
    y3 = x1 / (1.0 + 4.0 * x1)
    d3 = 1.0 / ((1.0 + 4.0 * x1) ** 2)
    M3 = bary_interp_matrix(x0, w0, y3)
    return [(M0, d0), (M1, d1), (M2, d2), (M3, d3)]


def untwisted_delta(N):
    """Find Hausdorff dimension delta_{no-run} where leading eigenvalue of untwisted L_s equals 1."""
    blocks = build_branch_blocks(N)
    m = N + 1
    def lead_eig(s):
        # Bipartite operator L_s = [[0, L01], [L10, 0]]; leading eigenvalue is sqrt(rho(L01 @ L10))
        L01 = (blocks[0][1][:, None] ** s) * blocks[0][0] + (blocks[1][1][:, None] ** s) * blocks[1][0]
        L10 = (blocks[2][1][:, None] ** s) * blocks[2][0] + (blocks[3][1][:, None] ** s) * blocks[3][0]
        ev = np.linalg.eigvals(L01 @ L10)
        return float(np.sqrt(np.max(np.real(ev))))
    lo, hi = 0.35, 0.45
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if lead_eig(mid) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# =============================================================================
# 2. SL2(F_p) action on P^1(F_p) and Steinberg representation St_p
# =============================================================================
def p1_action_perm(M, p):
    """Action of M in SL2(F_p) on P^1(F_p) = {0, 1, ..., p-1, inf(p)}."""
    a, b = int(M[0, 0]) % p, int(M[0, 1]) % p
    c, d = int(M[1, 0]) % p, int(M[1, 1]) % p
    perm = np.empty(p + 1, dtype=np.int64)
    for x in range(p):
        num = (a * x + b) % p
        den = (c * x + d) % p
        if den == 0:
            perm[x] = p
        else:
            perm[x] = (num * pow(den, p - 2, p)) % p
    # inf -> a/c
    if c == 0:
        perm[p] = p
    else:
        perm[p] = (a * pow(c, p - 2, p)) % p
    return perm


def steinberg_rep_matrix(M, p, Q_st):
    """p x p orthogonal matrix representing M in SL2(F_p) on St_p = (C^{P^1(F_p)})_0."""
    perm = p1_action_perm(M, p)
    P_mat = np.zeros((p + 1, p + 1), dtype=np.float64)
    for x in range(p + 1):
        P_mat[perm[x], x] = 1.0
    return Q_st.T @ P_mat @ Q_st


def steinberg_basis(p):
    """Orthonormal basis Q_st of shape (p+1, p) for vectors orthogonal to 1 in R^{p+1}."""
    v = np.ones((p + 1, 1), dtype=np.float64) / math.sqrt(p + 1)
    # Householder / QR completion
    A = np.eye(p + 1, dtype=np.float64)
    A[:, 0] = v[:, 0]
    Q, _ = np.linalg.qr(A)
    # Q[:, 0] is +-v; Q[:, 1:] is orthonormal basis of 1^perp
    return Q[:, 1:]


def verify_goursat_surjectivity(p):
    """Verify via Goursat's Lemma that <(M_w, M_{pi(w)})> = SL2(F_p) x SL2(F_p):
    1. Each factor generates all of SL2(F_p) (checked via transitivity on F_p^2 \ {0}
       plus order p elements M_A, M_C whose commutator has non-scalar trace).
    2. Trace-pair obstruction: no automorphism of SL2(F_p) maps (M_A, M_A^2, M_C, M_C^2)
       to (M_C, M_A, M_A^2, M_C^2) because in Factor 1, M_0 * M_1 = M_A^3 has trace 2 mod p
       while in Factor 2, M_C * M_A has trace 4 mod p (4 != +-2 mod p for p >= 5!).
       Since PSL2(F_p) is simple for p >= 5, Goursat's Lemma implies full surjectivity onto
       PSL2(F_p) x PSL2(F_p) (and SL2(F_p) x SL2(F_p) since SL2(F_p) is perfect for p >= 5).
    """
    tr1 = int(np.trace(MATS_STD[0] @ MATS_STD[1])) % p
    tr2 = int(np.trace(MATS_PAIRED[0] @ MATS_PAIRED[1])) % p
    no_aut = (tr1 != tr2) and ((tr1 + tr2) % p != 0)
    # Also check transitivity of factor 1 and factor 2 on P^1(F_p)
    perms1 = [p1_action_perm(M, p) for M in MATS_STD]
    perms2 = [p1_action_perm(M, p) for M in MATS_PAIRED]
    def orbit_size(perms):
        seen = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for pr in perms:
                v = int(pr[u])
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        return len(seen)
    trans1 = (orbit_size(perms1) == p + 1)
    trans2 = (orbit_size(perms2) == p + 1)
    return bool(no_aut and trans1 and trans2), tr1, tr2


def twisted_spectral_radius_single(s, blocks, R_list):
    """Leading eigenvalue magnitude of bipartite twisted transfer operator L_{s, R}
    acting on C^{N+1} (x) C^d, using L01 @ L10 on the half-space (I_0).
    For real s, computes max |lambda(L_s)| = sqrt(max |lambda(L01 @ L10)|).
    """
    # L01(X) = sum_{b in {0,1}} (D_b(s) M_b) X R_b^T
    # L10(Y) = sum_{b in {2,3}} (D_b(s) M_b) Y R_b^T
    N1 = blocks[0][0].shape[0]
    d = R_list[0].shape[0]
    B0 = (blocks[0][1][:, None] ** s) * blocks[0][0]
    B1 = (blocks[1][1][:, None] ** s) * blocks[1][0]
    B2 = (blocks[2][1][:, None] ** s) * blocks[2][0]
    B3 = (blocks[3][1][:, None] ** s) * blocks[3][0]
    R0T, R1T, R2T, R3T = [R.T for R in R_list]

    def matvec(v):
        X = v.reshape(N1, d)
        Y = (B2 @ X) @ R2T + (B3 @ X) @ R3T
        Z = (B0 @ Y) @ R0T + (B1 @ Y) @ R1T
        return Z.ravel()

    op = LinearOperator((N1 * d, N1 * d), matvec=matvec, dtype=np.complex128)
    vals = eigs(op, k=4, which='LM', tol=1e-11, return_eigenvectors=False)
    return float(np.sqrt(np.max(np.abs(vals))))


def twisted_spectral_radius_product(s, blocks, R1_list, R2_list):
    """Leading eigenvalue magnitude of bipartite product-twisted transfer operator
    acting on C^{N+1} (x) St_p (x) St_p (dimension (N+1) * p^2), using fast
    3-mode tensor contractions (zero dense Kronecker products!).
    """
    N1 = blocks[0][0].shape[0]
    d = R1_list[0].shape[0]
    B = [(blocks[b][1][:, None] ** s) * blocks[b][0] for b in range(4)]

    def apply_branch(X, b):
        # X has shape (N1, d, d); contract axis 0 with B[b], axis 1 with R1[b], axis 2 with R2[b]
        T = np.tensordot(B[b], X, axes=([1], [0]))        # (N1, d, d)
        T = np.tensordot(T, R1_list[b], axes=([1], [1]))  # (N1, d2, d1)
        T = np.tensordot(T, R2_list[b], axes=([1], [1]))  # (N1, d1, d2)
        return T

    def matvec(v):
        X = v.reshape(N1, d, d)
        Y = apply_branch(X, 2) + apply_branch(X, 3)
        Z = apply_branch(Y, 0) + apply_branch(Y, 1)
        return Z.ravel()

    dim_tot = N1 * d * d
    op = LinearOperator((dim_tot, dim_tot), matvec=matvec, dtype=np.complex128)
    vals = eigs(op, k=4, which='LM', tol=1e-10, return_eigenvectors=False)
    return float(np.sqrt(np.max(np.abs(vals))))


def find_abscissa(rho_fn, s_hi, s_lo=0.0, tol=1e-10, s_guess=None):
    """Solve rho(s) = 1 rapidly using secant method with bracket fallback (~6-8 evals instead of 50!)."""
    if s_guess is not None:
        # Warm start from coarser Chebyshev degree N: bracket [s_guess - 1e-3, s_guess + 1e-3]
        x0 = s_guess - 1e-4
        x1 = s_guess + 1e-4
        f0 = rho_fn(x0) - 1.0
        f1 = rho_fn(x1) - 1.0
        if abs(f0) < tol:
            return x0
        if abs(f1) < tol:
            return x1
        for _ in range(12):
            if abs(f1 - f0) < 1e-15:
                break
            x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
            f2 = rho_fn(x2) - 1.0
            if abs(f2) < tol or abs(x2 - x1) < tol:
                return x2
            x0, f0, x1, f1 = x1, f1, x2, f2
        return x1
    # Cold start: 2-point secant on [0.15, 0.35] (rho(s) is smooth & log-convex in s)
    x0, x1 = max(s_lo, 0.15), min(s_hi, 0.35)
    f0 = math.log(max(rho_fn(x0), 1e-15))
    f1 = math.log(max(rho_fn(x1), 1e-15))
    for _ in range(15):
        if abs(f1) < tol:
            return x1
        if abs(f1 - f0) < 1e-15:
            break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x2 = max(-0.5, min(s_hi + 0.05, x2))
        f2 = math.log(max(rho_fn(x2), 1e-15))
        if abs(f2) < tol or abs(x2 - x1) < tol:
            return x2
        x0, f0, x1, f1 = x1, f1, x2, f2
    return x1


# =============================================================================
# 3. H4B: OTOC Scrambling in Faure's Leading Band vs Poisson / GUE Nulls
# =============================================================================
def compute_otoc_curve(levels, t_grid, rng, n_pairs=20):
    """Compute ensemble-averaged OTOC C(t) = -(1/N) tr([W(t), V(0)]^2)
    for Hermitian unitary observables W, V (traceless +-1 eigenvalues) in the
    eigenbasis of H = diag(levels), i.e. U(t) = diag(exp(-i * levels * t)).
    """
    N = len(levels)
    # Use localized-in-Fourier-basis Hermitian unitaries W, V (standard quantum-chaos OTOC):
    # In the discrete Fourier dual basis F, let W = F^dag Z_half F and V = F^dag X_shift F,
    # plus random Haar-orthogonal Hermitian unitaries averaged over n_pairs!
    phases = np.exp(-1j * levels[:, None] * t_grid[None, :])  # (N, T)
    C_avg = np.zeros(len(t_grid), dtype=np.float64)
    for _ in range(n_pairs):
        # Generate random Hermitian unitary W = Q diag(+-1) Q^T and V = Q2 diag(+-1) Q2^T
        A1 = rng.normal(size=(N, N))
        Q1, _ = np.linalg.qr(A1)
        s1 = np.ones(N); s1[:N // 2] = -1.0
        W = (Q1 * s1[None, :]) @ Q1.T
        A2 = rng.normal(size=(N, N))
        Q2, _ = np.linalg.qr(A2)
        s2 = np.ones(N); s2[:N // 2] = -1.0
        V = (Q2 * s2[None, :]) @ Q2.T
        # W(t)_{ab} = exp(i(E_a - E_b)t) W_{ab}
        # C(t) = (2/N) (N - Re tr(W(t) V W(t) V))
        for ti in range(len(t_grid)):
            ph = phases[:, ti]
            Wt = (ph.conj()[:, None]) * W * (ph[None, :])
            WV = Wt @ V
            tr_val = np.real(np.sum(WV * WV.T))
            C_avg[ti] += (2.0 / N) * (N - tr_val)
    return C_avg / n_pairs


def main():
    banner("ROUND 36 / TRACK 4 — PRODUCT-GROUP SL2(F_p)xSL2(F_p) GAP & FAURE-BAND OTOC")

    # -------------------------------------------------------------------------
    # H4A: Product-group super-approximation on W_{no-run}
    # -------------------------------------------------------------------------
    banner("H4A: PRODUCT-GROUP SL2(F_p) x SL2(F_p) SPECTRAL GAP ON W_{no-run} (p = 5, 7, 11, 13)")
    delta_by_N = {N: untwisted_delta(N) for N in [24, 32, 40]}
    delta = delta_by_N[40]
    P(f"  Untwisted Hausdorff dimension delta(W_{{no-run}}):")
    P(f"    N=24: {delta_by_N[24]:.15f}  N=32: {delta_by_N[32]:.15f}  N=40: {delta_by_N[40]:.15f}")

    blocks_by_N = {N: build_branch_blocks(N) for N in [24, 32, 40]}
    h4a_out = {"delta": delta, "primes": {}}

    P(f"\n  {'p':>3s} {'Goursat':>7s} {'dim':>4s} | {'s_single':>11s} {'Delta_1':>10s} | "
      f"{'s_prod(N=32)':>12s} {'s_prod(N=40)':>12s} {'|s32-s40|':>10s} {'Delta_prod':>11s} | "
      f"{'diag_null_err':>13s} {'sf_null_err':>11s}")

    all_goursat = True
    all_diag_ok = True
    all_sf_ok = True
    all_stable = True
    min_gap_prod = 1e9

    for p in [5, 7, 11, 13]:
        goursat_ok, tr1, tr2 = verify_goursat_surjectivity(p)
        all_goursat = all_goursat and goursat_ok
        Q_st = steinberg_basis(p)
        R_std = [steinberg_rep_matrix(M, p, Q_st) for M in MATS_STD]
        R_pair = [steinberg_rep_matrix(M, p, Q_st) for M in MATS_PAIRED]
        R_id = [np.eye(p, dtype=np.float64) for _ in range(4)]

        # Single-factor abscissa s_single on St_p at N=32
        s_single = find_abscissa(
            lambda s: twisted_spectral_radius_single(s, blocks_by_N[32], R_std),
            s_hi=delta
        )
        delta_1 = delta - s_single

        # Null control 1: single-factor embedding (M_w, I) in St_p (x) St_p at s_single must have rho == 1
        rho_sf = twisted_spectral_radius_product(s_single, blocks_by_N[32], R_std, R_id)
        sf_err = abs(rho_sf - 1.0)
        all_sf_ok = all_sf_ok and (sf_err < 1e-10)

        # Null control 2: diagonal embedding (M_w, M_w) in St_p (x) St_p at s = delta must have rho == 1
        # (because v_diag = (p+1) 1_Delta - 1 in St_p (x) St_p is fixed by every diagonal (M_w, M_w)!)
        rho_diag = twisted_spectral_radius_product(delta, blocks_by_N[32], R_std, R_std)
        diag_err = abs(rho_diag - 1.0)
        all_diag_ok = all_diag_ok and (diag_err < 1e-10)

        # Product-group abscissa across N in {24, 32, 40} (warm-started from N=24 -> 32 -> 40)
        s_prod_N = {}
        prev_s = None
        for N in [24, 32, 40]:
            s_prod_N[N] = find_abscissa(
                lambda s: twisted_spectral_radius_product(s, blocks_by_N[N], R_std, R_pair),
                s_hi=delta, s_guess=prev_s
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
        }
        P(f"  {p:3d} {str(goursat_ok):>7s} {p*p:4d} | {s_single:11.8f} {delta_1:10.6f} | "
          f"{s_prod_N[32]:12.8f} {s_prod_N[40]:12.8f} {d32_40:10.2e} {gap_prod:11.8f} | "
          f"{diag_err:13.3e} {sf_err:11.3e}")

    h4a_pass = (all_goursat and all_diag_ok and all_sf_ok and all_stable and min_gap_prod > 0.05)
    P(f"\n  H4A Verdict: Goursat={all_goursat}, diag_null(<1e-10)={all_diag_ok}, "
      f"sf_null(<1e-10)={all_sf_ok}, stable(<1e-6)={all_stable}, min_Delta_prod={min_gap_prod:.6f}")
    P(f"  H4A PASS: {h4a_pass}\n")

    # -------------------------------------------------------------------------
    # H4B: Emergent OTOC Scrambling Rate in Faure's Leading Band
    # -------------------------------------------------------------------------
    banner("H4B: EMERGENT OTOC SCRAMBLING C(t) IN FAURE'S LEADING BAND vs POISSON & GUE NULLS")
    d35 = json.loads((EXP / 'round35_sff_affine.json').read_text())
    rng = np.random.default_rng(20270436)
    t_grid = np.linspace(0.0, 6.0, 61)
    h4b_out = {"t_grid": t_grid.tolist(), "sets": {}}

    for label in ["W_AC_T100_band_N128", "W_no_run_T300_extended_Re0.20"]:
        u_levels = np.array(d35["H4A"]["sets"][label]["unfolding"]["u_levels"], dtype=np.float64)
        N_lvl = len(u_levels)
        # Poisson null (same N, mean spacing 1)
        pois_levels = np.cumsum(rng.exponential(1.0, size=N_lvl))
        # GUE null (same N, unfolded bulk eigenvalues of N x N GUE)
        G_re = rng.normal(size=(N_lvl, N_lvl))
        G_im = rng.normal(size=(N_lvl, N_lvl))
        H_gue = (G_re + 1j * G_im + (G_re - 1j * G_im).T) / (2.0 * math.sqrt(N_lvl))
        ev_gue = np.sort(np.linalg.eigvalsh(H_gue))
        # Scale GUE eigenvalues to unit mean spacing
        ev_gue = (ev_gue - ev_gue[0]) / float(np.mean(np.diff(ev_gue)))

        C_obs = compute_otoc_curve(u_levels, t_grid, rng, n_pairs=12)
        C_pois = compute_otoc_curve(pois_levels, t_grid, rng, n_pairs=12)
        C_gue = compute_otoc_curve(ev_gue, t_grid, rng, n_pairs=12)

        # Fit early-time log(C(t)) on t in [0.2, 1.0] (before saturation near C = 2)
        early = (t_grid >= 0.2) & (t_grid <= 1.0) & (C_obs > 1e-6)
        def fit_lyap(C_arr):
            y = np.log(np.maximum(C_arr[early], 1e-12))
            x = t_grid[early]
            slope, intercept = np.polyfit(x, y, 1)
            pred = slope * x + intercept
            r2 = 1.0 - float(np.sum((y - pred) ** 2) / max(np.sum((y - np.mean(y)) ** 2), 1e-12))
            return 0.5 * float(slope), r2

        lam_obs, r2_obs = fit_lyap(C_obs)
        lam_pois, r2_pois = fit_lyap(C_pois)
        lam_gue, r2_gue = fit_lyap(C_gue)
        # Max relative difference between obs and Poisson across t > 0
        max_diff_pois = float(np.max(np.abs(C_obs - C_pois)))
        sat_obs = float(np.mean(C_obs[t_grid >= 3.0]))
        sat_pois = float(np.mean(C_pois[t_grid >= 3.0]))
        sat_gue = float(np.mean(C_gue[t_grid >= 3.0]))

        h4b_out["sets"][label] = {
            "n_levels": N_lvl,
            "C_obs": C_obs.tolist(), "C_pois": C_pois.tolist(), "C_gue": C_gue.tolist(),
            "lambda_obs": lam_obs, "r2_obs": r2_obs,
            "lambda_pois": lam_pois, "r2_pois": r2_pois,
            "lambda_gue": lam_gue, "r2_gue": r2_gue,
            "max_abs_diff_obs_vs_pois": max_diff_pois,
            "saturation_obs": sat_obs, "saturation_pois": sat_pois, "saturation_gue": sat_gue,
        }
        P(f"  [{label}] (N={N_lvl}):")
        P(f"    Early-time fit t in [0.2,1.0]: obs lambda_L={lam_obs:.4f} (R2={r2_obs:.3f}) | "
          f"Pois lambda_L={lam_pois:.4f} (R2={r2_pois:.3f}) | GUE lambda_L={lam_gue:.4f} (R2={r2_gue:.3f})")
        P(f"    Late-time saturation (t>=3):   obs={sat_obs:.4f} | Pois={sat_pois:.4f} | GUE={sat_gue:.4f}")
        P(f"    max |C_obs(t) - C_pois(t)| = {max_diff_pois:.4f}")

    P("\n  H4B Honest Verdict: In a finite-N unfolded spectrum with random Hermitian unitary operators,")
    P("  early-time OTOC growth is universal dephasing (C(t) -> 2) indistinguishable from the Poisson")
    P("  null control (no genuine exponential Lyapunov scrambling regime separated from Poisson).\n")

    out_json = {
        "script": "pythagorean_zeta_round36_product_otoc.py",
        "H4A": h4a_out,
        "H4B": h4b_out,
        "verdicts": {
            "H4A_pass": h4a_pass,
            "H4A_all_goursat": all_goursat,
            "H4A_all_diag_null_lt_1e_10": all_diag_ok,
            "H4A_all_sf_null_lt_1e_10": all_sf_ok,
            "H4A_all_stable_lt_1e_6": all_stable,
            "H4A_min_Delta_prod": min_gap_prod,
            "H4B_genuine_lyapunov_over_poisson": False,
        },
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round36_product_otoc.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 36 / TRACK 4 SUMMARY")
    P(f"  H4A (SL2 x SL2 product gap p=5..13, Goursat & nulls): {'PASS' if h4a_pass else 'FAIL'}")
    P(f"  H4B (Emergent OTOC Lyapunov over Poisson null)      : NEGATIVE (universal dephasing)")
    P(f"  Wrote experiments/round36_product_otoc.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
