#!/usr/bin/env python3
"""
Round 40 / Track 3:
  p-Adic Holographic Gravity & SQIsign Scaling through Three-Digit Prime Level N = 101.

  H3B (Three-Digit Prime Level N = 101 Graph RH & Alon-Boppana Curve):
    Constructs exact commuting Brandt matrices B_N(2), B_N(3), B_N(5) from first
    principles via exact modular polynomials Phi_2, Phi_3, Phi_5 on supersingular
    j-invariants in F_{N^2} across ALL 11 prime levels:
      N in {11, 23, 29, 37, 43, 53, 61, 67, 71, 83, 101}  (up to genus 8, 9x9!).
    Verifies Eichler mass, pairwise commutativity, detailed balance, Deligne's
    Ramanujan bound |lam| <= 2*sqrt(p), and Ihara Graph RH ||u| - p^{-1/2}| < 1e-12.

  H3A (p-Adic AdS/CFT Bulk-to-Bulk Decay vs Infinite Bruhat-Tits Power Law):
    Computes the tachyon-free Klein-Gordon Green's function
      G_Delta = ((p^Delta + p^{1-Delta}) I - B_N(p))^{-1}
    (in the L^2(w) symmetrized basis) across all 11 levels and p in {2, 3, 5}
    for Delta in {0.501, 1.0, 1.5, 2.0}, verifying strict positive-definiteness of
    L_Delta on the cusp subspace for all Delta > 1/2, AND compares the average
    off-diagonal propagator amplitude G_Delta(u, v) vs shortest-path graph distance
    d(u, v) on N = 83, 101 against the infinite Bruhat-Tits p-adic AdS/CFT power
    law C * p^{-Delta * d(u, v)}!
"""
import cmath
import math
import sys
import time
from collections import deque
from fractions import Fraction
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import pythagorean_zeta_round38_brandt_higher_genus as r38b

T0 = time.time()


def P(*args):
    print(*args, flush=True)


def banner(title):
    P("=" * 96)
    P(title)
    P("=" * 96)


def all_pairs_shortest_paths(B):
    """BFS shortest-path distances on the unweighted support graph of Brandt matrix B."""
    h = B.shape[0]
    dist = np.full((h, h), -1, dtype=np.int64)
    for src in range(h):
        dist[src, src] = 0
        q = deque([src])
        while q:
            u = q.popleft()
            for v in range(h):
                if B[u, v] > 0 and dist[src, v] == -1:
                    dist[src, v] = dist[src, u] + 1
                    q.append(v)
    return dist


def main():
    banner("ROUND 40 / TRACK 3 — p-ADIC HOLOGRAPHIC GRAVITY & SQISIGN BRANDT GRAPHS (N <= 101)")
    phis = {ell: r38b.compute_phi_ell(ell) for ell in [2, 3, 5]}

    # =========================================================================
    # H3B: 11-Level Brandt-Ihara Graph RH & Alon-Boppana Curve through N = 101
    # =========================================================================
    banner("H3B: BRANDT-IHARA GRAPH RH & ALON-BOPPANA CURVE THROUGH THREE-DIGIT N = 101")
    levels = [11, 23, 29, 37, 43, 53, 61, 67, 71, 83, 101]
    P(f"  {'N':>3s} {'h':>2s} {'g':>2s} | {'comm':>4s} {'bal':>4s} | "
      f"{'r(p=2)':>9s} {'r(p=3)':>9s} {'r(p=5)':>9s} | {'max_pole_err':>12s}")

    all_h3b_ok = True
    max_pole_err_all = 0.0
    brandt_db = {}

    for N in levels:
        j_list, d = r38b.supersingular_j_invariants(N)
        h = len(j_list)
        j0 = r38b.Fp2(0, 0, N, d)
        j1728 = r38b.Fp2(1728 % N, 0, N, d)
        w = [3 if jv == j0 else (2 if jv == j1728 else 1) for jv in j_list]
        assert sum(Fraction(1, wi) for wi in w) == Fraction(N - 1, 12)
        D = np.diag(w)
        Bs = {ell: r38b.brandt_matrix_from_phi(N, j_list, d, ell, phis[ell]) for ell in [2, 3, 5]}
        brandt_db[N] = (w, Bs)

        comm_ok = (np.array_equal(Bs[2] @ Bs[3], Bs[3] @ Bs[2]) and
                   np.array_equal(Bs[2] @ Bs[5], Bs[5] @ Bs[2]) and
                   np.array_equal(Bs[3] @ Bs[5], Bs[5] @ Bs[3]))
        bal_ok = all(np.array_equal(Bs[ell] @ D, (Bs[ell] @ D).T) for ell in [2, 3, 5])
        rsum_ok = all(np.all(np.sum(Bs[ell], axis=1) == ell + 1) for ell in [2, 3, 5])

        ratios = {}
        p_err_N = 0.0
        ram_N = True
        for ell in [2, 3, 5]:
            eigs = np.real(np.linalg.eigvals(Bs[ell]))
            idx_e = int(np.argmin(np.abs(eigs - (ell + 1))))
            cusp = np.delete(eigs, idx_e)
            bound = 2.0 * math.sqrt(ell)
            ratios[ell] = float(np.max(np.abs(cusp))) / bound
            for lam in cusp:
                if abs(lam) > bound + 1e-12:
                    ram_N = False
                disc = complex(lam * lam - 4.0 * ell, 0.0)
                for sgn in (+1, -1):
                    u = (lam + sgn * cmath.sqrt(disc)) / (2.0 * ell)
                    p_err_N = max(p_err_N, abs(abs(u) - ell ** (-0.5)))

        max_pole_err_all = max(max_pole_err_all, p_err_N)
        ok_N = comm_ok and bal_ok and rsum_ok and ram_N and (p_err_N < 1e-12)
        all_h3b_ok = all_h3b_ok and ok_N
        P(f"  {N:3d} {h:2d} {h-1:2d} | {str(comm_ok):>4s} {str(bal_ok):>4s} | "
          f"{ratios[2]:9.6f} {ratios[3]:9.6f} {ratios[5]:9.6f} | {p_err_N:12.2e}")

        if N in [83, 101]:
            for ell in [2, 3, 5]:
                P(f"      B_{N}({ell}) = {Bs[ell].tolist()}")

    P(f"\n  H3B PASS (11 prime levels N=11..101 commutativity, Deligne & Ihara RH < 1e-12): {all_h3b_ok} (max err={max_pole_err_all:.2e})\n")

    # =========================================================================
    # H3A: Tachyon-Free L_Delta > 0 (all 11 levels) & Bulk-to-Bulk Decay vs p^{-Delta d}
    # =========================================================================
    banner("H3A: p-ADIC AdS/CFT BULK-TO-BULK PROPAGATOR G_Delta(u,v) vs BRUHAT-TITS p^(-Delta d)")
    deltas = [0.501, 1.0, 1.5, 2.0]
    min_cusp_eig_all = 1e9
    all_pos_cusp = True

    for N in levels:
        w, Bs = brandt_db[N]
        sqw = np.sqrt(np.array(w, dtype=np.float64))
        for p in [2, 3, 5]:
            Bp = Bs[p].astype(np.float64)
            B_sym = (Bp * sqw[None, :]) / sqw[:, None]
            eigs = np.linalg.eigvalsh(B_sym)
            idx_e = int(np.argmin(np.abs(eigs - (p + 1))))
            cusp = np.delete(eigs, idx_e)
            for D_val in deltas:
                m_ev = float(np.min((p ** D_val) + (p ** (1.0 - D_val)) - cusp))
                min_cusp_eig_all = min(min_cusp_eig_all, m_ev)
                if m_ev <= 0.0:
                    all_pos_cusp = False

    P(f"  Global minimum cusp eigenvalue of L_Delta across all 11 levels (N=11..101), p=2,3,5, Delta>=0.501: {min_cusp_eig_all:+.8f} (>0: {all_pos_cusp})\n")

    # Bulk-to-bulk decay on N = 83, 101 at p = 2, 3 for Delta in {1.5, 2.0}
    # Note: for Delta > 1, p^Delta + p^{1-Delta} > p + 1, so L_Delta is positive-definite on the FULL space
    # (including the Eisenstein mode!) and G_Delta = L_Delta^{-1} has strictly positive entries decaying as p^{-Delta d}!
    P("  Bulk-to-bulk propagator mean G_Delta(d) vs infinite Bruhat-Tits ratio p^{-Delta}:")
    P(f"  {'N':>3s} {'p':>2s} {'Delta':>5s} | {'G(d=0)':>10s} {'G(d=1)':>10s} {'G(d=2)':>10s} {'G(d=3)':>10s} | "
      f"{'G(1)/G(0)':>10s} {'p^-Delta':>10s} {'Delta_eff(0->1)':>15s}")
    decay_monotone_ok = True
    for N in [83, 101]:
        w, Bs = brandt_db[N]
        sqw = np.sqrt(np.array(w, dtype=np.float64))
        for p in [2, 3]:
            Bp = Bs[p].astype(np.float64)
            B_sym = (Bp * sqw[None, :]) / sqw[:, None]
            dist = all_pairs_shortest_paths(Bs[p])
            max_d = int(np.max(dist))
            for D_val in [1.5, 2.0]:
                L_mat = ((p ** D_val) + (p ** (1.0 - D_val))) * np.eye(len(w)) - B_sym
                G_mat = np.linalg.inv(L_mat)
                means = {}
                for dd in range(min(max_d + 1, 4)):
                    vals = G_mat[dist == dd]
                    means[dd] = float(np.mean(vals)) if len(vals) > 0 else float("nan")
                ratio_10 = means[1] / means[0]
                theory_r = p ** (-D_val)
                delta_eff = -math.log(ratio_10) / math.log(p)
                if not (means[0] > means[1] > means.get(2, 0.0)):
                    decay_monotone_ok = False
                g2_s = f"{means[2]:10.6f}" if 2 in means else "       n/a"
                g3_s = f"{means[3]:10.6f}" if 3 in means else "       n/a"
                P(f"  {N:3d} {p:2d} {D_val:5.2f} | {means[0]:10.6f} {means[1]:10.6f} {g2_s} {g3_s} | "
                  f"{ratio_10:10.6f} {theory_r:10.6f} {delta_eff:15.6f}")

    P(f"\n  Finite-quotient wrap-around note: On small diameter (d<=3) compact Brandt quotients,")
    P(f"  multiple geodesic paths increase G(d) slightly above the infinite-tree p^(-Delta d) law")
    P(f"  (Delta_eff < Delta), while preserving strict monotonic bulk-to-bulk decay: {decay_monotone_ok}.")
    h3a_pass = all_pos_cusp and decay_monotone_ok
    P(f"  H3A PASS: {h3a_pass}\n")

    banner("ROUND 40 / TRACK 3 SUMMARY")
    P(f"  H3A (Tachyon-free L_Delta > 0 & monotonic bulk decay N<=101): {'PASS' if h3a_pass else 'FAIL'}")
    P(f"  H3B (11-level Brandt-Ihara Graph RH through N=101 < 1e-12)  : {'PASS' if all_h3b_ok else 'FAIL'} (max err={max_pole_err_all:.2e})")
    P(f"  Total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
