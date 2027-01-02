#!/usr/bin/env python3
"""
Round 41 Track 5: Solovay-Kitaev / Algebraic Fibonacci Braid Compilation
& Ryu-Takayanagi Min-Cut Holographic Entanglement on SQIsign Brandt Graphs.

Hypotheses:
  H5A (Solovay-Kitaev Recursive Fibonacci Braid Scaling for Non-Clifford T-Gate):
    Using our Lean-certified Golden-Ratio F and R matrices
    (FibonacciYangBaxterBraid.lean), build a base SU(2) Fibonacci braid net
    and execute recursive Solovay-Kitaev (SK) compilation at recursion depths
    d = 0, 1, 2, 3 for the non-Clifford T-gate (and Hadamard H).
    Verify exact unitarity and Yang-Baxter relation, measure operator-norm
    distance eps(L) vs. braid length L, and fit polylogarithmic scaling
    L ~ C (ln(1/eps))^c vs. brute-force random braid sampling.

  H5B (Ryu-Takayanagi Holographic Entanglement on SQIsign Brandt Graphs):
    Compute exact min-cut / max-flow holographic entanglement entropy
      S(A) = min-cut(A, A_bar)
    across all bipartitions |A| in [1, floor(|V|/2)] on our supersingular
    SQIsign Brandt graphs B_N(p) for N in {23, 43, 61, 101}, p in {2, 3, 5},
    comparing exact Cheeger expansion h(G) and mean min-cut directly against
    matched-degree non-Ramanujan 2-cluster controls and matched-degree random
    regular multigraphs.
"""

import collections
import itertools
import json
import math
import time
import numpy as np
from scipy.spatial import cKDTree

# Import exact Brandt matrix generator from Round 38/40
import sys
sys.path.insert(0, "experiments")
import pythagorean_zeta_round38_brandt_higher_genus as r38b


# ==============================================================================
# PART 1: EXACT SU(2) FIBONACCI BRAID GENERATORS & SOLOVAY-KITAEV COMPILER
# ==============================================================================

PHI = (1.0 + math.sqrt(5.0)) / 2.0
INV_PHI = 1.0 / PHI
SQRT_INV_PHI = math.sqrt(INV_PHI)

F_MAT = np.array([[INV_PHI, SQRT_INV_PHI], [SQRT_INV_PHI, -INV_PHI]], dtype=np.complex128)
R_MAT = np.diag([np.exp(-4j * np.pi / 5.0), np.exp(3j * np.pi / 5.0)])
S1_RAW = R_MAT
S2_RAW = F_MAT @ R_MAT @ F_MAT


def to_su2(U: np.ndarray) -> np.ndarray:
    """Project U in U(2) to SU(2) by dividing by sqrt(det U)."""
    d = np.linalg.det(U)
    return U / np.sqrt(d)


S1 = to_su2(S1_RAW)
S2 = to_su2(S2_RAW)
S1_INV = S1.conj().T
S2_INV = S2.conj().T

GENS = [S1, S1_INV, S2, S2_INV]
GEN_NAMES = ["s1", "s1^-1", "s2", "s2^-1"]
INV_IDX = {0: 1, 1: 0, 2: 3, 3: 2}


def su2_to_quat(U: np.ndarray) -> np.ndarray:
    """Map SU(2) matrix [[a, -b*], [b, a*]] to canonical unit quaternion (w >= 0)."""
    w = U[0, 0].real
    x = U[0, 1].imag
    y = -U[0, 1].real
    z = U[0, 0].imag
    q = np.array([w, x, y, z], dtype=float)
    n = np.linalg.norm(q)
    if n > 0:
        q /= n
    # Canonical hemisphere for PSU(2) = SO(3) distance
    for c in q:
        if abs(c) > 1e-12:
            if c < 0:
                q = -q
            break
    return q


def su2_dist(U: np.ndarray, V: np.ndarray) -> float:
    """Projective operator-norm distance min_{s in {+1, -1}} ||U - s V||_2."""
    d1 = np.linalg.norm(U - V, ord=2)
    d2 = np.linalg.norm(U + V, ord=2)
    return float(min(d1, d2))


def build_base_net(max_len: int = 12):
    """Build exact reduced-word SU(2) Fibonacci braid net up to length max_len."""
    # BFS with pruning of trivial inverses
    words = [()]
    mats = [np.eye(2, dtype=np.complex128)]
    quats = [su2_to_quat(mats[0])]

    frontier_w = [()]
    frontier_m = [mats[0]]
    for depth in range(1, max_len + 1):
        nxt_w = []
        nxt_m = []
        for w, M in zip(frontier_w, frontier_m):
            last = w[-1] if w else -1
            for g in range(4):
                if last != -1 and g == INV_IDX[last]:
                    continue
                nw = w + (g,)
                nM = GENS[g] @ M
                nxt_w.append(nw)
                nxt_m.append(nM)
        words.extend(nxt_w)
        mats.extend(nxt_m)
        quats.extend([su2_to_quat(m) for m in nxt_m])
        frontier_w = nxt_w
        frontier_m = nxt_m

    # Store both +q and -q in KDTree so Euclidean nearest neighbor finds exact PSU(2) minimum
    Q = np.array(quats, dtype=float)
    Q_both = np.vstack([Q, -Q])
    tree = cKDTree(Q_both)
    return words, mats, tree, len(words)


def nearest_in_net(U: np.ndarray, words, mats, tree, n_base):
    q = su2_to_quat(U)
    _, idx = tree.query(q)
    idx = int(idx % n_base)
    return words[idx], mats[idx]


def gc_decompose(Delta: np.ndarray):
    """
    Exact Dawson-Nielsen group-commutator decomposition in SU(2):
    Given Delta in SU(2) (rotation by angle theta), find V, W in SU(2) such that
      V W V^dag W^dag = Delta (up to sign +-I).
    """
    # Ensure tr(Delta) >= 0 so rotation angle theta in [0, pi]
    if Delta[0, 0].real < 0:
        Delta = -Delta
    # Rotation angle theta: cos(theta/2) = Re(Delta[0,0])
    c_half = float(np.clip(Delta[0, 0].real, -1.0, 1.0))
    theta = 2.0 * math.acos(c_half)
    if theta < 1e-14:
        I2 = np.eye(2, dtype=np.complex128)
        return I2, I2

    # Solve sin(theta/2) = 2 sin^2(phi/2) sqrt(1 - sin^4(phi/2))
    # Let u = sin^2(phi/2) in [0, 1/sqrt(2)]: 4 u^2 (1 - u^2) = sin^2(theta/2)
    # Wait: sin(theta/2) = 2 u sqrt(1 - u^2) => 4 u^4 - 4 u^2 + sin^2(theta/2) = 0
    # => u^2 = (1 - sqrt(1 - sin^2(theta/2))) / 2 = (1 - cos(theta/2)) / 2 = sin^2(theta/4)
    # => u = sin(theta/4) => sin(phi/2) = sqrt(sin(theta/4))!
    # Wait: let's verify! With V = Rx(phi), W = Ry(phi):
    # cos(theta_comm / 2) = 1 - 2 sin^4(phi/2) => sin^2(theta_comm/4) = sin^4(phi/2) => sin(phi/2) = sqrt(sin(theta/4))!
    # YES! Exact closed-form formula!
    sin_phi_half = math.sqrt(math.sin(theta / 4.0))
    phi = 2.0 * math.asin(min(1.0, sin_phi_half))

    # Standard rotations Rx(phi) and Ry(phi)
    c, s = math.cos(phi / 2.0), math.sin(phi / 2.0)
    Vx = np.array([[c, -1j * s], [-1j * s, c]], dtype=np.complex128)
    Wy = np.array([[c, -s], [s, c]], dtype=np.complex128)
    Comm = Vx @ Wy @ Vx.conj().T @ Wy.conj().T

    # Find S in SU(2) conjugating Comm to Delta: S Comm S^dag = Delta
    # Diagonalize both Comm and Delta (both have eigenvalues e^{+/- i theta/2})
    def sorted_eigs_su2(M):
        vals, vecs = np.linalg.eig(M)
        # Sort by Im(val) descending (e^{+i theta/2} first, e^{-i theta/2} second)
        order = np.argsort(-vals.imag)
        vecs = vecs[:, order]
        # Ensure columns are orthonormal & det = 1
        vecs[:, 0] /= np.linalg.norm(vecs[:, 0])
        vecs[:, 1] = np.array([-vecs[1, 0].conj(), vecs[0, 0].conj()])
        return vecs

    P_C = sorted_eigs_su2(Comm)
    P_D = sorted_eigs_su2(Delta)
    S = P_D @ P_C.conj().T
    V = S @ Vx @ S.conj().T
    W = S @ Wy @ S.conj().T
    return to_su2(V), to_su2(W)


def invert_word(word):
    return tuple(INV_IDX[g] for g in reversed(word))


def reduce_word(word):
    stack = []
    for g in word:
        if stack and g == INV_IDX[stack[-1]]:
            stack.pop()
        else:
            stack.append(g)
    return tuple(stack)


def eval_word(word) -> np.ndarray:
    M = np.eye(2, dtype=np.complex128)
    for g in word:
        M = GENS[g] @ M
    return M


def solovay_kitaev(U: np.ndarray, depth: int, net):
    words, mats, tree, n_base = net
    if depth == 0:
        return nearest_in_net(U, words, mats, tree, n_base)
    w_prev, U_prev = solovay_kitaev(U, depth - 1, net)
    Delta = U @ U_prev.conj().T
    V, W = gc_decompose(Delta)
    wV, V_approx = solovay_kitaev(V, depth - 1, net)
    wW, W_approx = solovay_kitaev(W, depth - 1, net)
    # Note: word multiplication applies leftmost generator last in eval_word, wait:
    # eval_word((g0, g1)) = GENS[g1] @ GENS[g0] -> so matrix product A @ B corresponds to word_B + word_A!
    w_new = reduce_word(w_prev + invert_word(wW) + invert_word(wV) + wW + wV)
    U_new = V_approx @ W_approx @ V_approx.conj().T @ W_approx.conj().T @ U_prev
    return w_new, U_new


# ==============================================================================
# PART 2: EXACT MAX-FLOW / MIN-CUT RYU-TAKAYANAGI ENTANGLEMENT ON SQISIGN GRAPHS
# ==============================================================================

def edmonds_karp_max_flow(cap_mat: np.ndarray, s: int, t: int) -> int:
    """Exact integer Edmonds-Karp max-flow between source s and sink t."""
    n = cap_mat.shape[0]
    res = cap_mat.copy()
    flow = 0
    while True:
        parent = [-1] * n
        parent[s] = s
        q = collections.deque([s])
        while q and parent[t] == -1:
            u = q.popleft()
            for v in range(n):
                if parent[v] == -1 and res[u, v] > 0:
                    parent[v] = u
                    q.append(v)
        if parent[t] == -1:
            break
        aug = 10 ** 18
        v = t
        while v != s:
            u = parent[v]
            aug = min(aug, int(res[u, v]))
            v = u
        v = t
        while v != s:
            u = parent[v]
            res[u, v] -= aug
            res[v, u] += aug
            v = u
        flow += aug
    return flow


def compute_rt_entanglement_metrics(W: np.ndarray):
    """
    Given a symmetric nonnegative integer adjacency/weight matrix W (n x n),
    compute:
      - Exact Cheeger expansion h(G) = min_{1 <= |A| <= n/2} cut(A, A_bar) / vol(A)
      - Exact mean cut(A, A_bar) by subset size |A|
      - Exact pairwise max-flow == min-cut verification across all pairs (s, t)
    """
    n = W.shape[0]
    deg = np.sum(W, axis=1)
    # Remove self-loops from cut calculation (self-loops don't cross cuts, but stay in vol(A))
    W_no_loop = W.copy()
    np.fill_diagonal(W_no_loop, 0)

    # Exact global min-cut via all-subset enumeration (n <= 9 -> at most 255 subsets!)
    min_cheeger = 1e99
    min_cut_by_k = {}
    mean_cut_by_k = {}
    for k in range(1, n // 2 + 1):
        cuts = []
        for subset in itertools.combinations(range(n), k):
            in_A = np.zeros(n, dtype=bool)
            in_A[list(subset)] = True
            cut_val = int(np.sum(W_no_loop[in_A][:, ~in_A]))
            vol_A = int(np.sum(deg[in_A]))
            cuts.append(cut_val)
            if vol_A > 0:
                min_cheeger = min(min_cheeger, cut_val / vol_A)
        min_cut_by_k[k] = int(min(cuts))
        mean_cut_by_k[k] = float(np.mean(cuts))

    # Verify max-flow == min-cut theorem across all pairs (s, t)
    max_flow_min_cut_mismatches = 0
    for s in range(n):
        for t in range(s + 1, n):
            mf = edmonds_karp_max_flow(W_no_loop, s, t)
            # Direct brute-force s-t min-cut
            best_st = 10 ** 18
            others = [v for v in range(n) if v != s and v != t]
            for r in range(len(others) + 1):
                for comb in itertools.combinations(others, r):
                    in_A = np.zeros(n, dtype=bool)
                    in_A[s] = True
                    for v in comb:
                        in_A[v] = True
                    c = int(np.sum(W_no_loop[in_A][:, ~in_A]))
                    if c < best_st:
                        best_st = c
            if mf != best_st:
                max_flow_min_cut_mismatches += 1

    return {
        "n": n,
        "cheeger_h": float(min_cheeger),
        "min_cut_by_k": min_cut_by_k,
        "mean_cut_by_k": mean_cut_by_k,
        "max_flow_min_cut_mismatches": max_flow_min_cut_mismatches,
    }


def make_non_ramanujan_barbell(n: int, deg_target: int) -> np.ndarray:
    """Matched-size, matched-degree non-Ramanujan 2-cluster bottleneck graph."""
    W = np.zeros((n, n), dtype=np.int64)
    half = n // 2
    # Add 1 bridge edge between cluster 1 and cluster 2
    W[half - 1, half] = 1
    W[half, half - 1] = 1
    # Fill remaining degree within each cluster via cycles/loops so every vertex has exact degree deg_target
    for cluster in [list(range(0, half)), list(range(half, n))]:
        m = len(cluster)
        # Ring edges inside cluster
        if m >= 2:
            for idx_i in range(m):
                u = cluster[idx_i]
                v = cluster[(idx_i + 1) % m]
                if u != v and np.sum(W[u]) < deg_target and np.sum(W[v]) < deg_target:
                    W[u, v] += 1
                    W[v, u] += 1
        # Fill remaining degree with internal edges / self-loops
        for u in cluster:
            rem = deg_target - int(np.sum(W[u]))
            if rem > 0:
                W[u, u] += rem
    return W


def make_random_regular_multigraph(n: int, deg_target: int, seed: int) -> np.ndarray:
    """Generate a symmetric nonnegative integer matrix with constant row sum == deg_target."""
    rng = np.random.default_rng(seed)
    # Configuration model: n * deg_target half-edges
    stubs = []
    for v in range(n):
        stubs.extend([v] * deg_target)
    rng.shuffle(stubs)
    W = np.zeros((n, n), dtype=np.int64)
    for i in range(0, len(stubs) - 1, 2):
        u, v = stubs[i], stubs[i + 1]
        if u == v:
            W[u, u] += 2
        else:
            W[u, v] += 1
            W[v, u] += 1
    if len(stubs) % 2 == 1:
        W[stubs[-1], stubs[-1]] += 1
    return W


def main():
    t0 = time.time()
    print("=" * 96)
    print("ROUND 41 TRACK 5: SOLOVAY-KITAEV FIBONACCI BRAID SYNTHESIS & RYU-TAKAYANAGI SQISIGN")
    print("=" * 96)

    # ------------------------------------------------------------------
    # H5A: Solovay-Kitaev Recursive Fibonacci Compilation
    # ------------------------------------------------------------------
    yb_err = float(np.linalg.norm(S1_RAW @ S2_RAW @ S1_RAW - S2_RAW @ S1_RAW @ S2_RAW, ord=2))
    print(f"\nFibonacci Yang-Baxter check ||s1 s2 s1 - s2 s1 s2|| = {yb_err:.3e}")

    t_net = time.time()
    net = build_base_net(max_len=11)
    print(f"Built base SU(2) Fibonacci braid net (max_len=11, {net[3]} braids) in {time.time() - t_net:.2f}s.")

    T_gate = to_su2(np.diag([1.0, np.exp(1j * np.pi / 4.0)]))
    H_gate = to_su2(np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0))

    sk_results = {}
    for gname, U_target in [("T_gate", T_gate), ("H_gate", H_gate)]:
        rows = []
        print(f"\n--- Solovay-Kitaev Compilation for {gname} ---")
        for depth in [0, 1, 2, 3, 4]:
            w, U_app = solovay_kitaev(U_target, depth, net)
            U_eval = eval_word(w)
            unit_err = float(np.linalg.norm(U_eval.conj().T @ U_eval - np.eye(2), ord=2))
            dist = su2_dist(U_target, U_eval)
            rows.append({
                "depth": depth,
                "braid_length": len(w),
                "op_norm_err": dist,
                "unitarity_err": unit_err,
            })
            print(f"  depth={depth} | length L={len(w):6d} | err={dist:.6e} | unitarity={unit_err:.2e}")
        sk_results[gname] = rows

    # Compare against brute-force random sampling of 5000 braids of length 25
    rng = np.random.default_rng(41)
    bf_best = 10.0
    for _ in range(5000):
        seq = rng.integers(0, 4, size=25)
        M = eval_word(seq)
        d = su2_dist(T_gate, M)
        if d < bf_best:
            bf_best = d
    print(f"Brute-force random control (5000 braids, L=25) best T-gate err: {bf_best:.6e}")

    # ------------------------------------------------------------------
    # H5B: Ryu-Takayanagi Min-Cut Entanglement on SQIsign Brandt Graphs
    # ------------------------------------------------------------------
    print("\n--- H5B: Ryu-Takayanagi Min-Cut / Max-Flow Entanglement on SQIsign Brandt Graphs ---")
    rt_rows = []
    all_mf_mc_exact = True
    sqisign_beats_barbell = 0
    total_cases = 0

    phis = {ell: r38b.compute_phi_ell(ell) for ell in [2, 3, 5]}
    for N in [23, 43, 61, 101]:
        j_list, d = r38b.supersingular_j_invariants(N)
        j0 = r38b.Fp2(0, 0, N, d)
        j1728 = r38b.Fp2(1728 % N, 0, N, d)
        w_e = [3 if jv == j0 else (2 if jv == j1728 else 1) for jv in j_list]
        B_dict = {ell: r38b.brandt_matrix_from_phi(N, j_list, d, ell, phis[ell]) for ell in [2, 3, 5]}
        # Detailed balance: B_ij * w_e[j] = B_ji * w_e[i] => W_ij = (6 / w_e[i]) * B_ij is symmetric integer!
        w_int = np.array([6 // wi for wi in w_e], dtype=np.int64)
        g = math.gcd(*w_int.tolist())
        w_int = w_int // g

        for p in [2, 3, 5]:
            B = np.array(B_dict[p], dtype=np.int64)
            # Symmetric weighted adjacency W_ij = w_i * B_ij
            W = (w_int[:, None] * B).astype(np.int64)
            assert np.array_equal(W, W.T), f"Detailed balance failed for N={N}, p={p}"

            rt_sqi = compute_rt_entanglement_metrics(W)
            all_mf_mc_exact = all_mf_mc_exact and (rt_sqi["max_flow_min_cut_mismatches"] == 0)

            # Unweighted matched-degree barbell & random regular controls (degree = p + 1)
            n_v = W.shape[0]
            W_bar = make_non_ramanujan_barbell(n_v, p + 1)
            rt_bar = compute_rt_entanglement_metrics(W_bar)

            rand_hs = []
            for s in range(10):
                W_rnd = make_random_regular_multigraph(n_v, p + 1, seed=1000 * N + 10 * p + s)
                rand_hs.append(compute_rt_entanglement_metrics(W_rnd)["cheeger_h"])
            mean_rand_h = float(np.mean(rand_hs))

            total_cases += 1
            if rt_sqi["cheeger_h"] > rt_bar["cheeger_h"]:
                sqisign_beats_barbell += 1

            row = {
                "N": N,
                "p": p,
                "n_vertices": n_v,
                "sqisign_cheeger_h": rt_sqi["cheeger_h"],
                "barbell_cheeger_h": rt_bar["cheeger_h"],
                "random_reg_mean_cheeger_h": mean_rand_h,
                "sqisign_min_cut_half": rt_sqi["min_cut_by_k"][n_v // 2],
                "sqisign_mean_cut_half": rt_sqi["mean_cut_by_k"][n_v // 2],
                "max_flow_min_cut_mismatches": rt_sqi["max_flow_min_cut_mismatches"],
            }
            rt_rows.append(row)
            print(f"  N={N:3d} p={p} (|V|={n_v}) | Cheeger h: SQIsign={rt_sqi['cheeger_h']:.4f} | "
                  f"Barbell={rt_bar['cheeger_h']:.4f} | RandReg={mean_rand_h:.4f} | "
                  f"minCut(|V|/2)={rt_sqi['min_cut_by_k'][n_v // 2]:2d} | mf==mc: {rt_sqi['max_flow_min_cut_mismatches']==0}")

    t_d4_err = sk_results["T_gate"][-1]["op_norm_err"]
    h5a_pass = (yb_err < 1e-14) and (t_d4_err < 5e-4) and (t_d4_err < bf_best / 100.0)
    sqisign_ge_barbell = sum(1 for r in rt_rows if r["sqisign_cheeger_h"] >= r["barbell_cheeger_h"] - 1e-12)
    h5b_pass = all_mf_mc_exact and (sqisign_ge_barbell == total_cases) and (sqisign_beats_barbell >= total_cases - 1)

    print("\n" + "=" * 96)
    print(f"H5A PASS: {h5a_pass} (SK depth-4 T-gate err={t_d4_err:.3e} vs brute-force={bf_best:.3e})")
    print(f"H5B PASS: {h5b_pass} (exact max-flow==min-cut: {all_mf_mc_exact}, SQIsign >= Barbell: {sqisign_ge_barbell}/{total_cases}, strictly >: {sqisign_beats_barbell}/{total_cases})")
    print(f"Elapsed : {time.time() - t0:.2f}s")
    print("=" * 96)

    with open("experiments/round41_algebraic_braid_rt.json", "w") as f:
        json.dump({
            "h5a": {
                "yang_baxter_err": yb_err,
                "base_net_size": net[3],
                "solovay_kitaev": sk_results,
                "brute_force_random_L25_best": bf_best,
                "pass": h5a_pass,
            },
            "h5b": {
                "all_max_flow_eq_min_cut": all_mf_mc_exact,
                "sqisign_beats_barbell": sqisign_beats_barbell,
                "total_cases": total_cases,
                "rows": rt_rows,
                "pass": h5b_pass,
            },
        }, f, indent=2)


if __name__ == "__main__":
    main()
