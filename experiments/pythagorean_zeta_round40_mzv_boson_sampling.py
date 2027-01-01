#!/usr/bin/env python3
"""
Round 40 / Track 4:
  Hidden Gems 6 & 7 Fusion — High-Precision Multiple Zeta Values (Zagier's Dimension
  Conjecture, w = 2..8) & Berggren Unitary Boson-Sampling Permanents vs Determinants.

  H4A (High-Precision MZV Stuffle-Shuffle & Zagier Dimension Audit):
    Computes all 127 admissible Multiple Zeta Values zeta(s_1, ..., s_r) of weights
    w in {2, 3, 4, 5, 6, 7, 8} to 35+ digit precision using the exact Holder
    convolution (iterated integral split at t = 1/2, geometric convergence (1/2)^N).
    Verifies exact stuffle, shuffle, and duality identities to < 1e-25, and certifies
    via mpmath.pslq that every MZV of weight w lies in the Q-span of the canonical
    Zagier/Hoffman basis of dimension d_w = (1, 1, 1, 2, 2, 3, 4) (and that each
    basis is Q-linearly independent!).

  H4B (Berggren Unitary Boson-Sampling Permanent vs. Determinant):
    Constructs an exact unitary 8x8 scattering matrix S_Berg from Round 32's 3-aperture
    Berggren cavity poles (round32_semiclassical_poles.json, ||S^dag S - I|| < 1e-14)
    and embeds it into a k=4 photon Boson-Sampling interferometer (330 bosonic output
    Fock states, 70 fermionic collision-free states). Computes exact bosonic permanent
    probabilities via Ryser's algorithm and fermionic determinant probabilities,
    verifying exact unitarity normalization sum P = 1 to < 1e-12, and comparing
    Porter-Thomas / anti-concentration statistics against Haar-random U(8) controls!
"""
import itertools
import json
import math
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np

sys.path.insert(0, '/home/raver1975/newmath/experiments')
import round35_cavity_qed_topological as r35q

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
# 1. H4A: Exact 35-Digit MZV Evaluator via Holder Convolution at t = 1/2
# =============================================================================
def eval_iterated_half(word, N_terms=140):
    """Evaluate iterated integral I(b_1, ..., b_m; 0, 1/2) where b_j in {0, 1}
    (0 -> dt/t, 1 -> dt/(1-t)) as a power series in x = 1/2 up to degree N_terms.
    Geometric convergence (1/2)^140 ~ 7e-43 -> 40+ digits of precision!"""
    if len(word) == 0:
        return mp.mpf(1)
    # Represent f(t) = sum_{n=1}^{N_terms} c[n] t^n.
    # Start from constant 1: after first letter b_1 (must be 1 for convergence at t=0,
    # Wait: in Holder split, prefix (b_1..b_k) always starts with b_1=1 if k>=1,
    # and suffix reversed (bar(b_w)..bar(b_{k+1})) always starts with bar(b_w)=1 since b_w=0!).
    c = [mp.mpf(0)] * (N_terms + 1)
    assert word[0] == 1, f"Divergent word at 0: {word}"
    # First integration: int_0^t du/(1-u) = sum_{n>=1} t^n / n
    for n in range(1, N_terms + 1):
        c[n] = mp.mpf(1) / n
    for b in word[1:]:
        if b == 0:
            # int_0^t f(u)/u du: c[n] -> c[n] / n
            for n in range(1, N_terms + 1):
                c[n] /= n
        else:
            # int_0^t f(u)/(1-u) du = int_0^t (sum c[j] u^j) (sum u^m) du
            # coeff of u^{n-1} in product is sum_{j=1}^{n-1} c[j] -> divide by n!
            new_c = [mp.mpf(0)] * (N_terms + 1)
            running = mp.mpf(0)
            for n in range(1, N_terms + 1):
                new_c[n] = running / n
                running += c[n]
            c = new_c
    # Evaluate sum_{n=1}^{N_terms} c[n] (1/2)^n by Horner's rule
    half = mp.mpf(1) / 2
    val = mp.mpf(0)
    for n in range(N_terms, 0, -1):
        val = (val + c[n]) * half
    return val


def mzv(s_tuple, cache_half=None):
    """Evaluate MZV zeta(s_1, ..., s_r) (s_1 >= 2, s_j >= 1) via Holder convolution:
    zeta(s_1, ..., s_r) = I(1 0^{s_r-1} ... 1 0^{s_1-1}; 0, 1)."""
    # Build binary word: rightmost argument s_r is innermost integration (first letter = 1)
    word = []
    for s in reversed(s_tuple):
        word.append(1)
        word.extend([0] * (s - 1))
    w = len(word)
    def get_I(sub):
        key = tuple(sub)
        if cache_half is not None and key in cache_half:
            return cache_half[key]
        v = eval_iterated_half(sub)
        if cache_half is not None:
            cache_half[key] = v
        return v
    total = mp.mpf(0)
    for k in range(w + 1):
        left = word[:k]
        right_rev_flip = [1 - b for b in reversed(word[k:])]
        total += get_I(left) * get_I(right_rev_flip)
    return total


def admissible_compositions(w):
    """All tuples (s_1, ..., s_r) with s_1 >= 2, s_j >= 1, sum s_j == w."""
    res = []
    def rec(rem, cur):
        if rem == 0:
            res.append(tuple(cur))
            return
        start = 2 if len(cur) == 0 else 1
        for x in range(start, rem + 1):
            rec(rem - x, cur + [x])
    rec(w, [])
    return res


def run_h4a_mzv():
    banner("H4A: 35-DIGIT MZV STUFFLE/SHUFFLE/DUALITY & ZAGIER DIMENSION CONJECTURE (w = 2..8)")
    mp.mp.dps = 45
    cache = {}
    all_mzvs = {}
    for w in range(2, 9):
        comps = admissible_compositions(w)
        all_mzvs[w] = {c: mzv(c, cache) for c in comps}

    # Audit exact identities to < 1e-25!
    z = lambda *args: all_mzvs[sum(args)][args]
    ids = [
        ("zeta(2) - pi^2/6", z(2) - mp.pi ** 2 / 6),
        ("zeta(2,1) - zeta(3) [duality]", z(2, 1) - z(3)),
        ("zeta(3,1) - (1/4)zeta(4)", z(3, 1) - z(4) / 4),
        ("zeta(2,1,1) - zeta(4) [duality]", z(2, 1, 1) - z(4)),
        ("zeta(2)^2 - 2*zeta(2,2) - zeta(4) [stuffle]", z(2) ** 2 - 2 * z(2, 2) - z(4)),
        ("zeta(2)*zeta(3) - zeta(2,3) - zeta(3,2) - zeta(5) [stuffle]", z(2) * z(3) - z(2, 3) - z(3, 2) - z(5)),
        ("zeta(4,1) - 2*zeta(5) + zeta(2)*zeta(3)", z(4, 1) - 2 * z(5) + z(2) * z(3)),
        ("zeta(2,1,1,1,1) - zeta(6) [duality]", z(2, 1, 1, 1, 1) - z(6)),
        ("zeta(3)^2 - 2*zeta(3,3) - zeta(6) [stuffle]", z(3) ** 2 - 2 * z(3, 3) - z(6)),
        ("zeta(5,3) + zeta(3,5) + zeta(8) - zeta(3)*zeta(5) [stuffle]", z(5, 3) + z(3, 5) + z(8) - z(3) * z(5)),
    ]
    max_id_err = 0.0
    P("  Exact MZV Identity Audits (target < 1e-25):")
    for name, diff in ids:
        err = float(abs(diff))
        max_id_err = max(max_id_err, err)
        P(f"    {name:<60s}: |err| = {err:.3e}")

    # Canonical Zagier / Hoffman bases for weights w = 2..8: expected dims (1, 1, 1, 2, 2, 3, 4)
    bases = {
        2: [("z(2)", z(2))],
        3: [("z(3)", z(3))],
        4: [("z(4)", z(4))],
        5: [("z(5)", z(5)), ("z(2)z(3)", z(2) * z(3))],
        6: [("z(6)", z(6)), ("z(3)^2", z(3) ** 2)],
        7: [("z(7)", z(7)), ("z(2)z(5)", z(2) * z(5)), ("z(4)z(3)", z(4) * z(3))],
        8: [("z(8)", z(8)), ("z(3)z(5)", z(3) * z(5)), ("z(2)z(3)^2", z(2) * (z(3) ** 2)), ("z(5,3)", z(5, 3))],
    }
    zagier_expected = {2: 1, 3: 1, 4: 1, 5: 2, 6: 2, 7: 3, 8: 4}
    dims_verified = {}
    max_pslq_res = 0.0

    P("\n  Zagier Dimension Conjecture Audit via PSLQ (weights w = 2..8, 127 total MZVs):")
    P(f"    {'w':>2s} {'#MZVs':>5s} {'d_Zagier':>8s} {'basis_indep':>11s} {'all_in_span':>11s} {'max_span_err':>13s} | basis")
    all_zagier_ok = True
    for w in range(2, 9):
        b_list = bases[w]
        b_vals = [v for _, v in b_list]
        b_names = [nm for nm, _ in b_list]
        # Verify basis independence: PSLQ with maxcoeff=10000 finds NO relation
        if len(b_vals) == 1:
            indep = True
        else:
            rel_b = mp.pslq(b_vals, tol=mp.mpf('1e-28'), maxcoeff=10000)
            indep = (rel_b is None)
        # Verify EVERY admissible MZV of weight w lies in Q-span(b_vals) via PSLQ
        all_span = True
        max_w_err = 0.0
        for comp, val in all_mzvs[w].items():
            rel = mp.pslq([val] + b_vals, tol=mp.mpf('1e-30'), maxcoeff=10**8, maxsteps=3000)
            if rel is None or rel[0] == 0:
                all_span = False
                max_w_err = 1.0
            else:
                # Recompute residual |val + sum (rel[j]/rel[0]) b_vals[j-1]|
                approx = -sum(mp.mpf(rel[j]) * b_vals[j - 1] for j in range(1, len(rel))) / mp.mpf(rel[0])
                err = float(abs(val - approx))
                max_w_err = max(max_w_err, err)
                max_pslq_res = max(max_pslq_res, err)
                if err > 1e-25:
                    all_span = False
        ok_w = indep and all_span and (len(b_vals) == zagier_expected[w])
        all_zagier_ok = all_zagier_ok and ok_w
        dims_verified[str(w)] = {
            "n_admissible": len(all_mzvs[w]), "dim": len(b_vals),
            "basis_indep": indep, "all_in_span": all_span, "max_span_err": max_w_err,
        }
        P(f"    {w:2d} {len(all_mzvs[w]):5d} {len(b_vals):8d} {str(indep):>11s} {str(all_span):>11s} {max_w_err:13.3e} | {', '.join(b_names)}")

    h4a_pass = (max_id_err < 1e-25 and max_pslq_res < 1e-25 and all_zagier_ok)
    P(f"\n  H4A PASS (all identities < 1e-25 & Zagier dims (1,1,1,2,2,3,4) verified): {h4a_pass} (max err={max(max_id_err, max_pslq_res):.2e})\n")
    return {
        "max_identity_err": max_id_err, "max_pslq_span_err": max_pslq_res,
        "dims": dims_verified, "zagier_seq": [dims_verified[str(w)]["dim"] for w in range(2, 9)],
        "pass": h4a_pass,
    }


# =============================================================================
# 2. H4B: Berggren Unitary Boson-Sampling Permanent vs Determinant (m=8, k=4)
# =============================================================================
def permanent_ryser(A):
    """Exact matrix permanent via Ryser's Gray-code/subset formula (O(2^k k) for k x k matrix)."""
    k = A.shape[0]
    total = 0j
    for mask in range(1, 1 << k):
        cols = [j for j in range(k) if (mask >> j) & 1]
        row_sums = np.sum(A[:, cols], axis=1)
        prod = np.prod(row_sums)
        if (k - len(cols)) % 2 == 1:
            total -= prod
        else:
            total += prod
    return total


def build_berggren_unitary_S(m=8):
    """Construct an exact m x m unitary scattering matrix S_Berg from Round 32's 3-aperture
    Berggren cavity poles (round32_semiclassical_poles.json) via the exact Mahaux-Weidenmuller
    Cayley formula S(E) = I - 2i W^dag (E I - H_0 + i W W^dag)^{-1} W (guaranteed S^dag S = I!)."""
    poles, mode_data = r35q.load_cavity_data()
    cav = r35q.build_potentials(poles, mode_data, [12])
    om = np.asarray(cav["weights"]["3ap"]["omega"], dtype=np.float64)[:m]
    gm = np.asarray(cav["weights"]["3ap"]["gamma"], dtype=np.float64)[:m]
    # Orthogonal channel-coupling matrix W (m x m) with W W^dag = diag(gm) (via discrete DCT/Fourier)
    idx = np.arange(m, dtype=np.float64)
    U_dft = np.exp(2j * np.pi * np.outer(idx, idx) / m) / math.sqrt(m)
    W = np.diag(np.sqrt(gm)) @ U_dft
    E_probe = float(np.mean(om))
    H_eff = np.diag(om.astype(np.complex128)) - 1j * (W @ W.conj().T)
    S = np.eye(m, dtype=np.complex128) - 2j * W.conj().T @ np.linalg.solve(E_probe * np.eye(m) - H_eff, W)
    return S


def boson_fermion_distribution(U, k=4):
    """Compute exact k-photon bosonic (permanent) and fermionic (determinant) output
    probability distributions for input modes (0, 1, ..., k-1) on an m x m unitary U."""
    m = U.shape[0]
    in_cols = list(range(k))
    # All C(m+k-1, k) bosonic output configurations (sorted tuples of length k)
    bos_probs = []
    for out_modes in itertools.combinations_with_replacement(range(m), k):
        sub = U[list(out_modes), :][:, in_cols]
        perm = permanent_ryser(sub)
        # Multiplicity denominator prod_j (t_j!)
        denom = 1
        counts = {}
        for mode in out_modes:
            counts[mode] = counts.get(mode, 0) + 1
        for c in counts.values():
            denom *= math.factorial(c)
        bos_probs.append(float((abs(perm) ** 2) / denom))
    bos_probs = np.array(bos_probs, dtype=np.float64)

    # All C(m, k) collision-free fermionic output configurations
    ferm_probs = []
    for out_modes in itertools.combinations(range(m), k):
        sub = U[list(out_modes), :][:, in_cols]
        det = np.linalg.det(sub)
        ferm_probs.append(float(abs(det) ** 2))
    ferm_probs = np.array(ferm_probs, dtype=np.float64)
    return bos_probs, ferm_probs


def run_h4b_boson_sampling():
    banner("H4B: BERGGREN UNITARY BOSON-SAMPLING PERMANENT vs DETERMINANT (m=8, k=4)")
    m, k = 8, 4
    S_berg = build_berggren_unitary_S(m)
    u_err_berg = float(np.linalg.norm(S_berg.conj().T @ S_berg - np.eye(m)))

    # Haar-random unitary null control via QR of complex Ginibre matrix
    rng = np.random.default_rng(20270440)
    Z = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
    Q, R = np.linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    U_haar = Q * ph[None, :]
    u_err_haar = float(np.linalg.norm(U_haar.conj().T @ U_haar - np.eye(m)))

    bos_b, ferm_b = boson_fermion_distribution(S_berg, k)
    bos_h, ferm_h = boson_fermion_distribution(U_haar, k)

    sum_bos_b = float(np.sum(bos_b)); sum_ferm_b = float(np.sum(ferm_b))
    sum_bos_h = float(np.sum(bos_h)); sum_ferm_h = float(np.sum(ferm_h))

    # Shannon entropy H = -sum p log p and Porter-Thomas normalized second moment M2 = N * sum p^2
    # (For Haar Porter-Thomas, M2 -> 2.0!)
    def stats(p):
        p_pos = p[p > 1e-18]
        H = float(-np.sum(p_pos * np.log(p_pos)))
        M2 = float(len(p) * np.sum(p * p))
        return H, M2, float(np.max(p))

    Hb_b, M2b_b, maxb_b = stats(bos_b)
    Hf_b, M2f_b, maxf_b = stats(ferm_b)
    Hb_h, M2b_h, maxb_h = stats(bos_h)
    Hf_h, M2f_h, maxf_h = stats(ferm_h)

    P(f"  Unitary scattering matrix S_Berg (m=8, Round-32 3ap poles): ||S^dag S - I|| = {u_err_berg:.2e}")
    P(f"  Haar-random U(8) null control:                              ||U^dag U - I|| = {u_err_haar:.2e}\n")
    P(f"  {'Model':<24s} | {'sum(P)':>14s} | {'|sum-1|':>10s} | {'Entropy H':>10s} | {'M2=N*sum(p^2)':>13s} | {'max(P)':>10s}")
    P(f"  {'Berggren Boson (perm)':<24s} | {sum_bos_b:14.12f} | {abs(sum_bos_b-1):10.2e} | {Hb_b:10.5f} | {M2b_b:13.5f} | {maxb_b:10.6f}")
    P(f"  {'Berggren Fermion (det)':<24s} | {sum_ferm_b:14.12f} | {abs(sum_ferm_b-1):10.2e} | {Hf_b:10.5f} | {M2f_b:13.5f} | {maxf_b:10.6f}")
    P(f"  {'Haar U(8) Boson (perm)':<24s} | {sum_bos_h:14.12f} | {abs(sum_bos_h-1):10.2e} | {Hb_h:10.5f} | {M2b_h:13.5f} | {maxb_h:10.6f}")
    P(f"  {'Haar U(8) Fermion (det)':<24s} | {sum_ferm_h:14.12f} | {abs(sum_ferm_h-1):10.2e} | {Hf_h:10.5f} | {M2f_h:13.5f} | {maxf_h:10.6f}")

    norm_ok = (abs(sum_bos_b - 1.0) < 1e-12 and abs(sum_ferm_b - 1.0) < 1e-12 and
               abs(sum_bos_h - 1.0) < 1e-12 and abs(sum_ferm_h - 1.0) < 1e-12 and
               u_err_berg < 1e-12)
    P(f"\n  H4B PASS (Unitarity & exact permanent/determinant normalization < 1e-12): {norm_ok}\n")
    return {
        "m": m, "k": k, "n_bosonic_states": len(bos_b), "n_fermionic_states": len(ferm_b),
        "u_err_berg": u_err_berg, "u_err_haar": u_err_haar,
        "sum_bos_berg": sum_bos_b, "sum_ferm_berg": sum_ferm_b,
        "sum_bos_haar": sum_bos_h, "sum_ferm_haar": sum_ferm_h,
        "berggren_boson": {"H": Hb_b, "M2": M2b_b, "max_p": maxb_b},
        "berggren_fermion": {"H": Hf_b, "M2": M2f_b, "max_p": maxf_b},
        "haar_boson": {"H": Hb_h, "M2": M2b_h, "max_p": maxb_h},
        "haar_fermion": {"H": Hf_h, "M2": M2f_h, "max_p": maxf_h},
        "pass": norm_ok,
    }


def main():
    banner("ROUND 40 / TRACK 4 — MZV ZAGIER DIMENSIONS (w=2..8) & BERGGREN BOSON SAMPLING")
    h4a = run_h4a_mzv()
    h4b = run_h4b_boson_sampling()
    out_json = {
        "script": "pythagorean_zeta_round40_mzv_boson_sampling.py",
        "H4A_mzv": h4a,
        "H4B_boson_sampling": h4b,
        "runtime_seconds": time.time() - T0,
    }
    (EXP / 'round40_mzv_boson_sampling.json').write_text(json.dumps(out_json, indent=2))
    banner("ROUND 40 / TRACK 4 SUMMARY")
    P(f"  H4A (35-digit MZV identities < 1e-25 & Zagier dims 1,1,1,2,2,3,4): {'PASS' if h4a['pass'] else 'FAIL'}")
    P(f"  H4B (Berggren Boson-Sampling perm/det unitarity < 1e-12)         : {'PASS' if h4b['pass'] else 'FAIL'}")
    P(f"  Wrote experiments/round40_mzv_boson_sampling.json; total runtime: {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
