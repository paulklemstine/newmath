#!/usr/bin/env python3
"""
Round 28 / Track 4:
Controlled synthetic LLM-weight lattice quantization benchmark.

Compares, at matched codebook-index bit budgets:
  1.0 bpw (24D): scalar 1-bit sign (fixed / block-gain) vs Leech shell-3
                 (r_Leech(3)=16,773,120, exact structured Golay-coordinate
                 nearest-neighbour decoder, verified against exhaustive NN).
  2.0 bpw:      scalar 2-bit Lloyd-Max vs 4D Hurwitz D4 shells vs 8D E8
                 shells n=0..5 (+ shell-6 truncations: naive lexicographic,
                 stratified balanced, W(D8)-orbit-complete; and full shells 0..5).

All claims are checked numerically.  ~/lean is never touched.
Output is printed to stdout; redirect to output_round28_llm_lattice_quant.txt.
"""
import numpy as np
import itertools, time, sys
from collections import Counter
from math import comb, log2, sqrt, pi
from scipy.linalg import hadamard
from numba import njit, prange

try:
    from scipy.special import roots_hermite
except Exception:
    roots_hermite = None

# ----------------------------------------------------------------------------
# 0. Deterministic seeds
# ----------------------------------------------------------------------------
SEED_DATA = 20261231
SEED_BAL = 2804
SEED_AXES = 424242
N_BLOCKS = 100000

# ----------------------------------------------------------------------------
# 1. Lattice constructions
# ----------------------------------------------------------------------------
def make_golay24():
    """Cyclic [23,12,7] Golay + parity extension -> extended binary Golay [24,12,8]."""
    g = 0xAE3  # x^11+x^9+x^7+x^6+x^5+x+1
    def poly_mod(x):
        dg = 11
        while x.bit_length() - 1 >= dg:
            x ^= g << (x.bit_length() - 1 - dg)
        return x
    C = []
    for m in range(1 << 12):
        x = m << 11
        C.append(x | poly_mod(x))
    out = []
    for c in C:
        p = bin(c).count('1') & 1
        out.append(c | (p << 23))
    return out


def _gegenbauer_coeffs(l, lam):
    """Coefficients (ascending powers) of standard Gegenbauer C_l^(lam)."""
    C0 = np.array([1.0])
    if l == 0:
        return C0
    C1 = np.array([0.0, 2.0 * lam])
    Cs = [C0, C1]
    for n in range(1, l):
        a = 2.0 * (n + lam) / (n + 1)
        b = (n + 2.0 * lam - 1.0) / (n + 1)
        Cn = np.zeros(n + 2)
        Cn[1:] += a * Cs[-1]
        Cn[:n] += -b * Cs[-2]
        Cs.append(Cn)
    return Cs[l]


def _eval_poly_asc(coeff, t):
    """Evaluate polynomial with ascending coefficients at array t (Horner)."""
    out = np.full(t.shape, coeff[-1], dtype=np.float64)
    for c in coeff[-2::-1]:
        out = out * t + c
    return out


def _eval_gegenbauer(t, l, lam):
    return _eval_poly_asc(_gegenbauer_coeffs(l, lam), np.asarray(t, dtype=np.float64))


def gen_E8(max_n=6):
    """E8 = {x in Z^8: sum even} U {x in (Z+1/2)^8: sum even}, shells |x|^2=2n."""
    shells = {n: [] for n in range(max_n + 1)}
    maxsq = 2 * max_n
    B = int(np.sqrt(maxsq))
    vals = list(range(-B, B + 1))

    def rec_int(i, rem, coords, ssum):
        if i == 8:
            if rem == 0 and ssum % 2 == 0:
                n = sum(c * c for c in coords) // 2
                if 0 <= n <= max_n:
                    shells[n].append(tuple(coords))
            return
        for v in vals:
            if v * v <= rem:
                coords.append(v)
                rec_int(i + 1, rem - v * v, coords, ssum + v)
                coords.pop()

    for sq in range(0, maxsq + 1, 2):
        rec_int(0, sq, [], 0)

    oddvals = [v for v in range(-2 * B - 1, 2 * B + 2) if v % 2 != 0]

    def rec_half(i, rem, coords, ssum):
        if i == 8:
            if rem == 0 and ssum % 4 == 0:
                n = sum(c * c for c in coords) // 8
                if 0 <= n <= max_n:
                    shells[n].append(tuple(c / 2.0 for c in coords))
            return
        for v in oddvals:
            if v * v <= rem:
                coords.append(v)
                rec_half(i + 1, rem - v * v, coords, ssum + v)
                coords.pop()

    for sq in range(0, 8 * max_n + 1, 8):
        rec_half(0, sq, [], 0)

    return {n: np.array(shells[n], dtype=np.float64) for n in shells}


def gen_D4star(max_n=5):
    """D4* = Z^4 U (Z+1/2)^4 (Hurwitz order lattice), shells |x|^2=n."""
    shells = {n: [] for n in range(max_n + 1)}
    B = int(np.sqrt(max_n)) + 1
    vals = list(range(-B, B + 1))
    for x in itertools.product(vals, repeat=4):
        n = sum(v * v for v in x)
        if 0 <= n <= max_n:
            shells[n].append(tuple(float(v) for v in x))
    odd = [v / 2.0 for v in range(-2 * B - 1, 2 * B + 2) if v % 2 != 0]
    for x in itertools.product(odd, repeat=4):
        n = sum(v * v for v in x)
        if abs(n - round(n)) < 1e-9 and 0 <= n <= max_n:
            shells[int(round(n))].append(tuple(x))
    return {n: np.array(shells[n], dtype=np.float64) for n in shells}


def make_lee_ch3_data():
    """Golay data + shell-3 integer vectors a (|a|^2=48), standard Leech model."""
    CW = make_golay24()
    bits = np.array([[(c >> i) & 1 for i in range(24)] for c in CW], dtype=np.int8)
    weights = bits.sum(1)
    S_mat = (2 * bits - 1).astype(np.int8)  # +1 if bit=1 else -1
    W12 = np.where(weights == 12)[0]
    W8 = np.where(weights == 8)[0]
    dodecs = np.array([np.where(bits[i])[0] for i in W12], dtype=np.int32)
    octads = np.array([np.where(bits[i])[0] for i in W8], dtype=np.int32)
    oct_comp = np.array([np.where(bits[i] == 0)[0] for i in W8], dtype=np.int32)

    # sign patterns
    base = np.arange(1 << 11, dtype=np.int64)
    S12 = 1 - 2 * ((base[:, None] >> np.arange(11)) & 1).astype(np.int8)
    last12 = np.prod(S12, axis=1, keepdims=True).astype(np.int8)  # even # minus
    signs12_even = np.concatenate([S12, last12], axis=1)
    base8 = np.arange(1 << 7, dtype=np.int64)
    S8 = 1 - 2 * ((base8[:, None] >> np.arange(7)) & 1).astype(np.int8)
    last8 = (-np.prod(S8, axis=1, keepdims=True)).astype(np.int8)  # odd # minus
    signs8_odd = np.concatenate([S8, last8], axis=1)

    E1_n = len(W12) * 2048
    E2_n = len(W8) * 4096
    O1_n = 4096 * comb(24, 3)
    O2_n = 4096 * 24
    total = E1_n + E2_n + O1_n + O2_n
    arr = np.empty((total, 24), dtype=np.int8)
    pos = 0
    # E1: a = +/-2 on a dodecad (even # minus)
    for ci in W12:
        S = np.where(bits[ci])[0]
        blk = np.zeros((2048, 24), dtype=np.int8)
        blk[:, S] = 2 * signs12_even
        arr[pos:pos + 2048] = blk
        pos += 2048
    # E2: a = +/-2 on an octad (odd # minus) + +/-4 at one outside coord
    for ci in W8:
        O = np.where(bits[ci])[0]
        Out = np.where(bits[ci] == 0)[0]
        blk = np.zeros((4096, 24), dtype=np.int8)
        blk[:, O] = np.tile(2 * signs8_odd, (32, 1))
        k = 0
        for j in Out:
            for sj in (-4, 4):
                blk[k * 128:(k + 1) * 128, j] = sj
                k += 1
        arr[pos:pos + 4096] = blk
        pos += 4096
    # O1: codeword S (class 3 mod 4), three positions |3|, rest |1|
    combos = np.array(list(itertools.combinations(range(24), 3)), dtype=np.int64)
    rows = np.arange(len(combos))[:, None]
    for ci in range(4096):
        s = S_mat[ci]
        base_v = -s
        blk = np.empty((len(combos), 24), dtype=np.int8)
        blk[:] = base_v
        sel = s[combos]
        blk[rows, combos] = 3 * sel
        arr[pos:pos + len(combos)] = blk
        pos += len(combos)
    # O2: codeword S, one coordinate |5|, rest |1|
    for ci in range(4096):
        s = S_mat[ci]
        base_v = -s
        blk = np.empty((24, 24), dtype=np.int8)
        blk[:] = base_v
        blk[np.arange(24), np.arange(24)] = -5 * s
        arr[pos:pos + 24] = blk
        pos += 24
    assert pos == total and total == 16773120
    return arr, S_mat, dodecs, octads, oct_comp, weights, bits


# ----------------------------------------------------------------------------
# 2. Exact nearest-neighbour decoders
# ----------------------------------------------------------------------------
@njit(parallel=True)
def decode_lee_ch3(X, S_mat, dodecs, octads, oct_comp):
    """Exact max-dot (nearest direction) decoder on Leech shell-3 (|a|^2=48).

    Uses the four exact coordinate types of the standard Golay-coordinate
    Leech construction; mathematically identical to exhaustive search over
    all 16,773,120 shell vectors.
    """
    N = X.shape[0]
    out = np.empty((N, 24), dtype=np.int8)
    bestdot = np.empty(N, dtype=np.float64)
    for qi in prange(N):
        x = X[qi]
        best = -1e30
        best_a = np.zeros(24, dtype=np.int8)

        # E1: dodecad +/-2, even # minus
        for di in range(dodecs.shape[0]):
            S = dodecs[di]
            sabs = 0.0; minabs = 1e30; neg = 0; imin = 0
            signs = np.empty(12, dtype=np.int8)
            for k in range(12):
                idx = S[k]; v = x[idx]
                av = abs(v); sabs += av
                if av < minabs:
                    minabs = av; imin = k
                if v < 0:
                    neg += 1; signs[k] = -1
                else:
                    signs[k] = 1
            if neg % 2 == 1:
                signs[imin] = -signs[imin]
                val = 2.0 * (sabs - 2.0 * minabs)
            else:
                val = 2.0 * sabs
            if val > best:
                best = val
                best_a[:] = 0
                for k in range(12):
                    best_a[S[k]] = 2 * signs[k]

        # E2: octad +/-2 odd # minus + one outside +/-4
        for oi in range(octads.shape[0]):
            O = octads[oi]; OC = oct_comp[oi]
            sabs = 0.0; minabs = 1e30; neg = 0; imin = 0
            signs = np.empty(8, dtype=np.int8)
            for k in range(8):
                idx = O[k]; v = x[idx]
                av = abs(v); sabs += av
                if av < minabs:
                    minabs = av; imin = k
                if v < 0:
                    neg += 1; signs[k] = -1
                else:
                    signs[k] = 1
            if neg % 2 == 0:
                signs[imin] = -signs[imin]
                val = 2.0 * (sabs - 2.0 * minabs)
            else:
                val = 2.0 * sabs
            jbest = OC[0]; absmax = abs(x[jbest])
            for k in range(1, 16):
                j = OC[k]; av = abs(x[j])
                if av > absmax:
                    absmax = av; jbest = j
            val += 4.0 * absmax
            if val > best:
                best = val
                best_a[:] = 0
                for k in range(8):
                    best_a[O[k]] = 2 * signs[k]
                best_a[jbest] = 4 if x[jbest] >= 0 else -4

        # O1 and O2 over all 4096 Golay codewords
        for ci in range(4096):
            sumv = 0.0
            top1 = -1e30; top2 = -1e30; top3 = -1e30
            i1 = 0; i2 = 0; i3 = 0
            minv = 1e30; imin = 0
            for j in range(24):
                v = S_mat[ci, j] * x[j]
                sumv += v
                if v > top1:
                    top3 = top2; i3 = i2
                    top2 = top1; i2 = i1
                    top1 = v; i1 = j
                elif v > top2:
                    top3 = top2; i3 = i2
                    top2 = v; i2 = j
                elif v > top3:
                    top3 = v; i3 = j
                if v < minv:
                    minv = v; imin = j
            # O1
            val1 = -sumv + 4.0 * (top1 + top2 + top3)
            if val1 > best:
                best = val1
                for j in range(24):
                    best_a[j] = -S_mat[ci, j]
                best_a[i1] = 3 * S_mat[ci, i1]
                best_a[i2] = 3 * S_mat[ci, i2]
                best_a[i3] = 3 * S_mat[ci, i3]
            # O2
            val2 = -sumv - 4.0 * minv
            if val2 > best:
                best = val2
                for j in range(24):
                    best_a[j] = -S_mat[ci, j]
                best_a[imin] = -5 * S_mat[ci, imin]
        out[qi] = best_a
        bestdot[qi] = best
    return out, bestdot


@njit(parallel=True)
def nn_codebook(X, C, cn2, scale):
    """Exact nearest neighbour (Euclidean) to scaled finite codebook scale*C."""
    N = X.shape[0]; M = C.shape[0]; d = X.shape[1]
    out = np.empty(N, dtype=np.int32)
    s2 = scale * scale
    for i in prange(N):
        best = 1e30; bi = 0
        for k in range(M):
            v = 0.0
            for j in range(d):
                v += X[i, j] * C[k, j]
            dist = s2 * cn2[k] - 2.0 * scale * v
            if dist < best:
                best = dist; bi = k
        out[i] = bi
    return out


# ----------------------------------------------------------------------------
# 3. Hadamard / Randomized Hadamard Transform (RHT)
# ----------------------------------------------------------------------------
def make_hadamards():
    H4 = hadamard(4).astype(np.float64)
    H8 = hadamard(8).astype(np.float64)
    p = 23
    def leg(a):
        a = a % p
        if a == 0:
            return 0
        return 1 if pow(a, (p - 1) // 2, p) == 1 else -1
    Q = np.array([[leg(i - j) for j in range(p)] for i in range(p)], dtype=np.float64)
    H24 = np.ones((24, 24), dtype=np.float64)
    H24[1:, 1:] = Q - np.eye(p)
    H4 /= 2.0
    H8 /= np.sqrt(8.0)
    H24 /= np.sqrt(24.0)
    for H in (H4, H8, H24):
        assert np.max(np.abs(H @ H.T - np.eye(H.shape[0]))) < 1e-12
    return {4: H4, 8: H8, 24: H24}


def rht_forward(W, signs, H):
    return (W * signs) @ H.T


def rht_inverse(Xh, signs, H):
    return (Xh @ H) * signs


# ----------------------------------------------------------------------------
# 4. Metrics / harmonic bias
# ----------------------------------------------------------------------------
def sqnr_cos(W, Wh):
    sig = np.sum(W * W)
    err = np.sum((W - Wh) ** 2)
    sqnr = 10.0 * np.log10(sig / err)
    nW = np.linalg.norm(W, axis=1)
    nH = np.linalg.norm(Wh, axis=1)
    denom = nW * nH
    cos = np.zeros(W.shape[0])
    nz = denom > 0
    cos[nz] = np.sum(W[nz] * Wh[nz], axis=1) / denom[nz]
    return sqnr, float(cos.mean()), float(np.sqrt(err / W.size))


def unit_rows(Y):
    n = np.linalg.norm(Y, axis=1)
    out = np.zeros_like(Y, dtype=np.float64)
    nz = n > 0
    out[nz] = Y[nz] / n[nz, None]
    return out, nz


def zonal_bias(Y, axes, l, lam):
    """Return (max_axes |mean C_l^(lam)(a.y)|, RMS over axes of means,
    normalized max = max_abs/RMS(C_l) pooled)."""
    coeff = _gegenbauer_coeffs(l, lam)
    means = []
    sq_vals = []
    for a in axes:
        t = Y @ a
        v = _eval_poly_asc(coeff, t)
        means.append(float(np.mean(v)))
        sq_vals.append(float(np.mean(v * v)))
    means = np.array(means)
    rms_val = np.sqrt(np.mean(sq_vals))
    maxabs = float(np.max(np.abs(means)))
    rms_axes = float(np.sqrt(np.mean(means ** 2)))
    return maxabs, rms_axes, (maxabs / rms_val if rms_val > 0 else 0.0), rms_val


def p8_e8_values(Y, roots):
    """Exact Round-27 W(E8)-invariant degree-8 harmonic on unit vectors:
       P8(v) = sum_{r in Phi(E8)} (r.v)^8 - 30 (v.v)^4  (with v.v=1)."""
    t = Y @ roots.T
    return (t ** 8).sum(axis=1) - 30.0


def random_axes(d, n_rand, seed):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n_rand, d))
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    # include coordinate axes as well (first few)
    eye = np.eye(d)
    return np.vstack([eye, A])


# ----------------------------------------------------------------------------
# 5. Main benchmark
# ----------------------------------------------------------------------------
def main():
    t_start = time.time()
    print("=" * 78)
    print("ROUND 28 TRACK 4: SYNTHETIC LLM-WEIGHT LATTICE QUANTIZATION BENCHMARK")
    print("=" * 78)
    print(f"N_BLOCKS = {N_BLOCKS}; seeds data={SEED_DATA}, balance={SEED_BAL}, axes={SEED_AXES}")

    # ------------------------------------------------------------------
    # A. Audit baseline lattice facts
    # ------------------------------------------------------------------
    print("\n[A] BASELINE LATTICE AUDIT")
    CW = make_golay24()
    bits = np.array([[(c >> i) & 1 for i in range(24)] for c in CW], dtype=np.int8)
    wc = Counter(bits.sum(1).tolist())
    print("  Golay [24,12,8] weight enumerator:", dict(sorted(wc.items())))
    assert wc == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}

    lee_arr, S_mat, dodecs, octads, oct_comp, _, _ = make_lee_ch3_data()
    norms2 = np.sum(lee_arr.astype(np.int32) ** 2, axis=1)
    print(f"  Leech shell-3 generated: {lee_arr.shape[0]} vectors; all |a|^2=48: "
          f"{bool(np.all(norms2 == 48))}")
    print("    type breakdown: E1(dodecad +/-2)=", 2576 * 2048,
          " E2(octad +/-2 + outside +/-4)=", 759 * 4096,
          " O1(three |3|)=", 4096 * comb(24, 3),
          " O2(one |5|)=", 4096 * 24)
    # theta coefficient check E4^3 - 720 Delta at q^3
    E4_3 = 6720  # r_E8(3)=240*sigma3(3)=240*28
    e4cube_q3 = 3 * E4_3 + 6 * 240 * 2160 + 240 ** 3
    tau3 = 252
    q3_theta = e4cube_q3 - 720 * tau3
    fill = lee_arr.shape[0] / (2 ** 24)
    print(f"  E4^3 q^3 coeff = {e4cube_q3}; -720*tau(3) = -{720*tau3} -> "
          f"theta_Leech(3) = {q3_theta}")
    print(f"  fill of 24-bit index: {lee_arr.shape[0]}/{2**24} = {fill:.10f} "
          f"({100*fill:.6f}%); unused = {2**24 - lee_arr.shape[0]} (1/4096 = {1/4096:.6f})")

    E = gen_E8(6)
    D = gen_D4star(5)
    def sigma3(n):
        return sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
    okE = all(len(E[n]) == (1 if n == 0 else 240 * sigma3(n)) for n in range(7))
    print("  E8 shells n=0..6:", [len(E[n]) for n in range(7)],
          "expected 240*sigma3(n):", okE)
    print(f"  E8 shell n=3 = {len(E[3])} = 240*sigma3(3) = 240*(1+27) = 6720; "
          f"log2(6720)={log2(6720):.4f} bits -> {log2(6720)/8:.4f} bpw (not 2.0)")
    def sigma1_odd(n):
        return sum(d for d in range(1, n + 1) if n % d == 0 and d % 2 == 1)
    okD = all(len(D[n]) == (1 if n == 0 else 24 * sigma1_odd(n)) for n in range(6))
    print("  D4* (Hurwitz) shells n=0..5:", [len(D[n]) for n in range(6)],
          "expected 24*sigma1_odd(n):", okD)

    # design audit: Gegenbauer moments on full shells
    print("\n  Spherical design checks (mean Gegenbauer C_l^(d/2-1) over shell):")
    # E8 shells
    lam8 = 3.0
    rootsE = E[1].astype(np.float64)
    for n in [1, 2, 3, 6]:
        U = E[n] / np.linalg.norm(E[n], axis=1, keepdims=True)
        vals = []
        for l in [2, 4, 6, 8]:
            t = U @ np.array([1.0, 0, 0, 0, 0, 0, 0, 0])  # zonal axis e1
            vals.append(float(np.mean(_eval_gegenbauer(t, l, lam8))))
        print(f"    E8 shell n={n}: mean C_l(e1) for l=2,4,6,8 = "
              f"{['%.3e' % v for v in vals]}")
    # D4* shells
    lam4 = 1.0
    for n in [1, 2, 5]:
        U = D[n] / np.linalg.norm(D[n], axis=1, keepdims=True)
        vals = []
        for l in [2, 4, 6]:
            t = U[:, 0]
            vals.append(float(np.mean(_eval_gegenbauer(t, l, lam4))))
        print(f"    D4* shell n={n}: mean C_l(e1) for l=2,4,6 = "
              f"{['%.3e' % v for v in vals]}")

    # Leech shell-3 full-shell Gegenbauer moments (streamed, float32 dots)
    scale_a = 1.0 / np.sqrt(48.0)
    axes_design = np.array([[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                            [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]], dtype=np.float64)
    rng_d = np.random.default_rng(123)
    v1 = rng_d.normal(size=24); v1 /= np.linalg.norm(v1)
    axes_design = np.vstack([axes_design, v1[None, :]])
    ls_design = [2, 4, 6, 8, 10, 12]
    lam24 = 11.0
    coeffs_design = {l: _gegenbauer_coeffs(l, lam24) for l in ls_design}
    sums_design = {l: np.zeros(3) for l in ls_design}
    n_chunks = 0
    for cs in range(0, lee_arr.shape[0], 150000):
        ce = min(lee_arr.shape[0], cs + 150000)
        chunk = lee_arr[cs:ce].astype(np.float64) * scale_a
        T = chunk @ axes_design.T           # (chunk, 3)
        n_chunks += ce - cs
        for l in ls_design:
            v = _eval_poly_asc(coeffs_design[l], T)
            sums_design[l] += v.sum(axis=0)
    n_chunks = lee_arr.shape[0]
    print("  Leech shell-3 full-shell Gegenbauer means along 3 axes (design strength 11):")
    for l in ls_design:
        m = sums_design[l] / n_chunks
        print(f"    l={l:2d}: max|mean C_l| = {np.max(np.abs(m)):.3e} "
              f"(means {['%.2e' % x for x in m]})")

    # E8 shell values of Round-27 P8 and W(E8) orbit check
    print("\n  E8 Round-27 P8(v)=sum_roots(r.v)^8 - 30||v||^8 on unit shells:")
    for n in range(1, 7):
        U = E[n] / np.linalg.norm(E[n], axis=1, keepdims=True)
        p = p8_e8_values(U, rootsE)
        print(f"    shell n={n}: P8 values min={p.min():.6f}, max={p.max():.6f}, "
              f"mean={p.mean():.6f}, #distinct(8dp)={len(np.unique(np.round(p,8)))}")

    # W(E8) orbit decomposition on shells 1..6 (quick BFS)
    simple = np.array([
        [0.5, -0.5, -0.5, -0.5, -0.5, -0.5, -0.5, 0.5],
        [1, 1, 0, 0, 0, 0, 0, 0], [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0], [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0], [0, 0, 0, 0, -1, 1, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 0]], dtype=np.float64)
    from collections import deque
    orbit_sizes = {}
    for n in range(1, 7):
        V2 = np.round(E[n] * 2).astype(int)
        key = {tuple(v): i for i, v in enumerate(V2)}
        seen = np.zeros(len(V2), bool)
        orbs = []
        for i in range(len(V2)):
            if seen[i]:
                continue
            q = deque([i]); seen[i] = True; cnt = 0
            while q:
                u = q.popleft(); cnt += 1
                vu = V2[u] / 2.0
                for a in simple:
                    w = vu - (vu @ a) * a
                    j = key[tuple(np.round(w * 2).astype(int))]
                    if not seen[j]:
                        seen[j] = True; q.append(j)
            orbs.append(cnt)
        orbit_sizes[n] = sorted(orbs, reverse=True)
    print("  W(E8) orbit sizes on shells n=1..6:", orbit_sizes)
    print("  NOTE: shell n=6 is a SINGLE W(E8) orbit (60480), so no proper")
    print("        W(E8)-invariant 8655-vector shell-6 truncation exists.")

    # directive polynomial audit
    print("\n  Audit of directive C8^(3) polynomial: 1/2(3003 t^8-5460 t^6+3150 t^4-588 t^2+21)")
    ydir = np.array([3003, -5460, 3150, -588, 21, 0, 0, 0, 0], dtype=float) * 0.5
    tgrid = np.linspace(-1, 1, 20001)
    wgt = (1 - tgrid ** 2) ** 2.5
    integ = np.trapezoid(_eval_poly_asc(ydir, tgrid) * wgt, tgrid)
    print(f"    integral against d=8 weight (1-t^2)^(5/2): {integ:.6e} (nonzero -> not harmonic)")
    print("    Standard Gegenbauer C_8^(3) coeffs (ascending):",
          np.round(_gegenbauer_coeffs(8, 3), 3).tolist())
    print("    We use Round-27 exact P8 and standard Gegenbauer zonal harmonics.")

    # ------------------------------------------------------------------
    # B. Setup / RHT
    # ------------------------------------------------------------------
    print("\n[B] RHT SETUP AND CODEBOOK BIT ACCOUNTING")
    Hs = make_hadamards()
    rng = np.random.default_rng(SEED_DATA)
    # data dictionaries
    data = {}
    for d in (4, 8, 24):
        W = rng.normal(size=(N_BLOCKS, d))
        signs = (rng.integers(0, 2, size=(N_BLOCKS, d)) * 2 - 1).astype(np.float64)
        H = Hs[d]
        X = rht_forward(W, signs, H)
        W_back = rht_inverse(X, signs, H)
        assert np.max(np.abs(W_back - W)) < 1e-10
        # check orthogonality preserves norm distribution
        data[d] = (W, signs, H, X)
        print(f"  d={d:2d}: RHT inverse roundtrip max err {np.max(np.abs(W_back-W)):.2e}; "
              f"mean||w||^2={np.mean(np.sum(W*W,1)):.4f}, mean||x||^2={np.mean(np.sum(X*X,1)):.4f}")
    print("  Bit budgets (per block):")
    print("    1.0 bpw: scalar sign = 24 bits/24D; Leech shell3 = 24-bit index")
    print("             (16,773,120 used / 16,777,216 possible), 1.000 bpw shape.")
    print("             Gain-shape variants allow continuous optimal block gain for BOTH")
    print("             scalar and Leech (not bit-counted); strict fixed scalar sign also shown.")
    print("    2.0 bpw: scalar Lloyd-Max = 2 bits/dim; D4 = 8 bits/4D (256 points);")
    print("             E8 = 16 bits/8D (65536 slots; 56881/64497 used codewords padded).")

    # axes for bias
    axes4 = random_axes(4, 12, SEED_AXES + 4)
    axes8 = random_axes(8, 16, SEED_AXES + 8)
    axes24 = random_axes(24, 16, SEED_AXES + 24)

    # ------------------------------------------------------------------
    # C. 1.0 bpw benchmark
    # ------------------------------------------------------------------
    print("\n[C] 1.0 bpw BENCHMARK (d=24, N=100000)")
    W24, s24, H24, X24 = data[24]
    X24f = X24.astype(np.float32)
    res24 = {}

    def finish24(name, Xh, quant_ms):
        Wh = rht_inverse(Xh, s24, H24)
        sqnr, cos, rmse = sqnr_cos(W24, Wh)
        Yt, _ = unit_rows(Xh)
        Yo, _ = unit_rows(Wh)
        b4t = zonal_bias(Yt, axes24, 4, 11.0)
        b8t = zonal_bias(Yt, axes24, 8, 11.0)
        b4o = zonal_bias(Yo, axes24, 4, 11.0)
        b8o = zonal_bias(Yo, axes24, 8, 11.0)
        res24[name] = dict(sqnr=sqnr, cos=cos, rmse=rmse, ms=quant_ms,
                           b4t=b4t, b8t=b8t, b4o=b4o, b8o=b8o)
        print(f"  {name:26s} SQNR={sqnr:7.3f} dB  cos={cos:.5f}  "
              f"latency={quant_ms*1000.0/N_BLOCKS:8.3f} us/blk "
              f"({quant_ms:8.2f} ms/100k)")
        print(f"      zonal d=24 trans: C4 max|mean|/RMS={b4t[2]:.3e}, "
              f"C8 max|mean|/RMS={b8t[2]:.3e}; "
              f"orig: C4={b4o[2]:.3e}, C8={b8o[2]:.3e}")

    t0 = time.perf_counter()
    sg = np.sign(X24)
    Xh = np.sqrt(2.0 / np.pi) * sg
    ms = (time.perf_counter() - t0) * 1000
    finish24("Scalar1_fixed", Xh, ms)

    t0 = time.perf_counter()
    sg = np.sign(X24)
    c = np.mean(np.abs(X24), axis=1)
    Xh = c[:, None] * sg
    ms = (time.perf_counter() - t0) * 1000
    finish24("Scalar1_blk_gain_opt", Xh, ms)

    t0 = time.perf_counter()
    sg = np.sign(X24)
    c = np.linalg.norm(X24, axis=1) / np.sqrt(24.0)
    Xh = c[:, None] * sg
    ms = (time.perf_counter() - t0) * 1000
    finish24("Scalar1_blk_gain_norm", Xh, ms)

    # warm up numba
    _ = decode_lee_ch3(X24f[:8], S_mat, dodecs, octads, oct_comp)
    t0 = time.perf_counter()
    A_lee, Ddot = decode_lee_ch3(X24f, S_mat, dodecs, octads, oct_comp)
    ms = (time.perf_counter() - t0) * 1000
    A_f = A_lee.astype(np.float64)
    # optimal projection gain: xhat = (x.a / 48) a = (Ddot/48) a
    Xh = (Ddot / 48.0)[:, None] * A_f
    finish24("Leech_shell3_gain_opt", Xh, ms)
    t0 = time.perf_counter()
    c = np.linalg.norm(X24, axis=1) / np.sqrt(48.0)
    Xh_norm = c[:, None] * A_f
    ms_norm = (time.perf_counter() - t0) * 1000 + ms
    finish24("Leech_shell3_gain_norm", Xh_norm, ms_norm)
    # sanity: decoder output norms and nearest dot check
    print(f"  Leech decoder checks: all |a|^2=48: "
          f"{bool(np.all(np.sum(A_lee.astype(np.int32)**2, axis=1) == 48))}; "
          f"mean max dot (unit sphere)={np.mean(Ddot)/np.sqrt(48):.5f}; "
          f"mean cosine(shape)={np.mean(Ddot/(np.linalg.norm(X24,axis=1)*np.sqrt(48))):.5f}")
    # Explicit verification of structured decoder vs exhaustive NN over all 16.7M vectors
    t0 = time.time()
    Xtest = X24f[:20]
    bestv = np.full(20, -1e30, dtype=np.float32)
    besti = np.zeros(20, dtype=np.int64)
    for cs in range(0, lee_arr.shape[0], 500000):
        ce = min(lee_arr.shape[0], cs + 500000)
        Yc = lee_arr[cs:ce].astype(np.float32) / np.sqrt(48.0)
        sc = Xtest @ Yc.T
        v = sc.max(axis=1); ii = sc.argmax(axis=1)
        m = v > bestv
        bestv[m] = v[m]; besti[m] = ii[m] + cs
    Dtest = Ddot[:20] / np.sqrt(48.0)
    max_dot_diff = float(np.max(np.abs(bestv - Dtest)))
    same_vec = int(np.sum([np.array_equal(A_lee[i], lee_arr[besti[i]]) for i in range(20)]))
    print(f"  Exhaustive-NN check on 20 random blocks: max |dot_analytic - dot_bruteforce| = "
          f"{max_dot_diff:.2e}; identical maximizing vector in {same_vec}/20 cases")

    # ------------------------------------------------------------------
    # D. 2.0 bpw codebooks and benchmark
    # ------------------------------------------------------------------
    print("\n[D] 2.0 bpw CODEBOOKS AND BENCHMARK")

    # scalar 2-bit Lloyd-Max levels for N(0,1) (standard optimal values)
    levels2 = np.array([-1.5104176082, -0.4527800399, 0.4527800399, 1.5104176082])
    print("  Scalar 2-bit Lloyd-Max levels:", levels2.tolist())

    # ---- D4* codebooks ----
    D04 = np.concatenate([D[n] for n in range(5)], axis=0)
    D5 = D[5]
    absD = np.sort(np.abs(D5), axis=1)
    _, invD, cntD = np.unique(np.round(absD, 3), axis=0, return_inverse=True, return_counts=True)
    orderD = sorted(range(len(D5)), key=lambda i: tuple(D5[i]))
    naiveD = D5[orderD[:87]]
    rngb = np.random.default_rng(SEED_BAL)
    rawD = cntD * 87.0 / cntD.sum()
    numD = np.floor(rawD).astype(int)
    for i in np.argsort(-(rawD - numD))[:87 - numD.sum()]:
        numD[i] += 1
    balD = D5[np.concatenate([rngb.choice(np.where(invD == g)[0], size=numD[g], replace=False)
                              for g in range(len(cntD))])]
    print(f"  D4* shell5 pattern groups {cntD.tolist()}; naive counts "
          f"{np.bincount(invD[orderD[:87]], minlength=len(cntD)).tolist()}; "
          f"balanced counts {numD.tolist()}")
    d4_codebooks = [
        ("D4_naive_lex", np.concatenate([D04, naiveD], axis=0)),
        ("D4_balanced_strat", np.concatenate([D04, balD], axis=0)),
        ("D4_full04", D04),
    ]

    # ---- E8 codebooks ----
    C05 = np.concatenate([E[n] for n in range(6)], axis=0)
    E6 = E[6]
    absE = np.sort(np.abs(E6), axis=1)
    uniqE, invE, cntE = np.unique(np.round(absE, 3), axis=0,
                                  return_inverse=True, return_counts=True)
    orderE = sorted(range(len(E6)), key=lambda i: tuple(E6[i]))
    naiveE = E6[orderE[:8655]]
    rngb = np.random.default_rng(SEED_BAL)
    rawE = cntE * 8655.0 / cntE.sum()
    numE = np.floor(rawE).astype(int)
    for i in np.argsort(-(rawE - numE))[:8655 - numE.sum()]:
        numE[i] += 1
    balE = E6[np.concatenate([rngb.choice(np.where(invE == g)[0], size=numE[g], replace=False)
                              for g in range(len(cntE))])]
    # W(D8) orbit-complete subset: shell6 W(D8) orbits = abs-value patterns
    # sizes [448,4480,26880,21504,7168]; best subset <=8655 is 448+7168=7616.
    gs_wd8 = [g for g in range(len(cntE)) if cntE[g] in (448, 7168)]
    wd8E = E6[np.concatenate([np.where(invE == g)[0] for g in gs_wd8])]
    print(f"  E8 shell6 pattern counts {cntE.tolist()}; naive counts "
          f"{np.bincount(invE[orderE[:8655]], minlength=len(cntE)).tolist()}; "
          f"balanced counts {numE.tolist()}; W(D8)-orbit subset size {len(wd8E)}")
    e8_codebooks = [
        ("E8_naive_lex", np.concatenate([C05, naiveE], axis=0)),
        ("E8_balanced_strat", np.concatenate([C05, balE], axis=0)),
        ("E8_wd8_orbit", np.concatenate([C05, wd8E], axis=0)),
        ("E8_full05", C05),
    ]
    for nm, C in d4_codebooks + e8_codebooks:
        print(f"    codebook {nm:20s}: {C.shape[0]} points")

    # scale optimization on separate validation Gaussian sample
    rngv = np.random.default_rng(SEED_DATA + 999)
    Xv4 = rngv.normal(size=(1000, 4)).astype(np.float32)
    Xv8 = rngv.normal(size=(1000, 8)).astype(np.float32)
    scales = {}
    def optimize_scale(C, Xv):
        C32 = C.astype(np.float32)
        cn2 = np.sum(C32 * C32, axis=1).astype(np.float32)
        best = (1.0, 1e30)
        for s in np.linspace(0.70, 1.30, 25):
            idx = nn_codebook(Xv, C32, cn2, float(s))
            err = np.mean((Xv - np.float32(s) * C32[idx]) ** 2)
            if err < best[1]:
                best = (float(s), float(err))
        return best[0]
    for nm, C in d4_codebooks:
        scales[nm] = optimize_scale(C, Xv4)
    for nm, C in e8_codebooks:
        scales[nm] = optimize_scale(C, Xv8)
    print("  Global scale optimization (validation Gaussian, grid 0.70..1.30):")
    for nm in scales:
        print(f"    {nm:20s}: s_opt={scales[nm]:.4f}")

    # quantize 100k blocks
    res2 = {}

    # scalar 2-bit for d=4 and d=8
    for d in (4, 8):
        W, signs, H, X = data[d]
        # nearest level
        t0 = time.perf_counter()
        idx = np.abs(X[:, :, None] - levels2[None, None, :]).argmin(axis=2)
        Xh = levels2[idx]
        ms_scalar2 = (time.perf_counter() - t0) * 1000
        Wh = rht_inverse(Xh, signs, H)
        sqnr, cos, rmse = sqnr_cos(W, Wh)
        Yt, _ = unit_rows(Xh); Yo, _ = unit_rows(Wh)
        if d == 4:
            bz_t = zonal_bias(Yt, axes4, 4, 1.0)
            bz_o = zonal_bias(Yo, axes4, 4, 1.0)
            bP_t = bP_o = (0.0, 0.0, 0.0, 0.0)
        else:
            bz_t = zonal_bias(Yt, axes8, 8, 3.0)
            bz_o = zonal_bias(Yo, axes8, 8, 3.0)
            pt = p8_e8_values(Yt, rootsE)
            po = p8_e8_values(Yo, rootsE)
            bP_t = (abs(pt.mean()), 0.0, abs(pt.mean()) / np.sqrt(np.mean(pt * pt)),
                    float(np.sqrt(np.mean(pt * pt))))
            bP_o = (abs(po.mean()), 0.0, abs(po.mean()) / np.sqrt(np.mean(po * po)),
                    float(np.sqrt(np.mean(po * po))))
            # degree4 zonal too
            b4t = zonal_bias(Yt, axes8, 4, 3.0)
            b4o = zonal_bias(Yo, axes8, 4, 3.0)
        res2[f"Scalar2_d{d}"] = dict(sqnr=sqnr, cos=cos, rmse=rmse, ms=ms_scalar2,
                                    bz_t=bz_t, bz_o=bz_o, bP_t=bP_t, bP_o=bP_o,
                                    b4t=(b4t if d == 8 else None), b4o=(b4o if d == 8 else None),
                                    npts=4 ** d)
        print(f"  Scalar2_d{d}             SQNR={sqnr:7.3f} dB cos={cos:.5f} "
              f"lat={ms_scalar2*1000.0/N_BLOCKS:7.3f} us/blk "
              f"bias_zonal trans max|mean|/RMS={bz_t[2]:.3e} orig={bz_o[2]:.3e}")

    # D4 codebooks
    W4, s4, H4, X4 = data[4]
    X4f = X4.astype(np.float32)
    for nm, C in d4_codebooks:
        s = scales[nm]
        C32 = C.astype(np.float32)
        cn2 = np.sum(C32 * C32, axis=1).astype(np.float32)
        _ = nn_codebook(X4f[:8], C32, cn2, s)
        t0 = time.perf_counter()
        idx = nn_codebook(X4f, C32, cn2, s)
        ms = (time.perf_counter() - t0) * 1000
        Xh = (s * C[idx]).astype(np.float64)
        Wh = rht_inverse(Xh, s4, H4)
        sqnr, cos, rmse = sqnr_cos(W4, Wh)
        Yt, _ = unit_rows(Xh); Yo, _ = unit_rows(Wh)
        bz_t = zonal_bias(Yt, axes4, 4, 1.0)
        bz_o = zonal_bias(Yo, axes4, 4, 1.0)
        res2[nm] = dict(sqnr=sqnr, cos=cos, rmse=rmse, ms=ms,
                        bz_t=bz_t, bz_o=bz_o, npts=len(C), scale=s)
        print(f"  {nm:20s} SQNR={sqnr:7.3f} dB cos={cos:.5f} "
              f"lat={ms*1000.0/N_BLOCKS:7.3f} us/blk zonal C4 trans={bz_t[2]:.3e} "
              f"orig={bz_o[2]:.3e} (n={len(C)}, s={s:.3f})")

    # E8 codebooks
    W8, s8, H8, X8 = data[8]
    X8f = X8.astype(np.float32)
    for nm, C in e8_codebooks:
        s = scales[nm]
        C32 = C.astype(np.float32)
        cn2 = np.sum(C32 * C32, axis=1).astype(np.float32)
        _ = nn_codebook(X8f[:8], C32, cn2, s)
        t0 = time.perf_counter()
        idx = nn_codebook(X8f, C32, cn2, s)
        ms = (time.perf_counter() - t0) * 1000
        Xh = (s * C[idx]).astype(np.float64)
        Wh = rht_inverse(Xh, s8, H8)
        sqnr, cos, rmse = sqnr_cos(W8, Wh)
        Yt, nzt = unit_rows(Xh); Yo, nzo = unit_rows(Wh)
        pt = p8_e8_values(Yt, rootsE)
        po = p8_e8_values(Yo, rootsE)
        bP_t = (abs(float(pt.mean())), 0.0,
                abs(float(pt.mean())) / float(np.sqrt(np.mean(pt * pt))),
                float(np.sqrt(np.mean(pt * pt))))
        bP_o = (abs(float(po.mean())), 0.0,
                abs(float(po.mean())) / float(np.sqrt(np.mean(po * po))),
                float(np.sqrt(np.mean(po * po))))
        bz8_t = zonal_bias(Yt, axes8, 8, 3.0)
        bz8_o = zonal_bias(Yo, axes8, 8, 3.0)
        b4_t = zonal_bias(Yt, axes8, 4, 3.0)
        b4_o = zonal_bias(Yo, axes8, 4, 3.0)
        res2[nm] = dict(sqnr=sqnr, cos=cos, rmse=rmse, ms=ms,
                        bP_t=bP_t, bP_o=bP_o, bz8_t=bz8_t, bz8_o=bz8_o,
                        b4_t=b4_t, b4_o=b4_o, npts=len(C), scale=s,
                        zero_zero=int((~nzt).sum()),
                        pt_vals=pt.copy(), po_vals=po.copy())
        print(f"  {nm:20s} SQNR={sqnr:7.3f} dB cos={cos:.5f} "
              f"lat={ms*1000.0/N_BLOCKS:7.3f} us/blk (n={len(C)}, s={s:.3f}, zero_out={int((~nzt).sum())})")
        print(f"      P8_E8 trans mean={pt.mean():+.5f} |mean|/RMS={bP_t[2]:.4f}; "
              f"orig mean={po.mean():+.5f} |mean|/RMS={bP_o[2]:.4f}")
        print(f"      zonal C8 trans max|mean|/RMS={bz8_t[2]:.3e} orig={bz8_o[2]:.3e}; "
              f"C4 trans={b4_t[2]:.3e} orig={b4_o[2]:.3e}")

    # ------------------------------------------------------------------
    # E. Falsification criteria audit
    # ------------------------------------------------------------------
    print("\n[E] FALSIFICATION CRITERIA")
    gain_opt = res24["Leech_shell3_gain_opt"]["sqnr"] - res24["Scalar1_blk_gain_opt"]["sqnr"]
    gain_norm = res24["Leech_shell3_gain_norm"]["sqnr"] - res24["Scalar1_blk_gain_norm"]["sqnr"]
    gain_fixed = res24["Leech_shell3_gain_opt"]["sqnr"] - res24["Scalar1_fixed"]["sqnr"]
    print(f"  1) Leech shell3 vs scalar 1-bit SQNR gain:")
    print(f"     gain-shape opt projection: {gain_opt:+.3f} dB "
          f"({'PASS >= +1.5' if gain_opt >= 1.5 else 'FAIL < +1.5'})")
    print(f"     gain-shape norm-preserving: {gain_norm:+.3f} dB "
          f"({'PASS >= +1.5' if gain_norm >= 1.5 else 'FAIL < +1.5'})")
    print(f"     vs strict fixed scalar:     {gain_fixed:+.3f} dB")

    naive = res2["E8_naive_lex"]
    bal = res2["E8_balanced_strat"]
    wd8 = res2["E8_wd8_orbit"]
    full = res2["E8_full05"]
    red_P8_t = 100.0 * (naive["bP_t"][0] - bal["bP_t"][0]) / naive["bP_t"][0]
    red_P8_o = 100.0 * (naive["bP_o"][0] - bal["bP_o"][0]) / naive["bP_o"][0]
    print("  2) E8 Weyl-balanced vs naive lexicographic shell-6 truncation:")
    print(f"     |E[P8_E8]| trans: naive={naive['bP_t'][0]:.6f}, balanced={bal['bP_t'][0]:.6f}, "
          f"reduction={red_P8_t:+.2f}%")
    print(f"     |E[P8_E8]| orig : naive={naive['bP_o'][0]:.6f}, balanced={bal['bP_o'][0]:.6f}, "
          f"reduction={red_P8_o:+.2f}%")
    dtr = naive['pt_vals'] - bal['pt_vals']
    se_tr = float(np.std(dtr, ddof=1) / np.sqrt(len(dtr)))
    print(f"     paired trans diff (naive-balanced) = {np.mean(dtr):+.6f} +/- {se_tr:.6f} "
          f"(z={np.mean(dtr)/se_tr if se_tr>0 else 0:+.2f})")
    dor = naive['po_vals'] - bal['po_vals']
    se_or = float(np.std(dor, ddof=1) / np.sqrt(len(dor)))
    print(f"     paired orig  diff (naive-balanced) = {np.mean(dor):+.6f} +/- {se_or:.6f} "
          f"(z={np.mean(dor)/se_or if se_or>0 else 0:+.2f})")
    print(f"     statistical noise floor (N=1e5): normalized zonal max over ~24 axes ~ "
          f"{2.7/np.sqrt(N_BLOCKS):.4f}; P8_E8 normalized SE ~ {naive['bP_t'][3]/np.sqrt(N_BLOCKS)/naive['bP_t'][3]:.4f}")
    print(f"     W(D8)-orbit variant |E[P8_E8]| trans={wd8['bP_t'][0]:.6f}; "
          f"full05={full['bP_t'][0]:.6f}")
    print(f"     zonal C8 (generic, trans) max|mean|/RMS: naive={naive['bz8_t'][2]:.4f}, "
          f"balanced={bal['bz8_t'][2]:.4f}, wd8={wd8['bz8_t'][2]:.4f}, full05={full['bz8_t'][2]:.4f}")
    print(f"     D4 zonal C4 (generic, trans) naive={res2['D4_naive_lex']['bz_t'][2]:.4f}, "
          f"balanced={res2['D4_balanced_strat']['bz_t'][2]:.4f}, "
          f"full04={res2['D4_full04']['bz_t'][2]:.4f}")
    print("     Structural note: P8_E8 is W(E8)-invariant and constant on each E8 shell")
    print("     (shell6 value -1/6), and W(E8) is transitive on shell6; therefore any")
    print("     subset of shell6 has identical P8 per vector. Balancing can only alter")
    print("     shell-selection probabilities, not per-vector P8. Generic zonal harmonics")
    print("     (e.g. C4/C8 about axes) do see the lexicographic anisotropy.")

    print("\n[F] SUMMARY TABLE (all figures rounded)")
    print("  1.0 bpw d=24:")
    for nm in ["Scalar1_fixed", "Scalar1_blk_gain_opt", "Scalar1_blk_gain_norm",
               "Leech_shell3_gain_opt", "Leech_shell3_gain_norm"]:
        r = res24[nm]
        print(f"    {nm:24s} SQNR={r['sqnr']:6.2f} cos={r['cos']:.4f} "
              f"lat={r['ms']*1000.0/N_BLOCKS:8.3f}us")
    print("  2.0 bpw:")
    for nm in ["Scalar2_d4", "D4_naive_lex", "D4_balanced_strat", "D4_full04",
               "Scalar2_d8", "E8_naive_lex", "E8_balanced_strat",
               "E8_wd8_orbit", "E8_full05"]:
        r = res2[nm]
        print(f"    {nm:24s} SQNR={r['sqnr']:6.2f} cos={r['cos']:.4f}"
              + (f" lat={r['ms']*1000.0/N_BLOCKS:8.3f}us" if 'ms' in r else ""))
    print(f"\nTotal runtime: {time.time()-t_start:.1f} s")


if __name__ == "__main__":
    main()
