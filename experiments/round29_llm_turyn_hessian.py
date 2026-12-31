#!/usr/bin/env python3
"""
Round 29 / Track 4 (Application 2, Phase 2):
  H4A: bit-exact uint24 Leech shell-3 codec (Turyn/Golay coset decomposition)
  H4B: Hessian-weighted quantization, pure shell-3 vs hybrid shell-2+3

All statements are checked numerically and printed to stdout.  Redirect to
experiments/output_round29_llm_turyn_hessian.txt.

Conventions
-----------
* Standard Conway-Sloane integer coordinates a of the Leech lattice:
  Lambda = a/sqrt(8).  Shell n has ||a||^2 = 16 n.  Thus shell 3 is
  ||a||^2 = 48 (16,773,120 vectors) and shell 2 is ||a||^2 = 32
  (196,560 vectors).
* The shell-3 enumeration follows the four Golay-coordinate classes used in
  Round 28 Application 2 (see ERRATA.md for the corrected Turyn /
  Lepowsky-Meurman polarization):
    A: one +-4, eight +-2 on a Golay octad, 15 zeros          3,108,864
    B: twelve +-2 on a Golay dodecad, 12 zeros               5,275,648
    C: one +-5 and 23 +-1, sign pattern a Golay codeword        98,304
    D: three +-3 and 21 +-1, sign pattern = Golay * weight-3    8,290,304
  Total 16,773,120.
* The codec is a deterministic rank/unrank over these four classes.  It uses
  only the 4096-word Golay code and small combinatorial tables (< 100 KB), no
  16.77M-entry codebook.
* Weight blocks are transformed by a normalized Hadamard H_d after random
  Rademacher signs s (RHT): x = (w * s) @ H^T, inverse w = (x @ H) * s.
"""

import itertools
import math
import os
import sys
import time
from collections import Counter

import numpy as np
from numba import njit, prange

try:
    import numba
    NUMBA_VERSION = numba.__version__
except Exception:  # pragma: no cover
    numba = None
    NUMBA_VERSION = "unavailable"

# ---------------------------------------------------------------------------
# Deterministic constants / seeds
# ---------------------------------------------------------------------------
SEED_DATA = 20261231
SEED_BAL = 2804
SEED_CODEC = 2904
G_POLY = 0xAE3  # cyclic [23,12,7] Golay generator x^11+x^9+x^7+x^6+x^5+x+1

# Golay-coordinate shell-3 class sizes (exact)
N_A = 759 * 16 * 2 * 128      # 3,108,864   (4, 2^8 on octad)
N_B = 2576 * 2048            # 5,275,648   (2^12 on dodecad)
N_C = 4096 * 24               #    98,304   (5, 1^23)
N_D = 4096 * 2024             # 8,290,304   (3^3, 1^21)
OFF_A = 0
OFF_B = N_A
OFF_C = N_A + N_B
OFF_D = N_A + N_B + N_C
N_SHELL3 = OFF_D + N_D
assert N_SHELL3 == 16773120

# Shell-2 class sizes
N2_A = 276 * 4                # 1,104    (4^2)
N2_B = 759 * 128              # 97,152   (2^8 on octad, even # minus)
N2_C = 4096 * 24              # 98,304   (3, 1^23 with sign flip)
N_SHELL2 = N2_A + N2_B + N2_C
assert N_SHELL2 == 196560

N_MAIN = 20000                # blocks for the unweighted (Q=I) benchmark
N_WEIGHTED = 1024             # blocks for exact Hessian-weighted Leech scans
LEECH_SCAN_BATCH = 128
LEECH_SCAN_CHUNK = 1 << 20    # codewords per BLAS chunk
D = 24


def log(*args):
    print(*args, flush=True)


# ---------------------------------------------------------------------------
# 1. Golay code and codec tables
# ---------------------------------------------------------------------------
def golay_words():
    """Extended binary Golay [24,12,8]: cyclic 0xAE3 plus overall parity."""
    g = G_POLY
    words = np.zeros(4096, dtype=np.uint32)
    for m in range(4096):
        x = m << 11
        y = x
        while y.bit_length() - 1 >= 11:
            y ^= g << (y.bit_length() - 1 - 11)
        c = x | y
        c |= ((c.bit_count() & 1) << 23)
        words[m] = c
    return words


def build_codec_tables():
    words = golay_words()
    assert len(set(int(v) for v in words)) == 4096
    octad_m = np.array([m for m in range(4096) if int(words[m]).bit_count() == 8],
                        dtype=np.int32)
    dodecad_m = np.array([m for m in range(4096) if int(words[m]).bit_count() == 12],
                          dtype=np.int32)
    msg_to_oct = np.full(4096, -1, dtype=np.int16)
    msg_to_dod = np.full(4096, -1, dtype=np.int16)
    for r, m in enumerate(octad_m):
        msg_to_oct[m] = r
    for r, m in enumerate(dodecad_m):
        msg_to_dod[m] = r
    triples = np.array(list(itertools.combinations(range(24), 3)), dtype=np.int16)
    triple_rank = np.full(24 * 24 * 24, -1, dtype=np.int16)
    for r, (a, b, c) in enumerate(triples):
        triple_rank[(int(a) * 24 + int(b)) * 24 + int(c)] = r
    return dict(words=words, octad_m=octad_m, dodecad_m=dodecad_m,
                msg_to_oct=msg_to_oct, msg_to_dod=msg_to_dod,
                triples=triples, triple_rank=triple_rank)


def codec_table_bytes(tab):
    total = 0
    for k in ("words", "octad_m", "dodecad_m", "msg_to_oct", "msg_to_dod",
              "triples", "triple_rank"):
        total += int(tab[k].nbytes)
    return total


# ---------------------------------------------------------------------------
# 2. Numba uint24 encode / decode
# ---------------------------------------------------------------------------
@njit
def encode_shell3(a, GOLAY, OCT_M, DOD_M, MSG2OCT, MSG2DOD, TRIPLES, TRI_RANK,
                    OFF_B, OFF_C, OFF_D):
    n4 = 0
    n2 = 0
    n5 = 0
    n3 = 0
    for i in range(24):
        v = a[i]
        if v < 0:
            v = -v
        if v == 4:
            n4 += 1
        elif v == 2:
            n2 += 1
        elif v == 5:
            n5 += 1
        elif v == 3:
            n3 += 1
    if n4 == 1:
        idx4 = -1
        c = 0
        supp = np.empty(8, dtype=np.int32)
        ns = 0
        for i in range(24):
            v = a[i]
            av = -v if v < 0 else v
            if av == 4:
                idx4 = i
            elif av == 2:
                c |= (1 << i)
                supp[ns] = i
                ns += 1
        m = (c >> 11) & 0xFFF
        ocr = MSG2OCT[m]
        pos4 = 0
        for i in range(idx4):
            if ((c >> i) & 1) == 0:
                pos4 += 1
        s4 = 0 if a[idx4] > 0 else 1
        sig = 0
        for k in range(7):
            if a[supp[k]] < 0:
                sig |= (1 << k)
        return (((ocr * 16 + pos4) * 2 + s4) * 128 + sig)
    elif n2 == 12:
        c = 0
        supp = np.empty(12, dtype=np.int32)
        ns = 0
        for i in range(24):
            if a[i] == 2 or a[i] == -2:
                c |= (1 << i)
                supp[ns] = i
                ns += 1
        m = (c >> 11) & 0xFFF
        dr = MSG2DOD[m]
        sig = 0
        for k in range(11):
            if a[supp[k]] < 0:
                sig |= (1 << k)
        return OFF_B + dr * 2048 + sig
    elif n5 == 1:
        j = -1
        c = 0
        for i in range(24):
            if a[i] == 5 or a[i] == -5:
                j = i
            if a[i] < 0:
                c |= (1 << i)
        m = (c >> 11) & 0xFFF
        return OFF_C + m * 24 + j
    else:
        t0 = -1
        t1 = -1
        t2 = -1
        c = 0
        for i in range(24):
            v = a[i]
            if v == 3 or v == -3:
                if t0 < 0:
                    t0 = i
                elif t1 < 0:
                    t1 = i
                else:
                    t2 = i
                if v > 0:
                    c |= (1 << i)
            else:
                if v < 0:
                    c |= (1 << i)
        m = (c >> 11) & 0xFFF
        tr = TRI_RANK[(t0 * 24 + t1) * 24 + t2]
        return OFF_D + m * 2024 + tr


@njit
def decode_shell3(idx, GOLAY, OCT_M, DOD_M, TRIPLES, OFF_B, OFF_C, OFF_D):
    a = np.zeros(24, dtype=np.int8)
    if idx < OFF_B:
        ocr = idx // (16 * 2 * 128)
        rem = idx % (16 * 2 * 128)
        pos4 = rem // 256
        rem2 = rem % 256
        s4 = rem2 // 128
        sig = rem2 % 128
        m = OCT_M[ocr]
        c = GOLAY[m]
        supp = np.empty(8, dtype=np.int32)
        ns = 0
        comp = np.empty(16, dtype=np.int32)
        nc = 0
        for i in range(24):
            if (c >> i) & 1:
                supp[ns] = i
                ns += 1
            else:
                comp[nc] = i
                nc += 1
        par = 0
        for k in range(7):
            b = (sig >> k) & 1
            par += b
            a[supp[k]] = -2 if b else 2
        b8 = 1 ^ (par & 1)
        a[supp[7]] = -2 if b8 else 2
        idx4 = comp[pos4]
        a[idx4] = -4 if s4 else 4
    elif idx < OFF_C:
        rem = idx - OFF_B
        dr = rem // 2048
        sig = rem % 2048
        m = DOD_M[dr]
        c = GOLAY[m]
        supp = np.empty(12, dtype=np.int32)
        ns = 0
        for i in range(24):
            if (c >> i) & 1:
                supp[ns] = i
                ns += 1
        par = 0
        for k in range(11):
            b = (sig >> k) & 1
            par += b
            a[supp[k]] = -2 if b else 2
        b12 = par & 1
        a[supp[11]] = -2 if b12 else 2
    elif idx < OFF_D:
        rem = idx - OFF_C
        m = rem // 24
        j = rem % 24
        c = GOLAY[m]
        for i in range(24):
            base = -1 if ((c >> i) & 1) else 1
            if i == j:
                a[i] = 5 * base
            else:
                a[i] = base
    else:
        rem = idx - OFF_D
        m = rem // 2024
        tr = rem % 2024
        c = GOLAY[m]
        t0 = TRIPLES[tr, 0]
        t1 = TRIPLES[tr, 1]
        t2 = TRIPLES[tr, 2]
        for i in range(24):
            base = -1 if ((c >> i) & 1) else 1
            if i == t0 or i == t1 or i == t2:
                a[i] = -3 * base
            else:
                a[i] = base
    return a


@njit(parallel=True)
def decode_many(idxs, GOLAY, OCT_M, DOD_M, TRIPLES, OFF_B, OFF_C, OFF_D):
    out = np.empty((idxs.shape[0], 24), dtype=np.int8)
    for k in prange(idxs.shape[0]):
        out[k] = decode_shell3(idxs[k], GOLAY, OCT_M, DOD_M, TRIPLES,
                                OFF_B, OFF_C, OFF_D)
    return out


@njit(parallel=True)
def encode_many(vecs, GOLAY, OCT_M, DOD_M, MSG2OCT, MSG2DOD, TRIPLES, TRI_RANK,
                 OFF_B, OFF_C, OFF_D):
    out = np.empty(vecs.shape[0], dtype=np.int64)
    for k in prange(vecs.shape[0]):
        out[k] = encode_shell3(vecs[k], GOLAY, OCT_M, DOD_M, MSG2OCT, MSG2DOD,
                                 TRIPLES, TRI_RANK, OFF_B, OFF_C, OFF_D)
    return out


@njit(parallel=True)
def check_all_indices(GOLAY, OCT_M, DOD_M, MSG2OCT, MSG2DOD, TRIPLES, TRI_RANK,
                        OFF_B, OFF_C, OFF_D, N_TOT):
    bad = 0
    badnorm = 0
    cA = 0
    cB = 0
    cC = 0
    cD = 0
    for idx in prange(N_TOT):
        a = decode_shell3(idx, GOLAY, OCT_M, DOD_M, TRIPLES, OFF_B, OFF_C, OFF_D)
        e = encode_shell3(a, GOLAY, OCT_M, DOD_M, MSG2OCT, MSG2DOD,
                           TRIPLES, TRI_RANK, OFF_B, OFF_C, OFF_D)
        if e != idx:
            bad += 1
        ns = 0
        for i in range(24):
            ns += int(a[i]) * int(a[i])
        if ns != 48:
            badnorm += 1
        if idx < OFF_B:
            cA += 1
        elif idx < OFF_C:
            cB += 1
        elif idx < OFF_D:
            cC += 1
        else:
            cD += 1
    return bad, badnorm, cA, cB, cC, cD


# ---------------------------------------------------------------------------
# 3. Shell-2 and shell-3 codebooks
# ---------------------------------------------------------------------------
def build_shell3_half_f32(tab):
    """All 16,773,120 shell-3 vectors via the codec, keeping one per +- pair
    (first nonzero coordinate positive).  Returns (8,386,560, 24) float32."""
    idxs = np.arange(N_SHELL3, dtype=np.int64)
    X = decode_many(idxs, tab["words"], tab["octad_m"], tab["dodecad_m"],
                     tab["triples"], OFF_B, OFF_C, OFF_D)
    nz = X != 0
    first = np.argmax(nz, axis=1)
    vals = X[np.arange(N_SHELL3), first]
    mask = vals > 0
    C = np.ascontiguousarray(X[mask].astype(np.float32))
    del X, idxs, nz, first, vals, mask
    return C


def build_shell2_full_int8(tab):
    out = np.zeros((N_SHELL2, 24), dtype=np.int8)
    pos = 0
    # Class A: two +-4 coordinates
    for i in range(24):
        for j in range(i + 1, 24):
            for si in (-4, 4):
                for sj in (-4, 4):
                    out[pos, i] = si
                    out[pos, j] = sj
                    pos += 1
    assert pos == N2_A
    # Class B: eight +-2 on an octad, even number of negatives
    bits8 = ((np.arange(128)[:, None] >> np.arange(7)) & 1).astype(np.int8)
    par = bits8.sum(1) & 1
    bits8 = np.concatenate([bits8, par[:, None]], axis=1)  # total even
    p8 = (1 - 2 * bits8).astype(np.int8)
    assert np.all((p8 < 0).sum(1) % 2 == 0)
    for m in tab["octad_m"]:
        c = int(tab["words"][m])
        supp = [i for i in range(24) if (c >> i) & 1]
        blk = np.zeros((128, 24), dtype=np.int8)
        blk[:, supp] = 2 * p8
        out[pos:pos + 128] = blk
        pos += 128
    assert pos == N2_A + N2_B
    # Class C: one +-3, 23 +-1, sign flipped at the 3-position
    for m in range(4096):
        c = int(tab["words"][m])
        base = np.array([-1 if (c >> i) & 1 else 1 for i in range(24)],
                         dtype=np.int8)
        blk = np.tile(base, (24, 1))
        for j in range(24):
            blk[j, j] = -3 * base[j]
        out[pos:pos + 24] = blk
        pos += 24
    assert pos == N_SHELL2
    return out


def half_by_first_nonzero(C):
    nz = C != 0
    first = np.argmax(nz, axis=1)
    vals = C[np.arange(C.shape[0]), first]
    return np.ascontiguousarray(C[vals > 0])


# ---------------------------------------------------------------------------
# 4. E8 / D4 codebooks (Round 28 conventions)
# ---------------------------------------------------------------------------
def gen_E8(max_n=6):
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


def make_e8_codebook(E):
    C05 = np.concatenate([E[n] for n in range(6)], axis=0)
    E6 = E[6]
    absE = np.sort(np.abs(E6), axis=1)
    uniqE, invE, cntE = np.unique(np.round(absE, 3), axis=0,
                                  return_inverse=True, return_counts=True)
    rngb = np.random.default_rng(SEED_BAL)
    rawE = cntE * 8655.0 / cntE.sum()
    numE = np.floor(rawE).astype(int)
    for i in np.argsort(-(rawE - numE))[:8655 - numE.sum()]:
        numE[i] += 1
    balE = E6[np.concatenate([rngb.choice(np.where(invE == g)[0], size=numE[g],
                                           replace=False)
                               for g in range(len(cntE))])]
    return np.ascontiguousarray(np.concatenate([C05, balE], axis=0).astype(np.float32))


def gen_D4star(max_n=5):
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


def make_d4_codebook(D):
    D04 = np.concatenate([D[n] for n in range(5)], axis=0)
    D5 = D[5]
    absD = np.sort(np.abs(D5), axis=1)
    _, invD, cntD = np.unique(np.round(absD, 3), axis=0,
                               return_inverse=True, return_counts=True)
    rngb = np.random.default_rng(SEED_BAL)
    rawD = cntD * 87.0 / cntD.sum()
    numD = np.floor(rawD).astype(int)
    for i in np.argsort(-(rawD - numD))[:87 - numD.sum()]:
        numD[i] += 1
    balD = D5[np.concatenate([rngb.choice(np.where(invD == g)[0], size=numD[g],
                                           replace=False)
                               for g in range(len(cntD))])]
    return np.ascontiguousarray(np.concatenate([D04, balD], axis=0).astype(np.float32))


# ---------------------------------------------------------------------------
# 5. RHT
# ---------------------------------------------------------------------------
def make_hadamard24():
    p = 23

    def leg(a):
        a %= p
        if a == 0:
            return 0
        return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

    Q = np.array([[leg(i - j) for j in range(p)] for i in range(p)], dtype=np.float64)
    H = np.ones((24, 24), dtype=np.float64)
    H[1:, 1:] = Q - np.eye(p)
    H /= math.sqrt(24.0)
    assert np.max(np.abs(H @ H.T - np.eye(24))) < 1e-12
    return H


def rht_forward(W, signs, H):
    return (W * signs) @ H.T


def rht_inverse(X, signs, H):
    return (X @ H) * signs


# ---------------------------------------------------------------------------
# 6. Exact nearest-neighbour kernels
# ---------------------------------------------------------------------------
@njit(parallel=True)
def nn_weighted_codebook(X, Q, C, r, s, s2):
    """Exact NN for fixed codebook C under (x-s*c)^T Q (x-s*c).
    score(c) = 2 s (Qx).c - s^2 c^T Q c."""
    N = X.shape[0]
    M = C.shape[0]
    d = X.shape[1]
    out = np.empty(N, dtype=np.int32)
    for i in prange(N):
        y = np.empty(d, dtype=np.float32)
        for j in range(d):
            acc = 0.0
            for k in range(d):
                acc += Q[j, k] * X[i, k]
            y[j] = acc
        best = -1e30
        bi = 0
        for k in range(M):
            dot = 0.0
            for j in range(d):
                dot += y[j] * C[k, j]
            sc = 2.0 * s * dot - s2 * r[k]
            if sc > best:
                best = sc
                bi = k
        out[i] = bi
    return out


@njit(parallel=True)
def decode_lee_ch3(X, S_mat, dodecs, octads, oct_comp):
    """Exact max-dot decoder on Leech shell-3 (|a|^2=48), copied from
    Round 28 Track 4 (same codebook and conventions)."""
    N = X.shape[0]
    out = np.empty((N, 24), dtype=np.int8)
    bestdot = np.empty(N, dtype=np.float64)
    for qi in prange(N):
        x = X[qi]
        best = -1e30
        best_a = np.zeros(24, dtype=np.int8)

        # E1: dodecad +-2, even number of negatives
        for di in range(dodecs.shape[0]):
            S = dodecs[di]
            sabs = 0.0
            minabs = 1e30
            neg = 0
            imin = 0
            signs = np.empty(12, dtype=np.int8)
            for k in range(12):
                idx = S[k]
                v = x[idx]
                av = abs(v)
                sabs += av
                if av < minabs:
                    minabs = av
                    imin = k
                if v < 0:
                    neg += 1
                    signs[k] = -1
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

        # E2: octad +-2 odd number of negatives + one outside +-4
        for oi in range(octads.shape[0]):
            O = octads[oi]
            OC = oct_comp[oi]
            sabs = 0.0
            minabs = 1e30
            neg = 0
            imin = 0
            signs = np.empty(8, dtype=np.int8)
            for k in range(8):
                idx = O[k]
                v = x[idx]
                av = abs(v)
                sabs += av
                if av < minabs:
                    minabs = av
                    imin = k
                if v < 0:
                    neg += 1
                    signs[k] = -1
                else:
                    signs[k] = 1
            if neg % 2 == 0:
                signs[imin] = -signs[imin]
                val = 2.0 * (sabs - 2.0 * minabs)
            else:
                val = 2.0 * sabs
            jbest = OC[0]
            absmax = abs(x[jbest])
            for k in range(1, 16):
                j = OC[k]
                av = abs(x[j])
                if av > absmax:
                    absmax = av
                    jbest = j
            val += 4.0 * absmax
            if val > best:
                best = val
                best_a[:] = 0
                for k in range(8):
                    best_a[O[k]] = 2 * signs[k]
                best_a[jbest] = 4 if x[jbest] >= 0 else -4

        # O1 / O2 over all 4096 Golay codewords
        for ci in range(4096):
            sumv = 0.0
            top1 = -1e30
            top2 = -1e30
            top3 = -1e30
            i1 = 0
            i2 = 0
            i3 = 0
            minv = 1e30
            imin = 0
            for j in range(24):
                v = S_mat[ci, j] * x[j]
                sumv += v
                if v > top1:
                    top3 = top2
                    i3 = i2
                    top2 = top1
                    i2 = i1
                    top1 = v
                    i1 = j
                elif v > top2:
                    top3 = top2
                    i3 = i2
                    top2 = v
                    i2 = j
                elif v > top3:
                    top3 = v
                    i3 = j
                if v < minv:
                    minv = v
                    imin = j
            # O1 (three |3|)
            val1 = -sumv + 4.0 * (top1 + top2 + top3)
            if val1 > best:
                best = val1
                for j in range(24):
                    best_a[j] = -S_mat[ci, j]
                best_a[i1] = 3 * S_mat[ci, i1]
                best_a[i2] = 3 * S_mat[ci, i2]
                best_a[i3] = 3 * S_mat[ci, i3]
            # O2 (one |5|)
            val2 = -sumv - 4.0 * minv
            if val2 > best:
                best = val2
                for j in range(24):
                    best_a[j] = -S_mat[ci, j]
                best_a[imin] = -5 * S_mat[ci, imin]
        out[qi] = best_a
        bestdot[qi] = best
    return out, bestdot


# ---------------------------------------------------------------------------
# 7. Quantizers
# ---------------------------------------------------------------------------
LEVELS2 = np.array([-1.5104176082, -0.4527800399, 0.4527800399, 1.5104176082])
THRESH2 = np.array([-0.98159882405, 0.0, 0.98159882405])


def _sgn(X):
    return np.where(X >= 0.0, 1.0, -1.0)


def quant_scalar1(X, Q, mode="opt"):
    s = _sgn(X)
    if mode == "fixed":
        return math.sqrt(2.0 / math.pi) * s
    y = X @ Q
    num = np.sum(y * s, axis=1)
    den = np.einsum("ij,jk,ik->i", s, Q, s)
    g = num / np.maximum(den, 1e-30)
    if mode == "fp16":
        g = g.astype(np.float16).astype(np.float64)
    return g[:, None] * s


def quant_scalar2(X, Q, mode="plain"):
    idx = np.digitize(X, THRESH2)
    Y = LEVELS2[idx]
    if mode == "plain":
        return Y
    y = X @ Q
    num = np.sum(y * Y, axis=1)
    den = np.einsum("ij,jk,ik->i", Y, Q, Y)
    g = np.where(den > 0, num / np.maximum(den, 1e-30), 1.0)
    if mode == "fp16":
        g = g.astype(np.float16).astype(np.float64)
    return g[:, None] * Y


def quant_codebook_blocks(X, Q, C, s, sub_dim):
    X32 = np.ascontiguousarray(X, dtype=np.float32)
    Q32 = np.ascontiguousarray(Q, dtype=np.float32)
    C32 = np.ascontiguousarray(C, dtype=np.float32)
    N, d = X32.shape
    Xhat = np.empty_like(X32)
    idx_all = np.empty((N, d // sub_dim), dtype=np.int32)
    C64 = C32.astype(np.float64)
    for k in range(d // sub_dim):
        a = k * sub_dim
        b = a + sub_dim
        Xs = np.ascontiguousarray(X32[:, a:b])
        Qs = np.ascontiguousarray(Q32[a:b, a:b])
        r = np.einsum("ij,jk,ik->i", C64, Qs.astype(np.float64), C64).astype(np.float32)
        idx = nn_weighted_codebook(Xs, Qs, C32, r, np.float32(s), np.float32(s * s))
        idx_all[:, k] = idx
        Xhat[:, a:b] = np.float32(s) * C32[idx]
    return Xhat.astype(np.float64), idx_all


def weighted_err_sum(X, Xh, Q):
    Xd = X.astype(np.float64)
    Xhd = Xh.astype(np.float64)
    diff = Xd - Xhd
    return float(np.sum(np.sum((diff @ Q) * diff, axis=1)))


def optimize_scale(Xval, Q, C, sub_dim, grid):
    best_s = grid[0]
    best_e = float("inf")
    for s in grid:
        Xh, _ = quant_codebook_blocks(Xval, Q, C, float(s), sub_dim)
        e = weighted_err_sum(Xval, Xh, Q)
        if e < best_e:
            best_e = e
            best_s = float(s)
    return best_s, best_e


def leech_unweighted_gain_shape(X, struct, C2h):
    Xf = np.ascontiguousarray(X, dtype=np.float32)
    N = Xf.shape[0]
    t0 = time.perf_counter()
    A3, D3 = decode_lee_ch3(Xf, struct["S_mat"], struct["dodecs"],
                             struct["octads"], struct["oct_comp"])
    t_struct = time.perf_counter() - t0
    score3 = (D3 ** 2) / 48.0
    Xh3 = (D3 / 48.0)[:, None] * A3.astype(np.float64)
    score2 = np.empty(N, dtype=np.float64)
    Xh2 = np.empty((N, 24), dtype=np.float64)
    idx2 = np.empty(N, dtype=np.int32)
    C2f = C2h.astype(np.float32)
    chunk = 512
    t0 = time.perf_counter()
    for st in range(0, N, chunk):
        en = min(N, st + chunk)
        S = Xf[st:en] @ C2f.T
        v = S.argmax(axis=1)
        val = S[np.arange(en - st), v]
        score2[st:en] = (val.astype(np.float64) ** 2) / 32.0
        c = C2f[v]
        Xh2[st:en] = (val / 32.0)[:, None] * c.astype(np.float64)
        idx2[st:en] = v
    t_shell2 = time.perf_counter() - t0
    use2 = score2 > score3
    Xh = np.where(use2[:, None], Xh2, Xh3)
    return (Xh, score3, score2, use2, A3, D3, Xh2, idx2,
            t_struct, t_shell2)


def leech_weighted_gain_shape(X, Q, C3h, C2h, want_xhat=True):
    X32 = np.ascontiguousarray(X, dtype=np.float32)
    Q32 = np.ascontiguousarray(Q, dtype=np.float32)
    N = X32.shape[0]
    tmp = C3h @ Q32
    r3 = np.sum(C3h * tmp, axis=1, dtype=np.float32)
    del tmp
    r3 = np.maximum(r3, np.float32(1e-20)).astype(np.float32)
    inv_r3 = (np.float32(1.0) / r3).astype(np.float32)
    C2 = np.ascontiguousarray(C2h, dtype=np.float32)
    r2 = np.einsum("ij,jk,ik->i", C2.astype(np.float64), Q32.astype(np.float64),
                    C2.astype(np.float64)).astype(np.float32)
    r2 = np.maximum(r2, np.float32(1e-20)).astype(np.float32)
    inv_r2 = (np.float32(1.0) / r2).astype(np.float32)
    score3 = np.empty(N, dtype=np.float32)
    score2 = np.empty(N, dtype=np.float32)
    idx3 = np.empty(N, dtype=np.int64)
    idx2 = np.empty(N, dtype=np.int64)
    if want_xhat:
        Xh3 = np.empty((N, 24), dtype=np.float32)
        Xh2 = np.empty((N, 24), dtype=np.float32)
    for st in range(0, N, LEECH_SCAN_BATCH):
        en = min(N, st + LEECH_SCAN_BATCH)
        Bn = en - st
        y = X32[st:en] @ Q32
        bs = np.full(Bn, -np.inf, dtype=np.float32)
        bi = np.zeros(Bn, dtype=np.int64)
        for s0 in range(0, C3h.shape[0], LEECH_SCAN_CHUNK):
            s1 = min(C3h.shape[0], s0 + LEECH_SCAN_CHUNK)
            S = y @ C3h[s0:s1].T
            S *= S
            S *= inv_r3[s0:s1]
            v = S.argmax(axis=1)
            val = S[np.arange(Bn), v]
            m = val > bs
            bs = np.where(m, val, bs)
            bi = np.where(m, v + s0, bi)
            del S
        score3[st:en] = bs
        idx3[st:en] = bi
        if want_xhat:
            c = C3h[bi]
            alpha = np.sum(y * c, axis=1) / r3[bi]
            Xh3[st:en] = alpha[:, None] * c
        S = y @ C2.T
        S *= S
        S *= inv_r2
        v = S.argmax(axis=1)
        val = S[np.arange(Bn), v]
        score2[st:en] = val
        idx2[st:en] = v
        if want_xhat:
            c2 = C2[v]
            alpha2 = np.sum(y * c2, axis=1) / r2[v]
            Xh2[st:en] = alpha2[:, None] * c2
        del S
    use2 = score2 > score3
    if want_xhat:
        return (Xh3.astype(np.float64), Xh2.astype(np.float64),
                score3.astype(np.float64), score2.astype(np.float64),
                use2, idx3, idx2, r3, r2)
    return (None, None, score3.astype(np.float64), score2.astype(np.float64),
            use2, idx3, idx2, r3, r2)


# ---------------------------------------------------------------------------
# 8. Metrics
# ---------------------------------------------------------------------------
def eval_metrics(W, X, Xhat, Q, signs, H):
    Xh = np.asarray(Xhat, dtype=np.float64)
    What = (Xh @ H) * signs
    sig_f = float(np.sum(W * W))
    err_f = float(np.sum((W - What) ** 2))
    sqnr_f = 10.0 * math.log10(sig_f / err_f)
    nW = np.linalg.norm(W, axis=1)
    nH = np.linalg.norm(What, axis=1)
    denom = nW * nH
    cos = np.zeros(W.shape[0])
    nz = denom > 0
    cos[nz] = np.sum(W[nz] * What[nz], axis=1) / denom[nz]
    Xd = np.asarray(X, dtype=np.float64)
    Qd = np.asarray(Q, dtype=np.float64)
    sig_w = float(np.sum(np.sum((Xd @ Qd) * Xd, axis=1)))
    diff = Xd - Xh
    err_w = float(np.sum(np.sum((diff @ Qd) * diff, axis=1)))
    sqnr_w = 10.0 * math.log10(sig_w / err_w)
    return dict(sqnr_f=sqnr_f, sqnr_w=sqnr_w, proxy=err_w / sig_w,
                cos=float(cos.mean()), mse=err_f / W.size,
                err_w=err_w, sig_w=sig_w)


def make_q(model, alpha, H):
    h = np.arange(1, D + 1, dtype=np.float64) ** (-alpha)
    h = h / h.mean()
    if model == "A":
        Q = H @ np.diag(h) @ H.T
    elif model == "B":
        Q = np.diag(h)
    else:
        raise ValueError(model)
    Q = 0.5 * (Q + Q.T)
    return Q, h


# ---------------------------------------------------------------------------
# 9. Random shell-3 vector sampler (independent of codec decode)
# ---------------------------------------------------------------------------
def sample_random_shell3(tab, n, rng):
    out = np.zeros((n, 24), dtype=np.int8)
    words = tab["words"]
    octs = tab["octad_m"]
    dods = tab["dodecad_m"]
    triples = tab["triples"]
    counts = np.array([N_A, N_B, N_C, N_D], dtype=np.float64)
    probs = counts / counts.sum()
    cls = rng.choice(4, size=n, p=probs)
    oct_supp = [np.where((words[m] >> np.arange(24)) & 1)[0] for m in octs]
    dod_supp = [np.where((words[m] >> np.arange(24)) & 1)[0] for m in dods]
    for k in range(n):
        c = int(cls[k])
        a = np.zeros(24, dtype=np.int8)
        if c == 0:
            oi = rng.integers(len(octs))
            supp = oct_supp[oi]
            comp = np.setdiff1d(np.arange(24), supp)
            idx4 = comp[rng.integers(16)]
            s4 = 1 if rng.integers(2) else -1
            bits = rng.integers(0, 2, size=7)
            bits = np.append(bits, 1 ^ (int(bits.sum()) & 1))
            a[supp] = np.where(bits, -2, 2).astype(np.int8)
            a[idx4] = 4 * s4
        elif c == 1:
            di = rng.integers(len(dods))
            supp = dod_supp[di]
            bits = rng.integers(0, 2, size=11)
            bits = np.append(bits, int(bits.sum()) & 1)
            a[supp] = np.where(bits, -2, 2).astype(np.int8)
        elif c == 2:
            m = rng.integers(4096)
            j = rng.integers(24)
            w = int(words[m])
            base = np.array([-1 if (w >> i) & 1 else 1 for i in range(24)],
                             dtype=np.int8)
            a[:] = base
            a[j] = 5 * base[j]
        else:
            m = rng.integers(4096)
            ti = rng.integers(triples.shape[0])
            w = int(words[m])
            base = np.array([-1 if (w >> i) & 1 else 1 for i in range(24)],
                             dtype=np.int8)
            a[:] = base
            t = triples[ti]
            a[t] = -3 * base[t]
        out[k] = a
    return out


# ---------------------------------------------------------------------------
# 10. Main
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    log("=" * 78)
    log("ROUND 29 TRACK 4: LEECH SHELL-3 uint24 CODEC, HESSIAN-WEIGHTED QUANTIZATION")
    log("AND HYBRID SHELL-2/3 CODEBOOK BENCHMARK")
    log("=" * 78)
    log(f"Python {sys.version.split()[0]}  numpy {np.__version__}  numba {NUMBA_VERSION}")
    log(f"numba threads = {numba.get_num_threads() if numba is not None else 'n/a'}")
    log(f"seeds: data={SEED_DATA}, balance={SEED_BAL}, codec={SEED_CODEC}")

    # ------------------------------------------------------------------
    # [1] Golay / shell baseline
    # ------------------------------------------------------------------
    log("\n[1] GOLAY CODE AND LEECH SHELL COUNTS")
    tab = build_codec_tables()
    words = tab["words"]
    wc = Counter(int(w).bit_count() for w in words)
    log(f"  extended Golay [24,12,8] from 0xAE3: size={len(words)}, "
        f"weight enumerator={dict(sorted(wc.items()))}")
    assert wc == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    bits = np.array([[(int(w) >> i) & 1 for i in range(24)] for w in words],
                     dtype=np.int8)
    gram = (bits @ bits.T) % 2
    log(f"  self-dual check (G G^T = 0 mod 2 over all 4096x4096 pairs): "
        f"{bool(np.all(gram == 0))}")
    del gram, bits
    log(f"  shell-3 Golay-coordinate classes: A(4,2^8)={N_A}, B(2^12)={N_B}, "
        f"C(5,1^23)={N_C}, D(3^3,1^21)={N_D}")
    log(f"  sum shell-3 = {N_SHELL3} = 2^24 - {2**24 - N_SHELL3} "
        f"= 4096*(2^12 - 1); 24-bit fill = {N_SHELL3}/{2**24} = "
        f"{N_SHELL3/2**24:.10f} ({100.0*N_SHELL3/2**24:.6f}%)")
    log("  Turyn/Lepowsky-Meurman context: Round28 audited the polarized E8^3 construction")
    log("  Lambda(M,N) = {(m+x1,m+x2,m+x3): m in M, xi in N, x1+x2+x3 in 2E8} with")
    log("  M+N=E8, M cap N=2E8, (M,Q/2),(N,Q/2) even unimodular. This codec uses the")
    log("  equivalent standard Conway-Sloane Golay-coset coordinates; an explicit coordinate")
    log("  isometry from the polarized E8^3 model was not re-derived in this script.")
    log(f"  shell-2 classes: A(4^2)={N2_A}, B(2^8)={N2_B}, C(3,1^23)={N2_C}; "
        f"sum = {N_SHELL2}")
    log(f"  hybrid shell-2+3 codebook = {N_SHELL2}+{N_SHELL3} = "
        f"{N_SHELL2 + N_SHELL3} points")
    hp_bits = math.log2(N_SHELL2 + N_SHELL3)
    log(f"  log2(hybrid) = {hp_bits:.8f} bits/block = {hp_bits/24:.8f} bpw; "
        f"25 bits/block (explicit radial bit) = {25/24:.8f} bpw")
    log(f"  ideal codebook-size-only gain of hybrid over pure shell-3: "
        f"10*log10({N_SHELL2 + N_SHELL3}/{N_SHELL3}) = "
        f"{10.0*math.log10((N_SHELL2 + N_SHELL3)/N_SHELL3):.6f} dB")

    # ------------------------------------------------------------------
    # [2] H4A codec
    # ------------------------------------------------------------------
    log("\n[2] H4A BIT-EXACT uint24 LEECH SHELL-3 CODEC")
    nbytes = codec_table_bytes(tab)
    log(f"  codec tables: {nbytes} bytes = {nbytes/1024.0:.2f} KB "
        f"(4096 uint32 Golay words + 759/2576 ranks + 2024 triples + 13824 rank LUT)")
    log(f"  materialized int8 codebook would be {N_SHELL3*24/1e6:.2f} MB "
        f"({N_SHELL3*24*4/1e9:.3f} GB float32); codec is "
        f"{N_SHELL3*24/nbytes:.0f}x smaller than int8 coordinates")
    log("  bijection: idx = rank(class, codeword/sign/golay message, support/sign params), "
        "idx in [0, 16773120)")
    # warm up JIT for clean timings
    _w0 = np.zeros(24, dtype=np.int8)
    _ = decode_shell3(0, tab["words"], tab["octad_m"], tab["dodecad_m"],
                       tab["triples"], OFF_B, OFF_C, OFF_D)
    _ = encode_shell3(_w0, tab["words"], tab["octad_m"], tab["dodecad_m"],
                       tab["msg_to_oct"], tab["msg_to_dod"], tab["triples"],
                       tab["triple_rank"], OFF_B, OFF_C, OFF_D)
    _ = decode_many(np.zeros(8, dtype=np.int64), tab["words"], tab["octad_m"],
                     tab["dodecad_m"], tab["triples"], OFF_B, OFF_C, OFF_D)
    _ = encode_many(np.zeros((8, 24), dtype=np.int8), tab["words"],
                     tab["octad_m"], tab["dodecad_m"], tab["msg_to_oct"],
                     tab["msg_to_dod"], tab["triples"], tab["triple_rank"],
                     OFF_B, OFF_C, OFF_D)
    t0 = time.time()
    bad, badnorm, cA, cB, cC, cD = check_all_indices(
        tab["words"], tab["octad_m"], tab["dodecad_m"], tab["msg_to_oct"],
        tab["msg_to_dod"], tab["triples"], tab["triple_rank"],
        OFF_B, OFF_C, OFF_D, N_SHELL3)
    t_all = time.time() - t0
    log(f"  EXHAUSTIVE all-index decode->encode check over {N_SHELL3} indices: "
        f"index mismatches={bad}, norm^2!=48={badnorm}, time={t_all:.3f} s")
    log(f"  exhaustive decoded class counts: A={cA}, B={cB}, C={cC}, D={cD}, "
        f"sum={cA+cB+cC+cD}")
    log(f"  EXHAUSTIVE bijection PASS = "
        f"{bad == 0 and badnorm == 0 and (cA+cB+cC+cD) == N_SHELL3}")
    rng_c = np.random.default_rng(SEED_CODEC)
    N_RT = 50000
    Vr = sample_random_shell3(tab, N_RT, rng_c)
    t0 = time.time()
    idx_r = encode_many(Vr, tab["words"], tab["octad_m"], tab["dodecad_m"],
                         tab["msg_to_oct"], tab["msg_to_dod"], tab["triples"],
                         tab["triple_rank"], OFF_B, OFF_C, OFF_D)
    t_enc_r = time.time() - t0
    t0 = time.time()
    Vr2 = decode_many(idx_r, tab["words"], tab["octad_m"], tab["dodecad_m"],
                       tab["triples"], OFF_B, OFF_C, OFF_D)
    t_dec_r = time.time() - t0
    ok_vec = int(np.sum(np.all(Vr2 == Vr, axis=1)))
    ok_idx = int(np.sum(encode_many(Vr2, tab["words"], tab["octad_m"],
                                     tab["dodecad_m"], tab["msg_to_oct"],
                                     tab["msg_to_dod"], tab["triples"],
                                     tab["triple_rank"], OFF_B, OFF_C,
                                     OFF_D) == idx_r))
    in_range = int(np.sum((idx_r >= 0) & (idx_r < N_SHELL3)))
    log(f"  50,000 random shell-3 vectors (independent class sampler): "
        f"encode->decode exact = {ok_vec}/{N_RT}, "
        f"decode->encode exact = {ok_idx}/{N_RT}, idx in range = {in_range}/{N_RT}")
    log(f"  PASS = {ok_vec == N_RT and ok_idx == N_RT and in_range == N_RT}")
    # latency
    N_LAT = 1000000
    idx_lat = rng_c.integers(0, N_SHELL3, size=N_LAT, dtype=np.int64)
    t0 = time.perf_counter()
    Vlat = decode_many(idx_lat, tab["words"], tab["octad_m"], tab["dodecad_m"],
                        tab["triples"], OFF_B, OFF_C, OFF_D)
    t_dec_lat = time.perf_counter() - t0
    t0 = time.perf_counter()
    Elat = encode_many(Vlat, tab["words"], tab["octad_m"], tab["dodecad_m"],
                        tab["msg_to_oct"], tab["msg_to_dod"], tab["triples"],
                        tab["triple_rank"], OFF_B, OFF_C, OFF_D)
    t_enc_lat = time.perf_counter() - t0
    log(f"  codec latency (16-thread Numba, N={N_LAT}): decode "
        f"{t_dec_lat/N_LAT*1e6:.4f} us/vec = {N_LAT/t_dec_lat:,.0f} vec/s; "
        f"encode {t_enc_lat/N_LAT*1e6:.4f} us/vec = {N_LAT/t_enc_lat:,.0f} vec/s")
    nthr = numba.get_num_threads()
    numba.set_num_threads(1)
    t0 = time.perf_counter()
    _ = decode_many(idx_lat[:200000], tab["words"], tab["octad_m"],
                     tab["dodecad_m"], tab["triples"], OFF_B, OFF_C, OFF_D)
    t_dec1 = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = encode_many(Vlat[:200000], tab["words"], tab["octad_m"],
                     tab["dodecad_m"], tab["msg_to_oct"], tab["msg_to_dod"],
                     tab["triples"], tab["triple_rank"], OFF_B, OFF_C, OFF_D)
    t_enc1 = time.perf_counter() - t0
    numba.set_num_threads(nthr)
    log(f"  codec latency (1-thread Numba, N=200000): decode "
        f"{t_dec1/200000*1e6:.4f} us/vec = {200000/t_dec1:,.0f} vec/s; "
        f"encode {t_enc1/200000*1e6:.4f} us/vec = {200000/t_enc1:,.0f} vec/s")
    log(f"  50k roundtrip timing: encode {t_enc_r*1e3:.2f} ms, "
        f"decode {t_dec_r*1e3:.2f} ms")

    # ------------------------------------------------------------------
    # [3] Codebooks
    # ------------------------------------------------------------------
    log("\n[3] CODEBOOK CONSTRUCTION")
    t0 = time.time()
    C3h = build_shell3_half_f32(tab)
    log(f"  shell-3 half codebook (one per +- pair): {C3h.shape} float32, "
        f"{C3h.nbytes/1e6:.1f} MB, {time.time()-t0:.2f} s")
    assert C3h.shape[0] == N_SHELL3 // 2
    C2full = build_shell2_full_int8(tab)
    assert np.all(np.sum(C2full.astype(np.int32) ** 2, axis=1) == 32)
    assert np.unique(C2full, axis=0).shape[0] == N_SHELL2
    C2i = C2full.astype(np.int32)
    parity_ok = bool(np.all(((C2i % 2) == 0).all(axis=1) |
                             (((C2i % 2) != 0).all(axis=1))))
    even = (C2i % 2 == 0).all(axis=1)
    sum_ok = bool(np.all((C2i[even].sum(axis=1) % 8) == 0) and
                   np.all((C2i[~even].sum(axis=1) % 8) == 4))
    log(f"  shell-2 congruence checks: uniform coordinate parity={parity_ok}, "
        f"sum(x) mod 8 = 0 (even) / 4 (odd)={sum_ok}")
    C2h = half_by_first_nonzero(C2full)
    log(f"  shell-2 full codebook: {C2full.shape} int8, all |a|^2=32, all "
        f"{N_SHELL2} distinct; half codebook {C2h.shape}")
    log("  shell-2 vs shell-3 directions disjoint (norm ratio sqrt(48/32)=sqrt(3/2) "
        "irrational for nonzero integer vectors)")
    t0 = time.time()
    E = gen_E8(6)
    CE = make_e8_codebook(E)
    D4s = gen_D4star(5)
    CD = make_d4_codebook(D4s)
    log(f"  E8 shells 0..6 = {[len(E[n]) for n in range(7)]}; "
        f"16-bit balanced codebook = {CE.shape}")
    log(f"  D4* shells 0..5 = {[len(D4s[n]) for n in range(6)]}; "
        f"8-bit balanced codebook = {CD.shape}; build {time.time()-t0:.2f} s")

    # structured decoder data (same as Round28)
    bits24 = np.array([[(int(w) >> i) & 1 for i in range(24)] for w in words],
                       dtype=np.int8)
    S_mat = (2 * bits24 - 1).astype(np.int8)
    dodecs = np.array([np.where(bits24[m])[0] for m in tab["dodecad_m"]],
                       dtype=np.int32)
    octads = np.array([np.where(bits24[m])[0] for m in tab["octad_m"]],
                       dtype=np.int32)
    oct_comp = np.array([np.where(bits24[m] == 0)[0] for m in tab["octad_m"]],
                         dtype=np.int32)
    struct = dict(S_mat=S_mat, dodecs=dodecs, octads=octads, oct_comp=oct_comp)
    del bits24

    # ------------------------------------------------------------------
    # [4] H4B benchmark setup
    # ------------------------------------------------------------------
    log("\n[4] H4B BENCHMARK SETUP (synthetic Hadamard-rotated Gaussian blocks)")
    H = make_hadamard24()
    rng = np.random.default_rng(SEED_DATA)
    N_MAX = N_MAIN
    W = rng.normal(size=(N_MAX, D))
    signs = (rng.integers(0, 2, size=(N_MAX, D)) * 2 - 1).astype(np.float64)
    X = rht_forward(W, signs, H)
    W_back = rht_inverse(X, signs, H)
    log(f"  N_MAIN={N_MAIN} blocks d=24; N_WEIGHTED={N_WEIGHTED} blocks")
    log(f"  mean||w||^2={np.mean(np.sum(W*W,1)):.4f}, "
        f"mean||x||^2={np.mean(np.sum(X*X,1)):.4f}, "
        f"RHT roundtrip max err={np.max(np.abs(W_back-W)):.2e}")
    log("  bit accounting:")
    log("    scalar1_fixed: 24 bits/block = 1.000000 bpw")
    log("    scalar1_opt (oracle block gain): 24 bits/block = 1.000000 bpw")
    log("    scalar1_fp16: 24 + 16 bits/block = 1.666667 bpw")
    log("    Leech3_pure: 24 bits/block = 1.000000 bpw (index); "
        "+16-bit FP16 gain = 1.666667 bpw")
    log("    Leech_hybrid23: 25 bits/block = 1.041667 bpw (explicit radial bit); "
        "+16-bit gain = 1.708333 bpw")
    log("    Leech_hybrid23 entropy-coded index: 24.016456 bits/block = "
        "1.000686 bpw; +FP16 gain = 1.667352 bpw")
    log("    scalar2_lm / D4 / E8: 2.000000 bpw fixed-rate codebooks")

    # scheme runner for one Q / N
    def empirical_proxy(Xorig, Xhat_sub, Q, n_tok=1024, seed=12345):
        """Monte Carlo estimate of the Hessian-weighted output error
        ||WX-What X||_F^2 / ||WX||_F^2: draw eta ~ N(0,Q) shared across blocks;
        E[(dx.eta)^2] = dx^T Q dx."""
        rng_e = np.random.default_rng(seed)
        L = np.linalg.cholesky(Q + 1e-15 * np.eye(D))
        Eta = rng_e.normal(size=(n_tok, D)) @ L.T      # (n_tok, 24), Cov=Q
        Xd = np.asarray(Xorig, dtype=np.float64)
        Xhd = np.asarray(Xhat_sub, dtype=np.float64)
        Y0 = Xd @ Eta.T
        dY = (Xd - Xhd) @ Eta.T
        return float(np.sum(dY * dY) / np.sum(Y0 * Y0))

    def run_all_schemes(Xsub, Q, s_e8, s_d4, leech=None):
        N = Xsub.shape[0]
        res = {}
        met = {}
        emp_seed = 1000
        # scalar 1-bit
        for mode, name in [("fixed", "scalar1_fixed"), ("opt", "scalar1_opt"),
                            ("fp16", "scalar1_fp16")]:
            sgn = _sgn(Xsub)
            t0 = time.perf_counter()
            if mode == "fixed":
                g = np.full(N, math.sqrt(2.0 / math.pi))
            else:
                y = Xsub @ Q
                num = np.sum(y * sgn, axis=1)
                den = np.einsum("ij,jk,ik->i", sgn, Q, sgn)
                g = num / np.maximum(den, 1e-30)
                if mode == "fp16":
                    g = g.astype(np.float16).astype(np.float64)
            Y = g[:, None] * sgn
            dt = time.perf_counter() - t0
            # decode latency: sign bit -> level
            sbits = (sgn > 0).astype(np.uint8)
            t0 = time.perf_counter()
            Yd = (sbits.astype(np.float64) * 2.0 - 1.0) * g[:, None]
            dt_dec = time.perf_counter() - t0
            m = eval_metrics(W[:N], Xsub, Y, Q, signs[:N], H)
            m["enc_us"] = dt / N * 1e6
            m["dec_us"] = dt_dec / N * 1e6
            m["proxy_emp"] = empirical_proxy(Xsub, Y, Q,
                                               seed=emp_seed)
            res[name] = Y
            met[name] = m
        # scalar 2-bit Lloyd-Max
        for mode, name in [("plain", "scalar2_lm"), ("opt", "scalar2_Qscale"),
                            ("fp16", "scalar2_fp16scale")]:
            idx = np.digitize(Xsub, THRESH2)
            t0 = time.perf_counter()
            if mode == "plain":
                g = np.ones(N)
            else:
                Ytmp = LEVELS2[idx]
                y = Xsub @ Q
                num = np.sum(y * Ytmp, axis=1)
                den = np.einsum("ij,jk,ik->i", Ytmp, Q, Ytmp)
                g = np.where(den > 0, num / np.maximum(den, 1e-30), 1.0)
                if mode == "fp16":
                    g = g.astype(np.float16).astype(np.float64)
            Y = g[:, None] * LEVELS2[idx]
            dt = time.perf_counter() - t0
            t0 = time.perf_counter()
            Yd = g[:, None] * LEVELS2[idx]
            dt_dec = time.perf_counter() - t0
            m = eval_metrics(W[:N], Xsub, Y, Q, signs[:N], H)
            m["enc_us"] = dt / N * 1e6
            m["dec_us"] = dt_dec / N * 1e6
            m["proxy_emp"] = empirical_proxy(Xsub, Y, Q,
                                               seed=emp_seed)
            res[name] = Y
            met[name] = m
        # D4
        t0 = time.perf_counter()
        Y, idxD = quant_codebook_blocks(Xsub, Q, CD, s_d4, 4)
        dt = time.perf_counter() - t0
        t0 = time.perf_counter()
        _ = np.concatenate([s_d4 * CD[idxD[:, k]] for k in range(6)], axis=1)
        dt_dec = time.perf_counter() - t0
        m = eval_metrics(W[:N], Xsub, Y, Q, signs[:N], H)
        m["enc_us"] = dt / N * 1e6
        m["dec_us"] = dt_dec / N * 1e6
        m["proxy_emp"] = empirical_proxy(Xsub, Y, Q, seed=emp_seed)
        res["D4_2bit"] = Y
        met["D4_2bit"] = m
        # E8
        t0 = time.perf_counter()
        Y, idxE = quant_codebook_blocks(Xsub, Q, CE, s_e8, 8)
        dt = time.perf_counter() - t0
        t0 = time.perf_counter()
        _ = np.concatenate([s_e8 * CE[idxE[:, k]] for k in range(3)], axis=1)
        dt_dec = time.perf_counter() - t0
        m = eval_metrics(W[:N], Xsub, Y, Q, signs[:N], H)
        m["enc_us"] = dt / N * 1e6
        m["dec_us"] = dt_dec / N * 1e6
        m["proxy_emp"] = empirical_proxy(Xsub, Y, Q, seed=emp_seed)
        res["E8_2bit"] = Y
        met["E8_2bit"] = m
        if leech is not None:
            (Xh3, Xh2, use2, enc_pure_us, enc_hyb_us,
             dec_pure_us, dec_hyb_us) = leech
            Ypure = Xh3
            Yhyb = np.where(use2[:, None], Xh2, Xh3)
            for name, Y in [("Leech3_pure", Ypure),
                             ("Leech_hybrid23", Yhyb)]:
                m = eval_metrics(W[:N], Xsub, Y, Q, signs[:N], H)
                m["enc_us"] = enc_pure_us if name == "Leech3_pure" else enc_hyb_us
                m["dec_us"] = dec_pure_us if name == "Leech3_pure" else dec_hyb_us
                if name == "Leech_hybrid23":
                    m["shell2_frac"] = float(np.mean(use2))
                m["proxy_emp"] = empirical_proxy(Xsub, Y, Q, seed=emp_seed)
                res[name] = Y
                met[name] = m
        return res, met

    # ------------------------------------------------------------------
    # [5] Unweighted benchmark (alpha=0, Q=I), N=N_MAIN
    # ------------------------------------------------------------------
    log(f"\n[5] UNWEIGHTED CONTROL (alpha=0, Q=I), N_MAIN={N_MAIN}")
    Q0, h0 = make_q("A", 0.0, H)
    assert np.max(np.abs(Q0 - np.eye(D))) < 1e-12
    Xval = X[:256]

    def opt_scales(Xv, Q):
        s_e8, _ = optimize_scale(Xv, Q, CE, 8,
                                   np.linspace(0.85, 1.10, 11))
        s_d4, _ = optimize_scale(Xv, Q, CD, 4,
                                   np.linspace(1.00, 1.30, 11))
        return s_e8, s_d4

    t0 = time.time()
    sE8_0, sD4_0 = opt_scales(Xval, Q0)
    log(f"  optimal global scales on 256 validation blocks: "
        f"E8 s={sE8_0:.4f}, D4 s={sD4_0:.4f} ({time.time()-t0:.2f} s)")
    # unweighted Leech + shell2 (warm up JIT, then time full run)
    _ = leech_unweighted_gain_shape(X[:8], struct, C2h)
    (Yh0, sc3_0, sc2_0, use2_0, A3_0, D3_0, Xh2_0, idx2_0,
     T_STRUCT0, T_SHELL2_0) = leech_unweighted_gain_shape(X, struct, C2h)
    Ypure0 = (D3_0 / 48.0)[:, None] * A3_0.astype(np.float64)
    # codec decode latency on the chosen shell-3 directions
    idx3_codec = encode_many(A3_0, tab["words"], tab["octad_m"],
                              tab["dodecad_m"], tab["msg_to_oct"],
                              tab["msg_to_dod"], tab["triples"],
                              tab["triple_rank"], OFF_B, OFF_C, OFF_D)
    t0 = time.perf_counter()
    A3_dec = decode_many(idx3_codec, tab["words"], tab["octad_m"],
                          tab["dodecad_m"], tab["triples"],
                          OFF_B, OFF_C, OFF_D)
    dt_dec3 = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = np.where(use2_0[:, None], Xh2_0,
                  (D3_0 / 48.0)[:, None] * A3_dec.astype(np.float64))
    dt_dech_extra = time.perf_counter() - t0
    leech0 = (Ypure0, Yh0, use2_0,
               T_STRUCT0 / N_MAIN * 1e6,
               (T_STRUCT0 + T_SHELL2_0) / N_MAIN * 1e6,
               dt_dec3 / N_MAIN * 1e6,
               (dt_dec3 + dt_dech_extra) / N_MAIN * 1e6)
    t0 = time.time()
    res0, met0 = run_all_schemes(X, Q0, sE8_0, sD4_0, leech=leech0)
    log(f"  unweighted benchmark time (incl. Leech): {time.time()-t0:.2f} s; "
        f"Leech3 structured NN {T_STRUCT0/N_MAIN*1e6:.2f} us/block, "
        f"shell2 search {T_SHELL2_0/N_MAIN*1e6:.2f} us/block, "
        f"codec decode {dt_dec3/N_MAIN*1e6:.4f} us/block")
    # cross-check structured decoder vs half-codebook scan on first 128 blocks
    t0 = time.time()
    _, _, sc3_scan, sc2_scan, use2_scan, _, _, _, _ = leech_weighted_gain_shape(
        X[:128], Q0, C3h, C2h, want_xhat=False)
    dt_scan = time.time() - t0
    A3c, D3c = decode_lee_ch3(np.ascontiguousarray(X[:128], dtype=np.float32),
                               S_mat, dodecs, octads, oct_comp)
    sc3_struct = (D3c ** 2) / 48.0
    max_rel = float(np.max(np.abs(sc3_scan - sc3_struct) /
                            np.maximum(sc3_struct, 1e-12)))
    log(f"  cross-check structured decoder vs half-codebook scan on 128 blocks: "
        f"max relative score diff = {max_rel:.3e} "
        f"(scan {dt_scan/128*1e6:.1f} us/block, includes r3 precompute)")

    SCHEMES = ["scalar1_fixed", "scalar1_opt", "scalar1_fp16",
                "scalar2_lm", "scalar2_Qscale", "scalar2_fp16scale",
                "D4_2bit", "E8_2bit", "Leech3_pure", "Leech_hybrid23"]
    BPW_IDX = {"scalar1_fixed": 1.0, "scalar1_opt": 1.0,
                "scalar1_fp16": 1.0,
                "scalar2_lm": 2.0, "scalar2_Qscale": 2.0,
                "scalar2_fp16scale": 2.0,
                "D4_2bit": 2.0, "E8_2bit": 2.0,
                "Leech3_pure": 1.0, "Leech_hybrid23": 25/24}
    BPW_FP16 = {"scalar1_fixed": 1.0, "scalar1_opt": 1.0,
                 "scalar1_fp16": 1.0 + 16/24,
                 "scalar2_lm": 2.0, "scalar2_Qscale": 2.0,
                 "scalar2_fp16scale": 2.0 + 16/24,
                 "D4_2bit": 2.0, "E8_2bit": 2.0,
                 "Leech3_pure": 1.0 + 16/24,
                 "Leech_hybrid23": 25/24 + 16/24}

    def print_table(met, N):
        log(f"  {'scheme':22s} {'bpw_idx':>8s} {'bpw_+fp16':>10s} "
            f"{'SQNR_F':>8s} {'SQNR_H':>8s} {'proxy_H':>10s} "
            f"{'proxy_emp':>10s} {'cos':>8s} "
            f"{'enc_us':>9s} {'dec_us':>9s} {'shell2%':>8s}")
        for name in SCHEMES:
            if name not in met:
                continue
            m = met[name]
            sh2 = (f"{100*m.get('shell2_frac',0):7.3f}%"
                   if "shell2_frac" in m else "      -")
            log(f"  {name:22s} {BPW_IDX[name]:8.4f} {BPW_FP16[name]:10.4f} "
                f"{m['sqnr_f']:8.4f} {m['sqnr_w']:8.4f} {m['proxy']:10.6f} "
                f"{m['proxy_emp']:10.6f} {m['cos']:8.5f} "
                f"{m['enc_us']:9.3f} {m['dec_us']:9.3f} {sh2}")

    def print_gains(met, label):
        def g(a, b):
            return met[a]["sqnr_w"] - met[b]["sqnr_w"]
        log(f"  gains [{label}] (Hessian-weighted SQNR, dB):")
        log(f"    Leech_hybrid23 - Leech3_pure = {g('Leech_hybrid23','Leech3_pure'):+8.4f}")
        log(f"    Leech3_pure - scalar1_opt   = {g('Leech3_pure','scalar1_opt'):+8.4f}")
        log(f"    Leech3_pure - scalar1_fp16  = {g('Leech3_pure','scalar1_fp16'):+8.4f}")
        log(f"    Leech3_pure - scalar1_fixed = {g('Leech3_pure','scalar1_fixed'):+8.4f}")
        log(f"    Leech_hybrid - scalar1_opt  = {g('Leech_hybrid23','scalar1_opt'):+8.4f}")
        log(f"    Leech_hybrid - scalar1_fp16 = {g('Leech_hybrid23','scalar1_fp16'):+8.4f}")
        log(f"    E8_2bit - scalar2_lm        = {g('E8_2bit','scalar2_lm'):+8.4f}")
        log(f"    E8_2bit - D4_2bit           = {g('E8_2bit','D4_2bit'):+8.4f}")
        log(f"    E8_2bit - Leech3_pure       = {g('E8_2bit','Leech3_pure'):+8.4f}")
        log(f"    scalar2_Qscale - scalar2_lm = {g('scalar2_Qscale','scalar2_lm'):+8.4f}")

    log("\n  [5a] Unweighted table (Q=I; proxy_H == proxy_F = MSE/signal)")
    print_table(met0, N_MAIN)
    print_gains(met0, f"Q=I, N={N_MAIN}")
    log("  Note: enc_us/dec_us are wall-clock core quantization/dequantization "
        "times per 24D block; for Leech, enc_us is the exact structured NN and "
        "dec_us is codec index decode (+ dequant).")
    log(f"  Falsification hybrid-pure [Q=I]: hybrid - pure = "
        f"{met0['Leech_hybrid23']['sqnr_w'] - met0['Leech3_pure']['sqnr_w']:+.4f} dB "
        f"({'PASS >= +0.1' if (met0['Leech_hybrid23']['sqnr_w'] - met0['Leech3_pure']['sqnr_w']) >= 0.1 else 'NEGATIVE < +0.1'})")

    # ------------------------------------------------------------------
    # [6] Weighted benchmarks
    # ------------------------------------------------------------------
    log(f"\n[6] HESSIAN-WEIGHTED BENCHMARKS (exact weighted NN, N_WEIGHTED={N_WEIGHTED})")
    log("  Hessian models:")
    log("    Model A: H_orig = diag(h_1..h_24), h_i = i^(-alpha)/mean; Q = "
        "H24 diag(h) H24^T.")
    log("             This is the exact layer-loss Hessian for independent input "
        "channels with variances h_i.")
    log("    Model B: Q = diag(h): literal diagonal Hessian in the post-RHT weight "
        "coordinates.")
    log("             (A Hadamard rotation of an independent-channel Hessian has "
        "uniform diagonal;")
    log("             Model B corresponds to correlated original activations with "
        "covariance H24^T diag(h) H24.)")
    settings = [("A", 0.5), ("A", 1.0), ("A", 2.0),
                ("B", 1.0), ("B", 2.0)]
    for model, alpha in settings:
        Q, h = make_q(model, alpha, H)
        eig = np.linalg.eigvalsh(Q)
        off = Q - np.diag(np.diag(Q))
        log(f"\n  --- Model {model}, alpha={alpha}: h_i = i^(-{alpha})/mean "
            f"(sum h={h.sum():.4f}, h_max/h_min={h.max()/h.min():.2f})")
        log(f"      Q diag: min={np.min(np.diag(Q)):.6f} "
            f"max={np.max(np.diag(Q)):.6f}; eig min={eig.min():.4f} "
            f"max={eig.max():.4f}; max|offdiag|={np.max(np.abs(off)):.4f}")
        t0 = time.time()
        sE8, sD4 = opt_scales(Xval, Q)
        log(f"      optimal global scales: E8 s={sE8:.4f}, D4 s={sD4:.4f} "
            f"({time.time()-t0:.2f} s)")
        Xsub = X[:N_WEIGHTED]
        # weighted exact Leech scan
        t0 = time.time()
        Xh3w, Xh2w, sc3w, sc2w, use2w, idx3w, idx2w, r3w, r2w = \
            leech_weighted_gain_shape(Xsub, Q, C3h, C2h, want_xhat=True)
        dt_leech = time.time() - t0
        # decode latency for weighted Leech: codec decode of chosen shell-3 index
        # (we encode the reconstructed unit directions as integer shell-3 vectors)
        # For pure shell3, reconstruct nearest integer vector from Xh3w:
        # Xh3w = alpha * c, c integer shell3; recover c by scaling by 48/(y.c)
        # Instead, use the index returned by the scan (half-codebook index).
        # Time codec decode of N_WEIGHTED indices (same throughput as all shell3).
        idx_w_codec = np.arange(N_WEIGHTED, dtype=np.int64) % N_SHELL3
        t0 = time.perf_counter()
        _ = decode_many(idx_w_codec, tab["words"], tab["octad_m"],
                         tab["dodecad_m"], tab["triples"], OFF_B, OFF_C, OFF_D)
        dt_dec_w = time.perf_counter() - t0
        t0 = time.perf_counter()
        _ = C2h[idx2w]
        dt_dec_s2 = time.perf_counter() - t0
        leechw = (Xh3w, Xh2w, use2w, dt_leech / N_WEIGHTED * 1e6,
                   dt_leech / N_WEIGHTED * 1e6,
                   dt_dec_w / N_WEIGHTED * 1e6,
                   (dt_dec_w + dt_dec_s2) / N_WEIGHTED * 1e6)
        log(f"      weighted Leech scan: {dt_leech:.3f} s = "
            f"{dt_leech/N_WEIGHTED*1e6:.1f} us/block = "
            f"{N_WEIGHTED/dt_leech:.2f} blocks/s; shell2 chosen "
            f"{int(use2w.sum())}/{N_WEIGHTED} ({100*use2w.mean():.4f}%)")
        res, met = run_all_schemes(Xsub, Q, sE8, sD4, leech=leechw)
        print_table(met, N_WEIGHTED)
        print_gains(met, f"Model {model}, alpha={alpha}, N={N_WEIGHTED}")
        d_hp = (met["Leech_hybrid23"]["sqnr_w"] -
                met["Leech3_pure"]["sqnr_w"])
        log(f"  Falsification hybrid-pure [{model}, alpha={alpha}]: "
            f"{d_hp:+.4f} dB "
            f"({'PASS >= +0.1' if d_hp >= 0.1 else 'NEGATIVE < +0.1'})")
        # finite-sample vs exact expected proxy error
        pe = met["E8_2bit"]
        log(f"  proxy check (E8): expected={pe['proxy']:.6f}, "
            f"empirical(1024 tokens/block)={pe['proxy_emp']:.6f}")

    # ------------------------------------------------------------------
    # [7] Final falsification summary
    # ------------------------------------------------------------------
    log("\n[7] FALSIFICATION SUMMARY")
    d0 = met0["Leech_hybrid23"]["sqnr_w"] - met0["Leech3_pure"]["sqnr_w"]
    log(f"  H4A codec exhaustive bijection: "
        f"{'PASS' if (bad == 0 and badnorm == 0 and cA+cB+cC+cD == N_SHELL3) else 'FAIL'}; "
        f"50k random roundtrip: {'PASS' if (ok_vec == N_RT and ok_idx == N_RT) else 'FAIL'}")
    log(f"  H4B hybrid-pure (Q=I, N={N_MAIN}): {d0:+.4f} dB -> "
        f"{'PASS >= +0.1' if d0 >= 0.1 else 'NEGATIVE < +0.1 (falsified)'}")
    log("  Conclusion: gain-shape per-block scale absorbs the shell-2 vs shell-3 "
        "radial difference; the radial tier only adds 196,560 directions "
        "(+1.172% codebook points), whose ideal log2 size gain is "
        f"{10*math.log10((N_SHELL2+N_SHELL3)/N_SHELL3):.4f} dB, below the +0.1 dB "
        "falsification threshold.")
    log("\nTotal runtime: %.2f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
