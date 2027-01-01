# Round 35 Track 2 — Multi-Gram genus-4 Schottky J8, GL4(Z) invariance, genus-3 Miyawaki alignment, and 3-loop Leech gap

**Date:** 2027-01-01 (Round 35, Track 2).
**Script:** `../experiments/pythagorean_zeta_round35_schottky_miyawaki.py`
**Output:** `../experiments/output_round35_schottky_miyawaki.txt` (exit 0, 196 lines, 208.75 s script-reported).
**Environment:** Python 3.12.3; numpy 2.5.2; numba 0.68.0; fpylll available; sympy available.
**Scope / reuse:** all lattice/root enumerations, the exact root Gram counter and the Leech shell-2 enumeration are reused from `experiments/pythagorean_zeta_round34_genus34_schottky.py`. All counts, Gram matrices, linear solves and ratios use exact integer / `fractions.Fraction` arithmetic. Floating point is used only for LLL reduction of the Leech basis and integer-coordinate shell enumeration, whose norms and inner products are rounded and asserted integral. `/home/raver1975/lean` is read-only and was never touched; all files written are under `/home/raver1975/newmath`.

## 0. Verdict in one box

1. **H2A — four unimodular-inequivalent Gram matrices.** For the integral Gram matrices `G = 2T` of `T_D4`, `T_A4`, `T_{A3⊕A1}`, `T_{A2⊕A2}` (determinants `4, 5, 8, 9`, hence pairwise `GL4(Z)`-inequivalent), exact counts give:

| base | `r_{E8^2}^{(4)}(T4)` | `r_{D16+}^{(4)}(T4)` | difference | difference / 5,160,960 | published `a(T4, J8)` |
|---|---:|---:|---:|---:|---:|
| `T_D4` | 7,257,600 | 2,096,640 | 5,160,960 | 1 | 1 |
| `T_A4` | 11,612,160 | 16,773,120 | −5,160,960 | −1 | −1 |
| `T_{A3⊕A1}` | 203,212,800 | 192,890,880 | 10,321,920 | 2 | 2 |
| `T_{A2⊕A2}` | 399,974,400 | 369,008,640 | 30,965,760 | 6 | 6 |

   Additional checks `T_{A2⊕2A1}` and `T_{A1^4}` give ratios `−12` and `40`, matching `{D4:1, A4:−1, A3+A1:2, 2A2:6, 2A1+A2:−12, 1_4:40}` of Cléry–van der Geer. This is exactly Igusa's classical Schottky form
   `5,160,960 J8 = Θ_{E8⊕E8}^{(4)} − Θ_{D16+}^{(4)}`, with `5,160,960 = 2^14 · 3^2 · 5 · 7`.

2. **H2A — exact GL4(Z) invariance confirmed (0 failures).** 16 random unimodular `U ∈ GL4(Z)` (det `+1` and `−1`, with three `[2,2,2,4]`-diagonal transforms and one non-monomial all-root transform per base Gram matrix) were applied as `G ↦ G' = U^T G U`. For every one of the 16 tests, both counts and their difference were unchanged:
   - `r_{E8^2}^{(4)}(G') = r_{E8^2}^{(4)}(G)` (16/16),
   - `r_{D16+}^{(4)}(G') = r_{D16+}^{(4)}(G)` (16/16),
   - `(r_{E8^2}−r_{D16+})(G') = (r_{E8^2}−r_{D16+})(G)` (16/16).
   The non-root-shell tests have diagonal `[2,2,2,4]`, i.e. one vector of norm² 4 in the D4/A4/A3+A1/A2+A2 root lattice; these are genuinely outside the root-basis automorphism group of the simple-root Gram matrix.

3. **H2A — genus ≤ 3 vanishing confirmed; no bug flagged.** All 33 core root-shell Gram matrices (`g=1: 1`, `g=2: 5`, `g=3: 27`) give `r_{E8^2}^{(g)}(T) − r_{D16+}^{(g)}(T) = 0`. This agrees with `S_8(Sp_2(Z)) = S_8(Sp_4(Z)) = S_8(Sp_6(Z)) = {0}` and the common constant term 1.

4. **H2B — Niemeier genus-3 counts and Miyawaki alignment exact.** On `T3 = A3, A2⊕A1, A1^⊕3` the counts on `E8^3, D24+, D12^2, Λ24` recover the Nagaoka–Takemori/Miyawaki table exactly: `(Y12,X12,F12) = (1,1,1), (7674,84,18), (114476,1132,164)`. Every pairwise difference among the four named lattices has nonzero genus-1 theta and is therefore not a multiple of the cusp form `F12`. The exact pure-`F12` combination is
   `253 Θ_{E8^3}^{(3)} − 55 Θ_{D24+}^{(3)} − 230 Θ_{D12^2}^{(3)} + 32 Θ_{Λ24}^{(3)} = −46,632,960 F12 = −46,632,960 · [1, 18, 164]`
   at `A3, A2⊕A1, A1^⊕3`, i.e. exact alignment with the 1-dimensional `S12(Sp6(Z)) = C F12`.

5. **H2B — 3-loop Leech spectral gap is exactly 32.** Over all positive-definite `T3` with `r_{Λ24}^{(3)}(T3) > 0`,
   `min det(2T3) = 32`, attained at `T3 = [[2,1,1],[1,2,1],[1,1,2]]` (`2T3 = [[4,2,2],[2,4,2],[2,2,4]]`), where `r_{Λ24}^{(3)} = 805,620,816,000`. All reduced candidate classes of determinant `< 32` (det 20 and det 24) have exact Leech coefficient `0`. Root-bearing Niemeier lattices have minimum `det(2T3) = 4` (at `A3`), so Leech's minimal genus-3 determinant is `32 = 8 · 4` times the rootful minimum (genus-2 analogue was `12` vs `3`, ratio 4).

## 1. Conventions and lattice constructions

For an even lattice `L` and half-integral symmetric `g×g` matrix `T`,
`r_L^{(g)}(T) = #{(v1,...,vg) ∈ L^g : (v_i·v_j) = (2T)_{ij}}`,
the coefficient of `q^T` in `Θ_L^{(g)}(Ω) = Σ_{(v_i)} exp(π i tr(Gram(v) Ω))`, with `q^T = exp(2π i tr(T Ω))`.
Thus `G = 2T` is the integral Gram matrix of the ordered tuple; `det(2T) = det(G)`. Root-shell matrices have `diag(G)=2` and off-diagonal entries in `{−2,−1,0,1,2}`. Root vectors are stored as exact integer `w = 2v`; all inner products are `(w·w')/4` with exact divisibility assertions.

**Rank-16 lattices.**
- `E8` roots: 240, `E8^2 = E8 ⊕ E8` roots: 480. Shell 2 (`v²=4`): `E8` has 2160 vectors; `E8^2` has `2160·2 + 240·240 = 61,920`.
- `D16+ = D16 ∪ (D16 + (1/2)^16)` roots: 480. With `w=2v`, `D16+ = {w ∈ Z^16 : all w_i same parity, Σw_i ≡ 0 mod 4}`. Shell 2 has 61,920 vectors in three `W(D16)`-orbits: `w=±4e_i` (32), `w=±2` on a 4-subset (C(16,4)·16 = 29,120), and spinor `(±1)^16` with an even number of minus signs (32,768).
- Orbit sizes were verified by explicit BFS in the script: `W(E8)` on E8 shell 2 visits 2160/2160; `W(D16)` on the three D16+ shell-2 types visits 32, 29,120 and 32,768 respectively. `W(E8)^2 ⋊ S2` gives E8² orbits of sizes 2160, 2160, 57,600.

**Rank-24 Niemeier lattices.** Exact roots from Round 34:
- `E8^3`: 720 roots; `D24+`: 1104 roots; `A24`: 600 roots; `D12^2`: 528 roots; `Λ24`: 0 roots (Leech minimum norm² is 4; shell 2 has 196,560 vectors, shell 3 has 16,773,120 vectors).
- Genus-1 theta constants: `Θ_L = E4^3 + c_L Δ`, with `c_L = r_L(1) − 720`: `E8^3:0`, `D24+:384`, `A24:−120`, `D12^2:−192`, `Λ24:−720`.

## 2. H2A — Gram matrices, Schottky coefficients and GL4(Z) invariance

### 2.1 The four Gram matrices and positive definiteness

The matrices are listed as `G = 2T` (integer Gram matrices); the half-integral Fourier index is `T = G/2`.

| base | `G = 2T` | det | leading principal minors | positive definite |
|---|---|---:|---|---|
| `T_D4` | `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]` | 4 | `2,3,4,4` | yes |
| `T_A4` | `[[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]]` | 5 | `2,3,4,5` | yes |
| `T_{A3⊕A1}` | `[[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,2]]` | 8 | `2,3,4,8` | yes |
| `T_{A2⊕A2}` | `[[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]]` | 9 | `2,3,6,9` | yes |

The determinants `4, 5, 8, 9` are pairwise distinct, so the four matrices are pairwise `GL4(Z)`-inequivalent (since `det(U^T G U) = det(U)^2 det(G) = det(G)`).

### 2.2 Exact genus-4 counts and Igusa J8 ratios

Using `r_{E8^2}^{(4)}` and `r_{D16+}^{(4)}` from the exact Round-34 root bitmask backtracking (plus shell-2 extension for the GL4(Z) tests below):

| name | `G = 2T` | `r_{E8^2}^{(4)}` | `r_{D16+}^{(4)}` | difference | difference/5,160,960 |
|---|---|---:|---:|---:|---:|
| D4 | `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]` | 7,257,600 | 2,096,640 | 5,160,960 | 1 |
| A4 | `[[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]]` | 11,612,160 | 16,773,120 | −5,160,960 | −1 |
| A3+A1 | `[[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,2]]` | 203,212,800 | 192,890,880 | 10,321,920 | 2 |
| A2+A2 | `[[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]]` | 399,974,400 | 369,008,640 | 30,965,760 | 6 |
| A2+2A1 | `[[2,-1,0,0],[-1,2,0,0],[0,0,2,0],[0,0,0,2]]` | 1,799,884,800 | 1,861,816,320 | −61,931,520 | −12 |
| A1^4 | `[[2,0,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,2]]` | 9,064,742,400 | 8,858,304,000 | 206,438,400 | 40 |

Igusa identity: `5,160,960 J8 = Θ_{E8^2}^{(4)} − Θ_{D16+}^{(4)}`, `5,160,960 = 2^14·3^2·5·7`. Constant term `1−1 = 0` (cusp form); the leading D4 coefficient is nonzero; all six ratios match the published Cléry–van der Geer table. Thus the computation is consistent with `dim S8(Sp8(Z)) = 1` and `J8` the generator in this normalization.

### 2.3 Genus ≤ 3 vanishing falsification check

`g=1`: 1 matrix `[[2]]`, difference 0. `g=2`: all 5 matrices `[[2,b],[b,2]]`, `b ∈ {−2,−1,0,1,2}`, all differences 0. `g=3`: all 27 matrices `[[2,a,b],[a,2,c],[b,c,2]]`, `(a,b,c) ∈ {−1,0,1}^3`, all differences 0. Total tested 33, nonzero differences 0. (Round 34 additionally tested all 125 g=3 matrices with off-diagonal in `{−2..2}`.)

### 2.4 GL4(Z) invariance — method and full results

For `U ∈ GL4(Z)`, `G' = U^T G U`. The map `(v_1,...,v_4) ↦ (w_1,...,w_4)` with `w_i = Σ_j U_{ji} v_j` is a bijection between tuples of Gram `G` and tuples of Gram `G'`; hence `r_L(G') = r_L(G)` exactly. Random `U` were generated by random products of 1–4 elementary operations (column additions with `±1`, coordinate swaps, sign changes); exact `det(U) = ±1` was verified.

Counting at `G'`:
- If `G'` has diagonal `[2,2,2,2]`, the Round-34 root bitmask counter is used.
- If `G'` has diagonal `[2,2,2,4]`, the unique norm-4 vector is placed in slot 0 and we sum `r_L^{(4)} = Σ_{s ∈ S_4(L)} #{root triples with prescribed Gram and dots to s}`, using the exact `W(E8)^2⋊S2` or `W(D16)`-orbits of shell 2 listed in §1. Sampling additional shell-2 vectors in each orbit confirmed constancy (0 mismatches); the orbit sizes sum to 61,920.

All 16 random tests (4 per base matrix; first three have `diag(G')=[2,2,2,4]`, last is a non-monomial all-root transform with `diag(G')=[2,2,2,2]`):

| base | trial | det U | `diag(G')` | `G' = U^T G U` | `r_{E8^2}` | `r_{D16+}` | diff | invariant |
|---|---:|---:|---|---|---:|---:|---:|---|
| D4 | 0 | +1 | [2,2,2,4] | `[[2,1,0,0],[1,2,-1,-2],[0,-1,2,2],[0,-2,2,4]]` | 7,257,600 | 2,096,640 | 5,160,960 | True |
| D4 | 1 | −1 | [2,2,2,4] | `[[2,-1,0,0],[-1,2,0,-1],[0,0,4,-2],[0,-1,-2,2]]` | 7,257,600 | 2,096,640 | 5,160,960 | True |
| D4 | 2 | −1 | [2,2,2,4] | `[[2,-1,-2,-1],[-1,2,2,0],[-2,2,4,0],[-1,0,0,2]]` | 7,257,600 | 2,096,640 | 5,160,960 | True |
| D4 | 3 | +1 | [2,2,2,2] | `[[2,-1,-1,0],[-1,2,1,-1],[-1,1,2,-1],[0,-1,-1,2]]` | 7,257,600 | 2,096,640 | 5,160,960 | True |
| A4 | 0 | +1 | [2,2,2,4] | `[[2,-1,0,1],[-1,2,-1,-2],[0,-1,2,0],[1,-2,0,4]]` | 11,612,160 | 16,773,120 | −5,160,960 | True |
| A4 | 1 | −1 | [2,2,2,4] | `[[2,-1,0,0],[-1,2,-1,-2],[0,-1,2,1],[0,-2,1,4]]` | 11,612,160 | 16,773,120 | −5,160,960 | True |
| A4 | 2 | −1 | [2,2,2,4] | `[[4,-2,0,1],[-2,2,-1,-1],[0,-1,2,0],[1,-1,0,2]]` | 11,612,160 | 16,773,120 | −5,160,960 | True |
| A4 | 3 | +1 | [2,2,2,2] | `[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,1],[0,-1,1,2]]` | 11,612,160 | 16,773,120 | −5,160,960 | True |
| A3+A1 | 0 | −1 | [2,2,2,4] | `[[2,1,0,0],[1,2,1,-1],[0,1,2,-2],[0,-1,-2,4]]` | 203,212,800 | 192,890,880 | 10,321,920 | True |
| A3+A1 | 1 | −1 | [2,2,2,4] | `[[4,-2,0,0],[-2,2,-1,0],[0,-1,2,0],[0,0,0,2]]` | 203,212,800 | 192,890,880 | 10,321,920 | True |
| A3+A1 | 2 | +1 | [2,2,2,4] | `[[2,-1,0,0],[-1,2,-1,0],[0,-1,4,-2],[0,0,-2,2]]` | 203,212,800 | 192,890,880 | 10,321,920 | True |
| A3+A1 | 3 | −1 | [2,2,2,2] | `[[2,0,0,0],[0,2,-1,1],[0,-1,2,-1],[0,1,-1,2]]` | 203,212,800 | 192,890,880 | 10,321,920 | True |
| A2+A2 | 0 | −1 | [2,2,2,4] | `[[2,-1,-1,0],[-1,2,2,0],[-1,2,4,-1],[0,0,-1,2]]` | 399,974,400 | 369,008,640 | 30,965,760 | True |
| A2+A2 | 1 | −1 | [2,2,2,4] | `[[2,0,-1,2],[0,2,0,-1],[-1,0,2,-1],[2,-1,-1,4]]` | 399,974,400 | 369,008,640 | 30,965,760 | True |
| A2+A2 | 2 | +1 | [2,2,2,4] | `[[2,0,-1,0],[0,2,-2,-1],[-1,-2,4,1],[0,-1,1,2]]` | 399,974,400 | 369,008,640 | 30,965,760 | True |
| A2+A2 | 3 | +1 | [2,2,2,2] | `[[2,-1,0,0],[-1,2,0,0],[0,0,2,1],[0,0,1,2]]` | 399,974,400 | 369,008,640 | 30,965,760 | True |

The exact `U` matrices are printed in the output lines 58–76 (one line per test). Summary: `GL4(Z) invariance: tested=16, failures=0`. Falsification status: **PASS** (no invariance failure).

## 3. H2B — Niemeier genus-3 differences, Miyawaki F12 and Leech gap

### 3.1 Exact root-shell genus-3 counts

All matrices are `G = 2T3` with diagonal 2 (root-shell). `Λ24` is rootless, so its column is exactly 0.

| `T3` label | `G = 2T3` | E8^3 | D24+ | A24 | D12^2 | Λ24 |
|---|---|---:|---:|---:|---:|---:|
| A3 Cartan | `[[2,-1,0],[-1,2,-1],[0,-1,2]]` | 1,088,640 | 4,177,536 | 607,200 | 401,280 | 0 |
| A3 alt (N0) | `[[2,1,1],[1,2,1],[1,1,2]]` | 1,088,640 | 4,177,536 | 607,200 | 401,280 | 0 |
| A2+A1 | `[[2,-1,0],[-1,2,0],[0,0,2]]` | 22,256,640 | 81,607,680 | 12,751,200 | 8,616,960 | 0 |
| A2+A1 alt | `[[2,1,0],[1,2,0],[0,0,2]]` | 22,256,640 | 81,607,680 | 12,751,200 | 8,616,960 | 0 |
| A1^3 | `[[2,0,0],[0,2,0],[0,0,2]]` | 219,024,000 | 781,393,536 | 127,512,000 | 87,322,752 | 0 |

The two sign conventions for A3 and for A2⊕A1 give identical counts on every lattice (`A3 equal: True; A2+A1 equal: True`). These reproduce Nagaoka–Takemori Table 7 (`D24+`: `4,177,536; 81,607,680; 781,393,536`) and Round 34 exactly.

### 3.2 Pairwise 3×3 Gram differences

Pairwise differences `r_L^{(3)}(T3) − r_M^{(3)}(T3)` at the three `T3`:

| pair | root counts | genus-1 theta difference | diff(A3) | diff(A2+A1) | diff(A1^3) |
|---|---|---:|---:|---:|---:|
| E8^3 − D24+ | 720, 1104 | −384 Δ | −3,088,896 | −59,351,040 | −562,369,536 |
| E8^3 − D12^2 | 720, 528 | 192 Δ | 687,360 | 13,639,680 | 131,701,248 |
| E8^3 − Λ24 | 720, 0 | 720 Δ | 1,088,640 | 22,256,640 | 219,024,000 |
| D24+ − D12^2 | 1104, 528 | 576 Δ | 3,776,256 | 72,990,720 | 694,070,784 |
| D24+ − Λ24 | 1104, 0 | 1104 Δ | 4,177,536 | 81,607,680 | 781,393,536 |
| D12^2 − Λ24 | 528, 0 | 528 Δ | 401,280 | 8,616,960 | 87,322,752 |

None of the six pairwise differences is a scalar multiple of `F12`: every one has nonzero genus-1 theta (the root counts differ), while `F12` is a genus-3 cusp form with zero genus-1 theta (`Φ(F12)=0`). This confirms and extends the Round-34 caveat.

### 3.3 Exact Nagaoka–Takemori decomposition and pure-F12 combination

Nagaoka–Takemori (arXiv:1504.06715, Theorem 6, Remark 1):
`Θ_L^{(3)} = E4^{(3)3} + c0(h) Y12^{(3)} + c1(h) X12^{(3)} + c2(h) F12^{(3)}`,
`c0(h)=24h−720`, `c1(h)=48(h−30)^2`, `c2(h)=24(h−30)(2h²+48h+1571)`, with Coxeter numbers `E8^3:30`, `D24+:46`, `A24:25`, `D12^2:22`, `Λ24:0`.

Exact rational solve using `E8^3` as `E4^{(3)3}` and `D24+, A24, D12^2` at each `T3`:

| T3 | recovered `(Y12,X12,F12)` | published Miyawaki table |
|---|---|---|
| A3 alt (N0) | `(1, 1, 1)` | `(1, 1, 1)` |
| A2+A1 alt | `(7674, 84, 18)` | `(7674, 84, 18)` |
| A1^3 | `(114476, 1132, 164)` | `(114476, 1132, 164)` |

Exact match: **True**. Since `S12(Sp6(Z)) = C F12` is 1-dimensional, the pure-`F12` combination is obtained by solving the 3 linear conditions (kill `E4^3`, `Y12`, `X12`) on the four named Niemeier lattices:

`253 Θ_{E8^3}^{(3)} − 55 Θ_{D24+}^{(3)} − 230 Θ_{D12^2}^{(3)} + 32 Θ_{Λ24}^{(3)}`.

| T3 | value | value / (−46,632,960) | `F12(T3)` |
|---|---:|---:|---:|
| A3 alt (N0) | −46,632,960 | 1 | 1 |
| A2+A1 alt | −839,393,280 | 18 | 18 |
| A1^3 | −7,647,805,440 | 164 | 164 |

Thus this combination is `−46,632,960 F12`, exact alignment with the unique normalized Miyawaki cusp form. For comparison, the Round-34 genus-1-cancelling combination `F = 15 D24+ − 23 E8^3 + 8 Λ24` gives `F(T3)/529,920 = X12 + 70 F12 = 71, 1344, 12612`; its Siegel operator is `529,920 χ12` (genus 2), not zero, so it is not itself in `S12(Sp6(Z))`, but its cuspidal part is `37,094,400 F12`.

### 3.4 3-loop Leech spectral gap

Target:
`min { det(2T3) : T3 > 0, r_{Λ24}^{(3)}(T3) > 0 }`.
Since `Λ24` has minimum squared norm 4, every nonzero vector has `G_ii = 2T_ii ≥ 4` and even. Every positive-definite integral Gram matrix is `GL3(Z)`-equivalent to a Minkowski-reduced one with `A=g11 ≤ B=g22 ≤ C=g33`, `|a|=|g12| ≤ A/2`, `|b|=|g13| ≤ A/2`, `|c|=|g23| ≤ B/2`; reduction preserves `det(G)` and the count `r`, and all reduced basis vectors are nonzero Leech vectors, so all diagonal entries remain ≥4.

**Completeness of the small-determinant search.**
- For `G = [[A,a,b],[a,B,c],[b,c,C]]`,
  `det(G) = (AB − a²) C + 2abc − A c² − B b²`.
- Using `|a|,|b| ≤ A/2`, `|c| ≤ B/2`, `C ≥ B`:
  `det(G) ≥ (3/4) A B (B − A)`.
  If `B > A`, then with even `A ≥ 4, B ≥ 6` this gives `det(G) ≥ (3/4)·4·6·2 = 36 > 31`.
  Hence any positive-definite reduced matrix with `det(G) < 32` must have `A = B = 4`.
- With `A=B=4`, `a,b,c ∈ {−2,−1,0,1,2}` and even `C ≥ 4`, direct enumeration gives exactly:
  - `det 20`: `C=4`, sign/permutation class `(a,b,c)=(−2,−2,−1)`, 12 reduced matrices;
  - `det 24`: `C=6`, sign/permutation class `(a,b,c)=(−2,−2,−2)`, 4 reduced matrices.
  No other positive determinant below 32 occurs. The script enumerates all 16 reduced matrices and verifies they fall into these two sign/permutation classes (`All reduced det<32 equivalent to rep20/rep24: True`).

**Exact Leech coefficients.**
- `Λ24` shell-2 enumeration: `196,560` vectors; inner-product histogram `{−4:1, −2:4600, −1:47104, 0:93150, 1:47104, 2:4600, 4:1}`.
- `rep20 = [[4,-2,-2],[-2,4,-1],[-2,-1,4]]` (det 20): `r_{Λ24}^{(3)} = 0` (Co0 pair-transitivity `v1·v2 = −2`, sample constancy 0 mismatches).
- `rep24 = [[4,-2,-2],[-2,4,-2],[-2,-2,6]]` (det 24; norms 4,4,6 and pairings `−2,−2,−2`): `r_{Λ24}^{(3)} = 0`. The coefficient was computed by exact integer-coordinate shell-3 enumeration: shell-3 total was `16,773,120` (matches the theta coefficient), and the number of `v3` with `v1·v2 = −2`, `v1·v3 = −2`, `v2·v3 = −2` is `0`. By Co0 pair-transitivity on shell-2 pairs with fixed inner product, this applies to all sign/permutation equivalents.
- `rep32 = [[4,2,2],[2,4,2],[2,2,4]]` (det 32, `T3 = [[2,1,1],[1,2,1],[1,1,2]]`): `r_{Λ24}^{(3)} = 805,620,816,000 > 0` (per fixed `v2`: 891; sample constancy 0 mismatches).

Therefore the **3-loop Leech spectral gap is exactly `32`**, attained at `T3=[[2,1,1],[1,2,1],[1,1,2]]` (and sign/permutation equivalents).

**Comparison with root-bearing Niemeier lattices.** Root vectors have norm² 2, so reduced Gram matrices have even diagonal `≥2`. The determinant of an even-diagonal integral 3×3 symmetric matrix is even; the same reduction argument shows determinant 2 is impossible (for `A=B=2`, direct check gives positive determinants `4, 6, 8`; if `B>A`, the bound gives `≥12`). Hence the minimum positive determinant is `4`, attained at the A3 Cartan matrix `[[2,-1,0],[-1,2,-1],[0,-1,2]]` (and the sign-conjugate `N0` Gram `[[2,1,1],[1,2,1],[1,1,2]]`). Counts at A3: `E8^3 = 1,088,640`, `D24+ = 4,177,536`, `A24 = 607,200`, `D12^2 = 401,280`. Thus:
- root-bearing tested Niemeier lattices: minimum `det(2T3) = 4`;
- Leech `Λ24`: minimum `det(2T3) = 32`;
- ratio `32/4 = 8` (contrast with genus 2: Leech 12 vs rootful 3, ratio 4).

## 4. Corrections, clarifications and caveats

1. **Convention clarification (not a bug in the results).** In Round 34's output the column labelled `T (half-integral; upper triangular shown)` displayed labels such as `N0 [1 1 1;1 1 1]` next to `Gram=2T=[[2,1,1],[1,2,1],[1,1,2]]`. In this report we avoid ambiguity by always specifying the integer Gram matrix `G = 2T` explicitly. In particular:
   - genus-3 `A3` is `G = [[2,-1,0],[-1,2,-1],[0,-1,2]]` (or its sign-conjugate `[[2,1,1],[1,2,1],[1,1,2]]`);
   - the Leech minimizer is `G = [[4,2,2],[2,4,2],[2,2,4]]`, i.e. `T3 = G/2 = [[2,1,1],[1,2,1],[1,1,2]]`, `det(2T3)=32`.
2. **Pairwise vs combination alignment.** The four named Niemeier lattices have distinct genus-1 theta series (`c_L = 0, 384, −192, −720` for `E8^3, D24+, D12^2, Λ24`). Therefore no pairwise difference is in the cuspidal space `S12(Sp6(Z))`; the exact Miyawaki alignment requires the four-lattice pure-`F12` combination `253 E8^3 − 55 D24+ − 230 D12^2 + 32 Λ24 = −46,632,960 F12`. This is a clarification/correction to any reading of “Gram-matrix differences” as pairwise differences landing in `S12`.
3. **Leech determinant gap.** The minimum is **32**, attained at a Gram matrix with all three vectors of norm² 4 and pairwise inner products `2` (equivalently `T3` with diagonal 2, off-diagonal 1). Candidate determinant-20 and determinant-24 Gram matrices are excluded exactly (`r=0`). The naive guess `det(2·2I3)=64` is not minimal; the naive guess `det 8` (A1^3 roots) applies only to root-bearing lattices.
4. **Leech transitivity input.** For shell 2 the script uses classical `Co0` transitivity on ordered pairs with fixed inner product (as in Round 34), with random sample constancy checks (0 mismatches). The shell-3 count for the det-24 exclusion is a direct enumeration over all 16,773,120 shell-3 vectors (total verified), so it does not use any orbit assumption beyond the pair-transitivity of the fixed shell-2 pair class.
5. **Random GL4(Z) test scope.** GL4(Z) invariance is a theorem for all `U`, and we verified 16 explicit random `U` (det ±1) including 12 with diagonal pattern `[2,2,2,4]` outside the root-basis automorphism group. The all-root tests were restricted to non-monomial `U`; exact `U` matrices are printed in the output lines 58–76.

## 5. Exact / proved vs. numerical vs. feasibility

**Exact / symbolic.**
- All root systems and shell vectors are exact integer coordinates; all inner products are exact integer divisions by 4 with divisibility assertions.
- All genus-4 counts in §2.2, all genus-3 counts in §3.1, all 16 random-`U` counts in §2.4, and all Leech shell-2 counts in §3.4 are exact integer counts. The one-vector-norm-4 GL4(Z) counts use exact orbit sizes verified by BFS (`W(E8)` 2160 and `W(D16)` 32/29120/32768).
- Exact linear solve for `(Y12,X12,F12)` over `Fraction`; exact ratios and exact equality of the pure-`F12` combination.
- Exact completeness proof for determinant `<32` uses the Minkowski-reduced bound `det ≥ (3/4) A B (B−A)` and finite enumeration of `A=B=4` (`det 20, 24` only).

**Numerical only.**
- LLL reduction of the 24×24 Leech basis (fpylll) and the integer-coordinate shell-2/shell-3 enumeration, with norms/inner products rounded and asserted integral. Shell-2 count `196,560` and shell-3 count `16,773,120` match the exact theta series of `Λ24`.

**Not claimed / none found.** No GL4(Z) invariance failure and no `g≤3` vanishing discrepancy was found. The theta-series values are classical modular-form coefficients; the new content is the exact multi-Gram invariance verification and the exact genus-3 determinant gap computation.

## 6. Output map and reproduce

Output file `experiments/output_round35_schottky_miyawaki.txt` (196 lines):
- lines 1–12: header, conventions, read-only note;
- lines 14–24: H2A orbit certification (`W(E8)` and `W(D16)` BFS);
- lines 26–32: the four Gram matrices, determinants, positive definiteness, inequivalence;
- lines 34–47: H2A genus-4 counts and Igusa J8 ratios;
- lines 49–52: H2A `g≤3` vanishing check (33 matrices, 0 differences);
- lines 54–80: H2A random GL4(Z) invariance tests (16 tests, 0 failures);
- lines 81–91: H2B root counts and genus-1 constants;
- lines 92–102: H2B genus-3 root-shell count table;
- lines 103–113: H2B pairwise differences;
- lines 115–136: H2B Nagaoka–Takemori decomposition, Miyawaki table, pure-F12 and Round-34 combinations;
- lines 137–179: H2B Leech determinant gap enumeration, shell-2/shell-3 counts, rootful comparison;
- lines 180–196: verdicts, falsification summary, runtime.

Reproduce:
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round35_schottky_miyawaki.py \
  > experiments/output_round35_schottky_miyawaki.txt
```
The recorded run exited 0 in 208.75 s script-reported time with 196 output lines.
