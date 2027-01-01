# Round 33 Track 4 — Genus-2 extension of the Narain CFT / sphere-packing equivalence (H4A, H4B)

**Date:** 2026-12-31 (Round 33, Track 4).
**Script:** `../experiments/pythagorean_zeta_round33_genus2_narain.py`
**Output:** `../experiments/output_round33_genus2_narain.txt` (exit 0, 196 lines, 7.95 s script-reported; 8.77 s wall clock).
**Environment:** Python 3.12.3; numpy 2.5.2; numba 0.68.0; fpylll True; sympy 1.13.1.
**Scope:** exact integer/Fraction arithmetic for all lattice theta coefficients, theta-constant polynomials, Hecke operators and binomial q-expansions. Floating point is used only for the Leech basis LLL (fpylll present) and the integer-coordinate shell enumeration; every stored Leech vector is asserted to have integer coordinates and squared norm 32 exactly. `/home/raver1975/lean` is read-only and was never touched; all files written are under `/home/raver1975/newmath`.

## 0. Verdict in one box

1. **H4A coefficients computed exactly** for all 29 half-integral PSD `T=[[a,b/2],[b/2,c]]` with `0<=a,c<=2` (20 positive definite) on five 24-dimensional Niemeier lattices: `E8^3`, `D24+`, the Niemeier lattice with root system `D12^2`, the Leech lattice `Lambda24`, and the genus-1-isospectral partner `D16+ + E8`. Exact root counts and genus-1 theta constants `c_L` in `theta_L=E4^3+c_L Delta` are:
   - `E8^3`: `r(1)=720`, `r(2)=179280`, `c_L=0`;
   - `D24+`: `r(1)=1104`, `r(2)=170064`, `c_L=384`;
   - `D12^2` Niemeier: `r(1)=528`, `r(2)=183888`, `c_L=-192`;
   - `Lambda24`: `r(1)=0`, `r(2)=196560`, `c_L=-720`;
   - `D16+ + E8`: `r(1)=720`, `r(2)=179280`, `c_L=0`.
2. **Pairwise-difference statement is vacuous for the four lattices named in the directive, and the only tested pair that IS genus-1-isospectral has zero difference.** `E8^3`, `D24+`, `D12^2`, `Lambda24` have root counts `720, 1104, 528, 0`, all distinct. Every pairwise difference among them has Siegel operator `(r_L(1)-r_M(1)) Delta != 0`, so none is a scalar multiple of the cuspidal form `chi_12` (explicitly, at `T=(0,0,1)`, `chi_12=0` while the differences are `±192, ±384, ±528, ±720, ±1104`). Adding `D16+ + E8` gives the one isospectral pair `{E8^3, D16+ + E8}` (both `theta=E4^3`); its genus-2 difference is identically `0` on all 29 `T`, i.e. the scalar is `0` (consistent with `S_8(Sp4(Z))=0`).
3. **A nonzero multiple of `chi_12` is obtained by genus-1-cancelling linear combinations, not by a pairwise difference.** On all 29 `T`:
   - `F = 15 Theta_{D24+} - 23 Theta_{E8^3} + 8 Theta_{Lambda24} = 529920 * chi_12` (ratio set `{'529920'}`, 0 mismatches);
   - `G = 11 Theta_{E8^3} - 15 Theta_{D12^2} + 4 Theta_{Lambda24} = 126720 * chi_12` (ratio set `{'126720'}`, 0 mismatches).
4. **Saito-Kurokawa audit: the directive formula `lambda_{chi_12}(T(p)) = tau(p) + p^{11} + p^{10}` is FALSE.** The true formula is `lambda_{SK(f)}(T(p)) = a_p(f) + p^{11} + p^{10}` with `f = E4*E6*Delta` of weight 22: `a_2=-288`, `a_3=-128844`, giving `-288+2048+1024=2784` and `-128844+177147+59049=107352`. The directive's `tau(2)+2^11+2^10 = -24+3072 = 3048 != 2784` and `tau(3)+3^11+3^10 = 252+236196 = 236448 != 107352`. Analogously `chi_10` is the SK lift of the weight-18 form `E6*Delta` (`a_2=-528`, `a_3=-4284`), giving `240` and `21960`, not a lift of `Delta`.
5. **H4B confirmed, with a correction to the guidance's guessed determinant.** Leech uniquely maximizes the minimal genus-2 Gram determinant among the tested lattices: `min det(2T) = 12` at `T=[[2,±1],[±1,2]]` (`(a,b,c)=(2,±2,2)`), where `r_{Lambda24}^{(2)}(T)=196560*4600=904176000`. Rootful tested lattices have minimum `3` at `(1,±1,1)`. The general sharp bound is `det(2T) >= 3 (mu(L)/2)^2`, where `mu(L)` is the squared minimum norm (`mu=2` rootful, `mu=4` Leech): `3` and `12`, respectively. The minimum is **not** 16 at `T=2I`; shell-2 Leech vectors of inner product `±2` give `det(2T)=4*2*2-2^2=12`.

## 1. H4A — definitions, lattice constructions and exact genus-1 data

For an even lattice `L`,
`r_L^{(2)}(T) = #{(v1,v2) in L^2 : v1^2/2=a, v1.v2=b, v2^2/2=c}`, with `T=[[a,b/2],[b/2,c]]`; this is the coefficient of `q^a r^b s^c` in
`Theta_L^{(2)}(Omega) = sum_{(v1,v2)} exp(pi i (v1^2 Omega11 + 2 v1.v2 Omega12 + v2^2 Omega22))`.
Equivalently `2T=[[2a,b],[b,2c]]` is the Gram matrix of `(v1,v2)` and `det(2T)=4ac-b^2`.

All rank-24 even unimodular lattices have genus-1 theta `theta_L = E4^3 + c_L Delta` with `c_L = r_L(1)-720`, because `theta_{E8}=E4` and `theta_{E8^3}=E4^3` has `q`-coefficient 720 while `Delta=q-24q^2+...`. Genus-1-isospectral means exactly equal `r_L(1)` (equivalently equal `c_L`); the `q^2` check is `r_L(2)=179280-24 c_L`.

Constructions and exact computations:
- **E8** (`8D`): direct shell enumeration `n=1..3` gave `240, 2160, 6720`, matching `240 sigma_3(n)`; pair counts use `W(E8)`-transitivity on each shell, with alternate representatives giving 0 orbit mismatches. `E8^3` is the triple convolution of the `E8` genus-2 coefficients.
- **D24+**: `D24 union (D24+(1/2)^24)`; exact 24-coordinate dynamic program in `w=2v` tracking `(|w1|^2,|w2|^2,w1.w2,sum w1 mod 4,sum w2 mod 4)` over the four even/odd parity sectors (Round 32 method).
- **D12^2 Niemeier**: root lattice `D12^2` has discriminant group `(Z/2)^4`; the even unimodular overlattice is the order-4 glue generated by `(v,s)` and `(s,v)`, where `v=(1,0,...,0)` and `s=(1/2,...,1/2)`. Its four cosets are `(D12,D12)`, `(v+D12,s+D12)`, `(s+D12,v+D12)`, `(v+s+D12,v+s+D12)`; in `w=2v` coordinates these have per-block parity/residue pairs `[(even,0),(even,0)]`, `[(even,2),(odd,0)]`, `[(odd,0),(even,2)]`, `[(odd,2),(odd,2)]`. An exact block DP sums all 16 coset pairs and gives `r(1)=528`, `r(2)=183888`, matching `E4^3-192 Delta`.
- **Leech Lambda24**: standard integer-coordinate Conway-Sloane basis with determinant `2^36`; after dividing by `sqrt(8)`, covolume is 1 and minimum squared norm is 4. Exact shell-2 enumeration found `196560` vectors of squared norm 32 (integer model). The inner-product histogram of shell-2 vectors `v2` against a fixed shell-2 vector `v0`, in standard normalization `b=v0.v2/4`, is `{-4:1, -2:4600, -1:47104, 0:93150, 1:47104, 2:4600, 4:1}`. Histograms against the first, second, middle and last enumerated shell vectors were identical (transitivity spot check). This yields `r_Lambda24^{(2)}(2,b,2)=196560*hist[b]`; in particular `b=±2` gives `196560*4600=904176000`, `b=±1` gives `196560*47104=9258762240`, `b=0` gives `196560*93150=18309564000`.
- **D16+ + E8**: `D16+` exact DP convolved with the exact `E8` genus-2 series; its genus-1 theta is `E4^3` (root count 720).

## 2. H4A — exact genus-2 coefficients (full 29-row table)

`T=(a,b,c)`, `det(2T)=4ac-b^2`. Rows include 20 positive-definite T and 9 PSD boundary/rank-1 T (including `T=0`).

| T=(a,b,c) | det(2T) | E8^3 | D24+ | D12^2 | Lambda24 | D16+E8 | chi_12(T) |
|---|---:|---:|---:|---:|---:|---:|---:|
| (0, 0, 0) | 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| (0, 0, 1) | 0 | 720 | 1104 | 528 | 0 | 720 | 0 |
| (0, 0, 2) | 0 | 179280 | 170064 | 183888 | 196560 | 179280 | 0 |
| (1, 0, 0) | 0 | 720 | 1104 | 528 | 0 | 720 | 0 |
| (1, -2, 1) | 0 | 720 | 1104 | 528 | 0 | 720 | 0 |
| (1, -1, 1) | 3 | 40320 | 97152 | 21120 | 0 | 40320 | 1 |
| (1, 0, 1) | 4 | 436320 | 1022304 | 235488 | 0 | 436320 | 10 |
| (1, 1, 1) | 3 | 40320 | 97152 | 21120 | 0 | 40320 | 1 |
| (1, 2, 1) | 0 | 720 | 1104 | 528 | 0 | 720 | 0 |
| (1, -2, 2) | 4 | 436320 | 1022304 | 235488 | 0 | 436320 | 10 |
| (1, -1, 2) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (1, 0, 2) | 8 | 88672320 | 131300928 | 66141504 | 0 | 88672320 | -132 |
| (1, 1, 2) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (1, 2, 2) | 4 | 436320 | 1022304 | 235488 | 0 | 436320 | 10 |
| (2, 0, 0) | 0 | 179280 | 170064 | 183888 | 196560 | 179280 | 0 |
| (2, -2, 1) | 4 | 436320 | 1022304 | 235488 | 0 | 436320 | 10 |
| (2, -1, 1) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (2, 0, 1) | 8 | 88672320 | 131300928 | 66141504 | 0 | 88672320 | -132 |
| (2, 1, 1) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (2, 2, 1) | 4 | 436320 | 1022304 | 235488 | 0 | 436320 | 10 |
| (2, -4, 2) | 0 | 179280 | 170064 | 183888 | 196560 | 179280 | 0 |
| (2, -3, 2) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (2, -2, 2) | 12 | 757296000 | 777313152 | 772944768 | 904176000 | 757296000 | 2784 |
| (2, -1, 2) | 15 | 7503805440 | 6283791360 | 8039715840 | 9258762240 | 7503805440 | -8040 |
| (2, 0, 2) | 16 | 15579220320 | 14744809824 | 16158627168 | 18309564000 | 15579220320 | 17600 |
| (2, 1, 2) | 15 | 7503805440 | 6283791360 | 8039715840 | 9258762240 | 7503805440 | -8040 |
| (2, 2, 2) | 12 | 757296000 | 777313152 | 772944768 | 904176000 | 757296000 | 2784 |
| (2, 3, 2) | 7 | 19768320 | 27202560 | 15240192 | 0 | 19768320 | -88 |
| (2, 4, 2) | 0 | 179280 | 170064 | 183888 | 196560 | 179280 | 0 |

Boundary/rank-1 checks: `(0,0,1)` gives `(720,1104,528,0,720)` and `(0,0,2)` gives `(179280,170064,183888,196560,179280)`, precisely the root counts and shell-2 counts above. `T=(0,0,0)` gives `1` on every lattice and `chi_12(0,0,0)=0`. At `T=(1,±2,1)` and `T=(2,±4,2)` (`det 2T=0`), the values are genus-1 counts and `F` still vanishes there.

`chi_12` was computed independently from Streng's theta-constant formula
`h12 = sum_{C in 15 syzygetic tetrads} prod_{m in T\C} theta_m^4`, with `h12(1,1,1)=32768=2^15` and normalization `chi_12(1,1,1)=1`. It gives `chi_12(1,1,1)=1`, `chi_12(1,0,1)=10`, `chi_12(1,-1,1)=1`, `chi_12(2,2,2)=2784`, `chi_12(2,3,2)=-88`, in agreement with the Round-32 values. The theta-constant computation used bounds `0<=a,c<=3`, `|b|<=6` (sufficient for all `T` with `a,c<=2` and for the `T(2),T(3)` Hecke computations on `T=(1,0,1),(1,±1,1)`).

## 3. H4A — pairwise differences and isospectrality

The genus-1 theta of `L` is `E4^3 + (r_L(1)-720) Delta`, so two lattices are genus-1-isospectral iff their root counts agree.

| Lattice | root count | c_L | theta |
|---|---:|---:|---|
| E8^3 | 720 | 0 | E4^3 |
| D24+ | 1104 | 384 | E4^3+384 Delta |
| D12^2 | 528 | -192 | E4^3-192 Delta |
| Lambda24 | 0 | -720 | E4^3-720 Delta |
| D16+E8 | 720 | 0 | E4^3 |

Audit of all 10 unordered pairs among these five:
- `{E8^3, D16+E8}` is the only genus-1-isospectral pair. On all 29 `T`, its difference is `0`; the ratio set is `{'0'}` with 0 mismatches. Globally this is the weight-8 vanishing `S_8(Sp4(Z))=0` already found in Round 32 for `E8^2` vs `D16+`.
- Every one of the other 9 pairs is **not** genus-1-isospectral. Its Siegel operator is `(r_L(1)-r_M(1)) Delta != 0`, and its difference at `(0,0,1)` is correspondingly nonzero (`±192, ±384, ±528, ±720, ±1104`) while `chi_12(0,0,1)=0`; hence it cannot be a scalar multiple of the cuspidal form `chi_12`.

| Pair | root counts | isospectral? | diff at (0,0,1) | scalar multiple of chi_12? |
|---|---|---|---|---|
| E8^3 vs D24+ | 720, 1104 | NO | -384 | NO (Siegel op = -384 Delta) |
| E8^3 vs D12^2 | 720, 528 | NO | +192 | NO (Siegel op = +192 Delta) |
| E8^3 vs Lambda24 | 720, 0 | NO | +720 | NO (Siegel op = +720 Delta) |
| E8^3 vs D16+E8 | 720, 720 | YES | 0 | YES: 0 * chi_12 |
| D24+ vs D12^2 | 1104, 528 | NO | +576 | NO (Siegel op = +576 Delta) |
| D24+ vs Lambda24 | 1104, 0 | NO | +1104 | NO (Siegel op = +1104 Delta) |
| D24+ vs D16+E8 | 1104, 720 | NO | +384 | NO (Siegel op = +384 Delta) |
| D12^2 vs Lambda24 | 528, 0 | NO | +528 | NO (Siegel op = +528 Delta) |
| D12^2 vs D16+E8 | 528, 720 | NO | -192 | NO (Siegel op = -192 Delta) |
| Lambda24 vs D16+E8 | 0, 720 | NO | -720 | NO (Siegel op = -720 Delta) |

- Thus the directive's phrase "every pairwise difference of genus-1-isospectral lattices" has only the degenerate tested instance `E8^3` vs `D16+ + E8`, producing the scalar 0. The genuinely nonzero `chi_12` extraction is the 3-lattice combination `F` above. A second independent genus-1-cancelling combination is `G=11 E8^3 - 15 D12^2 + 4 Lambda24`; its ratio set is `{'126720'}` (e.g. `G(1,1,1)=126720`, `G(2,2,2)=352788480`, `chi_12(2,2,2)=2784`). The space of genus-1-cancelling combinations among these five lattices has dimension 3, and these two checks verify two independent directions in it; the modular-form dimension fact `S_12(Sp4(Z)) = C chi_12` then forces every genus-1-cancelling combination to be a scalar multiple of `chi_12` for all `T`.
- Note on coefficient signs: the Siegel operator of `Theta_L-Theta_M` equals `theta_L-theta_M=(r_L(1)-r_M(1)) Delta`, and its coefficient at `T=(0,0,1)` is exactly `r_L(1)-r_M(1)`; this matches the tabulated differences including sign. All 29 test matrices have been checked pairwise, not only the `T=(0,0,1)` witness.
- The Niemeier `D12^2` lattice used here is the order-4 glue of the root lattice with coset data (block1, block2): `[(even,0),(even,0)]`, `[(even,2),(odd,0)]`, `[(odd,0),(even,2)]`, `[(odd,2),(odd,2)]`. Its exact coefficients at `T=(1,0,1)`, `(1,1,1)`, `(2,0,2)` and `(2,2,2)` are `235488`, `21120`, `16158627168` and `772944768`; its genus-1 counts `528` and `183888` match `E4^3-192 Delta`. This is the only Niemeier lattice with root system `D12^2` by the Niemeier classification.

## 4. H4A — Saito-Kurokawa Hecke eigenvalue audit

Direct computation of the level-1 genus-2 Hecke operator `T(p)` (Hafner-Walling / Walling formula, same convention as Round 32) on Streng's `chi_12` gives exact ratios:
- `T(2)`: at `T=(1,0,1)`, `(T(2) chi_12)(T)=27840`, `chi_12(T)=10`, ratio `2784`; at `(1,1,1)` and `(1,-1,1)`, ratio `2784`. Hence `lambda_{chi_12}(T(2)) = 2784`.
- `T(3)`: at `T=(1,0,1)`, `(T(3) chi_12)(T)=1073520`, `chi_12(T)=10`, ratio `107352`; at `(1,1,1)` and `(1,-1,1)`, ratio `107352`. Hence `lambda_{chi_12}(T(3)) = 107352`.

These are exactly the Round-32 values `2784` and `107352`, so Round 32's computation is correct. The formula quoted in the directive is not.

**Correct Saito-Kurokawa statement.** For a weight-`k` genus-2 eigenform that is the SK lift of a weight-`2k-2` elliptic cusp eigenform `f`,
`lambda_{SK(f)}(T(p)) = a_p(f) + p^{k-1} + p^{k-2}`.
For `k=12`, the relevant preimage is the unique normalized weight-22 cusp form `f = E4*E6*Delta = E10*Delta` (since `dim S_22=1`). Its exact q-expansion begins `[q^1..q^5] = [1, -288, -128844, -2014208, 21640950]`. Therefore
- `p=2`: `a_2(f) + 2^{11} + 2^{10} = -288 + 2048 + 1024 = 2784` (matches);
- `p=3`: `a_3(f) + 3^{11} + 3^{10} = -128844 + 177147 + 59049 = 107352` (matches).

By contrast, with `Delta = eta^24 = q - 24q^2 + 252q^3 - ...`:
- `tau(2)+2^{11}+2^{10} = -24+2048+1024 = 3048 != 2784`;
- `tau(3)+3^{11}+3^{10} = 252+177147+59049 = 236448 != 107352`.

So the directive's `tau(p)` formula is **falsified**. The weight-12 form `Delta` would correspond to a weight-7 target under the SK weight relation `k=(12+2)/2=7`, and `S_7(SL2(Z))=0`; there is no holomorphic scalar weight-7 genus-2 SK lift from `Delta`.

**Weight-10 cross-check.** The same pattern explains Round 32's `chi_10`: it is the SK lift of the weight-18 form `E6*Delta`, with `[q^1..q^5]=[1,-528,-4284,147712,-1025850]`. Then `a_2+2^9+2^8 = -528+512+256 = 240` and `a_3+3^9+3^8 = -4284+19683+6561 = 21960`, matching the Round-32 eigenvalues exactly.

## 5. H4B — minimal genus-2 Gram determinant

The minimal `det(2T)=det Gram(v1,v2)=4ac-b^2` over positive-definite `T` with `r_L^{(2)}(T)>0` on the computed grid is:

| Lattice | root count | min det(2T) | attaining T=(a,b,c) | r_L^{(2)}(T) |
|---|---:|---:|---|---:|
| E8^3 | 720 | 3 | (1,-1,1), (1,1,1) | 40320 |
| D24+ | 1104 | 3 | (1,-1,1), (1,1,1) | 97152 |
| D12^2 | 528 | 3 | (1,-1,1), (1,1,1) | 21120 |
| Lambda24 | 0 | 12 | (2,-2,2), (2,2,2) | 904176000 |
| D16+E8 | 720 | 3 | (1,-1,1), (1,1,1) | 40320 |

**Exact global lower bound (not just grid).** Let `G=2T=[[2a,b],[b,2c]]`, a positive-definite integral even-diagonal Gram matrix of two vectors in an even lattice `L` with squared minimum norm `mu(L)`. Gauss reduction by `GL2(Z)` preserves `det(G)` and yields a basis with `|b| <= a <= c`. Since `v^2=2a >= mu(L)` and `a` is a positive integer, `a >= mu(L)/2`. Therefore
`det(2T) = 4ac - b^2 >= 4a^2 - b^2 >= 4a^2 - a^2 = 3a^2 >= 3 (mu(L)/2)^2`.
Equality requires `c=a`, `|b|=a`, and `a=mu(L)/2`:
- For the tested rootful lattices (`mu=2`), `a>=1`, and the bound `3` is attained at `(a,b,c)=(1,±1,1)`, i.e. `T=[[1,±1/2],[±1/2,1]]`, using two roots of inner product `±1`. (The general lower bound `3` is not sharp for all rootful Niemeier lattices: `A1^24` has 24 mutually orthogonal roots, so its minimum is 4 at `(1,0,1)`; every rootful Niemeier has two nonparallel roots, so its minimum is at most 4.)
- For Leech (`mu=4`, no roots), `a>=2` and the bound `12` is attained at `(a,b,c)=(2,±2,2)`, i.e. `T=[[2,±1],[±1,2]]`, where the exact coefficient is `196560*4600=904176000 > 0`.

**Quantitative Genus-2 Narain Bootstrap bound.** For every even lattice `L` of squared minimum norm `mu(L)` and every positive-definite `T` with `r_L^{(2)}(T)>0`,
`det(2T) >= 3 (mu(L)/2)^2`.
For Niemeier lattices: rootful ones (`mu=2`) have lower bound `3` (attained by all four tested rootful lattices), while the unique rootless Niemeier lattice Leech (`mu=4`) has the sharp lower bound `12`. Hence Leech uniquely maximizes the minimal genus-2 Gram determinant among the tested lattices and, since it is the unique rootless Niemeier lattice and rootful lattices have minimum `<=4`, among all 24 Niemeier lattices.

## 6. Proved/exact, numerical, falsified, and caveats

**Exact / symbolic.**
- E8 shell counts and genus-2 pair histograms (exact integer dot products; 0 orbit mismatches).
- `D24+` and `D16+` genus-2 coefficients by exact integer DP; `D12^2` Niemeier coefficients by exact block DP over all 16 coset pairs; `E8^3` and `D16+ + E8` by exact convolution.
- Leech shell-2 enumeration: 196560 vectors of exact squared norm 32 (integer model); determinant `2^36`; exact histogram `{-4:1,-2:4600,-1:47104,0:93150,1:47104,2:4600,4:1}`. The use of the histogram to get all `r^{(2)}(2,b,2)` uses the known transitivity of `O(Lambda24)` on shell 2; four shell vectors were checked numerically and gave identical histograms.
- `chi_12` from Streng's theta-constant formula (exact polynomial arithmetic after trigonometric evaluation at 0/±1), normalized by `2^15`; exact Hecke ratios `2784` and `107352`.
- Exact SK eigenvalue identities `-288+2048+1024=2784` and `-128844+177147+59049=107352`, plus the falsifying values `-24+2048+1024=3048` and `252+177147+59049=236448`.
- Exact minimal determinants `3` and `12` on the grid; exact global lower-bound proof by Gauss reduction.

**Numerical only.** LLL reduction of the 24x24 Leech basis (fpylll) and the floored integer-coordinate shell enumeration; norm/dot products are rounded and asserted integer. Everything else is exact integer/Fraction arithmetic.

**Falsified / corrected.**
1. Directive formula `lambda_{chi_12}(T(p)) = tau(p) + p^{11} + p^{10}` is false at `p=2` (`3048` vs `2784`) and `p=3` (`236448` vs `107352`). The correct preimage is `E4*E6*Delta` (weight 22), and analogously `E6*Delta` (weight 18) for `chi_10`.
2. The directive's implicit picture that the four named Niemeier lattices supply genus-1-isospectral pairs is false: their root counts are all distinct. The only tested isospectral pair `{E8^3, D16+ + E8}` has zero genus-2 difference; nonzero `chi_12` requires a 3-lattice combination.
3. The guessed "minimal Leech determinant 16 at `T=2I`" is false: `T=(2,±2,2)` gives `det(2T)=12` and has nonzero Leech coefficient `904176000`.
4. The lower bound `3` is not sharp for every rootful Niemeier lattice (`A1^24` gives 4); it is sharp for the tested rootful lattices `E8^3`, `D24+`, `D12^2`, `D16+ + E8`.

**Output map (196 lines).** Header/conventions 1-11; H4A constructions 16-21; Leech shell 2 and `chi_12` 23-32; genus-1 theta table 34-40; full 29-row genus-2 table 42-72; pairwise differences 74-115; SK/Hecke audit 117-145; H4B table 150-156; H4B bound/proof/verdict 158-193; runtime 195-196.

**Reproduce.**
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round33_genus2_narain.py \
  > experiments/output_round33_genus2_narain.txt
```
Runtime 7.95 s in the recorded run (exit 0, 196 output lines). All files are under `/home/raver1975/newmath`; `/home/raver1975/lean` was never modified.
