# `paulklemstine/newmath` — Comprehensive Round 44 Self-Contained AI Handoff Briefing

**Repository:** `https://github.com/paulklemstine/newmath/tree/main`
**Status:** Round 44 Complete (`19/19` independent audit checks PASS; `0` failed; read-only boundary `/home/raver1975/lean` clean with `0` dirty lines).
**Core Formal Corpus:** **68 zero-sorry Lean 4 modules** (`43 berggren-zeta + 25 prove2me-bridge`), **20,044 lines**, **1,598 declarations (1,279 theorems/lemmas)**, **0 forbidden tokens** (`sorry`/`admit`/`native_decide`/`axiom`), verified under **standard axioms only** (`[propext, Classical.choice, Quot.sound]`) via full dual-package kernel/axiom replay (`scripts/replay_audit.sh`).

---

## 1. Program Context, Scope & Cumulative Baseline (Rounds 1–43)

`paulklemstine/newmath` is a 44-round pure-mathematics, Lean 4 formal-verification, quantum-information, and mathematical-physics research program built under strict scientific-method protocols: falsifiable hypotheses, explicit null controls, brutal errata logging (`ERRATA.md`, §§1–27), and zero-sorry Lean 4 formalization.

- **Strict Scope Boundary:** Pure mathematics, Lean 4 formal verification & kernel replay, topological/homological/CV quantum error correction, Diophantine circle methods, and mathematical physics ONLY. (Earlier LLM/vector compression and 3D-printed acoustic work is frozen and excluded.)
- **Foundational Ecosystem:**
  1. **Paul Klemstine's `~/lean/Catalog` (`17,212` `.lean` files on disk, read-only):** Foundational library covering Ihara zeta / Ramanujan Graph RH, Deligne $GL_2$ bounds, Witten $B_2$ zeta, Nahm sums, prime chords, PGL quotient vertex models, Weil parity, Silver-ratio Berggren spine, Birch/Sato–Tate elliptic moments (`EllipticSecondMoment.lean`), non-cyclic $D=-84$ class-group dials (`ClassGroupResidueDialD84.lean`), oriented double zetas, and Siegel–Weil $E_8$ theta deepening.
  2. **Core Dual-Package Lean 4 Library (`68` modules, `20,044` lines):**
     - *Berggren Tree, $D_4$ Boundary-Ray & Pole Cancellation (`13` modules):* Exact Berggren zeta $\zeta_{\mathcal{T}}(s) = \frac{1}{2(1+2^{-s})}(\frac{\zeta(s)L(s,\chi_{-4})}{\zeta(2s)} - 1 - 2^{-s})$, Perron pole-leakage obstruction, Silver-ratio Pell spine ($\delta_S = 1+\sqrt{2}, |a_k-b_k|=1$), complete pole-cancellation hierarchy (`Cyclic → Finite Abelian → Arbitrary Non-Abelian → Artin Regular-Rep Factorization` on $S_3, D_5$ + Weil parity zero-forcing).
     - *Thin-Group Dynamics, Prime Chords & Maass Cocycles (`6` modules):* Parabolic submonoid $\{A,C\}^*$ (`σ₀ = 19/20` summability, induced jump map uniform hyperbolicity), affine $\mathrm{SL}_2(\mathbb{Z})\ltimes\mathbb{Z}^2$ coboundary invariance, $\mathbb{Q}$-linear independence of $\{\ln p\}$, Lewis–Zagier 3-term Maass period `S`-involution & even/odd decoupling (`#63`, paired with 16-digit numerical recovery of $r_1=9.5336952614, r_2=12.1730083247, r_3=13.7797513519$).
     - *SQIsign Brandt–Ihara Graph RH, $p$-Adic AdS/CFT & Holographic Entropy (`13` modules):* Weight-2 quaternion orders $X_0(11,14,15)$, commuting Brandt–Hecke algebras ($N=11,14,15$ and genus-2 irrational $\mathbb{Q}(\sqrt{5})$ level $N=23$), Graph RH (`λ² ≤ 4p ↔ ‖u‖ = p^{-1/2}`), tachyon-free $p$-adic AdS/CFT (`p^Δ + p^{1-Δ} - λ > 0` for `Δ > 1/2`), discrete Cheeger–Ryu–Takayanagi cut bound (`|∂S| ≥ ((√p-1)²/2)|S|`), discrete graph-cut submodularity / Holographic SSA (`#64`), and Round 44's unified master interface (`#66`).
     - *Higher-Dimensional Lattices, Siegel Forms, Quantum MacWilliams, qLDPC & Topological QEC (`18` modules):* Universal-$d$ Gegenbauer harmonic tower ($d \ge 3$, instantiated at $d=8, 24$), genus-2/4 Siegel Gram invariance & $B_2 \cong C_2$ spinor Euler duality, Symplectic Hermite ladder (`1 < 2/√3 < √2 < 2 < 4`), Lean-certified 8D & 24D Leech rational Farkas LP dual ceilings for finite-energy GKP codes, Bivariate-Bicycle qLDPC CSS orthogonality (`AB = BA → H_X H_Z^T = 0 mod 2`), 2D simplicial Hodge Laplacian & homological CSS orthogonality (`#60`), Nahm/Rogers–Ramanujan bridge, exact Fibonacci Yang–Baxter braiding (`σ₁σ₂σ₁ = σ₂σ₁σ₂`), Kauffman skein bracket & Fibonacci quantum dimension `d(e^{3πi/5}) = φ` (`#65`), and Round 44's $M_{24}$ Umbral Moonshine dimension sums (`#68`).
     - *MZVs, Knot Resurgence, Octonary Cubics & Open/Floquet QED (`18` modules):* Finite stuffle identity, Euler weight-3 MZV finite regularization, Abel's 5-term Rogers dilogarithm pentagon & $T_2$ Nahm elimination, Bott commutator unitary invariance, Floquet unit-circle spectrum, defective Exceptional Point Jordan block (`Δλ = 2√ε > 2ε`), Mittag–Leffler memory bounds, and Round 44's 8-variable octonary cubic seed (`#67`).

---

## 2. Round 44 Architectural Unification ("The Universal-Truth Gathering")

Round 44 synthesized `~/lean/Catalog`, our 68-module Lean 4 core, and `rubberduckmaths/octonary-cubic` (Hooley's 2014 Hasse Principle for 8-variable cubics in Lean 4) via two formal-engineering patterns borrowed directly from `octonary-cubic`:
1. **Minimal-Interface Factoring:** Like `OctonaryCubic/Minimal.lean` (`HooleyInputs`), `BerggrenZeta/UniversalSpectralBridge.lean` (#66) extracts a single minimal structure `UniversalSpectralPackage` (`p > 1`, `λ² ≤ 4p`) from which three domains follow in one theorem.
2. **Full Dual-Package Kernel Replay:** Like `octonary-cubic/scripts/replay.sh`, `scripts/replay_audit.sh` deterministically executes forbidden-token scanning (`sorry|admit|native_decide|axiom`), `lake build`, and `lake env lean scripts/check_axioms.lean` across both Lean packages and asserts only `[Classical.choice, Quot.sound, propext]`.

---

## 3. Track 1 — Three New Lean 4 Modules (65 → 68 Core Modules)

### Module #66: `lean/berggren-zeta/BerggrenZeta/UniversalSpectralBridge.lean`
- **Minimal Interface:**
  ```lean
  structure UniversalSpectralPackage where
    p : ℝ
    lam : ℝ
    hp : 1 < p
    hram : lam ^ 2 ≤ 4 * p
  ```
- **Master Theorem (`universal_spectral_conservation`):** For any `pkg : UniversalSpectralPackage`:
  1. **Graph RH / SQIsign Cryptography:** `∀ u : ℂ, iharaLocalFactor pkg.p pkg.lam u = 0 → Complex.normSq u = pkg.p⁻¹`.
  2. **Tachyon-Free $p$-Adic AdS/CFT:** `∀ Δ : ℝ, 1/2 < Δ → (pkg.p^(Δ/2) - pkg.p^((1-Δ)/2))^2 ≤ padicKGEig pkg.p Δ pkg.lam ∧ 0 < padicKGEig pkg.p Δ pkg.lam`.
  3. **Holographic Entanglement Gap (Cheeger–RT):** `(Real.sqrt pkg.p - 1)^2 ≤ (pkg.p + 1) - pkg.lam ∧ 0 < (pkg.p + 1) - pkg.lam`.
- **Certified Instantiations:** All **13** certified SQIsign Brandt eigenvalues across $N \in \{11, 14, 15, 23\}$, including the 6 irrational $\mathbb{Q}(\sqrt{5})$ eigenvalues `a23_{2,3,5}_{plus,minus}` from `BrandtGenus2D23.lean`.

### Module #67: `lean/berggren-zeta/BerggrenZeta/OctonaryCubicDeltaSeed.lean`
- **Objects over `Fin 8 → ℤ`:** `IsHomogCubic8 F`, `diagOctonaryCubic c x := ∑ i : Fin 8, c i * (x i)^3`, `diagOctonaryCubicGrad c x i := 3 * c i * (x i)^2`.
- **Certified Theorems:**
  - `diagOctonaryCubic_isHomog`: `F_c(t · x) = t^3 · F_c(x)`.
  - `diagOctonaryCubic_euler_identity`: `∑ i : Fin 8, x i * (3 * c i * (x i)^2) = 3 * F_c(x)`.
  - `diagOctonaryCubic_nonsingular_iff`: `(∀ i, c i ≠ 0) → ((∀ i, ∇F_c(x)_i = 0) ↔ x = 0)`.
  - `paired_octonaryCubic_globally_soluble`: `i ≠ j → c i + c j = 0 → ∃ x ≠ 0, F_c(x) = 0`.
  - `altFermat_nonsingular_and_soluble`: concrete nonsingularity + global integer zero witness for `∑_{i=0}^7 (-1)^i x_i^3 = 0`.

### Module #68: `lean/prove2me-bridge/Prove2meBridge/UmbralM24DimensionSum.lean`
- **Objects:** Complete 20-element `m24IrrepDims : List ℕ := [1, 23, 45, 231, 252, 253, 483, 770, 990, 1035, 1265, 1771, 2024, 2277, 3312, 3520, 5313, 5544, 5796, 10395]` and `IsM24DimSum n`.
- **Certified Theorems:**
  - Algebraic closure: `IsM24DimSum.of_mem`, `IsM24DimSum.add`, `IsM24DimSum.mul`.
  - `m24_first5_single_irreps`: `45, 231, 770, 2277, 5796 ∈ m24IrrepDims`.
  - `m24_A6_decomp` through `m24_A10_decomp` (`13915, 30843, 65550, 132825, 260568`).
  - `m24_all_leading_coeffs_decomp`: for every audited half-coefficient $a \in [45, 231, 770, 2277, 5796, 13915, 30843, 65550, 132825, 260568]$ of $H^{(2)}(\tau) = 2 q^{-1/8}(-1 + \sum A_n q^n)$, both `IsM24DimSum a` and `IsM24DimSum (2 * a)` hold.

---

## 4. Track 2 — `~/lean/Catalog` Gathering, Birch/Sato–Tate Moments & $D = -84$ ($C_2 \times C_2$)

**Files:** `experiments/pythagorean_zeta_round44_catalog_unification.py` / `output_round44_catalog_unification.txt` / `round44_catalog_unification.json`

### H2A — Catalog Inventory & Birch/Sato–Tate Moments ($5 \le p \le 5000$, $p \nmid N$)
- Read-only walk of `/home/raver1975/lean/Catalog`: **`17,212` `.lean` files**, **`9/9` target gems verified** (`OrientedDouble`, `OrientedZeta`, `SpectralZeta`, `ClassGroupResidueDial`, `ClassGroupResidueDialD84`, `EllipticPointCount`, `EllipticSecondMoment`, `SiegelWeilE8ThetaDeepening`, `SiegelWeilE8ThetaMoebius`).
- Exact Frobenius traces $a_p(E) = p + 1 - \#E(\mathbb{F}_p)$ computed via Legendre table for $x_p = a_p(E)/\sqrt{p}$:

| Elliptic Curve | Type | $M_2 = \mathbb{E}[x_p^2]$ | $M_2(a_p \neq 0)$ | $M_4 = \mathbb{E}[x_p^4]$ | $\mathrm{frac}(a_p = 0)$ |
|---|---|---:|---:|---:|---:|
| `X0(11) [11a1]` | Non-CM SQIsign | `0.9787` | `0.9951` (exp `1.0`) | `1.9076` (exp `2.0`) | `0.017` |
| `X0(14) [14a1]` | Non-CM SQIsign | `0.9935` | `1.0227` (exp `1.0`) | `1.9676` (exp `2.0`) | `0.029` |
| `X0(15) [15a1]` | Non-CM SQIsign | `0.9607` | `0.9798` (exp `1.0`) | `1.8650` (exp `2.0`) | `0.020` |
| `X0(37) [37a1]` | Non-CM SQIsign | `0.9559` | `0.9675` (exp `1.0`) | `1.8459` (exp `2.0`) | `0.012` |
| `X0(43) [43a1]` | Non-CM SQIsign | `0.9570` | `0.9702` (exp `1.0`) | `1.8774` (exp `2.0`) | `0.014` |
| `X0(61) [61a1]` | Non-CM SQIsign | `0.9792` | `0.9941` (exp `1.0`) | `1.9510` (exp `2.0`) | `0.015` |
| `CM Z[i] [32a1]` | **CM Null** | **`0.9769`** | **`1.9804`** (exp `2.0`) | **`2.8991`** (exp `3.0`) | **`0.507`** |
| `CM Z[w] [27a1]` | **CM Null** | **`0.9619`** | **`1.9442`** (exp `2.0`) | **`2.8503`** (exp `3.0`) | **`0.505`** |

- **Critical Mathematical Catch (logged in `ERRATA.md` §27):** The Round 44 directive predicted unconditional $M_2 \to 2$ for CM curves over $\mathbb{Q}$. **That is false over $\mathbb{Q}$!** Because 50% of primes are inert ($a_p = 0$) and 50% split ($x_p = 2\cos\theta$, $\theta$ uniform on $[0,\pi]$), $\mathbb{E}[x_p^2] = \frac{1}{2}\cdot 0 + \frac{1}{2}\cdot 2 = \mathbf{1}$ (identical to non-CM!). The true CM vs. non-CM discriminators over $\mathbb{Q}$ are $M_2(a_p \neq 0)$ (`2` vs `1`), $M_4$ (`3` vs Catalan $C_2 = 2$), and $\mathrm{frac}(a_p = 0)$ (`50%` vs `0%`).

### H2B — Non-Cyclic $\Delta_K = -84$ ($\mathrm{Cl}(-84) \cong C_2 \times C_2$, $h = 4$) Residue Dial
- Exact representation counts $\sum_{1 \le n \le 4000} r_{Q_j}(n)$ vs. analytic $2\pi X/\sqrt{84} = 2742.2$:
  - $Q_1=(1,0,21)$: `2732` (`ratio 0.99628`), $Q_2=(2,2,11)$: `2746` (`1.00138`), $Q_3=(3,0,7)$: `2742` (`0.99992`), $Q_4=(5,4,5)$: `2734` (`0.99701`).
- Genus character cancellation:
  - $\chi_0 = (+1,+1,+1,+1)$: `sum = +10954` (`ratio = 1.000000`).
  - $\chi_1 = (+1,+1,-1,-1)$: `sum = +2` (`|signed|/triv = 0.000183`).
  - $\chi_2 = (+1,-1,+1,-1)$: `sum = -6` (`0.000548`).
  - $\chi_3 = (+1,-1,-1,+1)$: `sum = -22` (`0.002008`).

---

## 5. Track 3 — Octonary Cubic Forms, Deligne $O(p^4)$ Sums & Heath-Brown Singular Series

**Files:** `experiments/pythagorean_zeta_round44_octonary_cubic_circle.py` / `output_round44_octonary_cubic_circle.txt` / `round44_octonary_cubic_circle.json`

- **Forms tested:**
  - Nonsingular diagonal $F_1 = x_1^3 - x_2^3 + 2x_3^3 - 2x_4^3 + 3x_5^3 - 3x_6^3 + 5x_7^3 - 5x_8^3$.
  - Nonsingular non-diagonal Hesse $F_2 = (x_1^3+x_2^3+x_3^3+x_1 x_2 x_3) + (x_4^3+x_5^3+x_6^3+x_4 x_5 x_6) + x_7^3 - x_8^3$ (good for $p \nmid 2\cdot 7$, since $1^3+27=28$).
  - Corank-1 singular null $F_{\mathrm{sing1}} = (x_1+x_2)^3 + \sum_{j=3}^8 (-1)^{j+1} x_j^3$ ($O(p^{4.5})$).
  - Corank-2 singular null $F_{\mathrm{sing2}} = (x_1+x_2+x_3)^3 + \sum_{j=4}^8 (-1)^j x_j^3$ ($O(p^5)$).
- **Exact Normalized Exponential Sums $|S_F(p)| / p^4$ ($p \equiv 1 \pmod 3$, where cubic Gauss sums are nontrivial):**

| $p$ | $|S_{F_1}|/p^4$ (diag) | $|S_{F_2}|/p^4$ (Hesse) | $|S_{\mathrm{sing1}}|/p^4$ | $|S_{\mathrm{sing2}}|/p^4$ |
|---:|---:|---:|---:|---:|
| `7` | `0.002` | *(bad $7\mid 28$)* | `156.948` | `231.734` |
| `13` | `0.267` | `7.386` | `0.030` | `0.216` |
| `19` | `20.871` | `7.535` | `0.139` | `0.994` |
| `31` | `1.750` | `0.001` | `399.449` | **`1207.900`** |
| `37` | `5.053` | `21.216` | `0.707` | `5.849` |
| `43` | `0.167` | `104.720` | `99.064` | `440.753` |
| `61` | `0.000` | *(omitted)* | `0.000` | `0.000` |

- **Heath-Brown Local Densities $\sigma_p(F_1) = 1 + p^{-8}\sum_{a=1}^{p-1} S_{aF_1}(p)$ ($5 \le p \le 43$):**
  - All $p \equiv 2 \pmod 3$ ($5, 11, 17, 23, 29, 41$) have $\sigma_p = 1.0000000000$ identically ($x \mapsto x^3$ is a bijection mod $p$).
  - $p \equiv 1 \pmod 3$: $\sigma_7 = 1.0007140$, $\sigma_{13} = 1.0081122$, $\sigma_{19} = 1.0019991$, $\sigma_{31} = 1.0000335$, $\sigma_{37} = 1.0001256$, $\sigma_{43} = 1.0002586$.
  - Partial Euler product converges rapidly to **$\mathfrak{S}(F_1) = 1.01127104 > 0$**.

---

## 6. Track 4 — $M_{24}$-Equivariant Golay CSS Quantum Code & Higher Umbral Moonshine

**Files:** `experiments/pythagorean_zeta_round44_moonshine_qec.py` / `output_round44_moonshine_qec.txt` / `round44_moonshine_qec.json`

- **Exact Extended Golay $C_{24}$ (in $\mathbb{P}^1(\mathbb{F}_{23})$ quadratic-residue coordinates):**
  - `shape = (12, 24)`, `rank = 12`, self-dual `G_24 G_24^T == 0 (mod 2)`, minimum distance **`d = 8`**, exact weight enumerator **`{0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}`**.
- **Punctured Perfect Golay CSS Quantum Code `[[23, 1, 7]]`:**
  - Parity-check matrix `H_X = H_Z` (`11 × 23`, `rank = 11`), exact CSS orthogonality `H_X H_Z^T == 0 (mod 2)`, logical operator `1_{23}`, exact distance **`d = 7`** (exhaustive over all $2^{11}$ coset elements).
- **$M_{24}$ Automorphism Invariance Audit:**
  - Explicit Gleason–Prange $\mathrm{PSL}_2(\mathbb{F}_{23}) < M_{24}$ generators ($\tau: x \mapsto x+1$, $\mu: x \mapsto 2x$, $\sigma: x \mapsto -1/x$) preserve $C_{24}$ identically.
  - **100/100** random length-12 words in $\langle \tau, \mu, \sigma \rangle$ preserve $C_{24}$ vs. **0/100** random $S_{24}$ permutations (null control).
- **Depolarizing QEC Benchmark (`20,000` trials, exact weight-$\le 3$ syndrome lookup vs. matched `[[23, 1]]` self-orthogonal null CSS):**
  - `p=0.005`: Golay $P_L = 0.00000$ vs Null $0.00480$ (`∞×` gain).
  - `p=0.010`: Golay $P_L = 0.00005$ vs Null $0.01115$ (**`223.00×`**).
  - `p=0.020`: Golay $P_L = 0.00120$ vs Null $0.02115$ (`17.62×`).
  - `p=0.040`: Golay $P_L = 0.01125$ vs Null $0.04735$ (`4.21×`).
  - `p=0.060`: Golay $P_L = 0.03850$ vs Null $0.08495$ (`2.21×`).
- **Higher Umbral Moonshine (CDH 2014 Table 2 leading half-coefficients):**
  - $H^{(4)}$ ($A_3^8$, $2.\mathrm{AGL}_3(2)$): `7, 21, 43=21+14+8, 98=4·21+14, 189=9·21` (5/5 OK).
  - $H^{(5)}$ ($A_4^6$, $\mathrm{GL}_2(3)$): `4, 10=4+3+3, 20=5·4, 40=10·4, 72=18·4` (5/5 OK). *(Caveat: checked against published CDH Table 2 rather than recomputed from Appell–Lerch sums.)*

---

## 7. Track 5 — Chiral Stevedore Knot $6_1$ Complex Resurgence & Dynamical Evaporating $p$-Adic BTZ Page Curves

**Files:** `experiments/pythagorean_zeta_round44_chiral61_evap_btz.py` / `output_round44_chiral61_evap_btz.txt` / `round44_chiral61_evap_btz.json`

### H5A — Chiral Stevedore Knot $6_1$ (Masbaum–Habiro $p = -2$, 110-digit `mpmath`, `eps = 1e-55`)
- Exact Masbaum cyclotomic formula evaluated at $N \in \{80, 95, 110, 125, 140, 155, 170, 185\}$ with phase unwrapping and 1-loop $(3/2)\ln N$ subtraction:
  - `N=80`: `3.114166173 + 6.555616823i` → `N=185`: `3.142277861 + 6.688851100i`.
  - **Richardson complexified volume:** $V_{\mathbb{C}}(6_1) = \mathbf{3.163963228749442 + 6.790741498386584\,i}$.
  - **$\operatorname{Vol}(6_1)$ accuracy:** error `1.337e-10` (**`9.87` exact digits** vs. SnapPy `3.163963228883144...`).
  - **Nonzero chiral Chern–Simons:** $\operatorname{CS}(6_1) \bmod 2\pi^2 = \mathbf{+6.7907414984}$.
  - **Complex Borel–Padé `[3/3]` leading pole:**
    - Chiral $6_1$: $z_* = -0.047801 + 0.063514\,i$ (**`|Im z_*| = 0.06351`**, strictly off real axis).
    - Amphicheiral $4_1$ control: $z_* = -0.031028 + 0.0\,i$ (**`|Im z_*| = 0.000e+00`**, strictly on real axis).
  - *(Precision caveat: at 65 digits with `eps=1e-42`, pole cancellation near $q^N=1$ degraded $N=185$ to `5.61` digits; raising to `mp.mp.dps=110, eps=1e-55` restored `9.87` digits.)*

### H5B — Dynamical Evaporating $p$-Adic BTZ Black-Hole Hawking Page Curves
- Exact Edmonds–Karp integer max-flow = min-cut entropy $S_{\mathrm{rad}}(t) = \min\text{-}\mathrm{cut}(A(t), V \setminus A(t))$ as radiation region $A(t)$ grows and central black-hole horizon $H_{\mathrm{BH}}(t)$ evaporates unitarily vs. fixed-horizon non-unitary thermal null control:

| SQIsign Brandt Graph | $|V|$ | Evaporation Schedule $h(t)$ | Unitary $S_{\mathrm{rad}}(t)$ (`0 → Peak → 0`) | Fixed-Horizon Thermal Null (`end > 0`) |
|---|---:|---|---|---|
| $B_{101}(2)$ | `9` | `[0,3,3,2,2,1,0]` | `[0, 6, 10, 12, 20, 8, 0]` (`peak=20`) | `[0, 2, 6, 10, 12, 18, 20]` (`end=20`) |
| $B_{101}(3)$ | `9` | `[0,3,3,2,2,1,0]` | `[0, 8, 12, 14, 18, 10, 0]` (`peak=18`) | `[0, 4, 8, 12, 14, 14, 18]` (`end=18`) |
| $B_{101}(5)$ | `9` | `[0,3,3,2,2,1,0]` | `[0, 16, 28, 32, 36, 14, 0]` (`peak=36`) | `[0, 8, 16, 28, 32, 36, 36]` (`end=36`) |
| $B_{199}(2)$ | `17` | `[0,8,6,4,2,1,0]` | `[0, 9, 23, 23, 21, 15, 0]` (`peak=23`) | `[0, 5, 9, 15, 23, 23, 25]` (`end=25`) |
| $B_{199}(3)$ | `17` | `[0,8,6,4,2,1,0]` | `[0, 18, 30, 34, 26, 26, 0]` (`peak=34`) | `[0, 10, 18, 26, 30, 34, 26]` (`end=26`) |

---

## 8. Key Cumulative Falsifications (Do NOT Repeat in Round 45+)
1. **$\delta_{AC} \approx 0.703$ & two-sided Lean bracket:** FALSE. True Hausdorff dimension is $\delta_{AC} = 0.8289509287$; Lean currently proves upper bounds only (`19/20`).
2. **CM elliptic curve unconditional $M_2 \to 2$ over $\mathbb{Q}$:** FALSE (caught in R44!). Unconditional $M_2 \to 1$ for both CM and non-CM over $\mathbb{Q}$; use $M_4$ (`3` vs `2`), $M_2(a_p \neq 0)$ (`2` vs `1`), and $\mathrm{frac}(a_p=0)$ (`50%` vs `0%`).
3. **Saito–Kurokawa $\tau(p)+p^{10}+p^{11}$ formula:** FALSE; true formula is $a_p(E_4 E_6 \Delta) + p^{10} + p^{11}$.
4. **Universal $\Lambda_{24}$-GKP superiority over $E_8$:** FALSE above kissing-number crossover $\sigma^* \approx 0.2155$.
5. **3-aperture Berggren vacuum switching in 2D Cavity QED:** FALSIFIED (`<5%` vs matched-width $\frac{17}{60}$ control).

---

## 9. High-Leverage Strategic Directions for Round 45 (Crossing the 70-Module Lean 4 Milestone!)
1. **Lean 4 (68 → 71+ Zero-Sorry Core Modules, passing 70!):**
   - **Golay $C_{24}$ / `[[23, 1, 7]]` CSS Formalization:** Certify `G_24 G_24^T = 0 mod 2`, `H_23 H_23^T = 0 mod 2`, and `PSL_2(F_23) < M_24` automorphism invariance directly in Lean 4.
   - **Sato–Tate Moment Separation (`SU(2)` vs `O(2)`):** Formally prove the exact integral identities $\frac{2}{\pi}\int_0^\pi (2\cos\theta)^2 \sin^2\theta\,d\theta = 1$, $\frac{2}{\pi}\int_0^\pi (2\cos\theta)^4 \sin^2\theta\,d\theta = 2$ vs. $\frac{1}{2}\cdot\frac{1}{\pi}\int_0^\pi (2\cos\theta)^2\,d\theta = 1$, $\frac{1}{2}\cdot\frac{1}{\pi}\int_0^\pi (2\cos\theta)^4\,d\theta = 3$.
   - **Non-Cyclic $D = -84$ ($C_2 \times C_2$) Genus Character Orthogonality** bridging `~/lean/Catalog/Algebra/ClassGroupResidueDialD84.lean` into `FiniteAbelianPoleCancellation.lean`, OR **Chevalley–Warning / Finite-Field Cubic Zero-Count** deepening `OctonaryCubicDeltaSeed.lean`.
2. **Numerical / Mathematical-Physics Escalations:**
   - **Transversal Clifford & $M_{24}$-Permutation Gates on `[[23, 1, 7]]` Golay CSS** + true **free $G$-quotient balanced-product qLDPC codes** (beyond Tillich–Zémor HGP).
   - **First-principles Appell–Lerch / mock-modular shadow completions** for $H^{(3)}$ ($2.M_{12}$) and $H^{(4)}$ ($2.\mathrm{AGL}_3(2)$) along Berggren $\Lambda_{AC}$ orbits.
   - **Multi-instanton trans-series resurgence** on $4_1, 5_2, 6_1$ (extracting subleading conjugate instantons $\pm V_{\mathbb{C}}$) and **large-$N$ ($N \le 500$) $p$-adic BTZ continuum Bekenstein–Hawking area-law scaling**.
   - **Non-diagonal general octonary cubics** (full $p$-adic Hensel lifting + real singular integral $\sigma_\infty(F)$ completing the Hardy–Littlewood–Heath-Brown asymptotic constant $\sigma_\infty(F)\mathfrak{S}(F)$).
