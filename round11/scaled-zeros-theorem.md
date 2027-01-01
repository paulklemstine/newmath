# Round 11 — The scaled-zero theorem: primitivity, `1/ζ(ds)`, and Riemann zeros at rational scales

**Date:** 2026-12-29 (round 11). **Role:** number-theory theory subagent.
**Inputs:** `round10/*`, `results/area-witten-and-general-proof.md`, `results/riemann-zeros-and-class-groups.md`, catalog `NumberTheory/Zeta.lean`, `NumberTheory/SpectralZeta.lean`, `Novelty/FunctionalEquationPrimitivity*.lean`.
**Script/output:** `../experiments/pythagorean_zeta_round11_scaled.py` → `../experiments/output_round11_scaled.txt`.

## 0. Verdict up front

1. **Theorem 1 (Möbius scaling identity)** is elementary and unconditional: for a cone `C`, a function `F:C∩Z^n→(0,∞)` homogeneous of degree `d>0`, and `Z_all(s)=Σ_{v∈C∩Z^n}F(v)^{-s}`, we have `Z_all(s)=ζ(ds)Z_prim(s)` where `Z_prim(s)=Σ_{gcd(v)=1}F(v)^{-s}`, in the common half-plane of absolute convergence. Hence `Z_prim=Z_all/ζ(ds)` by analytic continuation.
2. **Theorem 2 (scaled poles)** is formal: if `Z_all` continues meromorphically to a domain `Ω`, so does `Z_prim`, and every zero `ρ` of `ζ` gives `ds=ρ`, i.e. a pole candidate at `s=ρ/d` (unless cancelled by a zero of `Z_all`). The pole of `ζ` at `1` gives a **zero** of `1/ζ(ds)` at `s=1/d`; trivial zeros give poles at `-2m/d`. Congruence restrictions add local factors whose zeros give extra poles, usually on `Re s=0`.
3. **Error transfer** needs, beyond RH, a Perron/vertical-growth hypothesis `(L)`. With `N_F(X)=#{primitive: F≤X}` the correct error exponent is `O(X^{1/(2d)+ε})` (not `1−1/(2d)`; see §2.3), matching round-10 values `1/4,1/6,1/8,1/12`. **Honest correction:** for the classical `d=2` Epstein/ellipse case the sharp `1/4+ε` bound is *not* presently proved under RH; published RH bounds are `x^{221/608+ε}` (rational `Q`) and `x^{33349/84040+ε}` (general `Q`). The pole at `ρ/2` is known; the error needs stronger contour control than published zero-free-region arguments.
4. **Literature verdict:** primitive-lattice Möbius inversion with denominator `ζ(2s)`, the Perron obstruction from zeros of `ζ(2s)`, and the quarter/one-eighth scale are classical (Nowak, Huxley–Nowak, Zhai, Müller). Shintani content decomposition is the same mechanism with `ζ(4s)`. The systematic packaging of `1/ζ(ds)` across heights `d=2,3,4,6` is an organizing principle, not a new L-function or a proof of RH.

## 1. General theorem: primitivity as scalar quotient

### 1.1 Setup and hypotheses

Let `n≥1`, let `C⊂R^n` be a cone (`λC⊂C` for `λ>0`), and `F:C∩R^n→(0,∞)` homogeneous:
```
(H1)  F(λx)=λ^d F(x)  for all λ>0, x∈C∩R^n,  with d>0.
```
For `v∈C∩Z^n`, let `g(v):=gcd(|v_1|,...,|v_n|)≥1`, `Λ:=C∩Z^n`, `Λ_pr:={v∈Λ:g(v)=1}`. Since `C` is a cone, `v=g(v)w` with `w=v/g(v)∈Λ_pr`, and `g(v)` is unique. Set
```
Z_all(s) := Σ_{v∈Λ} F(v)^{-s},      Z_prim(s) := Σ_{w∈Λ_pr} F(w)^{-s}.
```
Assume `(H2)`: `Z_all(s)` converges absolutely in a half-plane `Re s>σ_0` (`σ_0<∞`). Then `Z_prim` converges there, and `ζ(ds)` converges for `Re(ds)>1`.

### 1.2 Theorem 1 (Möbius scaling identity)

Under (H1)–(H2), for every `s` with `Re s>max(σ_0,1/d)`,
```
Z_all(s) = ζ(ds) · Z_prim(s),          equivalently   Z_prim(s) = Z_all(s)/ζ(ds).
```
**Proof.** Every `v∈Λ` has a unique decomposition `v=g(v)w` with `g(v)≥1` and `w∈Λ_pr`; homogeneity gives `F(gw)=g^dF(w)`. Since terms are positive for real `s` in the convergence half-plane and absolutely summable for `Re s>max(σ_0,1/d)`, Tonelli/Fubini permits rearranging:
```
Z_all(s) = Σ_{w∈Λ_pr} Σ_{g≥1} F(gw)^{-s}
         = Σ_{w∈Λ_pr} F(w)^{-s} Σ_{g≥1} g^{-ds}
         = ζ(ds) Z_prim(s).   ∎
```
**Monoid/congruence variant.** If scaling is restricted to a multiplicative monoid `M⊂Z_{>0}` and every `v` has unique decomposition `v=g·w` with `g∈M`, `w∈Λ_M`, then `Z_all(s)=ζ_M(ds)Z_prim(s)` with `ζ_M(ds)=Σ_{g∈M}g^{-ds}`. For odd `M`, `ζ_M(ds)=(1-2^{-ds})ζ(ds)`; for `M={g:3∤g}`, `ζ_M(ds)=(1-3^{-ds})ζ(ds)`. Mixed parity/congruence conditions (area, `G₂`) combine this with scaling self-similarity of the full cone; the universal `ζ(ds)` factor remains.

### 1.3 Theorem 2 (meromorphic continuation, poles, residues)

Assume (H1)–(H2), and let `Ω⊂C` be a connected open domain containing `{Re s>max(σ_0,1/d)}` into which `Z_all` continues meromorphically. Then:
1. `Z_prim(s)=Z_all(s)/ζ(ds)` continues meromorphically to `Ω`, and the identity extends from the initial half-plane to `Ω` by the identity theorem.
2. With `ord` = zero order (negative for poles), for every `s_0∈Ω`: `ord_{s_0}Z_prim = ord_{s_0}Z_all − ord_{s_0}ζ(ds)`. In particular:
   - if `ρ` is a zero of `ζ` of order `m` and `Z_all` is holomorphic at `ρ/d`, then `Z_prim` has a pole of order `m` at `s=ρ/d`; if `Z_all` has a zero of order `k` there, the pole is cancelled when `k≥m` (**non-cancellation** hypothesis);
   - `ζ(ds)` has a simple pole at `s=1/d`, so `1/ζ(ds)` has a simple zero there; a pole of `Z_all` of order `k` at `1/d` becomes a pole of order `max(k−1,0)`;
   - trivial zeros `ρ=−2m` produce poles of `Z_prim` at `s=−2m/d`;
   - at `s=0`, `ζ(0)=−1/2≠0`.
3. If `ρ` is a simple zero of `ζ`, `Z_all` is holomorphic at `ρ/d`, and `Z_all(ρ/d)≠0`, then
```
Res_{s=ρ/d} Z_prim(s) = Z_all(ρ/d) / (d ζ'(ρ)).
```
**Proof.** Meromorphic quotient; equality on a nonempty open set and identity theorem. For the residue, `ζ(ds)=dζ'(ρ)(s−ρ/d)+O((s−ρ/d)^2)`. ∎

**Zeros of `1/ζ(ds)` vs poles.** The only zero of `1/ζ(ds)` is at `s=1/d`; "zeros at the negatives" in the brief means the *trivial zeros* `ρ=−2m` of `ζ` are zeros of `ζ(ds)`, hence **poles of the primitive series** at `−2m/d`, not zeros. Poles of `Z_all` persist except possible cancellation at `1/d`; zeros of `Z_all` can cancel poles at `ρ/d`.

### 1.4 Pitfalls

1. **Meaning of primitive.** `gcd(v_1,...,v_n)=1` is primitivity for the scalar action of `Z_{>0}` (quotient by `G_m`). For `K=Q(i)`, `gcd(m,n)=1` means "not divisible by any rational prime `p` in `Z[i]`", **not** "not divisible by any Gaussian prime"; the latter is a different series and does not have denominator `ζ(2s)`. This matches `results/area-witten-and-general-proof.md` (`P_K=w_K/(h_Kζ(2s))Σ_χ L_K(s,χ)`).
2. **Uniqueness of `g`.** Decomposition `v=g·w` uses `g=gcd(|v_i|)>0`; signs stay in `w`. On chambers where `F` changes sign, restrict to a cone with `F>0` (`j,k>0`, `m>n>0`, etc.); points on `F=0` boundaries are excluded (lower-dimensional strata need separate treatment).
3. **Parity/congruence sectors.** Pythagorean seeds require `d` odd; `G₂` seeds require `3∤d`. These add local factors `(1+2^{-2s})^{-1}`, `(1+3^{-3s})^{-1}`; zeros on `Re s=0` create log-periodic poles unrelated to Riemann zeros.
4. **Convergence domain.** The identity is proved only for `Re s>max(σ_0,1/d)`. Analytic continuation is an extra hypothesis; for generic quartics continuation is open.
5. **Cancellation.** Non-cancellation `Z_all(ρ/d)≠0` is independent. Example `d=1`, `F(x)=x` on `Z_{>0}`: `Z_all=ζ(s)`, `Z_prim=1`, so `Z_all/ζ(s)` cancels all poles at zeros. For `A₂,B₂,G₂` Witten zetas non-cancellation at general `ρ/d` is unproved.
6. **Ordering of poles.** `Z_prim` is not "just `1/ζ(ds)`": `Z_all` contributes its own poles (e.g. `A₂` Witten poles `2/3,1/2`; `B₂` `1/2,1/3`), usually dominating the main term. Scaled Riemann zeros live on `Re=1/(2d)`.

### 1.5 Concrete instances of Theorems 1–2

- `d=2`: `C=R²\{0}`, `F=m²+n²`, `Z_all=4ζ(s)L(s,χ_4)`, `Z_prim=4ζ(s)L(s,χ_4)/ζ(2s)`.
- `d=3`: `C={j,k>0}`, `F=jk(j+k)`, `Z_all=ξ_{A₂}(s)`, `Z_prim=ξ_{A₂}(s)/ζ(3s)`, `Z_prim(2)=1/3`.
- `d=4`: `C={m>n>0}`, `F=mn(m²−n²)`, `Z_prim=ξ_{B₂}(s)/ζ(4s)` for all gcd-primitive pairs; imposing `m+n` odd gives `Z_Δ=ξ_{B₂}/[(1+2^{-2s})ζ(4s)]`.
- `d=6`: `C={d,n>0}`, `F=P_{G₂}(d,n)`, `Z_prim=A_{G₂}/ζ(6s)`; imposing `3∤d` gives `S_R=A_{G₂}/[(1+3^{-3s})ζ(6s)]`.
- Generic `d=4`: `F=m⁴+n⁴` or `(m²+n²)²` on `Z²\{0}` satisfies `Z_prim=Z_all/ζ(4s)` on `Re s>1/2`; no Witten factorization is needed.

## 2. Residue/error transfer and the Perron gap

### 2.1 Counting function and Perron

Let `N_F(X):=#{w∈Λ_pr:F(w)≤X}`. For `c` in the absolute convergence half-plane, Perron formally gives
```
N_F(X) = (1/2πi) ∫_{c−i∞}^{c+i∞} Z_prim(s) X^s ds/s.
```
If one may shift the contour to `Re s=c'>1/(2d)` (under RH), picking up poles `β_j` of `Z_prim` with `Re β_j>c'`, with vertical remainder `O(X^{c'})`, then
```
N_F(X) = Σ_{Re β_j>c'} Res_{s=β_j} [ Z_all(s)/ζ(ds) · X^s/s ] + O(X^{1/(2d)+ε}).
```
For a simple zero `ρ` of `ζ` (with `Re(ρ/d)>c'` if shifting left of the critical line),
```
Res_{s=ρ/d} [ Z_all(s) X^s /(ζ(ds)s) ] = Z_all(ρ/d) X^{ρ/d} / (ρ ζ'(ρ)).
```
This is the residue/error relation: the pole at `ρ/d` contributes size `X^{Re(ρ/d)}`; under RH `Re(ρ/d)=1/(2d)`.

### 2.2 Conditional transfer theorem

**Theorem 3 (conditional Perron transfer).** Assume (H1)–(H2), that `Z_prim` has meromorphic continuation to `Re s>1/(2d)` with at most finitely many poles `β_j` in `Re s≥1/(2d)+ε`, that `Z_all` has at most polynomial growth in vertical strips there, that RH holds, and that the contour-shift hypothesis `(L)` holds (vertical/horizontal Perron integrals on `Re s=1/(2d)+ε` converge absolutely, or standard truncated-Perron estimates apply). Then
```
N_F(X) = Σ_{Re β_j>1/(2d)+ε} c_j X^{β_j} + O(X^{1/(2d)+ε})   (ε>0),
```
with `c_j=Res_{s=β_j}(Z_all(s)/(ζ(ds)s))`. If one may further shift left of the critical line and relevant `ρ` are simple zeros with `Z_all(ρ/d)≠0`, the `O`-term is replaced by `Σ_ρ Z_all(ρ/d)X^{ρ/d}/(ρζ'(ρ))`.

**Smoothed version.** For `ψ∈C_c^∞((0,∞))`, the Mellin transform decays rapidly on vertical lines; under RH, continuation, and polynomial vertical growth one rigorously gets `Σ_{w∈Λ_pr}ψ(F(w)/X)=Σ_{Re β_j>c'}...+O(X^{1/(2d)+ε})` with `c'=1/(2d)+ε`. Recovering the sharp step-function bound needs truncated Perron, i.e. `(L)`.

### 2.3 Degrees and the exponent warning

- `d=2`: `Z_prim=Z_all/ζ(2s)`, poles `ρ/2` (`Re=1/4` under RH), error `O(X^{1/4+ε})` under `(L)`; for `m²+n²`, `Z_all=4ζ(s)L(s,χ_4)`, main pole at `s=1`.
- `d=3`: `A₂` cubic `F=jk(j+k)`, `Z_prim=ξ_{A₂}/ζ(3s)`, poles `ρ/3` (`Re=1/6`), error `O(X^{1/6+ε})` under `(L)` (Witten poles `2/3,1/2`).
- `d=4`: area `F=mn(m²−n²)` (coordinates `d n(d+n)(2n+d)`), `Z_Δ=ξ_{B₂}/[(1+2^{-2s})ζ(4s)]`, poles `ρ/4` (`Re=1/8`), error `O(X^{1/8+ε})`; log-periodic poles on `Re=0` from `1+2^{-2s}=0`.
- `d=6`: `G₂` invariant `R=mn(m−n)(m+n)(2m+n)(m+2n)`, `S_R=A_{G₂}/[(1+3^{-3s})ζ(6s)]`, poles `ρ/6` (`Re=1/12`), error `O(X^{1/12+ε})`.
- **Exponent.** With `F(v)~|v|^d` and `N_F(X)=#{F≤X}`, the pole `s=ρ/d` has `Re=1/(2d)`, so the error exponent is `1/(2d)`, *not* `1−1/(2d)`. The latter is the exponent of the relative error: `X^{1/(2d)}/X=X^{−(1−1/(2d))}`. Round-10 values `1/4,1/6,1/8,1/12` are the `1/(2d)` values.
- **Honest gap.** For `d=2,n=2`, `Z_all` is an Epstein zeta with known continuation, but `(L)` at `Re s=1/4+ε` is **not known**; published RH bounds are `O(x^{221/608+ε})` (rational `Q`) and `O(x^{33349/84040+ε})` (general `Q`), with a known integral-mean lower bound `Ω(x^{1/4})` (Nowak 2005). Thus the `O(X^{1/(2d)+ε})` claims in round 10 for `d=2,3,4,6` are **conditional on `(L)`**, not consequences of RH + known continuation alone.

## 3. Numerical verification (`output_round11_scaled.txt`)

Finite sums use numpy float64, analytic constants mpmath 30 dps; boxes `[1,N]^2` unless stated. "diff" = direct minus formula/analytic, limited by the box tail (`O(N^{2−ds})` for degree `d` in 2 variables).

| example | `d` | `s` | direct quantity | predicted / analytic | diff |
|---|---:|---:|---|---:|---:|
| `m²+n²` on `Z²\{0}`, `N=1500` | 2 | 2 | prim `5.568402396323` | `4ζ(s)L(s,χ₄)/ζ(2s)=5.568403090662` | `−6.94e−7` |
| same, `N=1000` | 2 | 3 | prim `4.579491215594` | `4.579491215595` | `−6.61e−13` |
| same ratio `all/prim`, `N=1000` | 2 | 3 | `1.0173430620` | `ζ(6)=1.0173430620` | `−9.08e−14` |
| `jk(j+k)`, `N=2000` | 3 | 3/4 | ratio `1.4104805833` | `ζ(9/4)=1.4602118662` (extrap `1.46532`) | tail `−4.97e−2` |
| `jk(j+k)`, `N=4000` | 3 | 1 | ratio `1.2015426648` | `ζ(3)=1.2020569032` (extrap `1.201965`) | tail `−5.14e−4` |
| `jk(j+k)`, `N=1000` | 3 | 2 | prim `0.333333332427` | `1/3` | `−9.06e−10` |
| `jk(j+k)`, `N=1000` | 3 | 2 | all `0.339114352907` | `π⁶/2835=0.339114353995` | `−1.09e−9` |
| `d n(d+n)(2n+d)`, `P_gcd`, `N=500` | 4 | 2 | `0.031250000000` | `A_all/ζ(4s)` | `+2.0e−15` |
| area seed `d` odd, `N=500` | 4 | 2 | `Z_Δ=0.029411764705876` | `1/34=0.029411764705882` | `−6.7e−15` |
| area seed formula, `s=3,N=250` | 4 | 3 | `0.004673423180` | `A_all/[(1+2^{-2s})ζ(4s)]` | `<1e−18` |
| `P_{G₂}` seed `3∤u,gcd=1`, `N=140` | 6 | 2 | `7.124378010824099e−5` | `115/1614176=7.124378010824098e−5` | `~1e−20` |
| `P_{G₂}` formula, `s=3,N=70` | 6 | 3 | `5.806044731532e−7` | `A_{G₂}/[(1+3^{-3s})ζ(6s)]` | `−1.1e−22` |
| generic `m⁴+n⁴`, ratio `N=800` | 4 | 2 | `1.0040773562` | `ζ(8)=1.0040773562` | `−2.2e−16` |
| generic `(m²+n²)²`, prim `N=800` | 4 | 2 | `4.2640446320` | analytic `4.2640446320` | `0.0` (float) |
| non-homogeneous `m²+n²+1`, ratio `N=1200` | — | 2 | `1.17969026` | would need `ζ(4)=1.08232323` | `+9.74e−2` (fails) |

Additional checks:
- `A₂` exact coefficient check: `a_n=Σ_{g³|n}p_{n/g³}` has **0 mismatches** for all `n≤2·10^6` (37,946 pairs `F≤Nmax`, 17,192 nonzero coefficients), verifying the identity for all `s` simultaneously.
- Area: `P_gcd=A_all/ζ(4s)` and `Z_Δ=P_gcd/(1+2^{-2s})`; `Z_Δ(2)=1/34` to `6.7e−15`.
- `G₂`: `Σ_{3|u}P_{G₂}(u,v)^{-2}/A_{G₂}(2)=0.001371742112483=3^{-6}`; `A_{G₂}(2)/π^{12}` matches `23/297904566960` to `5.7e−16` relative; `S_R(2)` matches `115/1614176`.
- Generic `m⁴+n⁴` and `(m²+n²)²` confirm `all=ζ(4s)·prim`; `m²+n²+1` fails. (`s=1` quartic ratios differ by `~1e−7`, consistent with `N^{-2}` tails.)
- Slow `s=3/4` convergence is expected: primitive and all tails have different leading densities (boundary effect `N^{2−3s}=N^{-1/4}`); Richardson extrapolation with the observed exponent gives `1.465` vs `ζ(9/4)=1.4602` at `N=2000`.

## 4. Literature check: classical vs packaging

Web searches (Dec 2026) found directly relevant classical sources:
- **W. G. Nowak, "Primitive lattice points in starlike planar sets", Pacific J. Math. 179 (1997) 163–173**, `https://msp.org/pjm/1997/179-1/pjm-v179-n1-p08-p.pdf`: exactly `B_D(x)=Σ_m μ(m)A_D(x/m²)`, the Dirichlet series `Z_D(s)f_y(2s)` with `f_y` the Möbius tail, and a conditional-on-RH asymptotic governed by zeros of `ζ`; the `d=2` prototype.
- **W. G. Nowak, "Primitive lattice points inside an ellipse", Czechoslovak Math. J. 55 (2005) 519–530**, `https://arxiv.org/pdf/math/0307279`: eq. (1.8) is `Σ_{gcd(m,n)=1}Q(m,n)^{-s}=ζ_Q(s)/ζ(2s)`; Perron integral with `ζ_Q(s)/ζ(2s)`; zeros of `ζ` obstruct unconditional `θ<1/2`; proves `∫_1^Y|R(x)|dx≫Y^{1/4}` (the `x^{1/4}` lower bound is *caused* by the denominator `ζ(2s)`); lists the sharpest published RH upper bounds `x^{221/608+ε}` rational, `x^{33349/84040+ε}` general.
- **M. N. Huxley and W. G. Nowak, "Primitive lattice points in convex planar domains", Acta Arith. 76 (1996) 271–283**, `https://doi.org/10.4064/aa-76-3-271-283` (plus Müller, Zhai, Cao, Wu): the RH error for primitive planar lattice counts is a long-standing technical problem, not simply `x^{1/4+ε}`.
- **Shintani zeta functions / content decomposition.** Shintani's zeta over `SL₂(Z)\V_Z` of binary cubic forms uses `|Disc|^{-s}`; content `g` scales discriminant by `g⁴`, and Shintani's Möbius inversion on fourth powers (`Σ_{nk⁴≤x}h_r(n)=2^{-1}ζ(2)ζ(4)x+...`) is classical (`https://mathoverflow.net/questions/109561/...`; Shintani 1975). Thus all-form Shintani zeta = `ζ(4s)` times primitive-form zeta, precisely Theorem 1 with `d=4`. Shintani continuation/poles (`s=1,5/6`) are proved (`https://people.math.sc.edu/thornef/shintani-proceedings-final.pdf`, `https://www.ms.u-tokyo.ac.jp/journal/pdf/jms120206.pdf`); Taniguchi/Datskovsky–Wright give functional equations.
- **Height zeta / Manin.** Height zeta functions use Möbius inversion to remove coprimality: Peyre's survey `https://www-fourier.univ-grenoble-alpes.fr/~peyre/publications/textes/universal.pdf`, Chambert-Loir–Tschinkel `https://webusers.imj-prg.fr/~antoine.chambert-loir/publications/papers/pbhecvg1.pdf`; same `G_m` scaling/Möbius mechanism. A recent tropical-zeta note `https://arxiv.org/abs/2604.21709` states `Z_K(s)=ζ(s)Z_K^{prim}(s)` from homogeneity.
- **Witten/root-system values.** Witten's volume formula / Zagier gives `ζ_{A₂}(2)=π⁶/2835`, `ζ_{B₂}(2)=π⁸/8400`, `ζ_{G₂}(2k)∈Qπ^{12k}` (`round9/witten-so5.md`, `round10/eisenstein-witten.md`). The exact identities `Z_Δ=ξ_{B₂}/[(1+2^{-2s})ζ(4s)]` and `S_R=A_{G₂}/[(1+3^{-3s})ζ(6s)]` appear to be new explicit combinations, not textbook statements.

**Verdict.** (a) `Z_all=ζ(ds)Z_prim` is classical/folklore in special cases (`d=2` lattice points, `d=4` Shintani content, height zeta). (b) "Poles at `ρ/d`, error scale `X^{1/(2d)}`" is classically understood in principle for `d=2` and implicit in Shintani content. (c) The systematic rational-scale ladder `d=2,3,4,6` and explicit root-system realizations plus local-factor bookkeeping are new **packaging**, not a new analytic theorem.

## 5. Scale-spectrum conjecture (precise form)

Let `(G,V)` be a reductive prehomogeneous vector space over `Q` with relative invariant `F` of degree `d>0` (or `C` a rational polyhedral cone with homogeneous height `F` of degree `d`), and `Z_F(s)=Σ_{v∈C∩Z^n}F(v)^{-s}`. Assume:
- (C1) `Z_F` has meromorphic continuation to `Re s>θ` for some `θ<1/(2d)`, with at most polynomial vertical growth;
- (C2) its poles in `Re s>0` are finite ("geometric poles") except the scaled-zero family;
- (C3) for every nontrivial zero `ρ` of `ζ` with `Re(ρ/d)>θ`, `Z_F(ρ/d)≠0` (non-cancellation); assume zeros simple for simplicity.

**Conjecture (scale-spectrum).** (i) The primitive zeta `Z_F^{prim}=Z_F/ζ(ds)` (up to finite local bad-prime factors) continues to `Re s>θ`, and in `Re s>0` its poles are exactly: poles of `Z_F` (with possible zero cancellation at `s=1/d`), points `s=ρ/d` for nontrivial zeros `ρ` of `ζ` (on `Re=1/(2d)` under RH) with residue `Z_F(ρ/d)/(dζ'(ρ))`, and possibly `Re=0` poles from local factors.
(ii) Under RH and the Perron-growth hypothesis `(L)`, `N_F^{prim}(X)=Σ_{β geometric}c_βX^β+O(X^{1/(2d)+ε})`; the error exponent is the reciprocal `1/d` of the height degree with `1/2` from the Riemann zero line.
(iii) **Scale spectrum.** For a rational variety/root-system chamber whose height factors into homogeneous pieces of degrees `d_1,...,d_r`, the scales visible in primitive height zetas are contained in `{d_i}` and their products; for rank-2 root systems primitive Witten zetas see `d=2` (`A₁×A₁`), `d=3` (`A₂`), `d=4` (`B₂`), `d=6` (`G₂`), while the quadratic norm axis sees `d=2`.

**First falsifiable tests.** `A₂,G₂` Witten continua are known (`d=3,6`), so non-cancellation at `Z_{A₂}(ρ/3)`, `A_{G₂}(ρ/6)` is testable; binary cubic Shintani (`d=4` content) is a testbed with known continuation; general quartics (`m⁴+n⁴`) need new continuation, so only Theorem 1 is currently provable there.

## 6. Open gaps / next steps

1. **Close `(L)` for `d=2`?** Exactly the classical open problem of improving RH error for primitive ellipse lattice points beyond `x^{221/608+ε}` toward `x^{1/4+ε}`; do not claim it follows from our formalization.
2. **Non-cancellation for `A₂,B₂,G₂`.** Prove `Z_{A₂}(ρ/3)≠0`, `ξ_{B₂}(ρ/4)≠0`, `A_{G₂}(ρ/6)≠0` for nontrivial zeros `ρ`; currently only formal.
3. **Full explicit formula with zero sum** for `Z_Δ` and `S_R`: requires rigorous contours with vertical growth bounds for `ζ_{B₂}`, `A_{G₂}` (the round-10 gap `(L)`). The `Re=0` poles from `1+2^{-2s}`, `1+3^{-3s}` can be written as bounded oscillatory terms.
4. **Formalize the monoid variant** `Z_all=ζ_M(ds)Z_prim` and self-similarity factors `(1-p^{-ks})` in Lean using catalog `NumberTheory/Zeta.lean`/`SpectralZeta.lean`; state Theorem 1 as an abstract `tsum` identity (Perron in Lean is heavy).
5. **Generic quartic continuation:** for `F=m⁴+n⁴` only the convergence-half-plane identity is known; no meromorphic continuation to `Re s>1/8`, the main obstacle beyond root-system Witten cases.
6. **Test individual zero residues:** compute `Z_{A₂}(ρ/3)` and `ξ_{B₂}(ρ/4)` and compare oscillation frequencies `Im(ρ)/d` with counting residuals beyond aggregate error scaling; round-10 data only show error magnitude, not individual `γ` frequencies.
