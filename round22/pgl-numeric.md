# Round 22 — Independent numerical/exact verification of the PGL rational height-zeta family

**Date:** 2026-12-30. **Scope:** read-only w.r.t. `~/lean`; all new files under `~/newmath`.
**Script:** `../experiments/pythagorean_zeta_round22_pgl_numeric.py`
**Output:** `../experiments/output_round22_pgl_numeric.txt` (exit 0, ~7.5 s).
**Read first:** `round21/pgl-height-zeta.md`, `round19/zero-sum-2.md`, `round21/SUMMARY.md`,
and Catalog read-only `~/lean/Catalog/Algebra/PGLQuotient/*` and
`~/lean/Catalog/Algebra/ReciprocalZeroHarmonics/*`.

## 0. Verdict box

1. **[EXACT ENUMERATION — CONFIRMED]** The Catalog `VertexModel.lean` gap model was implemented
   literally with `Fraction` arithmetic. Exact height-level coefficients
   `A_d(N)=sum_{heightExp=N} vertexWeight` were enumerated for `q=2,3,5`, `d=2,3,4`
   (`N<=40,28,20`). They agree **coefficientwise, with 0 mismatches**, with the Taylor
   coefficients of Round-21 `F_d(w)=N_d(w)/[(q^d-1)P_{d-1}(q)prod_{k=1}^{d-1}(q^k-w)]`.
   Finite enumeration plus the exact partial-fraction tail equals `F_d(1)=d/[P_d(q)P_{d-1}(q)]`
   exactly in all 9 cases. This upgrades the Round-21 output's `w=1`/cutoff-only direct check.
2. **[ALGEBRAIC — CONFIRMED]** Symbolically (SymPy) for `d=2..6`, the reported residue formula
   equals `-d c_k/(log q q^k)` at every `w=q^k`, and the partial-fraction decomposition holds
   exactly at `q=2,3,5`. Numeric residues `Res_{s=dk}` at `q=2,3` reproduce Round-21 values
   (e.g. `q=2,d=4: -0.0114499606, +0.0486623327, -0.0558185581`). Periodicity
   `Z_d(s+2pi i d/log q)=Z_d(s)` held to `1.2e-52`; `w(s_{k,m})=q^k` to `2e-50`.
3. **[EXACT CUSP TAIL — CONFIRMED]** Using only exact enumerated `A_d(N)` for `N<=Ncut`,
   plus the exact rational tail `N>Ncut` from partial fractions, the tail identity matched the
   closed log-periodic formula with **0 rational mismatches** at five thresholds
   `T=1,q,q^2,1.3,5` for every `q=2,3,5`, `d=2,3,4`. The simplified exact form is
   `M_d(T)=sum_k c_k/[q^k(q^k-1)] q^{-k floor(d log_q T)}`, manifestly rational for rational `q,T`.
   Finite sequences at `n=60` confirm `liminf=A_d`, `limsup=q A_d` (e.g. `q=2,d=2`
   `0.5 -> 0.999807 -> 1`, `q=2,d=3` `0.083333 -> 0.166635 -> 0.166667`), and
   log-average equals `-Res_{s=d}Z_d/d` and the exact integral to all printed digits.
4. **[FOURIER/POLE EXPANSION — CONFIRMED]** Exact identity
   `c_k/[q^k(k logq-2pi i m)]=-Res_k/s_{k,-m}` holds to `1.7e-52`; symmetric pole-lattice
   truncations at `|m|<=400` match exact `M_d(T)` with errors `2.4e-5` (`d=2,q=2`),
   `1.4e-6` (`d=3,q=2`), `4.2e-8` (`d=4,q=2`), `8.0e-5` (`d=2,q=3`), `1.7e-7` (`d=3,q=3`),
   consistent with the expected `O(1/M)` tail.
5. **[PRIMITIVE SCALED ZEROS — CONFIRMED, WITH ONE CORRECTION]** For `q=2,3,5`,
   `d=2,3,4` and the first 25 Riemann zeros, all `Z_d(rho/d)` and residues
   `Z_d(rho/d)/(d zeta'(rho))` are nonzero (min `|Z|` from `0.0295` at `q=2,d=2` down to
   `1.4e-12` at `q=5,d=4`; min residue magnitude `6.1e-3` down to `2.7e-13`). Trivial zeros
   `-2n/d`, `n=1..5`, also nonzero; `d Z_d(1/d)>0` at all tested `q=2,3`, `d=2,3,4` (e.g. `q=2`: `1.80005454, 0.17266156, 0.00276185`); numerator zeros remain zeros to `~1e-52`.
   The analytic circle lower bound is positive and matches grid minima (0 failures). Laurent
   residue checks at `rho_1/d` match to `2e-18`.
   **Correction to Round-21 §4 wording:** original vertical poles `s_{k,m}` have residue
   `Res_k / zeta(d s_{k,m})`, **not** `Res_k/zeta(d^2 k)` for `m!=0`. Only `m=0` has
   `d s_{k,0}=d^2 k`. Numeric differences: `q=2,d=2,m=1` 2.5%, `q=3,d=2,m=1` 13.4%.
   Also `zeta(d s_{k,m})!=0` is numerically true in tested cases but is not proved by Round 21.
6. **[PRIMITIVE MÖBIUS/SMOOTHED TEST — CONFIRMED]** `1/zeta(ds)` Möbius inversion was checked
   exactly (`sum_{d|n}mu(d)=delta_{n1}` for `n<=200`, 0 failures) and by truncated Möbius
   evaluations `Z_d(s) sum_{n<=M} mu(n)n^{-ds}` matching `Z_d(s)/zeta(ds)` to relative
   `1e-9` at `M=5000` in `ds>1`. A Gaussian-smoothed **small-height** primitive shell
   (`X<1`, where closing left isolates scaled zeros) was computed directly by Möbius pushforward
   over up to 400000 `n` and compared with first 20 scaled zero pairs plus first 8 trivial zeros:
   relative residual `6.0e-8` (`q=2,d=2`), `4.6e-8` (`q=3,d=2`), `3.4e-16` (`q=2,d=3`),
   `1.9e-16` (`q=2,d=4`). This numerically verifies the predicted scaled-zero oscillation.
7. **[RECIPROCAL-ZERO-HARMONICS — CONFIRMED]** Scaled pair identity verified symbolically and
   numerically; first 25 zeros give scaling ratios exactly `1,2,3,4,6` to 12 digits. Window
   certificates for `d=2,3` give zero below `gamma_1/d`, positive `Re sum` equal to paired sum
   above it, and satisfy the stated lower bound. Vieta chords for
   `Q_d(w)=prod(q^k-w)` and `N_d(w)=1+...+w^{d-1}`, and rational truncation chords
   `-A_1/A_0` (e.g. `-7/4` at `q=2,d=3,N=4`), match exactly. Vertical-lattice `coth` identity
   holds with imaginary part `0` and errors halving from `M=100` to `M=400` (`~1e-4` at `M=400`).

## 1. Exact conventions and discrepancies found

* **Model is not the finite group `PGL_d(F_q)`.** Catalog `PGLQuotient/VertexModel.lean`
  models vertices of the standard arithmetic quotient of the Bruhat–Tits building of
  `PGL_d(F_q((t^{-1})))` by `PGL_d(F_q[t])`, parametrised by gaps
  `Vertex d = Fin(d-1) -> N` (dominant coweights `lam_i=sum_{k>=i} g_k`). The mass is
  `vertexWeight = 1/(q^endDim prod_i(1-q^{-blockRank i}))` with
  `endDim=sum_{i,j} max(0,lam_i+1-lam_j)` (Lean `Nat` truncation at 0) and
  `heightExp=sum_k(d-1-k)g_k`, `height=q^{heightExp/d}`.
* **Normalisation.** `Z_d(s)=sum_g vertexWeight*height^s` is the `GL`-normalised vertex mass
  (`A_d(0)=1/|GL_d(F_q)|`); the `PGL`-normalised mass would multiply by `(q-1)`. All Round-21
  formulas verified here are for the displayed `GL`-normalised `Z_d`. The `PGL` volume formula
  `(q-1)*F_d(1)=d/(...)` still follows by the same factor; residues/tails scale by `(q-1)`.
* **Round-21 residue wording at vertical poles.** Round-21 §4 says original rational poles
  remain poles "with residues divided by `zeta(d^2 k)`". This is correct only on the real
  axis `m=0`; for `s_{k,m}=dk+2pi i m d/log q`, the divisor is
  `zeta(d s_{k,m})=zeta(d^2 k+2pi i m d^2/log q)`. Numeric check in `[3c]` of the output
  shows up to 13.4% difference. The all-real-axis residue statement and the pole locations
  remain correct; nonvanishing of `zeta(d s_{k,m})` at `m!=0` is a numerical observation here,
  not a proved claim.
* **"Coefficients of `Z_d(w)/zeta(ds)`" need interpretation.** `Z_d(s)=F_d(q^{s/d})` is
  rational in `w=q^{s/d}`, not a standard Dirichlet series `sum a_n n^{-s}`; it has no canonical
  multiplicative coefficient sequence. We therefore verified: (i) exact `A_d(N)` coefficients
  of `F_d`; (ii) exact Möbius divisor convolution for `1/zeta(ds)`; (iii) truncated Möbius
  evaluation of the quotient on `Re(ds)>1`; (iv) the genuine inverse-Mellin Möbius pushforward
  of the vertex height measure, compared with scaled-zero + trivial-zero residues. The report's
  structural nonvanishing `Z_d(rho/d)!=0` is independent of this coefficient question.
* **Round-21 `output_round21_pgl.txt` direct enumeration check** only printed `w=1` with cutoffs;
  the exact coefficientwise comparison here strengthens and confirms it. No mismatch was found
  in any Round-21 displayed formula except the `m!=0` residue wording above.

## 2. Exact enumeration / rational-function details (`[1]`, `[1b]`)

* Enumeration loops over all gap tuples with `heightExp<=Ncut` and uses exact `Fraction`
  weights. Counts of mismatches against both the Taylor recurrence and partial-fraction
  `A_d(N)` are zero across all 9 `(d,q)` cases.
* Sample exact coefficients: `q=2,d=3`: `A(0..2)=(1/168,1/96,5/384)`; adding the exact tail
  gives `F_3(1)=1/21`. `q=2,d=4`: `A(0..2)=(1/20160,1/10752,31/258048)`, `F_4(1)=4/6615`.
  `q=3,d=4`: `F_4(1)=1/3461120`.
* Symbolic residue/pole checks pass for `d=2..6` at `q=2,3,5`; the all-rank denominator has
  `d-1` simple pole lattices at `w=q^k`, i.e. `s=dk+2pi i m d/log q`, and zeros of `N_d(w)`
  at `w=zeta_d^n`, `d∤n`, giving `s=2pi i n/log q` with `d∤n`. Numerically verified periodicity
  and `w(s_{k,m})=q^k`.
* No zero/pole cancellation in the rational formula was found; the pole residues at `q=2,3`
  are displayed in the output for `d=2,3,4`.

## 3. Cusp tail, liminf/limsup, log-average, Fourier (`[2]`–`[2c]`)

* Exact identity used in the verification:
  `M_d(T)=sum_{N>=floor(d log_q T)+1} A_d(N)=sum_{k=1}^{d-1} c_k/[q^k(q^k-1)] q^{-k floor(d log_q T)}`,
  `N0=floor(d log_q T)+1`, equivalent to Round-21's
  `sum c_k/[q^k(q^k-1)] T^{-kd} q^{k{d log_q T}}`. At rational `q,T`, every term is rational.
* All 45 exact threshold comparisons (9 cases x 5 thresholds, including exact boundary
  `T=1,q,q^2` and generic `T=1.3,5`) matched with zero rational difference between
  enumeration+tail and closed periodic form. Example `M_2(1)=1/2`, `M_2(2)=1/4`.
* Leading coefficient `A_d=c_1/[q(q-1)]`; sequences at `n=60` with `floor=60` and
  fractional parts `0` and `1-1/60^2` approach `A_d` and `q A_d` from below (output table).
* Log-average: `-Res_{s=d}Z_d/d`, exact closed form
  `1/[q^{d-1}(q-1)P_{d-1}(q)P_{d-2}(q) log q]`, and numerical quadrature of `A_d q^u`
  agree to all printed digits for all six `(q,d)` pairs (`q=2,d=2: 0.72134752044448` ...).
* Fourier coefficients and pole-lattice sum match as stated; errors scale as `O(1/M)`.
  The leading term dominates `T^d M_d(T)` and subleading periodic terms are
  `O(T^{-(k-1)d})`, as predicted.

## 4. Primitive quotient / scaled zeros / Möbius (`[3]`–`[3e]`)

* **Exact nonvanishing mechanism.** For a nontrivial zeta zero `rho` (`0<Re rho<1`), put
  `w=q^{rho/d^2}`. Then `|w|=q^{Re rho/d^2}` lies in `(1,q^{1/d^2})`, strictly inside the
  disk containing no zeros of `N_d` (all zeros on `|w|=1`) and no poles `w=q^k` (`k>=1`).
  Numeric minimum on circle `|w|=q^{1/(2d^2)}` agrees with the triangle-inequality lower bound
  (`q=2,d=2: 0.009761905`; `q=2,d=3: lb 1.867e-4 < grid 2.678e-4`;
  `q=2,d=4: 1.037936e-6`), and grid tests for all 9 cases passed.
* **Detailed values** at `q=2` for the first three zeros reproduce Round-21 values (e.g.
  `d=2, rho_1: |w|=1.090508, Z_d=-0.00111950+0.08143294i`). Summary minima over all 9 cases
  with 25 zeros and 5 trivial zeros are in `[3]` of the output; nothing vanishes.
* **Zeros/principal parts.** `d*Z_d(1/d)>0` at tested `q=2,3`; Laurent quotient
  `eps*Z_prim(rho_1/d+eps)/Res` differs from 1 by `<=2.1e-18`; numerator-zero evaluations
  give `|Z_d|<=4.7e-52`. At `s=1/d`, `Z_prim` has a simple zero (from the pole of `zeta(ds)`).
* **Original poles.** At `m=0`, residue `Res_k/zeta(d^2 k)`; at `m=1`, residue is
  `Res_k/zeta(d s_{k,m})` and differs numerically as noted in §1. Values and relative
  differences are in `[3c]`.
* **Möbius inversion.** Divisor identity checked exactly; truncated Möbius sums converge to
  the quotient (`s=1.25,0.85,0.65,1.3`, `ds>1`; relative errors drop from `~3e-3` at `M=10`
  to `~1e-9` at `M=5000`). See `[3d]`.
* **Smoothed scaled-zero oscillation (`[3e]`).** For `phi(u)=exp(-u^2/(2H^2))`, `H=0.4`,
  the direct Möbius pushforward shell at small height `X=10^{-6}`,
  `S_prim(X)=sum_{n<=Nmax} mu(n) sum_N A_d(N) phi(log(X n^d)-N logq/d)`,
  was compared with
  `sum_{rho nontriv} 2 Re[M(rho/d) Z_d(rho/d)/(d zeta'(rho)) X^{-rho/d}]`
  `+ sum_{n=1}^{8} M(-2n/d) Z_d(-2n/d)/(d zeta'(-2n)) X^{2n/d}`,
  where `M(s)=H sqrt(2pi) exp(H^2 s^2/2)`. Including only first 20 nontrivial zeros and
  first 8 trivial zeros gives relative residuals `6.0e-8, 4.6e-8, 3.4e-16, 1.9e-16`
  for `(q,d)=(2,2),(3,2),(2,3),(2,4)`. For `(2,2)`, the nontrivial part is `0.02301278`
  and trivial part `-7.85e-6`, confirming that the scaled-zero pair sum is the dominant
  oscillatory term. This is numerical evidence for the predicted scaled-zero signal,
  not a proof of zero simplicity or of arbitrary smoothing limits.

## 5. ReciprocalZeroHarmonics checks (`[4]`)

* Exact SymPy simplification:
  `1/((1/2+it)/d)+1/((1/2-it)/d)=d/(1/4+t^2)`.
* First 25 known zeros (`mp.zetazero`) give paired sums
  `0.0166605861901, 0.0333211723803, 0.0499817585704, 0.0666423447605, 0.0999635171408`
  for `d=1,2,3,4,6`, with ratios exactly `1,2,3,4,6` to 12 digits.
* Window tests `d=2,3` around `gamma_1/d` and `gamma_2/d`: below `gamma_1/d` sum is `0`;
  just above gives `0.00999798` (`d=2`) / `0.01499697` (`d=3`) equal to the paired sum and
  above the stated lower bound; between `gamma_1,gamma_2` one zero persists; above
  `gamma_2/d` two zeros contribute. Real complex reciprocal sum equals paired sum.
* Vieta: exact rational chords `-Q_d'(0)/Q_d(0)=sum_{k=1}^{d-1}q^{-k}` and
  `-N_d'(0)/N_d(0)=-1` hold for all tested `q=2,3,5`, `d=2,3,4` (examples printed in output);
  rational truncation chords `-A_d(1)/A_d(0)` match exact polynomial evaluations for
  `(q,d,N)=(2,3,4), (3,2,5), (2,4,6)`.
* Vertical-lattice identity:
  `sum_{m in Z} 1/(dk+2pi i m d/log q)=(log q/(2d))coth(k log q/2)`.
  Symmetric truncations have zero imaginary part and errors `~1e-4` at `M=400`, roughly
  halving from `M=100`, consistent with the `1/M` principal-value tail.

## 6. Status, caveats, and prior art

* **Exact/proved (re-verified here):** rational identity and exact rational coefficients
  (`Fraction` enumeration), residue formula and partial fractions (`SymPy d<=6`), exact
  periodic tail at rational thresholds, exact Fourier/pole coefficient identity, exact
  nonvanishing structural bound for `Z_d(rho/d)` (analytic modulus argument), exact Vieta
  chords and divisor Möbius convolution for `1/zeta(ds)`, exact scaled pair identity.
* **Numerical:** first 25 zeta zeros and first 5–8 trivial zeros (mpmath `zetazero`/`diff`
  at 50 dps; RH/line location is numerical input, not proved here), circle grid minima,
  Laurent checks, pole-lattice truncations, coth truncation errors, smoothed primitive
  residual, and window sums. All nonzero margins and residuals are reported above.
* **Conditional/heuristic:** interpreting `Z_d^{prim}` as a primitive height measure via
  Möbius pushforward is exact as a Dirichlet-series operation in `Re(ds)>1`, but the
  smoothed explicit formula with infinitely many scaled/trivial zeros is tested by truncation
  only; no claim is made about simplicity of zeros, growth bounds, or the size of the
  remainder for non-smooth weights. The corrected `m!=0` residues require nonvanishing
  `zeta(d s_{k,m})` (checked numerically for small cases, not proved).
* **Prior art:** no new literature search was performed; the Round-21 report's attribution
  to `arXiv:2607.28433` (full lattice-minima height; periodic refinement left open) and
  classical building/Selberg references stands as read-only context. This round adds
  independent exact/numerical confirmation and the residue correction, nothing more.
* **Files and hygiene:** script `~/newmath/experiments/pythagorean_zeta_round22_pgl_numeric.py`,
  output `~/newmath/experiments/output_round22_pgl_numeric.txt`, report
  `~/newmath/round22/pgl-numeric.md`. No file under `~/lean` was created, modified, or
  deleted; all Catalog reads were read-only.
