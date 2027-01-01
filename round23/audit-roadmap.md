# Round 23 — Independent audit of Round 22 claims, significance reassessment, and field-changing roadmap

**Date:** 2026-12-31. **Scope:** read-only `~/lean`; all writes under `~/newmath`.  
**Script:** `~/newmath/experiments/pythagorean_zeta_round23_audit.py`  
**Output:** `~/newmath/experiments/output_round23_audit.txt` (exit 0, exact SymPy/mpmath).

## 0. Bottom line

1. **The general root-system face theorem is algebraically correct as a theorem, but the Round-22
   implementation and all non-simply-laced explicit formulas are wrong.** The Round-22 script's
   `positive_roots` used the **row** action of the Cartan matrix instead of the column action
   (equivalently, it computed positive roots of the dual root system). Because simply-laced Cartan
   matrices are symmetric, the `A` and `D4` formulas survive; the `B2/C2`, `B3/C3`, and `G2`
   positive-root heights `H_i` are transposed relative to the fundamental weights `c_i`. The
   script then combined the dual `H` with the original `c`—a hybrid root datum that is not any
   split reductive group—so the reported `C2,ω1`, `G2,ω1`, `G2,ω2`, `B3,ω3`, `C3,ω1` rational
   functions, abscissae, poles, residues, tails, and non-cancellation tables are wrong. The
   corrected `C2,ω2` (equivalently `B2,ω1`) formula is unaffected because its two `p_i` are equal,
   and `D4`, `A_{d-1}`, `A3,ω2` are unaffected.
2. **Two paper-level errors independent of that bug:** (i) Corollary 2.2's displayed `F_{A,ω1}`
   is the **GL** formula (missing a factor `q-1`); the face sum is adjoint, `(q-1)F^{GL}`. The
   surrounding wording also inverts the GL/adjoint direction. (ii) Theorem 3.1's `(3.6)` and
   definition of `A` have an extra factor `α=q^{σ/D}`: the true leading tail is
   `C α^{-N}/(α-1)=T^{-σ}C/(α-1)α^{(σ/D){...}}`, so `liminf=C/(α-1)`,
   `limsup=Cα/(α-1)`. The log-average formula and C2,ω2 example `1/84` are correct and contradict
   the printed `A=Cα/(α-1)`.
3. **Other checked identities are sound:** A-case rational form, partial-fraction and residue
   formula `(3.2)` (exact symbolically `d=2..5`), vertical periodicity, convergence abscissa,
   general tail `R_j` including D4's double pole, `A3,ω2`, D4 triality, reciprocal-zero pair
   identity. The corrected divisor at vertical poles is `ζ(d s_{k,m})`; moreover it is **trivially
   nonzero** since `Re(d s_{k,m})=d²k≥4>1`, not merely a numerical observation.
4. **Lean audit:** no hidden axioms/`sorry` in the new PGL, gln-artin, or MZV source. We re-ran
   `scripts/check_axioms.lean` in all three projects. PGL (22 decls) and gln-artin (19 decls)
   depend only on `[propext, Classical.choice, Quot.sound]`; MZV rel0 uses two standard axioms,
   while `Mzv/ShuffleTwoTwo.lean` uses `native_decide` (`Lean.ofReduceBool`,
   `Lean.trustCompiler`), honestly disclosed. Substantive limits: PGL Lean is only rational
   algebra (no identification/analytic ζ), gln-artin Hilbert fields are existential `L` (no class
   numbers/explicit fields, no real places, no analytic L-functions), and MZV Lean proves only
   `rel0` plus a finite shuffle list, not the level-2 relations.
5. **Significance:** the PGL/root-system height-zeta family is a clean new exact rational-scale
   statement after correction, but it is not yet a major theorem; it currently reads as an
   elementary mass generating function plus CAS/formula work. The genuinely substantial assets
   are the exact primitive non-cancellation family, the explicit Od-T/mean-square analytic
   program, and (conditionally) the level-2 MZV certificates. The class-group inverse is an exact
   oracle/algebraic theorem with no cryptographic/algorithmic breakthrough; Maass detection is a
   finite-window numerical signal plus a conditional smoothed theorem.

## 1. Root-system / face-theorem red-team findings

### 1.1 Root-data bug (confirmed independently)

Using standard Bourbaki Cartan matrices `A_{ij}=<α_i,α_j^∨>` and correct positive roots via
column reflection (`s_i: m_i -> m_i - Σ_j m_j A_{ji}`):

| type, weight | correct `H` | correct `(p,D,σ)` | Round-22 `H` | Round-22 `σ` | status |
|---|---|---|---|---|---|
| `C2,ω1` | `(4,3)` | `p=(2,1), D=2, σ=4` | `(3,4)` | 3 | formula/σ wrong |
| `C2,ω2` | `(4,3)` | `p=(1,1), D=1, σ=3` | `(3,4)` | 3 | formula happens correct |
| `B2,ω1` | `(3,4)` | `p=(1,1), D=1, σ=3` | `(4,3)` | 3 | formula happens correct |
| `B2,ω2` | `(3,4)` | `p=(1,2), D=2, σ=4` | `(4,3)` | 3 | formula/σ wrong |
| `B3,ω3` | `(5,8,9)` | `p=(1,2,3), D=2, σ=6` | `(6,10,6)` | 4 | formula/σ wrong |
| `C3,ω1` | `(6,10,6)` | `p=(2,2,1), D=2, σ=6` | `(5,8,9)` | 5 | formula/σ wrong |
| `G2,ω1` | `(10,6)` | `p=(2,1), D=1, σ=5` | `(6,10)` | 3 | formula/σ wrong |
| `G2,ω2` | `(10,6)` | `p=(3,2), D=1, σ=3` | `(6,10)` | 2 | formula/σ wrong |
| `D4,ω1/3/4` | `(6,10,6,6)` | `p` permuted, `D=2, σ=6` | same | 6 | correct; triality equal |
| `A3,ω2` | `(3,4,3)` | `p=(1,2,1), D=2, σ=4` | same | 4 | correct |

Corrected explicit formulas from the audit (all denominators include the listed factors):

* `C2,ω1 = B2,ω2 = (q+w)(w+1) / [(q-1)^2(q+1)^2(q^2+1)(q^2-w)(q^3-w)]`,
  `D=2, σ=4` (paper's displayed `C2,ω1` is a nonexistent hybrid cubic).
* `C2,ω2 = B2,ω1 = [w^2+(q^3+2q^2+2q+1)w+q^3] /`
  `[(q-1)^2(q+1)^2(q^2+1)(q^3-w)(q^4-w)]`, `D=1, σ=3` (paper correct).
* `B3,ω3 = (q+w)(q^2+w)(w+1) /`
  `[(q-1)^3(q+1)^3(q^2+1)(q^3-w)(q^4-w)(q^5-w)(q^2-q+1)(q^2+q+1)]`, `D=2, σ=6`.
* `C3,ω1 = (w+1)(q^5+q^4w+q^3w+q^2w+qw+w^2) /`
  `[(q-1)^3(q+1)^3(q^2+1)(q^3-w)(q^5-w)(q^6-w)(q^2-q+1)(q^2+q+1)]`, `D=2, σ=6`.
* `G2,ω1 = (q^5+q^4w+q^3w+q^2w+qw+w^2) /`
  `[(q-1)^2(q+1)^2(q^5-w)(q^6-w)(q^2-q+1)(q^2+q+1)]`, `D=1, σ=5`.
* `G2,ω2 = (q^7+q^6w^2+q^5w^2+q^4w^2-q^4w-q^3w^3+q^3w^2+q^2w^2+qw^2+w^4) /`
  `[(q-1)^2(q+1)^2(q^3-w)(q^{10}-w^3)(q^2-q+1)(q^2+q+1)]`, `D=1, σ=3`.

The audit verifies every corrected formula against direct coweight enumeration using the mass
formula `(2.3)` at `q=2,w=0.3` (differences `3e-15` to `9e-22`), and verifies `D4` reducible to
the paper formula and triality `ω1=ω3=ω4`. The Round-22 direct-enumeration check did not catch
the bug because it used the same transposed positive roots.

### 1.2 Consequences for poles, residues, tails, non-cancellation

All Round-22 table entries for the affected types are wrong: e.g. `C2,ω1` has `σ=4`, not 3, and
simple poles `w=q^2,q^3` (not `q^3-w^2` and `q^4-w`); `G2,ω1` has `σ=5` (not 3); `G2,ω2` has
`σ=3` (not 2) and poles `w^3=q^{10}`, not the printed `q^2, q^5, -q^5` list. Correctly
recomputed rightmost values are in `output_round23_audit.txt`; their listed residues/tails in
`round22/pgl-general.md`, Table 1, §3.3, and the paper must be regenerated or deleted.

Corrected non-cancellation annulus check (`1<|w|<q^{1/(Dσ)}`) for numerator roots at `q=2,3`:
`C2,ω1`, `B2,ω2`, `C2,ω2`, `B2,ω1`, `B3,ω3`, `C3,ω1`, `D4,ω1` all have **zero** roots in
the annulus. For `C3,ω1` the small root modulus is `1.1076` at `q=2`, `2.0604` at `q=3`
against annulus upper `1.0595`, `1.0959`; an elementary lower bound `>q/2` or similar is
plausible, so the paper's "checked only" caveat is conservative. For corrected `G2`:

* `G2,ω1`: one root modulus `1.1076` lies inside `(1,2^{1/5}=1.1487)` at `q=2`; for
  `q=3,4,5,7,8,9,11` the root modulus exceeds `q^{1/5}`. The caveat is real but narrow (`q=2`
  among tested primes), not the global cubic-root obstruction claimed for the wrong formula.
* `G2,ω2`: two conjugate roots of modulus `1.0141` at `q=2`, `1.4169` at `q=3`, inside the
  respective annuli `q^{1/3}=1.2599,1.4422`; for `q=4,5,7,8,9,11` the root modulus is
  `~√q > q^{1/3}` and outside. Thus non-cancellation for corrected `G2` is still not proved by
  the modulus argument uniformly (small `q` exceptions), but the paper's printed root moduli
  and annulus upper bounds are for the wrong hybrid formula.

At the first three zeta zeros, correctly recomputed `|Z_corr(ρ_j/σ)|` are all nonzero:
`C2,ω1` (`σ=4`) `0.00326,0.00154,0.000876`; `G2,ω1` (`σ=5`)
`8.77e-5,1.71e-5,2.44e-5`; `G2,ω2` (`σ=3`) `1.78e-4,2.76e-5,1.67e-4`; `B3,ω3`
`2.50e-6,1.75e-6,1.34e-6`; `C3,ω1` `2.63e-6,1.95e-6,1.55e-6`; `D4,ω1`
`5.01e-8,3.71e-8,2.97e-8`. Still numerical only for G2.

### 1.3 Confirmed exact identities

* **A-case:** face sum equals `(q-1)F_d^{GL}` for `d=2..5`; `σ=d`; `F_d^{GL}` as Round 21.
* **Residues:** formula `(3.2)` matches `Res_s=Res_w·d/(log q q^k)` exactly for `d=2..5`.
* **Cusp tail:** general `R_1,R_2` and double-pole D4 test match direct coefficient sums to
  `~1e-39`; `C2,ω2` closed tail matches truncation to `~1e-65`; `C/(8-1)=1/84`.
* **Factor-α paper bug:** at `α=8`, correct `A=C/(α-1)=1/84=0.01190476`; paper's
  `A=Cα/(α-1)=2/21=0.0952381` is `8×` too large, while paper line 234 and report §3.2 use
  `1/84`. Correct `(3.6)-(3.7)`:
  `T^σM=Cα^{-N}/(α-1)+...`, `liminf=C/(α-1)`, `limsup=Cα/(α-1)`,
  `<T^σM>=-Res_σ Z/σ`.
* **Vertical divisor:** `Res_{s_{k,m}} Z/ζ(ds)=Res_{s_{k,m}}Z / ζ(d s_{k,m})`; numerical
  difference vs `ζ(d²k)` is `2.50%` (`q=2,d=2,m=1`) and `13.40%` (`q=3,d=2,m=1`), matching
  Round 22. Since `Re(d s_{k,m})=d²k≥4`, nonvanishing is unconditional by the Euler product.
* **Periodicity/zeros:** `w(s+2πid/log q)=w(s)` to `1e-46`; poles `w=q^k`; numerator zeros
  `w^d=1, w≠1`, on `|w|=1`, no cancellation in the annulus. All confirmed.
* **Reciprocal zero harmonics:** scaled pair identity `σ/(1/4+t²)` exact; Vieta/coth unchanged.
* **A normalization:** paper Corollary 2.2 prints `F_d^{GL}`, not the adjoint face sum.
  Correct formula has numerator `(q-1)(1+...+w^{d-1})`; also line 47's wording ("GL-normalised
  height zeta multiplied by q-1") is inverted: `Z^{ad}=(q-1)Z^{GL}`.

## 2. Lean / MZV / earlier-cluster audit

* **PGLHeightZeta.lean** (1003 lines): no `sorry/admit/axiom/native_decide`; build/axioms
  checked clean. The partial-fraction, pole/zero, series, tail, `A_d(0)`, and rank-2/3 theorems
  are genuine, but source-level non-cancellation is only `pglF_ne_zero_of_norm_range`
  algebra; the identification with the vertex model, analytic continuation, zeta quotient, and
  log/fractional part are openly unformalized. No discrepancy in claimed Lean scope.
* **gln-artin:** 19 declarations axiom-clean; `gln` CFT `existence_theorem` gives an
  existential finite abelian extension `L` with `Gal(L/K)≃Cl(𝒪_K)` and unramifiedness only for
  fields with no real embeddings. It does not prove class numbers `2,3`, explicit fields,
  Frobenius/Chebotarev connection, real places, or analytic L-functions. The report's claim that
  `PGLHeightZeta.lean` "contains sorry/failing goals" is stale/inaccurate for the current file
  (it has no `sorry` and builds in `rational-scale`); only a copy/version mismatch can explain it.
* **MZV:** `d2_polynomial_identity` is a genuine ring identity and our independent expansion
  confirms zero; `ShuffleTwoTwo` proves the finite list counts `(2,4,6)` using `native_decide`
  (trustCompiler axioms, disclosed). The weight-12/16 relations remain **conditional on the
  PSLQ-reconstructed rational q-table**; report §4 says this clearly, but `round22/SUMMARY.md`
  wording ("all nine weight-16 ... exact") can obscure that only **7 of 9** quotient dimensions
  lie in the W-span (2 remain outside), and that no real level-2 double-shuffle/period proof was
  found in `formal-papers`. Treat as exact algebraic/110-digit certificates, not a theorem about
  real MZVs yet.
* **Earlier clusters:** family-384 ERH is a genuine kernel-checked external Lean theorem
  (Round 13) with standard axioms; it supplies RH/ERH but not growth, `(L*)`, simplicity,
  non-cancellation, or algorithms. `(L*)` remains unproved and Round-14/15 numerics disfavour it
  near `σ=1/8` (`|A(σ+it)|≈t^{max(0,1-4σ)}` in finite range). `OD-T`/`CL-T` remain open;
  Round-19 `T^{165/119+ε}` mean-square is a proved modest improvement, still far from `T^{1+ε}`.
  Maass detection (`r_1,r_2` peaks, conditional smoothed theorem, near-degenerate pair 34/35)
  is genuine finite-window evidence but not an unconditional theorem and has no finite
  operator/quantum realization.

## 3. Brutally honest significance ranking (top five)

| rank | result | originality | publishability | what would elevate / kill it |
|---:|---|---|---|---|
| 1 | **PGL/Bruhat–Tits rational height zeta + exact periodic cusp tail + structural scaled-zero non-cancellation** (after correcting B/C/G2 and normalization) | Moderate-high: closed all-rank family and exact periodic refinement beyond Hong–Kwon; structural non-cancellation for a full zeta-scaled family is genuinely clean | Short paper / substantial note; needs corrected non-simply-laced section and comparison to Hong–Kwon | Elevate: prove face theorem in clean root-datum/Levi language, uniform non-cancellation for all minuscule weights and resolve G2 small-q, connect to an arithmetic counting application. Kill: prior-art formula already implies periodic tail or an explicit nonzero counterexample/cancellation in annulus; otherwise mostly an elementary rational identity |
| 2 | **B₂ Pythagorean rational-scale analytic program:** exact Od-T/CL-T reduction, proved mean-square `T^{165/119+ε}`, verified-RH smoothed `X^{1/8+ε}` (with external growth inputs) | High in the narrow problem; 165/119 is incremental, not field-changing | Analytic-number-theory note if sharpened; currently incremental | Elevate: prove `OD-T` / local shell `N_j≪T^ε` or a `T^{1+ε}` mean-square, giving unweighted `X^{1/4+ε}` or `1/8+ε`. Kill: a proved lower bound matching `t^{1-4σ}`/mean-square `T^{2-...}` refutes `(L*)`; a Fourier/spectral identity shortening the AFE would be major |
| 3 | **Class-group / ray-class exact twisted inverse theorem over function fields + number-field ideal pair identity** | Moderate: exact Fourier/Möbius decomposition; genus-2 C₂×C₂ and C₃ examples; “L in denominator” corrects naive scalar quotient | Modest specialized paper; risk it is an elegant tautology/Fourier inversion once stated | Elevate: genuine complexity/algorithmic or arithmetic consequence (e.g. recovery from untwisted data in a new regime, effective class-field/ray computations beyond known). Kill: known general sheaf/Fourier obstruction trivializes it; no new data-recovery content beyond DFT |
| 4 | **Level-2 MZV relation dimension `5D-6` and six weight-12 / nine weight-16 certificates** | Potentially high if proved for real MZVs; currently conditional PSLQ + exact linear algebra | Low as-is; high if symbolic q-table proof lands | Elevate: prove `q(v)=0` symbolically (Jin–Li/motivic/period polynomial), give 2 missing weight-16 relations, extend to general D and formalize. Kill: reconstruct q-table at 200+ dps / another prime fails rationality, or symbolic period map shows some certified relation is outside the claimed quotient |
| 5 | **Maass/Selberg positive expansion, conditional smoothed theorem, and finite-window detection** | Low-moderate: mostly standard Selberg–Mayer with careful scaling and numerics; detection is a real observation | Workshop/experimental note; current conditional + 50 eigenvalues insufficient | Elevate: prove vertical growth/residue convergence and multiplicity control, compute many more zeros, or identify a genuine arithmetic/spectral consequence. Kill: larger data shows peaks are leakage/truncation, or known Selberg formula already answers it |

**Non-results / honest demotions:** `(L*)` and `OD-T` are not proved; family-384 does not close
them and is not original work here. The class-group inverse gives **no factoring, discrete-log,
class-number speedup, or cryptographic break** (genus-1 recovery reduces to Schoof-type point
counting; oracle input is exponential in genus). Quantum/statistical modeling of Maass/Mayer
objects has no exact finite-dimensional realization, no efficient block-encoding, and no
quantum advantage. `G₂` non-cancellation is numerical, not proved.

## 4. Three concrete high-risk/high-reward programs

### Program A — Kill or prove the B₂ growth/mean-square law (highest reward)
**Target:** decide `|A(σ+it)|` at `σ=1/8+δ` and prove `∫_T^{2T}|A(1/4+it)|²dt≪T^{1+ε}` (or
refute `(L*)` with a lower bound). **Leverage:** kernel-checked ERH (family 384) for zero
location, the exact Mellin–Barnes formula, chirp/stationary phase, local shell counts
`N_j`, and signed additive correlations of `Δ=pq(p+q)(p+2q)`.
**Milestones:** (M1) sharpen the MB/chirp analysis to prove a power saving for `F(u)` without
Zhai or with explicit constants; (M2) prove `CL-T`/`OD-T` by decoupling/bilinear/Kloosterman or
by a structured additive-combination theorem for the quartic form; (M3) derive unweighted
`X^{1/8+ε}`, or construct an explicit finite-family discrepancy plus rigorous lower-bound
family contradicting `(L*)`. **Falsification:** an explicit asymptotic/proved lower bound
`I(T)≳T^{1+c}` or `|A(1/8+δ+it)|≳t^{η}` kills the optimistic target; a successful `T^{1+ε}`
proof would be a genuine field-changing theorem about a non-Euler-product height zeta.

### Program B — Turn the PGL/root-system formula into a real Bruhat–Tits height theorem
**Target:** corrected general face theorem for all split reductive `G`, all parabolics/weights,
uniform non-cancellation (minuscule classification + G2 exceptions), and a genuine arithmetic
consequence (exact counting of bundles/vertices or Manin–Peyre-type height asymptotics with
periodic cusp tail). **Leverage:** clean root-datum formalization (possibly Mathlib root/Coxeter
data), affine Hecke/Hall algebra (`Bun_G(P¹)`), Hong–Kwon prior art, verified exact rational
identities. **Milestones:** (M1) fix `B,C,G2` in paper/scripts/Lean; prove face theorem from
bundles with explicit Levi orders; (M2) prove all minuscule numerator-root bounds uniformly and
handle `G2` small `q` separately (or find cancellation); (M3) connect to an analytic/arithmetic
counting theorem (e.g. exact periodic tail for a natural height on `Bun_G` or flag varieties) and
compare quantitatively with Hong–Kwon/Selberg–Maass. **Falsification:** if the face sum is just
an elementary rational identity with no new counting consequence beyond Hong–Kwon, or if a
minuscule weight has numerator roots in the annulus for infinite `q`, the program downgrades to
a technical note.

### Program C — MZV period/level-2 theorem + genuine arithmetic class-field bridge
**Target:** prove the level-2 MZV relation dimension and explicit weight-12/16 relations as
real double-shuffle/period identities (symbolic q-table, no PSLQ), and in parallel make the
`gln-artin` bridge arithmetic (class numbers/fields for `ℚ(√-5)`, `ℚ(√-23)`, real places,
Chebotarev/Frobenius, analytic Hecke L). **Leverage:** `formal-papers` finite level-2 / motivic
infrastructure, `gln` global CFT compiled in Lean, `MZV` exact certificates, period polynomials
and Hecke eigenvalues. **Milestones:** (M1) prove `q` vanishes on the realised kernel
symbolically for weight 12 and weight 16, recover the 2 missing weight-16 dimensions, extend to
`D=10,12`; (M2) formalize the finite rational matrices and certificates in Lean, then the real
double-shuffle bridge; (M3) compute class numbers/explicit Hilbert class fields and prove
Frobenius/Chebotarev + analytic Hecke L identification in `gln-artin`. **Falsification:** a
symbolic re-evaluation of `q` at higher precision/prime shows a claimed relation does not vanish
(PSLQ artifact), or the relations reduce to known DS+cusp+Hirose/dimension theorems; class-field
bridge fails if the needed analytic continuation cannot be imported/formalized.

## 5. Required corrections before any submission

1. Fix `round22/pgl-general.md`, `paper/pgl-height-zeta-rational-scale.md`, and scripts:
   transpose bug, all affected `B/C/G2` formulas, `σ`, `D`, residues, tails, root tables,
   G2 caveat; re-run every numeric check with correct root data.
2. Fix paper Cor. 2.2 `(q-1)` normalization and line 47 wording; fix Theorem 3.1 `(3.6)` and
   `A` by removing the extra `α`; make `(3.7)` consistent.
3. Change “nonvanishing of `ζ(d s_{k,m})` is numerical” to the trivial proof
   `Re(d s_{k,m})=d²k≥4>1`; keep the corrected divisor.
4. Correct `round22/SUMMARY.md` / report wording about weight-16 MZV (7 new dimensions in
   W-span, not all 9; PSLQ-conditioned) and stale `PGLHeightZeta` “sorry” claim.
5. Keep all numerical/open claims labelled; do not upgrade G2/modular non-cancellation or
   `(L*)`/`OD-T` without proof.
