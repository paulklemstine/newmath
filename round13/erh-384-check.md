# Round 13 — Family 384 (ERH) kernel check

**Date:** 2026-12-30. **Snapshot audited:** `/tmp/opencode/openai-math-full/lean`, git commit
`0364b3e06d1c3b91010358658966a9ae79491f15` (2026-12-26). **Original repos untouched**;
build copy `/tmp/opencode/openai384-build`. Report of record: this file.

**Verdict.** The `openai/math` family 384 claim is **genuine and kernel-checked**. The
target module closure contains 1082 local `.lean` modules (199,972 lines), including all
631 files (78,078 lines) of `OAI/NumberTheory/ExtendedRiemannHypothesis/`, with no `sorry`,
`axiom`, `admit`, `native_decide`, `unsafe`, or kernel-skipping device. `leanprover/lean4:v4.34.1`
compiled `OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures` (and hence `Main`)
to exit 0 in 12m; `#print axioms` for all five target theorems returns only
`[propext, Classical.choice, Quot.sound]`. The formal statement is real Dedekind-zeta ERH
(hence classical RH), not a weakened or vacuous variant. Thus it makes our RH-conditional
smoothed theorem unconditional; only `(L*)` and the non-RH caveats remain.
---

## 1. Exact statement and paths

- **Catalogue.** `/tmp/opencode/openai-math/CONTENTS.md:9439` (family 384,
  `/tmp/opencode/openai-math-full/CONTENTS.md:9439`): "The extended Riemann hypothesis for
  Dedekind zeta functions. Proves the Riemann hypothesis and extends it to every number
  field. Every zero of a Dedekind zeta function in the strip 0 < Re s < 1 has real part
  1/2. The same holds for Dirichlet L-functions and for finite-order Hecke L-functions over
  any number field." `lean/docs/384.md:9-11` adds meromorphic Hecke/Artin continuations,
  holomorphy in the open strip, all strip zeros/poles on the critical line, and omission of
  any finite set of Euler factors.
- **Paper.** `/tmp/opencode/oai384.tex` (11,823 lines), "The extended Riemann hypothesis
  for Dedekind zeta functions" (OpenAI, 11 Dec 2026); main theorem `\label{r:main}`
  (`oai384.tex:104-108`) and Corollary `\label{r:divisors}` (`:113-119`).
- **Challenge statements** (`ComparatorChallenges/ExtendedRiemannHypothesis.lean`):
  - Classical RH, lines 57–59:
    ```
    `∀ (s : ℂ), riemannZeta s = 0 → (¬∃ n : ℕ, s = -2 * (n + 1)) → s ≠ 1 → s.re = 1 / 2`. -/
    theorem riemannHypothesis : RiemannHypothesis := by
      sorry
    ```
  - GRH (primitive Dirichlet characters), lines 81–85:
    ```
    theorem generalized_riemann_hypothesis (q : ℕ) [NeZero q] (χ : DirichletCharacter ℂ q)
        (hχ : χ.IsPrimitive) (s : ℂ) (hs : χ.LFunction s = 0)
        (hs_nontrivial : s ∉ Int.cast '' trivialZeros χ) :
        s.re = 1 / 2 := by
      sorry
    ```
  - Dedekind ERH, lines 98–105 and 110–112:
    ```
    def IsDedekindZeta (K : Type*) [Field K] [NumberField K] (Z : ℂ → ℂ) : Prop :=
      DifferentiableOn ℂ Z {1}ᶜ ∧ ∀ s : ℂ, 1 < s.re → Z s = NumberField.dedekindZeta K s
    def ExtendedRiemannHypothesis (K : Type*) [Field K] [NumberField K] : Prop :=
      ∀ Z : ℂ → ℂ, IsDedekindZeta K Z → ∀ s : ℂ, 0 < s.re → s.re < 1 → Z s = 0 → s.re = 1 / 2
    theorem extended_riemann_hypothesis (K : Type*) [Field K] [NumberField K] :
        ExtendedRiemannHypothesis K := by
      sorry
    ```
  The `sorry`s are deliberate challenge placeholders. `ComparatorChallenges/HeckeArtin.lean:64-70,100-109`
  gives the Hecke/Artin statements; `formalization.yaml:1597-1607,1697-1703` maps the solution
  declarations; `ComparatorChallenges/ExtendedRiemannHypothesis.json` permits only
  `propext`, `Quot.sound`, `Classical.choice`.
- **Solution declarations.** `Main.lean:16-21` proves `dedekindZeta_criticalLine` for every
  `(K : Type) [Field K] [NumberField K]`: an entire `g` with `g 1 ≠ 0`,
  `g s = (s - 1) * dedekindZeta K s` for `1 < s.re`, and strip zeros of `g` on `Re s = 1/2`
  (this is `CriticalLine`, `Rational.lean:17-21`). `Main.lean:24-25` is
  `riemannHypothesis : _root_.RiemannHypothesis`. `Main.lean:30-34,38-45` are
  `exists_heckeLFunction`, `exists_artinLFunction` (from `LFunction/CriticalStrip.lean:37-41`).
  `FormalConjectures.lean:179-208,245-262` proves the GRH and ERH comparator statements
  (the latter handles arbitrary universes by lifting `K` into `ℂ` via
  `IsAlgClosed.lift`, `ι.fieldRange`, `dedekindZeta_eq`, and the identity theorem).
- **Source scale.** `OAI/NumberTheory/ExtendedRiemannHypothesis/` = 631 files, 78,078 lines.
  Import closure of `Main`/`FormalConjectures` = 1082 local modules, 199,972 lines.

---
## 2. Trustworthiness audit

Imports were traversed with `import`, `public import`, `meta import`, and `import all`.
All non-local imports are `Mathlib.*` or Lean core (`Lean`, `Lean.Elab.Tactic.Basic`,
`Lean.Elab.Tactic.ElabTerm`); no module outside `ExtendedRiemannHypothesis` imports any
module of it (0 matches), so no circularity.

| Check | Result in 1082-module closure | Evidence |
|---|---|---|
| `sorry` / `admit` | 0 | Only 5 deliberate challenge `sorry`s at `ExtendedRiemannHypothesis.lean:59,85,112` and `HeckeArtin.lean:70,109`; 5 unrelated `sorry` files elsewhere in `OAI/` are not imported. |
| `axiom` declarations | 0 | no `axiom`/`constant` in closure; only standard `Classical.axiomOfChoice` uses (`Price/View/Pure.lean:107`, `Price/BlockRestrictions.lean:42-43`). |
| `native_decide`, `extern`, `implemented_by`, `unsafe` | 0 | no `Lean.ofReduceBool`, `trustCompiler`, `unsafeCast`, `addDecl`, `skipKernel`, `mkSorry` in closure. |
| `opaque` | 1 harmless | `Transcendence/Tensor/Diagonal/BoundCore.lean:34`: `opaque evalBundle` with explicit witness `⟨_, fun _ => rfl⟩`; evaluation device, not an axiom. |
| custom meta | proof-producing | `scl` (`Transcendence/Arith/Scl*.lean`), `diag_bound` (`Tensor/Diagonal/Bound.lean`), `generic_point` (`Shared/GenericPoint.lean`), local macros `compare_logs`/`pulse_bound`; all elaborate proof terms; no environment tampering/kernel skipping. |
| definitions | non-vacuous | `CriticalLine` is the true entire-continuation + strip-zero statement; `ExtendedRiemannHypothesis` quantifies over continuations, but `dedekindZeta_criticalLine` constructs one; `PrimeAnalytic`, `Chebotarev`, `ArithmeticBound`, `GainLowerBound` all have substantive content. |
| `byContra` | no handwaving | `Comparison/CriticalLine.lean:22-37` is a valid contradiction from the four bounds; see below. |

**Four inputs and their proved sources.**
`Main.lean:21` calls
`Comparison/CriticalLine.lean:22 public theorem critical_line_of_comparison` with:

- `Primes/Theorem.lean:123 public theorem primeTarget : PrimeTarget` — via
  `violating_field` (reflection to `Re ρ > 1/2`), `exists_top_field` (normal closure Galois),
  `frobAnalytic K`, `chebotarev K`, `excess_of_zero` (Gaussian explicit formula +
  rounding). `PrimeTarget` is `Primes/Target.lean:27-32`: `¬ CriticalLine → ∃ K Galois,
  Chebotarev K ∧ ∀ prime q, ∃ g P, ∃ᶠ s in Scale.large q P, s.Excess g`.
- `Primes/Digit/Exists.lean:128 public theorem hasDigitPrimes : HasDigitPrimes` — via
  `exists_digit_prime_uniform`, `hasPrincipalPrimes`, `exists_balanced_generator`.
  `HasDigitPrimes` is `Primes/Digit/Defs.lean:61-62`: for every `K,n`, a `DigitPrime K`
  with `n < q`.
- `Activation/Theorem.lean:109 public theorem arithmeticBound : ArithmeticBound` — via
  `Mask.law`, `LocalData.envelope`, `Sensors.law`, `Gain.law`, `Extraction.law`,
  `LowSensors.law Transfer.transfer`, `High.law`, `ColdPrice.exists_pf`, and `estimate`
  (`gain ≤ 5`). The statement is `Activation/Statement.lean:27-36`.
- `Comparison/UnboundedGain.lean:32 theorem gainLowerBound : GainLowerBound` — via
  `hasDigitCircuits` (`Clock.digit Fan.splitting Resonance.pulse`) and
  `DigitSum.unboundedGain_of_digitCircuits`. The statement is
  `Comparison/Gain.lean:67-73,80-82`.

`critical_line_of_comparison` assumes `failure : ¬ CriticalLine`, extracts `K, Q, params, g`
with `Excess`, gets upper `B` from `arithmeticBound`, gets admissible examples with
arbitrary gain `R` from `gainLowerBound` (`build R`), chooses `R > B`
(`obtain ⟨R, hR⟩ := exists_gt B`), and closes with
`exact hR.not_ge (le_gain.trans (bounded hExcess adm))`. No circular use of `CriticalLine`
occurs in any of the four inputs. `Rational.lean:85-91` then derives Mathlib's exact
`RiemannHypothesis`; `FormalConjectures.lean:245-262` derives ERH for arbitrary `K`.

---

## 3. Kernel verification actually performed

- Installed `leanprover/lean4:v4.34.1` with `elan` (not previously installed). Copied the
  Lean tree to `/tmp/opencode/openai384-build` without editing OAI sources. Because all
  closure imports are Mathlib/Lean core/local OAI, I replaced only the root `lakefile.lean`
  with a minimal one requiring the pinned Mathlib commit
  `d13f23b723b8a846827a245b89c10fc7d3f11612` (the original has 30+ unrelated dependencies
  and compatibility patches for other families). I kept `lean-toolchain` and
  `autoImplicit := false`.
- `lake update` fetched Mathlib and transitive deps. `lake exe cache get` fetched 8908
  Mathlib cache files (6 transient download failures on the first pass; a retry reported
  all 8908 decompressed, and the final build log contains no warnings or errors).
- Command: `cd /tmp/opencode/openai384-build && timeout 1200s lake build
  OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures`.
  **Result:** exit 0, `Build completed successfully (10005 jobs)`, started
  2026-12-30 10:32:34 CST, ended 10:44:33 CST (~12 min); log
  `/tmp/opencode/openai384-build.log`; 1082 local modules compiled.
- Axioms check: `/tmp/opencode/openai384-build/CheckERH.lean` imported
  `FormalConjectures` and ran `#print axioms` on the six declarations. Output
  (`/tmp/opencode/openai384-axioms.log`):
  Each of the six declarations prints identical output, e.g.
  `'OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis' depends on axioms:
  [propext, Classical.choice, Quot.sound]`. Same for `generalized_riemann_hypothesis`,
  `extended_riemann_hypothesis`, `exists_heckeLFunction`, `exists_artinLFunction`, and
  `dedekindZeta_criticalLine`. No `sorryAx`, no `Lean.ofReduceBool`, no extra axiom; this
  matches exactly the permitted axiom list in the Comparator JSON.
- Not done: the external `comparator` binary is not installed, and unrelated families were
  not built; neither affects the target check. The original snapshot remained clean
  (`git status --short` empty).

---

## 4. What it means for our results

- **Yes, classical RH and ERH are now unconditional in Lean.** `Main.lean:24` is the exact
  Mathlib `RiemannHypothesis`; `FormalConjectures.lean:245-262` proves Dedekind ERH for
  every number field and universe; `FormalConjectures.lean:179-208` gives GRH for primitive
  Dirichlet characters; `Main.lean:30-45` gives Hecke/Artin strip zero/pole location with
  arbitrary finite Euler-factor omission. There is no mismatch: this is `Re s = 1/2` for
  all strip zeros, not a zero-free-region or almost-RH substitute.
- **Our smoothed theorem.** Round 12's `Theorem A` (`S_w(X)` with
  `O_{w,ε}(X^{1/8+ε})`) and its averaged version become **unconditional** in the RH
  hypothesis: replace “RH” by “unconditional (using family 384)”. Every zero of `ζ(4s)` in
  the relevant strip has `Re s = 1/8`, and the poles `s = ρ/4` of
  `Z_Δ = A/[(1+2^{-2s})ζ(4s)]` are unconditionally on `Re s = 1/8`. Polynomial-growth
  inputs (Zhai/Titchmarsh) remain external assumptions; 384 does not formalize them.
- **Still conditional.** Unweighted `Theorem B` still needs **`(L*)`** (or its mean-square
  substitute); simple zeros, `A(ρ/4) ≠ 0`, and symmetric convergence remain extra hypotheses
  for the formal zero-sum expansion. Family 384 proves none of these and does not close
  `(L*)`. Its Hecke/Artin content supports the class-group/Hecke scaled-zero ladder and the
  unconditional statement that `1/ζ(ds)` has no off-line strip zeros.
- **Caveats.** The result is non-effective and gives no zero-free region, multiplicity,
  derivative, or quantitative error bound. Its Artin statement locates strip zeros/poles on
  the critical line via `RegularOffCriticalLine`; it does not assert Artin holomorphy
  everywhere.

**Bottom line.** Family 384 is not merely source-complete: in Lean 4.34.1 the exact
declarations build and depend only on the three standard axioms. Treat the ERH/RH input as
proved; state our `Theorem A` unconditionally and keep `(L*)` explicitly open.
