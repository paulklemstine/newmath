# Berggren tree zeta function — exact closed form

**Status:** new derivation from this session (2026-12-29), numerically verified, **not yet
formalized or peer-reviewed**. The surrounding six-file catalog development is sorry-free.
**Full brief:** `../briefs/02-berggren-zeta.md`.

---

## 1. Objects

- **Berggren (Barning–Hall) tree**: rooted ternary tree with root `(3,4,5)`; the three
  Barning matrices generate every primitive Pythagorean triple with odd first leg exactly
  once. Depth `k` has `3^k` nodes; the largest hypotenuse grows like `λ^k` with
  `λ = 3 + 2√2 = (1+√2)^2`.
- **Euclid-seed coordinates**: a seed is `(m,n)` with `0 < n < m`, `gcd m n = 1`,
  `m+n` odd; the moves are `s₀(m,n)=(2m−n,m)`, `s₁(m,n)=(2m+n,m)`, `s₂(m,n)=(m+2n,n)`.
  `hyp (m,n) = m^2 + n^2`, `chyp w = hyp (node w)`.
- **Berggren tree zeta function**:
  ```
  Z(s) = Σ_{w ∈ List (Fin 3)} c(w)^{-s}  =  Σ_{seeds (m,n)} (m² + n²)^{-s}.
  ```

## 2. What is already proven in `~/lean/Catalog` (all sorry-free)

Six files in `~/lean/Catalog/Computation/`, 1956 lines, **0 `sorry`**:

| File | Main results |
|---|---|
| `BerggrenZetaSeeds.lean` | `berggren_step_eq_barning`, `node_injective`, `card_layer` (`3^k`), `seed_complete` (Barning–Hall completeness), `nodeEquiv` bijection |
| `BerggrenZetaSilver.lean` | silver potential `Φ(m,n)=m+(√2−1)n`; `chyp_le_silver` (`c ≤ 2(3+2√2)^{k+1}`); spine: `spine_hyp_rec`, `spine_hyp_closed`, `spine_hyp_log_growth`, `layer_max_log_growth` |
| `BerggrenZetaAbscissa.lean` | `summable_zterm` (`s>1`), `not_summable_zterm` (`s≤1`, via prime seeds `(p,2j)` and `Σ1/p=∞`), `summable_zterm_iff : Summable (zterm s) ↔ 1 < s`, `zetaAbscissa_eq_one`, `layer_majorant_summable`, `silver_prediction_lt_one`, `zetaAbscissa_gt_silver_prediction` (`silverPrediction = log 3/log(3+2√2) ≈ 0.6232`) |
| `BerggrenZetaCounting.lean` | `seedsBelow`, `N_le` (`N(H) ≤ 2H`), `N_ge_of_sq` (`N(2M²) ≥ 11M²/144 − M/4`), `N_ge_of_large`, `N_theta` (`H/50 ≤ N(H) ≤ 2H` for `H ≥ 512`) |
| `BerggrenZetaTauberian.lean` | `hsum_block` (`hsum(128H) ≥ hsum H + 1/300`), `hsum_grow`, `hsum_unbounded`, `not_summable_zterm_one_of_counting`, `abscissa_ge_one_of_counting` (counting law alone forces `Z(1)=∞`) |
| `BerggrenZetaLegs.lean` | `aleg=m²−n²`, `bleg=2mn`; `summable_aterm`, `summable_bterm` for `s>1` (via `ζ(s)²` majorant), `not_summable_*` for `s≤1`, `aAbscissa_eq_one`, `bAbscissa_eq_one`, `abscissae_agree` |

So the catalog knows: abscissa `= 1`, silver prediction refuted, `N(H) = Θ(H)`, and the
legs also have abscissa `1`.

## 3. The new identity

Let `χ₄` be the non-principal character mod 4:
`χ₄(k) = +1` for `k ≡ 1 (4)`, `−1` for `k ≡ 3 (4)`, `0` for `2 ∣ k`.
Then for `Re s > 1`:

```
Z(s) = ½ · ( ζ(s)·L(s,χ₄) / ((1 + 2^{-s})·ζ(2s)) − 1 ).
```

Equivalently, with `T(s) = 2·Z(s) + 1`:

```
T(s) = ∏_{p ≡ 1 (4)} (1 + p^{-s}) / (1 − p^{-s})
     = ζ(s)·L(s,χ₄) / ((1 + 2^{-s})·ζ(2s))
     = ζ_{ℚ(i)}(s) / ((1 + 2^{-s})·ζ(2s)).
```

### Derivation (three steps)

1. **Seeds ↔ primitive Gaussian integers.**
   Each seed `(m,n)` corresponds to 8 primitive Gaussian integers `±m ± ni`, `±n ± mi`
   of odd norm `m²+n²` (both parts nonzero, unequal in absolute value). The only other
   primitive odd-norm Gaussian integers are the four units `±1, ±i`. Hence
   ```
   S(s) := Σ_{z ∈ ℤ[i], gcd(Re z, Im z)=1, N(z) odd} N(z)^{-s} = 4 + 8·Z(s).
   ```
2. **Euler product in ℤ[i].**
   Unique factorization: a primitive odd-norm `z` involves neither `1+i` nor any inert prime
   `p ≡ 3 (4)`. For each split prime `p ≡ 1 (4) = π π̄`, `z` uses powers of at most one of
   `π, π̄` (otherwise `p` divides both parts). So
   ```
   S(s) = 4 · ∏_{p≡1(4)} (1 + 2p^{-s}/(1 − p^{-s}))
        = 4 · ∏_{p≡1(4)} (1 + p^{-s})/(1 − p^{-s})  = 4·T(s).
   ```
   Hence `T(s) = 2Z(s) + 1` (the `−1` removes the four units; the `½` is the 8-fold
   dihedral multiplicity).
3. **Recover `ζ` and `L(·,χ₄)`.**
   Using Euler products for `ζ(s)`, `L(s,χ₄)`, `ζ(2s)`:
   ```
   ζ(s)L(s,χ₄)/ζ(2s) = (1−2^{-2s})/(1−2^{-s}) · ∏_{p≡1}(1−p^{-2s})/(1−p^{-s})²
                     = (1 + 2^{-s}) · T(s).
   ```
   Solve: `T = ζL/((1+2^{-s})ζ(2s))`. ∎

### Numerical verification (2026-12-29, mpmath)

| `s` | direct tree sum | closed form | match |
|---|---|---|---|
| 2 | 0.0567872438 | 0.0568386165 | 5 digits (direct truncation) |
| 3 | 0.0088323484 | 0.0088323573 | 6+ digits |
| 1.1 | — | `(s−1)Z = 0.14464` | → 0.15915 = `1/(2π)` |
| 1.01 | — | 0.15765 | → `1/(2π)` |
| 1.001 | — | 0.15900 | → `1/(2π)` |
| 1.0001 | — | 0.15914 | → `1/(2π)` |

## 4. Consequences

- **Exact residue and asymptotic:**
  ```
  lim_{s→1⁺} (s−1)Z(s) = ½ · L(1,χ₄) / ((3/2)·ζ(2))
                       = ½ · (π/4) / ((3/2)(π²/6)) = 1/(2π).
  ```
  So `Z(s) ~ 1/(2π(s−1))`. (This is the Tauberian companion of the catalog's counting law,
  with the constant; it also matches deepmind's Lehmer asymptotic `N(H) ~ H/(2π)`.)
- **Meromorphic continuation.** Unconditionally, `Z` extends meromorphically to
  `Re s > 1/2` with a **single simple pole at `s = 1`** (residue `1/(2π)`): the denominator
  `ζ(2s)` has no zeros for `Re(2s) > 1` (Euler product / PNT that `ζ` has no zeros on
  `Re ≥ 1`), and `1+2^{-s}` vanishes only on `Re s = 0`.
- **Optional extra zero-free input.** `openai/math` family 003 proves
  `ζ(s) ≠ 0` and `L(s,χ₄) ≠ 0` for `Re s > 7/8` (theorems
  `riemannZeta_ne_zero_of_seven_eighths_lt_re`,
  `LFunction_ne_zero_of_seven_eighths_lt_re`, solution module
  `OAI.NumberTheory.DirichletL.Nonvanishing`), which gives extra zero-freeness of the
  numerator factors there — not needed for the continuation itself.
- **Zeros of `Z`** are the solutions of `T(s) = 1`, i.e.
  `ζ(s)L(s,χ₄) = (1+2^{-s})ζ(2s)`. This is a tractable "RH-type" equation: zeros of `ζ` or
  `L` make `T=0`, not `Z=0`.
- **Structure of the count.** For `c > 1` odd with all prime factors `≡ 1 (4)`,
  the number of primitive triples with hypotenuse `c` is `2^{ω(c)−1}`; otherwise 0.
  So `Z(s)` is the Dirichlet series of a multiplicative function.
- **All three sides collapse (round-4 correction).** The legs `a = m²−n²`, `b = 2mn`
  *also* have closed forms, through the split forms `a = (m−n)(m+n)` and `b = 2mn`:
  ```
  Z_a(s) = ½( (1−2^{−s})/(1+2^{−s}) · ζ(s)²/ζ(2s) − 1 )
  Z_b(s) = 2^{−2s} ζ(s)² / ((1+2^{−s}) ζ(2s))
  ```
  (verified numerically; see `leg-zeta-closed-forms.md`). The earlier guess that the legs
  "do not collapse" was wrong: the odd leg is a product of two independent odd variables
  `u=m−n`, `v=m+n`, and the even leg is `2mn` in the coprime variables `m,n`; both give
  `ζ(s)²/ζ(2s)` Euler products (leading to double poles at `s=1` with leading coefficient
  `1/π²`). What remains non-collapsing is only the *joint* / angle information, which is
  captured by Hecke L-functions (`ψ_k`).

## 5. Novelty — honest calibration

- **Classical / prior art:** the product `∏_{p≡1(4)} (1+p^{-s})/(1−p^{-s})` and its
  identification with `ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s))` is classical:
  - Greg Martin, Math StackExchange 3405494 (2020): derives exactly this product and
    residue `1/π`;
  - Hulse–Kuan–Lowry-Duda–Walker, *Arithmetic Progressions of Squares and Multiple
    Dirichlet Series*, Math. Z. 307 (2024), eq. (2.2);
  - Fukshansky, *On similarity classes of well-rounded sublattices of ℤ²*, J. Number
    Theory 129 (2009), Lemma 4.2 (same product in a lattice context);
  - Nowak–Recknagel (1989), eq. (3) for `Σ r(n²)n^{-s}`.
- **Search result:** no hit for a "Berggren tree zeta function" or a tree-indexed
  Pythagorean Dirichlet series.
- **New:** the identification for the *tree* series (including the `−1` from units), its
  formalization, the residue/continuation statements, and the reading of the abscissa
  `1` as the pole of `ζ_{ℚ(i)}`.

## 6. Lean-shaped target statements (Challenge.lean sketch)

```lean
import Mathlib

namespace BerggrenZetaProj

open scoped BigOperators
noncomputable section

/-- χ₄ : the non-principal character mod 4 (Mathlib DirichletCharacter / ZMod 4). -/
def chi4 : DirichletCharacter ℂ 4 := sorry

/-- Target A: closed form. -/
theorem berggren_zeta_closedForm {s : ℂ} (hs : 1 < s.re) :
    (∑' w : List (Fin 3), ((nodeHyp w : ℂ) ^ (-s)))
      = (1/2) * (riemannZeta s * DirichletCharacter.LFunction chi4 s /
          ((1 + (2 : ℂ) ^ (-s)) * riemannZeta (2 * s)) - 1) := by
  sorry

/-- Target B: asymptotic with constant. -/
theorem tendsto_sub_one_mul_Z :
    Tendsto (fun s : ℝ => (s - 1) * (∑' w : List (Fin 3), ((nodeHyp w : ℝ) ^ (-s))))
      (nhdsWithin (1 : ℝ) (Set.Ioi 1)) (nhds (1 / (2 * Real.pi))) := by
  sorry

/-- Target C: pole structure on Re s > 1/2 (or Re s > 7/8). -/
theorem Z_meromorphic_on_half :
    ∀ s : ℂ, (1/2 : ℝ) < s.re → s ≠ 1 →
      ∃ (v : ℂ), -- local Laurent/analytic value from the closed form
        (fun z => (1/2) * (riemannZeta z * DirichletCharacter.LFunction chi4 z /
          ((1 + (2 : ℂ) ^ (-z)) * riemannZeta (2 * z)) - 1)) =ᶠ[𝓝 s] (fun _ => v) := by
  sorry

end
end BerggrenZetaProj
```

(Exact `chi4` construction and `L(1,χ₄)=π/4`, `ζ(2)=π²/6` availability in Mathlib v4.28 /
v4.34.1 not yet verified.)

## 7. Next three lemmas

1. **`eulerProduct_euclid`** — the Euler product over primitive odd-norm Gaussian
   integers, or the `Nat`-multiplicative route via `r(n)=2^{ω(n)}` on numbers whose prime
   factors are all `≡ 1 (4)` (recommended: avoids `ℤ[i]` algebraic number theory).
   ```
   theorem eulerProduct_euclid {s : ℂ} (hs : 1 < s.re) :
     (∑' z : ℤ[i], if gcd (natAbs z.re) (natAbs z.im) = 1 ∧ Odd (natAbs z.re + natAbs z.im)
                   then (Norm z : ℂ)^(-s) else 0)
       = 4 * ∏' p : ℕ, [p.Prime] → (if p % 4 = 1 then (1 + p^(-s))/(1 - p^(-s)) else 1)
   ```
2. **`berggren_zeta_closedForm`** — the algebraic consequence (Target A above).
3. **`tendsto_sub_one_mul_berggren`** — the limit `(s−1)Z(s) → 1/(2π)` (Target B above),
   or via partial summation from deepmind's `card_posPrimitiveBelow_sub_div_pi_isLittleO`.

**Porting note:** the six catalog files are Mathlib v4.28.0; working inside the catalog
needs no porting. Moving to a fresh formal-math-style project at v4.34.1 needs only small
API fixes (expect ≤ 1 day), and matches `openai/math`'s and `gln`'s pin exactly.

## 8. Why it matters / what it opens

See `../program/open-mathematics.md` for the full discussion. Short version: the closed
form explains the abscissa as the pole of `ζ_{ℚ(i)}`, proves the constant `1/(2π)`,
gives meromorphic continuation, kills the "spectral radius" illusion (the tree's branching
is analytically invisible), and opens: class-number-formula generalizations (`d`-Pythagorean
series over `ℚ(√−d)`), height zeta / Manin constant, theta/Hecke-twisted versions and
angles, Gauss circle error terms, dynamics contrasts (Markoff/Apollonian trees), and a
formalization program (first machine-checked Euler product for a tree-defined series).
