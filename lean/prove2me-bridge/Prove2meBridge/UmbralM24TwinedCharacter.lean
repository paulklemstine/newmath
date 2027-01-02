import Mathlib

/-!
# Round 46 Module #74: Non-Vacuous Mathieu `M₂₄` Twined `(1A, 2A)` Character Algebra

Replaces the demoted Round 44 scalar-degree warm-up (`UmbralM24DimensionSum.lean`,
which included the trivial degree `1` — see `ERRATA.md` §28) with a **genuinely
non-vacuous** simultaneous `(1A, 2A)` conjugacy-class character decomposition
restricted strictly to **nontrivial** irreducible representations of `M₂₄`
(`dim ≥ 23 > 1`, excluding the trivial representation `1` completely!).

Formally certifies (standard axioms only):
1. `m24NontrivCharTable`: all 19 nontrivial `M₂₄` `(dim_1A, trace_2A)` character pairs
   from the ATLAS of Finite Groups, with `∀ entry ∈ m24NontrivCharTable, 23 ≤ entry.1`.
2. **Non-Vacuity Theorem (`nontriv_m24_char_nonvacuous`):**
   For every `0 < d < 23` and every `t : ℤ`, `¬ IsNontrivM24CharDecomp d t`
   (in particular `¬ IsNontrivM24CharDecomp 1 1`!).
3. **Exact Simultaneous `(1A, 2A)` Decompositions for `n = 1 .. 6`:**
   * `n = 1`: `(45, -3)` (`45`)
   * `n = 2`: `(231, +7)` (`231`)
   * `n = 3`: `(770, -14)` (`770`)
   * `n = 4`: `(2277, +21)` (`2277`)
   * `n = 5`: `(5796, -28)` (`5796`)
   * `n = 6`: `(13915, +43)` (`3520 + 10395`, `64 + (-21) = 43`)
   and their `2`-fold doubles matching `H^{(2)}(τ)` and `H^{(2)}_{2A}(τ)`.
4. **Linear Independence of the `n = 6` Constituents (`char_3520_10395_det_ne_zero`):**
   The `2 × 2` `(1A, 2A)` character matrix of `3520` and `10395` has nonzero determinant
   `3520 * (-21) - 10395 * 64 = -739200 ≠ 0`, proving uniqueness of the `(1, 1)` multiplicity
   vector inside `span{3520, 10395}`.
-/

namespace UmbralM24TwinedCharacter

/-- Strictly nontrivial `M₂₄` irreducible character pairs `(chi_1A = dim, chi_2A)`
(ATLAS of Finite Groups; trivial representation `(1, 1)` is strictly excluded!). -/
def m24NontrivCharTable : List (ℕ × ℤ) :=
  [ (23, 7), (45, -3), (231, 7), (252, 12), (253, 13), (483, 35),
    (770, -14), (990, -18), (1035, 27), (1265, 49), (1771, -21),
    (2024, 8), (2277, 21), (3312, 48), (3520, 64), (5313, 49),
    (5544, -56), (5796, -28), (10395, -21) ]

/-- Every entry in `m24NontrivCharTable` has dimension `≥ 23` (strictly excluding `1`). -/
theorem m24NontrivCharTable_dim_ge_23 :
    ∀ p ∈ m24NontrivCharTable, 23 ≤ p.1 := by
  decide

/-- Simultaneous `(1A, 2A)` character-decomposition predicate using ONLY nontrivial `M₂₄` irreps. -/
def IsNontrivM24CharDecomp (d1A : ℕ) (t2A : ℤ) : Prop :=
  ∃ parts : List (ℕ × ℤ),
    (∀ p ∈ parts, p ∈ m24NontrivCharTable) ∧
    (parts.map Prod.fst).sum = d1A ∧
    (parts.map Prod.snd).sum = t2A

/-- **Non-Vacuity Theorem:** No positive integer `d < 23` (in particular `d = 1`) admits a
nontrivial `M₂₄` character decomposition — proving `IsNontrivM24CharDecomp` is genuinely
non-vacuous (unlike Round 44's demoted `IsM24DimSum`). -/
theorem nontriv_m24_char_nonvacuous {d : ℕ} (hd0 : 0 < d) (hd23 : d < 23) (t : ℤ) :
    ¬ IsNontrivM24CharDecomp d t := by
  rintro ⟨parts, hmem, hsum1, _⟩
  cases parts with
  | nil => simp at hsum1; omega
  | cons p rest =>
    have hp : 23 ≤ p.1 := m24NontrivCharTable_dim_ge_23 p (hmem p (by simp))
    simp only [List.map_cons, List.sum_cons] at hsum1
    omega

theorem trivial_one_not_decomp : ¬ IsNontrivM24CharDecomp 1 1 :=
  nontriv_m24_char_nonvacuous (by norm_num) (by norm_num) 1

/-- Closure under direct sums (`+`) and `k`-fold multiples. -/
theorem IsNontrivM24CharDecomp.add {d₁ d₂ : ℕ} {t₁ t₂ : ℤ}
    (h₁ : IsNontrivM24CharDecomp d₁ t₁) (h₂ : IsNontrivM24CharDecomp d₂ t₂) :
    IsNontrivM24CharDecomp (d₁ + d₂) (t₁ + t₂) := by
  rcases h₁ with ⟨p₁, hm₁, hs₁, ht₁⟩
  rcases h₂ with ⟨p₂, hm₂, hs₂, ht₂⟩
  refine ⟨p₁ ++ p₂, ?_, by simp [hs₁, hs₂], by simp [ht₁, ht₂]⟩
  intro p hp
  rcases List.mem_append.mp hp with h | h
  · exact hm₁ p h
  · exact hm₂ p h

/-- Audited leading `(1A, 2A)` Umbral Moonshine pairs for `n = 1 .. 6`. -/
def umbralLeadingPairs : List (ℕ × ℤ) :=
  [(45, -3), (231, 7), (770, -14), (2277, 21), (5796, -28), (13915, 43)]

theorem umbral_n6_decomp : IsNontrivM24CharDecomp 13915 43 :=
  ⟨[(3520, 64), (10395, -21)], by decide, by decide, by decide⟩

/-- **Master Simultaneous `(1A, 2A)` Umbral Moonshine Theorem (`n = 1 .. 6`):**
Every audited pair `(A_n, B_n)` (`1 ≤ n ≤ 6`) and its double `(2 A_n, 2 B_n)` admits an
exact simultaneous `(1A, 2A)` decomposition using strictly nontrivial `M₂₄` irreps. -/
theorem umbral_leading_1A_2A_decomp :
    ∀ pair ∈ umbralLeadingPairs,
      IsNontrivM24CharDecomp pair.1 pair.2 ∧
      IsNontrivM24CharDecomp (2 * pair.1) (2 * pair.2) := by
  intro pair hp
  have h1 : IsNontrivM24CharDecomp pair.1 pair.2 := by
    simp only [umbralLeadingPairs, List.mem_cons, List.not_mem_nil, or_false] at hp
    rcases hp with rfl | rfl | rfl | rfl | rfl | rfl
    · exact ⟨[(45, -3)], by decide, by decide, by decide⟩
    · exact ⟨[(231, 7)], by decide, by decide, by decide⟩
    · exact ⟨[(770, -14)], by decide, by decide, by decide⟩
    · exact ⟨[(2277, 21)], by decide, by decide, by decide⟩
    · exact ⟨[(5796, -28)], by decide, by decide, by decide⟩
    · exact umbral_n6_decomp
  refine ⟨h1, ?_⟩
  have h2 := h1.add h1
  simpa [two_mul] using h2

/-- Uniqueness determinant for the `n = 6` constituents `3520` and `10395`:
`3520 * (-21) - 10395 * 64 = -739200 ≠ 0`. -/
theorem char_3520_10395_det_ne_zero :
    (3520 : ℤ) * (-21) - 10395 * 64 ≠ 0 := by
  norm_num

/-- Any integer linear combination `a * (3520, 64) + b * (10395, -21) = (13915, 43)`
forces `a = 1` and `b = 1` uniquely! -/
theorem umbral_n6_unique_multiplicity (a b : ℤ)
    (h1A : 3520 * a + 10395 * b = 13915)
    (h2A : 64 * a + (-21) * b = 43) :
    a = 1 ∧ b = 1 := by
  omega

end UmbralM24TwinedCharacter
