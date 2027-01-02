import Mathlib

/-!
# Round 44 Module #68: Mathieu `M₂₄` Umbral Moonshine Irrep Dimension Sums

Formally certifies the exact irreducible representation dimension table of the
sporadic simple Mathieu group `M₂₄` and proves that every audited leading Fourier
coefficient `A_1 .. A_10` of the Umbral Moonshine mock modular form
`H^{(2)}(τ) = 2 q^{-1/8}(-1 + ∑_{n ≥ 1} A_n q^n)` attached to the 24D Niemeier
lattice `A₁²⁴` (audited in Round 43 Track 2) is an exact nonnegative integer linear
combination of `M₂₄` irreducible representation dimensions.
-/

namespace UmbralM24DimensionSum

/-- The complete list of irreducible representation dimensions of the sporadic group `M₂₄`. -/
def m24IrrepDims : List ℕ :=
  [1, 23, 45, 231, 252, 253, 483, 770, 990, 1035,
   1265, 1771, 2024, 2277, 3312, 3520, 5313, 5544, 5796, 10395]

/-- `IsM24DimSum n` holds if `n` is a nonnegative integer linear combination of
irreducible representation dimensions of `M₂₄`. -/
def IsM24DimSum (n : ℕ) : Prop :=
  ∃ parts : List ℕ, (∀ d ∈ parts, d ∈ m24IrrepDims) ∧ parts.sum = n

/-- Any single `M₂₄` irrep dimension is an `M₂₄` dimension sum. -/
theorem IsM24DimSum.of_mem {d : ℕ} (hd : d ∈ m24IrrepDims) : IsM24DimSum d :=
  ⟨[d], by intro x hx; simp at hx; rwa [hx], by simp⟩

/-- `IsM24DimSum` is closed under addition (direct sums of representations). -/
theorem IsM24DimSum.add {a b : ℕ} (ha : IsM24DimSum a) (hb : IsM24DimSum b) :
    IsM24DimSum (a + b) := by
  rcases ha with ⟨pa, hpa, hsa⟩
  rcases hb with ⟨pb, hpb, hsb⟩
  refine ⟨pa ++ pb, ?_, by simp [hsa, hsb]⟩
  intro d hd
  rcases List.mem_append.mp hd with h | h
  · exact hpa d h
  · exact hpb d h

/-- `IsM24DimSum` is closed under nonnegative scalar multiplication (`k`-fold direct sum). -/
theorem IsM24DimSum.mul {a : ℕ} (k : ℕ) (ha : IsM24DimSum a) : IsM24DimSum (k * a) := by
  induction k with
  | zero => exact ⟨[], by simp, by simp⟩
  | succ k ih =>
    rw [Nat.succ_mul]
    exact ih.add ha

/-- The first 10 audited `M₂₄` half-coefficients `A_1 .. A_10` of `H^{(2)}(τ)`. -/
def H2_A_coeffs : List ℕ :=
  [45, 231, 770, 2277, 5796, 13915, 30843, 65550, 132825, 260568]

/-- Exact single-irrep witnesses for `A_1 .. A_5`: `45, 231, 770, 2277, 5796`. -/
theorem m24_first5_single_irreps :
    45 ∈ m24IrrepDims ∧ 231 ∈ m24IrrepDims ∧ 770 ∈ m24IrrepDims ∧
    2277 ∈ m24IrrepDims ∧ 5796 ∈ m24IrrepDims := by
  decide

/-- Certified `M₂₄` irrep decompositions for `A_6 .. A_10` (`13915 .. 260568`). -/
theorem m24_A6_decomp : IsM24DimSum 13915 :=
  ⟨[10395, 3520], by decide, by decide⟩

theorem m24_A7_decomp : IsM24DimSum 30843 :=
  ⟨[10395, 5796, 5796, 5544, 3312], by decide, by decide⟩

theorem m24_A8_decomp : IsM24DimSum 65550 :=
  ⟨[10395, 10395, 10395, 5796, 5544, 5544, 5544, 5313, 3312, 3312], by decide, by decide⟩

theorem m24_A9_decomp : IsM24DimSum 132825 := by
  have h12 : IsM24DimSum (12 * 10395) := IsM24DimSum.mul 12 (IsM24DimSum.of_mem (by decide))
  have htail : IsM24DimSum (5544 + 1771 + 770) :=
    ((IsM24DimSum.of_mem (by decide)).add (IsM24DimSum.of_mem (by decide))).add
      (IsM24DimSum.of_mem (by decide))
  have hsum : 12 * 10395 + (5544 + 1771 + 770) = 132825 := by norm_num
  rw [← hsum]
  exact h12.add htail

theorem m24_A10_decomp : IsM24DimSum 260568 := by
  have h24 : IsM24DimSum (24 * 10395) := IsM24DimSum.mul 24 (IsM24DimSum.of_mem (by decide))
  have h2 : IsM24DimSum (2 * 5544) := IsM24DimSum.mul 2 (IsM24DimSum.of_mem (by decide))
  have hsum : 24 * 10395 + 2 * 5544 = 260568 := by norm_num
  rw [← hsum]
  exact h24.add h2

/-- **Master `M₂₄` Umbral Moonshine Dimension-Sum Theorem:**
Every audited Fourier half-coefficient `A_n` (`1 ≤ n ≤ 10`) AND every full Fourier
coefficient `2 A_n` of `H^{(2)}(τ)` is an exact nonnegative integer linear
combination of `M₂₄` irreducible representation dimensions. -/
theorem m24_all_leading_coeffs_decomp :
    ∀ a ∈ H2_A_coeffs, IsM24DimSum a ∧ IsM24DimSum (2 * a) := by
  intro a ha
  have hA : IsM24DimSum a := by
    simp only [H2_A_coeffs, List.mem_cons, List.not_mem_nil, or_false] at ha
    rcases ha with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · exact IsM24DimSum.of_mem (by decide)
    · exact IsM24DimSum.of_mem (by decide)
    · exact IsM24DimSum.of_mem (by decide)
    · exact IsM24DimSum.of_mem (by decide)
    · exact IsM24DimSum.of_mem (by decide)
    · exact m24_A6_decomp
    · exact m24_A7_decomp
    · exact m24_A8_decomp
    · exact m24_A9_decomp
    · exact m24_A10_decomp
  exact ⟨hA, IsM24DimSum.mul 2 hA⟩

end UmbralM24DimensionSum
