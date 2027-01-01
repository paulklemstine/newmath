import Mathlib
import RationalScale.PGLHeightZeta

set_option maxHeartbeats 800000

/-!
# Connection to the Catalog `PGLQuotient.heightZeta` definition (rank two)

The definitions in `CatalogPGL` are copied verbatim (with attribution) from the
read-only Catalog files
`Algebra/PGLQuotient/VertexModel.lean` and
`Algebra/PGLQuotient/HeightZetaRankTwo.lean`.  We prove that for rank two the
Catalog series `heightZeta q 2 s` equals our rational function
`RationalScale.pglF 2 q (q^(s/2))` for `q > 1`, `s < 2`.

The arbitrary-rank Catalog row-peeling theorem `heightZeta_rational_general`
is not imported or reproduced here; this file supplies an exact
definition-level connection at `d=2` without modifying `~/lean`.
-/

namespace RationalScale
namespace CatalogPGL

open Finset

/-- Vertices of the standard quotient in gap coordinates (copied from Catalog). -/
abbrev Vertex (d : ℕ) : Type := Fin (d - 1) → ℕ

/-- The `k`-th gap (copied from Catalog). -/
def gapAt (g : Vertex d) (k : ℕ) : ℕ := if h : k < d - 1 then g ⟨k, h⟩ else 0

/-- The dominant coweight attached to a gap vector (copied from Catalog). -/
def lam (g : Vertex d) (i : ℕ) : ℕ := ∑ k ∈ Finset.Ico i (d - 1), gapAt g k

/-- `dim End` of the split bundle (copied from Catalog). -/
def endDim (g : Vertex d) : ℕ := ∑ i ∈ range d, ∑ j ∈ range d, (lam g i + 1 - lam g j)

/-- Position inside its equal-entry block (copied from Catalog). -/
def blockRank (g : Vertex d) (i : ℕ) : ℕ :=
  ((range (i + 1)).filter (fun j => lam g j = lam g i)).card

/-- Stabiliser order in `GL_d(F_q[t])` (copied from Catalog). -/
noncomputable def autOrder (q : ℝ) (g : Vertex d) : ℝ :=
  q ^ endDim g * ∏ i ∈ range d, (1 - q⁻¹ ^ blockRank g i)

/-- Vertex mass (copied from Catalog). -/
noncomputable def vertexWeight (q : ℝ) (g : Vertex d) : ℝ := (autOrder q g)⁻¹

/-- Height exponent `d log_q α` (copied from Catalog). -/
def heightExp (g : Vertex d) : ℕ := ∑ k ∈ range (d - 1), (d - 1 - k) * gapAt g k

/-- Normalised lattice-minima height (copied from Catalog). -/
noncomputable def height (q : ℝ) (g : Vertex d) : ℝ :=
  q ^ ((heightExp g : ℝ) / d)

/-- The positive-moment height zeta function (copied from Catalog). -/
noncomputable def heightZeta (q : ℝ) (d : ℕ) (s : ℝ) : ℝ :=
  ∑' g : Vertex d, vertexWeight q g * height q g ^ s

variable {q : ℝ}

lemma lam_rank_two_zero (g : Vertex 2) : lam g 0 = g 0 := by
  simp [lam, gapAt]

lemma lam_rank_two_one (g : Vertex 2) : lam g 1 = 0 := by
  simp [lam]

lemma heightExp_rank_two (g : Vertex 2) : heightExp g = g 0 := by
  simp [heightExp, gapAt]

lemma endDim_rank_two (g : Vertex 2) : endDim g = if g 0 = 0 then 4 else g 0 + 3 := by
  simp only [endDim, Finset.sum_range_succ, Finset.sum_range_zero, zero_add,
    lam_rank_two_zero, lam_rank_two_one]
  split <;> omega

lemma blockRank_rank_two_zero (g : Vertex 2) : blockRank g 0 = 1 := by
  simp [blockRank, Finset.filter_singleton]

lemma blockRank_rank_two_one (g : Vertex 2) :
    blockRank g 1 = if g 0 = 0 then 2 else 1 := by
  have hr : range (1 + 1) = ({0, 1} : Finset ℕ) := by decide
  unfold blockRank
  rw [hr, Finset.filter_insert, Finset.filter_singleton, lam_rank_two_zero,
    lam_rank_two_one]
  by_cases h : g 0 = 0 <;> simp [h]

lemma autOrder_rank_two (hq : 1 < q) (g : Vertex 2) :
    autOrder q g = if g 0 = 0 then q * (q - 1) * (q ^ 2 - 1)
      else (q - 1) ^ 2 * q ^ (g 0 + 1) := by
  have hq0 : (0 : ℝ) < q := lt_trans zero_lt_one hq
  have hqne : q ≠ 0 := ne_of_gt hq0
  unfold autOrder
  rw [show (range 2) = {0, 1} from by decide, Finset.prod_insert (by decide),
    Finset.prod_singleton, blockRank_rank_two_zero, blockRank_rank_two_one,
    endDim_rank_two]
  by_cases h : g 0 = 0
  · rw [if_pos h, if_pos h, if_pos h]
    field_simp
  · rw [if_neg h, if_neg h, if_neg h]
    field_simp
    ring

lemma vertexWeight_rank_two (hq : 1 < q) (g : Vertex 2) :
    vertexWeight q g = if g 0 = 0 then (q * (q - 1) * (q ^ 2 - 1))⁻¹
      else ((q - 1) ^ 2 * q ^ (g 0 + 1))⁻¹ := by
  unfold vertexWeight
  rw [autOrder_rank_two hq g]
  split <;> rfl

lemma height_pow_rank_two (hq : 1 < q) (g : Vertex 2) (s : ℝ) :
    height q g ^ s = (q ^ (s / 2)) ^ heightExp g := by
  have hq0 : (0 : ℝ) < q := lt_trans zero_lt_one hq
  unfold height
  rw [← Real.rpow_natCast (q ^ (s / 2)) (heightExp g), ← Real.rpow_mul hq0.le,
    ← Real.rpow_mul hq0.le]
  congr 1
  ring

/-- Explicit rank-two term as a function of the single gap `n = g 0`. -/
noncomputable def rankTwoTerm (q : ℝ) (s : ℝ) (n : ℕ) : ℝ :=
  (if n = 0 then (q * (q - 1) * (q ^ 2 - 1))⁻¹
    else ((q - 1) ^ 2 * q ^ (n + 1))⁻¹) * (q ^ (s / 2)) ^ n

lemma summable_rankTwoTerm (hq : 1 < q) (hs : s < 2) :
    Summable (rankTwoTerm q s) := by
  have hq0 : (0 : ℝ) < q := lt_trans zero_lt_one hq
  have hu0 : 0 < q ^ (s / 2) := Real.rpow_pos_of_pos hq0 _
  set u : ℝ := q ^ (s / 2) with hu
  have hult : u < q := by
    rw [hu]
    have h1 : s / 2 < 1 := by linarith
    calc q ^ (s / 2) < q ^ (1 : ℝ) := (Real.rpow_lt_rpow_left_iff hq).mpr h1
      _ = q := Real.rpow_one q
  have htail : Summable (fun n : ℕ => rankTwoTerm q s (n + 1)) := by
    have hratio0 : 0 ≤ u / q := le_of_lt (div_pos hu0 hq0)
    have hratio1 : u / q < 1 := by rw [div_lt_one hq0]; exact hult
    have hgeom : Summable (fun n : ℕ =>
        (u * ((q - 1) ^ 2 * q ^ 2)⁻¹) * (u / q) ^ n) :=
      (summable_geometric_of_lt_one hratio0 hratio1).mul_left _
    refine hgeom.congr (fun n => ?_)
    unfold rankTwoTerm
    rw [if_neg (Nat.succ_ne_zero n), div_pow, pow_succ, pow_add, pow_succ]
    field_simp
    ring
  rw [← summable_nat_add_iff (f := rankTwoTerm q s) 1]
  exact htail

/-- **Rank-two Catalog connection.** For `q > 1` and `s < 2`,
`heightZeta q 2 s = pglF 2 q (q^(s/2))`, where `heightZeta` is the copied
Catalog vertex-model definition and `pglF` is the rational-scale form. -/
theorem heightZeta_rank_two_eq_pglF (hq : 1 < q) {s : ℝ} (hs : s < 2) :
    heightZeta q 2 s = pglF 2 q (q ^ (s / 2)) := by
  have hq0 : (0 : ℝ) < q := lt_trans zero_lt_one hq
  have hqne : q ≠ 0 := ne_of_gt hq0
  have hu0 : 0 < q ^ (s / 2) := Real.rpow_pos_of_pos hq0 _
  have hult : q ^ (s / 2) < q := by
    have h1 : s / 2 < 1 := by linarith
    calc q ^ (s / 2) < q ^ (1 : ℝ) := (Real.rpow_lt_rpow_left_iff hq).mpr h1
      _ = q := Real.rpow_one q
  have hqu : q ^ (s / 2) ≠ q := ne_of_lt hult
  have hterm : ∀ g : Vertex 2, vertexWeight q g * height q g ^ s =
      rankTwoTerm q s (g 0) := by
    intro g
    rw [vertexWeight_rank_two hq g, height_pow_rank_two hq g s, heightExp_rank_two]
    unfold rankTwoTerm
    rfl
  have hsummable : Summable (fun g : Vertex 2 => vertexWeight q g * height q g ^ s) := by
    have hinj : Function.Injective (fun g : Vertex 2 => g 0) := by
      intro a b hab
      funext i
      have hi : i = (⟨0, by norm_num⟩ : Fin (2 - 1)) := by
        apply Fin.ext
        have hlt := i.isLt
        simp at hlt ⊢
      rw [hi]
      exact hab
    refine ((summable_rankTwoTerm (q := q) (s := s) hq hs).comp_injective hinj).congr ?_
    intro g
    exact (hterm g).symm
  have hreindex : heightZeta q 2 s =
      ∑' n : ℕ, rankTwoTerm q s n := by
    unfold heightZeta
    rw [tsum_congr hterm]
    exact ((Equiv.funUnique (Fin 1) ℕ).symm.tsum_eq
      (fun g : Vertex 2 => rankTwoTerm q s (g 0))).symm
  rw [hreindex]
  have hsumN := summable_rankTwoTerm hq hs
  rw [hsumN.tsum_eq_zero_add]
  have hzero : rankTwoTerm q s 0 = (q * (q - 1) * (q ^ 2 - 1))⁻¹ := by
    unfold rankTwoTerm
    simp
  rw [hzero]
  congr 1
  have htail : ∀ n : ℕ, rankTwoTerm q s (n + 1) =
      (q ^ (s / 2) * ((q - 1) ^ 2 * q ^ 2)⁻¹) *
        (q ^ (s / 2) / q) ^ n := by
    intro n
    unfold rankTwoTerm
    rw [if_neg (by omega), div_pow, pow_succ, pow_add, pow_succ]
    field_simp
    ring
  rw [tsum_congr htail]
  have hratio0 : 0 ≤ q ^ (s / 2) / q := le_of_lt (div_pos hu0 hq0)
  have hratio1 : q ^ (s / 2) / q < 1 := by rw [div_lt_one hq0]; exact hult
  rw [(summable_geometric_of_lt_one hratio0 hratio1).tsum_mul_left,
    tsum_geometric_of_lt_one hratio0 hratio1]
  have hne : (1 : ℝ) - q ^ (s / 2) / q ≠ 0 := by linarith
  have hq1 : q - 1 ≠ 0 := by
    have h : (0 : ℝ) < q - 1 := by linarith
    exact ne_of_gt h
  have hq2 : q ^ 2 - 1 ≠ 0 := by
    have h : (1 : ℝ) < q ^ 2 := by nlinarith
    exact ne_of_gt (by linarith)
  have hden : q - q ^ (s / 2) ≠ 0 := by linarith
  rw [pglF_rank_two_catalog (q := q) (w := q ^ (s / 2)) hq hqu]
  field_simp [hqne, hq1, hq2, hne, hden, hu0.ne']

end CatalogPGL
end RationalScale
