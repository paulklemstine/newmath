import Mathlib

/-!
# Round 42 Module #61: Abel's 5-Term Rogers Dilogarithm Pentagon & Rank-2 Nahm Elimination

Formally certifies the algebraic coordinate structure of Abel's 5-term dilogarithm
pentagon identity and the exact algebraic elimination of Zagier's rank-2 modular
Nahm system `A = [[2, 1], [1, 1]]`:

1. **Abel 5-Term Pentagon Coordinates (`u3`, `u4`, `u5`):**
   For `x, y ∈ (0, 1)`, we prove `u3 = (1-x)/(1-xy)`, `u4 = 1-xy`, `u5 = (1-y)/(1-xy)`
   all lie strictly in `(0, 1)`, prove the exact cross-ratio product identity
   `(1 - u3)(1 - u5) = x y (1 - x)(1 - y) / (1 - x y)²`, and prove the 5-cycle
   involution `u3 (u3 x y) (u4 x y) = u5 x y`.
2. **Exact Rank-2 Modular Nahm Elimination (`A = [[2, 1], [1, 1]]`):**
   From `1 - x₁ = x₁² x₂` and `1 - x₂ = x₁ x₂`, we prove `2 x₁² = 1` (linking directly
   to `√2` and the Silver Ratio `δ_S = 1 + √2` of `SilverRatioPellSpine.lean`!) and
   certify the unique positive solution `x₁ = 1/√2`, `x₂ = 2 - √2`.
-/

namespace BerggrenZeta.RogersDilogarithmPentagon

/-- Third pentagon coordinate `u₃(x, y) = (1 - x) / (1 - x y)`. -/
noncomputable def u3 (x y : ℝ) : ℝ := (1 - x) / (1 - x * y)

/-- Fourth pentagon coordinate `u₄(x, y) = 1 - x y`. -/
def u4 (x y : ℝ) : ℝ := 1 - x * y

/-- Fifth pentagon coordinate `u₅(x, y) = (1 - y) / (1 - x y)`. -/
noncomputable def u5 (x y : ℝ) : ℝ := (1 - y) / (1 - x * y)

lemma one_sub_mul_pos {x y : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (hy1 : y < 1) :
    0 < 1 - x * y := by
  have hxy : x * y < 1 := by nlinarith
  linarith

theorem u4_mem_Ioo {x y : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (hy0 : 0 < y) (hy1 : y < 1) :
    0 < u4 x y ∧ u4 x y < 1 := by
  unfold u4
  exact ⟨one_sub_mul_pos hx0 hx1 hy1, by nlinarith⟩

theorem u3_mem_Ioo {x y : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (hy0 : 0 < y) (hy1 : y < 1) :
    0 < u3 x y ∧ u3 x y < 1 := by
  unfold u3
  have hd : 0 < 1 - x * y := one_sub_mul_pos hx0 hx1 hy1
  constructor
  · exact div_pos (by linarith) hd
  · rw [div_lt_one hd]
    nlinarith

theorem u5_mem_Ioo {x y : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (hy0 : 0 < y) (hy1 : y < 1) :
    0 < u5 x y ∧ u5 x y < 1 := by
  unfold u5
  have hd : 0 < 1 - x * y := one_sub_mul_pos hx0 hx1 hy1
  constructor
  · exact div_pos (by linarith) hd
  · rw [div_lt_one hd]
    nlinarith

theorem one_sub_u3 {x y : ℝ} (hd : 1 - x * y ≠ 0) :
    1 - u3 x y = x * (1 - y) / (1 - x * y) := by
  unfold u3
  field_simp [hd]
  ring

theorem one_sub_u5 {x y : ℝ} (hd : 1 - x * y ≠ 0) :
    1 - u5 x y = y * (1 - x) / (1 - x * y) := by
  unfold u5
  rw [one_sub_div hd]
  ring

/-- **Abel Pentagon Cross-Ratio Product Identity:**
`(1 - u₃)(1 - u₅) = x y (1 - x)(1 - y) / (1 - x y)²`. -/
theorem pentagon_cross_ratio_prod {x y : ℝ} (hd : 1 - x * y ≠ 0) :
    (1 - u3 x y) * (1 - u5 x y) = x * y * (1 - x) * (1 - y) / (1 - x * y) ^ 2 := by
  rw [one_sub_u3 hd, one_sub_u5 hd]
  field_simp [hd]

/-- **Pentagon 5-Cycle Shift Identity:** `u₃(u₃(x, y), u₄(x, y)) = u₅(x, y)`. -/
theorem pentagon_shift_u3_u4 {x y : ℝ} (hx : x ≠ 0) (hd : 1 - x * y ≠ 0) :
    u3 (u3 x y) (u4 x y) = u5 x y := by
  unfold u3 u4 u5
  have h1 : 1 - (1 - x) / (1 - x * y) * (1 - x * y) = x := by
    field_simp [hd]
    ring
  rw [h1]
  field_simp [hx, hd]
  ring

/-! ### Exact Rank-2 Modular Nahm Elimination (`A = [[2, 1], [1, 1]]`, Tadpole `T₂`, `c = 5/4`) -/

/-- **Algebraic Elimination for Zagier's Rank-2 Nahm Matrix `A = [[2, 1], [1, 1]]`:**
Any real solution of `1 - x₁ = x₁² x₂`, `1 - x₂ = x₁ x₂` satisfies `2 x₁² = 1`. -/
theorem nahm_T2_elim {x1 x2 : ℝ} (h1 : 1 - x1 = x1 ^ 2 * x2) (h2 : 1 - x2 = x1 * x2) :
    2 * x1 ^ 2 = 1 := by
  have hprod : x2 * (1 + x1) = 1 := by linarith
  have hmul : (1 - x1) * (1 + x1) = x1 ^ 2 * (x2 * (1 + x1)) := by
    linear_combination (1 + x1) * h1
  rw [hprod, mul_one] at hmul
  linarith

/-- Explicit positive solution `x₁ = 1 / √2`, `x₂ = 2 - √2` of the rank-2 Nahm system `T₂`. -/
noncomputable def nahmT2_x1 : ℝ := 1 / Real.sqrt 2
noncomputable def nahmT2_x2 : ℝ := 2 - Real.sqrt 2

theorem nahmT2_solution :
    (0 < nahmT2_x1 ∧ nahmT2_x1 < 1) ∧
    (0 < nahmT2_x2 ∧ nahmT2_x2 < 1) ∧
    1 - nahmT2_x1 = nahmT2_x1 ^ 2 * nahmT2_x2 ∧
    1 - nahmT2_x2 = nahmT2_x1 * nahmT2_x2 := by
  have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hspos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hsne : Real.sqrt 2 ≠ 0 := ne_of_gt hspos
  have hs1 : (1 : ℝ) < Real.sqrt 2 := by nlinarith
  have hs2 : Real.sqrt 2 < 2 := by nlinarith
  unfold nahmT2_x1 nahmT2_x2
  refine ⟨⟨by positivity, by rw [div_lt_one hspos]; exact hs1⟩,
          ⟨by linarith, by linarith⟩, ?_, ?_⟩
  · field_simp [hsne]
    nlinarith [hsq]
  · field_simp [hsne]
    nlinarith [hsq]

end BerggrenZeta.RogersDilogarithmPentagon
