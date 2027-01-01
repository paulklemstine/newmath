import Mathlib
import Definitions.Def_Weil_perron
import Theorems.Thm_PNTA_ResidueTheoremInRectangle

set_option autoImplicit false

open Complex MeasureTheory intervalIntegral
open scoped Interval

namespace Sol_PerronFormula_norm_sum_sub_perronIntegral_le

lemma integral_const_rpow {y : ℝ} (hy : 0 < y) (hy1 : y ≠ 1) (a b : ℝ) :
    ∫ x in a..b, y ^ x = (y ^ b - y ^ a) / Real.log y := by
  have hlog : Real.log y ≠ 0 := Real.log_ne_zero_of_pos_of_ne_one hy hy1
  rw [integral_eq_sub_of_hasDerivAt (f := fun x => y ^ x / Real.log y)]
  · ring
  · intro x _
    have := (Real.hasStrictDerivAt_const_rpow hy x).hasDerivAt.div_const (Real.log y)
    rwa [mul_div_assoc, div_self hlog, mul_one] at this
  · exact (continuous_const.rpow continuous_id (fun _ => Or.inl hy.ne')).intervalIntegrable _ _

/-- the kernel `y^w / w` -/
noncomputable def kf (y : ℝ) (w : ℂ) : ℂ := (y : ℂ) ^ w / w

lemma norm_kf {y : ℝ} (hy : 0 < y) (w : ℂ) : ‖kf y w‖ = y ^ w.re / ‖w‖ := by
  rw [kf, norm_div, norm_cpow_eq_rpow_re_of_pos hy]

lemma norm_horiz_le {y : ℝ} (hy : 0 < y) (hy1 : y ≠ 1) {a b τ : ℝ} (hab : a ≤ b)
    (hτ : τ ≠ 0) :
    ‖∫ x in a..b, kf y ((x : ℂ) + (τ : ℂ) * I)‖ ≤ (y ^ b - y ^ a) / (|τ| * Real.log y) := by
  have hτ' : 0 < |τ| := abs_pos.mpr hτ
  have hbound : ∀ x : ℝ, ‖kf y ((x : ℂ) + (τ : ℂ) * I)‖ ≤ y ^ x / |τ| := by
    intro x
    rw [norm_kf hy]
    have hre : ((x : ℂ) + (τ : ℂ) * I).re = x := by simp
    have him : ((x : ℂ) + (τ : ℂ) * I).im = τ := by simp
    rw [hre]
    apply div_le_div_of_nonneg_left (Real.rpow_nonneg hy.le _) hτ'
    have := abs_im_le_norm ((x : ℂ) + (τ : ℂ) * I)
    rwa [him] at this
  have hint : IntervalIntegrable (fun x : ℝ => y ^ x / |τ|) volume a b :=
    ((continuous_const.rpow continuous_id (fun _ => Or.inl hy.ne')).div_const _).intervalIntegrable _ _
  calc ‖∫ x in a..b, kf y ((x : ℂ) + (τ : ℂ) * I)‖
      ≤ ∫ x in a..b, y ^ x / |τ| :=
        norm_integral_le_of_norm_le hab (Filter.Eventually.of_forall fun x _ => hbound x) hint
    _ = (y ^ b - y ^ a) / (|τ| * Real.log y) := by
        rw [intervalIntegral.integral_div, integral_const_rpow hy hy1]
        field_simp

lemma norm_vert_le {y : ℝ} (hy : 0 < y) {σ : ℝ} (hσ : σ ≠ 0) (a b : ℝ) :
    ‖∫ t in a..b, kf y ((σ : ℂ) + (t : ℂ) * I)‖ ≤ y ^ σ / |σ| * |b - a| := by
  apply intervalIntegral.norm_integral_le_of_norm_le_const
  intro t _
  rw [norm_kf hy]
  have hre : ((σ : ℂ) + (t : ℂ) * I).re = σ := by simp
  rw [hre]
  apply div_le_div_of_nonneg_left (Real.rpow_nonneg hy.le _) (abs_pos.mpr hσ)
  have := abs_re_le_norm ((σ : ℂ) + (t : ℂ) * I)
  rwa [hre] at this

lemma differentiableAt_kf {y : ℝ} (hy : 0 < y) {w : ℂ} (hw : w ≠ 0) :
    DifferentiableAt ℂ (kf y) w := by
  have h1 : DifferentiableAt ℂ (fun w : ℂ => (y : ℂ) ^ w) w :=
    differentiableAt_id.const_cpow (Or.inl (by exact_mod_cast hy.ne'))
  exact h1.div differentiableAt_id hw


/-- arithmetic for the final bound -/
lemma arith_bound {A B T L U : ℝ} (_hA : 0 ≤ A) (hB : 0 ≤ B) (hT : 0 < T) (hL : 0 < L)
    (hU : T ^ 2 * L ≤ U) (hU0 : 0 < U) :
    2 * ((A - B) / (T * L)) + B / U * (2 * T) ≤ 2 * A / (T * L) := by
  have hk : T / U ≤ 1 / (T * L) := by
    rw [div_le_div_iff₀ hU0 (by positivity)]
    nlinarith
  have h1 : B / U * (2 * T) = 2 * B * (T / U) := by ring
  have h2 : B * (T / U) ≤ B * (1 / (T * L)) := mul_le_mul_of_nonneg_left hk hB
  have h3 : 2 * ((A - B) / (T * L)) + 2 * B * (1 / (T * L)) = 2 * A / (T * L) := by
    field_simp
    ring
  rw [h1]
  linarith

/-- The vertical integral for `y < 1`. -/
lemma vert_bound_lt_one {y c T : ℝ} (hy : 0 < y) (hy1 : y < 1) (hc : 0 < c) (hT : 0 < T) :
    ‖∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)‖ ≤ 2 * y ^ c / (T * |Real.log y|) := by
  have hlog : Real.log y < 0 := Real.log_neg hy hy1
  set L := |Real.log y| with hLdef
  have hL : 0 < L := abs_pos.mpr hlog.ne
  have hLeq : Real.log y = -L := by rw [hLdef, abs_of_neg hlog]; ring
  set U := c + T ^ 2 * L with hUdef
  have hcU : c ≤ U := by rw [hUdef]; nlinarith [sq_nonneg T]
  have hU0 : 0 < U := lt_of_lt_of_le hc hcU
  have H : DifferentiableOn ℂ (kf y)
      ([[(⟨c, -T⟩ : ℂ).re, (⟨U, T⟩ : ℂ).re]] ×ℂ [[(⟨c, -T⟩ : ℂ).im, (⟨U, T⟩ : ℂ).im]]) := by
    intro p hp
    rw [Complex.mem_reProdIm] at hp
    have hre : c ≤ p.re := by
      have := hp.1
      dsimp only at this
      rw [Set.uIcc_of_le hcU] at this
      exact this.1
    have hp0 : p ≠ 0 := by
      intro h; rw [h] at hre; simp at hre; linarith
    exact (differentiableAt_kf hy hp0).differentiableWithinAt
  have hC := integral_boundary_rect_eq_zero_of_differentiableOn (kf y) ⟨c, -T⟩ ⟨U, T⟩ H
  dsimp only at hC
  have hrel : I • ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I) =
      (∫ x in c..U, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)) -
        (∫ x in c..U, kf y ((x : ℂ) + (T : ℂ) * I)) +
        I • ∫ t in (-T)..T, kf y ((U : ℂ) + (t : ℂ) * I) := by
    simp only [smul_eq_mul] at hC ⊢
    linear_combination -hC
  have hn : ‖∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)‖ ≤
      ‖∫ x in c..U, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)‖ +
        ‖∫ x in c..U, kf y ((x : ℂ) + (T : ℂ) * I)‖ +
        ‖∫ t in (-T)..T, kf y ((U : ℂ) + (t : ℂ) * I)‖ := by
    have e : ‖∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)‖ =
        ‖I • ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)‖ := by
      rw [norm_smul, Complex.norm_I, one_mul]
    rw [e, hrel]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Complex.norm_I, one_mul]
    gcongr
    exact norm_sub_le _ _
  have h1 := norm_horiz_le hy hy1.ne hcU (neg_ne_zero.mpr hT.ne')
  have h2 := norm_horiz_le hy hy1.ne hcU hT.ne'
  have h3 := norm_vert_le hy hU0.ne' (-T) T
  rw [abs_neg, abs_of_pos hT, hLeq] at h1
  rw [abs_of_pos hT, hLeq] at h2
  rw [abs_of_pos hU0, show T - -T = 2 * T by ring, abs_of_pos (by linarith : (0:ℝ) < 2 * T)] at h3
  have e1 : (y ^ U - y ^ c) / (T * -L) = (y ^ c - y ^ U) / (T * L) := by
    rw [mul_neg, div_neg, ← neg_div]; ring
  rw [e1] at h1 h2
  have := arith_bound (Real.rpow_nonneg hy.le c) (Real.rpow_nonneg hy.le U) hT hL
    (by rw [hUdef]; linarith) hU0
  linarith


/-- the entire part `(y^s - 1)/s` of the kernel -/
noncomputable def gq (y : ℝ) : ℂ → ℂ := dslope (fun s : ℂ => (y : ℂ) ^ s) 0

/-- the polar part `1/s` of the kernel -/
noncomputable def pole (s : ℂ) : ℂ := 1 / (s - 0)

lemma differentiable_gq {y : ℝ} (hy : 0 < y) : Differentiable ℂ (gq y) := by
  have hd : Differentiable ℂ (fun s : ℂ => (y : ℂ) ^ s) :=
    fun s => differentiableAt_id.const_cpow (Or.inl (by exact_mod_cast hy.ne'))
  have := (differentiableOn_dslope (f := fun s : ℂ => (y : ℂ) ^ s) (s := Set.univ) (c := 0)
    Filter.univ_mem).mpr hd.differentiableOn
  exact differentiableOn_univ.mp this

lemma kf_eq_split {y : ℝ} {s : ℂ} (hs : s ≠ 0) : kf y s = gq y s + pole s := by
  rw [gq, pole, dslope_of_ne _ hs, slope_def_module]
  simp only [kf, sub_zero, Complex.cpow_zero, smul_eq_mul]
  field_simp
  ring

lemma integral_kf_split {y : ℝ} (hy : 0 < y) {φ : ℝ → ℂ} (hφ : Continuous φ)
    (hφ0 : ∀ t, φ t ≠ 0) (a b : ℝ) :
    ∫ t in a..b, kf y (φ t) = (∫ t in a..b, gq y (φ t)) + ∫ t in a..b, pole (φ t) := by
  have h1 : IntervalIntegrable (fun t => gq y (φ t)) volume a b :=
    ((differentiable_gq hy).continuous.comp hφ).intervalIntegrable _ _
  have h2 : IntervalIntegrable (fun t => pole (φ t)) volume a b := by
    refine (Continuous.intervalIntegrable ?_ _ _)
    unfold pole
    exact continuous_const.div (hφ.sub continuous_const) (fun t => by simpa using hφ0 t)
  rw [← intervalIntegral.integral_add h1 h2]
  congr 1
  funext t
  exact kf_eq_split (hφ0 t)

lemma rect_mem_nhds {U c T : ℝ} (hU : 0 < U) (hc : 0 < c) (hT : 0 < T) :
    Rectangle (⟨-U, -T⟩ : ℂ) ⟨c, T⟩ ∈ nhds (0 : ℂ) := by
  have e : Rectangle (⟨-U, -T⟩ : ℂ) ⟨c, T⟩ =
      Complex.re ⁻¹' (Set.Icc (-U) c) ∩ Complex.im ⁻¹' (Set.Icc (-T) T) := by
    simp only [Rectangle, Complex.reProdIm]
    rw [Set.uIcc_of_le (by linarith), Set.uIcc_of_le (by linarith)]
  rw [e]
  refine Filter.inter_mem ?_ ?_
  · exact Complex.continuous_re.continuousAt.preimage_mem_nhds
      (Icc_mem_nhds (by simp; linarith) (by simp; linarith))
  · exact Complex.continuous_im.continuousAt.preimage_mem_nhds
      (Icc_mem_nhds (by simp; linarith) (by simp; linarith))

/-- The vertical integral for `y > 1`. -/
lemma vert_bound_gt_one {y c T : ℝ} (hy1 : 1 < y) (hc : 0 < c) (hT : 0 < T) :
    ‖(∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) - 2 * (Real.pi : ℂ)‖ ≤
      2 * y ^ c / (T * |Real.log y|) := by
  have hy : 0 < y := by linarith
  have hlog : 0 < Real.log y := Real.log_pos hy1
  set L := |Real.log y| with hLdef
  have hL : 0 < L := abs_pos.mpr hlog.ne'
  have hLeq : Real.log y = L := by rw [hLdef, abs_of_pos hlog]
  set U := c + T ^ 2 * L with hUdef
  have hU0 : 0 < U := by rw [hUdef]; positivity
  have hres : RectangleIntegral' pole (⟨-U, -T⟩ : ℂ) ⟨c, T⟩ = 1 :=
    PNTA.ResidueTheoremInRectangle (c := 1) (p := 0) (by dsimp only; linarith)
      (by dsimp only; linarith) (rect_mem_nhds hU0 hc hT)
  simp only [RectangleIntegral', RectangleIntegral, HIntegral, VIntegral] at hres
  have hpi : (2 * (Real.pi : ℂ) * I) ≠ 0 := by
    simp [Real.pi_ne_zero, Complex.I_ne_zero]
  rw [smul_eq_mul, one_div, inv_mul_eq_one₀ hpi] at hres
  have hC := integral_boundary_rect_eq_zero_of_differentiableOn (gq y) ⟨-U, -T⟩ ⟨c, T⟩
    (differentiable_gq hy).differentiableOn
  dsimp only at hC
  have hTne : ((-T : ℝ)) ≠ 0 := neg_ne_zero.mpr hT.ne'
  have hhor : ∀ τ : ℝ, τ ≠ 0 → ∀ x : ℝ, (x : ℂ) + (τ : ℂ) * I ≠ 0 := by
    intro τ hτ x h
    have := congrArg Complex.im h
    simp at this
    exact hτ this
  have hver : ∀ σ : ℝ, σ ≠ 0 → ∀ t : ℝ, (σ : ℂ) + (t : ℂ) * I ≠ 0 := by
    intro σ hσ t h
    have := congrArg Complex.re h
    simp at this
    exact hσ this
  have s1 : ∫ x in (-U)..c, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I) =
      (∫ x in (-U)..c, gq y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)) +
        ∫ x in (-U)..c, pole ((x : ℂ) + ((-T : ℝ) : ℂ) * I) :=
    integral_kf_split hy (φ := fun x : ℝ => (x : ℂ) + ((-T : ℝ) : ℂ) * I) (by fun_prop)
      (hhor _ hTne) _ _
  have s2 : ∫ x in (-U)..c, kf y ((x : ℂ) + (T : ℂ) * I) =
      (∫ x in (-U)..c, gq y ((x : ℂ) + (T : ℂ) * I)) +
        ∫ x in (-U)..c, pole ((x : ℂ) + (T : ℂ) * I) :=
    integral_kf_split hy (φ := fun x : ℝ => (x : ℂ) + (T : ℂ) * I) (by fun_prop)
      (hhor _ hT.ne') _ _
  have s3 : ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I) =
      (∫ t in (-T)..T, gq y ((c : ℂ) + (t : ℂ) * I)) +
        ∫ t in (-T)..T, pole ((c : ℂ) + (t : ℂ) * I) :=
    integral_kf_split hy (φ := fun t : ℝ => (c : ℂ) + (t : ℂ) * I) (by fun_prop)
      (hver _ hc.ne') _ _
  have s4 : ∫ t in (-T)..T, kf y (((-U : ℝ) : ℂ) + (t : ℂ) * I) =
      (∫ t in (-T)..T, gq y (((-U : ℝ) : ℂ) + (t : ℂ) * I)) +
        ∫ t in (-T)..T, pole (((-U : ℝ) : ℂ) + (t : ℂ) * I) :=
    integral_kf_split hy (φ := fun t : ℝ => ((-U : ℝ) : ℂ) + (t : ℂ) * I) (by fun_prop)
      (hver _ (neg_ne_zero.mpr hU0.ne')) _ _
  have hR : (((∫ x in (-U)..c, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)) -
      ∫ x in (-U)..c, kf y ((x : ℂ) + (T : ℂ) * I)) +
      I • ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) -
      I • ∫ t in (-T)..T, kf y (((-U : ℝ) : ℂ) + (t : ℂ) * I) = 2 * (Real.pi : ℂ) * I := by
    rw [s1, s2, s3, s4]
    simp only [smul_eq_mul] at hC hres ⊢
    linear_combination hC - hres
  have hrel : I • ((∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) - 2 * (Real.pi : ℂ)) =
      (∫ x in (-U)..c, kf y ((x : ℂ) + (T : ℂ) * I)) -
        (∫ x in (-U)..c, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)) +
        I • ∫ t in (-T)..T, kf y (((-U : ℝ) : ℂ) + (t : ℂ) * I) := by
    simp only [smul_eq_mul] at hR ⊢
    linear_combination hR
  have hn : ‖(∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) - 2 * (Real.pi : ℂ)‖ ≤
      ‖∫ x in (-U)..c, kf y ((x : ℂ) + (T : ℂ) * I)‖ +
        ‖∫ x in (-U)..c, kf y ((x : ℂ) + ((-T : ℝ) : ℂ) * I)‖ +
        ‖∫ t in (-T)..T, kf y (((-U : ℝ) : ℂ) + (t : ℂ) * I)‖ := by
    have e : ‖(∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) - 2 * (Real.pi : ℂ)‖ =
        ‖I • ((∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I)) - 2 * (Real.pi : ℂ))‖ := by
      rw [norm_smul, Complex.norm_I, one_mul]
    rw [e, hrel]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Complex.norm_I, one_mul]
    gcongr
    exact norm_sub_le _ _
  have hUc : -U ≤ c := by linarith
  have h1 := norm_horiz_le hy hy1.ne' hUc (neg_ne_zero.mpr hT.ne')
  have h2 := norm_horiz_le hy hy1.ne' hUc hT.ne'
  have h3 := norm_vert_le hy (neg_ne_zero.mpr hU0.ne') (-T) T
  rw [abs_neg, abs_of_pos hT, hLeq] at h1
  rw [abs_of_pos hT, hLeq] at h2
  rw [abs_neg, abs_of_pos hU0, show T - -T = 2 * T by ring,
    abs_of_pos (by linarith : (0:ℝ) < 2 * T)] at h3
  have := arith_bound (Real.rpow_nonneg hy.le c) (Real.rpow_nonneg hy.le (-U)) hT hL
    (by rw [hUdef]; linarith) hU0
  linarith


/-- The sharp kernel estimate. -/
lemma kernel_bound {y c T : ℝ} (hy : 0 < y) (hy1 : y ≠ 1) (hc : 0 < c) (hT : 0 < T) :
    ‖(if 1 < y then (1 : ℂ) else 0) - Weil.perronIntegral (fun _ => 1) y c T‖ ≤
      y ^ c / (Real.pi * T * |Real.log y|) := by
  have hP : Weil.perronIntegral (fun _ => 1) y c T =
      (1 / (2 * (Real.pi : ℂ))) * ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I) := by
    unfold Weil.perronIntegral kf
    simp only [one_mul]
  rw [hP]
  set V := ∫ t in (-T)..T, kf y ((c : ℂ) + (t : ℂ) * I) with hV
  have hpi : (Real.pi : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  have hnorm : ‖(1 / (2 * (Real.pi : ℂ)))‖ = 1 / (2 * Real.pi) := by
    rw [show (1 / (2 * (Real.pi : ℂ))) = ((1 / (2 * Real.pi) : ℝ) : ℂ) by push_cast; rfl,
      Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  have hlogpos : 0 < |Real.log y| := abs_pos.mpr (Real.log_ne_zero_of_pos_of_ne_one hy hy1)
  have hfin : 1 / (2 * Real.pi) * (2 * y ^ c / (T * |Real.log y|)) =
      y ^ c / (Real.pi * T * |Real.log y|) := by
    field_simp
  split_ifs with h
  · have e : (1 : ℂ) - 1 / (2 * (Real.pi : ℂ)) * V = -(1 / (2 * (Real.pi : ℂ))) * (V - 2 * Real.pi) := by
      field_simp
      ring
    rw [e, norm_mul, norm_neg, hnorm, ← hfin]
    gcongr
    exact vert_bound_gt_one h hc hT
  · have hy1' : y < 1 := lt_of_le_of_ne (not_lt.mp h) hy1
    rw [zero_sub, norm_neg, norm_mul, hnorm, ← hfin]
    gcongr
    exact vert_bound_lt_one hy hy1' hc hT

end Sol_PerronFormula_norm_sum_sub_perronIntegral_le

open Sol_PerronFormula_norm_sum_sub_perronIntegral_le in
theorem solution (a : ℕ → ℂ) (s : ℂ) (c T x : ℝ)
    (hc : 0 < c) (hT : 1 ≤ T) (hx : 1 ≤ x) (hxn : ∀ n : ℕ, (n : ℝ) ≠ x)
    (ha : LSeries.abscissaOfAbsConv a < ((s.re + c : ℝ) : EReal)) :
    ‖(∑ n ∈ Finset.Icc 1 ⌊x⌋₊, a n / (n : ℂ) ^ s) -
        Weil.perronIntegral (fun w => LSeries a (s + w)) x c T‖ ≤
      x ^ c / (Real.pi * T) *
        ∑' n : ℕ, ‖a n‖ / ((n : ℝ) ^ (s.re + c) * |Real.log (x / n)|) := by
  have hT0 : 0 < T := by linarith
  have hx0 : 0 < x := by linarith
  -- summability on the line `σ + c`
  have hsc : LSeriesSummable a ((s.re + c : ℝ) : ℂ) :=
    LSeriesSummable_of_abscissaOfAbsConv_lt_re (by rw [Complex.ofReal_re]; exact ha)
  have hsn : Summable (fun n => ‖LSeries.term a ((s.re + c : ℝ) : ℂ) n‖) :=
    summable_norm_iff.mpr hsc
  have hnt : ∀ n : ℕ, n ≠ 0 → ‖LSeries.term a s n‖ * (x / n) ^ c =
      x ^ c * ‖LSeries.term a ((s.re + c : ℝ) : ℂ) n‖ := by
    intro n hn
    have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn
    rw [LSeries.norm_term_eq, LSeries.norm_term_eq, if_neg hn, if_neg hn, Complex.ofReal_re,
      Real.div_rpow hx0.le hnpos.le, Real.rpow_add hnpos]
    ring
  -- the series on the right converges
  set R : ℕ → ℝ := fun n => ‖a n‖ / ((n : ℝ) ^ (s.re + c) * |Real.log (x / n)|) with hRdef
  have hR0 : ∀ n, 0 ≤ R n := fun n => by
    simp only [hRdef]
    exact div_nonneg (norm_nonneg _)
      (mul_nonneg (Real.rpow_nonneg (Nat.cast_nonneg n) _) (abs_nonneg _))
  have hRsum : Summable R := by
    refine Summable.of_norm_bounded_eventually_nat hsn ?_
    obtain ⟨N, hN⟩ : ∃ N : ℕ, x * Real.exp 1 ≤ N := exists_nat_ge _
    filter_upwards [Filter.eventually_ge_atTop (N + 1)] with n hn
    have hn0 : n ≠ 0 := by omega
    have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn0
    have hxn' : x * Real.exp 1 ≤ n := hN.trans (by exact_mod_cast (by omega : N ≤ n))
    have hlog : 1 ≤ |Real.log (x / n)| := by
      have h1 : x / n ≤ Real.exp (-1) := by
        rw [div_le_iff₀ hnpos, Real.exp_neg]
        calc x = (Real.exp 1)⁻¹ * (x * Real.exp 1) := by field_simp
          _ ≤ (Real.exp 1)⁻¹ * n := by gcongr
      have h2 : Real.log (x / n) ≤ -1 := by
        rw [Real.log_le_iff_le_exp (by positivity)]; exact h1
      rw [abs_of_neg (by linarith)]; linarith
    rw [Real.norm_of_nonneg (hR0 n), LSeries.norm_term_eq, if_neg hn0, Complex.ofReal_re]
    have hp : 0 < (n : ℝ) ^ (s.re + c) := Real.rpow_pos_of_pos hnpos _
    exact div_le_div_of_nonneg_left (norm_nonneg _) hp (le_mul_of_one_le_right hp.le hlog)
  -- the Perron integral as a series
  have hPsum : HasSum (fun n => LSeries.term a s n * Weil.perronIntegral (fun _ => 1) (x / n) c T)
      (Weil.perronIntegral (fun w => LSeries a (s + w)) x c T) := by
    have hw0 : ∀ t : ℝ, (c : ℂ) + (t : ℂ) * I ≠ 0 := by
      intro t h
      have := congrArg Complex.re h
      simp at this
      linarith
    have hwc : Continuous (fun t : ℝ => (c : ℂ) + (t : ℂ) * I) := by fun_prop
    have hwn : ∀ t : ℝ, c ≤ ‖(c : ℂ) + (t : ℂ) * I‖ := by
      intro t
      have := Complex.abs_re_le_norm ((c : ℂ) + (t : ℂ) * I)
      have hre : ((c : ℂ) + (t : ℂ) * I).re = c := by simp
      rwa [hre, abs_of_pos hc] at this
    have key : HasSum (fun n : ℕ => ∫ t in (-T)..T, LSeries.term a s n *
          (1 * (((x / n : ℝ)) : ℂ) ^ ((c : ℂ) + (t : ℂ) * I) / ((c : ℂ) + (t : ℂ) * I)))
        (∫ t in (-T)..T, LSeries a (s + ((c : ℂ) + (t : ℂ) * I)) *
          (x : ℂ) ^ ((c : ℂ) + (t : ℂ) * I) / ((c : ℂ) + (t : ℂ) * I)) := by
      refine intervalIntegral.hasSum_integral_of_dominated_convergence
        (fun n _ => x ^ c / c * ‖LSeries.term a ((s.re + c : ℝ) : ℂ) n‖) ?_ ?_ ?_ ?_ ?_
      · intro n
        refine Continuous.aestronglyMeasurable ?_
        exact continuous_const.mul
          ((continuous_const.mul (hwc.const_cpow (Or.inr hw0))).div hwc hw0)
      · intro n
        refine Filter.Eventually.of_forall (fun t _ => ?_)
        rcases eq_or_ne n 0 with rfl | hn
        · rw [LSeries.term_zero, zero_mul, norm_zero]
          positivity
        · have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn
          have hy : 0 < x / n := div_pos hx0 hnpos
          rw [norm_mul, one_mul, norm_div, norm_cpow_eq_rpow_re_of_pos hy]
          have hre : ((c : ℂ) + (t : ℂ) * I).re = c := by simp
          rw [hre]
          calc ‖LSeries.term a s n‖ * ((x / n) ^ c / ‖(c : ℂ) + (t : ℂ) * I‖)
              ≤ ‖LSeries.term a s n‖ * ((x / n) ^ c / c) := by
                gcongr
                exact hwn t
            _ = x ^ c / c * ‖LSeries.term a ((s.re + c : ℝ) : ℂ) n‖ := by
                rw [← mul_div_assoc, hnt n hn]; ring
      · exact Filter.Eventually.of_forall (fun t _ => hsn.mul_left _)
      · exact intervalIntegrable_const
      · refine Filter.Eventually.of_forall (fun t _ => ?_)
        have hre : (s + ((c : ℂ) + (t : ℂ) * I)).re = s.re + c := by simp
        have hL : LSeriesSummable a (s + ((c : ℂ) + (t : ℂ) * I)) :=
          LSeriesSummable_of_abscissaOfAbsConv_lt_re (by rw [hre]; exact ha)
        have h0 : HasSum (LSeries.term a (s + ((c : ℂ) + (t : ℂ) * I)))
            (LSeries a (s + ((c : ℂ) + (t : ℂ) * I))) := hL.LSeriesHasSum
        have h := (h0.mul_right ((x : ℂ) ^ ((c : ℂ) + (t : ℂ) * I))).div_const
          ((c : ℂ) + (t : ℂ) * I)
        refine h.congr_fun (fun n => ?_)
        rcases eq_or_ne n 0 with rfl | hn
        · simp [LSeries.term_zero]
        · have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
          rw [LSeries.term_of_ne_zero hn, LSeries.term_of_ne_zero hn,
            Complex.cpow_add _ _ hn', Complex.ofReal_div,
            Complex.div_cpow_ofReal_nonneg hx0.le (Nat.cast_nonneg n), Complex.ofReal_natCast]
          ring
    have := key.mul_left (1 / (2 * (Real.pi : ℂ)))
    refine this.congr_fun (fun n => ?_)
    unfold Weil.perronIntegral
    rw [intervalIntegral.integral_const_mul]
    ring
  -- the partial sum as a series
  have hSsum : HasSum (fun n => LSeries.term a s n * (if 1 < x / (n : ℝ) then (1 : ℂ) else 0))
      (∑ n ∈ Finset.Icc 1 ⌊x⌋₊, a n / (n : ℂ) ^ s) := by
    have hval : (∑ n ∈ Finset.Icc 1 ⌊x⌋₊, a n / (n : ℂ) ^ s) =
        ∑ n ∈ Finset.Icc 1 ⌊x⌋₊, LSeries.term a s n * (if 1 < x / (n : ℝ) then (1 : ℂ) else 0) := by
      refine Finset.sum_congr rfl (fun n hn => ?_)
      rw [Finset.mem_Icc] at hn
      have hn0 : n ≠ 0 := by omega
      have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn0
      have hnx : (n : ℝ) < x :=
        lt_of_le_of_ne ((Nat.cast_le.mpr hn.2).trans (Nat.floor_le hx0.le)) (hxn n)
      rw [LSeries.term_of_ne_zero hn0, if_pos ((one_lt_div hnpos).mpr hnx), mul_one]
    rw [hval]
    refine hasSum_sum_of_ne_finset_zero (fun n hn => ?_)
    · rw [Finset.mem_Icc, not_and_or] at hn
      rcases eq_or_ne n 0 with rfl | hn0
      · simp [LSeries.term_zero]
      · have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn0
        have h1 : ⌊x⌋₊ < n := by omega
        have hxn' : x < n := by
          have := Nat.lt_floor_add_one x
          have h2 : ((⌊x⌋₊ + 1 : ℕ) : ℝ) ≤ n := by exact_mod_cast h1
          push_cast at h2
          linarith
        rw [if_neg (by rw [one_lt_div hnpos]; linarith), mul_zero]
  -- combine
  have hD := hSsum.sub hPsum
  have hG : HasSum (fun n => x ^ c / (Real.pi * T) * R n) (x ^ c / (Real.pi * T) * ∑' n, R n) :=
    hRsum.hasSum.mul_left _
  refine hD.norm_le_of_bounded hG (fun n => ?_)
  rcases eq_or_ne n 0 with rfl | hn
  · rw [LSeries.term_zero, zero_mul, zero_mul, sub_zero, norm_zero]
    exact mul_nonneg (by positivity) (hR0 0)
  · have hnpos : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn
    have hy : 0 < x / n := div_pos hx0 hnpos
    have hy1 : x / n ≠ 1 := by
      intro h
      rw [div_eq_one_iff_eq hnpos.ne'] at h
      exact hxn n h.symm
    have hk := kernel_bound hy hy1 hc hT0
    rw [← mul_sub, norm_mul]
    calc ‖LSeries.term a s n‖ *
          ‖(if 1 < x / (n : ℝ) then (1 : ℂ) else 0) - Weil.perronIntegral (fun _ => 1) (x / n) c T‖
        ≤ ‖LSeries.term a s n‖ * ((x / n) ^ c / (Real.pi * T * |Real.log (x / n)|)) := by
          gcongr
      _ = x ^ c / (Real.pi * T) * R n := by
          rw [mul_div_assoc', hnt n hn, LSeries.norm_term_eq, if_neg hn, Complex.ofReal_re]
          simp only [hRdef]
          ring
