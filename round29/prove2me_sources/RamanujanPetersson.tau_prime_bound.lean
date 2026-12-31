import Mathlib
import Definitions.Def_RamanujanPetersson_tau
import Theorems.Thm_RamanujanPetersson_deligne_hecke_root_bound
import Theorems.Thm_RamanujanPetersson_exists_heckeTn_gamma1_coeff_mul_primePow_eigen

set_option autoImplicit false

open UpperHalfPlane Filter Asymptotics MatrixGroups
open scoped Real

namespace TauHecke

open RamanujanPetersson CongruenceSubgroup
open scoped ModularForm

/-- `Δ` as a cusp form on any subgroup equal to `𝒮ℒ`; it spans the space of weight 12. -/
theorem exists_delta : ∀ Γ : Subgroup (GL (Fin 2) ℝ), Γ = 𝒮ℒ →
    ∃ F : CuspForm Γ 12, ⇑F = ModularForm.discriminant ∧
      ∀ G : CuspForm Γ 12, ∃ c : ℂ, ⇑G = c • ⇑F := by
  rintro _ rfl
  refine ⟨CuspForm.discriminant, rfl, fun G => ?_⟩
  obtain ⟨c, hc⟩ := CuspForm.exists_smul_discriminant_of_weight_eq_twelve G
  exact ⟨c, by rw [← hc]; rfl⟩

theorem mem_Gamma1_one (γ : SL(2, ℤ)) : γ ∈ Gamma1 1 := by
  rw [Gamma1_mem]
  exact ⟨Subsingleton.elim _ _, Subsingleton.elim _ _, Subsingleton.elim _ _⟩

theorem coe_Gamma1_one :
    ((Gamma1 1 : Subgroup SL(2, ℤ)) : Subgroup (GL (Fin 2) ℝ)) = 𝒮ℒ := by
  have h : (Gamma1 1 : Subgroup SL(2, ℤ)) = ⊤ := by
    ext γ; simp [mem_Gamma1_one γ]
  rw [h]
  ext g
  simp

theorem tau_zero : tau 0 = 0 := by
  unfold tau
  apply PowerSeries.coeff_of_lt_order
  rw [ModularForm.discriminant_qExpansion_order]
  simp

theorem tau_one : tau 1 = 1 := ModularForm.discriminant_qExpansion_coeff_one

/-- `Δ` on `Γ₁(1)` with trivial character. -/
theorem exists_F : ∃ F : CuspForm ((Gamma1 1 : Subgroup SL(2, ℤ)) : Subgroup (GL (Fin 2) ℝ)) 12,
    ⇑F = ModularForm.discriminant ∧
    (∀ G : CuspForm ((Gamma1 1 : Subgroup SL(2, ℤ)) : Subgroup (GL (Fin 2) ℝ)) 12,
      ∃ c : ℂ, G = c • F) ∧
    (∀ n : ℕ, (qExpansion 1 F).coeff n = tau n) ∧
    (∀ γ : SL(2, ℤ), ⇑F ∣[(12 : ℤ)] γ = ⇑F) := by
  obtain ⟨F, hF, h1⟩ := exists_delta _ coe_Gamma1_one
  refine ⟨F, hF, fun G => ?_, fun n => by rw [hF]; rfl, fun γ => ?_⟩
  · obtain ⟨c, hc⟩ := h1 G
    exact ⟨c, DFunLike.coe_injective hc⟩
  · exact SlashInvariantFormClass.slash_action_eq F _
      (Subgroup.mem_map_of_mem _ (mem_Gamma1_one γ))

/-- Hecke relations for `τ`, from the Hecke operators `T_n` on `S₁₂(Γ₁(1)) = ℂ Δ`. -/
theorem hecke : (∀ m n : ℕ, m.Coprime n → tau (m * n) = tau m * tau n) ∧
    ∀ p r : ℕ, p.Prime →
      tau (p ^ (r + 2)) = tau p * tau (p ^ (r + 1)) - (p : ℂ) ^ 11 * tau (p ^ r) := by
  obtain ⟨F, hF, hspan, hco, hsl⟩ := exists_F
  obtain ⟨D, T, hD, -, -, hmul, hpp, -, hchi⟩ :=
    RamanujanPetersson.exists_heckeTn_gamma1_coeff_mul_primePow_eigen 1 12
  have hone : ∀ x : ZMod 1, (1 : DirichletCharacter ℂ 1) x = 1 := fun x =>
    MulChar.one_apply (isUnit_of_subsingleton x)
  have hcan : ∀ c c' : ℂ, c • F = c' • F → c = c' := by
    intro c c' h
    have h2 : (c • F) I = (c' • F) I := by rw [h]
    have h3 : c * F I = c' * F I := h2
    rw [hF] at h3
    exact mul_right_cancel₀ (ModularForm.discriminant_ne_zero I) h3
  have hT : ∀ n : ℕ, 0 < n → T n F = tau n • F := by
    intro n hn
    rw [← hco n]
    exact (hchi 1 F (fun γ _ => by rw [hsl γ, hone, one_smul])).2
      (by rw [hco, tau_one]) (fun p _ => hspan (T p F)) n hn
  have hDF : ∀ p : ℕ, D p F = F := by
    intro p
    apply DFunLike.coe_injective
    rw [hD p (Nat.coprime_one_right p) 1 (one_mem _) (Subsingleton.elim _ _), hsl]
  constructor
  · intro m n hmn
    rcases Nat.eq_zero_or_pos m with rfl | hm
    · have : n = 1 := by simpa using hmn
      subst this; simp [tau_zero]
    rcases Nat.eq_zero_or_pos n with rfl | hn
    · have : m = 1 := by simpa using hmn
      subst this; simp [tau_zero]
    apply hcan
    rw [← hT _ (Nat.mul_pos hm hn), hmul m n hmn, Module.End.mul_apply, hT n hn, map_smul,
      hT m hm, smul_smul, mul_comm]
  · intro p r hp
    apply hcan
    have h11 : (p : ℂ) ^ ((12 : ℤ) - 1) = (p : ℂ) ^ 11 := by
      rw [show ((12 : ℤ) - 1) = ((11 : ℕ) : ℤ) by norm_num, zpow_natCast]
    rw [← hT _ (pow_pos hp.pos _), hpp p r hp (by simpa using hp.one_lt.ne'), h11,
      LinearMap.sub_apply, LinearMap.smul_apply, Module.End.mul_apply, Module.End.mul_apply,
      hT _ (pow_pos hp.pos _), hT _ (pow_pos hp.pos _), map_smul, map_smul, hT p hp.pos, hDF,
      sub_smul, smul_smul, smul_smul, mul_comm (tau p)]

end TauHecke

namespace TauHecke

open RamanujanPetersson CongruenceSubgroup
open scoped ModularForm

/-- The Hecke recursion in the shape of `deligne_hecke_root_bound`. -/
theorem hrec (q n : ℕ) (hq : q.Prime) :
    tau (q * n) = tau q * tau n - (q : ℂ) ^ 11 * (if q ∣ n then tau (n / q) else 0) := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [tau_zero]
  obtain ⟨r, m, hm, rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hn.ne' q hq.ne_one
  have hc : ∀ j : ℕ, (q ^ j).Coprime m := fun j =>
    Nat.Coprime.pow_left j ((Nat.Prime.coprime_iff_not_dvd hq).2 hm)
  cases r with
  | zero => simp [hm, hecke.1 q m ((Nat.Prime.coprime_iff_not_dvd hq).2 hm)]
  | succ r =>
    have hd : q ∣ q ^ (r + 1) * m := Dvd.dvd.mul_right (dvd_pow_self q (Nat.succ_ne_zero r)) m
    have e1 : q * (q ^ (r + 1) * m) = q ^ (r + 2) * m := by ring
    have e2 : q ^ (r + 1) * m / q = q ^ r * m := by
      rw [show q ^ (r + 1) * m = q * (q ^ r * m) by ring, Nat.mul_div_cancel_left _ hq.pos]
    rw [if_pos hd, e1, e2, hecke.1 _ _ (hc _), hecke.1 _ _ (hc _), hecke.1 _ _ (hc _),
      hecke.2 q r hq]
    ring

/-- Deligne's bound for the roots of `X² - τ(p) X + p¹¹`. -/
theorem root_bound (p : ℕ) (hp : p.Prime) (α : ℂ)
    (hα : α ^ 2 - tau p * α + (p : ℂ) ^ 11 = 0) : ‖α‖ ≤ (p : ℝ) ^ ((11 : ℝ) / 2) := by
  obtain ⟨F, hF, hspan, hco, hsl⟩ := exists_F
  have hone : ∀ x : ZMod 1, (1 : DirichletCharacter ℂ 1) x = 1 := fun x =>
    MulChar.one_apply (isUnit_of_subsingleton x)
  have h11 : ∀ q : ℕ, (q : ℂ) ^ ((12 : ℤ) - 1) = (q : ℂ) ^ 11 := fun q => by
    rw [show ((12 : ℤ) - 1) = ((11 : ℕ) : ℤ) by norm_num, zpow_natCast]
  have h := RamanujanPetersson.deligne_hecke_root_bound 1 one_pos 12 (by norm_num) 1 F
    (fun γ _ => by rw [hsl γ, hone, one_smul]) (by rw [hco, tau_one])
    (fun q n hq _ => by
      simp only [hco]
      rw [hone, h11, one_mul]
      exact hrec q n hq)
    p hp (by simpa using hp.one_lt.ne') α (by rw [hco, hone, h11, one_mul]; exact hα)
  have e : (((12 : ℤ) : ℝ) - 1) / 2 = (11 : ℝ) / 2 := by norm_num
  rwa [e] at h

/-- `τ(p) = α + β`, `p¹¹ = α β` with `|α|, |β| ≤ p^{11/2}`. -/
theorem exists_roots (p : ℕ) (hp : p.Prime) : ∃ α β : ℂ, tau p = α + β ∧ (p : ℂ) ^ 11 = α * β ∧
    ‖α‖ ≤ (p : ℝ) ^ ((11 : ℝ) / 2) ∧ ‖β‖ ≤ (p : ℝ) ^ ((11 : ℝ) / 2) := by
  obtain ⟨s, hs⟩ := IsAlgClosed.exists_pow_nat_eq (tau p ^ 2 - 4 * (p : ℂ) ^ 11) two_pos
  refine ⟨(tau p + s) / 2, (tau p - s) / 2, by ring, by linear_combination (1 / 4 : ℂ) * hs,
    root_bound p hp _ (by linear_combination (1 / 4 : ℂ) * hs),
    root_bound p hp _ (by linear_combination (1 / 4 : ℂ) * hs)⟩

end TauHecke

open RamanujanPetersson in
theorem solution :
    ∀ p : ℕ, p.Prime → ‖tau p‖ ≤ 2 * (p : ℝ) ^ ((11 : ℝ) / 2) := by
  intro p hp
  obtain ⟨α, β, h, -, hα, hβ⟩ := TauHecke.exists_roots p hp
  rw [h, two_mul]
  exact (norm_add_le _ _).trans (add_le_add hα hβ)
