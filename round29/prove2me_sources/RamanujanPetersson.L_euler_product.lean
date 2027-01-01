import Mathlib
import Definitions.Def_RamanujanPetersson_tau
import Theorems.Thm_RamanujanPetersson_exists_heckeTn_gamma1_coeff_mul_primePow_eigen
import Theorems.Thm_RamanujanPetersson_L_series_summable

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

open RamanujanPetersson

theorem term_prime_pow (s : ℂ) (p : ℕ) (hp : p.Prime) (n : ℕ) :
    LSeries.term tau s (p ^ n) = tau (p ^ n) * ((p : ℂ) ^ (-s)) ^ n := by
  have h : ((p ^ n : ℕ) : ℂ) ^ s = ((p : ℂ) ^ s) ^ n := by
    induction n with
    | zero => simp
    | succ n ih => rw [pow_succ, Nat.cast_mul, Complex.natCast_mul_natCast_cpow, ih, pow_succ]
  rw [LSeries.term_of_ne_zero (pow_ne_zero _ hp.ne_zero), h, Complex.cpow_neg, inv_pow,
    div_eq_mul_inv]

theorem term_mul (s : ℂ) {m n : ℕ} (h : m.Coprime n) :
    LSeries.term tau s (m * n) = LSeries.term tau s m * LSeries.term tau s n := by
  rcases Nat.eq_zero_or_pos m with rfl | hm
  · simp
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  rw [LSeries.term_of_ne_zero (Nat.mul_pos hm hn).ne', LSeries.term_of_ne_zero hm.ne',
    LSeries.term_of_ne_zero hn.ne', Nat.cast_mul, Complex.natCast_mul_natCast_cpow,
    hecke.1 m n h, mul_div_mul_comm]

theorem local_factor (s : ℂ) (hs : LSeriesSummable tau s) (p : ℕ) (hp : p.Prime) :
    ∑' n : ℕ, LSeries.term tau s (p ^ n) =
      (1 - tau p * (p : ℂ) ^ (-s) + (p : ℂ) ^ (11 - 2 * s))⁻¹ := by
  have hsum : Summable fun n : ℕ => LSeries.term tau s (p ^ n) :=
    hs.comp_injective (Nat.pow_right_injective hp.two_le)
  have hx : (p : ℂ) ^ (11 - 2 * s) = (p : ℂ) ^ 11 * ((p : ℂ) ^ (-s)) ^ 2 := by
    rw [show (11 - 2 * s : ℂ) = ((11 : ℕ) : ℂ) + ((2 : ℕ) : ℂ) * (-s) by push_cast; ring,
      Complex.cpow_add _ _ (Nat.cast_ne_zero.2 hp.ne_zero), Complex.cpow_natCast,
      Complex.cpow_nat_mul]
  have h1 : Summable fun n : ℕ => LSeries.term tau s (p ^ (n + 1)) :=
    (summable_nat_add_iff (f := fun n : ℕ => LSeries.term tau s (p ^ n)) 1).2 hsum
  have e0 := hsum.tsum_eq_zero_add
  have e1 := h1.tsum_eq_zero_add
  have hrec : ∀ n : ℕ, LSeries.term tau s (p ^ (n + 1 + 1)) =
      tau p * (p : ℂ) ^ (-s) * LSeries.term tau s (p ^ (n + 1)) -
        (p : ℂ) ^ (11 - 2 * s) * LSeries.term tau s (p ^ n) := by
    intro n
    rw [term_prime_pow s p hp, term_prime_pow s p hp, term_prime_pow s p hp,
      show n + 1 + 1 = n + 2 from rfl, hecke.2 p n hp, hx]
    ring
  have e2 : ∑' n : ℕ, LSeries.term tau s (p ^ (n + 1 + 1)) =
      tau p * (p : ℂ) ^ (-s) * ∑' n : ℕ, LSeries.term tau s (p ^ (n + 1)) -
        (p : ℂ) ^ (11 - 2 * s) * ∑' n : ℕ, LSeries.term tau s (p ^ n) := by
    rw [← tsum_mul_left, ← tsum_mul_left,
      ← (h1.mul_left _).tsum_sub (hsum.mul_left _)]
    exact tsum_congr hrec
  rw [e2] at e1
  have t0 : LSeries.term tau s (p ^ 0) = 1 := by rw [term_prime_pow s p hp]; simp [tau_one]
  have t1 : LSeries.term tau s (p ^ (0 + 1)) = tau p * (p : ℂ) ^ (-s) := by
    rw [term_prime_pow s p hp]; simp
  rw [t0] at e0
  rw [t1] at e1
  refine eq_inv_of_mul_eq_one_left ?_
  linear_combination (1 - tau p * (p : ℂ) ^ (-s)) * e0 + e1

end TauHecke

open RamanujanPetersson in
theorem solution (s : ℂ) (hs : 13 / 2 < s.re) :
    HasProd (fun p : Nat.Primes =>
        ∑' n : ℕ, tau ((p : ℕ) ^ n) / ((p : ℕ) : ℂ) ^ ((n : ℂ) * s)) (LSeries tau s) ∧
    HasProd (fun p : Nat.Primes =>
        (1 - tau p * ((p : ℕ) : ℂ) ^ (-s) + ((p : ℕ) : ℂ) ^ (11 - 2 * s))⁻¹) (LSeries tau s) := by
  have hsum : LSeriesSummable tau s := RamanujanPetersson.L_series_summable s hs
  have key : HasProd (fun p : Nat.Primes => ∑' n : ℕ, LSeries.term tau s ((p : ℕ) ^ n))
      (LSeries tau s) :=
    EulerProduct.eulerProduct_hasProd (by simp [TauHecke.tau_one]) (TauHecke.term_mul s)
      hsum.norm (LSeries.term_zero _ _)
  constructor
  · refine key.congr_fun fun p => tsum_congr fun n => ?_
    rw [TauHecke.term_prime_pow s p p.2, Complex.cpow_nat_mul, Complex.cpow_neg, inv_pow,
      div_eq_mul_inv]
  · exact key.congr_fun fun p => (TauHecke.local_factor s hsum p p.2).symm
