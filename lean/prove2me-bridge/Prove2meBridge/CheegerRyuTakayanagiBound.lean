import Mathlib

/-!
# Round 42 Module #62: Discrete Cheeger / Ryu–Takayanagi Spectral-Gap Cut Bound

Formally certifies the exact spectral-gap lower bound on graph cuts (Ryu–Takayanagi
holographic entanglement entropy `S(A) = |∂A|`) for any `d`-regular symmetric graph
and instantiates it directly on Ramanujan / SQIsign Brandt graphs (`d = p + 1`,
`λ₂ ≤ 2√p`):

1. **Balanced Indicator Vector (`balancedIndicator S`):**
   `f_S(i) = |V \ S|` for `i ∈ S`, and `f_S(i) = -|S|` for `i ∉ S`.
   We prove `∑ i, f_S(i) = 0`, `‖f_S‖² = |V| · |S| · |V \ S|`, and the exact
   Laplacian Dirichlet-form identity
   `⟨f_S, (d I - A) f_S⟩ = |V|² · cutSize(A, S)`.
2. **Cheeger / Ryu–Takayanagi Spectral Cut Bound (`cheeger_cut_lower_bound`):**
   Whenever `⟨f, (d I - A) f⟩ ≥ (d - λ₂) ‖f‖²` for all `f ⊥ 𝟏`, every subset `S`
   satisfies
   ```
   cutSize(A, S) ≥ (d - λ₂) * |S| * |V \ S| / |V|,
   ```
   and for `|S| ≤ |V| / 2` (with `λ₂ ≤ d`),
   ```
   cutSize(A, S) ≥ ((d - λ₂) / 2) * |S|.
   ```
3. **Ramanujan / SQIsign Instantiation (`sqisign_ramanujan_cut_bound`):**
   For `d = p + 1` and `λ₂ ≤ 2√p`, `cutSize(A, S) ≥ ((√p - 1)² / 2) * |S|`.
-/

namespace CheegerRyuTakayanagiBound

open Matrix Finset

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Cut weight `|∂S| = ∑_{i ∈ S} ∑_{j ∈ Sᶜ} A_{ij}` between `S` and `Sᶜ`. -/
def cutSize (A : Matrix V V ℝ) (S : Finset V) : ℝ :=
  ∑ i ∈ S, ∑ j ∈ Sᶜ, A i j

/-- Balanced indicator vector `f_S` orthogonal to the all-ones vector `𝟏`. -/
def balancedIndicator (S : Finset V) (i : V) : ℝ :=
  if i ∈ S then (Sᶜ.card : ℝ) else -(S.card : ℝ)

/-- `f_S` has zero mean (`∑ i, f_S(i) = 0`). -/
theorem sum_balancedIndicator (S : Finset V) :
    (∑ i : V, balancedIndicator S i) = 0 := by
  classical
  have hsplit := (Finset.sum_add_sum_compl S (balancedIndicator S)).symm
  rw [hsplit]
  have h1 : (∑ i ∈ S, balancedIndicator S i) = (S.card : ℝ) * (Sᶜ.card : ℝ) := by
    calc
      (∑ i ∈ S, balancedIndicator S i)
        = ∑ i ∈ S, (Sᶜ.card : ℝ) := Finset.sum_congr rfl (fun i hi => by simp [balancedIndicator, hi])
      _ = (S.card : ℝ) * (Sᶜ.card : ℝ) := by simp [nsmul_eq_mul]
  have h2 : (∑ i ∈ Sᶜ, balancedIndicator S i) = -(Sᶜ.card : ℝ) * (S.card : ℝ) := by
    calc
      (∑ i ∈ Sᶜ, balancedIndicator S i)
        = ∑ i ∈ Sᶜ, -(S.card : ℝ) :=
          Finset.sum_congr rfl (fun i hi => by simp [balancedIndicator, Finset.mem_compl.mp hi])
      _ = -(Sᶜ.card : ℝ) * (S.card : ℝ) := by simp [nsmul_eq_mul]
  rw [h1, h2]
  ring

/-- Exact squared norm `‖f_S‖² = |V| · |S| · |Sᶜ|`. -/
theorem dotProduct_balancedIndicator (S : Finset V) :
    dotProduct (balancedIndicator S) (balancedIndicator S) =
    (Fintype.card V : ℝ) * (S.card : ℝ) * (Sᶜ.card : ℝ) := by
  classical
  unfold dotProduct
  have hsplit := (Finset.sum_add_sum_compl S (fun i => balancedIndicator S i * balancedIndicator S i)).symm
  rw [hsplit]
  have h1 : (∑ i ∈ S, balancedIndicator S i * balancedIndicator S i) =
      (S.card : ℝ) * (Sᶜ.card : ℝ) ^ 2 := by
    calc
      (∑ i ∈ S, balancedIndicator S i * balancedIndicator S i)
        = ∑ i ∈ S, (Sᶜ.card : ℝ) ^ 2 :=
          Finset.sum_congr rfl (fun i hi => by simp [balancedIndicator, hi, sq])
      _ = (S.card : ℝ) * (Sᶜ.card : ℝ) ^ 2 := by simp [nsmul_eq_mul]
  have h2 : (∑ i ∈ Sᶜ, balancedIndicator S i * balancedIndicator S i) =
      (Sᶜ.card : ℝ) * (S.card : ℝ) ^ 2 := by
    calc
      (∑ i ∈ Sᶜ, balancedIndicator S i * balancedIndicator S i)
        = ∑ i ∈ Sᶜ, (S.card : ℝ) ^ 2 :=
          Finset.sum_congr rfl (fun i hi => by simp [balancedIndicator, Finset.mem_compl.mp hi, sq])
      _ = (Sᶜ.card : ℝ) * (S.card : ℝ) ^ 2 := by simp [nsmul_eq_mul]
  have hcard : (S.card : ℝ) + (Sᶜ.card : ℝ) = (Fintype.card V : ℝ) := by
    exact_mod_cast Finset.card_add_card_compl S
  rw [h1, h2]
  linear_combination (S.card : ℝ) * (Sᶜ.card : ℝ) * hcard

/-- Dirichlet energy identity for any `d`-regular symmetric matrix `A`:
`2 ⟨f, (d I - A) f⟩ = ∑_i ∑_j A_{ij} (f_i - f_j)²`. -/
theorem laplacian_dirichlet_form (A : Matrix V V ℝ) (d : ℝ)
    (hAsym : Aᵀ = A) (hreg : ∀ i, (∑ j : V, A i j) = d) (f : V → ℝ) :
    2 * dotProduct f ((d • (1 : Matrix V V ℝ) - A) *ᵥ f) =
    ∑ i : V, ∑ j : V, A i j * (f i - f j) ^ 2 := by
  have hsym : ∀ i j, A j i = A i j := fun i j => by
    have := congrFun (congrFun hAsym i) j
    simpa [Matrix.transpose_apply] using this
  have h1 : (∑ i : V, ∑ j : V, A i j * f i ^ 2) = ∑ i : V, d * (f i * f i) := by
    apply Finset.sum_congr rfl
    intro i _
    rw [← Finset.sum_mul, hreg i, sq]
  have h2 : (∑ i : V, ∑ j : V, A i j * f j ^ 2) = ∑ i : V, d * (f i * f i) := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro j _
    have hcol : (∑ i : V, A i j) = d := by
      have : (∑ i : V, A i j) = ∑ i : V, A j i := Finset.sum_congr rfl (fun i _ => hsym j i)
      rw [this, hreg j]
    rw [← Finset.sum_mul, hcol, sq]
  have hrhs : (∑ i : V, ∑ j : V, A i j * (f i - f j) ^ 2) =
      (∑ i : V, ∑ j : V, A i j * f i ^ 2) + (∑ i : V, ∑ j : V, A i j * f j ^ 2) -
      2 * (∑ i : V, ∑ j : V, A i j * (f i * f j)) := by
    have hterm : ∀ i j, A i j * (f i - f j) ^ 2 =
        A i j * f i ^ 2 + A i j * f j ^ 2 - 2 * (A i j * (f i * f j)) := fun i j => by ring
    simp_rw [hterm, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [hrhs, h1, h2]
  -- Expand LHS
  have hlhs : dotProduct f ((d • (1 : Matrix V V ℝ) - A) *ᵥ f) =
      (∑ i : V, d * (f i * f i)) - (∑ i : V, ∑ j : V, A i j * (f i * f j)) := by
    rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, dotProduct_sub]
    congr 1
    · simp only [dotProduct, Pi.smul_apply, smul_eq_mul]
      apply Finset.sum_congr rfl; intro i _; ring
    · simp only [dotProduct, Matrix.mulVec]
      apply Finset.sum_congr rfl
      intro i _
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl; intro j _; ring
  rw [hlhs]
  ring

/-- Exact Laplacian quadratic form on the balanced indicator vector:
`⟨f_S, (d I - A) f_S⟩ = |V|² · cutSize(A, S)`. -/
theorem laplacian_balancedIndicator (A : Matrix V V ℝ) (d : ℝ)
    (hAsym : Aᵀ = A) (hreg : ∀ i, (∑ j : V, A i j) = d) (S : Finset V) :
    dotProduct (balancedIndicator S) ((d • (1 : Matrix V V ℝ) - A) *ᵥ balancedIndicator S) =
    (Fintype.card V : ℝ) ^ 2 * cutSize A S := by
  classical
  have hsym : ∀ i j, A j i = A i j := fun i j => by
    have := congrFun (congrFun hAsym i) j
    simpa [Matrix.transpose_apply] using this
  have hcard : (S.card : ℝ) + (Sᶜ.card : ℝ) = (Fintype.card V : ℝ) := by
    exact_mod_cast Finset.card_add_card_compl S
  have hdir := laplacian_dirichlet_form A d hAsym hreg (balancedIndicator S)
  -- Split double sum into S x S, S x Sᶜ, Sᶜ x S, Sᶜ x Sᶜ
  have hsum : (∑ i : V, ∑ j : V, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) =
      2 * ((Fintype.card V : ℝ) ^ 2 * cutSize A S) := by
    have houter := (Finset.sum_add_sum_compl S
      (fun i => ∑ j : V, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2)).symm
    rw [houter]
    have hpart1 : (∑ i ∈ S, ∑ j : V, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) =
        (Fintype.card V : ℝ) ^ 2 * cutSize A S := by
      unfold cutSize
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i hi
      rw [(Finset.sum_add_sum_compl S
        (fun j => A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2)).symm]
      have hSS : (∑ j ∈ S, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) = 0 := by
        apply Finset.sum_eq_zero
        intro j hj
        simp [balancedIndicator, hi, hj]
      rw [hSS, zero_add, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j hj
      have hj' : j ∉ S := Finset.mem_compl.mp hj
      simp only [balancedIndicator, hi, hj', ite_true, ite_false]
      have : ((Sᶜ.card : ℝ) - -(S.card : ℝ)) ^ 2 = (Fintype.card V : ℝ) ^ 2 := by
        linear_combination ((Sᶜ.card : ℝ) + (S.card : ℝ) + (Fintype.card V : ℝ)) * hcard
      rw [this]; ring
    have hpart2 : (∑ i ∈ Sᶜ, ∑ j : V, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) =
        (Fintype.card V : ℝ) ^ 2 * cutSize A S := by
      have hswap : (∑ i ∈ Sᶜ, ∑ j : V, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) =
          ∑ i ∈ Sᶜ, ∑ j ∈ S, A i j * (Fintype.card V : ℝ) ^ 2 := by
        apply Finset.sum_congr rfl
        intro i hi
        have hi' : i ∉ S := Finset.mem_compl.mp hi
        rw [(Finset.sum_add_sum_compl S
          (fun j => A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2)).symm]
        have hCC : (∑ j ∈ Sᶜ, A i j * (balancedIndicator S i - balancedIndicator S j) ^ 2) = 0 := by
          apply Finset.sum_eq_zero
          intro j hj
          have hj' : j ∉ S := Finset.mem_compl.mp hj
          simp [balancedIndicator, hi', hj']
        rw [hCC, add_zero]
        apply Finset.sum_congr rfl
        intro j hj
        simp only [balancedIndicator, hi', hj, ite_true, ite_false]
        have : (-(S.card : ℝ) - (Sᶜ.card : ℝ)) ^ 2 = (Fintype.card V : ℝ) ^ 2 := by
          linear_combination ((S.card : ℝ) + (Sᶜ.card : ℝ) + (Fintype.card V : ℝ)) * hcard
        rw [this]
      rw [hswap, Finset.sum_comm]
      unfold cutSize
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      rw [hsym j i]; ring
    rw [hpart1, hpart2]; ring
  linarith

/-- **Discrete Cheeger / Ryu–Takayanagi Spectral-Gap Cut Bound:**
For any `d`-regular symmetric graph with spectral gap `d - λ₂` on `𝟏⊥`,
`cutSize(A, S) ≥ (d - λ₂) * |S| * |V \ S| / |V|`. -/
theorem cheeger_cut_lower_bound (A : Matrix V V ℝ) (d lam2 : ℝ)
    (hAsym : Aᵀ = A) (hreg : ∀ i, (∑ j : V, A i j) = d)
    (hgap : ∀ f : V → ℝ, (∑ i : V, f i) = 0 →
      (d - lam2) * dotProduct f f ≤ dotProduct f ((d • (1 : Matrix V V ℝ) - A) *ᵥ f))
    (hV : 0 < Fintype.card V) (S : Finset V) :
    (d - lam2) * ((S.card : ℝ) * (Sᶜ.card : ℝ) / (Fintype.card V : ℝ)) ≤ cutSize A S := by
  have h1 := hgap (balancedIndicator S) (sum_balancedIndicator S)
  rw [dotProduct_balancedIndicator S, laplacian_balancedIndicator A d hAsym hreg S] at h1
  have hVpos : (0 : ℝ) < (Fintype.card V : ℝ) := by exact_mod_cast hV
  have hVne : (Fintype.card V : ℝ) ≠ 0 := ne_of_gt hVpos
  rw [mul_div_assoc', div_le_iff₀ hVpos]
  have h2 : (Fintype.card V : ℝ) * ((d - lam2) * ((S.card : ℝ) * (Sᶜ.card : ℝ))) ≤
      (Fintype.card V : ℝ) * ((Fintype.card V : ℝ) * cutSize A S) := by
    nlinarith [h1]
  nlinarith

/-- Half-volume Cheeger / Ryu–Takayanagi bound: for `|S| ≤ |V| / 2` and `λ₂ ≤ d`,
`cutSize(A, S) ≥ ((d - λ₂) / 2) * |S|`. -/
theorem cheeger_half_cut_lower_bound (A : Matrix V V ℝ) (d lam2 : ℝ)
    (hAsym : Aᵀ = A) (hreg : ∀ i, (∑ j : V, A i j) = d)
    (hgap : ∀ f : V → ℝ, (∑ i : V, f i) = 0 →
      (d - lam2) * dotProduct f f ≤ dotProduct f ((d • (1 : Matrix V V ℝ) - A) *ᵥ f))
    (hV : 0 < Fintype.card V) (hd : lam2 ≤ d)
    (S : Finset V) (hS : 2 * S.card ≤ Fintype.card V) :
    ((d - lam2) / 2) * (S.card : ℝ) ≤ cutSize A S := by
  have hbase := cheeger_cut_lower_bound A d lam2 hAsym hreg hgap hV S
  have hVpos : (0 : ℝ) < (Fintype.card V : ℝ) := by exact_mod_cast hV
  have hcard : (S.card : ℝ) + (Sᶜ.card : ℝ) = (Fintype.card V : ℝ) := by
    exact_mod_cast Finset.card_add_card_compl S
  have hS_le : 2 * (S.card : ℝ) ≤ (Fintype.card V : ℝ) := by exact_mod_cast hS
  have hSc_ge : (Fintype.card V : ℝ) / 2 ≤ (Sᶜ.card : ℝ) := by linarith
  have hratio : (1 / 2 : ℝ) ≤ (Sᶜ.card : ℝ) / (Fintype.card V : ℝ) := by
    rw [div_le_div_iff₀ (by norm_num) hVpos]
    linarith
  have hmul : ((d - lam2) / 2) * (S.card : ℝ) ≤
      (d - lam2) * ((S.card : ℝ) * (Sᶜ.card : ℝ) / (Fintype.card V : ℝ)) := by
    have hnn : 0 ≤ (d - lam2) * (S.card : ℝ) := mul_nonneg (by linarith) (Nat.cast_nonneg _)
    have : (d - lam2) * (S.card : ℝ) * (1 / 2 : ℝ) ≤
        (d - lam2) * (S.card : ℝ) * ((Sᶜ.card : ℝ) / (Fintype.card V : ℝ)) :=
      mul_le_mul_of_nonneg_left hratio hnn
    linarith [show (d - lam2) * (S.card : ℝ) * ((Sᶜ.card : ℝ) / (Fintype.card V : ℝ)) =
      (d - lam2) * ((S.card : ℝ) * (Sᶜ.card : ℝ) / (Fintype.card V : ℝ)) by ring]
  linarith

/-- **SQIsign Ramanujan Graph Ryu–Takayanagi Entanglement Bound:**
For any `(p+1)`-regular Ramanujan graph (`λ₂ ≤ 2√p`, `p ≥ 0`) and any `|S| ≤ |V|/2`,
`cutSize(A, S) ≥ ((√p - 1)² / 2) * |S|`. -/
theorem sqisign_ramanujan_cut_bound (A : Matrix V V ℝ) (p lam2 : ℝ)
    (hp : 0 ≤ p) (hAsym : Aᵀ = A) (hreg : ∀ i, (∑ j : V, A i j) = p + 1)
    (hram : lam2 ≤ 2 * Real.sqrt p)
    (hgap : ∀ f : V → ℝ, (∑ i : V, f i) = 0 →
      (p + 1 - lam2) * dotProduct f f ≤ dotProduct f (((p + 1) • (1 : Matrix V V ℝ) - A) *ᵥ f))
    (hV : 0 < Fintype.card V) (S : Finset V) (hS : 2 * S.card ≤ Fintype.card V) :
    ((Real.sqrt p - 1) ^ 2 / 2) * (S.card : ℝ) ≤ cutSize A S := by
  have hsq : Real.sqrt p ^ 2 = p := Real.sq_sqrt hp
  have hsq_nn : 0 ≤ (Real.sqrt p - 1) ^ 2 := sq_nonneg _
  have hd : lam2 ≤ p + 1 := by nlinarith [hram, hsq, hsq_nn]
  have hhalf := cheeger_half_cut_lower_bound A (p + 1) lam2 hAsym hreg hgap hV hd S hS
  have hdiff : (Real.sqrt p - 1) ^ 2 ≤ p + 1 - lam2 := by nlinarith [hram, hsq]
  have hSnn : (0 : ℝ) ≤ (S.card : ℝ) := Nat.cast_nonneg _
  have hmono : ((Real.sqrt p - 1) ^ 2 / 2) * (S.card : ℝ) ≤ ((p + 1 - lam2) / 2) * (S.card : ℝ) := by
    nlinarith
  linarith

end CheegerRyuTakayanagiBound
