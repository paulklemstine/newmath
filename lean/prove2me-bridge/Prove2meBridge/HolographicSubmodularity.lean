import Mathlib
import Prove2meBridge.CheegerRyuTakayanagiBound

/-!
# Round 43 Module #64: Discrete Graph-Cut Submodularity (Strong Subadditivity of RT Entropy)

Building directly on `CheegerRyuTakayanagiBound.lean`, we formally prove the
exact discrete graph-cut submodularity identity and inequality (Strong Subadditivity
of Ryu–Takayanagi holographic entanglement entropy) for any finite vertex set `V`
and any symmetric nonnegative edge-weight matrix `w : Matrix V V ℝ`:

1. **Exact Cut-Submodularity Identity (`cutSize_submodularity_identity`):**
   ```
   cut(A) + cut(B) - (cut(A ∪ B) + cut(A ∩ B)) = 2 ∑_{u ∈ A \ B} ∑_{v ∈ B \ A} w(u, v).
   ```
2. **Discrete Graph-Cut Submodularity (`holographic_cut_submodular`):**
   For all `A, B : Finset V`,
   ```
   cut(A ∪ B) + cut(A ∩ B) ≤ cut(A) + cut(B).
   ```
3. **Strong Subadditivity Form (`holographic_strong_subadditivity`):**
   For any three subsets `X, Y, Z : Finset V`,
   ```
   cut(X ∪ Y ∪ Z) + cut(Y) ≤ cut(X ∪ Y) + cut(Y ∪ Z)
   ```
   whenever `X` and `Z` are disjoint (`Disjoint X Z`).
-/

namespace HolographicSubmodularity

open Matrix Finset CheegerRyuTakayanagiBound

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Rewrite `cutSize w S` as a full double sum over `V × V` with an indicator. -/
private lemma cutSize_eq_sum_ite (w : Matrix V V ℝ) (S : Finset V) :
    cutSize w S = ∑ u : V, ∑ v : V, if u ∈ S ∧ v ∉ S then w u v else 0 := by
  unfold cutSize
  calc ∑ i ∈ S, ∑ j ∈ Sᶜ, w i j
      = ∑ i ∈ Finset.univ.filter (fun u => u ∈ S),
          ∑ j ∈ Finset.univ.filter (fun v => v ∉ S), w i j := by
        refine Finset.sum_congr (by ext u; simp)
          (fun i _ => Finset.sum_congr (by ext v; simp) (fun _ _ => rfl))
    _ = ∑ u : V, if u ∈ S then (∑ v : V, if v ∉ S then w u v else 0) else 0 := by
        rw [Finset.sum_filter]
        refine Finset.sum_congr rfl (fun u _ => ?_)
        split_ifs <;> simp [Finset.sum_filter]
    _ = ∑ u : V, ∑ v : V, if u ∈ S ∧ v ∉ S then w u v else 0 := by
        refine Finset.sum_congr rfl (fun u _ => ?_)
        by_cases hu : u ∈ S <;> simp [hu]

-- Pointwise indicator identity for every ordered pair `(u, v) ∈ V × V`.
omit [Fintype V] in
private lemma indicator_submod_pointwise (A B : Finset V) (u v : V) (c : ℝ) :
    (if u ∈ A ∧ v ∉ A then c else 0) +
    (if u ∈ B ∧ v ∉ B then c else 0) -
    ((if u ∈ A ∪ B ∧ v ∉ A ∪ B then c else 0) +
     (if u ∈ A ∩ B ∧ v ∉ A ∩ B then c else 0)) =
    (if u ∈ A \ B ∧ v ∈ B \ A then c else 0) +
    (if u ∈ B \ A ∧ v ∈ A \ B then c else 0) := by
  by_cases huA : u ∈ A <;> by_cases huB : u ∈ B <;>
    by_cases hvA : v ∈ A <;> by_cases hvB : v ∈ B <;>
    simp [huA, huB, hvA, hvB]

/-- **Exact Graph-Cut Submodularity Identity:**
`cut(A) + cut(B) - (cut(A ∪ B) + cut(A ∩ B)) = 2 ∑_{u ∈ A \ B} ∑_{v ∈ B \ A} w(u, v)`. -/
theorem cutSize_submodularity_identity (w : Matrix V V ℝ) (hsym : wᵀ = w)
    (A B : Finset V) :
    cutSize w A + cutSize w B - (cutSize w (A ∪ B) + cutSize w (A ∩ B)) =
    2 * ∑ u ∈ A \ B, ∑ v ∈ B \ A, w u v := by
  have hsym_pt : ∀ u v, w v u = w u v := fun u v => by
    have := congrFun (congrFun hsym u) v
    simpa [Matrix.transpose_apply] using this
  rw [cutSize_eq_sum_ite w A, cutSize_eq_sum_ite w B,
      cutSize_eq_sum_ite w (A ∪ B), cutSize_eq_sum_ite w (A ∩ B)]
  simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  have hpt :
      (∑ u : V, ∑ v : V,
        ((if u ∈ A ∧ v ∉ A then w u v else 0) + (if u ∈ B ∧ v ∉ B then w u v else 0) -
         ((if u ∈ A ∪ B ∧ v ∉ A ∪ B then w u v else 0) + (if u ∈ A ∩ B ∧ v ∉ A ∩ B then w u v else 0)))) =
      (∑ u : V, ∑ v : V, if u ∈ A \ B ∧ v ∈ B \ A then w u v else 0) +
      (∑ u : V, ∑ v : V, if u ∈ B \ A ∧ v ∈ A \ B then w u v else 0) := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro u _
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro v _
    exact indicator_submod_pointwise A B u v (w u v)
  rw [hpt]
  have hblock1 : (∑ u : V, ∑ v : V, if u ∈ A \ B ∧ v ∈ B \ A then w u v else 0) =
      ∑ u ∈ A \ B, ∑ v ∈ B \ A, w u v := by
    symm
    calc ∑ u ∈ A \ B, ∑ v ∈ B \ A, w u v
        = ∑ u ∈ Finset.univ.filter (fun u => u ∈ A \ B),
            ∑ v ∈ Finset.univ.filter (fun v => v ∈ B \ A), w u v := by
          refine Finset.sum_congr (by ext u; simp)
            (fun u _ => Finset.sum_congr (by ext v; simp) (fun _ _ => rfl))
      _ = ∑ u : V, if u ∈ A \ B then (∑ v : V, if v ∈ B \ A then w u v else 0) else 0 := by
          rw [Finset.sum_filter]
          refine Finset.sum_congr rfl (fun u _ => ?_)
          split_ifs <;> simp [Finset.sum_filter]
      _ = ∑ u : V, ∑ v : V, if u ∈ A \ B ∧ v ∈ B \ A then w u v else 0 := by
          refine Finset.sum_congr rfl (fun u _ => ?_)
          by_cases hu : u ∈ A \ B <;> simp [hu]
  have hblock2 : (∑ u : V, ∑ v : V, if u ∈ B \ A ∧ v ∈ A \ B then w u v else 0) =
      ∑ u ∈ A \ B, ∑ v ∈ B \ A, w u v := by
    rw [Finset.sum_comm]
    have hswap : (∑ v : V, ∑ u : V, if u ∈ B \ A ∧ v ∈ A \ B then w u v else 0) =
        ∑ v : V, ∑ u : V, if v ∈ A \ B ∧ u ∈ B \ A then w v u else 0 := by
      refine Finset.sum_congr rfl (fun v _ => Finset.sum_congr rfl (fun u _ => ?_))
      by_cases h1 : u ∈ B \ A <;> by_cases h2 : v ∈ A \ B <;> simp [h1, h2, hsym_pt v u]
    rw [hswap]
    exact hblock1
  rw [hblock1, hblock2]
  ring

/-- **Discrete Graph-Cut Submodularity Theorem:**
For any symmetric nonnegative edge-weight matrix `w`,
`cut(A ∪ B) + cut(A ∩ B) ≤ cut(A) + cut(B)`. -/
theorem holographic_cut_submodular (w : Matrix V V ℝ) (hsym : wᵀ = w)
    (hnn : ∀ u v, 0 ≤ w u v) (A B : Finset V) :
    cutSize w (A ∪ B) + cutSize w (A ∩ B) ≤ cutSize w A + cutSize w B := by
  have hid := cutSize_submodularity_identity w hsym A B
  have hpos : 0 ≤ ∑ u ∈ A \ B, ∑ v ∈ B \ A, w u v :=
    Finset.sum_nonneg (fun u _ => Finset.sum_nonneg (fun v _ => hnn u v))
  linarith

/-- **Holographic Strong Subadditivity (SSA):**
For disjoint `X, Z` and any `Y`, `cut(X ∪ Y ∪ Z) + cut(Y) ≤ cut(X ∪ Y) + cut(Y ∪ Z)`. -/
theorem holographic_strong_subadditivity (w : Matrix V V ℝ) (hsym : wᵀ = w)
    (hnn : ∀ u v, 0 ≤ w u v) (X Y Z : Finset V) (hXZ : Disjoint X Z) :
    cutSize w (X ∪ Y ∪ Z) + cutSize w Y ≤ cutSize w (X ∪ Y) + cutSize w (Y ∪ Z) := by
  have hsub := holographic_cut_submodular w hsym hnn (X ∪ Y) (Y ∪ Z)
  have hunion : (X ∪ Y) ∪ (Y ∪ Z) = X ∪ Y ∪ Z := by
    ext v; simp
  have hinter : (X ∪ Y) ∩ (Y ∪ Z) = Y := by
    ext v
    simp only [Finset.mem_inter, Finset.mem_union]
    constructor
    · rintro ⟨hX | hY, hY' | hZ⟩
      · exact hY'
      · exact False.elim (Finset.disjoint_left.mp hXZ hX hZ)
      · exact hY
      · exact hY
    · intro hY; exact ⟨Or.inr hY, Or.inl hY⟩
  rw [hunion, hinter] at hsub
  exact hsub

end HolographicSubmodularity
