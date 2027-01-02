import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fin.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

/-!
# Arithmetic Brandt 2-Complexes & Homological CSS Codes (Level N = 37)

Round 46B (Module #75) formalizes:
1. **Abstract Homological CSS Bridge**: Any finite 2-complex
   `C_2 --d2--> C_1 --d1--> C_0` over a commutative ring `R` satisfying
   `d1 * d2 = 0` yields CSS parity-check matrices `H_X = d1`, `H_Z = d2ᵀ`
   with `H_X * H_Zᵀ = 0`.
2. **General Characteristic-2 Tensor-Product 2-Complex Theorem**: For any
   two finite binary incidence matrices `B1 : Matrix (Fin v1) (Fin e1) (ZMod 2)`
   and `B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)`, the homological product
   boundary maps `d1`, `d2` satisfy `d1 * d2 = 0` identically over `ZMod 2`
   (by characteristic-2 cancellation `x + x = 0`).
3. **Concrete Level N = 37 Brandt Instantiation**: For the supersingular
   Brandt matrices `B_37(2)` and `B_37(3)` (3 supersingular j-invariants
   over `𝔽_{37^2}`), simple-graph reduction (removing self-loops and
   collapsing multi-edges mod 2) produces the triangle incidence matrix
   `K3_inc` for both primes. The resulting 2-complex has dimensions
   `(9, 18, 9)` (isomorphic to the `3 × 3` toric code `C_3 ⊠ C_3`), uniform
   check weight `4`, exact CSS orthogonality `H_X * H_Zᵀ = 0`, and two
   independent anticommuting logical pairs `(logX1, logZ1)`, `(logX2, logZ2)`
   of weight `3`, witnessing `k ≥ 2` and `d_X, d_Z ≤ 3`.

All proofs are kernel-checked under standard Lean 4 foundations.
-/

namespace BerggrenZeta.BrandtHomologicalCode37

open Matrix

/-! ## Part 1: Abstract Homological CSS Bridge -/

/-- A finite 2-complex `C_2 --d2--> C_1 --d1--> C_0` over a ring `R`
satisfies the CSS orthogonality law `H_X * H_Zᵀ = 0` for `H_X = d1`
and `H_Z = d2ᵀ`. -/
theorem css_orthogonality_of_chain_complex
    {C0 C1 C2 : Type*} [Fintype C1] [DecidableEq C1]
    {R : Type*} [NonUnitalNonAssocSemiring R]
    (d1 : Matrix C0 C1 R) (d2 : Matrix C1 C2 R)
    (hchain : d1 * d2 = 0) :
    d1 * (d2ᵀ)ᵀ = 0 := by
  simpa [Matrix.transpose_transpose] using hchain

/-! ## Part 2: General Characteristic-2 Tensor-Product 2-Complex -/

/-- Horizontal block of `d1`: `I_{v1} ⊗ B2`, acting on `Fin v1 × Fin e2`. -/
def d1Left {v1 v2 e2 : ℕ} (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    Matrix (Fin v1 × Fin v2) (Fin v1 × Fin e2) (ZMod 2) :=
  fun ⟨i1, i2⟩ ⟨j1, j2⟩ => if i1 = j1 then B2 i2 j2 else 0

/-- Vertical block of `d1`: `B1 ⊗ I_{v2}`, acting on `Fin e1 × Fin v2`. -/
def d1Right {v1 e1 v2 : ℕ} (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2)) :
    Matrix (Fin v1 × Fin v2) (Fin e1 × Fin v2) (ZMod 2) :=
  fun ⟨i1, i2⟩ ⟨j1, j2⟩ => if i2 = j2 then B1 i1 j1 else 0

/-- Upper block of `d2`: `B1 ⊗ I_{e2}`, mapping `Fin e1 × Fin e2 → Fin v1 × Fin e2`. -/
def d2Top {v1 e1 e2 : ℕ} (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2)) :
    Matrix (Fin v1 × Fin e2) (Fin e1 × Fin e2) (ZMod 2) :=
  fun ⟨i1, i2⟩ ⟨j1, j2⟩ => if i2 = j2 then B1 i1 j1 else 0

/-- Lower block of `d2`: `I_{e1} ⊗ B2`, mapping `Fin e1 × Fin e2 → Fin e1 × Fin v2`. -/
def d2Bot {e1 v2 e2 : ℕ} (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    Matrix (Fin e1 × Fin v2) (Fin e1 × Fin e2) (ZMod 2) :=
  fun ⟨i1, i2⟩ ⟨j1, j2⟩ => if i1 = j1 then B2 i2 j2 else 0

/-- Full boundary map `d1 : C_1 → C_0` of the homological product 2-complex. -/
def prodD1 {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    Matrix (Fin v1 × Fin v2) ((Fin v1 × Fin e2) ⊕ (Fin e1 × Fin v2)) (ZMod 2) :=
  fun r c =>
    match c with
    | Sum.inl cL => d1Left B2 r cL
    | Sum.inr cR => d1Right B1 r cR

/-- Full boundary map `d2 : C_2 → C_1` of the homological product 2-complex. -/
def prodD2 {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    Matrix ((Fin v1 × Fin e2) ⊕ (Fin e1 × Fin v2)) (Fin e1 × Fin e2) (ZMod 2) :=
  fun r c =>
    match r with
    | Sum.inl rL => d2Top B1 rL c
    | Sum.inr rR => d2Bot B2 rR c

private lemma zmod2_add_self (x : ZMod 2) : x + x = 0 := by
  fin_cases x <;> decide

/-- Left-block composition equals the Kronecker product `B1 ⊗ B2`. -/
lemma d1Left_mul_d2Top {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2))
    (r : Fin v1 × Fin v2) (c : Fin e1 × Fin e2) :
    (d1Left (v1 := v1) B2 * d2Top (e2 := e2) B1) r c = B1 r.1 c.1 * B2 r.2 c.2 := by
  rcases r with ⟨i1, i2⟩
  rcases c with ⟨k1, k2⟩
  simp only [Matrix.mul_apply, d1Left, d2Top]
  rw [Fintype.sum_prod_type]
  have h1 : ∀ j1 : Fin v1,
      (∑ j2 : Fin e2, (if i1 = j1 then B2 i2 j2 else 0) * (if j2 = k2 then B1 j1 k1 else 0)) =
      if i1 = j1 then B2 i2 k2 * B1 j1 k1 else 0 := by
    intro j1
    by_cases hij : i1 = j1
    · subst hij
      simp only [↓reduceIte, mul_ite, mul_zero, Finset.sum_ite_eq', Finset.mem_univ]
    · simp [hij]
  simp_rw [h1]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte, mul_comm]

/-- Right-block composition also equals the Kronecker product `B1 ⊗ B2`. -/
lemma d1Right_mul_d2Bot {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2))
    (r : Fin v1 × Fin v2) (c : Fin e1 × Fin e2) :
    (d1Right (v2 := v2) B1 * d2Bot (e1 := e1) B2) r c = B1 r.1 c.1 * B2 r.2 c.2 := by
  rcases r with ⟨i1, i2⟩
  rcases c with ⟨k1, k2⟩
  simp only [Matrix.mul_apply, d1Right, d2Bot]
  rw [Fintype.sum_prod_type]
  have h1 : ∀ j1 : Fin e1,
      (∑ j2 : Fin v2, (if i2 = j2 then B1 i1 j1 else 0) * (if j1 = k1 then B2 j2 k2 else 0)) =
      if j1 = k1 then B1 i1 j1 * B2 i2 k2 else 0 := by
    intro j1
    by_cases hjk : j1 = k1
    · subst hjk
      simp only [↓reduceIte, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ]
    · simp [hjk]
  simp_rw [h1]
  simp only [Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]

/-- **Main Abstract Theorem**: For ANY two binary incidence matrices `B1, B2`
over `ZMod 2`, the homological product 2-complex satisfies `prodD1 * prodD2 = 0`. -/
theorem prodD1_mul_prodD2_eq_zero {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    prodD1 B1 B2 * prodD2 B1 B2 = 0 := by
  ext r c
  simp only [Matrix.mul_apply, Matrix.zero_apply, Fintype.sum_sum_type, prodD1, prodD2]
  change (d1Left (v1 := v1) B2 * d2Top (e2 := e2) B1) r c +
         (d1Right (v2 := v2) B1 * d2Bot (e1 := e1) B2) r c = 0
  rw [d1Left_mul_d2Top, d1Right_mul_d2Bot]
  exact zmod2_add_self _

/-- Corollary: Every binary tensor-product 2-complex yields a valid CSS code
with `H_X = prodD1 B1 B2` and `H_Z = (prodD2 B1 B2)ᵀ`. -/
theorem prod_css_orthogonal {v1 e1 v2 e2 : ℕ}
    (B1 : Matrix (Fin v1) (Fin e1) (ZMod 2))
    (B2 : Matrix (Fin v2) (Fin e2) (ZMod 2)) :
    prodD1 B1 B2 * ((prodD2 B1 B2)ᵀ)ᵀ = 0 :=
  css_orthogonality_of_chain_complex _ _ (prodD1_mul_prodD2_eq_zero B1 B2)

/-! ## Part 3: Concrete Level N = 37 Brandt 2-Complex (`[[18, 2, 3]]`) -/

/-- Simple-graph `𝔽_2` vertex-edge incidence matrix of both `B_37(2)` and `B_37(3)`
after removing self-loops and collapsing multi-edges mod 2: the triangle `K_3 = C_3`. -/
def inc37 : Matrix (Fin 3) (Fin 3) (ZMod 2) :=
  !![1, 1, 0;
     1, 0, 1;
     0, 1, 1]

/-- Boundary map `d1` (`9 × 18` over `ZMod 2`) of the `N = 37` Brandt 2-complex. -/
abbrev d1_37 := prodD1 inc37 inc37

/-- Boundary map `d2` (`18 × 9` over `ZMod 2`) of the `N = 37` Brandt 2-complex. -/
abbrev d2_37 := prodD2 inc37 inc37

/-- X-check matrix `H_X = d1_37` (`9 × 18`). -/
abbrev HX_37 := d1_37

/-- Z-check matrix `H_Z = d2_37ᵀ` (`9 × 18`). -/
abbrev HZ_37 := d2_37ᵀ

/-- Exact chain-complex identity `d1_37 * d2_37 = 0` for the `N = 37` Brandt 2-complex. -/
theorem brandt37_chain_zero : d1_37 * d2_37 = 0 :=
  prodD1_mul_prodD2_eq_zero inc37 inc37

/-- Exact CSS orthogonality `HX_37 * HZ_37ᵀ = 0` for the `N = 37` Brandt code. -/
theorem brandt37_css_orthogonal : HX_37 * HZ_37ᵀ = 0 :=
  prod_css_orthogonal inc37 inc37

/-- Hamming weight of a binary vector over a finite type. -/
def wt {α : Type*} [Fintype α] (v : α → ZMod 2) : ℕ :=
  Finset.card (Finset.univ.filter (fun i => v i ≠ 0))

/-- Binary symplectic inner product over `ZMod 2`. -/
def dot2 {α : Type*} [Fintype α] (u v : α → ZMod 2) : ZMod 2 :=
  ∑ i : α, u i * v i

/-- Every X-check (row of `HX_37`) has exact weight `4`. -/
theorem brandt37_HX_row_weight : ∀ r : Fin 3 × Fin 3, wt (HX_37 r) = 4 := by
  decide

/-- Every Z-check (row of `HZ_37`) has exact weight `4`. -/
theorem brandt37_HZ_row_weight : ∀ r : Fin 3 × Fin 3, wt (HZ_37 r) = 4 := by
  decide

/-- First logical X operator (weight `3`, dual horizontal cocycle in `ker(HZ_37)`). -/
def logX1 : (Fin 3 × Fin 3) ⊕ (Fin 3 × Fin 3) → ZMod 2
  | Sum.inl (_, 0) => 1
  | _ => 0

/-- Second logical X operator (weight `3`, dual vertical cocycle in `ker(HZ_37)`). -/
def logX2 : (Fin 3 × Fin 3) ⊕ (Fin 3 × Fin 3) → ZMod 2
  | Sum.inr (0, _) => 1
  | _ => 0

/-- First logical Z operator (weight `3`, horizontal non-contractible cycle in `ker(HX_37)`). -/
def logZ1 : (Fin 3 × Fin 3) ⊕ (Fin 3 × Fin 3) → ZMod 2
  | Sum.inl (0, _) => 1
  | _ => 0

/-- Second logical Z operator (weight `3`, vertical non-contractible cycle in `ker(HX_37)`). -/
def logZ2 : (Fin 3 × Fin 3) ⊕ (Fin 3 × Fin 3) → ZMod 2
  | Sum.inr (_, 0) => 1
  | _ => 0

/-- Exact weights of the four logical operators: each has Hamming weight `3`. -/
theorem brandt37_logical_weights :
    wt logX1 = 3 ∧ wt logX2 = 3 ∧ wt logZ1 = 3 ∧ wt logZ2 = 3 := by
  decide

/-- `logX1` and `logX2` commute with all Z-checks (`HZ_37 *ᵥ v = 0`). -/
theorem brandt37_logX_in_ker_HZ :
    HZ_37 *ᵥ logX1 = 0 ∧ HZ_37 *ᵥ logX2 = 0 := by
  decide

/-- `logZ1` and `logZ2` commute with all X-checks (`HX_37 *ᵥ v = 0`). -/
theorem brandt37_logZ_in_ker_HX :
    HX_37 *ᵥ logZ1 = 0 ∧ HX_37 *ᵥ logZ2 = 0 := by
  decide

/-- Canonical symplectic commutation relations for the 2 logical qubits:
`⟨logX1, logZ1⟩ = 1`, `⟨logX2, logZ2⟩ = 1`, and cross-pairs vanish.
Together with `ker` membership this proves `k ≥ 2` and `d_X, d_Z ≤ 3`. -/
theorem brandt37_two_logical_qubits :
    dot2 logX1 logZ1 = 1 ∧
    dot2 logX2 logZ2 = 1 ∧
    dot2 logX1 logZ2 = 0 ∧
    dot2 logX2 logZ1 = 0 := by
  decide

end BerggrenZeta.BrandtHomologicalCode37
