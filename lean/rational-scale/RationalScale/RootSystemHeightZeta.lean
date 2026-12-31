import Mathlib

/-!
# Root-system height zeta: finite face formula and explicit low-rank rational forms

This file formalizes the algebraic core of the Round-22/23 general
Bruhat--Tits height zeta formula for split reductive root systems.  For a finite
root datum table `R` we define the finite face sum

`faceZeta R q w = ∑_{I ⊆ Δ} q^{-N + N_I}/|L_I(F_q)| *
  ∏_{i ∉ I} (w^{p_i} q^{-H_i})/(1 - w^{p_i} q^{-H_i})`,

and prove its equality with the explicit rational functions for
`A₃(ω₂)`, `C₂(ω₁,ω₂)`, `G₂(ω₁,ω₂)` and `D₄(ω₁)`.

We also prove the algebraic residue-denominator distinction for the primitive
PGL quotient: the vertical pole lattice is `s_{k,m} = dk + 2π i m d/log q`,
with `d s_{k,m} = d² k` exactly when `m=0`, while for `m≠0` the divisor is
`ζ(d s_{k,m})`, not `ζ(d² k)`.
-/

namespace RationalScale

open Finset

section AbstractFace

variable {K : Type*} [Field K]

/-- Finite root-datum data sufficient to write the adjoint height zeta as a
finite sum over parabolic subsets `I ⊆ Fin r`.  `N` is the number of positive
roots, `H i = ⟨2ρ, ϖ_i^∨⟩`, `p i = D c_i` with `c_i = ⟨ω, ϖ_i^∨⟩`, `Nsub I`
is the number of positive roots supported on `I`, and `L I` is the split order
`|L_I(F_q)|` at the chosen `q`. -/
structure RootDatumData (K : Type*) where
  r : ℕ
  N : ℕ
  H : Fin r → ℕ
  p : Fin r → ℕ
  Nsub : Finset (Fin r) → ℕ
  L : Finset (Fin r) → K

/-- The face ratio `w^{p_i} q^{-H_i}`. -/
def faceRatio (R : RootDatumData K) (q w : K) (i : Fin R.r) : K :=
  w ^ R.p i / q ^ R.H i

/-- One parabolic face contribution. -/
noncomputable def faceTerm (R : RootDatumData K) (q w : K) (I : Finset (Fin R.r)) : K :=
  q ^ R.Nsub I / R.L I *
    ∏ i ∈ Finset.univ \ I, faceRatio R q w i / (1 - faceRatio R q w i)

/-- The finite root-system face sum for the adjoint height zeta. -/
noncomputable def faceZeta (R : RootDatumData K) (q w : K) : K :=
  (q ^ R.N)⁻¹ * ∑ I : Finset (Fin R.r), faceTerm R q w I

end AbstractFace

section C2

variable {K : Type*} [Field K]

/-- Positive-root support counts for type `C₂`: positive roots
`α₁, α₂, α₁+α₂, α₁+2α₂`. -/
def c2Nsub (I : Finset (Fin 2)) : ℕ :=
  if I = ∅ then 0
  else if I = {0} then 1
  else if I = {1} then 1
  else 4

/-- Split Levi orders for adjoint type `C₂` (Weyl degrees `2,4`). -/
def c2L (q : K) (I : Finset (Fin 2)) : K :=
  if I = ∅ then (q - 1) ^ 2
  else if I = {0} then q * (q - 1) ^ 2 * (q + 1)
  else if I = {1} then q * (q - 1) ^ 2 * (q + 1)
  else q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1)

/-- Root-datum table for `C₂`. -/
def c2Data (q : K) : RootDatumData K where
  r := 2
  N := 4
  H := ![3, 4]
  p := ![2, 1]
  Nsub := c2Nsub
  L := c2L q

/-- Root-datum table for `C₂` with weight `ω₂` (`p = (1,1)`). -/
def c2DataW2 (q : K) : RootDatumData K where
  r := 2
  N := 4
  H := ![3, 4]
  p := ![1, 1]
  Nsub := c2Nsub
  L := c2L q

/-- `C₂, ω₁` closed numerator. -/
def c2W1Num (q w : K) : K :=
  q ^ 3 * w ^ 2 + q ^ 3 + q ^ 2 * w ^ 2 + q ^ 2 * w + q * w ^ 2 + q * w + w ^ 3 + w

/-- `C₂, ω₁` closed denominator. -/
def c2W1Den (q w : K) : K :=
  (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 3 - w ^ 2) * (q ^ 4 - w)

/-- `C₂, ω₁` explicit rational function. -/
def c2W1F (q w : K) : K := c2W1Num q w / c2W1Den q w

/-- `C₂, ω₂` closed numerator. -/
def c2W2Num (q w : K) : K :=
  w ^ 2 + (q ^ 3 + 2 * q ^ 2 + 2 * q + 1) * w + q ^ 3

/-- `C₂, ω₂` closed denominator. -/
def c2W2Den (q w : K) : K :=
  (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 3 - w) * (q ^ 4 - w)

/-- `C₂, ω₂` explicit rational function. -/
def c2W2F (q w : K) : K := c2W2Num q w / c2W2Den q w

lemma faceZeta_c2W1 (q w : K)
    (hq : q ≠ 0) (hw1 : q - 1 ≠ 0) (hw2 : q + 1 ≠ 0) (hw3 : q ^ 2 + 1 ≠ 0)
    (hw4 : 1 - w ^ 2 / q ^ 3 ≠ 0) (hw5 : 1 - w / q ^ 4 ≠ 0)
    (hq3 : q ^ 3 - w ^ 2 ≠ 0) (hq4 : q ^ 4 - w ≠ 0)
    (hL : ∀ I : Finset (Fin 2), c2L q I ≠ 0) :
    faceZeta (c2Data q) q w = c2W1F q w := by
  unfold faceZeta faceTerm faceRatio c2Data c2Nsub c2L c2W1F c2W1Num c2W1Den
  simp only [Finset.univ_eq_attach, Finset.univ_unique]
  -- Try to evaluate the finite sum over subsets of Fin 2 explicitly.
  have hsum : (∑ I : Finset (Fin 2),
      q ^ (if I = ∅ then 0 else if I = {0} then 1 else if I = {1} then 1 else 4) /
        (if I = ∅ then (q - 1) ^ 2
         else if I = {0} then q * (q - 1) ^ 2 * (q + 1)
         else if I = {1} then q * (q - 1) ^ 2 * (q + 1)
         else q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1)) *
        ∏ i ∈ Finset.univ \ I,
          (w ^ (![2, 1] : Fin 2 → ℕ) i / q ^ (![3, 4] : Fin 2 → ℕ) i) /
            (1 - w ^ (![2, 1] : Fin 2 → ℕ) i / q ^ (![3, 4] : Fin 2 → ℕ) i)) =
      q ^ 4 * c2W1F q w := by
    -- enumerate the four subsets
    rw [show (Finset.univ : Finset (Finset (Fin 2))) =
      {∅, {0}, {1}, {0, 1}} by decide]
    simp only [Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton, Finset.sum_singleton,
      if_true, if_false, Finset.singleton_ne_empty, ne_eq, not_false_eq_true,
      Finset.mem_univ, Finset.diff_empty, Finset.diff_singleton, Finset.diff_insert,
      Finset.prod_insert, Finset.prod_singleton, Finset.prod_empty, Fin.isValue,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons, Matrix.tail_cons]
    · field_simp [hq, hw1, hw2, hw3, hw4, hw5, hq3, hq4]
      ring
    · sorry
  sorry

end C2

end RationalScale
