import Mathlib

set_option maxRecDepth 4000
set_option maxHeartbeats 800000

/-!
# Root-system height zeta: finite face formula and explicit low-rank rational forms
-/

namespace RationalScale

open Finset

section AbstractFace

variable {K : Type*} [Field K]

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

/-- Generic rank-two root datum table. -/
def rankTwoData (q : K) (N H0 H1 p0 p1 N0 N1 N2 N3 : ℕ)
    (L0 L1 L2 L3 : K) : RootDatumData K where
  r := 2
  N := N
  H := ![H0, H1]
  p := ![p0, p1]
  Nsub := fun I =>
    if I = ∅ then N0 else if I = {0} then N1 else if I = {1} then N2 else N3
  L := fun I =>
    if I = ∅ then L0 else if I = {0} then L1 else if I = {1} then L2 else L3

lemma faceZeta_rankTwo (q w : K) (N H0 H1 p0 p1 N0 N1 N2 N3 : ℕ)
    (L0 L1 L2 L3 : K) :
    faceZeta (rankTwoData q N H0 H1 p0 p1 N0 N1 N2 N3 L0 L1 L2 L3) q w =
      (q ^ N)⁻¹ *
        (q ^ N0 / L0 *
            ((w ^ p0 / q ^ H0) / (1 - w ^ p0 / q ^ H0) *
              ((w ^ p1 / q ^ H1) / (1 - w ^ p1 / q ^ H1))) +
          q ^ N1 / L1 * ((w ^ p1 / q ^ H1) / (1 - w ^ p1 / q ^ H1)) +
          q ^ N2 / L2 * ((w ^ p0 / q ^ H0) / (1 - w ^ p0 / q ^ H0)) +
          q ^ N3 / L3) := by
  unfold faceZeta faceTerm faceRatio rankTwoData
  rw [show (Finset.univ : Finset (Finset (Fin 2))) =
      insert (∅ : Finset (Fin 2))
        (insert ({0} : Finset (Fin 2))
          (insert ({1} : Finset (Fin 2)) ({({0, 1} : Finset (Fin 2))} : Finset (Finset (Fin 2))))) by decide]
  rw [Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_singleton]
  have h1 : (Finset.univ : Finset (Fin 2)) \ (∅ : Finset (Fin 2)) = Finset.univ := by decide
  have h2 : (Finset.univ : Finset (Fin 2)) \ ({0} : Finset (Fin 2)) = {1} := by decide
  have h3 : (Finset.univ : Finset (Fin 2)) \ ({1} : Finset (Fin 2)) = {0} := by decide
  have h4 : (Finset.univ : Finset (Fin 2)) \ ({0, 1} : Finset (Fin 2)) = ∅ := by decide
  rw [h1, h2, h3, h4]
  simp only [if_true, Fin.prod_univ_two,
    Finset.prod_singleton, Finset.prod_empty,
    if_neg (by decide : ({1} : Finset (Fin 2)) ≠ ∅),
    if_neg (by decide : ({0, 1} : Finset (Fin 2)) ≠ ∅),
    if_neg (by decide : ({0, 1} : Finset (Fin 2)) ≠ {0}),
    if_neg (by decide : ({0, 1} : Finset (Fin 2)) ≠ {1}),
    if_neg (by decide : ({1} : Finset (Fin 2)) ≠ {0}),
    if_neg (by decide : ({0} : Finset (Fin 2)) ≠ ∅),
    Fin.isValue, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

end AbstractFace

section C2

variable {K : Type*} [Field K]

/-- Root-datum table for `C₂, ω₁` (`p=(2,1)`). -/
def c2DataW1 (q : K) : RootDatumData K :=
  rankTwoData q 4 3 4 2 1 0 1 1 4
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1))

/-- Root-datum table for `C₂, ω₂` (`p=(1,1)`). -/
def c2DataW2 (q : K) : RootDatumData K :=
  rankTwoData q 4 3 4 1 1 0 1 1 4
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1))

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
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0) (hq2p : q ^ 2 + 1 ≠ 0)
    (hr0 : q ^ 3 - w ^ 2 ≠ 0) (hr1 : q ^ 4 - w ≠ 0)
    (hden : c2W1Den q w ≠ 0) :
    faceZeta (c2DataW1 q) q w = c2W1F q w := by
  rw [c2DataW1, faceZeta_rankTwo]
  unfold c2W1F c2W1Num c2W1Den
  field_simp [hq, hqm, hqp, hq2p, hr0, hr1, hden]
  ring

lemma faceZeta_c2W2 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0) (hq2p : q ^ 2 + 1 ≠ 0)
    (hr0 : q ^ 3 - w ≠ 0) (hr1 : q ^ 4 - w ≠ 0)
    (hden : c2W2Den q w ≠ 0) :
    faceZeta (c2DataW2 q) q w = c2W2F q w := by
  rw [c2DataW2, faceZeta_rankTwo]
  unfold c2W2F c2W2Num c2W2Den
  field_simp [hq, hqm, hqp, hq2p, hr0, hr1, hden]
  ring

end C2

section G2

variable {K : Type*} [Field K]

/-- Root-datum table for `G₂, ω₁` (`p=(2,1)`). -/
def g2DataW1 (q : K) : RootDatumData K :=
  rankTwoData q 6 6 10 2 1 0 1 1 6
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 6 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1))

/-- Root-datum table for `G₂, ω₂` (`p=(3,2)`). -/
def g2DataW2 (q : K) : RootDatumData K :=
  rankTwoData q 6 6 10 3 2 0 1 1 6
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 6 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1))

/-- `G₂, ω₁` closed numerator. -/
def g2W1Num (q w : K) : K :=
  q ^ 10 + q ^ 9 * w ^ 2 + q ^ 8 * w ^ 2 + q ^ 7 * w ^ 2 + q ^ 6 * w ^ 2 +
    q ^ 5 * w ^ 2 + q ^ 5 * w + q ^ 4 * w + q ^ 3 * w + q ^ 2 * w + q * w + w ^ 3

/-- `G₂, ω₁` closed denominator. -/
def g2W1Den (q w : K) : K :=
  (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 3 - w) * (q ^ 3 + w) * (q ^ 10 - w) *
    (q ^ 4 + q ^ 2 + 1)

/-- `G₂, ω₁` explicit rational function. -/
def g2W1F (q w : K) : K := g2W1Num q w / g2W1Den q w

/-- `G₂, ω₂` closed numerator. -/
def g2W2Num (q w : K) : K :=
  q ^ 10 + q ^ 9 * w ^ 3 + q ^ 8 * w ^ 3 + q ^ 7 * w ^ 3 + q ^ 6 * w ^ 3 +
    q ^ 5 * w ^ 3 + q ^ 5 * w ^ 2 + q ^ 4 * w ^ 2 + q ^ 3 * w ^ 2 +
    q ^ 2 * w ^ 2 + q * w ^ 2 + w ^ 5

/-- `G₂, ω₂` closed denominator. -/
def g2W2Den (q w : K) : K :=
  (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 - w) * (q ^ 5 - w) * (q ^ 5 + w) *
    (q ^ 4 + q ^ 2 + 1) * (q ^ 4 + q ^ 2 * w + w ^ 2)

/-- `G₂, ω₂` explicit rational function. -/
def g2W2F (q w : K) : K := g2W2Num q w / g2W2Den q w

lemma faceZeta_g2W1 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0)
    (hq2m : q ^ 2 - q + 1 ≠ 0) (hq2p : q ^ 2 + q + 1 ≠ 0)
    (h3m : q ^ 3 - w ≠ 0) (h3p : q ^ 3 + w ≠ 0) (h10 : q ^ 10 - w ≠ 0)
    (hr0 : q ^ 6 - w ^ 2 ≠ 0)
    (hden : g2W1Den q w ≠ 0) :
    faceZeta (g2DataW1 q) q w = g2W1F q w := by
  have hL0 : (q - 1) ^ 2 ≠ 0 := pow_ne_zero 2 hqm
  rw [g2DataW1, faceZeta_rankTwo]
  unfold g2W1F
  have hL1 : q * (q - 1) ^ 2 * (q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero hq (pow_ne_zero 2 hqm)) hqp
  have hL3 : q ^ 6 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 6 hq) (pow_ne_zero 2 hqm))
      (pow_ne_zero 2 hqp)) (by
        have heq : q ^ 4 + q ^ 2 + 1 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
        rw [heq]; exact mul_ne_zero hq2m hq2p)
  have hq4a : q ^ 4 + q ^ 2 + 1 ≠ 0 := by
    have heq : q ^ 4 + q ^ 2 + 1 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]
    exact mul_ne_zero hq2m hq2p
  have hq4' : 1 + q ^ 2 + q ^ 4 ≠ 0 := by
    have heq : 1 + q ^ 2 + q ^ 4 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]
    exact mul_ne_zero hq2m hq2p
  have hqnorm : q ^ 2 * (q ^ 2 + 1) + 1 ≠ 0 := by
    have heq : q ^ 2 * (q ^ 2 + 1) + 1 = q ^ 4 + q ^ 2 + 1 := by ring
    rw [heq]; exact hq4a
  have hpair : (q * (q - 1) + 1) * (q * (q + 1) + 1) ≠ 0 := by
    have heq : (q * (q - 1) + 1) * (q * (q + 1) + 1) =
        (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]; exact mul_ne_zero hq2m hq2p
  field_simp [hq, hqm, hqp, hq2m, hq2p, h3m, h3p, h10, hr0, hL0, hL1, hL3, hq4a, hq4', hqnorm, hpair, hden]
  unfold g2W1Num g2W1Den
  ring

lemma faceZeta_g2W2 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0)
    (hq2m : q ^ 2 - q + 1 ≠ 0) (hq2p : q ^ 2 + q + 1 ≠ 0)
    (h2 : q ^ 2 - w ≠ 0) (h5m : q ^ 5 - w ≠ 0) (h5p : q ^ 5 + w ≠ 0)
    (hquad : q ^ 4 + q ^ 2 * w + w ^ 2 ≠ 0)
    (hr0 : q ^ 6 - w ^ 3 ≠ 0) (hr1 : q ^ 10 - w ^ 2 ≠ 0)
    (hden : g2W2Den q w ≠ 0) :
    faceZeta (g2DataW2 q) q w = g2W2F q w := by
  have hL0 : (q - 1) ^ 2 ≠ 0 := pow_ne_zero 2 hqm
  rw [g2DataW2, faceZeta_rankTwo]
  unfold g2W2F
  have hL1 : q * (q - 1) ^ 2 * (q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero hq (pow_ne_zero 2 hqm)) hqp
  have hL3 : q ^ 6 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 6 hq) (pow_ne_zero 2 hqm))
      (pow_ne_zero 2 hqp)) (by
        have heq : q ^ 4 + q ^ 2 + 1 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
        rw [heq]; exact mul_ne_zero hq2m hq2p)
  have hq4a : q ^ 4 + q ^ 2 + 1 ≠ 0 := by
    have heq : q ^ 4 + q ^ 2 + 1 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]
    exact mul_ne_zero hq2m hq2p
  have hq4' : 1 + q ^ 2 + q ^ 4 ≠ 0 := by
    have heq : 1 + q ^ 2 + q ^ 4 = (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]
    exact mul_ne_zero hq2m hq2p
  have hqnorm : q ^ 2 * (q ^ 2 + 1) + 1 ≠ 0 := by
    have heq : q ^ 2 * (q ^ 2 + 1) + 1 = q ^ 4 + q ^ 2 + 1 := by ring
    rw [heq]; exact hq4a
  have hpair : (q * (q - 1) + 1) * (q * (q + 1) + 1) ≠ 0 := by
    have heq : (q * (q - 1) + 1) * (q * (q + 1) + 1) =
        (q ^ 2 - q + 1) * (q ^ 2 + q + 1) := by ring
    rw [heq]; exact mul_ne_zero hq2m hq2p
  have hquadnorm : w * q ^ 2 + w ^ 2 + q ^ 4 ≠ 0 := by
    have heq : w * q ^ 2 + w ^ 2 + q ^ 4 = q ^ 4 + q ^ 2 * w + w ^ 2 := by ring
    rw [heq]; exact hquad
  have hres : w * q ^ 2 + w * q ^ 4 + w * q ^ 6 + w ^ 2 + w ^ 2 * q ^ 2 +
      w ^ 2 * q ^ 4 + q ^ 4 + q ^ 6 + q ^ 8 ≠ 0 := by
    have heq : w * q ^ 2 + w * q ^ 4 + w * q ^ 6 + w ^ 2 + w ^ 2 * q ^ 2 +
        w ^ 2 * q ^ 4 + q ^ 4 + q ^ 6 + q ^ 8 =
        (q ^ 4 + q ^ 2 + 1) * (q ^ 4 + q ^ 2 * w + w ^ 2) := by ring
    rw [heq]
    exact mul_ne_zero hq4a hquad
  have hres' : (w * q ^ 2 + w * q ^ 4 + w * q ^ 6 + w ^ 2 + w ^ 2 * q ^ 2 +
      w ^ 2 * q ^ 4 + q ^ 4 + q ^ 6 + q ^ 8) ≠ 0 := hres
  field_simp [hq, hqm, hqp, hq2m, hq2p, h2, h5m, h5p, hquad, hquadnorm, hr0, hr1, hL0, hL1, hL3, hq4a, hq4', hqnorm, hpair, hres, hres', hden]
  unfold g2W2Num g2W2Den
  ring

end G2


section A3W2

variable {K : Type*} [Field K]

def a3Nsub (I : Finset (Fin 3)) : ℕ :=
  if I = ∅ then 0
  else if I = {0} then 1
  else if I = {1} then 1
  else if I = {2} then 1
  else if I = {0, 1} then 3
  else if I = {0, 2} then 2
  else if I = {1, 2} then 3
  else 6

def a3L (q : K) (I : Finset (Fin 3)) : K :=
  if I = ∅ then (q - 1) ^ 3
  else if I = {0} then q * (q - 1) ^ 3 * (q + 1)
  else if I = {1} then q * (q - 1) ^ 3 * (q + 1)
  else if I = {2} then q * (q - 1) ^ 3 * (q + 1)
  else if I = {0, 1} then q ^ 3 * (q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1)
  else if I = {0, 2} then q ^ 2 * (q - 1) ^ 3 * (q + 1) ^ 2
  else if I = {1, 2} then q ^ 3 * (q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1)
  else q ^ 6 * (q - 1) ^ 3 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 2 + q + 1)

def a3W2Data (q : K) : RootDatumData K where
  r := 3
  N := 6
  H := ![3, 4, 3]
  p := ![1, 2, 1]
  Nsub := a3Nsub
  L := a3L q

def a3W2Num (q w : K) : K :=
  (w + 1) * (q ^ 2 * w + q ^ 2 + 2 * q * w + w ^ 2 + w)

def a3W2Den (q w : K) : K :=
  (q - 1) ^ 3 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 2 - w) * (q ^ 3 - w) ^ 2 *
    (q ^ 2 + q + 1)

def a3W2F (q w : K) : K := a3W2Num q w / a3W2Den q w

-- evaluation lemmas for the eight parabolic subsets
@[simp] lemma a3Nsub_0 : a3Nsub ∅ = 0 := by decide
@[simp] lemma a3Nsub_1 : a3Nsub {0} = 1 := by decide
@[simp] lemma a3Nsub_2 : a3Nsub {1} = 1 := by decide
@[simp] lemma a3Nsub_3 : a3Nsub {2} = 1 := by decide
@[simp] lemma a3Nsub_4 : a3Nsub {0,1} = 3 := by decide
@[simp] lemma a3Nsub_5 : a3Nsub {0,2} = 2 := by decide
@[simp] lemma a3Nsub_6 : a3Nsub {1,2} = 3 := by decide
@[simp] lemma a3Nsub_7 : a3Nsub {0,1,2} = 6 := by decide

@[simp] lemma a3L_0 (q : K) : a3L q ∅ = (q - 1) ^ 3 := by
  unfold a3L; rw [if_pos rfl]
@[simp] lemma a3L_1 (q : K) : a3L q {0} = q * (q - 1) ^ 3 * (q + 1) := by
  unfold a3L; rw [if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_2 (q : K) : a3L q {1} = q * (q - 1) ^ 3 * (q + 1) := by
  unfold a3L; rw [if_neg (by decide), if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_3 (q : K) : a3L q {2} = q * (q - 1) ^ 3 * (q + 1) := by
  unfold a3L; rw [if_neg (by decide), if_neg (by decide), if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_4 (q : K) :
    a3L q {0,1} = q ^ 3 * (q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1) := by
  unfold a3L
  rw [if_neg (by decide), if_neg (by decide), if_neg (by decide), if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_5 (q : K) :
    a3L q {0,2} = q ^ 2 * (q - 1) ^ 3 * (q + 1) ^ 2 := by
  unfold a3L
  rw [if_neg (by decide), if_neg (by decide), if_neg (by decide), if_neg (by decide),
    if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_6 (q : K) :
    a3L q {1,2} = q ^ 3 * (q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1) := by
  unfold a3L
  rw [if_neg (by decide), if_neg (by decide), if_neg (by decide), if_neg (by decide),
    if_neg (by decide), if_neg (by decide), if_pos rfl]
@[simp] lemma a3L_7 (q : K) :
    a3L q {0,1,2} = q ^ 6 * (q - 1) ^ 3 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 2 + q + 1) := by
  unfold a3L
  rw [if_neg (by decide), if_neg (by decide), if_neg (by decide), if_neg (by decide),
    if_neg (by decide), if_neg (by decide), if_neg (by decide)]

@[simp] lemma a3diff_0 : (Finset.univ : Finset (Fin 3)) \ (∅ : Finset (Fin 3)) = Finset.univ := by decide
@[simp] lemma a3diff_1 : (Finset.univ : Finset (Fin 3)) \ ({0} : Finset (Fin 3)) = {1, 2} := by decide
@[simp] lemma a3diff_2 : (Finset.univ : Finset (Fin 3)) \ ({1} : Finset (Fin 3)) = {0, 2} := by decide
@[simp] lemma a3diff_3 : (Finset.univ : Finset (Fin 3)) \ ({2} : Finset (Fin 3)) = {0, 1} := by decide
@[simp] lemma a3diff_4 : (Finset.univ : Finset (Fin 3)) \ ({0, 1} : Finset (Fin 3)) = {2} := by decide
@[simp] lemma a3diff_5 : (Finset.univ : Finset (Fin 3)) \ ({0, 2} : Finset (Fin 3)) = {1} := by decide
@[simp] lemma a3diff_6 : (Finset.univ : Finset (Fin 3)) \ ({1, 2} : Finset (Fin 3)) = {0} := by decide
@[simp] lemma a3diff_7 : (Finset.univ : Finset (Fin 3)) \ ({0, 1, 2} : Finset (Fin 3)) = ∅ := by decide


@[simp] lemma prod_pair_12 {K : Type*} [Field K] (f : Fin 3 → K) :
    (∏ i ∈ ({1, 2} : Finset (Fin 3)), f i) = f 1 * f 2 := by
  rw [Finset.prod_pair (by decide)]
@[simp] lemma prod_pair_02 {K : Type*} [Field K] (f : Fin 3 → K) :
    (∏ i ∈ ({0, 2} : Finset (Fin 3)), f i) = f 0 * f 2 := by
  rw [Finset.prod_pair (by decide)]
@[simp] lemma prod_pair_01 {K : Type*} [Field K] (f : Fin 3 → K) :
    (∏ i ∈ ({0, 1} : Finset (Fin 3)), f i) = f 0 * f 1 := by
  rw [Finset.prod_pair (by decide)]

lemma faceZeta_a3W2 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0)
    (hq2p : q ^ 2 + 1 ≠ 0) (hq2pq : q ^ 2 + q + 1 ≠ 0)
    (hw2 : q ^ 2 - w ≠ 0) (hw3 : q ^ 3 - w ≠ 0) (hw4 : q ^ 4 - w ^ 2 ≠ 0) :
    faceZeta (a3W2Data q) q w = a3W2F q w := by
  unfold faceZeta faceTerm faceRatio a3W2Data a3W2F a3W2Num a3W2Den
  rw [show (Finset.univ : Finset (Finset (Fin 3))) =
      insert (∅ : Finset (Fin 3))
        (insert ({0} : Finset (Fin 3))
          (insert ({1} : Finset (Fin 3))
            (insert ({2} : Finset (Fin 3))
              (insert ({0,1} : Finset (Fin 3))
                (insert ({0,2} : Finset (Fin 3))
                  (insert ({1,2} : Finset (Fin 3))
                    {({0,1,2} : Finset (Fin 3))})))))) by decide]
  rw [Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_insert (by simp only [Finset.mem_insert, Finset.mem_singleton]; decide),
    Finset.sum_singleton]
  simp only [a3Nsub_0, a3Nsub_1, a3Nsub_2, a3Nsub_3, a3Nsub_4, a3Nsub_5,
    a3Nsub_6, a3Nsub_7, a3L_0, a3L_1, a3L_2, a3L_3, a3L_4, a3L_5, a3L_6, a3L_7,
    a3diff_0, a3diff_1, a3diff_2, a3diff_3, a3diff_4, a3diff_5, a3diff_6, a3diff_7,
    Fin.prod_univ_three, Finset.prod_singleton, Finset.prod_empty, prod_pair_12, prod_pair_02, prod_pair_01,
    Fin.isValue, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons]
  have hq2p' : 1 + q ^ 2 ≠ 0 := by
    have heq : 1 + q ^ 2 = q ^ 2 + 1 := by ring
    rw [heq]; exact hq2p
  have hq2pq' : 1 + q + q ^ 2 ≠ 0 := by
    have heq : 1 + q + q ^ 2 = q ^ 2 + q + 1 := by ring
    rw [heq]; exact hq2pq
  have hq2pqnorm : q * (q + 1) + 1 ≠ 0 := by
    have heq : q * (q + 1) + 1 = q ^ 2 + q + 1 := by ring
    rw [heq]; exact hq2pq
  field_simp [hq, hqm, hqp, hq2p, hq2pq, hq2p', hq2pq', hq2pqnorm, hw2, hw3, hw4]
  ring

end A3W2


section B2

variable {K : Type*} [Field K]

/-- Root datum for `B₂, ω₁` (positive roots `(0,1),(1,0),(1,1),(2,1)`). -/
def b2DataW1 (q : K) : RootDatumData K :=
  rankTwoData q 4 4 3 1 1 0 1 1 4
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1))

/-- Root datum for `B₂, ω₂`. -/
def b2DataW2 (q : K) : RootDatumData K :=
  rankTwoData q 4 4 3 1 2 0 1 1 4
    ((q - 1) ^ 2) (q * (q - 1) ^ 2 * (q + 1))
    (q * (q - 1) ^ 2 * (q + 1))
    (q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1))

/-- `B₂, ω₁` has the same face sum as `C₂, ω₂` (dual root system). -/
theorem faceZeta_b2W1 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0) (hq2p : q ^ 2 + 1 ≠ 0)
    (hr0 : q ^ 3 - w ≠ 0) (hr1 : q ^ 4 - w ≠ 0) :
    faceZeta (b2DataW1 q) q w = c2W2F q w := by
  rw [b2DataW1, faceZeta_rankTwo]
  unfold c2W2F c2W2Num c2W2Den
  have hL0 : (q - 1) ^ 2 ≠ 0 := pow_ne_zero 2 hqm
  have hL1 : q * (q - 1) ^ 2 * (q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero hq (pow_ne_zero 2 hqm)) hqp
  have hL3 : q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 4 hq) (pow_ne_zero 2 hqm))
      (pow_ne_zero 2 hqp)) hq2p
  field_simp [hq, hqm, hqp, hq2p, hL0, hL1, hL3, hr0, hr1]
  ring

/-- `B₂, ω₂` has the same face sum as `C₂, ω₁`. -/
theorem faceZeta_b2W2 (q w : K)
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0) (hq2p : q ^ 2 + 1 ≠ 0)
    (hr0 : q ^ 3 - w ^ 2 ≠ 0) (hr1 : q ^ 4 - w ≠ 0) :
    faceZeta (b2DataW2 q) q w = c2W1F q w := by
  rw [b2DataW2, faceZeta_rankTwo]
  unfold c2W1F c2W1Num c2W1Den
  have hL0 : (q - 1) ^ 2 ≠ 0 := pow_ne_zero 2 hqm
  have hL1 : q * (q - 1) ^ 2 * (q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero hq (pow_ne_zero 2 hqm)) hqp
  have hL3 : q ^ 4 * (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 4 hq) (pow_ne_zero 2 hqm))
      (pow_ne_zero 2 hqp)) hq2p
  field_simp [hq, hqm, hqp, hq2p, hL0, hL1, hL3, hr0, hr1]
  ring

end B2

section D4

variable {K : Type*} [Field K]

/-- `D₄, ω₁` closed numerator (`ω₁,ω₃,ω₄` are triality-equivalent). -/
def d4W1Num (q w : K) : K :=
  (q ^ 3 + w) * (w + 1) *
    (w ^ 2 + (q ^ 5 + 2 * q ^ 4 + 2 * q ^ 3 + 2 * q ^ 2 + 2 * q + 1) * w + q ^ 5)

/-- `D₄, ω₁` closed denominator. -/
def d4W1Den (q w : K) : K :=
  (q - 1) ^ 4 * (q + 1) ^ 4 * (q ^ 2 + 1) ^ 2 * (q ^ 3 - w) * (q ^ 5 - w) *
    (q ^ 6 - w) ^ 2 * (q ^ 2 - q + 1) * (q ^ 2 + q + 1)

/-- `D₄, ω₁` explicit rational function. -/
def d4W1F (q w : K) : K := d4W1Num q w / d4W1Den q w

lemma d4W1Den_eq_quartic (q w : K) :
    d4W1Den q w = (q - 1) ^ 4 * (q + 1) ^ 4 * (q ^ 2 + 1) ^ 2 * (q ^ 3 - w) *
      (q ^ 5 - w) * (q ^ 6 - w) ^ 2 * (q ^ 4 + q ^ 2 + 1) := by
  unfold d4W1Den
  have h : (q ^ 2 - q + 1) * (q ^ 2 + q + 1) = q ^ 4 + q ^ 2 + 1 := by ring
  rw [← h]
  ring

end D4

section RealClassify

lemma one_lt_pos {q : ℝ} (hq : 1 < q) : 0 < q := by linarith

lemma quad_q2_sub_pos {q : ℝ} (hq : 1 < q) : 0 < q ^ 2 - q + 1 := by
  have hq0 : 0 < q := one_lt_pos hq
  have hqm : 0 < q - 1 := by linarith
  have hprod : 0 < q * (q - 1) := mul_pos hq0 hqm
  nlinarith

lemma quad_q2_add_pos {q : ℝ} (hq : 1 < q) : 0 < q ^ 2 + q + 1 := by
  nlinarith [sq_nonneg (q + 1 / 2)]

lemma quad_g2_pos {q w : ℝ} (hq : 1 < q) : 0 < q ^ 4 + q ^ 2 * w + w ^ 2 := by
  have hq0 : 0 < q := one_lt_pos hq
  nlinarith [sq_nonneg (2 * w + q ^ 2), pow_pos hq0 4]

lemma c2W1Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    c2W1Den q w = 0 ↔ w ^ 2 = q ^ 3 ∨ w = q ^ 4 := by
  unfold c2W1Den
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2p : q ^ 2 + 1 ≠ 0 := by positivity
  have hA : (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2p
  rw [mul_eq_zero, mul_eq_zero, or_iff_right hA]
  constructor
  · rintro (h | h)
    · left; exact (sub_eq_zero.mp h).symm
    · right; exact (sub_eq_zero.mp h).symm
  · rintro (h | h)
    · left; exact sub_eq_zero.mpr h.symm
    · right; exact sub_eq_zero.mpr h.symm

lemma c2W2Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    c2W2Den q w = 0 ↔ w = q ^ 3 ∨ w = q ^ 4 := by
  unfold c2W2Den
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2p : q ^ 2 + 1 ≠ 0 := by positivity
  have hA : (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2p
  rw [mul_eq_zero, mul_eq_zero, or_iff_right hA]
  constructor
  · rintro (h | h)
    · left; exact (sub_eq_zero.mp h).symm
    · right; exact (sub_eq_zero.mp h).symm
  · rintro (h | h)
    · left; exact sub_eq_zero.mpr h.symm
    · right; exact sub_eq_zero.mpr h.symm

lemma g2W1Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    g2W1Den q w = 0 ↔ w = q ^ 3 ∨ w = -q ^ 3 ∨ w = q ^ 10 := by
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2m : q ^ 2 - q + 1 ≠ 0 := (quad_q2_sub_pos hq).ne'
  have hq2p : q ^ 2 + q + 1 ≠ 0 := (quad_q2_add_pos hq).ne'
  have hC : (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 - q + 1) * (q ^ 2 + q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2m) hq2p
  have hrewrite : g2W1Den q w =
      ((q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 - q + 1) * (q ^ 2 + q + 1)) *
        ((q ^ 3 - w) * (q ^ 3 + w) * (q ^ 10 - w)) := by
    unfold g2W1Den; ring
  rw [hrewrite, mul_eq_zero, or_iff_right hC, mul_eq_zero, mul_eq_zero]
  constructor
  · rintro ((h | h) | h)
    · left; exact (sub_eq_zero.mp h).symm
    · right; left; linarith
    · right; right; exact (sub_eq_zero.mp h).symm
  · rintro (h | h | h)
    · left; left; exact sub_eq_zero.mpr h.symm
    · left; right; linarith
    · right; exact sub_eq_zero.mpr h.symm

lemma g2W2Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    g2W2Den q w = 0 ↔ w = q ^ 2 ∨ w = q ^ 5 ∨ w = -q ^ 5 := by
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2m : q ^ 2 - q + 1 ≠ 0 := (quad_q2_sub_pos hq).ne'
  have hq2p : q ^ 2 + q + 1 ≠ 0 := (quad_q2_add_pos hq).ne'
  have hquad : q ^ 4 + q ^ 2 * w + w ^ 2 ≠ 0 := (quad_g2_pos hq).ne'
  have hC : (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 - q + 1) * (q ^ 2 + q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2m) hq2p
  have hrewrite : g2W2Den q w =
      ((q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 - q + 1) * (q ^ 2 + q + 1)) *
        (q ^ 4 + q ^ 2 * w + w ^ 2) * ((q ^ 2 - w) * (q ^ 5 - w) * (q ^ 5 + w)) := by
    unfold g2W2Den; ring
  rw [hrewrite, mul_eq_zero, mul_eq_zero, or_iff_right hC, or_iff_right hquad]
  rw [mul_eq_zero, mul_eq_zero]
  constructor
  · rintro ((h | h) | h)
    · left; exact (sub_eq_zero.mp h).symm
    · right; left; exact (sub_eq_zero.mp h).symm
    · right; right; linarith
  · rintro (h | h | h)
    · left; left; exact sub_eq_zero.mpr h.symm
    · left; right; exact sub_eq_zero.mpr h.symm
    · right; linarith

lemma a3W2Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    a3W2Den q w = 0 ↔ w = q ^ 2 ∨ w = q ^ 3 := by
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2p : q ^ 2 + 1 ≠ 0 := by positivity
  have hq2pq : q ^ 2 + q + 1 ≠ 0 := (quad_q2_add_pos hq).ne'
  have hC : (q - 1) ^ 3 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 2 + q + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 3 hqm) (pow_ne_zero 2 hqp)) hq2p) hq2pq
  have hrewrite : a3W2Den q w =
      ((q - 1) ^ 3 * (q + 1) ^ 2 * (q ^ 2 + 1) * (q ^ 2 + q + 1)) *
        ((q ^ 2 - w) * (q ^ 3 - w) ^ 2) := by
    unfold a3W2Den; ring
  rw [hrewrite, mul_eq_zero, or_iff_right hC]
  have hmain : (q ^ 2 - w) * (q ^ 3 - w) ^ 2 = 0 ↔ w = q ^ 2 ∨ w = q ^ 3 := by
    rw [mul_eq_zero, sq_eq_zero_iff]
    constructor
    · rintro (h | h)
      · left; exact (sub_eq_zero.mp h).symm
      · right; exact (sub_eq_zero.mp h).symm
    · rintro (h | h)
      · left; exact sub_eq_zero.mpr h.symm
      · right; exact sub_eq_zero.mpr h.symm
  exact hmain

lemma d4W1Den_eq_zero_iff_real {q : ℝ} (hq : 1 < q) (w : ℝ) :
    d4W1Den q w = 0 ↔ w = q ^ 3 ∨ w = q ^ 5 ∨ w = q ^ 6 := by
  rw [d4W1Den_eq_quartic]
  have hqm : q - 1 ≠ 0 := by linarith
  have hqp : q + 1 ≠ 0 := by linarith
  have hq2p : q ^ 2 + 1 ≠ 0 := by positivity
  have hq4 : q ^ 4 + q ^ 2 + 1 ≠ 0 := by positivity
  have hC : (q - 1) ^ 4 * (q + 1) ^ 4 * (q ^ 2 + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1) ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 4 hqm) (pow_ne_zero 4 hqp))
      (pow_ne_zero 2 hq2p)) hq4
  have hrewrite : (q - 1) ^ 4 * (q + 1) ^ 4 * (q ^ 2 + 1) ^ 2 * (q ^ 3 - w) *
      (q ^ 5 - w) * (q ^ 6 - w) ^ 2 * (q ^ 4 + q ^ 2 + 1) =
      ((q - 1) ^ 4 * (q + 1) ^ 4 * (q ^ 2 + 1) ^ 2 * (q ^ 4 + q ^ 2 + 1)) *
        ((q ^ 3 - w) * (q ^ 5 - w) * (q ^ 6 - w) ^ 2) := by ring
  rw [hrewrite, mul_eq_zero, or_iff_right hC]
  have hmain : (q ^ 3 - w) * (q ^ 5 - w) * (q ^ 6 - w) ^ 2 = 0 ↔
      w = q ^ 3 ∨ w = q ^ 5 ∨ w = q ^ 6 := by
    rw [mul_eq_zero, mul_eq_zero, sq_eq_zero_iff]
    constructor
    · rintro ((h | h) | h)
      · left; exact (sub_eq_zero.mp h).symm
      · right; left; exact (sub_eq_zero.mp h).symm
      · right; right; exact (sub_eq_zero.mp h).symm
    · rintro (h | h | h)
      · left; left; exact sub_eq_zero.mpr h.symm
      · left; right; exact sub_eq_zero.mpr h.symm
      · right; exact sub_eq_zero.mpr h.symm
  exact hmain

lemma c2W2Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < c2W2Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold c2W2Num
  positivity

lemma c2W1Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < c2W1Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold c2W1Num
  positivity

lemma g2W1Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < g2W1Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold g2W1Num
  positivity

lemma g2W2Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < g2W2Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold g2W2Num
  positivity

lemma a3W2Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < a3W2Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold a3W2Num
  positivity

lemma d4W1Num_pos {q w : ℝ} (hq : 1 < q) (hw : 0 < w) : 0 < d4W1Num q w := by
  have hq0 : 0 < q := one_lt_pos hq
  unfold d4W1Num
  positivity

end RealClassify

section C2PartialFraction

variable {K : Type*} [Field K]

/-- Constant residue factor `B = (q-1)^2(q+1)^2(q^2+1)` in the `C₂,ω₂`
partial fraction. -/
def c2W2B (q : K) : K := (q - 1) ^ 2 * (q + 1) ^ 2 * (q ^ 2 + 1)

/-- Coefficient at the pole `w=q^3` in the `C₂,ω₂` partial fraction. -/
def c2W2C3 (q : K) : K :=
  c2W2Num q (q ^ 3) / (c2W2B q * (q ^ 4 - q ^ 3))

/-- Coefficient at the pole `w=q^4` in the `C₂,ω₂` partial fraction. -/
def c2W2C4 (q : K) : K :=
  c2W2Num q (q ^ 4) / (c2W2B q * (q ^ 3 - q ^ 4))

/-- Exact partial fraction identity for `F_{C₂,ω₂}` at its two real poles
`q^3` and `q^4`. -/
theorem c2W2_partial_fraction {q w : K}
    (hq : q ≠ 0) (hqm : q - 1 ≠ 0) (hqp : q + 1 ≠ 0) (hq2p : q ^ 2 + 1 ≠ 0)
    (hw3 : q ^ 3 - w ≠ 0) (hw4 : q ^ 4 - w ≠ 0) :
    c2W2F q w = 1 / c2W2B q + c2W2C3 q / (q ^ 3 - w) + c2W2C4 q / (q ^ 4 - w) := by
  have h1q : 1 - q ≠ 0 := by
    have heq : 1 - q = -(q - 1) := by ring
    rw [heq]; exact neg_ne_zero.mpr hqm
  have hB : c2W2B q ≠ 0 := by
    unfold c2W2B
    exact mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2p
  have h43 : q ^ 4 - q ^ 3 ≠ 0 := by
    have heq : q ^ 4 - q ^ 3 = q ^ 3 * (q - 1) := by ring
    rw [heq]
    exact mul_ne_zero (pow_ne_zero 3 hq) hqm
  have h34 : q ^ 3 - q ^ 4 ≠ 0 := by
    have heq : q ^ 3 - q ^ 4 = -(q ^ 4 - q ^ 3) := by ring
    rw [heq]
    exact neg_ne_zero.mpr h43
  have hden : c2W2Den q w ≠ 0 := by
    unfold c2W2Den
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hqm) (pow_ne_zero 2 hqp)) hq2p) hw3) hw4
  unfold c2W2F c2W2B c2W2C3 c2W2C4 c2W2Num c2W2Den
  field_simp [hq, hqm, hqp, hq2p, h1q, hB, h43, h34, hw3, hw4, hden]
  unfold c2W2B at *
  ring

end C2PartialFraction


section ResidueDenominator

/-- The vertical pole lattice of `Z_d(s)=F_d(q^{s/d})`:
`s_{k,m} = d k + 2π i m d / log q`, with `k = 1,...,d-1` and `m ∈ ℤ`. -/
noncomputable def pglPoleS (q : ℝ) (d k : ℕ) (m : ℤ) : ℂ :=
  ((d * k : ℕ) : ℂ) +
    (2 * (Real.pi : ℂ) * Complex.I * (m : ℂ) * (d : ℂ)) / (Real.log q : ℂ)

/-- All pole-lattice points map to the same rational pole `w=q^k`. -/
theorem pglPoleS_exp_eq {q : ℝ} (hq : 1 < q) (d : ℕ) (hd : 0 < d) (k : ℕ) (m : ℤ) :
    Complex.exp (pglPoleS q d k m * (Real.log q : ℂ) / (d : ℂ)) = (q : ℂ) ^ k := by
  have hq0 : 0 < q := by linarith
  have hlog0 : Real.log q ≠ 0 := (Real.log_pos hq).ne'
  have hlog : (Real.log q : ℂ) ≠ 0 := by exact_mod_cast hlog0
  have hdC : (d : ℂ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hd)
  have hqC : (q : ℂ) ≠ 0 := by exact_mod_cast hq0.ne'
  have harg : pglPoleS q d k m * (Real.log q : ℂ) / (d : ℂ) =
      (k : ℂ) * (Real.log q : ℂ) + (m : ℂ) * (2 * (Real.pi : ℂ) * Complex.I) := by
    unfold pglPoleS
    push_cast
    field_simp [hlog, hdC]
  rw [harg, Complex.exp_add]
  have hexp2 : Complex.exp ((m : ℂ) * (2 * (Real.pi : ℂ) * Complex.I)) = 1 := by
    rw [Complex.exp_eq_one_iff]
    exact ⟨m, rfl⟩
  rw [hexp2, mul_one]
  rw [Complex.ofReal_log hq0.le, Complex.exp_nat_mul, Complex.exp_log hqC]

/-- Scaling the pole `s_{k,m}` by `d` gives
`d s_{k,m} = d² k + 2π i m d²/log q`. -/
theorem pglPoleS_d_mul (q : ℝ) (d k : ℕ) (m : ℤ) :
    (d : ℂ) * pglPoleS q d k m =
      ((d ^ 2 * k : ℕ) : ℂ) +
        (2 * (Real.pi : ℂ) * Complex.I * (m : ℂ) * (d : ℂ) ^ 2) / (Real.log q : ℂ) := by
  unfold pglPoleS
  push_cast
  ring

/-- **Residue-denominator distinction.** At the rational pole lattice points
`s_{k,m}`, the scaled argument `d s_{k,m}` equals the real integer `d² k`
exactly when `m = 0`; for `m ≠ 0` it carries a nonzero imaginary part
`2π m d²/log q`.  Consequently the primitive quotient `Z_d/ζ(ds)` has its
`m=0` residue denominator equal to `ζ(d² k)`, while for `m≠0` the analytic
denominator is `ζ(d s_{k,m})` (analytic `ζ` is not formalized here, but the
algebraic input to this distinction is exact). -/
theorem pglPoleS_d_mul_eq_d2k_iff {q : ℝ} (hq : 1 < q) {d : ℕ} (hd : 0 < d)
    (k : ℕ) (m : ℤ) :
    (d : ℂ) * pglPoleS q d k m = ((d ^ 2 * k : ℕ) : ℂ) ↔ m = 0 := by
  rw [pglPoleS_d_mul]
  have hlog0 : Real.log q ≠ 0 := (Real.log_pos hq).ne'
  have hlog : (Real.log q : ℂ) ≠ 0 := by exact_mod_cast hlog0
  have hdC : (d : ℂ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hd)
  constructor
  · intro h
    have h' : (2 * (Real.pi : ℂ) * Complex.I * (m : ℂ) * (d : ℂ) ^ 2) /
        (Real.log q : ℂ) = 0 := by
      have hsub := congrArg (fun x : ℂ => x - ((d ^ 2 * k : ℕ) : ℂ)) h
      simpa using hsub
    have hprod : 2 * (Real.pi : ℂ) * Complex.I * (m : ℂ) * (d : ℂ) ^ 2 = 0 :=
      (div_eq_zero_iff.mp h').resolve_right hlog
    have hpi : (Real.pi : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
    have hne : 2 * (Real.pi : ℂ) * Complex.I * (d : ℂ) ^ 2 ≠ 0 := by
      exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) hpi) Complex.I_ne_zero)
        (pow_ne_zero 2 hdC)
    have hprod' : (m : ℂ) * (2 * (Real.pi : ℂ) * Complex.I * (d : ℂ) ^ 2) = 0 := by
      rw [← hprod]; ring
    have hmC : (m : ℂ) = 0 := (mul_eq_zero.mp hprod').resolve_right hne
    exact_mod_cast hmC
  · intro hm
    simp [hm]

end ResidueDenominator

end RationalScale
