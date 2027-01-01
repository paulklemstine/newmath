import Mathlib

/-!
# PGL height zeta: rational-scale algebra and cusp-tail coefficients

This file formalizes the algebraic core of the Round-21 PGL/Bruhat--Tits
rational-scale height zeta family (see `round21/pgl-height-zeta.md`).

For a field `K`, a parameter `q : K`, rank `d : ℕ`, and a point `w : K`, define

* `pglNum d w = 1 + w + ... + w^(d-1)`,
* `pglPfac d q = ∏_{k=1}^{d-1} (q^k - 1)`,
* `pglQ d q w = ∏_{k=1}^{d-1} (q^k - w)`,
* `pglDen d q w = (q^d - 1) * pglPfac d q * pglQ d q w`,
* `pglF d q w = pglNum d w / pglDen d q w`.

The main algebraic results are:

* `pglNum_geom_mul` : the finite geometric numerator identity
  `(1 - w) * (1 + ... + w^(d-1)) = 1 - w^d`.
* `pgl_poly_partial_fraction` : the exact partial-fraction polynomial identity
  with the all-rank pole coefficients `pglCoeff` (Lagrange interpolation on the
  `d-1` distinct poles `w = q^k`).
* `pgl_partial_fraction` : the corresponding evaluation identity
  `F_d(w) = pglC0 + ∑_k pglCoeff k / (q^(k+1) - w)` on the pole complement.
* `pglDen_eq_zero_iff` : the pole set in `w` is exactly `{q, q^2, ..., q^(d-1)}`.
* `pgl_series_eq` / `pgl_series_coeff` : the formal power-series expansion, with
  coefficient formula `A_d(n) = ∑_k c_k (q^(k+1))^(-(n+1))` for `n ≥ 1`, and
  `A_d(0) = (q^(d(d-1)/2) (q^d - 1) P_{d-1}(q))⁻¹`.
* `pgl_tail_series_eq` : the exact finite per-pole geometric-sum formula for the
  tail coefficients `∑_{n ≥ L+1} A_d(n)`.
* `pglNum_zero_iff` / `pglF_ne_zero_of_norm_range` : the algebraic
  non-cancellation statement for the primitive quotient `Z_d / ζ(ds)` in the
  numerator factor (numbers `w` with `|w| ≠ 1` and `|w| < q` never make
  `F_d(w)` vanish).
* rank-2/rank-3 explicit specializations matching the Catalog forms.

Analytic convergence, meromorphic continuation of `Z_d(s)`, the Riemann zeta
function `ζ(ds)`, the actual number-theoretic identification with the
Bruhat--Tits quotient, and the fractional-part/logarithmic version of the cusp
tail are not formalized here; they are isolated in the report.
-/

namespace RationalScale

open Finset Polynomial

section BasicDefs

/-- The finite geometric numerator `1 + w + ... + w^(d-1)`. -/
def pglNum {R : Type*} [Semiring R] (d : ℕ) (w : R) : R :=
  ∑ i ∈ Finset.range d, w ^ i

variable {K : Type*} [Field K]

/-- `P_{d-1}(q) = ∏_{k=1}^{d-1} (q^k - 1)`. -/
def pglPfac (d : ℕ) (q : K) : K :=
  ∏ k ∈ Finset.range (d - 1), (q ^ (k + 1) - 1)

/-- `∏_{k=1}^{d-1} (q^k - w)`, the pole factor in `w`. -/
def pglQ (d : ℕ) (q w : K) : K :=
  ∏ k : Fin (d - 1), (q ^ (k.1 + 1) - w)

/-- The full denominator of the rational height generating function. -/
def pglDen (d : ℕ) (q w : K) : K :=
  (q ^ d - 1) * pglPfac d q * pglQ d q w

/-- The rational height generating function
`F_d(w) = (1+w+...+w^(d-1)) / ((q^d-1) P_{d-1}(q) ∏_{k=1}^{d-1}(q^k-w))`. -/
def pglF (d : ℕ) (q w : K) : K :=
  pglNum d w / pglDen d q w

/-- The constant term in the partial fraction at infinity. -/
def pglC0 (d : ℕ) (q : K) : K :=
  (-1 : K) ^ (d - 1) / ((q ^ d - 1) * pglPfac d q)

/-- The partial-fraction coefficient at the pole `w = q^(k+1)`,
`c_k = N_d(q^k) / ((q^d-1) P_{d-1}(q) ∏_{j≠k}(q^j - q^k))`. -/
def pglCoeff (d : ℕ) (q : K) (k : Fin (d - 1)) : K :=
  pglNum d (q ^ (k.1 + 1)) /
    ((q ^ d - 1) * pglPfac d q *
      ∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - q ^ (k.1 + 1)))

end BasicDefs

section GeomIdentities

variable {R : Type*} [CommRing R]

/-- The finite geometric numerator identity `(1 - w)(1 + ... + w^(d-1)) = 1 - w^d`. -/
theorem pglNum_geom_mul (d : ℕ) (w : R) :
    (1 - w) * pglNum d w = 1 - w ^ d := by
  simpa [pglNum, mul_comm] using geom_sum_mul_neg w d

/-- The commuted form `(1 + ... + w^(d-1))(1 - w) = 1 - w^d`. -/
theorem pglNum_mul_geom (d : ℕ) (w : R) :
    pglNum d w * (1 - w) = 1 - w ^ d := by
  simpa [pglNum] using geom_sum_mul_neg w d

end GeomIdentities

section PolynomialDefs

variable {K : Type*} [Field K]

/-- Polynomial version of the numerator `1 + X + ... + X^(d-1)`. -/
noncomputable def pglNumPoly (d : ℕ) : K[X] :=
  ∑ i ∈ Finset.range d, (X : K[X]) ^ i

/-- Polynomial version of `∏_{k=1}^{d-1} (q^k - X)`. -/
noncomputable def pglQPoly (d : ℕ) (q : K) : K[X] :=
  ∏ k : Fin (d - 1), ((C (q ^ (k.1 + 1)) : K[X]) - X)

/-- Polynomial with the `k`-th linear factor removed. -/
noncomputable def pglQErasePoly (d : ℕ) (q : K) (k : Fin (d - 1)) : K[X] :=
  ∏ j ∈ Finset.univ.erase k, ((C (q ^ (j.1 + 1)) : K[X]) - X)

/-- Full polynomial denominator `(q^d-1) P_{d-1}(q) ∏(q^k-X)`. -/
noncomputable def pglDenPoly (d : ℕ) (q : K) : K[X] :=
  C ((q ^ d - 1) * pglPfac d q) * pglQPoly d q

@[simp] theorem pglNumPoly_eval (d : ℕ) (w : K) :
    (pglNumPoly d).eval w = pglNum d w := by
  simp [pglNumPoly, pglNum, eval_finset_sum]

@[simp] theorem pglQPoly_eval (d : ℕ) (q w : K) :
    (pglQPoly d q).eval w = pglQ d q w := by
  simp [pglQPoly, pglQ, eval_prod]

@[simp] theorem pglQErasePoly_eval (d : ℕ) (q w : K) (k : Fin (d - 1)) :
    (pglQErasePoly d q k).eval w =
      ∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - w) := by
  simp [pglQErasePoly, eval_prod]

@[simp] theorem pglDenPoly_eval (d : ℕ) (q w : K) :
    (pglDenPoly d q).eval w = pglDen d q w := by
  simp [pglDenPoly, pglDen]

end PolynomialDefs

section PartialFractions

variable {K : Type*} [Field K]

noncomputable def pglQPolyM (d : ℕ) (q : K) : K[X] :=
  ∏ k : Fin (d - 1), ((X : K[X]) - C (q ^ (k.1 + 1)))

lemma pglQPolyM_natDegree (d : ℕ) (q : K) :
    (pglQPolyM d q).natDegree = d - 1 := by
  unfold pglQPolyM
  rw [natDegree_prod_of_monic]
  · simp only [natDegree_X_sub_C, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, smul_eq_mul, mul_one]
  · intro k _
    exact monic_X_sub_C _

lemma pglQPolyM_monic (d : ℕ) (q : K) : (pglQPolyM d q).Monic := by
  unfold pglQPolyM
  exact monic_prod_of_monic _ _ (fun k _ => monic_X_sub_C _)

lemma pglQPoly_eq (d : ℕ) (q : K) :
    pglQPoly d q = C ((-1 : K) ^ (d - 1)) * pglQPolyM d q := by
  unfold pglQPoly pglQPolyM
  have hterm : ∀ k : Fin (d - 1),
      ((C (q ^ (k.1 + 1)) : K[X]) - X) = -((X : K[X]) - C (q ^ (k.1 + 1))) := by
    intro k; simp [sub_eq_add_neg]
  rw [Finset.prod_congr rfl (fun k _ => hterm k)]
  rw [Finset.prod_neg]
  simp [Finset.card_univ, map_pow]

lemma pglQPoly_natDegree (d : ℕ) (q : K) :
    (pglQPoly d q).natDegree = d - 1 := by
  rw [pglQPoly_eq]
  have hne : ((-1 : K) ^ (d - 1)) ≠ 0 := pow_ne_zero _ (by norm_num)
  rw [natDegree_C_mul hne, pglQPolyM_natDegree]

lemma pglQPoly_leadingCoeff (d : ℕ) (q : K) :
    (pglQPoly d q).leadingCoeff = (-1 : K) ^ (d - 1) := by
  rw [pglQPoly_eq]
  rw [leadingCoeff_mul, leadingCoeff_C, (pglQPolyM_monic d q).leadingCoeff, mul_one]

lemma pglQPoly_coeff_top (d : ℕ) (q : K) :
    (pglQPoly d q).coeff (d - 1) = (-1 : K) ^ (d - 1) := by
  rw [← pglQPoly_leadingCoeff d q, leadingCoeff, pglQPoly_natDegree d q]

lemma pglNumPoly_natDegree_le (d : ℕ) :
    (pglNumPoly (K := K) d).natDegree ≤ d - 1 := by
  unfold pglNumPoly
  refine natDegree_sum_le_of_forall_le _ _ ?_
  intro i hi
  rw [natDegree_X_pow]
  have := Finset.mem_range.mp hi
  omega

lemma pglNumPoly_coeff_top (d : ℕ) (hd : 0 < d) :
    (pglNumPoly (K := K) d).coeff (d - 1) = 1 := by
  unfold pglNumPoly
  rw [finset_sum_coeff]
  rw [Finset.sum_eq_single (d - 1)]
  · simp [coeff_X_pow]
  · intro i hi hne
    have hi' := Finset.mem_range.mp hi
    have hine : (d - 1 : ℕ) ≠ i := fun h => hne h.symm
    simp [coeff_X_pow, hine]
  · intro h
    exact absurd (Finset.mem_range.mpr (by omega)) h

lemma pglNumPoly_natDegree (d : ℕ) (hd : 0 < d) :
    (pglNumPoly (K := K) d).natDegree = d - 1 := by
  apply natDegree_eq_of_le_of_coeff_ne_zero (pglNumPoly_natDegree_le d)
  rw [pglNumPoly_coeff_top d hd]
  exact one_ne_zero

lemma pglNumPoly_ne_zero (d : ℕ) (hd : 0 < d) : (pglNumPoly (K := K) d) ≠ 0 := by
  intro h
  have hc := pglNumPoly_coeff_top (K := K) d hd
  rw [h, coeff_zero] at hc
  exact zero_ne_one hc

lemma pglQErasePoly_natDegree_le (d : ℕ) (hd : 1 ≤ d) (q : K) (k : Fin (d - 1)) :
    (pglQErasePoly d q k).natDegree ≤ d - 2 := by
  unfold pglQErasePoly
  calc
    (∏ j ∈ Finset.univ.erase k, ((C (q ^ (j.1 + 1)) : K[X]) - X)).natDegree
        ≤ ∑ j ∈ Finset.univ.erase k,
            (((C (q ^ (j.1 + 1)) : K[X]) - X).natDegree) :=
          natDegree_prod_le _ _
    _ ≤ ∑ _j ∈ Finset.univ.erase k, (1 : ℕ) := by
          refine Finset.sum_le_sum (fun j _ => ?_)
          refine (natDegree_sub_le _ _).trans ?_
          simp
    _ = (Finset.univ.erase k).card := by simp
    _ = d - 2 := by
          rw [Finset.card_erase_of_mem (Finset.mem_univ k), Finset.card_univ,
            Fintype.card_fin]
          omega

lemma pglQPoly_eval_pole (d : ℕ) (q : K) (k : Fin (d - 1)) :
    (pglQPoly d q).eval (q ^ (k.1 + 1)) = 0 := by
  rw [pglQPoly_eval]
  refine Finset.prod_eq_zero (Finset.mem_univ k) ?_
  simp

lemma pglQErasePoly_eval_pole (d : ℕ) (q : K) (k : Fin (d - 1)) :
    (pglQErasePoly d q k).eval (q ^ (k.1 + 1)) =
      ∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - q ^ (k.1 + 1)) := by
  rw [pglQErasePoly_eval]

lemma pglQErasePoly_eval_other (d : ℕ) (q : K) {j k : Fin (d - 1)} (hjk : j ≠ k) :
    (pglQErasePoly d q j).eval (q ^ (k.1 + 1)) = 0 := by
  rw [pglQErasePoly_eval]
  exact Finset.prod_eq_zero (i := k)
    (Finset.mem_erase.mpr ⟨fun h => hjk h.symm, Finset.mem_univ k⟩) (by simp)

lemma pglB_mul_C0 (d : ℕ) (q : K)
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) :
    ((q ^ d - 1) * pglPfac d q) * pglC0 d q = (-1 : K) ^ (d - 1) := by
  unfold pglC0
  exact mul_div_cancel₀ _ hB

lemma pglB_mul_coeff_prod (d : ℕ) (q : K) (k : Fin (d - 1))
    (hv : Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)))
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) :
    ((q ^ d - 1) * pglPfac d q) * pglCoeff d q k *
      (∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - q ^ (k.1 + 1)))
      = pglNum d (q ^ (k.1 + 1)) := by
  have hprod : (∏ j ∈ Finset.univ.erase k,
      (q ^ (j.1 + 1) - q ^ (k.1 + 1))) ≠ 0 := by
    rw [Finset.prod_ne_zero_iff]
    intro j hj
    have hjk : j ≠ k := (Finset.mem_erase.mp hj).1
    exact sub_ne_zero.mpr (fun h => hjk (hv h))
  unfold pglCoeff
  rw [mul_assoc]
  field_simp [hB, hprod]
  simpa [mul_comm] using
    mul_div_cancel_right₀ (pglNum d (q ^ (k.1 + 1))) hB

/-- **Exact all-rank partial-fraction polynomial identity.**  The numerator
polynomial equals the common denominator times the partial-fraction expansion
with constant term `pglC0` and the `d-1` pole coefficients `pglCoeff`. -/
theorem pgl_poly_partial_fraction (d : ℕ) (hd : 1 ≤ d) (q : K)
    (hv : Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)))
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) :
    pglNumPoly d =
      C ((q ^ d - 1) * pglPfac d q) *
        (C (pglC0 d q) * pglQPoly d q +
          ∑ k : Fin (d - 1), C (pglCoeff d q k) * pglQErasePoly d q k) := by
  set B : K := (q ^ d - 1) * pglPfac d q with hBdef
  set g : K[X] := C B *
        (C (pglC0 d q) * pglQPoly d q +
          ∑ k : Fin (d - 1), C (pglCoeff d q k) * pglQErasePoly d q k) with hg
  have hB' : B ≠ 0 := hB
  have heval : ∀ k : Fin (d - 1),
      (pglNumPoly d).eval (q ^ (k.1 + 1)) = g.eval (q ^ (k.1 + 1)) := by
    intro k
    rw [pglNumPoly_eval, hg]
    simp only [eval_mul, eval_C, eval_add, eval_finset_sum]
    rw [pglQPoly_eval_pole]
    rw [mul_zero, zero_add]
    rw [Finset.sum_eq_single k]
    · rw [pglQErasePoly_eval_pole]
      rw [← mul_assoc]
      rw [pglB_mul_coeff_prod d q k hv hB]
    · intro j _ hjk
      rw [pglQErasePoly_eval_other d q hjk]
      simp
    · intro hk; exact absurd (Finset.mem_univ k) hk
  -- degree and leading coefficient
  have hg_natDegree_le : g.natDegree ≤ d - 1 := by
    rw [hg]
    refine (natDegree_C_mul_le _ _).trans ?_
    refine (natDegree_add_le _ _).trans (max_le ?_ ?_)
    · exact (natDegree_C_mul_le _ _).trans (by rw [pglQPoly_natDegree])
    · refine natDegree_sum_le_of_forall_le _ _ (fun k _ => ?_)
      refine (natDegree_C_mul_le _ _).trans ?_
      exact (pglQErasePoly_natDegree_le d hd q k).trans (by omega)
  have hg_coeff_top : g.coeff (d - 1) = 1 := by
    have hsumzero :
        (∑ k : Fin (d - 1), C (pglCoeff d q k) * pglQErasePoly d q k).coeff
          (d - 1) = 0 := by
      rw [finset_sum_coeff]
      refine Finset.sum_eq_zero (fun k _ => ?_)
      rw [coeff_C_mul]
      have hlt : (pglQErasePoly d q k).natDegree < d - 1 := by
        have hk : (k : ℕ) < d - 1 := k.isLt
        have hdeg := pglQErasePoly_natDegree_le d hd q k
        omega
      rw [coeff_eq_zero_of_natDegree_lt hlt, mul_zero]
    rw [hg]
    simp only [coeff_C_mul, coeff_add, coeff_C_mul, hsumzero, add_zero]
    rw [pglQPoly_coeff_top]
    have hBC : B * pglC0 d q = (-1 : K) ^ (d - 1) := pglB_mul_C0 d q hB
    rw [← mul_assoc, hBC]
    rw [← pow_add]
    have heven : (d - 1) + (d - 1) = 2 * (d - 1) := by ring
    rw [heven, pow_mul]
    norm_num
  have hg_coeff_ne : g.coeff (d - 1) ≠ 0 := by rw [hg_coeff_top]; exact one_ne_zero
  have hg_natDegree : g.natDegree = d - 1 :=
    natDegree_eq_of_le_of_coeff_ne_zero hg_natDegree_le hg_coeff_ne
  have hg_leadingCoeff : g.leadingCoeff = 1 := by
    rw [leadingCoeff, hg_natDegree, hg_coeff_top]
  have hg_ne : g ≠ 0 := by
    intro h
    rw [h, coeff_zero] at hg_coeff_ne
    exact hg_coeff_ne rfl
  have hf_ne : pglNumPoly (K := K) d ≠ 0 := pglNumPoly_ne_zero d (by omega)
  have hf_natDegree : (pglNumPoly (K := K) d).natDegree = d - 1 :=
    pglNumPoly_natDegree d (by omega)
  have hf_leadingCoeff : (pglNumPoly (K := K) d).leadingCoeff = 1 := by
    rw [leadingCoeff, hf_natDegree, pglNumPoly_coeff_top d (by omega)]
  have hdeg_le : (pglNumPoly (K := K) d).degree
      ≤ ((Finset.univ : Finset (Fin (d - 1))).card : WithBot ℕ) := by
    rw [degree_eq_natDegree hf_ne, hf_natDegree]
    simp
  have hdeg_eq : (pglNumPoly (K := K) d).degree = g.degree := by
    rw [degree_eq_natDegree hf_ne, degree_eq_natDegree hg_ne, hf_natDegree, hg_natDegree]
  have hvs : Set.InjOn (fun k : Fin (d - 1) => q ^ (k.1 + 1))
      (Finset.univ : Finset (Fin (d - 1))) := fun a _ b _ h => hv h
  have heq := Polynomial.eq_of_degree_le_of_eval_index_eq
    (s := Finset.univ) (v := fun k : Fin (d - 1) => q ^ (k.1 + 1))
    hvs hdeg_le hdeg_eq (by rw [hf_leadingCoeff, hg_leadingCoeff])
    (fun k _ => heval k)
  exact heq

lemma pglQ_eq_zero_iff (d : ℕ) (q w : K) :
    pglQ d q w = 0 ↔ ∃ k : Fin (d - 1), w = q ^ (k.1 + 1) := by
  unfold pglQ
  rw [Finset.prod_eq_zero_iff]
  constructor
  · rintro ⟨k, _, hk⟩
    exact ⟨k, (sub_eq_zero.mp hk).symm⟩
  · rintro ⟨k, rfl⟩
    exact ⟨k, Finset.mem_univ k, by simp⟩

lemma pglQ_mul_erase (d : ℕ) (q w : K) (k : Fin (d - 1)) :
    pglQ d q w =
      (q ^ (k.1 + 1) - w) *
        ∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - w) := by
  unfold pglQ
  exact (Finset.mul_prod_erase Finset.univ
    (fun j : Fin (d - 1) => q ^ (j.1 + 1) - w) (Finset.mem_univ k)).symm

/-- The evaluation form of the all-rank partial-fraction identity. -/
theorem pgl_partial_fraction (d : ℕ) (hd : 1 ≤ d) (q w : K)
    (hv : Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)))
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0)
    (hw : ∀ k : Fin (d - 1), q ^ (k.1 + 1) - w ≠ 0) :
    pglF d q w =
      pglC0 d q + ∑ k : Fin (d - 1), pglCoeff d q k / (q ^ (k.1 + 1) - w) := by
  have hQne : pglQ d q w ≠ 0 := by
    unfold pglQ
    rw [Finset.prod_ne_zero_iff]
    intro k _; exact hw k
  have hpoly := congrArg (fun p : K[X] => p.eval w)
    (pgl_poly_partial_fraction d hd q hv hB)
  simp only [pglNumPoly_eval, eval_mul, eval_C, eval_add, eval_finset_sum,
    pglQPoly_eval, pglQErasePoly_eval] at hpoly
  have hinner :
      pglC0 d q * pglQ d q w +
          ∑ k : Fin (d - 1), pglCoeff d q k *
            ∏ j ∈ Finset.univ.erase k, (q ^ (j.1 + 1) - w) =
        pglQ d q w *
          (pglC0 d q + ∑ k : Fin (d - 1),
            pglCoeff d q k / (q ^ (k.1 + 1) - w)) := by
    rw [mul_add, Finset.mul_sum]
    congr 1
    · ring
    · refine Finset.sum_congr rfl (fun k _ => ?_)
      rw [pglQ_mul_erase d q w k]
      field_simp [hw k]
  have hden : ((q ^ d - 1) * pglPfac d q) * pglQ d q w ≠ 0 :=
    mul_ne_zero hB hQne
  rw [pglF, pglDen, hpoly, hinner, ← mul_assoc]
  exact mul_div_cancel_left₀ _ hden

end PartialFractions

section RealPGL

lemma pglPfac_ne_zero_real {d : ℕ} {q : ℝ} (hq : 1 < q) : pglPfac d q ≠ 0 := by
  unfold pglPfac
  rw [Finset.prod_ne_zero_iff]
  intro k hk
  have hk' := Finset.mem_range.mp hk
  have hpow : 1 < q ^ (k + 1) := one_lt_pow₀ hq (by omega)
  linarith

lemma pglB_ne_zero_real {d : ℕ} (hd : 1 ≤ d) {q : ℝ} (hq : 1 < q) :
    (q ^ d - 1) * pglPfac d q ≠ 0 := by
  have hpow : 1 < q ^ d := one_lt_pow₀ hq (by omega)
  have hqd : q ^ d - 1 ≠ 0 := by linarith
  exact mul_ne_zero hqd (pglPfac_ne_zero_real hq)

lemma pglPole_injective_real {q : ℝ} (hq : 1 < q) (d : ℕ) :
    Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)) := by
  intro a b h
  have h' : a.1 + 1 = b.1 + 1 := (pow_right_strictMono₀ hq).injective h
  exact Fin.ext (by omega)

/-- The polynomial partial-fraction identity specialized to `q > 1` over `ℝ`. -/
theorem pgl_poly_partial_fraction_real {d : ℕ} (hd : 1 ≤ d) {q : ℝ} (hq : 1 < q) :
    pglNumPoly d =
      C ((q ^ d - 1) * pglPfac d q) *
        (C (pglC0 d q) * pglQPoly d q +
          ∑ k : Fin (d - 1), C (pglCoeff d q k) * pglQErasePoly d q k) :=
  pgl_poly_partial_fraction d hd q (pglPole_injective_real hq d) (pglB_ne_zero_real hd hq)

/-- The evaluation partial-fraction identity specialized to `q > 1`. -/
theorem pgl_partial_fraction_real {d : ℕ} (hd : 1 ≤ d) {q w : ℝ} (hq : 1 < q)
    (hw : ∀ k : Fin (d - 1), q ^ (k.1 + 1) - w ≠ 0) :
    pglF d q w =
      pglC0 d q + ∑ k : Fin (d - 1), pglCoeff d q k / (q ^ (k.1 + 1) - w) :=
  pgl_partial_fraction d hd q w (pglPole_injective_real hq d)
    (pglB_ne_zero_real hd hq) hw

/-- **Pole set in the rational variable `w`.**  For `q > 1`, the denominator of
`F_d(w)` vanishes exactly at `w = q, q^2, ..., q^(d-1)`. -/
theorem pglDen_eq_zero_iff_real {d : ℕ} (hd : 1 ≤ d) {q : ℝ} (hq : 1 < q) (w : ℝ) :
    pglDen d q w = 0 ↔ ∃ k : Fin (d - 1), w = q ^ (k.1 + 1) := by
  unfold pglDen pglQ
  have hB : (q ^ d - 1) * pglPfac d q ≠ 0 := pglB_ne_zero_real hd hq
  rw [mul_eq_zero]
  constructor
  · intro h
    rcases h with hleft | hright
    · exact absurd hleft hB
    · rw [Finset.prod_eq_zero_iff] at hright
      rcases hright with ⟨k, _, hk⟩
      exact ⟨k, (sub_eq_zero.mp hk).symm⟩
  · rintro ⟨k, rfl⟩
    right
    rw [Finset.prod_eq_zero_iff]
    refine ⟨k, Finset.mem_univ k, ?_⟩
    simp

/-- In any characteristic-zero field, the numerator `N_d(w)` of `F_d` vanishes
precisely at the nontrivial `d`-th roots of unity. -/
theorem pglNum_eq_zero_iff {K : Type*} [Field K] [CharZero K]
    (d : ℕ) (hd : 0 < d) (w : K) :
    pglNum d w = 0 ↔ w ^ d = 1 ∧ w ≠ 1 := by
  constructor
  · intro h
    have hg := pglNum_geom_mul d w
    rw [h, mul_zero] at hg
    refine ⟨(sub_eq_zero.mp hg.symm).symm, ?_⟩
    intro hw1
    subst hw1
    have hval : pglNum d (1 : K) = (d : K) := by
      unfold pglNum
      simp [Finset.sum_const, Finset.card_range]
    rw [hval] at h
    exact (Nat.cast_ne_zero.mpr (Nat.ne_of_gt hd)) h
  · rintro ⟨hwd, hw1⟩
    have hg := pglNum_geom_mul d w
    rw [hwd, sub_self] at hg
    exact (mul_eq_zero.mp hg).resolve_left
      (sub_ne_zero.mpr (Ne.symm hw1))

/-- A complex number outside the unit circle is never a zero of the numerator. -/
theorem pglNum_ne_zero_of_one_lt_norm (d : ℕ) (hd : 0 < d) {w : ℂ}
    (hw : 1 < ‖w‖) : pglNum d w ≠ 0 := by
  intro hN
  have hwpow := (pglNum_eq_zero_iff d hd w).mp hN
  have hnorm : ‖w‖ ^ d = 1 := by
    rw [← norm_pow, hwpow.1, norm_one]
  have hgt : 1 < ‖w‖ ^ d := one_lt_pow₀ hw (Nat.ne_of_gt hd)
  linarith

/-- A complex number inside the open unit disc is never a zero of the numerator. -/
theorem pglNum_ne_zero_of_norm_lt_one (d : ℕ) (hd : 0 < d) {w : ℂ}
    (hw : ‖w‖ < 1) : pglNum d w ≠ 0 := by
  intro hN
  have hwpow := (pglNum_eq_zero_iff d hd w).mp hN
  have hnorm : ‖w‖ ^ d = 1 := by
    rw [← norm_pow, hwpow.1, norm_one]
  have hlt : ‖w‖ ^ d < 1 :=
    pow_lt_one₀ (norm_nonneg w) hw (Nat.ne_of_gt hd)
  linarith

lemma complex_pow_sub_one_ne_zero {q : ℝ} (hq : 1 < q) {n : ℕ} (hn : 0 < n) :
    (q : ℂ) ^ n - 1 ≠ 0 := by
  have hpow : 1 < q ^ n := one_lt_pow₀ hq (by omega)
  have hcast : (q : ℂ) ^ n - 1 = ((q ^ n - 1 : ℝ) : ℂ) := by
    rw [Complex.ofReal_sub, Complex.ofReal_pow, Complex.ofReal_one]
  rw [hcast]
  exact Complex.ofReal_ne_zero.mpr (by linarith)

lemma complex_pglPfac_ne_zero {q : ℝ} (hq : 1 < q) (d : ℕ) :
    pglPfac d (q : ℂ) ≠ 0 := by
  unfold pglPfac
  rw [Finset.prod_ne_zero_iff]
  intro k _
  exact complex_pow_sub_one_ne_zero hq (by omega : 0 < k + 1)

/-- **Algebraic non-cancellation for the primitive quotient.**  For `q > 1` and
a complex point `w` with `1 < |w| < q`, both the numerator and every denominator
factor of `F_d(w)` are nonzero.  This is the rational-function ingredient behind
the Round-21 statement `Z_d(ρ/d) ≠ 0` for nontrivial zeta zeros `ρ`. -/
theorem pglF_ne_zero_of_norm_range {d : ℕ} (hd : 1 ≤ d) {q : ℝ} (hq : 1 < q)
    {w : ℂ} (hw1 : 1 < ‖w‖) (hwq : ‖w‖ < q) :
    pglF d (q : ℂ) w ≠ 0 := by
  have hnum : pglNum d w ≠ 0 := pglNum_ne_zero_of_one_lt_norm d (by omega) hw1
  have hqd : (q : ℂ) ^ d - 1 ≠ 0 :=
    complex_pow_sub_one_ne_zero hq (by omega : 0 < d)
  have hpfac : pglPfac d (q : ℂ) ≠ 0 := complex_pglPfac_ne_zero hq d
  have hQ : pglQ d (q : ℂ) w ≠ 0 := by
    unfold pglQ
    rw [Finset.prod_ne_zero_iff]
    intro k _ hzero
    have hpowpos : 0 < q ^ (k.1 + 1) := pow_pos (by linarith) _
    have heq : ((q ^ (k.1 + 1) : ℝ) : ℂ) = w := by
      rw [Complex.ofReal_pow]
      exact sub_eq_zero.mp hzero
    have hnormeq : ‖w‖ = q ^ (k.1 + 1) := by
      rw [← heq, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hpowpos]
    have hge : q ≤ q ^ (k.1 + 1) := by
      calc q = q ^ 1 := (pow_one q).symm
        _ ≤ q ^ (k.1 + 1) := pow_le_pow_right₀ hq.le (by omega)
    linarith
  unfold pglF pglDen
  exact div_ne_zero hnum (mul_ne_zero (mul_ne_zero hqd hpfac) hQ)

end RealPGL

section SeriesAndTail

variable {K : Type*} [Field K]

lemma pglQPoly_eq_factor_mul_erase (d : ℕ) (q : K) (k : Fin (d - 1)) :
    pglQPoly d q = ((C (q ^ (k.1 + 1)) : K[X]) - X) * pglQErasePoly d q k := by
  unfold pglQPoly pglQErasePoly
  exact (Finset.mul_prod_erase Finset.univ
    (fun j : Fin (d - 1) => ((C (q ^ (j.1 + 1)) : K[X]) - X))
    (Finset.mem_univ k)).symm

/-- The `q^n` unit used to expand `1/(q^n - X)` as a formal power series. -/
def pglUnit (q : K) (hq0 : q ≠ 0) (n : ℕ) : Kˣ :=
  Units.mk0 (q ^ n) (pow_ne_zero n hq0)

@[simp] lemma pglUnit_val (q : K) (hq0 : q ≠ 0) (n : ℕ) :
    ((pglUnit q hq0 n : Kˣ) : K) = q ^ n := rfl

/-- The formal partial-fraction series
`pglC0 + ∑_k c_k / (q^(k+1) - X)`. -/
noncomputable def pglSeries (d : ℕ) (q : K) (hq0 : q ≠ 0) : PowerSeries K :=
  PowerSeries.C (pglC0 d q) +
    ∑ k : Fin (d - 1),
      PowerSeries.C (pglCoeff d q k) *
        PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1))

lemma coeff_invUnitsSub_pglUnit (q : K) (hq0 : q ≠ 0) (n m : ℕ) :
    PowerSeries.coeff m (PowerSeries.invUnitsSub (pglUnit q hq0 n)) =
      ((q ^ n)⁻¹) ^ (m + 1) := by
  rw [PowerSeries.coeff_invUnitsSub]
  simp [one_divp, pglUnit, inv_pow]

/-- Coefficient formula for the formal partial-fraction series. -/
theorem pglSeries_coeff (d : ℕ) (q : K) (hq0 : q ≠ 0) (n : ℕ) :
    PowerSeries.coeff n (pglSeries d q hq0) =
      if n = 0 then
        pglC0 d q +
          ∑ k : Fin (d - 1), pglCoeff d q k * (q ^ (k.1 + 1))⁻¹
      else
        ∑ k : Fin (d - 1),
          pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + 1) := by
  unfold pglSeries
  rw [map_add, PowerSeries.coeff_C, map_sum]
  have hterm : ∀ k : Fin (d - 1),
      PowerSeries.coeff n
        (PowerSeries.C (pglCoeff d q k) *
          PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1))) =
      pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + 1) := by
    intro k
    rw [PowerSeries.coeff_C_mul, coeff_invUnitsSub_pglUnit]
  rw [Finset.sum_congr rfl (fun k _ => hterm k)]
  by_cases hn : n = 0
  · simp [hn]
  · simp [hn]

lemma pglDen_zero_ne_zero (d : ℕ) (q : K) (hq0 : q ≠ 0)
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) : pglDen d q 0 ≠ 0 := by
  unfold pglDen pglQ
  refine mul_ne_zero hB ?_
  rw [Finset.prod_ne_zero_iff]
  intro k _
  simpa using pow_ne_zero (k.1 + 1) hq0

lemma coe_sum_univ_powerSeries (n : ℕ) (f : Fin n → K[X]) :
    ((∑ k : Fin n, f k : K[X]) : PowerSeries K) =
      ∑ k : Fin n, (f k : PowerSeries K) := by
  have h : ∀ s : Finset (Fin n),
      ((∑ k ∈ s, f k : K[X]) : PowerSeries K) =
        ∑ k ∈ s, (f k : PowerSeries K) := by
    intro s
    classical
    induction s using Finset.induction_on with
    | empty => simp
    | insert a s ha ih =>
        rw [Finset.sum_insert ha, Finset.sum_insert ha]
        simp [ih]
  simpa using h Finset.univ

/-- Series version of the partial-fraction identity: `pglSeries` is a formal
solution of `(denominator) * S = numerator`. -/
theorem pgl_series_mul_den (d : ℕ) (hd : 1 ≤ d) (q : K)
    (hq0 : q ≠ 0)
    (hv : Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)))
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) :
    ((pglDenPoly (K := K) d q) : PowerSeries K) * pglSeries d q hq0 =
      ((pglNumPoly (K := K) d) : PowerSeries K) := by
  have hpoly := congrArg (fun p : K[X] => (p : PowerSeries K))
    (pgl_poly_partial_fraction d hd q hv hB)
  simp only [Polynomial.coe_C, Polynomial.coe_mul, Polynomial.coe_add,
    coe_sum_univ_powerSeries] at hpoly
  have hden : ((pglDenPoly (K := K) d q) : PowerSeries K) =
      PowerSeries.C ((q ^ d - 1) * pglPfac d q) *
        ((pglQPoly (K := K) d q) : PowerSeries K) := by
    unfold pglDenPoly
    simp
  have hfactor : ∀ k : Fin (d - 1),
      ((pglQPoly (K := K) d q) : PowerSeries K) *
          PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)) =
        ((pglQErasePoly (K := K) d q k) : PowerSeries K) := by
    intro k
    have hQfac : ((pglQPoly (K := K) d q) : PowerSeries K) =
        ((C (q ^ (k.1 + 1)) - X : K[X]) : PowerSeries K) *
          ((pglQErasePoly (K := K) d q k) : PowerSeries K) := by
      have h := congrArg (fun p : K[X] => (p : PowerSeries K))
        (pglQPoly_eq_factor_mul_erase d q k)
      simpa using h
    have hsub : PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)) *
        ((C (q ^ (k.1 + 1)) - X : K[X]) : PowerSeries K) = 1 := by
      have h := PowerSeries.invUnitsSub_mul_sub (pglUnit q hq0 (k.1 + 1))
      have hcast : ((C (q ^ (k.1 + 1)) - X : K[X]) : PowerSeries K) =
          PowerSeries.C (((pglUnit q hq0 (k.1 + 1) : Kˣ) : K)) -
            PowerSeries.X := by
        simp
      rw [hcast]
      exact h
    calc
      ((pglQPoly (K := K) d q) : PowerSeries K) *
          PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1))
          = (((C (q ^ (k.1 + 1)) - X : K[X]) : PowerSeries K) *
              ((pglQErasePoly (K := K) d q k) : PowerSeries K)) *
              PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)) := by rw [hQfac]
      _ = ((pglQErasePoly (K := K) d q k) : PowerSeries K) *
            (PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)) *
              ((C (q ^ (k.1 + 1)) - X : K[X]) : PowerSeries K)) := by ring
      _ = ((pglQErasePoly (K := K) d q k) : PowerSeries K) := by rw [hsub, mul_one]
  calc
    ((pglDenPoly (K := K) d q) : PowerSeries K) * pglSeries d q hq0
        = PowerSeries.C ((q ^ d - 1) * pglPfac d q) *
            ((pglQPoly (K := K) d q) : PowerSeries K) *
            (PowerSeries.C (pglC0 d q) +
              ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
                PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1))) := by
          rw [hden, pglSeries]
    _ = PowerSeries.C ((q ^ d - 1) * pglPfac d q) *
          (PowerSeries.C (pglC0 d q) *
              ((pglQPoly (K := K) d q) : PowerSeries K) +
            ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
              (((pglQPoly (K := K) d q) : PowerSeries K) *
                PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)))) := by
          set CB : PowerSeries K :=
            PowerSeries.C ((q ^ d - 1) * pglPfac d q) with hCB
          set Q : PowerSeries K :=
            ((pglQPoly (K := K) d q) : PowerSeries K) with hQ
          calc
            CB * Q * (PowerSeries.C (pglC0 d q) +
                ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
                  PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)))
                = CB * (Q * (PowerSeries.C (pglC0 d q) +
                    ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
                      PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)))) := by ring
            _ = CB * (Q * PowerSeries.C (pglC0 d q) +
                  Q * ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
                    PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1))) := by
                  rw [mul_add]
            _ = CB * (Q * PowerSeries.C (pglC0 d q) +
                  ∑ k : Fin (d - 1), Q * (PowerSeries.C (pglCoeff d q k) *
                    PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)))) := by
                  rw [Finset.mul_sum]
            _ = CB * (PowerSeries.C (pglC0 d q) * Q +
                  ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
                    (Q * PowerSeries.invUnitsSub (pglUnit q hq0 (k.1 + 1)))) := by
                  apply congrArg (fun z : PowerSeries K => CB * z)
                  rw [show Q * PowerSeries.C (pglC0 d q) =
                    PowerSeries.C (pglC0 d q) * Q from mul_comm _ _]
                  rw [add_left_cancel_iff]
                  apply Finset.sum_congr rfl
                  intro k _
                  ring
    _ = PowerSeries.C ((q ^ d - 1) * pglPfac d q) *
          (PowerSeries.C (pglC0 d q) *
              ((pglQPoly (K := K) d q) : PowerSeries K) +
            ∑ k : Fin (d - 1), PowerSeries.C (pglCoeff d q k) *
              ((pglQErasePoly (K := K) d q k) : PowerSeries K)) := by
          congr 2
          apply Finset.sum_congr rfl
          intro k _
          rw [hfactor k]
    _ = ((pglNumPoly (K := K) d) : PowerSeries K) := by
          exact hpoly.symm

/-- The Taylor series of the rational function `F_d` is `pglSeries`. -/
theorem pgl_series_eq (d : ℕ) (hd : 1 ≤ d) (q : K)
    (hq0 : q ≠ 0)
    (hv : Function.Injective (fun k : Fin (d - 1) => q ^ (k.1 + 1)))
    (hB : (q ^ d - 1) * pglPfac d q ≠ 0) :
    pglSeries d q hq0 =
      ((pglNumPoly (K := K) d) : PowerSeries K) *
        ((pglDenPoly (K := K) d q) : PowerSeries K)⁻¹ := by
  have hconst : PowerSeries.constantCoeff
      ((pglDenPoly (K := K) d q) : PowerSeries K) ≠ 0 := by
    rw [← PowerSeries.coeff_zero_eq_constantCoeff_apply, Polynomial.coeff_coe,
      coeff_zero_eq_eval_zero, pglDenPoly_eval]
    exact pglDen_zero_ne_zero d q hq0 hB
  rw [PowerSeries.eq_mul_inv_iff_mul_eq hconst]
  rw [mul_comm, pgl_series_mul_den d hd q hq0 hv hB]


/-- The coefficients `A_d(n)` extracted from the partial-fraction expansion. -/
def pglA (d : ℕ) (q : K) (n : ℕ) : K :=
  if n = 0 then
    pglC0 d q + ∑ k : Fin (d - 1), pglCoeff d q k * (q ^ (k.1 + 1))⁻¹
  else
    ∑ k : Fin (d - 1), pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + 1)

theorem pglSeries_coeff_eq_A (d : ℕ) (q : K) (hq0 : q ≠ 0) (n : ℕ) :
    PowerSeries.coeff n (pglSeries d q hq0) = pglA d q n := by
  rw [pglSeries_coeff]
  unfold pglA
  split_ifs <;> rfl

end SeriesAndTail

section CuspTail

variable {d : ℕ} {q : ℝ}

/-- The exact tail sum over exponents `n ≥ L+1` for `q > 1`, as a finite sum
of per-pole geometric series.  This is the algebraic form of the Round-21
log-periodic cusp-tail identity with `L = ⌊d log_q T⌋`. -/
theorem pgl_tail_series_eq {q : ℝ} (hq : 1 < q) (d L : ℕ) :
    (∑' n : ℕ, pglA d q (n + L + 1)) =
      ∑ k : Fin (d - 1),
        pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (L + 2) /
          (1 - (q ^ (k.1 + 1))⁻¹) := by
  have hfun : (fun n : ℕ => pglA d q (n + L + 1)) =
      fun n => ∑ k : Fin (d - 1),
        pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2) := by
    funext n
    unfold pglA
    rw [if_neg (by omega)]
  rw [hfun]
  have hgeom : ∀ k : Fin (d - 1),
      Summable (fun n : ℕ =>
        pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2)) := by
    intro k
    have hval : 1 < q ^ (k.1 + 1) := one_lt_pow₀ hq (by omega)
    have hr0 : 0 ≤ (q ^ (k.1 + 1))⁻¹ := inv_nonneg.mpr (by linarith)
    have hr1 : (q ^ (k.1 + 1))⁻¹ < 1 := inv_lt_one_of_one_lt₀ hval
    have hpow : ∀ n : ℕ,
        ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2) =
          ((q ^ (k.1 + 1))⁻¹) ^ (L + 2) * ((q ^ (k.1 + 1))⁻¹) ^ n := by
      intro n
      rw [show n + L + 2 = (L + 2) + n by omega, pow_add]
    have hsum := (summable_geometric_of_lt_one hr0 hr1).mul_left
      (pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (L + 2))
    refine hsum.congr (fun n => ?_)
    rw [hpow n]
    ring
  rw [Summable.tsum_finsetSum (s := Finset.univ) (f := fun k n =>
    pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2))
    (fun k _ => hgeom k)]
  refine Finset.sum_congr rfl (fun k _ => ?_)
  have hval : 1 < q ^ (k.1 + 1) := one_lt_pow₀ hq (by omega)
  have hr0 : 0 ≤ (q ^ (k.1 + 1))⁻¹ := inv_nonneg.mpr (by linarith)
  have hr1 : (q ^ (k.1 + 1))⁻¹ < 1 := inv_lt_one_of_one_lt₀ hval
  have hpow : ∀ n : ℕ,
      ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2) =
        ((q ^ (k.1 + 1))⁻¹) ^ (L + 2) * ((q ^ (k.1 + 1))⁻¹) ^ n := by
    intro n
    rw [show n + L + 2 = (L + 2) + n by omega, pow_add]
  calc
    (∑' n : ℕ, pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (n + L + 2))
        = ∑' n : ℕ, pglCoeff d q k *
            (((q ^ (k.1 + 1))⁻¹) ^ (L + 2) * ((q ^ (k.1 + 1))⁻¹) ^ n) := by
          refine tsum_congr (fun n => ?_)
          rw [hpow n]
    _ = pglCoeff d q k * (((q ^ (k.1 + 1))⁻¹) ^ (L + 2) *
          ∑' n : ℕ, ((q ^ (k.1 + 1))⁻¹) ^ n) := by
          rw [← tsum_mul_left, ← tsum_mul_left]
    _ = pglCoeff d q k * ((q ^ (k.1 + 1))⁻¹) ^ (L + 2) /
          (1 - (q ^ (k.1 + 1))⁻¹) := by
          rw [tsum_geometric_of_lt_one hr0 hr1]
          field_simp [sub_ne_zero.mpr (ne_of_lt hr1)]

/-- The same tail, written in the Round-21 form
`∑_k c_k / (q^(k+1) (q^(k+1)-1)) * (q^(k+1))^{-L}`. -/
theorem pgl_tail_series_eq_formula (hq : 1 < q) (d L : ℕ) :
    (∑' n : ℕ, pglA d q (n + L + 1)) =
      ∑ k : Fin (d - 1),
        pglCoeff d q k /
          (q ^ (k.1 + 1) * (q ^ (k.1 + 1) - 1)) *
          ((q ^ (k.1 + 1))⁻¹) ^ L := by
  rw [pgl_tail_series_eq hq d L]
  refine Finset.sum_congr rfl (fun k _ => ?_)
  set v : ℝ := q ^ (k.1 + 1) with hv
  have hval : 1 < v := by rw [hv]; exact one_lt_pow₀ hq (by omega)
  have hv0 : v ≠ 0 := by linarith
  have hv1 : v - 1 ≠ 0 := by linarith
  have hinv : v⁻¹ ≠ 1 := by
    rw [Ne, inv_eq_one]; linarith
  have hden : 1 - v⁻¹ ≠ 0 := sub_ne_zero.mpr (Ne.symm hinv)
  change pglCoeff d q k * v⁻¹ ^ (L + 2) / (1 - v⁻¹) =
    pglCoeff d q k / (v * (v - 1)) * v⁻¹ ^ L
  field_simp [hv0, hv1, hden]
  have hp : (1 / v) ^ (L + 2) = (1 / v) ^ L * (1 / v) ^ 2 := by
    rw [pow_add]
  have hsq : v ^ 2 * (1 / v) ^ 2 = 1 := by
    rw [one_div, ← mul_pow, mul_inv_cancel₀ hv0, one_pow]
  rw [hp]
  calc
    pglCoeff d q k * v ^ 2 * ((1 / v) ^ L * (1 / v) ^ 2)
        = pglCoeff d q k * (v ^ 2 * (1 / v) ^ 2) * (1 / v) ^ L := by ring
    _ = pglCoeff d q k * 1 * (1 / v) ^ L := by rw [hsq]
    _ = pglCoeff d q k * (1 / v) ^ L := by ring

end CuspTail

section RealCoefficientValues

variable {K : Type*} [Field K]

lemma pglNum_zero_eq_one {d : ℕ} (hd : 0 < d) : pglNum d (0 : K) = 1 := by
  unfold pglNum
  rw [Finset.sum_eq_single 0]
  · simp
  · intro i _ hne
    have hi : 0 < i := Nat.pos_of_ne_zero hne
    exact zero_pow (Nat.ne_of_gt hi)
  · intro h
    exact absurd (Finset.mem_range.mpr hd) h

lemma prod_pole_pow {d : ℕ} (hd : 1 ≤ d) (q : K) :
    (∏ k : Fin (d - 1), q ^ (k.1 + 1)) = q ^ (d * (d - 1) / 2) := by
  rw [Fin.prod_univ_eq_prod_range (fun k : ℕ => q ^ (k + 1)) (d - 1)]
  rw [Finset.prod_pow_eq_pow_sum]
  congr 1
  have h := Finset.sum_range_succ' (fun k : ℕ => k) (d - 1)
  have hd' : (d - 1) + 1 = d := Nat.sub_add_cancel hd
  rw [hd'] at h
  rw [Finset.sum_range_id] at h
  simpa using h.symm

lemma pglQ_zero_eq (d : ℕ) (q : K) :
    pglQ d q 0 = ∏ k : Fin (d - 1), q ^ (k.1 + 1) := by
  simp [pglQ]

lemma pglDen_zero_eq {d : ℕ} (hd : 1 ≤ d) (q : K) :
    pglDen d q 0 = q ^ (d * (d - 1) / 2) * ((q ^ d - 1) * pglPfac d q) := by
  unfold pglDen
  rw [pglQ_zero_eq, prod_pole_pow hd q]
  ring

/-- The constant coefficient `A_d(0) = 1/|GL_d(F_q)|` in the rational model. -/
theorem pglA_zero_GL {d : ℕ} (hd : 1 ≤ d) {q : ℝ} (hq : 1 < q) :
    pglA d q 0 =
      1 / (q ^ (d * (d - 1) / 2) * ((q ^ d - 1) * pglPfac d q)) := by
  have hq0 : q ≠ 0 := by linarith
  have hv := pglPole_injective_real hq d
  have hB := pglB_ne_zero_real hd hq
  have hser := pgl_series_eq (K := ℝ) d hd q hq0 hv hB
  have hcoeff := congrArg (fun s : PowerSeries ℝ => PowerSeries.coeff 0 s) hser
  simp only at hcoeff
  rw [pglSeries_coeff_eq_A] at hcoeff
  rw [hcoeff]
  rw [PowerSeries.coeff_zero_eq_constantCoeff_apply]
  rw [map_mul, PowerSeries.constantCoeff_inv]
  have hnum : PowerSeries.constantCoeff ((pglNumPoly (K := ℝ) d) : PowerSeries ℝ) = 1 := by
    rw [Polynomial.constantCoeff_coe, coeff_zero_eq_eval_zero, pglNumPoly_eval]
    exact pglNum_zero_eq_one (by omega)
  have hden : PowerSeries.constantCoeff ((pglDenPoly (K := ℝ) d q) : PowerSeries ℝ) =
      pglDen d q 0 := by
    rw [Polynomial.constantCoeff_coe, coeff_zero_eq_eval_zero, pglDenPoly_eval]
  rw [hnum, hden, pglDen_zero_eq hd q, one_mul]
  field_simp

end RealCoefficientValues

section ExplicitLowRank

lemma pglNum_two (w : ℝ) : pglNum 2 w = 1 + w := by
  unfold pglNum; norm_num; ring

lemma pglPfac_two (q : ℝ) : pglPfac 2 q = q - 1 := by
  unfold pglPfac; norm_num

lemma pglPfac_three (q : ℝ) : pglPfac 3 q = (q - 1) * (q ^ 2 - 1) := by
  unfold pglPfac; norm_num [Finset.prod_range_succ]

lemma pglQ_two (q w : ℝ) : pglQ 2 q w = q - w := by
  unfold pglQ; simp

lemma pglQ_three (q w : ℝ) : pglQ 3 q w = (q - w) * (q ^ 2 - w) := by
  unfold pglQ; simp [Fin.prod_univ_two]

lemma pglNum_three (w : ℝ) : pglNum 3 w = 1 + w + w ^ 2 := by
  unfold pglNum
  rw [Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_succ]
  norm_num

lemma pglDen_two_eq (q w : ℝ) :
    pglDen 2 q w = (q - 1) ^ 2 * (q + 1) * (q - w) := by
  unfold pglDen
  rw [pglPfac_two, pglQ_two]
  ring

lemma pglDen_three_eq (q w : ℝ) :
    pglDen 3 q w =
      (q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1) * (q - w) * (q ^ 2 - w) := by
  unfold pglDen
  rw [pglPfac_three, pglQ_three]
  ring

/-- Explicit rank-two rational form matching the Round-21 simplified denominator. -/
theorem pglF_rank_two {q w : ℝ} :
    pglF 2 q w = (1 + w) / ((q - 1) ^ 2 * (q + 1) * (q - w)) := by
  unfold pglF
  rw [pglNum_two, pglDen_two_eq]

/-- Rank-two form directly matching the rational part of Catalog
`PGLQuotient.heightZeta_rank_two` with `w = q^(s/2)`. -/
theorem pglF_rank_two_catalog {q w : ℝ} (hq : 1 < q) (hw : w ≠ q) :
    pglF 2 q w = 1 / (q * (q - 1) * (q ^ 2 - 1)) +
      w / ((q - 1) ^ 2 * q * (q - w)) := by
  rw [pglF_rank_two]
  have hq0 : q ≠ 0 := by linarith
  have hq1 : q - 1 ≠ 0 := by linarith
  have hq2 : q ^ 2 - 1 ≠ 0 := by nlinarith
  have hq1' : q + 1 ≠ 0 := by linarith
  have hqw : q - w ≠ 0 := sub_ne_zero.mpr (Ne.symm hw)
  field_simp [hq0, hq1, hq2, hq1', hqw]
  ring

/-- Explicit rank-three rational form from the Round-21 output. -/
theorem pglF_rank_three {q w : ℝ} :
    pglF 3 q w = (1 + w + w ^ 2) /
      ((q - 1) ^ 3 * (q + 1) * (q ^ 2 + q + 1) * (q - w) * (q ^ 2 - w)) := by
  unfold pglF
  rw [pglNum_three, pglDen_three_eq]

end ExplicitLowRank

end RationalScale





