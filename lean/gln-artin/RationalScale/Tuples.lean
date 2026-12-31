import RationalScale.Seed

/-!
# Arbitrary exponent tuples and finite truncation identities

This file packages the `B₂`/`G₂` exponent data as functions `Fin 4 → ℕ` and
`Fin 6 → ℕ`, proves the same exact root-product scaling identities directly
for these tuples, and derives finite-box truncation corollaries.

It also proves an abstract finite splitting lemma: on any finite index type
with an involution `σ` and a degree function `c` satisfying
`c i + c (σ i) = D`, any pair of functions `W, P` satisfying
`W i = P i + q ^ (c i) * P (σ i)` is solved by the usual determinant
`1 - q ^ D`.  This is the purely algebraic content of the parity/congruence
splitting step, independent of analytic convergence.
-/

namespace RationalScale

/-! ## `Fin`-indexed exponent tuples for `B₂` -/

/-- `B₂` exponent tuple `p : Fin 4 → ℕ`. -/
abbrev B2Tuple := Fin 4 → ℕ

/-- `G₂` exponent tuple `p : Fin 6 → ℕ`. -/
abbrev G2Tuple := Fin 6 → ℕ

/-- The `B₂` involution on tuples: `p ↦ (p₁, p₀, p₃, p₂)`. -/
def sigmaBFin (p : B2Tuple) : B2Tuple
  | 0 => p 1
  | 1 => p 0
  | 2 => p 3
  | 3 => p 2

/-- The `G₂` involution on tuples:
`p ↦ (p₁, p₀, p₄, p₅, p₂, p₃)`. -/
def sigmaGFin (p : G2Tuple) : G2Tuple
  | 0 => p 1
  | 1 => p 0
  | 2 => p 4
  | 3 => p 5
  | 4 => p 2
  | 5 => p 3

/-- Total `B₂` degree `D = Σ p_i`. -/
def weightBFin (p : B2Tuple) : ℕ := p 0 + p 1 + p 2 + p 3

/-- `B₂` scaling exponent `c = p₀ + p₃`. -/
def cBFin (p : B2Tuple) : ℕ := p 0 + p 3

/-- Total `G₂` degree `D = Σ p_i`. -/
def weightGFin (p : G2Tuple) : ℕ :=
  p 0 + p 1 + p 2 + p 3 + p 4 + p 5

/-- `G₂` scaling exponent `c = p₀ + p₄ + p₅`. -/
def cGFin (p : G2Tuple) : ℕ := p 0 + p 4 + p 5

@[simp] theorem sigmaBFin_sigmaBFin (p : B2Tuple) :
    sigmaBFin (sigmaBFin p) = p := by
  funext i
  fin_cases i <;> simp [sigmaBFin]

@[simp] theorem sigmaGFin_sigmaGFin (p : G2Tuple) :
    sigmaGFin (sigmaGFin p) = p := by
  funext i
  fin_cases i <;> simp [sigmaGFin]

theorem weightBFin_sigmaBFin (p : B2Tuple) :
    weightBFin (sigmaBFin p) = weightBFin p := by
  simp only [sigmaBFin, weightBFin]
  omega

theorem weightGFin_sigmaGFin (p : G2Tuple) :
    weightGFin (sigmaGFin p) = weightGFin p := by
  simp only [sigmaGFin, weightGFin]
  omega

theorem cBFin_add_cBFin_sigmaBFin (p : B2Tuple) :
    cBFin p + cBFin (sigmaBFin p) = weightBFin p := by
  simp only [sigmaBFin, cBFin, weightBFin]
  omega

theorem cGFin_add_cGFin_sigmaGFin (p : G2Tuple) :
    cGFin p + cGFin (sigmaGFin p) = weightGFin p := by
  simp only [sigmaGFin, cGFin, weightGFin]
  omega

/-- The `B₂` root product for a `Fin 4` exponent tuple. -/
def rootProdBFin (p : B2Tuple) (u v : ℕ) : ℕ :=
  u ^ p 0 * v ^ p 1 * (u + v) ^ p 2 * (u + 2 * v) ^ p 3

/-- The `G₂` root product for a `Fin 6` exponent tuple. -/
def rootProdGFin (p : G2Tuple) (d n : ℕ) : ℕ :=
  d ^ p 0 * n ^ p 1 * (d + n) ^ p 2 * (d + 2 * n) ^ p 3
    * (d + 3 * n) ^ p 4 * (2 * d + 3 * n) ^ p 5

/-- Exact `B₂` scaling identity for `Fin 4` tuples. -/
theorem rootProdBFin_even (p : B2Tuple) (u v : ℕ) :
    rootProdBFin p (2 * u) v =
      2 ^ cBFin p * rootProdBFin (sigmaBFin p) v u := by
  simp only [rootProdBFin, sigmaBFin, cBFin]
  rw [show 2 * u + v = v + 2 * u by ring,
    show 2 * u + 2 * v = 2 * (u + v) by ring,
    show v + u = u + v by ring]
  simp only [mul_pow]
  rw [pow_add]
  ring

/-- Exact `G₂` scaling identity for `Fin 6` tuples. -/
theorem rootProdGFin_scale (p : G2Tuple) (d n : ℕ) :
    rootProdGFin p (3 * d) n =
      3 ^ cGFin p * rootProdGFin (sigmaGFin p) n d := by
  simp only [rootProdGFin, sigmaGFin, cGFin]
  rw [show 3 * d + n = n + 3 * d by ring,
    show 3 * d + 2 * n = 2 * n + 3 * d by ring,
    show 3 * d + 3 * n = 3 * (d + n) by ring,
    show 2 * (3 * d) + 3 * n = 3 * (2 * d + n) by ring,
    show n + d = d + n by ring,
    show n + 2 * d = 2 * d + n by ring]
  simp only [mul_pow]
  rw [pow_add, pow_add]
  ring

/-! ## Relation with the structure-based API in `Seed.lean` -/

/-- Convert a `Fin 4` tuple to the structure `B2Vec`. -/
def B2Tuple.toVec (p : B2Tuple) : B2Vec :=
  ⟨p 0, p 1, p 2, p 3⟩

/-- Convert a `Fin 6` tuple to the structure `G2Vec`. -/
def G2Tuple.toVec (p : G2Tuple) : G2Vec :=
  ⟨p 0, p 1, p 2, p 3, p 4, p 5⟩

@[simp] theorem rootProdBFin_eq_rootProdB (p : B2Tuple) (u v : ℕ) :
    rootProdBFin p u v = rootProdB p.toVec u v := by
  simp [rootProdBFin, rootProdB, B2Tuple.toVec]

@[simp] theorem rootProdGFin_eq_rootProdG (p : G2Tuple) (d n : ℕ) :
    rootProdGFin p d n = rootProdG p.toVec d n := by
  simp [rootProdGFin, rootProdG, G2Tuple.toVec]

@[simp] theorem sigmaBFin_toVec (p : B2Tuple) :
    (sigmaBFin p).toVec = sigmaB (p.toVec) := by
  simp [sigmaBFin, B2Tuple.toVec, sigmaB]

@[simp] theorem sigmaGFin_toVec (p : G2Tuple) :
    (sigmaGFin p).toVec = sigmaG (p.toVec) := by
  simp [sigmaGFin, G2Tuple.toVec, sigmaG]

@[simp] theorem cBFin_eq_cB (p : B2Tuple) :
    cBFin p = cB p.toVec := by
  simp [cBFin, cB, B2Tuple.toVec]

@[simp] theorem cGFin_eq_cG (p : G2Tuple) :
    cGFin p = cG p.toVec := by
  simp [cGFin, cG, G2Tuple.toVec]

/-! ## Finite-box truncation corollaries -/

/-- A finite `N × M` box sum of `B₂` root products. -/
def boxSumB (p : B2Tuple) (N M : ℕ) : ℕ :=
  ∑ u ∈ Finset.range N, ∑ v ∈ Finset.range M, rootProdBFin p u v

/-- A finite `N × M` box sum of `G₂` root products. -/
def boxSumG (p : G2Tuple) (N M : ℕ) : ℕ :=
  ∑ d ∈ Finset.range N, ∑ n ∈ Finset.range M, rootProdGFin p d n

/-- Finite `B₂` parity-splitting identity on a truncated box: the sum over
`u = 2u'` equals `2^c` times the `σ`-partner box sum with the two coordinate
ranges interchanged. -/
theorem boxSumB_even (p : B2Tuple) (N M : ℕ) :
    (∑ u' ∈ Finset.range N, ∑ v ∈ Finset.range M,
        rootProdBFin p (2 * u') v)
      = 2 ^ cBFin p * boxSumB (sigmaBFin p) M N := by
  unfold boxSumB
  simp_rw [rootProdBFin_even]
  rw [Finset.sum_comm]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro v hv
  rw [Finset.mul_sum]

/-- Finite `G₂` congruence-splitting identity on a truncated box: the sum over
`d = 3v'` equals `3^c` times the `σ`-partner box sum with the two coordinate
ranges interchanged. -/
theorem boxSumG_scale (p : G2Tuple) (N M : ℕ) :
    (∑ v' ∈ Finset.range N, ∑ n ∈ Finset.range M,
        rootProdGFin p (3 * v') n)
      = 3 ^ cGFin p * boxSumG (sigmaGFin p) M N := by
  unfold boxSumG
  simp_rw [rootProdGFin_scale]
  rw [Finset.sum_comm]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro n hn
  rw [Finset.mul_sum]

/-! ## Abstract finite splitting algebra -/

/-- Finite splitting lemma: if `σ` is an involution and the degree function
satisfies `c i + c (σ i) = D`, then from the coupled equations
`W i = P i + q^(c i) P (σ i)` one solves for `P i` with denominator
`1 - q^D`. -/
theorem seed_of_finite_splitting {K : Type*} [Field K] {ι : Type*}
    (σ : ι → ι) (hσ : Function.Involutive σ) (c : ι → ℕ) (D : ℕ)
    (hdeg : ∀ i, c i + c (σ i) = D)
    (W P : ι → K) (q : K) (hq : q ^ D ≠ 1)
    (hW : ∀ i, W i = P i + q ^ (c i) * P (σ i))
    (i : ι) :
    P i = (W i - q ^ (c i) * W (σ i)) / (1 - q ^ D) := by
  have hden : 1 - q ^ D ≠ 0 := by
    intro h
    apply hq
    linear_combination -h
  have hqD : q ^ D = q ^ (c i) * q ^ (c (σ i)) := by
    rw [← pow_add, hdeg i]
  rw [eq_div_iff hden, hW i, hW (σ i), hσ i, hqD]
  ring

end RationalScale
