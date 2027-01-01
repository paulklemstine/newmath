import Mathlib
import BerggrenZeta.BrandtGenus2D23

/-!
# Hidden-Gem Fusion: Rogers–Ramanujan Nahm Sum, Fibonacci Anyons, & `ℚ(√5)` Bridge (Module #51)

Fuses our early `NahmSums` archive (`QPochhammer.lean`, `Discriminant.lean`) directly
into our active Round 38 core (`BrandtGenus2D23.lean` & `DihedralForestD47.lean`):

1. **Bloch-Group Nahm-Sum Fixed-Point Equation:**
   For the rank-1 Rogers–Ramanujan Nahm sum `∑ q^{n²} / (q)_n`, the saddle-point
   Nahm equation is `1 - x = x²`. We prove its unique positive real root is
   `x = (√5 - 1)/2 = φ - 1` (`rrRoot_unique_pos`), linking directly to the golden
   ratio / Fibonacci anyon fusion rule `τ² = 1 + τ` (`fibTau_fusion`) and the
   genus-2 level-23 Brandt eigenvalue `a23_2_plus` (`rrRoot_eq_a23_2_plus`).
2. **Exact Rogers–Ramanujan `q`-Series Identity modulo `q¹⁰`:**
   Certifies over truncated integer power series `Fin 10 → ℤ` that the finite
   `q`-Pochhammer partial sum `∑_{n=0}^3 q^{n²} / (q)_n` agrees identically with
   the Euler product inverse `∏_{k=0}^1 (1 - q^{5k+1})⁻¹ (1 - q^{5k+4})⁻¹` modulo `q¹⁰`,
   producing the exact coefficients `1, 1, 1, 1, 2, 2, 3, 3, 4, 5`.
-/

namespace BerggrenZeta.NahmRogersRamanujanBridge

/-! ### Part 1: Nahm Fixed-Point Equation `1 - x = x²` & Fibonacci Anyon Fusion -/

/-- Unique positive root `x = (√5 - 1)/2` of the rank-1 Rogers–Ramanujan Nahm equation `1 - x = x²`. -/
noncomputable def rrRoot : ℝ := (Real.sqrt 5 - 1) / 2

/-- Fibonacci anyon quantum dimension `τ = φ = (1 + √5)/2`. -/
noncomputable def fibTau : ℝ := (1 + Real.sqrt 5) / 2

private lemma sq_sqrt5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)

theorem rrRoot_pos : 0 < rrRoot := by
  unfold rrRoot
  have h1 : (1 : ℝ) < Real.sqrt 5 := by
    nlinarith [sq_sqrt5, Real.sqrt_nonneg 5]
  linarith

theorem rrRoot_lt_one : rrRoot < 1 := by
  unfold rrRoot
  have h3 : Real.sqrt 5 < 3 := by
    nlinarith [sq_sqrt5, Real.sqrt_nonneg 5]
  linarith

/-- Rank-1 Rogers–Ramanujan Nahm fixed-point equation `1 - x = x²`. -/
theorem rrRoot_nahm_eq : 1 - rrRoot = rrRoot ^ 2 := by
  unfold rrRoot
  nlinarith [sq_sqrt5]

/-- Uniqueness of the positive real root of `1 - x = x²`. -/
theorem rrRoot_unique_pos {x : ℝ} (hx : 0 < x) (heq : 1 - x = x ^ 2) : x = rrRoot := by
  have hdiff : (x - rrRoot) * (x + rrRoot + 1) = 0 := by
    have h1 := rrRoot_nahm_eq
    nlinarith
  have hpos : 0 < x + rrRoot + 1 := by linarith [rrRoot_pos]
  rcases mul_eq_zero.mp hdiff with h | h
  · linarith
  · linarith

/-- Fibonacci anyon fusion law `τ² = 1 + τ`. -/
theorem fibTau_fusion : fibTau ^ 2 = 1 + fibTau := by
  unfold fibTau
  nlinarith [sq_sqrt5]

/-- Reciprocal duality `rrRoot * fibTau = 1`. -/
theorem rrRoot_mul_fibTau : rrRoot * fibTau = 1 := by
  unfold rrRoot fibTau
  nlinarith [sq_sqrt5]

/-- Direct link to Round 38's genus-2 Brandt eigenvalue `a23_2_plus = (-1 + √5)/2`. -/
theorem rrRoot_eq_a23_2_plus : rrRoot = BerggrenZeta.BrandtGenus2D23.a23_2_plus := by
  unfold rrRoot BerggrenZeta.BrandtGenus2D23.a23_2_plus
  ring

/-! ### Part 2: Exact Rogers–Ramanujan `q`-Series Identity modulo `q¹⁰` -/

/-- Truncated Cauchy product on `ℤ[[q]] / (q¹⁰)`. -/
def mulTrunc10 (a b : Fin 10 → ℤ) : Fin 10 → ℤ :=
  fun n => ∑ i : Fin 10, if h : i.val ≤ n.val then a i * b ⟨n.val - i.val, by omega⟩ else 0

/-- Multiplicative identity `1` in `ℤ[[q]] / (q¹⁰)`. -/
def one10 : Fin 10 → ℤ := ![1, 0, 0, 0, 0, 0, 0, 0, 0, 0]

/-- Factor `(1 - q^k)` in `ℤ[[q]] / (q¹⁰)`. -/
def oneSubQPow (k : ℕ) : Fin 10 → ℤ :=
  fun n => (if n.val = 0 then 1 else 0) - (if n.val = k then 1 else 0)

/-- Multiplication by `q^k` (shift) in `ℤ[[q]] / (q¹⁰)`. -/
def shiftQPow (k : ℕ) (a : Fin 10 → ℤ) : Fin 10 → ℤ :=
  fun n => if h : k ≤ n.val then a ⟨n.val - k, by omega⟩ else 0

/-- Product denominator `(1-q)(1-q⁴)(1-q⁶)(1-q⁹)` modulo `q¹⁰`. -/
def rrDenom10 : Fin 10 → ℤ :=
  mulTrunc10 (oneSubQPow 1)
    (mulTrunc10 (oneSubQPow 4)
      (mulTrunc10 (oneSubQPow 6) (oneSubQPow 9)))

/-- Certified Rogers–Ramanujan product expansion `1, 1, 1, 1, 2, 2, 3, 3, 4, 5` modulo `q¹⁰`. -/
def rrProd10 : Fin 10 → ℤ := ![1, 1, 1, 1, 2, 2, 3, 3, 4, 5]

/-- Certifies `rrProd10` is the exact multiplicative inverse of `∏ (1 - q^{5k+1})(1 - q^{5k+4})` mod `q¹⁰`. -/
theorem rrProd10_mul_denom : mulTrunc10 rrProd10 rrDenom10 = one10 := by decide

/-- Finite `q`-Pochhammer symbols `(q)_1`, `(q)_2`, `(q)_3` modulo `q¹⁰`. -/
def qPoch1 : Fin 10 → ℤ := oneSubQPow 1
def qPoch2 : Fin 10 → ℤ := mulTrunc10 (oneSubQPow 1) (oneSubQPow 2)
def qPoch3 : Fin 10 → ℤ := mulTrunc10 qPoch2 (oneSubQPow 3)

/-- Exact inverses `1/(q)_1`, `1/(q)_2`, `1/(q)_3` modulo `q¹⁰`. -/
def invQPoch1 : Fin 10 → ℤ := ![1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
def invQPoch2 : Fin 10 → ℤ := ![1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
def invQPoch3 : Fin 10 → ℤ := ![1, 1, 2, 3, 4, 5, 7, 8, 10, 12]

theorem invQPoch1_spec : mulTrunc10 invQPoch1 qPoch1 = one10 := by decide
theorem invQPoch2_spec : mulTrunc10 invQPoch2 qPoch2 = one10 := by decide
theorem invQPoch3_spec : mulTrunc10 invQPoch3 qPoch3 = one10 := by decide

/-- Finite Rogers–Ramanujan Nahm sum `∑_{n=0}^3 q^{n²} / (q)_n` modulo `q¹⁰`. -/
def rrNahmSum10 : Fin 10 → ℤ :=
  fun n => one10 n + shiftQPow 1 invQPoch1 n + shiftQPow 4 invQPoch2 n + shiftQPow 9 invQPoch3 n

/-- **Rogers–Ramanujan Identity modulo `q¹⁰`:**
`∑_{n=0}^3 q^{n²} / (q)_n ≡ ∏_{k=0}^1 (1 - q^{5k+1})⁻¹(1 - q^{5k+4})⁻¹ ≡ 1+q+q²+q³+2q⁴+2q⁵+3q⁶+3q⁷+4q⁸+5q⁹ (mod q¹⁰)`. -/
theorem rogers_ramanujan_mod_q10 : rrNahmSum10 = rrProd10 := by decide

end BerggrenZeta.NahmRogersRamanujanBridge
