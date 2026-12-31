import Mathlib

/-!
# Algebraic core of the B₂ and G₂ seed-sum splitting theorem

This file formalizes the finite algebraic part of the seed-sum splitting
identity of Round 13 and Round 15.

For `B₂` (resp. `G₂`), an exponent vector `p` is mapped to `σ p` by the
prime-index linear self-similarity (`2` for `B₂`, `3` for `G₂`).  We prove:

* `σ` is an involution, preserves the total degree `D`, and satisfies
  `c p + c (σ p) = D` for the scaling degree `c p`;
* the corresponding root products satisfy the exact scaling identities
  `H_p(2u,v) = 2^(c p) H_{σp}(v,u)` and
  `H_p(3V,U) = 3^(c p) H_{σp}(U,V)`;
* the associated 2×2 linear system has determinant `1 - q^D`, giving the
  exact seed formula `P_p = (W_p - q^(c p) W_{σp}) / ((1-q^D) ζ(Ds))`;
* in the diagonal case `p = σp` and `D = 2c`, the local factor simplifies to
  `1 / (1 + q^c)`.

No analytic convergence or meromorphic continuation is formalized here.
-/

namespace RationalScale

/-! ## B₂: exponent vectors, involution, and root-product scaling -/

/-- Exponent vector `p = (p₁,p₂,p₃,p₄)` for the four `B₂` roots
`u, v, u+v, u+2v`. -/
structure B2Vec where
  p1 : ℕ
  p2 : ℕ
  p3 : ℕ
  p4 : ℕ
  deriving DecidableEq, Repr

/-- The `B₂` prime-index involution `σ_B(p) = (p₂,p₁,p₄,p₃)`. -/
def sigmaB (p : B2Vec) : B2Vec :=
  ⟨p.p2, p.p1, p.p4, p.p3⟩

/-- The total degree `D = p₁+p₂+p₃+p₄`. -/
def weightB (p : B2Vec) : ℕ := p.p1 + p.p2 + p.p3 + p.p4

/-- The scaling exponent `c = p₁+p₄` in `H_p(2u,v) = 2^c H_{σp}(v,u)`. -/
def cB (p : B2Vec) : ℕ := p.p1 + p.p4

@[simp] theorem sigmaB_sigmaB (p : B2Vec) : sigmaB (sigmaB p) = p := by
  cases p
  rfl

@[simp] theorem weightB_sigmaB (p : B2Vec) : weightB (sigmaB p) = weightB p := by
  cases p
  simp only [sigmaB, weightB]
  omega

theorem cB_add_cB_sigmaB (p : B2Vec) : cB p + cB (sigmaB p) = weightB p := by
  cases p
  simp only [sigmaB, cB, weightB]
  omega

theorem cB_le_weightB (p : B2Vec) : cB p ≤ weightB p := by
  cases p
  simp only [cB, weightB]
  omega

/-- The `B₂` root product `H_p(u,v) = u^{p₁} v^{p₂} (u+v)^{p₃} (u+2v)^{p₄}`. -/
def rootProdB (p : B2Vec) (u v : ℕ) : ℕ :=
  u ^ p.p1 * v ^ p.p2 * (u + v) ^ p.p3 * (u + 2 * v) ^ p.p4

/-- Exact `B₂` scaling identity: doubling the first coordinate and swapping
the two coordinates turns `H_p` into `H_{σ_B p}` times `2^{p₁+p₄}`. -/
theorem rootProdB_even (p : B2Vec) (u v : ℕ) :
    rootProdB p (2 * u) v = 2 ^ cB p * rootProdB (sigmaB p) v u := by
  unfold rootProdB sigmaB cB
  rw [show 2 * u + v = v + 2 * u by ring,
    show 2 * u + 2 * v = 2 * (u + v) by ring,
    show v + u = u + v by ring]
  simp only [mul_pow]
  rw [pow_add]
  ring

/-! ## G₂: exponent vectors, involution, and root-product scaling -/

/-- Exponent vector `p = (p₁,…,p₆)` for the six `G₂` roots
`d, n, d+n, d+2n, d+3n, 2d+3n`. -/
structure G2Vec where
  p1 : ℕ
  p2 : ℕ
  p3 : ℕ
  p4 : ℕ
  p5 : ℕ
  p6 : ℕ
  deriving DecidableEq, Repr

/-- The `G₂` prime-index involution
`σ_G(p) = (p₂,p₁,p₅,p₆,p₃,p₄)`. -/
def sigmaG (p : G2Vec) : G2Vec :=
  ⟨p.p2, p.p1, p.p5, p.p6, p.p3, p.p4⟩

/-- The total degree `D = Σ_{i=1}^6 p_i`. -/
def weightG (p : G2Vec) : ℕ := p.p1 + p.p2 + p.p3 + p.p4 + p.p5 + p.p6

/-- The scaling exponent `c = p₁+p₅+p₆` in the `G₂` identity. -/
def cG (p : G2Vec) : ℕ := p.p1 + p.p5 + p.p6

@[simp] theorem sigmaG_sigmaG (p : G2Vec) : sigmaG (sigmaG p) = p := by
  cases p
  rfl

@[simp] theorem weightG_sigmaG (p : G2Vec) : weightG (sigmaG p) = weightG p := by
  cases p
  simp only [sigmaG, weightG]
  omega

theorem cG_add_cG_sigmaG (p : G2Vec) : cG p + cG (sigmaG p) = weightG p := by
  cases p
  simp only [sigmaG, cG, weightG]
  omega

theorem cG_le_weightG (p : G2Vec) : cG p ≤ weightG p := by
  cases p
  simp only [cG, weightG]
  omega

/-- The `G₂` root product
`H_p(d,n) = d^{p₁} n^{p₂} (d+n)^{p₃} (d+2n)^{p₄}
(d+3n)^{p₅} (2d+3n)^{p₆}`. -/
def rootProdG (p : G2Vec) (d n : ℕ) : ℕ :=
  d ^ p.p1 * n ^ p.p2 * (d + n) ^ p.p3 * (d + 2 * n) ^ p.p4
    * (d + 3 * n) ^ p.p5 * (2 * d + 3 * n) ^ p.p6

/-- Exact `G₂` scaling identity: replacing `(d,n)` by `(3d,n)` and ordering
the roots as for `σ_G p` produces the factor `3^{p₁+p₅+p₆}`. -/
theorem rootProdG_scale (p : G2Vec) (d n : ℕ) :
    rootProdG p (3 * d) n = 3 ^ cG p * rootProdG (sigmaG p) n d := by
  unfold rootProdG sigmaG cG
  rw [show 3 * d + n = n + 3 * d by ring,
    show 3 * d + 2 * n = 2 * n + 3 * d by ring,
    show 3 * d + 3 * n = 3 * (d + n) by ring,
    show 2 * (3 * d) + 3 * n = 3 * (2 * d + n) by ring,
    show n + d = d + n by ring,
    show n + 2 * d = 2 * d + n by ring]
  simp only [mul_pow]
  rw [pow_add, pow_add]
  ring

/-! ## The 2×2 splitting algebra -/

/-- Solving the parity/congruence splitting system
`U = A + q^c B`, `V = B + q^(D-c) A` with `c ≤ D`:
the determinant is `1 - q^D`. -/
theorem seed_of_two_by_two {K : Type*} [Field K]
    (U V A B q : K) (c D : ℕ)
    (hD : q ^ D ≠ 1) (hc : c ≤ D)
    (hU : U = A + q ^ c * B)
    (hV : V = B + q ^ (D - c) * A) :
    A = (U - q ^ c * V) / (1 - q ^ D) := by
  have hqD : q ^ D = q ^ c * q ^ (D - c) := by
    rw [← pow_add, Nat.add_sub_cancel' hc]
  have hden : 1 - q ^ D ≠ 0 := by
    intro h
    apply hD
    linear_combination -h
  rw [eq_div_iff hden, hU, hV, hqD]
  ring

/-- The symmetric solution of the same 2×2 system for `B`. -/
theorem seed_of_two_by_two_other {K : Type*} [Field K]
    (U V A B q : K) (c D : ℕ)
    (hD : q ^ D ≠ 1) (hc : c ≤ D)
    (hU : U = A + q ^ c * B)
    (hV : V = B + q ^ (D - c) * A) :
    B = (V - q ^ (D - c) * U) / (1 - q ^ D) := by
  have hqD : q ^ D = q ^ c * q ^ (D - c) := by
    rw [← pow_add, Nat.add_sub_cancel' hc]
  have hden : 1 - q ^ D ≠ 0 := by
    intro h
    apply hD
    linear_combination -h
  rw [eq_div_iff hden, hU, hV, hqD]
  ring

/-- In the diagonal case `D = 2c`, the seed numerator has a factor
`1 - q^c` which cancels against `1 - q^D = (1-q^c)(1+q^c)`. -/
theorem diagonal_seed_factor {K : Type*} [Field K]
    (x : K) (h1 : 1 - x ≠ 0) (h2 : 1 + x ≠ 0) :
    (1 - x) / (1 - x ^ 2) = 1 / (1 + x) := by
  rw [show 1 - x ^ 2 = (1 - x) * (1 + x) by ring]
  field_simp [h1, h2]

/-- Diagonal seed quotient: when `W = W_{σp}` and `D = 2c`,
`(W - q^c W) / ((1-q^(2c)) z) = W / ((1+q^c) z)`. -/
theorem diagonal_seed_value {K : Type*} [Field K]
    (W q z : K) (c : ℕ) (hx1 : 1 - q ^ c ≠ 0) (hx2 : 1 + q ^ c ≠ 0)
    (hz : z ≠ 0) :
    (W - q ^ c * W) / ((1 - q ^ (2 * c)) * z) =
      W / ((1 + q ^ c) * z) := by
  have h2c : q ^ (2 * c) = (q ^ c) ^ 2 := by
    rw [show 2 * c = c + c by omega, pow_add, pow_two]
  rw [h2c]
  have hnum : W - q ^ c * W = W * (1 - q ^ c) := by ring
  rw [hnum]
  have hden : 1 - (q ^ c) ^ 2 = (1 - q ^ c) * (1 + q ^ c) := by ring
  rw [hden]
  field_simp [hx1, hx2, hz]

end RationalScale
