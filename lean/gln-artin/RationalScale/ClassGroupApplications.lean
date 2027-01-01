import RationalScale.NumberFieldClassGroup

/-!
# Class-group application wrappers: ray classes and function fields

The finite-abelian character theorem of `GroupRingGeneral.lean` is uniform in
the finite abelian group.  In particular:

* a **ray class group** `Cl_𝔪` modulo a modulus `𝔪` is just another finite
  abelian group, so all convolution/inversion formulas hold verbatim with the
  modulus carried as an explicit parameter;
* a **function-field class group** `Pic⁰(C)(F_q)` is likewise just another
  finite abelian group, and the same inversion identity gives `P_0` from the
  character ratios.

The wrappers below record these specializations explicitly and keep the
modulus/curve data in the statement without adding any arithmetic hypothesis.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

section RayClass

variable {M : Type*} (𝔪 : M)
variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

/-- Ray-class convolution: the same group-ring convolution, with the modulus
`𝔪` carried as an explicit (algebraically inert) parameter. -/
def rayClassConv (_𝔪 : M) (f g : G → ℂ) : G → ℂ := gconv f g

omit [DecidableEq G] in
/-- Character convolution theorem for a ray class group. -/
theorem rayClass_convolution_theorem (f g : G → ℂ) (χ : AddChar G ℂ) :
    fourier (rayClassConv 𝔪 f g) χ = fourier f χ * fourier g χ :=
  fourier_gconv f g χ

/-- Pointwise character/Möbius inversion on a ray class group modulo `𝔪`. -/
theorem rayClass_character_inversion_apply
    (ζ Q P : G → ℂ)
    (hQ : Q = rayClassConv 𝔪 ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0)
    (i : G) :
    P i = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, χ (-i) * (fourier Q χ / fourier ζ χ) :=
  seed_character_inversion_general_apply ζ Q P hQ hζ i

/-- Central ray-class inversion formula
`P_0 = (1/|Cl_𝔪|) ∑_χ Q̂(χ)/ζ̂(χ)`. -/
theorem rayClass_character_inversion
    (ζ Q P : G → ℂ)
    (hQ : Q = rayClassConv 𝔪 ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0) :
    P 0 = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, fourier Q χ / fourier ζ χ :=
  seed_character_inversion_general ζ Q P hQ hζ

/-- Ray-class version of the coefficient-level ideal-pair convolution
equivalence (the modulus does not change the finite-group algebra). -/
theorem rayClass_convolution_iff_twisted
    (zeta P Q : G → ℕ → ℂ) :
    (∀ k n, Q k n = idealPairR zeta P k n) ↔
      (∀ χ n, twisted Q χ n =
        dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n) :=
  idealPair_convolution_iff_twisted zeta P Q

end RayClass

section FunctionFieldClassGroup

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

/-- Function-field class-group inversion wrapper: for
`Cl = Pic⁰(C)(F_q)`, the same formula recovers the primitive class-`0`
series `P_0` from the class-indexed convolution data `Q = ζ * P`. -/
theorem functionField_classGroup_inversion
    (ζ Q P : G → ℂ)
    (hQ : Q = gconv ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0) :
    P 0 = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, fourier Q χ / fourier ζ χ :=
  seed_character_inversion_general ζ Q P hQ hζ

/-- Function-field ray-class wrapper: the same theorem with a modulus `𝔪`. -/
theorem functionField_rayClass_inversion
    {M : Type*} (𝔪 : M)
    (ζ Q P : G → ℂ)
    (hQ : Q = rayClassConv 𝔪 ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0) :
    P 0 = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, fourier Q χ / fourier ζ χ :=
  rayClass_character_inversion 𝔪 ζ Q P hQ hζ

end FunctionFieldClassGroup

end

end RationalScale
