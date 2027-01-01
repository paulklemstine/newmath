import Mathlib

theorem solution (τ : UpperHalfPlane) :
    jacobiTheta ((ModularGroup.S • τ : UpperHalfPlane) : ℂ) = (-Complex.I * τ) ^ (1 / 2 : ℂ) * jacobiTheta τ :=
  jacobiTheta_S_smul τ
