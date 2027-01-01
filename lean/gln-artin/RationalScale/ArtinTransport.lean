import RationalScale.FormalLSeries

/-!
# Abstract Artin transport of class-group characters and L-series

For a number field `K` with Hilbert class field `H`, Artin reciprocity gives a
canonical isomorphism

```
Gal(H/K) ≃* Cl(𝒪_K).
```

This file isolates the algebraic content of that datum as an equivalence
`artin : Gal ≃* Multiplicative C` from a (not necessarily commutative) group
`Gal` of Galois automorphisms to the multiplicatively written class group
`Multiplicative C`, where the class group itself is used additively (`C`).

On this interface we prove:

* transport of additive class-group characters `AddChar C ℂ` to multiplicative
  Galois characters `Gal →* ℂ`, and pullback in the other direction
  (`transportChar`, `pullbackChar`, inverse laws and bijectivity);
* transport of the class-group L-series: the class L-series attached to `χ`
  equals the (unramified) Artin L-series attached to the transported Galois
  character (`galoisL_transportChar`);
* character orthogonality and recovery of partial zeta coefficients both on
  the class side and on the Galois side (`classL_orthogonality`,
  `galoisL_orthogonality`, `classL_recovery`, `galoisL_recovery`);
* transport of the formal ideal-pair inversion theorem, so the recovered
  class `L`-function transported to `Gal(H/K)` agrees with the recovered
  Galois-side L-function, and the class-`0` primitive series is recovered
  (`artin_formalL_recovery`, `artin_P0_recovery`).

No arithmetic construction of `H` or proof of Artin reciprocity is asserted
here.  The concrete instantiation from the bundled Hilbert-class-field datum
`IsHilbertClassField` (copied read-only from the Catalog) is in
`ConcreteArtin.lean`; the global existence theorem of class field theory
(`ClassFieldTheory.existence_theorem` in `gln`, not importable here because of
the toolchain/import-language mismatch) is the missing arithmetic input that
would produce the datum for an arbitrary number field.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

/-- Abstract Artin transport datum: an isomorphism between a group of Galois
automorphisms and a (multiplicatively written) ideal class group.  The class
group is represented additively as `C`, so the Artin map lands in
`Multiplicative C`. -/
structure ArtinTransport (C Gal : Type*) [AddCommGroup C] [Group Gal] where
  /-- The Artin reciprocity isomorphism `Gal ≃* Cl`. -/
  artin : Gal ≃* Multiplicative C

namespace ArtinTransport

variable {C Gal : Type*} [AddCommGroup C] [Fintype C]
  [Group Gal] [Fintype Gal]

/-- Transport a class-group character to a multiplicative Galois character
along the Artin map. -/
def transportChar (e : ArtinTransport C Gal) (χ : AddChar C ℂ) : Gal →* ℂ :=
  χ.toMonoidHom.comp e.artin.toMonoidHom

/-- Pull back a Galois character to a class-group character along inverse
Artin reciprocity. -/
def pullbackChar (e : ArtinTransport C Gal) (ρ : Gal →* ℂ) : AddChar C ℂ :=
  AddChar.toMonoidHomEquiv.symm (ρ.comp e.artin.symm.toMonoidHom)

omit [Fintype C] [Fintype Gal] in
@[simp] lemma transportChar_apply (e : ArtinTransport C Gal)
    (χ : AddChar C ℂ) (σ : Gal) :
    transportChar e χ σ = χ (Multiplicative.toAdd (e.artin σ)) := rfl

omit [Fintype C] [Fintype Gal] in
@[simp] lemma pullbackChar_apply (e : ArtinTransport C Gal)
    (ρ : Gal →* ℂ) (c : C) :
    pullbackChar e ρ c = ρ (e.artin.symm (Multiplicative.ofAdd c)) := rfl

omit [Fintype C] [Fintype Gal] in
lemma transportChar_pullbackChar (e : ArtinTransport C Gal)
    (ρ : Gal →* ℂ) :
    transportChar e (pullbackChar e ρ) = ρ := by
  ext σ
  simp [transportChar_apply, pullbackChar_apply]

omit [Fintype C] [Fintype Gal] in
lemma pullbackChar_transportChar (e : ArtinTransport C Gal)
    (χ : AddChar C ℂ) :
    pullbackChar e (transportChar e χ) = χ := by
  ext c
  simp [transportChar_apply, pullbackChar_apply]

/-- The character dictionary is an equivalence. -/
def transportCharEquiv (e : ArtinTransport C Gal) :
    AddChar C ℂ ≃ (Gal →* ℂ) where
  toFun := transportChar e
  invFun := pullbackChar e
  left_inv := pullbackChar_transportChar e
  right_inv := transportChar_pullbackChar e

omit [Fintype C] [Fintype Gal] in
lemma transportChar_bijective (e : ArtinTransport C Gal) :
    Function.Bijective (transportChar e) :=
  (transportCharEquiv e).bijective

/-- The Artin isomorphism preserves the cardinality of the group. -/
theorem card_eq (e : ArtinTransport C Gal) :
    Fintype.card Gal = Fintype.card C := by
  calc
    Fintype.card Gal = Fintype.card (Multiplicative C) :=
      Fintype.card_congr e.artin.toEquiv
    _ = Fintype.card C := Fintype.card_congr Multiplicative.toAdd

/-- Class-group L-series coefficients `L(s, χ) = ∑_k χ(k) ζ_k(s)`. -/
def classL (zeta : C → ℕ → ℂ) (χ : AddChar C ℂ) : ℕ → ℂ :=
  twisted zeta χ

/-- Artin L-series coefficients of the unramified Galois character `ρ` of
`Gal(H/K)`, expressed via the Artin map on class-group partial zeta data. -/
def galoisL (e : ArtinTransport C Gal) (zeta : C → ℕ → ℂ)
    (ρ : Gal →* ℂ) : ℕ → ℂ :=
  fun n => ∑ σ : Gal, ρ σ * zeta (Multiplicative.toAdd (e.artin σ)) n

/-- **Artin transport of L-series**: transporting a class character `χ` to
`ρ = χ ∘ artin` identifies the class-group L-series `L(s, χ)` with the
unramified Artin L-series of `ρ`. -/
theorem galoisL_transportChar (e : ArtinTransport C Gal)
    (zeta : C → ℕ → ℂ) (χ : AddChar C ℂ) :
    galoisL e zeta (transportChar e χ) = classL zeta χ := by
  funext n
  unfold galoisL classL twisted
  trans ∑ x : Multiplicative C,
      χ.toMonoidHom x * zeta (Multiplicative.toAdd x) n
  · exact Fintype.sum_equiv e.artin.toEquiv
      (fun σ : Gal => transportChar e χ σ *
        zeta (Multiplicative.toAdd (e.artin σ)) n)
      (fun x : Multiplicative C =>
        χ.toMonoidHom x * zeta (Multiplicative.toAdd x) n)
      (by intro σ; rfl)
  · refine Fintype.sum_equiv Multiplicative.toAdd
      (fun x : Multiplicative C =>
        χ.toMonoidHom x * zeta (Multiplicative.toAdd x) n)
      (fun c : C => χ c * zeta c n) ?_
    intro x
    simp [AddChar.toMonoidHom_apply]

lemma classL_pullbackChar (e : ArtinTransport C Gal)
    (zeta : C → ℕ → ℂ) (ρ : Gal →* ℂ) :
    classL zeta (pullbackChar e ρ) = galoisL e zeta ρ := by
  funext n
  unfold galoisL classL twisted
  trans ∑ x : Multiplicative C,
      ρ (e.artin.symm x) * zeta (Multiplicative.toAdd x) n
  · refine Fintype.sum_equiv Multiplicative.ofAdd
      (fun c : C => pullbackChar e ρ c * zeta c n)
      (fun x : Multiplicative C =>
        ρ (e.artin.symm x) * zeta (Multiplicative.toAdd x) n) ?_
    intro c
    simp [pullbackChar_apply]
  · exact Fintype.sum_equiv e.artin.symm.toEquiv
      (fun x : Multiplicative C =>
        ρ (e.artin.symm x) * zeta (Multiplicative.toAdd x) n)
      (fun σ : Gal =>
        ρ σ * zeta (Multiplicative.toAdd (e.artin σ)) n)
      (by intro x; simp)

/-- Character orthogonality on the class group: the twisted L-coefficients
recover the partial zeta coefficient `ζ_k(n)`. -/
theorem classL_orthogonality (zeta : C → ℕ → ℂ) (k : C) (n : ℕ) :
    (∑ χ : AddChar C ℂ, χ (-k) * classL zeta χ n) =
      (Fintype.card C : ℂ) * zeta k n := by
  classical
  have hinv := fourier_inversion (fun c : C => zeta c n) k
  have hcard : (Fintype.card C : ℂ) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  have hfourier : ∀ χ : AddChar C ℂ,
      fourier (fun c : C => zeta c n) χ = classL zeta χ n := by
    intro χ
    rfl
  calc
    (∑ χ : AddChar C ℂ, χ (-k) * classL zeta χ n)
        = (Fintype.card C : ℂ) *
            ((Fintype.card C : ℂ)⁻¹ *
              ∑ χ : AddChar C ℂ, χ (-k) * classL zeta χ n) := by
          rw [← mul_assoc, mul_inv_cancel₀ hcard, one_mul]
    _ = (Fintype.card C : ℂ) * zeta k n := by
          congr 1
          have hsum : (∑ χ : AddChar C ℂ, χ (-k) * classL zeta χ n) =
              ∑ χ : AddChar C ℂ,
                χ (-k) * fourier (fun c : C => zeta c n) χ := by
            apply Finset.sum_congr rfl
            intro χ _
            rw [hfourier χ]
          rw [hsum]
          exact hinv.symm

/-- Recovery of every partial zeta coefficient from all class-group L-series. -/
theorem classL_recovery (zeta : C → ℕ → ℂ) (k : C) (n : ℕ) :
    zeta k n = (Fintype.card C : ℂ)⁻¹ *
      ∑ χ : AddChar C ℂ, χ (-k) * classL zeta χ n := by
  classical
  have hinv := fourier_inversion (fun c : C => zeta c n) k
  simpa [classL, twisted, fourier] using hinv

/-- Character orthogonality on the Galois side, written using the transported
characters `ρ_χ = transportChar e χ` and the Frobenius element `e.artin.symm`
of a class `k`.  Since `transportCharEquiv e` is a bijection, this is exactly
the same sum as summing over all Galois characters of `Gal(H/K)`. -/
theorem galoisL_orthogonality (e : ArtinTransport C Gal)
    (zeta : C → ℕ → ℂ) (k : C) (n : ℕ) :
    (∑ χ : AddChar C ℂ,
        transportChar e χ (e.artin.symm (Multiplicative.ofAdd (-k))) *
          galoisL e zeta (transportChar e χ) n) =
      (Fintype.card C : ℂ) * zeta k n := by
  rw [← classL_orthogonality zeta k n]
  apply Finset.sum_congr rfl
  intro χ _
  rw [galoisL_transportChar e zeta χ]
  congr 1
  simp [transportChar_apply]

/-- Recovery of partial zeta coefficients from the transported Galois-side
character sums. -/
theorem galoisL_recovery (e : ArtinTransport C Gal)
    (zeta : C → ℕ → ℂ) (k : C) (n : ℕ) :
    zeta k n = (Fintype.card C : ℂ)⁻¹ *
      ∑ χ : AddChar C ℂ,
        transportChar e χ (e.artin.symm (Multiplicative.ofAdd (-k))) *
          galoisL e zeta (transportChar e χ) n := by
  have horth := galoisL_orthogonality e zeta k n
  have hcard : (Fintype.card C : ℂ) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  calc
    zeta k n = (Fintype.card C : ℂ)⁻¹ *
        ((Fintype.card C : ℂ) * zeta k n) := by
          rw [← mul_assoc, inv_mul_cancel₀ hcard, one_mul]
    _ = (Fintype.card C : ℂ)⁻¹ *
        ∑ χ : AddChar C ℂ,
          transportChar e χ (e.artin.symm (Multiplicative.ofAdd (-k))) *
            galoisL e zeta (transportChar e χ) n := by
          rw [horth]

/-- Transport of the formal ideal-pair recovery of `L`: if `Lhat` is recovered
from class-indexed data via `formalL_recovery`, then its Artin-transported
Galois L-series agrees with the corresponding Galois character coefficient. -/
theorem artin_formalL_recovery (e : ArtinTransport C Gal)
    (zeta P : C → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P)
    (χ : AddChar C ℂ) (m : ℕ) (hm : m ≠ 0) :
    formalLhat zeta χ m =
      dirQuot (formalQhat zeta χ) (formalPhat P χ) (m ^ 4) ∧
    galoisL e zeta (transportChar e χ) m =
      formalLhat zeta χ m := by
  constructor
  · exact formalL_recovery_at_pow zeta P hconv hP1 χ m hm
  · exact congrFun (galoisL_transportChar e zeta χ) m

omit [Fintype Gal] in
/-- Transport of the `P_0` character formula to the Galois-side character
dictionary: the class-`0` primitive coefficient recovered from the partial
zeta data equals the average of the transported L-functions. -/
theorem artin_P0_recovery (_e : ArtinTransport C Gal)
    (zeta P : C → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hznorm : coeffNormalized zeta)
    {n : ℕ} (hn : n ≠ 0) :
    P 0 n = (Fintype.card C : ℂ)⁻¹ *
      ∑ χ : AddChar C ℂ,
        dirQuot (formalQhat zeta χ) (powScale 4 (formalLhat zeta χ)) n := by
  exact formalP0_recovery zeta P hconv hznorm hn

end ArtinTransport

end

end RationalScale
