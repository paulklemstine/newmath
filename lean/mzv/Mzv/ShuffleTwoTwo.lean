import Mathlib.Data.List.Basic

/-!
# A concrete finite descending depth-one double-shuffle / shuffle identity

Self-contained port of the `a = b = 2` instance of formal-papers'
`PaperLib.MultipleEisenstein.hoffmanShuffle_hoffmanDescZ_pair`:

  `z_2 sh z_2 = 2 z_2 z_2 + 4 z_3 z_1`

where descending Hoffman words use `z_k = x^(k-1) y`.  The proof is a finite
combinatorial check of the shuffle multiplicity list; it does not depend on
any PaperLib file and isolates the exact combinatorial core of the ordinary
MZV depth-one shuffle relation.  The `native_decide` proof uses Lean's
standard compiled reduction refresh (axioms `Lean.ofReduceBool`,
`Lean.trustCompiler`); see `scripts/check_axioms.lean`.

This is *ordinary* MZV double-shuffle combinatorics, not the level-2 relation
module of Round 19; the latter is not present in formal-papers.
-/

namespace MzvRound22

inductive Letter : Type
  | x
  | y
  deriving DecidableEq, BEq, Repr

abbrev Word := List Letter

/-- Ordinary shuffle product of two words, returning all labeled shuffles
(with multiplicity). -/
def shuffle : Word → Word → List Word
  | [], v => [v]
  | u, [] => [u]
  | a :: u, b :: v =>
      (shuffle u (b :: v)).map (fun w => a :: w) ++
      (shuffle (a :: u) v).map (fun w => b :: w)

/-- Descending Hoffman word `z_k = x^(k-1) y`. -/
def z (k : Nat) : Word := List.replicate (k - 1) Letter.x ++ [Letter.y]

/-- Exact ordered shuffle multiplicity list for `z_2 sh z_2`. -/
theorem shuffle_z2_z2_list :
    shuffle (z 2) (z 2) =
      [z 2 ++ z 2, z 3 ++ z 1, z 3 ++ z 1,
       z 3 ++ z 1, z 3 ++ z 1, z 2 ++ z 2] := by
  native_decide

/-- `2 * z_2 * z_2 + 4 * z_3 * z_1` in exact multiplicity form. -/
theorem shuffle_z2_z2_counts :
    (shuffle (z 2) (z 2)).count (z 2 ++ z 2) = 2 ∧
    (shuffle (z 2) (z 2)).count (z 3 ++ z 1) = 4 ∧
    (shuffle (z 2) (z 2)).length = 6 := by
  native_decide

/-- Every shuffled word is one of the two product words. -/
theorem shuffle_z2_z2_mem :
    ∀ w ∈ shuffle (z 2) (z 2), w = z 2 ++ z 2 ∨ w = z 3 ++ z 1 := by
  intro w hw
  rw [shuffle_z2_z2_list] at hw
  simp at hw
  rcases hw with rfl | rfl | rfl | rfl | rfl | rfl <;> simp

end MzvRound22
