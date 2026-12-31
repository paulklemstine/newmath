import Definitions.Def_SpherePacking
import Definitions.Def_MetricCodes

set_option autoImplicit true
set_option backward.isDefEq.respectTransparency.types false
set_option autoImplicit false
set_option autoImplicit false
set_option linter.unusedVariables false
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false
set_option linter.unnecessarySeqFocus false
set_option linter.unnecessarySimpa false
open SpherePacking
noncomputable section
set_option autoImplicit false
open Polynomial
open scoped BigOperators
open SpherePacking.Gegenbauer
namespace SpherePacking.Gegenbauer
theorem _root_.solution {n : ℕ} (hn : 2 ≤ n) (k : ℕ) :
    (∑ r ∈ Finset.range (k + 1), harmonicDimension n r) =
      harmonicDimension (n + 1) k := by
  induction k with
  | zero => simp
  | succ k ih =>
      simpa [Finset.sum_range_succ, ih, Nat.add_assoc] using
        (harmonicDimension_branch_step hn k).symm
end SpherePacking.Gegenbauer
