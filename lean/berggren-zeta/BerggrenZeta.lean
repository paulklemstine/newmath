import BerggrenZeta.Defs
import BerggrenZeta.Summability
import BerggrenZeta.EulerProduct
import BerggrenZeta.FiniteProduct
import BerggrenZeta.ClosedForm
import BerggrenZeta.TreeZeta
import BerggrenZeta.OrientedArea
import BerggrenZeta.BoundaryCorrection
import BerggrenZeta.PerronKernel
import BerggrenZeta.ParabolicSubmonoid
import BerggrenZeta.TwinForestD5

/-!
# The Berggren-tree zeta function

A Lean 4 formalization of the closed form for the Berggren-tree Dirichlet series:
for `Re s > 1`,
`∑' n, g n * n^(-s) = ζ(s) L(s,χ₄) / ((1 + 2^{-s}) ζ(2s))`,
where `g n = 2 ^ (number of distinct prime factors of n)` if all prime factors of `n`
are `≡ 1 (mod 4)`, and `g n = 0` otherwise.

Main theorem: `BerggrenZeta.berggren_closed_form`.

The combinatorial identification of `g` with the Berggren tree (`2 Z(s) + 1`, where
`Z(s)` is the tree zeta function) is discussed in the accompanying paper; the analytic
identity is formalized here.
-/


/-! ### Round 26 additions

* `BerggrenZeta.ParabolicSubmonoid.parabolic_height_summable`: absolute convergence
  of `∑_w c(w)^(-49/50)` over the parabolic submonoid `{A,C}*`.
* `BerggrenZeta.TwinForestD5`: finite class-group Fourier identity for the
  class-labelled `D=5` difference (not a two-forest geometric theorem).
-/
