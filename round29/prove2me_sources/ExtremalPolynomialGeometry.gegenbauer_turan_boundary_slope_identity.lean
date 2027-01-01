import Definitions.Def_ExtremalPolynomialGeometry_8ATAFT

open ExtremalPolynomialGeometry

theorem solution (n L : Int) :
    2 * (n * (n + 2 * L)) - (n - 1) * (n - 1 + 2 * L) - (n + 1) * (n + 1 + 2 * L) = -2 := by
  grind
