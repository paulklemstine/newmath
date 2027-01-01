# Round 20 formalization / implementation hooks

**Status:** proposal only. `/home/raver1975/lean` was read-only in Round 20. These hooks live
under `~/newmath/lean/` and intentionally do **not** add a dependency on the Catalog, whose
modules are top-level libraries (`Combinatorics`, `Geometry`, ... in `Catalog/lakefile.toml`)
and whose `.lake/build` currently contains zero `.olean` files in this checkout. When a
Catalog-enabled project is desired, require it read-only and import the exact modules below.

## 1. Existing newmath modules to reuse

- `RationalScale.GroupRingGeneral` / `NumberFieldClassGroup` / `FunctionField`:
  finite abelian convolution, character inversion, ideal-pair algebra and formal
  `P_C=1-aX^4+bX^8` reconstruction.
- `RationalScale.ClassGroupApplications`: ray/number-field wrappers.
- `catalog-additions/Algebra/WittenZetaLeadingResidue`, `WittenZetaB2Instance`,
  `WittenZetaG2Instance`: Witten residues and rank-2 specializations.
- `berggren-zeta/BerggrenZeta`: closed forms, oriented area, Euler product.
- `round19-blueprint.md`: `ArtinTransport`, recovered formal `L_K(n,chi)`, analytic interface.

## 2. Proposed modules (all pure algebra/Mathlib unless marked interface)

### A. `Round20/TropicalJacobian.lean`
Pure finite-graph algebra, independent of Catalog:
- import/port the definitions of `Jac`, `Div`, `Prin`, `q`-reduced divisor;
- theorem `jac_equiv_qreduced` and `finite_jac` (finite type + Fintype instance);
- for a finite abelian group `G = Jac G`, define `graphPrimitiveSeries` and prove a
  finite Fourier inversion analogue of `numberField_classGroup_inversion`;
- hook to Catalog: `Combinatorics.Jacobian.finite_jac`,
  `jacEquivQReduced`, `jac_subsingleton_iff_isTree`, `card_jac_le_prod_degree`.

### B. `Round20/TorusModuliHooks.lean`
Small numeric/algebraic hooks only (do not re-prove `SL(2,Z)` fundamental domain):
- `torusLengthValue (n : ℕ) : ℝ := Real.log ((n + Real.sqrt (n^2 - 4)) / 2)`;
- `torusLengthSpectrum := {torusLengthValue n | n ≥ 3}`;
- theorem `length_mem_iff` matching `Geometry.Teichmuller.mem_lengthSpectrum_iff`;
- theorem `systole_ratio_rho : 2 / Real.sqrt 3` matching `Teichmuller.sys_rho`.
Use as a bridge from the Catalog's rank-two torus metric to our Maass/Mayer spectral hooks.

### C. `Round20/ThetaCovering.lean`
- `binaryCoveringRadius (a b c : ℚ)` implemented as `a*c*(a-b+c)/(4*a*c-b*b)`;
- check agreement with Catalog `Physics.DiophantineLatticeCoveringRadius.covRad`;
- state coset-shift theta decomposition for `(ℤ^n, 2-torsion shift)` using
  `Novelty.DiophantineLatticeShiftedTheta.deepHole_spectrum`;
- interface `E8ThetaData` with `rE8 n = 240 * sigma 3 n` and `Z_E8_prim` special value as an
  analytic hypothesis, not a proved analytic theta series.

### D. `Round20/WeightMasseyInterface.lean`
- lightweight records mirroring `WeightedDGA`, `IsWeightPure`, `StrictFormalityData`;
- import/copy `Novelty.WeightMonodromyFormality` only if building against Catalog;
- theorem schema `massey_zero_of_weightPure`;
- interface `MZVWeightAlgebra` with `weight` and `degree` gradings so Round-19 MZV relations can
  be tested against the Massey/ideal quotient span (no proof of convergence/periods).

### E. `Round20/PRNGLinearComplexity.lean`
- reuse `Probability.PRNGComplexityHierarchy`/`PRNGLinearComplexity` if Catalog-enabled;
- standalone: `LFSRComplexity` via `BerlekampMassey` or rank of Hankel matrix over a field;
- theorem `complexity_le_of_linearRecurrence` (a sequence satisfying an order-`d` recurrence
  has LFSR complexity ≤ `d`), to apply to degree-`2g` function-field Frobenius power sums;
- `card_lfsrWords_saturate` analogue: two length-`2L` windows determine order-`L` streams.

### F. `Round20/PeriodSign.lean`
- pure algebra of `period_apply_twice`, `relation_involutive_forces_sq`,
  `selfDual_compatible_iff`, `selfDual_iff_even_bDeg` (copy-free reimplementation if no Catalog
  dependency); use to constrain MZV/period parity experiments.

### G. `Round20/GraphZetaExplicit.lean` (interface / experiment bridge)
- finite deterministic graph adjacency `A`; `artinMazurCoeff n = trace (A^n)`;
- theorem `trace_pow_conjugacy_invariant`;
- interface `SelbergIharaBridge` documenting continuous/discrete dictionary, **not** claiming
  analytic Selberg zeta or trace formula.

## 3. Import / build warnings

- `/home/raver1975/lean/Catalog` uses Lean `v4.28.0` (mathlib `v4.28.0`); source files in the
  scoped dirs are 5,338 `.lean` files, 1.1M lines, 76k declarations, 151 `sorry` occurrences,
  23 `axiom` occurrences, 685 `native_decide` occurrences.
- Some files are wrappers containing a path string rather than Lean code, e.g.
  `Geometry/CakeModuli.lean`, `Geometry/HodgeTheory/HodgeTheory_Theorems.lean`,
  `Geometry/HyperbolicPacking_Theorems.lean`, `Geometry/TensorHom.lean`; do not import blindly.
- `EML/SPBExtended/SpectralReciprocity.lean` and
  `EML/SPBExtended/LatticeTreeCorrespondence.lean` are auto-generated stubs (trivial trace/Euler
  definitions and string records); use as documentation only.
- Exact duplicate groups: 176 groups / 424 files; notably
  `Novelty/LFunctions/SelbergClassCensus.lean = Shared/LFunctions/SelbergClassCensus.lean =
  Shared/SelbergClassCensus.lean`; several `SiegelWeilE8Theta*`, `DiophantineLattice*` and
  `SelbergCensus` copies exist under different directories. Pick one canonical path.
- `Speculative/` contains 108 `sorry` occurrences and 224 `native_decide`; avoid importing
  Speculative files into trusted theorem chains.
- Never modify `/home/raver1975/lean`; all Round-20 scripts and the report are in
  `~/newmath/experiments/round20*` and `~/newmath/round20/`.
