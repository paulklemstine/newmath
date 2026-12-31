# prove2me-bridge

Standalone Lean 4.33.1 bridge between selected Prove2me platform theorems and the
newmath project. Mathlib is reused read-only from
`/home/raver1975/prove2me_workspace/.lake/packages/mathlib`
(Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`).

## Integrated Prove2me theorems

| Platform theorem | theorem_id | Accepted submission_id |
|---|---|---|
| `BinaryQuadraticForm.formClasses_equiv_idealClasses` | `475e0f86-54a9-4223-803d-761d10de21e3` | `325ded7d-d12a-4fc8-959e-6b6247359b62` |
| `BinaryQuadraticForm.card_automorphs` | `91b6fe9c-c596-4c60-a866-47e157060723` | `59f90cd9-dafa-4daf-aec0-40a6ba30917c` |
| `BinaryQuadraticForm.existsUnique_reduced_and_finite` | `fb451f8d-6e7d-4548-bead-36fb1b7dc088` | `6874fb20-ce0f-48c4-b9ab-ad0fd08086e8` |
| `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le` | `f51c6b41-4567-5454-a039-89f71e554a69` | `536d5d1c-05ee-4d5a-ba05-8ce01e966d3a` |
| `FractionalTorusHeatTrace.epsteinZeta_summable_and_bound` | `6b58c34d-efc1-58e5-8e2f-31646f247d39` | `d48d456b-d6c0-4557-84f1-e4fda4657ad7` |
| `RationalLargeSieve.primitive_detector` | `18a07704-7716-5608-af60-567b7542fae8` | `f57620ba-df56-47dc-bd9c-b1f685e9f68a` |

Each theorem URL is `https://prove2.me/api/v1/theorems/<theorem_id>`. Provenance
headers with the IDs and source citations are included at the top of every copied file.
Definition sources are copied verbatim into `Definitions/`; accepted proof sources are
copied into `Prove2meBridge/` with only the final `theorem solution` renamed to the
platform theorem name (plus one redirected import in
`Prove2meBridge/FractionalTorusHeatTrace.lean`). No `sorry`/`admit` or extra axioms
are used.

## Newmath corollaries

`Prove2meBridge/NewmathLinks.lean` specializes the platform results:

- `NewmathBridge.gaussDedekind_D_neg20` and `NewmathBridge.gaussDedekind_D_neg23`:
  Gauss–Dedekind correspondence for `D = -20` (`h = 2`) and `D = -23` (`h = 3`).
- `NewmathBridge.reducedForms_D_neg20` and `NewmathBridge.reducedForms_D_neg23`:
  exact reduced-form finsets for `D = -20` and `D = -23`.
- `NewmathBridge.epsteinZeta_stdLattice2_two_mul`: Epstein-zeta summability,
  positivity and tail bound for the 2D square lattice at argument `2s`, `s > 1`.
- `NewmathBridge.mobius_coprime_detector_2_3` and
  `..._2_4`: Möbius primitivity detector at `gcd = 1` and `gcd = 2`.

## Build and axiom check

```bash
cd ~/newmath/lean/prove2me-bridge
lake build
lake env lean scripts/check_axioms.lean
```

All 13 checked declarations depend only on the standard axioms
`[propext, Classical.choice, Quot.sound]`.
