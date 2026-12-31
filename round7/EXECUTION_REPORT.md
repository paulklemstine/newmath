# Round 7 — execution report: Lean formalization + paper drafts

**Date:** 2026-12-29 (seventh session; "ok, do that" execution of the top two items of
`FINAL_REPORT.md`).

---

## 1. Lean 4 formalization — `~/newmath/lean/berggren-zeta/`

**Status: builds, no `sorry`, main theorem verified.**

- Toolchain: Lean `v4.28.0` (matching `~/lean/Catalog`); Mathlib as a path dependency on
  the catalog's already-built Mathlib (`v4.28.0`), so no Mathlib rebuild was needed.
- Main theorem (`BerggrenZeta/ClosedForm.lean`):

  ```lean
  theorem berggren_closed_form {s : ℂ} (hs : 1 < s.re) :
      (∑' n : ℕ, f s n) =
        riemannZeta s * LSeries (fun n : ℕ => chi4 (n : ZMod 4)) s /
          ((1 + (2 : ℂ) ^ (-s)) * riemannZeta (2 * s))
  ```

  where `f s n = g n * (n:ℂ)^(-s)` and
  `g n = 2^{ω(n)}` if `n ≠ 0` and all prime factors of `n` are `≡ 1 (mod 4)`, else `0`.
  This is `T(s) = 2 Z(s) + 1` for the Berggren tree zeta function.
- `#print axioms BerggrenZeta.berggren_closed_form` → `[propext, Classical.choice,
  Quot.sound]`.
- Build: `cd ~/newmath/lean/berggren-zeta && lake build` (all modules compile).

### Module map

| File | Content |
|---|---|
| `Defs.lean` | `chi4 : DirichletCharacter ℂ 4` (via `ZMod.χ₄` + `Int.castRingHom`), `admissible`, `g`, `g_zero`, `g_one`, `g_mul_of_coprime`, `g_prime_pow` |
| `Summability.lean` | `2^{ω(n)} ≤ d(n)`, comparison with `σ₀ = ζ*ζ`, `summable_norm_g_mul` |
| `EulerProduct.lean` | `f`, `eulerProduct_f`, `norm_prime_cpow_neg_lt_one`, `cpow_pow_nat`, local factors `local_two`, `local_one_mod_four`, `local_three_mod_four` |
| `FiniteProduct.lean` | `finite_product_identity`: finite product over any finite prime set containing 2 equals the zeta·L·ζ(2s)⁻¹ product |
| `ClosedForm.lean` | limit passage via `riemannZeta_eulerProduct`, `DirichletCharacter.LSeries_eulerProduct`, `Tendsto.inv₀`, `tendsto_nhds_unique`; `berggren_closed_form` |
| `TreeZeta.lean` | `Zarith s = (T(s)−1)/2`, `two_mul_Zarith_add_one`, `Zarith_closed_form` (same closed form in tree-zeta shape; standard axioms) |
| `README.md` | project documentation, build instructions, list of what remains |

### Not yet formalized (next targets)

1. The combinatorial link: the Berggren tree zeta `Z_tree(s) = Σ_words c(w)^{-s}` equals
   the arithmetic series `(∑ g(n)n^{-s} − 1)/2`. This needs the count
   `a(n) = 2^{ω(n)-1}` of primitive representations / Barning–Hall seeds; the six
   sorry-free catalog files `~/lean/Catalog/Computation/BerggrenZeta*.lean` give the
   tree side but not this arithmetic identity.
2. Legs: `Z_a = ½((1−2^{-s})/(1+2^{-s})ζ(s)²/ζ(2s) − 1)`,
   `Z_b = 2^{-2s}ζ(s)²/((1+2^{-s})ζ(2s))`.
3. Twists (Dirichlet and Hecke angle twists).
4. Class-group theorem `P_K = (w_K/(h_K ζ(2s))) Σ_χ L_K(s,χ)`.
5. Area = Witten B₂ identity and rational values.
6. Meromorphic continuation to `Re s > 1/2` and the residue `1/(2π)` (requires analytic
   continuation of ζ, L(·,χ₄) — Mathlib has these, but the limit argument needs care).

---

## 2. Paper drafts

- **`paper/short-paper.md`** — "Zeta functions of Pythagorean trees: sides, areas, and
  class-group characters" (≈ 430 lines): abstract, introduction with summary of nine
  results, proof sketches for the tree, legs, twists/Hecke L, Eisensteinian forest,
  class-group theorem, area = Witten B₂, second moment, formalization section,
  open problems, informal references.
- **`paper/explicit-formula-note.md`** — "An explicit formula for primitive Pythagorean
  triangles" (≈ 150 lines): poles/residues of `Z` (at `1`, `ρ/2`, and the
  `1+2^{-s}=0` poles), Perron formula, RH-conditional `O(X^{1/4+ε})` error, numerical
  table up to `1.5·10⁶`, caveats, literature pointers.

---

## 3. Calibration after execution

- The Lean artifact is **sorry-free and axiom-clean**; it formalizes the central
  analytic identity for the arithmetic coefficient function `g` (equivalently `T=2Z+1`).
- The paper is a draft, not submitted; references need cleanup; the combinatorial
  identification and all other identities remain informal (hand derivation + numerics).
- Recommended next actions: (i) formalize the tree↔arithmetic coefficient identification
  and the leg formulas in the same project; (ii) submit the short paper once references
  are checked; (iii) formalize the explicit-formula statement (its Perron framework is
  the heaviest part).
