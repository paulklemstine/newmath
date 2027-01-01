# Round 16 — Lean formalization: algebraic/arithmetic core of the B₂/G₂ seed theorem

**Date:** 2026-12-30. **Project:** `~/newmath/lean/rational-scale/`
(Lean `v4.28.0`, Mathlib path `/home/raver1975/lean/Catalog/.lake/packages/mathlib`).
No file under `~/lean`, `~/newmath/lean/berggren-zeta`, or
`~/newmath/lean/catalog-additions` was modified.

## 1. Deliverables and build

- `lakefile.toml`, `lean-toolchain`, `lake-manifest.json`, `README.md`
- `RationalScale.lean` (imports `Seed`, `Values`)
- `RationalScale/Seed.lean` (208 lines)
- `RationalScale/Values.lean` (124 lines)
- `scripts/check_axioms.lean` (24 lines)
- Total new Lean source: 358 lines.

`cd ~/newmath/lean/rational-scale && lake build` exits 0:
`✔ [8028/8029] Built RationalScale (3.3s)` /
`Build completed successfully (8029 jobs).`
No `sorry` or `admit` occurs anywhere in the project
(`grep -RInE '\b(sorry|admit)\b' RationalScale RationalScale.lean scripts` empty).

## 2. What was formalized

### 2.1 Exponent-vector involutions and root-product scaling (`Seed.lean`)

Structures `B2Vec`/`G2Vec`, degree functions `weightB`/`weightG`, scaling
exponents `cB p = p₁+p₄`, `cG p = p₁+p₅+p₆`, and involutions
`sigmaB p = ⟨p.p2, p.p1, p.p4, p.p3⟩`,
`sigmaG p = ⟨p.p2, p.p1, p.p5, p.p6, p.p3, p.p4⟩`. Proved:

- `sigmaB_sigmaB`, `sigmaG_sigmaG`: both maps are involutions.
- `weightB_sigmaB`, `weightG_sigmaG`: total degree is preserved.
- `cB_add_cB_sigmaB : cB p + cB (sigmaB p) = weightB p`, and the G₂
  analogue `cG_add_cG_sigmaG`.
- `rootProdB (p) u v = u^p1 v^p2 (u+v)^p3 (u+2v)^p4`.
  `rootProdB_even` proves the exact scaling identity
  `rootProdB p (2*u) v = 2^(cB p) * rootProdB (sigmaB p) v u`.
- `rootProdG p d n = d^p1 n^p2 (d+n)^p3 (d+2n)^p4 (d+3n)^p5 (2d+3n)^p6`.
  `rootProdG_scale` proves
  `rootProdG p (3*d) n = 3^(cG p) * rootProdG (sigmaG p) n d`.

These are the finite algebraic identities behind the prime-index
self-similarities `(u,v) ↦ (2v,u)` and `(d,n) ↦ (3n,d)`.

### 2.2 The 2×2 splitting algebra (`Seed.lean`)

For any field `K`:

```lean
theorem seed_of_two_by_two {K} [Field K]
  (U V A B q : K) (c D : ℕ)
  (hD : q ^ D ≠ 1) (hc : c ≤ D)
  (hU : U = A + q ^ c * B)
  (hV : V = B + q ^ (D - c) * A) :
  A = (U - q ^ c * V) / (1 - q ^ D)
```

and its symmetric partner `seed_of_two_by_two_other` for `B`. This is
exactly the linear solve in the seed theorem with determinant `1 - q^D`.

Diagonal local factor algebra:

- `diagonal_seed_factor : (1 - x)/(1 - x^2) = 1/(1 + x)` (with
  `1 - x ≠ 0`, `1 + x ≠ 0`).
- `diagonal_seed_value`:
  `(W - q^c W)/((1 - q^(2c)) z) = W/((1 + q^c) z)`.
  This formalizes the cancellation giving `1/(1+2^{-2s})` for B₂ and
  `1/(1+3^{-3s})` for G₂.

### 2.3 Exact rational seed values (`Values.lean`)

The normalized rational seed expression is defined by

```lean
def seedValue (rW rSigma q zeta : ℚ) (c D : ℕ) : ℚ :=
  (rW - q ^ c * rSigma) / ((1 - q ^ D) * zeta)
```

where `rW = W_p(s)/π^{Ds}`, `rSigma = W_{σp}(s)/π^{Ds}`,
`q = ℓ^{-s}` (`ℓ=2` B₂, `ℓ=3` G₂), and `zeta = ζ(Ds)/π^{Ds}`.

`seedValue_splits` proves the consistency identity
`rW/zeta = seedValue rW rSigma q zeta c D + q^c * seedValue rSigma rW q zeta (D-c) D`.
`seedValue_diagonal` proves the diagonal specialization.

Exact rational theorems proved by `norm_num`:

| Theorem | Identity |
|---|---|
| `b2_ZDelta_s2` | `Z_Δ(2) = P_{(1,1,1,1)}(2) = 1/34` |
| `b2_PL_s2` | `P_{(2,1,1,2)}(2) = 13/4146` |
| `b2_PS_s2` | `P_{(1,2,2,1)}(2) = 29/4146` |
| `b2_PL_s4` | `P_{(2,1,1,2)}(4) = 55360397/5810302084962` |
| `b2_PS_s4` | `P_{(1,2,2,1)}(4) = 1401054529/29051510424810` |
| `g2_SR_s2` | `S_R(2) = 115/1614176` |
| `g2_E1_s2` | `E_{(1,2,2,2,1,1)}(2) = 3964841/2044508216192` |
| `g2_E2_s2` | `E_{(2,1,1,1,2,2)}(2) = 177887/1022254108096` |

Also `b2_ZDelta_s2_diagonal` and `g2_SR_s2_diagonal` prove the same
diagonal values directly in the local-factor form `W/((1+q^c)ζ)`.

## 3. Axioms

Command: `lake env lean scripts/check_axioms.lean`. Output summary:

- `sigmaB_sigmaB`, `sigmaG_sigmaG`: no axioms.
- `rootProdB_even`, `rootProdG_scale`: `[propext]`.
- `weightB_sigmaB`, `weightG_sigmaG`, `cB_add_cB_sigmaB`,
  `cG_add_cG_sigmaG`: `[propext, Quot.sound]`.
- Every remaining main theorem (`seed_of_two_by_two`,
  `seed_of_two_by_two_other`, `diagonal_seed_factor`,
  `diagonal_seed_value`, `seedValue_splits`, `seedValue_diagonal`, all
  eight rational-value theorems): `[propext, Classical.choice, Quot.sound]`.

All are within the standard three Mathlib axioms; no custom axioms and no
`sorryAx`/`admitAx`.

## 4. Honest limitations / what remains unformalized

- **No analytic objects**: infinite Dirichlet sums, convergence, the
  Witten zeta functions `W_p(s)` and Riemann `ζ(Ds)` as analytic
  functions, and their meromorphic continuation are not formalized.
- **Möbius extraction of primitive sums is not formalized** as an infinite
  series identity. The file proves the finite root-scaling identities and
  the 2×2 algebra that the infinite splitting argument feeds into.
- **KMT/Euler inputs are rational constants**: the values
  `W_p(s)/π^{Ds}` (KMT) and `ζ(2n)/π^{2n}` are supplied as explicit
  rationals in `Values.lean`; their analytic derivation is prior art and
  outside this project.
- **Negative-integer / quotient zero-pole / derivative results** from
  Rounds 13–15 (including `Z_Δ'(0)`, `S_R'(0)`, `Z_prim'(0)=0`, residues)
  are not formalized.
- **Finite-box bijection formalization**: the parity/coprimality
  bijection on truncated boxes (e.g. via `Finset.sum_bij`) was not added;
  the scaling laws on individual root products and the resulting 2×2
  system were formalized instead. This keeps the development complete,
  `sorry`-free, and focused on the exact algebraic/arithmetic core.
