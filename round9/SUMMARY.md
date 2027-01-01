# Round 9 — summary: three frontier directions, checked

**Date:** 2026-12-30. Five subagents: Witten/so(5); CM newforms; class number 5;
catalog cross-links; novelty & headline audit. Full reports in `round9/`, scripts +
outputs in `experiments/`.

## 1. Area = Witten B₂ / so(5) second pole (`witten-so5.md`)

- Verified identities: `A_all(s)=ξ_{B₂}(s)`, `ζ_{so(5)}=6^s A_all`,
  `Z_Δ(s)=A_all(s)/((1+2^{-2s})ζ(4s))`. Leading residue at `s=1/2` matches
  Matuzas Thm 2.1: `Γ(1/4)^2/(8√(2π))`.
- Second pole at `s=1/3` with residue; `Res_{1/3} A_all = ζ(1/3)(1+2^{-1/3})/3`
  (matches Au Cor 5.2 / Matuzas App C). The classical `X^{1/3}` coefficient is
  `c' = |ζ(1/3)|(1+2^{-1/3})/[(1+2^{-2/3})ζ(4/3)] = 0.2974615529…`.
- **Resolved the ≈7.88 mismatch**: Nayak–Meher–Rout's printed `K = −8.337…` is
  inconsistent; true `K_true = 3 Res_{1/3} ζ_{so(5)} = −3.172541351…`;
  direct enumeration to `10^13` fits `K=−3.17203±0.00026`, `C=−0.2975298±0.0000434`.
  (Their Prop 2.4 residue is off by a factor 3.)
- **Poles of `Z_Δ`:** `1/2`, `1/3`, **quarter-scaled zeros `s=ρ/4`** (under RH
  `Re=1/8`, *not* `1/4`), log-periodic poles `iπ(2m+1)/(2 ln 2)`, negative poles.
- Numerical residual `RMS/X^{1/8} ≈ 0.40–0.47` over `10^8–10^13`.
- New special values: `Z_Δ(0) = −3/8`, `Z_Δ'(0) = −(ln 2)/8`.

## 2. Angle twists = CM newforms (`cm-newforms.md`)

- Exact: `Θ_k = 4·f_k` for ℚ(i) with LMFDB `4.(k+1).b.a`, k=4,8,12,16
  (`4.5.b.a`, `4.9.b.a`, `4.13.b.a`, `4.17.b.a`); `Θ_k = 6·f_k` for ℚ(√−3),
  `3.(k+1).b.a`, k=6,12,18 (`3.7.b.a`, `3.13.b.a`, `3.19.b.a`).
- Tree→newform dictionary:
  `T_k(u) = ½[ L(u+k/2, f_k)/((1+ε_k p^{-u}) ζ(2u)) − 1 ]`,
  `p=2, ε_k=(-1)^{k/4}` (ℚ(i)); `p=3, ε_k=(-1)^{k/6}` (ℚ(√−3)).
  Verified ~1e−10 (u=2), ~1e−15 (u=3).
- Novelty: theta/newform identity is classical Hecke theory; primitive tree dictionary
  and exact LMFDB matching are new packaging.

## 3. Class number 5 (`class-number-5.md`)

- `D = −47, −79, −103, −127`: reduced forms count 5, `Cl ≅ C₅`, generator `[2,1,6]` etc.
- Formula `P_K = (2/(5ζ(2s)))[ζ_K + 2L(χ₁) + 2L(χ₂)]` verified at `s=2,3`
  (`D=−47,−79`), clean tails.
- Residue `12/(π√47)=0.55716322610…`, extrapolation diff `−4e−10`.
- LMFDB `47.1.b.a` match: trace `Tr(a_n)` over `n=1..2000` — **0 mismatches**.
- Finite part formula derived:
  `CT_{s=1} P_K = (4π/(√D ζ(2)))[γ − log√D − log|η(τ_K)|² − ζ′(2)/ζ(2)]`,
  agreeing to ~1e−26 for D=−47.

## 4. Catalog links (`catalog-links.md`)

- **`Algebra/WittenZetaLeadingResidue.lean`** already formalizes Matuzas's universal
  leading residue; instantiating at B₂ parameters gives `Γ(1/4)²/(8√(2π))`.
  No B₂ instance / second pole `q₂=1/3` yet.
- No holomorphic level-3/4 theta/newform in catalog; only GL₂/E₈/E₄/CM models.
- Class-group files go only to h=4; no h=5 / class-group characters / D=−47.
- No analytic Perron/explicit-formula machinery.

## 5. Novelty & headline audit (`novelty-and-headline.md`) — important corrections

- **`X^{1/3}` second main term is NOT new**: Lambek–Moser 1955, Wild 1955, Zhai 2002
  already have it with exact constant. Remove from novelty claims.
- **Witten B₂ identity** not found in literature for Pythagorean areas; elementary but
  new bridge. Exact rational values `1/34`, … are new for this series (routine from
  Witten).
- **Strongest new claim**: quarter-scaled-zero explicit formula and RH-conditional
  **`P(X) = cX^{1/2} − c'X^{1/3} + O(X^{1/8+ε})`**, improving best published RH
  exponent `127/616` to `1/8`. Proof gap: contour/Perron lemma not yet written
  (ingredients exist: continuation/moderate growth of Witten zetas, pole list).
- CM-newform and class-group results are supporting dictionaries, not the headline.
- Recommended title: *Quarter-scaled Riemann zeros and the error term for primitive
  Pythagorean areas.*
- Honest scale: strong sharp conditional note if the contour lemma goes through;
  not a paradigm shift; if the 2026 GRH claim is confirmed the condition may vanish.
