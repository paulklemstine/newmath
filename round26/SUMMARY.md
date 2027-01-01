# Round 26 — summary: audit of latest synthesis paper and blueprint; Frontier 1–5 results; Lean parabolic submonoid theorem

**Date:** 2026-12-31. **Work:** six agents; all files under `~/newmath/`; `~/lean` untouched.
Saved inputs: `round26/latest-paper.tex`, `round26/blueprint.md`; corrected paper:
**`paper/pythagorean-trees-rational-scaling-audited-v25.tex`** (421 lines; copy
`round26/latest-paper-corrected.tex`). Reports in `round26/`; scripts/outputs prefix
`round26`.

## 0. Headline box

1. **Latest synthesis paper audited/corrected** (`latest-audit.md`; corrected LaTeX above).
   Core norm-indexed identities correct; fixed Corollary 3.2 missing `ζ(2s)` (printed
   quotient gave 1.532589 instead of `ζ(2)`), spectral conceptual error (zeros vs poles;
   raw/full-lattice/k-scaled transforms cannot yield `log X` zero peaks; primitive-tree
   detector finite-window), area should be parity-filtered `B2/C2` Witten quotient not
   `su(3)`, `D=5` no two forests (class-labelled difference includes
   `(1-2^{-s})^{-1}(1+5^{-s})^{-1}ζ(2s)^{-1}` and is not entire), Hurwitz/quadruple
   Waldspurger/BSD claims false, `δ_AC≈0.703` unsupported (correct `≈0.828`), and Lean
   scope corrected. Blueprint Frontiers 1,2,3,5 had false premises; Frontier 4 mostly
   correct after normalization/scope.
2. **Frontier 1 (`D=-23, h=3`): exact GL2 class-character identity.**
   With `Q1=x²+xy+6y²`, `Q2=2x²+xy+3y²`, `Q3=2x²−xy+3y²`,
   \[
   Z_{Q_1}-\tfrac12(Z_{Q_2}+Z_{Q_3})=2L(s,f_{23}),\qquad
   Z_{Q_1}^{\rm prim}-\tfrac12(Z_{Q_2}^{\rm prim}+Z_{Q_3}^{\rm prim})
   =\frac{2L(s,f_{23})}{\zeta(2s)},
   \]
   where `f23=η(τ)η(23τ)` is the weight-one level-23 cusp form; also
   `Z_{Q_1}+Z_{Q_2}+Z_{Q_3}=2ζ_K`. Verified 0 mismatches through `n≤100000`; first
   difference at `a(4)=0` vs `b(4)=-1` is exactly `1/ζ(2s)`. No three forests; primes
   `23|c` ramified exception; automorphism graphs have cycles/multiple parent nodes.
   Root number `+1`; `L(1/2)=0.174036326988≠0`; first ten zeros computed beginning
   `5.1156833288, 7.1592622905, 8.8813965737, ..., 18.0806617434`; completed L satisfies
   `Λ(s)=Λ(1-s)`. Poles of `2L/ζ(2s)` at half-scaled ζ zeros `s=ρ/2` (`Re=1/4` under RH);
   smoothed `-F'/F` peaks match all ten zeros within 0.25, false `t=0` peak removed by
   `-L'/L`.
3. **Frontier 2: harmonic-weighted quadruples give weight `k+3/2` cusp forms, not BSD.**
   For `Z³`, harmonic theta weight `k+3/2` on `Γ0(4)`; `k=2,3` vanish identically on full
   shells by octahedral symmetry/parity. For `k=4`, unique `O_h`-invariant harmonic `H4`
   gives
   \[
   \theta_{H_4}=12 f_{11/2},\qquad
   C_{H_4}(s)=\frac{12L(g,s)}{L(s-4,\chi_{-4})},\qquad
   C_{H_4}^{\rm prim}(s)=\frac{C_{H_4}(s)}{\zeta(s-4)},
   \]
   spanning the 1-dimensional cusp space `S_{11/2}(Γ0(4))`; `g` is the unique weight-10
   level-2 newform. Shimura lift weight `2k+2`, never weight 2 for `k>0`; only `k=0`
   gives weight2 and `θ_3³` is Eisenstein. No weight-2 newform `N=11,14,15,32` or BSD
   central-value link; blueprint claim corrected.
4. **Frontier 3: `δ_AC` resolved; Ruelle resonances/phase diagram.**
   High-precision transfer-operator/collocation gives
   \[
   \delta_{AC}=0.8289509287\pm2\times10^{-9},
   \]
   confirming Round 25 and refuting `0.703` (coarse truncated block IFS near `M≈7–8` can
   yield ~0.703; no exact constrained submonoid tested yields it). Exact maps
   `F_A=1/(2-u)`, `F_B=1/(2+u)`, `F_C=u/(1+2u)`; height identity
   `c(w)=4(1+u_w²)/|F_w'(1/2)|` checked on all 8190 binary words length ≤12 (max residual
   `8.9e-16`). Phase diagram: `δ(AB)=δ(BC)=0.7194980248`;
   `δ(AC,no CC)=δ(AC,no AA)=0.6717113045`; `δ(AB,no BB)=0.6695182302`;
   `δ(AC,max A-run 1/2/3)=0.6717113/0.7207287/0.7447905`; full ABC `δ=1`; all proper
   constrained submonoids have `δ<1` hence no pole at `s=1`. Resonances: converged
   `{A,C}` roots incl. `0.31530170+13.98775649i`, real secondary `0.37229157`, tentative
   high-N `0.4676+25.0023i`; `{A,B}/{B,C}` agree, rightmost secondary in `Im≤30` is
   `0.43856391+24.02424395i`, finite-window gap `0.28093411`. Full ABC leading pole `s=1`
   exact; collocation pollution/two-cusp ABC secondary unresolved documented.
5. **Frontier 4: E8/Leech/Delta verified; primitive Leech difference new packaging.**
   `θ_E8=E4=1+240Σσ3 q^n`, `Z_E8=240ζ(s)ζ(s-3)`, primitive sieve
   `Z_E8^prim=240ζ(s)ζ(s-3)/ζ(2s)`, local `r_prim(n)=240n³∏(1+p^{-3})` to `n≤300`.
   Classical Leech identity `θ_Λ24=E4³−720Δ`, exact `τ(n)` through `n=300`, first
   `1,-24,252,-1472,...`, Deligne bounds checked. Primitive difference
   \[
   Q(s)=Z_{\Lambda}^{\rm prim}-Z_{E_8^3}^{\rm prim}=-720\frac{L(\Delta,s)}{\zeta(2s)}
   \]
   coefficient-checked `n≤300`, values at `s=12,10`; no main pole, scaled ζ poles at
   `Re=1/4`, Δ zeros at `Re=6` unnormalized. Corrected octonion ladder: Hurwitz→D4;
   E8 via `H²` congruence/integral octonions; no associative maximal order/octonion zeta.
   Honest negative on new tree interpretation of τ; identities classical, packaging new.
6. **Frontier 5: Lean parabolic submonoid theorem proved.**
   `~/newmath/lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean` (2134 lines):
   exact 2×2 seed matrices `A=[[2,-1],[1,0]]`, `C=[[1,2],[0,1]]`, word state
   `(m_w,n_w)=M_w(2,1)`, height `c(w)=m_w²+n_w²`, and
   ```lean
   theorem BerggrenZeta.Parabolic.parabolic_height_summable :
     Summable (fun w : List Bool => (height w) ^ (-(49/50 : ℝ)))
   ```
   proof via exact run-length decomposition, rational run-height bounds, 28-block `norm_num`
   head table, dyadic Cauchy-condensation tail bounds, and summable run-pair code majorant.
   No `sorry`/`admit`/`native_decide`/new axioms. `TwinForestD5.lean` (112 lines)
   formalizes only finite `ZMod 2` Fourier identity/class-labelled difference and split
   local coefficient identity; does **not** state false two-forest analytic theorem.
   `lake build` exit 0 (8038 jobs); all checked declarations standard axioms. Report
   `lean-parabolic.md`; Section 6 corrections: `BoundaryCorrection` coefficient-level only,
   `PerronKernel` algebraic bound only (no analytic Perron/residue/zero resonances/Mellin
   decay), `GlnArtin` existential/conditional.

## 1. Corrections to latest paper/blueprint

- Corollary 3.2 missing `ζ(2s)`; correct quotient
  `ζ(s)=(1+2^{-s})(ζ(2s)+2ζ_{T,quad}(s))/L(s,χ_{-4})`.
- Spectral raw sum no zero peaks; use primitive-tree detector, finite-`X`.
- Area `B2/C2` Witten quotient, not `su(3)`; abscissa `1/2`.
- `D=5` no two forests/entire diff; class-labelled difference has local factors/`ζ(2s)`.
- `δ_AC=0.8289509287±2e-9`, not 0.703.
- Quadruples no weight2/Waldspurger/BSD; harmonic `k=4` gives weight `11/2` cusp `12 f_{11/2}`.
- Lean claims corrected; `ParabolicSubmonoid.lean` now proves `Summable at 49/50`
  (a rigorous explicit `σ_a≤49/50<1` for `{A,C}*`); note true abscissa `0.82895...`.
- Blueprint Frontier 1 corrected to `D=-23` class-character formula with `1/ζ(2s)`;
  Frontier 2 corrected to weight `k+3/2` cusp forms; Frontier 3 fixed δ/resonance data;
  Frontier 4 verified Leech/E8^3; Frontier 5 delivered (parabolic summable theorem).

## 2. Artifacts

- Reports: `round26/{latest-audit,frontier1-d23,frontier2-harmonic-quads,frontier3-ruelle,frontier4-e8-delta,lean-parabolic}.md`
- Corrected LaTeX: `paper/pythagorean-trees-rational-scaling-audited-v25.tex`
  (copy `round26/latest-paper-corrected.tex`)
- Scripts/outputs: `experiments/pythagorean_zeta_round26_{d23,quads_harmonic,ruelle,e8}.py`,
  `round26_latest_audit.py`, `round26_lean_audit.sh`, outputs `output_round26_*`.
- New Lean: `BerggrenZeta/ParabolicSubmonoid.lean`, `BerggrenZeta/TwinForestD5.lean`
  in `~/newmath/lean/berggren-zeta/`; builds 8038 jobs; standard axioms only.

## 3. Next steps (Round 27)

1. Update corrected LaTeX with Round-26 findings (Frontier 1 D23 exact, Frontier 2 k4
   identity, δ exact and resonances, Frontier 4 primitive Q(s), Lean ParabolicSubmonoid/
   TwinForestD5) and replace old v25 sections where needed; add `paper/round26-addendum.md`.
2. Add explicit `σ_a≤49/50` theorem note to paper/README; maybe improve Lean bound closer to
   `0.82895` or prove exact dimension? (open).
3. Fix remaining PGL non-simply-laced formulas/Lean RootSystemHeightZeta errata.
4. Formalize D=23 class-character identity at finite-group/Dirichlet coefficient level and
   harmonic k4 theta identity if feasible; explore Ruelle spectral gaps rigorously.
5. Commit/push all Round-26 outputs/corrected paper/Lean to public repo; keep `~/lean`
   untouched.
