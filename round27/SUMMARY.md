# Round 27 — summary: audit of Round-26 paper/plan and scientific tests of Investigations 1–5

**Date:** 2026-12-31. **Work:** seven agents; all files under `~/newmath/`; `~/lean`
untouched. Saved inputs `round27/latest-paper.tex`, `round27/plan.md`; corrected paper
**`paper/pythagorean-trees-rational-scaling-audited-v26.tex`** (503 lines; copy
`round27/latest-paper-corrected.tex`). Reports in `round27/`; scripts/outputs prefix
`round27`.

## 0. Headline box

1. **Round-26 paper/plan audited** (`latest-audit-plan.md`; corrected paper v26).
   Fixed/marked:
   - D=23 identity correct but not “forest difference”; no h(-D) forests; raw cosine
     detector gives dips not peaks; smoothed `-L'/L` needed; primitive series has
     `1/ζ(2s)` poles.
   - Harmonic quadruples: `P4=H4/2`, `θ_P4=6f_{11/2}` correct; no lower cusp unlocking
     (`S_{5/2}=S_{7/2}=0`); Shimura weights `2k+2`; no elliptic/Waldspurger/BSD link.
   - Ruelle: `δ_AC≈0.703` wrong → `0.8289509287±2e-9`; gap unproved; raw operator
     noncompact; `<A,B,C>` orientation-preserving subgroup is `PSL2(Z)`, not `Γ0(4)`.
   - E8/octonions: identities correct, nonassociative “maximal order” caveat; primitive
     Leech difference not entire.
   - Table/Lean scope corrected (ParabolicSubmonoid 49/50 summability—later 19/20;
     TwinForestD5 finite Z/2 algebra only; BoundaryCorrection coefficient-level;
     PerronKernel algebraic bound only; GlnArtin conditional; RootSystemHeightZeta
     errata; native_decide disclosures).
   - Plan: wrong `0.68<δ<0.72`; BGS misapplied; Tunnell/quadruple mismatch; Maass
     `r2≈5.1386` wrong (`5.87935415776` next level-4 even); group mismatch invalidates
     Γ0(4) trace formula.
2. **Investigation 1 (`D=23,31,47`)** (`investigation1-d23-47.md`):
   - D=23 `a23(n)=(r_Q1-r_Q2)/2` matches `η(τ)η(23τ)` for all `n≤10^6`; primitive
     `(c1-c2)/2` matches `L/ζ(2s)`. First 15 zeros via PARI; `L(1/2)=0.174036326987934`.
   - **Hypothesis 1A literal peak claim false:** raw Gaussian-smoothed Mellin-cosine sums
     produce **dips**, not peaks (L entire). As dip detectors `|S_X|` minima resolve all 15
     zeros: max offset `0.00410` (X=1e4), `0.00026` (1e5), `0.00002` (1e6); null sign
     shuffles 0/1000; Rayleigh p `4.7e-9`–`2.94e-6` (worst z=5.05, product p≈1e-100).
     Proper `-L'/L` weighting gives true peaks 15/15 at X=1e4,1e5 but offsets
     `0.302,0.145,0.0535` fail strict <0.05 at1e5; fixed-frequency heights z≈0.35–1.04
     not 5σ. Pole-free advantage real for raw amplitude/no subtraction (D=23 raw S_X(0)→0.174;
     Gaussian grows X^{1/2}, tree X^{3/4}), but does not imply peaks/high SNR.
   - D=47 h=5, Cl=C5: five forms collapse to 3 norm-distinct Epstein zetas A0,A1,A2.
     Exact cos formulas:
     `L1=A0/2+cos(2π/5)A1+cos(4π/5)A2`,
     `L2=A0/2+cos(4π/5)A1+cos(2π/5)A2`; primitive `/ζ(2s)`, no extra local factors.
     Residues at s=1 cancel; coefficients match LMFDB orbit `47.1.b.a` all 2000 terms
     max error 0 (one 2D orbit over Q(√5), two embeddings not two labels). First 15 zeros
     computed; central values `L1(1/2)=0.247742642522895`,
     `L2(1/2)=0.359728385187674`. Primitive `a²+47b²=c²` solutions c≤500 (45:22 odd,23
     even) are two principal square parametrizations; no h=5 forest partition.
   - D=31 h=3, Cl=C3: `(θ_Q0-θ_Q1)/2` matches newform `31.1.b.a` n≤2000 (0 mismatches);
     `L(1/2)=0.217749473689204`; first 15 zeros computed. `η(τ)η(31τ)` is not the
     level-31 form since 1+31=32 not divisible by24.
3. **Investigation 2 (congruence/Ruelle)** (`investigation2-bgs.md`):
   - `Γθ=<A,C>` index-3 lattice containing Γ(2), not thin; mod odd p reductions generate
     SL2(Fp) (p=3..19). BGS thin-group super-approximation misapplied; uniform unweighted
     gaps come from Selberg/property (τ); no reduction of u; only skew-product cocycle
     operator `L_{s,p}`/twisted `L_{s,ρ}` defined. 2A unproved.
   - Phase diagram: `δ_AB=δ_BC=0.7194980248`; `δ(no AA/CC)=0.6717113045`;
     `δ(no BB in AB)=0.6695182303`; max A-run R=1..8 monotone
     `0.6717113→0.7857583`; no-AC in {A,C}* exact abscissa 1/2; full ternary no-B²
     δ=0.9784356645 (N=8,10,12 stable ~1e-9). Proper constrained submonoids have δ<1.
   - Hypothesis2B partially supported/scheme-dependent: AC relative resonance gap 0.551
     vs AB/BC0.390; constrained secondary resonances unmapped; proxy not AC-first.
   - Twisted experiment Steinberg+principal chars p=5..19 (cuspidal/Weil not constructed):
     `ρ_ρ(δ_AC)≈0.217–0.265`, thresholds `σ_p≈0.596–0.658`, complex zero Re≈0.60–0.65,
     gaps `δ_AC−Re≈0.17–0.23`; no trend to δ_AC; falsification criterion not met, not
     a proof.
4. **Investigation 3 (Tunnell/BSD)** (`investigation3-tunnell.md`):
   - Tunnell theorem verified exactly: four diagonal ternary forms; odd `2A_n=B_n`, even
     `2C_n=D_n`; weight-3/2 cusp combos in `S_{3/2}(128,1)`,
     `S_{3/2}(128,χ2)`.
   - All 1215 squarefree `n≤2000`: Tunnell equality matches analytic rank≥1 with **0
     mismatches**; rank dist 496 r0,612 r1,106 r2,1 r3(n=1254). Algebraic `ellrank`
     checked n≤600: no rank≥1 mismatch; eight rank0 2-descent gaps. Waldspurger/Tunnell
     normalizations to `4.4e-16`; Shimura lift of odd Tunnell form = `−2` times level-32
     newform of E1:y²=x³−x.
   - Quadruple-shell BSD claim **falsified**: among 55 harmonic/character/octant shell sums
     d≤200, 37 vanish identically and all 18 nonzero candidates have ≥64 mismatches of 122
     squarefree d. Counterexample: full χ8(x) twist gives 0 at rank0 n=2, −10 at rank1 n=5,
     82 at rank2 n=41.
   - No linear relation Tunnell theta series vs `θ_{Z³}`/dilations (rank7/7); `θ_{Z³}`
     Eisenstein with weight-2 Eisenstein Shimura lift; Tunnell cusps lift to elliptic
     newform.
5. **Investigation 4 (8D E8 harmonic)** (`investigation4-e8-harmonic.md`) — **positive exact
   result:**
   - Explicit W(E8)-invariant degree-8 harmonic
     `P8(v)=Σ_{r∈R}(r·v)^8−30(v·v)^4`
     `=45/2 p2^4−210p2²p4+210p4²+336p2 p6−360p8+20160 e8`;
     `∇²P8=0`, unique up to scale, `P8(r)=144` on roots.
   - Exact shell sums `c_{P8}(n)=Σ_{(v,v)=2n}P8(v)=34560 τ(n)`, `θ_{E8,P8}=34560 Δ`;
     verified exactly n≤60; direct 8-coordinate enumeration n≤15 (3,721,680 vectors)
     cross-checks meet-in-the-middle; matches Round26
     `c_{P8}(n)=48(θ_{E8³}(n)−θ_Λ24(n))`.
   - Honest prior art: degree8 harmonic E8 theta→Δ classical (Venkov–de la Harpe–Pache,
     Pache, Bannai–Miezaki); explicit root-power-sum formula/normalization/comparison new
     packaging.
6. **Investigation 5 (Selberg/Maass)** (`investigation5-selberg-maass.md`):
   - `r1≈3.7033` correct for Γ0(4) odd; `r2≈5.1386` not Γ0(4); next listed `5.4173348`,
     first even newform `5.8793541`; LMFDB omits non-squarefree level4.
   - `<A,C>=Γθ` index3 conjugate Γ0(2) not Γ0(4); `<A,B,C>=Γθ⋊<B>` in PGL2; Γ0(4)≅Γ(2)
     only index2 in orientation-preserving part.
   - Plan length formula `2 arccosh(|tr|/2)` invalid for det−1 words; correct
     `2 asinh(|tr|/2)`; B gives 0/0 under plan formula.
   - Monoid multiplicities don't match conjugacy classes; enumerated cosine transform
     (648,224 primitive words, length≤15, trace≤1e4) no peaks at true Γ0(4) eigenvalues,
     only short-word/truncation sidelobes.
   - PSL2Z trace formula reproduced to 1e-10; Γ0(4) scattering matrix functional eq
     verified; raw sum omits powers k≥1, area, constant, scattering/continuous, parity.
     Legitimate Bowen–Series/Ruelle coding for theta reflection orbifold, not raw word
     detector of Γ0(4) Maass eigenvalues.
7. **Lean Round27** (`lean-round27.md`): `CubicForestD23.lean` (322 lines) Q1,Q2,Q3,
   `Q2(x,y)=Q3(x,-y)`, coefficient-level `repCount Q2=repCount Q3`, primitive version,
   formal Z equality, `signedCoeff_eq_two_lCoeff`,
   `signedCoeff_eq_two_classCharacter`, C3 orthogonality, analytic gap documented.
   `ParabolicSubmonoid.lean` improved to 19/20 via 51-block certificate over 1..1023,
   cutoff1024, dyadic tails (`parabolic_height_summable`);
   `parabolic_height_summable_49_50` retained. False bracket not formalized; upper bound
   only. Build 8039 jobs, standard axioms, no sorry/admit/native_decide/new axioms.

## 1. Corrections to latest paper/plan

- Corollary D=23 identity correct; "forest" wording and raw detector claims corrected.
- Harmonic lower weights `S_{5/2}=S_{7/2}=0`; no positive-octant cusp unlocking; no BSD.
- Ruelle δ corrected `0.8289509287±2e-9`; spectral gap numerical only, not proved.
- Plan BGS misapplied; bracket `0.68<δ<0.72` false; correct actual δ and Lean upper
  bound 19/20.
- Tunnell vs quadruple-shell mismatch; exact counterexamples.
- Maass r2 wrong; group/length formula corrections.
- E8/octonions caveat; Leech primitive not entire.
- Lean scope table corrected.

## 2. Artifacts

- Reports: `round27/{latest-audit-plan,investigation1-d23-47,investigation2-bgs,investigation3-tunnell,investigation4-e8-harmonic,investigation5-selberg-maass,lean-round27}.md`
- Corrected paper: `paper/pythagorean-trees-rational-scaling-audited-v26.tex`
- Scripts/outputs: `experiments/pythagorean_zeta_round27_{inv1,congruence,bsd,e8_harmonic,selberg}.py`, `round27_audit.py`, outputs `output_round27_*`
- New Lean: `BerggrenZeta/CubicForestD23.lean`, updated `ParabolicSubmonoid.lean`.
- Public repo updated/pushed after final review.

## 3. Next steps (Round 28)

1. Update `paper/README.md`, README, ERRATA with corrected v26 paper and Round27
   results/addendum; push repo.
2. Formalize/verify `P8` harmonic identity in Lean if feasible (polynomial/exact
   combinatorics or E8 lattice model) or write a short note with exact P8 formula.
3. Extend `D=47`/`D=31` class-character identity to formal coefficient-level Lean
   (general C5/C3 class group) similar to `CubicForestD23`.
4. Prove/verify more rigorous Ruelle upper/lower bounds: Lean upper bound 19/20; try
   prove δ>some rational lower bound via finite open-set cylinder count/norm lower bound.
5. Clarify and possibly salvage Tunnell/harmonic relation: compare Tunnell ternary theta
   forms to `θ_Z3` shifts; no direct quadruple shell claim.
6. Fix remaining PGL non-simply-laced formula errata in paper/Lean.
