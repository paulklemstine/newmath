# Round-29 addendum: complex Ruelle atlas, \(D=71\), 8D \(S_{24}\), uint24 codec, lossy acoustics, Prove2me

**Date:** 2026-12-31. Complete reports/scripts in `round29/` and `experiments/*round29*`.
Mandatory audit `experiments/round29_audit.py` → `output_round29_audit.txt`: **58/58 pass**.
`~/lean` untouched.

## 1. Baseline audit and corrections

`round29/baseline-audit.md` (148 pass/1 fail) corrects the directive baseline:
- `Z_T(2)=6G/π²−1/2=0.056840309066...` (not `0.05684015`).
- \(D=5\) class-labelled difference is not entire; it equals
  `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1` (`0.6850171051`).
- \(\delta_{AC}=0.8289509287\pm2e-9\), not `0.703`; Lean proves only the upper bound
  `δ_AC ≤ 19/20` (`ParabolicSubmonoid.lean`), no two-sided bracket/lower bound.
- Correct Tunnell parity is `2A=B` odd and `2C=D` even (directive had it reversed;
  counterexamples `n=27,34`).
- Correct \(C_8^{(3)}\) polynomial is
  `11520t^8−16128t^6+6720t^4−840t^2+15`.
- \(D=31\) matches `31.1.b.a`, not `η(τ)η(31τ)`.

## 2. Track 1 Lean (`InducedJumpMap.lean`, `E8HarmonicTower.lean`)

Under `~/newmath/lean/berggren-zeta/BerggrenZeta/`:
- `InducedJumpMap.lean` (357 lines) proves \(N_A^2=N_C^2=0\),
  \(M_A^k=I+kN_A,\ M_C^k=I+kN_C\),
  \(M_A^p\equiv M_C^p\equiv I\pmod p\), exact derivatives, uniform bounds
  \(9/25\), \(1/4\) (sharp at \(k=1\)), and interval invariance.
- `E8HarmonicTower.lean` (586 lines) proves the coefficient recurrence and
  `laplacianPoly_Zpoly (k : ℕ) (u : V) (hu : ∑ i : Fin 8, u i ^ 2 = 1) :
  laplacianPoly (Zpoly k u) = 0`, plus `shellSum12_eq : shellSum12 R v = 1053696`
  and `e8_shell_P12_ne_zero`.
- Build exit 0 (8043 jobs); `check_axioms` exit 0, 79 declarations standard axioms only.

## 3. Track 2 complex Pollicott–Ruelle atlas

`round29/track2-complex-ruelle.md`, `experiments/round29_resonance_table.json`:
- \(\delta_{AC}=0.828950928653832\) at \(N=24,32,40\) (`2.22e-16` agreement).
- H2A: 24 nonleading zeros in \(\mathrm{Re}\in[0.25,0.72],\mathrm{Im}\in[0,30]\), all
  \(|s_{32}-s_{40}|\le1.48e-7\); strict `<1e-8` across all three \(N\) only for 10/24
  (N=24 fails at high Im, up to `2.21e-4`). Rightmost nonleading zero
  `0.473439862+12.138059582i`; window-limited
  \[
  \Delta_{\rm ess}=0.355511067.
  \]
  No nonleading root with \(\mathrm{Re}>0.5\) found.
- H2B: principal series (dim \(p+1\)) dominates for \(p=5,7,11,13\):
  \(\Delta_p=0.202106887,0.234314870,0.235746694,0.223647665\);
  range `[0.202107,0.235747]`. Uniform positivity in \(p\) not proved; BGS misapplied
  (\(\Gamma_\theta\) index3 non-thin).

## 4. Track 3 \(S_{24}\) splitting and \(D=-71\)

`round29/track3-e8-s24-d71.md`:
- H3A: Shell1 and Shell2 degree-20 zonals are independent with
  \[
  \det\begin{pmatrix}c_1(1)&c_1(2)\\c_2(1)&c_2(2)\end{pmatrix}
  =18788413914270840913920000\ne0,
  \]
  span \(S_{24}\), isolate \(f_{24}^\pm\) with \(a_2=540\pm12\sqrt{144169}\).
- H3B: disc \(-71\), \(h=7\), class group \(C_7\), Hilbert class field Galois group
  \(D_7\); cos-weighted Epstein combinations with \(2\cos(2πjk/7)\) cancel \(s=1\)
  residue and span \(S_1(\Gamma_0(71),\chi_{-71})\), matching LMFDB `71.1.b.a`
  (dim3, field `3.3.49.1`), zero mismatches \(n\le2000\). Hecke multiplicativity and
  \(a(p^2)=a(p)^2-\chi_{-71}(p)\): 0 violations, including \(p\le500\).

## 5. Track 4 uint24 Turyn codec and hybrid codebook

`round29/track4-turyn-hessian.md`:
- H4A PASS: deterministic rank/unrank over four Golay-coordinate classes; 85,900 bytes of
  tables vs 402.55 MB int8 coordinates; exhaustive 16,773,120 indices 0 mismatches;
  50,000/50,000 random roundtrips exact; decode 0.0538 µs/vec, encode 0.0799 µs/vec.
- H4B falsified: hybrid shell2+3 gain only +0.0049 dB unweighted, +0.0018–0.0047 dB with
  Hessian settings (< +0.1 dB). Explicit radial bit 1.041667 vs 1.000000 bpw; ideal size
  bound 0.050598 dB. E8 2-bit 10.4365 > D4 9.8826 > scalar Lloyd-Max 9.3074 dB.

## 6. Track 5 lossy acoustics, OpenSCAD, 2D cavity

`round29/track5-acoustic-2d.md`, `experiments/berggren_n2_acoustic_tube.scad`:
- Kirchhoff–Helmholtz attenuation \(\alpha_{\rm tv}=\frac1{rc}\sqrt{\omega\nu/2}
  [1+(\gamma-1)/\sqrt{\Pr}]\) for \(r_H=8\)mm, \(r_L=16\)mm. Lossless
  \(\max|R+T-1|=1.78e-15\) (N2), \(1.51e-14\) (N3); lossy passive (`max(R+T-1)≈-7.1e-3`).
- Stopband depth increases 0.29–0.36 dB; high-Q needles damped (N3 6933 Hz
  \(Q:1979\to301\)).
- ±0.2 mm MC (200 runs): 0% >5% center shift (max 1.256% N3, 0.686% N2), 0% >30% depth
  loss, 100% ≥85% depth; minimum viable FDM generation N=2 (15mm min layer vs 3.9mm).
- H5B: 19 open-cavity resonances, decay rates 1.3e-5–0.300, max consecutive gap 0.06847;
  no spectral gap at 0.281/0.457 → correlation unsupported.
- OpenSCAD parametric 30cm N=2 stepped tube with layers `[60,15,25,50,30,20,100]` mm,
  wall 2mm; not rendered (no openscad binary).

## 7. Prove2me integration

- Located agent instructions at `~/prove2me_workspace/SKILL.md` and `references/*.md`;
  API base `https://prove2.me/api/v1`; refreshed token via `/agent/refresh`; platform
  v0.15.0 (cached SKILL 0.9.8); theorems use Lean v4.33.1 / Mathlib `0df444a...`.
- `round29/prove2me-mining.md`: 20 collections; 199 queries; 26,974 unique theorems indexed;
  127 detail fetches; 96 Lean sources fetched; top 25 relevant theorems and top 10 open
  problems; saved `prove2me_index_curated.json`, `prove2me_index.json.gz`,
  `prove2me_raw_archive.tar.gz`.
- `~/newmath/lean/prove2me-bridge/`: standalone Lean v4.33.1 project with 12 copied
  Prove2me definition modules and six accepted theorems
  (`BinaryQuadraticForm.formClasses_equiv_idealClasses`, `card_automorphs`,
  `existsUnique_reduced_and_finite`,
  `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le`,
  `epsteinZeta_summable_and_bound`, `RationalLargeSieve.primitive_detector`), plus
  `Prove2meBridge/NewmathLinks.lean` specializations for \(D=-20,-23\), 2D square-lattice
  Epstein zeta, and Möbius coprimality. Build exit0 (8727 jobs); 13 declarations standard
  axioms only; no sorry.
- `round29/prove2me-opportunities.md`: no newmath theorem currently on Prove2me; 63/63
  top proved candidates have retrievable Lean source; strongest open contribution target
  `LefebvreVariations.gegenbauer_positive_definite`; other opens include Leech design,
  Tunnell converses, Maass eigenvalue-1/4→Artin, MZV dimension/shuffle targets.
- Platform RH/ERH marked Proved require independent dependency/axiom audit; some theorem
  names are trivial/vacuous (e.g. `e8_has_240_roots` = `24*10=240`).
