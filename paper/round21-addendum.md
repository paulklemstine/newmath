# Round-21 addendum: PGL Bruhat–Tits rational-scale height zeta and Lean Artin inverse bridge

**Date:** 2026-12-30. Results from `round21/pgl-height-zeta.md` and
`round21/lean-artin-inverse.md`. All files under `~/newmath`; `~/lean` untouched.

## 1. PGL height zeta as a new rational-scale family

From `round21/pgl-height-zeta.md` (script
`experiments/pythagorean_zeta_round21_pgl.py`): using the actual Catalog statements in
`PGLQuotient/HeightZeta*`, `ReciprocalZeroHarmonics/*`, `SublevelZeroEqDivisors`, and
`SelbergCensus`, the all-rank rational formula is
\[
F_d(w)=\frac{1+w+\cdots+w^{d-1}}{(q^d-1)P_{d-1}(q)\prod_{k=1}^{d-1}(q^k-w)}.
\]
All vertical pole lattices are
\[
s=dk+\frac{2\pi i m d}{\log q},\qquad k=1,\dots,d-1,\quad m\in\mathbb Z,
\]
with exact residues and zero lattice on \(\operatorname{Re}s=0\). This corrects the Round-20
deep-dive claim that only \(\operatorname{Re}s=d\) carries poles.

The exact log-periodic cusp-tail identity is
\[
M_d(T)=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}\,T^{-kd}q^{k\{d\log_q T\}},
\]
with sharp liminf/limsup, log-average \(-\operatorname{Res}_{s=d}Z_d/d\), and exact
Fourier/pole-lattice correspondence. Prior art `arXiv:2607.28433` treats a related
lattice-minima height model but leaves the periodic expansion open.

For the primitive quotient \(Z_d/\zeta(ds)\), one proves \(Z_d(\rho/d)\neq0\) for every
nontrivial zero \(\rho\) of \(\zeta\): hence scaled-zero poles/residues at \(\rho/d\) hold
with **no non-cancellation caveat**—the first family in our program where this is
automatic. This complements \(B_2/G_2/A_2\), theta lattices, cusp forms, and number fields.

Link to `ReciprocalZeroHarmonics`: scaled critical-line pair identity \(d/(1/4+t^2)\),
window certificates for 60 Riemann zeros and Maass poles, exact Vieta chords, and exact
vertical-lattice \(\coth\) identity. Calibration against Mayer/Selberg values:
\(R_1=0.3862636297730653\), \(\operatorname{Res}_{1/2}Z_S=-1.8876042733414095\); rational
PGL log-periodicity is distinguished from irregular Maass poles.

## 2. Lean formalization: Artin transport and formal number-field inverse

From `round21/lean-artin-inverse.md`, new modules under
`~/newmath/lean/rational-scale/RationalScale/`:

- `FormalDirichlet.lean`: formal Dirichlet algebra, recursive `dirInv`, formal quotient
  `dirQuot`, uniqueness, and `powScale` injectivity.
- `FormalLSeries.lean`: formal character-twisted factorization and inverse recovery:
  `formalL_factorization`, `formalL_recovered`
  (`powScale 4 (Lhat χ) = Qhat(χ)/Phat(χ)`), `formalL_recovery_at_pow`,
  `formalL_unique`, `formalP_recovered`, `formalP0_recovery`.
- `ArtinTransport.lean`: abstract `ArtinTransport C Gal` with
  `artin : Gal ≃* Multiplicative C`, character dictionary, `galoisL_transportChar`,
  orthogonality/recovery on both sides, transported inverse/`P_0` theorems.
- `HilbertClassField.lean`: copied Catalog `IsHilbertClassField` interface into
  `RationalScale.HilbertClassField` (namespace only changed).
- `ConcreteArtin.lean`: `hilbertTransport` from any `IsHilbertClassField K H`, all
  transport/recovery theorems instantiated; unconditional `ℚ` instance plus `C₂/C₃`
  (`ZMod 2`/`ZMod 3`) finite-group models.
- `ModelExample.lean`: explicit `unitZeta` model discharging the convolution hypothesis on
  every finite abelian group, with `C₂/C₃` recovery corollaries.

Verification: `lake build` exit 0 (8041 jobs); `scripts/check_axioms.lean` checks 146
declarations, all only `[propext, Classical.choice, Quot.sound]` or fewer; no
`sorry`/`admit`/`native_decide` in new files.

Honest limits: the ideal-pair gcd convolution `hconv` remains an input hypothesis except
for the `unitZeta` model; `IsHilbertClassField` is conditional; global class field theory
is not imported from `gln` (toolchain 4.34.1 mismatch); analytic \(L\)-functions are not
formalized; `C₂/C₃` are finite-group models, not actual quadratic class fields. Next
steps for `gln`/Catalog hooking (including real-place/total-positivity caveat for
`existence_theorem`) are recorded in the report.

## 3. Correction to Round 20

- Round-20 Catalog deep-dive claimed PGL poles only on \(\operatorname{Re}s=d\); corrected:
  vertical pole lattices \(s=dk+2\pi i m d/\log q\), \(k=1,\dots,d-1\).


## 4. Correction to vertical-pole residue divisor (Round 22)

In the primitive PGL quotient, the Round-21 claim that vertical pole residues at
`s_{k,m}=dk+2πimd/log q` are divided by `ζ(d²k)` holds only for `m=0`. For `m≠0` the
divisor is `ζ(d s_{k,m})`, verified numerically in `round22/pgl-numeric.md` (differences
up to 13.4% in tested cases). The pole lattice, non-cancellation, and cusp-tail identities
are unaffected.
