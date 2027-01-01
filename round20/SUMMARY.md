# Round 20 — summary: Catalog & AI-lab mining; usable formal assets, hidden gems, and new theorem candidates

**Date:** 2026-12-30. **Work:** five agents; read-only on `~/lean` and external repos;
all outputs under `~/newmath/`. Reports in `round20/`: `catalog-numbertheory.md`,
`catalog-applications.md`, `ai-lab-repos.md`, `catalog-formal-audit.md`,
`catalog-deepdive.md`; blueprint `~/newmath/lean/round20-blueprint.md`; audit copy/logs
under `~/newmath/lean/audit-catalog/` and `experiments/round20_*`.

## 0. Verdict

The Catalog and AI-lab repos contain substantial usable material that we have **not yet
exploited**, plus important warnings about stale/broken modules. The strongest combinations:

1. **Formalization bridge via `gln` + `formal-papers` + Catalog Hilbert class field chain**
   for our number-field class-group inverse theorem (`L_K(s,χ)=Qhat(χ;s/4)/Phat(χ;s/4)`)
   and Artin/Hilbert class field transport.
2. **Transfer of formal explicit-formula/Perron infrastructure** (`gln`, `formal-papers`)
   to our zero-sum theorem and smoothed/unweighted theorems; also function-field class
   number/Weil RH and ray-class Hecke–Tate continuation.
3. **New Catalog-derived theorem candidates**, especially:
   - Berggren hypotenuse zeta zero-collapse `Z_tree(ρ)=-1/2` at ζ/L(χ₄) zeros, plus scaled
     `Re s=1/4` smoothed theorem;
   - PGL Bruhat–Tits height zeta exact residue/periodic pole lattice/log-periodic cusp-tail
     identities;
   - Hilbert class field Dedekind-zeta factorization via our ideal-pair inverse;
   - reflection/root-number sign collapse for class-group `Q/P` quotients;
   - primitive E8 formula `r_prim(p)=240(p³+1)` iff `p` prime (repairs multiplicativity
     statement).
4. **Formal MZV/level-2 double-shuffle material in `formal-papers`** can help prove the
   extra level-2 relations at weights 12/16; **compact-surface Selberg zeta theory** can
   support Maass asymptotic.
5. **Catalog status map:** many usable compiled modules (Hilbert class field chain,
   `ReciprocalZeroHarmonics`, `PGLQuotient/HeightZeta`, `FunctionalEquationPrimitivity`,
   `SiegelWeilE8Theta`, Berggren zeta, etc.); broken `NumberTheory/Zeta`/
   `SpectralZeta`/`OrientedZeta` chain; `BerggrenPellComplete` uses 32 `native_decide`
   (nonstandard axioms in some proofs); major gaps in analytic Hecke/theta, curve
   Jacobian/zeta, Perron/explicit formula and MZV in Catalog.

## 1. Catalog NumberTheory/Algebra/Pythagorean scan (`catalog-numbertheory.md`)

- Scope: 2,705 `.lean` files / 660,823 lines in NumberTheory, Algebra, Pythagorean,
  Bridges; 241 auto-generated; zero comment-stripped `sorry`/`admit`/`axiom`; 85 files use
  `native_decide`; stale `Catalog.*` imports affect most `NumberTheory/`.
- **Top usable results:**
  - `Algebra/WittenZetaLeadingResidue.lean` (generic leading residue/transfer; our B₂/G₂
    instances are standalone copies under `catalog-additions/`).
  - `PGLQuotient/HeightZeta*.lean`: rational height zeta, sharp cusp tail, threshold,
    vertex volume.
  - `Algebra/ReciprocalZeroHarmonics/*`: Vieta/positivity, rationality/window, convergence.
  - `NumberTheory/OrientedZeta.lean` (oriented-double spectral zeta; chain broken per audit).
  - Solomon/Hall/Jordan counts; Hilbert class field Artin GL(1)/descent/capitulation;
    Pythagorean Hilbert class field + cyclotomic Frobenius; Langlands symmetric powers;
    Ihara local factor/Hecke recursion; metrified graph Jacobian/reduced divisors.
- **8 projects:** PGL primitive rational-scale zeta; cusp-tail vs Maass/Selberg calibration;
  Vieta certificates for explicit zero-sums; Artin transport + capitulation; Solomon local
  class-group moments; CM symmetric-power Euler checks; graph/tropical Jacobian vs
  function-field Jacobian; eta-quotient Newton recursion for theta/angle series.
- **Caveats:** duplicate/auto stubs, vacuous `sharpAsymptoticGapConjecture`, unproved
  `RiemannRochHolds`, stale imports; do not treat generated reports as proofs.

## 2. Catalog Applications/Novelty/Physics/Geometry scan (`catalog-applications.md`)

- Scope: 5,338 `.lean` files, ~1.1M lines, 76k declarations across Applications, Novelty,
  Physics, Geometry, Combinatorics, Probability, Cryptography, Tropical, EML, Logic,
  Shared, Speculative, MachineLearning.
- **15 hidden gems** include: tropical graph Jacobians; tropical moduli dimension bounds;
  Teichmüller systole/length spectrum; Berggren boundary Hecke spectrum; Artin–Mazur/Ruelle
  transfer models; weight-monodromy Massey vanishing; Hodge filtration completeness;
  mirror-symmetry Newton polygons; Betti–Whittaker period signs; braiding/TQFT state sums;
  Schubert flag/Grassmannian counts; elliptic Frobenius moments; covering-radius/
  shifted-theta/E8 arithmetic; PRNG/LFSR/hash limits.
- **8 hypotheses:** (i) tropical graph Jacobian vs function-field Jacobian inverse;
  (ii) Artin–Mazur/Ruelle transfer model linked to Maass/primes; (iii) Teichmüller length
  spectrum ↔ Maass eigenvalues; (iv) E8/covering-radius shifted-theta arithmetic for
  primitive vectors; (v) Berggren boundary Hecke spectrum ↔ cusp/CM forms; (vi) elliptic
  Frobenius moments ↔ class-group/primitive counts; (vii) Schubert flags/height zeta;
  (viii) Hilbert class field/weight-monodromy/Massey.
- Blueprint `lean/round20-blueprint.md`; warnings about wrappers/duplicates/stubs.

## 3. AI-lab external repos (`ai-lab-repos.md`)

- **`gln`** (strongest directly usable): proved global class field theory
  (`existence_theorem`, `artin_reciprocity`, `chebotarev`), Perron kernels/effective
  zero-free-region estimates, Hecke L-function continuation, completed Dedekind zeta via
  Arakelov theta, Hecke operators.
- **`formal-papers`**: unconditional Selberg-class explicit formula; compact-surface
  Selberg zeta theory; ray-class Hecke–Tate continuation and smooth explicit formula;
  general L-function convexity; smoothed Perron kernel; MZV double-shuffle/level-2 finite
  identities; function-field class-number/Weil RH results. **Warning:** 51 `megatheorem`
  pillar files (RH/GRH/motivic descent) are not proved inputs.
- **`formal-math/zeta23`:** detailed explicit-formula/zero-counting/2-3 theorem blueprint
  (different toolchain, not rebuilt).
- **`openai-math-full` beyond 384:** family 003 quasi-RH and BSD/elliptic RH families; no
  class-group/primitive-count or MZV infrastructure displacing the above.
- **`crypto-notes`, `formal-math` lattices/3SUM/ETH/VPNP:** orthogonal; crypto note 000182
  is GRH polynomial factoring (not integer factoring).
- 20 theorem/resource entries with exact paths/declarations and 10 combination projects.

## 4. Catalog formal audit (`catalog-formal-audit.md`)

Compilation was checked in a new standalone copy `~/newmath/lean/audit-catalog/` (no
writes to `~/lean`).

**Usable compiled standard-axiom modules:**
- Hilbert class field chain (under `Catalog/` prefix) and
  `Pythagorean/NumberTheory/HilbertClassField`;
- `Novelty/FunctionalEquationPrimitivity{Deep}`;
- `Algebra/WittenZetaLeadingResidue`;
- all six `Algebra/ReciprocalZeroHarmonics/*`;
- `PGLQuotient/HeightZeta*`;
- `Computation/BerggrenZeta*` (six files);
- `SiegelWeilE8Theta*`;
- Langlands `IdeleClassGroup`/`EisensteinPole`;
- BSD/WeilDualitySign files;
- `EllipticPointCount`/`SecondMoment`;
- NahmSums.

**Broken/stale:** `NumberTheory/Zeta`, `SpectralZeta`, `OrientedZeta` chain fails because
`NumberTheory/Basic.lean` was overwritten by `QKummer` (`Mobius.MInt` undefined,
`Factorization` fails); stale `Catalog.*` imports.

**Nonstandard axioms:** `Algebra/BerggrenPellComplete.lean` uses 32 `native_decide` proofs;
`B2iter_1` depends on `[Lean.ofReduceBool, Lean.trustCompiler]`. (Our standalone
`catalog-additions` copies it; do not treat that dependency as standard-axiom safe if
using those proofs; our main B₂/G₂ Witten and spine theorems checked standard axioms.)
**Major gaps:** no analytic Hecke/theta modular forms, algebraic-curve
Jacobian/zeta, analytic Perron/explicit formula, or MZV/period formalization in Catalog.
**Blueprint:** three projects under `~/newmath/lean/`: extend `rational-scale` for Artin
transport/recovery, extend `berggren-zeta` with tree-bijection bridge, new
`zeta-functional-forms` for functional equations/curve Frobenius/theta-Hecke arithmetic.

## 5. Deep-dive theorem candidates (`catalog-deepdive.md`)

Audited Lean source clusters: `ReciprocalZeroHarmonics`,
`SublevelZeroEqDivisors`, `SpectralZeta/OrientedZeta/Zeta`, `PGLQuotient/HeightZeta`,
`FunctionalEquationPrimitivity`, `Applications/SelbergCensus`, Berggren, Hecke/modular/
theta/class-field files.

**Top 5 candidates:**
1. **Berggren hypotenuse zeta zero-collapse:** exact
   `Z_tree(ρ) = -1/2` at zeros of `ζ`/`L(χ₄)` (from closed form
   `Z(s)=1/2(ζ(s)L(s,χ4)/((1+2^{-s})ζ(2s))-1)`), plus scaled-pole smoothed theorem at
   `Re s=1/4` and `N(H)~H/(2π)`. Check:numerator zero makes first term zero; denominator
   finite at relevant zeros; exact. New packaging/connection to Catalog.
2. **PGL Bruhat–Tits height zeta:** exact residue formula for all ranks, periodic vertical
   pole lattice, exact log-periodic cusp-tail identity (rank-2 closed form verified).
3. **Hilbert class field Dedekind-zeta factorization** via ideal-pair inverse theorem
   (`L_K(s,χ)` factorization and chord/Vieta corollary).
4. **Reflection/root-number sign collapse** for class-group `Q/P` quotients, combining
   `FunctionalEquationPrimitivity` and `JacobiGaussPhaseCollapse`.
5. **Primitive E8 representation formula:** `r_prim(p)=240(p³+1)` iff `p` prime
   (`p≥2`), repairing multiplicativity; direct from
   `r_prim(n)=240 n³∏_{p|n}(1+p^{-3})`.

## 6. Best next research moves (Round 21)

1. **Formalize number-field inverse + Artin transport** using `gln`/`formal-papers` and
   Catalog Hilbert class field chain in a new standalone project under
   `~/newmath/lean/` (not `~/lean`): prove at least the finite-abelian convolution and
   Artin/completed-zeta factorization; blueprint `lean/round20-blueprint.md`.
2. **Exploit PGL height zeta + ReciprocalZeroHarmonics** for a new rank-general
   rational-scale family and log-periodic cusp-tail/explicit formula; compare with
   Maass/Selberg cusp tails (`Applications/SelbergCensus`, `formal-papers` compact-surface
   Selberg zeta).
3. **Use `formal-papers` MZV/level-2 double-shuffle material** to attack the remaining
   weight-12/16 relations and period-polynomial proof.
4. **Transfer `gln`/`formal-papers` Perron/zero-sum/convolution machinery** to formalize or
   sharpen our explicit zero-sum theorem and number-field Perron results.
5. **Tropical graph Jacobian / reduced divisor + Wieferich/elliptic Frobenius moments**:
   test new inverse identities linking graph Jacobians/class groups to metric graph zeta
   zeros; connect to function-field inverse theorem.
6. **Avoid dead/broken Catalog files** (`NumberTheory/Zeta`, `SpectralZeta`,
   `OrientedZeta`); use copied/compiled modules or new standalone projects.

## 7. Artifact map

- Reports: `round20/{catalog-numbertheory,catalog-applications,ai-lab-repos,catalog-formal-audit,catalog-deepdive}.md`
- Blueprint: `~/newmath/lean/round20-blueprint.md`
- Audit build: `~/newmath/lean/audit-catalog/`
- Scripts/logs: `experiments/round20_*`
- `~/lean` status: clean; no files created/modified there.
