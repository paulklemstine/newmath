# Round 10 — a unified framework: lattices, root systems, primitivity, and Riemann zeros at rational scales

**Date:** 2026-12-30. **Role:** theory-architecture subagent. **Inputs:** `round9/*`,
`round8/connections.md`, `paper/short-paper.md`, catalog audit. **Scripts:** none new;
`Σ_{gcd(j,k)=1}[jk(j+k)]^{-2}=1/3` was verified numerically here.
## 0. Verdict up front
There is a real, reasonably tight framework, but it is **not one mysterious master zeta**.
It has three layers: (1) a **lattice/character axis** (`O_K`, norm form degree 2,
class-group and Hecke characters) yielding Dedekind/Hecke/class-group L-functions and
weight-1/CM newforms; (2) a **root-system/chamber axis** (`Φ`, product of a subset `S` of
positive roots, Witten zeta), where the B₂ chamber contains the legs (`A₁×A₁` pairs), the
A₂ cubic (degree 3), and the area (`B₂`, degree 4), with G₂ (degree 6) the next formal
ray; and (3) **one bridge, the primitivity operator**: for a homogeneous height `F` of
degree `d` on primitive lattice points, `Z_prim(s)=Z_all(s)/ζ(ds)` up to finite local
factors. Hence `1/ζ(ds)` installs poles at `ρ/d`: **Riemann zeros at rational scale
`1/d`**. This is the genuinely new organizing principle; elementary to state, conditional
on continuation + RH to apply, and it unifies every discovery so far.

Ranking the prompt's suggestions: **(3) scaled zeros = strongest**; (2) primitivity is
true and clean but elementary ("quotient by `G_m`", no complete intersection needed);
(1) the master zeta/diagram is useful only as a **two-variable chamber zeta** whose
boundary slices are our theorems; (4) catalog links are mostly finite templates, one
directly reusable Witten file. Do not claim triangle families for A₂/G₂ Witten invariants
or a literal universal zeta; those are speculative.
## 1. The two-axis diagram
```
                    LATTICE / CHARACTER AXIS (rank 2)
  lattice L=O_K, norm Q (deg 2), finite-index characters chi, harmonic H_k
        |                         |                           |
        | a=0: norm height        | class-group chi (finite)   | Hecke chi_infty (type k)
        v                         v                           v
  Dedekind zeta L(s,chi_D)   weight-1 dihedral newform    CM newform weight k+1
  (Q(i), Q(sqrt-3))          (D=-47 -> 47.1.b.a)         (4.5.b.a, 3.7.b.a)
        |                         |                           |
        +-------------------------+---------------------------+
                                  |  common denominator zeta(2s)
                                  v  (primitive norm points; poles at rho/2)
  =====================================================================
                    ROOT-SYSTEM / CHAMBER AXIS (rank 2)
  positive roots of B2 in the chamber m>n>0:  m-n, n, m, m+n
        subsets S of these four linear forms (height product, degree |S|):
          |S|=1  linear form ............ scale 1   (visible simplex)
          |S|=2  orthogonal pair ........ scale 2   legs: m*n and (m-n)(m+n) -> zeta(s)^2/zeta(2s)
          |S|=3  A2 triple n(m-n)m ..... scale 3   A2 Witten cubic -> rho/3
          |S|=4  all four = area Delta .. scale 4   B2 Witten -> rho/4
  A2 chamber gives the Eisensteinian norm Q=m^2+mn+n^2 and A2 Witten cubic.
  G2 (6 positive roots): formal primitive Witten zeta -> rho/6 [no triangle family yet].
```
**Where the same ring appears twice.** `Z[i]` is the square/B₂ lattice; `Z[ω]` is the
hexagonal A₂ lattice. On each, the degree-2 norm gives the hypotenuse-type zeta, while
the degree-`N` product of positive roots gives the Witten zeta. The diagram has a genuine
intersection, but the norm quadratic and the Witten product are **different height
functions on the same chamber**, not two specializations of one univariate formula.
## 2. A precise "master zeta": the two-variable B₂ chamber zeta
On `C={(m,n): m>n>0, m+n odd}`, let `D=mn(m−n)(m+n)` (area), `Q=m²+n²` (norm), let `χ`
be a character of `Z[i]`, and `H_k(m,n)=Re((m+in)^k)`. For `Re s, Re u` large define
```
Z_{B2}(s,u;k,χ) = Σ_{(m,n)∈C, gcd(m,n)=1} χ(m+in) H_k(m,n) Q(m,n)^{-s} D(m,n)^{-u} .
```
Its boundary slices are **exactly** our theorem list:

| slice | choice | value | degree / denominator | poles on `Re s>0` |
|---|---|---|---|---|
| hypotenuse | `u=0,k=0,χ=1` | `½(ζ(s)L(s,χ₄)/((1+2^{-s})ζ(2s))−1)` | d=2: `(1+2^{-s})ζ(2s)` | `1`, `ρ/2`, log-periodic `Re=0` |
| area | `s=0,u=1,k=0,χ=1` | `A_all(u)/((1+2^{-2u})ζ(4u))`, `A_all=ξ_{B2}` | d=4: `(1+2^{-2u})ζ(4u)` | `1/2,1/3,ρ/4`, log-periodic |
| legs | `D→(m−n)(m+n)` or `D→mn` | `½((1−2^{-s})/(1+2^{-s})·ζ(s)²/ζ(2s)−1)`, `2^{-2s}ζ(s)²/((1+2^{-s})ζ(2s))` | d=2: `ζ(2s)` | `1` (double), `ρ/2` |
| angle twist | `u=0,H_k,k∈4Z` | `½(L(s,f_k)/((1+ε_k2^{-s})ζ(2s))−1)` | d=2: `ζ(2s)` | `ρ/2`, log-periodic `Re=0` |
| `A₂` cubic | `D→n(m−n)m` | `ξ_{A2}/ζ(3s)`, `ξ_{A2}=Σ[dn(d+n)]^{-s}` | d=3: `ζ(3s)` | `2/3`, `1/2` (q₂), `ρ/3` |

For `A₂`, the norm slice is the Eisensteinian forest
`½(ζ(s)L(s,χ_{−3})/((1+3^{-s})ζ(2s))−1)`; the harmonic slice with `6|k` is `3.(k+1).b.a`.

**Verdict.** The two-variable object is well-defined and gives exact boundary identities;
its interior `s,u>0` is an open Shintani/PVS problem (continuation unknown). It does
**not** give an `A₂/G₂` triangle interpretation: the A₂ cubic `n(m−n)m` is a Witten
dimension polynomial with no known enumeration problem, and G₂ is purely formal. Use the
diagram as structure, not as a new theorem about triangles.
## 3. The primitivity theorem and scaled-zero transfer
**Setup.** Let `M⊂Z_{>0}` be a multiplicative monoid containing all large integers
(usually `M=Z_{>0}`, or the odd integers), `C⊂R_{>0}^n` a cone closed under positive
scaling, and `F` homogeneous of degree `d>0`, positive on `C`, with `F(gx)=g^d F(x)`.
Let `Γ` be a finite symmetry group preserving `F,C`, `D` a fundamental domain for `Γ`.
Assume every `x∈C∩Z^n` has a unique decomposition `x=g·γ·x₀` with `g∈M`, `γ∈Γ`,
`x₀∈D∩Z^n` primitive (`gcd` of coordinates `1`).

**Theorem 1 (Primitivity / scalar quotient).** With
`Z_F(s)=Σ_{x∈C∩Z^n/Γ}F(x)^{-s}` and `Z_F^{prim}(s)=Σ_{x∈D, x primitive}F(x)^{-s}`,
wherever the sums converge absolutely,
```
Z_F(s) = ζ_M(ds) · Z_F^{prim}(s),      ζ_M(ds) := Σ_{g∈M} g^{-ds}.
```
For `M=Z_{>0}`, `Z_F^{prim}=Z_F/ζ(ds)`; for odd `M`, `Z_F^{prim}=Z_F/[(1−2^{-ds})ζ(ds)]`.
No complete intersection or algebraic structure is needed: this is the height-zeta
shadow of the quotient by homotheties `G_m`. In adelic language primitive points are the
`G_m`-orbits; the global `ζ(ds)` is exactly the removed scaling Euler product.
**Proof.** Substitute `F(gγx₀)=g^d F(x₀)` and sum the Euler series over `g∈M`. ∎

**Three checks.**
(a) *Hypotenuse*: `F=m²+n²`, `d=2`; the lattice-point zeta over `(m,n)≠(0,0)` is
`4ζ(s)L(s,χ₄)`; restricting to odd-norm primitive Gaussian integers gives the
`(1+2^{-s})` factor (ramified prime `1+i`), so `Z=Z_F/[(1+2^{-s})ζ(2s)]`.
(b) *Area*: `F=D=dn(d+n)(d+2n)`, `d=4`, seeds have `d` odd. Scaling is by odd `g`, so
`A_odd=(1−2^{-4s})ζ(4s)Z_Δ`. Since `A_even=2^{-2s}A_all` (set `d=2e`, relabel `e↔n`),
`A_odd=(1−2^{-2s})A_all`; cancelling `(1−2^{-2s})` gives
`Z_Δ=A_all/[(1+2^{-2s})ζ(4s)]`, explaining every factor.
(c) *Class-group norm*: `F=Q_K(a,b)`, `d=2`; `Z_Q=Σ_{(a,b)≠0}Q_K(a,b)^{-s}` and
primitive points are primitive elements of `O_K`, so `P_K=Z_Q/ζ(2s)`. Character
orthogonality on `Cl(K)` gives `Z_Q=(w_K/h_K)Σ_χ L_K(s,χ)`, hence the class-group
formula. ∎

**Theorem 2 (Scaled-zero transfer; conditional).** Retain the setup, and suppose:
(i) `Z_F(s)` has meromorphic continuation to `Re s>σ` with moderate vertical growth,
and its poles in `Re s>1/(2d)` are known, at points `s_j`; (ii) RH holds for `ζ` (or GRH
for `L(s,χ²)` if the primitive condition is twisted by `χ²`), and `Z_F(ρ/d)≠0` for
nontrivial zeros `ρ` (non-cancellation). Then with
`N_F(X)=#{x₀ primitive: F(x₀)≤X}` and `c_j=Res_{s_j}Z_F^{prim}(s)`,
```
N_F(X) = Σ_j c_j X^{s_j}/s_j
       + Σ_ρ [ Z_F(ρ/d) / (ρ ζ'(ρ)) ] X^{ρ/d} + (lower poles/log-periodic) + O(X^{-η})
       = Σ_j c_j X^{s_j}/s_j + O(X^{1/(2d)+ε})   for every ε>0.
```
**Proof schema.** Perron:
`N_F(X)=(1/2πi)∫ Z_F(s)/[ζ(ds)] · X^s ds/s`. Shift the contour to `Re s=1/(2d)+ε`.
Under RH `ζ(ds)` has no zeros there and the standard bound
`1/ζ(σ+it)=O(t^ε)` (`σ≥1/2+ε`) plus moderate growth of `Z_F` makes the vertical
integral `O(X^{1/(2d)+ε})`. Residues of `1/ζ(ds)` at `s=ρ/d` are
`1/[d ζ'(ρ)(s−ρ/d)]`, giving the stated coefficient. ∎

**Caveats.** If `Z_F` itself contains `ζ(ds)` as a factor, a zero can cancel a pole of
`1/ζ(ds)` (e.g. `F(x)=x` on `Z_{>0}`: `Z_F=ζ(s)`, `Z_prim=1`); this is the
non-cancellation hypothesis. Local factors at bad primes (`1+2^{-2s}`, `1+3^{-s}`) only
add poles on `Re=0`; for `d=2` forms with real linear factors `Z_F` has double poles at
`1`, which are main terms. For generic binary forms of degree `d≥4`, continuation of
`Z_F` is unknown; the theorem is an organizing statement unless continuation is supplied.
## 4. Riemann zeros at rational scales: the scale table
The scale is the **degree `d` of the height function**, not the dimension of the ambient
lattice. (Correction to a natural guess: primitive lattice points in a ball of radius
`R` in `R^n` have height degree `1`, so their Dirichlet series in `R` has zeros at
`ρ/1=ρ`, error `R^{1/2+ε}` under RH, not at `ρ/n`.) The scaled zeros are those of the
**denominator** `ζ(ds)` (or `L(ds,χ²)` if the primitivity condition itself is twisted);
zeros of numerator L-functions are zeros of the primitive zeta, not poles.

| d | height `F` / source | all-points zeta `Z_F` | scaled poles | RH/GRH error | status |
|---:|---|---|---|---|---|
| 1 | `x+y` on `Z_{>0}²` (visible simplex) | `ζ(s−1)−ζ(s)` | `ρ` | `O(X^{1/2+ε})` | provable now; Perron + 1/ζ |
| 2 | `m²+n²` (hypotenuse, `Q(i)`) | `ζ(s)L(s,χ₄)` (×4 units) | `ρ/2` | `O(X^{1/4+ε})` | ingredients known; Perron |
| 2 | odd/even legs `m²−n²`, `mn` | `ζ(s)²` (with parity `p=2`) | `ρ/2` | `O(X^{1/4+ε})` | same |
| 2 | `m²+mn+n²` (Eisensteinian) | `ζ(s)L(s,χ_{−3})` | `ρ/2` | `O(X^{1/4+ε})` | same |
| 2 | `Q_K(a,b)` (any imaginary quadratic) | `(w_K/h_K)Σ_χ L_K(s,χ)` | `ρ/2` | `O(X^{1/4+ε})` | proved; RH for ζ only |
| 2 | `H_k` angle twist, `k∈w_KZ` | `w_K L(s−k/2,ψ_k)` | `ρ/2` | `O(X^{1/4+ε})` | proved (Hecke); tree dict. new |
| 2 | Dirichlet twist `χ` of hypotenuse | `L(s,χ)L(s,χχ₄)` | `ρ_{χ²}/2` | `O(X^{1/4+ε})` GRH | classical; `χ²=1` gives `ρ/2` |
| 3 | `dn(d+n)` (`A₂` Witten cubic) | `ξ_{A2}(s)` | `ρ/3` | `O(X^{1/6+ε})` | continuation known; **testable** |
| 4 | `mn(m²−n²)` (area, `B₂` Witten) | `ξ_{B2}=A_all` | `ρ/4` | `O(X^{1/8+ε})` | main theorem; contour gap |
| 6 | G₂ Witten product | `ξ_{G2}(s)` | `ρ/6` | `O(X^{1/12+ε})` | formal; no triangle count |
| 2 | perimeter `2m(m+n)` (ordered parity) | no Euler product collapse | `ρ/2` if continuation | `O(X^{1/4+ε})` | testable conditional example |

**Exact new check for the `d=3` ray.** `ξ_{A2}(s)=Σ_{j,k≥1}[jk(j+k)]^{-s}`; Witten/Zagier
at `s=2` gives `ξ_{A2}(2)=π⁶/2835`. Theorem 1 gives
`Σ_{gcd(j,k)=1}[jk(j+k)]^{-2}=ξ_{A2}(2)/ζ(6)=(π⁶/2835)/(π⁶/945)=1/3` (verified
numerically to `3×10^{-10}` in a `2000×2000` box). The same mechanism predicts primitive
cubic poles at `ρ/3` (`Re=1/6`), plus A₂ Witten poles `2/3` and `1/2` (q₂).

**Spectral staircase.** For each degree `d`, `1/ζ(ds)` has a ladder `s=ρ/d` on
`Re=1/(2d)` (RH) and trivial zeros at `s=−2n/d`. In one problem several `d` can be
visible: B₂ area has `Re=1/8` (`d=4`) and `Re=0` log-periodic poles from `1+2^{-2s}`;
hypotenuse has `Re=1/4`. A **scale spectrum** is the set of degrees of homogeneous
height forms visible in the primitive zeta; §8 conjectures it is controlled by the
degrees of the invariant ring/base locus.
## 5. Newforms and class groups on the lattice axis
Both newform families are **automorphic induction from `K` to `Q`**; this unifies them
with the class-group zeta but adds no new functoriality:

| input character | L-function | output | example |
|---|---|---|---|
| finite-order `χ:Cl(K)→C^×` | `L_K(s,χ)`, with `L_K(s,χ̄)=L_K(s,χ)` for the real pair | weight 1 dihedral newform `Ind_K^Q χ`, field `Q(χ)` | `D=−47, Cl=C₅` → `47.1.b.a` (dim 2 over `Q(√5)`), trace match `n≤2000` |
| algebraic Hecke char `ψ_k` of `K=Q(i)` / `Q(√−3)`, infinity type `k`, `w_K|k` | `L(s−k/2,ψ_k)` | weight `k+1`, level `4`/`3`, character `χ_D`, CM by `K` | `4.5.b.a, 4.9.b.a, 4.13.b.a, 4.17.b.a`; `3.7.b.a, 3.13.b.a, 3.19.b.a` |
| Dirichlet `χ` on rational primes | `L(s,χ)L(s,χχ₄)` | product of GL1 (not a newform) | AP twists `Z_ψ` |

Exact dictionary: `Θ_k=Σ_{z∈O_K}H_k(z)q^{N(z)}=w_K f_k` (`H_k=Re(z^k)`, `w_K|k`), and
the primitive tree series is
`T_k(u)=½( L(u+k/2,f_k)/((1+ε_k p^{-u})ζ(2u))−1 )` with `(p,ε_k)=(2,(-1)^{k/4})` or
`(3,(-1)^{k/6})`. The denominator `ζ(2u)` is Theorem 1 at `d=2`; `(1+ε_k p^{-u})` is the
local ramified-prime factor. The weight jump: `H_k` has degree `k` and the theta variable
has degree `2` in `(m,n)`, so modular weight `(2/2)+k=k+1`.
## 6. Catalog links (minimal, honest)
| framework piece | catalog asset | concrete build |
|---|---|---|
| Witten residue / `B₂` invariants / primitivity | `Algebra/WittenZetaLeadingResidue.lean` (`RootInvariants`, `universalLeadingResidue`, `ordinary_residue_from_normalized`) | `B2 : RootInvariants` (`rank=2, coxeter=4, properDegrees=[2], weylOrder=8, cartanDet=2`), residue `Γ(1/4)²/(8√(2π))`, `SecondPoleData` at `q₂=1/3`; state Theorem 1 abstractly |
| lattice/class-group axis | `Algebra/ClassGroupResidueDial*`, `ClassGroupDialBoundary`, `Novelty/ImaginaryQuadraticPrimeZeta*` | add `D=−47` forms/`C₅` table; lift `primeIdealZetaG` to class-group character sums |
| newform axis | `Bridges/NeuralCoding/LanglandsGL2.lean`, `GaussianRigidCM`, `EisensteinRepresentation`, `RigidCY3Modularity`, `QuadraticHecke` | instantiate `HeckeEigenform` for `4.5.b.a` (5,4), `3.7.b.a` (7,3), `47.1.b.a` (trace over `Q(√5)`); extend `QuadraticHecke` to mod 4 |
| scaled-zero analysis | `Algebra/ReciprocalZeroHarmonics/*`, `Barrier.lean` | add a `scaledZero d ρ := ρ/d` multiset and a finite smoothed Perron statement; `Barrier` gives zero-free language, not a proof |
| tree seeds → primitive lattice | `Computation/BerggrenZeta*`, `Novelty/BerggrenTree*`, `Bridges/BerggrenLatticeReduction` | connect `berggren_closed_form` to the primitive norm formula and parity factor; choose one canonical seed API |
| bivariate chamber zeta | `Algebra/WeylDirichletDecomposition/OrbitBasis`, `RhoDominantCartan` (simply-laced only) | `B₂` is non-simply-laced; needs a new Cartan/chamber definition |
| lattice geometry / tropical / symmetric powers | `Novelty/DiophantineLattice*` (`covRad`, `binary_covering_radius_eq`), `Bridges/TropicalSatake*`, `Shared/LanglandsSymmetricPower` | conceptual only: square/hexagonal are the two extremal rank-2 covering lattices; `H_k` is a matrix coefficient of `Sym^k`; tropicalization of the chamber zeta is future work, not a result |

Convention traps already documented (`B₂`=Berggren matrix, finite "Hecke" averaging,
shifted lattice "theta", Perron–Frobenius "Perron") still apply.
## 7. Five theorems, ranked, and next experiments
**T1 — Primitivity theorem (Theorem 1; provable now).** Five-line proof; supplies the
denominator mechanism for every case. Certainty/cost rank 1; low standalone novelty
(folklore in special cases), but it is the framework axiom.
**T2 — Scaled-zero transfer (Theorem 2; conditional).** The "profound" engine: applied to
`B₂` it is the `O(X^{1/8+ε})` area theorem; applied to `A₂` it predicts `O(X^{1/6+ε})`
for primitive cubic sums; applied to class-group elements it gives `O(X^{1/4+ε})` under
RH (no GRH for the untwisted `ζ(2s)` denominator). Payoff rank 1; proof needs the
contour/growth lemma.
**T3 — Root-subset ladder identities (B₂, A₂, G₂).** On the chamber with
`F=∏_{α∈S}α`: `ξ_Φ/ζ(Ns)` is the primitive Witten zeta (local bad-prime factors if a
congruence sector is chosen); B₂ odd `d` gives area plus `(1+2^{-2s})`; A₂ gives
`Σ_{gcd=1}[jk(j+k)]^{-2}=1/3`; G₂ gives a formal primitive zeta with `ζ(6s)` denominator
and rational even values. Provable for rational values (Witten/Zagier), new packing for
A₂/G₂, triangle meaning only for B₂.
**T4 — Character/newform dictionary (Theorem 1 on `O_K` + Theorem 6.1 + Hecke).**
`P_K=(w_K/(h_Kζ(2s)))Σ_χ L_K(s,χ)`, `Res P_K=12/(π√|D|)`, `Θ_k=w_K f_k`,
`T_k=½(L(u+k/2,f_k)/((1+εp^{-u})ζ(2u))−1)`. Rigorous; mechanism classical, explicit
dictionary and matches new. Rank 2.
**T5 — Exact scale-1/scale-2 explicit formulas (visible simplex, AP twists).**
For `F=x+y` on `Z_{>0}²`, `Z_prim=(ζ(s−1)−ζ(s))/ζ(s)` and under RH
`#{(x,y) primitive: x+y≤X}=X²/(2ζ(2))+O(X^{1/2+ε})`; for `F=Q_K` similarly
`O(X^{1/4+ε})` under RH. Provable now, a useful Perron testbed for the catalog. Rank 3.

**Next experiments (cheap → expensive).**
1. Numerically test `Σ_{gcd(d,n)=1, dn(d+n)≤X}1 = cX^{2/3}+c'X^{1/2}+O(X^{1/6})`
   (A₂ cubic); fit residual `RMS/X^{1/6}` in windows, as round 9 did for `X^{1/8}`.
2. Check `Σ_{gcd(j,k)=1}[jk(j+k)]^{-2}=1/3` and higher `ξ_{A2}(2m)/ζ(6m)` with direct
   primitive sums.
3. Repeat for `G₂`: compute `ξ_{G2}(2)/ζ(12)` and check rationality; no counting
   interpretation needed to verify the identity.
4. Verify the A₂ Witten second pole at `1/2` and the order of poles above `Re=1/6`.
5. Seek a closed form for the perimeter `d=2` series and test whether `ρ/2` poles are
   visible in `RMS/X^{1/4}`.
6. Compute `A_all(ρ/4)` and first zero-sum terms; compare with `P(X)` residuals
   (`round9` has the scaling; individual frequencies remain unresolved).
7. Formalize T1 and the B₂ `RootInvariants` instance in Lean; then T5 as a Perron warm-up.
## 8. One grand conjecture (speculative, falsifiable)
**Scale-spectrum conjecture.** Let `(G,V)` be a reductive prehomogeneous vector space
over `Q` with relative invariant `F` of degree `d>0` (or a graded affine cone with a
homogeneous height `F` and finite symmetry group), and let `Z_F(s)` be the height zeta of
integral points in a rational cone. Assume `Z_F` has meromorphic continuation of
moderate growth. Then:
(i) `Z_F^{prim}=Z_F/ζ(ds)` up to finitely many bad-prime Euler factors (Theorem 1);
(ii) in `Re s>0`, every pole of `Z_F^{prim}` that is not a pole of `Z_F` lies at `ρ/d`
for a nontrivial zero `ρ` of `ζ` (or `ρ_χ/d` when primitivity is twisted by `χ²`), and
no such pole is cancelled;
(iii) under RH/GRH, after subtracting the finitely many geometric poles of `Z_F`, the
lattice-point error is `O(X^{1/(2d)+ε})`; the relevant degrees are those of the
homogeneous relatives/invariants, so a rank-`r` root-system Witten zeta has scale
`d=N=|Φ⁺|` (`N=2,3,4,6` for `A₁×A₁,A₂,B₂,G₂`) while the quadratic/norm axis has `d=2`.

This is deliberately broad. Part (i) is Theorem 1; (iii) is conditional on continuation
and RH. The risk is (ii): a PVS can have zeros of `Z_F` cancelling a `ρ/d` pole, or extra
poles from singular strata. First falsifiable tests are `A₂` and `G₂` (Witten continuation
known), then binary cubics (Shintani), then quartic/quintic forms (continuation open).

**Honest calibration.** This is an organizing principle, not a proof of RH, not new
functoriality, not a new L-function. Novel-looking claims: (a) the systematic "zeros at
rational scale `1/d`" ladder across degrees, (b) the exact B₂/area realization with
parity/local factors, (c) explicit CM/class-group dictionaries. Hecke theta series,
Witten values, Perron, and class field theory are classical machinery; the master zeta
is only a chamber-slice diagram, and A₂/G₂ triangle interpretations remain open.
