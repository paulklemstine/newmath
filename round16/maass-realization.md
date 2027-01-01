# Round 16 — Maass eigenvalues as poles of a primitive counting zeta: Selberg/Ruelle realization, signs, and obstructions
**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round16_maass.py`; **output:** `../experiments/output_round16_maass.txt`. **Read first:**
`round15/selberg-2.md`, `round14/selberg-numeric.md`, `round13/quantum-bridge.md`,
`round11/scaled-zeros-theorem.md`, `round10/unified-framework.md`. All files are under
`~/newmath`; `~/lean` was never modified.
## 0. Verdict box
1. **Exact scaling and divisor.** `N_d(s)=dN_1(ds)`, `P_d(s)=1/N_d(s)=P_1(ds)/d`,
   `Q_d(s)=ζ(2ds)/Z_S(ds)=Q_1(ds)`. In `Re s>0`, `N_d` is holomorphic with zeros **exactly**
   at `1/(2d)±ir_j/d` (no others); `P_d` has simple poles exactly there and no zeros in
   `Re s>0`; `Q_d=P_d/(s-1/d)` has poles exactly at `1/d` and `1/(2d)±ir_j/d`.
2. **No positive realization of `P_d`.** `P_d` has no real positive singularity
   (`P_1(1)=ζ(2)/Z_S'(1)=0.3862636297730653…`), only complex poles on `Re=1/(2d)`;
   Landau's theorem forbids an ordinary nonnegative Dirichlet series equal to it on a
   half-plane. In generalized geodesic-series form, `P_d=(s-1/d)Q_d` is a derivative
   operation on a positive atom measure, hence signed.
3. **Positive generalized realization of related `Q_d`.** It has the absolutely convergent
   positive expansion `Q_d(s)=Σ_{n≥1}Σ_M w(M)(n²N_M)^{-ds}`, `w(M)>0`, over multisets `M`
   of primitive closed geodesics with `N_M=∏_P N(P)^{M_P}`. This is a natural
   **geodesic-multiset × square** count, not a primitive lattice/arithmetic count; norms
   `N(P)` are irrational quadratic units, so it is not an ordinary `n^{-s}` Dirichlet series.
4. **Dynamical zeta and Maass–Pythagorean count.** With `R(w)=∏_P(1-N(P)^{-w})^{-1}`,
   `Z_S(s)=∏_{k≥0}R(s+k)^{-1}`, so `Q_d=ζ(2ds)∏_{k≥0}R(ds+k)`; equivalently
   `Q_d=ζ(2ds)det(1-L_{ds})^{-1}det(1+L_{ds})^{-1}`, `P_d=(s-1/d)ζ(2ds)det(1-L_{ds}^2)^{-1}`.
   Maass poles are zeros of `det(1-L_{ds}^2)` (`±1` Gauss-map transfer eigenfunctions), with
   no new finite operator. The positive count `C_d(X)=Σ_{n,M:(n²N_M)^d≤X}w(M)` has (under
   Perron growth) `C_d(X)=R_1X^{1/d}+2ReΣ_j c_jX^{1/(2d)}e^{ir_jlogX/d}+…`, where
   `R_1=ζ(2)/Z_S'(1)`, `c_j=Res_{w_j}Q_1/w_j`, `Res_{w_j}Q_1=ζ(1+2ir_j)/Z_S'(w_j)`,
   `w_j=1/2+ir_j`. These oscillatory terms occur in a positive weighted geodesic count, but
   only with non-arithmetic weights. `P_d` removes the main term by differentiation, not
   subtraction, so it has no positive step count.
5. **Numerics/correction.** Mayer derivatives give the first four Maass residues (e.g.
   `Res_{w_1}Q_1=0.5325904163-0.1361236763i`, `Res_{w_1}P_1=1.031466439+5.145616566i`);
   the pole check agrees to `9.5e-4` at `ε=10^{-3}`. The geodesic Euler product reproduces
   `Z_S(2)` to `2.0e-6` and `Z_S(3)` to `2.7e-11` after correcting primitive multiplicities
   `p(t)`. In particular `p(5)=2`, removing the `1.47e-11` Round-15 trace-formula residual
   by `+1.33048e-11`.
## 1. Divisor and exact scaling algebra
`Z_S(s)=det(1-L_s^2)` is the `PSL(2,Z)\H` Selberg zeta with standard divisor in `Re s>0`:
zeros at `s=1` (simple), `s=1/2±ir_j` (Maass, multiplicity `m_j`), `s=ρ/2` (nontrivial
zeta zeros, order `m_ρ`), and a simple pole at `s=1/2`. Define
```
N_d(s) = Z_S(ds)/[(s-1/d)ζ(2ds)],
P_d(s) = 1/N_d(s) = (s-1/d)ζ(2ds)/Z_S(ds),
Q_d(s) = P_d(s)/(s-1/d) = ζ(2ds)/Z_S(ds).
```
With `w=ds`: `N_d(s)=dN_1(w)`, `P_d(s)=P_1(w)/d`, `Q_d(s)=Q_1(w)`. At `s=1/d`, `(s-1/d)`
cancels the simple zero of `Z_S(ds)`; at `s=ρ/(2d)`, `ζ(2ds)` and `Z_S(ds)` have zeros of
the same order `m_ρ`; at `s=1/(2d)`, the simple pole of `Z_S(ds)` is cancelled by the pole
of `ζ(2ds)`; the remaining zeros in `Re s>0` are exactly `1/(2d)±ir_j/d`. No other zeros
occur in `Re s>0`; outside, negative integer zeros/poles do not affect the positive divisor.
`P_d` has no zeros in `Re s>0`; `(s-1/d)^{-1}` gives `Q_d` the simple pole at `1/d`.
```
Res_{s=1} Q_1 = ζ(2)/Z_S'(1) =: R_1 = 0.3862636297730652972313...
Res_{s=1/d} Q_d = R_1/d,          P_d(1/d)=R_1/d.
For w_j=1/2+ir_j:
Res_{w_j} Q_1 = ζ(2w_j)/Z_S'(w_j)=ζ(1+2ir_j)/Z_S'(w_j),
Res_{w_j} P_1 = (w_j-1)Res_{w_j} Q_1,
Res_{s_j} Q_d = Res_{w_j}Q_1/d,   Res_{s_j} P_d = Res_{w_j}P_1/d².
```
Thus `P_d` is regular and nonzero at `1/d` and `1/(2d)`, while `Q_d` has a positive real
pole residue `R_1/d` at `1/d`.
## 2. `P_d` versus `Q_d`: generalized coefficients and positivity
`Z_S(s)` is not an ordinary arithmetic Dirichlet series: its Euler product is over
primitive closed geodesics with norms `N(P)=e^{ℓ_P}=λ_P²`, where `λ_P` is a quadratic unit
(e.g. trace `3`: `N(P)=φ⁴=(7+3√5)/2=6.854101966…`). The natural positive expansion is
generalized:
```
Q_d(s) = ζ(2ds)/Z_S(ds)
       = Σ_{n≥1} Σ_M w(M)(n²N_M)^{-ds},   N_M=∏_P N(P)^{M_P},
w(M) = ∏_P [∏_{j=1}^{M_P}(1-N(P)^{-j})]^{-1} > 0,
```
with `M=(M_P)` finitely supported multiplicity vectors. The factor `ζ(2ds)=Σ n^{-2ds}`
contributes `n²`; atoms of `Q_d` as `s` varies are `x=(n²N_M)^d` with weights
`c_x=Σ_{n²N_M=x^{1/d}}w(M)>0`. Convergence is absolute for `Re s>1/d` (or `Re w>1` for
`Q_1`). Near infinity its logarithm is a sum of positive prime and geodesic powers:
```
log Q_d(s) = Σ_pΣ_{m≥1}p^{-2dms}/m
            + Σ_PΣ_{k≥0}Σ_{m≥1}e^{-m(ds+k)ℓ_P}/m.
```
First atoms of `Q_1`:
```
x:   1, 4, 6.85410197, 9, 13.9282032, 16, 22.9564392, 25, 27.4164079, 33.9705627, ...
c_x: 1, 1, 1.17082039,   1, 2.15470054,  1, 2.09108945,  1, 1.17082039, 3.09099026, ...
```
The positive count `C_1(X)=Σ_{x≤X}c_x` gives `C_1(20,50,100,200)=7.3255209,19.9182042,
43.0106804,80.7216160` versus `R_1X=7.7253,19.3132,38.6264,77.2527`; small-`X` residuals
are atom fluctuations, not a clean Maass detection. By contrast,
```
P_d(s) = (s-1/d)Q_d(s) = (s-1/d) + Σ_x c_x(s-1/d)x^{-s}.
```
Multiplication by `s` is derivative/differential on the positive atom measure
(`s x^{-s}=-x d/dx x^{-s}`), so coefficients are not nonnegative constants; each positive
term `Ae^{-λs}` gives `A(s-1/d)e^{-λs}`, with positive `s`-coefficient and negative constant
coefficient `-A/d`. More strongly, `P_d` has no real positive singularity: if
`P_d(s)=Σ_{n≥1}a_n n^{-s}` with `a_n≥0` converged on `Re s>σ_c`, Landau's theorem would
force a singularity at real `σ_c`, but `P_d` is analytic at every real `s>0` (complex poles
only on `Re=1/(2d)`), impossible. Hence `P_d` is not a natural nonnegative arithmetic count.
For `Q_d`, Landau's real-pole condition holds at `1/d`, but its natural support is still the
non-arithmetic semigroup `{n²N_M}`. Products with `Z_Δ` do not repair this: for `d=2`,
`Z_Δ(s)P_2(s)=(s-1/2)A_{B2}(s)/[(1+2^{-2s})Z_S(2s)]` cancels `ζ(4s)` but retains `(s-1/2)`
and the non-arithmetic `1/Z_S(2s)` support.
## 3. Ruelle/Selberg dynamical zeta and the Maass–Pythagorean count
Let `R(w)=∏_P(1-N(P)^{-w})^{-1}` be the Ruelle zeta over primitive periodic orbits of the
Gauss map (equivalently primitive closed geodesics). Then
```
Z_S(s)=∏_P∏_{k≥0}(1-N(P)^{-(s+k)}) = ∏_{k≥0}R(s+k)^{-1},
1/Z_S(ds)=∏_{k≥0}R(ds+k),  Q_d(s)=ζ(2ds)∏_{k≥0}R(ds+k),
P_d(s)=(s-1/d)ζ(2ds)∏_{k≥0}R(ds+k).
```
Mayer's theorem gives `Z_S(w)=det(1-L_w^2)=det(1-L_w)det(1+L_w)` for
`(L_wf)(z)=Σ_{n≥1}(z+n)^{-2w}f(1/(z+n))` on `D(1,3/2)`. Hence
`Q_d=ζ(2ds)det(1-L_{ds})^{-1}det(1+L_{ds})^{-1}`,
`P_d=(s-1/d)ζ(2ds)det(1-L_{ds}^2)^{-1}`. Maass poles occur where `L_{ds}` has eigenvalue
`+1` (even Maass form) or `-1` (odd Maass form) at `ds=1/2+ir_j`. The factor `ζ(2ds)`
cancels Selberg zeros at `ρ/(2d)`, and `(s-1/d)` cancels the trivial zero at `ds=1`;
neither is a dynamical Euler product of `R`.

For the positive count `C_d(X)`, Perron/Mellin inversion (conditional on vertical-growth
contour shifting, as in Round 11) gives
```
C_d(X) = R_1 X^{1/d}
       + 2 Re Σ_{j≥1} [Res_{w_j}Q_1 / w_j] X^{1/(2d)} e^{i r_j log X/d}
       + (lower poles/remainder),
```
with `Res_{w_j}Q_1=ζ(1+2ir_j)/Z_S'(w_j)`. Thus frequencies `r_j/d` occur in a positive
generalized count with conjugate amplitudes `c_j=Res_{w_j}Q_1/w_j`; weights are real but
irrational/semigroup supported. Using `P_d` removes the main pole at `1/d` but yields signed
derivative weights, so there is no nonnegative step count with only Maass poles. Clean
distinction: **`Q_d` has positive generalized coefficients and a real main pole; `P_d`
isolates Maass poles but has signed/derivative coefficients and violates Landau positivity.**
## 4. Numerical results
### 4.1 Mayer evaluations, residues, pole check
At `N=45` (real) and `N=40,45,50,50` at the first four Maass points (55 digits; derivatives
via `d log det = Tr(A^{-1}A')`):
```
Z_S(2)=0.9537995977872128,  Z_S'(2)=0.1148500074706895,
Q_1(2)=1.134749098471101,   P_1(2)=1.134749098471101,  P_1'(2)=0.85361197611216,
P_1(1)=0.3862636297730653,  P_1(3)=2.0443622503603.
```
Residues at `w_j=1/2+ir_j`:
```
j  r_j             Res_{w_j} Q_1                       Res_{w_j} P_1
1  9.53369526135   0.5325904163 - 0.1361236763 i       1.031466439 + 5.145616566 i
2 12.1730083247   0.2536550921 + 0.0578172671 i      -0.830637620 + 3.058836914 i
3 13.7797513519   0.3182966866 + 0.1697940616 i      -2.498868293 + 4.301152166 i
4 14.3585095183   0.1061568774 - 0.2630446753 i       3.723851035 + 1.655776872 i
```
At `j=1`, `|Z_S(w_1)|=3.84e-5,3.55e-7,2.87e-9,2.17e-11` for `N=25,30,35,40`, while
`Z_S'(w_1)=2.73310958-0.67804727i` (`N=40`). The pole check
`N_1(w_1+10^{-3})/10^{-3}=0.03738004-0.18666694i` against
`1/ResP_1=0.03745163-0.18683279i` has relative difference `9.5e-4` (`O(ε)` Taylor
correction). Scaled poles/residues `1/(2d)±ir_j/d`, `ResP_1/d²`, `ResQ_1/d` were also
checked for `d=2,3` (e.g. `Res_{1/4+ir_1/2}P_2=0.25786661+1.28640414i`).
### 4.2 Euler product, primitive multiplicities, and a Round-15 correction
Trace multiplicities are not simply `h^+(t²-4)`: content forms contribute discriminants
`(t²-4)/g²`, while proper powers must be removed:
```
c(t)=Σ_{g²|(t²-4)} h^+((t²-4)/g²),
p(t)=c(t)-Σ_{j≥2,T_j(s)=t,s<t} p(s),
```
where `T_j(s)=μ^j+μ^{-j}` (`μ+μ^{-1}=s`). This gives `p(3..10)=1,2,2,3,2,4,2,6`
(whereas `h^+(t²-4)=1,2,2,2,2,4,2,4`). Using `p(t)` through `t=200`, the partial Euler
product for `Z_S` at `w=2` gives
`T=20:0.9541011, 40:0.9538667, 60:0.9538279, 100:0.9538088, 200:0.9538016` versus
Mayer `0.9537996` (difference `2.0e-6`), and at `w=3` difference `2.7e-11`. All inverse
product factors are positive, confirming generalized positivity of `Q_d`. As a side check,
`p(5)=2` (`h^+(21)=2`): the second trace-5 class contributes `+1.330478635e-11` at
`t=0.1`, reducing the Round-15 trace-formula residual `1.47e-11` to about `1.4e-12`
(remaining quadrature/truncation).
## 5. Quantum/spectral interpretation
There is **no finite-dimensional operator realization** of `N_d`, `P_d`, or `Q_d` beyond
Mayer's infinite-dimensional transfer operator. `P_d` has infinitely many poles
`1/(2d)±ir_j/d` with unbounded imaginary parts; residues depend on `Z_S'(1/2+ir_j)` and
`ζ(1+2ir_j)`, not finite-dimensional data. A finite matrix with entire-function entries
could be built after encoding the zeros, but that is circular and not a natural realization.
`Q_d` additionally contains the arithmetic Euler product `ζ(2ds)`, so it is not a finite
determinant. The rigorous operator formulation is the pair of infinite-dimensional Fredholm
determinants `det(1∓L_{ds})`; Maass cusp forms are `±1` eigenfunctions
(Mayer/Efrat/Lewis–Zagier/Pohl). In resonance language, Selberg zeros of a finite-area
noncompact surface include genuine Maass parameters and scattering resonances; for
`PSL(2,Z)` the Maass zeros are genuine eigenvalues `λ_j=1/4+r_j²`. Replacing `s` by `ds` is
coordinate rescaling of the Selberg argument, not a new Laplacian: `ds=1/2+ir_j` still
refers to `λ_j`, and `s=1/(2d)+ir_j/d` is not `s(1-s)=λ_j/d²` or a unitary
quantum-graph/cover spectrum. Thus `N_d` gives no finite-dimensional quantum spectrum; at
most it is a formal rescaled spectral determinant with an `ζ(2ds)` scattering-cancellation
factor.
## 6. Literature check
- **Selberg/Ruelle products and prime geodesics:** Selberg's double product `Z(s)=∏_P∏_{k≥0}(1-N(P)^{-s-k})`, Ruelle zeta `R(w)=∏_P(1-N(P)^{-w})^{-1}`, and
  `Z(s)=∏_{k≥0}R(s+k)^{-1}` are standard; see Naud's modular-surface notes
  (`https://fnaudmath.fr/wp-content/uploads/2021/10/ihp2005.pdf`), prime-geodesic
  literature, and Wikipedia `Prime geodesic`. Our `Q_d=ζ(2ds)∏_{k≥0}R(ds+k)` is a direct
  substitution.
- **Mayer transfer operator / Fredholm determinant:** Mayer, *Bull. AMS* 25 (1991),
  `Z_S(s)=det(1-L_s^2)`; transfer-operator surveys (Springer); Pohl (`arXiv:1208.6178`) and
  Pohl–Wabnitz (`arXiv:2209.05927`); period functions in Lewis–Zagier and `arXiv:1103.5235`;
  Efrat's `±1` characterization as used in `round14/selberg-numeric.md`; Zagier's *New points
  of view on the Selberg zeta function*.
- **"Selberg zeta inverse" / positive coefficients:** searches return the dynamical/Ruelle
  Euler product and transfer operator, not an arithmetic Dirichlet series with integer
  coefficients. Our positive expansion of `Q_d` is the logarithmic Euler product over
  primitive geodesics (with `q`-binomial multiplicities `1/∏(1-N^{-j})`) times `ζ(2ds)`;
  failure of `P_d` positivity is the Landau real-singularity obstruction, not a known
  arithmetic identity.
- **"Maass zeros primitive lattice":** primitive lattice-point zeta functions (Nowak 1997, 2005; Huxley–Nowak 1996; Zhai) produce poles at `ρ/d` from `1/ζ(ds)`, i.e. scaled Riemann zeros, not Maass zeros. Round 15's `N_d` differs: its zeros come from the numerator Selberg zeta, so its reciprocal has Maass poles. No natural primitive lattice sequence with Maass poles was found; the only positive realization is the geodesic-multiset zeta `Q_d`.
- **Transfer operator primitive orbits:** Efrat/Pohl/Mayer identify primitive Gauss-map
  periodic orbits with primitive closed geodesics and Maass cusp forms with `±1`
  eigenfunctions; this supports the determinant interpretation of `Q_d,P_d` but gives no
  finite-dimensional representation. *Euler products of Selberg zeta functions in the
  critical strip* (Ramanujan J. 2022) treats extended convergence for congruence
  subgroups, not a positive arithmetic series for `1/N_d`.
## 7. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round16_maass.py > output_round16_maass.txt
```
Runtime ≈41 s at 55-digit precision. The script prints real evaluations/derivatives,
corrected multiplicities `p(t)`, positive Euler partial products, atoms and counts of `Q_1`,
Maass residues/pole check, and the trace-formula multiplicity note. All new files are under
`~/newmath`; `~/lean` was untouched.
