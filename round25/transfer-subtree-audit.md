# Round 25 — Critical audit of Track 3 (Ruelle/Maass bridge) and Track 4 (`{A,C}^*` fractal/Hausdorff abscissa)

**Date:** 2026-12-31. **Script:** `../experiments/pythagorean_zeta_round25_dynamics.py`.
**Output:** `../experiments/output_round25_dynamics.txt` (exit 0, ~8.5 s).
**Files read:** `round25/roadmap.md` Tracks 3–4, `round25/revised-paper.tex` §5.2,
`round24/depth-branches.md` + Round-24 depth script/output, `round23/lstar-attack.md`,
`round21/pgl-height-zeta.md`, `round17/maass-2.md`, `round18/maass-signal.md`,
`round19/maass-3.md`, `round15/selberg-2.md`. `~/lean` was not modified (read-only).

## 0. Verdict box
1. **A and C do NOT share a fixed point.** On slope `u=n/m`, `A` fixes `u=1`, `C`
   fixes `u=0`; both are parabolic (`tr=2,det=1`) in `PSL2(Z)`. `B` (`det=-1`) is
   orientation-reversing hyperbolic with fixed points `-1±√2`; `√2-1≈0.4142` lies
   in the middle interval `(1/3,1/2)`.
2. **The group `<A,C>` is an index-3 lattice, not a Schottky/fractal group.**
   With `S=[[0,-1],[1,0]]`, `T=[[1,1],[0,1]]`, we have `T²=C`, `T²S=A`, so
   `S=C^{-1}A∈<A,C>` and `<A,C>=<S,T²>=Γ_θ` (theta group). Mod 2 it is the
   preimage of `<S>` in `PSL2(F2)≅S3`, hence index 3 in `PSL2(Z)`. It is a
   non-uniform lattice (covolume π, torsion `S²=1`, two cusps, non-elementary
   since `AC` has trace 4), so its **group limit set is the full circle `P¹(R)`,
   dimension 1**. It is conjugate in `PSL2(R)` to `Γ0(2)`, **not `Γ0(4)`**
   (index 6, three cusps, torsion-free). Thus the restricted *group* limit set is
   not a fractal of dimension `<1`.
3. **The semigroup `{A,C}^*` IS a genuine parabolic IFS with a Cantor attractor.**
   `A([0,1])=[1/2,1]`, `C([0,1])=[0,1/3]`, disjoint with gap `(1/3,1/2)`; its
   limit set `Λ_AC` is uncountable/nowhere dense, `dim_H Λ_AC=δ∈(1/2,1)`. This is
   the precise salvage of Track 4: Hausdorff/fractal applies to the **semigroup
   attractor**, not the group limit set.
4. **Exact height–derivative identity.** For every word `w=a_1…a_n`, with
   `M_w=M_{a_n}…M_{a_1}=[[a,b],[c,d]]` and `u_w=M_w(1/2)∈[0,1]`,
   \[
   c(w)=4\,\frac{1+u_w^2}{|F_w'(1/2)|},\qquad F_w'(u)=1/(a+bu)^2,\qquad
   4\le c(w)|F_w'(1/2)|\le8 .
   \]
   Hence `Σ_w c(w)^{-s}` and `Σ_w |F_w'(1/2)|^s` have the same abscissa, and
   `σ_AC=dim_H Λ_AC` (Bowen equation `P(-s log|F'|)=0`). Verified on all 8190
   binary words length ≤12 (max rel. error `8.9e-16`; range `[4.0059,7.4490]`).
5. **Improved bounds.** Finite-depth pressure fits (`n≤24`) and the uniformly
   contracting block IFS `A^nC^m` (`n,m≤M`) give `δ≈0.827–0.829` (power-law
   extrap `0.8276`). Finite sub-IFS `M=80`: `λ(0.80)=1.0689>1` gives lower
   `δ≥0.80`; a Collatz/tail test at `s=0.86` has max ratio `0.767` plus tail
   `0.145`, giving upper `δ≤0.86`. This improves Round 24's `[0.393,1]` to
   roughly `[0.80,0.86]` (computer-assisted; exact abscissa/closed form unknown).
6. **Exact branch zetas verified.** `A,C`: abscissa `1/2`, simple poles
   `s=1/2,0,-1/2,-1,…`, residues `1/(2√2)` and `1/4`; `B`: abscissa 0, poles
   `s=-2k+2πim/logλ`, `λ=3+2√2`, residue `1/logλ` at 0; alternating `CA`:
   abscissa 0, poles `s=-k+2πim/log(7+4√3)` (all non-positive integer real parts
   because `γ=1/3≠0`), residue `1/log(7+4√3)` at 0. Values at `s=1` finite:
   `Z_A(1)=0.44066`, `Z_C(1)=0.35634`, `Z_B(1)=0.24163`, `Z_CA(1)=0.21658`.
   **No pole at s=1 on any branch.**
7. **`{A,C}^*` at s=1 and continuation.** Since `δ<1`, the binary subtree series
   converges at `s=1`: partial sum to depth 24 (including root `5^{-1}=0.2`) is
   `0.97516`; `S_24/S_23≈0.928`, est. finite value `~1.05–1.15`. So **no pole at
   s=1** for `{A,C}^*`. No Euler product or arithmetic functional equation is
   visible. A simple pole at `s=δ` is expected from the transfer operator;
   continuation beyond `Re s=δ` is not proved, and a natural obstruction/
   conjecture at `Re s=1/2` comes from parabolic tails `A^n,C^n`.
8. **Track 3 misidentifies the operator/group.** The standard Mayer operator for
   `PSL2(Z)` has `det(1-L_s²)=Z_S(s)` with zeros at Maass `w_j=1/2±ir_j`, ζ-zero
   images `ρ/2`, and `Q_d=ζ(2ds)/Z_S(ds)` is already the Round 15–19 standard
   object. The Berggren 3-branch operator is the Ruelle/Bowen–Series map of the
   **theta group / reflection extension** (`B` orientation-reversing), not a
   `Γ0(4)` operator. `B`'s fixed point `√2-1` contributes a reflection geodesic
   (`B²` trace 6). Numerical `N=50` truncations show no sharp `λ=±1` at Maass
   `r_j` (min distances `~0.003–0.02`, same at shifted controls; parabolic
   endpoints pollute the spectrum near `±1`), whereas the standard Mayer
   determinant `N=20` vanishes at `w_1=1/2+9.5337i` (`|Z_S|=0.0032` vs
   `0.27–0.29` at `r_1±0.1`).
9. **Depth generating function.** `D(s,z)=Σ_n z^nS_n(s)` obeys the exact identity
   `D(s,z)=4^{-s}[(I-zL_s)^{-1}g_s](1/2)`, `g_s(x)=(1+x²)^{-s}`, with z-radius
   `R(s)=e^{-P(s)}`. Full tree `S_n(1)` decays slowly toward a positive constant
   (`0.1184,0.1131,0.1090,0.1072` at `n=8,10,12,13`), so `D(1,z)` has a pole at
   `z=1`; `R(1)=1`, unlike the ideal silver rational model `R_id(1)=λ/3≈1.943`.
   For `{A,C}^*`, `R_AC(1)>1` (analytic at `z=1`). PGL height zeta is rational in
   one weight with finite pole lattices and no depth fugacity; `D(s,z)` is a
   genuine two-variable transfer generating function with singular curve
   `P(s)+log z=0`. Only the general Mellin/residue analogy survives.

## 1. Exact matrices, fixed points, group vs semigroup
Seed `(m,n)`, slope `u=n/m`, root `(2,1)` (`u₀=1/2`, `c=5`):
```
M_A=[[2,-1],[1,0]],   M_B=[[2,1],[1,0]],   M_C=[[1,2],[0,1]],
```
with `det=1,-1,1`, `tr=2,2,2`; `A(2,1)=(3,2)`, `B(2,1)=(5,2)`, `C(2,1)=(4,1)`.
* `A=T²S`, `C=T²`, so `S=C^{-1}A∈<A,C>` and `<A,C>=<S,T²>=Γ_θ`; mod 2 image is
  `<S>` in `PSL2(F2)≅S3`, index 3. `Γ_θ` has covolume π, torsion `S²=1`, cusps
  `0,1`, and `AC=[[2,3],[1,2]]` has trace 4 (non-elementary). Group limit set is
  full `P¹(R)`, dimension 1. `Γ_θ` is conjugate to `Γ0(2)` (index 3, two cusps,
  one order-2 elliptic point), not `Γ0(4)` (index 6, three cusps, torsion-free).
* `B²=[[5,2],[2,1]]` (trace 6) is in `Γ(2)⊂Γ_θ`; `B mod 2=S` normalizes `Γ_θ`.
  `<A,B,C>` is a reflection extension of `Γ_θ`; `B` fixes `√2-1∈(1/3,1/2)`.
* `{A,C}^*`: `A([0,1])=[1/2,1]`, `C([0,1])=[0,1/3]`, disjoint; conformal
  parabolic IFS with OSC, attractor `Λ_AC` a Cantor set of dimension `δ∈(1/2,1)`.
* Full ternary: `A([0,1])=[1/2,1]`, `B([0,1])=[1/3,1/2]`, `C([0,1])=[0,1/3]` tile
  `[0,1]`; full attractor is `[0,1]`, dimension 1 = full height abscissa 1.

## 2. Height–derivative identity, abscissa theorem, and numerics
For `M_w=[[a,b],[c,d]]`, `F_w(u)=(c+du)/(a+bu)`, and `M_w(2,1)=(2a+b,2c+d)=(m',n')`:
`c(w)=m'^2+n'^2=m'^2(1+u_w^2)` and `|F_w'(1/2)|=4/(2a+b)^2=4/m'^2`, giving
`c(w)=4(1+u_w²)/|F_w'(1/2)|` and `4≤c(w)|F_w'(1/2)|≤8` since `u_w∈[0,1]`.
Therefore `F_AC(s)=Σ_wc(w)^{-s}` converges iff `Σ_w|F_w'(1/2)|^s` converges, and
the critical exponent is the conformal/Poincaré exponent of `Λ_AC`, equal to
`dim_H Λ_AC` by Bowen's equation. This is the exact sense in which Track 4's
“Hausdorff abscissa” holds: **for the semigroup attractor**, not the group.

* Full ternary height zeta is exact: `Z_full(s)=1/2(ζ(s)L(s,χ_4)/((1+2^{-s})ζ(2s))-1)`,
  abscissa 1, residue `1/(2π)` at `s=1`. Naive silver model `c(w)≤5λ_B^{|w|}`
  gives only pressure zero `log3/logλ_B=0.623239…`.
* Binary `S_n(s)` to `n=24` (`2^24=16.78M` words). For `s=0.800,0.815,0.825,
  0.827,0.830,0.835,0.850`, linear `1/n` fits of `P_n(s)=log(S_n/S_{n-1})` on
  `14≤n≤24` give limits `+0.01087,+0.00466,+0.00082,+0.00007,-0.00102,
  -0.00280,-0.00777`, zero near `0.8272` (degree-2/3 fits shift `+0.001–0.002`;
  slow parabolic `1/n` tails). Confirms Round 24's `0.8271`.
* Uniformly contracting block IFS `K_A=∪_{n,m≥1}F_{A^nC^m}(K_A)` (all blocks
  contain both letters, disjoint cylinders, derivatives uniformly `<1` on
  `K_A⊂[1/2,1]`): critical `s_M` for `M=20,40,80,120` is
  `0.774892,0.797783,0.810509,0.815254`; power-law fit (`gap~M^{-0.8}`) gives
  `0.8276`. At `s=0.80`, `M=80` has `λ=1.0689>1` (finite sub-IFS lower bound);
  at `s=0.86`, an `M=80` positive eigenfunction has `max_x(L_{160}g)/g=0.767`,
  tail bound `2ζ(2s)Σ_{n>160}n^{-2s}=0.145`, giving upper near `0.86`
  (computer-assisted Collatz/tail check). Hence `δ≈0.828`, window `[0.80,0.86]`.
  Exact closed form unknown; it is a parabolic continued-fraction type dimension.

### 2.1 Branch zetas and analytic continuation
* `A`: `c_A(n)=2n²+6n+5=2(n+a)(n+\bar a)`, `a=(3+i)/2`; expansion at infinity
  gives meromorphic continuation to `C`, simple poles `s=(1-j)/2` (`j≥0`),
  `Res_{1/2}Z_A=1/(2√2)=0.353553`.
* `C`: `c_C(n)=4(n+1+i/2)(n+1-i/2)`; same ladder, `Res_{1/2}Z_C=1/4=0.25`.
* `B`: `c_B(n)=αλ^n+βλ^{-n}`, `λ=3+2√2`, `α=(10+7√2)/4`, `β=(10-7√2)/4`;
  Binet expansion (checked to `~10^{-32}` at `s=2,1+i,0.5+2i`):
  \[
  Z_B(s)=α^{-s}\sum_{k\ge0}(-1)^k\binom{s+k-1}{k}
  \Big(\frac{β}{α}\Big)^k\frac{1}{1-λ^{-(s+2k)}},
  \]
  meromorphic on `C`, simple poles `s=-2k+2πim/\logλ` (`k≥0,m∈Z`), residue
  `1/\logλ=0.567296` at 0; no poles in `Re s>0`; abscissa 0.
* Alternating `CA`: `c_CA(n)=α_CAλ_AC^n+β_CAλ_AC^{-n}+γ_CA`,
  `λ_AC=7+4√3`, `α_CA=(7+4√3)/3`, `β_CA=(7-4√3)/3`, `γ_CA=1/3`; three-term
  Binet gives poles `s=-k+2πim/\logλ_AC` (`k≥0,m∈Z`, `γ≠0` gives all integers),
  residue `1/\logλ_AC=0.379663` at 0; abscissa 0.
* General repeated word `g`: hyperbolic `det=1,ρ>1` → three-term Binet,
  abscissa 0, integer-lattice poles; parabolic (`det=1,|tr|=2`) → quadratic,
  abscissa `1/2`, half-integer ladder; elliptic absent (Round-24 check length≤8).
* All values at `s=1` finite (`Z_A=0.44066`, `Z_C=0.35634`, `Z_B=0.24163`,
  `Z_CA=0.21658`); no branch pole at 1. For `{A,C}^*`, `δ<1` gives absolute
  convergence at `s=1`, `F_AC(1)≈1.05–1.15`. No Euler product/arithmetic FE.
  Transfer operator suggests a dominant simple pole at `s=δ`; parabolic tails
  give an obstruction at `Re s=1/2`. All-plane continuation is not proved.

## 3. Track 3: what the Ruelle operator really is
**Standard Mayer facts unchanged.** For `PSL2(Z)`, Mayer's nuclear operator `L_s^M`
satisfies `det(1-(L_s^M)²)=Z_S(s)`, with zeros at Maass `w_j=1/2±ir_j`, ζ-zero
images `ρ/2`, negative integer zeros, poles at `1/2-k,0`. Rounds 15–19 quotient
`Q_d(s)=ζ(2ds)/Z_S(ds)=Q_1(ds)` and its Maass poles `(1/2±ir_j)/d` are this
standard Selberg/Mayer object (conditional on standard growth/residue inputs).
Calibration at `N=20`: `|Z_S(1/2+9.4337i)|=0.289`, `|Z_S(1/2+9.5337i)|=0.00322`,
`|Z_S(1/2+9.6337i)|=0.269`, confirming the known zero at `w_1`.

**Berggren 3-branch operator.** On `[0,1]` the inverse branches `A,B,C` define
`T(x)=x/(1-2x)` on `[0,1/3]`, `1/x-2` on `[1/3,1/2]`, `2-1/x` on `[1/2,1]`; images
tile `[0,1]`. Its Ruelle operator `(L_sf)(x)=Σ_{a=A,B,C}|F_a'(x)|^s f(F_ax)` is a
different dynamical system from Mayer's Gauss map. Its matrix group `<A,B,C>` has
orientation-preserving part `Γ_θ=<A,C>` (index 3, conjugate to `Γ0(2)`) extended
by orientation-reversing `B` (`B²∈Γ(2)`). It is **not `Γ0(4)`** and not `PSL2(Z)`:
`Γ0(4)` has covolume `2π`, three cusps, no torsion; `Γ_θ` has covolume `π`, two
cusps, order-2 torsion. If its determinant is a Selberg-type zeta, it is for the
theta-group/reflection orbifold (possibly squared/even–odd factored); it includes
the reflection geodesic from `B` (`B²` trace 6), absent from `PSL2(Z)` primitive
spectrum. No `Γ0(4)` Maass eigenvalue can be extracted.

Moreover, parabolic fixed points `0,1` with derivative 1 make `L_s` non-compact on
`C⁰([0,1])`: approximate point spectrum accumulates at 1 for every `s`, so
finite-rank truncations produce spurious eigenvalues near `±1`. Our `N=50`
Chebyshev test at `s=1/2+ir_j` (`j=1..4`) gives `min|λ-1|≈0.003–0.02`, comparable
to shifted controls `r_j+1` and background minima; no aligned sharp zero. The
group identification is decisive: `PSL2(Z)`/`Γ0(4)` Maass zeros are not zeros of
the Berggren 3-branch Ruelle determinant.

**Depth shells/Mellin filtering.** `S_n(s)`/`z` in `D(s,z)` are transfer-operator
data, not a new spectral parameter separating congruence groups. The Round 15–19
positive-atom expansion and Mellin/Perron formula remain conditional theorems for
the *PSL2(Z)* `Q_d`; they do not turn `{A,B,C}` into a `Γ0(4)` trace formula.
**Salvageable conjecture:** the 3-branch operator is a legitimate Bowen–Series
map for the theta reflection orbifold; its determinant should equal a
product/quotient of Selberg zetas for `Γ_θ`/orientation double, with parabolic-cusp
trace-class/continuation issues to resolve. This is not a new `PSL2(Z)`/`Γ0(4)`
spectrum.

## 4. Depth generating function and PGL comparison
`D(s,z)=Σ_{w∈{A,B,C}^*}z^{|w|}c(w)^{-s}=Σ_{n≥0}z^nS_n(s)`. Using
`c(w)=4(1+u_w²)/|F_w'(1/2)|` and `g_s(x)=(1+x²)^{-s}`:
\[
D(s,z)=4^{-s}\big[(I-zL_s)^{-1}g_s\big](1/2),\qquad R(s)=e^{-P(s)} .
\]
Fixed `s`: radius in `z` is `e^{-P(s)}`; poles in `z` at `z=1/λ_j(s)` where
isolated. Slicing `z=1` gives `Z(s)=D(s,1)`. Full tree `Z(s)` has simple pole at
`s=1` (residue `1/(2π)`), matched by `S_n(1)≈0.1184,0.1131,0.1090,0.1072` at
`n=8,10,12,13` decaying slowly toward a positive constant (finite ratios→1;
`D(1,z)` has simple pole at `z=1`). For `{A,C}^*`, `δ≈0.828<1` gives
`S_n(1)/S_{n-1}≈0.93`, `R_AC(1)>1`, so `D_AC(1,z)` is analytic at `z=1` (no
height pole at `s=1`); at `s=δ`, `R_AC(δ)=1`.

The ideal silver model `D_id=(1-3zλ_B^{-s})^{-1}` has `R_id(1)=λ/3≈1.943`,
sharply different from actual `R(1)=1`: parabolic `A^n,C^n` reservoirs raise the
pressure from naive `-log3+logλ` to 0. PGL height zeta `Z_d(s)=F_d(q^{s/d})`
(Rounds 21–22) is rational in one weight with `d-1` finite vertical pole lattices
and exact log-periodic cusp tail, and has **no depth fugacity**. Only the general
Mellin/residue principle matches; PGL rationality does not transfer to `D(s,z)` or
to `{A,C}^*`. No closed form for `P(s)` on the binary subtree is known.

## 5. Corrections and salvageable theorems
**Track 4.** (i) A,C do **not** share a fixed point; `<A,C>=Γ_θ` is an index-3
lattice, group limit set full circle dimension 1, not fractal. (ii) “Hausdorff
fractal abscissa” holds only for the semigroup attractor `Λ_AC`; its height
abscissa equals `dim_H Λ_AC=δ≈0.828` via the exact derivative-height identity.
The full ternary semigroup tiles `[0,1]`, explaining full-tree dimension/abscissa
1. (iii) No pole at `s=1` for `{A,C}^*` (`F_AC(1)≈1.1` finite) or branches; the
full-tree `s=1` pole comes from `B`. (iv) Branch zetas are meromorphic on `C`
with stated ladders; `{A,C}^*` has no Euler product/arithmetic FE, expects a
simple pole at `δ`, natural obstruction at `Re s=1/2` from parabolic tails; no
all-plane continuation proved. (v) Pressure formula valid for semigroup and
equivalent to `δ=dim_H Λ_AC`; neutral endpoints make `L_s` non-compact on `C⁰`,
so compute pressure at an interior basepoint or on the induced block IFS. (vi)
Exact abscissa unknown; best numerical/computer-assisted estimate `δ≈0.828`,
window `[0.80,0.86]`.

**Track 3.** (i) Standard Mayer for `PSL2(Z)` already contains Maass and ζ-zero
data; `Q_d` scaling is standard. (ii) `{A,B,C}` is the theta group/reflection
extension (conjugate to `Γ0(2)`), not `Γ0(4)`; no `Γ0(4)` Maass eigenvalues arise.
(iii) Depth shells are `S_n(s)`/`z` in `D(s,z)`; they recast the standard transfer
operator, not a new spectral detector. (iv) Salvageable theorem/conjecture: the
3-branch map is a Bowen–Series map for the theta reflection orbifold, determinant
a Selberg-type zeta for `Γ_θ`/reflection sectors; the exact derivative-height
identity and semigroup dimension/pole theorem for `{A,C}^*` are unconditional
statements independent of any Maass speculation.

## 6. Reproduce
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round25_dynamics.py > output_round25_dynamics.txt
```
Requires NumPy, SymPy, mpmath; runtime ~8.5 s; writes nothing outside `~/newmath`;
`~/lean` was never modified.
