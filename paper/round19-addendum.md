# Round-19 addendum to the rational-scale papers

**Date:** 2026-12-30. Round-19 results obtained after the Round-18 paper update;
complete reports/scripts in `round19/` and `experiments/*round19*`. All under `~/newmath`;
`~/lean` untouched.

## 1. Mean-square at \(\sigma=1/4\): \(T^{165/119+\varepsilon}\)

From `round19/meansquare-3.md`, proved unconditionally:
\[
\int_T^{2T}|A(1/4+it)|^2\,dt \ll_\varepsilon T^{165/119+\varepsilon},
\qquad 165/119\approx1.38655,
\]
improving Round 18's \(T^{3/2}\log^4T\). Proof uses the cluster/bin decomposition of the
truncated polynomial, Zhai's pointwise \(F(u)\ll u^{23/146}\log^{315/146}u\), local shell
bound
\[
N(I)\le C\left(\frac{\sqrt X}{T}+X^{23/146}\log^{315/146}X\right),
\]
and Zhai's \(L^2\) bound \(\int_1^M|F|^2\ll M^{5/4}\log^4M\), optimized at
\(X=T^{292/119}\). General formula for \(\theta\ge(\beta-1)/2\):
\[
\lambda(\theta,\beta)=1+\frac{\theta}{\theta+3/2-\beta};
\]
for \(\theta<(\beta-1)/2\), \(\lambda=4/3\). Exact (OD-T)/(CL-T) statements with constants
and kernel bound \(7+4\log(1+T\log X)\) are recorded. Numerics up to \(T=10^6\): cluster
ratio \(1.556\to1.332\), \(\max N_j\le17\); \(\beta=5/4\) stable to \(U=10^{11}\). Transfer:
\(Z_\Delta\) inherits \(T^{165/119+\varepsilon}\) on \(\operatorname{Re}s=1/4\), Perron
exponent \(211/568\approx0.37148\), still above Zhai's \(127/616\). Remaining obstruction:
weighted local shell bound \(N_j\ll T^\varepsilon\).

## 2. Rigorous \(C_c^\infty\) zero-sum theorem and 60 zeros

From `round19/zero-sum-2.md`:

- Complete residue bookkeeping for \(Z_\Delta(s)\widetilde w(s)X^s\): poles/values at
  \(1/2,1/3\); scaled \(\rho/4\); log-periodic \(m\)-poles; removable zero at \(1/4\);
  analytic \(s=0\) with \(Z_\Delta(0)=-3/8\); trivial-zero poles \(-n/2\) (negative even
  integers are zeros of \(Z_\Delta\)); negative \(A\)-poles \(-m/3\), \(\gcd(m,6)=1\).
- For any fixed \(N\) and \(c_1=-N-\delta\), shifting the contour gives an
  \(O_{w,N}(X^{-N})\) remainder after including finitely many negative residues. A single
  infinite \(\operatorname{Re}s\to-\infty\) formula still needs extra growth control.
- The log-periodic \(m\)-sum is absolutely convergent by
  \(|1/\zeta(4i\tau_m)|\ll|\tau_m|^{-1/2}\log|\tau_m|\); scaled-zero absolute convergence
  remains conditional on derivative/canonical-residue bounds.
- Direct \(A(\rho_j/4)\) extended to **60 zeros** (`j=41..60` all nonzero). Three genuine
  \(C_c^\infty\) bumps: first 60 zeros explain 97.4%–99.1% of normalized residual variance,
  RMS \(0.0082\)–\(0.0092\); 40→60 reduces RMS only by factors 1.09–1.16, consistent with
  extrapolated zero tail plus uncomputed \(m\)-sum.
- Triangular weight: including \(Z_\Delta(0)=-3/8\) gives 60-zero RMS \(0.00586\),
  correlation \(0.9893\), variance \(98.82\%\); omitting it gives RMS \(0.03825\),
  correlation \(0.9203\).

## 3. Maass asymptotic theorem and statistics

From `round19/maass-3.md`: derived the conditional smoothed Mellin/Perron theorem for
\(S_{d,m}(X)\) with \(W_m(y)=(1-y)^m\), exact pole residues \(R_1/d,\rho_j/d\), coefficients
\(a_j^{(d,m)}\), and \(d\)-scaling; inputs separated into unconditional Selberg/Mayer and
conditional vertical-growth/simple-zero/residue-convergence hypotheses. Computed five new
Mayer roots/residues \(j=11..15\) and near-degenerate pair \(j=34,35\)
(\(|\mathrm{Res}Q|\approx4.62,4.43\) at \(\Delta r=0.0064\)). Verified \(d=1,2,3\) smoothed
Fourier/pole reconstruction (\(m=3\): \(R^2\approx0.99\)) and amplitude/phase predictions
through \(j=6\). Parity-resolved GOE/GUE/Poisson tests with permutation tests and
residue-gap analysis; limited by the 50-eigenvalue sample and empirical unfolding.

## 4. Number-field unweighted theorem and residues

From `round19/numberfield-2.md`: under family-384 ERH and GRH\(\Rightarrow\)Lindelöf for
Hecke/class-group \(L\)-functions,
\[
|P_0(\sigma+it)|\ll t^{p(\sigma)+\varepsilon},\qquad
p(\sigma)=n\bigl(\max(0,\tfrac12-\sigma)+\max(0,\tfrac12-3\sigma)\bigr).
\]
For quadratic fields, the best Perron exponent under ERH+Lindelöf is **1/2** (3/5 from
convexity), yielding
\[
N(X)=R_1X+3R_{1/3}X^{1/3}+O_\varepsilon(X^{1/2+\varepsilon}).
\]
The \(X^{1/8+\varepsilon}\) obstruction is numerator growth on \(\operatorname{Re}s=1/8\):
\(t^{n(1/2-4\delta)}\to t^{n/2}=t^1\); the reciprocal \(1/L_K(4s,\chi)\) contributes only
\(t^\varepsilon\). Smoothed \(X^{1/8+\varepsilon}\) remains valid. Extended to 12 fields
(\(D=-15,-20,-23,-31,-39,-47,-71,-120,5,8,12,40\)): 81 scaled-zero residues all nonzero
(\(\min|\widehat Q|=0.35969\), \(\min|\mathrm{Res}|=9.929\times10^{-3}\)). Exact constants:
\[
R_1=\kappa_K h^{-2}\sum_\chi\frac{L_K(3,\chi)}{L_K(4,\chi)},\qquad
R_{1/3}=\frac{\kappa_K}{3h^2}\sum_\chi\frac{L_K(1/3,\chi)}{L_K(4/3,\chi)}.
\]
Formalization blueprint `lean/round19-blueprint.md`: `ArtinTransport` linking catalog
Hilbert class field files to recovered formal \(L\)-series plus `HeckeArtinLData` interface.

## 5. Level-2 MZV relation module corrected

From `round19/multiple-6.md`: Round-18 weight-12-only reduction constants fixed; weight-16
reductions now match KMT exact values to \(\le10^{-96}\).

- Weight 12: true relation dimension **24** (value space dim **7**), colored DS rank 15,
  cusp +2 \(\to\) 17, valid Hirose interior relation +1 \(\to\) **18**, leaving **6 explicit
  new relations** beyond DS+cusp+Hirose.
- Weight 16 (D=8): true relation dimension **34**; DS rank 21, DS+cusp 24,
  DS+cusp+Hirose 25, leaving **9** beyond known. The selected 15 \(W_p(2)\) rows have true
  rank **6** and relation dimension **9** (correcting Round 18's rank 14); all nine corrected
  exact relations listed. Round-18 LLL vector lies in the known DS+cusp+Hirose span.
- General formulas verified for \(D=4..14\):
  \[
  \text{true relation dim}=5D-6,\quad
  \text{extra beyond DS+cusp}=2D-2-\lfloor D/2\rfloor,\quad
  \text{extra beyond DS+cusp+Hirose}=2D-3-\lfloor D/2\rfloor.
  \]

## 6. Corrections/status

- Round-18 mean-square \(T^{3/2}\log^4T\) improved to \(T^{165/119+\varepsilon}\).
- Round-18 zero-sum remainder improved to arbitrary negative powers for fixed contour shifts;
  full negative-pole bookkeeping included; 60 zeros now.
- Round-18 multiple-5 D=8 rank/relation claims corrected (selected rows rank 6, relation
  dimension 9; weight-16 reduction constants fixed).
- Round-18 number-field unweighted ceiling \(X^{1/2+\varepsilon}\) under ERH+Lindelöf;
  \(X^{1/8+\varepsilon}\) remains smoothed-only.
