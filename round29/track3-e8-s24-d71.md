# Round 29 — Track 3: Splitting \(S_{24}(\mathrm{SL}_2(\mathbb Z))\) in 8D and \(D=-71\) weight-1 forms

**Date:** 2026-12-31 (round 29). **Script:** `../experiments/pythagorean_zeta_round29_e8_s24_d71.py`.
**Output:** `../experiments/output_round29_e8_s24_d71.txt` (exit 0, 233 lines, 17.9 s).
**Scope:** exact integer/rational arithmetic for all E8, shell, Epstein and field coefficients; PARI/GP via cypari2 only for exact modular-form cross-checks and LMFDB label lookup. `/home/raver1975/lean` was read-only and was never modified.

## 0. Verdict

1. **H3A CONFIRMED.** With the sum normalization of Round 28,
   \[
     P_{20}^{(1)}(v)=\sum_{\substack{r\in\Phi(E_8)\\\|r\|^2=2}}\|v\|^{20}C_{20}^{(3)}\!\left(\frac{r\cdot v}{\sqrt2\,\|v\|}\right),\qquad
     P_{20}^{(2)}(v)=\sum_{\substack{r\in E_8\\\|r\|^2=4}}\|v\|^{20}C_{20}^{(3)}\!\left(\frac{r\cdot v}{2\|v\|}\right),
   \]
   \(P_{20}^{(1)}\) is exactly Round-28's zonal \(P_{20}\), and \(P_{20}^{(2)}\) is the norm-4 shell analogue. Both are \(W(E_8)\)-invariant harmonic polynomials of degree 20, so their theta series lie in \(S_{24}\) (weight \(4+20=24\), cusp since \(P(0)=0\)).
   The \(2\times2\) shell-sum matrix is
   \[
     M=\begin{pmatrix}c_1(1)&c_1(2)\\c_2(1)&c_2(2)\end{pmatrix}
      =\begin{pmatrix}30470307840&10505567600640\\10259343360&620151074242560\end{pmatrix},
     \qquad \det M=18788413914270840913920000\ne0.
   \]
   Hence the two theta series are linearly independent and span \(S_{24}\). Both are exact rational combinations \(A_if_{24}^++B_if_{24}^-\) with \(A_i,B_i\ne0\), and the change-of-basis determinant is nonzero, so both eigenforms \(f_{24}^{\pm}\), \(a_2=540\pm12\sqrt{144169}\), are isolated. No collinearity occurred; the shell-3 / \(P_8P_{12}\) fallback was not needed.
2. **H3B CONFIRMED.** The seven reduced primitive forms of discriminant \(-71\) form the class group \(\mathrm{Cl}(-71)=C_7\); the Galois group of the Hilbert class field over \(\mathbb Q\) is the generalized dihedral group \(D_7\) of order 14. The forms collapse to four norm-distinct Epstein zeta functions \(A_0,A_1,A_2,A_3\) (three conjugate pairs have equal zeta functions). The cos-weighted combinations cancel the \(s=1\) pole exactly and give three Galois-conjugate weight-1 cusp forms in \(S_1(\Gamma_0(71),\chi_{-71})\) of dimension 3 (PARI), namely the three embeddings of the single LMFDB orbit **71.1.b.a** (dim 3, field \(3.3.49.1\)). All coefficients through \(n=2000\) match PARI exactly (0 mismatches), and the LMFDB traces match for all 2000 terms. Hecke multiplicativity has 0 violations, and \(a(p^2)=a(p)^2-\chi_{-71}(p)\) has 0 violations for \(p^2\le2000\) and for all primes \(p\le500\) (including \(p=71\)).
3. **Corrections/errata.** (i) The directive's “average over shell” must be read against Round 28: Round 28 used the unnormalised sum over the 240 roots. We use unnormalised sums for both shells; the literal mean would divide by 240 and 2160, scaling \(\det M\) by \(1/(240\cdot2160)\) and leaving all conclusions unchanged. (ii) “\(D_7\)” is not the class group: \(\mathrm{Cl}(-71)=C_7\), while \(\mathrm{Gal}(H_{-71}/\mathbb Q)=C_7\rtimes C_2=D_7\) of order 14. (iii) There is one LMFDB orbit 71.1.b.a of dimension 3, not three separate LMFDB labels. (iv) PARI 2.17.2 has a one-shot anomaly: `mfcoef(f,1)` returns \(3y^2-3y-3\) while `mfcoefs(f,N)[2]` returns \(1\), the normalized \(a_1\); all \(n\ge2\) agree. We use `mfcoefs`.

## 1. H3A: exact definitions, formulas and normalization

Standard \(E_8\) roots have \(\|r\|^2=2\) (240 vectors); shell \(n\) is \(\{v\in E_8:\|v\|^2=2n\}\) and has \(r_{E_8}(n)=240\sigma_3(n)\) vectors. Gegenbauer generating function: \((1-2tz+z^2)^{-3}=\sum_{k\ge0}C_k^{(3)}(t)z^k\), with
\[
 C_k^{(3)}(t)=\sum_j \gamma_{k,j}t^{k-2j},\qquad
 \gamma_{k,j}=(-1)^j\frac{(k-j+2)(k-j+1)}2\binom{k-j}{j}2^{k-2j}.
\]
For the degree-20 polynomial the exact coefficients \(\gamma_{20,j}\) (high to low) are
`t^20:242221056, t^18:-1045954560, t^16:1905131520, t^14:-1905131520, t^12:1140572160, t^10:-418209792, t^8:92252160, t^6:-11531520, t^4:720720, t^2:-17160, t^0:66`.
For a shell of norm-squared \(2n\), substituting \(t=r\cdot v/(\sqrt{2n}\|v\|)\) gives
\[
 P_k^{(n)}(v)=\sum_{j=0}^{k/2} c_{k,j}^{(n)}\,Q(v)^j S_{k-2j}^{(n)}(v),\qquad
 c_{k,j}^{(n)}=\frac{\gamma_{k,j}}{(2n)^{k/2-j}},\qquad
 S_m^{(n)}(v)=\sum_{\|r\|^2=2n}(r\cdot v)^m,\quad Q(v)=v\cdot v.
\]
At \(k=20\):
- \(n=1\): coefficient row `236544, -2042880, 7441920, -14883840, 17821440, -13069056, 5765760, -1441440, 180180, -8580, 66`, exactly Round-28's \(d_{20,j}\) row.
- \(n=2\): coefficient row `231, -3990, 29070, -116280, 278460, -408408, 360360, -180180, 45045, -4290, 66`.

**Harmonicity.** For \(f(s,\rho)=\rho^{10}C_{20}^{(3)}(s/\sqrt\rho)\) with \(s=u\cdot v\), \(\rho=v\cdot v\), \(|u|=1\), the exact 8-dimensional Laplacian is
\[
 \Delta f=f_{ss}+4s f_{s\rho}+4\rho f_{\rho\rho}+16 f_\rho.
\]
The script expands \(f\) as an exact polynomial in \((s,\rho)\) and verifies \(\Delta f\equiv0\) coefficientwise (all rational coefficients zero). Since each summand uses the unit vector \(u=r/\|r\|\), every summand is harmonic, so any sum over a shell is harmonic.

**\(W(E_8)\)-invariance and transitivity.** Under the eight simple reflections, the exact orbit of a root has size 240 and the orbit of \(2e_1\) has size 2160, equal to the full shell sizes (confirmed by shell enumeration). Thus \(W(E_8)\) is transitive on both shells and each shell is \(W(E_8)\)-stable. Direct exact evaluation of both \(P_{20}^{(1)}\) and \(P_{20}^{(2)}\) at \((1/3,2/3,\dots,8/3)\) under all eight simple reflections is invariant. Therefore both polynomials are \(W(E_8)\)-invariant and harmonic, and their theta series are weight-24 cusp forms.

**Fixed-vector reduction.** Since \(W(E_8)\) is transitive on shell 1 and shell 2:
- \(\sum_{v\in\text{shell }n}P_{20}^{(1)}(v)\) is computed from the histogram of \(v_1+v_2\) (root \(r_0=e_1+e_2\));
- \(\sum_{v\in\text{shell }n}P_{20}^{(2)}(v)\) is computed from the histogram of \(2v_1\) (vector \(r_0'=2e_1\)), i.e. from the histogram of \(v_1\).

Direct \(O(240)\)/\(O(2160)\) zonal-sum checks at \(v_1=e_1+e_2\) and \(v_2=2e_1\) validate both normalizations:
- \(P_{20}^{(1)}(v_1)=126959616=c_1(1)/240\), \(P_{20}^{(2)}(v_1)=42747264=c_2(1)/240\);
- \(P_{20}^{(1)}(v_2)=4863688704=c_1(2)/2160\), \(P_{20}^{(2)}(v_2)=287106978816=c_2(2)/2160\).

## 2. H3A: shell sums and \(S_{24}\) decomposition

Direct 8-coordinate enumeration visited all \(794{,}160\) \(E_8\) vectors with \(1\le n\le10\); shell counts match \(240\sigma_3(n)\):
`240, 2160, 6720, 17520, 30240, 60480, 82560, 140400, 181680, 272160`.
Exact shell sums (all integers):

| \(n\) | \(c_1(n)=\sum_{\text{shell }n}P_{20}^{(1)}\) | \(c_2(n)=\sum_{\text{shell }n}P_{20}^{(2)}\) | \(c_1(n)/c_1(1)\) | \(c_2(n)/c_2(1)\) |
|---:|---:|---:|---:|---:|
| 1 | 30470307840 | 10259343360 | 1 | 1 |
| 2 | 10505567600640 | 620151074242560 | 14136/41 | 35603544/589 |
| 3 | 5457553187143680 | -27759908441825280 | 7343532/41 | -1593726372/589 |
| 4 | 379431231915294720 | 793697341166714880 | 510552128/41 | 45567022912/589 |
| 5 | 1202681681923276800 | -8868929790996172800 | 1618295070/41 | -509174852970/589 |
| 6 | -28426146244429086720 | 79110329540643717120 | -38249432928/41 | 4541809593888/589 |
| 7 | -14843309405723688960 | -612870472608069795840 | -19972744904/41 | -35185556784616/589 |
| 8 | 724618988935446528000 | 3239439760615145472000 | 975027187200/41 | 9788407411200/31 |
| 9 | -436291763565731512320 | -10194646700266507745280 | -14318587323 | -585285694781247/589 |
| 10 | -9081784105980080947200 | 14461959965688513331200 | -12220196471280/41 | 830276765372880/589 |

The \(2\times2\) matrix at \((q^1,q^2)\) is
\[
 M=\begin{pmatrix}30470307840&10505567600640\\10259343360&620151074242560\end{pmatrix},
 \qquad \det M=18788413914270840913920000.
\]
For the literal mean normalization \(P_{20}^{(1)}/240\), \(P_{20}^{(2)}/2160\), the determinant is \(36243082396355788800=\det M/(240\cdot2160)\ne0\).

**Eigenform decomposition.** In the Round-28 basis \(B_1=E_4^3\Delta\), \(B_2=\Delta^2\),
\[
 f_{24}^{\pm}=B_1+\bigl(-156\pm12\sqrt{144169}\bigr)B_2,\qquad a_2(f_{24}^{\pm})=540\pm12\sqrt{144169}.
\]
Writing \(A_i=\alpha_i+\beta_i\sqrt{144169}\), \(B_i=\alpha_i-\beta_i\sqrt{144169}\):
- \(P_{20}^{(1)}\): \(\alpha_1=15235153920\), \(\beta_1=-247849943040/144169\).
- \(P_{20}^{(2)}\): \(\alpha_2=5129671680\), \(\beta_2=25608792867840/144169\).
- Exact check \(\theta_i(n)=A_i f_{24}^+(n)+B_i f_{24}^-(n)\) for all \(1\le n\le10\): **True** for both. The script also verifies \(T_2f_{24}^{\pm}=a_2(f_{24}^{\pm})f_{24}^{\pm}\) for \(1\le n\le5\) and \(T_3f_{24}^{\pm}=a_3(f_{24}^{\pm})f_{24}^{\pm}\) for \(1\le n\le3\) (both True).
- All four \(A_i,B_i\) are nonzero (both \(\alpha_i\ne0\), \(\beta_i\ne0\)).
- Change-of-basis: \(\beta_1\alpha_2-\alpha_1\beta_2=-391425289880642519040000/144169\ne0\), hence
  \(\det\begin{pmatrix}A_1&B_1\\A_2&B_2\end{pmatrix}=2\sqrt{144169}(\beta_1\alpha_2-\alpha_1\beta_2)\ne0\), so both eigenforms are isolated.

## 3. H3B: \(D=-71\), class group and exact cos combinations

The seven reduced primitive positive-definite forms of discriminant \(-71\) are
\[
 [1,1,18],\ [2,1,9],\ [2,-1,9],\ [3,1,6],\ [3,-1,6],\ [4,3,5],\ [4,-3,5].
\]
All are primitive and have discriminant \(-71\); PARI `qfbclassno(-71)=7`. The class group of any imaginary quadratic field is abelian, so \(\mathrm{Cl}(-71)=C_7\). The Hilbert class field \(H\) has \(\mathrm{Gal}(H/\mathbb Q)\simeq \mathrm{Cl}(-71)\rtimes\mathrm{Gal}(K/\mathbb Q)=C_7\rtimes C_2=D_7\) of order 14 (the LMFDB record has `projective_image="D7"`, `artin_degree=14`).

With generator \(g=[2,1,9]\), exact PARI composition (`qfbcomp` followed by `qfbred`) gives:
`g^0=(1,1,18), g^1=(2,1,9), g^2=(4,-3,5), g^3=(3,1,6), g^4=(3,-1,6), g^5=(4,3,5), g^6=(2,-1,9), g^7=(1,1,18)`.
Complex conjugation sends \(g^k\mapsto g^{-k}\) and \(Q_{g^{-k}}(x,y)=Q_{g^k}(x,-y)\), so the Epstein zeta functions pair as \(Z_{g^k}=Z_{g^{-k}}\); exact count equality \(r[g^k]=r[g^{-k}]\) for all \(n\le2000\) was checked for \(k=1,2,3\). Thus only four norm-distinct Epstein zetas occur:
\[
 A_0=Z_{[1,1,18]},\quad A_1=Z_{[2,1,9]}=Z_{[2,-1,9]},\quad
 A_2=Z_{[4,-3,5]}=Z_{[4,3,5]},\quad A_3=Z_{[3,1,6]}=Z_{[3,-1,6]}.
\]
(Directive naming: \(A_0\leftrightarrow Q_1\), \(A_1\leftrightarrow Q_2^\pm\), \(A_2\leftrightarrow Q_3^\pm\), \(A_3\leftrightarrow Q_4^\pm\).)

For additive characters \(\chi_j(g)=\zeta_7^j\), \(j=1,\dots,6\), Fourier inversion on \(C_7\) gives, with \(Z_{g^k}=2\zeta_{g^k}\):
\[
 L(s,\chi_j)=\sum_{k=0}^6\chi_j(g^k)\zeta_{g^k}(s)
 =\frac12\sum_{k=0}^6\zeta_7^{jk}Z_{g^k}(s)
 =\frac12\Bigl[Z_0+2\cos\tfrac{2\pi j}{7}Z_1+2\cos\tfrac{4\pi j}{7}Z_2+2\cos\tfrac{6\pi j}{7}Z_3\Bigr]
\]
\[
 =\frac12 Z_0+\cos\tfrac{2\pi j}{7}Z_1+\cos\tfrac{4\pi j}{7}Z_2+\cos\tfrac{6\pi j}{7}Z_3,
 \qquad Z_k:=Z_{Q_k}.
\]
Here each conjugate pair contributes the factor \(2\cos(2\pi jk/7)\) inside the bracket, and \(L(s,\chi_{7-j})=L(s,\chi_j)\) because the \(Z_k\) are real; the three distinct real-valued forms correspond to \(j=1,2,3\).

**Pole cancellation.** Each all-representation Epstein zeta has residue \(2\pi/\sqrt{71}\) at \(s=1\) (and each primitive \(Z_Q/\zeta(2s)\) has residue \(12/(\pi\sqrt{71})\)). The bracket weights satisfy exactly
\[
 1+2\cos\tfrac{2\pi j}{7}+2\cos\tfrac{4\pi j}{7}+2\cos\tfrac{6\pi j}{7}=0,
 \qquad\text{equivalently}\qquad \frac12+\cos\tfrac{2\pi j}{7}+\cos\tfrac{4\pi j}{7}+\cos\tfrac{6\pi j}{7}=0.
\]
The script verifies this in the exact cubic field for all \(j=1,2,3\). Therefore the residue at \(s=1\) cancels for both all-representation and primitive series. No extra local corrections occur: \(h=7\) is odd, so the ramified ideal \(\mathfrak P\mid71\) satisfies \([\mathfrak P]^2=1\) in \(C_7\), hence \([\mathfrak P]=1\) and \(\chi_j(\mathfrak P)=1\); also \(-71\equiv1\pmod8\), so 2 splits.

**Exact cubic field.** Let \(K=\mathbb Q[y]/(y^3-y^2-2y+1)\), the real cubic field \(3.3.49.1\) (discriminant 49), with \(y=-2\cos(2\pi/7)\). Then
\[
 2\cos\tfrac{2\pi}{7}=-y,\qquad 2\cos\tfrac{4\pi}{7}=y^2-2,\qquad 2\cos\tfrac{6\pi}{7}=1+y-y^2,
\]
and the coefficients are
\[
 a_j(n)=\frac12\Bigl(r_0(n)+w_{j,1}r_1(n)+w_{j,2}r_2(n)+w_{j,3}r_3(n)\Bigr),
\]
where \((w_{j,1},w_{j,2},w_{j,3})\) is the cyclic permutation of \((-y,y^2-2,1+y-y^2)\) for \(j=1,2,3\). The Galois automorphisms are \(\sigma_2(y)=2-y^2\) and \(\sigma_3(y)=y^2-y-1\); exact checks for all \(n\le2000\) confirm \(a_2=\sigma_2(a_1)\) and \(a_3=\sigma_3(a_1)\). All \(a_j(n)\) are algebraic integers in \(\mathbb Z[y]\) (denominators 1). First coefficients of the \(j=1\) embedding:
\[
 a_1(1)=1,\ a_1(2)=-y,\ a_1(3)=1+y-y^2,\ a_1(4)=-1+y^2,\ a_1(5)=-2+y^2,\ a_1(6)=-1+y,\ a_1(7)=0,\ a_1(8)=1-y^2.
\]
For \(j=2\): \(a_2(2)=y^2-2\), \(a_2(3)=-y\), \(a_2(4)=2+y-y^2\), \(a_2(5)=1+y-y^2\), \(a_2(6)=1-y^2\). For \(j=3\): \(a_3(2)=1+y-y^2\), \(a_3(3)=y^2-2\), \(a_3(4)=1-y\), \(a_3(5)=-y\), \(a_3(6)=-2-y+y^2\).

Representation counts were computed by exact enumeration of \(4aQ=(2ax+by)^2+71y^2\). First values: \(r_0(1..10)=[2,0,0,2,0,0,0,0,2,0]\), \(r_1(1..10)=[0,2,0,0,0,0,0,2,2,2]\), \(r_2(1..10)=[0,0,0,2,2,2,0,0,0,0]\), \(r_3(1..10)=[0,0,2,0,0,2,0,2,0,2]\).

## 4. PARI/GP and LMFDB verification; Hecke checks

PARI/GP (`cypari2`, PARI 2.17.2) was run on `F = mfinit([71,1,Mod(70,71)],1)` and `f = mfeigenbasis(F)[1]`:
- `mfdim(F) = 3`; `mffields(F) = [y^3 - y^2 - 2*y + 1]`; `mfparams(f) = [71, 1, -71, y^3 - y^2 - 2*y + 1, t + 1]`.
- Exact comparison of our \(a_1(n)\) with `Vec(mfcoefs(f,2000))[n+1]` for all \(1\le n\le2000\): **0 mismatches**. The other two forms are the exact \(\sigma_2,\sigma_3\)-conjugates.
- Live LMFDB API query `https://www.lmfdb.org/api/mf_newforms/?level=71&weight=1&_format=json` returns one row: `label=71.1.b.a`, `dim=3`, `relative_dim=3`, `field_poly=[1,-2,-1,1]`, `field_disc=49`, `nf_label=3.3.49.1`, `char_conductor=71`, `conrey_index=70`, `char_order=2`, `char_parity=-1`, `cm_discs=[-71]`, `artin_image=14.1`, `projective_image=D7`, `artin_degree=14`, `artin_field_label=7.1.357911.1`.
- Compare our field trace \(\operatorname{Tr}(a_1(n))=3a_0+a_1+5a_2\) with all LMFDB `traces` for \(n\le2000\): **0 mismatches**; first ten traces are `[3,-1,-1,2,-1,-2,0,-2,2,-2]` in both.
- PARI caveat: `mfcoef(f,1)` returns `Mod(3*y^2 - 3*y - 3, y^3-y^2-2*y+1)` while `mfcoefs(f,5)[2]` returns `Mod(1, ...)`; all \(n\ge2\) agree. This is a one-shot PARI n=1 anomaly; the script uses `mfcoefs`.

**Hecke multiplicativity** was checked in the exact cubic field for all coprime \(m,n\):
- \(mn\le500\): 1785 coprime pairs per form, **0 violations**.
- \(mn\le2000\): 8811 coprime pairs per form, **0 violations**.

**Hecke prime-square relation** \(a(p^2)=a(p)^2-\chi_{-71}(p)\):
- for all primes with \(p^2\le2000\) (14 primes per form): **0 violations**;
- stronger check with representation counts up to 250000: for all 95 primes \(p\le500\), **0 violations** for each of the three forms. In particular \(a(71)=1\), \(a(71^2)=1=a(71)^2\) (since \(\chi_{-71}(71)=0\)).
- \(\chi_{-71}(p)\) was cross-checked against PARI `kronecker(-71,p)` for all primes \(p\le71\): 0 mismatches.

## 5. Exact vs numerical vs prior art

**Exact / proved (here and classical).**
- Classical: Gegenbauer zonal harmonics on \(S^7\); harmonic theta series of even unimodular \(E_8\) are level-one modular forms of weight \(4+k\); \(S_{24}\) has dimension 2 and its Hecke eigenforms have \(a_2=540\pm12\sqrt{144169}\); imaginary quadratic ideal-class character decomposition (Hecke/Deligne–Serre); \(\mathrm{Cl}(-71)=C_7\), \(|\mathrm{Cl}(H/\mathbb Q)|=14\) with dihedral structure.
- Exact computations certified here: shell-size and orbit-size checks; exact Laplacian zero for the \(k=20\) zonal kernel; exact \(W(E_8)\)-invariance evaluation; exact shell enumeration and integer shell sums \(c_1,c_2\) for \(n\le10\); exact nonzero determinant; exact rational decomposition into \(f_{24}^{\pm}\); exact class-group composition and pair equalities; exact Fourier weights in \(\mathbb Q[y]/(y^3-y^2-2y+1)\); exact coefficient comparisons with PARI via `mfcoefs` for \(n\le2000\); exact Hecke multiplicativity and prime-square recurrences in \(\mathbb Z[y]\) (zero violations).

**Numerical only.** The illustrative decimals quoted for residues (\(\operatorname{Res}Z_Q=2\pi/\sqrt{71}\approx0.7456769078\), primitive \(12/(\pi\sqrt{71})\approx0.4533172015\)) and the LMFDB/API lookup are not used to prove any identity; all field polynomial identities are exact. The live LMFDB check depends on network availability at run time; the PARI exact comparison is independent of the network.

**Prior art / not new as a theorem.** The level-one cusp forms and their coefficients are standard; the weight-24 eigenforms over \(\mathbb Q(\sqrt{144169})\) are already in Round 28 and standard tables. Weight-one level-71 forms are the standard LMFDB orbit 71.1.b.a (dimension 3, coefficient field 3.3.49.1, CM by \(\mathbb Q(\sqrt{-71})\)). The contribution here is the explicit shell-1 vs shell-2 construction and exact splitting certificate, plus the explicit class-group Fourier packaging for \(D=-71\). No new L-function, zero theorem, or RH claim is made.

## 6. Falsification, caveats, reproduce

- Falsification for H3A: the determinant criterion \(\det M\ne0\) could have failed; it did not. If it had been zero, the script would have reported collinearity and tested shell \(n=3\) or a non-zonal \(P_8P_{12}\) product. All direct shell-sum cross-checks at shells 1 and 2 agree exactly.
- Falsification for H3B: Hecke multiplicativity or \(a(p^2)=a(p)^2-\chi_{-71}(p)\) could have failed (which would falsify the class-group multiplication table); zero violations occurred for all three forms, up to \(n=2000\) and for all primes \(p\le500\).
- Caveats: (i) the Round-28/29 normalization is the unnormalised sum; divide by 240/2160 to obtain the literal shell mean (determinant scales by \(1/518400\)). (ii) “\(D_7\)” refers to \(\mathrm{Gal}(H_{-71}/\mathbb Q)\), not \(\mathrm{Cl}(-71)=C_7\). (iii) PARI `mfcoef(f,1)` anomaly noted above; use `mfcoefs`. (iv) The three forms are one LMFDB orbit 71.1.b.a of dimension 3 over the real cubic field 3.3.49.1, not three rational forms. (v) The coefficient comparisons are finite exact checks on the stated ranges; the modularity/identification statements use the classical theta/Hecke correspondences and PARI's certified modular-form construction.

Reproduce:
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round29_e8_s24_d71.py > experiments/output_round29_e8_s24_d71.txt
```
