# Round 28 — Track 3: Higher-degree W(E8)-invariant harmonic tower P12,P14,P18,P20

**Date:** 2026-12-31 (round 28). **Script:** `../experiments/pythagorean_zeta_round28_e8_tower.py`.
**Output:** `../experiments/output_round28_e8_tower.txt` (exit 0, 17.7 s).
**Scope:** exact rational/integer arithmetic throughout; no floating point in any identity
or shell sum. `/home/raver1975/lean` was read-only and never modified.

## 0. Verdict in one box

1. **Gegenbauer normalization audited; baseline typo found.** For \(d=8\), \(\lambda=d/2-1=3\),
   the standard generating function is \((1-2tz+z^2)^{-3}=\sum_{k\ge0}C_k^{(3)}(t)z^k\).
   The correct polynomial at \(k=8\) is
   \[
     C_8^{(3)}(t)=11520t^8-16128t^6+6720t^4-840t^2+15,\qquad C_8^{(3)}(1)=1287.
   \]
   The polynomial \(\tfrac12(3003t^8-5460t^6+3150t^4-588t^2+21)\) quoted in the Round-28
   baseline/directive is **not** \(C_8^{(3)}\) (its value at \(t=1\) is \(63\ne1287\)).
   With the standard \(C_k^{(3)}\), the root-zonal sum
   \(P_8^{\rm zon}(v)=\sum_{r\in\Phi(E_8)}\|v\|^8C_8^{(3)}(r\cdot v/(\sqrt2\|v\|))\)
   satisfies the exact identity \(P_8^{\rm zon}=720\,(S_8-30Q^4)=720\,P_8^{\rm Round27}\).
2. **Explicit tower for \(k=8,12,14,18,20\).** With \(Q(v)=v\cdot v\),
   \(S_m(v)=\sum_{r\in\Phi(E_8)}(r\cdot v)^m\) (\(m\) even),
   \[
     P_k(v)=\sum_{j=0}^{k/2}d_{k,j}Q(v)^jS_{k-2j}(v),\quad
     d_{k,j}=(-1)^j\frac{(k-j+2)(k-j+1)}2\binom{k-j}{j}2^{k/2-j}.
   \]
   Each \(P_k\) was built exactly in the \(y_i=x_i^2\) / \(e_8=x_1\cdots x_8\) representation;
   exact Euclidean Laplacian verified \(\nabla^2P_k=0\) for all five \(k\) (monomial counts
   \(331,1752,3552,12224,21164\)). Exact evaluation under all eight simple reflections verifies
   \(W(E_8)\)-invariance. Root values \(P_k(e_1+e_2)\) are
   \(103680,1053696,3041280,31309824,126959616\), matching \(c_{P_k}(1)/240\).
3. **Invariant harmonic dimensions.** Fischer decomposition gives
   \(\dim H_k^W=\dim I_k-\dim I_{k-2}\) from invariant degrees
   \(\{2,8,12,14,18,20,24,30\}\). Thus \(\dim H_8^W=\dim H_{12}^W=\dim H_{14}^W=
   \dim H_{18}^W=1\) (unique up to scale), but \(\dim H_{20}^W=8-6=2\).
   **\(P_{20}\) is not unique up to scale**; zonal \(P_{20}\) is one distinguished rational
   element of this 2-dimensional space.
4. **Exact shell sums to \(n\le10\).** Direct 8-coordinate enumeration visited all
   \(794{,}160\) E8 vectors with half-norm \(1\le n\le10\); counts match
   \(r_{E_8}(n)=240\sigma_3(n)\). Using \(W(E_8)\)-transitivity on roots,
   \(L_m(n)=\sum_{(v,v)=2n}S_m(v)=240\sum_{(v,v)=2n}((e_1+e_2)\cdot v)^m\), read exactly
   from inner-product histograms, gives all \(c_{P_k}(n)\). All \(c_{P_k}(1)\ne0\).
5. **Level-one cusp forms: exact agreement (0 mismatches to \(n=10\)).**
   - \(k=12\) (weight 16): \(c_{P_{12}}(n)/c_{P_{12}}(1)=[q^n]\,E_4\Delta\).
   - \(k=14\) (weight 18): \(c_{P_{14}}(n)/c_{P_{14}}(1)=[q^n]\,E_6\Delta\).
   - \(k=18\) (weight 22): \(c_{P_{18}}(n)/c_{P_{18}}(1)=[q^n]\,E_4E_6\Delta\).
   - \(k=20\) (weight 24): \(\dim S_{24}=2\); the zonal theta series is an exact rational
     linear combination of the two Hecke eigenforms \(f_{24}^{\pm}\) over
     \(\mathbb Q(\sqrt{144169})\), with \(a_2(f_{24}^{\pm})=540\pm12\sqrt{144169}\).
6. **Falsification.** No shell-sum mismatch at any \(n\le10\) (hence none at \(n\le6\));
   no \(c(1)=0\). Only baseline discrepancies: (i) the quoted \(C_8^{(3)}\) polynomial and
   (ii) the implicit assumption that the degree-20 invariant harmonic is unique (it is not).
   Higher forms are classical level-one cusp forms; no new L-function or RH claim.

## 1. Gegenbauer/zonal formula and exact polynomial construction

Standard E8 roots \(R=\{\pm e_i\pm e_j\ (i<j)\}\cup\{\tfrac12(\pm1,\ldots,\pm1):
\text{even \# of minus}\}\), \(240\) roots with \(\|r\|^2=2\). The zonal spherical harmonic
of degree \(k\) is \(\|v\|^kC_k^{(3)}(u\cdot v/\|v\|)\) for unit \(u\); summing over
\(u=r/\sqrt2\), \(r\in R\), gives \(P_k\). Each summand is homogeneous harmonic of degree
\(k\); the sum is harmonic and \(W(E_8)\)-invariant because \(R\) is \(W(E_8)\)-stable.

Using
\(C_k^{(3)}(t)=\sum_{j=0}^{\lfloor k/2\rfloor}(-1)^j\frac{(3)_{k-j}}{(k-j)!}
\binom{k-j}{j}(2t)^{k-2j}\) with \(\frac{(3)_n}{n!}=\frac{(n+2)(n+1)}2\),
and independently the recurrence
\((n+1)C_{n+1}^{(3)}=2(n+3)tC_n^{(3)}-(n+5)C_{n-1}^{(3)}\), exact equality was verified for
\(k=8,12,14,18,20\). Correct polynomials begin:
\[ C_8^{(3)}(t)=11520t^8-16128t^6+6720t^4-840t^2+15,\quad C_{12}^{(3)}(t)=372736t^{12}-878592t^{10}+760320t^8-295680t^6+50400t^4-3024t^2+28, \]
\[ C_{14}^{(3)}(t)=1966080t^{14}-5591040t^{12}+6150144t^{10}-3294720t^8+887040t^6-110880t^4+5040t^2-36. \]
The \(k=18,20\) polynomials are in the output; \(C_k^{(3)}(1)=(6)_k/k!\) gives
\(1287,6188,11628,33649,53130\). Substituting
\(t=r\cdot v/(\sqrt2\|v\|)\) into the monomial \(t^{k-2j}\) gives
\(2^{-(k/2-j)}Q^j(r\cdot v)^{k-2j}\), yielding the root-sum formula
\[ P_k(v)=\sum_{j=0}^{k/2}d_{k,j}Q(v)^jS_{k-2j}(v),\qquad d_{k,j}=(-1)^j\frac{(k-j+2)(k-j+1)}2\binom{k-j}{j}2^{k/2-j}. \]
Explicit \(d\)-rows (\(j=0,\ldots,k/2\)):
```
k= 8: 720, -2016, 1680, -420, 15
k=12: 5824, -27456, 47520, -36960, 12600, -1512, 28
k=14: 15360, -87360, 192192, -205920, 110880, -27720, 2520, -36
k=18: 97280, -744192, 2350080, -3960320, 3843840, -2162160, 672672, -102960, 5940, -55
k=20: 236544, -2042880, 7441920, -14883840, 17821440, -13069056, 5765760,
      -1441440, 180180, -8580, 66
```
For even \(m\), \(S_m\) is an explicit polynomial in \(y_i=x_i^2\) and \(e_8=x_1\cdots x_8\):
integer roots contribute \(\sum_{i<j}\sum_{a\ {\rm even}}4\binom ma
y_i^{a/2}y_j^{(m-a)/2}\); half-roots contribute
\(2^{7-m}[\sum_{{\rm even}\,a,\sum a=m}\binom ma\prod y_i^{a_i/2}
+\sum_{{\rm odd}\,a,\sum a=m}\binom ma e_8\prod y_i^{(a_i-1)/2}]\).
Representing polynomials by tag 0 \(=y^a\) and tag 1 \(=e_8y^a\) makes the Euclidean
Laplacian exact: \(\partial_i^2y_i^a=2a(2a-1)y_i^{a-1}\) and
\(\partial_i^2e_8y_i^a=(2a+1)(2a)e_8y_i^{a-1}\). The script verified
\(\Delta P_k=0\) exactly (empty dictionary) for all \(k\), plus exact invariance under
\(s_1,\ldots,s_8\) on a generic rational test vector, and
\(P_8^{\rm zon}=720P_8^{\rm R27}\) coefficientwise.

## 2. Shell enumeration and exact shell sums

Direct coordinate generation over integer E8 vectors (\(\sum x_i\) even) and half-integer
vectors \(w/2\) (\(w_i\) odd, \(\sum w_i\equiv0\pmod4\)) was run for \(n=1,\ldots,10\):
\(794{,}160\) vectors total. All counts match \(r_{E_8}(n)=240\sigma_3(n)\):
\[ 240,2160,6720,17520,30240,60480,82560,140400,181680,272160. \]
For \(r_0=e_1+e_2\) the exact histogram of \(t=r_0\cdot v=v_1+v_2\) is, e.g.,
\(n=1\): \(\{-2:1,-1:56,0:126,1:56,2:1\}\) and
\(n=2\): \(\{-2:126,-1:576,0:756,1:576,2:126\}\).
By \(W(E_8)\)-transitivity on roots and shell invariance,
\[ \sum_{(v,v)=2n}S_m(v)=\sum_{r\in R}\sum_{(v,v)=2n}(r\cdot v)^m =240\sum_{(v,v)=2n}(r_0\cdot v)^m=:240H_m(n). \]
Thus \(c_{P_k}(n)=\sum_j d_{k,j}(2n)^j\,240H_{k-2j}(n)\), all exact integers.
Cross-checks: zonal \(k=8\) sums equal \(720\cdot34560\,\tau(n)\) for \(n\le10\);
and \(c_{P_k}(1)/240=P_k(r_0)\) for every \(k\).

First shell sums (\(c(1)\) and ratios \(c(n)/c(1)\) for \(n=1,\ldots,6\)):
\[
\begin{array}{c|r|rrrrrr}
k & c(1) & n=1&2&3&4&5&6\\ \hline
8 &24\,883\,200&1&-24&252&-1472&4830&-6048\\
12&252\,887\,040&1&216&-3348&13888&52110&-723168\\
14&729\,907\,200&1&-528&-4284&147712&-1025850&2261952\\
18&7\,514\,357\,760&1&-288&-128844&-2014208&21640950&37107072\\
20&30\,470\,307\,840&1&\frac{14136}{41}&\frac{7343532}{41}&
\frac{510552128}{41}&\frac{1618295070}{41}&\frac{-38249432928}{41}
\end{array}
\]
Full \(n\le10\) integer tables are in the output. No \(c_{P_k}(1)=0\); all five are positive.

## 3. Modular-form identifications and weight-24 eigenform decomposition

For homogeneous harmonic \(P\) of degree \(k\) on even unimodular rank-8 E8,
\(\theta_{E_8,P}(z)=\sum_{v\in E_8}P(v)e^{\pi iz(v,v)}=\sum_nc_P(n)q^n\)
is a level-one modular form of weight \(4+k\); since \(P(0)=0\), it is a cusp form.
Here \(\dim S_{16}=\dim S_{18}=\dim S_{22}=1\), \(\dim S_{24}=2\), with
\(S_{16}=\mathbb C E_4\Delta\), \(S_{18}=\mathbb C E_6\Delta\),
\(S_{22}=\mathbb C E_4E_6\Delta\), \(S_{24}=\mathbb C E_4^3\Delta\oplus\mathbb C\Delta^2\).
Exact \(q\)-expansions give:
\[
\begin{array}{c|rrrrrr}
 &n=1&2&3&4&5&6\\ \hline
E_4\Delta&1&216&-3348&13888&52110&-723168\\
E_6\Delta&1&-528&-4284&147712&-1025850&2261952\\
E_4E_6\Delta&1&-288&-128844&-2014208&21640950&37107072
\end{array}
\]
For \(k=12,14,18\), \(c_{P_k}(n)/c_{P_k}(1)\) matches the corresponding row exactly for all
\(1\le n\le10\) (zero mismatches), giving
\[ \theta_{E_8,P_{12}}=252\,887\,040\,E_4\Delta,\quad \theta_{E_8,P_{14}}=729\,907\,200\,E_6\Delta,\quad \theta_{E_8,P_{18}}=7\,514\,357\,760\,E_4E_6\Delta. \]

**Weight 24 / \(k=20\).** In the basis \(B_1=E_4^3\Delta\) (\(q^1\) coeff 1),
\(B_2=\Delta^2\) (\(q^1\) coeff 0),
\[ \theta_{E_8,P_{20}}=30\,470\,307\,840\,B_1-10\,701\,766\,656\,000\,B_2 \]
(verified \(n\le10\)). The Hecke operator \(T_2\), \((T_2f)_n=a_{2n}+2^{23}a_{n/2}\), has
matrix \(T_2=\begin{pmatrix}696&1\\20\,736\,000&384\end{pmatrix}\)
in the ordered basis \((B_1,B_2)\), with trace \(1080\), determinant \(-20\,468\,736\), and
discriminant \(1080^2-4(-20\,468\,736)=83\,041\,344=24^2\cdot144\,169\).
Eigenvalues are \(\lambda_\pm=540\pm12\sqrt{144\,169}\) (irrational since
\(379^2<144\,169<380^2\)), and normalized eigenforms are
\[
f_{24}^{\pm}=B_1+(\lambda_\pm-696)B_2
=B_1+\bigl(-156\pm12\sqrt{144\,169}\bigr)B_2.
\]
First coefficients as pairs \((a,b)\) for \(a+b\sqrt{144\,169}\):
\(n=1:(1,0);\ n=2:(540,\pm12);\ n=3:(169740,\mp576);\
n=4:(12663328,\pm12960);\ n=5:(36534510,\mp180480)\) (upper sign \(f_{24}^+\)).
The script verified \(T_2f_{24}^+=\lambda_+f_{24}^+\) exactly for \(1\le n\le5\) and
\(T_3f_{24}^+=(169740-576\sqrt{144\,169})f_{24}^+\) for \(1\le n\le3\).
The exact decomposition of the zonal theta series is
\(\theta_{E_8,P_{20}}=Af_{24}^{+}+Bf_{24}^{-}\), with
\[ A=\alpha+\beta\sqrt{144\,169},\quad B=\alpha-\beta\sqrt{144\,169},\quad \alpha=\frac{c(1)}2=15\,235\,153\,920,\quad \beta=\frac{c(2)-540c(1)}{24\cdot144\,169}=-\frac{247\,849\,943\,040}{144\,169}. \]
Both \(A,B\) are nonzero. Equality \(Af^+(n)+Bf^-(n)=c_{P_{20}}(n)\) is exact for all
\(1\le n\le10\). In particular \(c_{P_{20}}(n)/c(1)\) is rational but not all integers;
reduced denominators \(41\) occur (e.g. \(c(2)/c(1)=14136/41\)), reflecting that the zonal
theta series is a rational combination of two irrational eigenforms, not an eigenform.

## 4. Normalization relative to Round 26/27 and Leech/E8³

With \(P_k(v)=\sum_r\|v\|^kC_k^{(3)}(r\cdot v/(\sqrt2\|v\|))\), we have
\(c_{P_k}(1)=240P_k(r_0)\) and \(\theta_{E_8,P_k}=c_{P_k}(1)F_k\), where \(F_k\) is the
level-one cusp form with \(q^1\)-coefficient 1. Equivalently \(P_k/P_k(r_0)\) has root value
1 and theta series \(240F_k\).

At \(k=8\), Round 27's \(P_8^{\rm R27}=S_8-30Q^4\) has root value 144, \(c=34560\),
\(\theta=34560\Delta\). Here \(P_8^{\rm zon}=720P_8^{\rm R27}\), root value \(103680\), and
\[ \theta_{E_8,P_8^{\rm zon}}=720\cdot34560\,\Delta=24\,883\,200\,\Delta. \]
With Round-26 \(\theta_{E_8^3}-\theta_{\rm Leech}=720\Delta\),
\[
\theta_{E_8,P_8^{\rm zon}}=34\,560\,(\theta_{E_8^3}-\theta_{\rm Leech})=720\cdot48\,(\theta_{E_8^3}-\theta_{\rm Leech}),
\]
so the Round-27 conversion \(48\) and the zonal conversion \(720\) are exactly consistent.

For \(k=12,14,18,20\) the weights \(16,18,22,24\) exceed the rank-24 theta weight 12;
there is no direct Leech/E8³ theta difference of Round-26 type. The normalized cusp forms
are the standard level-one forms \(E_4\Delta,E_6\Delta,E_4E_6\Delta\), and the rational
trace combination of \(f_{24}^{\pm}\); no new Leech-type identity is claimed.

## 5. Falsification, errata, and honest status

**Falsification checks.**
- Shell counts match \(240\sigma_3(n)\) for \(n=1,\ldots,10\) (794,160 vectors).
- \(c_{P_k}(1)\ne0\) for \(k=12,14,18,20\); no vanishing/zonal-projection failure.
- \(k=12,14,18\): exact cusp-form coefficient agreement for all \(1\le n\le10\),
  zero mismatches (in particular none at \(n\le6\)).
- \(k=20\): exact Hecke eigenform decomposition verified through \(n=10\); no discrepancy.
- Cross-checks: \(P_8^{\rm zon}=720P_8^{\rm R27}\) coefficientwise; zonal \(k=8\) shell sums
  equal \(720\cdot34560\tau(n)\); polynomial root values equal \(c(1)/240\).

**Baseline corrections / errata.**
1. The quoted polynomial \(\tfrac12(3003t^8-5460t^6+3150t^4-588t^2+21)\) is not the
   standard \(C_8^{(3)}\): at \(t=1\) it gives 63 instead of \((6)_8/8!=1287\). The correct
   \(C_8^{(3)}\) is in §0–§1; only with it does the zonal sum equal \(720P_8^{\rm R27}\).
   Round 27's explicit \(P_8=S_8-30Q^4\) itself was verified independently and is correct.
2. **\(P_{20}\) is not unique up to scale.** The invariant harmonic space at degree 20 is
   \(2\)-dimensional (\(\dim I_{20}-\dim I_{18}=8-6=2\)). The zonal \(P_{20}\) is a canonical
   rational element; its theta series is a genuine non-eigen rational combination of the
   two weight-24 eigenforms. "The degree-20 invariant harmonic" should read "the zonal one"
   (or one of two).

**Proved/classical vs computed/new.**
- Classical: spherical Gegenbauer harmonics; Poisson summation giving weight \(4+k\)
  level-one modularity of weighted E8 theta series (Hecke–Schoeneberg;
  Venkov–de la Harpe–Pache; Pache; Bannai–Miezaki); Hilbert series of the \(W(E_8)\)
  invariant ring; level-one cusp dimensions/bases; weight-24 Hecke eigenforms over
  \(\mathbb Q(\sqrt{144169})\) with \(a_2=540\pm12\sqrt{144169}\).
- Computed/new here: explicit tower formula with exact \(d_{k,j}\); exact polynomial
  certificates (Laplacian zero, simple-reflection invariance,
  \(P_8^{\rm zon}=720P_8^{\rm R27}\), dimension audit); direct coordinate shell sums to
  \(n=10\) for \(k=12,14,18,20\); exact identification of weight-16/18/22 forms; exact
  rational decomposition of zonal \(P_{20}\) theta into \(f_{24}^{\pm}\) with explicit
  \(A,B\in\mathbb Q(\sqrt{144169})\) and T2/T3 eigen-checks.
- Not claimed: no new cusp form, Euler product, L-function, Hecke multiplicity-one proof,
  RH or Lehmer result. Eigenforms/cusp forms are standard level-one objects; contribution is
  explicit exact zonal packaging and verified shell computations.

## 6. Reproduce
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round28_e8_tower.py \
  > experiments/output_round28_e8_tower.txt
```
Runs in ~18 s using only the Python standard library. All finite identities are exact checks
on the stated ranges; modular-form identifications use classical dimension formulas and
harmonic theta modularity. `~/lean` was not touched.
