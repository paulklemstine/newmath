# Number-field rational-scale theorem from the ideal-pair convolution

**Round 18 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round18_nfscale.py`; output:
`../experiments/output_round18_nfscale.txt`. All writes are under `~/newmath`; `~/lean` was read-only and untouched. Related:
`round17/numberfield-classfield.md`, `round17/classgroup-general.md`, `round16/classgroup-inverse.md`,
`round15/function-field-2.md`, `round11/scaled-zeros-theorem.md`, `round13/erh-384-check.md`, `round10/unified-framework.md`.

## 0. Verdict

For a quadratic field \(K\) with class group \(\mathrm{Cl}(K)\), \(h=h_K\), partial zetas \(\zeta_k(s)\), and round-17 pair
series \(Q_k(s)=\zeta_k(3s)\zeta_k(s)=\sum_l\zeta_l(4s)P_{k-l}(s)\), the exact character transforms are
\[
 \widehat Q(\chi;s)=\frac1h\sum_{\psi}L_K(3s,\psi)L_K(s,\chi\psi^{-1}),\qquad
 \widehat P(\chi;s)=\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)}, \tag{0.1}
\]
\[
 P_0(s)=\frac1h\sum_\chi\widehat P(\chi;s)
 =\frac1{h^2}\sum_{\chi,\psi}\frac{L_K(3s,\psi)L_K(s,\chi\psi^{-1})}{L_K(4s,\chi)}. \tag{0.2}
\]
(0.1) is verified coefficient-by-coefficient through norm \(4096\) for \(D=-20,-23,-47,-120,5,40\) (max error
\(1.13\cdot10^{-14}\)); (0.2) agrees with direct truncated coprime principal-ideal pair counts at \(s=3\) to \(10^{-8}\). In
\(\Re s>1/8\), \(P_0\) has only the simple main poles \(s=1,1/3\); zeros \(\rho\) of each class-group \(L_K(s,\chi)\)
(including \(\zeta_K\)) give scaled pole candidates at \(s=\rho/4\), all on \(\Re s=1/8\) by family-384 ERH. Smoothed Perron
gives main terms from \(1,1/3\) and \(O(X^{1/8+\varepsilon})\) error; unweighted is conditional on \((L^*)\). All 28
first/second scaled zeros tested had nonzero \(\widehat Q\) and full residue (min \(1.2\cdot10^{-2}\)).

## 1. Exact Fourier transforms and finite checks

Characters of \(\mathrm{Cl}\) are unitary; \(\widehat f(\chi)=\sum_k\chi(k)f_k\) and \(L_K(s,\psi)=\sum_k\psi(k)\zeta_k(s)\)
imply by orthogonality \(\zeta_k(s)=\frac1h\sum_\psi\psi(k)^{-1}L_K(s,\psi)\). Hence
\[
 \widehat Q(\chi;s)=\frac1{h^2}\sum_{\psi,\phi}L_K(3s,\psi)L_K(s,\phi)\sum_k\chi\psi^{-1}\phi^{-1}(k).
\]
The inner sum is \(h\) iff \(\phi=\chi\psi^{-1}\), proving the first identity in (0.1). Fourier transforming the ideal-pair
convolution \(Q_k=\sum_l\zeta_l(4s)P_{k-l}\) gives \(\widehat Q(\chi;s)=(\sum_l\chi(l)\zeta_l(4s))(\sum_m\chi(m)P_m(s))
=L_K(4s,\chi)\widehat P(\chi;s)\), so \(\widehat P=\widehat Q/L_K(4s,\chi)\). Fourier inversion at class \(0\) gives
\(P_0=h^{-1}\sum_\chi\widehat P(\chi,s)\), which is (0.2). These identities need no archimedean factors or units.

The script used the round-17 ideal enumerator (all ideals of norm \(\le4096\), PARI `bnfisprincipal`) and checked (0.1) for
every character and coefficient \(n\le4096\). Maximum errors for the six fields were
\(1.47\cdot10^{-15},1.13\cdot10^{-14},3.75\cdot10^{-15},9.80\cdot10^{-16},0, 1.47\cdot10^{-15}\). Evaluating (0.2) with PARI
`lfun` at \(s=3\) versus the direct truncated series \(\sum_{n\le4096}P_0(n)n^{-3}\) gave positive tail differences
\(8.6\cdot10^{-9}\)–\(2.1\cdot10^{-8}\), confirming the \(h^{-2}\) normalization.

## 2. Meromorphic structure of \(P_0\) and special points

Write (0.2) as a finite sum:
\[
 P_0(s)=\frac1h\sum_\chi\frac{\widehat Q(\chi;s)}{L_K(4s,\chi)},\qquad
 \widehat Q(\chi;s)=\frac1h\sum_\psi L_K(3s,\psi)L_K(s,\chi\psi^{-1}). \tag{2.1}
\]
For \(\chi\ne1\), \(L_K(s,\chi)\) is entire; \(L_K(s,1)=\zeta_K(s)\) has a simple pole at \(s=1\) with residue
\(\kappa_K=2^{r_1}(2\pi)^{r_2}h_KR_K/(w_K\sqrt{|D_K|})\).

**(a) Main poles.** \(L_K(3s,\psi)\) has a pole only for \(\psi=1\), at \(s=1/3\); \(L_K(s,\chi\psi^{-1})\) only for
\(\psi=\chi\), at \(s=1\). At \(s=1,1/3\), \(4s=4,4/3>1\), so \(L_K(4s,\chi)\ne0\). Thus both poles are simple, with
\[
 R_1:=\operatorname{Res}_{s=1}P_0(s)=\frac{\kappa_K}{h^2}\sum_\chi\frac{L_K(3,\chi)}{L_K(4,\chi)}, \tag{2.2}
\]
\[
 R_{1/3}:=\operatorname{Res}_{s=1/3}P_0(s)=\frac{\kappa_K}{3h^2}\sum_\chi\frac{L_K(1/3,\chi)}{L_K(4/3,\chi)}. \tag{2.3}
\]
\(R_1>0\): \(P_0(s)=\sum_{n\ge1}a_nn^{-s}\) has \(a_n\ge0\) and abscissa \(1\), so Landau's theorem gives a positive dominant
real residue. \(R_{1/3}\) may have either sign (table in §4).

**(b) Scaled zeros.** A zero \(\rho\) of \(L_K(w,\chi)\) gives a zero of \(L_K(4s,\chi)\) at \(s=\rho/4\), hence a pole
candidate of \(P_0\). By family-384 ERH every nontrivial strip zero has \(\Re\rho=1/2\), so all candidates lie on \(\Re
s=1/8\). If \(\rho\) is simple and no other character has a zero at \(\rho\),
\[
 \operatorname{Res}_{s=\rho/4}P_0(s)=\frac1{4h}\frac{\widehat Q(\chi;\rho/4)}{L_K'(\rho,\chi)}. \tag{2.4}
\]
If several characters share a zero (for imaginary quadratic \(K\), \(\zeta_k=\zeta_{-k}\) implies
\(L_K(s,\chi)=L_K(s,\chi^{-1})\), so pairs always coincide), the residue is the sum of (2.4) over all such characters; zeros
of \(\zeta_K\) (\(\chi=1\)) contribute as well. Non-cancellation of the full sum is tested in §4.

**(c) \(s=1/4\).** \(\zeta_K(4s)\) has a pole at \(s=1/4\), so its reciprocal has a simple zero there; \(\widehat Q(1;1/4)\)
is finite. For \(\chi\ne1\), \(L_K(1,\chi)\ne0\) and \(\widehat Q(\chi;1/4)\) is finite. Thus \(P_0\) is analytic at
\(s=1/4\); if \(h=1\) (the \(D=5\) field) it has a simple zero, while for \(h>1\) the nonzero-character summands are
generically nonzero there.

**(d) \(s=0\) and trivial zeros.** For imaginary quadratic \(K\), nontrivial \(L_K(s,\chi)\) have simple trivial zeros at
\(s=0,-1,-2,\ldots\), while \(L_K(0,1)=\zeta_K(0)\ne0\). In (2.1) the denominator has a simple zero at \(s=0\), and the two
terms \(\psi=1,\psi=\chi\) give a matching simple zero in the numerator; expanding yields \(\widehat P(\chi;0)=\zeta_K(0)/h\)
for every \(\chi\), hence
\[
 P_0(0)=\frac{\zeta_K(0)}{h}=-\frac1{w_K} \qquad(\text{imaginary quadratic}). \tag{2.5}
\]
Further trivial zeros at negative integers give pole candidates at \(s=-m/4\) (not studied here). For real quadratic \(K\),
the gamma factor \(\Gamma(s/2)^2\) says \(\zeta_K\) has a simple zero at \(0\) and nontrivial class \(L\)-functions have
double zeros at \(0,-2,\ldots\); in (2.1) the denominator vanishes to order at most \(2\), while every numerator term
vanishes to order at least \(3\). Hence \(P_0\) is analytic at \(0\), and \(P_0(s)=\frac{3\zeta_K'(0)}{4h}s+O(s^2)\), so
\(P_0(0)=0\).

Thus \(P_0\) continues to \(\Re s>1/8\) whenever the class-group \(L\)-functions do (for \(\chi\ne1\) they are entire by
class field theory/Artin), with only the main poles \(s=1,1/3\) in the open half-plane; scaled-zero poles sit on \(\Re
s=1/8\).

## 3. Smoothed and unweighted rational-scale theorems

Let \(P_0(s)=\sum_{n\ge1}a_n n^{-s}\). The vertical-growth hypothesis is
\[
 \text{(V)}\qquad |P_0(\sigma+it)|\le C_\varepsilon(1+|t|)^{A_\varepsilon},
 \quad \tfrac18+\varepsilon\le\sigma\le2,\quad |t|\ge1,
\]
away from the real poles \(1,1/3\). Under ERH, on \(4s\) of real part \(\ge1/2+4\varepsilon\) there are no zeros; standard
bounds for Hecke \(L\)-functions and their reciprocals, plus convexity, supply (V). (Family 384 locates the zeros; it does
not itself supply vertical bounds.)

**Theorem 1 (smoothed).** Assume ERH and (V). For \(\psi\in C_c^\infty((0,\infty))\), with Mellin transform
\(\widetilde\psi(z)=\int_0^\infty\psi(x)x^{z-1}dx\), and \(S_\psi(X)=\sum_{n\ge1}a_n\psi(n/X)\), every
\(\varepsilon\in(0,1/8)\) satisfies
\[
 S_\psi(X)=R_1X\widetilde\psi(1)+3R_{1/3}X^{1/3}\widetilde\psi(1/3)+O_{\psi,K,\varepsilon}(X^{1/8+\varepsilon}). \tag{3.1}
\]
If the contour is pushed past \(\Re s=1/8\), the scaled-zero residues (2.4) appear explicitly as
\(\sum_\rho\operatorname{Res}_{s=\rho/4}P_0(s)X^{\rho/4}\widetilde\psi(\rho/4)\), interpreted symmetrically. *Proof.* Mellin
inversion for \(c>1\) and shifting to \(\Re s=1/8+\varepsilon\) crosses only \(s=1,1/3\); the remaining vertical integral is
\(O_\psi(X^{1/8+\varepsilon}\int(1+|t|)^{A_\varepsilon}
|\widetilde\psi(1/8+\varepsilon+it)|dt)=O_{\psi,K,\varepsilon}(X^{1/8+\varepsilon})\), since \(\widetilde\psi\) decays
rapidly; horizontal pieces vanish. \(\square\)

**Unweighted.** For \(N(X)=\sum_{n\le X}a_n\), sharp Perron needs the usual truncated-Perron/mean-square hypothesis:
\[
 \text{(L*)}\qquad \text{the truncated Perron vertical remainder for }P_0
 \text{ on }\Re s=\tfrac18+\varepsilon\text{ is }O(X^{1/8+\varepsilon})
\]
(equivalently a suitable mean-square bound for \(P_0(1/8+\varepsilon+it)\)). Under (L*) one obtains
\[
 N(X)=R_1X+3R_{1/3}X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}), \tag{3.2}
\]
with the scaled-zero term of size \(X^{1/8}\) when the contour is moved left of \(\Re s=1/8\). As in round 11, we do not
claim (L*) follows from ERH alone; for these fixed fields \(P_0\) is a finite combination of Hecke \(L\)-functions and
reciprocals, so it is a concrete finite-degree vertical-bound problem.

**Comparisons.** In the function-field case \(P_0(x)=h^{-1}\sum_\chi\widehat Q(\chi;x)/L_A(x^4,\chi)\) is rational, with
scaled poles at \(x=\beta^{-1/4}\) for reciprocal roots \(\beta\) of class \(L\)-polynomials (radius \(q^{-1/8}\)), and error
\(O(H^{m-1}q^{H/8})\) for root multiplicity \(m\); no RH input is needed (Weil). The number-field version has the same
\(1/8\) scale and finite Fourier inversion, but infinite Hecke spectra replace finite Frobenius spectra and require ERH plus
vertical growth. In the Pythagorean \(B_2\) area case \(Z_\Delta=\xi_{B_2}/[(1+2^{-2s})\zeta(4s)]\) has Riemann zeros at
\(\rho/4\) on \(\Re s=1/8\) and main poles at \(1/2,1/3\); here the denominator is the full finite family \(L_K(4s,\chi)\),
and the main poles are \(1,1/3\) (weights \(N(M)^{-3s}N(N)^{-s}\) account for the latter). The new ingredient is the
class-group/Hecke zero family, not a new Perron mechanism.

## 4. Numerical tests of non-cancellation

For each field, PARI builds the class characters and \(L_K(s,\chi)=L(s,\text{character})\) via `lfuncreate([bnr,chi])`. The
script finds the first two zeros of every character with `lfunzeros`, and at each distinct \(\rho=1/2+i\gamma\) evaluates,
for all characters with \(|L_K(\rho,\chi)|<10^{-6}\),
\[
 \widehat Q(\chi;\rho/4)=\frac1h\sum_\psi L_K(3\rho/4,\psi)L_K(\rho/4,\chi\psi^{-1}),\qquad
 \operatorname{Res}_{s=\rho/4}P_0(s)=\frac1h\sum_{\chi:\,L_K(\rho,\chi)=0}\frac{\widehat Q(\chi;\rho/4)}{4L_K'(\rho,\chi)}. \tag{4.1}
\]
This sums over characters sharing a zero, so it genuinely tests cancellation. Main residues from (2.2)–(2.3):
\[
\begin{array}{c|rrrrr}
D & h_K & \kappa_K & R_1 & R_{1/3}\\ \hline
-20 &2& 1.404962946 & +0.717112101 & -0.019278005\\
-23 &3& 1.965202054 & +0.661965607 & +0.002874928\\
-47 &5& 2.291241929 & +0.460814787 & +0.021007910\\
-120&4& 1.147147442 & +0.289389062 & +0.018148013\\
5   &1& 0.430408941 & +0.439696712 & -0.011297321\\
40  &2& 1.150086523 & +0.583410903 & -0.007837046
\end{array}
\]
Excerpt of the 28 tested scaled zeros (\(n_0\) = number of characters with \(L_K(\rho,\chi)=0\)):
\[
\begin{array}{c|r|r|r}
D & \gamma & \min|\widehat Q(\chi;\rho/4)| & |\operatorname{Res}_{s=\rho/4}P_0(s)|\\ \hline
-20&2.35893&3.60\cdot10^{-1}&4.77\cdot10^{-2}\\
-20&6.02095&1.36&1.29\cdot10^{-1}\\
-23&2.87134&6.10\cdot10^{-1}&6.32\cdot10^{-2}\\
-23&5.11568&1.06&5.54\cdot10^{-2}\quad(n_0=2)\\
-47&2.21738&7.93\cdot10^{-1}&3.19\cdot10^{-2}\\
-47&2.98743&6.55\cdot10^{-1}&2.44\cdot10^{-2}\quad(n_0=2)\\
-120&1.03888&4.37\cdot10^{-1}&1.23\cdot10^{-2}\\
-120&4.89997&4.26&2.04\cdot10^{-1}\\
5&6.64845&7.35\cdot10^{-1}&1.10\cdot10^{-1}\\
40&2.48821&4.70\cdot10^{-1}&5.03\cdot10^{-2}
\end{array}
\]
All 28 rows had nonzero \(\widehat Q\) and full residue; the minimum \(|\widehat Q|\) was \(0.36\) and the minimum residue
magnitude \(1.23\cdot10^{-2}\). The \(n_0=2\) rows are the conjugate character pairs (\(D=-23\): \(\chi,\chi^{-1}\);
\(D=-47\): \(\chi_1,\chi_4\) and \(\chi_2,\chi_3\)). Thus no numerical cancellation was seen, including zeros of \(\zeta_K\)
and the class-number-one field \(D=5\).

## 5. Hilbert class field, Artin, and weight-one dihedral forms

Let \(H_K/K\) be a Hilbert class field, with \(\mathrm{Gal}(H_K/K)\cong\mathrm{Cl}(K)\) by Artin reciprocity. A class-group
character \(\chi\) transports to the one-dimensional Artin character \(\rho_\chi=\chi\circ\mathrm{art}^{-1}\) of
\(\mathrm{Gal}(H_K/K)\), and
\[
 L_K(s,\chi)=L(s,\rho_\chi), \tag{5.1}
\]
with \(\rho_\chi\) unramified at all finite primes. Thus \(P_0\) has scaled pole candidates at \(s=\rho/4\) for the
nontrivial zeros of all one-dimensional Artin \(L\)-functions of \(H_K/K\) (including the trivial character, which gives
\(\zeta_K\)); under family-384 ERH these poles lie on \(\Re s=1/8\). For imaginary quadratic \(K\), automorphic induction
gives the weight-one dihedral theta series \(\theta_\chi(z)=\sum_{I\ne0}\chi(I)q^{N(I)}\) with
\(L(\theta_\chi,s)=L_K(s,\chi)=L(s,\rho_\chi)\), a holomorphic newform of level \(|D_K|\) and nebentypus \(\chi_{D_K}\) when
\(\chi\) is non-real; real characters give genus/Eisenstein objects. Thus the scaled zeros are precisely the zeros of
weight-one dihedral newform \(L\)-functions scaled by \(1/4\), with conjugate characters pairing because
\(L_K(s,\chi)=L_K(s,\chi^{-1})\) for imaginary quadratic \(K\). For real quadratic fields the Artin/Hecke dictionary still
applies, but the induced archimedean representation is principal series, so the holomorphic weight-one statement is the
imaginary quadratic CM case. Hilbert class field degrees \(h_K\), absolute degrees \(2h_K\), and discriminants \(D_K^{h_K}\)
for \(D=-20,-23,-47,-120\) were verified in round 17.

## 6. Novelty and literature check

December 2026 searches found the classical ingredients: partial zetas and class-group \(L\)-functions; Hecke/Artin
\(L\)-functions and weight-one dihedral forms (Hecke, Duke–Friedlander–Iwaniec, Deligne–Serre); the \(1/\zeta(ds)\)
primitivity mechanism and scaled zeros of primitive lattice-point zetas (Nowak, Huxley–Nowak, Müller, Zhai; Shintani content
decomposition); and the kernel-checked family-384 ERH for Dedekind/Hecke/Artin \(L\)-functions (`round13/erh-384-check.md`).
No prior reference was found for the exact class-group character formula (0.2) with the full family \(L_K(4s,\chi)\) in the
denominator, nor for the explicit scaled-zero family at \(\rho/4\) and its non-cancellation tests on
\(D=-20,-23,-47,-120,5,40\). The structural point is that primitive ideal-pair counts have gcd ideals with varying classes,
so their Fourier transform is the finite family of class-group Hecke \(L\)-functions, not a single scalar zeta factor; the
analytic mechanism is otherwise the standard Perron/primitivity one.

## 7. Limitations

The identities (0.1)–(0.2) are exact and proved for all number fields, but numerical checks are finite (norm \(\le4096\)) and
use PARI class groups and `lfun` data without independent certification of zeros or class groups. The special-point analysis
at \(0,1/4,1/3,1\) used quadratic gamma factors; negative trivial zeros were not analyzed. Non-cancellation is tested only at
the first two zeros in six small fields, not proved in general; coincident zeros from equal \(L\)-functions were summed, but
accidental coincidences or multiple zeros need separate treatment. The smoothed theorem assumes (V), and the unweighted
theorem is conditional on \((L^*)\). Family 384 supplies zero location on the critical line, not vertical bounds, simplicity,
or non-cancellation. The Hilbert class field/weight-one form dictionary is the standard classical identification, reusing
round-17 data. All statements are number-theoretic; no algorithmic or cryptographic breakthrough is claimed.
