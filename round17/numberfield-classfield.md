# Number-field class-group inverse: ideal-pair convolution, Artin transport, and Hilbert class fields

**Round 17 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round17_nf.py`; output: `../experiments/output_round17_nf.txt`. All files under `~/newmath`; `~/lean` was read-only and untouched. Related: `round16/classgroup-inverse.md`, `round15/function-field-2.md`, `round14/function-field-general.md`, `round13/pell-classgroup.md`, `results/eisenstein-and-class-number-bridges.md`, `round9/SUMMARY.md`.

## 0. Verdict

There is a clean, fully proved number-field analogue of the round-16 convolution and character inversion **at the level of integral ideals**:

\[
 Q_k(s):=\sum_{\substack{M,N\subseteq\mathcal O_K\\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}
 =\zeta_k(3s)\zeta_k(s),\qquad
 Q_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)\,P_{k-l}(s), \tag{0.1}
\]

where \(P_k(s)\) counts coprime integral-ideal pairs in class \(k\) with the same weight \(N(M)^{-3s}N(N)^{-s}\). Fourier inversion gives \(\widehat Q(\chi;s)=L_K(4s,\chi)\widehat P(\chi;s)\) and therefore

\[
 L_K(s,\chi)=\frac{\widehat Q(\chi;s/4)}{\widehat P(\chi;s/4)}. \tag{0.2}
\]

This is exact for every number field, real or imaginary, independent of units, and requires no archimedean factors. It is verified coefficient-by-coefficient through norm \(4096=8^4\) for \(D=-20,-23,-47,-120,5,40\), recovering the first eight coefficients of every class-group \(L\)-function with errors \(\le 7\times10^{-14}\).

The **element-level/Pythagorean** version is obstructed: number fields have no degree-at-infinity valuation, so \(N(m^2-n^2)\neq N(m)^2\); the height \(N(mn(m^2-n^2))\) depends on unit representatives, and nonprincipal gcd ideals are unavoidable when \(h_K>1\). For imaginary quadratic fields finite \(w_K\in\{2,4,6\}\) makes the principal-ideal lift exact, but literal Pythagorean heights still do not factor. Real quadratic fields have infinite units; the clean replacement is the ideal-class/ray-class invariant. Class-group characters recovered by (0.2) are precisely Artin-transported characters of the Hilbert class field (`Catalog.NumberTheory.HilbertClassFieldLanglands`), and for imaginary quadratic \(K\) their \(L\)-functions are weight-one theta/dihedral newform \(L\)-functions. Explicit Hilbert class fields for \(D=-20,-23,-47,-120\) have relative degree \(h_K\), absolute degree \(2h_K\), and discriminant \(D_K^{h_K}\).

## 1. Number-field ideal-pair convolution and inversion (proved)

Let \(K\) be a number field, \(\mathrm{Cl}(K)\) its ideal class group, \(h=h_K\), and for \(k\in\mathrm{Cl}(K)\) put

\[
 \zeta_k(s):=\sum_{\substack{I\subseteq\mathcal O_K,\ I\ne0\\ [I]=k}}N(I)^{-s},
 \qquad
 L_K(s,\chi):=\sum_{I\ne0}\chi(I)N(I)^{-s}
 =\sum_{k\in\mathrm{Cl}(K)}\chi(k)\zeta_k(s). \tag{1.1}
\]

Class-group characters are trivial on principal ideals, so \(L_K(s,\chi)\) is the unramified class-group \(L\)-function (\(\chi=1\) gives \(\zeta_K\)). Define

\[
 Q_k(s):=\sum_{\substack{M,N\ \mathrm{integral}\\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}=\zeta_k(3s)\zeta_k(s),\qquad
 P_k(s):=\sum_{\substack{M,N\ \mathrm{integral}\\ (M,N)=1,\ [M]=[N]=k}}N(M)^{-3s}N(N)^{-s}. \tag{1.2}
\]

**Theorem 1 (ideal-pair convolution).** For every number field \(K\),

\[
 Q_k(s)=\sum_{l\in\mathrm{Cl}(K)}\zeta_l(4s)\,P_{k-l}(s),
 \qquad
 \widehat Q(\chi;s)=L_K(4s,\chi)\,\widehat P(\chi;s), \tag{1.3}
\]

where \(\widehat Q(\chi;s)=\sum_k\chi(k)Q_k(s)\) and similarly for \(P\). Consequently (0.2) recovers \(L_K(s,\chi)\) as a Dirichlet series on \(\Re s>1\) from class-indexed data.

*Proof.* Let \(G=(M,N)\) be the gcd ideal of integral ideals \(M,N\) in class \(k\), set \(l=[G]\), \(M'=MG^{-1}\), \(N'=NG^{-1}\). Then \((M',N')=1\), \([M']=[N']=k-l\), and norm multiplicativity gives \(N(M)^{-3s}N(N)^{-s}=N(G)^{-4s}N(M')^{-3s}N(N')^{-s}\). Summing over \(G\) in class \(l\) gives \(\zeta_l(4s)\); summing over the coprime residual pair gives \(P_{k-l}(s)\). Uniqueness of gcd gives the equality. Fourier transform turns convolution into multiplication and \(\sum_l\chi(l)\zeta_l(4s)\) into \(L_K(4s,\chi)\); \(P_k(1)=\delta_{k0}\) hence \(\widehat P(\chi;1)=1\) makes the quotient invertible. \(\square\)

**Remarks on the round-16 dictionary.** The variable \(x=q^{-s}\), the degree valuation \(\deg\), and \(\mathrm{Pic}^0(C)(\mathbb F_q)\) are replaced by the norm variable \(N(\cdot)^{-s}\) and the ideal class group. The exponent \(4\) in \(\zeta_l(4s)\) is the scaling degree (common ideal \(G\) multiplies \(N(M)^3N(N)\) by \(N(G)^4\)); the factor \(3\) comes from the asymmetry \(3u+v\). No ordering \(N(M)>N(N)\) is needed; if imposed, common scaling preserves it and (1.3) remains true with ordered \(P_k\). Archimedean places do not enter (1.1)–(1.3); Gamma factors, the different, \(w_K\) and the regulator appear only in completed functional equations and class-number residues (Sections 2–4). For a ray-class modulus \(\mathfrak m\), replace \(\mathrm{Cl}(K)\) by \(\mathrm{Cl}_{\mathfrak m}(K)\) and \(L_K\) by the ray-class \(L\)-function; the same proof applies with local congruence restrictions.

## 2. Imaginary quadratic fields, \(P_K\), and the element obstruction

Take \(K\) imaginary quadratic with finite unit group of order \(w_K\), class number \(h\). The primitive element zeta (rounds 2/3/4/13) is

\[
 P_K(s):=\sum_{\substack{z\in\mathcal O_K\setminus\{0\}\\ \mathrm{rational\ primitive}}}N(z)^{-s}
 =\frac{w_K}{h\,\zeta(2s)}\sum_{\chi\in\mathrm{Cl}(K)^\vee}L_K(s,\chi), \tag{2.1}
\]

where "primitive" means not divisible by any rational integer \(>1\). The local factor of \(L_K(s,\chi)/\zeta(2s)\) is exactly the primitive local factor at every rational prime (split: \(1+\sum_{a\ge1}(\chi(\mathfrak p)^a+\chi(\bar{\mathfrak p})^a)p^{-as}\); inert: \(1\); ramified: \(1+\chi(\mathfrak p)p^{-s}\)). This is exact because every principal ideal has exactly \(w_K\) generators, all of the same norm; modulo units the factor \(w_K\) is removed.

For pairs of principal ideals, the element-level norm-height series modulo independent unit scalings is the class-0 ideal series

\[
 Q_0^{\rm elem}(s)=\zeta_0(3s)\zeta_0(s),
 \qquad
 \zeta_0(s)=\frac1h\sum_{\chi}L_K(s,\chi). \tag{2.2}
\]

Since \(\zeta_0\) is only the principal class, the untwisted element observable \(Q_0^{\rm elem}\) does **not** determine individual \(L_K(s,\chi)\) when \(h>1\). The full character formula analogue of round-16 (0.1) uses the auxiliary class-indexed data:

\[
 P_0(s)=\frac1h\sum_{\chi\in\widehat{\mathrm{Cl}(K)}}
 \frac{\widehat Q(\chi;s)}{L_K(4s,\chi)},
 \qquad
 \widehat Q(\chi;s)=\sum_k\chi(k)\zeta_k(3s)\zeta_k(s)
 =\frac1h\sum_{\psi\in\widehat{\mathrm{Cl}(K)}}L_K(3s,\psi)L_K(s,\chi\psi^{-1}). \tag{2.3}
\]

This is exact for ideal pairs (and for principal-element pairs modulo units after projecting to class \(0\)); inversion (0.2) needs class-indexed \(Q_k,P_k\) (or twisted data), not just \(Q_0^{\rm elem}\). For \(h=1\), (2.3) reduces to \(P_0(s)=\zeta_K(3s)\zeta_K(s)/\zeta_K(4s)\).

**Two genuine obstructions for literal Pythagorean area.** In function fields \(H(m,n)=\deg(mn(m^2-n^2))=3a+b\) is exact because \(\deg m=a>b=\deg n\) forces \(\deg(m^2-n^2)=2a\): there is a degree valuation at \(\infty\). Number fields have no such valuation, and \(N(m^2-n^2)\) is neither \(N(m)^2\) nor a function of \(N(m),N(n)\); archimedean cancellation \(m\approx\pm n\) can make it small. Worse, even \(N(mn(m^2-n^2))\) depends on the unit representative of \((m)\). For \(K=\mathbb Q(i)\), \(m=2+i\), \(n=1\): \(N(mn(m^2-n^2))=5\cdot1\cdot20=100\); multiplying \(m\) by the unit \(i\) gives \(m'=-1+2i\) with \(N(m'n(m'^2-n^2))=5\cdot1\cdot32=160\), although \((m)=(m')\). Thus actual Pythagorean height is not an ideal invariant even when \(w_K\) is finite. Nonprincipal gcd ideals add a second obstruction: when \(h>1\), the residual ideals \(M,N\) after removing \((m)+(n)\) need not be principal and cannot be represented by element pairs. Therefore a clean theorem exists for the ideal-pair invariant (Theorem 1), and for principal element counts after replacing Pythagorean height by the norm-height \(N(m)^3N(n)\) (2.2)–(2.3); it does **not** exist for the literal number-field Pythagorean area height without extra fundamental-domain data.

## 3. Hilbert class fields, Artin transport, and weight-one/dihedral newforms

The catalog formalization gives the exact transport language:

- `Catalog.Pythagorean.HilbertClassField.IsHilbertClassField K H` bundles a finite Galois extension \(H/K\), unramifiedness at every finite prime, and an Artin reciprocity isomorphism `artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`. It proves `finrank_eq_classNumber : Module.finrank K H = classNumber K`, `mul_comm` (Galois group abelian), and `bijective_algebraMap_iff : Function.Bijective (algebraMap K H) ↔ classNumber K = 1`. `Catalog.Novelty.HilbertClassFieldReciprocity.finrank_eq_classNumber` and `finrank_one_of_classNumber_one` give the same degree identity directly from the reciprocity isomorphism; `Catalog.Algebra.IdealClassGroupBridge.classNumber_one_iff_pid` connects class number one to principality.
- `Catalog.NumberTheory.HilbertClassFieldLanglands` defines `IdealClassCharacter K := ClassGroup (RingOfIntegers K) →* ℂˣ`, `HilbertGaloisCharacter K H := (H ≃ₐ[K] H) →* ℂˣ`, `classToGalois e χ := χ.comp e.toMonoidHom`, `galoisToClass e ρ := ρ.comp e.symm.toMonoidHom`, inverse laws `classToGalois_galoisToClass`/`galoisToClass_classToGalois`, and the `unramifiedGL1Correspondence` mul-equivalence between ideal-class characters and one-dimensional complex Galois characters of \(H/K\). `Catalog.NumberTheory.HilbertClassFieldDescent` adds `character_descent`, `galoisEquivQuotient`, and `classFieldGL1Correspondence` for class fields of subgroups \(S\le\mathrm{Cl}(K)\).

**Precise dictionary.** Fix a Hilbert class field datum \((K,H,e)\). For \(\chi\in\widehat{\mathrm{Cl}(K)}\), let \(\rho_\chi:=\mathrm{classToGalois}(e,\chi)\), so \(\rho_\chi(\sigma)=\chi(e(\sigma))\). Then

\[
 L_K(s,\chi)=\sum_{I\ne0}\chi(I)N(I)^{-s}=L(s,\rho_\chi) \tag{3.1}
\]

is the Artin \(L\)-function of the one-dimensional character \(\rho_\chi\) of \(\mathrm{Gal}(H/K)\) (conductor \(1\) on the \(K\)-side, unramified at all finite primes, trivial infinity type). Equation (0.2) recovers \(L_K(s,\chi)\) from class-indexed pair counts; Fourier inversion over the finite group \(\mathrm{Cl}(K)\) recovers the values \(\chi(k)\), hence \(\rho_\chi\) via `classToGalois`, and hence the Artin character on \(\mathrm{Gal}(H/K)\). Conversely, knowing \(\rho_\chi\) and the Artin map evaluates \(\chi(e(\sigma))\) at Frobenius classes and determines the partial zeta twist \(\sum_k\chi(k)\zeta_k=L_K(s,\chi)\).

For imaginary quadratic \(K\), automorphic induction gives the weight-one theta/dihedral dictionary. For \(\chi\in\widehat{\mathrm{Cl}(K)}\) put

\[
 \theta_\chi(z):=\sum_{I\subseteq\mathcal O_K,\ I\ne0}\chi(I)\,q^{N(I)},\qquad q=e^{2\pi iz}. \tag{3.2}
\]

If \(\chi\) is non-real (order \(>2\)), \(\theta_\chi\) is a weight-one primitive cusp form of level \(|D_K|\) and nebentypus \(\chi_{D_K}\), with \(L(\theta_\chi,s)=L_K(s,\chi)\); this is the classical dihedral CM newform construction (Hecke; Duke–Friedlander–Iwaniec; Deligne–Serre). If \(\chi\) is real (quadratic/genus), \(L_K(s,\chi)\) factors into genus Dirichlet \(L\)-functions and \(\theta_\chi\) is an Eisenstein/theta weight-one object. Since conjugation sends a class \(k\) to \(-k\) and \(\zeta_k(n)=\zeta_{-k}(n)\) for imaginary quadratic \(K\), one has \(L_K(s,\chi)=L_K(s,\bar\chi)\) and \(\theta_\chi=\theta_{\bar\chi}\); characters pair as \(\{\chi,\bar\chi\}\), giving \((h-1)/2\) independent cusp forms, and Galois-conjugate pairs form one rational newform orbit. For \(D=-47\), \(\mathrm{Cl}=C_5\): the pairs \(\{\chi_1,\chi_4\}\), \(\{\chi_2,\chi_3\}\) give two conjugate \(L\)-functions with coefficients in \(\mathbb Q(\sqrt5)\), forming the LMFDB newform orbit `47.1.b.a` (round 13: traces match for \(n\le2000\), 0 mismatches). For \(D=-23\), \(\mathrm{Cl}=C_3\), the single pair gives a level-23 rational weight-one dihedral form; for \(D=-20\) (\(C_2\)) and \(D=-120\) (\(C_2\times C_2\)) all characters are quadratic/genus.

**Numerical test (script output).** For each discriminant, all ideals of norm \(\le4096\) were enumerated from prime-ideal factorizations (PARI class groups), \(P_k\) was computed directly from coprime ideal pairs, and \(Q_k\) from \(\zeta_k(3s)\zeta_k(s)\). The exact convolution (1.3) held for every \(n\le4096\) for \(D=-20,-23,-47,-120,5,40\), and \(\widehat Q/\widehat P\) division recovered \(L_K(s,\chi)\) at fourth powers \(m^4\le4096\) (\(m\le8\)) with max error \(<7\times10^{-14}\) for every character. For \(D=-47\), the recovered first coefficients of \(L_K(s,\chi_1)\) are \(1,\,0.618034,\,-1.618034,\,-0.618034,\,0,\,-1,\,0.618034,\,-1\), exactly the round-13 coefficients. Explicit PARI Hilbert class fields gave:

\[
\begin{array}{c|c|c|c|c}
D&h&\deg(H/K)&\deg(H/\mathbb Q)&\mathrm{disc}(H)\\ \hline
-20&2&2&4&400=(-20)^2\\
-23&3&3&6&-12167=(-23)^3\\
-47&5&5&10&-229345007=(-47)^5\\
-120&4&4&8&207360000=(-120)^4
\end{array} \tag{3.3}
\]

All have absolute discriminant \(D_K^{h_K}\), as required for a finite-unramified extension; for \(D=-20,-23\), PARI also confirms full Galois group orders \(4,6\). The real quadratic test fields \(D=5,40\) obey the same ideal-pair theorem, showing unit rank does not affect Theorem 1.

**Dictionary/conjecture summary.** Class-indexed pair data \((Q_k,P_k)\) (equivalently \(\widehat Q(\chi),\widehat P(\chi)\)) determine all \(L_K(s,\chi)\), hence all Artin characters \(\rho_\chi\) on \(H_K\), hence all weight-one theta/dihedral newform \(L\)-functions \(L(\theta_\chi,s)\) and their Fourier coefficients. Untwisted data \(Q_0^{\rm elem}\) alone only gives the character-average, as in round 16; the number-field analogue of round-16 Conjecture C is that generically the untwisted principal/pair series determines the multiset \(\{L_K(s,\chi)\}\), but not the labeling of characters or the group law. Here finite \(\mathrm{Cl}(K)\) and \(\theta_\chi=\theta_{\bar\chi}\) create unavoidable multiplicity-two identifications.

## 4. Real quadratic fields, units, regulator, and the modified invariant

For real quadratic \(K=\mathbb Q(\sqrt D)\), the unit group is infinite: \(\mathcal O_K^\times=\{\pm\varepsilon^n:n\in\mathbb Z\}\) (rank \(1\)). The element sum diverges, so one uses the **primitive principal-ideal** zeta (round 13):

\[
 P_K^{\rm prin}(s)=\sum_{\substack{I\ \mathrm{primitive\ principal}}}N(I)^{-s}
 =\frac{1}{h_K\zeta(2s)}\sum_{\chi\in\mathrm{Cl}(K)^\vee}L_K(s,\chi),
 \qquad
 \operatorname{Res}_{s=1}P_K^{\rm prin}(s)=\frac{12R_K}{\pi^2\sqrt D}, \tag{4.1}
\]

where \(R_K=\log\varepsilon\). The element version chooses one generator per principal ideal in the fundamental cone \(\sigma_1>0\), \(1\le|\sigma_1/\sigma_2|<\varepsilon^2\). The absence of \(w_K\) in (4.1) is the unit-domain normalization: the cone removes \(\pm\) and all units; the regulator \(R_K\) encodes the infinite unit lattice. Archimedean factors are explicit: the analytic class number formula \(\operatorname{Res}_{s=1}\zeta_K=2^{r_1}(2\pi)^{r_2}hR/(w\sqrt D)\) with \((r_1,r_2,w)=(2,0,2)\) gives \(2hR/\sqrt D\); dividing by \(\zeta(2)=\pi^2/6\) gives \(12R/(\pi^2\sqrt D)\). For imaginary quadratic, \((r_1,r_2,w)=(0,2,w)\) gives \(2\pi h/(w\sqrt D)\), and dividing by \(\zeta(2)\) gives \(12/(\pi\sqrt D)\) after the \(w/h\) factor—the archimedean \(2\pi/w\) cancels \(w\).

**Why function-field inversion is clean, and the number-field replacement.** In function fields: (i) \(\mathrm{Pic}^0(C)(\mathbb F_q)\) is finite and \(A^\times=\mathbb F_q^\times\) is finite; (ii) one rational point \(\infty\) supplies a global additive degree \(\deg:A\to\mathbb Z_{\ge0}\), with exact non-cancellation \(\deg(m^2-n^2)=2\deg m\) when \(\deg m>\deg n\); (iii) partial zetas are rational functions of \(x=q^{-s}\) with finite Frobenius spectrum, and common scaling shifts height by \(4c\). Number fields have no point at infinity/degree; units are infinite in rank \(r_1+r_2-1\) (except imaginary quadratic); norms are multiplicative only on ideals; partial zetas require Gamma factors, fundamental domains and regulators, and are not rational functions with finite spectra. The obstruction is therefore not the class group itself—Theorem 1 handles it exactly—but the **unit quotient and archimedean height normalization**.

**Modified invariant avoiding the obstruction.** Use the ideal-class zeta vector / ideal-class pair invariant

\[
 \mathcal Z_K(s):=\bigl(\zeta_k(s)\bigr)_{k\in\mathrm{Cl}(K)}
 \quad\text{or}\quad
 \bigl(Q_k(s),P_k(s)\bigr)_{k\in\mathrm{Cl}(K)}, \tag{4.2}
\]

defined solely from integral ideals and norms, so it works uniformly for real and imaginary quadratic (and general number) fields and is unaffected by infinite units. Theorem 1 recovers \((L_K(s,\chi))_\chi\); for real quadratic \(K\) the Fourier projection to principal class plus division by \(\zeta(2s)\) recovers \(P_K^{\rm prin}(s)\) without choosing a fundamental domain. For congruence conditions use the **ray-class invariant** with modulus \(\mathfrak m\) (including the real infinite place in \(\mathfrak m_\infty\) for narrow class fields): replace \(\mathrm{Cl}(K)\) by the finite ray class group \(\mathrm{Cl}_{\mathfrak m}(K)\), \(\zeta_k\) by partial ray zeta functions, and (1.3) by

\[
 Q_k^{\mathfrak m}(s)=\sum_{l\in\mathrm{Cl}_{\mathfrak m}(K)} \zeta_l^{\mathfrak m}(4s)P_{k-l}^{\mathfrak m}(s), \tag{4.3}
\]

with local congruence exclusions at primes dividing \(\mathfrak m\). The finite ray class group absorbs unit/sign ambiguities; its characters are Hecke/Grössencharacters with finite-order finite part, and (4.3) recovers their \(L\)-functions. This is the natural number-field home for the inverse theorem and avoids the regulator obstruction.

## 5. Complexity, crypto, and formalization implications (honest)

**What an algorithm computing \(Q_k\) could do.** Given \(K\), its class group and the class of every prime ideal, one can truncate ideals of norm \(\le N\) by sieving prime ideals/Euler factors and compute \(Q_k(s)=\zeta_k(3s)\zeta_k(s)\) and \(P_k(s)\) (by coprime-pair enumeration or Möbius/gcd inversion) in time polynomial in \(N\) (plus class-group input). Fourier transforming and dividing Dirichlet series recovers \(L_K(s,\chi)\) coefficients at \(n=m^4\) up to \(m\le N^{1/4}\); via Euler-product/log-derivative manipulation one recovers Frobenius eigenvalues/character values at small prime ideals. Thus truncated primitive-pair counts are a faithful, class-twisted encoding of class-group \(L\)-data. It does **not** provide a faster class-group algorithm: computing the class group of a large discriminant via PARI/standard methods is subexponential in \(\sqrt{|D|}\), and the twisted counts require the class group and ideal-class labels as input; the untwisted principal/actual element series only mixes characters. The residue \(12/(\pi\sqrt{|D|})\) (imaginary) or \(12R/(\pi^2\sqrt D)\) (real) is independent of \(h\), so no class-number leak occurs there; class-number information sits in finite parts and nontrivial character twists.

**No real-key attack.** All statements are exact identity/oracle relations, not factoring, discrete-log, or key-recovery algorithms. There is no polynomial-in-\(\log N\) route to class groups or factorisation here, no attack on real cryptosystems, and the discussion is theoretical/defensive. As in round 13, a fast computation of relative class numbers or weight-one newform counts would be the interesting barrier, not these identities.

**Lean formalization targets (only under `~/newmath/lean/`).** Existing catalog files can be cited read-only; a standalone target project in `~/newmath/lean/catalog-additions` (or a new `~/newmath/lean/round17-classgroup/`) could formalize the finite algebraic core without analysis:
1. `NumberTheory/ClassGroupPairConvolution.lean`: for a finite abelian group \(G\) (e.g. `ClassGroup (RingOfIntegers K)`), class-indexed Dirichlet coefficients \(z_k:\mathbb N\to\mathbb C\), define \(Q_k(n)=\sum_{d^3e=n}z_k(d)z_k(e)\), coprime convolution \(P_k\), prove Theorem 1 coefficient identity \(Q_k(n)=\sum_l\sum_{d^4e=n}z_l(d)P_{k-l}(e)\) and character Fourier inversion \(\widehat Q_\chi=L_\chi(4s)\widehat P_\chi\), plus recovery of \((L_\chi(m))\) at fourth powers. This uses only finite-group characters/orthogonality (cf. `Catalog.NumberTheory.FourierGroupAlgebra`, `Catalog.Probability.FourierGroupAlgebra` as read-only style references) and truncated formal Dirichlet series.
2. `NumberTheory/ClassGroupArtinTransport.lean`: restate/import `IsHilbertClassField`, `HilbertClassFieldLanglands.classToGalois`, `unramifiedGL1Correspondence`, and `HilbertClassFieldDescent.character_descent`; prove the finite-group theorem that Fourier inversion of partial-zeta data yields the transported Galois character \(\chi=\rho_\chi\circ e\), and that \(\rho_\chi\) factors through a class field of a subgroup \(S\) exactly when \(\chi|_S=1\).
3. `NumberTheory/IdealPairInvariant.lean`: state (4.2)–(4.3) for `Ideal (RingOfIntegers K)` using `Ideal.absNorm` multiplicativity and `ClassGroup`; prove the ideal-level convolution for arbitrary number fields (no units/regulator needed). Reuse `Catalog.Algebra.IdealClassGroupBridge.classNumber_one_iff_pid` for the \(h=1\) collapse.
4. `Applications/WeightOneTheta.lean` (longer term): formalize the formal theta-series coefficient identity \(\theta_\chi(q)=\sum_I\chi(I)q^{N(I)}\) and the Euler product \(L(\theta_\chi,s)=L_K(s,\chi)\) for imaginary quadratic \(K\), plus the \(D=-47\) / `47.1.b.a` coefficient trace if concrete quadratic fields/class characters are added. This needs concrete \(\mathcal O_K\)/class-group character infrastructure not yet in gln, and the analytic class number formula is still absent from Mathlib/gln, so the residue/regulator identities of Sections 2–4 remain outside the formalization target for now.

## 6. Novelty and literature check

Searches in Dec 2026 for number-field class-group partial-zeta convolution, primitive pair inversion, and class-group-character weight-one theta series returned classical ingredients: partial zeta functions and class-group \(L\)-functions \(L(s,\chi)=\sum_{[A]}\chi(A)\zeta_A(s)\) (standard, e.g. Kedlaya's CFT notes and *Non-vanishing of class group L-functions for number fields with a small regulator*); the weight-one theta series \(\theta_\psi(z)=\sum \psi(I)q^{N(I)}\) as a primitive cusp form/newform with dihedral Artin representation (Duke–Friedlander–Iwaniec, *Class group L-functions*; weight-one notes of Buzzard/Lauder and Deligne–Serre); and Hilbert class field/Artin reciprocity as the catalog formalizes it. No prior reference was found for the exact ideal-pair convolution (1.3) and inverse formula (0.2) packaging, for its explicit coefficient verification on \(D=-20,-23,-47,-120\), or for the dictionary connecting the round-16 Pythagorean pair inverse to class-group characters and Hilbert class field Artin transport. The contribution is an elementary structural bridge/packaging, not a new analytic method; the negative findings (unit dependence of Pythagorean height, no degree-at-infinity valuation, infinite-unit obstruction, and the ideal-class/ray-class replacement) are the substantive new clarifications.

## 7. Limitations

The ideal-pair theorem is exact and proved, but the numerical checks are finite truncations (norm \(\le4096\), eight \(L\)-coefficients) and use PARI class groups without independent certification of all class groups (small discriminants, standard PARI `bnfinit`). The element-level statements for imaginary quadratic fields assume the round-2/3/4/13 \(P_K\) character formula and use rational-integer primitivity; the literal Pythagorean area height is not covered by Theorem 1 and we did not enumerate element Pythagorean pairs with unit orbits. The weight-one newform dictionary is classical and only tested for \(D=-47\) against `47.1.b.a` via round 13's trace check; no new LMFDB queries were needed this round. Real quadratic residues/regulators are quoted from round 13, not recomputed here. The proposed formalization targets are specifications only; no Lean files were edited or built this round, and `~/lean` was never modified.
