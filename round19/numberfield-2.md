# Number-field rational-scale theorem: vertical growth, more residues, exact constants, Artin blueprint

**Round 19 note.** Date: 2026-12-30. Script: `../experiments/pythagorean_zeta_round19_nf.py`;
output: `../experiments/output_round19_nf.txt` (~3.6 s); blueprint: `../lean/round19-blueprint.md`.
All writes are under `~/newmath`; `~/lean` was read-only and untouched. **Read first:**
`round18/numberfield-scale.md`, `round18/wildcard-links.md`, `round17/numberfield-classfield.md`,
`round17/classgroup-general.md`, `round11/close-the-gap.md`, `round15/growth-3.md`,
`round13/erh-384-check.md`.

## 0. Verdict

1. **[Vertical growth]** For \(K\) of degree \(n=[K:\mathbb Q]\),
   \(P_0(s)=h^{-2}\sum_{\chi,\psi}L_K(3s,\psi)L_K(s,\chi\psi^{-1})/L_K(4s,\chi)\). Under
   family-384 ERH plus the standard GRH\(\Rightarrow\)Lindelöf implication for this finite family,
   \[
   |P_0(\sigma+it)|\ll_{\varepsilon,K}(1+|t|)^{p(\sigma)+\varepsilon},\qquad
   p(\sigma)=n\bigl(\max(0,\tfrac12-\sigma)+\max(0,\tfrac12-3\sigma)\bigr), \tag{0.1}
   \]
   away from \(t=0\) and the real poles. For quadratic \(K\): \(p=2-8\sigma\) on \([1/8,1/6]\),
   \(p=1-2\sigma\) on \([1/6,1/2]\), \(p=0\) on \([1/2,\infty)\). Under convexity alone,
   \(p_{\rm conv}(\sigma)=2\max(0,(1-\sigma)/2,(1-3\sigma)/2)\). With the Round-15 Perron
   exponent \(E(\sigma,p)=(\sigma+p)/(1+p)\), ERH+Lindelöf gives \(E(1/8)=9/16\) and best
   optimized exponent **\(1/2\)** (attained on \([1/6,1/2]\)); convexity alone gives \(E(1/8)=13/20\)
   and best **\(3/5\)** at \(\sigma=1/3\).
2. **[New unweighted theorem at \(1/2\)]** Under family-384 ERH + GRH\(\Rightarrow\)Lindelöf,
   truncated Perron on \(\Re s=1/2\) proves
   \[
   N(X)=\sum_{n\le X}a_n=R_1X+3R_{1/3}X^{1/3}+O_\varepsilon(X^{1/2+\varepsilon}). \tag{0.2}
   \]
   The smoothed \(X^{1/8+\varepsilon}\) theorem remains valid and needs only polynomial bounds.
   **Obstruction to \(X^{1/8+\varepsilon}\):** on \(\sigma=1/8+\delta\) the GRH bound is
   \(t^{n(1/2-4\delta)}\to t^{n/2}=t^1\) (quadratic) as \(\delta\downarrow0\); this is genuine
   functional-equation gamma growth, not a convexity loss. The reciprocal \(1/L_K(4s,\chi)\) on
   \(\Re(4s)=1/2+4\delta\) contributes only \(t^\varepsilon\). Pointwise-derived mean square is
   \(T^{1+2p}\to T^{1+n}=T^3\); mean-square Perron also optimizes at \(1/2\). Thus (L*) and the
   mean-square substitute near \(1/8\) are not consequences of ERH and are generically
   contradicted by the gamma-factor size unless the \(h^2\) summands cancel systematically.
3. **[Numerics]** Extended to 12 fields: imaginary \(D=-15,-20,-23,-31,-39,-47,-71,-120\), real
   \(D=5,8,12,40\). Main residues, pole limits, special values, exact genus \(L(1,\chi)\), and
   **81 distinct** first-three scaled zeros \(\rho/4\) were computed. All 81 full residues are
   nonzero: \(\min|\widehat Q|=0.35969\) (\(D=-20\)), \(\min|\operatorname{Res}|=9.929\cdot10^{-3}\)
   (\(D=-47\)). No cancellation, including conjugate coincidences \(n_0=2\) and \(h=1\) fields.
4. **[Exact constants]** \(R_1=\kappa_K h^{-2}\sum_\chi L_K(3,\chi)/L_K(4,\chi)\),
   \(R_{1/3}=\kappa_K(3h^2)^{-1}\sum_\chi L_K(1/3,\chi)/L_K(4/3,\chi)\), with
   \(\kappa_K=2^{r_1}(2\pi)^{r_2}h_KR_K/(w_K\sqrt{|D_K|})\). Trivial/nontrivial sums never
   cancel in \(R_1\) (\(S_1>h\)); \(R_{1/3}\) can change sign but is never zero. Exact genus
   \(L_K(1,\chi)\) values match PARI `lfun` to 0.00 at 50 digits for \(D=-15,-20,-39,-120,40\).
   Verified \(P_0(0)=-1/w=-1/2\) (imaginary), \(P_0(0)=0\) and \(P_0'(0)=3\zeta_K'(0)/(4h)\)
   (real), \(P_0(1/4)=0\) iff \(h=1\) in the tested fields, and all pole-limit checks.
5. **[Formalization]** `~/newmath/lean/round19-blueprint.md` proposes a finite-group
   `ArtinTransport` interface between class-group characters and `HilbertClassFieldLanglands`
   Galois characters, linked to the Round-17/18 recovered formal \(L\)-series, plus an explicit
   analytic interface for Hecke/Artin \(L\)-functions and ERH; no Lean files were edited.

## 1. Vertical growth, GRH/Lindelöf, and Perron exponents

For a finite-order class-group character \(\eta\), the completed Hecke \(L\)-function has degree
\(n\). Under GRH, the standard Littlewood/Borel–Carathéodory argument gives Lindelöf
\[
|L_K(w,\eta)|\ll_{\varepsilon,K}(1+|t|)^\varepsilon\quad(\Re w\ge\tfrac12), \tag{1.1}
\]
and the functional equation gives, for \(0<\Re w<1/2\),
\[
|L_K(w,\eta)|\ll_{\varepsilon,K}(1+|t|)^{n(1/2-\Re w)+\varepsilon}. \tag{1.2}
\]
(Convexity instead gives \(n(1-\Re w)/2\) on \(0\le\Re w\le1\).) On \(\sigma=1/8+\delta\),
\(0<\delta<1/24\), (1.2) yields \(|L_K(s,\chi\psi^{-1})|\ll t^{n(3/8-\delta)+\varepsilon}\),
\(|L_K(3s,\psi)|\ll t^{n(1/8-3\delta)+\varepsilon}\); ERH plus
\(\Re(4s)=1/2+4\delta>1/2\) gives \(|1/L_K(4s,\chi)|\ll t^\varepsilon\). Their product proves
(0.1) with at most \(h^2\) summands. At \(\sigma=1/8\) (\(n=2\)) exponents are \(3/4+1/4=1\);
under convexity \(7/8+5/8=3/2\). At \(\sigma=1/2\), \(L_K(s)\) is \(t^\varepsilon\) by (1.1),
\(L_K(3s)\) is absolutely convergent at \(\Re=3/2\), and \(L_K(4s)\) is absolutely convergent
at \(\Re=2\); hence \(P_0(1/2+it)\ll t^\varepsilon\).

For quadratic \(K\), inserting \(p(\sigma)\) into \(E(\sigma,p)=(\sigma+p)/(1+p)\) gives
\[
E(\sigma)=\begin{cases}\dfrac{2-7\sigma}{3-8\sigma},&\frac18\le\sigma\le\frac16,\\
\dfrac12,&\frac16\le\sigma\le\frac12,\\ \sigma,&\sigma\ge\frac12,\end{cases}
\qquad
E_{\rm conv}(\sigma)=\begin{cases}\dfrac{2-3\sigma}{3-4\sigma},&\frac18\le\sigma\le\frac13,\\
\dfrac1{2-\sigma},&\frac13\le\sigma\le1.\end{cases} \tag{1.3}
\]
Thus \(E\) has minimum \(1/2\) under ERH+Lindelöf, versus \(3/5\) under convexity. Truncated
Perron with starting \(c=1+\delta\), truncation \(T=X^{1/2}\), and target line \(\sigma_0=1/2\)
has near error \(O(X^{1/2+\varepsilon})\), vertical \(O(X^{1/2}T^\varepsilon)\), horizontal
\(O(X^{1+\delta}T^{\varepsilon-1})\), proving (0.2). No (L*) is used.

**Mean-square route.** If \(\int_T^{2T}|P_0(\sigma_0+it)|^2dt\ll T^{1+\eta}\), dyadic
Cauchy–Schwarz gives \(\int_1^X|P_0(\sigma_0+it)|dt/t\ll X^{\eta/2}\log X\); optimized Perron
gives \(E_{\rm ms}=(\sigma_0+\eta/2)/(1+\eta/2)\) (or \(\sigma_0+\eta/2\) with \(T=X\)).
Sublinear \(\eta\to0\) as \(\sigma_0\downarrow1/8\) would prove \(X^{1/8+\varepsilon}\)
(Round 11 (5.1)). ERH only supplies \(\eta=2p(\sigma_0)\); at \(\sigma_0=1/8+\delta\),
\(\eta\to n=2\) for \(n=2\), giving \(\lambda\to3\) and no improvement over \(1/2\). The
exact obstruction is left-half-plane growth of the numerator factors, not the reciprocal.
In the B2 problem Zhai's bound has \(p(1/8)=1\) and the chirp candidate \(1/2\); here
GRH-Lindelöf gives \(p(1/8)=1\) (quadratic), at the worse end. Smoothed \(X^{1/8+\varepsilon}\)
survives because Mellin weights decay faster than any power; unweighted \(1/8\) does not
follow from ERH, while unweighted \(1/2+\varepsilon\) does.

## 2. Numerical residues, zeros, and special values

PARI `bnfinit`/`bnrinit`/`bnrchar` and `lfun`/`lfunzeros` via cypari2 (60-digit PARI, 50-digit
mpmath). Class groups: \(D=-15,-20,40\): \(C_2\); \(-23,-31\): \(C_3\); \(-39\): \(C_4\);
\(-47\): \(C_5\); \(-71\): \(C_7\); \(-120\): \(C_2^2\); \(5,8,12\): trivial. Residues from (0.3):

| \(D\) | \(h\) | \(\kappa_K\) | \(R_1\) | \(R_{1/3}\) |
|---:|---:|---:|---:|---:|
| -15 | 2 | 1.622311470389 | 0.8318967405 | -0.0215913869 |
| -20 | 2 | 1.404962946208 | 0.7171121015 | -0.0192780054 |
| -23 | 3 | 1.965202054108 | 0.6619656065 | +0.0028749276 |
| -31 | 3 | 1.692740092179 | 0.5691074384 | +0.0044189581 |
| -39 | 4 | 2.012229726508 | 0.5063619120 | +0.0149245699 |
| -47 | 5 | 2.291241928529 | 0.4608147875 | +0.0210079100 |
| -71 | 7 | 2.609869177158 | 0.3746871944 | +0.0272477734 |
| -120 | 4 | 1.147147441909 | 0.2893890620 | +0.0181480132 |
| 5 | 1 | 0.430408940964 | 0.4396967124 | -0.0112973212 |
| 8 | 1 | 0.623225240140 | 0.6724114020 | -0.0201570510 |
| 12 | 1 | 0.760345996301 | 0.8376649832 | -0.0291894508 |
| 40 | 2 | 1.150086522848 | 0.5834109028 | -0.0078370460 |

Pole-limit checks at distance \(10^{-5}\): relative errors \(\le2.1\cdot10^{-5}\) at \(s=1\),
\(\le2.8\cdot10^{-3}\) at \(s=1/3\) (largest for \(D=-23\) where \(R_{1/3}\) is small; errors
scale linearly). Splitting character sums: \(S_1=\sum_\chi L(3,\chi)/L(4,\chi)\) has trivial
part in \([1.0216,1.2238]\) and nontrivial part in \([0.8650,5.8109]\) (all positive, no
cancellation, \(S_1>h\)); \(S_{1/3}\) has negative trivial part in \([-0.6383,-0.0787]\) and
positive nontrivial part in \([0,2.1730]\) (zero for \(h=1\)), explaining signs and absence of
zeros in \(R_{1/3}\).

**Special values.** Imaginary: \(P_0(0)=-1/w=-1/2\); symmetric \(s=\pm10^{-4}\) averages are
\(-0.500000019\) to \(-0.500000026\). Real: \(P_0(0)=0\) (averages \(\le4.2\cdot10^{-9}\)); slopes
match \(3\zeta_K'(0)/(4h)\): \(D=5\) \(-0.180454432\) vs \(-0.180454434\); \(D=8\)
\(-0.330515091\) vs \(-0.330515095\); \(D=12\) \(-0.493859203\) vs \(-0.493859211\); \(D=40\)
\(-0.681917428\) vs \(-0.681917422\). At \(s=1/4\), \(P_0=0\) for \(h=1\) \(D=5,8,12\) (simple
zero), nonzero for \(h>1\) (e.g. \(-15:-0.557994\), \(-23:-0.718290\), \(-120:-0.565101\),
\(40:-0.171669\)). \(P_0(1/2)\) finite for all (e.g. \(-15:-1.49511\), \(-23:-1.08686\),
\(-120:-0.189214\), \(5:-0.447260\)).

**Exact genus \(L_K(1,\chi)\)** from Dirichlet class-number formulas:
\(L(1,\chi_{-3})=\pi/(3\sqrt3)\), \(L(1,\chi_{-4})=\pi/4\),
\(L(1,\chi_5)=2\log\phi/\sqrt5\), \(L(1,\chi_8)=\log(1+\sqrt2)/\sqrt2\),
\(L(1,\chi_{13})=2\log((3+\sqrt{13})/2)/\sqrt{13}\), \(L(1,\chi_{-15})=2\pi/\sqrt{15}\),
\(L(1,\chi_{-24})=\pi/\sqrt6\), \(L(1,\chi_{40})=4\log(3+\sqrt{10})/\sqrt{40}\):

| \(D\) | factorization | \(L_K(1,\chi)\) (exact = PARI) |
|---:|---|---:|
| -15 | \((-3)(5)\) | \(2\pi\log\phi/(3\sqrt{15})=0.260225154493745\) |
| -20 | \((-4)(5)\) | \(\pi\log\phi/(2\sqrt5)=0.338042391742970\) |
| -39 | \((-3)(13)\) order 2 | \(2\pi\log((3+\sqrt{13})/2)/(3\sqrt{39})=0.400689676993876\) |
| -120 | \((-3)(40)\) | \(0.695342067985572\) |
| -120 | \((5)(-24)\) | \(0.552020914133531\) |
| -120 | \((-15)(8)\) | \(1.011065455715712\) |
| 40 | \((8)(5)\) | \(2\log(1+\sqrt2)\log\phi/\sqrt{10}=0.268241715590794\) |

For \(D=-39\) the two order-4 characters have equal real value \(0.546858715139902\), because
imaginary quadratic conjugation \(\zeta_k=\zeta_{-k}\) forces \(L_K(s,\chi)=L_K(s,\bar\chi)\).

**Scaled-zero non-cancellation.** First 3 zeros \(\rho=1/2+i\gamma\) of every character were
collected; at each distinct \(\rho\), all characters with \(|L_K(\rho,\chi)|<10^{-6}\) were
summed in \(\operatorname{Res}_{s=\rho/4}P_0=h^{-1}\sum_{\chi:L_K(\rho,\chi)=0}
\widehat Q(\chi;\rho/4)/(4L_K'(\rho,\chi))\). All 81 distinct rows and every \(\widehat Q\)
tested were nonzero:

| \(D\) | zeros | \(\min|\widehat Q|\) | \(\min|\operatorname{Res}|\) | \(D\) | zeros | \(\min|\widehat Q|\) | \(\min|\operatorname{Res}|\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| -15 | 6 | 0.46443 | 0.043982 | -47 | 9 | 0.40777 | 0.009929 |
| -20 | 6 | 0.35969 | 0.045729 | -71 | 12 | 0.49002 | 0.014045 |
| -23 | 6 | 0.61010 | 0.026035 | -120 | 12 | 0.43742 | 0.012319 |
| -31 | 6 | 0.40883 | 0.026346 | 5 | 3 | 0.73539 | 0.10889 |
| -39 | 9 | 0.62085 | 0.014426 | 8 | 3 | 0.54033 | 0.084686 |
| 40 | 6 | 0.46978 | 0.050334 | 12 | 3 | 0.39189 | 0.023814 |

Examples: \(D=-31\) first zeros \(\gamma=2.034982,4.166215,6.925720\) have
\(|{\rm Res}|=0.029376,0.038512,0.10511\); \(D=-39\), \(\gamma=4.395822,7.544990\) (\(n_0=2\))
have \(0.037693,0.15505\); \(D=-71\), \(\gamma=5.193620\) has \(0.20895\); \(D=-120\),
\(\gamma=6.558917\) has \(1.1150\); \(D=8\), \(\gamma=4.899974\) has \(0.10829\). Full rows are
in `output_round19_nf.txt`.

## 3. Exact main constants and cancellation

Only \(\chi\psi^{-1}=1\) (\(\psi=\chi\)) gives the pole at \(s=1\), from \(\zeta_K(s)\) with
residue \(\kappa_K\); only \(\psi=1\) gives the pole at \(s=1/3\), from
\(L_K(3s,1)=\zeta_K(3s)\) with residue \(\kappa_K/3\). Orthogonality over \(\mathrm{Cl}(K)\)
selects these terms, proving (0.3):
\[
R_1=\frac{\kappa_K}{h^2}\sum_\chi\frac{L_K(3,\chi)}{L_K(4,\chi)},\qquad
R_{1/3}=\frac{\kappa_K}{3h^2}\sum_\chi\frac{L_K(1/3,\chi)}{L_K(4/3,\chi)},\qquad
\kappa_K=\frac{2^{r_1}(2\pi)^{r_2}h_KR_K}{w_K\sqrt{|D_K|}}. \tag{3.1}
\]
For imaginary quadratic \(w=2,r_1=0,r_2=1\), \(\kappa_K=\pi h_K/\sqrt{|D_K|}\); for real
quadratic \(w=2,r_1=2,r_2=0\), \(\kappa_K=2h_KR_K/\sqrt D\) with \(R_K=\log\varepsilon_K\)
(and \(R_K=1\) in the imaginary formula). For \(h=1\) (\(D=5,8,12\)),
\(R_1=\kappa_K\zeta_K(3)/\zeta_K(4)\), \(R_{1/3}=\kappa_K\zeta_K(1/3)/(3\zeta_K(4/3))\). For
\(D=-15,-20\), \(L_K(s,\chi)\) factors as \(L(s,\chi_{-3})L(s,\chi_5)\),
\(L(s,\chi_{-4})L(s,\chi_5)\), respectively, so (3.1) is explicit in Dirichlet \(L\)-values
at \(3,4,1/3,4/3\) plus the exact \(L(1,\chi)\) table. No character sum cancels: \(R_1>0\)
(Landau/positivity and table), \(R_{1/3}\ne0\) in all fields.

## 4. Formalization blueprint

`~/newmath/lean/round19-blueprint.md` (no edits under `~/lean`) cites read-only
`Catalog.Novelty.HilbertClassFieldReciprocity.finrank_eq_classNumber`,
`Catalog.Algebra.HilbertClassFieldLanglands.classToGalois`, `galoisToClass`,
`unramifiedGL1Correspondence`, `IdealClassCharacter`, `HilbertGaloisCharacter`,
`Catalog.NumberTheory.HilbertClassFieldDescent.character_descent`, and
`Catalog.Algebra.IdealClassGroupBridge.classNumber_one_iff_pid`. It proposes a finite-group
`ArtinTransport` structure between additive class-group characters and one-dimensional
multiplicative Galois characters, proves `artinCoeff_toHom`, and combines it with
`RationalScale.NumberFieldClassGroup.numberField_classGroup_inversion` to state that the
formal \(L_K(s,\chi)\) recovered from pair data is transported by `classToGalois e` to the
Artin series of the transported Galois character. Analytic continuation, Euler products,
functional equations, ERH, and Perron stay in an explicit `HeckeArtinLData` interface; the
separate family-384 project is not yet linked to the Catalog class-group API.

## 5. Status and limitations

- **Proved/derived:** (3.1); vertical exponents (0.1) under ERH+Lindelöf and convexity; new
  unweighted \(O(X^{1/2+\varepsilon})\) (0.2) under 384 + GRH\(\Rightarrow\)Lindelöf; mean-square
  reduction and obstruction; exact genus \(L(1,\chi)\) identities; structural \(P_0(0)\),
  \(P_0'(0)\), \(P_0(1/4)\) statements.
- **Numerical:** 12 fields, main residues/pole limits, 81 scaled zeros all nonzero, special
  values, exact-genus comparisons; finite tests do not prove global non-cancellation.
- **Open/conditional:** unweighted \(O(X^{1/8+\varepsilon})\) remains open; (L*) and the
  mean-square substitute near \(1/8\) are not consequences of ERH and are generically
  contradicted by functional-equation growth. Zero simplicity, non-cancellation proofs, and
  uniform Hecke inverse bounds remain open.
- **Reproduce:**
  ```bash
  cd ~/newmath/experiments
  python3 pythagorean_zeta_round19_nf.py > output_round19_nf.txt
  ```
