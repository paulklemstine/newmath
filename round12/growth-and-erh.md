# Round 12 — Growth for \(A(s)=\xi_{B_2}(s)\), the (L\*) gap, and openai/math family 384

**Date:** 2026-12-30. **Read:** `round11/{close-the-gap,scaled-zeros-theorem,repos-scan}.md`, `round10/witten-contour-proof.md`, `round9/witten-so5.md`; `/tmp/opencode/gln` Perron/Growth; `/tmp/opencode/openai-math-full/lean/{docs/384.md,ComparatorChallenges/ExtendedRiemannHypothesis.lean,ComparatorChallenges/HeckeArtin.lean,formalization.yaml}` and the 631-file solution `OAI/NumberTheory/ExtendedRiemannHypothesis/`.

> **Correction (Round 13, see `round13/growth-attack.md` §2):** the Mellin–Barnes
> kernel \(F(s,c+iy)\) below is **not** exponentially small uniformly in \(|t|\); stationary
> phase gives \(\int |F(s,c+iy)|\,dy\asymp |t|^{1/2}\). Hence the claimed RH exponent
> \(1-4\sigma\) and Perron exponent \(1/4\) in this file are **withdrawn**. The corrected
> RH exponent is \(p_{\rm RH}(\sigma)=3/2-4\sigma\) on \(1/8<\sigma\le1/4\) (still \(1\)
> at \(1/8\)) and \(1-2\sigma\) on \(1/4\le\sigma\le1/2\), and its Perron optimization still
> gives only \(O(X^{1/2+\varepsilon})\). All statements about (L\*) being unproved and
> the smoothed theorem remain valid.

**Verdict.** (i) (L\*) for \(A(s)\) at lines approaching \(\Re s=1/8\) is **not proved** by any route found. Zhai's bound gives exponent \(1\) at \(1/8\); Phragmén–Lindelöf cannot improve an affine exponent, and the Zhai mean-square line at \(24/73\) yields only Perron exponent \(24/73\). A direct Mellin–Barnes calculation from Au improves known growth (unconditional \(1-2\sigma\); under RH \(1-4\sigma\) for \(1/8<\sigma\le1/4\), and \(t^\varepsilon\) for \(\sigma>1/4\), modulo residue bounds) but still gives exponent \(1/2\) at \(\sigma=1/8\) under RH, not \(0\). (ii) Family 384's Lean solution exists and matches the claimed statements, with **0 `sorry` and 0 new `axiom`** in all 631 files of `ExtendedRiemannHypothesis`; the `sorry`s in `ComparatorChallenges/*.lean` are only the challenge statements. I could not kernel-check it here (no `.lake`/`.olean`), so status is source-complete and repo-claimed verified, not compiled by us. If accepted, 384 removes RH from the smoothed theorem and puts the quarter-scaled zeros on \(\Re s=1/8\) unconditionally, but leaves (L\*) open.

---

## 1. Can (L\*) be proved? Explicit calculations

Let \(A(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s}\), \(Z_\Delta(s)=A(s)/[(1+2^{-2s})\zeta(4s)]\). The gap is (L\*): there exist \(\delta_j,\eta_j\downarrow0\), \(C_j<\infty\) with \(|A(1/8+\delta_j+it)|\le C_j|t|^{\eta_j}\) (\(|t|\ge2\)), or the mean-square substitute \(\int_T^{2T}|A(1/8+\delta_j+it)|^2dt\ll_j T^{1+\eta_j}\).

### 1.1 Zhai + Phragmén–Lindelöf + Perron (explicit exponents)

Zhai (Acta Arith. 105 (2002), Lemma 5.2) proves for \(1/8<\sigma\le1/2\)
\[
 |A(\sigma+it)|\ll |t|^{p(\sigma)}\log|t|,\qquad p(\sigma)=\frac{8(1/2-\sigma)}{3}=\frac43-\frac83\sigma,
\]
so \(p(1/8)=1\), \(p(1/4)=2/3\), \(p(1/2)=0\); for \(\sigma\ge1/2\), \(|A|\ll\min(\log|t|,(\sigma-1/2)^{-1})\), hence \(p=0\) up to logs. On any strip \([\sigma_1,\sigma_2]\), Phragmén–Lindelöf gives only linear interpolation
\[
 p_{\rm PL}(\sigma)\le \frac{\sigma_2-\sigma}{\sigma_2-\sigma_1}p(\sigma_1)+\frac{\sigma-\sigma_1}{\sigma_2-\sigma_1}p(\sigma_2).
\]
Since \(p\) is already affine on \([1/8,1/2]\) and \(0\) on \([1/2,\infty)\), this reproduces \(p\) exactly: at \(1/8+\delta\) it is \(\approx1-\frac83\delta\to1\). No scalar functional equation \(s\leftrightarrow c-s\) for \(A\) exists in Au, KMT, Matuzas or BBBF; KMT's functional relations are multivariable identities. Thus convexity cannot produce (L\*).

Zhai's mean-square bound at \(b=24/73\) is \(\int_T^{2T}|A(b+it)|^2dt\ll T\log^7T\), giving \(L^2\)-mean exponent \(0\) at \(b\). With \(a=1/8\), \(b=24/73\), \(L=b-a=119/584\), interpolating the \(L^2\)-mean exponent between \(p(a)=1\) and \(0\) at \(b\) gives \(P(\sigma)=(b-\sigma)/(b-a)\). Inserting \(K=P(\sigma)\) in the truncated-Perron exponent \(E(\sigma,K)=(\sigma+K)/(1+K)\):
\[
 E(\sigma)=\frac{b+(L-1)\sigma}{b+L-\sigma},\qquad E'(\sigma)=\frac{L(b+L-1)}{(b+L-\sigma)^2}<0
\]
because \(b+L=2b-a=311/584<1\). Hence the minimum is at \(\sigma=b\), \(P(b)=0\): \(\boxed{E_{\min}=24/73\approx0.32877}\), no better than using the \(24/73\) line directly. From Zhai's **pointwise** bound,
\[
 E(\sigma_0)=\frac{\sigma_0+p(\sigma_0)}{1+p(\sigma_0)}=\frac{4-5\sigma_0}{7-8\sigma_0},\qquad E'(\sigma_0)=\frac{-3}{(7-8\sigma_0)^2}<0,
\]
so \(E(1/8)=9/16\), \(E(1/4)=11/20\), infimum \(E(1/2)=1/2\) (trivial). Thus pointwise Zhai + Perron gives only \(O(X^{1/2+\varepsilon})\), and mean-square at \(24/73\) gives
\[
 P(X)=cX^{1/2}-c'X^{1/3}+O(X^{24/73}\log^C X),
\]
weaker than Wild's unconditional \(O(X^{1/4}\log X)\) and Zhai's RH \(O(X^{127/616}\log^{963/308}X)\), \(127/616\approx0.20617\). For the smoothed cutoff formula \(E_{\rm sm}(\sigma,M)=(\sigma+M/2)/(M+1)\) with \(M=p(\sigma)\),
\[
 E_{\rm sm}(\sigma)=\frac{2-\sigma}{7-8\sigma},\qquad E_{\rm sm}'(\sigma)>0,\qquad E_{\rm sm}(1/8)=5/16;
\]
smoothing improves constants but cannot bypass (L\*).

### 1.2 Direct Mellin–Barnes growth from Au

For \(f_B(x)=(1+x)(1+2x)\), Au's representation (arXiv:2412.17196 §2–§3) is
\[
 A(s)=\frac1{2\pi i}\int_{(c)}F_f(s,z)\zeta(s+z)\zeta(3s-z)\,dz,\qquad F_f(s,z)=\int_0^\infty f_B(x)^{-s}x^{z-1}dx,
\]
initially for \(0<c<2\sigma\), continued by shifting the \(z\)-contour. Two bounds: (a) \(|F_f(s,c+iy)|\ll_{\sigma,c}e^{-\delta|y|}\) uniformly in \(|\Im s|=|t|\), because rotating the \(x\)-contour gives \(|f^{-s}|=|f|^{-\sigma}\); (b) standard convexity gives \(|\zeta(a+iT)|\ll(1+|T|)^{\mu(a)}\), \(\mu(a)\le(1-a)/2\) for \(0\le a\le1\). With \(a=\sigma+c\), \(a'=3\sigma-c\), \(\mu(a)+\mu(a')\le1-(a+a')=1-2\sigma\) independent of \(c\) (at \(\sigma=1/8\): \(3/4\)). Under RH, Titchmarsh Thm 14.2 and the functional equation give \(\mu_{\rm RH}(a)\le\max(0,1/2-a)\) for \(a\le1/2\) and \(0\) for \(a\ge1/2\) (subpolynomial on fixed lines \(>1/2\)). Optimizing \(c\) yields
\[
 |A(\sigma+it)|\ll_{\sigma,\varepsilon}
 \begin{cases}|t|^{1-4\sigma+\varepsilon},&1/8<\sigma\le1/4,\\ |t|^\varepsilon,&1/4<\sigma\le1/2,\end{cases}
\tag{1.1}
\]
so exponent \(1/2\) at \(\sigma=1/8\), \(0\) at \(\sigma=1/4\), and subpolynomial on every fixed \(\sigma>1/4\) under RH (upgrading Zhai's \(24/73\) mean-square line to any \(\sigma>1/4\)). It still does not give (L\*) at \(1/8\).

**Caveat.** (1.1) is a direct integral calculation, not yet certified: crossing \(z=1-s\) and \(z=3s-1\) produces residue terms \(F_f(s,1-s)\zeta(4s-1)\), \(F_f(s,3s-1)\zeta(4s-1)\). For \(\sigma>1/3\) both \(F_f\) terms are \(O(1)\); below \(1/3\) they are oscillatory Mellin transforms expected \(O(|t|^{-1})\), so should not dominate, but this must be checked. Even granting (1.1), Perron optimization on \([1/8,1/4]\) gives
\[
 E(\sigma)=\frac{\sigma+(1-4\sigma)}{2-4\sigma}=\frac{1-3\sigma}{2-4\sigma},\qquad E'(\sigma)=\frac{-2}{(2-4\sigma)^2}<0,
\]
so the best exponent is \(E(1/4)=1/4\) under RH — worse than Zhai's \(127/616\) and far from \(1/8\).

### 1.3 gln functional-equation route is not a shortcut

`ForMathlib/NumberTheory/ExplicitFormula/Growth.lean` defines via `Proof/Defs.lean:8` `SmallRight f` as \(\|f(s)\|\le\exp(C(1+\|s\|)^{5/4})\) for \(\Re s\ge1/2\); `smallRight_of_poly` (:29) turns polynomial into such bounds; `growth_of_functional_equation` (:84–111) assumes \(E(1-s)=Q^{s-1/2}\varepsilon E'(s)\) with \(E,E'\) `SmallRight` and concludes an exponential bound on all of \(\mathbb C\). It does not help (L\*): no scalar FE for \(A\) is known, the conclusion is exponential (weaker than subpolynomial), and its hypotheses live on \(\Re s\ge1/2\).

**Exact best unweighted statements without (L\*).** Summary of what each input gives for \(P(X)\) after the two main terms:

| input | exponent in \(R(X)\) | status |
|---|---|---|
| Zhai pointwise \(p(\sigma_0)\) + Perron | \(1/2\) (inf at \(\sigma_0\to1/2\)) | RH |
| Zhai mean-square at \(24/73\) + Perron | \(24/73\approx0.3288\) | RH |
| Mellin–Barnes (1.1) + Perron (if residues certified) | \(1/4\) (inf at \(\sigma_0\downarrow1/4\)) | RH |
| Wild classical | \(1/4\) (times \(\log X\)) | unconditional |
| Zhai's analytic-number-theory theorem | \(127/616\approx0.2062\) | RH |
| smoothed weight (Theorem A below) | \(1/8+\varepsilon\) | RH, rigorous |
| unweighted sharp error (Theorem B) | \(1/8+\varepsilon\) | RH + (L\*) |

The rigorous sharp error is the smoothed theorem below, \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\) under RH.

### 1.4 What would close (L\*), and falsifiable intermediate targets

1. **Mean-square target (natural open problem):** prove, for sequences \(\delta_j,\eta_j\downarrow0\),
   \[
   \int_T^{2T}|A(1/8+\delta_j+it)|^2\,dt\ll_j T^{1+\eta_j}\qquad(T\ge2).
   \]
   Dyadic Cauchy–Schwarz then gives \(\int_1^X|A(1/8+\delta_j+it)|/t\,dt\ll_j X^{\eta_j/2}\log X\),
   and the truncated-Perron argument gives unweighted \(O(X^{1/8+\varepsilon})\) without pointwise
   (L\*). Conversely (L\*) implies this mean-square bound. This is the cleanest single lemma to
   state as the remaining gap.
2. **What would imply it:** square-root cancellation in partial sums of \(r(n)\) (or much better
   bounds for Zhai's remainder \(F\) than \(\int_1^M|F|\ll M^{9/8}\log^2M\)); a scalar functional
   equation with a Lindelöf-quality convexity input; or cancellation between the two zeta factors
   in Au's Mellin–Barnes integral when their real parts sum to \(4\sigma<1\). RH alone cannot supply
   the last item: it gives only exponent \(1-4\sigma>0\) on \(\sigma<1/4\) via the functional equation.
3. **Why the smoothed theorem is enough in the meantime:** it already isolates the two exact main
   terms and the \(\rho/4\) line; the numerical residual satisfies \(\mathrm{RMS}/X^{1/8}\approx
   0.40\)–\(0.47\) over \(10^8\)–\(10^{13}\) (Round 9), consistent with \(\Re s=1/8\) and ruling out
   an \(X^{1/4}\) residual. The unweighted \(1/8+\varepsilon\) claim should be advertised only with
   (L\*) or the mean-square hypothesis displayed explicitly.

---

## 2. Exact status of openai/math family 384

**Claim.** `/tmp/opencode/openai-math/CONTENTS.md` lines 9439–9448 (family 384): ERH for Dedekind zeta functions, "Proves the Riemann hypothesis and extends it to every number field. Every zero of a Dedekind zeta function in the strip \(0<\Re s<1\) has real part \(1/2\). The same holds for Dirichlet \(L\)-functions and for finite-order Hecke \(L\)-functions over any number field." Paper: "The extended Riemann hypothesis for Dedekind zeta functions" (11 Dec 2026). `lean/docs/384.md` lines 9–11 adds: finite-order Hecke continuations are holomorphic in the open strip with all zeros on the critical line; finite-dimensional Artin L-functions have zeros and poles in the open strip on the critical line; any finite set of Euler factors may be omitted.

**Lean paths and declarations.**
- Challenge statements (deliberate `sorry`):
  `ComparatorChallenges/ExtendedRiemannHypothesis.lean` `riemannHypothesis` (lines 58–59),
  `generalized_riemann_hypothesis` (81–85), `extended_riemann_hypothesis` (110–112);
  `ComparatorChallenges/HeckeArtin.lean` Hecke/Artin statements.
- `formalization.yaml` lines 1597–1607 list solution module
  `OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures` and theorem names
  `OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis`,
  `OAI.NumberTheory.GRH.generalized_riemann_hypothesis`,
  `OAI.NumberTheory.ERH.extended_riemann_hypothesis`; lines 1698–1703 list
  `exists_heckeLFunction`, `exists_artinLFunction`.
  `ComparatorChallenges/ExtendedRiemannHypothesis.json` permits axioms `propext`,
  `Quot.sound`, `Classical.choice`.
- `Main.lean:16–25`: `dedekindZeta_criticalLine` is proved as
  `critical_line_of_comparison Primes.primeTarget hasDigitPrimes arithmeticBound gainLowerBound`;
  `riemannHypothesis : _root_.RiemannHypothesis` follows from
  `CriticalLine.riemannHypothesis dedekindZeta_criticalLine`. Lines 30–45 prove
  `exists_heckeLFunction`, `exists_artinLFunction` via `heckeCriticalStrip_of_criticalLine`,
  `artinCriticalStrip_of_criticalLine`.
- Four inputs are proved, not assumed: `Primes/Theorem.lean:123` `primeTarget`;
  `Primes/Digit/Exists.lean:128` `hasDigitPrimes`; `Activation/Theorem.lean:109` `arithmeticBound`;
  `Comparison/UnboundedGain.lean:32` `gainLowerBound`. `Comparison/CriticalLine.lean:22` is the
  finite-comparison contradiction.
- `FormalConjectures.lean:179,245` prove the GRH and ERH comparator statements from
  `riemannHypothesis` and `dedekindZeta_criticalLine` (using uniqueness of `IsContinuation`).
  `LFunction/ClassFieldTheory.lean:23` gives `classFieldTheory : CFT.Full`; `Primes/Zeta.lean:17`
  gives `zeta_hasResidues`; `Primes/Hecke.lean:199,216` give `hecke_hasResidues`, `hecke_residue`.

**Sorry/axiom audit.** Across all 631 `.lean` files of `OAI/NumberTheory/ExtendedRiemannHypothesis/`
a recursive search found no exact `sorry`, no `admit` tactic, no new `axiom`, no `native_decide`,
`implemented_by`, or `@[extern`; only English words in comments and `Classical.axiomOfChoice`.
`docs`/comparator `sorry`s are statement placeholders. **Not verified here:** no `.lake` or `.olean`,
so I could not run `lake build`; the repo README calls the collection "raw research data", and
`history.md` records concurrent announcements. Thus: source-complete and claimed Lean-proved per
repo, not kernel-checked by us. Related **family 003** (`CONTENTS.md` lines 66–93, `docs/003.md`)
only proves quasi-RH zero-free \(\Re s>7/8\) for \(\zeta\), Dirichlet L, and finite-order Hecke L
over \(\mathbb Q(\sqrt{-3})\), plus a uniform Landau–Siegel gap; it is not a critical-line theorem.
Families 386/387 are BSD/elliptic RH, irrelevant to \(B_2\) growth.

**Effect on our story.** If 384 is accepted, classical RH is `Main.lean:24`, so every zero of \(\zeta(4s)\) lies on \(\Re s=1/8\) unconditionally and the poles \(s=\rho/4\) of \(Z_\Delta\) are unconditionally on that line. The numerical \(\mathrm{RMS}/X^{1/8}\) scaling then needs no RH qualifier; only simple zeros, non-cancellation \(A(\rho/4)\ne0\), symmetric convergence, and (L\*) remain conditional. 384 does not prove (L\*), continuation/growth of \(A\), or simplicity/non-cancellation. For this paper only 384's classical RH corollary is needed; its ERH/Hecke/Artin content supports the class-group/Hecke scaled-zero ladder and the statement that \(1/\zeta(ds)\) has no zeros off \(\Re s=1/(2d)\).

---

## 3. Recommended final theorem statements

**Theorem A (rigorous, smoothed; RH or unconditional with 384).** For \(w\in C_c^\infty((0,\infty))\), \(\widetilde w(s)=\int_0^\infty w(y)y^{s-1}dy\), \(S_w(X)=\sum_{\rm seeds}w(\Delta/X)\):
\[
 S_w(X)=\frac c2\,\widetilde w(1/2)X^{1/2}-\frac{c'}3\,\widetilde w(1/3)X^{1/3}+O_{w,\varepsilon}(X^{1/8+\varepsilon}),
\]
with \(c=\Gamma(1/4)^2/(\sqrt2\,\pi^{5/2})\), \(c'=|\zeta(1/3)|(1+2^{-1/3})/[(1+2^{-2/3})\zeta(4/3)]\). This uses only RH plus published polynomial bounds (Zhai for \(A\), Titchmarsh for \(1/\zeta(4s)\)), **no (L\*)**, simplicity or non-cancellation. For \(w_1(y)=1-y\) on \((0,1)\),
\[
 \frac1X\int_0^X P(t)\,dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})
\]
(RH; unconditional with 384). This is the strongest fully proved statement and suffices for a strong paper: exact first two main terms, rigorous quarter-scaled-zero mechanism, and sharp averaged error.

**Theorem B (unweighted, conditional).** Under RH (or 384) + (L\*), \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\). One may instead assume \(\int_T^{2T}|A(1/8+\delta_j+it)|^2dt\ll_j T^{1+\eta_j}\) with \(\delta_j,\eta_j\downarrow0\). State (L\*) explicitly as unproved; if using Round-10's (L), flag it as unproved and stronger than needed.

**Theorem C (without (L\*)).** Do not claim unweighted \(O(X^{1/8+\varepsilon})\) under RH alone. Honest statements: \(O(X^{24/73}\log^C X)\) from Zhai mean-square + Perron; \(O(X^{1/2+\varepsilon})\) from pointwise Zhai + Perron; \(O(X^{1/4+\varepsilon})\) if (1.1) is certified; Wild unconditional \(O(X^{1/4}\log X)\); Zhai RH \(O(X^{127/616}\log^{963/308}X)\). Keep the formal zero-sum expansion (Round-10 (6.4)) labelled formal and conditional on simple zeros, \(A(\rho/4)\ne0\), \(1/\zeta'\) control and symmetric convergence. If 384 is accepted, replace "under RH" by "unconditional (using 384)" in A/B and in zero-location; (L\*) and non-cancellation remain open.

---

## 4. Formalization hooks in gln

- **Growth:** `ForMathlib/NumberTheory/ExplicitFormula/Growth.lean` — `SmallRight` (`Proof/Defs.lean:8`, exp type on \(\Re s\ge1/2\)), `smallRight_of_poly` (:29), `smallRight_Gammaℝ` (:63), `growth_of_functional_equation` (:84–111). It formalizes a completed \(\xi\)-FE growth argument with exponential conclusion \(\exp(C(1+\|s\|)^{5/4})\), not (L\*); usable only if a scalar FE is found and strengthened to polynomial/subpolynomial on the \(s\mapsto4s\) scaling.
- **Perron with zero-free region:** `Perron/Abstract.lean` — `norm_sum_sub_le_of_zeroFree` (:15), `norm_sum_sub_le_of_exceptionalZero` (:29). Hypotheses: `IsLFunction θ A D Q δ E b` (coeff bound \(\|b_n\|\le D(1+\log n)\), continuation, log-derivative bounds), zero-free region; conclusion \(\|\sum_{n\le y}b_n-\delta y\|\le Cx\exp(-c\sqrt{\log x})\). Targets L-functions near \(\Re s=1\); need rescaling \(s\mapsto4s\) and handling poles \(1/2,1/3\) and zeros at \(\rho/4\in1/8\), so not drop-in.
- **Perron with arbitrary finite poles/growth:** `Perron/Region.lean` — `norm_sum_sub_le_of_region` (:40), `norm_sum_pole_le` (:18). Allows poles \(\rho_j\) with \(1/2\le\Re\rho_j\le1\) and a \(\log^k(Q(|\Im s|+2))\) contour bound, giving explicit formula error \(x\exp(-c\sqrt{\log x})\). Closest template for `Z_prim` after shifting/scaling the \(\rho/4\) poles; geometry/coefficients need adapting.
- **Riesz/kernel and step recovery:** `Perron/Riesz.lean` — `integral_LSeries_kernel` (:49), `integral_sub_poles` (:124); `Perron/Explicit.lean` `norm_sum_sub_le_of_rect` (:91); `Perron/Unsmooth.lean` `norm_le_of_rieszError_of_short` (:95), `norm_le_of_rieszError` (:139). These formalize the triangular kernel \(1/(s(s+1))\) and unsmoothing, matching the integrated theorem \((1/X)\int_0^X P(t)dt\); a general smoothed Mellin kernel \(\widetilde w\) is not yet present.
- **Dedekind/Hecke/CFT:** `ForMathlib/LFunction/Dedekind/`, `Hecke/Theta.lean`, `Hecke/Series.lean`, `NumberTheory/ClassFieldTheory/` supply the analytic side for instantiating 384's ERH/Hecke statements; none contains a Witten/\(B_2\) zeta or quarter-scaled-zero theorem.

**Bottom line.** Formalize (i) \(Z_\Delta=A/[(1+2^{-2s})\zeta(4s)]\) and its residues, (ii) the triangular smoothed theorem via gln's Riesz kernel plus an explicit polynomial growth lemma for \(A\), and (iii) conditionally on (L\*) the unweighted transfer. Closing (L\*) requires a new analytic estimate (cancellation in \(F\)/partial sums of \(r(n)\), or a scalar functional equation with Lindelöf-quality convexity); neither gln nor family 384 supplies it.
