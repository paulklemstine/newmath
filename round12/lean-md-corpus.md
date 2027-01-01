# Survey of `~/lean` Markdown corpus against `~/newmath`

Date: 2026-12-30. Scope: all `.md` files under `/home/raver1975/lean`, excluding `.lake`, `.git`, `node_modules` anywhere. Index built by Python scan of 8,937 files; exact paths/quotes below were read and verified.

## 1. Inventory and ownership map

**Total `.md` files: 8,937** (initial looser count 8,974 included 37 `Catalog/.lake` mathlib READMEs).

| Top-level dir | `.md` count | What it is |
|---|---:|---|
| `Papers/` | 5,257 | Aether Phase-B generated papers (mostly `**Author:** Aristotle`), often duplicate/templated |
| `Articles/` | 3,355 | Aether generated companion articles; same bodies, less formal |
| `factor-scratch/` | 167 | Hand-maintained factoring/ECDSA/ECDLP campaign logs (`r48` has 67, `r118` 12, `r112` 10, `r115` 9, `r124` 8, `r114` 8, `r117` 6, plus briefs/notes) |
| `Catalog/` | 113 | Hand-curated catalog round reports: `Catalog/Cryptography/FactoringBarriers/RESEARCH.md` (672 KB) + `Round47..Round109` notes + `_scratch` |
| `Experiments/` | 16 | User hand-run factoring experiments E1–E8, `FACTORING_PROGRAM_SUMMARY.md`, `UMWWindow/` |
| `Aether/` | 9 | Pipeline docs + two generated 50-directions wishlists |
| `(root)` | 8 | `README.md`, `STATE.md`, `GRAVEYARD.md`, `HYPOTHESIS_TREE.md`, `VICTORY_LOG.md`, `recent_packages.md`, `autoresearch.md`, `CLAUDE.md` |
| `Specs/.claude/` | 8 | Pipeline/design/glossary docs, no mathematics |
| `Visuals/Tools/Demos/ec_research/` | 4 | `ec_research/semaev_note.md` is the only math note here |

**Original user writing** is therefore: root 8 files, `Experiments/` (16), `ec_research/` (1), `factor-scratch/` (167), and `Catalog/Cryptography/FactoringBarriers/` (113). `docs/` and `experiments/` contain **zero** `.md` files (JSON assets). `Papers/` and `Articles/` are generated packages produced by the Aether/Aristotle pipeline documented in `README.md` ("Phase A produces Lean 4 proofs ... Phase B packages results for humans as articles, papers..."), not primary lab notes — useful as literature-like leads, not as proof.

Top 30 directories by `.md` count (directory containing files; `.lake/.git/node_modules` excluded):

| rank | directory | count |
|---:|---|---:|
| 1 | `Papers/` | 5257 |
| 2 | `Articles/` | 3355 |
| 3 | `Catalog/Cryptography/FactoringBarriers/` | 111 |
| 4 | `factor-scratch/r48/notes/` | 56 |
| 5 | `Experiments/` | 12 |
| 6 | `factor-scratch/r48/lit/` | 9 |
| 7 | `factor-scratch/` | 7 |
| 8 | `Aether/` | 7 |
| 9 | `Specs/` | 4 |
| 10 | `factor-scratch/r55exp/shapesieve/` | 4 |
| 11 | `factor-scratch/r114/papers/` | 3 |
| 12 | `.claude/skills/grill-with-docs/` | 3 |
| 13 | `factor-scratch/r53exp/catmine/` | 2 |
| 14 | `factor-scratch/r124/multi-ecdlp/` | 2 |
| 15 | `factor-scratch/r117/bkz-reduction/` | 2 |
| 16 | `factor-scratch/r115/interval-kangaroo/` | 2 |
| 17 | `factor-scratch/r115/hnp-structured-nonce/` | 2 |
| 18 | `factor-scratch/r114/ledger/` | 2 |
| 19 | `factor-scratch/r112/stange_kernel/` | 2 |
| 20 | `factor-scratch/r112/gifp_wall/` | 2 |
| 21 | `factor-scratch/r112/` | 2 |
| 22 | `Experiments/UMWWindow/gifp_ref/` | 2 |
| 23 | `Experiments/UMWWindow/` | 2 |
| 24 | `Catalog/Cryptography/FactoringBarriers/_scratch/` | 2 |
| 25 | `Aether/.aether_workspace/unsplitted_fd/` | 2 |
| 26–30 | `Visuals/`, `Tools/`, `Demos/`, `ec_research/`, `factor-scratch/r55exp/hnfdesc/` | 1 each |

(Root files and remaining single-file dirs hold the rest; the top 25 cover 8,861 of 8,937 files, reflecting generated-paper duplication.)

## 2. Keyword hit counts

Counts are regex word/substring occurrences across the 8,937 `.md` files; top dirs shown.

| keyword | hits | top dirs |
|---|---:|---|
| zeta | 2972 | Papers 2047, Articles 912, factor-scratch 11, Catalog 2 |
| Riemann | 1143 | Papers 653, Articles 471, factor-scratch 14, Catalog 4, Aether 1 |
| Dirichlet | 1175 | Papers 910, Articles 259, Catalog 3, factor-scratch 3 |
| L-function | 480 | Articles 243, Papers 226, Catalog 6, Aether 3, factor-scratch 2 |
| Witten | 42 | Papers 27, Articles 15 |
| root system | 45 | Papers 24, Articles 21 |
| Lie | 2028 | Papers 1295, Articles 709, factor-scratch 19, Aether 4 |
| theta | 7203 | Papers 5746, Articles 1429, factor-scratch 25, Aether 1 |
| modular form | 285 | Articles 156, Papers 123, Catalog 5, Aether 1 |
| Hecke | 1029 | Papers 812, Articles 211, Catalog 6 |
| newform | 15 | Catalog 11 (mostly FactoringBarriers/RESEARCH.md), Papers 4 |
| class group | 556 | Papers 246, Articles 146, factor-scratch 136, Catalog 24, Experiments 4 |
| class number | 356 | Papers 151, factor-scratch 109, Articles 77, Catalog 16, Experiments 2 |
| primitive | 5014 | Papers 3585, Articles 1242, Catalog 142, factor-scratch 41 |
| Pythagorean | 4169 | Papers 2852, Articles 1272, Catalog 30, Aether 5, factor-scratch 4 |
| Berggren | 3927 | Papers 2847, Articles 1043, Catalog 24, Aether 5, Demos 3 |
| Eisenstein | 189 | Papers 126, Articles 51, Catalog 12 |
| Pell | 596 | Papers 439, Articles 139, Catalog 10, factor-scratch 6 |
| tropical | 36031 | Papers 22753, Articles 13177, Aether 45, factor-scratch 40 |
| Langlands | 491 | Papers 268, Articles 219, Aether 4 |
| explicit formula | 144 | Papers 85, Articles 56, Catalog 3 |
| Perron | 384 | Papers 277, Articles 106, Catalog 1 |
| factor | 13935 | Papers 8027, Articles 4267, factor-scratch 1020, Catalog 502 |
| ECM | 571 | factor-scratch 237, Papers 142, Catalog 102, Articles 65, Experiments 25 |
| quadratic sieve | 184 | Papers 92, Articles 51, factor-scratch 33, Catalog 8 |
| number field sieve | 227 | factor-scratch 109, Papers 58, Catalog 31, Articles 29 |
| elliptic curve | 825 | Articles 336, Papers 308, factor-scratch 157, Catalog 13 |
| discrete log | 331 | Papers 127, Articles 95, factor-scratch 91, Catalog 14 |
| hash | 1456 | Papers 868, Articles 542, factor-scratch 30, Aether 7 |
| quantum | 8914 | Articles 4826, Papers 3829, factor-scratch 149, Aether 50 |
| Shor | 403 | Papers 186, Articles 120, factor-scratch 63, Catalog 30 |
| modern | 2669 | Articles 2095, Papers 540, factor-scratch 30 |
| crystalline | 201 | Articles 135, Papers 65 |
| Grothendieck | 227 | Papers 136, Articles 90 |
| bean | 0 | — |
| Berlekamp | 80 | Papers 63, Articles 14, factor-scratch 3 |
| PRNG | 16 | Papers 11, Articles 5 |
| one-way | 639 | Papers 381, Articles 254, Catalog 2, factor-scratch 2 |

## 3. Top 15 surprising/valuable hidden gems

1. **Universal leading residue for Witten zeta functions** — `Papers/research_arxiv_paper_a_universal_leading_residue_formula_fo.md`. For irreducible crystallographic root system $\Phi$ (rank $r$, Coxeter number $h$, invariant degrees $d_1,\dots,d_r=h$), Au's normalized Witten zeta has simple pole at $s=2/h$ with residue $\frac{2(2\pi)^{r/2}\sqrt{\det C_\Phi}}{h|W|}\prod_{i<r}\Gamma(1-d_i/h)/\Gamma(1-1/h)^r$; counting law $N_G(X)\sim A X^{2/h}$, $A=(h/2)R_\zeta$. Directly complements our area $= $ Witten $B_2$ and Eisensteinian $G_2$ results.

2. **Berggren tree over $\mathbb{Q}(\sqrt2)$: three obstructions to automorphy** — `Papers/research_the_berggren_tree_and_the_langlands_program__autom.md`. Silver coordinate $\zeta(a,b,c)=(a+b)+c\sqrt2$ gives $\zeta(Bv)=(3+2\sqrt2)\zeta(v)$ and spine $(1+\sqrt2)^{2n+3}$; proves invariant trace field is $\mathbb{Q}$, boundary Hecke operator has $TU=3$, $(UT)^2=3UT$, spectrum exactly $\{0,3\}$, and says the pair $(3+2\sqrt2,3-2\sqrt2)$ "has product 1, not $q=2$ ... is not a Satake pair." Future direction explicitly proposes weighted transfer operator $T_s f(w)=\sum_x \|x\frown w\|^{-s}f(x\frown w)$.

3. **Berggren tree zeta abscissa/counting theorem** — `Papers/research_the_berggren_tree_zeta_function__analytic_counting.md`. Proves abscissa $=1$ (refuting silver heuristic $\log3/\log(3+2\sqrt2)=0.6232$), legs $Z_a,Z_b$ also abscissa 1, $N(H)=\Theta(H)$ with $H/50\le N(H)\le2H$, and Conjecture 9.1: $N(H)/H\to1/(2\pi)$ with simple pole residue $1/(2\pi)$. §10.3 already identifies $Z(s)$ as a sieved Epstein zeta of $m^2+n^2$ and notes unsieved $4\zeta(s)L(s,\chi_4)$ plus sieve factors produce $1/(2\pi)$.

4. **Depth-vs-height Berggren zeta paper** — `Papers/research_the_riemann_hypothesis_for_the_berggren_tree__a_ze.md`. Same abscissa 1, prime hypotenuses proved exactly $p\equiv1\pmod4$; depth grading gives silver Ihara zeta $(1-3(1+\sqrt2)^{-2s})^{-1}$ with poles on $\operatorname{Re}s=\log3/(2\log(1+\sqrt2))$, residue $1/(2\log(1+\sqrt2))$. §11 Direction 3 explicitly says meromorphic continuation of $Z_{\rm tree}$ should follow from the sieved Epstein/$\zeta L(\chi_4)$ structure.

5. **CM newform $\eta(3z)^8$ and Gaussian weight-4 traces** — `Papers/the_following_conjectures_are_concrete_extensions_.md` (§4, §11.4–11.5). Weight 4, level 9, CM by $\mathbb{Q}(\sqrt{-3})$ newform: $a_p=3pL-L^3$ with $4p=L^2+27M^2$ ($L\equiv1\bmod3$), $a_p=0$ for $p\equiv2\bmod3$, exact identity $4p^3-a_p^2=27M^2(L^2-p)^2$. For $D=-4$: $a_p=2a(a^2-3b^2)$ for $p=a^2+b^2$, $4p^3-a_p^2=4b^2(3a^2-b^2)^2$. Directly pertinent to our Hecke/CM newform angle twists.

6. **Pythagorean triples in Gaussian integers / quaternions** — `Papers/research_pythagorean_triples_in_gaussian_integers.md`. $a^2+b^2=(a+ib)(a-ib)$ splits conic, coordinates in Euler/Gauss and quaternion tower; Conjecture C2 says bounded-norm counting is governed by Dedekind zeta $\zeta_{\mathbb{Q}(i)}$ and predicts growth $\kappa X$ (vs integer triples $\sim X^{1/2}$). A generated but conceptually aligned precursor.

7. **Anti-Fibonacci sequence and $x^2+7$** — `Papers/research_the_anti_fibonacci_sequence_numbers_that_avoid_the.md`. $a_n=\binom n2+1$, master identity $8a_n=(2n-1)^2+7$; links to $\mathbb{Q}(\sqrt{-7})$ (class number 1), Pell square terms, exact equivalence between 3-term progressions and Pythagorean triples with odd hypotenuse, prime divisor law $p=7$ or $p\equiv1,2,4\pmod7$.

8. **Universal $\sigma_s$ convolution / $E_8$ theta** — `Papers/research_deepening_siegel_weil_identity_for_the_e_lattice_t.md`. Proves $\sigma_s(m)\sigma_s(n)=\sum_{d\mid(m,n)}d^s\sigma_s(mn/d^2)$ for all $s$; for $E_8$, $\theta_{E_8}=E_4=1+240\sum\sigma_3(n)q^n$, $r(n)=240\sigma_3(n)$. Root-system/Hecke-eigenform backbone useful for Witten zeta and theta/lattice comparisons.

9. **Cohen–Lenstra via restricted products** — `Papers/research_direction_4_cohen_lenstra_heuristics_via_restricte.md`. Formal(ized) framework for class groups: rank-1 Haar pushforward on $\mathbb{Z}_p$ yields only cyclic groups (obstruction), finite-level random matrices over $\mathbb{Z}/p^k$ give CL measure $\mu^{CL}_p(G)=1/(Z_p|\mathrm{Aut}(G)|)$, restricted-product/entropy normalization.

10. **Hilbert class field / Artin character transport** — `Papers/research_this_document_identifies_five_specific_testable_sc.md` and `Papers/research_existence_of_hilbert_class_fields_for_every_number.md`. Formal class-field-theory layer: `IsHilbertClassField` encodes $[L:K]=h_K$, $\mathrm{Gal}(L/K)\simeq\mathrm{Cl}(\mathcal{O}_K)$, character transport $\rho=\chi\circ e^{-1}$ from class-group characters to Galois characters, capitulation, tower compatibility. Relevant to our $P_K=(w_K/(h_K\zeta(2s)))\sum_{\chi}L_K(s,\chi)$.

11. **Restricted product topology and continuous Hecke characters** — `Papers/research_direction_1_topological_restricted_products_and_co.md`. Formalizes continuous character descent on quotient groups, restricted products with compact open subgroups, `ContinuousCharacterTrivialOn` abstraction for Hecke characters; infrastructure for class-group/Hecke-character L-functions.

12. **Selberg-class L-function invariants and newform sparsity** — `Papers/research_that_the_invariant_data_of_selberg_class_l_funct.md`. Degree/conductor/spectral monoid under Rankin–Selberg, tropical complexity, counting $N_d(Q,B)=Q(2(2B+1))^d$; conjectures newform-level count is $o(Q)$ (explicitly counts levels with $S_2(\Gamma_0(q))$ newforms), relevant to newform counting and tropical L-function experiments.

13. **Franke decomposition / Eisenstein pole** — `Papers/research_franke_decomposition_for_sl2_z_automorphic_forms.md`. Separates combinatorial direct-sum skeleton from analytic input; standard $E(s;z)$ scattering factor has $\zeta(2s-1)$ and a simple pole at $s=1$ with residue $1/2$ produced entirely by that zeta factor. Useful template for Eisenstein/Hecke residue matching in our $G_2$/$B_2$ formulas.

14. **Factoring survey: newform-count $\Rightarrow$ factoring and Berggren tree theorem-kill** — `Catalog/Cryptography/FactoringBarriers/RESEARCH.md` (§4c lines 1520–1680, §4f lines 2213–2600, plus executive summary). Records Gu–Martin (arXiv:1709.02411): count $A(k,N)$ of automorphic reps / newform count $B(k,N)$ gives probabilistic factoring; computing count in $\mathrm{poly}(\log N)$ is open. Also proves Berggren/Fermat node is a faithful re-encoding (information-neutral; $p^2=N(r-1)/(r+1)$, word=continued fraction) and class-group/factoring closure. `newform` hits: 11 in Catalog vs 4 in Papers.

15. **Tropical Berggren zeta and prime-support theorem** — `Papers/research_pythagorean_prime_distribution_via_tropical_zeta_f.md`. Formalizes admissible prime support of primitive hypotenuse: $p=2$ or $p\equiv1\pmod4$; support-level Euler factorization; tropical weight $w=c-\max(a,b)\ge0$ and Berggren cone invariance. A weaker support-level precursor to our full Euler product/closed form.

*(Also notable: `Papers/research_l_function_connections.md` constructs a Berggren shell Dirichlet series and transfer-operator/crypto discussion, but its claimed abscissa/$\sigma_0$ is superseded/contradicted by gems 3–4; see quality note.)*

## 4. Priority / duplicate check against `~/newmath`

**Already documented by the user (do not claim as new):**
- **Abscissa 1 for hypotenuse and legs; counting $\Theta(H)$; $N(H)\sim H/(2\pi)$; residue $1/(2\pi)$** — gems 3–4 (`research_the_berggren_tree_zeta_function__analytic_counting.md` Theorem A/C/E, Conjecture 9.1; `research_the_riemann_hypothesis_for_the_berggren_tree...` Theorem 3.1, 7.6). Abscissa and order were claimed proved; the constant and meromorphic continuation were explicitly conjectural/heuristic. Our closed form should be framed as **proving their Conjecture 9.1 and Direction 3**, not as first discovery of abscissa/counting order/silver failure.
- **Gaussian/Dedekind/Euler-factor expectation** — gem 6 and gem 3 §10.3 already state $Z$ is a sieved Epstein zeta with unsieved $4\zeta(s)L(s,\chi_4)$ and the four sieve factors giving $1/(2\pi)$. Our exact factor $Z(s)=\tfrac12(\zeta(s)L(s,\chi_4)/((1+2^{-s})\zeta(2s))-1)$ was **not found** verbatim by searches for the formula/`1/34`/etc., so the closed form is new relative to corpus but strongly anticipated; cite the prior conjecture/roadmap.
- **Prime hypotenuse characterization** $p\equiv1\pmod4$ and prime-support Euler story — already in gems 4, 15, and `research_pythagorean_triples_in_gaussian_integers.md`; do not re-present as new.
- **$\mathbb{Q}(\sqrt2)$ / Hecke boundary negative result** — gem 2 already proves boundary Hecke spectrum $\{0,3\}$ and rejects the Hilbert-modular/silver-unit hypothesis. Our Hecke/angle-twist statements are separate Hecke characters on $\mathbb{Q}(i)$/$\mathbb{Q}(\sqrt{-3})$, not a refutation of gem 2; do not overstate “first Hecke connection” without acknowledging gem 2.
- **Class-field/class-group characters infrastructure** — gems 10–11 formalize class-group characters, Artin transport, restricted products, Cohen–Lenstra; **not** the analytic identity $P_K=(w_K/(h_K\zeta(2s)))\sum_\chi L_K(s,\chi)$ (searches for class-group-character zeta formula found none).
- **Witten root-system asymptotics** — gem 1 gives universal leading residue/counting for all simple crystallographic types; it does **not** contain Witten $B_2$ area zeta, its rational values $1/34,1437/1859138,\dots$, or Eisensteinian $G_2$; our area result is complementary and should connect to this theorem.
- **CM newforms** — gem 5 (generated evidence) already computes $\eta(3z)^8$ weight-4 level-9 CM by $\mathbb{Q}(\sqrt{-3})$ and Gaussian weight-4 trace formulas; link our Hecke angle twists to these rather than presenting CM newforms as unexplored.

**Not found in `.md` corpus (search terms empty or only unrelated):** exact closed form with $(1+2^{-s})\zeta(2s)$ denominator; $P_K(s)$ primitive-element class-group character sum; poles at $\rho/2$; rational special values $Z_\Delta(2k)$ and the number $1/34$ in a Pythagorean context; Witten $B_2$/$G_2$ area formula; scaled Riemann-zero error constant.

## 5. Top 10 concrete new research directions combining corpus + `newmath`

1. **Prove Conjecture 9.1 and explicit error term via our closed form.** Use $Z(s)=\frac12(\zeta(s)L(s,\chi_4)/((1+2^{-s})\zeta(2s))-1)$ and Perron with poles at $s=\rho/2$ (zeros of $\zeta$) to derive $N(H)=H/(2\pi)+O(H^{1/4+\epsilon})$ under RH and numerically test against the gem-3 table $N(4\times10^6)=636617$; compare their conjectured $O(H^{1/2+\epsilon})$ Gauss-circle route. This resolves their open Direction 3 and sharpens the error conjecture.

2. **Apply universal Witten leading-residue theorem to $B_2$ and $G_2$ area zetas.** Gem 1 gives exponent $2/h$, gamma product, $\det C$, $|W|$; specialize to $B_2$ ($r=2,h=4,|W|=8,\det C=2$) and $G_2$ ($r=2,h=6,|W|=12,\det C=1$), compute normalized/ordinary residues, and compare with our exact $Z_\Delta(2)=1/34$, $Z_\Delta(4)=1437/1859138$ and Eisensteinian area×side $= $ Witten $G_2$. Extend the universal table to a "tree area = Witten $\Phi$" dictionary for rank-2 root systems $A_1^2,A_2,B_2,G_2$.

3. **Match angle twists to CM newforms explicitly.** Identify our Hecke $L(s,\psi_k)$ for $\mathbb{Q}(\sqrt{-3})$ (infinity type 6) with the weight-4 level-9 CM newform $\eta(3z)^8$ coefficients $a_p=3pL-L^3$ ($4p=L^2+27M^2$) in gem 5; similarly compare $\mathbb{Q}(i)$ angle twists with the Gaussian weight-4 CM trace $a_p=2a(a^2-3b^2)$ ($p=a^2+b^2$). Derive finite identities for $a_p$ from tree-angle sums and check Euler factors at inert/ramified primes.

4. **Weighted transfer operator on the Berggren boundary.** Follow gem 2's weighted $T_s$ with $c(w)^{-s}$ and include our angle character $\cos(k\theta(w))$ weights; test whether the degenerate spectrum $\{0,3\}$ becomes an infinite/non-degenerate Hecke spectrum and whether eigenfunctions recover CM newforms of 3. Use exact our $Z$ and angle-twist formulas as the trace/partition functions to compare with transfer-operator eigenvalues.

5. **Class-group character ladder for $h=4,5,6$.** Extend our verified $P_K=(w_K/(h_K\zeta(2s)))\sum_{\chi}L_K(s,\chi)$ beyond $h=3$: pick imaginary quadratic $D$ with cyclic and non-cyclic class groups (e.g. $h=4$), compute all class-group characters, test $P_K(2),P_K(3)$ and residue $12/(\pi\sqrt{|D|})$, and link via gems 10–11 (Hilbert class field Artin character transport + restricted products). Look for a finite-group Fourier identity connecting class-group characters to coefficients of the tree zeta.

6. **Extend primitive-element zeta to real quadratic / Pell and the anti-Fibonacci form.** Combine gem 2's silver unit/negative Pell spine ($\mathbb{Q}(\sqrt2)$) and gem 7's $x^2+7$ master identity ($\mathbb{Q}(\sqrt{-7})$, $h=1$) with our universal $P_K$ for $D=-7$. Define an anti-Fibonacci representation zeta from $8a_n=(2n-1)^2+7$, compute its Euler/Dirichlet decomposition over split primes $p\equiv1,2,4\pmod7$, and test for a $D=-7$ Hecke-character analogue of the Berggren closed form.

7. **Exact leg zeta residues and divisor-problem comparison.** Corpus proves only abscissa 1 for $Z_a,Z_b$; use our closed forms $Z_a(s)=\frac12(\frac{1-2^{-s}}{1+2^{-s}}\frac{\zeta(s)^2}{\zeta(2s)}-1)$ and $Z_b(s)=2^{-2s}\zeta(s)^2/((1+2^{-s})\zeta(2s))$ (both double poles at $s=1$, leading $1/\pi^2$) to derive second-order counting asymptotics (e.g. even-leg count with $\log H$), compare with gem 3's Remark 7.7, and connect error terms to double zeros/zeros of $\zeta$ and $L(\chi_4)$.

8. **$E_8$ theta / divisor-power Hecke convolution meets Witten zeta.** Use gem 8's universal $\sigma_s$ convolution and $E_8$ theta ($\theta_{E_8}=E_4=1+240\sum\sigma_3 q^n$) as a worked root-system/Witten test: compute the Witten zeta's Dirichlet series against the universal leading residue theorem for $E_8$ ($r=8,h=30$), and seek exact rational special values/Hecke-eigenform factorizations analogous to our $B_2$ rational $Z_\Delta(2k)$.

9. **Tropicalize the exact Euler product and test tropical zeros.** Tropicalize our closed form $Z(s)$ and angle twists (valuations of $\zeta,L(\chi_4),(1+2^{-s}),\zeta(2s)$) or work with min-plus Satake/tropical Berggren docs (gems 12, 15; `Papers/tropical_satake_*.md`). Define tropical pole/zero breakpoints and compare with prime support $p\equiv1\pmod4$ and the min-plus eigenvalue descriptions; check whether tropical breakpoints yield a computable “tropical explicit formula” for hypotenuse counting.

10. **Isolate the prime-hypotenuse zeta and connect to newform-count / factoring boundaries.** Take the Euler transform of our exact $Z(s)$ (known rational/zeta/L factors) to express $\sum_{p\equiv1\bmod4}p^{-s}$ and prime-hypotenuse contributions exactly; compare with the prime-ideal zeta natural-boundary paper and with gem 14's newform-count/Gu–Martin boundary (which modular form counts remain hard). Use CM newforms from Direction 3 to compute explicit local factors and see whether any newform-count pieces become accessible from our tree zeta data (expected: no factoring breakthrough, but a clean test of the Gu–Martin oracle boundary).

## 6. Quality, `sorry`, and retraction status

- **Generated layer (`Papers/`, `Articles/`) is not a proof corpus.** `README.md` describes Aether: Aristotle generates Phase-A proofs, an "Adversarial Judge" scores non-triviality/completeness/novelty, low-scoring results are salvaged/discarded, Phase-B packages articles/papers. Titles/abstracts often claim "machine-verified in Lean 4 with no `sorry`", and 1,044 `.md` files contain the word `sorry` (mostly boilerplate "0 sorry"); however only `Catalog/**/*.lean` are actual kernel artifacts, and `Papers/` files duplicate each other heavily. Treat generated papers as leads: verified gems 5 (CM newform evidence) and 15 (prime support) are plausible but should be independently checked before formal citation.
- **Hand-maintained campaign layer is unusually honest but heavily retracted.** `Catalog/Cryptography/FactoringBarriers/RESEARCH.md` executive summary says "41 Lean theorems, 0 `sorry`, 0 `axiom` ... exact and are not retracted", while also stating "A factoring method. Zero, in 32 rounds", "16 quantitative claims were retracted", and documenting phantom citations. `factor-scratch/FANOUT_BRIEF.md` codifies verification rules (ground-truth multiplication, negative controls, fixed seeds, cite only fetched URLs, "vacuous evidence" at small factors) and notes prior rounds produced "confidently wrong published numbers". `Catalog/.../Round55_ClassGroupWrongReason.md` explicitly retracts the old class-group smoothness closure reason and four phantom citations. `STATE.md`/`GRAVEYARD.md`/`VICTORY_LOG.md` record validated numerical results with controls alongside closed hypotheses.
- **Internal contradictions to respect.** `Papers/research_l_function_connections.md` claims a shell-sum abscissa using an empirical growth factor (e.g. $\log3/\log2\approx1.585$ or pressure zero $\approx1.27$), while gems 3–4 prove the true height-graded abscissa is 1 and identify the shell heuristic as wrong. Prefer the later Berggren zeta papers and treat the earlier transfer-operator paper as a methodological lead only. Similarly `Papers/research_pythagorean_prime_distribution...` is support-level only ("does not resolve exact multiplicities $A(n)$"), not the full closed form.
- **Bottom line for `newmath`:** the user's corpus has already conjectured/partially proved the qualitative Berggren-zeta story (abscissa 1, $N(H)\sim H/(2\pi)$, prime support, Epstein/$\zeta L(\chi_4)$ heuristic, boundary Hecke degeneracy), and has generated CM-newform and Witten-residue leads. Our genuinely new leverage is the **exact closed form and Euler factors**, **zero-explicit formula at $\rho/2$**, **class-group-character ladder**, **Witten $B_2/G_2$ area identities**, and **angle-twist–CM-newform matching**; frame these as proofs/refinements of the corpus's open directions rather than as isolated discoveries.
