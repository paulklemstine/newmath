# Round 9 — novelty audit, ranking, and recommended headline

**Date:** 2026-12-30. **Author:** research-strategist/referee subagent.
**Scope:** web novelty audit (arXiv, LMFDB, search engines) of the five candidate claims, plus a priority/headline recommendation.
**Bottom line:** the `X^{1/3}` second term is **classical** (Lambek–Moser 1955; Wild 1955; exact constant in Zhai 2002) and must not be sold as new. The strongest genuinely new-looking statement is the **quarter-scaled-zero explicit formula and RH-conditional error `O(X^{1/8+ε})`** for the area count, with the area=Witten-B₂ identity as proof engine. The CM-newform and class-group results are supporting sections, not the headline.

---

## 0. Executive verdict

1. **Do not headline `X^{1/3}`.** Wild (1955) proved `P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/4}\log X)`; Zhai (2002) prints the exact `c'` matching ours.
2. **The Witten-B₂ identity is not in the searched literature**, but it is a three-line change of variables from the dimension formula already used by Nayak–Meher–Rout (2025). Novelty is the bridge and its consequences, not a new L-function.
3. **The sharp new consequence is the error term.** Since `1/ζ(4s)` puts poles at `s=ρ/4` (`Re=1/8` under RH, **not** `1/4`), Perron plus known moderate growth of Witten zetas gives `P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/8+ε})` under RH. This improves the best published RH exponent `127/616≈0.206` (Zhai 2002) to `1/8=0.125`; I found no prior statement.
4. **Ranking:** (1) area/Witten + quarter zeros/RH error; (2) explicit CM-newform tree dictionary; (3) class-group character theorem; (4) half-scaled zeros for hypotenuse; (5) Lean artifact.
5. **Honest scale:** not a paradigm shift; potentially a strong, sharp conditional note with wide appeal. If the 2026 RH/GRH claim is confirmed, the condition disappears and this becomes an unconditional sharp error theorem for a 70-year-old problem.

---

## 1. Novelty audit table (URLs and evidence status)

Legend: **[V]** verified abstract/full text or direct data; **[S]** search snippet only; **[N]** no relevant hit in searches performed 2026-12-30.

| # | Claim | Closest prior art / URL | Evidence and verdict |
|---|---|---|---|
| a1 | `Z_Δ(s)=ξ_{B₂}(s)/((1+2^{-2s})ζ(4s))` | [NMR25](https://arxiv.org/abs/2509.17873) eq. (2.2) is the same `ξ_{B₂}` sum; [Au24](https://arxiv.org/abs/2412.17196); [Matuzas 2608.17815](https://arxiv.org/abs/2608.17815) | **[V] prior art for Witten side, [N] for Pythagorean-area packaging.** Elementary repackaging; new only as explicit bridge. |
| a2 | `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138`, `Z_Δ(6)=...` | No hit for the rationals; follows from `ξ_{B₂}(2)=π^8/8400` and Witten/Zagier. | **[N] for exact values.** New as evaluations of the area series; routine corollary, good hook but not a theorem to lead with. |
| a3 | second main term `X^{1/3}` and `c'` | [Lambek–Moser 1955](https://msp.org/pjm/1955/5-1/pjm-v5-n1-p07-p.pdf); [Wild 1955](https://msp.org/pjm/1955/5-1/pjm-v5-n1-p08-p.pdf), DOI [10.2140/pjm.1955.5.85](https://doi.org/10.2140/pjm.1955.5.85); [Zhai 2002](https://impan.pl/shop/en/publication/transaction/download/product/83882), Acta Arith. 105, 387–403 | **[V] NOT NEW.** Wild proves the second term; Zhai (1.2) gives exactly `c'=|ζ(1/3)|(1+2^{-1/3})/[ζ(4/3)(1+4^{-1/3})]`. Only the Witten derivation is new. |
| a4 | poles at quarter-scaled zeros `s=ρ/4` | Consequence of our quotient; no Pythagorean hit. [Matuzas 2608.16363](https://arxiv.org/abs/2608.16363) classifies Witten poles, not this quotient. | **[N]**; new explicit observation. Under RH `Re(ρ/4)=1/8`, **not** `1/4` (corrects a sentence in `round8/connections.md`). |
| a5 | RH-conditional `O(X^{1/8+ε})` | [Zhai 2002](https://impan.pl/shop/en/publication/transaction/download/product/83882): `R(X)=O(X^{127/616}\log^{963/308}X)` under RH; [Müller–Nowak–Menzer 1988](https://labmath.uqam.ca/~annales/volumes/12-2/PDF/263-273.pdf) earlier `127/560`; older work `5/22`. | **[N]**; **strongest new claim.** No hit for `1/8`. Needs contour lemma written; see §4. |
| b1 | `Θ_4=4f_{4.5.b.a}`, `Θ_6=6f_{3.7.b.a}` | LMFDB [4.5.b.a](https://lmfdb.org/ModularForm/GL2/Q/holomorphic/4/5/b/a/), [3.7.b.a](https://lmfdb.org/ModularForm/GL2/Q/holomorphic/3/7/b/a/); Hecke theta series/CM classical; Walton (1949) on Gaussian theta (cited in `round9/cm-newforms.md`); [arXiv:1111.0572](https://arxiv.org/abs/1111.0572) | **[V] forms exist and are CM; [N] for tree dictionary.** Conceptually classical Hecke theory; new explicit combinatorial packaging and LMFDB labels. |
| b2 | tree angle series=`½(L(u+k/2,f_k)/((1+εp^{-u})ζ(2u))−1)` | Same as b1; `round9/cm-newforms.md` verifies coefficients. | **New explicit identity, but standard unit/orbit bookkeeping.** Not headline alone. |
| c1 | `P_K=(w_K/(h_K ζ(2s)))Σ_χ L_K(s,χ)` | No exact general hit. h=1 `D_{O_K}^{pr}=ζ_K/ζ(2s)` appears in [Baake 2017](https://arxiv.org/pdf/1709.07317v1) §5 and a course note found by search ([openmaths](https://openmaths.org/courses/NT-DIRL/NT-DIRL-10.html), snippet only). | **[N] as stated; moderate folklore risk.** Proof is five-line orthogonality + local factors. Publish as proposition/appendix. |
| c2 | residue `12/(π√|D|)` independent of `h,w` | Immediate from analytic class number formula + c1; no hit for packaging. | **New corollary, very cheap.** Cute, not deep. |
| c3 | `D=-47 (h=5)` ↔ weight-1 form `47.1.b.a` | LMFDB [47.1.b.a](https://lmfdb.org/ModularForm/GL2/Q/holomorphic/47/1/b/a); class field theory/Artin induction; [Horawa](https://arxiv.org/abs/2009.14400) prints its q-expansion. | **[V] identity of the form is classical.** Explicit match with class-group characters is a check, not a new form. |
| d | half-scaled zeros for hypotenuse count | From `Z=ζL(χ₄)/((1+2^{-s})ζ(2s))`; related explicit formulae for sums of two squares in [Gorodetsky](https://arxiv.org/abs/2111.12662) (different object/weight). | **Likely new explicit formula, modest.** `O(X^{1/4+ε})` under RH; standard Perron exercise; weaker than a5. |
| e | Lean `berggren_closed_form` | Local `lean/berggren-zeta/`; no online hit for the name/theorem. Mathlib has Pythagorean triples but not this zeta. | **[N] online; genuine artifact.** Formalizes arithmetic series `T=2Z+1`, **not** the tree-node equality nor analytic continuation. Credibility layer, not mathematical novelty. |

**Search notes.** Queries included `"area" "Witten zeta" Pythagorean`, `"Dirichlet series" areas primitive Pythagorean triples`, `"Pythagorean triples" "Witten" zeta`, `"1/34" Pythagorean`, `"1437/1859138"`, `"m^4-6m^2n^2+n^4" theta series`, `"4.5.b.a" theta series`, `"primitive principal ideals" "zeta(2s)"`, `"visible lattice points" "imaginary quadratic"`, `"explicit formula" "primitive Pythagorean triangles"`, and `"berggren_closed_form" Lean`. Results were noisy; a missing hit is not proof of absence. I read Wild (1955), Lambek–Moser (1955), Zhai (2002), and Müller–Nowak–Menzer (1988) directly; these are the decisive prior-art checks.

---

## 2. Detailed calibration of the risky claims

**2.1 Area = Witten B₂ (a1/a2).** Verified: `A_all(s)=Σ_{m,n≥1}[mn(m+n)(m+2n)]^{-s}=ξ_{B₂}(s)` (normalized via `K_{B₂}=6`); `Z_Δ=A_all/((1+2^{-2s})ζ(4s))`; seed sums match at `s=2,3`; residues at `1/2,1/3` match Au/Matuzas; `Z_Δ(2)=1/34`, `Z_Δ(4)=1437/1859138` to 26+ digits. Not found: the Pythagorean-area interpretation of the quotient. [NMR25](https://arxiv.org/abs/2509.17873) studies the same `A_all` without Pythagorean triples/areas and has a **numerically wrong `K`** plus a factor-3 slip in Prop. 2.4 (`round9/witten-so5.md`; direct count to `10^13` confirms the true coefficient). Do not rely on their `K`. Novelty verdict: new explicit identity, elementary to prove; its analytic consequences are not elementary because they invoke deep Witten-zeta continuation.

**2.2 Second pole `X^{1/3}` (a3).** **Not new.** Wild (1955) proves the second term; Zhai (2002) gives exact `c'=0.297461552981...`, matching our pole computation. Only new content: the pole at `s=1/3` is also Witten's second pole (`q₂=1/3`, Matuzas 2026; Au's rank-two table). Any abstract claiming a “new second main term” would be rejected immediately; cite Lambek–Moser–Wild–Zhai and move on.

**2.3 Quarter-scaled zeros and `O(X^{1/8+ε})` (a4/a5).** `1/ζ(4s)` has poles at `s=ρ/4`; under RH `ρ=1/2+iγ`, so `s=1/8+iγ/4`. Numerically visible: `round9/witten-so5.md` reports `RMS(residual)/X^{1/8}≈0.40–0.47` over `10^8–10^{13}`, ruling out an `X^{1/4}` residual. **Prior art:** no hit; classical authors work with lattice-point error terms (Wild/Zhai/Müller–Nowak–Menzer), not Witten continuation. Improvement `0.206→0.125` is too large to be a routine consequence of their methods. **Proof gap:** explicit formula is numerically verified, not written as contour shift. Needs: (i) meromorphic continuation and moderate vertical growth of `A_all` (known; [Au24](https://arxiv.org/abs/2412.17196) Prop. 3.3, [KMT book]); (ii) pole list of `A_all` (`1/2`, `1/3`, and `k/3`, `k≤1`, `k≡1,5 mod 6`); (iii) polynomial bound for `1/ζ(4s)` on `Re s=1/8+ε` under RH; (iv) Perron with symmetric truncation. A few pages, not a new theory.

**2.4 CM newform dictionary (b1/b2).** Forms and Hecke-theta mechanism are classical (Hecke, Shimura; Walton 1949; LMFDB). `round9/cm-newforms.md` verifies `Θ_k=w_K f_k` for `k=4,6,8,12,16,18` and proves the tree dictionary. **Verdict:** attractive explicit dictionary and formalization target; not the discovery of a newform. Section/companion, not headline.

**2.5 Class-group theorem (c1–c3).** h=1 (`P_K=w_K ζ_K/ζ(2s)`) is standard primitive-ideal zeta bookkeeping (Baake 2017 §5; course notes). The character sum is the obvious orthogonality extension; no exact statement found, but a referee may call it folklore. `Res P_K=12/(π√|D|)` is an immediate class-number-formula corollary. `47.1.b.a` is a known weight-1 dihedral form; matching it to `D=-47` class-group characters is class field theory. Keep as clean corollary/check.

**2.6 Half-scaled zeros (d) and Lean (e).** **d:** explicit formula for hypotenuse count follows from the known closed form + Perron; `O(X^{1/4+ε})` under RH is plausible/new as stated but much less striking than `1/8`. Useful warm-up section. **e:** local build and axioms reported in `round7/EXECUTION_REPORT.md`; no online match. Formal theorem is the arithmetic Euler-product identity, not the tree-node sum and not the area theorem. Say so explicitly.

---

## 3. Ranking

| Rank | Candidate | (i) Novelty | (ii) Rigor/defensibility | (iii) Ease to finish | (iv) Fame potential |
|---:|---|---|---|---|---|
| 1 | **Area Witten identity + quarter-zero formula + RH `O(X^{1/8+ε})`** | High for consequence; medium for identity | High once contour lemma written; ingredients cited | 3–5 days proof + 3 days paper | **Highest**: Riemann zeros, 70-year-old error problem, `1/34`, Witten/so(5) |
| 2 | **CM-newform tree dictionary** (`4.5.b.a`, `3.7.b.a`) | Low–medium (mechanism classical) | Very high; exact coefficients verified | 1–2 days | Medium: LMFDB/Langlands audience; good section |
| 3 | **Class-group theorem + h=5 match** | Medium (folklore risk) | High; five-line proof, checks to h=4/5 | 2 days | Medium-low: class number/Langlands flavor |
| 4 | **Half-scaled zeros for hypotenuse** | Medium-low | High; standard Perron | 2 days | Low-medium; overshadowed by area result |
| 5 | **Lean `berggren_closed_form`** | Low mathematically, high as artifact | High (sorry-free, standard axioms) | Done; package/DOI 1 day | Low alone; credibility multiplier |

**Strategic grouping.** Write **one focused paper** titled/abstracted around the area result, with newform and class-group identities as a final “supporting dictionaries” section (or two short appendices). Keeps headline crisp while preserving the Rosetta-stone appeal. Do not submit the nine-result omnibus draft as-is: it buries the sharp theorem and repeats classical claims.

---

## 4. Recommended headline

### Title
**Quarter-scaled Riemann zeros and the error term for primitive Pythagorean areas**

### Abstract (≈150 words)
Let `P(X)` count primitive Pythagorean triangles of area at most `X`. We identify the area Dirichlet series `Z_Δ(s)=Σ [mn(m²−n²)]^{-s}` with the primitive, parity-filtered normalized Witten zeta function of root system `B₂`: `Z_Δ(s)=ξ_{B₂}(s)/((1+2^{-2s})ζ(4s))`. Witten's volume formula gives `Z_Δ(2k)∈ℚ`, including `Z_Δ(2)=1/34` and `Z_Δ(4)=1437/1859138`. The poles at `1/2` and `1/3` recover the classical Lambek–Moser–Wild expansion `cX^{1/2}−c'X^{1/3}`. The identity supplies meromorphic continuation and the full pole classification: `1/2`, `1/3`, quarter-scaled zeros, and log-periodic points. The new feature is `1/ζ(4s)`: its poles lie at `s=ρ/4` for zeros `ρ` of `ζ`, giving an explicit formula for the counting error. Under RH this yields `P(X)=cX^{1/2}−c'X^{1/3}+O(X^{1/8+ε})`, improving the previous RH exponent `127/616`. As supporting applications, angle-twisted tree series are explicit CM newforms `4.5.b.a` and `3.7.b.a`, and primitive-element zetas decompose over class-group characters.

### Five-line “what is new”
1. An exact Pythagorean-area ↔ Witten-`B₂` identity with the correct primitive/parity factor.
2. An explicit formula whose oscillations are Riemann zeros at **quarter scale** `ρ/4`.
3. The RH-conditional error `O(X^{1/8+ε})` (sharp up to `ε`), improving `127/616` to `1/8`.
4. New exact area values `1/34`, `1437/1859138`, … (routine from Witten, but new for this series).
5. Supporting explicit dictionaries: `Θ_4=4f_{4.5.b.a}`, `Θ_6=6f_{3.7.b.a}`; and `P_K=(w_K/(h_K ζ(2s)))Σ_χ L_K(s,χ)` with `Res P_K=12/(π√|D|)`.

### Exact theorems and proof pointers

**Theorem 1 (area zeta).** For `Re s>1`, `Z_Δ(s):=Σ_{m>n>0,(m,n)=1,m+n odd}[mn(m²−n²)]^{-s}=A(s)/[(1+2^{-2s})ζ(4s)]`, where `A(s)=Σ_{m,n≥1}[mn(m+n)(m+2n)]^{-s}=ξ_{B₂}(s)` and `ζ_{so(5)}=6^s A`. *Proof:* set `d=m−n` (odd), `gcd(d,n)=1`; Möbius-invert over odd `g`; `Δ(2e,n)=4Δ(e,n)`; `A_odd=(1−2^{-2s})A_all`; simplify `(1−2^{-2s})/((1−2^{-4s})ζ(4s))`.

**Theorem 2 (classical expansion).** With `c=Γ(1/4)^2/(√2 π^{5/2})` and `c'=|ζ(1/3)|(1+2^{-1/3})/[ζ(4/3)(1+2^{-2/3})]`, `P(X)=cX^{1/2}−c'X^{1/3}+R(X)`. *Proof:* residues of `Z_Δ` at `1/2` (`c/2`) and `1/3` (`−c'/3`); second residue via `Res_{1/3}A=ζ(1/3)(1+2^{-1/3})/3` (Au Cor. 5.2; Matuzas 2608.16363 App. C). **Classical**; cite Lambek–Moser/Wild/Zhai. Remark: [NMR25]'s printed `K` and Prop. 2.4 residue are inconsistent with this exact value.

**Theorem 3 (explicit formula; to be written rigorously).** Under simple-zero/non-cancellation caveats, in a symmetric truncation, `P(X)=cX^{1/2}−c'X^{1/3}+Σ_ρ [A(ρ/4)/(ζ'(ρ)ρ(1+2^{-ρ/2}))]X^{ρ/4}+Σ_m [A(iτ_m)/(2ln2·ζ(4iτ_m)·iτ_m)]X^{iτ_m}+O(X^{-1/3})`, with `τ_m=π(2m+1)/(2ln2)`. *Proof:* Perron; residues at `ρ/4`; `1+2^{-2s}=0` gives bounded log-periodic terms; poles with `Re s≤−1/3` give the remainder.

**Theorem 4 (main new bound).** Assume RH. For every `ε>0`, `P(X)=cX^{1/2}−c'X^{1/3}+O(X^{1/8+ε})`. *Proof:* shift Perron contour to `Re s=1/8+ε`; under RH `ζ(4s)` has no zeros there, so only `1/2` and `1/3` contribute; `A` is meromorphic with moderate growth (Au 2024 Prop. 3.3; KMT), and `1/ζ` has polynomial bounds on `Re s≥1/2+δ`; absorb the `1+2^{-2s}` zero-free line.

**Theorem 5 (supporting newform dictionary).** For `k∈w_Kℤ`, let `Θ_k=Σ_{z∈O_K} Re(z^k)q^{N(z)}`. Then `Θ_k=w_K f_k`, where `f_k` is the unique normalized CM newform of weight `k+1`, level `|D_K|`, character `χ_{D_K}`; in particular `Θ_4=4f_{4.5.b.a}`, `Θ_6=6f_{3.7.b.a}`. Equivalently `Σ_w cos(kθ_w)N_w^{-u}=½(L(u+k/2,f_k)/((1+ε_k p^{-u})ζ(2u))−1)` (`p=2, ε_k=(-1)^{k/4}`; `p=3, ε_k=(-1)^{k/6}`). *Proof:* Hecke theta theorem + unit/orbit decomposition (`round9/cm-newforms.md`).

**Theorem 6 (supporting class-group identity).** For every imaginary quadratic `K`, `P_K(s)=(w_K/(h_Kζ(2s)))Σ_{χ∈Cl(K)^∨}L_K(s,χ)` and `Res_{s=1}P_K=12/(π√|D_K|)`. *Proof:* class-group orthogonality; split/inert/ramified local factors; analytic class number formula. At `D=-47` the two nontrivial characters match the two embeddings of `47.1.b.a`.

---

## 5. Referee objections and responses

1. **“`X^{1/3}` is old.”** Agreed; cite Lambek–Moser/Wild/Zhai and present it only as recovery of the classical expansion; new theorem is quarter-scale formula/`1/8` bound.
2. **“Witten identity is a trivial change of variables.”** Identity is elementary, but it supplies analytic continuation and pole classification absent from Pythagorean literature; emphasize the consequence, not the algebra.
3. **“A conditional theorem is not a solution.”** It is a sharp RH-conditional theorem; explicit formula is meaningful without RH. If the 2026 RH/GRH claim is confirmed, the condition drops.
4. **“You have not proved contour shift or vertical growth.”** Provide lemma with citations: Witten zeta moderate growth (Au 2024 Prop. 3.3; KMT), pole list (Au; Matuzas), standard RH bound for `1/ζ` on `Re=1/2+δ`; write Perron truncation explicitly.
5. **“Why do zeros not cancel?”** For `O(X^{1/8+ε})`, cancellation only helps; for displayed zero sum, state simple zeros/non-cancellation or give smoothed version.
6. **“There are other poles.”** `A` has only `1/2`, `1/3`, and `k/3` (`k≤1`, `k≡1,5 mod 6`); `1+2^{-2s}` vanishes only on `Re=0`; `1/ζ(4s)` has a zero at `s=1/4`. No other poles in `Re>1/8` under RH.
7. **“[NMR25] says `K=-8.337`.”** Their `K` is numerically inconsistent with their own residue formula and direct counts; correct raw coefficient is `-3.172541...`, and our `c'` matches Wild/Zhai. Put check in a footnote; do not build on their `K`.
8. **“`4.5.b.a` is classical.”** Agreed; claim only explicit tree/theta dictionary and ramified-prime packaging; keep as supported section.
9. **“`P_K` is folklore.”** Possibly; phrase as elementary proposition. Value is uniform residue and explicit `h=5` illustration, not deep novelty.
10. **“Lean theorem is not the tree theorem.”** State exactly: formalizes arithmetic Euler-product identity `T=2Z+1`; tree bijection and analytic continuation not yet formalized.
11. **“Could `O(X^{1/8})` already be known?”** No hit found; classical best RH exponent is `0.206`. Ask an expert before posting; cite search date and invite priority correction.

---

## 6. Literature-claim risk (task 4, consolidated)

- **Witten B₂ identity for area series:** no prior statement found. The same sum is in [NMR25](https://arxiv.org/abs/2509.17873) and Witten-zeta papers, so the *object* is known; the Pythagorean interpretation and primitive quotient are not. **Risk: low–moderate.**
- **Class-group character decomposition `P_K`:** not found exactly; h=1 version standard ([Baake 2017](https://arxiv.org/pdf/1709.07317v1) §5; course notes), and a referee may regard general case as folklore. **Risk: moderate.** Keep as proposition; not main theorem.
- **Angle twist = CM newform:** `Θ_k=w_K f_k` is classical Hecke theory (Walton 1949 Gaussian case; LMFDB). Tree dictionary is new explicit packaging. **Risk: high if oversold, low if framed as explicit dictionary.**
- **Second main term `X^{1/3}`:** **definitely known** (Wild 1955, Zhai 2002). Remove from all novelty claims.
- **Quarter zeros / `O(X^{1/8})`:** no prior hit; strongest novel claim; main risk is unverified proof gap, not priority. **Verify contour lemma before posting.**

---

## 7. Two-week priority plan

**Days 1–2: close the proof and audit.**
- Write the Perron/contour lemma for Theorem 4 in full (`1/ζ(4s)` growth under RH; cite moderate growth; handle `1+2^{-2s}` and noninteger `X`; state smoothed/symmetric version).
- Double-check pole list and residues against Au (2024), Matuzas (2607/2608), and direct counts; reproduce `K_true=-3.172541...` and `c'=0.29746155...`.
- Add short numerical table (`round9/witten-so5.md` has `X≤10^{13}` and residual RMS); rerun from a clean script and record commit hash.

**Days 3–5: write the focused note (8–10 pages).**
- Title/abstract as §4; sections: introduction (honest prior-art paragraph), identity, classical expansion, quarter-zero theorem, numerical checks, supporting newform/class-group dictionaries, appendix on 2509 `K` discrepancy and Lean artifact.
- Add explicit references/URLs, especially Wild/Zhai and all 2025/26 preprints with “preprint” labels (Matuzas discloses AI assistance; do not present as peer-reviewed).
- Ask one or two number theorists to read the contour argument (at minimum a skeptical internal audit).

**Days 6–7: package and post.**
- Tag Lean build, attach `#print axioms` output, publish Lean + numerics repos with Zenodo DOI; make a `paper/` PDF source tarball.
- Post to arXiv `math.NT` **as soon as the contour lemma checks** (title above), with a short announcement to experts in Witten zetas (Au, Matsumoto/Tsumura, Matuzas) and Pythagorean counting (Zhai, Nowak). Note date/priority in abstract comments if appropriate.
- Watch the 2026 RH/GRH claim: if accepted, revise abstract to unconditional and issue v2 quickly.

**Week 2: journal and follow-up.**
- Submit to a solid journal (Acta Arithmetica, Proc. AMS, or Int. J. Number Theory); if theorem is confirmed, consider a stronger venue.
- Split newform/class-group material into a second note only if referees ask; otherwise keep as appendices to preserve Rosetta appeal.
- Formalize tree↔arithmetic coefficient link and area identity in Lean (catalog already has Witten leading residue and Berggren seeds); do not claim until it builds.

---

## 8. Honest assessment

This is **not** a “famous breakthrough” in the sense of proving RH, BSD, or new Langlands functoriality. It is a genuinely attractive, sharp, short theorem **if** Theorem 4 is written correctly: a 70-year-old error-term problem gets a new analytic explanation via Witten's B₂ zeta, with explicit quarter-scaled Riemann zeros and a jump from `0.206` to `0.125` under RH. That is strong enough to be a real research note and could attract attention beyond Pythagorean triangles. `1/34` is a memorable hook; Witten/Riemann-zero language is timely; newform/class-group sections broaden the audience. Without Theorem 4, the workspace is only a solid small note with several classical mechanisms repackaged. Priority risk is real because once the Witten identity is seen, the contour argument is not long. **Verify, write, post early, and leave the classical `X^{1/3}` claim to Wild and Zhai.**
