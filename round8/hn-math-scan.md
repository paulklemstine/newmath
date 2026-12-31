# Hacker News Math / Crypto / Formalization Scan — Round 8

Scan date: 2026-12-30. All scores, comment counts, IDs and repo stars below are from the live Algolia HN API and GitHub REST API (not recalled or inferred). Linked pages were fetched directly where noted.

## 1. Method

- **API:** `https://hn.algolia.com/api/v1/search` and `/search_by_date?query=...&tags=story&numericFilters=created_at_i>1704067200` (date range 2024-01-01 → 2026-12-30). Show HN used `tags=show_hn`. Thread reactions read via `/api/v1/items/{id}`.
- **Core queries (18):** `mathematics`, `math`, `number theory`, `pythagorean`, `prime numbers`, `Riemann`, `Lean`, `Lean4`, `mathlib`, `formal verification math`, `elliptic curve`, `factoring`, `RSA`, `cryptography`, `hash function`, `prime sieve`, `collatz`, `zeta function`. These yielded **324 unique stories with ≥20 points**.
- **Niche queries (30):** `pythagorean triples`, `collatz`, `prime sieve`, `hash function`, `elliptic curve`, `elliptic curve cryptography`, `discrete log`, `integer factorization`, `factorization`, `mathlib`, `Lean4`, `formalized mathematics`, `zeta function`, `RSA`, `preimage`, `hash collision`, `SHA-256`, `SHA-1`, `proof assistant`, `theorem prover`, `Goldbach`, `lattice cryptography`, `factoring in P`, `P vs NP`, `twin prime`, `prime gap`, `Langlands`, `ABC conjecture`, `Lean theorem`, `math breakthrough`.
- **Show HN:** 14 math/crypto queries (`math`, `mathematics`, `pythagorean`, `prime`, `number theory`, `cryptography`, `hash`, `elliptic curve`, `factoring`, `Lean`, `formal proof`, `theorem`, `collatz`, `zeta`); 188 unique Show HN stories ≥5 points reviewed.
- **Deep reads:** 16 URLs fetched (Pythagorean tree, kzoacn/math + ECDLP directory, Cogentic, ecdlp.live + how-it-works, P-256 obituary, grh-lean, anneal, hash-prospector, RSA-260 and RSA-896 write-ups, openai/math, constantterm/gln, anthropics/fermats-last-theorem, mathlib4); repo metadata from GitHub API.

## 2. Top HN Stories / Repos (title, link, points/comments, why interesting)

| Title | Link | Pts / Cmts | Why interesting |
|---|---|---|---|
| Levent Alpöge claims proof of the Generalized Riemann Hypothesis [pdf] | https://alpo.ge/remark.pdf · [HN](https://news.ycombinator.com/item?id=50574968) | 2935 / 2128 | Largest math story of the window; Lean formalization linked in footnote. Thread: "insane if true" vs. concern about unreadable machine proofs. |
| Lean verification of the Riemann Hypothesis | https://leanprover-community.github.io/blog/posts/riemann-hypothesis/ · [HN](https://news.ycombinator.com/item?id=50589618) | 1252 / 1061 | Companion verification post; comments debate whether "verified" = "understood". |
| Joint statement from Anthropic and OpenAI on recent advances in cryptography | https://www.anthropic.com/news/joint-statement-cryptography · [HN](https://news.ycombinator.com/item?id=50775641) | 1262 / 840 | Vague joint lab statement; commenters call it marketing/FUD, note no paper or specifics. |
| Initial Assessment of Anthropic's Findings on Lattice Cryptography | https://cirg.org/statements/1/ · [HN](https://news.ycombinator.com/item?id=50707834) | 815 / 440 | Independent assessment: no classical improvement against mainstream lattice schemes; "galactic algorithm" reaction. |
| Anneal – Formal verification for Rust programs in Lean 4 | https://github.com/google/anneal · [HN](https://news.ycombinator.com/item?id=50818064) | 775 / 221 | Google's Rust→MIR→Lean 4 verifier; small audited TCB, proof receipts, alpha quality. |
| The abc conjecture [OpenAI preprint] | https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/paper.pdf · [HN](https://news.ycombinator.com/item?id=50867875) | 635 / 602 | Part of OpenAI's 764-manuscript math dump; heavily discussed and contested for verification/credit. |
| Much shorter version of GRH Lean verification from Anthropic | https://github.com/lsernau/grh-lean · [HN](https://news.ycombinator.com/item?id=50648050) | 572 / 370 | 76k-line compact / 300k-line readable Lean proof; README says machine-checked only, no human read-through, no paper. |
| Rumors swirling that labs might have cracked Factoring in P | https://www.reddit.com/r/singularity/comments/1y59ef1/ · [HN](https://news.ycombinator.com/item?id=50643065) | 520 / 384 | Unsubstantiated rumor; thread cites RSA-896 compute work and asks about "galactic" algorithms. |
| Google releases Cogentic papers on integer factorization, discrete logs and more | https://github.com/google-research/google-research/tree/master/cogentic_research_papers · [HN](https://news.ycombinator.com/item?id=50642086) | 517 / 375 | Multi-agent proof-discovery output (Cogentic, Gemini 4 Argon); unconditional factorization L_N[1/3,O(1)], fixed-char discrete log. |
| I've factored the RSA keys of a Certificate Authority from the 90s | https://mcpherrin.ca/2026/09/07/rsa.html · [HN](https://news.ycombinator.com/item?id=49604637) | 514 / 129 | Weak/old CA key factoring, not a general RSA break; practical key-hygiene lesson. |
| Anonymous Lean proof of resolution of singularities | https://www.math.ias.edu/~bhatt/resolutions/index.html · [HN](https://news.ycombinator.com/item?id=50790089) | 513 / 387 | 60-year-old open problem (Hironaka Fields Medal for restricted case); comment notes 4.5M lines and anonymous authorship. |
| P-256, Workhorse Elliptic Curve, Dies at 29 | https://www.int08h.com/post/p-256-obituary/ · [HN](https://news.ycombinator.com/item?id=50794739) | 500 / 181 | Satirical obituary after the ECDLP scare; explicitly says "no official paper has been published". |
| The rank conjecture of Birch and Swinnerton-Dyer for elliptic curves over Q | https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture · [HN](https://news.ycombinator.com/item?id=50972208) | 388 / 301 | Major number-theory claim in the same AI-math wave; another preprint for experts to digest. |
| Elliptic Curve Discrete Logarithms in L[1/2] Time | https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026 · [HN](https://news.ycombinator.com/item?id=50914594) | 314 / 150 | Kaiyi Zhang/Tsinghua, primarily AI-generated; Lean-checked machine for unspecified c; quantitative √12 bound not end-to-end verified. |
| Show HN: Woxi – Open-source Mathematica / Wolfram Language reimplementation | https://woxi.ad-si.com · [HN](https://news.ycombinator.com/item?id=49270040) | 314 / 46 | Open-source symbolic-computation engine, Show HN hit. |
| How fast can you break an elliptic curve? | https://ecdlp.live/ · [HN](https://news.ycombinator.com/item?id=50785772) | 302 / 89 | Daily ECDLP key-recovery leaderboard/challenges (18 prime curves, 18 pairing-friendly, 13 vault); derived from drand via RFC 9380. |
| Automated integer hash function discovery | https://github.com/skeeto/hash-prospector · [HN](https://news.ycombinator.com/item?id=40261681) | 272 / 42 | Constructive hash-function search: finds lowbias32/triple32 and explicit inverses. |
| A binary tree of all Pythagorean triples | https://richardt.io/stereo_stern/ · [HN](https://news.ycombinator.com/item?id=42201936) | 181 / 19 | Stereographic projection of Stern–Brocot tree → ordered binary tree of Pythagorean triples; directly relevant to (a). |
| Show HN: Formalizing Principia Mathematica using Lean | https://github.com/ndrwnaguib/principia · [HN](https://news.ycombinator.com/item?id=43797256) | 188 / 34 | Lean formalization of Whitehead/Russell; 144★ GitHub. |
| Factoring RSA 260 | https://cognition.com/blog/factoring-rsa-260 · [HN](https://news.ycombinator.com/item?id=49633534) | 132 / 17 | Real GNFS record on GPUs using Devin; ~13.5 GPU-years (~$400k); RSA-2048 unaffected. |
| Show HN: Prime Number Grid Visualizer | https://enda.sh/primegrid/ · [HN](https://news.ycombinator.com/item?id=44888548) | 140 / 51 | Number-theory visualization. |
| Show HN: Goldbach Conjecture up to 4*10^18+7*10^13 | https://medium.com/@jay_gridbach/grid-computing-shatters-world-record-for-goldbach-conjecture-verification-1ef3dc58a38d · [HN](https://news.ycombinator.com/item?id=43734583) | 244 / 134 | Grid-computing verification record. |
| Show HN: I made a puzzle game that gently introduces my favorite math mysteries | https://www.rahulilango.com/coloring/ · [HN](https://news.ycombinator.com/item?id=40740021) | 1054 / 172 | Top Show HN math item; interactive math-game success story. |
| Fermat's Last Theorem in Lean 4 | https://github.com/anthropics/fermats-last-theorem · [HN](https://news.ycombinator.com/item?id=49568697) | 146 / 31 | Complete machine-checked FLT; 60,475 modules; two independent kernels (Lean + nanoda). |
| What mathematicians should know about the Lean Theorem Prover: reliability & AI | https://terrytao.wordpress.com/2026/10/09/what-mathematicians-should-know-about-the-lean-theorem-proverquestions-of-reliability-and-ai/ · [HN](https://news.ycombinator.com/item?id=50024090) | 210 / 58 | Tao on Lean trust/soundness and AI; useful framing for evaluating Lean-verified claims. |
| Elliptic curve 'murmurations' found with AI | https://www.quantamagazine.org/elliptic-curve-murmurations-found-with-ai-take-flight-20240305/ · [HN](https://news.ycombinator.com/item?id=39604600) | 307 / 36 | 2024 pre-wave AI-for-math result. |

**Also strong (same API fields):**
- `A Deterministic Subexponential-Time Algorithm for the Discrete Logarithm Problem` — 220/95, [HN 50665968](https://news.ycombinator.com/item?id=50665968), https://eprint.iacr.org/2026/3020.pdf
- `Integer Factorization Reduces to Finding Nash Equilibrium` — 138/34, [HN 51028661](https://news.ycombinator.com/item?id=51028661), https://hexagonmath.org/2612.06298v1
- `RSA-896` — 229/90, [HN 49771966](https://news.ycombinator.com/item?id=49771966), https://saweis.net/posts/rsa-896.html
- `A shower thought turned into a Collatz visualization` — 137/26, [HN 44036716](https://news.ycombinator.com/item?id=44036716), https://abstractnonsense.com/collatz/
- `An interactive intro to Elliptic Curve Cryptography` — 142/20, [HN 47214367](https://news.ycombinator.com/item?id=47214367), https://growingswe.com/blog/elliptic-curve-cryptography
- `Lean theorem prover mathlib` — 83/4, [HN 46260128](https://news.ycombinator.com/item?id=46260128), https://github.com/leanprover-community/mathlib4
- `Show HN: Exploring Mathematics with Python` — 268/29, [HN 46327191](https://news.ycombinator.com/item?id=46327191), https://coe.psu.ac.th/ad/explore/
- `Show HN: 48-digit prime numbers every git commit` — 67/54, [HN 46454369](https://news.ycombinator.com/item?id=46454369), https://textonly.github.io/git-prime/
- `Langlands reciprocity for GL_n over number fields and Grand Riemann Hypothesis` — 306/209, [HN 51102377](https://news.ycombinator.com/item?id=51102377), https://github.com/constantterm/gln
- `Claimed Lean Proofs of Langlands Reciprocity, Grand Riemann, etc.` — 149/3, [HN 51103319](https://news.ycombinator.com/item?id=51103319)
- `The extended Riemann hypothesis` — 491/310, [HN 50870672](https://news.ycombinator.com/item?id=50870672), https://math.mit.edu/~drew/erh/
- `Elliptic Curve Discrete Logs in L[1/2, 3.4=>2]` — 133/42, [HN 50926759](https://news.ycombinator.com/item?id=50926759), https://hexagonmath.org/2612.03048v1
- `Frontier AI has found a classical attack on elliptic curve discrete log` — 22/9, [HN 50750600](https://news.ycombinator.com/item?id=50750600), tweet by drakefjustin

## 3. Five Best GitHub Repos to Learn From (stars via GitHub API, 2026-12-30)

1. **openai/math** — https://github.com/openai/math — **22.4k★, 2.4k forks, Lean, Apache-2.0.** 764 manuscripts in 382 families from an unreleased internal OpenAI model, with `preprints/`, `lean/`, `reasoning_traces/`; ~42% of top-line results formalized. README explicitly calls it "raw research data", not polished papers; not all outputs have Lean. Good for seeing scale, file layout, and formalization coverage of the current AI-math wave.
2. **google/anneal** — https://github.com/google/anneal — **4.9k★, 167 forks, Lean + Rust, Apache-2.0/BSD/MIT.** Formal verification of Rust (including unsafe) in Lean 4: trusts a small TCB, translates rustc MIR to Lean, emits human-readable proof receipts, checks proof replay through independent kernels, mutation-tests its own trust boundary. README admits alpha quality. Best engineering template here for trustworthy tooling.
3. **leanprover-community/mathlib4** — https://github.com/leanprover-community/mathlib4 — **4.9k★, 2.2k forks, Lean, Apache-2.0.** The Lean 4 math library (37k+ commits, active 2026-12-30), with docs, phrasebook, Counterexamples, Archive. Every large 2026 proof repo (grh-lean, FLT, gln, kzoacn) sits on top of it; the canonical place to learn formalization conventions.
4. **kzoacn/math** — https://github.com/kzoacn/math — **204★, 57 forks, Lean (plus LaTeX/HTML), mixed licenses.** Preprints + Lean formalizations + reproducible experiments: ECDLP in L_q[1/2,√12] and L_q[1/2,c], binary-field DLP in Õ(n^14), general finite-field DLP in L_q[1/2,2√6]. Has `proof-guide.md`, Chinese guides, cost HTML, finite tests, Lean releases. README states preprints await review and the ECC/binary-field papers are "primarily AI-generated". Useful as a study in what is and isn't machine-verified.
5. **lsernau/grh-lean** — https://github.com/lsernau/grh-lean — **1.4k★, 186 forks, Lean, Apache-2.0.** Two editions of a Mathlib-based Lean 4 proof of RH/GRH for Dirichlet L-functions: readable ~300k lines and compact ~76k lines, five theorems, axioms limited to `propext`, `Classical.choice`, `Quot.sound`; build 1–2h on 12 cores/24GB. README states no mathematician has read it through and no paper accompanies it.

**Honourable mentions:**
- `constantterm/gln` — 1.6k★, Lean; anonymous; Langlands reciprocity, GRH, abc, Fontaine–Mazur in `Challenge.lean`.
- `anthropics/fermats-last-theorem` — 1.4k★, Lean; complete FLT, comparator + nanoda verified.
- `skeeto/hash-prospector` — 794★, C, Unlicense; automated discovery of invertible integer hashes with explicit inverse functions.
- `cajal-technologies/talos` — 207★, Lean WASM interpreter; `vjeux/slean` — 193★, Rust Lean toolchain.
- `ndrwnaguib/principia` — 144★, Lean; `openai/PrimeGaps186` — 174★, Lean, conditional formalization + numerical certificate.
- `3b1b/manim` — 98.3k★, Python, math animation; `maloyan/manim-web` — 540★, TypeScript Manim port.
- `corkami/collisions` — 3.4k★, hash collisions/exploitations (no inversion).

## 4. Directly Relevant Findings

### (a) Pythagorean triples / trees
- **Richardt, "The stereographic projection of the Stern–Brocot tree" (Nov 2024)** is the one substantive 2024–2026 Pythagorean-tree result on HN. It recaps the **ternary Barning–Hall tree** rooted at (3,4,5) with matrices A, B, C, notes its trisecting turn-angle property (A < B < C sectors) and that it misses permutations (needs a second copy rooted at (4,3,5)). It then shows the **binary Stern–Brocot tree under stereographic projection** `S(r) = (2r/(r²+1), (r²−1)/(r²+1))` gives an **ordered binary tree of rational circle points / Pythagorean triples**, enabling continued-fraction-style turn-angle computation and rational approximations to sin/cos. Includes an interactive appendix and a conjecture about hierarchical ordering; prototype is slow (only 7-bit computations). Oldest references: Euclid Book X Prop. 29; Barning 1963 (Dutch, untranslated).
- Other Pythagorean stories are proofs/education, not algorithms: Garfield's proof (190/101), "Five or ten new proofs of the Pythagorean Theorem" (116/53, Amer. Math. Monthly 2024), tetrahedral analog (24/1), teens' trig proof (18/3).

### (b) Factoring large integers
- **Cogentic (Google Research, Nov 25 2026):** directory `cogentic_research_papers/integer_factorization` — *Unconditional Integer Factorization in Time L_N[1/3, O(1)]*; also `deterministic_factoring_l34` and `discrete_logarithm` (fixed-characteristic finite fields in sub-quasipolynomial time). Produced by a multi-agent proof harness, Cogentic (arXiv 2609.40324). HN thread: GNFS is already L[1/3, 1.923] heuristically, so this is a **worst-case/unconditional complexity result**, not a practical RSA break; no immediate threat to RSA-2048.
- **Integer Factorization Reduces to Finding Nash Equilibrium** (hexagonmath.org/2612.06298v1, Dec 23 2026) — self-published, LLM-written/researched; a reduction requiring a poly-time Nash solver (itself a major open problem). HN consensus: no practical attack on RSA; site was 10 days old.
- **Practical records are engineering, not algorithmic:** RSA-260 (Cognition, Sep 2026) via GPU-optimized CADO-NFS driven by Devin: 8.3B unique relations, 656M×656M matrix, ~4,900 GPU-days / ~$400k; estimates RSA-1024 at ~$30M, RSA-2048 ~10^11× harder. RSA-896 (Stephen Weis + Claude, Sep 2026): 10 days on up to 2,048 GPUs (~30 GPU-years), explicit statement that GNFS runtime did not materially improve and RSA-2048 is unaffected. "I've factored the RSA keys of a CA from the 90s" (514/129) and "Insecure RSA keys in China's passport-issuing certificates" (186/27, Dec 28 2026) are weak-key/implementation failures.
- **"Factoring in P" rumors (520/384)** remain a Reddit rumor with no paper; treat as hype.

### (c) Elliptic curves / discrete log / hash inversion
- **ECDLP L[1/2] (kzoacn/math, Dec 2026):** Kaiyi Zhang, 37-page preprint + Lean 4. Theorem 1.1: L_q[1/2,c] for some absolute c (Lean covers correctness/bit-time of the full machine, `ECSolve/Verification.lean`); Theorem 1.2: L_q[1/2,√12] is proved in the paper, with only partial Lean supplements, not end-to-end verified. Uses elliptic-net weights, lattice Gaussian sums, dense arrays; asymptotic only. README: "primarily AI-generated… no part has been both checked and understood by a human." HN commenter tptacek (security engineer): people take it seriously because the path is novel, but c=√12 puts crossover past any feasible compute/real curves — not "The Attack" today. Thread also cites Yu Yu's endorsement and warns of "galactic algorithm" status.
- **ecdlp.live** — operational challenge/leaderboard with daily curves (drand quicknet + RFC 9380), not a break claim; Rust CLI link in page footer (`github.com/grittygrease/ecdlp.live`) returned 404 via GitHub API at scan time.
- **"P-256 dies at 29"** is satire built on the ECDLP-seed/scare news cycle, not a technical result.
- **Deterministic subexponential DLP (eprint 2026/3020, 220/95):** zero randomness, no GRH/smoothness heuristics; commenters note randomized subexponential DLP has existed ~50 years and this is complexity theory, unlikely to have practical cryptographic consequences.
- **Hash inversion:** no credible hash-inversion breakthrough found. The closest items are constructive `skeeto/hash-prospector` (reversible integer-hash design with explicit inverses), collision work (`corkami/collisions` 3.4k★; `kpdyer/dualcoll` first MD5+SHA-1 / MD5+SHA-0 collisions, 146/19), and a 62-point March 2026 post titled "We broke 92% of SHA-256" (likely misleading; not a preimage attack). No preimage/inversion result appeared in 2024–2026 HN results.

### (d) Formalization / Lean
- **grh-lean / Lean verification of RH** (1,252 + 572 points): based on Alpöge's proof with Claude; relies on Mathlib; machine-checked with only standard axioms; explicitly unread by any mathematician. Also Alpöge claims for ABC/Vojta (790/772) and a later OpenAI ABC preprint.
- **openai/math** (22.4k★): 764 manuscripts, ~42% top-line results formalized; README acknowledges unformalized results may have issues. **constantterm/gln** (1.6k★): anonymous Lean challenge covering Langlands reciprocity for GL_n, GRH, Ramanujan/Selberg, Fontaine–Mazur, etc.
- **anthropics/fermats-last-theorem** (1.4k★): complete FLT in Lean 4 from Frey–Serre–Ribet–Wiles, built on Imperial's FLT and Mathlib; 60,475 modules; comparator and independent nanoda kernel both pass; ~5.5h build at 96 jobs.
- **Leanstral** (Mistral open-source proof agent, 783/191), **Anneal** (775/221), **slean** (73/32), **Talos** (106/28), **Formalizing Principia Mathematica** (188/34), **Spivak's Calculus formalized** (22/2, 48★). Tao's "What mathematicians should know about Lean" (210/58) and "50 years of proof assistants" (144/30) are the best framing reads.
- **Cautionary:** AI-generated Lean-verified Collatz proof exploiting a **Lean kernel bug** (Jul 2026, 16/2 and 14/5) — kernel version, axioms, and statement fidelity matter.

## 5. Hype vs Substance

- **GRH/ABC/Langlands/BSD/RH stories are the dominant signal** (thousands of points), but most claims are preprints or machine-checked artifacts with **no human-readable proof, no peer review, and thin credit/verification trails**. Alpöge is a credentialed mathematician and the GRH claim has a Lean artifact, so it is more than a tweet; still, HN's own top comments warn this is "magic and belief" unless humans can understand the argument. Verify axioms and statement, not the headline.
- **ECDLP L[1/2] is a real, novel-looking complexity result with partial Lean backing, not a practical key-recovery break.** The verified theorem leaves the leading constant unspecified; the numerical √12 bound is not end-to-end formalized; the paper itself says no practical crossover. The 314-point thread's expert take ("serious, but not The Attack") matches the repo's own caveats.
- **Factoring rumors ("Factoring in P") are unsupported.** Concrete artifacts (Cogentic L[1/3,O(1)], Nash reduction, RSA-260/RSA-896) are theoretical reductions or GPU engineering; none threatens RSA-2048. Headlines conflate "subexponential" with "broken". RSA-1024 is already deprecated and now demonstrably within datacenter reach; that is not new.
- **The "crypto is broken" cycle (Anthropic/OpenAI statements, P-256 obituary, lattice panic) has little public technical substance so far.** CIRG's assessment is that mainstream lattice schemes stand; commenters note the pattern of lab announcements followed by "no practical consequences". Keep skeptical until a paper + independent verification + reproducible attack exist.
- **Hash inversion: no substance at all in this window.** "Broke 92% of SHA-256" style posts are not preimage attacks; collision results concern legacy MD5/SHA-1. `hash-prospector` is the only genuinely useful, reproducible artifact here (and it's constructive, not an attack).
- **Pythagorean-tree post is modest, real, and under-explored:** no breakthrough claim, just a clean construction and conjectures; good source of implementable ideas (Stern–Brocot + stereographic projection, turn angles, continued fractions).
- **Lean is now the credibility layer:** labs attach Lean repos to announcements (grh-lean, fermats-last-theorem, gln, kzoacn). Lean checking is strong evidence of formal correctness *relative to the stated theorem and trusted kernel/axioms*, but does not establish that a formal statement matches the intended math, that the proof is original/checked, or that it has practical consequences. Check `#print axioms`, comparator output, kernel version, and whether the paper is human-reviewed before treating a claim as settled.

## 6. Books / Papers / Visualizations Worth Bookmarking

- **Books/courses:** Discrete Mathematics – An Open Introduction, 4th ed. (471/65, [HN 41267478](https://news.ycombinator.com/item?id=41267478)); Mathematics for Computer Science (412/66, [HN 46550895](https://news.ycombinator.com/item?id=46550895)); From Zero to QED: informal intro to Lean 4 (145/21, [HN 46259343](https://news.ycombinator.com/item?id=46259343)); A Beginner's Companion to Theorem Proving in Lean 4 (86/11, [HN 38890873](https://news.ycombinator.com/item?id=38890873)); Mathematical Foundations of RL (424/43, [HN 43323946](https://news.ycombinator.com/item?id=43323946)); The maths you need to start understanding LLMs (616/120, [HN 45110311](https://news.ycombinator.com/item?id=45110311)).
- **Visualizations:**
  - Prime Number Grid Visualizer — 140/51, [HN 44888548](https://news.ycombinator.com/item?id=44888548), https://enda.sh/primegrid/
  - Collatz visualization — 137/26, [HN 44036716](https://news.ycombinator.com/item?id=44036716), https://abstractnonsense.com/collatz/
  - Elliptic Curves as Art — 228/28, [HN 44315321](https://news.ycombinator.com/item?id=44315321), https://elliptic-curves.art/
  - Pen-plotted secp256k1 — 222/52, [HN 50763308](https://news.ycombinator.com/item?id=50763308), https://harmonique.one/posts/i-pen-plotted-secp256k1-bitcoin-s-elliptic-curve
  - Animated Factorization — 284/63, [HN 44051958](https://news.ycombinator.com/item?id=44051958), http://www.datapointed.net/visualizations/math/factorization/animated-diagrams/
  - Woxi symbolic math — 314/46, [HN 49270040](https://news.ycombinator.com/item?id=49270040), https://woxi.ad-si.com
  - Barning–Hall / Stern–Brocot Pythagorean tree (interactive appendix) — 181/19, [HN 42201936](https://news.ycombinator.com/item?id=42201936), https://richardt.io/stereo_stern/

## 7. Limitations

- HN points/comments are a lagging, popularity-biased signal; many important 2026 preprints were discussed in multiple duplicate submissions (notably OpenAI's "Ten advances", 634/519 and 464/0) and only the top submission is shown here.
- Some 2026 links (e.g. ecdlp.live's GitHub CLI and hexagonmath papers) were unreachable/404 from this environment; claims about their contents are from HN titles/comments or fetched pages only.
- I did not independently verify the mathematics of any preprint; "verified" below always means "as stated by the authors/repo or machine-checked under their stated axioms."
