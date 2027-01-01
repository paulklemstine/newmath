# Cryptographic hardness in 2026: factoring, ECDLP and hash inversion

**A sober, defensive survey for the `~/newmath` program (round 8, 2026-12-29).** Scope: what is known and claimed about integer factoring,
elliptic-curve public-key-to-private-key recovery, and hash inversion, with an assessment of what the Pythagorean/zeta work in this
workspace contributes. Academic/defensive analysis only, not an attack guide.

## 1. Bottom line up front

**No feasible pathway exists from the Pythagorean-tree results in `~/newmath` — or, as of 29 December 2026, from the public mathematical
literature — to factor RSA-2048, recover private keys for P-256/Ed25519/secp256k1, or invert SHA-256 within realistic resources.**
Deriving another person's private key or breaking into their accounts without authorization is illegal and unethical; no method in this
report achieves it.

- **Our work cannot do it, by its own theorems.** The catalog proves a class-restricted `√N` barrier for collision/reveal methods, shows
  the Berggren-tree walk is Fermat's `Θ(√N)` search in disguise, and shows that fixed polynomial invariants, symmetry arguments and
  holomorphic zero-set search cannot help. These are no-go results for a method class, not hardness proofs for cryptography itself.
- **Factoring.** The public record is **RSA-896** (896 bits/270 digits), factored 19 September 2026 with a GPU port of CADO-NFS in about
  30 GPU-years; before it, RSA-260 (862 bits, 3 September 2026, ~4,900 GPU-days). Both were **GNFS engineering** records using AI coding
  agents (Claude/Devin), not new algorithms. GNFS is heuristic `L_N[1/3,(64/9)^{1/3}]`, constant ≈ 1.92; a 2026 GNFS-scaling estimate puts RSA-2048 at
  roughly `3.5×10^10` times the work of RSA-896 under GNFS scaling (order `10^12` GPU-years at 2026 rates). Google's Cogentic preprints
  (25 November 2026) *claim* an unconditional `L_N[1/3,105]` factoring algorithm; even if correct, constant 105 makes it far slower than
  GNFS, and the claim is unreviewed.
- **Elliptic curves.** For deployed curves the best concrete method remains Pollard rho, `O(√r) ≈ 2^{128}` group operations for 256-bit
  curves. The record for non-pairing-friendly prime-order prime-field curves is now 113-bit group order (`secp112k1`, 8 December 2026; ~3.5 days on 10,240 CPU cores,
  `6.81×10^16` group operations). December 2026 preprints claim *asymptotic* subexponential ECDLP algorithms, but they are unreviewed,
  partly conditional on an unreviewed OpenAI contraction theorem, and explicitly galactic: crossover with rho is placed far beyond
  deployed curves (`2^{2^{10^15}}`-scale in one estimate; `~2^151` vs `~2^128` for 256-bit curves in another).
- **Hashes.** Full 64-round SHA-256 has **no public collision or preimage attack**. Best work is reduced-round: a 39-of-64-step collision
  estimate of `2^98.7` (28 November 2026, heuristic, not demonstrated) and practical reduced-round collisions around 31 steps (2024).
  Generic SHA-256 security is 128-bit collision resistance and 256-bit preimage/second-preimage resistance; quantumly, Grover gives about
  `2^128` preimage work and BHT about `2^85.3` collision queries (with time/memory caveats).
- **Quantum and the complexity reason.** Shor's algorithm is polynomial-time for factoring and ECDLP, so a fault-tolerant quantum computer
  would break RSA/ECC; none exists. Resource estimates are ~20M noisy qubits/8 h (Gidney–Ekerå 2019/2021) and <1M noisy qubits/<1 week
  (Gidney, May 2025); Shor demonstrations remain at toy scale (15, 21). Hardness here is assumption-based: factoring is in `NP ∩ coNP` and
  not known NP-hard, ECDLP has an `Ω(√r)` bound only in the *generic-group* model, and hash security is analysed in the
  random-oracle/ideal-hash model. No unconditional superpolynomial lower bound is known for any of the three, and one-way functions are
  not known to exist. The 2026 preprints (if true) change beliefs about exponents, not deployed security.

## 2. The three problems side by side

Write `L_x[α,c] = exp((c+o(1))(ln x)^α (ln ln x)^{1−α})`. "Bit security" figures are cost-model conventions, not theorems.

| Problem | Best known classical | Best known quantum + status | Believed hardness assumption | Relevant parameters (2026) |
|---|---|---|---|---|
| **Integer factoring** | GNFS `L_N[1/3,(64/9)^{1/3}]` (heuristic, ≈1.923); ECM `L_p[1/2,√2]`; QS `L_N[1/2,1]`; rigorously unconditional `L_N[1/2,1]` (Lenstra–Pomerance 1992). 2026 claim: `L_N[1/3,105]` unconditional (Cogentic, unreviewed). Record: RSA-896, 896 bits (Sep 2026, ~30 GPU-yr). | **Shor** polynomial time (order finding). Estimates: 2019/21 ~20M noisy qubits, 8 h; 2025 <1M noisy qubits, <1 week. No fault-tolerant machine; toy demonstrations only. | RSA/factoring assumption: believed hard classically; not known NP-hard; in `NP ∩ coNP`. The 2026 claim, if valid, is an unconditional `L[1/3]` bound (huge constant), not polynomial time. | RSA-2048: 2048 bits/617 digits, ~112-bit classical convention; 896-bit public record; one 2026 estimate puts RSA-1024 in the tens-of-millions-of-dollars GPU range and calls it within large-fleet reach. |
| **ECDLP** (public key → private key) | Pollard rho `O(√r) = 2^{b/2}`; generic-group lower bound `Ω(√r)` (Nechaev/Shoup); parallel rho gives linear processor speedup. Record (non-pairing-friendly prime-field): 113-bit prime group order (`secp112k1`, Dec 2026); earlier 117.35-bit `F_{2^127}` (2016). 2026 preprints: `2^{O(b/(log b)^{1/4})}` (conditional on OpenAI contraction); `L_q[1/2,√12]`; `L_q[1/2,2]`; all unreviewed and galactic. | **Shor** polynomial time for ECDLP (same machine/resource caveats). No fault-tolerant machine. | ECDLP/DDH hardness; generic-group model is a heuristic at deployed sizes. The 2026 preprints, if verified, refute "no `2^{o(b)}`" asymptotically; no practical speedup at 256 bits. | P-256: 256-bit prime field, ~`2^128` rho work. Ed25519: group order ~`2^252`, ~`2^126` rho (quoted as 128-bit). secp256k1: ~`2^128`. P-521: ~`2^260`. |
| **Hash inversion** (preimage / second preimage / collision) | Ideal hash: preimage `2^n`, second preimage `2^n`, collision `2^{n/2}` (birthday). SHA-256 full 64 rounds unbroken; best reduced-round: 39-step collision estimate `2^98.7` (Nov 2026, heuristic, not run at scale); ~31-step practical reduced collisions (2024). SHA-1 collisions practical (2017); MD5 broken. | **Grover** preimage ≈`2^{n/2}` queries (high serial depth; parallel speedup limited). **BHT** collision ≈`2^{n/3}` queries (qRAM/time caveats; CNS `2^{2n/5}` time with `O(n)` qubits + `2^{n/5}` classical memory). No large QC. | Collision/preimage resistance in the ideal-hash/random-oracle model. Not known NP-hard; collision-finding is not NP-hard unless PH collapses; one-way functions not known to exist. | SHA-256: 256-bit digest → 128-bit collision, 256-bit preimage/second-preimage; quantum ≈`2^85.3` collision, `2^128` preimage. |

Two clarifications. (i) A blockchain "address" is normally a **hash of a public key**: recovering a key from an address can require both a
hash preimage and an ECDLP solution, while spent outputs often reveal the public key, leaving ECDLP as the binding problem. (ii) The 2026
preprints concern worst-case asymptotic exponents; "subexponential" is not "broken at deployed sizes".

## 3. What the Pythagorean work does and does not say

Machine-checked in `~/lean/Catalog`; summaries in `../results/pythagorean-factoring-frontier.md` and
`../results/collision-factoring-barrier.md`:

- **Polynomial/algebraic barrier.** `polyWitness_eq_gcd_const`, `no_universal_family_witness`: a fixed polynomial invariant of `N`
  reveals a factor only through its gcd with `N`; fixed-exponent Pollard `p−1` is such a witness. Asymmetric data (which factor is
  smaller, gaps) is not computable from the product (`SymmetryBarrier`).
- **Collision/reveal barrier.** `gcd_eq_prime_of_dvd_of_lt` is the reveal criterion; `tuple_scheme_cost_gt_sqrt`,
  `rsum_needs_both_barriers` and `span_barrier` show a modular-collision method needs a spanning range `≥ p` and more than `√(pq)` tuples;
  `reveals_sqrt_barrier` and `scheme_space_lower_bound` package this for abstract schemes. A holomorphic search device with
  prime-prescribed zeros has a countable measure-zero zero set (`holomorphic_rigidity_barrier`).
- **Collision/tree factoring is Fermat in disguise.** The preceding collision methods are birthday searches (`>√N` tuples); additionally `node_ratio_identity`, `ratio_is_sufficient_statistic`, `word_recovers_factorization` show the Berggren
  tree is an information-neutral re-encoding of the prime data, and its walk has the same `Θ(√N)` step complexity as Fermat's
  difference-of-squares search; ternary branching (`3^k` sparsity) is asymptotically cosmetic.
- **The scope is class-restricted, and that is essential.** GNFS runs in `2^{Õ(n^{1/3})} ≪ 2^{n/2}` for an `n`-bit semiprime, so **no
  general `o(2^{n/2})` lower bound for factoring can be true**. The proved bound applies to collision enumerators / Pythagorean reveal
  walks, not arbitrary algorithms. **No general lower bound for factoring is known**; factoring is not known NP-hard, and the existence of
  one-way functions is unproven. The barrier suite is not evidence that factoring is hard in general.

**What the zeta identities say.** The new results (`../results/berggren-zeta-closed-form.md`, class-group theorem, area as Witten `B₂`,
half-scaled Riemann zeros) are identities about Dirichlet series, Dedekind/Hecke `L`-functions, special values and pole locations: e.g.
`Z(s) = ½(ζ(s)L(s,χ₄)/((1+2^{−s})ζ(2s)) − 1)` and `P_K(s) = (w_K/(h_K ζ(2s))) Σ_χ L_K(s,χ)`. They describe the **whole multiset** of
triples (or primitive elements); they do not locate a useful representation, extract a factor, compute a discrete logarithm, or invert a
hash. To turn a sum-of-two-squares representation of `N` into a factor one must first *find* a useful representation/collision — exactly
the hard step the collision barrier formalises. They are analytic number theory, not algorithms, and imply no complexity-theoretic
consequence. `../program/whats-next.md` and `../EXCITING_USES.md` say this explicitly.

**Why the 3SUM conditional is now vacuous.** The conditional "r-SUM/collision factoring cannot be `o(√N)` unless 3SUM fails" is vacuous:
Alman and Vassilevska Williams (arXiv:2610.06783, 5 October 2026) gave deterministic `O(n^{1.9992})` 3SUM and `O(n^{2.9995})` APSP,
refuting the 3SUM, APSP, Exact Triangle and Zero-Weight k-Clique hypotheses; `anthropics/formal-math` 's `3sum-apsp` formalises it in
Lean. The unconditional, class-restricted barrier survives. Notes `000187` and `000076` in `crypto-notes` (3SUM worst-to-average; Merkle
puzzles from 3SUM/APSP) rest on a now-false hypothesis and are cited only for their reduction methodology.

## 4. Published cryptanalytic avenues (defensive map)

Research directions and implementation-failure classes at survey level — not instructions; none is a practical attack on correctly
deployed RSA-2048, P-256/Ed25519/secp256k1, or full SHA-256.

- **Factoring: index calculus → QS → NFS.** Smoothness/relation collection plus linear algebra: CFRAC/QS (`L[1/2]`), GNFS/SNFS (`L[1/3]` heuristic), ECM (`L_p[1/2,√2]`, good for small/medium factors), Pollard `p−1`/`p+1`. Rigorous bounds lagged at `L[1/2,1]`
  (Lenstra–Pomerance 1992) until the disputed 2026 `L[1/3,105]` claim. **Class-group and related algebraic methods** (Buchmann–Jacobson class-group DLP, MPQS
  infrastructure) were historically important for factoring and DLP but are not competitive at RSA-2048; they are conceptually related to
  isogeny cryptography (SIDH was broken by Castryck–Decru in 2022; CSIDH is quantum-subexponential).
- **Elliptic-curve index calculus and why it usually fails.** Elliptic curves have no smoothness analogue or obvious unique factorisation
  of points. Semaev's summation polynomials (ePrint 2004/031) and point decomposition with Gröbner bases give relation-finding, but
  impractical on generic prime-field curves. **Gaudry's index calculus** (2009) and the Barbulescu–Gaudry–Joux–Thomé quasi-polynomial
  algorithm (2014) succeed in **small characteristic** (fixed small `p`, growing extension degree), not for P-256/secp256k1/Ed25519. The
  2026 Boolean-tensor-contraction route (Bochum et al., ePrint 2026/3187, conditional on OpenAI's claimed contraction theorem) and the
  Zhang/Kiltz `L[1/2]` claims are asymptotic, unreviewed and galactic.
- **Pairing and special-curve attacks.** MOV/Frey–Rück: low embedding degree reduces ECDLP to a DLP in `F_{q^k}^*`, where index calculus
  applies. Anomalous curves (`#E(F_p)=p`) fall to Smart/Satoh–Araki. These justify safe-curve validation (no low embedding degree, small
  subgroup order, or trace one).
- **Implementation failures, not mathematical breaks.** Invalid-curve/twist attacks work only when peer public keys are not validated;
  small-subgroup attacks exploit missing order/cofactor checks. Side channels (timing, power, electromagnetic, cache) and fault attacks
  (faulty RSA-CRT, ECC safe-error) have compromised real devices. ECDSA nonce-reuse/biased-nonce bugs and weak key generation (e.g. the
  2008 Debian OpenSSL bug; older weak CA keys reported in 2026) are the practical route by which specific keys have fallen. Defences:
  constant-time code, full key validation, robust randomness, hedged signatures, fault countermeasures, key rotation.
- **Hashes.** Differential/rebound attacks, meet-in-the-middle, multicollision and length-extension reach reduced-round SHA-256 only; no
  full-round collision or preimage attack is public. SHA-1 (SHAttered 2017) and MD5 are broken; SHA-2 remains conservative, and hash-based
  signatures (SLH-DSA) rely only on hash security, not Shor-vulnerable number theory.
- **Quantum resource estimates and migration.** Shor (1994/1997) is polynomial time. Gidney–Ekerå (2019/2021) estimated ~20M noisy qubits
  and 8 hours for RSA-2048; Gidney (May 2025) cut this to <1M noisy qubits and <1 week under 0.1% gate-error, 1 µs cycle and 10 µs
  reaction assumptions (about 897,864 physical qubits in one layout). These are estimates, not machines. **Post-quantum migration is the
  defensive response**: FIPS 203 (ML-KEM), 204 (ML-DSA), 205 (SLH-DSA) were finalised 13 August 2024; HQC was selected as backup KEM on 11
  March 2025; NIST IR 8547 (final, 27 October 2026) deprecates RSA/ECDSA/EdDSA/ECDH/DH after 2030 and disallows them after 2035 regardless
  of key size; NSA CNSA 2.0 has a 1 January 2027 procurement gate and 2035 goal. "Harvest now, decrypt later" makes long-lived RSA/ECC
  secrets urgent.
- **The 2026 AI-assisted preprint wave — status.** OpenAI's "The Exponential Time Hypothesis is False" (17/25 October 2026; external
  review ongoing) supplies a Boolean tensor-contraction theorem used by the Bochum ECDLP preprint; OpenAI's "matrix multiplication
  exponent is 9/4" (24 November 2026) and related tensor work are also unreviewed. Google's Cogentic harness (Gemini 4) posted six papers
  on 25 November 2026 including the `L[1/3,105]` factoring claim and fixed-characteristic DLP; the factoring README says its Lean
  formalisation "will be released in a companion submission". CIRG's 30 November 2026 assessment of Anthropic's lattice papers found a
  *quantum quasi-polynomial* attack on module lattices that is "galactic" at NIST parameters, **no classical improvement** on mainstream
  lattices, and evidence *strengthening* unstructured lattices. The 5 December 2026 OpenAI/Anthropic joint statement calls weaknesses
  found in unreleased-model testing "not an immediate threat" and says they do not affect NIST PQC. The "Factoring in P" rumours of late
  2026 have no public paper, code or factored number.

## 5. Repository and notes scan

| Location | Contents relevant here | Verdict |
|---|---|---|
| `~/newmath` (this workspace) | Barrier suite and no-go results; Berggren zeta paper/Lean; `results/`, `briefs/`, `paper/`, `round6–8/` | Explicitly no factoring/crypto break; `round8/hn-math-scan.md` is an HN/GitHub scan of 2024–2026. |
| `/tmp/opencode/crypto-notes` (223 note dirs, 000000–000222) | `000187` 3SUM worst→average (methodology; 3SUM now refuted); `000137` collision-finding not NP-hard unless PH collapses (does not cover one-way functions/preimages); `000182` **polynomial** factoring over `F_q` under GRH (not integer); `000076` Merkle puzzles from 3SUM/APSP (hypothesis refuted); many lattice/PQC notes (`000071`, `000001`, `000012`, `000003`, …). | No integer-factoring, ECDLP or hash-inversion breakthrough. |
| `/tmp/opencode/formal-math` (and `-3sum`, `-vpvn`, `rb05-*` copies) | `3sum-apsp` (formalises 3SUM/APSP speedups); `lattices` (four Anthropic lattice papers + Lean: galactic quantum module-lattice attack, no classical improvement, unstructured-lattice support); `eth`, `vp-vnp`, `zeta23`, `isp-hilbert-spaces`. | No RSA/ECC-256/SHA-256 break; lattice results are asymptotic quantum / PQC-relevant, not a practical break. |
| `/tmp/opencode/openai-math`, `openai-math-full` | 382 families / 764 manuscripts; family 378 ETH false, 379 Euclidean tensor geometry (`ω=9/4`, etc.), 279 exact quantum factoring; preprints through Dec 2026; partial Lean; no classical integer-factoring or ECDLP family. | Raw research data, not peer-reviewed; no practical cryptanalytic break. |
| `/tmp/opencode/formal-papers` (DeepMind), `/tmp/opencode/gln` | Lehmer count of primitive Pythagorean triples; Langlands/RH/BSD-type Lean challenge (516 sorries in `Challenge.lean`), `ForMathlib` infrastructure | No cryptography content, no break. |
| `research-briefs/`, `research-04/`, `applications-reflow.md`, `audit*.py` | Our six briefs, synthesis, notes list, security audits | Working notes; no break. |
| HN-found repos (per `round8/hn-math-scan.md`, not all cloned) | `kzoacn/math` (ECDLP `L[1/2]` preprints + partial Lean; mostly AI-generated, "awaits independent review"); `bochum-crypto/subexponential-ecdl`; `google-research` Cogentic; `ecdlp.live` challenge leaderboard; `lsernau/grh-lean`; `anthropics/fermats-last-theorem`; `google/anneal`; `skeeto/hash-prospector` (constructive integer-hash inverses); `corkami/collisions`/`kpdyer/dualcoll` (legacy MD5/SHA-1 collisions) | No credible full RSA-2048/ECC-256/SHA-256 break; ECDLP preprints are asymptotic/unreviewed; Lean-checked statements need statement-fidelity and axiom/kernel checks. |

**Assessment.** No repository or note examined contains a credible claim to factor RSA-2048, recover a random P-256/Ed25519/secp256k1
private key, or invert full SHA-256. The strongest 2026 items are real GPU-engineering records at 896 bits, unreviewed asymptotic
complexity preprints, and lattice/formalisation artifacts. `hn-math-scan.md` also notes a 2026 AI-generated Lean "Collatz proof" that
exploited a Lean kernel bug — "machine-checked" is only as trustworthy as the statement, axioms and kernel version.

## 6. Honest open problems and where Lean/formalisation helps

- **Validate or refute the 2026 claims.** Check OpenAI's Boolean tensor-contraction theorem/ETH refutation; Cogentic's `L[1/3,105]`
  factoring and fixed-characteristic DLP proofs (and promised Lean); Zhang's `L[1/2,√12]` ECDLP proof and Lean statement; Kiltz's
  `L[1/2,2]`; the Bochum reduction; CIRG's lattice assessment. Determine whether hidden constants can be improved and whether any
  non-generic polynomial-time attack emerges. Until then, treat all as provisional.
- **Complexity fundamentals.** Unconditional lower bounds for factoring, ECDLP and hash inversion; whether factoring is in P; whether
  one-way functions exist; whether collision resistance is NP-hard (known: not unless PH collapses); concrete (not only asymptotic)
  security verification for deployed parameters.
- **PQC and implementation security.** Structured vs unstructured lattice assumptions after the 2026 lattice work; hybrid/agile
  deployment; HQC/FN-DSA standardisation; side-channel and fault resistance; key validation; supply-chain key hygiene — where defensive
  work has real impact now.
- **Where Lean skills genuinely help.** Formalising game-based security reductions and probabilistic programs (game hopping, bad-event
  bounds, concrete security), generic-group lower bounds (Nechaev/Shoup), birthday/collision bounds (our `BirthdayBoundHierarchy` is a
  small seed), lattice-crypto reductions and covering-radius facts (our rank-2 library), and verified implementations/constant-time
  arithmetic (e.g. ML-KEM/ML-DSA code). Our analytic `L`-function work is useful for mathematics and formalisation infrastructure, not
  for proving cryptographic hardness.
- **Responsible disclosure and legality.** Follow coordinated vulnerability disclosure: test only your own systems or with explicit
  authorization, report privately to vendors/CERTs, and do not publish real-key recoveries or attack tooling. Attempts to derive another
  person's key, access their accounts, or factor their modulus are illegal and unethical in most jurisdictions and are outside this work.

## 7. Disclaimer

This is an academic, defensive survey assembled from local research notes and public sources available on 29 December 2026. It contains no
operational attack instructions, no exploit code, and no method that derives any real private key, factors any deployed modulus, or
inverts any hash; the question posed is answered in the negative. Several cited 2026 results — especially AI-generated preprints and
product announcements — are not peer-reviewed and may be incorrect; even if correct, the bounds described are asymptotic and impractical
at deployed cryptographic sizes. Nothing here is legal advice. Unauthorized access to computer systems, accounts, or cryptographic keys is
prohibited by law and by ethics; do not attempt it.

## Sources

- Local: `../results/pythagorean-factoring-frontier.md`; `../results/collision-factoring-barrier.md`;
  `../results/berggren-zeta-closed-form.md`; `../program/whats-next.md`; `../EXCITING_USES.md`; `round8/hn-math-scan.md`;
  `~/lean/Catalog` barrier suite; `crypto-notes` notes `000187`, `000137`, `000182`, `000076`.
- Factoring records: Boudot et al., "Factorization of RSA-250", arXiv:2006.06197 (2020); E. Lu, "Factoring RSA-260",
  https://cognition.com/blog/factoring-rsa-260 (2026); S. Weis, "RSA-896", https://saweis.net/posts/rsa-896.html (2026);
  https://en.wikipedia.org/wiki/RSA_Factoring_Challenge. Theory: Lenstra, "Factoring integers with elliptic curves" (1987);
  Lenstra–Pomerance, "A rigorous time bound for factoring integers" (JAMS 1992).
- Cogentic: "Unconditional Integer Factorization in Time L_N[1/3,O(1)]" README,
  https://github.com/google-research/google-research/tree/master/cogentic_research_papers (25 Nov 2026); harness arXiv:2609.40324.
- 3SUM: J. Alman and V. Vassilevska Williams, arXiv:2610.06783 (5 Oct 2026); formalisation
  https://github.com/anthropics/formal-math/tree/main/3sum-apsp.
- ECDLP 2026: Akshima et al., ePrint 2026/3187, https://eprint.iacr.org/2026/3187; K. Zhang, https://github.com/kzoacn/math; E. Kiltz, "Elliptic Curve Discrete Logarithms in L[1/2,2] Time", https://hexagonmath.org/2612.03048
  (16 Dec 2026); secp112k1 record, https://x.com/yuyuathk/status/2130114743889527264; earlier F_{2^127} record, ePrint 2016/382.
- ECC background: Semaev, ePrint 2004/031; Gaudry (2009); Barbulescu–Gaudry–Joux–Thomé (EUROCRYPT 2014, ePrint 2013/400); Castryck–Decru,
  ePrint 2022/975; Nechaev (1994), Shoup (EUROCRYPT 1997).
- Hashes: "Free State Words, Claws and Lists: A Collision Attack on 39-Step SHA-256 in One MiB", arXiv:2611.38903 (28 Nov 2026);
  Chailloux–Naya-Plasencia–Schrottenloher, ePrint 2017/847; Brassard–Høyer–Tapp (1998); Grover (1996); SHA-1 SHAttered (2017).
- Quantum: Shor, arXiv:quant-ph/9508027; Gidney–Ekerå, arXiv:1905.09749; Gidney, arXiv:2505.15917; "The State of Factoring on Quantum
  Computers", arXiv:2410.14397.
- Standards/policy: FIPS 203/204/205, https://csrc.nist.gov/pubs/fips/203/final (and 204, 205); NIST HQC selection,
  https://www.nist.gov/news-events/news/2025/03/nist-selects-hqc-fifth-algorithm-post-quantum-encryption; NIST IR 8547 final,
  https://csrc.nist.gov/pubs/ir/8547/final; NSA CNSA 2.0 (2022, updated); OpenAI/Anthropic joint statement,
  https://openai.com/index/joint-statement-recent-advances-cryptography/ (5 Dec 2026).
- 2026 AI-math context: OpenAI, "The Exponential Time Hypothesis is False" (Oct 2026),
  https://github.com/openai/math/tree/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026; "The matrix multiplication
  exponent is nine fourths" (24 Nov 2026), https://github.com/openai/math; Anthropic lattice papers and CIRG assessment,
  https://github.com/anthropics/formal-math/tree/main/lattices and https://cirg.org/statements/1/.
