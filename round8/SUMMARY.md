# Round 8 — summary: news, connections, and crypto reality check

**Date:** 2026-12-30. Four scouts ran: HN scan, ELI12 explainer, connections
brainstorm, defensive crypto-hardness survey. Full reports in this directory.

## 1. The simple version (read `eli12.md`)

- The 3–4–5 family tree generates every primitive right triangle once.
- Summing `1/(hypotenuse)^s` over the tree collapses to an exact formula in primes.
- All three sides collapse; the **area** collapses to a *Witten zeta of the Lie algebra
  so(5)*, forcing exact rational values **`1/34`**, **`1437/1859138`**, …
- The counting error is controlled by Riemann zeros at **half their positions**.
- For imaginary quadratic fields the primitive-element sum is a Fourier sum over the
  **class group**.
- Useful for: machine-checked proofs (Lean), software checksums, teaching, formal
  verification; **not** for breaking encryption.

## 2. Hacker News scan (`hn-math-scan.md`)

Top stories 2024–2026 (real Algolia API data, 2026-12-30):
- Alpöge claims GRH (2935 pts) + Lean verification (1252) + compact Lean repo
  `lsernau/grh-lean` (1.4k★).
- Joint Anthropic/OpenAI cryptography statement (1262) — vague, no paper.
- CIRG assessment of Anthropic lattice-crypto findings (815): no classical improvement
  against mainstream lattice schemes.
- OpenAI/math: 764 manuscripts, abc conjecture preprint, 22.4k★.
- Google `anneal` (4.9k★): Lean verification for Rust.
- Anthropic FLT in Lean 4 (1.4k★): complete machine-checked FLT.
- `kzoacn/math` (204★): ECDLP in L[1/2] preprints+Lean — "primarily AI-generated",
  machine-checked for unspecified constants, **galactic**.
- RSA-260 (132) and RSA-896 (229) GNFS records: no RSA-2048 impact.
- `richardt.io/stereo_stern`: binary tree of all Pythagorean triples via Stern–Brocot —
  directly relevant to our tree.
- `skeeto/hash-prospector` (794★): automated discovery of invertible integer hashes.
- Hype check: no credible hash-inversion breakthrough; "Factoring in P" rumors
  unsubstantiated; most big 2026 claims unread/unreviewed.

## 3. New-math connections (`connections.md`) — top 3 to do now

1. **Area = Witten B₂ vs 2025/26 so(5) representation counts.**
   Recent work (Nayak–Meher–Rout arXiv:2509.17873; Matuzas arXiv:2607.12728,
   arXiv:2608.16363) gives the second pole of `ζ_{so(5)}` at `s=1/3` and leading
   residue. Transferring to `Z_Δ = A_all/((1+2^{-2s})ζ(4s))` predicts:
   - a **new second main term** `C·X^{1/3}` in the primitive area count;
   - denominator `ζ(4s)` gives poles at **`s = ρ/4`** — *quarter-scaled* Riemann zeros;
   - a numeric mismatch factor ≈7.88 in the published constant `K` to investigate.
2. **Angle twists are explicit CM newforms.** `cos(4θ)` theta series = 4 × LMFDB
   newform **4.5.b.a** (weight 5, level 4); hexagonal `cos(6θ)` ↔ **3.7.b.a**
   (weight 7, level 3). Cheap q-expansion verification to ~10⁴.
3. **Class number 5.** `D = −47` (class group C₅) ↔ weight-1 newform **47.1.b.a**
   (dim 2 over ℚ(√5)); coefficients match `2cos(2π/5), 2cos(4π/5)`. Finite part at
   `s=1` relates to Kronecker limit formula.

Other directions: AP/equidistribution twists vs sums-of-two-squares; primitive Witten
for A₂/G₂; Shintani/prehomogeneous framing; Tamagawa/Manin–Peyre residue; dynamics
(Ruelle/Markoff/Apollonian contrast); additive combinatorics (dead end for our series).

## 4. Crypto reality check (`crypto-hardness-survey.md`)

- **No feasible pathway** from the Pythagorean work (or public math as of 2026-12-30)
  to factor RSA-2048, recover P-256/Ed25519/secp256k1 private keys, or invert SHA-256.
- Factoring: GNFS `L[1/3]` classical; RSA-260/RSA-896 records only; quantum Shor
  requires millions of physical qubits (future). ECDLP: Pollard rho `√p` classical;
  Shor quantum; published 2026 L[1/2] preprints are unreviewed, "galactic"
  (super-polynomial storage, huge constants). Hash: no preimage attack; reduced-round
  cryptanalysis only.
- Our results are analytic (Dirichlet series), not algorithms; the catalog's barrier
  theorems (class-restricted `√N`, collision factoring = Fermat walk) confirm no
  Pythagorean shortcut.
- Legal/ethical: attacking other people's keys/wallets is illegal. This survey is
  defensive/academic; no attack instructions.
- Where our skills help legitimately: formal verification, testing software, security
  proofs, lattice-crypto formalization.

## 5. Next moves

- Do connection #1 (so(5) second pole / quarter-scaled zeros) — highest payoff.
- Do #2 and #3 (newform matches) with quick numerics.
- Watch the HN-listed repos: openai/math, google/anneal, mathlib4, kzoacn/math,
  lsernau/grh-lean, constantterm/gln, anthropics/fermats-last-theorem,
  hash-prospector, stereo_stern.
