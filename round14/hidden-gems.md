# Round 14 — hidden gems: E8/Hecke convolution, complete twisted Gaussian tower, anti-Fibonacci continuation, boundary audits

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round14_gems.py`  
**Output:** `../experiments/output_round14_gems.txt` (5.3 s, 40–45 dps).  
**Scope:** exploratory bridge task. `~/lean` was read-only and never modified; all outputs live under `~/newmath`.  
**Read first:** `round12/lean-md-corpus.md`, `round13/{SUMMARY,area-angle,pell-classgroup,quantum-bridge,multiple-zeta}.md`,
`round9/SUMMARY.md`, `round10/SUMMARY.md`, `round11/SUMMARY.md`, plus the relevant corpus gems read-only.

## 0. Verdict in one box

1. **Gem 8 verified independently, plus a clean E8 primitive count.** The universal sigma_s convolution and Hecke recurrence hold with 0 failures (s=0..7, m,n<=60); direct coordinate-model enumeration gives r_{E8}(n)=240 sigma_3(n) for n<=5. Mobius inversion yields the exact primitive-vector identity
   $$r_{E_8}^{\rm prim}(n)=240\,n^3\prod_{p\mid n}(1+p^{-3}),\qquad \sum_{n\ge1}r_{E_8}^{\rm prim}(n)n^{-s}=\frac{240\,\zeta(s)\zeta(s-3)}{\zeta(2s)}.$$
   This is a rational-scale primitive count with main pole s=4 and genuine scaled-zero poles at s=rho/2 (first three residues nonzero: 281.38, 1022.7, 940.9). It is classical Mobius inversion of the known Epstein zeta of E8; the packaging is new, not a new lattice theorem.

2. **No new E8/exceptional Witten-zeta identity.** E4/sigma_3 is a 1-variable Hecke eigenform; the E8 Witten zeta is an 8-variable Weyl-chamber sum with leading pole s=2/30=1/15 and residue 1.11747e-5 (universal gem-1 formula). No exact Hecke/theta identity connecting them was found; honest negative. We computed the universal leading-residue table for A2,B2,G2,F4,E6,E7,E8 and verified the B2,G2 entries against rounds 9/11 to 1e-46.

3. **New complete twisted Gaussian tree tower (k = 1,2,3 mod 4), extending round 13's k=0 case.** Let p(i)=1+i and let chi_k on (Z[i]/(1+i)^3)^* = C4 satisfy chi_k(i)=i^{-k}, extended by chi_k(z)=0 when (1+i)|z. For Gaussian seeds z=m+in (m>n>0, gcd=1, m+n odd):
   $$\sum_{\rm seeds}\frac{\operatorname{Re}(\chi_k(z)z^k)}{N(z)^{u+k/2}} =\frac12\left(\frac{L(u+k/2,f_k)}{D_k(u)}-1\right),\qquad k=1,2,3,$$
   with D_1=D_3=L(2u,chi_{-4}), D_2=(1-2^{-2u})zeta(2u), and three classical CM forms:
   - k=1: f_1 = eta(4z)^2 eta(8z)^2, weight 2 level 32 (CM elliptic curve conductor 32); dictionary diffs at u=3,4: -9.5e-16, 2.0e-19.
   - k=2: f_2 = eta(4z)^6, weight 3 level 16, character chi_{-4}; exact theta identity sum_{p not| z} chi_2(z) z^2 q^{N(z)} = 4 eta(4z)^6 (0 mismatches n<=1000); diffs 1.2e-14, 4.9e-18.
   - k=3: f_3 weight 4 level 32, trivial character, root number +1, a_p = 2Re(chi_3(pi) pi^3) = +/-2a(a^2-3b^2) matching gem 5; diffs 1.9e-15, -2.5e-19.

4. **Anti-Fibonacci / D=-7 sharpened to an exact continuation.** A(s)=sum a_n^{-s}=2^{s-1} sum_{n in Z} ((n-1/2)^2+7/4)^{-s} has the exact Epstein-Hurwitz/Bessel continuation, residue 1/sqrt(2) at s=1/2, poles at 1/2,-1/2,-3/2,..., and exact values A(2)=1.350836675010539984..., A(3)=1.14471607183880998664... (direct checks 4.9e-14 / 6.4e-21). Still no Euler product or Hecke-L identity.

5. **Q(sqrt 2) boundary sharpened.** c_n = (eps^{2n+1}+eps^{-(2n+1)})/(2 sqrt 2), eps=1+sqrt 2, gives an exact Lambert/Binet form; S_{B2} has poles on Re s=0,-2,..., no pole at s=1, and no equality with P_{Q(sqrt2)}. Values and ratios reconfirmed.

6. **Gu-Martin / Cohen-Lenstra boundary unchanged.** Weight-1 dihedral cusp newform count is (h_K - |Cl(K)[2]|)/2 (classical class field theory; D=-47 gives 2, matching the two trace pairs of 47.1.b.a). No expression of general newform counts B(k,N) via our Witten values or Hecke L-values was found beyond structural/ divisor-dependent identities. Computing B from A requires the divisor set (verified N<=30); no poly(log N) count, no factoring attack, no overclaim.

## 1. Corpus gems verified independently

- **Gem 8 (Hecke convolution / divisor sums).** sigma_s(m) sigma_s(n) = sum_{d|gcd(m,n)} d^s sigma_s(mn/d^2): 0 failures over s=0..7, 1<=m,n<=60. Hecke recurrence sigma_s(p)sigma_s(n)=sigma_s(pn)+[p|n]p^s sigma_s(n/p): 0 failures, primes p<=97, n<=120. Growth bound n^s <= sigma_s(n) verified.
- **Gem 8 (E8 = E4).** Independent recursion in the coordinate model (integer coset plus half-integer coset with even-sum parity) gives exactly 240 sigma_3(n) for n=1..5: r(1..5)=(240, 2160, 6720, 17520, 30240). First primitive values r_prim(1..8)=(240, 2160, 6720, 17280, 30240, 60480, 82560, 138240); the formula 240 n^3 prod_{p|n}(1+p^{-3}) has 0 mismatches for n<=299.
- **Gem 1 (universal Witten leading residue).** Specialization to A2,B2,G2,F4,E6,E7,E8: A2 1.7666387503; B2 0.65551438857; G2 0.18548544575; F4 0.02466017287; E6 0.02966711114; E7 0.00135221900; E8 1.117471954e-5. B2 matches Gamma(1/4)^2/(8 sqrt(2pi)) and G2 matches Gamma(1/3)^3/(2^(8/3)3^(3/2)pi) with diff -8.8e-47.
- **Gem 5 (CM traces / eta(3z)^8).** Gaussian identity 4p^3-a_p^2=4b^2(3a^2-b^2)^2 with a_p=2a(a^2-3b^2): 29 primes p<=300, 0 failures. For eta(3z)^8 = q prod(1-q^{3n})^8, coefficients match a_p=3pL-L^3, 4p=L^2+27M^2, L=1 mod 3, and 4p^3-a_p^2=27M^2(L^2-p)^2: 22 split primes p<=220, 0 failures; first coefficients q - 8q^4 + 20q^7 - 70q^{13} + 64q^{16} + ...
- **Gem 7 (anti-Fibonacci).** 8a_n=(2n-1)^2+7 for n<=199; prime-divisor law p=7 or p mod 7 in {1,2,4} for p<=300: 0 failures.
- **Gem 14 (Gu-Martin; Cohen-Lenstra).** Corpus statements agree with the computations in section 5; the factoring side remains oracle/circular.

## 2. E8 primitive theta and the Witten-zeta negative

For E8, r(n)=240 sigma_3(n), and every nonzero vector is uniquely d times a primitive vector, so
r(n)=sum_{d^2|n} r_prim(n/d^2) and
$$r^{\rm prim}(n)=240\sum_{d^2\mid n}\mu(d)\sigma_3(n/d^2)
 =240\prod_{p^e\parallel n}p^{3(e-1)}(1+p^3) =240\,n^3\prod_{p\mid n}(1+p^{-3}).$$
The Dirichlet series is 240 zeta(s) zeta(s-3)/zeta(2s):
- convergence Re s>4;
- simple pole at s=4 with residue 240 zeta(4)/zeta(8)=258.702752818..., summatory leading coefficient 64.6756882045...;
- a cancelled s=1 pole (zeta(s-3) has zeta(-2)=0);
- scaled-zero poles at s=rho/2; first three |Res| are 281.3832, 1022.715, 940.9463.

Under RH the counting error is the familiar X^{1/4} scale; this is the degree-2-denominator
analogue of the primitive-lattice principle, not a new Witten zeta.

**Honest negative on E8/root-system Witten zetas.**
theta_{E8}=E4 is a weight-4 level-1 Eisenstein series; its coefficients are governed by the
universal sigma_s convolution. The Witten zeta zeta_{E8}(s)=sum_lambda dim(V_lambda)^{-s}
is an 8-dimensional Weyl-chamber sum whose leading pole is s=2/h=1/15 with residue
1.11747e-5. No theta/Hecke identity between them was found; sigma_s only explains the Eulerian
E4 coefficient system. Direct evaluation of zeta_{E8}(2) (a rational multiple of pi^{240} by KMT)
was not attempted and is not needed for this negative. For E6,E7,F4 we only tabulated the
universal residues; their theta series are classical modular forms of weights 3, 7/2, 2 with no
Witten-zeta collapse.

## 3. Complete twisted Gaussian tower and CM/eta identities

Let O=Z[i], p=1+i, N(z)=|z|^2. Since (O/p^3)^* = C4 = <i>, for each k mod 4 there is a unique
character chi_k with chi_k(i)=i^{-k}; it satisfies chi_k(u)u^k=1 for every unit u in {+/-1,+/-i}.
On odd rational integers, chi_k restricts to chi_{-4} for k=1,3 and to 1 for k=0,2.
The theta series
$$\Theta_k(q)=\sum_{p\nmid z}\chi_k(z)\,z^k\,q^{N(z)}
 =4\sum_{p\nmid\mathfrak a}\psi_k(\mathfrak a)q^{N\mathfrak a}$$
is (after normalization) a classical CM newform of weight k+1 and level 4*N(p^3)=32
(or level 16 for k=2 where the conductor drops), and for k=0 is round 13's untwisted tower.
Splitting all primitive odd z=g w with g odd and w primitive gives the dictionary above with
D_k(u)=sum_{g odd} chi_k(g) g^{-2u}.

**Exact theta/eta checks (script section 2).**
- k=2: chi_2 is the quadratic character of C4 (chi_2(i)=-1). Coefficients of Theta_2: q - 6q^5 + 9q^9 + 10q^{13} - 30q^{17} + ..., exactly matching eta(4z)^6 through n<=1000 (0 mismatches). Exact theta identity: sum_{p not| z} chi_2(z) z^2 q^{N(z)} = 4 eta(4z)^6.
- k=1: chi_1(i)=-i; coefficients q - 2q^5 - 3q^9 + 6q^{13} + 2q^{17} - q^{25} + ..., matching eta(4z)^2 eta(8z)^2 through n<=1000 (0 mismatches), the classical Martin-Ono eta quotient for the CM elliptic curve of conductor 32.
- k=3: chi_3(i)=i; coefficients q + 22q^5 - 27q^9 - 18q^{13} - 94q^{17} + 359q^{25} - 130q^{29} + ... At split primes p, a_p = +/-2a(a^2-3b^2) for a representation p=a^2+b^2, matching gem 5; the quartic identity has 0 failures for 21 primes p<=200. This is the weight-4 level-32 CM newform (one of 3 newforms in S_4(Gamma_0(32))).

**Numerical verification of the dictionary (40–45 dps; AFT root number +1 confirmed against
direct convergent series).**

| k | f_k / level / weight | u=3 direct vs formula diff | u=4 diff |
|---:|---|---:|---:|
| 1 | eta(4z)^2 eta(8z)^2, 32, 2 | -9.5e-16 | 2.0e-19 |
| 2 | eta(4z)^6, 16, 3 | 1.2e-14 | 4.9e-18 |
| 3 | weight-4 level-32 CM form | 1.9e-15 | -2.5e-19 |

The u=3,4 truncations are controlled (M=320/220 seeds); the k=2 u=3 diff is dominated by the
finite direct sum. These are exact identities (classical Hecke-character theta theory) with
strong numerical evidence; no new L-function or newform is claimed. The new contribution is the
complete twisted character tower chi_k for all four residues mod 4 and its explicit tree
dictionary, linking the Pythagorean/Gaussian angle zeta to the elliptic curve 32, eta(4z)^6,
and the weight-4 level-32 form. Round 13 covered k=0 with a 2-adic factor; k=1,2,3 are the
missing twisted sectors.

**Class numbers / further CM identities.**
No new class-number identity emerged from this Gaussian tower beyond classical class-number
formula values at s=1 and known CM L-value periods. The Eisenstein k=3 mod 6 twisted eta(3z)^8
dictionary of round 13 is the companion sector and was re-verified via its coefficient formula
(0 failures). We did not find a finite expression of the rational Witten values Z_Delta(2)=1/34,
Z_Delta(4)=1437/1859138, S_R(2)=115/1614176 as ratios of these CM Hecke L-values; structurally
they are periods of different (non-holomorphic cone/Witten) objects, consistent with round 13's
interior no-Euler-product theorem.

## 4. Anti-Fibonacci D=-7 and Q(sqrt 2) sharpening

**Anti-Fibonacci exact continuation.**
With a_n = C(n,2)+1 (n>=1), 2a_n = N_{Q(sqrt(-7))}(n-omega) with omega=(1+sqrt(-7))/2,
and symmetry n <-> 1-n gives
$$A(s)=\sum_{n\ge1}a_n^{-s}=2^{s-1}\sum_{n\in\mathbb Z}\left((n-\tfrac12)^2+\tfrac74\right)^{-s}.$$
Poisson/Fourier transform gives the exact Bessel series
$$A(s)=2^{s-1}\frac{\sqrt\pi}{\Gamma(s)}\left[\Gamma\!\left(s-\tfrac12\right)\left(\tfrac74\right)^{1/2-s}
+4\sum_{m\ge1}(-1)^m\left(\frac{2\pi m}{\sqrt7}\right)^{s-1/2}K_{s-1/2}(\pi m\sqrt7)\right].$$
This continues A(s) meromorphically with simple pole at s=1/2 of residue 1/sqrt(2)
(checked eps*A(1/2+eps) -> 0.7071175 at eps=1e-5) and poles at every negative half-integer.
Values:
- A(2)=1.3508366750105399843...; direct finite sum diff 4.9e-14;
- A(3)=1.14471607183880998664...; diff 6.4e-21;
- A(4)=1.0669129546637083253...; diff 8.2e-27.

The negative result of round 13 is sharpened, not reversed: A(s) has no Euler product
(a_2 a_3=8 != a_6=16; abscissa 1/2), whereas the primitive ideal zeta of Q(sqrt(-7)) has
abscissa 1, so no Dedekind/Hecke L-identity holds. The identity is the classical rank-1
Epstein-Hurwitz/Chowla-Selberg formula specialized to D=-7.

**Q(sqrt 2) spine.**
With eps=1+sqrt 2, lambda=eps^2, c_n=(m_n^2+q_n^2)=(eps^{2n+1}+eps^{-(2n+1)})/(2 sqrt 2)
(checked 5,29,169,985), the Binet/Lambert identity becomes
$$S_{B_2}(s)=(2\sqrt2)^s\sum_{k\ge0}\binom{-s}{k}
\frac{\varepsilon^{-(s+2k)}}{\lambda^{s+2k}-1}
=A^{-s}\sum_{k\ge0}\binom{-s}{k}\frac{\lambda^{-k}}{\lambda^{s+2k}-1}.$$
Poles lie at s=2 pi i m/log(lambda) - 2k with rightmost real part 0; no pole at s=1.
Values: S_{B2}(2)=0.041225135371401460096957..., S_{B2}(3)=0.00804121031901393984...;
ratios S/P_{Q(sqrt2)}=(0.0310939, 0.00710110), S/Z_Delta=(1.40165, 1.72063) change with s.
The exact bridge remains only the regulator/fundamental unit, not a Dirichlet-series identity.

## 5. Gu-Martin/newform counts, class groups, Cohen-Lenstra

- **Oldspace divisor law (PARI):** A(k,N)=dim S_k(Gamma_0(N))=sum_{M|N} tau(N/M) B(k,M) verified for k=2,4, 1<=N<=30. Examples: B(2,N) for N<=20 is 0,...,0,1,0,0,1,1,0,1,0,1,1; B(4,N) includes 1,1,1,1,1,1,2,1,3,2,2,1,4,1,4,1. Thus recovering newform counts from cusp dimensions requires enumerating divisors of N, i.e. the factorization that Gu-Martin's oracle theorem assumes; no new poly(log N) route.
- **Only exact newform-count relation found:** for imaginary quadratic K, the number of cusp weight-1 dihedral newforms is (h_K - |Cl(K)[2]|)/2 (nontrivial character pairs {chi,chi-bar} minus self-inverse genus characters). Computed table: D=-23 (h=3,[3]) -> 1; D=-47 (5,[5]) -> 2; D=-103 (5,[5]) -> 2; D=-120 (4,[2,2]) -> 0; D=-136 (4,[4]) -> 1; D=-104 (6,[6]) -> 2; D=-152 (6,[6]) -> 2. For D=-47 this matches the two trace pairs of 47.1.b.a. This is classical class field theory, not a Witten-zeta identity, and does not help factor arbitrary N.
- **Class-group character identity:** P_K(s)=(w_K/(h_K zeta(2s))) sum_{chi in Cl(K)^v} L_K(s,chi) has residue 12/(pi sqrt|D|) independent of h (checked for D=-23,-47,-103,-120,-136,-104: 0.796466, 0.557163, 0.376368, 0.348691, 0.327538, 0.374554). Nontrivial character data lives in finite parts/twists and requires knowing Cl(K); no fast factor or class-number leak.
- **Cohen-Lenstra sanity:** over 611 negative fundamental discriminants |D|<=2000, the empirical fractions with trivial p-part are 0.7021 (p=3) and 0.8216 (p=5), compared with CL products 0.5601 and 0.7603 (finite-size bias; no new statistical claim). Our exact Fourier/character identity sums over class-group characters and does not alter the CL measure or provide a factoring algorithm.
- **Explicit factoring/crypto boundary:** no key material, no attacks, no cryptanalytic instructions. Gu-Martin/Cohen-Lenstra remain theoretical/defensive; all computations here are small-scale identity checks. The open problem—a fast count A(k,N) or B(k,N) without factorization—is untouched by the Witten/ class-group identities.

## 6. Novelty and honesty notes

- **Classical/prior:** E8=E4, unitary-divisor/Epstein zeta of E8, Hecke theta series and CM L-functions, eta(4z)^2 eta(8z)^2 (Martin-Ono conductor-32 eta quotient), eta(4z)^6, eta(3z)^8 (corpus gem 5; Huber-Liu-McLaughlin-Ye-Yuan-Zhang), Epstein-Hurwitz/Bessel continuation, Lambert series, class field theory weight-1 dihedral forms, Cohen-Lenstra, Gu-Martin. A quick web check confirms the E8 primitive/unitary-divisor Dirichlet series and the conductor-32 eta quotient are known; no exact prior hit was found for the twisted Gaussian tree dictionary or the k=1,2,3 complete tower.
- **New packaging/identities here:** primitive E8 r_prim(n) and its rho/2 scaled-zero Dirichlet series (classical Mobius inversion repackaged); the complete twisted chi_k Gaussian tower for k mod 4 with explicit dictionary and exact Theta_2=4 eta(4z)^6, Theta_1=4 eta(4z)^2 eta(8z)^2, Theta_3=4 f_{4,32} theta identities; high-precision verification to 1e-14–1e-19; exact Epstein-Hurwitz continuation/ residue 1/sqrt(2) for anti-Fibonacci and exact Lambert/unit form for the Q(sqrt 2) spine; clean negatives on E8-Witten, interior area-angle Euler products, anti-Fibonacci/Q(sqrt2) Dirichlet identities, and newform-count/Witten relations.
- **Caveats:** all numerical checks are finite and analytic continuations/convergence are controlled at stated cutoffs; AFT root numbers were determined by direct comparisons at s=k0+1.7 (truncation-limited 1e-13–1e-15); level/weight identifications follow from classical CM theta theory and coefficient/functional-equation checks, not from LMFDB lookups or Lean formalization. No ~/lean files were touched; no sorry/formal proof claims are made.

## 7. Reproduce

```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round14_gems.py > experiments/output_round14_gems.txt
```

All numbers quoted above are in `experiments/output_round14_gems.txt`; the script uses only
mpmath, sympy, and cypari2 (PARI) and does not access `~/lean`.
