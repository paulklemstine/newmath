# Round 26 — Frontier 4: E₈ theta / primitive sieve, Leech vs E₈³, Ramanujan Δ, and the octonion ladder

**Date:** 2026-12-31 (round 26). **Script:** `../experiments/pythagorean_zeta_round26_e8.py`. **Output:** `../experiments/output_round26_e8.txt` (exit 0, < 1 s).
**Scope:** exact integer arithmetic for theta/Δ coefficients and direct lattice enumeration; mpmath 50-dps for special values. `~/lean` was **read-only and never modified**; all new files live under `~/newmath`. Catalog files `Novelty/SiegelWeilE8Theta*.lean` were inspected read-only.

## 0. Verdict in one box

1. **E₈ (classical, verified).** \(\theta_{E_8}=E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\), so \(Z_{E_8}(s)=240\zeta(s)\zeta(s-3)\)
(convergent \(\Re s>4\)). Direct enumeration of E₈ in standard coordinates matches \(r(n)=240\sigma_3(n)\) for \(n\le8\); the
primitive sieve \(r^{\rm prim}(n)=\sum_{d^2\mid n}\mu(d)r(n/d^2)=240n^3\prod_{p\mid n}(1+p^{-3})\) matches for \(n\le300\),
and \(Z_{E_8}^{\rm prim}=240\zeta(s)\zeta(s-3)/\zeta(2s)\) agrees with the Round-15 formulas, including \(Z^{\rm prim}(0)=2\),
\(Z^{\rm prim}(2)=-300/\pi^2\), \(Z^{\rm prim}(5)=3742200\zeta(5)/\pi^8\),
\(Z^{\rm prim}(6)=\frac{162162000}{691}\zeta(3)/\pi^6\). Rational scale \(\alpha\) (\(H=\mathrm{norm}^\alpha\)) sends the main
pole to \(4/\alpha\), the primitive residue to \(25200/(\alpha\pi^4)\), and the zeta-zero poles to \(s=\rho/(2\alpha)\)
(\(\Re s=1/(4\alpha)\) under RH): \(\alpha=1/4,1/2,1\) give lines \(\Re s=1,1/2,1/4\). **No discrepancy with Round 15** (its
\(25200/\pi^4\) is the *primitive* residue; the all-vector residue is \((8/3)\pi^4\)).
2. **Leech vs E₈³ (classical, verified).** Both are even unimodular rank-24 lattices, so
\(\theta_L\in M_{12}(\mathrm{SL}_2\mathbb Z)=\langle E_4^3,\Delta\rangle\). \(\theta_{E_8^3}=E_4^3\); Leech has no roots, so
\(\theta_\Lambda=E_4^3-720\Delta\). Equivalently \(\tau(n)=(\theta_{E_8^3}(n)-\theta_\Lambda(n))/720\). Exact \(\eta^{24}\)
coefficients reproduce \(\tau(1),\ldots,\tau(20)=1,-24,252,-1472,\ldots\) and all coefficients to \(n=300\); \(\tau\) is
multiplicative, satisfies the Hecke recurrence, and \(|\tau(p)|\le2p^{11/2}\) (exact check \(p\le300\), max ratio \(0.9594\))
plus \(|\tau(n)|\le d(n)n^{11/2}\) (\(n\le300\)). Both are consequences of Deligne's theorem; this is classical, not a new
proof of Ramanujan–Petersson.
3. **Primitive/quotient version (new explicit packaging, no new L-function).** The un-sieved difference is
\(Z_\Lambda-Z_{E_8^3}=-720L(\Delta,s)\) with \(L(\Delta,s)=\sum\tau(n)n^{-s}\) (entire, weight-12 Hecke \(L\)-function). The
primitive difference is
\[ Q(s):=Z_\Lambda^{\rm prim}(s)-Z_{E_8^3}^{\rm prim}(s)=\frac{Z_\Lambda(s)-Z_{E_8^3}(s)}{\zeta(2s)}=-720\,\frac{L(\Delta,s)}{\zeta(2s)}. \]
   Coefficients
\(b(n)=\sum_{d^2\mid n}\mu(d)(r_\Lambda(n/d^2)-r_{E_8^3}(n/d^2))=-720\sum_{d^2\mid n}\mu(d)\tau(n/d^2)\) were
checked exactly \(n\le300\); \(Q(12)=-716.0714162\ldots\), \(Q(10)=-705.4618706\ldots\) match direct partial
sums. \(Q\) is meromorphic, **has no main pole**, has poles at \(\rho/2\) (\(\Re=1/4\) under RH), zeros at the
nontrivial zeros of \(L(\Delta,s)\) (\(\Re=6\) unnormalized under RH), a zero at \(s=0\) and at \(s=1/2\), and
is regular at \(s=-k\) (\(k\ge1\)) by cancellation of trivial zeros. It does **not** turn Δ's zeros into
poles; it adds scaled ζ-poles. To put Δ's zeros on \(\Re=1/2\) one must normalize coefficients by
\(n^{-11/2}\) as in Round 16; \(Q(s+11/2)=-720L_{\rm norm}(s)/\zeta(2s+11)\), not Round 16's denominator.
4. **Octonions/E₈ (correction).** \(\mathbb R\to\mathbb C\to\mathbb H\to\mathbb O\) is the
normed-division-algebra ladder, but the lattice ladder is not a maximal-order ladder for \(\mathbb O\).
Hurwitz quaternions \(\mathcal H=D_4^*\) give the rank-4 \(D_4\) theta (Round 25), not E₈;
\(E_8\cong\{(\alpha,\beta)\in\mathcal H^2:\alpha\equiv\beta\pmod{(1+i)\mathcal H}\}\) was verified by shell
counts \(n\le6\). Integral octonions (Coxeter–Kirmse/octavians) do model E₈ (240 units = 240 roots), but
octonions are nonassociative, so there is no associative order/ideal zeta distinct from the E₈ lattice theta;
its zeta is just \(Z_{E_8}=240\zeta(s)\zeta(s-3)\).
5. **Tree/lattice-norm claim: honest negative.** \(\tau(n)\) is a linear combination of two positive
24-dimensional lattice shell counts, not a tree count. No Berggren/tree structure or new Ramanujan–Petersson
mechanism is produced; the cancellation is the standard Eisenstein-minus-cusp modular-form identity. **No new
L-function, RH progress, or new bound beyond Deligne is claimed.**

## 1. E₈ identities, primitive sieve, and rational scale shifts

**Theta identity (classical).** With \(q=e^{2\pi iz}\) and \(r_L(n)=\#\{v\in L:(v,v)=2n\}\), \(E_8\) is even
unimodular of rank 8, hence \(\theta_{E_8}\in M_4(\mathrm{SL}_2\mathbb Z)\). The space \(M_4\) is
one-dimensional, spanned by \(E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\) (normalized constant term 1), so
\(\theta_{E_8}=E_4\); the 240 norm-2 roots match the \(q\) coefficient. This is the rank-8 Siegel–Weil
identity (single genus class) and is classical. Direct enumeration in the standard coordinate model
\(E_8=\{x\in\mathbb Z^8:\sum x_i\in2\mathbb Z\}\cup\{x\in(\mathbb Z+\frac12)^8:\sum x_i\in2\mathbb Z\}\) gave
\(240,2160,6720,17520,30240,60480,82560,140400\) for \(n=1,\ldots,8\), exactly \(240\sigma_3(n)\) (output
section 1).

**Dirichlet series and poles.** Euler product gives, for \(\Re s>4\),
\[ Z_{E_8}(s)=\sum_{n\ge1}240\sigma_3(n)n^{-s}=240\zeta(s)\zeta(s-3). \]
The apparent pole of \(\zeta(s)\) at \(s=1\) is cancelled by \(\zeta(-2)=0\); \(Z_{E_8}\) has a single simple pole at \(s=4\),
with
\[ \operatorname{Res}_{s=4}Z_{E_8}=(8/3)\pi^4,\qquad \operatorname{Res}_{s=4}Z_{E_8}^{\rm prim}=\frac{240\zeta(4)}{\zeta(8)}=\frac{25200}{\pi^4}, \]
and summatory constant \(\operatorname{Res}^{\rm prim}/4=6300/\pi^4\). The exact values \(Z_{E_8}(1)=-60\zeta(3)/\pi^2\),
\(Z_{E_8}^{\rm prim}(1)=-360\zeta(3)/\pi^4\), \(Z_{E_8}^{\rm prim}(0)=2\), \(Z^{\rm prim}(2)=-300/\pi^2\),
\(Z^{\rm prim}(5)=3742200\zeta(5)/\pi^8\), \(Z^{\rm prim}(6)=\frac{162162000}{691}\zeta(3)/\pi^6\) were evaluated to 30–50
digits and match Round 15 (output section 1; the \(s=5,6\) partial sums to \(N=5000\) have the expected \(O(N^{1-s})\) tail).

**Primitive sieve.** Every nonzero vector is \(v=d\,w\) with \(w\) primitive, so \(r(n)=\sum_{d^2\mid n}r^{\rm prim}(n/d^2)\)
and Möbius inversion gives \(r^{\rm prim}(n)=\sum_{d^2\mid n}\mu(d)r(n/d^2)\). For \(n=p^a\),
\[ r^{\rm prim}(p^a)=240\bigl(\sigma_3(p^a)-\sigma_3(p^{a-2})\bigr)=240p^{3a-3}(p^3+1)=240\,n^3(1+p^{-3}), \]
and multiplicativity yields
\[ r^{\rm prim}(n)=240n^3\prod_{p\mid n}(1+p^{-3}),\qquad Z_{E_8}^{\rm prim}(s)=\frac{240\zeta(s)\zeta(s-3)}{\zeta(2s)}. \]
Both formulas were verified exactly for \(n\le300\). Singularities: \(Z_{E_8}^{\rm prim}(s)=240\zeta(s)\zeta(s-3)/\zeta(2s)\)
has the main simple pole at \(s=4\) (residue \(25200/\pi^4\)), a zero at \(s=1/2\) (pole of \(\zeta(2s)\)), and simple poles
at \(s=\rho/2\) for nontrivial zeros \(\rho\) of \(\zeta\) (provided \(240\zeta(\rho/2)\zeta(\rho/2-3)\ne0\)); under RH these
lie on \(\Re s=1/4\). At \(s=0\), \(Z^{\rm prim}(0)=Z(0)/\zeta(0)=(-1)/(-1/2)=2\) universally; at \(s=-k\) (\(k\ge1\)) the
trivial zero of \(\zeta(2s)\) is cancelled by a trivial zero of the numerator. This reproduces Round 15 exactly.

**Rational scale shifts.** In the Round-24 convention, let \(H=\mathrm{norm}^\alpha\) (\(\alpha\in\mathbb Q_{>0}\)); since
norm is degree 2 in lattice coordinates,
\[ Z_{E_8}^{(\alpha)}(s):=Z_{E_8}(\alpha s)=240\zeta(\alpha s)\zeta(\alpha s-3),\qquad Z_{E_8}^{(\alpha),\rm prim}(s)=\frac{240\zeta(\alpha s)\zeta(\alpha s-3)}{\zeta(2\alpha s)} . \]
It converges for \(\Re s>4/\alpha\); the main pole is at \(s=4/\alpha\) with residues \((8/3)\pi^4/\alpha\) (all) and
\(25200/(\alpha\pi^4)\) (primitive); zeta-zero poles are at \(s=\rho/(2\alpha)\), i.e. on \(\Re s=1/(4\alpha)\) under RH;
\(Z^{(\alpha),\rm prim}(0)=2\) and there is a zero at \(s=1/(2\alpha)\). Output table:

| \(\alpha\) | main pole \(4/\alpha\) | primitive residue | primitive zeta-pole line |
|---:|---:|---:|---:|
| \(1/4\) | 16 | \(100800/\pi^4\) | \(\Re s=1\) (poles \(s=2\rho\)) |
| \(1/2\) | 8 | \(50400/\pi^4\) | \(\Re s=1/2\) (poles \(s=\rho\)) |
| \(1\) | 4 | \(25200/\pi^4\) | \(\Re s=1/4\) (poles \(s=\rho/2\)) |

Thus \(\alpha=1/2\) places the primitive poles exactly at the Riemann zeros \(s=\rho\) on \(\Re s=1/2\), while \(\alpha=1/4\)
places them at \(s=2\rho\) on \(\Re s=1\) (outside the critical strip). As in Round 15/24 this is an exact singularity
dictionary, not an RH proof.

## 2. Leech vs E₈³ and Ramanujan Δ

**Modular-form proof (classical).** \(\theta_{E_8^3}=\theta_{E_8}^3=E_4^3\in M_{12}(\mathrm{SL}_2\mathbb Z)\). The space
\(M_{12}\) has dimension 2 with basis \(\{E_4^3,\Delta\}\), where
\(\Delta=\eta^{24}=q\prod_{n\ge1}(1-q^n)^{24}=\sum_{n\ge1}\tau(n)q^n=q-24q^2+252q^3-\cdots\). Hence for any even unimodular
rank-24 lattice \(L\),
\[ \theta_L=E_4^3+c_L\Delta,\qquad c_L=r_L(1)-720, \]
because the \(q\)-coefficient of \(E_4^3\) is \(3\cdot240=720\) and that of \(\Delta\) is 1. The Leech lattice
\(\Lambda_{24}\) is rootless (\(r_\Lambda(1)=0\)), so
\[ \boxed{\;\theta_{\Lambda_{24}}=E_4^3-720\Delta\;} \]
(normalization checked: \(q\)-coefficient \(720-720=0\), \(q^2\)-coefficient \(196560\), \(q^3\)-coefficient \(16773120\),
matching the classical Leech theta series). Consequently, coefficientwise,
\[ \tau(n)=\frac{\theta_{E_8^3}(n)-\theta_{\Lambda_{24}}(n)}{720},\qquad Z_\Lambda(s)-Z_{E_8^3}(s)=-720\,L(\Delta,s),\quad L(\Delta,s)=\sum_{n\ge1}\tau(n)n^{-s}. \]
The script computed \(\tau(n)\) independently from \(\eta^{24}\) to \(n=300\) and compared with
\((E_4^3-\theta_\Lambda)/720\): zero mismatches. The first 20 exact values are
\[ 1,-24,252,-1472,4830,-6048,-16744,84480,-113643,-115920,534612,-370944,-577738,401856,1217160,987136,-6905934,2727432,10661420,-7109760, \]
matching the known Ramanujan values. Multiplicativity and the Hecke recurrence
\(\tau(p^{a+1})=\tau(p)\tau(p^a)-p^{11}\tau(p^{a-1})\) were verified on the tested range. This is the classical
Niemeier/Siegel–Weil description; no new modular form is produced.

**Explicit Eisenstein/cusp decomposition.** The classical identities \(E_4^3-E_6^2=1728\Delta\) and
\(E_4^3=E_{12}+\frac{432000}{691}\Delta\), where \(E_{12}=1+\frac{65520}{691}\sum\sigma_{11}(n)q^n\), were checked exactly
(\(n\le300\) and rational coefficients \(n\le30\)). Hence
\[ \theta_\Lambda=E_{12}-\frac{65520}{691}\Delta,\qquad Z_{E_8^3}(s)=\frac{65520}{691}\zeta(s)\zeta(s-11)+\frac{432000}{691}L(\Delta,s), \]
\[ Z_\Lambda(s)=\frac{65520}{691}\zeta(s)\zeta(s-11)-\frac{65520}{691}L(\Delta,s),\qquad Z_\Lambda-Z_{E_8^3}=-720L(\Delta,s). \]
Both individual theta zetas have the same simple Eisenstein pole at \(s=12\) (residue \(\frac{65520}{691}\zeta(12)\)); their
difference cancels it completely. (The first cusp opportunity for even unimodular theta series is rank 24: in ranks 8 and 16,
\(M_4\) and \(M_8\) are one-dimensional, so \(E_8\) and \(E_8\oplus E_8/D_{16}^+\) have identical theta series \(E_4\) and
\(E_4^2\).)

**Ramanujan–Petersson / Deligne checks (classical theorem + numerics).** Deligne's theorem (for this level-1 weight-12
eigenform) gives \(|\tau(p)|\le2p^{11/2}\) for primes and \(|\tau(n)|\le d(n)n^{11/2}\) in general; equivalently
\(|\lambda(p)|\le2\) for \(\lambda(n)=\tau(n)n^{-11/2}\). Exact integer checks \(|\tau(p)|^2\le4p^{11}\) hold for every prime
\(p\le300\) (and the general bound for all \(n\le300\)); \(\max_{p\le300}|\tau(p)|/(2p^{11/2})=0.959407\) at \(p=103\). The
script does not prove Deligne's theorem; it verifies its numerical content on the computed shell difference. **Honest
assessment of "tree/lattice norms":** the coefficients are differences of positive shell counts
\(r_{E_8^3}(n),r_\Lambda(n)\asymp c\,n^{11}\), and \(\tau\) is the small cusp residual after Eisenstein cancellation. There is
no known tree parametrizing Leech or E₈³ shells and no new Ramanujan–Petersson mechanism here; any "tree" language would be
metaphorical.

## 3. Primitive/quotient versions: exact singularity structure

The primitive difference of theta series is
\[ Q(s)=\frac{Z_\Lambda(s)-Z_{E_8^3}(s)}{\zeta(2s)}=Z_\Lambda^{\rm prim}(s)-Z_{E_8^3}^{\rm prim}(s)=-720\,\frac{L(\Delta,s)}{\zeta(2s)} . \]
Coefficientwise, with \(d(n)=r_\Lambda(n)-r_{E_8^3}(n)=-720\tau(n)\),
\[ b(n)=\sum_{d^2\mid n}\mu(d)d(n/d^2)=-720\sum_{d^2\mid n}\mu(d)\tau(n/d^2),\qquad Q(s)=\sum_{n\ge1}b(n)n^{-s}. \]
Exact verification for \(n\le300\): zero mismatches. First values:
\(b(1),\ldots,b(8)=-720,17280,-181440,1060560,-3477600,4354560,12055680,-60842880\). Numeric partial sums at \(s=12,10\)
(where the series converges absolutely since \(L(\Delta,s)\) converges for \(\Re s>13/2\)) agree with
\(-720L(\Delta,s)/\zeta(2s)\) to \(\le5\times10^{-13}\). Singularity dictionary:

- **No main pole.** \(Z_\Lambda-Z_{E_8^3}=-720L(\Delta,s)\) is entire; dividing by \(\zeta(2s)\) creates no pole at \(s=12\).
- **Poles from the sieve:** at \(s=\rho/2\), \(\rho\) a nontrivial zero of \(\zeta\); simple with residue
  \(-720\,L(\rho/2,\Delta)/(2\zeta'(\rho))\), on \(\Re s=1/4\) under RH (and under RH for \(\Delta\), \(L(\rho/2,\Delta)\ne0\)
  because \(\rho/2\) has real part \(1/4\) while Δ's nontrivial zeros then have real part 6; no cancellation expected).
- **Zero from the sieve:** at \(s=1/2\), since \(1/\zeta(2s)\) vanishes at \(2s=1\); also at \(s=0\) because \(L(0,\Delta)=0\)
  (trivial zero of the unnormalized cusp \(L\)-function) while \(\zeta(0)=-1/2\).
- **Trivial-zero cancellation:** at \(s=-k\), \(k\ge1\), both \(L(\Delta,s)\) (trivial zero) and \(\zeta(2s)\) (trivial zero)
  vanish simply, so \(Q\) is regular there.
- **Zeros of Δ:** the nontrivial zeros of \(L(\Delta,s)\) remain zeros of \(Q\) (under RH at \(\Re s=6\) in the unnormalized
  variable, not at \(\Re s=1/4\)), unless they collide with a pole \(\rho/2\). Thus \(Q\) is a meromorphic object with **scaled
  zeta poles at \(1/4\) and Δ zeros at \(6\)** — two different vertical scales. This is the honest answer: the naive primitive
  sieve does not isolate Δ as a pole-zero object on one critical line; it is a mixed-scale quotient.

**Relation to Round 16.** Round 16 used normalized coefficients \(\lambda(n)=\tau(n)n^{-11/2}\) and
\(Z_{\Delta,2}(s)=L_{\rm norm}(s)/\zeta(2s)\), where \(L_{\rm norm}(s)=L(\Delta,s+11/2)\). Its poles are at \(\rho/2\) and its
Δ zeros at \(\Re s=1/2\). The direct lattice primitive quotient is \(Q(s)=-720L(\Delta,s)/\zeta(2s)\). Shifting does **not**
identify them:
\[ Q(s+11/2)=-720\,\frac{L_{\rm norm}(s)}{\zeta(2s+11)}, \]
so the denominator is shifted as well. To match Round 16 one must normalize the lattice coefficients by \(n^{-11/2}\) before
sieving (changing the primitive coefficient law), or use the shifted denominator \(\zeta(2s-11)\). This is the precise
rational-scale caveat; the Leech–E₈³ difference gives a concrete lattice example of the Round-16 cusp-quotient phenomenon, but
no new analytic mechanism.

## 4. Octonions, Hurwitz quaternions, and E₈: correcting the ladder

- **Hurwitz quaternions \(\mathcal H\).** \(\mathcal H=\{q=(A+Bi+Cj+Dk)/2:A\equiv B\equiv C\equiv D\pmod2\}=D_4^*\), norm
  \(N(q)=q\bar q\). Its norm theta is \(\theta_{\mathcal H}=\theta_{D_4}=1+24\sum\sigma_1^{\rm odd}(n)q^n\), with
  \(Z_{\mathcal H}=24(1-2^{1-s})\zeta(s)\zeta(s-1)\) (Round 25). It is rank 4, **not E₈**.
- **Associative bridge to E₈.** Take \[ E_8\cong\{(\alpha,\beta)\in\mathcal H^2:\alpha\equiv\beta\pmod{(1+i)\mathcal H}\}, \]
  with norm \(N(\alpha)+N(\beta)\); the sublattice has index 4 in \(\mathcal H^2\), hence is even unimodular of rank 8, and
its theta is \(E_4\) by the same modular-form argument. Direct shell enumeration of this \(\mathcal H^2\)-model for \(n\le6\)
gives \(240,2160,6720,17520,30240,60480=240\sigma_3(n)\) (output section 4).
- **Octonions \(\mathbb O\).** The Cayley–Dickson double of \(\mathbb H\) is a normed division algebra with multiplicative
  norm (composition algebra), but it is **nonassociative**. Consequently "maximal order of octonions" is not an order-theoretic
  object: there are no two-sided ideals/orders or unique factorization in the associative sense, so no octonion
  class-number/ideal zeta ladder exists. Integral octonions (Coxeter–Kirmse rings / octavians) do form an E₈ lattice model with
  240 norm-1 units corresponding to the 240 roots, but its norm theta/zeta is just the E₈ theta/zeta above. There is no separate
  octonion zeta and no new object beyond \(Z_{E_8}=240\zeta(s)\zeta(s-3)\).
- **Blueprint wording corrections.** Replace "\(\mathbb O\) (E₈ lattice maximal order)" by "integral octonions /
  Coxeter–Kirmse E₈ model (nonassociative; not a maximal order)". "E₈ norm zeta \(240\zeta(s)\zeta(s-3)\)" is correct as the
  lattice theta, not an octonion-specific zeta. The 16D statement is correct if "weight 8" is understood (\(\dim M_8=1\), so
  \(E_8\oplus E_8\) and \(D_{16}^+\) are isospectral with theta \(E_4^2\)). The 24D statement is correct: for any Niemeier
  lattice \(L\), \(\theta_L=E_4^3+(r_L(1)-720)\Delta\); Leech is the rootless choice \(c=-720\), giving the clean Δ isolation.
  No "octonion zeta" or extra octonion symmetry is needed.

## 5. Status separation and novelty audit

**Classical/proved (not new here).** \(\theta_{E_8}=E_4\) (Jacobi/Siegel–Weil; dimension \(M_4=1\));
\(Z_{E_8}=240\zeta(s)\zeta(s-3)\) (Euler product of \(\sigma_3\)); \(Z_{E_8}^{\rm prim}=Z_{E_8}/\zeta(2s)\) and primitive
count formula (Möbius; Round 15; Nowak/Huxley–Nowak; Kane–Xue); \(\theta_{\Lambda_{24}}=E_4^3-720\Delta\) and
\(\theta_{E_8^3}=E_4^3\) (Niemeier classification/Conway–Sloane; dimension \(M_{12}=2\)); \(E_4^3-E_6^2=1728\Delta\),
\(E_4^3=E_{12}+\frac{432000}{691}\Delta\); \(\tau(n)\) from \(\eta^{24}\) (Ramanujan) and Deligne's bound
\(|\tau(p)|\le2p^{11/2}\); \(\mathcal H=D_4^*\) theta and integral-octonion E₈ model (Round 25; Coxeter/Kirmse).

**New in this round (explicit packaging/verification only).** (i) Exact coefficient and enumeration verification of the E₈
primitive sieve, special values, and rational-scale \(\alpha=1/4,1/2,1\) table consistent with Round 15/24; (ii) explicit
verification of \(\theta_\Lambda=E_4^3-720\Delta\), \(\tau\) recovered to \(n=300\), Deligne-bound table; (iii) the
primitive-difference quotient \(Q=-720L(\Delta,s)/\zeta(2s)\) as an explicit mixed-scale meromorphic object with its full
pole/zero dictionary and the relation to Round-16 \(Z_{\Delta,2}\) (showing why normalization is needed); (iv) the
\(\mathcal H^2\) congruence realization of E₈ verified by direct shell counts; (v) correction of the blueprint's octonion
"maximal order" and "octonion zeta" language, and an honest negative on tree interpretations.

**Literature/prior art.** Catalog `Novelty/SiegelWeilE8Theta*.lean` (read-only) formalizes only the arithmetic coefficient
backbone \(r_{E_8}(n)=240\sigma_3(n)\) and Hecke identities for \(\sigma_3\), not analytic theta/Dirichlet series (consistent
with Round-9/10 audit). The primitive quotient \(Z/\zeta(2s)\) and its scaled zeros at \(\rho/2\) are classical (Round 15
references). Leech/E₈³ theta and Δ isolation are textbook modular forms; the Ramanujan–Petersson bound is Deligne's theorem.
No claim of a new L-function, new Euler product, new bound, RH/GRH theorem, or octonion zeta is made.

**Reproduce.**
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round26_e8.py > experiments/output_round26_e8.txt
```
Finite checks are exact integer identities/enumerations to the stated ranges and 50-digit special-value evaluations; the
pole/zero lists assume simplicity and non-cancellation of zeros as stated, with RH used only to locate lines. `~/lean` was
untouched.
