# Round 24 — Rational rescaling and zeta-isolation for the Berggren / Gaussian tree

**Date:** 2026-12-31. **Scope:** read-only audit of `round24/paper-submitted.tex`; all new work under `~/newmath`, nothing in `~/lean` touched.
**Script / output:** `../experiments/pythagorean_zeta_round24_rescaling.py` → `../experiments/output_round24_rescaling.txt` (exit 0, ~3 s).

## 0. Verdict box (paper corrections)

1. **Variable scaling.** With the paper's own height $\sqrt c$ and exponent $s$,
   \[
   \sum_{(m,n)\ne(0,0)}(m^2+n^2)^{-s/2}=4\zeta(s/2)L(s/2,\chi_{-4}),
   \]
   **not** $4\zeta(s)L(s,\chi_{-4})$. The paper's Eq. (63) is off by the substitution $s\mapsto s/2$.
2. **Primitive lattice series.** Dividing by $\zeta(s)$ gives
   $Z_{\rm prim}(s)=4\zeta(s/2)L(s/2,\chi_{-4})/\zeta(s)$, **not** $4L(s,\chi_{-4})$.
   (The standard primitive Dedekind series with norm^{-u} is $4\zeta(u)L(u,\chi)/\zeta(2u)$; with $u=s/2$ this is $4\zeta(s/2)L(s/2,\chi)/\zeta(s)$.)
3. **The tree is not the primitive lattice.** The exact identity is
   \[
   8Z_{\mathcal T}^{1/2}(s)+4=S_{\rm odd}(s)=\frac{Z_{\rm prim}(s)}{1+2^{-s/2}}
   =\frac{4\zeta(s/2)L(s/2,\chi_{-4})}{(1+2^{-s/2})\zeta(s)}.
   \]
   The paper drops both the parity factor $(1+2^{-s/2})$ and the affine shift $-1/2$ (units), and omits $\zeta(s/2)$ in the numerator.
4. **$\alpha=1/2$ does not “cancel $\zeta(s)$ cleanly.”** The exact formula is
   \[
   Z_{\mathcal T}^{1/2}(s)=\frac12\left(
   \frac{\zeta(s/2)L(s/2,\chi_{-4})}{(1+2^{-s/2})\zeta(s)}-1\right),
   \]
   so $\zeta(s)$ sits in the **denominator**: nontrivial zeros $\rho$ of $\zeta$ become poles at $s=\rho$ (on $\operatorname{Re}s=1/2$ under RH), not cancellation. Trivial zeros of $\zeta(s)$ are cancelled by zeros of the numerator.
5. **All-triples quotient.** Linear scalings $(ka,kb,kc)$ (all integer triples) at $\alpha=1/2$ have ratio $\zeta(s/2)$. Square scalings $(k^2a,k^2b,k^2c)$ (parameter scalings $(km,kn)$) have ratio $\zeta(s)$ but are **not** all integer triples. The paper mixes these in Eq. (tree_ratio) and its proof.
6. **No RH proof and no pure isolation from the tree alone.** $\zeta$ is isolated only as a quotient involving a lattice series (full Gaussian, odd, or primitive). Exact singularity transfer is unconditional in location, conditional in non-cancellation; it does not prove RH.

---

## 1. Exact tree zeta, general rational rescaling, poles and zeros

For primitive triples $(a,b,c)=(m^2-n^2,2mn,m^2+n^2)$ with
$m>n>0,\ \gcd(m,n)=1,\ m+n$ odd, put
\[
Z_{\mathcal T}(w):=\sum_{(a,b,c)\in\mathcal T}c^{-w}
=\sum_{\rm seeds}(m^2+n^2)^{-w},\qquad \operatorname{Re}w>1.
\]
The exact closed form (results/berggren-zeta-closed-form.md) is
\[
Z_{\mathcal T}(w)=\frac12\left(\frac{\zeta(w)L(w,\chi_{-4})}
{(1+2^{-w})\zeta(2w)}-1\right),\qquad L(w,\chi_{-4})=\beta(w).
\tag{1}
\]
Quick derivation of the relation needed below: primitive odd-norm Gaussian integers
$z=m+ni$ give $S_{\rm odd}(w)=4+8Z_{\mathcal T}(w)$; their Euler product is
$4\prod_{p\equiv1(4)}(1+p^{-w})/(1-p^{-w})=4\zeta(w)L(w,\chi_{-4})/((1+2^{-w})\zeta(2w))$.

**Rational-scale principle.** For any $\alpha\in\mathbb Q_{>0}$ define the height $H_\alpha=c^\alpha$. Then identically
\[
Z_{\mathcal T}^{\alpha}(s):=\sum_{c}c^{-\alpha s}=Z_{\mathcal T}(\alpha s)
=\frac12\left(\frac{\zeta(\alpha s)L(\alpha s,\chi_{-4})}
{(1+2^{-\alpha s})\zeta(2\alpha s)}-1\right),
\tag{2}
\]
absolutely convergent for $\operatorname{Re}s>1/\alpha$ (meromorphic on $\mathbb C$).

**Poles of (2) for general $\alpha>0$** (all simple generically):
- $s=1/\alpha$, from the pole of $\zeta(\alpha s)$, with residue $1/(2\pi\alpha)$;
- $s=\rho/(2\alpha)$ for every nontrivial zero $\rho$ of $\zeta$ (from $1/\zeta(2\alpha s)$): under RH these lie on $\operatorname{Re}s=1/(4\alpha)$; pole order equals the zero multiplicity unless $\zeta(\rho/2)L(\rho/2,\chi)=0$;
- $s=-i\pi(2m+1)/(\alpha\ln2)$ ($m\in\mathbb Z$), from $1+2^{-\alpha s}=0$, on $\operatorname{Re}s=0$;
- **no poles at negative integers**: at $w=\alpha s=-n$, the denominator zero $\zeta(2w)=0$ is simple, while the numerator $\zeta(w)L(w,\chi)$ has a simple zero (from $\zeta$ for even $n$, from $L(\cdot,\chi)$ for odd $n$). Trivial zeros cancel. Also $w=1/2$ is regular (zero of $1/\zeta(2w)$): $Z_{\mathcal T}(1/2)=-1/2$.
- **zeros:** $Z_{\mathcal T}^{\alpha}(s)$ is *not* zero at zeros of $\zeta$ or $L$; there $F(\alpha s)=0$ so $Z_{\mathcal T}^{\alpha}=-1/2$. Its zeros solve
  $\zeta(\alpha s)L(\alpha s,\chi)=(1+2^{-\alpha s})\zeta(2\alpha s)$.

**Special values:** $Z_{\mathcal T}(0)=-\tfrac38$; $Z_{\mathcal T}(1/2)=-\tfrac12$;
$Z_{\mathcal T}(2)=0.056840309066158244\ldots$; $Z_{\mathcal T}(3)=0.008832357288282986\ldots$; negative integers are regular (e.g. $Z_{\mathcal T}(-1)=-0.367006\ldots$).

### The $\alpha=\tfrac12$ case (height $\sqrt c$)
Put $w=s/2$ in (1):
\[
\boxed{\;Z_{\mathcal T}^{1/2}(s)=\frac12\left(
\frac{\zeta(s/2)L(s/2,\chi_{-4})}{(1+2^{-s/2})\zeta(s)}-1\right)\;}
\qquad(\operatorname{Re}s>2),
\tag{3}
\]
with meromorphic continuation to $\mathbb C$ through the displayed formula:
- **simple pole at $s=2$**, residue $1/\pi$ (from $\zeta(s/2)$, since $\zeta(2)$ and $L(1,\chi)$ are finite);
- **poles at $s=\rho$ for every nontrivial zero $\rho$ of $\zeta$** (from $1/\zeta(s)$), each on $\operatorname{Re}s=1/2$ under RH, of order equal to the multiplicity of $\rho$ unless the numerator vanishes. For simple $\rho$,
  \[
  \operatorname{Res}_{s=\rho}Z_{\mathcal T}^{1/2}(s)
  =\frac12\,\frac{\zeta(\rho/2)L(\rho/2,\chi_{-4})}
  {(1+2^{-\rho/2})\zeta'(\rho)}.
  \tag{4}
  \]
  Under RH, $\rho/2$ has real part $1/4$, so $\zeta(\rho/2)\neq0$; under GRH for $L(\cdot,\chi_{-4})$, $L(\rho/2,\chi_{-4})\neq0$. Thus the numerator does **not** vanish/cancel at nontrivial zeros under RH+GRH. Numerically for the first five zeros: $|{\rm Res}|=0.8782,\,0.3727,\,0.8212,\,1.2432,\,0.3861$ (all nonzero; see output).
- **trivial zeros $s=-2,-4,\ldots$ do not give poles:** at $s=-2n$, the denominator $\zeta(s)$ has a simple zero and the numerator has a simple zero ($L(-n,\chi)$ for $n$ odd, $\zeta(-n)$ for $n$ even). They cancel; $Z_{\mathcal T}^{1/2}$ is regular there.
- **zero at $s=1$** from the pole of $\zeta(s)$: $1/\zeta(s)\to0$, so $Z_{\mathcal T}^{1/2}(1)=-1/2$ (regular). At $s=0$: $-3/8$.
- **local poles** from $1+2^{-s/2}=0$: $s=-2i\pi(2m+1)/\ln2$ on $\operatorname{Re}s=0$.
- **zeros:** $\zeta(s/2)=0$ or $L(s/2,\chi)=0$ do not give zeros (value $-1/2$); zeros solve $\zeta(s/2)L(s/2,\chi)=(1+2^{-s/2})\zeta(s)$.

So at $\alpha=1/2$, exactly the **nontrivial zeros** $\rho$ of $\zeta$ become poles at $s=\rho$; the factor $1/\zeta(s)$ is the mechanism. This is an exact singularity dictionary, not a proof of RH.

---

## 2. Gaussian lattice series, parity factor, and the correct working identity

For $\operatorname{Re}s>2$ (equivalently $u=s/2$ with $\operatorname{Re}u>1$) define
\[
\begin{aligned}
Z_{\rm all}(s)&:=\sum_{(m,n)\in\mathbb Z^2\setminus\{0\}}(m^2+n^2)^{-s/2},\\
Z_{\rm prim}(s)&:=\sum_{\gcd(m,n)=1}(m^2+n^2)^{-s/2},\\
Z_{\rm odd}(s)&:=\sum_{m+n\ \rm odd}(m^2+n^2)^{-s/2},\\
S_{\rm odd}(s)&:=\sum_{\substack{\gcd(m,n)=1\\ m+n\ \rm odd}}(m^2+n^2)^{-s/2}\quad(\text{includes }\pm1,\pm i).
\end{aligned}
\]
With $u=s/2$:
\[
\begin{aligned}
Z_{\rm all}(s)&=4\zeta(u)L(u,\chi)=4\zeta(s/2)L(s/2,\chi),\\
Z_{\rm prim}(s)&=\frac{Z_{\rm all}(s)}{\zeta(2u)}=\frac{Z_{\rm all}(s)}{\zeta(s)}
=\frac{4\zeta(s/2)L(s/2,\chi)}{\zeta(s)},\\
Z_{\rm odd}(s)&=(1-2^{-u})Z_{\rm all}(s)=4(1-2^{-s/2})\zeta(s/2)L(s/2,\chi),\\
S_{\rm odd}(s)&=\frac{Z_{\rm prim}(s)}{1+2^{-u}}
=\frac{4\zeta(s/2)L(s/2,\chi)}{(1+2^{-s/2})\zeta(s)}.
\end{aligned}
\tag{5}
\]
Here $Z_{\rm odd}/Z_{\rm all}=1-2^{-s/2}$ is the parity/Euler local factor at $2$ (odd norms $m+n$ odd); $Z_{\rm prim}=(1+2^{-s/2})S_{\rm odd}$ splits primitive pairs into opposite parity (odd norm) and both-odd (norm $2\times$ odd norm, contributing $2^{-u}S_{\rm odd}$).

**Tree vs odd primitive lattice.** Summing (1) at $w=u=s/2$ gives the exact identity
\[
8Z_{\mathcal T}^{1/2}(s)+4=S_{\rm odd}(s)
=\frac{Z_{\rm prim}(s)}{1+2^{-s/2}}
=\frac{Z_{\rm odd}(s)}{(1-2^{-s})\zeta(s)}.
\tag{6}
\]
This is the **correct working identity**: the affine combination $8Z_{\mathcal T}^{1/2}+4$ (not $Z_{\mathcal T}^{1/2}$ itself) is the primitive odd-norm lattice series. The paper's claimed
$Z_{\rm prim}(s)=4L(s,\chi)$ and
$Z_{\mathcal T}(s)=\frac{2}{1+2^{-s/2}}L(s,\chi)$ are both wrong (numerical discrepancies at $s=3,4,5$ are $3.64,1.61,0.92$ and $-1.24,-1.53,-1.67$ respectively; output).

**Isolation of $\zeta$.** From (5)–(6),
\[
\boxed{\;\zeta(s)=\frac{Z_{\rm all}(s)}{Z_{\rm prim}(s)}
=\frac{Z_{\rm all}(s)}{(1+2^{-s/2})\,(8Z_{\mathcal T}^{1/2}(s)+4)}
=\frac{Z_{\rm odd}(s)}{(1-2^{-s})\,(8Z_{\mathcal T}^{1/2}(s)+4)}.\;}
\tag{7}
\]
Equivalently $Z_{\rm all}/Z_{\rm prim}=\zeta(s)$ is exact and elementary (Möbius scaling), but it uses the full Gaussian lattice. The tree alone determines only
$S_{\rm odd}=8Z_{\mathcal T}^{1/2}+4$, which contains $\zeta(s/2)L(s/2,\chi)/\zeta(s)$; it cannot by itself separate $\zeta(s)$ from $L(s/2,\chi)$ or $\zeta(s/2)$. The quotient in (7) is a tautological rewriting of the Euler product, not new analytic information about zeros.

---

## 3. All integer triples: linear vs square (parameter) scalings

**Linear scalings** $(A,B,C)=(ka,kb,kc)$ ($k\ge1$, primitive root $(a,b,c)\in\mathcal T$) give **all** integer Pythagorean triples uniquely. With height $\sqrt C$ and exponent $s$:
\[
Z_{\mathcal T_{\rm all}}^{\rm lin}(s)
=\sum_{k\ge1}\sum_{(a,b,c)\in\mathcal T}(kc)^{-s/2}
=\zeta(s/2)\,Z_{\mathcal T}^{1/2}(s)
=\frac{\zeta(s/2)}{2}\left(
\frac{\zeta(s/2)L(s/2,\chi)}{(1+2^{-s/2})\zeta(s)}-1\right).
\tag{8}
\]
Thus the ratio to the primitive tree is $\zeta(s/2)$ (zeros at $s=2\rho$, on $\operatorname{Re}s=1$ under RH), **not** $\zeta(s)$. At general $\alpha$, $Z_{\rm all,lin}^{\alpha}(s)=\zeta(\alpha s)Z_{\mathcal T}^{\alpha}(s)$; only at $\alpha=1$ unscaled does the quotient equal $\zeta(w)$.

**Parameter (square) scalings** $(m,n)\mapsto(km,kn)$ send $c\mapsto k^2c$ and produce triples $(k^2a,k^2b,k^2c)$, a proper subset of all triples. With height $\sqrt C$:
\[
Z_{\mathcal T_{\rm sq}}^{\alpha=1/2}(s)
=\zeta(s)\,Z_{\mathcal T}^{1/2}(s)
=\frac12\left(\frac{\zeta(s/2)L(s/2,\chi)}{1+2^{-s/2}}-\zeta(s)\right).
\tag{9}
\]
The ratio is $\zeta(s)$, **but** the premise is not all integer triples. Notice the cancellation of $1/\zeta(s)$ in (9): the square-scaled series is regular at nontrivial zeros $\rho$ (its value there is $\frac12\zeta(\rho/2)L(\rho/2,\chi)/(1+2^{-\rho/2})$), whereas the linear/all-triples series (8) still has poles at $\rho$ from $1/\zeta(s)$. The paper's Eq. (tree_ratio) asserts $\zeta(s)=Z_{\rm all}/Z_{\mathcal T}$ while defining $Z_{\rm all}$ by all $k(a,b,c)$; the true quotient there is $\zeta(s/2)$. Its proof's “equivalently weighting by $k^2$” changes the set and is inconsistent with the definition.

Numerical checks at $s=3,4,5$ (35-digit closed forms) give zero difference for (7), (8), (9) and (6); direct truncated coefficient sums (sieve $N=10^6$, with leading pole tail $R N^{1-u}/(u-1)$) match closed forms to $1.5\times10^{-8}$, $1.4\times10^{-11}$, $1.4\times10^{-14}$ for $Z_{\mathcal T}^{1/2}(3,4,5)$, and coefficient identities have **0 mismatches** for all $n\le10^6$.

---

## 4. Other natural heights and general rational $\alpha$

The principle is universal: if a height function $F$ is homogeneous of degree $d$ on a lattice cone and $H=F^\alpha$, then
\[
Z_{\rm all}^{H}(s)=Z_{\rm all}^{F}(\alpha s),\qquad
Z_{\rm prim}^{H}(s)=\frac{Z_{\rm all}^{F}(\alpha s)}{\zeta(d\alpha s)}.
\tag{10}
\]
The primitivity denominator is $\zeta(d\alpha s)$ (degree $d\alpha$ of $H$), not $\zeta(2s)$ automatically. For $F=m^2+n^2$ ($d=2$): $\alpha=1$ gives $\zeta(2s)$; $\alpha=1/2$ gives degree $d\alpha=1$ and denominator $\zeta(s)$; a general rational $\alpha=p/q$ gives denominator $\zeta((2p/q)s)$. The same rule applies to the tree formula (2): its denominator is $\zeta(2\alpha s)$.

| Height $H$ | Exact primitive series at exponent $w$ | Main pole / scaled $\zeta$ zeros |
|---|---|---|
| $c^\alpha$ ($\alpha$ general) | $\frac12\bigl[\frac{\zeta(\alpha w)L(\alpha w,\chi)}{(1+2^{-\alpha w})\zeta(2\alpha w)}-1\bigr]$ | $w=1/\alpha$; zeros at $w=\rho/(2\alpha)$; local $\operatorname{Re}w=0$ |
| $\sqrt c$ ($\alpha=1/2$) | $\frac12\bigl[\frac{\zeta(s/2)L(s/2,\chi)}{(1+2^{-s/2})\zeta(s)}-1\bigr]$ | $s=2$ res $1/\pi$; poles at $s=\rho$ (RH: $\operatorname{Re}s=1/2$) |
| leg $a=m^2-n^2$ | $\frac12\bigl[\frac{1-2^{-w}}{1+2^{-w}}\frac{\zeta(w)^2}{\zeta(2w)}-1\bigr]$ | double pole $w=1$ (lead $1/\pi^2$); denominator $\zeta(2w)$ |
| leg $b=2mn$ | $\frac{2^{-2w}\zeta(w)^2}{(1+2^{-w})\zeta(2w)}$ | double pole $w=1$ (lead $1/\pi^2$); denominator $\zeta(2w)$ |
| area $\Delta=mn(m^2-n^2)$ | $\dfrac{A_{B_2}(w)}{(1+2^{-2w})\zeta(4w)}$, $A_{B_2}(w)=\sum_{d,n\ge1}[dn(d+n)(2n+d)]^{-w}$ | main pole $w=1/2$; scaled zeros $w=\rho/4$ (RH: $1/8$); local $\operatorname{Re}w=0$ |
| perimeter $p=2m(m+n)$ | $2^{-w}\sum_{\substack{u<v<2u,\ \gcd(u,v)=1\\ v\ \rm odd}}(uv)^{-w}$ | no known Euler product; abscissa $\operatorname{Re}w>1$ |

For all rows, replacing $w\mapsto\alpha s$ gives the $\alpha$-rescaled series and divides every pole/zero location by $\alpha$. For area, (10) gives denominator $\zeta(4\alpha s)$ and scaled zeros at $s=\rho/(4\alpha)$; at $\alpha=1/2$ these are $\rho/2$ ($\operatorname{Re}=1/4$) and main pole $s=1$. For legs at $\alpha=1/2$, denominators become $\zeta(s)$ and numerators $\zeta(s/2)^2$, so nontrivial $\zeta$ zeros again become poles at $s=\rho$ (with numerators nonzero under RH). **Correction to Round 5 perimeter:** the condition $n<m$ is $v=m+n<2m=2u$; the earlier unrestricted $u<v$ sum (value $0.079913$ at $s=2$) is not $Z_{\rm per}(2)$. The restricted sum gives $Z_{\rm per}(2)\approx0.01010$.

---

## 5. Strongest true theorem about rescaled tree zeta and Riemann zeros

**Theorem (rescaling and singularity dictionary).**
(i) For every $\alpha\in\mathbb Q_{>0}$, (2) holds as an identity of meromorphic functions; $Z_{\mathcal T}^{\alpha}(s)=Z_{\mathcal T}(\alpha s)$.
(ii) In particular for $\alpha=1/2$, (3) holds. Let $\rho$ be a nontrivial zero of $\zeta$ of order $m$. Then $Z_{\mathcal T}^{1/2}(s)$ has a pole at $s=\rho$ of order $m$ unless $\zeta(\rho/2)L(\rho/2,\chi)$ vanishes to order $\ge m$. Under RH for $\zeta$ and GRH for $L(\cdot,\chi_{-4})$, the numerator is nonzero, so the pole order is exactly $m$; for simple $\rho$, the residue is (4). Hence under RH the poles of $Z_{\mathcal T}^{1/2}$ in $0<\operatorname{Re}s<1$ are exactly at $s=\rho=\frac12+i\gamma_k$.
(iii) Under RH+GRH, the same holds for all zeros; unconditionally, (4) is a conditional-on-nonvanishing/verified formula, not a global non-cancellation theorem. Trivial zeros of $\zeta(s)$ are cancelled, so they do not contribute poles.
(iv) The poles of $Z_{\mathcal T}^{1/2}$ do not give a proof of RH, and the tree series alone does not isolate $\zeta(s)$; only quotient identities (7) do.

**What cannot be concluded.**
- **No RH proof.** The theorem is an equivalence of divisor locations ($\rho$ zero of $\zeta$ $\leftrightarrow$ pole of $1/\zeta(s)$); it gives no information forcing $\operatorname{Re}\rho=1/2$. Asserting all these poles lie on $\operatorname{Re}s=1/2$ is exactly RH.
- **No non-cancellation without a hypothesis.** If $\zeta(\rho/2)=0$ (possible if RH fails) or $L(\rho/2,\chi)=0$ (possible if GRH fails), the numerator can cancel the pole. RH+GRH is sufficient; the first five zeros were checked directly ($|\zeta(\rho/2)|\in[1.03,2.12]$, $|L(\rho/2,\chi)|\in[0.78,3.09]$), but this is finite verification, not a proof. Zero multiplicity/simplicity is also unproved.
- **No isolation from the tree alone.** $Z_{\mathcal T}^{1/2}$ mixes $\zeta(s/2)$, $L(s/2,\chi)$, $\zeta(s)$ and the affine $-1$; $Z_{\mathcal T}$ alone cannot recover $\zeta$ without the Gaussian/odd lattice quotient (7). The quotient identity is an elementary Möbius/Euler-product identity and does not add zero-location information.
- **No exact equality $Z_{\mathcal T}^{1/2}=\zeta$ or rational multiple of $\zeta$**; its zeros solve a different equation and its pole set includes $s=2$ and local poles on $\operatorname{Re}s=0$.

**Suggested paper replacement:** state (3) and (6)–(9), replace the abstract/Theorem with the singularity dictionary above, retract “cancels $\zeta(s)$ cleanly” and “$Z_{\rm prim}=4L(s,\chi)$,” and describe (7) only as a tautological quotient once the full/odd lattice series is adjoined.

---

## 6. Numerical verification (full details in `output_round24_rescaling.txt`)

- Exact coefficient checks for $n\le10^6$: 0 mismatches for $Z_{\rm prim}(n)=S_{\rm odd}(n)+S_{\rm odd}(n/2)$, $Z_{\rm odd}(n)=Z_{\rm all}(n)-Z_{\rm all}(n/2)$, and $S_{\rm odd}=8Z_{\mathcal T}+4\delta_{n=1}$.
- Direct truncated plus pole-tail sums at $s=3,4,5$: absolute errors for $Z_{\mathcal T}^{1/2}$ are $1.45\times10^{-8}$, $1.41\times10^{-11}$, $1.37\times10^{-14}$; for $S_{\rm odd}$ $1.16\times10^{-7}$, $1.13\times10^{-10}$, $1.07\times10^{-13}$; full/primitive/odd lattice errors show the same pattern (output table).
- All quotient/scaling identities (7)–(9) verified to $<10^{-35}$ at $s=3,4,5$; paper's wrong $Z_{\rm prim}=4L(s,\chi)$ differs by $3.64,1.61,0.92$.
- First five Riemann zeros: numerator nonzero and residues (4) computed; e.g. $\gamma_1=14.1347251417$, $|\zeta(\rho_1/2)|=1.12634$, $|L(\rho_1/2,\chi)|=1.7574$, $|{\rm Res}|=0.878244$.
- Special values: $Z_{\mathcal T}(0)=-3/8$, $Z_{\mathcal T}(1/2)=-1/2$, $Z_{\mathcal T}(2)=0.056840309066158244$, $Z_{\mathcal T}(3)=0.008832357288282986$; residues at $s=2$: $Z_{\mathcal T}^{1/2}\to1/\pi$, $Z_{\rm all}\to2\pi$, $S_{\rm odd}\to8/\pi$.
- Reproduce: `cd ~/newmath/experiments && python3 pythagorean_zeta_round24_rescaling.py > output_round24_rescaling.txt`.
