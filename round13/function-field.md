# Round 13 — Function-field Pythagorean triples: an exact toy model where scaled zeros are Frobenius eigenvalues

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round13_functionfield.py`.
**Output:** `../experiments/output_round13_functionfield.txt`.
**Role:** independent self-contained bridge (not produced by a subagent); all files under `~/newmath`, `~/lean` untouched.

## 0. Verdict in one box

Over the PID coordinate ring \(A=\mathbb F_3[x,y]/(y^2-x^3-2x-2)\) of the elliptic curve
\(E/\mathbb F_3\) with \(\#E(\mathbb F_3)=1\), the asymmetric primitive Pythagorean pairs
\((m,n)\), \(\deg m>\deg n\ge 0\), \(\gcd(m,n)=1\), have an **exact rational generating
function** in \(x=3^{-s}\). Dividing the all-pairs generating function by \(\zeta_A(4s)\)
produces genuine poles at the **quarter-scaled Frobenius eigenvalues** on
\(\operatorname{Re}s=1/8\). Here the Riemann-hypothesis input is the Weil theorem for elliptic
curves, so the scaled-zero mechanism is completely proved and the error term is an explicit
finite exponential sum. This is a clean function-field mirror of the complex
`Z_Δ = ξ_{B₂}/[(1+2^{-2s})ζ(4s)]` story, with Frobenius eigenvalues playing the role of
the Riemann zeros.

## 1. The ring \(A\) and its zeta function

Take \(q=3\) and the elliptic curve
\[
E:\quad y^2=x^3+2x+2\qquad\text{over }\mathbb F_3 .
\]
For \(x=0,1,2\), \(x^3+2x+2\) equals \(2,2,2\pmod 3\), a nonsquare in \(\mathbb F_3\); hence \(E\) has
no affine \(\mathbb F_3\)-points and
\[
\#E(\mathbb F_3)=1.
\]
Let \(O\) be its point at infinity and \(A=\mathcal O_E(E\setminus\{O\})\) be the affine
coordinate ring. Since \(E(\mathbb F_3)=\{O\}\), the class group of \(A\) is trivial:
\(A\) is a **PID** (hence a UFD). Its Dedekind zeta function is
\[
\zeta_A(s)=\frac{1-3\cdot3^{-s}+3\cdot3^{-2s}}{1-3^{1-s}}
=\frac{P(x)}{1-3x},\qquad x=3^{-s},\quad P(z)=1-3z+3z^2.
\tag{1.1}
\]
The numerator is the elliptic \(L\)-polynomial \(P(T)=1-a_3T+3T^2\) with
\(a_3=3+1-\#E(\mathbb F_3)=3\); its roots are
\[
z_\pm=\frac{3\pm i\sqrt3}{6}=3^{-1/2}e^{\pm i\pi/6}.
\tag{1.2}
\]
For \(f\in A\setminus\{0\}\), let \(\deg f=-\operatorname{ord}_O(f)\) be its pole order at
infinity. By Riemann–Roch for the elliptic curve, counting functions modulo the units
\(\mathbb F_3^\times=\{\pm1\}\),
\[
a_0=1,\qquad a_1=0,\qquad a_n=\frac{3^n-3^{n-1}}{2}=3^{n-1}\quad(n\ge2),
\tag{1.3}
\]
and
\[
\sum_{n\ge0}a_n x^n=\zeta_A(s)=\frac{P(x)}{1-3x}.
\tag{1.4}
\]

## 2. Asymmetric Pythagorean pairs and exact generating functions

Define the **asymmetric** seeds as pairs of unit classes \((m,n)\) in \(A\) with
\[
\deg m=a>\deg n=b\ge0,
\]
and area height \(h=\deg(mn(m^2-n^2))=3a+b\) (no cancellation is possible because \(a>b\)).
Let
\[
Z_{\rm all}(x)=\sum_{a>b\ge0}a_a a_b\,x^{3a+b},\qquad
Z_{\rm prim}(x)=\sum_{\substack{a>b\ge0\\ \gcd(m,n)=1}}x^{3a+b}.
\tag{2.1}
\]
Because \(A\) is a PID, every nonzero pair has a unique gcd class \(g\) and primitive
reduction \((m,n)=g(m_0,n_0)\); the comparison \(\deg m>\deg n\) and the area degree shift
\(h\mapsto h+4\deg g\) are preserved. Therefore
\[
Z_{\rm all}(x)=\zeta_A(4s)\,Z_{\rm prim}(x),\qquad
\zeta_A(4s)=\frac{P(x^4)}{1-3x^4}.
\tag{2.2}
\]

The sums (2.1) evaluate in closed form. Using (1.3), \(b=1\) contributes zero; the \(b=0\)
term is \(\sum_{a\ge2}3^{a-1}x^{3a}=3x^6/(1-3x^3)\), and the \(b\ge2\), \(a=b+c\), \(c\ge1\)
term is
\[
\sum_{b\ge2,c\ge1}3^{a+b-2}x^{3a+b}
=\frac{27x^{11}}{(1-9x^4)(1-3x^3)}.
\]
Hence
\[
\boxed{\;Z_{\rm all}(x)=\frac{3x^6(1-9x^4+9x^5)}{(1-9x^4)(1-3x^3)}\;}
\tag{2.3}
\]
and, after dividing by \(\zeta_A(4s)\),
\[
\boxed{\;Z_{\rm prim}(x)=
\frac{3x^6(1-9x^4+9x^5)(1-3x^4)}
     {(1-9x^4)(1-3x^3)(1-3x^4+3x^8)}\;}
\tag{2.4}
\]

## 3. Poles, scaled Frobenius zeros, and the exact error scale

The poles of \(Z_{\rm prim}(x)\) separate exactly as follows.

| factor | pole location in \(x=3^{-s}\) | \(\operatorname{Re}s\) | role |
|---|---|---|---|
| \(1-3x^3=0\) | \(|x|=3^{-1/3}\) | \(1/3\) | Witten/geometric lower pole |
| \(1-9x^4=0\) | \(|x|=9^{-1/4}=3^{-1/2}\) | \(1/2\) | Witten/geometric leading pole |
| \(1-3x^4+3x^8=0\) | \(x^4=z_\pm=3^{-1/2}e^{\pm i\pi/6}\) | \(1/8\) | **scaled Frobenius eigenvalues** |
| \(1-3x^4=0\) | \(|x|=3^{-1/4}\) | \(1/4\) | zero of \(1/\zeta_A(4s)\) |

For the scaled poles, writing \(x=3^{-1/8}e^{i\theta}\) gives
\[
4\theta=\pm\frac{\pi}{6}+2\pi k,\qquad
\theta=\pm\frac{\pi}{24}+\frac{\pi k}{2},\qquad k=0,1,2,3,
\tag{3.1}
\]
i.e. \(s=\frac18-\frac{i\theta}{\ln3}\pmod{\frac{2\pi i}{\ln3}}\). All eight poles are simple.
By partial fractions, the coefficient \(c_h=[x^h]Z_{\rm prim}(x)\) is a finite explicit
exponential sum:
\[
c_h=\sum_{\alpha}\gamma_\alpha\,\alpha^{-h},
\tag{3.2}
\]
where \(\alpha\) runs over the roots of the three denominators in (2.4). Thus the primitive
count up to height \(H\) has:
- quasi-polynomial main terms of sizes \(3^{H/2}\) and \(3^{H/3}\) from the geometric poles
  (the roots of unity in \(x\) cause periodic mod-4 / mod-3 fluctuations);
- an **exact error term of size \(3^{H/8}\)** whose oscillatory frequencies are determined
  by the Frobenius roots (1.2);
- a genuine zero at \(\operatorname{Re}s=1/4\), matching the \(1/\zeta(4s)\) zero at \(s=1/4\)
  in the complex theory.

This is precisely the function-field counterpart of the complex
`ρ/4` pole line and `X^{1/8}` error scale of the Pythagorean area problem, with:
- `B₂ Witten zeta` ↔ rational `Z_all(x)`;
- `ζ(4s)` ↔ `ζ_A(4s)`;
- `Riemann zeros ρ` ↔ Frobenius eigenvalues with `|z_±|=3^{1/2}` (Weil RH is a theorem);
- `ρ/4` poles on `Re s=1/8` ↔ the roots of `P(x^4)`.

## 4. Direct verification over the actual coordinate ring

The script enumerates the actual ring \(A=\mathbb F_3[x,y]/(y^2-x^3-2x-2)\):
- it constructs all functions of pole degree \(n\le5\) from the Riemann–Roch bases
  \(\{x^i,\ x^jy: 2i\le n,\ 2j+3\le n\}\), verifies the element counts
  \(2,0,6,18,54,162,\dots=2a_n\);
- it enumerates all pairs with \(\deg m>\deg n\) and area degree \(\le14\) (a total of
  \(3+9+27+27+81=147\) unit-class pairs all counted, and \(3+9+27+27+72=138\) primitive);
- primitivity up to \(\min(\deg m,\deg n)\le2\) is checked by evaluating at **all** affine
  points over \(\mathbb F_9\) (all closed points of degree \(1\) and \(2\)); since a common
  divisor of degree \(d\) must have a closed point of degree \(\le d\), this is a complete
  test for the pairs checked.

The enumeration matches (2.3)–(2.4) coefficient-by-coefficient:

| area degree \(h\) | 6 | 9 | 11 | 12 | 14 |
|---|---:|---:|---:|---:|---:|
| all pairs (unit classes) | 3 | 9 | 27 | 27 | 81 |
| primitive pairs | 3 | 9 | 27 | 27 | **72** |
| predicted \(Z_{\rm prim}\) coeff | 3 | 9 | 27 | 27 | **72** |

The first deviation \(81-72=9\) at \(h=14\) is exactly the non-primitive contribution:
a primitive height-\(6\) pair (\(3\) of them) scaled by a common divisor of degree \(2\)
(\(a_2=3\) classes), contributing \(3\cdot3=9\) pairs at height \(6+4\cdot2=14\).

## 5. Significance, limitations, and possible next steps

**Why this is interesting.**
1. It is a **fully proved** realization of the rational-scale mechanism: no RH-conditional
   analytic continuation or growth hypothesis is needed, because the generating function
   is rational in \(x=3^{-s}\) and Weil's RH gives the Frobenius eigenvalue magnitudes.
2. It gives a concrete **arithmetic-geometric dictionary** for the B₂/Pythagorean area
   quotient: the zeta denominator, scaled-zero line, error exponent, and `s=1/4` zero all
   have exact finite-field counterparts.
3. It isolates the missing analytic input in the complex case: not the algebraic Möbius
   identity, but the meromorphic continuation/vertical growth of \(A(s)\).

**Limitations / honesty.**
- This is one carefully chosen curve with \(\#E(\mathbb F_3)=1\); the construction uses
  class number \(1\) of the affine coordinate ring. Extending to general curves/varieties
  requires handling nontrivial Picard/class groups and a height normalization.
- The "asymmetric" condition \(\deg m>\deg n\) is a clean subset of all Pythagorean pairs;
  extending to equal-degree pairs needs separate boundary analysis.
- The result is a finite-field analogue, not a theorem about the classical complex
  Pythagorean area problem. Its value is conceptual/structural and as a testbed for
  conjectures (e.g. non-cancellation, local factors, error terms).
- A dedicated literature search for "Pythagorean triples over function fields / elliptic
  function rings" was not performed for this note; novelty relative to the literature
  should be checked before external claims. The classical ingredients (Weil RH,
  Dedekind zeta of an elliptic curve coordinate ring, Möbius inversion in a PID) are
  standard; the explicit Pythagorean generating function (2.3)–(2.4) and its scaled-pole
  interpretation are the new packaging.

**Next steps.** Generalize to (i) arbitrary smooth curves \(C/\mathbb F_q\) with a PID affine
ring and one point at infinity (higher genus \(g\) gives \(2g\) scaled Frobenius poles),
(ii) equal-degree pairs and all Pythagorean pairs, (iii) the split/non-split quaternion
or Drinfeld-module analogues, and (iv) check whether the function-field model predicts
a universal `s=1/(2d)` scaled-pole law for degree-\(d\) homogeneous heights.
