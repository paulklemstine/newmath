# Round 16 — Primitive cusp-form quotients \(Z_{f,d}(s)=L(s,f)/\zeta(ds)\): pure scaled-zero objects

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round16_cusp.py` → **output:**
`../experiments/output_round16_cusp.txt` (97 s; 9 spectra). All files under `~/newmath`; `~/lean` untouched.

## 0. Verdict box
   1. **Main-pole-free quotient.** For a normalized cusp newform \(f\) of weight \(k\), \(\lambda_f(n)=a_n/n^{(k-1)/2}\) ,
      \(L(s,f)=\sum\lambda_f(n)n^{-s}\) is entire with FE \(s\leftrightarrow1-s\). Hence \(Z_{f,d}=L(s,f)/\zeta(ds)\) has **no
      geometric main pole**: poles only at \(s=\rho/d\) (zeros of \(\zeta\)), residue \(L(\rho/d,f)/(d\zeta'(\rho))\) unless
      cancelled by \(L(\rho/d,f)=0\); zeros at \(s=1/d\) and at trivial zeros of \(L\); poles at \(-2m/d\) unless cancelled;
      \(Z_{f,d}(0)=-2L(0,f)\) (independent of \(d\)).
   2. **Smoothed theorem (no main term).** Under RH for \(\zeta\) (kernel-checked via family 384) and polynomial vertical
      growth of \(L(f,s)\) (unconditional by convexity), for \(w\in C_c^\infty(0,\infty)\) and
      \(b_n=\sum_{m^d\mid n}\mu(m)\lambda_f(n/m^d)\),
\[
\sum_{n\ge1}b_nw(n/X)=\sum_\rho\frac{L(\rho/d,f)}{d\zeta'(\rho)}\widehat w(\rho/d)X^{\rho/d}+O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}).
\]
Convexity gives vertical exponent \(A_{\rm conv}=1-1/(2d)\) on \(\operatorname{Re}s=1/(2d)+\varepsilon\); Lindelöf on
\(\operatorname{Re}s\ge1/2\) plus FE gives \(A_L=1-1/d\). Unweighted truncated Perron gives only \(X^{2d/(4d-1)+\varepsilon}\)
(convexity) or \(X^{1/2+\varepsilon}\) (Lindelöf/FE); sharp \(X^{1/(2d)+\varepsilon}\) needs \(A=0\) / an \((L^*)\)-type
mean-square input and remains open.
   3. **Numerics.** Exact coefficients to \(N_{\max}=10^7\) for \(\Delta\), \(32.2.a.a\) (CM \(\mathbb Q(i)\)) and \(9.4.a.a\)
      (CM \(\mathbb Q(\sqrt{-3})\)). Hann spectra of triangular-smoothed \(Z_{f,d}\) peaks at \(\gamma_j/d\) (\(d=2,4,6\)): at
      \(d=2\), \(j=1\) peak/background \(42\text{--}65\), errors \(0.001\text{--}0.008\) (resolution \(0.4075\)); \(d=4\)
      resolves first 3 lines (ratios \(1.6\text{--}15.8\), errors \(\lesssim0.02\)); \(d=6\) is resolution-limited (spacing
      \(0.665<2\) bins) but first lines remain visible (ratios up to \(5.5\)). Null Fisher \(p=0.00084\text{--}0.0014\) (
      \(d=2\)), \(0.0066\text{--}0.044\) (\(d=4\)), \(0.044\text{--}0.16\) (\(d=6\)).
   4. **Direct residue check.** Evaluating \(L(\rho_j/d,f)\) by Mellin/Fricke gives \(|L(\rho_j/d,f)|\in[0.921,5.160]\) for
      all 36 tested \((f,d,j\le4)\): **no cancellation**. Predicted \(C_\rho=dL(\rho/d,f)/[\rho(\rho+d)\zeta'(\rho)]\)
      reproduces observed Hann amplitudes/phases: isolated lines within \(0.3\%\text{--}10\%\) in amplitude and mostly
      \(<0.03\) rad in phase.
   5. **Selberg cancellation.** With Round-15 Selberg zeros at \(\rho/2\), the aligned holomorphic product is
      \(F_{f,D}(s)=L(s,f)Z_S(Ds)/\zeta(2Ds)\), \(D=d/2\). It is holomorphic on \(\operatorname{Re}s>0\): Selberg zeros at
      \(\rho/(2D)=\rho/d\) cancel \(1/\zeta(ds)\) poles; Maass zeros become zeros at \(1/d\pm2ir_j/d\); \(s=1/d\) is finite
      nonzero; \(s=2/d\) is a **new simple zero** (no geometric pole to cancel \(Z_S(1)=0\)); negative divisor matches Round
      15. The literal \(Z_{f,d}(s)Z_S(ds)\) does not cancel the \(\rho/d\) poles (§4).
   6. **Novelty.** Quotient by \(\zeta(ds)\), Möbius inversion on \(d\)-th powers, and normalized \(\lambda_f(n)\) are
      classical; closest prior art is Rankin–Selberg \(L(s,f\times f)/\zeta(2s)\) and Hulse–Kuan–Lowry-Duda–Walker
      (arXiv:1512.01299). New here: main-pole-free cusp quotient family, pure scaled-zero theorem/numerics, direct
      \(L(\rho/d,f)\) amplitude/phase verification, aligned Selberg divisor. No new L-function or RH proof is claimed.

## 1. Normalized cusp forms and \(Z_{f,d}\)
Let \(f(z)=\sum_{n\ge1}a_nq^n\) be a normalized newform weight \(k\), level \(N\), trivial nebentypus, \(a_1=1\). Set
\(\lambda_f(n)=a_n/n^{(k-1)/2}\), \(L(s,f)=\sum\lambda_f(n)n^{-s}\), \(a=(k-1)/2\). Deligne gives \(|\lambda_f(n)|\le d(n)\),
so \(L\) converges absolutely for \(\operatorname{Re}s>1\), is entire, and
\[
\Lambda(s,f)=\Bigl(\frac{\sqrt N}{2\pi}\Bigr)^s\Gamma(s+a)L(s,f)=\varepsilon_f\Lambda(1-s,f)
\]
(real coefficients; this is the standard completed \(L_{\rm std}\) shifted by \(a\)). Trivial zeros of \(L\) are at \(s=-a-m\),
\(m\ge0\); nontrivial zeros lie in \(0<\operatorname{Re}s<1\). **Forms used:** \(\Delta=\eta^{24}\) (weight 12, level 1,
\(\lambda=\tau(n)/n^{11/2}\), Fricke \(w=+1\)); \(32.2.a.a=\eta(4z)^2\eta(8z)^2\) (weight 2, level 32, CM \(\mathbb Q(i)\),
\(w=-1\) ); \(9.4.a.a=\eta(3z)^8\) (weight 4, level 9, CM \(\mathbb Q(\sqrt{-3})\), \(w=+1\)). CM coefficients came exactly
from lattice sums: \(k=1\), \(a_n=\frac14\sum_{N(w)=n}\chi_1(w)w\), \(w\in\mathbb Z[i]\), \(\chi_1(i)=-i\); \(k=3\),
\(a_n=\frac16\sum_{N(w)=n}\chi_3(w)w^3\), \(w\in\mathbb Z[\omega]\), \(\chi_3(a+b\omega)=+1,-1,0\) for
\(a+b\equiv1,2,0\pmod3\). Both are exact integers on \(n\le10^7\) and match the eta products with **0 mismatches** for
\(n\le60\). Values: \(L(0,\Delta)=0.734722929610348\), \(L(0,32.2.a.a)=0.371987385904164\), \(L(0,9.4.a.a)=0.614365500222437\);
\(Z_{f,d}(0)=-2L(0,f)=-1.46944585922070,-0.74397477180833,-1.22873100044487\).

**Proposition 1 (divisor of \(Z_{f,d}\)).** \(Z_{f,d}=L(s,f)/\zeta(ds)\) is meromorphic on \(\mathbb C\): at \(s=\rho/d\)
(zero \(\rho\) of \(\zeta\), multiplicity \(m_\rho\)) a pole of order \(\max(0,m_\rho-\operatorname{ord}_{\rho/d}L)\); if
\(\rho\) is simple and \(L(\rho/d,f)\neq0\), simple pole with residue \(L(\rho/d,f)/(d\zeta'(\rho))\). At \(s=1/d\), a zero of
order \(1+\operatorname{ord}_{1/d}L\ge1\) (generically simple). At \(s=-2m/d\), poles from trivial zeros of \(\zeta\) unless
\(L\) has a zero there. At zeros of \(L\), zeros unless coincident with a \(1/\zeta\) pole. At \(s=0\),
\(Z_{f,d}(0)=-2L(0,f)\) finite. There is **no pole at \(s=1\)** and no pole in \(\operatorname{Re}s>1/(2d)\) under RH for
\(\zeta\). *Proof:* \(L\) is entire, \(1/\zeta(ds)\) has simple poles at zeros of \(\zeta(ds)\) and a simple zero at \(ds=1\);
add orders; \(\zeta(0)=-1/2\).

## 2. Smoothed theorem, vertical growth, unweighted status
Since \(1/\zeta(ds)=\sum\mu(m)m^{-ds}\) for \(\operatorname{Re}s>1\),
\[
b_n=\sum_{m^d\mid n}\mu(m)\lambda_f(n/m^d),\qquad Z_{f,d}(s)=\sum_{n\ge1}b_nn^{-s}\quad(\operatorname{Re}s>1).
\]
For \(w\in C_c^\infty(0,\infty)\), \(\widehat w(s)=\int_0^\infty w(y)y^{s-1}dy\), Mellin gives
\(\sum b_nw(n/X)=\frac1{2\pi i}\int_{(c)}Z_{f,d}(s)X^s\widehat w(s)ds\) for \(c>1\).

**Hypothesis (H\(_\sigma\)).** On \(\sigma_0=1/(2d)+\varepsilon\): \(|L(\sigma_0+it,f)|\ll(1+|t|)^A\) and
\(|1/\zeta(d\sigma_0+idt)|\ll_\varepsilon(1+|t|)^\varepsilon\). **Convexity:** functional equation + absolute convergence on
\(\operatorname{Re}s=1+\varepsilon\) give for \(0\le\sigma\le1\)
\[
|L(\sigma+it,f)|\ll_{f,\varepsilon}\bigl(N(1+|t|)^2\bigr)^{(1-\sigma)/2+\varepsilon},
\]
so at \(\sigma_0\): \(A_{\rm conv}=1-\sigma_0+\varepsilon=1-1/(2d)+O(\varepsilon)\). **Lindelöf on
\(\operatorname{Re}s\ge1/2\):** \(|L(1-\sigma_0+it,f)|\ll t^\varepsilon\) and FE contributes \(t^{1-2\sigma_0}\), giving
\(A_L=1-2\sigma_0+\varepsilon=1-1/d+O(\varepsilon)\).

Under RH for \(\zeta\), \(1/\zeta(ds)\) has no poles in \(\operatorname{Re}s>1/(2d)\); Borel–Carathéodory gives the polynomial
bound in (H\(_\sigma\)) on the line \(\operatorname{Re}(ds)=1/2+d\varepsilon\). Shifting from \(c>1\) to \(\sigma_0\) crosses
no poles, and rapid decay of \(\widehat w\) kills any polynomial growth:
\[
\sum_{n\ge1}b_nw(n/X)=O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}).
\]
This is the no-main-pole theorem: only the scaled-zero scale \(X^{1/(2d)}\) survives. If \(w(0)\neq0\) (e.g. \(w_1=(1-y)_+\),
\(\widehat w_1=1/[s(s+1)]\)), there is also the constant Abel term \(Z_{f,d}(0)\) from the pole of \(\widehat w\) at \(s=0\).

**Zero-sum form.** Shifting to \(\sigma_1=1/(2d)-\varepsilon\) (same polynomial growth on that vertical line, \(\widehat w\)
decay) gives
\[
\sum_{n\ge1}b_nw(n/X)=\sum_\rho\frac{L(\rho/d,f)}{d\zeta'(\rho)}\widehat w(\rho/d)X^{\rho/d}+O_{w,\varepsilon}(X^{1/(2d)+\varepsilon}),
\]
absolutely convergent under Lindelöf/FE because \(|\widehat w(\rho/d)|\) is superpolynomial and
\(L(\rho/d,f)\ll|\rho|^{1-1/d+\varepsilon}\); standard avoidance of poles on horizontal segments is understood. For \(w_1\),
the coefficient in \(S_{w_1}(X)=Z_{f,d}(0)+\sum_\rho C_\rho X^{\rho/d}+\dots\) is
\(C_\rho=dL(\rho/d,f)/[\rho(\rho+d)\zeta'(\rho)]\).

**Unweighted status.** Truncated Perron at \(c=1+1/\log X\) (error \(O(X^{1+\varepsilon}/T)\)) shifted to \(\sigma_0\)
(vertical error \(O(X^{\sigma_0}T^A)\)) balances at \(T=X^{(1-\sigma_0)/(A+1)}\), giving \(O(X^{e_A+\varepsilon})\) with
\[
e_A=\sigma_0+\frac{A(1-\sigma_0)}{A+1}:\qquad e_{\rm conv}=\frac{2d}{4d-1}\ \Bigl(\frac47,\frac8{15},\frac{12}{23}\Bigr),\qquad e_L=\frac12.
\]
Target \(X^{1/(2d)+\varepsilon}\) requires \(A=0\) (subpolynomial \(Z_{f,d}\) on \(\operatorname{Re}s=1/(2d)+\varepsilon\)) or
a mean-square/\((L^*)\) substitute plus zero-sum control (Round-15 universal barrier). FE forces \(L\) to grow like
\(t^{1-2\sigma_0}=t^{1-1/d}\) on \(\sigma_0<1/2\) whenever \(L(1-\sigma_0+it)\) is not small, so pointwise \(A=0\) is not
expected. At \(d=1\), \(L(f,s)/\zeta(s)\) has the familiar \(X^{1/2}\) Perron scale. No new unweighted exponent is claimed.

## 3. Numerical frequency detection
**Coefficient generation (precision warnings).** \(N_{\max}=10^7\). For \(\Delta\), \(\tau(n)\) was computed exactly by PARI
`mfcoefs(mfDelta(),Nmax)` then converted to float64 ( \(\lambda=\tau/n^{11/2}\), relative error \(\sim10^{-16}\)). CM integer
\(a_n\) came from compiled C lattice loops over \(\mathbb Z[i]\) (weight 2) and \(\mathbb Z[\omega]\) (weight 4). **
\(\lambda_f(n)\) are generally non-integers** (Deligne-normalized irrational/algebraic numbers), so exact integer arithmetic
is impossible for normalized values; we use float64 with `longdouble` cumulative sums. Checks: \(L(2,f)\) from the
Mellin/Fricke integral vs direct series differs by \(\le2\times10^{-13}\); \(\sum_{n\le N_{\max}}b_nn^{-2}\) vs
\(L(2,f)/\zeta(2d)\) differs by \(\le1.4\times10^{-12}\) for all nine \((f,d)\); CM \(a_n\) match eta products \(n\le60\) with
0 mismatches; Fricke signs to \(5\times10^{-16}\); max \(|\lambda|\) is \(6.28,11.80,10.36\).

**Grid/spectrum.** For each \((f,d)\), \(b_n\) was formed in \(O(N_{\max}\zeta(d))\) operations;
\(S_{w_1}(X)=\sum_{n\le X}b_n(1-n/X)\) was evaluated at \(N=6000\) log-uniform points \(X\in[2,\,0.995\times10^7]\). Residual
\(R(X)=(S_{w_1}(X)-Z_{f,d}(0))/X^{1/(2d)}\); Hann-windowed FFT zero-padded to \(2^{18}\) gives resolution
\(2\pi/\Delta t=0.4075\). The raised triangular weight \(w_2(y)=y(1-y)_+\) (which has \(w_2(0)=0\), no Abel constant) reduces
residual mean/std to \(\approx(-0.02,0.06\text{--}0.13)\) and keeps the same peaks—confirming the constant subtraction.

**Peak table** (err \(=f_{\rm peak}-\gamma_j/d\); \(*\): \(|{\rm err}|>0.5\) resolution, blended/leakage; ratio = exact Hann
projection amplitude / local median background):

| form, d | j=1: err / ratio | j=2: err / ratio | j=3: err / ratio | j=4: err / ratio |
|---|---|---|---|---|
| \(\Delta,2\) | +0.0008 / 63.0 | -0.0020 / 37.0 | -0.0010 / 33.1 | +0.0055 / 4.5 |
| \(f_{32},2\) | -0.0085 / 42.4 | -0.0114 / 21.3 | -0.0010 / 16.8 | +0.0148 / 4.7 |
| \(f_9,2\) | +0.0008 / 65.0 | -0.0020 / 44.0 | -0.0103 / 34.4 | -0.0131 / 2.8 |
| \(\Delta,4\) | -0.0183 / 10.7 | +0.0036 / 2.2 | -0.0051 / 1.8 | -0.0532 / 2.2 |
| \(f_{32},4\) | +0.0097 / 9.3 | +0.0036 / 3.0 | -0.0051 / 1.6 | +0.1240 / 1.5 |
| \(f_9,4\) | -0.0089 / 15.8 | -0.0057 / 1.0 | +0.0042 / 2.3 | -0.0159 / 1.7 |
| \(\Delta,6\) | -0.0433 / 2.7 | -0.0442 / 1.4 | -0.4852* / 1.6* | -0.0541 / 1.2 |
| \(f_{32},6\) | -0.0060 / 5.5 | -0.0722 / 0.8 | +0.1302 / 0.9 | +0.1231 / 2.4 |
| \(f_9,6\) | -0.0153 / 3.1 | -0.0815 / 2.2 | -0.4852* / 1.0* | +0.4588* / 0.8* |

At \(d=2\) the first 7 zeros give clear peaks (frequency errors \(\lesssim0.015\)). At \(d=4\) lines 1–3 are mostly resolved.
At \(d=6\), \((\gamma_3-\gamma_2)/6=0.665\) is below the Hann resolution \(0.4075\), so higher lines merge; only \(j=1\)
(partly \(j=2,4\)) are clean local maxima. **Null tests** on pre-specified first \(K=7\) frequencies \(\gamma_j/d\) (Fisher
random-frequency set / translation comb / shuffled residual):
- \(\Delta\): d=2 \(0.00084/0.0010/0.086\); d=4 \(0.044/0.014/0.12\); d=6 \(0.16/0.052/0.068\).
  - \(f_{32}\): d=2 \(0.0014/0.0075/0.0020\); d=4 \(0.0066/0.0040/0.0020\); d=6 \(0.044/0.0050/0.0020\).
  - \(f_9\): d=2 \(0.00084/0.0010/0.0020\); d=4 \(0.0185/0.0075/0.0020\); d=6 \(0.088/0.022/0.0020\). (p floors: \(1/200000\)
    random set, \(1/2001\) translation, \(1/501\) shuffle.) Single-frequency p at \(j=1\) is \(0.0006\) for \(d=2\) and
    \(f_9\,d=4\), \(0.0014\text{--}0.0031\) for most \(d=4\), \(0.0014\text{--}0.0126\) for \(d=6\). \(d=6\) combined tests
    are weakest; no overclaim.

**Direct non-cancellation and amplitude/phase.** With \(a=(k-1)/2\),
\[
L(s,f)=\frac{(2\pi)^{s+a}}{\Gamma(s+a)}\int_{1/\sqrt N}^{\infty}f(iy)\bigl[y^{s+a-1}+wN^{k/2-s-a}i^k y^{k-s-a-1}\bigr]dy
\]
(checked vs \(L(2,f)\)), we evaluated \(L(\rho_j/d,f)\) for all \(j\le4\), three forms, \(d=2,4,6\). All 36 values are
nonzero: \(|L(\rho_j/d,f)|\in[0.921,5.160]\). For \(w_1\), the predicted coefficient is
\(C_\rho=dL(\rho/d,f)/[\rho(\rho+d)\zeta'(\rho)]\). Observed Hann projection amplitude \(2|C_{\rm obs}|\) vs \(2|C_\rho|\)
agrees to \(0.2\%\text{--}0.3\%\) at \(d=2\) (all forms, \(j\le4\); e.g. \(\Delta d=2\): 1.002, 0.998, 0.998, 1.000; phase
errors \(<0.001\) rad), to \(\le4\%\) at resolved \(d=4\) lines (phase \(\le0.04\) rad), and within \(\sim10\%\) for the first
two \(d=6\) lines (phase \(<0.07\) rad; merged \(j\ge3\) deviate up to \(\sim25\%/0.55\) rad by leakage).

## 4. Selberg cancellation
**Factor-of-2 clarification.** Round 15 establishes \(Z_S(u)\) zeros at \(u=\rho/2\) (\(\rho\) zero of \(\zeta\)),
\(u=1/2\pm ir_j\) (Maass, mult. \(m_j\)), \(u=1\), and negative integers; poles at \(u=0\) and \(u=1/2-k\) (\(k\ge0\)). Thus
\(Z_S(ds)\) has zeros at \(s=\rho/(2d)\), not \(\rho/d\); \(Z_{f,d}(s)Z_S(ds)\) does **not** cancel the \(1/\zeta(ds)\) poles.
The aligned denominator is \(Z_S((d/2)s)\), matching Round 15 \(B_2/G_2\) ( \(d=4\Rightarrow Z_S(2s)\),
\(d=6\Rightarrow Z_S(3s)\)).

**Theorem candidate (aligned product).** For \(D>0\), \(F_{f,D}(s)=L(s,f)Z_S(Ds)/\zeta(2Ds)\) is **holomorphic on
\(\operatorname{Re}s>0\)** (given Round-15 Selberg divisor). Zeros in \(\operatorname{Re}s>0\): nontrivial zeros of \(L(f,s)\)
(on \(\operatorname{Re}s=1/2\) under GRH for \(f\)); Maass zeros \(s=1/(2D)\pm ir_j/D\) with mult. \(m_j\); simple zero at
\(s=1/D\) from \(Z_S(1)=0\) (unless \(L(1/D,f)=0\)); zeros at cancelled \(\zeta\)-points where \(L\) happens to vanish. No
other poles: at \(s=\rho/(2D)\), the Selberg zero cancels the \(1/\zeta(2Ds)\) pole leaving
\(\operatorname{ord}L(\rho/(2D),f)\); the \(Z_S(Ds)\) pole at \(s=1/(2D)\) is cancelled by \(1/\zeta(2Ds)\) zero at \(2Ds=1\).
Boundary \(s=0\): pole from \(Z_S(0)\). Negative real axis: at \(s=-m/D\) (\(m\ge1\)) the trivial-zero pole of
\(1/\zeta(2Ds)\) is cancelled by the Selberg zero of order \(\mu_m\), leaving order \(\mu_m-1+\operatorname{ord}L\ge0\);
simple poles at \(s=-(2k-1)/(2D)\), \(k\ge1\), unless cancelled by \(L\).

For \(d=2,4,6\), \(D=d/2\): \(F_{f,d}(s)=L(s,f)Z_S((d/2)s)/\zeta(ds)\). Positive divisor: zeros at nontrivial \(L\) -zeros,
Maass zeros \(1/d\pm2ir_j/d\), **simple zero at \(2/d\)**, finite nonzero at \(1/d\), finite values at \(\rho/d\) (zeros only
if \(L(\rho/d,f)=0\)); no poles in \(\operatorname{Re}s>0\). Negative line: \(-2m/d\) order \(\mu_m-1+\operatorname{ord}L\);
simple poles \(-(2k-1)/d\), \(k\ge1\); boundary pole at \(0\). **Compare Round 15:** \(F_B=Z_\Delta Z_S(2s)\) and
\(F_G=S_RZ_S(3s)\) share the Maass/scaled-zero/negative structure ( \(D=2,3\)), but \(Z_\Delta,S_R\) have geometric Witten
poles at \(1/2,1/3=1/D\) cancelling \(Z_S(1)=0\), so those points are finite nonzero; for cusp quotients there is no geometric
pole, hence \(2/d\) is a genuine simple zero. No \(1+2^{-2s}\)-type boundary poles in \(\operatorname{Re}s>0\). **Literal
product:** \(Z_{f,d}Z_S(ds)=LZ_S(ds)/\zeta(ds)\) has uncancelled poles at \(\rho/d\), a pole at \(1/(2d)\), zeros at
\(\rho/(2d)\), Maass zeros \(1/(2d)\pm ir_j/d\), and a double zero at \(1/d\): meromorphic, not holomorphic in
\(\operatorname{Re}s>0\). The aligned \(F_{f,d}\) is the right cusp analogue of Round-15 products.

## 5. Novelty check (web searched 2026-12-30)
Searches: “cusp form L-function divided by zeta”, “\(L(f,s)/\zeta(ds)\)”, “primitive cusp form Dirichlet series quotient”,
“Möbius inversion perfect powers Dirichlet series”, “scaled zeros cusp forms”, normalized \(\lambda_f(n)\).
**Classical/known:** normalized \(\lambda_f(n)=a_n/n^{(k-1)/2}\), \(L(s,f)=\sum\lambda_f(n)n^{-s}\), entire continuation and
FE (Kühn–Robles–Zeindler arXiv:1609.03738; LMFDB; MIT OCW 18.783); \(1/\zeta=\sum\mu(n)n^{-s}\) and Möbius inversion (DLMF
27.4.5; Tao notes); primitive-lattice/theta quotients \(Z/\zeta(2s)\) with scaled zeros \(\rho/2\) (Nowak 1997/2005;
Huxley–Nowak 1996; Round-11/15). **Closest cusp prior art:** Rankin–Selberg
\(L(s,f\times f)=\zeta(2s)\sum\lambda_f(n)^2n^{-s}\) has poles from \(\zeta(2s)\) zeros; Hulse–Kuan–Lowry-Duda–Walker,
arXiv:1512.01299, analyze \(L(s,f\times g)/\zeta(2s)\) and require cancellation of poles at zeros of \(\zeta(2s)\) in
\((0,1/2)\) against shifted-convolution pieces. That is the same denominator/pole mechanism for Rankin–Selberg squares, not
\(L(s,f)/\zeta(ds)\). **New here (honest):** the systematic quotient family \(L(s,f)/\zeta(ds)\), its divisor/no-main-pole
analysis, pure scaled-zero smoothed/unweighted discussion, cusp-form frequency detection and direct \(L(\rho/d,f)\)
amplitude/phase verification, and aligned Selberg cancellation \(LZ_S((d/2)s)/\zeta(ds)\). This is elementary packaging
applied to cusp forms—no new L-function, functoriality, or RH proof; no claim that the quotient itself is wholly unstudied in
every context.

## 6. Reproduce and caveats
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round16_cusp.py > experiments/output_round16_cusp.txt
```
Runtime ~97 s (PARI \(\Delta\) to \(10^7\) ~66 s; C lattice sums ~0.7 s; 9 spectra ~2 s each; direct \(L(\rho/d,f)\) ~3 s
total). Numerical peaks are finite-window observations, not theorems; rigorous statements are Proposition 1, the smoothed
theorem under RH/384 plus polynomial growth, and the divisor identity for \(F_{f,D}\) (given standard Selberg divisor).
\(Z_S\) divisor is taken from Round 15; no new Selberg-trace calculation. Unweighted \(O(X^{1/(2d)+\varepsilon})\),
non-cancellation for all zeros, and GRH for non-CM \(L(f,s)\) remain open and are not claimed.
