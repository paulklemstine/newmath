#!/usr/bin/env python3
"""
Round 23 independent audit:
  * root-system face theorem for A,B,C,D,G2 (correct Cartan/positive-root convention),
  * explicit-formula / normalization / residue / cusp-tail / divisor checks,
  * G2 non-cancellation annulus re-check,
  * Lean/MZV textual & exact-identity spot checks.

All reads of ~/newmath/lean are read-only.  Output to stdout.
"""
import os, re, math, itertools
from fractions import Fraction
import sympy as sp
import mpmath as mp

mp.mp.dps = 45
q = sp.Symbol('q', positive=True)
w = sp.Symbol('w', positive=True)
print("=" * 78)
print("ROUND 23 INDEPENDENT SCIENTIFIC AUDIT")
print("=" * 78)

# ---------------------------------------------------------------------------
# 0. Correct split root data (Bourbaki convention A_ij = <alpha_i, alpha_j^v>)
# ---------------------------------------------------------------------------
def cartan(t):
    if t[0] == 'A':
        n = int(t[1:])
        return [[2 if i == j else (-1 if abs(i-j) == 1 else 0) for j in range(n)] for i in range(n)]
    if t == 'B2': return [[2, -2], [-1, 2]]
    if t == 'C2': return [[2, -1], [-2, 2]]
    if t == 'B3': return [[2, -1, 0], [-1, 2, -2], [0, -1, 2]]
    if t == 'C3': return [[2, -1, 0], [-1, 2, -1], [0, -2, 2]]
    if t == 'D4':
        A = [[0]*4 for _ in range(4)]
        for i in range(4): A[i][i] = 2
        for (i, j) in [(0,1), (1,2), (1,3)]:
            A[i][j] = A[j][i] = -1
        return A
    if t == 'G2': return [[2, -1], [-3, 2]]
    raise ValueError(t)

def positive_roots(A, row_convention=False):
    """Correct reflection uses column i (val=sum m_j A[j][i]).
    row_convention=True reproduces the Round-22 script's transpose bug."""
    n = len(A); zero = tuple([0]*n)
    def refl(m, i):
        if row_convention:
            val = sum(m[j]*A[i][j] for j in range(n))
        else:
            val = sum(m[j]*A[j][i] for j in range(n))
        mm = list(m); mm[i] -= val
        return tuple(mm)
    st = [tuple(1 if j == i else 0 for j in range(n)) for i in range(n)]
    seen = set(st); stack = list(st)
    while stack:
        m = stack.pop()
        for i in range(n):
            mm = refl(m, i)
            if mm == zero or mm in seen: continue
            seen.add(mm); stack.append(mm)
    return sorted([m for m in seen if all(x >= 0 for x in m) and any(x > 0 for x in m)])

def weyl_degrees(t):
    if t[0] == 'A': return [i+2 for i in range(int(t[1:]))]
    if t[0] in ('B','C'): return [2*i+2 for i in range(int(t[1:]))]
    if t == 'D4': return [2, 4, 4, 6]
    if t == 'G2': return [2, 6]
    raise ValueError(t)

def comp_types(t, A, I):
    I = set(I); rem = set(I); comps = []
    while rem:
        s = next(iter(rem)); comp = {s}; stk = [s]; rem.remove(s)
        while stk:
            i = stk.pop()
            for j in list(rem):
                if A[i][j] != 0 or A[j][i] != 0:
                    rem.remove(j); comp.add(j); stk.append(j)
        comps.append(sorted(comp))
    out = []
    for c in comps:
        if len(c) == 1: out.append('A1'); continue
        sub = [[A[i][j] for j in c] for i in c]; k = len(c)
        vals = {(sub[i][j], sub[j][i]) for i in range(k) for j in range(k) if i != j and sub[i][j] != 0}
        if vals <= {(-1, -1)}:
            degs = [sum(1 for j in range(k) if j != i and sub[i][j] != 0) for i in range(k)]
            if k == 4 and degs.count(3) == 1:
                out.append('D4')
            else:
                out.append('A'+str(k))
        elif (-1, -3) in vals or (-3, -1) in vals: out.append('G2')
        else: out.append('B'+str(k))  # B/C degrees coincide
    return out

def face_zeta(t, j, row=False):
    A = cartan(t); n = len(A)
    pos = positive_roots(A, row_convention=row)
    H = [sum(r[k] for r in pos) for k in range(n)]
    N = len(pos)
    Ainv = sp.Matrix(A).inv()
    c = [Ainv[j-1, k] for k in range(n)]
    D = int(sp.lcm([sp.fraction(sp.Rational(cc))[1] for cc in c]))
    p = [int(sp.Rational(cc*D)) for cc in c]
    total = 0
    for mask in range(1 << n):
        I = [k for k in range(n) if (mask >> k) & 1]
        NI = sum(1 for r in pos if all(r[k] == 0 for k in range(n) if k not in I))
        L = q**NI * (q-1)**(n-len(I))
        for typ in comp_types(t, A, I):
            for dg in weyl_degrees(typ):
                L *= q**dg - 1
        prod = 1
        for k in range(n):
            if k not in I:
                r = w**p[k] / q**H[k]
                prod *= r/(1-r)
        total += q**(-N+NI)/L * prod
    F = sp.factor(sp.together(total))
    sigma = min(sp.Rational(D*H[k], p[k]) for k in range(n) if p[k] != 0)
    return F, D, p, H, sigma, pos

print("\n[A] ROOT-SYSTEM FACE FORMULA: correct vs Round-22 row/transpose convention")
examples = [('C2',1),('C2',2),('B2',1),('B2',2),('G2',1),('G2',2),
            ('B3',3),('C3',1),('D4',1),('D4',3),('D4',4),('A3',2)]
correct = {}
for t, j in examples:
    Fc, Dc, pc, Hc, sigc, posc = face_zeta(t, j, row=False)
    Fr, Dr, pr, Hr, sigr, posr = face_zeta(t, j, row=True)
    correct[(t, j)] = (Fc, Dc, pc, Hc, sigc)
    flag = "SAME" if sp.simplify(Fc - Fr) == 0 else "DIFFER"
    print(f"  {t},omega_{j}: correct H={Hc} p={pc} D={Dc} sigma={sigc} | row-script H={Hr} p={pr} sigma={sigr} | F {flag}")
    if flag == "DIFFER":
        print(f"    correct num = {sp.factor(sp.fraction(sp.together(Fc))[0])}")
        print(f"    correct den = {sp.factor(sp.fraction(sp.together(Fc))[1])}")

# A-case normalization audit
print("\n[A2] A-type normalization: face sum (adjoint) vs Round-21 GL F_d")
def F_d_GL(d):
    P = sp.prod([q**k - 1 for k in range(1, d+1)])
    return sp.factor(sum(w**i for i in range(d)) /
                     (P * sp.prod([q**k - w for k in range(1, d)])))
for d in range(2, 6):
    Fad, _, _, _, sig, _ = face_zeta('A'+str(d-1), 1, row=False)
    FGL = F_d_GL(d)
    print(f"  A_{d-1}: face=(q-1)F_GL? {sp.simplify(Fad/(q-1)-FGL)==0}; face=F_GL? {sp.simplify(Fad-FGL)==0}; sigma={sig}")

# Check paper Cor 2.2 printed formula is GL (missing q-1 factor in adjoint face)
print("  Paper (2.7) printed without (q-1) equals F_GL, not F_ad; ratio F_ad/F_(2.7) = q-1.")

# Dual / triality relations corrected
print("\n[A3] Dual/triality checks (corrected root data)")
for (t1,j1,t2,j2) in [('C2',1,'B2',2),('C2',2,'B2',1),('D4',1,'D4',3),('D4',1,'D4',4)]:
    F1 = correct[(t1,j1)][0]; F2 = correct[(t2,j2)][0]
    print(f"  {t1},w{j1} == {t2},w{j2}: {sp.simplify(F1-F2)==0}")

# Direct mass-enumeration cross-check with correct H and Levi orders (independent of face algebra)
print("\n[A4] Direct coweight enumeration vs corrected face formula (q=2,w=0.3, cutoff=8)")
def direct_mass(t, j, qv=2, wv=0.3, cut=8):
    A = cartan(t); n = len(A); pos = positive_roots(A); N = len(pos)
    H = [sum(r[k] for r in pos) for k in range(n)]
    Ainv = sp.Matrix(A).inv(); c = [Ainv[j-1, k] for k in range(n)]
    D = int(sp.lcm([sp.fraction(sp.Rational(cc))[1] for cc in c]))
    p = [int(sp.Rational(cc*D)) for cc in c]
    tot = mp.mpf(0)
    for g in itertools.product(range(cut+1), repeat=n):
        I = [k for k in range(n) if g[k] == 0]
        NI = sum(1 for r in pos if all(r[k] == 0 for k in range(n) if k not in I))
        L = mp.mpf(qv)**NI * (qv-1)**(n-len(I))
        for typ in comp_types(t, A, I):
            for dg in weyl_degrees(typ): L *= qv**dg - 1
        B = sum(H[k]*g[k] for k in range(n))
        mass = mp.mpf(qv)**(-(N+B-NI))/L
        tot += mass * mp.mpf(wv)**sum(p[k]*g[k] for k in range(n))
    return tot
for t, j in [('C2',1),('C2',2),('B2',1),('B2',2),('G2',1),('G2',2),('A3',2)]:
    Fc = correct[(t, j)][0]
    val = mp.mpf(str(sp.N(Fc.subs({q: 2, w: sp.Rational(3,10)}), 30)))
    dirv = direct_mass(t, j)
    print(f"  {t},w{j}: rational={mp.nstr(val,10)} direct={mp.nstr(dirv,10)} diff={mp.nstr(abs(val-dirv),4)}")

# ---------------------------------------------------------------------------
# B. Poles, residues, periodicity, divisor correction, cusp tail
# ---------------------------------------------------------------------------
print("\n[B] RESIDUES / PERIODICITY / DIVISOR / CUSP TAIL")
# Exact symbolic residue formula (3.2) for A-case
for d in range(2, 6):
    # F_d^GL as in Round 21
    P = sp.prod([q**k - 1 for k in range(1, d+1)])
    F = sp.together(sum(w**i for i in range(d)) /
                    (P * sp.prod([q**k - w for k in range(1, d)])))
    ok = True
    for k in range(1, d):
        # coefficient of 1/(w-q^k): residue in w = lim (w-q^k)F
        resw = sp.simplify(sp.limit((w - q**k)*F, w, q**k))
        # formula for Res_w from paper (3.2) times log q / d * q^k:
        Nd = sum(q**(k*i) for i in range(d))
        Pkm1 = sp.prod([q**j - 1 for j in range(1, k)]) if k > 1 else 1
        Pdm1k = sp.prod([q**j - 1 for j in range(1, d-k)]) if d-k > 1 else 1
        formula = ((-1)**k * Nd / (q**(k*(2*d-k-1)//2) * (q**d - 1) * sp.prod([q**j-1 for j in range(1, d)]) * Pkm1 * Pdm1k))
        # Res_w = (d/(log q q^k)) * formula *? actual: Res_s = Res_w * d/(log q q^k) = formula*d/log q
        # => Res_w = formula * q^k / log q? wait Res_s = (-1)^k d Nd/(log q q^...); Res_w = Res_s * log q q^k / d = formula? need compare
        # Compute Res_s directly: Res_s = Res_w * d/(log q q^k)
        Res_s = sp.simplify(resw * d/(sp.log(q)*q**k))
        target = ((-1)**k * d * Nd / (sp.log(q) * q**(k*(2*d-k-1)//2) * (q**d-1) *
                  sp.prod([q**j-1 for j in range(1, d)]) * Pkm1 * Pdm1k))
        if sp.simplify(Res_s - target) != 0:
            ok = False
    print(f"  A_{d-1}: residue formula (3.2) exact symbolic for all k: {ok}")

# Periodic tail formula and general R_j check (C2w2 correct has two simple real poles q^3,q^4)
print("\n[B2] C2,omega_2 (correct) exact tail / paper (3.6) factor-alpha audit")
Fc = correct[('C2',2)][0]
qv = 2
Fnum = sp.Poly(sp.expand(sp.fraction(sp.together(Fc))[0].subs(q, qv)), w)
Fden = sp.Poly(sp.expand(sp.fraction(sp.together(Fc))[1].subs(q, qv)), w)
# C at alpha=8,16 for (1-w/alpha)^-1
for alpha in [8, 16]:
    Cval = sp.simplify(sp.limit((1 - w/alpha)*Fc.subs(q, qv), w, alpha))
    print(f"  alpha={alpha}: C=lim(1-w/alpha)F = {Cval}; C/(alpha-1) = {sp.N(Cval/(alpha-1),12)}")
C8 = sp.limit((1 - w/8)*Fc.subs(q, 2), w, 8)
# exact tail from coefficients vs closed
Ncut = 20
# a_n formula = C8/8^n + C16/16^n (both simple)
C16 = sp.limit((1 - w/16)*Fc.subs(q, 2), w, 16)
def M_closed(N):
    return C8/8**N/(8-1) + C16/16**N/(16-1)
def M_trunc(N, extra=60):
    return sum(C8/8**(N+m) + C16/16**(N+m) for m in range(1, extra+1))
print(f"  closed tail vs truncation (N=10): {sp.N(M_closed(10)-M_trunc(10),20)}")
print(f"  paper (3.6) A_paper=C*alpha/(alpha-1) vs true A=C/(alpha-1): ratio alpha=8; "
      f"paper A={sp.N(C8*8/7,10)}, true A={sp.N(C8/7,10)}, 1/84={sp.N(sp.Rational(1,84),10)}")

# Double-pole general R_2 check on D4,omega_1 (q=2), pole at w=q^6=64 double
print("\n[B3] D4 double-pole R_2 tail check")
Fd4 = correct[('D4',1)][0]
# partial fraction coefficients around double pole alpha=64 in t=w: C2/(1-w/64)^2 + C1/(1-w/64)
# use sympy series in u=1-w/64, w=64*(1-u)
u = sp.Symbol('u')
Ft = sp.together(Fd4.subs(q, 2)).subs(w, 64*(1-u))
ser = sp.series(Ft, u, 0, 3).removeO().expand()
C2 = sp.simplify(ser.coeff(u, 2)); C1 = sp.simplify(ser.coeff(u, 1))
# Formula M = sum_{alpha,j} C_{alpha,j} alpha^{-N} R_j(N,alpha)
R1 = 1/(64-1); R2 = ((sp.Symbol('N')+2)*64 - (sp.Symbol('N')+1))/(64-1)**2
N0 = 10
# coefficients around alpha=64: from F ~ C2 u^-2 + C1 u^-1; coefficient a_{N0+m} = C2 binom(N0+m+1,1)64^{-(N0+m)} + C1 64^{-(N0+m)}
def tail_pole(N):
    mm = sp.Symbol('m')
    # direct finite sum vs formula
    direct = 0; closed = 0
    for m in range(1, 80):
        direct += (C2*(N+m+1) + C1)/64**(N+m)
    closed = C2*64**(-N)*(((N+2)*64-(N+1))/(63**2)) + C1*64**(-N)/63
    return sp.N(direct, 30), sp.N(closed, 30)
d1, c1 = tail_pole(10)
print(f"  D4 alpha=64 C1={C1}, C2={C2}")
print(f"  R1,R2 formula vs truncated sum: direct={d1}, closed={c1}, diff={sp.N(d1-c1,5)}")

# Divisor correction at vertical poles: zeta(d s_{k,m}) vs zeta(d^2 k)
print("\n[B4] Vertical-pole divisor correction (nonzero since Re(d s)=d^2 k >= 4 > 1)")
for (d, qv, k, m) in [(2,2,1,1),(2,3,1,1),(3,2,2,1),(2,2,2,1)]:
    s_km = d*k + 2j*mp.pi*m*d/mp.log(qv)
    z_wrong = mp.zeta(d*d*k)
    z_right = mp.zeta(d*s_km)
    rel = abs((z_right - z_wrong)/z_right)
    print(f"  d={d},q={qv},k={k},m={m}: ds=d^2k+2pi i m d^2/logq realpart={d*d*k} "
          f"|zeta(ds)|={mp.nstr(abs(z_right),8)} rel_diff_vs_zeta(d^2k)={mp.nstr(rel,5)}")

# vertical periodicity and scaled zero non-cancel symbolic
print("\n[B5] Periodicity / A-case zero-pole locations")
for d in [2,3,4]:
    # w(s+2pi i d/log q) = w(s)*exp(2pi i)=w; check numeric
    s = mp.mpc(0.7, 1.3)
    qv = 2
    w1 = mp.e**(s*mp.log(qv)/d)
    w2 = mp.e**((s + 2j*mp.pi*d/mp.log(qv))*mp.log(qv)/d)
    print(f"  d={d}: |w(s+2pi i d/logq)-w(s)|={mp.nstr(abs(w1-w2),5)}; pole w=q^k at s=dk; zero w^d=1 at s=2pi i n/logq")
    # annulus non-cancel bound symbolic minimum via triangle inequality on |w|=2^{1/(2d^2)}
    get_n = lambda z: sum(z**i for i in range(d))
    # lower bound |N_d(w)| >= 1 - |w| - ...?  crude grid
    rr = qv**(1/(2*d*d))
    grid = [abs(sum((rr*mp.e**(2j*mp.pi*t/64))**i for i in range(d))) for t in range(64)]
    print(f"    circle radius 2^(1/{2*d*d}), min|N_d|={mp.nstr(min(grid),6)}>0")

# ---------------------------------------------------------------------------
# C. Non-cancellation / G2 caveat on corrected formulas
# ---------------------------------------------------------------------------
print("\n[C] NON-CANCELLATION ROOT/ANNULUS CHECK (corrected formulas)")
def num_roots_mod(F, qv):
    num = sp.fraction(sp.together(F))[0]
    pnum = sp.Poly(sp.expand(num.subs(q, qv)), w)
    coeffs = [mp.mpf(str(sp.N(c, 50))) for c in pnum.all_coeffs()]
    roots = mp.polyroots(coeffs, maxsteps=500, extraprec=100)
    return roots
for t, j in [('C2',1),('C2',2),('B2',1),('B2',2),('B3',3),('C3',1),('D4',1),('G2',1),('G2',2)]:
    Fc, D, p, H, sig = correct[(t, j)]
    for qv in (2, 3):
        roots = num_roots_mod(Fc, qv)
        hi = mp.mpf(qv)**(mp.mpf(1)/(D*sig))
        inside = [r for r in roots if 1 < abs(r) < hi]
        print(f"  {t},w{j} q={qv}: sigma={sig} D={D} annulus_hi={mp.nstr(hi,5)} "
              f"root_moduli={[mp.nstr(abs(r),5) for r in roots]} inside={len(inside)}")
print("\n[C2] G2,omega_1 annulus-inclusion by q (uses correct sigma=5)")
Fg1 = correct[('G2',1)][0]; Dg1, sigg1 = correct[('G2',1)][1], correct[('G2',1)][4]
Fg2 = correct[('G2',2)][0]; Dg2, sigg2 = correct[('G2',2)][1], correct[('G2',2)][4]
for qv in [2,3,4,5,7,8,9,11]:
    for name, F, D, sig in [('G2w1',Fg1,Dg1,sigg1),('G2w2',Fg2,Dg2,sigg2)]:
        roots = num_roots_mod(F, qv)
        hi = mp.mpf(qv)**(mp.mpf(1)/(D*sig))
        inside = sum(1 for r in roots if 1 < abs(r) < hi)
        mods = sorted([float(abs(r)) for r in roots])
        print(f"  q={qv:2d} {name}: ann_hi={float(hi):.5f} mods={[round(x,5) for x in mods]} inside={inside}")

# Values at first zeta zeros for corrected affected examples (nonzero check)
print("\n[C3] Corrected Z(rho_j/sigma) first 3 zeta zeros (q=2), nonzero check")
gammas = [mp.zetazero(i).imag for i in range(1,4)]
for t, j in [('C2',1),('G2',1),('G2',2),('B3',3),('C3',1),('D4',1)]:
    Fc, D, p, H, sig = correct[(t, j)]
    expr = sp.N(Fc.subs(q, 2), 30)
    fn = sp.lambdify(w, expr, 'mpmath')
    vals = []
    for gam in gammas:
        s0 = mp.mpc(0.5, gam)/sig
        ww = mp.e**(s0*mp.log(2)/D)
        vals.append(abs(fn(ww)))
    print(f"  {t},w{j} (sigma={sig}): |Z(rho_j/sigma)|={[mp.nstr(v,6) for v in vals]}")

# ---------------------------------------------------------------------------
# D. Lean/MZV textual and exact spot checks
# ---------------------------------------------------------------------------
print("\n[D] LEAN / MZV AUDIT SPOT CHECKS (read-only)")
files = {
    'PGLHeightZeta': os.path.expanduser('~/newmath/lean/rational-scale/RationalScale/PGLHeightZeta.lean'),
    'GlnArtin/Hilbert': os.path.expanduser('~/newmath/lean/gln-artin/GlnArtin/Hilbert.lean'),
    'GlnArtin/Concrete': os.path.expanduser('~/newmath/lean/gln-artin/GlnArtin/Concrete.lean'),
    'Mzv/PartialFraction': os.path.expanduser('~/newmath/lean/mzv/Mzv/PartialFraction.lean'),
    'Mzv/ShuffleTwoTwo': os.path.expanduser('~/newmath/lean/mzv/Mzv/ShuffleTwoTwo.lean'),
}
for name, path in files.items():
    txt = open(path).read()
    counts = {tok: len(re.findall(r'\b'+tok+r'\b', txt)) for tok in ['sorry','admit','axiom','native_decide']}
    print(f"  {name}: lines={len(txt.splitlines())} token_counts={counts}")
    if name == 'PGLHeightZeta':
        for thm in ['pgl_poly_partial_fraction','pgl_partial_fraction','pglF_ne_zero_of_norm_range',
                    'pgl_tail_series_eq_formula','pglA_zero_GL','pglF_rank_two_catalog','pglF_rank_three']:
            print(f"    has {thm}: {thm in txt}")
# rel0 polynomial identity exact check
x = sp.Symbol('x')
poly = (x**4*(1+x)**2*(x+2)**2 + x**4*(1+x)**4*(x+2)**2
        - 2*x**4*(1+x)**2*(x+2)**4 - 8*x**2*(1+x)**4*(x+2)**2
        + x**2*(1+x)**2*(x+2)**4 + x**2*(1+x)**4*(x+2)**4)
print(f"  MZV rel0 cleared polynomial expands to zero: {sp.expand(poly)==0}")
# shuffle z2,z2 counts independently
def shuffles(u, v):
    if not u: return [v]
    if not v: return [u]
    return ([[u[0]] + z for z in shuffles(u[1:], v)] +
            [[v[0]] + z for z in shuffles(u, v[1:])])
z2 = ['x','y']
sh = shuffles(z2, z2)
z2z2 = ['x','y','x','y']; z3z1 = ['x','x','y','y']
print(f"  MZV shuffle z2 sh z2 counts: z2z2={sh.count(z2z2)}, z3z1={sh.count(z3z1)}, len={len(sh)} (expected 2,4,6)")

print("\n" + "=" * 78)
print("END AUDIT")
print("=" * 78)
