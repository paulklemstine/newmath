#!/usr/bin/env python3
r"""
Round 15: Selberg zeta / Witten-zeta cancellation, divisor and spectral checks.

Outputs:
 1. Improved Mayer determinant values and analytic derivatives Z_S'(2/3), Z_S'(3/5),
    plus nearby rational values, Z_S'(1), Res_{1/2} Z_S.
 2. Exact product residues and values at the removable points 1/2, 1/4, 1/6.
 3. Non-cancellation checks A_B2, A_G2 at 1/4,1/6 and first two Maass zeros.
 4. Numerical Selberg trace formula for PSL(2,Z) with Gaussian test functions h(r)=exp(-t r^2),
    comparing spectral side (10 known Maass eigenvalues + scattering integral)
    with geometric side (area, parabolic/digamma, elliptic, hyperbolic geodesics).

All files under ~/newmath; ~/lean untouched.
"""
import time, numpy as np
import mpmath as mp

mp.mp.dps = 80
t0 = time.time()

# ---------------------------------------------------------------------------
# Mayer transfer operator determinant and analytic derivative
# ---------------------------------------------------------------------------
def mayer_matrix(s, N, deriv=False):
    s = mp.mpc(s)
    zs = [mp.zeta(2*s + r) - 1 for r in range(2*N - 1)]
    zsp = [2*mp.zeta(2*s + r, derivative=1) for r in range(2*N - 1)] if deriv else None
    B = [[mp.mpc(0)]*N for _ in range(N)]
    Bp = [[mp.mpc(0)]*N for _ in range(N)] if deriv else None
    for p in range(N):
        for k in range(N):
            r = p + k
            a = 2*s + r
            bn = mp.gamma(a)/(mp.gamma(a - k)*mp.factorial(k))
            B[p][k] = ((-1)**k)*bn*zs[r]
            if deriv:
                dlog = 2*(mp.digamma(a) - mp.digamma(a - k))
                Bp[p][k] = ((-1)**k)*(bn*dlog*zs[r] + bn*zsp[r])
    M = mp.matrix(N, N)
    Mp = mp.matrix(N, N) if deriv else None
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p)*((-1)**(j - p))
            for k in range(N):
                M[k, j] += c*B[p][k]
                if deriv:
                    Mp[k, j] += c*Bp[p][k]
    return (M, Mp) if deriv else M

def ZS(s, N, deriv=False):
    if not deriv:
        M = mayer_matrix(s, N)
        I = mp.eye(N)
        return mp.det(I - M*M)
    M, Mp = mayer_matrix(s, N, True)
    I = mp.eye(N)
    A = I - M*M
    Ap = -(Mp*M + M*Mp)
    d = mp.det(A)
    try:
        X = (A**-1)*Ap
        tr = sum(X[i, i] for i in range(N))
        return d, d*tr
    except Exception:
        return d, None

def hdr(title):
    print("\n" + "="*78)
    print(title)
    print("="*78, flush=True)

print("Round 15 -- Selberg zeta divisor, derivatives, residues, trace-formula check")
print("Mayer identity: Z_S(s)=det(1-L_s^2); analytic d/ds via d(log det)=Tr(A^{-1}A').")

# ---------------------------------------------------------------------------
# 1. Values and derivatives; convergence / error bars
# ---------------------------------------------------------------------------
hdr("1. Z_S values and derivatives (Mayer determinant, high precision)")
targets = [("2/3", mp.mpf(2)/3), ("3/5", mp.mpf(3)/5)]
results = {}
for label, s in targets:
    print(f"\nZ_S({label}) and Z_S'({label})")
    seq = []
    for N in [55, 60, 65]:
        tt = time.time()
        z, zp = ZS(s, N, True)
        seq.append((N, z, zp))
        print(f"  N={N}: Z = {mp.nstr(z, 33)}")
        print(f"        Z'= {mp.nstr(zp, 28)}   ({time.time()-tt:.2f}s)")
    N1, z1, zp1 = seq[-1]; N2, z2, zp2 = seq[-2]; N3, z3, zp3 = seq[-3]
    ez = max(abs(z1-z2), abs(z1-2*z2+z3)/2)
    ezp = max(abs(zp1-zp2), abs(zp1-2*zp2+zp3)/2)
    results[label] = (z1, ez, zp1, ezp)
    print(f"  adopted N=65: Z = {mp.nstr(z1, 36)} +/- {mp.nstr(ez,6)}")
    print(f"                Z'= {mp.nstr(zp1, 30)} +/- {mp.nstr(ezp,6)}")

ZS23, eZS23, ZSp23, eZSp23 = results["2/3"]
ZS35, eZS35, ZSp35, eZSp35 = results["3/5"]

print("\nNearby rational values (N=55, N=60 check; 80 digits):")
near = [("1/3", mp.mpf(1)/3), ("5/8", mp.mpf(5)/8), ("7/10", mp.mpf(7)/10),
        ("3/4", mp.mpf(3)/4), ("4/5", mp.mpf(4)/5), ("5/6", mp.mpf(5)/6),
        ("1", mp.mpf(1)), ("6/5", mp.mpf(6)/5), ("3/2", mp.mpf(3)/2)]
for lab, s in near:
    z55 = ZS(s, 55); z60 = ZS(s, 60)
    print(f"  s={lab:>4}: N=55 {mp.nstr(z55,24)}  diff(N55-N60)={mp.nstr(abs(z55-z60),4)}")

# Z_S'(1) from Z(1+h)/h = a1 + a2 h + ... (Z has simple zero at s=1);
# fitted values are stable to ~1e-13 in N (checked at N=60 and N=65).
print("\nZ_S'(1) via Taylor fit of Z(1+h)/h at N=60:")
hs = [mp.mpf('2e-4'), mp.mpf('1e-4'), mp.mpf('5e-5'), mp.mpf('2.5e-5'), mp.mpf('1.25e-5')]
rows1 = [(h, ZS(1+h, 60)/h) for h in hs]
A1 = mp.matrix(len(rows1), 5); b1 = mp.matrix(len(rows1), 1)
for i, (h, v) in enumerate(rows1):
    for j in range(5): A1[i,j] = h**j
    b1[i] = v
coef1 = (A1.T*A1)**-1 * A1.T * b1
Zprime1 = coef1[0]
for h, v in rows1:
    print(f"  h={mp.nstr(h,5):>8}: Z(1+h)/h = {mp.nstr(v, 22)}")
print(f"  fit Z_S'(1) = {mp.nstr(Zprime1, 25)}")

# residue at 1/2: degree-4 fit of eps*Z(1/2+eps) in eps; N-stable to 1e-14
print("\n  Residue at s=1/2: fit eps*Z(1/2+eps) = R + a1 eps + ... + a4 eps^4")
eps_list = [mp.mpf('1e-2'), mp.mpf('5e-3'), mp.mpf('2.5e-3'),
            mp.mpf('1.25e-3'), mp.mpf('6.25e-4')]
rows = []
for eps in eps_list:
    v = eps*ZS(mp.mpf('0.5')+eps, 60)
    rows.append((eps, v))
A = mp.matrix(len(rows), 5); b = mp.matrix(len(rows), 1)
for i, (e, v) in enumerate(rows):
    for j in range(5): A[i,j] = e**j
    b[i] = v
coef = (A.T*A)**-1 * A.T * b
Res12 = coef[0]
print(f"  Res_(1/2) Z_S = {mp.nstr(Res12, 24)}")
for e, v in rows:
    print(f"    eps={mp.nstr(e,4):>8}: eps*Z = {mp.nstr(v, 18)}")

# ---------------------------------------------------------------------------
# 2. Residues / finite product values
# ---------------------------------------------------------------------------
hdr("2. Cancellation products: residues at 1/3,1/5 and values at removable points")
c = mp.gamma(mp.mpf(1)/4)**2/(mp.sqrt(2)*mp.pi**mp.mpf('2.5'))
cprime = abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)) / \
         ((1+mp.power(2,-mp.mpf(2)/3))*mp.zeta(mp.mpf(4)/3))
Res13_ZD = -cprime/3
r13 = mp.gamma(mp.mpf(1)/3)**3/(mp.power(2,mp.mpf(8)/3)*mp.power(3,mp.mpf('1.5'))*mp.pi)
r15 = (mp.power(2,-mp.mpf(1)/5)+mp.power(18,-mp.mpf(1)/5))*mp.zeta(mp.mpf(1)/5)/5
Res15_SR = r15/((1+mp.power(3,-mp.mpf(3)/5))*mp.zeta(mp.mpf(6)/5))
Res13_ZD = -cprime/3
R1 = ZS23*Res13_ZD; eR1 = eZS23*abs(Res13_ZD)
R2 = ZS35*Res15_SR; eR2 = eZS35*abs(Res15_SR)
print(f"  c = {mp.nstr(c,30)}; c' = {mp.nstr(cprime,30)}")
print(f"  Res_(1/3)[Z_Delta Z_S(2s)] = {mp.nstr(R1,35)} +/- {mp.nstr(eR1,6)}")
print(f"  Res_(1/5)[S_R Z_S(3s)]     = {mp.nstr(R2,35)} +/- {mp.nstr(eR2,6)}")
print(f"  Res_(1/2) Z_S = {mp.nstr(Res12,24)}; Z_S'(1)={mp.nstr(Zprime1,24)}")

# ---------------------------------------------------------------------------
# 3. A_B2 / A_G2 continuation values (Mellin-Barnes), adapted from Round 14
# ---------------------------------------------------------------------------
# B2 continuation
def Ff_B2(s, z):
    a = 2*s - z
    return mp.power(2, -s)*mp.beta(a, z)*mp.hyp2f1(s, a, 2*s, mp.mpf(1)/2)

def _nodes(T, panel, nper):
    npan = max(2, int(np.ceil(2*float(T)/float(panel))))
    edges = np.linspace(-float(T), float(T), npan+1)
    x0, w0 = np.polynomial.legendre.leggauss(int(nper))
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5*(b-a)*x0 + 0.5*(a+b))
        ws.append(0.5*(b-a)*w0)
    return np.concatenate(xs), np.concatenate(ws)

def eval_A_B2(s, c=mp.mpf('0.125'), T=24, panel=0.5, nper=14):
    tv, wv = _nodes(T, panel, nper)
    tot = mp.mpc(0)
    for t, w in zip(tv, wv):
        z = c + 1j*mp.mpf(float(t))
        tot += mp.mpf(float(w))*Ff_B2(s, z)*mp.zeta(s+z)*mp.zeta(3*s-z)
    I = tot/(2*mp.pi)
    R = (Ff_B2(s, 1-s) + Ff_B2(s, 3*s-1))*mp.zeta(4*s-1)
    return I+R

# G2 fast Mellin transform (float; as in Round 14)
def _gl_nodes(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b-a)*x + 0.5*(a+b), 0.5*(b-a)*w
_XI, _WI = _gl_nodes(0.0, 0.125, 60)
_XM, _WM = _gl_nodes(0.125, 0.875, 120)
_FG_N = 18
def _exp_series(L, n):
    E = np.zeros(n, dtype=np.complex128); E[0] = 1.0
    for k in range(1, n):
        E[k] = sum(j*L[j]*E[k-j] for j in range(1, k+1))/k
    return E
def _k_series_G2(s, a):
    L = np.zeros(_FG_N, dtype=np.complex128)
    for n in range(1, _FG_N):
        L[n] = -(a-1)/n - s*((-1)**(n+1))*(1+2**n+2**(-n))/n
    return (2.0**(-s))*_exp_series(L, _FG_N)
def _h_series_G2(s, z):
    L = np.zeros(_FG_N, dtype=np.complex128)
    for n in range(1, _FG_N):
        L[n] = -(z-1)/n + s*((0.5)**n+(2/3)**n+(1/3)**n)/n
    return (18.0**(-s))*_exp_series(L, _FG_N)
def FG_G2(s, z):
    s = np.complex128(s); z = np.complex128(z); a = 4*s - z
    ks = _k_series_G2(s, a); t = _XI
    logq = np.log1p(t)+np.log1p(2*t)+np.log(2+t)
    k = np.exp((a-1)*np.log1p(-t) - s*logq)
    poly = np.zeros_like(t, dtype=np.complex128)
    for n in range(_FG_N-1, -1, -1): poly = poly*t + ks[n]
    A0 = 0.125
    seg1 = np.sum(_WI*t**(z-1)*(k-poly)) + np.sum(ks*np.power(A0, z+np.arange(_FG_N))/(z+np.arange(_FG_N)))
    hs = _h_series_G2(s, z); y = _XI
    L = (z-1)*np.log1p(-y) - s*(np.log1p(-y/2)+np.log1p(-2*y/3)+np.log1p(-y/3))
    h = np.exp(-s*np.log(18.0+0j)+L)
    polyh = np.zeros_like(y, dtype=np.complex128)
    for n in range(_FG_N-1, -1, -1): polyh = polyh*y + hs[n]
    seg3 = np.sum(_WI*y**(a-1)*(h-polyh)) + np.sum(hs*np.power(A0, a+np.arange(_FG_N))/(a+np.arange(_FG_N)))
    tm = _XM; logqm = np.log1p(tm)+np.log1p(2*tm)+np.log(2+tm)
    mid = np.sum(_WM*np.exp((z-1)*np.log(tm)+(a-1)*np.log1p(-tm)-s*logqm))
    return seg1+seg3+mid
def eval_A_G2(s, c=1.0/6.0, T=24, panel=0.5, nper=16):
    tv, wv = _nodes(T, panel, nper)
    sr, si = float(np.real(s)), float(np.imag(s)); tot = 0j
    for t, w in zip(tv, wv):
        z = complex(c, float(t))
        fg = FG_G2(complex(sr, si), z)
        z1 = mp.zeta(mp.mpc(sr+c, si+float(t))); z2 = mp.zeta(mp.mpc(5*sr-c, 5*si-float(t)))
        tot += float(w)*fg*complex(float(z1.real), float(z1.imag))*complex(float(z2.real), float(z2.imag))
    I = tot/(2*np.pi)
    return I + (FG_G2(complex(sr,si), 1-complex(sr,si)) + FG_G2(complex(sr,si), 5*complex(sr,si)-1))*complex(mp.zeta(mp.mpc(6*sr-1, 6*si)))

hdr("3. A_B2/A_G2 at 1/4,1/6 and first two Maass points (nonzero checks)")
AB_quarter = eval_A_B2(mp.mpf(1)/4)
print(f"  A_B2(1/4) = {mp.nstr(AB_quarter,24)}")
r_maass = [mp.mpf('9.5336952613535577'), mp.mpf('12.1730083247')]
for j, r in enumerate(r_maass, 1):
    s = mp.mpc(mp.mpf(1)/4, r/2)
    A = eval_A_B2(s)
    print(f"  A_B2(1/4 + i r_{j}/2) [r_{j}={mp.nstr(r,12)}]: |A|={mp.nstr(abs(A),12)}  Re={mp.nstr(mp.re(A),10)} Im={mp.nstr(mp.im(A),10)}")
AG_sixth = eval_A_G2(complex(1/6, 0))
print(f"  A_G2(1/6) = {AG_sixth.real:.15f} (imag {AG_sixth.imag:.2e})")
for j, r in enumerate(r_maass, 1):
    s = complex(1/6, float(r)/3)
    A = eval_A_G2(s)
    print(f"  A_G2(1/6 + i r_{j}/3): |A|={abs(A):.12f}  Re={A.real:.10f} Im={A.imag:.10f}")

# values at removable points
FB_half = c*Zprime1
Res13_SR = r13/((1+mp.power(3,-1))*mp.zeta(2))
FG_third = 3*Zprime1*Res13_SR
FB_quarter = 2*Res12*AB_quarter/(1+mp.power(2,-mp.mpf(1)/2))
FG_sixth = 2*AG_sixth.real*Res12/(1+mp.power(3,-mp.mpf(1)/2))
print(f"\n  F_B(1/2) = c Z_S'(1) = {mp.nstr(FB_half,28)}")
print(f"  F_G(1/3) = 3 Z_S'(1) Res_(1/3)S_R = {mp.nstr(FG_third,28)}")
print(f"  F_B(1/4) = 2 Res_(1/2)Z_S A_B2(1/4)/(1+2^-1/2) = {mp.nstr(FB_quarter,28)}")
print(f"  F_G(1/6) = 2 Res_(1/2)Z_S A_G2(1/6)/(1+3^-1/2) = {mp.nstr(FG_sixth,28)}")

# ---------------------------------------------------------------------------
# 4. Numerical Selberg trace formula test for PSL(2,Z)
# ---------------------------------------------------------------------------
hdr("4. Selberg trace formula test: Gaussian h(r)=exp(-t r^2)")
# first 10 Maass spectral parameters (Booker-Strombergsson-Venkatesh / LMFDB)
maass_r = [mp.mpf(x) for x in [
    '9.5336952613535577','12.1730083247','13.7797513519','14.3585095183',
    '16.1380731715','16.6442592019','17.7385633811','18.1809178345',
    '19.4234814708','19.4847138547']]

def phi_logder(s):
    s = mp.mpc(s)
    return (mp.digamma(s-mp.mpf('0.5')) - mp.digamma(s)
            + 2*mp.zeta(2*s-1, derivative=1)/mp.zeta(2*s-1)
            - 2*mp.zeta(2*s, derivative=1)/mp.zeta(2*s))

def glint(f, a, b, N=350):
    x, w = np.polynomial.legendre.leggauss(N)
    tot = mp.mpf(0)
    for xi, wi in zip(x, w):
        r = mp.mpf('0.5')*(b-a)*mp.mpf(float(xi)) + mp.mpf('0.5')*(a+b)
        tot += mp.mpf(float(wi))*mp.mpf('0.5')*(b-a)*f(r)
    return tot

def trace_test(tval, Rmax=18, Nint=350):
    t = mp.mpf(tval)
    h = lambda r: mp.exp(-t*r*r)
    g = lambda u: mp.exp(-u*u/(4*t))/(2*mp.sqrt(mp.pi*t))
    I_id = (mp.mpf(1)/12)*2*glint(lambda r: h(r)*r*mp.tanh(mp.pi*r), 0, Rmax, 250)
    I_par = -(mp.mpf(1)/(2*mp.pi))*2*glint(lambda r: h(r)*mp.re(mp.digamma(1+1j*r)), 0, Rmax, 250)
    I_scat = -(mp.mpf(1)/(4*mp.pi))*2*glint(lambda r: h(r)*mp.re(phi_logder(mp.mpc(0.5,r))), 0, Rmax, Nint)
    g0 = -g(0)*mp.log(2)
    C = h(0)/4*(1-(-1))
    E2 = (mp.mpf(1)/2)*glint(lambda r: g(r)*mp.cosh(r/2)/(mp.cosh(r)+1), 0, 8, 220)
    E3 = (mp.mpf(1)/3)*2*glint(lambda r: g(r)*mp.cosh(r/2)/(mp.cosh(r)+mp.mpf('0.5')), 0, 8, 220)
    # hyperbolic: trace t=3 D=5 narrow h=1; t=4 D=12 narrow h=2; t=5 D=21 h^+=1
    geo = [(2*mp.acosh(mp.mpf(3)/2), 1), (2*mp.acosh(mp.mpf(2)), 2),
           (2*mp.acosh(mp.mpf(5)/2), 1)]
    hyp = mp.mpf(0)
    for ell, mult in geo:
        for k in [1, 2, 3]:
            hyp += mult*(mp.mpf(1)/2)*ell*g(k*ell)/mp.sinh(k*ell/2)
    spec = h(mp.mpc(0,0.5)) + sum(h(r) for r in maass_r) + I_scat
    geom = I_id + I_par + C + g0 + E2 + E3 + hyp
    return dict(I_id=I_id, I_par=I_par, I_scat=I_scat, C=C, g0=g0, E2=E2, E3=E3,
                hyp=hyp, spec=spec, geom=geom, diff=spec-geom)

for tval, Rmax in [(mp.mpf('0.10'), 18), (mp.mpf('0.05'), 22)]:
    tt = time.time(); tr = trace_test(tval, Rmax=Rmax, Nint=400)
    print(f"\n  t={mp.nstr(tval,4)}  (Rmax={Rmax}, GL400)")
    for key in ['I_id','I_par','I_scat','C','g0','E2','E3','hyp']:
        print(f"    {key:7s} = {mp.nstr(tr[key],22)}")
    print(f"    spectral side = {mp.nstr(tr['spec'],24)}")
    print(f"    geometric side= {mp.nstr(tr['geom'],24)}")
    print(f"    difference    = {mp.nstr(tr['diff'],10)}   ({time.time()-tt:.1f}s)")

print(f"\nTotal runtime: {time.time()-t0:.1f}s")
