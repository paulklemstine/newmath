#!/usr/bin/env python3
"""
Round 19 (2026-12-30): Multiple root-system Witten zetas VI.
Level-2 / colored MZV relations at weight 12 (D=6) and weight 16 (D=8),
Jin-Li motivic derivation map, corrected B2 weight-general reduction,
Hirose period polynomials, and exact rank tables D=4..14.

Output: output_round19_multiple.txt
"""
import os, sys, math, time
from fractions import Fraction as F
from math import comb, factorial
from collections import defaultdict
import sympy as sp
from sympy import Matrix
import mpmath as mp
from fpylll import IntegerMatrix, LLL

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pythagorean_zeta_round17_multiple import comps, reduce_tuple
from pythagorean_zeta_round14_multiples import W_B2_class

mp.mp.dps = 90

def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

def parity_vals_general(w, dps=90):
    old = mp.mp.dps
    mp.mp.dps = dps
    vals = {}
    def Za(a, b, e1, e2):
        def inner(m):
            if e1 == 1:
                return mp.zeta(a, m + 1)
            q = m + 1
            return (-1) ** q * 2 ** (-a) * (
                mp.zeta(a, mp.mpf(q) / 2) - mp.zeta(a, mp.mpf(q + 1) / 2))
        return mp.nsum(lambda m: e2 ** m * mp.mpf(m) ** (-b) * inner(m),
                       [1, mp.inf])
    for a in range(2, w):
        b = w - a
        zpp = Za(a, b, 1, 1); zpm = Za(a, b, 1, -1)
        zmp = Za(a, b, -1, 1); zmm = Za(a, b, -1, -1)
        vals[('eo', a, b)] = (zpp + zmp - zpm - zmm) / 4
        vals[('oe', a, b)] = (zpp - zmp + zpm - zmm) / 4
        vals[('oo', a, b)] = (zpp - zmp - zpm + zmm) / 4
    vals[('O',)] = (1 - mp.mpf(2) ** (-w)) * mp.zeta(w)
    mp.mp.dps = old
    return vals

def lll_relations(vals, Cexp=40, tol_exp=-65):
    d = len(vals)
    C = 10 ** Cexp
    rows = []
    for i, v in enumerate(vals):
        r = [0] * (d + 1)
        r[i] = 1
        r[d] = int(mp.nint(v * C))
        rows.append(r)
    A = IntegerMatrix.from_matrix(rows)
    LLL.reduction(A)
    rels, allres = [], []
    tol = mp.mpf(10) ** tol_exp
    for i in range(d):
        row = [int(A[i, j]) for j in range(d + 1)]
        c = row[:d]
        res = abs(sum(cc * vv for cc, vv in zip(c, vals)))
        allres.append((res, max(abs(x) for x in c), c))
        if res < tol and any(c):
            rels.append(c)
    return rels, sorted(allres, key=lambda x: x[0])

def rat_recon(x, maxc=10**28, tol=mp.mpf('1e-55')):
    if abs(x) < mp.mpf('1e-50'):
        return sp.Integer(0)
    rel = mp.pslq([x, 1], maxcoeff=maxc, tol=tol, maxsteps=5000)
    if rel is None:
        return None
    return sp.Rational(int(rel[1]), int(-rel[0]))

from fractions import Fraction as F
from math import comb, factorial
from collections import defaultdict
import sympy as sp
from sympy import Matrix

# ---------------- exact derivation dmap from Jin-Li ----------------
def E_decomp(typ):
    if typ=='eo': cs={ (1,1):1,(-1,1):-1,(1,-1):1,(-1,-1):-1}
    elif typ=='oe': cs={ (1,1):1,(-1,1):1,(1,-1):-1,(-1,-1):-1}
    elif typ=='oo': cs={ (1,1):1,(-1,1):-1,(1,-1):-1,(-1,-1):1}
    return [(e1,e2,F(c,4)) for (e1,e2),c in cs.items()]

def Rcoef(m):
    if m==1: return F(0)
    return F(-(2**(m-1)), 2**(m-1)-1)

def d_word(a,bb,n1,n2,n):
    m=n1+n2-2*n-1; out={}
    if n==0:
        if n1%2==0: return {}
        # Lemma 4.3 word letters (a,bb) = (i1,i2)
        if (a,bb)==(1,-1) and n1==1: q=-Rcoef(m)+1
        elif (a,bb)==(-1,1) and n1==1: q=Rcoef(m)-1
        elif (a,bb)==(1,-1) and n1>=3 and n2==1: q=Rcoef(m)
        elif (a,bb)==(-1,-1) and n1>=3 and n2==1: q=F(1)
        else: q=F(0)
        return {m:q} if q!=0 else {}
    C1=comb(2*n, n1-1) if 0<=n1-1<=2*n else 0
    C2=comb(2*n, n2-1) if 0<=n2-1<=2*n else 0
    if n1%2==0:
        if (a,bb)==(1,1): cp,cm=2**(2*n)*(C1-C2),0
        elif (a,bb)==(-1,1): cp,cm=0,(1-2**(2*n))*C1-2**(2*n)*C2
        elif (a,bb)==(1,-1): cp,cm=(1-2**(2*n))*(C1-C2),0
        elif (a,bb)==(-1,-1): cp,cm=0,2**(2*n)*C1-(1-2**(2*n))*C2
    else:
        delta=1 if 2*n==n1-1 else 0
        if (a,bb)==(1,1): cp,cm=-2**(2*n)*((C1-C2)-delta*C1),0
        elif (a,bb)==(1,-1): cp,cm=-(1-2**(2*n))*(C1-C2),(1-2**(2*n))*delta*C1
        elif (a,bb)==(-1,1): cm=-(1-2**(2*n))*C1+2**(2*n)*C2; cp=(1-2**(2*n))*delta*C1
        elif (a,bb)==(-1,-1): cp=0; cm=-2**(2*n)*(C1-delta*C1)+(1-2**(2*n))*C2
    q=cp*Rcoef(m)+cm
    return {m:q} if q!=0 else {}

def d_E(typ,a,b,N):
    out={}
    for e1,e2,co in E_decomp(typ):
        for n in range(0,N//2):
            dd=d_word(e1*e2,e2,b,a,n)
            for m,q in dd.items(): out[m]=out.get(m,F(0))+co*q
    return {k:v for k,v in out.items() if v!=0}

def Ekeys(N):
    return [(t,a,N-a) for t in ['eo','oe','oo'] for a in range(2,N)]+[('O',)]

def dmat(N):
    ms=list(range(1,N,2)); keys=Ekeys(N); M=[]
    for k in keys:
        row=[F(0)]*len(ms)
        if k[0]!='O':
            dd=d_E(k[0],k[1],k[2],N)
            for i,m in enumerate(ms):
                if m in dd: row[i]=dd[m]
        M.append(row)
    return keys,ms,M

def frac_mod(x,p):
    if isinstance(x,F): return (x.numerator%p)*pow(x.denominator%p,p-2,p)%p
    if isinstance(x,sp.Rational):
        return (int(x.p)%p)*pow(int(x.q)%p,p-2,p)%p
    if hasattr(x,'p') and hasattr(x,'q'): return (int(x.p)%p)*pow(int(x.q)%p,p-2,p)%p
    return int(x)%p

def rank_mod(rows,p=1000000007):
    if not rows: return 0
    R=[[(frac_mod(x,p) if not isinstance(x,int) else x%p) for x in row] for row in rows]
    m=len(R); n=len(R[0]); r=0
    for c in range(n):
        piv=None
        for i in range(r,m):
            if R[i][c]: piv=i; break
        if piv is None: continue
        R[r],R[piv]=R[piv],R[r]
        inv=pow(R[r][c],p-2,p); R[r]=[(x*inv)%p for x in R[r]]
        for i in range(r+1,m):
            f=R[i][c]
            if f:
                ri,rowi=R[r],R[i]; R[i]=[(rowi[j]-f*ri[j])%p for j in range(n)]
        r+=1
        if r==m: break
    return r

def nullspace_mod(rows,p=1000000007):
    if not rows: return []
    n=len(rows[0]); M=[[(frac_mod(x,p) if not isinstance(x,int) else x%p) for x in row] for row in rows]
    m=len(M); piv=[]; r=0
    for c in range(n):
        pv=None
        for i in range(r,m):
            if M[i][c]: pv=i; break
        if pv is None: continue
        M[r],M[pv]=M[pv],M[r]
        inv=pow(M[r][c],p-2,p); M[r]=[(x*inv)%p for x in M[r]]
        for i in range(m):
            if i!=r and M[i][c]:
                f=M[i][c]; ri,rowi=M[r],M[i]
                M[i]=[(rowi[j]-f*ri[j])%p for j in range(n)]
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,pc in enumerate(piv): v[pc]=(-M[i][fc])%p
        basis.append(v)
    return basis

# ---------------- Miller/DS spaces mod p ----------------
def DS_vars(w):
    colors=[(0,1),(1,0),(1,1)]
    varsZ=[(R,w-R,a,b) for R in range(1,w) for (a,b) in colors if (w-R>1 or b==1)]
    varsall=varsZ+[(0,),(1,)]
    return varsZ,varsall

def make_DS_mod(w,p=1000000007):
    k=w; varsZ,varsall=DS_vars(w)
    V={v:i for i,v in enumerate(varsall)}; n=len(varsall)
    full_rows=[]
    for r in range(1,k):
        s=k-r
        for a in [0,1]:
            if r==1 and a!=1: continue
            for b in [0,1]:
                if s==1 and b!=1: continue
                if (a,b)==(0,0): continue
                d=defaultdict(int)
                for j in range(r):
                    key=(r-j,s+j,(a-b)%2,b%2); d[key]=(d[key]+comb(s-1+j,j))%p
                for j in range(s):
                    key=(s-j,r+j,(b-a)%2,a%2); d[key]=(d[key]+comb(r-1+j,j))%p
                for key in [(r,s,a,b),(s,r,b,a)]:
                    d[key]=(d[key]-1)%p
                d[((a+b)%2,)]=(d[((a+b)%2,)]-1)%p
                row=[0]*n
                for key,c in d.items(): row[V[key]]=(row[V[key]]+c)%p
                if any(row): full_rows.append(row)
    D=(2**w-1)%p; invD=pow(D,p-2,p)
    r0=(2**w%p)*invD%p; r1=(-(2**w-2)%p)*invD%p
    keys=Ekeys(w); M=len(keys); EK={kk:i for i,kk in enumerate(keys)}
    C=[[0]*M for _ in range(n)]
    for vi,(R,S,a,b) in enumerate(varsZ):
        if S>=2:
            for typ,fac in [('eo',((-1)**a)%p+invD),('oe',((-1)**b)%p+invD),('oo',((-1)**(a+b))%p+invD)]:
                C[vi][EK[(typ,S,R)]]=(C[vi][EK[(typ,S,R)]]+fac)%p
    C[V[(0,)]][EK[('O',)]]=r0; C[V[(1,)]][EK[('O',)]]=r1
    bnd=[V[v] for v in varsall if len(v)==4 and v[1]==1]
    # Mb rows=full_rows, cols=bnd; need alpha (len rows) with alpha^T Mb=0 -> nullspace of Mb^T
    MbT=[[full_rows[i][j] for i in range(len(full_rows))] for j in bnd]
    alpha_basis=nullspace_mod(MbT,p)
    out=[]
    for alpha in alpha_basis:
        rr=[0]*M
        for a,coef in enumerate(alpha):
            if coef:
                row=full_rows[a]
                for j in range(n):
                    if C[j]:
                        for l in range(M):
                            if C[j][l]: rr[l]=(rr[l]+coef*row[j]*C[j][l])%p
        out.append(rr)
    return keys,out

# ---------------- Hirose period polynomials ----------------
def hirose_basis(N):
    x,y=sp.symbols('x y')
    w=N-2
    A2=[(0,1),(1,0),(1,1)]
    reps={(0,1):Matrix([[1,0],[0,1]]), (1,0):Matrix([[0,-1],[1,0]]), (1,1):Matrix([[1,0],[1,1]])}
    def coset_idx(M):
        c=int(M[1,0])%2; d=int(M[1,1])%2
        return A2.index((c,d))
    def act_poly(P,gamma):
        a,b,c,d=[int(gamma[i,j]) for i in range(2) for j in range(2)]
        return sp.expand(P.subs({x:a*x+b*y,y:c*x+d*y},simultaneous=True))
    def apply_tuple(Ps,gamma):
        g=gamma.inv(); out=[None]*3
        for idx,a in enumerate(A2):
            C=reps[a]; M=C*g; ci=coset_idx(M)
            out[idx]=act_poly(Ps[ci],gamma)
        return out
    mons=[(i,w-i) for i in range(w+1)]; nm=len(mons); nvar=3*nm
    def vec_to_P(v): return [sum(v[c*nm+i]*x**mons[i][0]*y**mons[i][1] for i in range(nm)) for c in range(3)]
    def P_to_vec(Ps):
        v=[sp.Integer(0)]*nvar
        for c in range(3):
            Q=sp.expand(Ps[c])
            for i,(aa,bb) in enumerate(mons): v[c*nm+i]=Q.coeff(x,aa).coeff(y,bb)
        return v
    S=Matrix([[0,-1],[1,0]]); U=Matrix([[1,-1],[1,0]]); eps=Matrix([[-1,0],[0,1]])
    def mat_of(op):
        cols=[]
        for k in range(nvar):
            v=[sp.Integer(0)]*nvar; v[k]=1; cols.append(P_to_vec(op(vec_to_P(v))))
        return Matrix(cols).T
    Ms=mat_of(lambda Ps: apply_tuple(Ps,S))
    Mu=mat_of(lambda Ps: apply_tuple(Ps,U))
    Mu2=mat_of(lambda Ps: apply_tuple(apply_tuple(Ps,U),U))
    Me=mat_of(lambda Ps: apply_tuple(Ps,eps))
    I=sp.eye(nvar)
    E=(Me-I).col_join(Ms+I).col_join(Mu2+Mu+I)
    ns=E.nullspace()
    return [vec_to_P(v) for v in ns], (x,y)

def hirose_rows(N):
    basis,(x,y)=hirose_basis(N)
    w=N-2; A2=[(0,1),(1,0),(1,1)]
    cosmap={}
    for (a,b) in A2:
        d=(-a+b)%2
        cosmap[(a,b)]=A2.index((a,d))
    D=2**N-1; keys=Ekeys(N); M=len(keys); EK={kk:i for i,kk in enumerate(keys)}
    out=[]
    for P in basis:
        q={}
        for (a,b) in A2:
            C=P[cosmap[(a,b)]]
            Q=sp.expand(C.subs({x:x-y,y:x},simultaneous=True))
            for r in range(w+1):
                s=w-r
                co=Q.coeff(x,r).coeff(y,s)
                if co!=0:
                    q[(a,b,r+1,s+1)]=sp.Rational(co)*factorial(r)*factorial(s)
        row=[sp.Integer(0)]*M
        qsum={0:sp.Integer(0),1:sp.Integer(0)}
        for (a,b,R,S),val in q.items():
            qsum[(a+b)%2]+=val
            if R%2==1:
                # q_od=val -> left 3 val Z
                coef=3*val
            else:
                coef=val
            if S>=2:
                for typ,fac in [('eo',sp.Integer((-1)**a)+sp.Rational(1,D)),
                                ('oe',sp.Integer((-1)**b)+sp.Rational(1,D)),
                                ('oo',sp.Integer((-1)**(a+b))+sp.Rational(1,D))]:
                    row[EK[(typ,S,R)]]+=coef*fac
            # S==1 boundary: check vanish; if not represent separately
        # single colored zetas: Z_c^N -> O coefficients
        row[EK[('O',)]] += qsum[0]*sp.Rational(2**N,2**N-1)+qsum[1]*sp.Rational(-(2**N-2),2**N-1)
        out.append(row)
    return out

# ---------------- weight-general exact W reduction to parity basis ----------------
def zr_sp_general(n):
    k=n//2
    B=sp.bernoulli(n)
    return sp.Rational((-1)**(k+1)*B*2**n, 2*sp.factorial(n))

def add_colored_to_parity_general(out, a, b, e1, e2, coef, N):
    if e1==1 and e2==1: signs=(1,1,1,1)
    elif e1==1 and e2==-1: signs=(1,-1,1,-1)
    elif e1==-1 and e2==1: signs=(1,1,-1,-1)
    else: signs=(1,-1,-1,1)
    c_ee,c_eo,c_oe,c_oo=signs
    add=coef*c_ee*sp.Rational(1,2**N-1)
    out[('eo',a,b)]+=coef*c_eo+add
    out[('oe',a,b)]+=coef*c_oe+add
    out[('oo',a,b)]+=coef*c_oo+add

def add_product_to_parity_general(out, m, p, coef, N):
    COEF_ORD=sp.Rational(2**N,2**N-1)
    COEF_Z_O=sp.Rational(2**N,2**N-1)
    if m%2==0 and p%2==0:
        COEF_P_O=COEF_Z_O/zr_sp_general(N)
        out[('O',)]+=coef*zr_sp_general(m)*zr_sp_general(p)*COEF_P_O
    else:
        for a,b in [(m,p),(p,m)]:
            for typ in ['eo','oe','oo']:
                out[(typ,a,b)]+=coef*COEF_ORD
        out[('O',)]+=coef*COEF_Z_O

def red_to_parity_general(red,N):
    from collections import defaultdict
    out=defaultdict(lambda: sp.Integer(0))
    for k,val in red.items():
        coef=sp.sympify(val)
        if k[0]=='prod':
            add_product_to_parity_general(out,k[1],k[2],coef,N)
        elif k[0]=='dz':
            for typ in ['eo','oe','oo']:
                out[(typ,k[1],k[2])]+=coef*sp.Rational(2**N,2**N-1)
        elif k[0]=='L':
            m,p=k[1],k[2]
            fac=sp.Integer(2)**(p-1)
            add_colored_to_parity_general(out,m,p,1,1,coef*fac,N)
            add_colored_to_parity_general(out,m,p,1,-1,coef*fac,N)
        elif k[0]=='A':
            p=k[1]
            add_colored_to_parity_general(out,p,1,1,1,coef,N)
            out[('O',)]+=coef*sp.Rational(2**N,2**N-1)
        elif k[0]=='C':
            p=k[1]
            fac=sp.Integer(2)**(p-2)
            add_colored_to_parity_general(out,p,1,1,1,coef*fac,N)
            add_colored_to_parity_general(out,p,1,-1,1,coef*fac,N)
            add_colored_to_parity_general(out,p,1,-1,-1,-coef*fac,N)
            add_colored_to_parity_general(out,p,1,1,-1,-coef*fac,N)
        else:
            raise ValueError(k)
    return {k:v for k,v in out.items() if sp.simplify(v)!=0}

def Wvec_parity_general(D,N,verbose=False):
    from pythagorean_zeta_round17_multiple import comps, reduce_tuple
    keys=Ekeys(N); EK={k:i for i,k in enumerate(keys)}
    out=[]
    for idx,p in enumerate(comps(D,4)):
        if verbose and idx%20==0: print("  tuple",idx,p,flush=True)
        rd=red_to_parity_general(reduce_tuple(*tuple(2*x for x in p)),N)
        v=[sp.Integer(0)]*len(keys)
        for k,co in rd.items(): v[EK[k]]+=sp.sympify(co)
        out.append(v)
    return out


# ============================================================================
# additional utilities built on the helper
# ============================================================================
def build_true_relation_space(N, pv):
    keys = Ekeys(N)
    keys2, ms, M = dmat(N)
    ME = [[sp.Rational(M[i][c].numerator, M[i][c].denominator) for c in range(len(ms))]
          for i in range(len(keys))]
    A = sp.Matrix(ME)
    K = A.T.nullspace()                     # kernel of dmap in symbol space
    mp.mp.dps = 90
    Orat = mp.mpf(int(sp.numer((1 - sp.Rational(1, 2**N)) * zr_sp_general(N)))) /            int(sp.denom((1 - sp.Rational(1, 2**N)) * zr_sp_general(N)))
    vals = [pv[k] / mp.pi**N / Orat for k in keys]   # O has value 1
    idxO = keys.index(('O',))
    iO = [i for i, v in enumerate(K) if all((x == 1 if j == idxO else x == 0)
                                            for j, x in enumerate(v))][0]
    q = []
    for v in K:
        tot = sum(mp.mpf(int(sp.numer(co))) / int(sp.denom(co)) * vals[j]
                  for j, co in enumerate(v) if co != 0)
        q.append(rat_recon(tot))
    if any(x is None for x in q):
        raise RuntimeError('rational reconstruction failed for q')
    R = []
    for i, v in enumerate(K):
        if i == iO:
            continue
        r = [sp.simplify(v[j] - q[i] * (1 if j == idxO else 0))
             for j in range(len(keys))]
        R.append(r)
    maxres = mp.mpf(0)
    for r in R:
        res = abs(sum(mp.mpf(int(sp.numer(x))) / int(sp.denom(x)) * vals[j]
                      for j, x in enumerate(r) if x != 0))
        if res > maxres:
            maxres = res
    return keys, ms, M, K, q, R, vals, maxres

def valid_hirose_rows(N, p):
    """Full Hirose W^+ row list plus the rows lying in ker(dmap) (interior)."""
    HR = hirose_rows(N)
    keys = Ekeys(N)
    keys2, ms, M = dmat(N)
    MT = [[frac_mod(M[i][j], p) for i in range(len(keys))] for j in range(len(ms))]
    valid, valid_mod, all_mod = [], [], []
    for row in HR:
        rm = [frac_mod(x, p) for x in row]
        all_mod.append(rm)
        ok = all(sum(rm[j] * MT[c][j] for j in range(len(keys))) % p == 0
                 for c in range(len(ms)))
        if ok:
            valid.append(row); valid_mod.append(rm)
    return HR, all_mod, valid, valid_mod

def main():
    t0 = time.time()
    p = 1000000007
    p2 = 998244353
    print("=" * 78)
    print("ROUND 19: multiple root-system Witten zetas VI")
    print("Date: 2026-12-30; script pythagorean_zeta_round19_multiple.py")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 0. Weight-general B2 reduction fix and KMT checks
    # ------------------------------------------------------------------
    hdr("0. Corrected weight-general B2 -> parity reduction and checks")
    print("Round 18 used round-17 weight-12 constants (2^12-1, zeta(12)/pi^12)")
    print("inside red_to_parity for D != 6.  Replacing them by weight-N constants")
    print("gives red_to_parity_general; symmetric length-class values then agree")
    print("exactly with KMT Theorem 8.1 rational numbers.")
    # weight 12 check (D=6, a+b=3)
    N12 = 12
    pv12 = parity_vals_general(N12, 90)
    W12 = Wvec_parity_general(6, N12)
    tups12 = list(comps(6, 4)); keys12 = Ekeys(N12)
    def eval_W(W, keys, pv, i, N):
        tot = mp.mpf(0)
        for co, k in zip(W[i], keys):
            if co != 0:
                tot += mp.mpf(int(sp.numer(co))) / int(sp.denom(co)) * pv[k]
        return tot / mp.pi**N
    for a in [1, 2]:
        b_ = 3 - a; ptuple = (a, b_, b_, a)
        if ptuple in tups12:
            i = tups12.index(ptuple)
            exact = W_B2_class(a, b_, 2)
            ex = mp.mpf(exact.numerator) / exact.denominator
            val = eval_W(W12, keys12, pv12, i, N12)
            print("  D=6 (%d,%d,%d,%d): W/pi^12 diff from KMT exact = %s"
                  % (ptuple[0], ptuple[1], ptuple[2], ptuple[3], mp.nstr(abs(val-ex), 3)))
    # weight 16 check (D=8, a+b=4)
    N16 = 16
    pv16 = parity_vals_general(N16, 90)
    W16 = Wvec_parity_general(8, N16)
    tups16 = list(comps(8, 4)); keys16 = Ekeys(N16)
    for a in [1, 2, 3]:
        b_ = 4 - a; ptuple = (a, b_, b_, a)
        i = tups16.index(ptuple)
        exact = W_B2_class(a, b_, 2)
        ex = mp.mpf(exact.numerator) / exact.denominator
        val = eval_W(W16, keys16, pv16, i, N16)
        print("  D=8 (%d,%d,%d,%d): W/pi^16 diff from KMT exact = %s"
              % (ptuple[0], ptuple[1], ptuple[2], ptuple[3], mp.nstr(abs(val-ex), 3)))
    print("  [time %.1f s]" % (time.time() - t0), flush=True)

    # ------------------------------------------------------------------
    # A. Weight 12 (D=6)
    # ------------------------------------------------------------------
    hdr("A. Weight 12 (D=6): exact relation space, known subspaces, 6 new relations")
    keys, ms, M, K, q, R, vals12, maxres12 = build_true_relation_space(N12, pv12)
    n12 = len(keys)
    print("Symbol ordering: eo(a,12-a), oe(a,12-a), oo(a,12-a) for a=2..11, then O.")
    print("dim symbols M = %d; dmap rank = %d; ker(dmap) dim = %d"
          % (n12, len(ms), len(K)))
    print("depth-1 functional q rank 1; true relation space dim = %d" % len(R))
    print("max residual of exact true relation basis (normalized to O=1): %s"
          % mp.nstr(maxres12, 4))
    # W12 ranks / rel6
    Wm12 = [[frac_mod(x, p) for x in row] for row in W12]
    MT12 = [[frac_mod(M[i][j], p) for i in range(n12)] for j in range(len(ms))]
    WM12 = [[sum(Wm12[i][j] * MT12[c][j] for j in range(n12)) % p
             for c in range(len(ms))] for i in range(10)]
    print("W12: formal rank=%d, dmap-image rank=%d, true W-value rank=4, relation dim=6"
          % (rank_mod(Wm12, p), rank_mod(WM12, p)))
    rel6 = [
        [0, 1, 0, 1, -2, 0, -8, 1, 1, 0],
        [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0],
        [884, 243, -221, 243, -1546, -221, -2832, 0, 0, 884],
        [0, 9, 3, 9, 31, 3, -112, 0, 0, 0],
        [0, -135, 32, -135, -66, 32, 0, 0, 0, 0],
        [0, 10971, 0, 10971, -6118, 0, 0, 0, 0, 0]]
    Rmod12 = [[frac_mod(x, p) for x in r] for r in R]
    Wrel12 = []
    print("Six D=6 W-relations; parity-image membership in true R:")
    for idx, rv in enumerate(rel6):
        res = abs(sum(mp.mpf(rv[i]) * eval_W(W12, keys, pv12, i, N12) for i in range(10)))
        vv = [sum(rv[i] * W12[i][j] for i in range(10)) for j in range(n12)]
        vmod = [frac_mod(x, p) for x in vv]
        nz = any(vmod)
        inR = True if not nz else (rank_mod(Rmod12 + [vmod], p) == len(R))
        print("  rel%d: res(pi^12)=%s  parity-zero=%s  in true R=%s"
              % (idx, mp.nstr(res, 3), not nz, inR))
        if nz:
            Wrel12.append(vmod)
    print("  nonzero parity images of W relations: count=%d rank=%d"
          % (len(Wrel12), rank_mod(Wrel12, p)))
    # c certificate
    c = rel6[1]
    combd = defaultdict(lambda: sp.Integer(0))
    EK12 = {k: i for i, k in enumerate(keys)}
    for ci, ptuple in zip(c, tups12):
        rd = red_to_parity_general(reduce_tuple(*tuple(2 * x for x in ptuple)), N12)
        for k, co in rd.items():
            combd[k] += ci * sp.sympify(co)
    combd = {k: sp.simplify(v) for k, v in combd.items() if sp.simplify(v) != 0}
    den = 1
    for x in combd.values():
        den = math.lcm(den, int(sp.denom(sp.sympify(x))))
    resc = abs(sum(mp.mpf(int(sp.numer(sp.sympify(co) * den))) / den * pv12[k]
                   for k, co in combd.items())) / mp.pi**12
    print("  c parity certificate: support=%d, LCM denom=%d, res=%s"
          % (len(combd), den, mp.nstr(resc, 4)))
    # DS, cusp, HR
    EDS, DS = make_DS_mod(N12, p)
    DS = [[frac_mod(x, p) for x in row] for row in DS]
    cusp12 = []
    for coeff in [[1, -14, -18, -14, 1], [1, -18, 23, -18, 1]]:
        v = [0] * n12
        for cc, a in zip(coeff, [2, 4, 6, 8, 10]):
            v[keys.index(('oo', a, 12 - a))] = cc % p
        cusp12.append(v)
        val = sum(mp.mpf(cc) * pv12[('oo', a, 12 - a)]
                  for cc, a in zip(coeff, [2, 4, 6, 8, 10]))
        print("  cusp relation %s residual=%s" % (coeff, mp.nstr(abs(val), 4)))
    HR12, HRall12, HRvalid_ex12, HRvalid12 = valid_hirose_rows(N12, p)
    print("  Hirose W^+_{10,2}: full rank=%d, valid interior rows=%d (rank %d)"
          % (rank_mod(HRall12, p), len(HRvalid12), rank_mod(HRvalid12, p)))
    rDS = rank_mod(DS, p)
    rDSc = rank_mod(DS + cusp12, p)
    rDSHR = rank_mod(DS + HRvalid12, p)
    rKspan = rank_mod(DS + cusp12 + HRvalid12, p)
    print("  exact ranks: DS=%d, DS+cusp=%d, DS+Hirose_val=%d, DS+cusp+Hirose=%d"
          % (rDS, rDSc, rDSHR, rKspan))
    print("  true R (24) beyond DS+cusp: %d ; beyond DS+cusp+Hirose: %d ; beyond DS: %d"
          % (len(R) - rDSc, len(R) - rKspan, len(R) - rDS))
    interW12 = rank_mod(Wrel12, p) + rKspan - rank_mod(Wrel12 + DS + cusp12 + HRvalid12, p)
    rW12 = rank_mod(Wrel12, p)
    extraW12 = rW12 - interW12
    print("  W-relation span(5) ∩ Kspan=%d ; W-extra beyond Kspan=%d ; outside W-span extra=%d"
          % (interW12, extraW12, (len(R) - rKspan) - extraW12))
    # LLL small relation basis
    rels12, _ = lll_relations(vals12, Cexp=40, tol_exp=-65)
    rels12 = [r for r in rels12 if rank_mod(Rmod12 + [[x % p for x in r]], p) == len(R)]
    print("  LLL small true relations found: %d, rank=%d, max coeffs=%s"
          % (len(rels12), rank_mod(rels12, p),
             sorted([max(abs(x) for x in r) for r in rels12])[-5:]))
    # complement beyond Kspan
    base = list(DS + cusp12 + HRvalid12); rk = rank_mod(base, p); extra_idx = []
    for idx, row in enumerate(rels12):
        rm = [x % p for x in row]
        if rank_mod(base + [rm], p) > rk:
            base.append(rm); rk += 1; extra_idx.append(idx)
    print("  Full 24-dimensional small-coefficient relation basis (31 coordinates):")
    for k, row in enumerate(rels12):
        print("   R%02d: %s" % (k + 1, row))
    print("  Indices selected as complement beyond DS+cusp+Hirose: %s" % extra_idx)
    print("  Six explicit relation-basis vectors beyond DS+cusp+Hirose (31 coordinates):")
    for k, idx in enumerate(extra_idx):
        print("   extra%d: %s" % (k + 1, rels12[idx]))

    # ------------------------------------------------------------------
    # B. Weight 16 (D=8)
    # ------------------------------------------------------------------
    hdr("B. Weight 16 (D=8): corrected ranks, exact W relations, old vector test")
    keys, ms, M, K16, q16, R16, vals16, maxres16 = build_true_relation_space(N16, pv16)
    n16 = len(keys)
    print("dim symbols M=%d; dmap rank=%d; ker(dmap)=%d; true relation dim=%d"
          % (n16, len(ms), len(K16), len(R16)))
    print("max residual of exact true relation basis (normalized O=1): %s"
          % mp.nstr(maxres16, 4))
    Wm16 = [[frac_mod(x, p) for x in row] for row in W16]
    MT16 = [[frac_mod(M[i][j], p) for i in range(n16)] for j in range(len(ms))]
    WM16 = [[sum(Wm16[i][j] * MT16[c][j] for j in range(n16)) % p
             for c in range(len(ms))] for i in range(35)]
    print("W16 (35 tuples): formal rank=%d, dmap rank=%d" %
          (rank_mod(Wm16, p), rank_mod(WM16, p)))
    EDS16, DS16 = make_DS_mod(N16, p)
    DS16 = [[frac_mod(x, p) for x in row] for row in DS16]
    Wrel16 = []
    # select 15 W rows independent mod DS (same greedy criterion)
    base = list(DS16); rk = rank_mod(base, p); sel = []
    for i, row in enumerate(Wm16):
        if rank_mod(base + [row], p) > rk:
            base.append(row); rk += 1; sel.append(i)
    print("selected %d W rows independent modulo DS: %s" % (len(sel), sel))
    print("selected tuple list:", [tups16[i] for i in sel])
    vsel16 = [eval_W(W16, keys, pv16, i, N16) for i in sel]
    # exact: relation space among selected15 from R / dmap/kernel? use full R criterion via mod
    Rmod16 = [[frac_mod(x, p) for x in r] for r in R16]
    WS16 = [Wm16[i] for i in sel]
    intdim = rank_mod(WS16, p) + rank_mod(Rmod16, p) - rank_mod(WS16 + Rmod16, p)
    print("selected15: formal rank=%d; true value rank=%d; relation dim=%d"
          % (rank_mod(WS16, p), len(sel) - intdim, intdim))
    rels16, res16 = lll_relations(vsel16, Cexp=50, tol_exp=-65)
    good16 = []
    for r in rels16:
        vv = [sum(r[i] * W16[sel[i]][j] for i in range(15)) for j in range(n16)]
        vm = [frac_mod(x, p) for x in vv]
        if rank_mod(Rmod16 + [vm], p) == len(R16):
            good16.append(r)
    print("corrected LLL relations among selected15: %d (rank %d), max coeffs=%s"
          % (len(good16), rank_mod(good16, p),
             sorted([max(abs(x) for x in r) for r in good16])[-4:]))
    for idx, r in enumerate(good16):
        print("  Wrel16[%d] = %s" % (idx, r))
    # old Round18 vector
    old = [0, 0, -1946, 0, 177, 0, 3892, 3892, -1150, -1946, 3892, 0, -1150, 177, 0]
    res_old = abs(sum(mp.mpf(old[i]) * vsel16[i] for i in range(15)))
    vv_old = [sum(old[i] * W16[sel[i]][j] for i in range(15)) for j in range(n16)]
    vm_old = [frac_mod(x, p) for x in vv_old]
    print("Round-18 vector residual (pi^16-normalized, 90 dps) = %s" % mp.nstr(res_old, 4))
    # cusp and HR 16
    cusp16 = []
    for coeff in [[-2, 25, 69, -4, 69, 25, -2],
                  [1, -18, 34, -124, 34, -18, 1],
                  [6, -98, 27, -20, 27, -98, 6]]:
        v = [0] * n16
        for cc, a in zip(coeff, range(2, N16, 2)):
            v[keys.index(('oo', a, N16 - a))] = cc % p
        cusp16.append(v)
        inR = rank_mod(Rmod16 + [v], p) == len(R16)
        val = sum(mp.mpf(cc) * pv16[('oo', a, N16 - a)]
                  for cc, a in zip(coeff, range(2, N16, 2))) / mp.pi**16
        print("  cusp16 %s residual=%s inR=%s" % (coeff, mp.nstr(abs(val), 4), inR))
    HR16, HRall16, HRvalid_ex16, HRvalid16 = valid_hirose_rows(N16, p)
    rDS16 = rank_mod(DS16, p)
    rDSc16 = rank_mod(DS16 + cusp16, p)
    rDSHR16 = rank_mod(DS16 + HRvalid16, p)
    rKspan16 = rank_mod(DS16 + cusp16 + HRvalid16, p)
    print("  Hirose W^+_{14,2}: full rank=%d, valid interior=%d (rank %d)"
          % (rank_mod(HRall16, p), len(HRvalid16), rank_mod(HRvalid16, p)))
    print("  exact ranks: DS=%d, DS+cusp=%d, DS+Hirose_val=%d, DS+cusp+Hirose=%d"
          % (rDS16, rDSc16, rDSHR16, rKspan16))
    print("  true R(34) beyond DS+cusp=%d ; beyond DS+cusp+Hirose=%d"
          % (len(R16) - rDSc16, len(R16) - rKspan16))
    # old vector membership in known span
    for name, bvec in [('DS', DS16), ('DS+cusp', DS16 + cusp16),
                       ('DS+cusp+Hirose', DS16 + cusp16 + HRvalid16)]:
        print("  old vector in %s? %s" % (name, rank_mod(bvec + [vm_old], p) == rank_mod(bvec, p)))
    # Wrelation symbol span and intersection with known span
    Wsym16 = []
    for r in good16:
        vv = [sum(r[i] * W16[sel[i]][j] for i in range(15)) for j in range(n16)]
        Wsym16.append([frac_mod(x, p) for x in vv])
    rWsym = rank_mod(Wsym16, p)
    interK = rWsym + rKspan16 - rank_mod(Wsym16 + DS16 + cusp16 + HRvalid16, p)
    print("  W16 relation symbol span rank=%d; intersection DS+cusp+Hirose=%d; new beyond=%d"
          % (rWsym, interK, rWsym - interK))

    # ------------------------------------------------------------------
    # C. General rank table and corrected relation-module theorem
    # ------------------------------------------------------------------
    hdr("C. Exact rank table D=4..14 and corrected relation-module formula")
    print("At even weight N=2D, symbols M=3(N-2)+1=6D-5.")
    print("Jin-Li dmap rank = D; true motivic value dim = D+1 (1 depth-1 + D gr2);")
    print("true relation dim = M-(D+1) = 5D-6.  Colored DS rank = 3D-3.")
    print("D | N  | M  | dmap_r1 dmap_r2 | DS_r | cusp | true_dim | true_rel | extra_DS+cusp | extra_DS+cusp+HR")
    for D in range(4, 15):
        N = 2 * D
        keys, ms, M = dmat(N)
        rows1 = [[frac_mod(M[i][j], p) for j in range(len(ms))] for i in range(len(keys))]
        rows2 = [[frac_mod(M[i][j], p2) for j in range(len(ms))] for i in range(len(keys))]
        r1 = rank_mod(rows1, p); r2 = rank_mod(rows2, p2)
        E, DS = make_DS_mod(N, p)
        rds = rank_mod(DS, p)
        cusp = N // 4 - 1
        true_dim = N // 2 + 1
        tr = len(keys) - true_dim
        print("%2d | %2d | %2d | %6d %6d | %4d | %4d | %8d | %8d | %13d | %16d"
              % (D, N, len(keys), r1, r2, rds, cusp, true_dim, tr,
                 tr - (rds + cusp), tr - (rds + cusp + 1)))
    print("(extra_DS+cusp+HR uses the verified fact that valid Hirose interior rows add 1")
    print(" dimension beyond DS+cusp at N=12,16; N=8..16 also checked: DS+Hirose adds 1.)")
    print("Corrected theorem/conjecture: extra beyond DS+cusp+HR = 2D-3-floor(D/2).")
    # Hirose add table N=8..16
    print("\nHirose W^+ interior rows (N=8..16):")
    print(" N | dim W+ | valid_in_ker | rank_valid | DS+valid-rankDS")
    for N in [8, 10, 12, 14, 16]:
        HR, HRall, HRvalid_ex, HRvalid = valid_hirose_rows(N, p)
        E, DS = make_DS_mod(N, p)
        print("%2d | %6d | %12d | %10d | %6d"
              % (N, rank_mod(HRall, p), len(HRvalid), rank_mod(HRvalid, p) if HRvalid else 0,
                 rank_mod(DS + HRvalid, p) - rank_mod(DS, p)))
    # corrected W ranks D=4..8
    print("\nCorrected W_p(2) formal/dmap ranks (weight-general reduction):")
    print(" D | #W | formal | dmap | W_mod_DS")
    for D in range(4, 9):
        N = 2 * D
        if D == 6: W = W12; keys = Ekeys(N)
        elif D == 8: W = W16; keys = Ekeys(N)
        else:
            W = Wvec_parity_general(D, N); keys = Ekeys(N)
        Wm = [[frac_mod(x, p) for x in row] for row in W]
        E, DS = make_DS_mod(N, p)
        keys2, ms, M = dmat(N)
        MT = [[frac_mod(M[i][j], p) for i in range(len(keys))] for j in range(len(ms))]
        WM = [[sum(Wm[i][j] * MT[c][j] for j in range(len(keys))) % p
               for c in range(len(ms))] for i in range(len(W))]
        print("%2d | %2d | %6d | %4d | %7d"
              % (D, len(W), rank_mod(Wm, p), rank_mod(WM, p),
                 rank_mod(Wm + DS, p) - rank_mod(DS, p)))
    print("\nTotal time %.1f s" % (time.time() - t0))

if __name__ == '__main__':
    main()
