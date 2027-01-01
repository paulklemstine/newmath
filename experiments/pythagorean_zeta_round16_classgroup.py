#!/usr/bin/env python3
# Round 16: Pythagorean inverse theorem over coordinate rings with nontrivial
# class group: ideal/divisor decomposition, class-group character expansion,
# elliptic and genus-2 examples over F3/F5, reconstruction and discrepancy.
# Writes only under ~/newmath; /home/raver1975/lean is never touched.
import itertools, math, cmath
from collections import Counter
from fractions import Fraction
import sympy as sp

print("="*78)
print("ROUND 16: Pythagorean area zeta with nontrivial class group")
print("="*78)

# ---------------------------------------------------------------------------
# 0. Small finite fields GF(p^d)
# ---------------------------------------------------------------------------
class GF:
    def __init__(self, p, d, mod=None):
        self.p=p; self.d=d; self.q=p**d
        if d==1:
            self.mod=None
        else:
            self.mod=mod  # low->high coefficients, length d+1, monic
            assert len(self.mod)==d+1 and self.mod[-1]%p==1
        self.els=list(itertools.product(range(p), repeat=d))
        self.idx={e:i for i,e in enumerate(self.els)}
        self.zero=0; self.one=self.idx[(1,)+(0,)*(d-1)]
        self.add_t=[[0]*self.q for _ in range(self.q)]
        self.mul_t=[[0]*self.q for _ in range(self.q)]
        self.neg_t=[0]*self.q
        for i,a in enumerate(self.els):
            self.neg_t[i]=self.idx[tuple((-x)%p for x in a)]
            for j,b in enumerate(self.els):
                self.add_t[i][j]=self.idx[tuple((a[k]+b[k])%p for k in range(d))]
                self.mul_t[i][j]=self.idx[self._mul(a,b)]
        self.inv_t=[0]*self.q
        for i in range(1,self.q):
            for j in range(1,self.q):
                if self.mul_t[i][j]==self.one:
                    self.inv_t[i]=j; break
    def _mul(self,a,b):
        p=self.p; d=self.d
        if d==1: return ((a[0]*b[0])%p,)
        c=[0]*(2*d-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: c[i+j]=(c[i+j]+x*y)%p
        for k in range(len(c)-1,d-1,-1):
            coef=c[k]%p
            if coef:
                sh=k-d
                for j in range(d+1):
                    c[sh+j]=(c[sh+j]-coef*self.mod[j])%p
        return tuple(x%p for x in c[:d])
    def add(self,a,b): return self.add_t[a][b]
    def mul(self,a,b): return self.mul_t[a][b]
    def neg(self,a): return self.neg_t[a]
    def const(self,c): return self.idx[(c%self.p,)+(0,)*(self.d-1)]
    def poly_eval(self, coeffs, x):
        # coeffs low->high ints mod p
        p=self.p; r=self.zero
        for c in reversed(coeffs):
            r=self.add(self.mul(r,x),self.const(c))
        return r

GF3={1:GF(3,1),2:GF(3,2,[1,0,1]),3:GF(3,3,[1,0,2,1])}
GF5={1:GF(5,1),2:GF(5,2,[3,0,1])}
print("Fields built: GF(3^d) d=1,2,3; GF(5^d) d=1,2.")

# ---------------------------------------------------------------------------
# Polynomial arithmetic over Fp
# ---------------------------------------------------------------------------
def ptrim(a,p):
    a=[x%p for x in a]
    while len(a)>1 and a[-1]==0: a.pop()
    return tuple(a) if a else (0,)
def padd(a,b,p):
    n=max(len(a),len(b))
    return ptrim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)],p)
def psub(a,b,p):
    n=max(len(a),len(b))
    return ptrim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(n)],p)
def pmul(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: c[i+j]=(c[i+j]+x*y)%p
    return ptrim(c,p)
def pscale(c,a,p): return ptrim([(c*x)%p for x in a],p)
def ppow(a,e,p):
    r=(1,); b=a
    while e:
        if e&1: r=pmul(r,b,p)
        b=pmul(b,b,p); e//=2
    return r

# ---------------------------------------------------------------------------
# 1. Elliptic coordinate rings: Riemann-Roch enumeration and ideal-gcd pairs
# ---------------------------------------------------------------------------
def ell_basis(n, q):
    # L(n*inf) for y^2=x^3+a*x+b: x has pole 2, y has pole 3
    B=[]
    for i in range(n//2+1):
        B.append((tuple([0]*i+[1]), 2*i))
    for j in range(max(0,(n-3)//2)+1):
        if 2*j+3<=n:
            B.append(((0,)*j+(1,), 2*j+3))  # marker: poly in x part is 0, y coeff x^j
    return B

# represent ring element as (P,Q) meaning P(x)+Q(x)y
def ell_elements(q, a_curve, b_curve, n, p):
    if n==0:
        return [((c,),(0,)) for c in range(1,p)]
    Bn=ell_basis(n,q)
    # allocate tuples (P,Q)
    els=[]
    # coeffs: for x^i basis -> P, for x^j*y -> Q
    for coeffs in itertools.product(range(p), repeat=len(Bn)):
        P=(0,); Q=(0,)
        deg=0
        for c,(poly,pole) in zip(coeffs,Bn):
            if c==0: continue
            if pole==2*(len(poly)-1): # x^i, but x^0 pole0
                if len(poly)==1 and poly[0]==1 and pole==0:
                    P=padd(P,(c,),p)
                else:
                    P=padd(P,pscale(c,poly,p),p)
            else:
                Q=padd(Q,pscale(c,poly,p),p)
        # compute actual pole degree
        dP=2*(len(P)-1) if P!=(0,) else -1
        dQ=2*(len(Q)-1)+3 if Q!=(0,) else -1
        d=max(dP,dQ)
        if d==n:
            els.append((P,Q))
    return els

# Basis redo cleanly: return list (kind, poly) where kind='x' or 'y'
def ell_basis2(n):
    B=[]
    i=0
    while 2*i<=n:
        B.append(('x',tuple([0]*i+[1])))
        i+=1
    j=0
    while 2*j+3<=n:
        B.append(('y',tuple([0]*j+[1])))
        j+=1
    return B

def ell_elements(q, ac, bc, n, p):
    if n==0:
        return [((c,),(0,)) for c in range(1,p)]
    B=ell_basis2(n)
    els=[]
    for coeffs in itertools.product(range(p), repeat=len(B)):
        P=(0,); Q=(0,)
        for c,(kind,poly) in zip(coeffs,B):
            if c==0: continue
            if kind=='x': P=padd(P,pscale(c,poly,p),p)
            else: Q=padd(Q,pscale(c,poly,p),p)
        dP=2*(len(P)-1) if P!=(0,) else -1
        dQ=2*(len(Q)-1)+3 if Q!=(0,) else -1
        if max(dP,dQ)==n:
            els.append((P,Q))
    return els

def ell_eval(el,x,y,fld,p):
    P,Q=el
    # P(x)+Q(x)*y
    vx=fld.poly_eval(P,x)
    ux=fld.poly_eval(Q,x)
    return fld.add(vx,fld.mul(ux,y))

def ell_affine_points(fld,ac,bc):
    pts=[]
    p=fld.p
    for x in range(fld.q):
        x2=fld.mul(x,x); x3=fld.mul(x2,x)
        rhs=fld.add(fld.add(x3,fld.mul(fld.const(ac),x)),fld.const(bc))
        for y in range(fld.q):
            if fld.mul(y,y)==rhs:
                pts.append((x,y))
    return pts

def direct_ell_pairs(p,q,field_by_d,ac,bc,max_deg,max_H):
    # raw elements exact degree n; return all/prim normalized by (p-1)^2
    EL={n:ell_elements(q,ac,bc,n,p) for n in range(max_deg+1)}
    EL[0]=[((c,),(0,)) for c in range(1,p)] # unit scalars; degree0 raw q-1
    # points and masks over d<=max_deg-? use d up to max_b
    max_d=max(1,max_deg-1)
    pts_by_d={d:ell_affine_points(field_by_d[d],ac,bc) for d in range(1,max_d+1)}
    # masks for all elements deg<=max_deg over d<=max_deg-1
    masks={}
    for n in range(1,max_deg+1):
        for el in EL[n]:
            md=[]
            for d in range(1,max_d+1):
                fld=field_by_d[d]; mask=0
                for idx,(x,y) in enumerate(pts_by_d[d]):
                    if ell_eval(el,x,y,fld,p)==fld.zero:
                        mask |= 1<<idx
                md.append(mask)
            masks[el]=md
    all_cnt=Counter(); prim_cnt=Counter()
    for a in range(1,max_deg+1):
        if not EL[a]: continue
        for b in range(0,a):
            h=3*a+b
            if h>max_H: continue
            if b==0:
                cnt=len(EL[a])*len(EL[0])//((p-1)*(p-1))
                all_cnt[h]+=cnt; prim_cnt[h]+=cnt
                continue
            raw_all=len(EL[a])*len(EL[b])
            raw_prim=0
            for e1 in EL[a]:
                m1=masks[e1]
                for e2 in EL[b]:
                    m2=masks[e2]
                    ok=True
                    for d in range(1,b+1):
                        if m1[d-1] & m2[d-1]:
                            ok=False; break
                    if ok: raw_prim+=1
            den=(p-1)*(p-1)
            all_cnt[h]+=raw_all//den
            prim_cnt[h]+=raw_prim//den
    return {n:len(EL[n]) for n in range(max_deg+1)}, dict(all_cnt), dict(prim_cnt)

# ---------------------------------------------------------------------------
# 2. Analytic partial-zeta / primitive series for abelian class group
# ---------------------------------------------------------------------------
class AbGroup:
    def __init__(self, kind, n):
        self.kind=kind; self.n=n
        if kind=='cyclic':
            self.add_tab=[[(i+j)%n for j in range(n)] for i in range(n)]
            self.neg=[(-i)%n for i in range(n)]
        elif kind=='C2xC2':
            assert n==4
            self.add_tab=[[i^j for j in range(4)] for i in range(4)]
            self.neg=[0,1,2,3]
        self.id=0

def compute_from_A(A, G, H):
    # A[k][n] exact partial ideal counts; compute Q_k and deconvolve Q=zeta*P
    n=len(A); maxn=max(len(row) for row in A)-1
    Q=[[0]*(H+1) for _ in range(n)]
    for k in range(n):
        for u in range(1,H//3+2):
            if u>=len(A[k]): break
            Au=A[k][u]
            if not Au: continue
            for v in range(0,u):
                h=3*u+v
                if h>H: break
                if v<len(A[k]):
                    Av=A[k][v]
                    if Av: Q[k][h]+=Au*Av
    P=[[0]*(H+1) for _ in range(n)]
    for h in range(H+1):
        for k in range(n):
            val=Q[k][h]
            for d in range(1,h//4+1):
                for l in range(n):
                    if d<len(A[l]) and A[l][d]:
                        kml=G.add_tab[k][G.neg[l]]
                        val-=A[l][d]*P[kml][h-4*d]
            P[k][h]=val
    return Q,P

def characters_cyclic(n):
    return [[cmath.exp(2j*math.pi*r*k/n) for k in range(n)] for r in range(n)]
def characters_C2C2():
    # chars labelled (r,s) in C2xC2; table value (-1)^{r*i+s*j} for k bits (i,j)
    chars=[]
    for r in range(2):
        for s in range(2):
            row=[]
            for k in range(4):
                i=k&1; j=(k>>1)&1
                row.append(float(((-1)**((r*i+s*j)%2))))
            chars.append(row)
    return chars

def dft_twisted(P, chars):
    # hatP[chi][h]=sum_k chi(k) P_k[h]
    out=[]
    for chi in chars:
        arr=[]
        n=len(chi)
        for h in range(len(P[0])):
            s=0j
            for k in range(n): s+=chi[k]*P[k][h]
            arr.append(s)
        out.append(arr)
    return out

print("\n[1] ELLIPTIC CURVES: #E(F3) values are 1,4,7 (no #=3 or 5);")
print("    E/F5 can have #=2,3,4,5,6,... .  We use h>1 examples.")
# Quick count confirmation tables
def ell_count(p,ac,bc,fld):
    return 1+len(ell_affine_points(fld,ac,bc))
for p,flds,ac,bc,label in [
    (3,GF3,1,0,"E/F3: y^2=x^3+x"),
    (5,GF5,4,2,"E/F5: y^2=x^3+4x+2"),
    (5,GF5,3,2,"E/F5: y^2=x^3+3x+2")]:
    N=ell_count(p,ac,bc,flds[1])
    print(f"    {label}: #E(F_{p})={N}")

def ell_A_arrays(q,h,nmax):
    A=[[0]*(nmax+1) for _ in range(h)]
    A[0][0]=1
    if nmax>=1:
        A[0][1]=0
        for k in range(1,h): A[k][1]=1
    for n in range(2,nmax+1):
        val=q**(n-1)
        for k in range(h): A[k][n]=val
    return A

# Direct F3 h=4, C4: y^2=x^3+x
print("\n[2] E/F3: y^2=x^3+x, #E=4, class group C4 (direct ring enumeration)")
q=3; h=4
cnt_n,all_d,prim_d=direct_ell_pairs(q,q,GF3,1,0,4,14)
print("    raw element counts by pole degree n=0..4:", [cnt_n[n] for n in range(5)],
      "(expect 2*A_n(0))")
print("    direct all pairs  h:6,9,11,12,14 ->", [all_d.get(x,0) for x in [6,9,11,12,14]])
print("    direct prim pairs h:6,9,11,12,14 ->", [prim_d.get(x,0) for x in [6,9,11,12,14]])
A_el=ell_A_arrays(q,h,20)
G=AbGroup('cyclic',h)
Q_el,P_el=compute_from_A(A_el,G,24)
chars_el=characters_cyclic(h)
hatP_el=dft_twisted(P_el,chars_el); hatQ_el=dft_twisted(Q_el,chars_el)
print("    analytic all pairs   h:6,9,11,12,14 ->", [Q_el[0][x] for x in [6,9,11,12,14]])
print("    analytic P_0 (prim)  h:6,9,11,12,14 ->", [P_el[0][x] for x in [6,9,11,12,14]])
print("    hatP(1)=sum_k P_k = (all-ideal same-class pairs)/zeta_A(x^4) h:6,9,11,12,14 ->",
      [sum(P_el[k][x] for k in range(h)) for x in [6,9,11,12,14]])
print("    discrepancy hatP(1)-P_0 at h=6,9,11,12,14 ->",
      [sum(P_el[k][x] for k in range(h))-P_el[0][x] for x in [6,9,11,12,14]])
# check direct equals analytic for the overlapping heights
assert all(prim_d.get(x,0)==P_el[0][x] for x in [6,9,11,12,14])
assert all(all_d.get(x,0)==Q_el[0][x] for x in [6,9,11,12,14])
print("    direct primitive counts match analytic P_0 at all tested heights [OK]")
# check nontrivial character formula hatP = q x^6(1-x)/((1-x^4)(1-qx^3))
H=24
def series_mul(a,b,N):
    c=[0]*(N+1)
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b):
                if i+j>N: break
                c[i+j]+=ai*bj
    return c
def series_inv(a,N):
    b=[0]*(N+1); b[0]=1/a[0]
    for n in range(1,N+1):
        s=0
        for i in range(1,n+1):
            if i<len(a): s+=a[i]*b[n-i]
        b[n]=-s*b[0]
    return b
num=[0]*8; num[6]=q; num[7]=-q
den=[0]*9; den[0]=1; den[4]=-1; den[3]=-q; den[7]=q
invden=series_inv(den,H)
formula=series_mul(num,invden,H)
ok=True
for chi in range(h):
    for hh in range(H+1):
        if hatP_el[chi][hh] and abs(hatP_el[chi][hh]-formula[hh])>1e-8: ok=False
triv_ok=(abs(hatP_el[0][6]-Q_el[0][6])<1e-9)
print("    DFT: nontrivial hatP(chi)=q x^6(1-x)/((1-x^4)(1-qx^3)) for all chi!=1:",
      "OK" if all(abs(hatP_el[chi][hh]-formula[hh])<1e-8 for chi in range(1,h) for hh in range(H+1)) else "FAIL")
print("    first nonzero coeffs of universal nontriv hatP (x^6,x^10,x^13,x^14):",
      [formula[x] for x in [6,10,13,14]])

# Naive PID quotient for ACTUAL function pairs Q_0 / zeta_A(x^4)
H=24
# total zeta_A(x) coefficients up to H//4: a_n=sum_k A[k][n]
a_tot=[sum(A_el[k][n] for k in range(h)) for n in range(H//4+2)]
zeta4=[0]*(H+1)
for n in range(len(a_tot)):
    if 4*n<=H: zeta4[4*n]=a_tot[n]
inv_zeta4=series_inv(zeta4,H)
Q0=[Q_el[0][i] for i in range(H+1)]
naive_func=series_mul(Q0,inv_zeta4,H)
print("    actual function-pair Q_0 coeffs h:6,9,11,12,13,14 ->",[Q0[x] for x in [6,9,11,12,13,14]])
print("    naive Q_0/zeta_A(x^4) coeffs h:6,9,11,12,13,14 ->",[naive_func[x] for x in [6,9,11,12,13,14]])
print("    actual primitive P_0 coeffs h:6,9,11,12,13,14 ->",[P_el[0][x] for x in [6,9,11,12,13,14]])
print("    (negative coefficients at h=13 show Q_0/zeta_A(x^4) is not a count.)")

# Elliptic summary for F5 h=3 and h=5 using the same character formula
def elliptic_summary(p,q,h,H=20):
    A=ell_A_arrays(q,h,20)
    G=AbGroup('cyclic',h)
    Q,P=compute_from_A(A,G,H)
    chars=characters_cyclic(h)
    hatP=dft_twisted(P,chars)
    num=[0]*8; num[6]=q; num[7]=-q
    den=[0]*9; den[0]=1; den[4]=-1; den[3]=-q; den[7]=q
    C=series_mul(num,series_inv(den,H),H)
    ok=all(abs(hatP[chi][hh]-C[hh])<1e-8 for chi in range(1,h) for hh in range(H+1))
    return Q,P,hatP,C,ok

print("\n[3] Elliptic F5 examples: h=3 (C3) and h=5 (C5), analytic")
for h,label in [(3,"y^2=x^3+4x+2"),(5,"y^2=x^3+3x+2")]:
    Q,P,hatP,C,ok=elliptic_summary(5,5,h,20)
    print(f"    {label}: #E(F5)={h}; class group C_{h}")
    print("      P_0 coeffs h=6,9,11,12,13,14,16:",[P[0][x] for x in [6,9,11,12,13,14,16]])
    print("      nontriv hatP formula OK:",ok)
# h=4 over F5: C4 and C2xC2 give identical pair counts
Q,P,hatP,C,ok=elliptic_summary(5,5,4,20)
print("    E/F5 h=4 (both C4 and C2xC2): P_0 coeffs h=6,9,11,12,13,14,16:",
      [P[0][x] for x in [6,9,11,12,13,14,16]], "nontriv formula OK:",ok)

# Direct quick check for E/F5 h=3 degree<=2
cnt_n,all_d,prim_d=direct_ell_pairs(5,5,GF5,4,2,2,6)
print("    Direct E/F5 h=3: raw counts n=0,1,2:",[cnt_n[n] for n in [0,1,2]],
      "all/prim at h=6:",all_d.get(6,0),prim_d.get(6,0))

# ---------------------------------------------------------------------------
# 4. Genus-2 example over F3 with class group C2 x C2 and two distinct
#    nontrivial class-group L-polynomials
# ---------------------------------------------------------------------------
print("\n[4] Genus 2: C: y^2 = x^5 + x^4 + 2x^3 + 2x over F3")
print("    C(F3)={inf,(0,0),(1,0)}; P_C(T)=1-T-2T^2-3T^3+9T^4; h=P_C(1)=4.")
print("    Both affine rational points are Weierstrass => Cl(A)=C2 x C2.")
q=3; h2=4
A_g2=[[0]*30 for _ in range(4)]
# classes: 0, 1=P0-inf, 2=P1-inf, 3=sum
base={0:{0:1,1:0,2:3,3:0},1:{0:0,1:1,2:0,3:3},
      2:{0:0,1:1,2:0,3:3},3:{0:0,1:0,2:1,3:3}}
for k in range(4):
    for n in range(30):
        if n<=3: A_g2[k][n]=base[k][n]
        else: A_g2[k][n]=q**(n-2)
# verify total zeta coefficients from P_C
Pc=[1,-1,-2,-3,9]
def zeta_series_from_P(Pcoef,q,N):
    # P(x)/(1-qx)
    out=[]
    for n in range(N+1):
        v=Pcoef[n] if n<len(Pcoef) else 0
        if n>=1: v+=q*out[n-1]
        out.append(v)
    return out
zser=zeta_series_from_P(Pc,q,20)
print("    total ideal counts from P/(1-3x), n=0..8:",zser[:9])
print("    sums sum_k A_n(k),       n=0..8:",[sum(A_g2[k][n] for k in range(4)) for n in range(9)])
assert all(sum(A_g2[k][n] for k in range(4))==zser[n] for n in range(20))
G2=AbGroup('C2xC2',4)
Q2,P2=compute_from_A(A_g2,G2,40)
chars2=characters_C2C2()
hatP2=dft_twisted(P2,chars2); hatQ2=dft_twisted(Q2,chars2)
LA=[]
for chi,ch in enumerate(chars2):
    b=[sum(ch[k]*A_g2[k][n] for k in range(4)) for n in range(4)]
    LA.append(b)  # b_n for n=0..3; degree <=3
print("    characters chi=(r,s), L_A(x,chi) coefficients b0..b3:")
for chi,ch in enumerate(chars2):
    print("     chi",chi,"vals",ch,"L coeffs",LA[chi])
# verify hatQ(chi)[h] = sum_n LA_chi[n]*hatP(chi)[h-4n]
# (trivial chi uses the rational zeta_A, checked after zser is built below)
ok2=True
for chi in range(1,4):
    for hh in range(41):
        s=0j
        for n in range(4):
            if hh-4*n>=0: s+=LA[chi][n]*hatP2[chi][hh-4*n]
        if abs(s-hatQ2[chi][hh])>1e-7: ok2=False
print("    verification hatQ(chi)=L_A(x^4,chi)*hatP(chi) for chi!=1 through x^40:",ok2)
print("    P_0 coefficients h=0..20:",P2[0][:21])
print("    nonzero P_0 coeffs h<=24:",{i:P2[0][i] for i in range(25) if P2[0][i]})
print("    P_k coeff at h=6,10,11,12,14,15,18,19,20 for k=0,1,2,3:")
for hh in [6,10,11,12,14,15,18,19,20]:
    print("      h",hh,":",[P2[k][hh] for k in range(4)])
# naive quotients
a_tot_g2=zser[:12]
zeta4_g2=[0]*41
for n in range(len(a_tot_g2)):
    if 4*n<=40: zeta4_g2[4*n]=a_tot_g2[n]
invz4g2=series_inv(zeta4_g2,40)
Q0g2=[Q2[0][i] for i in range(41)]
naive_g2=series_mul(Q0g2,invz4g2,40)
print("    actual function all-pair Q_0 coeffs h=6,10,11,12,14,18,19:",[Q0g2[x] for x in [6,10,11,12,14,18,19]])
print("    naive Q_0/zeta_A(x^4) coeffs  h=6,10,11,12,14,18,19:",[naive_g2[x] for x in [6,10,11,12,14,18,19]])
print("    actual primitive P_0 coeffs    h=6,10,11,12,14,18,19:",[P2[0][x] for x in [6,10,11,12,14,18,19]])

# Direct enumeration of genus-2 coordinate ring through height 14
print("\n[5] Direct genus-2 ring enumeration y^2=f5(x), f=x^5+x^4+2x^3+2x")
p=3; fpoly=(0,2,0,2,1,1)
def g2_basis(n):
    B=[]; i=0
    while 2*i<=n:
        B.append(('x',tuple([0]*i+[1]))); i+=1
    j=0
    while 2*j+5<=n:
        B.append(('y',tuple([0]*j+[1]))); j+=1
    return B
def g2_elements(n):
    if n==0: return [((c,),(0,)) for c in range(1,p)]
    B=g2_basis(n); els=[]
    for coeffs in itertools.product(range(p), repeat=len(B)):
        P=(0,); Q=(0,)
        for c,(kind,poly) in zip(coeffs,B):
            if c:
                if kind=='x': P=padd(P,pscale(c,poly,p),p)
                else: Q=padd(Q,pscale(c,poly,p),p)
        dP=2*(len(P)-1) if P!=(0,) else -1
        dQ=2*(len(Q)-1)+5 if Q!=(0,) else -1
        if max(dP,dQ)==n: els.append((P,Q))
    return els
ELg={n:g2_elements(n) for n in range(5)}
def g2_eval(el,x,y,fld):
    P,Q=el
    return fld.add(fld.poly_eval(P,x),fld.mul(fld.poly_eval(Q,x),y))
def g2_points(fld):
    pts=[]
    for x in range(fld.q):
        rhs=fld.poly_eval(fpoly,x)
        for y in range(fld.q):
            if fld.mul(y,y)==rhs: pts.append((x,y))
    return pts
pts_g2={1:g2_points(GF3[1]),2:g2_points(GF3[2])}
masks_g2={}
for n in range(1,5):
    for el in ELg[n]:
        md=[]
        for d in [1,2]:
            fld=GF3[d]; mask=0
            for idx,(x,y) in enumerate(pts_g2[d]):
                if g2_eval(el,x,y,fld)==fld.zero: mask|=1<<idx
            md.append(mask)
        masks_g2[el]=md
all_d2=Counter(); prim_d2=Counter()
for a in range(1,5):
    if not ELg[a]: continue
    for b in range(0,a):
        hh=3*a+b
        if hh>14: continue
        if b==0:
            cnt=len(ELg[a])*len(ELg[0])//4
            all_d2[hh]+=cnt; prim_d2[hh]+=cnt
            continue
        raw_all=len(ELg[a])*len(ELg[b]); raw_prim=0
        for e1 in ELg[a]:
            m1=masks_g2[e1]
            for e2 in ELg[b]:
                m2=masks_g2[e2]
                if (m1[0]&m2[0])==0 and (m1[1]&m2[1])==0:
                    raw_prim+=1
        all_d2[hh]+=raw_all//4; prim_d2[hh]+=raw_prim//4
print("    raw element counts n=0..4:",[len(ELg[n]) for n in range(5)],
      " (expect 2*A_n(0):",[2*[1,0,3,0,9][n] for n in range(5)],")")
print("    direct all pairs h<=14 :",dict(sorted(all_d2.items())))
print("    direct prim pairs h<=14:",dict(sorted(prim_d2.items())))
print("    analytic Q_0 h<=14      :",{i:Q2[0][i] for i in range(15) if Q2[0][i]})
print("    analytic P_0 h<=14      :",{i:P2[0][i] for i in range(15) if P2[0][i]})
assert all(all_d2.get(i,0)==Q2[0][i] for i in range(15))
assert all(prim_d2.get(i,0)==P2[0][i] for i in range(15))
print("    direct genus-2 counts match analytic Q_0 and P_0 [OK]")

# full verification for all characters (trivial uses full rational zeta_A)
ok2all=True
for chi,ch in enumerate(chars2):
    for hh in range(41):
        s=0j
        if chi==0:
            for n in range(11):
                if hh-4*n>=0: s+=zser[n]*hatP2[chi][hh-4*n]
        else:
            for n in range(4):
                if hh-4*n>=0: s+=LA[chi][n]*hatP2[chi][hh-4*n]
        if abs(s-hatQ2[chi][hh])>1e-7: ok2all=False
print("    verification hatQ(chi)=L_A(x^4,chi)*hatP(chi) ALL chi through x^40:",ok2all)

# Recover L_A(x,chi) back from ratio hatQ(chi)/hatP(chi) (nontrivial)
print("\n[6] Twisted inverse: recover L_A(x,chi) from hatQ(chi)/hatP(chi)")
for chi in range(1,4):
    lead=next(i for i in range(41) if abs(hatP2[chi][i])>1e-9)
    # ratio hatQ/hatP at degrees lead,lead+4,... gives b0..b3
    rec=[]
    for k in range(4):
        idx=lead+4*k
        val=hatQ2[chi][idx]
        for n in range(k):
            val-=rec[n]*hatP2[chi][lead+4*(k-n)]
        rec.append(round((val/hatP2[chi][lead]).real))
    print(f"    chi={chi}: leading order {lead}; recovered L coeffs {rec}; expected {[int(x) for x in LA[chi]]}")

# The pole denominator of P_0 from exact rational algebra
print("\n[7] P_0 rational pole structure (sympy, exact integer characters)")
xs=sp.symbols('x')
q=3
base_ex=[[1,0,3,0],[0,1,0,3],[0,1,0,3],[0,0,1,3]]
chars_ex=[[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
def Qhat_exact(chi):
    expr=0
    for u in range(1,4):
        for v in range(u):
            c=sum(chi[k]*base_ex[k][u]*base_ex[k][v] for k in range(4))
            if c: expr+=sp.Integer(c)*xs**(3*u+v)
    bv=[sum(chi[k]*base_ex[k][v] for k in range(4)) for v in range(4)]
    for v in range(4):
        if bv[v]: expr+=sp.Integer(bv[v])*q**2*xs**(12+v)/(1-q*xs**3)
    if all(c==1 for c in chi):
        # v>=4 tail: 972 x^19 / ((1-3x^3)(1-9x^4))
        expr+=sp.Integer(4)*3**5*xs**19/((1-q*xs**3)*(1-9*xs**4))
    return sp.cancel(expr)
Pc_poly=1-xs-2*xs**2-3*xs**3+9*xs**4
zeta4=Pc_poly.subs(xs,xs**4)/(1-q*xs**4)
Lp_exact={1:1+2*xs**2-3*xs**3,2:1+2*xs**2-3*xs**3,3:1-2*xs+4*xs**2-3*xs**3}
P0_expr=0
for chi in range(4):
    Qh=Qhat_exact(chars_ex[chi])
    if chi==0:
        Ph=sp.cancel(Qh/zeta4)
    else:
        L4=sp.expand(Lp_exact[chi].subs(xs,xs**4))
        Ph=sp.cancel(Qh/L4)
    P0_expr+=Ph
P0_expr=sp.cancel(P0_expr/4)
num,den=sp.fraction(P0_expr)
print("    numerator degree:",sp.degree(num,xs)," denominator degree:",sp.degree(den,xs))
print("    irreducible factors of denominator:")
for f,e in sp.factor_list(den,xs)[1]:
    print("      (",sp.factor(f),")^",e)
print("    P_0 series h=6,10,11,12,14,18,19:",
      [int(sp.series(P0_expr,xs,0,20).coeff(xs,hh)) for hh in [6,10,11,12,14,18,19]])
# Frobenius eigenvalues of the nontrivial class-group L-functions
print("\n[8] Frobenius eigenvalues of nontrivial class-group L-functions")
for label,pol in [("chi=chi1,chi2 (mult 2): L_C(x)=1+x+3x^2",1+xs+3*xs**2),
                  ("chi=chi3       (mult 1): L_C(x)=1-x+3x^2",1-xs+3*xs**2)]:
    betas=sp.nroots(sp.Poly(pol,xs).as_expr().subs(xs,1/xs)*xs**2)
    # roots beta of beta^2 + beta + 3 or beta^2 - beta + 3
    betas=sp.nroots(xs**2 + (1 if "1+x" in label else -1)*xs + 3)
    print("   ",label," eigenvalues beta:",[sp.N(b,8) for b in betas])
print("    P_C roots (inverse eigenvalues):",[sp.N(r,8) for r in sp.nroots(Pc_poly)])
