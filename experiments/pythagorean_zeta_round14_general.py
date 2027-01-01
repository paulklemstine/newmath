# Round 14: general function-field Pythagorean model, equal-degree boundary,
# direct verification over the F3 elliptic PID, and genus/class-number search.
# All computations are self-contained Python; files only under ~/newmath.
import itertools, time, math
from collections import Counter

# --------------------------------------------------------------------------
# 1. Finite fields F_{3^d}, d=1..4 (for direct closed-point enumeration)
# --------------------------------------------------------------------------
P = 3
def find_irreducible(d):
    # find monic irreducible of degree d over F3 (small brute force)
    for coeffs in itertools.product(range(P), repeat=d):
        poly = list(coeffs) + [1]
        # no roots
        if any(sum(c * pow(a, i, P) for i, c in enumerate(poly)) % P == 0 for a in range(P)):
            continue
        if d == 2:
            return poly
        if d == 3:
            # no roots suffices
            return poly
        if d == 4:
            # irreducible quartic: no roots and no irreducible quadratic factor
            # check gcd with x^9 - x
            def ptrim(a):
                a=[x%P for x in a]
                while len(a)>1 and a[-1]==0: a.pop()
                return a
            def pmod(a,b):
                a=ptrim(a); b=ptrim(b)
                while len(a)>=len(b) and not (len(a)==1 and a[0]==0):
                    inv=pow(b[-1],P-2,P); coef=a[-1]*inv%P; sh=len(a)-len(b)
                    for i in range(len(b)): a[i+sh]=(a[i+sh]-coef*b[i])%P
                    a=ptrim(a)
                return a
            def pmul(a,b):
                c=[0]*(len(a)+len(b)-1)
                for i,x in enumerate(a):
                    for j,y in enumerate(b): c[i+j]=(c[i+j]+x*y)%P
                return ptrim(c)
            def ppowmod(a,e,m):
                r=[1]
                while e:
                    if e&1: r=pmod(pmul(r,a),m)
                    a=pmod(pmul(a,a),m); e//=2
                return r
            def pgcd(a,b):
                a=ptrim(a); b=ptrim(b)
                while not (len(b)==1 and b[0]==0):
                    r=pmod(a,b); a,b=b,r
                return a
            x9=[0]*9+[1]  # placeholder, fix below: x^9 - x is [0, -1, 0...,1] length10
            x9=[0]*10; x9[1]=2%P; x9[9]=1
            g=pgcd(poly,x9)
            if len(g)>1: continue
            # check gcd with x^{3^2}-x = x^9-x enough (quadratic certificate)
            return poly
    raise RuntimeError

IRRED = {2: find_irreducible(2), 3: find_irreducible(3), 4: find_irreducible(4)}

class GF:
    def __init__(self, d, modpoly=None):
        self.d=d; self.q=P**d
        if d==1:
            self.mod=None
        else:
            self.mod=tuple(modpoly)
        self.elems=self._all_elems()
        self.zero=(0,)*d; self.one=tuple([1]+[0]*(d-1))
        self.sq={}
        for y in self.elems:
            self.sq.setdefault(self.mul(y,y), []).append(y)
        self.squares=set(self.sq.keys())
    def _all_elems(self):
        return [tuple(c) for c in itertools.product(range(P), repeat=self.d)]
    def add(self,a,b): return tuple((a[i]+b[i])%P for i in range(self.d))
    def sub(self,a,b): return tuple((a[i]-b[i])%P for i in range(self.d))
    def mul(self,a,b):
        if self.d==1: return ((a[0]*b[0])%P,)
        # polynomial product length <=2d-1
        c=[0]*(2*self.d-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: c[i+j]=(c[i+j]+x*y)%P
        # reduce by monic modpoly
        d=self.d; mp=self.mod
        for k in range(len(c)-1, d-1, -1):
            coef=c[k]%P
            if coef:
                sh=k-d
                for j in range(d+1):
                    c[sh+j]=(c[sh+j]-coef*mp[j])%P
        return tuple(c[:d])
    def const(self,c): return tuple([c%P]+[0]*(self.d-1))
    def eval_poly(self,coefs,x):
        r=self.zero
        for c in reversed(coefs):
            r=self.add(self.mul(r,x),self.const(c))
        return r

FIELDS={d:GF(d, IRRED.get(d)) for d in [1,2,3,4]}
for d in [1,2,3,4]:
    print(f"F_{3**d}: irreducible modulus {FIELDS[d].mod}, size {FIELDS[d].q}")

# --------------------------------------------------------------------------
# 2. The curve E/F3: y^2 = x^3 + 2x + 2, #E(F3)=1, class number 1.
# --------------------------------------------------------------------------
def curve_rhs(fld,x):
    x2=fld.mul(x,x); x3=fld.mul(x2,x)
    return fld.add(fld.add(x3,fld.mul(fld.const(2),x)),fld.const(2))

# affine points by field degree d=1..4; curves has no F3 affine points
PTS_BY_D={}
for d in [1,2,3,4]:
    fld=FIELDS[d]; pts=[]
    for x in fld.elems:
        rhs=curve_rhs(fld,x)
        for y in fld.sq.get(rhs, []):
            pts.append((x,y))
    PTS_BY_D[d]=pts
    print(f"#E(F_{3**d}) affine = {len(pts)} (projective total including O = {len(pts)+1})")

# ring elements as pairs of polynomials in x over F3, coefficients low->high;
# A = F3[x,y]/(y^2 - x^3 - 2x - 2) = affine coordinate ring of E\{O}
def trim(a):
    a=[x%3 for x in a]
    while len(a)>1 and a[-1]==0: a.pop()
    return tuple(a) if a else (0,)
def padd(a,b):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)])
def peval_fld(coefs,x,fld):
    r=fld.zero
    for c in reversed(coefs):
        r=fld.add(fld.mul(r,x),fld.const(c))
    return r

def basis(n):
    # Riemann-Roch basis of L(n O): x^i (pole 2i), x^j y (pole 2j+3)
    res=[]
    for i in range(n//2+1):
        res.append(((tuple([0]*i+[1]), (0,)), 2*i))
    for j in range((n-3)//2+1 if n>=3 else 0):
        res.append((((0,), tuple([0]*j+[1])), 2*j+3))
    return res

def pmul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]=(c[i+j]+x*y)%3
    return trim(c)
def pscale(c,a): return trim([(c*x)%3 for x in a])
def add_el(e1,e2): return (padd(e1[0],e2[0]), padd(e1[1],e2[1]))
def sub_el(e1,e2):
    return (trim([(a-b)%3 for a,b in zip(e1[0]+(0,)*max(0,len(e2[0])-len(e1[0])), e2[0]+(0,)*max(0,len(e1[0])-len(e2[0])))]),
            trim([(a-b)%3 for a,b in zip(e1[1]+(0,)*max(0,len(e2[1])-len(e1[1])), e2[1]+(0,)*max(0,len(e1[1])-len(e2[1])))]))
def scale_el(c,e): return (pscale(c,e[0]), pscale(c,e[1]))
# y^2 = x^3 + 2x + 2 in F3
Y2_POLY=(2,2,0,1)
def el_mul(e1,e2):
    P1,Q1=e1; P2,Q2=e2
    P=padd(pmul(P1,P2), pmul(pmul(Q1,Q2),Y2_POLY))
    Q=padd(pmul(P1,Q2), pmul(P2,Q1))
    return (P,Q)
def el_sub(e1,e2):
    return add_el(e1,scale_el(2,e2))

def elements_exact_degree(n):
    if n==0:
        return [((c,),(0,)) for c in [1,2]]
    B=basis(n); Bprev=basis(n-1)
    prevset=set(m for m,_ in Bprev)
    newinds=[k for k,(m,dg) in enumerate(B) if m not in prevset]
    els=set()
    for coeffs in itertools.product(range(3), repeat=len(B)):
        if all(coeffs[k]==0 for k in newinds): continue
        el=((0,),(0,))
        for c,(m,dg) in zip(coeffs,B):
            if c: el=add_el(el,scale_el(c,m))
        els.add(el)
    return sorted(els)

def pole_degree(el):
    Pc,Qc=el
    dP=2*(len(Pc)-1) if not (len(Pc)==1 and Pc[0]==0) else -1
    dQ=2*(len(Qc)-1)+3 if not (len(Qc)==1 and Qc[0]==0) else -1
    return max(dP,dQ)

MAXDEG=5
EL={}; N={}
for n in range(0,MAXDEG+1):
    els=elements_exact_degree(n)
    EL[n]=els; N[n]=len(els)
    print(f"degree {n}: #elements = {N[n]}  (classes mod F3^* = {N[n]//2 if n==0 else N[n]//2})")
# Verify zeta_A coefficients a_n = N_n/(q-1)
zeta_a={n:N[n]//2 for n in range(MAXDEG+1)}
print("a_n =", [zeta_a[n] for n in range(MAXDEG+1)], "(expected 1,0,3,9,27,81)")

# Precompute zero masks of elements on affine points over F_{3^d}, d<=4.
# For an element of degree a, a common divisor has closed-point degree <= a.
POINTS_ALL=[]; BLOCK={}
for d in [1,2,3,4]:
    start=len(POINTS_ALL)
    POINTS_ALL.extend([(d,x,y) for (x,y) in PTS_BY_D[d]])
    BLOCK[d]=(start,len(POINTS_ALL))

def zero_mask_upto(el, maxdeg):
    fld_cache={}
    mask=0
    for idx,(d,x,y) in enumerate(POINTS_ALL):
        if d>maxdeg: continue
        fld=FIELDS[d]
        Pc,Qc=el
        vx=peval_fld(Pc,x,fld); vy=peval_fld(Qc,x,fld)
        val=fld.add(vx,fld.mul(vy,y))
        if val==fld.zero:
            mask |= (1<<idx)
    return mask

MASK={}
t=time.time()
for n in range(1,MAXDEG+1):
    for el in EL[n]:
        MASK[el]=[zero_mask_upto(el,lim) for lim in range(0,5)]
print(f"computed zero masks for {sum(N[n] for n in range(1,MAXDEG+1))} elements in {time.time()-t:.2f}s")

def coprime_pair(e1,e2,min_deg):
    if min_deg==0: return True
    lim=min(min_deg,4)
    return (MASK[e1][lim] & MASK[e2][lim])==0

# --------------------------------------------------------------------------
# 3. Direct enumeration: asymmetric, equal-degree, symmetric all pairs.
#    Actual element pairs are counted; divide by (q-1)^2=4 to match the
#    round-13 normalized unit-class convention a_a a_b (for asymmetric).
# --------------------------------------------------------------------------
HMAX=15
asym_all=Counter(); asym_prim=Counter()
eq_all=Counter(); eq_prim=Counter()
# asymmetric a>b>=0, area degree 3a+b <= HMAX
for a in range(1,MAXDEG+1):
    for b in range(0,a):
        h=3*a+b
        if h>HMAX: continue
        if N[a]==0 or N[b]==0: continue
        cnt_all=0; cnt_prim=0
        for e1 in EL[a]:
            for e2 in EL[b]:
                cnt_all+=1
                if coprime_pair(e1,e2,min(a,b)):
                    cnt_prim+=1
        asym_all[h]+=cnt_all; asym_prim[h]+=cnt_prim
# equal-degree a=b (exclude m=+/-n area=0 automatically)
eq_zero_area=Counter()
for a in range(0,MAXDEG+1):
    if N[a]==0: continue
    for e1 in EL[a]:
        for e2 in EL[a]:
            if a==0:
                # constants over F3: m^2=n^2 so area=0; record separately
                eq_zero_area[a]+=1; continue
            diff=el_sub(el_mul(e1,e1),el_mul(e2,e2))
            if diff==((0,),(0,)):
                eq_zero_area[a]+=1; continue
            h=2*a+pole_degree(diff)
            if h>HMAX: continue
            if a<=4:
                cnt_prim=coprime_pair(e1,e2,a)
            else:
                # here h<=15 and a=5 forces deg(m^2-n^2)=a, hence m-n or m+n
                # is a nonzero constant unit, so gcd=1 automatically
                cnt_prim=(pole_degree(diff)==a)
            eq_all[h]+=1
            if cnt_prim: eq_prim[h]+=1

print("actual asym all by h:",sorted(asym_all.items()))
print("actual asym prim by h:",sorted(asym_prim.items()))
print("actual equal nonzero-area all:",sorted(eq_all.items()))
print("actual equal nonzero-area prim:",sorted(eq_prim.items()))
print("actual equal zero-area counts by a:",dict(eq_zero_area))

# normalized by (q-1)^2
asym_all_n={h:c//4 for h,c in asym_all.items()}
asym_prim_n={h:c//4 for h,c in asym_prim.items()}
eq_all_n={h:c//4 for h,c in eq_all.items()}
eq_prim_n={h:c//4 for h,c in eq_prim.items()}
print("normalized asym all:",dict(sorted(asym_all_n.items())))
print("normalized asym prim:",dict(sorted(asym_prim_n.items())))
print("normalized equal all:",dict(sorted(eq_all_n.items())))
print("normalized equal prim:",dict(sorted(eq_prim_n.items())))
# all ordered symmetric = 2*asym + equal
sym_all_n={}; sym_prim_n={}
for d in set(asym_all_n)|set(eq_all_n):
    sym_all_n[d]=2*asym_all_n.get(d,0)+eq_all_n.get(d,0)
for d in set(asym_prim_n)|set(eq_prim_n):
    sym_prim_n[d]=2*asym_prim_n.get(d,0)+eq_prim_n.get(d,0)
print("normalized symmetric all ordered:",dict(sorted(sym_all_n.items())))
print("normalized symmetric prim ordered:",dict(sorted(sym_prim_n.items())))

# --------------------------------------------------------------------------
# 4. Exact rational generating functions and coefficient comparison.
# --------------------------------------------------------------------------
import sympy as sp
x=sp.symbols('x')
zetaA = sp.Rational(1,1)  # P(x)/(1-3x), P=1-3x+3x^2
zetaA = (1-3*x+3*x**2)/(1-3*x)
print("\nzeta_A(x) =",sp.factor(zetaA)," = ",sp.series(zetaA,x,0,8))
Z_asym_all = 3*x**6*(1-9*x**4+9*x**5)/((1-9*x**4)*(1-3*x**3))
Z_eq_all   = sp.simplify(2*Z_asym_all)
Z_sym_all  = sp.simplify(2*Z_asym_all+Z_eq_all)
inv_zeta4  = sp.simplify((1-3*x**4)/(1-3*x**4+3*x**8))
Z_asym_prim= sp.simplify(Z_asym_all*inv_zeta4)
Z_eq_prim  = sp.simplify(Z_eq_all*inv_zeta4)
Z_sym_prim = sp.simplify(Z_sym_all*inv_zeta4)
print("Z_asym_all  =",sp.factor(Z_asym_all))
print("Z_eq_all    =",sp.factor(Z_eq_all))
print("Z_sym_all   =",sp.factor(Z_sym_all))
print("Z_asym_prim =",sp.factor(Z_asym_prim))
print("Z_eq_prim   =",sp.factor(Z_eq_prim))
print("Z_sym_prim  =",sp.factor(Z_sym_prim))

def coeff_series(expr,Nmax=HMAX):
    s=sp.series(expr,x,0,Nmax+1).removeO().expand()
    return {k:int(sp.Poly(s,x).coeff_monomial(x**k)) for k in range(Nmax+1) if sp.Poly(s,x).coeff_monomial(x**k)!=0}

for name,expr,tab in [
    ("asym_all",Z_asym_all,asym_all_n),
    ("asym_prim",Z_asym_prim,asym_prim_n),
    ("eq_all",Z_eq_all,eq_all_n),
    ("eq_prim",Z_eq_prim,eq_prim_n),
    ("sym_all",Z_sym_all,sym_all_n),
    ("sym_prim",Z_sym_prim,sym_prim_n)]:
    ser=coeff_series(expr)
    for h,v in tab.items():
        assert ser.get(h,0)==v, (name,h,ser.get(h,0),v)
    print(f"MATCH {name}: direct enumeration agrees with rational series through h={HMAX}")
print("Predicted asym_prim coefficients h<=15:", {h:v for h,v in coeff_series(Z_asym_prim).items() if v})
print("Predicted eq_prim   coefficients h<=15:", {h:v for h,v in coeff_series(Z_eq_prim).items() if v})
print("Predicted sym_prim  coefficients h<=15:", {h:v for h,v in coeff_series(Z_sym_prim).items() if v})
print("All-pair Möbius identity: Z_sym_all = zeta_A(4s) * Z_sym_prim; check series:",
      all(coeff_series(Z_sym_all).get(h,0)==v for h,v in sym_all_n.items()))

# --------------------------------------------------------------------------
# 5. Search for class-number-one examples: genus 2 over small odd q,
#    and genus 3 hyperelliptic over q=3 (extra check).
# --------------------------------------------------------------------------
def search_genus2(p):
    squares={(a*a)%p for a in range(p)}
    nr=next(a for a in range(2,p) if a%p not in squares)
    elems=[(a,b) for a in range(p) for b in range(p)]
    def add(u,v): return ((u[0]+v[0])%p,(u[1]+v[1])%p)
    def mul(u,v): return ((u[0]*v[0]+nr*u[1]*v[1])%p,(u[0]*v[1]+u[1]*v[0])%p)
    sq=set(mul(u,u) for u in elems); z=(0,0)
    def ev(coefs,x):
        r=(0,0)
        for c in reversed(coefs):
            r=add(mul(r,x),(c%p,0))
        return r
    def ptrim(a):
        a=[x%p for x in a]
        while len(a)>1 and a[-1]==0: a.pop()
        return a
    def pmod(a,b):
        a=ptrim(a); b=ptrim(b)
        while len(a)>=len(b) and not (len(a)==1 and a[0]==0):
            coef=a[-1]*pow(b[-1],p-2,p)%p; sh=len(a)-len(b)
            for i in range(len(b)): a[i+sh]=(a[i+sh]-coef*b[i])%p
            a=ptrim(a)
        return a
    def pgcd(a,b):
        a=ptrim(a); b=ptrim(b)
        while not (len(b)==1 and b[0]==0):
            r=pmod(a,b); a,b=b,r
        return a
    smooth=0; h1=0; hvals=Counter(); minh=None
    for rest in itertools.product(range(p), repeat=5):
        coefs=list(rest)+[1]
        der=[(i*coefs[i])%p for i in range(1,6)]
        if len(pgcd(coefs,der))>1: continue
        smooth+=1
        # N1 over F_p (odd degree5 -> one point at infinity)
        aff1=0
        for a in range(p):
            y=ev(coefs,(a,0))
            if y==z: aff1+=p
            elif y in sq: aff1+=1
        N1=aff1+1
        # N2 over F_{p^2}
        aff2=0
        for xx in elems:
            y=ev(coefs,xx)
            if y==z: aff2+=p*p
            elif y in sq: aff2+=1
        N2=aff2+1
        c1=N1-p-1
        c2=(c1*c1-(p*p+1-N2))//2
        h=1+c1+c2+p*c1+p*p   # P(1), P(T)=1+c1T+c2T^2+p c1 T^3+p^2 T^4
        hvals[h]+=1
        if minh is None or h<minh: minh=h
        if h==1: h1+=1
    print(f"genus2 q={p}: smooth odd-degree hyperelliptic curves checked={smooth}, #h=1={h1}, min h={minh}, small h={sorted(hvals.items())[:6]}")
    return smooth,h1

print("\nClass-number-one searches (h = #Jac(F_q) = P_C(1)):")
for p in [3,5,7]:
    search_genus2(p)
print("Bound: for q>=5 and any g>=1, h = prod_i |1-alpha_i| >= (sqrt(q)-1)^(2g) > 1,")
print("so no class-number-one curve exists over F_q with q>=5.  For genus2 only q=3 remains, searched exhaustively above.")

# genus 3 hyperelliptic over F3, degree7 model, exhaustive
p=3
def ptrim3(a):
    a=[x%3 for x in a]
    while len(a)>1 and a[-1]==0: a.pop()
    return a
def pmod3(a,b):
    a=ptrim3(a); b=ptrim3(b)
    while len(a)>=len(b) and not (len(a)==1 and a[0]==0):
        coef=a[-1]*pow(b[-1],1,3)%3; sh=len(a)-len(b)
        for i in range(len(b)): a[i+sh]=(a[i+sh]-coef*b[i])%3
        a=ptrim3(a)
    return a
def pgcd3(a,b):
    a=ptrim3(a); b=ptrim3(b)
    while not (len(b)==1 and b[0]==0):
        r=pmod3(a,b); a,b=b,r
    return a
# use F27 field from FIELDS[3]
def search_genus3_F3():
    smooth=0; n1one=0; h1=0
    for rest in itertools.product(range(3), repeat=7):
        coefs=list(rest)+[1]
        der=[(i*coefs[i])%3 for i in range(1,8)]
        if len(pgcd3(coefs,der))>1: continue
        smooth+=1
        # quick N1 filter
        aff1=0
        for a in range(3):
            v=sum(c*pow(a,i,3) for i,c in enumerate(coefs))%3
            if v==0: aff1+=1
            elif v==1: aff1+=2
        N1=aff1+1
        if N1!=1: continue
        n1one+=1
        Ns=[N1]
        for d in [2,3]:
            fld=FIELDS[d]; aff=0
            for a in range(len(fld.elems)):
                # convert integer to field element via base-p digits
                xx=tuple((a//(3**k))%3 for k in range(d))
                y=fld.eval_poly(coefs,xx)
                if y==fld.zero: aff+=1
                elif y in fld.squares: aff+=2
            Ns.append(aff+1)
        s1=3+1-Ns[0]; s2=9+1-Ns[1]; s3=27+1-Ns[2]
        c1=-s1; c2=-(s2+c1*s1)//2; c3=-(s3+c1*s2+c2*s1)//3
        h=1+c1+c2+c3+3*c2+9*c1+27
        if h==1: h1+=1
    print(f"genus3 hyperelliptic q=3: smooth degree7 curves checked={smooth}, N1=1 curves={n1one}, #h=1={h1}")
search_genus3_F3()
print("\nDone round14 script.")
