# Verify the function-field Pythagorean zeta over the PID coordinate ring
# A = F3[x,y]/(y^2 - x^3 - 2x - 2), which has class number 1 (#E(F3)=1).
# We enumerate elements of A of small pole degree at O, count all pairs (m,n)
# with deg m > deg n by deg(area)=3 perm_deg? and count primitive pairs via
# common zeros over F_{3^d}, d <= min(deg m, deg n) (all closed points of relevant degree).
import itertools
q=3
# Elements represented as (P,Q) with P,Q lists of coefficients low->high in F3; value P(x)+Q(x)y
def trim(a):
    a=[x%q for x in a]
    while len(a)>1 and a[-1]==0: a.pop()
    return tuple(a) if a else (0,)
def padd(a,b):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)])
def psub(a,b):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(n)])
def pmul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]=(c[i+j]+x*y)%q
    return trim(c)
def peval(a,x):
    # Horner in an arbitrary field (x element as tuple? we'll pass field element class)
    res=zero
    for coef in reversed(a):
        res=fadd(fmul(res,x), const(coef))
    return res
class F:
    __slots__=('a','b')
    def __init__(self,a,b=0): self.a=a%3; self.b=b%3
    def __repr__(self): return f'({self.a}+{self.b}w)'
    def __eq__(self,o): return self.a==o.a and self.b==o.b
    def __hash__(self): return hash((self.a,self.b))
def fadd(x,y): return F(x.a+y.a, x.b+y.b)
def fsub(x,y): return F(x.a-y.a, x.b-y.b)
def fmul(x,y):
    # w^2 = w+1 (since w^2 - w -1=0 irreducible over F3? x^2+2x+2 = x^2-x-1; roots? 0->2,1->2,2->2 yes)
    return F(x.a*y.a + x.b*y.b, x.a*y.b+x.b*y.a+x.b*y.b)
def finv(x):
    for u in FSTAR:
        if fmul(x,u)==F(1,0): return u
    raise ZeroDivisionError
def fpow(x,e):
    r=F(1,0)
    while e:
        if e&1: r=fmul(r,x)
        x=fmul(x,x); e//=2
    return r
zero=F(0,0); one=F(1,0)
FSTAR=[F(a,b) for a in range(3) for b in range(3) if not (a==0 and b==0)]
def const(c): return F(c%3,0)
# polynomial evaluation over F9 for P(x), Q(x)
def polyeval_pq(el, x, y):
    P,Q=el
    # Horner for P and Q in field F9
    rp=zero
    for coef in reversed(P): rp=fadd(fmul(rp,x),F(coef))
    rq=zero
    for coef in reversed(Q): rq=fadd(fmul(rq,x),F(coef))
    return fadd(rp,fmul(rq,y))
# affine points of E over F3 and F9 (E: y^2 = x^3 + 2x + 2)
def points_over_F9():
    pts=[]
    for a in range(3):
        for b in range(3):
            x=F(a,b)
            rhs=fadd(fadd(fmul(fmul(x,x),x), fmul(F(2),x)), F(2))
            for y in [F(c,d) for c in range(3) for d in range(3)]:
                if fmul(y,y)==rhs: pts.append((x,y))
    return pts
PTS=points_over_F9()
print('E(F9) affine points:',len(PTS),' (total projective incl O:',len(PTS)+1,')')
# basis of L(nO): monomials x^i and x^j y with pole order <= n (pole orders 2i, 2j+3)
def basis(n):
    res=[]
    for i in range(n//2+1):
        res.append(((tuple([0]*i+[1]), (0,)), 2*i))
    for j in range((n-3)//2+1 if n>=3 else 0):
        res.append((((0,), tuple([0]*j+[1])), 2*j+3))
    return res
def add_el(e1,e2):
    return (padd(e1[0],e2[0]), padd(e1[1],e2[1]))
def scale_el(c,e):
    return (tuple((c*x)%q for x in e[0]), tuple((c*x)%q for x in e[1]))
def elements_exact_degree(n):
    # all elements of pole order exactly n, as pairs (P,Q)
    if n==0:
        # constants nonzero
        return [((c,),(0,)) for c in [1,2]]
    B=basis(n)
    Bprev=basis(n-1)
    # all linear combos of B (3^len), exclude combos in span Bprev (coeff zero for monomials new)
    # since basis nested with unique new monomial(s)
    els=set()
    L=len(B)
    # Build directly by coefficients: B contains [1,x,x^2,..., y,xy,...] order by pole; find new monomials not in Bprev
    prevset=set(m for m,_ in Bprev)
    newinds=[k for k,(m,d) in enumerate(B) if m not in prevset]
    for coeffs in itertools.product(range(3), repeat=L):
        if all(coeffs[k]==0 for k in newinds): continue
        el=((0,),(0,))
        for c,(m,d) in zip(coeffs,B):
            if c: el=add_el(el,scale_el(c,m))
        els.add(el)
    return sorted(els)
def pole_degree(el):
    P,Q=el
    dP=2*(len(P)-1) if not (len(P)==1 and P[0]==0) else -1
    dQ=2*(len(Q)-1)+3 if not (len(Q)==1 and Q[0]==0) else -1
    return max(dP,dQ)
def eval_all(el):
    return [polyeval_pq(el,x,y) for x,y in PTS]
# generate elements and verify counts
EL={}
for n in range(0,7):
    els=elements_exact_degree(n)
    EL[n]=els
    nonconstant=[e for e in els if pole_degree(e)==n]
    print('n',n,'#elements exact',len(nonconstant))
print('predicted a_n classes mod units: a0=1,a1=0,a_n=3^(n-1) n>=2 -> elements = 2*a_n')
# For n=0 element count 2; n=1 0 etc.
# evaluate all elements up to n=5 (needed for deg area <= 15: a up to 4? a=4,b? max area 3*4+2=14; a=5,b=0 deg15 maybe include)
# actually to check degree up to 14 need a<=4,b<=2; generate n up to4 sufficient; let's go up to 5 for 15.
for n in range(0,6):
    for el in EL[n]:
        pass
# Precompute value vectors for elements up to 4
VAL={}
for n in range(0,5):
    for idx,el in enumerate(EL[n]):
        if pole_degree(el)!=n: continue
        VAL[(n,idx)]=eval_all(el)
# Check gcd: pair coprime iff no affine point over F9 (for min degree<=2) vanishes at both.
def is_coprime(el1,el2,pair_deg):
    v1=eval_all(el1); v2=eval_all(el2)
    # for min deg <=2, closed points of degree <=2 all appear among F9 points. Here PTS all F9 points includes F3.
    for a,b in zip(v1,v2):
        if a==zero and b==zero: return False
    return True
from collections import Counter
allc=Counter(); primc=Counter()
for a in range(1,5):
    for b in range(0,min(a,3)):
        els_a=[e for e in EL[a] if pole_degree(e)==a]
        els_b=[e for e in EL[b] if pole_degree(e)==b]
        if b==0:
            # constants nonzero; gcd1 automatically
            cnt_all=len(els_a)*len(els_b); cnt_prim=cnt_all
            d=3*a+b
            allc[d]+=cnt_all; primc[d]+=cnt_prim
            continue
        cnt_all=len(els_a)*len(els_b)
        cnt_prim=0
        for e1 in els_a:
            for e2 in els_b:
                if is_coprime(e1,e2,min(a,b)): cnt_prim+=1
        d=3*a+b
        allc[d]+=cnt_all; primc[d]+=cnt_prim
print('all counts by area degree:',sorted(allc.items()))
print('prim counts by area degree:',sorted(primc.items()))
# Units: pairs above count elements not modulo units; each pair has 2 unit scalings? Wait elements_a*elements_b counts both signs; all primitive pairs modulo simultaneous units divide by 2. For b=0, elements_b=2 constants; times elements_a; modulo units? Need compare to classes.
# Our zall^> counts classes of elements modulo units at a and b, so a_a*a_b. Elements counts include 2 units per class, so pair classes should be all_elements/(2)??? Let's just compare ratio: all count = 4*a_a*a_b; prim count =4*prim_classes? because simultaneous units (2) and? Let's compute classes.
# a_a* a_b = (elements_a/2)*(elements_b/2) = elements_a*elements_b/4.
print('all classes /4:',{d:c//4 for d,c in sorted(allc.items())})
print('prim classes /4:',{d:c//4 for d,c in sorted(primc.items())})

# ---------- exact rational generating functions and pole radii ----------
print('\nExact rational generating functions (x = 3^{-s}):')
print('Z_all^>(x)  = 3 x^6 (1 - 9x^4 + 9x^5) / ((1 - 9x^4)(1 - 3x^3))')
print('Z_prim^>(x) = 3 x^6 (1 - 9x^4 + 9x^5)(1 - 3x^4) / ((1 - 9x^4)(1 - 3x^3)(1 - 3x^4 + 3x^8))')
# Compare enumerated class counts with series of rational functions
N=16
def mul(a,b,N):
    c=[0]*(N+1)
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b):
                if i+j>N: break
                c[i+j]+=ai*bj
    return c
def inv(a,N):
    b=[0]*(N+1); b[0]=1
    for n in range(1,N+1):
        b[n]=-sum(a[k]*b[n-k] for k in range(1,min(len(a),n+1)))
    return b
num=[0]*(N+1); num[6]=3; num[10]=-27; num[11]=27
f1=[0]*(N+1); f1[0]=1; f1[4]=-9
f2=[0]*(N+1); f2[0]=1; f2[3]=-3
zall_ser=mul(num,mul(inv(f1,N),inv(f2,N),N),N)
fac=[0]*(N+1); fac[0]=1; fac[4]=-3
P=[0]*(N+1); P[0]=1; P[4]=-3; P[8]=3
zprim_ser=mul(mul(zall_ser,fac,N),inv(P,N),N)
all_classes={d:c//4 for d,c in allc.items()}
prim_classes={d:c//4 for d,c in primc.items()}
for d in sorted(all_classes):
    assert zall_ser[d]==all_classes[d], (d,zall_ser[d],all_classes[d])
    assert zprim_ser[d]==prim_classes[d], (d,zprim_ser[d],prim_classes[d])
print('Direct enumeration matches rational series coefficients for degrees <=14.')
print('Predicted/verified primitive coefficients:', {d:zprim_ser[d] for d in range(15) if zprim_ser[d]})
import cmath, math
print('\nScaled Frobenius poles of Z_prim at Re(s)=1/8:')
# P(x^4)=0 => x^4=(3 +- i sqrt3)/6 = 3^{-1/2} exp(+- i pi/6)
for sgn in [1,-1]:
    for k in range(4):
        theta=sgn*math.pi/24 + k*math.pi/2
        # x=3^{-1/8} e^{i theta} = 3^{-s}, Re s=1/8, Im s=-theta/ln 3 (mod 2pi/ln3)
        print(f'  x angle theta={theta:+.4f}, s = 1/8 + i*{(-theta/math.log(3)):+.6f} (+ 2pi i k/ln3)')
print('Pole radii: |x|=3^{-1/8} (scaled zeros, Re s=1/8); 3^{-1/3} (Re s=1/3); 3^{-1/2} (Re s=1/2); zero |x|=3^{-1/4} (Re s=1/4).')
