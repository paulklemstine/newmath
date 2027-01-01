#!/usr/bin/env python3
"""Round 20: symbolic check of PGL_d residue formula and completed-L reflection check for D=-20."""
import sympy as sp
print("=== PGL_d residue formula check (symbolic) ===")
q=sp.symbols('q', positive=True)
def P(n):
    return sp.prod([q**k-1 for k in range(1,n+1)])
def H(d,c,j):
    if d==1:
        return sp.simplify(1/(q**(1+j)-1))
    K=1/(q**(d-1)*(q**(j+1)-1))
    term1=H(d-1,c+1,j+1)
    denom=q**((d-1)*(c+1))-q**(d-1)
    term2=q**(d-1)/denom * H(d-1,c+1,0)
    return sp.factor(K*(term1+term2))
for d in range(2,7):
    K0=1/(q**(d-1)*(q-1))
    Rrec=sp.simplify(K0 * (-sp.Rational(d,d-1)/sp.log(q)) * H(d-1,1,0))
    Rform=sp.simplify(-sp.Integer(d)/(sp.log(q)*q**(d-1)*(q-1)*P(d-2)*P(d-1)))
    print(f"d={d}: match={sp.simplify(Rrec-Rform)==0}; factor={sp.factor(Rform*sp.log(q))}")

print("\n=== Completed Hecke L reflection check for K=Q(sqrt(-5)), nontrivial genus character ===")
import mpmath as mp
mp.mp.dps=30
# chi_{-4}: [0,1,0,-1]; chi_5: Legendre mod5 with values [0,1,4,4,1] encoded via kronecker
def chi4(n):
    r=n%4
    return 1 if r==1 else (-1 if r==3 else 0)
def chi5(n):
    r=n%5
    if r==0: return 0
    return 1 if r in (1,4) else -1
def L_quad(s, chi, mod):
    # simple Dirichlet series via mpmath.nsum? better use mp.dirichlet with periodic list length mod
    arr=[0]+[chi(n) for n in range(1,mod)]
    return mp.dirichlet(s, arr)
def LK(s, chi):
    if chi=='triv':
        return L_quad(s,chi4,4)*L_quad(s,chi5,5) # wrong trivial should zeta_K
    return L_quad(s,chi4,4)*L_quad(s,chi5,5)
# For K=Q(sqrt(-5)): zeta_K(s)=zeta(s)L(s,chi_{-20}); nontrivial genus L_K(s,chi)=L(s,chi_{-4})L(s,chi_5)
def chi20(n):
    # Kronecker symbol (-20/n) = chi4(n)*chi5(n) since D=-20 product -4*5
    return chi4(n)*chi5(n)
def zetaK(s):
    return mp.zeta(s)*L_quad(s,chi20,20)
def Lgenus(s):
    return L_quad(s,chi4,4)*L_quad(s,chi5,5)
D=20
def Lam(s, f):
    return (mp.sqrt(D)/(2*mp.pi))**s * mp.gamma(s) * f(s)
for s in [mp.mpc(0.3,2.0), mp.mpc(0.7,-1.3), mp.mpc(0.4,0.5)]:
    r1=Lam(s, zetaK)/Lam(1-s, zetaK)
    r2=Lam(s, Lgenus)/Lam(1-s, Lgenus)
    print(f"s={mp.nstr(s,8)}: zetaK ratio={mp.nstr(r1,12)} genus ratio={mp.nstr(r2,12)}")
# product identity check: zetaK(4s)*Lgenus(4s) = product over chi; numerically equal by definition
for s in [mp.mpc(0.35,0.7), mp.mpc(0.6,0.2)]:
    lhs=zetaK(4*s)*Lgenus(4*s)
    print(f"product identity s={mp.nstr(s,8)}: zeta_H(4s)={mp.nstr(lhs,12)}")
