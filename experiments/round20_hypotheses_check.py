#!/usr/bin/env python3
"""Small sanity checks for Round 20 catalog connections; read-only on ~/lean."""
import math, itertools, fractions

# 1) Graph Jacobians: spanning-tree counts (Kirchhoff) for small graphs.
def det_frac(M):
    A = [[fractions.Fraction(x) for x in row] for row in M]
    n = len(A); d = fractions.Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if A[r][i]), None)
        if piv is None: return fractions.Fraction(0)
        if piv != i: A[i], A[piv] = A[piv], A[i]; d = -d
        pv = A[i][i]; d *= pv
        for r in range(i + 1, n):
            f = A[r][i] / pv
            for c in range(i, n): A[r][c] -= f * A[i][c]
    return d

def spanning_trees(n, edges):
    L = [[0]*n for _ in range(n)]
    for a, b in edges:
        L[a][a] += 1; L[b][b] += 1; L[a][b] -= 1; L[b][a] -= 1
    return int(det_frac([row[:-1] for row in L[:-1]]))

print("1) Graph Jacobian sizes (spanning trees = |Jac|):")
K4 = [(i,j) for i in range(4) for j in range(i+1,4)]
K5 = [(i,j) for i in range(5) for j in range(i+1,5)]
C5 = [(i,(i+1)%5) for i in range(5)]
print("  K4 edges", len(K4), "trees", spanning_trees(4,K4), "expected 4^2=16")
print("  K5 edges", len(K5), "trees", spanning_trees(5,K5), "expected 5^3=125")
print("  C5 trees", spanning_trees(5,C5), "expected 5")

# 2) Binary covering radius formula mu = ac(a-b+c)/(4ac-b^2), 0<=b<=a<=c.
def covrad(a,b,c): return fractions.Fraction(a*c*(a-b+c), 4*a*c-b*b)
print("\n2) Binary covering radius checks:")
for (a,b,c) in [(1,0,1),(1,1,1),(1,0,2),(2,1,2)]:
    print(f"  reduced ({a},{b},{c}): mu={covrad(a,b,c)}")

# 3) Teichmuller torus length spectrum values log((n+sqrt(n^2-4))/2).
print("\n3) Teichmuller torus length spectrum:")
vals = [math.log((n+math.sqrt(n*n-4))/2) for n in range(3,8)]
print("  n=3..7:", [round(v,6) for v in vals], "strictly increasing:", all(vals[i]<vals[i+1] for i in range(len(vals)-1)))
print("  sys(rho)=2/sqrt3:", 2/math.sqrt(3))

# 4) Function-field P_C=1-3T+5T^2-9T^3+9T^4 (round 17 C3 genus-2 sample):
#    power sums S_k = sum alpha_i^k = -T P'(T)/P(T) coefficients satisfy order-4 recurrence.
P = [1, -3, 5, -9, 9]  # coeff of T^0..T^4
# S_k from log derivative: -T P'/P = sum_{k>=1} S_k T^k.
# compute series division: P * S = -T P'
import fractions as fr
def series_power_sums(P, N):
    d = len(P)-1
    Q = [fr.Fraction(0)]*(N+1)
    for k in range(1, N+1):
        if k <= d: Q[k] = fr.Fraction(-k*P[k])
    # P[0]=1; solve sum_{j=0}^{min(d,k)} P[j] S[k-j] = Q[k], S[0]=0
    S = [fr.Fraction(0)]*(N+1)
    for k in range(1, N+1):
        rhs = Q[k] - sum(fr.Fraction(P[j])*S[k-j] for j in range(1, min(d,k)+1))
        S[k] = rhs / fr.Fraction(P[0])
    return S[1:]
S = series_power_sums(P, 8)
# verify order-4 recurrence from characteristic polynomial P (monic? P(T)=prod(1-alpha_i T)).
# Recurrence: S_k - 3 S_{k-1} + 5 S_{k-2} - 9 S_{k-3} + 9 S_{k-4} = 0.
ok = all(S[k] - 3*S[k-1] + 5*S[k-2] - 9*S[k-3] + 9*S[k-4] == 0 for k in range(4, len(S)))
print("\n4) Function-field Frobenius trace sequence from P_C:")
print("  S_1..S_8:", [str(x) for x in S])
print("  order-4 recurrence holds:", ok)

# 5) E8 negative primitive theta constant numerical sanity (round 18 value).
z3 = sum(1/k**3 for k in range(1, 200000))
z5 = sum(1/k**5 for k in range(1, 200000))
print("\n5) E8 primitive theta Z_E8^prim(-2) approx 10*pi^2*zeta(3)/(63*zeta(5)):",
      round(10*math.pi**2*z3/(63*z5), 6))
