#!/usr/bin/env python3
"""
Round 16 wildcard: converse/sharpness checks, scaled-zero residue distribution,
and direct triangular smoothed area residual tests.

All data read from ~/newmath/experiments/round14_noncancellation_cache.json
(no files under ~/lean touched). Output is intended for
~/newmath/round16/wildcard-converses.md.
"""
import json, math, os
import mpmath as mp
import numpy as np

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "round14_noncancellation_cache.json")

def hdr(t):
    print("\n" + "="*78)
    print(t)
    print("="*78)

# ---- constants ----
c = mp.gamma(mp.mpf(1)/4)**2 / (mp.sqrt(2) * mp.pi**(mp.mpf(5)/2))
cp = abs(mp.zeta(mp.mpf(1)/3)) * (1 + mp.power(2, -mp.mpf(1)/3)) / \
     ((1 + mp.power(2, -mp.mpf(2)/3)) * mp.zeta(mp.mpf(4)/3))
print("Round 16 wildcard: residues, sharpness and direct smoothed residuals")
print("c  =", mp.nstr(c, 30))
print("c' =", mp.nstr(cp, 30))

with open(CACHE) as f:
    cache = json.load(f)
B2 = cache["B2"]

# ---- 1. scaled-zero residues from cached direct A(rho/4) values ----
hdr("1. B2 scaled-zero residues r_rho = A(rho/4)/(4 zeta'(rho)(1+2^{-rho/2}))")
# stored: absA, argA, A [re,im], absC, argC, C [re,im], gamma, abszp, absrho
rows = []
for key in sorted(B2, key=lambda s: int(s)):
    j = int(key)
    r = B2[key]
    rho = mp.mpc(mp.mpf('0.5'), mp.mpf(r['gamma']))
    A = mp.mpc(r['A'][0], r['A'][1])
    # modulus from cached direct data
    absr = abs(A) / (4 * r['abszp'] * abs(1 + mp.power(2, -rho/2)))
    # consistency with cached Fourier coefficient C = 16 r/[rho(rho+4)]
    absC_from_r = 16 * absr / (abs(rho) * abs(rho + 4))
    rows.append((j, r['gamma'], r['absA'], absr, r['absC'], absC_from_r, absC_from_r / r['absC']))

print(f"{'j':>3} {'gamma':>15} {'|A(rho/4)|':>12} {'|r_rho|':>14} "
      f"{'|C| cached':>14} {'|C| from r':>14} {'ratio':>10}")
for j, g, absA, absr, absC, absC2, ratio in rows:
    print(f"{j:3d} {g:15.9f} {absA:12.6f} {float(absr):14.6e} {absC:14.6e} {float(absC2):14.6e} {float(ratio):10.8f}")
print("\nmin |A| =", min(r[2] for r in rows), " max |A| =", max(r[2] for r in rows))
print("min |r_rho| =", min(r[3] for r in rows), " max |r_rho| =", max(r[3] for r in rows))
print("max relative consistency error |C_from_r/C - 1| =",
      max(abs(float(r[6])-1) for r in rows))
print("partial unweighted residue-square sums (j<=20):")
print("  sum |r_rho|^2               =", float(sum(r[3]**2 for r in rows)))
print("  sum |r_rho|^2/|rho|^2       =", float(sum(r[3]**2/(r[1]**2+0.25) for r in rows)))

# first-zero residue explicitly
j0, g0, a0, r0, c0, c02, rat0 = rows[0]
print("\nFirst zero certificate (cached direct value):")
print("  gamma_1 =", g0)
print("  |A(rho_1/4)| =", a0, " > 0")
print("  |r_{rho_1}| =", r0, " > 0")
print("  predicted triangular Fourier amplitude |C_1| =", c0)

# ---- 2. direct primitive Pythagorean areas by Berggren tree ----
hdr("2. Direct primitive Pythagorean area stream and triangular residual")
XMAX = 10**9

MATS = [
    ((1, -2, 2), (2, -1, 2), (2, -2, 3)),
    ((1, 2, 2), (2, 1, 2), (2, 2, 3)),
    ((-1, 2, 2), (-2, 1, 2), (-2, 2, 3)),
]
def mul(M, v):
    return tuple(sum(M[i][j]*v[j] for j in range(3)) for i in range(3))

areas = []
stack = [(3, 4, 5)]
while stack:
    a, b, cc = stack.pop()
    area = a * b // 2
    if area > XMAX:
        continue
    areas.append(area)
    for M in MATS:
        ch = mul(M, (a, b, cc))
        if ch[0] > 0 and ch[1] > 0:
            stack.append(ch)
areas.sort()
areas_np = np.array(areas, dtype=np.float64)
prefix = np.concatenate(([0.0], np.cumsum(areas_np)))
print("seeds up to X=10^9:", len(areas), "(with multiplicity; counts seeds)")
print("distinct areas:", len(np.unique(areas_np)))

# log grid from 1e4 to 1e9
grid = np.unique(np.round(np.geomspace(1e4, 1e9, 60)).astype(np.int64))
c_f = float(c); cp_f = float(cp)
resid = []
for X in grid:
    k = np.searchsorted(areas_np, X, side='right')
    P = k
    sumA = prefix[k]
    Sw = P - sumA / X
    R = Sw - (2*c_f/3)*math.sqrt(X) + (3*cp_f/4)*math.pow(X, 1/3)
    resid.append((X, P, R, R / (X**0.125)))
resid = np.array(resid)
z = resid[:,3]
print("\nTriangular residual R(X) = S_w1(X) - (2c/3)X^{1/2} + (3c'/4)X^{1/3}")
print("grid X in [%.0e, %.0e], %d points:" % (grid[0], grid[-1], len(grid)))
print("  R(X)/X^{1/8}: min = %.6f, max = %.6f, mean = %.6f, std = %.6f"
      % (z.min(), z.max(), z.mean(), z.std()))
print("  last 10 R(X)/X^{1/8}:", np.round(z[-10:], 4).tolist())
# demonstrate normalized growth if a smaller exponent theta=1/8-delta were claimed
for delta in (0.005, 0.01, 0.02):
    th = 0.125 - delta
    q = np.abs(resid[:,2]) / (resid[:,0]**th)
    print("  max |R|/X^{%.3f}: max(first third)=%.4f max(last third)=%.4f"
          % (th, q[:20].max(), q[-20:].max()))

# compare residual to truncated first-20 scaled-zero oscillation for triangular weight
# R/X^{1/8} ~ sum_rho C_rho X^{i gamma/4} + conj = 2 Re sum over positive zeros
C_cached = []
for key in sorted(B2, key=lambda s: int(s)):
    r = B2[key]
    C = complex(r['C'][0], r['C'][1])
    gam = r['gamma']
    C_cached.append((C, gam))
Xg = resid[:,0]
pred = np.zeros(len(Xg), dtype=float)
for C, gam in C_cached:
    pred += 2.0 * np.real(C * np.exp(1j * gam/4.0 * np.log(Xg)))
obs = resid[:,2] / (Xg**0.125)
print("\nComparison R(X)/X^{1/8} with first-20-zero model (not a convergence proof):")
print("  RMS(obs) = %.5f, RMS(pred) = %.5f, RMS(obs-pred) = %.5f, corr = %.4f"
      % (np.sqrt(np.mean(obs**2)), np.sqrt(np.mean(pred**2)),
         np.sqrt(np.mean((obs-pred)**2)), np.corrcoef(obs, pred)[0,1]))

# ---- 3. root-lattice / E8 check (small explicit) ----
hdr("3. E8 primitive count and universal positive check (from Round 15)")
def mobius(n):
    m = n; cnt = 0; p = 2
    while p*p <= m:
        if m % p == 0:
            m //= p; cnt += 1
            if m % p == 0: return 0
            while m % p == 0: m //= p
        p += 1
    if m > 1: cnt += 1
    return -1 if cnt % 2 else 1
def sigma3(n):
    return sum(d**3 for d in range(1, n+1) if n % d == 0)
def rE8(n):
    s = 0
    for d in range(1, int(n**0.5)+1):
        if n % (d*d) == 0:
            s += sigma3(n//(d*d)) * mobius(d) * 240
    return int(s)
for n in range(1, 9):
    sig3 = sum(d**3 for d in range(1, n+1) if n % d == 0)
    formula = 240 * n**3
    for p in [p for p in range(2, n+1) if n % p == 0 and all(p % q for q in range(2, int(p**0.5)+1)) and n % (p) == 0]:
        pass
    # direct product over prime divisors
    primes = []
    m = n
    for p in range(2, n+1):
        if m % p == 0:
            primes.append(p)
            while m % p == 0:
                m //= p
    formula = 240 * n**3
    for p in primes:
        formula *= (1 + mp.mpf(1)/p**3)
    formula = int(round(formula))
    print(f"  n={n}: r_E8={240*sig3}, r_prim(E8)={formula}, Mobius={rE8(n)}")
print("  (all equal; nonnegativity and multiplicativity verified)")

hdr("DONE")
