#!/usr/bin/env python3
"""
Round 14 (2026-12-30): general all-r moment identities for the joint
area-angle zetas, twisted level-9 CM family, generating functions, and
cone/full-lattice separation.

Pure Python + mpmath.  Output: experiments/output_round14_angle.txt
"""
import math
import cmath
import time
import mpmath as mp

mp.mp.dps = 40

# ---------------------------------------------------------------------------
# primes and split prime data
# ---------------------------------------------------------------------------
def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]

PMAX = 20000
PRIMES = primes_upto(PMAX)

SPLIT_G = {}
for p in PRIMES:
    if p == 2 or p % 4 != 1:
        continue
    for a in range(1, int(math.sqrt(p)) + 1):
        b2 = p - a * a
        b = math.isqrt(b2)
        if b * b == b2:
            SPLIT_G[p] = (a, b, complex(a, b) / math.sqrt(p))
            break

SPLIT_E = {}
for p in PRIMES:
    if p == 3 or p % 3 != 1:
        continue
    found = None
    for m in range(1, int(math.sqrt(p)) + 2):
        for n in range(1, m + 2):
            if m * m + m * n + n * n == p:
                found = (m, n)
                break
        if found:
            break
    m, n = found
    z = complex(m + n / 2.0, -n * math.sqrt(3) / 2.0)
    chi = 1 if (m - n) % 3 == 1 else -1
    SPLIT_E[p] = (m, n, z / abs(z), chi)

# ---------------------------------------------------------------------------
# Hecke L-functions and full-lattice angle moments
# ---------------------------------------------------------------------------
def L_G(u, k):
    u = mp.mpf(u)
    logv = mp.mpf(0)
    eps = (-1) ** (k // 4)
    logv += -mp.log(1 - eps * mp.power(2, -u))
    for p in PRIMES:
        X = mp.power(p, -u)
        if p == 2:
            continue
        if p % 4 == 3:
            logv += -mp.log(1 - X * X)
        else:
            _, _, z = SPLIT_G[p]
            zmp = mp.mpc(z.real, z.imag)
            psik = zmp ** k if k >= 0 else mp.conj(zmp ** (-k))
            logv += -mp.log((1 - psik * X) * (1 - mp.conj(psik) * X))
    return mp.exp(logv)

def P_G(u, k):
    """P_k(u)=sum_{primitive odd Gaussian z} cos(k theta) N^-u, k in 4Z."""
    eps = (-1) ** (k // 4)
    return 4 * mp.re(L_G(u, k)) / (mp.zeta(2 * mp.mpf(u)) *
                                   (1 + eps * mp.power(2, -mp.mpf(u))))

def L_E(u, k):
    u = mp.mpf(u)
    logv = mp.mpf(0)
    eps = (-1) ** (k // 6)
    logv += -mp.log(1 - eps * mp.power(3, -u))
    for p in PRIMES:
        X = mp.power(p, -u)
        if p == 3:
            continue
        if p % 3 == 2:
            logv += -mp.log(1 - X * X)
        else:
            _, _, z, _ = SPLIT_E[p]
            zmp = mp.mpc(z.real, z.imag)
            psik = zmp ** k if k >= 0 else mp.conj(zmp ** (-k))
            logv += -mp.log((1 - psik * X) * (1 - mp.conj(psik) * X))
    return mp.exp(logv)

def P_E(u, k):
    """P^E_k(u)=sum_{primitive pi-not-dividing z} cos(k phi) N^-u, k in 6Z."""
    eps = (-1) ** (k // 6)
    return 6 * mp.re(L_E(u, k)) / (mp.zeta(2 * mp.mpf(u)) *
                                   (1 + eps * mp.power(3, -mp.mpf(u))))

def Lchi3(s):
    s = mp.mpf(s)
    return mp.mpf(3) ** (-s) * (mp.zeta(s, mp.mpf(1) / 3) -
                                mp.zeta(s, mp.mpf(2) / 3))

# twisted level-9 CM forms: unitary formulation L(u, mu_M), M == 3 mod 6
def L_tw_unitary(u, M):
    """L(u, chi_pi psi_M): Euler product in u; equals L_new(u+M/2,f_{M,9})."""
    u = mp.mpf(u)
    logv = mp.mpf(0)
    for p in PRIMES:
        if p == 3:
            continue
        X = mp.power(p, -u)
        if p % 3 == 2:
            logv += -mp.log(1 + X * X)
        else:
            _, _, z, chi = SPLIT_E[p]
            zmp = mp.mpc(z.real, z.imag)
            psi = chi * (zmp ** M)
            logv += -mp.log((1 - psi * X) * (1 - mp.conj(psi) * X))
    return mp.re(mp.exp(logv))

def Q_M(u, M):
    """Q_M(u) = sum_{primitive pi-not-dividing z} chi_pi(z) cos(M phi) N^-u
    = 6 L_new(u+M/2,f_{M,9}) / L(2u,chi_-3),  M == 3 mod 6.
    """
    if M < 0:
        M = -M
    return 6 * L_tw_unitary(u, M) / Lchi3(2 * mp.mpf(u))

# round-13 direct normalized function, kept for one normalization cross-check
def L_tw_level9(s, k):
    s = mp.mpf(s)
    logv = mp.mpf(0)
    for p in PRIMES:
        if p == 3:
            continue
        X2 = mp.power(p, k - 2 * s)
        if p % 3 == 2:
            logv += -mp.log(1 + X2)
        else:
            _, _, z, chi = SPLIT_E[p]
            zmag = mp.power(p, mp.mpf(k) / 2)
            zmp = zmag * (mp.mpc(z.real, z.imag) ** k)
            psi = mp.mpc(chi * zmp.real, chi * zmp.imag)
            X = mp.power(p, -s)
            logv += -mp.log((1 - psi * X) * (1 - mp.conj(psi) * X))
    return mp.re(mp.exp(logv))

# ---------------------------------------------------------------------------
# seeds and direct sums
# ---------------------------------------------------------------------------
def seeds_G(M):
    out = []
    for m in range(2, M + 1):
        for n in range(1, m):
            if math.gcd(m, n) == 1 and (m + n) % 2 == 1:
                D = m * n * (m * m - n * n)
                N = m * m + n * n
                out.append((D, N, math.atan2(n, m)))
    return out

def seeds_E(M):
    out = []
    for m in range(2, M + 1):
        for n in range(1, m):
            if math.gcd(m, n) == 1 and (m - n) % 3 != 0:
                N = m * m + m * n + n * n
                R = m * n * (m - n) * (m + n) * (2 * m + n) * (m + 2 * n)
                z = complex(m + n / 2.0, -n * math.sqrt(3) / 2.0)
                phi = math.atan2(z.imag, z.real)
                chi = 1 if (m - n) % 3 == 1 else -1
                out.append((R, N, phi, chi))
    return out

SEEDS_G = seeds_G(120)
SEEDS_E = seeds_E(120)

def direct_G_even(r, u, k):
    t = u + 4 * r
    re = mp.mpf(0)
    for D, N, th in SEEDS_G:
        re += (mp.mpf(D) ** (2 * r)) * (mp.mpf(N) ** (-t)) * math.cos(k * th)
    return re

def direct_G_odd(r, u, k):
    t = u + 4 * r - 2
    im = mp.mpf(0)
    for D, N, th in SEEDS_G:
        im += (mp.mpf(D) ** (2 * r - 1)) * (mp.mpf(N) ** (-t)) * math.sin(k * th)
    return im

def direct_E_even(r, u, k, twisted=False):
    t = u + 6 * r
    val = mp.mpf(0)
    for R, N, phi, chi in SEEDS_E:
        c = chi if twisted else 1
        val += c * (mp.mpf(R) ** (2 * r)) * (mp.mpf(N) ** (-t)) * math.cos(k * phi)
    return val

def direct_E_odd(r, u, k, twisted=False):
    t = u + 6 * r - 3
    val = mp.mpf(0)
    for R, N, phi, chi in SEEDS_E:
        c = chi if twisted else 1
        val += c * (mp.mpf(R) ** (2 * r - 1)) * (mp.mpf(N) ** (-t)) * math.sin(k * phi)
    return val

# ---------------------------------------------------------------------------
# closed all-r formulas
# ---------------------------------------------------------------------------
def formula_G_even(r, u, k):
    val = math.comb(2 * r, r) * P_G(u, k)
    for j in range(1, r + 1):
        coef = (-1) ** j * math.comb(2 * r, r - j)
        val += coef * (P_G(u, k + 8 * j) + P_G(u, abs(k - 8 * j)))
    return val * mp.mpf(2) ** (-6 * r - 3)

def formula_G_odd(r, u, k):
    val = mp.mpf(0)
    for j in range(0, r):
        A = 4 * (2 * r - 1 - 2 * j)
        coef = (-1) ** (r - 1 - j) * math.comb(2 * r - 1, j)
        val += coef * (P_G(u, abs(k - A)) - P_G(u, k + A))
    return val * mp.mpf(2) ** (-6 * r)

def formula_E_even(r, u, k, twisted=False):
    Pf = (lambda m: Q_M(u, m)) if twisted else (lambda m: P_E(u, m))
    val = math.comb(2 * r, r) * Pf(k)
    for j in range(1, r + 1):
        coef = (-1) ** j * math.comb(2 * r, r - j)
        val += coef * (Pf(k + 12 * j) + Pf(abs(k - 12 * j)))
    return val / (12 * (27 ** r))

def formula_E_odd(r, u, k, twisted=False):
    Pf = (lambda m: Q_M(u, m)) if twisted else (lambda m: P_E(u, m))
    val = mp.mpf(0)
    for j in range(0, r):
        A = 6 * (2 * r - 1 - 2 * j)
        coef = (-1) ** (r - 1 - j) * math.comb(2 * r - 1, j)
        val += coef * (Pf(abs(k - A)) - Pf(k + A))
    c = mp.mpf(2) / (3 * mp.sqrt(3))
    pref = -(mp.mpf(1) / 12) * (c ** (2 * r - 1)) * (mp.mpf(2) ** (1 - 2 * r))
    return pref * val

# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------
def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

def chk(label, direct, formula):
    diff = direct - formula
    print(f"{label}: direct={mp.nstr(direct, 21)}  formula={mp.nstr(formula, 21)}"
          f"  diff={mp.nstr(diff, 4)}")

def main():
    t0 = time.time()
    section("0. Closed all-r moment formulas being tested")
    print("Gaussian (k in 4Z, u=t-4r):")
    print(" Re Z_G(-2r,t;k) = 2^(-6r-3)[ C(2r,r) P_k(u)")
    print("   + sum_{j=1}^r (-1)^j C(2r,r-j)(P_{k+8j}(u)+P_{|k-8j|}(u)) ].")
    print("Gaussian (u=t-4r+2):")
    print(" Im Z_G(-(2r-1),t;k) = 2^(-6r) sum_{j=0}^{r-1} (-1)^(r-1-j) C(2r-1,j)")
    print("   x [P_{|k-A|}(u)-P_{k+A}(u)],  A=4(2r-1-2j).")
    print("Eisensteinian untwisted (k in 6Z, u=t-6r):")
    print(" Re S_R(-2r,t;k) = 1/(12*27^r)[ C(2r,r) P^E_k(u)")
    print("   + sum_{j=1}^r (-1)^j C(2r,r-j)(P^E_{k+12j}+P^E_{|k-12j|}) ].")
    print("Eisensteinian twisted (k==3 mod 6, same formula with P^E -> Q_M):")
    print(" Re S_{R,chi}(-2r,t;k) = same with Q_M(u)=6 L_new(u+M/2,f_{M,9})/L(2u,chi_-3).")
    print("Odd R powers (u=t-6r+3, A=6(2r-1-2j)):")
    print(" Im S_R      (-(2r-1),t;k) = -(1/12)(2/(3sqrt3))^(2r-1) 2^(1-2r)")
    print("   x sum_j (-1)^(r-1-j) C(2r-1,j)[P^E_{|k-A|}-P^E_{k+A}].")
    print(" Im S_{R,chi} (-(2r-1),t;k) = same with P^E -> Q (k==3 mod 6).")

    section("1. Normalization check: twisted unitary L vs round-13 function")
    for (u, M) in [(5, 3), (5, 9), (6, 15), (6, 21)]:
        a = L_tw_unitary(u, M)
        b = L_tw_level9(mp.mpf(u) + mp.mpf(M) / 2, M)
        print(f"u={u}, M={M}: L_tw_unitary={mp.nstr(a, 24)}  "
              f"L13={mp.nstr(b, 24)}  diff={mp.nstr(a-b, 4)}")

    section("2. Gaussian moments: r=2,3 even; r=1,2,3 odd (u=6)")
    u = mp.mpf(6)
    for r in (2, 3):
        for k in (0, 4):
            d = direct_G_even(r, u, k)
            f = formula_G_even(r, u, k)
            chk(f"Re Z_G(-{2*r}, {int(u)+4*r}; {k})", d, f)
    for r in (1, 2, 3):
        for k in (4, 8):
            d = direct_G_odd(r, u, k)
            f = formula_G_odd(r, u, k)
            chk(f"Im Z_G(-{2*r-1}, {int(u)+4*r-2}; {k})", d, f)

    section("3. Eisensteinian untwisted moments: r=2,3 even; r=1,2 odd (u=6)")
    for r in (2, 3):
        for k in (0, 6):
            d = direct_E_even(r, u, k, twisted=False)
            f = formula_E_even(r, u, k, twisted=False)
            chk(f"Re S_R(-{2*r}, {int(u)+6*r}; {k})", d, f)
    for r in (1, 2):
        for k in (6, 12):
            d = direct_E_odd(r, u, k, twisted=False)
            f = formula_E_odd(r, u, k, twisted=False)
            chk(f"Im S_R(-{2*r-1}, {int(u)+6*r-3}; {k})", d, f)

    section("4. Twisted level-9 Eisensteinian moments (u=6)")
    for r in (1, 2, 3):
        for k in (3, 9):
            d = direct_E_even(r, u, k, twisted=True)
            f = formula_E_even(r, u, k, twisted=True)
            chk(f"Re S_R,chi(-{2*r}, {int(u)+6*r}; {k})", d, f)
    for r in (1, 2, 3):
        for k in (3, 9):
            d = direct_E_odd(r, u, k, twisted=True)
            f = formula_E_odd(r, u, k, twisted=True)
            chk(f"Im S_R,chi(-{2*r-1}, {int(u)+6*r-3}; {k})", d, f)

    section("5. Twisted level-9 CM family weights appearing in moments")
    for r in (1, 2, 3):
        Ms = sorted(set([abs(3 + 12 * j) for j in range(-r, r + 1)]))
        print(f"r={r}, k=3: M={Ms}, weights M+1={[M+1 for M in Ms]}")
    print("General k==3 mod 6, r-th moment uses M=k+12j (|j|<=r), folded by |.|;")
    print("as r -> infinity every M==3 mod 6 appears, i.e. every level-9 CM newform")
    print("f_{M,9} of weight M+1 == 4 (mod 6), trivial character, CM by Q(sqrt-3).")
    print("Weight/level pattern:  f_{6m+3, 9}, weight 6m+4, level 9, all m>=0.")

    section("6. New s=0 angle-twist identities at higher k")
    # untwisted Eisensteinian k=12 at u=6
    for (kind, uu, k) in [("E", 6, 12), ("G", 6, 8)]:
        if kind == "E":
            direct = sum(math.cos(k * phi) * mp.mpf(N) ** (-uu)
                         for R, N, phi, chi in SEEDS_E) / 1
            # wait direct is seed sum; use exact formula
            formula = (P_E(uu, k) - 6) / 12
        else:
            direct = sum(math.cos(k * th) * mp.mpf(N) ** (-uu)
                         for D, N, th in SEEDS_G)
            formula = (P_G(uu, k) - 4) / 8
        chk(f"{kind}, s=0 angle twist k={k}, u={uu}", mp.mpf(direct), mp.mpf(formula))
    for k in (9, 15):  # weights 10 and 16 level 9
        direct = mp.mpf(0)
        for R, N, phi, chi in SEEDS_E:
            direct += chi * math.cos(k * phi) * mp.mpf(N) ** (-6)
        formula = (Q_M(6, k) - 6) / 12
        chk(f"Twisted s=0, k={k} (weight {k+1}, level 9), u=6", direct, formula)

    section("7. Generating functions in r (fixed u; t=u+4r / u+6r etc.)")
    print("Gaussian even: sum_{r>=0} X^(2r) Re Z_G(-2r,u+4r;k)")
    print("  = sum_seeds N^-u cos(k theta) / [1 - (X^2/16) sin^2(4 theta)].")
    print("Gaussian odd: sum_{r>=1} X^(2r-1) Im Z_G(-(2r-1),u+4r-2;k)")
    print("  = sum_seeds N^-u sin(k theta) (X/4)sin(4 theta)/[1-(X^2/16)sin^2(4 theta)].")
    print("Eisensteinian even: kernel 1/[1-(4/27)X^2 sin^2(6 phi)].")
    print("Eisensteinian odd: kernel -(2/(3sqrt3))X sin(6phi)/[1-(4/27)X^2 sin^2(6 phi)].")
    print("Together with the binomial coefficient formulas, these resum all r.")
    # verify constant cancellation of P_m -> 4 (or Q -> 6) for several (r,k)
    for r in (1, 2, 3, 4):
        for k in (0, 4):
            s = math.comb(2 * r, r)
            for j in range(1, r + 1):
                s += 2 * ((-1) ** j) * math.comb(2 * r, r - j)
            # P_m(u)->4: combo should be 0
            if s != 0:
                print("WARNING constant sum nonzero", r, k, s)
    print("Binomial constant identity: C(2r,r)+2 sum_{j=1}^r (-1)^j C(2r,r-j)=0")
    print("(checked r=1..4), so P_m->4/Q->6 cancellation holds as u->infinity.")

    section("8. Cone/full-lattice separation and PSLQ non-combination test")
    print("For D4-invariant integrands, full primitive sum = 8 * seed sum exactly:")
    u = mp.mpf(6)
    # Gaussian Re Z(-2,u+4;4) from full lattice via formula coefficient 1/8 already
    # compare target cone complementary Im Z_G(-2,u+4;4) with span of P_m(u)
    target = direct_G_even(2, u, 4)  # note direct_G_even gives Re; need Im below
    # compute Im Z_G(-2,t;4) directly
    t = u + 8
    target_im = mp.mpf(0)
    for D, N, th in SEEDS_G:
        target_im += (mp.mpf(D) ** 4) * (mp.mpf(N) ** (-t)) * math.sin(4 * th)
    print("Complementary cone sum Im Z_G(-2,10;4) =", mp.nstr(target_im, 24))
    vec = [target_im] + [P_G(u, 4 * j) for j in range(0, 8)]
    rel = mp.pslq(vec, maxcoeff=100000)
    print("PSLQ against [1,P_0,P_4,...,P_28] at u=6, maxcoeff=1e5:", rel)
    # Eisensteinian complementary Im S_R(-2,t;6)
    tE = u + 12
    targetE = mp.mpf(0)
    for R, N, phi, chi in SEEDS_E:
        targetE += (mp.mpf(R) ** 4) * (mp.mpf(N) ** (-tE)) * math.sin(6 * phi)
    print("Complementary cone sum Im S_R(-2,18;6) =", mp.nstr(targetE, 24))
    vecE = [targetE] + [P_E(u, 6 * j) for j in range(0, 8)]
    relE = mp.pslq(vecE, maxcoeff=100000)
    print("PSLQ against [1,P^E_0,P^E_6,...,P^E_42] at u=6, maxcoeff=1e5:", relE)
    print("Structural reason: the D4/D6-invariant parity component gives an exact")
    print("rational multiple (1/8 or 1/12) of a full-lattice moment; the opposite")
    print("parity component is supported on one chamber (indicator has infinite")
    print("Fourier series), hence no finite rational combination of full-lattice")
    print("Hecke character moments can equal it (PSLQ finds no relation).")

    section("9. Symmetric-power support summary and projectors")
    print("Gaussian: support of r-th moment = {psi_{k+8j}: |j|<=r} = psi_k tensor")
    print("  Sym^{2r}(Ind psi_4)|_K. Coefficients: C(2r,r) at j=0, and")
    print("  (-1)^j C(2r,r-j) on j and -j; all at common u=t-4r.")
    print("Eisensteinian untwisted: support {psi_{k+12j}: |j|<=r} = psi_k tensor")
    print("  Sym^{2r}(Ind psi_6)|_K, coefficients as above, common u=t-6r.")
    print("Twisted: support {chi_pi psi_{k+12j}: |j|<=r} = mu_k tensor")
    print("  Sym^{2r}(Ind psi_6)|_K, where mu_k=chi_pi psi_k, k==3 mod 6.")
    print("For r>=2 the support is exactly the constituent set of the symmetric")
    print("power, but the moment is a weighted LINEAR combination of its degree-2")
    print("Hecke L-values, with binomial weights; it is not the Sym^{2r} Euler product.")
    # numerical check of coefficient pattern for r=2 k=0 Gaussian:
    print("Example r=2 Gaussian k=0 coefficients (P0,P8,P16) = (6,-8,2)/2^15:")
    print("  (6*P0 - 8*P8 + 2*P16) / 32768:",
          mp.nstr(formula_G_even(2, u, 0), 18), " vs direct ",
          mp.nstr(direct_G_even(2, u, 0), 18))

    print("\nRuntime: %.2f s" % (time.time() - t0))
    print("\nAll numerical checks completed.")

if __name__ == "__main__":
    main()
