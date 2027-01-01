#!/usr/bin/env python3
"""
Round 6 experiments (2026-12-29): the primitive-element zeta at class number 4.

Fields:
  D = -56, K = Q(sqrt(-14)), O_K = Z[sqrt(-14)],   N(a+b*sqrt(-14)) = a^2 + 14 b^2,
           w = 2, h = 4, Cl(K) = C_4.
  D = -39, K = Q(sqrt(-39)), O_K = Z[(1+sqrt(-39))/2], N(a+b*eta) = a^2+ab+10b^2,
           w = 2, h = 4, Cl(K) = C_4.
  D = -84, K = Q(sqrt(-21)), O_K = Z[sqrt(-21)],   N(a+b*sqrt(-21)) = a^2 + 21 b^2,
           w = 2, h = 4, Cl(K) = C_2 x C_2.

For every field we:
  1. enumerate the reduced primitive positive-definite binary quadratic forms of
     discriminant D (Gauss reduction) and verify the class-group multiplication table
     by composing split-prime forms via CRT;
  2. compute the class-group characters explicitly from the reduced-form class of
     split primes and evaluate L_K(s, chi) by Euler products over primes <= P;
  3. test  P_K(s) = (w_K/(h_K zeta(2s))) * sum_{chi in Cl(K)^v} L_K(s, chi)
     against a direct box sum of primitive elements (a,b) in the integral basis;
  4. for D = -56 (and -39) check the residue prediction
     (s-1) P_K(s) -> 12/(pi sqrt(|D|)) from the character formula;
  5. for D = -84 compare the C_2 x C_2 character L-functions with the genus-theory
     products of two Dirichlet L-functions.

Requires: numpy, mpmath.
"""
import math
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 30

P_CUTOFF = 200000


# ---------------------------------------------------------------------------
# Basic number theory: primes, modular square roots, Gauss reduction
# ---------------------------------------------------------------------------
def primes_upto(n):
    s = bytearray(b"\x01") * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if s[i]]


def tonelli(n, p):
    """A square root of n mod odd prime p, or None if n is a non-residue."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        s += 1
        q //= 2
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


def reduce_form(a, b, c, D):
    """Gauss-reduce a primitive positive-definite form (a,b,c) of disc D."""
    if a < 0:
        a, b, c = -a, -b, -c
    for _ in range(1000):
        if a > c:
            a, b, c = c, -b, a
        b %= 2 * a
        if b > a:
            b -= 2 * a
        c = (b * b - D) // (4 * a)
        if a > c:
            continue
        if a == c and b < 0:
            b = -b
            continue
        return (a, b, c)
    raise RuntimeError("reduction did not terminate")


def reduced_forms(D):
    """Enumerate all reduced primitive positive-definite forms of disc D."""
    out = set()
    amax = int(math.isqrt(abs(D) // 3)) + 2
    for a in range(1, amax + 1):
        for b in range(-a, a + 1):
            if (b - D) % 2 != 0:
                continue
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if a > c:
                continue
            if math.gcd(math.gcd(a, abs(b)), abs(c)) != 1:
                continue
            if abs(b) > a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            out.add((a, b, c))
    return sorted(out)


def split_b(D, p):
    """Return b mod 2p with b^2 = D mod 4p if p splits/ramifies, else None."""
    if p == 2:
        for b in range(0, 4):
            if (b * b - D) % 8 == 0:
                return b
        return None
    if D % p == 0:
        # ramified: b = 0 mod p, with the parity of D
        return 0 if D % 2 == 0 else p
    r = tonelli(D % p, p)
    if r is None:
        return None
    par = D % 2
    b = r if (r % 2 == par) else r + p
    assert (b * b - D) % (4 * p) == 0
    return b % (2 * p)


def prep_field(D, P):
    """Precompute, for every prime <= P, its splitting type and reduced-form class."""
    rf = reduced_forms(D)
    idx = {f: i for i, f in enumerate(rf)}
    data = []
    for p in primes_upto(P):
        if D % p == 0:  # includes p=2 when D is even
            b = split_b(D, p)
            c = (b * b - D) // (4 * p)
            data.append((p, "ram", idx[reduce_form(p, b, c, D)]))
        else:
            b = split_b(D, p)
            if b is None:
                data.append((p, "inert", None))
            else:
                c = (b * b - D) // (4 * p)
                data.append((p, "split", idx[reduce_form(p, b, c, D)]))
    return rf, idx, data


def compose_via_primes(D, p, b_p, q, b_q):
    """Compose two distinct odd split-prime forms [p,b_p,*] and [q,b_q,*] via CRT."""
    inv = pow(p, -1, q)
    k = (((b_q - b_p) // 2) * inv) % q
    B = b_p + 2 * p * k
    assert (B * B - D) % (4 * p * q) == 0
    c = (B * B - D) // (4 * p * q)
    return reduce_form(p * q, B, c, D)


def multiplication_table(D, rf, idx):
    """Class-group multiplication table, composed from split-prime representatives."""
    reps = {}
    for p in primes_upto(5000):
        if p == 2 or D % p == 0:
            continue
        b = split_b(D, p)
        if b is None:
            continue
        c = (b * b - D) // (4 * p)
        e = idx[reduce_form(p, b, c, D)]
        reps.setdefault(e, []).append((p, b))
    h = len(rf)
    for e in range(h):
        assert len(reps.get(e, [])) >= 2, (D, e, reps.get(e))
    table = [[0] * h for _ in range(h)]
    for i in range(h):
        for j in range(h):
            p, b = reps[i][0]
            q, bq = reps[j][0] if reps[j][0][0] != p else reps[j][1]
            table[i][j] = idx[compose_via_primes(D, p, b, q, bq)]
    return table


def group_structure(D, rf, idx):
    """Infer the C4 exponent map or the C2xC2 coordinate map from the class table."""
    h = len(rf)
    table = multiplication_table(D, rf, idx)
    # find identity
    ident = next(i for i in range(h) if all(table[i][j] == j for j in range(h)))
    # check orders
    nontriv = [i for i in range(h) if i != ident]
    has_order4 = any(table[i][i] != ident and table[table[i][i]][table[i][i]] == ident
                     for i in nontriv)
    if has_order4:
        g = next(i for i in nontriv
                 if table[i][i] != ident and table[table[i][i]][table[i][i]] == ident)
        exp = {ident: 0}
        cur = ident
        for k in range(1, 4):
            cur = table[cur][g]
            exp[cur] = k
        assert len(exp) == 4
        return "C4", g, exp, table
    else:
        # C2 x C2: choose two distinct nontrivial generators g1,g2
        g1 = nontriv[0]
        g2 = next(i for i in nontriv if i != g1 and i != table[ident][g1])
        # g2 must not equal g1; product is third nontrivial
        g3 = table[g1][g2]
        coords = {ident: (0, 0), g1: (1, 0), g2: (0, 1), g3: (1, 1)}
        assert len(coords) == 4
        return "C2xC2", (g1, g2), coords, table


# ---------------------------------------------------------------------------
# Class-group characters / Hecke L-functions by Euler products
# ---------------------------------------------------------------------------
def L_C4(D, data, s, exp_map, k):
    """L_K(s, chi_k) for chi_k(g) = exp(2*pi*i*k/4); result is real."""
    prod = mp.mpf(1)
    for p, typ, idx in data:
        x = mp.power(p, -s)
        if typ == "inert":
            prod *= 1 / (1 - x * x)
        elif typ == "ram":
            e = exp_map[idx]
            assert e % 2 == 0, (D, p, e)
            prod *= 1 / (1 - mp.cos(mp.pi * k * e / 2) * x)
        else:
            e = exp_map[idx]
            prod *= 1 / (1 - 2 * mp.cos(mp.pi * k * e / 2) * x + x * x)
    return prod


def L_C2C2(data, s, coord_map, a, b):
    """L_K(s, chi_{a,b}) for Cl = C2xC2, chi_{a,b}(g1^u g2^v)=(-1)^(a u+b v)."""
    prod = mp.mpf(1)
    for p, typ, idx in data:
        x = mp.power(p, -s)
        if typ == "inert":
            prod *= 1 / (1 - x * x)
        else:
            e1, e2 = coord_map[idx]
            sgn = -1 if (a * e1 + b * e2) % 2 else 1
            if typ == "ram":
                prod *= 1 / (1 - sgn * x)
            else:
                prod *= 1 / (1 - sgn * x) ** 2
    return prod


def kronecker_prime(a, p):
    if p == 2:
        if a % 2 == 0:
            return 0
        return 1 if a % 8 in (1, 7) else -1
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def kronecker(a, n):
    """Kronecker symbol (a/n) for n != 0."""
    if n == 0:
        return 0
    if n < 0:
        return (-1 if a < 0 else 1) * kronecker(a, -n)
    res = 1
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            k = kronecker_prime(a, p)
            if k == 0:
                return 0
            res *= k ** e
        p += 1 if p == 2 else 2
    if m > 1:
        res *= kronecker_prime(a, m)
    return res


def chi_list(d):
    """Residue-indexed quadratic Dirichlet character of fundamental disc d."""
    q = abs(d) if d != 1 else 1
    if q == 1:
        return [0, 1]
    return [0] + [kronecker(d, n) for n in range(1, q)]


# ---------------------------------------------------------------------------
# Direct box sums of primitive elements
# ---------------------------------------------------------------------------
def prim_box(Q, s_int, M):
    """Sum Q(a,b)^(-s) over gcd(a,b)=1 and |a|,|b| <= M (float64 arithmetic)."""
    total_rows = []
    aa = np.arange(-M, M + 1, dtype=np.int64)
    aabs = np.abs(aa)
    for b in range(-M, M + 1):
        q = Q(aa, b)
        g = np.gcd(aabs, abs(b))
        mask = (g == 1) & (q > 0)
        qf = q[mask].astype(np.float64)
        total_rows.append(float(np.sum(1.0 / qf ** s_int)))
    return math.fsum(total_rows)


# ---------------------------------------------------------------------------
# Field experiments
# ---------------------------------------------------------------------------
def run_field(D, name, basis_note, Q, P, M_list):
    print("=" * 76)
    print(f"Field {name},  D = {D},  {basis_note}")
    rf, idx, data = prep_field(D, P)
    h = len(rf)
    print(f"  Reduced primitive positive-definite forms (Gauss reduction): h = {h}")
    for i, f in enumerate(rf):
        print(f"    class {i}: {f}")
    gtype, gen, mapping, table = group_structure(D, rf, idx)
    print(f"  Class group multiplication table (rows/cols indexed as above):")
    for i in range(h):
        print(f"    {i}: {table[i]}")
    if gtype == "C4":
        print(f"  => Cl(K) = C4, generator g = class {gen} = {rf[gen]}")
        print("     exponent map class -> k (class = g^k):",
              {i: mapping[i] for i in sorted(mapping)})
        # ramified classes
        rams = sorted(set(ix for p, typ, ix in data if typ == "ram"))
        print(f"     ramified prime class(es): {[ (rf[i], 'g^%d' % mapping[i]) for i in rams ]}")
    else:
        print(f"  => Cl(K) = C2 x C2, generators g1 = class {gen[0]} = {rf[gen[0]]}, "
              f"g2 = class {gen[1]} = {rf[gen[1]]}")
        print("     coordinate map class -> (u,v) (class = g1^u g2^v):",
              {i: mapping[i] for i in sorted(mapping)})
        rams = sorted(set(ix for p, typ, ix in data if typ == "ram"))
        print(f"     ramified prime class(es): {[ (rf[i], mapping[i]) for i in rams ]}")

    print(f"  Euler-product cut-off for primes: P = {P}")
    print(f"  Formula: P_K(s) = (w_K/(h_K zeta(2s))) * sum_chi L_K(s, chi) with w_K=2, h_K={h}")
    results = {}
    for s_int in [2, 3]:
        s = mp.mpf(s_int)
        if gtype == "C4":
            Ls = [L_C4(D, data, s, mapping, k) for k in range(4)]
            print(f"  s = {s_int}: L(chi_k), k=0,1,2,3 = "
                  + ", ".join(mp.nstr(z, 12) for z in Ls))
            print(f"           check Re/Im: L1 - L3 = {mp.nstr(Ls[1] - Ls[3], 3)} "
                  f"(both real because L(chi)=L(chi_bar))")
            sumL = sum(Ls)
            formula = (mp.mpf(2) / h) * sumL / mp.zeta(2 * s)
            # The sum over characters has real L values; keep the mp.mpf real value.
        else:
            Ls = []
            for a in range(2):
                for b in range(2):
                    Ls.append(L_C2C2(data, s, mapping, a, b))
            # order: (0,0), (0,1), (1,0), (1,1)
            labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
            print(f"  s = {s_int}: L(chi_{{a,b}}) for (a,b)={labels} = "
                  + ", ".join(mp.nstr(z, 12) for z in Ls))
            sumL = sum(Ls)
            formula = (mp.mpf(2) / h) * sumL / mp.zeta(2 * s)
        # Same formula, but replace the trivial-character Euler product by the exact
        # Dedekind zeta value zeta(s)L(s,chi_D), which removes the O(P^{1-s}) Euler
        # truncation error of the principal character.
        exact_zK = mp.zeta(s) * mp.dirichlet(s, chi_list(D))
        formula_exact = formula + (mp.mpf(2) / h) / mp.zeta(2 * s) * (exact_zK - Ls[0])
        print(f"           formula P_K({s_int}) [all Euler products] = {mp.nstr(formula, 14)}")
        print(f"           formula P_K({s_int}) [trivial char exact] = {mp.nstr(formula_exact, 14)}"
              f"  (shift = {mp.nstr(formula_exact - formula, 3)})")
        results[s_int] = (formula_exact, Ls, formula)
        for M in M_list:
            direct = prim_box(Q, s_int, M)
            diff_exact = direct - float(formula_exact)
            diff_euler = direct - float(formula)
            print(f"           box M={M:4d}: direct = {direct:.14f}   "
                  f"direct - exact = {diff_exact:+.3e}   direct - Euler = {diff_euler:+.3e}")
        print()

    if D == -84:
        print("  Genus-theory check for D = -84 = (-4)(21) = (-3)(28) = (-7)(12):")
        facs = [(-4, 21), (-3, 28), (-7, 12)]
        facts = {}
        for d1, d2 in facs:
            c1, c2 = chi_list(d1), chi_list(d2)
            for s_int in [2, 3]:
                val = mp.dirichlet(mp.mpf(s_int), c1) * mp.dirichlet(mp.mpf(s_int), c2)
                facts[(d1, d2, s_int)] = val
        for s_int in [2, 3]:
            s = mp.mpf(s_int)
            print(f"    s={s_int}:")
            for d1, d2 in facs:
                val = facts[(d1, d2, s_int)]
                print(f"      L(s,chi_{d1}) L(s,chi_{d2}) = {mp.nstr(val, 12)}")
            # match the three nontrivial Euler-product characters to the best products
            for label, Lv in zip(labels, results[s_int][1]):
                if label == (0, 0):
                    continue
                best = min(facs, key=lambda f: abs(Lv - facts[(f[0], f[1], s_int)]))
                diff = Lv - facts[(best[0], best[1], s_int)]
                print(f"      Euler char {label}: closest product "
                      f"L(chi_{best[0]})L(chi_{best[1]}), diff = {mp.nstr(diff, 3)}")
            gcdir = (mp.zeta(s) * mp.dirichlet(s, chi_list(-84))
                     + sum(facts[(d1, d2, s_int)] for d1, d2 in facs))
            genus_formula = (mp.mpf(2) / 4) * gcdir / mp.zeta(2 * s)
            print(f"      genus Dirichlet-product formula P_K({s_int}) = "
                  f"{mp.nstr(genus_formula, 14)}")
            print(f"      (compare with Euler-product formula above; "
                  f"diff = {mp.nstr(genus_formula - results[s_int][0], 3)})")
        print()
    return rf, idx, data, mapping, gtype, results


def residue_check(D, name, data, mapping, P, chi_D):
    print("=" * 76)
    print(f"Residue check from the character formula: {name}, D = {D}")
    target = 12 / (mp.pi * mp.sqrt(abs(D)))
    print(f"  prediction 12/(pi sqrt|D|) = {mp.nstr(target, 14)}")
    print("  s           (s-1)P_K(s)        L(chi_1)       L(chi_2)")
    vals = []
    for sval in ["1.05", "1.02", "1.01", "1.005", "1.001", "1.0001", "1.00001"]:
        s = mp.mpf(sval)
        zK = mp.zeta(s) * mp.dirichlet(s, chi_D)
        L1 = L_C4(D, data, s, mapping, 1)
        L2 = L_C4(D, data, s, mapping, 2)
        Pval = (mp.mpf(2) / 4) / mp.zeta(2 * s) * (zK + 2 * L1 + L2)
        f = (s - 1) * Pval
        vals.append((sval, f))
        print(f"  {sval:>8s}   {mp.nstr(f, 14):>16s}  {mp.nstr(L1, 12):>14s}  {mp.nstr(L2, 12):>14s}")
    # linear extrapolation to s=1 from the last two small-(s-1) points
    x1 = mp.mpf(vals[-2][0]) - 1
    f1 = vals[-2][1]
    x2 = mp.mpf(vals[-1][0]) - 1
    f2 = vals[-1][1]
    intercept = (x1 * f2 - x2 * f1) / (x1 - x2)
    print(f"  linear extrapolation of (s-1)P from the last two points to s=1:")
    print(f"    intercept = {mp.nstr(intercept, 14)};  "
          f"intercept - target = {mp.nstr(intercept - target, 3)}")
    print()


if __name__ == "__main__":
    t0 = time.time()
    fields = [
        (-56, "Q(sqrt(-14))", "O_K = Z[sqrt(-14)], N(a+b sqrt(-14)) = a^2 + 14 b^2",
         lambda a, b: a * a + 14 * b * b),
        (-39, "Q(sqrt(-39))", "O_K = Z[(1+sqrt(-39))/2], N(a+b eta) = a^2 + ab + 10 b^2",
         lambda a, b: a * a + a * b + 10 * b * b),
        (-84, "Q(sqrt(-21))", "O_K = Z[sqrt(-21)], N(a+b sqrt(-21)) = a^2 + 21 b^2",
         lambda a, b: a * a + 21 * b * b),
    ]
    M_list = [200, 400, 800, 1600]
    stored = {}
    for D, name, note, Q in fields:
        stored[D] = run_field(D, name, note, Q, P_CUTOFF, M_list)
        print(f"[time so far: {time.time() - t0:.1f}s]")
        print()

    # Residue checks (C4 fields)
    for D, name in [(-56, "Q(sqrt(-14))"), (-39, "Q(sqrt(-39))")]:
        rf, idx, data, mapping, gtype, results = stored[D]
        residue_check(D, name, data, mapping, P_CUTOFF, chi_list(D))
        print(f"[time so far: {time.time() - t0:.1f}s]")
        print()
