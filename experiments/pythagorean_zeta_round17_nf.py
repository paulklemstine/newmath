#!/usr/bin/env python3
"""
Round 17: number-field ideal-class pair convolution and class-character inverse.

Tests, exactly at the level of truncated Dirichlet series (all ideals of norm <= NMAX):
  Q_k(s) = sum_{[M]=[N]=k} N(M)^(-3s) N(N)^(-s) = zeta_k(3s) zeta_k(s)
  P_k(s) = sum_{M,N coprime, [M]=[N]=k} N(M)^(-3s) N(N)^(-s)   (direct enumeration)
  Q_k(s) = sum_l zeta_l(4s) P_{k-l}(s)                           (exact check)
  Qhat(chi;s) = L_K(4s,chi) Phat(chi;s)                          (Fourier + division)
and recovers L_K(s,chi) coefficients from Q/P at fourth powers.

Also verifies explicit Hilbert class fields via PARI (relative degree h, abs degree 2h,
absolute discriminant D_K^h) for D = -20,-23,-47,-120.

Writes no files outside ~/newmath; ~/lean is only read by PARI indirectly? No, pure computation.
"""
import math
import cypari2
from sympy import primerange

p = cypari2.Pari()
NMAX = 4096


def quad_poly_y(D):
    # fundamental discriminant D (quadratic)
    if D % 4 == 1:
        c = -(D - 1) // 4
        return p(f'y^2 - y + ({c})')
    else:
        c = -D // 4
        return p(f'y^2 + ({c})')


def class_tables(cyc):
    """Enumerate class group elements as tuples; return elements, idx, add, sub, neg."""
    h = 1
    for c in cyc:
        h *= c
    if not cyc:
        elements = [()]
    else:
        elements = [()]
        for c in cyc:
            elements = [e + (a,) for e in elements for a in range(c)]
    idx = {e: i for i, e in enumerate(elements)}
    # group addition
    add = [[0] * h for _ in range(h)]
    for i, a in enumerate(elements):
        for j, b in enumerate(elements):
            c = tuple((a[t] + b[t]) % cyc[t] for t in range(len(cyc)))
            add[i][j] = idx[c]
    sub = [[add[i][j] for j in range(h)] for i in range(h)]  # placeholder
    neg = [0] * h
    for i, a in enumerate(elements):
        b = tuple((-a[t]) % cyc[t] for t in range(len(cyc)))
        neg[i] = idx[b]
    for i in range(h):
        for j in range(h):
            sub[i][j] = add[i][neg[j]]
    return elements, idx, add, sub, neg


def characters(cyc, elements):
    """List of characters as values chi_r(class) for each class index."""
    chars = []
    if not cyc:
        return [[1.0 + 0j]]
    # all r tuples
    rs = [()]
    for c in cyc:
        rs = [r + (a,) for r in rs for a in range(c)]
    for r in rs:
        vals = []
        for a in elements:
            ang = 0.0
            for t in range(len(cyc)):
                ang += 2.0 * math.pi * r[t] * a[t] / cyc[t]
            vals.append(complex(math.cos(ang), math.sin(ang)))
        chars.append(vals)
    return chars, rs


def build_field(D, nmax=NMAX, do_hcf=True):
    pol = quad_poly_y(D)
    bnf = p.bnfinit(pol, 1)
    clgp = bnf[7][0]
    h = int(clgp[0])
    cyc = [int(x) for x in clgp[1]]
    elements, idx, add, sub, neg = class_tables(cyc)
    assert len(elements) == h
    # character table
    if cyc:
        chars, rs = characters(cyc, elements)
    else:
        chars, rs = [[1.0 + 0j]], [()]
    # prime ideals up to nmax
    prime_ideals = []  # (norm, class_idx, id)
    pid = 0
    for q in primerange(2, nmax + 1):
        pis = p.idealprimedec(bnf, q)
        for pi in pis:
            norm = int(p.idealnorm(bnf, pi))
            if norm > nmax:
                continue
            v = p.bnfisprincipal(bnf, pi)[0]
            exps = [int(x) for x in v]
            tup = tuple(exps[t] % cyc[t] for t in range(len(cyc))) if cyc else ()
            cidx = idx[tup]
            prime_ideals.append((norm, cidx, pid))
            pid += 1
    # enumerate all ideals norm <= nmax as (norm, class_idx, support_bitmask)
    ideals = [(1, 0, 0)]
    for qnorm, cidx, qid in prime_ideals:
        snapshot = list(ideals)
        bit = 1 << qid
        for n0, c0, m0 in snapshot:
            qe = qnorm
            ce = cidx
            while n0 * qe <= nmax:
                ideals.append((n0 * qe, add[c0][ce] if h > 1 else 0, m0 | bit))
                qe *= qnorm
                ce = add[ce][cidx] if h > 1 else 0
    # partial zeta counts and L coefficients
    zeta = [[0] * (nmax + 1) for _ in range(h)]
    for n, ci, mask in ideals:
        zeta[ci][n] += 1
    Lcoef = []
    for ci_char in range(h):  # number of chars = h
        vals = chars[ci_char]
        arr = [0j] * (nmax + 1)
        for n in range(1, nmax + 1):
            s = 0j
            for k in range(h):
                if zeta[k][n]:
                    s += vals[k] * zeta[k][n]
            arr[n] = s
        Lcoef.append(arr)
    # Q_k = zeta_k(3s) zeta_k(s)
    Q = [[0] * (nmax + 1) for _ in range(h)]
    for k in range(h):
        zk = zeta[k]
        Qk = Q[k]
        d = 1
        while d * d * d <= nmax:
            zd = zk[d]
            if zd:
                d3 = d * d * d
                for e in range(1, nmax // d3 + 1):
                    ze = zk[e]
                    if ze:
                        Qk[d3 * e] += zd * ze
            d += 1
    # Direct P_k enumeration of coprime ideal pairs
    P = [[0] * (nmax + 1) for _ in range(h)]
    # M with N(M)^3 <= nmax
    Mmax = int(round(nmax ** (1.0 / 3.0)))
    while (Mmax + 1) ** 3 <= nmax:
        Mmax += 1
    while Mmax ** 3 > nmax:
        Mmax -= 1
    Ms = [t for t in ideals if t[0] <= Mmax]
    for nM, cM, maskM in Ms:
        wM = nM ** 3
        lim = nmax // wM
        for nN, cN, maskN in ideals:
            if nN > lim:
                continue
            if cN != cM:
                continue
            if maskM & maskN:
                continue
            P[cM][wM * nN] += 1
    # verify Q = sum_l zeta_l(4s) P_{k-l}
    R = [[0] * (nmax + 1) for _ in range(h)]
    d = 1
    while d ** 4 <= nmax:
        d4 = d ** 4
        for l in range(h):
            zl = zeta[l][d]
            if not zl:
                continue
            for m in range(h):
                k = add[l][m] if h > 1 else 0
                Pm = P[m]
                Rk = R[k]
                for e in range(1, nmax // d4 + 1):
                    if Pm[e]:
                        Rk[d4 * e] += zl * Pm[e]
        d += 1
    conv_ok = all(Q[k][n] == R[k][n] for k in range(h) for n in range(1, nmax + 1))
    # Fourier transforms Qhat, Phat and check Qhat = L(4s,chi) Phat, then divide
    divs = [[] for _ in range(nmax + 1)]
    for d in range(1, nmax + 1):
        for n in range(d, nmax + 1, d):
            divs[n].append(d)
    inv_results = []
    for r in range(h):
        vals = chars[r]
        Qhat = [0j] * (nmax + 1)
        Phat = [0j] * (nmax + 1)
        for n in range(1, nmax + 1):
            sq = 0j
            sp = 0j
            for k in range(h):
                v = vals[k]
                if Q[k][n]:
                    sq += v * Q[k][n]
                if P[k][n]:
                    sp += v * P[k][n]
            Qhat[n] = sq
            Phat[n] = sp
        # verify Qhat[n] = sum_{d^4|n} Lcoef[r][d] Phat[n/d^4]
        maxerr_conv = 0.0
        d4list = []
        d = 1
        while d ** 4 <= nmax:
            d4list.append((d ** 4, d))
            d += 1
        for n in range(1, nmax + 1):
            rhs = 0j
            for d4, d in d4list:
                if d4 > n:
                    break
                if n % d4 == 0:
                    rhs += Lcoef[r][d] * Phat[n // d4]
            maxerr_conv = max(maxerr_conv, abs(rhs - Qhat[n]))
        # Dirichlet inverse of Phat (Phat[1] should be 1)
        pinv = [0j] * (nmax + 1)
        pinv[1] = 1.0 / Phat[1]
        for n in range(2, nmax + 1):
            s = 0j
            for d in divs[n]:
                if d > 1:
                    s += Phat[d] * pinv[n // d]
            pinv[n] = -s / Phat[1]
        # g = Qhat * pinv
        g = [0j] * (nmax + 1)
        for n in range(1, nmax + 1):
            s = 0j
            for d in divs[n]:
                s += Qhat[d] * pinv[n // d]
            g[n] = s
        # checks against Lcoef at fourth powers
        M4 = int(round(nmax ** 0.25))
        while (M4 + 1) ** 4 <= nmax:
            M4 += 1
        while M4 ** 4 > nmax:
            M4 -= 1
        maxerr_L = 0.0
        for m in range(1, M4 + 1):
            maxerr_L = max(maxerr_L, abs(g[m ** 4] - Lcoef[r][m]))
        # non fourth-power residual
        isfourth = set(m ** 4 for m in range(1, M4 + 1))
        max_resid = 0.0
        for n in range(1, nmax + 1):
            if n not in isfourth:
                max_resid = max(max_resid, abs(g[n]))
        inv_results.append((r, maxerr_conv, maxerr_L, max_resid,
                            [g[m ** 4] for m in range(1, min(M4, 8) + 1)],
                            [Lcoef[r][m] for m in range(1, min(M4, 8) + 1)]))
    hcf = None
    if do_hcf and D < 0:
        bnr = p.bnrinit(bnf, 1)
        subgp = p('Mat(0)') if len(cyc) <= 1 else p(f'matrix({len(cyc)},0)')
        rel = p.bnrclassfield(bnr, subgp, 1)
        abs_ = p.bnrclassfield(bnr, subgp, 2)
        try:
            disc = int(p.nfdisc(abs_))
        except Exception:
            disc = None
        hcf = (p.poldegree(rel), p.poldegree(abs_), disc, D ** h)
    return {
        'D': D, 'h': h, 'cyc': cyc, 'chars': chars, 'rs': rs,
        'prime_ideals': len(prime_ideals), 'ideals': len(ideals),
        'conv_ok': conv_ok, 'inv_results': inv_results,
        'hcf': hcf, 'Lcoef': Lcoef,
        'zeta': zeta, 'Q': Q, 'P': P, 'R': R, 'ideals_list': ideals,
        'prime_ideals_list': prime_ideals,
    }


def main():
    fields = [-20, -23, -47, -120, 5, 40]
    for D in fields:
        print('=' * 78)
        res = build_field(D)
        print(f"D = {D}: h = {res['h']}, Cl cyclic factors = {res['cyc']}, "
              f"#prime ideals <= {NMAX}: {res['prime_ideals']}, #ideals: {res['ideals']}")
        print(f"Convolution Q_k == sum_l zeta_l(4s) P_(k-l) on all n <= {NMAX}: {res['conv_ok']}")
        for (r, ec, eL, er, gvals, Lvals) in res['inv_results']:
            print(f"  char #{r}: ||Qhat-L(4s)Phat||_inf={ec:.2e}  "
                  f"||g(m^4)-L(m)|| (m<=M4)={eL:.2e}  max non-4th-power residual={er:.2e}")
            # print first up to 8 values (real if imag tiny)
            def fmt(z):
                if abs(z.imag) < 1e-7:
                    return f"{z.real:.6f}"
                return f"{z.real:.4f}{z.imag:+.4f}i"
            print("    recovered L(m), m=1..8: " + ", ".join(fmt(z) for z in gvals))
            print("    direct    L(m), m=1..8: " + ", ".join(fmt(z) for z in Lvals))
        if res['hcf']:
            rdeg, adeg, disc, expdisc = res['hcf']
            print(f"  Hilbert class field: relative deg={rdeg} (h={res['h']}), "
                  f"absolute deg={adeg}, disc={disc}, D^h={expdisc}, unramified match={disc == expdisc}")
    print('=' * 78)
    print('Done. NMAX =', NMAX)


if __name__ == '__main__':
    main()
