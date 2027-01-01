#!/usr/bin/env python3
"""
Round 19: number-field rational-scale theorem -- extra fields, exact special
values/residues, and non-cancellation tests.

Fields: imaginary quadratic D = -15,-20,-23,-31,-39,-47,-71,-120;
        real quadratic      D = 5,8,12,40.
All computations use PARI/GP via cypari2 (class groups, bnr characters, lfun).
Writes only stdout; caller redirects to output_round19_nf.txt.
~/lean is never touched.
"""
import os
import sys
import time
import mpmath as mp
import cypari2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pythagorean_zeta_round18_nfscale as nf18  # noqa: E402

p = cypari2.Pari()
p.set_real_precision(60)
mp.mp.dps = 50

FIELDS = [
    dict(D=-15, poly='x^2-x+4',   kind='imag', w=2),
    dict(D=-20, poly='x^2+5',     kind='imag', w=2),
    dict(D=-23, poly='x^2-x+6',   kind='imag', w=2),
    dict(D=-31, poly='x^2-x+8',   kind='imag', w=2),
    dict(D=-39, poly='x^2-x+10',  kind='imag', w=2),
    dict(D=-47, poly='x^2-x+12',  kind='imag', w=2),
    dict(D=-71, poly='x^2-x+18',  kind='imag', w=2),
    dict(D=-120,poly='x^2+30',    kind='imag', w=2),
    dict(D=5,   poly='x^2-x-1',   kind='real', w=2),
    dict(D=8,   poly='x^2-2',     kind='real', w=2),
    dict(D=12,  poly='x^2-3',     kind='real', w=2),
    dict(D=40,  poly='x^2-10',    kind='real', w=2),
]

# Regulators of the real quadratic fields (fundamental unit > 1).
REAL_R = {
    5: float(mp.log((1 + mp.sqrt(5)) / 2)),
    8: float(mp.log(1 + mp.sqrt(2))),
    12: float(mp.log(2 + mp.sqrt(3))),
    40: float(mp.log(3 + mp.sqrt(10))),
}


def cplx(z):
    s = str(z).replace('*I', 'j').replace('I', 'j').replace(' ', '')
    return complex(s)


def pari_cplx(z):
    z = complex(z)
    return p(f'({z.real:.20g})+I*({z.imag:.20g})')


def field_data(field):
    D = field['D']
    pol = field['poly']
    bnf = p(f'bnfinit({pol},1)')
    h = int(bnf[7][0][0])
    cyc = [int(x) for x in bnf[7][0][1]] if h > 1 else []
    bnr = p.bnrinit(bnf, 1)
    allch = p.bnrchar(bnr, p('vector(0)'))
    if h == 1:
        exps = [()]
    else:
        exps = [tuple(int(x) for x in ch) for ch in allch]
    idx = {e: i for i, e in enumerate(exps)}
    assert len(exps) == h, (D, h, exps, cyc)
    Ls = [p.lfuncreate([bnr, ch]) for ch in allch]
    return dict(D=D, h=h, cyc=cyc, exps=exps, idx=idx, Ls=Ls, bnf=bnf,
                kind=field['kind'], w=field['w'])


def sub_char_index(dat, a, b):
    if not dat['cyc']:
        return 0
    v = tuple((dat['exps'][a][t] - dat['exps'][b][t]) % dat['cyc'][t]
              for t in range(len(dat['cyc'])))
    return dat['idx'][v]


def lfun_value(L, z):
    return cplx(p.lfun(L, pari_cplx(z)))


def lfun_derivative(L, z):
    return cplx(p.lfun(L, pari_cplx(z), 1))


def formula_p0(dat, s, skip_trivial_at_quarter=False):
    """P_0(s) = (1/h^2) sum_{chi,psi} L(3s,psi)L(s,chi psi^{-1})/L(4s,chi).

    At s=1/4 the trivial character denominator L_K(4s,1)=zeta_K(4s)
    has a pole, so its reciprocal contributes 0; skip that term.
    """
    h = dat['h']
    Ls = dat['Ls']
    cyc = dat['cyc']
    triv = dat['idx'][tuple(0 for _ in cyc)] if cyc else 0
    acc = 0j
    for ci in range(h):
        if skip_trivial_at_quarter and ci == triv:
            continue
        num = 0j
        for pi in range(h):
            eta = sub_char_index(dat, ci, pi)
            num += lfun_value(Ls[pi], 3 * s) * lfun_value(Ls[eta], s)
        acc += num / lfun_value(Ls[ci], 4 * s)
    return acc / (h * h)


def kappa_value(field, h):
    D = field['D']
    w = field['w']
    if field['kind'] == 'imag':
        return 2 * mp.pi * h / (w * mp.sqrt(abs(D)))
    R = REAL_R[D]
    return 4 * h * mp.mpf(R) / (w * mp.sqrt(D))


def main_residues(dat, field):
    h = dat['h']
    Ls = dat['Ls']
    terms1 = []
    terms13 = []
    for i in range(h):
        terms1.append(lfun_value(Ls[i], 3.0) / lfun_value(Ls[i], 4.0))
        terms13.append(lfun_value(Ls[i], 1.0 / 3.0) /
                       lfun_value(Ls[i], 4.0 / 3.0))
    S1 = sum(terms1)
    S13 = sum(terms13)
    kap = kappa_value(field, h)
    R1 = complex(kap) * S1 / (h * h)
    R13 = complex(kap) * S13 / (3 * h * h)
    return float(kap), S1, S13, R1, R13, terms1, terms13


def first_zero_gammas(L, nzero=3, limit=25):
    z = p.lfunzeros(L, p(str(limit)))
    while len(z) < nzero and limit < 300:
        limit *= 2
        z = p.lfunzeros(L, p(str(limit)))
    return [float(z[j]) for j in range(min(nzero, len(z)))]


def scaled_zero_residues(dat, nzero=3, zero_tol=1e-6):
    h = dat['h']
    Ls = dat['Ls']
    uniq = {}
    for i in range(h):
        for g in first_zero_gammas(Ls[i], nzero=nzero):
            key = round(g, 5)
            if key not in uniq or g < uniq[key]:
                uniq[key] = g
    rows = []
    for key in sorted(uniq):
        gamma = uniq[key]
        rho = complex(0.5, gamma)
        s0 = rho / 4.0
        zero_chars = []
        for i in range(h):
            val = lfun_value(Ls[i], rho)
            if abs(val) < zero_tol:
                zero_chars.append((i, val))
        if not zero_chars:
            continue
        min_qhat = None
        sum_terms = 0j
        for ci, _ in zero_chars:
            qhat = 0j
            for pi in range(h):
                eta = sub_char_index(dat, ci, pi)
                qhat += lfun_value(Ls[pi], 3 * s0) * lfun_value(Ls[eta], s0)
            qhat /= h
            Lp = lfun_derivative(Ls[ci], rho)
            sum_terms += qhat / (4.0 * Lp)
            aq = abs(qhat)
            if min_qhat is None or aq < min_qhat:
                min_qhat = aq
        residue = sum_terms / h
        rows.append(dict(gamma=gamma, nzero=len(zero_chars),
                         min_qhat=min_qhat, residue=residue,
                         abs_res=abs(residue)))
    return rows


def exact_genus_values():
    """Exact L_K(1,chi) for genus characters, from Dirichlet L(1,chi_d)."""
    phi = (1 + mp.sqrt(5)) / 2
    logphi = mp.log(phi)
    log2 = mp.log(1 + mp.sqrt(2))
    log3 = mp.log(2 + mp.sqrt(3))
    log13 = mp.log((3 + mp.sqrt(13)) / 2)
    log40 = mp.log(3 + mp.sqrt(10))
    vals = {}
    # L(1, chi_d) for fundamental quadratic discriminants d.
    Lm3 = mp.pi / (3 * mp.sqrt(3))
    Lm4 = mp.pi / 4
    L5 = 2 * logphi / mp.sqrt(5)
    L8 = log2 / mp.sqrt(2)
    L12 = log3 / mp.sqrt(3)
    L13 = 2 * log13 / mp.sqrt(13)
    Lm15 = 2 * mp.pi / mp.sqrt(15)      # D=-15, h=2, w=2
    Lm24 = mp.pi / mp.sqrt(6)           # D=-24, h=2, w=2
    L40 = 4 * log40 / mp.sqrt(40)       # D=40, h=2
    vals[-15] = [
        ('(-3)*(5)', Lm3 * L5),
    ]
    vals[-20] = [
        ('(-4)*(5)', Lm4 * L5),
    ]
    vals[-39] = [
        ('(-3)*(13) [order 2]', Lm3 * L13),
    ]
    vals[-120] = [
        ('(-3)*(40)', Lm3 * L40),
        ('(5)*(-24)', L5 * Lm24),
        ('(-15)*(8)', Lm15 * L8),
    ]
    vals[40] = [
        ('(8)*(5)', L8 * L5),
    ]
    return vals


def main():
    t0 = time.time()
    print('=' * 84)
    print('Round 19: number-field rational-scale residues, special values, zeros')
    print('Fields: imag D=-15,-20,-23,-31,-39,-47,-71,-120; real D=5,8,12,40')
    print('=' * 84)

    data = {}
    print('\n[1] Class groups, regulators/residues, and kappa_K')
    print('  D      kind  poly          h  cyc        kappa_K')
    for field in FIELDS:
        dat = field_data(field)
        data[field['D']] = dat
        kap = kappa_value(field, dat['h'])
        print(f"  {field['D']:4d}  {field['kind']:4s}  {field['poly']:12s} "
              f"{dat['h']:2d}  {str(dat['cyc']):10s} {float(kap):.12f}")

    print('\n[2] Main residues R1 = Res_{s=1} P0, R13 = Res_{s=1/3} P0')
    print('  R1  = (kappa/h^2) * sum_chi L(3,chi)/L(4,chi)')
    print('  R13 = (kappa/(3 h^2)) * sum_chi L(1/3,chi)/L(4/3,chi)')
    print('  D      h   S1_re        R1            S13_re       R13')
    res_cache = {}
    for field in FIELDS:
        D = field['D']
        dat = data[D]
        kap, S1, S13, R1, R13, t1, t13 = main_residues(dat, field)
        res_cache[D] = (kap, S1, S13, R1, R13)
        print(f"  {D:4d}  {dat['h']:2d}  {S1.real:+.9f}  {R1.real:+.10f}  "
              f"{S13.real:+.9f}  {R13.real:+.10f}")

    print('\n[2b] Trivial vs nontrivial character contributions to S1 and S13')
    print('  D      h   S1_triv      S1_nontriv    S13_triv      S13_nontriv')
    for field in FIELDS:
        D = field['D']
        dat = data[D]
        kap, S1, S13, R1, R13, t1, t13 = main_residues(dat, field)
        triv = (dat['idx'][tuple(0 for _ in dat['cyc'])]
                if dat['cyc'] else 0)
        s1t = t1[triv].real
        s13t = t13[triv].real
        print(f"  {D:4d}  {dat['h']:2d}  {s1t:+.9f}   {S1.real-s1t:+.9f}   "
              f"{s13t:+.9f}   {S13.real-s13t:+.9f}")

    print('\n[3] Pole-limit checks: |(s-s0)P0(s)-R|/|R| at distance eps=1e-5')
    print('  D      relerr@1      relerr@1/3')
    for field in FIELDS:
        D = field['D']
        dat = data[D]
        kap, S1, S13, R1, R13 = res_cache[D]
        eps = 1e-5
        val1 = eps * formula_p0(dat, 1.0 + eps)
        val13 = eps * formula_p0(dat, 1.0 / 3.0 + eps)
        e1 = abs(val1 - R1) / max(1e-12, abs(R1))
        e13 = abs(val13 - R13) / max(1e-12, abs(R13))
        print(f"  {D:4d}  {e1:.3e}    {e13:.3e}")

    print('\n[4] Special values and limits of P0')
    print('  imag: P0(0)=-1/w=-1/2; real: P0(0)=0, slope=3 zeta_K\'(0)/(4h)')
    print('  D      P0(1e-4)              P0(-1e-4)            P0(0)_est    '
          'slope_est      exact_slope     P0(1/4)             P0(1/2)')
    for field in FIELDS:
        D = field['D']
        dat = data[D]
        eps = 1e-4
        vp = formula_p0(dat, eps).real
        vm = formula_p0(dat, -eps).real
        slope = (vp - vm) / (2 * eps)
        p0est = (vp + vm) / 2
        if field['kind'] == 'real':
            # zeta_K = L(.,trivial); derivative at 0
            triv = (dat['idx'][tuple(0 for _ in dat['cyc'])]
                    if dat['cyc'] else 0)
            zkp = lfun_derivative(dat['Ls'][triv], 0.0)
            ex_slope = (3.0 * zkp.real) / (4.0 * dat['h'])
        else:
            ex_slope = float('nan')
        v14 = formula_p0(dat, 0.25, skip_trivial_at_quarter=True).real
        v12 = formula_p0(dat, 0.5).real
        print(f"  {D:4d}  {vp:+.12e}   {vm:+.12e}   {p0est:+.10f}  "
              f"{slope:+.9f}   {ex_slope:+.9f}   "
              f"{v14:+.10e}   {v12:+.10e}")

    print('\n[5] Exact genus L_K(1,chi) values vs PARI lfun (50-digit mpmath)')
    exact = exact_genus_values()
    for D, lst in exact.items():
        dat = data[D]
        triv = (dat['idx'][tuple(0 for _ in dat['cyc'])]
                if dat['cyc'] else 0)
        vals = []
        for i in range(dat['h']):
            if i != triv:
                vals.append((i, lfun_value(dat['Ls'][i], 1.0)))
        # match each expected expression to closest PARI value
        print(f"  D={D} (h={dat['h']}):")
        for label, exval in lst:
            best = min(vals, key=lambda iv: abs(iv[1] - complex(exval)))
            diff = abs(best[1] - complex(exval))
            print(f"    {label:24s} exact={float(exval):.15f} "
                  f"pari[char {best[0]}]={best[1].real:.15f} diff={diff:.2e}")
        if D == -39:
            # the remaining order-4 conjugate pair, just print numerical values
            matched = {min(vals, key=lambda iv: abs(iv[1] - complex(ev)))[0]
                       for _, ev in lst}
            rem = [(i, v) for i, v in vals if i not in matched]
            for i, v in rem:
                print(f"    order-4 char {i}: L(1,chi)={v.real:+.15f}"
                      f"{v.imag:+.15f}i  |L|={abs(v):.15f}")

    print('\n[6] Scaled-zero residues of P0 at s=rho/4, first 3 zeros per character')
    print('  rho=1/2+i*gamma; n0 = # characters sharing the zero;')
    print('  min|Qhat| over sharing characters; |Res| in full character sum.')
    all_ok = True
    summary = []
    for field in FIELDS:
        D = field['D']
        dat = data[D]
        rows = scaled_zero_residues(dat, nzero=3)
        print(f"\n  D={D}, h={dat['h']}, cyc={dat['cyc']}: "
              f"{len(rows)} distinct zero(s) among first 3 per character")
        for row in rows:
            ok = row['abs_res'] > 1e-9
            all_ok = all_ok and ok
            if row['abs_res'] < 1e-8 or row['min_qhat'] < 1e-8:
                status = 'ZERO/CANCEL'
            else:
                status = 'NONZERO'
            print(f"    gamma={row['gamma']:10.6f} n0={row['nzero']:2d} "
                  f"min|Qhat|={row['min_qhat']:.4e} |Res|={row['abs_res']:.4e} "
                  f"Res=({row['residue'].real:+.4e}{row['residue'].imag:+.4e}i) "
                  f"[{status}]")
        if rows:
            summary.append((D, len(rows),
                            min(r['min_qhat'] for r in rows),
                            min(r['abs_res'] for r in rows)))
    print('\n  Summary (per field: #zeros tested, min|Qhat|, min|Res|):')
    for D, n, mq, mr in summary:
        print(f"    D={D:4d}: nzeros={n:2d}  min|Qhat|={mq:.4e}  min|Res|={mr:.4e}")
    print(f"\n  ALL tested scaled-zero residues nonzero: {all_ok}")

    print('\n' + '=' * 84)
    print(f'Done in {time.time()-t0:.2f} s.')
    print('=' * 84)


if __name__ == '__main__':
    main()
