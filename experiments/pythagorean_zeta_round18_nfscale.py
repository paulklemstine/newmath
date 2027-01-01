#!/usr/bin/env python3
"""
Round 18: number-field rational-scale theorem from the ideal-pair convolution.

Checks:
  1. Exact character transform of Q_k:
       Q_k(s) = zeta_k(3s) zeta_k(s)
       Q_k(s) = sum_l zeta_l(4s) P_{k-l}(s)
       Qhat(chi;s) = (1/h) sum_psi L(3s,psi) L(s, chi psi^{-1})
     coefficient by coefficient through norm 4096 for D=-20,-23,-47,-120,5,40.
  2. Exact character expression for P_0:
       P_0(s) = (1/h^2) sum_{chi,psi} L(3s,psi)L(s,chi psi^{-1})/L(4s,chi),
     compared at s=3 with the direct truncated coprime principal-ideal pair
     series from the round17 enumerator (positive tail-controlled difference).
  3. Main residues at s=1 and s=1/3 for all six fields, using PARI lfun.
  4. Non-cancellation at the first zeros rho=1/2+i*gamma of every class-group
     L-function L(s,chi): evaluate Qhat(chi;rho/4), form the full residue of
     P_0 at s=rho/4 (summing all characters sharing the zero), and record
     whether it is nonzero.

All writes are inside ~/newmath; ~/lean is never touched.
"""
import os
import sys
import math
import time
import mpmath as mp
import cypari2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pythagorean_zeta_round17_nf as nf17  # noqa: E402

p = cypari2.Pari()
NMAX = 4096
mp.mp.dps = 40

FIELDS = [
    dict(D=-20, poly='x^2+5', kind='imag', w=2),
    dict(D=-23, poly='x^2-x+6', kind='imag', w=2),
    dict(D=-47, poly='x^2-x+12', kind='imag', w=2),
    dict(D=-120, poly='x^2+30', kind='imag', w=2),
    dict(D=5, poly='x^2-x-1', kind='real', w=2, R=float(mp.log((1 + mp.sqrt(5)) / 2))),
    dict(D=40, poly='x^2-10', kind='real', w=2, R=float(mp.log(3 + mp.sqrt(10)))),
]


def cplx(z):
    """Convert a PARI real/complex scalar to Python complex."""
    s = str(z).replace('*I', 'j').replace('I', 'j').replace(' ', '')
    return complex(s)


def pari_cplx(z):
    """Build a PARI complex number from a Python complex number."""
    z = complex(z)
    return p(f'({z.real:.17g})+I*({z.imag:.17g})')


def field_data(field):
    """PARI bnf/bnr, class-group characters as exponent tuples, and L-data."""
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
    return dict(D=D, h=h, cyc=cyc, exps=exps, idx=idx, Ls=Ls, bnf=bnf)


def sub_char_index(dat, a, b):
    """Index of character a * b^{-1} in additive exponent coordinates."""
    if not dat['cyc']:
        return 0
    v = tuple((dat['exps'][a][t] - dat['exps'][b][t]) % dat['cyc'][t]
              for t in range(len(dat['cyc'])))
    return dat['idx'][v]


def lfun_value(L, z):
    return cplx(p.lfun(L, pari_cplx(z)))


def lfun_derivative(L, z):
    return cplx(p.lfun(L, pari_cplx(z), 1))


def check_fourier_coefficients(field, nmax=NMAX):
    """Verify Qhat(chi;s) = (1/h) sum_psi L(3s,psi)L(s,chi psi^{-1})."""
    D = field['D']
    res = nf17.build_field(D, nmax=nmax, do_hcf=False)
    cyc = res['cyc']
    h = res['h']
    chars = res['chars']
    rs = res['rs']
    zeta = res['zeta']
    Q = res['Q']
    Lcoef = res['Lcoef']
    if cyc:
        rs_idx = {tuple(r): i for i, r in enumerate(rs)}
    else:
        rs_idx = {(): 0}

    def sub_rs(a, b):
        if not cyc:
            return 0
        v = tuple((rs[a][t] - rs[b][t]) % cyc[t] for t in range(len(cyc)))
        return rs_idx[v]

    Mmax = 1
    while (Mmax + 1) ** 3 <= nmax:
        Mmax += 1
    max_err = 0.0
    for r in range(h):
        direct = [0j] * (nmax + 1)
        vals = chars[r]
        for n in range(1, nmax + 1):
            s = 0j
            for k in range(h):
                if Q[k][n]:
                    s += vals[k] * Q[k][n]
            direct[n] = s
        rhs = [0j] * (nmax + 1)
        for psi in range(h):
            for m in range(1, Mmax + 1):
                a = Lcoef[psi][m]
                if a == 0:
                    continue
                eta = sub_rs(r, psi)
                m3 = m ** 3
                for e in range(1, nmax // m3 + 1):
                    b = Lcoef[eta][e]
                    if b != 0:
                        rhs[m3 * e] += a * b
        for n in range(1, nmax + 1):
            err = abs(direct[n] - rhs[n] / h)
            if err > max_err:
                max_err = err
    return max_err, res


def direct_p0_from_res(res, s):
    P0 = res['P'][0]
    return sum(P0[n] / (n ** s) for n in range(1, len(P0)) if P0[n])


def formula_p0(dat, s):
    """P_0(s) = (1/h^2) sum_{chi,psi} L(3s,psi)L(s,chi psi^{-1})/L(4s,chi)."""
    h = dat['h']
    Ls = dat['Ls']
    acc = 0j
    for ci in range(h):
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
    return 4 * h * mp.mpf(field['R']) / (w * mp.sqrt(D))


def main_residues(dat, field):
    h = dat['h']
    Ls = dat['Ls']
    S1 = 0j
    S13 = 0j
    for i in range(h):
        S1 += lfun_value(Ls[i], 3.0) / lfun_value(Ls[i], 4.0)
        S13 += lfun_value(Ls[i], 1.0 / 3.0) / lfun_value(Ls[i], 4.0 / 3.0)
    kap = kappa_value(field, h)
    R1 = complex(kap) * S1 / (h * h)
    R13 = complex(kap) * S13 / (3 * h * h)
    return float(kap), complex(S1), complex(S13), R1, R13


def first_zero_gammas(L, nzero=2, limit=25):
    z = p.lfunzeros(L, p(str(limit)))
    while len(z) < nzero and limit < 200:
        limit *= 2
        z = p.lfunzeros(L, p(str(limit)))
    return [float(z[j]) for j in range(min(nzero, len(z)))]


def scaled_zero_residues(dat, nzero=2):
    """Find first zeros of all L(s,chi) and evaluate residues of P_0 at rho/4."""
    h = dat['h']
    Ls = dat['Ls']
    uniq = {}
    for i in range(h):
        for g in first_zero_gammas(Ls[i], nzero=nzero):
            uniq.setdefault(round(g, 5), g)
    rows = []
    for key in sorted(uniq):
        gamma = uniq[key]
        rho = complex(0.5, gamma)
        s0 = rho / 4.0
        zero_chars = []
        for i in range(h):
            val = lfun_value(Ls[i], rho)
            if abs(val) < 1e-6:
                zero_chars.append((i, val))
        min_qhat = None
        sum_terms = 0j
        for ci, _ in zero_chars:
            qhat = 0j
            for pi in range(h):
                eta = sub_char_index(dat, ci, pi)
                qhat += lfun_value(Ls[pi], 3 * s0) * lfun_value(Ls[eta], s0)
            qhat /= h
            Lp = lfun_derivative(Ls[ci], rho)
            term = qhat / (4.0 * Lp)
            sum_terms += term
            aq = abs(qhat)
            if min_qhat is None or aq < min_qhat:
                min_qhat = aq
        residue = sum_terms / h
        rows.append(dict(gamma=gamma, nzero=len(zero_chars),
                         min_qhat=min_qhat if min_qhat is not None else 0.0,
                         residue=residue, abs_res=abs(residue)))
    return rows


def main():
    t0 = time.time()
    print('=' * 80)
    print('Round 18: number-field rational-scale theorem from ideal-pair convolution')
    print(f'NMAX = {NMAX}; fields: ' + ', '.join(str(f['D']) for f in FIELDS))
    print('=' * 80)

    # 1-2. Coefficient Fourier transform, P_0(s) formula check, main residues.
    data_cache = {}
    res_cache = {}
    print('\n[1] Fourier transform of Q_k coefficient check through norm', NMAX)
    for field in FIELDS:
        D = field['D']
        err, res = check_fourier_coefficients(field, NMAX)
        res_cache[D] = res
        dat = field_data(field)
        data_cache[D] = dat
        print(f"  D={D:4d}: h={dat['h']}, cyc={dat['cyc']}, "
              f"max |Qhat_direct - (1/h) sum_psi L(3s)psi L(s)chi/psi| = {err:.2e}")

    print('\n[2] P_0(s) character formula vs direct truncated coprime principal ideals at s=3')
    for field in FIELDS:
        D = field['D']
        dat = data_cache[D]
        direct = direct_p0_from_res(res_cache[D], 3.0)
        formula = formula_p0(dat, 3.0).real
        print(f"  D={D:4d}: direct(trunc)={direct:.12f}  formula={formula:.12f}  "
              f"formula-direct={formula-direct:+.3e}")

    print('\n[3] Main residues of P_0 at s=1 and s=1/3')
    print('  (kappa_K = Res_{s=1} zeta_K(s); R1=Res_{s=1}P_0, R13=Res_{s=1/3}P_0)')
    for field in FIELDS:
        D = field['D']
        dat = data_cache[D]
        kap, S1, S13, R1, R13 = main_residues(dat, field)
        print(f"  D={D:4d}: h={dat['h']}, kappa={kap:.9f}, "
              f"S1={S1.real:+.9f}, R1={R1.real:+.9f}, "
              f"S13={S13.real:+.9f}, R13={R13.real:+.9f}")

    print('\n[4] Non-cancellation at first zeros: residues of P_0 at s=rho/4')
    print('  rho=1/2+i*gamma; n0 = number of class characters with L(rho,chi)=0;')
    print('  min|Qhat| = min |Qhat(chi;rho/4)| over those characters;')
    print('  |Res| = |Res_{s=rho/4} P_0(s)| in the full character sum.')
    all_ok = True
    for field in FIELDS:
        D = field['D']
        dat = data_cache[D]
        rows = scaled_zero_residues(dat, nzero=2)
        print(f"\n  D={D}, h={dat['h']}, cyc={dat['cyc']}: {len(rows)} distinct first zero(s)")
        for row in rows:
            ok = row['abs_res'] > 1e-8
            all_ok = all_ok and ok
            status = 'NONZERO' if ok else 'ZERO/CANCEL'
            print(f"    gamma={row['gamma']:9.5f} n0={row['nzero']:2d} "
                  f"min|Qhat|={row['min_qhat']:.4e} |Res|={row['abs_res']:.4e} "
                  f"Res=({row['residue'].real:+.4e}{row['residue'].imag:+.4e}i) "
                  f"[{status}]")
    print(f"\n  ALL scaled-zero residues nonzero: {all_ok}")

    print('\n' + '=' * 80)
    print(f'Done in {time.time()-t0:.2f} s.')
    print('=' * 80)


if __name__ == '__main__':
    main()
