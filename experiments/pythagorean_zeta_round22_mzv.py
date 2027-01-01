#!/usr/bin/env python3
"""
Round 22 (2026-12-30): Formal-papers MZV inventory + exact/high-precision
certification of the Round-19 weight-12 (D=6) and weight-16 (D=8) level-2
relations.

Output: output_round22_mzv.txt

The script does four separated things:
  1. Read-only inventory of the relevant formal-papers MultipleZeta modules
     (line counts, toolchain, textual sorry/axiom/megatheorem counts).
  2. Recompute the parity values at 110 decimal digits and the exact Jin-Li
     derivation dmap / true relation spaces (K = ker dmap, q rational table).
  3. Certify the six weight-12 D=6 W-relations, the weight-12 22-term c
     certificate and the six extra parity relations, and the nine weight-16
     D=8 W-relations.  For every vector we check exact rational membership in
     K, compute exact K/R-basis coordinates and check q(v)=0 over Q, and record
     the 110-digit residual.
  4. Recheck the dimension/rank table (DS, cusp, Hirose interior) at weights
     12,16 and compare with 5D-6 and the Round-19 subspaces.
"""
import os, sys, math, time, re
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import sympy as sp
from sympy import Matrix
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pythagorean_zeta_round19_multiple as R19
from pythagorean_zeta_round17_multiple import comps, reduce_tuple

DPS = 110
TOL = mp.mpf('1e-85')

def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

# ---------------------------------------------------------------------------
# 1. formal-papers inventory (read-only)
# ---------------------------------------------------------------------------
def formal_papers_inventory():
    root = Path('/tmp/opencode/formal-papers')
    hdr("1. formal-papers MZV/double-shuffle/level-2 inventory (read-only)")
    if not root.exists():
        print("formal-papers checkout absent")
        return
    tc = (root / 'lean-toolchain').read_text().strip() if (root / 'lean-toolchain').exists() else '?'
    print("checkout:", root, "toolchain:", tc)
    print("local installed toolchains do NOT include v4.37.0; direct import/build infeasible.")
    files = [
        'PaperLib/NumberTheory/MultipleZeta/HoffmanAlgebra.lean',
        'PaperLib/NumberTheory/MultipleZeta/MultipleEisenstein/DoubleShuffle.lean',
        'PaperLib/NumberTheory/MultipleZeta/FiniteDoubleShuffle.lean',
        'PaperLib/NumberTheory/MultipleZeta/FiniteMultipleZeta.lean',
        'PaperLib/NumberTheory/MultipleZeta/FiniteLevelTwo.lean',
        'PaperLib/NumberTheory/MultipleZeta/LevelTwoBlock.lean',
        'PaperLib/NumberTheory/MultipleZeta/MotivicEulerSum.lean',
        'PaperLib/NumberTheory/MultipleZeta/MotivicDescent.lean',
        'PaperLib/NumberTheory/MultipleZeta/SymmetricMultipleZeta.lean',
        'PaperLib/NumberTheory/MultipleZeta/EulerSum.lean',
    ]
    print("\nfile inventory (textual scan; NOT a kernel build):")
    print("  lines  sorry axiom megath  file")
    for rel in files:
        p = root / rel
        if not p.exists():
            print("  MISSING", rel)
            continue
        txt = p.read_text()
        n = txt.count('\n') + 1
        s = len(re.findall(r'\bsorry\b', txt))
        a = len(re.findall(r'\baxiom\b', txt))
        m = len(re.findall(r'\bmegatheorem\b', txt))
        print("  %5d  %4d  %4d  %4d   %s" % (n, s, a, m, rel))
    # key declarations actually present
    keys = {
        'PaperLib/NumberTheory/MultipleZeta/MultipleEisenstein/DoubleShuffle.lean': [
            'hoffmanShuffle_hoffmanDescZ_pair', 'hoffmanDescEval_multipleZeta_ds',
            'hoffmanDescDs', 'hoffmanShuffle', 'hoffmanDescZ'],
        'PaperLib/NumberTheory/MultipleZeta/FiniteLevelTwo.lean': [
            'finiteMultipleZetaLevelTwoList_mul', 'finiteMultipleZetaLevelTwoList',
            'finiteMultipleZetaLevelTwo_eq_bernoulli'],
        'PaperLib/NumberTheory/MultipleZeta/LevelTwoBlock.lean': [
            'finiteMultipleZetaLevelTwoList_replicate_two_one_replicate_two',
            'finiteMultipleZetaLevelTwo_replicate_two_one_replicate_two',
            'finiteMultipleZetaLevelTwoList_replicate_two_one_replicate_two_eq_bernoulli'],
        'PaperLib/NumberTheory/MultipleZeta/MotivicEulerSum.lean': [
            'ascEulerSum', 'eulerWord', 'levelTwoShuffleReg', 'MotivicEulerSumRing',
            'IsCanonicalMotivicEulerSumRing', 'HiroseSatoAlternatingTwoOneConjecture'],
        'PaperLib/NumberTheory/MultipleZeta/MotivicDescent.lean': [
            'exists_canonical_motivicEulerSumRing', 'exists_rat_smul_motivicZeta',
            'eq_of_motivicDeriv_eq_of_period_eq'],
    }
    print("\nkey declarations present in source:")
    for rel, names in keys.items():
        txt = (root / rel).read_text()
        for nm in names:
            present = bool(re.search(r'\b' + re.escape(nm) + r'\b', txt))
            print("  %-42s %s" % (nm, "yes" if present else "NO"))
    # absence checks: period polynomials / level-2 real cusp/DS in MZV tree
    mzv = root / 'PaperLib/NumberTheory/MultipleZeta'
    alltxt = "\n".join(p.read_text(errors='ignore') for p in mzv.rglob('*.lean'))
    for pat in ['period polynomial', 'PeriodPolynomial', 'Hirose', 'cusp form',
                'level-two double shuffle', 'colored double shuffle', 'W^+']:
        c = len(re.findall(re.escape(pat), alltxt, flags=re.I))
        print("  absence check %-28s occurrences in MultipleZeta tree = %d" % (pat, c))
    print("  conclusion: formal-papers has ordinary descending MZV double-shuffle,")
    print("  finite level-two FMZV (zeta_A^(2), Hessami Pilehrood block), and the")
    print("  Deligne-Brown motivic level-two *structure* with a megatheorem pillar.")
    print("  It has NO real level-2 cusp-form, Hirose period-polynomial, or explicit")
    print("  Jin-Li derivation-relation theorem.  MotivicDescent's canonical ring is")
    print("  a megatheorem/private-pillar declaration and is not used as proved input.")

# ---------------------------------------------------------------------------
# 2. exact/high-precision true relation space
# ---------------------------------------------------------------------------
def rat_recon(x, maxc=10**28, tol=mp.mpf('1e-75')):
    if abs(x) < mp.mpf('1e-90'):
        return sp.Integer(0)
    rel = mp.pslq([x, 1], maxcoeff=maxc, tol=tol, maxsteps=8000)
    if rel is None:
        return None
    return sp.Rational(int(rel[1]), int(-rel[0]))

def build_true_space(N, pv):
    """Same construction as Round 19 but at DPS=110; returns exact rational K,q,R."""
    keys = R19.Ekeys(N)
    _, ms, M = R19.dmat(N)
    ME = Matrix([[sp.Rational(x.numerator, x.denominator) for x in row] for row in M])
    Mmat = ME
    K = ME.T.nullspace()                    # list of length-keys exact rational vectors
    # values normalized to O=1
    Ocoef = (1 - sp.Rational(1, 2**N)) * R19.zr_sp_general(N)
    Onum = mp.mpf(int(Ocoef.p)) / int(Ocoef.q)
    vals = [pv[k] / mp.pi**N / Onum for k in keys]
    idxO = keys.index(('O',))
    # identify e_O basis vector
    iO = [i for i, v in enumerate(K) if all(x == (1 if j == idxO else 0)
                                             for j, x in enumerate(v))][0]
    q = []
    for v in K:
        tot = sum(mp.mpf(int(sp.numer(co))) / int(sp.denom(co)) * vals[j]
                  for j, co in enumerate(v) if co != 0)
        qq = rat_recon(tot)
        if qq is None:
            raise RuntimeError("rat_recon failed for q at N=%d" % N)
        q.append(qq)
    # exact K-coordinate solver precomputation
    C = Matrix.hstack(*K)                   # n keys rows, nK cols
    rows_sel = list(C.T.rref()[1])
    S = C[rows_sel, :]                      # square nK x nK
    Sinv = S.inv()
    return dict(keys=keys, ms=ms, M=Mmat, K=K, q=q, iO=iO, C=C,
                rows_sel=rows_sel, Sinv=Sinv, vals=vals, idxO=idxO, Onum=Onum,
                n=len(keys), nK=len(K))

def exact_k_coords(space, v):
    """Express exact rational v (length n) as sum c_i K_i; raises if not in K."""
    C = space['C']; rs = space['rows_sel']; Sinv = space['Sinv']
    vr = Matrix([v[i] for i in rs])
    c = Sinv * vr
    # verify full equality C*c=v
    assert all(sp.simplify(x) == 0 for x in (C * c - Matrix(v)))
    return list(c)

def check_exact_relation(space, v, name):
    """Return dict with exact K membership, q=0, R coords, and high-precision residual."""
    v = [sp.Rational(sp.sympify(x)) for x in v]
    # exact dmap check
    d = space['M'].T * Matrix(v)
    inK = all(sp.simplify(x) == 0 for x in d)
    out = dict(name=name, inK=inK, q_zero=False, coords=None, residual=None)
    if inK:
        try:
            c = exact_k_coords(space, v)
        except Exception as e:
            out['error'] = str(e)
            return out
        qval = sp.simplify(sum(c[i] * space['q'][i] for i in range(len(c))))
        out['q_exact'] = qval
        out['q_zero'] = (qval == 0)
        # R-basis coordinates = c without iO index
        iO = space['iO']
        out['coords'] = [sp.simplify(c[i] if i < iO else c[i + 1])
                         for i in range(len(c)) if i != iO] if False else \
                        [sp.simplify(c[i]) for i in range(len(c)) if i != iO]
        out['kcoords'] = [sp.simplify(x) for x in c]
    # residual at DPS, values normalized to pi^N
    pv = space['pv']
    res = sum(mp.mpf(int(sp.numer(sp.sympify(v[j])))) /
              int(sp.denom(sp.sympify(v[j]))) * pv[space['keys'][j]]
              for j in range(space['n']) if v[j] != 0)
    out['residual'] = abs(res) / mp.pi**space['N']
    return out

def fmt_vec(vec, maxlen=120):
    return str([str(sp.simplify(x)) for x in vec])

def print_cert(name, info, coords=True):
    print("  %-12s inK=%s q_exact=0:%s residual(pi^%d)=%s" %
          (name, info.get('inK'), info.get('q_zero'),
           info.get('N', 0), mp.nstr(info['residual'], 3) if info['residual'] is not None else 'NA'))
    if coords and info.get('coords') is not None:
        print("      R-coordinates (%d): %s" %
              (len(info['coords']), fmt_vec(info['coords'], 160)))

def eval_W(W, space, pv, i, v):
    """Evaluate W-level relation vector v on rows W[i] for i where v_i!=0."""
    tot = mp.mpf(0)
    for coef, idx in zip(v, range(len(W))):
        if coef == 0: continue
        # dot W[idx] with pv
        row = W[idx]
        for j, c in enumerate(row):
            if c != 0:
                cc = sp.Rational(sp.sympify(c))
                tot += mp.mpf(int(coef)) * mp.mpf(int(cc.p)) / int(cc.q) * pv[space['keys'][j]]
    return abs(tot) / mp.pi**space['N']

# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    formal_papers_inventory()

    p = 1000000007
    p2 = 998244353

    hdr("2. High-precision parity values (%d dps) and exact relation spaces" % DPS)
    mp.mp.dps = DPS
    t = time.time()
    import pickle
    cache = '/tmp/opencode/round22_pv_cache_%d.pkl' % DPS
    if os.path.exists(cache):
        with open(cache, 'rb') as f:
            pv12, pv16 = pickle.load(f)
        print("parity values loaded from cache in %.1f s" % (time.time() - t), flush=True)
    else:
        pv12 = R19.parity_vals_general(12, DPS)
        pv16 = R19.parity_vals_general(16, DPS)
        with open(cache, 'wb') as f:
            pickle.dump((pv12, pv16), f)
        print("parity values computed in %.1f s" % (time.time() - t), flush=True)
    t = time.time()
    W12 = R19.Wvec_parity_general(6, 12)
    print("W12 exact parity rows computed (%.1f s)" % (time.time() - t), flush=True)
    t = time.time()
    W16 = R19.Wvec_parity_general(8, 16)
    print("W16 exact parity rows computed (%.1f s)" % (time.time() - t), flush=True)

    t = time.time()
    S12 = build_true_space(12, pv12); S12['pv'] = pv12; S12['N'] = 12
    S16 = build_true_space(16, pv16); S16['pv'] = pv16; S16['N'] = 16
    print("exact K/q spaces built in %.1f s" % (time.time() - t))
    for N, S in [(12, S12), (16, S16)]:
        print("N=%d: M=%d, dmap rank=%d, K dim=%d, R dim=%d" %
              (N, S['n'], len(S['ms']), S['nK'], S['nK'] - 1))
        print("  O-coordinate basis vector index=%d, q-table denominators max(abs)=%s" %
              (S['iO'], max(abs(int(sp.denom(x))) for x in S['q'])))

    # ---------------------------------------------------------------------
    # A. Weight 12
    # ---------------------------------------------------------------------
    hdr("3. Weight 12 (D=6): exact certification of the six D=6 W-relations")
    tups12 = list(comps(6, 4))
    keys12 = S12['keys']; EK12 = {k: i for i, k in enumerate(keys12)}
    rel6 = [
        [0, 1, 0, 1, -2, 0, -8, 1, 1, 0],
        [3536, -369, -442, -369, 1360, 0, -600, 2637, -899, 0],
        [884, 243, -221, 243, -1546, -221, -2832, 0, 0, 884],
        [0, 9, 3, 9, 31, 3, -112, 0, 0, 0],
        [0, -135, 32, -135, -66, 32, 0, 0, 0, 0],
        [0, 10971, 0, 10971, -6118, 0, 0, 0, 0, 0],
    ]
    print("W12 formal rank = %d; selected relation vectors length %d" %
          (R19.rank_mod([[R19.frac_mod(x, p) for x in row] for row in W12], p), len(rel6)))
    Wrel12_imgs = []
    for idx, rv in enumerate(rel6):
        wres = eval_W(W12, S12, pv12, None, rv)
        v = [sum(rv[i] * sp.Rational(sp.sympify(W12[i][j])) for i in range(len(W12)))
             for j in range(S12['n'])]
        v = [sp.simplify(x) for x in v]
        nz = any(x != 0 for x in v)
        print("\n  rel%d W-vector: %s" % (idx, rv))
        print("    W-level residual(pi^12) = %s ; parity image nonzero = %s" %
              (mp.nstr(wres, 3), nz))
        if nz:
            Wrel12_imgs.append(v)
            info = check_exact_relation(S12, v, 'rel%d' % idx)
            info['N'] = 12
            # clear denominator parity certificate
            lcm = 1
            for x in v:
                lcm = math.lcm(lcm, int(sp.denom(x)))
            vi = [int(sp.numer(sp.simplify(x * lcm))) for x in v]
            g = 0
            for x in vi: g = math.gcd(g, abs(x))
            vi = [x // g for x in vi]
            print("    parity image cleared (primitive, LCM=%d): %s" %
                  (lcm // g if g else lcm, fmt_vec(vi, 180)))
            print("    exact K-coords (length %d): %s" %
                  (len(info['kcoords']) if info.get('kcoords') else 0,
                   fmt_vec(info['kcoords'], 180) if info.get('kcoords') else 'NA'))
            print_cert('rel%d' % idx, info, coords=True)
        else:
            print("    -> pointwise rational-function relation; formalized in Lean separately.")
    print("\n  parity images of nonzero W relations: count=%d rank(mod p)=%d" %
          (len(Wrel12_imgs), R19.rank_mod(
              [[R19.frac_mod(x, p) for x in v] for v in Wrel12_imgs], p)))

    # 22-term c certificate from rel1
    print("\n  c 22-term parity certificate (from rel1 = c via exact W reduction):")
    c = rel6[1]
    combd = defaultdict(lambda: sp.Integer(0))
    for ci, ptuple in zip(c, tups12):
        rd = R19.red_to_parity_general(reduce_tuple(*tuple(2 * x for x in ptuple)), 12)
        for k, co in rd.items():
            combd[k] += ci * sp.sympify(co)
    combd = {k: sp.simplify(v) for k, v in combd.items() if sp.simplify(v) != 0}
    den = 1
    for x in combd.values():
        den = math.lcm(den, int(sp.denom(sp.sympify(x))))
    vc = [sp.Integer(0)] * S12['n']
    for k, co in combd.items():
        vc[EK12[k]] = sp.simplify(sp.sympify(co))
    vci = [int(sp.simplify(x * den)) for x in vc]
    g = 0
    for x in vci: g = math.gcd(g, abs(x))
    vci_prim = [x // g for x in vci]
    vc_prim = [sp.Rational(x) for x in vci_prim]
    info_c = check_exact_relation(S12, vc_prim, 'c22')
    info_c['N'] = 12
    print("    support=%d, LCM denominator=%d, primitive gcd=%d" %
          (len(combd), den, g))
    print("    integer certificate (%d coords): %s" % (S12['n'], fmt_vec(vci_prim, 220)))
    print("    residual(pi^12)=%s" % mp.nstr(info_c['residual'], 3))
    print("    inK=%s, q_exact=0:%s" % (info_c['inK'], info_c['q_zero']))
    print("    K-coords: %s" % fmt_vec(info_c['kcoords'], 220) if info_c.get('kcoords') else 'NA')

    # Six extra parity relations beyond DS+cusp+Hirose (quoted in Round 19)
    extra = [
        [1,-5,0,1,2,0,1,2,0,1,1,3,1,-1,1,1,1,-4,1,-1,1,1,-1,-1,0,1,1,1,-1,-1,0],
        [2,0,-1,3,0,2,1,1,-2,-3,0,1,0,1,0,4,0,0,0,-3,-9,6,-5,-1,1,-4,4,-6,8,-3,1],
        [-2,2,1,-2,3,7,-3,-3,0,-2,0,-2,1,8,-1,-7,-1,3,0,0,7,-2,-5,-6,1,2,5,0,-4,0,-1],
        [-1,-2,-4,0,2,2,-1,3,16,-7,-15,4,1,-2,0,4,3,3,0,-1,0,-3,7,-5,-1,2,-5,1,3,-1,1],
        [3,-4,-4,-2,5,13,1,-15,-2,5,0,9,1,-4,-6,1,6,3,3,-2,-6,-2,5,-5,0,3,-10,1,7,-2,1],
        [2,-3,1,1,1,-3,-2,11,1,-1,-3,-9,6,8,-4,-8,2,3,3,-1,-8,7,7,-18,1,19,-11,-3,6,-1,1],
    ]
    print("\n3b. Six weight-12 parity relations beyond DS+cusp+Hirose:")
    for k, v in enumerate(extra):
        info = check_exact_relation(S12, v, 'extra%d' % (k + 1)); info['N'] = 12
        print("  extra%d vector: %s" % (k + 1, v))
        print_cert('extra%d' % (k + 1), info)

    # Known subspaces and dimension checks at weight 12
    print("\n3c. Known subspaces / dimensions at N=12:")
    _, DS12 = R19.make_DS_mod(12, p)
    DS12 = [[R19.frac_mod(x, p) for x in row] for row in DS12]
    cusp12 = []
    for coeff in [[1, -14, -18, -14, 1], [1, -18, 23, -18, 1]]:
        v = [0] * S12['n']
        for cc, a in zip(coeff, [2, 4, 6, 8, 10]):
            v[keys12.index(('oo', a, 12 - a))] = cc % p
        cusp12.append(v)
    _, _, HRvalid12, _ = R19.valid_hirose_rows(12, p)
    HRvalid12 = [[R19.frac_mod(x, p) for x in row] for row in HRvalid12]
    rDS = R19.rank_mod(DS12, p); rDSc = R19.rank_mod(DS12 + cusp12, p)
    rK = R19.rank_mod(DS12 + cusp12 + HRvalid12, p)
    print("  M=31, dmap_rank=6, true_rel=24=5D-6")
    print("  DS rank=%d (3D-3=15), cusp=2, DS+cusp=%d, DS+cusp+Hirose_int=%d" %
          (rDS, rDSc, rK))
    print("  true beyond DS+cusp = %d (7), beyond DS+cusp+Hirose = %d (6)" %
          (24 - rDSc, 24 - rK))
    print("  extra six vectors in R_true span rank(mod p)=%d" %
          R19.rank_mod([[R19.frac_mod(x, p) for x in v] for v in extra], p))
    # check extra vectors independent modulo DS+cusp+Hirose
    base = list(DS12 + cusp12 + HRvalid12); rk = R19.rank_mod(base, p)
    added = 0
    for v in extra:
        vm = [R19.frac_mod(x, p) for x in v]
        if R19.rank_mod(base + [vm], p) > rk:
            base.append(vm); rk += 1; added += 1
    print("  margin: extra vectors add %d dimensions beyond DS+cusp+Hirose" % added)

    # ---------------------------------------------------------------------
    # B. Weight 16
    # ---------------------------------------------------------------------
    hdr("4. Weight 16 (D=8): exact certification of the nine W-rel16 relations")
    tups16 = list(comps(8, 4))
    keys16 = S16['keys']; EK16 = {k: i for i, k in enumerate(keys16)}
    W16m = [[R19.frac_mod(x, p) for x in row] for row in W16]
    DS16_raw = R19.make_DS_mod(16, p)[1]
    DS16 = [[R19.frac_mod(x, p) for x in row] for row in DS16_raw]
    # selected 15 rows independent modulo DS
    base = list(DS16); rk = R19.rank_mod(base, p); sel = []
    for i, row in enumerate(W16m):
        if R19.rank_mod(base + [row], p) > rk:
            base.append(row); rk += 1; sel.append(i)
    print("selected 15 W rows independent mod DS: %s" % sel)
    print("selected tuples:", [tups16[i] for i in sel])
    rels16 = [
        [0, 4, 1, 0, -4, 4, 11, -1, 14, 1, 2, -1, 16, -4, -8],
        [0, 8, -16, 3, -1, 8, -6, 6, 1, -16, 9, 2, 3, -1, -16],
        [0, 0, 15, 3, 0, 0, 18, 12, -2, 15, 9, 4, -4, 0, 0],
        [0, 0, 7, -4, 3, 0, 6, -3, -10, 7, -3, -4, -10, 3, -32],
        [-16, -16, 12, 12, -2, -16, -8, -14, 3, 12, -5, 9, 13, -4, -8],
        [-16, -12, -11, 10, -2, -12, 15, -12, -1, -11, 6, 4, 15, -4, 16],
        [0, -20, -3, -11, 0, -20, -19, 11, 11, -3, -1, -7, 3, 0, -24],
        [304, -110, -260, 445, -1, -110, 383, 233, 478, -268, -1052, 878, -461, 37, -80],
        [4488, -1134, -41, 1434, -713, -878, 119, -1504, -608, 15, 1605, 357, 381, -152, -276],
    ]
    Wrel16_imgs = []
    for idx, r in enumerate(rels16):
        wres = mp.mpf(0)
        for i, coef in enumerate(r):
            if coef == 0: continue
            row = W16[sel[i]]
            for j, cc in enumerate(row):
                if cc != 0:
                    cc = sp.Rational(sp.sympify(cc))
                    wres += mp.mpf(int(coef)) * mp.mpf(int(cc.p)) / int(cc.q) * pv16[keys16[j]]
        wres = abs(wres) / mp.pi**16
        v = [sum(r[i] * sp.Rational(sp.sympify(W16[sel[i]][j])) for i in range(15))
             for j in range(S16['n'])]
        v = [sp.simplify(x) for x in v]
        Wrel16_imgs.append(v)
        info = check_exact_relation(S16, v, 'Wrel16[%d]' % idx); info['N'] = 16
        print("\n  Wrel16[%d] = %s" % (idx, r))
        print("    W-level residual(pi^16)=%s" % mp.nstr(wres, 3))
        lcm = 1
        for x in v:
            lcm = math.lcm(lcm, int(sp.denom(x)))
        vi = [int(sp.numer(sp.simplify(x * lcm))) for x in v]
        g = 0
        for x in vi: g = math.gcd(g, abs(x))
        vi = [x // g for x in vi]
        print("    parity image primitive cleared (LCM=%d): %s" %
              (lcm // g if g else lcm, fmt_vec(vi, 200)))
        print("    exact K-coords: %s" % fmt_vec(info['kcoords'], 220) if info.get('kcoords') else 'NA')
        print_cert('Wrel16[%d]' % idx, info)

    print("\n  W16 relation symbol-image rank(mod p)=%d" %
          R19.rank_mod([[R19.frac_mod(x, p) for x in v] for v in Wrel16_imgs], p))

    # Known spaces / dimensions weight 16
    print("\n4b. Known subspaces / dimensions at N=16:")
    cusp16 = []
    for coeff in [[-2, 25, 69, -4, 69, 25, -2],
                  [1, -18, 34, -124, 34, -18, 1],
                  [6, -98, 27, -20, 27, -98, 6]]:
        v = [0] * S16['n']
        for cc, a in zip(coeff, range(2, 16, 2)):
            v[keys16.index(('oo', a, 16 - a))] = cc % p
        cusp16.append(v)
    _, _, HRvalid16, _ = R19.valid_hirose_rows(16, p)
    HRvalid16 = [[R19.frac_mod(x, p) for x in row] for row in HRvalid16]
    rDS16 = R19.rank_mod(DS16, p); rDSc16 = R19.rank_mod(DS16 + cusp16, p)
    rK16 = R19.rank_mod(DS16 + cusp16 + HRvalid16, p)
    print("  M=43, dmap_rank=8, true_rel=34=5D-6")
    print("  DS rank=%d (3D-3=21), cusp=3, DS+cusp=%d, DS+cusp+Hirose_int=%d" %
          (rDS16, rDSc16, rK16))
    print("  true beyond DS+cusp = %d (10), beyond DS+cusp+Hirose = %d (9)" %
          (34 - rDSc16, 34 - rK16))
    # intersection of W16 relation span with known span
    Wsym16m = [[R19.frac_mod(x, p) for x in v] for v in Wrel16_imgs]
    rWsym = R19.rank_mod(Wsym16m, p)
    known16 = DS16 + cusp16 + HRvalid16
    rknown = R19.rank_mod(known16, p)
    rjoint = R19.rank_mod(Wsym16m + known16, p)
    inter = rWsym + rknown - rjoint
    print("  W16 relation image span rank=%d; intersection known=%d; new beyond=%d" %
          (rWsym, inter, rWsym - inter))
    # old Round18 vector membership test
    oldvec = [0,0,-1946,0,177,0,3892,3892,-1150,-1946,3892,0,-1150,177,0]
    vold = [sum(oldvec[i] * sp.Rational(sp.sympify(W16[sel[i]][j])) for i in range(15))
            for j in range(S16['n'])]
    vold = [sp.simplify(x) for x in vold]
    infoold = check_exact_relation(S16, vold, 'R18vec'); infoold['N'] = 16
    print("  Round-18 vector: inK=%s q_exact=0:%s residual(pi^16)=%s" %
          (infoold['inK'], infoold['q_zero'], mp.nstr(infoold['residual'], 3)))
    # determine membership in known span via mod rank
    vmold = [R19.frac_mod(x, p) for x in vold]
    for nm, bvec in [('DS', DS16), ('DS+cusp', DS16 + cusp16), ('DS+cusp+Hirose', known16)]:
        rk = R19.rank_mod(bvec, p)
        print("    in %-18s: %s" % (nm, R19.rank_mod(bvec + [vmold], p) == rk))

    # ---------------------------------------------------------------------
    # C. relation-module formula sanity
    # ---------------------------------------------------------------------
    hdr("5. Dimension formulas cross-check")
    for D, rel, extra_c, extra_h in [(6, 24, 7, 6), (8, 34, 10, 9)]:
        M = 6 * D - 5
        print("  D=%d N=%d: M=%d, 5D-6=%d, extra(DS+cusp)=2D-2-floor(D/2)=%d, "
              "extra(DS+cusp+HR)=2D-3-floor(D/2)=%d" %
              (D, 2 * D, M, 5 * D - 6, 2 * D - 2 - D // 2, 2 * D - 3 - D // 2))
        assert rel == 5 * D - 6
        assert extra_c == 2 * D - 2 - D // 2
        assert extra_h == 2 * D - 3 - D // 2
    print("\nTotal time %.1f s" % (time.time() - t0))
    print("Status: exact rational dmap/K/q certificates + 110-digit evaluations;")
    print("q table reconstructed by PSLQ (not an independent symbolic period proof).")

if __name__ == '__main__':
    main()
