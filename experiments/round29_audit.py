#!/usr/bin/env python3
"""Round 29 mandatory audit: cross-check Tracks 1-5, Prove2me bridge, and repo hygiene."""
import json, math, os, re, subprocess, sys, time
from fractions import Fraction
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
RND = ROOT / 'round29'
LEAN = ROOT / 'lean' / 'berggren-zeta'
checks = []

def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': ' + str(detail) if detail else ''), flush=True)

def read_exp(name): return (EXP / name).read_text()
def read_rnd(name): return (RND / name).read_text()

# 0. Required artifacts
required = [
    EXP/'pythagorean_zeta_round29_complex_ruelle.py', EXP/'output_round29_complex_ruelle.txt',
    EXP/'round29_resonance_table.json',
    EXP/'pythagorean_zeta_round29_e8_s24_d71.py', EXP/'output_round29_e8_s24_d71.txt',
    EXP/'round29_llm_turyn_hessian.py', EXP/'output_round29_llm_turyn_hessian.txt',
    EXP/'round29_acoustic_lossy_2d.py', EXP/'output_round29_acoustic_lossy_2d.txt',
    EXP/'berggren_n2_acoustic_tube.scad',
    LEAN/'BerggrenZeta'/'InducedJumpMap.lean', LEAN/'BerggrenZeta'/'E8HarmonicTower.lean',
    RND/'lean-track1.md', RND/'track2-complex-ruelle.md',
    RND/'track3-e8-s24-d71.md', RND/'track4-turyn-hessian.md',
    RND/'track5-acoustic-2d.md', RND/'baseline-audit.md',
    RND/'prove2me-mining.md', RND/'prove2me-lean-integration.md',
    RND/'prove2me-opportunities.md',
]
for f in required:
    check('exists ' + str(f.relative_to(ROOT)), f.exists())

# 1. Track 2: complex Ruelle resonance atlas
print('\n=== TRACK 2: complex Ruelle ===')
d = json.loads((EXP/'round29_resonance_table.json').read_text())
delta_vals = list(d['delta_AC_by_N'].values())
check('delta_AC N=24/32/40 agree to <1e-12',
      max(abs(v-0.828950928653832) for v in delta_vals) < 1e-12,
      delta_vals)
roots = d['H2A_p1_roots']
nonlead = [r for r in roots if r.get('inside_rect')]
ds = [r['d32_40'] for r in nonlead]
check('all 24 nonleading zeros have |s32-s40| < 1e-6',
      len(nonlead) == 24 and max(ds) < 1e-6,
      f'{len(nonlead)} roots, max={max(ds):.3e}')
check('N=24 strict 1e-8 across all N holds for 10/24 (not all)',
      sum(1 for r in nonlead if r.get('stable_1e8_all_N')) == 10)
rightmost = max(r['N40'][0] for r in nonlead if abs(r['N40'][1]) > 1e-5)
de = d['delta_AC_by_N']['40'] - rightmost
check('Delta_ess matches 0.355511067', abs(de - 0.355511067) < 5e-7 and abs(de - d['H2A_essential_gap']) < 1e-12, f'{de:.10f}')
# H2B family roots: principal dominates each p
byp = {}
for r in d['H2B_family_roots']:
    byp.setdefault(r['p'], []).append(r)
ok_princ = True; dps = {}
for p, rs in sorted(byp.items()):
    best = max(rs, key=lambda x: x['sigma1_re'])
    ok_princ &= (best['family'].startswith('principal') or best['family']=='principal')
    dps[p] = (best['family'], best['sigma1_re'], d['delta_AC_by_N']['40']-best['sigma1_re'])
check('principal family dominates for p=5,7,11,13', ok_princ, str(dps))
check('Delta_p (p=5..13) in [0.202,0.236]',
      all(0.202 <= v[2] <= 0.236 for v in dps.values()) and len(dps)==4,
      str({k: round(v[2],6) for k,v in dps.items()}))
check('Track2 conclusions H2A gap true, BGS false',
      d['conclusions'].get('H2A_positive_gap') is True and d['conclusions'].get('BGS_applicable') is False)
out2 = read_exp('output_round29_complex_ruelle.txt')
check('Track2 output reports max d32->40 1.48e-07 or equivalent',
      '1.48e-07' in out2 or '1.48e-7' in out2 or '1.480' in out2)

# 2. Track 3: E8 S24 Wronskian & D=-71 Hecke
print('\n=== TRACK 3: E8 S24 / D=-71 ===')
out3 = read_exp('output_round29_e8_s24_d71.txt')
# parse table rows: "   1 | c1 c2 | ..." under "All c_1, c_2"
rows = re.findall(r'^\s*([1-4])\s*\|\s+(-?\d+)\s*\|\s+(-?\d+)\s*\|', out3, re.M)
vals = {int(n): (int(c1), int(c2)) for n, c1, c2 in rows}
check('parsed c1/c2 shell rows 1..4', all(i in vals for i in (1,2,3,4)), str(vals))
if all(i in vals for i in (1,2,3,4)):
    det = vals[1][0]*vals[2][1] - vals[1][1]*vals[2][0]
    check('det[[c1(1),c1(2)],[c2(1),c2(2)]] = 18788413914270840913920000',
          det == 18788413914270840913920000, str(det))
check('H3A CONFIRMED in output', 'H3A CONFIRMED' in out3)
check('H3B CONFIRMED in output', 'H3B CONFIRMED' in out3)
check('D=-71 multiplicativity 0 violations', 'violations=0' in out3 and 'a(p^2)=a(p)^2-chi(p)' in out3)
# count violations=0 lines for forms
check('all three D=71 forms have 0 violations at p<=500',
      len(re.findall(r'form j=[123]: primes p<=500 checked=95, violations=0', out3)) == 3)

# 3. Track 4: uint24 codec independent roundtrip
print('\n=== TRACK 4: Turyn/uint24 codec ===')
out4 = read_exp('output_round29_llm_turyn_hessian.txt')
check('Track4 output: exhaustive bijection PASS', 'EXHAUSTIVE bijection PASS = True' in out4)
check('Track4 output: 50,000/50,000 exact roundtrip',
      '= 50000/50000, decode->encode exact = 50000/50000' in out4)
check('Track4 output: table size 85,900 bytes', '85900 bytes' in out4 or '85,900' in out4)
# import only functions, run 100 independent vectors
sys.path.insert(0, str(EXP))
import importlib.util
spec = importlib.util.spec_from_file_location('t4', str(EXP/'round29_llm_turyn_hessian.py'))
t4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t4)
tab = t4.build_codec_tables()
check('codec table bytes = 85900', t4.codec_table_bytes(tab) == 85900)
rng = __import__('numpy').random.default_rng(123456)
V = t4.sample_random_shell3(tab, 100, rng)
idx = t4.encode_many(V, tab['words'], tab['octad_m'], tab['dodecad_m'],
                      tab['msg_to_oct'], tab['msg_to_dod'], tab['triples'],
                      tab['triple_rank'], t4.OFF_B, t4.OFF_C, t4.OFF_D)
V2 = t4.decode_many(idx, tab['words'], tab['octad_m'], tab['dodecad_m'],
                     tab['triples'], t4.OFF_B, t4.OFF_C, t4.OFF_D)
idx2 = t4.encode_many(V2, tab['words'], tab['octad_m'], tab['dodecad_m'],
                       tab['msg_to_oct'], tab['msg_to_dod'], tab['triples'],
                       tab['triple_rank'], t4.OFF_B, t4.OFF_C, t4.OFF_D)
import numpy as np
check('independent 100-vector encode/decode exact and index range',
      bool(np.all(V2 == V)) and bool(np.all(idx2 == idx)) and bool(np.all((idx>=0)&(idx<16773120))))
# hybrid gain falsification parse
gains = [float(x) for x in re.findall(r'Leech_hybrid23 - Leech3_pure\s*=\s*\+([0-9.]+)', out4)]
check('hybrid shell2+3 gain < 0.1 dB for all listed settings',
      len(gains) >= 5 and max(gains) < 0.1, str(gains))

# 4. Track 5: TMM energy conservation + passivity + OpenSCAD
print('\n=== TRACK 5: acoustic TMM / OpenSCAD ===')
out5 = read_exp('output_round29_acoustic_lossy_2d.txt')
mloss = [float(x) for x in re.findall(r'lossless max\|R\+T-1\|\s*=\s*([0-9.eE+-]+)', out5)]
check('Track5 lossless max|R+T-1| < 1e-12 (N=2,3)',
      len(mloss) >= 2 and max(mloss) < 1e-12, str(mloss))
mact = [float(x) for x in re.findall(r'lossy max\(R\+T-1\)\s*=\s*([0-9.eE+-]+)', out5)]
check('Track5 lossy passive max(R+T-1) <= 0', len(mact) >= 2 and max(mact) <= 0, str(mact))
# Independent TMM check for optical N=2 layer fractions
fracs = [Fraction(1,5), Fraction(1,20), Fraction(1,12), Fraction(1,6), Fraction(1,10), Fraction(1,15), Fraction(1,3)]
check('N=2 fractions sum to 1', sum(fracs) == 1)
# materials alternate H L H L H L H (kept H, gap L)
nH, nL = 3.48, 1.45
def tmm_stack(fracs, w):
    # M_j = [[cos(k d), -i/n sin],[-i n sin, cos]], n0=ns=1, d = frac*Ltot, w=k0*Ltot
    M = np.array([[1+0j,0j],[0j,1+0j]])
    for j, fr in enumerate(fracs):
        nj = nH if j % 2 == 0 else nL
        kd = w * float(fr) * nj
        c, s = np.cos(kd), np.sin(kd)
        Mj = np.array([[c, -1j/nj*s],[-1j*nj*s, c]])
        M = M @ Mj
    S = M[0,0] + M[0,1] + M[1,0] + M[1,1]
    T = abs(2.0/S)**2
    R = abs((M[0,0] + M[0,1] - M[1,0] - M[1,1])/S)**2
    return R, T
ws = [0.1 + 0.37*i for i in range(200)]
errs = []
for w in ws:
    R, T = tmm_stack(fracs, w); errs.append(abs(R+T-1))
check('independent optical TMM N=2 max|R+T-1| < 1e-12', max(errs) < 1e-12, f'{max(errs):.3e}')
scad = (EXP/'berggren_n2_acoustic_tube.scad').read_text()
check('OpenSCAD contains layer lengths 60,15,25,50,30,20,100',
      all(str(v) in scad for v in [60,15,25,50,30,20,100]))
check('Track5 MC 0% center shift >5%', 'center shift>5% in 0.0%' in out5)

# 5. Lean build & axioms
print('\n=== LEAN BUILD / AXIOMS ===')
for name in ['InducedJumpMap.lean','E8HarmonicTower.lean']:
    p = LEAN/'BerggrenZeta'/name
    txt = p.read_text()
    bad = []
    for pat in ['sorry','admit','native_decide']:
        if re.search(r'(?<![A-Za-z0-9_])'+pat+r'(?![A-Za-z0-9_])', txt): bad.append(pat)
    check(name + ' no sorry/admit/native_decide', not bad, str(bad))
try:
    r = subprocess.run(['lake','build'], cwd=str(LEAN), capture_output=True, text=True, timeout=900)
    last = (r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else r.stderr[-300:]
    check('lake build exit 0', r.returncode == 0, last)
except Exception as e:
    check('lake build exit 0', False, str(e))
try:
    r = subprocess.run(['lake','env','lean','scripts/check_axioms.lean'], cwd=str(LEAN), capture_output=True, text=True, timeout=900)
    out = (r.stdout or '') + (r.stderr or '')
    check('check_axioms exit 0', r.returncode == 0, out.strip().splitlines()[-1] if out.strip() else '')
    # check no forbidden axiom names in output
    check('check_axioms output has no sorryAx/trustCompiler/other axioms',
          ('sorryAx' not in out) and ('trustCompiler' not in out) and ('Lean.ofReduceBool' not in out))
    check('check_axioms mentions standard axioms',
          ('propext' in out) and ('Quot.sound' in out))
except Exception as e:
    check('check_axioms exit 0', False, str(e))

# 6. Prove2me bridge build / axioms
print('\n=== PROVE2ME BRIDGE ===')
bridge = ROOT/'lean'/'prove2me-bridge'
check('prove2me-bridge exists', bridge.exists())
if bridge.exists():
    try:
        r = subprocess.run(['lake','build'], cwd=str(bridge), capture_output=True, text=True, timeout=900)
        last = (r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else r.stderr[-300:]
        check('prove2me-bridge lake build exit 0', r.returncode == 0, last)
    except Exception as e:
        check('prove2me-bridge lake build exit 0', False, str(e))
    try:
        r = subprocess.run(['lake','env','lean','scripts/check_axioms.lean'], cwd=str(bridge), capture_output=True, text=True, timeout=900)
        out = (r.stdout or '') + (r.stderr or '')
        check('prove2me-bridge check_axioms exit 0', r.returncode == 0, out.strip().splitlines()[-1] if out.strip() else '')
        check('prove2me-bridge axioms standard only',
              'sorryAx' not in out and 'Lean.ofReduceBool' not in out and 'propext' in out)
    except Exception as e:
        check('prove2me-bridge check_axioms exit 0', False, str(e))

# 7. ~/lean untouched
print('\n=== REPO HYGIENE ===')
try:
    r = subprocess.run(['git','-C','/home/raver1975/lean','status','--short'], capture_output=True, text=True, timeout=60)
    check('~/lean git status clean', r.returncode == 0 and r.stdout.strip() == '', r.stdout.strip()[:200])
except Exception as e:
    check('~/lean git status clean', False, str(e))

fails = [c for c in checks if not c[1]]
print('\nSUMMARY:', len(checks)-len(fails), 'passed,', len(fails), 'failed')
if fails:
    print('FAILED:', fails)
sys.exit(0 if not fails else 1)
