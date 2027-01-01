#!/usr/bin/env python3
"""Round 31 mandatory audit: cross-check Tracks 1-4 and Lean projects."""
import json, math, re, subprocess, sys
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT/'experiments'
L = ROOT/'lean'
checks = []
def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': '+str(detail) if detail else ''), flush=True)

# 0. Required files
req = [
 'round31/weyl-bgs.md', 'round31/track3-gkp-loss.md', 'round31/track4-3aperture.md',
 'round31/baseline-audit.md', 'round31/lean-track2.md',
 'experiments/pythagorean_zeta_round31_weyl_bgs.py',
 'experiments/output_round31_weyl_bgs.txt',
 'experiments/round31_weyl_resonances.json',
 'experiments/pythagorean_zeta_round31_gkp_lossy.py',
 'experiments/output_round31_gkp_lossy.txt',
 'experiments/round31_cavity_3aperture_2d.py',
 'experiments/output_round31_cavity_3aperture_2d.txt',
 'lean/prove2me-bridge/Prove2meBridge/FiniteAbelianPoleCancellation.lean',
 'lean/berggren-zeta/BerggrenZeta/QuaternionX011.lean',
]
for f in req:
    check('exists '+f, (ROOT/f).exists())

# 1. Track 1: Weyl stability & BGS gaps
print('\n=== TRACK 1: Weyl stability & p=17,19,23 BGS gaps ===')
d = json.loads((EXP/'round31_weyl_resonances.json').read_text())
H = d['H3A']
acc = H['accepted_roots']; fails = H['stability_failures']
check('delta_AC = 0.828950928653832', abs(d['delta_AC'] - 0.8289509286538317) < 1e-12, d['delta_AC'])
check('51 accepted roots', len(acc) == 51 and H['n_accepted'] == 51)
check('all accepted |s48-s64| < 1e-6', all(r['d48_64'] < 1e-6 for r in acc),
      f"max={max(r['d48_64'] for r in acc):.3e}")
check('90 stability failures all >= 1e-6 and excluded',
      len(fails) == 90 and all(r['d48_64'] >= 1e-6 and not r['accepted'] for r in fails),
      f"min={min(r['d48_64'] for r in fails):.3e}")
check('149 inside candidates / 8 residual failures',
      H['n_inside_candidates'] == 149 and H['n_residual_failures'] == 8)
check('all stability failures have Im>50',
      all(r['N64'][1] > 50 for r in fails))
w = H['weyl_fits']['0.25']
check('Weyl [10,100] beta 0.996028', abs(w['10_100']['beta']-0.996028) < 1e-5)
check('Weyl complete stable [10,49] beta 1.502629',
      abs(w['10_49_avail']['beta']-1.502629) < 1e-5,
      w['10_49_avail']['beta'])
check('Weyl CI fields present', all('ci95_lo' in w[k] and 'ci95_hi' in w[k] for k in ['10_100','20_100','10_49_avail']))
DW = d['H3B']['Delta_p_winners']
check('p=17,19,23 gaps match reported values',
      abs(DW['17']-0.236423899)<1e-8 and abs(DW['19']-0.232305172)<1e-8 and abs(DW['23']-0.240242683)<1e-8,
      str(DW))
check('p=17,19,23 gaps in [0.2,0.25]', all(0.2 < DW[str(p)] < 0.25 for p in [17,19,23]))
check('runtime per prime p=17,19,23 present',
      all(str(p) in d['H3B'].get('runtime_per_prime_seconds',{}) for p in [17,19,23]))
out1 = (EXP/'output_round31_weyl_bgs.txt').read_text()
check('Track1 output reports 51 accepted / 90 stability failures',
      ('51' in out1 and '90' in out1) and ('stability' in out1.lower()))

# 2. Track 3: GKP confidence intervals & f14/f15 Hecke
print('\n=== TRACK 3: GKP CIs & f14/f15 ===')
out3 = (EXP/'output_round31_gkp_lossy.txt').read_text()
direct_pat = re.compile(r'^\s+(Grid|Envelope control|Ideal control)\s*\|\s*(0\.\d\d) \|\s*(0\.\d\d) \|\s*[0-9.]+\s*\|\s*[0-9.]+\s*\|\s*(Z2|A2|D4_unit|E8|Leech)\s*\|\s*(\d+)\s*\|\s*([0-9.eE+-]+)\s*\|\s*([0-9.eE+-]+)\s*\|\s*\[([0-9.eE+-]+),([0-9.eE+-]+)\]\s*\|', re.M)
drows = direct_pat.findall(out3)
check('75 direct-MC rows parsed with N=200000 each', len(drows) == 75 and 'N=200000 trajectories per point' in out3, len(drows))
ok_ci = True; bad_ci = []
for row in drows:
    p = float(row[5]); se = float(row[6]); lo = float(row[7]); hi = float(row[8])
    if not (lo <= p + 1e-15 and p <= hi + 1e-15 and lo < hi and se >= 0):
        ok_ci = False; bad_ci.append(row)
check('every direct-MC p lies in its Wilson CI and SE>=0', ok_ci, str(bad_ci[:2]))
is_pat = re.compile(r'^\s+(0\.\d\d) \|\s*(0\.\d\d) \|\s*(Z2|A2|D4_unit|E8|Leech)\s*\|\s*([0-9.]+)\s*\|\s*(\d+)\s*\|\s*([0-9.eE+-]+)\s*\|\s*([0-9.eE+-]+)\s*\|\s*\[([0-9.eE+-]+),([0-9.eE+-]+)\]\s*\|\s*(\d+)\s*\|', re.M)
irows = is_pat.findall(out3)
check('75 IS rows with N_IS=200000 and CI', len(irows) == 75, len(irows))
ok_ici = True
for row in irows:
    p=float(row[5]); se=float(row[6]); lo=float(row[7]); hi=float(row[8])
    if not (lo <= p + 1e-15 and p <= hi + 1e-15 and int(row[4]) == 200000 and int(row[9]) > 0):
        ok_ici = False
check('every IS p in CI, NIS=200000, ESS>0', ok_ici)
check('threshold gamma_10 = 0.025019 with 4-batch CI [0.024506,0.025553]',
      'gamma_(10x) = 0.025019' in out3 and '[0.024506,0.025553]' in out3)
check('E8 never reaches 10x advantage (max 1.6421)',
      '1.6421' in out3 and '6.5104' in out3 and 'no gamma >= 0 with ratio >= 10' in out3)
check('H3A verdict falsified for E8 reported',
      'H3A — the order-of-magnitude hypothesis is FALSIFIED for E8' in (ROOT/'round31/track3-gkp-loss.md').read_text())
check('f14 exact identity 6*f14 n<=30', 'Theta(Q14_0) - Theta(Q14_1) == 6*f14 for all 1<=n<=30: True' in out3)
check('f15 exact identity 4*f15 n<=30', 'Theta(Q15_0) - Theta(Q15_1) == 4*f15 for all 1<=n<=30: True' in out3)
check('f14/f15 Hecke 59 pairs 0 violations',
      out3.count('coprime pairs mn<=30 tested=59, violations=0 []') >= 2)
# independent eta product check for f14/f15 printed q^1..q^30
def eta4_coeffs(ks, N=30):
    poly=[0]*(N+1); poly[0]=1
    for k in ks:
        for n in range(1, N//k+1):
            kk=k*n
            new=poly[:]
            for i in range(N+1-kk):
                new[i+kk]-=poly[i]
            poly=new
    return [0]+poly[:N]
m14=re.search(r'f14\(tau\).*?\n\s*q\^1\.\.q\^30 = \[([^\]]+)\]', out3)
m15=re.search(r'f15\(tau\).*?\n\s*q\^1\.\.q\^30 = \[([^\]]+)\]', out3)
pf14=[int(x.strip()) for x in m14.group(1).split(',')] if m14 else []
pf15=[int(x.strip()) for x in m15.group(1).split(',')] if m15 else []
check('independent f14 eta product matches printed 30 coefficients',
      eta4_coeffs([1,2,7,14])[1:] == pf14)
check('independent f15 eta product matches printed 30 coefficients',
      eta4_coeffs([1,3,5,15])[1:] == pf15)
# Hecke multiplicativity independent on printed f14/f15
def hecke_ok(coefs):
    # coefs is list q^1..q^30 indexed n-1; check coprime and prime-square (p not dividing level depends; generic a(p^2)=a(p)^2-p^(k-1) with k=2 => a(p^2)=a(p)^2-p^? for level dividing p, conductor p: a(p^2)=a(p)^2)
    a={i+1:c for i,c in enumerate(coefs)}
    for m in range(1,31):
        for n in range(1,31):
            if m*n<=30 and math.gcd(m,n)==1:
                if a[m*n] != a[m]*a[n]: return False
    return True
check('independent Hecke multiplicativity f14 through n=30', hecke_ok(pf14))
check('independent Hecke multiplicativity f15 through n=30', hecke_ok(pf15))

# 3. Track 4: cavity passivity/energy & matched control parity
print('\n=== TRACK 4: 3-aperture cavity ===')
out4 = (EXP/'output_round31_cavity_3aperture_2d.txt').read_text()
check('parity assertions true', 'PARITY ASSERTIONS: 3-ap total width == matched single width == 17/60:' in out4 and 'True' in out4)
check('monotone energy decreasing both geometries',
      out4.count('monotone_decreasing=True') >= 2)
check('passivity: zero resonances with Im k>0',
      'PASSIVITY: N48 resonances with Im k>0 = 0; N36 = 0' in out4)
check('matched-width controls both 17/60',
      'total width = 0.283333333' in out4 and 'matched single aperture w_tot=17/60' in out4)
check('H4A falsification reported',
      'H4A is FALSIFIED as stated' in out4 or '-> FALSIFIED' in out4)
check('Round30 w_B=1/6 reproduction <1e-5',
      'PASS (<1e-5): YES' in out4 and '4.696e-13' in out4)

# 4. Lean dual build/axioms and forbidden tokens
print('\n=== LEAN DUAL BUILD / AXIOMS ===')
for rel in ['lean/prove2me-bridge/Prove2meBridge/FiniteAbelianPoleCancellation.lean',
             'lean/berggren-zeta/BerggrenZeta/QuaternionX011.lean']:
    txt=(ROOT/rel).read_text()
    bad=[pat for pat in ['sorry','admit','native_decide']
         if re.search(r'(?<![A-Za-z0-9_])'+pat+r'(?![A-Za-z0-9_])', txt)]
    check(rel+' no forbidden tokens', not bad, str(bad))
for proj in ['berggren-zeta','prove2me-bridge']:
    pdir=L/proj
    r=subprocess.run(['lake','build'], cwd=str(pdir), capture_output=True, text=True, timeout=900)
    last=(r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else (r.stderr or '')[-200:]
    check(f'{proj} lake build exit0', r.returncode==0, last)
    r=subprocess.run(['lake','env','lean','scripts/check_axioms.lean'], cwd=str(pdir),
                      capture_output=True, text=True, timeout=900)
    out=(r.stdout or '')+'\n'+(r.stderr or '')
    check(f'{proj} check_axioms exit0', r.returncode==0,
          out.strip().splitlines()[-1] if out.strip() else '')
    check(f'{proj} check_axioms no sorryAx/trustCompiler',
          'sorryAx' not in out and 'trustCompiler' not in out)
    check(f'{proj} check_axioms mentions standard axioms',
          'propext' in out and 'Quot.sound' in out)

# 5. ~/lean clean
r=subprocess.run(['git','-C','/home/raver1975/lean','status','--short'],
                  capture_output=True, text=True, timeout=60)
check('~/lean git status clean', r.returncode==0 and r.stdout.strip()=='', r.stdout.strip()[:200])

fails=[c for c in checks if not c[1]]
print('\nSUMMARY:', len(checks)-len(fails), 'passed,', len(fails), 'failed')
if fails: print('FAILED:', fails)
sys.exit(0 if not fails else 1)
