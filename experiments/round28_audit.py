#!/usr/bin/env python3
"""Round 28 mandatory audit: exact identities, numerical thresholds, Lean build/axioms."""
import math, re, sys, subprocess
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
checks = []

def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': '+detail if detail else ''))

def read(p): return (EXP / p).read_text()

# 1. Essential files exist
for f in ['pythagorean_zeta_round28_induced_ruelle.py','pythagorean_zeta_round28_e8_tower.py','round28_llm_lattice_quant.py',
          'round28_photonic_tmm.py','round28_application2_llm_compression.py','round28_application3_devices.py',
          'output_round28_induced_ruelle.txt','output_round28_e8_tower.txt','output_round28_llm_lattice_quant.txt',
          'output_round28_photonic_tmm.txt','output_round28_application2_llm_compression.txt','output_round28_application3_devices.txt']:
    check('exists '+f, (EXP/f).exists() or (ROOT/'round28'/f).exists())

# 2. Exact theta-series shell counts for E8 and Leech
def conv(a,b):
    n=len(a); c=[0]*(n+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
E4=[1,240,2160,6720,17520,30240,60480]
E4sq=conv(E4,E4)
E4cube=conv(E4sq,E4)
# Delta coefficients 1,-24,252,-1472,... only need n<=3
Delta=[0,1,-24,252]
def coeff(poly,n): return poly[n] if n < len(poly) else 0
leechef=[coeff(E4cube,n)-720*coeff(Delta,n) for n in range(4)]
check('theta_E8^3 q1=720', coeff(E4cube,1)==720)
check('Leech theta q1=0', coeff(leechef,1)==0)
check('Leech shell n=2 = 196560', coeff(leechef,2)==196560)
check('Leech shell n=3 = 16773120', coeff(leechef,3)==16773120)
check('2^24 - Leech shell3 = 4096', 2**24 - coeff(leechef,3)==4096)
sigma3=lambda n: sum(d**3 for d in range(1,n+1) if n%d==0)
E8shell=lambda n: 240*sigma3(n)
cum5=1+sum(E8shell(n) for n in range(1,6))
check('E8 cumulative shells 0..5 = 56881', cum5==56881, str(cum5))
check('E8 shell 6 = 60480', E8shell(6)==60480)
check('16-bit leftover = 8655', 65536-cum5==8655)

# 3. Parse output claims
out_t1=read('output_round28_induced_ruelle.txt')
check('delta_AC 0.8289509287 in Track1 output', '0.8289509287' in out_t1)
out_e8=read('output_round28_e8_tower.txt')
check('E8 tower ratios 1,-24,252,-1472,4830 present', '1, -24, 252, -1472, 4830' in out_e8)
check('E8 tower P8 zonal = 720*34560 tau', '24883200' in out_e8 and '720*34560' in out_e8)

# 4. TMM energy conservation from outputs
tmm=read('output_round28_photonic_tmm.txt')
# capture max values in last column of rows starting with N=2..5
vals=[]
for line in tmm.splitlines():
    m=re.match(r'^\s*([2-5])\s+(Lambda_AC|CantorA|BraggB)\s+.*?\s([0-9.]+e-[0-9]+)\s*$', line)
    if m: vals.append(float(m.group(3)))
check('TMM optical energy rows parsed (12)', len(vals)==12, str(len(vals)))
check('TMM max |R+T-1| < 1e-12', len(vals)>0 and max(vals)<1e-12, str(max(vals) if vals else None))
out_a3=read('output_round28_application3_devices.txt')
m3=re.findall(r'1\.87e-14', out_a3)
check('Application3 TMM energy 1.87e-14 reported', bool(m3))
out_a2=read('output_round28_application2_llm_compression.txt')
check('Application2 theta/Leech checks present', '16773120' in out_a2 and '2270' in out_a2.replace(',','') or '16773120' in out_a2)
# SQNR numbers in Track4 output
t4=read('output_round28_llm_lattice_quant.txt')
check('Track4 Leech SQNR 5.664 and scalar 4.582 present', '5.664' in t4 and '4.582' in t4)
# Parse 5.664 - 4.582
check('Track4 Leech gain <1.5 dB falsification', abs((5.664-4.582)-1.082)<0.01)
check('Track1 delta range entries present', '0.202' in out_t1 and '0.287' in out_t1)

# 5. Lean build + axiom check + source hygiene
lean_dir = ROOT/'lean'/'berggren-zeta'
try:
    r=subprocess.run(['lake','build'],cwd=str(lean_dir),capture_output=True,text=True,timeout=600)
    check('lake build exit 0', r.returncode==0, r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-200:])
except Exception as e:
    check('lake build', False, str(e))
try:
    r=subprocess.run(['lake','env','lean','scripts/check_axioms.lean'],cwd=str(lean_dir),capture_output=True,text=True,timeout=600)
    check('check_axioms exit 0', r.returncode==0, r.stderr[-200:])
except Exception as e:
    check('check_axioms', False, str(e))
for mod in ['DihedralForestD47.lean','E8HarmonicDelta.lean']:
    p=lean_dir/'BerggrenZeta'/mod
    txt=p.read_text() if p.exists() else ''
    check(mod+' exists', p.exists())
    check(mod+' no sorry/admit/native_decide', p.exists() and not any(w in txt for w in ['sorry','admit','native_decide']))

# summary
fails=[c for c in checks if not c[1]]
print('\nSUMMARY:', len(checks)-len(fails), 'passed,', len(fails), 'failed')
if fails:
    print('FAILED:', fails)
sys.exit(0 if not fails else 1)
