#!/usr/bin/env python3
"""Round 36 mandatory audit:
  Track 1: Dual Lean 4 build & axiom check (28 + 16 = 44 zero-sorry modules, standard axioms only)
  Track 2: B2 ~= C2 spinor consistency, GL4(Z) invariance, J8 ratios, Ikeda lambda_J8(2)=8640, 4-loop Leech gap=64
  Track 3: [[15,1,3]] 35*p^3 calibration, 48/48 soft<=hard (d=3,5), 8D/24D MacWilliams ceilings, 95% CIs
  Track 4: SL2xSL2 product gap p=5..13, Goursat, exact diagonal/single-factor nulls (<1e-10), Poisson OTOC null
  Track 5: Quench & Floquet unitarity (<1e-12), norm conservation (<1e-12), flat null parity, Bott quantization
"""
import json
import re
import subprocess
import sys
from pathlib import Path
import numpy as np

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
L = ROOT / 'lean'
checks = []


def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': ' + str(detail) if detail else ''), flush=True)


# 0. Required deliverables
print('=== 0. REQUIRED DELIVERABLES ===')
req = [
    'lean/berggren-zeta/BerggrenZeta/BrandtLevel15Commutativity.lean',
    'lean/berggren-zeta/BerggrenZeta/BrandtIharaRamanujanBridge.lean',
    'lean/prove2me-bridge/Prove2meBridge/MacWilliams24DCertificate.lean',
    'lean/prove2me-bridge/Prove2meBridge/BottIndexUnitaryInvariance.lean',
    'experiments/pythagorean_zeta_round36_genus4_hecke_ikeda.py',
    'experiments/output_round36_genus4_hecke_ikeda.txt',
    'experiments/pythagorean_zeta_round36_gkp_surface_magic.py',
    'experiments/output_round36_gkp_surface_magic.txt',
    'experiments/pythagorean_zeta_round36_product_otoc.py',
    'experiments/output_round36_product_otoc.txt',
    'experiments/round36_product_otoc.json',
    'experiments/round36_cavity_qed_floquet_quench.py',
    'experiments/output_round36_cavity_qed_floquet_quench.txt',
    'experiments/round36_cavity_qed_floquet_quench.json',
]
for f in req:
    check('exists ' + f, (ROOT / f).exists())

# 1. Track 2: B2 ~= C2, Genus-4 J8 & Ikeda, 4-loop Leech gap
print('\n=== 1. TRACK 2: B2 ~= C2 ROSETTA, GENUS-4 J8 / IKEDA, 4-LOOP LEECH GAP ===')
o2 = (EXP / 'output_round36_genus4_hecke_ikeda.txt').read_text()
check('H2A B2 ~= C2 / Sp4 Rosetta Bridge PASS (lam2=2784, lam3=107352)',
      'H2A PASS (lam2=2784, lam3=107352, B2 residue & C2/Sp4 spinor Euler factor exact): True' in o2)
check('H2B Genus-4 J8 all 6 ratios, GL4(Z), cosets=2295, lambda_J8(2)=8640 PASS',
      'H2B PASS (all 6 J8 ratios exact, GL4(Z) ok, cosets=2295, lambda_J8(2)=8640): True' in o2)
check('H2C 4-loop Leech gap min det(2T4)=64 vs rootful 4 (ratio 16)',
      '4-loop Leech minimum det(2T4) = 64 vs root-bearing Niemeier min = 4 (ratio = 16)' in o2)
check('H2C exact r_{Lambda24}^{(4)}(2*T_D4) = 33,836,074,272,000 & H2C PASS',
      '33,836,074,272,000' in o2 and 'H2C PASS: True' in o2)

# Independent Ikeda I_4(Delta) check: (tau(2)+2^6+2^5)*(tau(2)+2^7+2^4) == 8640
check('Independent Ikeda I_4(Delta) eigenvalue formula at p=2 equals 8640',
      (-24 + 64 + 32) * (-24 + 128 + 16) == 8640)

# 2. Track 3: Rotated Surface Code (d=3,5) & [[15,1,3]] Magic-State Distillation
print('\n=== 2. TRACK 3: GKP ROTATED SURFACE CODE (d=3,5) & [[15,1,3]] MAGIC DISTILLATION ===')
o3 = (EXP / 'output_round36_gkp_surface_magic.txt').read_text()
check('H3B-0 Analytical 35*p^3 calibration & 16-term MacWilliams dual PASS',
      'H3B-0 Calibration PASS (exact 35*p^3 low-noise limit & 16-term MacWilliams dual): True' in o3)
check('H3A Soft<=Hard holds 48/48 for d=3 and 48/48 for d=5',
      'H3A Soft<=Hard summary: d=3 48/48, d=5 48/48' in o3)
check('H3A Single-block Voronoi fidelity <= MacWilliams LP ceiling (E8 & Lambda24)',
      'H3A Single-block Voronoi fidelity <= MacWilliams LP ceiling: E8=True, Lambda24=True' in o3)
check('H3A Wilson 95% CIs reported across all 48 surface-code rows',
      len(re.findall(r'\[[0-9.eE+-]+,[0-9.eE+-]+\]', o3)) >= 110,
      len(re.findall(r'\[[0-9.eE+-]+,[0-9.eE+-]+\]', o3)))
check('H3B [[15,1,3]] soft post-selection drops Lambda24 at gamma=0.08 from 3 to 2 rounds',
      '0.08 Lambda24' in o3 and '3     2     4077.0' in o3)

# 3. Track 4: Product-Group SL2(F_p) x SL2(F_p) Super-Approximation & OTOC
print('\n=== 3. TRACK 4: PRODUCT-GROUP SL2 x SL2 GAP & FAURE-BAND OTOC ===')
d4 = json.loads((EXP / 'round36_product_otoc.json').read_text())
v4 = d4['verdicts']
check('H4A PASS overall', v4['H4A_pass'] is True)
check('H4A Goursat surjectivity True for all p in {5,7,11,13}', v4['H4A_all_goursat'] is True)
check('H4A diagonal-embedding null control < 1e-10 for all p',
      v4['H4A_all_diag_null_lt_1e_10'] is True,
      max(d4['H4A']['primes'][p]['diag_null_rho_err'] for p in ['5', '7', '11', '13']))
check('H4A single-factor null control < 1e-10 for all p',
      v4['H4A_all_sf_null_lt_1e_10'] is True,
      max(d4['H4A']['primes'][p]['single_factor_null_rho_err'] for p in ['5', '7', '11', '13']))
check('H4A Chebyshev stability |s32-s40| < 1e-6 for all p',
      v4['H4A_all_stable_lt_1e_6'] is True,
      max(d4['H4A']['primes'][p]['d32_40'] for p in ['5', '7', '11', '13']))
check('H4A uniform positive product gap min_Delta_prod > 0.13',
      v4['H4A_min_Delta_prod'] > 0.13, round(v4['H4A_min_Delta_prod'], 6))
check('H4B Poisson OTOC null control evaluated & honest negative verdict recorded',
      v4['H4B_genuine_lyapunov_over_poisson'] is False and
      d4['H4B']['sets']['W_AC_T100_band_N128']['max_abs_diff_obs_vs_pois'] < 0.05)

# 4. Track 5: Non-Equilibrium Quench & Floquet Topological 2D Cavity QED
print('\n=== 4. TRACK 5: NON-EQUILIBRIUM QUENCH & FLOQUET 2D CAVITY QED ===')
d5 = json.loads((EXP / 'round36_cavity_qed_floquet_quench.json').read_text())
a5 = d5['audit']
v5 = d5['verdicts']
check('Track5 quench & Floquet unitarity ||U^dag U - I|| < 1e-12 & norm < 1e-12',
      a5['unitarity_pass_lt_1e_12'] is True and
      a5['max_quench_unitarity_err'] < 1e-12 and
      a5['max_floquet_unitarity_err'] < 1e-12 and
      a5['max_norm_err'] < 1e-12,
      (a5['max_quench_unitarity_err'], a5['max_floquet_unitarity_err'], a5['max_norm_err']))
check('Track5 flat uniform-field null parity max|V_flat| < 1e-12',
      a5['flat_null_pass'] is True and a5['flat_V_real_max_abs'] < 1e-12,
      a5['flat_V_real_max_abs'])
check('Track5 dynamical Bott index quantized < 1e-6 across all 4 quench configs',
      all(d5['H5A'][c]['max_bott_quant_err'] < 1e-6 for c in ['3ap', 'single', 'flat', 'closed']),
      max(d5['H5A'][c]['max_bott_quant_err'] for c in ['3ap', 'single', 'flat', 'closed']))
check('Track5 H5A Loschmidt 3ap vs matched single < 5% (honest negative)',
      v5['H5A_3ap_specific_ge_5pct'] is False and v5['echo_diff_3ap_vs_single_pct'] < 5.0,
      round(v5['echo_diff_3ap_vs_single_pct'], 4))

# 5. Dual Lean 4 Build & Axiom Audit (44-Module Breakthrough Milestone!)
print('\n=== 5. DUAL LEAN 4 BUILD & AXIOM AUDIT (44-MODULE BREAKTHROUGH MILESTONE) ===')
new_lean = [
    'lean/berggren-zeta/BerggrenZeta/BrandtLevel15Commutativity.lean',
    'lean/berggren-zeta/BerggrenZeta/BrandtIharaRamanujanBridge.lean',
    'lean/prove2me-bridge/Prove2meBridge/MacWilliams24DCertificate.lean',
    'lean/prove2me-bridge/Prove2meBridge/BottIndexUnitaryInvariance.lean',
]
for rel in new_lean:
    txt = (ROOT / rel).read_text()
    bad = [pat for pat in ['sorry', 'admit', 'native_decide']
           if re.search(r'(?<![A-Za-z0-9_])' + pat + r'(?![A-Za-z0-9_])', txt)]
    has_axiom = bool(re.search(r'^\s*axiom\s+', txt, re.M))
    check(rel + ' zero sorry/admit/native_decide/axiom', (not bad) and (not has_axiom), str(bad))

bm = sorted((L / 'berggren-zeta' / 'BerggrenZeta').glob('*.lean'))
pm = sorted((L / 'prove2me-bridge' / 'Prove2meBridge').glob('*.lean'))
check('Lean module count milestone: 28 BerggrenZeta + 16 Prove2meBridge = 44 total',
      len(bm) == 28 and len(pm) == 16 and (len(bm) + len(pm) == 44),
      f'{len(bm)} + {len(pm)} = {len(bm) + len(pm)}')

for proj in ['berggren-zeta', 'prove2me-bridge']:
    pdir = L / proj
    r = subprocess.run(['lake', 'build'], cwd=str(pdir), capture_output=True, text=True, timeout=900)
    last = (r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else (r.stderr or '')[-200:]
    check(f'{proj} lake build exit 0', r.returncode == 0, last)
    r = subprocess.run(['lake', 'env', 'lean', 'scripts/check_axioms.lean'], cwd=str(pdir),
                       capture_output=True, text=True, timeout=900)
    out = (r.stdout or '') + '\n' + (r.stderr or '')
    check(f'{proj} check_axioms exit 0', r.returncode == 0,
          out.strip().splitlines()[-1] if out.strip() else '')
    check(f'{proj} check_axioms no sorryAx/trustCompiler',
          'sorryAx' not in out and 'trustCompiler' not in out)
    ax_sets = set()
    for ln in out.splitlines():
        m = re.search(r'depends on axioms: \[(.*)\]', ln)
        if m:
            ax_sets.update(a.strip() for a in m.group(1).split(',') if a.strip())
    std = {'propext', 'Classical.choice', 'Quot.sound'}
    check(f'{proj} check_axioms standard axioms only',
          bool(ax_sets) and ax_sets.issubset(std), sorted(ax_sets))

r_ro = subprocess.run(['git', '-C', '/home/raver1975/lean', 'status', '--short'],
                      capture_output=True, text=True)
check('/home/raver1975/lean read-only boundary clean',
      r_ro.returncode == 0 and r_ro.stdout.strip() == '')

passed = sum(1 for _, c, _ in checks if c)
total = len(checks)
print(f'\n=== ROUND 36 AUDIT SUMMARY: {passed}/{total} PASS ===', flush=True)
sys.exit(0 if passed == total else 1)
