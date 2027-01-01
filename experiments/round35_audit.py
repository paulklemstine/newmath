#!/usr/bin/env python3
"""Round 35 mandatory audit: Track 1 Lean (40-module milestone), Track 2 genus-4/3,
Track 3 12-mode Leech-GKP + Steane vs 24D LP ceiling, Track 4 SFF/NV + affine p=23,
Track 5 Hofstadter-Chern + Hubbard 2D cavity QED."""
import json
import math
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
L = ROOT / 'lean'
checks = []


def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': ' + str(detail) if detail else ''), flush=True)


def wilson_ci(k, n, z=1.959963984540054):
    ph = k / n
    denom = 1.0 + z * z / n
    center = (ph + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(ph * (1.0 - ph) / n + z * z / (4.0 * n * n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


# 0. Required deliverables
print('=== 0. REQUIRED DELIVERABLES ===')
req = [
    'round35/baseline-audit.md',
    'round35/lean-track1.md',
    'round35/track2-schottky-miyawaki.md',
    'experiments/round35_baseline_audit.py',
    'experiments/output_round35_baseline_audit.txt',
    'experiments/round35_baseline_audit.json',
    'experiments/pythagorean_zeta_round35_schottky_miyawaki.py',
    'experiments/output_round35_schottky_miyawaki.txt',
    'experiments/pythagorean_zeta_round35_leech_concat_qec.py',
    'experiments/output_round35_leech_concat_qec.txt',
    'experiments/pythagorean_zeta_round35_sff_affine.py',
    'experiments/output_round35_sff_affine.txt',
    'experiments/round35_sff_affine.json',
    'experiments/round35_cavity_qed_topological.py',
    'experiments/output_round35_cavity_qed_topological.txt',
    'experiments/round35_cavity_qed_topological.json',
    'lean/berggren-zeta/BerggrenZeta/SchottkyGenus4Gram.lean',
    'lean/berggren-zeta/BerggrenZeta/BrandtLevel14Commutativity.lean',
    'lean/prove2me-bridge/Prove2meBridge/MacWilliamsDualCertificate.lean',
]
for f in req:
    check('exists ' + f, (ROOT / f).exists())

# 1. Track 2: Genus-4 Schottky J8, GL4(Z) invariance, genus-3 Miyawaki & 3-loop Leech gap
print('\n=== 1. TRACK 2: GENUS-4 SCHOTTKY J8 & GENUS-3 MIYAWAKI / LEECH GAP ===')
o2 = (EXP / 'output_round35_schottky_miyawaki.txt').read_text()
check('H2A four required J8 ratios [1,-1,2,6] matched',
      'All four required ratios match [1,-1,2,6]: True' in o2)
check('H2A all six J8 ratios [1,-1,2,6,-12,40] matched',
      'All six ratios match [-1,2,6,-12,40]+D4: True' in o2)
check('H2A D4 difference 5160960 = 7257600 - 2096640',
      '7257600 | 2096640 | 5160960 | 1 | 1' in o2)
check('H2A g<=3 vanishing (33 matrices, 0 nonzero differences)',
      'total g=1..3 tested=33, nonzero differences=0' in o2)
check('H2A GL4(Z) invariance (16 random unimodular trials, 0 failures)',
      'GL4(Z) invariance summary: tested=16, failures=0' in o2 and 'FALSIFICATION: PASS' in o2)
check('H2B Miyawaki (Y12,X12,F12) exact match True',
      'Exact match with published Miyawaki table: True' in o2)
check('H2B pure F12 combination ratios 1, 18, 164 exact',
      'ratios at A3, A2+A1, A1^3 = 1, 18, 164 exactly.' in o2)
check('H2B 3-loop Leech spectral gap min det(2T3) = 32 (rep20=0, rep24=0, rep32>0)',
      'Leech minimum det(2T3) with r>0: 32 (rep20=0, rep24=0, rep32=805620816000>0)' in o2)
check('H2B root-bearing Niemeier min det(2T3) = 4, ratio = 8',
      'All root-bearing Niemeier lattices here attain det=4; Leech min is 32 = 8*4.' in o2)

# Independent GL4(Z) determinant invariance check in Python
import numpy as np
T_D4 = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]], dtype=np.int64)
U_ex = np.array([[0, 0, -1, 1], [0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]], dtype=np.int64)
det_U = round(float(np.linalg.det(U_ex)))
T_conj = U_ex.T @ T_D4 @ U_ex
det_T = round(float(np.linalg.det(T_D4)))
det_Tc = round(float(np.linalg.det(T_conj)))
check('Independent GL4(Z) check: det(T_D4)=4, det(U)=-1, det(U^T T_D4 U)=4, even diag',
      det_T == 4 and abs(det_U) == 1 and det_Tc == 4 and all(int(T_conj[i, i]) % 2 == 0 for i in range(4)),
      (det_T, det_U, det_Tc, [int(T_conj[i, i]) for i in range(4)]))

# 2. Track 3: 12-mode Leech-GKP + Steane vs 24D MacWilliams ceiling
print('\n=== 2. TRACK 3: 12-MODE LEECH-GKP + STEANE vs 24D MACWILLIAMS CEILING ===')
o3 = (EXP / 'output_round35_leech_concat_qec.txt').read_text()
check('Track3 Golay vs Fincke-Pohst decoder validation (mismatches=0 at 3 sigmas)',
      o3.count('mismatches=0') >= 3)
check('Track3 Leech shell-1 count = 196560',
      'Shell-1 enumeration (A coords, norm^2<=32.5): count = 196560' in o3)
check('Track3 N_SHOTS = 50000 (350000 inner blocks per point)',
      'Monte Carlo: N_SHOTS=50000 shots per point, 350000 inner blocks per point.' in o3)

# Parse soft<=hard table
soft_le_hard_lines = [ln for ln in o3.splitlines() if 'soft<=hard:' in ln]
check('Track3 soft<=hard evaluated on all 96 (Delta,gamma,nbar,lattice) points',
      len(soft_le_hard_lines) == 96, len(soft_le_hard_lines))
n_soft_le_hard_true = sum('soft<=hard: True' in ln for ln in soft_le_hard_lines)
check('Track3 soft<=hard holds at all 96/96 points',
      n_soft_le_hard_true == 96, f'{n_soft_le_hard_true}/96')

# Independently verify Wilson 95% CIs on sampled rows from [H3A-4]
ci_pat = re.compile(
    r'^\s*(0\.\d+)\s*\|\s*(0\.\d+)\s*\|\s*(0\.\d+)\s*\|\s*(A2|E8|Lambda24)\s*\|\s*'
    r'(\d+)\s+([0-9.eE+-]+)\s+\[([0-9.eE+-]+),([0-9.eE+-]+)\]\s*\|\s*'
    r'(\d+)\s+([0-9.eE+-]+)\s+\[([0-9.eE+-]+),([0-9.eE+-]+)\]\s*\|\s*'
    r'(\d+)\s+([0-9.eE+-]+)\s+\[([0-9.eE+-]+),([0-9.eE+-]+)\]'
)
in_h3a4 = False
h3a4_rows = 0
ci_ok = 0
for ln in o3.splitlines():
    if '[H3A-4]' in ln:
        in_h3a4 = True
        continue
    if '[H3A-5]' in ln:
        in_h3a4 = False
        continue
    if in_h3a4:
        m = ci_pat.match(ln)
        if m:
            h3a4_rows += 1
            k_any = int(m.group(13))
            p_any = float(m.group(14))
            lo_rep = float(m.group(15))
            hi_rep = float(m.group(16))
            lo_ex, hi_ex = wilson_ci(k_any, 50000)
            if abs(p_any - k_any / 50000) < 1e-6 and abs(lo_rep - lo_ex) <= max(1e-5, 0.02 * lo_ex) and abs(hi_rep - hi_ex) <= max(1e-5, 0.02 * hi_ex):
                ci_ok += 1
check('Track3 H3A-4 parsed all 96 rows and independently verified Wilson 95% CIs',
      h3a4_rows == 96 and ci_ok == 96, f'rows={h3a4_rows}, ci_ok={ci_ok}')

# Ceiling checks
check('Track3 ceiling self-test matches Round 33/34 F_LP at 4 benchmarks',
      o3.count('ceiling self-test dim=') == 4)
check('Track3 single-block E8 <= F_LP8 at all 32 points',
      'min (F_LP8 - F_single_E8)   = 1.060799e-03  >= 0: True' in o3)
check('Track3 single-block Lambda24 <= F_LP24 at all 32 points',
      'min (F_LP24 - F_single_L24) = 2.342129e-04  >= 0: True' in o3)
check('Track3 single-block literal kernel bounds hold (E8 & Lambda24)',
      'min (F_LP8_lit - F_single_E8)   = 1.112687e-03  >= 0: True' in o3 and
      'min (F_LP24_lit - F_single_L24) = 2.411370e-04  >= 0: True' in o3)
check('Track3 exact E8/Lambda24 crossover sigma* reported',
      'single  : sigma* = 0.215542' in o3 and 'soft_ANY: sigma* = 0.213614' in o3)

# 3. Track 4: SFF (ramp & plateau), number variance, and affine p=23
print('\n=== 3. TRACK 4: SFF RAMP/PLATEAU, NUMBER VARIANCE, AFFINE p=23 ===')
d4 = json.loads((EXP / 'round35_sff_affine.json').read_text())
o4 = (EXP / 'output_round35_sff_affine.txt').read_text()
v4 = d4['verdicts']
check('H4A W_AC N128 has >=120 levels (n=137)',
      v4['H4A_W_AC_n'] == 137 and v4['H4A_W_AC_at_least_120_levels'] is True)
check('H4A W_no_run T300 extended has >=120 levels (n=128)',
      v4['H4A_W_no_run_T300_extended_n'] == 128 and v4['H4A_W_no_run_extended_at_least_120_levels'] is True)
check('H4A W_no_run T300 leading band honest caveat (n=61 < 120)',
      v4['H4A_W_no_run_T300_band_n'] == 61 and v4['H4A_W_no_run_band_at_least_120_levels'] is False)

# Verify shuffled-Poisson null control in SFF JSON
sff_wac = d4['H4A']['sets']['W_AC_T100_band_N128']
sff_wnr = d4['H4A']['sets']['W_no_run_T300_extended_Re0.20']
check('H4A shuffled-spacing null plateau near 1 for W_AC and W_no_run_ext',
      0.75 <= sff_wac['sff']['plateau']['shuffle_mean'] <= 1.15 and 0.75 <= sff_wnr['sff']['plateau']['shuffle_mean'] <= 1.15,
      (round(sff_wac['sff']['plateau']['shuffle_mean'], 4), round(sff_wnr['sff']['plateau']['shuffle_mean'], 4)))
check('H4A ramp slopes & shuffle p-values present (no genuine GUE ramp established)',
      abs(v4['H4A_W_AC_ramp_slope'] - 0.07358130448496632) < 1e-12 and
      abs(v4['H4A_W_no_run_ext_ramp_slope'] - 0.09037919764395078) < 1e-12 and
      v4['H4A_W_AC_p_shuffle_ge_slope'] > 0.05 and v4['H4A_W_no_run_ext_p_shuffle_ge_slope'] > 0.05,
      (round(v4['H4A_W_AC_p_shuffle_ge_slope'], 3), round(v4['H4A_W_no_run_ext_p_shuffle_ge_slope'], 3)))
check('H4A number variance at L=10 far exceeds GOE/GUE (~0.57-0.90) due to finite-size/unfolding',
      v4['H4A_W_AC_nv_L10'] > 3.0 and v4['H4A_W_no_run_ext_nv_L10'] > 4.0,
      (round(v4['H4A_W_AC_nv_L10'], 4), round(v4['H4A_W_no_run_ext_nv_L10'], 4)))

check('H4B p=23 affine gap Delta_23 = 0.154832045569 > 0',
      v4['H4B_p23_positive'] is True and abs(v4['H4B_p23_Delta'] - 0.15483204556909425) < 1e-12)
check('H4B p=23 Chebyshev stability |s32 - s40| = 2.415e-15 < 1e-6, all N accepted',
      v4['H4B_p23_d32_40'] < 1e-6 and v4['H4B_p23_all_N_accepted'] is True,
      v4['H4B_p23_d32_40'])
check('H4B p=23 coboundary null control PASS (<1e-10, max|Delta|=0, max|lam-1|=5.77e-15)',
      v4['H4B_null_control_pass'] is True and v4['H4B_null_max_abs_Delta'] == 0.0 and v4['H4B_null_max_minres'] < 1e-10,
      v4['H4B_null_max_minres'])
check('H4B all gaps positive p=5..23, min=0.105806 at p=5',
      v4['H4B_all_gaps_positive_p5_to_23'] is True and v4['H4B_min_Delta_p'] == 5 and
      abs(v4['H4B_min_Delta_p_aff_p5_to_23'] - 0.1058061796222608) < 1e-12)

# 4. Track 5: Topological 2D Cavity QED (Hofstadter-Chern + Hubbard)
print('\n=== 4. TRACK 5: TOPOLOGICAL 2D CAVITY QED (HOFSTADTER-CHERN + HUBBARD) ===')
o5 = (EXP / 'output_round35_cavity_qed_topological.txt').read_text()
d5 = json.loads((EXP / 'round35_cavity_qed_topological.json').read_text())
for s in [
    'PASS Hermiticity                     : True',
    'PASS anti-Hermitian part             : True',
    'PASS Lindblad trace (<1e-14)        : True',
    'PASS clean Bott/twist validation     : True',
    'PASS flat uniform null parity        : True',
]:
    check('Track5 ' + s.strip(), s in o5)

# Check Bott & Kubo quantization from JSON/output
check('Track5 Phi=1/4 Bott & sigma_xy quantization < 1e-6 (actual <= 2.11e-15)',
      'max Bott quant residual = 2.109e-15; max sigma quant residual = 3.331e-16' in o5)
check('Track5 Phi=1/3 Bott & sigma_xy quantization < 1e-6 (actual <= 3.33e-15)',
      'max Bott quant residual = 3.331e-15; max sigma quant residual = 3.331e-16' in o5)
check('Track5 flat uniform null parity H_eff == H_hof to 3.12e-17',
      'flat_null_H_eff_vs_H_hof_max_abs                     = 3.122502e-17' in o5)
check('Track5 H5A honest NEGATIVE verdict for 3-aperture-specific gap modulation (<5% vs matched single)',
      '3ap vs matched single <5% for both fluxes: True' in o5 and
      'H5A verdict: NEGATIVE for 3-aperture-specific topological gap modulation' in o5)
check('Track5 H5B honest negative verdict + unrestricted HF metastability noted at Phi=1/3, U=4',
      'H5B verdict: NO 3-aperture-specific interaction effect established.' in o5 and
      'restricted HF is metastable there' in o5)
check('Track5 JSON loaded with expected top-level keys',
      isinstance(d5, dict) and len(d5) >= 4, list(d5.keys())[:8])

# 5. Dual Lean 4 Build & Axiom Audit (40-Module Milestone!)
print('\n=== 5. DUAL LEAN 4 BUILD & AXIOM AUDIT (40-MODULE MILESTONE) ===')
new_lean = [
    'lean/berggren-zeta/BerggrenZeta/SchottkyGenus4Gram.lean',
    'lean/berggren-zeta/BerggrenZeta/BrandtLevel14Commutativity.lean',
    'lean/prove2me-bridge/Prove2meBridge/MacWilliamsDualCertificate.lean',
]
for rel in new_lean:
    txt = (ROOT / rel).read_text()
    bad = [pat for pat in ['sorry', 'admit', 'native_decide']
           if re.search(r'(?<![A-Za-z0-9_])' + pat + r'(?![A-Za-z0-9_])', txt)]
    has_axiom = bool(re.search(r'^\s*axiom\s+', txt, re.M))
    check(rel + ' zero sorry/admit/native_decide/axiom', (not bad) and (not has_axiom), str(bad))

bm = sorted((L / 'berggren-zeta' / 'BerggrenZeta').glob('*.lean'))
pm = sorted((L / 'prove2me-bridge' / 'Prove2meBridge').glob('*.lean'))
check('Lean module count milestone: 26 BerggrenZeta + 14 Prove2meBridge = 40 total',
      len(bm) == 26 and len(pm) == 14 and (len(bm) + len(pm) == 40),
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
    # Parse all printed axiom sets
    ax_sets = set()
    for ln in out.splitlines():
        m = re.search(r'depends on axioms: \[(.*)\]', ln)
        if m:
            ax_sets.update(a.strip() for a in m.group(1).split(',') if a.strip())
    std = {'propext', 'Classical.choice', 'Quot.sound'}
    check(f'{proj} check_axioms standard axioms only',
          bool(ax_sets) and ax_sets.issubset(std), sorted(ax_sets))

# 6. Read-only boundary check on /home/raver1975/lean
r_ro = subprocess.run(['git', '-C', '/home/raver1975/lean', 'status', '--short'],
                      capture_output=True, text=True)
check('/home/raver1975/lean read-only boundary clean',
      r_ro.returncode == 0 and r_ro.stdout.strip() == '')

# Summary
passed = sum(1 for _, c, _ in checks if c)
total = len(checks)
print(f'\n=== ROUND 35 AUDIT SUMMARY: {passed}/{total} PASS ===', flush=True)
sys.exit(0 if passed == total else 1)
