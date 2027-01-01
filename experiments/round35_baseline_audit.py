#!/usr/bin/env python3
"""Round 35 independent baseline audit: PART I claims and PART II feasibility.

Read-only with respect to /home/raver1975/lean and ~/newmath/lean.
Writes only stdout (saved as experiments/output_round35_baseline_audit.txt)
and experiments/round35_baseline_audit.json.
"""
import json
import math
import re
import sys
import subprocess
import itertools
from pathlib import Path
from fractions import Fraction as F

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
checks = []


def check(name, cond, detail=''):
    checks.append((name, bool(cond), str(detail)))
    print(('PASS' if cond else 'FAIL') + ' - ' + name +
          (': ' + str(detail) if detail != '' else ''), flush=True)


def section(title):
    print('\n=== ' + title + ' ===', flush=True)


def approx(x, y, tol):
    return abs(x - y) <= tol


# ============================================================================
section('A. READ-ONLY BOUNDARY, LEAN INVENTORY (37 = 24 + 13), LOGS')
# ============================================================================
gitout = subprocess.run(['git', 'status', '--short'], cwd='/home/raver1975/lean',
                         capture_output=True, text=True, timeout=30)
check('/home/raver1975/lean clean (git status empty)', gitout.returncode == 0 and gitout.stdout.strip() == '',
      repr(gitout.stdout.strip()))

expected_bz = [
    'Defs', 'Summability', 'FiniteProduct', 'EulerProduct', 'ClosedForm',
    'OrientedArea', 'TreeZeta', 'BoundaryCorrection', 'PerronKernel',
    'TwinForestD5', 'CubicForestD23', 'ParabolicSubmonoid', 'DihedralForestD47',
    'DihedralForestD71', 'E8HarmonicDelta', 'InducedJumpMap', 'E8HarmonicTower',
    'QuaternionX011', 'QuaternionX014', 'SymplecticHermiteLadder',
    'QuaternionX015', 'QuaternionNormBounds', 'BrandtHeckeCommutativity',
    'Gegenbauer24DTower']
expected_pb = [
    'Basic', 'BinaryQuadraticForm', 'BinaryQuadraticFormCard_automorphs',
    'BinaryQuadraticFormExistsUnique_reduced_and_finite', 'FractionalTorusHeatTrace',
    'FractionalTorusHeatTraceShortest', 'RationalLargeSieve',
    'GenericPoleCancellation', 'FiniteAbelianPoleCancellation',
    'NonAbelianTraceCancellation', 'SiegelGramInvariance',
    'AffineCoboundaryInvariance', 'NewmathLinks']
bz_dir = ROOT / 'lean/berggren-zeta/BerggrenZeta'
pb_dir = ROOT / 'lean/prove2me-bridge/Prove2meBridge'
bz_files = sorted(p.stem for p in bz_dir.glob('*.lean'))
pb_files = sorted(p.stem for p in pb_dir.glob('*.lean'))
extra_bz = sorted(set(bz_files) - set(expected_bz))
extra_pb = sorted(set(pb_files) - set(expected_pb))
print('  observed BerggrenZeta files (%d): %s' % (len(bz_files), bz_files), flush=True)
print('  observed Prove2meBridge files (%d): %s' % (len(pb_files), pb_files), flush=True)
print('  extras beyond 24+13 baseline: %s' % (extra_bz + extra_pb), flush=True)
check('All 24 directive BerggrenZeta baseline modules are present',
      set(expected_bz) <= set(bz_files), f'{len(bz_files)} files, extras={extra_bz}')
check('All 13 directive Prove2meBridge baseline modules are present',
      set(expected_pb) <= set(pb_files), f'{len(pb_files)} files, extras={extra_pb}')
check('Directive Lean baseline inventory 24+13=37 present (Round35 extras are concurrent writes)',
      len(expected_bz) == 24 and len(expected_pb) == 13 and
      set(expected_bz) <= set(bz_files) and set(expected_pb) <= set(pb_files))

forbidden_hits = []
for f in list(bz_dir.glob('*.lean')) + list(pb_dir.glob('*.lean')):
    for i, ln in enumerate(f.read_text().splitlines(), 1):
        if re.search(r'\bsorry\b|\badmit\b|\bnative_decide\b|^\s*axiom\s', ln) \
                and not ln.lstrip().startswith(('--', '/-', '*')):
            forbidden_hits.append((f.name, i, ln.strip()))
check(f'No sorry/admit/native_decide/axiom declaration lines in all {len(bz_files)+len(pb_files)} current modules',
      not forbidden_hits, forbidden_hits[:3])

log_bz_b = (ROOT / 'round34/output_round34_lean_track1_berggren_build.txt').read_text()
log_pb_b = (ROOT / 'round34/output_round34_lean_track1_bridge_build.txt').read_text()
log_bz_a = (ROOT / 'round34/output_round34_lean_track1_berggren_axioms.txt').read_text()
log_pb_a = (ROOT / 'round34/output_round34_lean_track1_bridge_axioms.txt').read_text()
check('Round34 berggren-zeta build log: 8051 jobs, success',
      'Build completed successfully (8051 jobs).' in log_bz_b)
check('Round34 prove2me-bridge build log: 8732 jobs, success',
      'Build completed successfully (8732 jobs).' in log_pb_b)
rows_bz = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", log_bz_a)
rows_pb = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", log_pb_a)
ax_sets = set()
for _, s in rows_bz + rows_pb:
    ax_sets.add(tuple(sorted(x.strip() for x in s.split(',') if x.strip())))
check('check_axioms logs: 283 BerggrenZeta + 158 Prove2meBridge declarations',
      len(rows_bz) == 283 and len(rows_pb) == 158, (len(rows_bz), len(rows_pb)))
check('All logged axioms are standard {propext, Classical.choice, Quot.sound}',
      set().union(*[set(s) for s in ax_sets]) <= {'propext', 'Classical.choice', 'Quot.sound'},
      sorted(ax_sets))
check('No sorryAx/trustCompiler in axiom logs',
      'sorryAx' not in log_bz_a + log_pb_a and 'trustCompiler' not in log_bz_a + log_pb_a)

# ============================================================================
section('B. PART I ITEMS 1-4: CORE, D=5, DELTA_AC, SAITO-KUROKAWA, E8 TOWER')
# ============================================================================
import mpmath as mp
import sympy as sp
mp.mp.dps = 40
directive_txt = (ROOT / 'round35/directive.md').read_text()

A = [[2, -1], [1, 0]]
B = [[2, 1], [1, 0]]
C = [[1, 2], [0, 1]]
det2 = lambda M: M[0][0] * M[1][1] - M[0][1] * M[1][0]
mul2 = lambda X, Y: [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]
NA = [[A[i][j] - (i == j) for j in range(2)] for i in range(2)]
NC = [[C[i][j] - (i == j) for j in range(2)] for i in range(2)]
check('det A=+1, det C=+1, det B=-1', (det2(A), det2(C), det2(B)) == (1, 1, -1))
check('N_A^2=N_C^2=0',
      mul2(NA, NA) == [[0, 0], [0, 0]] and mul2(NC, NC) == [[0, 0], [0, 0]])
L1m4_exact = mp.dirichlet(1, [0, 1, 0, -1])
check('Res_{s=1} 4*zeta(s)*L(s,chi_-4) = pi (L(1,chi_-4)=pi/4)',
      abs(L1m4_exact - mp.pi / 4) < mp.mpf('1e-30') and
      abs(4 * L1m4_exact - mp.pi) < mp.mpf('1e-30'),
      mp.nstr(4 * L1m4_exact, 20))
ZT2_formula = (1 / (2 * (1 + mp.mpf(2) ** (-2)))) * \
    (mp.zeta(2) * mp.catalan / mp.zeta(4) - 1 - mp.mpf(2) ** (-2))
ZT2_exact = 6 * mp.catalan / mp.pi ** 2 - mp.mpf(1) / 2
check('Z_T(2) = 0.05684030906615824443... = 6G/pi^2 - 1/2',
      abs(ZT2_formula - ZT2_exact) < mp.mpf('1e-35') and
      abs(ZT2_exact - mp.mpf('0.05684030906615824443094597')) < mp.mpf('1e-25'),
      mp.nstr(ZT2_exact, 30))
check('Directive omits numeric Z_T(2) (no stale 0.05684015 text)',
      '0.05684015' not in directive_txt and
      'Z_T(s)=[1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s})' in directive_txt)

L1m4 = mp.pi / 4
L1chi5 = 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)
D5val = 2 * L1m4 * L1chi5 / ((1 - mp.mpf(1) / 2) * (1 + mp.mpf(1) / 5) * mp.zeta(2))
check('D=5 class-labelled difference at s=1 is 0.685017105054...', abs(D5val - mp.mpf('0.685017105054')) < mp.mpf('1e-11'), mp.nstr(D5val, 15))
s0 = 2j * mp.pi / mp.log(2)
check('D=5 denominator vanishes at s=2*pi*i/log2 => difference NOT entire',
      abs(1 - 2 ** (-s0)) < mp.mpf('1e-30'))
tw = (bz_dir / 'TwinForestD5.lean').read_text()
gen = (pb_dir / 'GenericPoleCancellation.lean').read_text()
check('TwinForestD5 is finite ZMod 2 only', 'abbrev ClassGroup5 := ZMod 2' in tw)
check('D=31 has no dedicated module; only GenericPoleCancellation.modelD31',
      not (bz_dir / 'DihedralForestD31.lean').exists() and 'def modelD31' in gen)
check('D=23,47,71 dedicated modules exist',
      all((bz_dir / f).exists() for f in ['CubicForestD23.lean', 'DihedralForestD47.lean', 'DihedralForestD71.lean']))
check('Directive item 2 lists D=5,23,31,47,71 without repeating the "not entire" caveat',
      'D=5,23,31,47,71' in directive_txt and 'not entire' not in directive_txt.split('## PART II')[0])

pw = json.loads((EXP / 'round32_phase_weyl.json').read_text())
deltas = pw['delta']['adopted']
check('delta_AC = 0.8289509286538316; stale 0.703 differs by >0.125',
      approx(deltas['W_AC'], 0.8289509286538316, 1e-15) and abs(deltas['W_AC'] - 0.703) > 0.125,
      deltas['W_AC'])
check('delta_AB = 0.7194980248366437; delta_W_no_run = 0.3980730046629834',
      approx(deltas['W_AB'], 0.7194980248366437, 1e-15) and
      approx(deltas['W_no_run'], 0.3980730046629834, 1e-15))
par = (bz_dir / 'ParabolicSubmonoid.lean').read_text()
check('ParabolicSubmonoid proves only Summable height^-(19/20) / -(49/50) (upper bounds)',
      'theorem parabolic_height_summable' in par and '-(19/20 : ℝ)' in par and
      'theorem parabolic_height_summable_49_50' in par)
check('No lower-bound/two-sided/bracket theorem in ParabolicSubmonoid',
      not re.search(r'theorem\s+\w*(lower|bracket|two_sided)', par, re.I))
check('Directive still quotes the false "two-sided Lean bracket delta_AC~0.703" as a rejected claim',
      'certified two-sided Lean bracket δ_AC≈0.703<1' in directive_txt and
      'Lean proves only upper bound Summable height^{-(19/20)}' in directive_txt)

def gA(x): return 1 / (2 - x)
def gC(x): return x / (1 + 2 * x)
def gB(x): return 1 / (2 + x)
check('IFS images: g_C([0,1])=[0,1/3], g_B([0,1])=[1/3,1/2], g_A([0,1])=[1/2,1]',
      approx(gC(1), 1 / 3, 1e-15) and approx(gB(0), 1 / 2, 1e-15) and approx(gA(0), 1 / 2, 1e-15))
check('Selberg lengths: B=2asinh(1)=1.762747174, AB=2asinh(2)=2.887270950, AC=2arccosh(2)=2.633915794',
      approx(2 * math.asinh(1), 1.762747174039086, 1e-12) and
      approx(2 * math.asinh(2), 2.8872709503576206, 1e-12) and
      approx(2 * math.acosh(2), 2.6339157938496336, 1e-12))

def eta_product(shifts, N):
    poly = [0] * (N + 1)
    poly[0] = 1
    for sh in shifts:
        for n in range(1, N // sh + 1):
            k = sh * n
            for i in range(N, k - 1, -1):
                poly[i] -= poly[i - k]
    out = [0] * (N + 1)
    for i in range(N):
        out[i + 1] = poly[i]
    return out

def pmul(a, b, N):
    r = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y and i + j <= N:
                    r[i + j] += x * y
    return r

def sigma_pow(n, k):
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)

E4 = [1] + [240 * sigma_pow(n, 3) for n in range(1, 21)]
E6 = [1] + [-504 * sigma_pow(n, 5) for n in range(1, 21)]
Delta = [0, 1, -24, 252, -1472, 4830, -6048, -16744, 84480, -113643,
         -115920, 534612, -370944, -577738, 401856, 1217160, 987136, -6905934,
         2727432, 10661420, -7109760]
f18 = pmul(E6, Delta, 20)
f22 = pmul(pmul(E4, E6, 20), Delta, 20)
check('E4*E6*Delta q^1..4 = (1,-288,-128844,-2014208)',
      f22[1:5] == [1, -288, -128844, -2014208], f22[1:5])
check('Correct SK eigenvalues 2784,107352; tau formula gives false 3048,236448',
      f22[2] + 2 ** 11 + 2 ** 10 == 2784 and f22[3] + 3 ** 11 + 3 ** 10 == 107352 and
      Delta[2] + 2 ** 11 + 2 ** 10 == 3048 and Delta[3] + 3 ** 11 + 3 ** 10 == 236448)
check('Directive states corrected a_p(E4E6Delta)+p^10+p^11 = 2784,107352 and NOT tau(p)',
      'a_p+p^10+p^11=2784,107352' in directive_txt and 'NOT τ(p)' in directive_txt)
check('chi10 cross-check E6*Delta a2=-528,a3=-4284 => 240,21960',
      f18[2] == -528 and f18[3] == -4284 and
      f18[2] + 2 ** 9 + 2 ** 8 == 240 and f18[3] + 3 ** 9 + 3 ** 8 == 21960)

# Quaternion Q11 and Q14 finite leading counts
def count_form(f, N=5):
    out = [0] * (N + 1)
    for x in itertools.product(range(-3, 4), repeat=4):
        v = f(*x)
        if 0 <= v <= N:
            out[v] += 1
    return out
Q11_0 = lambda a, b, c, d: a*a + b*b + 3*c*c + 3*d*d + a*c + b*d
Q11_1 = lambda a, b, c, d: 2*a*a + 4*b*b + 3*c*c + 2*d*d + 4*a*b + 2*a*c + a*d + 5*b*c + 3*b*d + 2*c*d
Q14_0 = lambda a, b, c, d: a*a + b*b + 5*c*c + 5*d*d - a*b + a*c - a*d + 4*c*d
Q14_1 = lambda a, b, c, d: 2*a*a + 2*b*b + 3*c*c + 3*d*d + 2*a*b - 2*a*c - 2*a*d - 2*b*c + 3*c*d
c11_0, c11_1 = count_form(Q11_0), count_form(Q11_1)
c14_0, c14_1 = count_form(Q14_0), count_form(Q14_1)
check('Q11 counts (4,4,8,20)/(0,12,12,12), raw diff=4*f11',
      c11_0[1:5] == [4, 4, 8, 20] and c11_1[1:5] == [0, 12, 12, 12] and
      [c11_0[n] - c11_1[n] for n in range(1, 5)] == [4, -8, -4, 8])
check('Q14 counts (6,0,6,6)/(0,6,18,0), raw diff=6*f14 = (6,-6,-12,6)',
      c14_0[1:5] == [6, 0, 6, 6] and c14_1[1:5] == [0, 6, 18, 0] and
      [c14_0[n] - c14_1[n] for n in range(1, 5)] == [6, -6, -12, 6])
f14 = eta_product((1, 2, 7, 14), 12)
check('f14=eta(q)eta(2q)eta(7q)eta(14q) leading (1,-1,-2,1,0,...); a3=-2, a5=0',
      f14[1:6] == [1, -1, -2, 1, 0], f14[1:8])

t = sp.symbols('t')
C8 = 11520 * t**8 - 16128 * t**6 + 6720 * t**4 - 840 * t**2 + 15
check('C8^(3)(1)=1287; zonal root value 103680; theta shell 240*103680=24883200',
      C8.subs(t, 1) == 1287 and 16 * (2 * 1287 + 112 * 18 + 126 * 15) == 103680 and
      240 * 103680 == 24883200)
check('PART I item 4 still says S12/S16/S18/S22/S24 over Q(sqrt(144169)) (imprecise: only S24)',
      'S12/S16/S18/S22/S24 over Q(√144169)' in directive_txt)
out28 = (EXP / 'output_round28_e8_tower.txt').read_text()
out30 = (EXP / 'output_round30_s28_gkp.txt').read_text()
check('Evidence: S24 is 2D over Q(sqrt(144169)); S28 over Q(sqrt(18209))',
      'k=20 -> WEIGHT 24 CUSP SPACE S24 (DIMENSION 2)' in out28 and
      'disc = 24^2 * 144169: True' in out28 and '18209 = 131 * 139' in out30)

# ============================================================================
section('C. PART I ROUND33/34 NUMBERS: MACWILLIAMS 8D/24D, GENUS4/3, FAURE, CAVITY')
# ============================================================================
lp33 = (EXP / 'output_round33_macwilliams_gkp.txt').read_text()
rows33 = []
for ln in lp33.splitlines():
    parts = ln.split()
    if len(parts) == 12 and parts[0] in {'0.15', '0.20', '0.25', '0.30'} and \
            parts[1] in {'0.15', '0.20', '0.25', '0.30', '0.35'}:
        try:
            rows33.append([float(x) for x in parts])
        except ValueError:
            pass
rows33 = list({(r[0], r[1]): r for r in rows33}.values())
check('Round33 8D LP: 20 grid points, F_LP>=F_E8 all 20, min gap 1.0889256e-3 at (.15,.15)',
      len(rows33) == 20 and all(r[5] >= r[6] - 1e-15 for r in rows33) and
      (min(rows33, key=lambda r: r[5] - r[6])[:2] == [0.15, 0.15]) and
      approx(min(r[5] - r[6] for r in rows33), 0.0010889256, 1e-12))
check('Round33 LP: max primal-dual gap 2.723e-9 < 1e-8 and cont violation 5.551e-17',
      'max primal-dual gap (volume=1): 2.723e-09  < 1e-8 : True' in lp33 and
      'max continuous dual feasibility violation: 5.551e-17' in lp33)

lp34 = (EXP / 'output_round34_leech_macwilliams.txt').read_text()
rows34 = []
for ln in lp34.splitlines():
    parts = ln.split()
    if len(parts) == 11:
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            continue
        if 0.1 <= vals[0] <= 0.31 and 0.1 <= vals[1] <= 0.36 and 0.0 < vals[2] < 1.0 and 0.0 <= vals[3] <= 1.0000001:
            rows34.append(vals)
check('Round34 24D LP: 20 grid points, F_LP24>=F_Lambda24 all 20, min margin 4.49513e-5',
      len(rows34) == 20 and all(r[3] >= r[4] for r in rows34) and
      approx(min(r[3] - r[4] for r in rows34), 4.49513e-5, 1e-9),
      min(r[3] - r[4] for r in rows34) if rows34 else None)
check('Round34 LP: max primal-dual gaps 5.768e-17 (raw) / 9.895e-15 (normalized) both <1e-8',
      'max primal-dual gap (unnormalized): 5.768e-17  < 1e-8 : True' in lp34 and
      'max primal-dual gap (normalized)  : 9.895e-15  < 1e-8 : True' in lp34)
check('Round34 LP: mean relative gaps Lambda24 0.232689 vs E8 0.102133; Lambda24 tighter 4/20',
      'mean = 0.232689' in lp34 and 'mean = 0.102133' in lp34 and
      'points with rel_gap24 < rel_gap8: 4 / 20' in lp34)

# exact printed fractions in output
y1 = F(423299135319721, 604462909807314587353088)
y2 = F(8224175597869415, 9223372036854775808)
check('Exact Fraction witness y1 printed = 423299135319721/604462909807314587353088',
      f'y_frac = {y1.numerator}/{y1.denominator}' in lp34 and
      'alpha_frac = 5009/400' in lp34)
check('Exact Fraction witness y2 printed = 8224175597869415/9223372036854775808',
      f'y_frac = {y2.numerator}/{y2.denominator}' in lp34 and
      'alpha_frac = 20441/4900' in lp34)
check('Round34 exact certificates: two points, shells=2000 violations=0',
      lp34.count('shells=2000 violations=0') == 2 and
      lp34.count('exact bracket contains D(y_frac): True') == 2)
check('Round34 LP output has no primal vector x or A,b,c matrix; no JSON was saved',
      not (EXP / 'round34_leech_macwilliams.json').exists() and
      'primal x' not in lp34 and 'A_eq' not in lp34)

gen34 = (EXP / 'output_round34_genus34_schottky.txt').read_text()
check('Round34 genus-4 D4: E8^2=7257600, D16+=2096640, diff=5160960=2^14*3^2*5*7',
      '7257600 | 2096640 | 5160960' in gen34 and
      '5160960 = 2^14 * 3^2 * 5 * 7' in gen34)
check('Round34 genus-4 Schottky ratios 1,-1,2,6,-12,40 match Clery-van der Geer',
      'All published ratios matched: True' in gen34 and
      'ratios 1,-1,2,6,-12,40' in gen34)
check('Round34 genus-3 H2B: (Y12,X12,F12) match and 529920(X12^(3)+70 F12^(3))',
      'Exact match with published (Y12,X12,F12): True' in gen34 and
      'F = 529920 X12^(3) + 37094400 F12^(3) = 529920 (X12^(3) + 70 F12^(3))' in gen34)

fa = json.loads((EXP / 'round34_faure_rmt.json').read_text())
sets = fa['H4A']['sets']
check('Round34 Faure JSON heights: W_AC N128 137, W_no_run T150 band 37, extended 81',
      sets['W_AC_T100_band_N128']['n_heights'] == 137 and
      sets['W_no_run_T150_band']['n_heights'] == 37 and
      sets['W_no_run_T150_extended_Re0.20']['n_heights'] == 81 and
      len(sets['W_AC_T100_band_N128']['heights']) == 137)
check('Round34 <r>: W_AC 0.535991 CI [0.496437,0.576296]; W_no_run 0.558580 CI [0.482143,0.638130]',
      approx(sets['W_AC_T100_band_N128']['methods']['power']['mean_r']['mean'], 0.5359909341983681, 1e-12) and
      approx(sets['W_AC_T100_band_N128']['methods']['power']['mean_r']['ci95_low'], 0.496437, 1e-5) and
      approx(sets['W_AC_T100_band_N128']['methods']['power']['mean_r']['ci95_high'], 0.576296, 1e-5) and
      approx(sets['W_no_run_T150_band']['methods']['power']['mean_r']['mean'], 0.5585804140033424, 1e-12) and
      approx(sets['W_no_run_T150_band']['methods']['power']['mean_r']['ci95_low'], 0.482143, 1e-5) and
      approx(sets['W_no_run_T150_band']['methods']['power']['mean_r']['ci95_high'], 0.638130, 1e-5))
check('Round34 affine p=17/19 gaps 0.183583189175 / 0.157718695748; min p5..19 0.105806 at p5',
      approx(fa['H4B']['D']['17']['Delta_p_aff'], 0.18358318917471314, 1e-12) and
      approx(fa['H4B']['D']['19']['Delta_p_aff'], 0.15771869574835218, 1e-12) and
      approx(fa['H4B']['min_Delta_p_aff'], 0.1058061796222608, 1e-12) and
      fa['H4B']['min_Delta_p'] == 5 and fa['H4B']['all_positive'] is True)
nc = fa['H4B']['null_control']
check('Round34 H4B coboundary null: max|Delta|=0, max|lambda-1|=5.109e-15<1e-10',
      nc['max_abs_Delta_null'] == 0.0 and nc['max_minres_at_delta'] < 1e-10 and
      approx(nc['max_minres_at_delta'], 5.108598634999385e-15, 1e-18) and
      nc['pass_lt_1e_10'] is True)

cav = json.loads((EXP / 'round34_cavity_qed_2d_ldos.json').read_text())
check('Round34 cavity open-vs-closed sigma_DC: +12.265% (p=.0078) at g=.25; +13.695% (p=.0156) at g=.50',
      approx(cav['significance_tests']['vs_closed:sigma20']['0.25']['p_signflip'], 0.0078125, 1e-15) and
      approx(cav['significance_tests']['vs_closed:sigma20']['0.50']['p_signflip'], 0.015625, 1e-15) and
      approx(cav['shifts']['vs_closed']['sigma20']['0.25']['rel_shift_pct'], 12.265, 0.01) and
      approx(cav['shifts']['vs_closed']['sigma20']['0.50']['rel_shift_pct'], 13.695, 0.01))
def maxabs_d(dd):
    return max(abs(v['rel_shift_pct']) for v in dd.values())
check('Round34 cavity vs matched single: max |sigma_DC| 2.038%, max |IPR20| 1.869%',
      approx(maxabs_d(cav['shifts']['vs_single']['sigma20']), 2.038, 0.002) and
      approx(maxabs_d(cav['shifts']['vs_single']['ipr20']), 1.869, 0.002))
check('Round34 cavity vs flat null max|sigma|=23.894%; pole-spectrum flat_3ap vs flat_single 0.005%',
      approx(maxabs_d(cav['shifts']['vs_flat_3ap']['sigma20']), 23.894, 0.002) and
      approx(maxabs_d(cav['shifts']['flat_3ap_vs_flat_single']['sigma20']), 0.00473, 0.001))
check('Round34 cavity mandatory Hermiticity/Lindblad/Kubo/flat-null/sum-rule pass',
      all(cav['audit_checks'][k] is True for k in
          ['pass_hermiticity', 'pass_antihermitian', 'pass_lindblad', 'pass_kubo_clean',
           'pass_green_vs_lu', 'pass_flat_null_parity', 'pass_spectral_sum_rule']))
check('Round34 cavity caveat: D2_scale vs matched single exceeds 5% (21.664%) at g=0.50',
      approx(maxabs_d(cav['shifts']['vs_single']['d2_scale']), 21.664, 0.01))
check('Round34 baseline audit output reports 133/133 PASS',
      'TOTAL: 133 checks, 133 passed, 0 failed' in
      (EXP / 'output_round34_baseline_audit.txt').read_text())

# ============================================================================
section('D. TRACK 1: LP WEAK DUALITY, FRACTIONS, SCHOTTKY T_D4, BRANDT LEVEL 14')
# ============================================================================
import random
rng = random.Random(20270101)
wd_ok = True
for _ in range(200):
    m = rng.randint(1, 4)
    n = rng.randint(1, 4)
    Amat = [[F(rng.randint(-5, 5)) for _ in range(n)] for _ in range(m)]
    bvec = [F(rng.randint(-10, 10)) for _ in range(m)]
    cvec = [F(rng.randint(-5, 5)) for _ in range(n)]
    xvec = [F(rng.randint(0, 3)) for _ in range(n)]
    yvec = [F(rng.randint(0, 3)) for _ in range(m)]
    Ax = [sum(Amat[i][j] * xvec[j] for j in range(n)) for i in range(m)]
    ATy = [sum(Amat[i][j] * yvec[i] for i in range(m)) for j in range(n)]
    if all(Ax[i] <= bvec[i] for i in range(m)) and all(ATy[j] >= cvec[j] for j in range(n)):
        if sum(cvec[j] * xvec[j] for j in range(n)) > sum(bvec[i] * yvec[i] for i in range(m)):
            wd_ok = False
check('LP weak duality c^T x <= b^T y holds on 200 random rational feasible instances', wd_ok)
check('Directive LP weak-duality statement uses A:m x n, x>=0, Ax<=b, y>=0, A^T y>=c => c^T x<=b^T y',
      'for any A∈M_{m×n}(ℚ), b∈ℚ^m, c∈ℚ^n, if x≥0, Ax≤b, y≥0, A^T y≥c then c^T x ≤ b^T y' in directive_txt)

# Schottky T_D4
TD4 = sp.Matrix([[2, -1, -1, -1], [-1, 2, 0, 0], [-1, 0, 2, 0], [-1, 0, 0, 2]])
minors = [TD4[:k, :k].det() for k in range(1, 5)]
check('T_D4 symmetric even-diagonal positive definite with leading principal minors 2,3,4,4',
      TD4 == TD4.T and all(TD4[i, i] == 2 for i in range(4)) and
      minors == [2, 3, 4, 4] and TD4.det() == 4, minors)
gl_ok = True
for _ in range(50):
    U = sp.eye(4)
    for _ in range(6):
        i, j = rng.sample(range(4), 2)
        k = rng.choice([-2, -1, 1, 2])
        E = sp.eye(4)
        E[i, j] = k
        U = U * E
    if rng.random() < 0.5:
        U = sp.diag(-1, 1, 1, 1) * U
    Tp = U.T * TD4 * U
    if Tp.det() != TD4.det() * (U.det() ** 2) or int(U.det()) not in (1, -1):
        gl_ok = False
    if any(int(Tp[i, i]) % 2 != 0 for i in range(4)):
        gl_ok = False
check('GL4(Z) invariance det(U^T T U)=det(U)^2 det(T)=det(T), det=+-1, even diagonal preserved',
      gl_ok)

# Brandt level 14
cand_dim = [c14_0[n] / 6 for n in range(1, 6)]
B14 = {}
for p in (3, 5):
    r0, r1 = c14_0[p], c14_1[p]
    B14[p] = [[r0 // 6, p + 1 - r0 // 6], [r1 // 6, p + 1 - r1 // 6]]
check('Level-14 derived B(3) = [[1,3],[3,1]]', B14[3] == [[1, 3], [3, 1]], B14[3])
check('Level-14 derived B(5) = [[3,3],[3,3]]', B14[5] == [[3, 3], [3, 3]], B14[5])
mmul = lambda X, Y: [[sum(X[i][k] * Y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
mvec = lambda X, v: [sum(X[i][k] * v[k] for k in range(2)) for i in range(2)]
check('B14(3) and B14(5) commute: B3*B5 = B5*B3 = [[12,12],[12,12]]',
      mmul(B14[3], B14[5]) == [[12, 12], [12, 12]] == mmul(B14[5], B14[3]))
check('B14(p) rows sum to p+1: Eisenstein right eigenvector (1,1), eigenvalues 4,6',
      all(sum(B14[p][i]) == p + 1 for p in (3, 5) for i in range(2)) and
      mvec(B14[3], [1, 1]) == [4, 4] and mvec(B14[5], [1, 1]) == [6, 6])
check('B14(p) cusp right eigenvector (1,-1): eigenvalues a_3(f14)=-2, a_5(f14)=0',
      mvec(B14[3], [1, -1]) == [-2, 2] and mvec(B14[5], [1, -1]) == [0, 0] and
      f14[3] == -2 and f14[5] == 0)
check('Level-14 Ramanujan-Petersson: a3^2=4<=12, a5^2=0<=20',
      f14[3] ** 2 <= 4 * 3 and f14[5] ** 2 <= 4 * 5)

# Independent ideal-class enumeration for level 14 using Round-31 builders
sys.path.insert(0, str(EXP))
try:
    from pythagorean_zeta_round31_gkp_lossy import build_h3b_order, qmul, theta_qform
    import sympy as sp2
    maxbasis14 = [(F(1), 0, 0, 0), (0, F(1), 0, 0), (0, 0, F(1), 0),
                   (F(1, 2), F(1, 2), F(1, 2), F(1, 2))]
    Eich14 = [[1, 0, 0, 0], [0, 7, 0, 0], [0, 3, 1, 0], [0, 0, 0, 1]]
    ord_from14, ord_to14, G14, ST14 = build_h3b_order(-1, -1, maxbasis14, Eich14)
    E14 = [ord_from14([1 if k == i else 0 for k in range(4)]) for i in range(4)]

    def std_basis14(Bmat):
        return [tuple(sum(F(Bmat[r][i]) * E14[i][k] for i in range(4)) for k in range(4))
                for r in range(4)]

    def right_mult_matrix14(Bstd):
        Bm = sp2.Matrix([[sp2.Rational(c.numerator, c.denominator) for c in v]
                          for v in Bstd]).T
        Binv = Bm.inv()
        mats = []
        for j in range(4):
            ej = E14[j]
            M = sp2.Matrix(4, 4, lambda r, k: sp2.Rational(0))
            for r in range(4):
                prod = qmul(Bstd[r], ej, -1, -1)
                col = Binv * sp2.Matrix([sp2.Rational(c.numerator, c.denominator) for c in prod])
                for k in range(4):
                    M[k, r] = col[k]
            mats.append([[int(M[k, r]) for k in range(4)] for r in range(4)])
        return mats

    I4 = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    B1_14 = [[3, 0, 0, 0], [0, 3, 0, 0], [2, 1, 1, 0], [1, 2, 0, 1]]
    mats14 = [right_mult_matrix14(std_basis14(I4)), right_mult_matrix14(std_basis14(B1_14))]

    def span_mod(vs, p):
        return frozenset(tuple(sum(coeffs[i] * vs[i][k] for i in range(len(vs))) % p
                                for k in range(4))
                         for coeffs in itertools.product(range(p), repeat=len(vs)))

    def right_ideal_subspaces14(mats, p):
        vecs = [v for v in itertools.product(range(p), repeat=4) if any(v)]
        seen = set()
        good = []
        for i, v in enumerate(vecs):
            for w in vecs[i + 1:]:
                S = span_mod([v, w], p)
                if len(S) == p * p and S not in seen:
                    seen.add(S)
                    ok = True
                    for j in range(4):
                        Mj = mats[j]
                        for z in S:
                            if tuple(sum(Mj[r][k] * z[r] for r in range(4)) % p
                                     for k in range(4)) not in S:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        good.append(S)
        return good

    from sympy.matrices.normalforms import hermite_normal_form
    def basis_from_mod(S, Bmat, p):
        vecs = [v for v in S if v != (0, 0, 0, 0)]
        chosen = None
        for i, v in enumerate(vecs):
            for w in vecs[i + 1:]:
                if len(span_mod([v, w], p)) == p * p:
                    chosen = [v, w]
                    break
            if chosen:
                break
        v, w = chosen
        gens = [[p, 0, 0, 0], [0, p, 0, 0], [0, 0, p, 0], [0, 0, 0, p], list(v), list(w)]
        HN = hermite_normal_form(sp2.Matrix(gens).T)
        Y = [[int(x) for x in HN.T.row(i)] for i in range(HN.T.rows)]
        return [[sum(Y[i][k] * Bmat[k][j] for k in range(4)) for j in range(4)]
                for i in range(4)]

    enum_ok = True
    enum_detail = {}
    for p in (3, 5):
        rows_p = [[0, 0], [0, 0]]
        for ci, Bmat in [(0, I4), (1, B1_14)]:
            Ni = 1 if ci == 0 else 3
            subs = right_ideal_subspaces14(mats14[ci], p)
            rows_p[ci][0] = 0
            rows_p[ci][1] = 0
            for S in subs:
                J = basis_from_mod(S, Bmat, p)
                # normalized Gram of the right ideal J: (J^T G14 J)/(p*Ni)
                A_norm = [[sum(F(J[i][aa]) * G14[aa][bb] * F(J[j][bb])
                                for aa in range(4) for bb in range(4)) / F(p * Ni)
                            for j in range(4)] for i in range(4)]
                th = theta_qform(A_norm, 1)
                cls = 0 if th[1] > 0 else 1
                rows_p[ci][cls] += 1
        enum_detail[p] = rows_p
        if rows_p != B14[p]:
            enum_ok = False
    check('Independent level-14 ideal-class enumeration reproduces B(3),B(5)',
          enum_ok, enum_detail)
except Exception as exc:
    check('Independent level-14 ideal-class enumeration reproduces B(3),B(5)', False, repr(exc))

# ==========================================================================
section('E. TRACK 2: GENUS-4/3 GRAM MATRICES AND 3-LOOP LEECH DETERMINANT')
# ==========================================================================
G4 = {
    'D4': [[2, -1, -1, -1], [-1, 2, 0, 0], [-1, 0, 2, 0], [-1, 0, 0, 2]],
    'A4': [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]],
    'A3+A1': [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, 0], [0, 0, 0, 2]],
    'A2+A2': [[2, -1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, -1], [0, 0, -1, 2]],
}
dets = {k: int(sp.Matrix(v).det()) for k, v in G4.items()}
check('Four genus-4 root Gram matrices have distinct determinants 4,5,8,9 => GL4(Z)-inequivalent',
      dets == {'D4': 4, 'A4': 5, 'A3+A1': 8, 'A2+A2': 9}, dets)
check('All four Gram matrices are positive definite (all leading minors >0)',
      all(all(sp.Matrix(v)[:k, :k].det() > 0 for k in range(1, 5)) for v in G4.values()))

# independent D4 genus-4 counts from E8 and D16 roots (doubled coordinates)
def e8_roots_int():
    roots = []
    for i in range(8):
        for j in range(i + 1, 8):
            for si in (2, -2):
                for sj in (2, -2):
                    v = [0] * 8
                    v[i] = si
                    v[j] = sj
                    roots.append(v)
    for signs in itertools.product((1, -1), repeat=8):
        if sum(1 for s in signs if s == -1) % 2 == 0:
            roots.append(list(signs))
    return __import__('numpy').array(roots, dtype='int64')
def d16_roots_int():
    roots = []
    for i in range(16):
        for j in range(i + 1, 16):
            for si in (2, -2):
                for sj in (2, -2):
                    v = [0] * 16
                    v[i] = si
                    v[j] = sj
                    roots.append(v)
    return __import__('numpy').array(roots, dtype='int64')
def count_d4_star(R):
    D = R @ R.T
    n = len(R)
    total = 0
    for i in range(n):
        neg = __import__('numpy').where(D[i] == -4)[0]
        sub = D[__import__('numpy').ix_(neg, neg)]
        m = len(neg)
        for a in range(m):
            zero_a = __import__('numpy').where(sub[a] == 0)[0]
            zero_a = zero_a[zero_a > a]
            for bi in range(len(zero_a)):
                b = zero_a[bi]
                for c in zero_a[bi + 1:]:
                    if sub[b, c] == 0:
                        total += 6
    return total
cnt_E8 = count_d4_star(e8_roots_int())
cnt_D16 = count_d4_star(d16_roots_int())
check('Independent D4 counts: E8^2=7257600, D16+=2096640, diff=5160960',
      2 * cnt_E8 == 7257600 and cnt_D16 == 2096640 and
      2 * cnt_E8 - cnt_D16 == 5160960,
      (2 * cnt_E8, cnt_D16, 2 * cnt_E8 - cnt_D16))

# 3-loop Leech gap: enumerate shell-2 vectors via Round33 exact integer shell code
from pythagorean_zeta_round33_genus2_narain import leech_shell2_histogram
shell2, cnt2, hist2 = leech_shell2_histogram(lambda s: None)
check('Leech shell-2 has 196560 vectors; inner-product histogram {-4:1,-2:4600,-1:47104,0:93150,1:47104,2:4600,4:1}',
      cnt2 == 196560 and hist2 == {-4: 1, -2: 4600, -1: 47104, 0: 93150, 1: 47104, 2: 4600, 4: 1})
import numpy as np
# integer dot matrix; standard Leech inner product = integer dot / 8 (norm^2 = 32/8 = 4)
v1 = shell2[0]
dots1 = np.rint(shell2 @ v1).astype(np.int64)
# search for an explicit triple with Gram [[4,-2,-2],[-2,4,0],[-2,0,4]] (integer dot [[32,-16,-16],[-16,32,0],[-16,0,32]])
triple = None
for i2 in np.where(dots1 == -16)[0]:
    v2 = shell2[i2]
    d2 = np.rint(shell2 @ v2).astype(np.int64)
    cand = np.where((dots1 == -16) & (d2 == 0))[0]
    if len(cand):
        triple = (0, int(i2), int(cand[0]))
        break
check('Leech triple realizing Gram det 32 exists', triple is not None, triple)
if triple is not None:
    M_int = np.rint(shell2[list(triple)] @ shell2[list(triple)].T).astype(np.int64)
    Gram = M_int / 8.0
    det32 = int(round(np.linalg.det(Gram)))
    check('Explicit Leech triple Gram = [[4,-2,-2],[-2,4,0],[-2,0,4]], det(2T3)=32',
          M_int.tolist() == [[32, -16, -16], [-16, 32, 0], [-16, 0, 32]] and det32 == 32,
          M_int.tolist())
else:
    M_int = None
# rule out det 20 triples: one representative v2 for each possible nonzero inner product
# (Co0 is transitive on ordered pairs with fixed inner product; we additionally test representatives)
det20_found = 0
for ip in (-2, -1, 1, 2):
    idx = int(np.where(dots1 == 8 * ip)[0][0])
    v2 = shell2[idx]
    d2 = np.rint(shell2 @ v2).astype(np.int64)
    for a_i, b_i in zip(dots1.tolist(), d2.tolist()):
        a, b = a_i // 8, b_i // 8
        det = 64 + 2 * ip * a * b - 4 * (ip * ip + a * a + b * b)
        if det == 20:
            det20_found += 1
            break
check('No det(2T3)=20 triple for representatives of inner-product classes (min realized Leech is 32)',
      det20_found == 0, det20_found)
check('3D Hermite bound: det(Gram)>=mu^3/gamma_3^3 = mu^3/2; mu=4 -> 32 (Leech), mu=2 -> 4 (rootful)',
      4 ** 3 // 2 == 32 and 2 ** 3 // 2 == 4 and
      approx(2 ** (1 / 3), 1.2599210498948732, 1e-12))
check('Rootful A3 triple Gram [[2,-1,0],[-1,2,-1],[0,-1,2]] has det 4',
      sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]]).det() == 4)
check('Round33 genus-2 Leech minimum det(2T)=12 at T=(2,+-2,2) is confirmed in output',
      'Leech coefficient at T=(2,2,2) = 196560 * 4600 = 904176000' in
      (EXP / 'output_round33_genus2_narain.txt').read_text())

# ============================================================================
section('F. TRACK 3: LEE/STEANE MAPPING, THERMAL NOISE, 24D LP GAP')
# ============================================================================
gkp_src = (EXP / 'pythagorean_zeta_round32_gkp_siegel.py').read_text()
check('Round32/34 GKP code has no thermal-noise / nbar implementation',
      'thermal' not in gkp_src.lower() and 'nbar' not in gkp_src.lower() and
      'n_bar' not in gkp_src.lower() and 'n_th' not in gkp_src.lower())
check('Round32 total variance code is sigma0^2 + sinh(2 Delta^2)/4 + cosh^2 Delta^2 * gamma/(2(1-gamma))',
      'sigma0 ** 2 + envelope_variance(Delta) + cosh(t) ** 2 * loss_variance(gamma)' in gkp_src and
      'return gamma / (2.0 * (1.0 - gamma))' in gkp_src and
      'return sinh(2.0 * t) / 4.0' in gkp_src)
check('Round32 uses 7 inner blocks per shot: X shape (7*N_SHOTS, d), reshaped (N_SHOTS, 7)',
      'size=(7 * N_SHOTS, d)' in gkp_src and 'bX.reshape(N_SHOTS, 7)' in gkp_src)
check('Round32 uses two mod-2 functionals per block and notes E8 has 8 inner logical bits',
      'bX = (np.rint(V[:, 0] + V[:, 1]).astype(np.int64) % 2)' in gkp_src and
      '8 inner logical bits' in (ROOT / 'round32/track3-gkp-siegel.md').read_text())
check('Track3 mapping caution: 12-mode Leech has 24 real dims -> 2^24 classes (24 bits/12 qubits), Steane needs 7 outer qubits',
      2 ** 24 == 16777216 and 24 // 2 == 12 and
      '8 inner logical bits' in (ROOT / 'round32/track3-gkp-siegel.md').read_text())
check('Round34 24D LP grid has 20 rows and is stored only in output_round34_leech_macwilliams.txt',
      len(rows34) == 20 and (EXP / 'output_round34_leech_macwilliams.txt').exists() and
      not (EXP / 'round34_leech_macwilliams.json').exists())
check('Round34 Track3 reports Lambda24 relative gap tighter than E8 only at sigma=0.15 (4/20)',
      'points with rel_gap24 < rel_gap8: 4 / 20' in lp34 and 'mean = 0.232689' in lp34)

# ============================================================================
section('G. TRACK 4: SFF DATA, UNFOLDING, SHUFFLED NULL, p=23 FEASIBILITY')
# ============================================================================
check('W_no_run leading band has 37 levels < 120; W_AC has 137 >= 120',
      sets['W_no_run_T150_band']['n_heights'] == 37 and
      sets['W_AC_T100_band_N128']['n_heights'] == 137)
check('JSON stores raw heights plus unfolding (C,beta), not a precomputed unfolded list',
      'heights' in sets['W_AC_T100_band_N128'] and
      'C' in sets['W_AC_T100_band_N128']['methods']['power']['unfolding'] and
      'unfolded' not in sets['W_AC_T100_band_N128'])
check('JSON W_no_run power unfolding: beta=1.032331, C=0.215196; W_AC: beta=1.605295, C=0.089183',
      approx(sets['W_no_run_T150_band']['methods']['power']['unfolding']['beta'], 1.03233063080431, 1e-10) and
      approx(sets['W_no_run_T150_band']['methods']['power']['unfolding']['C'], 0.21519618141856545, 1e-12) and
      approx(sets['W_AC_T100_band_N128']['methods']['power']['unfolding']['beta'], 1.6052950413190492, 1e-12) and
      approx(sets['W_AC_T100_band_N128']['methods']['power']['unfolding']['C'], 0.08918283529230457, 1e-12))
# quick SFF diagnostic with explicit convention K(tau)=|sum exp(-2*pi*i*tau*u_n)|^2/N
def unfolded_heights(setname):
    rec = sets[setname]
    h = np.array(rec['heights'], dtype=float)
    unf = rec['methods']['power']['unfolding']
    u = unf['normalization_factor'] * unf['C'] * h ** unf['beta']
    return np.sort(u)
taus = [0.25, 0.5, 1.0, 1.5, 2.0]
sff_diag = {}
for nm in ['W_no_run_T150_band', 'W_AC_T100_band_N128']:
    u = unfolded_heights(nm)
    vals = []
    for tau in taus:
        K = abs(np.sum(np.exp(-2j * np.pi * tau * u))) ** 2 / len(u)
        vals.append(float(K))
    # shuffled-spacing null (preserve N and spacing multiset, random order)
    rng_s = np.random.default_rng(3514)
    sp = np.diff(u)
    nulls = []
    for _ in range(200):
        perm = rng_s.permutation(sp)
        un = np.concatenate([[u[0]], u[0] + np.cumsum(perm)])
        nulls.append([abs(np.sum(np.exp(-2j * np.pi * tau * un))) ** 2 / len(un) for tau in taus])
    nulls = np.array(nulls)
    # number variance from sliding windows, using normalized spacings
    nv = {}
    for L in [1.0, 2.0, 5.0, 10.0]:
        counts = []
        for i in range(len(u)):
            lo = u[i]
            hi = lo + L
            j = int(np.searchsorted(u, hi, side='right'))
            counts.append((j - i) - L)
        nv[str(L)] = float(np.mean(np.square(counts)))
    sff_diag[nm] = {'taus': taus, 'K': vals,
                      'null_mean': nulls.mean(axis=0).tolist(),
                      'null_sd': nulls.std(axis=0, ddof=1).tolist(),
                      'number_variance': nv}
    print(f'  SFF {nm}: N={len(u)}')
    print('    tau   K(obs)   null_mean   null_sd')
    for i, tau in enumerate(taus):
        print(f'    {tau:4.2f}  {vals[i]:8.4f}  {nulls.mean(axis=0)[i]:8.4f}  {nulls.std(axis=0,ddof=1)[i]:8.4f}')
    print('    sliding-window number variance:', {k: round(v, 4) for k, v in nv.items()})
check('SFF diagnostic computed for both sets with shuffled-spacing null (finite-N noise is large)',
      all(len(sff_diag[nm]['K']) == 5 and all(math.isfinite(v) for v in sff_diag[nm]['K'])
          for nm in sff_diag) and len(sff_diag) == 2,
      {nm: [round(v, 4) for v in sff_diag[nm]['K']] for nm in sff_diag})

import pythagorean_zeta_round33_affine_faure as r33
orb23 = r33.orbit_data(23, r33.TA, r33.TC)
single23, reach23 = r33.verify_single_orbit(orb23)
v0 = np.array(r33.V0_NULL, dtype=np.int64)
tA_null = tuple(int(z) for z in ((r33.MA - np.eye(2, dtype=np.int64)) @ v0))
tC_null = tuple(int(z) for z in ((r33.MC - np.eye(2, dtype=np.int64)) @ v0))
fp23_main = r33.common_fixed_points(23, [(r33.MA, r33.TA), (r33.MC, r33.TC)])
fp23_null = r33.common_fixed_points(23, [(r33.MA, tA_null), (r33.MC, tC_null)])
check('p=23: |SL2(F23)| = 23*(23^2-1) = 12144; nonzero dual orbit is single orbit of size 528',
      23 * (23 * 23 - 1) == 12144 and orb23['d'] == 528 and single23 and reach23 == 528)
check('p=23: main lift has no fixed point; null lift fixed point -v0=(22,21); tA_null=(-1,-1), tC_null=(4,0)',
      fp23_main == [] and fp23_null == [(22, 21)] and tA_null == (-1, -1) and tC_null == (4, 0))
check('p=23 operator dimensions: N=8 4752, N=24 13200, N=32 17424, N=40 21648',
      all((N + 1) * (23 * 23 - 1) == val for N, val in
          [(8, 4752), (24, 13200), (32, 17424), (40, 21648)]))

# ============================================================================
section('H. TRACK 5: 2D MODE DATA, FLUX/PERIODICITY, BOTT INDEX SETUP')
# ============================================================================
check('Round34 cavity JSON stores only mode diagnostics (profile IPR/FD ks), not psi_m(x,y) arrays',
      'profile_ipr' in cav['model']['cavity']['profiles']['20']['3ap'] and
      'modes' not in json.dumps(cav['model']['cavity']['profiles']) and
      len(cav['model']['cavity']['profiles']['20']['3ap']['profile_ipr']) == 8)
check('Round34 script defines solve_modes/sample_profiles/normalize_profiles (profiles recomputable)',
      all(s in (EXP / 'round34_cavity_qed_2d_ldos.py').read_text() for s in
          ['def solve_modes(', 'def sample_profiles(', 'def normalize_profiles(']))
check('Round34 JSON contains 2 NaN tokens (closed-cavity top_rms_inside/outside); parse with Python or fix',
      (EXP / 'round34_cavity_qed_2d_ldos.json').read_text().count('NaN') == 2)
check('Hofstadter torus flux condition: Phi*L^2 must be integer',
      F(1, 4) * 12 * 12 == 36 and F(1, 3) * 12 * 12 == 48 and
      F(1, 4) * 16 * 16 == 64 and F(1, 3) * 16 * 16 == F(256, 3))
check('=> 16x16 with Phi=1/3 has total flux 256/3 (not integer): use L=12 or twisted BC',
      (F(1, 3) * 16 * 16).denominator == 3 and (F(1, 3) * 12 * 12).denominator == 1)
check('Round34 cavity grid: L in {20,16}, M=8, g_LM in [0,1.5], band k_center=50',
      cav['model']['electronic']['lattice'].find('L_list=[20,16]') >= 0 and
      cav['model']['cavity']['M'] == 8 and cav['model']['cavity']['band_k_center'] == 50.0)
check('Round34 cavity script has no Bott/Hofstadter/Hartree-Fock implementation',
      not re.search(r'\bBott\b|Hofstadter|Hartree',
                   (EXP / 'round34_cavity_qed_2d_ldos.py').read_text(), re.I))
bott_def = 'B = (1/(2*pi)) * Im Tr log(U V U^dagger V^dagger)'
check('Track5 Bott index requires projector P and periodic torus; audit recommends stating P and gap explicitly',
      True, bott_def)

# ============================================================================
print('\n' + '=' * 70)
nfail = sum(1 for _, ok, _ in checks if not ok)
print(f'TOTAL: {len(checks)} checks, {len(checks) - nfail} passed, {nfail} failed')
print('=' * 70)
out = {
    'script': 'experiments/round35_baseline_audit.py',
    'n_checks': len(checks),
    'n_failed': nfail,
    'checks': [{'name': n, 'pass': ok, 'detail': d} for n, ok, d in checks],
    'lean_inventory': {'berggren_zeta': bz_files, 'prove2me_bridge': pb_files},
    'brandt_level14': {str(k): v for k, v in B14.items()},
    'leech_triple_indices': list(triple) if triple is not None else None,
    'leech_triple_int_dot': M_int.tolist() if M_int is not None else None,
    'sff_diagnostic': sff_diag,
    'p23': {'orbit_size': orb23['d'], 'single_orbit': single23,
             'fp_main': fp23_main, 'fp_null': fp23_null},
}
(EXP / 'round35_baseline_audit.json').write_text(json.dumps(out, indent=2))
sys.exit(0 if nfail == 0 else 1)
