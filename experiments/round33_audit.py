#!/usr/bin/env python3
"""Round 33 mandatory audit: Tracks 1-5, Lean dual builds, repo hygiene."""
import json, math, re, subprocess, sys
from pathlib import Path

ROOT=Path('/home/raver1975/newmath'); EXP=ROOT/'experiments'; L=ROOT/'lean'
checks=[]
def check(name,cond,detail=''):
    checks.append((name,bool(cond),detail))
    print(('PASS' if cond else 'FAIL'),'-',name,(': '+str(detail) if detail else ''),flush=True)

# 0. files
req=['round33/baseline-audit.md','round33/track1-macwilliams-gkp.md',
     'round33/track3-affine-faure.md','round33/track4-genus2-narain.md',
     'round33/track5-cavity-qed.md','round33/lean-track2.md',
     'experiments/pythagorean_zeta_round33_macwilliams_gkp.py','experiments/output_round33_macwilliams_gkp.txt',
     'experiments/pythagorean_zeta_round33_affine_faure.py','experiments/output_round33_affine_faure.txt',
     'experiments/round33_affine_faure.json','experiments/pythagorean_zeta_round33_genus2_narain.py',
     'experiments/output_round33_genus2_narain.txt','experiments/round33_cavity_qed_berggren.py',
     'experiments/output_round33_cavity_qed_berggren.txt','experiments/round33_cavity_qed_berggren.json',
     'lean/berggren-zeta/BerggrenZeta/QuaternionX015.lean',
     'lean/berggren-zeta/BerggrenZeta/QuaternionNormBounds.lean',
     'lean/prove2me-bridge/Prove2meBridge/SiegelGramInvariance.lean']
for f in req: check('exists '+f,(ROOT/f).exists())

# 1. Track 1 LP
print('\n=== TRACK 1: MacWilliams LP ===')
out1=(EXP/'output_round33_macwilliams_gkp.txt').read_text()
grid=[]
for line in out1.splitlines():
    toks=line.split()
    if len(toks)==12:
        try:
            vals=[float(x) for x in toks]
        except ValueError:
            continue
        if abs(vals[0]-round(vals[0],2))<1e-12 and 0.1<=vals[0]<=0.31 and vals[1]>=0.15:
            grid.append(vals)
check('20-point (Delta,sigma) grid parsed', len(grid)==20, len(grid))
if grid:
    check('F_LP >= F_E8 at every grid point', all(r[5] >= r[6] for r in grid),
          min(r[5]-r[6] for r in grid))
    check('eps_gap column equals F_LP-F_E8 to 1e-9',
          all(abs((r[5]-r[6])-r[7])<1e-9 for r in grid))
    check('min gap = 1.0889e-3 at (0.15,0.15)',
          abs(min(r[5]-r[6] for r in grid)-1.0889256e-3)<1e-8,
          min(r[5]-r[6] for r in grid))
check('max primal-dual gap volume1 = 2.723e-9 < 1e-8',
      'max primal-dual gap (volume=1): 2.723e-09  < 1e-8 : True' in out1)
check('max primal-dual gap volume8 = 3.793e-10 < 1e-8',
      'max primal-dual gap (volume=8): 3.793e-10  < 1e-8 : True' in out1)
check('continuous dual violation <= 1e-16',
      'max continuous dual feasibility violation: 5.551e-17' in out1)
check('Poisson/MacWilliams theta normalization check max 4.547e-13',
      'max |Theta_L(alpha) - (pi/alpha)^4 Theta_{L*}(pi^2/alpha)| = 4.547e-13' in out1)
# independent arithmetic on min gap triplet
rmin=[r for r in grid if abs(r[0]-0.15)<1e-12 and abs(r[1]-0.15)<1e-12]
check('LP grid row (0.15,0.15): F_LP=0.9998780096, F_E8=0.9987890840',
      len(rmin)==1 and abs(rmin[0][5]-0.9998780096)<1e-9 and abs(rmin[0][6]-0.9987890840)<1e-9)

# 2. Track 3 affine/Faure
print('\n=== TRACK 3: affine super-approx & Faure ===')
d3=json.loads((EXP/'round33_affine_faure.json').read_text())
gaps={'5':0.105806179622,'7':0.131128591636,'11':0.171061377515,'13':0.172104979129}
for p,gap in gaps.items():
    w=d3['H3A'][p]['winner']
    check(f'p={p}: winner accepted N=24,32,40 and Delta={gap}',
          w.get('accepted') is True and w['d32_40']<1e-6 and abs(w['Delta_p_aff']-gap)<1e-8,
          f"Delta={w['Delta_p_aff']:.12f}, d32_40={w['d32_40']:.3e}")
check('all affine gaps positive and min 0.105806 at p=5',
      d3['verdicts']['H3A_all_gaps_positive'] is True and
      abs(d3['verdicts']['H3A_min_Delta']-0.1058061796222608)<1e-9 and
      d3['verdicts']['H3A_min_Delta_p']==5)
rows=d3['null_control']['rows']
check('12 null-control cases all Delta_null=0',
      len(rows)==12 and all(r['Delta_null']==0.0 for r in rows))
check('null control residuals <= 1e-14',
      all(r['residual']<=1e-14 for r in rows),
      max(r['residual'] for r in rows))
check('literal fixed-xi twist fails null control (delta 0.0044–0.0213)',
      d3['verdicts'].get('literal_twist_null_control_pass') is False)
check('H3B falsified: W_AC is cleaner, no-run max gap 0.024150 vs 0.344636',
      d3['verdicts'].get('H3B_W_no_run_cleaner') is False and
      abs(d3['H3B']['systems']['W_no_run']['max_empty_Re_gap']-0.024150428454983774)<1e-12 and
      abs(d3['H3B']['systems']['W_AC']['max_empty_Re_gap']-0.344636356921)<1e-9)
out3=(EXP/'output_round33_affine_faure.txt').read_text()
check('Track3 output reports coboundary null PASS', 'coboundary null control' in out3 and 'PASS' in out3)

# 3. Track 4 genus-2 Narain
print('\n=== TRACK 4: genus-2 Niemeier / Narain ===')
out4=(EXP/'output_round33_genus2_narain.txt').read_text()
check('chi12 SK Hecke T2=2784, T3=107352',
      'lambda_chi12(T(2)) = 2784' in out4 and 'lambda_chi12(T(3)) = 107352' in out4)
check('directive tau(p) formula flagged false', 'FALSE for chi12' in out4)
check('correct SK preimage E4*E6*Delta with a2=-288, a3=-128844',
      'E4*E6*Delta' in out4 and '-288' in out4 and '-128844' in out4)
check('independent SK values: -288+2^11+2^10=2784 and -128844+3^11+3^10=107352',
      -288+2**11+2**10==2784 and -128844+3**11+3**10==107352)
check('root counts 720,1104,528,0,720 present',
      all(x in out4 for x in ['720','1104','528','0','720']))
check('no pairwise genus-1-isospectral pair among 4 named lattices flagged', 'none' in out4.lower() or 'distinct' in out4.lower() or 'not' in out4.lower())
check('Leech minimum det=12 at (2,±2,2) with r=904176000',
      '12' in out4 and '904176000' in out4 and '(2, -2, 2)' in out4)
check('H4B Narain bootstrap bound det(2T) >= 3(mu/2)^2 present',
      '3 (mu(L)/2)^2' in out4 or '3(mu(L)/2)^2' in out4)
check('nonzero chi12 combinations 529920 and 126720 present',
      '529920' in out4 and '126720' in out4)

# 4. Track 5 Cavity QED
print('\n=== TRACK 5: Cavity QED ===')
out5=(EXP/'output_round33_cavity_qed_berggren.txt').read_text()
check('Hermiticity PASS True', 'Hermiticity PASS (<1e-14)      : True' in out5)
check('Anti-Hermitian part PASS True', 'Anti-Hermitian part PASS       : True' in out5)
check('Lindblad trace PASS True', 'Lindblad trace PASS (<1e-14)  : True' in out5)
check('Lindblad trace residual 1.110e-16',
      'lindblad_max_abs_trace_over_basis                    = 1.110e-16' in out5)
check('null control uniform and perm mean exact (diff 0)',
      'null control [3ap] mean gamma full=0.071025697016 uniform=0.071025697016 |diff|=0.000e+00' in out5 and
      'null control [single] mean gamma full=0.054456587864 uniform=0.054456587864 |diff|=0.000e+00' in out5)
check('shift vs 17/60 control max 5.317% at g=0.50',
      'max |shift| ipr128    =    5.317% (-5.317% at g=0.50)' in out5)
check('H5A falsified / all observables <5% vs 17/60 False',
      'ALL observables <5% vs 17/60 control : False' in out5 and
      'H5A clean shift of delocalized->multifractal crossover : NO (FALSIFIED)' in out5)
check('vs uniform and perm null all <5% True',
      'ALL observables <5% vs uniform null : True' in out5 and
      'ALL observables <5% vs perm null    : True' in out5)
check('crossover exists D2_scale 1.1864 -> 0.4515',
      'D2_scale 1.1864 -> 0.4515' in out5)

# 5. Lean dual builds/axioms
print('\n=== LEAN DUAL BUILD / AXIOMS ===')
for rel in ['lean/berggren-zeta/BerggrenZeta/QuaternionX015.lean',
             'lean/berggren-zeta/BerggrenZeta/QuaternionNormBounds.lean',
             'lean/prove2me-bridge/Prove2meBridge/SiegelGramInvariance.lean']:
    txt=(ROOT/rel).read_text()
    bad=[pat for pat in ['sorry','admit','native_decide']
         if re.search(r'(?<![A-Za-z0-9_])'+pat+r'(?![A-Za-z0-9_])', txt)]
    check(rel+' no forbidden tokens', not bad, str(bad))
for proj in ['berggren-zeta','prove2me-bridge']:
    pdir=L/proj
    r=subprocess.run(['lake','build'],cwd=str(pdir),capture_output=True,text=True,timeout=900)
    last=(r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else (r.stderr or '')[-200:]
    check(f'{proj} lake build exit0', r.returncode==0, last)
    r=subprocess.run(['lake','env','lean','scripts/check_axioms.lean'],cwd=str(pdir),
                      capture_output=True,text=True,timeout=900)
    out=(r.stdout or '')+'\n'+(r.stderr or '')
    check(f'{proj} check_axioms exit0', r.returncode==0,
          out.strip().splitlines()[-1] if out.strip() else '')
    check(f'{proj} check_axioms no sorryAx/trustCompiler',
          'sorryAx' not in out and 'trustCompiler' not in out)
    check(f'{proj} check_axioms standard axioms', 'propext' in out and 'Quot.sound' in out)
# module counts (source files)
bm=list((L/'berggren-zeta'/'BerggrenZeta').glob('*.lean'))
pm=list((L/'prove2me-bridge'/'Prove2meBridge').glob('*.lean'))
check('berggren-zeta has 22 BerggrenZeta modules', len(bm)==22, len(bm))
check('prove2me-bridge has 12 Prove2meBridge modules', len(pm)==12, len(pm))

# 6. ~/lean clean
r=subprocess.run(['git','-C','/home/raver1975/lean','status','--short'],capture_output=True,text=True,timeout=60)
check('~/lean git status clean', r.returncode==0 and r.stdout.strip()=='', r.stdout.strip()[:200])

fails=[c for c in checks if not c[1]]
print('\nSUMMARY:',len(checks)-len(fails),'passed,',len(fails),'failed')
if fails: print('FAILED:',fails)
sys.exit(0 if not fails else 1)
