#!/usr/bin/env python3
"""Round 30 mandatory audit (Part A + Track 3): independent cross-checks."""
import importlib.util, json, math, os, re, subprocess, sys
from pathlib import Path
import numpy as np

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT/'experiments'
LEAN = ROOT/'lean'/'berggren-zeta'
checks = []
def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': '+str(detail) if detail else ''), flush=True)

# ---------- 1. Track 2 codec parity ----------
print('\n=== ROUND 30 TRACK 2: uint24 codec parity ===')
out2 = (EXP/'output_round30_leech24_rag_router.txt').read_text()
check('output reports exact 85900-byte tables', 'codec tables total = 85900 bytes' in out2)
check('output reports expected SHA-256 match',
      'codec tables total = 85900 bytes' in out2 and
      'expected SHA-256       = e7d3820defd865c667a3d1dd82c341e22980e5a3ca0984e74b9f872f7258558b' in out2 and
      'table SHA-256 exact match = True' in out2)
spec = importlib.util.spec_from_file_location('r29codec', str(EXP/'round29_llm_turyn_hessian.py'))
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
tab = mod.build_codec_tables()
check('independent codec table bytes == 85900', mod.codec_table_bytes(tab) == 85900,
      mod.codec_table_bytes(tab))
rng = np.random.default_rng(4242)
V = mod.sample_random_shell3(tab, 100, rng)
idx = mod.encode_many(V, tab['words'], tab['octad_m'], tab['dodecad_m'], tab['msg_to_oct'],
                       tab['msg_to_dod'], tab['triples'], tab['triple_rank'],
                       mod.OFF_B, mod.OFF_C, mod.OFF_D)
V2 = mod.decode_many(idx, tab['words'], tab['octad_m'], tab['dodecad_m'], tab['triples'],
                       mod.OFF_B, mod.OFF_C, mod.OFF_D)
check('independent 100-vector codec roundtrip exact', bool(np.all(V2 == V)) and
      bool(np.all((idx >= 0) & (idx < 16773120))))
check('Track2 report H2A per-24D Recall@10 0.3638 present', '0.3638' in out2)

# ---------- 2. Track 3 Fractal Weyl stability ----------
print('\n=== ROUND 30/31 TRACK 3: Weyl stability ===')
d30 = json.loads((EXP/'round30_weyl_resonances.json').read_text())
d31 = json.loads((EXP/'round31_weyl_resonances.json').read_text())
H = d31['H3A']
accepted = H['accepted_roots']
fails = H['stability_failures']
check('51 accepted roots', len(accepted) == 51 and H['n_accepted'] == 51)
check('all accepted have |s48-s64| < 1e-6', all(r['d48_64'] < 1e-6 for r in accepted),
      f"max={max(r['d48_64'] for r in accepted):.3e}")
check('90 stability failures all have |s48-s64| >= 1e-6',
      len(fails) == 90 and all(r['d48_64'] >= 1e-6 for r in fails),
      f"min={min(r['d48_64'] for r in fails):.3e}")
check('no stability failures accepted', all(not r['accepted'] for r in fails))
check('149 inside candidates, 51 accepted, 90 stability failures, 8 residual failures',
      H['n_inside_candidates'] == 149 and H['n_stability_failures'] == 90 and
      H['n_residual_failures'] == 8)
check('accepted max Im < 50', max(r['N64'][1] for r in accepted) < 50)
# Weyl fits
w = H['weyl_fits']['0.25']
check('Weyl [10,100] beta ≈ 0.996028', abs(w['10_100']['beta'] - 0.996028) < 1e-5,
      w['10_100']['beta'])
check('Weyl complete stable [10,49] beta ≈ 1.502629',
      abs(w['10_49_avail']['beta'] - 1.502629) < 1e-5,
      str(w.get('10_49_avail', {}).get('beta', 'missing')))
check('Round30 and Round31 H3A accepted root Im values identical',
      [r['N64'] for r in d30['H3A']['accepted_roots']] == [r['N64'] for r in accepted])
# H3B p=17,19,23
w30 = d30['H3B']['Delta_p_winners']; w31 = d31['H3B']['Delta_p_winners']
check('BGS gaps p=17,19,23 positive and in [0.2,0.25]',
      all(0.2 < float(w31[str(p)]) < 0.25 for p in [17,19,23]),
      str(w31))
check('BGS gaps equal between round30 and round31 JSON',
      all(abs(w30[str(p)]-w31[str(p)]) < 1e-15 for p in [17,19,23]))
check('runtime per prime present', all(str(p) in d31['H3B'].get('runtime_per_prime_seconds',{}) for p in [17,19,23]))

# ---------- 3. Track 4 S28 and f11 Hecke ----------
print('\n=== ROUND 30 TRACK 4: S28 / f11 Hecke ===')
out4 = (EXP/'output_round30_s28_gkp.txt').read_text()
check('S28 output shows 0 Hecke violations', 'violations=0' in out4 and 'Hecke multiplicativity' in out4)
check('S28 determinant nonzero present',
      '3032440064803570723061760000' in out4 or 'det(M) != 0: True' in out4)
check('f11 eta identity exact n<=200', 'Theta_O - Theta_I == 4 * f11 exactly for all 1<=n<=200: True' in out4)
check('f11 Hecke 601 pairs 0 violations',
      'coprime pairs mn<=200: tested=601, violations=0' in out4)
# independent eta^2 eta11^2 coefficient check vs printed first 15
m = re.search(r'f11 coefficients q\^1\.\.q\^15: \[([^\]]+)\]', out4)
printed = [int(x.strip()) for x in m.group(1).split(',')] if m else []
N = 15
coeff = [0]*(N+1)
# compute prod_{n>=1}(1-q^n)^2(1-q^{11n})^2 up to q^N then shift by q
poly = [0]*(N+1); poly[0]=1
factors = [n for n in range(1, N+1)] + [11*n for n in range(1, N//11+1)]
for k in factors:
    for _ in range(2):
        new = poly[:]
        for i in range(N+1-k):
            new[i+k] -= poly[i]
        poly = new
# shift q
f11 = [0] + poly[:N]
check('independent f11 coefficients match printed first 15', f11[1:16] == printed,
      f"{f11[1:16]} vs {printed}")

# ---------- 4. Track 5 H5B chirp recovery ----------
print('\n=== ROUND 30 TRACK 5: chirp deconvolution ===')
out5 = (EXP/'output_round30_cavity_ruelle_benchtop.txt').read_text()
errs = [float(x) for x in re.findall(r'error vs lossy\s*=\s*([0-9.]+)%', out5)]
check('H5B two bands recovered <1.5% vs lossy', len(errs) == 2 and max(errs) < 1.5, str(errs))
check('H5B verdict PASS present', 'H5B VERDICT: PASS' in out5)
check('OpenSCAD wall >=2.4mm check present', 'min_wall_thickness=2.400 mm (>=2.4: PASS)' in out5)

# ---------- 5. Lean dual build/axioms ----------
print('\n=== DUAL LEAN BUILD / AXIOMS ===')
for proj, modules in [('berggren-zeta', ['InducedJumpMap.lean']),
                        ('prove2me-bridge', ['GenericPoleCancellation.lean'])]:
    pdir = ROOT/'lean'/proj
    for mod in modules:
        txt = ''
        if proj == 'berggren-zeta':
            txt = (pdir/'BerggrenZeta'/mod).read_text()
        else:
            txt = (pdir/'Prove2meBridge'/mod).read_text()
        bad = [pat for pat in ['sorry','admit','native_decide']
               if re.search(r'(?<![A-Za-z0-9_])'+pat+r'(?![A-Za-z0-9_])', txt)]
        check(f'{proj}/{mod} no forbidden tokens', not bad, str(bad))
    r = subprocess.run(['lake','build'], cwd=str(pdir), capture_output=True, text=True, timeout=900)
    last = (r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else (r.stderr or '')[-200:]
    check(f'{proj} lake build exit0', r.returncode == 0, last)
    r = subprocess.run(['lake','env','lean','scripts/check_axioms.lean'], cwd=str(pdir),
                        capture_output=True, text=True, timeout=900)
    out = (r.stdout or '') + (r.stderr or '')
    check(f'{proj} check_axioms exit0', r.returncode == 0,
          out.strip().splitlines()[-1] if out.strip() else '')
    check(f'{proj} check_axioms no sorry/trustCompiler',
          'sorryAx' not in out and 'trustCompiler' not in out)
    check(f'{proj} check_axioms standard axioms', 'propext' in out and 'Quot.sound' in out)

# ---------- 6. ~/lean clean ----------
r = subprocess.run(['git','-C','/home/raver1975/lean','status','--short'],
                    capture_output=True, text=True, timeout=60)
check('~/lean git status clean', r.returncode == 0 and r.stdout.strip() == '', r.stdout.strip()[:200])

fails = [c for c in checks if not c[1]]
print('\nSUMMARY:', len(checks)-len(fails), 'passed,', len(fails), 'failed')
if fails: print('FAILED:', fails)
sys.exit(0 if not fails else 1)
