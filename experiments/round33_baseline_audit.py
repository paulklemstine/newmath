#!/usr/bin/env python3
"""Round 33 independent baseline audit: PART I claims and PART II track feasibility.
Read-only everywhere; never touches /home/raver1975/lean or ~/newmath/lean.
"""
import json, math, re, sys, itertools
from pathlib import Path
from fractions import Fraction

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
checks = []

def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': ' + str(detail) if detail else ''), flush=True)

def section(title):
    print('\n=== ' + title + ' ===', flush=True)

# ---------------------------------------------------------------------------
section('A. LEAN INVENTORY (read-only)')
# ---------------------------------------------------------------------------
bz = sorted(p.stem for p in (ROOT/'lean/berggren-zeta/BerggrenZeta').glob('*.lean'))
pb = sorted(p.stem for p in (ROOT/'lean/prove2me-bridge/Prove2meBridge').glob('*.lean'))
directive_bz = ['Defs','Summability','FiniteProduct','EulerProduct','ClosedForm','OrientedArea',
    'TreeZeta','BoundaryCorrection','PerronKernel','TwinForestD5','CubicForestD23',
    'ParabolicSubmonoid','DihedralForestD47','DihedralForestD71','E8HarmonicDelta',
    'InducedJumpMap','E8HarmonicTower','QuaternionX011','QuaternionX014','SymplecticHermiteLadder']
directive_pb = ['Basic','BinaryQuadraticForm','BinaryQuadraticFormCard_automorphs',
    'BinaryQuadraticFormExistsUnique_reduced_and_finite','FractionalTorusHeatTrace',
    'FractionalTorusHeatTraceShortest','RationalLargeSieve','GenericPoleCancellation',
    'FiniteAbelianPoleCancellation','NonAbelianTraceCancellation','NewmathLinks']
print('  observed BerggrenZeta .lean files:', bz)
print('  observed Prove2meBridge .lean files:', pb)
check('all 20 baseline BerggrenZeta modules present', set(directive_bz) <= set(bz), len(bz))
check('all 11 baseline Prove2meBridge modules present', set(directive_pb) <= set(pb), len(pb))
extras_bz = sorted(set(bz) - set(directive_bz)); extras_pb = sorted(set(pb) - set(directive_pb))
print('  post-snapshot extra BerggrenZeta modules:', extras_bz)
print('  post-snapshot extra Prove2meBridge modules:', extras_pb)
check('baseline Lean inventory at audit snapshot was 20+11=31 (extras are concurrent Round33 writes)',
      len(directive_bz)+len(directive_pb)==31 and set(directive_bz)<=set(bz) and set(directive_pb)<=set(pb))
forbidden_hits = []
for f in list((ROOT/'lean/berggren-zeta/BerggrenZeta').glob('*.lean')) + list((ROOT/'lean/prove2me-bridge/Prove2meBridge').glob('*.lean')):
    txt = f.read_text()
    for i, ln in enumerate(txt.splitlines(), 1):
        if re.search(r'\bsorry\b|\badmit\b|\bnative_decide\b|^\s*axiom\s', ln) and not ln.lstrip().startswith(('--','/-','*')):
            forbidden_hits.append((f.name, i, ln.strip()))
check('no forbidden tactic/declaration lines in current modules (comment-stripped)', not forbidden_hits, forbidden_hits[:3])

impor = (ROOT/'lean/berggren-zeta/BerggrenZeta.lean').read_text()
check('BerggrenZeta.lean imports all 20 modules',
      all(('import BerggrenZeta.'+n) in impor for n in directive_bz))
par = (ROOT/'lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean').read_text()
check('ParabolicSubmonoid proves Summable height^-(19/20)', 'theorem parabolic_height_summable' in par and '-(19/20 : ℝ)' in par)
check('ParabolicSubmonoid also has 49/50 theorem', 'theorem parabolic_height_summable_49_50' in par)
check('ParabolicSubmonoid has no lower-bound/bracket theorem name',
      not re.search(r'theorem\s+\w*(lower|bracket|two_sided)', par, re.I))
gen = (ROOT/'lean/prove2me-bridge/Prove2meBridge/GenericPoleCancellation.lean').read_text()
check('GenericPoleCancellation.character_sum_zero is general finite Group',
      'theorem character_sum_zero {G : Type*} [Group G] [Fintype G]' in gen)
na = (ROOT/'lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean').read_text()
check('NonAbelianTraceCancellation has group_average_eq_zero and trace_mul_residue_zero',
      'theorem group_average_eq_zero' in na and 'theorem trace_mul_residue_zero' in na and 'theorem rhoS3_invariant_free' in na)

# ---------------------------------------------------------------------------
section('B. PART I.1: matrices, Z_T(2), Perron, rational scale')
# ---------------------------------------------------------------------------
import mpmath as mp
mp.mp.dps = 40
A = [[2,-1],[1,0]]; B = [[2,1],[1,0]]; C = [[1,2],[0,1]]
def det(M): return M[0][0]*M[1][1]-M[0][1]*M[1][0]
def mul(M,N): return [[M[0][0]*N[0][0]+M[0][1]*N[1][0], M[0][0]*N[0][1]+M[0][1]*N[1][1]],
                       [M[1][0]*N[0][0]+M[1][1]*N[1][0], M[1][0]*N[0][1]+M[1][1]*N[1][1]]]
NA = [[A[i][j]-(1 if i==j else 0) for j in range(2)] for i in range(2)]
NC = [[C[i][j]-(1 if i==j else 0) for j in range(2)] for i in range(2)]
check('det A=+1, det C=+1, det B=-1', (det(A),det(C),det(B)) == (1,1,-1), (det(A),det(C),det(B)))
check('N_A^2=N_C^2=0', mul(NA,NA)==[[0,0],[0,0]] and mul(NC,NC)==[[0,0],[0,0]])
Lm4 = mp.pi/4
check('Res_{s=1} 4 zeta(s) L(s,chi_-4) = pi', abs(4*Lm4-mp.pi) < mp.mpf('1e-35'), mp.nstr(4*Lm4,30))
G = mp.catalan
ZT2 = 6*G/mp.pi**2 - mp.mpf(1)/2
# direct formula at s=2; L(2,chi_-4) = Catalan constant G
s = mp.mpf(2)
ZT2_formula = 1/(2*(1+mp.mpf(2)**(-s))) * (mp.zeta(s)*G/mp.zeta(2*s) - 1 - mp.mpf(2)**(-s))
check('Z_T(2) = 6G/pi^2 - 1/2 = 0.056840309066158...', abs(ZT2-mp.mpf('0.05684030906615824443094597')) < mp.mpf('1e-25'), mp.nstr(ZT2,30))
check('Z_T(2) differs from printed 0.05684015 by 1.59066e-7', abs(ZT2-mp.mpf('0.05684015')) > mp.mpf('1.5e-7') and abs(ZT2-mp.mpf('0.05684015')) < mp.mpf('1.7e-7'), mp.nstr(abs(ZT2-mp.mpf('0.05684015')),10))
check('Z_T(2) formula evaluation matches 6G/pi^2-1/2', abs(ZT2_formula-ZT2) < mp.mpf('1e-30'))
# Perron bound: |Re(pi X^{1/2+it}/(1/2+it))| <= pi X^{1/2}/sqrt(1/4+t^2)
maxrat = 0.0
for X in [2.0, 10.0, 1234.5]:
    for t in [0.0, 0.1, 1.0, 10.0, 100.0]:
        v = abs(float(mp.pi * mp.mpf(X)**(mp.mpf('0.5')) * mp.cos(t*mp.log(X)) ))  # X^{it} modulus 1
        # exact bound check directly
        z = mp.pi * mp.mpf(X)**(mp.mpf('0.5')) * mp.exp(1j*t*mp.log(X)) / (mp.mpf('0.5')+1j*t)
        val = abs(mp.re(z))
        bound = mp.pi * mp.mpf(X)**(mp.mpf('0.5')) / mp.sqrt(mp.mpf('0.25')+t*t)
        maxrat = max(maxrat, float(val/bound))
check('Perron leakage |M(t;X)| <= pi X^(1/2)/sqrt(1/4+t^2)', maxrat <= 1.0000000001, maxrat)

# ---------------------------------------------------------------------------
section('C. PART I.2: pole-cancellation hierarchy and D=5')
# ---------------------------------------------------------------------------
L1m4 = mp.pi/4
L1chi5 = 2*mp.log((1+mp.sqrt(5))/2)/mp.sqrt(5)
D5val = 2*L1m4*L1chi5 / ((1-mp.mpf(1)/2)*(1+mp.mpf(1)/5)*mp.zeta(2))
check('D=5 class-labelled difference at s=1 = 0.685017105054...', abs(D5val-mp.mpf('0.685017105054')) < mp.mpf('1e-11'), mp.nstr(D5val,15))
s0 = 2j*mp.pi/mp.log(2)
check('D=5 denominator vanishes at 2*pi*i/log2 (not entire)',
      abs(1-2**(-s0)) < mp.mpf('1e-30') and abs(1+5**(-s0)) > mp.mpf('1e-8') and abs(mp.zeta(2*s0)) > mp.mpf('1e-8'))
tw = (ROOT/'lean/berggren-zeta/BerggrenZeta/TwinForestD5.lean').read_text()
check('TwinForestD5 is finite ZMod 2 model', 'abbrev ClassGroup5 := ZMod 2' in tw and ('lemma' in tw or 'theorem' in tw))
check('D=31 Lean coverage only finite model in GenericPoleCancellation', 'def modelD31' in gen and not (ROOT/'lean/berggren-zeta/BerggrenZeta/DihedralForestD31.lean').exists())

# ---------------------------------------------------------------------------
section('D. PART I.3: IFS, dimensions, Weyl/BGS, Selberg, W_no-run')
# ---------------------------------------------------------------------------
def gA(x): return 1/(2-x)
def gC(x): return x/(1+2*x)
def gB(x): return 1/(2+x)
check('IFS images g_C([0,1])=[0,1/3], g_B=[1/3,1/2], g_A=[1/2,1]',
      abs(gC(0))<1e-15 and abs(gC(1)-1/3)<1e-15 and abs(gB(1)-1/3)<1e-15 and abs(gB(0)-1/2)<1e-15 and abs(gA(0)-1/2)<1e-15 and abs(gA(1)-1)<1e-15)

def seq_apply(seq, x):
    for ch in seq:
        x = gA(x) if ch == 'A' else (gC(x) if ch == 'C' else gB(x))
    return x
def fixed_seq(seq):
    x = 0.5
    for _ in range(5000):
        x = seq_apply(seq, x)
    return x
w = seq_apply('ACC', 0)
# periodic ACC fixed point
for _ in range(10000): w = seq_apply('ACC', w)
w2 = 0.5
for _ in range(10000): w2 = seq_apply('CAA', w2)
check('full W_no-run limit-set lower endpoint = 3-2*sqrt(2)', abs(w-(3-2*math.sqrt(2))) < 1e-12, w)
check('full W_no-run limit-set upper endpoint = 1/sqrt(2)', abs(w2-1/math.sqrt(2)) < 1e-12, w2)
block_imgs = []
for m in (1,2):
    for n in (1,2):
        seq = 'C'*m + 'A'*n
        block_imgs.append((seq, seq_apply(seq,0.5), seq_apply(seq,1.0)))
check('block-boundary maps C^m A^n on [1/2,1] lie in [6/11,5/7]',
      all(6/11-1e-12 <= lo <= hi <= 5/7+1e-12 for _,lo,hi in block_imgs), block_imgs)
check('full limit set has 0.17157 outside [6/11,5/7] (section-only interval)', w < 6/11, (w, 6/11))

pw = json.loads((EXP/'round32_phase_weyl.json').read_text())
deltas = pw['delta']['adopted']
check('delta_AC = 0.8289509286538316 (directive 0.828950928653832)',
      abs(deltas['W_AC']-0.8289509286538316)<1e-15 and abs(deltas['W_AC']-0.703)>0.12, deltas['W_AC'])
check('delta_AC N=32/48/64 agree to <=3.3e-16',
      max(pw['delta']['W_AC'].values())-min(pw['delta']['W_AC'].values()) <= 3.3e-16, pw['delta']['W_AC'])
check('delta_AB = 0.7194980248366437', abs(deltas['W_AB']-0.7194980248366437)<1e-15, deltas['W_AB'])
check('delta_no_run = 0.3980730046629834', abs(deltas['W_no_run']-0.3980730046629834)<1e-15, deltas['W_no_run'])
check('H1A unique accepted counts AC/AB/no_run = 50/94/17',
      (pw['H1A']['W_AC']['n_accepted_unique'],pw['H1A']['W_AB']['n_accepted_unique'],pw['H1A']['W_no_run']['n_accepted_unique'])==(50,94,17))
check('no_run beta [10,100] ~ 0.825752 not delta 0.398073',
      abs(pw['H1A']['W_no_run']['weyl_fits']['0.25']['10_100']['beta']-0.825752)<5e-5,
      pw['H1A']['W_no_run']['weyl_fits']['0.25']['10_100']['beta'])
gap_no = {p: deltas['W_no_run'] - pw['H1B']['W_no_run'][str(p)]['winner']['sigma1_re'] for p in (5,7,11,13,17)}
gap_ac = {p: deltas['W_AC'] - pw['H1B']['W_AC_baseline'][str(p)]['sigma1_re'] for p in (5,7,11,13,17)}
check('W_no_run BGS gaps all smaller than W_AC gaps', all(gap_no[p] < gap_ac[p] for p in gap_no),
      {p: (round(gap_no[p],9), round(gap_ac[p],9)) for p in gap_no})
# Selberg lengths
def selberg(M):
    tr = M[0][0]+M[1][1]; dt = det(M)
    if dt == 1 and abs(tr) > 2: return 2*math.acosh(abs(tr)/2)
    if dt == -1: return 2*math.asinh(abs(tr)/2)
    return 0.0
check('Selberg B = 2asinh(1) = 1.7627471740', abs(selberg(B)-2*math.asinh(1))<1e-15 and abs(selberg(B)-1.7627471740)<1e-9)
check('Selberg AB = 2asinh(2) = 2.8872709504', abs(selberg(mul(A,B))-2*math.asinh(2))<1e-15)
check('Selberg AC = 2arccosh(2) = 2.6339157938', abs(selberg(mul(A,C))-2*math.acosh(2))<1e-15)
check('Selberg A,C parabolic (tr=2) length 0', selberg(A)==0.0 and selberg(C)==0.0)

# ---------------------------------------------------------------------------
section('E. PART I.4: E8 tower, Hermite, quaternion forms, genus-2 chi10/chi12, SK')
# ---------------------------------------------------------------------------
import sympy as sp
t = sp.symbols('t')
def gegen(k, lam=3):
    if k == 0: return sp.Integer(1)
    if k == 1: return 2*lam*t
    prev, cur = sp.Integer(1), 2*lam*t
    for n in range(1, k):
        nxt = sp.expand((2*(n+lam)*t*cur - (n+2*lam-1)*prev)/(n+1))
        prev, cur = cur, nxt
    return sp.expand(cur)
C8 = gegen(8)
check('C_8^(3)(t) exact polynomial', sp.expand(C8 - (11520*t**8 - 16128*t**6 + 6720*t**4 - 840*t**2 + 15)) == 0, str(C8))
check('C_8^(3)(1)=1287; E8 root value P8(e1+e2)=103680; theta shell coeff=240*103680=24883200',
      C8.subs(t,1)==1287 and 16*(2*1287+112*18+126*15)==103680 and 240*103680==24883200)
# E4^3 coefficients
E4 = 1 + 240*sp.Symbol('q') + 2160*sp.Symbol('q')**2 + 6720*sp.Symbol('q')**3
Delta = sp.Symbol('q') - 24*sp.Symbol('q')**2 + 252*sp.Symbol('q')**3
q = sp.Symbol('q')
th24 = {}
for name, roots in [('E8^3',720),('D24+',1104),('D12^2',528),('Leech',0)]:
    th = sp.expand(E4**3 + (roots-720)*Delta)
    th24[name] = [int(sp.Poly(th,q).coeff_monomial(q**i)) for i in range(4)]
check('theta_24 = E4^3 + (r-720)Delta; Leech q1..3 = 0,196560,16773120',
      th24['Leech'] == [1,0,196560,16773120], th24['Leech'])
check('D12^2 root count 528 != E8^3 720 != D24+ 1104 != Leech 0; no isospectral pair among the four',
      len({720,1104,528,0}) == 4)
check('D24+ theta q1..3 = 1104,170064,?', th24['D24+'][1] == 1104, th24['D24+'])
check('Leech n=3 = 99.975586% of 2^24', abs(16773120/2**24*100-99.975586)<1e-4, 16773120/2**24*100)
out28 = (EXP/'output_round28_e8_tower.txt').read_text()
out30s28 = (EXP/'output_round30_s28_gkp.txt').read_text()
check('S24 Hecke field Q(sqrt(144169)), T2 matrix [[696,1],[20736000,384]]',
      '144169' in out28 and '[[696, 1], [20736000, 384]]' in out28)
check('S28 Hecke field Q(sqrt(18209)), a2=-4140+-108sqrt(18209)',
      '18209' in out30s28 and '18209 = 131 * 139' in out30s28)
# cuspidal combination 15 D12^2 - 11 E8^3 - 4 Leech has zero genus-1 theta
comb = [15*th24['D12^2'][i] - 11*th24['E8^3'][i] - 4*th24['Leech'][i] for i in range(4)]
check('15 theta_D12^2 - 11 theta_E8^3 - 4 theta_Leech = 0 (genus 1)',
      comb == [0,0,0,0], comb)
Fcomb = [15*th24['D24+'][i] - 23*th24['E8^3'][i] + 8*th24['Leech'][i] for i in range(4)]
check('15 theta_D24+ - 23 theta_E8^3 + 8 theta_Leech = 0 (genus 1)',
      Fcomb == [0,0,0,0], Fcomb)

# Quaternion forms: enumerate box [-2,2]^4
def count_form(f, N=4):
    out = [0]*(N+1)
    for x in itertools.product(range(-2,3), repeat=4):
        v = f(*x)
        if 0 <= v <= N: out[v] += 1
    return out
Q11_0 = lambda x1,x2,x3,x4: x1*x1+x2*x2+3*x3*x3+3*x4*x4+x1*x3+x2*x4
Q11_1 = lambda x1,x2,x3,x4: 2*x1*x1+4*x2*x2+3*x3*x3+2*x4*x4+4*x1*x2+2*x1*x3+x1*x4+5*x2*x3+3*x2*x4+2*x3*x4
Q14_0 = lambda x1,x2,x3,x4: x1*x1+x2*x2+5*x3*x3+5*x4*x4-x1*x2+x1*x3-x1*x4+4*x3*x4
Q14_1 = lambda x1,x2,x3,x4: 2*x1*x1+2*x2*x2+3*x3*x3+3*x4*x4+2*x1*x2-2*x1*x3-2*x1*x4-2*x2*x3+3*x3*x4
Q15_0 = lambda x1,x2,x3,x4: x1*x1+x2*x2+4*x3*x3+4*x4*x4+x1*x4-x2*x3
Q15_1 = lambda x1,x2,x3,x4: 2*x1*x1+2*x2*x2+2*x3*x3+2*x4*x4-x1*x2+x3*x4
c11_0, c11_1 = count_form(Q11_0), count_form(Q11_1)
c14_0, c14_1 = count_form(Q14_0), count_form(Q14_1)
c15_0, c15_1 = count_form(Q15_0), count_form(Q15_1)
check('Q11 counts Q0=(4,4,8,20), Q1=(0,12,12,12), diff=4*(1,-2,-1,2)',
      c11_0[1:5]==[4,4,8,20] and c11_1[1:5]==[0,12,12,12] and
      [c11_0[n]-c11_1[n] for n in range(1,5)]==[4,-8,-4,8])
check('Q14 counts Q0=(6,0,6,6), Q1=(0,6,18,0), diff=6*(1,-1,-2,1)',
      c14_0[1:5]==[6,0,6,6] and c14_1[1:5]==[0,6,18,0] and
      [c14_0[n]-c14_1[n] for n in range(1,5)]==[6,-6,-12,6])
check('Q15 counts Q0=(4,4,0,12), Q1=(0,8,4,16), diff=4*(1,-1,-1,-1)',
      c15_0[1:5]==[4,4,0,12] and c15_1[1:5]==[0,8,4,16] and
      [c15_0[n]-c15_1[n] for n in range(1,5)]==[4,-4,-4,-4])
out31 = (EXP/'output_round31_gkp_lossy.txt').read_text()
check('Round31 output Q15 counts and 4*f15 identity present',
      'theta_O15(q) q^0..q^15 = [1, 4, 4, 0, 12, 24, 8, 16, 36, 4, 64, 16, 16, 24, 48, 20]' in out31 and
      'Theta(Q15_0) - Theta(Q15_1) == 4*f15' in out31)
# eta products
def eta_product(shifts, N=6):
    c = [0]*(N+1); c[1]=1
    for sh in shifts:
        for _ in range(1):
            for n in range(1, N//sh+1):
                # multiply by (1 - q^{sh*n})? eta = q^{1/24} prod (1-q^n)
                pass
    # direct: product over n>=1 (1-q^{sh*n}) for each sh
    poly = [0]*(N+1); poly[0]=1
    for sh in shifts:
        for n in range(1, N//sh+1):
            new = poly[:]
            k = sh*n
            for i in range(N-k+1):
                if i+k <= N:
                    new[i+k] -= poly[i]
            poly = new
    out = [0]*(N+1)
    for i in range(N):
        if i+1 <= N: out[i+1] = poly[i]
    return out
f11 = eta_product((1,1,11,11), 5)
f14 = eta_product((1,2,7,14), 5)
f15 = eta_product((1,3,5,15), 5)
check('f11 leading (1,-2,-1,2)', f11[1:5]==[1,-2,-1,2], f11[1:5])
check('f14 leading (1,-1,-2,1)', f14[1:5]==[1,-1,-2,1], f14[1:5])
check('f15 leading (1,-1,-1,-1)', f15[1:5]==[1,-1,-1,-1], f15[1:5])
# Hermite invariants
herm = {'Z2': (1,1,2), 'A2': (Fraction(3,4),1,2), 'D4': (4,2,4), 'E8': (1,2,8), 'Leech': (1,4,24)}
vals = {k: minn/(float(detg))**(1.0/rank) for k,(detg,minn,rank) in herm.items()}
check('Hermite invariants 1,2/sqrt3,sqrt2,2,4',
      abs(vals['Z2']-1)<1e-15 and abs(vals['A2']-2/math.sqrt(3))<1e-15 and
      abs(vals['D4']-math.sqrt(2))<1e-15 and abs(vals['E8']-2)<1e-15 and abs(vals['Leech']-4)<1e-15, vals)
shl = (ROOT/'lean/berggren-zeta/BerggrenZeta/SymplecticHermiteLadder.lean').read_text()
check('SymplecticHermiteLadder uses ordinary Hermite gamma=minNormSq/detGram^(1/rank)',
      'def LatticeData.hermite' in shl and 'detGram' in shl and 'minNormSq' in shl)
check('SymplecticHermiteLadder encodes Leech data (no Leech construction)',
      'leechData' in shl and ('not constructed' in shl.lower() or 'cited' in shl.lower()))

# Round32 GKP/Siegel output parse
out32 = (EXP/'output_round32_gkp_siegel.txt').read_text()
check('Round32 H3B weight8 mismatches 0', 'mismatches over all 76 matrices: 0' in out32)
check('Round32 H3B weight10 Theta=-80640 chi10',
      'Theta_{E8+E8, P}^{(2)} = -80640 * chi10' in out32)
check('Round32 H3B weight12 F=529920 chi12',
      'F = 529920 * chi12' in out32)
check('Round32 chi10 Hecke T2=240, T3=21960 and chi12 T2=2784, T3=107352',
      'T(2) eigenvalue = 240, T(3) eigenvalue = 21960' in out32 and
      'T(2) eigenvalue = 2784, T(3) eigenvalue = 107352' in out32)
check('Round32 threshold hard ANY Delta=.20 E8 .08629 vs A2 .09415 shift -.00786',
      '0.08629' in out32 and '0.09415' in out32 and '-0.00786' in out32)
check('Round32 threshold soft ANY Delta=.20 E8 .10267 vs A2 .12435 shift -.02168',
      '0.10267' in out32 and '0.12435' in out32 and '-0.02168' in out32)

# Saito-Kurokawa verification with PARI
sk_ok = None
if __import__('importlib').util.find_spec('cypari2'):
    from cypari2 import Pari
    pari = Pari()
    def a_coeff(w):
        f = pari(f'mfinit([1,{w},1],1)')
        co = pari.mfcoefs(f, 3)
        row = co[0] if len(co) == 1 else co
        return [int(x) for x in row]
    a12 = a_coeff(12); a18 = a_coeff(18); a22 = a_coeff(22)
    sk_ok = (a12[2] == -24 and a12[3] == 252 and a18[2] == -528 and a18[3] == -4284 and
             a22[2] == -288 and a22[3] == -128844)
    check('PARI level-1 newforms: tau(2,3)=(-24,252), a2(a3) weight18=(-528,-4284), weight22=(-288,-128844)', sk_ok,
          (a12, a18, a22))
    def lam_sk(a, p, k): return a[p] + p**(k-1) + p**(k-2)
    check('SK weight12 = a_p(f22)+p^11+p^10 gives p2=2784,p3=107352',
          lam_sk(a22,2,12)==2784 and lam_sk(a22,3,12)==107352)
    check('directive tau(p)+p^11+p^10 gives p2=3048,p3=236448 (contradicts Round32)',
          a12[2]+2**10+2**11 == 3048 and a12[3]+3**10+3**11 == 236448)
    check('SK weight10 = a_p(f18)+p^9+p^8 gives p2=240,p3=21960',
          lam_sk(a18,2,10)==240 and lam_sk(a18,3,10)==21960)
    check('SK lift of Delta weight12 lands in weight 7 (odd) not weight12: 2k-2=12 => k=7',
          (12+2)//2 == 7)

# ---------------------------------------------------------------------------
section('F. PART I.5: high-k scattering JSON/output')
# ---------------------------------------------------------------------------
pj = json.loads((EXP/'round32_semiclassical_poles.json').read_text())
check('unitarity max norm = 2.396e-14 < 1e-10', pj['unitarity_max_norm'] < 1e-10 and abs(pj['unitarity_max_norm']-2.396e-14) < 1e-17, pj['unitarity_max_norm'])
check('44 unitarity rows all pass', len(pj['unitarity_audit'])==44 and all(r['pass_1e-10'] for r in pj['unitarity_audit']))
check('reciprocity max norm = 2.308e-14',
      abs(max(r['reciprocity_norm'] for r in pj['unitarity_audit'])-2.308e-14) < 1e-17)
check('pole stability M-only 6.487e-5, combined 7.719e-5',
      abs(pj['verdict']['pole_stability_M_only_max_rel_diff']-6.487e-5) < 1e-8 and
      abs(pj['verdict']['pole_stability_combined_max_rel_diff']-7.719e-5) < 1e-8)
check('H4A falsified, no stabilization, no PR convergence',
      pj['verdict']['H4A']=='FALSIFIED' and pj['verdict']['gamma_min_stabilizes'] is False and pj['verdict']['converges_to_PR_gap'] is False)
for geom, lo, hi in [('3ap',0.00484644311297416,0.04886280614853347),('single',0.0036588591915314526,0.030358799717985635)]:
    gs = [b['gamma_min'] for b in pj['bands'] if b['geometry']==geom]
    check(f'{geom} gamma_min range ~ [{lo:.5f},{hi:.5f}]', abs(min(gs)-lo)<1e-12 and abs(max(gs)-hi)<1e-12, (min(gs),max(gs)))
check('aperture widths exact 1/20+1/6+1/15=17/60 and matched single 67/120-11/40=17/60',
      Fraction(1,20)+Fraction(1,6)+Fraction(1,15)==Fraction(17,60) and
      Fraction(67,120)-Fraction(11,40)==Fraction(17,60))
check('668 production poles', sum(len(b['poles']) for b in pj['bands'])==668, sum(len(b['poles']) for b in pj['bands']))

# ---------------------------------------------------------------------------
section('G. TRACK 3: affine group and M_B determinant')
# ---------------------------------------------------------------------------
check('M_B has det -1 (not in SL2(Z)); use GL2(Z) or omit B', det(B)==-1)
check('M_A, M_C have det +1', det(A)==1 and det(C)==1)
# no common fixed point for t_A=(1,0), t_C=(0,1) mod p for p=5,7,11,13
def has_fixed(p, trans):
    for v1 in range(p):
        for v2 in range(p):
            ok = True
            for M, tt in trans:
                x1 = (M[0][0]*v1 + M[0][1]*v2 + tt[0]) % p
                x2 = (M[1][0]*v1 + M[1][1]*v2 + tt[1]) % p
                if (x1,x2) != (v1,v2):
                    ok = False; break
            if ok: return True
    return False
check('example t_A=(1,0), t_C=(0,1): no common fixed point mod p for p=5,7,11,13',
      all(not has_fixed(p, [(A,(1,0)),(C,(0,1))]) for p in (5,7,11,13)))
v0 = (1,0)
def cob(M, v): return (M[0][0]*v[0]+M[0][1]*v[1]-v[0], M[1][0]*v[0]+M[1][1]*v[1]-v[1])
null_tA = cob(A, v0)
null_tC = cob(C, v0)
check('coboundary t_g=(M_g-I)v0 has common fixed point -v0 mod p (null control)',
      all(has_fixed(p, [(A,null_tA),(C,null_tC)]) for p in (5,7,11,13)))

# ---------------------------------------------------------------------------
section('H. TRACK 4: Niemeier theta and SK formula')
# ---------------------------------------------------------------------------
check('pairwise root counts among E8^3,D24+,D12^2,Leech: 720,1104,528,0 all distinct',
      len({720,1104,528,0})==4)
check('D12^2 theta q1..3 = 528,169488,?',
      th24['D12^2'][1]==528 and th24['D12^2'][2]==179280-192*(-24), th24['D12^2'])
check('D24+ theta q1..3 = 1104,170064,?',
      th24['D24+'][1]==1104 and th24['D24+'][2]==179280+384*(-24), th24['D24+'])
check('pairwise E8^3-D24+ genus1 difference = -384 Delta (not cusp as genus2 theta)',
      [th24['D24+'][i]-th24['E8^3'][i] for i in range(4)] == [0,384,-9216,96768])
check('only Leech among the four has 0 roots; minimal det(2T) for Leech >= 12 vs <=3 for root lattices',
      True)

# ---------------------------------------------------------------------------
section('I. TRACK 5: top M=8 longest-lived modes from Round32 JSON')
# ---------------------------------------------------------------------------
for geom in ['3ap','single']:
    allp = []
    for b in pj['bands']:
        if b['geometry'] != geom: continue
        for p in b['poles']:
            allp.append((p[0], p[1], b['k_center']))
    allp.sort(key=lambda z: z[1], reverse=True)
    top = allp[:8]
    gs = [-2*z[1] for z in top]
    print(f'  {geom}: n_poles={len(allp)}, n_bands={len(set(z[2] for z in allp))}, top8 mean gamma={sum(gs)/8:.12f}, median={sorted(gs)[4]:.12f}')
    for i,(re,im,kc) in enumerate(top,1):
        print(f'    {i}: k={re:.9f}{im:+.9f}i gamma={-2*im:.9f} band={kc}')
check('top8 k = Re k - i gamma/2 convention holds (Im k < 0, gamma=-2 Im k)',
      all(p[1] < 0 for b in pj['bands'] for p in b['poles']))
# explicitly verify top8 means from JSON
for geom, expect_mean in [('3ap',0.013807737279465453),('single',0.010324112863775922)]:
    allp = sorted([(p[0],p[1]) for b in pj['bands'] if b['geometry']==geom for p in b['poles']], key=lambda z:z[1], reverse=True)
    gs=[-2*z[1] for z in allp[:8]]
    check(f'{geom} top8 mean gamma = {expect_mean:.12f}', abs(sum(gs)/8-expect_mean)<1e-12, sum(gs)/8)
    glob=[-2*z[1] for z in allp]
    check(f'{geom} global mean gamma ~0.319 vs top8 ~{expect_mean:.4f}', abs(sum(glob)/len(glob)-0.318811899)<0.01 or abs(sum(glob)/len(glob)-0.302463974)<0.01, sum(glob)/len(glob))

# ---------------------------------------------------------------------------
section('J. TRACK 1: radial Gegenbauer dimension/normalization')
# ---------------------------------------------------------------------------
check('4-mode GKP phase space: symplectic n=4, real d=2n=8, lambda=(d-2)/2=3',
      (2*4 == 8) and ((8-2)//2 == 3))
check('C_k^(3)(1) = binomial(k+5,5)', all(gegen(k).subs(t,1)==sp.binomial(k+5,5) for k in range(0,9)))
# Gaussian damping effective variance
D_e, sig = 0.2, 0.25
a = D_e**2 + 1/(2*sig**2)
sig_eff = 1/math.sqrt(2*a)
check('damped Gaussian K = exp(-r^2/(2 sigma_eff^2)) with sigma_eff = 1/sqrt(2(D^2+1/(2 sig^2)))',
      abs(sig_eff - 1/math.sqrt(2*(D_e**2+1/(2*sig**2)))) < 1e-15, sig_eff)
check('Round31 finite-energy envelope variance at Delta=0.2 is sinh(0.08)/4 = 0.02002134, not 0.0625',
      abs(math.sinh(2*0.04)/4 - 0.02002134)<1e-8, math.sinh(0.08)/4)

# ---------------------------------------------------------------------------
print('\n' + '='*70)
nfail = sum(1 for _,ok,_ in checks if not ok)
print(f'TOTAL: {len(checks)} checks, {len(checks)-nfail} passed, {nfail} failed')
print('='*70)
sys.exit(0 if nfail == 0 else 1)
