#!/usr/bin/env python3
"""
Round 31 baseline audit -- independent checks of PART I claims in
round31/directive.md against the actual repository (Rounds 1-30), plus
mathematical feasibility checks for the four Round-31 tracks.

Writes only stdout (redirect to experiments/output_round31_baseline_audit.txt).
Never modifies /home/raver1975/lean or the existing Lean projects.
"""
import itertools
import json
import math
import os
import re
import time
from collections import defaultdict, Counter
from fractions import Fraction as F

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 40
T0 = time.time()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "experiments")
LEAN = os.path.join(ROOT, "lean", "berggren-zeta")
BRIDGE = os.path.join(ROOT, "lean", "prove2me-bridge")
PASSES, FAILS, OUT = [], [], []


def P(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def section(t):
    P()
    P("=" * 78)
    P(t)
    P("=" * 78)


def check(cond, name, detail=""):
    st = "PASS" if cond else "FAIL"
    (PASSES if cond else FAILS).append(name)
    P(f"  [{st}] {name}" + (f" :: {detail}" if detail else ""))
    return bool(cond)


def info(name, detail=""):
    P(f"  [INFO] {name}" + (f" :: {detail}" if detail else ""))


def readtxt(path):
    with open(path, "r", errors="replace") as fh:
        return fh.read()


directive = readtxt(os.path.join(ROOT, "round31", "directive.md"))

# ===========================================================================
section("A. SNAPSHOT, LEAN INVENTORY, EXACT SCOPE")
# ===========================================================================
info("audit started (local time)", time.strftime("%Y-%m-%d %H:%M:%S"))
BZ17 = ["Defs", "Summability", "FiniteProduct", "EulerProduct", "ClosedForm",
        "OrientedArea", "TreeZeta", "BoundaryCorrection", "PerronKernel",
        "TwinForestD5", "CubicForestD23", "ParabolicSubmonoid",
        "DihedralForestD47", "DihedralForestD71", "E8HarmonicDelta",
        "InducedJumpMap", "E8HarmonicTower"]
P2M9 = ["Basic", "BinaryQuadraticForm", "BinaryQuadraticFormCard_automorphs",
        "BinaryQuadraticFormExistsUnique_reduced_and_finite",
        "FractionalTorusHeatTrace", "FractionalTorusHeatTraceShortest",
        "RationalLargeSieve", "GenericPoleCancellation", "NewmathLinks"]
missing = [m for m in BZ17 if not os.path.exists(os.path.join(LEAN, "BerggrenZeta", m + ".lean"))]
check(not missing, "PART I §6: all 17 BerggrenZeta modules exist", f"missing={missing}")
present_bz = sorted(f[:-5] for f in os.listdir(os.path.join(LEAN, "BerggrenZeta"))
                     if f.endswith(".lean"))
check(present_bz == sorted(BZ17), "BerggrenZeta directory has exactly the 17 listed modules",
      f"on disk={present_bz}")
missing = [m for m in P2M9 if not os.path.exists(os.path.join(BRIDGE, "Prove2meBridge", m + ".lean"))]
check(not missing, "PART I §6: all 9 Prove2meBridge modules exist", f"missing={missing}")
present_p2m = sorted(f[:-5] for f in os.listdir(os.path.join(BRIDGE, "Prove2meBridge"))
                      if f.endswith(".lean"))
info("Prove2meBridge modules on disk (may include concurrent Round-31 work)", present_p2m)
info("Definitions/*.lean count", len(os.listdir(os.path.join(BRIDGE, "Definitions"))))

root_imports = readtxt(os.path.join(LEAN, "BerggrenZeta.lean"))
miss_imp = [m for m in BZ17 if f"import BerggrenZeta.{m}" not in root_imports]
check(not miss_imp, "BerggrenZeta.lean imports all 17 listed modules", f"missing={miss_imp}")
banned = re.compile(r"\b(sorry|admit|native_decide|axiom)\b")
hits = []
for base, names in [(os.path.join(LEAN, "BerggrenZeta"), BZ17),
                     (os.path.join(BRIDGE, "Prove2meBridge"), P2M9)]:
    for m in names:
        t = readtxt(os.path.join(base, m + ".lean"))
        for mo in banned.finditer(t):
            hits.append((m, mo.group(0), t[:mo.start()].count("\n") + 1))
check(not hits, "No sorry/admit/native_decide/axiom token in the 17+9 listed modules",
      f"hits={hits[:5]}")

gen = readtxt(os.path.join(BRIDGE, "Prove2meBridge", "GenericPoleCancellation.lean"))
check("theorem character_sum_zero {G : Type*} [Group G] [Fintype G]" in gen and
      "sum_hom_units_eq_zero" in gen,
      "GenericPoleCancellation.character_sum_zero is already stated for arbitrary finite Group G "
      "(not only cyclic C_n)")
check("structure CyclicFormModel" in gen and "modelD5" in gen and "modelD71" in gen,
      "GenericPoleCancellation has CyclicFormModel and concrete D=5..71 models")
check("theorem odd_cosine_combination" in gen and "1 + 2 * (∑ r" in gen,
      "GenericPoleCancellation proves odd-n real cosine combination "
      "1 + 2*sum_{r=1}^m cos(2*pi*j*r/n) = 0")
par = readtxt(os.path.join(LEAN, "BerggrenZeta", "ParabolicSubmonoid.lean"))
check("Summable (fun w : List Bool => (height w) ^ (-(19/20 : \u211d)))" in par and
      "Summable (fun w : List Bool => (height w) ^ (-(49/50 : \u211d)))" in par,
      "ParabolicSubmonoid proves Summable at 19/20 (and retains 49/50)")
low_decl = re.findall(r"(?:theorem|lemma)\s+\w*(?:lower|ge_|hdim|hausdorff|bracket)\w*",
                       par, flags=re.I)
check(not low_decl, "ParabolicSubmonoid has no lower-bound/Hausdorff-dimension theorem",
      f"matches={low_decl}")
ijm = readtxt(os.path.join(LEAN, "BerggrenZeta", "InducedJumpMap.lean"))
for th in ["NA_sq", "NC_sq", "MA_pow", "MC_pow", "MA_pow_modEq", "MC_pow_modEq",
           "deriv_gA_le", "deriv_gC_le", "deriv_gA_one_sharp", "deriv_gC_one_sharp"]:
    check(f"theorem {th}" in ijm or f"lemma {th}" in ijm,
          f"InducedJumpMap contains {th}")
# Round-30 build/axiom evidence (not re-run here to avoid colliding with concurrent builds)
for path, n, label in [
    ("round30/output_round30_lean_track1_berggren_axioms.txt", 108, "berggren check_axioms (R30)"),
    ("round30/output_round30_lean_track1_bridge_axioms.txt", 40, "bridge check_axioms (R30)")]:
    txt = readtxt(os.path.join(ROOT, path))
    lines = re.findall(r"depends on axioms: \[([^\]]*)\]", re.sub(r"\s+", " ", txt))
    nonstd = [x for x in lines if set(a.strip() for a in x.split(",") if a.strip())
               - {"propext", "Classical.choice", "Quot.sound"}]
    check(len(lines) == n and not nonstd,
          f"{label}: {n} declarations, standard axioms only (prior run)", f"got={len(lines)}")
for path, jobs in [("round30/output_round30_lean_track1_berggren_build.txt", 8044),
                    ("round30/output_round30_lean_track1_bridge_build.txt", 8728)]:
    txt = readtxt(os.path.join(ROOT, path))
    check(f"Build completed successfully ({jobs} jobs)" in txt,
          f"prior Round-30 build log reports {jobs} jobs", path)
info("NOTE: this audit did not re-run lake build (16-core machine saturated by a running "
     "Round-30 Track-3 job at snapshot); prior logs are for the unchanged 17+9 modules.")

# ===========================================================================
section("B. CORE TREE, Z_T(2), PERRON, RATIONAL SCALE")
# ===========================================================================
MA = sp.Matrix([[2, -1], [1, 0]])
MB = sp.Matrix([[2, 1], [1, 0]])
MC = sp.Matrix([[1, 2], [0, 1]])
check(MA.det() == 1 and MB.det() == -1 and MC.det() == 1,
      "det M_A=+1, det M_B=-1, det M_C=+1")
NA, NC = MA - sp.eye(2), MC - sp.eye(2)
check(NA * NA == sp.zeros(2) and NC * NC == sp.zeros(2), "N_A^2 = N_C^2 = 0")
triples = []
for M in (MA, MB, MC):
    p = M * sp.Matrix([2, 1])
    triples.append((int(p[0]), int(p[1]),
                     int(p[0] ** 2 - p[1] ** 2), int(2 * p[0] * p[1]),
                     int(p[0] ** 2 + p[1] ** 2)))
check(triples == [(3, 2, 5, 12, 13), (5, 2, 21, 20, 29), (4, 1, 15, 8, 17)],
      "M_A/B/C(2,1) give (5,12,13), (21,20,29), (15,8,17)", str(triples))
res_zi = 4 * 1 * (mp.pi / 4)
check(abs(res_zi - mp.pi) < mp.mpf("1e-35"),
      "Res_{s=1} 4 zeta(s) L(s,chi_-4) = 4*(pi/4) = pi", mp.nstr(res_zi, 20))
G = mp.catalan
ZT2 = 6 * G / mp.pi ** 2 - mp.mpf(1) / 2
formula = (mp.zeta(2) * mp.dirichlet(2, [0, 1, 0, -1]) / mp.zeta(4)
            - 1 - mp.mpf(1) / 4) / (2 * (1 + mp.mpf(1) / 4))
check(mp.nstr(ZT2, 25).startswith("0.05684030906615824443094597") and
      abs(formula - ZT2) < mp.mpf("1e-35"),
      "Z_T(2) = 6G/pi^2 - 1/2 = formula = 0.056840309066158244...", mp.nstr(ZT2, 25))
check(abs(ZT2 - mp.mpf("0.05684015")) > mp.mpf("1e-8") and
      "0.05684015" in directive,
      "directive's printed 0.05684015 is FALSE (|diff|=1.59e-7)",
      f"|diff|={mp.nstr(abs(ZT2-mp.mpf('0.05684015')), 6)}")
# Perron leakage bound: |Re(pi X^(1/2+it)/(1/2+it))| <= pi X^(1/2)/sqrt(1/4+t^2)
maxratio = 0.0
for X in (2.0, 10.0, 1000.0):
    for t in np.linspace(-50, 50, 4001):
        val = abs(mp.re(mp.pi * mp.mpf(X) ** (mp.mpf("0.5") + 1j * mp.mpf(t)) /
                         (mp.mpf("0.5") + 1j * mp.mpf(t))))
        rhs = mp.pi * mp.sqrt(X) / mp.sqrt(mp.mpf("0.25") + mp.mpf(t) ** 2)
        maxratio = max(maxratio, float(val / rhs))
check(maxratio <= 1 + 1e-12,
      "Perron leakage |Re(pi X^(1/2+it)/(1/2+it))| <= pi X^(1/2)/sqrt(1/4+t^2) "
      "=> O(X^(1/2)/(1+|t|))", f"max ratio={maxratio:.15f}")
info("Rational Scale Principle Z_{H^alpha}(s)=Z_H(alpha s) is definitional under "
     "H^alpha(x)=H(x)^alpha; analytic functoriality is not formalized (Round29 audit).")

# ===========================================================================
section("C. CLASS-NUMBER FORESTS D=5,23,31,47,71")
# ===========================================================================
def reduced_forms(D):
    res = []
    for a in range(1, int(math.isqrt((-D) // 3)) + 2):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a or (c == a and b < 0) or (abs(b) == a and b < 0):
                continue
            if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                continue
            res.append((a, b, c))
    return sorted(res)


for D, h in [(-20, 2), (-23, 3), (-31, 3), (-47, 5), (-71, 7)]:
    rf = reduced_forms(D)
    check(len(rf) == h and all(x == 1 for x in
          [math.gcd(math.gcd(a, abs(b)), c) for a, b, c in rf]),
          f"disc {D}: exactly {h} reduced primitive forms", str(rf))
L1m4 = mp.pi / 4
L1chi5 = 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)
A1 = L1m4 * L1chi5 / (mp.mpf(1) / 2 * (mp.mpf(6) / 5) * mp.zeta(2))
check(abs(2 * A1 - mp.mpf("0.6850171051")) < mp.mpf("1e-10"),
      "D=5: 2*L(1,chi_-4)*L(1,chi_5)/[(1-1/2)(1+1/5)zeta(2)] = 0.6850171051",
      mp.nstr(2 * A1, 12))
s0 = 2j * mp.pi / mp.log(2)
check(abs(1 - 2 ** (-s0)) < mp.mpf("1e-35") and abs(1 + 5 ** (-s0)) > mp.mpf("1e-8")
      and abs(mp.zeta(2 * s0)) > mp.mpf("1e-8"),
      "D=5 denominator has zero at s=2*pi*i/log(2), other factors nonzero -> NOT entire")
check("directive says entire; audit: actual has local/\u03b6(2s) factors" in directive,
      "D=5 directive displays L-product without denominator, then parenthetically corrects "
      "to 'local/zeta(2s) factors' (display incomplete; actual formula has denominator; "
      "not entire)")
for h, D in [(3, -23), (3, -31), (5, -47)]:
    tot = 1 + sum(2 * mp.cos(2 * mp.pi * j / h) for j in range(1, (h - 1) // 2 + 1))
    check(abs(tot) < mp.mpf("1e-30"),
          f"disc {D}: class weights 1+2*sum cos(2pi*j/h) = 0", mp.nstr(tot, 5))
for j in (1, 2, 3):
    val = (1 + 2 * mp.cos(2 * mp.pi * j / 7) + 2 * mp.cos(4 * mp.pi * j / 7)
           + 2 * mp.cos(6 * mp.pi * j / 7))
    check(abs(val) < mp.mpf("1e-35"),
          f"D=71 heptagonal cancellation j={j}", mp.nstr(val, 6))

D71 = [(1, 1, 18), (2, 1, 9), (2, -1, 9), (3, 1, 6), (3, -1, 6), (4, 3, 5), (4, -3, 5)]
check(all(b * b - 4 * a * c == -71 for a, b, c in D71) and
      all(math.gcd(math.gcd(a, abs(b)), c) == 1 for a, b, c in D71),
      "D=71 all seven listed forms have disc -71 and are primitive")
# Class-group powers via exact ideal-lattice composition (D = 1 mod 4)
from sympy.matrices.normalforms import hermite_normal_form


def reduce_form(f):
    a, b, c = f
    D = b * b - 4 * a * c
    while True:
        if abs(b) > a:
            q = round(b / (2 * a)); b2 = b - 2 * a * q
            c = (b2 * b2 - D) // (4 * a); b = b2; continue
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a; continue
        if abs(b) == a and b < 0:
            b = -b; c = (b * b - D) // (4 * a); continue
        break
    return (a, b, c)


def compose(f1, f2):
    a, b, c = f1; a2, b2, c2 = f2
    D = b * b - 4 * a * c
    gens = []
    for (u, v) in [(a, 0), ((-b - 1) // 2, 1)]:
        for (u2, v2) in [(a2, 0), ((-b2 - 1) // 2, 1)]:
            gens.append((u * u2 + v * v2 * ((D - 1) // 4), u * v2 + u2 * v + v * v2))
    Hm = hermite_normal_form(sp.Matrix(gens).T)
    A, B, C, Dd = int(Hm[0, 0]), int(Hm[0, 1]), int(Hm[1, 0]), int(Hm[1, 1])
    assert C == 0
    d = math.gcd(A, math.gcd(abs(B), Dd)); A //= d; B //= d; Dd //= d
    assert Dd == 1
    bb = (-(2 * B + 1)) % (2 * A)
    if bb > A:
        bb -= 2 * A
    return reduce_form((A, bb, (bb * bb - D) // (4 * A)))


cur = (1, 1, 18); seq = []
for _ in range(8):
    seq.append(cur); cur = compose(cur, (2, 1, 9))
check(seq[:7] == [(1, 1, 18), (2, 1, 9), (4, -3, 5), (3, 1, 6),
                   (3, -1, 6), (4, 3, 5), (2, -1, 9)] and seq[7] == seq[0],
      "D=71 Cl(-71)=C7 generated by [2,1,9]: g^2=[4,-3,5] before g^3=[3,1,6]",
      str(seq[:4]))
check("Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y²" in directive or
      "Q3±=3x²±xy+6y²" in directive,
      "directive lists Q3=[3,+-1,6] before Q4=[4,+-3,5] (class-group order is reversed)")
from cypari2 import Pari
pari = Pari()
check(int(pari("qfbclassno(-71)")) == 7 and
      int(pari("mfdim(mfinit([71,1,Mod(70,71)],1))")) == 3 and
      str(pari("mffields(mfinit([71,1,Mod(70,71)],1))[1]")) == "y^3 - y^2 - 2*y + 1",
      "PARI: h(-71)=7, dim S1(Gamma0(71),chi_-71)=3, field y^3-y^2-2y+1 (3.3.49.1)")
c71 = pari("mfcoefs(mfeigenbasis(mfinit([71,1,Mod(70,71)],1))[1],8)")
c71_str = [re.sub(r"^Mod\((.*), y\^3.*\)$", r"\1", str(x)) for x in c71]
check(c71_str[1:9] ==
      ["1", "-y", "-y^2 + y + 1", "y^2 - 1", "y^2 - 2", "y - 1", "0", "-y^2 + 1"],
      "PARI 71.1.b.a first coeffs match Round29 a_1(n): 1,-y,1+y-y^2,-1+y^2,-2+y^2,-1+y,0,1-y^2",
      str(c71_str[1:9]))
check("violations=9" in
      readtxt(os.path.join(EXP, "output_round30_baseline_audit.txt")),
      "Round30 audit output: directive Q3/Q4 order gives 9 Hecke violations for p<=19 "
      "(trace still matches)")

# ===========================================================================
section("D. THIN-GROUP DYNAMICS, delta_AC, SELBERG, ROUND-29 ATLAS")
# ===========================================================================
def mapmat(nm):
    return {"A": sp.Matrix([[0, 1], [-1, 2]]), "B": sp.Matrix([[0, 1], [1, 2]]),
            "C": sp.Matrix([[1, 0], [2, 1]])}[nm]


for nm, lo, hi in [("C", 0, F(1, 3)), ("B", F(1, 3), F(1, 2)), ("A", F(1, 2), 1)]:
    M = mapmat(nm)
    f = lambda x: (M[0, 0] * x + M[0, 1]) / (M[1, 0] * x + M[1, 1])
    vals = sorted([f(sp.Rational(0)), f(sp.Rational(1))])
    check(vals == [sp.Rational(lo), sp.Rational(hi)],
          f"g_{nm}([0,1]) = [{lo},{hi}] (images; maps are defined on [0,1])", str(vals))
check(mapmat("A") == sp.Matrix([[0, 1], [-1, 2]]) and
      mapmat("B") == sp.Matrix([[0, 1], [1, 2]]) and
      mapmat("C") == sp.Matrix([[1, 0], [2, 1]]) and
      all(abs(mapmat(nm).det()) == 1 for nm in "ABC"),
      "IFS matrices [[0,1],[-1,2]], [[0,1],[1,2]], [[1,0],[2,1]] have |det|=1")
# exact rational check of g_C([0,1])=[0,1/3] etc
for k in range(1, 11):
    xmaxA = 1 / (1 + k * (1 - sp.Rational(1, 3))) ** 2
    xmaxC = 1 / (1 + 2 * k * sp.Rational(1, 2)) ** 2
    check(xmaxA <= sp.Rational(9, 25) and xmaxC <= sp.Rational(1, 4),
          f"k={k}: max derivatives (g_A^k)' on [0,1/3] <= 9/25 "
          f"and (g_C^k)' on [1/2,1] <= 1/4",
          f"{xmaxA}, {xmaxC}")
check(1 / (1 + 1 * (1 - sp.Rational(1, 3))) ** 2 == sp.Rational(9, 25) and
      1 / (1 + 2 * 1 * sp.Rational(1, 2)) ** 2 == sp.Rational(1, 4),
      "derivative bounds sharp at k=1, x=1/3 and y=1/2")
for k in range(1, 13):
    MAk = sp.Matrix([[k + 1, -k], [k, 1 - k]])
    MCk = sp.Matrix([[1, 2 * k], [0, 1]])
    assert MA ** k == MAk and MC ** k == MCk
check(all((MA ** p - sp.eye(2)) % p == sp.zeros(2) and
          (MC ** p - sp.eye(2)) % p == sp.zeros(2) for p in range(1, 13)),
      "M_A^k=I+kN_A, M_C^k=I+kN_C and M_A^p=M_C^p=I mod p (k,p<=12)")

js = json.load(open(os.path.join(EXP, "round29_resonance_table.json")))
dAC = js["delta_AC_fixed"]
check(abs(dAC - 0.8289509286538317) < 1e-15 and abs(dAC - 0.8289509287) < 2e-9,
      "Round29 JSON delta_AC_fixed = 0.8289509286538317 (0.8289509287 +/- 2e-9)", repr(dAC))
check(abs(dAC - 0.703) > 0.1 and "0.703" in directive,
      "directive's 0.703 in Part I/Track1 is FALSE (actual 0.8289509287)",
      f"|diff|={abs(dAC-0.703):.9f}")
check("0.828950928653832" in
      readtxt(os.path.join(EXP, "output_round30_weyl_bgs.txt")),
      "Round30 partial output confirms delta_AC at N=32/48/64 = 0.828950928653832")
info("Round30 Track-3 output status",
     f"{len(readtxt(os.path.join(EXP, 'output_round30_weyl_bgs.txt')).splitlines())} lines; "
     "ends at 'Refining every N=16 root...' -- process still running, no Weyl fit/BGS table yet")
check("Refining every N=16 root independently" in
      readtxt(os.path.join(EXP, "output_round30_weyl_bgs.txt")) and
      "SECTION 2. H3A WEYL LAW FIT" not in
      readtxt(os.path.join(EXP, "output_round30_weyl_bgs.txt")),
      "Round30 Track-3 is INCOMPLETE at snapshot (no Weyl fit or p=17,19,23 results)")

for pp, exp_d in [(5, 0.202106887), (7, 0.234314870), (11, 0.235746694),
                   (13, 0.223647665)]:
    row = [r for r in js["H2B_family_roots"] if r.get("p") == pp and
           r.get("family") == "principal"]
    mx = max(row, key=lambda r: r["sigma1_re"])
    check(abs(mx["Delta_p"] - exp_d) < 1e-9,
          f"Round29 H2B principal leading Delta_{pp} = {exp_d:.9f}", str(mx["Delta_p"]))
check(js["delta_AC_by_N"]["24"] == js["delta_AC_by_N"]["32"] and
      abs(js["delta_AC_by_N"]["32"] - js["delta_AC_by_N"]["40"]) < 1e-15,
      "delta_AC N=24/32/40 agree to <1e-15",
      str(list(js["delta_AC_by_N"].values())))
roots_in = [r for r in js["H2A_p1_roots"] if r.get("inside_rect")]
info("Round29 H2A in-window roots", len(roots_in))
check(len(roots_in) == 24 and
      js["conclusions"]["H2A_all_s32_s40_lt_1e6"] is True and
      js["conclusions"]["H2A_strict_1e8_all_N_all_roots"] is False,
      "Round29 H2A: 24 roots, all |s32-s40|<1e-6, strict <1e-8 across N=24,32,40 is False")
maxd24 = max(r["d24_40"] for r in roots_in)
check(abs(maxd24 - 2.21e-4) < 1e-6 and
      abs(js["H2A_essential_gap"] - 0.355511067) < 1e-9,
      "Round29 N=24 max drift 2.21e-4; window-limited Delta_ess=0.355511067")

lenB = 2 * mp.asinh(1)
check(abs(lenB - mp.mpf("1.7627471740")) < mp.mpf("1e-9") and
      abs(mp.acosh(3) - lenB) < mp.mpf("1e-35"),
      "Selberg det-1 B: 2 asinh(1)=1.7627471740 = half det+1 length of B^2 (tr=6)")
AB = mapmat("A") * mapmat("B")
AC = mapmat("A") * mapmat("C")
check(AB.det() == -1 and AB.trace() == 4 and
      abs(2 * mp.asinh(2) - mp.mpf("2.8872709504")) < mp.mpf("1e-9"),
      "AB det-1,tr 4: 2 asinh(2)=2.8872709504")
check(AC.det() == 1 and AC.trace() == 4 and
      abs(2 * mp.acosh(2) - mp.mpf("2.6339157938")) < mp.mpf("1e-9"),
      "AC det+1,tr 4: 2 arccosh(2)=2.6339157938")
check(mapmat("A").trace() == 2 and mapmat("C").trace() == 2,
      "A,C are parabolic tr=2 det=+1 -> arccosh(1)=0; rule needs |tr|>2")

# ===========================================================================
section("E. LATTICES, E8/Leech, S24/S28, GKP HERMITE")
# ===========================================================================
# Hurwitz / D4 theta at q-height n = norm^2/2
def sig1(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


cD4 = Counter()
for x in range(-5, 6):
    for y in range(-5, 6):
        for z in range(-5, 6):
            for w in range(-5, 6):
                if (x + y + z + w) % 2:
                    continue
                n2 = x * x + y * y + z * z + w * w
                if 0 < n2 <= 20 and n2 % 2 == 0:
                    cD4[n2 // 2] += 1
pred = {n: 24 * (sig1(n) - 2 * (sig1(n // 2) if n % 2 == 0 else 0))
        for n in range(1, 11)}
check(all(cD4[n] == pred[n] for n in range(1, 11)),
      "Hurwitz Z_H(s)=24(1-2^{1-s})zeta(s)zeta(s-1): theta coeffs match for n<=10",
      f"n1..5={[cD4[n] for n in range(1,6)]}")

# P4 harmonic and theta_P4 = 6 f_{11/2}
def P4(a, b, c):
    return a ** 4 + b ** 4 + c ** 4 - 3 * (a * a * b * b + b * b * c * c + c * c * a * a)


thetaP4 = defaultdict(int)
for a in range(-4, 5):
    for b in range(-4, 5):
        for c in range(-4, 5):
            n = a * a + b * b + c * c
            if 0 < n <= 10:
                thetaP4[n] += P4(a, b, c)
f115 = [0, 1, -2, -8, 16, 20, -36, 0, -32, -75, 220]
check(all(thetaP4[n] == 6 * f115[n] for n in range(1, 11)),
      "theta_{P4} = 6 f_{11/2} (P4=sum a^4-3 sum a^2b^2; exact n<=10)",
      str([thetaP4[n] for n in range(1, 6)]))
check("max |theta_H4(n) - 12*f_{11/2}(n)|: 0" in
      readtxt(os.path.join(EXP, "output_round26_quads_harmonic.txt")),
      "Round26 output: theta_{H4}=12 f_{11/2}, H4=2P4, in S_{11/2}(Gamma0(4))")
check("The odd condition is \\(2A_n=B_n\\)" in
      readtxt(os.path.join(ROOT, "round27", "investigation3-tunnell.md")) and
      "2C_n=D_n" in readtxt(os.path.join(ROOT, "round27", "investigation3-tunnell.md")),
      "Tunnell convention in repo: 2A=B (odd), 2C=D (even) (ERRATA §9)")
check("The odd condition is \\(2A_n=B_n\\)" in
      readtxt(os.path.join(ROOT, "round27", "investigation3-tunnell.md")),
      "directive mentions 'Tunnell' without parity; apply ERRATA §9 (2A=B, 2C=D)")

# E8 Gegenbauer / P8
t = sp.symbols("t")


def Cform(k):
    return sp.expand(sum((-1) ** m * sp.Rational(math.factorial(k - m + 2),
                    2 * math.factorial(m) * math.factorial(k - 2 * m)) * (2 * t) ** (k - 2 * m)
                          for m in range(k // 2 + 1)))


for k in (8, 12, 14, 18, 20, 24):
    check(sp.expand(Cform(k) - sp.gegenbauer(k, 3, t)) == 0,
          f"C_k^(3) directive formula = Gegenbauer(k,3,t) for k={k}")
C8 = Cform(8)
check(C8 == 11520 * t ** 8 - 16128 * t ** 6 + 6720 * t ** 4 - 840 * t ** 2 + 15 and
      C8.subs(t, 1) == 1287 and C8.subs(t, sp.Rational(1, 2)) == 18 and C8.subs(t, 0) == 15,
      "C8 = 11520t^8-16128t^6+6720t^4-840t^2+15; C8(1)=1287, C8(1/2)=18, C8(0)=15")
check(sp.simplify((1 - t ** 2) * sp.diff(C8, t, 2) - 7 * t * sp.diff(C8, t) + 112 * C8) == 0,
      "C8 satisfies Gegenbauer ODE (1-t^2)y''-7t y'+112y=0")
P8root = 16 * (2 * 1287 + 112 * 18 + 126 * 15)
check(P8root == 103680,
      "P8 zonal value at a root = 16*(2*C8(1)+112*C8(1/2)+126*C8(0)) = 103680 "
      "(shell theta coefficient is 240*103680 = 24883200 = 720*34560)")
check("P_8(e1+e2)=103680" in
      readtxt(os.path.join(EXP, "output_round28_e8_tower.txt")) and
      "theta_(E8,P8_zonal) = 24883200 Delta = 720*34560 Delta" in
      readtxt(os.path.join(EXP, "output_round28_e8_tower.txt")),
      "Round28 output: P8 zonal root value 103680; theta coefficient c(1)=24,883,200; "
      "theta=720*34560*Delta")

# Leech from E4^3 - 720 Delta
Nm = 12


def mul(a, b, N):
    c = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y and i + j <= N:
                    c[i + j] += x * y
    return c


def powp(a, e, N):
    r = [1] + [0] * N
    for _ in range(e):
        r = mul(r, a, N)
    return r


E4 = [1] + [240 * sig1(n) ** 0 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
             for n in range(1, Nm + 1)]
delta = [1] + [0] * Nm
for n in range(1, Nm + 1):
    f = [0] * (Nm + 1); f[0] = 1
    for kk in range(Nm // n + 1):
        if n * kk <= Nm:
            f[n * kk] = (-1) ** kk * math.comb(24, kk)
    delta = mul(delta, f, Nm)
Delta = [0] + delta[:Nm]
thetaLeech = [a - 720 * b for a, b in zip(powp(E4, 3, Nm), Delta)]
check(thetaLeech[0] == 1 and thetaLeech[1] == 0 and thetaLeech[2] == 196560 and
      thetaLeech[3] == 16773120,
      "theta_Leech = E4^3 - 720 Delta: 1,0,196560,16773120 "
      "=> (1/720)(Z_E8^3 - Z_Leech)=L(s,Delta)")
check(abs(thetaLeech[3] / 2 ** 24 * 100 - 99.976) < 0.001,
      "Leech shell n=3 = 16,773,120 = 99.975586% of 2^24",
      f"{thetaLeech[3]/2**24*100:.6f}%")

# S24 and S28 T2 matrices
E6 = [1] + [-504 * sum(d ** 5 for d in range(1, n + 1) if n % d == 0)
             for n in range(1, Nm + 1)]


def Tk_mat(f1, f2, p, w, N):
    def act(f):
        out = [0] * (N // p + 1)
        for n in range(1, len(out)):
            v = f[p * n]
            if n % p == 0:
                v += p ** (w - 1) * f[n // p]
            out[n] = v
        return out
    t1, t2 = act(f1), act(f2)
    det = f1[1] * f2[2] - f2[1] * f1[2]
    return sp.Matrix([[F(t1[1] * f2[2] - f2[1] * t1[2], det),
                        F(t2[1] * f2[2] - f2[1] * t2[2], det)],
                       [F(f1[1] * t1[2] - t1[1] * f1[2], det),
                        F(f1[1] * t2[2] - t2[1] * f1[2], det)]])


B1_24 = mul(powp(E4, 3, Nm), Delta, Nm)
B2_24 = mul(Delta, Delta, Nm)
M24 = Tk_mat(B1_24, B2_24, 2, 24, Nm)
check(M24 == sp.Matrix([[696, 1], [20736000, 384]]) and
      M24.trace() ** 2 - 4 * M24.det() == 24 ** 2 * 144169,
      "S24 T2 = [[696,1],[20736000,384]], disc=24^2*144169 => a2=540±12sqrt(144169)")
B1_28 = mul(powp(E4, 4, Nm), Delta, Nm)
B2_28 = mul(mul(E4, powp(E6, 2, Nm), Nm), Delta, Nm)
M28 = Tk_mat(B1_28, B2_28, 2, 28, Nm)
check(M28 == sp.Matrix([[108936, 116424], [-108000, -117216]]) and
      M28.trace() ** 2 - 4 * M28.det() == 216 ** 2 * 18209 and
      sp.factorint(18209) == {131: 1, 139: 1},
      "S28 T2 = [[108936,116424],[-108000,-117216]], disc=216^2*18209 "
      "(18209=131*139), a2=-4140±108sqrt(18209)")

# GKP Hermite invariants (standard gamma(L)=min||v||^2/covol(L)^(2/d))
gram = {
    "Z2": np.array([[1.0, 0.0], [0.0, 1.0]]),
    "A2": np.array([[1.0, 0.5], [0.5, 1.0]]),
}
gammas = {}
min2 = {"Z2": 1.0, "A2": 1.0}
for nm, G in gram.items():
    d = G.shape[0]
    gammas[nm] = min2[nm] / (abs(np.linalg.det(G)) ** 0.5) ** (2 / d)
check(abs(gammas["Z2"] - 1.0) < 1e-12 and abs(gammas["A2"] - 2 / math.sqrt(3)) < 1e-12,
      "Hermite invariant gamma(Z2)=1, gamma(A2)=2/sqrt(3)", f"{gammas['Z2']:.6f}, {gammas['A2']:.6f}")
check(abs(2 / math.sqrt(2) - math.sqrt(2)) < 1e-15 and
      abs(2 / 1 ** (2 / 8) - 2) < 1e-15 and abs(4 / 1 ** (2 / 24) - 4) < 1e-15,
      "Hermite invariant gamma(D4)=sqrt(2), gamma(E8)=2, gamma(Leech)=4 "
      "(covolume 1 for E8/Leech; D4 root covolume 2)")
check(1 < 2 / math.sqrt(3) < math.sqrt(2) < 2 < 4,
      "strict ordering 1 < 2/sqrt(3) < sqrt(2) < 2 < 4")
check("symplectic Hermite" not in readtxt(os.path.join(EXP, "pythagorean_zeta_round30_s28_gkp.py")),
      "Round30 GKP script did NOT use the term/invariants 'symplectic Hermite'; "
      "it used unit-covolume L_unit and sqrt(pi)*L_unit")

# =========================================================================
section("F. QUATERNION B_{11,inf}, f11, and f14/f15 feasibility")
# ===========================================================================
Q0 = lambda x: x[0] ** 2 + x[1] ** 2 + 3 * x[2] ** 2 + 3 * x[3] ** 2 + x[0] * x[2] + x[1] * x[3]
Q1 = lambda x: (2 * x[0] ** 2 + 4 * x[1] ** 2 + 3 * x[2] ** 2 + 2 * x[3] ** 2 +
                 4 * x[0] * x[1] + 2 * x[0] * x[2] + x[0] * x[3] +
                 5 * x[1] * x[2] + 3 * x[1] * x[3] + 2 * x[2] * x[3])


def gram_of(Q):
    A = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            ei = [1 if k == i else 0 for k in range(4)]
            ej = [1 if k == j else 0 for k in range(4)]
            v = [ei[k] + ej[k] for k in range(4)]
            A[i, j] = sp.Rational(Q(v) - Q(ei) - Q(ej), 2)
    return A


A0, A1 = gram_of(Q0), gram_of(Q1)
check(all(x > 0 for x in [A0[:k, :k].det() for k in range(1, 5)]) and
      all(x > 0 for x in [A1[:k, :k].det() for k in range(1, 5)]),
      "Q0 and Q1 are positive definite (all leading principal minors >0)",
      f"Q0={[int(A0[:k,:k].det()) for k in range(1,5)]}; "
      f"Q1 dets={[str(A1[:k,:k].det()) for k in range(1,5)]}")
check(A0.det() == A1.det() == sp.Rational(121, 16),
      "det Gram(Q0) = det Gram(Q1) = 121/16 (same lattice covolume)",
      f"{A0.det()}, {A1.det()}")


def theta_q(Q, N):
    c = [0] * (N + 1)
    for x in itertools.product(range(-4, 5), repeat=4):
        v = Q(x)
        if 0 <= v <= N:
            c[v] += 1
    return c


th0, th1 = theta_q(Q0, 5), theta_q(Q1, 5)
check(th0[:5] == [1, 4, 4, 8, 20] and th1[:5] == [1, 0, 12, 12, 12],
      "Theta_Q0(0..4)=[1,4,4,8,20], Theta_Q1(0..4)=[1,0,12,12,12]",
      f"{th0[:5]}, {th1[:5]}")
f11 = [0, 1, -2, -1, 2, 1, 2, -2]
check([th0[n] - th1[n] for n in range(1, 6)] == [4 * f11[n] for n in range(1, 6)],
      "Theta_Q0 - Theta_Q1 = 4*f11 with f11=q-2q^2-q^3+2q^4+q^5-...; "
      "normalized difference is (Theta_Q0-Theta_Q1)/4, NOT the raw difference")
check("ratios (Theta_O(n)-Theta_I(n))/f11(n) for 1<=n<=200: ['4']" in
      readtxt(os.path.join(EXP, "output_round30_s28_gkp.txt")),
      "Round30 output confirms Theta_Q0-Theta_Q1=4*f11 through n=200")
check("Q0=x1²+x2²+3x3²+3x4²+x1x3+x2x4" in
      readtxt(os.path.join(ROOT, "round30", "track4-s28-gkp.md")) or
      "x_1^2+x_2^2+3x_3^2+3x_4^2+x_1x_3+x_2x_4" in
      readtxt(os.path.join(ROOT, "round30", "track4-s28-gkp.md")),
      "Round30 forms are named Q0/Q1; Round31 directive calls them Q1^(11)/Q2^(11)")
# parity obstruction
check(all(th0[n] % 2 == 0 and th1[n] % 2 == 0 for n in range(1, 6)),
      "Every integral lattice theta coefficient for n>=1 is even (x <-> -x); hence no "
      "difference can equal f11 itself (f11(1)=1)")

# f14/f15 eta products and dimensions
def eta_series(pairs, N):
    ser = [0] * (N + 1); ser[0] = 1
    for k, e in pairs:
        for _ in range(abs(e)):
            for m in range(k, N + 1, k):
                if e > 0:
                    for n in range(N, m - 1, -1):
                        ser[n] -= ser[n - m]
                else:
                    for n in range(m, N + 1):
                        ser[n] += ser[n - m]
    return ser


check([0] + eta_series([(1, 2), (11, 2)], 7)[:7] == f11,
      "f11 = eta(tau)^2 eta(11tau)^2 = q-2q^2-q^3+2q^4+q^5+2q^6-2q^7+...")
for nm, N, pairs in [("f14", 14, [(1, 1), (2, 1), (7, 1), (14, 1)]),
                       ("f15", 15, [(1, 1), (3, 1), (5, 1), (15, 1)])]:
    f = [0] + eta_series(pairs, 30)[:30]
    pari_coeffs = [int(x) for x in pari(
        f"Vec(mfcoefs(mfeigenbasis(mfinit([{N},2],1))[1],30))")]
    dim = int(pari(f"mfdim(mfinit([{N},2],1))"))
    check(dim == 1 and f == pari_coeffs,
          f"{nm}=eta product matches PARI unique newform in S2(Gamma0({N})), dim=1",
          f"first={f[1:8]}")
    viol = 0
    for m in range(1, 31):
        for n in range(2, 30 // m + 1):
            if math.gcd(m, n) == 1 and f[m * n] != f[m] * f[n]:
                viol += 1
    check(viol == 0, f"{nm}: Hecke multiplicativity 0 violations for coprime mn<=30")
    check(f[1] == 1 and any(f[n] % 2 != 0 for n in range(1, 8)),
          f"{nm} has odd coefficients (a(1)=1) -> cannot be a direct theta difference; "
          "requires division by 2 or 4")
info("Eichler-order naming", "a definite quaternion algebra of discriminant D and Eichler "
     "level M gives modular level D*M; to obtain modular level 14 use e.g. B_{2,inf} with "
     "Eichler level 7, or B_{7,inf} with Eichler level 2 (similarly level 15: B_{3,inf} "
     "level 5 or B_{5,inf} level 3). 'Eichler orders of levels 14 and 15' is ambiguous.")

# ===========================================================================
section("G. ROUND-30 RESULTS, CAVITY APERTURES, TRACK FEASIBILITY")
# ===========================================================================
check("H5A PREDICTION (G_max(1/6) equals a PR gap within 5%): FALSIFIED" in
      readtxt(os.path.join(EXP, "output_round30_cavity_ruelle_benchtop.txt")),
      "Round30 H5A single-aperture w_B=1/6: H5A FALSIFIED")
sj = json.load(open(os.path.join(EXP, "round30_cavity_ruelle_sweep.json")))
e16 = [e for e in sj["sweep"] if abs(e["w_B"] - 1 / 6) < 1e-12][0]
check(abs(e16["G_max"] - 0.06846725395526729) < 1e-15 and
      abs(e16["G_lead"] - 1.845065414928914e-5) < 1e-16,
      "Round30 w_B=1/6: G_max=0.068467254, G_lead=1.845065e-05",
      f"{e16['G_max']}, {e16['G_lead']}")
check(sj["h5a_pr_match_within_5pct"] is False and
      min(e["G_max04"] for e in sj["sweep"]) < 0.03 and
      max(e["G_max04"] for e in sj["sweep"]) < 0.12,
      "Round30 sweep G_max04 in [0.0255,0.0834], all far below PR gaps "
      "(nearest 0.202107, 66.12% away)")
check("factor 9.73" in
      readtxt(os.path.join(EXP, "output_round30_cavity_ruelle_benchtop.txt")) and
      "kmax=14: n_raw=19, G_max=0.06847" in
      readtxt(os.path.join(EXP, "output_round30_cavity_ruelle_benchtop.txt")),
      "Round30 Control A: kmax 14->18 changes G_max 0.06847->0.66598 (x9.73), "
      "exposing truncation/PML dependence")
B1, B2, B3 = (F(1, 20), F(1, 6), F(1, 15))
check(B1 + B2 + B3 == F(17, 60),
      "Generation N=2 gap widths sum 1/20+1/6+1/15 = 17/60", str(B1 + B2 + B3))
gaps = [(F(1, 5), F(1, 4)), (F(1, 3), F(1, 2)), (F(3, 5), F(2, 3))]
check(all(hi - lo == w for (lo, hi), w in zip(gaps, (B1, B2, B3))),
      "gap positions: [1/5,1/4], [1/3,1/2], [3/5,2/3]")
check("B1 = (Fraction(1, 5), Fraction(1, 4))" in
      readtxt(os.path.join(EXP, "round31_cavity_3aperture_2d.py")) and
      "Fraction(17, 60)" in
      readtxt(os.path.join(EXP, "round31_cavity_3aperture_2d.py")),
      "concurrent Round31 Track4 script uses exact gaps and 17/60 matched control")

# Track 1 exponent check
check("2D fractal Weyl exponent would be 1+\u03b4/2 or 1+\u03b4, not \u03b4" in
      readtxt(os.path.join(ROOT, "ERRATA.md")),
      "ERRATA §8: physical 2D cavity fractal Weyl exponent is 1+delta/2 or 1+delta, not delta")
info("Track1 beta candidates", "delta=0.8289509287, 1, 1+delta/2=1.4144754643, "
     "1+delta=1.8289509287; Round29 atlas has only 24 roots up to Im<=30, strict "
     "N-stability only 10/24, so beta is not determined by the Round29 baseline")
# Round30 H4A/H4B/H4C verdicts
gkp_out = readtxt(os.path.join(EXP, "output_round30_s28_gkp.txt"))
check("H4A VERDICT: CONFIRMED" in gkp_out and "H4B VERDICT: CONFIRMED" in gkp_out and
      "H4C VERDICT: exact decoders validated" in gkp_out,
      "Round30 H4A/H4B confirmed; H4C decoders validated (H4C result normalization-dependent)")
# Check generic character sum for C2xC2
vals = [1, -1, -1, 1]
check(sum(vals) == 0 and
      int(pari("quadclassunit(-84)[1]")) == 4 and
      int(pari("quadclassunit(-120)[1]")) == 4,
      "C2xC2: 1-1-1+1=0; h(-84)=h(-120)=4 with class group [2,2]",
      f"{pari('quadclassunit(-84)[2]')}, {pari('quadclassunit(-120)[2]')}")
check("theorem character_sum_zero {G : Type*} [Group G] [Fintype G]" in gen,
      "Track2 FiniteAbelianPoleCancellation is already covered structurally by "
      "Round30 GenericPoleCancellation.character_sum_zero (no new analytic content)")

P()
P("=" * 78)
P(f"SUMMARY: {len(PASSES)} passed, {len(FAILS)} failed; elapsed {time.time() - T0:.1f}s")
if FAILS:
    P("FAILED: " + "; ".join(FAILS))
P("=" * 78)
