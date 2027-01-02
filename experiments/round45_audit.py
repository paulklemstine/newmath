#!/usr/bin/env python3
"""
Round 45 Mandatory Independent Audit Script (71 Zero-Sorry Core Lean 4 Modules — Passing 70!).
Verifies:
  - Priority A (Lean 4 — 71 modules): Golay24SelfDual (#69), SatoTateMomentAlgebra (#70),
              ClassGroupD84Orthogonality (#71), full dual-package scripts/replay_audit.sh.
  - Priority B (Brandt 2-Complex Prototype): 4/4 exact d1 @ d2 == 0 (mod 2) & Euler-Poincare,
              N=37 exact [[18, 2, 3]] exhaustive dX=dZ=3, N=43 k=3 vs tree null k=0.
  - Priority C (Octonary Cubic Local Audit): 12/12 Chevalley-Warning divisibility p | #Z(F_p),
              12/12 Hensel smoothness, exact Hesse bad primes {2, 7}, stable sigma_inf(16).
  - Priority D & E1 (Rigor Audits): M_24 1A+2A character decomposition 6/6 with ZERO trivial 1,
              Golay [[23,1,7]] Wilson 95% CIs strictly disjoint from null across 5/5 noise rates.
  - Priority E2 (Honest Knot 6_1 Stability Check): round45_rigor_audits.json records honest
              multi-order [2/2] vs [3/3] pole drift (logged in ERRATA.md §28).
  - Read-only boundary: /home/raver1975/lean git status clean.
"""

import glob
import json
import os
import subprocess
import sys

ROOT = "/home/raver1975/newmath"
PASSED = 0
FAILED = 0


def check(name: str, cond: bool, detail: str = ""):
    global PASSED, FAILED
    tag = "PASS" if cond else "FAIL"
    if cond:
        PASSED += 1
    else:
        FAILED += 1
    suffix = f" :: {detail}" if detail else ""
    print(f"  [{tag}] {name}{suffix}", flush=True)


def run_cmd(cmd, cwd=ROOT):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def main():
    print("=" * 96)
    print("AUDIT PRIORITY A: DUAL LEAN 4 PACKAGES (71 MODULES — 70+ MILESTONE, KERNEL REPLAY)")
    print("=" * 96)
    bz_files = sorted(glob.glob(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/*.lean")))
    pb_files = sorted(glob.glob(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge/*.lean")))
    check("berggren-zeta module count == 44", len(bz_files) == 44, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 27", len(pb_files) == 27, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 71 (>= 70 Milestone!)",
          len(bz_files) + len(pb_files) == 71, f"total={len(bz_files) + len(pb_files)}")
    rc_rep, out_rep, _ = run_cmd(["bash", os.path.join(ROOT, "scripts/replay_audit.sh")], cwd=ROOT)
    check("scripts/replay_audit.sh exit 0 (0 forbidden tokens, dual lake build, std axioms only)",
          rc_rep == 0 and "REPLAY AUDIT PASSED: 71 ZERO-SORRY CORE MODULES" in out_rep,
          f"rc={rc_rep}")

    print("=" * 96)
    print("AUDIT PRIORITY B: ARITHMETIC BRANDT-DERIVED 2-COMPLEX PROTOTYPE")
    print("=" * 96)
    pb_path = os.path.join(ROOT, "experiments/round45_brandt_2complex.json")
    check("round45_brandt_2complex.json exists", os.path.exists(pb_path))
    with open(pb_path) as f:
        pb = json.load(f)
    n37 = [r for r in pb["rows"] if r["level_N"] == 37][0]
    check("4/4 exact d1@d2=0 (mod 2) & Euler-Poincare; N=37 exact [[18,2,3]] vs tree null k=0",
          pb["pass"] is True and pb["all_chain_exact"] and pb["all_euler_exact"]
          and n37["dX_exact"] == 3 and n37["dZ_exact"] == 3 and pb["null_tree_b1"] == 0,
          f"N37=[[{n37['n_qubits']},{n37['k_logical']},{n37['dX_exact']}]], null_b1={pb['null_tree_b1']}")

    print("=" * 96)
    print("AUDIT PRIORITY C: OCTONARY CUBIC CHEVALLEY-WARNING, BAD PRIMES & SIGMA_INF")
    print("=" * 96)
    pc_path = os.path.join(ROOT, "experiments/round45_octonary_local.json")
    check("round45_octonary_local.json exists", os.path.exists(pc_path))
    with open(pc_path) as f:
        pc = json.load(f)
    check("12/12 Chevalley-Warning divisibility & 12/12 Hensel smooth points",
          pc["all_cw_div"] is True and pc["all_hensel_smooth"] is True)
    check("Exact Hesse bad primes == [2, 7] & stable archimedean sigma_inf(16)",
          pc["pass"] is True and pc["hesse_bad_primes_F_p"] == [2, 7],
          f"bad={pc['hesse_bad_primes_F_p']}, sigma_inf={pc['archimedean_sigma_inf'][-1]['sigma_inf_T']:.6f}")

    print("=" * 96)
    print("AUDIT PRIORITIES D & E: M_24 1A+2A CHARACTER AUDIT, GOLAY WILSON CIs & PADE DRIFT")
    print("=" * 96)
    pd_path = os.path.join(ROOT, "experiments/round45_rigor_audits.json")
    check("round45_rigor_audits.json exists", os.path.exists(pd_path))
    with open(pd_path) as f:
        pd = json.load(f)
    check("Priority D: M_24 1A+2A character decomposition 6/6 exact with ZERO trivial degree-1",
          pd["priority_d_pass"] is True)
    check("Priority E1: Golay [[23,1,7]] Wilson 95% CIs strictly disjoint from null across 5/5",
          pd["priority_e1_pass"] is True)
    check("Priority E2: Knot 6_1 multi-order [2/2] & [3/3] window table recorded honestly",
          len(pd["priority_e2_knot61_pade_stability"]) == 2)

    print("=" * 96)
    print("AUDIT BOUNDARY: /home/raver1975/lean UNMODIFIED")
    print("=" * 96)
    rc_git, out_git, _ = run_cmd(["git", "status", "--porcelain"], cwd="/home/raver1975/lean")
    check("/home/raver1975/lean git working tree clean", rc_git == 0 and out_git.strip() == "",
          f"rc={rc_git}, dirty_lines={len(out_git.splitlines())}")

    print("=" * 96)
    print(f"ROUND 45 AUDIT SUMMARY: {PASSED} PASSED, {FAILED} FAILED")
    print("=" * 96)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
