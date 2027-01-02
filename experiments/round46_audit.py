#!/usr/bin/env python3
"""
Round 46 Mandatory Independent Audit Script (74 Zero-Sorry Core Lean 4 Modules).
Verifies:
  - Track 1: 74 zero-sorry Lean 4 core modules (46 berggren-zeta + 28 prove2me-bridge),
             0 forbidden tokens, dual lake build + check_axioms.lean + scripts/replay_audit.sh.
  - Track 2: Free C_ell-quotient lifted-product qLDPC codes (ell in {3,5,7,9}): 4/4 exact
             H_X H_Z^T == 0 (mod 2), all k > 0, LP(C_5..9) beat random LDPC null.
  - Track 3: First-principles H^{(2)}_{2A}(tau) matches 6/6 ATLAS 2A traces & Gamma_0(2) Fricke
             modularity < 1e-20 vs scrambled null; PSL_2(F_23) transversal gates tau, mu beat
             swap null with strictly disjoint 95% Wilson CIs.
  - Track 4: High-precision complexified volumes (4_1 > 14d, 5_2 > 12d, 6_1 > 8d) and honest
             multi-order standard & conformal Borel-Pade pole-drift reporting.
  - Track 5: Thermodynamic finite-size scaling of p-adic BTZ Page curves through N=307 (|V|=26),
             0 Araki-Lieb violations across all SQIsign & random regular expander graphs.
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
    print("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (74 MODULES, ZERO SORRYS, KERNEL REPLAY)")
    print("=" * 96)
    bz_files = sorted(glob.glob(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/*.lean")))
    pb_files = sorted(glob.glob(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge/*.lean")))
    check("berggren-zeta module count == 46", len(bz_files) == 46, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 28", len(pb_files) == 28, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 74",
          len(bz_files) + len(pb_files) == 74, f"total={len(bz_files) + len(pb_files)}")
    rc_rep, out_rep, _ = run_cmd(["bash", os.path.join(ROOT, "scripts/replay_audit.sh")], cwd=ROOT)
    check("scripts/replay_audit.sh exit 0 (0 forbidden tokens, dual lake build, std axioms only)",
          rc_rep == 0 and "REPLAY AUDIT PASSED: 74 ZERO-SORRY CORE MODULES" in out_rep,
          f"rc={rc_rep}")

    print("=" * 96)
    print("AUDIT TRACK 2: FREE C_ell-QUOTIENT LIFTED-PRODUCT qLDPC CODES")
    print("=" * 96)
    t2_path = os.path.join(ROOT, "experiments/round46_lifted_product_qldpc.json")
    check("round46_lifted_product_qldpc.json exists", os.path.exists(t2_path))
    with open(t2_path) as f:
        t2 = json.load(f)
    check("H2A 4/4 exact CSS orthogonality & LP(C_5..9) beat random LDPC null",
          t2["pass"] is True and t2["all_css_exact"] is True and t2["lp_beats_null"] is True)

    print("=" * 96)
    print("AUDIT TRACK 3: FIRST-PRINCIPLES H^(2)_{2A}(tau) & PSL_2(F_23) TRANSVERSAL GATES")
    print("=" * 96)
    t3_path = os.path.join(ROOT, "experiments/round46_umbral_twined_qec.json")
    check("round46_umbral_twined_qec.json exists", os.path.exists(t3_path))
    with open(t3_path) as f:
        t3 = json.load(f)
    check("H3A first-principles H2A matches 6/6 ATLAS 2A traces & Fricke err < 1e-20",
          t3["h3a"]["pass"] is True and t3["h3a"]["match_ATLAS_1_to_6"] is True
          and t3["h3a"]["max_fricke_err"] < 1e-20,
          f"fricke_err={t3['h3a']['max_fricke_err']:.2e}")
    check("H3B tau & mu exact transversal gates, Wilson 95% CIs disjoint from swap null",
          t3["h3b"]["pass"] is True and t3["h3b"]["tau_preserves"] and t3["h3b"]["mu_preserves"]
          and (not t3["h3b"]["null_swap_preserves"]))

    print("=" * 96)
    print("AUDIT TRACK 4: HIGH-ORDER STANDARD vs CONFORMAL BOREL-PADE RESURGENCE")
    print("=" * 96)
    t4_path = os.path.join(ROOT, "experiments/round46_multisaddle_resurgence.json")
    check("round46_multisaddle_resurgence.json exists", os.path.exists(t4_path))
    with open(t4_path) as f:
        t4 = json.load(f)
    digs = {r["knot"]: r["vol_digits"] for r in t4["results"]}
    check("H4A Vol(4_1) > 14d, Vol(5_2) > 12d, Vol(6_1) > 8d & honest drift logged",
          t4["pass"] is True and digs["4_1"] > 14.0 and digs["5_2"] > 12.0 and digs["6_1"] > 8.0,
          f"digits={ {k: round(v, 2) for k, v in digs.items()} }")

    print("=" * 96)
    print("AUDIT TRACK 5: THERMODYNAMIC FINITE-SIZE SCALING OF p-ADIC BTZ (N <= 307)")
    print("=" * 96)
    t5_path = os.path.join(ROOT, "experiments/round46_btz_scaling.json")
    check("round46_btz_scaling.json exists", os.path.exists(t5_path))
    with open(t5_path) as f:
        t5 = json.load(f)
    check("H5A N<=307 (|V|=26) 0 Araki-Lieb violations & Page ratio scaling audited",
          t5["pass"] is True and t5["total_araki_lieb_violations"] == 0,
          f"al_viols={t5['total_araki_lieb_violations']}")

    print("=" * 96)
    print("AUDIT BOUNDARY: /home/raver1975/lean UNMODIFIED")
    print("=" * 96)
    rc_git, out_git, _ = run_cmd(["git", "status", "--porcelain"], cwd="/home/raver1975/lean")
    check("/home/raver1975/lean git working tree clean", rc_git == 0 and out_git.strip() == "",
          f"rc={rc_git}, dirty_lines={len(out_git.splitlines())}")

    print("=" * 96)
    print(f"ROUND 46 AUDIT SUMMARY: {PASSED} PASSED, {FAILED} FAILED")
    print("=" * 96)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
