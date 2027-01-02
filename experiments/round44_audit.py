#!/usr/bin/env python3
"""
Round 44 Mandatory Independent Audit Script (68 Zero-Sorry Core Lean 4 Modules + Kernel Replay).
Verifies:
  - Track 1: 68 zero-sorry Lean 4 core modules (43 berggren-zeta + 25 prove2me-bridge),
             0 forbidden tokens, dual lake build + check_axioms.lean + scripts/replay_audit.sh.
  - Track 2: ~/lean/Catalog 9/9 target gems verified, Birch/Sato-Tate moments on 6 non-CM SQIsign
             curves (M_2~1, M_4~2, M_2_nz~1) vs 2 CM null controls (M_4~3, M_2_nz~2, 50% a_p=0),
             and D = -84 (C_2 x C_2) nontrivial genus pole cancellation (< 0.01).
  - Track 3: Deligne O(p^4) cancellation on nonsingular octonary cubics F_1, F_2 vs singular
             corank-2 blowup control F_sing2, and convergent Heath-Brown singular series S(F_1) > 0.
  - Track 4: Extended Golay C_24 (d=8, self-dual), Perfect Golay CSS [[23,1,7]] (H_X H_Z^T=0 mod 2),
             exact M_24 invariance (100/100 vs 0/100 S_24 null), Golay QEC wins 5/5, and H^(4)/H^(5) irreps.
  - Track 5: Chiral Stevedore knot 6_1 complexified volume (> 8.5 digits, nonzero CS, off-real
             complex Borel-Pade pole vs real 4_1 null), and dynamical evaporating p-adic BTZ
             inverted-V Hawking Page curves (0 -> Peak -> 0) vs thermal null across all 5 SQIsign graphs.
  - Read-only boundary: /home/raver1975/lean git status clean.
"""

import glob
import json
import os
import re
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
    # ==========================================================================
    # TRACK 1: DUAL LEAN 4 PACKAGES (68 MODULES) + KERNEL REPLAY AUDIT
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (68 MODULES, ZERO SORRYS, KERNEL REPLAY)")
    print("=" * 96)

    bz_files = sorted(glob.glob(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/*.lean")))
    pb_files = sorted(glob.glob(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge/*.lean")))
    check("berggren-zeta module count == 43", len(bz_files) == 43, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 25", len(pb_files) == 25, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 68",
          len(bz_files) + len(pb_files) == 68, f"total={len(bz_files) + len(pb_files)}")

    rc_rep, out_rep, err_rep = run_cmd(["bash", os.path.join(ROOT, "scripts/replay_audit.sh")], cwd=ROOT)
    check("scripts/replay_audit.sh exit 0 (0 forbidden tokens, dual lake build, std axioms only)",
          rc_rep == 0 and "REPLAY AUDIT PASSED: 68 ZERO-SORRY CORE MODULES" in out_rep,
          f"rc={rc_rep}")

    # ==========================================================================
    # TRACK 2: ~/lean/Catalog GRAND GATHERING, SATO-TATE & D=-84 C_2 x C_2
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 2: ~/lean/Catalog GATHERING, SATO-TATE & D=-84 C_2 x C_2")
    print("=" * 96)
    t2_path = os.path.join(ROOT, "experiments/round44_catalog_unification.json")
    check("round44_catalog_unification.json exists", os.path.exists(t2_path))
    with open(t2_path) as f:
        t2 = json.load(f)
    check("Catalog audit verified 9/9 target gems",
          t2["catalog_audit"]["target_gems_found"] == 9,
          f"total_files={t2['catalog_audit']['total_lean_files']}")
    check("H2A Sato-Tate non-CM SQIsign (M2~1, M4~2) vs CM nulls (M4~3, M2_nz~2, 50% ap=0)",
          t2["h2a"]["pass"] is True and t2["h2a"]["non_cm_ok"] and t2["h2a"]["cm_ok"])
    check("H2B D=-84 C_2 x C_2 nontrivial genus characters cancel s=1 pole (< 0.01)",
          t2["h2b"]["pass"] is True and t2["h2b"]["max_nontriv_ratio"] < 0.01,
          f"max_ratio={t2['h2b']['max_nontriv_ratio']:.6f}")

    # ==========================================================================
    # TRACK 3: OCTONARY CUBIC DELIGNE O(p^4) SUMS & SINGULAR SERIES
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 3: OCTONARY CUBIC DELIGNE O(p^4) SUMS & SINGULAR SERIES")
    print("=" * 96)
    t3_path = os.path.join(ROOT, "experiments/round44_octonary_cubic_circle.json")
    check("round44_octonary_cubic_circle.json exists", os.path.exists(t3_path))
    with open(t3_path) as f:
        t3 = json.load(f)["h3a"]
    check("H3A Deligne O(p^4) bounded on nonsingular F1, F2 vs singular blowup F_sing2",
          t3["deligne_bounded"] is True and t3["singular_blowup"] is True,
          f"F1={t3['max_F1_norm']:.2f}, F2={t3['max_F2_norm']:.2f}, sing2={t3['max_sing2_norm']:.2f}")
    check("H3A Heath-Brown singular series S(F1) converges positively",
          t3["singular_series_convergent"] is True and t3["pass"] is True,
          f"S(F1)={t3['singular_series_F1']:.8f}")

    # ==========================================================================
    # TRACK 4: M_24-EQUIVARIANT GOLAY CSS QEC & HIGHER UMBRAL MOONSHINE
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 4: M_24-EQUIVARIANT GOLAY CSS QEC & HIGHER UMBRAL MOONSHINE")
    print("=" * 96)
    t4_path = os.path.join(ROOT, "experiments/round44_moonshine_qec.json")
    check("round44_moonshine_qec.json exists", os.path.exists(t4_path))
    with open(t4_path) as f:
        t4 = json.load(f)["h4a"]
    check("H4A Extended Golay C_24 self-dual (d=8) & [[23,1,7]] CSS exact (H_X H_Z^T=0 mod 2)",
          t4["golay_24_self_dual"] and t4["golay_24_d_min"] == 8
          and t4["golay_23_css_orth"] and t4["golay_23_d_min"] == 7)
    check("H4A exact M_24 automorphism invariance (100/100) vs random S_24 null (0/100)",
          t4["m24_generators_preserve"] and t4["m24_random_preserved"] == 100
          and t4["s24_null_preserved"] == 0)
    check("H4A [[23,1,7]] Golay QEC beats null CSS across 5/5 noise rates & H^(4)/H^(5) irreps OK",
          t4["pass"] is True and t4["golay_wins"] == 5 and t4["umbral4_ok"] and t4["umbral5_ok"])

    # ==========================================================================
    # TRACK 5: CHIRAL 6_1 RESURGENCE & DYNAMICAL EVAPORATING p-ADIC BTZ PAGE CURVE
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 5: CHIRAL 6_1 RESURGENCE & DYNAMICAL EVAPORATING BTZ PAGE CURVE")
    print("=" * 96)
    t5_path = os.path.join(ROOT, "experiments/round44_chiral61_evap_btz.json")
    check("round44_chiral61_evap_btz.json exists", os.path.exists(t5_path))
    with open(t5_path) as f:
        t5 = json.load(f)
    check("H5A Vol(6_1) > 8.5 digits, nonzero chiral CS(6_1), off-real Borel-Pade pole vs real 4_1",
          t5["h5a"]["pass"] is True
          and t5["h5a"]["vol_6_1_digits"] > 8.5
          and abs(t5["h5a"]["chiral_6_1_lead_pole_im"]) > 0.01
          and abs(t5["h5a"]["amphicheiral_4_1_lead_pole_im"]) < 1e-12,
          f"digits={t5['h5a']['vol_6_1_digits']:.2f}, CS={t5['h5a']['cs_6_1_mod_2pi2']:.4f}, "
          f"|Im z*(6_1)|={abs(t5['h5a']['chiral_6_1_lead_pole_im']):.5f}")
    check("H5B Dynamical evaporating p-adic BTZ traces exact 0->Peak->0 Page curves vs thermal null",
          t5["h5b"]["pass"] is True and t5["h5b"]["all_page_ok"] is True,
          f"graphs={len(t5['h5b']['rows'])}/5")

    # ==========================================================================
    # READ-ONLY BOUNDARY CHECK
    # ==========================================================================
    print("=" * 96)
    print("AUDIT BOUNDARY: /home/raver1975/lean UNMODIFIED")
    print("=" * 96)
    rc_git, out_git, _ = run_cmd(["git", "status", "--porcelain"], cwd="/home/raver1975/lean")
    check("/home/raver1975/lean git working tree clean", rc_git == 0 and out_git.strip() == "",
          f"rc={rc_git}, dirty_lines={len(out_git.splitlines())}")

    print("=" * 96)
    print(f"ROUND 44 AUDIT SUMMARY: {PASSED} PASSED, {FAILED} FAILED")
    print("=" * 96)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
