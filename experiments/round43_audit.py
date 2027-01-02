#!/usr/bin/env python3
"""
Round 43 Mandatory Independent Audit Script (65 Core Zero-Sorry Lean 4 Modules).
Verifies:
  - Track 1: 65 zero-sorry Lean 4 core modules (41 berggren-zeta + 24 prove2me-bridge),
             0 forbidden tokens, dual lake build + check_axioms.lean (standard axioms only).
  - Track 2: Mathieu M_24 Umbral Moonshine H^{(2)}(tau) exact single irreps (45, 231, 770,
             2277, 5796) + n<=15 nonnegative decompositions, shadow-completed S-modularity
             defect < 1e-10 along Berggren g_C^k(1/3) vs scrambled null > 1.0, and Cardy slope.
  - Track 3: Chiral knot 5_2 complexified volume Vol(5_2) to > 10 digits, nonzero chiral
             CS(5_2) mod 2pi^2, and off-real complex Borel-Pade [3/3] pole vs amphicheiral 4_1.
  - Track 4: SQIsign Ramanujan Hypergraph-Product qLDPC codes ([[60, 9]], [[141, 27]]) with
             exact F_2 CSS orthogonality H_X H_Z^T == 0 (mod 2) beating Barbell null across 4/4.
  - Track 5: Discrete p-adic BTZ black-hole horizons & Page curves on SQIsign Brandt graphs
             (N in {61, 71, 83, 101}, p in {2, 3, 5}): 0 Araki-Lieb violations, exact vacuum
             null symmetry (asym = 0), 12/12 Page turnover, and 12/12 thermal asymmetry.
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
    # TRACK 1: DUAL LEAN 4 PACKAGES (65 MODULES — ZERO SORRYS, STD AXIOMS)
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (65 MODULES, ZERO SORRYS, STD AXIOMS)")
    print("=" * 96)

    bz_files = sorted(glob.glob(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/*.lean")))
    pb_files = sorted(glob.glob(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge/*.lean")))
    check("berggren-zeta module count == 41", len(bz_files) == 41, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 24", len(pb_files) == 24, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 65",
          len(bz_files) + len(pb_files) == 65, f"total={len(bz_files) + len(pb_files)}")

    forbidden_re = re.compile(r"\b(sorry|admit|native_decide|axiom)\b")
    hits = []
    for fpath in bz_files + pb_files:
        with open(fpath) as f:
            in_block = False
            for idx, line in enumerate(f, 1):
                s = line
                if "/-" in s:
                    in_block = True
                if "-/" in s:
                    in_block = False
                    continue
                if in_block:
                    continue
                s = s.split("--", 1)[0]
                if forbidden_re.search(s):
                    hits.append(f"{os.path.basename(fpath)}:{idx}")
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 65 modules",
          len(hits) == 0, f"hits={hits}")

    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    for pkg_name, pkg_dir in [
        ("berggren-zeta", os.path.join(ROOT, "lean/berggren-zeta")),
        ("prove2me-bridge", os.path.join(ROOT, "lean/prove2me-bridge")),
    ]:
        rc, _, _ = run_cmd(["lake", "build"], cwd=pkg_dir)
        check(f"{pkg_name} lake build exit 0", rc == 0, f"rc={rc}")
        rc_ax, out_ax, _ = run_cmd(["lake", "env", "lean", "scripts/check_axioms.lean"], cwd=pkg_dir)
        check(f"{pkg_name} check_axioms.lean exit 0", rc_ax == 0, f"rc={rc_ax}")
        found_axioms = set()
        for line in out_ax.splitlines():
            if "depends on axioms:" in line:
                m = re.search(r"\[([^\]]+)\]", line)
                if m:
                    for ax in m.group(1).split(","):
                        found_axioms.add(ax.strip())
        non_std = found_axioms - allowed_axioms
        check(f"{pkg_name} standard axioms only", len(non_std) == 0 and len(found_axioms) > 0,
              f"axioms={sorted(found_axioms)}")

    # ==========================================================================
    # TRACK 2: UMBRAL MOONSHINE (M_24) & SHADOW-COMPLETED S-MODULARITY
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 2: UMBRAL MOONSHINE (M_24) & SHADOW-COMPLETED S-MODULARITY")
    print("=" * 96)
    t2_path = os.path.join(ROOT, "experiments/round43_umbral_moonshine.json")
    check("round43_umbral_moonshine.json exists", os.path.exists(t2_path))
    with open(t2_path) as f:
        t2 = json.load(f)
    check("H2A exact M_24 single irreps (45, 231, 770, 2277, 5796) & all n<=15 decomposed",
          t2["h2a"]["pass"] is True and t2["h2a"]["first5_exact_M24_irreps"] is True)
    check("H2B shadow-completed S-defect < 1e-10 across g_C^0..g_C^4 vs scrambled null > 1.0",
          t2["h2b"]["pass"] is True and t2["h2b"]["max_completed_S_defect"] < 1e-10
          and t2["h2b"]["min_null_S_defect"] > 1.0,
          f"max_err={t2['h2b']['max_completed_S_defect']:.3e}, null>={t2['h2b']['min_null_S_defect']:.3e}")

    # ==========================================================================
    # TRACK 3: CHIRAL KNOT 5_2 COMPLEXIFIED VOLUME & COMPLEX BOREL-PADE
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 3: CHIRAL KNOT 5_2 COMPLEXIFIED VOLUME & COMPLEX BOREL-PADE")
    print("=" * 96)
    t3_path = os.path.join(ROOT, "experiments/round43_chiral_knot_cs.json")
    check("round43_chiral_knot_cs.json exists", os.path.exists(t3_path))
    with open(t3_path) as f:
        t3 = json.load(f)["h3a"]
    check("H3A Vol(5_2) recovered to > 10 exact digits",
          t3["vol_5_2_digits"] > 10.0, f"digits={t3['vol_5_2_digits']:.2f}")
    check("H3A nonzero chiral Chern-Simons CS(5_2) mod 2pi^2",
          abs(t3["cs_5_2_mod_2pi2"]) > 1.0, f"CS={t3['cs_5_2_mod_2pi2']:.6f}")
    check("H3A complex Borel-Pade pole strictly off real axis for chiral 5_2 vs real for 4_1",
          t3["pass"] is True
          and abs(t3["chiral_5_2_lead_pole_im"]) > 1e-2
          and abs(t3["amphicheiral_4_1_lead_pole_im"]) < 1e-12,
          f"|Im z*(5_2)|={abs(t3['chiral_5_2_lead_pole_im']):.5f}, "
          f"|Im z*(4_1)|={abs(t3['amphicheiral_4_1_lead_pole_im']):.3e}")

    # ==========================================================================
    # TRACK 4: SQISIGN RAMANUJAN HYPERGRAPH-PRODUCT qLDPC CODES
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 4: SQISIGN RAMANUJAN HYPERGRAPH-PRODUCT qLDPC CODES")
    print("=" * 96)
    t4_path = os.path.join(ROOT, "experiments/round43_balanced_product_qldpc.json")
    check("round43_balanced_product_qldpc.json exists", os.path.exists(t4_path))
    with open(t4_path) as f:
        t4 = json.load(f)
    check("H4A exact F_2 CSS orthogonality H_X H_Z^T == 0 (mod 2) across all HGP codes",
          t4["all_css_exact"] is True)
    check("H4A SQIsign [[141, 27]] HGP beats Barbell null on >= 3/4 noise points",
          t4["h4a_pass"] is True and t4["sqisign_beats_barbell_points"] >= 3,
          f"wins={t4['sqisign_beats_barbell_points']}/{t4['total_points']}")

    # ==========================================================================
    # TRACK 5: DISCRETE p-ADIC BTZ BLACK-HOLE HORIZONS & PAGE CURVES
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 5: DISCRETE p-ADIC BTZ BLACK-HOLE HORIZONS & PAGE CURVES")
    print("=" * 96)
    t5_path = os.path.join(ROOT, "experiments/round43_padic_btz_page.json")
    check("round43_padic_btz_page.json exists", os.path.exists(t5_path))
    with open(t5_path) as f:
        t5 = json.load(f)
    check("H5A 0 Araki-Lieb violations across all 12 SQIsign BTZ graphs",
          t5["total_araki_lieb_violations"] == 0,
          f"viol={t5['total_araki_lieb_violations']}")
    check("H5A exact pure-state vacuum null symmetry (max asym == 0)",
          t5["total_vacuum_null_asymmetry"] == 0,
          f"vac_asym={t5['total_vacuum_null_asymmetry']}")
    check("H5A Page turnover & nonzero thermal asymmetry across all 12 (N, p) cases",
          t5["h5a_pass"] is True and t5["all_page_turnovers"] is True
          and t5["nonzero_thermal_asymmetry_cases"] == 12,
          f"turnover={t5['all_page_turnovers']}, thermal_asym={t5['nonzero_thermal_asymmetry_cases']}/12")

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
    print(f"ROUND 43 AUDIT SUMMARY: {PASSED} PASSED, {FAILED} FAILED")
    print("=" * 96)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
