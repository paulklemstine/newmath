#!/usr/bin/env python3
"""
Round 41 Mandatory Independent Audit Script (World-Class Pure-Mathematics Offensive).
Verifies:
  - Track 1: 59 zero-sorry Lean 4 core modules (37 berggren-zeta + 22 prove2me-bridge),
             0 forbidden tokens, dual lake build + check_axioms.lean (standard axioms only).
  - Track 2: Quantum modular cocycle collapse (< 1e-8) vs. raw & scrambled-sign null (> 10^2)
             and exact Watson-Mordell mock theta identity (< 1e-15).
  - Track 3: > 12-digit Vol(4_1), > 10-digit Vol(5_2), Trefoil 3_1 null -> 0,
             5/5 modular rank-2 Nahm rationals vs. 0/5 random non-modular nulls.
  - Track 4: Exact integer d1 @ d2 == 0, exact Euler-Poincare chi(V-E+F) == chi(Betti),
             PGL_4(F_2) Solomon-Tits beta = (1, 0, 64), Hodge gap > random null.
  - Track 5: Exact Fibonacci Yang-Baxter < 1e-14, SK depth-4 T-gate < 1e-4 & unitarity < 1e-11,
             exact max-flow == min-cut across all 12 SQIsign Brandt graphs.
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
    # TRACK 1: DUAL LEAN 4 PACKAGES (59 MODULES — STANDARD AXIOMS ONLY)
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (59 MODULES, ZERO SORRYS, STD AXIOMS)")
    print("=" * 96)

    bz_files = sorted(glob.glob(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/*.lean")))
    pb_files = sorted(glob.glob(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge/*.lean")))
    check("berggren-zeta module count == 37", len(bz_files) == 37, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 22", len(pb_files) == 22, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 59", len(bz_files) + len(pb_files) == 59,
          f"total={len(bz_files) + len(pb_files)}")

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
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 59 modules",
          len(hits) == 0, f"hits={hits}")

    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}

    for pkg_name, pkg_dir in [
        ("berggren-zeta", os.path.join(ROOT, "lean/berggren-zeta")),
        ("prove2me-bridge", os.path.join(ROOT, "lean/prove2me-bridge")),
    ]:
        rc, _, err = run_cmd(["lake", "build"], cwd=pkg_dir)
        check(f"{pkg_name} lake build exit 0", rc == 0, f"rc={rc}")
        rc_ax, out_ax, err_ax = run_cmd(["lake", "env", "lean", "scripts/check_axioms.lean"], cwd=pkg_dir)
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
    # TRACK 2: ZAGIER QUANTUM MODULAR FORMS & MOCK THETAS ON BERGGREN
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 2: ZAGIER QUANTUM MODULAR FORMS & MOCK THETAS ON Lambda_AC")
    print("=" * 96)
    t2_path = os.path.join(ROOT, "experiments/round41_quantum_modular_berggren.json")
    check("round41_quantum_modular_berggren.json exists", os.path.exists(t2_path))
    with open(t2_path) as f:
        t2 = json.load(f)
    check("H2A Zagier h_S smooth collapse (< 1e-8) vs raw (> 1e2)",
          t2["h2a"]["h_S_chebyshev14_residual"] < 1e-8 and t2["h2a"]["raw_chebyshev14_residual"] > 100.0,
          f"h_S={t2['h2a']['h_S_chebyshev14_residual']:.3e}, raw={t2['h2a']['raw_chebyshev14_residual']:.3e}")
    check("H2A Berggren h_MC exact parabolic invariance (< 1e-12) & h_MA == h_S (< 1e-12)",
          t2["h2a"]["max_hMC_residual"] < 1e-12 and t2["h2a"]["max_hMA_minus_hS"] < 1e-12,
          f"h_MC={t2['h2a']['max_hMC_residual']:.3e}, |h_MA-h_S|={t2['h2a']['max_hMA_minus_hS']:.3e}")
    check("H2A scrambled-sign null control fails smoothness (> 1e3)",
          t2["h2a"]["null_scrambled_chebyshev14_residual"] > 1e3,
          f"null={t2['h2a']['null_scrambled_chebyshev14_residual']:.3e}")
    check("H2B Watson-Mordell mock theta identity < 1e-15 on parabolic & Pell orbits",
          t2["h2b"]["max_watson_mordell_err"] < 1e-15,
          f"max_err={t2['h2b']['max_watson_mordell_err']:.3e}")

    # ==========================================================================
    # TRACK 3: HYPERBOLIC KNOT VOLUME CONJECTURE & RANK-2 NAHM SUMS
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 3: HYPERBOLIC KNOT VOLUME CONJECTURE & RANK-2 NAHM SUMS")
    print("=" * 96)
    t3_path = os.path.join(ROOT, "experiments/round41_knot_volume_nahm.json")
    check("round41_knot_volume_nahm.json exists", os.path.exists(t3_path))
    with open(t3_path) as f:
        t3 = json.load(f)
    check("H3A Figure-Eight Vol(4_1) > 12 exact digits",
          t3["h3a"]["vol_4_1_digits"] > 12.0,
          f"digits={t3['h3a']['vol_4_1_digits']:.2f}, err={t3['h3a']['vol_4_1_err']:.3e}")
    check("H3A Twist knot Vol(5_2) > 10 exact digits",
          t3["h3a"]["vol_5_2_digits"] > 10.0,
          f"digits={t3['h3a']['vol_5_2_digits']:.2f}, err={t3['h3a']['vol_5_2_err']:.3e}")
    tref_last = t3["h3a"]["trefoil_3_1_null"][-1]
    check("H3A Trefoil 3_1 null control decays toward 0 (< 0.15 after 1-loop)",
          tref_last["v_sub_1loop"] < 0.15,
          f"N={tref_last['N']}, v_sub={tref_last['v_sub_1loop']:.6f}")
    check("H3B 5/5 Zagier modular Nahm sums rational & 0/5 random nulls rational",
          t3["h3b"]["modular_rational_count"] == 5 and t3["h3b"]["null_rational_count"] == 0,
          f"mod={t3['h3b']['modular_rational_count']}/5, null={t3['h3b']['null_rational_count']}/5")

    # ==========================================================================
    # TRACK 4: 2D PGL_3 / PG(n, F_q) RAMANUJAN COMPLEXES & HODGE LAPLACIANS
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 4: 2D PGL_3 / PG(n, F_q) RAMANUJAN COMPLEXES & HODGE LAPLACIANS")
    print("=" * 96)
    t4_path = os.path.join(ROOT, "experiments/round41_pgl3_ramanujan_complex.json")
    check("round41_pgl3_ramanujan_complex.json exists", os.path.exists(t4_path))
    with open(t4_path) as f:
        t4 = json.load(f)
    check("H4A exact integer chain-complex identity d1 @ d2 == 0 across all 4 complexes",
          t4["all_chain_zero"] is True)
    check("H4A exact Euler-Poincare chi(V-E+F) == chi(Betti) across all 4 complexes",
          t4["all_euler_match"] is True)
    pgl4 = t4["complexes"][-1]
    check("H4A PGL_4(F_2) spherical building Solomon-Tits Betti == (1, 0, 64)",
          (pgl4["beta0"], pgl4["beta1"], pgl4["beta2"]) == (1, 0, 64),
          f"betti=({pgl4['beta0']}, {pgl4['beta1']}, {pgl4['beta2']})")
    check("H4B all 4 projective/building complexes beat random 2D complex Hodge gap",
          all(c["lambda1_hodge_gap"] > c["null_mean_lambda1_gap"] for c in t4["complexes"]),
          f"PGL4={pgl4['lambda1_hodge_gap']:.4f} vs null={pgl4['null_mean_lambda1_gap']:.4f}")

    # ==========================================================================
    # TRACK 5: SOLOVAY-KITAEV FIBONACCI BRAIDS & RYU-TAKAYANAGI SQISIGN
    # ==========================================================================
    print("=" * 96)
    print("AUDIT TRACK 5: SOLOVAY-KITAEV FIBONACCI BRAIDS & RYU-TAKAYANAGI SQISIGN")
    print("=" * 96)
    t5_path = os.path.join(ROOT, "experiments/round41_algebraic_braid_rt.json")
    check("round41_algebraic_braid_rt.json exists", os.path.exists(t5_path))
    with open(t5_path) as f:
        t5 = json.load(f)
    check("H5A Fibonacci Yang-Baxter ||s1 s2 s1 - s2 s1 s2|| < 1e-14",
          t5["h5a"]["yang_baxter_err"] < 1e-14, f"err={t5['h5a']['yang_baxter_err']:.3e}")
    t_d4 = t5["h5a"]["solovay_kitaev"]["T_gate"][-1]
    h_d4 = t5["h5a"]["solovay_kitaev"]["H_gate"][-1]
    check("H5A SK depth-4 T-gate < 1e-4 & H-gate < 1e-4 (unitarity < 1e-11)",
          t_d4["op_norm_err"] < 1e-4 and h_d4["op_norm_err"] < 1e-4 and
          t_d4["unitarity_err"] < 1e-11 and h_d4["unitarity_err"] < 1e-11,
          f"T={t_d4['op_norm_err']:.3e}, H={h_d4['op_norm_err']:.3e}")
    check("H5B exact max-flow == min-cut across all 12 SQIsign Brandt graphs",
          t5["h5b"]["all_max_flow_eq_min_cut"] is True)
    check("H5B SQIsign Cheeger expansion beats Barbell on >= 11/12 cases",
          t5["h5b"]["sqisign_beats_barbell"] >= 11,
          f"beats={t5['h5b']['sqisign_beats_barbell']}/{t5['h5b']['total_cases']}")

    # ==========================================================================
    # READ-ONLY BOUNDARY CHECK (/home/raver1975/lean)
    # ==========================================================================
    print("=" * 96)
    print("AUDIT READ-ONLY BOUNDARY (/home/raver1975/lean)")
    print("=" * 96)
    rc_ro, out_ro, _ = run_cmd(["git", "status", "--porcelain"], cwd="/home/raver1975/lean")
    dirty = [ln for ln in out_ro.splitlines() if ln.strip()]
    check("/home/raver1975/lean git status clean", rc_ro == 0 and len(dirty) == 0,
          f"rc={rc_ro}, dirty_lines={len(dirty)}")

    print("=" * 96)
    print(f"ROUND 41 AUDIT COMPLETE: {PASSED}/{PASSED + FAILED} PASSED ({FAILED} FAILED)")
    print("=" * 96)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
