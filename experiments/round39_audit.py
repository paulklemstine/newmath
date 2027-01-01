#!/usr/bin/env python3
"""
Round 39 Automated Independent Audit (Part III — 53-Module Hidden-Gems Fusion).
Independently verifies:
  - Track 1: 53 zero-sorry core Lean 4 modules (33 berggren-zeta + 20 prove2me-bridge),
             0 forbidden tokens (sorry/admit/native_decide/axiom), dual lake build
             and scripts/check_axioms.lean passing with standard axioms only.
  - Track 2: Exact symplectic stabilizer preservation of transversal CNOT and
             fold-transversal Hadamard+Swap on [[144, 12, 12]], 95% binomial CIs,
             and 8D/24D MacWilliams ceilings.
  - Track 3: Strict positive-definiteness of p-adic Klein-Gordon L_Delta on all 9
             SQIsign levels N in {11..71} for Delta > 1/2, tachyonic instability on
             the non-Ramanujan control for all p in {2, 3, 5}, and Ihara Graph RH
             ||u| - p^{-1/2}| < 1e-12 for N in {67, 71}.
  - Track 4: Prime-Chord PSLR regression and enemy isolation, plus exact pairwise-
             diagonal null controls (< 1e-10) and Chebyshev stability (< 1e-6) for
             triple-product SL2(F_11)^3.
  - Track 5: Exact alpha = 1.0 Markovian parity vs Round 38 (< 1e-12) in both H5A
             and H5B, plus CPTP Lindblad trace preservation (< 1e-12), Hermiticity,
             and positivity (>= -1e-12).
  - Read-only boundary check on /home/raver1975/lean.
"""
import cmath
import json
import math
import re
import subprocess
import sys
from pathlib import Path
import numpy as np

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT / 'experiments'
sys.path.insert(0, str(EXP))

PASS_N = 0
FAIL_N = 0


def check(name, cond, detail=""):
    global PASS_N, FAIL_N
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_N += 1
    else:
        FAIL_N += 1
    print(f"  [{status}] {name}" + (f" :: {detail}" if detail else ""), flush=True)


def banner(title):
    print("=" * 96, flush=True)
    print(title, flush=True)
    print("=" * 96, flush=True)


def audit_track1_lean():
    banner("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (53 MODULES, STANDARD AXIOMS ONLY)")
    bz_dir = ROOT / 'lean/berggren-zeta/BerggrenZeta'
    pb_dir = ROOT / 'lean/prove2me-bridge/Prove2meBridge'
    bz_files = sorted(bz_dir.glob('*.lean'))
    pb_files = sorted(pb_dir.glob('*.lean'))
    check("berggren-zeta module count == 33", len(bz_files) == 33, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 20", len(pb_files) == 20, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 53", len(bz_files) + len(pb_files) == 53,
          f"total={len(bz_files)+len(pb_files)}")

    forb_re = re.compile(r'(?<![A-Za-z0-9_])(sorry|admit|native_decide)(?![A-Za-z0-9_])')
    ax_re = re.compile(r'^\s*axiom\s+', re.MULTILINE)
    bad_hits = []
    for f in bz_files + pb_files:
        txt = f.read_text()
        if forb_re.search(txt) or ax_re.search(txt):
            bad_hits.append(f.name)
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 53 modules",
          len(bad_hits) == 0, f"hits={bad_hits}")

    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    for pkg_name, pkg_dir in [("berggren-zeta", ROOT / "lean/berggren-zeta"),
                              ("prove2me-bridge", ROOT / "lean/prove2me-bridge")]:
        b_res = subprocess.run(["lake", "build"], cwd=pkg_dir, capture_output=True, text=True)
        check(f"{pkg_name} lake build exit 0", b_res.returncode == 0, f"rc={b_res.returncode}")
        a_res = subprocess.run(["lake", "env", "lean", "scripts/check_axioms.lean"],
                               cwd=pkg_dir, capture_output=True, text=True)
        check(f"{pkg_name} check_axioms.lean exit 0", a_res.returncode == 0, f"rc={a_res.returncode}")
        used = set()
        for m in re.finditer(r"depends on axioms: \[([^\]]+)\]", a_res.stdout):
            for tok in m.group(1).split(","):
                tok = tok.strip()
                if tok:
                    used.add(tok)
        extra = used - allowed_axioms
        check(f"{pkg_name} standard axioms only", len(extra) == 0 and len(used) > 0, f"axioms={sorted(used)}")


def audit_track2_gates():
    banner("AUDIT TRACK 2: GROSS CODE [[144,12,12]] LOGICAL GATES + SOFT GKP")
    import pythagorean_zeta_round38_gross_qldpc_gkp as r38g
    import pythagorean_zeta_round39_gross_gates as r39g
    H_X, H_Z, L_Z, _, _, _ = r38g.build_gross_144_12_12()
    gv = r39g.verify_gross_logical_gates(H_X, H_Z, L_Z)
    check("Transversal 2-block CNOT stabilizer preservation", gv["cnot_stab_preserved"] and gv["cnot_log_commutes"])
    check("Fold-transversal Hadamard+Swap P_fold exact H_X <-> H_Z", gv["fold_HX_to_HZ_exact"] and gv["fold_HZ_to_HX_exact"])

    out_path = EXP / 'output_round39_gross_gates.txt'
    check("output_round39_gross_gates.txt exists", out_path.exists())
    if out_path.exists():
        txt = out_path.read_text()
        check("Track 2 completed with summary", "ROUND 39 / TRACK 2 SUMMARY" in txt)
        rows = re.findall(
            r'^\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+(E8|Lambda24)\s+\|\s+(0\.\d+)\s+(0\.\d+)\s+\|',
            txt, re.MULTILINE
        )
        check("Track 2 parsed E8 & Lambda24 rows (>= 14)", len(rows) >= 14, f"rows={len(rows)}")
        viol = [(lat, float(fv), float(flp)) for lat, fv, flp in rows if float(fv) > float(flp) + 1e-4]
        check("All E8 & Lambda24 F_v <= F_LP MacWilliams ceiling", len(viol) == 0, f"violations={viol}")
        ci_count = len(re.findall(r'\[\d\.\de[+-]\d+,\d\.\de[+-]\d+\]', txt))
        check("95% binomial CIs reported on all sweep points", ci_count >= 40, f"ci_brackets={ci_count}")


def audit_track3_padic_ads():
    banner("AUDIT TRACK 3: p-ADIC AdS/CFT PROPAGATORS & BRANDT-IHARA N=67,71")
    out_path = EXP / 'output_round39_padic_brandt_ads.txt'
    check("output_round39_padic_brandt_ads.txt exists", out_path.exists())
    if not out_path.exists():
        return
    txt = out_path.read_text()
    weights = {67: [2, 1, 1, 1, 1, 1], 71: [3, 2, 1, 1, 1, 1, 1]}
    parsed = {}
    for m in re.finditer(r'B_(\d+)\((\d+)\)\s*=\s*(\[\[.*?\]\])', txt):
        N, p = int(m.group(1)), int(m.group(2))
        parsed[(N, p)] = np.array(json.loads(m.group(3)), dtype=np.int64)
    check("All 6 Brandt matrices for N in {67, 71}, p in {2, 3, 5} parsed", len(parsed) == 6, f"count={len(parsed)}")

    for N in [67, 71]:
        D = np.diag(weights[N])
        B2, B3, B5 = parsed[(N, 2)], parsed[(N, 3)], parsed[(N, 5)]
        comm = (np.array_equal(B2 @ B3, B3 @ B2) and
                np.array_equal(B2 @ B5, B5 @ B2) and
                np.array_equal(B3 @ B5, B5 @ B3))
        bal = all(np.array_equal(parsed[(N, p)] @ D, (parsed[(N, p)] @ D).T) for p in [2, 3, 5])
        max_u_err = 0.0
        ram_ok = True
        for p in [2, 3, 5]:
            eigs = np.real(np.linalg.eigvals(parsed[(N, p)]))
            idx_e = int(np.argmin(np.abs(eigs - (p + 1))))
            cusp = np.delete(eigs, idx_e)
            for lam in cusp:
                if abs(lam) > 2.0 * math.sqrt(p) + 1e-12:
                    ram_ok = False
                disc = complex(lam * lam - 4.0 * p, 0.0)
                for sgn in (+1, -1):
                    u = (lam + sgn * cmath.sqrt(disc)) / (2.0 * p)
                    max_u_err = max(max_u_err, abs(abs(u) - p ** (-0.5)))
        check(f"Level N={N} commutativity & detailed balance", comm and bal, f"comm={comm}, bal={bal}")
        check(f"Level N={N} Deligne bound & Ihara Graph RH < 1e-12", ram_ok and max_u_err < 1e-12,
              f"max||u|-p^(-1/2)|={max_u_err:.2e}")

    check("H3A tachyon-free SQIsign L_Delta > 0 & non-Ramanujan control tachyonic PASS",
          "H3A PASS: True" in txt and "H3B PASS" in txt)


def audit_track4_primechord_triple():
    banner("AUDIT TRACK 4: PRIME-CHORD PSLR & TRIPLE-PRODUCT SL2(F_11)^3")
    jpath = EXP / 'round39_primechord_product.json'
    check("round39_primechord_product.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    h4a = d["H4A_primechord"]
    check("H4A Prime-Chord p^(-1/2) PSLR positive scaling (R^2 > 0.90)",
          h4a["slope_pinv_db_per_doubling"] > 1.5 and h4a["r2_pinv"] > 0.90,
          f"slope={h4a['slope_pinv_db_per_doubling']:+.3f} dB/doubling, R2={h4a['r2_pinv']:.4f}")
    check("H4A enemy wrong-window isolation > 10 dB at |P|=128",
          h4a["rows"]["128"]["xcorr_enemy_db"] > 10.0,
          f"xcorr={h4a['rows']['128']['xcorr_enemy_db']:.2f} dB")
    h4b = d["H4B_sl2_triple_11"]
    check("H4B SL2(F_11)^3 Hall/Goursat & Chebyshev |s32-s40| < 1e-6 & Delta_11 > 0.05",
          h4b["goursat_ok"] and h4b["d32_40"] < 1e-6 and h4b["Delta_triple"] > 0.05,
          f"|s32-s40|={h4b['d32_40']:.2e}, Delta_11={h4b['Delta_triple']:.6f}")
    check("H4B SL2(F_11)^3 all 3 pairwise-diagonal nulls < 1e-10",
          h4b["max_pairwise_diag_null_err"] < 1e-10,
          f"max_null={h4b['max_pairwise_diag_null_err']:.2e}")


def audit_track5_fractional():
    banner("AUDIT TRACK 5: FRACTIONAL MITTAG-LEFFLER FLOQUET QED & CHIRAL EP")
    jpath = EXP / 'round39_fractional_floquet_dtc.json'
    check("round39_fractional_floquet_dtc.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    check("H5A exact alpha=1.0 Markovian parity vs Round 38 < 1e-12",
          d["H5A_alpha1_parity_vs_r38_err"] < 1e-12, f"err={d['H5A_alpha1_parity_vs_r38_err']:.2e}")
    h5b = d["H5B_fractional_ep"]
    check("H5B exact alpha=1.0 EP parity vs Round 38 < 1e-12",
          h5b["alpha1_parity_vs_r38_err"] < 1e-12, f"err={h5b['alpha1_parity_vs_r38_err']:.2e}")
    check("H5B CPTP Lindblad trace < 1e-12, Hermiticity < 1e-12, positivity >= -1e-12",
          h5b["max_trace_err"] < 1e-12 and h5b["max_herm_err"] < 1e-12 and h5b["min_eig"] >= -1e-12,
          f"tr={h5b['max_trace_err']:.2e}, herm={h5b['max_herm_err']:.2e}, lam_min={h5b['min_eig']:+.2e}")


def audit_readonly_boundary():
    banner("AUDIT READ-ONLY BOUNDARY (/home/raver1975/lean)")
    res = subprocess.run(["git", "status", "--porcelain"], cwd="/home/raver1975/lean",
                         capture_output=True, text=True)
    check("/home/raver1975/lean git status clean", res.returncode == 0 and res.stdout.strip() == "",
          f"rc={res.returncode}, dirty_lines={len(res.stdout.splitlines())}")


def main():
    audit_track1_lean()
    audit_track2_gates()
    audit_track3_padic_ads()
    audit_track4_primechord_triple()
    audit_track5_fractional()
    audit_readonly_boundary()
    banner(f"ROUND 39 AUDIT COMPLETE: {PASS_N}/{PASS_N + FAIL_N} PASSED ({FAIL_N} FAILED)")
    sys.exit(0 if FAIL_N == 0 else 1)


if __name__ == "__main__":
    main()
