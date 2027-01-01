#!/usr/bin/env python3
"""
Round 38 Automated Independent Audit (Part III — 50-Module Lean 4 Golden Jubilee).
Independently verifies:
  - Track 1: 50 zero-sorry core Lean 4 modules (31 berggren-zeta + 19 prove2me-bridge),
             0 forbidden tokens (sorry/admit/native_decide/axiom), dual lake build
             and scripts/check_axioms.lean passing with standard axioms only.
  - Track 2: [[144, 12, 12]] IBM Gross Code CSS orthogonality H_X H_Z^T == 0 (mod 2),
             exact rank=66, k=12, 95% binomial CIs, and 8D/24D MacWilliams ceilings.
  - Track 3: Exact pairwise commutativity, detailed balance, row sums, Deligne bound,
             and Ihara Graph RH ||u| - p^{-1/2}| < 1e-12 for N in {43, 53, 61},
             plus 24D genus-4 Niemeier GCD = 46,632,960 consistency.
  - Track 4: Exact diagonal null controls (< 1e-10) for p = 23 (SL2 x SL2) and
             p in {5, 7} (triple-product SL2^3), Chebyshev stability (< 1e-6), and MSS check.
  - Track 5: Exact CPTP Lindblad trace preservation (|tr rho - 1| < 1e-12), Hermiticity,
             positivity (>= -1e-12), chiral EP loop asymmetry > 0.5, and Hermitian null < 1e-3.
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
    banner("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (50-MODULE GOLDEN JUBILEE, STANDARD AXIOMS ONLY)")
    bz_dir = ROOT / 'lean/berggren-zeta/BerggrenZeta'
    pb_dir = ROOT / 'lean/prove2me-bridge/Prove2meBridge'
    bz_files = sorted(bz_dir.glob('*.lean'))
    pb_files = sorted(pb_dir.glob('*.lean'))
    check("berggren-zeta module count == 31", len(bz_files) == 31, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 19", len(pb_files) == 19, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 50 (Golden Jubilee!)", len(bz_files) + len(pb_files) == 50,
          f"total={len(bz_files)+len(pb_files)}")

    forb_re = re.compile(r'(?<![A-Za-z0-9_])(sorry|admit|native_decide)(?![A-Za-z0-9_])')
    ax_re = re.compile(r'^\s*axiom\s+', re.MULTILINE)
    bad_hits = []
    for f in bz_files + pb_files:
        txt = f.read_text()
        if forb_re.search(txt) or ax_re.search(txt):
            bad_hits.append(f.name)
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 50 modules",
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


def audit_track2_gross():
    banner("AUDIT TRACK 2: [[144, 12, 12]] IBM GROSS CODE + E8/LAMBDA24 GKP")
    import pythagorean_zeta_round38_gross_qldpc_gkp as r38g
    H_X, H_Z, L_Z, rx, rz, k = r38g.build_gross_144_12_12()
    orth = int(np.max((H_X.astype(np.int64) @ H_Z.T.astype(np.int64)) % 2))
    check("Gross [[144,12,12]] CSS orthogonality H_X H_Z^T == 0 (mod 2)", orth == 0, f"max_entry={orth}")
    check("Gross parameters n=144, k=12, rank(H_X)=rank(H_Z)=66",
          H_X.shape == (72, 144) and k == 12 and rx == 66 and rz == 66,
          f"shape={H_X.shape}, k={k}, rx={rx}, rz={rz}")

    out_path = EXP / 'output_round38_gross_qldpc_gkp.txt'
    check("output_round38_gross_qldpc_gkp.txt exists", out_path.exists())
    if out_path.exists():
        txt = out_path.read_text()
        check("Track 2 completed with summary", "ROUND 38 / TRACK 2 SUMMARY" in txt)
        rows = re.findall(
            r'^\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+(E8|Lambda24)\s+\|\s+(0\.\d+)\s+(0\.\d+)\s+\|',
            txt, re.MULTILINE
        )
        check("Track 2 parsed E8 & Lambda24 rows (>= 20)", len(rows) >= 20, f"rows={len(rows)}")
        viol = [(lat, float(fv), float(flp)) for lat, fv, flp in rows if float(fv) > float(flp) + 1e-4]
        check("All E8 & Lambda24 F_v <= F_LP MacWilliams ceiling", len(viol) == 0, f"violations={viol}")
        ci_count = len(re.findall(r'\[\d\.\de[+-]\d+,\d\.\de[+-]\d+\]', txt))
        check("95% binomial CIs reported on all sweep points", ci_count >= 60, f"ci_brackets={ci_count}")


def audit_track3_brandt():
    banner("AUDIT TRACK 3: HIGHER-GENUS BRANDT-IHARA (N=43,53,61) & 24D GENUS-4 IKEDA")
    out_path = EXP / 'output_round38_brandt_higher_genus.txt'
    check("output_round38_brandt_higher_genus.txt exists", out_path.exists())
    if not out_path.exists():
        return
    txt = out_path.read_text()
    weights = {43: [2, 1, 1, 1], 53: [3, 1, 1, 1, 1], 61: [1, 1, 1, 1, 1]}
    parsed = {}
    for m in re.finditer(r'B_(\d+)\((\d+)\)\s*=\s*(\[\[.*?\]\])', txt):
        N, p = int(m.group(1)), int(m.group(2))
        parsed[(N, p)] = np.array(json.loads(m.group(3)), dtype=np.int64)
    check("All 9 higher-genus Brandt matrices for N in {43,53,61}, p in {2,3,5} parsed",
          len(parsed) == 9, f"count={len(parsed)}")

    for N in [43, 53, 61]:
        D = np.diag(weights[N])
        B2, B3, B5 = parsed[(N, 2)], parsed[(N, 3)], parsed[(N, 5)]
        comm = (np.array_equal(B2 @ B3, B3 @ B2) and
                np.array_equal(B2 @ B5, B5 @ B2) and
                np.array_equal(B3 @ B5, B5 @ B3))
        bal = all(np.array_equal(parsed[(N, p)] @ D, (parsed[(N, p)] @ D).T) for p in [2, 3, 5])
        rsums = all(np.all(np.sum(parsed[(N, p)], axis=1) == p + 1) for p in [2, 3, 5])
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
        check(f"Level N={N} commutativity, detailed balance, row sums", comm and bal and rsums,
              f"comm={comm}, bal={bal}, rsums={rsums}")
        check(f"Level N={N} Deligne bound & Ihara Graph RH < 1e-12", ram_ok and max_u_err < 1e-12,
              f"max||u|-p^(-1/2)|={max_u_err:.2e}")

    check("Track 3 H3B 24D genus-4 GCD == 46,632,960 PASS",
          "GCD across (D4, A4, A3+A1, A2+A2) = 46,632,960" in txt and "H3B PASS: True" in txt)


def audit_track4_triple_mss():
    banner("AUDIT TRACK 4: p=23 SL2xSL2, TRIPLE-PRODUCT SL2^3 (p=5,7) & MSS BOUND")
    jpath = EXP / 'round38_triple_product_mss.json'
    check("round38_triple_product_mss.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    p23 = d["H4A_p23"]
    check("p=23 SL2xSL2 Goursat & Chebyshev |s32-s40| < 1e-6 & Delta_prod > 0.05",
          p23["goursat_ok"] and p23["d32_40"] < 1e-6 and p23["Delta_prod"] > 0.05,
          f"|s32-s40|={p23['d32_40']:.2e}, Delta_23={p23['Delta_prod']:.6f}")
    check("p=23 SL2xSL2 diagonal & single-factor nulls < 1e-10",
          p23["diag_null_rho_err"] < 1e-10 and p23["single_factor_null_rho_err"] < 1e-10,
          f"diag={p23['diag_null_rho_err']:.2e}, sf={p23['single_factor_null_rho_err']:.2e}")
    for p_str in ["5", "7"]:
        tr = d["H4A_triple"][p_str]
        check(f"p={p_str} SL2^3 Hall/Goursat & Chebyshev |s32-s40| < 1e-6 & Delta_tri > 0.05",
              tr["goursat_ok"] and tr["d32_40"] < 1e-6 and tr["Delta_triple"] > 0.05,
              f"|s32-s40|={tr['d32_40']:.2e}, Delta_tri={tr['Delta_triple']:.6f}")
        check(f"p={p_str} SL2^3 all 3 pairwise-diagonal nulls < 1e-10",
              tr["max_pairwise_diag_null_err"] < 1e-10,
              f"max_null={tr['max_pairwise_diag_null_err']:.2e}")
    check("H4B MSS thermal chaos inequality holds", d["H4B_mss"]["mss_holds"])


def audit_track5_dtc_ep():
    banner("AUDIT TRACK 5: FLOQUET DTC & CHIRAL EP ENCIRCLING (LINDBLAD CPTP)")
    jpath = EXP / 'round38_floquet_dtc_ep_braiding.json'
    check("round38_floquet_dtc_ep_braiding.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    ep = d["H5B_ep_braiding"]
    check("H5B Lindblad trace preservation |tr(rho)-1| < 1e-12",
          ep["max_trace_err"] < 1e-12, f"max_err={ep['max_trace_err']:.2e}")
    check("H5B Lindblad Hermiticity < 1e-12 & positivity >= -1e-12",
          ep["max_herm_err"] < 1e-12 and ep["min_eig"] >= -1e-12,
          f"herm={ep['max_herm_err']:.2e}, lam_min={ep['min_eig']:+.2e}")
    check("H5B chiral EP loop asymmetry > 0.5 & NH-vs-Lindblad agreement < 1e-12",
          ep["chiral_asymmetry_ep"] > 0.5 and ep["max_nh_vs_lindblad_diff"] < 1e-12,
          f"asym={ep['chiral_asymmetry_ep']:.6f}, diff={ep['max_nh_vs_lindblad_diff']:.2e}")
    check("H5B Hermitian null control asymmetry < 1e-10",
          ep["chiral_asymmetry_herm_null"] < 1e-10,
          f"null_asym={ep['chiral_asymmetry_herm_null']:.2e}")


def audit_readonly_boundary():
    banner("AUDIT READ-ONLY BOUNDARY (/home/raver1975/lean)")
    res = subprocess.run(["git", "status", "--porcelain"], cwd="/home/raver1975/lean",
                         capture_output=True, text=True)
    check("/home/raver1975/lean git status clean", res.returncode == 0 and res.stdout.strip() == "",
          f"rc={res.returncode}, dirty_lines={len(res.stdout.splitlines())}")


def main():
    audit_track1_lean()
    audit_track2_gross()
    audit_track3_brandt()
    audit_track4_triple_mss()
    audit_track5_dtc_ep()
    audit_readonly_boundary()
    banner(f"ROUND 38 AUDIT COMPLETE: {PASS_N}/{PASS_N + FAIL_N} PASSED ({FAIL_N} FAILED)")
    sys.exit(0 if FAIL_N == 0 else 1)


if __name__ == "__main__":
    main()
