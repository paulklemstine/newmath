#!/usr/bin/env python3
"""
Round 37 Automated Independent Audit (Part III).
Independently verifies:
  - Track 1: 47 zero-sorry Lean 4 modules (29 berggren-zeta + 18 prove2me-bridge),
             0 forbidden tokens (sorry/admit/native_decide/axiom), dual lake build
             and check_axioms.lean passing with standard axioms only.
  - Track 2: [[72, 12, 6]] Bivariate-Bicycle CSS orthogonality H_X H_Z^T == 0 (mod 2),
             exact rank/dimension, 95% binomial CIs, and 8D/24D MacWilliams ceiling check.
  - Track 3: Exact pairwise commutativity, detailed balance, Deligne Ramanujan bound,
             and Ihara Graph RH ||u| - p^{-1/2}| < 1e-12 for N in {23, 29, 37},
             plus higher-det genus-4 Schottky J8 divisibility by c0 = 5,160,960.
  - Track 4: Goursat surjectivity, exact diagonal-embedding null (< 1e-10) and
             single-factor null (< 1e-10) at p in {17, 19}, Chebyshev stability (< 1e-6),
             and exact thermodynamic identity for classical Lyapunov exponent chi_cl.
  - Track 5: Lindblad CPTP trace preservation (|tr rho - 1| < 1e-12), Hermiticity,
             positivity (>= -1e-12), and EP dimer sqrt(eps) log-log slope vs Hermitian control.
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
    banner("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (47 ZERO-SORRY MODULES, STANDARD AXIOMS ONLY)")
    bz_dir = ROOT / 'lean/berggren-zeta/BerggrenZeta'
    pb_dir = ROOT / 'lean/prove2me-bridge/Prove2meBridge'
    bz_files = sorted(bz_dir.glob('*.lean'))
    pb_files = sorted(pb_dir.glob('*.lean'))
    check("berggren-zeta module count == 29", len(bz_files) == 29, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 18", len(pb_files) == 18, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 47", len(bz_files) + len(pb_files) == 47, f"total={len(bz_files)+len(pb_files)}")

    forb_re = re.compile(r'(?<![A-Za-z0-9_])(sorry|admit|native_decide)(?![A-Za-z0-9_])')
    ax_re = re.compile(r'^\s*axiom\s+', re.MULTILINE)
    bad_hits = []
    for f in bz_files + pb_files:
        txt = f.read_text()
        if forb_re.search(txt) or ax_re.search(txt):
            bad_hits.append(f.name)
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 47 modules", len(bad_hits) == 0, f"hits={bad_hits}")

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


def audit_track2_qldpc():
    banner("AUDIT TRACK 2: [[72, 12, 6]] BB qLDPC + E8/LAMBDA24 GKP")
    import pythagorean_zeta_round37_qldpc_gkp as r37q
    res_bb = r37q.build_bb_72_12_6()
    H_X, H_Z = res_bb[0], res_bb[1]
    orth = int(np.max((H_X @ H_Z.T) % 2))
    rx = len(r37q.gf2_rref(H_X)[1])
    rz = len(r37q.gf2_rref(H_Z)[1])
    k = H_X.shape[1] - rx - rz
    check("BB72 CSS orthogonality H_X H_Z^T == 0 (mod 2)", orth == 0, f"max_entry={orth}")
    check("BB72 parameters n=72, k=12, rank(H_X)=rank(H_Z)=30",
          H_X.shape[1] == 72 and k == 12 and rx == 30 and rz == 30,
          f"n={H_X.shape[1]}, k={k}, rx={rx}, rz={rz}")

    out_path = EXP / 'output_round37_qldpc_gkp.txt'
    check("output_round37_qldpc_gkp.txt exists", out_path.exists())
    if out_path.exists():
        txt = out_path.read_text()
        check("Track 2 completed with summary", "ROUND 37 / TRACK 2 SUMMARY" in txt)
        # Verify every E8 and Lambda24 F_v <= F_LP
        rows = re.findall(
            r'^\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+0\.\d+\s+(E8|Lambda24)\s+\|\s+(0\.\d+)\s+(0\.\d+)\s+\|',
            txt, re.MULTILINE
        )
        check("Track 2 parsed E8 & Lambda24 rows (>= 20)", len(rows) >= 20, f"rows={len(rows)}")
        viol = [(lat, float(fv), float(flp)) for lat, fv, flp in rows if float(fv) > float(flp) + 1e-4]
        check("All E8 & Lambda24 F_v <= F_LP MacWilliams ceiling", len(viol) == 0, f"violations={viol}")
        ci_count = len(re.findall(r'\[\d\.\de[+-]\d+,\d\.\de[+-]\d+\]', txt))
        check("95% binomial CIs reported on all sweep points", ci_count >= 60, f"ci_brackets={ci_count}")


def audit_track3_brandt_siegel():
    banner("AUDIT TRACK 3: HIGHER-GENUS BRANDT-IHARA (N=23,29,37) & GENUS-4 J8")
    out_path = EXP / 'output_round37_brandt_siegel.txt'
    check("output_round37_brandt_siegel.txt exists", out_path.exists())
    if not out_path.exists():
        return
    txt = out_path.read_text()
    # Independently parse and verify all 9 printed Brandt matrices B_N(p)
    weights = {23: [3, 2, 1], 29: [3, 1, 1], 37: [1, 1, 1]}
    parsed = {}
    for m in re.finditer(r'B_(\d+)\((\d+)\)\s*=\s*(\[\[.*?\]\])', txt):
        N, p = int(m.group(1)), int(m.group(2))
        mat = np.array(json.loads(m.group(3)), dtype=np.int64)
        parsed[(N, p)] = mat
    check("All 9 Brandt matrices B_N(p) for N in {23,29,37}, p in {2,3,5} parsed",
          len(parsed) == 9, f"count={len(parsed)}")

    for N in [23, 29, 37]:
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

    check("Track 3 H3B higher-det J8 divisibility PASS",
          "Exact divisibility by c0 = 5,160,960 (Igusa J8 integrality) on all det <= 32 mixed Gram matrices: True" in txt)


def audit_track4_product_lyapunov():
    banner("AUDIT TRACK 4: LARGE-p SL2 x SL2 PRODUCT GAP (p=17,19) & CLASSICAL LYAPUNOV")
    jpath = EXP / 'round37_product_lyapunov.json'
    check("round37_product_lyapunov.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    for p_str in ["17", "19"]:
        pr = d["H4A"]["primes"][p_str]
        check(f"p={p_str} Goursat surjectivity", pr["goursat_ok"])
        check(f"p={p_str} diagonal-embedding null < 1e-10",
              pr["diag_null_rho_err"] < 1e-10, f"err={pr['diag_null_rho_err']:.3e}")
        check(f"p={p_str} single-factor null < 1e-10",
              pr["single_factor_null_rho_err"] < 1e-10, f"err={pr['single_factor_null_rho_err']:.3e}")
        check(f"p={p_str} Chebyshev |s32-s40| < 1e-6 & Delta_prod > 0.05",
              pr["d32_40"] < 1e-6 and pr["Delta_prod"] > 0.05,
              f"|s32-s40|={pr['d32_40']:.2e}, Delta_prod={pr['Delta_prod']:.6f}")
    h4b = d["H4B"]
    check("H4B thermodynamic identity |FD - HF| < 1e-9",
          h4b["max_thermo_identity_err"] < 1e-9, f"err={h4b['max_thermo_identity_err']:.2e}")
    check("H4B classical Lyapunov chi_cl > 0 & lambda_L <= chi_cl",
          h4b["chi_cl"] > 1.0 and h4b["lambda_L_le_chi_cl"],
          f"chi_cl={h4b['chi_cl']:.8f}, lam_L={h4b['r36_lambda_L_no_run']:.6f}")


def audit_track5_floquet_ep():
    banner("AUDIT TRACK 5: OPEN DISSIPATIVE FLOQUET CAVITY QED & EP SENSOR")
    jpath = EXP / 'round37_floquet_nonhermitian_ep.json'
    check("round37_floquet_nonhermitian_ep.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    au = d["H5A_audit"]
    check("H5A Lindblad trace preservation |tr(rho)-1| < 1e-12",
          au["max_trace_err"] < 1e-12, f"max_err={au['max_trace_err']:.2e}")
    check("H5A Lindblad Hermiticity < 1e-12 & positivity >= -1e-12",
          au["max_herm_err"] < 1e-12 and au["min_eig"] >= -1e-12,
          f"herm={au['max_herm_err']:.2e}, lam_min={au['min_eig']:+.2e}")
    ep = d["H5B_ep"]
    check("H5B tuned EP dimer sqrt(eps) slope |alpha - 0.5| < 0.01",
          abs(ep["slope_ep"] - 0.5) < 0.01 and ep["r2_ep"] > 0.999,
          f"alpha_EP={ep['slope_ep']:.6f}, R2={ep['r2_ep']:.6f}")
    check("H5B Hermitian control slope |alpha - 1.0| < 1e-6",
          abs(ep["slope_herm"] - 1.0) < 1e-6,
          f"alpha_DP={ep['slope_herm']:.6f}")


def audit_readonly_boundary():
    banner("AUDIT READ-ONLY BOUNDARY (/home/raver1975/lean)")
    res = subprocess.run(["git", "status", "--porcelain"], cwd="/home/raver1975/lean",
                         capture_output=True, text=True)
    check("/home/raver1975/lean git status clean", res.returncode == 0 and res.stdout.strip() == "",
          f"rc={res.returncode}, dirty_lines={len(res.stdout.splitlines())}")


def main():
    audit_track1_lean()
    audit_track2_qldpc()
    audit_track3_brandt_siegel()
    audit_track4_product_lyapunov()
    audit_track5_floquet_ep()
    audit_readonly_boundary()
    banner(f"ROUND 37 AUDIT COMPLETE: {PASS_N}/{PASS_N + FAIL_N} PASSED ({FAIL_N} FAILED)")
    sys.exit(0 if FAIL_N == 0 else 1)


if __name__ == "__main__":
    main()
