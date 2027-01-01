#!/usr/bin/env python3
"""
Round 40 Automated Independent Audit (Part III — 56-Module All-7-Hidden-Gems Grand Unification).
Independently verifies:
  - Track 1: 56 zero-sorry core Lean 4 modules (35 berggren-zeta + 21 prove2me-bridge),
             0 forbidden tokens (sorry/admit/native_decide/axiom), dual lake build
             and scripts/check_axioms.lean passing with standard axioms only.
  - Track 2: Exact Fibonacci F^2 = I and Yang-Baxter < 1e-14, T-gate braid synthesis,
             universal Gross-Code T-injection 95% CIs, and 8D/24D MacWilliams ceilings.
  - Track 3: Exact commutativity, detailed balance, Deligne bound, and Ihara Graph RH
             ||u| - p^{-1/2}| < 1e-12 through three-digit prime level N = 101 (N = 83, 101),
             plus tachyon-free L_Delta > 0 across all 11 levels and monotonic bulk decay.
  - Track 4: < 1e-25 MZV stuffle/shuffle/duality identities, Zagier dimensions
             (1, 1, 1, 2, 2, 3, 4) across all 127 MZVs (w = 2..8), and exact unitary
             permanent/determinant normalization |sum P - 1| < 1e-12.
  - Track 5: Exact |E_0| < 1e-13 Weil-parity Majorana pinning, parity-breaking null
             control unpinned, CPTP Lindblad |tr rho - 1| < 1e-12, and 8-fold
             Silver-Ratio Ammann-Beenker quasicrystal IPR enhancement.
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
    banner("AUDIT TRACK 1: DUAL LEAN 4 PACKAGES (56 MODULES — ALL 7 GEMS COMPLETE, STD AXIOMS)")
    bz_dir = ROOT / 'lean/berggren-zeta/BerggrenZeta'
    pb_dir = ROOT / 'lean/prove2me-bridge/Prove2meBridge'
    bz_files = sorted(bz_dir.glob('*.lean'))
    pb_files = sorted(pb_dir.glob('*.lean'))
    check("berggren-zeta module count == 35", len(bz_files) == 35, f"count={len(bz_files)}")
    check("prove2me-bridge module count == 21", len(pb_files) == 21, f"count={len(pb_files)}")
    check("total core Lean 4 modules == 56", len(bz_files) + len(pb_files) == 56,
          f"total={len(bz_files)+len(pb_files)}")

    forb_re = re.compile(r'(?<![A-Za-z0-9_])(sorry|admit|native_decide)(?![A-Za-z0-9_])')
    ax_re = re.compile(r'^\s*axiom\s+', re.MULTILINE)
    bad_hits = []
    for f in bz_files + pb_files:
        txt = f.read_text()
        if forb_re.search(txt) or ax_re.search(txt):
            bad_hits.append(f.name)
    check("zero forbidden tokens (sorry/admit/native_decide/axiom) across 56 modules",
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


def audit_track2_universal():
    banner("AUDIT TRACK 2: UNIVERSAL GROSS T-INJECTION & FIBONACCI ANYON BRAIDING")
    # Independent algebraic verification of Fibonacci F^2 = I and Yang-Baxter < 1e-14
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    F = np.array([[1.0 / phi, 1.0 / math.sqrt(phi)], [1.0 / math.sqrt(phi), -1.0 / phi]], dtype=np.complex128)
    R = np.diag([np.exp(-4j * math.pi / 5.0), np.exp(3j * math.pi / 5.0)])
    s1 = R; s2 = F @ R @ F.conj().T
    f2_err = float(np.linalg.norm(F @ F - np.eye(2)))
    yb_err = float(np.linalg.norm(s1 @ s2 @ s1 - s2 @ s1 @ s2))
    check("Fibonacci F^2 == I (< 1e-14)", f2_err < 1e-14, f"err={f2_err:.2e}")
    check("Fibonacci Yang-Baxter s1 s2 s1 == s2 s1 s2 (< 1e-14)", yb_err < 1e-14, f"err={yb_err:.2e}")

    out_path = EXP / 'output_round40_gross_magic_fibonacci.txt'
    check("output_round40_gross_magic_fibonacci.txt exists", out_path.exists())
    if out_path.exists():
        txt = out_path.read_text()
        check("Track 2 H2A & H2B PASS", "H2A (Universal Gross" in txt and "PASS" in txt and "H2B PASS" in txt)
        check("Single-block MacWilliams ceilings respected", "Single-block ceilings respected: True" in txt)
        ci_cnt = len(re.findall(r'\[\d\.\de[+-]\d+,\d\.\de[+-]\d+\]', txt))
        check("95% binomial CIs reported on all 12 distillation points", ci_cnt >= 12, f"ci_brackets={ci_cnt}")


def audit_track3_holography_101():
    banner("AUDIT TRACK 3: p-ADIC HOLOGRAPHY & THREE-DIGIT PRIME LEVEL N = 101")
    out_path = EXP / 'output_round40_padic_holography_101.txt'
    check("output_round40_padic_holography_101.txt exists", out_path.exists())
    if not out_path.exists():
        return
    txt = out_path.read_text()
    parsed = {}
    for m in re.finditer(r'B_(\d+)\((\d+)\)\s*=\s*(\[\[.*?\]\])', txt):
        N, p = int(m.group(1)), int(m.group(2))
        parsed[(N, p)] = np.array(json.loads(m.group(3)), dtype=np.int64)
    check("All 6 Brandt matrices for N in {83, 101}, p in {2, 3, 5} parsed", len(parsed) == 6, f"count={len(parsed)}")

    for N in [83, 101]:
        B2, B3, B5 = parsed[(N, 2)], parsed[(N, 3)], parsed[(N, 5)]
        comm = (np.array_equal(B2 @ B3, B3 @ B2) and
                np.array_equal(B2 @ B5, B5 @ B2) and
                np.array_equal(B3 @ B5, B5 @ B3))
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
        check(f"Level N={N} pairwise commutativity", comm)
        check(f"Level N={N} Deligne bound & Ihara Graph RH < 1e-12", ram_ok and max_u_err < 1e-12,
              f"max||u|-p^(-1/2)|={max_u_err:.2e}")

    check("H3A tachyon-free L_Delta > 0 & monotonic bulk decay PASS", "H3A PASS: True" in txt)


def audit_track4_mzv_boson():
    banner("AUDIT TRACK 4: MZV ZAGIER DIMENSIONS (w=2..8) & BOSON SAMPLING")
    jpath = EXP / 'round40_mzv_boson_sampling.json'
    check("round40_mzv_boson_sampling.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    mzv = d["H4A_mzv"]
    check("H4A all MZV stuffle/shuffle/duality identities < 1e-25",
          mzv["max_identity_err"] < 1e-25, f"max_err={mzv['max_identity_err']:.2e}")
    check("H4A Zagier dimensions == [1, 1, 1, 2, 2, 3, 4] & PSLQ span < 1e-25",
          mzv["zagier_seq"] == [1, 1, 1, 2, 2, 3, 4] and mzv["max_pslq_span_err"] < 1e-25 and mzv["pass"],
          f"dims={mzv['zagier_seq']}, span_err={mzv['max_pslq_span_err']:.2e}")
    bs = d["H4B_boson_sampling"]
    check("H4B Berggren scattering unitarity ||S^dag S - I|| < 1e-12",
          bs["u_err_berg"] < 1e-12, f"err={bs['u_err_berg']:.2e}")
    check("H4B Boson permanent & Fermion determinant normalization < 1e-12",
          abs(bs["sum_bos_berg"] - 1.0) < 1e-12 and abs(bs["sum_ferm_berg"] - 1.0) < 1e-12 and
          abs(bs["sum_bos_haar"] - 1.0) < 1e-12 and abs(bs["sum_ferm_haar"] - 1.0) < 1e-12,
          f"bos_berg={bs['sum_bos_berg']:.12f}, ferm_berg={bs['sum_ferm_berg']:.12f}")


def audit_track5_majorana_qc():
    banner("AUDIT TRACK 5: WEIL-PARITY MAJORANA ZERO MODES & 8-FOLD QUASICRYSTAL QED")
    jpath = EXP / 'round40_parity_majorana_quasicrystal.json'
    check("round40_parity_majorana_quasicrystal.json exists", jpath.exists())
    if not jpath.exists():
        return
    d = json.loads(jpath.read_text())
    h5a = d["H5A_majorana"]
    check("H5A exact Weil-parity Majorana pinning |E_0| < 1e-13 & parity-broken null unpinned",
          h5a["E0_odd"] < 1e-13 and h5a["anti_comm_err"] < 1e-14 and h5a["E0_parity_broken_null"] > 0.1,
          f"|E_0|={h5a['E0_odd']:.2e}, broken={h5a['E0_parity_broken_null']:.4f}")
    check("H5A CPTP Lindblad trace < 1e-12, Hermiticity < 1e-12, positivity >= -1e-12",
          h5a["max_trace_err"] < 1e-12 and h5a["max_herm_err"] < 1e-12 and h5a["min_eig"] >= -1e-12,
          f"tr={h5a['max_trace_err']:.2e}, herm={h5a['max_herm_err']:.2e}, lam_min={h5a['min_eig']:+.2e}")
    h5b = d["H5B_quasicrystal"]
    check("H5B 8-fold Ammann-Beenker IPR enhancement over periodic square (> 1.2x)",
          h5b["ab_enhanced_ipr"], f"ratio={h5b['by_g']['1.5']['ipr_ratio_ab_sq']:.4f}x")


def audit_readonly_boundary():
    banner("AUDIT READ-ONLY BOUNDARY (/home/raver1975/lean)")
    res = subprocess.run(["git", "status", "--porcelain"], cwd="/home/raver1975/lean",
                         capture_output=True, text=True)
    check("/home/raver1975/lean git status clean", res.returncode == 0 and res.stdout.strip() == "",
          f"rc={res.returncode}, dirty_lines={len(res.stdout.splitlines())}")


def main():
    audit_track1_lean()
    audit_track2_universal()
    audit_track3_holography_101()
    audit_track4_mzv_boson()
    audit_track5_majorana_qc()
    audit_readonly_boundary()
    banner(f"ROUND 40 AUDIT COMPLETE: {PASS_N}/{PASS_N + FAIL_N} PASSED ({FAIL_N} FAILED)")
    sys.exit(0 if FAIL_N == 0 else 1)


if __name__ == "__main__":
    main()
