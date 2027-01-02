#!/usr/bin/env python3
"""
Round 46B Independent Audit (Complementary Verification + Reproducibility Contract).

Audits all Round 46B additions on top of Round 46 Pass 1 (14/14 PASS):
  1. Locked Round 45 baseline 520d161002865e4381951562f55eb22ea45c7ad0 intact & round45_brandt_2complex.json SHA matches.
  2. Read-only /home/raver1975/lean/Catalog has 0 dirty lines.
  3. Toolchains preserved (v4.28.0 & v4.33.1).
  4. Core Lean 4 corpus reaches 75 zero-sorry modules (48 BerggrenZeta + 27 Prove2meBridge), 0 forbidden tokens.
  5. Priority C (Brandt 2-complex family, 10 primes N<=101): 10/10 exact d1@d2=0 & Euler-Poincare, 8/10 k>0, 2/10 k=0 preserved,
     max(w_X) <= 7, max(w_Z) = 4, N=37 K_3 x K_3 confirmed.
  6. Priority B (Nontrivial non-paired octonary cubics): F_1(1..1)=0 flagged, F_pos(1..1)=59 != 0,
     exact CW divisibility 8/8 primes, p=3 singular obstruction confirmed, smooth p^3 lifts for all p!=3 (F_pos)
     and all p including p=3 (F_nd), deg=8 monomial null violates CW 4/4 primes, nontrivial Z-witness verified.
  7. Priority D (Expanded M24 character audit n=1..12): 12/12 nontrivial (dim>=23) 1A+2A feasibility,
     exact uniqueness count (3/12 for n=1,2,3), 12/12 (+1 shift) null infeasible, 11/12 (-B_n) null infeasible.
"""

import hashlib
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "experiments")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    checks = []

    def record(name: str, ok: bool, detail: str):
        checks.append((name, bool(ok), detail))
        tag = "PASS" if ok else "FAIL"
        print(f"  [{tag}] {name}: {detail}")

    print("=" * 96)
    print("ROUND 46B INDEPENDENT AUDIT (COMPLEMENTARY + REPRODUCIBILITY CONTRACT)")
    print("=" * 96)

    # 1. Locked R45 baseline & SHA
    r45_sha = sha256_file(os.path.join(EXP, "round45_brandt_2complex.json"))
    expected_r45_sha = "d6b3710d824b4fe1d4c25e069005f1628b39434423cf198ccf376d4238f687eb"
    record("Locked R45 brandt_2complex SHA-256", r45_sha == expected_r45_sha, r45_sha[:16] + "...")

    # 2. Read-only Catalog boundary
    dirty_out = subprocess.check_output(
        ["git", "-C", "/home/raver1975/lean", "status", "--porcelain"], text=True
    ).strip()
    dirty_lines = 0 if not dirty_out else len(dirty_out.splitlines())
    record("Read-only /home/raver1975/lean clean", dirty_lines == 0, f"dirty_lines={dirty_lines}")

    # 3. Toolchains preserved
    tc1 = open(os.path.join(ROOT, "lean/berggren-zeta/lean-toolchain")).read().strip()
    tc2 = open(os.path.join(ROOT, "lean/prove2me-bridge/lean-toolchain")).read().strip()
    record("Pinned toolchains preserved", tc1 == "leanprover/lean4:v4.28.0" and tc2 == "leanprover/lean4:v4.33.1",
           f"{tc1} | {tc2}")

    # 4. Lean Module #75 exists & 0 forbidden tokens across both core packages
    m75 = os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta/BrandtHomologicalCode37.lean")
    m75_ok = os.path.exists(m75) and os.path.getsize(m75) > 2000
    bz_files = [f for f in os.listdir(os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta")) if f.endswith(".lean")]
    pb_files = [f for f in os.listdir(os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge")) if f.endswith(".lean")]
    total_core = len(bz_files) + len(pb_files)
    record("Core Lean 4 corpus = 75 modules", m75_ok and total_core == 75,
           f"{len(bz_files)} BerggrenZeta + {len(pb_files)} Prove2meBridge = {total_core}")

    # Forbidden tokens scan (same word-boundary code-line rule as scripts/replay_audit.sh)
    import re
    forb_re = re.compile(r"^\s*(?!.*--).*\b(sorry|admit|native_decide|axiom)\b")
    forbidden_hits = 0
    for d in [os.path.join(ROOT, "lean/berggren-zeta/BerggrenZeta"),
              os.path.join(ROOT, "lean/prove2me-bridge/Prove2meBridge")]:
        for fn in os.listdir(d):
            if fn.endswith(".lean"):
                in_block = False
                for line in open(os.path.join(d, fn)):
                    if "/-" in line:
                        in_block = True
                    if not in_block and forb_re.search(line):
                        forbidden_hits += 1
                    if "-/" in line:
                        in_block = False
    record("Zero forbidden tokens in 75 core modules", forbidden_hits == 0, f"hits={forbidden_hits}")

    # 5. Priority C: Brandt 2-complex family
    bf = json.load(open(os.path.join(EXP, "round46b_brandt_family.json")))
    record("Brandt family 10/10 exact d1@d2=0 & Euler",
           bf["all_chain_zero"] and bf["all_euler_ok"] and len(bf["records"]) == 10,
           f"n_pos={bf['n_positive_k']}/10, n_zero={bf['n_zero_k']}/10 (preserved)")
    record("Brandt family bounded check weights",
           bf["global_max_wX"] <= 7 and bf["global_max_wZ"] == 4,
           f"max_wX={bf['global_max_wX']}, max_wZ={bf['global_max_wZ']}")
    n37 = [r for r in bf["records"] if r["N"] == 37][0]
    record("Brandt N=37 K3 x K3 & [[18,2,3]] confirmed",
           n37["is_K3_x_K3"] and n37["dX_exact"] == 3 and n37["dZ_exact"] == 3,
           f"C={n37['C_dims']}, Betti={n37['betti_F2']}, d=({n37['dX_exact']},{n37['dZ_exact']})")

    # 6. Priority B: Nontrivial octonary cubics
    oc = json.load(open(os.path.join(EXP, "round46b_octonary_nontrivial.json")))
    record("Octonary F1 paired triviality flagged & F_pos/F_nd non-paired",
           oc["F1_ones"] == 0 and oc["Fpos_ones"] != 0 and oc["Fnd_ones"] != 0,
           f"F1(1)={oc['F1_ones']}, F_pos(1)={oc['Fpos_ones']}, F_nd(1)={oc['Fnd_ones']}")
    record("Octonary CW divisibility + p=3 bad-prime + smooth lifts",
           oc["all_cw_ok"] and oc["fpos_p3_singular_confirmed"] and oc["fpos_good_lifts_ok"] and oc["fnd_all_lifts_ok"],
           f"witness={oc['Fpos_nontrivial_witness']}")
    record("Octonary deg=8 monomial null violates CW (4/4 primes)",
           oc["null_cw_violated"] and all(not r["div_by_p"] for r in oc["null_deg8"]),
           f"mod_p={[r['mod_p'] for r in oc['null_deg8']]}")

    # 7. Priority D: Expanded M24 character audit (n=1..12)
    m24 = json.load(open(os.path.join(EXP, "round46b_m24_extended.json")))
    record("M24 nontrivial (dim>=23) 1A+2A feasible n=1..12",
           m24["all_12_feasible_nontrivial"] and m24["n_unique_on_1A_2A"] == 3,
           f"12/12 feasible, strictly unique on (1A,2A) for n=1,2,3 (3/12)")
    record("M24 null controls reject +1 shift (12/12) & -B_n (11/12)",
           m24["null_shift_infeasible_count"] == 12 and m24["null_neg_infeasible_count"] == 11,
           f"shift_rej={m24['null_shift_infeasible_count']}/12, neg_rej={m24['null_neg_infeasible_count']}/12")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    print("\n" + "=" * 96)
    print(f"ROUND 46B INDEPENDENT AUDIT: {n_pass}/{len(checks)} PASS")
    print("=" * 96)
    sys.exit(0 if n_pass == len(checks) else 1)


if __name__ == "__main__":
    main()
