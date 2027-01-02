#!/usr/bin/env bash
# Dual-package Lean 4 build, forbidden-token scan, and kernel axiom-replay audit
# Modeled on rubberduckmaths/octonary-cubic/scripts/replay.sh
set -euo pipefail

ROOT="/home/raver1975/newmath"
echo "========================================================================"
echo "NEWMATH LEAN 4 DUAL-PACKAGE KERNEL & AXIOM REPLAY AUDIT"
echo "========================================================================"

BZ_COUNT=$(find "$ROOT/lean/berggren-zeta/BerggrenZeta" -maxdepth 1 -name '*.lean' | wc -l)
PB_COUNT=$(find "$ROOT/lean/prove2me-bridge/Prove2meBridge" -maxdepth 1 -name '*.lean' | wc -l)
TOTAL=$((BZ_COUNT + PB_COUNT))
echo "Core modules: berggren-zeta=$BZ_COUNT, prove2me-bridge=$PB_COUNT, total=$TOTAL"

echo "--- 1. Forbidden-token scan (sorry / admit / native_decide / axiom) ---"
python3 - <<'PY'
import glob, os, re, sys
root = "/home/raver1975/newmath"
files = sorted(glob.glob(f"{root}/lean/berggren-zeta/BerggrenZeta/*.lean") +
               glob.glob(f"{root}/lean/prove2me-bridge/Prove2meBridge/*.lean"))
pat = re.compile(r"\b(sorry|admit|native_decide|axiom)\b")
hits = []
for fp in files:
    in_blk = False
    with open(fp) as f:
        for i, line in enumerate(f, 1):
            if "/-" in line: in_blk = True
            if "-/" in line: in_blk = False; continue
            if in_blk: continue
            code = line.split("--", 1)[0]
            if pat.search(code):
                hits.append(f"{os.path.basename(fp)}:{i}")
if hits:
    print("FAIL: forbidden tokens:", hits)
    sys.exit(1)
print(f"PASS: 0 forbidden tokens across {len(files)} core modules.")
PY

echo "--- 2. Build & axiom-check lean/berggren-zeta ---"
(cd "$ROOT/lean/berggren-zeta" && lake build && lake env lean scripts/check_axioms.lean > /tmp/bz_axioms.txt)
python3 - <<'PY'
import re, sys
allowed = {"propext", "Classical.choice", "Quot.sound"}
found = set()
with open("/tmp/bz_axioms.txt") as f:
    for line in f:
        if "depends on axioms:" in line:
            m = re.search(r"\[([^\]]+)\]", line)
            if m:
                found.update(a.strip() for a in m.group(1).split(","))
bad = found - allowed
if bad or not found:
    print("FAIL berggren-zeta axioms:", found)
    sys.exit(1)
print("PASS berggren-zeta axioms:", sorted(found))
PY

echo "--- 3. Build & axiom-check lean/prove2me-bridge ---"
(cd "$ROOT/lean/prove2me-bridge" && lake build && lake env lean scripts/check_axioms.lean > /tmp/pb_axioms.txt)
python3 - <<'PY'
import re, sys
allowed = {"propext", "Classical.choice", "Quot.sound"}
found = set()
with open("/tmp/pb_axioms.txt") as f:
    for line in f:
        if "depends on axioms:" in line:
            m = re.search(r"\[([^\]]+)\]", line)
            if m:
                found.update(a.strip() for a in m.group(1).split(","))
bad = found - allowed
if bad or not found:
    print("FAIL prove2me-bridge axioms:", found)
    sys.exit(1)
print("PASS prove2me-bridge axioms:", sorted(found))
PY

echo "========================================================================"
echo "REPLAY AUDIT PASSED: $TOTAL ZERO-SORRY CORE MODULES (STANDARD AXIOMS ONLY)"
echo "========================================================================"
