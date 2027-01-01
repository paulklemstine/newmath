#!/usr/bin/env python3
"""Round 20 read-only Catalog inventory scan (never writes under ~/lean)."""
import os, re, glob, hashlib, collections

ROOT = "/home/raver1975/lean/Catalog"
DIRS = ("Applications Novelty Physics Geometry Combinatorics Probability Cryptography "
        "Tropical EML Logic Shared Speculative MachineLearning").split()
KEY = re.compile(r"selberg|ruelle|transfer|spectral.?zeta|determinant|maass|mayer|chaos|"
                 r"quantum.?graph|braid|chern|simons|lattice|theta|e8|covering|mzv|"
                 r"multiple.?zeta|period|motiv|moduli|class.?group|elliptic|jacobian|"
                 r"prng|hash|berggren|pythagor|pell|continued|modular|hecke|flag|cohomolog|zeta",
                 re.I)

def files(d):
    return [p for p in glob.glob(os.path.join(ROOT, d, "**", "*.lean"), recursive=True)
            if "/.lake/" not in p]

rows, allfiles = [], []
for d in DIRS:
    fs = files(d); allfiles += fs
    lines = decls = sorry = ax = nd = 0
    for p in fs:
        t = open(p, errors="ignore").read()
        lines += t.count("\n") + 1
        decls += len(re.findall(r"^(?:theorem|lemma|def|structure|abbrev|instance)\b", t, re.M))
        sorry += len(re.findall(r"\bsorry\b", t))
        ax += len(re.findall(r"^\s*axiom\b", t, re.M))
        nd += len(re.findall(r"\bnative_decide\b", t))
    rows.append((d, len(fs), lines, decls, sorry, ax, nd))

byhash = collections.defaultdict(list)
for p in allfiles:
    byhash[hashlib.md5(open(p, "rb").read()).hexdigest()].append(p)
dups = [v for v in byhash.values() if len(v) > 1]
bad = []
for p in allfiles:
    t = open(p, errors="ignore").read()
    s = len(re.findall(r"\bsorry\b", t)); a = len(re.findall(r"^\s*axiom\b", t, re.M))
    if s or a:
        bad.append((p, s, a))
keyfiles = [os.path.relpath(p, ROOT) for p in allfiles if KEY.search(os.path.basename(p))]

print("ROUND20 CATALOG SCAN (read-only)")
print("dir files lines decls sorry axiom native_decide")
for r in rows:
    print(*r)
print("TOTAL", *[sum(r[i] for r in rows) for i in range(1, 7)])
print(f"\nexact-duplicate groups: {len(dups)}; files in groups: {sum(len(v) for v in dups)}")
print(f"files containing sorry/axiom token: {len(bad)}")
print(f"filename keyword matches: {len(keyfiles)}")
print("\nTop duplicate groups:")
for v in sorted(dups, key=lambda x: -len(x))[:8]:
    print(len(v), os.path.relpath(v[0], ROOT), "...")
print("\nFiles with sorry/axiom (first 25):")
for p, s, a in sorted(bad, key=lambda x: (-x[1] - x[2], x[0]))[:25]:
    print(s, a, os.path.relpath(p, ROOT))
print("\nHigh-signal filename matches (selected):")
for p in sorted(keyfiles):
    print(p)
