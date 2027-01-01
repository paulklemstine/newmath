#!/usr/bin/env python3
"""Live verifier & scorecard for the intermission Crown Jewels compendium.
Scans all 40 core Lean 4 modules (26 BerggrenZeta + 14 Prove2meBridge) and
reports exact line counts, declaration counts, and zero-sorry status."""
import re
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
PROJECTS = [
    ('berggren-zeta', ROOT / 'lean/berggren-zeta/BerggrenZeta'),
    ('prove2me-bridge', ROOT / 'lean/prove2me-bridge/Prove2meBridge'),
]

DECL_RE = re.compile(r'^\s*(?:private\s+|protected\s+)?(?:theorem|lemma|def|abbrev|structure|inductive)\s+', re.M)
THM_RE = re.compile(r'^\s*(?:private\s+|protected\s+)?(?:theorem|lemma)\s+', re.M)
FORBIDDEN_RE = re.compile(r'(?<![A-Za-z0-9_])(sorry|admit|native_decide)(?![A-Za-z0-9_])')

total_files = 0
total_lines = 0
total_decls = 0
total_thms = 0
total_bad = 0

print('=' * 86)
print('NEWMATH INTERMISSION — LIVE 40-MODULE LEAN 4 SCORECARD')
print('=' * 86)

for name, folder in PROJECTS:
    files = sorted(folder.glob('*.lean'))
    p_lines = p_decls = p_thms = p_bad = 0
    print(f'\n[{name}] ({len(files)} modules)')
    print(f'  {"Module":<52s} {"Lines":>6s} {"Decls":>6s} {"Thms":>6s} {"Clean":>6s}')
    print(f'  {"-"*52} {"-"*6} {"-"*6} {"-"*6} {"-"*6}')
    for f in files:
        txt = f.read_text()
        n_lines = len(txt.splitlines())
        n_decls = len(DECL_RE.findall(txt))
        n_thms = len(THM_RE.findall(txt))
        bad = FORBIDDEN_RE.findall(txt)
        p_lines += n_lines
        p_decls += n_decls
        p_thms += n_thms
        p_bad += len(bad)
        print(f'  {f.name:<52s} {n_lines:6d} {n_decls:6d} {n_thms:6d} {"YES" if not bad else "NO":>6s}')
    print(f'  {"SUBTOTAL":<52s} {p_lines:6d} {p_decls:6d} {p_thms:6d} {"PASS" if p_bad == 0 else "FAIL":>6s}')
    total_files += len(files)
    total_lines += p_lines
    total_decls += p_decls
    total_thms += p_thms
    total_bad += p_bad

print('\n' + '=' * 86)
print(f'TOTAL CORE LEAN 4: {total_files} modules | {total_lines:,} lines | '
      f'{total_decls:,} declarations ({total_thms:,} theorems/lemmas) | forbidden tokens: {total_bad}')
print('=' * 86)
