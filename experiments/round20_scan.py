#!/usr/bin/env python3
"""Round 20 external AI-lab repository scan (read-only).
Writes JSON inventory for selected formal-math modules and repo-level stats.
No files under /tmp/opencode are modified.
"""
import json, os, re, subprocess
from pathlib import Path

ROOT = Path('/tmp/opencode')
OUT = Path('/home/raver1975/newmath/experiments/round20_scan.json')

REPOS = {
    'openai-math-full': ROOT/'openai-math-full',
    'openai-math': ROOT/'openai-math',
    'formal-papers': ROOT/'formal-papers',
    'gln': ROOT/'gln',
    'formal-math': ROOT/'formal-math',
    'crypto-notes': ROOT/'crypto-notes',
}

MODULES = {
    'formal-papers': [
        'PaperLib/NumberTheory/SelbergClass/Basic.lean',
        'PaperLib/NumberTheory/SelbergClass/ExplicitFormula.lean',
        'PaperLib/NumberTheory/SelbergZeta/Defs.lean',
        'PaperLib/NumberTheory/SelbergZeta/CompactSurfacePillar.lean',
        'PaperLib/NumberTheory/ModularForms/EisensteinLFunction.lean',
        'PaperLib/NumberTheory/ModularForms/BinaryThetaLevel.lean',
        'PaperLib/NumberTheory/ModularForms/JacobiTheta/LatticeTheta.lean',
        'PaperLib/NumberTheory/MultipleZeta/MultipleEisenstein/DoubleShuffle.lean',
        'PaperLib/NumberTheory/MultipleZeta/LevelTwoBlock.lean',
        'PaperLib/NumberTheory/MultipleZeta/FiniteLevelTwo.lean',
        'PaperLib/NumberTheory/MultipleZeta/MotivicDescent.lean',
        'PaperLib/NumberTheory/FunctionField/ZetaSeries.lean',
        'PaperLib/NumberTheory/FunctionField/HayesLFunction.lean',
        'PaperLib/NumberTheory/FunctionField/HayesWeilRH.lean',
        'PaperLib/NumberTheory/FunctionField/QuadraticClassNumber.lean',
        'PaperLib/NumberTheory/ClassFieldHecke/FunctionFieldL.lean',
        'PaperLib/NumberTheory/ClassFieldHecke/HeckeAnalytic/ExplicitFormula.lean',
        'PaperLib/NumberTheory/HeckeAnalytic/SecB_1/AnalyticLConvexity.lean',
        'PaperLib/NumberTheory/HeckeAnalytic/SecB_6_1P2/RayClassB61.lean',
        'PaperLib/NumberTheory/RiemannHypothesis/ConditionalBounds.lean',
        'PaperLib/NumberTheory/ZetaMoments/SmoothedPerron.lean',
        'PaperLib/NumberTheory/ZetaZeroCorrelation/RiemannVonMangoldt.lean',
        'PaperLib/NumberTheory/EpsteinZeta/SquareLatticeZeta.lean',
        'PaperLib/NumberTheory/LFunctions/DirichletExplicitFull.lean',
        'PaperLib/NumberTheory/LSeries/RiemannHypothesis.lean',
        'PaperLib/NumberTheory/LSeries/GeneralizedRiemannHypothesis.lean',
    ],
    'gln': [
        'ForMathlib/NumberTheory/ClassFieldTheory/Existence/ExistenceTheorem.lean',
        'ForMathlib/NumberTheory/ClassFieldTheory/Reciprocity/ArtinReciprocity.lean',
        'ForMathlib/NumberTheory/ClassFieldTheory/Chebotarev.lean',
        'ForMathlib/NumberTheory/Perron/Kernel.lean',
        'ForMathlib/NumberTheory/Perron/Riesz.lean',
        'ForMathlib/NumberTheory/Perron/Abstract.lean',
        'ForMathlib/NumberTheory/Perron/Explicit.lean',
        'ForMathlib/NumberTheory/Perron/Unsmooth.lean',
        'ForMathlib/NumberTheory/ZeroFreeRegion/ZeroFree.lean',
        'ForMathlib/LFunction/Dedekind/Completed.lean',
        'ForMathlib/LFunction/Dedekind/Zeros.lean',
        'ForMathlib/LFunction/Hecke/Theorems.lean',
        'ForMathlib/LFunction/Hecke/Theta.lean',
        'ForMathlib/Modular/Forms/Hecke.lean',
        'ForMathlib/NumberTheory/RayClassFields/Theorems.lean',
        'ForMathlib/NumberTheory/HeckeL/Theorems.lean',
    ],
    'formal-math': [
        'zeta23/Zeta23/ExplicitFormula.lean',
        'zeta23/Zeta23/ExplicitFormula/Bridge.lean',
        'zeta23/Zeta23/Defs.lean',
        'zeta23/Zeta23/Hypotheses.lean',
        'zeta23/Zeta23/Final.lean',
        'zeta23/Zeta23/Main.lean',
        'lattices/PaperDefs/Common/Lattices.lean',
    ],
    'crypto-notes': [
        'notes/000182-polynomial-factoring-under-grh/README.md',
    ],
}

DECL_RE = re.compile(r'^(?:theorem|lemma|def|structure|class|abbrev|megatheorem|noncomputable def)\s+([^\s({:]+)')

def scan_lean(path: Path):
    text = path.read_text(errors='replace')
    lines = text.splitlines()
    decls = []
    for i, line in enumerate(lines, 1):
        m = DECL_RE.match(line)
        if m:
            decls.append((i, m.group(1)))
    return {
        'lines': len(lines),
        'sorry': len(re.findall(r'\bsorry\b', text)),
        'axiom': len(re.findall(r'^\s*(?:private\s+)?axiom\b', text, re.M)),
        'megatheorem': len(re.findall(r'^\s*(?:@\[[^\]]*\]\s*)?megatheorem\b', text, re.M)),
        'native_decide': text.count('native_decide'),
        'unsafe': len(re.findall(r'\bunsafe\b', text)),
        'decl_count': len(decls),
        'decls_head': decls[:8],
        'decls_tail': decls[-4:] if len(decls) > 8 else [],
    }

out = {'repos': {}, 'modules': {}}
for name, root in REPOS.items():
    lean_files = []
    lean_lines = 0
    all_files = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if d not in ('.git', '.lake')]
        for fn in fns:
            all_files += 1
            if fn.endswith('.lean'):
                p = Path(dp)/fn
                lean_files.append(p)
                try:
                    with p.open('rb') as f:
                        lean_lines += sum(1 for _ in f)
                except OSError:
                    pass
    out['repos'][name] = {'lean_files': len(lean_files), 'lean_lines': lean_lines, 'all_files': all_files}

for repo, files in MODULES.items():
    out['modules'][repo] = {}
    for rel in files:
        p = REPOS[repo]/rel
        if p.exists() and p.suffix == '.lean':
            out['modules'][repo][rel] = scan_lean(p)
        elif p.exists():
            out['modules'][repo][rel] = {'lines': len(p.read_text(errors='replace').splitlines()), 'note': 'markdown'}
        else:
            out['modules'][repo][rel] = {'missing': True}

OUT.write_text(json.dumps(out, indent=2))
print(f'wrote {OUT}')
for r, s in out['repos'].items():
    print(r, s)
print('modules scanned:', sum(len(v) for v in out['modules'].values()))
