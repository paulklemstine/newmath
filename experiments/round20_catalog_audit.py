import os,re,glob,json
ROOT='/home/raver1975/lean/Catalog'
BUILD=os.path.join(ROOT,'.lake/build/lib/lean')
patterns=[
 'NumberTheory/Zeta.lean','NumberTheory/SpectralZeta.lean','NumberTheory/OrientedZeta.lean',
 'NumberTheory/HilbertClassField*.lean','Algebra/HilbertClassField*.lean',
 'Algebra/WittenZetaLeadingResidue.lean',
 'Algebra/ReciprocalZeroHarmonics/*.lean',
 'Algebra/SublevelZeroEqDivisors/*.lean',
 'Algebra/PGLQuotient/HeightZeta*.lean',
 'Algebra/PGLQuotient/VertexVolume*.lean',
 'Novelty/FunctionalEquationPrimitivity*.lean',
 'Algebra/Berggren*.lean','Algebra/Berggren*/*.lean',
 'Computation/Berggren*.lean',
 'Applications/NahmSums/*.lean',
 'Novelty/HilbertClassFieldReciprocity.lean',
 'Algebra/IdealClassGroupBridge.lean',
 'NumberTheory/CyclicClassGroupDescent.lean','NumberTheory/ClassFieldTransfer.lean',
 'NumberTheory/ElementaryAbelianClassField.lean','NumberTheory/KleinFourClassField.lean',
 'Algebra/MixedClassGroupCount.lean','Algebra/ClassGroup*.lean',
 'Algebra/PGLQuotient/*.lean',
 'Combinatorics/Jacobian.lean','Bridges/MetrizedJacobian.lean',
 'Novelty/IharaZeta*.lean','NumberTheory/ZetaQuantumGroup.lean',
 'Speculative/NumberTheory/ZetaQuantumGroup.lean','Novelty/ZetaModularity.lean',
 'Novelty/QuadraticHecke.lean','Novelty/DiophantineLatticeShiftedTheta.lean',
 'Novelty/ImaginaryQuadraticPrimeZeta*.lean','Novelty/SiegelWeilE8Theta*.lean',
 'Novelty/EisensteinRepresentation.lean','Novelty/GaussianRigidCM.lean',
 'MachineLearning/LFunctions/*.lean','Applications/Langlands/*.lean',
 'NumberTheory/LFunctions/*.lean','Novelty/LFunctions/*.lean',
]
files=[]
for p in patterns:
    files += glob.glob(os.path.join(ROOT,p))
files=sorted(set(f for f in files if os.path.isfile(f)))
rows=[]
for f in files:
    rel=os.path.relpath(f,ROOT)
    src=open(f,encoding='utf-8').read()
    lines=src.count('\n')+1
    imports=re.findall(r'^(?:public\s+)?import\s+([^\s]+)',src,re.M)
    decls=[]
    for m in re.finditer(r'^(?:@\[[^\]]*\]\s*)?(?:public\s+|private\s+|protected\s+|noncomputable\s+|partial\s+|unsafe\s+|scoped\s+|local\s+)*(theorem|lemma|def|abbrev|structure|class|instance|inductive|opaque|axiom)\s+([A-Za-z0-9_\u2070-\u209f\'.]+)',src,re.M):
        decls.append((m.group(1),m.group(2)))
    flags={}
    for w in ['sorry','admit','axiom','native_decide','unsafe','implemented_by','extern','opaque','decide']:
        # crude counts
        flags[w]=len(re.findall(r'\b'+w+r'\b',src))
    olean=os.path.join(BUILD,rel[:-5]+'.olean')
    rows.append(dict(file=rel,lines=lines,imports=imports,decls=decls,flags=flags,built=os.path.exists(olean),mtime=os.path.getmtime(olean) if os.path.exists(olean) else 0))
json.dump(rows,open('/home/raver1975/newmath/experiments/round20_audit.json','w'),indent=1)
for r in rows:
    fl=r['flags']
    bad=' '.join(f'{k}={v}' for k,v in fl.items() if v and not (k=='decide' and False))
    stale=[i for i in r['imports'] if i.startswith('Catalog.')]
    print(f"{'B' if r['built'] else '-'} {r['lines']:4d} {r['file']:<65} decls={len(r['decls']):3d} {bad}"+(" STALE:"+",".join(stale) if stale else ""))
