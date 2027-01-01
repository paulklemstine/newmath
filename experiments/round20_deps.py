import re,os
root='/home/raver1975/lean/Catalog'
def modfile(m):
    p=m.split('.')
    if p[0]=='Catalog': p=p[1:]
    return os.path.join(root,'/'.join(p)+'.lean')
def deps(seed):
    seen=set(); todo=[seed]
    while todo:
        m=todo.pop()
        if m in seen: continue
        seen.add(m)
        f=modfile(m)
        if not os.path.isfile(f): continue
        for line in open(f,encoding='utf-8'):
            mm=re.match(r'^(?:public\s+)?import\s+([^\s]+)',line)
            if mm:
                d=mm.group(1)
                if d.startswith('Mathlib') or d in ('Lean',): continue
                todo.append(d)
    return sorted(seen)
for s in ['Algebra.PGLQuotient.HeightZetaGeneral','Computation.BerggrenZetaTauberian','Novelty.FunctionalEquationPrimitivityDeep','Algebra.ReciprocalZeroHarmonics.Rationality','Algebra.ReciprocalZeroHarmonics.GraphOperations','Pythagorean.NumberTheory.HilbertClassField']:
    print(s, len(deps(s)))
    print('  '+'\n  '.join(deps(s)))
