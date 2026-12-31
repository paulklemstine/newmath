import re,os,glob
root='/home/raver1975/lean/Catalog'
def modfile(m):
    # module name Catalog.X or X
    p=m.split('.')
    if p[0]=='Catalog': p=p[1:]
    return os.path.join(root,'/'.join(p)+'.lean')
def closure(seed):
    seen=set(); todo=[seed]; missing=set()
    while todo:
        m=todo.pop()
        if m in seen: continue
        seen.add(m)
        f=modfile(m)
        if not os.path.isfile(f):
            missing.add(m); continue
        for line in open(f,encoding='utf-8'):
            mm=re.match(r'^(?:public\s+)?import\s+([^\s]+)',line)
            if mm:
                dep=mm.group(1)
                if dep.startswith('Mathlib') or dep in ('Lean',): continue
                todo.append(dep)
    return seen,missing
for seed in ['NumberTheory.Zeta','NumberTheory.SpectralZeta','NumberTheory.OrientedZeta','Algebra.HilbertClassFieldDescent','Algebra.HilbertClassFieldLanglands','Algebra.HilbertClassFieldIntermediate','Algebra.ReciprocalZeroHarmonics.Convergence','Algebra.PGLQuotient.HeightZetaGeneral','Algebra.PGLQuotient.HeightZetaRankTwo','Algebra.PGLQuotient.CuspTail','Computation.BerggrenZetaTauberian','Computation.BerggrenZetaAbscissa','Computation.BerggrenZetaSeeds','Novelty.FunctionalEquationPrimitivityDeep']:
    seen,missing=closure(seed)
    print(seed,'local_deps=',len(seen),'missing=',sorted(missing)[:10])
