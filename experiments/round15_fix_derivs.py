import mpmath as mp, time
mp.mp.dps=80
exec(open('round15_probe.py').read().split("if __name__")[0])
# ensure dps after exec
mp.mp.dps=80
print('Z(1+h) values and fit derivative')
hs=[mp.mpf('2e-4'),mp.mpf('1e-4'),mp.mpf('5e-5'),mp.mpf('2.5e-5'),mp.mpf('1.25e-5')]
vals={}
for N in [60,65]:
    vals[N]=[]
    print('N',N)
    for h in hs:
        z=ZS(1+h,N)
        vals[N].append(z)
        print(' h',mp.nstr(h,5),'Z',mp.nstr(z,28),'Z/h',mp.nstr(z/h,28))
    # linear system fit a1+a2 h+a3 h^2+a4 h^3+a5 h^4 to Z/h (5 pts)
    A=mp.matrix(len(hs),5); b=mp.matrix(len(hs),1)
    for i,h in enumerate(hs):
        for j in range(5): A[i,j]=h**j
        b[i]=vals[N][i]/h
    coef=(A.T*A)**-1*A.T*b
    print(' fit a1=Zprime1',mp.nstr(coef[0],30),'a2',mp.nstr(coef[1],20))
print('\nResidue at 1/2 N-dependence')
for eps in ['1e-2','5e-3','2e-3','1e-3','5e-4']:
    e=mp.mpf(eps); out=[]
    for N in [50,55,60,65]:
        v=e*ZS(mp.mpf('0.5')+e,N)
        out.append(f"N{N}:{mp.nstr(v,16)}")
    print('eps',eps,' '.join(out))
# high-degree fit using N=60 at eps sequence
for N in [55,60,65]:
    eps_list=[mp.mpf(x) for x in ['1e-2','5e-3','2.5e-3','1.25e-3','6.25e-4']]
    rows=[(e,e*ZS(mp.mpf('0.5')+e,N)) for e in eps_list]
    A=mp.matrix(len(rows),5); b=mp.matrix(len(rows),1)
    for i,(e,v) in enumerate(rows):
        for j in range(5): A[i,j]=e**j
        b[i]=v
    coef=(A.T*A)**-1*A.T*b
    print('res fit N',N,'R=',mp.nstr(coef[0],25),'a1=',mp.nstr(coef[1],15))
