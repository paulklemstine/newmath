import numpy as np, mpmath as mp, math, time, json, os
mp.mp.dps=30

# ---------- constants ----------
k_main = float(mp.gamma(mp.mpf(1)/4)**2 / (4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))
print("k =",k_main," k' =",kp_main)

# ---------- enumerate pairs (x,y), x>y>=1, Delta=x*y*(x^2-y^2) <= X ----------
def deltas_upto(Xmax):
    xmax = int(math.ceil(Xmax**(1/3)))+2
    arr=[]
    for x in range(2,xmax+1):
        if x*(x*x-1)>Xmax and x>3:
            # still possible large y near x? Delta near y=1 is x(x^2-1); if >X, for y close x Delta~2k x^3 can be small.
            pass
        ys=np.arange(1,x,dtype=np.int64)
        vals=x*ys*(x*x-ys*ys)
        m=vals<=Xmax
        if np.any(m):
            arr.append(vals[m].astype(np.int64))
    if not arr: return np.array([],dtype=np.int64)
    return np.concatenate(arr)

# test counts
for X in [10**4,10**6,10**8]:
    d=deltas_upto(X).astype(float)
    print("X",X,"pairs",len(d),"L/sqrtX",len(d)/math.sqrt(X),"main",k_main - kp_main*X**(-1/6))

# ---------- truncated Stieltjes representation ----------
def A_trunc(s, X, deltas=None):
    s=complex(s)
    if deltas is None:
        d=deltas_upto(X)
    else:
        d=deltas[deltas<=X]
    if len(d):
        lv=np.log(d.astype(float))
        partial=np.sum(np.exp(-s*lv))
    else: partial=0.0
    # main tail
    tail = (k_main/2)*X**(0.5-s)/(s-0.5) - (kp_main/3)*X**(1/3-s)/(s-1/3)
    return partial+tail

# validate at s=2 and s=.8+5i with direct partial sum (different X)
for s in [2+0j, 0.8+5j, 0.6+7j]:
    vals=[]
    for X in [10**5,10**6,10**7,10**8]:
        vals.append(A_trunc(s,X))
    print("s",s,"A_trunc X=1e5,6,7:",vals)

# ---------- F(s,z) hypergeometric formula and |F| L1 check ----------
def F_hyp(s,z):
    return mp.power(2,-z)*mp.beta(z,2*s-z)*mp.hyper([s,z],[2*s],mp.mpf('0.5'))

print("\n# F(s,c+iy) growth check: sigma=0.25,c=0.15")
for t in [20,100]:
    s=mp.mpc('0.25',t); c=mp.mpf('0.15')
    row=[]
    for y in [-20,-5,-1,0,1,5,20,50,100,200]:
        try:
            v=F_hyp(s,mp.mpc(c,y))
            row.append((y,float(mp.log10(abs(v)))))
        except Exception as e:
            row.append((y,str(e)))
    print("t",t,row)

# numeric integral of |F(s,c+iy)| over y by grid (moderate t)
print("\n# integral |F(s,c+iy)| dy at sigma=0.25,c=0.2")
for t in [5,10,20,40]:
    s=mp.mpc('0.25',t); c=mp.mpf('0.2')
    # grid y from -40 to 2t+40; use coarse mpmath
    ys=[-40+0.5*j for j in range(int((2*t+80)/0.5)+1)]
    tot=mp.mpf(0)
    for y in ys:
        try: tot += abs(F_hyp(s,mp.mpc(c,y)))*0.5
        except: pass
    print("t",t,"int|F|dy",float(tot)," /sqrt(t)",float(tot/mp.sqrt(t)))

# ---------- empirical F(u)=L(u)-k sqrt u + k' u^(1/3) ----------
print("\n# residual F(u) statistics from exact lattice count")
Xmax=3*10**10
t0=time.time()
dall=np.sort(deltas_upto(Xmax).astype(np.float64))
print("generated",len(dall),"deltas up to",Xmax,"time",time.time()-t0)
us=np.logspace(3,10,141)
Fvals=[]
for u in us:
    L=np.searchsorted(dall,u,side='right')
    Fu=L - k_main*math.sqrt(u) + kp_main*u**(1/3)
    Fvals.append(Fu)
Fvals=np.array(Fvals)
# scale by u^(1/8) and check local RMS of F / u^p
for p in [0.125,0.15,0.157534,0.2]:
    print("p",p,"max |F|/u^p",float(np.max(np.abs(Fvals)/us**p)),"rms over last half",float(np.sqrt(np.mean((Fvals[len(Fvals)//2:]/us[len(us)//2:]**p)**2))))
# fit log rms of F in dyadic windows
print("u, L, F, F/u^(1/8):")
for u,Fu in zip(us[::10],Fvals[::10]):
    print(f"{u:.3e} {Fvals[list(us).index(u)]:.3e} {Fu:.6e} {Fu/u**0.125:.6e}")

# ---------- vertical growth of A(s) via truncated representation ----------
print("\n# vertical growth: sigma=3/16=0.1875 (delta=1/16), X truncation")
sigma=0.1875
dall_trunc=dall  # up to 3e10
for X in [10**8,10**9,10**10,3*10**10]:
    row=[]
    for t in [10,30,100,300,1000,3000]:
        v=A_trunc(complex(sigma,t),X,dall_trunc)
        row.append((t,abs(v)))
    print("X",X," (t,|A|):",[(t,round(a,5)) for t,a in row])
# growth exponent fit log|A| vs log t for t>=30 at X=1e10
X=3*10**10
ts=np.array([10,20,40,80,160,320,640,1280,2560])
As=[]
for t in ts:
    As.append(abs(A_trunc(complex(sigma,t),X,dall_trunc)))
As=np.array(As)
mask=ts>=20
slope=np.polyfit(np.log(ts[mask]),np.log(As[mask]),1)[0]
print("sigma",sigma,"fitted log|A|/log t slope (t>=20):",slope)
print("Zhai exponent at sigma",8*(0.5-sigma)/3)

# ---------- Hecke/angular partial sum cancellation ----------
print("\n# angular Hecke partial sum S_k(R,w)=sum_{0<|z|<=R} e^{8ik phi}/|z|^{2w}")
for w in [0.75,1.2]:
  for k in [1,2]:
    vals=[]
    for R in [50,100,200,400]:
        xs=np.arange(-R,R+1); X,Y=np.meshgrid(xs,xs)
        mask=(X*X+Y*Y<=R*R)&(X*X+Y*Y>0)
        x=X[mask].astype(float); y=Y[mask].astype(float)
        r2=x*x+y*y; phi=np.arctan2(y,x)
        S=np.sum(np.exp(1j*8*k*phi)/r2**w)
        absum=np.sum(1/r2**w)
        vals.append((R,abs(S),absum))
    print("w",w,"k",k,vals)
