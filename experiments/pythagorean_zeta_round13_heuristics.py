import numpy as np, math, mpmath as mp
mp.mp.dps=25

k_main = float(mp.gamma(mp.mpf(1)/4)**2 / (4*mp.sqrt(2*mp.pi)))
kp_main = float(abs(mp.zeta(mp.mpf(1)/3))*(1+mp.power(2,-mp.mpf(1)/3)))

def deltas_upto(Xmax):
    xmax=int(math.ceil(Xmax**(1/3)))+2
    arr=[]
    for x in range(2,xmax+1):
        ys=np.arange(1,x,dtype=np.int64)
        vals=x*ys*(x*x-ys*ys)
        m=vals<=Xmax
        if np.any(m): arr.append(vals[m].astype(np.float64))
    return np.sort(np.concatenate(arr)) if arr else np.array([])

Xmax=3*10**10
d=deltas_upto(Xmax)
print("# dyadic RMS of F(u)=L(u)-k u^(1/2)+k' u^(1/3), divided by u^(1/8)")
for e in range(3,11):
    us=np.logspace(e,e+1,60) if e<10 else np.logspace(9,math.log10(Xmax),60)
    us=us[us<=Xmax]
    Fs=[]
    for u in us:
        L=np.searchsorted(d,u,side='right')
        Fs.append(L-k_main*math.sqrt(u)+kp_main*u**(1/3))
    Fs=np.array(Fs)
    print("window 1e%d--%.1e: rms(F/u^1/8)=%.3f max=%.3f mean_sign_pos=%.2f"%(
        e,us[-1],np.sqrt(np.mean((Fs/us**0.125)**2)),np.max(np.abs(Fs/us**0.125)),np.mean(Fs>0)))

print("\n# angular Fourier coefficients a_k(s) of |sin(theta)|^-s, s=1/8")
s=mp.mpf(1)/8
C=mp.power(2,s)*mp.gamma(1-s)*mp.sin(mp.pi*s/2)/mp.pi
for k in [0,1,2,5,10,50,200]:
    ak=C*mp.gamma(k+s/2)/mp.gamma(k+1-s/2)
    asym=C*mp.power(k,s-1) if k>0 else float('nan')
    print(k, mp.nstr(ak,10), "ratio_to_C*k^(s-1)", mp.nstr(ak/asym,8) if k>0 else "-")
