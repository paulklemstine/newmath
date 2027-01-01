import mpmath as mp, time
mp.mp.dps=35
t=mp.mpf('0.1')
sqrtpi=mp.sqrt(mp.pi)
def h(r): return mp.exp(-t*r*r)
def g(u): return mp.exp(-u*u/(4*t))/(2*mp.sqrt(mp.pi*t))
# phi log derivative
def phi_logder(s):
    s=mp.mpc(s)
    return (mp.digamma(s-mp.mpf('0.5')) - mp.digamma(s)
            + 2*mp.zeta(s*2-1, derivative=1)/mp.zeta(2*s-1)
            - 2*mp.zeta(2*s, derivative=1)/mp.zeta(2*s))
# test zeta derivative syntax
print('test phi_logder at 0.5+1i', phi_logder(mp.mpc(0.5,1)))
# values
phi_half=mp.mpf('-1')
# Use mp.quad over finite ranges
t0=time.time()
I_id = (mp.mpf(1)/12)*2*mp.quad(lambda r: h(r)*r*mp.tanh(mp.pi*r), [0, 12])
print('I_id',mp.nstr(I_id,20),'t',round(time.time()-t0,1)); t0=time.time()
I_par = -(mp.mpf(1)/(2*mp.pi))*2*mp.quad(lambda r: h(r)*mp.re(mp.digamma(1+1j*r)), [0,12])
print('I_par',mp.nstr(I_par,20),'t',round(time.time()-t0,1)); t0=time.time()
I_scat = -(mp.mpf(1)/(4*mp.pi))*2*mp.quad(lambda r: h(r)*mp.re(phi_logder(mp.mpc(0.5,r))), [0,12])
print('I_scat',mp.nstr(I_scat,20),'t',round(time.time()-t0,1)); t0=time.time()
C=h(0)/4*(1-phi_half)
g0term=-g(0)*mp.log(2)
# elliptic compact h
E2=(mp.mpf(1)/4)*2*mp.quad(lambda r: h(r)/mp.cosh(mp.pi*r), [0,12])
E3=(2/(3*mp.sqrt(3)))*2*mp.quad(lambda r: h(r)*mp.cosh(mp.pi*r/3)/mp.cosh(mp.pi*r), [0,12])
# elliptic Assing g
E2g=(mp.mpf(1)/2)*mp.quad(lambda r: g(r)*mp.cosh(r/2)/(mp.cosh(r)+1), [0,8])
E3g=(mp.mpf(1)/3)*mp.quad(lambda r: 2*g(r)*mp.cosh(r/2)/(mp.cosh(r)+mp.mpf('0.5')), [0,8])
print('C',mp.nstr(C,15),'g0term',mp.nstr(g0term,20))
print('E2,E3',mp.nstr(E2,18),mp.nstr(E3,18),'time',round(time.time()-t0,1)); t0=time.time()
print('E2g,E3g',mp.nstr(E2g,18),mp.nstr(E3g,18),'diff',mp.nstr(abs(E2-E2g),6),mp.nstr(abs(E3-E3g),6))
# hyperbolic t=3,4
ell3=2*mp.acosh(mp.mpf(3)/2)
ell4=2*mp.acosh(mp.mpf(2))
hyp=0
for ell in [ell3,ell4]:
    for k in range(1,4):
        hyp += (mp.mpf(1)/2)*ell*g(k*ell)/mp.sinh(k*ell/2)
print('ell3',mp.nstr(ell3,15),'ell4',mp.nstr(ell4,15),'hyp',mp.nstr(hyp,20))
# spectral
r1=mp.mpf('9.53369526237245')
r2=mp.mpf('13.77844026768')
spec_discrete = h(mp.mpc(0,0.5)) + h(r1)+h(r2)
print('h(i/2)',mp.nstr(h(mp.mpc(0,0.5)),20),'h(r1)',mp.nstr(h(r1),12),'h(r2)',mp.nstr(h(r2),12))
LHS = spec_discrete + I_scat
RHS = I_id + I_par + C + g0term + E2 + E3 + hyp
print('LHS spec',mp.nstr(LHS,20))
print('RHS geom',mp.nstr(RHS,20))
print('diff LHS-RHS',mp.nstr(LHS-RHS,10))
# spec without r2 and h0 etc?
print('t=0.1 done time',round(time.time()-t0,1))
