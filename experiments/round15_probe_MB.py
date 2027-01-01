import sys, time
sys.path.insert(0,'/home/raver1975/newmath/experiments')
import mpmath as mp, numpy as np
# load defs from round14 script up to section 4 without executing main computations
src=open('/home/raver1975/newmath/experiments/pythagorean_zeta_round14_noncancellation.py').read()
head=src.split('# 4. Validations')[0]
# strip top-level hdr/zeros prints? just exec; it only defines functions and constants, prints some
mp.mp.dps=35
exec(head)
print('--- B2 ---')
for s in [mp.mpf(1)/4, mp.mpc(1)/4 + 1j*mp.mpf('4.76684763'), mp.mpc(1)/4 + 1j*mp.mpf('6.8895')]:
    t=time.time(); A,I=eval_A_B2(s, c=mp.mpf('0.125'), T=24, panel=0.5, nper=14)
    print('s',mp.nstr(s,12),'A',mp.nstr(A,18),'|A|',mp.nstr(abs(A),10),'t',round(time.time()-t,1))
print('--- G2 ---')
for s in [complex(1/6,0), complex(1/6,3.1778984), complex(1/6,4.593)]:
    t=time.time(); A,I=eval_A_G2(s, c=1.0/6.0, T=24, panel=0.5, nper=16)
    print('s',s,'A',A,'|A|',abs(A),'t',round(time.time()-t,1))
