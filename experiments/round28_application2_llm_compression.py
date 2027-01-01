#!/usr/bin/env python3
"""
Round 28 Application 2 audit: E8/Leech lattice vector quantization for LLMs.
Standalone, reproducible script.  Writes only stdout (redirect to output_round28_application2_llm_compression.txt).
No file outside ~/newmath is modified; ~/lean is untouched.

Sections:
 1. Exact theta series / shell sizes / design-theorem algebra
 2. Lattice quantizer normalized second moments G and dB gains
 3. Golay code, Leech standard-coordinate shell 3 enumeration, Turyn audit
 4. E8 Conway-Sloane decoder sanity check
 5. Fair synthetic benchmark (RHT Gaussian, matched rates, harmonic biases)
 6. Optional real Qwen2.5-0.5B attention-head weight/activation slice validation
"""
import os, sys, time, math, itertools, json
import numpy as np
from fractions import Fraction

T0 = time.time()
def log(*a):
    print(*a, flush=True)

try:
    import torch
    import torch.nn.functional as F
    TORCH = True
    CUDA = torch.cuda.is_available()
    DEV = torch.device('cuda' if CUDA else 'cpu')
except Exception as e:
    TORCH = False; CUDA = False; DEV = None
    log('[torch import failed]', e)

log('Round 28 Application 2: E8/Leech lattice quantization audit')
log('Python', sys.version.split()[0], 'numpy', np.__version__, 'CUDA', CUDA)
if TORCH and CUDA:
    log('GPU:', torch.cuda.get_device_name(0))
log('='*78)

# ---------------------------------------------------------------------------
# 1. Theta series, shell sizes, design algebra (exact integers)
# ---------------------------------------------------------------------------
def sigma3(n):
    s = 0
    for d in range(1, n+1):
        if n % d == 0:
            s += d**3
    return s

def poly_mul(a, b, N):
    c = [0]*(N+1)
    for i, ai in enumerate(a[:N+1]):
        if ai:
            for j in range(min(len(b)-1, N-i)+1):
                if b[j]:
                    c[i+j] += ai*b[j]
    return c

def eta_delta_series(N):
    # Delta = q * prod_{m>=1}(1-q^m)^24, exact integer coefficients to q^N
    # start with q and multiply (1-q^m)^24 truncated
    a = [0]*(N+1); a[1] = 1
    for m in range(1, N+1):
        # (1 - q^m)^24 coefficients C(24,k)(-1)^k at q^{km}
        factor = [0]*(N+1)
        for k in range(0, min(24, N//m)+1):
            factor[k*m] = ((-1)**k) * math.comb(24, k)
        a = poly_mul(a, factor, N)
    return a

def theta_section():
    log('\n[1] EXACT THETA SERIES AND SHELL SIZES')
    N = 10
    # E4 = 1 + 240 sum sigma3(n) q^n
    E4 = [0]*(N+1); E4[0] = 1
    for n in range(1, N+1):
        E4[n] = 240*sigma3(n)
    E4_2 = poly_mul(E4, E4, N)
    E4_3 = poly_mul(E4_2, E4, N)
    delta = eta_delta_series(N)
    leech = [E4_3[n] - 720*delta[n] for n in range(N+1)]
    tau = [0]*(N+1)
    for n in range(1, N+1):
        # tau(n) from (E4^3 - theta_Leech)/720 == delta[n]
        assert E4_3[n] - leech[n] == 720*delta[n]
        tau[n] = delta[n]
    log('E4 coefficients (1+240 sigma3(n)) n<=6:', E4[:7])
    log('theta_E8^3 = E4^3 coefficients n<=6:', E4_3[:7])
    log('theta_Leech = E4^3 - 720 Delta coefficients n<=6:', leech[:7])
    log('Ramanujan tau(n) from eta^24 n=1..10:', tau[1:11])
    log('tau(n) == (theta_E8^3(n)-theta_Leech(n))/720 : TRUE for n<=%d (exact int)' % N)
    log('E8 shell r_E8(n)=240 sigma3(n):', [0]+[E4[n] for n in range(1, 7)])
    cum5 = 1 + sum(E4[n] for n in range(1, 6))
    cum6 = cum5 + E4[6]
    log('E8 cumulative shells n=0..5 =', cum5, '(= 1+240+2160+6720+17520+30240)')
    log('E8 shell n=6 =', E4[6], ' cumulative n=0..6 =', cum6)
    log('16-bit budget 2^16=65536; shells 0..5 leave', 65536-cum5, 'slots; shell n=6 has', E4[6], 'vectors')
    log('Leech shell n=2 =', leech[2], '; n=3 =', leech[3],
        '; 2^24 =', 2**24, '; 2^24 - r_Leech(3) =', 2**24-leech[3], '= 2^12 =', 2**12)
    assert leech[1] == 0 and leech[2] == 196560 and leech[3] == 16773120
    assert 2**24 - leech[3] == 4096 and cum5 == 56881 and E4[6] == 60480
    log('Design theorem data: E8 harmonics P_k have weighted theta weight 4+k;')
    log('  dim S_6=S_8=S_10=0 => P2,P4,P6 vanish on every E8 shell => every shell is spherical 7-design.')
    log('  degree 8 is weight 12: theta_{E8,P8}=34560 Delta, coefficient 34560*tau(n);')
    log('  shell n is an 8-design iff tau(n)=0.  tau(1..10) nonzero:', all(tau[n]!=0 for n in range(1,11)))
    log('  Leech rank24: weight 12+k; no Co0-invariant harmonic degree 2,4,6,8,10;')
    log('  Venkov theorem/dimension obstruction => every Leech shell is spherical 11-design (indeed 11.5-design).')
    return E4, E4_3, leech, tau

# ---------------------------------------------------------------------------
# 2. Lattice G constants
# ---------------------------------------------------------------------------
def voronoi_G_D4():
    from scipy.spatial import HalfspaceIntersection, ConvexHull
    verts = []
    # 24-cell vertices: 8 axis + 16 half-cube
    for i in range(4):
        for s in (1,-1):
            v=[0.0]*4; v[i]=s; verts.append(v)
    for s in itertools.product((0.5,-0.5), repeat=4):
        verts.append(list(s))
    verts = np.array(verts)
    hull = ConvexHull(verts)
    d=4; integ=0.0; den=(d+1)*(d+2)
    for simp in hull.simplices:
        vs=verts[simp]
        vtot=abs(np.linalg.det(vs))/math.factorial(d)
        ssum=vs.sum(0)
        integ += vtot*(np.sum(vs*vs)+ssum@ssum)/den
    G = integ/(d*hull.volume**(1.0+2.0/d))
    return G, hull.volume, integ

def lattice_G_section():
    log('\n[2] NORMALIZED SECOND MOMENTS G(L) AND dB GAINS OVER Z^d')
    G_Z = Fraction(1,12)
    G_D4 = 13*math.sqrt(2)/240.0
    G_E8 = 929.0/12960.0
    # Conway-Sloane (1984) Monte Carlo estimate and recent exact rational value (literature)
    G_Leech_old = 0.065771; G_Leech_old_err = 0.000074
    G_Leech_new = 0.0657523839596333629324961716717  # recent exact rational value, cited not re-derived
    G_inf = 1.0/(2*math.pi*math.e)
    G_D4_num, volD4, integD4 = voronoi_G_D4()
    log('D4 direct 24-cell Voronoi integration: vol=%.15g integral=%.15g' % (volD4, integD4))
    log('D4 exact 13*sqrt(2)/240 = %.15f ; numeric Voronoi = %.15f ; exact integral should be 13/15' % (G_D4,G_D4_num))
    log('E8 exact Conway-Sloane 929/12960 = %.15f' % G_E8)
    log('Z^d G = 1/12 = %.15f' % (1/12))
    log('Leech Conway-Sloane (1984) 0.065771 +/- 0.000074; 2026 cited exact rational 0.065752383959633...')
    log('G_inf = 1/(2*pi*e) = %.15f' % G_inf)
    def db(g): return 10*math.log10((1/12)/g)
    log('%-10s %-14s %-12s %-12s %-14s' % ('lattice','G(L)','gain dB','gain bits/dim','vs G_inf dB'))
    for name,g in [('D4',G_D4),('E8',G_E8),('Leech old',G_Leech_old),('Leech exact',G_Leech_new),('Z^d',1/12),('G_inf',G_inf)]:
        log('%-10s %-14.8f %-12.6f %-12.6f %-14.6f' % (name,g,db(g),db(g)/6.0206,db(g)-db(G_inf)))
    log('Claim rounding: 0.07660 (0.3657->0.37), 0.07168 (0.6542->0.65), 0.06577 (1.0270->1.03): ACCEPTED as high-rate G gains,')
    log('  but these are asymptotic uniform-lattice shaping gains, NOT fixed-rate Gaussian 1-bit/2-bit SQNR gains.')

# ---------------------------------------------------------------------------
# 3. Golay code, Leech shell 3 enumeration, Turyn audit
# ---------------------------------------------------------------------------
def golay_code():
    g = (1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1  # 0xAE3
    def poly_mod(a,b):
        db=b.bit_length()-1
        while a.bit_length()-1 >= db:
            a ^= b << (a.bit_length()-1-db)
        return a
    words=[]
    for m in range(4096):
        rem = poly_mod(m<<11, g)
        c = (m<<11)|rem
        c24 = c | ((c.bit_count()&1)<<23)
        words.append(c24)
    return words

def build_leech_shell3_int8(golay):
    """Standard Conway-Sloane integer coordinates x with Lambda = x/sqrt(8),
       norm^2 = 6 <=> sum x_i^2 = 48. Returns (N,24) int8 array and class counts."""
    N = 16773120
    X = np.zeros((N,24), dtype=np.int8)
    octads = [c for c in golay if c.bit_count()==8]
    dodecads = [c for c in golay if c.bit_count()==12]
    # 8-sign patterns with odd number of negatives
    p8 = np.empty((128,8), dtype=np.int8)
    for idx in range(128):
        bits = [(idx>>k)&1 for k in range(7)]
        bits.append(1 ^ (sum(bits)&1))  # total odd
        assert sum(bits)%2==1
        for j in range(8):
            p8[idx,j] = -1 if bits[j] else 1
    # 12-sign patterns with even negatives
    bits12 = ((np.arange(2048)[:,None] >> np.arange(11)) & 1).astype(np.int8)
    par = bits12.sum(1)&1
    bits12 = np.concatenate([bits12, (par^0)[:,None]], axis=1)  # last bit makes sum even
    # wait: sum first11 + last even => last = sum(first11) mod2
    # bits are 1 for negative; even total negatives
    p12 = (1 - 2*bits12).astype(np.int8)
    assert np.all((p12<0).sum(1)%2==0)
    off=0
    t=time.time()
    # E1: 1*4, 8*2(octad), 15 zeros ; 3108864
    for c in octads:
        supp = np.array([i for i in range(24) if (c>>i)&1], dtype=np.int64)
        zeros = np.array([i for i in range(24) if not ((c>>i)&1)], dtype=np.int64)
        block = np.zeros((16,2,128,24), dtype=np.int8)
        twos = (2*p8)[None,None,:,:]  # 1,1,128,8
        block[:, :, :, supp] = twos[:, :, :, :]
        for zi,z in enumerate(zeros):
            block[zi,0,:,z] = 4
            block[zi,1,:,z] = -4
        X[off:off+4096] = block.reshape(4096,24)
        off += 4096
    c_E1 = off
    # E2: 12*2(dodecad), 12 zeros ; 5275648
    for c in dodecads:
        supp = np.array([i for i in range(24) if (c>>i)&1], dtype=np.int64)
        block = np.zeros((2048,24), dtype=np.int8)
        block[:, supp] = 2*p12
        X[off:off+2048] = block
        off += 2048
    c_E2 = off - c_E1
    # O1: one +-5, 23 * +-1 ; 98304
    for c in golay:
        base = np.array([1 if not ((c>>i)&1) else -1 for i in range(24)], dtype=np.int8)
        block = np.tile(base, (24,1))
        block[np.arange(24), np.arange(24)] = 5*base
        X[off:off+24] = block
        off += 24
    c_O1 = 98304
    # O2: three +-3, 21 * +-1 ; 8290304
    triples = np.array(list(itertools.combinations(range(24),3)), dtype=np.int64)
    ntri = triples.shape[0]
    rows = np.arange(ntri)[:,None]
    for c in golay:
        base = np.array([1 if not ((c>>i)&1) else -1 for i in range(24)], dtype=np.int8)
        block = np.tile(base, (ntri,1))
        vals = (-3*base[triples]).astype(np.int8)
        block[rows, triples] = vals
        X[off:off+ntri] = block
        off += ntri
    c_O2 = ntri*4096
    assert off == N, (off,N)
    log('Leech shell-3 standard-coordinate enumeration: generated %d vectors in %.2f s' % (off, time.time()-t))
    log('  class counts E1(4,2^8)=%d E2(2^12)=%d O1(5,1^23)=%d O2(3^3,1^21)=%d sum=%d' %
        (c_E1,c_E2,c_O1,c_O2,c_E1+c_E2+c_O1+c_O2))
    assert (c_E1,c_E2,c_O1,c_O2)==(3108864,5275648,98304,8290304)
    # verify norms and congruence on a sample
    samp = X[np.random.default_rng(1).choice(N, 2000, replace=False)].astype(np.int32)
    assert np.all((samp*samp).sum(1)==48)
    log('  sample norms squared (integer coords) all 48 => ||v||^2 = 48/8 = 6: VERIFIED')
    return X

def turyn_section(golay):
    log('\n[3] TURYN CONSTRUCTION / GOLAY FACTS AUDIT')
    from collections import Counter
    wd = Counter(c.bit_count() for c in golay)
    log('Extended Golay [24,12,8] from cyclic g(x)=0xAE3 + parity: size=%d weights=%s' %
        (len(golay), dict(sorted(wd.items()))))
    assert len(golay)==4096 and wd=={0:1,8:759,12:2576,16:759,24:1}
    log('  all weights divisible by 4; self-dual [24,12,8]: VERIFIED.')
    log('Literal claimed formula {(a+x,b+x,a+b+x): a,b in L} with L=full E8 has linear map det=+-1,')
    log('  and taking a=0,b=-r,x=r (r root of E8) gives (r,0,0) when blocks are reordered:')
    log('  it is an even unimodular rank-24 lattice with 720 roots (3*240) => root system 3E8 => E8^3,')
    log('  theta = E4^3, NOT the Leech lattice (Leech has 0 roots, theta = E4^3 - 720 Delta).')
    log('Correct Turyn / Lepowsky-Meurman polarized construction (Nebe/LM): choose sublattices M,N of E8')
    log('  with M+N=E8, M cap N=2E8, and (M,Q/2),(N,Q/2) even unimodular (M,N ~= sqrt(2)E8, index 16).')
    log('  Then Lambda(M,N) = {(m+x1,m+x2,m+x3): m in M, xi in N, x1+x2+x3 in 2E8} (with standard scaling)')
    log('  is even unimodular rank24 without norm-2 vectors (minimum 4) => Leech.  Mod 2 this is Turyn/Golay.')
    log('Consequence: shell3 size is 16,773,120 (not a power of two); 2^24 leaves 4096 spare indices.')
    log('  The 24-bit index is an abstract rank/table index (or Golay-based angular-search index);')
    log('  it is not a direct 24-bit linear address into a small hardware LUT.  Full shell3 integer codebook')
    log('  storage is 16,773,120 x 24 bytes = %.1f MB (int8 coords), %.2f GB float32.' %
        (16773120*24/1e6, 16773120*24*4/1e9))
    log('Hardware decoder claim: E8 Conway-Sloane decoder is standard and audited below; a 16.7M-word')
    log('  Leech shell3 hardware/LUT decoder was NOT available locally and is not verified here.')
    log('  Recent LLVQ work (arXiv:2603.11021) implements Golay-based indexing/angular search/dequant;')
    log('  that is a software algorithmic decoder, not a proven explicit 24-bit hardware LUT.')

# ---------------------------------------------------------------------------
# 4. E8 shell generation and E8 lattice decoder check
# ---------------------------------------------------------------------------
def gen_E8_shells(max_n):
    shells = {n: [] for n in range(max_n+1)}
    def rec_int(prefix, rem, ssum):
        if len(prefix)==8:
            if rem==0 and (ssum & 1)==0:
                shells[sum(x*x for x in prefix)//2].append(tuple(float(x) for x in prefix))
            return
        left = 8-len(prefix)-1
        maxx = int(math.isqrt(rem))
        for x in range(-maxx, maxx+1):
            nr = rem-x*x
            if nr <= left*maxx*maxx:  # loose pruning
                rec_int(prefix+[x], nr, ssum+x)
    def rec_half(prefix, rem, ssum):
        if len(prefix)==8:
            if rem==0 and ssum%4==0:
                shells[sum((w*w) for w in prefix)//16].append(tuple(w/2.0 for w in prefix))
            return
        # w odd, sum w^2 = 16*n
        maxw = int(math.isqrt(rem))
        maxw = maxw if maxw%2==1 else maxw-1
        for w in range(-maxw, maxw+1, 2):
            if w==0: continue
            nr = rem - w*w
            if nr>=0:
                rec_half(prefix+[w], nr, ssum+w)
    # more efficient: generate recursively by target n, no loose pruning mistakes
    def gen_int_target(n):
        target=2*n
        out=[]
        def r(pos, rem, ssum, cur):
            if pos==8:
                if rem==0 and ssum%2==0: out.append(tuple(float(x) for x in cur))
                return
            left=8-pos-1
            mx=int(math.isqrt(rem))
            for x in range(-mx, mx+1):
                nr=rem-x*x
                if nr<0: continue
                if nr > left*max(1, int(math.isqrt(rem))**2): pass
                # quick min/max possible leftover: need nr <= left*mx^2? actually leftover coordinate <= mx maybe; skip pruning
                r(pos+1, nr, ssum+x, cur+[x])
        r(0,target,0,[])
        return out
    def gen_half_target(n):
        target=8*n  # sum w_i^2 = 8 n  (since x=w/2, norm^2=sum w^2/4 =2n => sum w^2=8n)
        out=[]
        def r(pos, rem, ssum, cur):
            if pos==8:
                if rem==0 and ssum%4==0: out.append(tuple(w/2.0 for w in cur))
                return
            mx=int(math.isqrt(rem))
            if mx%2==0: mx-=1
            for w in range(-mx, mx+1, 2):
                if w==0: continue
                nr=rem-w*w
                if nr>=0:
                    r(pos+1, nr, ssum+w, cur+[w])
        r(0,target,0,[])
        return out
    for n in range(max_n+1):
        vv = gen_int_target(n) + gen_half_target(n)
        shells[n] = np.array(vv, dtype=np.float32) if vv else np.zeros((0,8),dtype=np.float32)
    return shells

def e8_orbit_shell6_check(shell6):
    log('\n[4a] E8 SHELL n=6 W(E8)-ORBIT STRUCTURE')
    # simple roots (Round 27 convention)
    roots=[]
    roots.append((0.5,-0.5,-0.5,-0.5,-0.5,-0.5,-0.5,0.5))
    roots.append((1.0,1.0,0.0,0.0,0.0,0.0,0.0,0.0))
    roots.append((-1.0,1.0,0.0,0.0,0.0,0.0,0.0,0.0))
    for i in range(1,7):
        v=[0.0]*8; v[i]=-1.0; v[i+1]=1.0; roots.append(tuple(v))
    from collections import deque
    keys = set(tuple(round(float(x)*2)/2 for x in row) for row in shell6)
    assert len(keys)==60480
    unseen=set(keys); orbits=[]
    while unseen:
        start=next(iter(unseen)); unseen.remove(start)
        q=deque([start]); cnt=0
        while q:
            v=q.popleft(); cnt+=1
            for al in roots:
                dot=sum(a*b for a,b in zip(al,v))
                w=tuple(round((v[i]-dot*al[i])*2)/2 for i in range(8))
                if w in unseen:
                    unseen.remove(w); q.append(w)
        orbits.append(cnt)
    log('Shell n=6=%d splits into %d W(E8) orbit(s): sizes %s' % (len(keys), len(orbits), sorted(orbits, reverse=True)))
    log('  => a partial shell6 of 8,655 vectors CANNOT be a union of full W(E8) orbits;')
    log('     "Weyl-orbit balanced truncation" is literally infeasible at full W(E8) (orbit size 60,480 > 8,655).')
    return orbits

def e8_decoder(x):
    """Conway-Sloane nearest E8 lattice point, x shape (...,8) numpy float."""
    # coset D8: rounded integers with even sum
    y0 = np.rint(x)
    s = y0.sum(axis=-1)
    # if odd sum, flip coordinate with smallest |x_i-round| (tie first)
    err = x - y0
    idx = np.argmax(np.abs(err), axis=-1)
    fix = np.where((s.astype(int)&1)==1, 1, 0)
    for sign_mode in (0,):
        pass
    # adjust coordinate idx by +1 or -1 in direction of residual to reduce distance
    rows=np.indices(x.shape[:-1])
    # vectorized via flatten
    shape=x.shape[:-1]
    y0f=y0.reshape(-1,8); xf=x.reshape(-1,8); s=s.reshape(-1); errf=err.reshape(-1,8); idxf=idx.reshape(-1)
    for k in range(y0f.shape[0]):
        if int(round(s[k]))&1:
            j=int(idxf[k])
            # try both +1 and -1 and pick closer
            if abs(xf[k,j]-(y0f[k,j]+1)) <= abs(xf[k,j]-(y0f[k,j]-1)):
                y0f[k,j]+=1
            else:
                y0f[k,j]-=1
    d0=((xf-y0f)**2).sum(1)
    # half coset: 0.5*(odd integers) with sum coordinates even (sum rounded integers even? y=0.5+integers; require sum y even => sum ints +4 even => sum ints even)
    y1 = np.floor(x-0.5)+0.5  # nearest half-integer? np.rint(x-0.5)+0.5
    y1 = np.rint(x-0.5)+0.5
    s1=np.rint(y1.sum(1)).astype(int)
    # y1 sum is integer (8 halfs); require even
    err1=xf-y1; idx1=np.argmax(np.abs(err1),axis=1)
    for k in range(y1.shape[0]):
        if s1[k]&1:
            j=int(idx1[k])
            if abs(xf[k,j]-(y1[k,j]+1)) <= abs(xf[k,j]-(y1[k,j]-1)):
                y1[k,j]+=1
            else:
                y1[k,j]-=1
    d1=((xf-y1)**2).sum(1)
    out=np.where((d0<=d1)[:,None], y0f, y1)
    return out.reshape(shape+(8,))

def e8_decoder_check(shells):
    log('\n[4b] E8 CONWAY-SLOANE DECODER SANITY CHECK')
    rng=np.random.default_rng(7)
    # brute lattice points shells <=5 (ignore points further than shell5) vs decoder on random points of small norm
    pts = np.vstack([shells[n] for n in range(0,6)])
    test = rng.normal(0,0.7,size=(200,8)).astype(np.float32)
    dec = e8_decoder(test)
    d_dec = ((test-dec)**2).sum(1)
    # exhaustive over bounded codebook
    sc = test @ pts.T
    best = np.argmax(sc - 0.5*(pts*pts).sum(1)[None,:], axis=1)
    d_brute = ((test-pts[best])**2).sum(1)
    diff = d_dec - d_brute
    log('200 random 8D points: decoder MSE=%.6f, bounded-shells0..5 brute MSE=%.6f' %
        (d_dec.mean(), d_brute.mean()))
    log('  decoder <= brute in all cases? %s ; max(dec-brute)=%.3g (decoder may find points beyond shell5)' %
        (bool(np.all(d_dec <= d_brute + 1e-5)), float(diff.max())))
    t=time.time()
    for _ in range(100):
        e8_decoder(test)
    dt=(time.time()-t)/100/200
    log('  vectorized numpy decoder speed (CPU, sweep-dominated): ~%.1f us/block' % (dt*1e6))
    return dec

# ---------------------------------------------------------------------------
# 5. Synthetic benchmark helpers and codebooks
# ---------------------------------------------------------------------------
def hadamard_matrix(d):
    if d==4:
        return np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype=np.float64)
    if d==8:
        H=np.array([[1]],dtype=np.float64)
        for _ in range(3):
            H=np.block([[H,H],[H,-H]])
        return H
    if d==24:
        q=23
        def chi(a):
            a%=q
            if a==0: return 0
            return 1 if pow(a,(q-1)//2,q)==1 else -1
        Q=np.array([[chi(j-i) if i!=j else 0.0 for j in range(q)] for i in range(q)])
        H=np.zeros((24,24)); H[0,:]=1.0; H[1:,0]=1.0; H[1:,1:]=Q-np.eye(q)
        return H
    raise ValueError(d)

def rht_matrix(d, seed=28):
    rng=np.random.default_rng(seed)
    D=np.diag(rng.choice([-1.0,1.0],size=d))
    H=hadamard_matrix(d)/math.sqrt(d)
    return (D@H).astype(np.float32)

def scalar_lloyd_max_2bit():
    from scipy.stats import norm
    b=[-0.9816,0.0,0.9816]  # solve 3 thresholds (boundaries) for 4 levels
    for _ in range(200):
        bounds=[-np.inf]+list(b)+[np.inf]
        levels=[]
        for i in range(4):
            a,c=bounds[i],bounds[i+1]
            pa=0.0 if a==-np.inf else norm.cdf(a)
            pc=1.0 if c==np.inf else norm.cdf(c)
            fa=0.0 if a==-np.inf else norm.pdf(a)
            fc=0.0 if c==np.inf else norm.pdf(c)
            P=pc-pa
            levels.append((fa-fc)/P)
        newb=[(levels[i]+levels[i+1])/2 for i in range(3)]
        if max(abs(newb[i]-b[i]) for i in range(3))<1e-14:
            b=newb; break
        b=newb
    bounds=[-np.inf]+list(b)+[np.inf]
    mse=0.0
    for i in range(4):
        a,c=bounds[i],bounds[i+1]
        pa=0.0 if a==-np.inf else norm.cdf(a)
        pc=1.0 if c==np.inf else norm.cdf(c)
        fa=0.0 if a==-np.inf else norm.pdf(a)
        fc=0.0 if c==np.inf else norm.pdf(c)
        P=pc-pa
        # avoid inf*0
        cfc = 0.0 if c==np.inf else c*fc
        afa = 0.0 if a==-np.inf else a*fa
        Ex2=(pc-pa) - (cfc - afa)
        Ex=fa-fc
        mse += Ex2 - 2*levels[i]*Ex + levels[i]**2*P
    return levels, b, mse

def gpu_nn_argmax(A, C, chunkN=65536, B=1024):
    """A: (N,d) gpu float32 normalized/queries; C: (M,d) gpu float32 codebook.
       returns best index and max dot. Chunk over query rows B and codebook chunkN."""
    N=A.shape[0]; M=C.shape[0]
    best_idx=torch.empty(N,dtype=torch.long,device=A.device)
    best_val=torch.empty(N,dtype=torch.float32,device=A.device)
    CT=C.T.contiguous()
    for s in range(0,N,B):
        e=min(N,s+B)
        Ab=A[s:e]
        bv=torch.full((e-s,), -1e30, dtype=torch.float32, device=A.device)
        bi=torch.zeros(e-s, dtype=torch.long, device=A.device)
        for t in range(0,M,chunkN):
            u=min(M,t+chunkN)
            scores=Ab @ CT[:,t:u]
            val,idx=torch.max(scores, dim=1)
            better=val>bv
            bv=torch.where(better,val,bv)
            bi=torch.where(better,idx+t,bi)
        best_idx[s:e]=bi; best_val[s:e]=bv
    return best_idx, best_val

def make_e8_codebooks(shells, rng):
    S=shells
    base=np.vstack([S[n] for n in range(0,6)])
    assert base.shape[0]==56881
    s6=S[6]; n6=s6.shape[0]
    # lexicographic naive subset: sort by tuple (use dict sort)
    order=np.lexsort(np.array(s6).T[::-1])  # lexsort last key primary: need tuple ascending x0,x1...
    # To sort lexicographically by x0,x1..x7 use np.lexsort(keys[::-1]) where last key primary
    keys=[s6[:,i] for i in range(7,-1,-1)]
    order=np.lexsort(keys)
    naive6=s6[order[:8655]]
    # balanced antipodal-pair random subset
    keymap={tuple(row):i for i,row in enumerate(s6)}
    used=np.zeros(n6,dtype=bool)
    pairs=[]
    for i,row in enumerate(s6):
        if used[i]: continue
        neg=tuple(-row)
        j=keymap[neg]
        used[i]=used[j]=True
        pairs.append((i,j))
    rng.shuffle(pairs)
    chosen=[]
    for i,j in pairs:
        if len(chosen)+2<=8655:
            chosen.extend([i,j])
    # one extra if odd (8655 is odd: 4327 pairs=8654)
    chosen_set=set(chosen)
    if len(chosen_set)<8655:
        for i in range(n6):
            if i not in chosen_set:
                chosen_set.add(i); break
    balanced6=s6[sorted(chosen_set)]
    assert len(balanced6)==8655
    code_naive=np.vstack([base,naive6])
    code_bal=np.vstack([base,balanced6])
    assert code_naive.shape==(65536,8) and code_bal.shape==(65536,8)
    return code_naive, code_bal

def gen_D4_shells():
    vecs={n:[] for n in range(6)}
    for x in itertools.product(range(-3,4), repeat=4):
        if sum(x)%2!=0: continue
        q=sum(v*v for v in x)
        if q%2!=0: continue
        n=q//2
        if 0<=n<=5:
            vecs[n].append(tuple(float(v) for v in x))
    counts={n:len(v) for n,v in vecs.items()}
    return vecs, counts

def make_D4_codebook(vecs, rng):
    base=np.vstack([np.array(vecs[n],dtype=np.float32) for n in range(0,5)])
    assert base.shape[0]==169
    s5=np.array(vecs[5],dtype=np.float32); assert s5.shape[0]==144
    # pair-random choose 43 pairs +1 =87
    keymap={tuple(row):i for i,row in enumerate(s5)}
    used=np.zeros(144,dtype=bool); pairs=[]
    for i,row in enumerate(s5):
        if used[i]: continue
        j=keymap[tuple(-row)]; used[i]=used[j]=True; pairs.append((i,j))
    rng.shuffle(pairs)
    chosen=[]
    for i,j in pairs:
        if len(chosen)+2<=87: chosen += [i,j]
    if len(chosen)<87:
        for i in range(144):
            if i not in set(chosen):
                chosen.append(i); break
    code=np.vstack([base,s5[chosen]])
    assert code.shape==(256,4)
    return code

def harmonic_P4(x):
    # x shape (...,d) on unit sphere ideally; homogeneous harmonic projection of x0^4
    d=x.shape[-1]
    r2=(x*x).sum(-1)
    x0=x[...,0]
    return x0**4 - 6.0/(d+4.0)*x0*x0*r2 + 3.0/((d+4.0)*(d+2.0))*r2*r2

def harmonic_P8_E8(x):
    # Round 27 exact P8 polynomial P8 = 45/2 p2^4 -210 p2^2 p4 +210 p4^2 +336 p2 p6 -360 p8 +20160 e8
    p2=(x*x).sum(-1)
    p4=(x**4).sum(-1)
    p6=(x**6).sum(-1)
    p8=(x**8).sum(-1)
    if TORCH and isinstance(x, torch.Tensor):
        e8=torch.prod(x,dim=-1)
    else:
        e8=np.prod(x,axis=-1)
    return 22.5*p2**4 - 210.0*p2**2*p4 + 210.0*p4**2 + 336.0*p2*p6 - 360.0*p8 + 20160.0*e8

def tf_or_np(x):
    return x

def norm_metrics(w, y):
    # w,y (N,d) numpy or torch; returns MSE, SQNR dB (signal per coord=1), mean cosine
    wf=w.reshape(w.shape[0],-1); yf=y.reshape(y.shape[0],-1)
    mse=((wf-yf)**2).sum(1).mean()
    sig=(wf*wf).sum(1).mean()
    sqnr=10*math.log10(float(sig/mse)) if mse>0 else 999
    cos=(wf*yf).sum(1)/((wf.norm(dim=1)*yf.norm(dim=1)).clamp_min(1e-12))
    return float(mse), sqnr, float(cos.mean())

def benchmark_section(shells, leechX, E4, tau):
    log('\n[5] FAIR SYNTHETIC RHT-GAUSSIAN BENCHMARK')
    free_bytes = 0
    if TORCH and CUDA:
        try:
            free_bytes = torch.cuda.mem_get_info()[0]
        except Exception:
            free_bytes = 0
    use_gpu = bool(TORCH and CUDA and free_bytes > 3_000_000_000)
    dev = torch.device('cuda') if use_gpu else torch.device('cpu')
    if not use_gpu and TORCH:
        torch.set_num_threads(max(1,min(16,os.cpu_count() or 8)))
    Nblocks = 100000
    N_leech = 20000 if use_gpu else 1024
    log('  compute device for benchmark: %s (reported free GPU %.2f GB); Leech exact-NN sample=%d blocks' %
        (str(dev), free_bytes/1e9, N_leech))
    if not use_gpu:
        log('  NOTE: other GPU processes occupy VRAM (or no CUDA); using CPU BLAS and feasible 1024-block Leech sample.')
    rng = np.random.default_rng(20261231)
    code_naive_np, code_bal_np = make_e8_codebooks(shells, rng)
    d4vecs, d4counts = gen_D4_shells()
    log('D4 shell counts n=0..5:', d4counts, 'cumulative 0..4 =', sum(d4counts[n] for n in range(5)))
    code_D4_np = make_D4_codebook(d4vecs, rng)
    levels, thresh, mse_lloyd = scalar_lloyd_max_2bit()
    log('Gaussian 2-bit Lloyd-Max levels:', ['%.6f'%v for v in levels], 'thresholds:', ['%.6f'%v for v in thresh],
        'MSE=%.6f SQNR=%.3f dB' % (mse_lloyd, 10*math.log10(1/mse_lloyd)))
    log('Gaussian 1-bit sign (optimal scale sqrt(2/pi)=%.6f) MSE=%.6f SQNR=%.3f dB' %
        (math.sqrt(2/math.pi), 1-2/math.pi, 10*math.log10(1/(1-2/math.pi))))
    log('E8 16-bit codebooks: naive lex shell6 subset vs antipodal-random balanced subset (seed=20261231)')
    if not TORCH:
        log('torch unavailable: skipping numerical benchmark'); return None
    torch.manual_seed(12345)
    if use_gpu:
        torch.cuda.manual_seed_all(12345)
    results = {}

    # ---- 1.0 bpw / 24D block benchmark ----
    d = 24
    R24 = rht_matrix(24, seed=24)
    R24t = torch.tensor(R24, device=dev)
    w = torch.randn(Nblocks, d, device=dev, dtype=torch.float32)
    wr = w @ R24t.T
    # For matched-rate 1-bit comparisons, compute scalar baselines on the SAME blocks as Leech
    wr1 = wr[:N_leech]
    sign = torch.sign(wr1)
    a = math.sqrt(2/math.pi)
    y = sign * a
    results['scalar1_global_1.000bpw'] = norm_metrics(wr1, y)
    g = wr1.abs().mean(1, keepdim=True)
    g16 = g.to(torch.float16).float()
    y = sign * g16
    results['scalar1_FP16scale_1.667bpw'] = norm_metrics(wr1, y)
    y = sign * g
    results['scalar1_oracle_blockgain_1.000bpw'] = norm_metrics(wr1, y)

    # ---- Leech shell3 exact exhaustive NN (subset if CPU fallback) ----
    log('\n  Leech shell3 exact NN for %d blocks on %s...' % (N_leech, str(dev)))
    t0 = time.time()
    wrL = wr[:N_leech]
    CT_np = np.ascontiguousarray(leechX.T).astype(np.float32)
    C_T = torch.from_numpy(CT_np).to(dev)
    del CT_np
    nrm = (wrL*wrL).sum(1, keepdim=True).sqrt().clamp_min(1e-12)
    best_idx = torch.empty(N_leech, dtype=torch.long, device=dev)
    best_dot = torch.empty(N_leech, dtype=torch.float32, device=dev)
    B = 1024; chunkN = 65536
    for s in range(0, N_leech, B):
        e = min(N_leech, s+B)
        Ab = wrL[s:e]
        bv = torch.full((e-s,), -1e30, dtype=torch.float32, device=dev)
        bi = torch.zeros(e-s, dtype=torch.long, device=dev)
        for tt in range(0, leechX.shape[0], chunkN):
            u = min(leechX.shape[0], tt+chunkN)
            sc = Ab @ C_T[:, tt:u]
            val, idx = torch.max(sc, dim=1)
            better = val > bv
            bv = torch.where(better, val, bv)
            bi = torch.where(better, idx+tt, bi)
        best_idx[s:e] = bi; best_dot[s:e] = bv
    dt_leech = time.time() - t0
    log('  Leech exhaustive NN time (incl. codebook transpose/transfer): %.2f s' % dt_leech)
    idx_cpu = best_idx.cpu().numpy()
    cx = torch.from_numpy(leechX[idx_cpu].astype(np.float32)).to(dev)
    del C_T
    if use_gpu:
        torch.cuda.empty_cache()
    g0 = math.sqrt(d)
    y = g0 * cx / math.sqrt(48.0)
    results['leech3_globalscale_1.000bpw'] = norm_metrics(wrL, y)
    y = nrm * cx / math.sqrt(48.0)
    results['leech3_oraclenorm_shape_1.000bpw'] = norm_metrics(wrL, y)
    gproj = best_dot / 48.0
    y = gproj[:, None] * cx
    results['leech3_oracleprojgain_1.000bpw'] = norm_metrics(wrL, y)
    g16p = (best_dot/48.0).to(torch.float16).float()
    y = g16p[:, None] * cx
    results['leech3_FP16projgain_1.667bpw'] = norm_metrics(wrL, y)
    gn16 = nrm.to(torch.float16).float()
    y = gn16 * cx / math.sqrt(48.0)
    results['leech3_FP16normgain_1.667bpw'] = norm_metrics(wrL, y)
    rho = best_dot / (nrm.squeeze(1)*math.sqrt(48.0))
    # per-block MSE standard error -> dB SE for the projection-gain sample
    mse_blocks_proj = ((wrL - gproj[:, None]*cx)**2).sum(1)
    mse_mean = float(mse_blocks_proj.mean()); mse_se = float(mse_blocks_proj.std(unbiased=True)/math.sqrt(N_leech))
    sigL = float((wrL*wrL).sum(1).mean())
    sqnr_proj = 10*math.log10(sigL/mse_mean)
    sqnr_se = (10/math.log(10))*mse_se/mse_mean
    log('  Leech shell3 direction stats: mean rho=%.6f max=%.6f; E[1-rho^2]=%.6f (projection MSE/signal)' %
        (float(rho.mean()), float(rho.max()), float((1-rho*rho).mean())))
    log('  Leech projection-gain sample SQNR=%.4f dB +/- %.4f dB (1-sigma blockwise SE, N=%d)' %
        (sqnr_proj, sqnr_se, N_leech))

    # ---- 2.0 bpw benchmark dims 4,8 ----
    log('\n  2.0 bpw benchmark (N=%d blocks per dimension):' % Nblocks)
    w4 = torch.randn(Nblocks, 4, device=dev, dtype=torch.float32)
    lv = torch.tensor(levels, device=dev, dtype=torch.float32)
    y = torch.where(w4 <= thresh[0], lv[0], torch.where(w4 <= thresh[1], lv[1], torch.where(w4 <= thresh[2], lv[2], lv[3])))
    results['scalar2_lloyd_2.000bpw'] = norm_metrics(w4, y)
    H4 = np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]], dtype=np.float64)/2.0
    R4rng = np.random.default_rng(4); D4r = np.diag(R4rng.choice([-1.0,1.0],4)); R4 = (D4r@H4).astype(np.float32)
    w4r = w4 @ torch.tensor(R4, device=dev).T
    D4t = torch.tensor(code_D4_np, device=dev, dtype=torch.float32)
    sc = w4r @ D4t.T
    sc = sc - 0.5*(D4t*D4t).sum(1)[None, :]
    idx4 = torch.argmax(sc, dim=1)
    y = D4t[idx4]
    results['D4_shells0..4_partial5_2.000bpw'] = norm_metrics(w4r, y)
    yhat = y / y.norm(dim=1, keepdim=True).clamp_min(1e-12)
    p4 = harmonic_P4(yhat)
    results['_D4_P4_bias'] = (float(p4.mean()), float(p4.std()), float(p4.abs().mean()))

    d = 8
    w8 = torch.randn(Nblocks, 8, device=dev, dtype=torch.float32)
    R8 = rht_matrix(8, seed=8)
    w8r = w8 @ torch.tensor(R8, device=dev).T
    for name, code_np in [('E8_naive_2.000bpw', code_naive_np), ('E8_balanced_2.000bpw', code_bal_np)]:
        C = torch.tensor(code_np, device=dev, dtype=torch.float32)
        CT = C.T.contiguous()
        cn = 0.5*(C*C).sum(1)
        best_val = torch.full((Nblocks,), -1e30, device=dev)
        best_idx8 = torch.zeros(Nblocks, dtype=torch.long, device=dev)
        chunkB = 1024
        for s in range(0, Nblocks, chunkB):
            e = min(Nblocks, s+chunkB)
            sc = w8r[s:e] @ CT
            sc = sc - cn[None, :]
            val, idx = torch.max(sc, dim=1)
            best_val[s:e] = val; best_idx8[s:e] = idx
        y = C[best_idx8]
        results[name] = norm_metrics(w8r, y)
        yhat = y / y.norm(dim=1, keepdim=True).clamp_min(1e-12)
        p8 = harmonic_P8_E8(yhat)
        results['_'+name+'_P8'] = (float(p8.mean()), float(p8.std()), float(p8.abs().mean()))
        ch = C / C.norm(dim=1, keepdim=True).clamp_min(1e-12)
        p8c = harmonic_P8_E8(ch)
        results['_'+name+'_codebookP8mean'] = float(p8c.mean())
    win = w8r / w8r.norm(dim=1, keepdim=True)
    p8in = harmonic_P8_E8(win)
    results['_input_P8'] = (float(p8in.mean()), float(p8in.std()))
    log('  E8 exhaustive 65,536-codeword search completed on %s.' % str(dev))
    log('\n  SUMMARY TABLE (synthetic Gaussian, per-coordinate signal variance 1)')
    log('  %-38s %8s %10s %10s %10s' % ('method', 'bpw', 'MSE', 'SQNR dB', 'cosine'))
    for k, v in results.items():
        if k.startswith('_'):
            continue
        bpw_label = k.split('_')[-1].replace('bpw', '').replace('_', '')
        # bpw is embedded before bpw in key, fix label extraction
        parts = k.split('_')
        bpw_label = parts[-1].replace('bpw','')
        log('  %-38s %8s %10.6f %10.4f %10.6f' % (k, bpw_label, v[0], v[1], v[2]))
    log('\n  Harmonic bias diagnostics (unit output directions, quantization frame):')
    for k in ['_input_P8', '_E8_naive_2.000bpw_P8', '_E8_balanced_2.000bpw_P8',
              '_E8_naive_2.000bpw_codebookP8mean', '_E8_balanced_2.000bpw_codebookP8mean', '_D4_P4_bias']:
        if k in results:
            val=results[k]
            if isinstance(val, tuple):
                if len(val) >= 3:
                    log('    %-42s mean=%+.6g  std=%.6g  mean|P|=%.6g' % (k, val[0], val[1], val[2]))
                else:
                    log('    %-42s mean=%+.6g  std=%.6g' % (k, val[0], val[1]))
            else:
                log('    %-42s mean=%+.6g' % (k, val))
    return results

# ---------------------------------------------------------------------------
# 6. Optional real Qwen2.5-0.5B attention-head weight/activation slice validation
# ---------------------------------------------------------------------------
def real_model_validation(leechX, code_naive_np, code_bal_np, code_D4_np, levels, thresh, shells):
    log('\n[6] REAL MODEL SLICE VALIDATION (Qwen2.5-0.5B local cache, if available)')
    model_dir='/home/raver1975/f3cache/qwen25-05b'
    if not os.path.exists(os.path.join(model_dir,'config.json')):
        log('  Qwen2.5-0.5B local cache not found: skipped (no fabricated LLM accuracy claims).')
        return None
    try:
        from safetensors import safe_open
        import json as _json
        cfg=_json.load(open(os.path.join(model_dir,'config.json')))
        log('  config:', {k:cfg.get(k) for k in ['hidden_size','intermediate_size','num_hidden_layers','num_attention_heads','num_key_value_heads']})
        st_path=os.path.join(model_dir,'model.safetensors')
        layer=int(cfg.get('num_hidden_layers',24))//2
        key=f'model.layers.{layer}.self_attn.q_proj.weight'
        with safe_open(st_path, framework='pt', device='cpu') as f:
            keys=list(f.keys())
            if key not in keys:
                log('  expected key not found:',key,'; skipping'); return None
            W=f.get_tensor(key).float()
            ln_key=f'model.layers.{layer}.input_layernorm.weight'
            lnw=f.get_tensor(ln_key).float() if ln_key in keys else None
        log('  loaded %s shape %s' % (key, tuple(W.shape)))
        free_bytes = 0
        if TORCH and CUDA:
            try: free_bytes = torch.cuda.mem_get_info()[0]
            except Exception: free_bytes = 0
        use_gpu_m = bool(TORCH and CUDA and free_bytes > 2_500_000_000)
        mdev = torch.device('cuda') if use_gpu_m else torch.device('cpu')
        if not use_gpu_m and TORCH:
            torch.set_num_threads(max(1,min(16,os.cpu_count() or 8)))
        H=W.shape[1]
        rows=min(64 if use_gpu_m else 16, W.shape[0])
        sub=W[:rows,:].contiguous()
        wscale=float(torch.sqrt((sub*sub).mean()).item())
        subq=(sub/wscale).contiguous()  # global per-slice scale (costs ~16 bits / slice, negligible bpw)
        log('  slice device=%s; using %d output rows x %d input cols = %d weights (one 64-row attention head is %d rows)' %
            (str(mdev), rows, H, sub.numel(), 64))
        log('  global weight-slice RMS scale=%.6g (normalize all schemes to unit variance; storage overhead ~0.0003 bpw)' % wscale)
        code_cache={}
        def get_leech_CT():
            if 'CT' not in code_cache:
                arr=np.ascontiguousarray(leechX.T).astype(np.float32)
                code_cache['CT']=torch.from_numpy(arr).to(mdev)
            return code_cache['CT']
        def quantize_weight_blocks(Wmat, scheme, d):
            flat=Wmat.reshape(-1).numpy().astype(np.float32)
            pad=(-len(flat))%d
            if pad: flat=np.concatenate([flat,np.zeros(pad,dtype=np.float32)])
            blk=flat.reshape(-1,d)
            R=rht_matrix(d,seed=100+d).astype(np.float32)
            br=blk @ R.T
            if scheme=='scalar1':
                a=math.sqrt(2/math.pi)
                y=np.sign(br)*a
            elif scheme=='scalar1_fp16scale':
                g=np.abs(br).mean(1,keepdims=True)
                g16=torch.from_numpy(g).to(torch.float16).float().numpy()
                y=np.sign(br)*g16
            elif scheme=='scalar2':
                lv=np.array(levels,dtype=np.float32)
                y=np.where(br<=thresh[0],lv[0],np.where(br<=thresh[1],lv[1],np.where(br<=thresh[2],lv[2],lv[3])))
            elif scheme=='D4':
                C=torch.tensor(code_D4_np,device=mdev,dtype=torch.float32)
                bt=torch.tensor(br,device=mdev)
                sc=bt@C.T - 0.5*(C*C).sum(1)[None,:]
                y=C[torch.argmax(sc,dim=1)].cpu().numpy()
            elif scheme in ('E8_naive','E8_balanced'):
                Cnp=code_naive_np if scheme=='E8_naive' else code_bal_np
                C=torch.tensor(Cnp,device=mdev,dtype=torch.float32); CT=C.T.contiguous()
                cn=0.5*(C*C).sum(1)
                bt=torch.tensor(br,device=mdev)
                outs=[]
                for s in range(0,bt.shape[0],1024):
                    sc=bt[s:s+1024]@CT - cn[None,:]
                    idx=torch.argmax(sc,dim=1)
                    outs.append(C[idx])
                y=torch.cat(outs,0).cpu().numpy()
            elif scheme in ('Leech3_oraclenorm','Leech3_FP16projgain','Leech3_globalscale'):
                CT=get_leech_CT()
                bt=torch.tensor(br,device=mdev)
                n=bt.shape[0]; idxs=[]; dots=[]
                for s in range(0,n,1024):
                    e=min(n,s+1024); Ab=bt[s:e]
                    bv=torch.full((e-s,),-1e30,device=mdev); bi=torch.zeros(e-s,dtype=torch.long,device=mdev)
                    for tt in range(0,leechX.shape[0],65536):
                        u=min(leechX.shape[0],tt+65536)
                        sc=Ab@CT[:,tt:u]
                        val,idx=torch.max(sc,dim=1)
                        better=val>bv
                        bv=torch.where(better,val,bv); bi=torch.where(better,idx+tt,bi)
                    idxs.append(bi); dots.append(bv)
                idx=torch.cat(idxs,0); dot=torch.cat(dots,0)
                cx=torch.from_numpy(leechX[idx.cpu().numpy()].astype(np.float32)).to(mdev)
                if scheme=='Leech3_globalscale':
                    y=(math.sqrt(d)*cx/math.sqrt(48.0)).cpu().numpy()
                elif scheme=='Leech3_oraclenorm':
                    nrm=(bt*bt).sum(1,keepdim=True).sqrt().clamp_min(1e-12)
                    y=(nrm*cx/math.sqrt(48.0)).cpu().numpy()
                else:
                    g16=(dot/48.0).to(torch.float16).float()
                    y=(g16[:,None]*cx).cpu().numpy()
            y=(y @ R).reshape(-1)[:Wmat.numel()]
            return y.reshape(Wmat.shape)
        orig=subq.numpy()
        sig=1.0
        log('  Real weight slice normalized variance=%.6g' % sig)
        log('  %-28s %8s %10s %10s' % ('scheme','bits/w','MSE/var','SQNR dB'))
        qcache={}
        schemes=[('scalar1',8,1.0),('scalar1_fp16scale',24,1.0+16/24),
                 ('scalar2',8,2.0),('D4',4,2.0),
                 ('E8_naive',8,2.0),('E8_balanced',8,2.0),
                 ('Leech3_globalscale',24,1.0),('Leech3_oraclenorm',24,1.0),
                 ('Leech3_FP16projgain',24,1.0+16/24)]
        for scheme,d,bits in schemes:
            rec=quantize_weight_blocks(subq,scheme,d)
            qcache[scheme]=(rec,d,bits)
            mse=float(((orig-rec)**2).mean())
            log('  %-28s %8.3f %10.6f %10.4f' % (scheme,bits,mse/sig,10*math.log10(sig/mse)))
        if use_gpu_m and 'CT' in code_cache:
            del code_cache['CT']
            torch.cuda.empty_cache()
        try:
            import torch as _t
            from transformers import AutoModelForCausalLM, AutoTokenizer
            log('  Loading Qwen2.5-0.5B for real layer-input activations (CPU, local_files_only)...')
            tok=AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
            model=AutoModelForCausalLM.from_pretrained(model_dir, torch_dtype=_t.float32, local_files_only=True)
            model.eval()
            text="The quick brown fox jumps over the lazy dog. In lattice quantization, the Leech lattice has 196560 minimal vectors."
            ids=tok(text, return_tensors='pt').input_ids
            with _t.no_grad():
                out=model(ids, output_hidden_states=True)
            hs=out.hidden_states[layer]
            X=hs.reshape(-1,hs.shape[-1]).to(mdev)
            if lnw is not None:
                lnw_g=lnw.to(mdev)
                Xln=X * _t.rsqrt((X*X).mean(-1,keepdim=True)+1e-6) * lnw_g
            else:
                Xln=X
            Wg=sub.to(mdev)
            Y0=Xln @ Wg.T
            log('  Real activation matrix %s; comparing %d-row q_proj slice output on %d tokens.' %
                (tuple(Xln.shape), rows, X.shape[0]))
            log('  %-28s %8s %10s %10s' % ('scheme','bits/w','rel MSE','cosine'))
            for scheme,d,bits in schemes:
                rec,d,bits=qcache[scheme]
                Wqt=_t.tensor(rec*wscale,device=mdev)
                Y=Xln @ Wqt.T
                rel=float(((Y-Y0)**2).sum()/(Y0*Y0).sum())
                cos=float(_t.nn.functional.cosine_similarity(Y.reshape(-1),Y0.reshape(-1),dim=0))
                log('  %-28s %8.3f %10.6f %10.6f' % (scheme,bits,rel,cos))
            del model
        except Exception as e:
            log('  Real activation forward unavailable/failed:', repr(e))
    except Exception as e:
        log('  Real model slice validation skipped/failed:', repr(e))
    return None

# ---------------------------------------------------------------------------
def main():
    E4, E4_3, leech, tau = theta_section()
    lattice_G_section()
    golay=golay_code()
    shell3X=build_leech_shell3_int8(golay)
    turyn_section(golay)
    log('\n[4] Generating E8 shells n=0..6 in standard coordinates...')
    t=time.time(); shells=gen_E8_shells(6); log('  E8 shells generated in %.2f s' % (time.time()-t))
    log('  E8 shell counts n=0..6:', {n:int(shells[n].shape[0]) for n in range(7)})
    e8_orbit_shell6_check(shells[6])
    e8_decoder_check(shells)
    # random seed for balanced codebooks
    rng=np.random.default_rng(20261231)
    code_naive_np, code_bal_np = make_e8_codebooks(shells, rng)
    d4vecs,d4counts=gen_D4_shells(); code_D4_np=make_D4_codebook(d4vecs, rng)
    levels, thresh, _ = scalar_lloyd_max_2bit()
    benchmark_section(shells, shell3X, E4, tau)
    if CUDA: torch.cuda.empty_cache()
    real_model_validation(shell3X, code_naive_np, code_bal_np, code_D4_np, levels, thresh, shells)
    log('\nElapsed total: %.2f s' % (time.time()-T0))
    log('END round28_application2_llm_compression')

if __name__=='__main__':
    main()
