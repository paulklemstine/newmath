import mpmath as mp, time
mp.mp.dps = 40

def mayer_matrix(s, N, deriv=False):
    s = mp.mpc(s)
    zs = [mp.zeta(2*s+r)-1 for r in range(2*N-1)]
    if deriv:
        zsp = [2*mp.diff(lambda x: mp.zeta(x), 2*s+r) for r in range(2*N-1)]
    B = [[mp.mpc(0)]*N for _ in range(N)]
    Bp = [[mp.mpc(0)]*N for _ in range(N)] if deriv else None
    for p in range(N):
        for k in range(N):
            r=p+k; a=2*s+r
            # binom(a-1,k) = Gamma(a)/(Gamma(a-k) k!)
            bn = mp.gamma(a)/(mp.gamma(a-k)*mp.factorial(k))
            val = ((-1)**k)*bn*zs[r]
            B[p][k]=val
            if deriv:
                dlog = 2*(mp.digamma(a)-mp.digamma(a-k))
                dB = ((-1)**k)*(bn*dlog*zs[r] + bn*zsp[r])
                Bp[p][k]=dB
    M=mp.matrix(N,N); Mp=mp.matrix(N,N) if deriv else None
    for j in range(N):
        for p in range(j+1):
            c=mp.binomial(j,p)*((-1)**(j-p))
            for k in range(N):
                M[k,j]+=c*B[p][k]
                if deriv: Mp[k,j]+=c*Bp[p][k]
    return (M,Mp) if deriv else M

def ZS(s,N,deriv=False):
    if not deriv:
        M=mayer_matrix(s,N)
        I=mp.eye(N)
        return mp.det(I-M*M)
    M,Mp=mayer_matrix(s,N,True)
    I=mp.eye(N)
    A=I-M*M
    Ap=-(Mp*M+M*Mp)
    d=mp.det(A)
    # solve A X = Ap -> trace
    try:
        tr=(A**-1 * Ap)
        trsum=sum(tr[i,i] for i in range(N))
        return d, d*trsum
    except Exception as e:
        print('err',e); return d,None

if __name__=='__main__':
    for s in [mp.mpf(2)/3, mp.mpf(3)/5]:
        t=time.time(); z,zp=ZS(s,50,True); print(s, mp.nstr(z,25), mp.nstr(zp,20), 'time',time.time()-t)
    # finite diff check
    for s in [mp.mpf(2)/3]:
        h=mp.mpf('1e-8')
        fd=(ZS(s+h,45)-ZS(s-h,45))/(2*h)
        z,zp=ZS(s,45,True)
        print('fd',mp.nstr(fd,20),'an',mp.nstr(zp,20),'diff',mp.nstr(abs(fd-zp),5))
