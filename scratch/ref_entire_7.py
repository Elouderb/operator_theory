import math, mpmath as mp, sys, time
mp.mp.dps=60
P=900  # fixed-point fractional bits
def descent(M):
    """returns vec[j] = list of scaled ints K^{(M)}_{j, M+1+i}, i=0..M-1"""
    vec={}
    for i,n in enumerate(range(M+1,2*M+1)):
        v=[0]*M; v[i]=1<<P; vec[n]=v
    for k in range(M-1,0,-1):
        acc=[0]*M
        for m in range(2,k+1):
            co=((-1)**m)*(k+m)*math.comb(k,m)
            src=vec[k+m]
            for i in range(M):
                s=src[i]
                if s: acc[i]+=co*s
        d=k*(k+1)
        vec[k+1]=[a//d for a in acc]
    return vec
def Lam(vec,M,j,tau):
    t=mp.mpf(tau); s=mp.mpf(0); sc=mp.mpf(2)**(-P)
    for i in range(M):
        n=M+1+i; K=vec[j][i]
        if K: s+= mp.mpf(abs(K))*sc*t**n/mp.factorial(n)
    return s
for M in [40,60,100,140]:
    t0=time.time(); vec=descent(M)
    out=[]
    for tau in [4.0,6.0,float(2*mp.pi),6.6,7.0]:
        L=Lam(vec,M,3,tau); out.append(float(L**(mp.mpf(1)/M)) if L>0 else 0.0)
    print("M=%3d f_3: tau=4 %.6f | 6 %.6f | 2pi %.6f | 6.6 %.6f | 7 %.6f   (%.1fs)"%(M,*out,time.time()-t0))
    print("      Lambda_2 =", mp.nstr(Lam(vec,M,2,6.0),5), " f_j at 2pi j=4,5,8,12:",
          [round(float(Lam(vec,M,j,float(2*mp.pi))**(mp.mpf(1)/M)),5) for j in (4,5,8,12) if j<=M])
    sys.stdout.flush()
