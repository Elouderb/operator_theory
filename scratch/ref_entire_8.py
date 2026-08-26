import math, mpmath as mp, sys, time
mp.mp.dps=60
def run(M,P):
    vec={}
    for i,n in enumerate(range(M+1,2*M+1)):
        v=[0]*M; v[i]=1<<P; vec[n]=v
    for k in range(M-1,0,-1):
        acc=[0]*M
        for m in range(2,k+1):
            co=((-1)**m)*(k+m)*math.comb(k,m); src=vec[k+m]
            for i in range(M):
                s=src[i]
                if s: acc[i]+=co*s
        d=k*(k+1); vec[k+1]=[a//d for a in acc]
    return vec
def f(vec,M,j,tau,P):
    t=mp.mpf(tau); s=mp.mpf(0); sc=mp.mpf(2)**(-P)
    for i in range(M):
        n=M+1+i; K=vec[j][i]
        if K: s+=mp.mpf(abs(K))*sc*t**n/mp.factorial(n)
    return float(s**(mp.mpf(1)/M))
tp=float(2*mp.pi)
for M,P in [(340,1300),(420,1500),(440,1500),(460,1600),(480,1600)]:
    t0=time.time(); v=run(M,P)
    print("M=%4d P=%4d  f_3(2pi)=%.6f  f_3(6)=%.6f  f_3(6.6)=%.6f  f_3(4)=%.6f  (%.0fs)"
          %(M,P,f(v,M,3,tp,P),f(v,M,3,6.0,P),f(v,M,3,6.6,P),f(v,M,3,4.0,P),time.time()-t0)); sys.stdout.flush()
