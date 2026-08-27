from mpmath import mp, mpf, log, exp, lambertw, findroot, diff, taylor, nstr
mp.dps=50
def alpha(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def PhiInv(q,t):
    if q==1: return exp(t)
    return findroot(lambda x: Phi(q,x)-t, exp(t/q) if t<-1 else mpf(1)+t)
def e_q(q): return mpf(1) if q==1 else (lambertw(alpha(q))/alpha(q)).real
def C(q,a): return (alpha(q)*(a-1) if q<1 else mpf(0))+log(a)
def Lfix(q,a): return exp(-lambertw(-C(q,a))).real
def f(q,a,y): return PhiInv(q,y*Phi(q,a))
def finv(q,a,z): return Phi(q,z)/Phi(q,a)

class Koenigs(object):
    def __init__(self,g,ginv,L,N=26,tol=mpf(10)**(-4)):
        self.g,self.ginv,self.L,self.N,self.tol=g,ginv,L,N,tol
        ts=taylor(lambda x: g(L+x)-L,0,N); lm=self.lm=ts[1]
        c=[mpf(0)]*(N+1); c[1]=mpf(1); Fp={1:ts[:]}
        for k in range(2,N+1):
            w=[mpf(0)]*(N+1)
            for i,ui in enumerate(Fp[k-1]):
                for j,vj in enumerate(ts):
                    if i+j<=N: w[i+j]+=ui*vj
            Fp[k]=w
        for n in range(2,N+1):
            c[n]=sum(c[k]*Fp[k][n] for k in range(1,n))/(lm-Fp[n][n])
        self.c=c
    def ser(self,x): return sum(self.c[k]*x**k for k in range(1,self.N+1))
    def serinv(self,w):
        x=w
        for _ in range(120):
            dx=(self.ser(x)-w)/sum(k*self.c[k]*x**(k-1) for k in range(1,self.N+1))
            x=x-dx
            if abs(dx)<mpf(10)**(-mp.dps-3)*max(1,abs(x)): break
        return x
    def psi(self,y):
        z,n=y,0
        while abs(z-self.L)>self.tol and n<6000: z=self.g(z); n+=1
        return self.ser(z-self.L)/self.lm**n
    def psiinv(self,w):
        n,ww=0,w
        while abs(ww)>self.tol and n<6000: ww=ww*self.lm; n+=1
        z=self.L+self.serinv(self.lm**n*w)
        for _ in range(n): z=self.ginv(z)
        return z
    def T(self,h): return self.psiinv(self.lm**h*self.psi(1))

PAIRS=[('0.5','1.10'),('0.5','1.15'),('0.75','1.20'),('1','1.20'),('1','1.30')]
import pickle
res={}
for qs,as_ in PAIRS:
    q,a=mpf(qs),mpf(as_)
    L=Lfix(q,a); K=Koenigs(lambda y: f(q,a,y), lambda z: finv(q,a,z), L)
    lam=K.lm; eq=e_q(q)
    he=log(K.psi(eq)/K.psi(1))/log(lam); hmin=he-1
    print(qs,as_,"L",nstr(L,10),"lam",nstr(lam,10),"e_q",nstr(eq,8),"h_e",nstr(he,10),"h_min",nstr(hmin,10))
    res[(qs,as_)]=dict(q=q,a=a,L=L,lam=lam,hmin=hmin,he=he)
pickle.dump({k:{kk:str(vv) for kk,vv in v.items()} for k,v in res.items()},open('scratch/ref_td_C.pkl','wb'))

# ---- Part C: height map, fixed points, lambda_5
print("\n== Part C ==")
OUT={}
for qs,as_ in PAIRS:
    d=res[(qs,as_)]; q,a,L,lam,hmin=d['q'],d['a'],d['L'],d['lam'],d['hmin']
    K=Koenigs(lambda y: f(q,a,y), lambda z: finv(q,a,z), L)
    def g(x, q=q,a=a,K=K): return Phi(q, K.psiinv(K.lm**(x+1)*K.psi(1)))/Phi(q,a)
    def ginv(z, q=q,a=a,K=K):
        n=0
        while z<=0: z=PhiInv(q,z*Phi(q,a)); n+=1
        return log(K.psi(z)/K.psi(1))/log(K.lm)-n
    p1=mpf(findroot(lambda x: g(x)-x, a+(L-a)/2).real)
    lo=hmin-1+mpf(10)**-8; hi=hmin-mpf(10)**-12
    p0=mpf(findroot(lambda x: g(x)-x, (lo,hi), solver="anderson", tol=mpf(10)**-60).real)
    l5=mpf(diff(g,p1).real); gp0=mpf(diff(g,p0).real)
    print(qs,as_,"p0",nstr(p0,12),"p1",nstr(p1,12),"lam5",nstr(l5,12),"g'(p0)",nstr(gp0,9))
    print("   checks: a<p1<L",a<p1<L," hmin-1<p0<hmin",hmin-1<p0<hmin," 0<l5<1",0<l5<1," g'(p0)>1",gp0>1,
          " g(hmin)=",nstr(abs(g(hmin)),3), " g(0)-1=",nstr(abs(g(0)-1),3), " g(1)-a=",nstr(abs(g(1)-a),3))
    OUT[(qs,as_)]=(g,ginv,p0,p1,l5,K,q,a,L,hmin)

print("\n== fourth strip ==")
for key in PAIRS:
    g,ginv,p0,p1,l5,K,q,a,L,hmin=OUT[key]
    K5=Koenigs(g,ginv,p1,N=26,tol=mpf(10)**(-4))
    print(key,"lam5(series)",nstr(K5.lm,14),"|lam5-diff|",nstr(abs(K5.lm-l5),3))
    # V_a(p1) closed form check
    Va=lambda y: log(K.lm)*K.psi(y)/mpf(diff(lambda t: K.psi(t), y).real)
    print("   |lam5 - V_a(p1)| =",nstr(abs(l5-Va(p1)),3), "  psi5(1)<0:",K5.psi(1)<0,
          "  psi5(L)>0:",K5.psi(L)>0)
    T4=lambda y: K5.psiinv(K5.lm**y*K5.psi(1))
    vals=[T4(mpf(s)) for s in ['0.5','1','1.5','2','3']]
    print("   T4:", [nstr(v,13) for v in vals])
    r1=max(abs(T4(mpf(s)+1)-g(T4(mpf(s)))) for s in ['0.5','1','1.5','2','3'])
    d1=[mpf(diff(T4,mpf(s)).real) for s in ['0.5','1','1.5','2','3']]
    d2=[mpf(diff(T4,mpf(s),2).real) for s in ['0.5','1','1.5','2','3']]
    fl=max(abs(d1[i]-log(K5.lm)*K5.psi(vals[i])/mpf(diff(lambda t:K5.psi(t),vals[i]).real)) for i in range(5))
    print("   |T4(y+1)-g(T4(y))|max",nstr(r1,3)," |T4(1)-a|",nstr(abs(T4(mpf(1))-a),3),
          " |T4(2)-g(a)|",nstr(abs(T4(mpf(2))-g(a)),3)," flowres",nstr(fl,3))
    print("   d1>0:",all(v>0 for v in d1)," d2<0:",all(v<0 for v in d2),
          " d2:",[nstr(v,6) for v in d2], " all<p1:",all(v<p1 for v in vals))
