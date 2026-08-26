"""Third-strip numerics: Koenigs linearization of f_{q,a}."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, findroot, e as E, diff, taylor, pi, cos, sin
mp.dps = 40

def al(q):      return (1-q)/q
def _re(z):     return mp.re(z)
def Phi(q,x):   return (1-q)*x + q*log(x)
def PhiInv(q,s):
    a=al(q); return _re(lambertw(a*exp(s/q))/a)
def f(q,a,y):   return PhiInv(q, y*Phi(q,a))
def e_q(q):     return _re(lambertw(al(q))/al(q))
def C(q,a):     return al(q)*(a-1)+log(a)
def a_plus(q):  a=al(q); return _re(lambertw(a*exp(a+1/E))/a)
def L_minus(q): a=al(q); return _re(lambertw(2*a/E)/(2*a))
def a_minus(q): a=al(q); Lm=L_minus(q); return _re(lambertw(a*exp(a+log(Lm)/Lm))/a)
def Lfix(q,a):  # principal branch fixed point
    c=C(q,a); return _re(exp(-lambertw(-c)))
def lam(q,L):   return ((1-q)*L+q*log(L))/((1-q)*L+q)
def mult(q,a):  return lam(q,Lfix(q,a))

def schroeder_coeffs(q,a,N=12):
    """Taylor of psi at L: psi(L+x)=x+c2 x^2+...  returns (L,lambda,[c1..cN])."""
    L=Lfix(q,a); lm=lam(q,L)
    ts=taylor(lambda x: f(q,a,L+x)-L, 0, N)   # ts[k] = coeff of x^k
    c=[mpf(0)]*(N+1); c[1]=mpf(1)
    # psi(f(L+x)-L+L) = lm psi(L+x):  sum_k c_k (F(x))^k = lm sum_k c_k x^k
    # solve order by order for c_n
    import mpmath
    F=[ts[k] for k in range(N+1)]  # F(x)=sum_{k>=1} F[k] x^k
    # compute powers of F as coefficient lists
    def polymul(u,v):
        w=[mpf(0)]*(N+1)
        for i,ui in enumerate(u):
            if ui==0: continue
            for j,vj in enumerate(v):
                if i+j<=N and vj!=0: w[i+j]+=ui*vj
        return w
    Fp={1:F[:]}
    for k in range(2,N+1): Fp[k]=polymul(Fp[k-1],F)
    for n in range(2,N+1):
        # coefficient of x^n:  sum_{k=1}^{n} c_k * Fp[k][n] = lm * c_n
        s=sum(c[k]*Fp[k][n] for k in range(1,n))
        c[n]=s/(lm-Fp[n][n])   # Fp[n][n]=lm^n
    return L,lm,c

def psi_series(q,a,N=12):
    L,lm,c=schroeder_coeffs(q,a,N)
    def psi(y):
        x=y-L
        return sum(c[k]*x**k for k in range(1,N+1))
    return L,lm,psi,c

# ---- exact inverse of f: f^{-1}(z) = Phi(z)/Phi(a) ----
def finv(q,a,z): return Phi(q,z)/Phi(q,a)

class Koenigs:
    """Koenigs/Schroeder linearization of f_{q,a} at its principal fixed point L."""
    def __init__(self,q,a,N=26,tol=None):
        self.q,self.a,self.N=q,a,N
        self.L,self.lm,self.c=schroeder_coeffs(q,a,N)
        self.tol = tol if tol is not None else mpf(10)**(-3)
    def ser(self,x):
        return sum(self.c[k]*x**k for k in range(1,self.N+1))
    def serinv(self,w):
        x=w
        for _ in range(80):
            d=sum(k*self.c[k]*x**(k-1) for k in range(1,self.N+1))
            dx=(self.ser(x)-w)/d; x=x-dx
            if abs(dx)<mpf(10)**(-mp.dps-3)*max(1,abs(x)): break
        return x
    def _nsteps(self,y):
        q,a=self.q,self.a; z=y; n=0
        while abs(z-self.L)>self.tol and n<4000:
            z=f(q,a,z); n+=1
        return n,z
    def psi(self,y):
        n,z=self._nsteps(y)
        return self.ser(z-self.L)/self.lm**n
    def psiinv(self,w,n=None):
        q,a=self.q,self.a
        if n is None:
            n=0; ww=w
            while abs(ww)>self.tol and n<4000: ww=ww*self.lm; n+=1
        z=self.L+self.serinv(self.lm**n*w)
        for _ in range(n): z=finv(q,a,z)
        return z
    def T(self,h):
        return self.psiinv(self.lm**h*self.psi(1))
    def u(self,h):   # Koenigs coordinate  ln|psi(T(h))|
        return log(abs(self.lm**h*self.psi(1)))

# ---- generic Koenigs for an arbitrary real analytic g with known g^{-1} ----
class KoenigsGen:
    def __init__(self,g,ginv,L,N=26,tol=None):
        self.g,self.ginv,self.L,self.N=g,ginv,L,N
        ts=taylor(lambda x: g(L+x)-L,0,N); self.lm=ts[1]
        lm=self.lm; c=[mpf(0)]*(N+1); c[1]=mpf(1)
        F=[ts[k] for k in range(N+1)]
        def pm(u,v):
            w=[mpf(0)]*(N+1)
            for i,ui in enumerate(u):
                if ui==0: continue
                for j,vj in enumerate(v):
                    if i+j<=N and vj!=0: w[i+j]+=ui*vj
            return w
        Fp={1:F[:]}
        for k in range(2,N+1): Fp[k]=pm(Fp[k-1],F)
        for n in range(2,N+1):
            c[n]=sum(c[k]*Fp[k][n] for k in range(1,n))/(lm-Fp[n][n])
        self.c=c; self.tol=tol if tol is not None else mpf(10)**(-3)
    ser=Koenigs.ser; serinv=Koenigs.serinv
    def _nsteps(self,y):
        z=y; n=0
        while abs(z-self.L)>self.tol and n<4000: z=self.g(z); n+=1
        return n,z
    psi=Koenigs.psi
    def psiinv(self,w,n=None):
        if n is None:
            n=0; ww=w
            while abs(ww)>self.tol and n<4000: ww=ww*self.lm; n+=1
        z=self.L+self.serinv(self.lm**n*w)
        for _ in range(n): z=self.ginv(z)
        return z
    T=Koenigs.T
def regular_tetration(a,N=26):
    """regular iteration of y->a^y at the lower (attracting) fixed point; a in (1,e^{1/e})."""
    L=findroot(lambda y: a**y-y, mpf(1)+mpf('0.3'))
    return KoenigsGen(lambda y: a**y, lambda z: log(z)/log(a), L, N)
