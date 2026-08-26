import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp,mpf,K_of,Koenigs,f,finv,Phi,PhiInv,e_q,a_plus,Lfix,mult
from mpmath import log,exp,cos,sin,pi,sqrt,diff
# analytic derivatives of f_{q,a}
def dPhi(q,x): return (1-q)+q/x
def d2Phi(q,x): return -q/x**2
def fp(q,a,y):  return Phi(q,a)/dPhi(q,f(q,a,y))
def fpp(q,a,y):
    z=f(q,a,y); return -Phi(q,a)**2*d2Phi(q,z)/dPhi(q,z)**3
class E(object):
    """Exact-ish eta, eta' via the Schroeder series near L + the telescoping of Lemma 3.0."""
    def __init__(self,q,a,tol=None):
        self.q,self.a=q,a; self.K=K_of(q,a); self.L=self.K.L; self.lm=self.K.lm
        self.c=self.K.c; self.N=self.K.N
        self.tol=tol if tol is not None else mpf(10)**(-4)
    def ser(self,x):  return sum(self.c[k]*x**k for k in range(1,self.N+1))
    def dser(self,x): return sum(k*self.c[k]*x**(k-1) for k in range(1,self.N+1))
    def d2ser(self,x):return sum(k*(k-1)*self.c[k]*x**(k-2) for k in range(2,self.N+1))
    def orbit(self,y):
        q,a=self.q,self.a; z=y; n=0; prod=mpf(1); ds=[]
        while abs(z-self.L)>self.tol and n<6000:
            ds.append((z,prod)); prod*=fp(q,a,z); z=f(q,a,z); n+=1
        return z,prod,ds
    def eta(self,y):
        z,prod,_=self.orbit(y); x=z-self.L
        return (self.ser(x)/self.dser(x))/prod
    def etap(self,y):
        q,a=self.q,self.a; z,prod,ds=self.orbit(y); x=z-self.L
        s,dsv,d2=self.ser(x),self.dser(x),self.d2ser(x)
        etaN=s/dsv; etapN=1-s*d2/dsv**2
        tot=etapN
        for (w,pr) in reversed(ds):   # eta'(y_n) = eta'(y_{n+1}) - delta_n,  delta_n=(f''/f')(y_n)eta(y_n)
            etw=(s/dsv)*pr/prod        # eta(y_n) = eta(y)*(f^n)'(y), eta(y)=(s/dsv)/prod
            tot=tot-(fpp(q,a,w)/fp(q,a,w))*etw
        return tot
    def psi(self,y):  return self.K.psi(y)
