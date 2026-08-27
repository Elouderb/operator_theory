from mpmath import mp, mpf, log, exp, sqrt, findroot
mp.dps = 30

# ---- Family II bump ----
def Th_B(x):
    x = mpf(x)
    z = (x - mpf('0.5'))/mpf('0.3')
    if z*z >= 1: return mpf(0)
    return exp(1 - 1/(1-z*z))
def dTh_B(x, h=mpf('1e-8')):  # analytic derivative
    x = mpf(x); z = (x-mpf('0.5'))/mpf('0.3')
    if z*z >= 1: return mpf(0)
    g = 1-z*z
    # Th = exp(1-1/g); d/dx = Th * (-1/g^2)*dg/dx * (-1) ... careful
    # d/dx [1-1/g] = (1/g^2) * dg/dx ; dg/dx = -2z/0.3
    return Th_B(x) * (1/g**2) * (-2*z/mpf('0.3'))
def d2Th_B(x):
    x = mpf(x); z = (x-mpf('0.5'))/mpf('0.3')
    if z*z >= 1: return mpf(0)
    g = 1-z*z; c = mpf('0.3')
    p = (1/g**2)*(-2*z/c)                  # (ln Th)'
    dg = -2*z/c
    dp = (-2/g**3)*dg*dg + (1/g**2)*(-2/(c*c))
    return Th_B(x)*(p*p + dp)

# ---- Construction A pieces ----
def Phi_q(x,q): return (1-q)*x + q*log(x)
def dPhi_q(x,q): return (1-q) + q/x
def d2Phi_q(x,q): return -q/x**2
def u0(x): return log(x)-x
def du0(x): return 1/x-1
def d2u0(x): return -1/x**2

# ---- path Phi_t = Phi_q + lam*Theta, u_t = u0 + mu*Theta ----
def make(Theta,dTheta,d2Theta,lam,dlam):
    def Phi(x,t): return Phi_q(x,t) + lam(t)*Theta(x)
    def dPhi(x,t): return dPhi_q(x,t) + lam(t)*dTheta(x)
    def d2Phi(x,t): return d2Phi_q(x,t) + lam(t)*d2Theta(x)
    def u(x,t): return u0(x) + dlam(t)*Theta(x)
    def du(x,t): return du0(x) + dlam(t)*dTheta(x)
    def d2u(x,t): return d2u0(x) + dlam(t)*d2Theta(x)
    def W(x,t): return du(x,t)*d2Phi(x,t) - d2u(x,t)*dPhi(x,t)
    def omega(x,t): return du(x,t)/dPhi(x,t)
    return dict(Phi=Phi,dPhi=dPhi,d2Phi=d2Phi,u=u,du=du,d2u=d2u,W=W,omega=omega)

def Ainv(Phi,val,t,guess):
    return findroot(lambda y: Phi(y,t)-val, guess)

def N_of(P,a,b,t):
    Phi=P['Phi']; s=Phi(a,t)+Phi(b,t)
    g = a+b if a+b>mpf('0.05') else mpf('0.05')
    y = Ainv(Phi,s,t,g)
    return P['u'](a,t)+P['u'](b,t)-P['u'](y,t), y
