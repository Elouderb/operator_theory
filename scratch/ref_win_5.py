import numpy as np, math
# --- D2 diagnosis: grid-quantized knot in tests/monospline ---
n=4000
vs=[(t**3-1.5*t**2+0.5*t, t) for t in (np.arange(n)/n)]
s_ext=min(vs)[1]; print("grid argmin B_3 (n=4000):",s_ext," exact:",(3+math.sqrt(3))/6)
A=0.5
w2g=lambda x: -A*(((x+s_ext)%1.0)-0.5)
w2e=lambda x: -A*(((x+(3+math.sqrt(3))/6)%1.0)-0.5)
print(" w''(0.1) grid=%.7f exact=%.7f  diff=%.3e"%(w2g(0.1),w2e(0.1),w2g(0.1)-w2e(0.1)))
w1g=lambda x: -(A/2)*((( (x+s_ext)%1.0 )**2-((x+s_ext)%1.0)+1/6))
w1e=lambda x: -(A/2)*((( (x+(3+math.sqrt(3))/6)%1.0 )**2-((x+(3+math.sqrt(3))/6)%1.0)+1/6))
print(" w'(0.1) grid=%.7f exact=%.7f  diff=%.3e"%(w1g(0.1),w1e(0.1),w1g(0.1)-w1e(0.1)))
# --- Thm 6.2: is one Dirac really optimal? multi-atom / continuous sigma_0 scan ---
def oscp(s, pts, wts, N=3000, NT=300):
    mu=math.exp(-s); hs=np.arange(N)/N
    V=np.zeros(N)
    for t,wt in zip(pts,wts):
        acc=np.zeros(N)
        for j in range(0,NT):
            tt=t+j
            acc+=np.where(tt>hs, mu**j*(tt-hs), 0.0)
        V+=wt*acc
    V*=mu**(-hs)
    return math.log(V.max()/V.min())
def Delta(s): b=1-math.exp(-s); return math.log(b/s)+s/b-1
rng=np.random.default_rng(0)
for s in (0.25,0.5,1.0,2.0,4.0):
    worst=0.0
    for _ in range(40):
        m=rng.integers(2,5); pts=rng.random(m); wts=rng.random(m)
        worst=max(worst,oscp(s,pts,wts))
    # also uniform sigma_0
    unif=oscp(s,np.arange(60)/60+1/120,np.ones(60))
    print(" s=%.2f Delta=%.8f  worst_random=%.8f  uniform=%.8f  onedirac=%.8f  OK=%s"
          %(s,Delta(s),worst,unif,oscp(s,[0.0],[1.0]),worst<=Delta(s)+1e-6))
# --- Thm 3.3(b): independent LP for fundamental amplitude via nonneg trig poly ---
from scipy.optimize import linprog
def fund_lp(r,A,M,ng=2000):
    # rho(t) = A + sum_{n=1}^{M} (a_n cos + b_n sin);  rho>=0 on grid; maximize |rho_hat(1)|=sqrt(a1^2+b1^2)/2
    ts=np.arange(ng)/ng
    cols=[np.cos(2*np.pi*n*ts) for n in range(1,M+1)]+[np.sin(2*np.pi*n*ts) for n in range(1,M+1)]
    Aub=-np.array(cols).T; b=np.full(ng,A)
    c=np.zeros(2*M); c[0]=-1.0   # maximize a_1
    res=linprog(c,A_ub=Aub,b_ub=b,bounds=[(None,None)]*(2*M),method='highs')
    a1=-res.fun
    return 2*(a1/2)/(2*np.pi)**r   # 2|w_hat(1)| = 2*(|rho_hat(1)|)/(2pi)^r, rho_hat(1)=a1/2
for k in (1,2):
    r=k+1; A=0.5; sup=2*A/(2*np.pi)**r
    for M in (4,8,16,32):
        v=fund_lp(r,A,M); fej=sup*np.cos(np.pi/(M+2))
        print(" k=%d M=%2d LP=%.10e Fejer=%.10e relerr=%.2e   sup=%.10e  cos_window/sup=%.6f"
              %(k,M,v,fej,abs(v-fej)/fej,sup,(A/(2*np.pi)**r)/sup))
