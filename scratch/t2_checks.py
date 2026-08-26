from mpmath import mp, mpf, log, atanh, mpc
mp.dps=40
def zeta(z): return (1+z*z)/2
def rep(O,z,N=200):
    s=mpf(0); w=z; p=mpf(1)
    for n in range(N):
        s+=p*O(w); p/=2; w=zeta(w)
    return s
O1=lambda z: 2*z/(1-z*z)
O2=lambda z: atanh(z)
D1=lambda z: 2/(1-z)
D2=lambda z: log(2/(1-z))
for z in [mpf('0.3'),mpf('-0.45'),mpf('0.81'),mpf('-0.9'),mpc('0.2','0.5')]:
    print(z, mp.nstr(rep(O1,z)-D1(z),8), mp.nstr(rep(O2,z)-D2(z),8))
# growth check D(zeta^N z) ~ D(-1)*N + c*log N
for D,name in [(D1,'D1'),(D2,'D2')]:
    w=mpf('0.3')
    for N in [10,100,1000]:
        ww=w
        for _ in range(N): ww=zeta(ww)
        print(name,N,mp.nstr(D(ww),10), mp.nstr(D(ww)-N,8) if name=='D1' else '')

# --- revision: backward-iteration identity  D(w) = D(w_N) + sum_{k=1..N} D(-w_k) ---
from mpmath import sqrt as msqrt
def back(w,N):
    ws=[]
    for _ in range(N):
        w=msqrt(2*w-1); ws.append(w)
    return ws
for D,name in [(D1,'D1'),(D2,'D2')]:
    for w in [mpf('0.999'), mpc('0.99','0.005')]:
        N=12; ws=back(w,N)
        lhs=D(w); rhs=D(ws[-1])+sum(D(-x) for x in ws)
        print(name,w,mp.nstr(lhs-rhs,6),'|u_N|=',mp.nstr(abs(1-ws[-1]),4))

# --- revision 3: omega-dictionary check  1-|w|^2 = 4(Re w -1)/|om|^2, om=2/(1-w) ---
for w in [mpc('0.9','0.05'), mpc('0.5','0.4'), mpf('0.999')]:
    om=2/(1-w); lhs=1-abs(w)**2; rhs=4*(om.real-1)/abs(om)**2 if hasattr(om,'real') else 4*(om-1)/abs(om)**2
    print('dict',w,mp.nstr(lhs-rhs,6),'Re om=',mp.nstr(mp.re(om),6))
