from mpmath import mp, mpf, findroot, log, exp, atan, tan, pi, diff
mp.dps=30
# Pencil with BOUNDED I_0: Phi0 = atan(ln x) on X=(0,inf), I0=(-pi/2,pi/2); Phi1 = ln x
P0=lambda x: atan(log(x)); P1=lambda x: log(x)
Phi=lambda t,x: (1-t)*P0(x)+t*P1(x)
u=lambda x: P1(x)-P0(x)
def A(t,a,b,g):
    v=Phi(t,a)+Phi(t,b); return findroot(lambda y: Phi(t,y)-v, g)
a=mpf('30'); b=mpf('40')   # Phi0(a)+Phi0(b) approx 1.437+1.545=2.98 > pi/2 -> A_0 UNDEFINED
print("Phi0(a)+Phi0(b) =",mp.nstr(P0(a)+P0(b),8)," pi/2 =",mp.nstr(pi/2,8),
      " -> in I0?", P0(a)+P0(b) < pi/2)
for t in ['0.05','0.3','0.7','1.0']:
    t=mpf(t)
    y=A(t,a,b,mpf('1200'))
    N=u(a)+u(b)-u(y)
    print(" t=",t," y=",mp.nstr(y,12)," N=",mp.nstr(N,8)," (nonzero => not stationary)")
# check Phi0' > 0 : derivative of atan(ln x) = 1/(x(1+ln^2 x)) >0 OK; Phi_t' >0 for t in [0,1]
print("Phi_t' at x=30, t=0.3:", mp.nstr(diff(lambda xx: Phi(mpf('0.3'),xx), mpf(30)),6))
# --- strip-2 conjugacy claim of 6.2 ---
PA=lambda t,x: (1-t)*x+t*log(x)          # Construction A
PB=lambda t,x: -(1-t)/x+t*log(x)         # pencil 2
print("Phi^B_t(x) == -Phi^A_t(1/x)?",
      mp.nstr(PB(mpf('0.37'),mpf('2.9'))+PA(mpf('0.37'),1/mpf('2.9')),3))
def Mgen(P,t,a,b,g): 
    v=b*P(t,a); return findroot(lambda z: P(t,z)-v, g)
t=mpf('0.42'); a=mpf('1.9'); b=mpf('2.6')
mB=Mgen(PB,t,a,b,mpf('3')); mA=Mgen(PA,t,1/a,b,mpf('0.3'))
print("M^B_t(a,b) =",mp.nstr(mB,20)," 1/M^A_t(1/a,b) =",mp.nstr(1/mA,20))
