from mpmath import mp, mpf, findroot, log, exp, sin, cos, pi, lambertw
mp.dps=40
# 1. a* root of a + a^a = 1
f=lambda a: a+a**a-1
a=findroot(f, mpf('0.3036591270299660'))
print("a* =", mp.nstr(a,25))
print("b*=1-a* =", mp.nstr(1-a,25), " (a*)^a* =", mp.nstr(a**a,25))
b=a**a
print("a*b* =", mp.nstr(a*b,20), " a*/b* =", mp.nstr(a/b,20))
# phi convexity check
phi=lambda x: x*log(x)-log(1-x)
print("phi(a*)=",mp.nstr(phi(a),5))
# 2. theta* root of theta = 2.7 sin theta
g=lambda th: th-mpf('2.7')*sin(th)
th=findroot(g, mpf('2.19'))
print("theta* =", mp.nstr(th,25))
om=pi/log(2); eps=mpf('0.9')/om
print("omega =",mp.nstr(om,14)," eps =",mp.nstr(eps,14)," eps*om^2 =",mp.nstr(eps*om**2,10))
print("2^(1-th/pi) =", mp.nstr(2**(1-th/pi),16))
print("2^(1+th/pi) =", mp.nstr(2**(1+th/pi),16))
