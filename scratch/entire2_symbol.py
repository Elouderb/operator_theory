r"""Symbol of the descent operator: lambda(s) = (e^{-s}-1+s)/s.
 - lambda(s)=1  <=>  e^{-s}=1  <=>  s in 2*pi*i*Z\{0}
 - on the imaginary axis: |lambda(i th)|^2 = 1 - 2 sin(th)/th + (2-2cos th)/th^2
 - on the negative real axis s=-u: |lambda| = g(u) = (e^u-1-u)/u  (the majorant constant)
 - resolvent symbol 1/(1-lambda(s)) = s/(1-e^{-s}) : poles exactly at 2*pi*i*k, k != 0.
"""
from mpmath import mp, mpf, exp, sin, cos, sqrt, findroot, pi, e
mp.dps = 30
h2 = lambda th: 1 - 2*sin(th)/th + (2-2*cos(th))/th**2
print("theta   |lambda(i theta)|")
for th in [mpf('0.5'),1,2,mpf('2.33'),3,mpf('4.712'),2*pi,7,3*pi,4*pi]:
    print("  %-9.5f  %.10f" % (float(th), float(sqrt(h2(mpf(th))))))
th1 = findroot(lambda t: t*sin(t)+cos(t)-1, mpf('2.33'))
print("theta_1 (root of th*sin th + cos th = 1, |lambda|=1) = %s" % mp.nstr(th1, 15))
print("check |lambda(i*2pi)| = %.15f  (exactly 1)" % float(sqrt(h2(2*pi))))
tstar = findroot(lambda t: e**t-1-2*t, mpf('1.25'))
print("tau*  = %s ;  g(tau*) = %.12f" % (mp.nstr(tstar,15), float((e**tstar-1-tstar)/tstar)))
print("g(2pi) = (e^{2pi}-1-2pi)/(2pi) = %.6f   (majorant blow-up at tau=2pi)" % float((e**(2*pi)-1-2*pi)/(2*pi)))
print("theta_1/tau* = %.4f ;  2pi/tau* = %.4f" % (float(th1/tstar), float(2*pi/tstar)))
