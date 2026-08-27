"""Referee fix 3/6: indicators h(theta) = limsup log|F(r e^{i theta})|/r for
F = e^{2 pi i x} (h(pi/2) = -2pi !) and F = cos(2 pi x) (h(+-pi/2) = +2pi)."""
from mpmath import mp, mpf, mpc, cos, exp, pi, log, sin
mp.dps = 30
def h(F, th, r):
    return log(abs(F(mpc(r*float(cos(th)), r*float(sin(th))))))/r
E  = lambda z: exp(2j*pi*z)
CO = lambda z: cos(2*pi*z)
print("theta        h_{e^{2 pi i x}}(theta)      h_{cos(2 pi x)}(theta)     (r = 200)")
for name, th in [("0", mpf(0)), ("pi/2", pi/2), ("-pi/2", -pi/2), ("pi", pi)]:
    print("  %-8s   %+16.6f            %+16.6f" % (name, float(h(E, th, 200)), float(h(CO, th, 200))))
print("  2*pi = %.6f ;  |cos(2 pi x)| <= 1 on R ; cos(2 pi (x-1)) = cos(2 pi x) exactly" % float(2*pi))
