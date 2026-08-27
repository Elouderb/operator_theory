"""T2: geometry of (F1) on the imaginary axis and the backward-orbit drift of alpha."""
from mpmath import mp, mpf, mpc, sqrt, im, re, pi
mp.dps = 30
def roots(x):
    d = sqrt(x*x - 4*x)
    return (x+d)/2, (x-d)/2           # alpha (large), beta (near 1)
print("x=iy: the three points x, iota(x)=x/(x-1), C(x)=x^2/(x-1)")
for y in [10, 100, 1000]:
    x = mpc(0, y); io = x/(x-1); C = x*x/(x-1)
    print("  y=%-6d  iota=%s   C-x-1=%s" % (y, mp.nstr(io, 8), mp.nstr(C-x-1, 6)))
print("\nbackward orbit x_{k+1}=alpha(x_k) from x_0=X+iy : total imaginary drift until Re<=0")
for y in [1, 5, 20, 100]:
    for X in [50, 500, 5000]:
        x = mpc(X, y); k = 0
        while re(x) > 0 and k < 200000:
            a, b = roots(x)
            x = a if abs(a-(x-1)) < abs(b-(x-1)) else b
            k += 1
        print("  y=%-5d X=%-6d  steps=%-7d  Im drift=%+.6f  final Re=%+.4f" % (y, X, k, float(im(x)-y), float(re(x))))
print("\nPhi_0(x)=e^{2 pi i x}: |Phi_0| on R = 1 ; h(pi/2)=2pi ; exact 1-periodicity")
print("  defect of the true cocycle: Phi_0(alpha(x))+Phi_0(beta(x))-Phi_0(x), x=X+iy")
for (X, y) in [(100, 0), (100, 5), (1000, 5)]:
    x = mpc(X, y); a, b = roots(x); a, b = (a, b) if abs(a-(x-1)) < abs(b-(x-1)) else (b, a)
    f = lambda z: mp.e**(2j*pi*z)
    print("   x=%s  defect/|Phi_0(x)| = %.6g" % (mp.nstr(x,6), float(abs(f(a)+f(b)-f(x))/abs(f(x)))))
