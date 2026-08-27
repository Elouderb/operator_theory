"""Verify Theorem 6.2 / 6.2' ingredients for the Theorem-2 solution Phi_star (float64, cancellation-free)."""
import numpy as np, math
c = np.load('scratch/rig_rev_coeffs.npy'); N = len(c); J = np.arange(N)
def D(z):   return float(np.sum(c * z**(2*J))) + z
def D1(z):  return float(np.sum(2*J[1:]*c[1:] * z**(2*J[1:]-1))) + 1.0
def D2(z):  return float(np.sum(2*J[1:]*(2*J[1:]-1)*c[1:] * z**(2*J[1:]-2)))
def Th(x):  return D(1-2/x)
def Th1(x): return D1(1-2/x)*2/x**2
def Th2(x): return D2(1-2/x)*4/x**4 - D1(1-2/x)*4/x**3
print("Phi_star(1) = D(-1) = %.12e     Phi_star'(1) = %.6f" % (Th(1.0), Th1(1.0)))
res = max(abs(Th(a) + Th(a/(a-1)) - Th(a*a/(a-1))) for a in [1.05+0.05*i for i in range(200)])
print("(F1) worst residual for Phi_star, a in [1.05,11]: %.3e" % res)
xs = [1.0 + 0.01*i for i in range(1, 300)] + [4.0*1.15**i for i in range(40)]
C1 = max(x*x*abs(Th1(x)) for x in xs); C2 = max(x**3*abs(Th2(x)) for x in xs)
print("C1 = sup x^2|Theta'| = %.6f     C2 = sup x^3|Theta''| = %.6f   (x>=1)" % (C1, C2))
print("   -> eps < 4/(5(C1+C2)) = %.6f   for W_t>0 on [1,inf)" % (4/(5*(C1+C2))))
print("   -> eps < 4/C1 = %.4f  for Phi_t'>0 on [1,inf);  ||Theta||_inf on [1,inf) = %.6f"
      % (4/C1, max(abs(Th(x)) for x in xs)))
# Theta not in span{x, ln x}: odd Taylor data of D is e_1, of 2/(1-z) is (2,2,..), of ln(2/(1-z)) is (1,1/3,1/5,..)
print("odd data check: A*2 + B/(2k+1) = 0 for k=1,2 forces A=B=0  -> Phi_star not in span ")
