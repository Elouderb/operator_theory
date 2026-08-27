#!/usr/bin/env python
"""Card e22b8247 (1): complex fixed points of f_{q,a}(y)=M_q(a,y) for a > a_+(q).

Closed forms used (derived, see research/feasibility_parabolic.md S1):
  Phi_q(x)=(1-q)x+q Log x,  al=(1-q)/q,  Phi_q^{-1}(w) = W(al e^{w/q})/al
  f_{q,a}(y) = (1/al) W(al e^{c y}),   c = Phi_q(a)/q
  fixed points: Log L = C_q(a) L   with C_q(a)=al(a-1)+ln a
              => L_k = -W_k(-C)/C = exp(-W_k(-C)),  k in Z
  multiplier  lam = Phi_q(a)/Phi_q'(L) = L(qC+1-q)/((1-q)L+q)
  branch points of Phi_q^{-1}: w_k = q(-1-ln al) + i q pi (2k+1)   (critical values of Phi_q
    at the critical point x_c=-1/al); in the y-variable of f: y_k = w_k / Phi_q(a).
"""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e as E, im, re, fabs, arg, sqrt

mp.dps = 30

def al(q):       return (1 - q) / q
def Phi(q, x):   return x*log(x) if False else ((1-q)*x + q*log(x))
def C(q, a):     return al(q)*(a-1) + log(a) if q < 1 else log(a)
def a_plus(q):
    if q == 1: return mp.e**(1/mp.e)
    A = al(q); return re(lambertw(A*exp(A + 1/E))/A)
def f(q, a, y):
    if q == 1: return exp(y*log(a))
    A = al(q); c = Phi(q, a)/q
    return lambertw(A*exp(c*y))/A
def Lfix(q, a, k=0):
    return exp(-lambertw(-C(q, a), k))
def lam_closed(q, a, L):
    if q == 1: return L*log(a)
    return L*(q*C(q, a) + 1 - q)/((1-q)*L + q)
def lam_num(q, a, L):        # numerical derivative of the principal-branch f
    h = mpf(10)**(-12)
    return (f(q, a, L+h) - f(q, a, L-h))/(2*h)
def brpt(q, k):              # branch points of Phi_q^{-1} in the w-plane
    A = al(q); return q*(-1-log(A)) + 1j*q*pi*(2*k+1)

print("=== (1a) q=1 sanity: classical a^x fixed points  L = -W(-ln a)/ln a ===")
for a in ['1.4446678610098', '1.5', '2', '2.718281828459045']:
    a = mpf(a); L = Lfix(1, a); Lc = -lambertw(-log(a))/log(a)
    print("  a=%-8s L=%s  |L-(-W/lna)|=%.2e  |f(L)-L|=%.2e  lam=%s |lam|=%.6f"
          % (mp.nstr(a,7), mp.nstr(L,10), float(abs(L-Lc)), float(abs(f(1,a,L)-L)),
             mp.nstr(lam_closed(1,a,L),8), float(abs(lam_closed(1,a,L)))))

print()
print("=== (1b) fixed-point table: q in {0.5,1}, a in {a_+ +0.01, 1.5, 2, e} ===")
print("%-5s %-10s %-12s %-30s %-26s %-9s %-8s" %
      ("q","a","C_q(a)","L (k=0)","lambda","|lambda|","arg lam"))
rows = []
for q in [mpf('0.5'), mpf(1)]:
    ap = a_plus(q)
    for a in [ap + mpf('0.01'), mpf('1.5'), mpf(2), mp.e]:
        Cq = C(q, a); L = Lfix(q, a); lm = lam_closed(q, a, L)
        chk_f = abs(f(q, a, L) - L); chk_l = abs(lm - lam_num(q, a, L))
        rows.append((q, a, Cq, L, lm, chk_f, chk_l))
        print("%-5s %-10s %-12s %-30s %-26s %-9.6f %-8.4f  res(f)=%.1e res(lam)=%.1e"
              % (mp.nstr(q,3), mp.nstr(a,7), mp.nstr(Cq,7), mp.nstr(L,10),
                 mp.nstr(lm,8), float(abs(lm)), float(arg(lm)), float(chk_f), float(chk_l)))
print()
print("  a_+(0.5) = %s ;  a_+(1) = e^{1/e} = %s" % (mp.nstr(a_plus(mpf('0.5')),12), mp.nstr(a_plus(1),12)))
print("  conjugate partner: L_{k=-1} = conj(L_{k=0})?")
for (q,a,Cq,L,lm,_,_) in rows:
    Lm1 = Lfix(q, a, -1)
    print("   q=%s a=%-8s |L_{-1}-conj(L_0)| = %.2e" % (mp.nstr(q,3), mp.nstr(a,6), float(abs(Lm1-mp.conj(L)))))
