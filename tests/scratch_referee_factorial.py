"""Adversarial referee numerics for theorems/deformed_factorial.md.
Run: /home/ethos/Math/operator_theory/.venv/bin/python tests/scratch_referee_factorial.py
"""
import mpmath as mp
mp.mp.dps = 40

def alpha(q): return (1-q)/q
def kappa(q): return q/(1-q)
def Phi(q, x): return (1-q)*x + q*mp.log(x)
def Phiinv(q, s):
    a = alpha(q)
    return mp.lambertw(a*mp.e**(s/q))/a
def eq(q): return Phiinv(q, 0)
def T(x): return x*(x+1)/2
def G(q, x): return (1-q)*T(x) + q*mp.log(mp.gamma(x+1))
def F(q, x): return Phiinv(q, G(q, x))
def Aq(q, a, b): return Phiinv(q, Phi(q,a)+Phi(q,b))
def fq(q, x): return (1-q)*x*(x-1)/2 + q*mp.log(mp.gamma(x))

QS = [mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.9')]

def hdr(s): print("\n=== %s ===" % s)

# R1: recurrence, normalization, folds, F(1)=1, F(3)=6
hdr("R1 recurrence / normalization / folds")
for q in QS:
    err = max(abs(F(q,x+1)-Aq(q,F(q,x),x+1)) for x in
              [mp.mpf('-0.9'), mp.mpf('-0.5'), mp.mpf(0), mp.mpf('0.3'), mp.mpf(2), mp.mpf('7.25')])
    fold = mp.mpf(0)
    y = eq(q)
    for k in range(1, 8): y = Aq(q, y, k)
    print("q=%s  |R err|=%.3e  F(0)-e_q=%.3e  F(1)-1=%.3e  F(3)-6=%.3e  fold7-F(7)=%.3e"
          % (q, float(err), float(F(q,0)-eq(q)), float(F(q,1)-1), float(F(q,3)-6), float(y-F(q,7))))

# R2: deformed Gauss limit (Thm F) and the p=1 wrong limit (Rem 3.4)
hdr("R2 Gauss limit p=2 vs p=1")
def f2n(q, x, n):
    s = sum(Phi(q,mp.mpf(k)) for k in range(1,n))
    s -= sum(Phi(q,x+k) for k in range(0,n))
    s += x*Phi(q,mp.mpf(n)) + x*(x-1)/2*(Phi(q,mp.mpf(n+1))-Phi(q,mp.mpf(n)))
    return s
def f1n(q, x, n):
    s = sum(Phi(q,mp.mpf(k)) for k in range(1,n))
    s -= sum(Phi(q,x+k) for k in range(0,n))
    s += x*Phi(q,mp.mpf(n))
    return s
for q in QS:
    for x in [mp.mpf('0.7'), mp.mpf('2.5'), mp.mpf('4.1')]:
        n = 4000
        print("q=%s x=%s  f2n-f_q=%.3e   f1n-q*lnG(x)=%.3e"
              % (q, x, float(f2n(q,x,n)-fq(q,x)), float(f1n(q,x,n)-q*mp.log(mp.gamma(x)))))

# R3: Prop G window sharpness
hdr("R3 Prop G: F''=(1-q)+q psi'(x)-4pi^2 eps cos 2pi x")
def Fpp(q, eps, x): return (1-q)+q*mp.polygamma(1,x)-4*mp.pi**2*eps*mp.cos(2*mp.pi*x)
for q in QS:
    thr = (1-q)/(4*mp.pi**2)
    for lab, eps in [("0.5*thr", thr/2), ("0.999*thr", thr*mp.mpf('0.999')),
                     ("thr (endpoint)", thr), ("1.001*thr", thr*mp.mpf('1.001'))]:
        m = min(Fpp(q,eps,mp.mpf(k)/8) for k in range(1,8*400))
        mlarge = Fpp(q,eps,mp.mpf(2000))
        print("q=%s eps=%-14s min_{(0,50)}F''=%+.6f   F''(2000)=%+.3e" % (q,lab,float(m),float(mlarge)))

# R4: Theorem S -- exact form, two-sided bound, asymptotics
hdr("R4 Theorem S")
def Sq(q,x):
    k = kappa(q)
    return T(x) + k*((x-mp.mpf(3)/2)*mp.log(x) - x + mp.log(8*mp.pi)/2)
def mu(x): return mp.log(mp.gamma(x+1)) - (x+mp.mpf(1)/2)*mp.log(x) + x - mp.log(2*mp.pi)/2
for q in QS:
    k = kappa(q)
    print("-- q=%s kappa=%s" % (q,mp.nstr(k,6)))
    for x in [mp.mpf(3), mp.mpf(10), mp.mpf(100), mp.mpf(1000), mp.mpf(20), mp.mpf(200),
              mp.mpf(2000), mp.mpf(20000)]:
        y = F(q,x); R = y - Sq(q,x)
        Rexact = k*(mu(x) - mp.log(2*y/x**2))
        lo = -k*(1+2*k*mp.log(x))/x
        hi = -k*(mp.mpf(11)/(12*x) - 1/(2*x**2))
        asy = -2*k**2*mp.log(x)/x - k*(mp.mpf(11)/12 - 2*k)/x
        ok = (lo <= R <= hi)
        print("  x=%-7s R=%+.6e  |R-exact|=%.2e  lo=%+.4e hi=%+.4e  bound_ok=%s  asy=%+.4e  0<mu<1/12x:%s"
              % (x, float(R), float(abs(R-Rexact)), float(lo), float(hi), ok,
                 float(asy), bool(0 < mu(x) < 1/(12*x))))

# R5: Prop H.4 witness, Prop H.3(b') exact constant, Prop 2.2(4),(5)
hdr("R5 Prop H / H.3 / H.4")
def delta(q,x): return -q*mp.polygamma(2,x)
for q in [mp.mpf('0.25'), mp.mpf('0.9')]:
    for Tv in [mp.mpf('0.5'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(100)]:
        epsT = q/(8*mp.pi**3*(Tv+1)**2)
        f3 = lambda x: -delta(q,x) + 8*mp.pi**3*epsT*mp.sin(2*mp.pi*x)
        m = max(f3(Tv + mp.mpf(j)/2000) for j in range(0,2001))
        osc = 8*mp.pi**2*epsT
        # H.3(b') exact period decrement
        dec = q*(mp.polygamma(1,Tv) - mp.polygamma(1,Tv+1))
        print("q=%s T=%-6s max f'''on[T,T+1]=%+.3e (<=0?%s) osc p''=%.4e  q/pi(T+1)^2=%.4e  dec-q/T^2=%.2e  q/T^2=%.4e"
              % (q,Tv,float(m), bool(m<=0), float(osc), float(q/(mp.pi*(Tv+1)**2)),
                 float(dec - q/Tv**2), float(q/Tv**2)))
    # Lemma 2.2(4) bounds
    for x in [mp.mpf('0.5'), mp.mpf('1.5'), mp.mpf(5), mp.mpf(50)]:
        d = delta(q,x)
        s = "q/x^2<=delta: %s" % bool(q/x**2 <= d)
        if x > 1: s += "  delta<=q/(x-1)^2: %s" % bool(d <= q/(x-1)**2)
        print("   q=%s x=%s delta=%.6e  %s" % (q,x,float(d),s))

# R6: Prop 1.4 phi, Prop 1.3 sandwich
hdr("R6 phi zeros / sandwich")
def phi(x): return mp.log(mp.gamma(x+1)) - mp.log(x) - mp.log(x+1) + mp.log(2)
print("phi(1)=%.2e phi(3)=%.2e" % (float(phi(1)), float(phi(3))))
print("phi''>0 on grid:", all(mp.polygamma(1,x+1)+1/x**2+1/(x+1)**2 > 0
      for x in [mp.mpf(j)/20 for j in range(1,2001)]))
bad = [float(x) for x in [mp.mpf(j)/50 for j in range(1,1500)]
       if (phi(x) < 0) != (1 < x < 3)]
print("sign disagreements with (1,3):", bad[:10], "count", len(bad))
viol = []
for q in QS:
    for j in range(-95, 1200):
        x = mp.mpf(j)/100
        if x <= -1: continue
        y = F(q,x); lo=min(T(x),mp.gamma(x+1)); hi=max(T(x),mp.gamma(x+1))
        if not (lo - mp.mpf('1e-30') <= y <= hi + mp.mpf('1e-30')): viol.append((float(q),float(x)))
print("sandwich violations:", viol[:5], "count", len(viol))

# R7: Prop G(6) sign change, and the T+1/4 / T+3/4 claim for non-integer T
hdr("R7 Prop G(6)")
for q in [mp.mpf('0.25')]:
    for eps_frac in [mp.mpf('0.5')]:
        eps = eps_frac*(1-q)/(4*mp.pi**2)
        Tmin = 1 + mp.sqrt(q/(8*mp.pi**3*eps))
        print("q=%s eps=%.4e  T_min=%.4f" % (q,float(eps),float(Tmin)))
        for Tv in [Tmin*mp.mpf('1.01'), mp.mpf(20), mp.mpf('20.5'), mp.mpf('20.75')]:
            a = -delta(q,Tv+mp.mpf(1)/4) + 8*mp.pi**3*eps*mp.sin(2*mp.pi*(Tv+mp.mpf(1)/4))
            b = -delta(q,Tv+mp.mpf(3)/4) + 8*mp.pi**3*eps*mp.sin(2*mp.pi*(Tv+mp.mpf(3)/4))
            vals = [-delta(q,Tv+mp.mpf(j)/500) + 8*mp.pi**3*eps*mp.sin(2*mp.pi*(Tv+mp.mpf(j)/500))
                    for j in range(0,501)]
            print("   T=%-8s F'''(T+1/4)=%+.4e F'''(T+3/4)=%+.4e  claim(>0>): %s   actual sign change: %s"
                  % (Tv, float(a), float(b), bool(a>0>b), bool(max(vals)>0>min(vals))))

# R8: Rem G.2 numeric claim; Prop 1.2(4) interior minimum; Prop 1.5
hdr("R8 Rem G.2 / interior min / Prop 1.5")
q = mp.mpf('0.4'); eps = (1-q)/(8*mp.pi**2)
m = min(Fpp(q,eps,mp.mpf(j)/1000) for j in range(1,100001))
print("Rem G.2: q=0.4 eps=(1-q)/8pi^2 -> min_{(0,100)}F'' = %.6f  (file says 0.304)" % float(m))
def Gp(q,x): return (1-q)*(x+mp.mpf(1)/2) + q*mp.digamma(x+1)
for q in [mp.mpf('0.4'), mp.mpf('0.5'), mp.mpf('0.9'), mp.mpf('0.99')]:
    try:
        r = mp.findroot(lambda x: Gp(q,x), mp.mpf('0.4'))
        print("  q=%s: G_q' vanishes at x=%s  (Gamma's min at 0.46163)" % (q, mp.nstr(r,8)))
    except Exception as e:
        print("  q=%s: no root near 0.46 (%s)" % (q,e))
print("  smallest q with a root in (-1,1):",
      [float(q) for q in [mp.mpf(j)/100 for j in range(30,100)]
       if Gp(q,mp.mpf('0.4616'))<0][:3])
for q in [mp.mpf('1e-3'), mp.mpf('1e-4')]:
    k = kappa(q); x = mp.mpf('-0.5')
    print("  Prop1.5(3) q=%s: F_q(-1/2)=%.6e  Gamma(1/2)e^{T/k}=%.6e" %
          (q, float(F(q,x)), float(mp.gamma(mp.mpf('0.5'))*mp.e**(T(x)/k))))
for q in [mp.mpf('1e-3')]:
    k = kappa(q)
    for x in [mp.mpf(2), mp.mpf(5)]:
        print("  Prop1.5(2) q=%s x=%s: |F-T|=%.3e  bound k|lnT-lnG|=%.3e" %
              (q,x,float(abs(F(q,x)-T(x))), float(k*abs(mp.log(T(x))-mp.log(mp.gamma(x+1))))))
for q in [1-mp.mpf('1e-3')]:
    k = kappa(q)
    for x in [mp.mpf('-0.5'), mp.mpf(2), mp.mpf(5)]:
        print("  Prop1.5(1) q=%s x=%s: |lnF-lnG|=%.3e  bound |G-T|/k=%.3e" %
              (mp.nstr(q,6),x,float(abs(mp.log(F(q,x))-mp.log(mp.gamma(x+1)))),
               float(abs(mp.gamma(x+1)-T(x))/k)))
