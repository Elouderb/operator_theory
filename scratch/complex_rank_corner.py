"""Card 946b86ef (4): the r=2 corner. Is there a complex path from strip 1 to strip 2?
Strip 1: rank r = 1+q, operation A_q  (r=2 <=> q=1, alpha=0).
Strip 2: rank r = 2+q, operation M_q  (r=2 <=> q=0, alpha=inf).
Claim: A_q extends ANALYTICALLY across q=1, but M_q is only C^1 at q=0 (a q^2 log q term),
so M has no analytic continuation through r=2 in any direction. Hence no common continuation."""
import mpmath as mp
mp.mp.dps = 40
alpha = lambda q: (1 - q) / q
def A(q,a,b):
    al = alpha(q); return mp.lambertw(al*a*b*mp.e**(al*(a+b)))/al
def M(q,a,b):
    al = alpha(q); return mp.lambertw(al*mp.mpf(a)**b*mp.e**(al*a*b))/al

print("== (i) A_q is analytic at q=1: A = ab*e^{alpha s} - alpha*(ab)^2 e^{2 alpha s} + ... ==")
for (a,b) in [(2,3),(2,2),(1.7,4.1)]:
    s,p = a+b, a*b
    print(f"  (a,b)=({a},{b}): A_1 = {mp.nstr(A(mp.mpf(1)+mp.mpf('1e-25'),a,b),20)}  (=ab={p})")
    d = mp.diff(lambda t: A(t,a,b), mp.mpf(1), h=mp.mpf('1e-12'))
    print(f"     dA/dq at q=1 numeric = {mp.nstr(d,15)}   predicted ab(ab-a-b) = {mp.nstr(mp.mpf(p)*(p-s),15)}")
    # Cauchy/DFT Taylor coefficients on |q-1|=R: rapid decay <=> analytic at q=1
    R, N = mp.mpf('0.25'), 64
    vals = [A(1 + R*mp.e**(2j*mp.pi*j/N), a, b) for j in range(N)]
    cs = [sum(vals[j]*mp.e**(-2j*mp.pi*j*n/N) for j in range(N))/(N*R**n) for n in range(6)]
    print(f"     Cauchy Taylor c0..c5 at q=1 (R=0.25): {[mp.nstr(c,10) for c in cs]}")
    rec = sum(cs[n]*mp.mpf('0.1')**n for n in range(6))
    print(f"     reconstruct A(1.1) = {mp.nstr(rec,15)}  vs direct {mp.nstr(A(mp.mpf('1.1'),a,b),15)}")

print("\n== (ii) M_q at q=0 (rank 2 from above): asymptotic M = ab + q(b ln a - ln ab) + O(q^2 ln q) ==")
for (a,b) in [(2,3),(2,2),(1.7,4.1)]:
    p = a*b; pred1 = b*mp.log(a) - mp.log(p)
    print(f"  (a,b)=({a},{b}): predicted dM/dq|_0+ = b ln a - ln(ab) = {mp.nstr(pred1,15)}")
    for q in ['1e-2','1e-3','1e-4','1e-6','1e-8']:
        qq = mp.mpf(q); r1 = (M(qq,a,b) - p)/qq
        print(f"     q={q}: (M-ab)/q = {mp.nstr(r1,15)}   residual/(q ln q) = "
              f"{mp.nstr((r1-pred1)/(qq*mp.log(qq)),12)}")

print("\n== (iii) second derivative of M in q blows up like ln(1/q) => NOT C^2, NOT analytic ==")
a,b = 2,3
for q in ['1e-2','1e-3','1e-4','1e-5','1e-6']:
    qq = mp.mpf(q); h = qq/10
    d2 = (M(qq+h,a,b) - 2*M(qq,a,b) + M(qq-h,a,b))/h**2
    print(f"   q={q}: M''(q) = {mp.nstr(d2,12):>18}   M''/ln(1/q) = {mp.nstr(d2/mp.log(1/qq),10)}"
          f"   M''*q = {mp.nstr(d2*qq,10)}")

print("\n== (iv) the corner is real: one-sided rank derivatives at r=2 disagree off L1 cap L2 ==")
for (a,b) in [(2,2),(2,3),(3,1.5),(mp.mpf(4)**(mp.mpf(1)/3),4),(1.2,6.0)]:
    s,p = mp.mpf(a)+b, mp.mpf(a)*b
    left  = p*(p-s); right = b*mp.log(a)-mp.log(p)
    print(f"   (a,b)=({mp.nstr(mp.mpf(a),8)},{b}): dA/dr|_2- = {mp.nstr(left,12):>16}   "
          f"dM/dr|_2+ = {mp.nstr(right,12):>16}   corner jump = {mp.nstr(right-left,10)}")

print("\n== (v) A's continuation past q=1 is NOT M: compare at equal rank r=2+eps ==")
for (a,b) in [(2,3),(3,1.5)]:
    for eps in ['0.05','0.2','0.5']:
        e = mp.mpf(eps)
        Aq = A(1+e,a,b)       # rank r = 1+q = 2+eps, continuing STRIP 1 past its endpoint
        Mq = M(e,a,b)         # rank r = 2+q = 2+eps, STRIP 2
        print(f"   (a,b)=({a},{b}) r=2+{eps}: A-continuation={mp.nstr(Aq,15):>20}  "
              f"M={mp.nstr(Mq,15):>20}  diff={mp.nstr(Aq-Mq,10)}")
