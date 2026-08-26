"""Adversarial referee checks for theorems/no_go.md.  Scratch only."""
from mpmath import mp, mpf, log, exp, sin, pi, findroot, fabs, nstr
mp.dps = 60

# ---------- Construction A ----------
def PhiA(q, x): return (1-q)*x + q*log(x)
def invPhiA(q, s, guess):
    return findroot(lambda x: PhiA(q, x) - s, guess)

def A_q(q, a, b):
    if q == 1: return a*b
    s = PhiA(q,a)+PhiA(q,b)
    return invPhiA(q, s, a*b if q>0.5 else a+b)
def M_q(q, a, b):
    if q == 0: return a*b
    s = b*PhiA(q,a)
    return invPhiA(q, s, a**b if q>0.5 else a*b)

print("=== CHECK 1: Cor 3.4 formula at the FAR end of the second strip (t=1^-) ===")
print("claim: d/dt M_t(a,b)|_{t=1^-} = a^b [ b u1(a) - u1(a^b) ],  u1 = ln x - x  for Constr.A")
u1 = lambda x: log(x)-x
for (a,b) in [(mpf(2),mpf(3)),(mpf('1.5'),mpf(5)),(mpf('0.7'),mpf('2.2'))]:
    h = mpf('1e-25')
    num = (M_q(1-h,a,b) - a**b)/(-h)
    closed = a**b*(b*u1(a)-u1(a**b))
    simplified = a**b*(a**b - a*b)      # my simplification
    print(f"  a={a} b={b}: FD={nstr(num,20)}  closed={nstr(closed,20)}  a^b(a^b-ab)={nstr(simplified,20)}")

print()
print("=== CHECK 2: Example 6.2 (infinite clock) ===")
# Psi_t = Phi^A_{t^2};  clock theta(s)=sqrt(s) => composite = Phi^A_s
# v0 = d/dt Psi_t|_0 = 0 ; but composite right tangent = R = (b-1)ln a - ln b
a,b = mpf(2), mpf(3)
h = mpf('1e-25')
v0_num = (PhiA(h**2, a) - a)/h          # d/dt of Psi_t at t=0
print("  d/dt Psi_t(a)|_{t=0} (should be 0):", nstr(v0_num, 10))
print("  right tangent of composite in s:", nstr((M_q(h,a,b)-a*b)/h, 20),
      " vs R =", nstr((b-1)*log(a)-log(b), 20))

print()
print("=== CHECK 3: explicit counterexample to Thm 1 in the Remark(a) setting ===")
# pdot(a,b) = a*s(b), s(b)=sin(2 pi b) (1-periodic, zero at integers)
# v0(x) = D x + s(x)   (any D; take D=0)   => Rtilde(a,b) = b s(a) + a s(b) - s(ab)
# u(x)  = s(x)/x                            => L_u(a,b) = b s(a) + a s(b) - s(ab)
s = lambda x: sin(2*pi*x)
D = mpf('0.37')
v0 = lambda x: D*x + s(x)
pdot = lambda a,b: a*s(b)
u  = lambda x: s(x)/x
def Rtilde(a,b): return b*v0(a) - v0(a*b) + pdot(a,b)
def L_u(a,b):    return a*b*(u(a)+u(b)-u(a*b))
maxerr = mpf(0)
for aa in ['0.3','0.75','1.4','2.0','2.5','3.9']:
    for bb in ['0.2','0.5','1.25','2.7','3.0','4.6']:
        A_,B_ = mpf(aa), mpf(bb)
        e = fabs(L_u(A_,B_) - Rtilde(A_,B_))
        maxerr = max(maxerr, e)
print("  max |L_u - Rtilde| over grid:", nstr(maxerr, 5))
print("  sample nonzero common tangent T(0.5,0.5) =", nstr(Rtilde(mpf('0.5'),mpf('0.5')), 20))
print("  T(a,1) (must vanish):", nstr(Rtilde(mpf('2.3'),mpf(1)),5), nstr(L_u(mpf('2.3'),mpf(1)),5))
print("  u continuous? u(1)=", nstr(u(mpf(1)),5), "  v0 continuous, v0 != D x since s!=0")

print()
print("=== CHECK 4: is Rtilde of the plain form b w(a) - w(ab) for some w? (i.e. did we really need pdot) ===")
# plain R_w always vanishes at b=1; Rtilde also does. Test the a=1 slice:
print("  Rtilde(1,b) for b=0.5,1.5,2.5:", [nstr(Rtilde(mpf(1),mpf(x)),8) for x in ['0.5','1.5','2.5']])
print("  (=0 means v0(b)=Db+pdot(1,b) constraint satisfied)")

print()
print("=== CHECK 5: sin^2 clock second-order coefficient ===")
q = lambda t: sin(pi*t/2)**2
for hh in ['1e-6','1e-10']:
    H = mpf(hh)
    print(f"  h={hh}: 1-q(1-h) = {nstr(1-q(1-H),12)}   (pi h/2)^2 = {nstr((pi*H/2)**2,12)}")
    print(f"          q(h)     = {nstr(q(H),12)}")

print()
print("=== CHECK 6: Remark 1.6 fails for E=C(K), K a compact rectangle off the lines a=1,b=1 ===")
# K = [1.9,3.1]^2 ;  K*K = [3.61,9.61]  is DISJOINT from [1.9,3.1].
# u == 1 (constant);  v(x)=x on [1.9,3.1],  v(x)=0 on [3.61,9.61].
u2 = lambda x: mpf(1)
def v2(x):
    if x <= mpf('3.2'): return x
    return mpf(0)
Lu = lambda a,b: a*b*(u2(a)+u2(b)-u2(a*b))
Rv = lambda a,b: b*v2(a) - v2(a*b)
bad = mpf(0)
for aa in ['1.9','2.0','2.5','3.0','3.1']:
    for bb in ['1.9','2.2','2.7','3.1']:
        A_,B_ = mpf(aa), mpf(bb)
        bad = max(bad, fabs(Lu(A_,B_)-Rv(A_,B_)))
print("  max |L_u - R_v| on K:", nstr(bad,5), " (lambda=mu=1)")
print("  common tangent T(2,3) =", nstr(Lu(mpf(2),mpf(3)),8), "= a*b  -> NONZERO on K")
print("  but off K, at b=1:  L_u(2,1) =", nstr(Lu(mpf(2),mpf(1)),8), " R_v(2,1) =", nstr(Rv(mpf(2),mpf(1)),8))
