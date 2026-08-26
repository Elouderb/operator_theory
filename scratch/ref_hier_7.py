from mpmath import mp, mpf, zeta, log, diff, binomial, cos, pi, factorial
import sympy as sp
mp.dps = 25
u,xs,ts=sp.symbols('u x t')
def signser(k,j,x):
    # sum_{N>=0} binom(N,k-1)(x+N)^{-j} via binom(N,k-1)=poly in u=x+N
    poly=sp.expand(sp.prod([(u-x-i) for i in range(0,k-1)])/sp.factorial(k-1)) if k>=2 else sp.Integer(1)
    P=sp.Poly(poly,u); tot=mp.mpf(0)
    for r in range(P.degree()+1):
        c=P.coeff_monomial(u**r)
        if c==0: continue
        cc=mp.mpf(sp.lambdify(xs,c,'mpmath')(x)) if c.free_symbols else mp.mpf(float(c))
        tot+= cc*zeta(j-r, x)
    return (-1)**(k+j+1)*factorial(j-1)*tot
# sanity: compare with direct truncated sum
for (k,j,x) in [(2,3,mpf('0.5')),(3,4,mpf('2')),(3,5,mpf('10')),(4,5,mpf('1.3'))]:
    direct=sum(binomial(N,k-1)*(x+N)**(-mpf(j)) for N in range(0,4000))
    direct=(-1)**(k+j+1)*factorial(j-1)*direct
    print("sanity",k,j,x, mp.nstr(signser(k,j,x),12), mp.nstr(direct,12))
q=mpf('0.5')
print("--- Theorem B(3): global k-convexity at/above the window endpoint ---")
for k in [1,2,3]:
    em=(1-q)/(2*pi)**(k+1)
    for lab,mult in [("1.0x",mpf(1)),("1.5x",mpf('1.5')),("2.0x",mpf(2))]:
        eps=em*mult
        vals=[(mpf(i)/mpf(40), (1-q)+q*signser(k,k+1,mpf(i)/mpf(40))+eps*(2*pi)**(k+1)*cos(2*pi*mpf(i)/mpf(40)+(k+1)*pi/2)) for i in range(1,801)]
        mn=min(vals,key=lambda p:p[1])
        print(f"  k={k} eps={lab} min_(0.025,20] F^(k+1)={mp.nstr(mn[1],8)} at x={mp.nstr(mn[0],5)} {'OK' if mn[1]>0 else 'VIOLATION'}")
    for X in [mpf(100),mpf('100.25'),mpf(1000),mpf('1000.25')]:
        v=(1-q)+q*signser(k,k+1,X)+em*(2*pi)**(k+1)*cos(2*pi*X+(k+1)*pi/2)
        print(f"     k={k} endpoint F^(k+1)({X})={mp.nstr(v,8)}")
