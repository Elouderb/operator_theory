from mpmath import mp, mpf, quad, exp, log, ln, factorial, power, inf, fabs
mp.dps = 60

# --- 2.1 sophomore's dream
f1 = lambda x: x**x
f2 = lambda x: x**(-x)
I1 = quad(f1,[0,1], method='tanh-sinh'); I2 = quad(f2,[0,1], method='tanh-sinh')
print("int x^x   ", mp.nstr(I1,32))
print("int x^-x  ", mp.nstr(I2,32))

# --- Prop 2.2: d_k = (1/k!) int_0^1 x^{kx} |ln x|^k dx
print("d_k for k=1..9:")
for k in range(1,10):
    g = lambda x,k=k: exp(k*x*log(x))*(-log(x))**k
    dk = quad(g,[0,1], method='tanh-sinh')/factorial(k)
    bd = mpf(k*(k+1))/mpf(2)**(k+2)
    print("  k=%d d_k=%s   1-d_k=%s   bound=%s   ok=%s" % (k, mp.nstr(dk,10), mp.nstr(1-dk,10), mp.nstr(bd,6), (1-dk)<=bd))
