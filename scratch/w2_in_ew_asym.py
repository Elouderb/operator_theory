from mpmath import mp, mpf, log, findroot, lambertw, exp
mp.dps=40
def W2(x):
    # solve y*e^y = ln x - ln y  by fixed point y = W(ln x - ln y)
    y=mpf('1.0')
    for _ in range(400):
        y=lambertw(log(x)-log(y)).real
    return y
for X in ['1e6','1e12','1e40','1e200']:
    x=mpf(X); y=W2(x); L=log(x)
    print(X,"W2=",mp.nstr(y,10),"lnlnx=",mp.nstr(log(L),8),"W(lnx)=",mp.nstr(lambertw(L).real,10),
          "diff=",mp.nstr(y-lambertw(L).real,6),"pred=",mp.nstr(-log(log(L))/L,6),
          "resid=",mp.nstr(y*exp(y*exp(y))/x-1,5))
