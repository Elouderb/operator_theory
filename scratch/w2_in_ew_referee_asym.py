from mpmath import mp, mpf, log, lambertw, findroot, exp
mp.dps=60
def W2(x):
    y = log(log(x))
    for _ in range(200):
        y = lambertw(log(x)-log(y)).real
    return y
print("%-8s %-18s %-18s %-14s %-14s %-8s"%("log10x","W2","W(lnx)","diff","-LLL/L","ratio"))
for e in [6,12,40,200,2000,10**4,10**5,10**6]:
    x = mpf(10)**e
    y = W2(x); wl = lambertw(log(x)).real
    L=log(x); LL=log(L); LLL=log(LL)
    d = y-wl; pred=-LLL/L
    res = abs(y*exp(y*exp(y))/x-1)
    print("%-8s %-18s %-18s %-14s %-14s %-8s  res=%.1e  1-2/LL=%.4f"%(e,mp.nstr(y,10),mp.nstr(wl,10),mp.nstr(d,6),mp.nstr(pred,6),mp.nstr(d/pred,5),float(res),float(1-2/LL)))
    # three-term expansions
    if e in (200,10**6):
        print("   W2 model LL-LLL+LLL/LL-LLL/L =", mp.nstr(LL-LLL+LLL/LL-LLL/L,10), " actual", mp.nstr(y,10))
        print("   W(L) model LL-LLL+LLL/LL     =", mp.nstr(LL-LLL+LLL/LL,10), " actual", mp.nstr(wl,10))
