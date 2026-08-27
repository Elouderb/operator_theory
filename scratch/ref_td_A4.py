import mpmath as mp
mp.mp.dps=40
def t(n,x):
    y=mp.mpf(1)
    for _ in range(n): y=x**y
    return y
for n in [2,3,4]:
    for m in [1,2,3]:
        for xs in ['1.5','3','10','100']:
            x=mp.mpf(xs)
            d=mp.diff(lambda z: t(n,z), x, m)
            lead=t(n,x)*mp.fprod([t(k,x) for k in range(2,n)])**m*mp.log(x)**(m*(n-1))
            print(f"n={n} m={m} x={xs} t^(m)>0:{d>0} ratio={mp.nstr(d/lead,8)}")
