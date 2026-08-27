import mpmath as mp
mp.mp.dps=30
io=lambda x: x/(x-1); C=lambda x: x**2/(x-1)
for y in [100,1000]:
    x=mp.mpc(0,y); print("y=%d  iota=%s   C-x-1=%s"%(y,mp.nstr(io(x),8),mp.nstr(C(x)-x-1,8)))
# indicator of e^{2 pi i x}
for th,name in [(mp.pi/2,'+pi/2'),(-mp.pi/2,'-pi/2')]:
    r=mp.mpf(200); h=mp.log(abs(mp.e**(2j*mp.pi*r*mp.e**(1j*th))))/r
    print("h_{e^{2pi i x}}(%s) = %s"%(name,mp.nstr(h,10)))
for th,name in [(mp.pi/2,'+pi/2'),(-mp.pi/2,'-pi/2')]:
    r=mp.mpf(200); h=mp.log(abs(mp.cos(2*mp.pi*r*mp.e**(1j*th))))/r
    print("h_{cos(2pi x)}(%s) = %s"%(name,mp.nstr(h,10)))
# exact-C backward orbit drift
def alpha(x):
    a=x-1
    for _ in range(80): a=x-1-1/(a-1)
    return a
for y in [1,20,100]:
    row=[]
    for X in [50,500,5000]:
        x=mp.mpc(X,y); d=0; prev=mp.im(x); n=0
        while mp.re(x)>0 and n<200000:
            x=alpha(x); d+=abs(mp.im(x)-prev); prev=mp.im(x); n+=1
        row.append(float(abs(mp.im(x)-y)))
    print("y=%3d net drift (X=50,500,5000):"%y, ["%.3f"%v for v in row])
