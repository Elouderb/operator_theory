import mpmath as mp
mp.mp.dps = 40

# omega-coordinate at z=1 : u = 1-z, omega = 2/u.  Forward germ:
def F(w):  # 2/f(u) where f(u)=u-u^2/2  ==  w + 1 + 1/(w-1)
    return w + 1 + 1/(w-1)

def zeta(z): return (1+z**2)/2
def om_of_z(z): return 2/(1-z)
def z_of_om(w): return 1-2/w

# 1) dictionary check: D  <-> Re omega > ?   ; D(1/2,1/2) <-> ?
print("--- dictionary ---")
for w in [mp.mpf(1.0001), mp.mpf(0.9999), mp.mpf(2.0001), mp.mpf(1.9999),
          mp.mpc(1.5,5), mp.mpc(0.7,5)]:
    z = z_of_om(w)
    print(f"omega={w}  |z|={abs(z)}  |z-0.5|={abs(z-mp.mpf(0.5))}")

# 2) F(P_a) ⊇ P_{a+2}?  solve F(w)=w' for w' with Re w'=a+2+eps, many Im
print("--- inclusion F({Re>a}) ⊇ {Re>a+2} ---")
def invF(wp, a):
    # fixed point iteration w <- wp - 1 - 1/(w-1)
    w = wp-1
    for _ in range(400):
        w = wp - 1 - 1/(w-1)
    return w
for a in [mp.mpf(x) for x in [0.6,1.0,1.5,1.9,2.0,2.5,3.0]]:
    worst = mp.inf
    for t in [0,0.5,1,2,5,10,50,200,1000,1e5]:
        for eps in [1e-9, 1e-3, 0.1]:
            wp = mp.mpc(a+2+eps, t)
            w = invF(wp, a)
            if abs(F(w)-wp) > mp.mpf('1e-25'): 
                print("   inv failed", a, t); continue
            worst = min(worst, mp.re(w)-a)
    print(f"a={a}: min(Re w - a) over sampled targets = {mp.nstr(worst,8)}")

print("--- real-axis obstruction to F({Re>a}) ⊇ {Re>a+2} ---")
# F on reals has min at w=2, F(2)=4. So need a+2 >= 4  <=> a>=2.
for a in [1.5,1.9,2.0,2.5]:
    print(f"a={a}: min_real F = 4 at w=2 ; need a+2>=4 ->", a+2>=4)

print("--- backward step: Re drop and Im growth ---")
def invF_newton(wp, guess):
    w = guess
    for _ in range(80):
        w = w - (F(w)-wp)/(1-1/(w-1)**2)
    return w
for M in [0, 1, 10, 100, 1000]:
    w0 = mp.mpc(200, M)
    w = w0; drops=[]; ims=[w0.imag]
    for k in range(190):
        wn = invF_newton(w, w-1)
        drops.append(mp.re(w)-mp.re(wn)); ims.append(mp.im(wn)); w = wn
        if mp.re(w) <= 3: break
    print(f"Im0={M}: steps={len(drops)} drop[0]={mp.nstr(drops[0],6)} drop[-1]={mp.nstr(drops[-1],6)} "
          f"Im_exit={mp.nstr(ims[-1],8)} ratio={mp.nstr(ims[-1]/ims[0],8) if M else '-'} Re_exit={mp.nstr(mp.re(w),6)}")

print("--- exit points as M->inf: where do they go in z ? ---")
for M in [1,10,100,1000,10000]:
    w = mp.mpc(3.5, M)   # a point of K_{theta,M}, theta=3.5
    z = z_of_om(w)
    print(f"Im omega={M}: z={mp.nstr(z,8)}  |z-1|={mp.nstr(abs(z-1),6)}  1-|z|={mp.nstr(1-abs(z),6)}"
          f"  4(Re w -1)/|w|^2={mp.nstr(4*(mp.re(w)-1)/abs(w)**2,6)}  1-|z|^2={mp.nstr(1-abs(z)**2,6)}")

print("--- L5.3 numeric parenthetical: backward telescoping + 'drop exactly 1' ---")
D1 = lambda z: 2/(1-z)
D2 = lambda z: mp.log(2/(1-z))
def zinv(w): return mp.sqrt(2*w-1)
for w0 in [mp.mpf('0.999'), mp.mpc('0.99','0.005')]:
    ws=[w0]; 
    for k in range(12): ws.append(zinv(ws[-1]))
    for name,D in [("D1",D1),("D2",D2)]:
        resid = D(ws[0]) - D(ws[-1]) - sum(D(-ws[k]) for k in range(1,13))
        print(f"  w0={w0} {name}: telescoping residual = {mp.nstr(abs(resid),5)}")
    oms=[om_of_z(w) for w in ws]
    drops=[mp.re(oms[k])-mp.re(oms[k+1]) for k in range(12)]
    print(f"  w0={w0} Re-omega drops: first={mp.nstr(drops[0],10)} last={mp.nstr(drops[-1],10)}")
