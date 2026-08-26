import mpmath as mp, math
mp.mp.dps=40
g=lambda t:(mp.e**t-1-t)/t
tau=mp.findroot(lambda t: g(t)-1, mp.mpf('1.25'))
print("tau* =", mp.nstr(tau,20), " e^t-1-2t =", mp.nstr(mp.e**tau-1-2*tau,5))
print("file says 1.25643120862617")
crude=mp.findroot(lambda t: 2*(mp.e**t-1-t)-t, mp.mpf('0.76'))
print("crude root 2(e^t-1-t)=t :", mp.nstr(crude,10), "(file: 0.7626885)")
for t in ['1.1','1.25']:
    t=mp.mpf(t); K=(mp.e**t-1)/(1-g(t))
    print("tau=%s -> need k > %s -> K0=%d (file: %s)"%(t, mp.nstr(K,8), int(mp.floor(K))+1, {'1.1':12,'1.25':323}[str(t)]))
# (I1) and (I2) exact, and the FULL step (3.2) constant, brute force
bad=[]
for k in range(1,200):
    for m in range(1,k+1):
        lhs=math.comb(k,m)*math.factorial(k)/math.factorial(k+m)
        prod=1.0
        for i in range(m): prod*= (k-i)/(k+1+i)
        if abs(lhs-prod/math.factorial(m))>1e-9*max(1,lhs): bad.append((k,m))
        if lhs> 1.0/math.factorial(m)+1e-15: bad.append(('I1fail',k,m))
print("(I1) identity + strict bound, 1<=m<=k<=199:", "OK" if not bad else bad[:5])
# theta_k(tau) exact vs the series sum actually needed, sum_{m=2}^{k} (1+m/k) tau^{m-1}/m!
for (k,t) in [(12,1.1),(50,1.1),(323,1.25),(1000,1.25)]:
    fin=sum((1+m/k)*t**(m-1)/math.factorial(m) for m in range(2,k+1))
    inf=(math.exp(t)-1-t)/t + (math.exp(t)-1)/k
    print("k=%4d tau=%.2f  finite-sum=%.10f  theta_k=%.10f  theta<1: %s"%(k,t,fin,inf,inf<1))
