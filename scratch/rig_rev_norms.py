from mpmath import mp, mpf, exp, findroot, diff
mp.dps = 30
Th = lambda x: (mpf(0) if abs((mpf(x)-mpf('0.5'))/mpf('0.3')) >= 1
                else exp(1 - 1/(1 - ((mpf(x)-mpf('0.5'))/mpf('0.3'))**2)))
def scan(f, lo, hi, n):
    best = mpf(0); arg = None
    for i in range(n+1):
        x = lo + (hi-lo)*mpf(i)/n; v = abs(f(x))
        if v > best: best, arg = v, x
    return best, arg
d1 = lambda x: diff(Th, x)
d2 = lambda x: diff(Th, x, 2)
M0,_  = scan(Th, mpf('0.2'), mpf('0.8'), 4000)
M1,a1 = scan(d1, mpf('0.2001'), mpf('0.7999'), 40000)
M2,a2 = scan(d2, mpf('0.2001'), mpf('0.7999'), 40000)
M1 = findroot(lambda x: diff(Th,x,2), a1); M1v = abs(diff(Th,M1))
M2v = M2
print("||Theta_B||   = %s" % mp.nstr(M0, 12))
print("||Theta_B'||  = %s   at x=%s" % (mp.nstr(M1v, 12), mp.nstr(M1, 8)))
print("||Theta_B''|| = %s   at x=%s" % (mp.nstr(M2v, 12), mp.nstr(a2, 8)))
for lbl, den in [("printed 9M2+50M1", 9*M2v+50*M1v), ("correct 6M2+31.25M1", 6*M2v+mpf('31.25')*M1v)]:
    print("  %-22s = %s  ->  eps_max = %s" % (lbl, mp.nstr(den,10), mp.nstr(mpf(25)/16/den, 10)))
# referee's headroom constants
h1, x1 = scan(lambda x: Th(x)/(-mp.log(x)) if 0 < x < 1 else mpf(0), mpf('0.2001'), mpf('0.7999'), 40000)
print("(E-inf) threshold  max Theta/(-ln x) = %s at x=%s  -> eps(1-t)^2 < %s" %
      (mp.nstr(h1,10), mp.nstr(x1,8), mp.nstr(1/h1,10)))
h2, x2 = scan(lambda x: Th(x)/x, mpf('0.2001'), mpf('0.7999'), 40000)
print("(E0)    threshold  min x/Theta(x)    = %s at x=%s" % (mp.nstr(1/h2,10), mp.nstr(x2,8)))
