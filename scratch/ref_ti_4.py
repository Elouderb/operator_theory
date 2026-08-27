from mpmath import mp, factorial, power
mp.dps = 60
RMAX, MMAX, KMAX = 60, 150, 70
S = {}
for M in range(0, MMAX+1):
    for k in range(0, M+1):
        S[(M,k)] = (1 if M==0 else 0) if k==0 else (1 if k==M else k*S[(M-1,k)]+S[(M-1,k-1)])
tot = mp.mpf(0)
for k in range(0, KMAX+1):
    ksum = mp.mpf(0)
    for r in range(0, RMAX+1):
        if k == 0 and r > 0: break
        kr = mp.mpf(1) if (k==0 and r==0) else mp.mpf(k)**r
        rs = mp.mpf(0); small = 0
        for M in range(r, MMAX+1):
            s = S[(M,r)]
            if s == 0: continue
            t = kr*mp.mpf(s)*factorial(k+M+r)/(factorial(k)*factorial(M)*power(k+M+1, k+M+r+1))
            rs += (-1)**((k+M+r) % 2) * t
            if abs(t) < mp.mpf(10)**(-55):
                small += 1
                if small > 3: break
            else: small = 0
        ksum += rs
    tot += ksum
    if k in (0,1,2,5,10,30,70): print("  partial k<=%d: %s" % (k, mp.nstr(tot, 34)))
print("triple series =", mp.nstr(tot, 34))
print("quadrature    = 0.7313397798915709984937218416521")
print("file          = 0.731339779891570998493721841652")
