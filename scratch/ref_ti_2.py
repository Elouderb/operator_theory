from mpmath import mp, mpf, quad, exp, log, factorial, power
mp.dps = 80
KMAX, MMAX = 90, 220
S = {}                      # exact Stirling2
for M in range(0, MMAX+1):
    for k in range(0, M+1):
        if k == 0: S[(M,k)] = 1 if M == 0 else 0
        elif k == M: S[(M,k)] = 1
        else: S[(M,k)] = k*S[(M-1,k)] + S[(M-1,k-1)]
tot = mp.mpf(0); rows = []
for k in range(0, KMAX+1):
    row = mp.mpf(0)
    for M in range(k, MMAX+1):
        s = S[(M,k)]
        if s == 0: continue
        t = mp.mpf(s)*factorial(k+M)/(factorial(M)*power(M+2, k+M+1))
        row += (-1)**((k+M) % 2) * t
    rows.append(row); tot += row
mp.dps = 50
g = lambda x: exp(exp(x*log(x))*log(x))
Q = quad(g, [0,1], method='tanh-sinh')
Q2 = quad(g, [0,mpf(1)/2,1])
print("series  ", mp.nstr(tot, 42))
print("tanhsinh", mp.nstr(Q, 42))
print("gauss   ", mp.nstr(Q2, 42))
print("file    0.573121567043619582758830285084")
print("diff s-q", mp.nstr(abs(tot-Q), 5))
print("rows |r_k| k=0..5:", [mp.nstr(abs(r),3) for r in rows[:6]])
print("|row_60| =", mp.nstr(abs(rows[60]),3))
