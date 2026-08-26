import sys, mpmath as mp; sys.path.insert(0,'scratch')
import rc_core as rc
mp.mp.dps = 80
N = 2000
P1 = lambda z: z
P3 = lambda z: z**3
c1, c3 = rc.taylor_coeffs([P1, P3], N, M=4096)
with open('scratch/coeffs.txt','w') as f:
    for n in range(N+1):
        f.write('%d %s %s\n' % (n, mp.nstr(c1[n], 60), mp.nstr(c3[n], 60)))
print('done', mp.nstr(c1[0],20), mp.nstr(c3[0],20), mp.nstr(c1[2000],10), mp.nstr(c3[2000],10))
