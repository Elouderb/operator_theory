"""Theorem-2 solution Phi_star = D(1-2/x) with odd data y = e_1 (characterization.md Thm 2)."""
from mpmath import mp, mpf, binomial, log, mpmathify
mp.dps = 30
N = 900                                   # number of even coefficients x_j = c_{2j}
def build(N, iters=4000):
    # K[m][j] = C(2j,m) 4^{-j};  r = (1/2, 1/2, 0, 0, ...)
    K = [[binomial(2*j, m)/mpf(4)**j for j in range(N)] for m in range(N)]
    r = [mpf(0)]*N; r[0] = mpf('0.5')
    if N > 1: r[1] = mpf('0.5')
    x = [mpf(0)]*N
    for it in range(iters):
        nx = [ (sum(K[m][j]*x[j] for j in range(N)) + r[m])/2 for m in range(N) ]
        d = max(abs(nx[m]-x[m]) for m in range(N)); x = nx
        if d < mpf('1e-32'): break
    return x, d, it
x, d, it = build(N)
print("Neumann: %d iters, last change %s" % (it+1, mp.nstr(d,4)))
print("all c_{2j} >= 0 :", all(v >= 0 for v in x))
print("c_0..c_6 (even):", [mp.nstr(v,10) for v in x[:4]])
# star-identity residual  sum_{n>=m} C(n,m)2^-n c_n = 2 c_{2m}
def cn(n): return mpf(1) if n == 1 else (x[n//2] if n % 2 == 0 else mpf(0))
res = mpf(0)
for m in range(0, 12):
    s = sum(binomial(n,m)/mpf(2)**n*cn(n) for n in range(m, 2*N))
    res = max(res, abs(s - 2*cn(2*m)))
print("(*) worst residual over m<12 :", mp.nstr(res,4))
# D(-1) = Phi_star(1)  -- must be 0 by Lemma 2.3
Dm1 = sum(x[j] for j in range(N)) - 1
print("D(-1) = Phi_star(1) =", mp.nstr(Dm1, 10), "   (tail c_{2j} ~", mp.nstr(x[N-1],3), ")")
with open('scratch/rig_rev_coeffs.txt','w') as f:
    for v in x: f.write(mp.nstr(v, 25) + "\n")
print("coefficients written")
