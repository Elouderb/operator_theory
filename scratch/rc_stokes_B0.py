"""S(B_0) for the Fatou cocycle B_0 = 1 - 1/(1-u/2) - ln(1-u/2) = h o f - h.
Accelerated: subtract the exact coboundary of the degree-K formal solution."""
from mpmath import mp, mpf, mpc, sqrt, log, exp, pi, fabs, binomial
mp.dps = 60
K = 12

def F(w): return w*w/(w-1)
def Finv(W): return (W + W*sqrt(1 - 4/W))/2
def B0(u): return 1 - 1/(1-u/2) - log(1-u/2)

# Taylor coefficients of B0 up to u^(K+2): 1/(1-u/2)=sum (u/2)^m ; ln(1-u/2) = -sum (u/2)^m/m
b = {m: -mpf(2)**-m + mpf(2)**-m/m for m in range(2, K+3)}
# formal solution a_k, k=1..K+1: sum_{k<m} a_k C(k,m-k)(-1/2)^{m-k} = b_m
a = {}
for m in range(2, K+3):
    s = sum(a[k]*binomial(k, m-k)*mpf("-0.5")**(m-k) for k in a if k < m and m-k >= 1)
    a[m-1] = (b[m] - s)/(binomial(m-1, 1)*mpf("-0.5"))
def hK(u): return sum(a[k]*u**k for k in range(1, K+1))
def G(u):  return B0(u) - (hK(u - u*u/2) - hK(u))   # = O(u^{K+2})

print("b2,b3 =", mp.nstr(b[2],6), mp.nstr(b[3],6), " (want -1/8, -1/12)")
print("a1,a2 =", mp.nstr(a[1],8), mp.nstr(a[2],8))
print("G(0.01)/0.01^%d = %s (should be O(1))" % (K+2, mp.nstr(G(mpf("0.01"))/mpf("0.01")**(K+2), 6)))
for T in [3, 4, 5, 6]:
    for N in [2000, 4000]:
        w0 = mpc(0, -T); s = G(2/w0); w = w0
        for _ in range(N):
            w = F(w); s += G(2/w)
        w = w0
        for _ in range(N):
            w = Finv(w); s += G(2/w)
        print(f"  T={T} N={N}  |S(B0)| = {mp.nstr(fabs(s), 8)}")
