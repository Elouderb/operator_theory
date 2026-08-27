from mpmath import mp, mpf, lambertw, log, exp, pi, e, nstr
mp.dps=40
a=b=mpf(2); s=a+b; p=a*b
def qk(k): return s/(s+lambertw(-s/(e*p),k))
print("k, |q_k|, |q_k|/(s/(2 pi k)), |q_k|/(s/(2 pi |k|)) for k<0")
for k in (1,-1,5,-5,50,-50,200,-200):
    q=qk(k); print(k, nstr(abs(q),10), nstr(abs(q)*2*pi*abs(k)/s,10), nstr(abs(q.imag),10))
print("--- alt normalisation: |q_k| vs s/(2 pi k + something) ---")
for k in (1,5,50,200):
    q=qk(k); print(k, "ratio using 2pi k:", nstr(abs(q)*2*pi*k/s,10), " using (2k+1)pi:", nstr(abs(q)*(2*k+1)*pi/s,10))
print("=== q=3/2 continuation at (2,2) ===")
q=mpf(3)/2; al=(1-q)/q; zA=al*p*exp(al*s)
print("alpha", nstr(al,10), "z_A", nstr(zA,15), "-1/e", nstr(-1/mpf(e),10))
for br in (0,-1,1):
    try: print("W_%d/al ="%br, nstr(lambertw(zA,br)/al,15))
    except Exception as ex: print(br,ex)
print("=== continuation of A_q(2,2) in q along real axis past 4/3 ===")
for qq in ('0.9','1.2','1.3','1.4','1.5'):
    q=mpf(qq); al=(1-q)/q; z=al*p*exp(al*s)
    print(qq,"principal:",nstr(lambertw(z,0)/al,12)," W_-1:",nstr(lambertw(z,-1)/al,12))
