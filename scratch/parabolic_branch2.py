from mpmath import mp, mpf, lambertw, log, exp, pi, e as E, re, im
mp.dps = 30
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def C(q,a): return al(q)*(a-1)+log(a)
def L0(q,a,k=0): return exp(-lambertw(-C(q,a),k))
def f(q,a,y,k=0):
    A=al(q); c=Phi(q,a)/q; return lambertw(A*exp(c*y),k)/A
print("Which W-branch fixes L?  residual |f_k(L)-L| for k=-2..2, and r=|Im L|c/pi")
for (q,a) in [('0.1','2'),('0.1','1.5'),('0.1','10'),('0.05','2'),('0.5','2'),('0.5','1e4'),('0.9','1e8')]:
    q=mpf(q); a=mpf(a); L=L0(q,a); c=Phi(q,a)/q; r=abs(im(L))*c/pi
    res=[(k,abs(f(q,a,L,k)-L)) for k in (-2,-1,0,1,2)]
    best=min(res,key=lambda t:t[1])
    print(" q=%-6s a=%-8s L=%-26s r=%.4f  best k=%d res=%.1e   (k=0 res=%.1e)"
          %(mp.nstr(q,3),mp.nstr(a,4),mp.nstr(L,9),float(r),best[0],float(best[1]),
            float(dict(res)[0])))
print()
print("=== (q,a) region where L lies in the cut-free strip r<1 (q rows, a cols) ===")
acols=[mpf(x) for x in ['1.2','1.5','2','3','5','10','100']]
print("q\\a    "+" ".join("%-7s"%mp.nstr(x,4) for x in acols))
for qv in ['0.05','0.1','0.2','0.3','0.5','0.7','0.9','0.99']:
    q=mpf(qv); row=[]
    for a in acols:
        try:
            ap=re(lambertw(al(q)*exp(al(q)+1/E))/al(q))
            if a<=ap: row.append("  --   "); continue
            L=L0(q,a); c=Phi(q,a)/q; r=abs(im(L))*c/pi
            row.append("%-7.3f"%float(r))
        except Exception as ex: row.append(" err   ")
    print("%-6s "%qv+" ".join(row))
