import numpy as np
from scipy.optimize import linprog
from math import comb, factorial, sqrt, pi
# Independent LP, written from the STATEMENT of P_r(A): 1-periodic w, cyclic r-th difference >= -A h^r
def lp_osc(r,A,N,d):
    # vars w_0..w_{N-1}; constraint  -(sum_j (-1)^j C(r,j) w_{i+r-j}) <= A h^r   i.e. Delta^r w_i >= -A h^r
    h=1.0/N
    Arows=np.zeros((N,N))
    for i in range(N):
        for j in range(r+1):
            Arows[i,(i+j)%N]+= -((-1)**(r-j))*comb(r,j)
    b=np.full(N,A*h**r)
    c=np.zeros(N); c[d]=-1.0; c[0]=+1.0
    res=linprog(c,A_ub=Arows,b_ub=b,bounds=[(None,None)]*N,method='highs')
    return -res.fun if res.status==0 else None
for k,q in [(1,0.25),(1,0.5),(1,0.9),(2,0.25),(2,0.5),(2,0.9)]:
    r=k+1;A=1-q
    for N in (100,200):
        best=-1;bd=0
        for d in range(1,N):
            v=lp_osc(r,A,N,d)
            if v is not None and v>best: best,bd=v,d
        Om={2:0.25,3:sqrt(3)/18}[r]
        sharp=A*Om/factorial(r)
        print(f" k={k} q={q} N={N}: LP={best:.10f} sharp={sharp:.10f} rel={abs(best-sharp)/sharp:.2e} argmax/N={bd/N:.3f}")
