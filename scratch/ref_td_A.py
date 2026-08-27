import sympy as sp
x=sp.symbols('x',positive=True)
# A005727 values
xx=x**x
vals=[sp.diff(xx,x,n).subs(x,1) for n in range(12)]
print("a_n n<=11:",[sp.simplify(v) for v in vals])
claim=[1,1,2,3,8,10,54,-42,944,-5112,47160,-419760]
print("match:",[sp.simplify(vals[n]-claim[n])==0 for n in range(12)])
# c_j check: (x^x)^(n) = x^x * sum_k C(n,k)(ln x+1)^k c_{n-k}
L=sp.log(x)+1; u=1/x
cs={0:sp.Integer(1),1:sp.Integer(0),2:u,3:-u**2,4:3*u**2+2*u**3,5:-(10*u**3+6*u**4)}
for n in range(0,6):
    expr=sum(sp.binomial(n,k)*L**k*cs[n-k] for k in range(n+1))
    d=sp.simplify(sp.diff(xx,x,n)/xx - expr)
    print("A2b n=",n,"ok" if d==0 else ("FAIL "+str(sp.simplify(d))))
# explicit 3rd/4th
e3=(L**3+3*L*u-u**2); e4=(L**4+6*L**2*u-(4*sp.log(x)+1)*u**2+2*u**3)
print("(x^x)''' ok:",sp.simplify(sp.diff(xx,x,3)/xx-e3)==0)
print("(x^x)^(4) ok:",sp.simplify(sp.diff(xx,x,4)/xx-e4)==0)
# g^{(j)} formula j>=2 and j=1
gg=x*sp.log(x)
print("g' =",sp.simplify(sp.diff(gg,x)), " matches ln x+1:",sp.simplify(sp.diff(gg,x)-(sp.log(x)+1))==0)
print("A2a j=2..6:",[sp.simplify(sp.diff(gg,x,j)-(-1)**j*sp.factorial(j-2)*x**(-(j-1)))==0 for j in range(2,7)])
# j=1 in formula would give (-1)^1*(-1)!*x^0 -> undefined; check doc restricts to j>=2
