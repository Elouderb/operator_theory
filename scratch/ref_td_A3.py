import sympy as sp
x=sp.symbols('x',positive=True)
t={0:sp.Integer(1)}
for n in range(1,6): t[n]=x**t[n-1]
lx=sp.log(x); u=1/x
def dl(e):  # degree in log(x) treating t_k, x, 1/x as degree 0
    Lv=sp.symbols('Lv'); tv=[sp.symbols('t%d'%k) for k in range(6)]
    return e
# check A.4 explicit formulas
pi=lx**2+lx+u
P31=t[2]*pi
c1=sp.simplify(sp.diff(t[3],x)/t[3]-P31); print("t3' ok:",sp.simplify(c1)==0)
P32=t[2]*(t[2]*pi**2+(lx**3+2*lx**2+lx+3*lx*u+2*u-u**2))
print("t3'' ok:",sp.simplify(sp.diff(t[3],x,2)/t[3]-P32)==0)
A=t[2]**2*pi**3
B=3*t[2]*(lx**5+3*lx**4+3*lx**3+4*lx**3*u+7*lx**2*u+lx**2-lx**2*u**2+3*lx*u+2*lx*u**2+2*u**2-u**3)
C=(lx**4+3*lx**3+3*lx**2+6*lx**2*u+lx+9*lx*u-4*lx*u**2+3*u+2*u**3)
P33=t[2]*(A+B+C)
print("t3''' ok:",sp.simplify(sp.diff(t[3],x,3)/t[3]-P33)==0)
# second summand closed form (lx+1)*pi+2*lx*u+u-u^2
print("2nd summand ok:",sp.simplify((lx**3+2*lx**2+lx+3*lx*u+2*u-u**2)-((lx+1)*pi+2*lx*u+u-u**2))==0)
print("pi' ok:",sp.simplify(sp.diff(pi,x)-(2*lx*u+u-u**2))==0)
