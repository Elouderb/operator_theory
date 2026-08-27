import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from entire2_checks import R as Rtheirs
from math import comb, factorial, exp
from fractions import Fraction as Fr
def Rmine(n,rho):
    k=n-1
    return sum(float(Fr(comb(k,m)*factorial(k-1),factorial(k+m-1)))*rho**(m-1) for m in range(2,n))
for n in [5,10,20,40]:
    print("n=%2d  theirs=%.8f  mine=%.8f  ratio-per-term check (k+2)/k=%.5f"%(
        n,Rtheirs(n,1.3),Rmine(n,1.3),(n+1)/(n-1)))
