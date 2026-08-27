"""T1d: sign pattern and normalised profile of the descent kernel K^{(M)}_{3,n}."""
import sys
from flint import arb, ctx
sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from entire2_t1 import krow_exact
from math import factorial
ctx.prec = 400
tp = arb.pi()*2
for M in [100, 201]:
    lam = krow_exact(3, M)
    print("M=%d  signs of K_{3,n}, n=M+1..M+24:" % M)
    print("   " + "".join(('+' if lam.get(n,0)>0 else ('-' if lam.get(n,0)<0 else '0')) for n in range(M+1, M+25)))
    print("   r(n)=|K|(2pi)^n/n! :", " ".join("%.3g" % float(arb(abs(lam[n]).numerator)/arb(abs(lam[n]).denominator)*tp**n/arb(factorial(n))) for n in range(M+1, M+13)))
# also: symbol lambda(s)=(e^{-s}-1+s)/s on the imaginary axis
print("\nsymbol h(theta)=|(e^{-i th}-1+i th)/(i th)| :")
for th in [1,2,2.3311,3,4.712,6.2831853,7,9.4248,12.566]:
    z = (arb(th)*arb(0,1)); v = ((-z).exp()-1+z)/z
    print("   theta=%-9.5g  |lambda|=%.8f" % (th, float(abs(v))))
