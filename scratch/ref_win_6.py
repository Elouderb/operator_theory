import sympy as sp
r=sp.symbols('r')
def K(rv):
    j=sp.symbols('j',integer=True,nonnegative=True)
    return sp.simplify(sp.nsimplify(4/sp.pi*sp.summation((-1)**(j*(rv+1))/(2*j+1)**(rv+1),(j,0,sp.oo))))
Kv={rv:K(rv) for rv in range(0,5)}
print("Favard K_r from the series:", {k:sp.simplify(v) for k,v in Kv.items()})
Om={1:sp.Integer(1),2:sp.Rational(1,4),3:sp.sqrt(3)/18,4:sp.Rational(1,16)}
for rv in range(1,5):
    one=sp.simplify((2*sp.pi)**rv*Om[rv]/(2*sp.factorial(rv)))
    print(f"  r={rv}: one-sided const={sp.nsimplify(one)}  K_r={Kv[rv]}  ratio={sp.nsimplify(sp.simplify(one/Kv[rv]))} = {sp.N(one/Kv[rv],10)}")
print("claims: 2, 2, 8*sqrt3/9=%.7f, 8/5"%float(8*sp.sqrt(3)/9))
