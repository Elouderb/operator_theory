import sympy as sp
x=sp.symbols('x')
print("=== Omega_r = osc B_r on [0,1], exact ===")
Om={}
for r in range(1,9):
    B=sp.bernoulli(r,x)
    crit=sp.solve(sp.diff(B,x),x)
    pts=[sp.Integer(0),sp.Integer(1)]+[c for c in crit if c.is_real and 0<=c<=1]
    vals=[sp.nsimplify(sp.simplify(B.subs(x,p))) for p in pts]
    om=sp.simplify(sp.Max(*vals)-sp.Min(*vals))
    Om[r]=sp.simplify(om)
    print(f" r={r} Omega={Om[r]} = {sp.N(Om[r],12)}   argmax/argmin pts={[sp.nsimplify(p) for p in pts]}")
print()
print("=== closed form |B_r|(2-2^(1-r)) for r even ===")
for r in [2,4,6,8]:
    cf=sp.Abs(sp.bernoulli(r))*(2-sp.Rational(2)**(1-r))
    print(f" r={r}: claim={sp.simplify(cf)} computed={Om[r]}  match={sp.simplify(cf-Om[r])==0}")
print(" r=3 claim sqrt3/18 :", sp.simplify(sp.sqrt(3)/18-Om[3])==0)
print()
print("=== W_k/(1-q) = Omega_{k+1}/(k+1)! ===")
for k in range(1,7):
    r=k+1
    W=sp.simplify(Om[r]/sp.factorial(r))
    print(f" k={k}: W={W} = {sp.N(W,12)}")
print(" claims: k1 1/8, k2 sqrt3/108, k3 1/384, k5 1/15360")
for k,cl in [(1,sp.Rational(1,8)),(2,sp.sqrt(3)/108),(3,sp.Rational(1,384)),(5,sp.Rational(1,15360))]:
    print(f"  k={k}: {sp.simplify(Om[k+1]/sp.factorial(k+1)-cl)==0}")
print(" k=4 numeric claim 0.000407636 ->", sp.N(Om[5]/sp.factorial(5),9))
print()
print("=== odd-k formula 2 zeta(k+1)(2-2^-k)/(2pi)^{k+1} ===")
for k in [1,3,5,7]:
    f=2*sp.zeta(k+1)*(2-sp.Rational(1,2)**k)/(2*sp.pi)**(k+1)
    print(f"  k={k}: {sp.simplify(sp.nsimplify(f)-Om[k+1]/sp.factorial(k+1))==0}  val={sp.N(f,12)}")
print()
print("=== cosine/sharp ratio = 2/(2pi)^{k+1} / W ===")
for k in range(1,9):
    r=k+1
    W=Om[r]/sp.factorial(r)
    ratio=sp.simplify(2/(2*sp.pi)**r/W)
    print(f"  k={k}: ratio={sp.nsimplify(ratio)} = {sp.N(ratio,10)}")
print(" claims k=1 4/pi^2, k=3 48/pi^4, k=5 480/pi^6:")
for k,cl in [(1,4/sp.pi**2),(3,48/sp.pi**4),(5,480/sp.pi**6)]:
    print(f"  k={k}: {sp.simplify(2/(2*sp.pi)**(k+1)/(Om[k+1]/sp.factorial(k+1))-cl)==0}")
print()
print("=== k=2: extrema of B_3 and argmax offset ===")
B3=sp.bernoulli(3,x); cr=sp.solve(sp.diff(B3,x),x)
print("  crit pts:",[sp.nsimplify(c) for c in cr], " diff =", sp.nsimplify(sp.Abs(cr[0]-cr[1])), "=1/sqrt3?", sp.simplify(sp.Abs(cr[0]-cr[1])-1/sp.sqrt(3))==0)
