import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, log, exp, e as E
mp.dps=30
from test_third_strip import al, Phi, PhiInv, f, finv, e_q, a_plus, Lfix, mult, K_of
print("q      e_q          a_+(q)")
for q in ['0.01','0.05','0.1','0.2','0.3','0.4','0.5','0.6','0.7','0.8','0.9','0.95','0.99']:
    q=mpf(q); print("%-6s %-12.8f %-12.8f"%(q,e_q(q),a_plus(q)))
print("e^(1/e)=",exp(1/E))
