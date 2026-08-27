import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, log
mp.dps=30
from test_third_strip import Phi, PhiInv, e_q, a_plus, Lfix
print("Thm 4.5 hypothesis window:  a in (1, a*(q)) where L_{a*}=a_+(q)")
print(" q      a_+(q)      a*(q)      width/(a_+-1)")
for qs in ['0.1','0.2','0.3','0.4','0.5','0.6','0.7','0.8','0.9']:
    q=mpf(qs); ap=a_plus(q); Xi=Phi(q,ap)/ap; astar=PhiInv(q,Xi)
    print(" %-6s %-11.7f %-11.7f %.4f"%(q,ap,astar,(astar-1)/(ap-1)))
