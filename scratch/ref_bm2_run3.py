import sys, time, os
sys.path.insert(0, os.path.abspath('tests'))
from flint import arb, ctx
ctx.prec = 400
import certify_base_monotonicity as C
t=time.time()
r=C.certify_Qbracket(0.005,1,1.002,2.7182,max_depth=41,budget=5_000_000)
print('FULL Thm3.2:', r[0], 'boxes', r[1], 'min', float(r[2]), 'depth', r[3], f'{time.time()-t:.1f}s')
