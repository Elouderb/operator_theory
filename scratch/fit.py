import numpy as np, mpmath as mp
def fit_R(d, k0, k1, basis=('k','sqrt')):
    ks=[k for k in range(k0,k1+1) if d[k]!=0]
    y=np.array([float(mp.log(abs(d[k]))) for k in ks]); k=np.array(ks,dtype=float)
    cols=[np.ones_like(k), k]
    if 'sqrt' in basis: cols.append(np.sqrt(k))
    if 'log' in basis: cols.append(np.log(k))
    A=np.vstack(cols).T
    coef,res,*_=np.linalg.lstsq(A,y,rcond=None)
    resid=y-A@coef
    return float(np.exp(-coef[1])), float(np.max(np.abs(resid)))
