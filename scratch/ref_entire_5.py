import numpy as np, math
np.set_printoptions(precision=4, suppress=True)

def mat_binom(R, N):
    # basis e_k(u) = (u/R)^k ;  (L e_{2j})(u) = 2 (u-1/4)^j / R^{2j},  (L e_odd)=0
    M=np.zeros((N,N))
    for j in range((N+1)//2):
        for i in range(j+1):
            if 2*j<N and i<N:
                M[i,2*j]=2*math.comb(j,i)*((-0.25)**(j-i))*R**(i-2*j)
    return M

def mat_fft(R, N, r=None):
    # independent discretization: Taylor coeffs via FFT on |u|=r, evaluate f at both preimages
    if r is None: r=0.95*R
    u=r*np.exp(2j*np.pi*np.arange(N)/N)
    w=np.sqrt(u-0.25+0j)
    M=np.zeros((N,N),dtype=complex)
    for k in range(N):
        vals=(w**k+(-w)**k)          # L applied to basis u^k
        ck=np.fft.fft(vals)/N        # coefficients of g in u^n * r^n
        for n in range(N): M[n,k]=ck[n]/ (r**n)
    # rescale to weighted basis (u/R)^k : S^-1 M S with S=diag(R^k)
    S=np.array([R**k for k in range(N)])
    return (M*S[None,:])/S[:,None]

for R in [1.25, 2.0, 1.15]:
    for N in [40, 80]:
        A=mat_binom(R,N); B=mat_fft(R,N)
        ea=np.linalg.eigvals(A); eb=np.linalg.eigvals(B)
        print("R=%.2f N=%3d | binom: max|lam|=%.6g, min|lam-1|=%.6g | fft: max|lam|=%.6g, min|lam-1|=%.6g"
              %(R,N,np.max(np.abs(ea)),np.min(np.abs(ea-1)),np.max(np.abs(eb)),np.min(np.abs(eb-1))))
        if N==80 and R==1.25:
            print("   binom top-5 |lam|:", np.sort(np.abs(ea))[-5:])
            print("   fft   top-5 |lam|:", np.sort(np.abs(eb))[-5:])
            print("   ||A-B||_max =", np.max(np.abs(A-B)))
