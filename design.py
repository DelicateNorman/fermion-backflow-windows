"""Optional search. The certificate needs none of this floating-point code."""
import numpy as np
from scipy.linalg import eigh,toeplitz
import json,sys
n=int(sys.argv[1]) if len(sys.argv)>1 else 80
a=np.sqrt(np.r_[1,np.cumprod(1-.5/np.arange(1,n))])
w=np.zeros(n)
w[0],w[2]=1,.17
w/=np.sqrt(2*w@w-w[0]**2)
for _ in range(500):
    B=toeplitz(w)*np.outer(a,a)
    vec=[]
    for k in (0,1):
        ev,U=eigh(B[k::2,k::2])
        v=np.zeros(n)
        v[k::2]=U[:,-1]*a[k::2]*np.sign(U[0,-1])
        vec.append((v,ev[-1]))
    w=sum(np.correlate(v,v,'full')[n-1:]/np.sqrt(t) for v,t in vec)
    w/=np.sqrt(2*w@w-w[0]**2)
# Truncated square root of the density, shifted to analytic powers.
samp=np.fft.fft(np.r_[w,np.zeros(2049-2*n),w[:0:-1]]).real
assert min(samp)>0
c=np.fft.ifft(np.sqrt(samp)).real
Q=np.r_[c[n:0:-1],c[:n+1]]
def to_int(x):
    return [[round(float(i)*10**13),0] for i in x]
print(json.dumps({'modes':[to_int(v) for v,t in vec],'weight':to_int(Q)},separators=(',',':')))
