"""Exploratory finite sections. This is neither an upper bound nor a proof."""
import numpy as np
from scipy.linalg import toeplitz,eigh


def run(n,seed):
    rng=np.random.default_rng(seed)
    d=np.sqrt(np.r_[1,np.cumprod(1-.5/np.arange(1,n))])
    # A positive quadratic density from random complex coefficients.
    v=(rng.normal(size=n)+1j*rng.normal(size=n))*np.exp(-np.arange(n)/(1+seed%25))
    w=np.correlate(v,v,'full')[n-1:]
    best=0
    for i in range(125):
        w=w/np.sqrt(2*np.vdot(w,w).real-abs(w[0])**2)
        ev,V=eigh(toeplitz(w)*np.outer(d,d),subset_by_index=[n-2,n-1])
        best=max(best,sum(np.sqrt(ev)))
        w=sum(np.correlate(f,f,'full')[n-1:]/np.sqrt(b) for f,b in zip((d[:,None]*V).T,ev))
    return best


if __name__=='__main__':
    for n in (20,36,64):
        results=[run(n,seed) for seed in range(32)]
        print(n,min(results),max(results),flush=True)
