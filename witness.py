"""Strict tests for the two-fermion asymptotic ratio, using only integers and fractions."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import sys,json


def require(ok):
    if not ok:
        raise ValueError('malformed or degenerate witness')


def parse(p):
    require(type(p) is list and len(p)>0)
    for z in p:
        require(type(z) is list and len(z)==2 and all(type(x) is int for x in z))
    require(any(a or b for a,b in p))
    return list(map(tuple,p))


def product(p,q):
    c=[(0,0)]*(len(p)+len(q)-1)
    for i,(r,s) in enumerate(p):
        if not (r or s):
            continue
        for j,(t,u) in enumerate(q):
            x,y=c[i+j]
            c[i+j]=(x+r*t-s*u,y+r*u+s*t)
    return c


def gram(p,q,hardy):
    x=y=u=v=0
    p=p+[(0,0)]*max(0,len(q)-len(p))
    q=q+[(0,0)]*(len(p)-len(q))
    for i,((r,s),(t,l)) in enumerate(zip(p,q)):
        b=F(4**i,comb(2*i,i)) if hardy else F(1)
        x+=b*(r*r+s*s)
        y+=b*(t*t+l*l)
        u+=b*(r*t+s*l)
        v+=b*(r*l-s*t)
    return x,y,u,v


def det(g):
    x,y,u,v=g
    return x*y-u*u-v*v


def invariants(data):
    require(type(data) is dict and set(data)=={'modes','weight'})
    require(type(data['modes']) is list and len(data['modes'])==2)
    p,q=map(parse,data['modes'])
    h=parse(data['weight'])
    G=gram(p,q,True)
    A=gram(product(h,p),product(h,q),False)
    d=sum(a*a+b*b for a,b in product(h,h))
    r=det(G)
    require(d>0 and r>0 and det(A)>0)
    S=(G[1]*A[0]+G[0]*A[1]-2*(G[2]*A[2]+G[3]*A[3]))/r
    require(S>0)
    return S,det(A)/r,d


def above(v,target):
    S,D,d=v
    b=F(target)
    require(b>=0)
    z=b**4*d-S*S-4*D
    return z<0 or z*z<16*S*S*D


def run(data):
    v=invariants(data)
    passed=above(v,F(1709,1000))
    print('strict improvement' if passed else 'no strict improvement certified')
    m=10**12
    a,b=0,2*m
    while b-a>1:
        k=(a+b)//2
        if above(v,F(k,m)):
            a=k
        else:
            b=k
    print(a,'< value times 10^12 <=',b)


if __name__=='__main__':
    run(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'sample.json').read_text()))
