"""Independent ball computation from circle samples and two by two eigenvalues."""
from pathlib import Path
from flint import acb,arb,ctx
import json


def evaluate(p,z):
    s=acb(0)
    for a,b in p[::-1]:
        s=s*z+acb(a,b)
    return s


def norm(z):
    return z.real*z.real+z.imag*z.imag


def circle(data,size):
    p,q=data['modes']
    h=data['weight']
    assert max(len(h)+max(len(p),len(q))-2,2*len(h)-2)<size
    a=b=d=arb(0)
    c=acb(0)
    for k in range(size):
        z=acb(0,2*arb.pi()*k/size).exp()
        f=evaluate(p,z)
        g=evaluate(q,z)
        w=norm(evaluate(h,z))
        a+=w*norm(f)
        b+=w*norm(g)
        c+=w*f.conjugate()*g
        d+=w*w
    scale=(size*d).sqrt()
    a/=scale
    b/=scale
    c/=scale
    # The Hilbert weights follow a first-order recurrence.
    A=B=arb(0)
    C=acb(0)
    inv=arb(1)
    for i in range(max(len(p),len(q))):
        f,g=[acb(*v[i]) if i<len(v) else acb(0) for v in (p,q)]
        A+=inv*norm(f)
        B+=inv*norm(g)
        C+=inv*f.conjugate()*g
        inv*=arb(2*i+2)/(2*i+1)
    # Use Gram-Schmidt, avoiding a generalized characteristic polynomial.
    m=C/A
    D=B-norm(C)/A
    x=a/A
    y=(b-2*(m.conjugate()*c).real+norm(m)*a)/D
    u=(c-a*m)/(A*D).sqrt()
    sep=((x-y)**2+4*norm(u)).sqrt()
    return ((x+y+sep)/2).sqrt()+((x+y-sep)/2).sqrt()


def constants():
    s=arb(3)/2
    C=8/arb.pi()**s*(1-arb(2)**(-s))*s.zeta()
    kappa=(C/2).sqrt()/4
    print('run constant',C.str(20),'one-particle coefficient',kappa.str(20))
    assert arb('0.27535420891')<kappa<arb('0.27535420892')
    return kappa


if __name__=='__main__':
    ctx.prec=246
    constants()
    data=json.loads(Path('sample.json').read_text())
    r=circle(data,353)
    assert arb('1.708864645429')<r<arb('1.708864645430')
    print('353-point circle check',r.str(28))
