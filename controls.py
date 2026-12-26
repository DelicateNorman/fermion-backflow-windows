"""Boundary tests, complex rotations and an independent flux normalization."""
from fractions import Fraction as Q
from flint import arb,acb,ctx
from pathlib import Path
import json
from witness import invariants,above
from cross import circle

def check():
    d=json.loads(Path('sample.json').read_text())
    v=invariants(d)
    assert above(v,Q('1.708864645429'))
    assert not above(v,Q('1.708864645430')) and not above(v,Q('1.709'))
    a,b=d['modes']
    w=d['weight']
    for modes,weight in [([b,a],w),([a,b],[[0,0]]+w),
                         ([a,[[3*x+4*y,3*y-4*x] for x,y in b]],w)]:
        vv=invariants(dict(modes=modes,weight=weight))
        assert above(vv,Q('1.708864645429')) and not above(vv,Q('1.708864645430'))
    t={'modes':[[[2,0],[0,3]],[[1,0],[1,-1]]],'weight':[[1,0]]}
    assert above(invariants(t),Q('1.70710678118'))
    assert not above(invariants(t),Q('1.70710678119'))
    # modes below are independent but nonorthogonal, with genuinely complex cross terms
    z={'modes':[[[1,3],[0,2],[-3,0]],[[2,1],[-2,1]]],'weight':[[0,-2],[0,3],[1,1]]}
    ctx.prec=260
    for spec in [d,t,z,json.loads(Path("short.json").read_text())]:
        u=circle(spec,401)
        n=int((u*10**18).floor().unique_fmpz())
        assert above(invariants(spec),Q(n,10**18))
        assert not above(invariants(spec),Q(n+1,10**18))
    for key,val in [('modes',[a,a]),('modes',[a,[]]),('modes',[b]),
                   ('weight',[[0,0]]),('weight',[[True,0]]),('weight',[[1]]),
                   ('weight',[[1.0,0]]),('extra',1)]:
        try:
            invariants({**d,key:val})
        except ValueError:
            continue
        raise AssertionError('bad input passed')
    assert not above((Q(2),Q(1),1),Q(2))
    assert above((Q(2),Q(1),1),Q('1.9999999999'))
    print('8 bad inputs rejected, strict equality excluded, complex tests matched')


def free_flux():
    # Signed integral of the ground mode current over [-1,1].
    # Integrate in time, then use the double momentum integral with the
    # Gaussian radial coordinate removed.
    ctx.prec=192
    def integrand(x,analytic):
        y=1+x*x
        return ((1+y.sqrt(analytic=analytic))/(2*y*y)).sqrt(analytic=analytic)
    # polar integral uses integral sin(c r^2)/(c r^2)*r^2 dr
    # = sqrt(pi)/2 Im((1-ic)^(-1/2))/c
    def kernel(x,analytic):
        c=(2*x).cos()
        R=(1+c*c).sqrt(analytic=analytic)
        return (x.cos()+x.sin())/(R*(2*(R+1)).sqrt(analytic=analytic))
    one=acb.integral(integrand,acb(-1),acb(1)).real/arb.pi()/arb(2).sqrt()
    two=acb.integral(kernel,acb(0),acb(arb.pi()/2)).real*arb(2).sqrt()/arb.pi()
    print(one.str(16),two.str(16))
    assert one.overlaps(two) and abs(one-two)<arb('1e-42')


if __name__=='__main__':
    check()
    free_flux()
