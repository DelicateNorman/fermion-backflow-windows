"""Two occupied modes and three common time windows. Independent current integrals."""
from flint import arb,acb,ctx

def polar(t):
    def kernel(phi,analytic):
        u=t*(2*phi).cos()
        r=(1+u*u).sqrt(analytic=analytic)
        a2=(r+1)/(2*r*r)
        b=1/(r*(2*(r+1)).sqrt(analytic=analytic))
        c2=u*u*b*b
        x,y=phi.cos(),phi.sin()
        return (x+y)*b*t*(arb(3)/2-(3*a2-c2)+
                   6*x*x*y*y*(5*a2*a2-10*a2*c2+c2*c2))
    return acb.integral(kernel,acb(0),acb(arb.pi()/2)).real*arb(2).sqrt()/(2*arb.pi())


def circle(x,y):
    def kernel(t,analytic):
        # Angle representation of the ground and first excited time modes.
        z=(1+acb(0,1)*t)/(1-acb(0,1)*t)
        return (2+1/(2*z))/((1-acb(0,1)*t)*(1+acb(0,1)*t).sqrt(analytic=analytic))
    return acb.integral(kernel,acb(x),acb(y)).real/(arb(2).sqrt()*arb.pi())


if __name__=='__main__':
    ctx.prec=184
    vals=[]
    for a,b in [(-7,-3),(-1,1),(2,5)]:
        left=circle(arb(a),arb(b))
        right=polar(arb(b))-polar(arb(a))
        print(a,b,left.str(14),right.str(14))
        assert left.overlaps(right) and abs(left-right)<arb('1e-40')
        vals.append(left)
    print('pair current on three windows',sum(vals).str(18))
