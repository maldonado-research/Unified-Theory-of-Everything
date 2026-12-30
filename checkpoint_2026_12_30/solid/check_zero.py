"""Bound the high-s transmission moment by outward-rounded integer intervals."""
from dataclasses import dataclass
from fractions import Fraction as Q

scale=10**22


@dataclass(frozen=True)
class Box:
    lo:int
    hi:int

    def __add__(self,x):
        x=box(x)
        return Box(self.lo+x.lo,self.hi+x.hi)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,x):
        return self+-box(x)

    def __rsub__(self,x):
        return box(x)+-self

    def __mul__(self,x):
        x=box(x)
        products=(self.lo*x.lo,self.lo*x.hi,self.hi*x.lo,self.hi*x.hi)
        return Box(min(products)//scale,-(-max(products)//scale))

    __rmul__=__mul__

    def inverse(self):
        assert self.lo>0
        return Box(scale**2//self.hi,-(-scale**2//self.lo))

    def __truediv__(self,x):
        return self*box(x).inverse()

    def __rtruediv__(self,x):
        return box(x)*self.inverse()


def box(x):
    if isinstance(x,Box):
        return x
    assert isinstance(x,(int,Q))
    return Box((scale*x)//1,-((-scale*x)//1))


def moment(m,count):
    # Integral of (A0-A1)(kappa^2+b^2-V) dx.
    total=box(0)
    outer=box(Q(469,100))
    for i in range(count):
        t=Box(scale*i//count,-(-scale*(i+1)//count))
        r=(467+2*t)/100
        R=r*r
        M=m*t*t*t*(10+t*(6*t-15))
        dM=1500*m*t*t*(1-t)*(1-t)
        F=1+R-M/R
        u=(R+M/R)/F
        rho=3*dM/(2*r*R)
        S=1-3*M/R-M*M/(R*R*R)
        # Bound beta by mass still outside, with outer and local denominators.
        residual=Box(max(0,(m-M).lo),(m-M).hi)
        beta_min=residual/(2*outer*outer*(1+outer*outer))
        beta_max=residual/(2*(R*(1+R)-m))
        z=Box(3*beta_min.lo,3*beta_max.hi)
        assert z.lo>=0 and z.hi<scale
        lapse=Box((1-z).lo,(1-z+z*z/2).hi)
        a=box(Q(7,2))-2*u
        L=4*S+(1+2*R)*dM/(r*R)+F*F*a*a/R
        L-=F*(box(Q(15,4))+35/(4*R)+9*M/(4*R*R)+rho*(2*u/3-box(Q(1,2))))
        total+=lapse*rho*u*u*L
    return total*20/(315*50*count)


def signs():
    for m,sign in [(1,-1),(Q(28,25),-1),(Q(113,100),1),(7,1)]:
        result=moment(m,4096)
        # Round outward again for the displayed decimal enclosure.
        lo=result.lo*10**6//scale
        hi=-(-result.hi*10**6//scale)
        print(m,lo,hi,'in millionths')
        assert sign*lo>0 and sign*hi>0


def crossing():
    # The finite-s comparison is numerical. Use two unrelated solvers.
    import numpy as np
    import check_grid
    from shear import data
    rates=np.array([5155.6,5155.7],dtype=check_grid.real)
    fine=check_grid.propagate(1,8192,rates)
    coarse=check_grid.propagate(1,4096,rates)
    alt=fine+(fine-coarse)/3
    for i,s in enumerate(rates):
        R,T=data(1,float(s))[-2:]
        assert abs(alt[i,-2]/R-1)<1.e-8 and abs(alt[i,-1]/T-1)<1.e-5
        assert R>6.e-9 and T*(-1)**i>0
        print(float(s),R,T)


if __name__=='__main__':
    signs()
    crossing()
