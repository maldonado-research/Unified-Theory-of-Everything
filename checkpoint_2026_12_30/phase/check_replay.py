"""Build f by endpoint polynomial inversion and integrate directly over phase space."""
from pathlib import Path
from functools import lru_cache
import csv
import mpmath as mp

def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j]+=u*v
    return c


def center(n):
    # t=x-1. Y=r², D=m/r³. Pressure and energy polynomials times 11x².
    y=[mp.mpf(0)]*(n+2)
    d=[mp.mpf(0)]*(n+1)
    d[0]=mp.mpf(1)/6
    S=[11,22,11]
    P=[1,-4,6,-4,1]
    R=[11,-28,18,4,-5]
    z=[mp.mpf(0)]*(n+1)
    for j in range(n+1):
        # First determine d[j] via 4 S Y D'= (R - 6 S D) Y'.
        if j:
            known=mp.mpf(0)
            for i,t in enumerate(S):
                for p in range(1,j+2-i):
                    h=j+1-i-p
                    if p==j+1 or h==j:
                        continue
                    known+=t*y[p]*d[h]*(6*p+4*h)
            rhs=sum(R[i]*(j+1-i)*y[j+1-i] for i in range(1,min(j+1,5)))
            d[j]=(rhs-known)/((66+44*j)*y[1])
        # (S D+P/2) Y'= 11 x (1-2 D Y).
        z[j]=sum(S[i]*d[j-i] for i in range(min(j+1,3)))+(mp.mpf(P[j])/2 if j<5 else 0)
        rhs=11*(j in (0,1))-22*sum(d[h]*y[j-i-h] for i in (0,1) for h in range(j-i))
        rhs-=sum(z[i]*(j+1-i)*y[j+1-i] for i in range(1,j+1))
        y[j+1]=rhs/((j+1)*z[0])
    return y,d


def build(y,degree):
    # Approximate Y(a-z)/(a-z) in powers of z from Chebyshev nodes.
    a=mp.mpf(6)/5
    @lru_cache(None)
    def value(z):
        return mp.polyval(y[::-1],a-z-1)/(a-z)
    Z=mp.chebyfit(value,[0,a-1],degree+1)[::-1]
    def invert(l,j):
        return 1/(11*mp.pi*mp.beta(mp.mpf('1.5'),l+1)*
                  mp.beta(l+mp.mpf('2.5'),j-l-mp.mpf('1.5')))
    basis=[conv(Z,Z),[-2*v for v in Z],[1]]
    gs=[[v*invert(l,8+i) for i,v in enumerate(seq)][::-1] for l,seq in enumerate(basis)]
    def distribution(q):
        z=a-q
        return [z**(mp.mpf('5.5')-l)*mp.polyval(seq,z) for l,seq in enumerate(gs)]
    def uniform(q):
        return [invert(0,4)*(2-q)**mp.mpf('1.5')]
    return distribution,uniform


@lru_cache(None)
def directions(precision):
    return mp.gauss_quadrature(5,'legendre')


def integrate(x,y,distribution,cutoff,count):
    if x==cutoff:
        return [mp.mpf(0)]*6
    nodes,weights=directions(mp.mp.dps)
    out=[mp.mpf(0)]*6
    for j in range(1,count+1):
        theta=mp.pi*j/(count+1)
        t=(1+mp.cos(theta))/2
        # U quadrature on [0,1] with the endpoint sqrt(t(1-t)) divided out.
        dq=(cutoff-x)*mp.pi*mp.sin(theta)/(2*(count+1))
        q=x+(cutoff-x)*t
        gs=distribution(q)
        w=mp.sqrt(q/x)
        p2=q/x-1
        d3p=mp.pi*mp.sqrt(p2)*dq/x
        for mu,weight in zip(nodes,weights):
            pr=p2*mu**2
            pt=p2-pr
            f=mp.sqrt(q)*mp.polyval(gs[::-1],y*pt)
            coeff=d3p*weight*f
            for i,value in enumerate([w,pr/w,pt/(2*w),pr*pr/w**3,pr*pt/w**3,pt*pt/w**3]):
                out[i]+=coeff*value
    return out


def check_jeans():
    import sympy as sp
    r,p,z,d=sp.symbols('r p z d',positive=True)
    W=sp.sqrt(1+p*p+z)
    A,B,C=p**4/W**3,p**2*z/W**3,z*z/W**3
    for weight,target in ((p**3/W**3, (2/r-d)*A-3*B/r+3*d*p*p/W),
                          (p*z/W**3, (4/r-d)*B-C/r+d*z/W)):
        divergence=sp.diff((z/r-d*W**2)*weight,p)-sp.diff(2*p*z/r*weight,z)
        assert sp.simplify(divergence+target)==0
    # Divide the general identity by the multiplier, nonzero on p,z>0.
    n,b=sp.symbols('n b',integer=True,positive=True)
    weight=p**(2*(n-b)-1)*z**b/W**(2*n-1)
    divergence=sp.diff((z/r-d*W**2)*weight,p)+sp.diff(-2*p*z*weight/r,z)
    ratio=(2*(b+1)/r-(2*n-3)*d)*p+(2*(n-b)-1)*(d*W**2-z/r)/p
    assert sp.simplify(sp.expand_power_base(divergence/weight,force=True)+ratio)==0
    # C/N = c. Check both inversions by differentiating the integrals.
    c=sp.Function('c')
    b=sp.Integral(z**3*c(z),(z,0,r))/r**4
    a=3*(sp.Integral(z*c(z),(z,0,r))-r**2*b)/(2*r**2)
    assert sp.simplify(sp.diff(b*r**4,r)-r**3*c(r))==0
    assert sp.simplify(sp.diff(a*r**2,r)-3*r*b)==0


def check_distribution():
    with Path(__file__).with_name('velocities.csv').open() as src:
        rows=list(csv.DictReader(src))
    assert len(rows)==41
    previous=None
    for n,degree,count in [(40,13,32),(64,23,48)]:
        Y,D=center(n)
        dist,uni=build(Y,degree)
        err=mp.mpf(0)
        stress=mp.mpf(0)
        density=mp.mpf(0)
        ode=mp.mpf(0)
        change=mp.mpf(0)
        a=mp.mpf(6)/5
        moments=[]
        for i,row in enumerate(rows):
            x=mp.mpf(200+i)/200
            assert abs(x-mp.mpf(row['x'])) < mp.mpf('1e-15')
            y,dy=mp.polyval(Y[::-1],x-1,derivative=True)
            d,dd=mp.polyval(D[::-1],x-1,derivative=True)
            F=1-2*d*y
            P=(2-x)**4/(11*x**2)
            rho=(6+5*x)*(2-x)**3/(11*x**2)
            ode=max(ode,abs(x*(d+P/2)*dy-F),abs(4*y*dd-(rho-6*d)*dy))
            assert abs(y-mp.mpf(row['y']))<mp.mpf('1e-13')
            assert abs(F-mp.mpf(row['F']))<mp.mpf('1e-13')
            base=integrate(x,y,uni,mp.mpf(2),count)
            density=max(density,abs(base[0]-rho),abs(base[1]-P),abs(base[2]-P))
            delta=integrate(x,y,dist,a,count)
            stress=max(stress,*map(abs,delta[:3]))
            moments.append(delta[3:])
            for k,name in enumerate('ABC'):
                v=moments[i][k]
                w=mp.mpf(row[name])
                if x==a:
                    assert v==w==0
                    continue
                assert v and w
                err=max(err,abs(v/w-1))
                if previous is not None:
                    change=max(change,abs(v/previous[i][k]-1))
        print('Orders',n,degree,count,'max ODE residual, base stress, changed stress, '
              'relative table error, relative refinement',*[mp.nstr(v,6) for v in (ode,density,stress,err,change)])
        for k,expect in enumerate([0,1,2]):
            crossings=sum(u[k]*v[k]<0 for u,v in zip(moments,moments[1:]))
            assert crossings==expect
        assert ode < mp.mpf('1e-22') and density < mp.mpf('1e-66')
        assert stress < (mp.mpf('1e-22') if previous is None else mp.mpf('1e-34'))
        assert err < mp.mpf('1e-11') and change < mp.mpf('1e-13')
        previous=moments


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_jeans()
    with mp.workdps(72):
        check_distribution()
