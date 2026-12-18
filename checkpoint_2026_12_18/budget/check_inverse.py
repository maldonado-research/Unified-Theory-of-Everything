"""Recover spherical mass using optical data alone. See INVERSE.md."""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable checks")


def C(r):
    return 1/(r*r*(1+r*r))


def Cp(r):
    return -2*r*(1+2*r*r)*C(r)**2


def cumulative(x,y):
    return cumulative_simpson(y,x=x,initial=0.)


def invert(r,D,anchor=-1,mass=None):
    """On an increasing grid, infer an omitted anchor from a calibrated collar."""
    c = C(r)
    Y = D**2
    z = (D-1)*(D+1)
    integral = cumulative(r,Cp(r)*z)
    if mass is None:
        mass = (D[anchor]-1)/(D[anchor]*c[anchor])
    boundary = mass*c[anchor]**2*Y[anchor]-c[anchor]*z[anchor]+integral[anchor]
    return (c*z+boundary-integral)/(c*c*Y)


def algebra():
    r,m,p,Y = sp.symbols("r m p Y", positive=True)
    c = C(r)
    f = 1+r*r
    F = f-m/r**2
    # Direct log derivative of f^2/(N^2 F), with m'=p.
    nu = (r+m/r**3)/F
    dY = Y*(2*f.diff(r)/f-2*nu-(F.diff(r)+p*F.diff(m))/F)
    assert sp.factor((p*c*c+2*m*c*Cp(r))*Y+(m*c*c-c)*dY)==0
    assert sp.factor(c.diff(r)-Cp(r))==0


a,b = 4.67,4.69


def direct(r,m):
    """Independent forward solution of the lapse equation in areal radius."""
    F = 1+r*r-m/r**2
    slope = (r+m/r**3)/F
    logN = cumulative(r,slope)
    N = np.sqrt(F[-1])*np.exp(logN-logN[-1])
    return (1+r*r)/(N*np.sqrt(F))


def optics(n,total):
    # Analytic enclosed profile, integrate N'/N backwards from the collar.
    def m(r):
        s = (r-a)/(b-a)
        return total*s**3*(10-15*s+6*s**2)
    def rhs(r,_):
        return [(r+m(r)/r**3)/(1+r*r-m(r)/r**2)]
    r = np.linspace(a,b,n+1)
    F = 1+r*r-m(r)/r**2
    sol = solve_ivp(rhs,(b,a),[.5*np.log(F[-1])],t_eval=r[::-1],
                    method='DOP853',rtol=5.e-14,atol=1.e-16,max_step=(b-a)/128)
    assert sol.success
    D = (1+r*r)*np.exp(-sol.y[0,::-1])/np.sqrt(F)
    return r,D,m(r)


def recovery():
    for total in (.1,1.,9.):
        errors = []
        for n in (64,256,1024):
            r,D,truth = optics(n,total)
            ways = (invert(r,D),invert(r,D,-1,total),invert(r,D,0,0.))
            errors.append(max(np.max(abs(u-truth)) for u in ways))
        assert errors[-1]<2.e-10 and errors[0]>100*errors[-1]
        assert max(abs(invert(r,3*D,0,0.)-truth))<3.e-10
        print('mass',total,'max error over three anchors',*errors)
        # Oscillatory errors in Y, including an error at the outer boundary.
        s = (r-a)/(b-a)
        for j in (1,11,101):
            d = np.sqrt(D**2+1.e-7*np.cos(2*np.pi*j*s))
            for anchor,boundary in ((0,0.),(-1,total),(-1,None)):
                change = invert(r,d,anchor,boundary)-invert(r,D,anchor,boundary)
                constant = 2*max(C(r))/min(C(r))**2 if anchor==0 else 2/min(C(r))
                assert max(abs(change))<=constant*1.e-7


def ambiguity():
    r,D,m = optics(4096,1.)
    s = (r-a)/(b-a)
    def bump(left,right):
        z = np.clip((s-left)/(right-left),0.,1.)
        return (4*z*(1-z))**4
    def integral(y):
        return cumulative(r,y)[-1]
    first,second,inner = bump(.630,.745),bump(.78,.89),bump(.15,.31)
    travel = lambda y: integral(y/(1+r*r))
    change = 1.e-5*(first-second*travel(first)/travel(second))
    outer = D+change
    moment = lambda y: integral(Cp(r)*y)
    k = -moment(change*(2*D+change))/moment(inner)
    other = np.sqrt(outer**2+k*inner)
    m2 = invert(r,other,-1,1.)
    band = (s>=.36)&(s<=.60)
    assert np.max(abs(other[band]-D[band]))<2.e-15
    elapsed = cumulative(r,(other-D)/(1+r*r))
    assert np.max(abs(elapsed[band]-elapsed[-1]))<1.e-17
    assert max(abs(m2[[0,-1]]-[0,1]))<1.e-10
    assert np.min(np.diff(m2))>0.
    delta = m2[band]-m[band]
    invariant = C(r[band])**2*D[band]**2*delta
    assert min(abs(delta))>1.e-8 and np.ptp(invariant)<1.e-16
    assert max(abs(direct(r,m2)-other))<1.e-12
    print('Partial band, mass split at center',delta[len(delta)//2],
          'max absolute travel change on band',max(abs(elapsed[band]-elapsed[-1])))


if __name__=='__main__':
    algebra()
    recovery()
    ambiguity()
