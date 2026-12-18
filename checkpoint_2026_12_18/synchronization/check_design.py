"""Gauge change before switching. Angular maximum and cost in the swept band."""
import sympy as sy
from scipy.integrate import simpson
from scipy.interpolate import make_interp_spline
from predict import Free, launch, np, rr


def algebra():
    r,k = sy.symbols('r k', positive=True)
    O,X,Y = sy.symbols('O O_x O_xx')
    m,f = k-3,1+r*r
    J,N = 1/(2*r*m),sy.sqrt(f)
    a,W = 3*f/(2*r),f*(r*r-m)/(2*r*r)
    F = J*((m/(3*r*r)-1)*O+X/r)
    C = -F/2+J/f*(Y-(a+r)*X+W*O)

    def dx(z):
        return f*z.diff(r)+X*z.diff(O)+Y*z.diff(X)

    # Coordinate covector components. On f dx^2 + r^2 dOmega^2 the nontrivial
    # radial Christoffels are r, -r and f/r respectively.
    xi = -J*(X-f*O/r)
    eta = J*O
    U = J*O/r**2
    v = [C+(dx(xi)-r*xi)/f,(dx(eta)+xi-2*f*eta/r)/(2*N*r),F+xi/r,eta/r**2]
    assert all(sy.factor(z-U*y)==0 for z,y in zip(v,[-2*k/3,-N,k/3,1]))
    # Trace reversal and addition theorem. Squared norms after removing U/f.
    assert sy.simplify(3*(k-k/3)**2-4*k*k/3)==0
    assert sy.factor((k*(k-2)-k*k/3)/5-2*k*(k-3)/15)==0
    # Angular and radial coefficients for the longitudinal design.
    assert sy.factor(J/f*(r**sy.Rational(3,2)*m)-sy.sqrt(r)/(2*f))==0


def evaluate(n):
    r = Free(20,.025,n)
    r.h = rr.WIDTH/(.01*r.init[4]**2)
    x = -r.Ui[::-1]
    p = launch(r,'local')[0][::-1]
    k,m = r.m+3,r.m
    y = np.tan(x)
    f = 1+y*y
    assert f.max()<2*k
    O = m*y**1.5*p
    s = make_interp_spline(x,O,k=5)
    J = 1/(2*y*m)
    F = J*((m/(3*y*y)-1)*O+s(x,1)/y)
    C = -F/2+J/f*(s(x,2)-(1.5*f/y+y)*s(x,1)+f*(y*y-m)/(2*y*y)*O)
    longitudinal = simpson(y**3*(9*F*F+3*(C+2*F)**2)/f,x=x)
    shifted = k*k/3*simpson(p*p/f,x=x)
    res = (16384/3)*np.array([longitudinal,shifted])
    print(n,'radii',y[0],y[-1],'mass coefficients',*res,'ratio',res[0]/res[1],flush=True)
    return res


if __name__=='__main__':
    algebra()
    rows = np.array([evaluate(n) for n in (400,800,1600)])
    assert np.all(abs(rows[:-1]/rows[-1]-1)<1.e-5)
    assert 3.067e8<rows[-1,0]<3.068e8 and .0003570<rows[-1,1]<.0003571
