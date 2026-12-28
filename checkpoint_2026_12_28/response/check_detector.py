"""Two local curvature checks and propagation from the previous null trace."""
from pathlib import Path
import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def curvature():
    T, r, m = sp.symbols("T r m", positive=True)
    f = 1+r*r
    O = sp.Function("Omega")(T, r)
    U = (O.diff(r)-r*O/f)/(r*m)
    H = O/(6*r**3)+f*U/(2*r)
    C = (r*f*U).diff(r)/(2*r)-2*H
    A, B = -C-H, U.diff(T)
    expected = -(m+3)*O/(3*r**5)

    # Angular Gauss equation and tracelessness of the bulk Weyl tensor.
    angle = 2*m*H/r**2-6*f*H.diff(r)/r+6*f*C/r**2
    assert sp.cancel(angle+expected) == 0
    assert sp.cancel(angle+expected-6*f*C/r**2) != 0

    # Direct variation in the TR plane. Angular Christoffels in products
    # with the two radial-time pairs contribute only at second order.
    t = (T,r)
    g = sp.diag(-f,1/f)
    a,b,c = (sp.Function(i)(T,r) for i in ("A","B","C"))
    h = sp.Matrix([[-2*f*a, b], [b, 2*c/f]])
    inv = g.inv()
    dinv = -inv*h*inv

    def gamma(inverse, metric, i, j, k):
        return sum(inverse[i,p]*(metric[p,j].diff(t[k])+metric[p,k].diff(t[j])
                                -metric[j,k].diff(t[p])) for p in range(2))/2

    def G(i,j,k):
        return gamma(inv,g,i,j,k)

    def dG(i,j,k):
        return gamma(dinv,g,i,j,k)+gamma(inv,h,i,j,k)

    def product(j,k):
        return sum(G(0,j,p)*G(p,k,1) for p in range(2))

    def change(j,k):
        return sum(dG(0,j,p)*G(p,k,1)+G(0,j,p)*dG(p,k,1) for p in range(2))

    R = G(0,1,1).diff(T)-G(0,0,1).diff(r)+product(0,1)-product(1,0)
    dR = dG(0,1,1).diff(T)-dG(0,0,1).diff(r)+change(0,1)-change(1,0)
    assert sp.cancel(g[0,0]*R-1) == 0
    # R^r_{rTr} vanishes on the background. Divide R_{TrTr} by -det(g).
    lower = h[0,0]*R+g[0,0]*dR
    volume = (inv*h).trace()
    wave = f*(f*O.diff(r,2)-(r+3/r)*O.diff(r)+(1-m/r**2)*O)
    tide = sp.cancel(lower-volume)
    def short(expr):
        return sp.factor_terms(sp.cancel(expr))
    tide = tide.xreplace({a:short(A),b:short(B),c:short(C)}).doit()
    tide = sp.factor_terms(tide)
    # The RR metric may contain two radial derivatives of Omega.
    replace = {O.diff(T,2,r,j): wave.diff(r,j) for j in range(3)}
    result = sp.cancel(tide.xreplace(replace)-expected)
    assert result == 0
    assert sp.cancel(volume.xreplace({a:A,c:C})) != 0
    phi = sp.Symbol("phi")
    assert sp.cancel(expected.subs(O,m*r**sp.Rational(3,2)*phi)
                     +(m+3)*m*phi/(3*r**sp.Rational(7,2))) == 0
    print("Angular Gauss and direct orbit curvature agree, including the frame correction.")


def panel_integrals(count, width):
    """Cumulative integral matrix on uniform nodes with local polynomial panels."""
    # For each stencil offset solve the unscaled integer moment equations.
    moments = sp.Matrix([sp.Rational(1,k+1) for k in range(width)])
    stencils = {}
    J = np.zeros((count+1,count+1))
    for i in range(count):
        start = min(max(i-(width-1)//2,0),count+1-width)
        shift = i-start
        if shift not in stencils:
            V = sp.Matrix(width,width,lambda k,j: (j-shift)**k)
            w = V.inv()*moments
            assert V*w == moments
            stencils[shift] = np.array(w,dtype=float).ravel()/count
        J[i+1,start:start+width] = stencils[shift]
    return np.cumsum(J,axis=0)


def transfer(q, width, reverse=False):
    # Matrix indices run along z-1 and y respectively. z_obs-1 = y.
    t = np.linspace(0.,1.,81)
    J = panel_integrals(80,width)
    d = 0.00016857444798801247
    x = .8 + d/2*(t[None,:]-1-t[:,None])
    P = d*d/4*(440.75/np.sin(x)**2-.25/np.cos(x)**2)
    assert 6.e-6 < P.max() < 6.1e-6
    assert np.linalg.norm(J,np.inf)**2 * P.max() < 1.e-4
    out = np.empty_like(q)
    for j,data in enumerate(q.T):
        field = np.broadcast_to(data,P.shape)
        for _ in range(4):
            integral = J@(P*field)@J.T
            field = data-integral
            if reverse:
                field = field+np.diag(integral)
        out[:,j] = field[0] if reverse else np.diag(field)
    return out


def comparison(previous, current):
    base = np.loadtxt(previous,delimiter=",",skiprows=1)
    tide = np.loadtxt(current,delimiter=",",skiprows=1)
    assert base.shape==(81,4) and tide.shape==(81,9)
    for a in (base,tide):
        assert max(abs(a[:,0]-np.linspace(0.,1.,81)))<1.e-15
        assert np.isfinite(a).all() and (a[0,1:]==0).all()
    ro = np.tan(.8-0.00016857444798801247/2)
    factor = -440*437/(3*ro**3.5)
    q, target = base[:,1:], tide[:,1:4]/factor
    scale = np.max(abs(q),axis=0)

    def error(u,v):
        return np.max(abs(u-v),axis=0)/scale

    omission = error(q,target)
    print("Omitting propagation",omission)
    assert min(omission)>1.e-8
    for width in (9,13):
        forward = error(transfer(q,width),target)
        backward = error(transfer(target,width,True),q)
        print("Stencil",width,"to detector",forward,"to null ray",backward)
        assert max(forward)<1.e-10 and max(backward)<1.e-10


if __name__=="__main__":
    curvature()
    here = Path(__file__).resolve().parent
    comparison(here.parents[1]/"checkpoint_2026_12_27"/"quiet"/"echo.csv",
               here/"tide.csv")
