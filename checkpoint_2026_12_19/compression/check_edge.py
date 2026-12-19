"""Check the constraint factors, tidal split and elastic stability tests in EDGE.md."""
from fractions import Fraction as Q
from pathlib import Path
import sys

import numpy as np
import sympy as sp
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.special import roots_legendre


def zero(e):
    assert sp.factor(e) == 0, e


def constraints():
    r, mass, k, g, rho, N = sp.symbols("r M k g rho N", positive=True)
    C, H, Hp, Vp, d0 = sp.symbols("C H Hp Vp d0")
    t, tp, b, bp, A, vr, ve = sp.symbols("t tp b bp A vr ve")
    F = 1+r*r-mass/r**2
    def dr(u):
        return u.diff(r)+u.diff(mass)*2*g*r**3*rho/3
    p = rho*(r*r+mass/r**2)/(3*F)
    V = -6*Hp+6*(C-H)/r
    alpha = 2*k/r**2+6+6*mass/r**4
    gamma = 3/r+(k+g*rho*r*r)/(3*F*r)
    d = k-3+6*mass/r**2+g*rho*r*r
    L = F*V+r*alpha*H
    Lp = dr(F)*V+F*Vp+dr(r*alpha)*H+r*alpha*Hp
    energy = (F*Vp+(3*F/r+dr(F)/2)*V+k/r**2*(2*C+4*H)
              +3*dr(F)*C/r-6*(2*(1-F)/r**2-dr(F)/(2*r))*H
              -2*g*(-rho*C-3*(rho+p)*H+d0))
    zero(energy-(Lp+gamma*L-2*k*d*H/(3*r*r*F)-2*g*d0))
    S0, SA = g*rho*vr/(N*F), g*(rho+p)*r*r*ve/N
    Sr = S0+2*g*rho*t/F
    radial = -3*bp+3*(A-b)/r-k*t/(F*r*r)-Sr
    angular = tp+(3/r-dr(F)/(2*F))*t-A-2*b-SA
    momentum = tp-b-r*bp+2*(t-r*b)/r-d*t/(3*F*r)-r*S0/3-SA
    zero(momentum-angular-r*radial/3)
    # Curvature contraction in the common normal frame, absorbing g in stress.
    q = sp.Symbol("q")
    metric = sp.diag(-1, 1, 1, 1, 1)
    stress = sp.diag(0, 0, q, q, q)
    ricci = stress-metric*(metric*stress).trace()/3
    tide = -ricci[1:, 1:]
    zero(ricci[0, 0]-tide.trace())
    weyl = (tide+(ricci[1:, 1:]-ricci[0, 0]*sp.eye(4))/3
            -(metric*ricci).trace()*sp.eye(4)/12)
    assert tide == sp.diag(q, 0, 0, 0)
    assert weyl == sp.diag(q/2, -q/6, -q/6, -q/6)
    print("Hamiltonian and momentum with sources, tidal and Weyl differences verified")


def constitutive():
    a, chi, c, j, h, R = sp.symbols("a chi c j h R")
    # Differentiate the material-coordinate energy for any 4x4 deformation.
    D = sp.Matrix(4, 4, sp.symbols("D0:16"))
    b1 = -D-D.T
    b2 = 2*(D**2+D*D.T+D.T**2)
    q1, q2 = b1[1:, 1:], b2[1:, 1:]
    n1 = q1.trace()/2
    n2 = (q2-q1*q1).trace()/2+n1*n1
    w1 = b1[0, 0]/2+a*n1
    w2 = (b2[0, 0]/2+chi*q2.trace()/2+(a-chi)*(n2+c*n1**2)
          +(R-1)*b1[0, 0]**2/4+h*b1[0, 0]*n1+j*b1[0, 1:].dot(b1[0, 1:]))
    hess = w2+2*w1*D.trace()+D.trace()**2-(D*D).trace()
    d, S = D[0, 0], D[1:, 1:]
    p, v, t = D[0, 1:].T, D[1:, 0], S.trace()
    expected = (R*d*d+(1+j)*p.dot(p)+(a+j)*v.dot(v)+chi*(S*S.T).trace()
                +c*(a-chi)*t*t+(a-1+chi)*((S*S).trace()-t*t)
                -2*(a-h)*d*t+2*(a+j)*p.dot(v))
    zero(hess-expected)
    # Diagonal b and three independent angular eigenvalues.
    b, x, y, z = sp.symbols("b x y z", positive=True)
    Z, C, eps = sp.symbols("Z C eps")
    n = sp.sqrt(x*y*z)
    W = (1+(b-1)/2+chi*(x+y+z-3)/2+(a-chi)*(n**(1+c)-1)/(1+c)
         +(R-1)*(b-1)**2/8+h*(b-1)*(n-1)/2)
    path = {b: 1-2*C*eps, **{i: 1+2*Z*eps/3 for i in (x,y,z)}}
    gradient = lambda u: u.subs(path).diff(eps).subs(eps, 0)
    B = chi+c*(a-chi)
    zero(gradient(W)-(-C+a*Z))
    zero(gradient(2*b*W.diff(b)-W)-(-R*C+(h-a)*Z))
    zero(gradient(2*x*W.diff(x)-W)-((B-4*chi/3)*Z+(1-h)*C))
    path = {b: 1, x: 1-2*eps, y: 1+2*eps, z: 1}
    zero(gradient(2*x*W.diff(x)-W)+2*chi)

    # The upper endpoint controls the weighted estimate.
    pi = sp.Symbol('pi', nonnegative=True)
    ratio = (a-sp.Rational(5, 6))**3/(sp.Rational(15, 16)*sp.Rational(1, 6)*B)
    worst = ratio.subs({chi: sp.Rational(1, 4), c: sp.Rational(3, 5)})
    assert all(x>0 for x in sp.Poly(sp.fraction(sp.cancel(worst.diff(a).subs(a,1+pi)))[0],pi).all_coeffs())
    zero(worst.subs(a,sp.Rational(4,3))-sp.Rational(8,9))
    print("elastic Hessian, pressures, tensor and edge estimate verified")


def certificate():
    # Bounds over the finite layer, with outward derivative in proper distance.
    r0, r1, cap, k = Q('4.67'), Q('4.69'), Q('0.1'), 440
    flo, fhi = 1+r0**2-cap/r0**2, 1+r1**2
    assert flo>Q('22.8') and Q('4.77')**2<flo and fhi<Q('4.8')**2
    assert 1+(1-cap/r0**2)/r1**2>Q('1.02')**2 and 1+1/r0**2<Q('1.03')**2
    assert r0**2/(3*fhi)>Q('.31') and 2*cap<r0*r0
    xmax = 15*cap/(8*(r1-r0)*r0**2)
    pdmax = Q('4.8')*(2*r1+(1+2*r1**2)*xmax)/(3*flo**2)
    assert pdmax<Q('.1')
    delta = k*(r1-r0)/(2*r0*r0*Q('4.77'))
    assert delta<Q('.043') and 2*delta+Q('.03')<Q('.12')
    limit = (-Q('.31')*k/r1**2+Q(4,3)*Q('1.58')**2
             +3*Q('1.03')*Q('.12')*Q(20,9)+3*Q('1.03')*Q('.1'))
    assert limit<-Q('1.7')
    print("universal trial integrand upper bound", float(limit))


inner=4.67
outer=4.69
mid=4.68
q=.0939599058433817
ell=20
k=ell*(ell+2)
m=np.sqrt(k)

def geo(r):
    z=(r-inner)/(outer-inner)
    M=q*z**3*(10-15*z+6*z*z)
    Mp=q*30*z*z*(1-z)**2/(outer-inner)
    x=M/r**2
    xp=Mp/r**2-2*x/r
    F=1+r*r-x
    Fp=2*r-xp
    pi=(r*r+x)/(3*F)
    pi_d=np.sqrt(F)*(2*r*(1-2*x)+(1+2*r*r)*xp)/(3*F**2)
    return F,Fp,pi,pi_d,Mp

def rhs(r,v):
    F,Fp,pi,pip,Mp=geo(r)
    return [3*pi/r,k/(r*r*np.sqrt(F))]
sol=solve_ivp(rhs,(mid,outer),[0,-1.53],method='DOP853',atol=1.e-15,rtol=1.e-13,dense_output=True,max_step=.0001)
neg=solve_ivp(rhs,(mid,inner),[0,-1.53],method='DOP853',atol=1.e-15,rtol=1.e-13,dense_output=True,max_step=.0001)
def fields(r):
    return np.where(r>=mid,sol.sol(np.maximum(mid,r)),neg.sol(np.minimum(mid,r)))
def quotient(r,c,chi):
    N,y=fields(r)
    F,Fp,pi,pid,Mp=geo(r)
    a=1+pi
    B=chi+c*(a-chi)
    h=np.sqrt(F)/r
    return (-pi*k/r**2+(B-4*chi/k)*y*y
            +3*h*(2*y+3*h)*(B-pi-4*chi/3-pi*pi)+3*pid*h)

def integrate(c,chi):
    x,w=roots_legendre(128)
    r=inner+(1+x)*(outer-inner)/2
    F,Fp,pi,pid,Mp=geo(r)
    N,y=fields(r)
    N=np.exp(N+np.log(geo(outer)[0])/2-fields(outer)[0])
    w=w*Mp/np.sqrt(F)
    return np.dot(w,N*quotient(r,c,chi))/np.dot(w,(1+(1+pi)*r*r*y*y/k)/N)

def fd(r,c,chi):
    # Independent coordinate path r→r+ε√F Y, θ→θ+ε y Z/m.
    z,w=roots_legendre(180)
    theta=(z+1)*np.pi/2
    sine=np.sin(theta)
    cot=np.cos(theta)/sine
    w=w*sine**2*np.pi/2
    Y=np.sqrt(2/np.pi)*np.sin((ell+1)*theta)/sine
    Z=(cot*Y-np.sqrt(2/np.pi)*(ell+1)*np.cos((ell+1)*theta)/sine)/m
    Zp=m*Y-2*cot*Z
    assert abs(w@(Y*Y)-1)<1.e-12 and abs(w@(Z*Z)-1)<1.e-12
    F,Fp,pi,pid,Mp=geo(r)
    N,y=fields(r)
    a=1+pi
    def f(h):
        rt=r+h*np.sqrt(F)*Y
        thetat=theta+h*y*Z/m
        Fnew=geo(rt)[0]
        Nnew=fields(rt)[0]
        A=np.sqrt(F/Fnew)*(1+h*Fp/(2*np.sqrt(F))*Y)
        P=-np.sqrt(F/Fnew)*h*m/r*Z
        V=h*m*rt/r**2*Z
        D=rt/r*(1+h*y*Zp/m)
        L=rt/r*np.sin(thetat)/sine
        j=A*D-P*V
        b=(D*D+P*P)/j**2
        Q=(A*A+V*V)/j**2
        cross=-(D*V+A*P)/j**2
        n=np.sqrt(Q)/L**2
        W=(1+(b-1)/2+chi*(Q+2/L**2-3)/2+(a-chi)*(n**(1+c)-1)/(1+c)
           -(b-1)**2/128 +5*(b-1)*(n-1)/12 -5*cross**2/12)
        return np.exp(Nnew-N)*j*L**2*W
    def second(h):
        return w@((f(h)+f(-h)-2*f(0))/(h*h))
    vals=np.array([second(t*1.e-6) for t in (24,12)])
    exact=quotient(r,c,chi)
    return abs((4*vals[1]-vals[0])/3-exact)


def cases():
    from coupling import Launch, density
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_18'/'medium'))
    from waves import source
    launch = Launch(.16)
    # For the dilute test the weight holds the mass SHAPE, but the geometry
    # derivatives must use the zero-mass limit.
    def compare(r, N, M, Mp, wgt):
        x = M/r**2
        xp = Mp/r**2-2*x/r
        F = 1+r*r-x
        pi = (r*r+x)/(3*F)
        pid = np.sqrt(F)*(2*r*(1-2*x)+(1+2*r*r)*xp)/(3*F**2)
        a = 1+pi
        h = np.sqrt(F)/r
        y = cumulative_simpson(k/(r*r*np.sqrt(F)),x=r,initial=0.)
        center = np.interp((r[0]+r[-1])/2,r,y)
        y -= center+1.53
        w = wgt/np.sqrt(F)
        # Bound the value at each sample by independently maximizing over
        # the two angular coefficients in [0,a].
        B = a
        chi = np.where(-4*y*y/k-4*h*(2*y+3*h)>0,a,0)
        term = (-pi*k/r**2+(B-4*chi/k)*y*y
                +3*h*(2*y+3*h)*(B-pi-4*chi/3-pi*pi)+3*pid*h)
        return np.trapezoid(term*w*N,r)/np.trapezoid((1+a*r*r*y*y/k)*w/N,r)
    for key in ['AS','AC','BS','BC','middle']:
        def test(n):
            if key == 'middle':
                z = np.linspace(1.,0.,400*n+1)
                width = launch.front-launch.last
                r = np.tan(launch.front-width*z)
                return compare(r,np.sqrt(1+r*r),0.,0.,density(z)/(width*(1+r*r)))
            r = cloud.pieces
            r = np.interp(np.arange(n*(len(r)-1)+1)/n,np.arange(len(r)),r)
            return compare(r,cloud.lapse(r),cloud.enclosed(r),cloud.mass_gradient(r),
                           cloud.mass_gradient(r))
        if key!='middle':
            cloud = source(key)
        v = np.array([test(n) for n in (1,2,4)])
        print(key,'trial quotient upper estimates',v)
        assert np.all(v < -20.) and abs(v[-1]-v[-2])<.02


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable checks")
    constraints()
    constitutive()
    certificate()
    for c,reference in [(3/5,-81.493227),(14/15,-64.774326)]:
        value = integrate(c,.25)
        error = max(fd(r,c,.25) for r in (4.676,4.68,4.684))
        print(c,'trial quotient',value,'coordinate variation error',error)
        assert abs(value-reference)<1.e-5 and error<8.e-6
    cases()
