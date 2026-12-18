"""Independent checks of spherical optics and the two radial frequencies."""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from static_cloud import Cloud

if not __debug__:
    raise RuntimeError("Enable checks")


def algebra():
    r, R, L, E, M, mprime = sp.symbols("r R L E M Mp", positive=True)
    F = 1+r**2-M/r**2
    def dr(z):
        return z.diff(r)+mprime*z.diff(M)
    def check(z):
        assert sp.factor(z)==0
    n = (r+M/r**3)/F
    w = r*n
    # Temporal, radial and angular components of G-6g in mixed indices.
    rho = 3*mprime/(2*r**3)
    check(3*dr(F)/(2*r)+3*(F-1)/r**2-6+rho)
    check(3*F*n/r+3*(F-1)/r**2-6)
    check(F*(dr(n)+n*n)+dr(F)*n/2+(2*F*n+dr(F))/r+
          (F-1)/r**2-6-rho*w/3)
    check(n-dr(F)/(2*F)-mprime/(2*r**2*F))
    check(n-r/(1+r**2)-M*(1+2*r*r)/(r**3*F*(1+r*r)))
    # Orthonormal orbit Hessian of Y with H01=0 by the no-flux equation.
    # Use r here for the moving radius Y. U=D_T Y and W=(D_radial Y)^2.
    U, H00, H11 = sp.symbols("U H00 H11", real=True)
    W = F+U**2
    G00 = -3*H11/r-3*(F-1)/r**2+6
    G11 = -3*H00/r+3*(F-1)/r**2-6
    # Differentiate M=Y^2(1+Y^2-F) using grad F=2 Hess(Y).grad Y.
    check(2*r*(1+2*r*r-F)-2*r*r*H11-2*r**3*G00/3)
    check(2*r*(1+2*r*r-F)*U+2*r*r*H00*U+2*r**3*G11*U/3)
    v2 = L/(r*r+L)
    check(G11.subs(H00,-r-M/r**3))
    dW = 2*U*(-r-M/r**3+W*v2/r)+F.diff(r)*U
    check(dW*(1+L/r**2)-2*L*W*U/r**3)
    # Distinguish the static test frequency from a moving shell.
    j = (r**4+M)/(1-2*M/r**2)
    check(w-j/(r*r+j))
    e2 = F*(1+j/r**2)
    eff = 1+R**2-M/R**2-E*R**2/(R**2+L)
    check(eff.diff(R)+2*(E*R*L/(R**2+L)**2-R-M/R**3))
    fixed = eff.subs({E:e2,L:j})
    check(R**2*(R**2+j)*fixed-(R**2-r**2)**2*(R**2-M*j/r**4))
    check(fixed.diff(R).subs(R,r))
    S = 1-3*M/r**2-M*M/r**6
    check(F*fixed.diff(R,2).subs(R,r)/2-4*S)
    trap = 1+L/r**2
    # V_t''/N^2 at fixed particle angular momentum, N'/N=n.
    curvature = (2*dr(n)+4*n*n)*trap+4*n*trap.diff(r)+trap.diff(r,2)
    check((F**2*curvature/(2*trap)).subs(L,j)-4*S-(1+2*r*r)*mprime/r**3)
    check(F**2*(dr(w)+2*w*(1-w)/r)/r-4*S-(1+2*r*r)*mprime/r**3)
    check(S.subs(M,2*r*r/(3+sp.sqrt(9+4/r**2))))
    # Phase mixing at a tapered edge, including the lapse perturbation.
    check(dr(S).subs(mprime,0)-6*M/r**3-6*M**2/r**7)
    check(n+dr(S/F)*F/(2*S)-dr(S)/(2*S)-mprime/(2*r**2*F))
    A = sp.sqrt(1+L/r**2)
    Zr, eta, h = sp.symbols("Zr eta h", real=True)
    check(A.diff(r)*U*eta+A*(v2*(Zr+U*eta)/r+h)-A*(v2*Zr/r+h))
    print("Static field equations, delay derivative, double root and radial frequencies verified")


a,b = 4.67,4.69
end = 4.695
sensitivity_mass = 9.


def model(n, mass=sensitivity_mass, skew=0):
    r = np.linspace(a,b,n+1)
    t = (r-a)/(b-a)
    return Cloud(r,t**2*(1-t)**2*(1+skew*(1-2*t))/r**3,total_mass=mass)


def independent():
    # Prescribe analytic M/q = 10t^3-15t^4+6t^5 on the annulus.
    # Integrate the original lapse equation and optical time from the collar.
    def rhs(r,y):
        t = np.clip((r-a)/(b-a),0.,1.)
        mass = sensitivity_mass*t**3*(10-15*t+6*t*t)
        F = 1+r*r-mass/r**2
        return [(r+mass/r**3)/F,np.exp(-y[0])/np.sqrt(F)]
    state = [.5*np.log(1+end*end-sensitivity_mass/end**2),0.]
    sol = solve_ivp(rhs,(end,a),state,rtol=1.e-13,atol=1.e-16,
                    method='DOP853',max_step=(b-a)/64)
    assert sol.success
    return np.exp(sol.y[0,-1]),-sol.y[1,-1]-(np.arctan(end)-np.arctan(a))


def kick():
    """Integrate equal-T label derivatives directly, without a phase ansatz."""
    r = b-.0001
    t = (r-a)/(b-a)
    M = t**3*(10-15*t+6*t*t)
    Mp = 30*t**2*(1-t)**2/(b-a)
    L = (r**4+M)/(1-2*M/r**2)
    Lp = (4*r**3+Mp+L*(2*Mp/r**2-4*M/r**3))/(1-2*M/r**2)
    F = 1+r**2-M/r**2
    Fp = 2*r-Mp/r**2+2*M/r**3
    S = 1-3*M/r**2-M**2/r**6
    Sp = 6*M/r**3+6*M**2/r**7-Mp*(3/r**2+2*M/r**6)
    period = np.pi*np.sqrt(F/S)
    limit = period*(Sp/S+Mp/(r**2*F))/2
    assert limit>0

    for speed in (1.e-5,1.e-6):
        E = (F+speed**2)*(1+L/r**2)
        Ep = Fp*(1+L/r**2)+(F+speed**2)*(Lp/r**2-2*L/r**3)

        def rhs(_, state):
            # At the selected label, u=1 and u'=0. X=Y', V=U'.
            y, U, X, V = state
            h = y*y+L
            g = L/(y*h)
            f = E*y*L/h**2-y-M/y**3
            fy = E*L*(L-3*y*y)/h**3-1+3*M/y**4
            fr = (Ep*L+E*Lp)*y/h**2-2*E*y*L*Lp/h**3-Mp/y**3
            return U, f, V+g*X*U, fy*X+fr+g*X*f

        sol = solve_ivp(rhs,(0,2.2*period),[r,speed,1.,0.],events=lambda _,s:s[0]-r,
                        method='DOP853',rtol=1.e-13,atol=1.e-16,max_step=period/100)
        assert sol.success
        X = sol.y_events[0][:,2]
        assert len(X)==5
        increases = np.array([X[2]-1.,X[4]-X[2],X[1]-X[3]])/speed
        assert np.allclose(increases,limit,rtol=1.e-5,atol=0.)
        print('Shear per kick, small-kick limit and three returns',speed,limit,increases)


def optics():
    ref = np.array(independent())
    errors = []
    for n in (64,128,256):
        c = model(n)
        pair = np.array([c.lapse(a),c.delay(a,end)])
        errors.append(np.max(np.abs(pair/ref-1)))
    assert errors[-1]<1.e-8 and errors[-1]<errors[0]/10
    print('M=9, inner lapse and excess time',*ref,'interpolation errors',*errors)
    r = np.linspace(4.66,end,451)
    left,center,right = [model(256,skew=i) for i in (1,0,-1)]
    for l,h in [(left,center),(center,right)]:
        assert min(l.enclosed(r)-h.enclosed(r))>-1.e-12
        assert min(h.lapse(r)-l.lapse(r))>-1.e-13
        assert min(l.delay(r,end)-h.delay(r,end))>-1.e-15
    P = center.mass
    assert np.max(center.speed2(r))<1
    assert np.any(center.radial_frequency2(r)<0)
    r0 = a+.8*(b-a)
    assert center.radial_frequency2(r0)<0<center.radial_frequency2(r0,test=True)
    assert center.radial_frequency2(b)<0 and center.radial_frequency2(b,test=True)<0
    assert model(256,7.).radial_frequency2(r).min()>0
    print('M=9, coordinate frequency squared at r =',r0,
          'for moving shell and test particle',center.radial_frequency2(r0),
          center.radial_frequency2(r0,test=True))
    for mass in [0.,1.e-9,.1,1.,7.,P]:
        c = model(256,mass)
        B = mass/(a*a*(1+a*a))
        if mass>0:
            assert np.all(c.log_factor(r)>=-1.e-15)
            assert np.all(c.log_factor(r)<=-.5*np.log1p(-B)+1.e-14)
            assert c.log_factor(a)>=-.5*np.log1p(-mass/(b*b*(1+b*b)))*(1-1.e-12)
            first = mass*c.linear_delay(r[:-1],end)
            actual = c.delay(r[:-1],end)
            assert np.all((actual/first>=1-1.e-11)&(actual/first<=1/(1-B)+1.e-11))
        else:
            assert np.max(abs(c.delay(r,end)))==0.
        T = c.travel(r,end)
        assert np.max(abs(c.ray_start(end,T)-r))<5.e-14
        print('mass',mass,'central lapse',c.lapse(0.),'excess',c.delay(a,end),
              'linear estimate',mass*c.linear_delay(a,end))
    assert abs(model(256,1.e-9).delay(a,end)/center.linear_delay(a,end)*1.e9-1)<2.e-11
    critical = lambda z: 2*z*z/(3+np.sqrt(9+4/z**2))
    print('radial stability thresholds at the two boundaries',critical(a),critical(b))


if __name__=='__main__':
    algebra()
    kick()
    optics()
