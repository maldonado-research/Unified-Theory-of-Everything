"""Static tensor interface. Compare two independent radial integrations and scaling limits."""
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

R = 4.686
L = 20*22


def algebra():
    r, N, m, dm, chi, p, k = sp.symbols("r N m dm chi p k",positive=True)
    f = 1+r*r-m/r**2
    rho = 3*dm/(2*r**3)
    nu_r = (r+m/r**3+r*p/3)/f
    ddr = N**2*(nu_r*f+(f.diff(r)+f.diff(m)*dm)/2)
    U = N**2*(k/r**2+2*chi*rho)+3*ddr/(2*r)+3*N**2*f/(4*r**2)
    reduced = N**2*(sp.Rational(15,4)+(k+sp.Rational(3,4))/r**2+
                    9*m/(4*r**4)+(2*chi-sp.Rational(1,2))*rho+p/2)
    assert sp.simplify(U-reduced)==0

    a,d,q0,q1 = sp.symbols("A D q0 q1",positive=True)
    Sigma = 3*(a-d)/r
    jump = 2*chi*d*Sigma + 3*d*(d-a)/(2*r)
    assert sp.expand(jump-d*Sigma*(2*chi-sp.Rational(1,2)))==0
    ref = (jump+sp.I*(q0-q1))/(sp.I*(q0+q1)-jump)
    assert sp.simplify(1-ref*sp.conjugate(ref)-
                       q1*(1+ref)*(1+sp.conjugate(ref))/q0)==0


def shape(s, mode):
    # P, P' on the layer. A twice differentiable polynomial join or an abrupt density edge.
    if mode=='linear':
        return s,1.
    assert mode=='quintic'
    return s**3*(10-15*s+6*s*s),30*s**2*(1-s)**2


def geom(r,m,N):
    return N*N*(3.75+(L+.75)/r**2+2.25*m/r**4)


def shell(M,chi):
    A,D = np.sqrt(1+R*R),np.sqrt(1+R*R-M/R**2)
    Sigma = 3*M/(R**3*(A+D))
    return A,D,Sigma,D*(2*chi-.5)*Sigma,2.25*D*D*M/R**4


def thin(M,chi,omega):
    _,D,_,lam,step = shell(M,chi)
    k0,k1 = np.sqrt(omega*omega-geom(R,np.array([0.,M]),D))
    ref = (lam+1j*step/(k0+k1))/(1j*(k0+k1)-lam)
    return ref,1+ref


def smooth(M,chi,w,omega,mode,original=False):
    # Shoot a transmitted unit amplitude inward. The exterior data use
    # constant-potential ports at both endpoints, even for the linear ramp.
    a,b = R-w/2,R+w/2
    D = np.sqrt(1+b*b-M/b**2)
    v = geom(b,M,D)
    k1 = np.sqrt(omega**2-v)
    scale = omega**(2 if chi==.25 else 1)
    d1 = v/(2*omega*(omega+k1))
    if original:
        # State h, r^3 h_X in divergence form, derived from canonical port data.
        init = [D,0.,b**-1.5,b**1.5*(1j*k1-1.5*D*D/b)]
    else:
        # Unknowns scale*(alpha-1), scale*beta, phase referred to right port.
        init = [D,0.,-scale*d1,scale*d1]

    def rhs(s,y):
        N,x,u,v = y
        p,dp = shape(s,mode)
        r,m = a+w*s,M*p
        F = 1+r*r-m/r**2
        nu = (r+m/r**3)/F
        rho = 1.5*M*dp/(w*r**3)
        xs = 1/(N*np.sqrt(F))
        if original:
            du = w*xs*v/r**3
            dv = w*xs*r**3*(N*N*(L/r**2+2*chi*rho)-omega**2)*u
        else:
            V = geom(r,m,N)+N*N*(2*chi-.5)*rho
            e = np.exp(2j*omega*w*x)
            du = w*xs*V/(2j*omega)*(scale+u+v/e)
            dv = -e*du
        return [w*nu*N,xs,du,dv]

    sol = solve_ivp(rhs,(1.,0.),np.array(init,complex),method="DOP853",
                    rtol=2.e-13,atol=2.e-15,max_step=.025)
    assert sol.success
    N,x,u,v = sol.y[:,-1]
    V0 = geom(a,0,N)
    k0 = np.sqrt(omega**2-V0)
    if original:
        psi = a**1.5*u
        deriv = v/a**1.5+1.5*N*np.sqrt(1+a*a)/a*psi
        inc,back = .5*(psi+deriv/(1j*k0)),.5*(psi-deriv/(1j*k0))
    else:
        d0 = V0/(2*omega*(omega+k0))
        z = np.exp(1j*omega*w*x)
        left,right = z*(1+u/scale),v/(z*scale)
        inc = ((1-d0)*left-d0*right)/(1-2*d0)
        back = ((1-d0)*right-d0*left)/(1-2*d0)
    ref,tr = back/inc,1/inc
    assert abs(abs(ref)**2+(k1/k0)*abs(tr)**2-1)<3.e-11
    return ref,tr


def form(M,z,mode):
    # Compute the two normalized transforms by quadrature.
    A,D,_,_,_ = shell(M,0)
    t,weights = np.polynomial.legendre.leggauss(48)
    s = (1+t)/2
    P,dp = shape(s,mode)
    y = s[:,None]*s[None,:]
    tau = s/(2*D)*((1+R*R-M*shape(y,mode)[0]/R**2)**(-.5) @ weights)
    d = np.sqrt(1+R*R-M*P/R**2)
    base = .5*weights*dp*np.exp(2j*z*tau)
    return np.array([np.sum(base*(A+D)/(2*d)),np.sum(base)])


def crossover(M,mode,z):
    target = form(M,z,mode)
    if mode=='linear':
        A,D,_,_,_ = shell(M,0)
        assert abs(z*2/(D*(A+D))-np.pi)<1.e-14
        assert abs(target[0])<1.e-13
        assert abs(target[1]-1j*(A-D)/(np.pi*(A+D)))<1.e-13
    for j,chi in enumerate([0.,.25]):
        _,_,_,lam,step = shell(M,chi)
        errors = []
        for omega in (1.e5,1.e6,1.e7):
            ref,_ = smooth(M,chi,z/omega,omega,mode)
            scaled = ref*(2j*omega/lam if j==0 else 4*omega**2/step)
            errors.append(abs(scaled-target[j]))
        print("joint",mode,chi,"target",target[j],"errors",*errors)
        assert np.all(np.array(errors[1:])<.12*np.array(errors[:-1]))
        assert errors[-1]<.0005


def check():
    algebra()
    for M in (.09395990584338171,9.):
        for chi in (0.,.25,.5):
            exact = thin(M,chi,100.)
            errors, reflected = [], []
            paired = thin(M,.5-chi,100.)
            assert np.max(abs(np.conjugate(exact)-paired))<1.e-13
            for w in (1.e-3,1.e-4,1.e-5,1.e-6):
                a = np.array(smooth(M,chi,w,100.,"quintic"))
                b = np.array(smooth(M,chi,w,100.,"quintic",True))
                assert max(abs(a-b))<2.e-12
                errors.append(max(abs(a-exact)))
                reflected.append(abs(a[0]-exact[0]))
            print("shell",M,chi,"local reflection power",abs(exact[0])**2,
                  "transmission phase",np.angle(exact[1]),"reflected errors",*reflected)
            assert np.all(np.array(reflected[1:])<.105*np.array(reflected[:-1]))
            assert reflected[-1]<2.3e-9
            assert np.all(np.array(errors[1:])<.105*np.array(errors[:-1]))
            assert errors[-1]<5.e-6
    M = 9.
    A,D,_,_,_ = shell(M,0)
    crossover(M,"quintic",40.)
    crossover(M,"linear",np.pi*D*(A+D)/2)


if __name__=="__main__":
    check()
