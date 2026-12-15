"""Independent front and interior-wave checks of the implemented traces."""
import numpy as np
from scipy.integrate import solve_ivp
from coupled import MD, MU, path, dust, potential, cumulative


def step(ell, R):
    # A unit step in the exterior input. Test the actual numerical ODE,
    # including acceleration of the dust, without the interior tail.
    m = ell*(ell+2)-3
    d = 2*MD/R**3
    bo,_,v = path(R)
    H = -v/R
    h = 12*MU/(m*R**2+6*MU)
    K0 = .75*d
    K1 = (33/8-1.5*h)*bo/R*d-15*H*d/8+9*d*d/8
    contrast = (potential(R,m)/(1+R*R-MU/R**2)-(m+3.75)/R**2+.25)/4

    def rhs(t, y):
        return np.r_[-path(y[0])[2],dust(m,y[0],y[1:],1.,0.,False)[0]]
    initial = np.r_[R,np.zeros(5)]
    assert dust(m,R,initial[1:],1.,0.,False)[1:]==(0.,1.)
    dx = .0001
    grid = dx*np.arange(5)
    sol = solve_ivp(rhs,(0.,grid[-1]),initial,t_eval=grid,method='DOP853',
                    atol=1.e-20,rtol=5.e-13)
    assert sol.success
    y = np.array([dust(m,z[0],z[1:],1.,0.,False)[1] for z in sol.y.T])
    first = np.dot([-25,48,-36,16,-3],y)/(12*dx)
    second = np.dot([35,-104,114,-56,11],y)/(12*dx**2)
    # Subtract the derivative along coincidence and restore potential contrast.
    np.testing.assert_allclose(first,K0,rtol=1.e-8)
    np.testing.assert_allclose(second+3*H*K0+contrast,K1,rtol=2.e-6)


def interior(ell, n):
    # Independent complex exact solution, GEOMETRY.md. Evolve partial_V at
    # fixed V, inserting only the exact trace and endpoint derivative.
    V = np.linspace(0.,.19,n+1)
    U = -2*np.arctan(4.69)+3*V
    def row(i):
        r = (V[:i+1]-U[i])/2
        wave = (np.exp(1j*(ell+2)*(U[i]+r)) *
                np.sin(r)**(ell+1.5)*np.sqrt(np.cos(r)))
        P = .5*(1j*(ell+2)+(ell+1.5)/np.tan(r)-.5*np.tan(r))*wave
        z = np.tan(r)**2
        return wave,P,-.25*(1+z)*((ell*(ell+2)+.75)/z-.25)
    def flux(data, p):
        wave,_,V4 = data
        c = cumulative(p,np.diff(V[:len(p)]))
        return V4*(wave[-1]+c-c[-1])
    data = row(0)
    p = data[1]
    for i, step in enumerate(np.diff(U),1):
        left = flux(data,p)
        data = row(i)
        right = flux(data,np.r_[p+step*left,data[1][-1]])
        p = np.r_[p+step/2*(left+right[:-1]),data[1][-1]]
    return max(abs(p-data[1]))/max(abs(data[1]))


for ell in (2,12,20,48):
    for R in (4.69,3.,2.12):
        step(ell,R)
    errors = [interior(ell,n) for n in (80,160,320)]
    print(ell,errors)
    assert all(3.6 < a/b < 4.4 for a,b in zip(errors,errors[1:]))
