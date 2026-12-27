"""Independent short-time coefficients on a grid different from the wave solution."""
import numpy as np
from front import forward, grid, vacuum, interpolate, COLLAR, CLOUD, WIDTH, mass


def expansion(ell,n=26,ns=72):
    k = ell*(ell+2)
    m = k-3
    z,J,_,s,y,_ = vacuum(k,n,ns)
    # At each collar event, integrate in time at its fixed spatial coordinate.
    pts = COLLAR+WIDTH*(z[:,None]-z[None,:])/2
    data = interpolate(s,y,pts)
    fifth = np.linalg.matrix_power(WIDTH*J,5)@data
    seventh = (WIDTH*J)@(WIDTH*J)@fifth
    ninth = (WIDTH*J)@(WIDTH*J)@seventh
    t,_,_,w = grid(90)
    x = CLOUD[0]+(CLOUD[1]-CLOUD[0])*t
    r = np.tan(x)
    f = 1+r*r
    a = 1+r*r/(3*f)
    A = (k-6)/3
    V = (k+.75)*f/r**2-f/4
    Vx = -2*(k+.75)*f/r**3-r*f/2
    Vxx = 2*(k+.75)*f*(r*r+3)/r**4 - f*(1+3*r*r)/2
    def denominator(sigma):
        B = f*a*(r-3*f*sigma/r)
        c = 3*B/r-k*f*sigma/r**2
        return A+c,A*c-2*m*B/r
    a0,b0 = denominator(0)
    a1,b1 = denominator(1)
    S = A+3*f-2*r**2
    n1 = -2*S-4*r**2
    n2 = S**2+r*Vx-4*r**2*V
    c2 = n1+a0+a1-V/2
    c4 = n2+a0*a0+a0*a1+a1*a1-b0-b1+n1*(a0+a1)-(n1+a0+a1)*V/2+(3*V*V-Vxx)/8
    density = -k*m*w*mass(t)*f*f*a/(2*r**7)
    return [(density@p)[:,None]*h.diagonal() for p,h in
            [(np.ones_like(c2),fifth),(c2,seventh),(c4,ninth)]]


if __name__=='__main__':
    for ell in (20,48,96):
        terms = expansion(ell)
        _,signal,_ = forward(ell,26,72)
        errors = [np.max(abs((signal-sum(terms[:i]))),axis=1)/np.max(abs(signal),axis=1)
                  for i in (1,2,3)]
        print(ell,errors)
        assert 1.e-7 < max(errors[0]) < 3.e-5
        assert max(errors[1]) < 3.e-10 and max(errors[2]) < 3.e-13
