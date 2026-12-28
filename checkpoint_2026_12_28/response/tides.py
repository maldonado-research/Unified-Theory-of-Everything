"""First radial tide at a static station. Reuse the quiet-cloud incident wave."""
from pathlib import Path
import sys

import numpy as np
from scipy.special import beta
from numpy.polynomial import legendre as leg

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_27'/'quiet'))
from front import WIDTH, grid, interpolate, iterate, mass, material, potential, vacuum


def relaxing(k,x,d,J,y,yx,rate,depth):
    """Solve the soft state and differences. Rate is lambda*d, depth is the relaxed drop."""
    m = k-3
    r = np.tan(x)
    f = 1+r*r
    a = 1+r*r/(3*f)
    A = (k-6)/3
    B = f*a*r
    G = k/(3*r*f*a)
    force = np.stack([k*f/(3*r**1.5)*(yx+(.5*r+1.5/r)*y),
                      f*k*m/(3*r**3.5)*y])
    J2 = d*d*(J@J)
    def soft(q):
        u,z = q
        return J2@(force+np.stack([A*u-B*z,-2*m*u/r+3*B*z/r]))
    _,z0 = iterate(soft,J2@force)
    # Implicit Volterra solve for the filtered strain U at each fixed radius.
    P = rate*J
    H = np.linalg.solve(np.eye(len(J))+P,P)
    def step(q):
        X,L = q
        dz = G*(L-X)-3*X/r
        pressure = (z0+dz)-depth*(H@(z0+dz))
        return J2@np.stack([A*X-B*dz+3*f*f*a/r*pressure,(2*m*X-k*L)/3])
    X,L = iterate(step,np.zeros_like(force))
    return -2*r**1.5*L/m, 2*r**1.5/m*((1.5*f/r-r)*L+m*(L-X)/(3*r))


def project(t,values):
    """Interpolate first coordinate of tabulated fields in [0,1]."""
    return np.linalg.solve(leg.legvander(2*t-1,len(t)-1),values)


def tides(ell=20,n=20,ns=56,count=80,a=.8,d=WIDTH,rate=4.,depth=.75):
    """Columns by population for laws with and without memory at the same site."""
    k = ell*(ell+2)
    z,J,_,w = grid(n)
    endpoint = np.linspace(0.,1.,count+1)
    out = np.zeros((8,count+1))
    for i,Y in enumerate(endpoint[1:],1):
        # Recompute motion only over the illuminated interval. Rescaling prevents
        # interpolation errors from later times swamping the tiny onset.
        tau,H,_,s,y,yx = vacuum(k,n,ns,d,span=Y)
        x = a+d*tau/2
        sh = x[None,:]+d*tau[:,None]/2
        fields = interpolate(s,y,sh),interpolate(s,yx,sh)
        instant = material(k,x,d,H,*fields)
        delayed = relaxing(k,x,d,H,*fields,rate,depth)
        D,E = [np.concatenate((i,j),axis=0) for i,j in zip(instant,delayed)]

        # Backward Riemann solution on the rectangle ending at z=Z and y=Y.
        # Here y=(v-u0-2a)/d, not the incident master field.
        Z = 1+Y
        radius = a+.5*d*(Y*z[None,:]-Z*z[:,None])
        h = d*d*potential(radius,k)/4
        Q = w[None,:]-J
        R = np.ones_like(h)
        for _ in range(6):
            R = 1-Y*Z*Q@(h*R)@Q.T
        assert np.max(abs(R-1+Y*Z*Q@(h*R)@Q.T)) < 4e-16
        Rz = Y*(h*R)@Q.T
        Ry = Z*Q@(h*R)
        # Integrate over b in [0,Y] and launch time t in [0,Y-b].
        b = Y*z
        q = Y-b
        t = q[:,None]*z[None,:]
        B = np.broadcast_to(b[:,None],t.shape)
        r = np.tan(a+.5*d*b)
        f = 1+r*r
        A = leg.legvander(2*t/Z-1,n-1)
        C = leg.legvander(2*(t+B)/Y-1,n-1)
        def retarded(v):
            mat = project(z,project(z,v).T).T
            return np.sum((A@mat)*C,axis=-1)
        re = d*retarded(R)
        rd = retarded(Rz-Ry)
        for j in (0,4):
            sl = slice(j,j+4)
            ix = slice((j//4)*n,(j//4+1)*n)
            co = [project(z,project(z,u[ix]).T).T for u in (D,E)]
            dhat,ehat = [leg.legval2d(2*t/Y-1,2*B/Y-1,c) for c in co]
            de = leg.legval2d(2*q/Y-1,2*b/Y-1,co[0])
            integral = re*ehat+rd*dhat
            kernel = 3/(4*f*r**3)*(de+q*(integral@w))
            weights = np.vstack((mass(b), b**7*(1-b)**11/beta(8,12)))
            out[sl,i] = weights@(Y*w*kernel)
    ro = np.tan(a-d/2)
    return endpoint, -k*(k-3)*out[[0,1,2,4,5,6,3,7]]/(3*ro**3.5)


if __name__ == '__main__':
    t,M = tides()
    np.savetxt(sys.stdout,np.column_stack([t,M.T]),delimiter=',',fmt='%.16g',
               header='Y,fast_inner,fast_middle,fast_outer,memory_inner,memory_middle,memory_outer,fast_extra,memory_extra',
               comments='')
