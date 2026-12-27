"""Reflected difference for a separate annulus, on an outgoing characteristic."""
import numpy as np
from numpy.polynomial import legendre as leg
from front import WIDTH, grid, interpolate, material, mass, potential, vacuum


def project(t,values):
    """Interpolate first coordinate of tabulated fields in [0,1]."""
    return np.linalg.solve(leg.legvander(2*t-1,len(t)-1),values)


def echo(ell=20,n=20,ns=56,count=80,a=.8,d=WIDTH):
    k = ell*(ell+2)
    z,J,_,w = grid(n)
    endpoint = np.linspace(0.,1.,count+1)
    out = np.zeros((3,count+1))
    for i,Y in enumerate(endpoint[1:],1):
        # Recompute motion only over the illuminated interval. Rescaling prevents
        # interpolation errors from later times swamping the tiny onset.
        tau,H,_,s,y,yx = vacuum(k,n,ns,d,span=Y)
        x = a+d*tau/2
        sh = x[None,:]+d*tau[:,None]/2
        D,E = material(k,x,d,H,interpolate(s,y,sh),interpolate(s,yx,sh))
        co = [project(z,project(z,f).T).T for f in (D,E)]
        # Backward Riemann solution on the rectangle ending at z=1 and y=Y.
        # Here y=(v-u0-2a)/d, not the incident master field.
        radius = a+.5*d*(Y*z[None,:]-z[:,None])
        h = d*d*potential(radius,k)/4
        Q = w[None,:]-J
        R = np.ones_like(h)
        for _ in range(6):
            R = 1-Y*Q@(h*R)@Q.T
        assert np.max(abs(R-1+Y*Q@(h*R)@Q.T)) < 4e-16
        Rz = Y*(h*R)@Q.T
        Ry = Q@(h*R)
        # Integrate over b in [0,Y] and launch time t in [0,Y-b].
        b = Y*z
        q = Y-b
        t = q[:,None]*z[None,:]
        B = np.broadcast_to(b[:,None],t.shape)
        r = np.tan(a+.5*d*b)
        f = 1+r*r
        dhat,ehat = [leg.legval2d(2*t/Y-1,2*B/Y-1,c) for c in co]
        de = leg.legval2d(2*q/Y-1,2*b/Y-1,co[0])
        A = leg.legvander(2*t-1,n-1)
        C = leg.legvander(2*(t+B)/Y-1,n-1)
        def retarded(v):
            mat = project(z,project(z,v).T).T
            return np.sum((A@mat)*C,axis=-1)
        integral = d*retarded(R)*ehat+retarded(Rz-Ry)*dhat
        kernel = 3/(4*f*r**3)*(de+q*(integral@w))
        out[:,i] = mass(b)@(Y*w*kernel)
    return endpoint,out


if __name__=='__main__':
    import sys
    t,Y = echo()
    np.savetxt(sys.stdout,np.column_stack([t,Y.T]),delimiter=',',fmt='%.16g',
               header='return_fraction,inner,middle,outer',comments='')
