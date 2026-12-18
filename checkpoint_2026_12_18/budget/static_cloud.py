"""Five-dimensional static p_r=0 cloud. Exterior T is the vacuum collar clock.

Input radii in increasing order, proper density samples in the static frame.
Interpolate r^3 rho with a shape-preserving cubic, zero outside. A prescribed
total_mass rescales that shape. Methods accept scalar or array arguments.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator


class Cloud:
    def __init__(self, r, rho, total_mass=None, kappa2=1., order=12):
        r, rho = np.asarray(r, float), np.asarray(rho, float)
        if (r.ndim != 1 or len(r)<2 or rho.shape != r.shape
                or not np.all(np.isfinite(r)) or not np.all(np.isfinite(rho))
                or r[0]<=0 or np.any(np.diff(r)<=0) or np.any(rho<0)
                or not np.isfinite(kappa2) or kappa2<=0 or order<4):
            raise ValueError("Use positive increasing radii and nonnegative density")
        self.pieces = r.copy()
        self.inner, self.outer = r[0], r[-1]
        self.kappa2 = kappa2
        samples = (2*kappa2/3)*r**3*rho
        self._grad = PchipInterpolator(r, samples, extrapolate=False)
        self._m = self._grad.antiderivative()
        raw = float(self._m(r[-1]))
        M = raw if total_mass is None else float(total_mass)
        if not np.isfinite(raw) or not np.isfinite(M) or M<0 or (raw==0 and M!=0):
            raise ValueError("Inconsistent mass or shape")
        self._raw = raw
        self.mass = self.total_mass = M
        self._scale = M/raw if raw>0 else 0.
        # This conservative sufficient test includes clouds at all donor masses
        # in the benchmark annulus. Beyond it, check compactness separately.
        if M>=self.inner**2*(1+self.inner**2):
            raise ValueError("Outside guaranteed static range of this quadrature")
        self._nodes, self._weights = leggauss(order)
        self._B = self._tail(self._B_density)
        self._extra = self._tail(self._extra_density)

    def _quad(self, fun, a, b):
        h = (b-a)*.5
        x = (a+b)[...,None]*.5+h[...,None]*self._nodes
        return h*np.sum(self._weights*fun(x),axis=-1)

    def _tail(self, fun):
        d = self._quad(fun, self.pieces[:-1], self.pieces[1:])
        return np.r_[np.cumsum(d[::-1])[::-1], 0.]

    def _remaining(self, fun, tail, r):
        i = np.searchsorted(self.pieces,r).clip(1,len(self.pieces)-1)
        return self._quad(fun,r,self.pieces[i])+tail[i]

    def enclosed(self, r):
        r = np.asarray(r,float)
        return self._scale*self._m(np.clip(r, self.inner, self.outer))

    def mass_gradient(self, r):
        r = np.asarray(r,float)
        return np.where((r>=self.inner)&(r<=self.outer), self._scale*self._grad(r), 0.)

    def F(self, r):
        r = np.asarray(r,float)
        return 1+r*r-self.enclosed(r)/np.maximum(r,self.inner)**2

    def _B_density(self, r):
        return .5*self.mass_gradient(r)/(r**2*self.F(r))

    def log_factor(self, r):
        """Return B = log(sqrt(F)/lapse)."""
        r = np.clip(np.asarray(r,float),self.inner,self.outer)
        return self._remaining(self._B_density,self._B,r)

    def lapse(self, r):
        return np.sqrt(self.F(r))*np.exp(-self.log_factor(r))

    def speed2(self, r):
        """r nu' = 3 p_t/rho, timelike circular streams require a value < 1."""
        r = np.asarray(r,float)
        return (r*r+self.enclosed(r)/np.maximum(r,self.inner)**2)/self.F(r)

    def _extra_density(self, r):
        return (np.expm1(self.log_factor(r))+self.enclosed(r)/(r**2*(1+r*r)))/self.F(r)

    def _exterior(self, x):
        r = np.tan(x)
        return self.mass/(r*r*(1+r*r)-self.mass)

    def _extra_coordinate(self, r):
        r = np.asarray(r,float)
        if np.any(r<0) or not np.all(np.isfinite(r)):
            raise ValueError("Use finite, nonnegative areal radii")
        y = np.clip(r,self.inner,self.outer)
        z = -self._remaining(self._extra_density,self._extra,y)
        z += np.expm1(self._B[0])*(np.arctan(np.minimum(r,self.inner))-np.arctan(self.inner))
        z += self._quad(self._exterior,np.arctan(self.outer),np.arctan(np.maximum(r,self.outer)))
        return z

    def delay(self, r1, r2):
        """Signed excess optical time over AdS from r1 to r2."""
        return self._extra_coordinate(r2)-self._extra_coordinate(r1)

    def travel(self, r1, r2):
        return np.arctan(r2)-np.arctan(r1)+self.delay(r1,r2)

    def linear_delay(self, r1, r2):
        """Derivative of the excess time at zero total mass with fixed shape."""
        if self._raw==0:
            raise ValueError("Need a nonzero density shape")
        r1,r2 = np.broadcast_arrays(np.asarray(r1,float),np.asarray(r2,float))
        if np.any(r1<0) or np.any(r2<0):
            raise ValueError("Use nonnegative radii")
        p = self.pieces
        def j(y):
            return 1/(y*y*(1+y*y))
        def bh(y):
            return .5*j(y)*self._grad(y)/self._raw
        def advance(y):
            return j(y)*self._m(y)/(self._raw*(1+y*y))+(np.arctan(y)-np.arctan(self.inner))*bh(y)
        tail, second = self._tail(bh), self._tail(advance)

        def to_edge(y):
            z = np.clip(y,p[0],p[-1])
            dt = np.arctan(y)-np.arctan(p[0])
            inside = self._remaining(advance,second,z)-dt*self._remaining(bh,tail,z)
            outside = self._quad(lambda x: j(np.tan(x)),np.arctan(p[-1]),
                                 np.arctan(np.maximum(y,p[-1])))
            return inside-outside
        return to_edge(r1)-to_edge(r2)

    def radial_frequency2(self, r, *, test=False):
        """Static-time frequency squared for shell motion or a static test orbit.

        Defined only where the circular orbit is timelike. This does not
        imply a self-consistent dynamical response of the signal material.
        """
        r = np.asarray(r,float)
        m = self.enclosed(r)
        if np.any(r<=0) or np.any(2*m>=r*r):
            raise ValueError("Use positive radii with timelike circular motion")
        value = 4*(1-3*m/r**2-m*m/r**6)
        if test:
            value += (1+2*r*r)*self.mass_gradient(r)/r**3
        return value*np.exp(-2*self.log_factor(r))

    def ray_start(self, r_end, T):
        """Invert travel from a nonnegative starting radius to r_end."""
        T = np.asarray(T,float)
        top = np.arctan(r_end)
        if not np.all(np.isfinite(T)) or np.any(T<0) or np.any(T>self.travel(0.,r_end)):
            raise ValueError("The requested ray extends outside the nonnegative radial domain")
        goal = top-T
        x = np.maximum(goal,0.)
        for _ in range(20):
            r = np.tan(x)
            dx = (goal-x+self.delay(r,r_end))*self.lapse(r)*np.sqrt(self.F(r))/(1+r*r)
            x = np.clip(x+dx,0.,top)
            if np.all(abs(dx)<2.e-15):
                return np.tan(x)
        raise ArithmeticError("Optical ray inversion did not converge")
