"""TT gravitational transmission from an initial profile to a moving wall.

Fields are rescaled by r**(3/2). All exterior times/frequencies use the
clocks of the previous full pulse study. kappa_5 squared is one.
"""
from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid, cumulative_simpson

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'budget'))
from budget import CAP, B0, costs, reference, Cloud
from timing import CoreRays, MU, RE, rr
from transport import Triangle, iterate, norm, primitive


def bump(s):
    x = np.clip(s,0,1)
    return (4*x*(1-x))**6


@lru_cache(maxsize=6)
def shapes(design='A',steps=240):
    if design not in ('A','B'):
        raise ValueError(design)
    _,r,profiles = costs(.16 if design=='A' else .40,steps,
                          B0 if design=='A' else 6.e-5)
    return r,profiles


def source(name='AC',mass=CAP,steps=240):
    """S = static DEC upper, C = padded clock upper, with mass renormalized."""
    if name not in ('AS','AC','BS','BC'):
        raise ValueError(name)
    r,p = shapes(name[0],steps)
    return Cloud(r,p[int(name[1]=='C')],total_mass=mass)


def vacuum(r,m,k):
    return (1+r*r-m/r**2)*(15/4+(k+.75)/r**2+9*m/(4*r**4))


class Optical:
    """Invert X and integrate potential components in the static core."""
    def __init__(self,c,sub=2):
        self.c = c
        # Quadrature knots include every density knot, with quiet margins.
        knots = np.r_[np.linspace(4.66,c.inner,401)[:-1],c.pieces,
                      np.linspace(c.outer,RE,401)[1:]]
        r = np.interp(np.arange(sub*(len(knots)-1)+1)/sub,
                      np.arange(len(knots)),knots)
        X = -c.travel(r,RE)
        self.radius = CubicSpline(X,r,extrapolate=False)
        self.beta = CubicSpline(r,c.log_factor(r),extrapolate=False)
        self.X = X
        f = c.F(r)
        ratio = np.exp(-c.log_factor(r))
        rho = 1.5*c.mass_gradient(r)/r**3
        data = np.array([1/r**2,15/4+.75/r**2+2.25*c.enclosed(r)/r**4,rho])
        raw = cumulative_simpson(data*ratio,x=r,axis=1,initial=0.)
        self.moments = CubicSpline(r,(raw[:,[-1]]-raw).T,extrapolate=False)
        assert np.min(f)>0 and c.outer<RE

    def pieces(self,x):
        r = self.radius(x)
        if not np.all(np.isfinite(r)):
            raise ValueError("Outside optical table")
        m = self.c.enclosed(r)
        lapse2 = (1+r*r-m/r**2)*np.exp(-2*self.beta(r))
        rho = 1.5*self.c.mass_gradient(r)/r**3
        return lapse2/r**2,lapse2*(15/4+.75/r**2+2.25*m/r**4),lapse2*rho

    def integral(self,ra,rb,k,chi):
        diff = (self.moments(ra)-self.moments(rb)).T
        return k*diff[0]+diff[1]+(2*chi-.5)*diff[2]


def exterior_integral(left,right,m,k):
    return ((k+.75)*(1/left-1/right)+15/4*(right-left)
            +.75*m*(1/left**3-1/right**3))


class Window:
    """Common labels use proper time of the receiving wall."""
    def __init__(self,c,n=200,sub=2,times=None):
        self.opt = Optical(c,sub)
        self.mass = c.total_mass
        ref = reference()
        if times is None:
            times = np.linspace(0.,ref.t[-1],n+1)
        self.t = t = np.array(times)
        self.n = len(t)-1
        rays = CoreRays(ref)
        self.U = CubicSpline(ref.t,ref.U)(t)
        self.V = CubicSpline(ref.t,ref.V)(t)
        self.du = CubicSpline(ref.t,rays.udot)(t)
        u = CubicSpline(ref.t,rays.u)(t)
        d = self.dust = self._march(u,self.mass)
        self.u0 = self._march(u,0.).L
        self.z = (self.u0-self.u0[0])/np.ptp(self.u0)
        self.ui = d.L
        self.vi = 2*d.Ti-d.L
        self.cut = self.U+2*rr.tortoise(d.R,MU)
        assert all(np.all(np.diff(x)>0) for x in (self.U,self.V,self.ui,self.vi,self.cut))
        assert self.cut[-1]<self.V[0] and self.vi[0]>-self.ui[0]
        assert min(d.R)>c.outer
        self.a = rr.radial()(rr.OFFSET+(self.U-self.V)/2)
        assert max(abs(rr.tortoise(self.a,MU)-(self.V-self.U)/2))<1.e-11
        self.start = self.opt.radius(-d.L)
        self.dui = d.K*self.du
        bo = np.sqrt(1+d.R**2-MU/d.R**2+d.speed**2)
        dtau = (bo-d.speed)*self.du
        self.gd = 1.5*d.m*dtau/d.R**3
        self.gw = 1.5*(1/self.du+(1+self.a**2-MU/self.a**2)*self.du)/(2*self.a)
        self.factor = .5*(self.a[0]/self.a)**1.5

    @staticmethod
    def _march(u,m):
        from timing import march
        return march(u,m)

    def data(self,align='fixed'):
        old = np.arctan(RE)-np.arctan(self.start)
        if align=='fixed':
            return bump((old-self.u0[0])/np.ptp(self.u0))
        if align=='front':
            # Translate the entire initial pattern in arctan r.
            return bump((old-old[0])/np.ptp(self.u0))
        if align=='scale':
            return bump((old-old[0])/np.ptp(old))
        if align=='rays':
            return bump(self.z)
        raise ValueError(align)

    def diagonal(self,k,chi):
        """Wall Ψ/2, regular response on the arrival diagonal, per wall time."""
        d = self.dust
        core = self.opt.integral(self.start,d.R,k,chi)
        gap = exterior_integral(d.R,self.a,MU,k)
        return self.gd+self.gw-.5*(self.dui*core+self.du*gap)


class Transmission:
    """Direct interval. Boundary iterations exchange integrated derivatives."""
    def __init__(self,w,ell=20,chi=.25):
        self.w = w
        k = ell*(ell+2)
        self.k,self.chi = k,chi
        n = w.n
        radius = rr.radial()
        def outside(u,v):
            return vacuum(radius(rr.OFFSET+(u-v)/2),MU,k)/4
        def inside(u,v):
            a,b,d = w.opt.pieces(np.minimum((v-u)/2,0.))  # discard unused upper triangle
            return (a*k+b+(2*chi-.5)*d)/4
        self.wall = Triangle(w.U,w.V,outside)
        self.donor = Triangle(w.ui,w.vi,inside)
        self.vgap = np.r_[w.cut,np.linspace(w.cut[-1],w.V[0],2*n+1)[1:]]
        self.vcore = np.r_[-w.ui[::-1],np.linspace(-w.ui[0],w.vi[0],3*n+1)[1:]]
        self.pg = outside(w.U[:,None],self.vgap[None,:])
        self.pc = inside(w.ui[:,None],self.vcore[None,:])
        self.edge = (np.arange(n+1),np.arange(n,-1,-1))
        self.front = np.maximum(0,n-np.arange(len(self.vcore)))
        assert np.all(np.isfinite(self.pg)) and np.all(np.isfinite(self.pc))

    def solve(self,p):
        w = self.w
        if p.shape!=w.t.shape or abs(p[0])>1.e-12:
            raise ValueError('Expected a quiet front')
        # Unknowns outside a triangle cancel by endpoint subtraction.
        free = p[:,None]
        def core(phi):
            a = primitive(self.pc*phi,self.vcore,1)
            raw = primitive(a[self.edge][:,None]-a,w.ui)
            return free+raw-raw[self.front,np.arange(len(self.front))][None,:]
        phi = iterate(free,core)
        incoming = phi[:,-1].copy()
        del phi

        def annulus(D):
            def gap(field):
                q = primitive(self.pg*field,w.U)
                c = primitive(q,self.vgap,1)
                return (D+c.diagonal())[:,None]-c
            ann = iterate(D[:,None],gap)
            back = -primitive(primitive(self.pg*ann,w.U).diagonal(),w.cut)
            return back,ann[:,-1]

        def match(D):
            left = self.donor.solve(D,incoming,False)
            right,_ = annulus(D)
            return left+right+primitive(w.gd*D,w.t)
        D = iterate(incoming,match)
        back,incident = annulus(D)

        def wall(B):
            direct = self.wall.solve(B,incident,False)
            return 2*direct+primitive(w.gw*B,w.t)
        B = iterate(2*incident,wall)
        self.residuals = norm(match(D)-D),norm(wall(B)-B)
        self.D,self.B,self.reflected = D,B,back
        return B*w.factor
