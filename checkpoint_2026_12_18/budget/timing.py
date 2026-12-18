"""Static core optics matched through a retuned, collapsing dust donor."""
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'synchronization'))
from predict import rr

MU = rr.MU
RE = rr.PATH['R_emission']
KE = -rr.PATH['dR_ds_emission']
TE = -rr.PATH['last_ray_delay']
UE = TE - rr.tortoise(RE, MU)
BOE = np.sqrt(1 + RE**2 - MU/RE**2 + KE**2)


class Dust(NamedTuple):
    R: np.ndarray
    L: np.ndarray
    K: np.ndarray
    tau: np.ndarray
    Ti: np.ndarray
    speed: np.ndarray
    m: float


class Labels(NamedTuple):
    x: np.ndarray
    r: np.ndarray
    width: np.ndarray


def donor_mass(mass):
    """Rationalized jump at fixed exterior, emission radius and proper speed."""
    return (MU-mass)/(2*(np.sqrt(1+RE**2+KE**2-mass/RE**2)+BOE))


def march(u, mass):
    """Trajectory at exterior retarded labels u=U-U_e. Supports complex steps."""
    m = donor_mass(mass)

    def rhs(_, state):
        r, k = state[:2]
        bo = BOE+m*(1/RE**2-1/r**2)
        bi = bo+2*m/r**2
        ds = bo-k
        g = r+(MU+mass)/(2*r**3)+2*m**2/r**5
        return np.array([-k, g, 1., 1/(bi-k), bi/(1+r*r-mass/r**2)])*ds

    initial = np.array([RE, KE, 0., 0., 0.], dtype=np.result_type(float, mass))
    sol = solve_ivp(rhs, (0.,u[-1]), initial, t_eval=u, method='DOP853',
                    max_step=u[-1]/16, rtol=3.e-13, atol=2.e-18)
    assert sol.success
    r,k,tau,L,Ti = sol.y
    bo = BOE+m*(1/RE**2-1/r**2)
    bi = bo+2*m/r**2
    assert np.max(abs(bo**2-k**2-(1+r**2-MU/r**2)))<3.e-12
    assert np.max(abs(bi**2-k**2-(1+r**2-mass/r**2)))<3.e-12
    return Dust(r,L,(bo-k)/(bi-k),tau,Ti,k,m)


class CoreRays:
    """Reuse the free outer receiver at fixed exterior mass."""
    def __init__(self, receiver):
        self.t = receiver.t
        self.u = receiver.U-UE
        if min(self.u)<=0 or not np.all(np.diff(self.u)>0):
            raise ValueError("Require ordered rays after the emission ray")
        self.h = getattr(receiver, 'h', rr.WIDTH/(.01*receiver.init[4]**2))
        bo,_,k = rr.path(receiver.R)
        # The receiver was initialized with the old zero-core dust.
        # Undo that dust's proper-time factor to recover dU_wall/dt.
        self.udot = receiver.ds/(bo-k)

    def dust(self, mass):
        if not 0<=mass<MU:
            raise ValueError("Need a positive dust jump and nonnegative cloud mass")
        return march(self.u, mass)

    def map(self, cloud=None):
        """Required launch labels and local width in the arctan(r) chart."""
        if cloud is None:
            d = self.dust(0.)
            x = np.arctan(RE)-d.L
            return Labels(x, np.tan(x), self.h*self.udot*d.K)
        d = self.dust(cloud.total_mass)
        if cloud.outer>=min(d.R):
            raise ValueError("Cloud must remain strictly inside the donor")
        r = cloud.ray_start(RE,d.L)
        w = self.h*self.udot*d.K*cloud.lapse(r)*np.sqrt(cloud.F(r))/(1+r*r)
        return Labels(np.arctan(r),r,w)

    def delay(self, cloud):
        """Wall proper-time delay if the zero-mass first front is left in place."""
        d = self.dust(cloud.total_mass)
        if cloud.outer>=min(d.R):
            raise ValueError("Cloud must remain strictly inside the donor")
        L0 = self.dust(0.).L[0]
        # Separate off the old arctangent travel time to resolve small shifts.
        need = L0-d.L[0]+cloud.delay(np.tan(np.arctan(RE)-L0),RE)
        if not 0<=need<=d.L[-1]-d.L[0]:
            raise ValueError("First arrival outside the receiver window")
        return float(CubicSpline(d.L-d.L[0],self.t-self.t[0])(need))

    def variation(self):
        """First variation of the donor data with respect to M_c at zero."""
        eps = 1.e-20
        return Dust(*(np.imag(a)/eps for a in march(self.u,1j*eps)))

    def optical_derivative(self, B, I):
        """Input the two optical integrals B(r), I(r) at the unperturbed labels."""
        labels, dm = self.map(), self.variation()
        x = I-dm.L
        return Labels(x, (1+labels.r**2)*x, self.h*self.udot*dm.K-B*labels.width)

    def shell_derivative(self, radius):
        """Limit of thin smooth shells centered at a fixed radius."""
        if not 0<radius<min(self.dust(0.).R):
            raise ValueError("Require a vacuum collar")
        r = self.map().r
        C = lambda s: 1/(s*s*(1+s*s))
        H = lambda s: -1/s-1.5*np.arctan(s)-.5*s/(1+s*s)
        B = np.where(r>=radius,C(r),.5*C(radius))
        I = H(RE)-H(np.maximum(radius,r))+.5*C(radius)*np.maximum(0,np.arctan(radius)-np.arctan(r))
        return self.optical_derivative(B,I)

    def derivative(self, cloud):
        """Vary M_c at zero with the radial shape of a smooth cloud fixed."""
        mass = cloud.total_mass
        if not 0<mass<MU or cloud.outer>=min(self.dust(0.).R):
            raise ValueError("Need a positive reference profile and a vacuum collar")
        r = self.map().r
        # Integrate B and I in a single pass, splitting at all profile knots.
        grid = np.unique(np.r_[r, cloud.pieces, RE])
        grid = grid[grid>=min(r)]
        mid = (grid[1:]+grid[:-1])/2
        span = np.diff(grid)/2
        z,w = np.polynomial.legendre.leggauss(8)
        s = mid[:,None]+span[:,None]*z
        p = cloud.enclosed(s)/mass
        pp = cloud.mass_gradient(s)/mass
        C = 1/(s*s*(1+s*s))
        def integrate(y):
            cells = span*(y@w)
            return np.cumsum(cells[::-1])[::-1][np.searchsorted(grid,r)]
        tail = integrate(.5*C*pp)
        I = integrate(C*(p/(1+s*s)+.5*np.arctan(s)*pp))-np.arctan(r)*tail
        B = cloud.enclosed(r)/mass/(r*r*(1+r*r))+tail
        return self.optical_derivative(B,I)

    def shell(self, mass, radius):
        """Exact static optical limit for a thin shell. Use off the shell."""
        d = self.dust(mass)
        if not 0<radius<min(d.R) or mass>=radius**2*(1+radius**2):
            raise ValueError("Require a vacuum collar")
        C = lambda s: 1/(s*s*(1+s*s))
        n = np.sqrt(1-mass*C(radius))
        collar = rr.tortoise(RE,mass)-rr.tortoise(radius,mass)
        outer = d.L<=collar
        left,right = np.full_like(d.L,radius),np.full_like(d.L,RE)
        for _ in range(50):
            mid = (left+right)/2
            earlier = rr.tortoise(RE,mass)-rr.tortoise(mid,mass)<d.L
            left = np.where(earlier,left,mid)
            right = np.where(earlier,mid,right)
        x = np.where(outer, np.arctan((left+right)/2), np.arctan(radius)-n*(d.L-collar))
        r = np.tan(x)
        return Labels(x,r,self.h*self.udot*d.K*np.where(outer,1-mass*C(r),n))
