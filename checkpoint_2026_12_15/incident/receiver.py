"""One compensated scalar mode with the rounded trigger and exponential memory."""
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'causal'))
from inversion import MU, R0, OFFSET, trajectory, equations, donor, radial, potential, wall_law
from coupled import PATH, dust, path, tortoise

if not __debug__:
    raise RuntimeError("Enable checks")

nodes, weights = leggauss(6)
W = 4.e-5
START, WIDTH = 2.4e-6, 2.e-7
DURATION = .00080


def material(eps):
    """Same polynomial smoothing as the layer test in ../causal/GATE.md."""
    def law(phi, d, phase):
        y = (d-START)/WIDTH
        if y <= 0. or y >= 1.:
            S, Sp = float(y >= 1.), 0.
        else:
            u = (1+2*eps)*y-eps
            lo, hi = max(-1., (u-1)/eps), min(1., u/eps)
            z = (lo+hi)/2+(hi-lo)/2*nodes
            w = (315/256)*(hi-lo)/2*weights*(1-z*z)**4
            a = u-eps*z
            b = (lo-1)/2+(lo+1)/2*nodes
            full = (lo+1)/2*(315/256)*weights@(1-b*b)**4
            S = full+w@(a*a*(3-2*a))
            Sp = (1+2*eps)*(w@(6*a*(1-a)))
        x = phi/W
        p = 1-x*x*(3-2*x)
        return (50*p*S, -300*x*(1-x)*S/W, 50*p*Sp/WIDTH, 1., 0.,
                6*donor.HEIGHT*(1-2*phi/donor.WIDTH)/donor.WIDTH**2)
    return law


class Receiver:
    def __init__(self, ell, eps, n):
        self.ell, self.n = ell, n
        self.m = ell*(ell+2)-3
        self.t = np.linspace(0., DURATION, n+1)
        self.law = material(eps)
        _, data, _, info = trajectory(0, 1, early=True)
        a0 = data[np.searchsorted([b[-1] for b in data], info['joins'][0])]
        init = equations(ell)[1].copy()
        init[:9] = a0[:9]
        init[5] = START
        init[17:19] = -2*a0[4]/3, -4*START/3
        self.init = np.r_[init, a0[9:11]]
        self.hidden, bg = self.solve()
        a, H, T, R, vi = bg[[0, 1, 8, -2, -1]]
        self.R = R
        self.U, self.V = T-tortoise(a,MU), T+tortoise(a,MU)
        self.cut = self.U+2*tortoise(R,MU)
        self.Vi = vi+np.arctan(PATH['R_emission'])
        self.Ui = self.Vi-2*np.arctan(R)
        bo, bi, speed = path(R)
        self.ds = (bo-speed)/(np.sqrt(1+a*a-MU/a**2+(a*H)**2)+a*H)
        self.dui = self.ds/(bi-speed)
        self.dcut = self.ds/(bo+speed)
        assert all(np.all(np.diff(x)>0) for x in [self.U,self.V,self.cut,self.Ui,self.Vi])
        assert self.cut[-1]<self.V[0] and self.Ui[-1]<0
        assert self.Vi[0]>-self.Ui[0] and -self.Ui[0]<np.arctan(PATH['R_emission'])
        assert bg[5,-1]>START+WIDTH and bg[2,-1]<.04*W

    def solve(self, arrival=None):
        """Prescribe zero expansion, or drive the free material with integrated arrival."""
        hide = arrival is None
        rate = wall_law(self.ell, hide, self.law)
        drive = (lambda t: 0.) if hide else CubicSpline(self.t, arrival)

        def rhs(t, y):
            a,H,phi,u,X,d,Z,E,_ = y[:9]
            c = a/4.7
            V,Vp = donor.potential(phi)
            B = self.law(phi,d,0)[0]
            R = (.5*X*X+d+R0+E)/c**4
            beta = -1-R-V-u*u/2
            bo,bi,speed = path(y[-2])
            ds = (bo-speed)/(a*(-beta+H))
            dy = rate(y[:-2],0,drive(t))
            dy[:9] = [a*H, a**-2-2*MU/a**4+beta*(3*u*u+4*R), u,
                      (X*B-Z)/c**4-Vp-3*H*u, -.01*X-B*u, .01*X*X,
                      100*(u-Z/c), Z*u, -a*beta/(1+a*a-MU/a**2)]
            dy[16] = 100*(y[12]-(y[16]+Z*y[15]/3)/c)
            return np.r_[dy, -speed*ds, ds/(bi+speed)]

        sol = solve_ivp(rhs,(0.,DURATION),self.init,t_eval=self.t,method='DOP853',
                        max_step=DURATION/100,rtol=2.e-12,atol=2.e-20)
        assert sol.success
        return np.array([rate(y[:-2],0,drive(t),True) for t,y in zip(self.t,sol.y.T)]).T, sol.y
