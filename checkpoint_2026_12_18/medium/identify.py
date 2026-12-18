"""Interior mass recovery from ideal optical data and two TT angular degrees."""
from waves import np, MU, RE, exterior_integral
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path

_spec = spec_from_file_location("budget_inverse",Path(__file__).resolve().parents[1]/"budget"/"check_inverse.py")
prior = module_from_spec(_spec)
_spec.loader.exec_module(prior)
C,invert = prior.C,prior.invert
from scipy.integrate import simpson
from scipy.optimize import brentq


def column(w,difference,dk=432):
    """Correct the measured response difference K_20 - K_2 for gap and dust."""
    R = w.dust.R
    gap = w.du*(1/R-1/w.a)
    return (-2*difference/dk-gap)/w.dui+1/R-1/RE


def recovery(r,D,observed,M):
    """r increasing. observed is J(left)-J(right). Anchor at the lower radius."""
    if not np.all(np.diff(r)>0) or np.any(D<=0):
        raise ValueError('Require positive clocks and increasing radii')
    c = C(r)
    zero = invert(r,D,0,0.)
    weight = (c[0]*D[0]/(c*D))**2
    def response(m):
        return simpson(1/(r*r*D*(1-c*m)),x=r)
    def trial(z):
        return response(zero+weight*z)-observed
    assert np.all(c*(zero+M*weight)<1.)
    z = brentq(trial,0.,M,xtol=1.e-14)
    mass = zero+z*weight
    slope = simpson(c*weight/(r*r*D*(1-c*mass)**2),x=r)
    return mass,slope


def shear_column(w,diag,k):
    """Isolate the full potential column from start to RE (moving collar included)."""
    R = w.dust.R
    gap = w.du*exterior_integral(R,w.a,MU,k)
    return (2*(w.gd+w.gw-diag)-gap)/w.dui+exterior_integral(R,RE,w.mass,k)


def exterior_bounds(r,D,M,b=RE):
    """Necessary mass-anchor interval from positivity beyond the observed band."""
    assert b>=r[-1] and M*C(r[-1])<1 and np.all(D>0)
    g = lambda s:C(s)/(1-C(s)*M)
    H,L = g(r[-1]),g(b)
    a = (D[-1]*(1-C(r[-1])*M))**2
    if a>1:
        raise ValueError("Exterior optical rate exceeds vacuum at the total mass")
    lin = 2*a*H-L
    lower = 2*(1-a)/(lin+np.sqrt(lin**2+4*a*H**2*(1-a)))
    upper = (1-a)/(a*H)
    zero = invert(r,D,0,0.)
    weight = (C(r[0])*D[0]/(C(r[-1])*D[-1]))**2
    return (M-np.array([upper,lower])-zero[-1])/weight
