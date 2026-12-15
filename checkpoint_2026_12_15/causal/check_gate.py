"""Saturation layer in an independently integrated smooth gate example."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from inversion import MU, R0, donor, equations, trajectory, wall_law
from check_jump_trace import jump

if not __debug__:
    raise RuntimeError('Enable assertions')

# Degree 11 is integrated exactly up to roundoff. The test kernel is C^3.
nodes, weights = leggauss(6)
rho0 = 315/256
assert abs(rho0*weights@(1-nodes**2)**4-1) < 2.e-15
width = 2.e-7
start = 2.4e-6
W = .00004


def gate(y,eps):
    u = (1+2*eps)*y-eps
    if y<=0:
        return 0.,0.
    if y>=1:
        return 1.,0.
    # A full step on [-1,lo], a cubic on [lo,hi], zero elsewhere.
    lo,hi = max(-1.,(u-1)/eps),min(1.,u/eps)
    z = (lo+hi)/2 + (hi-lo)/2*nodes
    w = rho0*(hi-lo)/2*weights*(1-z**2)**4
    a = u-eps*z
    b = (lo-1)/2 + (lo+1)/2*nodes
    full = (lo+1)/2*rho0*weights@(1-b*b)**4
    return full+w@(a*a*(3-2*a)), (1+2*eps)*(w@(6*a*(1-a)))


def measure(eps,ell=20):
    k = ell*(ell+2)

    def law(phi,d,phase):
        S,Sp = gate((d-start)/width,eps)
        x = phi/W
        p = 1-x*x*(3-2*x)
        return (50*p*S,-300*x*(1-x)*S/W,50*p*Sp/width,1.,0.,
                6*donor.HEIGHT*(1-2*phi/donor.WIDTH)/donor.WIDTH**2)

    rate = wall_law(ell,True,law)
    initial = equations(ell)[1].copy()
    initial[:9] = row[:9]
    initial[17:19] = -2*row[4]/3,-4*row[5]/3
    initial[5] = start

    def rhs(y,state):
        # Use the monotone trigger coordinate as independent variable.
        a,H,phi,u,X,d,Z,E,_ = state[:9]
        c = a/4.7
        V,Vp = donor.potential(phi)
        B,Bp,Bd,*_ = law(phi,d,0)
        R = (.5*X*X+d+R0+E)/c**4
        beta = -1-R-V-u*u/2
        F = (X*B-Z)/c**4
        dy = rate(state,0,0.)
        dy[:9] = [a*H,a**-2-2*MU/a**4+beta*(3*u*u+4*R),u,
                  F-Vp-3*H*u,-.01*X-B*u,.01*X*X,100*(u-Z/c),Z*u,1.]
        dy[16] = 100*(state[12]-(state[16]+Z/3)/c)
        return dy*width/(.01*X*X)

    center = (1+eps)/(1+2*eps)
    delta = eps/(1+2*eps)
    grid = np.linspace(-.32,.32,17)
    for left,right in [(0.,2*delta),(2*delta,1-2*delta),(1-2*delta,1.)]:
        sol = solve_ivp(rhs,(left,right),initial,method='DOP853',dense_output=True,
                        rtol=3e-13,atol=3e-22,max_step=(right-left)/18)
        assert sol.success and sol.y[2,-1] < .04*W
        initial = sol.y[:,-1]
    states = sol.sol(center+delta*grid)
    phi = np.array([rate(state,0,0.,True)[1] for state in states.T])
    # Measure the singular contribution to f''' using Y/(2g).
    t = states[8]
    scale = t[-1]-t[8]
    coef = np.polynomial.polynomial.polyfit((t-t[8])/scale,phi-phi[8],11)
    return 3*coef[3]/scale**3*eps


geom = trajectory(0,2,early=True)
_,data,_,report = geom
row, end = (data[np.searchsorted([b[-1] for b in data],t)] for t in report['joins'][:2])
a = end[0]
J = jump(2,20,geom)[0]/(2*a**1.5*(437+6*MU/a**2))
limit = J*.01*end[4]**2/width*rho0
values = [measure(1/n)/limit for n in (40,80,160,320,640)]
print('Saturation layer, limiting coefficient and ratios',float(limit),list(map(float,values)))

assert np.all(np.diff(values)>0) and .9997 < values[-1] < .9999
assert 1.392e7 < limit < 1.394e7
assert np.max(abs(np.array(values)-[.990293,.996874,.998862,.999537,.999795])) < 1.e-5
