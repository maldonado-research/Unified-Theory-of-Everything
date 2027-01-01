"""Check geometric-launch axial response, including propagated correction."""
import sympy as sp
import numpy as np
from numpy.polynomial.legendre import leggauss


def algebra():
    k, n, a, v, r, F, j = sp.symbols('k n a v r F j')
    beta = k-n
    # F=N^2 f_E/(Er^2), j=f_J.  Differentiate along static characteristics.
    Gp = -(F/(1-v)+2*j)/(2*r)
    Gm = -(F/(1+v)+2*j)/(2*r)
    mismatch = -(F+2*j)/r - Gp - Gm
    assert sp.factor(mismatch - F/r*v**2/(1-v**2)) == 0
    DGp = v*k*r*Gp.diff(r) - 2*beta*v*F*Gp.diff(F) + a*Gp.diff(v)
    B = (-DGp-k*(1+v)*Gm/2)/(1-v)
    factor = a/(1-v)**3 - (k+2*beta)*v/(1-v)**2
    assert sp.factor(B + k*Gp/2 - F*factor/(2*r)) == 0

    p, w = sp.symbols('p w', positive=True)
    W = sp.sqrt(1+p**2+w)
    V = p/W
    accel = (k*w-n*(1+w))/W**2
    # Leading null response in the two directions.
    for sign in (-1, 1):
        test = 2*sp.diff(w**2/W, w)+sign*sp.diff(w**2/(W**2*(1-sign*V)), p)
        assert sp.simplify(test-4*w/W) == 0
    # Launch term after integrating along the outgoing ray.
    kernel = w**2/(W**3*(1-V)**2)
    entry = w**2*V/(W**2*(1-V**2)*(1-V))
    assert sp.simplify(sp.diff(entry, p)-kernel) == 0
    # Successive propagation: the coefficients of f_p and f_w in B+I'.
    # Group terms before applying the adjoint to avoid large expansions.
    pr = (factor+(n*v**2-a)/(1-v)**2)/v
    reduced = n*v/(1-v)**2-beta/(1-v)-k/(1-v)**2-k/(W**2*(1-v)**3)
    assert sp.cancel((pr-reduced).subs({a:accel, v:V})) == 0
    P = w**2/W**2*reduced.subs(v,V)
    Q = 2*k*w*kernel
    assert sp.simplify(sp.diff(P,p)+sp.diff(Q,w)-2*n*kernel) == 0


def grid(lo, hi, count):
    nodes, weights = leggauss(count)
    return lo+(hi-lo)*(1+nodes)/2, weights*(hi-lo)/2


def compare(count):
    # Independent differentiation at fixed local physical momentum
    # for f=(Q-E^2)^4(1+J+J^2), N=exp(n z), r=0.7 exp(k z) at z=0.
    x, y, Q = 1., 0.49, 2.
    u, du = grid(0., np.sqrt(Q/x-1), count)
    chi, dc = grid(-1., 1., count)
    p = u[:,None]*chi
    w = u[:,None]**2*(1-chi**2)
    W = np.sqrt(1+p*p+w)
    v = p/W
    E = np.sqrt(x)*W
    J = y*w
    measure = (2*np.pi*du*u**2)[:,None]*dc
    f = (Q-E**2)**4*(1+J+J**2)
    fE = -8*E*(Q-E**2)**3*(1+J+J**2)
    fJ = (Q-E**2)**4*(1+2*J)
    F = x/(E*y)*fE
    I = np.sum(measure*f*w**2/W**3/(1-v)**2)
    C = np.sum(measure*f*w**2/W**3)
    Pt = np.sum(measure*f*w/(2*W))
    launch = y*np.sum(measure*w**2/W*F*v**2/(1-v**2)/(1-v))
    errors = [abs(launch/I+1)]
    for k,n in [(1.,0.),(0.,1.),(1.3,0.7)]:
        Ip = np.sum(measure*w**2/W**3/(1-v)**2*(n*E*fE+2*k*J*fJ))
        a = (k*w-n*(1+w))/W**2
        # Independent computation of the transport residual.
        Gp = -(F/(1-v)+2*fJ)
        Gm = -(F/(1+v)+2*fJ)
        DGp = -v*k*Gp + 2*(k-n)*v*F/(1-v)-a*F/(1-v)**2
        B = (-DGp-k*(1+v)*Gm/2)/(1-v)
        propagated = y*np.sum(measure*w**2/W*B)
        errors.append(abs(propagated+4*k*Pt+Ip+2*n*I)/I)
    print(f'order {count}, largest normalized transport residual {max(errors):.3g}')
    assert max(errors) < 1e-11


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    algebra()
    compare(32)
    compare(64)
