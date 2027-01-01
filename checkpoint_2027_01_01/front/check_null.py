"""Frozen tensor response, causal data, and inversion of the speed measure."""
import sympy as sp
import numpy as np
from numpy.polynomial.legendre import leggauss


def symbols():
    p, z, a, b = sp.symbols('p z a b', real=True)
    W = sp.sqrt(1 + z + p**2)
    v = p/W
    # a and b stand for d/dt and d/dz before Fourier transformation.
    D = a + v*b
    kernel = W**-3 + sp.diff(b/(W**2*D), p)
    assert sp.simplify(kernel - (a*a - b*b)/(W**3*D**2)) == 0
    for sign in (-1, 1):
        assert sp.simplify(sp.diff(sign/(W*(W-sign*p)), p) - W**-3) == 0
    # Integrate the tangent-circle polarization with 8 equally spaced nodes.
    h = sp.Matrix([[a, b], [b, -a]])
    avg = sp.zeros(2)
    for j in range(8):
        phi = j*sp.pi/4
        u = sp.Matrix([sp.cos(phi), sp.sin(phi)])
        avg += (u*u.T)*(u.T*h*u)[0]/8
    assert sp.simplify(avg - h/4) == sp.zeros(2)
    # Same spin-two measurement in covariant, mixed and contravariant form.
    t, pressure, response = sp.symbols('t pressure response')
    for n, fac in [(0, 0), (1, 1), (2, 2)]:
        S = (sp.eye(2) - t*h)**n*(pressure*sp.eye(2) + t*response*h)
        assert sp.expand(S.diff(t).subs(t, 0) - (response - fac*pressure)*h) == sp.zeros(2)
    # First useful odd probes have vanishing angular stress at preparation.
    w = sp.symbols('w')
    for j in range(1, 10):
        probe = w**(2*j-1)*(1+w)
        init = sp.expand((1-w)*probe)
        assert sp.expand(init + init.subs(w, -w)) == 0
        assert sp.expand(probe + probe.subs(w, -w)) == 2*w**(2*j)
    # Measure Jacobian for each fixed transverse momentum squared z.
    s = sp.symbols('s', positive=True)
    V = sp.sin(s)
    W0 = sp.sqrt(1+z)/sp.cos(s)
    assert sp.trigsimp(sp.diff(V*W0, s)/sp.diff(V, s)/W0**3 - 1/(1+z)) == 0


def inversion():
    t, y, J, Q, n = sp.symbols('t y J Q n', positive=True)
    q = t*(1+J/y)
    ratio = J/(y+J)
    F = sp.Function('F')
    # Divide out the common factor J^2 * ratio^n after differentiating.
    kernel = F(q)*ratio**n
    test = (t*kernel.diff(t) - n*kernel)*ratio + y*kernel.diff(y) + n*kernel
    assert sp.factor(test) == 0
    # Exact integral tests: F=f/q=q^N J^ell (Q-q)^2 below Q.
    # Expand (1+J/y)^(N-m), integrate on 0<=J<=y(Q/t-1).
    N = 5
    for ell in range(3):
        def G(m):
            terms = []
            for j in range(N-m+1):
                k = ell+m+j+3
                beta = 2*sp.factorial(k-1)/sp.factorial(k+2)
                terms.append(sp.binomial(N-m, j)*beta*(Q-t)**(k+2)*t**(N-k))
            return sp.expand(y**(ell+3)*sum(terms))
        for m in range(N):
            # Reconstruct from the lower moment by an explicit definite integral.
            g = G(m)
            rhs = (y*g.diff(y)+m*g)*t**(-m-1)
            primitive = sp.integrate(rhs, t)
            recovered = t**m*(primitive.subs(t, Q)-primitive)
            assert sp.cancel(recovered - G(m+1)) == 0
        # The degree-ell coefficient of g_y(t)/pi is t^(-ell-2)
        # times the integral of F_ell(q)*(q-t)^(ell+2).
        poly = sp.expand(t**(ell+3)*G(0)/y**(ell+3))
        assert sp.expand(poly.diff(t, ell+3) -
                         (-1)**(ell+3)*sp.factorial(ell+2)*t**N*(Q-t)**2) == 0


def grid(lo, hi, N):
    nodes, weights = leggauss(N)
    return lo+(hi-lo)*(nodes+1)/2, (hi-lo)*weights/2


def response(N):
    # An anisotropic local test f=q^2(1+J+J^2)(Q-q)^3 below cutoff.
    x, y, Q = 1.25, 0.75, 2.
    u, du = grid(0., np.sqrt(Q/x-1), N)
    chi, dc = grid(-1., 1., N)
    p = u[:, None]*chi
    z = u[:, None]**2*(1-chi**2)
    W = np.sqrt(1+p**2+z)
    v = p/W
    q, J = x*W**2, y*z
    f = q**2*(1+J+J**2)*(Q-q)**3
    fp = 2*x*p*q*(1+J+J**2)*(Q-q)**2*(2*Q-5*q)
    weight = (2*np.pi*du*u**2)[:, None]*dc*z**2/8
    explicit = np.sum(weight*f/W**3)
    # Independent integration in (v,z) instead of (u,chi).
    vmax = np.sqrt(1-x/Q)
    speed, dv = grid(-vmax, vmax, N)
    t = x/(1-speed[:, None]**2)
    h, dh = grid(0., Q/t-1, N)
    r = t*(1+h)
    g = r**2*(1+y*h+(y*h)**2)*(Q-r)**3
    mu = dv*np.pi*np.sum(dh*g*h**2/(1+h), axis=1)
    errors, data = [], []
    for lam in (-1., -0.8, 0., 0.5, 1., 1.2):
        # omega=1, no velocity resonance. Keep the two terms separate.
        particle = np.sum(weight*lam*fp/(W**2*(1-lam*v)))
        predicted = (1-lam**2)*np.sum(mu/(1-lam*speed)**2)/8
        errors.append(abs(explicit+particle-predicted)/explicit)
        data.append(predicted)
        if abs(lam) == 1:
            assert abs(particle/explicit + 1) < 1e-11
    # Direct Duhamel integration, Cauchy wave e^(iz) sin(t).
    for time in (0.2, 1., 4., 8.):
        nodes, weights = grid(0., time, N)
        history = sum(w*np.sin(s)*np.exp(-1j*(time-s)*v)
                      for s, w in zip(nodes, weights))
        actual = explicit*np.sin(time) - 1j*np.sum(weight*fp*history/W**2)
        predicted = time*np.sum(mu*np.cos(time*speed))/8
        errors.append(abs(actual-predicted)/explicit)
        data.append(predicted)
    assert explicit > 1e-6 and max(errors) < 1e-11
    print(f'order {N}, metric term {explicit:.10g}, max normalized gap {max(errors):.3g}')
    return np.array(data)/explicit


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    symbols()
    inversion()
    assert np.max(abs(response(32)-response(64))) < 1e-11
    print('Null cancellation, causal memory, odd probes and velocity inversion passed.')
