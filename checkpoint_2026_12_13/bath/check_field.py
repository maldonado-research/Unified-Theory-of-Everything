"""Classical conformal field, metric variation and material characteristics."""
from sympy import Matrix, Rational as Q, cancel, diff, expand, simplify, symbols


def homogeneous():
    # Coordinates t, positive lapse N, spatial metric c² a0² dOmega3².
    c, N, w = symbols('c N Omega', positive=True)
    dc, ddc, dN = symbols('dc ddc dN')
    h, dh, ddh = symbols('chi dchi ddchi')
    l, G, g, u = symbols('lambda G g u')

    def dt(expr):
        rates = {c: dc, dc: ddc, N: dN, h: dh, dh: ddh, G: g*u}
        return sum(diff(expr, k)*v for k, v in rates.items())

    H = dc/(N*c)
    curvature = 6*(dt(H)/N+2*H**2+w**2/c**2)
    q = c*h
    p = c*dt(q)/N
    Y = l*G-w*q
    B = l*l*G**2/(2*c**4)
    C = l*w*G*h/c**3
    L0 = N*c**3*(dh**2/N**2-curvature*h**2/6)/2
    L = N*(p*p-Y*Y)/(2*c)
    boundary = c**3*H*h**2/2
    assert cancel(L0+N*c**3*(C-B)+dt(boundary)-L) == 0

    # Vary at fixed chi (not fixed c*chi). This retains off-shell stress.
    rho = -diff(L, N)/c**3
    pressure = (diff(L, c)-dt(diff(L, dc)))/(3*N*c**2)
    chi_eq = (diff(L, h)-dt(diff(L, dh)))/(N*c**3)
    box = -dt(c**3*dh/N)/(N*c**3)
    assert cancel(chi_eq-box+curvature*h/6-l*w*G/c**3) == 0
    assert cancel(chi_eq+(c*dt(p)/N-w*Y)/c**3) == 0
    assert cancel(-rho+3*pressure-h*chi_eq) == 0
    improved = ((dh/N+H*h)**2+(w*h/c)**2)/2
    assert cancel(rho-improved+C-B) == 0
    assert cancel(rho-(p*p+Y*Y)/(2*c**4)) == 0
    assert cancel(g*diff(L, G)/(N*c**3)+g*l*Y/c**4) == 0
    assert cancel(dt(rho)+4*N*H*rho-g*l*Y*u/c**4+p*chi_eq/c**2*N) == 0

    ell = symbols('ell', integer=True, nonnegative=True)
    assert expand(w*w*(ell*(ell+2)+1)-w*w*(ell+1)**2) == 0


def material():
    n, f, l, w, G, h = symbols('n f lambda Omega G chi', positive=True)
    R0 = f*n**Q(4, 3)
    B = l*l*G*G*n**Q(4, 3)/2
    C = l*w*n*G*h
    F = R0+B
    rho = F-C
    K = n*diff(rho, n)
    P = K-rho
    assert simplify(P-F/3) == 0
    assert simplify(3*P-rho-C) == 0
    # Frozen longitudinal block in (delta n, velocity).
    A = Matrix([[0, n], [diff(P, n)/K, 0]])
    speed2 = 4*F/(12*F-9*C)
    assert simplify(-A.det()-speed2) == 0
    assert simplify(K*(1-speed2)-(8*F/9-C)) == 0
    z = symbols('z')
    speed = 4/(12-9*z)
    assert speed.subs(z, Q(8, 9)) == 1
    assert speed.subs(z, 1) == Q(4, 3)
    assert speed.subs(z, 2) < 0


def trajectory(weight, fine):
    """Check the diagnostic in two representations, including the turn sample."""
    import numpy as np
    from scipy.integrate import cumulative_simpson
    from single import CREST, SHOULDER, OMEGA, ROWS, evolve

    assert ROWS[0]['name'] == 'center'
    t, series = evolve(ROWS[0], weight, fine=fine, trace=True)
    t, index = np.unique(t, return_index=True)  # solver restarts
    a, H, phi, _, x, D, rho, Y, p, _, _ = series[:, index]
    c = a/4.7
    lam = np.sqrt(weight)
    width = SHOULDER-CREST
    z = np.clip((phi-CREST)/width, 0., 1.)
    G = (np.minimum(phi, CREST)+2*width/21*((1+7*z)**1.5-1)
         +np.sqrt(8.)*np.maximum(phi-SHOULDER, 0.))
    R0 = x*x/2+D+rho
    assert min(R0) > 0 and min(c) > 0
    ratio = lam*G*(lam*G-Y)/(c**4*R0+weight*G**2/2)

    # Independent recovery from an unforced radiation tracer and q'=p.
    n = (rho/rho[0])**0.75/c[0]**3
    q = cumulative_simpson(p/c, x=t, initial=0.)
    np.testing.assert_allclose(n, c**-3, rtol=1e-8)
    np.testing.assert_allclose(lam*G, Y+OMEGA*q, atol=1e-8, rtol=0)
    C = lam*OMEGA*n*G*(q/c)
    B = weight*n**(4/3)*G**2/2
    np.testing.assert_allclose(C/(R0+B), ratio, atol=1e-6, rtol=0)

    # The internal oscillator instead has positive R and K=4R/3.
    assert min(R0+(Y*Y+p*p)/(2*c**4)) > 0
    turning = np.flatnonzero(abs(H) < 1e-10)
    stop = turning[0] if turning.size else len(t)-1
    assert (turning.size > 0) == (weight in (.055, .06, .1, .3))
    brackets = []
    for level in (8/9, 4/3):
        hit = np.flatnonzero(ratio > level)[0]
        assert hit > 0 and ratio[hit-1] <= level
        assert (hit <= stop) == (weight != .3 or level < 1)
        brackets.extend([t[hit-1], t[hit]])
    return np.array([max(ratio[:stop+1]), max(ratio), *brackets])


def sampled_checks():
    import numpy as np

    print('weight  peak to first event  peak all  first 8/9 bracket  first 4/3 bracket')
    for weight, expected in [
        (.05, (5.4621, 5.4621, 4.85, 4.87, 5.26, 5.28)),
        (.055, (6.4527, 6.4527, 4.67, 4.69, 5.05, 5.07)),
        (.06, (7.3685, 7.3685, 4.52, 4.54, 4.86, 4.88)),
        (.1, (3.5410, 3.5410, 3.65, 3.66, 3.83, 3.85)),
        (.3, (1.1594, 4.7201, 4.23, 4.25, 4.38, 4.40)),
        (10., (6.1235, 6.1235, 2.81, 2.82, 3.54, 3.55))
    ]:
        for fine in (False, True):
            values = trajectory(weight, fine)
            np.testing.assert_allclose(values[:2], expected[:2], atol=.001, rtol=0)
            for i in (2, 4):
                assert expected[i] <= values[i] < values[i+1] <= expected[i+1]
        print(weight, *(round(s, 7) for s in values))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    homogeneous()
    material()
    print('Field action, improved stress, exchange, spectrum and material sound test passed')
    sampled_checks()
