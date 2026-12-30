"""Independent radial midpoint propagators for the stored shear experiment."""
from pathlib import Path

import numpy as np

real = np.longdouble
frequencies = 2**np.arange(3, 14, dtype=real)
eigen = np.array([54, 34, 44, 42], dtype=real)/315
columns = 'mass s length R0 R1 R2 Ru T0 T1 T2 Tu Rfront Tfront deltaR deltaT'.split()


def background(m, count):
    # Recover the lapse through nu' on two half cells per interval.
    radius = real(467)/100
    width = real(1)/50

    def geom(t):
        r = radius + width*t
        M = m*t**3*(1 + 3*(1-t) + 6*(1-t)**2)
        F = 1 + r*r - M/r**2
        grad = (r + M/r**3)/F
        return r, M, F, grad

    mid = (np.arange(2*count, dtype=real) + real('.5'))/(2*count)
    nodes, weights = np.polynomial.legendre.leggauss(4)
    integrals = sum(w*geom(mid + real(z)/(4*count))[3]
                    for z, w in zip(nodes, weights)) * width/(4*count)
    r, M, F, grad = geom((np.arange(count, dtype=real) + real('.5'))/count)
    N = np.sqrt(geom(real(1))[2]) * np.exp(-np.cumsum(integrals[::-1])[::-1][1::2])
    u = r*grad
    dm = 30*m*((r-radius)*(radius+width-r))**2 / width**5
    rho = 3*dm/(2*r**3)
    dF = 2*r + 2*M/r**3 - dm/r**2
    dgrad = (1 + dm/r**3 - 3*M/r**4 - grad*dF)/F
    k2 = N*N*F*(dgrad + (3*u-2*u*u)/r**2)
    V = N*N*((8 + 3*F/4)/r**2 + 3*(F*grad+dF/2)/(2*r) + 2*rho*u/3)
    b = N*np.sqrt(F)*(real('3.5')/r - 2*grad)
    dx = width/(count*N*np.sqrt(F))
    assert np.all((u > 0) & (u < 1) & (k2 > 0))
    return [a[:, None, None] for a in (dx, k2, N*N*rho*u*u, b, V)]


def propagate(m, count, frequencies=frequencies):
    """Back-propagate in traveling amplitudes, removing the vacuum exponential."""
    dx, k2, a, b, V = background(m, count)
    s = frequencies[None, :, None]
    A = eigen*a
    assert np.min(s*s + k2 - A) > 0
    h = A/(s*s + k2 - A)
    # Backward generator in (incident, reflected) coordinates.
    d = (V - h*(k2+b*b-A))/(2*s)
    p = d + (b-s)*h
    q = -d + (b+s)*h
    delta = V + h*(V - k2 - b*b)
    lam = np.sqrt(s*s + delta)
    z = lam*dx
    factor = np.exp(-s*dx)*dx*np.sinh(z)/z
    # Write the first diagonal as 1 + a small correction. Use expm1 to
    # retain tiny transmission differences when the two amplitudes approach 1.
    exponent = delta*dx/(lam+s)
    small = factor*p*q/(s+d+lam)
    corr = np.expm1(exponent) - small
    # Compute c1-c0 without subtracting two nearly equal exponentials.
    gap = ((h[:, :, 1]-h[:, :, 0])*(V-k2-b*b)[:, :, 0]*dx[:, :, 0]
           / (lam[:, :, 1]+lam[:, :, 0]))
    dc = np.exp(exponent[:, :, 0])*np.expm1(gap) + (small[:, :, 0]-small[:, :, 1])
    upper = factor*p
    lower = factor*q
    last = np.exp(-s*dx)*np.cosh(z) - factor*(s+d)
    assert np.max(abs((1+corr)*last - upper*lower - np.exp(-2*s*dx))) < 1e-14

    excess = np.zeros_like(corr[0])
    out = np.zeros_like(excess)
    diff = np.zeros_like(excess[:, 0])
    for i in range(count-1, -1, -1):
        inc = 1+excess
        off = upper[i]*out
        diff += corr[i, :, 1]*diff + dc[i]*inc[:, 0] + (off[:, 1]-off[:, 0])
        excess += corr[i]*inc + off
        out = lower[i]*inc + last[i]*out
    ref = out/(1+excess)
    trans = 1/(1+excess)
    assert np.max(abs(diff - (excess[:, 1]-excess[:, 0]))) < 1e-14
    dt = diff*trans[:, 0]*trans[:, 1]
    x = np.cumsum(dx, axis=0)-dx
    weight = a*(eigen[0]-eigen[1])
    rf = np.sum(weight*np.exp(-2*s*x)*(-np.expm1(-2*s*dx))/(2*s*s), axis=0)
    tf = np.sum(weight*dx*(k2+b*b-V)/(2*s**3), axis=0)
    return np.column_stack((s.ravel()*0+dx.sum(), ref, trans, rf, tf,
                            ref[:, 0]-ref[:, 1], dt))


def ratios(table):
    """The last two entries are differences for channels 0 minus 1."""
    return table[:, 11:13]/table[:, 9:11]


def check():
    path = Path(__file__).with_name('shear.csv')
    with path.open(encoding='utf-8') as stream:
        assert stream.readline().strip().split(',') == columns
        raw = np.loadtxt(stream, delimiter=',', dtype=real)
    assert raw.shape == (33, len(columns)) and np.all(np.isfinite(raw))
    masses = (1, 4, 7)
    assert np.array_equal(raw[:, 0], np.repeat(masses, frequencies.size))
    assert np.array_equal(raw[:, 1], np.tile(frequencies, len(masses)))
    stored = raw[:, 2:]
    previous = extrap = None
    steps = []
    for count in (512, 1024, 2048, 4096, 8192):
        sample = np.vstack([propagate(m, count) for m in masses])
        if previous is not None:
            change = sample-previous
            steps.append(np.max(abs(change[:, 1:5])))
            old_extrap = extrap
            extrap = sample+change/3
            print(f'{count:4d} cells   max R step {steps[-1]:.4g}   '
                  f'M1 s8192 transmission ratio {ratios(extrap)[10, 1]:.12f}')
        previous = sample
    assert np.allclose(np.array(steps[:-1])/steps[1:], 4, rtol=.03)
    assert np.max(abs(extrap-old_extrap)) < 5e-15
    assert np.max(abs(ratios(extrap)-ratios(old_extrap))) < 1e-10
    errors = np.max(abs(extrap-stored), axis=0)
    print('Maximum grid to CSV absolute gaps', errors)
    print('Maximum ratio gaps', np.max(abs(ratios(extrap)-ratios(stored)), axis=0))
    assert errors[0] < 2e-17
    assert np.max(errors[1:5]) < 1e-14 and np.max(errors[5:9]) < 5e-14
    # Include relative tests for the front estimates and contrasts, even
    # when subtraction of two rounded transmissions would lose the signal.
    assert np.max(abs(extrap[:, 9:]/stored[:, 9:]-1)) < 1e-9
    assert np.max(abs(ratios(extrap)-ratios(stored))) < 1e-9
    print('Rows for masses 1, 4, 7, 7 and s = 8192, 8192, 256, 8192')
    print(ratios(extrap)[[10, 21, 27, 32]])
    print('Independent grid and transmission difference checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    check()
