"""Half-integer Fourier modes on a prescribed drive. No finite-mode feedback."""
from math import exp, expm1, factorial, pi, sqrt
import numpy as np
from scipy.fft import rfft
from scipy.interpolate import CubicSpline
from scipy.signal import lfilter

PERIOD = 6.
RATE = 100.
COUNTS = (64, 256, 1024, 4096, 16384)


def modes(values, step, ngrid, count):
    """Integrate piecewise linear samples in lookback time, with last value zero."""
    assert values[-1] == 0 and len(values) <= ngrid and 2*count <= ngrid
    index = np.arange(count)+.5
    omega = 2*pi*index/PERIOD
    weights = (4/PERIOD)*RATE**2/(omega**2+RATE**2)
    # A length-2P real FFT gives half-integer coefficients at odd bins.
    bins = rfft(values, n=2*ngrid)[1:2*count:2]
    x = omega*step
    full = np.sinc(index/ngrid)**2
    # The initial sample has only a right half of a linear hat.
    imag = (np.sin(x)-x)/(x*x)
    small = x < .01
    u = x[small]
    imag[small] = u*(-1/6+u*u*(1/120-u*u/5040))
    F = step*(full*(bins-.5*values[0])+1j*values[0]*imag)
    return F, weights, omega


def reference(values, step):
    """Exact continuum convolution and work on the linear interpolant, up to roundoff."""
    r = RATE*step
    assert 0 < r < .02
    # On each interval f=a+dx in the forward direction, x in [0,1].
    a = values[:0:-1]
    diff = values[-2::-1]-a
    # beta_j = integral x^j exp(-rx) dx on [0,1].
    t = [(-r)**k/factorial(k) for k in range(11)]
    beta0 = -expm1(-r)/r
    beta1 = sum(v/(k+2) for k,v in enumerate(t))
    C = -sum(t[k]/(k+1) for k in range(1,len(t)))
    F = sum(t[k]/(r*(k+2)) for k in range(2,len(t)))
    forcing = -expm1(-r)*a+C*diff
    state = lfilter([1.], [1.,-exp(-r)], np.r_[0.,forcing])
    energy = step*np.sum(state[:-1]*(a*beta0+diff*beta1)+C*a*(a+diff)+F*diff**2)
    norm = step*np.sum(a*a+a*diff+diff*diff/3)
    return energy, state[-1], norm


def sample(history, readout, power):
    t, f = history['eta'], history['drive']
    assert f[0] == 0 and (np.diff(t)>0).all() and 0 < readout <= t[-1] < 3.3
    grid = 2**power
    h = PERIOD/grid
    points = np.maximum(readout-h*np.arange(int(readout/h)+2),0.)
    values = np.full_like(points,np.nan)
    cuts = [0,*history['splits'],len(t)-1]
    for i,j in zip(cuts,cuts[1:]):
        select = (points >= t[i]) & (points <= t[j])
        values[select] = CubicSpline(t[i:j+1],f[i:j+1])(points[select])
    assert np.isfinite(values).all()
    energy, force, norm = reference(values,h)
    F, weights, omega = modes(values,h,grid,COUNTS[-1]+1)
    mass = np.cumsum(abs(F)**2)
    per_mode = .5*weights*abs(F)**2
    energies = np.cumsum(per_mode)
    # Vacuum two-measurement work variance divided by effective h.
    variances = np.cumsum(omega*per_mode)
    forces = np.cumsum(weights*F.real)
    rows = []
    counts = np.searchsorted(energies,energy*np.array([.99,.999]))+1
    # Bound from the omitted Fourier norm and convex midpoint comparison.
    for n in COUNTS:
        remainder = PERIOD*norm/2-mass[n-1]
        assert remainder > 0
        e_bound = weights[n]*remainder/2
        z_bound = RATE**2*PERIOD/pi**2*sqrt(remainder/(3*n**3))
        de = energy-energies[n-1]
        dz = force-forces[n-1]
        assert -1e-14 <= de <= e_bound+1e-14
        assert abs(dz) <= z_bound+1e-13
        rows.append((n,energies[n-1],de,e_bound,forces[n-1],dz,z_bound))
    limit = COUNTS[-1]
    assert omega[limit] >= RATE
    tail = .5*omega[limit]*weights[limit]*(PERIOD*norm/2-mass[limit-1])
    var = variances[limit-1]
    fraction = variances[255]/var
    assert 0 < fraction < energies[255]/energies[limit-1] < 1
    return energy, force, np.asarray(rows), counts, np.array([var,tail,fraction])


def test_ramp():
    # Unit descending ramp in lookback time. Check signs, linear interpolation,
    # endpoint convention, and the continuum recursion on a separate input.
    grid = 2**16
    h = PERIOD/grid
    span = 1024*h
    values = np.linspace(1.,0.,1025)
    F, _, omega = modes(values,h,grid,200)
    z = 1j*omega
    exact = 1/z+np.expm1(-z*span)/(span*z*z)
    np.testing.assert_allclose(F,exact,atol=1e-14,rtol=1e-13)
    e, Z, norm = reference(values,h)
    a = RATE*span
    assert abs(norm-span/3)<1e-14
    assert abs(Z-(1+expm1(-a)/a))<1e-12
    assert abs(e-span*(1/3-1/(2*a)+(1-(1+a)*exp(-a))/a**3)) < 1e-13


def verify(history):
    test_ramp()
    eta=history['eta']
    for t,expected,share in ((.0031,[2752,8480],.26347),(eta[-1],[211,432],.83499)):
        e0,z0,c0,n0,v0 = sample(history,t,21)
        e,z,c,n,v = sample(history,t,22)
        original_e = CubicSpline(eta,history['E'])(t)
        original_z = CubicSpline(eta,history['Z'])(t)
        assert 0 < e and abs(e-original_e)<1e-6*e and abs(z-original_z)<1e-8
        assert abs(e-e0)<1e-6*e and abs(z-z0)<1e-8
        assert np.max(abs(c[:,1]-c0[:,1]))<1e-6*e
        assert np.max(abs(c[:,4]-c0[:,4]))<1e-8
        assert (np.diff(c[:,1])>0).all() and c[-1,1]>.9998*e
        np.testing.assert_array_equal(n,n0)
        np.testing.assert_array_equal(n,expected)
        np.testing.assert_allclose(v,v0,atol=0,rtol=.001)
        assert abs(v[2]-share)<.00001
        print('Var/h at 16384, tail bound, 256 share',v)
        print('eta',t,'E',e,'Z',z,'E-ref',e-original_e,'Z-ref',z-original_z,
              'changes',e-e0,z-z0,
              np.max(abs(c[:,1]-c0[:,1])),np.max(abs(c[:,4]-c0[:,4])))
        print('N for 1%, 0.1%',n0,n)
        print('N E_N E-E_N E_bound Z_N Z-Z_N Z_bound')
        for row in c:
            print('%d %.11g %.5g %.5g %.11g %.5g %.5g' % tuple(row))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    from bath import center_history
    verify(center_history())
