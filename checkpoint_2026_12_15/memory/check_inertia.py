"""Test the omitted-mode sensitivity sources with a moving clock and drive kink.

Analytic integrals of individual tones are used. The numerical checks use
a finite band of omitted modes and prescribed histories, with no wall solver.
"""
import numpy as np
from sympy import cos, diff, expand, pi, sin, symbols


def check_identities():
    x, w = symbols("x w", positive=True)
    # For a unit step, a ramp, and an extra factor of lag, respectively,
    # verify the cumulative cosine convolution by its first derivative.
    step = (1-cos(w*x))/w**2
    ramp = (x-sin(w*x)/w)/w**2
    lag = (-x*(1+cos(w*x))+2*sin(w*x)/w)/w**2
    expected = [sin(w*x)/w, step, x*sin(w*x)/w-step]
    for cumulative, rate in zip((step, ramp, lag), expected):
        assert cumulative.subs(x, 0) == 0
        assert expand(diff(cumulative, x)-rate) == 0
    assert expand(diff(expected[2], x)-x*cos(w*x)) == 0

    # Work and material identity for the added source, including its atom.
    f, fp, b, v, vp = symbols("f fp b v vp")
    source = f*(-vp+b*fp)-(v+b*f)*fp
    assert expand(source+fp*v+f*vp) == 0
    assert expand(source-b*f*fp+fp*v+f*vp) != 0
    g, c, u, jump = symbols("g c u jump", positive=True)
    ds, dE = g*jump/c**3, -c*g*u*jump
    assert expand(u*ds+dE/c**4) == 0

    T, a = symbols("T alpha", positive=True)
    coefficient = 4*a*100**2/T*(T/(2*pi))**4/3
    assert expand(coefficient-100**2*a*T**3/(12*pi**4)) == 0


def check_tail():
    # Prescribe f'=F+D*H(x-s), v=A*x+J*H(x-s), zeta=b*x.
    # At the final t, the normalized integrated *omitted* tangent should
    # approach v(t)-b*f(t). This includes J from the jump at s.
    T, t, s = 6., 3.16, .23
    F, D, A, J, b = .38, .64, .2, .53, .17
    answer = A*t+J-b*(F*t+D*(t-s))
    previous = None
    for n in [2048, 4096, 8192, 16384]:
        # The tail beyond 32*n has M2 at most 32**(-3) times
        # the leading asymptotic mass at n by the midpoint bound.
        w = (np.arange(n, 32*n)+.5)*(2*np.pi/T)
        m2 = (4*100**2/T)/((w*w+100**2)*w*w)
        mass = m2.sum()
        leading = 100**2*T**3/(12*np.pi**4*n**3)
        assert 1-32**(-3)-(100*T/(2*np.pi*n))**2-1/n < mass/leading < 1

        def integrated(time, join):
            r = time-join
            def lag(x):
                return -x*(1+np.cos(w*x))+2*np.sin(w*x)/w
            return (m2*(A*(time-np.sin(w*time)/w)+J*(1-np.cos(w*r))
                        +b*(F*lag(time)+D*lag(r)))).sum()

        value = integrated(t, s)
        # Shift terminal and join times at the inertial scale.
        shifted = integrated(t+2*mass, s-mass)
        error = abs(value/mass-answer)
        assert error < 4/n
        assert abs(shifted/mass-answer) < 4/n
        assert abs(value/mass-(answer-J)) > .5
        assert abs(value/mass-(A*t+J)) > .4
        if previous is not None:
            assert abs(8*value/previous-1) < .01
        previous = value
        print(f"N={n}, band M2={mass:.9g}, integrated tangent/M2={value/mass:.9g}")
    print("Target for the omitted tail", answer)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable scientific assertions")
    check_identities()
    check_tail()
    print("Inertial source, work, join atom and finite-band checks passed")
