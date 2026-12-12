"""Exact inequalities in TWO.md, conditional on drive/GEOMETRY.md."""
from sympy import Rational as Q, diff, factor, symbols


def verify():
    # Constants from the launch enclosure and its Lyapunov bound.
    sigma, lower, upper = Q('1.885'), Q('4.166'), Q('4.428')
    slope, gap = 713000, Q('.877')
    omega = Q('1511.7043847258083')
    g1, g2 = Q('66.53692346204019'), Q('116.64192840712242')
    assert omega**2 * (g1**2 + 16*g2**2) < slope**2
    # pi > 3.14.
    assert 1 - Q('.00102') * omega / (4*Q('3.14')) > gap
    assert (Q('4.78')*Q('1.79')/2 - Q('.98')/Q('4.68')**2) / Q('1.016') > lower
    assert (Q('4.82')*Q('1.824')/2 - Q('.978')/Q('4.71')**2) / Q('.983') < upper
    assert 2*upper/Q('4.699') < sigma

    # Correlation of 1 and sqrt(1+z) in uniform z on [z_end,1].
    x = symbols('x')
    corr2 = 8*(1+x+x**2)**2 / (9*(1+x)**2*(1+x**2))
    derivative = 16*x*(1-x)*(1+x+x**2) / (9*(1+x)**3*(1+x**2)**2)
    assert factor(diff(corr2, x) - derivative) == 0
    assert Q('.7071')**2 < Q('1/2')
    bottom = corr2.subs(x, Q('.7071'))
    assert bottom > Q('.995265')**2 and 1-bottom < Q('.0972')**2
    # Correlation with the additional factor sqrt(kappa).
    sine = Q('.01525')
    assert upper/lower < ((1+sine)/(1-sine))**2
    assert 1-sine**2 > Q('.99988')**2
    overlap = Q('.995265')*Q('.99988')-Q('.0972')*sine
    assert overlap > 0 and overlap**2 > Q('.98736')

    # Peak coupling and example guarantees for every donor angle.
    b0, b1 = Q('93.01'), Q('107.64')
    bound = sigma**3 * slope**2 / (6*gap)
    assert bound < b0**6
    assert 2*(upper/lower)**3*bound < b1**6
    for cap, fixed, varying in [(150, '.9342', '.8798'), (200, '.9774', '.9762'),
                                (300, '.9864', '.9978'), (500, '.9873', '.99990')]:
        p = Q('.98736')/(1+(b0/cap)**6)
        q = 1/(1+(b1/cap)**6)
        assert p > Q(fixed) and q > Q(varying)
        print(cap, float(p), float(q))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
