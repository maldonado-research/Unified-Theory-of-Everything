"""Algebra and rational comparisons for PRESSURE.md."""
from fractions import Fraction as Q
from math import isqrt

from sympy import expand, symbols


def identities():
    e, v, u, z, mu, E, p = symbols("e v u z mu E p")
    H2 = e*(2+e) + mu*z**2 - z
    Hdot = z - 2*mu*z**2 - (1+e)*(3*u**2 + 4*(e-v-u**2/2))
    C = 4*p + 2*p**2 - 2*(E-p)**2
    loss = (1+E)*(4*(p-v) + u**2) + (e-E)*(2*(e+E-2*v)+u**2)
    assert expand(Hdot + 2*H2 + z - C + loss) == 0
    assert expand(C+2*E**2 - 4*(1+E)*p) == 0


p, w = Q('.01272'), Q('.0012')
E, A = Q('.01300084'), 1/Q('4.7')**2
b = E + Q('.0004')
C = 4*p + 2*p**2 - 2*(E-p)**2
g, k2 = C-A, 2*C
m = Q('.3571')

# h, r, J (cumulative)
positive = [('.010', '.50', '.00024595'),
            ('.096', '.84', '.00033883'),
            ('.240', '.90', '.00034590')]
either = [('.039', '.475', '.00021630')]


def lower_sqrt(x):
    n = 10**12
    return Q(isqrt((n*n*x.numerator)//x.denominator), n)


def windows(rows, sign):
    last_h = last_J = Q(0)
    result = []
    for row in rows:
        h, r, J = map(Q, row)
        assert last_h < h < b/g and last_J < J
        assert 0 < r < 1
        z = 1 + 2*sign*r
        assert 0 < z < 3
        # A lower bound for the integral of (1-sign*s) sqrt(1+2*sign*s).
        root = lower_sqrt(z)
        if sign == -1:
            root += Q(1, 10**12)
        I = sign*(z*root*(5-z)/10-Q(2, 5))
        assert I > 0
        assert 4*(1+E)*w*lower_sqrt(p)*I > J
        assert 4*(1+E)*p*(1-r*r*(3-2*sign*r))*h > J
        result.append((h, J-last_J))
        last_h, last_J = h, J
    return result


def exclude(bounds, delay, deadline):
    d = Q(delay)
    assert 0 <= d and m*(d+bounds[-1][0]) < 1
    cost = 4*(1+E)*p*(d-m*d*d/2) + sum(
        increment*(1-m*(d+h)) for h, increment in bounds)
    ratio = (cost+b)/g
    square = k2*ratio**2
    if deadline is None:
        assert square > 1
    else:
        # artanh(k*ratio)/k exceeds its positive-term partial sum.
        assert 0 < square < 1
        assert ratio*sum(square**i/Q(2*i+1) for i in range(80)) > Q(deadline)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    identities()
    assert Q('6.344')*A**2 > E > p
    assert C > A > 0 and m*m*k2 > (k2+2*g)**2
    first = windows(positive, 1)
    second = windows(either, -1)
    exclude(first, '0', '2.977')
    exclude(second, '0', '2.930')
    for T, d1, d2 in [
        ('3', '.00116', '.00365'),
        ('3.185', '.01030', '.01278'),
        ('3.2', '.01100', '.01349'),
        ('3.6', '.02804', '.03053'),
        ('4.604', '.05800', '.06048'),
        (None, '.09500', '.09749'),
    ]:
        exclude(first, d1, T)
        exclude(second, d2, T)
        print('Deadline', T, 'excludes rest through', d1, '(initial ascent) or', d2, '(either sign)')
    print('First turn later than 2.977 (initial ascent) or 2.930 (either sign).')
