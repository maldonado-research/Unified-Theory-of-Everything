"""Exact comparisons for UNIFORM.md, using drive/GEOMETRY.md and ANGLES.md."""
from fractions import Fraction as Q

from sympy import symbols


def check():
    a_inv_sq, e, H = symbols('z e H')
    bulk = H**2 + a_inv_sq - e*(2+e)
    derivative = a_inv_sq - 2*bulk - 4*e*(1+e+H)
    assert (derivative + a_inv_sq + 2*(e+H)**2).expand() == 0
    assert 1-Q('.00005')-Q('.01')*(1/Q('4.699')**2+2*Q('.017')**2) > Q('.99948')

    E0, initial, R0 = Q('.9781151496823585'), Q('22.09'), Q('4.6953')
    beta0 = initial/(4*E0) + E0/R0**2
    upper = Q('1.822')
    assert 4*beta0**2 < (1+R0**2)*(upper+1/upper)**2
    assert Q('4.68')**2 > Q('.97')**2*(1+Q('4.68')**2)
    omega = Q('1511.7043847258083')
    assert Q('.0083') < 4*Q('3.14')/omega < 4*Q(22, 7)/omega < Q('.00832')
    limit = Q('1.808')
    assert upper/(1+Q('.97')*Q('.0083')) < limit < 2
    R, D = Q('4.6908'), Q('4.7962')
    assert R0-Q('.54')*Q('.00832') > R and 1+R**2 > D**2
    assert 2*E0*D*Q('1.79') > 4*E0**2/R**2
    lower = Q('9.3868')
    assert 2*E0*D*(limit/4+1/limit)-E0**2/R**2 > lower

    lo, hi = Q('4.7')**-2, Q('4.699')**-2
    mu_min, mu_max = Q('9.391'), Q('9.402')
    E_min, E_max = Q('6.344'), Q('6.353')
    assert 0 < lo < hi < 1/(2*mu_max)
    assert Q('.94625') < Q('.97090')
    # Increasing in y, |H|, mu, e and E at fixed displacement x >= 0.
    for bottom, y, H, mu, energy, E, fraction, x in (
        (True, lo, '.01340', mu_min, '.01300', E_min, '.94452', '.004215'),
        (False, hi, '.01349', mu_max, '.01303', E_max, '.94625', '.004246'),
    ):
        x, S = Q(x), (1-Q(fraction))*E
        assert x > 0 and x + hi < 1/(2*mu_max)
        d = x*(2*y+x)
        C = mu+2*(1+Q(energy))*S
        value = Q(H)**2+C*d-x+S**2*d**2
        slope = 2*(x+y)*(C+2*S**2*d)-1
        if bottom:
            assert value - slope**2/(4*mu_min) > 0
        else:
            assert value < 0

    z, V = Q('.051203'), Q('.01272')
    assert hi < z < 1/(2*mu_max)
    for bottom, mu, E, fraction in (
        (True, mu_min, E_min, '.97090'),
        (False, mu_max, E_max, '.97181'),
    ):
        S = (1-Q(fraction))*E
        Y = V+S*z**2
        value = Y*(2+Y)+mu*z**2-z
        slope = 2*z*(mu+2*S*(1+Y))-1
        if bottom:
            assert value - slope**2/(4*mu_min) > 0
        else:
            assert value < 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
    print('Both uniform bounds passed for every donor angle')
