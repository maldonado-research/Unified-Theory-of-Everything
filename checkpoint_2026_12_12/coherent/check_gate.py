"""Sharp radiation-floor test and ideal conversion deadline from GATE.md.

The numerical functions use model units.  The exact checks refer to a
specified decimal example, not to an enclosure of a numerical launch.
"""
from fractions import Fraction as Q
from math import isfinite, sqrt


def _inputs(a, H, mu, e):
    if not all(map(isfinite, (a, H, mu, e))) or not (a > 0 and H < 0 and mu > 0 and e > 0):
        raise ValueError("Need positive radius, mass and energy and negative H")
    y = 1/(a*a)
    shift = H*H - (e*(2+e) + mu*y*y - y)
    if abs(shift) > 1e-10:
        raise ValueError("Post-pulse junction residual exceeds tolerance")
    return y, e/(y*y), shift


def _peak(y, mu, S, shift):
    """Maximum of g(z) - S z² on the useful interval [y,1/(2 mu)]."""
    hi = 1/(2*mu)
    if y >= hi:
        return y
    lo = y
    for _ in range(64):
        z = (lo+hi)/2
        if 1-2*mu*z > 4*S*z*sqrt(1+z-mu*z*z-shift):
            lo = z
        else:
            hi = z
    return (lo+hi)/2


def _reserve(y, H, mu, e, S, shift):
    """Peak excess density allowed by gravity over the proposed constant density."""
    if y >= 1/(2*mu) and 1+y-mu*y*y-shift < 0:
        return float('-inf')   # No real turn-density curve on the remaining domain.
    z = _peak(y, mu, S, shift)
    d = z-y
    # Rationalize g(z)-e, using the supplied H² for the constraint at y.
    diff = (d*(1-mu*(z+y))-H*H)/(sqrt(1+z-mu*z*z-shift)+1+e)
    return diff - S*d*(z+y)


def threshold(a, H, mu, e):
    """Required coherent fraction at cutoff. Strict inequality. 1 means impossible."""
    y, total, shift = _inputs(a, H, mu, e)
    if y >= 1/(2*mu) or H*H >= (1-2*mu*y)**2/(4*mu):
        return 1.
    lo, hi = 0., 1.
    for _ in range(56):
        eta = (lo+hi)/2
        if _reserve(y, H, mu, e, (1-eta)*total, shift) > 0:
            hi = eta
        else:
            lo = eta
    return (lo+hi)/2


def reserve(a, H, mu, e, eta):
    """Density budget for excess enthalpy work. A positive value is required."""
    if not 0 <= eta <= 1:
        raise ValueError("Need a coherent fraction between zero and one")
    y, total, shift = _inputs(a, H, mu, e)
    return _reserve(y, H, mu, e, (1-eta)*total, shift)


def barrier_threshold(a, H, mu, e, height=.01272):
    """Strict lower limit on the fraction for reaching height by a first bounce.

    1 is returned if no physical fraction can pass. The ordinary
    threshold must also be strictly exceeded.
    """
    if not isfinite(height) or height < 0:
        raise ValueError("Need a finite nonnegative barrier height")
    y, total, shift = _inputs(a, H, mu, e)
    lo, hi = threshold(a, H, mu, e), 1.
    if lo == 1. or _reserve(y, H, mu, e, 0., shift)+e <= height:
        return 1.
    if _reserve(y, H, mu, e, (1-lo)*total, shift)+lo*e >= height:
        return lo
    for _ in range(56):
        eta = (lo+hi)/2
        if _reserve(y, H, mu, e, (1-eta)*total, shift)+eta*e > height:
            hi = eta
        else:
            lo = eta
    return (lo+hi)/2


def deadline_y(a, H, mu, e, eta):
    """Exclusive upper limit on a^-2 after pure radiation waiting. y0 if impossible."""
    if not 0 <= eta <= 1:
        raise ValueError("Need a coherent fraction between zero and one")
    y, total, shift = _inputs(a, H, mu, e)
    if eta == 0 or y >= 1/(2*mu):
        return y
    slack = _reserve(y, H, mu, e, (1-eta)*total, shift)
    return sqrt(y*y + max(0., slack)/(eta*total))


def identities():
    from sympy import diff, expand, symbols
    z, y, e, S, mu, h = symbols("z y e S mu h")
    Y = e + S*(z**2-y**2)
    P = Y*(2+Y) + mu*z**2 - z
    translated = h**2 + (mu+2*(1+e)*S)*(z**2-y**2)-(z-y)+S**2*(z**2-y**2)**2
    assert expand(translated.subs(h**2, e*(2+e)+mu*y**2-y) - P) == 0
    assert expand(-z*diff(P, z) - (z-2*mu*z**2-4*(1+Y)*S*z**2)) == 0
    assert expand(diff(P, z, 2) - 2*mu-4*(1+Y)*S-8*S**2*z**2) == 0
    assert expand(diff(P, S) - 2*(1+Y)*(z**2-y**2)) == 0
    rad = P.subs(e, S*y*y)
    assert expand(z*diff(rad, z)-rad - (mu+2*S)*z**2-3*S**2*z**4) == 0


def example():
    # Exact rational checks use a supporting parabola at z for the no-turn
    # sign on the entire domain, and a single witness for the opposite sign.
    a, mu, e = Q('4.69951'), Q('9.396'), Q('.013013')
    y = a**-2
    total = e/y**2
    H2 = e*(2+e)+mu*y*y-y
    assert H2 > 0 and 2*mu*y < 1
    test = [(Q('.94517073'), y, Q('.04949912845')),
            (Q('.94517074'), y, Q('.04949912845')),
            (Q('.95'), Q('.04530209179'), Q('.04980534765')),
            (Q('.95'), Q('.04530209180'), Q('.04980534765')),
            (Q(1), Q('.04563094060'), Q(1)/(2*mu)),
            (Q(1), Q('.04563094061'), Q(1)/(2*mu))]
    for i, (eta, wait, z) in enumerate(test):
        S = (1-eta)*total
        Y = (total-S)*wait**2+S*z*z
        value = Y*(2+Y)+mu*z*z-z
        slope = 2*mu*z-1+4*S*z*(1+Y)
        assert z > wait >= y
        if i in (0, 3, 5):
            # P'' >= 2 mu, hence P(d) >= value - slope²/(4 mu).
            assert value - slope**2/(4*mu) > 0
        else:
            assert value < 0
    # Reaching the specified barrier imposes a second lower polynomial
    # with constant component equal to the barrier height.
    height, z = Q('.01272'), Q('.05120314089')
    assert z > y
    for eta in [Q('.97130903'), Q('.97130904')]:
        S = (1-eta)*total
        Y = height + S*z*z
        value = Y*(2+Y)+mu*z*z-z
        slope = 2*mu*z-1+4*S*z*(1+Y)
        assert eta*e < height
        if eta == Q('.97130903'):
            assert value - slope**2/(4*mu) > 0
        else:
            assert value < 0
    args = (float(a), -sqrt(float(H2)), float(mu), float(e))
    cut = threshold(*args)
    assert float(test[0][0]) < cut < float(test[1][0])
    for start in (2, 4):
        eta = float(test[start][0])
        stop = deadline_y(*args, eta)
        assert float(test[start][1]) < stop < float(test[start+1][1])
    assert abs(deadline_y(*args, .90)-float(y)) < 1e-16
    assert reserve(*args, .90) < 0
    assert abs(reserve(*args, .95)-1.27255437947e-5) < 1e-15
    assert abs(reserve(*args, 1.)-.000203199454466) < 1e-15
    assert threshold(1., -sqrt(3.), 1., 1.) == 1.
    assert threshold(2., -sqrt(3.+1/16-1/4), 1., 1.) == 1.
    crest = barrier_threshold(*args)
    assert .97130903 < crest < .97130904
    assert barrier_threshold(*args, height=0) == cut
    assert barrier_threshold(*args, height=.02) == 1.
    print("Fixed-decimal example, ideal and barrier thresholds", cut, crest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    identities()
    example()
    print("Sharp coherent fraction and ideal waiting bounds passed")
