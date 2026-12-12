"""Check CONTROL.md identities and rational inequalities, including the donor prefix."""
from fractions import Fraction as Q
from math import factorial

from sympy import Matrix, cancel, diff, expand, symbols


def algebra():
    J, b, F, u, h = symbols("J b F u h", real=True)
    g = 2*h*b - h*h*u
    assert expand(b*b - u*g - (b-h*u)**2) == 0
    assert expand((2*F*b-F*F*u)-g-(F-h)*(2*b-(F+h)*u)) == 0
    assert expand(u*(g.subs(b, F*u).subs(h, F))-F*F*u*u) == 0
    slope = (b-F*u)**2/(F*(2*b-F*u))
    assert cancel(diff(slope, b) - 2*b*(b-F*u)/(F*(2*b-F*u)**2)) == 0
    # Radiation density plus expansion obey a source-free equation.
    H, e, z, mu = symbols("H e z mu")
    dsum = z-2*mu*z*z-4*(1+e+H)*e
    assert expand(dsum + z + 2*(e+H)**2 - 2*(H**2-e*(2+e)+z-mu*z*z)) == 0
    x = Matrix(symbols("x1:4"))
    f = Matrix(symbols("f1:4"))
    d = Matrix(symbols("d1:4"))
    p, q, r = symbols("p q r")
    A = Matrix([[0, p, q], [-p, 0, r], [-q, -r, 0]])
    rhs = A*x + 2*f*J - f*f.dot(x) - d
    assert expand(x.dot(rhs) + (J-f.dot(x))**2 + x.dot(d) - J**2) == 0


def exp_bounds(x):
    """Bounds for exp(x) via the exponential series with geometric tail."""
    assert 0 < x <= 4
    n = 60
    lower = sum(x**i/factorial(i) for i in range(n))
    return lower, lower+x**n/factorial(n)/(1-x/(n+1))


def onset(m, left, right, low_cost, high_cost):
    # Integral g_m(z) = z^m - m*g_{m-1}(z), g_0(z) = 1 - exp(-z).
    for z, left_end in ((left, True), (right, False)):
        lo, hi = exp_bounds(z)
        lower, upper = 1-1/lo, 1-1/hi
        for i in range(1, m+1):
            lower, upper = z**i-i*upper, z**i-i*lower
        if left_end:
            assert 2*upper < z**m
        else:
            assert 2*lower > z**m
    assert left > (2*m+1)*Q(1, 2)
    def cost(z):
        return z**(2*m)*(z/(2*m+1)-Q(1, 2))
    assert low_cost < cost(left) < cost(right) < high_cost


def donor_prefix():
    """Enclose both singular values of the 4-by-2 donor propagator."""
    omega = Q("1511.7043847258083")
    g, h = Q("66.53692346204019"), Q("116.64192840712242")
    prefix = Q(".00085")
    assert 9*prefix*omega < 12  # 12 < 4*pi.
    rows = [[0, 0, omega, 0], [0, 0, 0, 4*omega],
            [-omega, 0, -g*g/2, -g*h/2], [0, -4*omega, -g*h/2, -h*h/2]]
    M = [[prefix*a for a in row] for row in rows]
    assert max(sum(map(abs, row)) for row in M) < 16
    # Integer evaluation of the degree-96 Taylor polynomial on the two columns.
    D = 10**45
    A = [[int(D*z) for z in row] for row in M]
    assert all(A[i][j] == D*M[i][j] for i in range(4) for j in range(4))
    n = 96
    err = Q(16**(n+1), factorial(n+1))/(1-Q(16, n+2))
    assert err < Q(1, 10**34)
    denominator = factorial(n)*D**n
    columns = []
    for j in range(4):
        v = [int(i == j) for i in range(4)]
        total = [0]*4
        weight = denominator
        for i in range(n+1):
            total = [a+weight*b for a, b in zip(total, v)]
            if i != n:
                assert weight % (D*(i+1)) == 0
                weight //= D*(i+1)
                v = [sum(a*b for a, b in zip(row, v)) for row in A]
        assert weight == 1
        columns.append(total)
    # Round each column down to 10 decimal places. Frobenius rounding
    # error is <= 4 units of the last retained place in the 4-by-4 matrix.
    scale = 10**10
    rounded = Matrix([[Q(i*scale//denominator, scale) for i in col]
                      for col in columns]).T
    delta = 2*err+Q(4, scale)
    assert delta < Q(1, 10**9)
    assert sum(i*i for i in rounded**3) < Q(".0048")
    # The exact propagator is contractive. Telescope its cubed difference.
    assert 3*delta*(1+delta)**2 < Q(1, 10**8)
    assert Q(".0048") < Q(".0699")**2
    assert Q(".0699")+Q(1, 10**8) < Q(".07")
    assert Q(".07")**6 < Q(".000001")
    left, right = columns[:2]
    a = Q(sum(x*x for x in left), denominator**2)
    c = Q(sum(y*y for y in right), denominator**2)
    b = Q(sum(x*y for x, y in zip(left, right)), denominator**2)
    lo, hi = Q(".2601"), Q(".6599")
    assert a > lo and (a-lo)*(c-lo) > b*b
    assert hi > a and (hi-a)*(hi-c) > b*b
    # A row-sum error <= err gives a Euclidean action error <= 2*err.
    # The polynomial has norm < 1 on these two columns.
    assert 4*err+4*err**2 < Q(".0001")
    return prefix


def obstruction():
    prefix = donor_prefix()
    e0 = Q(".9781151496823585")
    top = Q("1.824")/2
    assert Q("1.79")*Q("1.26")/2 > 1
    assert e0*Q("4.82")*top-e0**2/Q("4.71")**2 < Q("4.261")
    assert e0*Q("4.82")/top < Q("5.175")
    assert Q("4.78")*Q("1.79")/2-e0/Q("4.68")**2 > Q("4.233")
    for y in (Q("1.26"), Q("1.66")):
        mass = Q("4.261")*y*y+Q("5.175")
        fraction = Q(".983")*(Q("22.09")-mass)/(Q("1.016")*Q("12.89"))
        duration = prefix*Q("4.7")*Q("1.016")/(Q("4.233")*y)
        exponent = 2*34**2*duration
        assert fraction/exp_bounds(exponent)[1] > Q(".102")


def uniform_capture():
    """All-angle slope and end mass bounds, then witnesses for both gates."""
    e0 = Q(".9781151496823585")
    omega = Q("1511.7043847258083")
    g, h = Q("66.53692346204019"), Q("116.64192840712242")
    assert g*g+h*h < 135**2
    assert omega**2*(g*g+16*h*h) < 713000**2
    a_min, a_max = Q("4.699"), Q("4.7")
    w_min = Q(".983")
    bs_max = Q("4.82")*Q("1.824")
    assert bs_max/(a_min*w_min) < Q("1.91")
    assert (bs_max/w_min)**2*e0/a_min < Q("4.09")**2
    assert 2*(Q(".912")+2*e0/Q("4.68")**3)*Q("3.2") < 6
    C_log = 6*Q("1.91")/Q("4.18")+Q(".017")/2+(a_min**-2+2*Q(".017")**2)/w_min
    assert C_log < Q("2.8")
    assert Q("4.09")*(Q("2.8")*135+Q("1.91")*713000) < 5600000
    # Donor remnant after nine prefixes, using the cube estimate above.
    y_max = Q("1.000001")
    assert Q(".912")*y_max < 1
    b_min = Q(".895")
    beta_max = Q("4.82")*(b_min+1/b_min)/2
    assert 2*e0*y_max*(beta_max-e0/2/Q("4.71")**2) < Q("9.45")
    assert (Q("22.09")-Q("9.45"))/(2*Q("1.016")) > Q("6.2")
    def loss(F):
        return Q(".079258")*5600000**2/F**6
    for F, limit in [(160, ".024"), (200, ".0063"), (400, ".0001"), (800, ".0000016")]:
        assert loss(F)/Q("6.2") < Q(limit)
    S = loss(160)
    assert S < Q(".14815")
    S = Q(".14815")
    z = Q(".051")
    assert a_min**-2 < z < 1/(2*Q("9.45"))
    d = z*z-a_max**-4
    P = Q(".017")**2 + (Q("9.45")+2*Q("1.016")*S)*d + S*S*d*d - (z-a_min**-2)
    B = Q(".01272")+S*z*z
    assert P < Q("-.00004")
    assert B*(2+B)+Q("9.45")*z*z-z < Q("-.000038")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    algebra()
    onset(1, Q("1.5936242600"), Q("1.5936242601"), Q(".07925725"), Q(".07925726"))
    onset(3, Q("3.5399373479"), Q("3.5399373480"), Q("11.226765"), Q("11.226766"))
    obstruction()
    uniform_capture()
    print("Optimal capped input, onset constants and all-angle gates at caps 34 and 160 passed")
