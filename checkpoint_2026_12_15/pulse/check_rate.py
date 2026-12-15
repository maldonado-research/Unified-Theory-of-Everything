"""Conditional bounds on the last 0.01 of conformal history."""
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def identities():
    c, g, Z, G, T, u, Vp = s.symbols("c g Z G Theta u Vp", positive=True)
    # Proper-time rates, then convert to backward conformal lag.
    du = G-3*T*u-Vp-g*Z/c**4
    dc = c*T
    df = -c*g*(dc*u+c*du)
    assert s.simplify(df - (g**2*Z/c**2+g*c**2*(Vp-G+2*T*u))) == 0
    assert s.simplify(-c*s.diff(1/c, c)*dc-T) == 0
    # Backward Duhamel kernel, first component of a rotation.
    t, omega = s.symbols("lag omega", real=True)
    R = s.Matrix([[s.cos(omega*t), s.sin(omega*t)],
                  [-s.sin(omega*t), s.cos(omega*t)]])
    assert R.diff(t) == -omega*s.Matrix([[0, -1], [1, 0]])*R
    assert R.subs(t, 0) == s.eye(2)
    # At a pole, dot G = u div(a) and S = G - 2 Theta u.
    A, dH, m = s.symbols("L_eps_over_a2 dH m")
    dS = -u*A/4-2*u*(dH+m-A/12)
    assert s.expand(dS+u*(2*(dH+m)+A/12)) == 0


def reference():
    c0 = Q(".966")
    assert Q("1.001")*Q(".162") < Q(".163")
    assert (Q(".161")/(Q(".00004")*Q(".96"))*Q(15,8)+50)/c0**2 < 8500
    assert Q(".01272")*Q(3,2)/Q(".0012") < 16
    common = 3*Q(".163")/c0**4
    rise = 7*Q(".028")**2/Q(".00006")
    assert rise+3*(8500*Q(".18")+16+common+2*Q(".017")*Q(".18")) < 5000
    assert 3*(Q(".008")+common+2*Q(".017")*Q(".035")) < 2
    assert 2+5000*(Q(".001")+Q(1,2**190)) < 8
    assert Q(1,1)/Q("4.542")**2+2*Q("9.402")/Q("4.542")**4+3*Q("1.016")*Q(".00102") < 1
    assert Q(".001214")/c0**3 < Q(".00135")


def exact():
    # Taylor upper bound on exp(1/2), tail from k=5.
    assert sum(Q(1,2**k*s.factorial(k)) for k in range(5))+Q(1,32*120)*Q(12,11) < Q("1.65")
    lo, hi = Q(".95"), Q("1.7")
    assert 1/Q(".966")+Q(".01") < 1/lo
    assert 1/Q("1.65")-Q(".01") > 1/hi
    assert 3*hi*Q(".2")+Q(".162") < Q("1.2")
    assert 101*Q("1.2")+8 < 130
    dz = 8*(138/lo**2+4*Q(".00502")/lo)
    dv = 3*(4*hi**3*Q(".008")+2*hi**2*Q(".0025")*hi*Q(".2"))
    ref = 3*2*Q(".035")
    assert dz+dv+ref < 1230 and 3*hi**2 == Q("8.67")
    assert 1230+Q("8.67")*120000 < 850000000*Q(".55")/440-90
    assert hi*(1+2*Q(".2"))*50000 == 119000
    m = 3*Q(".00102")*Q(".00051")
    assert Q("1.65")*Q(".00135")*(440/(12*Q("4.542")**2)+2*(Q(".0068")+m)) < Q(".0041")


def approximate():
    lo, hi = Q(".95"), Q("1.02")
    N, err = 16384, Q("1e-12")
    assert 1/(Q(439,440)-Q(".01")) < hi
    assert 3*Q(".00135")/439 < Q(".00001")
    assert Q(".00001")+Q(".01")*Q(".0004") == Q(".000014")
    assert 101*N*err**2 < Q("1.3e-9")**2
    assert 40000/Q("5.994")*(1+Q("1e-8"))*(1+Q("1e-8")/Q(".522"))**2 < 82**2
    assert 82*N*err < Q("1.35e-6")
    assert 1/(220*Q(".966")**2) < Q(".0049")
    assert 2*(1+Q(".017"))/lo < Q("2.15")
    drift = 8*((Q("1.35e-6")+101*Q(".000014"))/lo**2+2*Q("1.3e-9")/lo
               +Q(".0049")*8+Q("2.15")*(Q(".00502")+Q(".08")))
    extra = 3*(4*hi**3*Q(".008")+2*hi**3*Q(".0025")*Q(".2")+2*Q(".035")+2*hi**2)
    assert drift+extra < Q("8.4")
    assert 8*101*Q(".00005")/lo**2 < Q(".045")
    assert Q("8.4")/(1-Q(".045")) < 10


if __name__ == "__main__":
    identities()
    reference()
    exact()
    approximate()
    print("Passed local drive, rotation, reference, derivative and pole bounds")
