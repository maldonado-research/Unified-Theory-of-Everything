"""Check sufficient inequalities in DENSITY.md using rational arithmetic.

This checks the numerical margins of the argument, conditional on its
equations and input inequalities. It does not integrate a trajectory.
"""

from fractions import Fraction as F


def check():
    a_min, a_max = F("1e34"), F("1e68")
    a5_min, a0_max = F("5e63"), F("1e35")
    R_min, R_max = F("1e128"), F("1e130")
    b, m = F("1e-8"), F(".05")
    hmax, emax, s0 = F(".0002"), F("1.95e-8"), F("1.9e-8")
    slope, eps0 = F("1e60"), F("1e-10")
    sig = slope / a_min**3
    assert sig == F("1e-42")
    assert F("1e-27") / ((1 - F(1, 8))*F("1e-174")) == F(8, 7)*10**147
    assert emax*(2+emax) < hmax**2
    assert 2*emax < (F(".004")*m)**2
    assert 2*(R_min-1) > R_min

    # Before the echo, log(s)/s <= 1/e < 3/8 for s >= 1.
    d4_pre = 2*a0_max**4*F("1e-200") + 18*slope**2*F(3, 8)**2/a_min**2
    assert d4_pre < F("3e52")
    assert d4_pre/a5_min < F("1e-10")
    assert (18*slope)**2/a5_min**3 < F("1e-64")
    assert 5 + 1 + 5/a5_min**2 < 7
    # sqrt(2)<1.42, sqrt(7)<2.65
    assert F("1.42")**2 > 2 and F("2.65")**2 > 7
    assert F("1e-5") + F("1e-32") + F("1.42")*(1+F("2.65")) < 6
    d4 = F("1e70")
    assert max(d4_pre, 36*a_max) <= d4

    # Proper-time damping of a^ell L, including the bulk signal.
    damp = F(".0008")
    assert F(".002") - 6*hmax >= damp
    assert F(".002")*F("1.025") < min(F(".797"), F(".00228"))
    forcing = 79*b*b*hmax**2*d4/damp + 35*b*b*8
    extra = F("4e51")
    assert forcing < extra
    ell6 = a0_max**2*eps0*R_max + a_max**2*forcing
    u3 = F("2.1e95")
    assert ell6 < F("2e190") and 2*ell6/F(".95") < u3**2

    # J bound, including beta_0, the density correction, and the drive.
    assert (4 + 3*b*b/m + 7*hmax*2*b*b/m**2)/F(".95") < F("4.3")
    Lmax = eps0*s0 + extra/a_min**4
    assert Lmax < F("2e-18")
    assert 2*emax < 1
    Jpre = F("4.3")*Lmax + 7*hmax*(d4/a_min**4+sig**2) + 3*b*sig
    assert Jpre < F("1e-17") < 4*emax
    assert d4/a_min**4 <= F("1e-66")
    assert ((b/10+sig+F("1e-33"))/2)**2 < F("1e-18")

    # Divide by G >= 2(R_0-1) or use H/(H^2+y) <= a/2.
    j1 = F("4.3")*(eps0*R_min + extra)/(2*(R_min-1))
    j2 = F("3.5")*(d4/a_min**3 + a_max*sig**2)
    j3 = 3*b*sig*a_max*u3/R_min
    assert j1 < F("2.2e-10") and j3 < F("7e-15")
    clock = F("2.1e-8")
    assert emax + (1+emax)*(j1+j2+j3) < clock
    assert 7*2*F("1e-18")/a_min < F("4e-26")**2
    signal = F("1e-24")
    assert 6*(1+emax)*F("4e-26") + 8/a_min**3 < signal
    assert F("2.5")*clock + signal < F("6e-8")

    # Radius bounds. Use 8/3 < exp(1) < 11/4 and exp(z) <= 1/(1-z).
    delta = F("3e-8")
    assert clock < delta
    assert (2+s0)*(1+3*eps0)*R_max+10 < F("3e130")
    assert F("3e130")/a_min**2 < F("2e31")**2
    assert F("2e31") < F(8, 3)**80
    z = 80*delta/(1-delta)
    assert 0 < z < 1 and F("3e130")/(1-z)**2 < F("2e65")**2
    assert F("2e65")*F(11, 4)**6 < a_max
    assert F("6.10")-5-delta/2 > F("1.09")
    assert F("6.15")-5+delta/2 < F("1.16")
    # sin t <= t-t^3/6+t^5/120 and cos t >= 1-t^2/2+t^4/24-t^6/720
    for t, limit in ((F("1.16"), F("2.4")), (F("1.2"), F(3))):
        lower = 1-t**2/2+t**4/24-t**6/720
        assert lower > 0 and t-t**3/6+t**5/120 < limit*lower
    assert (1+F("2.4")**2)/2 == F("3.38")
    assert R_min/F("3.38") > a5_min**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
    print("PASS  Conditional density slope and conformal clock margins")
