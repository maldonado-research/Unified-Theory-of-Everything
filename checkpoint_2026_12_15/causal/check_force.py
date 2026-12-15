"""Rational consequences of the trajectory estimates in POLE.md."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def r(x):
    return Q(str(x))


g, low, high, err = r(2.829), r(.95), r(1.07), r(.000163)
assert r(2.82)**2<8<g**2
for z in (4,22):
    assert 100*(g/low**2-z)+g*z*z < -40
assert r(.5)/high>Q(18,40)
assert 1-4*g/100>r(.8868) and r(.8868)*low**3>r(.76)
assert low**3*r(.006925)-g*err/low>r(.0054)
assert 8/r(.76)<r(10.6)
assert r(.0054)*(1-Q(1,2**10))/r(10.6)>r(.0005)
assert r(2.05)-r(.5)*high>r(1.5)
assert r(2.82)*r(.0005)*(1-Q(1,2**50))/high**2-err>r(.00106)
assert r(.029)/2**13+r(.0116)/r(6.5)<r(.00179)
assert r(2.82)*r(.00106)/high**4>r(.00228)
assert g*(4*r(.00179)/r(.8868)+err)/low**4<r(.029)
assert (r(.013)-r(.001)*r(.01223)-r(.0012)*6*r(.00065)*5
        -r(.01272)-r(.006)**2/2)>r(.000226)
assert 12*r(.000226)*r(.001)==r(.000002712)
print('Force sign, density and pole threshold passed')
