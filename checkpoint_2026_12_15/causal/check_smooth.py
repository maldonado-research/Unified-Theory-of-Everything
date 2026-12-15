"""Exact arithmetic for the wave approximation estimate."""
import sympy as s
if not __debug__:
    raise RuntimeError('Enable assertions')
i = list(range(-2,3))
w = [1,-4,6,-4,1]
assert sum(map(abs,w))==16
for k in range(4):
    assert sum(b*a**k for a,b in zip(i,w))==0
assert sum(b*a**4 for a,b in zip(i,w))==24
assert sum(b*max(a,0)**3 for a,b in zip(i,w))==4
assert s.Rational(1,16*4*3**3)==s.Rational(1,1728)
x,h,J,M,a,q,k = s.symbols('x h J M a q k',positive=True)
gain = k*(k-3)/(3*a**3*q**2)
assert s.simplify(-3*a**2/q/gain/(a**s.Rational(3,2)*q)+9*a**s.Rational(7,2)/(k*(k-3)))==0
# A C^3 transition on [-h,h]. Its third derivative scales as J/h.
z = (x/h+1)/2
blend = 35*z**4-84*z**5+70*z**6-20*z**7
profile = J*x**2*blend/2
for n in range(4):
    assert s.simplify(profile.diff(x,n).subs(x,-h))==0
    assert s.simplify((profile-J*x**2/2).diff(x,n).subs(x,h))==0
assert s.simplify(blend.diff(x)-70*z**3*(1-z)**3/h)==0
area = s.integrate(profile,(x,-h,0))+s.integrate(J*x**2/2-profile,(x,0,h))
assert s.simplify(area-J*h**3*s.Rational(7,768))==0,area
print('Stencil, jump normalization, inverse gain and cubic approximation rate passed.')
