"""Label correction, impulse and comparison inequalities in LABELS.md."""
from fractions import Fraction as F
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

c,X,d,r,Eb,E,delta = s.symbols('c X d r E_b E delta')
R = (X**2/2+d+r+Eb)/c**4
adjusted = r+Eb+c**4*delta-E
assert s.simplify((X**2/2+d+adjusted+E)/c**4-R-delta) == 0
assert s.simplify((X**2/2+d+adjusted-Eb+E)/c**4-R-delta) == -Eb/c**4
k,B,u = s.symbols('k B u')
assert s.expand(X*(-k*X-B*u)+k*X**2)==-X*B*u
v = s.symbols('v')
assert s.integrate(30*v**2*(1-v)**2,(v,0,1))==1
assert 50*s.Rational('0.00004')*s.integrate(1-3*v**2+2*v**3,(v,0,1))==s.Rational('.001')

lo,hi = F('.1597'),F('.1626')
assert (F('.16088')*(F('4.699')/F('4.7'))**2)**3 > lo**3*F('1.01')**2
assert (2*F('.01303'))**3 < hi**6*F('.99')**4
assert (F('.0045')*F('.01303'))**3 < F('.0000595')**3*F('.99')**4
assert F('2.299e-6')**3 < F('2.4e-6')**3*F('.99')**4
assert F('.162')-lo==F('.0023') and hi-F('.161')<F('.0023')

def upper(b,t):
    b,t = F(b),F(t)
    C = hi+2*(F('.001')+50*b)
    A = F('.0023')+50*b+F('.01')*t*C
    return A,F('.0000595')+F('.01')*t*C**2+A**2/2

A,Q = upper(0,'.0165')
assert A<F('.00233') and Q<F('.000067')
# Initial d of the driven preparation. Bound exp(z) by 1/(1-z).
z = F('.02')*F('1.004')
assert 0 < z < 1
assert F('.00233')**2*z/(2*(1-z)) < F('2.4e-6')
cmin = F('.966')
assert (F('.001214')/cmin**3)**2/2 < F('1e-6')
Rcom = cmin**4*(F('.013')-F('.01272')-F('1e-6'))
assert Rcom>F('.0002429')
assert F('.0002429')-F('.000067') == F('.0001759')
gain = cmin**4*F('1e-6')-F('5.1e-7')
assert gain>0 and F('.0001759')>F('.000175')>F('.0000595')
assert F('.0002429')+gain > F('.000243')
assert upper(0,'.65')[1] < F('.000242')
assert upper('.0003','.044')[1] < F('.000228')
print('Corrected radiation label, primitive areas, cutoff and exit bounds passed')
