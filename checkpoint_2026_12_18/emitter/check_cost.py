"""Independent integrated cost, sharp constants and clamped extension."""
import sympy as s
from math import factorial

if not __debug__:
    raise RuntimeError("Enable checks")

x,t = s.symbols('x t',real=True)
L,N,g,d,b = s.symbols('L N g d b',positive=True)
a,h = s.symbols('a h')
n = s.Symbol('n',positive=True,integer=True)
trig = a*s.cos(n*x)+h*s.sin(n*x)
second = s.diff(trig,x,2)*(s.pi/L)**2
rhs = L/(s.pi*g*N)**2 * L/s.pi * s.integrate(second**2,(x,0,s.pi))
lhs = (n/g)**2*(n*s.pi/(L*N))**2*(a**2+h**2)/2
assert (rhs-lhs).simplify()==0
assert s.integrate(s.sin(x)*s.cos(3*x),(x,0,s.pi))==0
assert s.integrate(s.sin(x)*s.cos(2*x),(x,0,s.pi))!=0

u,v,y,z = s.symbols("u v y z")
curve = y+(z-y)*x*x*(3-2*x)+d*x*(1-x)*((1-x)*u-x*v)
assert [curve.subs(x,i).expand() for i in (0,1)]==[y,z]
assert [(curve.diff(x).subs(x,i)/d).simplify() for i in (0,1)]==[u,v]
val = s.integrate(curve.diff(x,2)**2,(x,0,1))/d**3
assert s.expand(val-12*(z-y-d*(u+v)/2)**2/d**3-(u-v)**2/d)==0

coef = s.symbols("q:8")
trial = sum(q*x**i for i,q in enumerate(coef))
rows = [trial.diff(x,i).subs(x,j)-int(i==0 and j==1) for i in range(4) for j in (0,1)]
poly = trial.subs(s.solve(rows,coef))
assert s.expand(poly.diff(x)-140*x**3*(1-x)**3)==0
for order, expected in [(3,100800),(8,s.Rational(588107520,437))]:
    first = (x*(1-x))**order * factorial(2*order+1)/factorial(order)**2
    assert s.integrate(first.diff(x,3)**2,(x,0,1))==expected
    assert s.integrate(first,(x,0,1))==1

A,B,Q = s.Function("A")(t),s.Function("B")(t),s.Function("Q")(x)
q = Q.subs(x,1+t/b)
scaled = b**4*(A*q.diff(t,2)+B*q.diff(t)).diff(t,2)
test = (A*Q.diff(x,4)+b*(2*A.diff(t)+B)*Q.diff(x,3)
        +b**2*(A.diff(t,2)+2*B.diff(t))*Q.diff(x,2)+b**3*B.diff(t,2)*Q.diff(x))
assert (scaled-test.subs(x,1+t/b)).simplify()==0
print("Proper-time energy, gap extension, switch jet and both H4 seminorms verified")
