"""Algebraic comparisons for the compact massive sphere."""
import sympy as s

x,q,y,z=s.symbols("x q y z",positive=True)
half=s.Rational(1,2)
P=(2-x)**4/(11*x**2)
rho=3*P+8*(2-x)**3/(11*x)
assert s.cancel(P+2*x*s.diff(P,x)+rho)==0
assert rho.subs(x,1)==1 and rho.subs(x,2)==P.subs(x,2)==0
assert s.diff(rho,x).subs(x,1)/10==-s.Rational(50,110)
assert (rho/6+P/2).subs(x,1)==s.Rational(7,33)
D=s.Function('D')(y)
F=1-2*y*D
slope=x*(D+P/2)/F
# The 00 and radial Einstein equations, using dy/dr=2r.
assert s.simplify(((1-F)/y-2*s.diff(F,y)).subs(s.diff(D,y),(rho-6*D)/(4*y))-rho)==0
assert s.cancel((F-1)/y+2*F*slope/x-P)==0
assert s.cancel(s.diff(P,x)*slope+(rho+P)*slope/(2*x))==0


def beta(a,b):
    return s.gamma(a)*s.gamma(b)/s.gamma(a+b)


for l in range(9):
    angular=lambda f:s.integrate(f*(1-z**2)**l,(z,0,1))
    c=2*s.pi*angular(z**2)
    assert c==s.pi*beta(3*half,l+1)
    assert angular(1)/angular(z**2)==2*l+3
    assert angular((1-z**2)/2)/angular(z**2)==l+1
    K=(q-x)**(l+3*half)/x**(l+2)
    assert s.simplify(-1-2*x*s.diff(K,x)/K-(2*l+3)*q/(q-x))==0
    factor=c*s.gamma(l+5*half)*s.sqrt(s.pi)
    assert factor==s.pi**2*s.factorial(l)/2
    assert s.simplify(c*beta(l+5*half,half)*s.factorial(l+2)/factor)==1
    # Invert a monomial with an eighth or higher order cutoff, then restore it.
    power=max(l+4,8)
    m=power-l-3
    inv=s.factorial(power)/s.factorial(m)*beta(half,m+1)/factor
    assert s.simplify(inv*c*beta(m+3*half,l+5*half))==1
    if l==2:
        assert inv==6144/s.pi**2
h=s.Function('h')(x)
Y=s.Function('Y')(x)
delta=h*(y-Y)**2
assert all(f.subs(y,Y)==0 for f in (delta,s.diff(delta,x),s.diff(delta,y)))
print('Einstein identities, angular factors and Abel inverses through degree eight passed.')
