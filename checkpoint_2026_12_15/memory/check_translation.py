"""Time-reversal records and endpoint bounds in TRANSLATION.md."""
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise RuntimeError('Enable assertions')


def zero(expr):
    assert s.simplify(expr)==0,expr


# Integrands transform under s -> L-s for every real oscillator frequency.
x,t = s.symbols('phase lag',real=True)
zero(s.cos(x-t)-s.cos(x)*s.cos(t)-s.sin(x)*s.sin(t))
zero(s.sin(x-t)-s.sin(x)*s.cos(t)+s.cos(x)*s.sin(t))
Y,pi = s.symbols('Y pi')
zero((s.cos(x)*Y+s.sin(x)*pi)**2+(s.sin(x)*Y-s.cos(x)*pi)**2-Y**2-pi**2)
a,z = s.symbols('width z',positive=True)
B = z*(1-z/a)**2
zero(B.diff(z).subs(z,0)-1)
zero(B.diff(z).subs(z,a))
zero(s.integrate(B,(z,0,a))-a*a/12)
pulse = 30*z*z*(1-z)**2
zero(s.integrate(pulse,(z,0,1))-1)
zero(pulse.subs(z,s.Rational(1,2))-s.Rational(15,8))
assert s.factor(pulse.diff(z)-60*z*(1-z)*(1-2*z))==0

# Scalar equation converted to lag derivative.
R,c,w,Z,Vp,lap = s.symbols('R c w Z Vp lap')
g = s.sqrt(8)
force = -g*Z/c**4
du = force-Vp+lap+3*w*force/(4*R)
zero(-g*c*c*du-g*c*c*(Vp-lap)-8*(1+3*w/(4*R))*Z/c**2)

# Trace curvature correction at zero field gradient.
e,p,k,r = s.symbols('e p k r')
def trace(e,p):
    return e-e**2-3*p-3*e*p
zero(trace(e+k+r,p+k+r/3)-trace(e,p)+(2+5*e+3*p)*k+3*(e+p)*r+4*k*k+6*k*r+2*r*r)

lo,hi = Q('4.542'),Q('4.7')
cmin = Q('.966')
Rmin,Rmax = Q('.0000024'),Q('.000511')
L,P,delta = Q('1.004'),Q('.0001'),Q('1e-5')
assert Q('1.001')==L-Q('.003') and Q('1.003')==L-Q('.001')
assert Q(15,8)*P/Q('.002')==Q('.09375')
assert Q('2.82')**2<8<Q('2.83')**2
assert Q('.072')/lo**2 < Q('.0035')
assert Q('2.83')*(Q('.008')+Q('.0035')) < Q('.033')
A = Q('27.5')
assert 8*(1+3*Q('.000007')/(4*Rmin))/cmin**2 < A
norm = 2*101*delta**2/12
assert A*norm < 1
assert (Q('.033')+A*101*P)/(1-A*norm) < Q('.32')
correction = Q('5.4e-10')
assert norm*Q('.32') < correction
integral = Q('.000100001')
assert P+2*Q('.32')*delta**2/12 < integral
assert Q('101')*integral**2/2 < Q('.00000051') < cmin**4*Q('1e-6')
assert integral/Q('2.82') < Q('.00065')*(Q('2.85')-Q('1.97'))

# Kernel interval controls. Bound exp(-.3) by 1-.3.
assert Q('2.82')*(100*P*Q('.7')-Q('.001')*Q('.09375')-correction) > Q('.0194')
assert Q('.525')*L < 1 and Q('.522')-Q('.522')**3/6>Q('.49')
assert Q('.0000228')/Q('.49')+Q(400,2**100)+101*(1+L)*Q('1e-8')<Q('.00006')
assert Q('2.83')/cmin**4*(P*Q('.00006')+correction) < Q('2.2e-8')

assert (Q('.001214')/cmin**3)**2/2 < Q('1e-6')
assert (2+8*Q('.016')+3*Q('.00102'))*Q('1e-6')+12*Q('1e-12') < Q('5e-6')
high,low = Q('.0068')+Q('5e-6'),Q('.00226')-Q('5e-6')
assert high-Q('.072')*Q('.0194')/(4*Rmax*hi**2) < -Q('.024')
assert low-Q('.072')*Q('2.2e-8')/(4*Rmin*lo**2) > Q('.00224')
assert low-Q('4.051')*Q('.008')*Q('.012')-Q('.000007')**2 > Q('.00186')
print("Quiet time-reversed records, endpoint compatibility and opposite local volume signs passed")
