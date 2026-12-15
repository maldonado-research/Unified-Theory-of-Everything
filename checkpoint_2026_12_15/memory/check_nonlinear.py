"""Exact stress, initial constraints and sign tests for NONLINEAR.md."""
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise RuntimeError('Enable assertions')


def zero(x):
    assert s.expand(x) == 0, x


# Rotate the spatial basis so the field gradient lies along axis 1.
u, G, V, Vb, R, a = s.symbols('u G V Vb R a', real=True)
w = G**2
eta = s.diag(-1, 1, 1, 1)
grad = s.Matrix([u, G, 0, 0])
T = grad*grad.T-eta*((w-u**2)/2+V)+s.diag(R, R/3, R/3, R/3)
S = eta*T-s.eye(4)
K = -3*S+s.trace(S)*s.eye(4)
e = T[0, 0]
p = s.trace(T[1:, 1:])/3
q = -T[0,1]
Pi = T[1:, 1:]-p*s.eye(3)
zero(e - V - R - (w+u**2)/2)
zero(p + V - R/3 - u**2/2 + w/6)
zero(s.trace(Pi**2)-2*w*w/3)
L = (s.trace(K)**2-s.trace(K**2)-12)/6
zero(L - (e-e**2-3*p-3*e*p + 3*q**2 - w*w))
local = eta*(-3*s.eye(4)+s.trace(K)*K-K*K)
zero(local[0, 1]+6*(1+e)*q-9*Pi[0, 0]*q)
zero(s.trace(eta*local)-6*L)
ref = {V:Vb,G:0}
eb,pb,Lb = [v.subs(ref) for v in (e,p,L)]
zero(L-Lb-(4+eb-3*pb)*(V-Vb)-2*(V-Vb)**2-(1+V+2*u*u-R)*w+w*w)

# Time-slice Gauss and acceleration divergence at the pole.
F, chi, eps, m, Hdot = s.symbols('F chi eps m Hdot', positive=True)
phi = eps*(1-s.cos(m*chi))
lap = phi.diff(chi, 2)+2*s.cot(chi)*phi.diff(chi)
pole = s.limit(lap,chi,0)
zero(pole-3*eps*m**2)
acc = Lb-1/a**2+F*pole/(4*R*a**2)
zero(acc.subs(eps,4*R*a**2*Hdot/(3*F*m**2))-(Lb-1/a**2)-Hdot)

# Exact rotation preserving each oscillator energy.
Y, pi, alpha = s.symbols('Y pi alpha', real=True)
Y1 = Y*s.cos(alpha)-pi*s.sin(alpha)
pi1 = Y*s.sin(alpha)+pi*s.cos(alpha)
assert s.trigsimp(Y1**2+pi1**2-Y**2-pi**2)==0
assert s.trigsimp((Y1-Y)**2+(pi1-pi)**2-2*(1-s.cos(alpha))*(Y**2+pi**2))==0
assert s.trigsimp(Y1-Y-(Y*(s.cos(alpha)-1)-pi*s.sin(alpha)))==0

# Reference bounds and one-sided signs, using exp(-x) <= 2**(-x).
low,high = Q('.00226'),Q('.0068')
Rmax,amax,amin = Q('.00051'),Q('4.7'),Q('4.542')
gmin,gmax = Q('2.82'),Q('2.83')
assert gmin**2 < 8 < gmax**2
assert Q('10.1')*(Q('1.97')-Q('.41')) > 15
assert Q('.0066')/Q('10.1')*(1-Q(1,2**15)) > Q('.00065')
assert Q('2.85')-Q('1.97') > Q('.5')
Zmin = gmin*Q('.00065')*(1-Q(1,2**50))-Q('.162')/2**50-Q('.000162')
Fmin = Q('.0047')
assert gmin*Zmin>Fmin
budget = Q('.024')
change = 3*budget*Fmin/(4*Rmax*amax**2)
assert high-change < -Q('.0007')
assert low+change > Q('.0097')
assert 4*Rmax*amax**2*high/(3*Fmin) < Q('.022')
assert 2*budget/4 <= Q('.012') < Q('3.17')
assert (budget/(2*amin))**2<Q('.000007') and 1-Rmax>0
assert low-(4+4*Q('.01272'))*Q('.008')*Q('.012')-Q('.000007')**2 > Q('.00187')

# Bounds on sine moment and low-mode projection, including shifted spectra.
tlo,thi,err = Q('5.994'), Q('6.006'), Q('1e-8')
lo, hi = Q('.522'),Q('.525')
assert Q('3.14')/thi-err>lo and Q(22,7)/tlo+err<hi
assert (1-err)*40000/(thi*(10000+hi**2))>Q('.66')
assert (1+err)*4/tlo<Q('.67')
assert lo*(Q('2.85')-Q('.044')) > Q('1.46')
assert hi*Q('4.05')/Q('.966') < Q('2.21')
# On [1.46,2.21] concavity reduces the check to the endpoints.
for x in (Q('1.46'),Q('2.21')):
    assert x-x**3/6+x**5/120-x**7/5040+x**9/362880-x**11/39916800>Q('.80')
assert Q('.80')*Q('.0012')==Q('.00096')
assert Q('.66')*Q('.00096')>Q('.00063')
assert Q('.67')*(Q('.0012')+gmax*(Q('.00003')+Q('.009')))<Q('.02')
angle = Q('.01')/2
assert 1-angle**2/6>Q('.99')
assert Q('.99')*Q('.00063')>angle/2*Q('.02')
print("Nonlinear phase pair, flux constraint, pole signs and volume minima passed")
