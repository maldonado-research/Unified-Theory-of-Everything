"""Synchronized reconstruction from the shifted junction, and an exact wave test."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

a,x,k,H,h,hm,beta,Y,w,T,J,v,de,dp,u,chi,F,Vp,du,dphi = s.symbols(
    "a x k H h hm beta Y w T J v de dp u chi F Vp du dphi")
m = k-3
q = m+6*x
K = k/a**2
G = s.Rational(3,2)-12*x/q
L = 1/(2*a*q)
D = q/(3*a**2)-1-x/a**2
U = 2*((G-1)*D+(2*m-q+12*x)/(3*a**2))
betad = 3*H*h
Hd = (1-2*x)/a**2+3*beta*h
Delta = de-3*H*J
z = beta*Y-6*a**3*Delta
C = T-H*L*Y
coef = 3*h+(s.S.Half-G)*beta
A = L*(-(D+U)*Y/2+coef*z+H*w)
Ld = (s.S.Half-G)*H*L
Cd = A-(Hd*L+H*Ld)*Y-H*L*w
gain = k*m/(3*a**3*q**2)
ans = -gain*Y-6*a**3*L*coef*Delta
num = s.together(Cd-ans).as_numer_denom()[0]
assert s.rem(num,beta**2-H**2-1-(1-x)/a**2,beta)==0
theta = -H*Y/(6*a**3)-3*beta*(J-h*T)-K*(v-T)/3-Hd*T
assert s.factor(theta-q*C/(3*a**2)+3*beta*J+K*v/3)==0
bd = theta+K*v/3
ded = -3*H*(de+dp)-3*h*bd+K*J
Jd = -3*H*J-dp
zd = betad*Y+beta*w-6*a**3*(3*H*Delta+ded-3*Hd*J-3*H*Jd)
assert s.factor(zd-beta*w+6*a*q*(J-h*T))==0
rad = de-u*du-Vp*chi
md = -3*H*(J+u*chi)-rad/3+F*chi
assert s.expand(md-(F-Vp-3*H*u)*chi-u*du-Jd.subs(dp,u*du-Vp*chi+rad/3))==0
g = a**s.Rational(3,2)*q
assert s.factor(q/(3*a**2)*gain*2*g-2*k*m/(9*a**s.Rational(7,2)))==0

# Exact polynomial manufactured fields exercise both orientations and the radial sign.
t,r,i,j = s.symbols('t r i j')
P = 2*r**2+3*r*t-7*t**4+r**3*t**2
y = P.subs(r,t)
I = s.integrate(P.diff(r).subs({r:i,t:i}), (i,0,t))
f = P.subs(t,0).subs(r,t)
source = -P.diff(t,r).subs({r:i,t:j})
for data,inner in [(I,(j,t,i)), (f,(j,t,0))]:
    built = y+data.subs(t,r)-data+s.integrate(source,inner,(i,t,r))
    assert s.expand(built-P)==0
print("Proper-time expansion, lapse, momentum, normal constraint and both null integrations passed.")
