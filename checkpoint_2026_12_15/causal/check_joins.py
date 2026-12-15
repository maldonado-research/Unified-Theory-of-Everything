"""Jump algebra and exact rational estimates for JOINS.md."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

u, beta, K, R, hh, chi, v, dF, F, gain, a, q = s.symbols(
    "u beta K R h_m chi v dF F gain a q")
# dF is the jump in the first derivative of the force variation.
# F is the jump in the second derivative of the background force.
r2 = -u*dF
p2 = u*dF + r2/3
hm2 = -4*u*F/3
m3 = -r2/3 + F*chi
v3 = (m3-v*hm2)/hh
C3 = (3*a**2/q)*(-3*beta*p2+K*v3/3)
target = u*(-2*beta + K/(9*hh))*dF + K*(chi/hh+u*v/R)*F/3
assert s.cancel((C3-3*a**2*target/q).subs(hh,4*R/3)) == 0

y = s.Symbol('y')
gate = y**2*(3-2*y)
assert s.integrate(gate, (y,0,1)) == s.Rational(1,2)
assert s.integrate((1-y)*gate, (y,0,1)) == s.Rational(3,20)
assert s.integrate((1-y)*gate.diff(y), (y,0,1)) == s.Rational(1,2)
assert -gate.diff(y,2).subs(y,1) == 6

def f(values):
    return tuple(map(s.Rational, values.split()))

# Bootstrap the background through trigger saturation.
H, c, T, dt, X, x0, rise = f(".017 .9978 .000782 .00075 .162 .160 2e-7")
W, Vpp, ph, U, p0, Xlo = f(".00004 53000 .8e-6 .0035 .995 .16088")
assert c < s.Rational("4.69")/s.Rational("4.7") and c**-4 < s.Rational("1.01")
assert Xlo*(s.Rational("4.699")/s.Rational("4.7"))**2*(1-s.Rational(".01")*
       (s.Rational(".0108")+T))-50*W/25 > x0
assert dt < 100*rise/X**2 < 100*rise/x0**2 < T
assert 1-gate.subs(y,s.Rational(1,25)) > p0
assert 101*T*U < s.Rational(".00028")
assert Vpp*W/25+3*H*U+101*T*U/c**4 < s.Rational(".086")
drive, rem = f("8.2 .086")
assert 50*X/c**4 < drive
assert drive*T/2+rem*T < U
assert ph > drive*T*T*3/20+rem*T*T/2
assert x0*50*p0*dt/2-rem*T > s.Rational(".0029")
assert 300*ph/W**2 <= 150000
assert 50*X/c**4+101*T*U/c**4 < drive
assert drive+rem+H*U < s.Rational("8.4")
# Bootstrap the variations. N=1 fixes the clock variation.
S, Ch, V, E, DX, DL, DU, hm0 = f(".15 .00012 .0001 1e-6 .121 2.89e-6 3.51e-6 .017")
assert 2*x0**2/3 > hm0
assert S*T < Ch
assert 48*50/s.Rational("4.69")**2 < 110
assert 101*T*(S+(U+T/c*s.Rational("8.4"))/3) < s.Rational(".013")
ddmax = s.Rational(".02")*X*DX*T
dini = 4*s.Rational("2.4e-6")/3
assert DL < dini-ddmax < dini+ddmax < DU
da = 150000*Ch+75*DU/rise
assert 2*X/3+T*(DX/100+50*S+U*da) < DX
r = E+U*S+Vpp*ph*Ch
p = U*S+Vpp*ph*Ch+r/3
assert T*(3*H*(E+p)+110*(U*U*V+U*Ch)) < E
assert T*(3*H*s.Rational(".000002")+r/3+drive*Ch) < hm0*V
assert s.Rational(".000002") > 4*s.Rational(".013089")*V/3
rest = 3*H*S+(110+Vpp)*Ch+110*U*V+4*drive/3 + (
    50*DX+150000*X*Ch+s.Rational(".013"))/c**4
assert rest < 28
assert drive*DU*T/rise + 28*T < S
upper = -x0*50*p0*DL*dt**2/(2*rise)+14*T**2
assert upper < -s.Rational(".00002")
assert upper+4*U*V/3 < 0
print("Trigger saturation, rigorous chi upper bound", float(upper),
      "strict positive second derivative jump in the hidden trace")

# If the input stays C² after hiding the rate up to saturation, the rate reappears.
theta3 = -3*beta*(-2*u*dF/3)-K*v3/3
assert s.cancel((theta3+target).subs(hh,4*R/3)) == 0
force_jump_min = 300*x0*p0*(x0*x0/(100*rise))**2
cubic_min = force_jump_min*s.Rational(".0029")*2*DL/(X*X/100)/6
assert cubic_min > 800
print("Lower bound on the forced cubic coefficient", float(cubic_min))
