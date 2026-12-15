"""Leading responses on the wall and the two causal comparisons in FRONT.md."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

Q = s.Rational


def zero(expr):
    assert s.cancel(expr) == 0, expr


# Scalar and matter source terms in the two right-hand expansions.
t, b, u, A2, Ti = s.symbols("t b u A2 Ti")
du = s.integrate(-b*u*t, t)
dr = s.integrate(b*u**2*t, t)
C5 = b*u**2/3
zero(u*du+dr)
zero(u*du+dr/3+C5*t**2)
zero(u*s.integrate(du, t)+C5*t**3/2)
u8 = A2*t**3/3
du8 = s.integrate(-2*A2*Ti*t, t)
dr8 = s.integrate(-A2*t**2*du8+2*A2*Ti*t*u8, t)
C8 = 2*A2**2*Ti/9
zero(u8*du8+dr8)
zero(u8*du8+dr8/3+C8*t**5)
zero(u8*s.integrate(du8, t)+C8*t**6/2)

a, q, k2, R, hm, h = s.symbols("a q k2 R hm h", positive=True)
beta, H, chi, p, B4, W = s.symbols("beta H chi p B4 W")
g = a**Q(3, 2)*q
L = 1/(2*a*q)
K = k2/a**2

# Eliminate the comoving shift and lapse without discarding material drift.
psidot = ((W+3*H*p)/h+K*B4)/3
dN = 3*psidot+K*(u*chi/hm-B4)
zero(-dN/3+H*p/h+W/(3*h)+K*u*chi/(3*hm))


def incident_response(n, y):
    """Leading expansion coefficient from the comoving density identity."""
    psi = -L*K*y*t**n/3
    w = s.integrate(-2*h*(k2-3)*psi/a**2, t)
    delta = s.integrate(w, t)
    theta = -w/(3*h)
    zero(3*h*theta+delta.diff(t))
    rate = -k2*(k2-3)*y/(9*a**5*q*(n+1))
    zero(theta-rate*t**(n+1))
    return rate


C, P, sigma, Vd, Vw, Ud, Uw = s.symbols("C P sigma Vd Vw Ud Uw")
for j in (5, 8):
    J = s.integrate(C*t**(j-3), t)
    v = (J-C*t**(j-2)/2)/hm
    z = s.integrate(-6*a*q*J, t)
    Phi = s.integrate(-z, t)/g
    I = 6*C/(j*(j-1)*(j-2)*s.sqrt(a))
    zero(Phi-I*t**j)
    psi = -L*beta*z
    direct = -psi.diff(t)-K*v/3
    zero(direct-C*(-3*beta+(j-4)*K/(6*hm))*t**(j-2)/(j-2))
    if j == 5:
        zero(direct.subs({C: C5, hm: 4*R/3})-b*u**2*(-beta+K/(24*R))*t**3/3)
    # P = V_KI/f. Integrate the corner equation and then the wall trace.
    incoming = s.integrate(-P*Phi/4, t)
    scattered = s.integrate(2*g*incoming, t)
    ys = -g*P*I/(2*(j+1)*(j+2))
    zero(scattered-ys*t**(j+2))
    rs = incident_response(j+2, ys)
    zero(rs-k2*(k2-3)*P*I/(18*a**Q(7, 2)*(j+1)*(j+2)*(j+3)))
    # Transport the normalized null derivative to the donor, then back.
    donor_in = Phi.subs(t, t*Vd/Vw).diff(t)
    donor_out = sigma*s.integrate(donor_in, t)
    returned = s.integrate(2*g*donor_out.subs(t, t*Uw/Ud)*Uw/Ud, t)
    doppler = Vd*Uw/(Vw*Ud)
    yr = 2*g*sigma*I*doppler**j*(Uw/Ud)/(j+1)
    zero(returned-yr*t**(j+1))
    rr = incident_response(j+1, yr)
    zero(rr+2*k2*(k2-3)*sigma*I*doppler**j*(Uw/Ud)/
         (9*(j+1)*(j+2)*a**Q(7, 2)))

# Rational monomial enclosures for the Kodama-Ishibashi numerator.
x, y, m, d = s.symbols("x y m d")
wave = ((2160*x**2-432*m*x-4*m**2)*y + 1296*x**3
        +(624*m-144)*x**2+36*(m-12)*m*x+16*m**3+60*m**2)


def bounds(poly):
    lo = hi = 0
    for (i, j), c in s.Poly(poly, x, y).terms():
        low = c*Q(".42")**i*19**j
        high = c*Q(".50")**i*Q("22.1")**j
        lo += min(low, high)
        hi += max(low, high)
    return lo, hi


assert all(bounds(wave.subs(m, z))[1] < 0 for z in (5, 12))
coeffs = s.Poly(wave.subs(m, d+21), d).all_coeffs()
assert len(coeffs) == 4 and all(bounds(c)[0] > 0 for c in coeffs)
assert 19 < Q("4.69")**2 < Q("4.7")**2 < Q("22.1")
assert Q(".42") < Q("9.391")/Q("4.7")**2 < Q("9.402")/Q("4.69")**2 < Q(".5")

# Remaining-time bootstrap for the quiet preparation.
a0, a1, e0, e1 = map(Q, ("4.425", "4.427", ".013", ".0131"))
x0 = 1-a1**2*e1*(2+e1)
x1 = 1+a0**2*(Q(".001")**2-e0*(2+e0))
assert Q(".42") < x0 < x1 < Q(".5") and a1**2*x1 < 10
assert 19 < a0**2 < a1**2 < Q("22.1")
T, Hmax, emax = Q(".000102"), Q(".01"), Q(".014")
amin, amax = Q("4.4"), Q("4.5")
assert amin < a0-amax*Hmax*T < a1+amax*Hmax*T < amax
assert e1+6*Hmax*emax*T < emax
Hdot = amin**-2 + 20*amin**-4 + 6*(1+emax)*emax
assert Hdot < Q(".20") and Q(".001")+Hdot*T < Hmax
assert 2*emax*T**2 < (Q(".006")-Q(".00123"))**2
assert 1+a1**2 < 21
minimum_time = 2*Q(".00025")/21*amin*(1-Hmax)
assert minimum_time > T

# Independent conversion of the quoted degree-20 comoving density coefficient.
theta10 = -11*Q("3.17845755e7")/3
assert -116545000 < theta10 < -116535000
print("Emission orders 5,8. Vacuum 8,11. Dust 7,10. Delay bound", float(minimum_time),
      "central pulse degree-20 coefficient", float(theta10))
