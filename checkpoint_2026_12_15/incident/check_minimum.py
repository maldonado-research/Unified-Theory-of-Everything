"""Conservation, null fluxes and the sharp cost with arbitrary early extension."""
import sympy as sy


def zero(expr):
    if sy.cancel(expr) != 0:
        raise AssertionError(expr)


def reject(expr):
    if sy.cancel(expr) == 0:
        raise AssertionError("An altered identity was not detected")


# The potential splits as S^2 - S' + W. Check the static solution
# u=r^(2a-1/2) F(a,a;2a;-r^2) using the Gauss differential equation.
r, a = sy.symbols("r a", positive=True)
ell = 2*a-2
k2 = ell*(ell+2)
f = 1+r**2
S = f/(2*r)
W = k2*f/r**2
V = f*((k2+sy.Rational(3,4))/r**2-sy.Rational(1,4))
zero(S**2-f*S.diff(r)+W-V)
F, Fz = sy.symbols("F Fz")
z = -r**2
Fzz = (a*a*F-(2*a-(2*a+1)*z)*Fz)/(z*(1-z))
p = 2*a-sy.Rational(1,2)
ur = p*F/r + Fz*z.diff(r)
urr = p*(p-1)*F/r**2+2*p*Fz*z.diff(r)/r+Fzz*z.diff(r)**2+Fz*z.diff(r,2)
zero(f**2*urr+f*f.diff(r)*ur-V*F)

# Local energy conservation and the boundary square.
field, X, T, XX, XT = sy.symbols("field X T XX XT")
s, ds, w, slope = sy.symbols("s ds w slope")
v = s**2-ds+w
D = X+s*field
e = (T*T+D*D+w*field**2)/2
j = -T*D
edot = T*(XX-v*field)+D*(XT+s*T)+w*field*T
jx = -XT*D-T*(XX+s*X+ds*field)
zero(edot+jx)
zero((e+j)/2-((T-X)/2-s*field/2)**2-w*field**2/4)
zero((e-j)/2-((T+X)/2+s*field/2)**2-w*field**2/4)
dz = v-slope**2+ds
boundary_derivative = dz*field**2+2*(slope+s)*field*X
zero(D**2+w*field**2-(X-slope*field)**2-boundary_derivative)
reject(D**2+w*field**2-(X-slope*field)**2-boundary_derivative+ds*field**2+2*s*field*X)

# A separate exactly integrable wave on the lower triangle.
# Here the potential is 2/x^2 and the regular static solution is x^2.
# Take S=1/(2x), W=5/(4x^2), chi0=3, chi1=1.
U, Vn, xi, eta, x = sy.symbols("U V xi eta x")
chi = (Vn-U)/2
phi = (Vn+U)*chi**2/2
kernel_field = (Vn+U)/4
zero(phi.diff(U,Vn)+kernel_field)
H = phi.subs(Vn,3)
G = phi.subs(U,-1)
A = H.subs(U,-1)
integral = sy.integrate(kernel_field.subs({U:xi,Vn:eta}),(xi,U,-1),(eta,Vn,3))
zero(phi-H-G+A+integral)
reject(phi-H-G+A-integral)


def flux(parameter, profile, radius, sign):
    return ((profile.diff(parameter)+sign*profile/(4*radius))**2
            +5*profile**2/(16*radius**2))


out = sy.integrate(sy.cancel(flux(U,H,(3-U)/2,-1)),(U,-3,-1))
left = sy.integrate(sy.cancel(flux(Vn,G,(Vn+1)/2,1)),(Vn,1,3))
initial = sy.integrate(x**4/2,(x,1,3))
zero(initial-out-left)
reject(initial-2*out-left)
b = G.subs(Vn,2*x-1)
excess = sy.integrate(sy.cancel((b.diff(x)-2*b/x)**2/2),(x,1,2))
minimum_tail = A**2*sy.Rational(5,4)/2
zero(initial-out-minimum_tail-excess)
zero(excess-sy.Rational(31,10))
zero(initial-excess-sy.Rational(211,10))
# Endpoint mismatch on a one-sign H and the two Lipschitz regimes.
quiet = -sy.integrate(kernel_field.subs(Vn,3),(U,-3,-1))
optimal = A/2  # lambda(2) = 1 in this test
zero(quiet+sy.Rational(1,2))
zero(optimal-2)
reject(quiet-optimal)
M, L, gap = sy.symbols("M L gap", positive=True)
penalty = sy.integrate((gap-M*x)**2/2,(x,0,L))
zero(penalty-(gap**3-(gap-M*L)**3)/(6*M))
zero(penalty.subs(L,gap/M)-gap**3/(6*M))
zero(penalty.subs(M,0)-gap**2*L/2)
print("Static mode, deformed conservation, null costs, exact excess and smoothness penalty passed")
