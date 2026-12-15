"""Exact checks of the retarded inverse for a moving dust interface."""
import sympy as sy


def zero(expr):
    if sy.expand(expr) != 0:
        raise AssertionError(expr)


def reject(expr):
    if sy.expand(expr) == 0:
        raise AssertionError("An altered formula was indistinguishable")


# Reconstruct both characteristic data from r and s on each side of
# the dust. B = beta_o, d = 2 rho, h = h_o, v = j/rho.
B, d, H, h, W, M = sy.symbols("B d H h W M")
yo, yi, a, b, v, Io, Oo = sy.symbols("yo yi a b v Io Oo")
Go, Gi = sy.Rational(3, 2)-h, sy.Rational(3, 2)
Bi = B+d
ro, so = (Io+Oo)/2 + Go*H*yo, (Io-Oo)/2 + Go*B*yo
ri, si = ro-a, so-b
Ii, Oi = ri-si-Gi*(H-Bi)*yi, ri+si-Gi*(H+Bi)*yi
zero(Ii-(Oo-a+b+Go*(H-B)*yo-Gi*(H-Bi)*yi))
zero(Oi-(Io-a-b+Go*(H+B)*yo-Gi*(H+Bi)*yi))
# Feed the result into the original two-input junction.
co, ci = Io+Go*(H+B)*yo, Ii+Gi*(H-Bi)*yi
p = (co+ci-b)/2
zero(p+a/2-ro)
zero(p-a/2-ri)
zero(co-ro-so)
zero(ri-ci-si)
zero(Ii+a-b-Go*(H-B)*yo+Gi*(H-Bi)*yi-Oo)
zero(2*(ro+(h-1)*H*yo-H*yo/2)-Io-Oo)
zero(2*(ri-H*yi-H*yi/2)-Ii-Oi)

# Inverse flow in (6) with input Oo. Here W=(k^2-3)/R^2, M=mu/R^4.
Do, Di = (W+6*M)/3-1-M, W/3-1
Ao = H*ro-((1-h)*Do+(W+6*M)/3)*yo+(d-(2-h)*B)*so
Ai = H*ri-(Di+W/3)*yi+(-d-2*Bi)*si
X = sy.Matrix([yo, yi, a, b, v])
flow = sy.Matrix([
    ro+(h-1)*H*yo,
    ri-H*yi,
    -H*a+(-1-M+h*Do)*yo+yi+(d+h*B)*so+d*si,
    -H*b+H*h*so-d*p-3*d*v,
    -(Ao+Ai)/2,
])
# W_state = X/sqrt(R), dot W_state = (flow-H*X/2)/sqrt(R).
P = (flow-H*X/2).diff(Oo)
zero(2*P[0]-1)
zero(2*P[1]-1)
inner_rows = sy.Matrix([Ii, Oi]).jacobian(X)
direct = inner_rows*P
zero(direct[0]-(5*d/4+h*(B-H)))
zero(direct[1]-3*d/4)
reject(direct[0]-(5*d/4+h*(B+H)))
reject(direct[0]-3*d/4)
reject(Ii-(Oo-a-b+Go*(H-B)*yo-Gi*(H-Bi)*yi))

# A manufactured field on the inner triangle. KPhi is A_i * Phi.
# Its coefficient A_i = (12*t+14*s)/(1-s*t**2-2*s**2*t)
# is regular in a small triangle. Both derivative traces are nontrivial.
s, t, xi, eta = sy.symbols("s t xi eta")
phi = s**5*(1-s*t**2-2*s**2*t)
KPhi = 12*t*s**5+14*s**6
zero(phi.diff(s,t)+KPhi)
diag_U = phi.diff(s).subs(t,s)
diag_V = phi.diff(t).subs(t,s)
source = sy.integrate(diag_U, (s, 0, s)) + sy.integrate(diag_V, (s, 0, t))
integral = sy.integrate(KPhi.subs({s:xi, t:eta}), (eta,t,xi), (xi,t,s))
zero(phi-source-integral)
zero(phi.subs(t,0).diff(s)-diag_U-sy.integrate(KPhi,(t,0,s)))
reject(phi-source+integral)
reject(phi-source-integral+sy.integrate(diag_V, (s, 0, t)))

# The same field in the exterior gap with t now the unscaled V.
top, slope = sy.symbols("top slope")
D = slope*s+s**2
F = phi.subs(t,top)
zero(phi-F-sy.integrate(KPhi.subs({s:xi,t:eta}), (eta,t,top),(xi,0,s)))
outside = F.diff(s)+sy.integrate(KPhi, (t,D,top))
incident = -D.diff(s)*sy.integrate(KPhi.subs({s:xi,t:D}), (xi,0,s))
zero(outside-phi.diff(s).subs(t,D))
zero(incident-D.diff(s)*phi.diff(t).subs(t,D))
zero(outside+incident-phi.subs(t,D).diff(s))
reject(outside-phi.subs(t,D).diff(s))

# Near a C1 join use the right continuation minus the left one.
# l = dt_wall/dtau, z = d2t_wall/dtau2, J = [f_wall''].
l, z, J, J3, c, c1, c2 = sy.symbols("lambda z J J3 c c1 c2")
clock = l*s+z*s**2/2
change = J*clock**2/2+J3*clock**3/6
inner = change+sy.integrate((c+c1*s+c2*xi)*change.subs(s,xi), (xi,0,s))
zero(inner.diff(s,2).subs(s,0)-J*l**2)
zero(inner.diff(s,3).subs(s,0)-(J3*l**3+3*J*l*z+c*J*l**2))
reject(inner.diff(s,2).subs(s,0)-J*l)
reject(inner.diff(s,3).subs(s,0)-(J3*l**3+3*J*l*z))

# Primitive along each outgoing characteristic. m = k^2-3, mu is
# the mass parameter of the corresponding region.
r, m, mu = sy.symbols("r m mu", positive=True)
x = mu/r**2
q = m+6*x
numerator = ((2160*x**2-432*m*x-4*m**2)*r**2 + 1296*x**3
             +(624*m-144)*x**2+36*(m-12)*m*x+16*m**3+60*m**2)
ratio = numerator/(16*r**2*q**2)
primitive = -r/4 - (18*mu**2+r**4*(4*m**2+15*m-96*mu)
                    +r**2*(11*m*mu-6*mu))/(4*r**3*(6*mu+m*r**2))
if sy.cancel(primitive.diff(r)-ratio) != 0:
    raise AssertionError("Incorrect radial primitive")
zero(ratio.subs(mu,0)-(m+sy.Rational(15,4))/r**2+sy.Rational(1,4))
# Bound the negative terms using q^2 >= 24mx and q >= 6x, m.
zero(q**2-24*m*x-(m-6*x)**2)
positive = 2160*x**2*r**2+1296*x**3+624*m*x**2+36*m**2*x+16*m**3+60*m**2
negative = (432*m*x+4*m**2)*r**2+144*x**2+432*m*x
zero(numerator-positive+negative)
Q = sy.Rational
loss = Q(11,8)*(1+Q(1,4)**2)
dmin = 2*Q("0.489")/Q("4.7")**3
if not (loss < Q("1.5") and (5+Q(15,4))/Q("4.7")**2 > Q(1,4)
        and 5*dmin/4-Q(".26")*Q("1.5")*Q(".02")/2 > Q(".007")):
    raise AssertionError("Diagonal positivity margin failed")
print("Inverse dust transfer, wave integrals, retimed jumps and positive diagonal passed")
