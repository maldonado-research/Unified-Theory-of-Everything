"""Scalar donor kernel at coincidence and its next one-sided derivative."""
import sympy as sy

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def zero(expr):
    assert sy.cancel(expr) == 0, expr


def potential(t):
    """KI potential divided by metric f, t = mu/R**4, w=(k^2-3)/R^2."""
    Q = (2160*t*t - 432*w*t - 4*w*w + 1296*t**3
         + 12*(52*w-12*eta)*t**2 - 36*(12*eta-w)*w*t
         + 16*w**3 + 60*eta*w**2)
    return Q/(16*(w+6*t)**2)


# B is exterior logarithmic curvature. Eliminate 1/R^2 and mu/R^4
# with the two background constraints.
B, d, H, w, h = sy.symbols("beta d H w h")
eta = (B+d)**2-H**2-1
t = (B+d)**2-B**2
rho = d/2
G = sy.Rational(3, 2)-h
Gi = sy.Rational(3, 2)
xfrac = sy.symbols("x")
hfrac = 12*xfrac/(w/eta+6*xfrac)
zero((-2*H*xfrac*hfrac.diff(xfrac) + H*hfrac*(2-hfrac)))
zero(potential(0) - (w+sy.Rational(15,4)*eta-sy.Rational(1,4)))
zero(H*(d-B)+H*(-3*d)-H*(-d-B-d))  # beta_i dot
hd = -H*h*(2-h)
k0 = 3*d/4

# Same instantaneous coordinates as DONOR.md. The fifth state is j/rho.
yo, yi, a, b, v, Io, Ii = sy.symbols("yo yi a b v Io Ii")
co = Io+G*(H+B)*yo
ci = Ii+Gi*(H-B-d)*yi
p = (co+ci-b)/2
ro, ri = p+a/2, p-a/2
so, si = co-ro, ri-ci
Oo = ro-so-G*(H-B)*yo
Oi = ri+si-Gi*(H+B+d)*yi


def coeff(alpha, beta, t0, h0, y, r, s):
    D = (w+6*t0)/3-1-t0
    Abar = H*r-((1-h0)*D+(w+6*t0)/3)*y+(alpha-(2-h0)*beta)*s
    Psi = H*r-D*y-beta*s
    return (r+H*(h0-1)*y, Abar-2*Psi, H*(h0-1)*s+alpha*r, Abar)


dyo, ao, bo, Ao = coeff(d, B, t, h, yo, ro, so)
dyi, ai, bi, Ai = coeff(-d, B+d, 0, 0, yi, ri, si)
flow = sy.Matrix([dyo, dyi, ao-ai, bo-bi-6*rho*(v+p), -(Ao+Ai)/2])
X, I = sy.Matrix([yo, yi, a, b, v]), sy.Matrix([Io, Ii])
O = sy.Matrix([Oo, Oi])
A, L, C = flow.jacobian(X), flow.jacobian(I), O.jacobian(X)
assert sy.simplify(O.jacobian(I)) == sy.Matrix([[0, 1], [1, 0]])

# Coincidence of the shell memory kernel K(t,s)=C(t)E(t,s)L(s).
K = C*L
expected = sy.Matrix([[k0, -5*d/4-h*(B-H)], [-5*d/4-h*(B+H), k0]])
for item in K-expected:
    zero(item)

# Derivative at observation with fixed emission time. The interior
# backscatter from entering the dust contributes -V_i/(4f_i).
# Subtraction of the hypothetical same-mass continuation adds V_o/(4f_o).
rates = {H: -d*(B+d)-1-H**2, B: H*(d-B), d: -3*H*d, h: hd}
dC = sum((C.diff(z)*rate for z, rate in rates.items()), sy.zeros(*C.shape))
kernel_slope = ((dC[0, :]+C[0, :]*A)*L[:, 0])[0]
corrected = kernel_slope + (potential(t)-potential(0))/4
target = ((sy.Rational(33, 8)-3*h/2)*B*d-15*H*d/8
          +9*d**2/8)
zero((corrected-target).subs(h, 12*t/(w+6*t)))
# Unscaled characteristic derivative response and the frequency coefficient.
zero(target-H*k0/2+3*H*k0 -
     ((sy.Rational(33,8)-3*h/2)*B*d+9*d**2/8))
# Tensor h_T is continuous with continuous normal derivative. For R^(3/2)h_T
# the normal jump is -3d/2 times its value.
tensor_from_out, tensor_from_in = sy.symbols("out inward")
tensor = sy.solve((tensor_from_out+Io-Ii-tensor_from_in,
                   Io-tensor_from_out-tensor_from_in+Ii+3*d*yo),
                  (tensor_from_out, tensor_from_in), dict=True)[0]
for output, direct in ((tensor_from_out, Ii), (tensor_from_in, Io)):
    zero(tensor[output]-direct-2*k0*yo)

# Tensor jump for V/f = k^2/R^2 + 3f'/(2R) + 3f/(4R^2)
contrast = (3*t - 3*t/4)/4
tensor_slope = k0*(-3*H+H/2+k0)+contrast
zero(tensor_slope-(9*B*d/8 - 15*H*d/8 + 9*d**2/8))
zero((target-tensor_slope).subs(h, 12*t/(w+6*t))-3*w*B*d/(w+6*t))

# Errors in the potential contrast, in the state generator and in
# the output derivative must change the result for generic data.
assert sy.cancel(potential(t)-potential(0)) != 0
assert sy.cancel((C[0,:]*(A+sy.eye(5))*L[:,0])[0] - (C[0,:]*A*L[:,0])[0]) != 0
assert sy.cancel((dC[0,:]*L[:,0])[0]) != 0
print("Scalar prompt transfer, the two kernel coefficients and tensor comparison passed")
