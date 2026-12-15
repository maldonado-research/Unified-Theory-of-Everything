"""Comoving dust metric and density responses to a first wave front."""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


B, d, H, W, h = s.symbols("B d H W h")
C = B+d
t = C**2-B**2
K = W+3*(C**2-H**2-1)
Qo, Qi = W+6*t, W
Yo, Yi, a, b, v = X = s.Matrix(s.symbols("yo yi a b v"))
Io, Ii = I = s.Matrix(s.symbols("Io Ii"))
Co = Io + (s.Rational(3, 2)-h)*(H+B)*Yo
Ci = Ii + s.Rational(3, 2)*(H-C)*Yi
p = (Co+Ci-b)/2
ro, ri = p+a/2, p-a/2
so, si = Co-ro, ri-Ci
Do, Di = W/3-1+t, W/3-1
po, pi = H*ro-Do*Yo-B*so, H*ri-Di*Yi-C*si
Ao = H*ro-((1-h)*Do+Qo/3)*Yo+(d-(2-h)*B)*so
Ai = H*ri-(Di+Qi/3)*Yi+(-d-2*C)*si
flow = s.Matrix([ro+(h-1)*H*Yo, ri-H*Yi, Ao-Ai-2*(po-pi),
                 -H*b+H*h*so-d*(p+3*v), -(Ao+Ai)/2])
bend = (pi-po)/d
psi = s.cancel(po-B*bend-H*(v+p))
Delta = s.cancel(-(Qo*(so-B*Yo)-Qi*(si-C*Yi))/6-t*bend)
Z = (H*(C*Qo*Yo-B*Qi*Yi)/2 - (B+C)*(W+6*C*d)*a/4
     + d*(W+6*C*(B+C))*v/2)


def dot(expr):
    return (H*(d-B)*expr.diff(B) - 3*H*d*expr.diff(d)
            + (C*C-H*H-1-2*t+B*(d-B))*expr.diff(H)
            - 2*H*W*expr.diff(W) + (s.Matrix([expr]).jacobian(X)*flow)[0])


def zero(expr):
    assert s.cancel(expr.subs(h, 12*t/Qo)) == 0, expr


for row in [psi, Delta, Z]:
    assert not row.has(Io, Ii, h)

zero(dot(Delta)+3*H*Delta-Z)
zero(3*d*dot(psi)/2+K*d*(v+p)/2-Z)
# Y2=Zdot is again a state output. Its derivative also varies h.
Y2 = dot(Z)
for source in I:
    zero(dot(Delta).diff(source))
    zero(dot(psi).diff(source)+K/6)
    zero(Y2.diff(source))
    zero((s.Matrix([Y2]).jacobian(X)*flow)[0].diff(source)-d*W*K/6)
assert s.cancel((dot(Delta)+3*H*Delta-Z).subs(h, 0)) != 0
print("PASS comoving dust constraints, propagation and leading metric and density responses")
