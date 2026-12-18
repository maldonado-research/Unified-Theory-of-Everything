"""Reconstruct the entire switch commutator and check both Bianchi equations."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable checks")

r, m = s.symbols("r m", positive=True)
o, j, k, v, w, z = s.symbols("O O_x O_xx O_T O_Tx O_Txx")
f, L = 1+r**2, 1/(2*r*m)
N = s.sqrt(f)
D = m/(3*r**2)-1
a = 3*f/(2*r)
V = f*((m+s.Rational(15,4))/r**2-s.Rational(1,4))
W = s.factor((a*a-f*s.diff(a,r)-V)/2)
assert s.simplify(W - f*(r*r-m)/(2*r*r)) == 0


def dx(y):
    return f*y.diff(r)+sum(y.diff(b)*c for b,c in [(o,j),(j,k),(v,w),(w,z)])


def dt(y):
    return y.diff(o)*v+y.diff(j)*w+y.diff(k)*z


def check(y):
    assert s.factor(y) == 0, s.factor(y)


F = L*(D*o+j/r)
C = -F/2+L*(2*k-2*(a+r)*j+2*W*o)/(2*f)
h = 2*L*(w-r*v)/N
A = -3*F/f
B = -(C+2*F)/f
u = s.factor(dx(N*A)/N+3*f*(A-B)/r)
t = N*B/r
R = s.factor(2*dt(A)+3*h/(N*r))
H = s.factor(2*dt(B)+(dx(h)/N+2*N*h/r)/f)
M = -h/(2*r*f)
check(u+L*(m+3)*(j-r*o)/(f*r**2))
check(R+2*L*m*v/(f*r**2))
check(H-2*L*(w/r-v)/f**2)

# Coefficients of q' in the energy and two momentum equations.
check(dx(f*u)/N+3*N/r*f*u-(m+3)*f*t/r)
check(dt(u)-dx(N*R)/N-3*f*(R-H)/r+(m+3)*N*M/r)
check(dt(t)-dx(N*M)/N-4*f*M/r-N*H/r)
assert s.factor(dt(u)-dx(N*R)/N-3*f*(R-H)/r) != 0
print("Complete scalar pressure, shear, momentum and three conservation identities verified")
