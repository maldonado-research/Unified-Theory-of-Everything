"""Exact tests of the initial curvature and the two local evolutions in OBSERVER.md."""
from itertools import product

import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(matrix):
    assert all(sp.expand(v) == 0 for v in matrix)


def tf(m):
    return m - sp.eye(3)*m.trace()/3


# At t=0 use the orthonormal frame (U, X, Y, X cross Y).
H, dH, K, amp = sp.symbols("H dH K amp")
eta = sp.diag(-1, 1, 1, 1)
swap = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
assert swap.det() == 1 and swap.T*swap == sp.eye(3)
shape = sp.diag(amp, -amp, 0)
zero(swap*shape*swap.T+shape)
indices = range(4)


def curvature(A):
    # Gauss on the isotropic slice, vanishing Codazzi block, and time-normal components.
    R = sp.MutableDenseNDimArray.zeros(4, 4, 4, 4)
    spatial = range(1, 4)
    for i, j, k, l in product(spatial, repeat=4):
        R[i,j,k,l] = (K+H**2)*(eta[i,k]*eta[j,l]-eta[i,l]*eta[j,k])
    for i, j in product(spatial, repeat=2):
        value = -(dH+H**2)*eta[i,j]-A[i-1,j-1]
        R[i,0,j,0] = R[0,i,0,j] = value
        R[0,i,j,0] = R[i,0,0,j] = -value
    ric = sp.Matrix(4,4,lambda i,j: sum(eta[k,k]*R[k,i,k,j] for k in indices))
    scalar = (eta*ric).trace()
    zero(tf(ric[1:,1:])-A)

    def weyl(i,j,k,l):
        sub = (eta[i,k]*ric[j,l]-eta[i,l]*ric[j,k]
               -eta[j,k]*ric[i,l]+eta[j,l]*ric[i,k])
        return R[i,j,k,l]-sub/2+(eta[i,k]*eta[j,l]-eta[i,l]*eta[j,k])*scalar/6

    E = sp.Matrix(3,3,lambda i,j: weyl(i+1,0,j+1,0))
    zero(E+A/2)
    assert all(weyl(i,0,j,k) == 0 for i,j,k in product(spatial,repeat=3))
    return R


plus, minus = curvature(shape), curvature(-shape)
p, sign = [0,2,1,3], [1,1,1,-1]
for i,j,k,l in product(indices, repeat=4):
    assert plus[i,j,k,l] == sign[i]*sign[j]*sign[k]*sign[l]*minus[p[i],p[j],p[k],p[l]]

w,x,y,z = sp.symbols("w x y z")
a = sp.Symbol("a", positive=True)
P = sp.Matrix([w,x,y,z])
X = sp.Matrix([-x,w,-z,y])/a
Y = sp.Matrix([-y,z,w,-x])/a
assert sp.expand(X.dot(Y)) == 0
for field in (X, Y):
    T = field.jacobian(P)
    zero(T+T.T)  # Killing rotation
    zero(a**2*T*T+sp.eye(4))  # acceleration is normal
    assert sp.expand(field.dot(P)) == 0
    assert sp.expand(a**2*field.dot(field)-P.dot(P)) == 0


def derivative(field, h):
    return sp.Matrix([h]).jacobian(P).dot(field)


f = w**2*(1+x**2)
point = {w:0, x:1, y:0, z:0}
assert f.subs(point) == 0
zero(sp.Matrix([f]).jacobian(P).subs(point))
maximum = f.subs(w**2, 1-x**2-y**2-z**2)
assert sp.expand(1-x**4-maximum-(1+x**2)*(y**2+z**2)) == 0
assert sp.hessian(maximum, [x,y,z]).subs({x:0,y:0,z:0}) == sp.diag(0,-2,-2)
dd = (derivative(X, derivative(X,f))-derivative(Y,derivative(Y,f)))/a**2
assert sp.expand(dd.subs(point)) == 4/a**4


def mean(poly):
    # Squared coordinates of a uniform point on S^3 have Dirichlet(1/2,...,1/2) law.
    total = 0
    for exps, coef in sp.Poly(sp.expand(poly), *P).terms():
        if all(v%2 == 0 for v in exps):
            total += coef*sp.prod(sp.rf(sp.S.Half,v//2) for v in exps)/sp.rf(2,sum(exps)//2)
    return sp.expand(total)


assert mean(dd) == 0
assert mean(f**2) == sp.Rational(103,640)
norm = 2*f**2/a**4
b = 1/(9*a**4)
for sign in (-1,1):
    change = -(sign*dd+norm)/18
    Edd, E2 = -sign*dd/2, norm/4
    assert sp.expand(change-Edd/9+2*E2/9) == 0
    assert sp.simplify(b+change.subs(point)-(1-2*sign)*b) == 0
    assert sp.simplify((b+mean(change))/b) == sp.Rational(537,640)

# delta = t^2, with independent next-order remainders for the rate coefficients.
t,s,k,A3,c,r1,r2,r3,r4 = sp.symbols("t s k A3 c r1 r2 r3 r4")
tau = t**2+s*t**3
rate = (-k*t**4/2-(A3-b)*t**6+(k*t**2+r1*t**8)*tau
        +(-k/2+r2*t**4)*tau**2+(A3+c+r3*t**2)*tau**3+r4*tau**4)
assert sp.series(rate,t,0,7).removeO().expand() == ((b+c-k*s**2/2)*t**6).expand()
print("Induced curvature, tidal rotation, S3 moments and opposite local signs passed.")
