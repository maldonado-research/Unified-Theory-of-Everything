"""Symbolic identities and rational bounds for the proposed local response."""
from sympy import Matrix, symbols, simplify, Rational as Q, eye


def zero(value):
    if simplify(value) != 0:
        raise ArithmeticError(value)


def check():
    C, G, b, r, theta, u, f = symbols("C G b r theta u f", real=True)
    x = Matrix(symbols("x1:4"))
    R = Matrix([[1, 0, 0], [0, 1, 1], [0, -1, 0]])
    h, q = Matrix([C, G, 0]), Matrix([b, 0, 1])
    P = h.row_join(q)
    D = Matrix([[C*C, b*C-G], [b*C+G, 1+b*b]])
    for entry in P.T*R.inv()*P-D:
        zero(entry)
    zero(D.det()-C*C-G*G)
    zero(((D+D.T)/2).det()-C*C)
    s = symbols('s')
    zero((eye(3)*s+R).det()-(1+s)*(s*s+s+1))
    p = r/3-f*h.dot(x)
    F = -f*q.dot(x)
    dx = f*h*theta+f*q*u-f*f*R*x-2*theta*x/3
    dr = -(r+p)*theta-F*u
    rho = r-x.dot(x)/2
    zero(dr-x.dot(dx)+4*theta*rho/3-f*f*(x[0]**2+x[1]**2))
    # The stress derivative along a unit material compression.
    a, t, h2 = symbols('a t h2')
    K = r*(Q(4,3)-a)
    B = K*(Q(1,3)-a/2)-r*t+h2-Q(2,3)*a*r
    zero(B/r-(Q(4,9)-5*a/3+a*a/2+h2/r-t))
    # Derivative of normalization. The projection is nonexpanding.
    v, w = symbols("v w")
    zero(3*(v*v+w*w)-((v+w)**2+v*v+w*w/4)-((v-w)**2+3*w*w/4))
    # Conservative rational enclosure for epsilon <= 1/32.
    amax, tmax = Q(1415,1000)/32, Q(245,100)/32
    if not ((32*amax)**2 > 2 and (32*tmax)**2 > 6):
        raise ArithmeticError('radical bounds')
    lower = Q(4,9)-5*amax/3-tmax
    upper = Q(4,9)+5*amax/3+amax**2/2+Q(1,1024)+tmax
    if not (lower > Q(29,100) and upper < Q(60,100)
            and lower/(Q(4,3)+amax) > Q(20,100)
            and upper/(Q(4,3)-amax) < Q(47,100)):
        raise ArithmeticError('cone')
    # Symmetry of acoustic block. The projected variables have zero speed.
    mod, inertia = symbols("B K", positive=True)
    A = Matrix([[0, mod], [1/inertia, 0]])
    S = Matrix.diag(1/mod, inertia)
    if S*A != (S*A).T or A**2 != eye(2)*mod/inertia:
        raise ArithmeticError('principal block')
    # Static quadratic identity after spatial integration by parts.
    J, div, U = symbols('delta_r div U')
    dp = J/3-f*h.dot(x)
    rate = div*dp-J*div/3+U*F+x.dot(f*(h*div+q*U)-f*f*R*x)
    zero(rate+f*f*(x[0]**2+x[1]**2))
    # Static nonlinear relative-energy density, y = rho * gamma^(4/3).
    Y, L = symbols('gamma43 gamma2')
    zero(r+K*(L-1)-rho*Y-(x.dot(x)*Y/2+K*(L-1)-r*(Y-1)))
    print('PASS  Static transfer, stored energy, compression, rational speed bounds and energy estimates')


if __name__ == '__main__':
    check()
