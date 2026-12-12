"""Algebra in VACUUM.md. The analytic existence argument is in the note."""
from sympy import Matrix, Rational as Q, simplify, sqrt, symbols


def zero(value):
    if simplify(value) != 0:
        raise ArithmeticError(value)


def check():
    j, k, f, theta, r = symbols("j k f theta r", real=True)
    x = Matrix(symbols("x1:4"))
    L = Matrix(symbols("L1:4"))
    R = Matrix([[1, 0, 0], [0, 1, 1], [0, -1, 0]])
    dx = f*(L - Matrix([2*j, 0, 0])) - f*f*R*x - 2*theta*x/3
    dr = j*j - 4*theta*r/3 + f*x.dot(L)
    rho = r - x.dot(x)/2
    zero(dr - x.dot(dx) + 4*theta*rho/3 - (j + f*x[0])**2 - (f*x[1])**2)

    y, z = symbols("y z", positive=True)
    zero((y-z)*(j*j/y-k*k/z) - (j-k)**2 + (j*sqrt(z/y)-k*sqrt(y/z))**2)

    # Differentiate the proposed leading monomials against the drive.
    m = symbols("m", integer=True, positive=True)
    t, eps, delta = symbols("t eps delta", positive=True)
    J, b = symbols("J b", real=True, nonzero=True)
    kap = eps*abs(J)/(delta*sqrt(2*m+1))
    j0 = J*t**m
    r0 = J**2*t**(2*m+1)/(2*m+1)
    D0 = J*t**(m+1)/(m+1)
    f0 = kap*t**(m+Q(1, 2))
    X0 = -4*kap*J*t**(2*m+Q(3, 2))/(4*m+3)
    F0 = 4*b*kap**2*J*t**(3*m+2)/(4*m+3)
    P0 = 2*kap**2*J**2*t**(4*m+3)/((4*m+3)*(m+1))
    zero(r0.diff(t) - j0**2)
    zero(D0.diff(t) - j0)
    zero(f0**2 - eps**2*r0/delta**2)
    zero(X0.diff(t) + 2*f0*j0)
    zero(F0 + f0*b*X0)
    zero(P0 + f0*D0*X0/2)
    u0 = 2*b*kap**2*J*t**6/21
    phi0 = 2*b*kap**2*J*t**7/147
    zero((u0.diff(t) - F0).subs(m, 1))
    zero((phi0.diff(t) - u0).subs(m, 1))
    print("PASS  Driven storage, square-root comparison and first-light leading terms")


if __name__ == "__main__":
    check()
