"""Symbolic local identities for the two-state construction in GRAMIAN.md."""
from sympy import Matrix, Rational, eye, simplify, symbols, zeros

half = Rational(1, 2)


def check(v):
    assert all(simplify(x) == 0 for x in v)


def main():
    J, w, eta, delta = symbols("J w eta delta", positive=True)
    c = Matrix(symbols("c1 c2", real=True))
    x = Matrix(symbols("x1 x2", real=True))
    h = Matrix(symbols("h1 h2", real=True))
    A = Matrix([[0, -w], [w, 0]]) - half*c*c.T
    F = Matrix(2, 2, symbols("a:4", real=True))
    # passivity and the backward derivative of F Fᵀ
    check([2*x.dot(A*x+c*J)-J**2+(J-c.dot(x))**2])
    dF = -F*A
    check(dF*F.T+F*dF.T-(F*c)*(F*c).T)
    check([(F.inv()*dF).trace()-half*c.dot(c)])
    # inverse design, w=0
    k = eta**half*F.inv()*h
    check(F*k-eta**half*h)
    check(half*F*k*k.T-half*eta*h*h.T*F.inv().T)
    # c denotes the right-end column on a constant-template cell.
    # delta is remaining time to the right endpoint, so d/dt = -d/ddelta.
    r = (1-delta*c.dot(c))**half
    B = eye(2)-delta*c*c.T/(1+r)
    check(B*(c/r)-c)
    check(-B.diff(delta)-half*B*(c/r)*(c/r).T)
    check(B*B.T-eye(2)+delta*c*c.T)
    check([B.det()-r])
    # endpoint amplitudes with fixed readout split into aligned sum/difference
    rho = symbols('rho', positive=True)
    gram = Matrix([[1, rho], [rho, 1]])
    for sign in (-1, 1):
        u = Matrix([1, sign])
        check(gram*u-(1+sign*rho)*u)
    print("passivity, Gramian derivative, determinant, inverse design, bin flow and endpoint spectrum verified")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
