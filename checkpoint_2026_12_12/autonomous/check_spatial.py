"""Symbolic checks for SPATIAL.md on a prescribed metric."""
from sympy import Matrix, diag, eye, factor, simplify, sqrt, symbols, zeros


def balance():
    x, rho, j, f, b, gamma, u, theta = symbols('x rho j f b gamma u theta')
    tag, leak = symbols('tag leak')
    R = rho+tag+x*x/2
    F = b*x-gamma*u
    dx = -2*x*theta/3-b*u+2*f*j-f*f*x-leak*x
    dtag = leak*x*x-4*tag*theta/3
    drho = -4*rho*theta/3+gamma*u*u+(j-f*x)**2
    assert factor(x*dx+dtag+drho+4*R*theta/3+u*F-j*j) == 0


def principal():
    # In a rest frame let n be the first spatial axis. The 5x5 block
    # orders variables as density, normal velocity, scalar time and
    # space derivatives, storage. Transverse rows feed off this block.
    K, A, D, L, w, lam = symbols('K A D L w lam')
    M = Matrix([[0, A, 0, 0, 0],
                [1/(3*K), -D*w/K, 0, 0, 0],
                [0, -D, 0, -1, 0],
                [0, 0, -1, 0, 0],
                [0, L, 0, 0, 0]])
    target = lam*(lam**2-1)*(lam**2+D*w*lam/K-A/(3*K))
    assert factor(M.charpoly(lam).as_expr()-target) == 0
    # Homogeneous background with no spatial scalar gradient.
    q = D/(A-3*K)
    T = eye(5)
    T[2, 0], T[3, 1], T[4, 0] = q, -3*K*q, -L/A
    block = M.subs(w, 0)
    direct = block.subs({L: 0, D: 0})
    assert (T*block-direct*T).applyfunc(simplify) == zeros(5)
    S = diag(1/A, 3*K, 1, 1, 1)
    assert S*direct == direct.T*S

    # A Jordan defect at either sound-light crossing, plus degeneracy
    # at A=0. Parameter values simply set convenient nonzero scales.
    resonance = block.subs({K: 1, A: 3, D: 1, L: 1})
    for speed in (-1, 1):
        assert (resonance-speed*eye(5)).rank() == 4
    degenerate = block.subs({K: 1, A: 0, D: 1, L: 1})
    assert degenerate.rank() > (degenerate**2).rank()

    # One Fourier mode of a static scalar-store equilibrium.
    k2, mass2, gamma, b = symbols('k2 m2 gamma b')
    leak = symbols('leak')
    flow = Matrix([[0, 1, 0], [-k2-mass2, -gamma, b], [0, -b, -leak]])
    E = diag(k2+mass2, 1, 1)
    assert E*flow+flow.T*E == diag(0, -2*gamma, -2*leak)
    assert factor(flow.charpoly(lam).as_expr()
                  -(lam+leak)*(lam**2+gamma*lam+k2+mass2)-b*b*lam) == 0


def front():
    m, J, grad, acc = symbols('m J grad acc')
    power = 2*m+1
    C = J**2/power
    # Leading coefficient of 3 times the spatial Euler equation
    # on a simultaneous front. grad is one spatial derivative of J.
    eq = 4*C*acc+C.diff(J)*grad+power*C*acc
    assert factor(eq/C-(2*m+5)*acc-2*grad/J) == 0

    # Exact rescaled radiation system, in a spatial frame with the
    # first axis parallel to the spatial four-velocity.
    n, r, v = symbols('n r v')
    w = Matrix([v, 0, 0])
    P = sqrt(1+v*v)
    G = eye(3)-w*w.T/P**2
    assert (G*(eye(3)+w*w.T)-eye(3)).applyfunc(simplify) == zeros(3)
    assert (G*w-w/P**2).applyfunc(simplify) == zeros(3, 1)
    A0 = Matrix([[Matrix([[3*P/(4*r)]]), w.T/P], [w/P, 4*r*P*G]])
    assert A0 == A0.T
    assert factor(A0.det() - 16*r**2*(3+2*v**2)) == 0
    # Jacobian at rest for the time and longitudinal equations.
    singular = Matrix([3*(J**2-n*r*P)/(4*r), -n*r*v/P])
    rest = {v: 0, r: J**2/n}
    assert singular.subs(rest) == zeros(2, 1)
    D = -A0[:2, :2].subs(rest).inv()*singular.jacobian([r, v]).subs(rest)
    assert D == diag(n, n/4)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    balance()
    principal()
    front()
    print('Energy, principal symbol, equilibrium and onset identities passed.')
