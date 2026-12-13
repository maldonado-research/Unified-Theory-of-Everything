"""Symbolic tests for the reversible current, internal oscillators and response."""
from sympy import (Matrix, Rational as Q, cancel, diff, expand, eye, factor,
                   pi, simplify, symbols, zeros)

if not __debug__:
    raise RuntimeError("Enable assertions")


def current_stress():
    # Diagonal rest metric (-N^2,a^2,a^2,a^2), J^0 fixed.
    N, a, J, F = symbols('N a J F', positive=True)
    n = J/a**3
    R = n**Q(4,3)*F
    L = -N*a**3*R
    assert simplify(-diff(L, N)/a**3 - R) == 0
    assert simplify(diff(L, a)/(3*N*a**2) - R/3) == 0
    # The oscillator symplectic term has no lapse or radius dependence.
    p, dq = symbols('p dq')
    assert diff(J*p*dq, N) == diff(J*p*dq, a) == 0

    n, d, r, A, I, Iphi, Id, u = symbols(
        'n d r A I Iphi Id u', positive=True)
    w, l, q, G, g = symbols('w ell q G g', positive=True)
    Y = l*G-w*q
    E = (p*p+Y*Y)/2
    M = n**Q(2,3)
    X = A-I
    R = M*M*(X*X/2+d+r+E)
    assert simplify(n*diff(R, n)-R-R/3) == 0
    assert simplify(diff(R,p)/n-n**Q(1,3)*p) == 0
    assert simplify(diff(R,q)/n+n**Q(1,3)*w*Y) == 0
    Fx = M*Iphi*M*X
    Fb = -n**Q(4,3)*g*l*Y
    assert simplify(diff(R,I)*Iphi+diff(R,G)*g+Fx+Fb) == 0
    assert simplify(diff(E,q)*p+diff(E,p)*w*Y) == 0
    assert simplify(diff(E,G)*g*u-g*l*Y*u) == 0

    # Leakage and the driven port are extra source equations.
    theta, j, f, leak = symbols('theta j f leak')
    C = 2*f*j-f*f*M*X-leak*M*X
    d_dot = leak*X*X
    A_dot = C/M+Id*d_dot
    R_dot = (-n*theta*diff(R,n)+A_dot*diff(R,A)+d_dot*diff(R,d)
             +(j-f*M*X)**2/M**2*diff(R,r)
             +(Iphi*u+Id*d_dot)*diff(R,I)+g*u*diff(R,G))
    assert expand(R_dot+Q(4,3)*theta*R-j*j+(Fx+Fb)*u) == 0


def reduction():
    c, s, L, w = symbols('c s Lambda w', positive=True)
    g, u, Z = symbols('g u Z')
    # Cosine transform via positive-time Laplace transform.
    integrand = 2*L**2/pi*s/((L**2+w**2)*(s**2+w**2))
    partial = 2*L**2*s/pi/(s**2-L**2)
    assert cancel(integrand-partial*(1/(w*w+L*L)-1/(w*w+s*s))) == 0
    assert cancel(partial*(pi/(2*L)-pi/(2*s))-L/(L+s)) == 0
    Zdot = L*(g*u-Z/c)
    assert expand(g*Z*u-Z*Zdot/L-Z**2/c) == 0
    # The proper-time impedance restores the inverse-volume factor.
    transfer = (g/c**4)*L*g/(s+L/c)
    assert cancel(transfer-g*g/c**3/(1+s*c/L)) == 0
    assert cancel(transfer.subs(s, 0)-g*g/c**3) == 0
    assert Q(47,46)**3>Q('1.066')


def characteristics():
    v, K = symbols('v K', positive=True)
    # Longitudinal acoustic pair plus transported labels and internal pair.
    A = zeros(6)
    A[0,1] = K
    A[1,0] = 1/(3*K)
    S = eye(6)
    S[0,0], S[1,1] = 1/K, 3*K
    assert S*A == (S*A).T
    assert factor((v*eye(6)-A).det()-v**4*(v**2-Q(1,3))) == 0
    W, b, k, L, g, s = symbols('W b k Lambda g s', real=True)
    M = Matrix([[0,1,0,0], [-W,0,b,-g], [0,-b,-k,0], [0,L*g,0,-L]])
    metric = eye(4)
    metric[0,0], metric[3,3] = W, 1/L
    dissipation = zeros(4)
    dissipation[2,2], dissipation[3,3] = -2*k,-2
    assert M.T*metric+metric*M == dissipation
    P = (s+k)*(s+L)*(s*s+W)+b*b*s*(s+L)+L*g*g*s*(s+k)
    assert expand((s*eye(4)-M).det()-P) == 0
    assert P.subs(s,0) == k*L*W


if __name__=='__main__':
    current_stress()
    reduction()
    characteristics()
    print("Radiation stress, variational force, passive kernel, volume scaling and characteristics passed")
