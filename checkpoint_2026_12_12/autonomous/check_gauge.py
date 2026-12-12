"""Checks for the homogeneous comparison in GAUGE.md."""
from fractions import Fraction as Q
from itertools import product

from sympy import LeviCivita, Matrix, diag, diff, expand, eye, simplify, sqrt, symbols, zeros


def coframe():
    # [e_i,e_j]=2 eps_ijk e_k, unit S^3. The connection is half the bracket.
    E, B = symbols("E B", real=True)
    g = diag(-1, 1, 1, 1)
    total = zeros(4)
    I = range(3)
    eps = LeviCivita
    for n in I:
        # de^n = -eps_nij e^i wedge e^j. Hence curl(e^n)=-2e^n.
        curl = Matrix([-sum(eps(k,i,j)*eps(n,i,j) for i,j in product(I,repeat=2))
                       for k in I])
        assert curl == -2*eye(3)[:, n]
        assert sum(eps(i,n,i) for i in I) == 0
        for k in I:
            if k != n:
                # <R(e_n,e_k)e_k,e_n> for this bi-invariant coframe.
                assert -sum(eps(n,k,j)*(eps(k,j,n)+2*eps(j,k,n)) for j in I) == 1

        F = zeros(4)
        for i in I:
            F[i+1, 0] = E if n == i else 0
            F[0, i+1] = -F[i+1, 0]
            for j in I:
                F[i+1, j+1] = eps(n,i,j)*B
        FF = (F.T*g*F*g).trace()
        Fdual = sum(eps(i,j,k,l)*F[i,j]*F[k,l] for i,j,k,l in product(range(4),repeat=4))/2
        assert FF == 2*(B**2-E**2) and Fdual == -4*E*B
        total += F*g*F.T-g*FF/4
    assert (total - (E**2+B**2)*diag(3,1,1,1)/2).applyfunc(expand) == zeros(4)


def euler_lagrange():
    # Conformal time, homogeneous action per unit comoving volume.
    A, Ap, App, v, vp, a, ap, V, slope, C, c = symbols("A Ap App v vp a ap V slope C c")
    E, B = -Ap, -2*A
    L = a**2*v**2/2-a**4*V+3*((E**2-B**2)/2-C*E*B)

    def dtau(f):
        return (Ap*diff(f,A)+App*diff(f,Ap)+vp*diff(f,v)+ap*diff(f,a)
                +v*(slope*diff(f,V)+c*diff(f,C)))

    assert expand((dtau(diff(L,Ap))-diff(L,A))/3-(App+4*A-2*c*v*A)) == 0
    assert expand(dtau(diff(L,v))-diff(L,V)*slope-diff(L,C)*c
                  -dtau(a**2*v)-a**4*slope-3*c*E*B) == 0
    assert dtau(B) == 2*E
    assert expand(-App+2*B-c*v*B+(App+4*A-2*c*v*A)) == 0

    # Convert to properly normalized densities in wall time.
    H, u, W, gamma = symbols("H u W gamma")
    E, B = symbols("E B")
    x, y = -sqrt(3)*E/a**2, sqrt(3)*B/a**2
    b = c*y
    Ep, Bp = -2*B+c*B*a*u-a**3*W/sqrt(3), 2*E
    dx = -sqrt(3)*Ep/a**3-2*H*x
    dy = sqrt(3)*Bp/a**3-2*H*y
    du = -3*H*u-slope-3*c*E*B/a**4-gamma*u
    assert simplify(dx+2*H*x-2*y/a+b*u-W) == 0
    assert simplify(dy+2*H*y+2*x/a) == 0
    assert simplify(du+(3*H+gamma)*u+slope-b*x) == 0
    assert simplify(x*dx+y*dy+u*(du+slope)+H*(2*x*x+2*y*y+3*u*u)
                    +gamma*u*u-x*W) == 0
    j, f, lam = symbols("j f lam")
    assert expand(x*(2*f*j-f*f*x-lam*x)+(j-f*x)**2+lam*x*x-j*j) == 0

    # Angular speed of the impulse response in coordinates (X,-Y).
    X, Y, k = symbols("X Y k")
    Xdot, Ydot = k*Y-lam*X, -k*X
    assert expand(-X*Ydot+Y*Xdot-k*(X*X+Y*Y)+lam*X*Y) == 0


def bounds():
    # Input enclosures are taken from ANGLES.md, CONTROL.md and WRITE.md.
    T, l, h = Q(".00882"), Q("4.699"), Q("4.7")
    leak, slope, ratio, effective = Q(".01"), Q(".0038"), Q(".00382"), Q(".012")
    assert (2/l+leak/2)*T < slope
    assert slope/(1-slope*slope/2) < ratio
    assert leak+2*ratio/l < effective
    assert ratio**2*2*Q(".01303") < Q(".00062")**2

    energy, offset = Q("6.344"), Q(".002209")
    q = Q(".9999")*(1-effective*T)
    # q sqrt(1-loss/E) > sqrt(target) + offset/sqrt(2E).
    assert Q("3.56")**2 < 2*energy
    err = offset/Q("3.56")
    for loss, target in [(Q(".02952"),Q(".99369")), (Q(".01797"),Q(".99551"))]:
        margin = q*q*(1-loss/energy)-target-err*err
        assert margin > 0 and margin**2 > 4*target*err**2
    assert Q(".00085")*h*Q("1.016")/(Q("4.233")*Q("1.26")) < Q(".00077")
    fraction = Q(".983")*(Q("22.09")-Q("4.261")*Q("1.66")**2-Q("5.175"))/(Q("1.016")*Q("12.89"))
    assert fraction*energy > Q("2.46")
    assert q*q*2*(Q("2.46")-Q(".02952")) > (Q("2.20")+offset)**2
    assert 2*(Q(".0079")-Q(".00077"))*Q("2.20")/h**3 > Q(".00030")
    assert 5000/Q(".00062") > 8_000_000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    coframe()
    euler_lagrange()
    bounds()
    print("Closed gauge triplet, stress, exchange signs, electric fraction and magnetic bounds verified")
