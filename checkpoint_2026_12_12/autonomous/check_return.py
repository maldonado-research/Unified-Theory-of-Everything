"""Exact comparisons for RETURN.md, extending the coherent shell estimates."""
from fractions import Fraction as Q
from math import factorial

from sympy import expand, symbols


MASS, PEAK = Q('9.402'), Q('.01272')
FORCE, DRAG = Q('.008'), Q('7.95')
RADIUS = Q('4.53')
MAX_A = Q('.000505')   # A = e - V
STEP = Q('.02')


def up(x):
    return Q(-((-x*10**12)//1), 10**12)


def split():
    H, x, D, rho, k, u, d, m2 = symbols('H x D rho k u d m2')
    R = D+rho+x*x/2
    dR = k*x*x-4*H*D + 8*u*u-4*H*rho + x*(-k*x-2*H*x)
    assert expand(dR-8*u*u+4*H*R) == 0
    scalar = (m2*d*d+u*u)/2
    change = -m2*d*u+u*(m2*d-(3*H+8)*u)
    assert expand(change+dR+H*(4*R+3*u*u)) == 0
    assert expand(change+6*H*scalar+8*u*u-3*H*m2*d*d) == 0


def turn(start, count, time, radius, derivative):
    """Use the post-shoulder cell proof in coherent/TURN.md."""
    b, P, h, U = Q('4.69'), Q('.00037'), Q(start), Q('.028')
    assert 8-3*h > DRAG and Q('4.7')**2 < 4*MASS
    for _ in range(count):
        assert 0 < h <= Q(start) and FORCE/DRAG <= U <= Q('.028')
        b = -up(-b + STEP*Q('4.7')*h)
        assert b > Q(radius) > RADIUS
        assert 1-4*h*STEP > 0
        P = up((P+STEP*(h*U*U+FORCE*U))/(1-4*h*STEP))
        assert 0 < P < MAX_A and P+PEAK < Q('.016')
        m = b**-2-2*MASS*b**-4-Q('1.016')*(4*P+U*U)
        assert m > Q(derivative)
        h = up(h-STEP*m)
        U = up((U+STEP*FORCE)/(1+STEP*DRAG))
    assert h < 0 and count*STEP+Q('.044') == Q(time)
    assert count*STEP <= Q('5.16')


def exp_lower(x, degree):
    assert x > 0
    return sum(x**i/factorial(i) for i in range(degree+1))


def continuation():
    m2, width = Q('.0025'), Q('.00003')
    assert 2*PEAK*m2 < FORCE**2
    assert (Q('.028')+FORCE*Q('5.16'))/DRAG < Q('.009')
    assert (Q('3.17')+Q('.009')+width/2)**2 < 2*PEAK/m2 < Q('3.2')**2
    # All constants changed in the early expansion comparison.
    assert RADIUS**2 > 2*MASS
    assert Q('.016')*Q('2.016') + MASS/RADIUS**4 < Q('.24')**2
    C = MAX_A + FORCE*Q('.028')/8
    assert C == Q('.000533') < Q('.000618')
    g = Q('.00407')
    for a in (RADIUS, Q(10)):
        assert a**-2-2*MASS*a**-4 > g
    assert g-Q('1.016')*(4*(C+Q('.000008'))+Q('.028')**2) > Q('.001')
    assert g-Q('1.016')*(4*C+Q('.0011')**2) > Q('.00185')
    assert Q('1.016')*4*Q('.000008') < Q('.000033')
    assert RADIUS*exp_lower(Q('.8771'), 3) > 10

    # Every later use of the old lower radius in LATE.md and BOUNDS.md.
    lam = Q('.00029')
    assert 35+144 < 9*RADIUS**2
    assert 4*Q('.01')*lam*RADIUS*exp_lower(Q(10), 20) > 1
    B = Q('.322')/lam
    assert (RADIUS**2-35/exp_lower(Q(5), 6))*exp_lower(1960-B-849, 1) > 24

    # No return to the shoulder before the contraction stopping radius.
    assert Q('3.2')**2*(m2+Q('.0004')**2)/2 < 1
    assert 25 < 849 and 2*lam*(2**25-1) > 10000
    assert Q('4.7')**2 < 4*2*Q('9.391')
    assert 10000-6*1113 > 7
    assert Q(1, 2**7) < Q('.01') < PEAK-width*FORCE


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    split()
    turn('.0149', 228, '4.604', '4.54965', '.00242')
    turn('.0153', 247, '4.984', '4.53760', '.00218')
    turn('.0155', 258, '5.204', '4.53093', '.00204')
    continuation()
    print('Shoulder, first turn, expansion, maximum and no return to the shoulder passed')
