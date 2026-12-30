"""Exact inversions and resolution bounds in NOISE.md."""
from sympy import (
    Matrix, Rational as R, binomial, cancel, diff, expand, factorial, integrate,
    simplify, sqrt, symbols,
)


def moments():
    y,v,D = symbols("y v D", positive=True)
    base = (v-y)**2
    op = lambda f,j: j*f+y*diff(f,y)
    A = D*base
    B = R(2,3)*op(A,1)
    C = R(4,3)*op(op(A,2),1)
    assert cancel((A-3*B+3*C/8)/(D*y**2)-1) == 0
    assert cancel((A-3*B/2)/(2*D*y)-(v-y)) == 0
    L0,L1,L2 = symbols("L0 L1 L2")
    full = D*Matrix([L2,R(2,3)*(L2-2*y*L1),R(8,3)*(L2-4*y*L1+y**2*L0)])
    assert cancel(full.jacobian([L0,L1,L2]).det()-R(32,9)*y**3*D**3) == 0
    weights = Matrix([1,-3,R(3,8)])
    gram = Matrix.diag(1,3,R(3,8))
    assert gram.inv()*weights == Matrix([1,-1,1])
    assert weights.dot(gram.inv()*weights) == R(35,8)
    assert sum(abs(w) for w in weights) == R(35,8)


def calibrated():
    A,B,C,F = symbols('A B C F', positive=True)
    S0 = A-3*B+3*C/8
    U = Matrix([(A-C)/2,-(A+B)/2,B/2,-3*sqrt(F)*C/32])
    assert expand(-(3*U[0]+11*U[1]+35*U[2])/4-S0) == 0
    peak = {A:4, B:-2, C:6}
    assert U.subs(peak) == Matrix([-1,-1,-1,-9*sqrt(F)/16])
    assert S0.subs(peak) == R(49,4)
    a,r = symbols('a r', positive=True)
    z = -(6+sqrt(30))/4
    t = z+3
    assert 0 < t < 1
    b = z*r**(1/z-1)
    assert simplify(z*(b+r*diff(b,r))-b) == 0
    assert 2*z+z**2 > 0
    rr = ((A-B)*a+(B-C)*z*a)/2
    th = -(A*a+B*z*a)/2
    assert expand(2*(t*rr-(1-t)*th)/a-S0) == 0
    assert Matrix([rr,th]).subs({A:2/a,B:0,C:0}) == Matrix([1,-1])


def differences():
    K,E,x,v = symbols('K E x v', positive=True)
    for j,mad in enumerate([R(1,4),R(1,3),R(13,32)]):
        n = j+1
        # Sum-of-uniforms CDF by inclusion-exclusion on a unit cube.
        center = R(n,2)
        deviation = 2*sum((-1)**k*binomial(n,k)*(center-k)**(n+1)
                          for k in range(n//2+1))/factorial(n+1)
        assert deviation == mad
        w = [(-1)**i*binomial(n,i)/factorial(j) for i in range(n+1)]
        noise = sum(abs(e) for e in w)
        assert noise == [2,4,4][j]
        stationary = [8*E/K,24*E/K,384*E/(13*K)][j]
        assert cancel(mad*K*stationary-n*noise*E) == 0
        # Support of the finite difference kernel.
        for cut in range(n+1):
            kernel = sum(w[i]*(x-i)**j for i in range(cut+1))
            assert (expand(kernel) == 0) == (cut == n)
        for degree in range(5):
            # Explicit moments on the stencil with upper cutoff n.
            got = sum(w[i]*integrate((v-i)**j*v**degree,(v,i,n)) for i in range(n+1))
            moment = x**degree
            for _ in range(n):
                moment = integrate(moment.subs(x,x+v),(v,0,1))
            assert got == moment.subs(x,0)
    a = sqrt(2*E/K)
    assert simplify(K*a**2 - 2*E) == 0
    assert simplify(K*(a/sqrt(2))**2-E) == 0
    assert simplify(K*2*a/4+2*E/(2*a)-sqrt(2*K*E)) == 0


if __name__ == '__main__':
    moments()
    calibrated()
    differences()
    print('Tails, calibrated error directions, spherical probe and spline rules passed.')
