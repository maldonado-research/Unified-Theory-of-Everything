"""Symbolic model identities and rational bounds for MODEL.md and BOUND.md."""
from sympy import Matrix, Rational as Q, expand, sqrt, symbols


def algebra():
    j, f, H, a, r, u, e, P, F, mu, k = symbols("j f H a r u e P F mu k")
    x, y, z, v1, v2 = symbols("x y z v1 v2")
    C, G, b = symbols("C G b")
    R = Matrix([[1, 0, 0], [0, 1, 1], [0, -1, 0]])
    L = Matrix([[C, b], [G, 0], [0, 1]])
    v = Matrix([v1, v2, 0])
    assert L.T*R.inv()*v == Matrix([C*v1, b*v1+v2])
    assert L.T*R.inv()*L == Matrix([[C*C, C*b-G], [C*b+G, b*b+1]])
    X = Matrix([x, y, z])
    drive = f*(L*Matrix([3*H, u])-2*j*v)-f*f*R*X-2*H*X
    pressure, force = -f*L.T*X
    rho = r-X.dot(X)/2
    dr = j**2-3*H*(4*r/3+pressure)-u*force
    bath = j**2+2*f*j*v.dot(X)+f**2*(x*x+y*y)
    assert expand(dr-X.dot(drive)+4*H*rho-bath) == 0
    assert expand(bath-(f*x+j*v1)**2-(f*y+j*v2)**2-j**2*(1-v.dot(v))) == 0
    K = 4*r/3+P
    de = j*j-3*H*(u*u+K)
    dW = de-(bath-4*H*rho)
    assert expand(dW+3*H*(u*u+2*X.dot(X)/3+P)+bath-j**2) == 0
    dmu = -2*a**4*(1+e+H)*j**2
    dH = a**-2-2*mu/a**4-3*(1+e)*(u*u+K)-j*j
    assert expand(2*H*dH-2*(1+e)*de-dmu/a**4+4*H*mu/a**4-2*H/a**2) == 0
    mass = a**4*(H**2-e*(2+e)+1/a**2)
    margin = 2*mass+k*a**4*rho-a**2
    assert expand(margin/a**2-1-2*a**2*H**2+a**2*((4-k)*e+2*e**2+k*(e-rho))) == 0


def constants():
    density, t, h = Q('.016'), Q('.01'), Q('.017')
    I = t*h
    c = Q('2.122')/32
    assert 2*Q('2.122')**2 > 9 and 3*I < 1
    assert Q('.01265')**2 > density*t
    # 0.132 < 3 sqrt(2)/32 < 0.133.
    assert Q('.132')**2 < Q(18, 1024) < Q('.133')**2
    a, lower = Q('4.7'), Q('4.28')
    assert lower**2 < 2*Q('9.2') and a/lower-1 < Q('.10')

    def B(rate):
        return (c*I + Q('.01265')*rate)/(1-3*I)

    def margin(rate):
        return 1-a*a*density*(Q('.133')+2*density+Q('3.868')*B(rate)**2)

    def energy(rate):
        return (a/lower)**6*density*(B(rate)+Q('.10')*c)**2

    rate = Q(1, 32)/Q('.001')
    assert B(rate)**2 < Q('.157')
    assert margin(rate) > Q('.72') and margin(64) > Q('.04')
    assert energy(rate) < Q('.00454')
    assert energy(52) < Q('.0124') < Q('.01272')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    algebra()
    constants()
    print("Driven work, pressure, junction constraint, margin and barrier bounds passed")
