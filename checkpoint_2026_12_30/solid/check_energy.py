"""Exact local identities for ENERGY.md. The spectral proof is analytic."""
import sympy as sp


def zero(expr):
    error = sp.factor(expr)
    if error != 0:
        raise AssertionError(error)


def five_shears():
    # Arbitrary constant trace-free matrix. The upper bound follows by
    # integrating this sum of squares against any isotropic second moment.
    a, b, c, d, e = sp.symbols("a b c d e")
    T = sp.Matrix([[a, c, d], [c, b, e], [d, e, -a-b]])
    n = sp.Matrix(sp.symbols("x y z"))
    y = T*n
    zero(n.dot(n)*y.dot(y)-n.dot(y)**2-n.cross(y).dot(n.cross(y)))
    zero(sp.trace(T*(sp.eye(3)/3)))
    zero(sp.trace(T*(sp.eye(3)/3)*T)-sp.trace(T.T*T)/3)
    # Endpoints suffice for the affine family checked in check_context.py.
    spectrum = [sp.Rational(42+b*t, 315) for b in [0, 1] for t in [12, -8, 2]]
    assert min(spectrum) == sp.Rational(34, 315)
    assert max(spectrum)*3/4 == sp.Rational(9, 70)


def power():
    # Keep a general symmetric, potentially nondiagonal fourth moment.
    A = sp.Matrix(5, 5, sp.symbols("b:25"))
    W = A+A.T
    q, dq, Lh, Ldh = [sp.Matrix(sp.symbols(name+":5")) for name in ["q", "v", "f", "g"]]
    K, D, t = sp.symbols("K D t")
    # Wave power after testing the weak equation with the velocity.
    wave = Ldh.dot(W*q)
    acc = D*(Lh-K*q)
    u = q+t*dq
    energy = ((dq+t*acc).dot(W*(dq+t*acc))/D+K*u.dot(W*u))/2 - u.dot(W*(Lh+t*Ldh))
    zero(wave+energy.diff(t).subs(t, 0))
    zero(K*q.dot(W*q)-2*q.dot(W*Lh)
         -K*(q-Lh/K).dot(W*(q-Lh/K))+Lh.dot(W*Lh)/K)


def bound():
    r, j, N, u, F, E, c, rho, S = sp.symbols("r j N u F E c rho S", positive=True)
    lapse = sp.Function("N")(r)
    value = lapse*j**2/(r**2*sp.sqrt(1+j**2/r**2))
    logarithmic = (value.diff(r)/value).subs(lapse.diff(r), lapse*u/r)
    zero(logarithmic.subs(j**2, r**2*u/(1-u))+2*(1-u)/r)

    X = 2*rho/3
    denom = 4*S+(1+2*r**2)*X
    D, C, w = N*F/E, N*E*u, rho*c/(N*E)
    K = N**2*denom/(F*D)
    ratio = w*C**2/(K*F)
    zero(ratio-rho*c*F*u**2/denom)
    upper = 3*c*u**2/(2*(1+u))
    zero((upper-ratio).subs(F, (1+2*r**2)/(1+u))-upper*4*S/denom)

    dh, h, d = sp.symbols("dh h d")
    # The residual is a perfect square.
    zero((1+F*r**2*d**2/8)*(F*dh**2+8*h**2/r**2)
         -F*(dh-d*h)**2-(F*r*d*dh+8*h/r)**2/8)
    M = sp.symbols("M", nonnegative=True)
    inv = 1+r**2-M/r**2
    speed = (r**2+M/r**2)/inv
    zero(inv*(1+speed)-1-2*r**2)
    zero(inv*(1-speed)-1+2*M/r**2)
    extra = 1+F*r**2*(2*(1-u)/r)**2/8
    zero((extra-(3-u)/2).subs({F: inv, u: speed})+M*(1-speed)/r**2)
    zero(3*c/4-upper*(3-u)/2-3*c*(1-u)*(1+2*u-u**2)/(4*(1+u)))

    stability = 1-3*M/r**2-M**2/r**6
    zero(stability.diff(r)-6*M/r**3-6*M**2/r**7)
    zero(stability.diff(M)+3/r**2+2*M/r**6)
    inner, outer = sp.Rational(467, 100), sp.Rational(469, 100)
    assert 18 < inner**2
    assert stability.subs({r: inner, M: 7}) > 0
    assert stability.subs({r: outer, M: 9}) < 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    five_shears()
    power()
    bound()
    print("Five shears, particle and wave power, coercivity and edge signs passed.")
