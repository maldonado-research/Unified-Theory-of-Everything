"""Exact local checks for the kinetic and pressure tests."""
import sympy as sy


def equal(a, b=0):
    if sy.simplify(a-b) != 0:
        raise ArithmeticError((a, b))


def pressure():
    # Vary at fixed w before imposing the retarded boundary condition.
    q, gamma = sy.symbols('q gamma', positive=True)
    u, w, v, theta, M = sy.symbols('u w v theta M')
    L = -sy.sqrt(q*gamma)*w*u
    P = L.diff(q)
    F = -(L.diff(u, w)*v+L.diff(u, q)*theta*q)/q
    vel = L.diff(w)
    equal(vel**2, q*gamma*u**2)
    equal(F.subs(v, vel), -gamma*u-theta*P.diff(u))
    equal(q*(F.subs(v, vel)*u+theta*P)+vel**2)
    equal(P.diff(u, w)**2, gamma/(4*q))
    plug = {w: -M*sy.sqrt(q), gamma: 1}
    equal(P.subs(plug), M*u/2)
    equal(F.subs(v, vel).subs(plug), -u-theta*M/2)
    equal((-vel/sy.sqrt(q)+theta*w/(2*sy.sqrt(q))).subs(plug), u-theta*M/2)
    # A reversed memory force violates power balance away from rest.
    equal(u*(-u+theta*M/2)+theta*M*u/2+u*u, theta*M*u)
    # Two heat lines with arbitrary skew entry independent of volume.
    s, x, z, dx, dz = sy.symbols("s x z dx dz")
    S = sy.Matrix([[0, s], [-s, 0]])
    k = (sy.eye(2)-S).inv()*sy.Matrix([x, z])
    r = (sy.eye(2)+S).inv()*k
    dk2 = k.dot(k).diff(x)*dx+k.dot(k).diff(z)*dz
    equal(dk2, 2*r.dot(sy.Matrix([dx, dz])))
    equal(k.dot(k)-r.dot(r), (S*r).dot(S*r))


def transverse():
    n, w, A, B, g, b, gp, X, W, u, theta = sy.symbols(
        'n w A B g b gp X W u theta', positive=True)
    Y = sy.sqrt(n)*w
    C = B+Y/2-g
    lam = ((B+Y/2)*Y/2-g*(A+Y))/n
    deriv = lambda f: f.diff(B)*b+f.diff(g)*gp
    for c, part, expected in [
        (B+Y, lam.diff(A), C), (sy.sqrt(n)*(B+Y/2), lam.diff(w), sy.sqrt(n)*C),
        (sy.Integer(0), deriv(lam), b*Y/2-gp*(A+Y))]:
        equal(c-n*c.diff(n)+n*part, expected)
    # Direct tilt. The derivative of the boost contributes a total derivative.
    eps, deps, gn = sy.symbols('eps deps gn')
    G = 1+eps
    Yp = Y/sy.sqrt(G)
    Ydot = sy.sqrt(n)*(W-theta*w/2)
    rate = Ydot/sy.sqrt(G)-Y*deps/(2*G**sy.Rational(3,2))
    tilted = G*((B+Yp)*X+(B+Yp/2)*rate)+(theta*G+deps)*(g-n*gn*eps)*(A+Yp)
    initial = {eps: 0, deps: 0}
    total = tilted.diff(deps).subs(initial)
    dt = sum(total.diff(a)*da for a, da in (
        (A, X), (B, b*u), (n, -theta*n), (w, W), (g, gp*u-theta*n*gn)))
    equal(tilted.diff(eps).subs(initial)-dt-theta*total,
          C*(X+sy.sqrt(n)*W)+(b*Y/2-gp*(A+Y))*u)
    speed = sy.Symbol('speed')
    boost = 1/sy.sqrt(1-speed**2)
    # Restricted outgoing, equal kinetic and gradient parts, at the old sink.
    relative = ((boost**sy.Rational(4, 3)-boost**sy.Rational(-4, 3))/2
                - sy.Rational(8, 3)*(2*(sy.sqrt(boost)-1)-sy.log(boost)/2))
    equal(relative.series(speed, 0, 6).removeO(), -speed**4/6)


def gravity():
    e, H, y, mu, h, P, a = sy.symbols('e H y mu h P a', positive=True)
    de = -3*H*(e+P)-h**2
    dH = y-2*mu*y**2-3*(1+e)*(e+P)-h**2
    dmu = 2*(1+e-H)*h**2/y**2
    equal(2*H*dH-2*(1+e)*de-y**2*dmu+4*H*mu*y**2-2*H*y)
    R = sy.Symbol("R")
    equal((a*dmu).subs({h: R/a**sy.Rational(5, 2), y: 1/a**2}), 2*(1+e-H)*R**2)


if __name__ == '__main__':
    pressure()
    transverse()
    gravity()
    print("PASS  Volume response, power, pressure gradient, tilt, limiting quartic and gravity")
