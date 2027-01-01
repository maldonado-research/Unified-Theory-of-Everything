"""Independent checks of the axial Einstein equations and Vlasov front."""
from functools import lru_cache
import sympy as sp


def zero(expr):
    residual = sp.trigsimp(sp.cancel(sp.expand(expr)))
    assert residual == 0, residual


def geometry():
    # Coordinates t,z,theta,phi. Work with the 4D connections directly.
    t, z, theta, phi = x = sp.symbols('t z theta phi')
    r, n = (sp.Function(s)(z) for s in ('r', 'N'))
    a, c = (sp.Function(s)(t, z) for s in ('h_t', 'h_z'))
    sn, cs = sp.sin(theta), sp.cos(theta)
    X, Y = sn**2*cs, -sn**3/2
    background = sp.diag(-n**2, n**2, r**2, r**2*sn**2)
    h = sp.zeros(4)
    h[0, 3] = h[3, 0] = a*X
    h[1, 3] = h[3, 1] = c*X
    inv = background.inv()
    dinv = -inv*h*inv

    def lower(m, i, j, k):
        return (m[i, j].diff(x[k])+m[i, k].diff(x[j])-m[j, k].diff(x[i]))/2

    @lru_cache(None)
    def gamma(i, j, k):
        return inv[i, i]*lower(background, i, j, k)

    @lru_cache(None)
    def delta(i, j, k):
        return inv[i, i]*lower(h, i, j, k)+sum(
            dinv[i, s]*lower(background, s, j, k) for s in range(4))

    def curvature(i, j, k, l, perturb):
        def first(u, v):
            d = delta if perturb else gamma
            return d(i, v, j).diff(x[u])+sum(
                gamma(i, u, s)*d(s, v, j)
                + (delta(i, u, s)*gamma(s, v, j) if perturb else 0)
                for s in range(4))
        return first(k, l)-first(l, k)

    def ricci(j, k, perturb=True):
        return sum(curvature(i, j, i, k, perturb) for i in range(4))

    Z = r**4*((c/r**2).diff(t)-(a/r**2).diff(z))/n**2
    angular = ricci(3, 3, False)/background[3, 3]
    zero(ricci(0, 3)-angular*a*X-X*(Z.diff(z)+4*a)/(2*r**2))
    zero(ricci(1, 3)-angular*c*X-X*(Z.diff(t)+4*c)/(2*r**2))
    zero(ricci(2, 3)-Y*(c.diff(z)-a.diff(t))/n**2)
    # Include the index lowering perturbation in R_{t theta t phi}.
    tide = sum(background[0, i]*curvature(i, 2, 0, 3, True)
               + h[0, i]*curvature(i, 2, 0, 3, False) for i in range(4))
    zero(tide-(a.diff(t)-n.diff(z)/n*c)*Y)

    # The two curls, angular Einstein equation and conservation identity.
    lt = (Z.diff(z)+4*a)/(2*r**2)
    lz = (Z.diff(t)+4*c)/(2*r**2)
    U = (c.diff(z)-a.diff(t))/n**2
    zero((r**2*lt).diff(t)-(r**2*lz).diff(z)+2*n**2*U)
    V = 4*n**2/r**2+2*(r.diff(z)/r)**2-r.diff(z, 2)/r
    psi = Z/r
    zero(psi.diff(t, 2)-psi.diff(z, 2)+V*psi-2*r*(lz.diff(t)-lt.diff(z)))
    left, right = (a+c)/r, (a-c)/r
    zero(right.diff(t)+right.diff(z)+n**2*(U+Z/r**2)/r-r.diff(z)*left/r)
    zero(left.diff(t)-left.diff(z)+n**2*(U-Z/r**2)/r+r.diff(z)*right/r)


def kinetic():
    # Independent geodesic Poisson brackets at fixed covariant P.
    z, theta, p, u, w = sp.symbols('z theta P_z P_theta P_phi')
    r, n, a, c = (sp.Function(s)(z) for s in ('r', 'N', 'A_t', 'A_z'))
    J = u**2+w**2/sp.sin(theta)**2
    E = n*sp.sqrt(1+p**2/n**2+J/r**2)
    v, B = E.diff(p), w*sp.cos(theta)

    def bracket(f, g):
        return sum(f.diff(x)*g.diff(y)-f.diff(y)*g.diff(x)
                   for x, y in ((z, p), (theta, u)))

    # Verify the shift for both independent coefficient functions f_E, f_J.
    c_t = sp.Symbol('A_z_t')
    for f in (E, J):
        zero(bracket(f, E))
        raw = (bracket(f, (a+v*c)*B)+bracket(f.diff(p)*c*B, E)
               +f.diff(p)*c_t*B)
        target = (f.diff(p)*B*(c_t-a.diff(z))
                  +bracket(f, B)*(a+v*c)+f.diff(p)*c*bracket(B, E))
        zero(raw-target)

    # Initial term plus integrated radial derivative for each speed.
    v, d = sp.symbols('v d')
    tau = sp.Symbol('tau')
    for power in range(2, 7):
        weight = 1-v
        source = weight*power*v*(d-weight*tau)**(power-1)
        integral = sp.integrate(source, (tau, 0, d/weight))
        zero(weight*d**power+integral-d**power)
    for j in range(1, 6):
        b = v**(2*j-1)*(1+v)
        zero((1-v)*b+(1+v)*b.subs(v, -v))
        zero((b+b.subs(v, -v))/2-v**(2*j))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    geometry()
    kinetic()
    print('Axial curvature, master equation, transport shift and launch weights passed.')
