"""Exact local construction of compact, conserved, gravitationally silent stress."""
from sympy import Function, Rational, cancel, diff, sqrt, symbols


def conserved_sheet():
    # z denotes the commuting operator d_T^2 applied to all quantities on its right.
    r, k, z = symbols("r k z")
    f, m = 1+r**2, k-3
    w = r**2/(3*f)
    L = Function("Lm")(r)
    S = (3*z+k)*L/(2*m)
    W = (L-S)/(3*r*f)
    J = r**2*W/f
    t = w*S
    d = -diff(S, r)-3*S/r+k*W
    c = -z*J-diff(t, r)-3*t/r
    assert cancel(z*S/f**2+r*d/f-3*c/r-k*t/(f*r**2)) == 0
    assert cancel(z*J+diff(t, r)+3*t/r+c) == 0
    assert cancel(c-w*d+diff(w, r)*S
                  +r*(z+k/3)*(k-6-3*z)*L/(6*m*f**2)) == 0
    # Start with the unshifted source for Omega in EINSTEIN.md.
    rhs = (-2*r**3*f*diff(S, r)-6*r**2*f*diff(f**2*J, r)
           +2*r*k*f**2*J-6*r**2*f*t)
    # Divide by r² to remove sqrt(r) factors, leaving an identity for arbitrary L.
    assert cancel(-rhs/r**2-((z+f-k/3)*L+2*r*f*(diff(L, r)+L/(2*r)))) == 0


def compact_construction():
    from sympy.polys.fields import field
    from sympy import QQ
    algebra, r, k, z = field("r,k,z", QQ)
    f = 1+r**2
    V = (k+Rational(3,4))*f/r**2-f/4
    U = V+r**2+k/3

    # Lists represent differential operators acting on an arbitrary seed.
    # Index j carries the coefficient of the j-th x derivative.
    def add(*ops):
        return [sum(u[j] for u in ops if j < len(u))
                for j in range(max(map(len, ops)))]

    def mul(c, u):
        return [c*q for q in u]

    def dx(u):
        return add([f*q.diff(r) for q in u], [algebra.zero]+u)

    def A(u):
        return add(dx(dx(u)), mul(-U, u))

    def D(u):
        return add(A(u), mul(-8*f, u))

    def B(u):
        return add(mul(-2*r, dx(u)), mul(r**2-1+2*k/3, u))

    def G(u):
        return add(mul(z+k/3, u), mul(-1, B(u)))

    def shifted(u):
        return add(B(u), mul(4*f, u))

    seed = [algebra.one]
    assert B(D(seed)) == A(shifted(seed))
    chi = A(mul(1/f, D(seed)))
    phi_hat = add(mul((z+k/3)/f, D(seed)), mul(-1, shifted(mul(1/f, A(seed)))))
    assert A(phi_hat) == G(chi)
    P_hat = add(chi, mul(-1, phi_hat))
    assert add(A(phi_hat), mul(-1, G(phi_hat))) == G(P_hat)
    # At a point take the seed locally T²(x-x0)²/4 with T=0.
    assert phi_hat[2].diff(z) == 1/f
    assert P_hat[2].diff(z) == -1/f
    assert chi[2].diff(z) == 0
    assert U == (k+Rational(3,4))*f/r**2+Rational(3,4)*f+k/3-1
    r = symbols("r", positive=True)
    f = 1+r**2
    # Independent conjugations by sqrt(f).
    v = Function("v")(r)
    x = lambda u: f*diff(u, r)
    assert cancel(sqrt(f)*x(x(v/sqrt(f)))-x(x(v))+2*r*x(v)+v) == 0
    assert cancel(sqrt(f)*2*r*x(v/sqrt(f))-2*r*x(v)+2*r**2*v) == 0



if __name__ == "__main__":
    conserved_sheet()
    compact_construction()
    print("Conservation, pressure moments, intertwining operator, compact solution and nonzero test jet verified.")
