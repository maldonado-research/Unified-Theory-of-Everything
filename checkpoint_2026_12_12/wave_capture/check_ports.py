"""Exact checks for ACTION.md. Run with Python 3 and SymPy, no arguments."""

from itertools import permutations
from math import prod

from sympy import LeviCivita, Matrix, MatrixBase, diag, eye, simplify, sqrt, symbols, zeros


def check(label, lhs, rhs):
    delta = lhs - rhs
    terms = list(delta) if isinstance(delta, MatrixBase) else [delta]
    for term in terms:
        residual = simplify(term)
        if residual != 0:
            raise AssertionError(f"{label} failed with residual {residual}")


def reciprocal_bounds():
    # Complete the square with g = e.d, m = |d|^2 > 0.
    g, m, j, u = symbols("g m j u", real=True, nonzero=True)
    check("single-mode power", 2*j*g*u - m*u**2,
          j**2*g**2/m - (m*u - j*g)**2/m)

    # Cauchy-Schwarz gap for p = P_minus e and d in the image of P_minus.
    p = Matrix(symbols("p:3", real=True))
    d = Matrix(symbols("d:3", real=True))
    check("Gram gap", p.dot(p)*d.dot(d) - p.dot(d)**2,
          sum((p[i]*d[k] - p[k]*d[i])**2 for i in range(3) for k in range(i)))

    # Two-dimensional family saturating the bound, with prompt zero at t=1.
    t, b = symbols("t b", real=True)
    e = Matrix([1, 0])
    n = Matrix([1, t])/sqrt(1 + t**2)
    C = eye(2) - 2*n*n.T
    d = b*n
    P = (eye(2) - C)/2
    check("reciprocal reflector", C.T*C, eye(2))
    check("negative projector", P.T*P, P)
    check("even emission", C*d, -d)
    check("bound equality", e.dot(d)**2, (1-e.dot(C*e))*d.dot(d)/2)
    check("zero prompt", e.dot(C*e).subs(t, 1), 0)
    check("half power", e.dot(d).subs(t, 1)**2, b**2/2)

    # T-invariant point, equal nonzero couplings, U exchanges the modes.
    C = U = Matrix([[0, 1], [1, 0]])
    D = Matrix([[0, b], [-b, 0]])
    v = Matrix([1, 0])
    check("direct swap", C*C, eye(2))
    check("reversal", C*D, -D*U)
    check("active emission", D*v, -b*C*e)
    check("partner emission", D*U*v, b*e)
    check("orthogonality", (D*v).dot(D*U*v), 0)
    check("rank two for b nonzero", D.det(), b**2)


def dual_and_stress(wt, wx, q):
    # Orthonormal frame (-++++), epsilon_01234=+1.
    # H = (wt e^0 + wx e^1) wedge e^2 wedge e^3 wedge e^4 / q.
    eta = diag(-1, 1, 1, 1, 1)
    H = {}
    for i, component in enumerate((wt/q, wx/q)):
        for indices in permutations([i, 2, 3, 4]):
            H[indices] = component*LeviCivita(*indices, 1-i)*(-1 if i == 0 else 1)

    Z = zeros(5, 1)
    HH = 0
    stress = zeros(5)
    for (a, i, k, l), value in H.items():
        raised = value*prod(eta[s, s] for s in (i, k, l))
        HH += value*raised*eta[a, a]
        for m in range(5):
            Z[m] += LeviCivita(a, i, k, l, m)*raised*eta[a, a]/24
            stress[a, m] += raised*H.get((m, i, k, l), 0)/6
    stress -= eta*HH/48
    check("oriented Hodge dual", Z, Matrix([wx/q, wt/q, 0, 0, 0]))
    check("four-form stress", stress, Z*Z.T - eta*(Z.dot(eta*Z))/2)
    return Z, stress


def moving_wall():
    j, h, b, c, u, v = symbols("j h b c u v", real=True)
    q = symbols("q", positive=True)
    jm, jp = (j-h)/sqrt(2), (j+h)/sqrt(2)
    # b and c are B' at phi and psi, with velocities u and v.
    Wt, wx = (b*u+c*v)/sqrt(2), q*(b*u-c*v)/sqrt(2)
    Wx, wt = 2*jm-Wt, 2*q*jp-wx
    rm, rp = (Wt-Wx)/2, (wt-wx)/(2*q)
    A, Y = (rm+rp)/sqrt(2), (rp-rm)/sqrt(2)
    F, G = b*(Wx+wt/q)/sqrt(2), c*(Wx-wt/q)/sqrt(2)
    check("outputs", Matrix([A, Y]), Matrix([h+c*v, j-b*u]))
    check("forces", Matrix([F, G]), Matrix([2*b*j-b**2*u, -2*c*h-c**2*v]))

    Z, stress = dual_and_stress(wt, wx, q)
    jt, rt = (Z[0]+Z[1])/2, (Z[0]-Z[1])/2
    check("dual inputs", Matrix([jm+jt, jt-jm])/sqrt(2), Matrix([j, h]))
    check("dual outputs", Matrix([rm+rt, rt-rm])/sqrt(2), Matrix([-Y, -A]))
    flux = Wt*Wx + stress[0, 1]
    pressure = (Wt**2+Wx**2)/2 + stress[1, 1]
    check("power", flux, u*F+v*G)
    check("flux", flux, j**2+h**2-A**2-Y**2)
    check("pressure", pressure, j**2+h**2+A**2+Y**2)
    rest = {h: 0, v: 0, u: 0}
    check("rest flux", flux.subs(rest), 0)
    check("rest pressure", pressure.subs(rest), 2*j**2)

    reverse = {j: -A, h: -Y, b: c, c: b, u: -v, v: -u}
    check("reversed trajectory", Matrix([A, Y, F, G, flux, pressure]).xreplace(reverse),
          Matrix([-j, -h, G, F, -flux, pressure]))


if __name__ == "__main__":
    reciprocal_bounds()
    moving_wall()
    print("PASS  Single-mode bound, rank-two example, moving-wall ports, "
          "Hodge dual, stress tensor, energy balance and time reversal")
