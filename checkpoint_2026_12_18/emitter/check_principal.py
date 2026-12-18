"""Kinetic Hessian and first-order hyperbolicity checks for PRINCIPAL.md."""

import numpy as np
import sympy as sp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def check_line_motion():
    # A nonorthogonal label chart with arbitrary joint direction amplitudes.
    J = sp.Matrix([[2, 1, 0, 1], [0, 1, 0, 0], [1, 2, 2, 0], [0, 0, 1, 2]])
    x = sp.Symbol("epsilon")
    eta = sp.diag(-1, 1, 1, 1, 1)
    k = sp.Matrix([3, -4, 2, 5, 1])
    a = sp.Matrix([1, 2, 0, -1])
    d = J.inv()*a
    W = sp.zeros(4, 1).row_join(J) + x*a*k.T
    s = 1 + x*k[1:, :].dot(d)
    u = sp.Matrix([s]).col_join(-x*k[0]*d)
    r2 = s**2 - (x*k[0])**2*d.dot(d)
    require((W*u).expand().is_zero_matrix, "transported labels")
    require(sp.expand((u.T*eta*u)[0]+r2) == 0, "unit velocity numerator")
    require(sp.expand((W*eta*W.T).det(method="berkowitz")-J.det()**2*r2) == 0,
            "number density")
    grad = sp.Matrix(sp.symbols("p g1:5"))
    beta = sp.Symbol("beta")
    projected = s*grad[0]+x*k[0]*(beta-grad[1:, :].dot(d))
    require(sp.expand((grad+x*k*beta).dot(u)-projected) == 0, "advected mode")
    require((a.T*(J*J.T).inv()*a)[0] == d.dot(d), "inertia metric")

    # Now allow an arbitrary covector and gradient contractions in any dimension.
    p, h, t, y, w, pot = sp.symbols("p h k_time d_squared shifted potential")
    s = 1+x*h
    r = sp.sqrt(s*s-x*x*t*t*y)
    bank = ((s*p+x*t*w)**2/r-r*pot)/2
    kinetic = sp.diff(bank, x, 2).subs(x, 0)
    require(sp.expand(kinetic-t*t*(w*w+(p*p+pot)*y/2)) == 0, "bank Hessian")


def check_force_projection():
    # In 1+1 dimensions vary the Eulerian action directly, before imposing
    # rest at one point. Allow both the reference measure and frequency to vary.
    measure, freq2, dm, df = sp.symbols("measure omega2 dm df")
    J = sp.Symbol("X_x", positive=True)
    Xt, Xtt, Xtx, Xxx = sp.symbols("X_t X_tt X_tx X_xx")
    q, qt, qx, qtt, qtx, qxx = sp.symbols("q q_t q_x q_tt q_tx q_xx")
    fields = (measure, freq2, Xt, J, q, qt, qx)
    dt = (dm*Xt, df*Xt, Xtt, Xtx, qt, qtt, qtx)
    dx = (dm*J, df*J, Xtx, Xxx, qx, qtx, qxx)
    norm = sp.sqrt(J**2-Xt**2)
    p = (J*qt-Xt*qx)/norm
    bank = measure*norm*(p*p-freq2*q*q)/2

    def total(expr, derivatives):
        return sum(expr.diff(a)*b for a, b in zip(fields, derivatives)).subs(Xt, 0)

    explicit_X = dm*bank.diff(measure)+df*bank.diff(freq2)
    EX = explicit_X.subs(Xt, 0)-total(bank.diff(Xt), dt)-total(bank.diff(J), dx)
    Eq = bank.diff(q).subs(Xt, 0)-total(bank.diff(qt), dt)-total(bank.diff(qx), dx)
    E = (qt**2+freq2*q*q)/2
    require(sp.expand(Eq+measure*J*(qtt-Xtt*qx/J+freq2*q)) == 0, "line equation")
    require(sp.expand(EX+Eq*qx/J+measure*E*Xtt/J) == 0, "transverse force sign")


def check_symbol():
    # Include clock-label mixing, anisotropy, spatial readout and nonzero force.
    rng = np.random.default_rng(181242)
    raw = rng.normal(size=(5, 5))
    M = raw.T@raw+np.eye(5)
    J = np.eye(4)+0.18*rng.normal(size=(4, 4))
    R = np.zeros((5, 5))
    R[1:, 1:] = 0.47*np.linalg.inv(J@J.T)
    A = M+R
    require(np.linalg.norm(M@R-R@M) > 0.1, "noncommuting inertia")
    m = np.linalg.eigvalsh(M)[0]
    inv_chol = np.linalg.inv(np.linalg.cholesky(A))
    c2 = np.linalg.eigvalsh(inv_chol@M@inv_chol.T)
    require(m/(m+np.linalg.norm(R, 2))-1e-12 <= c2[0] < c2[-2] < 1-1e-6
            and abs(c2[-1]-1) < 1e-12, "four slow modes and a light mode")
    # Normalize the label chart, then eliminate the clock row independently.
    transform = np.eye(5)
    transform[1:, 1:] = J
    normal = transform.T@M@transform
    j = normal[1:, 0]
    lam = np.linalg.eigvalsh(normal[1:, 1:]-np.outer(j, j)/normal[0, 0])
    require(np.max(np.abs(lam/(lam+0.47)-c2[:-1])) < 1e-12, "Schur speeds")
    n = 6
    freq = np.arange(1, 2*n, 2)
    Zq = rng.normal(size=(n, 5, 5))
    Zq = (Zq+Zq.transpose(0, 2, 1))/(2*freq[:, None, None])
    W = np.vstack((rng.normal(size=4), J))
    Y = np.vstack((np.zeros(4), np.linalg.solve(J@J.T, J)))
    force = rng.normal(size=n)/freq
    # Variables P, H_1 ... H_4, w, v. The decoupled xi block is omitted.
    P, w = slice(0, 5), slice(25, 25+n)
    size = 25+2*n
    base = np.eye(size)
    base[P, P] = A
    base[w, w] = np.diag(freq**2)
    shift = np.eye(size)
    matrices = np.zeros((4, size, size))
    for i, B in enumerate(matrices):
        H = slice(5+5*i, 10+5*i)
        C = (Zq@W[:, i]).T+np.outer(Y[:, i], force)
        base[H, H] = M
        shift[H, w] = np.linalg.solve(M, C)
        B[P, H] = np.linalg.solve(A, M)
        B[P, w] = np.linalg.solve(A, C)
        B[H, P] = np.eye(5)
    energy = shift.T@base@shift
    require(np.linalg.eigvalsh(energy)[0] > 0, "positive pulled-back energy")
    chol = np.linalg.cholesky(energy)
    expected = np.r_[-np.sqrt(c2[::-1]), np.zeros(size-10), np.sqrt(c2)]
    directions = np.vstack((np.eye(4), rng.normal(size=(16, 4))))
    for direction in directions:
        B = np.tensordot(direction/np.linalg.norm(direction), matrices, axes=1)
        flux = energy@B
        require(np.linalg.norm(flux-flux.T) < 1e-11, "symmetric flux")
        require(np.linalg.norm(base@B-B.T@base) > 1e-6, "detect missing shift")
        symmetric = chol.T@B@np.linalg.inv(chol.T)
        speeds = np.linalg.eigvalsh(symmetric)
        require(np.max(np.abs(speeds-expected)) < 1e-11, "full principal spectrum")
    return np.sqrt(c2)


def check_bank_weights():
    for cutoff in (3, 31, 255, 2047):
        odd = np.arange(1, cutoff+1, 2, dtype=float)
        c = 1/odd
        tail = np.pi**2/8 - c@c
        require(0 < tail < 1/(2*cutoff), "readout square tail")
        # The leading bank generator is skew in (omega*w,v). The shift
        # differentiates w, so the dual coefficient on v is c, even at high n.
        omega = odd*np.pi/(1.37*0.19)
        require(np.allclose((c/omega)*omega, c, atol=0, rtol=1e-14), "shift rate")
        require(np.linalg.norm(c*omega) > np.sqrt(cutoff), "unbounded bad weight")


if __name__ == "__main__":
    check_line_motion()
    check_force_projection()
    speeds = check_symbol()
    check_bank_weights()
    print("PASS  kinetic Hessian, mixed flux, 20 directions and readout tails")
    print("Test matrix speeds", " ".join(f"{c:.6f}" for c in speeds))
