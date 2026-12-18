"""Algebraic checks of the label law, tensor response and edge test in ELASTIC.md."""
import sympy as sy
import numpy as np


def zero(x):
    assert sy.factor(x) == 0, x


def tensor():
    rho, pr, pt, G, c, b = sy.symbols('rho pr pt G c b', positive=True)
    h = sy.symbols('h')
    y, z = sy.symbols('y z')
    # In a principal frame, differentiate the energy with respect to
    # independent inverse angular metric eigenvalues BEFORE imposing TT.
    t = sy.symbols('t0:3', positive=True)
    n = sy.sqrt(sy.prod(t))
    W = (rho + (rho+pr)*(b-1)/2 + G*(sum(t)-3)/2
         + (rho+pt-G)*(n**(1+c)-1)/(1+c))
    diag = [-W, 2*b*W.diff(b)-W] + [2*x*W.diff(x)-W for x in t]
    a = (y, z, -y-z)
    path = {b: 1, **{x: 1/(1+2*h*j) for x, j in zip(t, a)}}
    for e, base, q in zip(diag, (-rho, pr, pt, pt, pt), (0, 0)+a):
        f = e.subs(path)
        zero(f.subs(h, 0)-base)
        zero(f.diff(h).subs(h, 0)+2*G*q)
    # A volume preserving metric path exp(2hT) isolates the shear energy.
    e = W.subs({b: 1, **{x: sy.exp(-2*h*j) for x, j in zip(t, a)}})
    zero(e.diff(h, 2).subs(h, 0)/2-G*sum(j*j for j in a))
    r, m, N, k, chi, L = sy.symbols('r m N k chi L', positive=True)
    F = 1+r*r-m/r**2
    dF = F.diff(r)+F.diff(m)*2*k*r**3*rho/3
    nu = (r+m/r**3)/F
    # x has dr/dx=N sqrt(F). k denotes kappa_5 squared.
    R = r**sy.Rational(3, 2)
    Rxx = N*N*(F*R.diff(r, 2)+(F*nu+dF/2)*R.diff(r))
    V = N*N*(L/r**2+2*k*chi*rho)+Rxx/R
    vacuum_terms = L/r**2+sy.Rational(15, 4)+3/(4*r*r)+9*m/(4*r**4)
    zero(V/N**2-vacuum_terms-k*rho*(2*chi-sy.Rational(1, 2)))
    zero(V.subs(chi, sy.Rational(1, 4)).diff(rho))
    Vp = V+3*N**2/(2*r)*k*r*pr/3
    zero(Vp.subs(chi, (rho-pr)/(4*rho))/N**2-vacuum_terms)
    print('mixed tensor response, volume-preserving strain and local density coefficient verified')


def material():
    # At fixed g, differentiate the action on an arbitrary rank-one
    # perturbation via the two angular Gram determinant derivatives.
    a, chi, c, u, v, w, s, t, kr, kt = sy.symbols('a chi c u v w s t kr kt')
    # Tangential wave covector rotated onto axis 1. u is radial amplitude.
    e = sy.Matrix([v, w, s])
    vec = sy.Matrix([t, 0, 0])
    k2 = -kt**2+kr**2+t**2
    Q1 = e*vec.T+vec*e.T
    Q2 = 2*k2*e*e.T
    n1 = Q1.trace()/2
    n2 = (Q2-Q1**2).trace()/2+n1**2
    Hess = k2*u**2+chi*Q2.trace()/2+(a-chi)*(n2+c*n1*n1)
    expected = (k2*u**2+(a*(-kt**2+kr**2)+chi*t**2)*e.dot(e)
                +c*(a-chi)*e.dot(vec)**2)
    zero(Hess-expected)
    print('radial, transverse and longitudinal principal forms verified')


def edge():
    # Direct second variation for a general spatial inverse displacement.
    D = sy.Matrix(4, 4, sy.symbols('m0:16'))
    d = D[0, 0]
    p, v, S = D[0, 1:].T, D[1:, 0], D[1:, 1:]
    h = S.trace()
    a, chi, c = sy.symbols('a chi c')
    J1 = D.trace()
    J2 = J1**2-(D**2).trace()
    # Inverse Gram B=(I+uD)^(-1)(I+uD)^(-T).
    B1 = -D-D.T
    B2 = 2*(D**2+(D.T)**2+D*D.T)
    Q1 = B1[1:, 1:]
    Q2 = B2[1:, 1:]
    n1 = Q1.trace()/2
    n2 = (Q2-Q1**2).trace()/2+n1**2
    W1 = B1[0, 0]/2+chi*Q1.trace()/2+(a-chi)*n1
    W2 = B2[0, 0]/2+chi*Q2.trace()/2+(a-chi)*(n2+c*n1*n1)
    Hess = J2+2*J1*W1+W2
    expected = (d*d+p.dot(p)+a*v.dot(v)+chi*(S.T*S).trace()
                +c*(a-chi)*h*h-2*a*(d*h-p.dot(v))
                +(a-1+chi)*((S*S).trace()-h*h))
    zero(Hess-expected)
    j = sy.Symbol('j')
    more = (j-1)*(B2[0, 0]/2 + J1*B1[0, 0])
    zero(Hess+more-expected-(j-1)*(d*d+p.dot(p)-2*(d*h-p.dot(v))))
    # The growing trial has d=h=1 and v=-p of norm 1 after scaling
    # and angular integration. S has squared norm 1-2/L.
    L = sy.symbols('L', positive=True)
    B = 2-3*a+chi+c*(a-chi)
    trial = 2+a+chi*(1-2/L)+c*(a-chi)-4*a-(a-1+chi)*2/L
    zero(trial-B+2*(a-1+2*chi)/L)
    zero(-B-(2*(a-1)+(1-c)*(a-chi)))
    print('inverse displacement Hessian and high-degree sign verified')


def weighted_test():
    # Integrate only the derivative terms of the edge test on an explicit
    # self-gravitating background. Lower order terms vanish after scaling.
    from scipy.integrate import solve_ivp
    from numpy.polynomial.legendre import leggauss
    inner, outer, q = 4.67, 4.69, 9.39599058433817/100
    def geometry(r):
        y = (r-inner)/(outer-inner)
        m = q*y**3*(10-15*y+6*y*y)
        F = 1+r*r-m/(r*r)
        a = 1+(r*r+m/(r*r))/(3*F)
        return F, a
    def rhs(r, z):
        F, a = geometry(r)
        return [1/np.sqrt(F), 3*(a-1)/r]
    Fb, ab = geometry(outer)
    sol = solve_ivp(rhs, (outer, inner), [0., np.log(Fb)/2],
                    method='DOP853', rtol=2.e-13, atol=1.e-16,
                    max_step=(outer-inner)/24, dense_output=True)
    assert sol.success
    def test(order, ell, chi):
        x, w = leggauss(order)
        r = inner+(outer-inner)*(1+x)/2
        F, a = geometry(r)
        L = ell*(ell+2)
        lam, logN = sol.sol(r)
        N = np.exp(logN)
        # Constants in rho*r^3 and dr cancel.
        weight = w*(1-x*x)**2*np.exp(2*np.sqrt(L)*lam/outer)/np.sqrt(F)
        b = chi+(a-chi)/3
        D = ((1+a)/outer**2 + (1+b-2*(a-1+2*chi)/L)/r**2
             -4*a/(outer*r))
        return np.dot(weight, N*D)/np.dot(weight, (1+a)/N)
    for chi in [0., .25]:
        exact = Fb/outer**2*(2-3*ab+chi+(ab-chi)/3)/(1+ab)
        values = [test(96, ell, chi) for ell in (500, 5000, 50000)]
        print('chi', chi, 'scaled derivative quotients', values, 'limit', exact)
        assert all(v < 0 for v in values)
        assert abs(values[-1]-test(128, 50000, chi)) < 1.e-11
        assert abs(values[-1]-exact) < 5.e-5
        assert np.all(np.diff(np.abs(np.array(values)-exact)) < 0)


def pressure_repair():
    from scipy.special import betainc
    from scipy.integrate import cumulative_simpson, simpson
    # Fixed-width bump balances each pressure change away from either edge.
    r = np.linspace(4.67, 4.69, 20001)
    s = (r-r[0])/(r[-1]-r[0])
    q = 9.39599058433817/100
    m = q*betainc(3, 3, s)
    rho = 45*q*(s*(1-s))**2/((r[-1]-r[0])*r**3)
    F = 1+r*r-m/r**2
    w0 = (r*r+m/r**2)/F
    prev = np.inf
    for width in [.04, .02, .01]:
        pr, dp, edge = np.zeros((3, len(s)))
        for sign in [1, -1]:
            z = s if sign==1 else 1-s
            bump = np.maximum((z-.2)*(.3-z), 0)**4
            cut = 1-betainc(4, 4, np.clip(2*z/width-1, 0., 1.))
            edge += cut
            D = cut*rho*(w0+1.5)/r
            d = -D+bump*(simpson(D, x=r)/simpson(bump, x=r))
            dp += d
            val = sign*cumulative_simpson(d[::sign], dx=r[1]-r[0], initial=0.)[::sign]
            assert np.max(abs(val[z>.31]))<1.e-12
            pr += np.where(z<.31, val, 0.)
        w = w0+r*r*pr/(3*F)
        pt = pr+(r*dp+(rho+pr)*w)/3
        good = rho>0
        a = 1+pt[good]/rho[good]
        j = 1+pr[good]/rho[good]
        l = j+a-1
        chi = (2-j)/4
        B = chi+(a-chi)/3
        terminal = edge[good]==1
        assert np.max(abs(a-1))<.51 and np.max(abs(j-1))<.01
        assert np.min(a-chi)>0 and np.min(chi)>0
        assert np.min((j*a-l*l)[terminal])>.24
        assert np.min((j*B-l*l)[terminal])>.08
        size = np.max(abs(j-1))
        assert size<prev
        prev = size
        print('relative cutoff width',width,'max radial pressure ratio',size)


if __name__ == '__main__':
    tensor()
    material()
    edge()
    weighted_test()
    pressure_repair()
