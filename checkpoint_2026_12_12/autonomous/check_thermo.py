"""Identities and trigger inequalities for THERMO.md. Run with assertions enabled."""
from sympy import Function, Matrix, Rational as Q, diff, expand, integrate, simplify, symbols


def balances():
    x, D, rho, u, f, j, theta = symbols("x D rho u f j theta", real=True)
    gamma, lam, b, slope, leak = symbols("gamma lam b slope leak", real=True)
    dx = 2*f*j - f*f*x - 2*theta*x/3 - lam*x - b*u
    dD = lam*x*x - 4*theta*D/3 - leak
    drho = (j-f*x)**2 + gamma*u*u - 4*theta*rho/3 + leak
    du = b*x - slope - (theta+gamma)*u
    R = x*x/2+D+rho
    assert expand(x*dx+dD+drho+u*du+slope*u+theta*(4*R/3+u*u)-j*j) == 0
    T, U, a, c, k, heat = symbols("T U a c k heat", positive=True)
    entropy = 4*a*T**3/3
    rate = (heat-4*theta*a*T**4/3)/(4*a*T**3)
    assert simplify(diff(entropy,T)*rate+theta*entropy-heat/T) == 0
    L = k*(a*T**4-a/(a+c)*(a*T**4+c*U**4))
    positive = k*a*c/(a+c)*(T-U)**2*(T+U)*(T*T+U*U)/(T*U)
    assert simplify(L*(1/U-1/T)-positive) == 0


def release():
    n, M = symbols("n M", positive=True)
    X, A, d, r, u, phi = symbols("X A d r u phi", real=True)
    gd, C, theta = symbols("ddot C theta", real=True)
    g = Function("g")(phi,d)
    energy = M**2*((A-g)**2/2+d+r)
    R = energy.subs(M,n**Q(2,3))
    assert simplify(n*diff(R,n)-R-R/3) == 0
    assert simplify(-diff(energy,phi)-M**2*(A-g)*diff(g,phi)) == 0
    x = M*(A-g)
    dA = C/M+diff(g,d)*gd
    dx = diff(x,M)*(-2*theta*M/3) + diff(x,A)*dA + diff(x,phi)*u + diff(x,d)*gd
    assert simplify(dx + 2*theta*x/3 - C + M*diff(g,phi)*u) == 0
    assert simplify(diff(energy,d)*gd+diff(energy,A)*dA-M**2*gd-x*C) == 0
    # Canonical bracket in phi,u with A,d,r held fixed.
    def bracket(p,q):
        return diff(p,phi)*diff(q,u)-diff(p,u)*diff(q,phi)
    V = Function("V")(phi)
    hamiltonian = u*u/2+V+energy
    assert bracket(A-g,u) == -diff(g,phi)
    assert bracket(A,hamiltonian) == bracket(d,hamiltonian) == bracket(r,hamiltonian) == 0
    assert simplify(bracket(u,hamiltonian)+diff(V,phi)-M*x*diff(g,phi)) == 0
    # Positive exchange matrix in X,d,u,r at fixed phi and n.
    td, tr, gamma, lam = symbols("td tr gamma lam", positive=True)
    w1, w2 = Matrix([-1,X,0,0]), Matrix([0,0,-1,u/M**2])
    mobility = lam*td/M**2*w1*w1.T+gamma*tr*w2*w2.T
    grad_e = Matrix([M**2*X,M**2,u,M**2])
    grad_s = Matrix([0,M**2/td,0,M**2/tr])
    assert mobility*grad_e == Matrix.zeros(4,1)
    assert mobility*grad_s == Matrix([-lam*X,lam*X**2,-gamma*u,gamma*u**2/M**2])


def unscaled():
    q, D = symbols("q D", real=True)
    width = Q('.00004')
    low, span = Q('.0000024'), Q('.0000002')
    def s(v):
        return v**2*(3-2*v)
    ramp = 30*Q('.161')/width*q**2*(1-q)**2
    assert integrate(width*ramp,(q,0,1)) == Q('.161')
    rate = ramp+50*s((D-low)/span)*(1-s(q))
    skew = 2*D*diff(rate,D)-rate
    assert skew.subs({q:Q(1,2), D:low+span/2}) == -Q('6621.875')
    n, d = symbols("n d", positive=True)
    b = rate.subs(D,n**Q(4,3)*d)/n**Q(2,3)
    assert simplify(3*n**Q(5,3)*diff(b,n)-2*skew.subs(D,n**Q(4,3)*d)) == 0


def trigger():
    # Conditional on the radiation launch bounds and the cap-220 write bound.
    lam, k, z = Q('.01'), Q('.19'), Q('.0000024')
    T, t = Q('.00882'), Q('.0094')
    lo, hi = Q('.012951'), Q('.013035')
    p = Q('.9955')
    maximum = (2*lam+k*(1-p))*T*hi
    assert maximum < z
    # Short inactive continuation, using the same box as coherent/TURN.md.
    h, energy = Q('.017'), Q('.01308')
    assert Q('4.699')*(1-t*h) > Q('4.69') and Q('4.69')**2 > 2*Q('9.45')
    assert hi/(1-6*h*t) < energy
    assert Q('.013555') + 6*t*(1+energy)*energy < h
    assert t/Q('4.69')**2 < lo
    rate = 2*lam*p*lo*(Q('4.699')/Q('4.7'))**4*(1-2*lam*t)-k*z
    assert t*rate > z
    print('Trigger upper during write and minimum gain over inactive wait',
          float(maximum), float(t*rate))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    balances()
    release()
    unscaled()
    trigger()
    print('Thermal balances, reversible material, rate obstruction and onset passed')
