"""Exact identities and bounds for the two relaxation laws in THERMO.md."""
from sympy import Function, Matrix, Rational as Q, cancel, diff, simplify, symbols


def balance():
    M, tau, k = symbols('M tau k', positive=True)
    B, x, phi, u, d, r, theta, sigma = symbols('B x phi u d r theta sigma')
    f, j, gamma, lam = symbols('f j gamma lam')
    h = Function('h')(phi, d)
    V = Function('V')(phi)
    b = M*h
    gap = B-b
    J = 1-k*(gap/M)*diff(h, d)
    R = x*x/2+M*M*(d+r)
    cost = k*gap**2/2
    pressure = -cost-2*k*gap*(b-sigma*B)/3
    e = R+cost+u*u/2+V
    p = R/3+pressure+u*u/2-V
    rates = {
        M: -2*theta*M/3,
        phi: u,
        x: 2*f*j-f*f*x-(2*theta/3+lam)*x-B*u,
        u: B*x+k*gap*M*diff(h, phi)-diff(V, phi)-(theta+gamma)*u,
        B: -gap/tau-sigma*2*theta*B/3,
        d: lam*x*x/(M*M*J),
        r: ((j-f*x)**2+gamma*u*u+k*gap**2/tau)/M**2,
    }
    def dot(expr):
        return sum(diff(expr, a)*v for a,v in rates.items())
    assert cancel(dot(B/M).subs(sigma, 1)+gap/(tau*M)) == 0
    assert cancel(dot(cost)+theta*(cost+pressure)+k*gap**2/tau
                  +k*gap*M*(u*diff(h, phi)+rates[d]*diff(h, d))) == 0
    assert cancel(dot(e)+theta*(e+p)-j*j) == 0
    assert cancel(pressure.subs(sigma, 1)-cost/3) == 0
    assert cancel(3*(cost+pressure.subs(sigma, 0))+2*k*gap*b) == 0
    assert cancel(k*tau*rates[B].subs(sigma, 0)**2-k*gap**2/tau) == 0

    # In normalized variables the fluid energy derivative at fixed X is M² J.
    assert cancel(diff(R+cost,d)-M**2*J) == 0
    assert cancel(-diff(cost,phi)-k*gap*M*diff(h,phi)) == 0
    assert cancel(2*M*diff(cost,M)/3-cost-pressure.subs(sigma, 0)) == 0
    A,y = symbols('A y')
    energy = (R+cost).subs({x:M*(A-phi*y),B:M*y})
    assert cancel(2*M*diff(energy,M)/3-4*energy/3) == 0
    assert cancel(-diff(energy,phi)-M*M*(y*(A-phi*y)+k*(y-h)*diff(h,phi))) == 0
    assert cancel(dot(x/M+phi*B/M)-(2*f*j-f*f*x-lam*x)/M-phi*dot(B/M)) == 0


def dissipation():
    X, u, gap = symbols('X u gap')
    M, tau, k, J, D, T, lam, gamma = symbols('M tau k J T_D T_rho lam gamma', positive=True)
    a = Matrix([-1,X/J,0,0,0])
    b = Matrix([0,0,-1,u/M**2,0])
    c = Matrix([0,0,0,-k*gap/M**2,1])
    de = Matrix([M**2*X,M**2*J,u,M**2,k*gap])
    ds = Matrix([0,M**2/D,0,M**2/T,0])
    assert all(v.dot(de)==0 for v in (a,b,c))
    mobility = lam*D*J/M**2*a*a.T+gamma*T*b*b.T+T/(k*tau)*c*c.T
    rates = Matrix([-lam*X,lam*X**2/J,-gamma*u,
                    (gamma*u*u+k*gap**2/tau)/M**2,-gap/tau])
    assert (mobility*ds-rates).applyfunc(simplify) == Matrix.zeros(5,1)
    assert cancel(rates.dot(ds)-lam*(M*X)**2/(J*D)-(gamma*u*u+k*gap**2/tau)/T) == 0


def acoustics():
    R, B, b, k, n, s = symbols('R B b k n s', positive=True)
    # At fixed X, d, r, B and phi, n d/dn scales R by 4/3 and b by 2/3.
    gap = B-b
    cost = k*gap**2/2
    E = R+cost
    P = R/3-cost-2*k*gap*b/3
    def compress(f):
        return 4*R*diff(f,R)/3+2*b*diff(f,b)/3
    assert cancel(compress(E)-(E+P)) == 0
    num = 4*R+2*k*gap*b+4*k*b**2
    den = 12*R-6*k*gap*b
    assert cancel(9*compress(P)-num) == cancel(9*(E+P)-den) == 0
    symbol = Matrix([[-s,n],[compress(P)/n,-s*(E+P)]])
    assert cancel(9*symbol.det()-den*s**2+num) == 0
    assert cancel(den-num-8*(R-k*(B*b-b**2/2))) == 0
    assert cancel(num/den-Q(1,3)-4*k*B*b/den) == 0
    assert cancel(den**2*diff(num/den,b)-24*k*B*(2*R-k*b**2)) == 0
    assert cancel(den**2*diff(num/den,B)-24*k*b*(2*R+k*b**2)) == 0


def bounds():
    maximum = Q('.161')*30/(16*Q('.00004')*Q('.96'))
    derivative = Q(50)*Q(3,2)/Q('2e-7')
    cap = Q(7912)
    k, threshold = Q('5e-14'), Q('2.4e-6')
    assert maximum+50 < cap and derivative == 375000000
    assert 1-k*cap*derivative == Q('.85165')
    assert k*cap**2 < 2*threshold
    bound = Q(1,3)+k*cap**2/(3*threshold)
    example = Q(1,3)+Q('1e-13')*maximum**2/(3*threshold)
    assert bound < Q('.77') and example > Q('1.19')
    print('Contracting upper bound and off-trajectory example for c_s^2',
          float(bound), float(example))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    balance()
    dissipation()
    acoustics()
    bounds()
    print('Tracker work, fluid derivatives, dissipation and acoustic checks passed')
