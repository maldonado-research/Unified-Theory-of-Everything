"""Receiver impulse moments, kinematic inverse and prior launch checks."""
from response import rr, np, transfer, norm
from predict import experiment, launch, ray, expansion
from scipy.interpolate import CubicSpline

mu = rr.MU


def coefficients(a, R, b):
    def F(r, M):
        return 1+r*r-M/r**2

    def Q(r, M):
        return -r/8-15/(8*r)+13*M/(8*r**3)

    A = F(a, mu)/a**2+(Q(a, mu)-Q(R, mu)-5*F(R, mu)/(4*R))/a
    B = (Q(R, 0)-Q(b, 0)+5*F(R, 0)/(4*R))/a
    L, K = (1/R-1/a)/(2*a), (1/b-1/R)/(2*a)
    return A, B, L, K


def candidates(a, R, b, d0, d1):
    A, B, L, K = coefficients(a, R, b)
    assert K>0
    P, Q = d0-B*d1/K, A-B*L/K
    disc = P**2+2*Q
    if disc < 0:
        return []
    results = []
    for p in (P+np.sqrt(disc), P-np.sqrt(disc)):
        g = -(p*d1+L)/K
        Fi = 1+R*R
        Fo = Fi-mu/R**2
        if not (p>0 and Fo/Fi<g<=np.sqrt(Fo/Fi)):
            continue
        D = (1+a*a-mu/a**2)/a**2
        H = (p-D/p)/2
        jump = np.sqrt((g*Fi-Fo)*(1-g)/g)
        speed = (Fo-g*g*Fi)/(2*g*jump)
        md = jump*R**2/2
        results.append(np.array([H, md, speed]))
    return results


def probe(t, width):
    """Difference of shifted cardinal cubic splines. Area zero, first moment width²/25."""
    z = np.clip(1+(t-t[-1])/width, 0., 1.)

    def basis(x):
        y = abs(x-2.)
        return np.where(y < 1, 2./3-y*y*(1-y/2), np.maximum(2-y, 0.)**3/6)

    return basis(5*z)-basis(5*z-1)


def sensitivity(ell, n):
    with experiment(ell=ell, n=n) as (r, tr):
        R = r.R[-1]
        a, H, phi, u, X, d, Z, E = r.solve(np.zeros_like(r.t))[1][:8, -1]
        bb = -1-(.5*X*X+d+rr.R0+E)/(a/4.7)**4-rr.donor.potential(phi)[0]-u*u/2
        b = np.tan((r.Vi[0]-r.Ui[-1])/2)
        bo, bi, speed = rr.path(R)
        p, g = H-bb, (bo-speed)/(bi-speed)
        assert abs(p*a*r.ds[-1]-(bo-speed))<2.e-12
        A, B, L, K = coefficients(a, R, b)
        d0, d1 = p/2-(A+B*g)/p, -(L+K*g)/p
        target = d0+r.m*d1
        gain = 2*(r.m+3)*r.m/(9*a**3.5)
        estimates = []
        for f in (1, 2):
            width = r.t[-1]/f
            value = probe(r.t, width)
            spline = CubicSpline(r.t, value)
            first = width*width/25
            assert abs(spline.integrate(0.,r.t[-1]))<1.e-15*width
            assert abs(spline.antiderivative().integrate(0.,r.t[-1])/first-1)<1.e-12
            y = transfer(tr, value)
            estimates.append(-y[-1]/(gain*first))
        err = np.array(estimates)-target
        print("degree",ell,"target",target,"measurements",estimates,"errors",err,flush=True)
        assert np.all((1.85<err[:-1]/err[1:]) & (err[:-1]/err[1:]<2.15))
        return (a,R,b), (d0,d1), np.array([H,rr.PATH['m'],speed]), np.array(estimates)


def recover(n):
    degrees = np.array([20, 48, 96])
    m = degrees*(degrees+2)-3
    data = [sensitivity(e,n) for e in degrees]
    geom, line, truth, _ = data[0]
    exact, = candidates(*geom, *line)
    print("exact",exact,"truth",truth)
    assert norm(exact-truth)<1.e-9
    sampled = np.array([v[-1] for v in data])
    for y in (sampled[:,0],2*sampled[:,1]-sampled[:,0]):
        slope = (y[-1]-y[0])/(m[-1]-m[0])
        intercept = y[0]-slope*m[0]
        mismatch = y[1]-intercept-slope*m[1]
        measured = candidates(*geom,intercept,slope)
        if y[0]==sampled[0,0]:
            assert not measured
        else:
            inferred, = measured
            assert abs(mismatch)<5.e-6
            assert np.all(abs((inferred-truth)/truth)<[.009,.002,.12])
        print("inferred",intercept,slope,"middle mismatch",mismatch,"candidates",measured,flush=True)



def baseline():
    with experiment(n=200) as (r, tr):
        original = r.init.copy()
        data = launch(r, 'local')
        value = ray(tr, data, True)
        x = value/norm(value)
        z = probe(r.t, r.t[-1])
        a = transfer(tr, x)
        b = transfer(tr, z)
        y = transfer(tr, (x-.7*z)*1.e-80)/1.e-80
        assert np.array_equal(original, r.init)
        error = norm(y-(a-.7*b))/norm(y)
        print('superposition at tiny scale', error,flush=True)
        assert error < 2.e-8
        assert norm(transfer(tr, np.zeros_like(value)))==0.
        quiet = r.hidden[2]
        peak = norm(quiet)
        assert abs(peak/3.610462892086566e-5 - 1)<2.e-8
        result = (quiet+a*norm(value))/peak
        reference = expansion(tr, data, True)/peak
        print('quiet, residual, comparison', peak, norm(result), norm(result-reference),flush=True)
        assert 3.84e-7<norm(result)<3.89e-7
        assert norm(result-reference)<1.e-8

def algebra():
    import sympy as sy
    a, R, b, m, M, p, g = sy.symbols('a R b m M p g', positive=True)
    def Q(r,u):
        return -m/(2*r)-r/8-15/(8*r)+13*u/(8*r**3)
    def F(r,u):
        return 1+r*r-u/r**2
    def h(r):
        return 12*M/(m*r*r+6*M)
    def P(r):
        return -r/4-(18*M**2+r**4*(4*m*m+15*m-96*M)+r**2*(11*m-6)*M)/(4*r**3*(6*M+m*r**2))

    assert sy.cancel(P(R)/2-Q(R,M)-h(R)*F(R,M)/R)==0
    D = F(a,M)/a**2
    H, beta = (p-D/p)/2, -(p+D/p)/2
    G = sy.Rational(3,2)-h(a)
    surface = 5*(g*F(R,0)-F(R,M))/(4*R)+h(R)*F(R,M)/R
    # Split each primitive into its affine and rational parts.
    col = (g*(Q(R,0)-Q(b,0)) + surface + Q(a,M)-Q(R,M)
           + h(a)*D*a - h(R)*F(R,M)/R)
    expected = G*H+(G-1)*beta-col/(a*p)
    reduced = p/2-(D+(Q(a,M)-Q(R,M)-5*F(R,M)/(4*R)
                   +g*(Q(R,0)-Q(b,0)+5*F(R,0)/(4*R)))/a)/p
    assert sy.cancel(sy.together(expected-reduced))==0
    slope = sy.diff(reduced,m)
    assert sy.cancel(slope+((1/R-1/a)+g*(1/b-1/R))/(2*a*p))==0
    assert sy.diff(reduced,m,2)==0
    assert sy.diff(surface,m,2).subs({R:4,M:9,m:5})>0


if __name__=='__main__':
    algebra()
    baseline()
    for n in (160,320):
        recover(n)
