"""Nonlinear angular and time resolution checks for the one-pattern case."""
from series import T, evaluate, np, solution, summary, kappa


def report(delta,order,size,uniform=False):
    r = solution(T(delta),order,size,uniform)
    central,roots = summary(r)
    poly = r['theta'][:,0]
    d2 = np.polynomial.polynomial.polyder(poly,2)
    # On 0 <= t/delta <= 1.2, the entire second derivative of the
    # truncated series is negative. Bound all terms after the constant.
    assert d2[0]+np.sum(abs(d2[1:])*T('1.2')**np.arange(1,len(d2))) < 0
    if uniform:
        assert np.max(abs(np.diff(central)))<1.e-12 and central[0]>0
    else:
        # Upper bound by a tangent line at the center plus the curvature bound.
        slope = evaluate(np.polynomial.polynomial.polyder(poly),1)
        assert max(abs(d2[1:]))<abs(d2[0])/4
        assert d2[0]+np.sum(abs(d2[1:])*T('1.2')**np.arange(1,len(d2))) < d2[0]/2
        assert evaluate(poly,1)+slope**2/abs(d2[0]) < 0
        assert central[1]<0<central[0]
    print('delta, order, angular order, uniform',delta,order,size,uniform)
    print('scaled rates, roots, check residuals',central,roots,r['errors'])
    return np.r_[central,roots]


if __name__=='__main__':
    a,b,c = [report('1e-4',n,m) for n,m in [(14,20),(20,32),(28,48)]]
    np.testing.assert_allclose(c,a,rtol=1.e-7,atol=1.e-12)
    np.testing.assert_allclose(c,b,rtol=1.e-7,atol=1.e-12)
    np.testing.assert_allclose(c,[6.26150884e-5,-6.22359432e-5,.985118616,1.01743060],rtol=1.e-6)
    control = report('1e-4',20,32,True)
    assert abs(control[0]/c[0]-1)<1.e-4
    limit = T('0.000124874049897913')/2
    last = 1.
    for d in ('1e-4','5e-5','1e-5'):
        y = report(d,20,32)
        err = max(abs(y[:2]-np.array([limit,-limit])))
        assert err < last
        last = err
    assert err<4.e-8
    row = solution()
    _,(a,b) = summary(row)
    # Integrate the rates directly. Subtracting two almost equal volumes
    # here would lose all precision.
    for nodes in (12,24):
        z,weight = np.polynomial.legendre.leggauss(nodes)
        values = []
        for time in (z+1)*(b-a)/2+a:
            J = evaluate(row['J'],time)
            values.append([row['wt']@(J*evaluate(row['H'],time))/(row['wt']@J),
                           evaluate(row['theta'][:,0],time)])
        change = 3*row['delta']*(b-a)/2*(weight@np.array(values))
        print('log volume changes, Gaussian slices and polar rest element',change)
        np.testing.assert_allclose(change,[4.071775e-22,-8.080261e-22],rtol=1.e-5,atol=0.)
