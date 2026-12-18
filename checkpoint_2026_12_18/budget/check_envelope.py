"""Check DEC bounds against null pairs, analytic examples and launch stresses."""
import numpy as np
from scipy.special import eval_gegenbauer
from envelope import bounds, exact_pole
from pulse import B0, Launch, frames, integrate

if not __debug__:
    raise RuntimeError("Enable checks")


def samples():
    """Use Gegenbauer derivatives and independently drawn future null pairs."""
    rng = np.random.default_rng(4412)
    for ell in (2, 3, 20):
        k = ell*(ell+2)
        n = 4096
        r = rng.uniform(.2, 10., n)
        p = r*r/(3*(1+r*r))
        rows = rng.normal(size=(6,1,n))
        # General, tangentially dominated, and purely mixed rows.
        rows[2] /= k
        rows[3] /= ell
        rows[5] /= ell
        rows[:, :, :n//2] *= .05
        rows[1, :, :n//2] += rng.choice([-1,1], n//2)
        rows[[0,1,2,4], :, -128:] = 0.
        R, B, T, M, a, b = rows[:,0]
        lo, hi = bounds(r, rows, k)
        pole, mask = exact_pole(r, rows, k)
        pole, mask = pole[0], mask[0]
        assert mask.sum() > n//3 and not mask[-128:].any()
        assert np.all(lo[-128:] == 0.) and np.all(hi[-128:] > 0.)
        assert np.all((lo <= hi) & (hi > 0.))
        assert np.all(pole[mask] >= lo[mask]*(1-2.e-13))
        assert np.all(pole[mask] <= hi[mask]*(1+2.e-13))
        cap = np.where(mask, np.minimum(pole, hi), hi)
        C = B-(k/3)*T
        s = np.sign(C[mask])
        d = np.abs(C[mask])
        z = np.abs(a[mask])/(d+s*R[mask]+p[mask]*pole[mask])
        witness = ((d+2*np.abs(a[mask])*z-(d+s*R[mask])*z*z) /
                   (1-p[mask]+p[mask]*z*z))
        assert np.max(z) < 1.
        np.testing.assert_allclose(witness, pole[mask], rtol=2.e-13)

        def unit():
            v = rng.normal(size=(4,n))
            return v/np.linalg.norm(v, axis=0)

        for j in range(24):
            theta = rng.uniform(0,np.pi,n)
            if j < 2:
                theta.fill(np.pi*j)
            elif j < 8:
                theta /= ell
            c, t = np.cos(theta), np.sin(theta)
            Y = eval_gegenbauer(ell,1,c)/(ell+1)
            du = 2*eval_gegenbauer(ell-1,2,c)/(ell+1)
            ddu = 8*eval_gegenbauer(ell-2,3,c)/(ell+1)
            G = -t*du
            A2 = B*Y-T*c*du
            A1 = A2+T*t*t*ddu
            x, y = unit(), unit()
            if j % 3 == 0:
                y = -x
            if j % 3 == 1:
                y = x
            pressure = (R*Y*x[0]*y[0]+M*G*(x[0]*y[1]+x[1]*y[0]) +
                        A1*x[1]*y[1]+A2*(x[2]*y[2]+x[3]*y[3]))
            flux = a*Y*(x[0]+y[0])+b*G*(x[1]+y[1])
            load = np.abs(pressure+flux)/(1+p*(x[1:]*y[1:]).sum(axis=0))
            assert np.all(load <= cap*(1+2.e-13))
        for factor in (-2., 1.e-85, 1.e85):
            np.testing.assert_allclose(bounds(r, factor*rows, k),
                                       np.abs(factor)*np.array([lo, hi]), rtol=2.e-13)
        print("ell",ell,"exact tilt tests",mask.sum(),"sampled null pairs",n*24)


def special():
    r = np.array([0., .2, 10.])
    p = r*r/(3*(1+r*r))
    rows = np.zeros((6,2,len(r)))
    assert not np.any(bounds(r, rows))
    rows[1,0] = 1.
    rows[1,1] = -2.
    np.testing.assert_allclose(bounds(r, rows), [2/(1-p)]*2)
    # Pure angular shear at ell=2. A1=16/9 sin²(theta)
    # for T=1 and B=8/3 after cancellation of the scalar. At theta=pi/2
    # the actual traceless Hessian has eigenvalues 16/9, -8/9, -8/9.
    rows[1] = 8/3
    rows[2] = 1.
    lo, hi = bounds(r, rows, 8)
    assert not np.any(lo)
    assert np.all(hi >= (16/9)/(1-p)*(1-2.e-14))
    assert not np.any(exact_pole(r, rows, 8)[1])
    # With zero tangential pressure and a radial flux, two parallel
    # radial rays saturate both the lower and fallback upper bounds at r=0.
    rows[:] = 0.
    rows[0,0] = -.3
    rows[4,0] = .6
    lo, hi = bounds(r, rows)
    assert lo[0] == hi[0] == 1.5


def launch(tail, duration, n=240):
    rows = []
    for i,(r,_,S,_) in enumerate(frames(Launch(tail),n,duration)):
        if not i:
            pole = np.zeros_like(r)
            other = np.zeros_like(r)
            lo = np.zeros_like(r)
            hi = np.zeros_like(r)
        rows.append(S)
        if len(rows) == 16 or i == n:
            arr = np.stack(rows,axis=1)
            l, u = bounds(r, arr)
            lo, hi = np.maximum(lo, l), np.maximum(hi, u)
            val, ok = exact_pole(r, arr)
            _, residual = bounds(r, np.where(ok, 0., arr))
            pole = np.maximum(pole,val.max(axis=0))
            other = np.maximum(other,residual)
            rows.clear()
    use = lo > 0.
    assert not np.any(hi[~use])
    assert use.any()
    assert np.all(pole[use] >= lo[use]*(1-2.e-13))
    assert np.all(pole <= hi*(1+2.e-13))
    assert np.all(other[use] < .602*pole[use])
    assert np.max(hi[use]/lo[use]-1) < 3.4e-9
    print("duration",duration,"tail",tail,"intervals",n,"radii",len(r),"occupied",use.sum())
    print("max residual / pole occupied",np.max(other[use]/pole[use]))
    print("max fractional bracket width occupied",np.max(hi[use]/lo[use]-1))
    print("mass bracket",integrate(r,lo),integrate(r,hi))


if __name__ == '__main__':
    special()
    samples()
    launch(.16, B0)
    launch(.40, 6.e-5)
