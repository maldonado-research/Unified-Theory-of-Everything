"""Cost integrals and the ray-label distortion from each resulting density."""
import numpy as np
from pulse import B0, Launch, evaluate, integrate, reference, rr
from static_cloud import Cloud
from timing import CoreRays

CAP = rr.MU/100


def densities(r, peaks, b=B0, ratio=32):
    """Lower and upper integrands. D and H come from two angular bounds."""
    assert ratio>4
    alpha = np.pi/ratio
    omega = 2*alpha/b
    H2 = peaks[:3].max(axis=0)
    D2 = peaks[3:].max(axis=0)
    stress = 16*(1+r*r)
    low = np.array([8*peaks[3],stress*np.sqrt(peaks[0])])
    high = np.array([8*(D2+omega**2*H2)/np.cos(alpha)**2,stress*np.sqrt(H2)])
    return low,high


def amplitude(r, pair, canonical=False, gain=1., cap=CAP):
    """Root for fixed normalized or fixed canonical gain."""
    clock,stress = pair
    clock = clock/gain**2
    if not canonical:
        return cap/integrate(r,np.maximum(clock,stress))
    lim = min(np.sqrt(cap/integrate(r,clock)),cap/integrate(r,stress))
    a, b = 0.,2*lim
    for _ in range(56):
        mid = (a+b)/2
        if mid*integrate(r,np.maximum(mid*clock,stress))<cap:
            a = mid
        else:
            b = mid
    return (a+b)/2


def costs(tail=.16,n=240,b=B0,samples=1600,dec=True):
    launch = Launch(tail,samples=samples)
    r,peaks,left,right = evaluate(launch,n,b,dec=dec)
    lo,hi = densities(r,peaks,b)
    assert 4.67<min(r)<max(r)<4.69
    ans = dict(tail=tail,n=n,b=b,samples=samples)
    if dec:
        ans.update(support_lo=integrate(r,left),support_hi=integrate(r,right))
    for name,pair in [('lo',lo),('hi',hi)]:
        ans['padded_'+name] = integrate(r,pair[1])
        ans['clock_'+name] = integrate(r,np.max(pair,axis=0))
        ans['fixed_gain_at_'+name] = amplitude(r,pair,True)
    return ans, r, [right, np.max(hi,axis=0)]


def minimax(s,y):
    """Best constant and affine fit on a discrete grid by a slope search.

    At a stationary point the convex hulls of active upper and lower
    abscissae intersect. Use monotonicity of a subgradient of the range.
    """
    assert np.all(np.diff(s)>0)
    left,right = -1.,1.
    assert abs(np.ptp(y)/np.ptp(s))<.1
    for _ in range(64):
        m = (left+right)/2
        z = y-m*s
        if z.argmax()>z.argmin():
            left = m
        else:
            right = m
    return np.ptp(y)/2, np.ptp(z)/2, (z.min()+z.max())/2, m


def timing(r,rho,mass=CAP):
    rays = CoreRays(reference())
    cloud = Cloud(r,rho,total_mass=mass)
    base = rays.map()
    exact = rays.map(cloud)
    deriv = rays.derivative(cloud)
    w = base.width[0]
    s = (base.x[0]-base.x)/w
    change = (exact.x-base.x)/w
    offset,affine,c,m = minimax(s,change)
    return dict(mass=mass,front=change[0],last=change[-1],
                first_slope=deriv.x[0]/w, last_slope=deriv.x[-1]/w,
                min_width=exact.width.min()/w,
                dw_min=np.min(exact.width/base.width-1),
                dw_max=np.max(exact.width/base.width-1),
                constant_error=offset,affine_error=affine,intercept=c,slope=m,
                delay=rays.delay(cloud))
