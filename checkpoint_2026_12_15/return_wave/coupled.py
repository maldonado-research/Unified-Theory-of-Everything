"""Scalar response with a moving dust interface. See NUMERICS.md."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'pulse'))
from transfer import (MU, OFFSET, START, RISE, W, REFERENCE, bath, equations,
                      potential, radial, tortoise)

if not __debug__:
    raise RuntimeError('Enable assertions')
PATH = json.loads((HERE.parents[1]/'checkpoint_2026_12_14/tensor/PATHS.json').read_text())[0]
MD = PATH['m']
assert PATH['mu'] == MU


def path(R):
    bi = MU/(4*MD)+MD/R**2
    bo = bi-2*MD/R**2
    return bo, bi, np.sqrt(bi**2-1-R**2)


def geometry(refine):
    """Independent variable t is wall proper time. Match equal outgoing U."""
    wall, initial = equations(2)
    y = np.r_[initial[:9], PATH['R_emission'], 0.]
    t = 0.
    times, states, phases = [], [], []
    for index, value, panels, step, phase in [
            (5, START, 6, .0004, 0), (5, START+RISE, 18, .00006, 0),
            (2, .04*W, 48, 1.e-5, 0), (2, W, 180, 2.e-6, 0),
            (2, bath.CREST, 100, .00012, 0), (2, bath.SHOULDER, 40, .00005, 1),
            (1, 0., 960, .012, 2)]:
        def event(t, y):
            return y[index]-value
        event.terminal = True
        event.direction = 1

        def rhs(t, y):
            initial[:9] = y[:9]
            dy = wall(initial, phase, 0.)[:9]
            a, H, R = y[0], y[1], y[9]
            du = dy[8]-a*H/(1+a**2-MU/a**2)
            bo, bi, speed = path(R)
            ds = du*(bo-speed)
            return np.r_[dy, -speed*ds, ds/(bi+speed)]

        sol = solve_ivp(rhs, (t,4.), y, method='DOP853', dense_output=True,
                        events=event, max_step=step, atol=1.e-19, rtol=4.e-13)
        assert sol.status == 1
        end = sol.t[-1]
        grid = np.linspace(t,end,panels*refine*2+1)
        if value == W:
            # Resolve both the long approach and the narrow transfer peak.
            field = np.linspace(y[2],W,panels*refine*2+1)
            mapped = [t]+[brentq(lambda u: sol.sol(u)[2]-s, t,end,xtol=1.e-16)
                          for s in field[1:-1]]+[end]
            grid = np.unique(np.r_[grid, mapped])
            grid = np.ravel(np.column_stack([grid[:-1],(grid[1:]+grid[:-1])/2]))
            grid = np.r_[grid,end]
        times.extend(grid[:-1])
        states.extend(sol.sol(grid[:-1]).T)
        phases.extend([phase]*((len(grid)-1)//2))
        t,y = end,sol.y[:,-1]
    assert abs(t-REFERENCE['end']) < 1.e-7
    assert abs(y[9]-PATH['R_last_donor']) < 1.e-7
    data = np.array(states+[y])
    a,H,T,R,vi = data[::2,[0,1,8,9,10]].T
    u, v = T-tortoise(a,MU), T+tortoise(a,MU)
    cut = u+2*tortoise(R,MU)
    assert all(min(np.diff(w))>0 for w in (u,v,vi,cut))
    assert min(v[:-1]-cut[1:])>0
    return np.array(times+[t])[::2], data, phases, (u,v,cut,vi)


def dust(m, R, state, Io, Ii, control):
    """Five trace variables of DONOR.md, with the momentum divided by rho."""
    yo, yi, a, b, velocity = state
    bo, bi, speed = path(R)
    H = -speed/R
    d = 0. if control else 2*MD/R**3
    x = MU/R**2
    bo /= R
    bi = bo if control else bi/R
    ho = 12*x/(m+6*x)
    hi = ho if control else 0.
    go, gi = 1.5-ho,1.5-hi
    co = Io + go*(H+bo)*yo
    ci = Ii + gi*(H-bi)*yi
    p = (co+ci-b)/2
    ro, ri = p+a/2, p-a/2
    so, si = co-ro, ri-ci

    def side(y,r,s,beta,alpha,h,x):
        q = m+6*x
        D = q/(3*R**2)-1-x/R**2
        rate = -H*r+(-1-x/R**2+h*D)*y+(alpha+h*beta)*s
        lapse = H*r-((1-h)*D+q/(3*R**2))*y+(alpha-(2-h)*beta)*s
        return r+(h-1)*H*y, rate, lapse

    dyo, ao, lo = side(yo,ro,so,bo,d,ho,x)
    dyi, ai, li = side(yi,ri,si,bi,-d,hi,x if control else 0.)
    db = -H*b+H*(ho*so-hi*si)-d*(p+3*velocity)
    rates = np.array([dyo,dyi,ao-ai,db,-(lo+li)/2])
    out = Ii+a-b-go*(H-bo)*yo+gi*(H-bi)*yi
    into = Io-a-b+go*(H+bo)*yo-gi*(H+bi)*yi
    return rates, out, into


def cumulative(p, steps):
    c = np.empty_like(p)
    c[0] = 0.
    np.cumsum((p[:-1]+p[1:])*(steps/2), out=c[1:])
    return c


def evolve(geom, ell, control=False):
    t, data, phases, (u,v,cut,vi) = geom
    m = ell*(ell+2)-3
    wall, init = equations(ell)
    if control:
        vi = cut
    dv, di = np.diff(v),np.diff(vi)
    radius = radial()
    po = np.zeros(len(t))
    pi = np.zeros(len(t))
    y, state = init[9:], np.zeros(5)
    err = np.zeros(4)
    peak = 0.
    qi = 0.
    sd = np.zeros(5)
    for k, dt in enumerate(np.diff(t), 1):
        phase = phases[k-1]
        start, mid, end = data[2*k-2:2*k+1]
        a,H,R = end[0], end[1], end[9]
        bo,bi,speed = path(R)
        if control:
            bi = bo
        f = 1+a*a-MU/a**2
        norm = np.sqrt(f+a*a*H**2)
        du, dw = 1/(norm+a*H),1/(norm-a*H)
        ds = du*(bo-speed)
        root = np.sqrt(R)
        wave = a**1.5*(m+6*MU/a**2)
        ro = radius(OFFSET+(u[k]-v[:k+1])/2)
        if control:
            ri = radius(OFFSET+(u[k]-vi[:k+1])/2)
            vi4 = potential(ri, m)/4
        else:
            ri = np.tan(np.arctan(R)+(vi[:k+1]-vi[k])/2)
            vi4 = (1+ri**2)*((m+3.75)/ri**2-.25)/4
        vo4 = potential(ro,m)/4
        j = v.searchsorted(cut[k])
        assert j < k
        if j:
            lhs, rhs = cut[k]-v[j-1], v[j]-cut[k]
            ratio = lhs/dv[j-1]
        else:
            rhs = v[0]-cut[k]

        def sample(p):
            return p[j-1]*(1-ratio)+p[j]*ratio if j else 0.

        def integral(p):
            # Retain just the one extra column needed to interpolate the cut.
            i = max(0,j-1)
            c = cumulative(p[i:],dv[i:k])
            res = np.zeros_like(p)
            res[i:] = c-c[j-i]+(rhs/2)*(sample(p)+p[j])
            return res

        def evaluate(w,s,outer,inner):
            # The inward datum at the dust is already known. Its transmitted
            # derivative is independent of the interior datum on this row.
            Io = root*sample(outer)/(bo+speed)
            into = dust(m,R,s,Io,0.,control)[2]
            inner[k] = into*(bi+speed)/root
            phi = cumulative(inner,di[:k])
            phi += 2*s[1]/root-phi[-1]
            inward = -vi4*phi
            Ii = root*cumulative(inward,di[:k])[-1]/(bi-speed)
            rates, out, _ = dust(m,R,s,Io,Ii,control)
            # Eliminate the last trapezoid's dependence on P_o(wall).
            outer[k] = 0.
            field = 2*s[0]/root+integral(outer)
            q = out*(bo-speed)/root-integral(vo4*field)[-1]
            full = np.concatenate((end[:9],w))
            base = wall(full,phase,0.)
            G = 1.5-12*(MU/a**2)/(m+6*MU/a**2)
            offset = (base[9]-G*H*w[0])/wave
            h = dv[k-1]
            outer[k] = (offset+du*q)/(dw+du*vo4[k]*h*h/4)
            field[-1] += h*outer[k]/2
            q -= vo4[k]*h*h*outer[k]/4
            flux = -du*vo4*field
            flux[:max(0,j-1)] = 0.
            return (q, ds*rates, flux, ds/(bi-speed)*inward,
                    (field[-1]-w[0]/wave,phi[0]))

        def advance(q):
            def rate(bg,state,incoming):
                return wall(np.concatenate((bg[:9],state)),phase,incoming)[9:]
            center = (qi+q)/2
            k1 = rate(start,y,qi)
            k2 = rate(mid,y+dt/2*k1,center)
            k3 = rate(mid,y+dt/2*k2,center)
            k4 = rate(end,y+dt*k3,q)
            return y+dt/6*(k1+2*k2+2*k3+k4)

        if k==1:
            do, din = np.zeros(1), np.zeros(1)
        pred = [np.r_[p[:k]+dt*dp,0.] for p,dp in ((po,do),(pi,din))]
        qe, se, oe, ie, _ = evaluate(advance(qi),state+dt*sd,*pred)
        po[:k] += dt/2*(do+oe[:k])
        pi[:k] += dt/2*(din+ie[:k])
        state += dt/2*(sd+se)
        y = advance(qe)
        qi, sd, do, din, gap = evaluate(y,state,po[:k+1],pi[:k+1])
        obs = wall(np.r_[end[:9],y],phase,qi,True)
        err = np.maximum(err,np.abs([*gap,obs[1],obs[2]]))
        peak = max(peak,abs(y[0]/wave))
    return dict(ell=ell,control=control,steps=len(t)-1,energy=obs[3],material=obs[9],
                proper_shift=obs[11]+y[-1],acceleration=obs[8],peak=peak,
                gap=err[0],inner_gap=err[1],junction=err[2],matter=err[3])


OUTPUTS = ('energy','material','proper_shift','acceleration')


def validate(rows):
    controls = json.loads((HERE.parent/'pulse/PYTHON_REFERENCE.json').read_text())['rows']
    assert len(rows) == 24
    for j,ref in enumerate(controls):
        pairs = [rows[i+2*j:i+2*j+2] for i in (0,8,16)]
        for a,b in pairs:
            assert a['control'] and not b['control']
            assert a['ell']==b['ell']==ref['ell'] and a['steps']==b['steps']
        for r in pairs[-1]:
            assert r['junction'] < 2.e-11 and r['matter'] < 2.e-10
            assert r['gap']/r['peak'] < 2.e-5 and r['inner_gap']/r['peak'] < 3.e-5
        for name in OUTPUTS:
            x,y = [r[name] for r in pairs[-1]]
            assert abs(x/ref[name]-1) < 2.e-7
            d0,d1,d2 = [b[name]-a[name] for a,b in pairs]
            assert abs(d1/d2-1) < .006
            assert abs(d1-d2) < .5*abs(d0-d1)+1.e-10*abs(x)
            if name=='acceleration':
                assert -9.e-6 < d2/x < -2.e-6
                print(ref['ell'],x,y,'change in ppm',1.e6*d2/x,flush=True)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--record'])
    record = HERE/'RETURN.json'
    result = []
    for n in (1,2,4):
        g = geometry(n)
        for ell in (2,12,20,48):
            for ctrl in (True,False):
                row = evolve(g,ell,ctrl)
                print(json.dumps(row,allow_nan=False),flush=True)
                result.append(row)
    validate(result)
    if sys.argv[1:]:
        record.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    else:
        for ref,row in zip(json.loads(record.read_text()),result,strict=True):
            assert all(ref[k]==row[k] for k in ('ell','control','steps'))
            for name in OUTPUTS+('peak',):
                np.testing.assert_allclose(row[name],ref[name],rtol=1.e-7,atol=1.e-13)
        print('Moving dust, two bulk waves and material response passed')
