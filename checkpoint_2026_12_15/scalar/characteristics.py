"""A scalar master wave coupled to the rate-100 receiver on a null triangle."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'checkpoint_2026_12_14'/'tensor'))
import paths
from paths import bath, donor, tortoise

if not __debug__:
    raise RuntimeError("Run this check with assertions enabled")

G0 = np.sqrt(8.)
ROW = bath.ROWS[0]
MU = ROW['mu']
HALF = .4
AMPLITUDE = 1.e-7


def background():
    """Reintegrate the matter launch through the turn, forward in proper time."""
    row = ROW

    def rhs(t, y):
        a, H, phi, u, X, D, rho, Z, E, time = y
        c = a/4.7
        _, slope = donor.potential(phi)
        R = X*X/2+D+rho+E/c**4
        e = donor.potential(phi)[0]+u*u/2+R
        g = bath.g(phi)
        b = bath.b_field(phi, D, 1/c**2, bath.START, bath.RISE, bath.SEED, .04)
        return (a*H, a**-2-2*MU/a**4-(1+e)*(3*u*u+4*R), u,
                X*b-slope-3*H*u-g*Z/c**4, -b*u-(2*H+.01)*X,
                .01*X*X-4*H*D, -4*H*rho, 100*(g*u-Z/c), g*Z*u,
                a*(1+e)/(1+a**2-MU/a**2))

    t = 0.
    y = [row['a'], row['H'], 0., 0., row['x'], row['D'], row['rho'], 0., 0., 0.]
    for end, step in ((.025, 3e-6), (4., .002)):
        sol = solve_ivp(rhs, (t, end), y, method='DOP853', dense_output=True,
                        rtol=3e-12, atol=1e-16, max_step=step, events=lambda t, y: y[1])
        assert sol.success
        t, y = end, sol.y[:, -1]
        assert y[2] > bath.SHOULDER
    turn, = sol.t_events[0]
    ref = paths.TURNS[row['name']]
    assert abs(turn-ref['end']) < 3e-7
    assert abs(sol.sol(turn)[0]-ref['radius']) < 1e-8
    assert abs(sol.sol(turn)[3]-ref['u']) < 1e-9
    # The donor has a finite advanced-time endpoint, far earlier than this patch.
    # V_h - V_emission < .1625 in tensor/PATHS.md, T_emission < 0.
    donor_history = paths.history()
    shift = tortoise(row['a'], MU)
    a, t0 = sol.sol(turn-HALF)[[0, 9]]
    assert t0+tortoise(a, MU)-shift > .1625
    assert abs(sol.sol(turn)[9]-donor_history.end) < 1e-7
    return sol.sol, turn


def geometry(data, n):
    fun, turn = data
    dt = 2*HALF/n
    t = np.linspace(-HALF, HALF, n+1)
    a, H, phi, u, X, D, rho, Z, E, time = fun(turn+t)
    c = a/4.7
    V, dV = np.array([donor.potential(y) for y in phi]).T
    R = X**2/2+D+rho+E/c**4
    e = V+u**2/2+R
    beta = -(1+e)
    h = u**2+4*R/3
    dH = a**-2-2*MU/a**4+3*beta*h
    assert max(abs(H**2+a**-2-MU/a**4-e*(2+e))) < 2e-10
    assert min(R) > 0 and min(dH) > 0 and abs(H[n//2]) < 1e-11
    wall_x = tortoise(a, MU)
    ret, adv = time-wall_x, time+wall_x
    du, dv = 1/(a*(-beta+H)), 1/(a*(-beta-H))
    assert min(np.diff(ret)) > 0 and min(np.diff(adv)) > 0
    # Invert dx/dr=1/F(r) on an enclosing compact interval.
    depth = float((ret[-1]-adv[0])/2+tortoise(4.7, MU))
    assert max(a) < 4.7 and depth > 0
    grid = np.linspace(0, depth+1e-6, 1025)
    radial = solve_ivp(lambda _, r: -(1+r**2-MU/r**2), (0., grid[-1]), [4.7],
                       method='DOP853', rtol=2e-13, atol=1e-15, t_eval=grid)
    assert radial.success and radial.y[0, -1] > paths.horizon(MU)
    radius = CubicSpline(grid, radial.y[0], extrapolate=False)
    assert max(abs(radius(tortoise(4.7, MU)-wall_x)-a)) < 2e-10
    return dt, t, (a,H,u,Z,R,dV,beta,h,dH,c), (ret, adv, du, dv, radius)


def potential(r, m):
    x = MU/r**2
    q = m+6*x
    Q = ((2160*x*x-432*m*x-4*m*m)*r*r+1296*x**3+12*(52*m-12)*x**2
         -36*(12-m)*m*x+16*m**3+60*m*m)
    return (1+r*r-x)*Q/(16*r*r*q*q)


def simulate(geom, ell):
    """Vectorized columns are independent linear perturbations."""
    dt, t, bg, clocks = geom
    ret, adv, du, dv, radius = clocks
    a, H, u, Z, R, dV, b, h, dH, c = bg
    m = ell*(ell+2)-3
    x = MU/a**2
    q = m+6*x
    g = a**1.5*q
    K = (m+3)/a**2
    L = 1/(2*a*q)
    G = 1.5-12*x/q
    D = q/(3*a**2)-1-x/a**2
    U = 2*((G-1)*D+2*m/(3*a**2)+4*x/a**2-q/(3*a**2))
    force = -G0*Z/c**4
    hm = 4*R/3
    # Incoming datum P(s, t0) = partial_s Phi on the initial null side.
    # Columns 0 and 1 have no initial bulk wave on this side.
    P = np.zeros((len(t), 3))
    zeta = (t+.16)/.13
    mask = abs(zeta) < 1
    P[mask, 2] = AMPLITUDE*np.exp(1-1/(1-zeta[mask]**2))
    # State Y, z, chi, s, r, momentum, N, delta Z in the regular time gauge.
    y = np.zeros((8, 3))
    y[3, 0] = AMPLITUDE
    y[4, 0] = -u[0]*y[3, 0]
    y[6, 1] = AMPLITUDE
    y[4, 1] = hm[0]*y[6, 1]
    y[1] = -6*a[0]**3*(u[0]*y[3]+y[4])
    offset = tortoise(4.7, MU)

    def slopes(i, y, P):
        Y, z, chi, s, r, mom, N, dz = y
        J = mom-u[i]*chi
        w = 2*g[i]*P[0]-z+G[i]*(b[i]+H[i])*Y
        shift = -L[i]*w
        A = L[i]*(-(D[i]+U[i])*Y/2+(3*h[i]+(.5-G[i])*b[i])*z+H[i]*w)
        psi = -L[i]*(D[i]*Y+b[i]*z)
        psi_t = H[i]*Y/(6*a[i]**3)+3*b[i]*J+K[i]*shift/3-H[i]*A
        v = mom/hm[i]
        dN = 3*psi_t+K[i]*(v-shift)
        dF = 4*force[i]*N/3-G0*dz/c[i]**4
        dchi = s+u[i]*A
        dy = np.array([
            w, b[i]*w-6*a[i]*q[i]*J, dchi,
            -3*H[i]*s-(K[i]+.0025)*chi+3*u[i]*psi_t
            +A*(force[i]-dV[i])+dF-u[i]*K[i]*shift,
            -4*H[i]*r+hm[i]*dN-force[i]*dchi-u[i]*dF,
            -3*H[i]*mom-r/3-hm[i]*A+force[i]*chi, dN,
            100*(G0*dchi-(dz+Z[i]*(A+N/3))/c[i])])
        field = np.empty_like(P)
        field[0] = Y/g[i]
        field[1:] = field[0]+(dt/2)*np.cumsum(P[1:]+P[:-1], axis=0)
        rgrid = radius(offset+(ret[i:]-adv[i])/2)
        src = -.25*du[i:]*dv[i]*potential(rgrid, m)
        dP = src[:, None]*field
        de = u[i]*s+dV[i]*chi+r
        dp = u[i]*s-dV[i]*chi+r/3
        residual = z-b[i]*Y+6*a[i]**3*(de-3*H[i]*J)
        theta = -psi_t-H[i]*A-K[i]*(v-shift)/3
        return dy, dP, np.array([de, dp, J, psi, theta, residual, A, shift])

    track = []
    for i in range(len(t)):
        dy, dP, obs = slopes(i, y, P)
        track.append(np.vstack((y, obs)))
        if i == len(t)-1:
            break
        trial = y+dt*dy
        next_P = P[1:]+dt*dP[1:]
        dy2, dP2, _ = slopes(i+1, trial, next_P)
        y = y+dt/2*(dy+dy2)
        P = P[1:]+dt/2*(dP[1:]+dP2)

    tr = np.asarray(track)
    assert np.isfinite(tr).all()
    k = len(t)//2
    Y,z,chi,s,r,mom,N,dz,de,dp,J,psi,theta,residual,A,shift = tr[k]
    # Clock and acceleration evaluated at the perturbed material expansion zero.
    field_turn = chi-u[k]*theta/dH[k]
    udot = force[k]-dV[k]
    pdot = u[k]*(udot-dV[k]-force[k]/3)
    ddH = 3*b[k]*pdot
    dtheta = (tr[k+1, 12]-tr[k-1, 12])/(2*dt)
    accel = dtheta-dH[k]*A-ddH*theta/dH[k]
    # Independent trace equation at H=0. A+vdot follows from material Euler.
    v = mom/hm[k]
    ap = (-r/3+force[k]*chi+4*u[k]*force[k]*v/3)/hm[k]
    accel2 = ((-b[k]-3*h[k])*de
              +3*b[k]*dp+2*m*psi/(3*a[k]**2)-K[k]*ap/3-ddH*theta/dH[k])
    return tr, np.array([de, field_turn, accel, accel2, psi, theta])


def run():
    data = background()
    results = {'rate': 100, 'turn': float(data[1]), 'amplitude': AMPLITUDE,
               'order': ['compensated', 'density', 'incident'],
               'rows': []}
    older = {}
    for n in (256, 512, 1024):
        geom = geometry(data, n)
        dt, t, bg, _ = geom
        a, H, u, Z, R, dV, b, h, dH, c = (x[:, None] for x in bg)
        for ell in (2, 12, 48):
            tr, ev = simulate(geom, ell)
            k = ell*(ell+2)
            Y, z, chi, s, r, mom, N, dz, de, dp, J, psi, theta, residual, A, shift = np.moveaxis(tr, 1, 0)
            # Linear scalar trace in the shifted gauge from the expansion of the
            # slice normals. Check on the whole open time grid.
            K = k/a**2
            geom_h = theta + K*mom/(4*R)
            rhs = dH*A-4*H*geom_h+2*(k-3)*psi/(3*a**2)-K*A/3+(-b-3*h)*de+3*b*dp
            defect = (geom_h[2:]-geom_h[:-2])/(2*dt)-rhs[1:-1]
            err = [np.max(abs(residual)), np.max(abs(ev[2]-ev[3])),
                   np.max(abs(defect))]
            if ell in older:
                prev_tr, _, _ = older[ell]
                diff = np.max(abs(prev_tr[:, 12]-theta[::2]), axis=0)
                err += list(diff)
            print(n, ell, 'errors', *[f'{v:.4g}' for v in err], flush=True)
            if n == 1024:
                ratios = np.array(older[ell][2])/np.array(err)
                print('refinement factors', ratios)
                assert np.all((ratios > 3.6) & (ratios < 8.))
                assert err[0] < 2e-15 and err[1] < 4e-12 and err[2] < 2e-12
                assert max(diff) < 6e-10
                assert np.all(abs(ev[3]) > 1e-11)
                assert np.all(abs(ev[2]-ev[3]) < 2e-5*abs(ev[3])+1e-16)
                results['rows'].append(dict(ell=ell, energy=ev[0].tolist(),
                    field_at_turn=ev[1].tolist(), acceleration=ev[3].tolist(),
                    constraint=float(err[0]), acceleration_check=float(err[1]),
                    trace_check=float(err[2]), expansion_change=diff.tolist(),
                    times=t[::8].tolist(), expansion=theta[::8].T.tolist()))
            older[ell] = (tr, ev, err)
    return results


if __name__ == '__main__':
    result = run()
    path = HERE/'SCALAR.json'
    if sys.argv[1:] == ['--record']:
        path.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    else:
        expected = json.loads(path.read_text())
        assert expected['order'] == result['order']
        assert expected['rate'] == result['rate'] and expected['amplitude'] == AMPLITUDE
        assert abs(expected['turn']-result['turn']) < 1e-7
        for ref, row in zip(expected['rows'], result['rows'], strict=True):
            assert ref['ell'] == row['ell']
            for key in ('energy', 'field_at_turn', 'acceleration', 'times', 'expansion'):
                np.testing.assert_allclose(row[key], ref[key], rtol=3e-6, atol=3e-16)
        print('Scalar characteristic integration and reference comparison passed')
