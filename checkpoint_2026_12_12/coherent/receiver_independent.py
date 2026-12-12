"""Independent check of radiation capture and scalar release.

Use the donor velocity, bulk-mass integral, receiver proper time, total
comoving energy, and a comoving amplitude and bath for each cap. Equations
use the dimensionless constants and scalar potential of kinetic_independent.
"""
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'material'))
import kinetic_independent as k


def start(factor, caps):
    delay = quad(lambda r: 1/(1+r*r-k.MU0/r**2), k.R0, k.A0)[0]
    light = brentq(lambda t: quad(lambda z: sqrt(k.MU0-z*z)/(k.MU0-z*z-z),
                                  0, t)[0]-delay, 0, .1, xtol=1e-16)
    a = sqrt(k.MU0-light*light)
    beta = k.MU0/(4*k.E0)+k.E0/k.R0**2
    v = sqrt(beta*beta-1-k.R0**2)
    angle = k.CASES[0][1] + factor*(k.CASES[1][1]-k.CASES[0][1])
    return np.array([k.R0, v, cos(angle), sin(angle), 0., 0., k.MU0,
                     a, -light/a**2, 0., 0.] + [0., 0.]*len(caps))


def rhs(s, z, caps):
    R, v, x, y, p, q, mu, a, H, t, E = z[:11]
    beta = sqrt(1+R*R+v*v)
    mass = k.E0*(1+x*x+y*y+p*p+q*q)/2
    signal = -k.G1*p-k.G2*q
    bs = beta+v-2*mass/R**2
    e = E/a**4
    dt = a*(1+e+H)/bs
    assert dt > 0
    # Since the optimal f follows the sign of the incoming wave, only
    # its magnitude enters X and S. dt is dt_receiver/dt_donor.
    J = abs(signal)*sqrt(k.E0*a)/dt
    dv = -R-2*beta*mass/R**3-beta*k.E0*signal**2/(2*mass)
    dH = 1/a**2-2*mu/a**4-4*(1+e)*e-(J/a**2)**2
    answer = [v, dv, k.OMEGA*p, 4*k.OMEGA*q,
              -k.OMEGA*x+k.G1*signal/2, -4*k.OMEGA*y+k.G2*signal/2,
              -2*k.E0*signal**2*bs, dt*a*H, dt*dH, dt, dt*J*J]
    for i, cap in enumerate(caps):
        X = z[11+2*i]
        if cap*X >= J and X > 0:
            answer.extend((dt*J*J/X, 0.))
        else:
            gap = J-cap*X
            answer.extend((dt*cap*(J+gap), dt*gap**2))
    return np.array(answer)


def launch(factor, caps):
    duration = 4*pi/k.OMEGA
    sol = solve_ivp(rhs, (0., duration), start(factor, caps), args=(caps,),
                    method="Radau", rtol=2e-10, atol=1e-15, max_step=duration/300)
    assert sol.success
    R, v, x, y, p, q, mu, a, H, t, E = sol.y[:11]
    mass = k.E0*(1+x*x+y*y+p*p+q*q)/2
    assert max(abs(mu-4*mass*(np.sqrt(1+R*R+v*v)-mass/R**2))) < 1e-8
    e = E/a**4
    assert max(abs(H**2+1/a**2-mu/a**4-e*(2+e))) < 2e-10
    assert min(a-R) > 0 and max(H) < 0 and max(t) < .01
    assert min(np.diff(t)) > 0 and min(np.diff(E)) >= -1e-12
    rows = {}
    for i, cap in enumerate(caps):
        X, S = sol.y[11+2*i:13+2*i]
        assert min(np.diff(X)) >= -1e-12 and min(np.diff(S)) >= -1e-12
        assert max(abs(S+.5*X*X-E)) < 2e-9
        rows[cap] = dict(a=a[-1], H=H[-1], mu=mu[-1], e=e[-1], T=t[-1],
                         E=E[-1], S=S[-1], X=X[-1], eta=1-S[-1]/E[-1])
    return rows


def critical_fraction(row):
    """Independent inversion by maximizing allowed residual comoving radiation."""
    a, e, mu = (row[name] for name in ('a', 'e', 'mu'))
    y = 1/a**2
    t = 1/(2*mu)
    assert y < t

    def numerator(d):
        top = sqrt(1+d-mu*d*d)
        return (1-2*mu*d)*(d*d-y*y)-4*d*top*(top-1-e)

    assert numerator(y) > 0 and numerator(t) < 0
    d = brentq(numerator, y, t, xtol=1e-16)
    allowed = (sqrt(1+d-mu*d*d)-1-e)/(d*d-y*y)
    assert 0 < allowed < row['E']
    return 1-allowed/row['E']


def release(row, law, omega=5000., wait=0., limit=120.):
    """Clock starts at cutoff. Scale u, x and rho by powers of a/a0.

    For thermal damping, evolve the fourth root of the comoving bath
    density to resolve the positive seed. The initial bath comes from a
    quadratic flux integral and is strictly positive for every tested cap.
    """
    a0, mu = row["a"], row["mu"]
    assert row['S'] > 0.
    seed = row['S']/a0**4
    assert law in ("thermal", "constant", "free")
    thermal = law == "thermal"
    cutoff = wait+pi/omega
    end = log(sqrt(2*mu)/a0)
    state = [0., row["H"], 0., 0., row["X"]/a0**2,
             seed**.25 if thermal else seed]

    def rhs(t, z, climbing):
        N, H, phi, U, X, B = z
        d = exp(-N)
        y = (d/a0)**2
        u, x = d**3*U, d**2*X
        r = (B**4 if thermal else B)*d**4
        if climbing:
            # Continue the cubic through the event for trial evaluations only.
            # No accepted climbing state can pass the crest.
            q = phi/k.WIDTH
            V = k.HEIGHT*q*q*(3-2*q)
            slope = 6*k.HEIGHT*q*(1-q)/k.WIDTH
        else:
            V, slope = k.potential(phi)
        e = V+(u*u+x*x)/2+r
        g = 500*(B*d)**3 if thermal else float(law == "constant")
        heat = 125*u*u/d if thermal else g*U*U*d*d
        w = omega*sin(omega*(t-wait))**2 if wait < t < cutoff else 0.
        return [H, y-2*mu*y*y-(1+e)*(3*u*u+2*x*x+4*r), u,
                (w*x-slope)/d**3-g*U, -w*U*d, heat]

    def arc(start, stop, z0, step, events, climbing=False):
        result = solve_ivp(rhs, (start, stop), z0, method='Radau', args=(climbing,),
                           max_step=step, rtol=1e-10, atol=2e-15, events=events)
        assert result.success
        N, H, phi, U, X, B = result.y
        assert min(B) > 0. and min(np.diff(B)) > -1e-13*max(B)
        d = np.exp(-N)
        y = (d/a0)**2
        r = (B**4 if thermal else B)*d**4
        e = np.array([k.potential(v)[0] for v in phi]) + ((d**3*U)**2+(d**2*X)**2)/2 + r
        assert max(abs(H**2+y-mu*y*y-e*(2+e))) < 2e-10
        return result

    def stall(t, z, climbing):
        return z[3]

    def crest(t, z, climbing):
        return z[2]-k.WIDTH

    def shoulder(t, z, climbing):
        return z[2]-k.WIDTH-k.SHOULDER

    def inner(t, z, climbing):
        return z[0]-end

    def fall(t, z, climbing):
        return z[1]

    def turn(t, z, climbing):
        return z[1]

    stall.direction = inner.direction = fall.direction = -1
    turn.direction = crest.direction = shoulder.direction = 1
    stall.terminal = crest.terminal = shoulder.terminal = inner.terminal = fall.terminal = True
    if wait > 0:
        coast = arc(0., wait, state, .005, None)
        assert max(coast.y[1]) < 0 and min(coast.y[0]) > end
        state = coast.y[:, -1]
    drive = arc(wait, cutoff, state, pi/(60*omega), None)
    assert max(drive.y[2]) < k.WIDTH and min(drive.y[3]) >= 0. and max(drive.y[1]) < 0
    climb = arc(cutoff, .5, drive.y[:, -1], .0003, (stall, crest), climbing=True)
    assert climb.status == 1 and max(climb.y[1]) < 0. and min(climb.y[0]) > end
    result = dict(turn=None, turn_radius=None)
    if climb.t_events[0].size:
        assert climb.y[2,-1] < k.WIDTH
        state_end = climb
        result['status'] = 'stalled'
    else:
        ridge = arc(climb.t[-1], .5, climb.y[:, -1], .0001, shoulder)
        assert ridge.status == 1 and max(ridge.y[1]) < 0. and min(ridge.y[3]) > 0.
        state_end = arc(ridge.t[-1], limit, ridge.y[:, -1], .25, (turn, inner, fall))
        waves, inward, back = state_end.t_events
        assert len(waves) <= 1
        if len(waves):
            result['turn'] = waves[0]
            result['turn_radius'] = a0*exp(state_end.y_events[0][0, 0])
        assert bool(len(waves)) != bool(len(inward))
        if not len(inward) and not len(back):
            assert state_end.t[-1] == limit and state_end.y[1, -1] > 0
        result['status'] = 'failed' if len(inward) else 'temporary' if len(back) else 'expanding'
    N, H, phi, U, X, B = state_end.y[:, -1]
    d = exp(-N)
    result.update(stop=state_end.t[-1], radius=a0/d, H=H, phi=phi, u=d**3*U,
                  x=d**2*X, rho=(B**4 if thermal else B)*d**4)
    return result


def ideal_deadlines(rows):
    """Find when the minimum ideal H² changes sign after radiation coasting.

    Integrate y=1/a² and H in receiver time, then minimize the post-switch
    Friedmann polynomial in the future inverse square radius z >= y.
    """
    first = next(iter(rows.values()))
    mu, E = first['mu'], first['E']

    def radiation(t, z):
        y, H = z
        e = E*y*y
        return -2*y*H, y-2*mu*y*y-4*e*(1+e)

    arc = solve_ivp(radiation, (0., .5), [1/first['a']**2, first['H']],
                    method='Radau', rtol=1e-12, atol=1e-15, dense_output=True)
    assert arc.success and max(arc.y[1]) < 0

    def minimum(t, S):
        y = arc.sol(t)[0]
        fixed = (E-S)*y*y
        z = brentq(lambda d: 4*S*S*d**3 + (4*S*(1+fixed)+2*mu)*d-1,
                   0., 1/(2*mu), xtol=1e-16)
        z = max(y, z)
        energy = fixed + S*z*z
        return energy*(2+energy) + mu*z*z-z

    return [0. if minimum(0., r['S']) >= 0. else
            brentq(minimum, 0., .5, args=(r['S'],)) for r in rows.values()]


def reserve(row):
    """Maximize density slack directly, without a derivative test."""
    mu, y, e, S = row['mu'], row['a']**-2, row['e'], row['S']

    def deficit(z):
        return 1+e+S*(z*z-y*y)-sqrt(1+z-mu*z*z)

    res = minimize_scalar(deficit, bounds=(y, 1/(2*mu)), method='bounded',
                          options={'xatol': 1e-13})
    assert res.success
    return -min(deficit(y), res.fun, deficit(1/(2*mu)))


def swap(rows):
    """Counterfactual thermal check. Exchange only the bath fractions at F=500."""
    for factor, expected in ((0, 'temporary'), (1, 'failed')):
        own, other = rows[factor][500], rows[1-factor][500]
        E = own['E']
        S = E*other['S']/other['E']
        alternate = dict(own, S=S, X=sqrt(2*(E-S)), eta=1-S/E)
        result = release(alternate, 'thermal')
        assert result['status'] == expected
        print('F=500 thermal swapped bath fraction, geometry factor', factor,
              result['status'], 'turn', result['turn'], 'stop', result['stop'])


def verify(reference):
    caps = [40, 50, 60, 80, 100, 200, 400, 500, 800]
    factors = [n/4 for n in range(-6, 11)]
    assert reference['caps'] == caps
    assert [r['factor'] for r in reference['launches']] == factors
    rows = {}
    maxima = {}

    def compare(label, value, target, absolute=0., relative=0.):
        if value is None:
            assert target is None
            return
        diff = np.max(np.abs(np.subtract(value, target)))
        maxima[label] = max(maxima.get(label, 0.), diff)
        np.testing.assert_allclose(value, target, rtol=relative, atol=absolute, err_msg=label)

    for ref in reference['launches']:
        factor = ref['factor']
        rows[factor] = group = launch(factor, caps)
        first = group[caps[0]]
        for key in ('a', 'H', 'e', 'mu'):
            compare(key, first[key], ref[key], 2e-10)
        compare('elapsed', first['T'], ref['elapsed'], 2e-12)
        compare('threshold', critical_fraction(first), ref['threshold'], 1e-10)
        compare('eta', [r['eta'] for r in group.values()], ref['eta'], 2e-9)
        compare('loss', [r['S']/r['E'] for r in group.values()], ref['loss'], 1e-14, 5e-7)
        if factor in (0, 1):
            compare('deadlines', ideal_deadlines(group), ref['deadlines'], 1e-8)

    releases = {(f, 100, 'constant', 5000., 0.) for f in factors}
    controls = set()
    for f in (0, 1):
        releases.update((f, c, law, 5000., 0.) for c in caps for law in ('constant', 'thermal'))
        controls.update((f, c, 'free', 5000., 0.) for c in (100, 500, 800))
        controls.update((f, 100, 'constant', w, 0.) for w in (1000., 2500., 10000.))
        controls.update((f, 100, 'constant', 5000., t) for t in (.05, .1, .15, .2))
    for name, expected in (('release', releases), ('controls', controls)):
        assert len(reference[name]) == len(expected)
        cases = set()
        for ref in reference[name]:
            case = tuple(ref[key] for key in ('factor', 'cap', 'law', 'rotation', 'wait'))
            assert case not in cases
            cases.add(case)
            factor, cap, law, omega, wait = case
            row = rows[factor][cap]
            compare('seed', row['S']/row['a']**4, ref['seed'], 1e-16, 5e-7)
            compare('slack', reserve(row), ref['slack'], 2e-11)
            result = release(row, law, omega, wait)
            assert result['status'] == ref['status'], case
            for key in ('turn', 'stop', 'turn_radius', 'H', 'phi'):
                compare(key, result[key], ref[key], 5e-10, 5e-6)
            compare('relative radius', result['radius']/ref['radius'], 1., 5e-6)
        assert cases == expected
    for key, diff in maxima.items():
        print(f'{key} max difference {diff:.6g}')
    swap(rows)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    verify(json.loads((HERE/'RECEIVER.json').read_text()))
    print('PASS  17 Radau launches, 153 efficiencies, 18 deadlines, 51 releases, '
          '20 controls and two thermal fraction swaps')
