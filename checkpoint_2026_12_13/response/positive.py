"""Positive tracker energy. Independent comoving Radau integrations from cutoff."""
import json
import sys
from math import exp, log, log1p, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]/'checkpoint_2026_12_12/autonomous/AUTONOMOUS.json'
KAPPA, LOSS, A0, W, G = 5e-14, .01, 4.7, 4e-5, .04
BARRIER, CREST, SHOULDER, M2 = .01272, .0012, 3e-5, .0025
THRESHOLD, WIDTH = 2.4e-6, 2e-7


def clip(z):
    return min(1., max(0., z))


def smooth(z):
    return z*z*(3-2*z)


def profile(phi, d, area):
    """Return h and its partial derivatives in the field and comoving bath."""
    q = clip(phi/W)
    v = clip((q-G)/(1-G))
    t = clip((d-THRESHOLD)/WIDTH)
    C = area*30/(W*(1-G))
    h = C*(v*(1-v))**2 + 50*smooth(t)*(1-smooth(q))
    hp = (2*C*v*(1-v)*(1-2*v)/(1-G)-300*smooth(t)*q*(1-q))/W
    hd = 300*t*(1-t)*(1-smooth(q))/WIDTH
    return h, hp, hd


def potential(phi):
    if phi < CREST:
        q = phi/CREST
        return BARRIER*smooth(q), 6*BARRIER*q*(1-q)/CREST, 1
    t = clip((phi-CREST)/SHOULDER)
    z = sqrt(2*BARRIER/M2) - SHOULDER*t**3*(1-t/2) - max(0., phi-CREST-SHOULDER)
    return M2*z*z/2, -M2*z*smooth(t), 1+7*t


def run(row, tau, normalized, area, fine):
    # c=a/A0, M=c^-2, K=c²H, P=c³u, X=c²x, d=c⁴D, r=c⁴rho.
    # T counts comoving heat from the tracker alone, E integrates total work.
    def evaluate(y):
        N, K, phi, P, X, d, r, Y, T, E = y
        M = exp(-2*N)
        H, u = M*K, exp(-3*N)*P
        scale = M if normalized else 1.
        B = scale*Y
        h, hp, hd = profile(phi, d, area)
        b = M*h
        delta = B-b
        pot, vp, gamma = potential(phi)
        R = M*M*(X*X/2 + d + r)
        Q = KAPPA*delta**2/2
        e = pot+u*u/2+R+Q
        Z = 3*u*u+4*R+(4*Q if normalized else -2*KAPPA*delta*b)
        denom = 1-KAPPA*delta*hd/M
        heat = 2*Q/(tau*M*M)
        # The junction constraint eliminates the explicit bulk mass from K'.
        rhs = (H, (2*e*(2+e)-(1+e)*Z)/M-1/A0**2, u,
               exp(3*N)*(B*M*X-vp+KAPPA*delta*M*hp)-gamma*P,
               -B*u/M-LOSS*X, LOSS*X*X/denom,
               gamma*u*u/(M*M)+heat, -delta/(tau*scale), heat, -H*Z)
        residual = H*H + M/A0**2 - e*(2+e) - row['mu']*M*M/A0**4
        margin = R+Q if normalized else R-KAPPA*(B*b-b*b/2)
        return rhs, (abs(residual), abs(e-E), denom, margin)

    def event(i, target, direction=1):
        def f(t, y):
            return y[i]-target
        f.direction, f.terminal = direction, True
        return f

    assert (row['cap'], row['gap'], row['seed'], row['start_density'], row['rise']) == (
        220., G, 50., THRESHOLD, WIDTH)
    c0 = row['a']/A0
    y = [log(c0), c0*c0*row['H'], 0., 0., c0*c0*row['x'],
         c0**4*row['D'], c0**4*row['rho'], 0., 0., row['e']]
    # Closed gate has X'=−LOSS X and d'=LOSS X².
    start = -log1p(-2*(THRESHOLD-y[5])/y[4]**2)/(2*LOSS)
    assert 0 < start < .012
    time = 0.
    checks = []
    rtol = 3e-10 if fine else 1e-8
    atol = rtol*np.array([1e-4, 1e-3, 1e-7, 1e-6, 1e-5,
                          1e-8, 1e-8, 1e-3, 1e-10, 1e-4])

    def evolve(end, step, stops=()):
        nonlocal time, y
        ans = solve_ivp(lambda t,v: evaluate(v)[0], (time, end), y, method='Radau',
                        max_step=step if fine else 2*step, events=stops,
                        rtol=rtol, atol=atol)
        assert ans.success and ans.status == int(bool(stops))
        checks.extend(evaluate(z)[1] for z in ans.y.T)
        assert min(ans.y[5]) > 0 and min(ans.y[6]) > 0
        time, y = ans.t[-1], ans.y[:, -1]
        return ans

    evolve(start, .0005)
    assert abs(y[5]-THRESHOLD) < 1e-17
    # Resolve the positive launch separately to exclude u=0 on the dormant branch.
    first = evolve(start+1e-4, 5e-6)
    assert min(first.y[3]) >= -1e-16 and y[3] > 0 and y[2] < W
    branch = evolve(.1, 2e-5, [event(2, CREST), event(3, 0., -1)])
    assert max(branch.y[1]) < 0
    crest = bool(len(branch.t_events[0]))
    result = dict(name=row['name'], tau=tau, start=start, normalized=normalized,
                  area=area, kappa=KAPPA,
                  event='crest' if crest else 'stall', time=time, phi=y[2],
                  tracker_heat=y[8])
    if not crest:
        deficit = BARRIER-potential(y[2])[0]
        assert deficit > .0014 and y[8] < 1.33e-6
        assert deficit > 1000*exp(-4*y[0])*y[8]
    if crest:
        assert y[3] > 0
        evolve(.1, 1e-4, [event(2, CREST+SHOULDER)])
        assert y[1] < 0
        turn = evolve(12., .025, [event(1, 0.)])
        assert evaluate(y)[0][1] > 0 and min(turn.y[3]) > 0
        result.update(turn=time, radius=A0*exp(y[0]))
    constraint, work, divisor, margin = np.asarray(checks).T
    assert min(divisor) > .85 and min(margin) > 0
    assert max(constraint) < 1e-9 and max(work) < 1e-9
    result.update(constraint=max(constraint), work=max(work))
    return result


def compare(data, other):
    for a,b in zip(data, other, strict=True):
        assert a.keys()==b.keys()
        for key in a:
            if key in ('constraint', 'work'):
                continue
            if key in ('name', 'event', 'tau', 'area', 'normalized', 'kappa'):
                assert a[key]==b[key]
            else:
                np.testing.assert_allclose(a[key], b[key], rtol=2e-8, atol=1e-14)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    source = json.loads(SOURCE.read_text())['guarded']
    samples = [(row,tau,norm,.161) for norm in (False,True)
               for row in source if row['name'] in ('center','orthogonal')
               for tau in (1e-6, 1e-5, 1e-4)]
    samples += [(row,1e-4,True,.12) for row in source if row['name']=='center']
    assert len(samples)==13
    values = [[run(*sample,fine) for sample in samples] for fine in (False,True)]
    compare(*values)
    dest = HERE/'POSITIVE.json'
    if sys.argv[1:]==['--write']:
        dest.write_text(json.dumps(values[1], indent=2, allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(values[1],json.loads(dest.read_text()))
    else:
        raise SystemExit('usage: positive.py [--write]')
    print('Positive-cost Radau cases', len(values[1]))
