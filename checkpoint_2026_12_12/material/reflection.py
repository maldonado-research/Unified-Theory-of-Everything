"""The first reflected launch pulse, with no prompt return from the bulk.

Use conformal time as integration variable and invert the dense emission
history. No incoming wave from the semi-infinite heat carrier.
"""
from material import HERE, after, check, launch, incoming, parts, rhs, source
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from pathlib import Path
import json
import numpy as np
import sys


def evolve(pulse, mu, start, adjusted, sign, fine):
    duration = pulse.y[8, -1]
    def amplitude(eta):
        if eta <= 0:
            return 0.
        if eta >= duration:
            s = pulse.t[-1]
        else:
            s = brentq(lambda t: pulse.sol(t)[8]-eta, 0., pulse.t[-1], xtol=1e-17)
        z = pulse.sol(s)
        j = incoming(z)
        return z[0]**2.5 * (j-parts(z, j, True, False)[4])
    def equation(eta, state):
        z = state[:12]
        a, H = z[:2]
        energy = source.energy(z)
        R = amplitude(eta)
        h = sign*R/a**2.5
        dz = rhs(z, mu+state[12], 0., True, adjusted)
        dz[1] -= h*h
        dz[4] -= h*h
        dz[6] += h
        dz[7] -= h
        dz[9] -= h*h
        return [*(a*dz), 2*(1+energy-H)*sign**2*R**2, R**2, a]
    sol = solve_ivp(equation, (0., duration), [*start, 0., 0., 0.], method='DOP853',
                    rtol=6e-12 if fine else 4e-10, atol=2e-15 if fine else 2e-13,
                    max_step=duration/(440 if fine else 120))
    assert sol.success
    end = sol.y[:, -1]
    a, H, phi, u, r = sol.y[:5]
    errors = H**2 + a**-2 - (mu+sol.y[12])/a**4
    e = np.array([source.energy(z) for z in sol.y.T])
    error = max(abs(errors-e*(2+e)))
    assert error < 1e-9 and max(abs(r-sol.y[9]-sol.y[10])) < 2e-11
    assert min(H) > 0 and min(phi) > .08 and max(phi) < .16
    assert min(sol.y[9]) > 0 and min(sol.y[10]) > 0
    K = np.array([parts(z, 0., True, adjusted)[1] for z in sol.y.T])
    assert min(K) > 0 and max(abs(sol.y[8]-5-sol.t)) < 1e-12
    expected = pulse.y[9, -1]*pulse.y[0, -1]**4
    assert abs(end[13]-expected) < 2e-9
    if sign:
        assert 0 < end[12] < 2*expected
    else:
        assert end[12] == 0
    return dict(a=end[0], H=end[1], phi=end[2], u=end[3], wave=end[9],
                delta_mu=end[12], emitted=end[13], elapsed=end[14],
                eta_width=duration, min_K_sample=min(K), constraint=error)


def calculate(fine):
    records = {}
    for factor, label in [(0., 'center'), (1., 'offset')]:
        _, pulse, climb, mu, opts, _ = launch(factor, True, fine)
        for adjusted in (False, True):
            arrival = after(climb, mu, opts, True, adjusted, fine)
            check(arrival, mu)
            output = {str(sign): evolve(pulse, mu, arrival.y[:, -1], adjusted, sign, fine)
                      for sign in (0, 1, -1)}
            for sign in ('1', '-1'):
                output[sign]['shift_H'] = output[sign]['H']-output['0']['H']
                output[sign]['shift_phi'] = output[sign]['phi']-output['0']['phi']
            records[label+('_adjusted' if adjusted else '_base')] = output
    return records


def compare(x, y):
    assert x.keys() == y.keys()
    for key in x:
        if isinstance(x[key], dict):
            compare(x[key], y[key])
        elif key != 'constraint':
            assert np.isclose(x[key], y[key], rtol=3e-5, atol=3e-13), (key, x[key], y[key])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    coarse, fine = calculate(False), calculate(True)
    compare(coarse, fine)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(fine, indent=2, allow_nan=False)+'\n')
    else:
        compare(fine, json.loads((HERE/'REFLECTION.json').read_text()))
    print('PASS  First reflected pulse, both signs and transparent controls')
