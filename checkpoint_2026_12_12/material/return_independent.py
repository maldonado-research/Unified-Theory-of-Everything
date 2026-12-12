"""Replay the first reflected launch window with an independent donor clock.

The wall starts the comparison at eta = 5. Each branch then stops at
eta = 5 + eta_pulse. The signed incoming reservoir wave is generated
by evolving the original donor and receiver again inside the same ODE.
There is no interpolation of a stored signed waveform. The heat string
has no incoming component, and the bulk lead accepts all returning flux.
"""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
import kinetic_independent as k

SIGNS = (0, 1, -1)
END = 4*pi/k.OMEGA


def first_return(launch, adjusted):
    """Integrate the prepared string model after illumination up to eta=5."""
    mu = launch.y[-1, -1]

    def mirror(t, z):
        return z[9]-5.

    mirror.terminal = True
    mirror.direction = 1
    sol = solve_ivp(lambda t, z: k.wall(z, mu, 0., adjusted, True),
                    (0., 40.), launch.y[:11, -1], events=mirror,
                    method="DOP853", rtol=4e-13, atol=1e-16, max_step=.02)
    assert sol.status == 1
    k.check_constraint(sol.y, mu)
    state = sol.y[:, -1]
    assert abs(state[9]-5.) < 1e-12 and .08 < state[2] < .16
    return state, mu


def rhs(s, z, adjusted):
    emitting = z[:18]
    src = k.launch_rhs(s, emitting, True)
    a0, H0, phi0, u0, W0, Q0, B0, D0 = emitting[:8]
    # A' = j dtau/ds and eta' = (dtau/ds)/a at emission.
    deta = src[9]
    j = src[8]/(a0*deta)
    Z = k.coupling(phi0)*u0+1.5*H0*(B0+D0)
    R = a0**2.5*(j-Z)
    result = [src]
    for sign, state in zip(SIGNS, z[18:].reshape(len(SIGNS), 13)):
        a, H, phi, u, W, Q = state[:6]
        mu = state[11]
        h = sign*R/a**2.5
        e = k.potential(phi)[0]+u*u/2+(W+Q)/a**4
        wall = k.wall(state, mu, 0., adjusted, True)
        wall[1] -= h*h
        wall[4] -= a**4*h*h
        wall[7] += h
        wall[8] -= h
        # Convert proper-time rates using dtau/ds = a deta/ds.
        # In donor time, a^4 h^2 dtau = sign^2 R^2 deta.
        dmu = 2*(1+e-H)*sign**2*R**2*deta
        result.append(np.r_[wall*a*deta, dmu, a*deta])
    return np.concatenate(result)


def replay(launch, adjusted, initial, mu, steps):
    z0 = np.r_[launch.y[:, 0], np.tile(np.r_[initial, mu, 0.], len(SIGNS))]
    sol = solve_ivp(lambda s, z: rhs(s, z, adjusted), (0., END), z0,
                    method="DOP853", max_step=END/steps,
                    rtol=5e-13 if steps > 300 else 2e-11, atol=1e-16)
    assert sol.success
    k.check_constraint(sol.y[:18], sol.y[17])
    np.testing.assert_allclose(sol.y[:18, -1], launch.y[:, -1], rtol=3e-8, atol=2e-12)
    emitted = sol.y[4, -1]
    rows = {}
    for sign, states in zip(SIGNS, sol.y[18:].reshape(len(SIGNS), 13, -1)):
        k.check_constraint(states, states[11])
        assert np.max(np.abs(states[9]-5.-sol.y[9])) < 1e-10
        assert np.min(states[1]) > 0. and np.min(states[4:6]) > 0.
        a, H, phi, u, W, Q = states[:6]
        delta = states[11, -1]-mu
        if sign:
            e = np.array([k.potential(x)[0] for x in phi])+u*u/2+(W+Q)/a**4
            assert min(1+e-H) < delta/(2*emitted) < max(1+e-H)
        else:
            assert delta == 0.
        kinetic = k.early(states, False, adjusted)[1]
        assert min(kinetic) > 0. and min(phi) > .08 and max(phi) < .16
        energy = np.array([k.potential(x)[0] for x in phi])+u*u/2+(W+Q)/a**4
        residual = H*H+a**-2-states[11]/a**4-energy*(2+energy)
        row = dict(delta_mu=delta, a=a[-1], H=H[-1], phi=phi[-1], u=u[-1],
                   wave=W[-1]/a[-1]**4, emitted=emitted, elapsed=states[12, -1],
                   eta_width=sol.y[9, -1], min_K_sample=min(kinetic),
                   constraint=max(abs(residual)))
        if sign:
            row["shift_H"] = row["H"]-rows["0"]["H"]
            row["shift_phi"] = row["phi"]-rows["0"]["phi"]
            assert row["shift_H"] < 0. and row["shift_phi"] > 0.
        rows[str(sign)] = row
    return rows


def compare(rows, reference):
    """Check absolute trajectories and much smaller paired changes."""
    assert rows.keys() == reference.keys()
    errors = {}
    for sign, row in rows.items():
        ref = reference[sign]
        assert row.keys() == ref.keys()
        for key, value in row.items():
            err = abs(value-ref[key])
            errors[key] = max(errors.get(key, 0.), err)
            if key == "constraint":
                assert 0. <= value < 5e-10 and 0. <= ref[key] < 5e-10
            elif key == "min_K_sample":
                # Different adaptive grids need only reproduce this diagnostic.
                assert min(value, ref[key]) > 0. and err < 5e-5*ref[key]
            elif key in ("shift_H", "shift_phi"):
                assert err < 2e-14, (sign, key, value, ref[key])
            elif key == "delta_mu":
                assert err < 2e-11
            else:
                assert err < 5e-9*abs(ref[key]), (sign, key, value, ref[key])
        if sign != "0":
            # Compare a and u against the no-reflection branch at matched eta.
            for key, tolerance in (("a", 2e-11), ("u", 2e-14)):
                change = value_shift(row, rows["0"], key)
                baseline = value_shift(ref, reference["0"], key)
                assert abs(change-baseline) < tolerance
    return errors


def value_shift(row, control, key):
    return row[key]-control[key]


def calculate(path):
    reference = json.loads(path.read_text())
    errors = {}
    names = set()
    for name, angle in k.CASES:
        launch = k.illuminate(angle, "DOP853", True)
        for adjusted in (False, True):
            label = name+("_adjusted" if adjusted else "_base")
            names.add(label)
            initial, mu = first_return(launch, adjusted)
            rows = replay(launch, adjusted, initial, mu, 640)
            coarse = replay(launch, adjusted, initial, mu, 160)
            compare(rows, coarse)
            for key, value in compare(rows, reference[label]).items():
                errors[key] = max(errors.get(key, 0.), value)
            W0 = rows["0"]["wave"]*rows["0"]["a"]**4
            for sign in SIGNS:
                row = rows[str(sign)]
                deficit = 1-row["wave"]*row["a"]**4/W0
                if sign:
                    assert 0. < deficit < 1.
                print(label, f"{sign:+d}", *(f"{row[key]:.13g}" for key in
                                             ("delta_mu", "a", "H", "phi")),
                      f"{deficit:.9g}")
    assert names == reference.keys()
    print("Maximum absolute differences from REFLECTION.json")
    for key in sorted(errors):
        print(key, f"{errors[key]:.5g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("case  sign  delta_mu  a  H  phi  comoving_wave_deficit")
    calculate(Path(__file__).with_name("REFLECTION.json"))
    print("PASS  12 matched conformal intervals, two donor resolutions")
