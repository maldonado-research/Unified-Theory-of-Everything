"""Numerical companion to https://doi.org/10.5281/zenodo.25221373.

Run with python check_repair.py and NumPy. Model units throughout.
This additional quadrature check is separate from the archived 254 stages.
It evaluates the prescribed history pair in TRANSLATION.md at the pole,
without solving or assuming a free gravitational history for the drives.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

# Central finite turn, finest grid in checkpoint_2026_12_15/memory/REFERENCE.json.
# Keep the same radius and field at the pole, impose u=0 and add 1e-6 to R.
ref = json.loads((Path(__file__).resolve().parent.parent/"memory"/"REFERENCE.json").read_text())[-2]
assert (ref["n"],ref["refine"])==(16384,4)
radius,_,phi,_,x,d,_,energy = ref["endpoint"][:8]
radiation = 6.230597305379975e-7
c = radius / 4.7
g = np.sqrt(8.)
R = (.5*x**2 + d + radiation + energy)/c**4 + 1.e-6
delta = phi - (.0012 + .00003/2 + np.sqrt(2*.01272/.0025))
V, slope = .00125*delta**2, .0025*delta
density, pressure = V + R, -V + R/3
laplacian = 3*.024/radius**2
omega = (2*np.arange(16384) + 1)*np.pi/6
weights = 40000/(6*(omega**2 + 10000))


def pole(nodes):
    """Compute each history separately and solve the terminal scalar equation."""
    z, q = np.polynomial.legendre.leggauss(nodes)
    z, q = (z+1)/2, q/2

    def transform(lag, drive):
        return np.exp(1j*np.outer(omega, lag)) @ (q*drive)

    records = []
    for reverse in (False, True):
        # The second history reverses the whole waveform, including corrections.
        main_lag = .001+.002*z
        lag = 1.e-5*z
        pulse = transform(1.004-main_lag if reverse else main_lag,
                          .0001*30*(z*(1-z))**2)
        near = transform(1.004-lag if reverse else lag, 1.e-5*lag*(1-z)**2)
        far = transform(lag if reverse else 1.004-lag, 1.e-5*lag*(1-z)**2)
        records.append([pulse,near,far])
    modes = np.array(records)
    projected = modes.real @ weights
    A = 8/c**2
    v = np.linalg.solve(np.eye(2) - A*projected[:,1:],
                        g*c**2*(slope-laplacian) + A*projected[:,0])
    amplitudes = modes.transpose(0,2,1) @ np.r_[1.,v]
    stored = .5*abs(amplitudes)**2*weights
    old_label = radiation+c**4*1.e-6-stored.sum(axis=1)
    corrected_label = old_label+energy
    def density_from(label):
        return (.5*x*x+d+label+stored.sum(axis=1))/c**4
    assert max(abs(density_from(corrected_label)-R)) < 1.e-17
    assert min(corrected_label) > .000175
    assert min(abs(density_from(old_label)-R)) > .00036
    print("    Intended density",R,"recovered by original expression",density_from(old_label))
    print("    Corrected radiation label",corrected_label)
    force = -g*(amplitudes.real @ weights)/c**4
    curvature = density-density**2-3*pressure-3*density*pressure
    rates = curvature-1/radius**2+laplacian*force/(4*R)
    mismatch = np.max(abs(stored[1]-stored[0]))
    assert mismatch < 1.e-20 and max(abs(v)) < .32
    assert max(abs(v+g*c*c*(force-slope+laplacian))) < 1.e-12
    assert rates[0] < -.024 and rates[1] > .00224
    print(f"{nodes} nodes. Maximum energy mismatch in a single mode {mismatch:.3g}")
    print("Recent and older pulses, respectively")
    print("    Total oscillator energies",stored.sum(1))
    print("    Material forces",force)
    print("    Rates of one third of material expansion",rates)
    return rates


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization to enable assertions")
    samples = np.array([pole(n) for n in (32,64,96)])
    assert np.max(np.ptp(samples,axis=0)) < 1.e-12
