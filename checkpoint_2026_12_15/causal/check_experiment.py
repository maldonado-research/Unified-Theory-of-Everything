"""Replay the initial light ray and test its effect against the quiet control."""
import json
import numpy as np
from experiment import solve
from inversion import trajectory

if not __debug__:
    raise RuntimeError("Enable assertions")

results = []
for n,r in [(0,1),(16384,1),(16384,2),(16384,4)]:
    geom = trajectory(n,r,early=True)
    a = solve(geom,20)
    assert np.isfinite(list(a.values())).all()
    assert max(geom[3]["errors"]) < 2e-10
    assert abs(a["comoving"]-3.58228225e-7) < 2e-14
    assert a["energy_identity"] < 1.e-10/r**3
    assert 282.88 < a["end"] < 282.89 and 304.6 < a["peak"] < 304.9
    assert 9.25e4 < a["peak_inc"] < 9.33e4 and -249 < a["at_exit"] < -248
    assert 4.97e-12 < a["wall_peak"] < 4.99e-12
    assert a["field_error"] < 4e-8/r**2
    assert 1.32e6 < a["max_abs_psi"] < 1.36e6
    assert .0015 < a["error"]*r**2 < .0016
    print(json.dumps(a,sort_keys=True),flush=True)
    results.append(a)
    del geom
assert results[-1]["error"] < .0001
assert abs(results[0]["comoving"]-3.58228e-7) < 5e-13
assert abs(results[-1]["end"]-results[-2]["end"]) < 1e-7
assert abs(results[-1]["end"]-results[0]["end"]) > 5e-4
